"""Tests of sequence-file reading, MU-index field selection and the DICOM
converter (Python reference model)."""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from synchalc_geom import read_sequence, select_positions  # noqa: E402

EXAMPLES = os.path.join(HERE, "..", "examples")


def test_example_sequence_file():
    fields = read_sequence(os.path.join(EXAMPLES, "sweep_gap.seq"),
                           [29, 28])
    assert [f[0] for f in fields] == [0.0, 1.0]
    assert fields[0][1][0] == [(-7.0, -6.0)] * 29
    assert fields[0][1][1] == [(-7.0, -6.0)] * 28
    assert fields[1][1][1] == [(6.0, 7.0)] * 28


def test_dynamic_interpolation_and_step_and_shoot():
    fields = read_sequence(os.path.join(EXAMPLES, "sweep_gap.seq"),
                           [29, 28])
    p = select_positions(fields, 0.25, mode=1)
    assert p[0][0] == (-3.75, -2.75) and p[1][27] == (-3.75, -2.75)
    p = select_positions(fields, 0.25, mode=2)   # step-and-shoot: field 2
    assert p[0][0] == (6.0, 7.0)
    p = select_positions(fields, 1.5, mode=1)    # beyond last index
    assert p[0][0] == (6.0, 7.0)


def test_repeat_counts_and_comments(tmp_path):
    seq = tmp_path / "s.seq"
    seq.write_text("title\n\n  # comment\n3\n"
                   "0.0\n-1, 1, 2\n-2 2 9\n"     # NUM=9 > remaining 1
                   "0.5\n-1, 1, 3, trailing words\n"
                   "1.0\n-1, 1, 3.0\n-2, 2\n-3, 3 # note\n")
    f = read_sequence(str(seq), [3])
    assert f[0][1][0] == [(-1, 1), (-1, 1), (-2, 2)]
    assert f[1][1][0] == [(-1, 1)] * 3
    # "3.0" is not a valid INTEGER for Fortran: NUM defaults to 1
    assert f[2][1][0] == [(-1, 1), (-2, 2), (-3, 3)]


def _synthetic_plan(path):
    import pydicom
    from pydicom.dataset import Dataset, FileMetaDataset
    from pydicom.sequence import Sequence
    from pydicom.uid import ExplicitVRLittleEndian, generate_uid

    meta = FileMetaDataset()
    meta.MediaStorageSOPClassUID = "1.2.840.10008.5.1.4.1.1.481.5"
    meta.MediaStorageSOPInstanceUID = generate_uid()
    meta.TransferSyntaxUID = ExplicitVRLittleEndian
    ds = Dataset()
    ds.file_meta = meta
    ds.SOPClassUID = meta.MediaStorageSOPClassUID
    ds.SOPInstanceUID = meta.MediaStorageSOPInstanceUID
    ds.RTPlanLabel = "TEST"

    def dev(t, n, first):
        d = Dataset()
        d.RTBeamLimitingDeviceType = t
        d.NumberOfLeafJawPairs = n
        d.LeafPositionBoundaries = [first + 10.0 * k for k in range(n + 1)]
        return d

    def pos(t, n, neg, pos_):
        d = Dataset()
        d.RTBeamLimitingDeviceType = t
        d.LeafJawPositions = list(neg) + list(pos_)
        return d

    beam = Dataset()
    beam.BeamNumber = 1
    beam.BeamName = "Arc 1"
    beam.TreatmentDeliveryType = "TREATMENT"
    beam.FinalCumulativeMetersetWeight = 2.0
    beam.BeamLimitingDeviceSequence = Sequence(
        [dev("MLCX1", 28, -140.0), dev("MLCX2", 29, -145.0)])
    cps = []
    # distal (28): leaf k at -10-k mm / +10+k mm; proximal (29): +-50 mm
    cp0 = Dataset()
    cp0.ControlPointIndex = 0
    cp0.CumulativeMetersetWeight = 0.0
    cp0.BeamLimitingDevicePositionSequence = Sequence([
        pos("MLCX1", 28, [-10.0 - k for k in range(28)],
            [10.0 + k for k in range(28)]),
        pos("MLCX2", 29, [-50.0] * 29, [50.0] * 29)])
    cps.append(cp0)
    cp1 = Dataset()                       # only MLCX2 changes
    cp1.ControlPointIndex = 1
    cp1.CumulativeMetersetWeight = 1.0
    cp1.BeamLimitingDevicePositionSequence = Sequence([
        pos("MLCX2", 29, [-20.0] * 29, [30.0] * 29)])
    cps.append(cp1)
    cp2 = Dataset()
    cp2.ControlPointIndex = 2
    cp2.CumulativeMetersetWeight = 2.0
    cps.append(cp2)
    beam.ControlPointSequence = Sequence(cps)
    ds.BeamSequence = Sequence([beam])
    ds.save_as(path, enforce_file_format=True)


def test_dicom_converter(tmp_path, capsys):
    import pytest
    pytest.importorskip("pydicom")
    import dicom_to_synchalc as conv

    plan = tmp_path / "plan.dcm"
    _synthetic_plan(str(plan))
    assert conv.main([str(plan), "--out", str(tmp_path / "p")]) == 0
    out = capsys.readouterr().out
    # 29-pair MLCX2 is taken as proximal (layer 1)
    assert "layer 1 = MLCX2: NL=29, WPRJ=1.0000 cm, YOFF=-14.5000" in out
    assert "layer 2 = MLCX1: NL=28, WPRJ=1.0000 cm, YOFF=-14.0000" in out
    fields = read_sequence(str(tmp_path / "p_Arc_1.seq"), [29, 28])
    assert [f[0] for f in fields] == [0.0, 0.5, 1.0]
    assert fields[0][1][0][0] == (-5.0, 5.0)
    assert fields[1][1][0][3] == (-2.0, 3.0)
    # distal positions carried forward; y flipped => pair order reversed
    assert fields[2][1][1][0] == (-3.7, 3.7)       # DICOM leaf 28
    assert fields[2][1][1][27] == (-1.0, 1.0)      # DICOM leaf 1

    assert conv.main([str(plan), "--out", str(tmp_path / "q"),
                      "--keep-y"]) == 0
    fields = read_sequence(str(tmp_path / "q_Arc_1.seq"), [29, 28])
    assert fields[0][1][1][0] == (-1.0, 1.0)
