#!/usr/bin/env python3
"""Convert DICOM RT Plan beams with stacked MLCs (e.g. Varian Halcyon /
Ethos, beam limiting devices MLCX1 and MLCX2) into SYNCHALC leaf
sequence files.

    python3 dicom_to_synchalc.py plan.dcm --out myplan
    -> myplan_<beam>.seq   (one per beam)

Conventions
-----------
* DICOM leaf positions are in mm in the IEC BEAM LIMITING DEVICE system
  at the isocentre plane; they are written in cm, i.e. as projected
  positions (use IPOS=0 in the CM input).
* For each leaf pair, NEG is the leaf of bank 1 (IEC subscripts 1xx,
  negative X) and POS the leaf of bank 2 (2xx).
* IEC BLD z points towards the source while BEAMnrc z points away from
  it.  By default the right-handed mapping x = X_IEC, y = -Y_IEC is used,
  which reverses the order of the leaf pairs.  Use --keep-y to keep
  y = Y_IEC.  Always check the orientation with an asymmetric test field.
* Layer order: SYNCHALC layer 1 is the most upstream (proximal) one.
  By default the device with MORE leaf pairs is taken as proximal (true
  for Halcyon: 29 proximal pairs, 28 distal).  Override with
  --layers MLCX2,MLCX1 (upstream first).
* The MU index of each control point is CumulativeMetersetWeight divided
  by FinalCumulativeMetersetWeight.  Use MODE=1 (dynamic): it reproduces
  both sliding-window and step-and-shoot deliveries exactly.
* Gantry/collimator motion is not handled by the CM; for arcs use the
  sequence with DOSXYZnrc source 20/21 and matching control points.

Requires pydicom.
"""

import argparse
import re
import sys


def _layer_devices(beam, order):
    devs = {}
    for d in beam.BeamLimitingDeviceSequence:
        t = str(d.RTBeamLimitingDeviceType).upper()
        if t.startswith("MLCX") or t.startswith("MLCY"):
            bounds = [float(b) for b in d.LeafPositionBoundaries]
            devs[t] = {"n": int(d.NumberOfLeafJawPairs), "bounds": bounds}
    if not devs:
        raise SystemExit(f"beam {beam.BeamNumber}: no MLC devices found")
    if order:
        names = [n.strip().upper() for n in order.split(",")]
        missing = [n for n in names if n not in devs]
        if missing:
            raise SystemExit(f"beam {beam.BeamNumber}: devices {missing} "
                             f"not in plan (have {sorted(devs)})")
    else:
        names = sorted(devs, key=lambda n: (-devs[n]["n"], n))
    return names, devs


def _layer_geometry(dev, flip_y):
    """Derived NL, WPRJ, YOFF (cm) in BEAMnrc coordinates."""
    b = [x / 10.0 for x in dev["bounds"]]
    if flip_y:
        b = sorted(-x for x in b)
    widths = [b[i + 1] - b[i] for i in range(len(b) - 1)]
    uniform = max(widths) - min(widths) < 1e-4
    return {"nl": dev["n"], "wprj": widths[0], "yoff": b[0],
            "uniform": uniform, "bounds": b}


def convert_beam(beam, order=None, flip_y=True):
    names, devs = _layer_devices(beam, order)
    final = float(getattr(beam, "FinalCumulativeMetersetWeight", 1.0) or 1.0)
    current = {}
    fields = []
    for cp in beam.ControlPointSequence:
        for p in getattr(cp, "BeamLimitingDevicePositionSequence", []):
            t = str(p.RTBeamLimitingDeviceType).upper()
            if t in devs:
                current[t] = [float(x) / 10.0 for x in p.LeafJawPositions]
        missing = [n for n in names if n not in current]
        if missing:
            raise SystemExit(f"beam {beam.BeamNumber}: control point "
                             f"{cp.ControlPointIndex} has no positions for "
                             f"{missing} and no earlier control point did")
        idx = float(cp.CumulativeMetersetWeight) / final
        layers = []
        for n in names:
            npair = devs[n]["n"]
            pos = current[n]
            if len(pos) != 2 * npair:
                raise SystemExit(f"{n}: expected {2*npair} positions, "
                                 f"got {len(pos)}")
            pairs = list(zip(pos[:npair], pos[npair:]))
            if flip_y:
                pairs.reverse()
            layers.append(pairs)
        fields.append((idx, layers))
    geom = [dict(_layer_geometry(devs[n], flip_y), name=n) for n in names]
    return fields, geom


def write_sequence(path, title, fields):
    with open(path, "w") as f:
        f.write(title[:80] + "\n")
        f.write(f"{len(fields)}\n")
        for k, (idx, layers) in enumerate(fields, 1):
            f.write(f"# control point {k}\n{idx:.8f}\n")
            for L, pairs in enumerate(layers, 1):
                f.write(f"# layer {L}\n")
                for neg, pos in pairs:
                    f.write(f"{neg:.4f}, {pos:.4f}, 1\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("rtplan", help="DICOM RT Plan file")
    ap.add_argument("--out", default=None,
                    help="output prefix (default: input name)")
    ap.add_argument("--beam", action="append",
                    help="beam number or name to convert (repeatable); "
                         "default: all treatment beams")
    ap.add_argument("--layers", default=None,
                    help="device types, upstream first, e.g. MLCX2,MLCX1")
    ap.add_argument("--keep-y", action="store_true",
                    help="do not flip y (default maps y = -Y_IEC)")
    args = ap.parse_args(argv)

    import pydicom
    ds = pydicom.dcmread(args.rtplan)
    prefix = args.out or re.sub(r"\.dcm$", "", args.rtplan, flags=re.I)
    done = 0
    for beam in ds.BeamSequence:
        if getattr(beam, "TreatmentDeliveryType", "TREATMENT") != "TREATMENT":
            continue
        name = str(getattr(beam, "BeamName", "") or beam.BeamNumber)
        if args.beam and str(beam.BeamNumber) not in args.beam \
                and name not in args.beam:
            continue
        fields, geom = convert_beam(beam, args.layers, not args.keep_y)
        safe = re.sub(r"[^A-Za-z0-9_.-]", "_", name)
        out = f"{prefix}_{safe}.seq"
        title = f"SYNCHALC sequence: plan {getattr(ds, 'RTPlanLabel', '')} " \
                f"beam {beam.BeamNumber} {name}"
        write_sequence(out, title, fields)
        done += 1
        print(f"{out}: {len(fields)} control points")
        for L, g in enumerate(geom, 1):
            note = "" if g["uniform"] else \
                "  WARNING: non-uniform leaf widths are not supported"
            print(f"  layer {L} = {g['name']}: NL={g['nl']}, "
                  f"WPRJ={g['wprj']:.4f} cm, YOFF={g['yoff']:.4f} cm{note}")
    if not done:
        print("no beams converted", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
