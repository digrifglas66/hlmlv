# hlmlv — SYNCHALC: a BEAMnrc component module for the Halcyon MLC

`SYNCHALC` is an EGSnrc/BEAMnrc component module (CM) for the **dual-layer,
stacked and offset multi-leaf collimator** used on Varian's Halcyon and
Ethos ring-gantry linacs. Those machines have no jaws. Two layers of 1 cm
(projected) leaves, offset by half a leaf, are the only collimation. The
proximal layer has 29 pairs and the distal layer has 28.

The CM supports:

* one or two layers of focused-side leaves, each with its own height,
  position, pitch, offset, interleaf gap, tip shape and medium;
* rounded leaf tips (any radius ≥ half the leaf height) or flat tips focused
  on the source;
* static fields (`MODE=0`), dynamic/VMAT delivery with linear interpolation
  between control points (`MODE=1`), and step-and-shoot (`MODE=2`);
* leaf positions given as **field edges projected to isocentre**, the same
  convention as DICOM and the TPS (`IPOS=0`, which allows for the rounded
  tip), or as physical tip positions (`IPOS=1`);
* synchronisation through `BEAM_MU_INDEX`. The `SYNC` prefix makes it work
  with the other SYNC CMs, with phase-space sources that carry an MU index,
  and with DOSXYZnrc sources 20/21. BEAMnrc then also writes the MU index
  into IAEA phase-space files automatically.

```
CMs/SYNCHALC_cm.mortran        the component module (fully documented header)
CMs/SYNCHALC_macros.mortran    its macros / common block
tools/beam_build_SYNCHALC.patch  one-line patch registering SYNCHALC as a SYNC CM
tools/dicom_to_synchalc.py     DICOM RT Plan (MLCX1/MLCX2) -> sequence file
examples/                      test accelerator, static + dynamic inputs, sequence
tests/                         Python reference model of the geometry + tests
```

> **Status.** The geometry and sequencing algorithms are checked by the
> Python reference model in `tests/`, which mirrors the Mortran routines
> line by line (16 tests). The CM builds cleanly with EGSnrc `bd49a47`
> (2026-09-28) and gfortran 13.3. Checklist steps 1–5 pass on the example
> geometry; see [validation results](#validation-results). Commissioning
> against measurements of a real machine (step 6) is still up to you.

> **Machine data.** The dimensions in `examples/` are *illustrative
> placeholders*, not Varian data. Leaf heights, z-positions, tip radius,
> interleaf gaps and leaf alloy have to come from the vendor's Monte Carlo
> data package or your own measurements and commissioning.

---

## Installation

With a working EGSnrc installation (`$HEN_HOUSE`, `$EGS_HOME`, `$EGS_CONFIG`
set):

```bash
# 1. put the CM where beam_build looks for CMs
cp CMs/SYNCHALC_cm.mortran CMs/SYNCHALC_macros.mortran $HEN_HOUSE/omega/beamnrc/CMs/

# 2. register SYNCHALC as a synchronised CM, then rebuild beam_build.exe
cd $HEN_HOUSE/..            # top of the EGSnrc git checkout
git apply /path/to/hlmlv/tools/beam_build_SYNCHALC.patch
cd $HEN_HOUSE/omega/beamnrc/tools && make

# 3. build an accelerator that uses it
mkdir -p $EGS_HOME/beamnrc/spec_modules
cp examples/HALCMLC_TEST.module $EGS_HOME/beamnrc/spec_modules/
cd $EGS_HOME/beamnrc && beam_build.exe HALCMLC_TEST
cd $EGS_HOME/BEAM_HALCMLC_TEST && make
```

The patch only adds `| cmtype(i)='SYNCHALC'` to the list of SYNC CMs in
`beam_build.mortran`. Without it the CM still compiles, but
`SETCMP_<id>` is never called, so `MODE=1,2` would stay frozen on the first
control point. If `git apply` fails on your EGSnrc version, make that edit
by hand.

The BEAMnrc GUI does not know this CM. Write its input with a text editor.

### If the build fails

* `make` in `$EGS_HOME/BEAM_<accel>` re-runs `beam_build.exe` whenever the
  `.module` file or the CM sources change. It always reads the CM from
  `$HEN_HOUSE/omega/beamnrc/CMs/`. Re-copy the two files there after every
  update of this repository; a copy kept anywhere else is ignored.
* Run `make clean` and then `make` after updating, so that no stale
  `BEAM_<accel>_cm.mortran`/`_macros.mortran` are reused.
* The first real error is in `BEAM_<accel>_<machine>.mortlst` (Mortran) or
  in the first lines of the gfortran output. Later errors are usually a
  cascade.
* CM names and identifiers in the `.module` file must be upper case, at
  most 8 characters, separated by blanks.

---

## Geometry

Coordinates: **a** is the direction of leaf travel and **b** runs across the
leaves. `ORIENT=0` gives a=x, b=y; `ORIENT=1` gives a=y, b=x.

Each leaf is a convex solid bounded by:

| surface | definition |
|---|---|
| top / bottom | `z = ZMN`, `z = ZMN + ZTHICK` of its layer |
| sides | planes through the focus `(0,0,ZFOC)`. The pitch projected to `ZISO` is `WPRJ` and leaf 1 starts at projected `b = YOFF`. A physical air gap `GAP` (at the layer mid-plane) sits centred on each pitch boundary |
| tip | `RTIP > 0`: circular arc of radius `RTIP` in the a–z plane, centred at mid-height (`RTIP ≥ ZTHICK/2` is required). `RTIP ≤ 0`: flat plane through the focus |
| back | flat, a distance `LLEN` behind the tip |

There is no tongue-and-groove. The interleaf gaps are straight focused
slots, and on the Halcyon design they are covered by the other,
half-leaf-offset layer (this is checked in
`tests/test_synchalc_geom.py::test_interleaf_gap_is_covered_by_other_layer`).
Where only **one** layer blocks (for example under a distal leaf when the
proximal layer is open), a point source sees straight through that layer's
gaps. That is real single-layer interleaf leakage, and you tune it with
`GAP` (together with the focal-spot size) during commissioning. In the
same way, closed rounded-tip pairs meet at a thin seam, so park closed
pairs under leaves of the other layer, as the Halcyon itself does.

Regions: local region 1 is all the air in the CM, and every leaf is its own
region (`1 + 2·(NL1+NL2)` regions, 115 for Halcyon). ECUT, PCUT, dose zone,
LATCH bit and medium are entered once per layer.

### How tracking works

Every leaf is convex, so the part of a straight line inside a leaf is a
single interval. That interval is computed exactly by clipping against the
planes and, for rounded tips, taking the hull of the half-space and cylinder
intervals inside the layer slab. That hull is exact because the tip region
is convex when `RTIP ≥ ZTHICK/2`.

* **In a leaf**, `HOWFAR` moves the particle to the end of its interval.
* **In air**, it tests only the leaves whose projected b-range the step
  crosses, plus one on each side, because `b/(z−ZFOC)` is monotonic along a
  line. The nearest entry wins.
* If round-off leaves a particle on the wrong side of a surface, it is
  handed to the neighbouring region with a zero step. Each such step moves
  it forward by more than the tolerance, so it cannot get stuck in a loop.
* `HOWNEAR` returns a true lower bound on the distance to a surface. Inside
  a leaf it is the smallest depth below any bounding surface. Outside, it
  is the largest signed distance to any of them. It also checks the layer
  slabs and the CM faces.

---

## Input

The CM's input block follows BEAMnrc conventions: one record per line,
comma separated, with trailing text ignored. The authoritative description
is the `"I>` header in `SYNCHALC_cm.mortran`. In summary:

```
RMAX                                   (BEAMnrc: CM half-width, square)
TITLE
ORIENT, MODE, IPOS, NLAY
ZFOC, ZISO
NL, ZMN, ZTHICK                        } repeated for each layer,
WPRJ, YOFF, GAP, RTIP, LLEN            } layer 1 = most upstream
MODE=0:   NEG, POS, NUM  lines for layer 1, then layer 2
MODE>0:   full path of the sequence file ($EGS_HOME etc. expanded)
ECUT, PCUT, DOSE_ZONE, IREGION_TO_BIT  (air)
ECUT, PCUT, DOSE_ZONE, IREGION_TO_BIT  } repeated for
MEDIUM                                 } each layer
```

`NEG, POS, NUM` sets the next `NUM` leaf pairs (default 1) to tip positions
`NEG ≤ POS`. Defaults: `YOFF = 0` centres the bank, and `LLEN = 0` sets it
to `2·RMAX`.

### Sequence file (`MODE=1,2`)

```
title
NFIELDS
FIDX(1)                 cumulative MU index of control point 1 (0..1)
NEG, POS, NUM ...       layer 1 (all pairs), then layer 2 (all pairs)
FIDX(2)
...
```

Values may be separated by commas or blanks. Blank lines and lines that
start with `#` are skipped. Before each history the CM picks the MU index
`R`: it is the index already set by another SYNC CM, a source or DOSXYZnrc
if there is one, and otherwise a new random number. The control point `I`
is the one with `FIDX(I-1) < R ≤ FIDX(I)`. `MODE=1` interpolates between
control points `I-1` and `I`, and `MODE=2` uses control point `I` as is.
For a DICOM-derived sequence always use `MODE=1`: it reproduces both
sliding-window and step-and-shoot delivery exactly.

### From a DICOM RT Plan

```bash
pip install pydicom
python3 tools/dicom_to_synchalc.py plan.dcm --out plan   # -> plan_<beam>.seq
```

For each beam it prints the derived `NL / WPRJ / YOFF` of each layer, so
you can check them against the CM input. By default the device with more
leaf pairs is taken as proximal (layer 1); you can override that with
`--layers MLCX2,MLCX1`. Positions carry forward through control points
that leave a device out. IEC beam-limiting-device coordinates are mapped
right-handed with BEAMnrc's downstream z (`y = −Y_IEC`, `--keep-y` turns
this off). **Confirm the orientation with an asymmetric test field before
trusting it.** Gantry rotation is not part of the CM: for arcs, run the
plan through DOSXYZnrc source 20/21 with matching control points.

---

## Examples

`examples/HALCMLC_TEST.module` is a two-CM test accelerator (SYNCHALC, then
an air slab down to z = 100 cm). It has two inputs:

* `HALCMLC_TEST_static.egsinp`: a point source at the focus (z = 0)
  irradiating an asymmetric static field, with phase space scored at
  isocentre;
* `HALCMLC_TEST_dynamic.egsinp` + `sweep_gap.seq`: a 1 cm gap swept across
  the field (`MODE=1`). This should give a flat fluence profile, which makes
  a quick check of the interpolation. Copy `sweep_gap.seq` to
  `$EGS_HOME/BEAM_HALCMLC_TEST/`.

### Water-phantom geometry check (DOSXYZnrc, `isource = 9`)

`HALCMLC_water.egsinp` runs DOSXYZnrc with the BEAM model as a shared-library
source. Its BEAM input is `HALCMLC_TEST_dxyz.egsinp`, which sets an asymmetric
field of x −3..+1, y −3..+5 cm at isocentre. The field is asymmetric so that
a flip or rotation shows up. Phase space is scored at z = 80 cm.

The phantom is 20 × 20 × 20 cm of water at SSD 90 cm, with isocentre at a
depth of 10 cm. Voxels are 0.25 cm laterally and 1 cm in depth.

1. Build the shared library: `cd $EGS_HOME/BEAM_HALCMLC_TEST && make library`.
2. Copy `HALCMLC_TEST_dxyz.egsinp` to `$EGS_HOME/BEAM_HALCMLC_TEST/`.
3. Copy `HALCMLC_water.egsinp` to `$EGS_HOME/dosxyznrc/`.
4. Run `dosxyznrc -i HALCMLC_water -p 700icru`.

If your accelerator has a different name, change the
`BEAM_HALCMLC_TEST,HALCMLC_TEST_dxyz,700icru` line. With 2 × 10⁶ histories the
50 % edges at 9.5 cm depth were x −3.05 / +1.06 and y −3.00 / +5.00. The
geometric projection is −2.99 / +1.00 and −2.99 / +4.98, so x and y are not
swapped or mirrored. The x edges sit slightly wider because of the penumbra of
the rounded leaf tips.

All the examples use `700icru` media (`W700ICRU` leaves). Real leaves are a tungsten
alloy, so make a PEGS4 medium for the actual composition and density.

---

## Validation checklist

The Python model checks the algorithms but not the Mortran translation or
how the CM interacts with BEAMnrc. Before clinical or research use:

1. **Compile** the test accelerator. Fix any Mortran/gfortran diagnostics
   (none with the EGSnrc and gfortran versions under
   [validation results](#validation-results)).
2. **Geometry sanity**: run the static example with photons only
   (`PCUT` high or `ECUT` high) and look at the phase space at isocentre
   (beamdp fluence map). The open area must be x∈(−3,3), y∈(−5,5) at
   isocentre: the intersection of the proximal opening x∈(−5,5),
   y∈(−6.5,6.5) and the distal opening x∈(−3,3), y∈(−5,5). Outside it,
   expect only transmission, plus narrow lines of single-layer leakage
   through the distal interleaf gaps (integer y) where only the distal
   layer blocks: 3<|x|<5 for |y|<5, and |x|<5 for 5<|y|<6.5.
3. **Compare with the Python model**: for selected rays,
   `tests/synchalc_geom.py` gives the tungsten path length (`tungsten_path`).
   Compare with a pencil-beam BEAMnrc run through the same point.
4. **Electron transport**: repeat with ECUT = 0.521/0.7 MeV and check for
   `HOWFAR_..._error` messages, stuck histories (time per history) and
   energy conservation in the listing.
5. **Dynamic**: run the sweeping-gap example and check the profile is flat
   within statistics across x∈(−6,6).
6. **Commissioning**: tune `RTIP`, `GAP`, leaf density and z-positions
   against measured transmission, DLG / tip-penumbra and output factors.

## Validation results

Steps 1–5 were run on the illustrative geometry of `examples/`. Setup:
EGSnrc `bd49a47`, gfortran 13.3, 700icru data (521icru for ECUT 0.521).
The scripts are in [`validation/`](validation/). "Primaries" means photons
that reach isocentre unscattered: E = 1.25 MeV and direction pointing
back to the source.

1. **Compile**: clean, no Mortran or gfortran diagnostics, for both `make`
   (executable) and `make library` (shared library).
2. **Geometry** (20M photons, electrons deposited locally):
   * The open area is x∈(−3.03, 3.01), y∈(−5.00, 5.00). The Python model
     gives ±3.03 and ±5.01.
   * Primary counts in 25,600 bins of 0.1 cm match `exp(−μL)` with L from
     the Python model: χ²/bin 0.99 in flat regions. Totals agree to 0.5%
     in the open, penumbra and blocked regions.
   * Fitted μ/ρ = 0.0547 cm²/g for W at 1.25 MeV, consistent with the
     tabulated value without Rayleigh scattering.
   * Interleaf gaps are focused, sharp-edged and 0.026 cm wide at
     isocentre (expected 0.0254). Their transmission is 0.988 ± 0.008 of
     the geometric value.
   * The rounded-tip penumbra matches the model to within statistics,
     about ±3%, over a factor of 200 in transmission.
3. **Python vs BEAMnrc**, 12 pencil beams with 1–7.7 cm of tungsten:
   BEAMnrc's path length is a constant 0.993 × the Python value (a μ
   scale, not geometry). Pencils through gaps and the open field give
   L = 0.
   **Variant** with flat tips, ORIENT=1 and IPOS=1: the tip edge is at
   |y| = 3.0498 (expected 3.0496), sharp to 0.005 cm. The across-leaf
   edges are at ±5.006 (model ±5.009), and totals agree to 0.01%.
4. **Electrons**, run with electrons deposited locally, ECUT 0.7, ECUT
   0.521, and a 6 MeV electron beam:
   * No HOWFAR errors or EGSnrc warnings, and no stuck histories. CPU
     time per history is 3e-5 s (photons, ECUT 0.7), 2.9e-4 s (ECUT
     0.521) and 9e-4 s (electrons).
   * Energy balance (deposited + phase space) is 98.0–98.6% of the
     incident photon energy. The remainder is backscatter and lateral
     escape.
   * Closed MLC with GAP=0 vs an equivalent solid-tungsten SLABS CM
     (6 MeV electrons, EXACT boundary crossing, matched lateral extent):
     deposit in layer 1 is 5.1664 vs 5.1672 MeV/history (0.015%, within
     statistics). Backscattered energy is identical (0.827 MeV).
   * Leaf masses from `ISUMRY` agree with a Monte Carlo volume estimate to
     0.06% (layer 1) and 0.7% (layer 2, 1.6σ).
5. **Dynamic** (200M histories): the sweeping-gap profile over |x|<6
   matches the Python prediction, χ²/dof 1.06 over 48 bins. The point
   source's own cos³θ fall-off (2.5% at 13 cm) has to be divided out
   before judging flatness.
6. **Commissioning**: not done. It needs measured data for a real machine.

## Limitations

* Uniform leaf pitch within a layer (true for Halcyon). No tongue-and-groove,
  drive-screw holes or leaf-side steps.
* Leaves move along one axis. There is no per-layer collimator rotation.
* No EGS_Windows graphics output (`IWATCH=4` / `IZLAST=2`).
* At most `$MAXLF = 64` pairs per layer and `$MAXFLD = 1024` control points.
  Both can be changed in `SYNCHALC_macros.mortran`.
* In dynamic mode the dose-zone mass of the *air* region uses the
  first-field leaf positions. Leaf masses do not depend on position.

## Licence

Copyright (C) 2026 the hlmlv contributors.

This program is free software: you can redistribute it and/or modify it
under the terms of the GNU Affero General Public License as published by
the Free Software Foundation, either version 3 of the License, or (at your
option) any later version. See [`LICENSE`](LICENSE).

It is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
FOR A PARTICULAR PURPOSE. It is not a medical device and has not been
commissioned for clinical use.

The licence matches EGSnrc/BEAMnrc, which the CM is built with.
