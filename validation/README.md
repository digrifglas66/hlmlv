# Validation scripts

These scripts reproduce the results in the main README's
[validation results](../README.md#validation-results). They need:

* a configured EGSnrc, with `EGS_HOME`, `EGS_CONFIG` and `HEN_HOUSE` set and
  the EGSnrc `bin` directories on `PATH`;
* the example accelerator built (`BEAM_HALCMLC_TEST`, from
  `examples/HALCMLC_TEST.module`);
* for step 4 only, a reference accelerator made of one SLABS CM:
  `CM names: SLABS` / `Identifiers: REF`, built as `BEAM_SLABREF`;
* numpy.

Run them from this directory, in this order:

| Script | Checklist step | What it does |
|---|---|---|
| `step2.py`, `step2a.py`, `step2c.py`, `step2b.py` | 2 | static field, photons only; map of unscattered primaries at isocentre vs `exp(-mu L)` from the Python model |
| `step3.py` | 3 | pencil beams: BEAMnrc path length vs Python `tungsten_path` |
| `step4.py A B C`, `step4a.py` | 4 | energy balance with electrons deposited locally, ECUT 0.7, ECUT 0.521 (`step4a.py v4A:2000000:1.25 ...`) |
| `step4d.py` | 4 | 6 MeV electron beam into the leaves |
| `step4f.py mlc`, `step4f.py ref` | 4 | closed MLC with GAP=0 vs an equivalent solid SLABS reference (electrons) |
| `step5.py`, `step5b.py` | 5 | sweeping-gap profile vs the Python prediction |
| `stepV.py run` | 2, 3 | variant: flat tips, ORIENT=1, IPOS=1 |

Four jobs run in parallel. On 4 cores the whole set takes about 30 minutes.

When you write BEAMnrc input from a script, format the numbers (`%.6f`).
BEAMnrc misreads long float representations such as `0.7620000000000001`
on the source line.
