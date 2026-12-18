# Regression baseline

`reference/demo50_200/` is the behavior of the current code: native MEEMUM 6.9.0, the
corrected rock heat capacity, conductivity and density (1da0e0c), and chlorine tracked
as an element (9e50cb2; 698 ppm of the body, now all in the rock), K tracked with 40K
following it (d5d9748), every radioisotope tied to its parent element, U and Th in the
rock, and no dilution factor (72627d1), per-cell EQ3/6 triggers and database temperature
limits with leaching off (5f4106e), inert organic matter in the rock (865c10e), and the
Demo rock's N set to the Ceres paper's CI value, 0.271 wt%, and the NH3 redox seed for EQ3/6 (fixes the
EQ6 "critical redox instability" failures), and the looser EQ3/6 trigger with the
leaching ledger code (3db71b7), and water-rock leaching on by default with W:R = 1 and all Cl
starting in the rock (5bf45c4), and EQ3/6 run at 0 °C (08051f1) for water between 263 K and 0 °C
(previously skipped; this changes only aqueous outputs in this case), pore water kept out of
the rock in cells between Perple_X cells and a mixed seafloor cell (34182df), and complete
freezing of an ocean cell without fake ice (3538eb3), and the ocean cap conserving energy
(b8cc053), heat moving with material (f919308), finite-volume conduction (dfada28), the Demo's free water starting as ice with reaction heat at
fixed composition (a1ee91a), EQ6 failures retried with the redox seed fixed (defc102), and hydrothermal heat transport
(17cc5b5; default permeability 1e-16 m^2, which does not convect in this case), and heat paying
what cells owe for melting before it warms them (f5c967f), and one ice-water interface cell
per ocean, held at its water's freezing point, with partial freezing of pore water (52e0a1f).
Regenerated 18 Dec 2026 after review of full-history comparisons. Earlier references are in
git history: before the ice-water interface at d5e4174, before the melting fix at 26be9e0, pre-refactoring at 19fff44, native MEEMUM at bc3c8e2, property fix at 6765835, chlorine
at 621a783, radioisotopes at bd6d885. It is:
the Demo.ipynb configuration (CI-like Ceres, nr=50, PressStep=10, TempStep=15 K,
start 4.5 Myr) run for 200 time steps. Any change that is not meant
to alter results must reproduce it exactly; changes that do alter results should
be explained against it.

The code is deterministic: two independent runs agree bit-for-bit in every field,
independent of the number of parallel workers. Note that results are sensitive to
Perple_X's numerical noise (see `../KNOWN_ISSUES.md`): any change in what is sent to
MEEMUM, even in the last digits, changes the output noticeably.

To compare full histories visually (e.g. before replacing the reference):

```bash
../.venv/bin/python regression/compare_figures.py --out FIGDIR old_run:Old new_run:New
```

## Options for noise, time-step and resolution studies

All are off by default (the reference and a full Demo history are then bit-identical to
before they were added).

- `--perplex-noise-seed N`: changes the last digits of every Perple_X input (relative size
  `--perplex-noise`, 1e-12), reproducibly for each seed. Several seeds measure the noise.
- `--time-step-factor F`, `--early-step-myr X`: time step after and before 5 Myr. The default
  step scales with cell thickness^2; F = 4 at nr = 100 keeps about nr = 50's steps.
- `--save-every N`: keeps and saves every Nth step only (`steps` in `scalars.npz` has their
  numbers). `step_log` in `meta.json` keeps headline values for every step.

The 200-step reference ends at ~125 Myr and contains no Perple_X reaction heat, so check
changes that should not alter results on a full history too.

## Conduction test

```bash
../.venv/bin/python regression/test_conduction.py
```

Checks the conduction step against the analytic solution for a cooling sphere on uniform
and non-uniform grids (including WOW's rock / ocean / ice geometry) and checks that energy
is conserved; exit code 0 if all pass (~25 s).

## Run and compare

```bash
cd WOW                          # this repository
../.venv/bin/python regression/run_case.py --out regression/outputs/mytest --steps 200
../.venv/bin/python regression/compare.py regression/reference/demo50_200 regression/outputs/mytest --rtol 0
```

`run_case.py` logs wall time per step and time spent in Rcrust/Perple_X and EQ3/6
(`meta.json` → `step_log`, `timers`). If the model crashes, the partial run and the
traceback are still saved. Outputs are plain numpy/pickled builtins (no WOW
classes), so they stay loadable after refactoring.

Runs share the Rcrust project file and the `aqueous/eq36_files/` working files, so
**do not run two cases at the same time**.

Cost of the reference case: originally ~345 s for 200 steps (~4.4 s per Perple_X call,
~0.5 s per EQ3/6 call, Python itself ~1%). Now ~118 s: EQ3/6 calls in a time step and
Perple_X calls on the Perple_X grid run in parallel (`WOW.parallel_workers`, env
`WOW_WORKERS`, default: number of CPU cores minus one; results do not depend on it, checked bit-for-bit
at nr=50 and nr=101). At nr=101 / PressStep=5, 200 steps take ~104 s (was ~198 s).

## Environment used for the reference (Nov 2026, Apple Silicon)

| Component | Location / version |
|---|---|
| Python | `../.venv` (Python 3.14; numpy, scipy, matplotlib, pandas, molmass, rpy2) |
| R | Homebrew R 4.6.2 |
| Rcrust | `../Rcrust/Rcrust` (version 2019-12-04); no longer used since the direct MEEMUM interface (`rock/perplex.py`) |
| Perple_X | meemum 6.9.0, native arm64 (`rock/Rcrust/data/meemum690`, with `libquadmath.0.dylib` beside it). The x86_64 6.9.1 build used for the 2025 paper is `rock/Rcrust/data/meemum` (`WOW_MEEMUM` to select it) |
| Thermodynamic data | `rock/Rcrust/data/DEW17HP622ver_elements_687_20191107.dat` |
| Solution models / options | `rock/Rcrust/data/solution_model_690.dat`, `perplex_option_687_20191118_v15.dat` |
| EQ3/6 | 39alpha `eq36` build at `../eq36/build/release/` with `aqueous/eq3_6/db/alphja39DBs` |

### Setup notes / gotchas

- **Perple_X truncates file paths at 100 characters.** Rcrust passes absolute paths,
  so data files get short names in `Rcrust/data/` (see table) and the installed
  `Projects/WOW/Inputs/WOW.txt` points at those names.
- **Rcrust headless mode** calls `install.packages()` for GUI packages (shiny,
  raster, rgeos) and fails without a CRAN mirror. `Rcrust/code/main.r` is patched to
  load them only when the GUI is launched (original kept as `main.r.orig`).
- **Native MEEMUM** needs `libquadmath.0.dylib` next to it. The copy shipped with
  Perple_X 7.2.13 has an invalid code signature (macOS kills the process); the copy in
  `rock/Rcrust/data` is re-signed ad hoc (`codesign --force -s -`) and was created without
  the download quarantine flag.
- **The bundled EQ3/6 binaries** (`aqueous/eq3_6/bin`) link Homebrew's
  `gcc/current/libgfortran`; with GCC 16 they hit a Fortran format error and then
  spin at 100% CPU instead of exiting. The 39alpha `eq36` build gives the same
  results (checked on identical inputs: same pH, same messages, differences
  ~1e-18), so it is used instead.
- EQ3/6 writes outputs to the current directory; `run_case.py` changes into this
  repository before running.
- Parallel Perple_X uses worker copies of the Rcrust installation, created
  automatically as `../Rcrust/w1 … wN/Rcrust` (code and data are symlinks to the main
  installation; only the files Rcrust/meemum write are private). Paths are kept short
  because meemum also writes `<data dir>/parse_meem_seismic_data.txt`, which must stay
  under 100 characters. Safe to delete; they are recreated on the next run.
- Directory locations are set at the top of `WOW.py` and can be overridden with
  `WOW_RCRUST_DIR`, `WOW_EQ36_BIN_DIR`, `WOW_EQ36_DB_DIR`.

## Cross-check against Demo.ipynb's saved figures

Qualitatively the same: radius grows 476 → ~505 km at ~15 Myr, ocean forms at
~17 Myr, ice shell appears ~100 Myr, interior ~305–350 K over 10–100 Myr.
Rock–water pH at depth index 35: 8.71 at 20 Myr (Demo ~8.7), 8.46 at 46 Myr
(Demo ~8.45), drifting to ~7.8 by 190 Myr (Demo ~7.7–8.2).

## Known behaviors captured in the baseline (not yet fixed, on purpose)

- Ocean cells (43–48) are essentially H2O + N + the hard-coded Cl, giving an
  HCl-like solution (pH ≈ 1.7–1.9); EQ6 reports "critical redox instability" and
  "Reaction path tracing has failed". The Demo notebook never plotted ocean cells.
  This happens on **every** ocean EQ6 call (90 of 348 EQ3/6 calls in the reference);
  the ocean chemistry in the reference comes from the last completed EQ6 step.
- EQ3NR fails to converge once (rock cell 29, step 9, 36.9 °C, 1064 bar, 1 kb
  database); that cell gets no aqueous results for that step. The failure is
  numerical: the same input converges at 10, 20, 45, 60 °C or with the 500 bar
  database.

Soft failures like these are now printed (first few of each kind) and counted;
`run_case.py` stores the counts and examples in `meta.json["diagnostics"]`.
- The time step is a fixed 0.1 Myr until 5 Myr, then jumps to ~5.9 Myr in one step
  during peak 26Al heating (Tmax 196 → 305 K in a single step).
- `cell.pH` stores EQ6's full reaction-path pH array; `scalars.npz` keeps its last
  value and `dicts.pkl.gz["pH_path"]` keeps the whole array.
