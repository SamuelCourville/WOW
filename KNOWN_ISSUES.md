# Known issues

Open problems found while reviewing and refactoring WOW (Nov 2026). Most change model
results when fixed, so each needs a scientific decision before it is changed. When one
is fixed, regenerate the regression reference (`regression/README.md`) and move the
entry to "Fixed" with the commit.

Line numbers refer to the code as of this file's last update.

## Bugs

### Heat capacity of rock cells with pore water is overestimated
`tables/lookupProps.py:84` (`calcHeatCap`), `WOW.py:328`

The rock contribution is weighted by Perple_X's `Bulk_rs` wt% / 100, which is always
1.0, no matter how much of the cell is rock. Pore water (`AqComp`) and ice are then
added with their own mass fractions, so the weights sum to more than 1. The rock cell
under the ocean reaches Cp ≈ 4,900–5,000 J/kg/K in the Demo case (expected ~1,000–2,500).
Perple_X's bulk heat capacity also includes its fluid phase, which `extractPoreFluid`
has already moved into `AqComp`, so that water may be counted twice.

`cell_updateProp` then resets any Cp above 5,000 to 1,500 (a 70% drop), which hides
the problem and makes results jump when a run lands either side of the cap: with
native MEEMUM 6.9.0 that cell is reset 87 times between 49 and 86 Myr. The same
weighting is used for thermal conductivity (`calcThermalCond`), where per-phase
weights do sum to the rock fraction but the cell total is not normalised, and for
density (`calcDens`, which does normalise).

Fix: weight rock by `RockMass / M` (or normalise all weights), decide whether
Perple_X's bulk Cp should exclude the fluid, and remove the 5,000 cap once values
are sensible.

## Model behaviour to review

### Ocean chemistry: ocean cells are an HCl solution and every EQ6 run fails
The fluid Perple_X releases carries H, O, N (and a little C), but no cations, while
`timeStep` (`WOW.py:581`) adds a fixed Cl concentration (0.0141 wt% of the body, all
assumed dissolved). Ocean cells come out at pH ≈ 1.7–1.9, and EQ6 stops with "critical
redox instability" on every ocean call (330–340 per full run); the stored ocean
chemistry is from the last completed EQ6 step. Related: pH2 is fixed at 0 for EQ3
(`aqStep.py:327`), water:rock ratio is fixed at 1 (`WOW.py:245`), and ocean EQ3/6 is
skipped below 263 K (`aqStep.py:42`).

### EQ3NR non-convergence
29–55 times per full run, EQ3NR's solver diverges (e.g. 36.9 °C, 1064 bar, 1 kb
database) and the cell gets no aqueous result for that step. The same input converges
at slightly different temperatures or with the 500 bar database, so a retry (nudge T,
or neighbouring database) would likely recover a result.

### Latent heat from Perple_X enthalpy, and the temperature plateaus
`WOW.py:275`: the change in Perple_X's (solid) enthalpy between equilibrations, times
cell mass, goes into a latent-heat buffer that must be paid off before the temperature
rises. Perple_X enthalpy includes sensible heat, so warming may be counted twice (once
through Cp, once in the buffer). This produces the temperature plateaus in the interior
(e.g. 325 K at 45–80 Myr in the Demo case), and the timing of the plateaus is where
most run-to-run sensitivity comes from (next item).

### Results are sensitive to Perple_X's numerical noise
MEEMUM's answer changes at the ~1e-4 level when the last digits of T or P change (its
`optimization_precision` is 1e-4). The model amplifies this: runs that differ only in
the last digits sent to MEEMUM differ by up to ±23 K in interior temperature (RMS ~3 K)
over a full history, and whether the Demo case still has an ocean at 4.567 Gyr flips
between such runs. Conclusions that depend on details at this level should be checked
with several runs or perturbed inputs.

### Time step jumps from 0.1 to ~5.9 Myr at 5 Myr
`thermal/thermalConduction.py:4`: the step is fixed at 0.1 Myr before 5 Myr and set by
the stability limit after, which lands during peak 26Al heating (Tmax 196 → 305 K in one
step in the Demo case).

### Heat conduction scheme assumes a uniform grid
`thermal/thermalConduction.py:40-42`: the spherical term uses the cell index `i` as
r/Δr, which holds only for equal cell thickness; `updateBulk` makes cells unequal.

### Ocean temperature clamp does not conserve energy
`WOW.py:822`: ocean cells above 273.15 K are reset to 273.15 K and the excess
temperature (not energy) is added to the cell above, ignoring differences in mass and
Cp. The clamp also ignores the freezing-point depression computed elsewhere.

### Simplified chemistry conversions
- `aqStep.py:228` `calcFreezePoint`: freezing-point depression from Kf = 1.86 with every
  non-water element counted as a separate solute particle.
- `aqStep.py:376, 390`: weight-to-molality conversions are approximate (comments in the
  code say so).
- Fluid and ice properties assume pure water (`lookupProps.py:70, 76`).
- Thermal conductivity is a mass-weighted arithmetic mean (an upper bound) and ignores
  porosity.

### Other simplifications
- Undifferentiated cells melt at exactly 273.15 K (`callIceEquil`, `WOW.py:1610`).
- Differentiation is instantaneous (no flow-rate limit).
- Porosity: 0.4·exp(−P/60 MPa), zero below 5% (`WOW.py:356`).
- Rock–water EQ3/6 is skipped above 700 K (`WOW.py:256`).
- Insoluble organic matter is carried but never reacts (`organicBreakdown` in
  `rock/rockEquil.py:12` is not called).

## Fixed

See the git history on branch `baseline-setup` (9793052): rock pore-water freezing
double-counted water (`self.Aqcomp` typo), fluid top cell IndexError, KeyErrors for
elements missing from the rock or fluid composition, impurity placement, extracted-fluid
log.
