# Known issues

Open problems found while reviewing and refactoring WOW (Nov 2026). Most change model
results when fixed, so each needs a scientific decision before it is changed. When one
is fixed, regenerate the regression reference (`regression/README.md`) and move the
entry to "Fixed" with the commit.

Line numbers refer to the code as of this file's last update.

## Bugs

None open (see "Fixed").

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
with several runs or perturbed inputs. Note: perturbing only the initial temperature by
1e-9 K does not reproduce this noise (the difference is damped out, before and after the
Dec 2026 property fix); the sensitivity shows when every MEEMUM call's input changes in
the last digits. Measured noise (60–2000 Myr, rock cells): mean ~0 K, RMS ~4.6 K.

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
- Thermal conductivity of a cell is a mass-weighted arithmetic mean of rock, pore water
  and ice (and of the rock's solid phases). An arithmetic mean is an upper bound; a
  volume-weighted or geometric mean is more usual for porous rock.
- MEEMUM 6.9.0's "Solid Heat Capacity (J/K/kg)" output line is not reliable (e.g.
  5,594 J/kg/K at 600 °C, above the whole-system value even for nearly dry rock), so WOW
  computes the solid heat capacity from the solid phases' Cp(J/K) and N(g) instead.

### Other simplifications
- Undifferentiated cells melt at exactly 273.15 K (`callIceEquil`, `WOW.py:1610`).
- Differentiation is instantaneous (no flow-rate limit).
- Porosity: 0.4·exp(−P/60 MPa), zero below 5% (`WOW.py:356`).
- Rock–water EQ3/6 is skipped above 700 K (`WOW.py:256`).
- Insoluble organic matter is carried but never reacts (`organicBreakdown` in
  `rock/rockEquil.py:12` is not called).

## Fixed

### Heat capacity, conductivity and density of rock cells with pore water
Fixed in 1da0e0c (reference regenerated in the following commit). `tables/lookupProps.py` weighted the rock by
Perple_X's `Bulk_rs` wt%/100 (always 1.0) and added pore water and ice on top, so the
weights summed to more than 1 (up to 1.7); the rock's heat capacity was Perple_X's
whole-system value, which includes the fluid phase that `extractPoreFluid` had already
moved to the pore water; conductivity and density weights mixed fractions of the
Perple_X system with fractions of the cell. Heat capacity of porous rock cells was 5–40%
too high (up to ~5,000 J/kg/K under the ocean), and `cell_updateProp` reset anything
above 5,000 to 1,500. Now rock, water and ice are weighted by their mass fractions in the
cell, the rock's properties come from its solid phases only, and Cp > 5,000 J/kg/K is
only a warning. Effect on the Demo case: interior up to ~20 K warmer between 60 Myr and
2 Gyr (mean +6 K), peak central temperature 736 K instead of 729 K, early core heat
capacity ~1,000 instead of ~2,000–2,500 J/kg/K.

### Earlier fixes
See the git history on branch `baseline-setup` (9793052): rock pore-water freezing
double-counted water (`self.Aqcomp` typo), fluid top cell IndexError, KeyErrors for
elements missing from the rock or fluid composition, impurity placement, extracted-fluid
log.
