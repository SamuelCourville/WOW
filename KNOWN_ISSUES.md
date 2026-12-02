# Known issues

Open problems found while reviewing and refactoring WOW (Nov 2026). Most change model
results when fixed, so each needs a scientific decision before it is changed. When one
is fixed, regenerate the regression reference (`regression/README.md`) and move the
entry to "Fixed" with the commit.

Line numbers refer to the code as of this file's last update.

## Bugs

None open (see "Fixed").

## Model behaviour to review

### Organic matter is inert
Macromolecular organic matter is stored in the rock as rock-bound `C_org`, `H_org`,
`N_org`, `O_org`, `S_org` (`WOW.add_organics`; default 57% of the rock's C with Orgueil IOM
stoichiometry C100 H58.8 N3.3 O18.3 S4.5; run_case.py `--organic-c-fraction`). It never
reacts: no pyrolysis, oxidation, or release of C, N, S, H to fluids (kinetic chemistry to
be implemented; the old unused `organicBreakdown`/`IOM` code in `rock/rockEquil.py` is a
starting point). Its physical properties are temporary constants
(`WOW.organic_properties`: 1400 kg/m3, 1300 J/kg/K, 0.3 W/m/K).

### Nitrogen inventory
The Demo rock has 0.417 wt% N, about 1.9x the N of the CI composition used in the Ceres
paper notebook (0.271 wt%) after scaling for its extra water; the origin of the extra N is
unclear. Perple_X has no N-bearing solid, so all inorganic N goes to the fluid: 87-93% of
the N is dissolved in water from ~26 Myr on. An NH4-bearing phyllosilicate or similar
would be needed to keep N in the rock.

### Water-rock leaching with EQ3/6 (experimental, off by default)
`WOW.eq36_leaching` (run_case.py `--leaching`): when a rock cell's EQ3/6 runs, its pore water
is equilibrated with a W:R share of its rock (`WOW.water_rock_ratio`; graphite treated as
inert, `WOW.eq36_inert_phases`) and the dissolved amount of every element except H and O
is moved between rock and water (mass-conserving). Open question: what the water
equilibrates with each call. Reacting a fresh slice of rock every call makes soluble
elements (Cl, N) accumulate with the number of calls; the current stateless version
(water in equilibrium with a W:R share of rock plus dissolved inventory) is idempotent but
pulls Perple_X-released volatiles (N, C, S) and brine Cl back into the rock. Separating
organic matter from the rock should reduce the C/N/S part; a ledger of leached amounts
carried with the water would be the principled fix.

### High-temperature water-rock chemistry
EQ3/6 is skipped above the temperature limit of the database selected by pressure (350 °C
below 0.5 kbar, 600 °C below 1.5 kbar, 900 °C below 2.5 kbar, 1000 °C above), so there is no
aqueous chemistry or leaching in hotter cells.

### EQ3/6 trigger frequency
EQ3/6 runs for a cell after a significant change since its last calculation
(`WOW.eq36_trigger`: 5 K, 5% pressure, 2% in any element's mass fraction of water or rock).
With well-mixed water the composition trigger fires for most wet cells almost every step
(512 calls in 40 steps of the Demo case); thresholds need tuning.

### Ocean chemistry: ocean cells are an HCl solution and every EQ6 run fails
The fluid Perple_X releases carries H, O, N (and a little C), but no cations; EQ3NR
balances the ocean's Cl- with H+, so the starting solution is HCl. EQ6 then cannot
dissolve the ocean's N-rich, reduced load at the ocean's temperature: it stops at its
first step with "critical redox instability" on every ocean call (330–350 per full run),
and the stored chemistry is that HCl starting solution (pH ≈ 2). Tested on one ocean
cell: the same input completes above ~6 °C (giving N2 0.43 m, NH3 0.37 m, pH ≈ 11)
and fails at or below 5 °C; without N it completes at any temperature; suppressing
N2(aq) lets it complete but turns the excess N into nitrite (0.43 m NO2-), which is not
physical. WOW holds ocean cells at ≤ 273.15 K, so every ocean call fails. Rock-water
EQ3/6 results (leached Na+, etc.) are only stored and never moved into the water. Related: pH2 is fixed at 0 for EQ3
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
most run-to-run sensitivity comes from (next item). Example: adding Cl (0.06 wt% of the
rock, as halite) tips the centre's first assemblage at 308 K from spinel to goethite;
the goethite → spinel change at the next equilibration then puts a 102 kJ/kg jump
(instead of 34) into the buffer, and the 325 K plateau lasts until 116 Myr instead of
62 Myr (centre up to 40 K cooler in between).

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

### Pore water / ocean exchange
`WOW.pore_mixing_timescale_yr` (tau) sets how fast pore water exchanges with the ocean;
the default 0 mixes all water in the body to one composition every step. It should
eventually depend on porosity and permeability. Water that moves keeps its composition
and moves as plug flow (deeper water stays deeper); the ocean is always well mixed
internally. With no mixing, deep pores fill with Cl-poor dehydration water while the
initial brine is pushed up into the ocean.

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

### Chlorine is tracked as an element
Fixed in 9e50cb2 (reference regenerated in the following commit). Cl was a global constant (0.0141 wt% of the body,
always fully dissolved). It is now an element in the rock, water and ice inventories:
initial amount and rock/ice split are parameters (`run_case.py --cl-total`, default 698
ppm of the body, CI chondrites, Lodders 2003; `--cl-rock-fraction`, default 0.9; helper
`WOW.add_element`). Rock Cl is an active Perple_X component (Cl2 → Cl transformation in
`rock/perplex_build_template.dat`; it forms halite). Cl dissolved in pore water stays
dissolved when Perple_X re-equilibrates or a cell copies its rock composition
(`WOW.dissolved_only_elements`). EQ3NR takes each cell's Cl- from its own water. Element
mass balance is now checked every step (`WOW.mass_balance_rtol`) and recorded by
`run_case.py`; all elements, Cl included, are conserved to ~1e-15 over a full run.
Until leaching is added, rock Cl stays in the rock. With the defaults the initial ice is
~7 wt% Cl (10% of the body's Cl in 0.1% of its mass).

### All radioisotopes follow their parent elements; U and Th stay with the rock
Radioisotopes were stored per cell as fixed mass fractions and rescaled by `squishRocks`
when rock moved, so their inventories drifted (+0.5% for U and Th by 4 Gyr, +1.3% with K
tracked). Now `WOW.isotope_parents` ties 40K to K, 26Al to Al, 235U and 238U to U, and
232Th to Th: `initialize_comp` turns each isotope's initial abundance into a fixed fraction
of its parent, and every step (start and end) a cell's isotope is its parent mass times
that fraction times decay (`Planet.set_tied_isotopes`). Inventories now follow pure decay
to ~1e-15. U and Th are tracked as elements in the rock (CI: 8.16 and 29.8 ppb today,
back-decayed to CAI) and listed in `WOW.rock_bound_elements` with IOM: they are never sent
to Perple_X or EQ3/6 (nor counted in EQ3/6's rock normalisation) and never dissolve. The
Demo setup no longer applies the 0.8 dilution factor; 26Al uses the rock's Al with
26Al/Al = 5e-5 at CAI (by mass, as before).

### Potassium is tracked as an element; 40K follows K
d5d9748, 1f4a8c3. K (default 544 ppm of the body, CI chondrites, Lodders 2003, all in
the rock; `run_case.py --k-total`) is an element in the rock, water and ice inventories
and an active Perple_X component (sylvite at low T, phlogopite at high T). Each cell's
40K is set every step from its K times the 40K/K ratio at that time
(`WOW.k40_k_ratio_today`), so radiogenic heat follows K, including into water. K's
element total is kept constant (40K decay to Ar/Ca, ~0.1% of K over 4.5 Gyr, is not
subtracted). K-jadeite (`kjdh`) is excluded from Perple_X: with K present it made
Cpx(HGP) fail on about half of all calls (MEEMUM error ver993); it is stable only at
multi-GPa pressures.

### Water keeps its composition when it moves
1f4a8c3. Previously every step mixed all water in the body to one composition (still
the default, `pore_mixing_timescale_yr = 0`, bit-identical). See "Pore water / ocean
exchange" above.

### Earlier fixes
See the git history on branch `baseline-setup` (9793052): rock pore-water freezing
double-counted water (`self.Aqcomp` typo), fluid top cell IndexError, KeyErrors for
elements missing from the rock or fluid composition, impurity placement, extracted-fluid
log.
