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

### Nitrogen has no solid host
Perple_X has no N-bearing solid, so all inorganic N goes to the fluid and ends up
dissolved (87-93% of the inorganic N from ~26 Myr on, in the Demo before d15547f). An
NH4-bearing phyllosilicate or similar would be needed to keep N in the rock. (The Demo
rock's N was 0.417 wt%, ~1.9x the Ceres paper's CI value; it is now 0.271 wt%, d15547f.)

### Water-rock leaching with EQ3/6 (on by default)
`WOW.eq36_leaching` (default on; run_case.py `--no-leaching` turns it off): when a rock
cell's EQ3/6 runs, its pore water's native dissolved load (from Perple_X, melted ice, ...)
is equilibrated in full with a W:R share (`WOW.water_rock_ratio`, default 1, a placeholder)
of the rock-derived inventory: rock (graphite and rock-bound elements excluded) plus what
the water already leached. The leached part is kept in the water as "<el>_lch" (a ledger
that moves with the water and ice) so only rock-derived material returns to the rock, and
repeating the calculation gives the same answer. Ice that melts in a rock cell picks up
its solutes this way. Open: the W:R value; equilibrium vs kinetics.

### High-temperature water-rock chemistry
EQ3/6 is skipped above the temperature limit of the database selected by pressure (350 °C
below 0.5 kbar, 600 °C below 1.5 kbar, 900 °C below 2.5 kbar, 1000 °C above), so there is no
aqueous chemistry or leaching in hotter cells (a skipped cell's earlier results are
cleared; counted as "hot:rock" in run_case.py's `meta.json` → `eq36_skips`).

### Sub-zero brine chemistry (future)
The EQ3/6 databases start at 0 °C, but ocean water near the ice shell is often colder (in
the Demo full history, ~27% of ocean cell-steps are 263–273 K brine, ~12% below 263 K).
Stopgap: water between `WOW.eq36_min_temperature` (263 K) and 0 °C is calculated at 0 °C
("clamped" in `eq36_skips`), which ignores how solubilities and speciation change as it
cools; colder water gets no aqueous chemistry ("cold"). Needs a low-temperature brine
model (a Pitzer database valid below 0 °C, or FREZCHEM), which would also handle salt
precipitation as the ocean freezes.

### Ocean chemistry: cations only from leaching
The fluid Perple_X releases carries H, O, N (and a little C), but no cations. With leaching
(default) the ocean gets them from pore water that reacted with rock (Demo today: Na 0.48,
Cl 0.07, N 15 mol/kg; pH ~10, NH3-rich). With `--no-leaching` its Cl- is balanced by H+
in EQ3NR (an HCl starting solution) and EQ6 reacts in the N-rich, reduced load. Ocean
EQ3/6 itself does not react with rock; below 0 °C it is calculated at 0 °C or skipped
(see "Sub-zero brine chemistry"), and pH2 is fixed at 0 for EQ3.

### EQ3NR non-convergence
29–55 times per full run, EQ3NR's solver diverges (e.g. 36.9 °C, 1064 bar, 1 kb
database) and the cell gets no aqueous result for that step. The same input converges
at slightly different temperatures or with the 500 bar database, so a retry (nudge T,
or neighbouring database) would likely recover a result.

### Latent heat is wrong in three ways (energy is conserved only relative to it)
The energy budget closes to 1e-10 of radiogenic heat (dfada28), but it takes the latent
terms as physical, and they are not right (Demo full history, full_V):
- Perple_X reactions double-count sensible heat. At each re-equilibration the change of
  Perple_X's solid specific enthalpy, times the whole cell's mass, goes into a buffer that
  must be paid off before the temperature rises (`gridCell.cell_equilibrate`). That
  enthalpy change includes the sensible heat of the warming since the last equilibration,
  already paid through Cp: the median dH/dT of these steps is 1092 J/kg/K, the cell's Cp
  (1088). The buffers absorbed 2.2e26 J (14% of radiogenic heat; 13% through cells that
  copy their grid cell's buffer), more than the 1.25e26 J it took to warm the rock cells
  from their first equilibration to their peak, so rock heats as if its heat capacity were
  roughly doubled. This makes the temperature plateaus (e.g. 327 K at ~26-90 Myr) and much
  of the run-to-run sensitivity (a 102 kJ/kg jump instead of 34 when Cl tips the centre's
  first assemblage). A few steps are real reactions (dH/dT of 6000-8300 J/kg/K at 26 Myr
  and at 1.0-1.5 Gyr in the core, antigorite breakdown), but even these use the solid
  enthalpy only (the released water's enthalpy is left out) per kg of solid times the
  cell's total mass.
- Cells between Perple_X cells copy their grid cell's whole buffer (per unit mass),
  replacing their own, rather than the new reaction heat only (`latent_copied`).
- The primordial ice never pays its latent heat. In the Demo all of the body's water
  (42% of its mass) starts in the rock composition, not as ice (initial ice 0.1%). Its
  melting heat, 1.3e26 J (8% of radiogenic heat), is never charged: undifferentiated cells
  warm from 196 K to 308 K in one step (5.1 -> 11 Myr) with no pause at 273 K
  (`latent_melt` books 3e23 J).
Freezing and melting of ocean, ice and the mixed seafloor cell are consistent (334 kJ/kg,
direct or through buffers). Fixing the above needs: the reaction enthalpy at fixed
temperature (Perple_X enthalpy change minus Cp dT, with the fluid's enthalpy and a
consistent mass basis), copying only the new reaction heat, and the primordial water as ice
(or charging its melting heat when undifferentiated material first passes 273 K).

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

### Ocean temperature cap
Ocean cells (and the MIXED seafloor cell) are held at 273.15 K, a stand-in for convection;
the cap ignores the freezing-point depression computed elsewhere. Its excess heat now goes
upward as energy (see Fixed).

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
- Insoluble organic matter is carried but never reacts (`organicBreakdown` in
  `rock/rockEquil.py:12` is not called).

### Equilibrium N and C speciation at low temperature; no NH4-bearing solid
EQ3/6 equilibrates the ocean and pore water fully, so at 0-100 °C it converts NH4+/NH3 to
N2(aq) (up to ~0.8 mol/kg in the Demo) and CO2/HCO3- to methane, and forms metastable
organic species (methionine, acetamide, urea, acetate, formate). At these temperatures
those reactions are strongly inhibited kinetically, so the predicted water is probably too
reduced and too N2-rich. Options: suppress the kinetically inhibited species in EQ3/6 (or
decouple the N2/NH4+ and CH4/CO2 couples), or impose redox constraints. Related: Perple_X
has no NH4-bearing solid, while Ceres's surface shows ammoniated phyllosilicates, so nearly
all inorganic N is forced into the water (see "Nitrogen has no solid host"); an NH4-bearing
phyllosilicate is needed.

### Verification: resolution and time step
`regression/test_conduction.py` checks conduction against an analytic solution (see Fixed),
but there is no convergence study of the whole model in the number of cells, the Perple_X
grid spacing (`PressStep`) or the time step. Perple_X
noise (~4.6 K RMS) is comparable to several physical effects, so differences between runs
need noise estimates (small ensembles with `--perturb-temp`) before they are interpreted.

### Energy budget: what it measures
`Planet.energy_log` (20f310a; run_case.py `energy_<term>` arrays and `energy_totals`) splits
each step's energy change into physical terms (radiogenic, latent_*, surface_*) and
residuals (residual_*, energy the model's own operations gain or lose). Energy is
M*Cp*T plus the latent-heat buffers. Re-evaluating Cp at fixed temperature when a cell's
composition changes (dehydration, melting, water moving in or out) changes M*Cp*T without
being an energy change (a reaction's energy is its enthalpy, carried by latent_reaction),
so it is reported as `info_cp_reevaluation` and left out of `residual_total`. Whether
latent_reaction (Perple_X enthalpy differences) captures reaction enthalpies fully is not
checked. `latent_copied` (cells between Perple_X cells inheriting their grid cell's
pending reaction heat per unit mass) is an approximation.

## Fixed

### The conduction scheme was consistent only for equal cell thicknesses
`ThermalConduction.thermalCondStep` solved kappa (T'' + 2T'/r) with second-derivative
weights from the product of two cell thicknesses, the spherical term with the cell index as
r/dr, and not in conservative form. On WOW's grid (8.4 km rock cells, ~22 km ocean and ice
cells) it did not converge to the analytic cooling-sphere solution (7% error at any
resolution) and lost or gained 20-50% of the heat in that test; in the Demo its energy
residual was +-4% of radiogenic heat over Gyr windows. It is replaced by a finite-volume
step (`ThermalConduction.finiteVolumeStep`, `WOW.conduction_scheme = "finite_volume"`): each
cell's heat changes by the heat through its faces (4 pi r^2, the two half-cells in series),
so energy is conserved exactly and any thicknesses are handled; it is implicit (backward
Euler) and uses the same time steps. `regression/test_conduction.py` checks convergence on
uniform, non-uniform and WOW-like grids and energy closure; run_case.py
`--legacy-conduction` selects the old scheme.

### Heat did not move with material
When `matTrans.differentiate` moved rock and water between cells, each cell kept its
temperature, so the heat of the moved material was not conserved (-0.3% of radiogenic heat
in the first 85 Myr of the Demo, mostly at differentiation). Now `Planet.move_material_heat`
sets each cell's temperature from the heat of the rock and water it received: rock by its
in-order compaction, water by its net movement (`WOW.move_heat_with_material`; run_case.py
`--keep-cell-temperature` restores the old behaviour). The mixing of dissolved species
between pore water and the ocean moves no heat: with the default well-mixed water, moving
heat with it would amount to infinitely fast hydrothermal circulation through the whole
interior (it cooled the rock under the ocean by up to 45 K by 85 Myr). Heat transport by
circulating water is to be added as its own process.

### The ocean cap destroyed heat
`Planet.transferHeat` capped each ocean cell at 273.15 K inside the per-cell loop and added
the excess temperature to the cell above, whose temperature was then reset from the
conduction result when the loop reached it: the heat sent upward was destroyed (22% of all
radiogenic heat over a Demo history, found with the energy budget, 20f310a). It was also
passed on as a temperature change, ignoring the cells' different masses and heat
capacities (+5.8%). The cap now runs after all cells have taken their conduction step and
passes the excess upward as energy (M*Cp*dT), so heat crosses the ocean to the base of the
ice shell, or is lost at the fixed-temperature surface cell (which no longer has its
temperature changed).

### The seafloor cell froze and melted all at once
Pore water in rock cells freezes all at once (`aqStep.simple_freeze`) and the ice of an
undifferentiated (rock + ice) cell melts all at once above 273.15 K (`callIceEquil`).
Applied to the MIXED seafloor cell, this made it freeze (3.86 Gyr), melt again (4.07 Gyr)
and refreeze (4.21 Gyr) in the Demo, and a frozen seafloor cell became UNDIFF. Now a MIXED
cell freezes and melts partially at the freezing point of its water
(`gridCell.mixed_phase_change`, called in `Planet.transferHeat` before the ocean cap): it
freezes just enough water to warm back to the freezing point, or melts just enough ice to
cool back to it; solutes stay in the liquid and are trapped in the ice only if all of the
water freezes. A MIXED cell keeps its type while it holds ice. Rock cells still freeze
their pore water all at once.

### Freezing an ocean cell completely made fake ice and negative impurities
When the last of an ocean cell's water froze (`aqStep.freeze_complex`), the mass of its
solutes was added to the ice as H2O as well as rejected as impurities, balanced by negative
H and O among the impurities, which then removed real water from the ocean cell receiving
them (2.9e16 kg over a Demo history, six times). When no ocean cell was left, the
impurities, negative water included, went into the top (surface) cell. Now the ice gets the
cell's H and O and everything else is rejected; impurities go to the lowest ocean cell,
else the MIXED seafloor cell, else they stay in the ice at the freezing front (warning
`impurities_into_ice`).

### Pore water stored as rock in cells between Perple_X grid cells
Only every `PressStep`-th cell runs Perple_X; the cells in between copy its mineral list.
`Planet.copyRockComp` (since the original code) also merged all of their pore water into
their rock, and the fluid was then extracted at the grid cell's fluid fraction, so a cell
with more pore water than its grid cell kept the difference in its rock as H and O with no
mineral to hold it. In the Demo full history this held 12% of the body's water by 4.5 Gyr
(about 15 times the present ocean), mostly in the rock cell under the ocean, which had
~60 wt% H2O-equivalent from 53 Myr on. Now pore water is not merged:
`Planet.releaseLikeGridCell` brings each copied cell's rock to its grid cell's solid
composition for the fluid elements (relative to the other elements), releasing any excess
to its pore water and taking up a deficit only from its own pore water.

That water was hiding a discretization problem: with fixed-mass cells, one cell straddles
the seafloor and holds rock, pore water and the bottom of the ocean (65-94% water in the
Demo). As a rock cell its water got no ocean treatment and conducted at 0.7-1.3 W/m/K, a
warm insulating layer (centre 74 K hotter today). Such a cell is now MIXED
(`cellTypes.MIXED`): water beyond what its pores hold (`gridCell.pore_capacity`, porosity as
a mass fraction, as `squishRocks` fills rock cells) is more than
`WOW.mixed_cell_min_ocean_fraction` (0.1) of its mass. A MIXED cell is held at the ocean's
temperature (the 273.15 K cap of ocean cells, excess heat sent upward), conducts through its
rock part only (`gridCell.mixed_conductivity`), and otherwise follows the rock path (Perple_X
or copied minerals, rock EQ3/6 with all its water, simple freezing).

### Ocean cells below 0 °C silently had no chemistry
Since 5f4106e EQ3/6 was skipped outside its database's temperature range without any
record, and the skip counted as a completed calculation: the cell's results were erased
and it was not recalculated until it changed by 5 K or 10% in composition (one ocean cell
went 621 steps without a pH), while other cold cells kept a stale pH from when they were
warmer. ~40% of ocean cell-steps in a full run were affected. Now skips are counted
(`WOW.eq36_skip_counts`), a skipped cell is recalculated as soon as it is back in range,
and 263 K to 0 °C water is calculated at 0 °C.

### EQ6 "critical redox instability" failures (ocean at 0 °C, some rock cells)
EQ3NR's starting solution had no redox couple (every redox species at 1e-19 m), so EQ6
could not add a reducing reactant: its first step failed and WOW kept the unreacted
starting solution (an HCl solution, pH ~2, for the ocean). All 38 failures of a full run
(ocean cells at 0 °C, rock cells at 5-35 °C) were this. A trace of NH3(aq) (1e-6 m,
`aqStep.REDOX_SEED_MOLAL`, taken from the reactant) in the starting solution fixes them;
results do not depend on the seed size.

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
ppm of the body, CI chondrites, Lodders 2003; `--cl-rock-fraction`, default 1.0 (all in the rock; was 0.9); helper
`WOW.add_element`). Rock Cl is an active Perple_X component (Cl2 → Cl transformation in
`rock/perplex_build_template.dat`; it forms halite). Cl dissolved in pore water stays
dissolved when Perple_X re-equilibrates or a cell copies its rock composition
(`WOW.dissolved_only_elements`). EQ3NR takes each cell's Cl- from its own water. Element
mass balance is now checked every step (`WOW.mass_balance_rtol`) and recorded by
`run_case.py`; all elements, Cl included, are conserved to ~1e-15 over a full run.
Rock Cl reaches the water by leaching. (With 10% of the Cl in the ice, the old default,
the ice was ~7 wt% Cl with no cation; the first melt was ~2 mol/kg HCl and EQ3NR failed
on 4 cells at step 8. All Cl now starts in the rock.)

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
