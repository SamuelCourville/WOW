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

### Reaction heat from Perple_X: remaining approximations
The reaction heat (see Fixed) assumes the assemblage at the previous temperature, with the
current composition, stands for the cell's previous state (composition changes between
equilibrations, from water moving or leaching, are not reactions); it takes Perple_X's
aggregate heat capacity as that of the assemblage with fixed phase amounts, averaged over
the two temperatures; and heat is only charged when a cell warms by more than `TempStep`
(15 K) since its last equilibration (cooling never re-equilibrates, so retrograde
reactions such as rehydration release no heat). Cells between Perple_X cells take their
grid cell's reaction heat per kg.

### The Demo's composition is too water-rich for Ceres
With the rock's free water as ice (37% of the mass) and the hydrated rock's minerals, the
Demo body starts with a radius of 517 km and a mean density of 1,620 kg/m3 (Ceres: ~470 km,
2,160 kg/m3). The rock (CI-like, 42 wt% H2O-equivalent in all) holds more water than Ceres'
density allows, or the body needs porosity or denser rock. The starting radius is set from
the 480 km input and then from the cells' densities.

### Results are sensitive to Perple_X's numerical noise
MEEMUM's answer changes at the ~1e-4 level when the last digits of its input change (its
`optimization_precision` is 1e-4). Measured with three full Demo histories (nr = 50,
PressStep 10; the default run and run_case.py `--perplex-noise-seed` 2 and 5, inputs changed
by ~1e-12), with the ice-water interface (52e0a1f), 18 Dec 2026:

| Result | Mean | Range over 3 runs |
|---|---|---|
| First ocean cell | 59.5 Myr | same step in all |
| Peak temperature (centre) | 809.1 K | 1.3 K |
| Time of the peak | 1,676 Myr | 122 Myr (see below) |
| Centre at 2 / 3 / 4 Gyr | 780 / 610 / 483 K | 8.4 / 3.5 / 2.1 K |
| Centre today | 435.2 K | 1.5 K |
| Liquid ocean today | 41.7 km | 0.7 km |
| Ice shell today | 81.8 km | 0.4 km |
| Ice shell passes 5 km | 2,236 Myr | 11 Myr |

Before ~2 Gyr the runs differ much more than these single times show: the centre cools by
20-45 K in sudden dips (probably Perple_X re-equilibrations that absorb heat; not checked) at ~1.0, ~1.4 and
~1.55-1.7 Gyr, and the dips come up to ~100 Myr earlier or later from run to run, so at a
given time the centre differs by up to 37 K (before 1 Gyr), 42 K (1-1.4 Gyr) and 51 K
(at 1.71 Gyr, where seed 5 is in a dip and the others at their peak). The spread is 8 K at
2 Gyr and at most 4 K from 2.5 Gyr on. The peak's value is robust, its time is not (seed 5
peaks at 1,599 Myr, before its last dip; the others at ~1,710 Myr, after it). Rock
re-equilibrates only after warming 15 K (`TempStep`), not continuously, which is what makes
the dips sudden, if they are reactions. Before the melting-debt fix (f5c967f) seeds 2 and 5 split for good (28 K
at 2 Gyr).

This is the noise of one setup only; for resolution see "Verification: resolution and time
step", whose nr = 50 against nr = 100 differences (e.g. 1.3 K today) are about this size.

Perturbing only the initial temperature (`--perturb-temp 1e-9`) does not measure this noise
(the difference is damped out).

### Ocean freezing pauses between cells (coarse grid)
The ocean's top cell (the ice-water interface) freezes and melts partially, so ocean and ice
thickness can be counted continuously from its ice and water (run_case.py `ocean_liquid_km`,
`ice_total_km`). But conduction treats each cell as one temperature at its centre, so the
interface sits at the centre of its cell whatever its ice fraction. In the Demo (nr = 50)
an interface cell freezes over ~250 Myr; the next cell down then does not start to freeze
for up to ~400 Myr, while the newly frozen cell above it cools. The ice shell therefore grows
in pulses, and its thickness at a given time is uncertain by up to about a cell (19 km at
nr = 50, 9.4 km at nr = 100); see "Verification". Placing the ice-water boundary inside the
interface cell for conduction would remove the pulses.

### Time step jumps from 0.1 to ~5.9 Myr at 5 Myr
`thermal/thermalConduction.py:4`: the step is fixed at 0.1 Myr before 5 Myr and set by
the stability limit after, which lands during peak 26Al heating (Tmax 196 → 305 K in one
step in the Demo case).

### Hydrothermal heat transport: a 1D parameterization
`WOW.hydrothermal` (default on; run_case.py `--no-hydrothermal`, `--permeability`): each
porous, water-filled rock layer (contiguous rock cells with porosity > 0, pore water and
T > 273.15 K) conducts Nu times faster, Nu = max(1, (Ra/Ra_crit)^exponent), with the
porous-medium Rayleigh number from the layer's thickness, the temperature difference to the
cell above it, water's expansivity and viscosity at the mean temperature, and
`WOW.hydrothermal_params` (permeability 1e-16 m^2 by default, the low end of published
estimates, set with run_case.py `--permeability`; Ra_crit = 4 pi^2; exponent 1). In the
Demo, 1e-16 never reaches the critical Rayleigh number (the 1e-14 run peaked at Ra = 112,
so 1e-16 gives ~1); 1e-14 convects weakly (Nu <= 2.8) and 1e-12 strongly (Nu <= 50). Each step's layers, Ra and Nu are in run_case.py's step_log. Open: the
permeability and its dependence on porosity, pressure and alteration (it is a single
constant); water's density and heat capacity are constants; convection only enhances
conduction (no advection of pore water or solutes, which still mix with the ocean through
`pore_mixing_timescale_yr`); layers below 0 °C or in undifferentiated material never
convect; and porosity itself is a simple pressure law (`gridCell.collapse_porosity`).

### Ocean temperature
Each ocean (a run of FLUID cells) is held at the freezing point of its water, a stand-in
for convection (`Planet.ocean_heat`, 52e0a1f). The freezing point (`calcFreezePoint`) is a
rough estimate: 1.86 K per mol of all dissolved elements per kg. In the Demo the ocean is at
267.6-271.0 K; EQ3/6 is run at 0 °C for water between 263 and 273.15 K. The ocean's heat is
carried straight to its top cell, with no heat-flux limit.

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
- Undifferentiated cells melt all at once (`callIceEquil`), at 273.15 K or, if they touch an
  ocean, at its freezing point; the melting heat is owed as latentHeat.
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
`regression/test_conduction.py` checks conduction against an analytic solution (see Fixed).
Whole-model resolution, with the ice-water interface (52e0a1f, 18 Dec 2026): the Demo at
nr = 100 (PressStep 20, so Perple_X cells sit at the same depths, and `--time-step-factor 4`;
7,873 steps, 18 min) against nr = 50:

| Result | nr = 50 | nr = 100 |
|---|---|---|
| First ocean cell | 59.5 Myr | 59.1 Myr |
| Peak temperature (centre) | 808.8 K at 1,708 Myr | 801.4 K at 1,439 Myr |
| Centre at 2 / 3 / 4 Gyr | 780 / 608 / 482 K | 760 / 604 / 480 K |
| Centre today | 434.4 K | 433.1 K |
| Seafloor, undifferentiated crust today | 342 km, 51.5 km | 337 km, 56.5 km |
| Liquid ocean, ice today | 42.0, 81.6 km | 33.4, 90.7 km |
| Ice shell starts | ~2.1 Gyr | ~1.7 Gyr |

Temperatures agree within ~4 K from 3 Gyr on (20 K at 2 Gyr, where the peaks differ in
timing); the ocean and ice differ by about a cell (see "Ocean freezing pauses between
cells"). Before 52e0a1f the nr = 100 run needed 200,000 steps: its MIXED seafloor cell
reached ~1,570 W/m/K (see `NEXT_STEPS.md`, item 2), which set the time step. Not yet tested:
smaller time steps (`--time-step-factor`, `--early-step-myr`) and PressStep alone. Figures:
`regression/outputs/figs_ice_interface/` (not in git).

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
pending reaction heat per unit mass) is an approximation. Over a full Demo history
`info_cp_reevaluation` is ~10% of radiogenic heat, most of it at ~60 Myr when the first ocean
cells melt at 273.15 K and their Cp rises from ~1,250 to ~4,200 J/kg/K; their temperature
does not change, so no heat is moved, but a definition of energy as the integral of Cp dT
would remove this term.

## Fixed

### Ice was left inside the ocean; melting and freezing were counted differently
Ocean cells froze partially (`aqStep.freeze_complex`) when below the freezing point, which
happened only in the top ocean cell, under the cold crust. When the crust above melted and
the ocean grew upward, that ice stayed inside the ocean, where nothing melted or moved it:
in the Demo (nr = 50) 1,359 of 2,059 saved ocean steps had ice below the top ocean cell, up
to 46% of a cell, for up to 2 Gyr (it was counted as ocean, and gave ocean cells heat
capacities of 2,900-4,100 J/kg/K). Melting was all at once with the heat owed (latentHeat)
while freezing was partial, so a cell could owe melting heat and freeze at the same time;
interior ocean cells could also cool below the freezing point (only heat above 273.15 K
was passed upward). Now (52e0a1f, `Planet.ocean_heat`):
- each ocean is held at the freezing point of its water; its top cell is the ice-water
  interface and the only ocean cell with ice. Heat above or below the freezing point in its
  other cells, and above it in the MIXED seafloor cell, is carried up to the interface,
  paying melting debts on the way; the interface melts ice or freezes water (by mass) to stay
  at the freezing point and passes leftover heat to the cell above;
- ice below the interface floats (trades places with water above it);
- freezing rejects the solutes of the frozen water into the ocean below (before, a nearly
  frozen cell kept a ~90% solute brine, on which EQ6 failed);
- ice cells melt partially; ice and crust cells touching an ocean melt at its freezing point
  (with 273.15 K, unmelted crust layers were left between water layers at nr = 100);
- pore water in rock cells freezes and melts partially and the cell stays ROCK (before, it
  froze all at once, the cell was taken for undifferentiated crust, and `squishRocks` lost
  ~1% of the rock when that happened below the ocean).
Melting debts are kept as debts (turning them into ice put ice in the newly formed ocean,
where settling rock was then packed into cells holding ice). Demo today, nr = 50: centre
434.4 K (was 441.1), liquid ocean 42.0 km (was 25.5 counting ice in ocean cells as ice), ice
81.6 km (was 98.8), peak 808.8 K (was 809.5); the ice shell forms from ~2.1 Gyr instead of
~0.5 Gyr. Early ocean pH is ~0.5 lower (10.3 against 10.8 at 100 Myr, with more dissolved C:
3.6e-3 against 2.8e-3 by mass), probably because the seafloor rock and pore water are 2-3 K
colder (not checked); from ~1 Gyr it is as before. Reference regenerated.

### Melting was nearly free: heat skipped what cells owed for melting
When a cell melts, the melting heat is charged as `latentHeat`, a debt that later heating
pays before the cell warms. The ocean cap (`Planet.transferHeat`) passed each ocean cell's
heat above 273.15 K straight to the cell above, without paying the debt of the ocean cell
(~120 kJ/kg left unpaid after melting) or of the crust cell above it. Crust above the
ocean therefore warmed and melted almost for free, and could be heated well above 273.15 K
before it melted (356 -> 395 -> 448 -> 505 -> 580 K, one cell per step, at nr = 100).
Melting at that temperature then raised Cp at fixed temperature and created energy, hidden
in `info_cp_reevaluation` (~20x radiogenic heat per step at nr = 100). At nr = 100 the
temperatures ran away (~1e25 K) and the run crashed at 70-82 Myr whatever the time step; at
nr = 50 it made whole crust cells melt and sink in quick succession (e.g. a cell jumped
from 246 to 333 K in one step at ~830 Myr). That cascade was the "crust cells melt and sink
at once" near miss described in the previous version of this file (26be9e0). Now (f5c967f) heat first pays
`latentHeat` (`gridCell.pay_latent`): in the ocean cap, for the ocean cell and the cell
above, and on melting (ice to fluid, undifferentiated to rock), where heat above 273.15 K
goes into the melting. Demo, nr = 50, today: ocean 44.8 km (was 22.2), ice 79.6 km (was
101.6), undifferentiated crust 51.3 km (was 30.7), seafloor 343 km (was 364), centre
441 K (was 468), peak 810 K (was 849); rock mostly 20-60 K cooler after 1 Gyr. Reference
regenerated.

### A failed EQ6 run left an ocean cell acidic for 1.45 Gyr
When EQ6 could not finish its reaction path, WOW kept the last completed step. In the Demo
with initial ice, one ocean-cell EQ6 run at ~1.65 Gyr failed at its first step, so the
kept result was EQ3NR's unreacted starting solution (only H+ and Cl-, pH 1.6, although the
water held 0.8 mol/kg N and 1.1 mol/kg C); its temperature and water then changed too
little to retrigger EQ3/6, and the cell kept that result until 3.1 Gyr (20% of all ocean
cell-steps had pH < 6). Rerun, the same water gives pH 8.8. Now an EQ6 path failure gives
no result, like an EQ3NR failure, and any cell without a result is recalculated at the next
step (`gridCell.apply_aq_result` clears it instead of counting it as completed). Retrying
showed the failures were persistent: ocean cells 41-44 failed every step from 2.7 Gyr
(4,100 cell-steps) with "critical redox instability", because the NH3 redox seed was never
added: `seed_redox` took its H from the EQ6 reactant only, and water whose H is all in H2O
(ocean water from melted ice) has none. The seed now takes missing H from the solvent
water (its O goes to the reactant; every element is conserved).

### Melting ice in a cell that already had water deleted that water
`callIceEquil` (since the original code) set the cell's water to the ice's amounts
(`waterDict[i] = IceDict[i]`) instead of adding them, so any water and solutes already in
the cell were deleted, and the melting heat was computed from the result. It never
mattered while the Demo's water started in the rock; with the water starting as ice, a
cell at the melting front held both, and at 465 Myr its melting deleted 3e19 kg of water
with 9% of the body's N, 3% of its Cl and Na, and 1% of its C (the mass-balance check
failed every step after). Now the ice is added to the water and only its melting heat is
charged. The melting and freezing branches also replaced pending latent-heat buffers
(`latentHeat = heat`, `latentFreeze = heat2`); they now add to them.

### Latent heat: Perple_X reactions, copied buffers, the primordial ice
Found with the energy budget (568f35a). (1) At each re-equilibration the change of
Perple_X's solid enthalpy times the cell's mass went into the latent-heat buffer. It
included the sensible heat of the warming, already paid through Cp (median dH/dT 1092
J/kg/K against Cp 1088), and left out the released water: the buffers absorbed 14% of all
radiogenic heat, so rock heated as if its heat capacity were about doubled (the
temperature plateaus). Now `rockEquil` equilibrates the same composition also at the
previous temperature and charges q = [h(T) - h(T_prev)] - (c(T_prev) + c(T))/2 (T - T_prev)
per kg of the equilibrated system, with h and c of the whole assemblage, fluid included:
typically 1-20 kJ/kg per 15 K step, against 30-35 kJ/kg of sensible heat. (2) Cells between
Perple_X cells copied their grid cell's whole buffers every step, replacing their own; now
they get the grid cell's new reaction heat per kg, only in steps where it ran. (3) All of
the Demo's water (42% of its mass) started in the rock composition, so its melting heat
(1.3e26 J, 8% of radiogenic heat) was never charged. Now the rock's free water starts as
ice (`WOW.free_water_to_ice`: Perple_X at 0 °C decides what the minerals hold; 37% of the
body is ice), and the rock starts with that Perple_X assemblage
(`Planet.set_initial_minerals`) instead of the "undiff" table entry, which stood for rock
with all of its water (matTrans.squishRocks no longer drops undifferentiated cells'
phases). run_case.py `--water-in-rock` restores the old setup. Consequence: 26Al no longer
melts the interior (warming to 273 K and melting the ice needs ~260 kJ/kg, 26Al gives ~180
after 4.5 Myr); it melts at ~75 Myr from long-lived isotopes.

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
water freezes. A MIXED cell keeps its type while it holds ice. Rock cells' pore water does
the same since 52e0a1f.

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
