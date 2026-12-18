# Next steps

Where WOW stands after the December 2026 overhaul (branch `baseline-setup`), and what to
do next, in order of priority. Details of every open issue are in `KNOWN_ISSUES.md`;
the regression baseline and tests are described in `regression/README.md`.

## State of the model

- Mass is conserved and checked every step (all elements, ~1e-13 over a full history).
- Energy is conserved and audited every step (`Planet.energy_log`; residual ~1e-10 of
  radiogenic heat): conduction is finite-volume (verified against an analytic solution,
  `regression/test_conduction.py`), heat moves with material, the ocean cap passes energy,
  latent heat is charged for melting the primordial ice and for Perple_X reactions at
  fixed composition (sensible heat no longer double-counted), and is paid before heat
  warms a cell (f5c967f).
- Each ocean is held at the freezing point of its water, with one ice-water interface cell
  at its top that freezes and melts partially; pore water in rock does the same (52e0a1f).
- The Demo's free water starts as ice; the seafloor is a mixed cell that freezes
  partially; leaching (W:R = 1) is on; organic matter is inert and separate; Cl starts in
  the rock; hydrothermal convection is parameterized (default permeability 1e-16 m^2,
  which does not convect in the Demo; `--permeability`).
- External-tool failures are counted and retried, not silently kept.
- A full Demo history (nr = 50) takes ~16 min.

The results now respond to physical inputs (permeability, composition, formation time)
rather than to numerical artifacts. The model is ready for sensitivity studies of coupled
thermal-chemical evolution; it is not yet a predictive model of Ceres' present interior.

## Next steps, in priority order

1. **Resolution and time-step study.** Noise and nr = 100: done (results in
   `KNOWN_ISSUES.md`; the noise runs predate the ice-water interface change, 52e0a1f). With the
   interface, nr = 100 agrees with nr = 50 within ~4 K from 3 Gyr on; the ice shell grows in
   pulses of about a cell (see `KNOWN_ISSUES.md`). Next: smaller time steps
   (`--time-step-factor`, `--early-step-myr`) and PressStep alone.
2. **Heat transport through the ocean and the mixed seafloor cell.** Either give the ocean
   an effective (convective) thermal conductivity, or stop the mixed seafloor cell from
   producing unrealistic conductivities. Now `gridCell.mixed_conductivity` divides the
   rock part's conductivity by its volume fraction of the cell (floor 1e-3), so a mixed
   cell that is nearly all ocean reaches ~1,500-2,500 W/m/K in the Demo (34182df), while
   ocean cells keep water's ~0.6 W/m/K and rely on the 273.15 K cap to pass heat upward.
3. **A Ceres-consistent setup.** The Demo body starts at 517 km and 1,620 kg/m^3
   (Ceres: ~470 km, 2,160 kg/m^3): its CI-like composition holds more water than Ceres'
   density allows, unless the body has porosity or denser rock. Decide the starting
   composition, porosity and crust (Ceres' crust is ice, salts, clathrates and rock), and
   the formation time (26Al no longer melts the interior when forming at 4.5 Myr).
4. **Re-equilibrate on cooling.** Rock only re-equilibrates with Perple_X on heating (every
   15 K); cooling never does, so rehydration (retrograde reactions) and its heat are
   missing from the last ~3 Gyr.
5. **Permeability and pore-water exchange.** Make permeability depend on porosity
   (e.g. Kozeny-Carman, K ~ phi^3) and alteration, and make pore-water / ocean mixing
   (`pore_mixing_timescale_yr`, currently instantaneous) consistent with the same
   permeability, so chemistry and heat transport assume the same circulation.
6. **Low-temperature chemistry.** Kinetic or redox constraints on N and C speciation (EQ3/6
   equilibrium gives too much N2(aq), methane and metastable organics at 0-100 C), and an
   NH4-bearing phyllosilicate for Perple_X (Ceres shows ammoniated phyllosilicates; now
   nearly all inorganic N goes to the water).
7. **Organic matter chemistry** (now inert) and its physical properties (placeholders).
8. **Brine chemistry below 0 C** (EQ3/6 runs at 0 C for 263-273 K water, nothing below
   263 K): a low-temperature Pitzer database or FREZCHEM, with salt precipitation in ice.
9. **High-temperature water-rock chemistry** above the EQ3/6 database limits.
10. **Ice-water boundary inside the interface cell** for conduction (optional): the ice
    shell now grows in pulses of about a cell on a coarse grid; ocean and ice thickness are
    already counted continuously.
11. **Speed.** Perple_X and EQ3/6 dominate; caching or interpolating Perple_X results and
    fewer EQ3/6 calls would make parameter sweeps and ensembles cheaper.
12. **Scope for other bodies:** tidal heating, solid-state convection in ice shells, an
    accretion model for the starting state.

## Decisions already made (for reference)

- Fixes that change results become the new reference; behavior-preserving and
  result-changing changes go in separate commits; figures are reviewed before a baseline is
  regenerated.
- Leaching on, W:R = 1 (to be refined); all Cl in the rock; CI N for the Demo; 57% of C in
  inert organic matter (Orgueil IOM stoichiometry).
- Free water (Perple_X at 0 C) starts as ice; structural water stays in the rock.
- Mixed seafloor cell held at the ocean's temperature; heat moves only with net material
  movement (pore/ocean mixing of solutes moves no heat).
- Default permeability 1e-16 m^2, a parameter.
- Agreement with the 2025 Ceres paper is not a goal; getting the physics right is.
