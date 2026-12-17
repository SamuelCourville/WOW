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
  fixed composition (sensible heat no longer double-counted).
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

1. **Resolution and noise study.** Noise: done at nr = 50 (six full histories, 17 Dec 2026;
   results in `KNOWN_ISSUES.md`): ocean, ice shell, peak and present temperatures are robust
   to it; interior temperatures at ~1.7-2.2 Gyr are not (up to ~40 K at the centre), because
   of the 15 K re-equilibration threshold. Still to do: smaller time steps
   (`--time-step-factor`, `--early-step-myr`), PressStep 5 vs 10, TempStep, and nr = 100 (use
   `--save-every`, and `--time-step-factor 4` to keep nr = 50's time steps). The ocean and
   ice shell are only 1-5 cells thick at nr = 50 (the ocean today is a single cell), and
   cells joining or leaving layers cause spikes (e.g. in the hydrothermal Nusselt number).
2. **A Ceres-consistent setup.** The Demo body starts at 517 km and 1,620 kg/m^3
   (Ceres: ~470 km, 2,160 kg/m^3): its CI-like composition holds more water than Ceres'
   density allows, unless the body has porosity or denser rock. Decide the starting
   composition, porosity and crust (Ceres' crust is ice, salts, clathrates and rock), and
   the formation time (26Al no longer melts the interior when forming at 4.5 Myr).
3. **Re-equilibrate on cooling.** Rock only re-equilibrates with Perple_X on heating (every
   15 K); cooling never does, so rehydration (retrograde reactions) and its heat are
   missing from the last ~3 Gyr.
4. **Permeability and pore-water exchange.** Make permeability depend on porosity
   (e.g. Kozeny-Carman, K ~ phi^3) and alteration, and make pore-water / ocean mixing
   (`pore_mixing_timescale_yr`, currently instantaneous) consistent with the same
   permeability, so chemistry and heat transport assume the same circulation.
5. **Low-temperature chemistry.** Kinetic or redox constraints on N and C speciation (EQ3/6
   equilibrium gives too much N2(aq), methane and metastable organics at 0-100 C), and an
   NH4-bearing phyllosilicate for Perple_X (Ceres shows ammoniated phyllosilicates; now
   nearly all inorganic N goes to the water).
6. **Organic matter chemistry** (now inert) and its physical properties (placeholders).
7. **Brine chemistry below 0 C** (EQ3/6 runs at 0 C for 263-273 K water, nothing below
   263 K): a low-temperature Pitzer database or FREZCHEM, with salt precipitation in ice.
8. **High-temperature water-rock chemistry** above the EQ3/6 database limits.
9. **Rock cells' pore water freezes all at once** (`simple_freeze`); partial freezing as
   for the mixed seafloor cell would remove the remaining all-or-nothing switching.
10. **Speed.** Perple_X and EQ3/6 dominate; caching or interpolating Perple_X results and
    fewer EQ3/6 calls would make parameter sweeps and ensembles cheaper.
11. **Scope for other bodies:** tidal heating, solid-state convection in ice shells, an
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
