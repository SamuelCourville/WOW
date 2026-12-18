"""
Headless driver for WOW regression runs.

Reproduces the Demo.ipynb setup (CI-like Ceres) without Jupyter, records
per-step wall time and time spent in external codes (Perple_X, EQ3/6),
and saves the model state in a plain format (numpy + builtin types, no WOW
classes) so outputs stay loadable after the code is refactored.

Usage:
    python regression/run_case.py --out regression/outputs/demo50 --steps 200
"""
import argparse
import gzip
import json
import os
import pickle
import sys
import threading
import time
import traceback

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MAIN = os.path.dirname(HERE)
for sub in ["", "thermal", "aqueous", "transport", "rock", "tables", "plotting"]:
    sys.path.insert(1, os.path.join(MAIN, sub))
os.chdir(MAIN)  # EQ3/6 writes outputs to cwd; eq36.py expects cwd == main_directory

import matplotlib
matplotlib.use("Agg")

import WOW  # noqa: E402
import perplex as _px  # noqa: E402
import aqStep as _aq  # noqa: E402
import diagnostics  # noqa: E402

YR = 3.1536E7

# ----------------------------------------------------------------------------
# Instrument external calls
# ----------------------------------------------------------------------------
# [number of calls, summed seconds]. eq36 is summed over calls that may run in
# parallel; eq36_wall is the elapsed time of the batches that contain them.
TIMERS = {"perplex": [0, 0.0], "eq36": [0, 0.0], "eq36_wall": [0, 0.0]}
_LOCK = threading.Lock()


def _wrap(owner, name, key):
    orig = getattr(owner, name)

    def wrapped(*a, **kw):
        t0 = time.perf_counter()
        try:
            return orig(*a, **kw)
        finally:
            with _LOCK:
                TIMERS[key][0] += 1
                TIMERS[key][1] += time.perf_counter() - t0
    setattr(owner, name, wrapped)


_wrap(_px, "run_meemum", "perplex")
_wrap(_aq, "runModel", "eq36")  # aqStep does `from eq36 import *`
_wrap(WOW.Planet, "run_aq_jobs", "eq36_wall")


# ----------------------------------------------------------------------------
# Model setup (mirrors Demo.ipynb)
# ----------------------------------------------------------------------------
def build_demo(nr, maxnt, temp_step, press_step, start_myr, end_myr, perturb_temp=0.0,
               cl_total=698e-6, cl_rock_fraction=1.0, k_total=544e-6, organic_c_fraction=0.57,
               water_as_ice=True):
    Radius = 480000
    planet = WOW.Planet(nr, start_myr * 1e6 * YR, end_myr * 1e6 * YR, Radius,
                        maxnt, temp_step, press_step)
    init_Temp = 180 + perturb_temp

    init_IceComp = {'H': 1 / 9 * 100, 'O': 8 / 9 * 100}
    init_RockComp = {"H": 4.751, "C": 2.784, "Mg": 7.313, "Al": 0.676,
                     "Si": 7.746, "S": 4.020, "Ca": 0.693, "Fe": 14.001,
                     "O": 57.196, "Na": 0.403, "N": 0.271}  # N: CI value of the Ceres paper (was 0.417)
    ICE_frac = 0.001
    sumR = sum(init_RockComp.values())
    for k in init_RockComp:
        init_RockComp[k] *= (1.0 - ICE_frac) / sumR
    for k in init_IceComp:
        init_IceComp[k] *= ICE_frac / 100
    init_RockComp["IOM"] = 0
    # Macromolecular organic matter (WOW.add_organics): inert, rock-bound C, H, N, O, S
    if organic_c_fraction > 0:
        WOW.add_organics(init_RockComp, organic_c_fraction)

    # Potassium: k_total is the mass fraction of the body, all in the rock (default: CI
    # chondrites, 544 ppm, Lodders 2003). 40K then follows K.
    if k_total > 0:
        WOW.add_element(init_RockComp, "K", k_total)

    # Uranium and thorium (CI chondrites, today: U 8.16 ppb, Th 29.8 ppb), back-decayed to
    # CAI formation. They stay with the rock (WOW.rock_bound_elements); 235U, 238U and
    # 232Th follow them.
    U_today, Th_today, U235_frac_today = 0.00816e-6, 0.0298e-6, 0.71 / 100
    U235_cai = WOW.calcOriginAbundance(U_today * U235_frac_today, "U235")
    U238_cai = WOW.calcOriginAbundance(U_today * (1 - U235_frac_today), "U238")
    Th232_cai = WOW.calcOriginAbundance(Th_today, "Th232")
    WOW.add_element(init_RockComp, "U", U235_cai + U238_cai)
    WOW.add_element(init_RockComp, "Th", Th232_cai)

    # Chlorine: cl_total is the mass fraction of the body (default: CI chondrites,
    # 698 ppm, Lodders 2003); cl_rock_fraction of it starts in the rock, the rest in the ice
    if cl_total > 0:
        WOW.add_element(init_RockComp, "Cl", cl_total * cl_rock_fraction)
        WOW.add_element(init_IceComp, "Cl", cl_total * (1 - cl_rock_fraction))

    # The rock's free water starts as ice (the water its minerals hold at 0 °C stays in
    # the rock): WOW.free_water_to_ice
    minerals = None
    if water_as_ice:
        _, *minerals = WOW.free_water_to_ice(init_RockComp, init_IceComp)

    # Radioisotope abundances at CAI formation (mass fractions of the body), computed from
    # the final element amounts so that each isotope/parent ratio is exact. WOW ties each
    # isotope to its parent element (WOW.isotope_parents). No dilution factor.
    rock_U = init_RockComp["U"]
    init_Radio = {
        'Al26': init_RockComp["Al"] * 5e-5,      # 26Al/Al = 5e-5 at CAI (applied by mass)
        'U235': rock_U * U235_cai / (U235_cai + U238_cai),
        'U238': rock_U * U238_cai / (U235_cai + U238_cai),
        'Th232': init_RockComp["Th"],
    }
    if k_total > 0:
        init_Radio['K40'] = init_RockComp["K"] * WOW.calcOriginAbundance(WOW.k40_k_ratio_today, "K40")
    else:  # K not tracked: fixed 40K abundance from 559 ppm K
        init_Radio['K40'] = WOW.calcOriginAbundance(559e-6 * WOW.k40_k_ratio_today, "K40")

    rho = 9.38e20 / (4.0 / 3.0 * np.pi * Radius ** 3)
    planet.initialize_comp("ceres", init_IceComp, init_RockComp, init_Radio,
                           init_Temp, rho, 0.5, 1000)
    if minerals:
        planet.set_initial_minerals(*minerals)
    return planet


# ----------------------------------------------------------------------------
# Output
# ----------------------------------------------------------------------------
SCALARS = ["Temp", "Press", "Dens", "TCond", "Cp", "Porosity", "Celltype",
           "pH", "pH2", "Top", "Bot", "Mass", "latentHeat", "latentFreeze",
           "lastEquil", "lastEnthalpy"]
DICTS = ["RockComp", "AqComp", "IceComp", "RIComp", "AqSpec", "AqMin", "AqGas"]


def _plain(v):
    if isinstance(v, dict):
        return {str(k): _plain(x) for k, x in v.items()}
    if isinstance(v, (np.floating, np.integer)):
        return v.item()
    if isinstance(v, np.ndarray):
        return [_plain(x) for x in v.tolist()]
    if isinstance(v, (list, tuple)):
        return [_plain(x) for x in v]
    return v


def save(planet, nrows, out, meta):
    """
    Save the steps still in memory (all of them unless --save-every dropped some). Arrays
    have one row per saved step (its time in "times", its number in "steps"), except
    energy_<term>, which always has every completed step.
    """
    os.makedirs(out, exist_ok=True)
    rows = [j for j in range(nrows) if planet.grid[j, 0] is not None]
    arrs = {"times": np.asarray(planet.times, dtype=float)[rows], "steps": np.array(rows)}
    for att in SCALARS:
        a = np.full((len(rows), planet.nr), np.nan)
        for n, j in enumerate(rows):
            for i in range(planet.nr):
                v = getattr(planet.grid[j, i], att)
                # cell.pH holds EQ6's whole reaction-path array; keep the end state
                if np.ndim(v) > 0:
                    v = np.asarray(v).ravel()
                    v = v[-1] if v.size else np.nan
                try:
                    a[n, i] = float(v)
                except (TypeError, ValueError):
                    pass
        arrs[att] = a
    # total mass of each element (rock + water + ice, all cells) at every step
    # (leached "<el>_lch" amounts count with their element; organic entries stay separate)
    els = sorted({WOW.base_element(e) for j in rows for i in range(planet.nr)
                  for res in (planet.grid[j, i].RockComp, planet.grid[j, i].AqComp, planet.grid[j, i].IceComp)
                  for e in res})
    for e in els:
        arrs["element_" + e] = np.array([sum(res.get(e, 0.0) + res.get(e + WOW.LEACHED_SUFFIX, 0.0)
                                             for i in range(planet.nr)
                                             for res in (planet.grid[j, i].RockComp, planet.grid[j, i].AqComp,
                                                         planet.grid[j, i].IceComp))
                                         for j in rows])
    meta["eq36_triggers"] = dict(WOW.eq36_trigger_counts)
    meta["eq36_skips"] = dict(WOW.eq36_skip_counts)
    # energy budget of every step (J; Planet.energy_log): arrays energy_<term> (one value
    # per completed step) and cumulative totals
    log = planet.energy_log[:nrows - 1]
    keys = sorted({key for e in log for key in e})
    for key in keys:
        arrs["energy_" + key] = np.array([e.get(key, 0.0) for e in log])
    meta["energy_totals"] = {key: float(sum(e.get(key, 0.0) for e in log))
                             for key in keys if key not in ("E_start", "E_end")}
    meta["mass_balance_max_drift"] = {
        e: float(np.max(np.abs(arrs["element_" + e] - arrs["element_" + e][0]))
                 / max(abs(arrs["element_" + e][0]), 1e-300)) for e in els}
    np.savez_compressed(os.path.join(out, "scalars.npz"), **arrs)

    dicts = {att: [[_plain(getattr(planet.grid[j, i], att))
                    for i in range(planet.nr)] for j in rows]
             for att in DICTS}
    dicts["RockPhases"] = [[_plain(list(planet.grid[j, i].RockPhases))
                            for i in range(planet.nr)] for j in rows]
    dicts["RockPhaseWt"] = [[[_plain(d.get("wt%", np.nan)) if isinstance(d, dict) else np.nan
                              for d in planet.grid[j, i].RockPhaseDat]
                             for i in range(planet.nr)] for j in rows]
    dicts["pH_path"] = [[_plain(np.atleast_1d(planet.grid[j, i].pH))
                         for i in range(planet.nr)] for j in rows]
    with gzip.open(os.path.join(out, "dicts.pkl.gz"), "wb") as f:
        pickle.dump(dicts, f, protocol=4)

    with open(os.path.join(out, "meta.json"), "w") as f:
        json.dump(meta, f, indent=2)


def ice_volume_fraction(water_kg, ice_kg):
    """Volume fraction of ice in a cell's water plus ice (densities 1000 and 917 kg/m3)"""
    vw, vi = max(water_kg, 0.0) / 1000.0, max(ice_kg, 0.0) / 917.0
    return vi / (vw + vi) if vw + vi > 0 else 0.0


def step_summary(planet, k):
    """Headline values at step k, kept for every step whatever --save-every is"""
    cells = [planet.grid[k, i] for i in range(planet.nr)]

    def thickness(ctype):
        return float(sum(c.Top - c.Bot for c in cells if c.Celltype == ctype)) / 1e3

    # ocean cells holding ice (the ice-water interface) split by volume
    liquid = ice = 0.0
    for c in cells:
        th = (c.Top - c.Bot) / 1e3
        if c.Celltype == WOW.cellTypes.FLUID:
            f = ice_volume_fraction(c.getWaterMass(), c.getIceMass())
            liquid += th * (1 - f)
            ice += th * f
        elif c.Celltype == WOW.cellTypes.ICE:
            ice += th
    return {"t_end_myr": float(planet.times[k] / YR / 1e6), "Tcentre": float(cells[0].Temp),
            "ocean_km": thickness(WOW.cellTypes.FLUID), "ice_km": thickness(WOW.cellTypes.ICE),
            "ocean_liquid_km": liquid, "ice_total_km": ice,
            "n_mixed": sum(c.Celltype == WOW.cellTypes.MIXED for c in cells),
            "water_kg": float(sum(c.getWaterMass() for c in cells)),
            "radius_km": float(cells[-1].Top) / 1e3}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", required=True)
    p.add_argument("--nr", type=int, default=50)
    p.add_argument("--press-step", type=int, default=10)
    p.add_argument("--temp-step", type=float, default=15)
    p.add_argument("--steps", type=int, default=200, help="max time steps")
    p.add_argument("--start-myr", type=float, default=4.5)
    p.add_argument("--end-myr", type=float, default=4567)
    p.add_argument("--water-rock-ratio", type=float, default=1.0,
                   help="W:R mass ratio of the water-rock EQ3/6 equilibrium")
    p.add_argument("--no-leaching", dest="leaching", action="store_false",
                   help="turn off water-rock leaching (EQ3/6 water-rock equilibrium sets the "
                        "pore water's dissolved load; on by default)")
    p.add_argument("--water-in-rock", action="store_true",
                   help="keep all of the Demo's water in the rock composition (the original setup); "
                        "by default the rock's free water starts as ice")
    p.add_argument("--no-hydrothermal", action="store_true",
                   help="no hydrothermal heat transport in porous, water-filled rock")
    p.add_argument("--permeability", type=float, default=None,
                   help="permeability of porous rock for hydrothermal convection (m^2; default "
                        "WOW.hydrothermal_params)")
    p.add_argument("--legacy-conduction", action="store_true",
                   help="use the original conduction scheme (consistent only for equal cell thicknesses)")
    p.add_argument("--keep-cell-temperature", action="store_true",
                   help="do not move heat with material during transport (the original behaviour; "
                        "does not conserve energy)")
    p.add_argument("--mixing-timescale", type=float, default=0.0,
                   help="pore water / ocean exchange timescale in years (0 = well mixed)")
    p.add_argument("--k-total", type=float, default=544e-6,
                   help="potassium mass fraction of the body, all in the rock (default: CI chondrites, "
                        "Lodders 2003); 0 = not tracked, fixed 40K abundance as before")
    p.add_argument("--cl-total", type=float, default=698e-6,
                   help="chlorine mass fraction of the body (default: CI chondrites, Lodders 2003)")
    p.add_argument("--cl-rock-fraction", type=float, default=1.0,
                   help="fraction of the chlorine that starts in the rock (the rest is in the ice); "
                        "default all in the rock: melt water picks it up by leaching")
    p.add_argument("--organic-c-fraction", type=float, default=0.57,
                   help="fraction of the rock's C in inert organic matter (0 = none)")
    p.add_argument("--perturb-temp", type=float, default=0.0,
                   help="add this (K) to the initial temperature, e.g. 1e-9 to measure numerical noise")
    p.add_argument("--perplex-noise-seed", type=int, default=None,
                   help="change the last digits of every Perple_X input, with this random seed, to "
                        "measure the model's noise (default: off)")
    p.add_argument("--perplex-noise", type=float, default=WOW.perplex_noise,
                   help="relative size of that change")
    p.add_argument("--time-step-factor", type=float, default=1.0,
                   help="multiply the time step after 5 Myr (it scales with cell thickness^2: 4 at "
                        "nr=100 keeps about the steps of nr=50)")
    p.add_argument("--early-step-myr", type=float, default=None,
                   help="time step before 5 Myr (default 0.1 Myr)")
    p.add_argument("--save-every", type=int, default=1,
                   help="keep and save only every Nth step (and the last), to limit memory; "
                        "meta.json's step_log and the energy budget keep every step")
    args = p.parse_args()
    if args.save_every < 1:
        p.error("--save-every must be at least 1")
    if args.time_step_factor <= 0 or (args.early_step_myr is not None and args.early_step_myr <= 0):
        p.error("time steps must be positive")

    diagnostics.reset()
    WOW.pore_mixing_timescale_yr = args.mixing_timescale
    WOW.water_rock_ratio = args.water_rock_ratio
    WOW.eq36_leaching = args.leaching
    WOW.move_heat_with_material = not args.keep_cell_temperature
    WOW.conduction_scheme = "legacy" if args.legacy_conduction else "finite_volume"
    WOW.hydrothermal = not args.no_hydrothermal
    WOW.perplex_noise_seed = args.perplex_noise_seed
    WOW.perplex_noise = args.perplex_noise
    WOW.time_step_factor = args.time_step_factor
    WOW.early_time_step_myr = args.early_step_myr
    if args.permeability is not None:
        WOW.hydrothermal_params["permeability"] = args.permeability
    planet = build_demo(args.nr, args.steps + 1, args.temp_step,
                        args.press_step, args.start_myr, args.end_myr, args.perturb_temp,
                        args.cl_total, args.cl_rock_fraction, args.k_total,
                        args.organic_c_fraction, not args.water_in_rock)

    step_log = []
    status, err = "ok", None
    k = 0
    t_start = time.perf_counter()
    try:
        while planet.times[-1] < planet.endTime and k < planet.nt - 1:
            t0 = time.perf_counter()
            c0 = {key: tuple(v) for key, v in TIMERS.items()}
            planet.timeStep(k)
            step_log.append({
                "k": k,
                "t_myr": planet.times[k] / YR / 1e6,
                "wall_s": time.perf_counter() - t0,
                "perplex_calls": TIMERS["perplex"][0] - c0["perplex"][0],
                "perplex_s": TIMERS["perplex"][1] - c0["perplex"][1],
                "eq36_calls": TIMERS["eq36"][0] - c0["eq36"][0],
                "eq36_s": TIMERS["eq36"][1] - c0["eq36"][1],
                "eq36_wall_s": TIMERS["eq36_wall"][1] - c0["eq36_wall"][1],
                "n_fluid": int(sum(planet.grid[k + 1, i].Celltype == 2
                                   for i in range(planet.nr))),
                **step_summary(planet, k + 1),
                "Tmax": float(max(planet.grid[k + 1, i].Temp
                                  for i in range(planet.nr))),
                "hydro_layers": [[int(a), int(b), float(ra), float(nu)]
                                 for a, b, ra, nu in getattr(planet, "hydro_layers", [])],
            })
            s = step_log[-1]
            print(f"step {k:5d}  t={s['t_myr']:9.3f} Myr  wall={s['wall_s']:6.1f}s  "
                  f"perplex={s['perplex_calls']:2d}/{s['perplex_s']:5.1f}s  "
                  f"eq36={s['eq36_calls']:3d}/{s['eq36_wall_s']:5.1f}s  "
                  f"fluid={s['n_fluid']:3d}  Tmax={s['Tmax']:7.1f}", flush=True)
            # step k is finished and the model only looks at steps k+1 and k+2 from here on
            if k % args.save_every != 0:
                planet.grid[k, :] = None
            k += 1
    except BaseException as e:  # keep partial output for crash diagnosis
        status, err = "crashed", traceback.format_exc()
        print(err, file=sys.stderr)
        if isinstance(e, KeyboardInterrupt):
            status = "interrupted"

    nrows = k + 1  # rows 0..k are populated
    meta = {"args": vars(args), "status": status, "error": err,
            "steps_completed": k, "wall_total_s": time.perf_counter() - t_start,
            "timers": TIMERS, "step_log": step_log,
            "diagnostics": diagnostics.summary(),
            "parallel_workers": WOW.parallel_workers,
            "perplex_meemum": WOW.perplex_meemum, "perplex_files": WOW.perplex_files,
            "eq36_bin_dir": WOW.eq36_bin_directory,
            "eq36_db_dir": WOW.eq36_db_directory}
    save(planet, nrows, args.out, meta)
    print(f"{status}: {k} steps, {meta['wall_total_s']:.0f} s. Saved to {args.out}")
    if meta["diagnostics"]["counts"]:
        print("soft failures:", meta["diagnostics"]["counts"])
    tot = meta.get("energy_totals", {})
    if tot:
        rad = tot.get("radiogenic", 0.0)
        print("energy budget (J, cumulative; residuals relative to radiogenic heat):")
        for key in sorted(tot, key=lambda x: (not x.startswith("residual"), x)):
            rel = f"  ({tot[key] / rad:+.2%})" if rad else ""
            print(f"   {key:22s} {tot[key]: .4e}{rel}")
    if WOW.eq36_skip_counts:
        print("EQ3/6 temperature clamped or skipped (cell-steps):", dict(WOW.eq36_skip_counts))
    sys.exit(0 if status == "ok" else 1)


if __name__ == "__main__":
    main()
