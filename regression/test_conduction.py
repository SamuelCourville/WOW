"""
Verification of the heat conduction step against an analytic solution.

A uniform sphere at temperature 1 whose outer cell is held at 0 (WOW's surface cell is a
fixed-temperature boundary) cools as
    T(r, t) = sum_n 2 (-1)^(n+1) a/(n pi r) sin(n pi r / a) exp(-kappa n^2 pi^2 t / a^2),
with a the radius of the boundary (here the centre of the outer cell). The finite-volume
scheme (ThermalConduction.finiteVolumeStep) must
  1. converge to it as the grid is refined, on uniform and on non-uniform grids
     (cells thickening or thinning outward, random thicknesses, and WOW's own
     rock / ocean / ice geometry), and
  2. conserve energy exactly: the change of the cells' heat equals the heat conducted
     into the surface cell.
The original scheme (thermalCondStep) is checked to fail 1 and 2 on non-uniform grids, so
that the test would catch a return to it.

Run:  ../.venv/bin/python regression/test_conduction.py     (exit code 0 if all pass)
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "thermal"))
from thermalConduction import ThermalConduction  # noqa: E402

K, RHO, CP = 2.0, 2500.0, 1000.0
KAPPA = K / (RHO * CP)
R = 500e3


def analytic(r, t, a, nterm=400):
    n = np.arange(1, nterm + 1)[:, None]
    r = np.atleast_1d(r)[None, :]
    with np.errstate(invalid="ignore", divide="ignore"):
        shape = np.where(r > 0, a / (n * np.pi * r) * np.sin(n * np.pi * r / a), 1.0)
    return np.sum(2 * (-1.0) ** (n + 1) * shape * np.exp(-KAPPA * n**2 * np.pi**2 * t / a**2), axis=0)


def cool(thick, t_end, scheme="finite_volume", nsteps=None):
    """Cool the sphere on a grid of cell thicknesses; returns errors and energy closure"""
    nc = len(thick)
    bot = np.concatenate([[0.0], np.cumsum(thick)[:-1]])
    top = bot + thick
    centre = 0.5 * (bot + top)
    a = centre[-1]
    mass = RHO * 4 / 3 * np.pi * (top**3 - bot**3)
    T = np.ones(nc)
    T[-1] = 0.0
    k, rho, cp = np.full(nc, K), np.full(nc, RHO), np.full(nc, CP)
    E0 = np.sum((mass * cp * T)[:-1])
    t, surface = 0.0, 0.0
    if scheme == "finite_volume":
        dt = t_end / (nsteps or 4 * nc)   # time step shrinks with the grid (first order in time)
        while t < t_end - 1e-9 * dt:
            T = ThermalConduction.finiteVolumeStep(T, cp, k, mass, bot, top, dt)
            surface += ThermalConduction.last_surface_heat
            t += dt
    else:
        while t < t_end:
            T, dt = ThermalConduction.thermalCondStep(T, cp, k, rho, bot, 0, 1e30)
            surface += 4 * np.pi * bot[-1]**2 * K * T[-2] / (centre[-1] - centre[-2]) * dt
            t += dt
    E1 = np.sum((mass * cp * T)[:-1])
    Ta = analytic(centre, t, a)
    return dict(err=np.max(np.abs(T[:-1] - Ta[:-1])), centre_err=abs(T[0] - Ta[0]),
                energy=(E1 - E0 + surface) / E0)


def scaled(w):
    w = np.asarray(w, float)
    return w / w.sum() * R


GRIDS = {
    "uniform": lambda n: np.full(n, R / n),
    "thickening outward x3": lambda n: scaled(np.linspace(1, 3, n)),
    "thinning outward x3": lambda n: scaled(np.linspace(3, 1, n)),
    "random +-30%": lambda n: scaled(1 + 0.3 * np.random.default_rng(1).uniform(-1, 1, n)),
    # WOW's Demo grid at 1 Gyr: 8.4 km rock cells, a 22 km ocean cell, 21 km ice cells
    # (refined by splitting every cell into equal parts)
    "WOW rock/ocean/ice": lambda n: np.repeat(
        scaled(np.r_[np.full(42, 8.4), 13.0, 22.0, np.full(5, 21.0), 12.0]), n // 50) / (n // 50),
}


def main():
    t_end = 0.1 * (R * 0.98)**2 / KAPPA   # the centre has cooled to about 0.6
    failures = []
    print("finite-volume scheme: max error vs analytic, and energy closure")
    for name, grid in GRIDS.items():
        sizes = (50, 100, 200, 400)
        errs, energy = [], []
        for n in sizes:
            r = cool(grid(n), t_end)
            errs.append(r["err"])
            energy.append(abs(r["energy"]))
        rates = [np.log2(errs[i] / errs[i + 1]) for i in range(len(errs) - 1)]
        print(f"  {name:24s} errors {' '.join(f'{e:.2e}' for e in errs)}  "
              f"order {' '.join(f'{x:.2f}' for x in rates)}  energy {max(energy):.1e}")
        # converges: error at the finest grid below 0.5% and still falling
        if not (errs[-1] < 5e-3 and errs[-1] < errs[0] / 2):
            failures.append(f"finite volume does not converge on '{name}' grid: {errs}")
        if max(energy) > 1e-9:
            failures.append(f"finite volume does not conserve energy on '{name}' grid: {max(energy):.2e}")

    print("original scheme (expected to fail on non-uniform grids)")
    legacy_ok = True
    for name in ("thinning outward x3", "WOW rock/ocean/ice"):
        r50, r200 = cool(GRIDS[name](50), t_end, "legacy"), cool(GRIDS[name](200), t_end, "legacy")
        print(f"  {name:24s} errors {r50['err']:.2e} -> {r200['err']:.2e}  energy {r50['energy']:+.1e} -> {r200['energy']:+.1e}")
        if r200["err"] < r50["err"] / 2 and abs(r200["energy"]) < 1e-3:
            legacy_ok = False
    if not legacy_ok:
        failures.append("the original scheme unexpectedly converged on non-uniform grids: check the test")

    if failures:
        print("FAIL")
        for f in failures:
            print("  " + f)
        return 1
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
