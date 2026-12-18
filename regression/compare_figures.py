"""
Figures comparing WOW runs saved by run_case.py, for reviewing a change that alters
results (e.g. before replacing the regression reference).

Usage:
    python regression/compare_figures.py --out FIGDIR  ref_dir:Label  other_dir:Label  [...]

The first run is the reference. Runs are compared cell by cell (cells have fixed
mass, so cell i is the same material in every run), on the reference's time grid.
Writes PNG files to FIGDIR and a summary.json with headline numbers.
"""
import argparse
import gzip
import json
import os
import pickle
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm, TwoSlopeNorm

YR = 3.1536E7
CELL_NAMES = {0: "Undifferentiated", 2: "Ocean", 3: "Rock", 4: "Ice"}
CELL_COLORS = {0: "#7f7f7f", 2: "#2f6db5", 3: "#b08850", 4: "#bfe6ef"}

# Mineral groups (as in WOW.plotSimplePhases)
GROUPS = {"Opx": "Anhydrous silicates", "Cpx": "Anhydrous silicates", "acm": "Anhydrous silicates",
          "Pl": "Anhydrous silicates", "ab": "Anhydrous silicates", "Ol": "Anhydrous silicates",
          "cen": "Anhydrous silicates", "ne": "Anhydrous silicates", "pren": "Anhydrous silicates",
          "en": "Anhydrous silicates",
          "Amph": "Hydrous silicates", "Chl": "Hydrous silicates", "Tlc": "Hydrous silicates",
          "Pu": "Hydrous silicates", "Atg": "Hydrous silicates", "glt": "Hydrous silicates",
          "liz": "Hydrous silicates", "naph": "Hydrous silicates",
          "Do": "Carbonates", "Cc": "Carbonates", "cc": "Carbonates", "dol": "Carbonates",
          "arag": "Carbonates", "Mag": "Carbonates",
          "pyr": "Sulfides", "Po": "Sulfides", "tro": "Sulfides", "lot": "Sulfides", "trov": "Sulfides",
          "any": "Sulfates", "gph": "Graphite", "q": "Quartz",
          "hem": "Fe oxides/hydroxides", "gth": "Fe oxides/hydroxides", "mt": "Fe oxides/hydroxides",
          "Sp": "Spinel", "cor": "Al oxides", "Gt": "Al oxides", "iron": "Iron",
          "F": "Fluid", "hlt": "Chlorides", "syv": "Chlorides", "sdl": "Chlorides"}
GROUP_COLORS = {"Hydrous silicates": "#2e6b4f", "Anhydrous silicates": "#9ab973", "Carbonates": "#8c8c8c",
                "Sulfides": "#d9b54a", "Sulfates": "#9fb7d8", "Graphite": "#222222", "Quartz": "#e8e8e8",
                "Fe oxides/hydroxides": "#a8542a", "Spinel": "#6a4c93", "Al oxides": "#9a2a2a",
                "Iron": "#5f6b73", "Fluid": "#57a0d3", "Chlorides": "#e377c2", "Other": "#c7c7c7"}


def _merge_leached(c):
    out = {}
    for k, v in c.items():
        e = k[:-4] if k.endswith("_lch") else k
        out[e] = out.get(e, 0.0) + v
    return out


def load(path):
    s = dict(np.load(os.path.join(path, "scalars.npz")))
    with gzip.open(os.path.join(path, "dicts.pkl.gz"), "rb") as f:
        d = pickle.load(f)
    # leached amounts ("<el>_lch") count with their element in all figures
    for res in ("AqComp", "IceComp"):
        if res in d:
            d[res] = [[_merge_leached(c) for c in row] for row in d[res]]
    with open(os.path.join(path, "meta.json")) as f:
        m = json.load(f)
    return {"s": s, "d": d, "m": m, "t": s["times"] / YR / 1e6}


def interp_rows(t_src, a_src, t_dst, nearest=False):
    """Interpolate a [time, cell] array from t_src onto t_dst (per cell)."""
    out = np.empty((len(t_dst), a_src.shape[1]))
    if nearest:
        idx = np.clip(np.searchsorted(t_src, t_dst, side="right") - 1, 0, len(t_src) - 1)
        return a_src[idx]
    for i in range(a_src.shape[1]):
        out[:, i] = np.interp(t_dst, t_src, a_src[:, i])
    return out


def layer_thickness(run, ctype):
    """Thickness (km) of cells of one type; for the ocean (2) and ice (4), an ocean cell
       holding ice (the ice-water interface) counts in both, split by volume"""
    s = run["s"]
    th = (s["Top"] - s["Bot"]) / 1e3
    out = np.where(s["Celltype"] == ctype, th, 0.0)
    if ctype in (2, 4) and "IceComp" in run["d"] and "AqComp" in run["d"]:
        def mass(c):
            return sum(v for v in c.values() if isinstance(v, (int, float)) and v > 0) if c else 0.0
        fluid = s["Celltype"] == 2
        f = np.zeros_like(th)
        for j, i in zip(*np.nonzero(fluid)):
            vw = mass(run["d"]["AqComp"][j][i]) / 1000.0
            vi = mass(run["d"]["IceComp"][j][i]) / 917.0
            f[j, i] = vi / (vw + vi) if vw + vi > 0 else 0.0
        out = np.where(fluid, th * (1 - f), out) if ctype == 2 else out + np.where(fluid, th * f, 0.0)
    return out.sum(axis=1)


def central_phases(run, cell=0):
    """wt% by mineral group at one cell over time."""
    names, wts = run["d"]["RockPhases"], run["d"].get("RockPhaseWt")
    series = {}
    for j in range(len(names)):
        ph = names[j][cell]
        w = wts[j][cell] if wts is not None else [np.nan] * len(ph)
        tot = {}
        for p, x in zip(ph, w):
            if p == "Bulk_rs" or x is None or x != x:
                continue
            base = p.replace("_rs", "").split("_")[0]
            g = GROUPS.get(base, "Other")
            tot[g] = tot.get(g, 0) + x
        for g, x in tot.items():
            series.setdefault(g, np.zeros(len(names)))[j] = x
    return series


def ph_series(run, cell):
    out = np.full(len(run["t"]), np.nan)
    for j, spec in enumerate(run["d"]["AqSpec"]):
        h = spec[cell].get("H+") if isinstance(spec[cell], dict) else None
        if h and h > 0:
            out[j] = -np.log10(h)
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", required=True)
    p.add_argument("--ph-cell", type=int, default=35)
    p.add_argument("runs", nargs="+", help="dir:Label; the first is the reference")
    args = p.parse_args()
    os.makedirs(args.out, exist_ok=True)
    runs = []
    for spec in args.runs:
        path, label = spec.split(":", 1)
        r = load(path)
        r["label"] = label
        runs.append(r)
    ref = runs[0]
    n = len(runs)
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
    tmin = max(r["t"][1] for r in runs)
    tmax = min(r["t"][-1] for r in runs)
    summary = {"runs": [{"label": r["label"], "status": r["m"]["status"], "steps": r["m"]["steps_completed"],
                         "end_myr": float(r["t"][-1]), "wall_s": r["m"]["wall_total_s"],
                         "perplex_calls": r["m"]["timers"].get("perplex", r["m"]["timers"].get("rcrust", [0]))[0],
                         "soft_failures": r["m"].get("diagnostics", {}).get("counts", {})} for r in runs]}

    # 1. Temperature maps
    vmin = min(np.nanmin(r["s"]["Temp"]) for r in runs)
    vmax = max(np.nanmax(r["s"]["Temp"]) for r in runs)
    levels = np.linspace(vmin, vmax, 41)
    fig, axs = plt.subplots(1, n, figsize=(5.2 * n, 4.2), sharey=True, constrained_layout=True)
    for ax, r in zip(np.atleast_1d(axs), runs):
        T, Y = np.meshgrid(r["t"], np.arange(r["s"]["Temp"].shape[1]), indexing="ij")
        Rkm = r["s"]["Top"] / 1e3
        cs = ax.contourf(T, Rkm, r["s"]["Temp"], levels=levels, cmap="inferno")
        ax.contour(T, Rkm, r["s"]["Temp"], levels=[273.15, 400, 500, 600, 700], colors="w",
                   linewidths=0.7, linestyles="--")
        ax.set_xscale("log"); ax.set_xlim(tmin, tmax)
        ax.set_title(r["label"]); ax.set_xlabel("Time (Myr)")
    np.atleast_1d(axs)[0].set_ylabel("Radius (km)")
    fig.colorbar(cs, ax=axs, label="Temperature (K)", shrink=0.9)
    fig.savefig(os.path.join(args.out, "temperature_maps.png"), dpi=130); plt.close(fig)

    # 2. Temperature differences vs reference (cell by cell, on reference times)
    others = runs[1:]
    if others:
        diffs = [interp_rows(o["t"], o["s"]["Temp"], ref["t"]) - ref["s"]["Temp"] for o in others]
        lim = max(np.nanmax(np.abs(d[ref["t"] <= tmax])) for d in diffs) or 1.0
        fig, axs = plt.subplots(1, len(others), figsize=(5.6 * len(others), 4.2), sharey=True,
                                constrained_layout=True)
        Rkm = ref["s"]["Top"] / 1e3
        T, _ = np.meshgrid(ref["t"], np.arange(Rkm.shape[1]), indexing="ij")
        for ax, o, d in zip(np.atleast_1d(axs), others, diffs):
            cs = ax.contourf(T, Rkm, d, levels=np.linspace(-lim, lim, 41), cmap="RdBu_r",
                             norm=TwoSlopeNorm(0, -lim, lim))
            ax.set_xscale("log"); ax.set_xlim(tmin, tmax)
            short = lambda r: r["label"].split(":")[0]
            ax.set_title(f"{short(o)} \u2212 {short(ref)}"); ax.set_xlabel("Time (Myr)")
        np.atleast_1d(axs)[0].set_ylabel("Radius (km, reference)")
        fig.colorbar(cs, ax=axs, label="Temperature difference (K)", shrink=0.9)
        fig.savefig(os.path.join(args.out, "temperature_differences.png"), dpi=130); plt.close(fig)
        summary["temperature_difference_K"] = {
            o["label"]: {"max_abs": float(np.nanmax(np.abs(d[ref["t"] <= tmax]))),
                         "rms": float(np.sqrt(np.nanmean(d[ref["t"] <= tmax] ** 2)))}
            for o, d in zip(others, diffs)}

    # 3. Cell type maps
    types = sorted(CELL_NAMES)
    cmap = ListedColormap([CELL_COLORS[t] for t in types])
    norm = BoundaryNorm([t - 0.5 for t in types] + [types[-1] + 0.5], cmap.N)
    fig, axs = plt.subplots(1, n, figsize=(5.2 * n, 4.2), sharey=True, constrained_layout=True)
    for ax, r in zip(np.atleast_1d(axs), runs):
        ct = r["s"]["Celltype"].copy()
        ct[ct == 1] = 3
        T, _ = np.meshgrid(r["t"], np.arange(ct.shape[1]), indexing="ij")
        ax.pcolormesh(T, r["s"]["Top"] / 1e3, ct, cmap=cmap, norm=norm, shading="nearest")
        ax.set_xscale("log"); ax.set_xlim(tmin, tmax)
        ax.set_title(r["label"]); ax.set_xlabel("Time (Myr)")
    np.atleast_1d(axs)[0].set_ylabel("Radius (km)")
    handles = [plt.Rectangle((0, 0), 1, 1, color=CELL_COLORS[t]) for t in types]
    fig.legend(handles, [CELL_NAMES[t] for t in types], loc="outside right center", frameon=False)
    fig.savefig(os.path.join(args.out, "cell_types.png"), dpi=130); plt.close(fig)

    # 3b. Physical property maps (heat capacity, conductivity, density)
    props = [("Cp", "Heat capacity (J/kg/K)", "viridis"),
             ("TCond", "Thermal conductivity (W/m/K)", "magma"),
             ("Dens", "Density (kg/m3)", "cividis")]
    fig, axs = plt.subplots(len(props), n, figsize=(5.2 * n, 3.6 * len(props)), sharey=True,
                            sharex=True, constrained_layout=True, squeeze=False)
    for row, (key, title, cmap_name) in enumerate(props):
        lo = min(np.nanmin(r["s"][key][1:]) for r in runs)
        hi = max(np.nanmax(r["s"][key][1:]) for r in runs)
        for col, r in enumerate(runs):
            ax = axs[row, col]
            T, _ = np.meshgrid(r["t"], np.arange(r["s"][key].shape[1]), indexing="ij")
            pm = ax.pcolormesh(T[1:], r["s"]["Top"][1:] / 1e3, r["s"][key][1:], cmap=cmap_name,
                               vmin=lo, vmax=hi, shading="nearest")
            ax.set_xscale("log"); ax.set_xlim(tmin, tmax)
            if row == 0:
                ax.set_title(r["label"])
            if row == len(props) - 1:
                ax.set_xlabel("Time (Myr)")
            if col == 0:
                ax.set_ylabel("Radius (km)")
        fig.colorbar(pm, ax=axs[row, :], label=title, shrink=0.9)
    fig.savefig(os.path.join(args.out, "properties.png"), dpi=120); plt.close(fig)
    summary["property_ranges"] = {r["label"]: {k: [float(np.nanmin(r["s"][k][1:])), float(np.nanmax(r["s"][k][1:]))]
                                               for k, _, _ in props} for r in runs}

    # 4. Time series
    fig, axs = plt.subplots(2, 3, figsize=(15, 7.5), constrained_layout=True)
    series = [("Central temperature (K)", lambda r: r["s"]["Temp"][:, 0]),
              ("Maximum temperature (K)", lambda r: np.nanmax(r["s"]["Temp"], axis=1)),
              ("Body radius (km)", lambda r: r["s"]["Top"][:, -1] / 1e3),
              ("Ocean thickness (km)", lambda r: layer_thickness(r, 2)),
              ("Ice shell thickness (km)", lambda r: layer_thickness(r, 4)),
              ("Central pressure (MPa)", lambda r: r["s"]["Press"][:, 0] / 1e6)]
    styles = ["-", "--", ":", "-."]
    for ax, (title, fn) in zip(axs.flat, series):
        for k, r in enumerate(runs):
            ax.plot(r["t"], fn(r), styles[k % 4], lw=1.6, label=r["label"])
        ax.set_xscale("log"); ax.set_xlim(tmin, tmax); ax.set_title(title); ax.set_xlabel("Time (Myr)")
    axs.flat[0].legend(frameon=False)
    fig.savefig(os.path.join(args.out, "time_series.png"), dpi=130); plt.close(fig)
    summary["final_state"] = {r["label"]: {
        "central_T_K": float(r["s"]["Temp"][-1, 0]), "radius_km": float(r["s"]["Top"][-1, -1] / 1e3),
        "ocean_km": float(layer_thickness(r, 2)[-1]), "ice_km": float(layer_thickness(r, 4)[-1]),
        "max_T_K": float(np.nanmax(r["s"]["Temp"]))} for r in runs}

    # 5. Mineral assemblage at the centre
    fig, axs = plt.subplots(1, n, figsize=(5.2 * n, 4.2), sharey=True, constrained_layout=True)
    allg = []
    for r in runs:
        for g in central_phases(r):
            if g not in allg:
                allg.append(g)
    order = [g for g in GROUP_COLORS if g in allg]
    for ax, r in zip(np.atleast_1d(axs), runs):
        ser = central_phases(r)
        if order:
            ax.stackplot(r["t"], [ser.get(g, np.zeros(len(r["t"]))) for g in order],
                         colors=[GROUP_COLORS[g] for g in order], labels=order)
        else:
            ax.text(0.5, 0.5, "phase amounts not saved in this run", ha="center",
                    transform=ax.transAxes)
        ax.set_xscale("log"); ax.set_xlim(tmin, tmax); ax.set_ylim(0, 100)
        ax.set_title(r["label"]); ax.set_xlabel("Time (Myr)")
    np.atleast_1d(axs)[0].set_ylabel("wt% (centre cell)")
    handles = [plt.Rectangle((0, 0), 1, 1, color=GROUP_COLORS[g]) for g in order]
    fig.legend(handles, order, loc="outside right center", frameon=False)
    fig.savefig(os.path.join(args.out, "central_minerals.png"), dpi=130); plt.close(fig)

    # 6. pH at a rock cell (as in Demo.ipynb)
    fig, ax = plt.subplots(figsize=(7.5, 4), constrained_layout=True)
    for k, r in enumerate(runs):
        ph = ph_series(r, args.ph_cell)
        ok = ~np.isnan(ph)
        ax.plot(r["t"][ok], ph[ok], styles[k % 4], marker="o", ms=2.5, lw=1, label=r["label"])
    ax.set_xscale("log"); ax.set_xlim(tmin, tmax); ax.set_xlabel("Time (Myr)")
    ax.set_ylabel(f"pH (cell {args.ph_cell})"); ax.legend(frameon=False)
    fig.savefig(os.path.join(args.out, "ph.png"), dpi=130); plt.close(fig)

    # 7. Chlorine reservoirs, ocean chloride, and element mass balance
    def reservoir_totals(r, el):
        d = r["d"]
        return {res: np.array([sum(c.get(el, 0.0) for c in d[res][j]) for j in range(len(r["t"]))])
                for res in ("RockComp", "AqComp", "IceComp")}

    def max_drift(r):
        d = r["d"]
        els = sorted({e for res in ("RockComp", "AqComp", "IceComp") for row in d[res] for c in row for e in c})
        worst = np.zeros(len(r["t"]))
        for e in els:
            tot = sum(reservoir_totals(r, e).values())
            if tot[0] > 0:
                worst = np.maximum(worst, np.abs(tot - tot[0]) / tot[0])
        return worst

    def ocean_chloride(r):
        d, s = r["d"], r["s"]
        out = np.full(len(r["t"]), np.nan)
        for j in range(len(r["t"])):
            cl = water = 0.0
            for i in range(s["Celltype"].shape[1]):
                if s["Celltype"][j, i] == 2:
                    c = d["AqComp"][j][i]
                    cl += c.get("Cl", 0.0)
                    water += sum(c.values()) - c.get("Cl", 0.0)
            if water > 0:
                out[j] = cl / 0.035453 / water
        return out

    has_cl = [any(c.get("Cl", 0) for row in r["d"]["RockComp"][:1] + r["d"]["IceComp"][:1] for c in row) for r in runs]
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.4), constrained_layout=True)
    names = {"RockComp": "rock", "AqComp": "water", "IceComp": "ice"}
    colors = {"RockComp": "#b08850", "AqComp": "#2f6db5", "IceComp": "#7cc7d9"}
    for k, (r, hc) in enumerate(zip(runs, has_cl)):
        if not hc:
            continue
        tot = reservoir_totals(r, "Cl")
        grand = sum(tot.values())
        for res, x in tot.items():
            axs[0].plot(r["t"], 100 * x / grand, styles[k % 4], color=colors[res], lw=1.6,
                        label=f"{names[res]} ({r['label'].split(':')[0]})")
    axs[0].set_title("Chlorine by reservoir (% of total)"); axs[0].legend(frameon=False, fontsize=9)
    for k, r in enumerate(runs):
        ocl = ocean_chloride(r)
        ok = ~np.isnan(ocl)
        if has_cl[k]:
            axs[1].plot(r["t"][ok], ocl[ok], styles[k % 4], lw=1.6, label=r["label"])
    axs[1].set_yscale("log"); axs[1].set_title("Ocean chloride (mol per kg water)"); axs[1].legend(frameon=False, fontsize=9)
    for k, r in enumerate(runs):
        axs[2].plot(r["t"], np.maximum(max_drift(r), 1e-17), styles[k % 4], lw=1.4, label=r["label"])
    axs[2].set_yscale("log"); axs[2].set_ylim(1e-17, 1e-6)
    axs[2].set_title("Worst element mass drift (relative)"); axs[2].legend(frameon=False, fontsize=9)
    for ax in axs:
        ax.set_xscale("log"); ax.set_xlim(tmin, tmax); ax.set_xlabel("Time (Myr)")
    fig.savefig(os.path.join(args.out, "chlorine_mass_balance.png"), dpi=130); plt.close(fig)
    summary["max_element_drift"] = {r["label"]: float(max_drift(r).max()) for r in runs}

    # 8. Water composition through time and radius (Cl and N mass fractions of each cell's water)
    tracers = [("Cl", "Cl in water (mass fraction)"), ("N", "N in water (mass fraction)")]
    fig, axs = plt.subplots(len(tracers), n, figsize=(5.2 * n, 3.8 * len(tracers)), sharex=True,
                            sharey=True, constrained_layout=True, squeeze=False)
    from matplotlib.colors import LogNorm
    for row, (el, title) in enumerate(tracers):
        grids = []
        for r in runs:
            g = np.full(r["s"]["Temp"].shape, np.nan)
            for j, row_c in enumerate(r["d"]["AqComp"]):
                for i, c in enumerate(row_c):
                    tot = sum(c.values())
                    if tot > 0 and c.get(el, 0) > 0:
                        g[j, i] = c[el] / tot
            grids.append(g)
        finite = np.concatenate([g[np.isfinite(g)] for g in grids]) if grids else np.array([])
        if finite.size == 0:
            continue
        lo, hi = np.percentile(finite, 1), finite.max()
        for col, (r, g) in enumerate(zip(runs, grids)):
            ax = axs[row, col]
            T, _ = np.meshgrid(r["t"], np.arange(g.shape[1]), indexing="ij")
            pm = ax.pcolormesh(T, r["s"]["Top"] / 1e3, g, cmap="viridis", shading="nearest",
                               norm=LogNorm(vmin=max(lo, hi * 1e-4), vmax=hi))
            ax.set_xscale("log"); ax.set_xlim(tmin, tmax)
            if row == 0:
                ax.set_title(r["label"])
            if row == len(tracers) - 1:
                ax.set_xlabel("Time (Myr)")
            if col == 0:
                ax.set_ylabel("Radius (km)")
        fig.colorbar(pm, ax=axs[row, :], label=title, shrink=0.9)
    fig.savefig(os.path.join(args.out, "water_composition.png"), dpi=120); plt.close(fig)

    with open(os.path.join(args.out, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
