"""
Direct interface to Perple_X's MEEMUM (replaces the Rcrust + R + rpy2 layer).

For one pressure, temperature and bulk composition, run_meemum() writes a MEEMUM
build file, runs MEEMUM, and parses its output into the same table Rcrust used to
produce: one row per phase (named like "Ol_rs", duplicates "F_rs", "F_1_rs") plus
"Bulk_rs", with columns 'mass', 'wt%', 'vol%', 'mol%', 'mol', the elements,
'N(g)', 'G(J)', ..., 'Density(kg/m3)', ..., 'Enthalpy (J/kg)', 'Heat Capacity (J/K/kg)'.

The parsing follows Rcrust's read.meemum (Rcrust 2019-12-04, meemum_connect.r); given
the same MEEMUM input, the table is identical to the one Rcrust produced (checked).

Each call runs in its own working directory (a pool of them, so calls can run in
parallel). Data files are linked there under short names, which also avoids
Perple_X's 100-character limit on file paths.
"""
import hashlib
import os
import queue
import random
import re
import subprocess
import threading
from contextlib import contextmanager

import WOW
from diagnostics import ExternalToolError, InvalidStateError

_TEMPLATE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "perplex_build_template.dat")
_PROJECT = "parse_meem"
_LINKS = {"thermo": "thermo.dat", "solution": "solution.dat", "options": "options.dat"}

_pool = None
_pool_lock = threading.Lock()


# ----------------------------------------------------------------------------
# Number formatting
# ----------------------------------------------------------------------------
def format_number(x):
    """
        Text for a number sent to MEEMUM: the shortest decimal that reads back as
        exactly the same double. (Rcrust sent R's 15-significant-digit text instead,
        which rounds the last digits.)
    """
    return repr(float(x))


def add_input_noise(comp, P_kbar, T_C):
    """
        The inputs with their last digits changed (see WOW.perplex_noise_seed); unchanged
        if no seed is set. The random numbers are seeded by the seed and the inputs.
    """
    seed = WOW.perplex_noise_seed
    if seed is None:
        return comp, P_kbar, T_C
    text = repr((int(seed), float(P_kbar), float(T_C), [(el, float(v)) for el, v in comp.items()]))
    rng = random.Random(int.from_bytes(hashlib.sha256(text.encode()).digest()[:8], "big"))

    def f():
        return 1.0 + WOW.perplex_noise * rng.uniform(-1.0, 1.0)
    T_K = (T_C + 273.15) * f()
    return {el: v * f() for el, v in comp.items()}, P_kbar * f(), T_K - 273.15


# ----------------------------------------------------------------------------
# Working directories
# ----------------------------------------------------------------------------
def _make_workdir(n):
    root = os.path.join(WOW.main_directory, "rock", "perplex_work", f"w{n}")
    os.makedirs(root, exist_ok=True)
    for key, link in _LINKS.items():
        src = WOW.perplex_files[key]
        if not os.path.exists(src):
            raise InvalidStateError(f"Perple_X {key} file not found: {src} (set WOW.perplex_files)")
        dst = os.path.join(root, link)
        if os.path.islink(dst) or os.path.exists(dst):
            os.remove(dst)
        os.symlink(src, dst)
    return root


def _workdir_pool():
    global _pool
    with _pool_lock:
        if _pool is None:
            n = max(1, getattr(WOW, "parallel_workers", 1))
            _pool = queue.Queue()
            for i in range(n):
                _pool.put(_make_workdir(i))
        return _pool


@contextmanager
def workdir():
    """Borrow a MEEMUM working directory that no other thread is using."""
    q = _workdir_pool()
    d = q.get()
    try:
        yield d
    finally:
        q.put(d)


# ----------------------------------------------------------------------------
# Running MEEMUM
# ----------------------------------------------------------------------------
def build_file_text(comp):
    """MEEMUM build file for a composition {element: weight amount} (in this order)."""
    with open(_TEMPLATE) as f:
        t = f.read()
    comps = "".join(f"{el}     1  {format_number(v)}  0.00000  weight amount\n" for el, v in comp.items())
    return (t.replace("{THERMO}", _LINKS["thermo"])
             .replace("{SOLUTION}", _LINKS["solution"])
             .replace("{OPTIONS}", _LINKS["options"])
             .replace("{COMPONENTS}", comps))


def run_meemum(comp, P_kbar, T_C, wd):
    """
        Run MEEMUM in working directory wd for bulk composition comp ({element: wt},
        any total), pressure P_kbar (kbar) and temperature T_C (deg C).
        Returns the output as a list of lines. The output is also saved as
        wd/meemum_output.txt.
    """
    with open(os.path.join(wd, _PROJECT + ".dat"), "w") as f:
        f.write(build_file_text(comp))
    out_file = os.path.join(wd, "meemum_output.txt")
    if os.path.exists(out_file):
        os.remove(out_file)
    stdin = "\n".join([_PROJECT, "n", format_number(T_C + 273.15), format_number(P_kbar * 1000), "0", "0"]) + "\n"
    timeout = getattr(WOW, "external_timeouts", {}).get("perplex", 600)
    try:
        r = subprocess.run([WOW.perplex_meemum], input=stdin, cwd=wd, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, text=True, errors="replace", timeout=timeout)
    except subprocess.TimeoutExpired as e:
        raise ExternalToolError(f"MEEMUM did not finish within {timeout} s and was stopped "
                                f"(T={T_C:.2f} C, P={P_kbar:.4f} kbar)") from e
    except OSError as e:
        raise ExternalToolError(f"could not start MEEMUM ({WOW.perplex_meemum}): {e}") from e
    with open(out_file, "w") as f:
        f.write(r.stdout)
    # R's system(intern=TRUE) splits the output into lines without the newline
    lines = r.stdout.split("\n")
    if lines and lines[-1] == "":
        lines = lines[:-1]
    return lines, out_file


# ----------------------------------------------------------------------------
# Parsing (follows Rcrust read.meemum)
# ----------------------------------------------------------------------------
def _block(lines, title):
    """Lines of the table that follows the first line containing title."""
    idx = next((i for i, l in enumerate(lines) if title in l), None)
    if idx is None:
        raise ValueError(f"'{title}' not found in MEEMUM output")
    sel = lines[idx + 1:]
    while sel and sel[0] == "":
        sel = sel[1:]
    first_empty = next((i for i, l in enumerate(sel) if len(l) == 0), None)
    if first_empty is None:
        raise ValueError(f"end of '{title}' table not found")
    n_rows = first_empty - 1  # header + n_rows data lines
    return [l.strip(" \t\r\n") for l in sel[:n_rows + 1]], n_rows


def _table(lines, title):
    text, n_rows = _block(lines, title)
    text = [t.replace(" %", "%").replace("System - fluid", "System-fluid")
             .replace("Poisson ratio", "Poisson_ratio") for t in text]
    tokens = [re.split(r"\s+", t) if t else [""] for t in text]
    cols = ["Phase"] + tokens[0]
    data = [tok for row in tokens[1:] for tok in row]
    if n_rows <= 0 or len(data) != n_rows * len(cols):
        raise ValueError(f"unexpected layout of '{title}' table")
    rows = [data[i * len(cols):(i + 1) * len(cols)] for i in range(n_rows)]
    # number duplicate phase names: F, F_1, F_2, ...
    seen = {}
    for row in rows:
        name = row[0]
        if name in seen:
            seen[name] += 1
            row[0] = f"{name}_{seen[name]}"
        else:
            seen[name] = 0
    return cols, rows


def _merge(a, b):
    """Rcrust merge_matrix: union of first columns, tables placed side by side by row position."""
    cols_a, rows_a = a
    cols_b, rows_b = b
    names = []
    for r in rows_a + rows_b:
        if r[0] not in names:
            names.append(r[0])
    n = max(len(rows_a), len(rows_b))
    if len(names) != n:
        raise ValueError("MEEMUM tables list different phases")
    rows_a = rows_a + [[None] * len(cols_a) for _ in range(n - len(rows_a))]
    rows_b = rows_b + [[None] * len(cols_b) for _ in range(n - len(rows_b))]
    rows = [[names[i]] + rows_a[i][1:] + rows_b[i][1:] for i in range(n)]
    return cols_a + cols_b[1:], rows


def _as_number(s):
    if s is None:
        return float("nan")
    try:
        return float(s)
    except ValueError:
        try:
            return float(s.replace("D", "E").replace("d", "e"))
        except ValueError:
            return float("nan")


def parse_meemum(lines, comp):
    """
        Parse MEEMUM output into (rows, names): rows is a list of {column: value} dicts
        (one per phase, then "Bulk_rs"), names the matching row names, as Rcrust did.
        comp is the bulk composition sent to MEEMUM (element order matters).
    """
    elements = list(comp)
    cols, rows = _table(lines, "Phase Compositions")
    # element columns last, in the order of the composition
    order = [c for c in cols if c not in elements] + elements
    idx = [cols.index(c) for c in order]
    pc = (order, [[r[i] for i in idx] for r in rows])
    merged = _merge(_merge(pc, _table(lines, "Molar Properties and Density")),
                    _table(lines, "Seismic Properties"))
    cols, rows = merged
    out_cols = cols[1:]
    names = [r[0] for r in rows]
    values = [[_as_number(v) for v in r[1:]] for r in rows]

    # drop the "System-fluid" row
    keep = [i for i, n in enumerate(names) if "System-fluid" not in n]
    names = [names[i] for i in keep]
    values = [values[i] for i in keep]
    names = ["Bulk_rs" if n == "System" else n for n in names]
    if "Bulk_rs" not in names:
        raise ValueError("no System row in MEEMUM output")
    b = names.index("Bulk_rs")

    # Bulk_rs: normalised input composition, 100 %, from the values as sent to MEEMUM
    c0 = {el: float(format_number(comp[el])) for el in elements}
    total = 0.0
    for el in elements:
        total += c0[el]
    for el in elements:
        values[b][out_cols.index(el)] = c0[el] / total * 100
    for c in ("wt%", "vol%", "mol%"):
        if c in out_cols:
            values[b][out_cols.index(c)] = 100.0
    # mass column first: wt% / 100 * mass (mass = 100)
    wt = out_cols.index("wt%")
    out_cols = ["mass"] + out_cols
    values = [[v[wt] / 100 * 100.0] + v for v in values]

    # bulk properties (Enthalpy, Heat Capacity, ...) on Bulk_rs, 0 elsewhere
    text, _ = _block(lines, "Other Bulk Properties")
    parts = [p.strip(" \t\r\n") for t in text for p in t.split("=")]
    pairs = list(zip(parts[0::2], parts[1::2]))
    for name, val in pairs:
        out_cols.append(name)
        for i, v in enumerate(values):
            v.append(_as_number(val) if i == b else 0.0)

    # "_rs" labels
    names = [n if n == "Bulk_rs" else n + "_rs" for n in names]
    rows = [dict(zip(out_cols, v)) for v in values]
    return rows, names


def meemum_enthalpy(lines):
    """
        Solid enthalpy (J/kg) from MEEMUM output, or the total enthalpy if there is no
        solid enthalpy line (as WOW did with Rcrust's output file). None if absent.
    """
    for key in ("Solid Enthalpy (J/kg)", "Enthalpy (J/kg)"):
        line = next((l for l in lines if key in l), None)
        if line is not None:
            m = re.search(r'[-+]?\d*\.\d+E[-+]?\d+', line)
            return float(m.group(0)) if m else None
    return None


def meemum_error(lines):
    """(code, message) for the first "**error verNNN**" in MEEMUM output, or None."""
    for i, line in enumerate(lines):
        m = re.search(r"\*\*error ver(\d+)\*\*(.*)", line)
        if m:
            following = [l.strip() for l in lines[i + 1:i + 4] if l.strip()]
            return m.group(1), " ".join([m.group(2).strip()] + following)
    return None


def equilibrate(comp, P_kbar, T_C):
    """
        Phase equilibrium for bulk composition comp ({element: wt}) at P_kbar, T_C.
        Returns (rows, names, enthalpy, error, output_file). If MEEMUM produced no
        usable assemblage, rows and names are empty, enthalpy is None and error is
        MEEMUM's (code, message) if it reported one. output_file is MEEMUM's output
        (it may be overwritten by a later call).
    """
    with workdir() as wd:
        # (the noise goes only to MEEMUM; Bulk_rs keeps the unperturbed composition)
        lines, out_file = run_meemum(*add_input_noise(comp, P_kbar, T_C), wd)
        try:
            rows, names = parse_meemum(lines, comp)
        except (ValueError, IndexError):
            return [], [], None, meemum_error(lines), out_file
        return rows, names, meemum_enthalpy(lines), None, out_file
