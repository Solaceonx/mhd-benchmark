"""The three tests added on 2026-12-14 (sherlock_moretests/README.md) for the paper: the fast and slow magnetosonic waves
(exact nonlinear simple waves along (1, 2)/sqrt(5), density amplitude 0.02, one period) and Toth's shock tube at the same
tilt, for every code (lyxia: "let's add that for everything"; 2026-12-15 "update the paper with gizmo": GIZMO's suite is
where these come from).

    python3 scripts/added_tests.py          prints the tables; manuscript_figures.added_tests draws the figure and
                                            manuscript_numbers.added_tests_numbers writes the macros

Data: newcodes_results/mhd-results-moretests/ (the pack of sherlock_moretests/pack_moretests.sbatch). Measures:
  waves: the end-time density error relative to the exact wave, as every run records it (density_relative_L1);
  Toth: B.n, the field along the flow, which the exact solution keeps at 5/sqrt(4 pi) everywhere; between the shocks
  (density above 1.5) its mean departure (`offset`) and mean absolute departure (`spread`) relative to that value. A scheme
  that does not keep div B = 0 can settle on a wrong value there at any resolution (Toth 2000; Hopkins & Raives 2016).
"""
import math
import sys
import tomllib
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/"newcodes_results"/"mhd-results-moretests"
import importlib.util  # noqa: E402
_spec = importlib.util.spec_from_file_location("moretests_tasks", ROOT/"sherlock_moretests"/"tasks.py")   # not `tasks`: other
tasks = importlib.util.module_from_spec(_spec);_spec.loader.exec_module(tasks)                            # campaigns have one

TESTS = ("fast_wave", "slow_wave", "toth")
GRIDS = tuple(int(n) for n in tasks.GRIDS.split(","))
EXACT_BN = 5/math.sqrt(4*math.pi)
NO_WAVE = 0.0127              # the density error of a uniform state against the waves (amplitude 0.02)
# the paper's labels (paper_common) for the few whose name differs here
LABEL = {"mhdale_ale_l2": "mhdale_ale"}


def setups():
    """[(code, variant, label as in the paper)] of every set-up that ran."""
    return [(c, v, LABEL.get(tasks.method(c, v), tasks.method(c, v))) for c in tasks.SETUPS for v in tasks.SETUPS[c]]


def record(code, variant, test, n, *, completion_only=False):
    d = DATA/tasks.rundir(code, variant, test, n)/"data"/f"{tasks.method(code, variant)}_r1"
    if code=="mhdale" and not completion_only:
        from ale_paper_audit import eligible
        if not eligible("added",test,n,variant):return d,None
    try:return d, tomllib.loads((d/"run.toml").read_text())
    except (OSError, tomllib.TOMLDecodeError):return d, None


def wave_error(code, variant, test, n):
    d, r = record(code, variant, test, n)
    if r is None or r.get("status") != "complete" or not r.get("frames"):return None
    return r["frames"][-1].get("errors", {}).get("density_relative_L1")


def normal_field(code, variant, n):
    """(offset, spread) of B.n between the shocks at the end time, or None."""
    d, r = record(code, variant, "toth", n)
    if r is None or r.get("status") != "complete":return None
    f = [x for x in r.get("frames", []) if x.get("file") and (d/x["file"]).is_file()]
    if not f:return None
    u = np.fromfile(d/f[-1]["file"], dtype="<f4")
    if u.size < n*n*9:return None
    u = (u.reshape((n, n, 9), order="F") if u.size == n*n*9 else u.reshape((n, n, -1, 9), order="F")[:, :, 0]).astype(float)
    bn = (u[..., 5] + 2*u[..., 6])/math.sqrt(5)/EXACT_BN - 1;mid = u[..., 0] > 1.5
    return float(bn[mid].mean()), float(np.abs(bn[mid]).mean())


def end_state(code, variant, test, n):
    """The (n, n, 9) state at the end time of a finished run, or None (planar runs on N^3 cells keep one z plane)."""
    d, r = record(code, variant, test, n)
    if r is None or r.get("status") != "complete":return None
    f = [x for x in r.get("frames", []) if x.get("file") and (d/x["file"]).is_file()]
    if not f or abs(f[-1]["time"] - r["frames"][-1]["time"]) > 1e-9:return None
    u = np.fromfile(d/f[-1]["file"], dtype="<f4")
    if u.size < n*n*9:return None
    return (u.reshape((n, n, 9), order="F") if u.size == n*n*9 else u.reshape((n, n, -1, 9), order="F")[:, :, 0]).astype(float)


REFERENCE = DATA/"toth-athenak-reference-reference-N4096-s42"/"data"/"athenak_reference_r1"


def toth_reference(n):
    """AthenaK PPM4/HLLD/RK3 at 4096^2 averaged onto n x n at the end time (its last restricted frame), or None."""
    files = sorted(REFERENCE.glob(f"ref_N{n}_*.bin"))
    return np.fromfile(files[-1], dtype="<f4").reshape((n, n, 9), order="F").astype(float) if files else None


def relative_l1(a, ref):
    """test_diagnostics.compute_errors' density_relative_L1: <|rho - rho_ref|> / <|rho_ref|>."""
    return float(np.abs(a[..., 0] - ref[..., 0]).mean()/np.abs(ref[..., 0]).mean())


def toth_density(code, variant, n):
    """(error against AthenaK at 4096^2, difference from the same set-up at 512^2 averaged onto n) of Toth's tube at n^2."""
    u, ref = end_state(code, variant, "toth", n), toth_reference(n)
    if u is None or ref is None:return None, None
    fine = end_state(code, variant, "toth", 512);own = None
    if fine is not None and n < 512:
        r = 512//n;own = relative_l1(u, fine.reshape(n, r, n, r, 9).mean(axis=(1, 3)))
    return relative_l1(u, ref), own


def order(errors):
    """Median order between successive grids from 64 up (the coarsest are not yet in the asymptotic range)."""
    o = [math.log2(errors[a]/errors[b]) for a, b in zip(GRIDS[1:], GRIDS[2:]) if errors.get(a) and errors.get(b)]
    return float(np.median(o)) if o else None


def table():
    """{label: {"fast_wave": {n: err}, "slow_wave": {...}, "toth": {n: (offset, spread)}}} of every set-up."""
    out = {}
    for c, v, label in setups():
        e = {t: {n: x for n in GRIDS if (x := wave_error(c, v, t, n)) is not None} for t in ("fast_wave", "slow_wave")}
        e["toth"] = {n: x for n in GRIDS if (x := normal_field(c, v, n)) is not None}
        e["toth_density"] = {n: x for n in GRIDS if (x := toth_density(c, v, n)[0]) is not None}
        if any(e.values()):out[label] = e
    return out


def main():
    T = table()
    for t in ("fast_wave", "slow_wave"):
        print(t)
        for label, e in sorted(T.items(), key=lambda kv: kv[1][t].get(256, 9)):
            if e[t]:print(f"  {label:24s}", " ".join(f"{e[t].get(n, float('nan')):.1e}" for n in GRIDS), f" order {order(e[t]) or float('nan'):.1f}")
    print("toth: spread (offset) of B.n between the shocks")
    for label, e in sorted(T.items(), key=lambda kv: kv[1]["toth"].get(512, (0, 9))[1]):
        if e["toth"]:print(f"  {label:24s}", " ".join(f"{100*e['toth'][n][1]:5.2f}%" if n in e["toth"] else "    - " for n in GRIDS),
                           f" offset at the finest {100*e['toth'][max(e['toth'])][0]:+.2f}%")


if __name__ == "__main__":
    main()
