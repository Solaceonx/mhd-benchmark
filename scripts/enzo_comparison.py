"""Paired Enzo planar sensitivity study. Run from the repo with python scripts/enzo_comparison.py.

Inputs in newcodes_results: original mhd-results-{newcodes,moretests} and the
planar subset (pilot + plane) of mhd-results-enzo-improved-r2, extracted as
mhd-enzo-plane-56139661. Keep input.toml, environment.toml, run.toml, diagnostics.csv,
enzo.par and the final state from each rerun. Also needs the sweep's restricted
AthenaK references, code_clocks.tsv and progress/media/analysis/<test>/data.json.
"""
import csv
import json
import math
import tomllib
from pathlib import Path

import numpy as np

import added_tests
import sweep_data as sd
import work_precision as wp
from test_diagnostics import compute_errors

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "newcodes_results"
OUT = ROOT / "manuscript" / "tables"
NEW = DATA / "mhd-enzo-plane-56139661"
VARIANTS = {"Dedner": "fl_dedner_ch06", "CT": "fl_ct2_theta1"}
LABELS = {
    "field_loop_novz": "Loop, zero vertical speed", "field_loop": "Loop, vertical flow",
    "entropy": "Entropy", "alfven": "Alfvén", "alfven_oblique": "Oblique Alfvén",
    "fast_wave": "Fast wave", "slow_wave": "Slow wave",
    "brio_wu": "Brio–Wu", "brio_wu_rotated": "Rotated Brio–Wu", "toth": "Tóth",
    "blast_2d_b0": "Blast, B = 0", "blast_2d_b50": "Blast, B = 50", "blast_2d_b100": "Blast, B = 100",
    "rotor": "Rotor", "orszag_tang": "Orszag–Tang", "kh_uniform": "KH, uniform",
    "kh_localized": "KH, localized", "gem": "GEM", "current_sheet": "Current sheet", "uniform": "Uniform state",
}
TARGETS = {t: k for t, k in wp.TESTS if t in LABELS}
BINARY = "5119d4c9921e56abf00d806d98fac315e7932ba458bc36c26262336f300ddc68"


def state(path, n):
    u = np.fromfile(path, dtype="<f4").reshape((n, n, 9), order="F")
    assert np.isfinite(u).all(), path
    return u


def measure(sw, part, run, field):
    t, n, f = run["test"], run["N"], run["frames"][-1]
    u = state(part / f["file"], n)
    if t == "toth":
        b = u.astype(float)
        delta = (b[..., 5] + 2*b[..., 6]) / math.sqrt(5) / added_tests.EXACT_BN - 1
        return float(np.abs(delta[b[..., 0] > 1.5]).mean())
    key = field + "_relative_L1"
    if key in f.get("errors", {}):
        return f["errors"][key]
    ref = sw.meta(t, "athenak_reference", 4096, 42)["frames"][-1]
    assert math.isclose(ref["time"], f["time"], abs_tol=1e-6), t
    path = sw.path(t, "athenak_reference", 4096, ref["restricted"][str(n)], 42)
    return compute_errors(u, state(path, n))[key]


def read(sw, root, v, t, n, field):
    d = root / f"{t}-enzo-{v}-run-N{n}-s42" / "data"
    part = d / f"enzo_{v}_r1"
    inp = tomllib.loads((d / "input.toml").read_text())
    env = tomllib.loads((d / "environment.toml").read_text())
    r = tomllib.loads((part / "run.toml").read_text())
    assert (r["variant"], r["test"], r["N"], r["seed"], r["repeat"]) == (v, t, n, 42, 1)
    assert env["launcher"] == "srun -n 16" and r["timing_valid"] and r["status"] == "complete", d
    with (part / "diagnostics.csv").open() as fh:
        diag = list(csv.DictReader(fh))
    assert len(diag) == len(r["frames"]) == inp["frames"] and all(x["finite"] == "true" for x in diag), d
    assert all(math.isclose(x, inp["t_end"], abs_tol=1e-6) for x in
               [r["time_reached"], r["frames"][-1]["time"], float(diag[-1]["time"])]), d
    cfg = r["settings"]
    assert cfg["ReconstructionMethod"] == 0 and cfg["cfl"] == 0.3
    ct = "ct" in v
    assert (cfg["HydroMethod"], cfg["RiemannSolver"], cfg.get("MHD_CT_Method")) == (
        (6, 6, 2) if ct else (4, 1, None)), d
    if root == NEW:
        assert env["executable_sha256"] == BINARY
        if ct:
            assert cfg["Theta_Limiter"] == 1 and "Theta_Limiter = 1.0" in (part / "enzo.par").read_text()
        else:
            assert cfg["dedner_ch"] == 0.6
    else:
        assert cfg.get("Theta_Limiter", 1.5) == 1.5 and cfg.get("dedner_ch", 0.3) == 0.3
    seconds = (r["code_seconds"] if r.get("code_timer") else sd.NEWCODE_CLOCKS[(d.parent.name, part.name)][0])
    error = measure(sw, part, r, field)
    assert seconds > 0 and np.isfinite(error) and error >= 0
    retention = float(diag[-1]["magnetic"]) / float(diag[0]["magnetic"]) if t.startswith("field_loop") else None
    return inp, dict(error=error, steps=r["steps"], updates=n*n*r["steps"], seconds=seconds,
                     loop_energy_fraction=retention, peak_abs_energy_drift=max(abs(float(x["energy_drift"])) for x in diag),
                     min_pressure=min(float(x["pressure_min"]) for x in diag),
                     max_nonpositive_cells=max(int(x["nonpositive_pressure_cells"]) for x in diag), node=env["device"])


def compare(sw):
    rows, targets = [], []
    for t in LABELS:
        added = t in added_tests.TESTS
        field = TARGETS.get(t, {"field_loop": "magnetic", "toth": "normal_B"}.get(t, "density"))
        if not added:
            archive = json.loads((wp.ANALYSIS / t / "data.json").read_text())
            errors = {(g["method"], g["N"]): g["errors"][-1]["values"][field+"_relative_L1"]
                      for g in archive["diagnostics"] if g.get("seed", 42) == 42 and g["errors"]
                      and g["method"] in {"enzo_ct", "enzo_dedner", wp.BASE[0]}}
        for branch, variant in VARIANTS.items():
            original = "dedner" if branch == "Dedner" else ("ct2" if added else "ct")
            base = added_tests.DATA if added else DATA / "mhd-results-newcodes"
            group = []
            for n in (32, 64, 128, 256, 512):
                if n == 32 and t in {"gem", "kh_localized", "kh_uniform"}:
                    continue
                a, old = read(sw, base, original, t, n, field)
                b, new = read(sw, NEW, variant, t, n, field)
                assert a == b, (t, n)
                if not added:
                    assert math.isclose(errors["enzo_"+original, n], old["error"], rel_tol=1e-7), (t, n, original)
                else:
                    check = (added_tests.normal_field("enzo", original, n)[1] if t == "toth"
                             else added_tests.wave_error("enzo", original, t, n))
                    assert math.isclose(check, old["error"]), (t, n)
                row = dict(test=t, branch=branch, N=n, field=field)
                for key in old:
                    row["old_"+key], row["new_"+key] = old[key], new[key]
                    if key in ("error", "steps", "seconds"):
                        row[key+"_ratio"] = new[key] / old[key] if old[key] else None
                rows.append(row)
                group.append(row)
            if t in TARGETS:
                goal = dict(test=t, branch=branch, target=errors[wp.BASE])
                for cost in ("updates", "seconds"):
                    for side in ("old", "new"):
                        curve = dict(points=[dict(N=x["N"], error=x[side+"_error"], cost=x[side+"_"+cost]) for x in group])
                        hit = wp.at_error(curve, goal["target"])
                        goal[side+"_N"], goal[side+"_"+cost], goal[side+"_bound"] = hit or (None, None, None)
                    comparable = goal["old_bound"] is False and goal["new_bound"] is False
                    goal[cost+"_ratio"] = goal["new_"+cost] / goal["old_"+cost] if comparable else None
                targets.append(goal)
    assert len(rows) == 194 and len(targets) == 26
    return rows, targets


def save(name, rows):
    with (OUT / (name+".csv")).open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def report(rows, targets):
    for branch in VARIANTS:
        group = [x for x in rows if x["branch"] == branch]
        goals = [x for x in targets if x["branch"] == branch]
        print(branch, len(group), "pairs")
        for key in ("updates", "seconds"):
            print(key, [sum(x[side+"_"+key] for x in group) for side in ("old", "new")])
        for grid in (None, 512):
            e = np.array([x["error_ratio"] for x in group if (not grid or x["N"] == grid)
                          and not x["test"].startswith("field_loop") and x["error_ratio"] is not None])
            print(grid or "all", "non-loop ratios below 0.9 / within 10% / above 1.1",
                  sum(e < .9), sum(abs(e-1) <= .1), sum(e > 1.1), "median", np.median(e))
        print("hits", [sum(x[side+"_N"] is not None for x in goals) for side in ("old", "new")])
        for omit in ((), ("current_sheet", "orszag_tang")):
            costs = [x["updates_ratio"] for x in goals if x["updates_ratio"] and x["test"] not in omit]
            print("median update ratio", np.median(costs), "on", len(costs), "tests, omitting", omit)
        worst = max(group, key=lambda x: x["new_peak_abs_energy_drift"])
        print("largest drift", worst["test"], worst["N"], worst["new_peak_abs_energy_drift"])


if __name__ == "__main__":
    rows, targets = compare(sd.Sweep())
    report(rows, targets)
    save("enzo_2d", rows)
    save("enzo_targets", targets)
