"""Every number the manuscript quotes, computed from the records, as LaTeX macros: manuscript/numbers.tex.

    python3 scripts/manuscript_numbers.py

Reads what the other scripts wrote (no new measurement here): the run counts (build_home.count), the Mach 9 decay
analysis (progress/media/analysis/decay_k11.json, manuscript_decay.py), the order x solver study
(work_precision.table), the driven-turbulence summary (turb_results/summary.csv, sherlock_turb/summarize.py) and the
nested-grid analysis (progress/media/nested/nested.json, nested_figures.py). Run those first when their data change.
The sensitivity checks also reuse the saved work--precision curves and the decay spectra with alternate references.
Macro names are letters only (LaTeX); each line carries a comment saying where the number comes from.
"""
import csv
import json
import re
import subprocess
import statistics

import numpy as np
import sys
from collections import Counter
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sweep_data as sd  # noqa: E402
import paper_common as pc  # noqa: E402

ROOT = sd.ROOT
OUT = ROOT/"manuscript"/"numbers.tex"
M = []          # (name, value, comment)
FP_SPEED = {}   # fp32/fp64 cell-update rate of AthenaK and AthenaPK, filled by precision()
DECAY_HLL = ("athenak_matched", "athenapp_matched", "athenapk_matched", "pluto_ct_matched", "pluto_glm_matched", "enzo_dedner")


def ranked_ok(reached, finished):
    """A setup is ranked by its median time to accuracy if it reached the target on three quarters of the tests it finished,
    and finished at least 10 tests (a median over a few tests is not comparable; 2026-12-06)."""
    return reached >= .75*finished and finished >= 10


def pc_label(m):
    import paper_common as pc
    return pc.plain(pc.STYLE[m][1])


def put(name, value, comment=""):
    assert name.isalpha(), name
    M.append((name, value, comment))


def g(x, d=2):
    return f"{x:.{d}f}"


def thousands(n):
    return f"{n:,}".replace(",", "{,}")


def counts():
    import build_home as bh
    c = bh.count()
    put("nRuns", thousands(sum(c["campaign"].values()) + c["turb"] + c["nested"]), "every run of every campaign, turbulence and nests included (build_home.count)")
    put("nRunsBench", thousands(sum(c["campaign"].values())), "runs of the test-suite campaigns")
    put("nCodes", str(len(c["code"])), "codes")
    put("nTests", str(c["tests"]), "tests of the suite")
    put("nGridMin", str(c["grids"][0]), "coarsest grid");put("nGridMax", str(c["grids"][1]), "finest grid")
    for k, v in c["campaign"].items():put("nRuns" + "".join(ch for ch in k.capitalize().replace("2", "Two") if ch.isalpha()), thousands(v), f"runs of the {k} campaign")
    sys.path.insert(0, str(ROOT/"sherlock_newcodes"));import tasks as tk
    import added_tests as A
    suite_tests = tuple(tk.TESTS) + tuple(t for t in A.TESTS if t not in tk.TESTS)     # with the three added tests (2026-12-17)
    put("nPhysTests", str(len(suite_tests)), "physics tests of the suite, the three added ones included (timing and the time-step-jump variant excluded)")
    sys.path.insert(0, str(ROOT/"sherlock_sweep"/"codes"));import external as ex
    flat = sum(ex.planar(ex.load_config(ROOT/"sherlock_sweep"/"configs"/f"{t}.toml")) for t in suite_tests)
    put("nPlanarTests", str(flat), "planar tests");put("nCubeTests", str(len(suite_tests) - flat), "3D tests")
    put("nTurbRuns", str(c["turb"]), "driven-turbulence runs");put("nNestedRuns", str(c["nested"]), "nested-grid runs")
    labels = set()
    for f in (sd.SITE/"media"/"analysis").glob("*/data.json"):
        d = json.loads(f.read_text())
        if isinstance(d, dict) and "runs" in d:labels |= {r["method"] for r in d["runs"] if not r["method"].endswith("_reference")}
    # a rerun at another Courant number (and Castro's shipped Courant number and flattening) is the same scheme, not a setup
    labels -= set(sd.COURANT_OWN) | {m for m in sd.REFEREE2 if "_cfl" in m}
    labels.discard("ct")  # Only ct_fix enters the paper.
    put("nSetups", str(len(labels)), "distinct set-ups (code, scheme, precision) in the test analysis excluding references and superseded CT")


def decay():
    from manuscript_decay import MAIN

    J = json.loads((sd.SITE/"media"/"analysis"/"decay_k11.json").read_text());S = J["setups"]
    main = MAIN
    put("decayRef", J["reference_label"], "the reference: least diffusive finished 512^3 set-up");put("decayFinished", str(J["spread"]["finished_512"]), "set-ups finished at 512^3")
    fam = {S[m]["family"] for m in main if S[m].get("ek_ratio") is not None}
    put("decayFinishedCodes", {9: "nine", 10: "ten", 8: "eight", 11: "eleven", 12: "twelve", 13: "thirteen"}.get(len(fam), str(len(fam))), "codes among them")
    put("decayEKmin", g(J["spread"]["ek"][0], 3));put("decayEKmax", g(J["spread"]["ek"][1], 3), "E_K/ref at t = 0.2, 512^3")
    put("decayEMmin", g(J["spread"]["em"][0]));put("decayEMmax", g(J["spread"]["em"][1]), "E_M/ref at t = 0.2, 512^3")
    sw = sd.Sweep();runs = {}
    for m in main:
        for n in (64, 128, 256, 512):
            for s in (42, 43):
                if sw.diag("decay_supersonic", m, n, s) is not None:runs.setdefault(m, []).append(sw.finite_rows("decay_supersonic", m, n, s) == 11)
    never = [m for m in main if m in runs and not any(runs[m])]
    put("decaySetups", str(len([m for m in main if m in runs])), "set-ups that ran the decay test (fp64 and Abel et al.'s kernels)")
    put("decayNever", str(len(never)), "set-ups that finished no grid (64-512^3, two seeds)")
    put("decayNeverList", ", ".join(S[m]["label"] for m in never))
    best = [m for m in never if m.endswith("_best") or m == "cholla_ppmc"]
    put("decayNeverBest", str(len(best)), "of them the PPM-type/HLLD/RK3 'best' set-ups")
    nb = len({S[m]["family"] for m in best})
    put("decayNeverBestCodes", {4: "four", 5: "five", 6: "six", 7: "seven"}.get(nb, str(nb)), "the codes those set-ups belong to (gPLUTO has two)")
    put("decayAlways", str(sum(all(runs[m]) for m in runs)), "set-ups that finished every grid and seed they ran")
    for key, short in (("glm", "GlmLLF"), ("ct_fix", "CTproto"), ("athenak_matched", "AthenaK"), ("athenapp_matched", "Athenapp"), ("ramses_best", "Ramses"),
                       ("ramses2_best", "RamsesTwo"), ("athenapk_matched", "AthenaPK"), ("cholla_plmc", "Cholla"), ("pluto_ct_matched", "PlutoCT"),
                       ("pluto_glm_matched", "PlutoGLM"), ("enzo_dedner", "EnzoDedner"), ("enzo_ct", "EnzoCT"), ("ramses2_uct", "RamsesTwoUCT"), ("castro_ppm", "CastroPPM")):
        e = S.get(key, {})
        for f, nm in (("re_rel", "Re"), ("rm_rel", "Rm"), ("esb_u", "ESBu"), ("esb_b", "ESBb"), ("ek_ratio", "EK"), ("em_ratio", "EM"),
                      ("chi_k100", "Chi"), ("ps_k100", "Ps"), ("pd_k100", "Pd")):
            if e.get(f) is not None:put(f"decay{nm}{short}", g(e[f], 3 if f == "ek_ratio" else 2), f"{key}: {f}")
        if e.get("re_rel"):put(f"decayPm{short}", g(e["rm_rel"]/e["re_rel"]), f"{key}: relative magnetic Prandtl number, <J^2> over <2 Omega + 4/3 Delta>, both relative")
    # The follow-up flux-corrected setups have their own rows.
    for key, short in (("athenapk_best_fofc", "FofcBest"), ("athenapk_matched_fofc", "FofcMatched"),
                       ("athenak_best_fofc", "AthenaKFofc")):
        e = S.get(key, {})
        for f, nm in (("re_rel", "Re"), ("rm_rel", "Rm"), ("esb_u", "ESBu"), ("esb_b", "ESBb"), ("ek_ratio", "EK"), ("em_ratio", "EM"),
                      ("chi_k100", "Chi"), ("ps_k100", "Ps"), ("pd_k100", "Pd")):
            if e.get(f) is not None:put(f"decay{nm}{short}", g(e[f], 3 if f == "ek_ratio" else 2), f"{key}: {f}")
        if e.get("cost_h_512") is not None:put(f"decayCost{short}", g(e["cost_h_512"], 2), f"{key}: H100-hours to t = 0.2 at 512^3, seed 42")
    put("decayCostFofcOverRef", g(S["athenapk_best_fofc"]["cost_h_512"]/S[J["reference"]]["cost_h_512"], 0), "AthenaPK PPM/HLLD + FOFC over the reference: H100-hours at 512^3")
    fin = [m for m in main if "esb_u" in S[m]]
    for f, nm in (("esb_u", "ESBu"), ("esb_b", "ESBb")):
        v = [S[m][f] for m in fin];put(f"decay{nm}Min", g(min(v)));put(f"decay{nm}Max", g(max(v)), f"{f} over {len(v)} set-ups at 256^3")
    put("decayESBbFull", str(sum(S[m]["esb_b"] >= .999 for m in fin)), "set-ups whose magnetic spectrum stays within 25 % of the reference's to the Nyquist wave number")
    put("decayESBbSetups", str(len(fin)), "set-ups with a bandwidth at 256^3")
    if S.get("glm_fix_hlld", {}).get("esb_u") is not None:put("decayESBuGlmHLLD", g(S["glm_fix_hlld"]["esb_u"]), "GLM kernel HLLD (fixed): velocity bandwidth")
    # By Riemann solver: the two-wave (HLL/HLLE) set-ups, the HLLD set-ups other than the reference's scheme, and RAMSES
    groups = (("HLL", DECAY_HLL), ("HLLD", ("cholla_plmc", "enzo_ct", "castro_ppm")))
    for nm, ms in groups:
        ms = [m for m in ms if m in S and "ps_k100" in S[m]]
        for f, q in (("ps_k100", "Ps"), ("pd_k100", "Pd"), ("chi_k100", "Chi")):
            v = [S[m][f] for m in ms if S[m].get(f) is not None]
            put(f"decay{q}{nm}min", g(min(v)));put(f"decay{q}{nm}max", g(max(v)), f"{f} over the {nm} set-ups {ms}")
    # The spread of the relative measures between the two seeds (each seed against the reference's run of that seed)
    for f, nm in (("em_seeds", "EM"), ("ek_seeds", "EK"), ("re_seeds", "Re"), ("rm_seeds", "Rm")):
        v = [abs(S[m][f][1]/S[m][f][0] - 1) for m in main if len(S[m].get(f) or []) == 2 and m not in ("ramses2_uct",)]
        if v:put(f"decayRelSeed{nm}", g(100*max(v), 1), f"largest relative difference between the seeds of {f} (each against the reference of its seed), per cent")
    v = [abs(S[m][f][1] - S[m][f][0]) for m in main for f in ("esb_u_seeds", "esb_b_seeds") if len(S[m].get(f) or []) == 2]
    put("decayRelSeedESB", g(max(v), 3), "largest difference of a bandwidth between the seeds (fraction of Nyquist; one shell is 1/128)")
    seeds = [abs(S[m]["ek_seed_raw"]) for m in main if "ek_seed_raw" in S[m]]
    put("decaySeedEK", g(100*max(seeds), 1), "largest |E_K(seed 43)/E_K(seed 42) - 1| at t = 0.2 over the set-ups, per cent")
    seeds = [abs(S[m]["em_seed_raw"]) for m in main if "em_seed_raw" in S[m]]
    put("decaySeedEM", g(100*max(seeds), 1), "the same for E_M, per cent")
    v = J["energy_violations"]
    put("decayEnergyViolations", str(len(v)), "runs whose total energy moved by more than 1 % (not used)")
    if v:put("decayEnergyWorst", g(100*max(x["drift"] for x in v), 0), "the largest such change, per cent")
    put("decayEnergyTolerance", g(100*J["energy_tolerance"], 0))
    if v:                 # how far the excluded run's kinetic energy strays from the reference's run of the same seed
        import manuscript_decay as md
        w = v[0];a_ = md.series(sw, w["setup"], w["N"], w["seed"]);r_ = md.series(sw, J["reference"], w["N"], w["seed"])
        put("decayEnergyBadSetup", S[w["setup"]]["label"].split(",")[0]);put("decayEnergyBadEK", g(100*float(np.max(a_["ek"]/r_["ek"] - 1)), 0),
            "the excluded run: largest excess of E_K over the reference's, per cent")
        put("decayEnergyBadRe", g(float(a_["omega"][1:].mean()/r_["omega"][1:].mean()), 2), "and its 2 Omega + 4/3 Delta relative to the reference")
    others = [d for e in S.values() for d in e.get("energy_drift", {}).values() if d <= J["energy_tolerance"]]
    put("decayEnergyOthers", g(100*max(others), 2), "the largest change of total energy of every other run, per cent")
    a, b = S["ramses_best"], S["ramses2_best"]
    put("decayRamsesTwinEK", g(100*abs(a["ek_ratio"]/b["ek_ratio"] - 1), 2), "RAMSES (CPU) against RAMSES II (GPU), same scheme: E_K difference, per cent")
    put("decayRamsesTwinEM", g(100*abs(a["em_ratio"]/b["em_ratio"] - 1), 2))
    c = S["ramses2_uct"].get("cost_h_512");c32 = S["ramses2f32_uct"].get("cost_h_512")
    put("decayCostUCT", g(c, 2), "H100 hours to t = 0.2 at 512^3, RAMSES II UCT-HLLD fp64");put("decayCostUCTfp", g(c32, 2), "the same in fp32")
    put("decayCostEnzoCT", g(S["enzo_ct"]["cost_h_512"], 1), "Enzo CT, 128-core node hours")


def decay_reference_sensitivity():
    """Recompute the decay measures with the classic RAMSES and AthenaPK FOFC references."""
    import manuscript_decay as md

    others = ("ramses_best", "athenapk_best_fofc")
    results = md.analyse_references(alternatives=others)
    alternatives = [results[m]["setups"] for m in others]
    setups_by_reference = [r["setups"] for r in results.values()]

    def ranking(setups, metric):
        return sorted((m for m, row in setups.items() if metric in row), key=lambda m: (-setups[m][metric], m))

    largest_shift = 0
    shared_prefix = []
    for metric in ("ek_ratio", "em_ratio", "re_rel", "rm_rel"):
        rankings = [ranking(s, metric) for s in setups_by_reference]
        for a, b in combinations(rankings, 2):
            position = {m: i for i, m in enumerate(a)}
            largest_shift = max(largest_shift, max(abs(i - position[m]) for i, m in enumerate(b)))
            if metric in ("re_rel", "rm_rel"):
                shared_prefix.append(next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), len(a)))

    put("decayAltSetups", len(ranking(setups_by_reference[0], "re_rel")), "setups with usable 512^3 decay runs")
    put("decayAltTop", min(shared_prefix), "unchanged leading effective Reynolds ranks under both alternate references")
    put("decayAltRankShift", largest_shift, "largest displacement in the energy or effective Reynolds rankings")
    bandwidth_shift = max(abs(b[m][q] - row[q]) for a, b in combinations(setups_by_reference, 2)
                          for m, row in a.items() for q in ("esb_u", "esb_b") if q in row)
    put("decayAltESBPercent", g(100*bandwidth_shift, 1), "largest change of spectral bandwidth in percentage points of Nyquist")
    for q, name in (("ps_k100", "Sol"), ("pd_k100", "Dil")):
        values = [alt[m][q] for m in DECAY_HLL for alt in alternatives]
        put(f"decayAlt{name}Min", g(min(values)), "smallest two-wave power ratio under either alternate reference")
        put(f"decayAlt{name}Max", g(max(values)), "largest two-wave power ratio under either alternate reference")


def factorial():
    import work_precision as wp
    rows = wp.table()
    def gains(test, code, key):
        cells = dict(wp.GRID)[code];f = wp.factorial(rows[test], cells);return f[key] if f else None
    codes = [c for c, _ in wp.GRID]
    for test, nm in (("gem", "Gem"), ("kh_uniform", "KH"), ("brio_wu", "BrioWu"), ("orszag_tang", "OT")):
        v = [x for x in (gains(test, c, "solver_plm") for c in codes) if x]
        put(f"facHLLD{nm}Min", g(min(v), 1));put(f"facHLLD{nm}Max", g(max(v), 1), f"{test}: cost gain of HLLD over the HLL family at PLM, three codes")
    for test, nm in (("entropy", "Entropy"), ("alfven", "Alfven"), ("field_loop_3d", "LoopThree")):
        v = gains(test, "AthenaK, RK3", "order_hll")
        if v:put(f"facPPM{nm}AthenaK", g(v, 1), f"{test}: cost gain of PPM over PLM in AthenaK (HLLE)")
    shocks = ("brio_wu", "brio_wu_rotated", "orszag_tang", "rotor", "blast_2d_b0", "blast_2d_b50")
    v = [gains(t, "Abel GLM, Float32", "order_hll") for t in shocks];v = [x for x in v if x]
    put("facPPMAbelShockMin", g(min(v)));put("facPPMAbelShockMax", g(max(v)), "Abel et al.'s kernel: PPM's cost gain on the shock tests (below 1: slower)")
    v = [gains(t, "AthenaK, RK3", "order_hll") for t in shocks];v = [x for x in v if x]
    put("facPPMAthenaKShockMin", g(min(v), 1));put("facPPMAthenaKShockMax", g(max(v), 1), "AthenaK: PPM's cost gain on the shock tests")


def riemann_wave_family_checks():
    root = ROOT/"newcodes_results/mhd-results-riemann-wave-families/local-2026-11-30"
    runs = json.loads((root/"summary.json").read_text())["runs"]
    error = {(r["case"], r["n"], r["reconstruction"], r["solver"]): r["normalized_l1"] for r in runs}
    if len(runs) != 84 or len(error) != 84:
        raise ValueError("Incomplete AthenaK wave-family comparison")
    for case in ("contact-stationary", "rotation-stationary"):
        if any(error[case, n, r, "hlld"] > 1e-14 for n in (64, 128, 256) for r in ("plm", "ppm4")):
            raise ValueError(f"HLLD did not preserve the stationary jump in {case}")
    reconstruction, solver = [], []
    for case in ("contact-moving", "rotation-moving"):
        for n in (64, 128, 256):
            baseline = error[case, n, "plm", "hlle"]
            reconstruction.append(baseline/error[case, n, "ppm4", "hlle"])
            solver.append(baseline/error[case, n, "plm", "hlld"])
    put("waveFamilyRuns", len(runs), "completed one-dimensional AthenaK runs")
    for values, name in ((reconstruction, "Reconstruction"), (solver, "Solver")):
        for bound, label in ((min, "Min"), (max, "Max")):
            put(f"waveFamily{name}{label}", g(bound(values), 1), "Moving jump: reduction in normalized L1 error from PLM/HLLE")
    base = error["slow-wave", 256, "plm", "hlle"]
    put("waveFamilySlowSolver", g(base/error["slow-wave", 256, "plm", "hlld"], 2), "Slow wave: HLLE to HLLD error reduction at 256 cells")
    put("waveFamilySlowReconstruction", g(base/error["slow-wave", 256, "ppm4", "hlle"], 2), "Slow wave: PLM to PPM4 error reduction at 256 cells")


def factorial_smooth():
    """The HLLD gain (two-wave over HLLD cost to the target, PLM, RK3) on the smooth waves in AthenaK and Athena++."""
    d = json.loads((sd.SITE/"media"/"analysis"/"work_precision.json").read_text())
    def gain(t):
        out = []
        for a, b in (("athenak_plm_hlle_rk3", "athenak_plm_hlld"), ("athenapp_plm_hlle_rk3", "athenapp_plm_hlld")):
            r = d[t]["methods"]
            if a in r and b in r and r[a]["cost"] and r[b]["cost"]:out.append(r[a]["cost"]/r[b]["cost"])
        return out
    e = gain("entropy");put("facHLLDEntropyMin", g(min(e), 1));put("facHLLDEntropyMax", g(max(e), 1), "HLLD gain on the entropy wave")
    w = gain("alfven") + gain("alfven_oblique") + gain("field_loop_3d")
    put("facHLLDWaveMax", g(100*(max(abs(x - 1) for x in w)), 0), "largest |HLLD gain - 1| on the Alfven waves and 3D field loop, per cent")


def turbulence():
    """The driven-turbulence pilot (sherlock_turb/summarize.py -> turb_results/summary.csv): complete runs only. RAMSES as
    released and with its forcing projection corrected share the code name; the run name tells them apart."""
    rows = [r for r in csv.DictReader(open(ROOT/"turb_results"/"summary.csv")) if r["status"] == "complete"]
    kind = lambda r: r["run"].split("-")[0] + "-" + r["method"]          # ramses-best, ramsesfix-best, gpu-hydro, ramses2-uct, ...
    def mean_of(k, col, mach, n):
        v = [float(r[col]) for r in rows if kind(r) == k and r["mach_target"] == str(mach) and r["N"] == str(n) and r[col] not in ("", "nan")]
        return statistics.mean(v) if v else None
    machs = sorted({int(r["mach_target"]) for r in rows})
    put("turbMachs", ", ".join(map(str, machs[:-1])) + f" and {machs[-1]}", "target Mach numbers")
    grow = [mean_of(k, "re_eff", m, 256)/mean_of(k, "re_eff", m, 128) for k in {kind(r) for r in rows} for m in machs
            if mean_of(k, "re_eff", m, 256) and mean_of(k, "re_eff", m, 128)]
    put("turbReGrowMin", g(min(grow), 1));put("turbReGrowMax", g(max(grow), 1), "Re_eff(256^3)/Re_eff(128^3), every code, Mach number")
    hllc = [mean_of("ramsesfix-best", "re_eff", m, n)/mean_of("ramsesfix-matched", "re_eff", m, n) for m in machs for n in (128, 256)
            if mean_of("ramsesfix-best", "re_eff", m, n) and mean_of("ramsesfix-matched", "re_eff", m, n)]
    put("turbHLLCgainMin", g(min(hllc)));put("turbHLLCgainMax", g(max(hllc)), "RAMSES (corrected forcing): Re_eff of HLLC/MonCen over HLL/minmod")
    hll = [mean_of("gpu-hydro", "re_eff", m, n)/mean_of("ramsesfix-matched", "re_eff", m, n) for m in machs for n in (128, 256)
           if mean_of("gpu-hydro", "re_eff", m, n) and mean_of("ramsesfix-matched", "re_eff", m, n)]
    put("turbHydroOverRamsesMin", g(min(hll)));put("turbHydroOverRamsesMax", g(max(hll)), "Abel et al.'s Euler kernel over RAMSES HLL (corrected), Re_eff")
    glm = [mean_of("gpu-glm", "re_eff", m, n)/mean_of("gpu-hydro", "re_eff", m, n) for m in machs for n in (128, 256)
           if mean_of("gpu-glm", "re_eff", m, n) and mean_of("gpu-hydro", "re_eff", m, n)]
    put("turbGLMlossMin", g(min(glm)));put("turbGLMlossMax", g(max(glm)), "Re_eff of Abel et al.'s MHD kernel (zero field) over their Euler kernel")
    proj = [mean_of("gpu-hydro_ramsesproj", "mach", m, 128)/mean_of("gpu-hydro", "mach", m, 128) for m in (3, 10) if mean_of("gpu-hydro_ramsesproj", "mach", m, 128)]
    put("turbProjMachMin", g(100*(1 - max(proj)), 0));put("turbProjMachMax", g(100*(1 - min(proj)), 0),
        "per cent lower Mach number with RAMSES's released projection in Abel et al.'s kernel, same a_rms, 128^3")
    fl = [float(r["floor_cells"])/int(r["N"])**3 for r in rows if int(r["mach_target"]) >= 30 and r["floor_cells"] not in ("", "nan")]
    put("turbFloorMaxPermille", g(1000*max(fl), 1), "largest share of cells at the density floor at Mach 30-50, per mille")
    put("turbRamsesTwoRuns", str(sum(r["run"].startswith("ramses2-") for r in rows)), "RAMSES II runs in the summary (0 until fetched)")
    out = subprocess.run([sys.executable, str(ROOT/"sherlock_turb"/"forcing_compressive_share.py")], capture_output=True, text=True).stdout
    share = float(re.search(r"comp_frac 0\.000: .* released RAMSES ([\d.]+)", out).group(1))
    put("turbProjCompressive", g(100*share, 0), "per cent of the released RAMSES forcing's power that is compressive at comp_frac = 0")


def nested():
    J = json.loads((sd.SITE/"media"/"nested"/"nested.json").read_text());C = J["capped"]["runs"];W = J["window"]
    put("nestSpeedLo", g(C["uni512"]["wall"]/C["nest128"]["wall"], 0), "uniform 512^3 wall over the 3 x 128^3 nest's, capped runs")
    put("nestSpeedHi", g(C["uni256"]["wall"]/C["nest64"]["wall"], 0), "uniform 256^3 wall over the 3 x 64^3 nest's")
    put("nestUpdatesLo", g(C["uni512"]["cell_updates"]/C["nest128"]["cell_updates"], 0));put("nestUpdatesHi", g(C["uni256"]["cell_updates"]/C["nest64"]["cell_updates"], 0))
    for pair, nm in (("nest64_long/uni256_long", "Low"), ("nest128_long/uni512_long", "High")):
        w = W[pair];put(f"nestSnaps{nm}", str(w["snapshots"]), f"{pair}: snapshots in the window t >= 0.3")
        for q, qn in (("v", "V"), ("B", "B"), ("rho", "Rho")):
            s = w[q]["shape"];put(f"nest{qn}{nm}", g(s["ratio"]));put(f"nest{qn}{nm}Lo", g(s["ci95"][0]));put(f"nest{qn}{nm}Hi", g(s["ci95"][1]), f"{pair} {q}: windowed shape ratio k = 8-96, 95 % bootstrap")
    put("nestSingleMin", g(min(W[p]["v"]["shape"]["single_min"] for p in W)));put("nestSingleMax", g(max(W[p]["v"]["shape"]["single_max"] for p in W), 1),
                                                                                   "velocity shape ratio from one pair of snapshots at one time: range")
    for pair, nm in (("nest64_long/uni256_long", "Low"), ("nest128_long/uni512_long", "High")):
        put(f"nestEnd{nm}", g(W[pair]["times"][-1], 1), f"{pair}: last snapshot of the window")
    G = J["ergodic"];put("nestErgSeeds", str(len(G["seeds"])));put("nestErgTime", g(G["ensemble_time_mean"]));put("nestErgVolume", g(G["ensemble_volume_mean"]))
    put("nestErgMass", f"{G['ensemble_mass_mean']:+.2f}");put("nestErgZ", g(abs(G["z_ensemble"]), 1))


def suite():
    """Robustness over the whole suite (finished of planned, every test and grid) and speed at full occupancy."""
    import work_precision as wp
    sw = sd.Sweep();count = {}
    # sw.rows already holds the new codes', RAMSES II's and the fixed kernels' rows; the second referee round adds the fp32
    # runs done again (they replace November's rows, which had no record) and AthenaPK PPM with flux correction
    rows_all = dict(sw.rows);rows_all.update({k: v for k, v in sw.referee2.items() if k[1] in sd.GPU_F32 or k[1] in sd.RANKED_EXTRA})
    for table in (rows_all,):
        for (test, label, n, seed), row in table.items():
            ok = row.get("state") == "done" and sw.went_bad(test, label, n, seed) is None     # reached the end with a finite state
            d, t = count.get(label, (0, 0));count[label] = (d + ok, t + 1)
    names = dict(glm="GlmLLF", glm_hll16="GlmFSixteen", glm_fix_hll16="GlmFSixteenFixed", glm_hlld="GlmHLLD", ct="CTproto", ct_fix="CTprotoFixed",
                 athenak_matched="AthenaK", athenak_best="AthenaKBest", ramses_best="Ramses", athenapp_best="AthenappBest", ramses2_uct="RamsesTwoUCT",
                 ramses2_best="RamsesTwo", ramses2_matched="RamsesTwoHLL", ramses2f32_uct="RamsesTwoFpUCT", enzo_ct="EnzoCT", enzo_dedner="EnzoDedner", cholla_plmc="Cholla", cholla_ppmc="CholloPPMC",
                 pluto_ct_best="PlutoCTBest", pluto_ct_matched="PlutoCT", athenapk_best="AthenaPKBest", athenapk_matched="AthenaPK", phantom_sph="Phantom",
                 castro_plm="CastroPLM", castro_ppm="CastroPPM", nyx_plm="NyxPLM", nyx_ppm="NyxPPM")
    for m, nm in names.items():
        if m in count:
            d, t = count[m];put(f"rob{nm}", f"{d} of {t}", f"{m}: runs that reached the end, of those planned")
    for m, nm in names.items():
        r = wp.full_rate(sw, m)
        if r:
            cpu = any("CPU" in (x.get("resource") or "") for x in wp.runs_of(r[1].split()[0]).values() if x["method"] == m)
            put(f"speed{nm}", g(r[0]/1e9, 2) if not cpu else g(r[0]/1e6, 2), f"{m}: {'G' if not cpu else 'M'} cell updates per second per {'H100' if not cpu else 'core'} ({r[1]})")


def nodes_per_gpu():
    """How many 128-core nodes one H100 replaces for the same scheme: AthenaK (GPU) against Athena++ (CPU), PLM/HLLE; RAMSES II
    against RAMSES, MUSCL-Hancock/HLLD with CT (work_precision.full_rate: per H100, and per core on CPUs)."""
    import work_precision as wp
    sw = sd.Sweep();r = lambda m: wp.full_rate(sw, m)[0]
    put("nodesAthena", g(r("athenak_matched")/(128*r("athenapp_matched")), 1), "AthenaK PLM/HLLE per H100 over Athena++ PLM/HLLE per 128 cores")
    put("nodesRamses", g(r("ramses2_best")/(128*r("ramses_best")), 0), "RAMSES II HLLD per H100 over RAMSES HLLD per 128 cores")


def accuracy():
    """End-time error over the median of the same-order CT codes (manuscript_figures.accuracy, Our figures' claims), at 512^2."""
    import manuscript_figures as mf
    smooth = ("entropy", "alfven", "alfven_oblique", "field_loop_novz")
    def ratios(method, n=512, tests=None):
        out = []
        for test, _, kind in mf.ACCURACY:
            if tests is not None and test not in tests:continue
            err = mf.endpoint_errors(test, n, kind);base = [err[m] for m in mf.MATCHED if m in err]
            if len(base) >= 2 and method in err:out.append(err[method]/statistics.median(base))
        return out
    nonlinear = [t for t, _, _ in mf.ACCURACY if t not in smooth]
    for m, nm in (("glm", "GlmLLF"), ("glm_hlld", "GlmHLLD"), ("glm_fix_hll16", "GlmFSixteenFixed"), ("ct_fix", "CTprotoFixed"), ("glm_hll16", "GlmFSixteen")):
        for tests, tn in ((nonlinear, "Nonlin"), (smooth, "Smooth")):
            r = ratios(m, 512, tests)
            if r:
                f = lambda x: f"{x:.2g}" if x < 10 else f"{x:.0f}"
                put(f"acc{nm}{tn}Min", f(min(r)));put(f"acc{nm}{tn}Max", f(max(r)), f"{m}: end error over the same-order CT codes' median, 512^2, {tn.lower()} tests")
    put("accNonlinTests", str(len(nonlinear)), "nonlinear planar tests of the accuracy figure")
    # Near discontinuities (shock tubes, Orszag-Tang, rotor): each setup's median ratio over those four tests, by scheme
    shocks = ("brio_wu", "brio_wu_rotated", "orszag_tang", "rotor")
    for ms, nm in ((("athenak_best", "athenapp_best", "athenapk_best", "cholla_ppmc", "pluto_ct_best", "pluto_glm_best"), "PPM"),
                   (("ramses_best", "ramses2_best", "ramses2_uct"), "PLM")):
        v = [statistics.median(r) for m in ms if (r := ratios(m, 512, shocks))]
        put(f"accShock{nm}Min", g(min(v)));put(f"accShock{nm}Max", g(max(v)), f"{nm}-HLLD setups {ms}: median over {shocks} of the end error over the CT codes' median, 512^2; range over setups")


def gem_precision():
    """RAMSES II UCT-HLLD on GEM in fp32 against fp64: the relative difference of the reconnected flux over time."""
    sw = sd.Sweep();out = {}
    for n in (256, 512):
        a, b = sw.diag("gem", "ramses2_uct", n), sw.diag("gem", "ramses2f32_uct", n)
        rel = np.abs(b["recon_flux_lower"] - a["recon_flux_lower"])/np.maximum(np.abs(a["recon_flux_lower"]), 1e-12);out[n] = (a["time"], rel)
    t, r = out[512];first = t[np.argmax(r > 1e-5)]
    put("gemFpSplitT", g(float(first), 1), "GEM 512^2: time at which fp32 and fp64 reconnected flux first differ by 1e-5")
    put("gemFpEndFiveTwelve", g(100*float(r[-1]), 0), "their difference at the end, per cent")
    put("gemFpMaxTwoFiftySix", g(100*float(out[256][1].max()), 1), "the largest difference at 256^2, per cent")


def gem_flux_factorial():
    """GEM without pointwise errors: the reconnected flux (recon_flux_lower) against time up to t = 0.7, before plasmoids,
    as the mean |phi - phi_ref| over the reference's initial flux, AthenaK at 4096^2 the reference. The two references
    agree there; the factorial's two-wave -> HLLD swap at PLM in each of the three codes, at 256^2 and 512^2."""
    sw = sd.Sweep()
    ref = sw.diag("gem", "athenak_reference", 4096);tr = np.asarray(ref["time"]);fr = np.asarray(ref["recon_flux_lower"])
    w = tr <= 0.7
    def err(m, n, data=None):
        d = data or sw.diag("gem", m, n);f = np.interp(tr, np.asarray(d["time"]), np.asarray(d["recon_flux_lower"]))
        return float(np.mean(np.abs(f[w] - fr[w]))/fr[0])
    put("gemFluxRefDiff", g(100*err(None, None, sw.diag("gem", "athenapp_reference", 2048)), 2), "the two references, per cent of the initial flux, t <= 0.7")
    gains = [err(a, n)/err(b, n) for a, b in (("glm_fix_hll32", "glm_fix_hlld"), ("athenak_plm_hlle_rk3", "athenak_plm_hlld"),
                                              ("athenapp_plm_hlle_rk3", "athenapp_plm_hlld")) for n in (256, 512)]
    put("gemFluxGainMin", g(min(gains), 1));put("gemFluxGainMax", g(max(gains), 1), "two-wave over HLLD reconnected-flux error, t <= 0.7, three codes, 256-512")


def turbulence_ramses2():
    """RAMSES II (UCT-HLLD, zero field, corrected projection) in the driven-turbulence set-up, against RAMSES's hydro
    solvers (corrected forcing) and Abel et al.'s kernels at the same Mach number and grid (summary.csv, seed means)."""
    rows = [r for r in csv.DictReader(open(ROOT/"turb_results"/"summary.csv")) if r["status"] == "complete"]
    kind = lambda r: r["run"].split("-")[0] + "-" + r["method"]
    def mean_of(k, col, mach, n):
        v = [float(r[col]) for r in rows if kind(r) == k and r["mach_target"] == str(mach) and r["N"] == str(n) and r[col] not in ("", "nan")]
        return statistics.mean(v) if v else None
    machs = sorted({int(r["mach_target"]) for r in rows if kind(r) == "ramses2-uct"})
    pairs = [(m, n) for m in machs for n in (128, 256)]
    best = [mean_of("ramses2-uct", "re_eff", m, n)/mean_of("ramsesfix-best", "re_eff", m, n) for m, n in pairs if mean_of("ramsesfix-best", "re_eff", m, n)]
    put("turbTwoOverBestMin", g(min(best)));put("turbTwoOverBestMax", g(max(best)), "Re_eff RAMSES II UCT-HLLD (MHD, B = 0) over RAMSES HLLC/MonCen (hydro), corrected forcing")
    glm = [mean_of("ramses2-uct", "re_eff", m, n)/mean_of("gpu-glm", "re_eff", m, n) for m, n in pairs if mean_of("gpu-glm", "re_eff", m, n)]
    put("turbTwoOverGLMMin", g(min(glm), 1));put("turbTwoOverGLMMax", g(max(glm), 1), "Re_eff RAMSES II UCT-HLLD over Abel et al.'s MHD kernel (both MHD, B = 0)")
    hyd = [mean_of("ramses2-uct", "re_eff", m, n)/mean_of("gpu-hydro", "re_eff", m, n) for m, n in pairs if mean_of("gpu-hydro", "re_eff", m, n)]
    put("turbTwoOverHydroMin", g(min(hyd), 1));put("turbTwoOverHydroMax", g(max(hyd), 1), "Re_eff RAMSES II UCT-HLLD over Abel et al.'s Euler kernel")
    mach = [abs(mean_of("ramses2-uct", "mach", m, n)/m - 1) for m, n in pairs]
    put("turbTwoMachDev", g(100*max(mach), 0), "largest |Mach/target - 1| of RAMSES II, per cent (seed means)")
    neg = [float(r["floor_cells"])/int(r["N"])**3 for r in rows if kind(r) == "ramses2-uct" and int(r["mach_target"]) >= 30 and r["floor_cells"] not in ("", "nan")]
    put("turbTwoFloorPermille", g(1000*max(neg), 1), "RAMSES II: largest share of cells at or below the density floor at Mach 30-50, per mille")
    put("turbTwoRe", f"{mean_of('ramses2-uct', 're_eff', 50, 256):,.0f}".replace(",", "{,}"), "RAMSES II Re_eff at Mach 50, 256^3")


def precision():
    """AthenaK and AthenaPK in single precision (2026-11-12 campaign) against the same set-ups in double precision: the
    end-time error on the tests with an exact reference (recorded in run.toml), the speed of the 3D runs, and how many
    runs finish. sweep_data.Sweep resolves both the sweep's and the new codes' records."""
    import tomllib
    sw = sd.Sweep()
    def rec(t, m, n, seed=42):
        p = sw.path(t, m, n, "run.toml", seed)
        return tomllib.loads(p.read_text()) if p and p.is_file() else None
    def end_err(r, field):
        if not r or r.get("status") != "complete":return None
        fr = [f for f in r.get("frames", []) if f.get("errors") and abs(f["time"] - r["t_end_requested"]) <= 1e-6*max(1, r["t_end_requested"])]
        v = fr[-1]["errors"].get(field + "_relative_L1") if fr else None
        return v if v and v > 0 else None
    smooth = ("entropy", "alfven", "alfven_oblique")
    ratios, speed, done = {}, {}, {}
    for code in ("athenak", "athenapk"):
        for v in ("matched", "best"):
            a, b = f"{code}_{v}", f"{code}f32_{v}";rs, sp, nd = [], [], [0, 0]
            for (t, m, n, seed) in sw.by:
                if m != b:continue
                rb = rec(t, b, n, seed);ra = rec(t, a, n, seed)
                if rb is not None:nd[1] += 1;nd[0] += rb.get("status") == "complete"
                if t in smooth and n >= 64 and seed == 42:
                    field = "density" if t == "entropy" else "magnetic"        # the field the wave carries
                    ea, eb = end_err(ra, field), end_err(rb, field)
                    if ea and eb:rs.append((eb/ea, t, n, field, ea, eb))
                if ra and rb and ra.get("status") == rb.get("status") == "complete" and not rb.get("planar") and n >= 256 \
                        and ra.get("zone_cycles_per_second") and rb.get("zone_cycles_per_second"):
                    sp.append(rb["zone_cycles_per_second"]/ra["zone_cycles_per_second"])
                elif ra and rb and ra.get("status") == rb.get("status") == "complete" and n >= 256 and rb.get("geometry") == "cube" \
                        and ra.get("zone_cycles_per_second") and rb.get("zone_cycles_per_second") and code == "athenak":
                    sp.append(rb["zone_cycles_per_second"]/ra["zone_cycles_per_second"])
            ratios[b], speed[b], done[b] = rs, sp, nd
    name = {"athenakf32_matched": "AthenaKMatched", "athenakf32_best": "AthenaKBest", "athenapkf32_matched": "AthenaPKMatched", "athenapkf32_best": "AthenaPKBest"}
    for b, key in name.items():
        rs = ratios[b]
        if rs:
            put(f"fpErrMax{key}", g(max(r[0] for r in rs)), f"{b}: largest fp32/fp64 end-time L1 error on the smooth waves, N >= 64")
            put(f"fpErrMed{key}", g(statistics.median(r[0] for r in rs)), f"{b}: median of that ratio")
        if speed[b]:put(f"fpSpeed{key}", g(statistics.median(speed[b])), f"{b}: median fp32/fp64 cell-update rate, 3D runs at N >= 256 ({len(speed[b])})")
        if speed[b]:FP_SPEED[b] = statistics.median(speed[b])
        put(f"fpDone{key}", f"{done[b][0]} of {done[b][1]}", f"{b}: runs complete of those recorded")
    # RAMSES II, single against double precision, every planar test and grid of the accuracy figure (data.json errors)
    import manuscript_figures as mf
    r2 = []
    for test, _, kind in mf.ACCURACY:
        for n in (64, 128, 256, 512):
            e = mf.endpoint_errors(test, n, kind)
            for a in ("ramses2_uct", "ramses2_best", "ramses2_matched"):
                b = a.replace("ramses2", "ramses2f32")
                if a in e and b in e:r2.append((e[b]/e[a], test, n))
    put("fpTwoRuns", str(len(r2)), "RAMSES II runs compared in both precisions");put("fpTwoWithin", str(sum(abs(x[0] - 1) <= .1 for x in r2)), "of them within 10 %")
    put("fpTwoEntropy", g(max(x[0] for x in r2 if x[1] == "entropy" and x[2] == 512), 1), "largest fp32/fp64 on the entropy wave at 512^2")
    # The round-off floor of the high-order set-up: AthenaPK PPM/HLLD/RK3 on the entropy wave, fp32 against fp64, by grid
    pk = {r[2]: r for r in ratios["athenapkf32_best"] if r[1] == "entropy"}
    tex = lambda x, d: (lambda m, e: f"{m}\\times10^{{{int(e)}}}")(*f"{x:.{d}e}".split("e"))
    put("fpFloorLo", tex(pk[64][5], 1), "AthenaPK best fp32 entropy error at 64^2");put("fpFloorHi", tex(pk[512][5], 1), "at 512^2")
    put("fpDoubleHi", tex(pk[512][4], 0), "the same set-up in fp64 at 512^2")
    put("fpFloorGrow", g(pk[512][5]/pk[64][5], 1), "growth of the fp32 error from 64^2 to 512^2 (round-off accumulates over the steps)")
    st512 = rec("entropy", "athenapkf32_best", 512)["steps"]
    put("fpStepsHi", thousands(st512), "steps of that run at 512^2");put("fpUlpSteps", f"{st512*2.0**-24:.1e}".replace("e-0", "\\times10^{-") + "}", "2^-24 x steps")
    put("fpUlpFrac", g(pk[512][5]/(st512*2.0**-24), 2), "measured floor over 2^-24 x steps")
    m2 = [r[0] for b in ("athenakf32_matched", "athenapkf32_matched") for r in ratios[b]]
    put("fpMatchedMin", g(min(m2)));put("fpMatchedMax", g(max(m2)), "second-order (matched) set-ups: fp32/fp64 error range on the smooth waves, 64-512")


def half_precision():
    """The GLM kernel's PLM/HLL scheme with three storages of its shared-memory tiles; arithmetic and the global state are
    Float32 in all three: plain Float16 (the production kernel, sweep), anchored Float16 (sweep-fixes rerun) and Float32
    (order study). End-time errors on the smooth waves, and the cell-update rates of the three in one job on one H100
    (fix_results/mhd-results-fixes/throughput_f32, 3D Orszag-Tang; N = 384 is the only grid with the 6-cell tile)."""
    import tomllib
    sw = sd.Sweep()
    def rec(t, m, n, seed=42):
        p = sw.path(t, m, n, "run.toml", seed)
        return tomllib.loads(p.read_text()) if p and p.is_file() else None
    def end_err(t, m, n):
        r = rec(t, m, n)
        if not r or r.get("status") != "complete":return None
        field = "density" if t == "entropy" else "magnetic"        # the field the wave carries
        fr = [f for f in r.get("frames", []) if f.get("errors") and abs(f["time"] - r["t_end_requested"]) <= 1e-6*max(1, r["t_end_requested"])]
        v = fr[-1]["errors"].get(field + "_relative_L1") if fr else None
        return v if v and v > 0 else None
    plain, anch, f32 = "glm_hll16", "glm_fix_hll16", "glm_fix_hll32"
    smooth = ("entropy", "alfven", "alfven_oblique")
    sci = lambda x: (lambda m, e: f"{m}\\times10^{{{int(e)}}}")(*f"{x:.1e}".split("e"))
    ra = [end_err(t, anch, n)/end_err(t, f32, n) for t in smooth for n in (64, 128, 256, 512)]
    rp = [end_err(t, plain, 512)/end_err(t, f32, 512) for t in smooth]
    put("halfAnchMin", g(min(ra)));put("halfAnchMax", g(max(ra)), "anchored Float16 over Float32 tile storage: end-time error, smooth waves, 64-512 (12)")
    put("halfPlainMin", g(min(rp), 0));put("halfPlainMax", g(max(rp), 0), "plain Float16 over Float32 tile storage at 512^2, smooth waves")
    put("halfPlainMid", sci(end_err("entropy", plain, 128)), "plain Float16, entropy wave at 128^2");put("halfPlainHi", sci(end_err("entropy", plain, 512)), "at 512^2")
    put("halfAnchEntropyHi", sci(end_err("entropy", anch, 512)), "anchored Float16, entropy wave at 512^2")
    put("halfFtwoEntropyHi", sci(end_err("entropy", f32, 512)), "Float32 tiles, entropy wave at 512^2")
    rate = {}
    for p in sorted((ROOT/"fix_results"/"mhd-results-fixes").glob("throughput_f32-N*-s42/data/*_r1/run.toml")):
        r = tomllib.loads(p.read_text())
        if r.get("status") == "complete":rate.setdefault(r["method"], {})[int(r["N"])] = r["million_cell_steps_per_second"]/1e3
    four = lambda m: statistics.median(v for n, v in rate[m].items() if n % 6)
    put("halfRateFtwo", g(four("glm_hll32")), "Float32 4-cell tile, 10^9 cell updates/s, median of N = 128, 256, 512 (one job)")
    put("halfRatePlainSix", g(rate[plain][384]), "plain Float16, 6-cell tile (N = 384)");put("halfRateAnchSix", g(rate[anch][384]), "anchored Float16, 6-cell tile")
    put("halfRateAnchFour", g(four(anch)), "anchored Float16, 4-cell tile, median of N = 128, 256, 512")
    put("halfGainPlainSix", g(rate[plain][384]/four("glm_hll32"), 1), "plain Float16 6-cell over Float32 4-cell")
    put("halfGainAnchSix", g(rate[anch][384]/four("glm_hll32"), 1), "anchored Float16 6-cell over Float32 4-cell")
    put("halfGainAnchFour", g(four(anch)/four("glm_hll32"), 1), "anchored Float16 4-cell over Float32 4-cell")
    dn = [rec("decay_supersonic", anch, n, s) for n in (64, 128, 256, 512) for s in (42, 43)]
    dn = [r for r in dn if r]
    put("halfAnchMachNine", f"{sum(r.get('status') == 'complete' for r in dn)} of {len(dn)}", "anchored Float16: Mach 9 decay runs complete")


def mhdale():
    """MHD-ALE: the published runs (cell values as initial state) against the projected initial state (ABEL_IC=l2) and
    the same with degree-4/3 elements four cells wide (pilot 2026-11-17, mhdale_l2_results/): the end-time error
    (test_diagnostics: recorded where exact, else against AthenaK restricted) and its rank among every set-up at that grid."""
    import tomllib
    import test_diagnostics as td
    D = td.Data()
    def endpoint(test, n, v):
        from ale_paper_audit import eligible
        if not eligible("baseline" if v=="ale" else "projection",test,n,v):return None
        base = D.sw.results if v == "ale" else ROOT/"mhdale_l2_results"
        p = base/f"{test}-mhdale-{v}-run-N{n}-s42/data/mhdale_{v}_r1"
        if not (p/"run.toml").is_file():return None
        m = tomllib.loads((p/"run.toml").read_text());field = "magnetic" if test == "field_loop_novz" else "density"
        end = float(D.sw.configs[test]["t_end"]);mode, _, _ = td.metric(test, field)
        fr = [f for f in m.get("frames", []) if abs(f["time"] - end) <= 1e-6*max(1, end)]
        if not fr:return None
        f = fr[-1]
        if f.get("errors") and f["errors"].get(f"{field}_{mode}_L1") is not None:return f["errors"][f"{field}_{mode}_L1"]
        ref, _ = D.reference(test, n, 42, f["time"]);q = p/f["file"]
        if ref is None or not q.is_file():return None
        a = np.fromfile(q, dtype="<f4").reshape(ref.shape, order="F")
        return td.compute_errors(a, ref)[f"{field}_{mode}_L1"] if np.isfinite(a).all() else None
    def rank(test, n, e):
        field = "magnetic" if test == "field_loop_novz" else "density"
        others = [x for r in D.select(test, n) if r.method != "mhdale_ale" and (x := D.endpoint(r, field)) is not None]
        return sum(o < e for o in others) + 1, len(others) + 1
    tests = {"entropy": "Entropy", "blast_2d_b50": "Blast", "rotor": "Rotor", "orszag_tang": "OT", "brio_wu": "BrioWu", "gem": "Gem",
             "field_loop_novz": "Loop", "kh_uniform": "KH"}
    for t, key in tests.items():
        for v, vk in (("ale", "Pub"), ("ale_l2", "Ltwo"), ("ale_l2_q4", "Qfour")):
            for n in (128, 256):
                e = endpoint(t, n, v)
                if e is None:continue
                r, of = rank(t, n, e)
                put(f"ale{key}{vk}{'Lo' if n == 128 else 'Hi'}", str(r), f"MHD-ALE {v}: rank of the end-time error on {t} at {n}^2 (of {of})")
                put(f"ale{key}{vk}{'Lo' if n == 128 else 'Hi'}Of", str(of))
    gain = [endpoint("entropy", n, "ale")/endpoint("entropy", n, "ale_l2") for n in (64, 128, 256)]
    put("aleEntropyGainMin", g(min(gain), 0));put("aleEntropyGainMax", g(max(gain), 0), "entropy wave: published error over the projected initial state's, 64-256^2")
    put("aleEntropyPub", f"{100*endpoint('entropy', 128, 'ale'):.3f}", "published MHD-ALE entropy error at 128^2, per cent")
    put("aleEntropyLtwo", f"{100*endpoint('entropy', 128, 'ale_l2'):.4f}", "projected initial state, 128^2, per cent")


BENCH_KEYS = {"glm": "GlmLLF", "glm_hll16": "GlmFSixteen", "glm_hlld": "GlmHLLD", "glm_fix_hll16": "GlmFSixteenFixed", "glm_fix_hlld": "GlmHLLDFixed",
              "glm_fix_hll32": "GlmFThirtyTwoFixed", "ct": "CTproto", "ct_fix": "CTprotoFixed", "athenak_matched": "AthenaKMatched",
              "athenak_best": "AthenaKBest", "athenapk_matched": "AthenaPKMatched", "athenapk_best": "AthenaPKBest", "cholla_plmc": "ChollaPLMC",
              "cholla_ppmc": "ChollaPPMC", "pluto_ct_matched": "PlutoCTMatched", "pluto_ct_best": "PlutoCTBest", "pluto_glm_best": "PlutoGLMBest",
              "ramses2_uct": "RamsesTwoUct", "ramses2_best": "RamsesTwoCT", "ramses2_matched": "RamsesTwoHLL", "ramses2f32_uct": "RamsesTwoFpUct",
              "ramses2f32_best": "RamsesTwoFpCT", "athenapp_matched": "AthenappMatched", "athenapp_best": "AthenappBest", "ramses_matched": "RamsesHLL",
              "ramses_best": "RamsesHLLD", "enzo_dedner": "EnzoDedner", "enzo_ct": "EnzoCT", "arepo_moving": "ArepoMoving", "arepo_static": "ArepoStatic",
              "gizmo_mfm": "Gizmo", "mhdale_ale": "Mhdale", "phantom_sph": "Phantom", "castro_plm": "CastroPLM", "castro_ppm": "CastroPPM",
              "nyx_plm": "NyxPLM", "nyx_ppm": "NyxPPM", "athenakf32_matched": "AthenaKFpMatched", "athenakf32_best": "AthenaKFpBest",
              "athenapkf32_matched": "AthenaPKFpMatched", "athenapkf32_best": "AthenaPKFpBest", "athenapk_best_fofc": "AthenaPKBestFofc",
              "ramses2f32_matched": "RamsesTwoFpHLL"}


def benchmark():
    """Time to a given accuracy (progress/media/analysis/work_precision.json, as the Benchmark page): for each set-up the
    median, over the tests on which it reached the error of AthenaK PLM/HLLE/RK2 at 256^2, of its time over the fastest
    set-up's on that test; the tests reached and finished; and its measured order on the smooth waves (slope between its
    two finest grids). One H100 against 128 CPU cores."""
    import build_benchmark as bb
    rows = json.loads(bb.DATA.read_text());tests, methods, fastest = bb.setups(rows, pc.PAPER_SETUPS)
    put("benchTests", str(len(tests)), "tests of the time-to-accuracy comparison")
    for m, key in BENCH_KEYS.items():
        if m not in methods:continue
        med, n, ran = bb.time_ratio(rows, tests, fastest, m)
        if med is not None:
            put(f"bench{key}", f"{med:.1f}" if med < 10 else f"{med:.0f}" if med < 1e3 else f"{med:,.0f}".replace(",", "{,}"), f"{m}: median time to the accuracy over the fastest's")
        put(f"bench{key}Reached", f"{n} of {ran}", f"{m}: tests on which it reached the accuracy, of those it finished")
        o = [rows[t]["methods"][m]["order"] for t in ("entropy", "alfven", "alfven_oblique") if t in rows and (rows[t]["methods"].get(m) or {}).get("order") is not None]
        if o:put(f"order{key}", g(statistics.median(o), 1), f"{m}: median measured order on the smooth waves ({len(o)} tests)")
    second = ("athenak_matched", "athenapp_matched", "athenapk_matched", "cholla_plmc", "pluto_ct_matched", "ramses_matched", "ramses_best",
              "ramses2_matched", "ramses2_best", "ramses2_uct", "enzo_dedner", "glm", "glm_fix_hll16", "ct_fix")
    os_ = [statistics.median(o) for m in second if m in methods and (o := [rows[t]["methods"][m]["order"] for t in ("entropy", "alfven", "alfven_oblique")
                                                                          if t in rows and (rows[t]["methods"].get(m) or {}).get("order") is not None])]
    put("orderSecondMin", g(min(os_), 1));put("orderSecondMax", g(max(os_), 1), "median smooth-wave order over the second-order grid set-ups")
    for m, key in (("ramses2f32_uct", "RamsesTwoFpUct"), ("ramses2_uct", "RamsesTwoUct"), ("cholla_ppmc", "ChollaPPMC"), ("athenak_best", "AthenaKBest")):
        rs = [rows[t]["methods"][m]["cost"]/fastest[t] for t in tests if (rows[t]["methods"].get(m) or {}).get("cost")]
        put(f"bench{key}Lo", g(np.percentile(rs, 25), 1));put(f"bench{key}Hi", g(np.percentile(rs, 75), 1), f"{m}: interquartile range of the per-test time ratio")
    best = sorted(((bb.time_ratio(rows, tests, fastest, m)[0], m) for m in methods if bb.time_ratio(rows, tests, fastest, m)[0]), key=lambda x: x[0])
    put("benchFastestName", pc_label(best[0][1]), "the set-up with the least median time to the accuracy")


def ranking_robustness():
    """How firm the time-to-accuracy ranking is: (1) a bootstrap over the tests (the median of each set-up recomputed on
    2,000 resamples of the tests, the fastest per test fixed); (2) the ranking with RAMSES II's UCT-HLLD set-ups left
    out, the fastest per test recomputed; (3) the interpolation from the previous grid instead of from the best of the
    coarser grids (work_precision.at_error)."""
    import build_benchmark as bb
    rows = json.loads(bb.DATA.read_text());tests, methods, fastest = bb.setups(rows, pc.PAPER_SETUPS)
    def ranking(cost, ms):
        fast = {t: min((cost[t][m] for m in ms if cost[t].get(m)), default=None) for t in tests}
        out = {}
        for m in ms:
            rs = [cost[t][m]/fast[t] for t in tests if cost[t].get(m)];ran = sum(m in rows[t]["methods"] for t in tests)
            if rs and ranked_ok(len(rs), ran):out[m] = statistics.median(rs)
        return sorted(out, key=out.get), out
    cost = {t: {m: x["cost"] for m, x in rows[t]["methods"].items() if x.get("cost")} for t in tests}
    order, med = ranking(cost, methods)
    put("rankLeader", pc_label(order[0]), "least median time to accuracy (reached >= 3/4 of the tests it finished)")
    put("rankSecond", pc_label(order[1]));put("rankThird", pc_label(order[2]))
    rng = np.random.default_rng(1);wins = ties = 0;meds = {m: [] for m in order[:6]}
    for _ in range(2000):
        ts = list(rng.choice(tests, len(tests)))
        md = {m: statistics.median(r) for m in order if (r := [cost[t][m]/fastest[t] for t in ts if cost[t].get(m)])}
        # Hold eligibility fixed. Treat exact ties independently of input order.
        low = min(md.values())
        if md.get(order[0]) == low:
            if list(md.values()).count(low) == 1:
                wins += 1
            else:
                ties += 1
        for m in meds:
            if m in md:meds[m].append(md[m])
    put("rankBootFirst", g(100*wins/2000, 1), "per cent of test resamples with the original leader alone in first place")
    put("rankBootTie", g(100*ties/2000, 1), "per cent with the original leader tied for first")
    put("rankBootLeaderLo", g(np.percentile(meds[order[0]], 16), 1));put("rankBootLeaderHi", g(np.percentile(meds[order[0]], 84), 1), "16-84 % range of the leader's median")
    put("rankBootThirdLo", g(np.percentile(meds[order[2]], 16), 1));put("rankBootThirdHi", g(np.percentile(meds[order[2]], 84), 1), "the same for the third")
    o2, m2 = ranking(cost, [m for m in methods if not m.startswith(("ramses2_uct", "ramses2f32_uct"))])
    put("rankNoUctLeader", pc_label(o2[0]));put("rankNoUctLeaderMed", g(m2[o2[0]], 1), "without UCT-HLLD: the leader and its median")
    put("rankNoUctSecond", pc_label(o2[1]));put("rankNoUctSecondMed", g(m2[o2[1]], 1))
    def prev_grid(pts, eps):
        if pts[0][1] <= eps:return pts[0][2]
        for a, b in zip(pts, pts[1:]):
            if b[1] <= eps and a[1] > eps:
                f = np.log(a[1]/eps)/np.log(a[1]/b[1]);return float(np.exp(np.log(a[2]) + f*np.log(b[2]/a[2])))
        return None
    cost3 = {t: {m: c for m, x in rows[t]["methods"].items() if (c := prev_grid(x["points"], rows[t]["eps"]))} for t in tests}
    o3, _ = ranking(cost3, methods)
    same = next((k for k in range(min(len(order), len(o3))) if o3[k] != order[k]), min(len(order), len(o3)))
    put("rankRanked", str(len(order)), "set-ups ranked (reached at least three quarters of the tests they finished)")
    put("rankNoEnvelopeSame", "all" if same == len(order) == len(o3) else str(same), "leading positions unchanged when interpolating from the previous grid")
    # Censored statistic: a test the set-up did not reach (or did not finish) counts as infinite cost; median over all tests
    def censored(m):
        rs = sorted((cost[t][m]/fastest[t]) if cost[t].get(m) else float("inf") for t in tests)
        return rs[len(rs)//2] if len(rs) % 2 else (rs[len(rs)//2 - 1] + rs[len(rs)//2])/2
    cens = {m: censored(m) for m in methods}
    oc = sorted((m for m in cens if cens[m] < float("inf")), key=cens.get)
    put("censFirst", pc_label(oc[0]));put("censFirstMed", g(cens[oc[0]], 1))
    put("censSecond", pc_label(oc[1]));put("censSecondMed", g(cens[oc[1]], 1));put("censThird", pc_label(oc[2]));put("censThirdMed", g(cens[oc[2]], 1))
    put("censTopSame", "yes" if oc[:3] == order[:3] else "no", "same first three as the uncensored ranking")
    put("censFinite", str(len(oc)), "set-ups with a finite censored median (reached at least half of all tests)")
    put("normUpper", str(sum(1 for t in tests if any(x.get("at_most") and x.get("cost") == fastest[t] for x in rows[t]["methods"].values()))),
        "tests whose least cost is itself an upper bound (target met on the coarsest grid)")
    # Courant numbers of each code's own MHD inputs (median; external/*/inputs, 2026-12-06): costs scaled by ours/theirs
    # where theirs is larger, as if stable there with unchanged error (best case for those codes)
    ship = {"athenak": .4, "athenapp": .4, "pluto": .4, "enzo": .4, "castro": .9, "nyx": .5}
    def code(m):return pc.STYLE[m][0] if m in pc.STYLE else m.split("_")[0]
    cost4 = {t: {m: c*min(1.0, .3/ship.get(code(m), .3)) for m, c in cost[t].items()} for t in tests}
    o4, m4 = ranking(cost4, methods)
    put("courantFirst", pc_label(o4[0]));put("courantSecond", pc_label(o4[1]));put("courantThird", pc_label(o4[2]))
    put("courantTopSame", "yes" if o4[:3] == order[:3] else "no", "same first three when every code runs at its own Courant number")
    put("courantBestNonRamsesTwo", pc_label(next(m for m in o4 if not m.startswith(("ramses2", "ramses2f32")))))
    put("courantBestNonRamsesTwoMed", g(m4[next(m for m in o4 if not m.startswith(("ramses2", "ramses2f32")))], 1))
    rate = {m: x["rate"]*(128 if x["cpu"] else 1) for t in tests for m, x in rows[t]["methods"].items()}
    put("nodesAthenaBest", g(rate["athenak_best"]/rate["athenapp_best"], 0), "AthenaK PPM4/HLLD per H100 over Athena++ PPM/HLLD per 128 cores")
    put("rateUctOverCT", g(rate["ramses2_uct"]/rate["ramses2_best"], 1), "RAMSES II fp64: UCT-HLLD rate over CT-HLLD rate, same problem")
    # AthenaK's and AthenaPK's fp32 runs are not in the time-to-accuracy data: their fp64 time over their fp32 speed-up is the
    # most they could gain (exact if their errors do not change in fp32; the high-order ones meet a floor, so less)
    for m, key in (("athenak_best", "AthenaKBest"), ("athenapk_best", "AthenaPKBest"), ("athenak_matched", "AthenaKMatched"), ("athenapk_matched", "AthenaPKMatched")):
        f = m.replace("_", "f32_")
        if f in FP_SPEED and m in med:put(f"fpBound{key}", g(med[m]/FP_SPEED[f], 1), f"{m}: median time to accuracy over its fp32 speed-up (best case for fp32)")


SCORE = (("GLM kernels and CT prototype (Julia, H100)", (("glm", "GLM, LLF"), ("glm_fix_hll16", "GLM f16/HLL"),
                                                     ("glm_fix_hlld", "GLM HLLD"), ("ct_fix", "CT prototype"))),
         ("GPU codes (H100)", (("athenak_matched", "AthenaK PLM/HLLE/RK2"), ("athenak_best", "AthenaK PPM4/HLLD/RK3"),
                               ("athenakf32_matched", "AthenaK PLM/HLLE/RK2"), ("athenakf32_best", "AthenaK PPM4/HLLD/RK3"),
                               ("athenapk_matched", "AthenaPK PLM/HLLE/VL2"), ("athenapk_best", "AthenaPK PPM/HLLD/RK3$^{\\rm s}$"),
                               ("athenapk_best_fofc", "AthenaPK PPM/HLLD/RK3, FOFC"),
                               ("athenapkf32_matched", "AthenaPK PLM/HLLE/VL2"), ("athenapkf32_best", "AthenaPK PPM/HLLD/RK3$^{\\rm s}$"),
                               ("cholla_plmc", "Cholla PLMC/HLLD"), ("cholla_ppmc", "Cholla PPMC/HLLD"),
                               ("pluto_ct_matched", "gPLUTO linear/HLL, CT"), ("pluto_ct_best", "gPLUTO parabolic/HLLD, CT"), ("pluto_glm_best", "gPLUTO parabolic/HLLD, GLM"),
                               ("ramses2_matched", "RAMSES II HLL, CT"), ("ramses2_best", "RAMSES II HLLD, CT"), ("ramses2_uct", "RAMSES II UCT-HLLD"),
                               ("ramses2f32_matched", "RAMSES II HLL, CT"), ("ramses2f32_best", "RAMSES II HLLD, CT"), ("ramses2f32_uct", "RAMSES II UCT-HLLD"),
                               ("nyx_plm", "Nyx PLM (hydro)"), ("nyx_ppm", "Nyx PPM (hydro)"))),
         ("GPU, MHD solver under development$^\\dagger$ (H100)", (("castro_plm", "Castro PLM/HLLD/CTU"), ("castro_ppm", "Castro PPM/HLLD/CTU"))),
         ("CPU codes (128 cores)", (("athenapp_matched", "Athena++ PLM/HLLE/VL2"), ("athenapp_best", "Athena++ PPM/HLLD/RK3"), ("ramses_matched", "RAMSES HLL"),
                                    ("ramses_best", "RAMSES HLLD"), ("enzo_dedner", "Enzo Dedner PLM/HLL"), ("enzo_ct", "Enzo CT PLM/HLLD"),
                                    ("arepo_moving", "AREPO moving mesh"), ("arepo_static", "AREPO static mesh"), ("gizmo_mfm", "GIZMO MFM"),
                                    ("phantom_sph", "Phantom SPMHD"), ("mhdale_ale", "MHD-ALE"))))


def cost_target_sensitivity():
    """Compare complete coverage on fixed panels at four times and one quarter of each published tolerance."""
    import build_benchmark as bb
    import work_precision as wp

    rows = json.loads(bb.DATA.read_text())
    tests, _, _ = bb.setups(rows, pc.PAPER_SETUPS)
    tests = [t for t in tests if t != "current_sheet"]
    labels = {m: label for _, entries in SCORE for m, label in entries if not m.startswith("nyx_")}
    common = [t for t in tests if all(m in rows[t]["methods"] for m in labels)]
    waves = dict(bb.JOBS)["Smooth waves"]
    factors = (4, 1, 0.25)
    costs = {f: {t: {} for t in tests} for f in factors}
    for t in tests:
        for m, curve in rows[t]["methods"].items():
            if m not in pc.PAPER_SETUPS:continue          # the least cost over Table 2's setups, as the main ranking
            points = [dict(N=n, error=error, cost=cost) for n, error, cost in curve["points"]]
            for f in factors:
                hit = wp.at_error({"points": points}, f * rows[t]["eps"])
                if hit is not None:
                    costs[f][t][m] = hit[1]
    wave_cohort = [m for m in labels if all(m in costs[0.25][t] for t in waves)]

    def rank(panel, cohort, f):
        by_test = costs[f]
        if not panel or any(not by_test[t] for t in panel):
            return []
        fastest = {t: min(by_test[t].values()) for t in panel}
        return sorted((statistics.median(by_test[t][m] / fastest[t] for t in panel), m)
                      for m in cohort if all(m in by_test[t] for t in panel))

    put("costCommonTests", len(common), "tests with a usable cost curve for every MHD scorecard setup")
    put("costCommonSetups", len(labels), "MHD setups from the scorecard (excludes hydrodynamics-only Nyx)")
    put("costTightUnreached", sum(not costs[0.25][t] for t in common), "shared tests nobody reaches at one quarter of the baseline tolerance")
    put("costWaveSetups", len(wave_cohort), "scorecard setups that reach the tightest target on all three smooth waves")

    short_labels = labels | {
        "glm": "GLM LLF",
        "ramses2f32_uct": "RAMSES II UCT, fp32",
        "ramses2_uct": "RAMSES II UCT, fp64",
        "ramses2f32_best": "RAMSES II CT, fp32",
        "cholla_ppmc": "Cholla PPMC",
        "athenapk_best": "AthenaPK PPM",
        "athenapp_best": "Athena++ PPM",
        "athenapkf32_best": "AthenaPK PPM, fp32",
        "athenakf32_best": "AthenaK PPM4, fp32",
        "athenapk_best_fofc": "AthenaPK PPM + FOFC",
    }
    out = [
        r"\begin{deluxetable*}{llccc}",
        r"\tabletypesize{\scriptsize}",
        r"\tablecaption{Time to accuracy at three target errors on two fixed test panels.\label{tab:target-sensitivity}}",
        r"\tablehead{\colhead{Tests} & \colhead{Result} & \colhead{Looser ($4\epsilon_\star$)} & "
        r"\colhead{Original ($\epsilon_\star$)} & \colhead{Tighter ($\epsilon_\star/4$)}}",
        r"\startdata",
    ]
    for m in labels:          # Table 2 gives fp32 setups the double-precision label under their own heading: say it here
        if short_labels[m] == labels[m]:
            short_labels[m] = labels[m].replace("$^{\\rm s}$", "") + (", fp32" if "f32" in m.split("_")[0] else "")
    for panel, cohort, title in ((common, labels, f"{len(common)} shared tests"), (waves, wave_cohort, f"{len(waves)} smooth waves")):
        ranks = [rank(panel, cohort, f) for f in factors]
        # Keep the text and supplementary table on the same panel.
        P = "Shared" if panel is common else "Waves"
        for F, entries in zip(("Loose", "Orig", "Tight"), ranks):
            put(f"cost{P}{F}Count", f"{len(entries)} of {len(cohort)}", f"{title}: setups that reach the target on every test of the panel")
            for i, nm in enumerate(("First", "Second", "Third")):
                put(f"cost{P}{F}{nm}", short_labels[entries[i][1]] if i < len(entries) else "--")
                if i < len(entries):put(f"cost{P}{F}{nm}Med", f"{entries[i][0]:.1f}")
        cells = [f"{len(entries)}/{len(cohort)}" for entries in ranks]
        out.append(" & ".join([title, "Full coverage", *cells]) + r" \\")
        for i in range(3):
            cells = [f"{short_labels[entries[i][1]]} ({entries[i][0]:.2f})" if i < len(entries) else "--" for entries in ranks]
            cells = [c.replace("RAMSES II ", "").replace("AthenaPK PPM", "PPM") for c in cells]
            out.append(" & ".join(["", f"Rank {i + 1}", *cells]) + r" \\")
    out += [
        r"\enddata",
        r"\tablecomments{Each entry in parentheses is the median cost relative to the least cost on each test at that target. "
        r"The least cost can come from any setup that reaches the target on that test. A target already met at the coarsest sampled grid "
        r"is charged that grid's cost, an upper bound. A setup is ranked only if it reaches the target on every test in its "
        r"panel. The smooth-wave panel uses the same setups at all three targets. "
        r"CT and UCT denote the two RAMSES II HLLD updates. PPM denotes AthenaPK PPM/HLLD in double precision unless marked fp32.}",
        r"\end{deluxetable*}",
    ]
    (ROOT/"manuscript"/"tables"/"cost_sensitivity.tex").write_text("\n".join(out) + "\n")


def problem_family_scorecard():
    import build_benchmark as bb
    from paper_common import label as setup_label

    rows = json.loads(bb.DATA.read_text())
    _, methods, fastest = bb.setups(rows, pc.PAPER_SETUPS)
    out = [
        r"\begin{deluxetable*}{lcc}",
        r"\tabletypesize{\footnotesize}",
        r"\tablecaption{Fastest tested setups on each problem family at the standard error target.\label{tab:best-by-problem}}",
        r"\tablehead{\colhead{Problem family} & \colhead{One H100} & \colhead{128 CPU cores (estimated)}}",
        r"\startdata",
    ]
    for family, tests, winners in bb.practical_results(rows, methods, fastest):
        label = "GEM reconnection" if tests == ["gem"] else f"{family} ({len(tests)} tests)"
        cells = [label]
        for hardware in ("GPU", "CPU"):
            winner = winners[hardware]
            if winner is None:
                cells.append("--")
                continue
            score, method, bounded = winner
            mark = r"\tablenotemark{a}" if bounded else ""
            short = bb.name(method) if method.startswith("athenapp") else setup_label(method, short=True)
            cells.append(f"{short} ({score:.2f}){mark}")
        out.append(" & ".join(cells) + r" \\")
    out += [
        r"\enddata",
        r"\tablecomments{A setup must reach the target on every test in its row. Parentheses give the geometric mean of its cost "
        r"relative to the least modeled cost on each test. Smooth waves include entropy, both Alfv\'en waves and the fast and slow modes. Field transport "
        r"uses the 2D and 3D loops. Shocks include both Brio--Wu orientations, T\'oth's tube and the $B=0$ and $B=50$ blasts. "
        r"Vortices and instabilities include Orszag--Tang, the rotor and Kelvin--Helmholtz in a uniform field. CPU estimates "
        r"assume perfect scaling. The planar current sheet is excluded because the two references disagree by more than the median error. "
        r"AthenaPK PPM/HLLD uses RK3 and GLM. RAMSES~II uses MUSCL--Hancock, with CT in the HLLD row and upwind CT in the UCT-HLLD rows.}",
        r"\tablenotetext{a}{One or more targets were reached on the coarsest sampled grid. The cost on that grid is an upper bound.}",
        r"\end{deluxetable*}",
    ]
    (ROOT/"manuscript"/"tables"/"best_by_problem.tex").write_text("\n".join(out) + "\n")


def equal_steps():
    """Per set-up: the median, over tests and grids, of its steps over AthenaK PLM/HLLE/RK2's on the same test and grid;
    and its time to accuracy if it had taken AthenaK's steps (the cost model with AthenaK's step count at each grid; the
    error is that of the set-up's own run): {method: (step ratio, median equal-step time ratio, tests reached)}."""
    import work_precision as wp
    sw = sd.Sweep();ratio, eq = {}, {}
    for test, kind in wp.RANKED_TESTS:
        c = wp.curves(sw, test, kind);base = c.get("athenak_matched")
        if not base:continue
        ref = {x["N"]: x["steps"] for x in base["points"]};eps = next(x["error"] for x in base["points"] if x["N"] == 256)
        d_ = 3 if test.endswith("_3d") else 2;costs = {}
        for m, cur in c.items():
            pts = []
            for x in cur["points"]:
                if x["N"] in ref:
                    ratio.setdefault(m, []).append(x["steps"]/ref[x["N"]])
                    y = dict(x);y["cost"] = ref[x["N"]]*x["N"]**d_/cur["rate"]/(wp.CORES if x["cpu"] else 1);pts.append(y)
            hit = wp.at_error(dict(points=pts), eps) if pts else None
            if hit:costs[m] = hit[1]
        if costs:
            mn = min(costs.values())
            for m, v in costs.items():eq.setdefault(m, []).append(v/mn)
    return {m: (statistics.median(ratio[m]), statistics.median(eq[m]) if m in eq else None, len(eq.get(m, []))) for m in ratio}


# Runs outside the suite's shared plan: the 3D speed test (GLM kernels, AthenaK, RAMSES II) and the GLM kernels'
# time-step-jump check. The scorecard's "Finished" counts every setup against the same plan (lyxia, 2026-12-17).
NOT_IN_PLAN = ("throughput_ot3d", "kh_localized_dtjump")


def scorecard():
    """manuscript/tables/scorecard.tex: per set-up its measured order on the smooth waves, its median time to the accuracy of
    AthenaK PLM/HLLE/RK2 at 256^2 over the fastest set-up's (work_precision.json), the runs it finished of those planned
    (every test and grid) and its rate of cell updates at full occupancy (work_precision.full_rate)."""
    import build_benchmark as bb
    import work_precision as wp
    rows = json.loads(bb.DATA.read_text());tests, methods, fastest = bb.setups(rows, pc.PAPER_SETUPS)
    EQ = equal_steps()
    for m, key in BENCH_KEYS.items():
        if m in EQ:
            put(f"steps{key}", g(EQ[m][0], 1), f"{m}: median steps over AthenaK PLM/HLLE's, same test and grid")
            if EQ[m][1] is not None:put(f"benchEq{key}", f"{EQ[m][1]:.1f}" if EQ[m][1] < 10 else f"{EQ[m][1]:.0f}", f"{m}: median time to accuracy at AthenaK's step count")
    # where the GLM HLLD path would rank at AthenaK's step count, among the medians of the ranked setups
    med = {m: r for m in methods if (r := bb.time_ratio(rows, tests, fastest, m)) and r[0] and ranked_ok(r[1], r[2])}
    if "glm_fix_hlld" in EQ and EQ["glm_fix_hlld"][1] is not None:
        k = 1 + sum(1 for m, r in med.items() if m != "glm_fix_hlld" and r[0] < EQ["glm_fix_hlld"][1])
        put("eqGlmHLLDRank", ("first second third fourth fifth sixth seventh eighth ninth tenth".split() + [f"{k}th"]*40)[k - 1],
            "place of the GLM HLLD path at AthenaK's steps among the ranked setups")
    sw = sd.Sweep();count = {}
    # sw.rows already holds the new codes', RAMSES II's and the fixed kernels' rows; the second referee round adds the fp32
    # runs done again (they replace November's rows, which had no record) and AthenaPK PPM with flux correction
    rows_all = dict(sw.rows);rows_all.update({k: v for k, v in sw.referee2.items() if k[1] in sd.GPU_F32 or k[1] in sd.RANKED_EXTRA})
    for table in (rows_all,):
        for (test, label, n, seed), row in table.items():
            if test in NOT_IN_PLAN:continue         # lyxia 2026-12-17: every setup's "Finished" against the same plan
            ok = row.get("state") == "done" and sw.went_bad(test, label, n, seed) is None     # reached the end with a finite state
            d, t = count.get(label, (0, 0));count[label] = (d + ok, t + 1)
    # AthenaPK PPM with flux correction runs the plan of AthenaPK PPM: of those runs, not of the ones recorded so far
    if "athenapk_best_fofc" in count and "athenapk_best" in count:
        count["athenapk_best_fofc"] = (count["athenapk_best_fofc"][0], count["athenapk_best"][1])
    for m, key in (("athenapk_best", "AthenaPKBest"), ("athenapk_best_fofc", "AthenaPKBestFofc")):
        if m in count:put(f"finished{key}", f"{count[m][0]} of {count[m][1]}", f"{m}: runs finished of those planned")
    import tomllib
    ale = [tomllib.loads(f.read_text()).get("status") for f in sw.results.glob("*-mhdale-ale-run-N*-s*/data/mhdale_ale_r1/run.toml")]
    count["mhdale_ale"] = (sum(x == "complete" for x in ale), len(ale))
    added = [r for k, r in sw.moretests.items() if k[1] == "mhdale_ale"]
    count["mhdale_ale"] = (count["mhdale_ale"][0] + sum(r["state"] == "done" for r in added), count["mhdale_ale"][1] + len(added))
    put("nPlanRuns", str(count["athenak_matched"][1]), "runs planned per setup on every test and grid (the shared plan, NOT_IN_PLAN left out)")
    def fmt_ratio(x):
        return "--" if x is None else f"{x:.1f}" if x < 10 else f"{x:.0f}" if x < 1e3 else f"{x/1e3:.0f}\\,k"
    out = ["\\begin{deluxetable*}{llccccc}", "\\tabletypesize{\\scriptsize}",
           r"\tablecaption{Performance and coverage by setup. Order is the median available convergence slope on entropy and the two Alfv\'en waves, using the finest grid pair. Time to accuracy gives median relative cost (targets reached/tests with eligible curves). Coverage varies, so these medians need not use the same problems. Steps are median ratios to AthenaK PLM/HLLE on matched grids. Finished counts runs reaching the end over planned runs. MHD-ALE runs with nonpositive internal energy count as finished but are excluded from accuracy and cost. Rates use the largest completed 3D grid per setup on one H100 or 128 cores (Section~\ref{sec:measure}). A dash indicates no rate. $^\dagger$Castro MHD is under development. $^{\rm s}$Flux correction disabled, unlike AthenaPK's distributed PPM inputs.\label{tab:scorecard}}",
           "\\tablehead{\\colhead{} & \\colhead{} & \\colhead{} & \\colhead{Time to} & \\colhead{Steps/} & \\colhead{} & \\colhead{} \\\\",
           "\\colhead{Setup} & \\colhead{Precision} & \\colhead{Order} & \\colhead{accuracy} & \\colhead{AthenaK} & \\colhead{Finished} & \\colhead{Rate ($10^9\\,{\\rm s}^{-1}$)}}",
           "\\startdata"]
    for head, sets in SCORE:
        out.append(f"\\multicolumn{{7}}{{l}}{{\\textit{{{head}}}}} \\\\")
        for m, label in sets:
            med, n, ran = bb.time_ratio(rows, tests, fastest, m) if m in methods else (None, 0, 0)
            o = [rows[t]["methods"][m]["order"] for t in ("entropy", "alfven", "alfven_oblique") if t in rows and (rows[t]["methods"].get(m) or {}).get("order") is not None]
            r = wp.full_rate(sw, m);cpu = "CPU" in label or m.startswith(("athenapp", "ramses_", "enzo", "arepo", "gizmo", "phantom", "mhdale"))
            rate = "--" if not r else f"{r[0]*(128 if cpu else 1)/1e9:.3g}"
            prec = "fp32" if "f32" in m else "fp32, f16 tiles" if "hll16" in m else "fp32" if m.startswith(("glm", "ct")) else "fp64"
            d, t = count.get(m, (None, None))
            sr = EQ.get(m, (None, None, 0))[0]
            stp = "--" if sr is None else f"{sr:.1f}"
            out.append(f"\\quad {label} & {prec} & {statistics.median(o):.1f} & {fmt_ratio(med)} ({n}/{ran}) & {stp} & {f'{d}/{t}' if t else '--'} & {rate} \\\\"
                       if o else f"\\quad {label} & {prec} & -- & {fmt_ratio(med)} ({n}/{ran}) & {stp} & {f'{d}/{t}' if t else '--'} & {rate} \\\\")
    out[-1] = out[-1].rstrip(" \\\\")
    out += ["\\enddata", "\\end{deluxetable*}"]
    (ROOT/"manuscript"/"tables"/"scorecard.tex").write_text("\n".join(out) + "\n")


def castro_nyx():
    """Castro and Nyx (AMReX-Astro; production 2026-11-18): Castro's measured order on each smooth wave (both setups), the
    effect of its shock flattening on them (the check castro_*_noflat: final states compared), and Nyx's tests."""
    import glob
    W = json.loads((sd.SITE/"media"/"analysis"/"work_precision.json").read_text())
    for tests, nm in ((("alfven", "alfven_oblique"), "Alfven"), (("entropy",), "Entropy")):
        o = [W[t]["methods"][m]["order"] for t in tests for m in ("castro_plm", "castro_ppm") if (W[t]["methods"].get(m) or {}).get("order") is not None]
        put(f"castroOrder{nm}Min", g(min(o), 1));put(f"castroOrder{nm}Max", g(max(o), 1), f"Castro PLM and PPM: measured order on {tests}")
    diffs = []
    for f in glob.glob(str(sd.NEWCODES_RESULTS/"*-castro-*_noflat-run-N*-s42")):
        a = sorted(glob.glob(f.replace("_noflat", "") + "/data/*_r1/state_*.bin"));b = sorted(glob.glob(f + "/data/*_r1/state_*.bin"))
        if a and b:
            x, y = np.fromfile(a[-1], dtype="<f4"), np.fromfile(b[-1], dtype="<f4");diffs.append(float(np.max(np.abs(x - y))/np.max(np.abs(x))))
    put("castroNoflatRuns", str(len(diffs)), "smooth-wave runs repeated with castro.use_flattening = 0")
    put("castroNoflatMax", f"{max(diffs):.0e}".replace("e-0", "\\times10^{-") + "}" if max(diffs) > 0 else "0", "largest relative difference of their final states from the default's")
    sw = sd.Sweep();nyx = sorted({k[0] for k in sw.rows if k[1] == "nyx_ppm"})
    put("nNyxTests", {4: "four", 3: "three", 5: "five"}.get(len(nyx), str(len(nyx))), f"tests Nyx ran: {nyx}")


def fofc():
    """AthenaPK's density floor (dfloor keeps the momentum of a cell it refills, so the velocity and, through the pressure
    floor, the total energy jump) and its first-order flux correction: the Mach 9 decay with it at 64^3-512^3, two seeds
    (job 52854104; newcodes_results/mhd-results-newcodes/*_fofc-*): the largest |E/E0 - 1| with and without it, how far the
    high-order set-up gets without it, and the cost (seed 43, where the run without it is unaffected; seed 42, where it is not)."""
    import tomllib
    sw = sd.Sweep()
    def drift(m, n, s):
        d = sw.diag("decay_supersonic", m, n, s);k = sw.finite_rows("decay_supersonic", m, n, s);e = d["energy"][:k]
        return float(np.max(np.abs(e/e[0] - 1)))
    put("fofcDriftOff", g(100*drift("athenapk_matched", 512, 42), 0), "AthenaPK PLM/HLLE 512^3 seed 42 without FOFC: largest |E/E0 - 1|, per cent")
    sci = lambda x: f"{x:.0e}".replace("e-0", "\\times10^{-") + "}"
    for m, nm in (("athenapk_matched_fofc", "On"), ("athenapk_best_fofc", "BestOn")):
        v = [drift(m, n, s) for n in (256, 512) for s in (42, 43)]
        put(f"fofc{'Drift' + nm if nm == 'On' else 'BestOnDrift'}", sci(max(v)), f"{m}: largest |E/E0 - 1| at 256^3 and 512^3, both seeds")
    reached = [float(sw.diag("decay_supersonic", "athenapk_best", n, s)["time"][sw.finite_rows("decay_supersonic", "athenapk_best", n, s) - 1])
               if sw.finite_rows("decay_supersonic", "athenapk_best", n, s) else 0.0 for n in (256, 512) for s in (42, 43) if sw.diag("decay_supersonic", "athenapk_best", n, s) is not None]
    put("fofcBestOffT", g(max(reached), 2), "AthenaPK PPM/HLLD without FOFC: latest finite output, 256^3 and 512^3, both seeds")
    meta = lambda m, s: sw.meta("decay_supersonic", m, 512, s)
    for s, nm in ((43, "Clean"), (42, "")):
        a, b = meta("athenapk_matched_fofc", s), meta("athenapk_matched", s)
        put(f"fofcRate{nm}", g(a["zone_cycles_per_second"]/b["zone_cycles_per_second"], 2), f"FOFC over default, PLM/HLLE 512^3 seed {s}: cell-update rate (different nodes)")
        put(f"fofcSteps{nm}", g(a["steps"]/b["steps"], 2), f"steps to t = 0.2, seed {s}");put(f"fofcTime{nm}", g(a["solve_seconds"]/b["solve_seconds"], 2), f"solver time, seed {s}")
    a, b = meta("athenapk_best_fofc", 42), meta("athenapk_matched_fofc", 42)
    put("fofcBestTime", g(a["solve_seconds"]/b["solve_seconds"], 1), "PPM/HLLD over PLM/HLLE, both with FOFC, 512^3 seed 42: solver time")


def athenak_fofc_results():
    """Check the AthenaK flux-correction runs and quote the largest saved energy drift."""
    import tomllib
    from manuscript_decay import athenak_fofc_path

    worst = 0.0
    worst_at_512 = 0.0
    def drift(run):
        meta = tomllib.loads((run/"run.toml").read_text())
        with (run/"diagnostics.csv").open() as stream:
            frames = list(csv.DictReader(stream))
        if (meta["status"] != "complete" or len(frames) != 11 or any(r["finite"] != "true" for r in frames)
                or not np.allclose([float(r["time"]) for r in frames], np.linspace(0, 0.2, 11), atol=2e-8, rtol=0)):
            raise ValueError(f"Incomplete AthenaK follow-up record: {run}")
        energies = np.array([float(r["energy"]) for r in frames])
        if not np.isfinite(energies).all() or energies[0] <= 0:
            raise ValueError(f"Invalid AthenaK follow-up energy: {run}")
        return float(np.max(np.abs(energies/energies[0] - 1)))

    for n in (64, 128, 256, 512):
        value = max(drift(athenak_fofc_path(n, seed)) for seed in (42, 43))
        worst = max(worst, value)
        if n == 512: worst_at_512 = value

    def scientific(value):
        mantissa, exponent = f"{value:.2e}".split("e")
        return rf"{mantissa}\times 10^{{{int(exponent)}}}"

    put("athenaKFofcDrift", scientific(worst), "AthenaK FOFC: largest |E/E(0)-1| across both seeds, 64^3 through 512^3")
    put("athenaKFofcLargeDrift", scientific(worst_at_512), "AthenaK FOFC: largest |E/E(0)-1| at 512^3")
    root = ROOT/"newcodes_results/mhd-results-saturated-decay/53913807"
    summary = json.loads((root/"drive-summary.json").read_text())
    if not summary["plateau"]:
        raise ValueError("The common saturated initial state has not passed the driving check")
    put("athenaKSaturatedMach", g(summary["selected_rms_mach"], 2), "rms Mach number of the shared driven checkpoint")
    for case, label in (("athenak-best", "Off"), ("athenak-best_fofc", "On")):
        run = root/case/"data"/f"{case.replace('-', '_')}_r1"
        put("athenaKSaturatedDrift"+label, scientific(drift(run)), f"Saturated-start AthenaK FOFC {label.lower()}: largest |E/E(0)-1|")


def refinement_loop_results():
    root = ROOT/"newcodes_results/mhd-results-refinement-loop/local-2026-11-28"
    cases = {n: json.loads((root/f"N{n}/summary.json").read_text()) for n in (64,128)}
    cost = json.loads((root/"cost-summary.json").read_text())
    base, adaptive = (next(x for x in cases[128] if x["adaptive"] == a and x["base_grid"] == 128) for a in (False,True))
    divergence = max(x["peak_face_divergence"] for rows in cases.values() for x in rows if x["adaptive"])
    mantissa, exponent = f"{divergence:.2e}".split("e")
    put("loopAmrDivergence", rf"{mantissa}\times 10^{{{int(exponent)}}}", "Largest sampled face divergence on the adaptive loop pilots")
    put("loopAmrError", g(adaptive["final_relative_magnetic_l1"], 3), "Adaptive loop at 128^2 base, endpoint relative magnetic L1")
    put("loopUniformError", g(base["final_relative_magnetic_l1"], 3), "Uniform 128^2 loop at the same time")
    put("loopAmrCostRatio", g(cost["adaptive_over_uniform"], 2), "Single-CPU pilot cost ratio at relative magnetic L1 = 0.20")


def athenak_startup_trace():
    import re

    root = ROOT/"newcodes_results/mhd-results-decay-followup/53999221/seed-42/smooth-best/data/athenak_best_r1"
    native = (root/"athenak.log").read_text()
    counters = np.loadtxt(root/"abel.log", dtype=np.int64, ndmin=2)
    for event, column, macro in (("pressure_or_temperature_floor", 2, "Pressure"), ("density_floor", 1, "Density")):
        match = re.search(rf"^DECAY_EVENT {event} rank=0 cycle=(\d+) time=([\d.eE+-]+)", native, re.M)
        first = counters[counters[:, column] > 0][0]
        if match is None or int(first[0]) != int(match[1]) + 1:
            raise ValueError(f"First active-cell event disagrees with the native {event} counter")
        put("athenaKStartup"+macro, g(float(match[2]), 5), f"Seed 42, time at the start of the first step with a {event}")
    corrected = root.parents[2]/"smooth-best_fofc/data/athenak_best_fofc_r1/athenak.log"
    first_pressure = re.search(r"^DECAY_EVENT pressure_or_temperature_floor (.+)$",native,re.M)
    first_prediction = re.search(r"^DECAY_EVENT fofc_prediction (.+)$",corrected.read_text(),re.M)
    if first_pressure is None or first_prediction is None or first_pressure[1] != first_prediction[1]:
        raise ValueError("The first uncorrected floor and the first corrected prediction disagree")
    stop = re.search(r"Terminating on cycle limit\s+time=([\d.eE+-]+) cycle=(\d+)", native)
    if stop is None:
        raise ValueError("Expected the uncorrected smooth-start run to reach its cycle limit")
    dt = re.findall(rf"^elapsed=.* cycle={stop[2]} time=[\d.eE+-]+ dt=([\d.eE+-]+)$", native, re.M)
    value, exponent = f"{float(dt[-1]):.2e}".split("e")
    put("athenaKStartupStop", g(float(stop[1]), 5), "Seed 42, actual time when the cycle limit was reached")
    put("athenaKStartupFinalStep", rf"{value}\times 10^{{{int(exponent)}}}", "Seed 42, timestep at the cycle limit")
    base = root.parents[3]
    followup = json.loads((base/"seed-43/summary.json").read_text())
    cases = {(r["start"],r["fofc"]): r for r in followup["cases"]}
    off, on = cases[("smooth",False)], cases[("smooth",True)]
    if off["complete"] or not all(r["complete"] and r["end_time"] == .2 and r["saved_frames"] == 11
                                  for r in (on,cases[("saturated",False)],cases[("saturated",True)])):
        raise ValueError("Seed 43 does not reproduce the reported start-state contrast")
    floor = next(e for e in off["first_active_cell_locations"] if e["kind"] == "pressure_or_temperature_floor")
    prediction = next(e for e in on["first_active_cell_locations"] if e["kind"] == "fofc_prediction")
    if {k:v for k,v in floor.items() if k != "kind"} != {k:v for k,v in prediction.items() if k != "kind"}:
        raise ValueError("Seed 43 first pressure floor differs from the first fallback prediction")
    put("athenaKStartupStopSecond", g(off["end_time"], 5), "Seed 43, actual time when the cycle limit was reached")


def explicit_dissipation_pilot():
    root = ROOT/"newcodes_results/mhd-results-dissipation-followup/53999225"
    data = json.loads((root/"decay-comparison.json").read_text())
    runs = data["cases"]["runs"]
    if (len(runs) != 4 or not all(r["n"] == 128 and r["end_time"] == .2 for r in runs)
            or len({r["common_state_sha256"] for r in runs}) != 1):
        raise ValueError("The explicit-diffusion pilot lacks matching complete runs")
    spread = data["cases"]["relative_flux_solver_spread"]
    put("diffusionPilotCoefficient", str(data["diffusive_nu_eta"]), "Equal kinematic viscosity and magnetic diffusivity in the 128^3 pilot")
    put("diffusionPilotIdealMagnetic", g(100*spread["128-ideal"]["magnetic_end"], 1), "Ideal endpoint magnetic-energy gap, percent relative to HLLE")
    put("diffusionPilotDiffusiveMagnetic", g(100*spread["128-diffusive"]["magnetic_end"], 2), "Diffusive endpoint magnetic-energy gap, percent relative to HLLE")
    data = json.loads((root.with_name("53999227")/"decay-comparison.json").read_text())
    if len(data["cases"]["runs"]) != 8 or data["diffusive_nu_eta"] != .005:
        raise ValueError("Missing matched-grid explicit-diffusion comparison")
    spreads = data["cases"]["relative_flux_solver_spread"]
    for grid, label in ((128,"Coarse"),(256,"Fine")):
        for physics, precision in (("ideal",1),("diffusive",2)):
            value = 100*spreads[f"{grid}-{physics}"]["magnetic_end"]
            put("diffusionShared"+label+physics.title(),g(value,precision),f"Shared-state magnetic-energy gap relative to HLLE at {grid}^3, {physics}, percent")


def shared_decay_pilot():
    sys.path.insert(0,str(ROOT/"sherlock_sweep/tools"))
    from decay_reference_metrics import verify_pilot

    root = ROOT/"newcodes_results/mhd-results-decay-reference-pilot/53999222"
    metrics = verify_pilot(root)
    coarse = metrics["comparisons"][128]
    energy = coarse["endpoint_energy_ratios"]
    put("sharedPilotKinetic",g(energy["kinetic"],3),"128^3 over 256^3 kinetic energy at t = 0.20")
    put("sharedPilotMagnetic",g(energy["magnetic"],3),"128^3 over 256^3 magnetic energy at t = 0.20")
    for field,label in (("v_solenoidal","Solenoidal"),("v_compressive","Compressive"),("b","MagneticWave")):
        first = coarse["spectra"][field]["first_departure_wavenumber"]
        put("sharedPilot"+label,str(first),"First 25% spectral departure at 128^3 relative to 256^3")


def selfconv():
    """Convergence without a truth (scripts/self_convergence.py -> self_convergence.json): how much the error against a
    set-up's own finest grid (512^2) underestimates the error against the truth, at 256^2 and 128^2, over every set-up and
    planar test; and the gain of Richardson extrapolation (error of the finest grid over that of the extrapolation)."""
    d = json.loads((sd.SITE/"media"/"analysis"/"self_convergence.json").read_text())
    for N, nm in (("256", "Half"), ("128", "Quarter")):
        u = [1 - r["own"][N]/r["truth"][N] for t, v in d.items() for r in v["methods"].values()
             if r.get("finest") == 512 and r.get("own", {}).get(N) and r.get("truth", {}).get(N)]
        put(f"selfOwn{nm}", g(100*np.median(u), 0), f"median underestimate of the own-finest error at {N}^2, per cent ({len(u)} runs)")
        put(f"selfOwn{nm}Lo", g(100*np.percentile(u, 25), 0));put(f"selfOwn{nm}Hi", g(100*np.percentile(u, 75), 0), "its interquartile range")
    for smooth, nm in ((True, "Smooth"), (False, "Nonlin")):
        gg = [r["richardson"]["gain"] for t, v in d.items() for r in v["methods"].values()
              if (t in ("entropy", "alfven", "alfven_oblique")) == smooth and isinstance((r.get("richardson") or {}).get("gain"), (int, float))]
        put(f"richGain{nm}", g(np.median(gg)), f"median Richardson gain, {'smooth waves' if smooth else 'nonlinear tests'} ({len(gg)})")


def amrvac_reference_checks():
    from test_diagnostics import compute_errors

    root = ROOT/"newcodes_results/mhd-results-amrvac-reference"
    brio = json.loads((root/"53915937/brio_wu_rotated/reference-differences.json").read_text())["256"]
    for code, label in (("athenak", "AthenaK"), ("athenapp", "AthenaPP")):
        put(f"amrvacBrio{label}", g(100*brio[f"{code}_density_relative_l1"], 3),
            f"Rotated Brio–Wu at 256^2: MPI-AMRVAC vs {label} density relative L1 in percent")

    sweep = sd.Sweep()
    for n, label in ((256, "Coarse"), (512, "Fine")):
        path = root/"53998983/orszag_tang"/f"ref_N{n}_final.bin"
        amrvac = np.fromfile(path, dtype="<f4").reshape((n, n, 9), order="F")
        athena = sweep.ref_field("orszag_tang", "athenak_reference", n, "end")
        if athena is None or not np.isfinite(athena).all() or not np.isfinite(amrvac).all():
            raise ValueError(f"Missing finite Orszag–Tang reference fields at N={n}")
        errors = compute_errors(amrvac, athena)
        for field in ("density", "magnetic"):
            put(f"amrvacOrszag{field.title()}{label}", g(100*errors[f"{field}_relative_L1"], 3),
                f"Orszag–Tang at {n}^2: MPI-AMRVAC vs AthenaK {field} relative L1 in percent")


def refcheck():
    """How good the references are: the two independent references, AthenaK at 4096^2 and Athena++ at 2048^2, averaged onto
    the same grid, differ by refdiff; set against the median end-time error of every set-up on that grid. And the time to
    accuracy with the current sheet left out (its references disagree by more than the errors)."""
    import test_diagnostics as td
    import build_benchmark as bb
    D = td.Data();sw = D.sw
    def ref_of(test, code, n):
        big = sw.reference_n(test, code);m = sw.meta(test, code, big, 42) if big else None
        if not m:return None
        end = float(sw.configs[test]["t_end"])
        f = next((f for f in m.get("frames", []) if abs(f["time"] - end) <= 1e-6*max(1, end)), None)
        name = f and f.get("restricted", {}).get(str(n))
        return D.load_array(str(sw.path(test, code, big, name, 42)), n) if name else None
    keys = {"brio_wu": "BW", "brio_wu_rotated": "BWR", "blast_2d_b50": "Blast", "kh_uniform": "KH", "gem": "Gem", "current_sheet": "CS"}
    fr = []
    for test, key in keys.items():
        field = "magnetic" if test == "gem" else "density"
        for n in (512, 256):
            a, b = ref_of(test, "athenak_reference", n), ref_of(test, "athenapp_reference", n)
            if a is None or b is None:continue
            d = td.compute_errors(b, a)[f"{field}_relative_L1"]
            errs = [x for r in D.select(test, n) if (x := D.endpoint(r, field)) is not None]
            put(f"ref{key}", g(d/np.median(errs), 2), f"{test} at {n}^2: AthenaK 4096^2 vs Athena++ 2048^2 over the median error of {len(errs)} set-ups")
            put(f"ref{key}N", str(n));put(f"ref{key}Min", g(d/min(errs), 2), "over the smallest error")
            if test != "current_sheet":fr.append(d/np.median(errs))
            break
    put("refFracMin", g(100*min(fr), 0));put("refFracMax", g(100*max(fr), 0), "reference difference over the median error, per cent, tests other than the current sheet")
    rows = json.loads(bb.DATA.read_text());tests, methods, fastest = bb.setups(rows, pc.PAPER_SETUPS)
    t2 = [t for t in tests if t != "current_sheet"];ch = []
    for m in methods:
        a, _, _ = bb.time_ratio(rows, tests, fastest, m);b, _, _ = bb.time_ratio(rows, t2, fastest, m)
        if a and b:ch.append(abs(b/a - 1))
    put("benchNoCSchange", g(100*max(ch), 0), "largest change of a set-up's median time to accuracy when the current sheet is left out, per cent")
    def ranked_order(ts):
        r = [(bb.time_ratio(rows, ts, fastest, m), m) for m in methods];r = [(x, m) for x, m in r if x[0] and ranked_ok(x[1], x[2])]
        return [m for x, m in sorted(r, key=lambda y: y[0][0])]
    a, b = ranked_order(tests), ranked_order(t2);same = next((k for k, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
    words = "zero one two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen sixteen seventeen eighteen nineteen twenty".split()
    put("benchNoCSSame", words[same] if same < len(words) else str(same), "leading places of the ranking unchanged when the current sheet is left out")


# ------------------------------------------------------------------ second referee round (2026-12-06; sherlock_newcodes/referee2.sh)
def _wp_rows():
    import build_benchmark as bb
    return json.loads(bb.DATA.read_text())


def courant_measured():
    """Each code at the median Courant number of its own inputs, measured (sweep_data.COURANT_OWN): the time-to-accuracy
    ranking with each such setup's costs in place of its base setup's. A test the variant did not run keeps the base cost
    scaled by 0.3/C, as the estimate before (courant*); a test it ran but did not reach, or did not finish, is unreached."""
    import build_benchmark as bb
    import work_precision as wp
    rows = _wp_rows();tests, methods, _ = bb.setups(rows, pc.PAPER_SETUPS)
    swap = {sd.REFEREE2_BASE[m][0]: m for m in sd.COURANT_OWN}
    cfl = {m: float(re.search(r"Courant ([0-9.]+)", sd.REFEREE2_BASE[m][1]).group(1)) for m in sd.COURANT_OWN}
    have = {m: [t for t in tests if any(r["method"] == m for r in wp.runs_of(t).values())] for m in sd.COURANT_OWN}
    if not any(have.values()):return
    cost, scaled, lost = {}, 0, []
    for t in tests:
        cost[t] = {}
        for m in methods:
            c = (rows[t]["methods"].get(m) or {}).get("cost")
            if m in swap and t in have[swap[m]]:
                y = rows[t]["methods"].get(swap[m]);c = (y or {}).get("cost")
                if y is None:lost.append((t, swap[m]))
            elif m in swap and c:
                c *= min(1.0, .3/cfl[swap[m]]);scaled += 1
            if c:cost[t][m] = c
    fast = {t: min(cost[t].values()) for t in tests}
    med = {}
    for m in methods:
        rs = [cost[t][m]/fast[t] for t in tests if m in cost[t]];ran = sum(m in rows[t]["methods"] or (m in swap and swap[m] in rows[t]["methods"]) for t in tests)
        if rs and ranked_ok(len(rs), ran):med[m] = statistics.median(rs)
    order = sorted(med, key=med.get)
    put("courantMeasFirst", pc_label(order[0]));put("courantMeasSecond", pc_label(order[1]));put("courantMeasThird", pc_label(order[2]))
    _, _, fastest0 = bb.setups(rows, pc.PAPER_SETUPS)
    base_order = sorted((m for m in methods if bb.time_ratio(rows, tests, fastest0, m)[0] and ranked_ok(bb.time_ratio(rows, tests, fastest0, m)[1], bb.time_ratio(rows, tests, fastest0, m)[2])),
                        key=lambda m: bb.time_ratio(rows, tests, fastest0, m)[0])
    put("courantMeasTopSame", "yes" if order[:3] == base_order[:3] else "no", "same first three as at our Courant numbers")
    best = next(m for m in order if not m.startswith(("ramses2", "ramses2f32")))
    put("courantMeasBestNonRamsesTwo", pc_label(best));put("courantMeasBestNonRamsesTwoMed", g(med[best], 1))
    put("courantMeasScaled", str(scaled), "test x setup costs not measured at the own Courant number (base cost scaled)")
    # the codes whose own-Courant reruns cover every test their base setups ran; the median steps of all reruns over the base's
    names = dict(athenak="AthenaK", athenapp="Athena++", pluto="gPLUTO", enzo="Enzo", nyx="Nyx", castro="Castro")
    full = [v for v in sd.COURANT_OWN if all(t in have[v] for t in tests if sd.REFEREE2_BASE[v][0] in rows[t]["methods"])]
    fams = [names[c] for c in names if any(v.startswith(c + "_") for v in full) and all(t in have[v] for v in sd.COURANT_OWN if v.startswith(c + "_")
                                                                                       for t in tests if sd.REFEREE2_BASE[v][0] in rows[t]["methods"])]
    put("courantMeasCodes", "none" if not fams else fams[0] if len(fams) == 1 else ", ".join(fams[:-1]) + " and " + fams[-1], "codes whose reruns cover every test")
    ratios = []
    for v in sd.COURANT_OWN:
        b = sd.REFEREE2_BASE[v][0]
        for t in tests:
            pa = {N: c for N, _, c in (rows[t]["methods"].get(b) or {}).get("points", [])}
            pb = {N: c for N, _, c in (rows[t]["methods"].get(v) or {}).get("points", [])}
            ratios += [pb[N]/pa[N] for N in pa if N in pb]
    if ratios:put("courantStepsMeasured", g(statistics.median(ratios), 2), "median steps at the own Courant number over the base's, same test and grid")
    put("courantMeasLost", str(len(lost)), "tests run at the own Courant number but not reached or not finished, where the base setup reached them")
    lost_base = [(t, v) for t, v in lost if (rows[t]["methods"].get(sd.REFEREE2_BASE[v][0]) or {}).get("cost")]
    put("courantMeasLostReached", str(len(lost_base)), "of those, tests the base setup reached at Courant 0.3")
    # steps at the own Courant number over the base's, same test and grid (the planned saving is C/0.3)
    for v, key in (("athenak_best_own", "AthenaKBest"), ("athenapp_best_own", "AthenappBest"), ("pluto_ct_best_own", "PlutoCTBest"),
                   ("enzo_ct2_own", "EnzoCT"), ("castro_plm_ship", "CastroPLM"), ("nyx_ppm_own", "NyxPPM")):
        b = sd.REFEREE2_BASE[v][0];r = []
        for t in tests:
            pa = {N: c for N, _, c in (rows[t]["methods"].get(b) or {}).get("points", [])}
            pb = {N: c for N, _, c in (rows[t]["methods"].get(v) or {}).get("points", [])}
            r += [pb[N]/pa[N] for N in pa if N in pb]
        if r:put(f"courantSteps{key}", g(statistics.median(r), 2), f"{v}: median cost (= steps) over {b}'s, same test and grid")
    for v in sd.COURANT_OWN:
        b = sd.REFEREE2_BASE[v][0]
        if b in med and b in methods:
            key = BENCH_KEYS.get(b)
            if key:put(f"courantMeas{key}", g(med[b], 1), f"{b} at its own Courant number ({v}): median time to accuracy, measured ranking")
    print("courant_measured:", [(m, round(med[m], 2)) for m in order[:8]], "scaled", scaled, "lost", lost)


def enzo_castro_pilot():
    """Enzo CT: electric field (MHD_CT_Method 1, 2, 3) x reconstruction (0 PLM, 6 Hancock predictor) on the smooth waves, the
    field loop and Orszag-Tang (second referee round); Castro as shipped (PLM, no flattening, Courant 0.8). Errors from the
    run records (exact solutions), whatever the run's status: method 1's field loop grows without bound and is not a result."""
    import tomllib
    sw = sd.Sweep()
    def err(m, t, n):
        q = sw.path(t, m, n, "run.toml")
        if not q or not q.is_file():return None
        r = tomllib.loads(q.read_text());fr = [f for f in r.get("frames", []) if f.get("errors")]
        if not fr or abs(fr[-1]["time"] - r["t_end_requested"]) > 1e-6*max(1, r["t_end_requested"]):return None
        return fr[-1]["errors"].get(("density" if t == "entropy" else "magnetic") + "_relative_L1")
    def order(m, t):
        e = {n: err(m, t, n) for n in (64, 128, 256, 512)};ns = [n for n in e if e[n]]
        return float(np.log2(e[ns[-2]]/e[ns[-1]])) if len(ns) >= 2 else None
    ms = {"enzo_ct": "MtwoPLM", "enzo_ct_m1": "MonePLM", "enzo_ct_m1_hancock": "MoneHan", "enzo_ct_m2_hancock": "MtwoHan", "enzo_ct_m3_hancock": "MthreeHan"}
    if not any(order(m, "alfven") for m in ms if m != "enzo_ct"):return
    for m, key in ms.items():
        o = [x for x in (order(m, "alfven"), order(m, "alfven_oblique")) if x is not None]
        if o:put(f"enzoPilotOrder{key}", g(statistics.median(o), 1), f"{m}: median order on the two Alfven waves (two finest grids)")
        oe = order(m, "entropy")
        if oe is not None:put(f"enzoPilotOrderEntropy{key}", g(oe, 1))
        a, b = err("enzo_ct", "field_loop_novz", 256), err(m, "field_loop_novz", 256)
        if a and b:put(f"enzoPilotLoop{key}", g(b/a, 2) if b/a < 100 else f"{b/a:,.0f}".replace(",", "{,}"), f"{m}: field-loop error at 256^2 over method 2 PLM's")
    r23 = [x for m in ("enzo_ct_m2_hancock", "enzo_ct_m3_hancock") for x in (order(m, "alfven"), order(m, "alfven_oblique")) if x is not None]
    if r23:
        lo, hi = g(min(r23), 1), g(max(r23), 1);put("enzoPilotOrderMtwoThreeHan", lo if lo == hi else f"{lo}--{hi}", "methods 2 and 3 with the Hancock predictor, Alfven orders")
    r1 = [x for m in ("enzo_ct_m1", "enzo_ct_m1_hancock") for x in (order(m, "alfven"), order(m, "alfven_oblique")) if x is not None]
    if r1:
        lo, hi = g(min(r1), 1), g(max(r1), 1);put("enzoPilotOrderMoneAll", lo if lo == hi else f"{lo}--{hi}", "method 1, both reconstructions, Alfven orders")
    bad = [err(m, "field_loop_novz", 256)/err("enzo_ct", "field_loop_novz", 256) for m in ("enzo_ct_m1", "enzo_ct_m1_hancock", "enzo_ct_m3_hancock")
           if err(m, "field_loop_novz", 256) and err("enzo_ct", "field_loop_novz", 256)]
    if bad:
        fmt_ = lambda x: f"{x:,.0f}".replace(",", "{,}")
        put("enzoPilotLoopBadMin", fmt_(min(bad)));put("enzoPilotLoopBadMax", fmt_(max(bad)), "methods 1 (both) and 3 + Hancock: field-loop error at 256^2 over method 2's")
    o = [x for x in (order("castro_plm_ship", "alfven"), order("castro_plm_ship", "alfven_oblique")) if x is not None]
    if o:put("castroShipOrder", g(statistics.median(o), 1), "Castro as shipped: median order on the Alfven waves")
    r = [err("castro_plm_ship", t, n)/err("castro_plm", t, n) for t in ("alfven", "alfven_oblique") for n in (256, 512) if err("castro_plm_ship", t, n) and err("castro_plm", t, n)]
    if r:put("castroShipErrMin", g(min(r), 1));put("castroShipErrMax", g(max(r), 1), "Castro as shipped over Castro PLM at Courant 0.3, Alfven waves 256-512")
    o = [x for x in (order("enzo_dedner_hlld", t) for t in ("entropy", "alfven", "alfven_oblique")) if x is not None]
    if o:put("enzoDednerHlldOrder", g(statistics.median(o), 1))
    print("enzo pilot:", {m: (order(m, "alfven"), order(m, "alfven_oblique"), err(m, "field_loop_novz", 256)) for m in ms})


def phantom_projection():
    """Phantom with its divergence projection on, as shipped (second referee round), against our runs with it off."""
    rows = _wp_rows();a, b = "phantom_sph", "phantom_sph_proj"
    pts = lambda m, t: {N: e for N, e, _ in (rows.get(t, {}).get("methods", {}).get(m) or {}).get("points", [])}
    r = [pts(b, t)[N]/pts(a, t)[N] for t in rows for N in (128, 256) if N in pts(a, t) and N in pts(b, t)]
    if not r:return
    put("phantomProjErrMed", g(statistics.median(r), 2), "Phantom projection on over off: median end-time error ratio, every test of the 14, 128-256")
    tc = sorted({t for t in rows for N in (128, 256) if N in pts(a, t) and N in pts(b, t)})
    put("phantomProjTests", str(len(tc)), "tests on which the two Phantom setups are compared (both have an end-time error at 128 or 256)")
    put("phantomProjErrMin", g(min(r), 2));put("phantomProjErrMax", g(max(r), 2))
    o = [(rows[t]["methods"].get(b) or {}).get("order") for t in ("entropy", "alfven", "alfven_oblique")]
    o = [x for x in o if x is not None]
    if o:put("phantomProjOrder", g(statistics.median(o), 1), "Phantom projection on: median order on the smooth waves")
    sw = sd.Sweep();done = [r_["state"] == "done" for k, r_ in sw.referee2.items() if k[1] == b]
    put("phantomProjDone", f"{sum(done)} of {len(done)}", "runs finished with projection on")


def fp32_floor_courant():
    """The fp32 round-off floor of AthenaPK PPM/HLLD/RK3 on the entropy wave against the number of steps: Courant 0.15, 0.3, 0.6."""
    import tomllib
    sw = sd.Sweep();out = {}
    for m, c in (("athenapkf32_best_cfl15", .15), ("athenapkf32_best", .3), ("athenapkf32_best_cfl06", .6)):
        p = sw.path("entropy", m, 512, "run.toml")
        if not p or not p.is_file():return
        r = tomllib.loads(p.read_text());fr = [f for f in r.get("frames", []) if f.get("errors")]
        if r.get("status") != "complete" or not fr:return
        out[c] = (fr[-1]["errors"]["density_relative_L1"], r["steps"])
    put("fpCflErrLo", g(out[.15][0]/out[.3][0], 2), "fp32 floor at Courant 0.15 over 0.3, entropy 512^2")
    put("fpCflErrHi", g(out[.6][0]/out[.3][0], 2), "fp32 floor at Courant 0.6 over 0.3")
    put("fpCflStepsLo", g(out[.15][1]/out[.3][1], 2));put("fpCflStepsHi", g(out[.6][1]/out[.3][1], 2), "the step ratios")
    print("fp32 floor vs Courant:", out)


def courant_effects():
    """What the Courant number changes (Appendix app:codes, "Time steps"): (1) the error of each own-Courant rerun over its base
    at 0.3, same test and grid, pooled over sweep_data.COURANT_OWN except Castro as shipped (no flattening as well); Enzo CT's
    time-step error (Appendix app:firstorder) is named apart; (2) the steps of AREPO and GIZMO over AthenaK PPM/HLLD/RK3's,
    same test and grid, runs that finished."""
    rows = _wp_rows();r, enzo = [], []
    for v in sd.COURANT_OWN:
        if v == "castro_plm_ship":continue
        b = sd.REFEREE2_BASE[v][0]
        for t in rows:
            pa = {N: e for N, e, _ in (rows[t]["methods"].get(b) or {}).get("points", [])}
            pb = {N: e for N, e, _ in (rows[t]["methods"].get(v) or {}).get("points", [])}
            x = [pb[N]/pa[N] for N in pa if N in pb and pa[N] and pb[N]]
            r += x
            if v.startswith("enzo_ct"):enzo += x
    if len(r) < 10:return
    q = statistics.quantiles(r, n=10)
    put("courantErrLo", g(q[0], 2), f"error at the own Courant number over 0.3, 10th percentile of {len(r)} test-grid pairs");put("courantErrHi", g(q[-1], 2), "90th")
    put("courantErrWithinTen", str(round(100*sum(abs(x - 1) <= .1 for x in r)/len(r))), "% of pairs within 10%")
    if enzo:put("courantErrEnzoMax", g(max(enzo), 1), "Enzo CT: largest error ratio, 0.4 over 0.3")
    sw = sd.Sweep()
    def steps(t, l, n):
        if sw.state_of(t, l, n) != "done":return None
        x = sw.recorded(t, l, n);return x and x.get("steps")
    for lab, key in (("arepo_static", "arepoStepsStatic"), ("arepo_moving", "arepoStepsMoving"), ("gizmo_mfm", "gizmoSteps")):
        x = [a/b for t in sd.AREPO_TESTS for n in (sw.grids(t, lab) or []) if (a := steps(t, lab, n)) and (b := steps(t, "athenak_best", n))]
        if x:put(key, g(statistics.median(x), 1), f"{lab}: median steps over athenak_best's, same test and grid ({len(x)} pairs)")


def hlle_reference():
    """A second reference with a two-wave solver, AthenaK PPM4/HLLE/RK3 at 4096^2 (GEM, Kelvin-Helmholtz): the two-wave ->
    HLLD gain at the target error with the errors measured against it, against the factors with the HLLD reference."""
    import tomllib
    import test_diagnostics as td
    import work_precision as wp
    rows = _wp_rows();sw = sd.Sweep();gains = {}
    pairs = (("glm_fix_hll32", "glm_fix_hlld"), ("athenak_plm_hlle_rk3", "athenak_plm_hlld"), ("athenapp_plm_hlle_rk3", "athenapp_plm_hlld"))
    for test, kind, key in (("gem", "magnetic", "Gem"), ("kh_uniform", "density", "KH")):
        parts = list(sd.REFEREE2_RESULTS.glob(f"{test}-athenak-reference_hlle-run-N4096-s42/data/*_r1"))
        if not parts or not (parts[0]/"run.toml").is_file():continue
        part = parts[0];meta = tomllib.loads((part/"run.toml").read_text())
        if meta.get("status") != "complete" and not sd.reached_end(meta, sw.configs[test]["t_end"]):continue
        last = meta["frames"][-1]
        def ref(n):return np.fromfile(part/last["restricted"][str(n)], dtype="<f4").reshape((n, n, 9), order="F")
        def state(m, n):
            q = sw.path(test, m, n, "run.toml");mm = tomllib.loads(q.read_text());f = [x for x in mm["frames"] if x.get("file")][-1]
            return np.fromfile(q.parent/f["file"], dtype="<f4").reshape((n, n, 9), order="F")
        def curve(m):
            x = rows[test]["methods"].get(m)
            if not x:return None
            pts = [dict(N=N, error=td.compute_errors(state(m, N), ref(N))[f"{kind}_relative_L1"], cost=c) for N, _, c in x["points"]]
            return dict(points=pts)
        base = curve("athenak_matched");eps = next(x["error"] for x in base["points"] if x["N"] == 256)
        gs = []
        for lo, hi in pairs:
            a, b = wp.at_error(curve(lo), eps), wp.at_error(curve(hi), eps)
            if a and b:gs.append((a[1]/b[1], b[2]))
        if gs:
            gains[test] = gs
            put(f"hlleRef{key}GainMin", g(min(x[0] for x in gs), 0 if min(x[0] for x in gs) >= 10 else 1))
            put(f"hlleRef{key}GainMax", g(max(x[0] for x in gs), 0 if max(x[0] for x in gs) >= 10 else 1), f"{test}: two-wave -> HLLD time-to-target gain against the HLLE reference, three codes")
            put(f"hlleRef{key}Bound", "yes" if any(x[1] for x in gs) else "no", "a lower bound (HLLD met the target on its coarsest grid)")
        # the two references against each other, relative to the median error of the setups at 256^2
        hlld = td.Data().reference(test, 256, 42, float(sw.configs[test]["t_end"]))[0]
        if hlld is not None:
            d = td.compute_errors(ref(256), hlld)[f"{kind}_relative_L1"]
            errs = [e for m, x in rows[test]["methods"].items() for N, e, _ in x["points"] if N == 256]
            put(f"hlleRef{key}Diff", g(d/statistics.median(errs), 2), f"{test}: HLLE against HLLD reference at 256^2, over the median setup error")
        if test == "gem":           # the reconnected flux before plasmoids (t <= 0.7), as gem_flux_factorial, against the HLLD reference
            d = sd.read_csv(part/"diagnostics.csv");r = sw.diag("gem", "athenak_reference", 4096)
            if d is not None and "recon_flux_lower" in d:
                tr = np.asarray(r["time"]);fr = np.asarray(r["recon_flux_lower"]);w = tr <= 0.7
                f = np.interp(tr, np.asarray(d["time"]), np.asarray(d["recon_flux_lower"]))
                put("hlleRefGemFlux", g(100*float(np.mean(np.abs(f[w] - fr[w]))/fr[0]), 2), "HLLE against HLLD reference, reconnected flux t <= 0.7, per cent of the initial flux")
        print("hlle_reference", test, gs)


def athenak_decay_factorial():
    """AthenaK on the Mach 9 decay with flux correction, reconstruction (PLM, PPM4) x solver (HLLE, HLLD), RK3, at 256^3 and
    two seeds: completion, and the effective Reynolds numbers and bandwidths against the decay reference (manuscript_decay)."""
    import manuscript_decay as md
    root = sd.REFEREE2_RESULTS
    cells = {"athenak_plm_hlle_rk3_fofc": "PlmHlle", "athenak_ppm4_hlle_rk3_fofc": "PpmHlle", "athenak_plm_hlld_rk3_fofc": "PlmHlld", "athenak_best_fofc": "PpmHlld"}
    def series_at(part):
        d = sd.read_csv(part/"diagnostics.csv");sp_ = sd.read_csv(part/"spectra.csv") if (part/"spectra.csv").is_file() else None
        if d is None or sp_ is None:return None
        sp = {int(f): {k: v[sp_["frame"] == f] for k, v in sp_.items()} for f in np.unique(sp_["frame"])}
        good = next((i for i, ok in enumerate(d["finite"]) if not ok), len(d["finite"]));row = {int(f): i for i, f in enumerate(d["frame"])}
        frames = [f for f in sorted(set(sp) & set(row)) if row[f] < good];out = {k: [] for k in ("t", "omega", "j2", "ek")};spec = []
        for f in frames:
            s_ = sp[f];i = row[f];k2 = (2*np.pi*s_["k"])**2
            out["t"].append(float(d["time"][i]));out["ek"].append(float(s_["v"].sum()))
            out["omega"].append(float(2*(k2*(s_["v_solenoidal"] + 4/3*s_["v_compressive"])).sum()));out["j2"].append(float(2*(k2*s_["b"]).sum()));spec.append(s_)
        r = {k: np.array(v) for k, v in out.items()};r["spectra"] = spec;r["drift"] = float(np.max(np.abs(d["energy"][:good]/d["energy"][0] - 1)));return r
    found = {}
    for m in cells:
        for s in md.SEEDS:
            parts = list(root.glob(f"{md.TEST}-athenak-{m[len('athenak_'):]}-run-N256-s{s}/data/*_r1"))
            if parts:found[m, s] = series_at(parts[0])
    if not found:return
    sw = sd.Sweep();ref = "ramses2_uct";R = {s: md.series(sw, ref, 512, s) for s in md.SEEDS}
    res = {}
    for m, key in cells.items():
        ok = [s for s in md.SEEDS if found.get((m, s)) is not None and len(found[m, s]["t"]) == 11 and found[m, s]["drift"] <= md.ENERGY_TOL]
        put(f"akDecay{key}Done", f"{len(ok)} of {len(md.SEEDS)}", f"{m}: 256^3 seeds finished with energy conserved")
        if not ok:continue
        # at K11's times, as manuscript_decay: the small-scale measures and the bandwidths at t = 0.02, the power at t = 0.2
        first = lambda se: md.at(se, md.T_SMALL);last = lambda se: md.at(se, md.T_CHI)
        re_ = statistics.mean(found[m, s]["omega"][first(found[m, s])]/R[s]["omega"][first(R[s])] for s in ok)
        rm_ = statistics.mean(found[m, s]["j2"][first(found[m, s])]/R[s]["j2"][first(R[s])] for s in ok)
        k = found[m, ok[0]]["spectra"][0]["k"]
        ru = np.mean([found[m, s]["spectra"][first(found[m, s])]["v"]/R[s]["spectra"][first(R[s])]["v"][:len(k)] for s in ok], axis=0)
        rb = np.mean([found[m, s]["spectra"][first(found[m, s])]["b"]/R[s]["spectra"][first(R[s])]["b"][:len(k)] for s in ok], axis=0)
        # solenoidal and dilatational velocity power at k = 50-128 (the band k > 100 of the 512^3 table, at 256^3), at
        # t = 0.2, against the reference's in the same band
        band = (k > 50) & (k <= 128)
        sp_at = lambda se, key: se["spectra"][last(se)][key][:len(k)][band].sum()
        ps = statistics.mean(sp_at(found[m, s], "v_solenoidal")/sp_at(R[s], "v_solenoidal") for s in ok)
        pd = statistics.mean(sp_at(found[m, s], "v_compressive")/sp_at(R[s], "v_compressive") for s in ok)
        put(f"akDecay{key}Ps", g(ps, 2));put(f"akDecay{key}Pd", g(pd, 2), f"{m}: solenoidal, dilatational power at k = 50-128 over the reference's")
        res[m] = (re_, rm_, md.bandwidth(k, ru, 128), md.bandwidth(k, rb, 128), ps, pd)
        put(f"akDecay{key}Re", g(re_, 2));put(f"akDecay{key}Rm", g(rm_, 2), f"{m}: Re, Rm relative to the reference, 256^3")
        put(f"akDecay{key}ESBu", g(res[m][2], 2));put(f"akDecay{key}ESBb", g(res[m][3], 2), f"{m}: bandwidths at 256^3")
    if len(res) == 4:
        P = {m: r[4] for m, r in res.items()};a, b, c, d = (P[m] for m in cells)       # PLM/HLLE, PPM/HLLE, PLM/HLLD, PPM/HLLD
        sol = (c/a, d/b);rec = (b/a, d/c)
        put("akDecaySolverGainMin", g(min(sol), 1));put("akDecaySolverGainMax", g(max(sol), 1), "HLLE -> HLLD: solenoidal power at k = 50-128, at PLM and PPM4")
        put("akDecayReconGainMin", g(min(rec), 1));put("akDecayReconGainMax", g(max(rec), 1), "PLM -> PPM4: the same, at HLLE and HLLD")
    print("athenak decay factorial:", res)


def isothermal_decay():
    """The Mach 9 decay without an energy equation: AthenaK isothermal (sound speed 1) from the same smooth start, PLM/HLLE
    and PPM4/HLLD without flux correction, 64^3-256^3, two seeds (second referee round)."""
    import tomllib
    out = {}
    for code, v, key in (("athenak", "matched_iso", "Matched"), ("athenak", "best_iso", "Best"),
                         ("athenapp", "matched_iso", "AppMatched"), ("athenapp", "best_iso", "AppBest")):
        recs = []
        for n in (64, 128, 256):
            for s_ in (42, 43):
                q = sd.REFEREE2_RESULTS/f"decay_supersonic-{code}-{v}-run-N{n}-s{s_}"/"data"/f"{code}_{v}_r1"/"run.toml"
                if q.is_file():recs.append(tomllib.loads(q.read_text()))
        if not recs:continue
        done = [r for r in recs if r.get("status") == "complete"];stop = [float(r.get("time_reached", 0)) for r in recs if r.get("status") != "complete"]
        put(f"iso{key}Done", f"{len(done)} of {len(recs)}", f"{code} isothermal {v}: runs finished, 64-256, two seeds")
        if stop:put(f"iso{key}StopMax", g(max(stop), 2), f"latest time reached by a stopped run");put(f"iso{key}StopMin", g(min(stop), 2))
        out[code + "_" + v] = (len(done), len(recs), stop)
    print("isothermal decay:", out)


def cost_model_check():
    """The cost model against the clock (2026-12-08): on every finished 3D run at 256^3 and 512^3 of the Table 2 setups with a
    valid clock, the measured solver time (per device; per core on CPUs) over the model's steps x N^3 / rate."""
    import work_precision as wp
    sw = sd.Sweep();out = {}
    for test, c in sw.configs.items():
        if sd.plan.planar(c):continue
        for (m, n, seed), r in wp.runs_of(test).items():
            if m not in pc.PAPER_SETUPS or n < 256 or r["status"] != "complete" or not r.get("finite_complete"):continue
            meta = wp.meta_of(sw, test, m, n, seed)
            if meta.get("timing_valid") is False or not meta.get("steps") or not r.get("solver_seconds"):continue
            fr = wp.full_rate(sw, m)
            if not fr:continue
            dev = wp.ranks(r.get("resource")) or int(meta.get("ranks") or 1)
            out.setdefault(m, []).append(float(r["solver_seconds"])*dev/(meta["steps"]*n**3/fr[0]))
    allr = [x for v in out.values() for x in v]
    if not allr:return
    put("costModelRuns", str(len(allr)), "3D runs at 256^3-512^3 with a valid clock, Table 2 setups")
    put("costModelMed", g(statistics.median(allr), 2), "measured solver time over the model's cost, median")
    put("costModelLo", g(np.percentile(allr, 10), 2));put("costModelHi", g(np.percentile(allr, 90), 2), "10-90 % range")
    put("costModelSetupMax", g(max(statistics.median(v) for v in out.values()), 1), "largest median of one setup")


def compensated_update():
    """AthenaPK fp32 PPM/HLLD/RK3 with the compensated update (athenapk/patch_compensated.py), against the same setup in
    fp32 and fp64, on the smooth waves: the entropy-wave error at 512^2 and the median order."""
    import tomllib
    sw = sd.Sweep()
    def err(m, t, n):
        q = sw.path(t, m, n, "run.toml")
        if not q or not q.is_file():return None
        r = tomllib.loads(q.read_text());fr = [f for f in r.get("frames", []) if f.get("errors")]
        if r.get("status") != "complete" or not fr:return None
        return fr[-1]["errors"].get(("density" if t == "entropy" else "magnetic") + "_relative_L1")
    c, f, d = (err(m, "entropy", 512) for m in ("athenapkf32_best_comp", "athenapkf32_best", "athenapk_best"))
    if not (c and f and d):return
    tex = lambda x: (lambda m_, e: f"{m_}\\times10^{{{int(e)}}}")(*f"{x:.1e}".split("e"))
    put("compEntropyHi", tex(c), "compensated fp32, entropy 512^2");put("compOverFp", g(f/c, 0 if f/c >= 10 else 1), "plain fp32 over compensated, entropy 512^2")
    put("compOverDouble", g(c/d, 0 if c/d >= 10 else 1), "compensated fp32 over fp64, entropy 512^2")
    o = [float(np.log2(err("athenapkf32_best_comp", t, 256)/err("athenapkf32_best_comp", t, 512))) for t in ("entropy", "alfven", "alfven_oblique")
         if err("athenapkf32_best_comp", t, 256) and err("athenapkf32_best_comp", t, 512)]
    if o:put("compOrder", g(statistics.median(o), 1), "compensated fp32: median order 256-512 on the smooth waves")
    print("compensated:", c, f, d, o)


def accuracy_time_numbers():
    """Figure accerr (manuscript_figures.accuracy_time): over the setups it shows, the spread of the median error at 256^2
    (each test's error over the median of the second-order CT setups) and the rank correlation of that error with the
    median time to accuracy, all setups and the GPU ones (lyxia's list, 2026-12-15: "time to accuracy on x and error on y")."""
    import build_benchmark as bb
    import manuscript_figures as mf
    import paper_common as pc
    from scipy.stats import spearmanr
    rows = json.loads(bb.DATA.read_text());tests, methods, fastest = bb.setups(rows, pc.PAPER_SETUPS);ratios = {}
    for test, _, kind in mf.ACCURACY:
        err = mf.endpoint_errors(test, 256, kind);base = [err[m] for m in mf.MATCHED if m in err]
        if len(base) < 2:continue
        ref = statistics.median(base)
        for m, e in err.items():ratios.setdefault(m, []).append(e/ref)
    pts = []
    for m in methods:
        med = bb.time_ratio(rows, tests, fastest, m)[0]
        if med and len(ratios.get(m, [])) >= 3:pts.append((med, statistics.median(ratios[m]), m.split("_")[0] not in mf.CPU_CODES))
    ys = [p[1] for p in pts];rho = spearmanr([p[0] for p in pts], ys)[0];gpu = [p for p in pts if p[2]]
    rho_gpu = spearmanr([p[0] for p in gpu], [p[1] for p in gpu])[0]
    put("accTimeSetups", len(pts), "setups in Figure accerr");put("accTimeSpread", g(max(ys)/min(ys), 1), "largest over smallest median error ratio at 256^2")
    put("accTimeRank", g(rho, 2), "rank correlation, time to accuracy vs error, all setups");put("accTimeRankGPU", g(rho_gpu, 2), "the same, GPU setups")
    print("accuracy_time:", len(pts), max(ys)/min(ys), rho, rho_gpu, len(gpu))


def added_tests_numbers():
    """The three tests added on 2026-12-14 (scripts/added_tests.py; Section added): the field along the flow on Toth's tube
    at 512^2, the order of the second-order grid set-ups on the fast wave, and Phantom's slow wave."""
    import added_tests as A
    if not A.DATA.is_dir():return
    T = A.table();pct = lambda x: g(100*x, 1)
    grid = [m for m in T if m.split("_")[0] not in ("arepo", "gizmo", "phantom", "mhdale") and 512 in T[m]["toth"]]
    put("addedTothGridMax", pct(max(T[m]["toth"][512][1] for m in grid)), "largest mean |B.n/exact - 1| between the shocks, grid codes, 512^2")
    for m, nm in (("arepo_moving", "ArepoMoving"), ("arepo_static", "ArepoStatic"), ("gizmo_mfm", "Gizmo"), ("phantom_sph", "Phantom"), ("mhdale_ale", "Ale")):
        t = T.get(m, {}).get("toth", {})
        if t:n = max(t);put(f"addedToth{nm}", pct(t[n][1]), f"{m}: mean |B.n/exact - 1| at {n}^2");put(f"addedToth{nm}Offset", pct(abs(t[n][0])), f"{m}: |mean B.n/exact - 1| at {n}^2")
    second = ("athenak_matched", "athenapk_matched", "athenapp_matched", "cholla_plmc", "pluto_ct_matched", "ramses_best", "ramses2_best", "arepo_static", "glm_fix_hlld")
    o = [A.order(T[m]["fast_wave"]) for m in second if m in T and A.order(T[m]["fast_wave"])]
    if o:put("addedOrderMin", g(min(o), 1), "fast wave: median order 64-512, second-order grid set-ups");put("addedOrderMax", g(max(o), 1))
    ph = T.get("phantom_sph", {}).get("slow_wave", {})
    if ph:put("addedPhantomSlow", g(ph[max(ph)], 3), f"Phantom slow wave error at {max(ph)}^2");put("addedNoWave", g(A.NO_WAVE, 3), "error of no wave at all")
    put("addedSetups", len(T), "set-ups that ran the added tests")
    print("added tests:", len(T), "set-ups")


def main():
    counts();decay();factorial();factorial_smooth();turbulence();turbulence_ramses2();nested();suite();accuracy();gem_precision();gem_flux_factorial();precision();half_precision();mhdale();benchmark();ranking_robustness();scorecard();fofc();castro_nyx();selfconv();refcheck();nodes_per_gpu()
    decay_reference_sensitivity()
    cost_target_sensitivity()
    problem_family_scorecard()
    athenak_fofc_results()
    refinement_loop_results()
    athenak_startup_trace()
    explicit_dissipation_pilot()
    shared_decay_pilot()
    amrvac_reference_checks()
    riemann_wave_family_checks()
    for f in (courant_measured, courant_effects, enzo_castro_pilot, phantom_projection, fp32_floor_courant, hlle_reference, athenak_decay_factorial, isothermal_decay, cost_model_check, compensated_update, accuracy_time_numbers, added_tests_numbers):f()
    lines = ["% Written by scripts/manuscript_numbers.py from the records; do not edit by hand."]
    for name, value, comment in M:
        lines.append(f"\\newcommand{{\\{name}}}{{{value}}}" + (f"  % {comment}" if comment else ""))
    OUT.parent.mkdir(parents=True, exist_ok=True);OUT.write_text("\n".join(lines) + "\n")
    print(f"{len(M)} numbers -> {OUT}")


if __name__ == "__main__":
    main()
