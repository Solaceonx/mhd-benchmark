"""Read the results of the comprehensive sweep (sherlock_sweep) on this machine.

The results live on Sherlock under $SCRATCH/mhd-results-sweep, one directory per run:

    <run>/data/input.toml                 the test's config
    <run>/data/<method>_r<repeat>/        one *part*: run.toml, diagnostics.csv, spectra.csv (3D tests),
                                          dense_diagnostics.csv (timestep-jump runs), state_###.bin (kept frames),
                                          slice_###.bin (3D tests: the z midplane), ref_N<m>_###.bin (references)

The files this module's WANTED table names are copied, with the same paths, to sweep_results/ here by
scripts/sweep_fetch.py; everything below reads from there. Which runs exist is taken from the plan in the bundle
(sherlock_sweep/codes/plan.py) and from the newest status export under progress/sweep_status/ (scripts/sweep_status.py).

Binary files are little-endian Float32 in Fortran order: (n, n, 9) for planar tests and slices, fields
rho, mx, my, mz, E, Bx, By, Bz, psi (psi is zero for codes without divergence cleaning).
"""
import functools
import importlib.util
import json
import os
import re
import sys
import tomllib
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BUNDLE = ROOT/"sherlock_sweep"
SITE = Path(os.environ.get("MHD_SITE", ROOT/"progress"))                        # override: tests of this tooling
RESULTS = Path(os.environ.get("MHD_SWEEP_RESULTS", ROOT/"sweep_results"))     # override: tests of this tooling
REMOTE = "/scratch/users/lyxia/mhd-results-sweep"
sys.path.insert(0, str(BUNDLE/"codes"))
sys.path.insert(0, str(ROOT/"scripts"))
import plan  # noqa: E402
import sweep_status  # noqa: E402

GPU_METHODS = ("glm", "glm_hll16", "glm_hlld", "glm_ppm", "glm_constch", "ct")
EXTERNAL = ("athenak_matched", "athenak_best", "ramses_matched", "ramses_best", "athenapp_matched", "athenapp_best")
REFERENCES = ("athenak_reference", "athenapp_reference")
METHODS = GPU_METHODS + EXTERNAL
# AREPO (sherlock_arepo/): run after the sweep, outside its plan and its status export, on the planar tests at seed
# 42. Its runs are known here by the labels below (the names of its part directories); their state is read from the
# fetched run.toml files. They are not in METHODS, so the pages built from the plan do not change.
AREPO = ("arepo_moving", "arepo_static")
AREPO_TESTS = ("entropy", "alfven", "alfven_oblique", "uniform", "field_loop", "field_loop_novz", "brio_wu", "brio_wu_rotated",
               "orszag_tang", "rotor", "current_sheet", "blast_2d_b0", "blast_2d_b50", "blast_2d_b100", "kh_uniform", "kh_localized", "gem")
# GIZMO (sherlock_gizmo/): the same, after the sweep on the same planar tests at seed 42, meshless finite mass only.
GIZMO = ("gizmo_mfm",)
GIZMO_TESTS = AREPO_TESTS
AFTER = (("arepo", AREPO, AREPO_TESTS), ("gizmo", GIZMO, GIZMO_TESTS))      # (code, labels, tests) run after the sweep
# The fixed kernels of the sweep-fixes branch (sherlock_fixes/README.md, "The full rerun"): every sweep test at every
# grid and seed, one directory per kernel, fetched into fix_results/ (git-ignored). Each is set beside the original it
# fixes (FIXES); like AREPO they are outside the plan, so a page shows them only when it asks (labels(fixed=True)).
FIXES = {"glm_fix_hll16": "glm_hll16", "glm_fct16": "glm_hll16", "glm_fix_hlld": "glm_hlld", "glm_fix_ppm": "glm_ppm",
         "ct_fix": "ct"}
FIXED = tuple(FIXES)
RERUN = Path(os.environ.get("MHD_RERUN_RESULTS", ROOT/"fix_results"/"mhd-results-rerun"))
# The order x solver study (sherlock_order/README.md): with the set-ups above, every pair of reconstruction (PLM, PPM)
# and Riemann solver (HLL-family, HLLD) at one integrator in the codes that can change them one at a time, on the
# work-precision tests at seed 42; fetched into order_results/ (git-ignored), in the rerun's layout. Outside the plan.
ORDER_GLM = ("glm_fix_hll32", "glm_fix_ppm32", "glm_fix_ppm_hlld")
ORDER = ORDER_GLM + ("athenak_plm_hlle_rk3", "athenak_ppm_hlle", "athenak_plm_hlld",
                     "athenapp_plm_hlle_rk3", "athenapp_ppm_hlle", "athenapp_plm_hlld")
ORDER_RESULTS = Path(os.environ.get("MHD_ORDER_RESULTS", ROOT/"order_results"/"mhd-results-order"))
# Five more codes (sherlock_newcodes/README.md): every sweep test at every grid and seed, run after the sweep through its
# driver, one directory per run (<test>-<code>-<variant>-run-N<n>-s<seed>, part <code>_<variant>_r1), fetched into
# newcodes_results/ (git-ignored) by sherlock_newcodes/pack_for_mac.sh. Outside the plan.
NEWCODES = ("athenapk_matched", "athenapk_best", "cholla_plmc", "cholla_ppmc", "pluto_ct_matched", "pluto_ct_best",
            "pluto_glm_matched", "pluto_glm_best", "enzo_dedner", "enzo_ct", "phantom_sph", "castro_plm", "castro_ppm", "nyx_plm", "nyx_ppm")
NEWCODES_RESULTS = Path(os.environ.get("MHD_NEWCODES_RESULTS", ROOT/"newcodes_results"/"mhd-results-newcodes"))
# AthenaPK with its first-order flux correction, on the Mach 9 decay only (job 52854104, 2026-11-18): kept apart from
# NEWCODES (Sweep.fofc, not Sweep.newcodes) so that run counts and the site's pages are not changed by it
FOFC = ("athenapk_matched_fofc", "athenapk_best_fofc")
# AthenaK and AthenaPK in single precision (2026-11-12/16, arrays 52527090/100): every test, in NEWCODES_RESULTS; read as the
# new codes' records (Sweep.newcodes), in the tables and the benchmark only (not in the test figures' panels)
GPU_F32 = ("athenakf32_matched", "athenakf32_best", "athenapkf32_matched", "athenapkf32_best")
# The second referee round (2026-12-06, sherlock_newcodes/referee2.sh): each code at its own Courant number, Castro and
# Phantom as shipped, Enzo's CT electric field x reconstruction and Dedner with HLLD, AthenaPK PPM with flux correction on
# the whole suite, the fp32 floor at two Courant numbers, AthenaK's reconstruction x solver on the Mach 9 decay with flux
# correction. Fetched into newcodes_results/mhd-results-referee2 (Sweep.referee2; not in self.rows). label -> (the set-up it
# varies, what changes): the cost model takes the base set-up's cell-update rate for a change of Courant number only.
REFEREE2_BASE = {
    "athenak_matched_own": ("athenak_matched", "Courant 0.4"), "athenak_best_own": ("athenak_best", "Courant 0.4"),
    "athenapp_matched_own": ("athenapp_matched", "Courant 0.4"), "athenapp_best_own": ("athenapp_best", "Courant 0.4"),
    "pluto_ct_matched_own": ("pluto_ct_matched", "Courant 0.4"), "pluto_ct_best_own": ("pluto_ct_best", "Courant 0.4"),
    "pluto_glm_best_own": ("pluto_glm_best", "Courant 0.4"), "enzo_dedner_own": ("enzo_dedner", "Courant 0.4"),
    "enzo_ct2_own": ("enzo_ct", "Courant 0.4"), "nyx_plm_own": ("nyx_plm", "Courant 0.5"), "nyx_ppm_own": ("nyx_ppm", "Courant 0.5"),
    "castro_plm_ship": ("castro_plm", "as shipped: no flattening, Courant 0.8"),
    "enzo_dedner_hlld": ("enzo_dedner", "HLLD"), "enzo_ct_m1": ("enzo_ct", "electric field method 1"),
    "enzo_ct_m1_hancock": ("enzo_ct", "method 1, Hancock predictor"), "enzo_ct_m2_hancock": ("enzo_ct", "method 2, Hancock predictor"),
    "enzo_ct_m3_hancock": ("enzo_ct", "method 3, Hancock predictor"), "phantom_sph_proj": ("phantom_sph", "div B projection on"),
    "athenapkf32_best_cfl15": ("athenapkf32_best", "Courant 0.15"), "athenapkf32_best_cfl06": ("athenapkf32_best", "Courant 0.6"),
    "athenapk_best_fofc": ("athenapk_best", "flux correction"),
    "athenak_plm_hlle_rk3_fofc": ("athenak_plm_hlle_rk3", "flux correction"), "athenak_ppm4_hlle_rk3_fofc": ("athenak_ppm_hlle", "flux correction"),
    "athenak_plm_hlld_rk3_fofc": ("athenak_plm_hlld", "flux correction"), "athenak_best_fofc": ("athenak_best", "flux correction"),
    # 2026-12-08: the compensated update, Athena++ isothermal on the Mach 9 decay, Athena++ as shipped
    "athenapkf32_best_comp": ("athenapkf32_best", "compensated update"), "athenapp_matched_iso": ("athenapp_matched", "isothermal"),
    "athenapp_best_iso": ("athenapp_best", "isothermal"), "athenapp_ship": ("athenapp_plm_hlld", "as shipped: VL2, Courant 0.4"),
}
REFEREE2 = tuple(REFEREE2_BASE)
RANKED_EXTRA = ("athenapk_best_fofc",)        # of REFEREE2, in the main time-to-accuracy ranking (build_benchmark.setups)
COURANT_OWN = tuple(m for m, (b, what) in REFEREE2_BASE.items() if what.startswith("Courant") and not m.startswith("athenapkf32")) + ("castro_plm_ship",)
REFEREE2_RESULTS = Path(os.environ.get("MHD_REFEREE2_RESULTS", ROOT/"newcodes_results"/"mhd-results-referee2"))
NEWCODE_CLOCKS = {}            # (run directory, part) -> (seconds, timer): each code's own clock (sherlock_newcodes/code_clocks.py)
if (NEWCODES_RESULTS.parent/"code_clocks.tsv").is_file():
    for _line in (NEWCODES_RESULTS.parent/"code_clocks.tsv").read_text().splitlines():
        _d, _p, _s, _t = _line.split("\t");NEWCODE_CLOCKS[(_d, _p)] = (float(_s), _t)
# RAMSES II, the official code (github ramses-organisation/ramses2, develop 04abdd9; sherlock_miniramses/README.md): every
# run classic RAMSES has in the sweep, three set-ups (HLL, HLLD, UCT-HLLD) each in double and single precision, one H100
# each, planar tests on N^3 cells (its GPU path is 3D only); the sweep's layout and records, fetched into ramses2_results/
# (git-ignored) by sherlock_miniramses/tools/pack_for_mac.sh. Outside the plan. They replace (2026-11-14, lyxia) the
# earlier runs of E. Moseley's mini-ramses-ism (miniramses_results/, no longer read).
RAMSES2 = ("ramses2_matched", "ramses2_best", "ramses2_uct", "ramses2f32_matched", "ramses2f32_best", "ramses2f32_uct")
RAMSES2_F32 = RAMSES2[3:]
RAMSES2_RESULTS = Path(os.environ.get("MHD_RAMSES2_RESULTS", ROOT/"ramses2_results"))
_spec = importlib.util.spec_from_file_location("newcode_tasks", ROOT/"sherlock_newcodes"/"tasks.py")
NEWCODE_TASKS = importlib.util.module_from_spec(_spec);_spec.loader.exec_module(NEWCODE_TASKS)      # their planned runs
FIELDS = ("rho", "mx", "my", "mz", "E", "Bx", "By", "Bz", "psi")
# GIZMO's own clock per run: directory -> (steps, total seconds, ranks), from the last block of each run's output/cpu.txt:
#   ssh sherlock 'cd $SCRATCH/mhd-results-gizmo2; for f in */data/gizmo_mfm_r1/output/cpu.txt; do tail -n 80 "$f" | awk ...'
GIZMO_TIMES = {}
if (RESULTS/"gizmo_cpu_totals.tsv").is_file():
    for _line in (RESULTS/"gizmo_cpu_totals.tsv").read_text().splitlines():
        _d, _s, _t, _c = _line.split("\t");GIZMO_TIMES[_d] = (int(_s), float(_t), int(_c))
# A code's own stop in a record's error text (Cholla's div B limit, gPLUTO's QuitPLUTO, Phantom's and Enzo's fatal errors)
STOP_TEXT = re.compile(r"The magnetic divergence|QuitPLUTO|FATAL ERROR|ENZO ERROR|ERROR_MESSAGE|does not fit|Nonphysical|Memory Sturated")

# The binary files the paper figures read, per test: frames of the full state for every method (STATE: {grid: frames},
# "end" = the last output), the same for the z-midplane slices of 3D tests (SLICE), and the grids at which the
# references' block averages are read (REF: the frames are those of STATE). The initial frame is taken from one
# method only (FIRST), since every code starts from the same data. Text files (run.toml, the CSVs) are read for
# every part of every test.
WANTED = {
    "kh_uniform": dict(state={64: ["end"], 128: ["end"], 256: ["end"], 512: ["end"]}, first=(64, 128, 256, 512),
                       ref=(64, 128, 256, 512)),
    "kh_localized": dict(state={64: ["end"], 128: [12, "end"], 256: [12, "end"], 512: ["end"]}, first=(64, 128, 256, 512),
                         ref=(64, 128, 256, 512)),
    "kh_localized_dtjump": dict(state={128: [30, 31, "end"], 256: ["end"], 512: ["end"]}),
    "field_loop": dict(state={32: ["end"], 64: [2, 10, "end"], 128: ["end"], 256: ["end"]}, first=(32, 64, 128, 256)),
    "field_loop_novz": dict(state={32: ["end"], 64: [2, 10, "end"], 128: ["end"], 256: ["end"]}, first=(32, 64, 128, 256)),
    "field_loop_3d": dict(slice={32: [0, 2, 4, 6, 8, 10], 64: [0, 2, 4, 6, 8, 10], 128: [0, 2, 4, 6, 8, 10], 256: [0, 10]}),
    "current_sheet": dict(state={256: [4, 8, 12, 16, "end"]}, first=(256,), ref=(256,)),
    "alfven": dict(state={32: ["end"], 64: ["end"], 128: ["end"]}, first=(32, 64, 128)),
    "alfven_oblique": dict(state={32: ["end"], 64: ["end"], 128: ["end"]}, first=(32, 64, 128)),
    "brio_wu": dict(state={256: ["end"]}, ref=(256,)),
    "brio_wu_rotated": dict(state={128: ["end"], 256: ["end"]}, first=(256,), ref=(128, 256)),
    "blast_2d_b50": dict(state={256: ["end"]}, ref=(256,)),
    "blast_2d_b100": dict(state={256: ["end"]}, ref=(256,)),
    "blast_3d_b50": dict(slice={256: ["end"]}),
    "blast_3d_b100": dict(slice={256: ["end"]}),
    "decay_supersonic": dict(slice={256: ["end"]}),
    "gem": dict(state={256: ["end"]}, ref=(256,)),
}
FIRST_FROM = "ct"         # the initial frame is read from this method's run


def reached_end(meta, t_end):
    """A run that reached its end time and is recorded as failed only because an intermediate output was not written
    (AthenaK PPM4/HLLE on GEM skips t = 1.40625; Castro, one early output): it finished by the paper's definition (end
    time, finite state). Before 2026-12-06 these four runs counted as failed."""
    import re as _re
    if not meta or meta.get("status") != "failed":return False
    m = _re.match(r"exit code 0; missing output times \[([^\]]*)\]", str(meta.get("error", "")))
    if not m or not m.group(1).strip():return False
    missing = [float(x) for x in m.group(1).split(",")]
    return float(meta.get("time_reached", 0.0)) >= float(t_end)*(1 - 1e-6) and max(missing) < float(t_end)*(1 - 1e-6)


def read_csv(path):
    """{column: float array} of a diagnostics/spectra CSV (true/false -> 1/0); None if there are no rows."""
    lines = Path(path).read_text().splitlines()
    if len(lines) < 2:return None
    names = lines[0].split(",");conv = {"true": 1.0, "false": 0.0}
    rows = []
    for line in lines[1:]:
        cells = line.split(",")
        if len(cells) != len(names):continue          # a torn last line of a run that was stopped
        rows.append([conv[c] if c in conv else float(c) for c in cells])
    if not rows:return None
    a = np.array(rows, dtype=float)
    return {name: a[:, i] for i, name in enumerate(names)}


# Tests whose configs exist (sherlock_sweep/configs, for the Sherlock runs) but whose results are not yet fetched and wired
# in: kept out of the plan, the pages and the paper's counts until then (2026-12-14, sherlock_moretests/README.md)
PENDING_TESTS = ("toth", "fast_wave", "slow_wave",
                 "fadeev")          # until its campaign is complete (35 of 168 runs on 2026-12-19): not in any count yet


class Sweep:
    """The plan, the status and the fetched results."""

    def __init__(self, results=RESULTS):
        self.results = Path(results)
        self.runs = [r for r in plan.all_runs() if r["test"] not in PENDING_TESTS]
        self.configs = {p.stem: plan.load(p) for p in plan.config_paths() if p.stem not in PENDING_TESTS}
        self.by = {}                                   # (test, label, n, seed) -> run of the plan
        for r in self.runs:
            for label in (r["extra"].split(",") if r["code"] == "gpu" else [sweep_status.label_of(r)]):
                self.by[(r["test"], label, r["n"], r["seed"])] = r
        caps = {name: int(c.get("max_steps_per_n", 0)) for name, c in self.configs.items()}
        self.status = sweep_status.load(SITE, self.runs, caps)
        self.rows = {(x["test"], x["label"], x["n"], x["seed"]): x for x in (self.status or {}).get("rows", [])}
        self.export = None
        if self.status and self.status.get("source") == "export":
            data = json.loads((SITE/"sweep_status"/self.status["file"]).read_text())
            self.export = {r["key"]: {p["part"]: p for p in r.get("parts", [])} for r in data["runs"]}
        self.arepo, self.gizmo = {}, {}                # (test, label, n, 42) -> status row, from the fetched records
        for code, codelabels, tests in AFTER:
            for test in tests:
                c = self.configs.get(test)
                if c is None:continue
                for label in codelabels:
                    variant = label.split("_")[1]
                    for n in c["grids"]:
                        key = (test, label, int(n), 42);d = f"{test}-{code}-{variant}-run-N{n}-s42"
                        self.by[key] = dict(test=test, code=code, variant=variant, mode="run", n=int(n), seed=42, extra="", dir=d, key=d)
                        m = self.meta(*key);row = dict(test=test, n=int(n), seed=42, label=label, frac=None, state="open")
                        if m is not None:
                            row["state"] = "done" if m.get("status") == "complete" else "stopped"
                            if row["state"] == "stopped":
                                reached = float(m.get("arepo_stopped_at_time", m.get("time_reached", 0.0)));t_end = float(c["t_end"])
                                row["frac"] = min(1.0, reached/t_end) if t_end else None;row["reached"] = reached
                                lines = m.get("error", "").splitlines()      # GIZMO: the step limit, else the first line
                                row["note"] = m.get("arepo_stopped", "") if code == "arepo" else \
                                    next((l for l in lines if l.startswith("Step limit")), lines[0] if lines else "")
                        getattr(self, code)[key] = row;self.rows[key] = row
        self.fixed, self.order, self.newcodes, self.ramses2, self.fofc, self.referee2 = {}, {}, {}, {}, {}, {}      # (test, label, n, seed) -> status row, from the fetched records
        # (REFEREE2 before FOFC: athenapk_best_fofc's Mach 9 decay rows stay those of the earlier job)
        for root, known, code in ((RERUN, FIXES, "fixed"), (ORDER_RESULTS, ORDER, "order"), (NEWCODES_RESULTS, NEWCODES + GPU_F32, "newcodes"),
                                  (RAMSES2_RESULTS, RAMSES2, "ramses2"), (REFEREE2_RESULTS, REFEREE2 + GPU_F32, "referee2"), (NEWCODES_RESULTS, FOFC, "fofc")):
            for d in sorted(root.glob("*-N*-s*")) if root.is_dir() else ():
                m = re.fullmatch(r"(.+)-N(\d+)-s(\d+)-(\w+)", d.name)
                if code in ("newcodes", "ramses2", "fofc", "referee2"):   # <test>-<code>-<variant>-run-N<n>-s<seed>
                    m = re.fullmatch(r"(.+)-([a-z][a-z0-9]*)-(\w+)-run-N(\d+)-s(\d+)", d.name)
                    m = m and (None, m[1], m[4], m[5], f"{m[2]}_{m[3]}")
                if not m or m[4] not in known or m[1] not in self.configs:continue
                test, n, seed, label = m[1], int(m[2]), int(m[3]), m[4];key = (test, label, n, seed)
                # dir is absolute: self.results/dir is then the rerun's directory
                if code == "referee2" and key in self.by:                # a new path for a key read before (fp32 runs again)
                    for f in (Sweep.meta, Sweep.diag, Sweep.finite_rows):f.cache_clear()
                self.by[key] = dict(test=test, code=code, variant=label, mode="run", n=n, seed=seed, extra=label, dir=str(d), key=d.name)
                meta = self.meta(*key);row = dict(test=test, n=n, seed=seed, label=label, frac=None, state="open")
                if meta is not None:
                    t_end = float(self.configs[test]["t_end"])
                    row["state"] = "done" if meta.get("status") == "complete" or reached_end(meta, t_end) else "stopped"
                    bad = self.went_bad(*key);grew = self.blew_up(*key)
                    if row["state"] == "done" and bad is not None:          # as sweep_status.mark_nonfinite does for the sweep
                        row.update(state="stopped", reached=bad, note=f"state not finite after t = {bad:g}; recorded as complete")
                    elif row["state"] == "done" and grew is not None:
                        row.update(state="stopped", reached=grew, note=f"field energy above 10 times AthenaK's after t = {grew:.3g}: ran to the end, not a result")
                    elif row["state"] == "stopped":
                        lines = meta.get("error", "").split("\n")      # the code's own stop message when there is one, else the first line
                        row["reached"] = float(meta.get("time_reached", 0.0));row["note"] = next((l.strip() for l in lines if STOP_TEXT.search(l)), lines[0])
                    if row["state"] == "stopped" and code == "ramses2":row.update(self.ramses2_stop(d, label, row))
                    if row["state"] == "stopped":row["frac"] = min(1.0, row["reached"]/t_end) if t_end else None
                getattr(self, code)[key] = row
                if code not in ("fofc", "referee2"):self.rows[key] = row          # self.rows: every table at once (FOFC, REFEREE2 kept out of it)
        # A run read first from NEWCODES_RESULTS (no record: the fp32 runs of November that stopped) and then found in
        # REFEREE2_RESULTS has a new path: drop what the cached readers hold for the old one
        for f in (Sweep.meta, Sweep.diag, Sweep.finite_rows):f.cache_clear()
        # The new codes' planned runs with no fetched record: not finished (their plan is the task lists production.sh submits)
        for code in NEWCODE_TASKS.VARIANTS:
            for variant, test, seed, grids, _ in NEWCODE_TASKS.runs(code):
                for n in grids:
                    label = f"{code}_{variant}";key = (test, label, n, seed)
                    if key in self.newcodes or key in self.referee2 or test not in self.configs:continue      # (referee2: fp32 runs done again)
                    d = NEWCODES_RESULTS/f"{test}-{code}-{variant}-run-N{n}-s{seed}"
                    self.by[key] = dict(test=test, code="newcodes", variant=label, mode="run", n=n, seed=seed, extra=label, dir=str(d), key=d.name)
                    self.newcodes[key] = self.rows[key] = dict(test=test, n=n, seed=seed, label=label, frac=None, state="open")
        # The three added tests (PENDING_TESTS: sherlock_moretests, every run fetched 2026-12-15), in the robustness counts
        # since 2026-12-17 (lyxia). Their plan: every set-up of added_tests.setups() at 32^2-512^2, seed 42. The rows say
        # only whether a run finished (complete, every output finite); their data are read through added_tests.py.
        import added_tests as A
        self.moretests = {}
        for code, variant, label in A.setups():
            for test in A.TESTS:
                for n in A.GRIDS:
                    d, r = A.record(code, variant, test, n, completion_only=True);row = dict(test=test, n=n, seed=42, label=label, frac=None, state="open")
                    if r is not None:
                        diag = read_csv(d/"diagnostics.csv") if (d/"diagnostics.csv").is_file() else None
                        finite = diag is not None and ("finite" not in diag or bool(np.all(diag["finite"] > 0)))
                        row["state"] = "done" if r.get("status") == "complete" and finite else "stopped"
                    self.moretests[(test, label, n, 42)] = self.rows[(test, label, n, 42)] = row

    @staticmethod
    def ramses2_stop(d, label, row):
        """RAMSES II ends at its step limit (nstepmax in the namelist: the sweep's cap) without a message of its own: the
        driver then records only the outputs it missed. Its log's last step line gives the time and step it reached."""
        part = d/"data"/f"{label}_r1";nml = part/"abel.nml";log = part/"miniramses.log"
        cap = re.search(r"nstepmax=(\d+)", nml.read_text()) if nml.is_file() else None
        last = re.findall(r"Fine step=\s*(\d+) t=\s*(\S+) dt=\s*(\S+)", log.read_text(errors="replace")) if log.is_file() else []
        if not cap or not last or int(cap[1]) - 1 - int(last[-1][0]) > 1000:return {}
        step, t, dt = int(last[-1][0]), float(last[-1][1]), float(last[-1][2])
        return dict(reached=max(row.get("reached", 0.0), t),
                    note=f"Step limit ({int(cap[1]) - 1:,} steps, the sweep's cap) near t = {t:.3g}: its time step had fallen to {dt:.1e}")

    # ---- the plan ----
    def frames(self, test):
        return int(self.configs[test]["frames"])

    def times(self, test):
        c = self.configs[test];return np.linspace(0.0, float(c["t_end"]), int(c["frames"]))

    def kept_frames(self, test, n):
        """Frames whose full state a repeat-1 run keeps."""
        c = self.configs[test]
        return list(c.get("snapshot_frames_by_grid", {}).get(str(n), c.get("snapshot_frames", range(int(c["frames"])))))

    def slice_frames(self, test):
        c = self.configs[test];sf = c.get("slice_frames", [])
        return list(range(int(c["frames"]))) if sf == "all" else list(sf)

    def grids(self, test, label):
        return sorted({n for (t, l, n, s) in self.by if t == test and l == label})

    def seeds(self, test):
        return list(self.configs.get(test, {}).get("seeds", [42]))     # the added tests (PENDING_TESTS) have seed 42 only

    def labels(self, test, references=False, fixed=False):
        """Methods planned for a test, in display order; fixed: with the rerun's fixed kernels (after the originals)."""
        have = {l for (t, l, n, s) in self.by if t == test}
        return [m for m in GPU_METHODS + (FIXED if fixed else ()) + EXTERNAL + (REFERENCES if references else ()) if m in have]

    def after(self, test):
        """The labels run after the sweep (AREPO, GIZMO) that have runs of a test, in display order."""
        return [l for code, labels, tests in AFTER if test in tests for l in labels if self.grids(test, l)]

    def reference_n(self, test, label):
        g = self.grids(test, label);return g[0] if g else None

    # ---- paths ----
    def part(self, test, label, n, seed=42, rep=1):
        """Relative path of a part's directory, or None when the plan has no such run."""
        r = self.by.get((test, label, n, seed))
        return None if r is None else f'{r["dir"]}/data/{label}_r{rep}'

    def path(self, test, label, n, name, seed=42, rep=1):
        p = self.part(test, label, n, seed, rep)
        return None if p is None else self.results/p/name

    def has(self, test, label, n, name, seed=42):
        p = self.path(test, label, n, name, seed)
        return p is not None and p.is_file() and p.stat().st_size > 0

    # ---- status ----
    def state_of(self, test, label, n, seed=42):
        """done / stopped / redo / open / skipped / unknown, or None when not planned."""
        row = self.rows.get((test, label, n, seed))
        return row["state"] if row else None

    def recorded(self, test, label, n, seed=42, rep=1):
        """The export's record of a part (status, reached, frames, steps, ...), or None."""
        r = self.by.get((test, label, n, seed))
        if r is not None and r["code"] in ("arepo", "gizmo", "fixed", "order", "newcodes", "ramses2"):          # not in the export: from the fetched record
            m = self.meta(test, label, n, seed, rep);row = self.rows.get((test, label, n, seed), {})
            return None if m is None else dict(part=f"{label}_r{rep}", status=m.get("status"), frames=len(m.get("frames", [])),
                                               reached=row.get("reached", m.get("time_reached")), steps=m.get("steps"))
        if r is None or self.export is None:return None
        return self.export.get(r["key"], {}).get(f"{label}_r{rep}")

    # ---- data ----
    @functools.lru_cache(maxsize=None)
    def meta(self, test, label, n, seed=42, rep=1):
        p = self.path(test, label, n, "run.toml", seed, rep)
        m = tomllib.loads(p.read_text()) if p is not None and p.is_file() else None
        if m is None:return None
        # GIZMO's records were written by the job that converted its kept snapshots, with that job's clock (about 1 µs): the
        # run's time is GIZMO's own (output/cpu.txt, last "total", collected into gizmo_cpu_totals.tsv), on its ranks
        if label == "gizmo_mfm" and (t := GIZMO_TIMES.get(f"{test}-gizmo-mfm-run-N{n}-s{seed}")):
            m.update(solve_seconds=t[1], wall_seconds=t[1], ranks=t[2], timing_valid=True,
                     million_cell_steps_per_second=t[0]*n**(2 if m.get("planar", True) else 3)/t[1]/1e6,
                     timing_scope="GIZMO's own cpu.txt total (evolution and its output); all ranks")
        if label == "phantom_sph":m.setdefault("ranks", 32)        # one task of 32 OpenMP threads (sherlock_newcodes/production.sh)
        # The five new codes' records before 2026-11-03 hold srun's wall time, start-up included (up to 20 times the run on
        # small grids): their own clock instead (sherlock_newcodes/code_clocks.py -> newcodes_results/code_clocks.tsv)
        if label in NEWCODES and not m.get("code_timer") and (c := NEWCODE_CLOCKS.get((Path(self.by[(test, label, n, seed)]["dir"]).name, f"{label}_r{rep}"))):
            cells = n**(3 if m.get("geometry") == "cube" else 2)
            m.update(solve_seconds=c[0], code_seconds=c[0], code_timer=c[1], million_cell_steps_per_second=cells*m.get("steps", 0)/c[0]/1e6 if c[0] > 0 else None,
                     timing_scope=f"Code-reported: {c[1]}; wall_seconds includes startup")
        return m

    @functools.lru_cache(maxsize=None)
    def diag(self, test, label, n, seed=42, name="diagnostics.csv"):
        p = self.path(test, label, n, name, seed)
        return read_csv(p) if p is not None and p.is_file() and p.stat().st_size > 0 else None

    @functools.lru_cache(maxsize=None)
    def finite_rows(self, test, label, n, seed=42):
        """How many leading outputs of a part are finite (its energies are numbers and its state is flagged finite), or
        None without diagnostics. A code that keeps running after its state turned to NaN is recorded as complete."""
        d = self.diag(test, label, n, seed)
        if d is None:return None
        ok = np.ones(len(d["time"]), dtype=bool)
        for c in ("mass", "energy", "kinetic", "magnetic", "thermal"):
            if c in d:ok &= np.isfinite(d[c])
        if "finite" in d:ok &= d["finite"] != 0
        return len(ok) if ok.all() else int(np.argmin(ok))

    def went_bad(self, test, label, n, seed=42):
        """Time of the last finite output of a part whose later outputs are not finite; None when all are finite."""
        k = self.finite_rows(test, label, n, seed)
        if k is None:return None
        t = self.diag(test, label, n, seed)["time"]
        return None if k == len(t) else float(t[k - 1]) if k else 0.0

    def blew_up(self, test, label, n, seed=42, factor=10.0):
        """Time from which a finished run's magnetic energy stays above `factor` times that of AthenaK
        PLM/HLLE on the same grid and seed; None when it does not (or there is no such AthenaK run). Of the original and
        fixed kernels only the fixed PPM kernel at 512^2 trips it, on the field loop and the confined-field
        Kelvin-Helmholtz test (the original stopped on both): energies 92 and 156 times AthenaK's at the end."""
        d = self.diag(test, label, n, seed);a = self.diag(test, "athenak_matched", n, seed)
        if d is None or a is None or self.state_of(test, "athenak_matched", n, seed) != "done":return None
        # Field energy only (lyxia, 2026-12-17): with the kinetic energy too it failed 14 sound runs on the current sheet
        # (and one GEM run) whose flow AthenaK PLM/HLLE had all but damped by the end time (kinetic 11-29 times AthenaK's,
        # magnetic within 7 %, total energy conserved to 1e-8); the runaways it is for have field energy 20-900,000 times.
        ref = np.interp(d["time"], a["time"], a["magnetic"])
        over = (ref > 0) & (d["magnetic"] > factor*ref)
        if not over[-1]:return None
        k = len(over) - int(np.argmin(over[::-1])) if not over.all() else 0
        return float(d["time"][k])

    def nonfinite_parts(self):
        """{(test, label, n, seed): time of the last finite output} for every fetched repeat-1 part that has outputs
        which are not finite. Such a run can be recorded as complete: the code kept stepping on NaN."""
        out = {}
        for key in self.by:
            t = self.went_bad(*key)
            if t is not None:out[key] = t
        return out

    def dense(self, test, label, n, seed=42):
        return self.diag(test, label, n, seed, "dense_diagnostics.csv")

    @functools.lru_cache(maxsize=None)
    def spectra(self, test, label, n, seed=42):
        """{frame: {column: array over k}} or None."""
        d = self.diag(test, label, n, seed, "spectra.csv")
        if d is None:return None
        out = {}
        for f in np.unique(d["frame"]):
            m = d["frame"] == f;out[int(f)] = {k: v[m] for k, v in d.items()}
        return out

    def frame_file(self, test, label, n, frame, seed=42, kind="state"):
        """Path of a kept binary frame; frame may be "end". kind: state, slice."""
        f = self.frames(test) - 1 if frame == "end" else int(frame)
        return self.path(test, label, n, f"{kind}_{f:03d}.bin", seed)

    def field(self, test, label, n, frame, seed=42, kind="state"):
        """(n, n, 9) array indexed [ix, iy, field], or None when the file is not here."""
        p = self.frame_file(test, label, n, frame, seed, kind)
        if p is None or not p.is_file() or p.stat().st_size != n*n*9*4:return None
        u = np.fromfile(p, dtype="<f4").reshape((n, n, 9), order="F")
        return u if np.isfinite(u).all() else None           # a state with NaN or Inf is not a result

    def ref_field(self, test, label, m, frame, seed=42):
        """A reference run's block average at grid m: (m, m, 9), or None."""
        big = self.reference_n(test, label)
        if big is None:return None
        f = self.frames(test) - 1 if frame == "end" else int(frame)
        p = self.path(test, label, big, f"ref_N{m}_{f:03d}.bin", seed)
        if p is None or not p.is_file():return None
        size = p.stat().st_size
        if size == m*m*9*4:return np.fromfile(p, dtype="<f4").reshape((m, m, 9), order="F")
        if size == m**3*9*4:return np.fromfile(p, dtype="<f4").reshape((m, m, m, 9), order="F")
        return None

    # ---- what to copy from Sherlock ----
    def wanted(self):
        """[(relative path, bytes or None, known_absent)] of every file the figures and the site read.

        known_absent: the status export shows the file cannot exist (the part did not get that far). Parts the
        export does not list (still running or waiting when it was written) are asked for anyway."""
        out, seen = [], set()

        def add(path, size=None, absent=False):
            if path not in seen:seen.add(path);out.append((path, size, absent))
        for r in self.runs:
            labels = r["extra"].split(",") if r["code"] == "gpu" else [sweep_status.label_of(r)]
            test, n, seed = r["test"], r["n"], r["seed"];base = f'{r["dir"]}/data';c = self.configs[test]
            parts = (self.export or {}).get(r["key"]) if self.export is not None else None
            add(f"{base}/input.toml")
            repeats = int(c.get("repeats_by_grid", {}).get(str(n), c.get("repeats", 1))) if r["mode"] == "run" else 1
            spec = WANTED.get(test, {});last = int(c["frames"]) - 1;planar = plan.planar(c)
            for label in labels:
                for rep in range(1, repeats + 1):
                    rec = None if parts is None else parts.get(f"{label}_r{rep}")
                    gone = parts is not None and bool(parts) and rec is None and rep > 1 and f"{label}_r1" in parts \
                        and parts[f"{label}_r1"].get("status") == "failed"       # no timing repeats after a failed repeat 1
                    add(f"{base}/{label}_r{rep}/run.toml", None, gone)
                    add(f"{base}/{label}_r{rep}/diagnostics.csv", None, gone)
                    if rep == 1 and not planar and int(c.get("spectra_every", 0)) > 0:
                        add(f"{base}/{label}_r1/spectra.csv")
                    if rep == 1 and r["code"] == "gpu" and c.get("dt_jump"):
                        add(f"{base}/{label}_r1/dense_diagnostics.csv")
                rec = None if parts is None else parts.get(f"{label}_r1")
                got = None if rec is None else int(rec.get("frames") or 0)       # frames 0 .. got-1 were written
                frame_no = lambda f: last if f == "end" else int(f)
                if r["mode"] == "reference":
                    frames = sorted({frame_no(f) for fs in spec.get("state", {}).values() for f in fs} | ({0} if spec.get("first") else set()))
                    for m in spec.get("ref", ()):
                        if n % m or m >= n:continue
                        for f in frames:
                            add(f"{base}/{label}_r1/ref_N{m}_{f:03d}.bin", m*m*9*4, got is not None and f >= got)
                    continue
                kept = set(self.kept_frames(test, n))
                frames = [frame_no(f) for f in spec.get("state", {}).get(n, [])]
                if n in spec.get("first", ()) and label == (FIRST_FROM if FIRST_FROM in self.labels(test) else labels[0]):frames.append(0)
                for f in sorted(set(frames)):
                    if planar and f in kept:add(f"{base}/{label}_r1/state_{f:03d}.bin", n*n*9*4, got is not None and f >= got)
                sliced = set(self.slice_frames(test))
                for f in sorted({frame_no(f) for f in spec.get("slice", {}).get(n, [])}):
                    if not planar and f in sliced:add(f"{base}/{label}_r1/slice_{f:03d}.bin", n*n*9*4, got is not None and f >= got)
        return out
