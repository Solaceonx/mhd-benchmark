"""Build the task-by-task benchmark guide, profiles, and detailed matrices.

    python3 scripts/build_benchmark.py          -> progress/benchmark.html (after scripts/work_precision.py)

1. Time to a given accuracy: the time each set-up needs for its error at the end to fall to that of a standard second-order
   code (AthenaK PLM/HLLE/RK2) at 256^2, on one H100 or 128 CPU cores (work_precision.py: cost model and interpolation).
2. Order against resolution: the error's slope between the two finest grids a set-up finished.
3. Speed: each set-up's cell updates per second (the rate of the cost model in 1), beside its time to the accuracy.
The guide uses work_precision.json for costs, per-test data.json for fixed-grid endpoint errors, and
decay_k11.json for the Mach 9 checks. All of them are saved diagnostics.
"""
import html
import hashlib
import json
import math
import statistics
import sys
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import paper_common as pc  # noqa: E402
from work_precision import at_error  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT/"progress"
DATA = SITE/"media"/"analysis"/"work_precision.json"
DECAY = DATA.with_name("decay_k11.json")
PAGE = dict(id="benchmark", page="benchmark.html", kind="benchmark", number="00", title="Benchmark", nav="Benchmark", status="",
            document="", description="Compare MHD codes by problem, hardware, target error and grid size.", chips=[])
e = html.escape
# The jobs a reader picks a code for, and the tests that measure each (work_precision.TESTS)
# (fast_wave, slow_wave, toth: the three added tests, in since 2026-12-17, lyxia)
JOBS = (("Smooth waves", ("entropy", "alfven", "alfven_oblique", "fast_wave", "slow_wave")),
        ("Field transport", ("field_loop_novz", "field_loop_3d")),
        ("Shocks", ("brio_wu", "brio_wu_rotated", "toth", "blast_2d_b0", "blast_2d_b50")),
        ("Vortices and instabilities", ("orszag_tang", "rotor", "kh_uniform")),
        ("Reconnection", ("current_sheet", "gem")))
# Codes in the order of the rows: (family in paper_common.STYLE, name, where it runs, precision)
CODES = (("glm", "Abel et al., GLM kernels", "GPU", "fp32 state and arithmetic, optional fp16 tile storage"), ("ct", "Abel et al., CT prototype", "GPU", "Float32"),
         ("athenak", "AthenaK", "GPU", "fp64 and fp32"), ("athenapk", "AthenaPK", "GPU", "fp64 and fp32"), ("cholla", "Cholla", "GPU", "fp64"),
         ("pluto", "gPLUTO", "GPU", "fp64"), ("ramses2", "RAMSES II", "GPU", "fp64 and fp32"), ("castro", "Castro", "GPU", "fp64"), ("nyx", "Nyx (hydrodynamics)", "GPU", "fp64"), ("athenapp", "Athena++", "CPU", "fp64"), ("ramses", "RAMSES", "CPU", "fp64"),
         ("enzo", "Enzo", "CPU", "fp64"), ("arepo", "AREPO", "CPU", "fp64"), ("gizmo", "GIZMO", "CPU", "fp64"),
         ("mhdale", "MHD-ALE + our fixes", "CPU", "fp64"),
         ("phantom", "Phantom", "CPU", "fp64"))
TEST_LABELS = {
    "fast_wave": "Fast magnetosonic wave", "slow_wave": "Slow magnetosonic wave", "toth": "Tóth shock tube",
    "entropy": "Entropy wave", "alfven": "Aligned Alfvén wave", "alfven_oblique": "Oblique Alfvén wave",
    "field_loop_novz": "2D field-loop advection", "field_loop_3d": "3D field-loop advection",
    "brio_wu": "Brio–Wu shock tube", "brio_wu_rotated": "Rotated Brio–Wu shock tube",
    "blast_2d_b0": "Unmagnetized blast", "blast_2d_b50": "Magnetized blast (B = 50)",
    "orszag_tang": "Orszag–Tang vortex", "rotor": "Magnetic rotor", "kh_uniform": "Kelvin–Helmholtz shear",
    "current_sheet": "Planar current sheet", "gem": "GEM reconnection",
}
TARGETS = ("0.25", "1", "4")
CODE_GUIDE = {
    "glm": ("Use Float32 LLF when raw GPU throughput matters, or Float32 HLLD when you need sharper shocks and vortices.",
            "The half-precision flux paths can lose accuracy or overflow. Cleaning spread field into the initially field-free layer in our test.", "kh_localized"),
    "ct": ("Use the CT prototype to compare CT and GLM inside the same Julia code.",
           "It reached second order on waves. Field transport was costly, and the Mach 9 run stopped.", "alfven"),
    "athenak": ("Use PPM/HLLD for accurate GPU CT on shocks and vortices. With flux correction it retained the most small-scale magnetic activity in Mach 9 decay.",
                "The uncorrected Mach 9 setup stalled. AthenaPK reached the smooth-wave targets sooner.", "decay_supersonic"),
    "athenapk": ("Use PPM/HLLD for smooth waves. With flux correction it retained the most small-scale kinetic activity in Mach 9 decay.",
                 "The uncorrected Mach 9 setup produced invalid output. This is a GLM setup, so check magnetic divergence for your problem.", "alfven"),
    "cholla": ("Use PPMC for shock-dominated jobs like the unmagnetized blast or rotated Brio–Wu. It led both at the standard target.",
               "PPMC stopped at the magnetic-divergence check on strong-field blasts. PLMC finished, but the saved B = 50 states include negative reconstructed pressures.", "blast_2d_b50"),
    "pluto": ("Use parabolic GLM/HLLD for GPU field transport, or the CT build if your comparison requires face-centered fields.",
               "The high-order GLM and CT setups both stopped in Mach 9 decay. The linear setups finished.", "field_loop_3d"),
    "ramses2": ("Use fp32 HLLD for field transport and fp32 UCT-HLLD for shocks, vortices and reconnection at the tested target.",
                "AthenaPK was quicker on smooth waves. Use HLLD for Mach 9 here. The HLL variants hit the step limit.", "gem"),
    "castro": ("Use it when you need the AMReX CT workflow and can check the target problem first. Its PLM setup did best among its own tested setups on Kelvin–Helmholtz.",
               "Both setups stopped on the magnetized blasts, and the smooth Alfvén errors converged at first order.", "kh_uniform"),
    "nyx": ("Use it as a GPU hydrodynamic control. Both setups finished the four hydrodynamic tests they ran.",
            "These runs evolve no magnetic field. The results establish hydro performance only.", "blast_2d_b0"),
    "athenapp": ("Use PPM/HLLE for smooth waves or field transport on CPUs, PPM/HLLD for shocks and vortices, and PLM/HLLD for GEM.",
                 "For Mach 9, PLM/HLLE finished the sweep. In the controlled 64³ retry, PLM/HLLD finished and PPM/HLLD again produced nonfinite output.", "decay_supersonic"),
    "ramses": ("Use CPU HLLD for a RAMSES workflow or as an independent check on GPU field transport and vortices.",
               "It cost more to hit the targets than the leading CPU setups. HLL stalled on the small Mach 9 grids.", "orszag_tang"),
    "enzo": ("Use Dedner for an unmagnetized blast comparison, or CT when magnetic flux preservation matters. Dedner was competitive on the B = 0 blast.",
             "The tested CT setup had first-order Alfvén error. Some strong-field blasts stopped with nonfinite pressure.", "blast_2d_b0"),
    "arepo": ("Use moving mesh when field advection through the grid is the concern. It nearly matched the best modeled time on the 2D field loop.",
              "Some static-mesh runs exhausted the timestep hierarchy. The benchmark gives no general moving-mesh MHD speed advantage.", "field_loop_novz"),
    "gizmo": ("Use MFM when the meshless discretization is part of the experiment. The rerun finished almost all of its planar configurations.",
              "The stock 2D build resets the initial vertical velocity. We exclude both Alfvén waves, the uniform test and the loop with vertical motion from accuracy and cost. The 512² B = 100 blast hit the driver step cap.", "blast_2d_b100"),
    "mhdale": ("Consider it for magnetic advection and smooth shear. In the separate 256² uniform KH comparison, disabling artificial viscosity reduced mean magnetic error from 32.25% to 2.71% against AthenaK.",
               "The main ranking retains the fixed suite settings. We exclude runs with nonpositive internal energy from accuracy and cost. Disabling viscosity on smooth shear does not establish shock robustness.", "field_loop_novz"),
    "phantom": ("Use it when an SPH comparison is needed. It completed the rotor on finer grids and supplied a particle-method check on GEM.",
                "Its own checks stopped field loops and the coarsest rotor. The tested setups required much more time to reach the targets.", "gem"),
}


def test_page(t):
    if t in ("fast_wave","slow_wave","toth"):return "main-figures.html"
    return f'test-{t.replace("_", "-")}.html'


def name(m):
    return pc.plain(pc.STYLE[m][1])


def ratio_colour(r):
    """Sequential blue by how many times the fastest: 1x darkest, 100x and slower lightest (text stays readable)."""
    f = min(1.0, math.log10(r)/2.0)
    dark, light = (28, 92, 171), (232, 240, 251)
    c = tuple(round(d + (l - d)*f) for d, l in zip(dark, light))
    return f"rgb{c}", "#fff" if f < 0.45 else "#202a2a"


def order_colour(o):
    """Sequential green by the measured order: 0 lightest, 3 and above darkest."""
    f = max(0.0, min(1.0, o/3.0))
    dark, light = (14, 110, 88), (229, 244, 239)
    c = tuple(round(l + (d - l)*f) for d, l in zip(dark, light))
    return f"rgb{c}", "#fff" if f > 0.55 else "#202a2a"


def seconds(x):
    if x < 0.01:return f"{x*1e3:.2g} ms"
    if x < 1:return f"{x*1e3:.0f} ms"
    return f"{x:.3g} s" if x < 600 else f"{x/60:.0f} min"


def times(r):
    return f"{r:.2g}×" if r < 10 else f"{r:.0f}×"


def full_name(m):
    """With the authors for Abel et al.'s kernels, whose labels (GLM HLLD, ...) another code's could share."""
    return ("Abel et al. " if pc.STYLE[m][0] in ("glm", "ct") else "") + name(m)


def precision(m):
    """The arithmetic of a set-up (CODES gives it per code): The Julia half-precision path uses fp16 tile storage."""
    if "f32" in m.split("_")[0]:return "Float32"          # RAMSES II in single precision
    if pc.STYLE[m][0] not in ("glm", "ct"):return "fp64"
    return "fp32, fp16 tiles" if m.endswith("16") else "Float32"


def speed(rows, tests, m):
    """(cell updates per second, where measured): one H100, or 128 cores at the speed per core of a CPU code (perfect
    scaling, as the cost model). The rate is the set-up's largest 3D run (work_precision.full_rate), the same on every
    test; set-ups with no 3D run (AREPO, GIZMO) have each test's largest grid: their median over the tests."""
    x = [rows[t]["methods"][m] for t in tests if m in rows[t]["methods"]]
    if not x:return None
    cores = 128 if x[0]["cpu"] else 1
    if "³" in x[0]["rate_from"]:return x[0]["rate"]*cores, x[0]["rate_from"], x[0]["cpu"]
    return statistics.median(r["rate"] for r in x)*cores, f"its planar runs (median of {len(x)} tests at their largest grid)", x[0]["cpu"]


def mcell(rate):
    r = rate/1e6;return f"{r:,.0f}" if r >= 10 else f"{r:.2g}"


def ranked(m):
    """In the ranking: every set-up but the second referee round's variants of one (sweep_data.REFEREE2: other Courant
    numbers, Enzo's CT pilot, ...), which the paper compares with their base set-up; AthenaPK PPM with flux correction is in."""
    if m == "ct":return False            # the CT prototype as received was first order: its fix (ct_fix) only
    return m not in pc.sweep_data.REFEREE2 or m in pc.sweep_data.RANKED_EXTRA


def setups(rows, only=None):
    """The page's tests (in the order of JOBS), its set-ups (in the order of CODES) and the least time to the accuracy on each
    test. only: rank these set-ups alone, the least time taken over them (the paper: paper_common.PAPER_SETUPS)."""
    keep = (lambda m: m in only) if only is not None else ranked
    tests = [t for _, ts in JOBS for t in ts if t in rows]
    methods = [m for fam, *_ in CODES for m in pc.STYLE if pc.STYLE[m][0] == fam and keep(m) and any(m in rows[t]["methods"] for t in tests)]
    fastest = {t: min((x["cost"] for m, x in rows[t]["methods"].items() if x.get("cost") and keep(m)), default=None) for t in tests}
    return tests, methods, fastest


def best(rows, methods, fastest):
    """Per job: (job, its tests, the three set-ups with the least time to the accuracy over all of them, as the geometric
    mean of the time over the fastest's, and how many set-ups reached the accuracy on every one of them)."""
    out = []
    for job, ts in JOBS:
        ts = [t for t in ts if t in rows];score = {}
        for m in methods:
            rs = [rows[t]["methods"][m]["cost"]/fastest[t] for t in ts if (rows[t]["methods"].get(m) or {}).get("cost")]
            if len(rs) == len(ts):score[m] = math.exp(sum(map(math.log, rs))/len(rs))
        out.append((job, ts, sorted(score.items(), key=lambda kv: kv[1])[:3], len(score)))
    return out


def practical_results(rows, methods, fastest):
    """Fastest eligible setup on each hardware class and fixed problem panel."""
    hardware = {family: resource for family, _, resource, _ in CODES}
    for label, panel in JOBS:
        # The planar current-sheet reference disagreement exceeds the median error.
        tests = [t for t in panel if t != "current_sheet"]
        if not all(fastest.get(t) for t in tests):
            continue
        ranked = {"GPU": [], "CPU": []}
        for method in methods:
            measurements = [rows[t]["methods"].get(method, {}) for t in tests]
            if all(x.get("cost") for x in measurements):
                score = statistics.geometric_mean(x["cost"]/fastest[t] for x, t in zip(measurements, tests))
                ranked[hardware[pc.STYLE[method][0]]].append((score, method, any(x["at_most"] for x in measurements)))
        yield label, tests, {resource: min(candidates, default=None) for resource, candidates in ranked.items()}


def fixed_grid_errors(test, field):
    """Endpoint errors from finite completed runs, including runs with no usable timing."""
    if test in ("fast_wave","slow_wave","toth"):
        import added_tests
        key="toth_density" if test=="toth" else test
        return {m: values[key] for m,values in added_tests.table().items() if values[key]}
    data = json.loads((DATA.parent/test/"data.json").read_text())
    complete = {(r["method"], r["N"]) for r in data["runs"] if r.get("seed", 42) == 42
                and r["status"] == "complete" and r.get("finite_complete")}
    endpoint = float(data["config"]["t_end"])
    errors = {}
    for run in data["diagnostics"]:
        method, n = run["method"], run["N"]
        from planar_start import excluded
        if excluded(test,method):continue
        if run.get("seed", 42) != 42 or (method, n) not in complete:
            continue
        for row in run.get("errors", []):
            value = row["values"].get(f"{field}_relative_L1")
            if value is not None and math.isfinite(value) and math.isclose(row["time"], endpoint, abs_tol=1e-8):
                errors.setdefault(method, {})[n] = value
    return errors


def decision_data(rows, tests, methods):
    families = {family: dict(label=label, hardware=hardware) for family, label, hardware, _ in CODES
                if any(pc.STYLE[m][0] == family for m in methods)}
    results = {}
    for test in tests:
        data = rows[test]
        errors = fixed_grid_errors(test, data["kind"])
        measured = {}
        for method in methods:
            row = data["methods"].get(method)
            error = errors.get(method, {})
            if row is None and not error:
                continue
            times = None
            if row is not None:
                points = [dict(N=n, error=err, cost=cost) for n, err, cost in row["points"]]
                times = {target: at_error({"points": points}, data["eps"]*float(target)) for target in TARGETS}
            measured[method] = dict(error=error, time=times)
        results[test] = dict(label=TEST_LABELS[test], page=test_page(test), field=data["kind"],
                             dimension=3 if test.endswith("_3d") else 2, target=data["eps"], setups=measured)
    return dict(families=families, tests=results,
                setups={m: dict(label=full_name(m), family=pc.STYLE[m][0]) for m in methods})


def guide(rows, methods, fastest):
    def winner(record):
        if record is None:
            return '<td class="decision-muted">No setup reached every target</td>'
        score, method, bounded = record
        bound = ' · includes a coarsest-grid estimate' if bounded else ""
        return f'<td><strong>{e(full_name(method))}</strong><span>{times(score)} the per-test fastest{bound}</span></td>'

    shortlist = []
    for label, panel, winners in practical_results(rows, methods, fastest):
        names = ", ".join(f'<a href="{test_page(t)}">{e(TEST_LABELS[t])}</a>' for t in panel)
        shortlist.append(f'<tr><th scope="row">{e(label)}<span>{names}</span></th>'
                         f'{winner(winners["GPU"])}{winner(winners["CPU"])}</tr>')
    return f'''<section class="card decision" aria-labelledby="shortlist-title">
<h2 id="shortlist-title">Fastest setups by problem family</h2>
<p>Each setup reached the standard error target on every test in its row. Setups are ranked by the geometric mean of their time relative to the fastest setup on each test.</p>
<div class="table-scroll"><table><thead><tr><th scope="col">Problem family</th><th scope="col">One H100</th>
<th scope="col">128 CPU cores, estimated</th></tr></thead><tbody>{"".join(shortlist)}</tbody></table></div>
<p class="small">The target is AthenaK PLM/HLLE/RK2’s error at 256 cells per side. CPU estimates assume perfect scaling. The current sheet is available in the comparison with its reference caveat.</p>
</section>'''


def explorer(rows, tests, methods):
    data = decision_data(rows, tests, methods)
    options = "".join(f'<optgroup label="{e(group)}">' + "".join(
        f'<option value="test:{t}"{" selected" if t == "alfven" else ""}>{e(TEST_LABELS[t])}</option>'
        for t in panel if t in data["tests"]) + '</optgroup>' for group, panel in JOBS if any(t in tests for t in panel))
    options += '<optgroup label="Code profiles">' + "".join(
        f'<option value="code:{f}">{e(row["label"])}</option>' for f, row in data["families"].items()) + '</optgroup>'
    payload = json.dumps(data, ensure_ascii=False, separators=(",", ":"), allow_nan=False).replace("<", "\\u003c")
    return f'''<section class="card decision" id="compare" aria-labelledby="compare-title">
<h2 id="compare-title">Compare by problem or code</h2>
<div class="decision-controls">
<label>Problem or code<select id="decision-choice">{options}</select></label>
<label>Metric<select id="decision-metric"><option value="time">Time to target error</option><option value="error">Fixed-grid error</option></select></label>
<label id="decision-tolerance-control">Target error<select id="decision-tolerance"><option value="0.25">4× tighter</option><option value="1" selected>Standard</option><option value="4">4× looser</option></select></label>
<label id="decision-grid-control" hidden>Cells per side<select id="decision-grid"><option>64</option><option>128</option><option selected>256</option><option>512</option></select></label>
<label id="decision-hardware-control">Hardware<select id="decision-hardware"><option value="all">GPU and CPU</option><option value="GPU">GPU</option><option value="CPU">CPU</option></select></label>
</div>
<p id="decision-context" class="decision-context" aria-live="polite"></p>
<div class="table-scroll" id="decision-table"></div>
<noscript><p>The interactive comparison uses JavaScript. The summary and detailed matrices are available on this page.</p></noscript>
<script type="application/json" id="decision-data">{payload}</script>
</section>'''


def code_guide():
    entries = []
    for family, label, hardware, _ in CODES:
        use, tradeoff, test = CODE_GUIDE[family]
        evidence = TEST_LABELS.get(test, {"kh_localized": "Field-free shear layer", "decay_supersonic": "Mach 9 decay",
                                         "blast_2d_b100": "Magnetized blast (B = 100)"}.get(test, test))
        entries.append(f'<tr><th scope="row"><a href="#compare" data-code-profile="{family}">{e(label)}</a>'
                       f'<span>{hardware} · <a href="{test_page(test)}">{e(evidence)}</a></span></th>'
                       f'<td>{e(use)}</td><td>{e(tradeoff)}</td></tr>')
    return f'''<section class="card decision code-guide" id="code-guide" aria-labelledby="code-guide-title">
<h2 id="code-guide-title">When to pick each code</h2>
<p>These tradeoffs apply to the tested setups. Choose a code name to open its full benchmark profile.</p>
<div class="table-scroll"><table><thead><tr><th scope="col">Code and evidence</th><th scope="col">When to pick it</th>
<th scope="col">Tradeoff</th></tr></thead><tbody>{"".join(entries)}</tbody></table></div>
<h3 id="retry-checks">Configuration checks</h3>
<p>We compared settings on shared tests. Error ratios use the same grid. Cost ratios use only targets both setups reached by interpolation.</p>
<ul>
<li>In AthenaPK, enabling flux correction for fp64 PPM/HLLD increased the completion count from 125 to 145 of 145. The median cost ratio was 0.98 on 14 pairs.</li>
<li>The GIZMO blast at 512² finished after we tripled the driver step cap. Total energy drift was 1.3%. The original stop alone cannot establish a solver failure.</li>
<li>At Mach 9, Athena++ PLM/HLLD passed the 64³ retry while PPM/HLLD produced nonfinite fields. The high-order gPLUTO runs stopped with both CT and GLM. Linear CT finished.</li>
<li><a href="media/main-figures/configuration-pairs.csv">Matched configuration changes</a> · <a href="media/main-figures/configuration-health.csv">Output checks</a> · <a href="media/main-figures/planar-start.csv">Initial velocity checks</a></li>
</ul>
</section>'''


def decay_guide(data):
    setups = data["setups"]
    complete = {m: item for m, item in setups.items() if set(item["seeds_512"]) == {42, 43}}
    if not complete:
        return ""
    gpu = {m: item for m, item in complete.items() if item.get("cost_h_512") and "H100" in (item.get("resource_512") or "")}
    measures = (("Least GPU time for seed 42", "cost_h_512", min, gpu, " H100-hours"),
                ("Highest effective kinetic Reynolds number", "re_rel", max, complete, "× reference"),
                ("Highest effective magnetic Reynolds number", "rm_rel", max, complete, "× reference"))
    leaders = []
    for label, key, better, cohort, unit in measures:
        method = better(cohort, default=None, key=lambda m: cohort[m][key])
        if method is not None:
            item = cohort[method]
            drift = max(item["energy_drift"][f"512_s{s}"] for s in (42, 43))
            leaders.append(f'<tr><th scope="row">{label}</th><td>{e(full_name(method))}</td>'
                           f'<td>{item[key]:.3g}{e(unit)}</td><td>{drift:.2e}</td></tr>')
    cases = []
    for method, item in setups.items():
        outcomes = []
        for seed in (42, 43):
            key = f"512_s{seed}"
            state = item["status"][key]
            if item["energy_drift"].get(key, 0) > data["energy_tolerance"]:
                state = "energy check failed"
            outcomes.append(f'<td>{e(state.capitalize())}</td>')
        values = [f'{item[key]:.3g}×' if method in complete else '—' for key in ("re_rel", "rm_rel")]
        drift = max(item["energy_drift"][f"512_s{s}"] for s in (42, 43)) if method in complete else None
        cases.append(f'<tr><th scope="row">{e(full_name(method))}</th>{"".join(outcomes)}'
                     f'<td>{values[0]}</td><td>{values[1]}</td><td>{f"{drift:.2e}" if drift is not None else "—"}</td></tr>')
    return f'''<section class="card decision" id="mach9" aria-labelledby="mach9-title">
<h2 id="mach9-title">Mach 9 decay at 512³</h2>
<p>These setups finished both seeds with finite histories and passed the energy check. The Reynolds numbers measure small-scale activity relative to {e(data["reference_label"])} at 512³.</p>
<div class="table-scroll"><table><thead><tr><th scope="col">Priority</th><th scope="col">Setup</th><th scope="col">Value</th>
<th scope="col">Peak relative energy drift</th></tr></thead><tbody>{"".join(leaders)}</tbody></table></div>
<details><summary>All 512³ setups and seed outcomes</summary><div class="table-scroll"><table><thead><tr>
<th scope="col">Setup</th><th scope="col">Seed 42</th><th scope="col">Seed 43</th>
<th scope="col">Kinetic measure</th><th scope="col">Magnetic measure</th><th scope="col">Peak relative energy drift</th>
</tr></thead><tbody>{"".join(cases)}</tbody></table></div></details>
<p class="small">FOFC means first-order flux correction. <a href="test-decay-supersonic.html#analysis-04-conservation">Energy histories</a> · <a href="media/analysis/decay_k11.json">Measured decay data</a> · <a href="turbulence.html">Driven turbulence results</a></p>
</section>'''


def time_ratio(rows, tests, fastest, m):
    """(median, over the tests it reached, of its time to the accuracy over the fastest set-up's; tests reached; tests finished)"""
    rs = [rows[t]["methods"][m]["cost"]/fastest[t] for t in tests if (rows[t]["methods"].get(m) or {}).get("cost")]
    return (statistics.median(rs) if rs else None), len(rs), sum(m in rows[t]["methods"] for t in tests)


def extremes(rows, tests, methods, fastest):
    """(the set-up with the most cell updates per second, the one with the least median time to the accuracy of those that
    reached at least three quarters of the tests they finished, {set-up: speed}, {set-up: time_ratio}); None if one is both."""
    rate = {m: s[0] for m in methods if (s := speed(rows, tests, m))};rel = {m: time_ratio(rows, tests, fastest, m) for m in rate}
    a = max(rate, key=rate.get);ok = [m for m, (med, n, ran) in rel.items() if med and n >= .75*ran]
    b = min(ok, key=lambda m: rel[m][0]) if ok else None
    return (a, b, rate, rel) if b and b != a else None


def build():
    rows = json.loads(DATA.read_text())
    tests, methods, fastest = setups(rows)

    def cell_time(t, m):
        x = rows[t]["methods"].get(m)
        if x is None:return '<td class="na" title="no finished run of this test">n/a</td>'
        if not x.get("cost"):
            return f'<td class="miss" title="{e(name(m))}: no grid reached the error (finest error {x["points"][-1][1]:.3g})">not reached</td>'
        r = x["cost"]/fastest[t];bg, fg = ratio_colour(r)
        tip = (f'{full_name(m)} on {t}: error {rows[t]["eps"]:.3g} at N ≈ {x["N"]:.0f}' + (" or coarser" if x["at_most"] else "") +
               f'; {seconds(x["cost"])} on {"128 cores" if x["cpu"] else "one H100"}; speed measured on {x["rate_from"]}')
        return (f'<td style="background:{bg};color:{fg}" title="{e(tip)}"><a href="{test_page(t)}#analysis-03-cost" style="color:inherit">'
                f'{"≤ " if x["at_most"] else ""}{seconds(x["cost"])}<small>{times(r)}</small></a></td>')

    def cell_order(t, m):
        x = rows[t]["methods"].get(m)
        if x is None:return '<td class="na">n/a</td>'
        o = x.get("order");pts = x["points"]
        if o is None:return f'<td class="miss" title="the error did not fall between the two finest grids ({pts[-2][0] if len(pts) > 1 else "–"} → {pts[-1][0]})">—</td>'
        bg, fg = order_colour(o)
        tip = f'{name(m)} on {t}: error ' + " → ".join(f"{err:.3g} at {n}" for n, err, _ in pts) + f"; order {o:.2f} between {pts[-2][0]} and {pts[-1][0]}"
        return f'<td style="background:{bg};color:{fg}" title="{e(tip)}"><a href="{test_page(t)}#analysis-02-convergence" style="color:inherit">{o:.2f}</a></td>'

    head = "".join(f'<th colspan="{len([t for t in ts if t in rows])}" class="job">{e(job)}</th>' for job, ts in JOBS)
    sub = "".join(f'<th title="error to reach: {rows[t]["eps"]:.3g} ({rows[t]["kind"]} L1, relative)"><a href="{test_page(t)}">{e(t.replace("_", " "))}</a></th>' for t in tests)

    def table(cell, extra_head, extra):
        body = []
        for fam, code, where, precision in CODES:
            mine = [m for m in methods if pc.STYLE[m][0] == fam]
            if not mine:continue
            body.append(f'<tr class="family-row"><th colspan="{len(tests) + 2}">{e(code)} <span class="small">· {where} · {e(precision)}</span></th></tr>')
            for m in mine:
                body.append(f'<tr><th scope="row" class="setup">{e(name(m))}</th>{"".join(cell(t, m) for t in tests)}{extra(m)}</tr>')
        return (f'<div class="matrix-scroll"><table class="bench"><thead><tr><th></th>{head}<th></th></tr><tr><th>set-up</th>{sub}'
                f'<th>{extra_head}</th></tr></thead><tbody>{"".join(body)}</tbody></table></div>')

    def relative(m):
        return time_ratio(rows, tests, fastest, m)

    def overall_time(m):
        med, n, ran = relative(m)
        return f'<td class="num" title="median over the tests it reached; reached {n} of the {ran} it finished">{times(med)} · {n}/{ran}</td>' if med else f'<td class="num">0/{ran}</td>'

    def bars(cpu):
        """One bar per set-up: its cell updates per second, codes in the order of their fastest set-up; beside it the
        median time to the accuracy of section 1. Hue: the code; hatching: the precision. GPU and CPU on one scale: section
        1 sets one H100 against 128 cores."""
        every = [s for m in methods if (s := speed(rows, tests, m))]
        got = {m: s for m in methods if (s := speed(rows, tests, m)) and s[2] == cpu}
        if not got:return ""
        top = max(s[0] for s in every)
        fams = sorted({pc.STYLE[m][0] for m in got}, key=lambda f: -max(got[m][0] for m in got if pc.STYLE[m][0] == f))
        out = [f'<div class="speed-row speed-head"><span>set-up</span><span>million cell updates per second, {"128 cores" if cpu else "one H100"}</span>'
               f'<span></span><span title="section 1: median over the tests it reached of the time to the accuracy over the fastest set-up\'s; tests reached of those finished">time to accuracy</span></div>']
        for f in fams:
            for m in sorted((m for m in got if pc.STYLE[m][0] == f), key=lambda m: -got[m][0]):
                rate, where, _ = got[m];med, n, ran = relative(m);p = precision(m)
                tip = (f"{full_name(m)}: {mcell(rate)} million cell updates per second on {'128 cores (per core × 128)' if cpu else 'one H100'}, {p}; "
                       f"measured on {where}. Time to the accuracy: " + (f"{times(med)} the fastest (median), reached {n} of {ran} tests" if med else f"reached none of {ran} tests"))
                acc = f'{times(med)}<small>{n}/{ran}</small>' if med else f'—<small>0/{ran}</small>'
                out.append(f'<div class="speed-row" title="{e(tip)}"><span class="speed-name">{e(full_name(m))}</span><span class="speed-track">'
                           f'<i class="speed-bar pat-{p.lower()}" style="width:{100*rate/top:.1f}%;--c:{pc.color(m)}"></i></span>'
                           f'<span class="speed-num">{mcell(rate)}</span><span class="speed-acc">{acc}</span></div>')
        return f'<div class="speed">{"".join(out)}</div>'

    def contrast():
        x = extremes(rows, tests, methods, fastest)
        if not x:return ""
        a, b, rate, rel = x
        return (f"{e(full_name(a))} makes the most cell updates per second, {rate[a]/rate[b]:.2g}× as many as {e(full_name(b))}; yet "
                f"{e(full_name(b))} reaches the accuracy in the least time (a median {times(rel[b][0])} the fastest on each test, against {times(rel[a][0])}).")

    def overall_order(m):
        smooth = [rows[t]["methods"][m]["order"] for t in JOBS[0][1] if t in rows and (rows[t]["methods"].get(m) or {}).get("order") is not None]
        return f'<td class="num" title="mean over the smooth-wave tests">{statistics.mean(smooth):.2f}</td>' if smooth else '<td class="num">—</td>'

    style = ('<style>.bench{border-collapse:collapse;font-size:.82rem}.bench th,.bench td{padding:4px 6px;border:1px solid #fff;text-align:center;white-space:nowrap}'
             '.bench td small{display:block;font-size:.7rem;opacity:.85}.bench th.setup{text-align:left;font-weight:500}.bench th.job{border-bottom:2px solid #202a2a}'
             '.bench td.na{color:#9aa5a0;background:#f3f5f4}.bench td.miss{color:#64716f;background:#f3f5f4;font-style:italic}.bench a{text-decoration:none}'
             '.bench tr.family-row th{text-align:left;background:#e9edeb;padding-top:8px}.bench td.num{background:#fff;color:#202a2a}'
             '.key{display:inline-block;width:14px;height:12px;vertical-align:middle;margin:0 3px 0 10px;border-radius:2px}'
             '.speed{display:grid;gap:2px;margin-top:12px}.speed-row{display:grid;grid-template-columns:minmax(8rem,17rem) minmax(4rem,1fr) 4rem 5.5rem;'
             'align-items:center;column-gap:10px;font-size:11px;color:#202a2a;padding:2px 4px;border-radius:3px}.speed-row:hover{background:#f3f5f4}'
             '.speed-head{font-size:10px;color:#64716f}.speed-head:hover{background:none}.speed-name{overflow:hidden;text-overflow:ellipsis;white-space:nowrap}'
             '.speed-bar{display:block;height:12px;min-width:2px;border-radius:0 3px 3px 0}.pat-fp64{background:var(--c)}'
             '.pat-float32{background:repeating-linear-gradient(135deg,transparent 0 3px,rgba(255,255,255,.65) 3px 5px),var(--c)}'
             '.pat-float16{background:repeating-linear-gradient(135deg,transparent 0 3px,rgba(255,255,255,.65) 3px 5px),repeating-linear-gradient(45deg,transparent 0 3px,rgba(255,255,255,.65) 3px 5px),var(--c)}'
             '.speed-num,.speed-acc{font:11px ui-monospace,monospace;text-align:right;white-space:nowrap}.speed-acc small{color:#64716f;margin-left:4px;font-size:10px}'
             '.speed-group{margin-top:16px!important;font-weight:600;color:#202a2a!important}'
             '.swatch{display:inline-block;width:16px;height:11px;border-radius:2px;vertical-align:-1px;margin:0 4px 0 10px}'
             '@media(max-width:640px){.speed-row{grid-template-columns:minmax(3rem,1fr) 3.5rem 5rem}.speed-name{grid-column:1/-1}.speed-head span:first-child{display:none}}</style>')
    key_time = "".join(f'<i class="key" style="background:{ratio_colour(r)[0]}"></i>{r:g}×' for r in (1, 3, 10, 30, 100))
    key_order = "".join(f'<i class="key" style="background:{order_colour(o)[0]}"></i>{o:g}' for o in (0.5, 1, 1.5, 2, 3))
    fetched = (ROOT/"newcodes_results"/"FETCHED").read_text().strip() if (ROOT/"newcodes_results"/"FETCHED").is_file() else ""
    return f'''{style}
<div class="page-heading"><div><h1>Which code is good at what</h1>
<p>Compare tested setups from the same starting states. Check time to a target error, accuracy on a fixed grid, or which setups finished the Mach 9 decay.</p>
<nav class="decision-jumps" aria-label="Benchmark sections"><a href="#compare">Compare setups</a> <a href="#code-guide">When to pick each code</a> <a href="#mach9">Mach 9 decay</a>
<a href="#time">Full results</a></nav></div></div>
{guide(rows, methods, fastest)}
{explorer(rows, tests, methods)}
{code_guide()}
{decay_guide(json.loads(DECAY.read_text()))}
<article class="card" id="time"><h3>1 · Time to a given accuracy</h3>
<p>For each test, the error to reach is that of a standard second-order code, AthenaK PLM/HLLE/RK2, at 256² (its value is in each column's tooltip).
Each cell is the time a set-up needs for that error at the end of the test: on one H100 for the GPU codes, on 128 cores for the CPU codes
(their speed per core, assuming perfect scaling). The small number is how many times the fastest set-up on that test. A set-up's speed is
measured on its largest finished 3D run, where a GPU is fully used; the grid it needs is read from its errors on the grids it ran.
Click a cell for the test's accuracy-against-cost figure.</p>
<p class="small">Shade: {key_time} the fastest on the test · <em>not reached</em>: no grid of the sweep got that accurate · n/a: no finished run.</p>
{table(cell_time, "median × fastest · tests reached", overall_time)}</article>
<article class="card" id="order"><h3>2 · Order of accuracy against resolution</h3>
<p>The measured order between the two finest grids a set-up finished: the error falls as N<sup>−p</sup>. A second-order scheme shows p ≈ 2 on the
smooth waves; on shocks and other discontinuities every scheme falls to about 1 or below. The tooltip lists the error on every grid; click a cell for
the test's error-against-resolution figure.</p>
<p class="small">Shade: {key_order} · —: the error did not fall between the two finest grids.</p>
{table(cell_order, "mean on smooth waves", overall_order)}</article>
<article class="card" id="speed"><h3>3 · Speed: cell updates per second</h3>
<p>The speed behind the times of section 1: how many cells a set-up advances by one step each second, on its largest finished 3D run (the
median over the 3D tests at that grid, by the code's own clock), on one H100; a set-up on two GPUs is counted per GPU. CPU codes: their speed
per core times 128, assuming perfect scaling, as in section 1; AREPO and GIZMO ran no 3D test, so theirs is from their planar runs. Beside each
bar: the set-up's time to the accuracy, from section 1 (median × the fastest, and the tests it reached of those it finished). GPU and CPU
bars share one scale.</p>
<p>A fast cell update is not a fast answer: a step does different work in each set-up (reconstruction, Riemann solver, stages per step), the
steps are of different length, and each cell buys a different accuracy. {contrast()}</p>
<p class="small">Hue: the code · <i class="swatch pat-fp64" style="--c:#64716f"></i>fp64 <i class="swatch pat-float32" style="--c:#64716f"></i>Float32
<i class="swatch pat-float16" style="--c:#64716f"></i>Float16 arithmetic (Float32 state) · hover a row for the run it was measured on.</p>
<p class="speed-group">GPU codes, one H100</p>{bars(False)}
<p class="speed-group">CPU codes, 128 cores</p>{bars(True)}</article>
<article class="card"><h3>How this is measured</h3><ul class="checks plain">
<li>The suite prescribes the initial state and output times. GIZMO’s 2D startup resets vertical velocity, so four affected tests count only toward completion.</li>
<li>The benchmark compares the available tested settings for each code. Where possible, these include a matched second-order setup and a higher-order setup.</li>
<li>Precision: The Julia kernels compute in fp32. The f16 path stores intermediate states and fluxes in half precision. AthenaK, AthenaPK and RAMSES II include fp32 and fp64 builds. RAMSES II keeps time and step size in fp64. GPU: one NVIDIA H100; set-ups on two GPUs are counted per GPU.</li>
<li>Single-precision RAMSES II UCT-HLLD leads on median cost. CT-HLLD leads when we omit the B = 50 blast or require positive pressure at every saved output. That pressure check removes the blast because its target run also fails it. See the <a href="media/main-figures/configuration-sensitivity.csv">sensitivity results</a>.</li>
<li>A stopped or nonfinite run cannot reach the target at that grid. For MHD-ALE we also excluded 28 completed runs with nonpositive specific internal energy. Its fixed preset reached seven targets on ten eligible curves, below the paper’s 75% threshold for an overall rank. See the <a href="media/main-figures/mhdale-paper-audit.csv">run audit</a> and <a href="main-figures.html#figure-10">smooth-shear comparison</a>.</li>
<li>Seed 42, the end time of each test. Data: <a href="media/analysis/work_precision.json">work_precision.json</a>{f"; the five newest codes as fetched {e(fetched)}" if fetched else ""}.</li></ul></article>'''


def render(main_html, registry):
    nav = "".join(f'<a href="{e(t["page"])}"' + (' aria-current="page"' if t["id"] == PAGE["id"] else "") + f'><span>{t["number"]}</span>{e(t["nav"])}</a>' for t in registry)
    version = hashlib.sha256((SITE/"benchmark-compare.js").read_bytes()).hexdigest()[:12]
    return f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="color-scheme" content="light"><meta name="robots" content="noindex, nofollow"><meta name="description" content="{e(PAGE["description"])}">
<title>Benchmark · MHD Field Notes</title><link rel="stylesheet" href="style.css"><script src="benchmark-compare.js?v={version}" defer></script></head>
<body data-test="benchmark"><a class="skip-link" href="#main">Skip to the benchmark</a>
<header class="masthead"><a class="brand" href="index.html"><span class="brand-mark">∿</span><span>MHD <strong>FIELD NOTES</strong></span></a><div class="masthead-meta"><span class="live-dot"></span>LOCAL RESEARCH NOTEBOOK <span class="separator">/</span> BENCHMARK</div></header>
<nav class="test-nav" aria-label="Physics tests">{nav}</nav>
<main id="main">{main_html}</main>
<footer><span>From work_precision.json; page by scripts/build_benchmark.py.</span><span>Built {datetime.now().astimezone().strftime("%Y-%m-%d %H:%M")}</span></footer>
</body></html>'''


def main():
    registry = json.loads((SITE/"tests.json").read_text())
    registry = [PAGE if t["id"] == PAGE["id"] else t for t in registry] if any(t["id"] == PAGE["id"] for t in registry) else [PAGE] + registry
    (SITE/"tests.json").write_text(json.dumps(registry, ensure_ascii=False, indent=2) + "\n")
    (SITE/PAGE["page"]).write_text(render(build(), registry))
    print(f"Benchmark: {SITE/PAGE['page']}")


if __name__ == "__main__":
    main()
