"""Figures for our own paper, drawn from the comprehensive sweep: drafts and, later, the final versions.

    python3 scripts/manuscript_figures.py [NAME ...] [--preview DIR] [--list]

Writes paper_figures/NAME.pdf, one file per figure and nothing else: that folder holds only figures meant for the
paper. --preview also writes PNG copies to DIR (for looking at them; not kept in paper_figures/).

Not to be confused with scripts/paper_figures.py, which redraws the figures of *other* papers for the progress site.
Both read sweep_results/ through scripts/sweep_data.py and share the colours and labels of scripts/paper_common.py.

Figures:
  cost_vs_error   error against GPU time on one H100: two smooth waves and the field loop (run.toml errors and timings)
  speed           cell-updates per second against grid size (throughput_ot3d) and time to solution of 3D Orszag-Tang
  robustness      every test, grid and code: finished, or how far the solver got
  accuracy        error at the end of 14 planar tests, each set-up over the same-order CT codes, at 256^2 and 512^2
  convergence     L1 error against resolution on the three smooth waves
  leakage         Kelvin-Helmholtz with a confined field: maps, the field in the field-free vortex, the timestep change
  divergence      rotated shock tube (field along the normal) and field loop with v_z (out-of-plane field)
  field_loop      magnetic energy of the advected loop in 2D and 3D, with Gardiner & Stone's fits
  turbulence      Mach 9 decay at 512^3: energies against time and spectra at the end
  decay_rates     Mach 9 decay, every code at 512^3: E_K, E_M, and K11's small-scale measures against the reference (manuscript_decay.py)
  decay_dissipation  effective Reynolds against magnetic Reynolds ranking; solenoidal against dilatational power at k > 100
  robustness_more the same for the codes run after the sweep (AthenaPK, Cholla, gPLUTO, Enzo, Phantom, RAMSES II)
  factorial       order x solver study: what PPM alone and HLLD alone buy, in three codes, per test
  enzo_2d         setting changes in Enzo (run scripts/enzo_comparison.py first)
  decay_bandwidth K11's effective spectral bandwidth at 256^3 (spectra averaged over t = 0.1-0.2) and against cost
"""
import logging
import re
import statistics
import sys
from pathlib import Path

import numpy as np
import matplotlib

sys.path.insert(0, str(Path(__file__).resolve().parent))
import paper_common as pc  # noqa: E402  (selects the Agg backend)
import sweep_data  # noqa: E402
import sweep_status  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from plot_style import apply_plot_style  # noqa: E402

logging.getLogger("fontTools").setLevel(logging.ERROR)      # its notes on the font files' dates, once per figure
OUT = sweep_data.ROOT/"paper_figures"
FULL, COLUMN = 7.1, 3.4                  # figure widths in inches: both columns, one column
INK, MUTED, RULE = pc.INK, pc.MUTED, pc.RULE
# The fixed kernels of the sweep-fixes branch (sweep_data.FIXES), rerun on every test: drawn in full colour, the
# originals they fix in a light tint and named "original" (as on the test pages). Without the rerun nothing changes.
FIXED = sweep_data.FIXED if sweep_data.RERUN.is_dir() else ()
FADED = {sweep_data.FIXES[m] for m in FIXED}
GPU = pc.GPU + FIXED
ALL = GPU + pc.OTHER
# The codes that ran on the H100, in the order of the legends.
ON_GPU = ("glm", "glm_hlld", "glm_hll16", "glm_ppm", "glm_constch", "ct") + FIXED + ("athenak_matched", "athenak_best")


def style():
    apply_plot_style()
    matplotlib.rcParams.update({"font.size": 8.5, "axes.titlesize": 8.5, "axes.labelsize": 8.5, "legend.fontsize": 7.5,
                                "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "axes.linewidth": .6, "lines.linewidth": 1.1,
                                "lines.markersize": 3.6, "xtick.major.width": .6, "ytick.major.width": .6, "xtick.minor.width": .4,
                                "ytick.minor.width": .4, "xtick.direction": "in", "ytick.direction": "in", "legend.frameon": False,
                                "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK,
                                "axes.edgecolor": INK, "pdf.fonttype": 42, "savefig.dpi": 300})


# Text sizes as printed, to match the paper's own (lyxia, 2026-12-17: "make literally all the text of the figures just a bit
# bigger ... match up nearly perfectly with the latex size"): AASTeX's body is 10 pt and its captions 9 pt.
LABEL_PT, SMALL_PT = 9.0, 8.0


def fit_text(fig, width=None):
    """Set every text of a figure to the paper's sizes as printed at `width` inches (default: as drawn): titles and axis
    labels at LABEL_PT (the captions' size, also the cap: no figure text is larger), everything else (ticks, legends,
    notes, panel letters) at SMALL_PT. Empty strings, stray glyphs under 3 pt and text with gid "keep_size" (names placed
    so they do not collide, place_labels) are left alone."""
    import matplotlib.text as mtext
    k = (width or fig.get_figwidth())/fig.get_figwidth()       # printed size per drawn size
    fig.canvas.draw()
    done = set()
    for ax in fig.axes:
        ax.tick_params(which="both", labelsize=SMALL_PT/k)
        for axis in (ax.xaxis, ax.yaxis):
            done.update(map(id, axis.get_ticklabels(which="both")));done.add(id(axis.get_offset_text()))
            axis.get_offset_text().set_fontsize(SMALL_PT/k)
        for t in (ax.xaxis.label, ax.yaxis.label, ax.title, ax._left_title, ax._right_title):
            if t.get_text().strip():t.set_fontsize(LABEL_PT/k)
            done.add(id(t))
    for t in fig.findobj(mtext.Text):
        if id(t) in done or not t.get_text().strip() or t.get_gid() == "keep_size":continue     # keep_size: placed to fit
        size = t.get_fontsize()*k
        if size < 3:continue
        t.set_fontsize((LABEL_PT if size >= 8.25 else SMALL_PT)/k)
    return fig


def ticks(ax):
    ax.tick_params(which="both", top=True, right=True)


# ---------------------------------------------------------------- records
def solve_seconds(sw, test, method, n, seed=42):
    """(seconds, approximate) of a finished run: the median solver time over its repeats with a valid timing. A run that
    was interrupted and resumed has no valid timing; the times of its parts, added up, are returned as approximate.
    (None, False) without a finished run."""
    reps = int(sw.configs[test].get("repeats_by_grid", {}).get(str(n), sw.configs[test].get("repeats", 1)))
    v = []
    for rep in range(1, reps + 1):
        m = sw.meta(test, method, n, seed, rep)
        if m and m.get("status") == "complete" and m.get("timing_valid") and m.get("solve_seconds"):v.append(float(m["solve_seconds"]))
    if v:return statistics.median(v), False
    m = sw.meta(test, method, n, seed) or {}
    if m.get("status") == "complete" and m.get("solve_seconds") and sw.went_bad(test, method, n, seed) is None:return float(m["solve_seconds"]), True
    return None, False


def final_error(sw, test, method, n, key):
    """The error a finished run recorded against the exact solution at its last output; None otherwise."""
    from planar_start import excluded
    if excluded(test,method):return None
    m = sw.meta(test, method, n)
    if not m or m.get("status") != "complete" or not m.get("frames") or sw.state_of(test, method, n) == "stopped":return None
    e = m["frames"][-1].get("errors", {}).get(key)
    return float(e) if e is not None and np.isfinite(e) and e > 0 else None


def name(method):
    text = "CT prototype" if method == "ct" else pc.label(method, True)
    return text + " (original)" if method in FADED else text


def color(method):
    return tint(pc.color(method), .45) if method in FADED else pc.color(method)


def legend_handles(methods):
    return [Line2D([], [], color=color(m), linestyle=pc.STYLE[m][3], marker=pc.STYLE[m][4], label=name(m),
                   markerfacecolor="white" if pc.STYLE[m][4] not in ("x", "") else color(m), markeredgewidth=.9) for m in methods]


# ---------------------------------------------------------------- cost against error
def cost_vs_error(sw):
    panels = (("entropy", "density_absolute_L1", "Entropy wave", r"$L_1$ error of $\rho$"),
              ("alfven_oblique", "magnetic_relative_L1", "Alfvén wave oblique to the grid", r"relative $L_1$ error of $\mathbf{B}$"),
              ("field_loop", "magnetic_relative_L1", "Field loop advection", r"relative $L_1$ error of $\mathbf{B}$"))
    # The constant-c_h kernel is the f16/HLL kernel with another cleaning speed; its points lie on that kernel's here.
    methods = [m for m in ON_GPU if m != "glm_constch"]
    tall = len(methods) > 8
    fig, axes = plt.subplots(1, 3, figsize=(FULL, 3.15 if tall else 2.75), gridspec_kw=dict(wspace=.34, left=.075, right=.99, top=.91, bottom=.37 if tall else .3))
    for ax, (test, key, title, ylabel) in zip(axes, panels):
        for m in methods:
            pts = [(*solve_seconds(sw, test, m, n), final_error(sw, test, m, n, key), n) for n in sw.grids(test, m)]
            # A run that took longer than the same test on twice the grid has a time that is not the solver's: more cells and
            # more steps always cost more (the fixed CT prototype's first run in a process: compiling leaked into it).
            pts = [p for i, p in enumerate(pts) if p[0] and p[2] and not (i + 1 < len(pts) and pts[i + 1][0] and p[0] >= pts[i + 1][0])]
            if not pts:continue
            kw = dict(color=color(m), markeredgewidth=.9, markerfacecolor="white" if pc.STYLE[m][4] != "x" else color(m),
                      zorder=3 if m.startswith("glm") else 2)
            ax.plot([p[0] for p in pts], [p[2] for p in pts], linestyle=pc.STYLE[m][3], marker="", **kw)
            for sec, approx, err, n in pts:                # a pale symbol: the time of a resumed run
                ax.plot([sec], [err], marker=pc.STYLE[m][4], linestyle="", alpha=.45 if approx else 1, **kw)
            if m == "ct":                                  # the top curve carries the grid sizes
                for sec, approx, err, n in pts:
                    ax.annotate(f"{n}", (sec, err), xytext=(0, 4.5), textcoords="offset points", ha="center", va="bottom", fontsize=6.5, color=MUTED)
        ax.set_xscale("log");ax.set_yscale("log");ax.set_title(title, pad=4);ax.set_xlabel("GPU time (s)");ax.set_ylabel(ylabel, labelpad=2)
        lo, hi = ax.get_ylim();ax.set_ylim(lo, hi*2.2);ticks(ax)
        ax.xaxis.set_major_locator(matplotlib.ticker.LogLocator(numticks=8));ax.xaxis.set_minor_locator(matplotlib.ticker.LogLocator(subs="auto", numticks=12))
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    fig.legend(handles=legend_handles(methods), loc="lower center", ncol=4, columnspacing=1.6, handlelength=2.6, bbox_to_anchor=(.53, 0))
    return fig


# ---------------------------------------------------------------- speed
F16 = ("glm_hll16", "glm_constch", "glm_ppm", "glm_fix_hll16", "glm_fct16", "glm_fix_ppm")     # fastest tiles need N divisible by 6


def throughput(sw, method, n):
    """(fastest, lowest, highest) cell-updates per second over the repeats of the timing run; None without one. The fastest:
    whatever else runs on the node only slows a repeat down (the originals' repeats agree to 0.1 %; some of the rerun's
    were 3 to 12 times slower than the others at 64^3 to 384^3)."""
    reps = int(sw.configs["throughput_ot3d"].get("repeats_by_grid", {}).get(str(n), sw.configs["throughput_ot3d"].get("repeats", 1)))
    v = []
    for rep in range(1, reps + 1):
        m = sw.meta("throughput_ot3d", method, n, 42, rep)
        if m and m.get("status") == "complete" and m.get("timing_valid"):v.append(1e6*float(m["million_cell_steps_per_second"]))
    return (max(v), min(v), max(v)) if v else None


def clock(seconds):
    return f"{seconds/60:.0f} min" if seconds < 5400 else f"{seconds/3600:.1f} h"


def speed(sw):
    fig = plt.figure(figsize=(FULL, 3.1))
    left = fig.add_axes([.07, .14, .345, .78]);right = fig.add_axes([.735, .14, .255, .78])
    # (a) cell-updates per second against grid size, one H100. The f16 kernels are drawn twice: on the grids of the
    # tests (powers of two) and, with filled symbols, on grids divisible by 6.
    ends = {}
    for m in ON_GPU:
        pts = [(n, throughput(sw, m, n)) for n in sw.grids("throughput_ot3d", m)]
        pts = [(n, t) for n, t in pts if t]
        if not pts:continue
        sets = [([p for p in pts if p[0] % 6], False), ([p for p in pts if p[0] % 6 == 0], True)] if m in F16 else [(pts, False)]
        for part, filled in sets:
            if not part:continue
            n = np.array([p[0] for p in part], dtype=float);fast = np.array([p[1][0] for p in part])
            left.plot(n**3, fast, color=color(m), linestyle=pc.STYLE[m][3], marker=pc.STYLE[m][4], markeredgewidth=.9,
                      markerfacecolor=color(m) if filled or pc.STYLE[m][4] == "x" else "white")
            if not filled:ends[m] = fast[-1]
    left.set_xscale("log");left.set_yscale("log")
    grids = sw.grids("throughput_ot3d", "glm")
    left.set_xticks([g**3 for g in grids]);left.set_xticklabels([f"${g}^3$" for g in grids]);left.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    left.set_xlim(grids[0]**3/1.5, grids[-1]**3*1.5);left.set_ylim(3e7, 7e9)
    left.set_xlabel("grid");left.set_ylabel("cell-updates per second, one H100", labelpad=2);ticks(left);left.tick_params(axis="x", which="both", top=False)
    left.text(.035, .965, "fastest of the repeats; filled symbols: $N$ divisible by 6", transform=left.transAxes, fontsize=7, color=MUTED, va="top")
    # labels at the right-hand ends, pushed apart where the curves meet
    groups = (("glm", "glm_hll16", "glm_constch"), ("glm_hlld",), ("ct",), ("glm_ppm",), ("athenak_matched",), ("athenak_best",))
    names = {("glm", "glm_hll16", "glm_constch"): "GLM LLF, f16/HLL, const. $c_h$", ("glm", "glm_constch"): "GLM LLF, const. $c_h$"}
    if FIXED:              # the pale originals are not labelled
        groups = (("glm", "glm_constch"),) + tuple((m,) for m in FIXED) + (("athenak_matched",), ("athenak_best",))
    last_y = None
    for g in sorted((g for g in groups if all(m in ends for m in g)), key=lambda g: -max(ends[m] for m in g)):
        y = float(np.mean([ends[m] for m in g]))
        if last_y is not None and y > last_y/1.19:y = last_y/1.19
        last_y = y
        left.annotate(names.get(g, name(g[0])), (1.0, y), xycoords=("axes fraction", "data"), xytext=(7, 0), textcoords="offset points",
                      va="center", ha="left", fontsize=7.5, annotation_clip=False)
        left.plot([1.012], [y], marker="s", ms=3.0, color=color(g[0]), transform=left.get_yaxis_transform(), clip_on=False, zorder=5)
    left.set_title("(a) Speed", loc="left", pad=4)

    # (b) time to solution of the same problem
    test, n = "orszag_tang_3d", 512
    rows = [("One H100", ON_GPU), (f"{sweep_data.plan.estimate.cpu_ranks(n, 3)} CPU cores", ("ramses_matched", "ramses_best", "athenapp_matched", "athenapp_best"))]
    y = 0.0;yt, yl = [], []
    for head, methods in rows:
        right.text(-.02, y, head, transform=right.get_yaxis_transform(), fontsize=7.5, color=MUTED, va="center", ha="right", style="italic")
        y += 1.0
        for m in methods:
            meta = sw.meta(test, m, n) or {};state = sw.state_of(test, m, n);bad = sw.went_bad(test, m, n)
            yt.append(y);yl.append(name(m));right.axhline(y, color=RULE, lw=.5, zorder=0)
            sec, approx = solve_seconds(sw, test, m, n) if state == "done" and bad is None else (None, False)
            if sec:
                hollow = pc.STYLE[m][4] != "x"
                right.plot([sec/60], [y], marker=pc.STYLE[m][4], color=color(m), ms=4.6, markeredgewidth=1.0, alpha=.45 if approx else 1,
                           markerfacecolor="white" if hollow else color(m), zorder=3)
                right.annotate(("$\\approx$" if approx else "") + clock(sec), (sec/60, y), xytext=(6, 0), textcoords="offset points", va="center", ha="left", fontsize=7)
            else:
                why = (f"not finite after $t = {bad:.1f}$" if bad is not None else "being rerun" if state in ("redo", "open")
                       else f"stopped at $t = {float(meta.get('time_reached') or 0):.1f}$" if state == "stopped" else "no result")
                right.text(.04, y, why, transform=right.get_yaxis_transform(), fontsize=7, color=MUTED, va="center", ha="left")
            y += 1.0
        y += .5
    right.set_yticks(yt);right.set_yticklabels(yl);right.set_ylim(y - .9, -.7);right.set_xscale("log");right.set_xlim(10, 1500)
    right.set_xticks([10, 30, 60, 180, 600]);right.set_xticklabels(["10 min", "30 min", "1 h", "3 h", "10 h"])
    right.xaxis.set_minor_locator(matplotlib.ticker.NullLocator());right.tick_params(axis="y", length=0)
    for side in ("top", "right", "left"):right.spines[side].set_visible(False)
    right.set_xlabel(f"time to $t = {float(sw.configs[test]['t_end']):g}$")
    right.text(-.62, 1.0, f"(b) 3D Orszag–Tang at ${n}^3$", transform=right.transAxes, va="bottom", ha="left", fontsize=8.5)
    return fig


# ---------------------------------------------------------------- robustness
# (group, ((test, label, indent), ...)); a test with several seeds gets one row per seed.
TESTS = (("Smooth waves", (("uniform", "Uniform state", 0), ("entropy", "Entropy wave", 0), ("alfven", "Alfvén wave", 0),
                           ("alfven_oblique", "Alfvén wave, oblique to the grid", 0), ("fast_wave", "Fast wave, tilted", 0),
                           ("slow_wave", "Slow wave, tilted", 0))),
         ("Field advection", (("field_loop_novz", "Field loop", 0), ("field_loop", r"Field loop, $v_z \neq 0$", 0), ("field_loop_3d", "Field loop, 3D", 0))),
         ("Shocks", (("brio_wu", "Brio–Wu shock tube", 0), ("brio_wu_rotated", "Brio–Wu, rotated", 0), ("toth", "Tóth shock tube", 0), ("rotor", "Rotor", 0),
                     ("orszag_tang", "Orszag–Tang", 0), ("orszag_tang_3d", "Orszag–Tang, 3D", 0),
                     ("blast_2d_b0", r"Blast 2D, $B = 0$", 0), ("blast_2d_b50", r"Blast 2D, $B = 50$", 0), ("blast_2d_b100", r"Blast 2D, $B = 100$", 0),
                     ("blast_3d_b0", r"Blast 3D, $B = 0$", 0), ("blast_3d_b50", r"Blast 3D, $B = 50$", 0), ("blast_3d_b100", r"Blast 3D, $B = 100$", 0))),
         ("Shear and reconnection", (("kh_uniform", "Kelvin–Helmholtz, uniform field", 0), ("kh_localized", "Kelvin–Helmholtz, confined field", 0),
                                     ("kh_localized_dtjump", "with a sudden timestep change", 1), ("current_sheet", "Current sheet", 0),
                                     ("gem", "GEM reconnection", 0))),
         ("Decaying turbulence", (("decay", "Mach 2", 0), ("decay_supersonic", "Mach 9", 0))))
SLOTS = (32, 64, 128, 256, 512)
COLUMNS = (("glm", "GLM", (("glm", "LLF"), ("glm_hll16", "f16/\nHLL"), ("glm_hlld", "HLLD"), ("glm_ppm", "PPM"), ("glm_constch", "const.\n$c_h$"))),
           ("glm", "GLM, fixed", (("glm_fix_hll16", "f16/\nHLL"), ("glm_fct16", "f16,\ncell CT"), ("glm_fix_hlld", "HLLD"), ("glm_fix_ppm", "PPM"))),
           ("ct", "CT", (("ct_fix", "proto-\ntype"),)),
           ("athenak", "AthenaK", (("athenak_matched", "PLM/\nHLLE"), ("athenak_best", "PPM/\nHLLD"))),
           ("ramses", "RAMSES", (("ramses_matched", "HLL"), ("ramses_best", "HLLD"))),
           ("athenapp", "Athena++", (("athenapp_matched", "PLM/\nHLLE"), ("athenapp_best", "PPM/\nHLLD"))),
           ("arepo", "AREPO", (("arepo_moving", "moving\nmesh"), ("arepo_static", "static\nmesh"))),     # planar tests only
           ("gizmo", "GIZMO", (("gizmo_mfm", "MFM"),)))                                              # planar tests only
# With the rerun the fixed kernels take the columns of the originals they fix (the figure has no room for both); the
# originals' counts go under the key.
COLUMNS = tuple(c for c in COLUMNS if not c[1].endswith("fixed") and c[0] != "ct") if not FIXED else \
    tuple((f, t, tuple(v for v in vs if v[0] not in FADED)) for f, t, vs in COLUMNS if any(v[0] not in FADED for v in vs))
# The codes run after the sweep (sweep_data.NEWCODES, RAMSES2): their own figure, robustness_more (the first has no room).
COLUMNS_MORE = (("athenapk", "AthenaPK", (("athenapk_matched", "PLM/\nHLLE"), ("athenapk_best", "PPM/\nHLLD"))),
                ("cholla", "Cholla", (("cholla_plmc", "PLMC"), ("cholla_ppmc", "PPMC"))),
                ("pluto", "gPLUTO", (("pluto_ct_matched", "CT\nlinear"), ("pluto_ct_best", "CT\nparab."), ("pluto_glm_matched", "GLM\nlinear"),
                                     ("pluto_glm_best", "GLM\nparab."))),
                ("enzo", "Enzo", (("enzo_dedner", "Dedner"), ("enzo_ct", "CT"))),
                ("phantom", "Phantom", (("phantom_sph", "SPMHD"),)),
                ("ramses2", "RAMSES II, fp64", (("ramses2_matched", "HLL"), ("ramses2_best", "HLLD"), ("ramses2_uct", "UCT-\nHLLD"))),
                ("ramses2", "RAMSES II, fp32", (("ramses2f32_matched", "HLL"), ("ramses2f32_best", "HLLD"), ("ramses2f32_uct", "UCT-\nHLLD"))))
MARK_W, MARK_H, PITCH = .82, 1.22, 1.62      # a mark and the distance between rows, in units of the distance between grids


def tint(colour, amount=.5):
    c = np.array(matplotlib.colors.to_rgb(colour));return tuple(1 - amount*(1 - c))


def mark(ax, x, y, state, frac, colour):
    """One run: finished (solid), failed (the solver stopped or its state stopped being finite; the filled part is the part
    of the run it reached), being rerun (hatched), taken out (cross)."""
    x0, y0 = x - MARK_W/2, y - MARK_H/2
    if state == "done":ax.add_patch(Rectangle((x0, y0), MARK_W, MARK_H, facecolor=tint(colour), edgecolor="none"))
    elif state == "stopped":
        ax.add_patch(Rectangle((x0, y0), MARK_W*min(1.0, max(0.0, frac or 0.0)), MARK_H, facecolor=INK, edgecolor="none"))
        ax.add_patch(Rectangle((x0, y0), MARK_W, MARK_H, facecolor="none", edgecolor=INK, lw=.45))
    elif state in ("redo", "open", "unknown"):ax.add_patch(Rectangle((x0, y0), MARK_W, MARK_H, facecolor="white", edgecolor=MUTED, lw=.3, hatch="//////"))
    elif state == "skipped":ax.plot([x], [y], marker="x", ms=2.8, color=MUTED, markeredgewidth=.6)


def robustness_more(sw):
    """As robustness, for the codes run after the sweep: AthenaPK, Cholla, gPLUTO, Enzo, Phantom and RAMSES II."""
    return robustness(sw, COLUMNS_MORE, faded_note=False)


def robustness(sw, columns=None, faded_note=True):
    columns = columns or COLUMNS
    lookup = lambda key: sw.rows.get(key) or sw.newcodes.get(key) or sw.ramses2.get(key)
    t_end = {name: float(c["t_end"]) for name, c in sw.configs.items()}
    sweep_status.mark_nonfinite(sw.status, sw.nonfinite_parts(), t_end)       # codes that ran on after their state turned to NaN
    # columns: five grids per method
    xs, x = {}, 0.0;spans = []
    for fam, title, variants in columns:
        start = x
        for m, _ in variants:xs[m] = x;x += len(SLOTS) + 1.1
        spans.append((fam, title, start - .5, x - 1.1 - .5));x += .9
    width = x - .9 - 1.1
    # rows: one per test and seed
    rows, y = [], 0.0
    for group, tests in TESTS:
        rows.append(("head", group, y));y += PITCH
        for test, label, indent in tests:
            seeds = sw.seeds(test)
            for s in seeds:
                rows.append(("run", (test, s, label if len(seeds) == 1 else f"{label}, seed {seeds.index(s) + 1}", indent), y));y += PITCH
        y += .55
    height = y - .55 - PITCH
    label_w = 31.0;top, bottom = 9.2, 7.6 + 3.6*bool(FADED and faded_note)     # 2026-12-17: room for labels, heads, counts, a 2-line note
    unit = FULL/(label_w + width + 1.0)
    fig = plt.figure(figsize=(FULL, unit*(height + top + bottom)));ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(-label_w, width + 1.0);ax.set_ylim(height + bottom, -top);ax.axis("off")
    # column heads: the code, then its set-ups
    for fam, title, a, b in spans:
        ax.plot([a, b], [-6.4, -6.4], color=pc.FAMILY[fam], lw=1.6, solid_capstyle="butt")
        ax.text((a + b)/2, -6.75, title, ha="center", va="bottom", fontsize=8)
    for fam, title, variants in columns:
        for m, text in variants:ax.text(xs[m] + (len(SLOTS) - 1)/2, -1.1, text, ha="center", va="bottom", fontsize=6.4, linespacing=.95)
    done = {m: 0 for m in xs};planned = {m: 0 for m in xs}
    for kind, what, y in rows:
        if kind == "head":
            ax.text(-label_w + .3, y + .15, what, ha="left", va="center", fontsize=7.4, color=MUTED, style="italic");continue
        test, seed, label, indent = what
        ax.text(-label_w + 1.6 + 1.6*indent, y, label, ha="left", va="center", fontsize=6.9)
        for m in xs:
            for i, n in enumerate(SLOTS):
                row = lookup((test, m, n, seed))
                if row is None:continue
                planned[m] += 1;done[m] += row["state"] == "done"
                mark(ax, xs[m] + i, y, row["state"], row.get("frac"), pc.FAMILY[pc.STYLE[m][0]])
    yb = height + 2.6
    ax.plot([-label_w + .3, width], [yb - 1.9, yb - 1.9], color=INK, lw=.5)
    ax.text(-label_w + .3, yb, "Finished, of the runs planned", ha="left", va="center", fontsize=6.9)
    for m in xs:ax.text(xs[m] + (len(SLOTS) - 1)/2, yb, f"{done[m]}\n/{planned[m]}", ha="center", va="center", fontsize=6.2, linespacing=.95)
    # key
    yk = height + 5.8;x = -label_w + .7
    for i in range(len(SLOTS)):mark(ax, x + i, yk, "done", None, MUTED)
    # the key at the paper's small size, each entry placed after the measured width of the one before (2026-12-17)
    rend = fig.canvas.get_renderer();per_px = (width + 1.0 + label_w)/ax.get_window_extent(rend).width
    def key_text(x, text):
        t = ax.text(x, yk, text, ha="left", va="center", fontsize=SMALL_PT, gid="keep_size")
        return x + t.get_window_extent(rend).width*per_px
    x = key_text(x + len(SLOTS) + .1, r"$N = 32,\ 64,\ 128,\ 256,\ 512$") + 3.0
    for state, frac, text in (("done", None, "finished"), ("stopped", .45, "solver failed; filled part: how far it got"),
                              ("redo", None, "being rerun"), ("skipped", None, "taken out")):
        mark(ax, x, yk, state, frac, MUTED);x = key_text(x + 1.0, text) + 2.5
    if FADED and faded_note:          # the originals the fixed kernels replace in the columns
        counts = []
        for m in dict.fromkeys(sweep_data.FIXES[f] for f in FIXED if f.startswith("glm")):
            keys = [k for k in sw.rows if k[1] == m and k[2] in SLOTS and any(k[0] == t for _, ts in TESTS for t, *_ in ts)]
            counts.append(f"{name(m).replace(' (original)', '')} {sum(sw.rows[k]['state'] == 'done' for k in keys)}/{len(keys)}")
        ax.text(-label_w + .7, yk + 1.6, "GLM completion counts for the baseline kernels:\n" + ", ".join(counts) + ".",
                ha="left", va="top", fontsize=SMALL_PT, color=MUTED, linespacing=1.1, gid="keep_size")
    return fig, dict(done=done, planned=planned)


# ---------------------------------------------------------------- shared by the figures below
class Data:
    """What the functions of the Papers page (scripts/paper_*.py) expect of their `F` argument: the sweep, and its
    series and stop tests. Parts that are missing are not listed here; the panels simply leave them out."""
    series = pc.Figures.series;stopped = pc.Figures.stopped;why = pc.Figures.why

    def __init__(self, sw):
        self.sw = sw;self.notes = []

    def miss(self, *a, **k):
        pass


def marker_kw(m):
    return dict(marker=pc.STYLE[m][4], markeredgewidth=.9, markerfacecolor="white" if pc.STYLE[m][4] != "x" else color(m))


def curve(ax, x, y, m, markers=True, **kw):
    style = dict(color=color(m), linestyle=pc.STYLE[m][3]);style.update(marker_kw(m) if markers else {});style.update(kw)
    return ax.plot(x, y, **style)


def line_handles(methods, markers=True, extra=()):
    hs = [Line2D([], [], color=color(m), linestyle=pc.STYLE[m][3], label=name(m), **(marker_kw(m) if markers else {})) for m in methods]
    return hs + list(extra)


def panel_letter(ax, text, **kw):
    ax.set_title(text, loc="left", pad=4, **kw)


# ---------------------------------------------------------------- convergence
def convergence(sw):
    tests = (("entropy", "density_absolute_L1", "Entropy wave", r"$L_1$ error of $\rho$"),
             ("alfven", "magnetic_relative_L1", "Alfvén wave along $x$", r"relative $L_1$ error of $\mathbf{B}$"),
             ("alfven_oblique", "magnetic_relative_L1", "Alfvén wave oblique to the grid", r"relative $L_1$ error of $\mathbf{B}$"))
    fig, axes = plt.subplots(2, 3, figsize=(FULL, 4.25), sharex=True, gridspec_kw=dict(wspace=.36, hspace=.1, left=.075, right=.775, top=.94, bottom=.1))
    guide = dict(color=MUTED, lw=.6)
    for col, (test, key, title, ylabel) in enumerate(tests):
        for row, methods in enumerate((GPU, pc.OTHER + pc.AREPO + pc.GIZMO)):
            ax = axes[row, col];top = 0.0
            for m in methods:
                pts = [(n, final_error(sw, test, m, n, key)) for n in sw.grids(test, m)]
                pts = [(n, e) for n, e in pts if e]
                if not pts:continue
                ns, es = map(np.array, zip(*pts));curve(ax, ns, es, m)
                if es[0] > 1e-5:top = max(top, es[0])          # the guides start above the curves that converge
            ax.set_xscale("log");ax.set_yscale("log");ticks(ax)
            ax.set_xticks([32, 64, 128, 256, 512]);ax.set_xticklabels(["32", "64", "128", "256", "512"]);ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
            if top:                                                    # slopes -1 and -2 from above the first point
                ns = np.array([32.0, 512.0])
                ax.plot(ns, 2.2*top*(32/ns), ls=(0, (1, 2)), **guide);ax.plot(ns, 2.2*top*(32/ns)**2, ls=(0, (4, 2)), **guide)
            if row == 0:ax.set_title(title, pad=4)
            else:ax.set_xlabel("$N$")
            ax.set_ylabel(ylabel, labelpad=2)
    slopes = [Line2D([], [], ls=(0, (1, 2)), label=r"$\propto N^{-1}$", **guide), Line2D([], [], ls=(0, (4, 2)), label=r"$\propto N^{-2}$", **guide)]
    for row, methods in enumerate((GPU, pc.OTHER + pc.AREPO + pc.GIZMO)):
        box = axes[row, -1].get_position()
        fig.legend(handles=line_handles(methods, extra=slopes), loc="center left", bbox_to_anchor=(.785, (box.y0 + box.y1)/2), handlelength=2.6)
    return fig


# ---------------------------------------------------------------- leakage into a field-free region
def leakage(sw):
    import paper_tomida as pt
    from matplotlib.colors import LogNorm
    F = Data(sw);test = "kh_localized";n = 512
    fig = plt.figure(figsize=(FULL, 4.55))
    # (a) maps of |B| at t = 3
    shown = (("athenak_reference", "Reference ($4096^2$)"), ("athenak_matched", "AthenaK PLM/HLLE"), ("glm", "GLM LLF"), ("glm_hlld", "GLM HLLD"), ("ct", "CT prototype"))
    if FIXED:                  # the cell-centred CT option is the fix for the leak
        shown = shown[:3] + (("glm_fct16", "GLM f16, cell CT (fixed)"), ("ct_fix", "CT prototype"))
    lo, hi = pt.KH[test]["b"];w = .158;gap = .012;x0 = .055;y0 = .615;h = w*FULL/4.55;im = None
    for i, (m, title) in enumerate(shown):
        ax = fig.add_axes([x0 + i*(w + gap), y0, w, h]);ax.set_xticks([]);ax.set_yticks([])
        for sp in ax.spines.values():sp.set_linewidth(.5)
        u = sw.ref_field(test, m, n, "end") if m in sweep_data.REFERENCES else sw.field(test, m, n, "end")
        ax.set_title(title, pad=3, fontsize=8)
        if u is None:
            ax.text(.5, .5, "not here", transform=ax.transAxes, ha="center", va="center", color=MUTED, fontsize=7);continue
        im = pc.show(ax, np.clip(pc.bmag(u), lo, hi), cmap=pt.B_MAP, norm=LogNorm(lo, hi))
        for cx in (pt.CORE[0], pt.CORE[0] + 1):                         # where the leak is measured (the disc wraps in x)
            ax.add_patch(plt.Circle((cx, pt.CORE[1]), pt.CORE[2], fill=False, ec=pc.ARROW_ON_MAGNETIC, lw=.8))
        ax.set_xlim(0, 1);ax.set_ylim(0, 1)
        if i == 0:ax.set_ylabel(f"$|\\mathbf{{B}}|$ at $t = 3$, ${n}^2$", labelpad=3)
    if im is not None:
        cax = fig.add_axes([x0 + 5*(w + gap) + .002, y0, .011, h]);cb = fig.colorbar(im, cax=cax);cb.outline.set_linewidth(.5)
        cb.ax.tick_params(labelsize=7, length=2, width=.5);cb.set_label(r"$|\mathbf{B}|$", labelpad=2)
    fig.text(.012, y0 + h + .028, "(a)", fontsize=8.5)
    # (b) the field inside the field-free vortex over the reference's, against resolution
    ax = fig.add_axes([.075, .1, .3, .4]);grids = (64, 128, 256, 512);vals, ref, first = pt.core_table(F, test, grids, methods=ALL)
    ax.axhline(1, color=pc.REFERENCE_INK, lw=1.8, alpha=.5)
    for m in ALL:
        pts = sorted((g, v/ref[g]) for g, v in vals.get(m, {}).items() if g in ref and sw.state_of(test, m, g) != "stopped")
        if pts:curve(ax, *zip(*pts), m)
    ax.set_xscale("log");ax.set_yscale("log");ax.set_xticks(list(grids));ax.set_xticklabels([str(g) for g in grids]);ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_xlabel("$N$");ax.set_ylabel("field in the field-free vortex / reference", labelpad=2);ticks(ax);panel_letter(ax, "(b)")
    # (c) the cleaning variable through a sudden timestep change
    jt = "kh_localized_dtjump";nj = 256;zoom = (2.995, 3.06);cx = fig.add_axes([.475, .1, .25, .4]);t0 = float(sw.configs[jt]["dt_jump"][0])
    cx.axvline(t0, color=MUTED, lw=.6, ls=(0, (4, 3)));last = zoom[0]
    for m in (m for m in GPU if m.startswith("glm")):
        sr = pt.with_dense(F, jt, m, nj, "psi_max")
        if sr is None:continue
        t, v = sr;keep = (v > 0) & (t >= zoom[0]) & (t <= zoom[1])
        if keep.any():curve(cx, t[keep], v[keep], m, markers=False);last = max(last, float(t[keep].max()))
    cx.set_yscale("log");cx.set_xlim(zoom[0], min(zoom[1], last + .1*(last - zoom[0])))     # the dense outputs end soon after the jump
    cx.set_xlabel("$t$");cx.set_ylabel(r"largest $|\psi|$, $%d^2$" % nj, labelpad=2);ticks(cx);panel_letter(cx, "(c)")
    cx.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(.01))
    cx.annotate(r"$\Delta t \to \Delta t/40$", (t0, .93), xycoords=("data", "axes fraction"), xytext=(4, 0), textcoords="offset points", fontsize=7, color=MUTED, va="top")
    ref_h = Line2D([], [], color=pc.REFERENCE_INK, lw=1.8, alpha=.5, label="reference")
    fig.legend(handles=line_handles(ALL, extra=[ref_h]), loc="center left", bbox_to_anchor=(.745, .3), handlelength=2.6, fontsize=7)
    return fig


# ---------------------------------------------------------------- accuracy on every planar test
# (test, label, error): the density error, except where the density does not change (waves, loop) or the field is the
# point (GEM). The errors are those of scripts/test_diagnostics.py: against the exact answer where there is one,
# otherwise against a time-matched AthenaK reference block-averaged to the run's grid.
ACCURACY = (("entropy", "Entropy wave", "density"), ("alfven", "Alfvén wave", "magnetic"), ("alfven_oblique", "Alfvén wave, oblique", "magnetic"),
            ("field_loop_novz", "Field loop", "magnetic"), ("brio_wu", "Brio–Wu", "density"), ("brio_wu_rotated", "Brio–Wu at 45°", "density"),
            ("orszag_tang", "Orszag–Tang", "density"), ("rotor", "Rotor", "density"), ("blast_2d_b0", "Blast, $B = 0$", "density"),
            ("blast_2d_b50", "Blast, $B = 50$", "density"), ("blast_2d_b100", "Blast, $B = 100$", "density"),
            ("kh_uniform", "Kelvin–Helmholtz", "density"), ("current_sheet", "Current sheet", "density"), ("gem", "GEM", "magnetic"))
MATCHED = ("athenak_matched", "ramses_matched", "athenapp_matched")     # the same-order CT set-ups: the yardstick
ABEL = ("glm", "glm_hlld", "glm_hll16", "glm_ppm", "glm_constch", "ct") + FIXED
CONTEXT = ("athenak_best", "ramses_best", "athenapp_best", "arepo_moving", "gizmo_mfm")


def endpoint_errors(test, n, kind):
    """{method: relative L1 error at the end time} at grid n, seed 42, from the test's diagnostics (data.json)."""
    import json
    path = sweep_data.ROOT/"progress"/"media"/"analysis"/test/"data.json"
    if not path.is_file():return {}
    d = json.loads(path.read_text());tend = float(d["config"]["t_end"]);key = f"{kind}_relative_L1";out = {}
    finished = {(r["method"], r["N"]) for r in d.get("runs", []) if r.get("seed", 42) == 42 and r.get("status") == "complete"}
    for e in d.get("diagnostics", []):
        if e.get("N") != n or e.get("seed", 42) != 42 or (e["method"], n) not in finished:continue
        from planar_start import excluded
        if excluded(test,e["method"]):continue
        if e["method"] == "mhdale_ale":
            from ale_paper_audit import eligible
            if not eligible("baseline", test, n):continue
        errs = [x for x in (e.get("errors") or []) if x.get("values", {}).get(key) is not None]
        if errs and abs(errs[-1]["time"] - tend) <= 1e-3*max(1.0, tend) and np.isfinite(errs[-1]["values"][key]) and errs[-1]["values"][key] > 0:
            out[e["method"]] = float(errs[-1]["values"][key])
    return out


def accuracy(sw):
    fig, axes = plt.subplots(1, 2, figsize=(FULL, 4.3), sharey=True)
    rows = list(range(len(ACCURACY)))[::-1];kept = {};top = [40.0]
    for ax, n in zip(axes, (256, 512)):
        ax.axvspan(1/1.25, 1.25, color=pc.PANEL, lw=0);ax.axvline(1, color=MUTED, lw=.7)
        for y, (test, label, kind) in zip(rows, ACCURACY):
            err = endpoint_errors(test, n, kind);base = [err[m] for m in MATCHED if m in err]
            if len(base) < 2:continue
            ref = statistics.median(base);kept.setdefault(n, []).append(test)
            for k, m in enumerate(CONTEXT + ABEL):
                if m not in err:continue
                off = (k - (len(CONTEXT) + len(ABEL) - 1)/2)*.055
                top.append(err[m]/ref)
                ax.plot(err[m]/ref, y + off, ls="", color=color(m), alpha=.45 if m in CONTEXT else 1, ms=3.8 if m in ABEL else 3.2, **marker_kw(m))
        ax.set_xscale("log");ax.set_title(f"${n}^2$", pad=4);ax.grid(False)
        ax.set_xlabel("error / median of the same-order CT codes");ticks(ax)
    for ax in axes:ax.set_xlim(.08, 1.6*max(top))
    axes[0].set_yticks(rows);axes[0].set_yticklabels([label for _, label, _ in ACCURACY]);axes[0].set_ylim(-.7, len(ACCURACY) - .3)
    for ax in axes:ax.tick_params(axis="y", length=0)
    hs = line_handles(ABEL, markers=True) + [Line2D([], [], ls="", color=color(m), alpha=.45, label=name(m), **marker_kw(m)) for m in CONTEXT]
    for h in hs:h.set_linestyle("")
    fig.legend(handles=hs, loc="lower center", ncol=5, bbox_to_anchor=(.5, -.01), fontsize=7, handletextpad=.3, columnspacing=1.2)
    fig.tight_layout(rect=(0, .11, 1, 1))
    return fig


# ---------------------------------------------------------------- two tests of the divergence constraint
def divergence(sw):
    import paper_stone as ps
    F = Data(sw);shock, ns = "brio_wu_rotated", 256;loop, nl = "field_loop", 128
    fig, (a, b) = plt.subplots(1, 2, figsize=(FULL, 3.0), sharey=True, gridspec_kw=dict(wspace=.07, left=.2, right=.985, top=.9, bottom=.16))
    gamma = ps.gamma_of(sw, shock);rows = list(ALL);y = {m: i + (i >= len(GPU))*.6 for i, m in enumerate(rows)}
    for ax in (a, b):
        for m in rows:ax.axhline(y[m], color=RULE, lw=.5, zorder=0)
    for m in rows:
        u = sw.field(shock, m, ns, "end")
        if u is not None:
            xi, q = ps.normal_profile(u, gamma);mean, lo, hi = q["bn"]
            a.plot([max(abs(lo.min() - .75), abs(hi.max() - .75))], [y[m]], color=color(m), ms=4.6, ls="", **marker_kw(m))
        else:a.text(.03, y[m], F.why(shock, m, ns).replace("\n", " "), transform=a.get_yaxis_transform(), fontsize=6.5, color=MUTED, va="center")
        sr = F.series(loop, m, nl, "bz_rms")
        if sr is not None and len(sr[1]) and not F.stopped(loop, m, nl):
            b.plot([max(sr[1][-1]/ps.B0, 1e-16)], [y[m]], color=color(m), ms=4.6, ls="", **marker_kw(m))
        else:b.text(.03, y[m], F.why(loop, m, nl).replace("\n", " "), transform=b.get_yaxis_transform(), fontsize=6.5, color=MUTED, va="center")
    for ax in (a, b):
        ax.set_xscale("log");ax.tick_params(axis="y", length=0)
        for side in ("top", "right", "left"):ax.spines[side].set_visible(False)
    a.set_yticks([y[m] for m in rows]);a.set_yticklabels([name(m) for m in rows]);a.set_ylim(max(y.values()) + .7, -.7)
    a.set_xlabel(r"largest $|B_\parallel - 0.75|$");b.set_xlabel(r"rms $B_z/B_0$ at $t = 2$")
    panel_letter(a, f"(a) Rotated shock tube, ${ns}^2$: field along the shock normal");panel_letter(b, f"(b) Field loop with $v_z \\neq 0$, ${nl}^2$: out-of-plane field")
    return fig


# ---------------------------------------------------------------- advection of a field loop
def field_loop(sw):
    import paper_stone as ps
    F = Data(sw)
    fig, (a, b) = plt.subplots(1, 2, figsize=(FULL, 3.5 if FIXED else 2.85), gridspec_kw=dict(wspace=.26, left=.075, right=.745, top=.92, bottom=.13))
    fit = dict(color=pc.REFERENCE_INK, lw=1.0, ls=(0, (4, 2)))
    for ax, test, n, curve_fit, title in ((a, "field_loop_novz", 64, ps.FIT_2005, "(a) Loop in the plane, $64^2$"), (b, "field_loop_3d", 128, ps.FIT_2008[128], "(b) Inclined loop, $128^3$")):
        for m in ALL:
            sr = F.series(test, m, n, "magnetic")
            if sr is None:continue
            t, e = sr;curve(ax, t, e/e[0], m, markers=False)
            if F.stopped(test, m, n):ax.plot(t[-1], e[-1]/e[0], marker="x", color=color(m), ms=4, mew=1)
        t = np.linspace(0, float(sw.configs[test]["t_end"]), 200);ax.plot(t, ps.fit_curve(t, curve_fit), **fit)
        ax.set_xlabel("$t$");ax.set_ylabel("magnetic energy / initial", labelpad=2);ax.set_xlim(0, t[-1]);ticks(ax);panel_letter(ax, title)
    extra = [Line2D([], [], label="Gardiner & Stone (2005, 2008):\ntheir fits at these grids", **fit)]
    fig.legend(handles=line_handles(ALL, markers=False, extra=extra), loc="center left", bbox_to_anchor=(.755, .53), handlelength=2.6, fontsize=7)
    return fig


# ---------------------------------------------------------------- decaying supersonic turbulence
def turbulence(sw):
    import paper_kritsuk as pk
    F = Data(sw);n = 512;frame = int(sw.frames(pk.TEST)) - 1;t_end = float(sw.configs[pk.TEST]["t_end"])
    fig, axes = plt.subplots(2, 2, figsize=(FULL, 4.6), gridspec_kw=dict(wspace=.27, hspace=.3, left=.085, right=.745, top=.95, bottom=.1))
    drawn = []
    for m in ALL:
        mo = pk.moments(F, m, n)
        if mo is None or F.stopped(pk.TEST, m, n) or mo["t"][-1] < t_end*(1 - 1e-6):continue      # runs that reach the end
        drawn.append(m)
        curve(axes[0, 0], mo["t"], mo["ek"], m, markers=False);curve(axes[0, 1], mo["t"], mo["em"], m, markers=False)
        sp = pk.spectrum(F, m, n, frame)
        if sp is None:continue
        k = sp["k"];keep = k <= n/2
        curve(axes[1, 0], k[keep], 2*sp["v"][keep]*k[keep]**(5/3), m, markers=False);curve(axes[1, 1], k[keep], 2*sp["b"][keep], m, markers=False)
    for ax, lab, letter in ((axes[0, 0], r"$\langle u^2\rangle/2$", "(a)"), (axes[0, 1], r"$\langle B^2\rangle/2$", "(b)")):
        ax.set_yscale("log");ax.set_xlim(0, t_end);ax.set_xlabel("$t$");ax.set_ylabel(lab, labelpad=2);ticks(ax);panel_letter(ax, letter)
    for ax, lab, letter in ((axes[1, 0], r"$k^{5/3}P(u, k)$", "(c)"), (axes[1, 1], r"$P(B, k)$", "(d)")):
        ax.set_xscale("log");ax.set_yscale("log");ax.set_xlim(1, n/2);ax.set_xlabel(r"$k/k_{\min}$");ax.set_ylabel(lab + f", $t = {t_end:g}$", labelpad=2);ticks(ax);panel_letter(ax, letter)
        ys = np.concatenate([l.get_ydata() for l in ax.lines]) if ax.lines else np.array([1.0]);ys = ys[np.isfinite(ys) & (ys > 0)]
        if ys.size:ax.set_ylim(max(ys.min(), ys.max()*10**-5.5)/1.5, ys.max()*2)
    fig.legend(handles=line_handles(drawn, markers=False), loc="center left", bbox_to_anchor=(.755, .55), handlelength=2.6, fontsize=7, title=f"${n}^3$, to $t = {t_end:g}$", title_fontsize=7.5)
    return fig


# ---------------------------------------------------------------- AREPO: moving and static mesh
def arepo_steps(sw, test, n, label="arepo_static"):
    """(time, timestep) at every synchronisation point of an AREPO run, from its own log; None when the log is not here
    (it is fetched for the runs AREPO ended itself)."""
    p = sw.path(test, label, n, "arepo.log")
    if p is None or not p.is_file():return None
    rows = re.findall(r"Sync-Point \d+, Time: ([-+0-9.eE]+), (?:Redshift: [-+0-9.eE]+, )?Systemstep: ([-+0-9.eE]+)", p.read_text(errors="replace"))
    if not rows:return None
    a = np.array(rows, dtype=float);return a[:, 0], a[:, 1]


def arepo(sw):
    F = Data(sw);ochre = pc.FAMILY["arepo"]
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(FULL, 2.75), gridspec_kw=dict(wspace=.36, left=.075, right=.985, top=.9, bottom=.3))
    # (a) the field loop in the plane: magnetic energy over its initial value, static mesh at four grids, moving mesh
    test = "field_loop_novz";grids = (64, 128, 256, 512);shade = dict(zip(grids, pc.shades("arepo_static", len(grids))))
    for n in grids:
        sr = F.series(test, "arepo_static", n, "magnetic")
        if sr is None:continue
        t, e = sr;a.plot(t, e/e[0], color=shade[n], lw=1.1)
        if F.stopped(test, "arepo_static", n):a.plot(t[-1], e[-1]/e[0], marker="x", color=shade[n], ms=4.5, mew=1.1)
        a.annotate(f"${n}^2$", (t[-1], e[-1]/e[0]), xytext=(3, 0), textcoords="offset points", fontsize=6.5, color=shade[n], va="center")
    sr = F.series(test, "arepo_moving", 256, "magnetic")
    if sr is not None:a.plot(sr[0], sr[1]/sr[1][0], color=INK, lw=1.1, ls=(0, (4, 2)))
    a.set_yscale("log");a.set_xlim(0, 2.5);a.set_xticks([0, .5, 1, 1.5, 2]);a.set_xlabel("$t$");a.set_ylabel("magnetic energy / initial", labelpad=2);ticks(a)
    panel_letter(a, "(a) Field loop advection")
    # (b) the timestep of the static-mesh runs AREPO ended itself, over its first value, against the part of the run done
    stopped = [(t, n) for (t, l, n, s), r in sw.arepo.items() if l == "arepo_static" and r["state"] == "stopped"]
    names = dict(orszag_tang="Orszag–Tang", field_loop="Field loop, $v_z \\neq 0$", field_loop_novz="Field loop", current_sheet="Current sheet")
    styles = dict(orszag_tang="-", field_loop=(0, (1, 1)), field_loop_novz=(0, (4, 2)), current_sheet="-.")
    drawn = []
    for t_, n in sorted(stopped):
        st = arepo_steps(sw, t_, n)
        if st is None:continue
        t, dt = st;keep = dt > 0;t, dt = t[keep], dt[keep];dt0 = np.median(dt[:max(5, len(dt)//50)])
        pick = np.unique(np.r_[np.arange(0, len(t), max(1, len(t)//400)), np.arange(max(0, len(t) - 400), len(t))])      # thin the line, keep its end
        b.plot(t[pick]/float(sw.configs[t_]["t_end"]), dt[pick]/dt0, color=INK if n == 256 else ochre, ls=styles.get(t_, "-"), lw=1.0)
        if t_ not in drawn:drawn.append(t_)
    b.set_yscale("log");b.set_xlim(0, 1);b.set_xlabel("time / length of the run");b.set_ylabel("timestep / first timestep", labelpad=2);ticks(b)
    panel_letter(b, "(b) Static mesh: runs that stopped")
    hb = [Line2D([], [], color=MUTED, ls=styles[t_], lw=1.0, label=names.get(t_, t_)) for t_ in drawn]
    hb += [Line2D([], [], color=INK, lw=1.0, label="$256^2$"), Line2D([], [], color=ochre, lw=1.0, label="$512^2$")]
    # (c) AREPO's own measure of the divergence of B at the last output, against the grid
    tests = (("orszag_tang", "Orszag–Tang", "o"), ("rotor", "Rotor", "s"), ("blast_2d_b50", "Blast, $B = 50$", "D"), ("kh_uniform", "Kelvin–Helmholtz", "v"))
    for m in pc.AREPO:
        for test, title, marker in tests:
            pts = []
            for n in sw.grids(test, m):
                p = sw.path(test, m, n, "arepo_divergence.csv")
                d = sweep_data.read_csv(p) if p is not None and p.is_file() and sw.state_of(test, m, n) == "done" else None
                if d is not None:pts.append((n, d["normalized_div_rms"][-1]))
            if pts:c.plot(*zip(*pts), color=ochre if m == "arepo_moving" else MUTED, ls=pc.STYLE[m][3], marker=marker, markeredgewidth=.9,
                          markerfacecolor="white", lw=1.0)
    c.set_xscale("log");c.set_yscale("log");c.set_xticks([32, 64, 128, 256, 512]);c.set_xticklabels(["32", "64", "128", "256", "512"])
    c.xaxis.set_minor_locator(matplotlib.ticker.NullLocator());c.set_xlabel("$N$");c.set_ylim(1e-3, 1e-1)
    c.set_ylabel(r"rms $|\nabla\!\cdot\!\mathbf{B}|\,\Delta x\,/\,$rms $|\mathbf{B}|$", labelpad=2);ticks(c);panel_letter(c, "(c) Divergence of $\\mathbf{B}$, end of run")
    hc = [Line2D([], [], color=ochre, ls=pc.STYLE["arepo_moving"][3], lw=1.0, label="moving mesh"), Line2D([], [], color=MUTED, ls=pc.STYLE["arepo_static"][3], lw=1.0, label="static mesh")]
    hc += [Line2D([], [], color=MUTED, ls="", marker=mk, markerfacecolor="white", markeredgewidth=.9, label=title) for _, title, mk in tests]
    ha = [Line2D([], [], color=shade[256], lw=1.1, label="static mesh"), Line2D([], [], color=INK, lw=1.1, ls=(0, (4, 2)), label="moving mesh, $256^2$"),
          Line2D([], [], color=shade[256], ls="", marker="x", mew=1.1, ms=4.5, label="AREPO stopped")]
    for ax, hs, ncol in ((a, ha, 1), (b, hb, 2), (c, hc, 2)):
        box = ax.get_position()
        fig.legend(handles=hs, loc="upper center", bbox_to_anchor=((box.x0 + box.x1)/2, .185), ncol=ncol, fontsize=6.5, handlelength=2.2, columnspacing=1.0, labelspacing=.3)
    return fig


# ---------------------------------------------------------------- accuracy for the time: order against grid
WP_TESTS = (("alfven_oblique", "Alfvén wave, oblique"), ("brio_wu_rotated", "Brio–Wu at 45°"), ("orszag_tang", "Orszag–Tang"),
            ("rotor", "Rotor"), ("kh_uniform", "Kelvin–Helmholtz"), ("field_loop_3d", "Field loop, 3D"))
WP_SHOW = ("glm", "glm_fix_hll16", "glm_fix_hlld", "athenak_matched", "athenak_best", "athenapp_best", "athenapk_best", "cholla_ppmc",
           "pluto_ct_best", "ramses_best", "ramses2_uct", "ramses2f32_uct", "enzo_ct", "castro_ppm")


# Every test of the time to accuracy (lyxia, 2026-12-17: Figure 10 "is probably my favorite ... can we add all the other
# tests to it too?"; before: the six of WP_TESTS), by family
WP_ALL = (("entropy", "Entropy wave"), ("alfven", "Alfvén wave"), ("alfven_oblique", "Alfvén wave, oblique"), ("fast_wave", "Fast wave"),
          ("slow_wave", "Slow wave"), ("field_loop_novz", "Field loop"), ("field_loop_3d", "Field loop, 3D"), ("brio_wu", "Brio–Wu"),
          ("brio_wu_rotated", "Brio–Wu at 45°"), ("toth", "Tóth shock tube"), ("blast_2d_b0", "Blast, $B = 0$"), ("blast_2d_b50", "Blast, $B = 50$"),
          ("orszag_tang", "Orszag–Tang"), ("rotor", "Rotor"), ("kh_uniform", "Kelvin–Helmholtz"), ("current_sheet", "Current sheet"), ("gem", "GEM"))


def work_precision(sw, *, own=False):
    """Error at the end against the cost of the run at each code's full speed (scripts/work_precision.py), one point per
    grid, on every test of the time to accuracy; the dotted line is the test's yardstick, the error AthenaK PLM/HLLE
    reaches at 256^2. 4 x 5 panels, the legend in the last row's three empty slots."""
    import work_precision as wp
    rows = wp.table(sw)
    if own:
        import csv
        # Build the paired endpoints with scripts/reference_cost.py. Use the
        # original costs and targets so only the comparison field changes.
        with (wp.ANALYSIS.parent/"main-figures"/"reference_cost.csv").open() as f:
            paired = {(r["test"], r["setup"], int(r["N"])):float(r["own512"]) for r in csv.DictReader(f)}
        # Full 3D end states are kept on Sherlock. Only their magnetic
        # differences need to travel (sherlock_moretests/loop_own.sbatch).
        loop_file = wp.ANALYSIS/"field_loop_3d_own.csv"
        if loop_file.is_file():
            with loop_file.open() as f:
                for r in csv.DictReader(f):
                    key = ("field_loop_3d", r["setup"], int(r["N"]))
                    if key[1] not in WP_SHOW:continue
                    if key in paired:raise ValueError(f"Multiple endpoints for {key}")
                    paired[key] = float(r["own512"])
    assert len(WP_ALL) == 17 and {t for t, _ in WP_ALL} == {t for t, _ in wp.RANKED_TESTS}
    fig, axes = plt.subplots(5, 4, figsize=(FULL, 8.4), gridspec_kw=dict(wspace=.27, hspace=.33, left=.105, right=.99, top=.975, bottom=.06))
    for ax, (test, title) in zip(axes.flat, WP_ALL):
        row = rows.get(test)
        if own and test == "field_loop_3d" and not loop_file.is_file():
            ax.axis("off")
            ax.set_title(title, pad=3)
            ax.text(.5, .5, "No full-volume\nself-reference", ha="center", va="center", color=MUTED, transform=ax.transAxes)
            continue
        if not row:ax.set_visible(False);continue
        for m in WP_SHOW:
            x = row["methods"].get(m)
            if not x:continue
            pts = x["points"]
            if own:
                pts = [(n, paired[test,m,n], c) for n, _, c in pts if (test,m,n) in paired]
            if pts:curve(ax, [c for _, _, c in pts], [e for _, e, _ in pts], m)
        ax.axhline(row["eps"], color=MUTED, lw=.7, ls=(0, (1, 2)), zorder=0)
        ax.set_xscale("log");ax.set_yscale("log");ticks(ax);ax.set_title(title, pad=3)
        for axis in (ax.xaxis, ax.yaxis):       # a few labelled decades; no labels on the minor ticks of narrow ranges
            axis.set_major_locator(matplotlib.ticker.LogLocator(numticks=4));axis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    for ax in axes.flat[len(WP_ALL):]:ax.axis("off")
    fig.text(.004, .53, r"relative $L_1$ error", rotation=90, ha="left", va="center")
    fig.text(.54, .008, "cost (s): one H100, or 128 CPU cores", ha="center", va="bottom")
    leg_ax = fig.add_axes([axes[4, 1].get_position().x0, axes[4, 1].get_position().y0 - .01,
                           axes[4, 3].get_position().x1 - axes[4, 1].get_position().x0, axes[4, 1].get_position().height + .02]);leg_ax.axis("off")
    leg_ax.legend(handles=line_handles(WP_SHOW, extra=[Line2D([], [], color=MUTED, lw=.7, ls=(0, (1, 2)), label="AthenaK PLM/HLLE at 256²")]),
                  loc="center", ncol=3, columnspacing=.8, handlelength=2.0, handletextpad=.4, fontsize=SMALL_PT, frameon=False)
    return fig


def work_precision_own(sw):
    """Each setup's 512² endpoint restricted to the measured grid."""
    return work_precision(sw, own=True)


WP_PAIR = {"order": ("o", True), "all": ("D", True), "solver": ("s", False), "precision": ("^", False)}      # marker, filled


def order_tradeoff(sw):
    """Per test and pair of set-ups (work_precision.PAIRS): (a) how many times less the higher set-up costs to reach the
    error of AthenaK PLM/HLLE at 256^2; (b) how many times fewer cells per side it needs. An arrow: the higher set-up
    reaches that error already on its coarsest grid (a lower bound)."""
    import work_precision as wp
    rows = wp.table(sw);tests = [t for t, _ in wp.TESTS if t in rows and t != "current_sheet"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(FULL, 4.3), sharey=True, gridspec_kw=dict(wspace=.08, left=.22, right=.99, top=.93, bottom=.25))
    off = np.linspace(-.28, .28, len(wp.PAIRS))
    for k, (kind, lo, hi, label) in enumerate(wp.PAIRS):
        mk, filled = WP_PAIR[kind];c = color(hi)
        for i, t in enumerate(tests):
            x, y = rows[t]["methods"].get(lo), rows[t]["methods"].get(hi)
            if not (x and y and x["cost"] and y["cost"]):continue
            for ax, v in ((a, x["cost"]/y["cost"]), (b, x["N"]/y["N"])):
                ax.plot(v, i + off[k], marker=">" if y["at_most"] else mk, ms=4.6, color=c, mfc=c if filled else "white", mew=.9, ls="")
    for ax, head in ((a, "(a) cost to the same error: lower set-up ÷ higher"), (b, "(b) cells per side: lower ÷ higher")):
        ax.axvline(1, color=MUTED, lw=.7);ax.set_xscale("log");ticks(ax);ax.set_title(head, loc="left", pad=4, fontsize=8.5)
        ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([.1, .3, 1, 3, 10, 30, 100] if ax is a else [.5, 1, 2, 4, 8]))
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"));ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        for i in range(len(tests)):ax.axhline(i + .5, color=RULE, lw=.4)
    a.set_yticks(range(len(tests)));a.set_yticklabels([__import__("build_benchmark").TEST_LABELS.get(t, t.replace("_", " ")) for t in tests]);a.set_ylim(len(tests) - .5, -.5)
    a.set_xlabel("← the lower set-up is cheaper · the higher set-up is cheaper →", fontsize=7.5)
    hs = [Line2D([], [], color=color(hi), marker=WP_PAIR[kind][0], ls="", mfc=color(hi) if WP_PAIR[kind][1] else "white", mew=.9, label=label)
          for kind, lo, hi, label in wp.PAIRS]
    hs.append(Line2D([], [], color=MUTED, marker=">", ls="", label="higher set-up already there on its coarsest grid"))
    fig.legend(handles=hs, loc="lower center", ncol=2, columnspacing=1.6, bbox_to_anchor=(.55, 0), fontsize=7)
    return fig


def factorial(sw):
    """The order x solver study (sherlock_order/, work_precision.GRID): in three codes, each of the four pairs of
    reconstruction (PLM, PPM) and Riemann solver (HLL-family, HLLD) at one integrator. Per test, (a) what PPM alone buys
    (at the HLL-family solver) and what HLLD alone buys (at PLM), as the cost to reach the error of AthenaK PLM/HLLE at
    256^2 (lower over higher; above 1 the change pays); (b) the same split of the error itself at 512^2 (256^2 where a
    code stopped short), which needs no cost model. K11 (sec. 6) could only correlate such design choices across codes."""
    import work_precision as wp
    rows = wp.table(sw);tests = [t for t, _ in wp.TESTS if t in rows and t != "current_sheet"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(FULL, 4.4), sharey=True, gridspec_kw=dict(wspace=.08, left=.22, right=.99, top=.93, bottom=.22))
    codes = [(name, cells, color(cells[-1] if cells[-1] in pc.STYLE else cells[0])) for name, cells in wp.GRID]
    off = np.linspace(-.27, .27, 2*len(codes))
    for c, (name, cells, col) in enumerate(codes):
        for i, t in enumerate(tests):
            g = wp.factorial(rows[t], cells);es = rows[t]["error_split"].get(name) or {}
            N = max(es, key=int) if es else None
            for j, (key, mk) in enumerate((("order_hll", "o"), ("solver_plm", "s"))):
                y = i + off[2*c + j]
                if g:a.plot(g[key], y, marker=">" if g["at_most"] else mk, ms=4.4, color=col, mfc=col if j == 0 else "white", mew=.9, ls="")
                if N:
                    v = es[N][key];off_scale = v > 250           # Athena++ PPM on the smooth waves: 10^4 and more
                    b.plot(min(v, 250), y, marker=">" if off_scale else mk, ms=4.4, color=col, mfc=col if j == 0 else "white", mew=.9, ls="")
                    if off_scale:b.annotate(f"{v:.0e}".replace("e+0", "e").replace("e+", "e"), (250, y), xytext=(-6, 0), textcoords="offset points",
                                            ha="right", va="center", fontsize=6.5, color=col)
    for ax, head in ((a, "(a) cost to the target error: before ÷ after"), (b, "(b) error at the finest grid: before ÷ after")):
        ax.axvline(1, color=MUTED, lw=.7);ax.set_xscale("log");ticks(ax);ax.set_title(head, loc="left", pad=4, fontsize=8.5)
        ax.set_xlim(0.08, 300)
        ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([.1, .3, 1, 3, 10, 30, 100]))
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"));ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        for i in range(len(tests)):ax.axhline(i + .5, color=RULE, lw=.4)
    a.set_yticks(range(len(tests)));a.set_yticklabels([__import__("build_benchmark").TEST_LABELS.get(t, t.replace("_", " ")) for t in tests]);a.set_ylim(len(tests) - .5, -.5)
    a.set_xlabel("← the change costs more · the change pays →", fontsize=7.5)
    hs = [Line2D([], [], color=col, marker="o", ls="", mew=.9, label=f"{name.replace('Abel GLM', 'GLM kernel')}: PLM → PPM (HLL-family)") for name, _, col in codes]
    hs += [Line2D([], [], color=col, marker="s", ls="", mfc="white", mew=.9, label=f"{name.replace('Abel GLM', 'GLM kernel')}: HLL-family → HLLD (PLM)") for name, _, col in codes]
    fig.legend(handles=hs, loc="lower center", ncol=2, columnspacing=1.6, bbox_to_anchor=(.55, 0), fontsize=7)
    return fig


import manuscript_decay as _decay  # noqa: E402  (the Mach 9 decay test after Kritsuk et al. 2011, every code)


@__import__("functools").lru_cache(maxsize=None)
def _decay_out(sw):
    return _decay.analyse(sw)


def decay_rates(sw):
    return _decay.fig_rates(sw, _decay_out(sw))


def decay_dissipation(sw):
    return _decay.fig_dissipation(sw, _decay_out(sw))


def decay_bandwidth(sw):
    return _decay.fig_bandwidth(sw, _decay_out(sw))


FIGURES = dict(cost_vs_error=cost_vs_error, speed=speed, accuracy=accuracy, robustness=robustness, convergence=convergence, leakage=leakage,
               divergence=divergence, field_loop=field_loop, turbulence=turbulence, arepo=arepo,
               work_precision=work_precision, order_tradeoff=order_tradeoff,
               decay_rates=decay_rates, decay_dissipation=decay_dissipation, decay_bandwidth=decay_bandwidth, factorial=factorial, robustness_more=robustness_more)


# ---------------------------------------------------------------- driven turbulence, single precision, MHD-ALE (2026-11-18)
def driven(sw):
    """Driven turbulence (turb_results/summary.csv, seed means): (a) the effective Reynolds number against the target Mach
    number at 128^3 (open) and 256^3 (filled); (b) at 256^3, over RAMSES HLLC/MonCen with the corrected forcing."""
    import csv
    rows = [r for r in csv.DictReader(open(sweep_data.ROOT/"turb_results"/"summary.csv")) if r["status"] == "complete"]
    kind = lambda r: r["run"].split("-")[0] + "-" + r["method"]
    sets = (("ramses2-uct", "RAMSES II UCT-HLLD (MHD, $B=0$)", pc.color("ramses2_uct"), "D"),
            ("ramsesfix-best", "RAMSES HLLC, MonCen (hydro)", pc.color("ramses_best"), "s"),
            ("ramsesfix-matched", "RAMSES HLL, minmod (hydro)", pc.color("ramses_matched"), "v"),
            ("gpu-hydro", "GLM Euler kernel (hydro)", tint(pc.color("glm"), .35), "o"),
            ("gpu-glm", "GLM kernel (MHD, $B=0$)", pc.color("glm"), "^"))
    def mean_of(k, m, n):
        v = [float(r["re_eff"]) for r in rows if kind(r) == k and r["mach_target"] == str(m) and r["N"] == str(n)]
        return statistics.mean(v) if v else np.nan
    machs = (3, 10, 30, 50)
    fig, axs = plt.subplots(2, 1, figsize=(COLUMN, 4.6), layout="constrained", sharex=True, height_ratios=(1.4, 1))
    for k, label, c, mk in sets:
        for n, filled in ((128, False), (256, True)):
            y = [mean_of(k, m, n) for m in machs]
            axs[0].plot(machs, y, color=c, marker=mk, markerfacecolor=c if filled else "white", markeredgewidth=.9,
                        linestyle="-" if filled else ":", label=label if filled else None)
        ref = [mean_of("ramsesfix-best", m, 256) for m in machs]
        axs[1].plot(machs, [mean_of(k, m, 256)/r for m, r in zip(machs, ref)], color=c, marker=mk, markerfacecolor=c, markeredgewidth=.9)
    axs[0].set_xscale("log");axs[0].set_yscale("log");axs[0].set_ylabel(r"$\mathrm{Re}_{\rm eff}$")
    axs[0].set_xticks(machs);axs[0].set_xticklabels([str(m) for m in machs]);axs[0].minorticks_off()
    yt = (1000, 2000, 4000, 8000);axs[0].set_yticks(yt);axs[0].set_yticklabels([f"{y:,}" for y in yt]);axs[0].set_ylim(900, 9000)
    axs[0].legend(handles=[Line2D([], [], color=INK, marker="o", markerfacecolor=INK, label="$256^3$"),
                           Line2D([], [], color=INK, marker="o", markerfacecolor="white", linestyle=":", label="$128^3$")],
                  loc="lower right", fontsize=6.5, handlelength=2.2)
    axs[1].legend(handles=axs[0].get_lines()[1::2], labels=[x[1] for x in sets], loc="upper center", bbox_to_anchor=(.5, .97), fontsize=5.9, handlelength=2.0, ncol=1)
    axs[1].set_ylim(.5, 1.5)
    axs[1].axhline(1, color=RULE, lw=.6);axs[1].set_ylabel(r"$\mathrm{Re}_{\rm eff}$ / RAMSES HLLC, $256^3$");axs[1].set_xlabel(r"target rms Mach number")
    panel_letter(axs[0], "(a)");panel_letter(axs[1], "(b)")
    for ax in axs:ticks(ax)
    return fig


def precision_floor(sw):
    """End-time L1 error of the entropy wave against grid. (a) Double (filled) and single precision (open) for the
    second-order and high-order set-ups of AthenaK and AthenaPK: the round-off floor of single precision. (b) The GLM
    kernel's PLM/HLL scheme with its shared-memory tiles stored in Float32, in Float16 relative to a per-tile anchor, and
    in plain Float16 (the production kernel); arithmetic and the global state are Float32 in all three (run.toml errors)."""
    import tomllib
    def err(m, n):
        p = sw.path("entropy", m, n, "run.toml", 42)
        if not p or not p.is_file():return np.nan
        r = tomllib.loads(p.read_text())
        if r.get("status") != "complete":return np.nan
        fr = [f for f in r["frames"] if f.get("errors") and abs(f["time"] - r["t_end_requested"]) < 1e-6]
        return fr[-1]["errors"]["density_relative_L1"] if fr else np.nan
    ns = (32, 64, 128, 256, 512)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(FULL, 2.6), layout="constrained")
    for m in ("athenak_matched", "athenak_best", "athenapk_matched", "athenapk_best"):
        c = pc.color(m);code, v = m.split("_")
        ax.plot(ns, [err(m, n) for n in ns], color=c, marker=pc.STYLE[m][4], markerfacecolor=c, linestyle="-", markeredgewidth=.9, label=name(m) + ", fp64")
        ax.plot(ns, [err(f"{code}f32_{v}", n) for n in ns], color=c, marker=pc.STYLE[m][4], markerfacecolor="white", linestyle=":", markeredgewidth=.9)
    c = pc.color("athenapk_best")       # the compensated update (athenapk/patch_compensated.py; 2026-12-08)
    ax.plot(ns, [err("athenapkf32_best_comp", n) for n in ns], color=c, marker=pc.STYLE["athenapk_best"][4], markerfacecolor=tint(c, .55),
            linestyle="-.", markeredgewidth=.9, label="AthenaPK PPM, fp32 compensated")
    n = np.array(ns, float);ax.plot(n, 6e-8*2.2*n, color=MUTED, lw=.7, ls="--")
    ax.text(150, 6e-8*2.2*150*0.42, r"$\propto N$", color=MUTED, fontsize=7)
    hs = ax.get_legend_handles_labels()[0]
    ax.legend(handles=hs[:-1] + [Line2D([], [], color=INK, marker="o", markerfacecolor="white", linestyle=":", label="the same in fp32"), hs[-1]],
              fontsize=6.2, loc="lower left", handlelength=2.2)
    c = pc.color("glm_fix_hll16")
    for m, label, ls, mk, face, col in (("glm_fix_hll32", "fp32 tiles", "-", "s", c, c),
                                        ("glm_fix_hll16", "f16 tiles, relative to an anchor", "--", "o", "white", c),
                                        ("glm_hll16", "f16 tiles, rounded (production)", ":", "o", "white", tint(c, .5))):
        bx.plot(ns, [err(m, n) for n in ns], color=col, marker=mk, markerfacecolor=face, linestyle=ls, markeredgewidth=.9, label=label)
    bx.plot(n, 3.23e-3*(n/32)**-2, color=MUTED, lw=.7, ls="--");bx.text(200, 3.23e-3*(200/32)**-2*0.38, r"$\propto N^{-2}$", color=MUTED, fontsize=7)
    bx.legend(fontsize=6.2, loc="lower left", handlelength=2.2, title="GLM kernel, PLM/HLL", title_fontsize=6.4)
    for a, t in ((ax, "(a) double and single precision"), (bx, "(b) single and half precision")):
        a.set_xscale("log", base=2);a.set_yscale("log");a.set_xticks(ns);a.set_xticklabels([str(x) for x in ns]);a.minorticks_off()
        a.set_xlabel("$N$ (cells per side)");a.set_title(t, fontsize=7.5, loc="left");ticks(a)
    ax.set_ylabel("entropy wave, density $L_1$ error");bx.set_ylabel("entropy wave, density $L_1$ error")
    return fig


PRECISION_MORE = (("alfven", "Alfvén wave", "magnetic"), ("alfven_oblique", "Alfvén wave, oblique", "magnetic"),
                  ("field_loop_novz", "Field loop", "magnetic"), ("orszag_tang", "Orszag–Tang", "density"))


def precision_floor_more(sw):
    """Figure 3 (precision_floor) on four other tests: end-time relative L1 error against grid. Top: the second-order and
    high-order setups of AthenaK and AthenaPK in fp64 (filled, solid) and fp32 (open, dotted), and AthenaPK's PPM in fp32
    with the compensated update where it ran (the smooth waves). Bottom: the GLM kernel's PLM/HLL scheme with fp32 tiles,
    f16 tiles relative to an anchor, and f16 tiles rounded (the production kernel). Errors from the analysis (data.json),
    against the exact solution (the waves, the field loop) or AthenaK at 4096^2 (Orszag-Tang)."""
    ns = (32, 64, 128, 256, 512)
    fig, axs = plt.subplots(2, len(PRECISION_MORE), figsize=(FULL, 4.3), layout="constrained")
    for j, (test, title, kind) in enumerate(PRECISION_MORE):
        E = {n: endpoint_errors(test, n, kind) for n in ns}
        get = lambda m: [E[n].get(m, np.nan) for n in ns]
        ax, bx = axs[0, j], axs[1, j]
        for m in ("athenak_matched", "athenak_best", "athenapk_matched", "athenapk_best"):
            c = pc.color(m);code, v = m.split("_");mk = pc.STYLE[m][4]
            ax.plot(ns, get(f"{code}f32_{v}"), color=c, marker=mk, markerfacecolor="white", linestyle=":", markeredgewidth=.9, ms=4.6)
            ax.plot(ns, get(m), color=c, marker=mk, markerfacecolor=c, linestyle="-", markeredgewidth=.9, ms=3.2, label=name(m) + ", fp64")
        comp = get("athenapkf32_best_comp");c = pc.color("athenapk_best")
        if np.isfinite(comp).any():
            ax.plot(ns, comp, color=c, marker=pc.STYLE["athenapk_best"][4], markerfacecolor=tint(c, .55), linestyle="-.", markeredgewidth=.9, ms=4,
                    label="AthenaPK PPM, fp32 compensated")
        c = pc.color("glm_fix_hll16")
        for m, label, ls, mk, face, col in (("glm_fix_hll32", "fp32 tiles", "-", "s", c, c),
                                            ("glm_fix_hll16", "f16 tiles, relative to an anchor", "--", "o", "white", c),
                                            ("glm_hll16", "f16 tiles, rounded (production)", ":", "o", "white", tint(c, .5))):
            bx.plot(ns, get(m), color=col, marker=mk, markerfacecolor=face, linestyle=ls, markeredgewidth=.9, ms=4, label=label)
        y0 = get("glm_fix_hll32")[0]
        if np.isfinite(y0) and test.startswith("alfven"):bx.plot(ns, [y0*(n/32)**-2 for n in ns], color=MUTED, lw=.7, ls="--", label=r"$\propto N^{-2}$")
        ax.set_title(title, fontsize=7.5)
        for a in (ax, bx):
            a.set_xscale("log", base=2);a.set_yscale("log");a.set_xticks(ns);a.set_xticklabels([str(x) for x in ns]);a.minorticks_off();ticks(a)
            a.tick_params(labelsize=6.5)
        bx.set_xlabel("$N$ (cells per side)", fontsize=7)
        if j == 0:
            ax.set_ylabel("(a) fp64 and fp32 builds\nend-time $L_1$ error", fontsize=7);bx.set_ylabel("(b) GLM kernel tiles\nend-time $L_1$ error", fontsize=7)
    ha = axs[0, 0].get_legend_handles_labels()[0];hb = axs[1, 0].get_legend_handles_labels()[0]
    ha = ha[:4] + [Line2D([], [], color=INK, marker="o", markerfacecolor="white", linestyle=":", label="the same in fp32")] + ha[4:]
    if not any(h.get_label().startswith("$") for h in hb):hb = hb + [Line2D([], [], color=MUTED, lw=.7, ls="--", label=r"$\propto N^{-2}$")]
    fig.legend(handles=ha, loc="outside upper center", ncol=3, fontsize=6, handlelength=2.0, columnspacing=1.2)
    fig.legend(handles=hb, loc="outside lower center", ncol=4, fontsize=6, handlelength=2.0, columnspacing=.8, title="GLM kernel, PLM/HLL", title_fontsize=6.2)
    return fig


def mhdale(sw):
    """MHD-ALE at fixed grid: the original benchmark runs (cell averages as initial state), the projected initial state, and the
    projected state on degree-4/3 elements four cells wide, against the spread of every other set-up (grey band: their
    10th to 90th percentile; line: median). test_diagnostics computes every error."""
    import tomllib
    import test_diagnostics as td
    D = td.Data()
    tests = (("entropy", "entropy wave"), ("orszag_tang", "Orszag–Tang"), ("kh_uniform", "uniform KH"), ("gem", "GEM reconnection"))
    var = (("ale", "original benchmark (cell averages)", "o"), ("ale_l2", "projected initial state", "s"), ("ale_l2_q4", "projected, degree 4/3, $N/4$ elements", "D"))
    def endpoint(test, n, v):
        from ale_paper_audit import eligible
        if not eligible("baseline" if v=="ale" else "projection",test,n,v):return np.nan
        base = sw.results if v == "ale" else sweep_data.ROOT/"mhdale_l2_results"
        p = base/f"{test}-mhdale-{v}-run-N{n}-s42/data/mhdale_{v}_r1"
        if not (p/"run.toml").is_file():return np.nan
        m = tomllib.loads((p/"run.toml").read_text());end = float(sw.configs[test]["t_end"]);mode, _, _ = td.metric(test, "density")
        fr = [f for f in m.get("frames", []) if abs(f["time"] - end) <= 1e-6*max(1, end)]
        if not fr:return np.nan
        f = fr[-1]
        if f.get("errors") and f["errors"].get(f"density_{mode}_L1") is not None:return f["errors"][f"density_{mode}_L1"]
        ref, _ = D.reference(test, n, 42, f["time"]);q = p/f["file"]
        if ref is None or not q.is_file():return np.nan
        a = np.fromfile(q, dtype="<f4").reshape(ref.shape, order="F")
        return td.compute_errors(a, ref)[f"density_{mode}_L1"] if np.isfinite(a).all() else np.nan
    ns = (64, 128, 256);c = pc.color("mhdale_ale")
    fig, axs = plt.subplots(2, 2, figsize=(COLUMN, 4.1), layout="constrained")
    for ax, (t, title) in zip(axs.flat, tests):
        lo, md, hi = [], [], []
        for n in ns:
            v = [x for r in D.select(t, n) if r.method != "mhdale_ale" and (x := D.endpoint(r, "density")) is not None]
            lo.append(np.percentile(v, 10));md.append(np.median(v));hi.append(np.percentile(v, 90))
        ax.fill_between(ns, lo, hi, color=RULE, alpha=.55, lw=0);ax.plot(ns, md, color=MUTED, lw=.8)
        for (v, label, mk), shade in zip(var, (.55, .0, .0)):
            ax.plot(ns, [endpoint(t, n, v) for n in ns], color=tint(c, shade) if shade else c, marker=mk, markerfacecolor="white" if v == "ale" else c,
                    markeredgewidth=.9, linestyle=":" if v == "ale" else "-" if v == "ale_l2" else "--", label=label)
        ax.set_xscale("log", base=2);ax.set_yscale("log");ax.set_xticks(ns);ax.set_xticklabels([str(x) for x in ns])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.yaxis.set_major_locator(matplotlib.ticker.LogLocator(subs=(1.0, 2.0, 5.0) if t != "entropy" else (1.0,)))
        ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda y, _: f"{y:g}" if y >= 1e-3 else f"$10^{{{int(round(np.log10(y)))}}}$"))
        ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.set_title(title, fontsize=7.5);ticks(ax)
    for ax in axs[1]:ax.set_xlabel("$N$")
    for ax in axs[:, 0]:ax.set_ylabel("density $L_1$ error")
    from matplotlib.patches import Patch
    h = axs[0, 0].get_legend_handles_labels()[0] + [Line2D([], [], color=MUTED, lw=.8, label="median of the other set-ups"),
                                                   Patch(color=RULE, alpha=.55, label="their 10th–90th percentile")]
    fig.legend(handles=h, loc="outside lower center", ncol=2, fontsize=5.8, handlelength=2.0)
    return fig


# One marker per code in the paper's accuracy figure: every code's recommended set-up, and Abel et al.'s kernels
ACC_BEST = (("athenak_best", "o"), ("athenapp_best", "s"), ("athenapk_best", "D"), ("cholla_ppmc", "^"), ("pluto_ct_best", "v"),
            ("ramses_best", "<"), ("ramses2_uct", ">"), ("enzo_ct", "p"), ("arepo_moving", "h"),
            ("gizmo_mfm", "*"), ("phantom_sph", "P"), ("mhdale_ale", "X"), ("castro_ppm", "8"), ("nyx_ppm", "H"))
ACC_ABEL = (("glm", "x"), ("glm_fix_hll16", "o"), ("glm_fix_hlld", "s"), ("ct_fix", "d"))      # after the fixes (Appendix app:faults) only


ACC_EXACT = ("entropy", "alfven", "alfven_oblique", "field_loop_novz")   # exact solutions; the rest: AthenaK at 4096^2
ACC_UNITY = .3                                                            # shaded from here: an error of order unity


def accuracy_all(sw, paired=None, grid=256, tests=None, exact=ACC_EXACT):
    """End-time fractional error (relative L1) of every code's recommended set-up and of Abel et al.'s kernels on the
    planar tests at 256^2 and 512^2. A grey tick on each row marks the median of the same-order CT set-ups (AthenaK,
    RAMSES and Athena++ matched); the shaded band is an error of order unity; the line separates the tests measured
    against an exact solution (above) from those measured against AthenaK at 4096^2 (below)."""
    sets = ACC_ABEL + ACC_BEST;tests = tuple(tests or ACCURACY)     # tests: figure1_reference.py adds Toth's tube
    # exact: the tests measured against an exact solution, first; the figure grows with the rows (15 rows: 4.6 in)
    fig, axes = plt.subplots(1, 2, figsize=(FULL, 4.6 + .2*max(0, len(tests) - 15)), sharey=True)
    rows = list(range(len(tests)))[::-1];low = [1e-3]
    split = rows[len(exact) - 1] - .5
    assert [t for t, _, _ in tests[:len(exact)]] == list(exact)
    for col, (ax, n) in enumerate(zip(axes, (256, 512) if paired is None else (grid, grid))):
        ax.axvspan(ACC_UNITY, 10, color=pc.PANEL, lw=0);ax.axhline(split, color=MUTED, lw=.5, ls=(0, (3, 2)))
        for y, (test, label, kind) in zip(rows, tests):
            err = endpoint_errors(test, n, kind) if paired is None else paired[col][test]
            base = [err[m] for m in MATCHED if m in err]
            if len(base) >= 2:
                ref = statistics.median(base);ax.plot([ref, ref], [y - .34, y + .34], color=MUTED, lw=1.1, zorder=1)
            for k, (m, mk) in enumerate(sets):
                if m not in err:continue
                off = (k - (len(sets) - 1)/2)*.04;low.append(err[m])
                faded = m == "glm_hll16"
                ax.plot(err[m], y + off, ls="", marker=mk, color=tint(pc.color(m), .5) if faded else pc.color(m), ms=3.4,
                        markerfacecolor="white" if m.startswith(("glm", "ct")) and m != "glm" else pc.color(m), markeredgewidth=.8)
        ax.set_xscale("log");ax.set_title(f"${n}^2$", pad=4);ax.grid(False)
        ax.set_xlabel(r"fractional error $\langle|q-q_{\rm ref}|\rangle/\langle|q_{\rm ref}|\rangle$");ticks(ax)
        if paired is not None:
            ax.set_title((rf"(a)  ${n}^2$ vs. common reference" if col==0 else
                          rf"(b)  ${n}^2$ vs. same setup at $512^2$"), pad=6, fontsize=9.5)
            ax.set_xlabel("Fractional $L_1$ error" if col==0 else "Fractional $L_1$ difference")
            if col:continue
        ax.text(.015, split + .12, "exact solution", transform=ax.get_yaxis_transform(), ha="left", va="bottom", fontsize=6, color=MUTED)
        ax.text(.015, split - .12, "AthenaK at $4096^2$", transform=ax.get_yaxis_transform(), ha="left", va="top", fontsize=6, color=MUTED)
    for ax in axes:
        ax.set_xlim(.4*(min(low) if paired is None else 9e-9), 3);ax.text(np.sqrt(ACC_UNITY*3), len(tests) - .55, "order\nunity", ha="center", va="top",
                                            fontsize=6, color=MUTED, linespacing=.9)
    axes[0].set_yticks(rows);axes[0].set_yticklabels([label for _, label, _ in tests]);axes[0].set_ylim(-.7, len(tests) - .3)
    for ax in axes:ax.tick_params(axis="y", length=0)
    hs = [Line2D([], [], ls="", marker=mk, color=tint(pc.color(m), .5) if m == "glm_hll16" else pc.color(m), ms=4,
                 markerfacecolor="white" if m.startswith(("glm", "ct")) and m != "glm" else pc.color(m), markeredgewidth=.8,
                 label=pc.plain(pc.STYLE[m][2]) + (" (original)" if m == "glm_hll16" else "")) for m, mk in sets]
    fit_text(fig, FULL)                         # the paper's text sizes before the layout is made (2026-12-17)
    fig.legend(handles=hs, loc="lower center", ncol=5, bbox_to_anchor=(.5, -.01), fontsize=SMALL_PT, handletextpad=.2, columnspacing=.9)
    fig.tight_layout(rect=(0, .14, 1, 1))
    return fig


def place_labels(fig, ax, pts, fontsize=7.0, fine=False):     # 7 pt (2026-12-17; was 6.2): below SMALL_PT so ~40 names fit
    """Name every point with no name overlapping another name, a marker, the legend or the frame (lyxia, 2026-12-10: "fix the
    labels"). pts: (x, y, marker size in points, name). Each name tries offsets around its point, nearest first, the most
    crowded points first; a name set away from its point gets a thin leader line."""
    fig.canvas.draw();fig.set_layout_engine("none");rend = fig.canvas.get_renderer();k = fig.dpi/72
    frame = ax.get_window_extent(rend);xy = [ax.transData.transform((x, y)) for x, y, _, _ in pts]
    taken = [(px - ms*k/2 - 1, py - ms*k/2 - 1, px + ms*k/2 + 1, py + ms*k/2 + 1) for (px, py), (_, _, ms, _) in zip(xy, pts)]
    if ax.get_legend():l = ax.get_legend().get_window_extent(rend);taken.append((l.x0, l.y0, l.x1, l.y1))
    def free(b):
        return (b[0] > frame.x0 + 3 and b[2] < frame.x1 - 3 and b[1] > frame.y0 + 3 and b[3] < frame.y1 - 3
                and all(b[2] < t[0] or b[0] > t[2] or b[3] < t[1] or b[1] > t[3] for t in taken))
    crowd = [sum(np.hypot(*(q - p)) < 60*k for q in xy) for p in xy]
    angles = (0, 180, 25, -25, 155, -155, 90, -90, 55, -55, 125, -125) + ((12, -12, 168, -168, 40, -40, 140, -140, 70, -70, 110, -110) if fine else ())
    for i in sorted(range(len(pts)), key=lambda i: -crowd[i]):
        x, y, ms, label = pts[i];(px, py) = xy[i];r0 = ms/2 + 1.5
        t = ax.text(0, 0, label, fontsize=fontsize);bb = t.get_window_extent(rend);t.remove();w, h = bb.width, bb.height
        choice = None
        for d in (0, 4, 9, 15, 23, 33, 45, 60) + ((75, 90) if fine else ()):
            for a in angles:
                c, sn = np.cos(np.radians(a)), np.sin(np.radians(a))
                dx, dy = (r0 + d)*c*k, (r0 + d)*sn*k
                ha = "left" if c > .3 else "right" if c < -.3 else "center";va = "bottom" if sn > .3 else "top" if sn < -.3 else "center"
                x0 = px + dx - (0 if ha == "left" else w if ha == "right" else w/2);y0 = py + dy - (0 if va == "bottom" else h if va == "top" else h/2)
                box = (x0 - 1, y0 - 1, x0 + w + 1, y0 + h + 1)
                if free(box):choice = (dx/k, dy/k, ha, va, d, box);break
            if choice:break
        if not choice:print(f"rate_accuracy: no free place for {label}");continue
        dx, dy, ha, va, d, box = choice;taken.append(box)
        def gap(q):return np.hypot(max(box[0] - q[0], 0, q[0] - box[2]), max(box[1] - q[1], 0, q[1] - box[3]))
        near = min((gap(q) for j, q in enumerate(xy) if j != i), default=np.inf) < gap(xy[i]) + 3*k   # another point as close
        ax.annotate(label, (x, y), xytext=(dx, dy), textcoords="offset points", ha=ha, va=va, fontsize=fontsize, color=INK, gid="keep_size",
                    arrowprops=dict(arrowstyle="-", lw=.35, color=MUTED, shrinkA=0, shrinkB=ms/2 + .5) if d > 4 or near else None)


def rate_accuracy(sw):
    """Every setup: its rate of cell updates at full occupancy (per H100, or per 128-core node) against its median time to
    the yardstick accuracy over the least (build_benchmark.time_ratio); filled GPU, open CPU; marker size grows with the
    number of tests on which it reached the yardstick. Full width since 2026-12-10, so every setup can be named."""
    import json
    import build_benchmark as bb
    import work_precision as wp
    rows = json.loads(bb.DATA.read_text());tests, methods, fastest = bb.setups(rows, pc.PAPER_SETUPS)
    fig, ax = plt.subplots(figsize=(FULL, 3.9), layout="constrained");pts = []
    for m in methods:
        med, n, ran = bb.time_ratio(rows, tests, fastest, m);r = wp.full_rate(sw, m)
        if not med or not r:continue
        cpu = m.startswith(wp.CPU_PREFIXES) or any("CPU" in (x.get("resource") or "") for x in wp.runs_of(r[1].split()[0]).values() if x["method"] == m)
        rate = r[0]*(128 if cpu else 1);c = pc.color(m);ms = 2.4 + 3.8*n/len(tests)      # (AREPO's 3D runs are not in runs_of)
        ax.plot(rate, med, ls="", marker="s" if cpu else "o", ms=ms, color=c, markerfacecolor="white" if cpu else c, markeredgewidth=.8)
        pts.append((rate, med, ms, name(m)))
    ax.set_xscale("log");ax.set_yscale("log");ticks(ax);ax.set_xlim(5e5, 4e9);ax.set_ylim(.45, 6e3)
    ax.set_xlabel("cell updates per second (one H100, or one 128-core node)");ax.set_ylabel("time to accuracy / least")
    ax.legend(handles=[Line2D([], [], ls="", marker="o", color=MUTED, label="GPU"), Line2D([], [], ls="", marker="s", color=MUTED, markerfacecolor="white", label="CPU (128 cores)")],
              loc="upper right", fontsize=6.5)
    place_labels(fig, ax, pts, fine=True)
    return fig


CPU_CODES = ("athenapp", "ramses", "enzo", "arepo", "gizmo", "mhdale", "phantom")


def accuracy_time(sw, n=256):
    """Every setup of Figure 4: its median time to the yardstick accuracy over the least (x, as Figure 4's y) against its
    median end-time error at n^2 over the planar tests, each over the median of the same-order CT setups on that test
    (Figure 1's measure; y). lyxia, 2026-12-10: "like figure 4 but time to accuracy on x and error on y"."""
    import json
    import build_benchmark as bb
    rows = json.loads(bb.DATA.read_text());tests, methods, fastest = bb.setups(rows, pc.PAPER_SETUPS)
    ratios = {}
    for test, _, kind in ACCURACY:
        err = endpoint_errors(test, n, kind);base = [err[m] for m in MATCHED if m in err]
        if len(base) < 2:continue
        ref = statistics.median(base)
        for m, e in err.items():ratios.setdefault(m, []).append(e/ref)
    fig, ax = plt.subplots(figsize=(FULL, 4.8), layout="constrained");pts = []
    for m in methods:
        med, k, ran = bb.time_ratio(rows, tests, fastest, m)
        if not med or len(ratios.get(m, [])) < 3:continue
        y = statistics.median(ratios[m]);cpu = m.split("_")[0] in CPU_CODES;c = pc.color(m)
        ms = 2.4 + 3.8*len(ratios[m])/len(ACCURACY)
        ax.plot(med, y, ls="", marker="s" if cpu else "o", ms=ms, color=c, markerfacecolor="white" if cpu else c, markeredgewidth=.8)
        pts.append((med, y, ms, name(m)))
    ax.axhline(1, color=MUTED, lw=.6, ls=(0, (1, 2)), zorder=0)
    ax.set_xscale("log");ax.set_yscale("log");ticks(ax)
    xs = [p[0] for p in pts];ys = [p[1] for p in pts]
    ax.set_xlim(min(xs)/3, max(xs)*2.5);ax.set_ylim(min(ys)/1.3, max(ys)*1.3)
    yt = [v for v in (.3, .4, .5, .6, .7, .8, 1, 1.25, 1.5, 2, 3) if min(ys)/1.3 <= v <= max(ys)*1.3]
    ax.set_yticks(yt);ax.set_yticklabels([f"{v:g}" for v in yt]);ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("time to accuracy / least (median over the tests reached)")
    ax.set_ylabel(f"error at ${n}^2$ / median of the second-order CT setups")
    ax.legend(handles=[Line2D([], [], ls="", marker="o", color=MUTED, label="GPU (one H100)"),
                       Line2D([], [], ls="", marker="s", color=MUTED, markerfacecolor="white", label="CPU (128 cores)")],
              loc="upper left", fontsize=6.5)
    place_labels(fig, ax, pts, fine=True)
    return fig


def convergence_all(sw):
    """End-time error against resolution on the three smooth waves for every code (its high-order setup), AthenaK's second-order
    setup and the fixed GLM kernels; the same symbols as accuracy_all; guides of slope -1, -2 and -4 (data.json errors)."""
    tests = (("entropy", "density", "Entropy wave"), ("alfven", "magnetic", "Alfv\u00e9n wave along $x$"), ("alfven_oblique", "magnetic", "Alfv\u00e9n wave, oblique"))
    sets = (("athenak_matched", "s"),) + tuple((m, mk) for m, mk in ACC_ABEL if m in ("glm", "glm_fix_hll16", "glm_fix_hlld")) + ACC_BEST
    fig, axes = plt.subplots(1, 3, figsize=(FULL, 3.3), sharey=False)
    ns_all = (32, 64, 128, 256, 512)
    for ax, (test, kind, title) in zip(axes, tests):
        E = {n: endpoint_errors(test, n, kind) for n in ns_all};top = 0
        for m, mk in sets:
            pts = [(n, E[n][m]) for n in ns_all if m in E[n]]
            if len(pts) < 2:continue
            x, y = zip(*pts);c = pc.color(m);top = max(top, y[0])
            ax.plot(x, y, color=c, marker=mk, ms=3.2, lw=.9, markerfacecolor="white" if m.startswith(("glm", "ct")) and m != "glm" else c,
                    markeredgewidth=.8, ls="--" if m == "athenak_matched" else "-")
        n = np.array([32.0, 512.0])
        for k, ls in ((1, (0, (1, 2))), (2, (0, (4, 2))), (4, (0, (6, 2, 1, 2)))):
            ax.plot(n, 2*top*(32/n)**k, color=MUTED, lw=.6, ls=ls)
        ax.set_xscale("log", base=2);ax.set_yscale("log");ax.set_xticks(ns_all);ax.set_xticklabels([str(v) for v in ns_all])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator());ax.set_title(title, pad=4);ax.set_xlabel("$N$");ticks(ax)
    axes[0].set_ylabel("end-time relative $L_1$ error")
    hs = [Line2D([], [], color=pc.color(m), marker=mk, ms=4, markeredgewidth=.8, ls="--" if m == "athenak_matched" else "-",
                 markerfacecolor="white" if m.startswith(("glm", "ct")) and m != "glm" else pc.color(m),
                 label=pc.plain(pc.STYLE[m][2]) + (" (second order)" if m == "athenak_matched" else "")) for m, mk in sets
          if m not in ("castro_ppm", "nyx_ppm") or any(m in endpoint_errors(t, 128, k) for t, k, _ in tests)]
    hs += [Line2D([], [], color=MUTED, lw=.6, ls=ls, label=lab) for lab, ls in ((r"$\propto N^{-1}$", (0, (1, 2))), (r"$\propto N^{-2}$", (0, (4, 2))), (r"$\propto N^{-4}$", (0, (6, 2, 1, 2))))]
    fig.legend(handles=hs, loc="lower center", ncol=6, fontsize=6.3, handlelength=2.2, columnspacing=.9, bbox_to_anchor=(.5, -.01))
    fig.tight_layout(rect=(0, .2, 1, 1))
    return fig


def added_tests(sw):
    """The three tests added on 2026-12-14 (scripts/added_tests.py), with the set-ups and symbols of Figure 2: end-time
    density error against resolution on the fast and slow waves, and on Toth's shock tube the mean departure of the field
    along the flow from its exact, constant value between the shocks."""
    import added_tests as A
    T = A.table();ns_all = A.GRIDS
    sets = (("athenak_matched", "s"),) + tuple((m, mk) for m, mk in ACC_ABEL) + ACC_BEST
    fig, axes = plt.subplots(1, 3, figsize=(FULL, 3.3))
    titles = ("Fast wave", "Slow wave", "Tóth shock tube at a (1,2) tilt")
    for ax, key, title in zip(axes, ("fast_wave", "slow_wave", "toth"), titles):
        top = 0
        for m, mk in sets:
            e = T.get(m, {}).get(key, {})
            pts = [(n, (e[n][1] if key == "toth" else e[n])) for n in ns_all if n in e]
            if len(pts) < 2:continue
            x, y = zip(*pts);c = pc.color(m);top = max(top, y[0])
            ax.plot(x, y, color=c, marker=mk, ms=3.2, lw=.9, markerfacecolor="white" if m.startswith(("glm", "ct")) and m != "glm" else c,
                    markeredgewidth=.8, ls="--" if m == "athenak_matched" else "-")
        n = np.array([32.0, 512.0])
        for k, ls in ((1, (0, (1, 2))), (2, (0, (4, 2)))):
            ax.plot(n, 2*top*(32/n)**k, color=MUTED, lw=.6, ls=ls)
        if key == "slow_wave":ax.axhline(A.NO_WAVE, color=MUTED, lw=.6, ls=(0, (6, 2, 1, 2)))
        ax.set_xscale("log", base=2);ax.set_yscale("log");ax.set_xticks(ns_all);ax.set_xticklabels([str(v) for v in ns_all])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator());ax.set_title(title, pad=4);ax.set_xlabel("$N$");ticks(ax)
    axes[0].set_ylabel("end-time relative $L_1$ density error")
    axes[2].set_ylabel(r"mean $|B_n/B_n^{\rm exact}-1|$ between the shocks")
    shown = [m for m, _ in sets if any(len(T.get(m, {}).get(k, {})) >= 2 for k in ("fast_wave", "slow_wave", "toth"))]
    hs = [Line2D([], [], color=pc.color(m), marker=mk, ms=4, markeredgewidth=.8, ls="--" if m == "athenak_matched" else "-",
                 markerfacecolor="white" if m.startswith(("glm", "ct")) and m != "glm" else pc.color(m),
                 label=pc.plain(pc.STYLE[m][2]) + (" (second order)" if m == "athenak_matched" else "")) for m, mk in sets if m in shown]
    hs += [Line2D([], [], color=MUTED, lw=.6, ls=ls, label=lab) for lab, ls in ((r"$\propto N^{-1}$", (0, (1, 2))), (r"$\propto N^{-2}$", (0, (4, 2))),
                                                                          ("no wave at all", (0, (6, 2, 1, 2))))]
    fig.legend(handles=hs, loc="lower center", ncol=6, fontsize=6.3, handlelength=2.2, columnspacing=.9, bbox_to_anchor=(.5, -.01))
    fig.tight_layout(rect=(0, .22, 1, 1))
    return fig


def enzo_2d(sw):
    """Paired error at fixed N and work at fixed error. Input from enzo_comparison.py."""
    import csv
    from enzo_comparison import LABELS

    def read(stem):
        with (sweep_data.ROOT/"manuscript"/"tables"/f"enzo_{stem}.csv").open() as fh:
            return list(csv.DictReader(fh))

    rows = read("2d")
    targets = {(x["test"], x["branch"]): x for x in read("targets")}
    fig, axes = plt.subplots(1, 3, figsize=(FULL, 4.25), gridspec_kw={"width_ratios": [1, 1, .92]})
    fig.subplots_adjust(left=.20, bottom=.13, right=.99, top=.92, wspace=.11)
    tests = list(LABELS)[:-1]  # both uniform-state errors vanish
    names = [LABELS[t] for t in tests]
    names[:2] = [r"Field loop, $v_z=0$", r"Field loop, $v_z\ne0$"]
    titles = [r"(a) Dedner, $0.3\to0.6$", r"(b) CT, $\theta=1.5\to1.0$", "(c) Work at target"]
    colors = ["#14629A", "#AB4621"]
    markers = ["s", "o"]
    for i, ax in enumerate(axes):
        ax.set_title(titles[i], pad=6, color=colors[i] if i < 2 else INK)
        ax.set_xscale("log")
        ax.set_xlim((.37, 5.4) if i < 2 else (.76, 13))
        ax.set_ylim(len(tests)-.5, -.5)
        ax.set_yticks(range(len(tests)), names if not i else [])
        ax.tick_params(axis="y", length=0)
        ticks_ = [.5, 1, 2, 4] if i < 2 else [1, 2, 4, 8, 12]
        ax.set_xticks(ticks_, [str(v) for v in ticks_])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        if i < 2:
            ax.axvspan(.9, 1.1, color="#e5eaef", lw=0)
        ax.axvline(1, lw=.6, color=MUTED)
        for y in (1.5, 6.5, 9.5, 12.5, 16.5):
            ax.axhline(y, lw=.45, color=RULE)
        ax.set_xlabel(("error" if i < 2 else "cell updates") + " (new / original)", labelpad=2)
        for j, test in enumerate(tests):
            if i < 2:
                branch = ("Dedner", "CT")[i]
                g = [x for x in rows if x["test"] == test and x["branch"] == branch]
                end = g[-1]
                assert int(end["N"]) == 512
                if j < 2:
                    if not j:
                        ax.axhspan(-.5, 1.48, color="white", lw=0, zorder=2)
                    before, after = float(end["old_error"]), float(end["new_error"])
                    ax.text(.5, j, rf"${before:.3g}\ \to\ {after:.3g}$", transform=ax.get_yaxis_transform(),
                            color=colors[i], ha="center", va="center", fontsize=8)
                    continue
                for x in g[:-1]:
                    y = j + {32:-.31, 64:-.16, 128:-.01, 256:.14}[int(x["N"])]
                    ax.plot(float(x["error_ratio"]), y, ".", color=MUTED, ms=3.5)
                ax.plot(float(end["error_ratio"]), j+.25, markers[i], ms=4.2, mfc=colors[i], mec="white", mew=.45)
            elif (test, "CT") in targets:
                for k, branch in enumerate(("Dedner", "CT")):
                    g = targets[test, branch]
                    if g["updates_ratio"]:
                        ax.plot(float(g["updates_ratio"]), j, markers[k], ms=4.4, mfc=colors[k], mec="white", mew=.45)
                    elif k == 1:
                        if not g["old_N"] and g["new_N"]:
                            msg = "Both now reach target"
                        elif g["new_bound"] == "True":
                            msg = "CT at coarsest grid"
                        else:
                            msg = "CT misses"
                        ax.text(.59, j, msg, transform=ax.get_yaxis_transform(), ha="center", va="center",
                                fontsize=7, color=MUTED if test == "field_loop_novz" else colors[k])
    return fig


FIGURES.update(enzo_2d=enzo_2d, driven=driven, precision_floor=precision_floor, precision_floor_more=precision_floor_more, mhdale=mhdale, accuracy_all=accuracy_all, rate_accuracy=rate_accuracy, convergence_all=convergence_all,
                accuracy_time=accuracy_time, work_precision_own=work_precision_own, added_tests=added_tests)

def main(argv):
    preview = None
    if "--preview" in argv:
        i = argv.index("--preview");preview = Path(argv[i + 1]);argv = argv[:i] + argv[i + 2:]
    if "--list" in argv:
        print("\n".join(FIGURES));return
    todo = argv or list(FIGURES)
    for name in todo:
        if name not in FIGURES:sys.exit(f"Unknown figure {name}; known: {', '.join(FIGURES)}")
    style();OUT.mkdir(exist_ok=True)
    if preview:preview.mkdir(parents=True, exist_ok=True)
    sw = sweep_data.Sweep()
    for name in todo:
        fig = FIGURES[name](sw)
        if isinstance(fig, tuple):fig = fig[0]
        fit_text(fig, COLUMN if name in ("driven", "mhdale") else FULL)     # as printed: column or page width
        fig.savefig(OUT/f"{name}.pdf")
        if preview:fig.savefig(preview/f"{name}.png", dpi=220, facecolor="white")
        plt.close(fig);print(f"wrote paper_figures/{name}.pdf")


if __name__ == "__main__":
    main(sys.argv[1:])
