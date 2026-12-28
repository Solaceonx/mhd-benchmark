"""Figure 10 supplement. Rebuild from saved endpoints with python scripts/reference_cost.py."""
import csv
import json
import sys
from statistics import median

import numpy as np
import manuscript_figures as mf
import added_tests
import self_convergence as sc
import work_precision as wp

MEDIA = wp.ANALYSIS.parent / "main-figures"
TESTS = [t for t, _ in mf.WP_ALL if t != "field_loop_3d"]
SETUPS = mf.pc.PAPER_SETUPS
BASE = wp.BASE[0]


def save(name, rows):
    with (MEDIA/name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def measure():
    data = sc.td.Data()
    costs = json.loads((wp.ANALYSIS/"work_precision.json").read_text())
    who = {m: (c, v) for c, v, m in added_tests.setups()}
    rows = []
    for t in TESTS:
        block = costs[t]
        kind = block["kind"]
        extra = t in added_tests.TESTS
        if not extra:
            test = sc.Test(data, t, kind)
        for m in SETUPS:
            if m not in block["methods"]:
                continue
            def state(n):
                if extra:
                    return added_tests.end_state(*who[m], t, n) if m in who else None
                run = data.runs.get((t, m, n, 42))
                return test.state(run, test.end) if run and run.completed else None
            fine = state(512)
            if fine is None:
                continue
            for n, common, seconds in block["methods"][m]["points"]:
                if n >= 512:
                    continue
                coarse = state(n)
                if coarse is None:
                    continue
                own = sc.error(coarse, sc.down(fine, n), kind)
                assert 512 % n == 0 and all(np.isfinite(x) and x > 0 for x in (own, common, seconds)), (m,t,n)
                rows.append(dict(test=t, setup=m, field=kind, N=n, seconds=seconds, common=common, own512=own))
        print(t, len(rows), flush=True)
    save("reference_cost.csv", rows)


KEYS = ("common", "own512")


def compare():
    with (MEDIA/"reference_cost.csv").open() as f:
        points = list(csv.DictReader(f))
    by = {(r["test"], r["setup"], int(r["N"])):r for r in points}
    assert len(by) == len(points)
    targets = {t:float(by[t, BASE, 256]["common"]) for t in TESTS}
    curves = {}
    hits = {}
    for t in TESTS:
        for m in SETUPS:
            rows = [by[t,m,n] for n in (32,64,128,256) if (t,m,n) in by]
            curves[t,m] = rows
            for k in KEYS:
                pts = [dict(N=int(r["N"]), cost=float(r["seconds"]), error=float(r[k])) for r in rows]
                hits[t,m,k] = wp.at_error(dict(points=pts), targets[t]) if pts else None
    # Hold the cohort fixed and include the same 16 tests in both medians.
    eligible = [m for m in SETUPS if sum(all(hits[t,m,k] for k in KEYS) for t in TESTS) >= 12]
    fastest = {(t,k):min(hits[t,m,k][1] for m in eligible if hits[t,m,k]) for t in TESTS for k in KEYS}
    details = []
    results = {}
    for m in SETUPS:
        row = dict(setup=m, label=mf.name(m), eligible=m in eligible,
                   paired_hits=sum(all(hits[t,m,k] for k in KEYS) for t in TESTS))
        for k in KEYS:
            ratios = []
            for t in TESTS:
                hit = hits[t,m,k]
                ratios.append(hit[1]/fastest[t,k] if hit else np.inf)
                details.append(dict(setup=m, test=t, reference=k, target=targets[t], N=hit[0] if hit else "",
                                    seconds=hit[1] if hit else "", fastest_eligible_seconds=fastest[t,k],
                                    status=("upper bound" if hit[2] else "reached") if hit else
                                           ("missed" if curves[t,m] else "no pair")))
            row[k+"_hits"] = sum(np.isfinite(ratios))
            row[k+"_score"] = median(ratios) if m in eligible else ""
        results[m] = row
    orders = {}
    for k in KEYS:
        orders[k] = sorted(eligible, key=lambda m:results[m][k+"_score"])
        scores = [results[m][k+"_score"] for m in orders[k]]
        for m, r in results.items():
            r[k+"_rank"] = scores.index(r[k+"_score"])+1 if m in eligible else ""
    representatives = set({mf.pc.STYLE[m][0]:m for m in reversed(orders["common"])}.values())
    for k in KEYS:
        selected = [m for m in orders[k] if m in representatives]
        for m, r in results.items():
            r[k+"_family_rank"] = selected.index(m)+1 if m in representatives else ""
    save("reference_ranks.csv", list(results.values()))
    save("reference_targets.csv", details)
    return curves, targets, results, orders


def plot_curves(curves, targets):
    # Both versions use exactly the same axes, including vertical ranges.
    for key in KEYS:
        fig, axes = mf.plt.subplots(4, 4, figsize=(10, 9.6))
        fig.subplots_adjust(left=.082, right=.986, bottom=.175, top=.93, hspace=.43, wspace=.31)
        title = "Common reference" if key == "common" else "Each setup’s own 512² solution"
        fig.suptitle(title, y=.988, fontsize=14)
        for ax, t in zip(axes.flat, TESTS):
            visible = []
            for m in mf.WP_SHOW:
                rows = curves[t,m]
                if not rows:
                    continue
                mf.curve(ax, [float(r['seconds']) for r in rows], [float(r[key]) for r in rows], m, ms=3.4, lw=.9)
                visible.extend(float(r[k]) for r in rows for k in KEYS)
            ax.axhline(targets[t], color=mf.INK, lw=.85, ls=(0,(1,2)), zorder=0)
            ax.set_xscale("log")
            ax.set_yscale("log")
            lo, hi = np.log10([min(visible), max(visible)])
            pad = max(.09, .07*(hi-lo))
            ax.set_ylim(10**(lo-pad), 10**(hi+pad))
            ax.set_title(dict(mf.WP_ALL)[t], fontsize=10, pad=4)
            for axis in (ax.xaxis, ax.yaxis):
                axis.set_major_locator(mf.matplotlib.ticker.LogLocator(numticks=4))
                axis.set_minor_formatter(mf.matplotlib.ticker.NullFormatter())
            if hi-lo < 1.3:
                ax.yaxis.set_major_locator(mf.matplotlib.ticker.LogLocator(subs=(1,2,5)))
                ax.yaxis.set_major_formatter(mf.matplotlib.ticker.FuncFormatter(lambda y,_: f"{y:g}"))
            mf.ticks(ax)
        fig.text(.01,.55,r"End-time relative $L_1$ difference",rotation=90,va="center",fontsize=10)
        fig.text(.53,.12,"Cost in seconds on one H100 or 128 CPU cores",ha="center",fontsize=10)
        target = mf.Line2D([], [], color=mf.INK, ls=":", label="Fixed target")
        fig.legend(handles=mf.line_handles(mf.WP_SHOW,extra=[target]),loc="lower center",ncol=5,
                   columnspacing=1,handlelength=2,handletextpad=.5,fontsize=8.6,bbox_to_anchor=(.5,.012))
        fig.savefig(mf.OUT/f"cost_{key}.pdf")
        mf.plt.close(fig)


def plot_ranks(results, orders, families=False):
    # Select once, on the common side, so each line follows a fixed setup.
    selected = orders["common"]
    if families:
        selected = [m for m in selected if results[m]["common_family_rank"]]
    order = {k:[m for m in orders[k] if m in selected] for k in KEYS}
    size = len(selected)
    fig, ax = mf.plt.subplots(figsize=(10, .295*size+1.05))
    fig.subplots_adjust(left=.01,right=.99,top=.99,bottom=.01)
    ax.set(xlim=(0,1), ylim=(size+1.55,-.86))
    ax.axis("off")
    palette = ["#af5129","#68737c","#006e73"]
    for y in range(1, size+1, 2):
        ax.axhspan(y-.5,y+.5,color="#f4f6f7",lw=0)
    for x, ha, label in [(.012,"left","Common reference"),(.988,"right","Own 512² reference")]:
        ax.text(x,-.36,label,ha=ha,va="center",fontsize=12,weight="bold")
    for x, label in [(.013,"Rank"),(.195,"Setup"),(.329,"Cost"),(.389,"Hits"),
                     (.611,"Hits"),(.671,"Cost"),(.805,"Setup"),(.982,"Rank")]:
        ax.text(x,.14,label,ha="center",va="center",color=mf.MUTED,fontsize=8.5)
    for m in selected:
        a,b = [order[k].index(m)+1 for k in KEYS]
        color = palette[1+int(np.sign(a-b))]
        ax.plot([.418,.582],[a,b],color=color,lw=1.45 if a!=b else .8,marker="o",ms=3.5)
        for key, rank, side in zip(KEYS,(a,b),(0,1)):
            r = results[m]
            ax.text(.982 if side else .013,rank,str(rank),va="center",ha="center",color=color,fontsize=10,weight="bold")
            ax.text(.952 if side else .043,rank,r["label"],va="center",ha="right" if side else "left",fontsize=9.4)
            score = r[key+"_score"]
            label = f"{score:,.0f}" if score >= 100 else f"{score:.2f}"
            ax.text(.671 if side else .329,rank,label+"×",ha="center",va="center",fontsize=9)
            ax.text(.611 if side else .389,rank,str(r[key+"_hits"]),ha="center",va="center",fontsize=9,color=mf.MUTED)
    for x, text, color in zip((.32,.5,.68),("Moves down","Same rank","Moves up"),palette):
        ax.text(x,size+1.03,text,ha="center",va="center",color=color,fontsize=9.5,weight="bold")
    fig.savefig(mf.OUT/("cost_families.pdf" if families else "cost_ranks.pdf"))
    mf.plt.close(fig)


if __name__ == "__main__":
    if "--plot-only" not in sys.argv:
        measure()
    curves, targets, results, orders = compare()
    mf.style()
    plot_curves(curves, targets)
    plot_ranks(results, orders)
    plot_ranks(results, orders, families=True)
