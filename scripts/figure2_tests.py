"""Expanded resolution plots for the Main Figures page, using the Figure 1 and 9 measurements."""
import numpy as np

import added_tests
import manuscript_figures as mf

GROUPS = {
    "waves": ("Waves and field loop", ("entropy", "alfven", "alfven_oblique", "fast_wave", "slow_wave", "field_loop_novz")),
    "shocks": ("Shock tubes and blasts", ("brio_wu", "brio_wu_rotated", "toth", "toth_bn", "blast_2d_b0", "blast_2d_b50", "blast_2d_b100")),
    "flows": ("Vortices, shear and reconnection", ("orszag_tang", "rotor", "kh_uniform", "kh_localized", "current_sheet", "gem")),
}
LABELS = {test: (title, field) for test, title, field in mf.ACCURACY}
LABELS.update(fast_wave=("Fast wave", "density"), slow_wave=("Slow wave", "density"),
              toth=("Tóth shock tube", "density"), toth_bn=("Tóth: field along the flow", "normal field"), kh_uniform=("KH, uniform field", "density"),
              kh_localized=("KH, localized field", "density"))
METHODS = (("athenak_matched", "s"),) + mf.ACC_ABEL + mf.ACC_BEST
GRIDS = added_tests.GRIDS


def measurements(test, field, extra):
    # Toth: the density error against AthenaK at 4096^2, as every other test; toth_bn: the field along the flow
    # (lyxia, 2026-12-17: Toth "on the same footing as the other tests"; the B_n panel keeps the wrong jump visible)
    key = {"toth": "toth_density", "toth_bn": "toth"}.get(test, test)
    if test in added_tests.TESTS or test == "toth_bn":
        return {n: {m: (g[key][n][1] if test == "toth_bn" else g[key][n])
                    for m, g in extra.items() if n in g[key]} for n in GRIDS}
    return {n: mf.endpoint_errors(test, n, field) for n in GRIDS}


def plot(group, tests, extra):
    # drawn at the page width, three panels a row (2026-12-17; before: 10-13 in wide, so its text printed at 4-6 pt)
    cols, nrows = 3, -(-len(tests)//3)
    fig, axes = mf.plt.subplots(nrows, cols, figsize=(mf.FULL, 2.3*nrows + (.2 if len(tests) % 3 else 1.0)))
    for ax in axes.flat[len(tests):]:ax.axis("off")
    handles = {}
    for ax, test in zip(axes.flat, tests):
        title, field = LABELS[test]
        values = measurements(test, field, extra)
        first = []
        for m, marker in METHODS:
            y = np.array([values[n].get(m, np.nan) for n in GRIDS])
            valid = np.isfinite(y) & (y > 0)
            if valid.sum() < 2:
                continue
            first.append(y[valid][0])
            color = mf.pc.color(m)
            hollow = m.startswith(("glm_", "ct_"))
            line, = ax.plot(GRIDS, np.where(valid, y, np.nan), color=color, marker=marker, ms=3, lw=.85,
                            mfc="white" if hollow else color, mew=.85, ls="--" if m == "athenak_matched" else "-")
            handles[m] = line
        if not first:
            raise ValueError(test)
        print(test, len(first), "curves")
        if group == "waves" and test != "field_loop_novz":
            for order, ls in [(1, ":"), (2, "--"), (4, "-.")]:
                line, = ax.plot(GRIDS, 2*max(first)*(32/np.array(GRIDS))**order, color=mf.MUTED,
                                lw=.7, ls=ls, zorder=1)
                handles[order] = line
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.set_xticks(GRIDS, [str(n) for n in GRIDS])
        ax.set_xlim(28, 585)
        ax.xaxis.set_minor_locator(mf.matplotlib.ticker.NullLocator())
        lo, hi = ax.get_ylim()
        if hi / lo < 75:
            tick = mf.matplotlib.ticker
            ax.yaxis.set_major_locator(tick.LogLocator(subs=(1, 2, 5)))
            ax.yaxis.set_major_formatter(tick.FuncFormatter(lambda y, _: f"{y:g}"))
            ax.yaxis.set_minor_formatter(tick.NullFormatter())
        ax.set_title(title, fontsize=11)
        ax.set_ylabel("Mean fractional $B_n$ departure" if test == "toth_bn" else
                      ("Magnetic" if field == "magnetic" else "Density") + " $L_1$ error", fontsize=9)
        ax.tick_params(labelsize=8.5)
        if ax.get_subplotspec().is_last_row() or test == "toth_bn":
            ax.set_xlabel("Cells per side", fontsize=9)
        mf.ticks(ax)
    labels = {m: mf.pc.plain(mf.pc.STYLE[m][2]) + (" (2nd order)" if m=="athenak_matched" else "") for m,_ in METHODS}
    labels.update({k: rf"$\propto N^{{-{k}}}$" for k in (1, 2, 4)})
    keys = [m for m in labels if m in handles]
    spare = list(axes.flat[len(tests):])
    if spare:                                      # an empty panel holds the legend (the shocks group: 7 panels in 2 x 4)
        mf.fit_text(fig, mf.FULL);fig.tight_layout(pad=.4, h_pad=.8, w_pad=.5)
        a, b = spare[0].get_position(), spare[-1].get_position()          # the legend across the empty slots
        leg = fig.add_axes([a.x0, a.y0, b.x1 - a.x0, a.height]);leg.axis("off")
        leg.legend([handles[m] for m in keys], [labels[m] for m in keys], loc="center", ncol=2, fontsize=mf.SMALL_PT,
                   handlelength=1.8, handletextpad=.4, columnspacing=1.0, frameon=False)
    else:
        fig.legend([handles[m] for m in keys], [labels[m] for m in keys], loc="lower center", ncol=4,
                   fontsize=mf.SMALL_PT, handlelength=1.8, handletextpad=.4, columnspacing=.9, bbox_to_anchor=(.5,.002))
        mf.fit_text(fig, mf.FULL);fig.tight_layout(rect=(0,.25 if group=="waves" else .22,1,1),pad=.4,h_pad=.8,w_pad=.5)
    fig.savefig(mf.OUT/f"convergence_{group}.pdf")
    mf.plt.close(fig)


if __name__ == "__main__":
    mf.style()
    extra = added_tests.table()
    for group, (_, tests) in GROUPS.items():
        plot(group, tests, extra)
