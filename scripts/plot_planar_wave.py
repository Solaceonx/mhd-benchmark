"""Replot matched GIZMO wave histories from the review CSV or pilot folders."""
import csv
import sys
import tomllib
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import manuscript_figures as mf

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs/configuration-wave.csv"


def histories(roots):
    for root in roots:
        for p in sorted(Path(root).glob("*/alfven*-gizmo-mfm-run-*/check.json")):
            f, = (p.parent / "data").glob("*_r1/run.toml")
            m = tomllib.loads(f.read_text())
            assert m["status"] == "complete" and len(m["frames"]) == 21
            for frame in m["frames"]:
                yield dict(test=m["test"], N=m["N"], tag=p.parent.parent.name,
                           phase=frame["time"]/m["t_end_requested"],
                           error=frame["errors"]["magnetic_relative_L1"])


def main(roots):
    if roots:
        rows = list(histories(roots))
        with DATA.open("w") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with DATA.open() as f:
        rows = list(csv.DictReader(f))
    grids = sorted({int(r["N"]) for r in rows})
    mf.style()
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(mf.FULL, 2.8), layout="constrained")
    for ax, test, title in zip(axes, ["alfven", "alfven_oblique"], ["(a)  Aligned", "(b)  Oblique"]):
        for tag, label, color in [("stock", "Stock", "#b14420"), ("keepvz", r"Retain $v_z$", "#00756b")]:
            for n, line in zip(grids, [":", "--", "-"][-len(grids):], strict=True):
                series = [r for r in rows if r["test"] == test and r["tag"] == tag and int(r["N"]) == n]
                assert len(series) == 21
                ax.semilogy([float(r["phase"]) for r in series], [float(r["error"]) for r in series],
                            line, color=color, label=f"{label}, {n}²")
        ax.set(xlabel="Time / wave period", xlim=(0, 1))
        ax.set_title(title, loc="left", fontsize=9)
        ax.grid(alpha=.15)
    axes[0].set_ylabel(r"Relative magnetic field $L_1$ error")
    fig.legend(loc="outside upper center", ncol=len(grids), handles=[line for pair in zip(axes[0].lines[:len(grids)], axes[0].lines[len(grids):]) for line in pair])
    mf.fit_text(fig, mf.FULL)
    fig.savefig(ROOT / "paper_figures/configuration_wave.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1:])
