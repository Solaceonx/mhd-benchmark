"""Drive the Mach 9 box and export a common conserved state and CT face fields."""
import argparse
import csv
import json
import math
from pathlib import Path
import shlex
import subprocess
import sys

import numpy as np

BUNDLE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BUNDLE/"codes"))
import external as X
from athenak_restart import measure_snapshot, restrict_checkpoint


def driven_deck(config, n, spec, injection, relaxation, restart_every, forcing_seed=1, meshblock=None):
    settings = dict(X.VARIANTS["athenak"]["matched"], fofc=True)
    deck = X.athenak_input(config, n, str(spec), settings, "cube", True, "abel",
                          restart_every, meshblock=meshblock, single_file_per_rank=False)
    deck = deck.replace("<problem>\n", f"<problem>\nuser_srcs = true\nthermal_relaxation_time = {relaxation}\n")
    return deck + f"\n<turb_driving>\ntcorr = {1/18}\ndedt = {injection}\nnlow = 1\nnhigh = 2\nrandom_seed = {forcing_seed}\n"


def restart_fields(path, n, ghosts):
    """Read the last one-block FP64 MHD+forcing payload, including its native face fields."""
    side = n + 2*ghosts
    cell_count = side**3
    face_count = side**2*(side+1)
    payload = 8*(8*cell_count + 3*face_count)  # five conserved and three forcing fields
    if path.stat().st_size <= payload:
        raise ValueError(f"Truncated AthenaK restart: {path}")
    with path.open("rb") as stream:
        stream.seek(-payload-8, 2)
        if int(np.fromfile(stream, "<u8", 1)[0]) != payload:
            raise ValueError(f"Expected a one-block FP64 MHD+forcing restart: {path}")
        arrays = [np.fromfile(stream, "<f8", int(np.prod(shape))).reshape(shape) for shape in
                  ((5,side,side,side), (side,side,side+1), (side,side+1,side), (side+1,side,side))]
    s = slice(ghosts, ghosts+n)
    e = slice(ghosts, ghosts+n+1)
    u, bx, by, bz = arrays
    return u[:,s,s,s], bx[s,s,e], by[s,e,s], bz[e,s,s]


def export_state(native, endpoint, prefix, n):
    conserved, bx, by, bz = restart_fields(native, n, 3)
    for face, axis in ((bx,2), (by,1), (bz,0)):
        if not np.allclose(face.take(0, axis), face.take(-1, axis), atol=1e-10, rtol=1e-10):
            raise ValueError("The restart's two periodic faces disagree")
    div = np.diff(bx, axis=2) + np.diff(by, axis=1) + np.diff(bz, axis=0)
    if not np.isfinite(div).all() or np.max(np.abs(div)) > 1e-10:
        raise ValueError("The AthenaK restart does not have a solenoidal face field")
    centered = np.stack(((bx[:,:,:-1]+bx[:,:,1:])/2, (by[:,:-1,:]+by[:,1:,:])/2,
                         (bz[:-1,:,:]+bz[1:,:,:])/2))
    state = np.concatenate((conserved, centered, np.zeros_like(conserved[:1])))
    if not np.allclose(state, endpoint.transpose(3,2,1,0), atol=2e-7, rtol=2e-7):
        raise ValueError("Restart fields do not match the final driven snapshot")
    state.astype("<f4").tofile(f"{prefix}.state")
    for i, face in enumerate((bx[:,:,:-1], by[:,:-1,:], bz[:-1,:,:]), 1):
        face.astype("<f4").tofile(f"{prefix}.face{i}")
    return float(n*np.max(np.abs(div)))


def measure(u, gamma):
    rho = u[...,0]
    velocity_sq = np.sum(u[...,1:4]**2, axis=-1)/rho**2
    field = u[...,5:8]
    pressure = (gamma-1)*(u[...,4] - 0.5*(rho*velocity_sq + np.sum(field**2, axis=-1)))
    if not np.isfinite(u).all() or np.min(rho) <= 0 or np.min(pressure) <= 0:
        raise ValueError("A driven snapshot has invalid density, pressure, or fields")
    return (float(np.sqrt(np.mean(velocity_sq*rho/(gamma*pressure)))),
            float(0.5*np.mean(rho*velocity_sq)),
            float(0.5*np.mean(np.sum((field - field.mean(axis=(0,1,2)))**2, axis=-1))))


def saturation(rows, end):
    """Check the checkpoint against two adjacent three-correlation-time windows."""
    half = 3/18
    times = rows[:,0]
    previous = rows[(times >= end-2*half) & (times < end-half),1:]
    recent = rows[(times >= end-half) & (times <= end+2e-8),1:]
    earlier_mean, later_mean = previous.mean(axis=0), recent.mean(axis=0)
    drift = np.abs(later_mean[1:] / earlier_mean[1:] - 1)
    endpoint = recent[-1,0]
    accepted = bool(len(previous) >= 3 and len(recent) >= 3 and 8 <= later_mean[0] <= 10
                    and 8 <= endpoint <= 10 and np.all(drift <= 0.2))
    return dict(plateau=accepted, checkpoint_time=float(end), recent_rms_mach=float(later_mean[0]),
                selected_rms_mach=float(endpoint), relative_kinetic_change=float(drift[0]),
                relative_magnetic_change=float(drift[1]))


def run(args):
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    original = BUNDLE/"configs/decay_supersonic.toml"
    config = X.load_config(original)
    config.update(t_end=args.duration, frames=round(args.duration/args.sample)+1, max_steps_per_n=600)
    out_interval = args.duration/(config["frames"]-1)
    restart_every = max(1, round(0.2/out_interval))
    spec = work/"drive"
    X.write_spec(original, args.n, spec, args.seed)
    deck = work/"drive.athinput"
    deck.write_text(driven_deck(config, args.n, spec.with_suffix(".spec"), args.injection,
                                args.relaxation, restart_every, args.forcing_seed, args.meshblock))
    with (work/"drive.log").open("w") as log:
        proc = subprocess.run([*shlex.split(args.launch), str(args.exe), "-i", str(deck), "-d", str(work)],
                              cwd=work, stdout=log, stderr=subprocess.STDOUT)
    rows = []
    frames = sorted((work/"bin").glob("abel.mhd_u_bcc.*.bin"))
    for path in frames:
        if args.meshblock is None:
            t, _, state = X.read_athenak(path, args.n)
            rows.append((t, *measure(state, X.gamma_of(config))))
        else:
            rows.append(measure_snapshot(path, args.n, X.gamma_of(config)))
    with (work/"driven.csv").open("w") as handle:
        writer = csv.writer(handle)
        writer.writerow(("time","mach","kinetic","magnetic_fluctuations"))
        writer.writerows(rows)
    snapshots = np.asarray(rows).reshape(-1, 4)
    if (proc.returncode or len(rows) != config["frames"]
            or not math.isclose(rows[-1][0], args.duration, abs_tol=2e-8)):
        raise RuntimeError(f"Driving did not reach t={args.duration}; see {work/'drive.log'}")

    summary = dict(grid=args.n, seed=args.seed, forcing_seed=args.forcing_seed,
                   gamma=X.gamma_of(config), drive_end=args.duration,
                   forcing_rate=args.injection, relaxation_time=args.relaxation,
                   **saturation(snapshots, args.duration))
    summary["plateau"] = False
    for native in sorted((work/"rst").glob("abel.*.rst"), reverse=True):
        frame = min(int(native.stem.split(".")[-1])*restart_every, len(rows)-1)
        t = rows[frame][0]
        if t < min(1.0, args.duration) - 2e-8:
            break
        diagnostics = saturation(snapshots, t)
        if diagnostics["plateau"]:
            summary.update(diagnostics, restart=native.name)
            if args.meshblock is None:
                _, _, endpoint = X.read_athenak(frames[frame], args.n)
                summary["max_face_divergence"] = export_state(native, endpoint, work/"common", args.n)
            else:
                grids = args.restrict or [args.n]
                summary["meshblock"] = args.meshblock
                summary["restricted"] = restrict_checkpoint(native, work/"states", args.n, args.meshblock,
                                                             3, grids, endpoint=frames[frame])
            break
    (work/"drive-summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))
    return 0 if summary["plateau"] else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--n", type=int, default=128)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--forcing-seed", type=int, default=1)
    parser.add_argument("--meshblock", type=int)
    parser.add_argument("--restrict", type=int, nargs="+")
    parser.add_argument("--duration", type=float, default=1.2)
    parser.add_argument("--sample", type=float, default=0.04)
    parser.add_argument("--injection", type=float, default=24.0)
    parser.add_argument("--relaxation", type=float, default=0.03)
    parser.add_argument("--launch", default="srun --gpu-bind=single:1")
    sys.exit(run(parser.parse_args()))
