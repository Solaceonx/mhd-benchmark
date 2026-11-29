"""Uniform-grid MPI-AMRVAC references with the sweep's initial conditions and field order."""
import argparse
import os
from pathlib import Path
import shlex
import subprocess
import sys
import time

import numpy as np

BUNDLE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BUNDLE/"codes"))
import external as X

TESTS = ("brio_wu_rotated", "orszag_tang", "kh_uniform")
FIELDS = ("rho", "m1", "m2", "m3", "e", "b1", "b2", "b3", "psi")


def deck(n, gamma, end, robust=False):
    flux, limiter, courant = ("hll", "minmod", 0.25) if robust else ("hlld", "cada3", 0.35)
    return f"""&filelist
  base_filename='abel'
/
&savelist
  itsave(1,2)=0
  dtsave_dat={end}
  dtsave_log={end/20}
/
&stoplist
  time_max={end}
  final_dt_reduction=.true.
/
&methodlist
  time_stepper='threestep'
  time_integrator='ssprk3'
  flux_scheme=20*'{flux}'
  limiter=20*'{limiter}'
/
&boundlist
  typeboundary_min1=8*'periodic'
  typeboundary_max1=8*'periodic'
  typeboundary_min2=8*'periodic'
  typeboundary_max2=8*'periodic'
/
&meshlist
  refine_max_level=1
  domain_nx1={n}, domain_nx2={n}
  block_nx1={min(n,64)}, block_nx2={min(n,64)}
  xprobmin1=0.0, xprobmax1=1.0
  xprobmin2=0.0, xprobmax2=1.0
/
&paramlist
  courantpar={courant}
/
&mhd_list
  typedivbfix='glm'
  mhd_gamma={gamma}
/
"""


def snapshot(path, n, dat):
    """Read one AMRVAC uniform snapshot using upstream's native format reader."""
    with path.open("rb") as stream:
        header = dat.get_header(stream)
        if header["ndim"] != 2 or header["levmax"] != 1 or tuple(header["domain_nx"]) != (n,n):
            raise ValueError(f"Expected a uniform {n}² AMRVAC snapshot: {path}")
        names = [header["w_names"].index(field) for field in FIELDS]
        levels, indices, offsets = dat.get_tree_info(stream)
        block = header["block_nx"]
        expected = (n//block[0], n//block[1])
        seen = np.zeros(expected, dtype=bool)
        state = np.empty((n,n,1,len(FIELDS)), dtype=np.float32)
        for level, index, offset in zip(levels, indices, offsets, strict=True):
            key = tuple(index-1)
            if level != 1 or np.any(index < 1) or np.any(index > expected) or seen[key]:
                raise ValueError(f"Invalid or duplicate AMRVAC block index: {index}")
            seen[key] = True
            lo = (index-1)*block
            hi = lo + block
            w = dat.get_single_block_data(stream, int(offset), (*block, header["nw"]))
            state[lo[0]:hi[0],lo[1]:hi[1],0,:] = w[...,names]
    if not seen.all() or not np.isfinite(state).all() or np.min(state[...,0]) <= 0:
        raise ValueError(f"Invalid or incomplete AMRVAC snapshot: {path}")
    return header["time"], header["it"], state


def run(args):
    config = X.load_config(BUNDLE/"configs"/f"{args.test}.toml")
    n = args.n
    end = float(config["t_end"])
    gamma = X.gamma_of(config)
    if n < 16 or n % min(n,64) != 0 or any(g <= 0 or n % g for g in args.restrict):
        raise ValueError("The domain must pack complete blocks and the restriction grids must divide N")
    sys.path.insert(0, str(args.source/"tools/python/amrvac_pytools/datfiles/reading"))
    import datfile_utilities as dat
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    prefix = work/"ic"
    X.write_spec(BUNDLE/"configs"/f"{args.test}.toml", n, prefix, 42, state=True, plane=True)
    (work/"abel.par").write_text(deck(n, gamma, end, args.robust))
    started = time.monotonic()
    with (work/"amrvac.log").open("w") as log:
        proc = subprocess.run([*shlex.split(args.launch), str(args.exe), "-i", "abel.par"], cwd=work,
                              env=dict(os.environ, ABEL_IC_PREFIX=str(prefix), ABEL_IC_N=str(n)),
                              stdout=log, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError(f"AMRVAC exited {proc.returncode}; see {work/'amrvac.log'}")
    native = sorted(work.glob("abel*.dat"))
    if len(native) < 2:
        raise RuntimeError("AMRVAC did not write both endpoints")
    t0, _, actual = snapshot(native[0], n, dat)
    expected = np.memmap(str(prefix)+".state", dtype="<f4", mode="r", shape=actual.shape, order="F")
    if abs(t0) > 1e-12 or not np.array_equal(actual, expected):
        raise ValueError("AMRVAC's loaded initial state differs from the sweep input")
    del actual, expected
    t, steps, state = snapshot(native[-1], n, dat)
    if abs(t-end) > 2e-8:
        raise ValueError(f"AMRVAC ended at {t}; requested {end}")
    for g in args.restrict:
        X.write_state(work/f"ref_N{g}_final.bin", X.block_average(state,n//g), False)
    solver = "HLL, minmod, SSPRK3, GLM" if args.robust else "HLLD, Cada3, SSPRK3, GLM"
    record = dict(code="MPI-AMRVAC", version="v3.2 (c45d846)", solver=solver,
                  initial_state_verified=True, test=args.test, N=n, t=t, steps=steps, gamma=gamma,
                  restrict_to=args.restrict, wall_seconds=time.monotonic()-started)
    (work/"run.toml").write_text(X.toml_dump(record))
    print(X.toml_dump(record), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("test", choices=TESTS)
    p.add_argument("n", type=int)
    p.add_argument("work", type=Path)
    p.add_argument("--exe", required=True, type=Path)
    p.add_argument("--source", required=True, type=Path)
    p.add_argument("--launch", default="")
    p.add_argument("--restrict", type=int, nargs="+", required=True)
    p.add_argument("--robust", action="store_true", help="use HLL/minmod at CFL 0.25")
    run(p.parse_args())
