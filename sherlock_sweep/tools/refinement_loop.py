"""Compare a crossing of a temporary AMR stripe with uniform-grid field-loop runs."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

BUNDLE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BUNDLE/"codes"))
import external as X


def measure(u, divb):
    if not math.isclose(u["time"],divb["time"],abs_tol=1e-9):
        raise ValueError("Field and face-divergence snapshots have different times")
    divergence = {tuple(loc): v for loc,v in zip(divb["mb_logical"],divb["mb_data"]["divb"],strict=True)}
    volume = energy = unsigned_bx = error = reference = 0.0
    max_div = max_bz = ncell = 0
    time = u["time"]
    for m,(lo,box) in enumerate(zip(u["mb_logical"],u["mb_geometry"],strict=True)):
        bx,by,bz = (u["mb_data"][key][m][0].astype(float) for key in ("bcc1","bcc2","bcc3"))
        face_div = divergence.pop(tuple(lo))
        if not all(np.isfinite(b).all() for b in (bx,by,bz,face_div)):
            raise ValueError(f"Non-finite loop data at t={time}")
        ny,nx = bx.shape
        x = np.linspace(box[0],box[1],nx+1)
        y = np.linspace(box[2],box[3],ny+1)
        dx,dy = (box[1]-box[0])/nx,(box[3]-box[2])/ny
        potential = 1e-3*np.maximum(0,0.3-np.hypot((x[None,:]-2*time)%1-0.5,(y[:,None]-time)%1-0.5))
        ex = np.diff(potential,axis=0)/dy
        ey = -np.diff(potential,axis=1)/dx
        ex,ey = (ex[:,:-1]+ex[:,1:])*0.5,(ey[:-1]+ey[1:])*0.5
        weight = dx*dy
        ncell += nx*ny
        volume += weight*nx*ny
        energy += 0.5*weight*np.sum(bx**2+by**2+bz**2)
        unsigned_bx += weight*np.sum(np.abs(bx))
        error += weight*np.sum(np.sqrt((bx-ex)**2+(by-ey)**2+bz**2))
        reference += weight*np.sum(np.hypot(ex,ey))
        max_div = max(max_div,float(np.max(np.abs(face_div))))
        max_bz = max(max_bz,float(np.max(np.abs(bz))))
    if divergence or not math.isclose(volume,1,abs_tol=1e-10):
        raise ValueError(f"Leaf cells fail to cover the periodic box at t={time}")
    return dict(time=time, cycle=u["cycle"], cells=ncell, finest_level=int(u["mb_logical"][:,-1].max()),
                magnetic_energy=energy, unsigned_bx=unsigned_bx, relative_magnetic_l1=error/reference,
                max_face_divergence=max_div, max_abs_bz=max_bz)


def run_case(exe, work, n, block, adaptive):
    work.mkdir()
    source = BUNDLE/"configs/field_loop.toml"
    config = X.load_config(source)
    config.update(t_end=1.0,frames=21)
    spec = work/"loop"
    X.write_spec(source,n,spec,42)
    deck = X.athenak_input(config,n,str(spec.with_suffix(".spec")),X.VARIANTS["athenak"]["plm_hlld"],
                          "plane",True,"loop",meshblock=block,single_file_per_rank=False)
    deck += "\n<output2>\nfile_type = bin\nvariable = mhd_divb\ndt = 0.05\nsingle_file_per_rank = false\n"
    if adaptive:
        deck = deck.replace("<problem>\n","<problem>\nloop_refinement = true\n")
        max_blocks = 4*(n//block)**2
        deck += ("\n<mesh_refinement>\nrefinement = adaptive\nnum_levels = 2\nncycle_check = 1\n"
                 f"max_nmb_per_rank = {max_blocks}\n\n<amr_criterion1>\nmethod = user\n")
    (work/"athinput").write_text(deck)
    with (work/"athena.log").open("w") as log:
        subprocess.run([str(exe),"-i","athinput","-d",str(work)],cwd=work,stdout=log,
                       stderr=subprocess.STDOUT,check=True,env=dict(os.environ,OMP_NUM_THREADS="1"))

    # The suite reader configures the pinned upstream binary reader and its optional dependencies.
    fields = sorted((work/"bin").glob("loop.mhd_u_bcc.*.bin"))
    X.read_athenak(fields[0],n)
    from bin_convert import read_binary
    rows = [measure(read_binary(str(path)),read_binary(str(path.with_name(path.name.replace("mhd_u_bcc","mhd_divb")))))
            for path in fields]
    if len(rows) != 21 or not math.isclose(rows[-1]["time"],1,abs_tol=1e-8):
        raise ValueError(f"Did not finish a full crossing: {work}")
    if adaptive and (rows[0]["finest_level"] != 0 or rows[-1]["finest_level"] != 0
                     or max(r["finest_level"] for r in rows) != 1):
        raise ValueError("Expected the stripe to refine once and then derefine")
    with (work/"crossing.csv").open("w") as stream:
        writer = csv.DictWriter(stream,fieldnames=rows[0]); writer.writeheader(); writer.writerows(rows)
    end = rows[-1]
    wall = re.findall(r"cpu time used\s*=\s*([\d.eE+-]+)",(work/"athena.log").read_text())
    return dict(case=work.name, base_grid=n, block=block, adaptive=adaptive,
                solver_seconds=float(wall[-1]), final_relative_magnetic_l1=end["relative_magnetic_l1"],
                retained_magnetic_energy=end["magnetic_energy"]/rows[0]["magnetic_energy"],
                retained_unsigned_bx=end["unsigned_bx"]/rows[0]["unsigned_bx"],
                peak_face_divergence=max(r["max_face_divergence"] for r in rows),
                peak_abs_bz=max(r["max_abs_bz"] for r in rows), peak_cells=max(r["cells"] for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe",type=Path)
    parser.add_argument("work",type=Path)
    parser.add_argument("--base",type=int,default=64)
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True,exist_ok=False)
    n = args.base
    block = max(8,n//8)
    cases = ((n,block,False),(n,block,True),(2*n,2*block,False))
    records = [run_case(args.exe.resolve(),work/f"{'adaptive' if amr else 'uniform'}-{size}",size,b,amr)
               for size,b,amr in cases]
    summary = json.dumps(records,indent=2,allow_nan=False)
    (work/"summary.json").write_text(summary+"\n")
    print(summary)
