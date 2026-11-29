"""Export a uniform AthenaK MPI checkpoint to conservatively coarsened CT initial states."""
import argparse
from contextlib import contextmanager
from itertools import zip_longest
import json
from pathlib import Path
import struct

import numpy as np


@contextmanager
def snapshot_blocks(path):
    """Stream leaf blocks from a pinned AthenaK binary snapshot."""
    with path.open("rb") as stream:
        if not stream.readline().strip().endswith(b"version=1.1"):
            raise ValueError(f"Unsupported AthenaK snapshot format: {path}")
        count = int(stream.readline().split(b"=")[-1])
        header = dict(tuple(item.strip() for item in stream.readline().split(b"=")) for _ in range(count-1))
        variables = int(stream.readline().split(b"=")[-1])
        names = stream.readline().split()[1:]
        indices = [names.index(x) for x in (b"dens",b"mom1",b"mom2",b"mom3",b"ener",b"bcc1",b"bcc2",b"bcc3")]
        skip = int(stream.readline().split(b"=")[-1])
        stream.seek(skip,1)
        coordinate_bytes = int(header[b"size of location"])
        real_bytes = int(header[b"size of variable"])
        if coordinate_bytes not in (4,8) or real_bytes not in (4,8) or len(names) != variables:
            raise ValueError(f"Invalid AthenaK binary sizes: {path}")

        def fields():
            while block := stream.read(40):
                il,iu,jl,ju,kl,ku,x,y,z,level = struct.unpack("<10i",block)
                stream.seek(6*coordinate_bytes,1)
                shape = (variables,ku-kl+1,ju-jl+1,iu-il+1)
                data = np.fromfile(stream,dtype=f"<f{real_bytes}",count=int(np.prod(shape))).reshape(shape)
                if level != 0:
                    raise ValueError("A reference input must be a uniform AthenaK mesh")
                yield (x,y,z), data[indices]

        yield float(header[b"time"]), fields()


def measure_snapshot(path, n, gamma):
    sums = np.zeros(6)
    cells = 0
    with snapshot_blocks(path) as (time, fields):
        seen = set()
        for loc,block in fields:
            if loc in seen:
                raise ValueError(f"Duplicate snapshot block {loc} at t={time}")
            seen.add(loc)
            rho = block[0].astype(float)
            kinetic = np.sum(block[1:4].astype(float)**2,axis=0)/(2*rho)
            field = block[5:8].astype(float)
            mag = 0.5*np.sum(field**2,axis=0)
            pressure = (gamma-1)*(block[4]-kinetic-mag)
            if not np.isfinite(block).all() or np.min(rho) <= 0 or np.min(pressure) <= 0:
                raise ValueError(f"A driven snapshot has invalid state in block {loc} at t={time}")
            sums[:3] += (np.sum(2*kinetic/(gamma*pressure)), np.sum(kinetic), np.sum(mag))
            sums[3:] += field.sum(axis=(1,2,3))
            cells += rho.size
    if cells != n**3:
        raise ValueError(f"Expected {n**3} cells in {path}, got {cells}")
    means = sums/cells
    return (time,float(np.sqrt(means[0])),float(means[1]),float(max(0,means[2]-0.5*np.dot(means[3:],means[3:]))))


def blocks(path, n, block, ghosts, forcing):
    side = block + 2*ghosts
    shapes = ((5,side,side,side), (side,side,side+1), (side,side+1,side), (side+1,side,side))
    counts = [int(np.prod(shape)) for shape in shapes]
    payload = 8*(sum(counts) + (3*side**3 if forcing else 0))
    raw = np.memmap(path, mode="r", dtype="u1")
    marker = b"<par_end>\n"
    offset = bytes(raw[:40000]).find(marker)
    if offset < 0:
        raise ValueError(f"Missing AthenaK restart parameter header: {path}")
    offset += len(marker)
    count, root = struct.unpack_from("<ii", raw, offset)
    width = n//block
    if count != width**3:
        raise ValueError(f"Expected {width**3} uniform MeshBlocks, found {count}")
    # The pinned fp64 writer packs 3 ints, 2 Reals, RegionSize and 2 RegionIndcs.
    location_offset = offset + 3*4 + 2*8 + 9*8 + 2*19*4
    locations = np.ndarray((count, 4), "<i4", buffer=raw, offset=location_offset)
    expected = {(x,y,z,root) for x in range(width) for y in range(width) for z in range(width)}
    if set(map(tuple, locations)) != expected:
        raise ValueError("The checkpoint does not cover a uniform periodic cube")
    data_offset = len(raw) - count*payload
    # The driving checkpoint stores the 296-byte RNG state before the size field.
    expected_offset = location_offset + count*(4*4+4) + (296 if forcing else 0) + 8
    if data_offset != expected_offset or struct.unpack_from("<Q", raw, data_offset-8)[0] != payload:
        raise ValueError("Unexpected AthenaK restart layout or truncated payload")
    s = slice(ghosts,ghosts+block)
    edge = slice(ghosts,ghosts+block+1)
    for gid,(x,y,z,_) in enumerate(locations):
        offset = data_offset + gid*payload
        fields = []
        for shape,count in zip(shapes,counts,strict=True):
            fields.append(np.ndarray(shape, "<f8", buffer=raw, offset=offset))
            offset += count*8
        u,bx,by,bz = fields
        yield (x,y,z), u[:,s,s,s], (bx[s,s,edge],by[s,edge,s],bz[edge,s,s])


def restrict_checkpoint(path, dest, n, block, ghosts, grids, forcing=True, endpoint=None):
    if n % block or any(g < 1 or n % g or block % (n//g) for g in grids):
        raise ValueError("The requested grids must divide the checkpoint's MeshBlocks")
    dest.mkdir(parents=True, exist_ok=False)
    output = {}
    for g in grids:
        p = dest/f"N{g}"
        p.mkdir()
        shape = (g,g,g)
        state = np.memmap(p/"common.state", dtype="<f4", mode="w+", shape=(9,*shape))
        faces = tuple(np.memmap(p/f"common.face{i}", dtype="<f4", mode="w+", shape=shape) for i in range(1,4))
        output[g] = (state,faces)
    def checked_blocks():
        restart = blocks(path,n,block,ghosts,forcing)
        if not isinstance(endpoint,Path):
            yield from restart
            return
        with snapshot_blocks(endpoint) as (_, snapshot):
            for raw, saved in zip_longest(restart,snapshot):
                if raw is None or saved is None or raw[0] != saved[0]:
                    raise ValueError("Checkpoint and snapshot have different block ordering or coverage")
                verify_snapshot(raw[1],raw[2],saved[1],raw[0])
                yield raw

    for (x,y,z),u,(bx,by,bz) in checked_blocks():
        divergence = np.diff(bx,axis=2) + np.diff(by,axis=1) + np.diff(bz,axis=0)
        if not np.isfinite(u).all() or not np.isfinite(divergence).all() or np.max(np.abs(divergence)) > 1e-10:
            raise ValueError(f"Invalid native checkpoint at block {(x,y,z)}")
        if isinstance(endpoint,np.ndarray):
            source = tuple(slice(q*block,(q+1)*block) for q in (x,y,z))
            verify_snapshot(u,(bx,by,bz),endpoint[source].transpose(3,2,1,0)[:8],(x,y,z))
        for g,(state,faces) in output.items():
            r = n//g
            b = block//r
            target = tuple(slice(q*b,(q+1)*b) for q in (z,y,x))
            state[(slice(5),*target)] = u.reshape(5,b,r,b,r,b,r).mean(axis=(2,4,6))
            faces[0][target] = bx[:,:,:-1:r].reshape(b,r,b,r,b).mean(axis=(1,3))
            faces[1][target] = by[:,:-1:r,:].reshape(b,r,b,b,r).mean(axis=(1,4))
            faces[2][target] = bz[:-1:r,:,:].reshape(b,b,r,b,r).mean(axis=(2,4))

    summary = {}
    for g,(u,(bx,by,bz)) in output.items():
        maximum = 0.0
        for k in range(g):
            # Recompute B at cell centres from the area-averaged periodic faces.
            vs = bx[k].astype(float), by[k].astype(float), bz[k].astype(float)
            forward = np.roll(vs[0],-1,axis=1), np.roll(vs[1],-1,axis=0), bz[(k+1)%g].astype(float)
            for c,(a,b) in enumerate(zip(vs,forward,strict=True),5):
                u[c,k] = 0.5*(a+b)
            maximum = max(maximum,float(np.max(np.abs(sum(b-a for a,b in zip(vs,forward,strict=True))))))
            q = u[:8,k].astype(float)
            if np.min(q[0]) <= 0:
                raise ValueError(f"Invalid restricted density at N={g}, plane {k}")
            internal = q[4] - 0.5*(np.sum(q[1:4]**2,axis=0)/q[0]+np.sum(q[5:8]**2,axis=0))
            if not np.isfinite(internal).all() or np.min(internal) <= 0:
                raise ValueError(f"Invalid restricted internal energy at N={g}, plane {k}")
        if not np.isfinite(maximum) or maximum > 3e-6:
            raise ValueError(f"Face flux is not divergence-free to Float32 roundoff at N={g}")
        summary[g] = dict(max_face_divergence=g*maximum)
        u.flush()
        for field in (bx,by,bz): field.flush()
    (dest/"restriction.json").write_text(json.dumps(summary,indent=2)+"\n")
    return summary


def verify_snapshot(u,faces,snapshot,location):
    bx,by,bz = faces
    centered = 0.5*(bx[:,:,:-1]+bx[:,:,1:]),0.5*(by[:,:-1]+by[:,1:]),0.5*(bz[:-1]+bz[1:])
    if not np.allclose(u,snapshot[:5],atol=2e-7,rtol=2e-7) or any(
            not np.allclose(x,y,atol=2e-7,rtol=2e-7) for x,y in zip(centered,snapshot[5:],strict=True)):
        raise ValueError(f"Checkpoint and snapshot disagree at block {location}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("checkpoint", type=Path)
    p.add_argument("dest", type=Path)
    p.add_argument("n", type=int)
    p.add_argument("block", type=int)
    p.add_argument("ghosts", type=int)
    p.add_argument("grids", type=int, nargs="+")
    p.add_argument("--unforced", action="store_true")
    a = p.parse_args()
    print(json.dumps(restrict_checkpoint(a.checkpoint,a.dest,a.n,a.block,a.ghosts,a.grids,not a.unforced)))
