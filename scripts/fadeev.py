"""Read native suite snapshots of the periodic island test. Usage: python scripts/fadeev.py RUN_R1"""
from pathlib import Path
import sys
import tomllib

import numpy as np


def snapshot(path, n):
    u = np.fromfile(path, "<f4").reshape((n,n,9), order="F")
    if not np.all(np.isfinite(u)) or np.min(u[...,0]) <= 0:
        raise ValueError(f"invalid state in {path}")
    return u.astype(float)


def potential(u):
    """Periodic A_z of the solenoidal field, with the mean field removed."""
    n = len(u)
    k = 2*np.pi*np.fft.fftfreq(n,1/n)
    k2 = k[:,None]**2+k[None,:]**2
    k2[0,0] = 1
    a = 1j*(k[:,None]*np.fft.fft2(u[...,6])-k[None,:]*np.fft.fft2(u[...,5]))/k2
    return np.fft.ifft2(a).real


def chains(u):
    """Midline flux profiles from By = -dAz/dx. Flip the upper chain so both O-points are maxima."""
    n = len(u)
    for sign, j in ((1, n//4), (-1, 3*n//4)):
        by = u[:,j-1:j+1,6].mean(axis=1)
        a = -sign*np.r_[0.,np.cumsum(by-by.mean())]/n
        yield a


def peak_positions(a):
    """Unfolded positions of local midline maxima, counted once across the periodic seam.

    This counts resolved extrema, including small ripples. It cannot alone
    determine magnetic topology. Represent an exactly flat peak by its midpoint.
    """
    q = a[:-1]
    n = len(q)
    rising = np.flatnonzero(q > np.roll(q, 1))
    peaks = []
    for i in rising:
        j = i
        while q[(j+1)%n] == q[i]:
            j += 1
        if q[(j+1)%n] < q[i]:
            peaks.append(((i+j)/2 % n)/n)
    return sorted(peaks)


def local_relief(a):
    """Height above the higher of the two adjacent minima, including across the seam."""
    q = a[:-1]
    troughs = np.array(peak_positions(-a))
    if not len(troughs):
        return []
    values = q[np.rint(troughs*len(q)).astype(int) % len(q)]
    heights = []
    for x in peak_positions(a):
        right = np.searchsorted(troughs,x)
        heights.append(q[round(x*len(q)) % len(q)]-max(values[right-1],values[right%len(values)]))
    return heights


def audit(d):
    d = Path(d)
    meta = tomllib.loads((d/"run.toml").read_text())
    if meta["test"] != "fadeev" or meta["status"] != "complete":
        raise ValueError("expected a completed Fadeev run")
    n = meta["N"]
    print("time energy_drift min_pressure lower_peak_x lower_central_deficit upper_peak_x upper_central_deficit lower_maxima upper_maxima")
    frames = [f for f in meta["frames"] if f.get("file") and (d/f["file"]).is_file()]
    if not frames or frames[0]["time"] != 0 or abs(frames[-1]["time"]-meta["t_end_requested"]) > 1e-6:
        raise ValueError("incomplete snapshot coverage")
    for f in frames:
        u = snapshot(d/f["file"], n)
        p = (meta["gamma"]-1)*(u[...,4]-.5*((u[...,1:4]**2).sum(-1)/u[...,0]+(u[...,5:8]**2).sum(-1)))
        if f["time"] == 0:initial = u[...,4].mean()
        vals = [f["time"], u[...,4].mean()/initial-1, p.min()]
        maxima = []
        for a in chains(u):
            vals.extend([np.argmax(a[:-1])/n, a.max()-a[n//2]])
            maxima.append(','.join(f'{x:.7g}' for x in peak_positions(a)) or '-')
        print(" ".join(f"{v:.7g}" for v in vals), *maxima)


if __name__ == "__main__":
    audit(sys.argv[1])
