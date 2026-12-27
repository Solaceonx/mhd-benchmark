"""Reconstruct the initial bilinear pressure and locate later negative samples."""
from pathlib import Path
import csv
import hashlib
from functools import lru_cache
import tomllib
import numpy as np

root=Path(__file__).resolve().parents[1]
@lru_cache(maxsize=1)
def pressure(n,sub):
    # rho=1. The energy fit is the pressure fit divided by gamma-1.
    m=2*sub
    x=(np.arange(n*sub)+.5)/(n*sub)-.5
    samples=np.where(x[:,None]**2+x[None,:]**2<.01,1000.,.1)
    b=samples.reshape(n//2,m,n//2,m).transpose(0,2,1,3)
    x=(np.arange(m)+.5)*2/m-1
    weights=np.linalg.pinv(np.stack((np.ones(m),x),axis=1))
    coef=weights@b@weights.T
    # The four corners contain the extrema of a bilinear function.
    V=np.array([[1.,-1.],[1.,1.]])
    corners=V@coef@V.T
    mean=b.mean(axis=(2,3))
    local=np.pad(samples,sub,mode='wrap')
    stencil=np.lib.stride_tricks.sliding_window_view(local,(m+2*sub,)*2)[::m,::m]
    lo=stencil.min(axis=(-2,-1))
    hi=stencil.max(axis=(-2,-1))
    a=corners.min(axis=(-2,-1))
    z=corners.max(axis=(-2,-1))
    theta=np.ones_like(mean)
    for mask,delta,diff in ((a<lo,mean-lo,mean-a),(z>hi,hi-mean,z-mean)):
        theta=np.minimum(theta,np.divide(delta,diff,out=np.ones_like(mean),where=mask&(diff>0)))
    coef*=np.maximum(0.,theta)[...,None,None]
    coef[...,0,0]=mean
    low=(V@coef@V.T).min()
    assert low>.099999999
    C=np.array([[1.,-.5],[1.,.5]])
    cells=(C@coef@C.T).transpose(0,2,1,3).reshape(n,n)
    np.testing.assert_allclose(cells.mean(),samples.mean(),rtol=1e-13)
    return cells,low

def score(n,b):
    d=root/f'newcodes_results/mhd-results-mhdale-l2full/blast_2d_b{b}-mhdale-ale_l2-run-N{n}-s42/data/mhdale_ale_l2_r1'
    meta=tomllib.loads((d/'run.toml').read_text())
    assert meta['status']=='complete' and meta['sampling_empty_cells_max']==0
    env=tomllib.loads((d.parent/'environment.toml').read_text())
    raw=(d.parent/'ic.spec').read_bytes()
    assert hashlib.sha256(raw).hexdigest()==env['spec_sha256']
    spec=dict(l.split(None,1) for l in raw.decode().splitlines() if l and not l.startswith('#'))
    assert spec['problem']=='blast' and int(spec['n'])==n and float(spec['bx'])==b and spec['sub']=='8'
    assert env['settings']['env']=='ABEL_IC=l2' and '-ok 2 -ot 1 -or 1' in env['settings']['options']
    gamma=meta['gamma']
    initial,low=pressure(n,8)
    with (d/'diagnostics.csv').open() as f:diag=list(csv.DictReader(f))
    assert len(diag)==len(meta['frames'])==11
    for i,(frame,r) in enumerate(zip(meta['frames'],diag)):
        if 'file' not in frame:continue
        p=d/frame['file']
        assert p.exists(),p
        u=np.fromfile(p,'<f4').reshape((n,n,9),order='F').astype(float)
        rho=u[...,0]
        assert np.isfinite(u).all() and rho.min()>0
        P=(gamma-1)*(u[...,4]-.5*((u[...,1:4]**2).sum(axis=2)/rho+(u[...,5:8]**2).sum(axis=2)))
        if not i:
            np.testing.assert_allclose(rho,1,atol=1e-6)
            np.testing.assert_allclose(u[...,5],b/np.sqrt(4*np.pi),rtol=1e-6,atol=1e-10)
            np.testing.assert_allclose(P,initial,rtol=2e-7,atol=5e-5)
        np.testing.assert_allclose(P.min(),float(r['pressure_min']),atol=1e-9)
        # If each value was rounded once to float32, even a full adjacent
        # representable interval bounds the pre-rounding value. Maximize pressure
        # using the largest total energy and density and smallest field magnitudes.
        saved=u.astype('<f4')
        upper=np.nextafter(saved,np.float32(np.inf)).astype(float)
        lower_abs=np.nextafter(abs(saved),np.float32(0)).astype(float)
        P_upper=(gamma-1)*(upper[...,4]-.5*((lower_abs[...,1:4]**2).sum(axis=2)/upper[...,0]
                                          +(lower_abs[...,5:8]**2).sum(axis=2)))
        assert (P_upper>=P).all() and (P<=0).sum()==int(r['nonpositive_pressure_cells'])
        yield dict(N=n,B=b,time=frame['time'],initial_min_bound=low,pmin=P.min(),
                   negative_cells=int((P<0).sum()),negative_fraction=(P<0).mean(),
                   definitely_negative=int((P_upper<0).sum()),max_rounding_allowance=(P_upper-P).max(),
                   deficit_relative_initial_heat=-np.minimum(P,0).mean()/initial.mean())

if __name__=='__main__':
    rows=[r for n in (32,64,128,256,512) for b in (0,50,100) for r in score(n,b)]
    with (root/'docs/mhdale-blast-start.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        if r['time']==.001:print(r['N'],r['B'],r['pmin'],r['negative_cells'],r['deficit_relative_initial_heat'])
