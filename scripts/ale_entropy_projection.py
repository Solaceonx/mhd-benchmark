"""Analyze the cell-average fit on the initial mesh, with no evolution."""
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import legvander,Legendre
import csv
root=Path(__file__).resolve().parents[1]

def averages(lo,hi,k):
    p=[Legendre.basis(i).integ() for i in range(k)]
    return np.stack([(g(hi)-g(lo))/(hi-lo) for g in p],axis=-1)

def fit(n,k):
    # The entropy spec supplies one analytical cell average per cell.
    pos=(np.arange(n)+.5)/n
    exact=1+.2*np.sinc(1/n)**2*np.sin(2*np.pi*(pos[:,None]+pos[None,:]))
    A=averages(np.linspace(-1,1,k+1)[:-1],np.linspace(-1,1,k+1)[1:],k)
    B=np.linalg.inv(A)
    blocks=exact.reshape(n//k,k,n//k,k).transpose(0,2,1,3)
    coeff=B@blocks@B.T
    np.testing.assert_allclose(coeff[...,0,0],blocks.mean(axis=(2,3)),atol=2e-15,rtol=0)
    V=legvander(np.linspace(-1,1,2*k+1),k-1)
    field=V@coeff@V.T
    mean=coeff[...,0,0]
    stencil=np.lib.stride_tricks.sliding_window_view(np.pad(exact,1,mode='wrap'),(k+2,k+2))[::k,::k]
    bounds=lambda a:(a.min(axis=(-2,-1)),a.max(axis=(-2,-1)))
    lo,hi=bounds(stencil)
    m,M=bounds(field)
    assert m.min()>0
    theta=np.minimum(1.,np.minimum((hi-mean)/(M-mean),(mean-lo)/(mean-m)))
    limited=theta[...,None,None]*coeff
    limited[...,0,0]=mean
    return exact,A,coeff,limited,theta

def evaluate(n,k):
    exact,A,coeff,limited,theta=fit(n,k)
    def cells(basis,c):
        return (basis@c@basis.T).transpose(0,2,1,3).reshape(n,n)
    def sample(q):
        return legvander((np.arange(k*q)+.5)*2/(k*q)-1,k-1).reshape(k,q,k).mean(axis=1)
    def norm(a):return np.abs(a).mean()
    est=cells(A,limited)
    np.testing.assert_allclose(cells(A,coeff),exact,atol=3e-15,rtol=0)
    sampled=cells(sample(8),limited)
    out=dict(N=n,degree=k,limited_fraction=(theta<1-1e-10).mean(),limited_exact_L1=norm(est-exact),
             limited_sampled_L1=norm(sampled-exact),sample_error_L1=norm(sampled-est),
             unlimited_sampled_L1=norm(cells(sample(8),coeff)-exact),
             unlimited_sampled32_L1=norm(cells(sample(32),coeff)-exact))
    source=root/f'newcodes_results/mhd-ale-entropy/N{n}'/('2' if k==2 else '1')
    if source.exists():
        path=next(source.glob('data/mhdale_*_r1/state_000.bin'))
        rho=np.fromfile(path,dtype='<f4').reshape((n,n,9),order='F')[...,0]
        out.update(measured_L1=norm(rho-exact),fit_discrepancy=norm(sampled-rho))
    return out

if __name__=='__main__':
    rows=[evaluate(n,k) for n in (64,128,256) for k in (2,4)]
    for r in rows: print(*[f'{f}={v:.5g}' for f,v in r.items()])
    with (root/'docs/mhdale-entropy-projection.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
