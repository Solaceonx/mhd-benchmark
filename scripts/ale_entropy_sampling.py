"""Compare sampling and exact integrals of the translated initial density polynomial."""
import csv
import numpy as np
from numpy.polynomial.legendre import legvander
from ale_entropy_projection import averages,fit,root

def matrix(n,k,shift,q):
    # A row represents the average in one translated output cell, width one.
    L=np.arange(n)-shift
    weights=np.zeros((n,n))
    if q:
        x=(L[:,None]+(np.arange(q)+.5)/q)%n
        el=(x//k).astype(int)
        B=legvander(2*(x%k)/k-1,k-1)
        np.add.at(weights,(np.arange(n)[:,None,None],el[...,None]*k+np.arange(k)),B/q)
    else:
        left=np.floor(L/k).astype(int)
        for j in (left,left+1):
            lo=np.maximum(L,j*k)
            hi=np.minimum(L+1,(j+1)*k)
            ok=hi>lo
            a,b=(2*(u[ok]-j[ok]*k)/k-1 for u in (lo,hi))
            W=averages(a,b,k)*(hi[ok]-lo[ok])[:,None]
            weights[np.where(ok)[0][:,None],(j[ok,None]*k+np.arange(k))%n]=W
    np.testing.assert_allclose(weights[:,::k].sum(axis=1),1.,atol=1e-13,rtol=0)
    return weights

def calc(n,k):
    _,_,full,limited,_=fit(n,k)
    folder=root/f'newcodes_results/mhd-ale-entropy/N{n}'/('2' if k==2 else '1')
    pos=(np.arange(n)+.5)/n
    for i in range(21):
        t=i/20
        target=1+.2*np.sinc(1/n)**2*np.sin(2*np.pi*(pos[:,None]+pos[None,:]-t))
        W=matrix(n,k,t*n/2,0)
        S=matrix(n,k,t*n/2,8)
        for name,coeff in [('limited',limited),('positive',full)]:
            if name=='positive':
                bound=2*coeff[...,0,0]-abs(coeff).sum(axis=(-2,-1))
                assert bound.min()>0
            c=coeff.transpose(0,2,1,3).reshape(n,n)
            integ=W@c@W.T
            sampled=S@c@S.T
            assert abs(integ.mean()-1)<1e-12
            row=dict(N=n,degree=k,fit=name,time=t,exact_cell_error=abs(integ-target).mean(),
                     sampled_error=abs(sampled-target).mean(),sampling_difference=abs(integ-sampled).mean())
            paths=list(folder.glob(f'data/mhdale_*_r1/state_{i:03d}.bin'))
            if paths and name=='limited':
                u=np.fromfile(paths[0],dtype='<f4').reshape((n,n,9),order='F')[...,0]
                row.update(observed_error=abs(u-target).mean(),observed_vs_sampled=abs(u-sampled).mean())
            yield row
if __name__=='__main__':
    rows=[r for n in (64,128) for k in (2,4) for r in calc(n,k)]
    with (root/'docs/mhdale-entropy-sampling.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for i in range(0,len(rows),42):
        for j in (i,i+1):
            print(rows[j]['N'],rows[j]['degree'],rows[j]['fit'],{k:float(f'{np.mean([r[k] for r in rows[j:j+42:2]]):.4g}') for k in list(rows[j])[4:]})
