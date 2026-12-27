"""Validate entropy fit runs and compare with translation of the initial polynomial."""
import csv
import sys
import numpy as np
from ale_entropy_sampling import matrix,fit,root,legvander
from ale_admissibility import inspect

sys.path.insert(0,str(root/'sherlock_mhdale/fit'))
from verify import check

here=root/'newcodes_results/mhd-ale-fit'


def study(n,case):
    stats=check(here,n,case)
    d=next((here/f'N{n}'/case/'data').glob('mhdale_*_r1'))
    thermal=inspect(d)
    assert not any(thermal[k] for k in ('before_bad','after_bad','sampled_bad'))
    label,k,q=case.split('-')
    k,q=int(k),int(q)
    _,_,full,limited,_=fit(n,k)
    coef=limited if label=='stock' else full
    assert (2*coef[...,0,0]-abs(coef).sum(axis=(-2,-1))).min()>0
    c=coef.transpose(0,2,1,3).reshape(n,n)
    pos=(np.arange(n)+.5)/n
    for i in range(21):
        t=i/20
        target=1+.2*np.sinc(1/n)**2*np.sin(2*np.pi*(pos[:,None]+pos[None,:]-t))
        W=matrix(n,k,t*n/2,0)
        S=matrix(n,k,t*n/2,q)
        integ=W@c@W.T
        sampled=S@c@S.T
        u=np.fromfile(d/f'output/abel_frame_{i:03d}.bin',dtype='<f8').reshape((n,n,9),order='F')
        rho=u[...,0]
        info=dict(line.split() for line in (d/f'output/abel_frame_{i:03d}.txt').read_text().splitlines() if line.strip())
        missing=int(info['samples_missing'])
        if i==0:
            assert int(info['samples_twice'])==0 and int(info['samples_per_cell_min'])>=q*q-1
            bad=np.argwhere(abs(rho-sampled)>1e-10)
            assert len(bad)==missing,(len(bad),missing)
            # Each affected cell lacks one midpoint. Check its implied density
            # against every candidate point of the initial tensor polynomial.
            V=legvander((np.arange(k*q)+.5)*2/(k*q)-1,k-1).reshape(k,q,k)
            for x,y in bad:
                candidates=V[x%k]@coef[x//k,y//k]@V[y%k].T
                lost=q*q*sampled[x,y]-(q*q-1)*rho[x,y]
                assert abs(candidates-lost).min()<1e-9

        yield dict(N=n,case=case,time=t,observed=abs(rho-target).mean(),
                   ideal_translation=abs(integ-target).mean(),ideal_sampled=abs(sampled-target).mean(),
                   actual_vs_sampled=abs(rho-sampled).mean(),sampling_only=abs(sampled-integ).mean(),
                   missing=missing,energy_drift_pct=thermal['energy_drift_pct'],remaps=stats['remaps'])


if __name__=='__main__':
    rows=[]
    with (here/'scores.csv').open() as f:
        scores=list(csv.DictReader(f))
    for r in scores:
        block=list(study(int(r['N']),r['case']))
        rows.extend(block)
        means=[np.mean([x[k] for x in block]) for k in list(block[0])[3:8]]
        np.testing.assert_allclose(means[0],float(r['average']),rtol=1e-9)
        print(r['N'],r['case'],*(f'{z:.4g}' for z in means),r['remaps'],r['seconds'])
    with (root/'docs/mhdale-fit-history.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
