"""Test whether the late KH ordering depends on the spatial averaging scale and origin."""
import csv
import numpy as np
from ale_kh_viscosity import runs,kh,v,ref,restrict,reference

def sums(u,k):
    # Every circular k-by-k cell sum, accumulated along both axes.
    b=u[...,5:8]
    for axis in (0,1):
        b=sum(np.roll(b,-j,axis=axis) for j in range(k))
    return b

def offsets(a,b,k):
    n=len(a)
    def norms(u):
        return np.linalg.norm(u,axis=2).reshape(n//k,k,n//k,k).sum(axis=(0,2))
    x,y=sums(a,k),sums(b,k)
    errors=norms(x-y)/norms(y)
    np.testing.assert_allclose(errors[0,0],v.errors(restrict(a,n//k),restrict(b,n//k))['magnetic_L1'])
    return errors

def study():
    other=kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
    refs={code:reference(folder,code)[-1] for code,folder in [('athenak',ref),('ramses',other)]}
    for n in (64,128):
        states={(mode,label):v.state(data/'mhdale_ale_l2_r1/state_030.bin',n) for mode,label,data in runs(n)}
        for code,target in refs.items():
            b=restrict(target,n)
            for scale in (n,n//2,n//4,n//8):
                values={key:offsets(a,b,n//scale) for key,a in states.items()}
                for (mode,label),e in values.items():
                    if (mode,'original') not in values:continue
                    control=values[mode,'original']
                    yield dict(N=n,grid=scale,reference=code,mode=mode,viscosity=label,
                               origins=e.size,aligned=e[0,0],mean=e.mean(),low=e.min(),high=e.max(),
                               better=int((e<control).sum()),min_delta=(e-control).min(),max_delta=(e-control).max())
if __name__=='__main__':
    rows=list(study())
    with (kh.ROOT/'docs/mhdale-kh-filter.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        if r['reference']=='athenak' and r['viscosity']=='off':print(r)
