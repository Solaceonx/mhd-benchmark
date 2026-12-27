"""Predict loop translation errors under different degrees and output quadrature."""
import csv
import numpy as np
from ale_loop_degree import translated, continuous, targets, err, root


def sweep(n):
    ct,_=targets(n)
    # A shift by one element in each direction only permutes output cells.
    # The suite outputs exercise five distinct fractional phases at these N.
    assert (n//2)%5!=0 and n%4==0
    t=np.arange(5)/10
    exact=[continuous(n,x) for x in t]
    for p in range(2,11):
        ideal=[translated(n,p,x,0) for x in t]
        for q in (0,8,16,32):
            states=ideal if not q else [translated(n,p,x,q) for x in t]
            error=np.array([err(x,b) for x,b in zip(states,exact)])
            sampling=np.array([err(x,b) for x,b in zip(states,ideal)])
            yield dict(N=n,degree=p,sub=q,initial_CT=err(states[0],ct),
                       initial_analytic=error[0],mean_analytic=error.mean(),
                       worst_analytic=max(error),mean_sampling=sampling.mean(),
                       max_sampling=max(sampling))


if __name__=='__main__':
    rows=[r for n in (64,128) for r in sweep(n)]
    with (root/'docs/mhdale-loop-sampling.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for i in range(0,len(rows),4):
        group=rows[i:i+4]
        print(group[0]['N'],group[0]['degree'],*(round(100*r['mean_analytic'],5) for r in group),
              round(100*group[1]['initial_CT'],5))
