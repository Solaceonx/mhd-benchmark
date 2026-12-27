"""Reconstruct the velocity at t=0 on the two-cell Q2 elements, without evolution."""
from pathlib import Path
import csv
import numpy as np
root=Path(__file__).resolve().parents[1]

def nodal(n,mode):
    # Modulo the period there are N/2 distinct element origins in phase.
    line=2*np.arange(n//2)[:,None,None]
    j,i=np.indices((3,3))
    q=(line+i+2*j)%n
    z=np.clip(np.where(q>n/2,q/n-1,q/n)/.2+.5,0,1)
    u=20*z*z*(3-2*z)-10
    if mode!='stock':u[q==n//2]=0
    if mode=='bilinear':
        # Only replace the velocity polynomial near the jump. Leave the
        # periodic return untouched. Adjacent constant edges match exactly.
        linear=np.array([[1.,0.],[.5,.5],[0.,1.]])
        cut=(line[:,0,0]<=n/2)&(line[:,0,0]+6>=n/2)
        u[cut]=linear@u[cut,::2,::2]@linear.T
    return u

def interpolate(n,mode):
    u=nodal(n,mode)
    t=(np.arange(16)+.5)/8-1
    basis=np.stack([t*(t-1)/2,1-t*t,t*(t+1)/2],axis=1)
    cells=(basis@u@basis.T).reshape(-1,2,8,2,8).mean((2,4))
    w=np.array([1.,4.,1.])/6
    return cells,(w@u@w).mean()

def check(n):
    d=root/f'newcodes_results/mhd-results-moretests/toth-mhdale-ale_l2-run-N{n}-s42/data/mhdale_ale_l2_r1'
    a=np.fromfile(d/'state_000.bin','<f4').reshape(n,n,9,order='F').astype(float)
    np.testing.assert_equal(a[...,0],1.)
    measured=(a[...,1]+2*a[...,2])/np.sqrt(5)
    for mode in ['stock','midpoint','bilinear']:
        cells,mom=interpolate(n,mode)
        if mode=='stock':
            x,y=np.indices((n,n))
            expected=cells[(x//2+2*(y//2))%(n//2),y%2,x%2]
            np.testing.assert_allclose(measured,expected,atol=7e-7,rtol=0)
        else:
            assert abs(mom)<1e-13
            if mode=='bilinear':assert abs(cells[n//4-3:n//4+1]).max()<=10+1e-12
        yield dict(N=n,mode=mode,native_mean=mom,sampled_mean=cells.mean(),
                   sampled_min=cells.min(),sampled_max=cells.max(),
                   measured_max_difference=abs(measured-expected).max() if mode=='stock' else '')

if __name__=='__main__':
    rows=[r for n in (32,64,128,256,512) for r in check(n)]
    with (root/'docs/mhdale-toth-initial.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
