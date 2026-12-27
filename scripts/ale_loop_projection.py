"""Separate the periodic loop target, FE projection and sampled return error."""
import csv
from pathlib import Path
import tomllib
import numpy as np
from numpy.polynomial.legendre import Legendre
root=Path(__file__).resolve().parents[1]

def potential(x,y):
    return .001*np.maximum(.3-np.hypot(x,y),0.)

def targets(n):
    x=np.arange(n+1)/n-.5
    a=potential(x[:,None],x[None,:])
    face=(n*np.diff(a,axis=1)).astype('f4')
    bx=(face[1:]+face[:-1])/2
    ct=np.stack([bx,-bx.T],axis=-1).astype(float)
    # Continuum Bx is the difference of horizontal edge integrals of A_z
    # divided by cell area. Clip integration to the circular support.
    y=np.abs(x)[None,:]
    cap=np.sqrt(np.maximum(.09-y*y,0.))
    s=np.clip(x[:,None],-cap,cap)
    primitive=.3*s-.5*(s*np.hypot(s,y)+y*y*np.arcsinh(s/np.where(y>0,y,1)))
    bx=.001*n*n*np.diff(np.diff(primitive,axis=0),axis=1)
    return ct,np.stack([bx,-bx.T],axis=-1)

def projected(n,k,p,sub):
    # Tensor Gauss-Lobatto nodal interpolant on the undeformed mesh.
    nodes=np.r_[-1.,Legendre.basis(p).deriv().roots(),1.]
    x=(np.arange(n//k)[:,None]+(nodes+1)/2)*k/n-.5
    a=potential(x.ravel()[:,None],x.ravel()[None,:])
    inv=np.linalg.inv(np.polynomial.legendre.legvander(nodes,p))
    if sub:
        q=2*(np.arange(k*sub)+.5)/(k*sub)-1
        def avg(f):return f(q).reshape(k,sub).mean(axis=1)
        def grad(f):return avg(f.deriv())*2*n/k
    else:
        q=np.linspace(-1,1,k+1)
        def avg(f):return np.diff(f.integ()(q))*k/2
        def grad(f):return np.diff(f(q))*n
    def mat(fun):
        return np.stack([fun(Legendre.basis(i)) for i in range(p+1)],axis=1)@inv
    a=a.reshape(n//k,p+1,n//k,p+1)
    bx=np.einsum('ab,ibjd,cd->iajc',mat(avg),a,mat(grad),optimize=True).reshape(n,n)
    return np.stack([bx,-bx.T],axis=-1)

def err(a,b):
    return np.linalg.norm(a-b,axis=-1).sum()/np.linalg.norm(b,axis=-1).sum()

def audit(n):
    ct,exact=targets(n)
    d=next((root/'newcodes_results/mhd-results-mhdale-l2full').glob(f'field_loop_novz-*-N{n}-s42/data/mhdale_ale_l2_r1'))
    m=tomllib.loads((d/'run.toml').read_text())
    assert m['status']=='complete' and m['N']==n and m['sampling_empty_cells_max']==0
    assert '-oa 3 ' in m['settings']['options']
    def field(r):
        b=np.fromfile(d/r['file'],dtype='<f4').reshape(n,n,9,order='F')[...,5:7].astype(float)
        np.testing.assert_allclose(err(b,ct),r['errors']['magnetic_relative_L1'],atol=1e-10,rtol=1e-7)
        return b
    first,last=map(field,(m['frames'][0],m['frames'][-1]))
    assert m['frames'][0]['time']==0 and abs(m['frames'][-1]['time']-2)<1e-10
    for p in range(1,9):
        sampled=projected(n,2,p,8)
        cell=projected(n,2,p,0)
        row=dict(N=n,potential_degree=p,target_gap=err(ct,exact),
                 initial_CT=err(sampled,ct),initial_continuum=err(sampled,exact),
                 integrated_continuum=err(cell,exact),sampling=err(sampled,cell))
        if p==3:
            assert err(sampled,first)<1e-6
            row.update(prediction_error=err(sampled,first),measured_initial_CT=err(first,ct),
                       final_CT=err(last,ct),final_continuum=err(last,exact),return_L1=err(last,first))
        yield row

if __name__=='__main__':
    rows=[r for n in (32,64,128,256,512) for r in audit(n)]
    for r in rows:
        if r['potential_degree']==3 or r['N']==64:print(*(round(v,9) for v in r.values()))
    with (root/'docs/mhdale-loop-projection.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader()
        w.writerows(rows)
