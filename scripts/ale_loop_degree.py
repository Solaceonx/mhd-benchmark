"""Separate the degree of the field representation, output sampling and evolution."""
from functools import lru_cache
import csv
import numpy as np
from numpy.polynomial.legendre import Legendre, legvander
from ale_loop_projection import err, root, potential, targets, projected
from ale_loop_translation import measure, continuous
from ale_validation_progress import kh, v
from ale_admissibility import inspect

test='field_loop_novz'
v.TESTS[test]=2.


@lru_cache(maxsize=8)
def basis(p):
    nodes=np.r_[-1.,Legendre.basis(p).deriv().roots(),1.]
    return nodes,np.linalg.inv(legvander(nodes,p))


def weights(n,p,shift,q):
    # Each row integrates one output cell over at most two source elements.
    # Coordinates below are in cells. Each element spans two cells.
    left=np.arange(n)-shift
    avg,grad=np.zeros((2,n,n//2*(p+1)))
    idx=np.arange(n)
    def place(rows,e,a,g):
        cols=(e[:,None]%(n//2))*(p+1)+np.arange(p+1)
        avg[rows[:,None],cols]+=a@basis(p)[1]
        grad[rows[:,None],cols]+=g@basis(p)[1]
    funcs=[Legendre.basis(i) for i in range(p+1)]
    if q:
        for j in range(q):
            x=left+(j+.5)/q
            e=np.floor(x/2).astype(int)
            z=x-2*e-1
            assert np.all(abs(z)<1-1e-10)
            place(idx,e,legvander(z,p)/q,n*np.array([f.deriv()(z) for f in funcs]).T/q)
    else:
        start=np.floor(left/2).astype(int)
        for e in (start,start+1):
            lo=np.maximum(-1.,left-2*e-1)
            hi=np.minimum(1.,left-2*e)
            keep=hi>lo
            a,b=lo[keep],hi[keep]
            place(idx[keep],e[keep],np.array([f.integ()(b)-f.integ()(a) for f in funcs]).T,
                  n*(legvander(b,p)-legvander(a,p)))
    np.testing.assert_allclose(avg.sum(axis=1),1.,atol=1e-12,rtol=0)
    np.testing.assert_allclose(grad.sum(axis=1),0.,atol=2e-11)
    return avg,grad


def translated(n,p,t,q):
    x=((2*np.arange(n//2)[:,None]+basis(p)[0]+1)/n-.5).ravel()
    field=potential(x[:,None],x[None,:])
    a,b=weights(n,p,2*t*n,q)
    c,d=weights(n,p,t*n,q)
    return np.stack([a@field@d.T,-b@field@c.T],axis=2)


def study(n,location):
    with (location/f'loop-{n}.csv').open() as f:
        cases=list(csv.DictReader(f))
    assert len(cases)==4 and {int(r['degree']) for r in cases}=={2,3,4,6}
    assert len({r['spec'] for r in cases})==1
    for row in cases:
        p=int(row['degree'])
        label=f'distortion-A{p}-visc1'
        data=location/'results'/label/v.folder(test,n)
        d=data/'mhdale_ale_l2_r1'
        meta,env=v.load(d/'run.toml'),v.load(data/'environment.toml')
        assert env['executable_sha256']==v.BINARY and env['launcher']=='srun -n 8'
        assert env['spec_sha256']==row['spec'] and env['actual_N']==n
        opts=env['settings']['options']
        assert f'-oa {p} ' in opts and '-no-fsr -mr 1.25' in opts
        assert ' '+opts+' ' in (d/'command.txt').read_text()
        assert 'viscosity 1, initial state limited L2' in (d/'mhdale.log').read_text()
        assert row['status']=='ok'
        stats,_=v.inspect(data,test,n)
        thermal=inspect(d)
        assert min(stats['pmin'],stats['rhomin'])>0 and not thermal['first_phase']
        assert stats['seconds']==float(row['seconds']) and stats['remaps']==int(row['remaps'])
        with (d/'output/magnetic_audit.csv').open() as f:
            means=np.asarray([[x[k] for k in ('mean_Bx','mean_By','mean_Bz')] for x in csv.DictReader(f)],float)
        assert np.linalg.norm(means,axis=1).max()<1e-10
        for q in (0,8):
            np.testing.assert_allclose(translated(n,p,0.,q),projected(n,2,p,q),atol=1e-14,rtol=0)
        history=list(measure(d,label))
        assert len(history)==21
        for i,(h,f) in enumerate(zip(history,meta['frames'],strict=True)):
            t=i/10
            actual=v.state(d/f['file'],n)[...,5:7]
            target=continuous(n,t)
            integ=translated(n,p,t,0)
            sampled=translated(n,p,t,8)
            if not i:assert err(actual,sampled)<1e-6
            yield dict(degree=p,seconds=stats['seconds'],remaps=stats['remaps'],missing=stats['missing'],
                       **h,integrated=err(integ,target),sampled=err(sampled,target),
                       sampling_only=err(sampled,integ),observed_vs_sampled=err(actual,sampled))


if __name__=='__main__':
    base=kh.RESULTS/'mhd-ale-loop'
    rows=[]
    for n in (64,128):
        if not (base/f'loop-{n}.csv').exists():continue
        runs=list(study(n,base))
        rows.extend(runs)
        for p in (2,3,4,6):
            group=[r for r in runs if r['degree']==p]
            last=group[-1]
            print(n,p,round(last['seconds'],1),last['remaps'],last['missing'],
                  *(round(100*np.mean([x[k] for x in group[1:]]),6) for k in
                    ('analytic_L1','integrated','sampled','sampling_only','observed_vs_sampled')),
                  round(100*last['CT_L1'],6),round(100*last['return_L1'],6))
    if rows:
        with (root/'docs/mhdale-loop-degree.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
