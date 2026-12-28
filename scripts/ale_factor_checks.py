"""Verify the 24 factorial cases, including the four reused KH controls."""
import csv
import hashlib
import sys
import math
from pathlib import Path
import numpy as np
from ale_admissibility import inspect
from ale_loop_translation import measure
from ale_kh_sparse import sample, ref, reference, errors, kh
sys.path.insert(0,str(kh.ROOT/'sherlock_mhdale'))
import ale_factorial as fac

def audit(case):
    test,n,mode,degree,visc=case
    label,_,data=fac.paths(case)
    d=data/'mhdale_ale_l2_r1'
    stats=fac.evaluate(case)
    native=inspect(d)
    if native['first_phase'] or native['sampled_bad']:
        stats['status']='nonpositive state'
    if (data/'ic.spec').exists():
        assert hashlib.sha256((data/'ic.spec').read_bytes()).hexdigest()==stats['spec']
    with (d/'output/magnetic_audit.csv').open() as f:
        flux=np.array([[float(r[k]) for k in ('mean_Bx','mean_By','mean_Bz')] for r in csv.DictReader(f)])
    assert np.isfinite(flux).all() and np.linalg.norm(flux-flux[0],axis=1).max()<1e-10
    row=dict(test=test,N=n,mode=mode,degree=degree,viscosity=visc,**stats)
    if test==fac.KH:
        m=fac.v.load(d/'run.toml')
        assert len(m['frames'])==31
        target=reference(ref,'athenak',n)
        series=[]
        for j,i in enumerate(sample):
            frame=m['frames'][i]
            assert abs(frame['time']-i/10)<1e-10
            u=fac.v.state(d/frame['file'],n)
            if j:series.append(errors(u,target[j]))
        for key in series[0]:
            row['mean_'+key]=np.mean([r[key] for r in series])
    else:
        series=list(measure(d,label))
        assert len(series)==21
        row['loop_mean_analytic_L1']=np.mean([r['analytic_L1'] for r in series[1:]])
        row['loop_return_L1']=series[-1]['return_L1']
        assert math.isclose(row['magnetic_L1'],series[-1]['CT_L1'],abs_tol=1e-10)
    return row

def main():
    rows=[audit(case) for case in fac.cases]
    assert len(rows)==24
    with (fac.ROOT/'factorial.csv').open() as f:
        remote=list(csv.DictReader(f))
    for local,saved in zip(rows,remote,strict=True):
        for key in ('test','N','mode','degree','viscosity','spec'):
            assert str(local[key])==saved[key]
        assert local['status']==saved['status']=='ok'
        for key in saved.keys()-{'test','N','mode','degree','viscosity','spec','status','pareto'}:
            assert math.isclose(local[key],float(saved[key]),rel_tol=1e-9,abs_tol=1e-12)
        group=[r for r in rows if (r['test'],r['N'])==(local['test'],local['N'])]
        assert len({r['spec'] for r in group})==1
        keys=['seconds','magnetic_L1']
        if local['test']==fac.KH:keys.append('density_L1')
        local['pareto']=local['status']=='ok' and not any(
            r['status']=='ok' and all(r[k]<=local[k] for k in keys) and any(r[k]<local[k] for k in keys)
            for r in group)
        assert str(local['pareto'])==saved['pareto']
    with (kh.ROOT/'docs/mhdale-factor-checks.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

if __name__=='__main__':main()
