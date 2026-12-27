"""Use the existing factorial driver on a distortion-triggered translating loop."""
from pathlib import Path
import csv
import sys
import numpy as np
import ale_factorial as study
from ale_loop_projection import targets, projected, err
from ale_admissibility import inspect
v=study.v
root=study.ROOT

def case(n,p):
    assert n in (64,128) and p in (2,3,4,6)
    return (study.LOOP,n,'distortion',p,1)

def score(c):
    _,n,mode,p,_=c
    data=study.paths(c)[-1]
    d=data/'mhdale_ale_l2_r1'
    stats=study.evaluate(c)
    check=inspect(d)
    m=v.load(d/'run.toml')
    assert m['timing_valid'] and len(m['frames'])==21
    assert all(abs(f['time']-j/10)<1e-10 for j,f in enumerate(m['frames']))
    assert 'samples per cell 64 to 64' in (d/'mhdale.log').read_text()
    ct,exact=targets(n)
    initial=projected(n,2,p,8)
    fields=[v.state(d/m['frames'][i]['file'],n)[...,5:7] for i in (0,10,20)]
    a,b,z=fields
    np.testing.assert_allclose(stats['magnetic_L1'],err(z,ct),rtol=1e-7,atol=1e-10)
    with (d/'output/magnetic_audit.csv').open() as f:
        mean=np.array([[float(x[k]) for k in ('mean_Bx','mean_By','mean_Bz')] for x in csv.DictReader(f)])
    flux=np.linalg.norm(mean,axis=1).max()
    prediction=err(a,initial)
    assert prediction<1e-6 and flux<1e-10
    if check['first_phase'] or min(stats['rhomin'],stats['pmin'])<=0:stats['status']='nonpositive'
    return dict(N=n,degree=p,cadence=mode,**stats,initial_CT=err(a,ct),
                initial_continuum=err(a,exact),final_continuum=err(z,exact),
                return_one=err(b,a),return_two=err(z,a),prediction=prediction,
                max_flux=flux,transfer_checks=check['remaps'])

if __name__=='__main__':
    test=case(int(sys.argv[2]),int(sys.argv[3]))
    if sys.argv[1]=='prepare': study.prepare(test)
    else:
        row=score(test)
        print(row)
        with (root/f'loop-{test[1]}.csv').open('a') as f:
            writer=csv.DictWriter(f,fieldnames=list(row))
            if not f.tell():writer.writeheader()
            writer.writerow(row)
        if row['status']!='ok':raise ValueError('physical check failed')
