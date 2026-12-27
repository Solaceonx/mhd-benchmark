"""Cross the zero-floor shear sensor with remap timing, using matched OT controls."""
import csv
import sys
import json
from pathlib import Path
import numpy as np
import validation as v
from ale_admissibility import inspect

binary='9ca62ba36ed06adf3e8d8a4cf2060d205a8095d2300e9fd29051b4fb481bffe8'
test='orszag_tang'
def check(base,n,label):
    v.HERE=base
    data=base/'results'/label/v.folder(test,n)
    original=base.parent/'mhd-ale-validation/results'/label/v.folder(test,n)
    prior=v.load(original/'environment.toml')
    v.BINARY=binary
    assert v.verify(data,label)==prior['spec_sha256']
    assert prior['executable_sha256']=='1f70f055507b186d5cf0fa9c647e885fc32a6f17bde8c52ca61d140fc3f539c1'
    d=data/'mhdale_ale_l2_r1'
    assert (d/'state_000.bin').read_bytes()==(original/d.name/'state_000.bin').read_bytes()
    log=(d/'mhdale.log').read_text()
    assert 'viscosity 1, initial state limited L2' in log
    assert [float(r.split()[1]) for r in log.splitlines() if r.startswith('QUADRATIC_FLOOR ')]==[0.]
    checks,_=v.inspect(data,test,n)
    native=inspect(d)
    m=v.load(d/'run.toml')
    assert len(m['frames'])==21 and all(abs(r['time']-i/40)<1e-10 for i,r in enumerate(m['frames']))
    with (d/'output/magnetic_audit.csv').open() as f:
        means=np.array([[float(r[k]) for k in ('mean_Bx','mean_By','mean_Bz')] for r in csv.DictReader(f)])
    flux=np.linalg.norm(means-means[0],axis=1).max()
    valid=bool(not native['sampled_bad'] and not native['first_phase'] and checks['divB']<1e-8 and flux<1e-10)
    return dict(N=n,case=label,valid=valid,flux=flux,steps=m['steps'],**checks,**v.budget(data,.5))

if __name__=='__main__':
    here=Path(__file__).resolve().parent
    n,label=int(sys.argv[2]),sys.argv[3]
    if sys.argv[1]=='prepare':
        labels=['control']+json.loads((here/'selection.json').read_text())['picks']
        v.prepare(v.CASES.index((test,n,labels.index(label))))
    else:
        row=check(here,n,label)
        print(row)
        with (here/f'{n}-{label}.csv').open('x') as f:
            w=csv.DictWriter(f,fieldnames=list(row))
            w.writeheader()
            w.writerow(row)
        if not row['valid']:raise SystemExit('failed physical checks')
