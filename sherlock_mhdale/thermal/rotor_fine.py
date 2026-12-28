"""Refine the quadratic-energy rotor with positivity-only and type-3 density bounds."""
from pathlib import Path
import csv
import sys
import numpy as np
from thermal_spec import verify_spec

here=Path(__file__).resolve().parent
prior=here.parent/'mhd-ale-rotor-degree'
sys.path.insert(0,str(prior))
from degree import read_audit,v

def check(root,b):
    assert b in (1,3)
    n=256
    data=root/f'b{b}/data'
    control=root.parent/'mhd-ale-validation/results/control'/v.folder('rotor',n)
    previous=root.parent/f'mhd-ale-rotor-bounds/N128/b{b}/data'
    a,c,e=[v.load(x/'environment.toml') for x in (data,control,previous)]
    verify_spec(control,c,data,a,'rotor')
    assert a['executable_sha256']=='43999abb0d84bb134324bafdfe88dd2539e780cd6859563b7d10f0bcd6090e8a'
    assert a['actual_seed']==42 and a['actual_N']==n and a['launcher']=='srun -n 8'
    d=data/'mhdale_ale_l2_r1'
    opts=e['settings']['options']
    assert opts==a['settings']['options'] and ' '+opts+' ' in (d/'command.txt').read_text()
    assert a['settings']['env']=='ABEL_IC=l2' and '-ot 2 ' in opts and f'-bpt {b} ' in opts
    log=(d/'mhdale.log').read_text()
    assert f'--bound-preserving-type {b}\n' in log and '--order-thermo 2\n' in log
    if b==3:
        assert (d/'state_000.bin').read_bytes()==(root/'b1/data'/d.name/'state_000.bin').read_bytes()
    checks,u=v.inspect(data,'rotor',n)
    m=v.load(d/'run.toml')
    assert len(m['frames'])==16 and all(abs(r['time']-.01*i)<1e-10 for i,r in enumerate(m['frames']))
    stats=read_audit(d,0,m)
    with (d/'output/magnetic_audit.csv').open() as f:
        field=np.array([[x[k] for k in ('mean_Bx','mean_By','mean_Bz')] for x in csv.DictReader(f)],float)
    assert np.linalg.norm(field-field[0],axis=1).max()<1e-10
    target=v.state(root.parent/'mhd-ale-validation/rotor-256.bin',n)
    return dict(N=n,bound=b,**checks,**stats,**v.errors(u,target),**v.budget(data,.15),
                passes=bool(not stats['negative_checks'] and checks['divB']<1e-8 and min(checks['rhomin'],checks['pmin'])>0))

if __name__=='__main__':
    row=check(here,int(sys.argv[1]))
    print(row)
    with (here/'bounds.csv').open('a') as f:
        w=csv.DictWriter(f,fieldnames=list(row))
        if not f.tell():w.writeheader()
        w.writerow(row)
