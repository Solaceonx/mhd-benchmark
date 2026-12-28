"""Factor physical time step against fixed remap interval on viscosity-off KH."""
from pathlib import Path
import sys
import csv
import numpy as np
from stock import prepare,v,inspect

here=Path(__file__).resolve().parent
test='kh_uniform'
n=128
cases=('25-20','25-10','50-20')

def change(s,case):
    assert case in cases
    cfl,stride=case.split('-')
    assert '-fsri 10 ' in s and '-cfl 0.5 ' in s
    return s.replace('-fsri 10 ',f'-fsri {stride} ').replace('-cfl 0.5 ',f'-cfl {int(cfl)/100} ')

def setup(case):
    work=here/case
    prepare(here.parent/'mhd-instability/sherlock_mhdale',work,'control',0)
    p=work/'options.sh'
    p.write_text(change(p.read_text(),case))
    p=work/'mhdale_run.py'
    s=p.read_text()
    assert s.count('courant=0.5')==1 and 'every 10 steps' in s
    cfl,stride=case.split('-')
    p.write_text(s.replace('courant=0.5',f'courant={int(cfl)/100}').replace('every 10 steps',f'every {stride} steps'))

def check(root,case):
    old=root.parent/'mhd-ale-factors/results/control-A3-visc0'/v.folder(test,n)
    data=root/case/'data'
    a,b=[v.load(d/'environment.toml') for d in (old,data)]
    assert a['spec_sha256']==b['spec_sha256'] and a['executable_sha256']==b['executable_sha256']==v.BINARY
    assert b['actual_seed']==42 and b['actual_N']==n and b['launcher']=='srun -n 8'
    run=data/'mhdale_ale_l2_r1'
    opts=change(a['settings']['options'],case)
    assert opts==b['settings']['options'] and ' '+opts+' ' in (run/'command.txt').read_text()
    assert b['settings']['env']=='ABEL_IC=l2 ABEL_VISC=0'
    cfl,stride=case.split('-')
    assert b['settings']['courant']==int(cfl)/100
    log=(run/'mhdale.log').read_text()
    assert f'--cfl {int(cfl)/100}\n' in log and 'viscosity 0, initial state limited L2' in log
    assert (old/run.name/'state_000.bin').read_bytes()==(run/'state_000.bin').read_bytes()
    checks,final=v.inspect(data,test,n)
    m=v.load(run/'run.toml')
    assert len(m['frames'])==31 and all(abs(f['time']-i/10)<1e-10 for i,f in enumerate(m['frames']))
    with (run/'output/magnetic_audit.csv').open() as f:
        phases=[r['phase'] for r in csv.DictReader(f)]
    steps=np.cumsum(np.array(phases)=='accepted_step')
    remaps=steps[np.array(phases)=='post_remap']+1
    assert steps[-1]==m['steps'] and len(remaps)==checks['remaps']
    np.testing.assert_array_equal(remaps,np.arange(1,len(remaps)+1)*int(stride))
    assert 0<=steps[-1]-remaps[-1]<=int(stride)
    thermal=inspect(run)
    with (run/'output/magnetic_audit.csv').open() as f:
        b=np.array([[r['mean_Bx'],r['mean_By'],r['mean_Bz']] for r in csv.DictReader(f)],float)
    flux=np.linalg.norm(b-b[0],axis=1).max()
    target=v.state(root.parent/'mhd-ale-validation/kh_uniform-128.bin',128)
    return dict(case=case,**checks,steps=m['steps'],**v.budget(data,3),**v.errors(final,target),
                valid=bool(not (thermal['first_phase'] or thermal['sampled_bad']) and checks['divB']<1e-8 and flux<1e-10))

if __name__=='__main__':
    action,case=sys.argv[1:]
    if action=='prepare':setup(case)
    else:
        row=check(here,case)
        print(row)
        with (here/'measurements.csv').open('a') as f:
            w=csv.DictWriter(f,fieldnames=list(row))
            if not f.tell():w.writeheader()
            w.writerow(row)
