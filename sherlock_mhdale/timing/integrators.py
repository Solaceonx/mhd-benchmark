"""Stock time stepping and mass solve experiment on matched rotor and Orszag–Tang."""
from pathlib import Path
import csv
import json
import os
import sys
import numpy as np

here=Path(__file__).resolve().parent
base=Path(os.environ.get('ALE_VALIDATION',here.parent/'mhd-ale-validation'))
sys.path.insert(0,str(base))
import validation as v

settings={'baseline':(3,.5,'1e-12'),'rk2':(2,.5,'1e-12'),'rk4':(4,.5,'1e-12'),
          'cg8':(3,.5,'1e-8'),'cfl7':(3,.7,'1e-12'),'rk2cg8':(2,.5,'1e-8')}
names={2:'RK2',3:'SSP RK3',4:'RK4'}
def options(key,s):
    rk,cfl,tol=settings[key]
    old='-s 3 -cfl 0.5 -g1 0.85 -g2 1.02 -cgt 1e-12'
    assert s.count(old)==1
    return s.replace(old,f'-s {rk} -cfl {cfl} -g1 0.85 -g2 1.02 -cgt {tol}')

def prepare(src):
    for key,(rk,cfl,_) in settings.items():
        d=here/'drivers'/key
        d.mkdir(parents=True)
        (d/'options.sh').write_text(options(key,(src/'options.sh').read_text()))
        old='integrator="SSP RK3", courant=0.5'
        driver=(src/'mhdale_run.py').read_text()
        assert driver.count(old)==1
        (d/'mhdale_run.py').write_text(driver.replace(old,f'integrator="{names[rk]}", courant={cfl}'))
        (d/'make_mesh.py').write_bytes((src/'make_mesh.py').read_bytes())

def score(block,key,test):
    data=here/f'block-{block}'/key/v.folder(test,64)
    d=data/'mhdale_ale_l2_r1'
    prior=base/'results/control'/v.folder(test,64)
    prior_d=prior/'mhdale_ale_l2_r1'
    prior_env=v.load(prior/'environment.toml')
    env=v.load(data/'environment.toml')
    expected=options(key,json.loads((base/'selection.json').read_text())['options'])
    rk,cfl,_=settings[key]
    assert env['executable_sha256']==prior_env['executable_sha256']==v.BINARY
    assert env['launcher']=='srun -n 8' and env['actual_seed']==42 and env['actual_N']==64
    assert env['spec_sha256']==prior_env['spec_sha256']
    assert env['settings']['options']==expected and env['settings']['integrator']==names[rk]
    assert env['settings']['courant']==cfl and env['settings']['env']=='ABEL_IC=l2'
    assert ' '+expected+' ' in (d/'command.txt').read_text()
    log=(d/'mhdale.log').read_text(errors='replace')
    assert 'viscosity 1, initial state limited L2' in log
    checks,a=v.inspect(data,test,64)
    meta=v.load(d/'run.toml')
    ref_meta=v.load(prior_d/'run.toml')
    times=[r['time'] for r in meta['frames']]
    np.testing.assert_allclose(times,[r['time'] for r in ref_meta['frames']],rtol=0,atol=1e-12)
    np.testing.assert_array_equal(v.state(d/'state_000.bin',64),v.state(prior_d/'state_000.bin',64))
    match=True
    for r in meta['frames']:
        if key!='baseline' and block==0:break
        ref=prior_d if key=='baseline' else here/'block-0'/key/v.folder(test,64)/'mhdale_ale_l2_r1'
        match &= (ref/r['file']).read_bytes()==(d/r['file']).read_bytes()
    with (d/'output/magnetic_audit.csv').open() as f:
        flux=np.array([[float(x[k]) for k in ('mean_Bx','mean_By','mean_Bz')] for x in csv.DictReader(f)])
    drift=np.linalg.norm(flux-flux[0],axis=1).max()
    errors=v.errors(a,v.state(base/f'{test}-64.bin',64))
    ok=min(checks['pmin'],checks['rhomin'])>0 and checks['divB']<1e-8 and drift<1e-10
    return dict(block=block,test=test,case=key,valid=ok,repeat_match=match if block or key=='baseline' else '',
                steps=meta['steps'],rejections=meta['repeated_steps'],flux_change=drift,**checks,**errors,**v.budget(data,v.TESTS[test]))

if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare(Path(sys.argv[2]))
    else:
        result=score(int(sys.argv[1]),*sys.argv[2:])
        print(result)
        path=here/'measurements.csv'
        with path.open('a') as f:
            w=csv.DictWriter(f,fieldnames=list(result))
            if not f.tell():w.writeheader()
            w.writerow(result)
        if not result['valid'] or result['repeat_match']==False:raise SystemExit(2)
