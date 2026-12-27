"""Hold cadence and degrees fixed within each pair. Reuse the stock KH controls."""
from pathlib import Path
import csv
import json
import sys
import numpy as np
from ale_admissibility import inspect
import validation as v
here=Path(__file__).resolve().parent
base=here.parent/'mhd-ale-validation'

def prepare(source,work,mode,visc):
    work.mkdir()
    code=(source/'mhdale_run.py').read_text()
    opts=(source/'options.sh').read_text()
    if mode=='distortion':
        assert opts.count('-fsr -fsri 10 ')==1
        opts=opts.replace('-fsr -fsri 10 ','-no-fsr -mr 1.25 ')
        code=code.replace('every 10 steps','on distortion (ratio 1.25)')
    assert code.count('env="ABEL_IC=l2')==2
    code=code.replace('env="ABEL_IC=l2','env="ABEL_IC=l2 ABEL_VISC='+str(visc))
    if not visc:code=code.replace('viscosity="artificial, on"','viscosity="off"')
    (work/'mhdale_run.py').write_text(code)
    (work/'options.sh').write_text(opts)
    (work/'make_mesh.py').write_bytes((source/'make_mesh.py').read_bytes())

def check(test,mode,visc,reference=None,n=64):
    assert test in ('kh_uniform','kh_boosted','kh_localized') and mode in ('control','distortion')
    high=test=='kh_uniform'
    variant='ale_l2_q4' if high else 'ale_l2'
    name=f'mhdale_{variant}_r1'
    work=here/f'{test}-{mode}-v{visc}'
    data=work/'data'
    d=data/name
    ref=base/'results'/mode/v.folder(test,n)
    if not ref.exists() and (test,mode,n)==('kh_boosted','control',128):
        ref=base.parent/'mhd-results-instability'/v.folder(test,n)
    prior=v.load(ref/'environment.toml')
    env=v.load(data/'environment.toml')
    assert prior['executable_sha256']==env['executable_sha256']==v.BINARY
    assert env['actual_N']==n and env['actual_seed']==42 and env['launcher']=='srun -n 8'
    assert env['spec_sha256']==prior['spec_sha256']
    opts=prior['settings']['options']
    if high:opts=opts.replace('-ok 2 -ot 1 -or 1 -oa 3','-ok 4 -ot 3 -or 3 -oa 5')
    assert opts==env['settings']['options'] and ' '+opts+' ' in (d/'command.txt').read_text()
    assert env['settings']['env']==f'ABEL_IC=l2 ABEL_VISC={visc}'+(' ABEL_ELEM_CELLS=4 ABEL_IC_ORDER=3' if high else '')
    assert f'viscosity {visc}, initial state limited L2' in (d/'mhdale.log').read_text()
    start=here/'kh_uniform-control-v1/data'/name if high else ref/name
    assert (d/'state_000.bin').read_bytes()==(start/'state_000.bin').read_bytes()
    checks,a=v.inspect(data,test,n,name)
    m=v.load(d/'run.toml')
    assert len(m['frames'])==31 and all(abs(r['time']-i/10)<1e-10 for i,r in enumerate(m['frames']))
    b=reference if reference is not None else v.state(base/(f'kh_uniform-{n}.bin' if test=='kh_boosted' else f'{test}-{n}.bin'),n)
    thermal=inspect(d)
    with (d/'output/magnetic_audit.csv').open() as f:
        mean=np.array([[x['mean_Bx'],x['mean_By'],x['mean_Bz']] for x in csv.DictReader(f)],float)
    drift=np.linalg.norm(mean-mean[0],axis=1).max()
    valid=not (thermal['first_phase'] or thermal['sampled_bad']) and checks['divB']<1e-8 and drift<1e-10
    result=dict(test=test,mode=mode,visc=visc,variant=variant,**checks,**v.errors(a,b),
                **v.budget(data,3,name),flux_error=drift,valid=bool(valid))
    if reference is not None:return result
    (work/'result.json').write_text(json.dumps(result,allow_nan=False,indent=2))
    print(result)
    if not valid:raise SystemExit('failed state or flux check')

if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare(Path(sys.argv[2]),Path(sys.argv[3]),sys.argv[4],int(sys.argv[5]))
    else:check(sys.argv[1],sys.argv[2],int(sys.argv[3]),n=int(sys.argv[4]) if len(sys.argv)>4 else 64)
