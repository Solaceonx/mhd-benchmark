"""Hold the distortion trigger and stock viscosity-off option fixed for simple waves."""
from pathlib import Path
import sys
import csv
import shutil
from measure import evaluate,v,binary
import pilot

here=Path(__file__).resolve().parent

def options(test,n,degree,step):
    assert test in ('fast_wave','slow_wave') and n in (64,128)
    assert (degree==2 and step in (20,25,30,35,40)) or (degree==4 and step==25)
    return f'{test}-{n}/p{degree}-{step}',f'adaptive{degree}_off',str(step/100)

def prepare(test,n,degree,step):
    folder,label,cfl=options(test,n,degree,step)
    template=here/'templates'
    if not template.exists():
        template.mkdir()
        pilot.prepare(here.parent/'mhd-moretests/sherlock_mhdale',template)
    work=here/folder
    shutil.copytree(template/label,work)
    for file,key in [('options.sh','-cfl 0.5 '),('mhdale_run.py','courant=0.5')]:
        path=work/file
        text=path.read_text()
        assert text.count(key)==1
        path.write_text(text.replace(key,key.replace('0.5',cfl)))

def check(root,test,n,degree,step):
    folder,label,cfl=options(test,n,degree,step)
    family='mhd-ale-waves' if (test,n)==('slow_wave',128) else 'mhd-ale-wave-retry'
    old=root.parent/family/f'{test}-{n}'/label/'data'
    data=root/folder/'data'
    original,env=[v.load(x/'environment.toml') for x in (old,data)]
    assert env['executable_sha256']==original['executable_sha256']==binary
    assert env['spec_sha256']==original['spec_sha256'] and env['launcher']=='srun -n 8'
    opts=original['settings']['options'].replace('-cfl 0.5 ',f'-cfl {cfl} ')
    expected=dict(original['settings'],options=opts,courant=float(cfl))
    if degree==4:
        # The high-order driver also records the full integrator flags in orders.
        assert expected['orders'].count('-cfl 0.5 ')==1
        expected['orders']=expected['orders'].replace('-cfl 0.5 ',f'-cfl {cfl} ')
    assert env['settings']==expected
    variant='ale_l2_q4' if degree==4 else 'ale_l2'
    d=data/f'mhdale_{variant}_r1'
    assert ' '+opts+' ' in (d/'command.txt').read_text()
    log=(d/'mhdale.log').read_text()
    assert f'--cfl {cfl}\n' in log and 'viscosity 0, initial state limited L2' in log
    stats,_=evaluate(data,test,n,f'p{degree}-{step}',variant)
    assert stats['valid']
    for i in range(11):
        ref=f'ref_{i:03d}.bin'
        state=f'state_{i:03d}.bin'
        assert (d/ref).read_bytes()==(old/d.name/ref).read_bytes()
        if i==0:assert (d/state).read_bytes()==(old/d.name/state).read_bytes()
        if (test,n,degree,step)==('slow_wave',128,2,25):
            prior=root.parent/'mhd-ale-wave-mass/half/data'/d.name
            assert (d/state).read_bytes()==(prior/state).read_bytes()
    return dict(degree=degree,cfl=float(cfl),**stats)

if __name__=='__main__':
    action,test=sys.argv[1:3]
    args=(test,*map(int,sys.argv[3:]))
    if action=='prepare':prepare(*args)
    else:
        row=check(here,*args)
        print(row)
        with (here/'measurements.csv').open('a') as f:
            w=csv.DictWriter(f,fieldnames=list(row))
            if not f.tell():w.writeheader()
            w.writerow(row)
