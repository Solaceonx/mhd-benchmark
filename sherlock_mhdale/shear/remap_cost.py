"""KH remap pseudo-CFL at fixed physical CFL and viscosity, with reverse repeats."""
from pathlib import Path
import csv
import json
import re
import sys
import numpy as np
from stock import prepare,v,inspect
here=Path(__file__).resolve().parent
test='kh_uniform'
levels=('0.1','0.2','0.4','0.4','0.2','0.1')

def configure(src,i):
    work=here/str(i)
    prepare(src,work,'control',0)
    if levels[i]!='0.1':
        p=work/'options.sh'
        text=p.read_text()
        assert text.count('-rma 1 ')==1
        p.write_text(text.replace('-rma 1 ',f'-rma 1 -rcfl {levels[i]} '))

def evaluate(i):
    data=here/str(i)/'data'
    prior=here.parent/'mhd-ale-factors/results/control-A3-visc0'/v.folder(test,64)
    env=v.load(data/'environment.toml')
    old=v.load(prior/'environment.toml')
    assert env['spec_sha256']==old['spec_sha256'] and env['executable_sha256']==old['executable_sha256']==v.BINARY
    assert env['launcher']=='srun -n 8' and env['actual_seed']==42 and env['actual_N']==64
    opts=old['settings']['options']
    if levels[i]!='0.1':opts=opts.replace('-rma 1 ',f'-rma 1 -rcfl {levels[i]} ')
    d=data/'mhdale_ale_l2_r1'
    assert env['settings']['env']=='ABEL_IC=l2 ABEL_VISC=0'
    assert opts==env['settings']['options'] and ' '+opts+' ' in (d/'command.txt').read_text()
    log=(d/'mhdale.log').read_text()
    assert 'viscosity 0, initial state limited L2' in log
    assert re.findall(r'--remap-cfl (\S+)',log)==[levels[i]]
    assert re.findall(r'--cfl (\S+)',log)==['0.5']
    checks,a=v.inspect(data,test,64)
    m=v.load(d/'run.toml')
    assert len(m['frames'])==31
    counts=np.array(re.findall(r'Remap: dt = [^,]+, n_steps = (\d+)',log),int).reshape(-1,3)
    assert len(counts)==checks['remaps'] and np.all(counts>0)
    history=[]
    for j,f in enumerate(m['frames']):
        assert abs(f['time']-j/10)<1e-9
        name=f['file']
        raw=(d/name).read_bytes()
        if levels[i]=='0.1' or j==0:assert raw==(prior/d.name/name).read_bytes()
        if i>=3:assert raw==(here/str(5-i)/'data'/d.name/name).read_bytes()
        if j:history.append(v.errors(v.state(d/name,64),v.state(here/f'ref_N128_{j:03d}.bin',128).reshape(64,2,64,2,9).mean(axis=(1,3))))
    thermal=inspect(d)
    with (d/'output/magnetic_audit.csv').open() as f:
        b=np.array([[r['mean_Bx'],r['mean_By'],r['mean_Bz']] for r in csv.DictReader(f)],float)
    flux=np.linalg.norm(b-b[0],axis=1).max()
    result=dict(i=i,pseudo_cfl=levels[i],**checks,steps=m['steps'],substeps=int(counts.sum()),
                **v.budget(data,3),**history[-1],flux_error=flux,
                **{'mean_'+k:float(np.mean([r[k] for r in history])) for k in history[0]})
    assert not (thermal['sampled_bad'] or thermal['first_phase'])
    assert flux<1e-10 and checks['divB']<1e-8
    return result

if __name__=='__main__':
    if sys.argv[1]=='prepare':configure(Path(sys.argv[2]),int(sys.argv[3]))
    else:
        i=int(sys.argv[1])
        r=evaluate(i)
        print(r)
        (here/f'{i}.json').write_text(json.dumps(r,allow_nan=False,indent=2))
