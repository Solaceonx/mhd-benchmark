"""Check states following evolution and remapping separately for a rotor pilot."""
from pathlib import Path
import csv
import sys
import numpy as np
here=Path(__file__).resolve().parent
base=here.parent/'mhd-ale-validation'
sys.path.insert(0,str(base))
import validation as v

def scan(n,label):
    mode={'control':0,'constant':0,'transfer':2,'both':1}[label]
    data=here/f'N{n}'/label/v.folder('rotor',n)
    d=data/'mhdale_ale_l2_r1'
    env=v.load(data/'environment.toml')
    assert env['executable_sha256']==(here/'built.sha256').read_text().split()[0]
    assert env['actual_N']==n and env['actual_seed']==42 and env['launcher']=='srun -n 8'
    assert env['spec_sha256']=={64:'c05ce57cf7e53137c9f08cc450f8bd95536c5c930f195ae3c1bfca3ffe9560f5',
                              128:'c7041d9113f576b585f03978959a4a655b8896e5cadbd8dc7868fa7152abd2f2'}[n]
    prior=here/f'N{n}'/'stock'/v.folder('rotor',n)
    orig=v.load(prior/'environment.toml')
    assert orig['executable_sha256']=='4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c'
    assert env['spec_sha256']==orig['spec_sha256'] and orig['launcher']==env['launcher']
    assert env['settings']['env']==orig['settings']['env']=='ABEL_IC=l2'
    v.inspect(prior,'rotor',n)
    options=orig['settings']['options']
    if label=='constant':options=options.replace('-ot 1 ','-ot 0 ')
    assert env['settings']['options']==options and ' '+options+' ' in (d/'command.txt').read_text()
    checks,a=v.inspect(data,'rotor',n)
    meta=v.load(d/'run.toml')
    ref=prior/d.name
    if label=='control':
        for row in meta['frames']:
            assert (d/row['file']).read_bytes()==(ref/row['file']).read_bytes()
    elif label!='constant':
        assert (d/'state_000.bin').read_bytes()==(ref/'state_000.bin').read_bytes()
    lines=[x.split() for x in (d/'mhdale.log').read_text().splitlines() if x.startswith('THERM ')]
    assert all(int(x[1])==mode and len(x)==11 for x in lines)
    with (d/'output/magnetic_audit.csv').open() as f:audit=list(csv.DictReader(f))
    # A transfer occurs between the step check and the accepted-step audit.
    expected=[('initial',0.)]
    for j,x in enumerate(audit):
        if x['phase']=='accepted_step':
            expected.append(('step',float(x['time'])))
            if audit[j-1]['phase']=='post_remap':expected.append(('remap',float(x['time'])))
    assert [(x[2],float(x[3])) for x in lines]==expected
    assert len(expected)==1+meta['steps']+checks['remaps']
    raw=np.asarray([x[3:] for x in lines],float)
    assert np.isfinite(raw).all()
    first=next((x for x in lines if float(x[5])<=0),None)
    out=dict(N=n,case=label,**checks,**v.errors(a,v.state(base/f'rotor-{n}.bin',n)),**v.budget(data,.15),
             initial_e=raw[0,2],minimum_rho=raw[:,1].min(),minimum_corrected_e=raw[:,3].min(),
             first_bad_time=first[3] if first else '',first_bad_phase=first[2] if first else '',
             thermal_change_abs=np.abs(raw[:,7]).max(),redistributed=raw[:,5].sum())
    for which in ('step','remap'):
        a=raw[[x[2]==which for x in lines]]
        out[which+'_bad_before']=int((a[:,2]<=0).sum())
        out[which+'_bad_after']=int((a[:,3]<=0).sum())
        out[which+'_limited_elements']=int(a[:,4].sum())
    out['passes']=min(out['minimum_rho'],out['minimum_corrected_e'],checks['pmin'],checks['rhomin'])>0 and checks['divB']<1e-8
    return out

if __name__=='__main__':
    result=scan(int(sys.argv[1]),sys.argv[2])
    print(result)
    with (here/'rotor.csv').open('a') as f:
        w=csv.DictWriter(f,fieldnames=list(result))
        if not f.tell():w.writeheader()
        w.writerow(result)
