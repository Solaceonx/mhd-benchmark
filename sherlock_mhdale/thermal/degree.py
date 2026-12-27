"""Compare rotor degree choices with per-step thermal and element edge diagnostics."""
from pathlib import Path
import csv
import sys
import numpy as np
import validation as v
here=Path(__file__).resolve().parent
stock='4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c'
spec={64:'c05ce57cf7e53137c9f08cc450f8bd95536c5c930f195ae3c1bfca3ffe9560f5',
      128:'c7041d9113f576b585f03978959a4a655b8896e5cadbd8dc7868fa7152abd2f2'}

def read_audit(d,mode,m):
    log=(d/'mhdale.log').read_text().splitlines()
    assert any('viscosity 1, initial state limited L2' in line for line in log)
    heat=[line.split() for line in log if line.startswith('THERM ')]
    edges=[line.split() for line in log if line.startswith('CLOSED ')]
    assert all(len(x)==11 and int(x[1])==mode for x in heat)
    assert all(len(x)==7 for x in edges)
    with (d/'output/magnetic_audit.csv').open() as f:rows=list(csv.DictReader(f))
    expected=[('initial',0.)]
    for i,row in enumerate(rows):
        if row['phase']=='accepted_step':
            expected.append(('step',float(row['time'])))
            if rows[i-1]['phase']=='post_remap':
                expected.append(('remap',float(row['time'])))
    assert len(expected)==1+m['steps']+m['remaps']
    assert expected==[(x[2],float(x[3])) for x in heat]==[(x[1],float(x[2])) for x in edges]
    h=np.asarray([x[4:] for x in heat],float)
    e=np.asarray([x[3:] for x in edges],float)
    assert np.isfinite(h).all() and np.isfinite(e).all()
    if mode==0:np.testing.assert_array_equal(h[:,1],h[:,2])
    bad=(np.minimum(h[:,0],h[:,2])<=0)|(e[:,:2].min(axis=1)<=0)
    first=next((event for event,flag in zip(expected,bad) if flag),('',''))
    return dict(steps=m['steps'],minimum_e=h[:,2].min(),minimum_rho=h[:,0].min(),
                closed_e=e[:,0].min(),closed_rho=e[:,1].min(),
                coefficient_e=e[:,2].min(),coefficient_rho=e[:,3].min(),
                first_bad_phase=first[0],first_bad_time=first[1],
                negative_checks=int(bad.sum()),limited_elements=int(h[:,3].sum()),
                redistributed=h[:,4].sum(),limiter_energy_change=np.abs(h[:,6]).max())

def check(n,label):
    variant='ale_l2' if label=='energy2' else 'ale_l2_q4'
    name=f'mhdale_{variant}_r1'
    data=here/f'N{n}'/label/'data'
    d=data/name
    prior=here/f'N{n}/stock/data'
    env=v.load(data/'environment.toml')
    orig=v.load(prior/'environment.toml')
    assert env['actual_N']==n and env['actual_seed']==42 and env['launcher']=='srun -n 8'
    assert env['spec_sha256']==orig['spec_sha256']==spec[n]
    assert orig['executable_sha256']==stock
    assert env['executable_sha256']==(stock if label=='stock' else (here/'built.sha256').read_text().split()[0])
    options=orig['settings']['options']
    assert '-ok 4 -ot 3 -or 3 -oa 5 ' in options and '-fsr -fsri 10 ' in options
    if label=='adaptive':options=options.replace('-fsr -fsri 10 ','-no-fsr -mr 1.25 ')
    if label=='energy2':options=options.replace('-ok 4 -ot 3 -or 3 -oa 5 ','-ok 2 -ot 2 -or 1 -oa 3 ')
    assert env['settings']['options']==options and ' '+options+' ' in (d/'command.txt').read_text()
    assert env['settings']['env']==('ABEL_IC=l2' if label=='energy2' else 'ABEL_IC=l2 ABEL_ELEM_CELLS=4 ABEL_IC_ORDER=3')
    checks,a=v.inspect(data,'rotor',n,name)
    m=v.load(d/'run.toml')
    assert len(m['frames'])==16 and all(abs(r['time']-i*.01)<1e-10 for i,r in enumerate(m['frames']))
    if label=='stock':return
    if label=='control':
        for f in m['frames']:
            assert (prior/name/f['file']).read_bytes()==(d/f['file']).read_bytes()
    elif label!='energy2':
        assert (prior/name/'state_000.bin').read_bytes()==(d/'state_000.bin').read_bytes()
    result=read_audit(d,int(label=='limited'),m)
    row=dict(N=n,case=label,**checks,**result,**v.budget(data,.15,name),
             **v.errors(a,v.state(here.parent/f'mhd-ale-validation/rotor-{n}.bin',n)))
    row['passes']=bool(min(checks['rhomin'],checks['pmin'])>0 and checks['divB']<1e-8 and not result['negative_checks'])
    print(row)
    with (here/'degree.csv').open('a') as f:
        w=csv.DictWriter(f,fieldnames=list(row))
        if not f.tell():w.writeheader()
        w.writerow(row)
    if label=='control' and result['negative_checks']:(here/f'N{n}/need_limiter').touch()

if __name__=='__main__':check(int(sys.argv[1]),sys.argv[2])
