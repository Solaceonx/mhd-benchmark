"""Audit both Brio-Wu orientations against AthenaK and the constant normal field."""
import csv
import json
import sys
from pathlib import Path
import numpy as np
import validation as v
from ale_admissibility import inspect
from projection import normal_error
here=Path(__file__).resolve().parent
times={'brio_wu':.05,'brio_wu_rotated':.05/np.sqrt(2)}
v.TESTS.update(times)
binary='4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c'

def score(data,test,n,label,ref):
    checks,a=v.inspect(data,test,n)
    d=data/'mhdale_ale_l2_r1'
    env=v.load(data/'environment.toml')
    meta=v.load(d/'run.toml')
    assert len(meta['frames'])==11 and all(abs(f['time']-i*times[test]/10)<1e-10 for i,f in enumerate(meta['frames']))
    assert env['actual_N']==n and env['actual_seed']==42
    assert ' '+env['settings']['options']+' ' in (d/'command.txt').read_text()
    native=inspect(d)
    rotated=test.endswith('rotated')
    def normal(u):return (u[...,5]+u[...,6])/np.sqrt(2) if rotated else u[...,5]
    def delta(u):return abs(normal(u)-.75)
    bad=native['first_phase'] or min(checks['rhomin'],checks['pmin'])<=0 or checks['divB']>=1e-8
    i,j=np.indices((n,n))
    plane=(i+j)%n if rotated else i
    def scatter(field):
        avg=np.bincount(plane.ravel(),field.ravel())/n
        return np.sqrt(np.mean((field-avg[plane])**2))
    out=dict(test=test,N=n,case=label,passes=not bad,**checks,**v.errors(a,ref),
             **v.budget(data,times[test]),peak_Bn=delta(a).max(),mean_Bn=delta(a).mean(),
             reference_peak_Bn=delta(ref).max(),scatter_Bn=scatter(normal(a)),scatter_rho=scatter(a[...,0]))
    path=d/meta['frames'][0]['file']
    if path.is_file():
        u=v.state(path,n)
        out.update(initial_peak_Bn=delta(u).max(),initial_mean_Bn=delta(u).mean())
        if rotated and label!='degree4':
            target=normal_error('projected' if 'projected' in label else 'stock')
            assert abs(out['initial_peak_Bn']-target)<1e-6
    return out

def verify(test,n,label):
    data=here/f'N{n}'/label/v.folder(test,n)
    d=data/'mhdale_ale_l2_r1'
    prior=here/f'N{n}'/'stock'/v.folder(test,n)
    env=v.load(data/'environment.toml')
    orig=v.load(prior/'environment.toml')
    assert orig['executable_sha256']==binary and env['launcher']=='srun -n 8'
    assert env['executable_sha256']==(binary if label=='stock' else (here/'built.sha256').read_text().split()[0])
    assert env['spec_sha256']==orig['spec_sha256']==json.loads((here/'spec.json').read_text())[f'{test}-{n}']
    expect=orig['settings']['options']
    if 'adaptive' in label:expect=expect.replace('-fsr -fsri 10 ','-no-fsr -mr 1.25 ')
    if label=='degree4':expect=expect.replace('-oa 3 ','-oa 4 ')
    assert '-oa 3 ' in orig['settings']['options'] and env['settings']['options']==expect
    assert env['settings']['env']=='ABEL_IC=l2'+(' ABEL_SHOCK_PROJECTION=1' if 'projected' in label else '')
    assert 'viscosity 1, initial state limited L2' in (d/'mhdale.log').read_text()
    old=prior/d.name
    if label=='control':
        for f in v.load(d/'run.toml')['frames']:
            assert (d/f['file']).read_bytes()==(old/f['file']).read_bytes()
    initial=v.state(d/'state_000.bin',n)
    stock=v.state(old/'state_000.bin',n)
    np.testing.assert_array_equal(initial[...,:4],stock[...,:4])
    if label=='adaptive':np.testing.assert_array_equal(initial,stock)
    ref=v.state(here/f'{test}-{n}.bin',n)
    row=score(data,test,n,label,ref)
    assert 'initial_peak_Bn' in row
    print(row)
    with (here/'shock.csv').open('a') as f:
        w=csv.DictWriter(f,fieldnames=list(row))
        if not f.tell():w.writeheader()
        w.writerow(row)
    if not row['passes']:raise ValueError('physical checks failed')

if __name__=='__main__':verify(sys.argv[1],int(sys.argv[2]),sys.argv[3])
