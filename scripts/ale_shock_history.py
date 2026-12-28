"""Compare rotated and aligned shock histories with the exact normal field."""
import csv
import numpy as np
from ale_shock import v,score,times,root,binary
from ale_ot_history import errors
from ale_screen_accuracy import restrict

base=root/'newcodes_results/mhd-ale-shock-projection'


def series(report):
    n,test,key=int(report['N']),report['test'],report['case']
    source=base if n<256 else root/'newcodes_results/mhd-ale-shock-refine'
    folder=source/f'N{n}'
    data=folder/key/v.folder(test,n)
    prior=folder/'stock'/v.folder(test,n)
    env,old=[v.load(d/'environment.toml') for d in (data,prior)]
    assert env['spec_sha256']==old['spec_sha256'] and env['launcher']=='srun -n 8'
    assert env['executable_sha256']==(binary if key=='stock' else (source/'built.sha256').read_text().split()[0])
    options=old['settings']['options']
    if 'adaptive' in key:options=options.replace('-fsr -fsri 10 ','-no-fsr -mr 1.25 ')
    if key=='degree4':options=options.replace('-oa 3 ','-oa 4 ')
    assert env['settings']['options']==options
    assert env['settings']['env']=='ABEL_IC=l2'+(' ABEL_SHOCK_PROJECTION=1' if 'projected' in key else '')
    ref=root/f'sweep_results/{test}-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
    meta=v.load(ref/'run.toml')
    assert meta['status']=='complete' and meta['N']==4096 and meta['seed']==42 and meta['test']==test
    endpoint=v.state(ref/meta['frames'][-1]['restricted'][str(n)],n)
    np.testing.assert_array_equal(endpoint,v.state(source/f'{test}-{n}.bin',n))
    check=score(data,test,n,key,endpoint)
    for k,val in check.items():
        if isinstance(val,(str,bool,np.bool_)):assert str(val)==report[k]
        else:np.testing.assert_allclose(val,float(report[k]),rtol=1e-8,atol=1e-14)
    d=data/'mhdale_ale_l2_r1'
    m=v.load(d/'run.toml')
    stride=2 if n==256 else 1
    assert [i for i,f in enumerate(m['frames']) if 'file' in f]==list(range(0,11,stride))
    with (d/'output/magnetic_audit.csv').open() as f:
        field=np.array([[r[k] for k in ('mean_Bx','mean_By','mean_Bz')] for r in csv.DictReader(f)],float)
    assert np.linalg.norm(field-field[0],axis=1).max()<1e-10
    i,j=np.indices((n,n))
    rotated=test.endswith('rotated')
    planes=(i+j)%n if rotated else i
    def scatter(z):
        means=np.bincount(planes.ravel(),z.ravel())/n
        return np.sqrt(((z-means[planes])**2).mean())
    for idx,(r,b) in enumerate(zip(m['frames'],meta['frames'],strict=True)):
        assert abs(r['time']-b['time'])<1e-10
        if idx%stride:continue
        if key=='control':assert (d/r['file']).read_bytes()==(prior/d.name/r['file']).read_bytes()
        a=v.state(d/r['file'],n)
        k=max(n,128)
        target=restrict(v.state(ref/b['restricted'][str(k)],k),n)
        if idx==10:np.testing.assert_allclose(target,endpoint,rtol=2e-7,atol=2e-7)
        normal=(a[...,5]+a[...,6])/np.sqrt(2) if rotated else a[...,5]
        if idx:
            metrics=errors(a,target)
        else:
            assert not np.any(target[...,1:4])
            metrics=dict(**v.errors(a,target),velocity_L1='')
        yield dict(test=test,N=n,case=key,time=r['time'],passes=check['passes'],**metrics,
                   peak_Bn=abs(normal-.75).max(),mean_Bn=abs(normal-.75).mean(),
                   scatter_Bn=scatter(normal),scatter_rho=scatter(a[...,0]))


if __name__=='__main__':
    with (base/'shock.csv').open() as f:
        reports=list(csv.DictReader(f))
    fine=root/'newcodes_results/mhd-ale-shock-refine/shock.csv'
    if fine.exists():
        with fine.open() as f:reports.extend(csv.DictReader(f))
    rows=[]
    for r in reports:
        history=list(series(r))
        rows.extend(history)
        common=history[1:] if len(history)==6 else history[2::2]
        assert len(common)==5
        print(r['N'],r['test'],r['case'],r['passes'],r['remaps'],
              *(round(np.mean([x[k] for x in common]),7) for k in
                ('density_L1','magnetic_L1','velocity_L1','mean_Bn','scatter_rho')),
              round(history[-1]['peak_Bn'],6),round(float(r['drift_pct']),5))
    with (root/'docs/mhdale-shock-history.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
