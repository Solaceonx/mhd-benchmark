"""Audit the two timing blocks including positivity on both sides of each remap."""
import csv
import sys
import numpy as np
from ale_validation_progress import kh,v,path,reference,audit_minima
from ale_ot_history import errors

sys.path.insert(0,str(kh.ROOT/'sherlock_mhdale/timing'))
from integrators import settings,options,names

root=kh.RESULTS/'mhd-ale-integrators'


def verify(row):
    test,key,block=row['test'],row['case'],int(row['block'])
    data=root/f'block-{block}'/key/v.folder(test,64)
    d=data/'mhdale_ale_l2_r1'
    prior=path(test,64,'control')
    old,env=[v.load(f/'environment.toml') for f in (prior,data)]
    for field in ('launcher','actual_N','actual_seed','spec_sha256','executable_sha256'):
        assert env[field]==old[field],field
    assert env['executable_sha256']==v.BINARY
    cmd=options(key,old['settings']['options'])
    assert cmd==env['settings']['options'] and ' '+cmd+' ' in (d/'command.txt').read_text()
    rk,cfl,_=settings[key]
    assert names[rk]==env['settings']['integrator'] and env['settings']['courant']==cfl
    assert 'viscosity 1, initial state limited L2' in (d/'mhdale.log').read_text()
    checks,a=v.inspect(data,test,64)
    meta=v.load(d/'run.toml')
    original=prior/d.name
    same=original if key=='baseline' else root/'block-0'/key/v.folder(test,64)/d.name
    for i,(x,y) in enumerate(zip(meta['frames'],v.load(original/'run.toml')['frames'],strict=True)):
        assert abs(x['time']-y['time'])<1e-12
        if i==0 or block or key=='baseline':
            assert (d/x['file']).read_bytes()==((original if not i else same)/y['file']).read_bytes()
    native=audit_minima(d)
    final=errors(a,reference(test,64))
    with (d/'output/magnetic_audit.csv').open() as f:
        field=np.array([[float(r[k]) for k in ('mean_Bx','mean_By','mean_Bz')] for r in csv.DictReader(f)])
    flux=np.linalg.norm(field-field[0],axis=1).max()
    measured=dict(**checks,**v.budget(data,v.TESTS[test]),**final,flux_change=flux,
                  rejections=meta['repeated_steps'],steps=meta['steps'])
    for k,val in measured.items():
        if k in row:np.testing.assert_allclose(val,float(row[k]),rtol=2e-6,atol=1e-12,err_msg=k)
    assert row['repeat_match']!='False'
    clean=(not any(native[f] for f in ('before_bad','after_bad','sampled_bad')) and
           checks['divB']<1e-8 and flux<1e-10 and row['valid']=='True')
    return dict(block=block,test=test,case=key,passes=clean,**measured,
                **{k:native[k] for k in ('first_native','before_e','after_e','before_bad','after_bad')})


def main():
    with (root/'measurements.csv').open() as f:
        rows=[verify(r) for r in csv.DictReader(f)]
    data={(r['block'],r['test'],r['case']):r for r in rows}
    assert len(data)==len(rows)
    for r in rows:
        b=data[r['block'],r['test'],'baseline']
        for k in ('seconds','density_L1','magnetic_L1','velocity_L1','drift_pct'):
            r[k+'_ratio']=abs(r[k]/b[k])
        print(r['block'],r['test'],r['case'],r['passes'],r['before_bad'],r['after_bad'],
              *(round(r[k+'_ratio'],4) for k in ('seconds','density_L1','magnetic_L1','velocity_L1','drift_pct')))
    with (kh.ROOT/'docs/mhdale-integrators.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__=='__main__':main()
