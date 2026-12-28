"""Recompute partial validation scores as completed run folders arrive."""
import csv
import json
import sys
import numpy as np
import kh_remap_compare as kh
sys.path.insert(0,str(kh.ROOT/'sherlock_mhdale'))
import validation as v
from ale_admissibility import inspect as audit_minima

v.HERE=kh.RESULTS/'mhd-ale-validation'
labels=['control']+json.loads((v.HERE/'selection.json').read_text())['picks']
def path(test,n,label):
    return v.HERE/'results'/label/v.folder(test,n)

def reference(test,n):
    name='kh_uniform' if test=='kh_boosted' else test
    ref=kh.ROOT/f'sweep_results/{name}-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
    info=v.load(ref/'run.toml')
    last=info['frames'][-1]
    if info['status']!='complete' or abs(last['time']-v.TESTS[test])>1e-9 or info['N']!=4096:
        raise ValueError('incomplete reference')
    return v.state(ref/last['restricted'][str(n)],n)

def score(test,n,label):
    data=path(test,n,label)
    spec=v.verify(data,label)
    if spec!=v.verify(path(test,n,'control'),'control'):raise ValueError('initial specifications differ')
    checks,a=v.inspect(data,test,n)
    d=data/'mhdale_ale_l2_r1'
    with (d/'output/magnetic_audit.csv').open() as f:
        audit=list(csv.DictReader(f))
    if sum(r['phase']=='post_remap' for r in audit)!=checks['remaps']:
        raise ValueError('unexpected remap count')
    mean=np.array([[float(r[k]) for k in ('mean_Bx','mean_By','mean_Bz')] for r in audit])
    mean_err=float(np.linalg.norm(mean-mean[0],axis=1).max())
    initial=v.state(d/'state_000.bin',n)
    control=v.state(path(test,n,'control')/'mhdale_ale_l2_r1/state_000.bin',n)
    if not np.array_equal(initial,control):raise ValueError('sampled initial states differ')
    m=v.budget(data,v.TESTS[test])
    e=v.errors(a,reference(test,n))
    flags=[]
    if min(checks['rhomin'],checks['pmin'])<=0:flags.append('nonpositive')
    if checks['divB']>1e-8:flags.append('divergence')
    if not mean_err<=1e-10:flags.append('mean flux')
    native={}
    if (d/'mhdale.log').is_file():
        minima=audit_minima(d)
        native={'native_'+key:minima[key] for key in ('first_phase','first_native','before_bad',
                'after_bad','new_at_remap','before_e','after_e','first_e_before','first_e_after')}
        if minima['first_phase']:flags.append('nonpositive at transfer')
    else:
        flags.append('native extrema unchecked')
    row=dict(test=test,N=n,case=label,status=','.join(flags) or 'ok',**checks,**m,**e,mean_B_error=mean_err,**native)
    paired=path('kh_uniform',n,label)
    if test=='kh_boosted' and (paired/'mhdale_ale_l2_r1/run.toml').exists() and v.load(paired/'mhdale_ale_l2_r1/run.toml').get('postprocessed'):
        v.verify(paired,label)
        _,b=v.inspect(paired,'kh_uniform',n)
        unboosted=v.state(paired/'mhdale_ale_l2_r1/state_000.bin',n)
        np.testing.assert_allclose(initial[...,0],unboosted[...,0],atol=1e-6)
        np.testing.assert_allclose(initial[...,1]-unboosted[...,1],10*initial[...,0],atol=2e-6)
        np.testing.assert_allclose(initial[...,2:4],unboosted[...,2:4],atol=1e-6)
        np.testing.assert_allclose(initial[...,5:8],unboosted[...,5:8],atol=1e-6)
        np.testing.assert_allclose(initial[...,4]-10*initial[...,1]+50*initial[...,0],
                                   unboosted[...,4],rtol=0,atol=1.6e-5)
        row.update({'boost_'+k:x for k,x in v.errors(a,b).items()})
        # Periodic unit box, t=3, U=10. No spatial adjustment is needed.
        assert v.TESTS[test]*10==30
        va=a[...,1:4]/a[...,:1]-np.array([10.,0.,0.])
        vb=b[...,1:4]/b[...,:1]
        row['boost_velocity_L1']=np.linalg.norm(va-vb,axis=2).sum()/np.linalg.norm(vb,axis=2).sum()
        row['boost_magnetic_energy_ratio']=np.sum(a[...,5:8]**2)/np.sum(b[...,5:8]**2)
        def coarse(u):
            return u.reshape(32,n//32,32,n//32,9).mean(axis=(1,3))
        row['boost_B_L1_N32']=v.errors(coarse(a),coarse(b))['magnetic_L1']
    return row

def compare_report(rows):
    """Check all numerical batch results and account for the legacy control lookup."""
    with (v.HERE/'summary.csv').open() as f:
        remote=list(csv.DictReader(f))
    keyed={(r['test'],int(r['N']),r['label']):r for r in remote}
    assert len(remote)==len(keyed)==len(rows)==54
    missing=[]
    for row in rows:
        key=row['test'],row['N'],row['case']
        saved=keyed.pop(key)
        if saved['status'].startswith('FileNotFoundError'):
            assert key[:2]==('kh_boosted',128) and row['status']=='ok'
            missing.append(key)
            continue
        assert saved['status']==('ok' if min(row['pmin'],row['rhomin'])>0 else 'nonpositive sampled state')
        for k,value in saved.items():
            if k in ('test','N','label','status'):continue
            if k.startswith('boost_') and key[0]!='kh_boosted':
                assert not value
                continue
            np.testing.assert_allclose(row[k],float(value),rtol=1e-9,atol=1e-12,err_msg=str((key,k)))
    assert not keyed and len(missing) in (0,3)
    print('Batch rows matched',len(rows)-len(missing),'locally recovered',missing)

def main():
    rows=[]
    for n in (64,128,256):
        for test in v.TESTS:
            for label in labels:
                meta=path(test,n,label)/'mhdale_ale_l2_r1/run.toml'
                baseline=path(test,n,'control')/'environment.toml'
                if not meta.is_file() or not baseline.exists():continue
                if not v.load(meta).get('postprocessed'):continue
                row=score(test,n,label)
                rows.append(row)
                print(test,n,label,row['status'],*(round(row[k],6) for k in ('seconds','density_L1','magnetic_L1','drift_pct','pmin')))
    if (v.HERE/'summary.csv').exists():compare_report(rows)
    if rows:
        with (kh.ROOT/'docs/mhdale-validation-progress.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
            w.writeheader()
            w.writerows(rows)
if __name__=='__main__':main()
