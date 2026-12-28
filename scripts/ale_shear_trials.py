"""Use matched post-start times to compare viscosity, transfer and physical-step trials."""
import csv
import sys
import numpy as np
from ale_kh_grid_pressure import v,kh,reference,ref,other,pressure,errors,name
from ale_ot_history import references,frames
from ale_admissibility import inspect
sys.path.insert(0,str(kh.ROOT/'sherlock_mhdale/shear'))
import power
import off_budget
import kh_step

def inputs():
    for test,n in [('kh_uniform',64),('orszag_tang',128),('kh_uniform',128)]:
        data=kh.RESULTS/'mhd-ale-validation/results/control'/v.folder(test,n)
        yield test,n,'stock',data,{}
        if test=='kh_uniform':
            for cadence in ('control','distortion'):
                trial=kh.RESULTS/f'mhd-ale-factors/results/{cadence}-A3-visc0'/v.folder(test,n)
                if (trial/name/'run.toml').exists():yield test,n,'off-'+cadence,trial,{}
        if (test,n)==('kh_uniform',128):
            directory=kh.RESULTS/'mhd-ale-kh-step'
            if (directory/'measurements.csv').exists():
                with (directory/'measurements.csv').open() as f:rows=list(csv.DictReader(f))
                assert tuple(row['case'] for row in rows)==kh_step.cases
                for row in rows:
                    tag=row['case']
                    stats=kh_step.check(directory,tag)
                    for key,value in stats.items():
                        if str(value)!=row[key]:
                            np.testing.assert_allclose(float(value),float(row[key]),rtol=1e-9,atol=1e-12)
                    yield test,n,tag,directory/tag/'data',stats
            continue
        directory=kh.RESULTS/'mhd-ale-sensor-power'
        for p in (1,2,4):
            trial=directory/test/f'power-{p}'
            if trial.with_suffix('.csv').exists():
                yield test,n,f'power-{p}',trial/v.folder(test,n),power.verify(directory,test,p)
        if test=='kh_uniform':
            directory=kh.RESULTS/'mhd-ale-off-budget'
            for label in ('control','distortion'):
                for mode in range(3):
                    trial=directory/label/f'mode-{mode}'
                    if trial.with_suffix('.csv').exists():
                        yield test,n,f'{label}-mode-{mode}',trial/'data',off_budget.check(directory,label,mode)

def study():
    last=None
    for test,n,label,folder,stats in inputs():
        d=folder/name
        m=v.load(d/'run.toml')
        env=v.load(folder/'environment.toml')
        assert env['launcher']=='srun -n 8' and env['actual_N']==n and env['actual_seed']==42
        if not stats:assert env['executable_sha256']==v.BINARY
        assert m['gamma']==5/3
        if last!=(test,n):
            last=(test,n)
            initial=(d/'state_000.bin').read_bytes()
            if test=='kh_uniform':
                targets={code:reference(p,code,n,range(31)) for code,p in [('athenak',ref),('ramses',other)]}
            else:targets={code.lower():frames(p,n) for code,p in references.items()}
            k=n*np.fft.fftfreq(n)
            short=np.hypot(k[:,None],k[None,:])>n/4
        assert initial==(d/'state_000.bin').read_bytes()
        checks,_=v.inspect(folder,test,n)
        thermal=inspect(d)
        with (d/'output/magnetic_audit.csv').open() as f:
            field=np.array([[x[k] for k in ('mean_Bx','mean_By','mean_Bz')] for x in csv.DictReader(f)],float)
        valid=not (thermal['first_phase'] or thermal['sampled_bad']) and checks['divB']<1e-8 and np.linalg.norm(field-field[0],axis=1).max()<1e-10
        assert valid==stats.get('valid',True)
        states=[v.state(d/f['file'],n) for f in m['frames']]
        for code,target in targets.items():
            assert len(states)==len(target)
            history=[]
            for i,(a,b) in enumerate(zip(states[1:],target[1:],strict=True),1):
                assert abs(m['frames'][i]['time']-i*v.TESTS[test]/(len(target)-1))<1e-9
                dp=pressure(a)-pressure(b)
                spec=abs(np.fft.fft2(dp,norm='forward'))**2
                np.testing.assert_allclose(spec.sum(),np.mean(dp**2),rtol=1e-10)
                history.append(dict(**errors(a,b),pressure=spec.sum(),short=spec[short].sum()))
            yield dict(test=test,N=n,case=label,reference=code,valid=valid,steps=m['steps'],**checks,
                       **v.budget(folder,v.TESTS[test]),
                       **{'mean_'+k:np.mean([h[k] for h in history]) for k in ('density_L1','magnetic_L1','velocity_L1')},
                       **{k+'_rms':np.sqrt(np.mean([h[k] for h in history])) for k in ('pressure','short')},
                       final_magnetic_L1=history[-1]['magnetic_L1'])

if __name__=='__main__':
    rows=list(study())
    subset=[r for r in rows if r['test']=='kh_uniform' and r['N']==128]
    if any(r['case'] in kh_step.cases for r in subset):
        assert len(subset)==12 and all(r['valid'] for r in subset)
        with (kh.ROOT/'docs/mhdale-kh-step.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=subset[0],lineterminator='\n')
            w.writeheader()
            w.writerows(subset)
    with (kh.ROOT/'docs/mhdale-shear-trials.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        if r['reference']=='athenak':
            print(r['test'],r['N'],r['case'],r['valid'],*[round(r[k],6) for k in ('mean_magnetic_L1','short_rms','drift_pct')])
