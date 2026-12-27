"""Separate physical-time increments and same-time transfers in a tapered upper KH strip."""
import csv
import sys
import numpy as np
from ale_validation_progress import kh,v,path,labels
from ale_localized_flux import mean
from ale_admissibility import inspect
sys.path.insert(0,str(kh.ROOT/'sherlock_mhdale/localized'))
from check import read,integrate


def assess(root,n,mode):
    data=root/mode/'data'
    old=path('kh_localized',n,mode)
    env,prior=[v.load(x/'environment.toml') for x in (data,old)]
    assert env['executable_sha256']==(root/'built.sha256').read_text().split()[0]
    for k in ('actual_N','actual_seed','launcher','variant','settings','spec_sha256'):
        assert env[k]==prior[k],k
    d=data/'mhdale_ale_l2_r1'
    checks,_=v.inspect(data,'kh_localized',n)
    assert not inspect(d)['first_phase'] and checks['divB']<1e-8 and min(checks['pmin'],checks['rhomin'])>0
    def audit(folder):
        with (folder/'output/magnetic_audit.csv').open() as f:return list(csv.DictReader(f))
    source,replay=audit(old/d.name),audit(d)
    # The original strip hook skipped accumulation outside the taper support
    # for the auxiliary mean only. Require identical physical histories.
    for r,s in zip(source,replay,strict=True):
        for k in ('phase','time','magnetic_energy','total_energy'):assert r[k]==s[k],k
    field=np.asarray([[r[k] for k in ('mean_Bx','mean_By','mean_Bz')] for r in source],float)
    if n!=64:
        assert source==replay
    np.testing.assert_allclose(field[:,0],mean,atol=1e-10,rtol=0)
    assert np.linalg.norm(field-field[0],axis=1).max()<1e-10
    a,t,post=read(d)
    assert post.sum()==checks['remaps']
    frames=v.load(d/'run.toml')['frames']
    with (root/mode/'strip.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert len(frames)==len(rows)==31
    for i,(frame,r) in enumerate(zip(frames,rows)):
        assert (d/frame['file']).read_bytes()==(old/d.name/frame['file']).read_bytes()
        stop=np.searchsorted(t,i/10+1e-10,side='right')
        assert abs(t[stop-1]-i/10)<1e-10
        values=integrate(a[:stop],t[:stop],post[:stop-1])
        for k,z in values.items():
            np.testing.assert_allclose(z,float(r[k]),rtol=1e-8,atol=1e-15)
        dt=np.diff(t[:stop])
        for key,j,rate in [('flux',1,a[:stop,2]),('energy',3,a[:stop,4:7].sum(axis=1))]:
            delta=np.diff(a[:stop,j])
            remap=post[:stop-1]
            assert np.all(dt[remap]==0)
            np.testing.assert_allclose(delta[~remap].sum(),values[key+'_evolution'],atol=1e-15)
            values[key+'_left_integral']=dt@rate[:-1]
            values[key+'_right_integral']=dt@rate[1:]
            values[key+'_peak_jump']=abs(delta[remap]).max(initial=0.)
        yield dict(N=n,case=mode,**values)


if __name__=='__main__':
    rows=[]
    for n,folder in ((64,'mhd-ale-strip'),(128,'mhd-ale-strip128')):
        root=kh.RESULTS/folder
        for mode in labels:
            if not (root/mode/'strip.csv').exists():continue
            history=list(assess(root,n,mode))
            rows.extend(history)
            last=history[-1]
            for key,scale in [('flux',mean),('energy',last['energy_final'])]:
                print(n,mode,key,*(round(100*last[key+'_'+k]/scale,6) for k in
                    ('change','remap','abs_remap','rate_integral','residual','left_integral','right_integral')))
    if rows:
        with (kh.ROOT/'docs/mhdale-native-strip.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
