"""Separate magnetic amplitude and spatial agreement in the 128² KH remap screen."""
import csv
import sys
import numpy as np
import kh_remap_compare as kh
sys.path.insert(0,str(kh.ROOT/'sherlock_mhdale'))
import validation as v

def restrict(a,n):
    k=a.shape[0]//n
    return a.reshape(n,k,n,k,9).mean(axis=(1,3))

def transverse(a):
    vy=a[...,2]/a[...,0]
    return float(vy.std())

def characterize(a,b):
    # Remove the uniform background when measuring fluctuation amplitude/phase.
    x=a[...,5:8].copy()
    y=b[...,5:8].copy()
    x-=x.mean(axis=(0,1))
    y-=y.mean(axis=(0,1))
    power=np.sum(x*x)/np.sum(y*y)
    alignment=np.sum(x*y)/np.sqrt(np.sum(x*x)*np.sum(y*y))
    mismatch=2*np.sqrt(power)*(1-alignment)
    amplitude=(np.sqrt(power)-1)**2
    relative=np.sum((x-y)**2)/np.sum(y*y)
    np.testing.assert_allclose(relative,amplitude+mismatch,rtol=1e-11,atol=1e-14)
    return dict(**v.errors(a,b),vy_std=transverse(a),vy_ref_std=transverse(b),vy_ratio=transverse(a)/transverse(b),
                fluctuation_power_ratio=power,alignment=alignment,
                spatial_fraction=mismatch/relative if relative else 0.,
                coarse32_magnetic_L1=v.errors(restrict(a,32),restrict(b,32))['magnetic_L1'])

def main():
    ref=kh.ROOT/'sweep_results/kh_uniform-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
    refs={'AthenaK4096':v.state(ref/'ref_N128_030.bin',128)}
    other=kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
    for source in (ref,other):
        r=v.load(source/'run.toml')
        if r['status']!='complete' or r['N']!=4096 or abs(r['frames'][-1]['time']-3)>1e-9:
            raise ValueError(source)
    refs['RAMSES4096']=v.state(other/'ref_N128_030.bin',128)
    for n in (256,512):
        d=kh.BASE.parents[1]/v.folder('kh_uniform',n)
        _,fine=v.inspect(d,'kh_uniform',n)
        refs[f'ALE_control{n}']=restrict(fine,128)
    rows=[]
    times=[]
    for case in kh.CHANGES:
        data={'control':kh.BASE,'interval20':kh.SCREEN}.get(case,kh.SCREEN/case)
        checks,a=v.inspect(data,'kh_uniform',128)
        m=kh.measure(case,data)
        assert m[30]['remaps']==checks['remaps'] and m[30]['max_mean_field_error']<=1e-10
        meta=v.load(data/'mhdale_ale_l2_r1/run.toml')
        start=v.state(data/'mhdale_ale_l2_r1'/meta['frames'][0]['file'],128)
        start_ref=v.state(ref/'ref_N128_000.bin',128)
        assert abs(transverse(start)/transverse(start_ref)-1)<1e-4
        for i,frame in enumerate(meta['frames'][1:],1):
            if abs(frame['time']-i/10)>1e-9:raise ValueError(frame)
            u=v.state(data/'mhdale_ale_l2_r1'/frame['file'],128)
            b=v.state(ref/f'ref_N128_{i:03d}.bin',128)
            times.append(dict(case=case,time=i/10,**characterize(u,b),
                              jump_pct=m[i]['magnetic_jump_pct'],
                              abs_jump_pct=100*m[i]['absolute_magnetic_jumps']/(m[i]['amplification']*5e-5)))
        for name,b in refs.items():
            row=dict(case=case,reference=name,**characterize(a,b),**checks,**v.budget(data,3))
            rows.append(row)
            print(case,name,' '.join(f"{row[k]:.5g}" for k in ('density_L1','magnetic_L1','fluctuation_power_ratio','alignment','spatial_fraction','coarse32_magnetic_L1','seconds')))
    for name in refs:
        eligible=[]
        for r in rows:
            if r['reference']!=name or r['case']=='control':continue
            if min(r['pmin'],r['rhomin'])<=0 or r['divB']>1e-8:
                raise ValueError(f"failed eligibility check {r['case']}")
            eligible.append(dict(label=r['case'],density_L1=r['density_L1'],magnetic_L1=r['magnetic_L1'],
                                 seconds=r['seconds'],drift=abs(r['drift_pct']),transfer=r['absolute_jump_pct']))
        picks=v.choose(eligible)
        for r in rows:
            if r['reference']!=name:continue
            r['rank_sum']=next((x['rank_sum'] for x in eligible if x['label']==r['case']),None)
            r['selected_order']=picks.index(r['case'])+1 if r['case'] in picks else None
    for name,items in [('accuracy',rows),('history',times)]:
        with (kh.ROOT/f'docs/mhdale-screen-{name}.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(items[0]))
            w.writeheader()
            w.writerows(items)

if __name__=='__main__':main()
