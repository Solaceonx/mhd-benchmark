"""Follow the seeded streamwise Fourier mode separately from other KH motions."""
import csv
import numpy as np
from ale_screen_accuracy import kh, v, restrict

base=kh.RESULTS
ref=kh.ROOT/'sweep_results/kh_uniform-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'

def modes(u):
    vy=u[...,2]/u[...,0]
    series=np.fft.rfft(vy,axis=0)/vy.shape[0]
    fundamental=np.sqrt(2*np.mean(abs(series[1])**2))
    return fundamental,vy.std()

def measure(label,data,n):
    checks,_=v.inspect(data,'kh_uniform',n)
    if min(checks['pmin'],checks['rhomin'])<=0 or checks['divB']>1e-8:
        raise ValueError(f'failed physical checks in {data}')
    d=data/'mhdale_ale_l2_r1'
    frames=v.load(d/'run.toml')['frames']
    target=v.load(ref/'run.toml')
    assert target['status']=='complete' and target['N']==4096 and len(frames)==len(target['frames'])==31
    for i,(f,r) in enumerate(zip(frames,target['frames'])):
        assert abs(f['time']-i/10)<1e-10 and abs(f['time']-r['time'])<1e-10
        a=v.state(d/f['file'],n)
        b=restrict(v.state(ref/r['restricted']['128'],128),n)
        amp,rms=modes(a)
        truth,total=modes(b)
        if not i:
            assert amp/rms>.99 and truth/total>.99
            initial=amp
            initial_ref=truth
        yield dict(case=label,N=n,time=f['time'],seeded_rms=amp,reference_rms=truth,
                   growth_ratio=(amp/initial)/(truth/initial_ref),vy_ratio=rms/total,
                   seeded_power_fraction=(amp/rms)**2,**v.errors(a,b))

def cases():
    for mode in range(3):
        yield f'prototype-{mode}',base/f'mhd-ale-cons-kh/mode-{mode}',64
    for key in kh.CHANGES:
        d={'control':kh.BASE,'interval20':kh.SCREEN}.get(key,kh.SCREEN/key)
        kh.measure(key,d)
        yield 'screen-'+key,d,128
    for n in (64,128):
        for cadence in ('control','distortion','interval20'):
            yield cadence,base/'mhd-ale-validation/results'/cadence,n
            if cadence!='interval20':
                yield cadence+'-off',base/f'mhd-ale-factors/results/{cadence}-A3-visc0',n
    for floor in ('1','0.1','0'):
        yield f'floor-{floor}',base/f'mhd-ale-sensor/floor-{floor}',64

if __name__=='__main__':
    rows=[]
    for label,root,n in cases():
        data=root if label.startswith('screen-') else root/v.folder('kh_uniform',n)
        meta=data/'mhdale_ale_l2_r1/run.toml'
        if not meta.exists() or not v.load(meta).get('postprocessed'):continue
        run=list(measure(label,data,n))
        rows.extend(run)
        print(label,n,[(x['time'],round(float(x['growth_ratio']),4),round(float(x['seeded_power_fraction']),4)) for x in run[5:16:5]])
    if rows:
        with (kh.ROOT/'docs/mhdale-kh-growth.csv').open('w') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
