"""Fixed KH times for the resolution check using the 256² output cadence."""
import csv
import json
import numpy as np
from ale_kh_peers import kh,v,ref,paths,errors
from ale_admissibility import inspect
from ale_validation_progress import path,score

sample=(0,6,12,18,24,30)
def candidates(n):
    if n<256:
        yield from paths(n)
        return
    for code in ('athenak','athenapp','ramses'):
        for preset in ('matched','best'):
            yield code,preset,kh.ROOT/f'sweep_results/kh_uniform-{code}-{preset}-run-N256-s42/data/{code}_{preset}_r1'
    old=kh.RESULTS/'mhd-results-mhdale-l2full'/v.folder('kh_uniform',256)/'mhdale_ale_l2_r1'
    assert not inspect(old)['first_phase']
    yield 'mhdale','archive-original',old
    control=path('kh_uniform',256,'control')/old.name
    if (control/'run.toml').exists() and v.load(control/'run.toml').get('postprocessed'):
        assert score('kh_uniform',256,'control')['status']=='ok'
        yield 'mhdale','control-original',control
    here=kh.RESULTS/'mhd-ale-kh-fine'
    if (here/'fine.json').is_file():
        row=json.loads((here/'fine.json').read_text())
        assert row['valid']
        d=here/'fixed'/v.folder('kh_uniform',256)/old.name
        env=v.load(d.parent/'environment.toml')
        assert env['spec_sha256']==row['spec'] and env['executable_sha256']==v.BINARY
        assert env['settings']['env']=='ABEL_IC=l2 ABEL_VISC=0'
        assert env['settings']['options']==v.load(old.parent/'environment.toml')['settings']['options']
        assert 'viscosity 0, initial state limited L2' in (d/'mhdale.log').read_text()
        live=kh.RESULTS/'ale-snapshots'/control.relative_to(kh.RESULTS)
        assert v.verify(live.parent,'control')==row['spec']
        frame='output/abel_frame_000.bin'
        assert (d/frame).read_bytes()==(live/frame).read_bytes()
        if (control/'state_000.bin').exists():
            assert (d/'state_000.bin').read_bytes()==(control/'state_000.bin').read_bytes()
        thermal=inspect(d)
        assert not thermal['first_phase'] and not thermal['sampled_bad']
        yield 'mhdale','control-off',d

def reference(d,code,n,indices=sample):
    m=v.load(d/'run.toml')
    assert m['code']==code and m['test']=='kh_uniform' and m['N']==4096 and m['seed']==42
    assert m['status']=='complete' and len(m['frames'])==31
    result=[]
    for i in indices:
        f=m['frames'][i]
        assert abs(f['time']-i/10)<1e-9
        # Use a common 256² intermediate for both codes on all grids.
        a=v.state(d/f['restricted']['256'],256)
        result.append(a.reshape(n,256//n,n,256//n,9).mean(axis=(1,3)))
    return result

def measure():
    other=kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
    for n in (64,128,256):
        refs={name:reference(p,name,n) for name,p in [('athenak',ref),('ramses',other)]}
        for code,preset,d in candidates(n):
            m=v.load(d/'run.toml')
            assert m['code']==code and m['test']=='kh_uniform' and m['N']==n and m['seed']==42
            assert m['status']=='complete' and m['gamma']==5/3 and len(m['frames'])==31
            for j,i in enumerate(sample):
                f=m['frames'][i]
                assert abs(f['time']-i/10)<1e-9
                a=v.state(d/f['file'],n)
                p=(2/3)*(a[...,4]-.5*(np.sum(a[...,1:4]**2,axis=-1)/a[...,0]+np.sum(a[...,5:8]**2,axis=-1)))
                assert a[...,0].min()>0 and p.min()>0
                for name,fields in refs.items():
                    yield dict(N=n,code=code,preset=preset,reference=name,time=i/10,**errors(a,fields[j]))

if __name__=='__main__':
    rows=list(measure())
    with (kh.ROOT/'docs/mhdale-kh-sparse.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for n in (64,128,256):
        subset=[r for r in rows if r['N']==n and r['reference']=='athenak' and r['time']>0]
        for key in sorted({(r['code'],r['preset']) for r in subset}):
            data=[r for r in subset if (r['code'],r['preset'])==key]
            assert len(data)==5
            print(n,*key,*(round(float(np.mean([r[k] for r in data])),6) for k in ('density_L1','velocity_L1','magnetic_L1')))
