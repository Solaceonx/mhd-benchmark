"""Compare only common completed native frames while KH solves are running."""
import csv
import hashlib
import numpy as np
from ale_kh_viscosity import runs
from ale_sensor_refinement import refine
from ale_kh_growth import modes
from ale_ot_history import errors,kh,v
base=kh.RESULTS/'ale-snapshots'
name='mhdale_ale_l2_r1'

def native(data,n,last,viscosity=1):
    d=data/name
    env=v.load(data/'environment.toml')
    assert env['actual_N']==n and env['actual_seed']==42 and env['launcher']=='srun -n 8'
    assert hashlib.sha256((data/'ic.spec').read_bytes()).hexdigest()==env['spec_sha256']
    assert f'viscosity {viscosity}, initial state limited L2' in (d/'mhdale.log').read_text()
    for i in range(last+1):
        p=d/f'output/abel_frame_{i:03d}'
        meta=dict(r.split() for r in p.with_suffix('.txt').read_text().splitlines())
        assert int(meta['frame'])==i and abs(float(meta['time'])-i/10)<1e-10
        assert int(meta['n'])==n and int(meta['sub'])==8 and int(meta['cells_empty'])==0
        a=np.fromfile(p.with_suffix('.bin'),'<f8').reshape(n,n,9,order='F')
        assert np.isfinite(a).all() and a[...,0].min()>0
        assert (a[...,4]-.5*((a[...,1:4]**2).sum(-1)/a[...,0]+(a[...,5:8]**2).sum(-1))).min()>0
        yield a.astype('<f4').astype(float)

def collect(test,n,last):
    folder=v.folder(test,n)
    arrays={}
    if test=='kh_uniform':
        for mode,label,data in runs(n):
            if mode=='control':
                arrays[label]=[v.state(data/name/f'state_{i:03d}.bin',n) for i in range(last+1)]
        for floor in ('0.1','0'):
            data=base/f'mhd-ale-sensor128/kh_uniform/floor-{floor}'/folder
            if not (data/name/f'output/abel_frame_{last:03d}.bin').exists():continue
            env=v.load(data/'environment.toml')
            prior=v.load(kh.BASE/'environment.toml')
            assert env['executable_sha256']==refine.binary and env['spec_sha256']==prior['spec_sha256']
            assert env['settings']['options']==prior['settings']['options']
            assert [float(s.split()[1]) for s in (data/name/'mhdale.log').read_text().splitlines()
                    if s.startswith('QUADRATIC_FLOOR ')]==[float(floor)]
            arrays['floor-'+floor]=list(native(data,n,last))
            final=kh.RESULTS/data.relative_to(base)
            if (final/name/'run.toml').exists() and v.load(final/name/'run.toml').get('postprocessed'):
                for i,a in enumerate(arrays['floor-'+floor]):
                    np.testing.assert_array_equal(a,v.state(final/name/f'state_{i:03d}.bin',n))
    else:
        for label in ('control','distortion'):
            data=base/'mhd-ale-validation/results'/label/folder
            spec=v.verify(data,label)
            if label=='control':first=spec
            assert spec==first
            arrays[label]=list(native(data,n,last))
    ref=kh.ROOT/f'sweep_results/{test}-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
    meta=v.load(ref/'run.toml')
    assert meta['test']==test and meta['status']=='complete' and meta['N']==4096
    frames=meta['frames'][:last+1]
    assert all(abs(f['time']-i/10)<1e-10 for i,f in enumerate(frames))
    b=[v.state(ref/f['restricted'][str(n)],n) for f in frames]
    for label,a in arrays.items():
        np.testing.assert_array_equal(a[0],next(iter(arrays.values()))[0])
        for i in range(last+1):
            growth=(modes(a[i])[0]/modes(a[0])[0])/(modes(b[i])[0]/modes(b[0])[0])
            yield dict(test=test,N=n,case=label,time=i/10,growth=growth,**errors(a[i],b[i]))

if __name__=='__main__':
    rows=list(collect('kh_uniform',128,16))+list(collect('kh_localized',256,14))
    with (kh.ROOT/'docs/mhdale-kh-partial.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for test,label in sorted(set((r['test'],r['case']) for r in rows)):
        group=[r for r in rows if r['test']==test and r['case']==label]
        print(test,label,group[10]['growth'],*[np.mean([r[k] for r in group[1:]]) for k in ('density_L1','velocity_L1','magnetic_L1')])
