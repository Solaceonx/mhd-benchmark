"""Wave errors relative to each analytic fluctuation, retaining any mean bias."""
import csv
import numpy as np
from ale_waves import root,write,v,block,pilot,period
from ale_wave_modes import fractions

def fields(u,gamma):
    rho=u[...,0:1]
    vel=u[...,1:4]/rho
    mag=u[...,5:8]
    p=(gamma-1)*(u[...,4:5]-.5*(rho*np.sum(vel**2,axis=2,keepdims=True)+np.sum(mag**2,axis=2,keepdims=True)))
    assert np.isfinite(u).all() and min(rho.min(),p.min())>0
    return dict(density=rho,velocity=vel,magnetic=mag,pressure=p)

def measure(d,n,test,label):
    m=v.load(d/'run.toml')
    assert m['test']==test and m['N']==n and m['postprocessed'] and len(m['frames'])==11
    for i,r in enumerate(m['frames']):
        assert abs(r['time']/period[test]-i/10)<1e-9
        if n==256 and i%2:continue
        u,b=[fields(v.state(d/r[k],n),m['gamma']) for k in ('file','reference_file')]
        for field,y in b.items():
            sig=y-y.mean((0,1))
            residual=u[field]-y
            norm=np.linalg.norm(sig,axis=2).sum()
            assert norm/n**2>1e-6
            fund,off,dc=fractions(residual)
            yield dict(test=test,N=n,case=label,frame=i,field=field,
                       relative_L1=np.linalg.norm(residual,axis=2).sum()/norm,
                       relative_RMS=np.linalg.norm(residual)/np.linalg.norm(sig),
                       fundamental=fund,off_axis=off,mean=dc)

def compare():
    for test in period:
        for n in (64,128,256):
            base=block(test,n)
            if not (base/'wave.csv').exists():continue
            prior=root/'newcodes_results/mhd-results-moretests'/v.folder(test,n)
            with (base/'wave.csv').open() as f:cases=[r['case'] for r in csv.DictReader(f)]
            assert cases==(pilot.cases[2:] if n==256 else pilot.cases)
            for label in cases:
                stats,_=pilot.verify(base,test,n,label,prior)
                d=base/label/'data'/('mhdale_ale_l2_q4_r1' if '4_' in label else 'mhdale_ale_l2_r1')
                rows=list(measure(d,n,test,label))
                avg={}
                for k in ('density','velocity','magnetic','pressure'):
                    subset=[x for x in rows if x['field']==k and x['frame']]
                    assert len(subset)==(5 if n==256 else 10)
                    avg[k]=np.mean([x['relative_L1'] for x in subset])
                    if k=='density':
                        np.testing.assert_allclose(subset[-1]['relative_L1'],stats['fluctuation_L1'],rtol=5e-5)
                print(test,n,label,*(round(float(r),5) for r in avg.values()))
                yield from rows

def sampling_check(case):
    """Upper bound the measured residual in cells that might lack a sample."""
    d=block('fast_wave',256)/case/'data'/('mhdale_ale_l2_q4_r1' if '4_' in case else 'mhdale_ale_l2_r1')
    m=v.load(d/'run.toml')
    missing=[]
    low=[]
    bounds=[]
    for i,r in enumerate(m['frames']):
        meta=dict(line.split(None,1) for line in (d/f'output/abel_frame_{i:03d}.txt').read_text().splitlines() if line)
        assert int(meta['n'])==256 and int(meta['sub'])==8 and int(meta['frame'])==i
        assert abs(float(meta['time'])-r['time'])<1e-10 and int(meta['steps'])==r['steps']
        assert int(meta['cells_empty'])==int(meta['samples_twice'])==0
        missing.append(int(meta['samples_missing']))
        low.append(int(meta['samples_per_cell_min']))
        if not i or i%2:continue
        u,b=[v.state(d/r[k],256)[...,5:8] for k in ('file','reference_file')]
        residual=np.linalg.norm(u-b,axis=2).ravel()
        norm=np.linalg.norm(b-b.mean((0,1)),axis=2).sum()
        # At most one distinct affected cell per missing sample. Leave the
        # analytic normalisation unchanged when removing that contribution.
        bounds.append(np.sort(residual)[::-1][:missing[-1]].sum()/norm)
    assert max(missing)==m['sampling_missing_samples_max'] and len(bounds)==5
    return dict(max_missing=max(missing),min_per_cell=min(low),mean_magnetic_residual_bound=np.mean(bounds))

def matched_fast(rows):
    """Use exactly the five post-start times stored on the finest grid."""
    for n in (64,128,256):
        for case in pilot.cases[2:]:
            data=[r for r in rows if (r['test'],r['N'],r['case'])==('fast_wave',n,case)]
            if not data:continue
            with (block('fast_wave',n)/'wave.csv').open() as f:
                saved,=[r for r in csv.DictReader(f) if r['case']==case]
            assert saved['valid']=='True'
            row=dict(N=n,case=case,seconds=float(saved['seconds']),steps=int(saved['steps']))
            if n==256:row.update(sampling_check(case))
            for field in ('density','velocity','magnetic','pressure'):
                selected=[x for x in data if x['field']==field and x['frame']>0 and x['frame']%2==0]
                assert [x['frame'] for x in selected]==[2,4,6,8,10]
                row[field]=np.mean([x['relative_L1'] for x in selected])
                row['final_'+field]=selected[-1]['relative_L1']
            yield row

if __name__=='__main__':
    rows=list(compare())
    write('wave-fields',rows)
    write('fast-wave-matched',list(matched_fast(rows)))
