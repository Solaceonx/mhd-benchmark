"""Compare saved uniform KH runs on the same 64² analysis grid."""
import csv
import numpy as np
from ale_kh_growth import kh,v,ref,modes,restrict
from ale_boost_check import read_run,corrected

def series(n,boost):
    if boost:
        assert n==256
        _,m,_,_=read_run('kh_boosted',n)
        d=kh.RESULTS/'kh-comparison/mhd-ale-kh256-22dec'/v.folder('kh_boosted',n)/'mhdale_ale_l2_r1/output'
    else:
        data=kh.RESULTS/'mhd-results-mhdale-l2full'/v.folder('kh_uniform',n)
        d=data/'mhdale_ale_l2_r1'
        checks,_=v.inspect(data,'kh_uniform',n)
        assert checks['divB']<1e-8 and min(checks['pmin'],checks['rhomin'])>0
        m=v.load(d/'run.toml')
        env=v.load(data/'environment.toml')
        assert env['executable_sha256']=='4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c'
    assert m['settings']['options']==v.load(kh.BASE/'environment.toml')['settings']['options']
    assert len(m['frames'])==31 and m['seed']==42
    for i,r in enumerate(m['frames']):
        if boost:
            u=corrected(np.fromfile(d/f'abel_frame_{i:03d}.bin',dtype='<f8').reshape((n,n,9),order='F'))
        elif 'file' in r:
            u=v.state(d/r['file'],n)
        else:continue
        assert abs(r['time']*10-i)<1e-10 and np.isfinite(u).all()
        yield i,u

def main():
    meta=v.load(ref/'run.toml')
    assert meta['status']=='complete' and meta['N']==4096 and len(meta['frames'])==31
    refs=[restrict(v.state(ref/r['restricted']['128'],128),64) for r in meta['frames']]
    other=kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
    rm=v.load(other/'run.toml')
    assert rm['status']=='complete' and rm['N']==4096 and rm['frames'][-1]['time']==3
    rows=[]
    for n,boost in [(64,0),(128,0),(256,0),(256,10),(512,0)]:
        for i,u in series(n,boost):
            a=restrict(u,64)
            b=refs[i]
            assert abs(meta['frames'][i]['time']-i/10)<1e-10
            x,_=modes(a)
            y,_=modes(b)
            if i==0:
                x0,y0=x,y
                assert abs(x/y-1)<.001
            rows.append(dict(N=n,boost=boost,time=i/10,growth_ratio=x*y0/(y*x0),
                             magnetic_power_ratio=np.sum(a[...,5:8]**2)/np.sum(b[...,5:8]**2),
                             **v.errors(a,b)))
            if i==30:
                r=v.state(other/f'ref_N{n}_030.bin',n)
                k=v.state(ref/f'ref_N{n}_030.bin',n)
                rows[-1].update(magnetic_L1_RAMSES64=v.errors(a,restrict(r,64))['magnetic_L1'],
                                native_grid_L1_AthenaK=v.errors(u,k)['magnetic_L1'],
                                native_grid_L1_RAMSES=v.errors(u,r)['magnetic_L1'],
                                native_grid_reference_difference=v.errors(r,k)['magnetic_L1'])
            if i in (10,12,20,30):print(n,boost,i/10,*(round(float(rows[-1][k]),4) for k in ('growth_ratio','magnetic_power_ratio','magnetic_L1')))
    with (kh.ROOT/'docs/mhdale-kh-refinement.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[-1]))
        w.writeheader()
        w.writerows(rows)

if __name__=='__main__':main()
