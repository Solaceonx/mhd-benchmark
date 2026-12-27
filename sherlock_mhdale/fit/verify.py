"""Check the independent density fit trial before comparing its accuracy."""
from pathlib import Path
import csv
import sys
import tomllib
import numpy as np

def check(here,n,case):
    label,k,q=case.split('-')
    k,q=int(k),int(q)
    data=here/f'N{n}'/case/'data'
    d=next(data.glob('mhdale_*_r1'))
    out=d/'output'
    meta=tomllib.loads((d/'run.toml').read_text())
    env=tomllib.loads((data/'environment.toml').read_text())
    assert env['executable_sha256']==(here/'built.sha256').read_text().split()[0]
    assert env['launcher']=='srun -n 8' and env['actual_seed']==42
    assert env['spec_sha256']=={64:'64acfecb3bcf1894863b4d4066ef0786ad5acc3a3d9262a4b2c3b4ec88426bd8',
                                128:'f7bfa74d65d8ab5323772d67e301423865c1f21c43a873e1b5b5e6ac55e4855a'}[n]
    assert meta['N']==n and meta['test']=='entropy' and meta['status']=='complete' and meta['postprocessed']
    assert meta['sampling_empty_cells_max']==0 and meta['native_divergence_error_max']<1e-8 and meta['timing_valid']
    cmd=(d/'command.txt').read_text()
    assert f'-ok {k} -ot {k-1} -or {k-1} -oa {k+1}' in cmd and '-no-fsr -mr 1.25' in cmd
    log=(d/'mhdale.log').read_text()
    assert 'viscosity 1, initial state' in log
    assert (f'POSITIVE_FIT P={k-1} K={k}' in log)==(label=='positive')
    assert ('ABEL_POSITIVE_FIT=1' in env['settings']['env'])==(label=='positive')
    if label=='stock':
        ctrl=here.parent/'mhd-ale-entropy'/f'N{n}/1/data'/d.name
    elif q==16:
        ctrl=here/f'N{n}/positive-4-8/data'/d.name
        for name in ('time_step.dat','magnetic_audit.csv'):
            assert (out/name).read_bytes()==(ctrl/'output'/name).read_bytes(),name
    xs=(np.arange(n)+.5)/n
    errors=[]
    saved=[]
    pressure=[]
    mass=[]
    assert len(meta['frames'])==21
    for i,r in enumerate(meta['frames']):
        assert abs(r['time']-i/20)<1e-12
        p=out/f'abel_frame_{i:03d}.bin'
        info=dict(l.split(None,1) for l in p.with_suffix('.txt').read_text().splitlines() if l)
        assert int(info['sub'])==q and int(info['cells_empty'])==0
        u=np.fromfile(p,dtype='<f8').reshape((n,n,9),order='F')
        rho=u[...,0]
        assert np.isfinite(u).all() and rho.min()>0
        pressure.append((meta['gamma']-1)*(u[...,4]-.5*((u[...,1:4]**2).sum(axis=2)/rho+(u[...,5:8]**2).sum(axis=2))).min())
        assert pressure[-1]>0
        mass.append(rho.mean())
        if label=='stock':assert (ctrl/r['file']).read_bytes()==(d/r['file']).read_bytes()
        exact=1+.2*np.sinc(1/n)**2*np.sin(2*np.pi*(xs[:,None]+xs[None,:]-i/20))
        errors.append(abs(rho-exact).mean())
        f=np.fromfile(d/r['file'],dtype='<f4').reshape(u.shape,order='F')
        np.testing.assert_array_equal(u.astype('<f4'),f)
        saved.append(abs(f[...,0]-exact).mean())
    return dict(N=n,case=case,seconds=meta['wall_seconds'],steps=meta['steps'],remaps=meta['remaps'],
                start=errors[0],end=errors[-1],average=np.mean(errors),worst=max(errors),saved_mean=np.mean(saved),
                pressure_min=min(pressure),mass_change=max(abs(np.array(mass)-mass[0])))

if __name__=='__main__':
    root=Path(__file__).resolve().parent
    row=check(root,int(sys.argv[1]),sys.argv[2])
    print(row)
    with (root/'scores.csv').open('a') as f:
        w=csv.DictWriter(f,fieldnames=list(row))
        if f.tell()==0:w.writeheader()
        w.writerow(row)
