"""Isolate the first approach and rebound on the original Fadeev deployment."""
import hashlib
from pathlib import Path
import sys
import numpy as np
from stock import prepare,inspect,v

here=Path(__file__).resolve().parent
exe_hash='0df47f8d85ac8820ff3bb9d2b8cfba814fbfff4f4f3a5af6e1f19464544d31db'
spec_hash='964fad16dfe60fbc06dd1e82ec8d31389f303330ca15f0342b29e5ad0d12b6ca'

def setup(source,work,mode,visc):
    assert mode in ('control','distortion') and visc in (0,1)
    config=source/'sherlock_sweep/configs/fadeev.toml'
    cfg=v.load(config)
    assert cfg['name']=='fadeev' and cfg['frames']==41 and cfg['t_end']==10
    prepare(source/'sherlock_mhdale',work,mode,visc)
    p=work/'fadeev.toml'
    p.write_text(config.read_text().replace('t_end = 10.0','t_end = 3.0').replace('frames = 41','frames = 13'))
    assert v.load(p)==dict(cfg,t_end=3.,frames=13)

def starting_state(data,prior):
    def read(base):
        run=base/'mhdale_ale_l2_r1'
        frame=v.load(run/'run.toml')['frames'][0]
        assert frame['time']==0 and frame['steps']==0
        u=v.state(run/frame['file'],64)
        assert np.isfinite(u).all() and not u[...,1:4].any()
        return u
    u=read(data)
    # The archived run used four ranks. Allow roundoff across decompositions.
    np.testing.assert_allclose(u,read(prior),rtol=1e-6,atol=1e-7)
    return hashlib.sha256(u.astype('<f4').tobytes()).hexdigest()

def check(data,prior,mode,visc):
    a,b=[v.load(d/'environment.toml') for d in (prior,data)]
    assert b['executable_sha256']==a['executable_sha256']==exe_hash
    assert hashlib.sha256((data/'ic.spec').read_bytes()).hexdigest()==b['spec_sha256']==a['spec_sha256']==spec_hash
    assert b['actual_seed']==42 and b['actual_N']==64 and b['launcher']=='srun -n 8'
    assert b['settings']['env']==f'ABEL_IC=l2 ABEL_VISC={visc}'
    opts=a['settings']['options']
    if mode=='distortion':
        assert '-fsr -fsri 10 ' in opts
        opts=opts.replace('-fsr -fsri 10 ','-no-fsr -mr 1.25 ')
    d=data/'mhdale_ale_l2_r1'
    assert b['settings']['options']==opts and ' '+opts+' ' in (d/'command.txt').read_text()
    assert f'viscosity {visc}, initial state limited L2' in (d/'mhdale.log').read_text()
    m=v.load(d/'run.toml')
    assert len(m['frames'])==13 and all(abs(f['time']-i/4)<1e-9 for i,f in enumerate(m['frames']))
    v.TESTS['fadeev']=3.
    checks,_=v.inspect(data,'fadeev',64)
    thermal=inspect(d)
    return dict(initial_sha256=starting_state(data,prior),**checks,**v.budget(data,3),valid=bool(checks['divB']<1e-8 and
                min(checks['pmin'],checks['rhomin'])>0 and not (thermal['first_phase'] or thermal['sampled_bad'])))

if __name__=='__main__':
    if sys.argv[1:]==['compare']:
        prior=here.parent/'mhd-results-fadeev'/v.folder('fadeev',64)
        hashes={starting_state(here/f'{mode}-v{visc}'/'data',prior)
                for mode in ('control','distortion') for visc in (0,1)}
        if len(hashes)!=1:raise ValueError('Different eight-rank initial fields')
        print('Matched starting fields',hashes.pop())
        sys.exit(0)
    action,mode,visc=sys.argv[1:]
    work=here/f'{mode}-v{visc}'
    if action=='prepare':setup(here.parent/'mhd-fadeev',work,mode,int(visc))
    else:
        prior=here.parent/'mhd-results-fadeev'/v.folder('fadeev',64)
        result=check(work/'data',prior,mode,int(visc))
        print(result)
        if not result['valid']:sys.exit(1)
