"""Check bilinear density and thermal energy including the element corners."""
from pathlib import Path
import csv
import sys
import numpy as np

here=Path(__file__).resolve().parent
base=here.parent/'mhd-ale-validation'
sys.path.insert(0,str(base))
import validation as v
from thermal_spec import verify_spec


def check(root,n,mode):
    prior=root.parent/'mhd-ale-validation/results/control'/v.folder('rotor',n)
    data=root/f'N{n}/mode-{mode}/data'
    a,b=[v.load(d/'environment.toml') for d in (prior,data)]
    assert b['executable_sha256']==(root/'built.sha256').read_text().split()[0]
    assert b['actual_N']==n and b['actual_seed']==42 and b['launcher']=='srun -n 8'
    verify_spec(prior,a,data,b,'rotor')
    assert a['settings']['options']==b['settings']['options']
    d=data/'mhdale_ale_l2_r1'
    assert ' '+b['settings']['options']+' ' in (d/'command.txt').read_text()
    assert (d/'state_000.bin').read_bytes()==(prior/d.name/'state_000.bin').read_bytes()
    meta=v.load(d/'run.toml')
    checks,final=v.inspect(data,'rotor',n)
    assert len(meta['frames'])==16 and all(abs(x['time']-i/100)<1e-10 for i,x in enumerate(meta['frames']))
    if n<256:
        case='transfer' if mode==2 else 'both'
        old=root.parent/f'mhd-ale-rotor-heat/N{n}'/case/v.folder('rotor',n)/d.name
        for row in meta['frames']:
            assert (old/row['file']).read_bytes()==(d/row['file']).read_bytes()
    with (d/'output/magnetic_audit.csv').open() as f:
        audit=list(csv.DictReader(f))
    flux=np.asarray([[r[k] for k in ('mean_Bx','mean_By','mean_Bz')] for r in audit],float)
    assert np.linalg.norm(flux-flux[0],axis=1).max()<1e-10
    lines=(d/'mhdale.log').read_text().splitlines()
    events=[l.split() for l in lines if l.startswith('THERM ')]
    grid=[l.split() for l in lines if l.startswith('CLOSED ')]
    expected=[('initial',0.)]
    for i,r in enumerate(audit):
        if r['phase']=='accepted_step':
            expected.append(('step',float(r['time'])))
            if audit[i-1]['phase']=='post_remap':expected.append(('remap',float(r['time'])))
    assert len(expected)==1+meta['steps']+meta['remaps']
    assert [(x[2],float(x[3])) for x in events]==[(x[1],float(x[2])) for x in grid]==expected
    assert all(int(x[1])==mode for x in events)
    raw=np.asarray([r[3:] for r in events],float)
    edge=np.asarray([r[3:] for r in grid],float)
    assert np.isfinite(edge).all() and np.isfinite(raw).all()
    assert abs(raw[:,7]).max()<1e-10
    passes=min(edge[:,:2].min(),raw[:,1].min(),raw[:,3].min(),checks['pmin'],checks['rhomin'])>0 and checks['divB']<1e-8
    target=v.state(root.parent/f'mhd-ale-validation/rotor-{n}.bin',n)
    return dict(N=n,mode=mode,passes=bool(passes),**checks,**v.budget(data,.15),**v.errors(final,target),
                edge_min_e=edge[:,0].min(),edge_min_rho=edge[:,1].min(),limited=int(raw[:,4].sum()),
                borrowed=raw[:,5].sum(),bad_grid_checks=int((edge[:,:2].min(axis=1)<=0).sum()))


if __name__=='__main__':
    n,mode=map(int,sys.argv[1:])
    result=check(here,n,mode)
    print(result)
    with (here/'edges.csv').open('a') as f:
        w=csv.DictWriter(f,fieldnames=list(result))
        if not f.tell():w.writeheader()
        w.writerow(result)
    if not result['passes'] and mode==2:(here/f'N{n}/need_full').touch()
