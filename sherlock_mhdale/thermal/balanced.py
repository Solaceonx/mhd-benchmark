"""Pair the full thermal limiter with global remap budgets for a periodic blast."""
from pathlib import Path
import csv
import sys
import numpy as np

here=Path(__file__).resolve().parent
base=here.parent/'mhd-ale-validation'
sys.path.insert(0,str(base))
import validation as v
from thermal_spec import verify_spec
test='blast_2d_b50'


def pair(build):
    # Global remap scaling preserves the integral but cannot cure negative slopes.
    # Require positive density and integrated heat first, then check pointwise
    # energy after the limiter, before the post-remap audit and next update.
    src=build/'MHD_solver.cpp'
    main=build/'MHD.cpp'
    s=src.read_text()
    key='pmin>0. && rmin>0. && std::abs(de)<1e-10'
    assert s.count(key)==1
    src.write_text(s.replace(key,'std::isfinite(pmin) && rmin>0. && target>nonthermal && std::abs(de)<1e-10')
                   .replace('KH remap failed conservation or positivity','blast global budget failed'))
    m=main.read_text()
    assert m.index('inspect_heat("remap",true);') < m.index('audit_magnetic(t, "post_remap");')
    key='MFEM_VERIFY(heat_mode>=0 && heat_mode<=2, "unknown thermal mode");'
    assert m.count(key)==1
    main.write_text(m.replace(key,'MFEM_VERIFY(heat_mode==1, "full thermal limiter required");'))


def scan(root,n,mode):
    data=root/f'N{n}/mode-{mode}/data'
    d=data/'mhdale_ale_l2_r1'
    ctrl=root.parent/'mhd-ale-validation/results/control'/v.folder(test,n)
    env=v.load(data/'environment.toml')
    prior=v.load(ctrl/'environment.toml')
    assert env['actual_N']==n and env['actual_seed']==42 and env['launcher']=='srun -n 8'
    assert env['executable_sha256']==(root/'built.sha256').read_text().split()[0]
    verify_spec(ctrl,prior,data,env,'blast')
    opts=prior['settings']['options']
    assert env['settings']['options']==opts and ' '+opts+' ' in (d/'command.txt').read_text()
    checks,a=v.inspect(data,test,n)
    meta=v.load(d/'run.toml')
    assert len(meta['frames'])==11 and all(abs(r['time']-i*.001)<1e-10 for i,r in enumerate(meta['frames']))
    assert (d/'state_000.bin').read_bytes()==(ctrl/d.name/'state_000.bin').read_bytes()
    if mode==0 and n==64:
        original=root.parent/'mhd-ale-thermal/results/limited'/v.folder(test,n)/d.name
        for r in meta['frames']:
            assert (original/r['file']).read_bytes()==(d/r['file']).read_bytes()
    log=(d/'mhdale.log').read_text().splitlines()
    lines=[l.split() for l in log if l.startswith('THERM ')]
    edges=[l.split() for l in log if l.startswith('CLOSED ')]
    budgets=[l.split() for l in log if l.startswith('BUDGET ')]
    with (d/'output/magnetic_audit.csv').open() as f:
        audit=list(csv.DictReader(f))
    expected=[('initial',0.)]
    for i,r in enumerate(audit):
        if r['phase']=='accepted_step':
            expected.append(('step',float(r['time'])))
            if audit[i-1]['phase']=='post_remap':expected.append(('remap',float(r['time'])))
    assert [(x[2],float(x[3])) for x in lines]==[(x[1],float(x[2])) for x in edges]==expected
    assert len(expected)==1+meta['steps']+checks['remaps'] and all(x[1]=='1' for x in lines)
    assert len(budgets)==(checks['remaps'] if mode else 0) and all(int(x[1])==mode for x in budgets)
    raw=np.array([x[3:] for x in lines],float)
    edge=np.array([x[3:] for x in edges],float)
    assert np.isfinite(raw).all() and np.isfinite(edge).all()
    assert raw[:,3].min()>0 and raw[:,1].min()>0 and abs(raw[:,7]).max()<1e-9
    if mode:
        budget=np.array([x[2:] for x in budgets],float)
        assert abs(budget[:,2:]).max()<1e-10 and budget[:,:2].min()>0
    flux=np.array([[r[k] for k in ('mean_Bx','mean_By','mean_Bz')] for r in audit],float)
    assert np.linalg.norm(flux-flux[0],axis=1).max()<1e-10
    jumps=[abs(float(r['total_energy'])-float(audit[i-1]['total_energy'])) for i,r in enumerate(audit) if r['phase']=='post_remap']
    assert len(jumps)==checks['remaps'] and (not mode or max(jumps)<1e-9)
    target=v.state(root.parent/f'mhd-ale-validation/{test}-{n}.bin',n)
    return dict(N=n,mode=mode,**checks,**v.budget(data,.01),**v.errors(a,target),
                edge_e=edge[:,0].min(),edge_rho=edge[:,1].min(),min_heat_scale=budget[:,1].min() if mode else 1.,
                max_heat_scale=budget[:,1].max() if mode else 1.,heat_borrowed=raw[:,5].sum(),
                peak_jump=max(jumps),passes=bool(min(edge[:,:2].min(),checks['pmin'],checks['rhomin'])>0 and checks['divB']<1e-8))


if __name__=='__main__':
    if sys.argv[1]=='pair':pair(here/'build')
    else:
        row=scan(here,int(sys.argv[1]),int(sys.argv[2]))
        print(row)
        with (here/'scores.csv').open('a') as f:
            w=csv.DictWriter(f,fieldnames=list(row))
            if not f.tell():w.writeheader()
            w.writerow(row)
