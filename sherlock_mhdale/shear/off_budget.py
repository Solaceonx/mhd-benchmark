"""Correct transfers in the viscosity-off smooth KH pilots only."""
from pathlib import Path
import sys
import csv
import numpy as np
from stock import prepare,v,inspect
binary='f6bc59b5a299d4778482149ed65bf5dd5ce0a161f2223e0050d1f3ef3767930c'

def check(root,schedule,mode):
    data=root/schedule/f'mode-{mode}'/'data'
    d=data/'mhdale_ale_l2_r1'
    prior=root.parent/'mhd-ale-factors/results'/f'{schedule}-A3-visc0'/v.folder('kh_uniform',64)
    env=v.load(data/'environment.toml')
    old=v.load(prior/'environment.toml')
    assert env['executable_sha256']==binary and old['executable_sha256']==v.BINARY
    for k in ('launcher','actual_N','actual_seed','spec_sha256','variant'):assert old[k]==env[k]
    assert env['launcher']=='srun -n 8' and env['actual_N']==64 and env['actual_seed']==42
    assert env['settings']['env']=='ABEL_IC=l2 ABEL_VISC=0'
    assert old['settings']['options']==env['settings']['options'] and env['settings']['options'] in (d/'command.txt').read_text()
    log=(d/'mhdale.log').read_text()
    assert 'viscosity 0, initial state limited L2' in log
    checks,_=v.inspect(data,'kh_uniform',64)
    m=v.load(d/'run.toml')
    assert len(m['frames'])==31
    for i,f in enumerate(m['frames']):
        assert abs(f['time']-i/10)<1e-10
        if mode==0 or i==0:assert (d/f['file']).read_bytes()==(prior/d.name/f['file']).read_bytes()
    with (d/'output/magnetic_audit.csv').open() as f:rows=list(csv.DictReader(f))
    jumps=[float(b['total_energy'])-float(a['total_energy']) for a,b in zip(rows,rows[1:]) if a['phase']=='pre_remap']
    assert len(jumps)==checks['remaps']>0
    peak=max(map(abs,jumps))
    corrections=[s.split()[1:] for s in log.splitlines() if s.startswith('BUDGET ')]
    if mode:
        x=np.array(corrections,float)
        assert x.shape==(len(jumps),7) and np.all(x[:,0]==mode)
        assert np.isfinite(x).all() and abs(x[:,3:]).max()<1e-10 and peak<1e-10
    else:assert not corrections
    mean=np.array([[r[k] for k in ('mean_Bx','mean_By','mean_Bz')] for r in rows],float)
    flux=np.linalg.norm(mean-mean[0],axis=1).max()
    audit=inspect(d)
    valid=not(audit['sampled_bad'] or audit['first_phase']) and flux<1e-10 and checks['divB']<1e-8
    return dict(schedule=schedule,mode=mode,valid=bool(valid),peak=peak,flux=flux,**checks,**v.budget(data,3))

if __name__=='__main__':
    here=Path(__file__).resolve().parent
    schedule=sys.argv[2]
    mode=int(sys.argv[3])
    if sys.argv[1]=='prepare':
        prepare(v.SCRATCH/'mhd-instability/sherlock_mhdale',here/schedule/f'mode-{mode}',schedule,0)
    else:
        r=check(here,schedule,mode)
        print(r)
        with (here/schedule/f'mode-{mode}.csv').open('x') as f:
            w=csv.DictWriter(f,fieldnames=list(r))
            w.writeheader()
            w.writerow(r)
        if not r['valid']:raise SystemExit('physical checks failed')
