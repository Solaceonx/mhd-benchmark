"""Replay slow waves with native mass integration, then isolate CFL and viscosity."""
import csv
import hashlib
import os
from pathlib import Path
import sys
import numpy as np

here=Path(__file__).resolve().parent
if (here.parent/'validation.py').exists():
    sys.path.extend([str(here.parent),str(here.parents[1]/'scripts')])
import pilot
from measure import evaluate, v

def patch(folder):
    import quadratic
    quadratic.patch(folder)
    p=folder/'MHD.cpp'
    assert hashlib.sha256(p.read_bytes()).hexdigest()=='1ef9e248274b1c5294cfc274a722823fb5cb9d7ac8beecc0336cd7e8ac9e2759'
    s=p.read_text()
    for key,code in [
        ('      real_t local_volume = 0.0, global_volume;', '      double local_mass=0., global_mass;'),
        ('            local_volume += weight;', '            local_mass+=weight*rho_gf.GetValue(*T,ip);'),
        ('      global_mean /= global_volume;',r'''      MPI_Allreduce(&local_mass,&global_mass,1,MPI_DOUBLE,MPI_SUM,pmesh->GetComm());
      if (Mpi::Root()) printf("NATIVE_MASS %.17g %s %.17g %.17g\n",audit_time,phase,global_mass,global_volume);''')]:
        assert s.count(key)==1
        s=s.replace(key,key+'\n'+code)
    p.write_text(s)

def prepare():
    import shutil
    patch(here/'build')
    pilot.prepare(Path(os.environ['SCRATCH'])/'mhd-moretests/sherlock_mhdale',here)
    for dest,source in [('sensor','adaptive2_on'),('half','adaptive2_off')]:
        shutil.copytree(here/source,here/dest)
    for file,before,after in [('options.sh','-cfl 0.5 ','-cfl 0.25 '),('mhdale_run.py','courant=0.5','courant=0.25')]:
        path=here/'half'/file
        assert before in path.read_text()
        path.write_text(path.read_text().replace(before,after))

def check(base,archive,label,comparison=None):
    original=comparison or {'sensor':'adaptive2_on','half':'adaptive2_off'}.get(label,label)
    prior=archive/original/'data'
    data=base/label/'data'
    name='mhdale_ale_l2_r1'
    d=data/name
    env=v.load(data/'environment.toml')
    old=v.load(prior/'environment.toml')
    import measure
    assert old['executable_sha256']==pilot.binary
    measure.binary=(base/'built.sha256').read_text().split()[0]
    assert env['spec_sha256']==old['spec_sha256'] and env['launcher']=='srun -n 8'
    opts=old['settings']['options']
    if label=='half':opts=opts.replace('-cfl 0.5 ','-cfl 0.25 ')
    assert env['settings']['options']==opts and ' '+opts+' ' in (d/'command.txt').read_text()
    log=(d/'mhdale.log').read_text()
    visc=int(original.endswith('_on'))
    assert f'viscosity {visc}, initial state limited L2' in log
    if visc:assert f'QUADRATIC_FLOOR {int(label!="sensor")}\n' in log
    stats,_=evaluate(data,'slow_wave',128,label)
    assert stats['valid']
    for i in range(11):
        for kind in ('ref','state'):
            if i and kind=='state' and original!=label:continue
            f=f'{kind}_{i:03d}.bin'
            assert (d/f).read_bytes()==(prior/name/f).read_bytes(),f
    with (d/'output/magnetic_audit.csv').open() as f:energy=list(csv.DictReader(f))
    lines=[line.split() for line in log.splitlines() if line.startswith('NATIVE_MASS ')]
    assert len(lines)==len(energy)
    for (_,t,phase,mass,vol),e in zip(lines,energy):
        assert float(t)==float(e['time']) and phase==e['phase'] and abs(float(vol)-1)<1e-10
    a=np.array([float(r[3]) for r in lines])
    assert np.all(np.isfinite(a)) and min(a)>0
    jumps=np.array([a[i]-a[i-1] for i,r in enumerate(lines) if r[2]=='post_remap'])
    assert len(jumps)==stats['remaps']
    with (d/'diagnostics.csv').open() as f:sample=list(csv.DictReader(f))
    return dict(**stats,native_mass_pct=100*(a[-1]/a[0]-1),transfer_mass_pct=100*jumps.sum()/a[0],
                sampled_mass_pct=100*float(sample[-1]['mass_drift']))

if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare()
    else:
        row=check(here,Path(os.environ['SCRATCH'])/'mhd-ale-waves/slow_wave-128',sys.argv[1])
        print(row)
        with (here/'measurements.csv').open('a') as f:
            w=csv.DictWriter(f,fieldnames=list(row))
            if not f.tell():w.writeheader()
            w.writerow(row)
