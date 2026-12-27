"""Increase the selectivity of artificial viscosity in regions of mixed shear."""
import csv
import sys
from pathlib import Path
import numpy as np
import quadratic
import validation as v
from ale_admissibility import inspect

def patch(folder):
    quadratic.patch(folder)
    p=folder/'MHD_solver.cpp'
    s=p.read_text()
    key='               stress.Add(visc_coeff, sgrad_v);'
    assert s.count(key)==1
    p.write_text(s.replace(key,r'''               static const int power=[](){
                  const char *s=std::getenv("ABEL_SENSOR_POWER");
                  char *end=nullptr;
                  const long k=s ? std::strtol(s,&end,10) : 0;
                  MFEM_VERIFY(s && end!=s && !*end && (k==1 || k==2 || k==4),
                              "invalid sensor exponent");
                  if(Mpi::Root()) printf("SENSOR_POWER %ld\n",k);
                  return int(k);
               }();
               MFEM_VERIFY(use_vorticity && shear_floor==0., "requires zero floor");
               // Keep the full original strength when divergence dominates.
               const double weight=fmin(1.,vorticity_coeff);
               if(power>=2) visc_coeff*=weight;
               if(power==4) visc_coeff*=weight*weight;
'''+key))

def verify(base,test,power):
    n={'kh_uniform':64,'orszag_tang':128}[test]
    prior=base.parent/('mhd-ale-sensor' if n==64 else 'mhd-ale-sensor128/orszag_tang')
    old=prior/'floor-0'/v.folder(test,n)
    data=base/test/f'power-{power}'/v.folder(test,n)
    env=v.load(data/'environment.toml')
    orig=v.load(old/'environment.toml')
    assert env['executable_sha256']==(base/'built.sha256').read_text().split()[0]
    assert orig['executable_sha256']=='9ca62ba36ed06adf3e8d8a4cf2060d205a8095d2300e9fd29051b4fb481bffe8'
    for key in ('actual_N','actual_seed','spec_sha256','launcher','variant'):
        assert env[key]==orig[key]
    assert env['actual_seed']==42 and env['launcher']=='srun -n 8' and env['actual_N']==n
    assert env['settings']['options']==orig['settings']['options']
    d=data/'mhdale_ale_l2_r1'
    assert env['settings']['options'] in (d/'command.txt').read_text()
    log=(d/'mhdale.log').read_text()
    assert 'viscosity 1, initial state limited L2' in log
    assert f'SENSOR_POWER {power}\n' in log and 'QUADRATIC_FLOOR 0\n' in log
    checks,_=v.inspect(data,test,n)
    m=v.load(d/'run.toml')
    assert len(m['frames'])==(31 if n==64 else 21)
    for i,r in enumerate(m['frames']):
        assert abs(r['time']-v.TESTS[test]*i/(len(m['frames'])-1))<1e-10
        if i==0 or power==1:
            assert (d/r['file']).read_bytes()==(old/d.name/r['file']).read_bytes()
    with (d/'output/magnetic_audit.csv').open() as f:
        means=np.array([[row[k] for k in ('mean_Bx','mean_By','mean_Bz')] for row in csv.DictReader(f)],float)
    flux=np.linalg.norm(means-means[0],axis=1).max()
    native=inspect(d)
    valid=not(native['sampled_bad'] or native['first_phase']) and checks['divB']<1e-8 and flux<1e-10
    return dict(test=test,N=n,power=power,valid=bool(valid),flux=flux,steps=m['steps'],**checks,**v.budget(data,v.TESTS[test]))

if __name__=='__main__':
    root=Path(__file__).resolve().parent
    if sys.argv[1]=='build':patch(root/'build')
    else:
        test,power=sys.argv[1],int(sys.argv[2])
        row=verify(root,test,power)
        print(row)
        with (root/test/f'power-{power}.csv').open('x') as f:
            w=csv.DictWriter(f,fieldnames=list(row))
            w.writeheader()
            w.writerow(row)
        if not row['valid']:raise SystemExit('failed physical checks')
