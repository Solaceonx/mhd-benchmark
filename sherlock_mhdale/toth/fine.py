"""Check the two balanced bilinear starts at 256² without relying on a 16-rank replay."""
from pathlib import Path
import csv
import sys
import hashlib
import numpy as np
here=Path(__file__).resolve().parent
# Keep this job's ale_toth_initial.py ahead of the earlier interpolation helper.
sys.path[:0]=[str(here),str(here.parent/'mhd-ale-toth-conserve')]
from ale_toth_initial import nodal
from check import read_audit,interpolate,v
from energy import deficits

binary='9b8cfa1dfa0ea076f9fb2699fe0c66c315e5529f240d0a20775fd2e3cb5255fb'
spec='ffb922b9bdd87489db743ebd5298d72a39455976c6b45c20e4af4423a545bbda'
name='mhdale_ale_l2_r1'
n=256

def verify(root,order,schedule):
    assert order in (0,1) and schedule in ('control','distortion')
    old=root.parent/'mhd-results-moretests'/v.folder('toth',n)
    data=root/f'e{order}-{schedule}/data'
    d=data/name
    a,b=[v.load(p/'environment.toml') for p in (old,data)]
    assert a['spec_sha256']==b['spec_sha256']==spec==hashlib.sha256((data/'ic.spec').read_bytes()).hexdigest()
    assert b['executable_sha256']==binary and b['actual_seed']==42 and b['launcher']=='srun -n 8'
    opts=a['settings']['options'].replace('-ot 1 ',f'-ot {order} ').replace(*v.CHANGES[schedule])
    assert opts==b['settings']['options'] and ' '+opts+' ' in (d/'command.txt').read_text()
    checks,u=v.inspect(data,'toth',n)
    m=v.load(d/'run.toml')
    assert len(m['frames'])==11 and all(abs(f['time']-i*v.TESTS['toth']/10)<1e-10 for i,f in enumerate(m['frames']))
    stats=read_audit(d,1,m)
    start=v.state(d/'state_000.bin',n)
    x,y=np.indices((n,n))
    phase=(x//2+2*(y//2))%(n//2)
    cells,_=interpolate(n,'bilinear')
    initial=(start[...,1]+2*start[...,2])/np.sqrt(5)
    np.testing.assert_allclose(initial,cells[phase,y%2,x%2],atol=7e-7,rtol=0)
    assert abs(initial.mean())<1e-7
    if schedule=='distortion':
        assert (d/'state_000.bin').read_bytes()==(root/f'e{order}-control/data'/name/'state_000.bin').read_bytes()
    with (d/'output/magnetic_audit.csv').open() as f:rows=list(csv.DictReader(f))
    energy=np.array([float(r['total_energy']) for r in rows])
    # Check the compensation against the known represented velocity, including
    # the smooth return layer, without subtracting fields from another rank layout.
    mass=np.array([[4,2,-1],[2,16,2],[-1,2,4]],float)/30
    velocity=nodal(n,'bilinear')
    kinetic=.5*np.mean(np.sum(velocity*(mass@velocity@mass),axis=(1,2)))
    stock=nodal(n,'stock')
    with (old/name/'output/magnetic_audit.csv').open() as f:
        original=next(csv.DictReader(f))
    assert original['phase']=='initial'
    thermal_magnetic=float(original['total_energy'])-.5*np.mean(np.sum(stock*(mass@stock@mass),axis=(1,2)))
    predicted=thermal_magnetic+kinetic+sum(deficits(2))*2/n
    np.testing.assert_allclose(energy[0],predicted,atol=1e-9,rtol=0)
    logs=[s.split() for s in (d/'mhdale.log').read_text().splitlines() if s.startswith('BUDGET ')]
    assert len(logs)==checks['remaps'] and all(len(s)==8 and s[1]=='1' for s in logs)
    if logs:
        budget=np.array([s[2:] for s in logs],float)
        assert np.isfinite(budget).all() and budget[:,:2].min()>0 and abs(budget[:,2:]).max()<1e-10
    jumps=[abs(energy[i]-energy[i-1]) for i,r in enumerate(rows) if r['phase']=='post_remap']
    assert len(jumps)==len(logs) and max(jumps,default=0)<1e-9
    return dict(order=order,schedule=schedule,**checks,**stats,**v.budget(data,v.TESTS['toth']),
                initial_energy=energy[0],final_momentum=((u[...,1]+2*u[...,2])/np.sqrt(5)).mean(),
                passes=bool(min(checks['rhomin'],checks['pmin'])>0 and checks['divB']<1e-8 and not stats['negative_checks']))

if __name__=='__main__':
    row=verify(here,int(sys.argv[1]),sys.argv[2])
    print(row)
    with (here/'fine.csv').open('a') as f:
        w=csv.DictWriter(f,fieldnames=list(row))
        if not f.tell():w.writeheader()
        w.writerow(row)
