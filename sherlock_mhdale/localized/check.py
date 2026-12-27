"""Integrate native induction and magnetic-energy budgets without crossing transfers."""
import csv
from pathlib import Path
import sys
import numpy as np
import validation as v
from ale_admissibility import inspect
here=Path(__file__).resolve().parent
base=here.parent/'mhd-ale-validation'
test='kh_localized'
n=64

def read(d):
    with (d/'output/magnetic_audit.csv').open() as f:records=list(csv.DictReader(f))
    rows=[s.split() for s in (d/'mhdale.log').read_text().splitlines() if s.startswith('STRIP ')]
    assert len(rows)==len(records) and all(len(x)==11 for x in rows)
    assert [(float(x[1]),x[2]) for x in rows]==[(float(r['time']),r['phase']) for r in records]
    a=np.array([x[3:] for x in rows],float)
    assert np.isfinite(a).all() and a[:,3].min()>=0 and np.all(abs(a[:,1])<=a[:,7]+1e-14)
    assert abs(a[:,0]-.2).max()<1e-4
    t=np.array([float(x[1]) for x in rows])
    post=np.array([x[2]=='post_remap' for x in rows[1:]])
    assert np.array_equal(post,[x[2]=='pre_remap' for x in rows[:-1]])
    assert np.all(np.diff(t)[post]==0)
    return a,t,post

def integrate(a,t,post):
    dt=np.diff(t)
    assert np.all(dt>=0) and np.all(dt[post]==0)
    def area(i):return np.dot(dt,(a[1:,i]+a[:-1,i])*.5)
    def jumps(i):return np.diff(a[:,i])[post]
    out=dict(t=t[-1],count=int(post.sum()),weight_error=abs(a[:,0]-.2).max(),
             absolute_Bx=a[-1,7],transport=area(4),stretching=area(5),compression=area(6))
    for name,i,rate in [('flux',1,area(2)),('energy',3,area(4)+area(5)+area(6))]:
        change=a[-1,i]-a[0,i]
        remap=jumps(i).sum()
        out.update({name+'_initial':a[0,i],name+'_final':a[-1,i],name+'_change':change,
                    name+'_remap':remap,name+'_abs_remap':abs(jumps(i)).sum(),
                    name+'_evolution':change-remap,name+'_rate_integral':rate,
                    name+'_residual':change-remap-rate})
    return out

def check(label):
    prior=base/'results'/label/v.folder(test,n)
    data=here/label/'data'
    orig=v.load(prior/'environment.toml')
    env=v.load(data/'environment.toml')
    assert orig['executable_sha256']==v.BINARY
    assert env['executable_sha256']==(here/'built.sha256').read_text().split()[0]
    for key in ('actual_N','actual_seed','launcher','variant','settings','spec_sha256'):
        assert env[key]==orig[key],key
    assert env['launcher']=='srun -n 8' and env['actual_seed']==42 and env['actual_N']==n
    d=data/'mhdale_ale_l2_r1'
    assert ' '+orig['settings']['options']+' ' in (d/'command.txt').read_text()
    checks,_=v.inspect(data,test,n)
    assert not inspect(d)['first_phase'] and checks['divB']<1e-8 and min(checks['pmin'],checks['rhomin'])>0
    frames=v.load(d/'run.toml')['frames']
    assert len(frames)==31
    for f in frames:
        assert (d/f['file']).read_bytes()==(prior/d.name/f['file']).read_bytes()
    a,t,post=read(d)
    assert int(post.sum())==checks['remaps']
    with (here/label/'strip.csv').open('w') as f:
        for i,frame in enumerate(frames):
            assert abs(frame['time']-i/10)<1e-10
            end=np.searchsorted(t,frame['time']+1e-10,side='right')
            assert abs(t[end-1]-frame['time'])<1e-10
            row=integrate(a[:end],t[:end],post[:end-1])
            if i==0:
                w=csv.DictWriter(f,fieldnames=list(row))
                w.writeheader()
            w.writerow(row)
    print(label,row)

if __name__=='__main__':check(sys.argv[1])
