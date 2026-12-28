"""Separate reference spread from ALE errors on periodic island coalescence."""
import csv
import numpy as np
from ale_ot_history import kh,v,errors
from ale_admissibility import inspect
from mhdale_remap_budget import budget
from fadeev import chains

archive=kh.RESULTS/'mhd-results-fadeev'
test='fadeev'
v.TESTS[test]=10.

def restricted(code,n,stride=8):
    resolution={'athenak':4096,'athenapp':2048}[code]
    d=archive/f'fadeev-{code}-reference-reference-N{resolution}-s42/data/{code}_reference_r1'
    m=v.load(d/'run.toml')
    assert m['test']==test and m['N']==resolution and m['status']=='complete' and m['postprocessed']
    assert m['seed']==42 and len(m['frames'])==41 and m['time_reached']==10
    for i,f in enumerate(m['frames']):
        assert abs(f['time']-i/4)<1e-7
        if i%stride:continue
        yield v.state(d/f['restricted']['256'],256).reshape(n,256//n,n,256//n,9).mean((1,3))

def deficit(u):
    return np.mean([a.max()-a[len(u)//2] for a in chains(u)])

def compare(n):
    d=archive/v.folder(test,n)/'mhdale_ale_l2_r1'
    m=v.load(d/'run.toml')
    assert len(m['frames'])==41 and m['N']==n and m['seed']==42
    checks,_=v.inspect(d.parent,test,n)
    assert min(checks['pmin'],checks['rhomin'])>0 and checks['divB']<1e-8
    native=budget(d/'output/magnetic_audit.csv',m)
    status='log unavailable'
    if (d/'mhdale.log').exists():
        audit=inspect(d)
        status='flagged' if audit['first_phase'] or audit['sampled_bad'] else 'passed'
    target={code:list(restricted(code,n)) for code in ('athenak','athenapp')}
    for j in range(6):
        f=m['frames'][8*j]
        assert abs(f['time']-j*2)<1e-9
        a=v.state(d/f['file'],n)
        assert np.isfinite(a).all() and a[...,0].min()>0
        for code,other in [('athenak','athenapp'),('athenapp','athenak')]:
            b=target[code][j]
            if j:
                gap=errors(target[other][j],b)
                metrics=errors(a,b)
            else:
                # The signed fundamental isolates the imposed kick from the two-island background.
                x=2*np.pi*(np.arange(n)+.5)/n
                expected=-.05*np.sinc(1/n)**2
                for u in (a,b,target[other][j]):
                    for field,fn in [(5,np.cos),(6,np.sin)]:
                        amplitude=4*np.mean(u[...,field]*np.outer(fn(x),fn(x)))
                        np.testing.assert_allclose(amplitude,expected,rtol=1e-4)
                assert all(not np.any(u[...,1:4]) for u in (a,b,target[other][j]))
                gap=dict(**v.errors(target[other][j],b),velocity_L1='')
                metrics=dict(**v.errors(a,b),velocity_L1='')
            yield dict(N=n,time=f['time'],reference=code,positivity=status,remaps=m['remaps'],
                       **metrics,**{'gap_'+key:x for key,x in gap.items()},
                       deficit=deficit(a),reference_deficit=deficit(b),
                       drift_pct=100*(native['E_end']/native['E_start']-1),
                       transfer_pct=100*native['E_remap']/native['E_start'],
                       magnetic_transfer_pct=100*native['B_remap']/native['B_start'])

if __name__=='__main__':
    rows=[r for n in (64,128,256) for r in compare(n)]
    with (kh.ROOT/'docs/mhdale-fadeev.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for n in (64,128,256):
        for code in ('athenak','athenapp'):
            a=[x for x in rows if x['N']==n and x['reference']==code and x['time']]
            print(n,code,*(round(float(np.mean([r[k] for r in a])),6) for k in
                          ('density_L1','magnetic_L1','gap_magnetic_L1','drift_pct','transfer_pct','magnetic_transfer_pct')))
