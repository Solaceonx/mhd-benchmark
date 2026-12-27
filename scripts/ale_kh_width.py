"""Compare early double-layer KH momentum thickness on a common grid."""
import csv
import numpy as np
from ale_kh_refinement import series
from ale_kh_growth import kh, v, ref, modes, restrict, cases

def diagnostics(u):
    # Favre average along x. For +/-1 streams, integrate (1-U^2)/4
    # over the periodic box and divide by the two shear layers.
    profile=u[...,1].mean(axis=0)/u[...,0].mean(axis=0)
    return np.mean(1-profile**2)/8, modes(u)[0]

def measure(label,n,history,target):
    for i,u in history:
        if i>10:break
        w,g=diagnostics(restrict(u,64))
        b,h=diagnostics(target[i])
        if i==0:
            w0,b0,g0,h0=w,b,g,h
            assert abs(w0/b0-1)<.05 and abs(g0/h0-1)<.05
        yield dict(case=label,N=n,time=i/10,width=w,ref_width=b,
                   excess_growth_pct=100*((w-w0)-(b-b0))/b0,
                   seeded_growth_ratio=(g/g0)/(h/h0))

def main():
    m=v.load(ref/'run.toml')
    assert m['status']=='complete' and m['N']==4096
    target=[]
    for i,r in enumerate(m['frames'][:11]):
        assert abs(r['time']-i/10)<1e-10
        target.append(restrict(v.state(ref/r['restricted']['128'],128),64))
    rows=[]
    for n in (64,128,256,512):
        rows.extend(measure('original',n,series(n,False),target))
    for label,root,n in cases():
        if label.startswith('screen-'):continue
        data=root/v.folder('kh_uniform',n)
        d=data/'mhdale_ale_l2_r1'
        if not (d/'run.toml').exists() or not v.load(d/'run.toml').get('postprocessed'):continue
        checks,_=v.inspect(data,'kh_uniform',n)
        assert checks['divB']<1e-8 and min(checks['pmin'],checks['rhomin'])>0
        frames=v.load(d/'run.toml')['frames'][:11]
        assert len(frames)==11 and all(abs(r['time']-i/10)<1e-10 for i,r in enumerate(frames))
        rows.extend(measure(label,n,((i,v.state(d/r['file'],n)) for i,r in enumerate(frames)),target))
    with (kh.ROOT/'docs/mhdale-kh-width.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        if r['time'] in (.5,1.):print(r['case'],r['N'],r['time'],round(r['excess_growth_pct'],3),round(r['seeded_growth_ratio'],4))

if __name__=='__main__':main()
