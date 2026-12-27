"""Separate error in short-wave pressure from its contribution to full-field pressure error."""
import csv
import numpy as np
from ale_kh_viscosity import runs,kh,v,ref,restrict,reference

def pressure(u):
    return (2/3)*(u[...,4]-.5*(np.sum(u[...,1:4]**2,axis=2)/u[...,0]+np.sum(u[...,5:8]**2,axis=2)))

def power(p,mask):
    f=np.fft.fft2(p,norm='forward')
    a=abs(f)**2
    np.testing.assert_allclose(a.sum(),np.mean(p*p),rtol=1e-10,atol=1e-24)
    return a[mask].sum()

def metrics(p,q,mask):
    return dict(ms=np.mean((p-q)**2),mae=np.mean(abs(p-q)),short=power(p-q,mask),
                signal=np.mean((q-q.mean())**2),bias=np.mean(p-q),short_ref=power(q,mask),
                short_run=power(p,mask),pmin=p.min(),pmax=p.max())

def analyze(n,refs):
    k=n*np.fft.fftfreq(n)
    mask=np.hypot(k[:,None],k[None,:])>n/4
    q={code:[pressure(restrict(u,n)) for u in data] for code,data in refs.items()}
    for mode,label,data in runs(n):
        d=data/'mhdale_ale_l2_r1'
        for i in range(1,31):
            p=pressure(v.state(d/f'state_{i:03d}.bin',n))
            for code in q:
                yield dict(N=n,mode=mode,case=label,reference=code,time=i/10,**metrics(p,q[code][i],mask))
    for i in range(1,31):
        yield dict(N=n,mode='diagnostic',case='ramses',reference='athenak',time=i/10,
                   **metrics(q['ramses'][i],q['athenak'][i],mask))
        if n==64:
            for code in q:
                # Form pressure one grid level earlier, then average. This tests
                # sensitivity to unresolved energy in the restricted reference.
                early=pressure(refs[code][i]).reshape(64,2,64,2).mean(axis=(1,3))
                assert (q[code][i]-early).min()>-1e-12
                yield dict(N=n,mode='diagnostic',case='order',reference=code,time=i/10,
                           **metrics(early,q[code][i],mask))

def aggregate(rows):
    def avg(key):return np.mean([r[key] for r in rows])
    return dict(rms=np.sqrt(avg('ms')),mean_abs=avg('mae'),relative_to_fluct=np.sqrt(avg('ms')/avg('signal')),
                short_ratio=np.sqrt(avg('short')/avg('short_ref')),short_fraction=avg('short')/avg('ms'),
                short_rms=np.sqrt(avg('short')),short_ref_rms=np.sqrt(avg('short_ref')),
                relative_short_power=avg('short_run')/avg('short_ref'),rms_bias=np.sqrt(np.mean([r['bias']**2 for r in rows])))

def main():
    other=kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
    refs={code:reference(path,code) for code,path in [('athenak',ref),('ramses',other)]}
    rows=[r for n in (64,128) for r in analyze(n,refs)]
    results=[]
    keys=['N','mode','case','reference']
    for values in sorted({tuple(r[k] for k in keys) for r in rows}):
        match=[r for r in rows if tuple(r[k] for k in keys)==values]
        assert len(match)==30
        for start,end in [(0,30),(0,10),(10,20),(20,30)]:
            result=dict(**dict(zip(keys,values)),start=start/10,end=end/10,**aggregate(match[start:end]))
            results.append(result)
            if end-start==30 and result['reference']=='athenak':
                print(*values,*(round(float(result[k]),7) for k in ('rms','relative_to_fluct','short_ratio','short_fraction','short_rms')))
    for suffix,data in [('',results),('-history',rows)]:
        with (kh.ROOT/f'docs/mhdale-kh-pressure{suffix}.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]))
            w.writeheader()
            w.writerows(data)

if __name__=='__main__':main()
