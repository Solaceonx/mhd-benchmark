"""Resolve squared magnetic fluctuation errors by scale on a common 64² grid."""
import csv
import numpy as np
from ale_kh_references import histories,reference,ref,kh,restrict

k=64*np.fft.fftfreq(64)
radius=np.hypot(k[:,None],k[None,:])
bands={'large':(radius>0)&(radius<=8),'middle':(radius>8)&(radius<=16),'small':radius>16}

def field(u):
    b=restrict(u,64)[...,5:8]
    return b-b.mean(axis=(0,1))

def stats(a,b):
    x,y=[np.fft.fft2(z,axes=(0,1),norm='forward') for z in (a,b)]
    norm=lambda z:np.vdot(z,z).real
    total=norm(x-y)
    np.testing.assert_allclose(total,norm(a-b)/64**2,rtol=1e-10,atol=1e-25)
    assert total>0 and norm(y)>0
    rows=[]
    for name,mask in bands.items():
        p,q=x[mask],y[mask]
        power=norm(p)/norm(q)
        corr=np.vdot(p,q).real/np.sqrt(norm(p)*norm(q))
        difference=norm(p-q)
        mag=(np.sqrt(norm(p))-np.sqrt(norm(q)))**2
        spatial=2*np.sqrt(norm(p)*norm(q))*(1-corr)
        np.testing.assert_allclose(difference,mag+spatial,rtol=1e-9,atol=1e-14*norm(q))
        rows.append(dict(band=name,power_ratio=power,correlation=corr,
                         ref_share=norm(q)/norm(y),relative_rms=np.sqrt(difference/norm(q)),
                         error_share=difference/total,amplitude_share=mag/total,
                         spatial_share=spatial/total,overall_relative_rms=np.sqrt(total/norm(y))))
    np.testing.assert_allclose(sum(r['error_share'] for r in rows),1.,atol=1e-9,rtol=0)
    return rows

def measure():
    other=kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
    refs={code:[field(x) for x in reference(path,code)] for code,path in [('athenak',ref),('ramses',other)]}
    for i in range(1,31):
        for r in stats(refs['ramses'][i],refs['athenak'][i]):
            yield dict(case='ramses',N=4096,time=i/10,reference='athenak',**r)
    for label,n,history in histories():
        for i,u in history.items():
            if i==0:continue
            a=field(u)
            for code,frames in refs.items():
                for r in stats(a,frames[i]):
                    yield dict(case=label,N=n,time=i/10,reference=code,**r)

if __name__=='__main__':
    rows=list(measure())
    with (kh.ROOT/'docs/mhdale-kh-bands.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        if r['time']==3 and r['case'] in ('original','ramses','prototype-2','screen-distortion') and r['reference']=='athenak':
            print(r['case'],r['N'],r['band'],*(round(float(r[key]),4) for key in ('power_ratio','correlation','error_share','spatial_share','overall_relative_rms')))
