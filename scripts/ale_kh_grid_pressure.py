"""Ten-step KH viscosity comparison at fixed physical and grid-relative wavelengths."""
import csv
import numpy as np
from ale_kh_sparse import candidates, reference, ref, kh, v, errors, sample
from ale_kh_partial import native, base, name
from ale_kh_pressure import pressure
from ale_kh_growth import modes
from ale_validation_progress import path, score

other=kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'

def sources(n):
    runs={label:d for code,label,d in candidates(n) if code=='mhdale'
          and label in ('archive-original','control-original','control-off')}
    if n==256:
        d=path('kh_uniform',256,'control')/name
        if (d/'run.toml').exists() and v.load(d/'run.toml').get('postprocessed'):
            assert score('kh_uniform',256,'control')['status']=='ok'
            runs['control-original']=d
            del runs['archive-original']
    return runs

def frames(d,n,label):
    m=v.load(d/'run.toml')
    checks,_=v.inspect(d.parent,'kh_uniform',n)
    assert len(m['frames'])==31 and checks['divB']<1e-8 and min(checks['pmin'],checks['rhomin'])>0
    states={i:v.state(d/f['file'],n) for i,f in enumerate(m['frames']) if 'file' in f}
    assert set(sample)<=states.keys()
    if n==256 and label!='archive-original':
        off=label=='control-off'
        src=d.parent if off else base/d.parent.relative_to(kh.RESULTS)
        if (src/name/'output/abel_frame_029.bin').exists():
            assert v.load(src/'environment.toml')==v.load(d.parent/'environment.toml')
            for i,u in enumerate(native(src,n,29,int(not off))):
                if i in states:np.testing.assert_array_equal(u,states[i])
                states[i]=u
    with (d/'diagnostics.csv').open() as f:diag=list(csv.DictReader(f))
    for i,u in states.items():
        assert abs(m['frames'][i]['time']-i/10)<1e-9 and abs(float(diag[i]['time'])-i/10)<1e-9
        np.testing.assert_allclose([u[...,0].mean(),u[...,4].mean(),.5*np.sum(u[...,5:8]**2,axis=-1).mean()],
                                   [float(diag[i][k]) for k in ('mass','energy','magnetic')],rtol=2e-6)
    return states,dict(steps=m['steps'],seconds=checks['seconds'],drift_pct=v.budget(d.parent,3)['drift_pct'])

def compare(n):
    data={label:frames(d,n,label) for label,d in sources(n).items()}
    k=n*np.fft.fftfreq(n)
    radius=np.hypot(k[:,None],k[None,:])
    masks={'grid':radius>n/4,'fixed':(radius>16)&(radius<=32)}
    first=next(iter(data.values()))[0][0]
    for code,d in [('athenak',ref),('ramses',other)]:
        targets=reference(d,code,n,range(31))
        for label,(fields,cost) in data.items():
            np.testing.assert_array_equal(fields[0],first)
            for i,u in sorted(fields.items()):
                if not i:continue
                b=targets[i]
                dp=pressure(u)-pressure(b)
                spec=abs(np.fft.fft2(dp,norm='forward'))**2
                np.testing.assert_allclose(spec.sum(),np.mean(dp**2),rtol=1e-10,atol=1e-24)
                growth=modes(u)[0]/modes(first)[0]*modes(targets[0])[0]/modes(b)[0]
                yield dict(N=n,case=label,reference=code,time=i/10,growth=growth,**errors(u,b),
                           pressure_ms=spec.sum(),**{key+'_ms':spec[mask].sum() for key,mask in masks.items()},**cost)

if __name__=='__main__':
    rows=[r for n in (64,128,256) for r in compare(n)]
    with (kh.ROOT/'docs/mhdale-kh-grid-pressure.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for n,case,code in sorted({(r['N'],r['case'],r['reference']) for r in rows}):
        a=[r for r in rows if (r['N'],r['case'],r['reference'])==(n,case,code) and round(10*r['time']) in sample]
        assert len(a)==5
        print(n,case,code,*(float('%.5g'%np.sqrt(np.mean([r[k+'_ms'] for r in a]))) for k in ('pressure','grid','fixed')))
