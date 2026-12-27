"""Audit an Eulerian strip of the localized KH problem using the induction equation."""
import csv
import numpy as np
from ale_validation_progress import path, labels, score, kh, v
from ale_screen_accuracy import restrict
from ale_admissibility import inspect
test='kh_localized'
ref=kh.ROOT/'sweep_results/kh_localized-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
m=v.load(ref/'run.toml')
assert m['status']=='complete' and m['N']==4096 and len(m['frames'])==31
mean=.01*2*.0945

def strip(a,width=.1):
    n=len(a)
    j=np.flatnonzero(abs((np.arange(n)+.5)/n-.75)<width)
    l,r=j[0],j[-1]+1
    rho,mx,my,bx,by=[a[...,i] for i in (0,1,2,5,6)]
    b2=bx[:,j]**2+by[:,j]**2
    # d/dt integral Bx = integral (vx By - vy Bx) at top minus bottom.
    emf=((mx*by-my*bx)/rho).mean(axis=0)
    def edge(i):return .5*(emf[i-1]+emf[i])
    def fourth(i):return (7*edge(i)-.5*(emf[i-2]+emf[i+1]))/6
    return dict(rows=len(j),Brms=np.sqrt(b2.mean()),Bmax=np.sqrt(b2.max()),
                signed=bx[:,j].sum()/(n*n*mean),absolute=abs(bx[:,j]).sum()/(n*n*mean),
                mean_error=abs(bx.mean()/mean-1),
                rate=(edge(r)-edge(l))/mean,rate4=(fourth(r)-fourth(l))/mean)

def history(case,n,fields,diagnostics=None):
    rows=[]
    for i,a in enumerate(fields):
        row=dict(case=case,N=n,time=i/10,**strip(a))
        if diagnostics:
            d=diagnostics[i]
            np.testing.assert_allclose([row['Brms'],row['Bmax']],[float(d['leak_band_brms']),float(d['leak_band_bmax'])],rtol=1e-6)
        rows.append(row)
    assert len(rows)==31
    for i,row in enumerate(rows):
        row['change']=row['signed']-rows[0]['signed']
        for rate,k in [('rate','boundary'),('rate4','boundary4')]:
            row[k]=rows[i-1][k]+.05*(row[rate]+rows[i-1][rate]) if i else 0.
        row['residual']=row['change']-row['boundary']
        if i%2==0:
            row['coarse']=rows[i-2]['coarse']+.1*(row['rate']+rows[i-2]['rate']) if i else 0.
    return rows

def evaluate(d,n,case):
    meta=v.load(d/'run.toml')
    assert meta['N']==n and meta['test']==test and meta['status']=='complete' and meta['postprocessed']
    with (d/'diagnostics.csv').open() as f:diag=list(csv.DictReader(f))
    assert len(diag)==len(meta['frames'])==31
    for i,(f,r) in enumerate(zip(meta['frames'],diag)):
        assert abs(f['time']-i/10)<1e-10 and abs(float(r['time'])-i/10)<1e-10
    fields=[v.state(d/f['file'],n) for f in meta['frames']]
    return history(case,n,fields,diag)

def main():
    allrows=[]
    for n in (64,128):
        assert all(abs(f['time']-i/10)<1e-10 for i,f in enumerate(m['frames']))
        a=[restrict(v.state(ref/f['restricted']['128'],128),n) for f in m['frames']]
        allrows.extend(history('AthenaK4096',n,a))
        for label in labels:
            d=path(test,n,label)/'mhdale_ale_l2_r1'
            if not (d/'run.toml').exists() or not v.load(d/'run.toml').get('postprocessed'):continue
            assert score(test,n,label)['status']=='ok'
            allrows.extend(evaluate(d,n,label))
        if n==128:
            d=kh.RESULTS/'mhd-results-mhdale-l2full'/v.folder(test,n)/'mhdale_ale_l2_r1'
            assert not inspect(d)['first_phase']
            allrows.extend(evaluate(d,n,'archive'))
    with (kh.ROOT/'docs/mhdale-localized-flux.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(allrows[0]))
        w.writeheader()
        w.writerows(allrows)
    for r in allrows:
        if r['time'] in (1.,2.,3.):
            print(r['case'],r['N'],r['time'],*(round(100*r[k],5) for k in ('change','boundary','boundary4','coarse','absolute','mean_error')),round(r['Brms'],7))

if __name__=='__main__':main()
