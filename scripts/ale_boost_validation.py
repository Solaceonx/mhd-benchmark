"""Test frame consistency separately from agreement with two fine KH solutions."""
import csv
import numpy as np
from ale_kh_sparse import reference, sample, errors, ref
from ale_validation_progress import kh, labels, v, path, score
from ale_boost_check import corrected, energy

def states(test,n,label):
    data=path(test,n,label)
    d=data/'mhdale_ale_l2_r1'
    checked=score(test,n,label)
    assert checked['status']=='ok', checked
    assert 'viscosity 1, initial state limited L2' in (d/'mhdale.log').read_text()
    if (test,n,label)==('kh_boosted',128,'control'):
        other=kh.RESULTS/'mhd-ale-boost-check'/v.folder(test,n)/d.name
        for name in ('run.toml','state_000.bin','state_030.bin','diagnostics.csv'):
            assert (other/name).read_bytes()==(d/name).read_bytes()
        d=other
    m=v.load(d/'run.toml')
    assert m['seed']==42 and m['gamma']==5/3 and m['settings']['env']=='ABEL_IC=l2'
    with (d/'diagnostics.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==len(m['frames'])==31
    fields=[]
    boost=10 if test=='kh_boosted' else 0
    for i,(row,frame) in enumerate(zip(rows,m['frames'],strict=True)):
        # The x translation is an integer number of periodic domains.
        assert abs(frame['time']*10-i)<1e-9 and abs(float(row['time'])*10-i)<1e-9
        if i not in sample:continue
        a=v.state(d/frame['file'],n)
        if boost:a=corrected(a)
        assert a[...,0].min()>0
        heat=a[...,4]-.5*((a[...,1:4]**2).sum(axis=2)/a[...,0]+(a[...,5:8]**2).sum(axis=2))
        assert heat.min()>0
        np.testing.assert_allclose(a[...,4].mean(),energy(row,boost),rtol=1e-8)
        np.testing.assert_allclose(.5*(a[...,5:8]**2).sum(axis=2).mean(),float(row['magnetic']),rtol=1e-7)
        fields.append(a)
    return fields,checked

def compare(n):
    other=kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
    refs={code:reference(d,code,n) for code,d in [('athenak',ref),('ramses',other)]}
    for label in labels:
        a,unboosted=states('kh_uniform',n,label)
        b,boosted=states('kh_boosted',n,label)
        np.testing.assert_allclose(a[0][...,:8],b[0][...,:8],rtol=0,atol=2e-5)
        for k,x in errors(b[-1],a[-1]).items():
            np.testing.assert_allclose(x,boosted['boost_'+k],rtol=1e-9,atol=1e-14)
        for j,i in enumerate(sample[1:],start=1):
            row=dict(N=n,case=label,time=i/10,magnetic_energy_ratio=(b[j][...,5:8]**2).sum()/(a[j][...,5:8]**2).sum())
            for k,val in errors(b[j],a[j]).items():row['frame_'+k]=val
            for side,u,stats in [('uniform',a,unboosted),('boosted',b,boosted)]:
                row[side+'_remaps']=stats['remaps']
                row[side+'_rest_drift_pct']=100*(u[j][...,4].mean()/u[0][...,4].mean()-1)
                for code,series in refs.items():
                    for k,val in errors(u[j],series[j]).items():
                        row[side+'_'+code+'_'+k]=val
            yield row

def main():
    rows=[r for n in (64,128,256) for r in compare(n)]
    assert len(rows)==45
    with (kh.ROOT/'docs/mhdale-boost-validation.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

if __name__=='__main__':main()
