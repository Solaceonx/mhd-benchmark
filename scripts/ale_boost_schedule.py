"""Galilean differences and absolute errors at matched KH outputs, per transfer schedule."""
import csv
import numpy as np
from ale_validation_progress import kh,v,path,score,labels
from ale_kh_references import reference,ref
from ale_kh_growth import restrict
from ale_boost_check import corrected,read_run
from ale_ot_history import errors


def series(n,label,refs):
    test='kh_boosted'
    name='mhdale_ale_l2_r1'
    d=path(test,n,label)/name
    if not (d/'run.toml').is_file():return
    u=path('kh_uniform',n,label)/name
    assert score(test,n,label)['status']==score('kh_uniform',n,label)['status']=='ok'
    if n==128 and label=='control':
        archive=read_run(test,n)[0]
        for f in ('state_000.bin','state_030.bin','diagnostics.csv','run.toml'):
            assert (archive/f).read_bytes()==(d/f).read_bytes()
        d=archive
    a,b=[v.load(f/'run.toml') for f in (u,d)]
    assert len(a['frames'])==len(b['frames'])==31
    for i,(x,y) in enumerate(zip(a['frames'],b['frames'],strict=True)):
        # Boost 10 translates an integer number of box widths at each output.
        assert abs(x['time']*10-i)<1e-10 and abs(y['time']*10-i)<1e-10
        original=v.state(u/x['file'],n)
        boosted=corrected(v.state(d/y['file'],n))
        pair=errors(boosted,original)
        ratio=np.sum(boosted[...,5:8]**2)/np.sum(original[...,5:8]**2)
        for code,states in refs.items():
            target=restrict(states[i],n)
            ea,eb=errors(original,target),errors(boosted,target)
            for k in pair:
                yield dict(N=n,case=label,reference=code,time=i/10,field=k,paired=pair[k],
                           original=ea[k],boosted=eb[k],magnetic_energy_ratio=ratio)


if __name__=='__main__':
    other=kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
    refs={code:reference(folder,code) for code,folder in [('athenak',ref),('ramses',other)]}
    rows=[]
    for n in (64,128):
        for label in labels:
            block=list(series(n,label,refs))
            if not block:continue
            rows.extend(block)
            selected=[r for r in block if r['field']=='magnetic_L1' and r['reference']=='athenak' and r['time']>0]
            print(n,label,*(round(np.mean([x[k] for x in selected]),6) for k in ('original','boosted','paired')),
                  round(selected[-1]['paired'],6),round(selected[-1]['magnetic_energy_ratio'],6))
    with (kh.ROOT/'docs/mhdale-boost-schedule.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
