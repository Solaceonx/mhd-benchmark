"""Compare stock OT time integration against both references, with matched remaps."""
import csv
import sys
import numpy as np
from ale_ot_history import kh,v,frames,references,errors,test,path,labels,score
from ale_integrator_results import root,settings,verify
from ale_admissibility import inspect
import ot_cfl

def cases(n):
    if n==64:
        with (root/'measurements.csv').open() as f:
            rows=[r for r in csv.DictReader(f) if r['test']==test]
        assert len(rows)==2*len(settings) and all(verify(r)['passes'] for r in rows)
        for key in settings:
            yield 'control',key,root/'block-0'/key/v.folder(test,n)
    else:
        ot_cfl.here=kh.RESULTS/'mhd-ale-otcfl'
        ot_cfl.base=v.HERE
        for label in labels:
            d=ot_cfl.here/label/'data'
            if not (d/'mhdale_ale_l2_r1/run.toml').exists():continue
            ot_cfl.check(label)
            assert score(test,n,label)['status']=='ok'
            yield label,'baseline',path(test,n,label)
            yield label,'cfl7',d


def study(n):
    target={code:frames(d,n) for code,d in references.items()}
    controls={}
    for mode,setting,data in cases(n):
        d=data/'mhdale_ale_l2_r1'
        audit=inspect(d)
        assert not any(audit[k] for k in ['before_bad','after_bad','sampled_bad'])
        m=v.load(d/'run.toml')
        with (d/'output/magnetic_audit.csv').open() as f:
            field=np.array([[float(r[k]) for k in ('mean_Bx','mean_By','mean_Bz')] for r in csv.DictReader(f)])
        assert np.linalg.norm(field-field[0],axis=1).max()<1e-10
        assert len(m['frames'])==21 and all(abs(f['time']-i/40)<1e-10 for i,f in enumerate(m['frames']))
        states=[v.state(d/f['file'],n) for f in m['frames'][1:]]
        for code,ref in target.items():
            history=[errors(a,b) for a,b in zip(states,ref[1:],strict=True)]
            for field in history[0]:
                e=np.array([x[field] for x in history])
                key=(mode,code,field)
                if setting=='baseline':controls[key]=e
                base=controls[key]
                yield dict(N=n,mode=mode,setting=setting,reference=code,field=field,
                           wins=(e<base).sum(),mean=e.mean(),mean_ratio=e.mean()/base.mean(),
                           final=e[-1],final_ratio=e[-1]/base[-1],
                           drift_pct=audit['energy_drift_pct'],steps=m['steps'],rejected=m['repeated_steps'],
                           remaps=m['remaps'])


if __name__=='__main__':
    rows=[r for n in (64,128) for r in study(n)]
    with (kh.ROOT/'docs/mhdale-ot-cfl.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for r in rows:
        if r['setting']=='cfl7':print(*list(r.values())[:6],round(r['mean_ratio'],6))
