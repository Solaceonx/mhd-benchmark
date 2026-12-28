"""Matched viscosity and remap settings at common Orszag–Tang times."""
import csv
import numpy as np
from ale_ot_history import references,frames,path,test,kh,v,errors,labels,score
from ale_sensor_refinement import candidates
import ot

base=kh.RESULTS/'mhd-ale-ot-sensor'
name='mhdale_ale_l2_r1'

def pairs(n):
    for label in labels:
        original=path(test,n,label)
        stock=score(test,n,label)
        assert stock['status']=='ok'
        if n==128 and label=='control':
            item,=[(d,r) for level,d,r in candidates(test) if level=='0']
            data,stats=item
        else:
            report=base/f'{n}-{label}.csv'
            if not report.exists():continue
            data=base/'results'/label/v.folder(test,n)
            previous=v.HERE,v.BINARY
            try:stats=ot.check(base,n,label)
            finally:v.HERE,v.BINARY=previous
            with report.open() as f:saved,=csv.DictReader(f)
            for k,x in stats.items():
                if isinstance(x,(str,bool)):assert str(x)==saved[k]
                else:np.testing.assert_allclose(x,float(saved[k]),rtol=1e-9,atol=1e-12)
        assert stats['valid']
        assert (data/name/'state_000.bin').read_bytes()==(original/name/'state_000.bin').read_bytes()
        yield label,[(original/name,stock),(data/name,stats)]

def compare(n):
    targets={k:frames(d,n) for k,d in references.items()}
    for label,group in pairs(n):
        states=[]
        for d,stats in group:
            m=v.load(d/'run.toml')
            assert len(m['frames'])==21 and all(abs(f['time']-i/40)<1e-10 for i,f in enumerate(m['frames']))
            states.append({i:v.state(d/f['file'],n) for i,f in enumerate(m['frames']) if 'file' in f})
        assert states[0].keys()==states[1].keys()
        for code,target in targets.items():
            for stride in ([1,4] if n==128 else [4]):
                idx=list(range(0,21,stride))
                samples=[[errors(state[i],target[i]) for i in idx] for state in states]
                for field in samples[0][0]:
                    a,b=[np.array([r[field] for r in seq]) for seq in samples]
                    def avg(x):return .5*np.mean(x[1:]+x[:-1])
                    stock,switched=[r for d,r in group]
                    yield dict(N=n,case=label,reference=code,field=field,outputs=len(idx),
                               control=avg(a),sensor=avg(b),change_pct=100*(avg(b)/avg(a)-1),
                               wins=int((b[1:]<a[1:]).sum()),final_ratio=b[-1]/a[-1],
                               stock_drift=stock['drift_pct'],sensor_drift=switched['drift_pct'],
                               stock_seconds=stock['seconds'],sensor_seconds=switched['seconds'])

if __name__=='__main__':
    rows=[r for n in (128,256) for r in compare(n)]
    with (kh.ROOT/'docs/mhdale-ot-sensor.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        if r['field']=='magnetic_L1':
            print(r['N'],r['case'],r['reference'],r['outputs'],r['wins'],*[round(r[k],5) for k in ('change_pct','stock_drift','sensor_drift')])
