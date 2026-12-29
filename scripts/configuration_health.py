"""Check output-state minima and integral changes on every timed accuracy point."""
import csv,json,math
from pathlib import Path
import added_tests as added
from paper_common import PAPER_SETUPS
ROOT=Path(__file__).resolve().parents[1]
analysis=ROOT/'progress/media/analysis'
def audit():
    who={m:(c,v) for c,v,m in added.setups()}
    for test,x in json.loads((analysis/'work_precision.json').read_text()).items():
        if test not in added.TESTS:
            with (analysis/test/'runs.csv').open() as f:
                paths={(r['method'],int(r['N'])):ROOT/r['source'] for r in csv.DictReader(f) if r['seed']=='42'}
        for m in PAPER_SETUPS:
            for n,err,cost in x['methods'].get(m,{}).get('points',[]):
                d=added.record(*who[m],test,n)[0] if test in added.TESTS else paths[m,n]
                with (d/'diagnostics.csv').open() as f:
                    rows=list(csv.DictReader(f))
                assert len(rows)>1
                def vals(k):
                    a=[float(r[k]) for r in rows]
                    assert all(map(math.isfinite,a)),(d,k)
                    return a
                e=vals('energy');mass=vals('mass')
                assert all(r['finite']=='true' for r in rows),d
                yield dict(test=test,method=m,N=n,outputs=len(rows),t=vals('time')[-1],rho_min=min(vals('rho_min')),
                    pressure_min=min(vals('pressure_min')),peak_mass_change=max(abs(v/mass[0]-1) for v in mass),
                    peak_energy_change=max(abs(v/e[0]-1) for v in e),final_energy_change=e[-1]/e[0]-1,
                    endpoint_error=err,modeled_seconds=cost)
if __name__=='__main__':
    rows=list(audit())
    with (ROOT/'docs/configuration-health.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
    from collections import Counter
    print(len(rows),Counter((r['test'],r['method']) for r in rows if min(r['rho_min'],r['pressure_min'])<=0))

def sensitivity(rows):
    from work_precision import at_error
    from manuscript_numbers import ranked_ok
    from statistics import median
    import build_benchmark as bb
    by={(r['test'],r['method'],r['N']):r for r in rows}
    assert len(by)==len(rows)
    data=json.loads(bb.DATA.read_text())
    tests,methods,fast=bb.setups(data,PAPER_SETUPS)
    for policy in ['published','omit_blast','positive','positive_energy']:
        ratios={m:[] for m in methods}
        coverage={m:0 for m in methods}
        for t in tests:
            curves=data[t]['methods']
            def ok(m,n):
                r=by[t,m,n]
                if policy=='omit_blast':return t!='blast_2d_b50'
                return policy=='published' or (min(r['pressure_min'],r['rho_min'])>0 and
                       (policy=='positive' or r['peak_energy_change']<=.01))
            if not ok('athenak_matched',256):
                print(policy,'skip target',t)
                continue
            hits={}
            for m in methods:
                if m not in curves:continue
                points=[dict(N=n,error=e,cost=c) for n,e,c in curves[m]['points'] if ok(m,n)]
                if not points:continue
                coverage[m]+=1
                hit=at_error(dict(points=points),data[t]['eps'])
                if hit:hits[m]=hit[1]
            best=min(hits.values())
            for m,cost in hits.items():ratios[m].append(cost/best)
        ranked=sorted((median(a),m) for m,a in ratios.items() if ranked_ok(len(a),coverage[m]))
        print(policy,len(ranked),ranked[:4])
        for m,a in ratios.items():
            if policy=='published':
                baseline=bb.time_ratio(data,tests,fast,m)
                assert (median(a) if a else None,len(a),coverage[m])==baseline[:3],(m,baseline)
            yield dict(policy=policy,method=m,curves=coverage[m],hits=len(a),median=median(a) if a else None,
                       rank=1+ranked.index((median(a),m)) if ranked_ok(len(a),coverage[m]) else None)

if __name__=='__main__':
    results=list(sensitivity(rows))
    with (ROOT/'docs/configuration-sensitivity.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(results[0]),lineterminator='\n')
        w.writeheader();w.writerows(results)
