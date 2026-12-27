"""Matched density accuracy over the common measured entropy error interval."""
import csv
from itertools import combinations
from math import log, sqrt
from ale_entropy_check import root,check

def estimates(rows,field):
    cases={(r['degree'],r['cadence']) for r in rows}
    points={(r['degree'],r['cadence'],r['N']):r for r in rows}
    assert len(points)==len(rows)==8
    for a,b in combinations(sorted(cases),2):
        low=max(points[*k,128][field] for k in (a,b))
        high=min(points[*k,64][field] for k in (a,b))
        if low>=high:continue
        for target in (low,sqrt(low*high),high):
            def cost(k):
                p,q=points[*k,64],points[*k,128]
                assert p[field]>q[field]>0
                f=log(target/p[field])/log(q[field]/p[field])
                assert 0<=f<=1
                x,y=[[r[t] for t in ('seconds_1','seconds_2')] for r in (p,q)]
                assert min(y)>max(x)>0
                def interpolate(func):
                    return func(x)**(1-f)*func(y)**f
                return [interpolate(func) for func in (min,lambda z:sum(z)/2,max)]
            x,y=cost(a),cost(b)
            yield dict(metric=field,target=target,first=f'{a[0]}-{a[1]}',second=f'{b[0]}-{b[1]}',
                       seconds_first=x[1],seconds_second=y[1],ratio_second_first=y[1]/x[1],
                       fastest_over_slowest=y[0]/x[2],slowest_over_fastest=y[2]/x[0])

if __name__=='__main__':
    rows=check(64)+check(128)
    out=[]
    for metric in ('mean_L1','worst_L1','final_L1'):
        data=list(estimates(rows,metric))
        out.extend(data)
        for i in range(0,len(data),3):
            group=data[i:i+3]
            a=group[0]
            if a['second']=='4-adaptive' or a['first']=='4-adaptive':
                print(metric,a['first'],a['second'],*(round(float(x),5) for x in (
                    a['target'],group[2]['target'],min(r['fastest_over_slowest'] for r in group),
                    max(r['slowest_over_fastest'] for r in group))))
    with (root/'docs/mhdale-entropy-cost.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
