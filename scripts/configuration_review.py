"""Summarize existing curves, keeping uncovered tests separate from misses."""
import csv,json,math,statistics
from pathlib import Path
from paper_common import PAPER_SETUPS
root=Path(__file__).resolve().parents[1]
def summarize():
    data=json.loads((root/'progress/media/analysis/work_precision.json').read_text())
    assert len(data)==17
    for m in PAPER_SETUPS:
        if m=='mhdale_ale':continue
        costs=[]; rises=[]; errors=[]; slopes=[]; misses=[]; absent=[]
        for t,x in data.items():
            b=x['methods'].get(m)
            if not b or not b['points']:
                absent.append(t);continue
            points=sorted(b['points'])
            if b['cost']:
                costs.append(b['cost']/min(y['cost'] for k,y in x['methods'].items() if k in PAPER_SETUPS and y['cost']))
            else:misses.append(t)
            if len(points)>1 and points[-1][1]>1.1*points[-2][1]:rises.append(t)
            if t in ('entropy','alfven','alfven_oblique') and len(points)>1:
                (n,a,_),(p,c,_)=points[-2:]
                if min(a,c)>0:slopes.append(math.log(a/c)/math.log(p/n))
            for n,e,_ in points:
                if n==256:errors.append((e/x['eps'],t))
        assert len(costs)+len(misses)+len(absent)==17
        worst,problem=max(errors,default=(None,''))
        yield dict(method=m,curves=17-len(absent),hits=len(costs),median_cost_over_fastest=statistics.median(costs) if costs else None,
                   smooth_median_order=statistics.median(slopes) if slopes else None,worst256_test=problem,worst256_over_target=worst,
                   finest_error_rises_over_10pct=' '.join(rises),unreached=' '.join(misses),no_curve=' '.join(absent))
if __name__=='__main__':
    rows=list(summarize())
    with (root/'docs/configuration-review.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
