"""Check both output rules with identical native entropy histories."""
import csv
import sys
from pathlib import Path
import numpy as np

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'sherlock_mhdale/fit'))
from sample import evaluate

def study():
    data=root/'newcodes_results/mhd-ale-sample'
    with (data/'samples.csv').open() as f:
        recorded=list(csv.DictReader(f))
    assert len(recorded)==84
    for n in (64,128):
        for rule in ('midpoint','gauss'):
            rows=evaluate(data,n,rule)
            saved=[r for r in recorded if int(r['N'])==n and r['rule']==rule]
            for r,s in zip(rows,saved,strict=True):
                for key,x in r.items():
                    if key=='rule':assert x==s[key]
                    else:np.testing.assert_allclose(x,float(s[key]),rtol=1e-10,atol=1e-15)
                assert not any(r[k] for k in ('missing','twice','missing_points','extra_points'))
            print(n,rule,*[np.mean([r[k] for r in rows[1:]]) for k in ('error','saved_error')])
            yield from rows

if __name__=='__main__':
    rows=list(study())
    with (root/'docs/mhdale-entropy-output.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
