"""Recheck the reversed pseudo-CFL repeats with independent KH references."""
import csv
import json
import sys
import numpy as np
from ale_kh_grid_pressure import kh, v, other, ref, reference, errors
sys.path.insert(0,str(kh.ROOT/'sherlock_mhdale/shear'))
import remap_cost as pilot

def measure(n=64):
    pilot.here=kh.RESULTS/('mhd-ale-rcfl' if n==64 else 'mhd-ale-rcfl128')
    targets={code:reference(path,code,n,range(31)) for code,path in [('athenak',ref),('ramses',other)]}
    for i in range(len(pilot.levels(n))):
        row=pilot.evaluate(i,n)
        saved=json.loads((pilot.here/f'{i}.json').read_text())
        assert row.keys()==saved.keys()
        for k,x in row.items():
            if isinstance(x,str):assert x==saved[k]
            else:np.testing.assert_allclose(x,saved[k],rtol=1e-10,atol=1e-15)
        run=pilot.here/str(i)/'data/mhdale_ale_l2_r1'
        states=[v.state(run/f'state_{j:03d}.bin',n) for j in range(1,31)]
        for code,fields in targets.items():
            hist=[errors(a,b) for a,b in zip(states,fields[1:],strict=True)]
            for k in hist[0]:
                row[code+'_mean_'+k]=np.mean([x[k] for x in hist])
                row[code+'_final_'+k]=hist[-1][k]
        yield row

if __name__=='__main__':
    n=int(sys.argv[1]) if len(sys.argv)>1 else 64
    rows=list(measure(n))
    suffix='' if n==64 else '-128'
    with (kh.ROOT/f'docs/mhdale-kh-remap-cost{suffix}.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(*(r[k] for k in ('pseudo_cfl','seconds','substeps','drift_pct','mean_magnetic_L1','magnetic_L1')))
