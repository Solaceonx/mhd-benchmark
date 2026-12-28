"""Check the time-step sensitivity claim with and without imputed cost changes."""
import json
from statistics import median
from collections import Counter
import build_benchmark as bb
import sweep_data as sd
from manuscript_numbers import ranked_ok
from paper_common import PAPER_SETUPS
from work_precision import runs_of

def run():
    rows=json.loads(bb.DATA.read_text())
    tests,methods,_=bb.setups(rows,PAPER_SETUPS)
    variants={sd.REFEREE2_BASE[m][0]:m for m in sd.COURANT_OWN}
    attempts={t:{r['method'] for r in runs_of(t).values()} for t in tests}
    ratios=[]
    for t in tests:
        curves=rows[t]['methods']
        for base,alt in variants.items():
            if alt=='castro_plm_ship' or base not in curves or alt not in curves:continue
            errors={n:e for n,e,_ in curves[base]['points']}
            ratios.extend(e/errors[n] for n,e,_ in curves[alt]['points'] if e and errors.get(n))
    print('Endpoint error within 10%',sum(abs(x-1)<=0.1 for x in ratios),'of',len(ratios))
    for policy in ('original','measured','scaled'):
        cells={}
        missing=Counter()
        for t in tests:
            curves=rows[t]['methods']
            for m in methods:
                alt=variants.get(m)
                use=policy!='original' and alt in attempts[t]
                if m not in curves and not (use and alt in curves):continue
                cost=curves.get(alt if use else m,{}).get('cost')
                if cost and alt and not use and policy!='original':
                    missing[t]+=1
                    if policy=='scaled':
                        courant=float(sd.REFEREE2_BASE[alt][1].split('Courant ')[1].split()[0])
                        cost*=0.3/courant
                cells[t,m]=cost
        fastest={t:min(c for (k,_),c in cells.items() if k==t and c) for t in tests}
        ranking=[]
        for m in methods:
            costs=[cells[t,m]/fastest[t] for t in tests if cells.get((t,m))]
            if ranked_ok(len(costs),sum((t,m) in cells for t in tests)):
                ranking.append((median(costs),m))
        print(policy,missing,sorted(ranking)[:3])
if __name__=='__main__':run()
