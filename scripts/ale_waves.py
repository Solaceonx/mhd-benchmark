"""Recompute the wave diagnostics from the archived runs and any completed pilots."""
from pathlib import Path
import csv
import sys
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'sherlock_mhdale/waves'),str(root/'sherlock_mhdale')]
import pilot
from measure import evaluate,period,v
from ale_admissibility import inspect

def block(test,n):
    name=f'{test}-{n}'
    if n==256:return root/'newcodes_results/mhd-ale-wave-fine'/name
    retry=root/'newcodes_results/mhd-ale-wave-retry'/name
    if (retry/'wave.csv').exists():
        return retry
    return root/'newcodes_results/mhd-ale-waves'/name

def write(name,rows):
    with (root/f'docs/mhdale-{name}.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader()
        w.writerows(rows)

if __name__=='__main__':
    stats,history,native=[],[],[]
    for test in [*period,'toth']:
        for n in (32,64,128,256,512):
            data=root/'newcodes_results/mhd-results-moretests'/v.folder(test,n)
            native.append(inspect(data/'mhdale_ale_l2_r1'))
            if test=='toth':continue
            row,frames=evaluate(data,test,n,'archive')
            stats.append(row)
            history.extend(frames)
            print(test,n,*(round(float(row[k]),6) for k in ('amplitude_loss_pct','phase_change_deg','fluctuation_L1','fundamental_fraction')))
            base=block(test,n)
            if (base/'wave.csv').exists():
                with (base/'wave.csv').open() as f:
                    cases=[r['case'] for r in csv.DictReader(f)]
                assert len(set(cases))==len(cases)
                for label in cases:
                    row,frames=pilot.verify(base,test,n,label,data)
                    stats.append(row)
                    history.extend(frames)
    write('moretests-physical',native)
    write('wave-summary',stats)
    write('wave-history',history)
