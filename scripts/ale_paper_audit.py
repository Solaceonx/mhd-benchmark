"""Check the actual paper runs, keeping the later L2 campaign separate."""
from pathlib import Path
import csv,math,re,tomllib
ROOT=Path(__file__).resolve().parents[1]

def audit(group,d):
    m=tomllib.loads((d/'run.toml').read_text())
    n=m.get('remaps')
    row=dict(group=group,test=m['test'],N=m['N'],variant=d.name[:-3],status=m['status'],remaps=n)
    found={}
    log=d/'mhdale.log'
    if log.is_file():
        for line in log.open(errors='replace'):
            a=re.match(r'^(Before|After) remap: (e|rho) min: ([^,]+),',line)
            if a:found.setdefault(a[1].lower()+'_'+a[2],[]).append(float(a[3]))
    diag=d/'diagnostics.csv'
    samples=list(csv.DictReader(diag.open())) if diag.exists() else []
    complete=log.exists() and n is not None
    for key in ('before_e','after_e','before_rho','after_rho'):
        vals=found.get(key,[])
        complete &= len(vals)==n
        row[key]=min(vals,default='')
        if not all(map(math.isfinite,vals)):row[key]=float('nan')
    row['sample_min_p']=min((float(s['pressure_min']) for s in samples),default='')
    row['sample_bad']=sum(s['finite']!='true' or not (float(s['pressure_min'])>0 and float(s['rho_min'])>0) for s in samples)
    row['native_checked']=complete
    bad=row['sample_bad'] or any(not x>0 for values in found.values() for x in values)
    row['decision']=('incomplete' if m['status']!='complete' else 'exclude' if bad else
                     'checked' if complete and samples and len(samples)==len(m['frames']) else 'unverified')
    row['path']=str(d.relative_to(ROOT))
    return row

def report():
    for group,root in [('baseline','sweep_results'),('projection','mhdale_l2_results'),('added','newcodes_results/mhd-results-moretests')]:
        for path in sorted((ROOT/root).glob('*-mhdale-*-run-N*-s42/data/mhdale_*_r1/run.toml')):
            yield audit(group,path.parent)

if __name__=='__main__':
    from collections import Counter
    rows=list(report())
    print(Counter((r['group'],r['decision']) for r in rows))
    for k in sorted({(r['group'],r['test'],r['variant']) for r in rows if r['decision']=='exclude'}):
        print(*k,sorted(r['N'] for r in rows if (r['group'],r['test'],r['variant'])==k and r['decision']=='exclude'))
    with (ROOT/'docs/mhdale-paper-audit.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

from functools import lru_cache

@lru_cache(None)
def decisions():
    with (ROOT/'docs/mhdale-paper-audit.csv').open() as f:
        return {(r['group'],r['test'],int(r['N']),r['variant']):r['decision'] for r in csv.DictReader(f)}

def eligible(group,test,n,variant='ale'):
    return decisions().get((group,test,n,'mhdale_'+variant))=='checked'
