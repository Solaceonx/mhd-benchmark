"""Join pre/post-remap minima to native times and screen every saved frame."""
from pathlib import Path
import csv
import math
import re
import tomllib
from mhdale_remap_budget import ROOT,DATA,budget

def inspect(d):
    meta=tomllib.loads((d/'run.toml').read_text())
    env=tomllib.loads((d.parent/'environment.toml').read_text())
    assert meta['status']=='complete' and meta['postprocessed']
    assert env['actual_N']==meta['N'] and env['actual_seed']==meta['seed']==42
    audit=d/'output/magnetic_audit.csv'
    report=budget(audit,meta)
    with audit.open() as f:
        times=[float(r['time']) for r in csv.DictReader(f) if r['phase']=='pre_remap']
    with (d/'diagnostics.csv').open() as f:
        frames=list(csv.DictReader(f))
    assert len(frames)==len(meta['frames']) and all(x['finite']=='true' for x in frames)
    sampled=[float(r['time']) for r in frames if min(float(r['pressure_min']),float(r['rho_min']))<=0]
    low={name:[] for name in ('before_rho','after_rho','before_e','after_e')}
    pattern=re.compile(r'^(Before|After) remap: (e|rho) min: ([^,]+),')
    with (d/'mhdale.log').open(errors='replace') as f:
        for line in f:
            match=pattern.match(line)
            if match:
                stage,field,value=match.groups()
                assert math.isfinite(float(value))
                low[stage.lower()+'_'+field].append(float(value))
    for key,values in low.items():
        if len(values)!=len(times):raise ValueError((d,key,len(values),len(times)))
    pre=[min(e,r)<=0 for e,r in zip(low['before_e'],low['before_rho'])]
    post=[min(e,r)<=0 for e,r in zip(low['after_e'],low['after_rho'])]
    first=next((i for i,(p,q) in enumerate(zip(pre,post)) if p or q),None)
    return dict(test=meta['test'],N=meta['N'],remaps=len(times),sampled_bad=len(sampled),
                sampled_first=sampled[0] if sampled else '',sampled_min=report['sampled_min_pressure'],
                before_bad=sum(pre),after_bad=sum(post),new_at_remap=sum(q and not p for p,q in zip(pre,post)),
                first_native=times[first] if first is not None else '',
                first_e_before=low['before_e'][first] if first is not None else '',
                first_e_after=low['after_e'][first] if first is not None else '',
                first_phase=('before' if pre[first] else 'after') if first is not None else '',
                **{key:min(vals,default='') for key,vals in low.items()},
                energy_drift_pct=100*(report['E_end']/report['E_start']-1),
                remap_drift_pct=100*report['E_remap']/report['E_start'])

if __name__=='__main__':
    folders=sorted((DATA/'mhd-results-mhdale-l2full').glob('*/data/mhdale_ale_l2_r1'))
    assert len(folders)==61
    rows=sorted([inspect(d) for d in folders],key=lambda x:(x['test'],x['N']))
    with (ROOT/'docs/mhdale-admissibility.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(len(rows),'runs',sum(r['remaps'] for r in rows),'remaps')
    for r in rows:
        if r['first_phase'] or r['sampled_bad']:
            print(*(r[k] for k in ('test','N','sampled_bad','first_native','first_phase','before_bad','after_bad','new_at_remap','before_e','after_e')))
