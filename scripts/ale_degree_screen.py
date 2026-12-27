"""Check native transfer extrema for the three archived MHD-ALE degree trials."""
import csv
import math
from pathlib import Path
import re
import tomllib

root=Path(__file__).resolve().parents[1]
def screen(d):
    m=tomllib.loads((d/'run.toml').read_text())
    assert m['status']=='complete' and m['timing_valid'] and m['seed']==42 and m['remaps']>0
    with (d/'diagnostics.csv').open() as f: samples=list(csv.DictReader(f))
    assert len(samples)==len(m['frames']) and all(x['finite']=='true' for x in samples)
    with (d/'mhdale.log').open(errors='replace') as f:
        records=re.findall(r'^(Before|After) remap: (e|rho) min: ([^,]+),',f.read(),re.M)
    extrema={}
    for key in ('rho','e'):
        values=[(stage,float(x)) for stage,k,x in records if k==key]
        assert [stage for stage,_ in values]==['Before','After']*m['remaps'],d
        assert all(math.isfinite(x) for _,x in values)
        extrema[key+'_min']=min(x for _,x in values)
        extrema[key+'_bad']=sum(x<=0 for _,x in values)
    ok=min(float(x[k]) for x in samples for k in ('pressure_min','rho_min'))>0
    return dict(sampled_pass=ok,**extrema,remaps=m['remaps'],
                eligible=ok and extrema['rho_min']>0 and extrema['e_min']>0
                and m['sampling_empty_cells_max']==0 and m['native_divergence_error_max']<1e-8)

if __name__=='__main__':
    rows=[]
    with (root/'docs/mhdale-tuning.csv').open() as f:
        for r in csv.DictReader(f):
            for variant in ('ale','ale_l2','ale_l2_q4'):
                test,n=r['test'],r['N']
                base=root/('sweep_results' if variant=='ale' else 'mhdale_l2_results')
                d=base/f'{test}-mhdale-{variant}-run-N{n}-s42/data/mhdale_{variant}_r1'
                m=tomllib.loads((d/'run.toml').read_text())
                assert m['test']==test and m['N']==int(n) and m['wall_seconds']==float(r[variant+'_seconds'])
                row=dict(test=test,N=n,variant=variant,**screen(d))
                rows.append(row)
                if not row['eligible']:print(test,n,variant,row['e_min'])
    with (root/'docs/mhdale-degree-screen.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
