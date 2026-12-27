"""Join historical native pre/post-transfer extrema to the first bad saved pressure."""
import csv
from pathlib import Path
import re
root=Path(__file__).resolve().parents[2]
logs=root/'newcodes_results/ale-shock-audit'
production=root/'newcodes_results/mhd-results-mhdale-l2full'
rows=[]
for b in (0,50,100):
    case=f'blast_2d_b{b}-mhdale-ale_l2-run-N128-s42/data/mhdale_ale_l2_r1'
    with (production/case/'diagnostics.csv').open() as f:
        frames=list(csv.DictReader(f))
    with (production/case/'output/magnetic_audit.csv').open() as f:
        times=[float(r['time']) for r in csv.DictReader(f) if r['phase']=='pre_remap']
    log=(logs/case/'mhdale.log').read_text()
    extrema={}
    for stage in ('Before','After'):
        for field in ('e','rho'):
            values=re.findall(fr'^{stage} remap: {field} min: (\S+),',log,re.M)
            assert len(values)==len(times)>0
            extrema[f'{field}_{stage.lower()}']=float(values[0])
    assert float(frames[0]['pressure_min'])>0
    rows.append(dict(blast=b,N=128,remaps=len(times),first_remap_time=times[0],**extrema,
                     initial_pressure_min=float(frames[0]['pressure_min']),
                     first_negative_output=next(float(r['time']) for r in frames if float(r['pressure_min'])<=0),
                     sampled_min=min(float(r['pressure_min']) for r in frames)))
with (root/'docs/mhdale-blast-audit.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
