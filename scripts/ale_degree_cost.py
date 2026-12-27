"""Cost sensitivity for the two projected MHD-ALE degree pairs on their shared error range."""
import csv
import math
from pathlib import Path
import shlex
import tomllib
from work_precision import at_error
from ale_degree_screen import screen
ROOT=Path(__file__).resolve().parents[1]
MODES=('ale_l2','ale_l2_q4')

def read_points():
    curves={}
    with (ROOT/'docs/mhdale-tuning.csv').open() as f:
        for r in csv.DictReader(f):
            n,test=int(r['N']),r['test']
            for variant,order in zip(MODES,[2,4]):
                d=ROOT/f'mhdale_l2_results/{test}-mhdale-{variant}-run-N{n}-s42/data/mhdale_{variant}_r1'
                meta=tomllib.loads((d/'run.toml').read_text())
                cmd=shlex.split((d/'command.txt').read_text())
                assert cmd[:2]==['srun','-n'] and int(cmd[cmd.index('-ok')+1])==order
                assert meta['test']==test and meta['N']==n and meta['status']=='complete' and meta['timing_valid']
                assert meta['wall_seconds']==float(r[variant+'_seconds']) and meta['seed']==42
                assert meta['sampling_empty_cells_max']==0 and meta['native_divergence_error_max']<1e-8
                with (d/'diagnostics.csv').open() as f2:samples=list(csv.DictReader(f2))
                assert len(samples)==len(meta['frames']) and all(x['finite']=='true' for x in samples)
                good=screen(d)['eligible']
                curves.setdefault(test,{}).setdefault(variant,[]).append(
                    dict(N=n,cost=int(cmd[2])*meta['wall_seconds'],error=float(r[variant+'_error']),good=good))
    return curves

def compare(curves):
    rows=[]
    for test,pair in curves.items():
        a,b=[sorted(pair[m],key=lambda p:p['N']) for m in MODES]
        assert [p['N'] for p in a]==[p['N'] for p in b]
        if not all(p['good'] for p in a+b):
            print(test,'excluded for nonpositive states')
            continue
        # Cost curves are piecewise power laws, so extrema of the cost ratio
        # occur at the union of the breakpoints on the common interval.
        for ps in (a,b):
            assert all(p['error']>q['error'] and p['cost']<q['cost'] for p,q in zip(ps,ps[1:]))
        low=max(a[-1]['error'],b[-1]['error'])
        high=min(a[0]['error'],b[0]['error'])
        if high<=low:
            print(test,'no common range')
            continue
        mid=math.sqrt(low*high)
        ratios=[]
        for target in sorted({mid}|{p['error'] for p in a+b if low<=p['error']<=high}):
            q2,q4=(at_error(dict(points=ps),target) for ps in (a,b))
            ratio=q4[1]/q2[1]
            ratios.append(ratio)
            rows.append(dict(test=test,field='magnetic' if test=='field_loop_novz' else 'density',
                target=target,midpoint=int(target==mid),N2=q2[0],N4=q4[0],core_s2=q2[1],core_s4=q4[1],ratio4to2=ratio))
        print(test,'Q4/Q2 range %.3g to %.3g'%(min(ratios),max(ratios)))
    return rows

if __name__=='__main__':
    rows=compare(read_points())
    with (ROOT/'docs/mhdale-degree-cost.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
