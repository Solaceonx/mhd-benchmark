"""KH accuracy for existing resource allocations at common output times and grid."""
import csv
import numpy as np
from ale_kh_viscosity import kh,v,ref,reference,restrict,runs
from ale_ot_history import errors

def setups():
    for mode,label,d in runs(128):
        if label=='off':
            yield 'mhdale',mode,128,d/'mhdale_ale_l2_r1'
    for code in ('athenapp','ramses','athenak'):
        for preset in ('best','matched'):
            for n in (128,256,512):
                d=kh.ROOT/f'sweep_results/kh_uniform-{code}-{preset}-run-N{n}-s42/data/{code}_{preset}_r1'
                yield code,preset,n,d

def compare():
    other=kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
    refs={name:reference(path,name) for name,path in [('athenak',ref),('ramses',other)]}
    for code,preset,n,d in setups():
        env=v.load(d.parent/'environment.toml')
        m=v.load(d/'run.toml')
        assert m['status']=='complete' and m['test']=='kh_uniform' and m['code']==code
        assert m['N']==n and m['seed']==42 and m['gamma']==5/3
        assert len(m['frames'])==31 and abs(m['time_reached']-3)<1e-9
        assert env['device_kind']==('gpu' if code=='athenak' else 'cpu')
        gpu=env['device_kind']=='gpu'
        ranks=1 if gpu else int(env['launcher'].split()[-1])
        wall=m['wall_seconds'] if m['timing_valid'] else ''
        sets={'final':[30]}
        if n!=256:sets['three']=[10,20,30]
        if n!=512:sets['five']=[6,12,18,24,30]
        history={}
        for i in sorted(set(sum(sets.values(),[]))):
            r=m['frames'][i]
            assert abs(r['time']-i/10)<1e-9
            u=v.state(d/r['file'],n)
            assert u[...,0].min()>0
            history[i]=restrict(u,128)
        for name,target in refs.items():
            for label,ids in sets.items():
                stats=[errors(history[i],target[i]) for i in ids]
                yield dict(code=code,preset=preset,N=n,reference=name,frames=label,device=env['device'],
                           timing_valid=m['timing_valid'],ranks=ranks,wall=wall,cpu_rank_s='' if gpu else ranks*wall,gpu_s=wall if gpu else '',
                           source=str(d.relative_to(kh.ROOT)),**{k:np.mean([x[k] for x in stats]) for k in stats[0]})

if __name__=='__main__':
    rows=list(compare())
    with (kh.ROOT/'docs/mhdale-kh-budget.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        if r['reference']=='athenak' and r['preset']!='matched' and (r['frames']=='three' or (r['frames']=='five' and r['N']!=512)):
            print(r['code'],r['preset'],r['N'],r['frames'],round(r['cpu_rank_s'] or r['gpu_s']) if r['timing_valid'] else 'invalid',
                  *(round(float(r[k]),6) for k in ('density_L1','velocity_L1','magnetic_L1')))
