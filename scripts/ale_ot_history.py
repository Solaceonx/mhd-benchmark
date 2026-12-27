"""Orszag–Tang error over time for matched ALE cadences and independent references."""
import csv
import numpy as np
from ale_validation_progress import score, path, labels, kh, v
from ale_screen_accuracy import restrict

test='orszag_tang'
references={
    'AthenaK':kh.ROOT/'sweep_results/orszag_tang-athenak-reference-reference-N4096-s42/data/athenak_reference_r1',
    'RAMSES':kh.RESULTS/'ramses-ref4096/orszag_tang-ramses-best-reference-N4096-s42/data/ramses_reference_r1'}
def frames(d,n):
    m=v.load(d/'run.toml')
    assert m['test']==test and m['N']==4096 and m['seed']==42 and m['status']=='complete' and m['postprocessed']
    assert m['gamma']==5/3 and len(m['frames'])==21
    result=[]
    for i,r in enumerate(m['frames']):
        assert abs(r['time']-i/40)<1e-10
        # Restrict conserved fields, then compare. Cross-check the direct endpoint.
        b=restrict(v.state(d/r['restricted']['256'],256),n)
        other=d/r['restricted'][str(n)]
        if other.is_file():np.testing.assert_allclose(b[...,:8],v.state(other,n)[...,:8],atol=2e-7,rtol=2e-7)
        result.append(b)
    return result

def errors(a,b):
    va=a[...,1:4]/a[...,0:1]
    vb=b[...,1:4]/b[...,0:1]
    return dict(**v.errors(a,b),velocity_L1=np.linalg.norm(va-vb,axis=-1).sum()/np.linalg.norm(vb,axis=-1).sum())

def energy(n,label):
    stats=score(test,n,label)
    audit=path(test,n,label)/'mhdale_ale_l2_r1/output/magnetic_audit.csv'
    with audit.open() as f:rows=list(csv.DictReader(f))
    e=np.array([float(r['total_energy']) for r in rows])
    post=np.array([i for i,r in enumerate(rows) if r['phase']=='post_remap'],int)
    assert len(post)==stats['remaps']
    jumps=100*(e[post]-e[post-1])/e[0]
    np.testing.assert_allclose(jumps.sum(),stats['energy_jump_pct'],atol=1e-12)
    return dict(N=n,case=label,remaps=len(post),positive_jumps=int((jumps>0).sum()),
                negative_jumps=int((jumps<0).sum()),net_jump_pct=jumps.sum(),
                absolute_sum_pct=abs(jumps).sum(),largest_jump_pct=max(abs(jumps),default=0),
                peak_drift_pct=max(abs(100*(e/e[0]-1))),final_drift_pct=stats['drift_pct'])

def compute(n):
    refs={key:frames(d,n) for key,d in references.items()}
    for label in labels:
        d=path(test,n,label)/'mhdale_ale_l2_r1'
        if not (d/'run.toml').is_file():continue
        m=v.load(d/'run.toml')
        if not m.get('postprocessed'):continue
        stats=score(test,n,label)
        assert len(m['frames'])==21 and m['gamma']==5/3
        for i,f in enumerate(m['frames']):
            assert abs(f['time']-i/40)<1e-10
            if 'file' not in f:continue
            a=v.state(d/f['file'],n)
            for key,values in refs.items():
                b=values[i]
                other=refs['RAMSES' if key=='AthenaK' else 'AthenaK'][i]
                err=errors(a,b)
                if key=='AthenaK' and i==20:
                    for k in ('density_L1','magnetic_L1'):
                        assert abs(stats[k]-err[k])<1e-7
                yield dict(N=n,case=label,status=stats['status'],reference=key,time=f['time'],**err,
                           **{'gap_'+k:value for k,value in errors(other,b).items()})

def summarize(rows):
    for n,label,key in sorted(set((r['N'],r['case'],r['reference']) for r in rows)):
        select=lambda c:[r for r in rows if (r['N'],r['case'],r['reference'])==(n,c,key)]
        group,base=select(label),select('control')
        assert [r['time'] for r in group]==[r['time'] for r in base]
        t=np.array([r['time'] for r in group])
        assert t[0]==0 and t[-1]==.5
        for field in ('density_L1','magnetic_L1','velocity_L1'):
            a,b,gap=[np.array([r[k] for r in points]) for points,k in ((group,field),(base,field),(group,'gap_'+field))]
            def avg(y):return np.sum(np.diff(t)*(y[:-1]+y[1:]))/(2*t[-1])
            yield dict(N=n,case=label,status=group[0]['status'],reference=key,field=field,frames=len(t),
                       time_mean=avg(a),reference_gap=avg(gap),mean_change_pct=100*(avg(a)/avg(b)-1),
                       last_change_pct=100*(a[-1]/b[-1]-1),better_frames=int((a[1:]<b[1:]).sum()))

if __name__=='__main__':
    rows=[r for n in (64,128,256) if (path(test,n,'control')/'mhdale_ale_l2_r1/run.toml').exists() for r in compute(n)]
    summary=list(summarize(rows))
    budgets=[energy(n,c) for n,c in sorted({(r['N'],r['case']) for r in rows})]
    for name,items in [('history',rows),('summary',summary),('energy',budgets)]:
        with (kh.ROOT/f'docs/mhdale-ot-{name}.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(items[0]))
            w.writeheader()
            w.writerows(items)
    for r in summary:
        if r['case']!='control':
            print(*(r[k] for k in ('N','case','reference','field')),round(r['mean_change_pct'],2),round(r['last_change_pct'],2),r['better_frames'])
