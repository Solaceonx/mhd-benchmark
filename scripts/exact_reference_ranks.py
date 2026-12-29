"""Rank the same saved runs against prescribed, shared (512 or --4096) and own 512 references."""
from pathlib import Path
import csv, sys, tomllib
high = "--4096" in sys.argv
import numpy as np
from scipy.stats import spearmanr,rankdata,kendalltau
import self_convergence as sc
import added_tests as added
import manuscript_figures as mf
from paper_common import PAPER_SETUPS

out=Path('progress/media/analysis/exact-reference-ranks')
if high:out=out/'athenak4096'
out.mkdir(parents=True,exist_ok=True)
fields=dict(entropy='density',alfven='magnetic',alfven_oblique='magnetic',fast_wave='density',slow_wave='density',field_loop_novz='magnetic',field_loop='magnetic')
media=Path('progress/media/main-figures')
check={}
for file in ['reference_cost.csv','reference_pairs.csv']:
    for r in csv.DictReader((media/file).open()):
        if r['test'] in fields and int(r['N']) in [128,256]:
            check[r['test'],int(r['N']),r['setup']]=float(r['common']),float(r['own512'])
def save(name,rows):
    with (out/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
data=sc.td.Data()
who={m:(c,v) for c,v,m in added.setups()}
rows=[];stats=[]
for t,kind in fields.items():
    if high:
        d=Path("newcodes_results/exact4096")/t/"data/athenak_reference_r1"
        if not (d/"diagnostics.csv").exists():continue
        meta=tomllib.loads((d/"run.toml").read_text())
        assert (meta["N"],meta["test"],meta["status"],meta["postprocessed"])==(4096,t,"complete",True)
        assert meta['seed']==42 and meta['geometry']=='plane'
        settings=meta['settings']
        assert (settings['reconstruct'],settings['rsolver'],settings['integrator'],settings['cfl'])==('ppm4','hlld','rk3',.3)
        diag=list(csv.DictReader((d/"diagnostics.csv").open()))
        assert len(diag)==len(meta["frames"]) and abs(float(diag[-1]["time"])-meta["t_end_requested"])<1e-6
        assert all(row["finite"]=="true" and min(float(row["rho_min"]),float(row["pressure_min"]))>0 for row in diag)
    wave=t in added.TESTS
    if not wave:test=sc.Test(data,t,kind)
    def state(m,n):
        if wave:return added.end_state(*who[m],t,n) if m in who else None
        run=data.runs.get((t,m,n,42))
        if run and run.completed:return test.state(run,test.end)
    fine=state('athenak_best',512)
    assert fine is not None
    for n in [128,256]:
        ref=sc.down(fine,n)
        if high:
            ref=np.fromfile(d/meta["frames"][-1]["restricted"][str(n)],"<f4").reshape(n,n,9,order="F").astype(float)
            assert np.isfinite(ref).all()
        exact={} if wave else mf.endpoint_errors(t,n,kind)
        block=[]
        for m in PAPER_SETUPS:
            e=added.wave_error(*who[m],t,n) if wave and m in who else exact.get(m)
            if e is None:continue
            u=state(m,n);f=state(m,512)
            if u is None or f is None:continue
            a=sc.error(u,ref,kind)
            b=sc.error(u,sc.down(f,n),kind)
            assert np.isfinite([e,a,b]).all()
            if (t,n,m) in check:np.testing.assert_allclose([e,b],check[t,n,m],rtol=1e-5,atol=1e-12,err_msg=str((t,m,n)))
            block.append(dict(test=t,N=n,method=m,exact=e,athenak=a,own=b))
        for exclude in [False,True]:
            g=[r.copy() for r in block if not exclude or not r['method'].startswith('athenak')]
            s=dict(test=t,N=n,exclude_AthenaK=exclude,count=len(g))
            for k in ['exact','athenak','own']:
                x=rankdata([r[k] for r in g])
                for r,v in zip(g,x):r[k+'_rank']=v
                s[k+'_first']='|'.join(sorted(r['method'] for r,v in zip(g,x) if v==x.min()))
                if k=='exact':truth=x;continue
                s[k+'_rho']=spearmanr(truth,x).statistic
                s[k+'_tau']=kendalltau(truth,x).statistic
                s[k+'_mean_shift']=np.mean(abs(truth-x))
                # Include all ties at the fifth position in both sets.
                s[k+'_top5']=int(((truth<=np.sort(truth)[4]) & (x<=np.sort(x)[4])).sum())
            if not exclude:rows.extend(g)
            stats.append(s)
            print(t,n,exclude,len(g),*[round(s[k],4) for k in ['athenak_rho','own_rho','athenak_mean_shift','own_mean_shift']],flush=True)
save('ranks.csv',rows)
save('summary.csv',stats)
