"""Matched terminal density ranks. Use the same setups for all three comparisons."""
import csv,tomllib
from pathlib import Path
import numpy as np
from scipy.stats import rankdata,spearmanr
root=Path('newcodes_results')
out=Path('progress/media/analysis/exact-reference-ranks')
out.mkdir(parents=True,exist_ok=True)
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
def save(name,rows):
    with (out/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
cost=read(Path('progress/media/main-figures/reference_cost.csv'))
rows=[];summary=[]
for test in ['current_sheet','kh_uniform','orszag_tang','blast_2d_b50']:
    if test=='current_sheet':
        d=root/'sheet-convergence/athenapp-4096'
        diag=read(d/'data/athenapp_reference_r1/diagnostics.csv')
        alt=d/'common/ref_N512_020.bin'
        solver='Athena++'
    else:
        d=root/'ramses-ref4096'/f'{test}-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
        if not (d/'diagnostics.csv').exists():continue
        diag=read(d/'diagnostics.csv')
        alt=d/f'ref_N512_{len(diag)-1:03}.bin'
        solver='RAMSES'
    meta=tomllib.loads((d/('data/athenapp_reference_r1' if test=='current_sheet' else '')/'run.toml').read_text())
    assert (meta['test'],meta['N'],meta['seed'],meta['status'],meta['postprocessed'])==(test,4096,42,'complete',True)
    assert len(diag)==len(meta['frames']) and abs(float(diag[-1]['time'])-meta['t_end_requested'])<1e-6
    if not all(r['finite']=='true' and min(float(r['pressure_min']),float(r['rho_min']))>0 for r in diag):
        print('Excluded by positivity check',test);continue
    def load(path):return np.fromfile(path,'<f4').reshape(512,512,9,order='F')[:,:,0].astype(float)
    ak=load(Path('sweep_results')/f'{test}-athenak-reference-reference-N4096-s42/data/athenak_reference_r1/ref_N512_{len(diag)-1:03}.bin')
    other=load(alt)
    with np.load(root/'ramses-ref4096'/f'{test}.npz') as data:
        for n in (128,256):
            def down(a):return a.reshape(n,512//n,n,512//n).mean((1,3))
            np.testing.assert_allclose(down(ak),data[str(n)],rtol=2e-6)
            g=[]
            for r in cost:
                if r['test']!=test or int(r['N'])!=n:continue
                m=r['setup']
                q=data[f'{m}_{n}'].astype(float)
                def err(a):return abs(q-a).mean()/abs(a).mean()
                np.testing.assert_allclose(err(data[str(n)].astype(float)),float(r['common']),rtol=1e-6)
                g.append(dict(test=test,N=n,setup=m,alternate=solver,common=float(r['common']),own=float(r['own512']),other=err(down(other))))
            s=dict(test=test,N=n,alternate=solver,count=len(g))
            for key in ('common','own','other'):
                z=rankdata([r[key] for r in g])
                for r,k in zip(g,z):r[key+'_rank']=k
                if key=='common':base=z;continue
                s[key+'_rho']=spearmanr(base,z).statistic
                s[key+'_maxshift']=max(abs(base-z))
            # Avoid attributing correlations to solver families represented among the candidates.
            drop=('athenak','athenapp') if test=='current_sheet' else ('athenak','ramses')
            held=[r for r in g if not r['setup'].startswith(drop)]
            s['held_count']=len(held)
            s['held_rho']=spearmanr([r['common'] for r in held],[r['other'] for r in held]).statistic
            rows.extend(g);summary.append(s)
            if n==256:print(s)
save('flows.csv',rows)
save('flow_summary.csv',summary)
