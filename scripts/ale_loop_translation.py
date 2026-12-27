"""Compare every available planar loop snapshot to a translated continuous loop."""
import csv
import tomllib
import numpy as np
from ale_loop_projection import targets,err,root

def continuous(n,t):
    # Integrate A along each horizontal or vertical cell boundary. Choose
    # the nearest periodic image to the edge centre. R + half an edge < 1/2.
    assert n>=4
    def edge(along,across):
        mid=(((np.arange(n)+.5)/n-along)%1-.5)[:,None]
        y=np.abs((np.arange(n)/n-across)%1-.5)[None,:]
        cap=np.sqrt(np.maximum(.09-y*y,0.))
        def f(s):
            s=np.clip(s,-cap,cap)
            return .3*s-.5*(s*np.hypot(s,y)+y*y*np.arcsinh(s/np.where(y>0,y,1)))
        area=.001*n*n*(f(mid+.5/n)-f(mid-.5/n))
        return np.roll(area,-1,axis=1)-area
    b=np.stack([edge(2*t,t),-edge(t,2*t).T],axis=-1)
    np.testing.assert_allclose(b.mean(axis=(0,1)),0,atol=1e-15)
    return b

def measure(d,label):
    m=tomllib.loads((d/'run.toml').read_text())
    n=m['N']
    assert m['test']=='field_loop_novz' and m['seed']==42 and m['status']=='complete'
    assert m['postprocessed'] and m['sampling_empty_cells_max']==0 and m['native_divergence_error_max']<1e-8
    assert len(m['frames'])==21
    ct,exact=targets(n)
    np.testing.assert_allclose(continuous(n,0),exact,atol=1e-13)
    np.testing.assert_allclose(continuous(n,1/n),np.roll(exact,(2,1),axis=(0,1)),atol=1e-13)
    for j,r in enumerate(m['frames']):
        t=r['time']
        assert abs(t-j/10)<1e-10
        if 'file' not in r:continue
        a=np.fromfile(d/r['file'],dtype='<f4').reshape(n,n,9,order='F')[...,5:8].astype(float)
        assert np.isfinite(a).all() and np.all(a[...,2]==0)
        b=a[...,:2]
        if j==0:initial=b
        truth=continuous(n,t)
        row=dict(case=label,N=n,time=t,analytic_L1=err(b,truth),power_ratio=np.sum(b*b)/np.sum(truth*truth))
        if j%10==0:
            np.testing.assert_allclose(truth,exact,atol=1e-13)
            row.update(return_L1=err(b,initial),CT_L1=err(b,ct))
            np.testing.assert_allclose(row['CT_L1'],r['errors']['magnetic_relative_L1'],atol=1e-10)
        yield row

if __name__=='__main__':
    base=root/'newcodes_results'
    rows=[]
    for parent in ('mhd-results-mhdale-l2full','mhd-ale-loop/results/*','mhd-ale-factors/results/*'):
        for d in sorted(base.glob(parent+'/field_loop_novz-*-s42/data/mhdale_ale_l2_r1')):
            if not (d/'run.toml').is_file():continue
            run=list(measure(d,d.parents[2].name))
            rows.extend(run)
            print(run[0]['case'],run[0]['N'],len(run),*(round(x,8) for x in (run[0]['analytic_L1'],
                np.mean([r['analytic_L1'] for r in run]),max(r['analytic_L1'] for r in run),run[-1]['return_L1'])))
    with (root/'docs/mhdale-loop-translation.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
