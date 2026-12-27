"""Tóth profiles averaged along the periodic shock front at equal phase."""
import csv
import numpy as np
import ale_toth_trials as trials
from ale_toth_trials import root,reference,v

def profile(a):
    n=len(a)
    x,y=np.indices((n,n))
    # Phase (x+2y) mod 1 has a half-bin offset on a cell-centred grid.
    k=(x+2*y+1)%n
    def avg(q):return np.bincount(k.ravel(),weights=q.ravel(),minlength=n)/n
    return np.stack([avg((a[...,5]+2*a[...,6])/np.sqrt(5)),
                     avg((-2*a[...,5]+a[...,6])/np.sqrt(5))],axis=1)

def edge(p,level):
    # Outermost descending crossing to the right of the central shock.
    n=len(p)
    i=np.flatnonzero((p[:-1]>=level)&(p[1:]<level)&(np.arange(n-1)>=n//2))
    if not len(i):return np.nan
    j=i[-1]
    return (j+.5+(p[j]-level)/(p[j]-p[j+1]))/n

def compare(a,b,ambient):
    n=len(a)
    p,q=profile(a),profile(b)
    d=np.linalg.norm(p-q,axis=1)
    scale=np.linalg.norm(q,axis=1).sum()
    z=q[:,1]
    level=(z.max()+ambient)/2
    return dict(peak=p[:,1].max(),ref_peak=z.max(),right=edge(p[:,1],level),
                ref_right=edge(z,level),left_L1=d[:n//2].sum()/scale,
                right_L1=d[n//2:].sum()/scale,
                full_L1=v.errors(a,b)['magnetic_L1'])

def run():
    out=[]
    for campaign in ('trials','heat','conserve'):
        table=root/f'docs/mhdale-toth-{campaign}.csv'
        if not table.exists():continue
        folder=trials.base.parent/('mhd-ale-toth' if campaign=='trials' else 'mhd-ale-toth-'+campaign)
        with table.open() as f:records=list(csv.DictReader(f))
        for n in sorted(set(int(r['N']) for r in records)):
            refs={code:list(reference(code,size,n)) for code,size in [('athenak',4096),('athenapp',2048)]}
            for row in records:
                if int(row['N'])!=n:continue
                label=row['case']
                d=folder/f'N{n}/{label}/data/mhdale_ale_l2_r1'
                frames=v.load(d/'run.toml')['frames']
                a=[v.state(d/r['file'],n) for r in frames]
                for code,b in refs.items():
                    ambient=profile(b[0])[:,1].mean()
                    stats=[compare(x,y,ambient) for x,y in zip(a[1:],b[1:],strict=True)]
                    mean=lambda k:np.mean([r[k] for r in stats])
                    np.testing.assert_allclose(mean('full_L1'),float(row[code+'_mean_magnetic_L1']))
                    end=stats[-1]
                    p,q=profile(a[-1])[:,1],profile(b[-1])[:,1]
                    extra={}
                    for fraction in (.3,.7):
                        level=ambient+fraction*(q.max()-ambient)
                        extra[f'edge_bins_{int(fraction*100)}']=n*(edge(p,level)-edge(q,level))
                    out.append(dict(N=n,campaign=campaign,case=label,passes=row['passes'],reference=code,
                                    mean_full=mean('full_L1'),mean_left=mean('left_L1'),mean_right=mean('right_L1'),
                                    final_peak=end['peak'],ref_peak=end['ref_peak'],
                                    final_edge=end['right'],ref_edge=end['ref_right'],
                                    final_edge_bins=n*(end['right']-end['ref_right']),**extra))
    with (root/'docs/mhdale-toth-profiles.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

if __name__=='__main__':run()

def archive_width():
    archive=root/'newcodes_results/mhd-results-moretests'
    rows=[]
    for n in (32,64,128,256,512):
        d=archive/f'toth-mhdale-ale_l2-run-N{n}-s42/data/mhdale_ale_l2_r1'
        def last(path):
            meta=v.load(path/'run.toml')
            assert meta['status']=='complete' and meta['postprocessed'] and meta['test']=='toth'
            assert abs(meta['frames'][-1]['time']-v.TESTS['toth'])<1e-11
            return meta['frames'][-1]
        fields={'MHD-ALE':v.state(d/last(d)['file'],n)}
        ambient=profile(v.state(d/'state_000.bin',n))[:,1].mean()
        for code,size in [('athenak',4096),('athenapp',2048)]:
            r=archive/f'toth-{code}-reference-reference-N{size}-s42/data/{code}_reference_r1'
            fields[code]=v.state(r/last(r)['restricted'][str(n)],n)
        peak=profile(fields['athenak'])[:,1].max()
        for key,a in fields.items():
            p=profile(a)[:,1]
            def width(top):
                return edge(p,ambient+.3*(top-ambient))-edge(p,ambient+.7*(top-ambient))
            rows.append(dict(N=n,code=key,peak=p.max(),width_shared=width(peak),
                             width_self=width(p.max()),bins_self=n*width(p.max()),
                             edge50=edge(p,ambient+.5*(peak-ambient))))
    with (root/'docs/mhdale-toth-width.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

if __name__=='__main__':archive_width()
