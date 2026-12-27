"""Separate numerical reconnection from the sampling of a thinning sheet."""
import csv
import sys
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'sherlock_mhdale/gem'),str(root/'sherlock_mhdale')]
from flux import L,measure,reported
import validation as v
from ale_admissibility import inspect
from ale_degree_screen import screen

v.TESTS['gem']=40/L

def check(d,n):
    m=v.load(d/'run.toml')
    assert m['test']=='gem' and m['N']==n and m['seed']==42 and m['status']=='complete' and m['postprocessed']
    with (d/'diagnostics.csv').open() as f:diag=list(csv.DictReader(f))
    assert len(diag)==len(m['frames'])==41
    for i,(r,f) in enumerate(zip(diag,m['frames'])):
        assert abs(float(r['time'])*L-i)<1e-9 and abs(f['time']*L-i)<1e-9
        assert r['finite']=='true' and min(float(r['rho_min']),float(r['pressure_min']))>0
    return m['frames'],diag

def series(label,d,n):
    frames,diag=check(d,n)
    if label=='ale_l2':
        assert not inspect(d)['first_phase']
    elif label.startswith('ale'):
        assert screen(d)['eligible']
    for i,(f,r) in enumerate(zip(frames,diag)):
        row=dict(case=label,N=n,time=i,reported=reported(r))
        if 'file' in f and (d/f['file']).exists():
            q=measure(v.state(d/f['file'],n))
            for name in ('lower','upper'):
                np.testing.assert_allclose(q[name],float(r['recon_flux_'+name])*L,atol=1e-7,rtol=1e-6)
            row.update(q)
        yield row

def main():
    rows=[]
    for n in (64,128,256,512):
        for mode,base in [('ale_l2','newcodes_results/mhd-results-mhdale-l2full'),('ale','sweep_results'),('ale_l2_q4','mhdale_l2_results')]:
            d=root/base/f'gem-mhdale-{mode}-run-N{n}-s42/data/mhdale_{mode}_r1'
            if d.exists():rows.extend(series(mode,d,n))
        for name in ('athenak','athenapp','ramses'):
            d=root/f'sweep_results/gem-{name}-best-run-N{n}-s42/data/{name}_best_r1'
            rows.extend(series(name+'_best',d,n))
    for name,n in (('athenak',4096),('athenapp',2048)):
        d=root/f'sweep_results/gem-{name}-reference-reference-N{n}-s42/data/{name}_reference_r1'
        rows.extend(series(name,d,n))
        frames,_=check(d,n)
        for i,f in enumerate(frames):
            for size in (64,128,256,512):
                file=d/f['restricted'][str(size)]
                if not file.is_file():continue
                q=measure(v.state(file,size))
                rows.append(dict(case=name+'_restricted',N=size,time=i,reported=q['flux'],**q))
    summary=[]
    for label,n in sorted({(r['case'],r['N']) for r in rows}):
        track=[r for r in rows if r['case']==label and r['N']==n]
        peak=max(track,key=lambda r:r['reported'])
        last=track[-1]
        assert last['time']==40
        r=dict(case=label,N=n,frames=len(track),start=track[0]['reported'] if track[0]['time']==0 else '',
               maximum=peak['reported'] if len(track)>1 else '',peak_time=peak['time'] if len(track)>1 else '',end=last['reported'],
               end_signed=last.get('signed',''),end_face=last.get('face_flux',''),end_sheet_gap=last.get('sheet_gap',''))
        for k in ('potential_range','reversals','reversals_01','reversals_05','reversals_10','closure'):
            r['end_'+k]=last.get(k,'')
        print(label,n,len(track),*(round(x,6) if x!='' else '-' for x in list(r.values())[4:]))
        summary.append(r)
    for name,items in [('history',rows),('summary',summary)]:
        with (root/f'docs/mhdale-gem-{name}.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in items for k in r)))
            w.writeheader()
            w.writerows(items)
if __name__=='__main__':main()
