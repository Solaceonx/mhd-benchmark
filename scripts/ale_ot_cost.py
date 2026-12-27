"""Within-grid and matched-error comparisons on each shared adjacent grid interval."""
from pathlib import Path
import csv
import numpy as np
docs=Path(__file__).resolve().parents[1]/'docs'

def read(name):
    with (docs/f'mhdale-{name}.csv').open() as f:return list(csv.DictReader(f))

def main():
    history=read('ot-history')
    costs={(int(r['N']),r['case']):float(r['seconds']) for r in read('validation-progress')
           if r['test']=='orszag_tang' and r['status']=='ok'}
    rows=[]
    for ref in ('AthenaK','RAMSES'):
        for field in ('density_L1','magnetic_L1','velocity_L1'):
            cases=['control','distortion','interval20']
            for coarse,fine in ((64,128),(128,256)):
                curves={(n,c):{float(r['time']):float(r[field]) for r in history
                         if r['reference']==ref and r['status']=='ok' and int(r['N'])==n and r['case']==c}
                         for n in (coarse,fine) for c in cases}
                if not all(curves.values()):continue
                t=sorted(set.intersection(*(set(y) for y in curves.values())))
                assert t[0]==0 and t[-1]==.5 and len(t) in (6,21)
                subset={key:sum((b-a)*(y[a]+y[b]) for a,b in zip(t,t[1:]))/(2*(t[-1]-t[0]))
                        for key,y in curves.items()}
                for label in cases:
                    assert subset[coarse,label]>subset[fine,label]>0 and costs[fine,label]>costs[coarse,label]>0
                low=max(subset[fine,c] for c in cases)
                high=min(subset[coarse,c] for c in cases)
                assert high>low
                for target in (low,np.sqrt(low*high),high):
                    times={}
                    for label in cases:
                        f=np.log(target/subset[coarse,label])/np.log(subset[fine,label]/subset[coarse,label])
                        assert 0<=f<=1
                        times[label]=costs[coarse,label]*(costs[fine,label]/costs[coarse,label])**f
                    rows.append(dict(coarse=coarse,fine=fine,frames=len(t),reference=ref,field=field,target=target,**times,
                                     distortion_ratio=times['distortion']/times['control'],
                                     interval20_ratio=times['interval20']/times['control']))
    for field in ('density_L1','magnetic_L1','velocity_L1'):
        for key in ('distortion_ratio','interval20_ratio'):
            for fine in sorted({r['fine'] for r in rows}):
                vals=[r[key] for r in rows if r['field']==field and r['fine']==fine]
                print(fine,field,key,min(vals),max(vals))
    with (docs/'mhdale-ot-cost.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

if __name__=='__main__':main()
