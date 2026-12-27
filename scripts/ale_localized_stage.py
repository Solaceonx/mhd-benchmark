"""Compare localized KH at common times and fixed transverse velocity amplitudes."""
import csv
import numpy as np
from ale_kh_partial import base,name,native,collect,kh,v
from ale_localized_flux import ref,m,test,strip
from ale_kh_stage import compare
n=256

def main():
    b=[v.state(ref/r['restricted']['256'],n) for r in m['frames']]
    assert len(b)==31 and all(abs(r['time']-i/10)<1e-10 for i,r in enumerate(m['frames']))
    roots={label:base/'mhd-ale-validation/results'/label/v.folder(test,n) for label in ('control','distortion')}
    last=min(max(i for i in range(31) if (d/name/f'output/abel_frame_{i:03d}.txt').is_file()) for d in roots.values())
    rows=list(collect(test,n,last))
    stages=[]
    for label,root in roots.items():
        a=list(native(root,n,last))
        series=[r for r in rows if r['case']==label]
        for i,r in enumerate(series):
            x,y=strip(a[i]),strip(b[i])
            r.update(signed=x['signed'],ref_signed=y['signed'],Brms=x['Brms'],ref_Brms=y['Brms'])
        stages.extend(compare(label,n,a,b))
        print(label,last,*(np.mean([r[k] for r in series[1:]]) for k in ('density_L1','velocity_L1','magnetic_L1')))
    for suffix,data in [('partial',rows),('stage',stages)]:
        with (kh.ROOT/f'docs/mhdale-localized-256-{suffix}.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in data for k in r)))
            w.writeheader()
            w.writerows(data)

if __name__=='__main__':main()
