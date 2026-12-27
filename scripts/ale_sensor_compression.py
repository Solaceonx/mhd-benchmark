"""Separate improvements near strong compression from gains in the rest of OT."""
import csv
import numpy as np
from ale_sensor_refinement import refine, frames, references, kh, v
n=128
test='orszag_tang'

def regions(b,frac):
    vel=b[...,1:3]/b[...,:1]
    div=sum(np.roll(vel[...,i],-1,i)-np.roll(vel[...,i],1,i) for i in (0,1))
    mask=div<=np.quantile(div[div<0],frac)
    assert div[mask].max()<0
    return mask

def main():
    data={}
    for floor in ('1','0.1','0'):
        assert refine.check(test,floor)['valid']
        d=refine.here/test/f'floor-{floor}'/v.folder(test,n)/'mhdale_ale_l2_r1'
        data[floor]=[v.state(d/f['file'],n) for f in v.load(d/'run.toml')['frames']]
    rows=[]
    for code,path in references.items():
        targets=frames(path,n)
        for frac in (.05,.1,.2):
            for i,b in enumerate(targets[1:],1):
                mask=regions(b,frac)
                for floor,x in data.items():
                    a=x[i]
                    err=np.linalg.norm(a[...,5:8]-b[...,5:8],axis=-1)
                    denom=np.linalg.norm(b[...,5:8],axis=-1).sum()
                    inside=err[mask].sum()/denom
                    outside=err[~mask].sum()/denom
                    np.testing.assert_allclose(inside+outside,v.errors(a,b)['magnetic_L1'])
                    rows.append(dict(reference=code,fraction=frac,frame=i,floor=floor,
                                     inside=inside,outside=outside))
    with (kh.ROOT/'docs/mhdale-ot-compression.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for code in references:
        for frac in (.05,.1,.2):
            for k in ('inside','outside'):
                def sample(label):
                    return np.array([r[k] for r in rows if r['reference']==code and r['fraction']==frac and r['floor']==label])
                a,b=sample('1'),sample('0')
                print(code,frac,k,round(100*(1-b.sum()/a.sum()),3),sum(b<a))
if __name__=='__main__':main()
