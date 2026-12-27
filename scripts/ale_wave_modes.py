"""Split wave error power into the fundamental, its harmonics and transverse noise."""
import csv
import numpy as np
from ale_waves import root, v, pilot, period, write

def fractions(err):
    n=err.shape[0]
    p=(abs(np.fft.fft2(err,axes=(0,1)))**2).sum(axis=-1)
    # The exact wave is invariant under a periodic translation by (2,-1) cells.
    k=np.arange(n)
    aligned=(2*k[:,None]-k[None,:])%n==0
    total=p.sum()
    if total==0:return 0.,0.,0.
    return (p[1,2]+p[-1,-2])/total,p[~aligned].sum()/total,p[0,0]/total

def main():
    rows=[]
    for test in period:
        for n in (64,128):
            base=root/'newcodes_results/mhd-ale-waves'/f'{test}-{n}'
            if not (base/'wave.csv').is_file():continue
            prior=root/'newcodes_results/mhd-results-moretests'/v.folder(test,n)
            with (base/'wave.csv').open() as f:
                cases=[r['case'] for r in csv.DictReader(f)]
            for label in cases:
                pilot.verify(base,test,n,label,prior)
                d=base/label/'data'/('mhdale_ale_l2_q4_r1' if '4_' in label else 'mhdale_ale_l2_r1')
                for i in range(11):
                    err=v.state(d/f'state_{i:03d}.bin',n)-v.state(d/f'ref_{i:03d}.bin',n)
                    for field,sel in [('density',slice(0,1)),('magnetic',slice(5,8))]:
                        a,b,c=fractions(err[...,sel])
                        rows.append(dict(test=test,N=n,case=label,frame=i,field=field,
                            fundamental=a,off_axis=b,mean=c,rms=np.sqrt(np.mean(np.sum(err[...,sel]**2,axis=-1)))))
    if rows:write('wave-modes',rows)

if __name__=='__main__':main()
