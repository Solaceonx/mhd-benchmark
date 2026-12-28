"""Fixed grid wave comparison using the same analytic reference bytes for every setup."""
import numpy as np
import sys
from ale_wave_fields import measure,root,v,period,block,pilot,write
import native
import cfl

archive=root/'newcodes_results/mhd-results-moretests'
n=128

def cases(test):
    for code in ('athenak','athenapp','ramses'):
        for preset in ('matched','best'):
            data=archive/f'{test}-{code}-{preset}-run-N128-s42/data'
            yield code,preset,data/f'{code}_{preset}_r1'
    folder=block(test,n)
    for label in pilot.cases:
        pilot.verify(folder,test,n,label,archive/v.folder(test,n))
        yield 'mhdale',label,folder/label/'data'/('mhdale_ale_l2_q4_r1' if '4_' in label else 'mhdale_ale_l2_r1')
    if test=='slow_wave':
        trial=root/'newcodes_results/mhd-ale-wave-mass'
        import measure as wave_metrics
        previous=wave_metrics.binary
        try:assert native.check(trial,folder,'half')['valid']
        finally:wave_metrics.binary=previous
        yield 'mhdale','instrumented-half',trial/'half/data/mhdale_ale_l2_r1'
    trials=root/'newcodes_results/mhd-ale-wave-cfl'
    for degree,step in [(2,i) for i in (20,25,30,35,40)]+[(4,25)]:
        path,_,_=cfl.options(test,n,degree,step)
        d=trials/path/'data'/('mhdale_ale_l2_q4_r1' if degree==4 else 'mhdale_ale_l2_r1')
        if (d/'run.toml').exists() and v.load(d/'run.toml').get('postprocessed'):
            assert cfl.check(trials,test,n,degree,step)['valid']
            yield 'mhdale',f'p{degree}-{step}',d

def compare(test):
    baseline=block(test,n)/'adaptive2_on/data/mhdale_ale_l2_r1'
    for code,label,d in cases(test):
        m=v.load(d/'run.toml')
        assert m['status']=='complete' and m['seed']==42 and m['code']==code and m['gamma']==5/3
        for i,f in enumerate(m['frames']):
            assert 'exact simple wave' in f['reference']
            assert (d/f['reference_file']).read_bytes()==(baseline/f'ref_{i:03d}.bin').read_bytes()
        rows=list(measure(d,n,test,label))
        scores={}
        for k in ('density','velocity','magnetic','pressure'):
            group=[r for r in rows if r['field']==k and r['frame']>0]
            assert len(group)==10
            scores[k]=np.mean([r['relative_L1'] for r in group])
            scores['final_'+k]=group[-1]['relative_L1']
        yield dict(test=test,N=n,code=code,setting=label,**scores)

if __name__=='__main__':
    rows=[r for test in period for r in compare(test)]
    write('wave-peers',rows)
    for test in period:
        for row in sorted([r for r in rows if r['test']==test],key=lambda r:r['magnetic'])[:8]:
            print(test,row['code'],row['setting'],*(round(100*row[k],4) for k in ('density','velocity','magnetic','pressure')))
