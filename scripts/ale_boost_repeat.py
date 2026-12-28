"""Compare the original and eight-rank KH pairs at the six common saved times."""
import csv
import numpy as np
from ale_boost_validation import states, sample, kh, v, path, errors
from ale_boost_check import corrected, read_run

def measure():
    runs={}
    for test in ('kh_uniform','kh_boosted'):
        d,m,_,_=read_run(test,256)
        data=path(test,256,'control')
        settings=v.load(data/'environment.toml')
        assert m['settings']['options']==settings['settings']['options']
        if test=='kh_uniform':
            old=v.load(d.parent/'environment.toml')
            for key in ('spec_sha256','executable_sha256','actual_seed','actual_N'):
                assert settings[key]==old[key]
        runs[test,8],_=states(test,256,'control')
        runs[test,16]=[]
        for i in sample:
            f=m['frames'][i]
            assert abs(f['time']-i/10)<1e-10
            u=v.state(d/f['file'],256)
            if test=='kh_boosted':u=corrected(u)
            runs[test,16].append(u)
        np.testing.assert_allclose(runs[test,8][0],runs[test,16][0],atol=1e-7,rtol=0)
    for j,i in enumerate(sample):
        u8,u16,b8,b16=[runs[t,n][j] for t in ('kh_uniform','kh_boosted') for n in (8,16)]
        for comparison,a,b in [('boost_8',b8,u8),('boost_16',b16,u16),
                               ('uniform_8_vs_16',u8,u16),('boosted_8_vs_16',b8,b16)]:
            ratio=(a[...,5:8]**2).sum()/(b[...,5:8]**2).sum()
            yield dict(time=i/10,comparison=comparison,magnetic_energy_ratio=ratio,**errors(a,b))

if __name__=='__main__':
    rows=list(measure())
    with (kh.ROOT/'docs/mhdale-boost-repeat.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    for row in rows[-4:]:print(row)
