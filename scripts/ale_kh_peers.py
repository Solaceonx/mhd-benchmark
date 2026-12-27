"""Compare smooth KH with the two suite presets in each of three independent CT codes."""
import csv
import numpy as np
from ale_kh_viscosity import runs,kh,v,ref,reference,restrict,modes
from ale_ot_history import errors

def paths(n):
    for mode,label,data in runs(n):
        if label in ('original','off'):
            yield 'mhdale',mode+'-'+label,data/'mhdale_ale_l2_r1'
    for code in ('athenak','athenapp','ramses'):
        for preset in ('matched','best'):
            d=kh.ROOT/f'sweep_results/kh_uniform-{code}-{preset}-run-N{n}-s42/data/{code}_{preset}_r1'
            yield code,preset,d

def compare(n,refs):
    for code,preset,d in paths(n):
        m=v.load(d/'run.toml')
        assert m['test']=='kh_uniform' and m['status']=='complete' and m['seed']==42 and m['N']==n
        assert m['code']==code and m['gamma']==5/3 and len(m['frames'])==31
        assert abs(m['time_reached']-3)<1e-9
        frames=[]
        for i,r in enumerate(m['frames']):
            assert abs(r['time']-i/10)<1e-9
            a=v.state(d/r['file'],n)
            p=(2/3)*(a[...,4]-.5*(np.sum(a[...,1:4]**2,axis=-1)/a[...,0]+np.sum(a[...,5:8]**2,axis=-1)))
            assert p.min()>0 and a[...,0].min()>0
            if i==0:
                initial=modes(a)[0]
                assert abs(a[...,0].mean()-1)<1e-5 and abs(a[...,5].mean()-.01)<1e-6
            frames.append(a)
        for name,target in refs.items():
            start=modes(target[0])[0]
            assert abs(initial/start-1)<.02
            history=[errors(x,y) for x,y in zip(frames,target,strict=True)]
            row=dict(N=n,code=code,preset=preset,reference=name,source=str(d.relative_to(kh.ROOT)),
                     initial_seed_ratio=initial/start,growth_at_one=(modes(frames[10])[0]/initial)/(modes(target[10])[0]/start))
            for key in history[0]:
                row['initial_'+key]=history[0][key]
                row['mean_'+key]=np.mean([r[key] for r in history[1:]])
                row['final_'+key]=history[-1][key]
            yield row,history[1:]

def main():
    other=kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
    refs={code:reference(path,code) for code,path in [('athenak',ref),('ramses',other)]}
    rows=[]
    pairs=[]
    for n in (64,128):
        data=list(compare(n,{c:[restrict(x,n) for x in a] for c,a in refs.items()}))
        group=[r for r,_ in data]
        rows.extend(group)
        for row,x in data:
            if row['code']!='mhdale' or not row['preset'].endswith('-off'):continue
            for peer,y in data:
                if peer['code']=='mhdale' or peer['reference']!=row['reference']:continue
                for field in x[0]:
                    a,b=(np.array([f[field] for f in h]) for h in (x,y))
                    ratios=a.reshape(3,10).mean(axis=1)/b.reshape(3,10).mean(axis=1)
                    drop=(a.sum()-a.reshape(3,10).sum(axis=1))/(b.sum()-b.reshape(3,10).sum(axis=1))
                    pairs.append(dict(N=n,case=row['preset'],reference=row['reference'],other=peer['code'],
                                      preset=peer['preset'],field=field,wins=int((a<b).sum()),mean_ratio=a.mean()/b.mean(),
                                      median_ratio=np.median(a/b),early=ratios[0],middle=ratios[1],late=ratios[2],
                                      min_leave_third=min(drop),max_leave_third=max(drop)))
        for r in sorted(group,key=lambda r:r['mean_magnetic_L1']):
            if r['reference']=='athenak':
                print(n,r['code'],r['preset'],*(round(float(r[k]),6) for k in ('growth_at_one','mean_density_L1','mean_velocity_L1','mean_magnetic_L1','final_magnetic_L1')))
    with (kh.ROOT/'docs/mhdale-kh-peers.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with (kh.ROOT/'docs/mhdale-kh-peer-pairs.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(pairs[0]))
        w.writeheader()
        w.writerows(pairs)
if __name__=='__main__':main()
