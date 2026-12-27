"""Resolve sensitivity of growth, field errors and schedule choice to both 4096² references."""
import csv
import numpy as np
from ale_kh_growth import kh, v, ref, modes, restrict, cases
from ale_kh_refinement import series

def reference(path,code):
    m=v.load(path/'run.toml')
    assert m['N']==4096 and m['code']==code and m['status']=='complete'
    assert m['test']=='kh_uniform' and m['seed']==42 and len(m['frames'])==31
    out=[]
    for i,row in enumerate(m['frames']):
        assert abs(row['time']-i/10)<1e-10
        u=v.state(path/row['restricted']['128'],128)
        assert u[...,0].min()>0
        out.append(u)
    return out

def histories():
    for n in (64,128,256,512):
        yield 'original',n,dict(series(n,False))
    for label,path,n in cases():
        data=path if label.startswith('screen-') else path/v.folder('kh_uniform',n)
        d=data/'mhdale_ale_l2_r1'
        if not (d/'run.toml').exists():continue
        m=v.load(d/'run.toml')
        if not m['postprocessed']:continue
        checks,_=v.inspect(data,'kh_uniform',n)
        assert checks['divB']<1e-8 and min(checks['rhomin'],checks['pmin'])>0
        assert len(m['frames'])==31 and all(abs(f['time']-i/10)<1e-10 for i,f in enumerate(m['frames']))
        yield label,n,{i:v.state(d/r['file'],n) for i,r in enumerate(m['frames']) if 'file' in r}

def summarize(rows):
    # Equal weights for every post-start snapshot. Separate early and late
    # thirds and drop each contiguous third to check sensitivity to timing.
    for n in (64,128):
        names=['control','distortion','interval20'] if n==64 else ['screen-'+x for x in kh.CHANGES]
        for field in ('density_L1','magnetic_L1'):
            for code in ('athenak','ramses'):
                values=[]
                for name in names:
                    group=[r for r in rows if r['N']==n and r['case']==name]
                    assert len(group)==31 and all(r['time']==i/10 for i,r in enumerate(group))
                    values.append([r[field+'_'+code] for r in group[1:]])
                e=np.array(values)
                mean=e.mean(axis=1)
                thirds=e.reshape(len(names),3,10).mean(axis=2)
                drop=(3*mean[:,None]-thirds)/2
                for i,name in enumerate(names):
                    yield dict(N=n,field=field,code=code,case=name,mean=mean[i],
                               first=thirds[i,0],middle=thirds[i,1],last=thirds[i,2],
                               pct_change=100*(mean[i]/mean[0]-1),
                               beats_control=(e[i]<e[0]).sum(),wins=(e[i]==e.min(axis=0)).sum(),
                               drop_third_wins=(drop[i]==drop.min(axis=0)).sum())

def main():
    other=kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
    refs={'athenak':reference(ref,'athenak'),'ramses':reference(other,'ramses')}
    rows=[]
    for label,n,history in histories():
        grid=min(128,n)
        for i,u in history.items():
            a=restrict(u,grid)
            amp=modes(a)[0]
            if not i:start=amp
            row=dict(case=label,N=n,grid=grid,time=i/10)
            for name,frames in refs.items():
                b=restrict(frames[i],grid)
                base=modes(restrict(frames[0],grid))[0]
                assert abs(start/base-1)<.001
                row['growth_'+name]=(amp/start)/(modes(b)[0]/base)
                for key,val in v.errors(a,b).items():row[key+'_'+name]=val
            row['reference_growth_ratio']=row['growth_ramses']/row['growth_athenak']
            rows.append(row)
            if i==10:print(label,n,*(round(float(r),6) for r in list(row.values())[4:]))
    with (kh.ROOT/'docs/mhdale-kh-references.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    summary=list(summarize(rows))
    with (kh.ROOT/'docs/mhdale-kh-reference-summary.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)
    for metric in ('density_L1','magnetic_L1'):
        same=0
        for i in range(1,31):
            group=[r for r in rows if r['case'].startswith('screen-') and r['time']==i/10]
            assert len(group)==5
            def order(code):
                return [r['case'] for r in sorted(group,key=lambda r:r[metric+'_'+code])]
            same+=order('athenak')==order('ramses')
        print(metric,'identical order',same,'of 30')
    print('peak reference growth difference',max(abs(1-r['reference_growth_ratio']) for r in rows if r['case']=='screen-control'))

if __name__=='__main__':main()
