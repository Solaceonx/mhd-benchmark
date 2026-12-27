"""Resolved field differences before a time interval vs. native remap losses during it."""
import csv
import numpy as np
from ale_screen_accuracy import kh,v

def analyze(case,data,n):
    d=data/'mhdale_ale_l2_r1'
    meta=v.load(d/'run.toml')
    checks,_=v.inspect(data,meta['test'],n)
    assert len(meta['frames'])==31 and min(checks['rhomin'],checks['pmin'])>0
    with (d/'output/magnetic_audit.csv').open() as f:
        audit=list(csv.DictReader(f))
    pairs=[(x,y) for x,y in zip(audit,audit[1:]) if x['phase']=='pre_remap']
    assert all(y['phase']=='post_remap' and y['time']==x['time'] for x,y in pairs)
    assert len(pairs)==checks['remaps']==sum(r['phase']=='post_remap' for r in audit)
    t,pre,post=np.array([(x['time'],x['magnetic_energy'],y['magnetic_energy']) for x,y in pairs],float).T
    assert min(pre)>0 and min(post)>0
    loss=pre-post
    final=float(audit[-1]['magnetic_energy'])
    rows=[]
    for i,frame in enumerate(meta['frames'][:-1]):
        start=frame['time']
        assert abs(start-i*.1)<1e-12
        b=v.state(d/frame['file'],n)[...,5:8]
        gradient=np.sqrt(sum(np.sum((b-np.roll(b,1,axis=k))**2) for k in (0,1))/np.sum(b**2))
        mask=(t>start+1e-11)&(t<=start+.1+1e-11)
        if not mask.any():raise ValueError('no transfers in interval')
        rows.append(dict(case=case,N=n,test=meta['test'],start=start,relative_grid_difference=gradient,
                         count=int(mask.sum()),mean_fractional_loss=np.mean(loss[mask]/pre[mask]),
                         net_loss_final_pct=100*loss[mask].sum()/final))
    assert sum(r['count'] for r in rows)==len(pairs)
    np.testing.assert_allclose(sum(r['net_loss_final_pct'] for r in rows),-v.budget(data,3)['magnetic_jump_pct'],atol=1e-10)
    x=np.array([r['relative_grid_difference'] for r in rows])
    y=np.array([r['mean_fractional_loss'] for r in rows])
    print(meta['test'],n,case,'late share, gradient at t=2 and 2.5, correlation all, last 10 intervals and first differences',
          np.round([loss[t>2.5+1e-11].sum()/loss.sum(),x[20],x[25],np.corrcoef(x,y)[0,1],np.corrcoef(x[-10:],y[-10:])[0,1],np.corrcoef(np.diff(x),np.diff(y))[0,1]],4))
    return rows

if __name__=='__main__':
    rows=[]
    for case in kh.CHANGES:
        data={'control':kh.BASE,'interval20':kh.SCREEN}.get(case,kh.SCREEN/case)
        kh.measure(case,data)
        rows.extend(analyze(case,data,128))
    v.HERE=kh.RESULTS/"mhd-ale-validation"
    for case in ('control','distortion','interval20'):
        for n in (64,128):
            data=v.HERE/'results'/case/v.folder('kh_localized',n)
            v.verify(data,case)
            rows.extend(analyze(case,data,n))
    with (kh.ROOT/'docs/mhdale-magnetic-scale.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
