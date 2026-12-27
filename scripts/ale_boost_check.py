"""Galilean consistency of the production KH pairs in the original frame."""
import csv
import hashlib
import numpy as np
from ale_screen_accuracy import kh,v,restrict

base=kh.RESULTS/'mhd-ale-boost-check'
def read_run(test,n):
    data=base/v.folder(test,n)
    d=data/'mhdale_ale_l2_r1'
    m=v.load(d/'run.toml')
    checks,_=v.inspect(data,test,n)
    assert checks['pmin']>0 and checks['rhomin']>0 and checks['divB']<1e-8
    raw=(data/'ic.spec').read_bytes()
    digest=hashlib.sha256(raw).hexdigest()
    cmd=(d/'command.txt').read_text()
    assert f'srun -n {n//16} ' in cmd and ' '+m['settings']['options']+' ' in cmd
    if n==256 and test=='kh_boosted':
        hashes=(base/'verified.sha256').read_text().splitlines()
        assert hashes[-1].split()[0]==digest and 'mhd-ale-kh256-22dec/MHD ' in cmd
        assert 'segments.py srun -n 16' in cmd
    else:
        env=v.load(data/'environment.toml')
        assert env['spec_sha256']==digest and env['executable_sha256']==v.BINARY
        assert env['launcher']==f'srun -n {n//16}'
    with (d/'diagnostics.csv').open() as f:diag=list(csv.DictReader(f))
    assert len(diag)==len(m['frames'])==31 and m['seed']==42
    return d,m,diag,raw.decode().splitlines()

def corrected(u):
    out=u.copy()
    out[...,1]-=10*u[...,0]
    out[...,4]+=50*u[...,0]-10*u[...,1]
    return out

def energy(row,boost):
    return float(row['energy'])-boost*float(row['momentum_x'])+.5*boost**2*float(row['mass'])

def pair(n):
    da,ma,sa,ta=read_run('kh_uniform',n)
    db,mb,sb,tb=read_run('kh_boosted',n)
    assert 'boost_x 10' in tb
    assert [l.replace('problem kh_boosted','problem kh_uniform') for l in tb if l!='boost_x 10']==ta
    assert ma['settings']['options']==mb['settings']['options']
    rows=[]
    for i,(ra,rb) in enumerate(zip(sa,sb)):
        a,b=ma['frames'][i],mb['frames'][i]
        times=[a['time'],b['time'],float(ra['time']),float(rb['time'])]
        np.testing.assert_allclose(np.array(times)*10,i,rtol=0,atol=1e-10)
        e0,e1=energy(ra,0),energy(rb,10)
        if not i:start0,start1=e0,e1
        row=dict(N=n,time=a['time'],accepted_steps_difference=int(rb['steps'])-int(ra['steps']),
                 magnetic_ratio=float(rb['magnetic'])/float(ra['magnetic']),
                 unboosted_energy_drift=(e0-start0)/start0,boosted_rest_energy_drift=(e1-start1)/start1,
                 boosted_lab_energy_drift=float(rb['energy'])/float(sb[0]['energy'])-1)
        rows.append(row)
        if n==256:
            native=kh.RESULTS/'kh-comparison/mhd-ale-kh256-22dec'/v.folder('kh_boosted',n)/'mhdale_ale_l2_r1/output'
            frame=native/f'abel_frame_{i:03d}.bin'
            meta=dict(l.split(None,1) for l in frame.with_suffix('.txt').read_text().splitlines() if l)
            assert int(meta['steps'])==int(rb['steps']) and abs(float(meta['time'])-b['time'])<1e-12
            raw=np.fromfile(frame,dtype='<f8').reshape((n,n,9),order='F')
            assert np.isfinite(raw).all() and int(meta['cells_empty'])==0
            np.testing.assert_allclose(.5*np.mean(np.sum(raw[...,5:8]**2,axis=2)),float(rb['magnetic']),rtol=2e-7)
            if 'file' in b:np.testing.assert_array_equal(raw.astype('<f4'),v.state(db/b['file'],n))
        if 'file' not in a or 'file' not in b:continue
        x=v.state(da/a['file'],n)
        y=corrected(v.state(db/b['file'],n))
        if not i:
            np.testing.assert_allclose(x,y,rtol=0,atol=1.6e-5)
            np.testing.assert_array_equal(x[...,[0,2,3,5,6,7]],y[...,[0,2,3,5,6,7]])
        for u,reported in ((x,ra),(y,rb)):
            np.testing.assert_allclose(.5*np.mean(np.sum(u[...,5:8]**2,axis=-1)),float(reported['magnetic']),rtol=1e-7)
        vx=x[...,1:4]/x[...,:1]
        vy=y[...,1:4]/y[...,:1]
        row.update(v.errors(y,x),velocity_L1=np.linalg.norm(vx-vy,axis=2).sum()/np.linalg.norm(vx,axis=2).sum())
        for width in (64,32,16):
            row[f'B_L1_N{width}']=v.errors(restrict(y,width),restrict(x,width))['magnetic_L1']
        if n==64:
            alt=kh.RESULTS/'mhd-ale-validation/results/control'/v.folder('kh_uniform',64)
            env=v.load(alt/'environment.toml')
            original=v.load(da.parent/'environment.toml')
            assert env['launcher']=='srun -n 8'
            for k in ('actual_seed','spec_sha256','settings','executable_sha256'):
                assert env[k]==original[k]
            other=v.state(alt/'mhdale_ale_l2_r1'/a['file'],n)
            row['four_vs_eight_rank_B_L1']=v.errors(other,x)['magnetic_L1']
        if i==30:
            ref=kh.ROOT/'sweep_results/kh_uniform-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
            meta=v.load(ref/'run.toml')
            assert meta['status']=='complete' and meta['N']==4096 and meta['frames'][-1]['time']==3
            target=v.state(ref/meta['frames'][-1]['restricted'][str(n)],n)
            row.update(unboosted_vs_ref=v.errors(x,target)['magnetic_L1'],boosted_vs_ref=v.errors(y,target)['magnetic_L1'])
    assert sum('velocity_L1' in r for r in rows)==(6 if n==256 else 31)
    return rows

if __name__=='__main__':
    rows=[]
    for n in (64,128,256):
        rows.extend(pair(n))
        print(rows[-1])
    with (kh.ROOT/'docs/mhdale-boost-check.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader()
        w.writerows(rows)
