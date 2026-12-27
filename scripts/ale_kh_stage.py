"""Diagnostic only. Keep reference field fixed and match KH stages using velocity only."""
import csv
import hashlib
import numpy as np
from ale_kh_growth import kh,v,ref,cases,modes,restrict
from ale_boost_check import read_run,corrected

def crossing(y,threshold):
    # Use only the first upward crossing. No post-saturation matching.
    idx=np.flatnonzero((y[:-1]<threshold)&(y[1:]>=threshold))
    if not idx.size:return None
    i=idx[0]
    return i+(threshold-y[i])/(y[i+1]-y[i])

def at(frames,index):
    i=int(np.floor(index))
    if i==len(frames)-1:return frames[i]
    return frames[i]+(index-i)*(frames[i+1]-frames[i])

def error(x,b):
    e=v.errors(x,b)
    bx=x[...,5:8]
    by=b[...,5:8]
    return dict(B=e['magnetic_L1'],rho=e['density_L1'],
                B_power=np.sum(bx*bx)/np.sum(by*by),
                B_abs=np.linalg.norm(bx-by,axis=2).mean())

def compare(label,n,fields,target):
    x,y=(np.array([modes(u)[0] for u in frames]) for frames in (fields,target))
    for stage in (.05,.2,.4):
        i,j=(crossing(a,stage) for a in (x,y))
        if j is None:raise ValueError('reference failed to reach stage')
        if i is None:
            yield dict(case=label,N=n,stage=stage,reference_time=j/10,status='unreached')
            continue
        b=at(target,j)
        equal=error(at(fields,j),b)
        matched=error(at(fields,i),b)
        # Check sensitivity to smoothing by using only actual snapshots too.
        ni,nj=int(round(i)),int(round(j))
        raw1=error(fields[nj],target[nj])
        raw2=error(fields[ni],target[nj])
        yield dict(case=label,N=n,stage=stage,reference_time=j/10,ALE_time=i/10,lag=(i-j)/10,status='reached',
                   growth_at_one=x[10]/x[0]*y[0]/y[10],
                   **{'equal_'+k:z for k,z in equal.items()},**{'matched_'+k:z for k,z in matched.items()},
                   raw_equal_B=raw1['B'],raw_matched_B=raw2['B'],
                   raw_ALE_amplitude=x[ni],raw_reference_amplitude=y[nj])

def old_degree(n):
    common=None
    for degree,variant in [(2,'ale_l2'),(4,'ale_l2_q4')]:
        data=kh.RESULTS/'mhd-ale-early-degree'/f'kh_uniform-mhdale-{variant}-run-N{n}-s42/data'
        d=data/f'mhdale_{variant}_r1'
        env=v.load(data/'environment.toml')
        m=v.load(d/'run.toml')
        spec=hashlib.sha256((data/'ic.spec').read_bytes()).hexdigest()
        assert env['spec_sha256']==spec and (common is None or spec==common)
        common=spec
        assert env['launcher']==f'srun -n {n//16}'
        assert env['executable_sha256']=='4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c'
        assert env['settings']['env']==('ABEL_IC=l2' if degree==2 else 'ABEL_IC=l2 ABEL_ELEM_CELLS=4 ABEL_IC_ORDER=3')
        cmd=(d/'command.txt').read_text()
        assert f'-ok {degree} -ot {degree-1} -or {degree-1} -oa {degree+1} -s 3 -cfl 0.5' in cmd
        assert '-fsr -fsri 10' in cmd and m['status']=='complete' and m['postprocessed']
        assert m['sampling_empty_cells_max']==0 and m['native_divergence_error_max']<1e-8
        with (d/'diagnostics.csv').open() as f:diag=list(csv.DictReader(f))
        assert len(diag)==len(m['frames'])==31 and all(r['finite']=='true' and min(float(r[k]) for k in ('rho_min','pressure_min'))>0 for r in diag)
        assert all(abs(r['time']-i/10)<1e-10 for i,r in enumerate(m['frames']))
        yield f'degree-{degree}',[v.state(d/r['file'],n) for r in m['frames']]

def main():
    meta=v.load(ref/'run.toml')
    assert meta['status']=='complete' and meta['N']==4096 and len(meta['frames'])==31
    assert all(abs(r['time']-i/10)<1e-10 for i,r in enumerate(meta['frames']))
    full=[v.state(ref/r['restricted']['128'],128) for r in meta['frames']]
    targets={128:full,64:[restrict(a,64) for a in full]}
    rows=[]
    # Native 256² output is available at every time only in the boosted case.
    # All stored times correspond to an integer translation across the box.
    _,boost,_,_=read_run('kh_boosted',256)
    d=kh.RESULTS/'kh-comparison/mhd-ale-kh256-22dec'/v.folder('kh_boosted',256)/'mhdale_ale_l2_r1/output'
    fields=[]
    for i,r in enumerate(boost['frames']):
        assert abs(r['time']*10-i)<1e-10
        u=np.fromfile(d/f'abel_frame_{i:03d}.bin',dtype='<f8').reshape((256,256,9),order='F')
        fields.append(restrict(corrected(u),128))
    rows.extend(compare('boosted-restricted128',256,fields,targets[128]))
    for n in (64,128):
        for label,fields in old_degree(n):
            rows.extend(compare(label,n,fields,targets[n]))
    for label,root,n in cases():
        data=root if label.startswith('screen-') else root/v.folder('kh_uniform',n)
        d=data/'mhdale_ale_l2_r1'
        if not (d/'run.toml').is_file():continue
        m=v.load(d/'run.toml')
        if not m.get('postprocessed'):continue
        checks,_=v.inspect(data,'kh_uniform',n)
        if min(checks['pmin'],checks['rhomin'])<=0 or checks['divB']>1e-8:continue
        assert len(m['frames'])==31 and all(abs(r['time']-i/10)<1e-10 for i,r in enumerate(m['frames']))
        fields=[v.state(d/r['file'],n) for r in m['frames']]
        rows.extend(compare(label,n,fields,targets[n]))
    with (kh.ROOT/'docs/mhdale-kh-stage.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        if r['status']=='reached':
            print(r['case'],r['N'],*(round(float(r[k]),4) for k in ('stage','reference_time','ALE_time','lag','equal_B','matched_B','raw_equal_B','raw_matched_B')))

if __name__=='__main__':main()
