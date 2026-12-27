"""Localized KH field and growth histories, with strip flux and onset time."""
import csv
import numpy as np
from ale_localized_flux import kh,v,m,ref,score,strip,path,test,labels,restrict
from ale_kh_growth import modes
from ale_kh_stage import crossing
from ale_ot_history import errors
from ale_kh_partial import native,base

def recovered_frames(d,meta):
    source=base/d.parent.relative_to(kh.RESULTS)
    if not (source/d.name/'output/abel_frame_029.bin').exists():return None
    assert v.load(source/'environment.toml')==v.load(d.parent/'environment.toml')
    fields=list(native(source,256,29))
    fields.append(v.state(d/meta['frames'][-1]['file'],256))
    with (d/'diagnostics.csv').open() as f:diag=list(csv.DictReader(f))
    for i,(a,r,frame) in enumerate(zip(fields,diag,meta['frames'],strict=True)):
        assert abs(float(r['time'])-i/10)<1e-10
        if 'file' in frame:np.testing.assert_array_equal(a,v.state(d/frame['file'],256))
        b=strip(a)
        np.testing.assert_allclose([b['Brms'],b['Bmax'],a[...,0].mean(),a[...,4].mean()],
            [float(r[k]) for k in ('leak_band_brms','leak_band_bmax','mass','energy')],rtol=1e-6)
        if i<30:
            note=dict(line.split() for line in (source/d.name/f'output/abel_frame_{i:03d}.txt').read_text().splitlines())
            assert int(note['steps'])==int(r['steps'])
    return fields

sample=(0,6,12,18,24,30)

def summarize(n,mode,sparse=False):
    d=path(test,n,mode)/'mhdale_ale_l2_r1'
    if not (d/'run.toml').is_file():return []
    meta=v.load(d/'run.toml')
    if not meta['postprocessed']:return []
    assert score(test,n,mode)['status']=='ok'
    if n==128 and mode=='control':
        old=kh.RESULTS/'mhd-results-mhdale-l2full'/v.folder(test,n)/d.name
        for name in ['output/magnetic_audit.csv','diagnostics.csv']+[r['file'] for r in meta['frames']]:
            assert (d/name).read_bytes()==(old/name).read_bytes()
    fields=recovered_frames(d,meta) if n==256 and not sparse else None
    if n==256 and not sparse and fields is None:return []
    rows=[]
    for i,(f,r) in enumerate(zip(meta['frames'],m['frames'],strict=True)):
        assert abs(f['time']-r['time'])<1e-10 and abs(f['time']-i/10)<1e-10
        if sparse and i not in sample:continue
        a=fields[i] if fields is not None else v.state(d/f['file'],n)
        if sparse or n==256:
            b=restrict(v.state(ref/r['restricted']['256'],256),n)
            if n<=128:
                np.testing.assert_allclose(b[...,:8],restrict(v.state(ref/r['restricted']['128'],128),n)[...,:8],atol=2e-7,rtol=2e-7)
        else:
            b=restrict(v.state(ref/r['restricted']['128'],128),n)
        g,h=modes(a)[0],modes(b)[0]
        x,y=strip(a),strip(b)
        coarse={}
        if sparse:
            coarse={'coarse32_magnetic_L1':v.errors(restrict(a,32),restrict(b,32))['magnetic_L1']}
        if i==0:
            g0,h0=g,h
            x0,y0=x['signed'],y['signed']
        rows.append(dict(N=n,case=mode,time=i/10,growth_ratio=(g/g0)/(h/h0),
                         upper_change=x['signed']-x0,upper_ref=y['signed']-y0,
                         upper_rms=x['Brms'],upper_rms_ref=y['Brms'],
                         **errors(a,b),**coarse))
    assert len(rows)==(len(sample) if sparse else 31)
    return rows

def main():
    history,stats=[],[]
    for n in (64,128,256):
        for mode in labels:
            rows=summarize(n,mode)
            if not rows:continue
            history.extend(rows)
            if mode=='control':original=rows
            row=dict(N=n,case=mode,growth_1=rows[10]['growth_ratio'])
            for field in ('density_L1','velocity_L1','magnetic_L1'):
                row['mean_'+field]=np.mean([r[field] for r in rows[1:]])
                row['wins_'+field]=sum(a[field]<b[field] for a,b in zip(rows[1:],original[1:]))
            for field in ('upper_change','upper_ref'):
                t=crossing(np.array([r[field] for r in rows]),.1)
                row['time10_'+field]=t/10 if t is not None else ''
            stats.append(row)
            print(*(round(float(z),6) if isinstance(z,(float,np.floating)) else z for z in row.values()))
    cadence_sensitivity(history)
    for name,data in [('history',history),('summary',stats)]:
        with (kh.ROOT/f'docs/mhdale-localized-{name}.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]))
            w.writeheader()
            w.writerows(data)
def cadence_sensitivity(history):
    # Each offset uses five outputs separated by 0.6. Together they cover all 30.
    rows=[]
    for n in sorted({r['N'] for r in history}):
        controls=[r for r in history if r['N']==n and r['case']=='control'][1:]
        for mode in labels:
            if mode=='control':continue
            group=[r for r in history if r['N']==n and r['case']==mode][1:]
            if not group:continue
            assert len(controls)==len(group)==30
            for field in ('density_L1','velocity_L1','magnetic_L1'):
                def means(points):
                    return np.array([r[field] for r in points]).reshape(5,6).mean(axis=0)
                change=100*(means(group)/means(controls)-1)
                rows.append(dict(N=n,case=mode,field=field,winning_offsets=int(sum(change<0)),
                                 min_pct=min(change),max_pct=max(change),common_pct=change[-1]))
    with (kh.ROOT/'docs/mhdale-localized-cadence.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def sparse_comparison():
    records=[]
    for n in (64,128,256):
        for mode in labels:
            rows=summarize(n,mode,sparse=True)
            if not rows:continue
            for r in rows[1:]:
                r['strip_change_error']=abs(r['upper_change']-r['upper_ref'])
                r['strip_rms_error']=abs(r['upper_rms']-r['upper_rms_ref'])
            keys=('density_L1','velocity_L1','magnetic_L1','coarse32_magnetic_L1','strip_change_error','strip_rms_error')
            records.append(dict(N=n,case=mode,frames=len(rows)-1,
                                **{k:np.mean([r[k] for r in rows[1:]]) for k in keys}))
    with (kh.ROOT/'docs/mhdale-localized-sparse.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]))
        w.writeheader()
        w.writerows(records)

if __name__=='__main__':
    main()
    sparse_comparison()
