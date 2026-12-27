"""Compare stock degree, viscosity and boost choices at identical KH times."""
import csv
import numpy as np
import json
from ale_sensor_refinement import kh,v
import stock
from ale_kh_growth import modes,restrict
from ale_boost_check import corrected
from ale_ot_history import errors
from ale_validation_progress import score,path
from ale_kh_viscosity import runs
stock.here=kh.RESULTS/'mhd-ale-kh-stock'
stock.base=kh.RESULTS/'mhd-ale-validation'

def load(data,name='mhdale_ale_l2_r1'):
    d=data/name
    meta=v.load(d/'run.toml')
    assert len(meta['frames'])==31 and all(abs(r['time']-i/10)<1e-10 for i,r in enumerate(meta['frames']))
    return [v.state(d/r['file'],64) for r in meta['frames']]

def series(test,mode,d):
    assert score(test,64,mode)['status']=='ok'
    yield 'on',load(path(test,64,mode))
    if test=='kh_uniform':yield 'off',load(next(data for schedule,label,data in runs(64) if schedule==mode and label=='off'))
    for visc in ([1,0] if test=='kh_uniform' else [0]):
        work=stock.here/f'{test}-{mode}-v{visc}'
        if not (work/'result.json').exists():continue
        row=json.loads((work/'result.json').read_text())
        checked=stock.check(test,mode,visc,v.state(d/'ref_N64_030.bin',64))
        for k,x in checked.items():
            if isinstance(x,(str,bool)):assert row[k]==x
            else:np.testing.assert_allclose(row[k],x,rtol=1e-8,atol=1e-11)
        assert checked['valid']
        label=('q4-' if test=='kh_uniform' else '')+('on' if visc else 'off')
        yield label,load(work/'data','mhdale_'+row['variant']+'_r1')

def timing(mode,label):
    d1=path('kh_uniform',64,mode) if label=='on' else next(d for m,k,d in runs(64) if m==mode and k=='off')
    d2=path('kh_boosted',64,mode) if label=='on' else stock.here/f'kh_boosted-{mode}-v0/data'
    def history(d):
        with (d/'mhdale_ale_l2_r1/output/magnetic_audit.csv').open() as f:
            return [(r['phase'],float(r['time'])) for r in csv.DictReader(f)]
    x,y=history(d1),history(d2)
    same=([a[0] for a in x]==[a[0] for a in y])
    return dict(audit_rows=len(x),boost_rows=len(y),same_phases=same,same_times=x==y)

def main():
    rows=[]
    for mode in ('control','distortion'):
        uniform={}
        for test in ('kh_uniform','kh_boosted','kh_localized'):
            target='kh_uniform' if test=='kh_boosted' else test
            d=kh.ROOT/f'sweep_results/{target}-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
            meta=v.load(d/'run.toml')
            assert meta['N']==4096 and meta['status']=='complete' and meta['test']==target
            assert len(meta['frames'])==31 and all(abs(r['time']-i/10)<1e-10 for i,r in enumerate(meta['frames']))
            b=[restrict(v.state(d/r['restricted']['128'],128),64) for r in meta['frames']]
            for label,a in series(test,mode,d):
                if test=='kh_uniform':uniform[label]=a
                if test=='kh_boosted':
                    # U=10, so each 0.1 time interval covers one full periodic box.
                    a=[corrected(x) for x in a]
                    np.testing.assert_allclose(a[0][...,:8],uniform[label][0][...,:8],rtol=0,atol=2e-5)
                g=(modes(a[10])[0]/modes(a[0])[0])/(modes(b[10])[0]/modes(b[0])[0])
                row=dict(test=test,mode=mode,viscosity=label,growth=g)
                for prefix,compare in [('ref',b),('boost',uniform.get(label) if test=='kh_boosted' else None)]:
                    if compare is None:continue
                    e=[errors(x,y) for x,y in zip(a[1:],compare[1:],strict=True)]
                    for k in e[0]:
                        row[f'{prefix}_mean_{k}']=np.mean([r[k] for r in e])
                        row[f'{prefix}_final_{k}']=e[-1][k]
                if test=='kh_boosted':
                    row.update(timing(mode,label))
                    e=[u[...,4].mean() for u in a]
                    row['rest_energy_drift_pct']=100*(e[-1]/e[0]-1)
                rows.append(row)
                print(test,mode,label,*(round(row.get(k,0),6) for k in ['growth','ref_mean_density_L1','ref_mean_magnetic_L1','ref_final_magnetic_L1','boost_mean_magnetic_L1']))
    with (kh.ROOT/'docs/mhdale-stock-pilots.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader()
        w.writerows(rows)

if __name__=='__main__':main()
