"""Recheck native thermal events, archived controls and final blast errors."""
import csv
import sys
import numpy as np
from ale_validation_progress import kh,v,path,reference
from ale_ot_history import errors
sys.path.insert(0,str(kh.ROOT/'sherlock_mhdale/thermal'))
import analyze

root=kh.RESULTS/'mhd-ale-thermal'
analyze.here=root
test=analyze.test


def study():
    ref=reference(test,64)
    np.testing.assert_array_equal(v.state(v.HERE/"blast_2d_b50-64.bin",64),ref)
    old=path(test,64,'control')/'mhdale_ale_l2_r1'
    with (root/'thermal.csv').open() as f:
        reports=list(csv.DictReader(f))
    assert tuple(r['case'] for r in reports)==analyze.labels
    for report in reports:
        label=report['case']
        data=root/'results'/label/v.folder(test,64)
        d=data/'mhdale_ale_l2_r1'
        if report.get('error'):
            print(label,report['error'])
            continue
        row=analyze.scan(label)
        meta=v.load(d/'run.toml')
        assert len(meta['frames'])==11 and meta['seed']==42
        for i,frame in enumerate(meta['frames']):
            assert abs(frame['time']-i*.001)<1e-10
            if label=='stock' or (not i and label!='piecewise_constant'):
                assert (d/frame['file']).read_bytes()==(old/frame['file']).read_bytes()
        with (d/'output/magnetic_audit.csv').open() as f:
            audit=list(csv.DictReader(f))
        field=np.array([[r[k] for k in ('mean_Bx','mean_By','mean_Bz')] for r in audit],float)
        flux=np.max(np.linalg.norm(field-field[0],axis=1))
        with (d/'mhdale.log').open() as f:
            log=[line.split() for line in f if line.startswith('THERM ')]
        assert len(log)==1+meta['steps']+meta['remaps']
        events=np.array([l[3:] for l in log],float)
        for k,val in row.items():
            if isinstance(val,(str,bool)):assert str(val)==report[k]
            else:np.testing.assert_allclose(val,float(report[k]),rtol=1e-10)
        final=errors(v.state(d/meta['frames'][-1]['file'],64),ref)
        np.testing.assert_allclose([row[k] for k in v.errors(ref,ref)],[final[k] for k in v.errors(ref,ref)],rtol=1e-6)
        yield dict(case=label,**row,velocity_L1=final['velocity_L1'],mean_field_change=flux,
                   passed=row['positive'] and flux<1e-10 and row['divB']<1e-8,
                   redistributed_steps=int((events[:,5]>0).sum()),min_scale=events[:,6].min(),
                   raw_negative_steps=sum(l[2]=='step' and float(l[5])<=0 for l in log),
                   raw_negative_remaps=sum(l[2]=='remap' and float(l[5])<=0 for l in log))


if __name__=='__main__':
    analyze.base=v.HERE
    rows=list(study())
    with (kh.ROOT/'docs/mhdale-thermal.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r['case'],r['passed'],*(f'{r[k]:.5g}' for k in ('pmin','accepted_e_min','drift_pct','density_L1','magnetic_L1','velocity_L1','redistributed_heat','redistributed_steps','limited_events')))
