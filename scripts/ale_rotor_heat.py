"""Check thermal limiter results and late pressure/velocity on the rotor."""
import csv
import sys
import numpy as np
from ale_validation_progress import kh,v,reference
from ale_ot_history import errors
sys.path.insert(0,str(kh.ROOT/'sherlock_mhdale/thermal'))
import rotor

rotor.here=kh.RESULTS/'mhd-ale-rotor-heat'
rotor.base=v.HERE


def pressure(u,gamma):
    return (gamma-1)*(u[...,4]-.5*((u[...,1:4]**2).sum(axis=-1)/u[...,0]+(u[...,5:8]**2).sum(axis=-1)))


def study():
    with (rotor.here/'rotor.csv').open() as f:
        reports=list(csv.DictReader(f))
    for r in reports:
        n,key=int(r['N']),r['case']
        ref=reference('rotor',n)
        np.testing.assert_array_equal(ref,v.state(v.HERE/f'rotor-{n}.bin',n))
        row=rotor.scan(n,key)
        for field,val in row.items():
            if isinstance(val,(str,bool,np.bool_)):assert str(val)==r[field]
            else:np.testing.assert_allclose(val,float(r[field]),rtol=1e-9)
        d=rotor.here/f'N{n}'/key/v.folder('rotor',n)/'mhdale_ale_l2_r1'
        with (d/'output/magnetic_audit.csv').open() as f:
            field=np.array([[x[k] for k in ('mean_Bx','mean_By','mean_Bz')] for x in csv.DictReader(f)],float)
        drift=np.linalg.norm(field-field[0],axis=1).max()
        assert drift<1e-10
        m=v.load(d/'run.toml')
        assert len(m['frames'])==16 and all(abs(x['time']-i*.01)<1e-10 for i,x in enumerate(m['frames']))
        a=v.state(d/m['frames'][-1]['file'],n)
        p,q=pressure(a,m['gamma']),pressure(ref,m['gamma'])
        yield dict(**row,mean_field_change=drift,velocity_L1=errors(a,ref)['velocity_L1'],
                   pressure_L1=abs(p-q).sum()/abs(q).sum())


if __name__=='__main__':
    rows=list(study())
    with (kh.ROOT/'docs/mhdale-rotor-heat.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r['N'],r['case'],r['passes'],r['first_bad_phase'],*(f'{r[k]:.5g}' for k in
              ('minimum_corrected_e','step_bad_after','remap_bad_after','drift_pct','density_L1',
               'magnetic_L1','velocity_L1','pressure_L1','redistributed')))
