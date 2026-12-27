"""Compare matched-time KH viscosity runs with the original adaptive trajectory."""
import csv
import numpy as np
from ale_kh_growth import base,ref,kh,modes,v,restrict
from pathlib import Path
import sys
sys.path.insert(0,str(kh.ROOT/'sherlock_mhdale/shear'))
from replay import timeline

def compare(root):
    original=base/'mhd-ale-cons-kh/mode-0'/v.folder('kh_uniform',64)/'mhdale_ale_l2_r1'
    with (original/'output/magnetic_audit.csv').open() as f:
        ts,transfers=timeline(f)
    expected=np.column_stack([.5*(ts+np.r_[0.,ts[:-1]]),ts]).ravel()
    np.testing.assert_allclose(np.loadtxt(root/'schedule.dat'),expected,atol=1e-14,rtol=0)
    assert len(expected)==2976 and len(transfers)==148
    rows=[]
    for case in ('1','off','0.1','0'):
        folder=root/case
        with (folder/'growth.csv').open() as f:
            reports=list(csv.DictReader(f))
        assert len(reports)==11
        with (folder/'output/magnetic_audit.csv').open() as f:
            actual,remaps=timeline(f)
        np.testing.assert_allclose(actual,expected,atol=2e-14,rtol=0)
        np.testing.assert_allclose(remaps,transfers,atol=2e-14,rtol=0)
        log=(folder/'solver.log').read_text()
        visc=int(case!='off')
        assert f'viscosity {visc}, initial state limited L2' in log
        floors=[float(x.split()[1]) for x in log.splitlines() if x.startswith('QUADRATIC_FLOOR ')]
        assert floors==([float(case)] if visc else [])
        with (folder/'output/magnetic_audit.csv').open() as f:
            audit=list(csv.DictReader(f))
        assert audit[-1]['phase']=='accepted_step' and float(audit[-1]['time'])==1.
        flux=np.asarray([[r[k] for k in ('mean_Bx','mean_By','mean_Bz')] for r in audit],float)
        assert np.linalg.norm(flux-flux[0],axis=1).max()<1e-10
        div=np.abs(np.loadtxt(folder/'output/B_divergence_error.dat',ndmin=2)[:,1]).max()
        energy={float(r['time']):float(r['total_energy']) for r in audit if r['phase'] in ('initial','accepted_step')}
        for i,row in enumerate(reports):
            assert row['case']==case and abs(float(row['time'])-.1*i)<1e-12
            assert float(row['pressure_min'])>0 and float(row['rho_min'])>0 and float(row['divmax'])<1e-8
            p=folder/f'output/abel_frame_{i:03d}.bin'
            u=np.fromfile(p,dtype='<f8').reshape((64,64,9),order='F')
            info=dict(l.split(None,1) for l in p.with_suffix('.txt').read_text().splitlines() if l.strip())
            assert abs(float(info['time'])-i/10)<1e-12 and int(info['cells_empty'])==0
            assert int(info['steps'])==int(row['steps'])==np.count_nonzero(expected<=i/10+1e-12)
            assert int(info['samples_missing'])==int(row['missing'])
            rho=u[...,0]
            pressure=(2/3)*(u[...,4]-.5*((u[...,1:4]**2).sum(axis=2)/rho+(u[...,5:8]**2).sum(axis=2)))
            assert np.isfinite(u).all()
            np.testing.assert_allclose([rho.min(),pressure.min(),div],
                                       [float(row[k]) for k in ('rho_min','pressure_min','divmax')],rtol=1e-12)
            t=min(energy,key=lambda t:abs(t-i/10))
            assert abs(t-i/10)<1e-12
            row['drift_pct']=100*(energy[t]/energy[0.]-1)
            b=restrict(v.state(ref/f'ref_N128_{i:03d}.bin',128),64)
            old=v.state(original/f'state_{i:03d}.bin',64)
            amp,rms=modes(u)
            target,_=modes(b)
            baseline,_=modes(old)
            if not i:
                np.testing.assert_array_equal(u.astype('<f4'),old)
                a0,b0,c0=amp,target,baseline
            growth=amp/a0
            np.testing.assert_allclose(growth,float(row['growth']),rtol=1e-10)
            rows.append(dict(**row,growth_ratio=growth/(target/b0),adaptive_control_ratio=(baseline/c0)/(target/b0),
                             seeded_power_fraction=(amp/rms)**2,**v.errors(u,b)))
    return rows

if __name__=='__main__':
    rows=compare(base/'mhd-ale-replay')
    with (kh.ROOT/'docs/mhdale-replay.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for r in rows[10::11]:print(r['case'],r['growth_ratio'],r['magnetic_L1'])
