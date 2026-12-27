"""Independently audit the viscous KH pilot and measure its change in early growth."""
import csv
import numpy as np
from ale_admissibility import inspect
from ale_kh_growth import measure,ref,v,kh
from ale_kh_width import diagnostics
from ale_screen_accuracy import characterize
from ale_kh_bands import field,stats

root=kh.RESULTS/'mhd-ale-sensor'

def summary(floor):
    with (root/f'floor-{floor}.csv').open() as f:report,=csv.DictReader(f)
    data=root/f'floor-{floor}'/v.folder('kh_uniform',64)
    d=data/'mhdale_ale_l2_r1'
    stock=kh.RESULTS/'mhd-ale-cons-kh/mode-0'/v.folder('kh_uniform',64)/d.name
    env=v.load(data/'environment.toml')
    assert env['executable_sha256']==(root/'built.sha256').read_text().split()[0]
    assert env['launcher']=='srun -n 8' and env['actual_seed']==42
    assert env['spec_sha256']==v.load(stock.parent/'environment.toml')['spec_sha256']
    assert env['settings']['options']==v.load(stock.parent/'environment.toml')['settings']['options']
    log=(d/'mhdale.log').read_text()
    assert 'viscosity 1, initial state limited L2' in log
    assert [float(r.split()[1]) for r in log.splitlines() if r.startswith('QUADRATIC_FLOOR ')]==[float(floor)]
    for i in range(31 if floor=='1' else 1):
        name=f'state_{i:03d}.bin'
        assert (stock/name).read_bytes()==(d/name).read_bytes()
    if floor=='1':
        audit='output/magnetic_audit.csv'
        assert (stock/audit).read_bytes()==(d/audit).read_bytes()
    native=inspect(d)
    physical=not (native['first_phase'] or native['sampled_bad'])
    checks,a=v.inspect(data,'kh_uniform',64)
    history=list(measure(f'floor-{floor}',data,64))
    end=characterize(a,v.state(ref/'ref_N64_030.bin',64))
    budget=v.budget(data,3)
    early=dict(vy_ratio_at_one=history[10]['vy_ratio'],early_magnetic_L1=history[10]['magnetic_L1'])
    for key,val in (checks|budget|end|early).items():
        if key in report:np.testing.assert_allclose(val,float(report[key]),rtol=1e-10,atol=1e-13)
    widths=[diagnostics(v.state(d/f'state_{i:03d}.bin',64))[0] for i in (0,10)]
    with (d/'diagnostics.csv').open() as f:
        samples=list(csv.DictReader(f))
    assert abs(float(samples[1]['time'])-.1)<1e-11
    heat=float(samples[1]['thermal'])-float(samples[0]['thermal'])
    kinetic=float(samples[1]['kinetic'])-float(samples[0]['kinetic'])
    bands=stats(field(a),field(v.state(ref/'ref_N128_030.bin',128)))
    metrics={r['band']+'_'+k:r[k] for r in bands for k in ('power_ratio','correlation')}
    return dict(floor=floor,physical=physical,steps=int(samples[-1]['steps']),
                sampled_heat_first=heat,sampled_kinetic_first=kinetic,**metrics,**checks,**budget,**early,
                width_change=widths[1]-widths[0],growth_at_one=history[10]['growth_ratio'],
                mean_B_L1=np.mean([r['magnetic_L1'] for r in history[1:]]),
                mean_rho_L1=np.mean([r['density_L1'] for r in history[1:]]),**end)

if __name__=='__main__':
    rows=[summary(x) for x in ('1','0.1','0') if (root/f'floor-{x}.csv').exists()]
    if not rows:raise SystemExit('No completed shear sensor pilots')
    with (kh.ROOT/'docs/mhdale-sensor.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:print(r)
