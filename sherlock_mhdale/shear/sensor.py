"""Precondition and score the quadratic shear-switch experiment."""
from pathlib import Path
import csv
import sys
import numpy as np
here=Path(__file__).resolve().parent
base=here.parent/'mhd-ale-validation'
sys.path.insert(0,str(base))
import validation as v

def eligible():
    with (here.parent/'mhd-ale-steady/steady.csv').open() as f:rows=list(csv.DictReader(f))
    for n in (64,128):
        free=[r for r in rows if int(r['N'])==n and r['cadence']=='free' and float(r['time'])==.05]
        drift={int(r['viscosity']):float(r['vx_start_L1']) for r in free}
        if len(free)!=2 or any(int(r['remaps']) for r in free) or not drift[1]>max(1e-6,2*drift[0]):
            raise ValueError(f'no clear isolated shear signal at {n}: {drift}')
        print(n,drift)

def measure(floor):
    case=here/f'floor-{floor}'/v.folder('kh_uniform',64)
    d=case/'mhdale_ale_l2_r1'
    env=v.load(case/'environment.toml')
    if env['executable_sha256']!=(here/'built.sha256').read_text().split()[0] or env['launcher']!='srun -n 8':
        raise ValueError('binary or launcher changed')
    if env['spec_sha256']!='0da179f15b83c972c3f13870171e62588a8912d84d86e7f79476b0e6532e0e2f':
        raise ValueError('unexpected KH state')
    log=(d/'mhdale.log').read_text()
    switches=[float(line.split()[1]) for line in log.splitlines() if line.startswith('QUADRATIC_FLOOR ')]
    if switches!=[float(floor)] or 'viscosity 1, initial state limited L2' not in log:
        raise ValueError('solver options not confirmed')
    checks,a=v.inspect(case,'kh_uniform',64)
    ref=v.state(base/'kh_uniform-64.bin',64)
    early=v.state(d/'state_010.bin',64)
    target=v.state(here/'ref_N128_010.bin',128).reshape(64,2,64,2,9).mean(axis=(1,3))
    ratio=(early[...,2]/early[...,0]).std()/(target[...,2]/target[...,0]).std()
    stock=here.parent/'mhd-ale-cons-kh/mode-0'/v.folder('kh_uniform',64)/'mhdale_ale_l2_r1'
    np.testing.assert_array_equal(v.state(d/'state_000.bin',64),v.state(stock/'state_000.bin',64))
    if floor=='1':
        for frame in range(31):
            file=f'state_{frame:03d}.bin'
            np.testing.assert_array_equal(v.state(d/file,64),v.state(stock/file,64))
    result=dict(floor=floor,**checks,**v.budget(case,3),**v.errors(a,ref),
                vy_ratio_at_one=ratio,early_magnetic_L1=v.errors(early,target)['magnetic_L1'])
    result['valid']=min(checks['pmin'],checks['rhomin'])>0 and checks['divB']<1e-8
    return result

if __name__=='__main__':
    if sys.argv[1]=='eligible':eligible()
    else:
        floor=sys.argv[1]
        row=measure(floor)
        print(row)
        with (here/f'floor-{floor}.csv').open('w') as f:
            writer=csv.DictWriter(f,fieldnames=list(row))
            writer.writeheader()
            writer.writerow(row)
        if not row['valid']:raise SystemExit('failed physical checks')
