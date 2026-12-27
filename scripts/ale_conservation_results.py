"""Recheck completed private KH runs using downloaded logs and archived references."""
import csv
import json
import numpy as np
from ale_screen_accuracy import kh, v, characterize, restrict

root=kh.RESULTS/'mhd-ale-cons-kh'
ref=kh.ROOT/'sweep_results/kh_uniform-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
def summary(mode,root=root):
    report=json.loads((root/f'mode-{mode}.json').read_text())
    data=root/f'mode-{mode}'/v.folder('kh_uniform',64)
    d=data/'mhdale_ale_l2_r1'
    checks,a=v.inspect(data,'kh_uniform',64)
    budget=v.budget(data,3)
    final=characterize(a,v.state(ref/'ref_N64_030.bin',64))
    for key,val in (checks|budget|final).items():
        if key in report:
            np.testing.assert_allclose(val,report[key],rtol=1e-10,atol=1e-13)
    with (d/'output/magnetic_audit.csv').open() as f:
        rows=list(csv.DictReader(f))
    pre=[r for r in rows if r['phase']=='pre_remap']
    post=[r for r in rows if r['phase']=='post_remap']
    assert len(pre)==len(post)==checks['remaps']
    assert all(x['time']==y['time'] for x,y in zip(pre,post))
    peak=max(abs(float(x['total_energy'])-float(y['total_energy'])) for x,y in zip(pre,post))
    assert peak==report['peak_energy_jump']
    if mode:
        with (d/'mhdale.log').open() as f:
            corrections=np.array([line.split()[1:] for line in f if line.startswith('BUDGET ')],float)
        assert corrections.shape==(len(pre),7) and (corrections[:,0]==mode).all()
        assert abs(corrections[:,3:]).max()<1e-10 and peak<1e-10
    at_one=characterize(v.state(d/'state_010.bin',64),restrict(v.state(ref/'ref_N128_010.bin',128),64))
    ramses=v.state(kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1/ref_N64_030.bin',64)
    sampled_B_energy=.5*np.sum(a[...,5:8]**2,axis=-1).mean()
    native_B_energy=float(rows[-1]['magnetic_energy'])
    return dict(mode=mode,native_B_energy=native_B_energy,sampled_B_energy=sampled_B_energy,
                sampled_fraction=sampled_B_energy/native_B_energy,magnetic_L1_RAMSES=v.errors(a,ramses)['magnetic_L1'],**checks,**budget,**final,peak_energy_jump=peak,vy_ratio_at_one=at_one['vy_ratio'],
                magnetic_L1_at_one=at_one['magnetic_L1'],passed=report['passed'])

if __name__=='__main__':
    results=[summary(i) for i in range(3) if (root/f'mode-{i}.json').is_file()]
    if not results:raise SystemExit('No completed KH runs')
    with (kh.ROOT/'docs/mhdale-conservation.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(results[0]))
        w.writeheader()
        w.writerows(results)
