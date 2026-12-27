"""Compare the smooth unperturbed shear estimate to early *perturbed* KH control histories."""
import csv
from pathlib import Path
import tomllib
import numpy as np
root=Path(__file__).resolve().parents[1]

def estimate(n):
    # At t=0, unit density and h=1/n. For (U(y),0), the minimum strain
    # eigenvalue is -|U'|/2 and D:D=U'^2/2. Only the quadratic term remains.
    y=(np.arange(65536)+.5)/65536
    slope=(np.cosh((y-.25)/.05)**-2-np.cosh((y-.75)/.05)**-2)/.05
    return np.mean(abs(slope)**3)/(2*n*n)

def inspect(n):
    data=root/f'newcodes_results/mhd-results-mhdale-l2full/kh_uniform-mhdale-ale_l2-run-N{n}-s42/data'
    d=data/'mhdale_ale_l2_r1'
    env=tomllib.loads((data/'environment.toml').read_text())
    meta=tomllib.loads((d/'run.toml').read_text())
    assert meta['N']==n and meta['seed']==42 and meta['status']=='complete' and meta['sampling_empty_cells_max']==0
    assert env['executable_sha256']=='4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c'
    with (d/'diagnostics.csv').open() as f:
        r=csv.DictReader(f)
        initial,final=next(r),next(r)
    dt=float(final['time'])-float(initial['time'])
    assert abs(dt-.1)<1e-10 and float(initial['time'])==0
    def rate(key):return (float(final[key])-float(initial[key]))/dt
    with (d/'output/magnetic_audit.csv').open() as f:
        audit=[x for x in csv.DictReader(f) if float(x['time'])<=dt+1e-12]
    assert abs(float(audit[-1]['time'])-dt)<1e-10
    pairs=[(a,b) for a,b in zip(audit,audit[1:]) if a['phase']=='pre_remap']
    assert all(b['phase']=='post_remap' and b['time']==a['time'] for a,b in pairs)
    def jumps(key):return sum(abs(float(b[key])-float(a[key])) for a,b in pairs)/dt
    return dict(N=n,idealized_initial_heating=estimate(n),sampled_kinetic_rate=rate('kinetic'),
                sampled_thermal_rate=rate('thermal'),sampled_magnetic_rate=rate('magnetic'),
                sampled_total_rate=rate('energy'),transfers=len(pairs),
                native_absolute_remap_total_rate=jumps('total_energy'),
                native_absolute_remap_magnetic_rate=jumps('magnetic_energy'))

if __name__=='__main__':
    rows=[inspect(n) for n in (64,128,256,512)]
    with (root/'docs/mhdale-early-shear.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
