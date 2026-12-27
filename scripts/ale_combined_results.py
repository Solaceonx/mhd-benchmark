"""Compare global conservation and potential compensation at both viscosity settings."""
import csv
import numpy as np
from ale_admissibility import inspect
from ale_conservation_results import summary,kh,v,restrict
from ale_kh_growth import measure
from ale_kh_references import reference,ref
from ale_ot_history import errors
from ale_kh_bands import field,stats as bands

def analyze(root,mode,refs):
    sensor=root.name=='mhd-ale-combined'
    data=root/f'mode-{mode}'/v.folder('kh_uniform',64)
    d=data/'mhdale_ale_l2_r1'
    old=(kh.RESULTS/'mhd-ale-sensor/floor-0' if sensor else root/'mode-0')/v.folder('kh_uniform',64)
    env=v.load(data/'environment.toml')
    prior=v.load(old/'environment.toml')
    for key in ('actual_N','actual_seed','launcher','spec_sha256','variant'):
        assert env[key]==prior[key]
    assert env['actual_seed']==42 and env['launcher']=='srun -n 8'
    assert env['executable_sha256']==(root/'built.sha256').read_text().split()[0]
    opts=env['settings']['options']
    assert opts==prior['settings']['options'] and opts in (d/'command.txt').read_text()
    log=(d/'mhdale.log').read_text()
    assert 'viscosity 1, initial state limited L2' in log
    assert [float(s.split()[1]) for s in log.splitlines() if s.startswith('QUADRATIC_FLOOR ')]==([0.] if sensor else [])
    native=inspect(d)
    assert not native['sampled_bad'] and not native['first_phase']
    stats=summary(mode,root)
    assert stats['passed']
    frames=v.load(d/'run.toml')['frames']
    if sensor and not mode:
        for f in ['output/magnetic_audit.csv']+[r['file'] for r in frames]:
            assert (d/f).read_bytes()==(old/d.name/f).read_bytes()
    assert (d/'state_000.bin').read_bytes()==(old/d.name/'state_000.bin').read_bytes()
    growth=list(measure('run',data,64))
    snapshots=[v.state(d/f['file'],64) for f in frames]
    row=dict(viscosity='sensor' if sensor else 'stock',mode=mode,growth_t1=growth[10]['growth_ratio'],
             **{k:stats[k] for k in ('seconds','remaps','drift_pct','energy_jump_pct','peak_energy_jump',
                'magnetic_jump_pct','absolute_jump_pct','native_B_energy','sampled_fraction')})
    for code,target in refs.items():
        series=[errors(a,b) for a,b in zip(snapshots[1:],target[1:],strict=True)]
        for k in series[0]:row[f'{code}_mean_{k}']=np.mean([x[k] for x in series])
        row[f'{code}_final_magnetic_L1']=series[-1]['magnetic_L1']
        for band in bands(field(snapshots[-1]),field(target[-1])):
            for k in ('power_ratio','correlation','relative_rms'):
                row[f"{code}_{band['band']}_{k}"]=band[k]
    return row

def main():
    other=kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
    refs={code:[restrict(a,64) for a in reference(d,code)] for code,d in [('athenak',ref),('ramses',other)]}
    results=[]
    for folder in ('mhd-ale-cons-kh','mhd-ale-combined'):
        root=kh.RESULTS/folder
        for mode in range(3):
            if not (root/f'mode-{mode}.json').is_file():continue
            row=analyze(root,mode,refs)
            results.append(row)
            print(folder,mode,*(round(row[k],7) for k in ('growth_t1','drift_pct','magnetic_jump_pct',
                  'athenak_mean_magnetic_L1','athenak_final_magnetic_L1','ramses_mean_magnetic_L1')))
    with (kh.ROOT/'docs/mhdale-combined.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(results[0]))
        w.writeheader()
        w.writerows(results)

if __name__=='__main__':main()
