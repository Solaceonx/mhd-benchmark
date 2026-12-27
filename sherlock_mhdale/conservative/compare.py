"""Compare postprocessed KH endpoints with the same AthenaK restriction as the remap screen."""
from pathlib import Path
import csv
import json
import sys
import numpy as np

root=Path(__file__).resolve().parent
base=root.parent/'mhd-ale-validation'
sys.path.insert(0,str(base))
import validation as v

def check(mode):
    data=root/f'mode-{mode}'/v.folder('kh_uniform',64)
    env=v.load(data/'environment.toml')
    d=data/'mhdale_ale_l2_r1'
    if (env['executable_sha256']!=(root/'built.sha256').read_text().split()[0]
        or env['spec_sha256']!='0da179f15b83c972c3f13870171e62588a8912d84d86e7f79476b0e6532e0e2f'
        or env['launcher']!='srun -n 8' or env['settings']['env']!='ABEL_IC=l2'
        or '-fsri 10 ' not in (d/'command.txt').read_text()):
        raise ValueError('unexpected binary, spec, ranks or settings')
    checks,a=v.inspect(data,'kh_uniform',64)
    result=dict(mode=mode,**checks,**v.errors(a,v.state(base/'kh_uniform-64.bin',64)),**v.budget(data,3))
    with (d/'mhdale.log').open() as log:
        records=[line.split()[1:] for line in log if line.startswith('BUDGET ')]
    if len(records)!=(checks['remaps'] if mode else 0) or any(int(x[0])!=mode for x in records):
        raise ValueError('missing or mismatched conservation record')
    with (d/'output/magnetic_audit.csv').open() as f:
        audit=list(csv.DictReader(f))
    pairs=[(a,b) for a,b in zip(audit,audit[1:]) if a['phase']=='pre_remap']
    if len(pairs)!=checks['remaps'] or not pairs: raise ValueError('remap count mismatch')
    result['peak_energy_jump']=max(abs(float(b['total_energy'])-float(a['total_energy'])) for a,b in pairs)
    result['late_jump_pct']=100*sum(float(b['magnetic_energy'])-float(a['magnetic_energy']) for a,b in pairs if float(a['time'])>2.5)/float(audit[-1]['magnetic_energy'])
    result['mean_B_error']=max(np.linalg.norm([float(x['mean_Bx'])-.01,float(x['mean_By']),float(x['mean_Bz'])]) for x in audit)
    if mode:
        values=np.array(records,dtype=float)
        result.update(peak_mass_scale_change=max(abs(values[:,1]-1)),peak_heat_scale_change=max(abs(values[:,2]-1)),
                      peak_mass_residual=max(abs(values[:,3])),peak_momentum_residual=abs(values[:,4:6]).max())
    result['passed']=bool(min(checks['pmin'],checks['rhomin'])>0 and checks['divB']<1e-8 and
                          result['mean_B_error']<1e-10 and (not mode or result['peak_energy_jump']<1e-10))
    text=json.dumps(result,indent=2,allow_nan=False)
    print(text)
    (root/f'mode-{mode}.json').write_text(text+'\n')
    if not result['passed']:raise SystemExit('physical checks failed')

if __name__=='__main__':check(int(sys.argv[1]))
