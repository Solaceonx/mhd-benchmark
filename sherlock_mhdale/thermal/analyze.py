"""Audit native energy before and after thermal limiting alongside final field errors."""
import csv
from pathlib import Path
import sys
import numpy as np
here=Path(__file__).resolve().parent
base=here.parent/'mhd-ale-validation'
sys.path.insert(0,str(base))
import validation as v
test='blast_2d_b50'
labels=('stock','half_cfl','piecewise_constant','limited','limited_half_cfl','limited_distortion')

def scan(label):
    data=here/'results'/label/v.folder(test,64)
    d=data/'mhdale_ale_l2_r1'
    env=v.load(data/'environment.toml')
    cmd=(d/'command.txt').read_text().split()
    if (env['executable_sha256']!=(here/'built.sha256').read_text().split()[0]
        or env['spec_sha256']!='4cd25e1f80e3d6450977ab0884d572e09d40fb98e4c9588d77fe4cde2980ce83'
        or env['launcher']!='srun -n 8' or env['settings']['env']!='ABEL_IC=l2'
        or float(cmd[cmd.index('-cfl')+1])!=(.25 if label.endswith('half_cfl') else .5)
        or int(cmd[cmd.index('-ot')+1])!=int(label!='piecewise_constant')
        or ('-no-fsr' in cmd)!=(label=='limited_distortion')):
        raise ValueError('wrong case or configuration')
    checks,a=v.inspect(data,test,64)
    with (d/'mhdale.log').open() as log:
        lines=[line.split() for line in log if line.startswith('THERM ')]
    if (not lines or lines[0][2]!='initial' or any(int(l[1])!=int(label.startswith('limited')) for l in lines)
        or sum(l[2]=='remap' for l in lines)!=checks['remaps']):
        raise ValueError('thermal audit missing or wrong mode')
    raw=np.array([x[3:] for x in lines],float)
    if not np.isfinite(raw).all() or abs(raw[-1,0]-.01)>1e-10 or (np.diff(raw[:,0])<0).any():
        raise ValueError('incomplete or nonfinite thermal audit')
    with (d/'output/magnetic_audit.csv').open() as f:
        audit=list(csv.DictReader(f))
    steps=[float(r['time']) for r in audit if r['phase']=='accepted_step']
    if steps!=[float(l[3]) for l in lines if l[2]=='step']:
        raise ValueError('disagreement on accepted steps')
    failed=np.flatnonzero(raw[:,2]<=0)
    return dict(**checks,**v.budget(data,.01),**v.errors(a,v.state(base/'blast_2d_b50-64.bin',64)),
                first_negative_phase=lines[failed[0]][2] if failed.size else 'none',
                first_negative_time=raw[failed[0],0] if failed.size else '',
                native_rho_min=raw[:,1].min(),raw_e_min=raw[:,2].min(),accepted_e_min=raw[:,3].min(),
                limited_events=int(raw[:,4].sum()),redistributed_heat=raw[:,5].sum(),
                max_limiter_energy_change=abs(raw[:,7]).max(),
                positive=bool(min(raw[:,1].min(),raw[:,3].min(),checks['pmin'],checks['rhomin'])>0))

if __name__=='__main__':
    rows=[]
    for label in labels:
        row=dict(case=label)
        try: row.update(scan(label))
        except (ValueError,IndexError,OSError,KeyError,StopIteration) as e:row['error']=repr(e)
        rows.append(row)
        print(row)
    with (here/'thermal.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader()
        w.writerows(rows)
    if any('error' in r for r in rows):raise SystemExit('incomplete thermal study')
