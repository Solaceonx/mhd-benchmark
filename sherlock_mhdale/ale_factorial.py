"""Non-shock tuning. Cross magnetic degree and viscosity with the frozen KH finalist."""
import csv
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
if __name__ == 'ale_factorial' and ROOT.name == 'sherlock_mhdale':
    # Reuse the deployed evaluator on the locally retrieved archives.
    ROOT = ROOT.parent/'newcodes_results/mhd-ale-factors'
BASE = ROOT.parent/'mhd-ale-validation'
sys.path.insert(0, str(BASE))
import validation as v
v.TESTS['field_loop_novz'] = 2.0
settings = json.loads((BASE/'selection.json').read_text())
first = settings['picks'][0]
KH = 'kh_uniform'
LOOP = 'field_loop_novz'
cases = [(test,n,mode,degree,visc) for n in (64,128) for test in (LOOP,KH)
         for mode in (['control',first] if test==KH else ['control'])
         for degree in (3,4) for visc in (1,0)]
def reuse(case):
    test,_,_,degree,visc = case
    return test==KH and degree==3 and visc==1

jobs = [c for c in cases if not reuse(c)]
assert len(jobs)==20 and len(set(cases))==24

def paths(case):
    test,n,mode,degree,visc = case
    tag = f'{mode}-A{degree}-visc{visc}'
    root = BASE/'results'/mode if reuse(case) else ROOT/'results'/tag
    return tag,ROOT/'drivers'/tag/test/str(n),root/v.folder(test,n)

def change(s,mode,degree):
    return s.replace(*v.CHANGES[mode]).replace('-oa 3',f'-oa {degree}')

def prepare(case):
    test,n,mode,degree,visc = case
    tag,work,out = paths(case)
    src = Path(os.environ['SCRATCH'])/'mhd-instability/sherlock_mhdale'
    work.mkdir(parents=True,exist_ok=True)
    opts = change((src/'options.sh').read_text(),mode,degree)
    expected = change(settings['options'],mode,degree)
    if any(part not in opts for part in expected.split(' -ale ')):
        raise ValueError('driver settings differ from screen')
    (work/'options.sh').write_text(opts)
    schedule = {'interval20':'every 20 steps','distortion':'on mesh distortion (ratio 1.25)'}.get(mode,'every 10 steps')
    driver = (src/'mhdale_run.py').read_text().replace('every 10 steps',schedule)
    driver = driver.replace('env="ABEL_IC=l2"',f'env="ABEL_IC=l2 ABEL_VISC={visc}"')
    if not visc: driver=driver.replace('viscosity="artificial, on"','viscosity="off"')
    driver = driver.replace('vector potential degree 3',f'vector potential degree {degree}')
    if f'ABEL_VISC={visc}' not in driver:raise ValueError('viscosity setting missing')
    (work/'mhdale_run.py').write_text(driver)
    (work/'make_mesh.py').write_bytes((src/'make_mesh.py').read_bytes())
    print(test,n,tag,work,out)

def evaluate(case):
    test,n,mode,degree,visc = case
    _,_,data = paths(case)
    d = data/'mhdale_ale_l2_r1'
    env = v.load(data/'environment.toml')
    opts = change(settings['options'],mode,degree)
    actual = env['settings']
    expected = 'ABEL_IC=l2' if reuse(case) else f'ABEL_IC=l2 ABEL_VISC={visc}'
    if not (env['executable_sha256']==v.BINARY and env['launcher']=='srun -n 8'
            and env['actual_seed']==42 and env['actual_N']==n and actual['options']==opts
            and actual['env']==expected and ' '+opts+' ' in (d/'command.txt').read_text()):
        raise ValueError('settings mismatch')
    with (d/'mhdale.log').open(errors='replace') as log:
        if not any(f'viscosity {visc}, initial state limited L2' in line for line in log):
            raise ValueError('solver did not confirm viscosity and initial state')
    checks,a = v.inspect(data,test,n)
    if test==KH:
        errors = v.errors(a,v.state(BASE/f'kh_uniform-{n}.bin',n))
    else:
        e = v.load(d/'run.toml')['frames'][-1]['errors']
        errors = dict(density_L1=e['density_relative_L1'],magnetic_L1=e['magnetic_relative_L1'])
    status = 'ok' if min(checks['pmin'],checks['rhomin'])>0 and checks['divB']<=1e-8 else 'check physical state'
    return dict(status=status,spec=env['spec_sha256'],**checks,**errors,**v.budget(data,v.TESTS[test]))

def report():
    rows=[]
    for case in cases:
        test,n,mode,degree,visc=case
        row=dict(test=test,N=n,mode=mode,degree=degree,viscosity=visc)
        try:
            row.update(evaluate(case))
        except (OSError,ValueError,KeyError,StopIteration,ZeroDivisionError) as exc:
            row['status']=repr(exc)
        rows.append(row)
    for row in rows:
        group=[r for r in rows if (r['test'],r['N'])==(row['test'],row['N'])]
        if row['status']!='ok':continue
        if row['spec']!=group[0].get('spec'):
            row['status']='missing or different control specification'
            continue
        metrics=['seconds','magnetic_L1']+(['density_L1'] if row['test']==KH else [])
        row['pareto']=not any(r['status']=='ok' and r['spec']==row['spec'] and
                              all(r[k]<=row[k] for k in metrics) and any(r[k]<row[k] for k in metrics)
                              for r in group)
    with (ROOT/'factorial.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        w.writeheader()
        w.writerows(rows)
    print(sum(r['status']=='ok' for r in rows),'of',len(rows),'passed')

if __name__=='__main__':
    if sys.argv[1]=='prepare': prepare(jobs[int(sys.argv[2])])
    elif sys.argv[1]=='verify': print(evaluate(jobs[int(sys.argv[2])]))
    elif sys.argv[1]=='report':report()
