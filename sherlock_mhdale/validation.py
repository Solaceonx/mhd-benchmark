"""Freeze two remap choices using only uniform KH, then evaluate matched flows."""
import csv
import json
import os
from pathlib import Path
import sys
import tomllib
import numpy as np
sys.path.append(str(Path(__file__).resolve().parents[1]/"scripts"))
from kh_remap_compare import CHANGES, measure

HERE = Path(__file__).resolve().parent
SCRATCH = Path(os.environ.get("SCRATCH", HERE))
SCREEN = SCRATCH/'mhd-ale-remap-screen'
BASE = SCRATCH/'mhd-results-mhdale-l2full'
BINARY = '1f70f055507b186d5cf0fa9c647e885fc32a6f17bde8c52ca61d140fc3f539c1'
TESTS = dict(rotor=.15, blast_2d_b50=.01, orszag_tang=.5, kh_localized=3., kh_uniform=3., kh_boosted=3.)
CASES = [(test,n,i) for n in (64,128,256) for test in TESTS for i in range(3)
         if (test,n,i)!=('kh_boosted',128,0)]  # reuse matched eight-rank control
METRICS = ('density_L1','magnetic_L1','drift','transfer')

def folder(test,n):
    return f'{test}-mhdale-ale_l2-run-N{n}-s42/data'

def load(path):
    return tomllib.loads(path.read_text())

def state(path,n):
    a=np.fromfile(path,dtype='<f4').reshape((n,n,9),order='F').astype(float)
    if not np.isfinite(a[...,:8]).all():
        raise ValueError(f'nonfinite state {path}')
    return a

def errors(a,b):
    def relative(s):
        return float(np.linalg.norm((a-b)[...,s],axis=-1).sum()/np.linalg.norm(b[...,s],axis=-1).sum())
    return dict(density_L1=relative(slice(0,1)),magnetic_L1=relative(slice(5,8)))

def inspect(data,test,n,run_name='mhdale_ale_l2_r1'):
    d=data/run_name
    r=load(d/'run.toml')
    if not (r['status']=='complete' and r['postprocessed'] and r['timing_valid'] and r['N']==n
            and r['test']==test and r['sampling_empty_cells_max']==0
            and abs(r['time_reached']-TESTS[test])<1e-9 and abs(r['frames'][-1]['time']-TESTS[test])<1e-9):
        raise ValueError('incomplete run, empty cells or bad timing')
    with (d/'diagnostics.csv').open() as f:
        samples=list(csv.DictReader(f))
    if len(samples)!=len(r['frames']) or any(x['finite']!='true' for x in samples):
        raise ValueError('missing or nonfinite diagnostics')
    checks=dict(seconds=r['wall_seconds'],divB=r['native_divergence_error_max'],
                missing=r['sampling_missing_samples_max'],remaps=r['remaps'],
                pmin=min(float(x['pressure_min']) for x in samples),
                rhomin=min(float(x['rho_min']) for x in samples))
    if not np.isfinite(list(checks.values())).all(): raise ValueError('nonfinite diagnostics')
    return checks,state(d/r['frames'][-1]['file'],n)

def choose(rows):
    if len(rows)<2: raise ValueError('fewer than two admissible alternatives')
    for x in rows:
        x['rank_sum']=sum(sum(y[k]<x[k] for y in rows) for k in METRICS)
    return [x['label'] for x in sorted(rows,key=lambda x:(x['rank_sum'],x['magnetic_L1'],x['seconds'],x['label']))[:2]]

def select():
    import kh_remap_compare as kh
    kh.BASE=BASE/folder('kh_uniform',128)
    env=load(kh.BASE/'environment.toml')
    if env['spec_sha256']!='d203e45b710b9f4011d8af0f1272c5f3e360e67ea4ace1efaa60d8b55f4706b9' or env['launcher']!='srun -n 8':
        raise ValueError('wrong control')
    ref=state(HERE/'kh_uniform-128.bin',128)
    rows=[]
    for label in CHANGES:
        root=BASE if label=='control' else (SCRATCH/'mhd-ale-tune-kh20' if label=='interval20' else SCREEN/label)/'results'
        data=root/folder('kh_uniform',128)
        try:
            checks,a=inspect(data,'kh_uniform',128)
            audit=measure(label,data)[30]
            if min(checks['pmin'],checks['rhomin'])<=0 or checks['divB']>1e-8 or audit['max_mean_field_error']>1e-10:
                raise ValueError('physical or divergence check failed')
            row=dict(label=label,**checks,**errors(a,ref),drift=abs(audit['total_drift_pct']),
                     transfer=100*audit['absolute_magnetic_jumps']/(audit['amplification']*5e-5))
            print(row,flush=True)
            if label!='control':rows.append(row)
        except (KeyError,ValueError,AssertionError,OSError) as exc:
            print(label,'excluded',repr(exc),flush=True)
            if label=='control':raise
    picks=choose(rows)
    print('selected',picks,flush=True)
    (HERE/'selection.json').write_text(json.dumps(dict(picks=picks,rows=rows,options=env['settings']['options']),indent=2))

def prepare(index):
    s=json.loads((HERE/'selection.json').read_text())
    test,n,i=CASES[index]
    label=(['control']+s['picks'])[i]
    work=HERE/'drivers'/label/test/str(n)
    work.mkdir(parents=True,exist_ok=True)
    src=SCRATCH/'mhd-instability/sherlock_mhdale'
    before,after=CHANGES[label]
    options=(src/'options.sh').read_text().replace(before,after)
    expected=s['options'].replace(before,after)
    if expected.split(' -ale ')[1] not in options:raise ValueError('option mismatch')
    (work/'options.sh').write_text(options)
    schedule={'interval20':'every 20 steps','distortion':'on mesh distortion (ratio 1.25)'}.get(label,'every 10 steps')
    (work/'mhdale_run.py').write_text((src/'mhdale_run.py').read_text().replace('every 10 steps',schedule))
    (work/'make_mesh.py').write_bytes((src/'make_mesh.py').read_bytes())
    print(test,n,label,work,HERE/'results'/label/folder(test,n))

def verify(data,label):
    env=load(data/'environment.toml')
    options=json.loads((HERE/'selection.json').read_text())['options'].replace(*CHANGES[label])
    command=(data/'mhdale_ale_l2_r1/command.txt').read_text()
    if not (env['executable_sha256']==BINARY and env['launcher']=='srun -n 8' and env['actual_seed']==42
            and env['settings']['options']==options and env['settings']['env']=='ABEL_IC=l2'
            and ' '+options+' ' in command):
        raise ValueError('incorrect binary, ranks, seed or options')
    return env['spec_sha256']

def budget(d,end,run_name='mhdale_ale_l2_r1'):
    with (d/run_name/'output/magnetic_audit.csv').open() as f:
        rows=csv.DictReader(f)
        initial=next(rows)
        b0,e0=float(initial['magnetic_energy']),float(initial['total_energy'])
        if initial['phase']!='initial' or float(initial['time'])!=0:raise ValueError('missing initial state')
        db=de=ab=t=0.
        pending=None
        for x in rows:
            t2,b,e=map(float,(x['time'],x['magnetic_energy'],x['total_energy']))
            if not (t2>=t and b>0 and e>0 and np.isfinite(b+e)):raise ValueError('invalid energy record')
            t=t2
            if x['phase']=='pre_remap' and pending is None:pending=t,b,e
            elif x['phase']=='post_remap' and pending and t==pending[0]:
                db+=b-pending[1]
                ab+=abs(b-pending[1])
                de+=e-pending[2]
                pending=None
            elif x['phase']!='accepted_step' or pending:raise ValueError('invalid transfer pair')
        if pending or abs(t-end)>1e-9:raise ValueError('incomplete audit')
    return dict(drift_pct=100*(e/e0-1),amplification=b/b0,magnetic_jump_pct=100*db/b,
                absolute_jump_pct=100*ab/b,energy_jump_pct=100*de/e0)

def report():
    rows=[]
    for n in (64,128,256):
        for label in ['control']+json.loads((HERE/'selection.json').read_text())['picks']:
            uniform=None
            for test,end in TESTS.items():
                root=HERE/'results'/label
                if (test,n,label)==('kh_boosted',128,'control'):root=SCRATCH/'mhd-results-instability'
                data=root/folder(test,n)
                row=dict(test=test,N=n,label=label)
                rows.append(row)
                try:
                    spec=verify(data,label)
                    baseline=HERE/'results/control'
                    if (test,n)==('kh_boosted',128):
                        baseline=SCRATCH/'mhd-results-instability'
                    if spec!=load(baseline/folder(test,n)/'environment.toml')['spec_sha256']:
                        raise ValueError('initial conditions differ')
                    checks,a=inspect(data,test,n)
                    refname='kh_uniform' if test=='kh_boosted' else test
                    ref=state(HERE/f'{refname}-{n}.bin',n)
                    row.update(checks,**errors(a,ref),**budget(data,end))
                    row['status']='ok' if min(checks['pmin'],checks['rhomin'])>0 else 'nonpositive sampled state'
                    if test=='kh_uniform':uniform=a
                    if test=='kh_boosted' and uniform is not None:
                        # At t=3 the boost has translated the flow through 30 box lengths.
                        row.update({'boost_'+k:v for k,v in errors(a,uniform).items()})
                except (OSError,KeyError,ValueError,StopIteration,ZeroDivisionError) as exc:
                    row['status']=repr(exc)
                print(row,flush=True)
    with (HERE/'summary.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        writer.writeheader()
        writer.writerows(rows)

if __name__=='__main__':
    if sys.argv[1]=='select':select()
    elif sys.argv[1]=='report':report()
    elif sys.argv[1]=='prepare':prepare(int(sys.argv[2]))
    elif sys.argv[1]=='verify':
        verify(Path(sys.argv[2]),sys.argv[3])
        print(inspect(Path(sys.argv[2]),sys.argv[4],int(sys.argv[5]))[0])
