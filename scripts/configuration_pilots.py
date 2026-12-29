"""Validate paired configuration pilots from separately fetched Sherlock directories."""
import csv, json, math, re, sys, tomllib
from pathlib import Path
from statistics import mean
import numpy as np
from planar_start import start, ROOT

def measure(p):
    d,=(p.parent/'data').glob('*_r1')
    m=tomllib.loads((d/'run.toml').read_text())
    a=json.loads(p.read_text())
    t,n,tag=a['test'],a['N'],a['tag']
    assert m['method']==a['method'] and m['test']==t and m['N']==n and m['steps']==a['steps']>0
    assert m['status']=='complete' and m['postprocessed'] and m['seed']==42 and not m.get('converted_only')
    assert m['wall_seconds']==a['wall']>0 and p.parent.parent.name==tag
    with (d/'diagnostics.csv').open() as f:diag=list(csv.DictReader(f))
    frames=m['frames']
    cfg=tomllib.loads((ROOT/f'sherlock_sweep/configs/{t}.toml').read_text())
    assert len(diag)==len(frames)==cfg['frames']
    for i,(r,f) in enumerate(zip(diag,frames)):
        assert abs(float(r['time'])-f['time'])<1e-7 and abs(f['time']-cfg['t_end']*i/(len(frames)-1))<1e-6
        assert r['finite']=='true' and float(r['rho_min'])>0 and math.isfinite(float(r['pressure_min']))
    e=[float(r['energy']) for r in diag]
    assert math.isclose(e[-1]/e[0]-1,a['drift'],abs_tol=1.e-12)
    a.update(outputs=len(e),peak_energy_change=max(abs(x/e[0]-1) for x in e),pressure_min=min(float(r['pressure_min']) for r in diag))
    a['positive_pressure']=a['pressure_min']>0
    if t=='field_loop_novz':a['magnetic_gain']=float(diag[-1]['magnetic'])/float(diag[0]['magnetic'])
    if m['code']=='gizmo':
        pars=(d/'params.txt').read_text()
        a['ngb']=int(re.search(r'DesNumNgb\s+(\d+)',pars)[1])
        assert a['ngb']==(16 if tag=='ngb16' else 20)
        if tag in ('keepvz','stock'):
            a['grid_vz']=start(d)['initial_vz_rms']
            assert a['ic_vz']>0 and (a['grid_vz']/a['ic_vz']>.9)==(tag=='keepvz')
            assert (a['first_vz']/a['ic_vz']>.9)==(tag=='keepvz')
    elif m['code']=='arepo':
        assert float(re.search(r'CourantFac\s+(\S+)',(d/'param.txt').read_text())[1])==m['settings']['courant']==float(tag[1:])
    elif m['code']=='phantom':
        text=(d/'abel.in').read_text()
        assert float(re.search(r'\btolh\s*=\s*(\S+)',text)[1])==float(tag)
        assert re.search(r'use_divb_proj\s*=\s*F',text)
    else:raise ValueError(m['code'])
    if t=='orszag_tang':
        u=np.fromfile(d/frames[-1]['file'],'<f4').reshape(n,n,9,order='F').astype(float)
        ref=ROOT/'sweep_results/orszag_tang-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
        v=np.fromfile(ref/f'ref_N{n}_020.bin','<f4').reshape(n,n,9,order='F').astype(float)
        for k,j in [('density',slice(0,1)),('magnetic',slice(5,8))]:
            a['final_'+k]=np.linalg.norm((u-v)[...,j],axis=-1).sum()/np.linalg.norm(v[...,j],axis=-1).sum()
    else:
        for k in ('density','magnetic','momentum'):
            vals=[f['errors'].get(k+'_relative_L1') for f in frames]
            if vals[-1] is None:continue
            assert all(math.isfinite(x) for x in vals if x is not None)
            a['initial_'+k]=vals[0]
            a['final_'+k]=vals[-1]
            if all(x is not None for x in vals):a['mean_'+k]=mean(vals[1:])
    a['job']=p.parents[2].name.split('-')[-1]
    if (p.parent/'binary.sha256').exists():a['binary']=(p.parent/'binary.sha256').read_text().split()[0]
    return a

def main(roots):
    rows=[measure(p) for root in roots for p in sorted(Path(root).glob('*/*/check.json'))]
    assert rows
    groups={}
    for a in rows:
        groups.setdefault((a['method'],a['test'],a['N']),[]).append(a)
    for k,g in sorted(groups.items()):
        if len(g)!=2:
            print(k,'incomplete')
            continue
        a,b=sorted(g,key=lambda r:r['tag'] not in ('stock','ngb20','c0.3','1e-4'))
        assert a['tag']!=b['tag'] and a['job']==b['job']
        if 'binary' in a:assert (a['binary']==b['binary'])==(a['tag']!='stock')
        err='final_density' if k[1] in ('entropy','fast_wave','slow_wave','orszag_tang') else 'final_magnetic'
        print(*k,a['tag'],b['tag'],*[round(x,6) for x in (a[err],b[err],b['wall']/a['wall'],b['peak_energy_change'])])
    with (ROOT/'docs/configuration-pilots.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for a in rows for k in a)),lineterminator='\n')
        w.writeheader();w.writerows(rows)
if __name__=='__main__':main(sys.argv[1:])
