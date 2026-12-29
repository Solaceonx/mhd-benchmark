"""Audit the prescribed z velocity in the stock planar GIZMO archive."""
import csv, math,tomllib
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
VZ={'uniform':.05,'field_loop':math.sqrt(5),'alfven':.1/math.sqrt(2),'alfven_oblique':.1/math.sqrt(2)}
def excluded(test,method):
    return method=='gizmo_mfm' and test in VZ
def start(d):
    m=tomllib.loads((d/'run.toml').read_text())
    n=m['N'];t=m['test']
    assert m['frames'][0]['time']==0 and m['geometry']=='plane' and m['seed']==42
    a=np.fromfile(d/m['frames'][0]['file'],'<f4').reshape(n,n,9,order='F')
    vz=a[...,3].astype(float)/a[...,0]
    assert np.isfinite(vz).all()
    return dict(test=t,method=m['method'],N=n,continuum_vz_rms=VZ[t],initial_vz_rms=np.mean(vz**2)**.5,
                initial_momentum_error=m['frames'][0]['errors']['momentum_relative_L1'])
if __name__=='__main__':
    rows=[]
    for t in VZ:
        for m in ['gizmo_mfm','arepo_moving','arepo_static']:
            paths=sorted((ROOT/'sweep_results').glob(f"{t}-{m.replace('_','-')}-run-N*-s42/data/{m}_r1"))
            for d in paths:
                if not (d/'state_000.bin').exists():continue
                r=start(d)
                assert (r['initial_vz_rms']<.1*VZ[t])==excluded(t,m),r
                rows.append(r)
    for t in VZ:
        ns=[r['N'] for r in rows if r['test']==t and r['method']=='gizmo_mfm']
        print(t,ns)
        assert sorted(ns)==sorted(tomllib.loads((ROOT/f'sherlock_sweep/configs/{t}.toml').read_text())['grids'])
    with (ROOT/'docs/planar-start.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
