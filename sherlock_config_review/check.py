"""Short native and deposited state audit on a compute node."""
import csv,sys,tomllib,json
import h5py
import numpy as np
from pathlib import Path
dest=Path(sys.argv[1])
tag=sys.argv[2]
d,=(dest/'data').glob('*_r1')
m=tomllib.loads((d/'run.toml').read_text())
assert m['status']=='complete' and m['postprocessed'] and m['seed']==42
def vz(f):
    with h5py.File(f) as h:
        a=h['PartType0']
        return float(np.sqrt(np.average(a['Velocities'][:,2]**2,weights=a['Masses'][:])))
with (d/'diagnostics.csv').open() as f:
    rows=list(csv.DictReader(f))
assert len(rows)==len(m['frames']) and abs(float(rows[-1]['time'])-m['t_end_requested'])<1.e-7
assert all(r['finite']=='true' and float(r['rho_min'])>0 and np.isfinite(float(r['pressure_min'])) for r in rows)
out=dict(tag=tag,method=m['method'],test=m['test'],N=m['N'],steps=m['steps'],wall=m['wall_seconds'],
         drift=float(rows[-1]['energy'])/float(rows[0]['energy'])-1)
out['positive_pressure']=min(float(r['pressure_min']) for r in rows)>0
if m['code']=='gizmo':
    out.update(ic_vz=vz(d/'IC.hdf5'),first_vz=vz(d/'output/snapshot_000.hdf5'))
    if tag=='keepvz':assert np.isclose(out['ic_vz'],out['first_vz'],rtol=.05,atol=1e-6)
(dest/'check.json').write_text(json.dumps(out,allow_nan=False))
print(out)
