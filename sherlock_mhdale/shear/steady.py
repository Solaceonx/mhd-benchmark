"""Verify the steady shear limit independently of a numerical reference."""
from pathlib import Path
import csv
import numpy as np

def exact(n):
    # Area averages of vx=tanh((y-.25)/a)-tanh((y-.75)/a)-1.
    y=np.linspace(0,1,n+1)
    return .05*n*np.diff(np.log(np.cosh((y-.25)/.05))-np.log(np.cosh((y-.75)/.05)))-1

def run(root,n,cadence,visc,initial):
    work=root/f'N{n}-{cadence}-v{visc}'
    out=work/'output'
    if f'viscosity {visc}, initial state limited L2' not in (work/'solver.log').read_text():
        raise ValueError(f'unconfirmed parameters at {work}')
    targets=[0.,.01,.05]+([.1,.25,.5] if cadence=='fixed' else [])
    with (out/'magnetic_audit.csv').open() as f:audit=list(csv.DictReader(f))
    if abs(float(audit[-1]['time'])-targets[-1])>1e-10:raise ValueError('truncated audit')
    remaps=[float(r['time']) for r in audit if r['phase']=='post_remap']
    if bool(remaps)!=(cadence=='fixed'):raise ValueError('unexpected remap pattern')
    rows=[]
    for i,t in enumerate(targets):
        path=out/f'abel_frame_{i:03d}.bin'
        meta=dict(l.split(None,1) for l in path.with_suffix('.txt').read_text().splitlines() if l.strip())
        u=np.fromfile(path,dtype='<f8').reshape((n,n,9),order='F')
        if not np.isfinite(u).all() or abs(float(meta['time'])-t)>1e-12 or int(meta['cells_empty']):
            raise ValueError(f'bad frame {path}')
        rho=u[...,0]
        vx=u[...,1]/rho
        vy=u[...,2]/rho
        if i==0:
            if n not in initial:initial[n]=u
            np.testing.assert_array_equal(u,initial[n])
            np.testing.assert_allclose(vy,0,atol=1e-13)
            np.testing.assert_allclose(rho,1,atol=1e-10)
            np.testing.assert_allclose(u[...,5],.01,atol=1e-10)
            np.testing.assert_allclose(u[...,6:8],0,atol=1e-10)
            np.testing.assert_allclose(vx.mean(axis=0),exact(n),atol=.005)
            start=vx
        p=(2/3)*(u[...,4]-.5*((u[...,1:4]**2).sum(axis=2)/rho+(u[...,5:8]**2).sum(axis=2)))
        if rho.min()<=0 or p.min()<=0:raise ValueError('nonpositive state')
        baseline=exact(n)
        rows.append(dict(N=n,viscosity=visc,cadence=cadence,time=t,steps=int(meta['steps']),
                         remaps=sum(x<=t+1e-12 for x in remaps),missing=int(float(meta['samples_missing'])),
                         vx_exact_L1=float(abs(vx-baseline).mean()/abs(baseline).mean()),
                         vx_start_L1=float(abs(vx-start).mean()/abs(start).mean()),
                         velocity_variance_ratio=float(vx.var()/start.var()),
                         vy_rms=float(np.sqrt(np.mean(vy**2))),pressure_min=float(p.min())))
    return rows

def main(root):
    initial={}
    rows=[row for n in (64,128) for cadence in ('free','fixed') for visc in (0,1)
          for row in run(root,n,cadence,visc,initial)]
    with (root/'steady.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        if row['time'] in (.05,.5):print(row)

if __name__=='__main__':main(Path(__file__).resolve().parent)
