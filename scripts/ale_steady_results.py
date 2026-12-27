"""Verify paired steady shear outputs and isolate relative kinetic energy change."""
import csv
from pathlib import Path
import sys
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'sherlock_mhdale/shear'))
import steady
folder=root/'newcodes_results/mhd-ale-steady'

def read(n,cadence,visc,initial):
    d=folder/f'N{n}-{cadence}-v{visc}'/'output'
    rows=steady.run(folder,n,cadence,visc,initial)
    with (d/'magnetic_audit.csv').open() as f:
        samples=list(csv.DictReader(f))
    before=[x for x in samples if x['phase']=='pre_remap']
    after=[x for x in samples if x['phase']=='post_remap']
    assert len(before)==len(after)==rows[-1]['remaps']
    assert all(x['time']==y['time'] for x,y in zip(before,after))
    for i,row in enumerate(rows):
        u=np.fromfile(d/f'abel_frame_{i:03d}.bin',dtype='<f8').reshape((n,n,9),order='F')
        k=.5*np.mean((u[...,1:4]**2).sum(axis=2)/u[...,0])
        heat=u[...,4].mean()-k-.5*np.mean((u[...,5:8]**2).sum(axis=2))
        if not i:k0,h0=k,heat
        a=[x for x in samples if x['phase'] in ('initial','accepted_step') and abs(float(x['time'])-row['time'])<1e-11]
        if len(a)!=1:raise ValueError(f'bad native audit at {d} frame {i}')
        row.update(sampled_kinetic_loss=k0-k,sampled_thermal_increase=heat-h0,
                   native_total_change=float(a[0]['total_energy'])-float(samples[0]['total_energy']))
    return rows

if __name__=='__main__':
    rows=[]
    initial={}
    for n in (64,128):
        for cadence in ('free','fixed'):
            if not all((folder/f'N{n}-{cadence}-v{v}'/'output'/('abel_frame_002.txt' if cadence=='free' else 'abel_frame_005.txt')).exists() for v in (0,1)):
                continue
            for visc in (0,1):
                pair=read(n,cadence,visc,initial)
                rows.extend(pair)
                for r in pair:
                    if r['time'] in (.05,.5):
                        print(n,cadence,visc,r['time'],r['remaps'],r['vx_start_L1'],r['vx_exact_L1'],r['sampled_kinetic_loss'])
    if rows:
        with (root/'docs/mhdale-steady.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
