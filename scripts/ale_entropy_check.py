"""Cross-check the stock entropy timing comparison and all saved density fields."""
import csv
from pathlib import Path
import tomllib
import numpy as np
from ale_admissibility import inspect

root=Path(__file__).resolve().parents[1]
def check(n):
    folder=root/f'newcodes_results/mhd-ale-entropy/N{n}'
    with (folder/'entropy.csv').open() as f:rows=list(csv.DictReader(f))
    assert len(rows)==8
    center=(np.arange(n)+.5)*2*np.pi/n
    phase=center[:,None]+center[None,:]
    results=[]
    for i,row in enumerate(rows):
        degree=int(row['degree'])
        assert i==int(row['i']) and int(row['N'])==n
        assert degree==(4 if i in (1,3,4,6) else 2)
        assert row['cadence']==('adaptive' if i in (1,2,5,6) else 'fixed')
        data=folder/str(i)/'data'
        d=next(data.glob('mhdale_*_r1'))
        m=tomllib.loads((d/'run.toml').read_text())
        env=tomllib.loads((data/'environment.toml').read_text())
        assert env['launcher']=='srun -n 8' and env['actual_N']==n
        assert env['executable_sha256']=='4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c'
        assert m['test']=='entropy' and m['status']=='complete' and m['timing_valid'] and m['postprocessed']
        thermal=inspect(d)
        assert not (thermal['before_bad'] or thermal['after_bad'] or thermal['sampled_bad'])
        assert m['steps']==int(row['steps'])
        assert m['remaps']==int(row['remaps']) and m['wall_seconds']==float(row['seconds'])
        assert m['sampling_empty_cells_max']==0 and m['native_divergence_error_max']<1e-8
        assert len(m['frames'])==21 and m['seed']==42
        command=(d/'command.txt').read_text()
        assert f'-ok {degree} -ot {degree-1} -or {degree-1} -oa {degree+1}' in command
        assert ('-no-fsr -mr 1.25' if row['cadence']=='adaptive' else '-fsr -fsri 10') in command
        errors=[]
        for j,r in enumerate(m['frames']):
            assert abs(r['time']-j/20)<1e-11
            raw=(d/r['file']).read_bytes()
            if i>=4:assert raw==(folder/str(7-i)/'data'/d.name/r['file']).read_bytes()
            u=np.frombuffer(raw,dtype='<f4').reshape((n,n,9),order='F').astype(float)
            rho=u[...,0]
            pressure=(m['gamma']-1)*(u[...,4]-.5*((u[...,1:4]**2).sum(axis=2)/rho+(u[...,5:8]**2).sum(axis=2)))
            assert np.isfinite(u).all() and rho.min()>0 and pressure.min()>0
            if not j:start=rho.copy()
            exact=1+.2*(np.sin(np.pi/n)*n/np.pi)**2*np.sin(phase-2*np.pi*j/20)
            errors.append(np.mean(abs(rho-exact)))
        metrics=dict(initial_L1=errors[0],final_L1=errors[-1],worst_L1=max(errors),mean_L1=np.mean(errors),return_L1=abs(rho-start).mean()/start.mean())
        for k,z in metrics.items():np.testing.assert_allclose(z,float(row[k]),rtol=1e-9,atol=1e-14)
        if i<4:
            times=[float(rows[t]['seconds']) for t in (i,7-i)]
            results.append(dict(N=n,degree=degree,cadence=row['cadence'],seconds_1=times[0],seconds_2=times[1],
                                steps=m['steps'],remaps=m['remaps'],energy_drift_pct=thermal['energy_drift_pct'],
                                min_pressure=thermal['sampled_min'],**metrics))
    return results

if __name__=='__main__':
    all_rows=[]
    for n in (64,128):
        if not (root/f'newcodes_results/mhd-ale-entropy/N{n}/entropy.csv').is_file():continue
        rows=check(n)
        all_rows.extend(rows)
        for degree in (2,4):
            pair={r['cadence']:r for r in rows if r['degree']==degree}
            print(n,degree,{k:round(float(pair['adaptive'][k]/pair['fixed'][k]),5) for k in ('seconds_1','seconds_2','final_L1','mean_L1')})
    if all_rows:
        with (root/'docs/mhdale-entropy.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(all_rows[0]))
            w.writeheader()
            w.writerows(all_rows)
