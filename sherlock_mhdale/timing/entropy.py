"""Separate error introduced during initialization from later advection error."""
import csv
from pathlib import Path
import shlex
import sys
import tomllib
import numpy as np

def analyze(base,n):
    rows=[]
    spec={64:'64acfecb3bcf1894863b4d4066ef0786ad5acc3a3d9262a4b2c3b4ec88426bd8',
          128:'f7bfa74d65d8ab5323772d67e301423865c1f21c43a873e1b5b5e6ac55e4855a'}
    for i in range(8):
        d=base/str(i)/'data'
        env=tomllib.loads((d/'environment.toml').read_text())
        assert env['spec_sha256']==spec[n] and env['launcher']=='srun -n 8'
        assert env['executable_sha256']=='4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c'
        folder=next(d.glob('mhdale_*_r1'))
        r=tomllib.loads((folder/'run.toml').read_text())
        cmd=shlex.split((folder/'command.txt').read_text())
        degree=int(cmd[cmd.index('-ok')+1])
        adaptive='-no-fsr' in cmd
        assert degree==(4 if i in (1,3,4,6) else 2) and adaptive==(i in (1,2,5,6))
        assert ('-mr 1.25' if adaptive else '-fsri 10') in ' '.join(cmd)
        assert r['N']==n and r['test']=='entropy' and r['status']=='complete' and r['timing_valid']
        assert r['postprocessed'] and r['sampling_empty_cells_max']==0 and r['native_divergence_error_max']<1e-8
        frames=r['frames']
        assert len(frames)==21 and abs(frames[-1]['time']-1)<1e-10
        with (folder/'diagnostics.csv').open() as f:samples=list(csv.DictReader(f))
        assert len(samples)==21 and all(x['finite']=='true' and float(x['rho_min'])>0 and float(x['pressure_min'])>0 for x in samples)
        xs=(np.arange(n)+.5)/n
        def state(frame):
            return np.fromfile(folder/frame['file'],dtype='<f4').reshape((n,n,9),order='F')[...,0].astype(float)
        start=state(frames[0])
        errors=[]
        for frame in frames:
            exact=1+.2*np.sinc(1/n)**2*np.sin(2*np.pi*(xs[:,None]+xs[None,:]-frame['time']))
            err=abs(state(frame)-exact).mean()/abs(exact).mean()
            errors.append(err)
        rows.append(dict(i=i,N=n,degree=degree,cadence='adaptive' if adaptive else 'fixed',
                         seconds=r['wall_seconds'],steps=r['steps'],remaps=r['remaps'],
                         initial_L1=errors[0],final_L1=errors[-1],worst_L1=max(errors),
                         mean_L1=np.mean(errors),return_L1=abs(state(frames[-1])-start).mean()/start.mean(),
                         sampled_min_pressure=min(float(x['pressure_min']) for x in samples)))
    with (base/'entropy.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for row in rows: print(row)

if __name__=='__main__':analyze(Path(sys.argv[1]),int(sys.argv[2]))
