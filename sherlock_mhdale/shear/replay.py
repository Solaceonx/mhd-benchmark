"""Prescribe paired KH steps, retaining the solver's stability veto."""
import csv
import hashlib
from pathlib import Path
import sys
import numpy as np

def setup(folder, stock):
    from quadratic import patch
    patch(folder)
    path=folder/'MHD.cpp'
    if hashlib.sha256(path.read_bytes()).hexdigest()!='1ef9e248274b1c5294cfc274a722823fb5cb9d7ac8beecc0336cd7e8ac9e2759':
        raise ValueError('unexpected time integrator source')
    text=path.read_text()
    loop='   for (int ti = 1; !last_step; ti++)'
    start='      if (t + dt >= t_final)'
    reject='      if (dt_est < dt)'
    for key in (loop,start,reject):
        if text.count(key)!=1:raise ValueError(key)
    text=text.replace(loop,'   std::ifstream replay("../schedule.dat");\n'+loop)
    text=text.replace(start,'''      double target;
      MFEM_VERIFY(bool(replay >> target) && target > t && target <= t_final,
                  "missing or invalid replay time");
      dt = target - t;
'''+start)
    text=text.replace(reject,'''      MFEM_VERIFY(dt_est >= dt, "prescribed step violates stability bound");
'''+reject)
    path.write_text(text)
    with (stock/'output/magnetic_audit.csv').open() as f:
        times,remaps=timeline(f)
    assert len(times)==1488 and len(remaps)==148
    np.testing.assert_array_equal(times[9::10],remaps)
    times=np.asarray(times)
    half=(times+np.r_[0.,times[:-1]])*.5
    schedule=np.column_stack([half,times]).ravel()
    assert np.diff(schedule).min()>1e-12 and schedule[-1]==1.
    np.savetxt('schedule.dat',schedule,fmt='%.17g')
    np.savetxt('times.dat',np.arange(1,11)*.1,fmt='%.17g')

def timeline(f):
    times=[]
    transfers=[]
    prior=None
    for r in csv.DictReader(f):
        t=float(r['time'])
        if t>1.+1e-12:break
        if r['phase']=='pre_remap':
            assert prior is None
            prior=t
        elif r['phase']=='post_remap':
            assert prior==t
            transfers.append(t)
            prior=None
        elif r['phase']=='accepted_step':times.append(t)
    assert prior is None
    return np.asarray(times),np.asarray(transfers)

def verify(work,stock):
    out=work/'output'
    log=(work/'solver.log').read_text()
    visc=int(work.name!='off')
    floors=[float(x.split()[1]) for x in log.splitlines() if x.startswith('QUADRATIC_FLOOR ')]
    assert floors==([float(work.name)] if visc else [])
    assert f'viscosity {visc}, initial state limited L2' in log
    with (out/'magnetic_audit.csv').open() as f:
        times,remaps=timeline(f)
    schedule=np.loadtxt('schedule.dat')
    assert len(times)==2976 and len(remaps)==148
    np.testing.assert_allclose(times,schedule,atol=2e-14,rtol=0)
    np.testing.assert_allclose(remaps,schedule[19::20],atol=2e-14,rtol=0)
    div=np.loadtxt(out/'B_divergence_error.dat',ndmin=2)[:,1]
    assert np.isfinite(div).all() and np.max(np.abs(div))<1e-8
    rows=[]
    for i in range(11):
        p=out/f'abel_frame_{i:03d}.bin'
        info=dict(l.split(None,1) for l in p.with_suffix('.txt').read_text().splitlines() if l.strip())
        assert abs(float(info['time'])-i*.1)<1e-12 and int(info['cells_empty'])==0
        u=np.fromfile(p,dtype='<f8').reshape((64,64,9),order='F')
        if not i:
            old=np.fromfile(stock/'state_000.bin',dtype='<f4').reshape(u.shape,order='F')
            np.testing.assert_array_equal(u[...,:8].astype('<f4'),old[...,:8])
            if visc and work.name=='1':pass
            else:assert p.read_bytes()==(Path('1/output')/p.name).read_bytes()
        rho=u[...,0]
        assert np.isfinite(u).all() and rho.min()>0
        pressure=(2/3)*(u[...,4]-.5*((u[...,1:4]**2).sum(axis=2)/rho+(u[...,5:8]**2).sum(axis=2)))
        assert pressure.min()>0
        vy=u[...,2]/rho
        mode=np.fft.rfft(vy,axis=0)[1]/64
        amp=np.sqrt(2*np.mean(abs(mode)**2))
        if not i:initial=amp
        rows.append(dict(case=work.name,time=i*.1,steps=int(info['steps']),missing=int(info['samples_missing']),
                         mode_rms=amp,growth=amp/initial,pressure_min=pressure.min(),rho_min=rho.min(),divmax=abs(div).max()))
    with (work/'growth.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(rows[-1])

if __name__=='__main__':
    if sys.argv[1]=='setup':setup(Path('build'),Path(sys.argv[2]))
    else:verify(Path(sys.argv[1]),Path(sys.argv[2]))
