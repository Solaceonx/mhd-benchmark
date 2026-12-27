"""Exact simple wave amplitude, phase, fluctuation error and transfer checks."""
import csv
import numpy as np
import validation as v
from ale_admissibility import inspect

binary='b188cc570bc82b3adb2a9d1b4a1a8ab163bfbabb4cc957bac3c71619d7163232'
period={'fast_wave':.5/np.sqrt(5),'slow_wave':2/np.sqrt(5)}
v.TESTS.update(period)

def modes(a,b):
    # The wave propagates in the (1,2) direction. Density amplitude is 0.02.
    x=a[...,0]-1
    y=b[...,0]-1
    def fft(u):return np.fft.rfft2(u)[1,2]*2/u.size
    coeff=fft(x)/fft(y)
    residual=x-y
    fundamental=(abs(fft(residual))**2/2)/np.mean(residual**2) if residual.any() else 0.
    return dict(amplitude_ratio=abs(coeff),phase_deg=np.angle(coeff,deg=True),
                fluctuation_L1=np.sum(abs(residual))/np.sum(abs(y)),
                fundamental_fraction=fundamental)

def evaluate(data,test,n,label,variant='ale_l2'):
    name=f'mhdale_{variant}_r1'
    d=data/name
    env=v.load(data/'environment.toml')
    assert env['executable_sha256']==binary and env['actual_seed']==42 and env['actual_N']==n
    m=v.load(d/'run.toml')
    assert m['status']=='complete' and m['postprocessed'] and m['timing_valid']
    assert m['test']==test and m['N']==n and m['seed']==42
    assert len(m['frames'])==11 and abs(m['time_reached']-period[test])<1e-10
    checks,_=v.inspect(data,test,n,name)
    native=inspect(d)
    assert env['settings']['options']==m['settings']['options']
    frames=[]
    for i,r in enumerate(m['frames']):
        assert abs(r['time']/period[test]-i/10)<1e-9 and 'exact simple wave' in r['reference']
        row=dict(test=test,N=n,case=label,fraction=i/10,
                 density_L1=r['errors']['density_relative_L1'],magnetic_L1=r['errors']['magnetic_relative_L1'])
        if 'file' in r and 'reference_file' in r:
            a=v.state(d/r['file'],n)
            b=v.state(d/r['reference_file'],n)
            for key,value in v.errors(a,b).items():np.testing.assert_allclose(value,row[key],atol=1e-11,rtol=1e-6)
            row.update(modes(a,b))
        frames.append(row)
    assert 'amplitude_ratio' in frames[0] and 'amplitude_ratio' in frames[-1]
    wrap=np.angle(np.exp(1j*np.deg2rad(frames[-1]['phase_deg']-frames[0]['phase_deg'])),deg=True)
    stats=dict(**frames[-1],**checks,**v.budget(data,period[test],name),
               initial_density_L1=frames[0]['density_L1'],initial_magnetic_L1=frames[0]['magnetic_L1'],
               mean_density_L1=np.mean([r['density_L1'] for r in frames]),
               mean_magnetic_L1=np.mean([r['magnetic_L1'] for r in frames]),
               amplitude_loss_pct=100*(1-frames[-1]['amplitude_ratio']/frames[0]['amplitude_ratio']),
               phase_change_deg=wrap,steps=m['steps'],ranks=int(env['launcher'].split()[-1]),
               valid=not native['first_phase'] and min(checks['pmin'],checks['rhomin'])>0 and checks['divB']<1e-8)
    return stats,frames
