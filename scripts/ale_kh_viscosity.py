"""Compare stock KH viscosities with the private shear switch and track grid noise."""
import csv
import hashlib
import json
import numpy as np
from ale_validation_progress import v,kh,path
from ale_control_equivalence import verify
from ale_kh_references import reference,ref
from ale_kh_growth import modes,restrict
from ale_admissibility import inspect
from ale_sensor_results import summary

test='kh_uniform'
def complete(data):
    meta=data/'mhdale_ale_l2_r1/run.toml'
    return meta.exists() and v.load(meta).get('postprocessed')

def stock(n,mode,off):
    base=path(test,n,mode)
    if not off:
        if n==128 and not complete(base):
            return kh.BASE if mode=='control' else kh.SCREEN/mode
        return base
    return kh.RESULTS/f'mhd-ale-factors/results/{mode}-A3-visc0'/v.folder(test,n)

def runs(n):
    for mode in ('control','distortion'):
        for off in (False,True):
            d=stock(n,mode,off)
            m=d/'mhdale_ale_l2_r1/run.toml'
            if not m.exists() or not v.load(m).get('postprocessed'):continue
            env=v.load(d/'environment.toml')
            opts=json.loads((v.HERE/'selection.json').read_text())['options'].replace(*v.CHANGES[mode])
            if d in (kh.BASE,kh.SCREEN/'distortion'):
                assert env['executable_sha256']=='4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c'
                assert env['spec_sha256']==hashlib.sha256((kh.BASE/'ic.spec').read_bytes()).hexdigest()
                assert kh.measure(mode,d)[30]['max_mean_field_error']<1e-10
            else:
                assert env['executable_sha256']==v.BINARY
            assert env['launcher']=='srun -n 8'
            assert env['actual_seed']==42 and env['actual_N']==n
            assert env['settings']['options']==opts and ' '+opts+' ' in (m.parent/'command.txt').read_text()
            assert env['settings']['env']==('ABEL_IC=l2 ABEL_VISC=0' if off else 'ABEL_IC=l2')
            assert f'viscosity {int(not off)}, initial state limited L2' in (m.parent/'mhdale.log').read_text()
            if off:
                assert hashlib.sha256((d/'ic.spec').read_bytes()).hexdigest()==env['spec_sha256']
                if n==128:
                    extra={b'toth_ramp',b'fadeev_eps',b'fadeev_kick',b'fadeev_nbg'}
                    old=(kh.BASE/'ic.spec').read_bytes().splitlines()
                    new=(d/'ic.spec').read_bytes().splitlines()
                    assert {r.split()[0] for r in new if r not in old}==extra
                    assert [r for r in new if r.split()[0] not in extra]==old
            if complete(path(test,n,'control')) and d not in (kh.BASE,kh.SCREEN/'distortion'):
                assert env['spec_sha256']==v.verify(stock(n,'control',False),'control')
            yield mode,'off' if off else 'original',d
    if n==64:
        verify()
        for floor in ('0.1','0'):
            assert summary(floor)['physical']
            yield 'control','floor-'+floor,kh.RESULTS/f'mhd-ale-sensor/floor-{floor}'/v.folder(test,n)

def matched_runs(n):
    yield from runs(n)
    if n==128:
        from ale_sensor_refinement import candidates
        for floor,data,stats in candidates(test):
            if floor in ('0.1','0'):
                assert stats['valid']
                yield 'control','floor-'+floor,data

def compare(n,refs):
    k=n*np.fft.fftfreq(n)
    short=np.hypot(k[:,None],k[None,:])>n/4
    def short_modes(u):
        rho=u[...,0]
        vel=u[...,1:4]/rho[...,None]
        p=(5/3-1)*(u[...,4]-.5*(rho*np.sum(vel**2,axis=-1)+np.sum(u[...,5:8]**2,axis=-1)))
        q=np.stack((rho,p,vel[...,0],vel[...,1]),axis=-1)
        f=np.fft.fft2(q,axes=(0,1),norm='forward')
        return f[short]
    def rms(f):
        power=np.sum(abs(f)**2,axis=0)
        return np.sqrt([power[0],power[1],power[2]+power[3]])
    for mode,label,d in matched_runs(n):
        checks,a=v.inspect(d,test,n)
        run=d/'mhdale_ale_l2_r1'
        m=v.load(run/'run.toml')
        native=inspect(run)
        assert len(m['frames'])==31
        with (run/'output/magnetic_audit.csv').open() as f:
            means=np.array([[r['mean_Bx'],r['mean_By'],r['mean_Bz']] for r in csv.DictReader(f)],float)
        flux=np.linalg.norm(means-means[0],axis=1).max()
        valid=not (native['first_phase'] or native['sampled_bad']) and checks['divB']<1e-8 and flux<1e-10
        control=stock(n,'control',False)/run.name/'state_000.bin'
        if not control.exists():
            control=kh.BASE/run.name/'state_000.bin'
            assert n==128
        assert (run/'state_000.bin').read_bytes()==control.read_bytes()
        frames=[]
        for i,r in enumerate(m['frames']):
            assert abs(r['time']-i/10)<1e-10
            u=v.state(run/r['file'],n)
            amp=modes(u)[0]
            if i==0:
                initial=amp
                continue
            row=dict(N=n,mode=mode,viscosity=label,time=i/10)
            for code,series in refs.items():
                b=series[i]
                row['growth_'+code]=(amp/initial)/(modes(b)[0]/modes(series[0])[0])
                for key,value in v.errors(u,b).items():row[key+'_'+code]=value
                va=u[...,1:4]/u[...,:1]
                vb=b[...,1:4]/b[...,:1]
                row['velocity_L1_'+code]=np.linalg.norm(va-vb,axis=-1).sum()/np.linalg.norm(vb,axis=-1).sum()
                x,y=short_modes(u),short_modes(b)
                for j,key in enumerate(('density','pressure','velocity')):
                    prefix='short_'+key+'_'
                    row[prefix+code]=rms(x)[j]/rms(y)[j]
                    row[prefix+'rms_'+code]=rms(x)[j]
                    row[prefix+'reference_'+code]=rms(y)[j]
                    row[prefix+'residual_'+code]=rms(x-y)[j]
            frames.append(row)
        summary_row=dict(N=n,mode=mode,viscosity=label,archive=d in (kh.BASE,kh.SCREEN/'distortion'),valid=valid,flux_error=flux,
                         **checks,**v.budget(d,3),steps=m['steps'],growth=frames[9]['growth_athenak'])
        for key in frames[0]:
            if key.endswith(('_athenak','_ramses')) and not key.startswith('growth'):
                if not key.startswith('short_'):
                    summary_row['mean_'+key]=np.mean([f[key] for f in frames])
                elif len(key.split('_'))==3:
                    prefix,code=key.rsplit('_',1)
                    def norm(part):
                        return np.linalg.norm([f[prefix+'_'+part+'_'+code] for f in frames])
                    summary_row['rms_'+key]=norm('rms')/norm('reference')
                    summary_row['error_'+key]=norm('residual')/norm('reference')
                summary_row['end_'+key]=frames[-1][key]
        yield summary_row,frames

def main():
    other=kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
    refs={code:reference(folder,code) for code,folder in [('athenak',ref),('ramses',other)]}
    rows,frames=[],[]
    for n in (64,128):
        for row,history in compare(n,{k:[restrict(u,n) for u in data] for k,data in refs.items()}):
            rows.append(row)
            frames.extend(history)
            print(n,row['mode'],row['viscosity'],row['valid'],*(round(float(row[k]),5) for k in
                  ['seconds','growth','mean_density_L1_athenak','mean_magnetic_L1_athenak','end_magnetic_L1_athenak',
                   'drift_pct','end_short_velocity_athenak','end_short_pressure_athenak']))
    for suffix,data in [('',rows),('-history',frames)]:
        with (kh.ROOT/f'docs/mhdale-kh-viscosity{suffix}.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]))
            w.writeheader()
            w.writerows(data)
if __name__=='__main__':main()
