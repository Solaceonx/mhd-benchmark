"""Recompute the final thermal and shock checks using existing Sherlock outputs."""
from pathlib import Path
import sys,csv,tomllib,math
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'newcodes_results'
sys.path[:0]=[str(ROOT/'sherlock_mhdale'/d) for d in ('thermal','toth','')]
import balanced, rotor_edges, rotor_fine
from toth import fine

def prepare_reference(test,n):
    d=ROOT/f'sweep_results/{test}-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
    m=tomllib.loads((d/'run.toml').read_text())
    assert m['status']=='complete' and m['N']==4096 and m['test']==test and m['seed']==42
    assert abs(m['frames'][-1]['time']-balanced.v.TESTS[test])<1e-9
    bits=(d/m['frames'][-1]['restricted'][str(n)]).read_bytes()
    assert len(bits)==n*n*36
    target=DATA/f'mhd-ale-validation/{test}-{n}.bin'
    if not target.exists():target.write_bytes(bits)
    assert target.read_bytes()==bits

def check(campaign):
    root=DATA/('mhd-ale-'+campaign)
    if campaign.endswith('-resume'):
        # The resumed jobs reused one completed directory by symlink.
        original=DATA/('mhd-ale-'+campaign.removesuffix('-resume'))
        assert (original/'built.sha256').read_text().split()[0]==(root/'built.sha256').read_text().split()[0]
        mode=0 if campaign=='balanced-resume' else 2
        old=original/f'N64/mode-{mode}'
        assert old.is_dir()
        new=root/f'N64/mode-{mode}'
        if not new.exists():new.symlink_to(old,target_is_directory=True)
        assert new.samefile(old)
    if campaign=='balanced-resume':
        for n in (64,128):
            prepare_reference('blast_2d_b50',n)
            for mode in (0,1,2):yield balanced.scan(root,n,mode)
    elif campaign=='rotor-edges-resume':
        for n in (64,128,256):
            prepare_reference('rotor',n)
            result=rotor_edges.check(root,n,2)
            yield result
            if not result['passes']:yield rotor_edges.check(root,n,1)
    elif campaign=='rotor-fine':
        prepare_reference('rotor',256)
        for bound in (1,3):yield rotor_fine.check(root,bound)
    elif campaign=='toth-fine':
        for order in (1,0):
            for schedule in ('control','distortion'):yield fine.verify(root,order,schedule)
    else:raise ValueError(campaign)

def rotor_state(d,i):
    path=d/f'output/abel_frame_{i:03d}.bin'
    info=dict(s.split(None,1) for s in path.with_suffix('.txt').read_text().splitlines() if s)
    assert int(info['n'])==256 and int(info['frame'])==i and int(info['cells_empty'])==0
    assert abs(float(info['time'])-.01*i)<1e-10
    u=np.fromfile(path,dtype='<f8').reshape((256,256,9),order='F')
    assert np.isfinite(u).all()
    for j,key in enumerate(('mean_rho','mean_mx','mean_my','mean_mz','mean_E','mean_Bx','mean_By','mean_Bz')):
        assert abs(u[...,j].mean()-float(info[key]))<1e-9
    return u.astype('<f4').astype(float),int(info['steps'])

def rotor_target(i):
    d=ROOT/'sweep_results/rotor-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
    frame=balanced.v.load(d/'run.toml')['frames'][i]
    assert abs(frame['time']-.01*i)<1e-10
    a,b=[balanced.v.state(d/frame['restricted'][str(n)],n) for n in (128,256)]
    np.testing.assert_allclose(a,b.reshape(128,2,128,2,9).mean((1,3)),rtol=0,atol=2e-6)
    return b

def verify_fields(root,row):
    if 'mode' in row:
        case=root/f"N{row['N']}/mode-{row['mode']}"
    elif 'bound' in row:
        case=root/f"b{row['bound']}"
    else:
        case=root/f"e{row['order']}-{row['schedule']}"
    data=case/'data'
    d=data/'mhdale_ale_l2_r1'
    meta=balanced.v.load(d/'run.toml')
    gamma,=[float(s.split()[1]) for s in (data/'ic.spec').read_text().splitlines() if s.startswith('gamma ')]
    with (d/'diagnostics.csv').open() as f:
        diagnostics=list(csv.DictReader(f))
    stride=(len(diagnostics)-1)//5 if meta['N']==256 else 1
    history=[]
    for i,(frame,sample) in enumerate(zip(meta['frames'],diagnostics,strict=True)):
        assert frame['frame']==int(sample['frame'])==i
        assert frame['steps']==int(sample['steps'])
        assert abs(frame['time']-float(sample['time']))<1e-10
        for key in ('mass','energy','magnetic','rho_min','pressure_min'):
            assert math.isfinite(float(sample[key]))
        if i%stride:
            # The 256² postprocessor measures every output and keeps six states.
            assert frame.get('measured_then_deleted') and 'file' not in frame
            if 'bound' not in row:continue
        if 'bound' in row:
            u,steps=rotor_state(d,i)
            assert steps==frame['steps']
            if 'file' in frame:
                np.testing.assert_array_equal(u,balanced.v.state(d/frame['file'],256))
            target=rotor_target(i)
            if i:
                vel=u[...,1:4]/u[...,:1]
                ref=target[...,1:4]/target[...,:1]
                history.append(dict(**balanced.v.errors(u,target),
                    velocity_L1=np.linalg.norm(vel-ref,axis=2).sum()/np.linalg.norm(ref,axis=2).sum()))
        else:
            u=balanced.v.state(d/frame['file'],meta['N'])
        rho=u[...,0]
        kinetic=np.sum(u[...,1:4]**2,axis=-1)/(2*rho)
        magnetic=np.sum(u[...,5:8]**2,axis=-1)/2
        pressure=(gamma-1)*(u[...,4]-kinetic-magnetic)
        assert np.isfinite(pressure).all()
        for field,value in [('rho_min',rho.min()),('pressure_min',pressure.min()),
                            ('mass',rho.mean()),('energy',u[...,4].mean()),('magnetic',magnetic.mean())]:
            assert math.isclose(value,float(sample[field]),rel_tol=1e-9,abs_tol=1e-11), (
                case,i,field,value,sample[field])
    if 'bound' in row:
        assert len(history)==15
        for k in ('density_L1','magnetic_L1'):
            assert math.isclose(history[-1][k],row[k],rel_tol=1e-10)
        row.update({'mean_'+k:np.mean([r[k] for r in history]) for k in history[0]})

def compare_scores(campaign,results):
    """Require a one-to-one match with the solver-side report, irrespective of run order."""
    filename = {'balanced-resume':'scores.csv', 'rotor-edges-resume':'edges.csv',
                'rotor-fine':'bounds.csv', 'toth-fine':'fine.csv'}[campaign]
    root=DATA/('mhd-ale-'+campaign)
    if campaign=='toth-fine' and not (root/filename).exists():
        # The legacy job completed postprocessing but imported the older
        # interpolation module before it could write any score rows.
        log=(root/'budget-57230776.log').read_text()
        assert log.count("ImportError: cannot import name 'nodal' from 'ale_toth_initial'")==4
        assert log.count('postprocessed mhdale_ale_l2_r1')==4
        assert len(results)==4
        print('57230776: recomputing from fields and native logs, no batch scores available')
        return
    with (root/filename).open() as f:
        saved=list(csv.DictReader(f))
    keys=[k for k in ('N','mode','bound','order','schedule') if k in results[0]]
    def index(rows):
        by_key={tuple(str(row[k]) for k in keys):row for row in rows}
        assert len(by_key)==len(rows), (campaign,'duplicate case')
        return by_key
    local,remote=index(results),index(saved)
    assert local.keys()==remote.keys(), (campaign,local.keys() ^ remote.keys())
    for key,row in local.items():
        source=remote[key]
        assert row.keys()==source.keys()
        for field,value in row.items():
            if str(value)==source[field]: continue
            assert math.isclose(float(value),float(source[field]),rel_tol=1e-10,abs_tol=1e-13), (
                campaign,key,field,value,source[field])

def toth_errors(row):
    d=DATA/f"mhd-ale-toth-fine/e{row['order']}-{row['schedule']}/data/mhdale_ale_l2_r1"
    v=balanced.v
    m=v.load(d/'run.toml')
    row['N']=256
    for code,size in (('athenak',4096),('athenapp',2048)):
        ref=DATA/f'mhd-results-moretests/toth-{code}-reference-reference-N{size}-s42/data/{code}_reference_r1'
        meta=v.load(ref/'run.toml')
        assert meta['status']=='complete' and meta['postprocessed'] and meta['N']==size
        assert meta['test']=='toth' and meta['seed']==42 and meta['gamma']==m['gamma']==5/3
        history=[]
        for f,r in zip(m['frames'],meta['frames'],strict=True):
            assert abs(f['time']-r['time'])<1e-11
            if f['frame'] not in (2,4,6,8,10):continue
            u=v.state(d/f['file'],256)
            b=v.state(ref/r['restricted']['256'],256)
            history.append(v.errors(u,b))
        assert len(history)==5
        for key in history[0]:
            row[code+'_mean_'+key]=np.mean([x[key] for x in history])
            row[code+'_final_'+key]=history[-1][key]

def main(campaign):
    results=list(check(campaign))
    compare_scores(campaign,results)
    for r in results:
        verify_fields(DATA/('mhd-ale-'+campaign),r)
        if campaign=='toth-fine':toth_errors(r)
        assert all(math.isfinite(r[k]) for k in ('seconds','drift_pct','divB','pmin','rhomin'))
        print(campaign,*(r[k] for k in ('N','mode','bound','order','schedule','passes','drift_pct','magnetic_L1','closed_e','edge_e','edge_min_e') if k in r))
    with (ROOT/f'docs/mhdale-{campaign}.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(results[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(results)

if __name__=='__main__':
    for arg in sys.argv[1:]:main(arg)
