"""Recompute the rotor bound and higher-degree field-loop comparisons."""
import csv
import re
from ale_rotor_heat import kh,v,np,errors
import bounds
from ale_loop_translation import measure
from ale_admissibility import inspect

def rotor():
    root=kh.RESULTS/'mhd-ale-rotor-bounds'
    with (root/'bounds.csv').open() as f:rows=list(csv.DictReader(f))
    assert [(int(r['N']),int(r['bound'])) for r in rows]==[(n,b) for n in (64,128) for b in (1,2,3)]
    for r in rows:
        n,b=int(r['N']),int(r['bound'])
        result=bounds.check(root,n,b)
        for k,x in result.items():
            if isinstance(x,(str,bool,np.bool_)) or x is None:assert str(x or '')==r[k] or str(x)==r[k]
            else:np.testing.assert_allclose(x,float(r[k]),rtol=1e-9,atol=1e-13)
        d=root/f'N{n}/b{b}/data/mhdale_ale_l2_r1'
        ref=kh.ROOT/'sweep_results/rotor-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
        meta=v.load(ref/'run.toml')
        assert meta['status']=='complete' and meta['N']==4096 and meta['test']=='rotor'
        history=[]
        for a,z in zip(v.load(d/'run.toml')['frames'],meta['frames'],strict=True):
            assert abs(a['time']-z['time'])<1e-10
            if not a['time']:continue
            target=v.state(ref/z['restricted']['128'],128).reshape(n,128//n,n,128//n,9).mean(axis=(1,3))
            history.append(errors(v.state(d/a['file'],n),target))
        assert len(history)==15
        yield dict(**result,**{'mean_'+k:np.mean([x[k] for x in history]) for k in history[0]})

def loop():
    root=kh.RESULTS/'mhd-ale-higher'
    with (root/'higher.csv').open() as f:rows=list(csv.DictReader(f))
    assert [(int(r['degree']),int(r['quadrature'])) for r in rows]==[(6,13),(5,12),(7,17),(8,19),(8,23),(10,23)]
    folder=v.folder('field_loop_novz',64)
    old=kh.RESULTS/'mhd-ale-loop/results/distortion-A6-visc1'/folder
    prev=v.load(old/'environment.toml')
    for r in rows:
        p,q=int(r['degree']),int(r['quadrature'])
        data=root/f'q{q}/results/distortion-A{p}-visc1'/folder
        d=data/'mhdale_ale_l2_r1'
        env=v.load(data/'environment.toml')
        assert env['spec_sha256']==prev['spec_sha256']==r['spec']
        assert env['executable_sha256']==v.BINARY and env['launcher']=='srun -n 8'
        opts=prev['settings']['options'].replace('-oa 6',f'-oa {p}'+(f' -oq {q}' if q!=p+7 else ''))
        assert env['settings']['options']==opts and ' '+opts+' ' in (d/'command.txt').read_text()
        log=(d/'mhdale.log').read_text()
        assert re.findall(r'Order of quadrature:\s+(\d+)',log)==[str(q)]
        assert 'viscosity 1, initial state limited L2' in log
        stats=inspect(d)
        assert not stats['first_phase'] and not stats['sampled_bad']
        m=v.load(d/'run.toml')
        assert m['remaps']==0 and m['wall_seconds']==float(r['seconds'])
        if p==6:
            for a in m['frames']:assert (d/a['file']).read_bytes()==(old/d.name/a['file']).read_bytes()
        h=list(measure(d,f'A{p}-q{q}'))
        assert len(h)==21
        np.testing.assert_allclose([np.mean([x['analytic_L1'] for x in h[1:]]),h[-1]['analytic_L1']],
                                   [float(r['mean_analytic']),float(r['final_continuum'])],rtol=1e-9)
        yield r

if __name__=='__main__':
    for name,func in [('higher',loop),('rotor-bounds',rotor)]:
        rows=list(func())
        with (kh.ROOT/f'docs/mhdale-{name}.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(name,len(rows))
