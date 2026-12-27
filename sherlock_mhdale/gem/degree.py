"""Change only vector potential degree in the GEM ten-step setup."""
from pathlib import Path
import sys
import csv
import numpy as np

here=Path(__file__).resolve().parent
parent=here.parent/'mhd-ale-gem'
sys.path.insert(0,str(parent))
from check import v,trace,inspect,L,measure,reported


def prepare(p):
    out=here/f'A{p}'
    out.mkdir()
    for file in ('options.sh','mhdale_run.py','make_mesh.py'):
        s=(parent/'control'/file).read_text()
        if file=='options.sh':
            assert s.count('-oa 3 ')==1
            s=s.replace('-oa 3 ',f'-oa {p} ')
        if file=='mhdale_run.py':
            s=s.replace('vector potential degree 3',f'vector potential degree {p}')
        (out/file).write_text(s)


def verify(p):
    name='mhdale_ale_l2_r1'
    old=parent/'control/data'
    data=here/f'A{p}/data'
    d=data/name
    a,b=[v.load(z/'environment.toml') for z in (old,data)]
    for key in ('actual_N','actual_seed','launcher','spec_sha256','executable_sha256'):
        assert a[key]==b[key],key
    assert b['executable_sha256']==(parent/'built.sha256').read_text().split()[0]
    opts=a['settings']['options'].replace('-oa 3 ',f'-oa {p} ')
    assert opts==b['settings']['options'] and ' '+opts+' ' in (d/'command.txt').read_text()
    assert 'viscosity 1, initial state limited L2' in (d/'mhdale.log').read_text()
    initial,ctrl=[v.state(z/name/'state_000.bin',128) for z in (data,old)]
    np.testing.assert_allclose(initial[...,:4],ctrl[...,:4],atol=2e-7,rtol=2e-7)
    checks,u=v.inspect(data,'gem',128)
    assert not inspect(d)['first_phase'] and min(checks['rhomin'],checks['pmin'])>0 and checks['divB']<1e-8
    observed,stats=trace(d)
    frames=v.load(d/'run.toml')['frames']
    with (d/'diagnostics.csv').open() as f:diag=list(csv.DictReader(f))
    assert len(frames)==len(diag)==41
    for i,(frame,row) in enumerate(zip(frames,diag)):
        assert abs(frame['time']*L-i)<1e-8 and i in observed
        record=measure(v.state(d/frame['file'],128))
        np.testing.assert_allclose(record['flux'],reported(row),rtol=1e-6,atol=1e-8)
    out=dict(case=f'A{p}',**checks,**v.budget(data,40/L),**stats,**record,
             **v.errors(u,v.state(parent/'gem-128.bin',128)))
    print(out)
    with (here/'comparison.csv').open('a') as f:
        w=csv.DictWriter(f,fieldnames=list(out))
        if not f.tell():w.writeheader()
        w.writerow(out)


if __name__=='__main__':
    p=int(sys.argv[2])
    assert p in (4,6)
    if sys.argv[1]=='prepare':prepare(p)
    else:verify(p)
