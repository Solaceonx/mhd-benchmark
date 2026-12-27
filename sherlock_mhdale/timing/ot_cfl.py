"""CFL 0.7 at 128² with the three previously validated OT schedules."""
from pathlib import Path
import sys
import numpy as np
from integrators import base, options, v

here=Path(__file__).resolve().parent
test='orszag_tang'
n=128


def prepare(mode):
    source=base/'drivers'/mode/test/str(n)
    dest=here/'drivers'/mode
    dest.mkdir(parents=True)
    (dest/'options.sh').write_text(options('cfl7',(source/'options.sh').read_text()))
    driver=(source/'mhdale_run.py').read_text()
    key='integrator="SSP RK3", courant=0.5'
    assert driver.count(key)==1
    (dest/'mhdale_run.py').write_text(driver.replace(key,key.replace('0.5','0.7')))
    (dest/'make_mesh.py').write_bytes((source/'make_mesh.py').read_bytes())


def check(mode):
    old=base/'results'/mode/v.folder(test,n)
    new=here/mode/'data'
    a,b=[v.load(d/'environment.toml') for d in (old,new)]
    assert b['executable_sha256']==a['executable_sha256']==v.BINARY
    for key in ('launcher','actual_N','actual_seed','spec_sha256','geometry','variant'):
        assert a[key]==b[key],key
    opts=options('cfl7',a['settings']['options'])
    assert b['settings']==dict(a['settings'],options=opts,courant=.7)
    p,q=[d/'mhdale_ale_l2_r1' for d in (old,new)]
    assert ' '+opts+' ' in (q/'command.txt').read_text()
    assert 'viscosity 1, initial state limited L2' in (q/'mhdale.log').read_text()
    assert (p/'state_000.bin').read_bytes()==(q/'state_000.bin').read_bytes()
    stats,_=v.inspect(new,test,n)
    frames=v.load(q/'run.toml')['frames']
    np.testing.assert_allclose([r['time'] for r in frames],np.arange(21)/40,atol=1e-12,rtol=0)
    assert stats['divB']<1e-8 and min(stats['rhomin'],stats['pmin'])>0
    print(mode,stats,v.budget(new,.5))


if __name__=='__main__':
    action,mode=sys.argv[1:]
    assert mode in ('control','interval20','distortion')
    {'prepare':prepare,'check':check}[action](mode)
