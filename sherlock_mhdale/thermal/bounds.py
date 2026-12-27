"""Hold rotor energy degree at two while varying the density remap bound."""
from pathlib import Path
import sys
import csv
import numpy as np

here=Path(__file__).resolve().parent
prior=here.parent/'mhd-ale-rotor-degree'
sys.path.insert(0,str(prior))
from degree import read_audit,v,stock


def prepare(n,b):
    src=prior/f'N{n}/energy2'
    dest=here/f'N{n}/b{b}'
    dest.mkdir(parents=True)
    opts=(src/'options.sh').read_text()
    assert opts.count('-bpt 1 ')==1 and '-ot 2 ' in opts
    (dest/'options.sh').write_text(opts.replace('-bpt 1 ',f'-bpt {b} '))
    for name in ('mhdale_run.py','make_mesh.py'):
        (dest/name).write_bytes((src/name).read_bytes())


def check(root,n,b):
    data=root/f'N{n}/b{b}/data'
    old=root.parent/f'mhd-ale-rotor-degree/N{n}/energy2/data'
    name='mhdale_ale_l2_r1'
    d=data/name
    a,c=[v.load(x/'environment.toml') for x in (old,data)]
    assert c['actual_N']==n and c['actual_seed']==42 and c['launcher']=='srun -n 8'
    assert c['executable_sha256']==(stock if b==1 else a['executable_sha256'])
    assert a['spec_sha256']==c['spec_sha256']
    opts=a['settings']['options'].replace('-bpt 1 ',f'-bpt {b} ')
    assert c['settings']['options']==opts and ' '+opts+' ' in (d/'command.txt').read_text()
    log=(d/'mhdale.log').read_text()
    assert f'--bound-preserving-type {b}\n' in log and '--order-thermo 2\n' in log
    m=v.load(d/'run.toml')
    checks,u=v.inspect(data,'rotor',n)
    assert len(m['frames'])==16
    for i,r in enumerate(m['frames']):
        assert abs(r['time']-.01*i)<1e-10
        if b==1 or not i:
            assert (d/r['file']).read_bytes()==(old/name/r['file']).read_bytes()
    if b==1:
        assert (d/'output/magnetic_audit.csv').read_bytes()==(old/name/'output/magnetic_audit.csv').read_bytes()
    with (d/'output/magnetic_audit.csv').open() as f:
        field=np.array([[x[k] for k in ('mean_Bx','mean_By','mean_Bz')] for x in csv.DictReader(f)],float)
    assert np.linalg.norm(field-field[0],axis=1).max()<1e-10
    stats=read_audit(old/name if b==1 else d,0,m)
    target=v.state(root.parent/f'mhd-ale-validation/rotor-{n}.bin',n)
    return dict(N=n,bound=b,**checks,**stats,**v.errors(u,target),**v.budget(data,.15),
                passes=bool(not stats['negative_checks'] and checks['divB']<1e-8 and min(checks['rhomin'],checks['pmin'])>0))


if __name__=='__main__':
    n,b=map(int,sys.argv[2:])
    if sys.argv[1]=='prepare':prepare(n,b)
    else:
        result=check(here,n,b)
        print(result)
        with (here/'bounds.csv').open('a') as f:
            w=csv.DictWriter(f,fieldnames=list(result))
            if not f.tell():w.writeheader()
            w.writerow(result)
