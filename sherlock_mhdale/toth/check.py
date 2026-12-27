"""Isolate discontinuity initialization from timestep, energy degree and limiting."""
import csv
import sys
import numpy as np
from pathlib import Path
import validation as v
from degree import read_audit
from ale_toth_initial import interpolate
here=Path(__file__).resolve().parent
v.TESTS['toth']=.02/np.sqrt(5)
stock='b188cc570bc82b3adb2a9d1b4a1a8ab163bfbabb4cc957bac3c71619d7163232'
spec={64:'0cd88437b470d63c2b4e0a40834dc42dd924e1ed9314d0cf363fe296757534a8',
      128:'ae06669d35fd44ed18de027016d90efbf8eb100fa051e7ba90648fb61b8d10bb'}

def check(n,label,original=None):
    original=here if original is None else original
    data=(original if label=='stock' else here)/f'N{n}'/label/'data'
    name='mhdale_ale_l2_r1'
    d=data/name
    prior=original/f'N{n}/stock/data'
    env=v.load(data/'environment.toml')
    orig=v.load(prior/'environment.toml')
    assert env['actual_N']==n and env['actual_seed']==42 and env['launcher']=='srun -n 8'
    assert env['spec_sha256']==orig['spec_sha256']==spec[n]
    assert orig['executable_sha256']==stock
    assert env['executable_sha256']==(stock if label=='stock' else (here/'built.sha256').read_text().split()[0])
    options=orig['settings']['options']
    if 'half' in label:options=options.replace('-cfl 0.5 ','-cfl 0.25 ')
    if 'constant' in label:options=options.replace('-ot 1 ','-ot 0 ')
    assert env['settings']['options']==options and ' '+options+' ' in (d/'command.txt').read_text()
    checks,a=v.inspect(data,'toth',n)
    m=v.load(d/'run.toml')
    assert len(m['frames'])==11 and all(abs(r['time']-i*v.TESTS['toth']/10)<1e-10 for i,r in enumerate(m['frames']))
    if label=='stock':return
    if label=='control':
        for f in m['frames']:
            assert (prior/name/f['file']).read_bytes()==(d/f['file']).read_bytes()
    mode='bilinear' if 'bilinear' in label else 'midpoint' if label.startswith('midpoint') else 'stock'
    cells,_=interpolate(n,mode)
    x,y=np.indices((n,n))
    expected=cells[(x//2+2*(y//2))%(n//2),y%2,x%2]
    initial=v.state(d/'state_000.bin',n)
    u=(initial[...,1]+2*initial[...,2])/np.sqrt(5)
    np.testing.assert_allclose(u,expected,atol=7e-7,rtol=0)
    if 'balanced' in label:
        from energy import deficits
        baseline=original/f'N{n}'/(mode+'_constant' if 'constant' in label else mode)/'data'/name
        before=v.state(baseline/'state_000.bin',n)
        np.testing.assert_array_equal(before[...,:4],initial[...,:4])
        np.testing.assert_array_equal(before[...,5:8],initial[...,5:8])
        change=np.array(deficits(2 if mode=='bilinear' else 1))
        offset=(x//2+2*(y//2))%(n//2)-n//4
        target=np.zeros_like(u)
        for i,k in enumerate(range(-3,1)):target[offset==k]=change[i]
        np.testing.assert_allclose(initial[...,4]-before[...,4],target,rtol=0,atol=1e-5)
        def energy(folder):
            with (folder/'output/magnetic_audit.csv').open() as f:
                return float(next(csv.DictReader(f))['total_energy'])
        np.testing.assert_allclose(energy(d)-energy(baseline),change.sum()*2/n,rtol=0,atol=1e-10)
        assert abs(energy(d)-v.state(here/f'ref_N{n}_000.bin',n)[...,4].mean())<.015
    result=read_audit(d,int('limited' in label),m)
    ref=v.state(here/f'ref_N{n}_010.bin',n)
    row=dict(N=n,case=label,u0=u.mean(),u_final=((a[...,1]+2*a[...,2])/np.sqrt(5)).mean(),
             **checks,**result,**v.budget(data,v.TESTS['toth']),**v.errors(a,ref))
    row['passes']=bool(min(checks['rhomin'],checks['pmin'])>0 and checks['divB']<1e-8 and not result['negative_checks'])
    if 'conserve' in label:
        lines=[s.split() for s in (d/'mhdale.log').read_text().splitlines() if s.startswith('BUDGET ')]
        assert len(lines)==checks['remaps']>0 and all(len(s)==8 and s[1]=='1' for s in lines)
        budgets=np.asarray([s[2:] for s in lines],float)
        assert np.isfinite(budgets).all() and budgets[:,:2].min()>0
        assert np.max(np.abs(budgets[:,2:]))<1e-10
        with (d/'output/magnetic_audit.csv').open() as f:
            audit=list(csv.DictReader(f))
        jumps=[float(x['total_energy'])-float(audit[i-1]['total_energy'])
               for i,x in enumerate(audit) if x['phase']=='post_remap']
        assert len(jumps)==len(lines) and max(map(abs,jumps))<1e-9
        assert abs(result['limiter_energy_change'])<1e-9
        if 'constant' in label:
            previous=here/f'N{n}/bilinear_balanced_constant_limited/data'/name
            assert (previous/'state_000.bin').read_bytes()==(d/'state_000.bin').read_bytes()
    return row

if __name__=='__main__':
    row=check(int(sys.argv[1]),sys.argv[2])
    if row:
        print(row)
        with (here/'toth.csv').open('a') as f:
            w=csv.DictWriter(f,fieldnames=list(row))
            if not f.tell():w.writeheader()
            w.writerow(row)
