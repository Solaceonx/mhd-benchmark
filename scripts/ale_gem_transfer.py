"""Check fixed-point potential histories against sampled cut flux and remap jumps."""
import csv
import numpy as np
from ale_gem import v,root,measure,check,L,inspect
from check import trace

base=root/'newcodes_results/mhd-ale-gem'
prior=base.parent/'mhd-results-mhdale-l2full'/v.folder('gem',128)
name='mhdale_ale_l2_r1'


def study(row):
    label=row['case']
    higher=label in ('A4','A6')
    data=(base.parent/'mhd-ale-gem-degree' if higher else base)/label/'data'
    env=v.load(data/'environment.toml')
    old=v.load(prior/'environment.toml')
    assert env['spec_sha256']==old['spec_sha256'] and env['launcher']=='srun -n 8'
    assert env['executable_sha256']==(base/'built.sha256').read_text().split()[0]
    change=('-oa 3 ',f'-oa {label[1]} ') if higher else v.CHANGES[label]
    opts=old['settings']['options'].replace(*change)
    assert env['settings']['options']==opts and ' '+opts+' ' in (data/name/'command.txt').read_text()
    d=data/name
    stamps,stats=trace(d)
    assert not inspect(d)['first_phase']
    checks,a=v.inspect(data,'gem',128)
    assert min(checks['rhomin'],checks['pmin'])>0 and checks['divB']<1e-8
    assert abs(stats['native_final']-.2-stats['net_transfer']-stats['other_change'])<1e-10
    ref=root/'sweep_results/gem-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
    target=v.load(ref/'run.toml')
    assert target['status']=='complete' and target['N']==4096 and target['test']=='gem'
    frames,_=check(d,128)
    traces=[line.split() for line in (d/'mhdale.log').read_text().splitlines() if line.startswith('GEMTRACE ')]
    time=np.array([float(x[1])*L for x in traces])
    assert np.all(np.diff(time)>=0)
    flux=np.array([.5*(float(x[3])+float(x[4])) for x in traces])
    after=np.array([x[2]=='post_remap' for x in traces])
    assert after.sum()==checks['remaps']
    np.testing.assert_array_equal(np.diff(time)[after[1:]],0)
    jump=np.diff(flux,prepend=flux[0])*after
    cumulative=np.cumsum(jump)
    absolute=np.cumsum(abs(jump))
    results=[]
    for i,(f,g) in enumerate(zip(frames,target['frames'],strict=True)):
        assert abs(g['time']*L-i)<1e-8
        if label=='control' or (i==0 and not higher):
            assert (d/f['file']).read_bytes()==(prior/name/f['file']).read_bytes()
        u=v.state(d/f['file'],128)
        b=v.state(ref/g['restricted']['128'],128)
        j=np.searchsorted(time,i+1e-9,side='right')-1
        assert abs(time[j]-i)<1e-8 and abs(flux[j]-stamps[i])<1e-12
        results.append(dict(case=label,time=i,native=stamps[i],transfer=cumulative[j],
                            transfer_abs=absolute[j],between=stamps[i]-flux[0]-cumulative[j],
                            **measure(u),**v.errors(u,b)))
    for k,val in {**checks,**stats,**v.budget(data,40/L),**results[-1]}.items():
        if k in row and k!='case':np.testing.assert_allclose(val,float(row[k]),rtol=1e-8,atol=1e-12)
    print(label,stats['net_transfer'],stats['other_change'],*(np.mean([r[k] for r in results[1:]]) for k in ('density_L1','magnetic_L1')))
    return results


if __name__=='__main__':
    with (base/'comparison.csv').open() as f:
        history=[r for row in csv.DictReader(f) for r in study(row)]
    extra=base.parent/'mhd-ale-gem-degree/comparison.csv'
    if extra.exists():
        with extra.open() as f:history.extend(r for row in csv.DictReader(f) for r in study(row))
    with (root/'docs/mhdale-gem-transfer.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(history[0]))
        w.writeheader()
        w.writerows(history)
