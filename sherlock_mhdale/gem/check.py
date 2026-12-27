"""Audit fixed-coordinate flux and equal-time GEM potential changes."""
import csv
from pathlib import Path
import sys
import numpy as np
import validation as v
from ale_admissibility import inspect
from flux import measure,reported,L
here=Path(__file__).resolve().parent
v.TESTS['gem']=40/L
n=128

def trace(d):
    with (d/'output/magnetic_audit.csv').open() as f:rows=list(csv.DictReader(f))
    lines=[x.split() for x in (d/'mhdale.log').read_text().splitlines() if x.startswith('GEMTRACE ')]
    assert len(lines)==len(rows)>0
    assert all(len(x)==10 for x in lines)
    assert [(float(x[1]),x[2]) for x in lines]==[(float(r['time']),r['phase']) for r in rows]
    a=np.array([x[3:] for x in lines],float)
    assert np.isfinite(a).all() and a[:,3:].min()>=1 and a[:,2].max()<1e-8
    np.testing.assert_allclose(a[0,:2],.2,atol=1e-10,rtol=0)
    assert lines[0][2]=='initial' and lines[-1][2]=='accepted_step'
    assert abs(float(lines[-1][1])*L-40)<1e-9
    post=np.array([x[2]=='post_remap' for x in lines[1:]])
    assert np.array_equal(post,[x[2]=='pre_remap' for x in lines[:-1]])
    delta=np.diff(a[:,:2],axis=0)
    transfers=delta[post]
    np.testing.assert_allclose(transfers.sum(axis=0)+delta[~post].sum(axis=0),a[-1,:2]-a[0,:2],atol=1e-12)
    observed={round(float(x[1])*L,8):z[:2].mean() for x,z in zip(lines,a) if x[2] in ('initial','accepted_step')}
    return observed,dict(native_final=a[-1,:2].mean(),native_peak=a[:,:2].mean(axis=1).max(),
                         max_sheet_gap=abs(a[:,0]-a[:,1]).max(),max_copy_spread=a[:,2].max(),
                         net_transfer=transfers.sum(axis=0).mean(),absolute_transfer=abs(transfers).sum(axis=0).mean(),
                         other_change=delta[~post].sum(axis=0).mean())

def check(label):
    data=here/label/'data'
    prior=here.parent/'mhd-results-mhdale-l2full'/v.folder('gem',n)
    env=v.load(data/'environment.toml')
    orig=v.load(prior/'environment.toml')
    assert env['executable_sha256']==(here/'built.sha256').read_text().split()[0]
    assert orig['executable_sha256']=='4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c'
    assert env['actual_N']==n and env['actual_seed']==42 and env['launcher']==orig['launcher']=='srun -n 8'
    assert env['spec_sha256']==orig['spec_sha256']=='f160e2c7be955ed61240f2db3550851a0d3149bc4e2da3775bf27a93723263bf'
    d=data/'mhdale_ale_l2_r1'
    opts=orig['settings']['options'].replace(*v.CHANGES[label])
    assert env['settings']['options']==opts and ' '+opts+' ' in (d/'command.txt').read_text()
    assert env['settings']['env']=='ABEL_IC=l2' and 'viscosity 1, initial state limited L2' in (d/'mhdale.log').read_text()
    checks,a=v.inspect(data,'gem',n)
    screen=inspect(d)
    assert not screen['first_phase'] and min(checks['pmin'],checks['rhomin'])>0 and checks['divB']<1e-8
    frames=v.load(d/'run.toml')['frames']
    with (d/'diagnostics.csv').open() as f:diag=list(csv.DictReader(f))
    assert len(frames)==len(diag)==41
    observed,stats=trace(d)
    results=[]
    for i,(f,r) in enumerate(zip(frames,diag)):
        assert abs(f['time']*L-i)<1e-8
        file=d/f['file']
        if label=='control' or i==0:
            assert file.read_bytes()==(prior/d.name/f['file']).read_bytes()
        result=measure(v.state(file,n))
        np.testing.assert_allclose(result['flux'],reported(r),rtol=1e-6,atol=1e-8)
        results.append(dict(time=i,direct=observed[i],**result))
    row=dict(case=label,**checks,**v.budget(data,40/L),**stats,**results[-1],
             **v.errors(a,v.state(here/'gem-128.bin',n)))
    print(row)
    for path,records in [(here/label/'flux.csv',results),(here/'comparison.csv',[row])]:
        with path.open('a') as f:
            w=csv.DictWriter(f,fieldnames=list(records[0]))
            if not f.tell():w.writeheader()
            w.writerows(records)
if __name__=='__main__':check(sys.argv[1])
