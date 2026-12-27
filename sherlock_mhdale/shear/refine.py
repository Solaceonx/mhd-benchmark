"""Verify KH refinement and compressible Orszag–Tang transfer of the shear sensor."""
from pathlib import Path
import csv
import hashlib
import json
import sys
import validation as v
from ale_admissibility import inspect

here=Path(__file__).resolve().parent
tests={'kh_uniform':31,'orszag_tang':21}
binary='9ca62ba36ed06adf3e8d8a4cf2060d205a8095d2300e9fd29051b4fb481bffe8'
stock='4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c'
def archive(base,test):
    data=base/v.folder(test,128)
    d=data/'mhdale_ale_l2_r1'
    m=v.load(d/'run.toml')
    env=v.load(data/'environment.toml')
    assert env['launcher']=='srun -n 8' and env['actual_seed']==42
    v.inspect(data,test,128)
    assert len(m['frames'])==tests[test] and env['executable_sha256']==stock
    return dict(spec=env['spec_sha256'],options=env['settings']['options'],
                frames=[hashlib.sha256((d/r['file']).read_bytes()).hexdigest() for r in m['frames']])

def check(test,floor):
    assert floor in ('1','0.1','0') and test in tests
    old=json.loads((here/'archive.json').read_text())[test]
    data=here/test/f'floor-{floor}'/v.folder(test,128)
    env=v.load(data/'environment.toml')
    assert env['launcher']=='srun -n 8' and env['actual_seed']==42
    assert env['executable_sha256']==binary and env['spec_sha256']==old['spec']
    assert env['settings']['options']==old['options'] and env['settings']['env']=='ABEL_IC=l2'
    d=data/'mhdale_ale_l2_r1'
    assert old['options'] in (d/'command.txt').read_text()
    log=(d/'mhdale.log').read_text()
    assert 'viscosity 1, initial state limited L2' in log
    assert [float(r.split()[1]) for r in log.splitlines() if r.startswith('QUADRATIC_FLOOR ')]==[float(floor)]
    checks,_=v.inspect(data,test,128)
    m=v.load(d/'run.toml')
    assert len(m['frames'])==tests[test]
    for i,r in enumerate(m['frames']):
        assert abs(r['time']-i*v.TESTS[test]/(tests[test]-1))<1e-10
        if floor=='1' or i==0:
            assert hashlib.sha256((d/r['file']).read_bytes()).hexdigest()==old['frames'][i],(test,i)
    thermal=inspect(d)
    valid=not (thermal['sampled_bad'] or thermal['first_phase']) and checks['divB']<1e-8
    return dict(test=test,floor=floor,steps=m['steps'],**checks,**v.budget(data,v.TESTS[test]),
                before_bad=thermal['before_bad'],after_bad=thermal['after_bad'],valid=valid)

if __name__=='__main__':
    if sys.argv[1]=='archive':
        base=here.parents[1]/'newcodes_results/mhd-results-mhdale-l2full'
        print(json.dumps({test:archive(base,test) for test in tests},indent=2))
    else:
        test,floor=sys.argv[1:]
        result=check(test,floor)
        print(result)
        with (here/test/f'floor-{floor}.csv').open('x') as f:
            w=csv.DictWriter(f,fieldnames=list(result))
            w.writeheader()
            w.writerow(result)
        if not result['valid']:raise SystemExit('physical checks failed')
