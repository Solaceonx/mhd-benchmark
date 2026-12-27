"""Measure conservation changes at zero quadratic viscosity floor."""
from pathlib import Path
import sys
from quadratic import patch
from compare import check,v
from ale_admissibility import inspect
here=Path(__file__).resolve().parent

def verify(mode):
    d=here/f'mode-{mode}'/v.folder('kh_uniform',64)/'mhdale_ale_l2_r1'
    control=here.parent/'mhd-ale-sensor/floor-0'/v.folder('kh_uniform',64)/d.name
    log=(d/'mhdale.log').read_text()
    assert [float(x.split()[1]) for x in log.splitlines() if x.startswith('QUADRATIC_FLOOR ')]==[0.]
    assert 'viscosity 1, initial state limited L2' in log
    for i in range(31 if mode==0 else 1):
        name=f'state_{i:03d}.bin'
        assert (d/name).read_bytes()==(control/name).read_bytes()
    if mode==0:
        audit='output/magnetic_audit.csv'
        assert (d/audit).read_bytes()==(control/audit).read_bytes()
    result=inspect(d)
    print(result)
    assert not (result['sampled_bad'] or result['first_phase'])
    check(mode)

if __name__=='__main__':
    if sys.argv[1]=='build':patch(here/'build',conservative=True)
    else:verify(int(sys.argv[1]))
