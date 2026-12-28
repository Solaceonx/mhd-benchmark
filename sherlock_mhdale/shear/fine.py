"""Verify the fixed ten-step 256² KH run without artificial viscosity."""
import csv
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
from stock import prepare,v,base,inspect

here=Path(__file__).resolve().parent
test='kh_uniform'
def check(control=None,reference=None):
    data=here/'fixed'/v.folder(test,256)
    run=data/'mhdale_ale_l2_r1'
    env=v.load(data/'environment.toml')
    assert env['executable_sha256']==v.BINARY and env['actual_seed']==42 and env['launcher']=='srun -n 8'
    assert env['actual_N']==256 and env['settings']['env']=='ABEL_IC=l2 ABEL_VISC=0'
    opts=json.loads((base/'selection.json').read_text())['options']
    assert env['settings']['options']==opts and ' '+opts+' ' in (run/'command.txt').read_text()
    assert 'viscosity 0, initial state limited L2' in (run/'mhdale.log').read_text()
    checks,a=v.inspect(data,test,256)
    m=v.load(run/'run.toml')
    assert len(m['frames'])==31
    for i,r in enumerate(m['frames']):
        assert abs(r['time']-i/10)<1e-10
        native=np.fromfile(run/f'output/abel_frame_{i:03d}.bin','<f8').reshape((256,256,9),order='F')
        assert np.isfinite(native).all() and native[...,0].min()>0
        if 'file' in r:np.testing.assert_array_equal(native.astype('<f4'),v.state(run/r['file'],256))
    # The archived 16-rank run is not the paired eight-rank control.
    control=control or base/'results/control'/v.folder(test,256)
    v.HERE=base
    assert v.verify(control,'control')==env['spec_sha256']
    for folder in (control,data):
        assert hashlib.sha256((folder/'ic.spec').read_bytes()).hexdigest()==env['spec_sha256']
    paired=control/run.name
    assert 'viscosity 1, initial state limited L2' in (paired/'mhdale.log').read_text()
    raw=Path('output/abel_frame_000.bin')
    if (paired/raw).exists():
        assert (paired/raw).read_bytes()==(run/raw).read_bytes()
    else:
        assert (paired/'state_000.bin').read_bytes()==(run/'state_000.bin').read_bytes()
    thermal=inspect(run)
    with (run/'output/magnetic_audit.csv').open() as f:
        b=np.array([[r['mean_Bx'],r['mean_By'],r['mean_Bz']] for r in csv.DictReader(f)],float)
    flux=np.linalg.norm(b-b[0],axis=1).max()
    valid=not (thermal['first_phase'] or thermal['sampled_bad']) and checks['divB']<1e-8 and flux<1e-10
    result=dict(**checks,**v.budget(data,3),**v.errors(a,v.state(reference or base/'kh_uniform-256.bin',256)),
                flux_error=flux,valid=bool(valid),spec=env['spec_sha256'])
    (here/'fine.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print(result)
    assert valid

if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare(Path(sys.argv[2]),here/'fixed','control',0)
    elif sys.argv[1]=='local':
        root=here.parents[1]
        here=root/'newcodes_results/mhd-ale-kh-fine'
        base=here.parent/'mhd-ale-validation'
        ref=root/'sweep_results/kh_uniform-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
        m=v.load(ref/'run.toml')
        assert m['status']=='complete' and m['N']==4096 and m['frames'][-1]['time']==3
        check(here.parent/'ale-snapshots/mhd-ale-validation/results/control'/v.folder(test,256),
              ref/m['frames'][-1]['restricted']['256'])
    else:check()
