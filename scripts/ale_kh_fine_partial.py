"""Frozen interim 256² KH comparison, through t=1.5 only."""
import csv
import numpy as np
from ale_kh_grid_pressure import base, native, v, ref, other, reference, modes, errors, pressure, kh

def compare():
    paths=[base/root/v.folder('kh_uniform',256) for root in
           ('mhd-ale-validation/results/control','mhd-ale-kh-fine/fixed')]
    on,off=[v.load(d/'environment.toml') for d in paths]
    assert v.verify(paths[0],'control')==off['spec_sha256']
    assert off['executable_sha256']==v.BINARY and on['settings']['options']==off['settings']['options']
    assert off['settings']['env']=='ABEL_IC=l2 ABEL_VISC=0'
    x,y=[list(native(d,256,15,1-i)) for i,d in enumerate(paths)]
    np.testing.assert_array_equal(x[0],y[0])
    for code,d in [('athenak',ref),('ramses',other)]:
        b=reference(d,code,256,range(16))
        for case,a in [('on',x),('off',y)]:
            for i in range(1,16):
                yield dict(reference=code,viscosity=case,time=i/10,
                           growth=modes(a[i])[0]/modes(a[0])[0]*modes(b[0])[0]/modes(b[i])[0],
                           pressure_rms=np.sqrt(np.mean((pressure(a[i])-pressure(b[i]))**2)),
                           **errors(a[i],b[i]))

if __name__=='__main__':
    rows=list(compare())
    with (kh.ROOT/'docs/mhdale-kh-fine-partial.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
