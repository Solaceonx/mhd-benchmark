"""Predict the initial total energy from the Q2 kinetic energy and archived controls."""
import csv
import sys
import numpy as np
from ale_toth_initial import root,nodal
sys.path.insert(0,str(root/'sherlock_mhdale/toth'))
from energy import deficits
base=root/'newcodes_results'
archive=base/'mhd-results-moretests'

def initial(path):
    with (path/'output/magnetic_audit.csv').open() as f:
        row=next(csv.DictReader(f))
    assert row['phase']=='initial' and float(row['time'])==0
    return float(row['total_energy'])

def kinetic(n,mode):
    # Three-point Gauss quadrature integrates the squared biquadratic exactly.
    t,w=np.polynomial.legendre.leggauss(3)
    basis=np.stack([t*(t-1)/2,1-t*t,t*(t+1)/2],axis=1)
    v=basis@nodal(n,mode)@basis.T
    return (w@(v**2)@w)/8

def predict(n):
    name='mhdale_ale_l2_r1'
    original=initial(archive/f'toth-mhdale-ale_l2-run-N{n}-s42/data'/name)
    ref=[]
    for code,size in [('athenak',4096),('athenapp',2048)]:
        d=archive/f'toth-{code}-reference-reference-N{size}-s42/data/{code}_reference_r1'
        ref.append(np.fromfile(d/'ref_N128_000.bin','<f4').reshape(128,128,9,order='F')[...,4].mean(dtype=float))
    np.testing.assert_allclose(*ref,atol=1e-6,rtol=0)
    background=original-kinetic(n,'stock').mean()
    for i,mode in enumerate(('stock','midpoint','bilinear')):
        ke=kinetic(n,mode)
        predicted=background+ke.mean()
        trial=base/f'mhd-ale-toth/N{n}/{mode}/data'/name
        if (trial/'output/magnetic_audit.csv').is_file():
            np.testing.assert_allclose(predicted,initial(trial),rtol=0,atol=1e-9)
        delta=50-ke[n//4-3:n//4+1]
        corrected=''
        if i:
            np.testing.assert_allclose(delta,deficits(i),rtol=0,atol=1e-12)
            corrected=predicted+delta.sum()*2/n
        yield dict(N=n,mode=mode,reference=ref[0],predicted=predicted,
                   offset_pct=100*(predicted/ref[0]-1),corrected=corrected,
                   corrected_offset_pct=100*(corrected/ref[0]-1) if i else '')

if __name__=='__main__':
    rows=[r for n in (32,64,128,256,512) for r in predict(n)]
    with (root/'docs/mhdale-toth-energy.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def cell_check(n):
    """Compare output-grid conserved energy and inferred gas pressure at t=0."""
    d=archive/'toth-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
    def state(path):
        return np.fromfile(path,'<f4').reshape(n,n,9,order='F').astype(float)
    def pressure(a):
        return (2/3)*(a[...,4]-.5*((a[...,1:4]**2).sum(-1)/a[...,0]+(a[...,5:8]**2).sum(-1)))
    def relative(a,b):return np.sum(abs(a-b))/np.sum(abs(b))
    ref=state(d/f'ref_N{n}_000.bin')
    x,y=np.indices((n,n))
    offset=(x//2+2*(y//2))%(n//2)-n//4
    for i,mode in enumerate(('stock','midpoint','bilinear')):
        path=base/f'mhd-ale-toth/N{n}/{mode}/data/mhdale_ale_l2_r1/state_000.bin'
        if not path.exists():continue
        a=state(path)
        for corrected in range(2 if i else 1):
            if corrected:
                for k,heat in enumerate(deficits(i)):a[...,4][offset==k-3]+=heat
            yield dict(N=n,mode=mode,predicted_correction=corrected,
                       energy_L1=relative(a[...,4],ref[...,4]),
                       inferred_pressure_L1=relative(pressure(a),pressure(ref)),
                       inferred_peak=pressure(a).max(),reference_peak=pressure(ref).max())

if __name__=='__main__':
    cells=[r for n in (64,128) for r in cell_check(n)]
    if cells:
        with (root/'docs/mhdale-toth-cell-check.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(cells[0]))
            w.writeheader()
            w.writerows(cells)
