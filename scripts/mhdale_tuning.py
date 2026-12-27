"""Compare saved MHD-ALE setups on matched grids and flag inadmissible sampled output."""
from pathlib import Path
import csv
import tomllib
import numpy as np
import test_diagnostics as td

ROOT = Path(__file__).resolve().parents[1]


def measure(data, test, n, variant):
    base = ROOT/('sweep_results' if variant=='ale' else 'mhdale_l2_results')
    d = base/f'{test}-mhdale-{variant}-run-N{n}-s42/data/mhdale_{variant}_r1'
    info = tomllib.loads((d/'run.toml').read_text())
    assert info['status']=='complete' and info['timing_valid'] and info['N']==n
    frame = info['frames'][-1]
    assert np.isclose(frame['time'],data.sw.configs[test]['t_end'])
    key = ('magnetic' if test=='field_loop_novz' else 'density')+'_relative_L1'
    err = frame.get('errors',{}).get(key)
    magnetic_error = frame.get('errors',{}).get('magnetic_relative_L1')
    if err is None:
        ref, _ = data.reference(test,n,42,frame['time'])
        a = np.fromfile(d/frame['file'],dtype='<f4').reshape(ref.shape,order='F')
        errors = td.compute_errors(a,ref)
        err = errors[key]
        magnetic_error = errors['magnetic_relative_L1']
    with (d/'diagnostics.csv').open() as f:
        samples = list(csv.DictReader(f))
    start, end = samples[0], samples[-1]
    return dict(error=err,magnetic_error=magnetic_error,seconds=info['wall_seconds'],pmin=min(float(r['pressure_min']) for r in samples),
                magnetic_ratio=float(end['magnetic'])/float(start['magnetic']),
                energy_change=float(end['energy'])/float(start['energy'])-1)


def main():
    data = td.Data()
    rows = []
    for test in ('entropy','field_loop_novz','kh_uniform','gem','orszag_tang','brio_wu','rotor','blast_2d_b50'):
        for n in (64,128,256):
            if test=='kh_uniform' and n==256:
                continue
            row = dict(test=test,N=n)
            for v in ('ale','ale_l2','ale_l2_q4'):
                row.update({v+'_'+k:x for k,x in measure(data,test,n,v).items()})
            rows.append(row)
    with (ROOT/'docs/mhdale-tuning.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__=='__main__':
    main()
