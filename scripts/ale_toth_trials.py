"""Recheck Tóth runs, including native extrema and two numerical references."""
from pathlib import Path
import sys
import csv
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'sherlock_mhdale'/d) for d in ('toth','thermal','')]
import check
from check import v
campaign=sys.argv[1] if __name__=='__main__' and len(sys.argv)>1 else 'trials'
assert campaign in ('trials','heat','conserve')
base=root/'newcodes_results'/('mhd-ale-toth'+('' if campaign=='trials' else '-'+campaign))
check.here=base

def reference(code,size,n):
    d=root/f'newcodes_results/mhd-results-moretests/toth-{code}-reference-reference-N{size}-s42/data/{code}_reference_r1'
    meta=v.load(d/'run.toml')
    assert meta['status']=='complete' and meta['postprocessed'] and meta['N']==size
    assert meta['test']=='toth' and meta['seed']==42 and meta['gamma']==5/3
    assert len(meta['frames'])==11
    for i,r in enumerate(meta['frames']):
        assert abs(r['time']-v.TESTS['toth']*i/10)<1e-11
        path=d/r['restricted'][str(n)]
        if code=='athenak' and i==10:
            assert path.read_bytes()==(base/path.name).read_bytes()
        yield v.state(path,n)

def main():
    with (base/'toth.csv').open() as f:
        records=list(csv.DictReader(f))
    assert len({(r['N'],r['case']) for r in records})==len(records)
    results=[]
    for n in (64,128):
        batch=[r for r in records if int(r['N'])==n]
        if not batch:continue
        prior=base.parent/'mhd-ale-toth'
        check.check(n,'stock',prior)
        if campaign!='conserve':assert batch[0]['case']=='control'
        refs={code:list(reference(code,size,n)) for code,size in [('athenak',4096),('athenapp',2048)]}
        for record in batch:
            label=record['case']
            row=check.check(n,label,prior)
            for k,val in row.items():
                if isinstance(val,(bool,str)):assert str(val)==record[k]
                else:np.testing.assert_allclose(val,float(record[k]),atol=1e-10,rtol=1e-8)
            d=base/f'N{n}/{label}/data/mhdale_ale_l2_r1'
            frames=v.load(d/'run.toml')['frames']
            a=[v.state(d/r['file'],n) for r in frames]
            if campaign=='conserve' and 'constant' not in label:
                previous=base.parent/f'mhd-ale-toth-heat/N{n}'/label.removesuffix('_conserve')/'data'/d.name
                assert (previous/'state_000.bin').read_bytes()==(d/'state_000.bin').read_bytes()
            row['momentum_change']=row['u_final']-row['u0']
            row['initial_mean_energy']=a[0][...,4].mean()
            with (d/'output/magnetic_audit.csv').open() as stream:
                native=float(next(csv.DictReader(stream))['total_energy'])
            target=refs['athenak'][0][...,4].mean()
            np.testing.assert_allclose(target,refs['athenapp'][0][...,4].mean(),atol=1e-6,rtol=0)
            row['initial_native_energy']=native
            row['evolution_drift_pct']=row['drift_pct']-row['energy_jump_pct']
            with (d/'diagnostics.csv').open() as f:
                diag=list(csv.DictReader(f))
            row['sampled_mass_drift_pct']=100*float(diag[-1]['mass_drift'])
            row['initial_reference_energy']=target
            row['initial_energy_offset_pct']=100*(native/target-1)
            row['final_energy_offset_pct']=100*(native*(1+row['drift_pct']/100)/target-1)
            for code,b in refs.items():
                errors=[v.errors(x,y) for x,y in zip(a,b,strict=True)]
                for key in errors[0]:
                    row[f'{code}_mean_{key}']=np.mean([e[key] for e in errors[1:]])
                row[f'{code}_final_momentum_error']=np.mean(np.linalg.norm(a[-1][...,1:4]-b[-1][...,1:4],axis=-1))
            results.append(row)
            print(n,label,row['passes'],*(round(row[k],6) for k in ['closed_e','closed_rho','u0','u_final','drift_pct','athenak_mean_density_L1','athenak_mean_magnetic_L1']))
    if results:
        with (root/f'docs/mhdale-toth-{campaign}.csv').open('w') as f:
            writer=csv.DictWriter(f,fieldnames=list(results[0]))
            writer.writeheader()
            writer.writerows(results)

if __name__=='__main__':main()
