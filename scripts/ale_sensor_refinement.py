"""Matched 128² shear-sensor comparisons on smooth KH and compressive Orszag–Tang."""
import csv
import json
import sys
import numpy as np
from ale_ot_history import references, frames, errors, kh, v
from ale_kh_references import ref, reference, modes
from ale_admissibility import inspect
sys.path.insert(0,str(kh.ROOT/'sherlock_mhdale/shear'))
import refine

archive=kh.RESULTS/'mhd-results-mhdale-l2full'
source=kh.ROOT/'sherlock_mhdale/shear/archive.json'
refine.here=kh.RESULTS/'mhd-ale-sensor128'

def candidates(test):
    frozen=json.loads(source.read_text())[test]
    assert refine.archive(archive,test)==frozen
    data=archive/v.folder(test,128)
    checks,_=v.inspect(data,test,128)
    native=inspect(data/'mhdale_ale_l2_r1')
    assert not native['first_phase'] and not native['sampled_bad']
    yield 'archive',data,dict(**checks,**v.budget(data,v.TESTS[test]),valid=True)
    for floor in ('1','0.1','0'):
        folder=refine.here/test
        report=folder/f'floor-{floor}.csv'
        if not report.exists():continue
        assert (refine.here/'archive.json').read_bytes()==source.read_bytes()
        assert (folder/'floor-1.csv').is_file()
        stats=refine.check(test,floor)
        with report.open() as f:row,=csv.DictReader(f)
        for k,x in stats.items():
            if isinstance(x,(str,bool)):assert row[k]==str(x)
            else:np.testing.assert_allclose(float(row[k]),x,rtol=1e-9,atol=1e-12)
        yield floor,folder/f'floor-{floor}'/v.folder(test,128),stats

def measure(test,refs):
    for floor,data,stats in candidates(test):
        d=data/'mhdale_ale_l2_r1'
        m=v.load(d/'run.toml')
        a=[v.state(d/r['file'],128) for r in m['frames']]
        with (d/'output/magnetic_audit.csv').open() as f:
            means=np.array([[float(r[k]) for k in ('mean_Bx','mean_By','mean_Bz')] for r in csv.DictReader(f)])
        flux=np.linalg.norm(means-means[0],axis=1).max()
        for code,b in refs.items():
            vals=[errors(x,y) for x,y in zip(a,b,strict=True)]
            row=dict(test=test,floor=floor,reference=code,valid=bool(stats['valid'] and flux<1e-10),
                     mean_flux_error=flux,steps=m['steps'],**{k:stats[k] for k in
                     ('seconds','remaps','pmin','rhomin','divB','drift_pct','energy_jump_pct','missing')})
            row['growth_t1']=''
            if test=='kh_uniform':
                row['growth_t1']=(modes(a[10])[0]/modes(a[0])[0])/(modes(b[10])[0]/modes(b[0])[0])
            for key in vals[0]:
                series=np.array([r[key] for r in vals])
                # Keep the same conventions used in each earlier analysis.
                if test=='kh_uniform':avg=series[1:].mean()
                else:avg=((series[:-1]+series[1:])/2).mean()
                row['mean_'+key]=avg
                row['last_'+key]=series[-1]
            yield row

if __name__=='__main__':
    other=kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
    rows=list(measure('kh_uniform',{'AthenaK':reference(ref,'athenak'),'RAMSES':reference(other,'ramses')}))
    rows.extend(measure('orszag_tang',{k:frames(d,128) for k,d in references.items()}))
    with (kh.ROOT/'docs/mhdale-sensor-refinement.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
