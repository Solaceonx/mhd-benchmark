"""Apply predeclared promotion rules to completed 64 and 128 tests."""
from pathlib import Path
import json,sys,tomllib,statistics
def record(root,tag,t,name,n):
    d=root/tag/f'{t}-{name}-run-N{n}-s42'
    checks=json.loads((d/'check.json').read_text())
    f,=(d/'data').glob('*_r1/run.toml')
    m=tomllib.loads(f.read_text())
    assert m['status']=='complete' and m['postprocessed'] and m['N']==n and m['test']==t and checks['tag']==tag
    return checks,m
def promote_wave(root,t,fine=None):
    for n in (64,128):
        (a,am),(b,bm)=[record(fine if n==128 and fine else root,k,t,'gizmo-mfm',n) for k in ('stock','keepvz')]
        assert [f['time'] for f in am['frames']]==[f['time'] for f in bm['frames']] or all(abs(x['time']-y['time'])<1e-6 for x,y in zip(am['frames'],bm['frames'],strict=True))
        if not b.get('positive_pressure',True) or abs(b['drift'])>.01 or abs(b['first_vz']/b['ic_vz']-1)>.05:return False
        for k in ('momentum','magnetic'):
            def mean(m):return statistics.mean(f['errors'][k+'_relative_L1'] for f in m['frames'][1:])
            if mean(bm)>=.5*mean(am):return False
    return True
if __name__=='__main__':
    for t in ['alfven','alfven_oblique']:
        if promote_wave(Path(sys.argv[1]),t,Path(sys.argv[2]) if len(sys.argv)>2 else None):print(t)
