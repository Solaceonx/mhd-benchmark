"""Recompute the final thermal and shock checks using existing Sherlock outputs."""
from pathlib import Path
import sys,csv,tomllib,math
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'newcodes_results'
sys.path[:0]=[str(ROOT/'sherlock_mhdale'/d) for d in ('thermal','toth','')]
import balanced, rotor_edges, rotor_fine
from toth import fine

def prepare_reference(test,n):
    d=ROOT/f'sweep_results/{test}-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
    m=tomllib.loads((d/'run.toml').read_text())
    assert m['status']=='complete' and m['N']==4096 and m['test']==test and m['seed']==42
    assert abs(m['frames'][-1]['time']-balanced.v.TESTS[test])<1e-9
    bits=(d/m['frames'][-1]['restricted'][str(n)]).read_bytes()
    assert len(bits)==n*n*36
    target=DATA/f'mhd-ale-validation/{test}-{n}.bin'
    if not target.exists():target.write_bytes(bits)
    assert target.read_bytes()==bits

def check(campaign):
    root=DATA/('mhd-ale-'+campaign)
    if campaign.endswith('-resume'):
        # The resumed jobs reused one completed directory by symlink.
        original=DATA/('mhd-ale-'+campaign.removesuffix('-resume'))
        assert (original/'built.sha256').read_text().split()[0]==(root/'built.sha256').read_text().split()[0]
        mode=0 if campaign=='balanced-resume' else 2
        old=original/f'N64/mode-{mode}'
        assert old.is_dir()
        new=root/f'N64/mode-{mode}'
        if not new.exists():new.symlink_to(old,target_is_directory=True)
        assert new.samefile(old)
    if campaign=='balanced-resume':
        for n in (64,128):
            prepare_reference('blast_2d_b50',n)
            for mode in (0,1,2):yield balanced.scan(root,n,mode)
    elif campaign=='rotor-edges-resume':
        for n in (64,128,256):
            prepare_reference('rotor',n)
            result=rotor_edges.check(root,n,2)
            yield result
            if not result['passes']:yield rotor_edges.check(root,n,1)
    elif campaign=='rotor-fine':
        prepare_reference('rotor',256)
        for bound in (1,3):yield rotor_fine.check(root,bound)
    elif campaign=='toth-fine':
        for order in (1,0):
            for schedule in ('control','distortion'):yield fine.verify(root,order,schedule)
    else:raise ValueError(campaign)

def main(campaign):
    results=list(check(campaign))
    for r in results:
        assert all(math.isfinite(r[k]) for k in ('seconds','drift_pct','divB','pmin','rhomin'))
        print(campaign,*(r[k] for k in ('N','mode','bound','order','schedule','passes','drift_pct','magnetic_L1','closed_e','edge_e','edge_min_e') if k in r))
    with (ROOT/f'docs/mhdale-{campaign}.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(results[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(results)

if __name__=='__main__':
    for arg in sys.argv[1:]:main(arg)
