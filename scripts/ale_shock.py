"""Evaluate archived shocks and optionally package the two-reference-grid pilot."""
import csv
import hashlib
import json
from pathlib import Path
import shutil
import sys
root=Path(__file__).resolve().parents[1]
folder=root/'sherlock_mhdale/shock'
sys.path[:0]=[str(folder),str(folder.parent)]
from compare import v,times,score,binary
from projection import audit

def main(dest=None):
    for mode in ('stock','projected'):print(mode,audit(mode))
    specs={}
    rows=[]
    if dest:
        dest.mkdir()
        for src in [*folder.glob('*.py'),folder/'shock.sbatch',folder.parent/'validation.py',
                    *(root/'scripts'/f for f in ('kh_remap_compare.py','ale_admissibility.py','mhdale_remap_budget.py'))]:
            shutil.copy(src,dest)
    for test,end in times.items():
        ref=root/f'sweep_results/{test}-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
        m=v.load(ref/'run.toml')
        last=m['frames'][-1]
        assert m['status']=='complete' and m['N']==4096 and abs(last['time']-end)<1e-10
        for n in (32,64,128,256,512):
            data=root/'newcodes_results/mhd-results-mhdale-l2full'/v.folder(test,n)
            env=v.load(data/'environment.toml')
            assert env['executable_sha256']==binary
            b=ref/last['restricted'][str(n)]
            row=score(data,test,n,'original',v.state(b,n))
            rows.append(row)
            if dest and n in (64,128):
                specs[f'{test}-{n}']=env['spec_sha256']
                shutil.copy(b,dest/f'{test}-{n}.bin')
    if dest:
        (dest/'spec.json').write_text(json.dumps(specs,indent=2))
        files=sorted(dest.iterdir())
        (dest/'inputs.sha256').write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n' for p in files))
    with (root/'docs/mhdale-shock.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:print(r['test'],r['N'],*(round(float(r[k]),6) for k in ('density_L1','magnetic_L1','peak_Bn','reference_peak_Bn','scatter_rho')))

if __name__=='__main__':main(Path(sys.argv[1]) if len(sys.argv)>1 else None)
