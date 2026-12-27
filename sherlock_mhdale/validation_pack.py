"""Build a fresh upload directory from the suite's archived AthenaK restrictions."""
import hashlib
from pathlib import Path
import shutil
import sys
import tomllib
from validation import TESTS,CASES
here=Path(__file__).resolve().parent
out=Path(sys.argv[1])
out.mkdir()
assert len(CASES)==len(set(CASES))==53
for name in ['validation.py','validation_stage.sbatch','validation.sbatch','validation_submit.sh','../scripts/kh_remap_compare.py']:
    shutil.copy(here/name,out)
for test,end in TESTS.items():
    if test=='kh_boosted':continue
    root=here.parent/f'sweep_results/{test}-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
    run=tomllib.loads((root/'run.toml').read_text())
    last=run['frames'][-1]
    assert abs(last['time']-end)<1e-9
    for n in (64,128,256):
        path=root/last['restricted'][str(n)]
        assert path.stat().st_size==n*n*9*4
        shutil.copy(path,out/f'{test}-{n}.bin')
files=sorted(out.iterdir())
(out/'manifest.sha256').write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n' for p in files))
