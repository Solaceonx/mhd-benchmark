"""Reuse the archived wave coefficients after checking the only differences are roundoff."""
import hashlib
import os
from pathlib import Path
import tomllib


def replace_spec(writer):
    def frozen(config_path,n,prefix,seed,state=False,plane=False):
        assert not state and plane and seed==42
        archive=Path(os.environ['ABEL_WAVE_PRIOR'])
        env=tomllib.loads((archive/'environment.toml').read_text())
        assert env['actual_seed']==seed and env['actual_N']==n
        assert (archive/'input.toml').read_bytes()==Path(config_path).read_bytes()
        old=(archive/'ic.spec').read_bytes()
        assert hashlib.sha256(old).hexdigest()==env['spec_sha256']
        writer(config_path,n,prefix,seed,state=state,plane=plane)
        path=Path(str(prefix)+'.spec')
        generated=path.read_bytes()
        for a,b in zip(generated.splitlines(),old.splitlines(),strict=True):
            if a==b:continue
            x,y=a.split(),b.split()
            assert len(x)==len(y)==4 and x[0]==b'wave' and x[:3]==y[:3]
            assert abs(float(x[3])-float(y[3]))<=1e-14
        if generated!=old:
            path.with_suffix('.generated.spec').write_bytes(generated)
            path.write_bytes(old)
        print('Verified archived wave specification',env['spec_sha256'],flush=True)
    return frozen
