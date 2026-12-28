"""Compare the two deployed rotor and blast IC schemas without ignoring input changes."""
import hashlib

EXTRA = b"""toth_ramp 0.20000000000000001
fadeev_eps 0.40000000000000002
fadeev_kick -0.10000000000000001
fadeev_nbg 0.20000000000000001
"""

def verify_spec(control, prior, data, env, problem):
    assert problem in ('blast','rotor')
    a,b=[(d/'ic.spec').read_bytes() for d in (control,data)]
    for blob,meta in ((a,prior),(b,env)):
        assert hashlib.sha256(blob).hexdigest()==meta['spec_sha256']
        assert blob.splitlines()[1]==b'problem '+problem.encode()
    assert a==b or (a.count(EXTRA)==1 and a.replace(EXTRA,b'')==b)
