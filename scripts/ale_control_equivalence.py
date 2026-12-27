"""Check equivalence of the mode-0 private build and the stock validation job."""
from ale_validation_progress import kh,v,path
import hashlib

def verify():
    root=kh.RESULTS/'mhd-ale-cons-kh'
    a=root/'mode-0'/v.folder('kh_uniform',64)
    b=path('kh_uniform',64,'control')
    x,y=[v.load(d/'environment.toml') for d in (a,b)]
    assert x['executable_sha256']==(root/'built.sha256').read_text().split()[0]
    assert y['spec_sha256']==v.verify(b,'control')
    specs=[]
    for d,env in ((a,x),(b,y)):
        raw=(d/'ic.spec').read_bytes()
        assert hashlib.sha256(raw).hexdigest()==env['spec_sha256']
        specs.append(raw.splitlines())
    extra={b'toth_ramp',b'fadeev_eps',b'fadeev_kick',b'fadeev_nbg'}
    assert len(specs[1])==len(specs[0])+len(extra)
    assert {l.split()[0] for l in specs[1] if l not in specs[0]}==extra
    assert [l for l in specs[1] if l.split()[0] not in extra]==specs[0]
    for k in ('actual_N','actual_seed','geometry','launcher','variant','settings'):
        assert x[k]==y[k],k
    for data in (a,b):
        v.inspect(data,'kh_uniform',64)
        v.budget(data,3.)
    da,db=(d/'mhdale_ale_l2_r1' for d in (a,b))
    m,n=[v.load(d/'run.toml') for d in (da,db)]
    for k in ('steps','repeated_steps','remaps','time_reached'):
        assert m[k]==n[k],k
    assert len(m['frames'])==len(n['frames'])==31
    digest=hashlib.sha256()
    for p,q in zip(m['frames'],n['frames']):
        assert (p['time'],p['steps'])==(q['time'],q['steps'])
        raw=(da/p['file']).read_bytes()
        assert len(raw)==64*64*9*4 and raw==(db/q['file']).read_bytes(),p['file']
        digest.update(raw)
    print('31 sampled frames SHA256',digest.hexdigest())
    for name in ('output/magnetic_audit.csv','diagnostics.csv'):
        raw=(da/name).read_bytes()
        assert raw==(db/name).read_bytes(),name
        print(name,len(raw.splitlines())-1,hashlib.sha256(raw).hexdigest())
    print(m['steps'],m['repeated_steps'],m['remaps'])

if __name__=='__main__':verify()
