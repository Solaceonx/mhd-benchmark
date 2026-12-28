"""Matched stock MHD-ALE wave settings. Keep shock trials separate."""
from pathlib import Path
import sys
import csv
from measure import evaluate,period,v,binary
here=Path(__file__).resolve().parent
cases=['fixed2_on','fixed2_off','adaptive2_on','adaptive2_off','adaptive4_on','adaptive4_off']

def prepare(src,base):
    for label in cases:
        out=base/label
        out.mkdir()
        opts=(src/'options.sh').read_text()
        code=(src/'mhdale_run.py').read_text()
        if label.startswith('adaptive'):
            assert opts.count('-fsr -fsri 10 ')==1
            opts=opts.replace('-fsr -fsri 10 ','-no-fsr -mr 1.25 ')
            code=code.replace('every 10 steps','on distortion (ratio 1.25)')
        if label.endswith('_off'):
            code=code.replace('viscosity="artificial, on"','viscosity="off"')
        assert code.count('env="ABEL_IC=l2')==2
        code=code.replace('env="ABEL_IC=l2','env="ABEL_IC=l2 ABEL_VISC='+str(int(label.endswith('_on'))))
        if (here/'freeze.py').exists():
            (out/'freeze.py').write_bytes((here/'freeze.py').read_bytes())
            key='X.RUNNERS["mhdale"] = run_mhdale'
            assert code.count(key)==1
            code=code.replace(key,key+'\nfrom freeze import replace_spec\nX.write_spec=replace_spec(X.write_spec)')
        (out/'mhdale_run.py').write_text(code)
        (out/'options.sh').write_text(opts)
        (out/'make_mesh.py').write_bytes((src/'make_mesh.py').read_bytes())

def verify(base,test,n,label,prior):
    assert label in cases and test in period and n in (64,128,256)
    if n==256:assert test=='fast_wave' and label.startswith('adaptive')
    data=base/label/'data'
    env=v.load(data/'environment.toml')
    prev=v.load(prior/'environment.toml')
    assert prev['executable_sha256']==env['executable_sha256']==binary
    assert env['spec_sha256']==prev['spec_sha256'] and env['launcher']=='srun -n 8'
    visc=int(label.endswith('_on'))
    high='4_' in label
    variant='ale_l2_q4' if high else 'ale_l2'
    d=data/f'mhdale_{variant}_r1'
    cmd=(d/'command.txt').read_text()
    opts=prev['settings']['options']
    if high:opts=opts.replace('-ok 2 -ot 1 -or 1 -oa 3','-ok 4 -ot 3 -or 3 -oa 5')
    if label.startswith('adaptive'):opts=opts.replace('-fsr -fsri 10 ','-no-fsr -mr 1.25 ')
    assert env['settings']['options']==opts and ' '+opts+' ' in cmd
    assert env['settings']['env']==f'ABEL_IC=l2 ABEL_VISC={visc}'+(' ABEL_ELEM_CELLS=4 ABEL_IC_ORDER=3' if high else '')
    assert f'viscosity {visc}, initial state limited L2' in (d/'mhdale.log').read_text()
    stats,frames=evaluate(data,test,n,label,variant)
    old=prior/'mhdale_ale_l2_r1'
    for i in range(0,11,2 if n==256 else 1):
        ref=f'ref_{i:03d}.bin'
        assert (d/ref).read_bytes()==(old/ref).read_bytes()
        if label=='fixed2_on' and n==128:
            file=f'state_{i:03d}.bin'
            assert (d/file).read_bytes()==(old/file).read_bytes()
    first=base/('adaptive4_on' if high else ('adaptive2_on' if n==256 else 'fixed2_on'))/'data'/d.name/'state_000.bin'
    assert first.read_bytes()==(d/'state_000.bin').read_bytes()
    assert stats['valid']
    return stats,frames

if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare(Path(sys.argv[2]),Path(sys.argv[3]))
    else:
        base,test,n,label,prior=sys.argv[1:]
        stats,_=verify(Path(base),test,int(n),label,Path(prior))
        print(stats)
        with (Path(base)/'wave.csv').open('a') as f:
            w=csv.DictWriter(f,fieldnames=list(stats))
            if not f.tell():w.writeheader()
            w.writerow(stats)
