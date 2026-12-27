"""Separate magnetic degree from quadrature at fixed velocity and element count."""
from pathlib import Path
import sys
import csv
import re
import numpy as np

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'mhd-ale-loop'))
import loop
from ale_loop_translation import measure
study=loop.study
v=study.v
original=study.ROOT
study.ROOT=here
n=64
options=study.change


def configure(p,q):
    assert (p,q) in ((5,12),(6,13),(7,17),(8,19),(10,23),(8,23))
    def change(s,mode,degree):
        assert p==degree
        return options(s,mode,degree).replace(f'-oa {p} ',f'-oa {p} -oq {q} ') if q!=7+p else options(s,mode,degree)
    study.change=change
    study.ROOT=here/f'q{q}'
    return (study.LOOP,n,'distortion',p,1)


def verify(c,q):
    p=c[3]
    row=loop.score(c)
    assert row['status']=='ok'
    data=study.paths(c)[-1]
    d=data/'mhdale_ale_l2_r1'
    assert re.findall(r'Order of quadrature:\s+(\d+)',(d/'mhdale.log').read_text())==[str(q)]
    prior=original/'results/distortion-A6-visc1'/v.folder(study.LOOP,n)
    assert v.load(prior/'environment.toml')['spec_sha256']==row['spec']
    if p==6:
        for frame in v.load(d/'run.toml')['frames']:
            assert (d/frame['file']).read_bytes()==(prior/d.name/frame['file']).read_bytes()
    h=list(measure(d,f'A{p}-q{q}'))
    assert len(h)==21
    return dict(**row,quadrature=q,mean_analytic=np.mean([r['analytic_L1'] for r in h[1:]]),
                max_analytic=max(r['analytic_L1'] for r in h[1:]))


if __name__=='__main__':
    p,q=map(int,sys.argv[2:])
    c=configure(p,q)
    if sys.argv[1]=='prepare':study.prepare(c)
    else:
        row=verify(c,q)
        print(row)
        with (here/'higher.csv').open('a') as f:
            w=csv.DictWriter(f,fieldnames=list(row))
            if not f.tell():w.writeheader()
            w.writerow(row)
