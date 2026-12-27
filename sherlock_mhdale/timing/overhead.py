"""Paired diagnostic overhead with identical native states at every output."""
import csv
import hashlib
import json
import os
from pathlib import Path
import shlex
import statistics
import subprocess
import sys
import time

# Four orders balance position in block and the preceding configuration.
ORDERS = ('ABDC','BCAD','CDBA','DACB')
# A is the suite default. B changes only the native energy audit,
# C changes only diagnostic frequency. All save every scheduled frame.
FLAGS = {'A':('-ma',1),'B':('-no-ma',1),'C':('-ma',10),'D':('-no-ma',10)}
SPECS = {64:'c05ce57cf7e53137c9f08cc450f8bd95536c5c930f195ae3c1bfca3ffe9560f5',
         128:'c7041d9113f576b585f03978959a4a655b8896e5cadbd8dc7868fa7152abd2f2'}

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def bench(n,exe):
    here=Path.cwd()
    if digest(Path(os.environ['ABEL_SPEC']))!=SPECS[n]:raise ValueError('unexpected IC')
    if digest(exe)!='4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c':
        raise ValueError('unexpected binary')
    opts=shlex.split(os.environ['MHDALE_ORDERS']+' '+os.environ['MHDALE_PERIODIC_ALE'])
    (here/'times.dat').write_text(''.join(f'{i/100}\n' for i in range(1,16)))
    ref=None
    rows=[]
    for block,order in enumerate(ORDERS):
        for position,key in enumerate(order):
            audit,interval=FLAGS[key]
            flags=opts.copy()
            flags[flags.index('-ma')]=audit
            d=here/f'{block}-{key}'
            out=d/'output'
            out.mkdir(parents=True)
            cmd=['srun','-n','8',str(exe),'-p','100','-dim','2','-m',str(here/'mesh.mesh'),'-rs','0',
                 *flags,'-di',str(interval),'-tf','0.15','-ptf',str(here/'times.dat'),'-od','output']
            (d/'command.txt').write_text(shlex.join(cmd))
            with (d/'log').open('w') as f:
                start=time.perf_counter()
                subprocess.run(cmd,cwd=d,stdout=f,stderr=subprocess.STDOUT,check=True)
                elapsed=time.perf_counter()-start
            frames=[out/f'abel_frame_{i:03d}.bin' for i in range(16)]
            if any(p.stat().st_size!=n*n*9*8 for p in frames):raise ValueError('incomplete output')
            stamp=dict(x.split(None,1) for x in frames[-1].with_suffix('.txt').read_text().splitlines() if x.strip())
            if abs(float(stamp['time'])-.15)>1e-10:raise ValueError('wrong endpoint')
            fingerprints=[digest(p) for p in frames+[out/'time_step.dat',out/'ale.dat']]
            (d/'hashes.json').write_text(json.dumps(fingerprints))
            if ref is None:ref=fingerprints
            if (out/'magnetic_audit.csv').exists()!=(audit=='-ma'):raise ValueError('wrong audit state')
            diagnostics=len((out/'B_divergence_error.dat').read_text().splitlines())
            rows.append(dict(N=n,block=block,position=position,case=key,seconds=elapsed,
                             diagnostics=diagnostics,identical=int(fingerprints==ref)))
            with (here/'times.csv').open('w') as f:
                writer=csv.DictWriter(f,fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
            print(rows[-1],flush=True)
    summarize(rows)

def summarize(rows):
    if len(rows)!=16 or not all(int(r['identical']) for r in rows):raise ValueError('incomplete or changed output')
    for order in ORDERS:
        assert sorted(order)==sorted(FLAGS)
    if min(int(r['diagnostics']) for r in rows if r['case'] in 'AB')<=max(int(r['diagnostics']) for r in rows if r['case'] in 'CD'):
        raise ValueError('diagnostic frequency did not change')
    times={(int(r['block']),r['case']):float(r['seconds']) for r in rows}
    for k in FLAGS:
        ratios=[times[b,'A']/times[b,k] for b in range(4)]
        print(k,'median paired speedup',statistics.median(ratios),'range',min(ratios),max(ratios))

if __name__=='__main__':
    if sys.argv[1]=='summarize':
        with open(sys.argv[2]) as f:summarize(list(csv.DictReader(f)))
    else:bench(int(sys.argv[1]),Path(sys.argv[2]))
