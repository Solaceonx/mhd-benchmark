"""Audit the counterbalanced timing blocks and compute paired diagnostic savings."""
import csv
import json
import shlex
import statistics
import sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'sherlock_mhdale/timing'))
from overhead import FLAGS,ORDERS,summarize


def study(n):
    here=root/f'newcodes_results/mhd-ale-overhead/N{n}'
    with (here/'times.csv').open() as f:
        rows=list(csv.DictReader(f))
    if len(rows)<16:
        print(n,len(rows),'of 16 measured')
        return
    summarize(rows)
    for i,r in enumerate(rows):
        b,p=divmod(i,4)
        k=ORDERS[b][p]
        assert (r['case'],int(r['block']),int(r['position']),int(r['N']))==(k,b,p,n)
        d=here/f'{b}-{k}'
        cmd=shlex.split((d/'command.txt').read_text())
        assert cmd[:3]==['srun','-n','8']
        audit,di=FLAGS[k]
        assert audit in cmd and cmd[cmd.index('-di')+1]==str(di)
        hashes=json.loads((d/'hashes.json').read_text())
        assert len(hashes)==18 and all(len(x)==64 for x in hashes)
        if not i:ref=hashes
        assert hashes==ref
    for a,b in [('A','B'),('C','D'),('A','C'),('B','D'),('A','D')]:
        pairs=[]
        for i in range(4):
            times={r['case']:float(r['seconds']) for r in rows[i*4:i*4+4]}
            pairs.append(100*(1-times[b]/times[a]))
        yield dict(N=n,before=a,after=b,median_saved_pct=statistics.median(pairs),
                   min_saved_pct=min(pairs),max_saved_pct=max(pairs),faster=sum(x>0 for x in pairs))


if __name__=='__main__':
    results=[r for n in (64,128) for r in study(n)]
    with (root/'docs/mhdale-overhead.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(results[0]))
        w.writeheader()
        w.writerows(results)
