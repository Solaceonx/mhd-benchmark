"""Fail unless an interrupted trial reproduces the uninterrupted solution."""
from pathlib import Path
import sys
import filecmp

root = Path(sys.argv[1])
parts = [root/name/'output' for name in ('first','middle','last')]
baseline = root/'continuous/output'
errors = []
for name in ['complete'] + [f'rank.{i}' for i in range(4)]:
    a,b = [root/folder/name for folder in ('final_direct','final_resumed')]
    if not a.is_file() or not b.is_file() or not a.stat().st_size or not filecmp.cmp(a,b,shallow=False):
        errors.append('final native state '+name)
for ext in ('bin','txt'):
    expected = {f'abel_frame_{i:03d}.{ext}' for i in range(17)}
    frames = [p for part in parts for p in part.glob('abel_frame_*.'+ext)]
    if len(frames)!=len(expected) or {p.name for p in frames}!=expected:
        errors.append('output coverage '+ext)
    for p in sorted(frames):
        if (p.stat().st_size==0 or (ext=='bin' and p.stat().st_size!=64*64*9*8)
                or p.read_bytes()!=(baseline/p.name).read_bytes()):
            errors.append(p.name)
        if ext=='txt':
            meta=dict(line.split() for line in p.read_text().splitlines() if line.strip())
            index=int(p.stem[-3:])
            if (int(meta['frame'])!=index or int(meta['n'])!=64 or
                    abs(float(meta['time'])-index/4)>1e-8 or int(meta['cells_empty'])!=0):
                errors.append('invalid metadata '+p.name)
for name in ('time_step.dat','ale.dat','rho_min.dat','magnetic_audit.csv'):
    def lines(folder):
        return (folder/name).read_bytes().splitlines()
    direct = lines(baseline)
    if name=='time_step.dat' and abs(float(direct[-1].split()[0])-4)>1e-8:
        errors.append('baseline ended early')
    joined = []
    for i,part in enumerate(parts):
        rows = lines(part)
        if i and name=='rho_min.dat':
            rows = rows[1:]  # startup diagnostic before restore
        if i and name=='magnetic_audit.csv':
            if b',restored,' not in rows[2] or rows[2].replace(b',restored,',b',accepted_step,')!=joined[-1]:
                errors.append('restored energy '+part.parent.name)
            rows = rows[3:]  # header, startup initial state, restore check
        joined.extend(rows)
    if not direct or joined!=direct:
        errors.append(name)
    print(name,len(joined),len(direct),'exact match',joined==direct)
if errors:
    sys.exit('Different or missing: '+', '.join(errors))
print('PASS: 17 frames, metadata, both restore points, four native histories and all final rank states match exactly.')
