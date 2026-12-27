"""Partition native MHD-ALE energy changes at equal-time remap boundaries."""
import csv
import math
from pathlib import Path
import tomllib

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'newcodes_results'
OUTPUT = ROOT / 'docs' / 'mhdale-remap-budget.csv'


def budget(path, meta):
    with path.open() as stream:
        rows = list(csv.reader(stream))
    header = rows.pop(0)
    assert header == 'time,phase,magnetic_energy,total_energy,mean_Bx,mean_By,mean_Bz'.split(',')
    t, phase, eb, et, bx, by, bz = zip(*rows)
    t, eb, et, bx, by, bz = [list(map(float, col)) for col in (t, eb, et, bx, by, bz)]
    assert all(math.isfinite(x) for col in (t, eb, et, bx, by, bz) for x in col)
    assert phase[0] == 'initial' and t[0] == 0 and phase[-1] == 'accepted_step'
    assert math.isclose(t[-1], meta['t_end_requested'], abs_tol=1e-12)
    assert phase.count('accepted_step') == meta['steps']
    assert all(a <= b for a, b in zip(t,t[1:]))
    pairs = [i for i, p in enumerate(phase) if p == 'post_remap']
    assert len(pairs) == phase.count('pre_remap') == meta['remaps']
    assert all(phase[i-1] == 'pre_remap' and t[i-1] == t[i] for i in pairs)
    out = dict(test=meta['test'], N=meta['N'], seed=meta['seed'], time=t[-1], remaps=len(pairs))
    for key, values in [('E', et), ('B', eb)]:
        jumps = [values[i] - values[i-1] for i in pairs]
        delta = values[-1] - values[0]
        remap = math.fsum(jumps)
        residual = math.fsum(values[i]-values[i-1] for i in range(1,len(t)) if phase[i] != 'post_remap')
        assert math.isclose(delta, residual+remap, abs_tol=1e-12*max(values))
        for name, x in [('start',values[0]),('end',values[-1]),('remap',remap),
                        ('other',residual),('abs_remap',math.fsum(map(abs,jumps)))]:
            out[key+'_'+name] = x
    out['mean_B_max_abs_jump'] = max((math.dist([v[i] for v in (bx,by,bz)],
                                                [v[i-1] for v in (bx,by,bz)]) for i in pairs),default=0)
    with (path.parents[1]/'diagnostics.csv').open() as stream:
        frames = list(csv.DictReader(stream))
    assert math.isclose(float(frames[-1]['time']),t[-1],abs_tol=1e-12)
    out['sampled_E_fractional_change'] = float(frames[-1]['energy'])/float(frames[0]['energy'])-1
    out['sampled_B_end'] = float(frames[-1]['magnetic'])
    out['sampled_min_pressure'] = min(float(f['pressure_min']) for f in frames)
    out['audit'] = str(path.relative_to(ROOT))
    return out


def main():
    records = []
    for folder in ('mhd-results-mhdale-l2full','mhd-results-fadeev','instability-sherlock','kh-comparison/mhd-ale-kh256-22dec'):
        for path in sorted((DATA/folder).glob('*/data/mhdale_ale_l2_r1/output/magnetic_audit.csv')):
            record = path.parents[1]/'run.toml'
            if not record.exists():
                print('No run record:', path.parents[3].name)
                continue
            meta = tomllib.loads(record.read_text())
            if meta['status'] != 'complete':
                print('Incomplete:', path.parents[3].name)
                continue
            if folder == 'instability-sherlock' and meta['test'] == 'kh_uniform':
                continue  # duplicate of the full suite
            try:
                records.append(budget(path,meta))
            except AssertionError:
                print('Check failed:',path)
                raise
    records.sort(key=lambda r: (r['test'],r['N']))
    assert len(set((r['test'],r['N'],r['seed']) for r in records)) == len(records)
    with OUTPUT.open('w') as stream:
        writer = csv.DictWriter(stream,fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    print(len(records),'complete runs,',sum(r['remaps'] for r in records),'remaps')


if __name__ == '__main__':
    main()
