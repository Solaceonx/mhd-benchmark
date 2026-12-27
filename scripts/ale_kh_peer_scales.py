"""Compare 128² KH magnetic errors after averaging over all periodic block origins."""
import csv
import numpy as np
from ale_kh_filter import offsets
from ale_kh_peers import paths, v, kh, reference, ref


def study():
    other = kh.RESULTS/'ramses-ref4096/kh_uniform-ramses-best-reference-N4096-s42/data/ramses_reference_r1'
    for name, folder in [('athenak', ref), ('ramses', other)]:
        target = reference(folder, name)
        for code, preset, d in paths(128):
            meta = v.load(d/'run.toml')
            assert meta['status'] == 'complete' and meta['test'] == 'kh_uniform'
            assert meta['N'] == 128 and meta['code'] == code and meta['seed'] == 42
            frames = meta['frames']
            assert len(frames) == 31 and all(abs(f['time'] - i/10) < 1e-9 for i, f in enumerate(frames))
            states = [v.state(d/f['file'], 128) for f in frames[1:]]
            for k in (1, 2, 4, 8):
                values = np.stack([offsets(a, b, k) for a, b in zip(states, target[1:], strict=True)])
                mean = values.mean(axis=0)
                yield dict(reference=name, code=code, preset=preset, grid=128//k,
                           origins=k*k, low=mean.min(), mean=mean.mean(), high=mean.max(),
                           final_low=values[-1].min(), final=values[-1].mean(), final_high=values[-1].max())


if __name__ == '__main__':
    rows = list(study())
    with (kh.ROOT/'docs/mhdale-kh-peer-scales.csv').open('w') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for r in rows:
        if r['preset'] == 'best' or r['preset'].endswith('-off'):
            print(*list(r.values())[:4], *(round(r[k], 6) for k in ('low', 'high', 'final_low', 'final_high')))
