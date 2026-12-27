"""Check 128² uniform-field KH validation runs against their earlier builds."""
import hashlib
from ale_validation_progress import kh, v, path, score


def compare(label, old):
    new = path('kh_uniform', 128, label)
    assert score('kh_uniform', 128, label)['status'] == 'ok'
    a, b = [v.load(d/'environment.toml') for d in (old, new)]
    if label=='distortion':
        a['settings']['mesh']=a['settings']['mesh'].replace(
            'mesh quality (maximum Jacobian singular value ratio 1.25)', 'mesh distortion (ratio 1.25)')
    for key in ('actual_N', 'actual_seed', 'geometry', 'launcher', 'variant', 'settings'):
        assert a[key] == b[key], key
    assert a['launcher'] == 'srun -n 8'
    assert a['spec_sha256'] == hashlib.sha256((kh.BASE/'ic.spec').read_bytes()).hexdigest()
    assert a['executable_sha256'] == '4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c'
    assert b['executable_sha256'] == v.BINARY
    p, q = [d/'mhdale_ale_l2_r1' for d in (old, new)]
    x, y = [v.load(d/'run.toml') for d in (p, q)]
    for key in ('steps', 'repeated_steps', 'remaps', 'time_reached'):
        assert x[key] == y[key], key
    assert len(x['frames']) == len(y['frames']) == 31
    digest = hashlib.sha256()
    for i, (f, g) in enumerate(zip(x['frames'], y['frames'], strict=True)):
        assert abs(f['time']-i/10) < 1e-10
        assert (f['time'], f['steps']) == (g['time'], g['steps'])
        raw = (p/f['file']).read_bytes()
        assert len(raw) == 128*128*9*4 and raw == (q/g['file']).read_bytes(), i
        digest.update(raw)
    for name in ('output/magnetic_audit.csv', 'diagnostics.csv'):
        assert (p/name).read_bytes() == (q/name).read_bytes(), name
    print(label, x['steps'], x['remaps'], digest.hexdigest())


if __name__ == '__main__':
    for label, old in [('control', kh.BASE), ('distortion', kh.SCREEN/'distortion'), ('interval20', kh.SCREEN)]:
        if (path('kh_uniform', 128, label)/'mhdale_ale_l2_r1/run.toml').is_file():
            compare(label, old)
