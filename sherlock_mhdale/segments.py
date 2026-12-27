"""MPI launcher for two fixed MHD-ALE retries. Only committed segments can be reused."""
import hashlib
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def merge(parts, out):
    for part in parts:
        for frame in (part/'output').glob('abel_frame_*'):
            os.link(frame, out/frame.name)  # duplicate frame numbers are fatal
    for name in ('time_step.dat','ale.dat','rho_min.dat','magnetic_audit.csv',
                 'B_divergence_error.dat','helicity.dat'):
        previous = None
        with (out/name).open('wb') as dst:
            for i,part in enumerate(parts):
                with (part/'output'/name).open('rb') as src:
                    if i and name in ('rho_min.dat','B_divergence_error.dat','helicity.dat'):
                        next(src)
                    if i and name == 'magnetic_audit.csv':
                        next(src)
                        next(src)
                        row = next(src)
                        require(b',restored,' in row and
                                row.replace(b',restored,', b',accepted_step,') == previous,
                                f'restore mismatch in {part}')
                    for row in src:
                        dst.write(row)
                        previous = row


def main(cmd):
    original = Path(os.environ['ORIGINAL'])
    old = original/'mhdale_ale_l2_r1'
    ref = shlex.split((old/'command.txt').read_text())
    require(cmd[:3] == ref[:3] and cmd[4:] == ref[4:], 'launch options changed')
    spec = Path(os.environ['ABEL_SPEC'])
    require(spec.read_bytes() == (original/'ic.spec').read_bytes(), 'IC changed')
    for name in ('mesh.mesh','output_times.dat'):
        require(Path(name).read_bytes() == (old/name).read_bytes(), name+' changed')
    root = Path.cwd().parent.parent/'segments'
    root.mkdir(exist_ok=True)
    signature = hashlib.sha256(repr(cmd).encode())
    for p in (Path(cmd[3]), spec, Path('mesh.mesh'), Path('output_times.dat')):
        signature.update(p.read_bytes())
    key = signature.hexdigest()
    ranks = int(cmd[2])
    final = 'abel_frame_%03d.bin' % len(Path('output_times.dat').read_text().splitlines())
    parts = []
    step = 0
    while True:
        # Exercise the production restore early on the boosted KH retry.
        stop = 10 if step == 0 and 'problem kh_boosted' in spec.read_text().splitlines() else step+5000
        part = root/f'from-{step:09d}'
        if not part.exists():
            tmp = Path(tempfile.mkdtemp(dir=root, prefix='attempt-'))
            for name in ('mesh.mesh','output_times.dat'):
                (tmp/name).symlink_to(Path(name).resolve())
            (tmp/'output').mkdir()
            save = tmp/'save'
            save.mkdir()
            env = dict(os.environ, ABEL_SAVE=str(save), ABEL_STOP_AFTER=str(stop))
            if parts:
                env['ABEL_RESTORE'] = str(parts[-1]/'save')
            print('Starting segment', step, tmp, flush=True)
            with (tmp/'solver.log').open('wb') as log:
                subprocess.run(cmd, cwd=tmp, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
            require((save/'complete').is_file() or (tmp/'output'/final).is_file(), 'early stop')
            (tmp/'signature').write_text(key)
            tmp.rename(part)
        require((part/'signature').read_text() == key, 'checkpoint inputs changed')
        parts.append(part)
        with (part/'solver.log').open('rb') as log:
            shutil.copyfileobj(log, sys.stdout.buffer)
        sys.stdout.flush()
        marker = part/'save/complete'
        if not marker.exists():
            require((part/'output'/final).is_file(), 'missing final output')
            break
        following = int(marker.read_text().split()[0])
        require(following >= stop and all((part/'save'/f'rank.{i}').stat().st_size
                for i in range(ranks)), 'invalid checkpoint')
        step = following
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as temp:
        staged = Path(temp)/'output'
        staged.mkdir()
        merge(parts, staged)
        staged.replace('output')


if __name__ == '__main__':
    main(sys.argv[1:])
