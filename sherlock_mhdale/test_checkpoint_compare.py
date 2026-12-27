"""Test the trial checker on split existing records. Does not test solver restarts."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys
import numpy as np

here = Path(__file__).resolve().parent
src = here.parent/'newcodes_results/mhd-results-fadeev/fadeev-mhdale-ale_l2-run-N64-s42/data/mhdale_ale_l2_r1'
with TemporaryDirectory() as tmp:
    root = Path(tmp)
    for folder in ('final_direct','final_resumed'):
        (root/folder).mkdir()
        for name in ['complete']+[f'rank.{i}' for i in range(4)]:
            (root/folder/name).write_bytes(name.encode())
    first, middle, last, base = [root/name/'output' for name in ('first','middle','last','continuous')]
    for d in (first,middle,last,base):
        d.mkdir(parents=True)
    step_times = np.loadtxt(src/'output/time_step.dat')[:,0]
    cuts = (step_times[309],step_times[1409],4.)
    for i in range(17):
        d = (first,middle,last)[np.searchsorted(cuts,i/4)]
        for dest in (d,base):
            (dest/f'abel_frame_{i:03d}.txt').write_bytes((src/f'output/abel_frame_{i:03d}.txt').read_bytes())
            np.fromfile(src/f'state_{i:03d}.bin','<f4').astype('<f8').tofile(dest/f'abel_frame_{i:03d}.bin')
    for filename in ('time_step.dat','ale.dat','rho_min.dat','magnetic_audit.csv'):
        lines = (src/'output'/filename).read_bytes().splitlines(keepends=True)
        header = lines[:int(filename=='magnetic_audit.csv')]
        groups = [[],[],[]]
        for line in lines[len(header):]:
            t = float(line.replace(b',',b' ').split()[0])
            if t>4:break
            groups[np.searchsorted(cuts,t)].append(line)
        (base/filename).write_bytes(b''.join(header+sum(groups,[])))
        for i,d in enumerate((first,middle,last)):
            lead = header.copy()
            if i and filename in ('rho_min.dat','magnetic_audit.csv'):
                lead.append(groups[0][0])
                if header:
                    lead.append(groups[i-1][-1].replace(b',accepted_step,',b',restored,'))
            (d/filename).write_bytes(b''.join(lead+groups[i]))
    def check():
        return subprocess.run([sys.executable,str(here/'checkpoint_compare.py'),tmp],capture_output=True,text=True)
    result=check()
    assert result.returncode==0, result.stderr
    for name in ['abel_frame_016.bin','time_step.dat','magnetic_audit.csv','rho_min.dat','ale.dat']:
        path=last/name
        original=path.read_bytes()
        path.write_bytes(original[:-3])
        assert check().returncode!=0, name
        path.write_bytes(original)
    rank = root/'final_resumed/rank.2'
    rank.write_bytes(b'rank.3')
    assert check().returncode!=0, 'swapped rank data'
    rank.unlink()
    assert check().returncode!=0, 'missing rank data'
    print('Checker accepted the split fixture and rejected seven damaged records')
