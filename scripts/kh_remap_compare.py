"""Compare native KH energy transfers at common output times, including live runs."""
from pathlib import Path
import csv
import math
import tomllib

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT/'newcodes_results'
BASE = RESULTS/'mhd-results-mhdale-l2full/kh_uniform-mhdale-ale_l2-run-N128-s42/data'
SCREEN = RESULTS/'ale-remap-screen'
CHANGES = {'control': ('',''), 'interval20': ('-fsri 10','-fsri 20'),
           'local_density': ('-bpt 1','-bpt 2'), 'distortion': ('-fsr -fsri 10','-no-fsr -mr 1.25'),
           'transfer_cfl': ('-rma 1','-rma 1 -rcfl 0.2')}


def measure(label, directory):
    base = tomllib.loads((BASE/'environment.toml').read_text())
    env = tomllib.loads((directory/'environment.toml').read_text())
    for key in ('actual_N','actual_seed','spec_sha256','executable_sha256','launcher','variant'):
        if env[key]!=base[key]:
            raise ValueError(f'{label}: mismatched {key}')
    options = base['settings']['options'].replace(*CHANGES[label])
    d = directory/'mhdale_ale_l2_r1'
    if (env['settings']['options']!=options or env['settings']['env']!='ABEL_IC=l2'
            or ' '+options+' ' not in (d/'command.txt').read_text()):
        raise ValueError(f'{label}: unexpected command or settings')
    remaps = steps = 0
    jump_e = jump_b = abs_b = mean_err = 0.
    pending = None
    last = -1
    data = {}
    with (d/'output/magnetic_audit.csv').open() as f:
        reader = csv.reader(f)
        assert next(reader)==['time','phase','magnetic_energy','total_energy','mean_Bx','mean_By','mean_Bz']
        for row in reader:
            if len(row)!=7:
                raise ValueError('Truncated audit row, retrieve a fresh copy')
            phase = row[1]
            t,b,e,bx,by,bz = map(float,row[:1]+row[2:])
            assert all(map(math.isfinite,(t,b,e,bx,by,bz))) and t>=last and b>0 and e>0
            last=t
            mean_err=max(mean_err, math.dist((bx,by,bz),(.01,0,0)))
            if phase=='initial':
                assert t==0 and not data
                b0,e0=b,e
            elif phase=='pre_remap':
                assert pending is None
                pending=t,b,e
                continue
            elif phase=='post_remap':
                assert pending and t==pending[0]
                remaps+=1
                jump_b+=b-pending[1]
                abs_b+=abs(b-pending[1])
                jump_e+=e-pending[2]
                pending=None
                continue
            else:
                assert phase=='accepted_step' and pending is None
                steps+=1
            i=round(t*10)
            if abs(t-i/10)<1e-10:
                data[i]=dict(case=label,time=i/10,steps=steps,remaps=remaps,
                    amplification=b/b0,magnetic_jump_sum=jump_b,absolute_magnetic_jumps=abs_b,
                    magnetic_jump_pct=100*jump_b/b,total_drift_pct=100*(e/e0-1),
                    total_jump_pct=100*jump_e/e0,max_mean_field_error=mean_err)
    return data


def main():
    runs={'control':measure('control',BASE)}
    for name in list(CHANGES)[1:]:
        directory=SCREEN if name=='interval20' else SCREEN/name
        if (directory/'mhdale_ale_l2_r1/output/magnetic_audit.csv').exists():
            runs[name]=measure(name,directory)
    with (ROOT/'docs/kh-remap-times.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=runs['control'][0].keys())
        writer.writeheader()
        for name,records in runs.items():
            writer.writerows(records.values())
            if name=='control':continue
            last=max(records.keys() & runs['control'].keys())
            for row in (runs['control'][last],records[last]):
                print(row)
    assert runs['control'][30]['remaps']==924


if __name__=='__main__':
    main()
