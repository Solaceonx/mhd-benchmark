"""Bracket damping with the stock quadratic term and a variable linear coefficient."""
from pathlib import Path
import csv
import os
import shutil
import sys
import native

scales={'adaptive2_on':1.,'quarter':.25,'sixteenth':.0625,'zero':0.}

def prepare():
    native.prepare()
    root=native.here
    for label in scales:
        if label!='adaptive2_on':shutil.copytree(root/'adaptive2_on',root/label)
    p=root/'build/MHD_solver.cpp'
    s=p.read_text()
    key='               visc_coeff += 0.5 * rho * h * sound_speed * vorticity_coeff *'
    assert s.count(key)==1
    p.write_text(s.replace(key,r'''               static const double linear_scale=[](){
                  const char *v=std::getenv("ABEL_LINEAR_SCALE");
                  char *end=nullptr;
                  const double a=v ? std::strtod(v,&end) : -1.;
                  MFEM_VERIFY(v && end!=v && !*end && a>=0. && a<=1.,"invalid linear scale");
                  if(Mpi::Root()) printf("LINEAR_SCALE %.17g\n",a);
                  return a;
               }();
               visc_coeff += linear_scale * 0.5 * rho * h * sound_speed * vorticity_coeff *'''))

def verify(base,archive,label):
    log=(base/label/'data/mhdale_ale_l2_r1/mhdale.log').read_text()
    assert f'LINEAR_SCALE {scales[label]:.17g}\n' in log
    return native.check(base,archive,label,comparison='adaptive2_on')

if __name__=='__main__':
    label=sys.argv[1]
    if label=='prepare':prepare()
    elif label=='scale':print(scales[sys.argv[2]])
    else:
        row=verify(native.here,Path(os.environ['SCRATCH'])/'mhd-ale-waves/slow_wave-128',label)
        print(row)
        with (native.here/'measurements.csv').open('a') as f:
            w=csv.DictWriter(f,fieldnames=list(row))
            if not f.tell():w.writeheader()
            w.writerow(row)
