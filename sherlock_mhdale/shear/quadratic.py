"""Private shear sensitivity study. Limit the quadratic viscosity using the existing sensor."""
from pathlib import Path
import hashlib
import sys

def patch(folder,conservative=False):
    path=folder/'MHD_solver.cpp'
    expected=('7a1694b1b33e5fa371e8c769b829add92f2ed0d865f08875b38f89ae05a4e238' if conservative else
              '3a07b448cbaf97ae2a430de74bcc88ce137d5fe97b019823503ecb4a34dfff2d')
    if hashlib.sha256(path.read_bytes()).hexdigest()!=expected:
        raise ValueError('unexpected MHD-ALE solver')
    text=path.read_text()
    anchor='               visc_coeff = 2.0 * rho * h * h * fabs(mu);'
    assert text.count(anchor)==1
    text=text.replace('#include "MHD_solver.hpp"', '#include <cstdlib>\n#include "MHD_solver.hpp"')
    text=text.replace(anchor,anchor+r'''
               // Keep the stock linear term, compression direction and timestep
               // estimate. Apply its existing divergence sensor to the quadratic
               // term too. Floor 1 is the control. This is a research fork.
               static const double shear_floor=[](){
                  const char *value=std::getenv("ABEL_SHEAR_FLOOR");
                  char *end=nullptr;
                  const double a=value ? std::strtod(value,&end) : 1.0;
                  MFEM_VERIFY((!value || (end!=value && !*end)) && a>=0. && a<=1.,
                              "invalid viscosity floor");
                  if(Mpi::Root()) printf("QUADRATIC_FLOOR %.17g\n",a);
                  return a;
               }();
               if(shear_floor<1.)
               {
                  MFEM_VERIFY(use_vorticity,"missing divergence sensor");
                  visc_coeff *= fmax(shear_floor,fmin(1.,vorticity_coeff));
               }''')
    path.write_text(text)

if __name__=='__main__':patch(Path(sys.argv[1]))
