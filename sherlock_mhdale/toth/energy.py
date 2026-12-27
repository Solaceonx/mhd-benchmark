"""Recover unresolved kinetic energy on elements touching the Tóth shock."""
from pathlib import Path
import sys
import numpy as np
import velocity

def deficits(mode):
    # Exact integral of Q2 velocity squared via the 1D nodal mass matrix.
    mass=np.array([[4,2,-1],[2,16,2],[-1,2,4]],float)/30
    linear=np.array([[1.,0.],[.5,.5],[0.,1.]])
    ans=[]
    for offset in (-6,-4,-2,0):
        u=-10*np.sign(offset+np.arange(3)[None,:]+2*np.arange(3)[:,None])
        if mode==2:u=linear@u[::2,::2]@linear.T
        ans.append(50-.5*np.sum(u*(mass@u@mass)))
    assert min(ans)>0
    return ans

def patch(folder):
    velocity.patch(folder)
    p=folder/'testcase_Abel.cpp'
    s=p.read_text()
    key='      return abel_poly(f.E, P, xi, eta) / abel_poly(f.rho, P, xi, eta);'
    assert s.count(key)==1
    table=', '.join('{'+','.join(map(str,map(float,deficits(i))))+'}' for i in (1,2))
    s=s.replace(key,r'''      double extra=0.;
      if (abel_env_int("ABEL_TOTH_HEAT",0))
      {
         const int mode=abel_env_int("ABEL_TOTH_V",0);
         MFEM_VERIFY(s.problem==abel::TOTH && (mode==1 || mode==2) && s.n%4==0,
                     "Expected a symmetric Toth start");
         const int ne=s.n/2;
         const int i=int(floor(ne*x(0))), j=int(floor(ne*x(1)));
         const int offset=(i+2*j)%ne-ne/2;
         static const double deficit[2][4]={TABLE};
         if(offset>=-3 && offset<=0) extra=deficit[mode-1][offset+3];
      }
      return (abel_poly(f.E, P, xi, eta)+extra) / abel_poly(f.rho, P, xi, eta);'''.replace('TABLE',table))
    p.write_text(s)

if __name__=='__main__':patch(Path(sys.argv[1]))
