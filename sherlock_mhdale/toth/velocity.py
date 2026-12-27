"""Private Toth adapter. Assign symmetric velocity on the jump and test Q1 traces."""
from pathlib import Path
import hashlib
import sys

def patch(build):
    path=build/'testcase_Abel.cpp'
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='7f27cdc19538691eff268a18a1b3e1e0c9db6139235825ac0798444350304381'
    original=path.read_text()
    anchor='   v(0) = q.vx; v(1) = q.vy;'
    assert original.count(anchor)==1
    path.write_text(original.replace(anchor,anchor+r'''
   const int mode=abel_env_int("ABEL_TOTH_V",0);
   if(mode)
   {
      const auto &s=AbelSpec();
      MFEM_VERIFY(s.problem==abel::TOTH && s.n>=64 && s.n%4==0 &&
                  abel_env_int("ABEL_ELEM_CELLS",2)==2 && (mode==1 || mode==2),
                  "requires Toth on two-cell elements");
      const int i=int(std::lround(s.n*x(0))), j=int(std::lround(s.n*x(1)));
      MFEM_VERIFY(fabs(s.n*x(0)-i)<1e-8 && fabs(s.n*x(1)-j)<1e-8,"expected Q2 node");
      const int d=(i+2*j)%s.n-s.n/2;
      if(abs(d)<=6)
      {
         auto jump=[](int a)->double {return a==0 ? 0. : (a<0 ? 10. : -10.);};
         double speed=jump(d);
         if(mode==2)
         {
            // Q1 at Q2 nodes. A shared edge gets the same value from either side.
            const int a=i%2,b=2*(j%2);
            speed=.25*(jump(d-a-b)+jump(d+a-b)+jump(d-a+b)+jump(d+a+b));
         }
         v(0)=speed/std::sqrt(5.); v(1)=2.*v(0);
      }
   }'''))

if __name__=='__main__':patch(Path(sys.argv[1]))
