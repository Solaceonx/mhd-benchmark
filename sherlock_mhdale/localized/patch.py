"""Read-only native quadrature of a tapered strip around the upper shear layer."""
from pathlib import Path
import hashlib
import sys

def patch(folder):
    p=folder/'MHD.cpp'
    assert hashlib.sha256(p.read_bytes()).hexdigest()=='1ef9e248274b1c5294cfc274a722823fb5cb9d7ac8beecc0336cd7e8ac9e2759'
    s=p.read_text().replace('#include "MHD_solver.hpp"','#include <cmath>\n#include "MHD_solver.hpp"')
    key='      real_t local_volume = 0.0, global_volume;'
    assert s.count(key)==1
    s=s.replace(key,key+r'''
      MFEM_VERIFY(dim==2 && pd->mu==1., "localized planar KH only");
      double strip[8]={}, global_strip[8];
      Vector pos(2), vel(2);
      DenseMatrix grad(2);
''')
    key='            local_volume += weight;'
    assert s.count(key)==1
    s=s.replace(key,key+r'''
            T->Transform(ip,pos);
            const double dy=std::remainder(pos(1)-.75,1.);
            const double z=(std::abs(dy)-.07)/.06;
            // Do not skip the original full-volume mean below this hook.
            if (z<1.)
            {
            // Smoothstep C2 taper on each edge. Integral of w over y is 0.2.
            const double w=z<=0.?1.:1.-z*z*z*(10.-15.*z+6.*z*z);
            const double dw=z<=0.?0.:-(dy>0.?1.:-1.)*30.*z*z*(1.-z)*(1.-z)/.06;
            v_gf.GetVectorValue(*T,ip,vel);
            v_gf.GetVectorGradient(*T,grad);
            const double bx=field(0), by=field(1), mag=.5*(bx*bx+by*by);
            const double stretch=bx*(grad(0,0)*bx+grad(0,1)*by)
                                +by*(grad(1,0)*bx+grad(1,1)*by);
            strip[0]+=weight*w;
            strip[1]+=weight*w*bx;
            strip[2]+=weight*dw*(vel(1)*bx-vel(0)*by);
            strip[3]+=weight*w*mag;
            strip[4]+=weight*dw*vel(1)*mag;
            strip[5]+=weight*w*stretch;
            strip[6]-=weight*w*mag*grad.Trace();
            strip[7]+=weight*w*std::abs(bx);
            }
''')
    key='      global_mean /= global_volume;'
    assert s.count(key)==1
    s=s.replace(key,key+r'''
      MPI_Allreduce(strip,global_strip,8,MPI_DOUBLE,MPI_SUM,pmesh->GetComm());
      if (Mpi::Root())
      {
         printf("STRIP %.17g %s",audit_time,phase);
         for(int i=0;i<8;i++) printf(" %.17g",global_strip[i]);
         printf("\n");
      }
''')
    p.write_text(s)

if __name__=='__main__':patch(Path(sys.argv[1]))
