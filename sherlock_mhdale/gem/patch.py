"""Read A_z directly at the nominal X and O points in the periodic GEM test."""
from pathlib import Path
import hashlib
import sys

def patch(folder):
    p=folder/'MHD.cpp'
    assert hashlib.sha256(p.read_bytes()).hexdigest()=='1ef9e248274b1c5294cfc274a722823fb5cb9d7ac8beecc0336cd7e8ac9e2759'
    s=p.read_text().replace('#include "MHD_solver.hpp"','#include <cmath>\n#include "MHD_solver.hpp"')
    key='   auto audit_magnetic = [&](real_t audit_time, const char *phase)'
    assert s.count(key)==1
    s=s.replace(key,r'''
   // GEM has zero background field. Use differences of the periodic potential.
   auto gem_trace = [&](real_t stamp, const char *stage)
   {
      MFEM_VERIFY(dim==2 && A_gf.VectorDim()==1,"requires planar GEM");
      // Max(A), max(-A), number of copies per point, reduced separately.
      double local[8],world[8];
      int counts[4]={0,0,0,0},total[4];
      for (int k=0;k<8;k++) local[k]=-1e300;
      Vector point(2);
      IntegrationPoint ip;
      for (int el=0;el<pmesh->GetNE();el++)
      {
         auto *T=pmesh->GetElementTransformation(el);
         auto *iso=dynamic_cast<IsoparametricTransformation *>(T);
         MFEM_VERIFY(iso,"expected isoparametric map");
         const DenseMatrix &pm=iso->GetPointMat();
         double lo[2]={1e300,1e300},hi[2]={-1e300,-1e300};
         for(int j=0;j<pm.Width();j++) for(int k=0;k<2;k++)
         {
            lo[k]=std::min(lo[k],pm(k,j));
            hi[k]=std::max(hi[k],pm(k,j));
         }
         for(int k=0;k<2;k++)
         {
            double pad=.25*(hi[k]-lo[k])+1.e-10;
            lo[k]-=pad; hi[k]+=pad;
         }
         for(int q=0;q<4;q++)
         {
            const double x=.5*(q%2), y=.25+.5*(q/2);
            point(0)=x+std::round(.5*(lo[0]+hi[0])-x);
            point(1)=y+std::round(.5*(lo[1]+hi[1])-y);
            if(point(0)<lo[0] || point(0)>hi[0] || point(1)<lo[1] || point(1)>hi[1]) continue;
            if(T->TransformBack(point,ip)!=InverseElementTransformation::Inside) continue;
            T->SetIntPoint(&ip);
            const double a=A_gf.GetValue(*T,ip);
            MFEM_VERIFY(std::isfinite(a),"nonfinite GEM potential");
            local[q]=std::max(local[q],a);
            local[q+4]=std::max(local[q+4],-a);
            counts[q]++;
         }
      }
      MPI_Allreduce(local,world,8,MPI_DOUBLE,MPI_MAX,pmesh->GetComm());
      MPI_Allreduce(counts,total,4,MPI_INT,MPI_SUM,pmesh->GetComm());
      if(Mpi::Root())
      {
         double spread=0.;
         for(int q=0;q<4;q++) if(total[q]>0) spread=std::max(spread,world[q]+world[q+4]);
         printf("GEMTRACE %.17g %s %.17g %.17g %.17g %d %d %d %d\n",
                stamp,stage,25.6*(world[1]-world[0]),25.6*(world[2]-world[3]),spread,
                total[0],total[1],total[2],total[3]);
      }
   };
'''+key)
    key='      if (!magnetic_audit_enabled) { return; }'
    assert s.count(key)==1
    p.write_text(s.replace(key,key+'\n      gem_trace(audit_time,phase);'))

if __name__=='__main__':patch(Path(sys.argv[1]))
