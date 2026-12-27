"""Add a closed-grid check to the separate thermal diagnostic build."""
from pathlib import Path
import sys

def patch(folder):
    path=folder/'MHD.cpp'
    src=path.read_text()
    key='   auto inspect_heat = [&](const char *phase, bool apply)'
    assert src.count(key)==1
    src=src.replace(key,r'''
   MFEM_VERIFY(dim==2, "closed grid for the planar rotor only");
   IntegrationRule closed_grid(81);
   for (int j=0;j<=8;++j) for (int i=0;i<=8;++i)
   {
      IntegrationPoint &pt=closed_grid.IntPoint(9*j+i);
      pt.x=i/8.; pt.y=j/8.; pt.z=0.; pt.weight=1.;
   }
'''+key)
    key='      const double after=hydro.InternalEnergy(e_gf);'
    assert src.count(key)==1
    src=src.replace(key,key+r'''
      // Inspect the resulting polynomial on each side of shared faces.
      // Nonpositive Bernstein coefficients alone do not imply negative values.
      double edge_e,edge_rho,upper;
      GFMinMax(e_gf,edge_e,upper,&closed_grid);
      GFMinMax(rho_gf,edge_rho,upper,&closed_grid);
      double low[2]={1e300,1e300},all_low[2];
      for (int i=0;i<e_gf.Size();++i)
      {
         MFEM_VERIFY(std::isfinite(e_gf(i)), "invalid energy coefficient");
         low[0]=std::min(low[0],e_gf(i));
      }
      for (int i=0;i<rho_gf.Size();++i)
      {
         MFEM_VERIFY(std::isfinite(rho_gf(i)), "invalid density coefficient");
         low[1]=std::min(low[1],rho_gf(i));
      }
      MPI_Allreduce(low,all_low,2,MPI_DOUBLE,MPI_MIN,pmesh->GetComm());
      if (Mpi::Root()) printf("CLOSED %s %.17g %.17g %.17g %.17g %.17g\n",
                             phase,t,edge_e,edge_rho,all_low[0],all_low[1]);
''')
    path.write_text(src)

if __name__=='__main__':patch(Path(sys.argv[1]))
