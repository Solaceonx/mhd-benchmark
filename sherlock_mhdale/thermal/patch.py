"""Instrument the private blast or rotor build and optionally limit thermal energy."""
from pathlib import Path
import hashlib
import sys
p=Path(sys.argv[1])/'MHD.cpp'
if hashlib.sha256(p.read_bytes()).hexdigest()!='1ef9e248274b1c5294cfc274a722823fb5cb9d7ac8beecc0336cd7e8ac9e2759':
    raise ValueError('Unexpected MHD.cpp')
s=p.read_text()
def replace(key,value):
    global s
    if s.count(key)!=1:raise ValueError(key)
    s=s.replace(key,value)
replace('#include "MHD_solver.hpp"', '#include <cmath>\n#include <cstdlib>\n#include "MHD_solver.hpp"')
init='   audit_magnetic(t, "initial");'
replace(init,r'''
   // Only for the private 2D positivity study. The positive Bernstein basis
   // represents a constant by identical coefficients on the element.
   const int heat_mode = std::getenv("ABEL_LIMIT_HEAT") ?
                         std::atoi(std::getenv("ABEL_LIMIT_HEAT")) : 0;
   MFEM_VERIFY(heat_mode>=0 && heat_mode<=2, "unknown thermal mode");
   const bool limit_heat = heat_mode!=0;
   auto inspect_heat = [&](const char *phase, bool apply)
   {
      const double floor_e=1e-10;
      double rmin,rmax,emin,emax;
      GFMinMax(rho_gf,rmin,rmax,&hydro.GetIntegrationRule());
      GFMinMax(e_gf,emin,emax,&hydro.GetIntegrationRule());
      const double before=hydro.InternalEnergy(e_gf);
      double local[3]={0.,0.,0.},global[3]={0.,0.,0.};
      double scale=1.;
      if(limit_heat && apply)
      {
         MFEM_VERIFY(rmin>0. && before>0. && std::isfinite(before),"Invalid thermal state");
         GridFunctionCoefficient density(&rho_gf);
         ParLinearForm weight(&e_FESpace);
         auto *integ=new DomainLFIntegrator(density);
         integ->SetIntRule(&hydro.GetIntegrationRule());
         weight.AddDomainIntegrator(integ);
         weight.Assemble();
         Array<int> dofs;
         for(int k=0;k<pmesh->GetNE();k++)
         {
            e_FESpace.GetElementDofs(k,dofs);
            double mass=0.,heat=0.,low=1e300;
            for(int j=0;j<dofs.Size();j++)
            {
               int a=dofs[j];
               const double w=weight.GetData()[a];
               MFEM_VERIFY(w>0. && std::isfinite(e_gf(a)),"Invalid Bernstein weight or energy");
               mass+=w;
               heat+=w*e_gf(a);
               low=std::min(low,e_gf(a));
            }
            const double mean=heat/mass;
            local[0]+=mass;
            if(low>=floor_e) continue;
            local[1]+=1.;
            if(mean<=floor_e)
            {
               local[2]+=floor_e*mass-heat;
               for(int j=0;j<dofs.Size();j++) e_gf(dofs[j])=floor_e;
            }
            else
            {
               // Reduce slopes about the density-weighted element mean.
               const double theta=(mean-floor_e)/(mean-low);
               for(int j=0;j<dofs.Size();j++)
               {
                  double &u=e_gf(dofs[j]);
                  u=mean+theta*(u-mean);
               }
            }
         }
         MPI_Allreduce(local,global,3,MPI_DOUBLE,MPI_SUM,pmesh->GetComm());
         // A nonpositive element average cannot be fixed locally at fixed
         // thermal energy. Record the cost of borrowing from the whole box.
         if(global[2]>0.)
         {
            const double available=before-floor_e*global[0];
            MFEM_VERIFY(available>0.,"Insufficient energy for redistribution");
            scale=available/(available+global[2]);
            for(int i=0;i<e_gf.Size();i++) e_gf(i)=floor_e+scale*(e_gf(i)-floor_e);
         }
      }
      const double after=hydro.InternalEnergy(e_gf);
      double final_min,final_max;
      GFMinMax(e_gf,final_min,final_max,&hydro.GetIntegrationRule());
      if(limit_heat && apply)
      {
         MFEM_VERIFY(final_min>0. && std::abs(after-before)<1e-10*std::max(1.,std::abs(before)),
                     "Thermal limiter violated positivity or energy");
      }
      if(Mpi::Root()) printf("THERM %d %s %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
          heat_mode,phase,t,rmin,emin,final_min,global[1],global[2],scale,after-before);
   };
   inspect_heat("initial",false);
'''+init)
key='      pmesh->NewNodes(x_gf, false);'
replace(key,key+'\n      inspect_heat("step",heat_mode==1);')
key='            hydro.RemeshAndRemap(S);'
replace(key,key+'\n            inspect_heat("remap",true);')
p.write_text(s)
