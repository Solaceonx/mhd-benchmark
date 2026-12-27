"""Patch only a private copy of the audited 2-D solver. Modes 0/1/2 share one binary."""
from pathlib import Path
from hashlib import sha256
import sys
p=Path(sys.argv[1])/'MHD_solver.cpp'
if sha256(p.read_bytes()).hexdigest()!='3a07b448cbaf97ae2a430de74bcc88ce137d5fe97b019823503ecb4a34dfff2d':
    raise SystemExit('Unexpected solver source')
s=p.read_text()
def add(anchor,code):
    global s
    assert s.count(anchor)==1, anchor
    s=s.replace(anchor,code+'\n'+anchor)
add('#include "tools.hpp"', '#include <cstdlib>\n#include <cmath>')
add('   real_t rho_min, rho_max;',r'''
   // Preserve integrated mass, both momenta and total energy of this
   // periodic box. This constraint is global, with no per-cell guarantee.
   const char *mode_env = std::getenv("ABEL_CONSERVE");
   const int mode = mode_env ? std::atoi(mode_env) : 0;
   MFEM_VERIFY(!mode || (mode>=1 && mode<=2 && dim==2 && pd->periodic &&
               preserve_mean_field && fes_v.GetOrdering()==Ordering::byNODES),
               "Experimental remap requires periodic 2-D byNODES velocity");
   auto moments = [&](double *global)
   {
      double a[3]={0.,0.,0.};
      Vector vel(2);
      GridFunctionCoefficient density(&rho_gf);
      for(int i=0;i<fes_v.GetNE();++i)
      {
         auto *T=fes_v.GetElementTransformation(i);
         for(int q=0;q<ir.GetNPoints();++q)
         {
            const auto &ip=ir.IntPoint(q);
            T->SetIntPoint(&ip);
            const double dm=ip.weight*T->Weight()*density.Eval(*T,ip);
            v_gf.GetVectorValue(*T,ip,vel);
            a[0]+=dm;
            for(int j=0;j<2;j++) a[j+1]+=dm*vel(j);
         }
      }
      MPI_Allreduce(a,global,3,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
   };
   auto magnetic = [&](){return GFInnerProduct(B_gf,B_gf)/(2.0*pd->mu);};
   double old[3], target=0.;
   if(mode)
   {
      moments(old);
      target=InternalEnergy(e_gf)+KineticEnergy(v_gf)+magnetic();
   }
''')
anchor='      remap_A.Remap(mesh_velocity, A_gf);'
# The preceding helicity-preserving branch is for three dimensions only.
key='      H1DGRemap remap_A;\n      remap_A.SetPseudoCFL(remap_pseudo_cfl);\n'+anchor
assert s.count(key)==1
s=s.replace(key,key[:-len(anchor)]+r'''
      if(mode!=2) { remap_A.Remap(mesh_velocity, A_gf); }
      else
      {
         // Backward-forward error compensation (BFECC) on the periodic
         // scalar potential, including the transported background correction.
         // H1DGRemap restores the input mesh after each call.
         ParGridFunction back(A_gf), reverse(mesh_velocity), original(*nodes);
         remap_A.Remap(mesh_velocity,back);
         reverse *= -1.;
         *nodes = newnodes;
         fes_v.GetParMesh()->NodesUpdated();
         remap_A.Remap(reverse,back);
         *nodes = original;
         fes_v.GetParMesh()->NodesUpdated();
         back.Add(-1.,A_gf);
         A_gf.Add(-0.5,back);
         remap_A.Remap(mesh_velocity,A_gf);
      }''')
add('   // restart Lagrangian ',r'''
   if(mode)
   {
      double raw[3],check[3];
      moments(raw);
      const double scale=old[0]/raw[0];
      MFEM_VERIFY(scale>0. && std::isfinite(scale),"Invalid remapped mass");
      rho_gf *= scale;
      const int n=fes_v.GetNDofs();
      for(int j=0;j<2;j++)
      {
         const double shift=old[j+1]/old[0]-raw[j+1]/raw[0];
         for(int i=0;i<n;i++) v_gf(j*n+i)+=shift;
      }
      // Multiplicative thermal correction retains positivity. B is never
      // normalized to its old energy. Its transfer error remains observable.
      const double nonthermal=KineticEnergy(v_gf)+magnetic();
      const double heat=(target-nonthermal)/InternalEnergy(e_gf);
      MFEM_VERIFY(heat>0. && std::isfinite(heat),"Invalid thermal correction");
      e_gf *= heat;
      moments(check);
      const double de=InternalEnergy(e_gf)+nonthermal-target;
      double pmin,pmax,rmin,rmax;
      GFMinMax(e_gf,pmin,pmax,&ir);
      GFMinMax(rho_gf,rmin,rmax,&ir);
      MFEM_VERIFY(pmin>0. && rmin>0. && std::abs(de)<1e-10 &&
                  std::abs(check[0]-old[0])<1e-10 &&
                  std::abs(check[1]-old[1])<1e-10 &&
                  std::abs(check[2]-old[2])<1e-10,"KH remap failed conservation or positivity");
      if(Mpi::Root()) printf("BUDGET %d %.16e %.16e %.16e %.16e %.16e %.16e\n",
             mode,scale,heat,check[0]-old[0],check[1]-old[1],check[2]-old[2],de);
   }
''')
p.write_text(s)
