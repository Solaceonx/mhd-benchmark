"""Patch a fresh, isolated copy of the campaign build for a stop/resume equivalence trial."""
from pathlib import Path
import shutil
import sys

source, build = map(Path,sys.argv[1:])
build.mkdir()
for pat in ('*.hpp','*.cpp','*.h','makefile'):
    for f in source.glob(pat):
        shutil.copyfile(f,build/f.name)

def replace(file,old,new):
    p = build/file
    text = p.read_text()
    if text.count(old)!=1:
        raise ValueError(f'{file}: unexpected anchor {old}')
    p.write_text(text.replace(old,new))

# Immediately after a remap the counter in NeedRemesh is zero and the
# mean-field reference is the current mesh. The mass operators are derived.
anchor='   void RemeshAndRemap(Vector &S);'
replace('MHD_solver.hpp',anchor,anchor+"""
   void RestoreAfterRemap()
   {
      qdata_is_current = false;
      forcemat_is_assembled = false;
      if (preserve_mean_field) { mean_field_reference_nodes = *nodes; }
      AssembleMvMe();
   }
""")
anchor='   AbelDump(0, t, 0, *pmesh, rho_gf, v_gf, e_gf, B_gf, mat_gf, pd->mu, outputdir);'
replace('MHD.cpp',anchor,r"""
   // Native binary state of this exact executable, partition and input only.
   int rank_id, ranks;
   MPI_Comm_rank(pmesh->GetComm(), &rank_id);
   MPI_Comm_size(pmesh->GetComm(), &ranks);
   Vector *fields[] = {&S, &rho_gf, &A_gf, &B_gf, &mat_gf};
   struct Header {
      int version, rank, count, attempts, accepted, next;
      double time, next_dt;
   };
   auto checkpoint_path = [&](const char *dir) {
      return std::string(dir)+"/rank."+std::to_string(rank_id);
   };
   const char *read_dir = getenv("ABEL_RESTORE");
   const char *write_dir = getenv("ABEL_SAVE");
   const char *final_dir = getenv("ABEL_FINAL_STATE");
   const int stop_after = getenv("ABEL_STOP_AFTER") ? std::atoi(getenv("ABEL_STOP_AFTER")) : 0;
   if (read_dir)
   {
      std::ifstream in(checkpoint_path(read_dir), std::ios::binary);
      Header h{};
      in.read(reinterpret_cast<char*>(&h), sizeof(h));
      MFEM_VERIFY(in.good() && h.version==1 && h.rank==rank_id && h.count==ranks &&
                  h.time>0 && h.time<t_final && h.next_dt>0 && h.next>=0 &&
                  h.next<plot_time.Size(), "bad restart header");
      for (auto *v : fields)
      {
         int size;
         in.read(reinterpret_cast<char*>(&size), sizeof(size));
         MFEM_VERIFY(in.good() && size==v->Size(), "restart vector size mismatch");
         in.read(reinterpret_cast<char*>(v->HostWrite()), sizeof(real_t)*size);
         MFEM_VERIFY(in.good(), "truncated state");
      }
      MFEM_VERIFY(in.peek()==EOF, "trailing bytes");
      steps=h.attempts; abel_steps=h.accepted; abel_next=h.next;
      t=h.time; dt=h.next_dt;
      x_gf.SyncAliasMemory(S); v_gf.SyncAliasMemory(S); e_gf.SyncAliasMemory(S);
      pmesh->NewNodes(x_gf,false);
      hydro.RestoreAfterRemap();
      audit_magnetic(t, "restored");
   }
   else { AbelDump(0, t, 0, *pmesh, rho_gf, v_gf, e_gf, B_gf, mat_gf, pd->mu, outputdir); }
""")
replace('MHD.cpp','   for (int ti = 1; !last_step; ti++)','   for (int ti = abel_steps+1; !last_step; ti++)')
anchor='      if (last_step || CheckPlot(plot_time, t))'
replace('MHD.cpp',anchor,r"""
      // Also dump the final native DOFs for a byte comparison, without
      // changing the solver's final-step remap policy. Never restart these.
      if (last_step && final_dir) { write_dir = final_dir; }
      if ((last_step && final_dir) ||
          (write_dir && !last_step && need_remesh && abel_steps>=stop_after))
      {
         Header h{1,rank_id,ranks,steps,abel_steps,abel_next,t,dt};
         std::ofstream out(checkpoint_path(write_dir), std::ios::binary);
         out.write(reinterpret_cast<const char*>(&h),sizeof(h));
         for (auto *v : fields)
         {
            int size=v->Size();
            out.write(reinterpret_cast<const char*>(&size),sizeof(size));
            out.write(reinterpret_cast<const char*>(v->HostRead()),sizeof(real_t)*size);
         }
         out.close();
         MFEM_VERIFY(out.good(),"checkpoint write failed");
         MPI_Barrier(pmesh->GetComm());
         if (Mpi::Root()) {
            std::ofstream done(std::string(write_dir)+"/complete");
            done << abel_steps << " " << t << std::endl;
            done.close();
            MFEM_VERIFY(done.good(),"checkpoint manifest write failed");
         }
         break;
      }
""" + anchor)
