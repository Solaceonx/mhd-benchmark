"""Private entropy output probe. Keep the time integration and IC fit unchanged."""
import hashlib
from pathlib import Path
import sys
import csv
import tomllib
import numpy as np

here=Path(__file__).resolve().parent

def patch(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='997ab4a4621aff9fdca7e1e400702e6f98d464c3dfe7f5b02719390254eda096'
    s=path.read_text()
    def replace(src,dst):
        nonlocal s
        assert s.count(src)==1,src
        s=s.replace(src,dst)
    replace('   Vector pt(2), vv(2), bb(2);','''   Vector pt(2), vv(2), bb(2), check(2);
   const bool gauss = std::getenv("ABEL_GAUSS") && std::atoi(std::getenv("ABEL_GAUSS"));
   MFEM_VERIFY(S%2==0, "use pairs of points");
   if (Mpi::Root() && frame==0) printf("ABEL_GAUSS %d\\n",(int) gauss);
   // Two equal-weight Gauss points per subinterval of length 2/M.
   const double delta = gauss ? 1.0/sqrt(3.0)-0.5 : 0.0;
   auto coord = [=](long i) { return (i+0.5+((i%2)!=0 ? delta : -delta))/M; };''')
    for axis in (0,1):
        replace(f'ceil(lo[{axis}] * M - 0.5)',f'ceil(lo[{axis}] * M - 0.5 - delta)')
        replace(f'floor(hi[{axis}] * M - 0.5)',f'floor(hi[{axis}] * M - 0.5 + delta)')
    replace('pt(0) = (i + 0.5) / M; pt(1) = (j + 0.5) / M;', 'pt(0) = coord(i); pt(1) = coord(j);')
    replace('const int res = T->TransformBack(pt, ip);','''int res = T->TransformBack(pt, ip);
         if (res != InverseElementTransformation::Inside &&
             res != InverseElementTransformation::Outside)
         {
            res = T->TransformBack(pt, ip, 1e-12);
         }''')
    replace('         T->SetIntPoint(&ip);','''         T->Transform(ip, check);
         MFEM_VERIFY(fabs(pt(0)-check(0)) < 5e-12 && fabs(pt(1)-check(1)) < 5e-12 &&
                     ip.x>=0. && ip.x<=1. && ip.y>=0. && ip.y<=1., "invalid inverse map");
         T->SetIntPoint(&ip);''')
    replace('   double tried =', '   std::vector<int> hits((size_t) M*M,0);\n   double tried =')
    replace('         cnt[c] += 1.0;', '''         cnt[c] += 1.0;
         ++hits[((i%M)+M)%M + M*(((j%M)+M)%M)];''')
    replace('   int rank; MPI_Comm_rank', '''   MPI_Allreduce(MPI_IN_PLACE,hits.data(),M*M,MPI_INT,MPI_SUM,comm);
   int miss=0,extra=0;
   for (int h : hits) { if(!h) ++miss; else extra+=h-1; }
   if(Mpi::Root()) printf("POINT_COUNTS %d %d %d\\n", frame,miss,extra);
   int rank; MPI_Comm_rank''')
    path.write_text(s)


def evaluate(root,n,rule):
    d=root/f'N{n}'/rule/'data/mhdale_ale_l2_q4_r1'
    ref=root.parent/f'mhd-ale-fit/N{n}/positive-4-8/data'/d.name
    meta=tomllib.loads((d/'run.toml').read_text())
    env=tomllib.loads((d.parent/'environment.toml').read_text())
    old=tomllib.loads((ref.parent/'environment.toml').read_text())
    assert env['executable_sha256']==(root/'built.sha256').read_text().split()[0]
    assert env['spec_sha256']==old['spec_sha256'] and env['settings']['options']==old['settings']['options']
    assert env['launcher']=='srun -n 8' and env['actual_seed']==42 and env['actual_N']==n
    assert meta['test']=='entropy' and meta['status']=='complete' and meta['postprocessed']
    assert len(meta['frames'])==21 and meta['remaps']==0 and meta['native_divergence_error_max']<1e-8
    log=(d/'mhdale.log').read_text()
    assert f'ABEL_GAUSS {int(rule=="gauss")}' in log and 'POSITIVE_FIT P=3 K=4' in log
    for name in ('time_step.dat','magnetic_audit.csv'):
        assert (d/'output'/name).read_bytes()==(ref/'output'/name).read_bytes(),name
    counts=[list(map(int,l.split()[1:])) for l in log.splitlines() if l.startswith('POINT_COUNTS ')]
    assert len(counts)==21
    x=(np.arange(n)+.5)/n
    rows=[]
    for i,f in enumerate(meta['frames']):
        p=d/f'output/abel_frame_{i:03d}.bin'
        info=dict(line.split() for line in p.with_suffix('.txt').read_text().splitlines() if line.strip())
        assert int(info['sub'])==8 and int(info['cells_empty'])==0
        assert abs(float(info['time'])-i/20)<1e-12 and abs(f['time']-i/20)<1e-12
        u=np.fromfile(p,dtype='<f8').reshape((n,n,9),order='F')
        rho=u[...,0]
        pressure=(meta['gamma']-1)*(u[...,4]-.5*((u[...,1:4]**2).sum(axis=2)/rho+(u[...,5:8]**2).sum(axis=2)))
        assert np.isfinite(u).all() and rho.min()>0 and pressure.min()>0
        exact=1+.2*np.sinc(1/n)**2*np.sin(2*np.pi*(x[:,None]+x[None,:]-i/20))
        saved=np.fromfile(d/f['file'],dtype='<f4').reshape(u.shape,order='F')
        np.testing.assert_array_equal(u.astype('<f4'),saved)
        assert counts[i][0]==i
        rows.append(dict(N=n,rule=rule,time=i/20,missing_points=counts[i][1],extra_points=counts[i][2],
                         missing=int(info['samples_missing']),
                         twice=int(info['samples_twice']),error=abs(rho-exact).mean(),
                         saved_error=abs(saved[...,0]-exact).mean(),mass_error=abs(rho.mean()-1)))
    return rows


if __name__=='__main__':
    if sys.argv[1]=='patch':patch(here/'build/abel_dump.cpp')
    else:
        rows=evaluate(here,int(sys.argv[1]),sys.argv[2])
        with (here/'samples.csv').open('a') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]))
            if not f.tell():w.writeheader()
            w.writerows(rows)
        print(rows[0],rows[-1])
