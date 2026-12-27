"""Optional magnetic L2 projection for a diagonal Brio-Wu discontinuity."""
from pathlib import Path
import hashlib
import sys

def patch(build):
    path=build/'testcase_Abel.cpp'
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='7f27cdc19538691eff268a18a1b3e1e0c9db6139235825ac0798444350304381'
    original=path.read_text()
    anchor='   A(0) = abel::PotentialAt(s, x(0), x(1), 0.0).z;'
    assert original.count(anchor)==1
    path.write_text(original.replace(anchor,anchor+r'''
   if (abel_env_int("ABEL_SHOCK_PROJECTION",0)==1)
   {
      MFEM_VERIFY(s.problem==abel::BRIO_WU_ROTATED && s.n%4==0 &&
                  abel_env_int("ABEL_ELEM_CELLS",2)==2 && abel_box==0,
                  "requires the periodic rotated shock on two-cell elements");
      // The only cut elements are centred on x+y = 0 or 1/2 modulo 1.
      // Preserve all boundary nodes and therefore all traces of A.
      const double a=s.n*x(0), b=s.n*x(1);
      const int i=2*(int)floor(a/2)+1, j=2*(int)floor(b/2)+1;
      const double u=a-i, v=b-j;
      const int line=(i+j)%s.n;
      if ((line==0 || line==s.n/2) && fabs(u)<1.-1e-10 && fabs(v)<1.-1e-10)
      {
         // Minimize the squared gradient error of |u+v| in Q3 with fixed traces.
         const double shape=1.+u*v+(1.-u*u)*(1.-v*v)*(-0.75+1.25*u*v);
         const double center=abel::PotentialAt(s,double(i)/s.n,double(j)/s.n,0.).z;
         const double corner=abel::PotentialAt(s,double(i+1)/s.n,double(j+1)/s.n,0.).z;
         A(0)=center+0.5*(corner-center)*shape;
      }
   }'''))

def drivers(src,dst):
    for mode in ('control','adaptive','projected','projected_adaptive','degree4'):
        out=dst/mode
        out.mkdir()
        opt=(src/'options.sh').read_text()
        driver=(src/'mhdale_run.py').read_text()
        if 'adaptive' in mode:
            assert opt.count('-fsr -fsri 10 ')==1
            opt=opt.replace('-fsr -fsri 10 ','-no-fsr -mr 1.25 ')
            driver=driver.replace('every 10 steps','on distortion (ratio 1.25)')
        if mode=='degree4':
            opt=opt.replace('-oa 3 ','-oa 4 ')
            driver=driver.replace('vector potential degree 3','vector potential degree 4')
        if 'projected' in mode:
            driver=driver.replace('env="ABEL_IC=l2"','env="ABEL_IC=l2 ABEL_SHOCK_PROJECTION=1"')
            driver=driver.replace('limited least-squares fit of the suite','magnetic L2 projection on cut elements and limited least-squares fit of the suite')
            assert driver.count('ABEL_SHOCK_PROJECTION=1')==1
        (out/'options.sh').write_text(opt)
        (out/'mhdale_run.py').write_text(driver)
        (out/'make_mesh.py').write_bytes((src/'make_mesh.py').read_bytes())

if __name__=='__main__':
    patch(Path('build'))
    drivers(Path(sys.argv[1]),Path('.'))
