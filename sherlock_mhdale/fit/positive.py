"""Private entropy-only density reconstruction from supplied cell means."""
from pathlib import Path
import hashlib
import sys

def patch(d):
    path=d/'testcase_Abel.cpp'
    if hashlib.sha256(path.read_bytes()).hexdigest()!='7f27cdc19538691eff268a18a1b3e1e0c9db6139235825ac0798444350304381':
        raise ValueError('unknown input code')
    original=path.read_text()
    anchor='      abel_limit(f.rho, P, 2 * M, rlo, rhi); abel_limit(f.E, P, 2 * M, elo, ehi);'
    assert original.count(anchor)==1
    code=original.replace(anchor,r'''      // A sufficient lower bound follows from |P_j(x)| <= 1 on [-1,1].
      // Keep the fitted cell averages when this bound certifies positivity.
      if (abel_env_int("ABEL_POSITIVE_FIT", 0) == 1)
      {
         MFEM_VERIFY(s.problem == abel::ENTROPY && s.sub == 1 && P+1 == K,
                     "smooth density pilot requires matched entropy cell means");
         double bound = f.rho[0];
         for (size_t i=1; i<f.rho.size(); ++i) { bound -= std::abs(f.rho[i]); }
         MFEM_VERIFY(bound > 0.0, "uncertified density polynomial");
         if (Mpi::Root())
         {
            static bool printed=false;
            if (!printed) { printf("POSITIVE_FIT P=%d K=%d\n", P, K); printed=true; }
         }
      }
      else { abel_limit(f.rho, P, 2 * M, rlo, rhi); }
      abel_limit(f.E, P, 2 * M, elo, ehi);''')
    marker='(int) pd->visc, abel_ic_l2() ?'
    assert code.count(marker)==1
    code=code.replace(marker,'(int) pd->visc, abel_env_int("ABEL_POSITIVE_FIT",0)==1 ? "positive density fit" : abel_ic_l2() ?')
    path.write_text(code)

def drivers(src):
    for label in ('stock','positive'):
        d=Path(label)
        d.mkdir()
        (d/'make_mesh.py').write_bytes((src/'make_mesh.py').read_bytes())
        opts=(src/'options.sh').read_text()
        assert opts.count('-fsr -fsri 10 ')==1
        (d/'options.sh').write_text(opts.replace('-fsr -fsri 10 ','-no-fsr -mr 1.25 '))
        driver=(src/'mhdale_run.py').read_text().replace('every 10 steps','on distortion (ratio 1.25)')
        if label=='positive':
            driver=driver.replace('env="ABEL_IC=l2','env="ABEL_IC=l2 ABEL_POSITIVE_FIT=1')
            driver=driver.replace('limited least-squares fit','positivity-certified density fit')
            assert driver.count('ABEL_POSITIVE_FIT=1')==2
        (d/'mhdale_run.py').write_text(driver)

if __name__=='__main__':
    patch(Path('build'))
    drivers(Path(sys.argv[1]))
