"""Generate an isolated experimental build without editing the original sources."""
from pathlib import Path
import sys
def replace(s,x,y):
    assert s.count(x)==1,x
    return s.replace(x,y)
build=Path(sys.argv[1]).read_text()
start=build.index('rm -rf "$build";')
end=build.index('\n',start)
patch='''mkdir -p "$(dirname "$build")"
mkdir "$build"
(cd "$src" && git archive HEAD) | tar -x -C "$build"
python3 - "$build/core/begrun.cc" <<'PATCH'
import sys
from pathlib import Path
p=Path(sys.argv[1])
s=p.read_text()
for old,new in [
    ("P[i].Pos[2] = P[i].Vel[2] = P[i].GravAccel[2] = 0;", "P[i].Pos[2] = P[i].GravAccel[2] = 0;"),
    ("CellP[i].VelPred[2] = CellP[i].HydroAccel[2] = 0;", "CellP[i].HydroAccel[2] = 0;")]:
    assert s.count(old)==1
    s=s.replace(old,new)
p.write_text(s)
PATCH
diff -u "$src/core/begrun.cc" "$build/core/begrun.cc" > keepvz.diff || test $? = 1'''
Path('build.sh').write_text(build[:start]+patch+build[end:])
p=Path('gizmo_run.py')
p.write_text(replace(p.read_text(),'DesNumNgb=20 if dims == 2 else 32','DesNumNgb=int(os.getenv("GIZMO_NGB","20")) if dims == 2 else 32'))
