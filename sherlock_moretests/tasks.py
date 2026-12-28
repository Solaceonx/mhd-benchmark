"""The runs of the three tests added on 2026-12-14 (README.md): python3 tasks.py CODE [trial]

Lines for sherlock_newcodes/production.sbatch (code|variant|test|seed|grids|geometry) or, for the codes with their own
runner, the same columns read by run.sbatch. `trial`: 64^2 only. The set-ups are the paper's (paper_common.PAPER_SETUPS)
plus AthenaK's extremum-preserving PPM, gPLUTO's second-order GLM, Enzo CT's method 3 and the fixed PPM kernel.
Nyx has no magnetic field. MHD-ALE runs its least-squares start (ale_l2).
"""
import os
import sys

from pathlib import Path

DEFAULT_TESTS = "fadeev" if Path(__file__).resolve().parents[1].name == "mhd-fadeev" else "fast_wave slow_wave toth"
INSTABILITY = ("kh_uniform","kh_boosted","rt_control","rt_mhd","rt_zero_field")
RT_CODES = ("athenak","athenakf32","athenapp","ramses","glm")
if Path(__file__).resolve().parents[1].name == "mhd-instability":
    DEFAULT_TESTS = " ".join(INSTABILITY)
TESTS = tuple(os.environ.get("MORETESTS_TESTS", DEFAULT_TESTS).split())
if set(TESTS).difference(("fast_wave","slow_wave","toth","fadeev")+INSTABILITY):
    raise ValueError("unknown added test")
if not TESTS:
    raise ValueError("no recognized MORETESTS_TESTS")
GRIDS = "32,64,128,256,512"


def grids(test):
    return "64,128,256,512" if test in ("fadeev",)+INSTABILITY else GRIDS



SETUPS = {
    # one H100 each
    "athenak": ("matched", "best", "best_ppmx"), "athenakf32": ("matched", "best", "best_ppmx"),
    "athenapk": ("matched", "best", "best_fofc"), "athenapkf32": ("matched", "best"),
    "cholla": ("plmc", "ppmc"), "pluto": ("ct_matched", "ct_best", "glm_matched", "glm_best"), "castro": ("plm", "ppm"),
    "ramses2": ("matched", "best", "uct"), "ramses2f32": ("matched", "best", "uct"),
    "glm": ("glm", "glm_fix_hll16", "glm_fix_hlld", "glm_fix_ppm", "ct_fix"),
    # CPUs
    "athenapp": ("matched", "best"), "ramses": ("matched", "best"), "enzo": ("dedner", "ct2", "ct"), "phantom": ("sph",),
    "arepo": ("static", "moving"), "gizmo": ("mfm",), "mhdale": ("ale_l2",),
}
if set(TESTS).intersection(INSTABILITY):
    SETUPS["gizmogpu"] = ("cg","mg")


def tests_for(code):
    return tuple(t for t in TESTS if not t.startswith("rt_") or code in RT_CODES)


CUBES = ("ramses2", "ramses2f32", "glm")        # planar tests on N^3 cells, as in the sweep


def rundir(code, variant, test, n):
    """As the sweep and the later campaigns named theirs, so scripts/sweep_data.py can read them the same way."""
    return f"{test}-N{n}-s42-{variant}" if code == "glm" else f"{test}-{code}-{variant}-run-N{n}-s42"


def method(code, variant):
    return variant if code == "glm" else f"{code}_{variant}"


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in SETUPS:sys.exit(__doc__)
    code = sys.argv[1];trial = "trial" in sys.argv[2:]
    for v in SETUPS[code]:
        for t in tests_for(code):print(f"{code}|{v}|{t}|42|{'64' if trial else grids(t)}|{'cube' if code in CUBES else 'plane'}")
