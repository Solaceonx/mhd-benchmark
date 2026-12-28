"""Matched Figure 1 panels. Run before build_main_figures.py. No changes to paper scores."""
import csv
from statistics import median
import manuscript_figures as mf
import self_convergence as sc
import added_tests

# Toth's tube (2026-12-14) beside the Brio-Wu tubes, measured from the added tests' records (lyxia, 2026-12-17: Toth "on the
# same footing as the other tests"): density against AthenaK at 4096^2, and against the same set-up at 512^2
# 2026-12-17 (lyxia: "add other tests to figure 2 if you see fit"): every planar test but the uniform state. Exact solutions
# first (now with the fast and slow waves and the field loop with v_z), then the rest (with the confined-field KH test).
A = {t[0]: t for t in mf.ACCURACY}
EXACT = ("entropy", "alfven", "alfven_oblique", "fast_wave", "slow_wave", "field_loop_novz", "field_loop")
TESTS = tuple(A[t] for t in EXACT[:3]) + (("fast_wave", "Fast wave", "density"), ("slow_wave", "Slow wave", "density"), A["field_loop_novz"],
         ("field_loop", r"Field loop, $v_z \neq 0$", "magnetic"), A["brio_wu"], A["brio_wu_rotated"], ("toth", "Tóth shock tube", "density"),
         A["orszag_tang"], A["rotor"], A["blast_2d_b0"], A["blast_2d_b50"], A["blast_2d_b100"], A["kh_uniform"],
         ("kh_localized", "Kelvin–Helmholtz, confined", "density"), A["current_sheet"], A["gem"])
ADDED = ("toth", "fast_wave", "slow_wave")       # measured from the added tests' records (added_tests.py)
assert [t for t, _, _ in TESTS[:len(EXACT)]] == list(EXACT) and len(TESTS) == 19

SETS = mf.ACC_ABEL + mf.ACC_BEST
METHODS = [m for m, _ in SETS] + list(mf.MATCHED)
MEDIA = mf.sweep_data.ROOT / 'progress/media/main-figures'


def measure():
    data = sc.td.Data()
    rows = []
    who = {label: (code, variant) for code, variant, label in added_tests.setups()}
    for test in ADDED:
        for n in (128, 256):
            for m in METHODS:
                if m not in who:continue
                if test == 'toth':common, own = added_tests.toth_density(*who[m], n)
                else:                       # the wave's own error against the exact wave; own: against the same set-up at 512^2
                    common = added_tests.wave_error(*who[m], test, n);u = added_tests.end_state(*who[m], test, n)
                    fine = added_tests.end_state(*who[m], test, 512);r = 512//n
                    own = None if u is None or fine is None else added_tests.relative_l1(u, fine.reshape(n, r, n, r, 9).mean(axis=(1, 3)))
                if common is None or own is None:
                    print('unpaired', test, m, n);continue
                rows.append(dict(test=test, field='density', setup=m, series='tick' if m in mf.MATCHED else 'marker',
                                 N=n, seed=42, common=common, own512=own, ratio=own/common))
    for test, label, kind in (x for x in TESTS if x[0] not in ADDED):
        ref = sc.Test(data, test, kind)
        runs = {(r.method, r.n):r for r in data.select(test, methods=METHODS) if r.completed}
        for n in (128, 256):
            common = mf.endpoint_errors(test, n, kind)
            for m in METHODS:
                if m not in common:continue
                if (m, n) not in runs or (m, 512) not in runs:
                    print('unpaired',test,m,n);continue
                coarse, fine = (ref.state(runs[m, size], ref.end) for size in (n,512))
                if coarse is None or fine is None:
                    print('missing',test,m,n);continue
                own = sc.error(coarse, sc.down(fine,n), kind)
                assert own > 0 and mf.np.isfinite(own)
                rows.append(dict(test=test,field=kind,setup=m,series='tick' if m in mf.MATCHED else 'marker',
                                 N=n,seed=42,common=common[m],own512=own,ratio=own/common[m]))
    MEDIA.mkdir(parents=True,exist_ok=True)
    with (MEDIA/'reference_pairs.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader();writer.writerows(rows)
    return rows


def draw(rows, n):
    subset = [x for x in rows if int(x['N'])==n]
    markers = [x for x in subset if x['series']=='marker']
    print(n,len(markers),median(float(x['ratio']) for x in markers))
    panels = [{test:{x['setup']:float(x[key]) for x in subset if x['test']==test}
               for test,_,_ in TESTS} for key in ('common','own512')]
    fig = mf.accuracy_all(None,paired=panels,grid=n,tests=TESTS,exact=EXACT)
    mf.fit_text(fig, mf.FULL)
    fig.savefig(mf.OUT/f'accuracy_reference_{n}.pdf')
    mf.plt.close(fig)


if __name__=='__main__':
    import sys
    if '--plot-only' in sys.argv:
        with (MEDIA/'reference_pairs.csv').open() as f:rows=list(csv.DictReader(f))
    else:rows=measure()
    mf.style()
    for n in (128,256):draw(rows,n)
