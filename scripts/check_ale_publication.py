"""Cross-check the archived paper runs, aggregate data products and published KH comparisons."""
from collections import Counter
import csv,json
from statistics import mean
from math import isclose
from ale_paper_audit import ROOT,report

def rows(file):
    with file.open() as f:return list(csv.DictReader(f))

def main():
    archive=list(report())
    saved=rows(ROOT/'docs/mhdale-paper-audit.csv')
    assert saved==[{k:str(v) for k,v in r.items()} for r in archive]
    paper=[r for r in archive if r['group']!='projection']
    assert len(paper)==77 and sum(r['status']=='complete' for r in paper)==76
    original=[r for r in paper if r['group']=='baseline' and r['status']=='complete']
    assert sum(r['remaps'] for r in original)==31010
    assert sum(r['decision']=='exclude' for r in original)==23
    assert sum(r['decision']=='exclude' and not r['sample_bad'] for r in original)==7
    assert all(r['decision']=='exclude' for r in paper if r['test']=='toth')
    allowed={(r['test'],r['N']) for r in paper if r['decision']=='checked'}
    assert len(allowed)==48
    media=ROOT/'progress/media'
    curves=json.loads((media/'analysis/work_precision.json').read_text())
    ale={t:b['methods']['mhdale_ale'] for t,b in curves.items() if 'mhdale_ale' in b['methods']}
    assert len(ale)==10 and sum(bool(v['cost']) for v in ale.values())==7
    assert {(t,n) for t,b in ale.items() for n,_,_ in b['points']}=={k for k in allowed if k[0] in curves}
    for filename in ('reference_cost','reference_pairs'):
        for r in rows(media/f'main-figures/{filename}.csv'):
            if r['setup']=='mhdale_ale':
                assert (r['test'],int(r['N'])) in allowed and (r['test'],512) in allowed
    cohort=[r for r in rows(media/'main-figures/reference_ranks.csv') if r['eligible']=='True']
    shifts=[int(r['own512_rank'])-int(r['common_rank']) for r in cohort]
    n=len(shifts)
    assert all(sorted(int(r[k]) for r in cohort)==list(range(1,n+1)) for k in ('common_rank','own512_rank'))
    rho=1-6*sum(x*x for x in shifts)/(n*(n*n-1))
    print('Reference cohort, correlation and largest shift',n,rho,max(map(abs,shifts)))
    assert n==27 and round(rho,3)==.968 and max(map(abs,shifts))==4
    kh=rows(ROOT/'docs/mhdale-kh-publication.csv')
    assert len(kh)==48
    for ref in ('athenak','ramses'):
        group=[r for r in kh if r['reference']==ref and r['N']=='256']
        assert len(group)==8
        for field in ('magnetic_L1','velocity_L1','density_L1'):
            ordered=sorted(group,key=lambda x:float(x[field]))
            assert ordered[0]['model']==('athenapp/best' if field=='density_L1' else 'mhdale/control-off')
            assert [int(r['rank_'+field]) for r in ordered]==list(range(1,9))
        for r in group:
            if r['model'].startswith('mhdale/'):
                history=[float(x['magnetic_L1']) for x in rows(ROOT/'docs/mhdale-kh-grid-pressure.csv')
                         if x['case']==r['model'].split('/')[1] and x['N']=='256' and x['reference']==ref]
                assert len(history)==30 and isclose(mean(history),float(r['full_magnetic_L1']))
                assert isclose(mean(history[5::6]),float(r['magnetic_L1']))
    print('Paper audit',Counter(r['decision'] for r in paper),'Curves',sorted(ale))
if __name__=='__main__':main()
