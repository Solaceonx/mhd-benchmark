"""Check the full stock wave CFL matrix against its matching CFL 0.5 controls."""
from statistics import mean
from ale_wave_fields import measure, root, v, period, block, pilot, write
import cfl

def controls():
    for test in period:
        for n in (64,128):
            for degree in (2,4):
                name='mhdale_ale_l2_q4_r1' if degree==4 else 'mhdale_ale_l2_r1'
                label=f'adaptive{degree}_off'
                prior=root/'newcodes_results/mhd-results-moretests'/v.folder(test,n)
                stats,_=pilot.verify(block(test,n),test,n,label,prior)
                assert stats['valid']
                yield test,n,degree,name,block(test,n)/label/'data'/name,stats

def summarize(d,stats,degree,step):
    group=list(measure(d,stats['N'],stats['test'],stats['case']))
    result=dict(test=stats['test'],N=stats['N'],degree=degree,cfl=step/100,
                seconds=stats['seconds'],steps=stats['steps'],remaps=stats['remaps'],
                drift_pct=stats['drift_pct'],divB=stats['divB'],pmin=stats['pmin'],rhomin=stats['rhomin'])
    for field in ('density','velocity','magnetic','pressure'):
        values=[r['relative_L1'] for r in group if r['field']==field and r['frame']>0]
        assert len(values)==10
        result[field]=mean(values)
        result['final_'+field]=values[-1]
    return result

def compare():
    trials=root/'newcodes_results/mhd-ale-wave-cfl'
    for test,n,degree,name,control,stats in controls():
        baseline=summarize(control,stats,degree,50)
        yield baseline
        for step in ((20,25,30,35,40) if degree==2 and n==128 else (25,)):
            path,_,_=cfl.options(test,n,degree,step)
            checked=cfl.check(trials,test,n,degree,step)
            assert checked['valid']
            yield summarize(trials/path/'data'/name,checked,degree,step)

if __name__=='__main__':
    rows=list(compare())
    assert len(rows)==24
    write('wave-cfl',rows)
    for row in rows:
        print(*(row[k] for k in ('test','N','degree','cfl','seconds','density','magnetic')))
