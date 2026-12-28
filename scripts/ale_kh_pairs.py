"""Recheck the 128² viscosity-off KH pairs against the eight-rank stock controls."""
from ale_stock_pilots import stock, kh, v, score, path, runs, json, np, corrected, errors, csv

N=128
stock.here=kh.RESULTS/'mhd-ale-kh-pairs'

def states(data):
    d=data/'mhdale_ale_l2_r1'
    m=v.load(d/'run.toml')
    assert m['N']==N and m['seed']==42 and m['status']=='complete' and m['postprocessed']
    assert len(m['frames'])==31 and all(abs(f['time']-i/10)<1e-9 for i,f in enumerate(m['frames']))
    return [v.state(d/f['file'],N) for f in m['frames']]

def compare():
    for mode in ('control','distortion'):
        uniform={}
        for test in ('kh_uniform','kh_boosted','kh_localized'):
            name='kh_uniform' if test=='kh_boosted' else test
            target=kh.ROOT/f'sweep_results/{name}-athenak-reference-reference-N4096-s42/data/athenak_reference_r1'
            m=v.load(target/'run.toml')
            assert m['test']==name and m['N']==4096 and m['status']=='complete' and m['seed']==42
            assert len(m['frames'])==31 and all(abs(f['time']-i/10)<1e-9 for i,f in enumerate(m['frames']))
            ref=[v.state(target/f['restricted']['128'],N) for f in m['frames']]
            for visc in (1,0):
                if visc:
                    check=score(test,N,mode)
                    assert check['status']=='ok'
                    data=path(test,N,mode)
                    if test=='kh_boosted' and mode=='control':
                        other=kh.RESULTS/'mhd-ale-boost-check'/v.folder(test,N)
                        for f in ('run.toml','state_000.bin','state_030.bin'):
                            p='mhdale_ale_l2_r1/'+f
                            assert (data/p).read_bytes()==(other/p).read_bytes()
                        data=other
                elif test=='kh_uniform':
                    data=next(d for schedule,label,d in runs(N) if schedule==mode and label=='off')
                    check,_=v.inspect(data,test,N)
                    thermal=stock.inspect(data/'mhdale_ale_l2_r1')
                    assert not (thermal['first_phase'] or thermal['sampled_bad']) and check['divB']<1e-8
                else:
                    data=stock.here/f'{test}-{mode}-v0/data'
                    check=stock.check(test,mode,0,ref[-1],N)
                    assert check['valid']
                    saved=json.loads((data.parent/'result.json').read_text())
                    for k,x in check.items():
                        if isinstance(x,(str,bool)):assert x==saved[k]
                        else:np.testing.assert_allclose(x,saved[k],rtol=1e-8,atol=1e-11)
                a=states(data)
                if visc:start=a[0]
                else:np.testing.assert_array_equal(a[0],start)
                if test=='kh_uniform':uniform[visc]=a
                if test=='kh_boosted':
                    a=[corrected(u) for u in a]
                    np.testing.assert_allclose(a[0][...,:8],uniform[visc][0][...,:8],rtol=0,atol=2e-5)
                history=[errors(x,y) for x,y in zip(a[1:],ref[1:],strict=True)]
                row=dict(test=test,mode=mode,viscosity=visc,seconds=check['seconds'],remaps=check['remaps'],
                         rest_energy_drift_pct=100*(a[-1][...,4].mean()/a[0][...,4].mean()-1),
                         **{'mean_'+k:np.mean([r[k] for r in history]) for k in history[0]},
                         final_magnetic_L1=history[-1]['magnetic_L1'],boost_L1='')
                if test=='kh_boosted':
                    row['boost_L1']=np.mean([errors(x,y)['magnetic_L1'] for x,y in zip(a[1:],uniform[visc][1:],strict=True)])
                yield row

if __name__=='__main__':
    rows=list(compare())
    with (kh.ROOT/'docs/mhdale-kh-pairs.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
