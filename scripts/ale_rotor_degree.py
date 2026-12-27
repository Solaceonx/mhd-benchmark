"""Compare degree and density bounds with all accepted-step and closed-grid logs."""
import csv
from ale_rotor_heat import v,kh,reference,pressure,errors,np
from degree import read_audit

root=kh.RESULTS/'mhd-ale-rotor-degree'


def study():
    with (root/'degree.csv').open() as f:
        rows=list(csv.DictReader(f))
    for row in rows:
        n,key=int(row['N']),row['case']
        data=root/f'N{n}'/key/'data'
        name='mhdale_ale_l2_r1' if key=='energy2' else 'mhdale_ale_l2_q4_r1'
        d=data/name
        old=root/f'N{n}/stock/data/mhdale_ale_l2_q4_r1'
        a,b=[v.load(folder/'environment.toml') for folder in [old.parent,data]]
        assert b['spec_sha256']==a['spec_sha256'] and b['executable_sha256']==(root/'built.sha256').read_text().split()[0]
        assert b['actual_seed']==42 and b['launcher']=='srun -n 8' and b['actual_N']==n
        options=a['settings']['options']
        if key=='adaptive':options=options.replace('-fsr -fsri 10 ','-no-fsr -mr 1.25 ')
        if key=='energy2':options=options.replace('-ok 4 -ot 3 -or 3 -oa 5 ','-ok 2 -ot 2 -or 1 -oa 3 ')
        assert b['settings']['options']==options and ' '+options+' ' in (d/'command.txt').read_text()
        m=v.load(d/'run.toml')
        assert len(m['frames'])==16
        for i,r in enumerate(m['frames']):
            assert abs(r['time']-.01*i)<1e-10
            if key=='control' or (not i and key!='energy2'):
                assert (old/r['file']).read_bytes()==(d/r['file']).read_bytes()
        checks,u=v.inspect(data,'rotor',n,name)
        with (d/'output/magnetic_audit.csv').open() as f:
            field=np.array([[r[k] for k in ('mean_Bx','mean_By','mean_Bz')] for r in csv.DictReader(f)],float)
        assert np.linalg.norm(field-field[0],axis=1).max()<1e-10
        target=reference('rotor',n)
        p,q=pressure(u,m['gamma']),pressure(target,m['gamma'])
        results=dict(**checks,**read_audit(d,int(key=='limited'),m),**v.budget(data,.15,name),
                     **errors(u,target),pressure_L1=abs(p-q).sum()/abs(q).sum())
        passed=bool(min(checks['rhomin'],checks['pmin'])>0 and checks['divB']<1e-8 and not results['negative_checks'])
        assert str(passed)==row['passes']
        for k,x in results.items():
            if k not in row:continue
            if isinstance(x,str):assert x==row[k]
            else:np.testing.assert_allclose(x,float(row[k]),rtol=1e-8,atol=1e-14)
        yield dict(N=n,case=key,passes=passed,**results)


if __name__=='__main__':
    rows=list(study())
    with (kh.ROOT/'docs/mhdale-rotor-degree.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r['N'],r['case'],r['passes'],*(f'{r[k]:.6g}' for k in
            ('closed_e','closed_rho','density_L1','magnetic_L1','velocity_L1','pressure_L1','drift_pct')))
