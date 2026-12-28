"""Compare experimental slow-wave viscosity terms and native mass conservation."""
import csv
import numpy as np
from ale_wave_fields import root,measure,write,block
import native
import linear

def compare():
    archive=block('slow_wave',128)
    for kind,labels in [('mass',['fixed2_off','adaptive2_off','adaptive2_on','half','sensor']),
                        ('linear',list(linear.scales))]:
        base=root/f'newcodes_results/mhd-ale-wave-{kind}'
        if not (base/'measurements.csv').exists():continue
        with (base/'measurements.csv').open() as f:recorded=list(csv.DictReader(f))
        assert labels==[r['case'] for r in recorded]
        for label,saved in zip(labels,recorded,strict=True):
            check=native.check if kind=='mass' else linear.verify
            row=check(base,archive,label)
            for k,val in row.items():
                if isinstance(val,(str,bool,np.bool_)):assert str(val)==saved[k]
                else:np.testing.assert_allclose(val,float(saved[k]),rtol=1e-8,atol=1e-12)
            fields=list(measure(base/label/'data/mhdale_ale_l2_r1',128,'slow_wave',label))
            for key in ('density','velocity','magnetic','pressure'):
                hist=[x for x in fields if x['field']==key and x['frame']>0]
                assert len(hist)==10
                row[key+'_relative']=np.mean([x['relative_L1'] for x in hist])
                row[key+'_off_axis_rms']=np.mean([x['relative_RMS']*np.sqrt(x['off_axis']) for x in hist])
            print(kind,label,*(round(float(row[k]),7) for k in ('native_mass_pct','sampled_mass_pct','drift_pct','amplitude_loss_pct','density_relative','velocity_relative','magnetic_relative','pressure_relative')))
            yield dict(experiment=kind,**row)

if __name__=='__main__':
    rows=list(compare())
    if rows:write('wave-viscosity',rows)
