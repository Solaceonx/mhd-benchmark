"""Compare fixed setups on identical tests without converting misses to speedups."""
import csv,json
from pathlib import Path
from statistics import median
from sweep_data import REFEREE2_BASE
from work_precision import PAIRS,GRID,ANALYSIS
pairs=[(a,b) for _,a,b,_ in PAIRS]+[(v[0],k) for k,v in REFEREE2_BASE.items() if not k.endswith('_iso')]
for _,(a,b,c,d) in GRID:pairs.extend([(a,b),(a,c),(b,d),(c,d)])
pairs.extend([('glm_fix_hll32','ct_fix'),('glm','ct_fix'),('cholla_plmc','cholla_ppmc'),
 ('pluto_ct_best','pluto_glm_best'),('pluto_ct_matched','pluto_ct_best'),('nyx_plm','nyx_ppm'),
 ('arepo_static','arepo_moving'),('castro_plm','castro_ppm'),('enzo_dedner','enzo_ct'),
 ('ramses2f32_best','ramses2f32_uct'),('athenapk_matched','athenapk_best_fofc'),
 ('athenak_best','athenakf32_best'),('athenapk_best','athenapkf32_best')])
def compare(a,b,data):
    common=[];err=[];ratio=[];lost=[];gained=[];bounds=0
    for t,x in data.items():
        m=x['methods']
        if a not in m or b not in m:continue
        common.append(t)
        l,r=m[a],m[b]
        vals=[{n:e for n,e,c in v['points']} for v in (l,r)]
        if all(256 in v for v in vals):err.append(vals[1][256]/vals[0][256])
        if l['cost'] and r['cost']:
            if l['at_most'] or r['at_most']:bounds+=1
            else:ratio.append(r['cost']/l['cost'])
        elif l['cost']:lost.append(t)
        elif r['cost']:gained.append(t)
    return dict(before=a,after=b,shared_curves=len(common),pairs256=len(err),median_error_ratio=median(err) if err else None,
                both_hit=len(ratio)+bounds,upper_bound_pairs=bounds,interpolated_pairs=len(ratio),
                median_interpolated_cost_ratio=median(ratio) if ratio else None,lost=' '.join(lost),gained=' '.join(gained))
if __name__=='__main__':
    data=json.loads((ANALYSIS/'work_precision.json').read_text())
    rows=[compare(a,b,data) for a,b in dict.fromkeys(pairs)]
    with (Path(__file__).resolve().parents[1]/'docs/configuration-pairs.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
