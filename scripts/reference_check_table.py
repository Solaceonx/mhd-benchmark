"""Make the manuscript table from the matched 256^2 controls, preserving unavailable cells."""
from pathlib import Path
import csv
root=Path(__file__).resolve().parents[1]
d=root/'progress/media/analysis/exact-reference-ranks'
def rows(name):
    with (d/name).open() as f:return [r for r in csv.DictReader(f) if r['N']=='256' and r.get('exclude_AthenaK','False')=='False']
lo=rows('summary.csv')
hi={r['test']:r for r in rows('athenak4096/summary.csv')}
flows={r['test']:r for r in rows('flow_summary.csv')}
names={'entropy':'Entropy', 'alfven':r"Alfv\'en, axial",'alfven_oblique':r"Alfv\'en, oblique",
       'fast_wave':'Fast wave','slow_wave':'Slow wave','field_loop_novz':'Loop, $v_z=0$','field_loop':r'Loop, $v_z\ne0$',
       'kh_uniform':'KH, uniform field','orszag_tang':'Orszag--Tang','current_sheet':'Current sheet'}
def fmt(v):
    return '$%.4f$'%float(v)
s=[r'''\begin{deluxetable}{lrrrr}
\tabletypesize{\scriptsize}
\tablecaption{Sensitivity of final-time error ranks at $256^2$.\label{tab:reference-controls}}
\tablehead{\colhead{Test} & \colhead{Setups} & \colhead{Own 512} & \colhead{AK 512} & \colhead{AK 4096}}
\startdata
\multicolumn{5}{l}{(a) Correlation with the prescribed solution}\\''']
for r in lo:
    t=r['test']
    if t in hi:
        for k in ['count','own_rho','exact_first','own_first']:assert hi[t][k]==r[k]
    s.append(' & '.join([names[t],r['count'],fmt(r['own_rho']),fmt(r['athenak_rho']),fmt(hi[t]['athenak_rho']) if t in hi else r'\nodata'])+r' \\')
s.append(r'''\hline
\multicolumn{5}{l}{(b) Correlation with AthenaK at $4096^2$}\\
Test & Setups & Own 512 & \multicolumn{2}{r}{Other solver at $4096^2$}\\''')
for t in ['orszag_tang','kh_uniform','current_sheet']:
    r=flows[t]
    s.append(' & '.join([names[t],r['count'],fmt(r['own_rho']),r'\multicolumn{2}{r}{'+r['alternate']+' '+fmt(r['other_rho'])+'}'])+r' \\')
s.append(r'''\enddata
\tablecomments{Each entry is a Spearman correlation between two rankings of the same setups by relative $L_1$ error.
Own 512 uses each setup's $512^2$ run. AK uses AthenaK PPM4/HLLD at the indicated grid size.
Panel (a) uses analytic wave targets and kinematic loop targets. Ellipses indicate unavailable checks.
Panel (b) compares numerical targets for density. Agreement there measures stability of the ordering.
Values are rounded to four decimal places.}
\end{deluxetable}''')
(root/'manuscript/tables/reference_controls.tex').write_text('\n'.join(s)+'\n')
