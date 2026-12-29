"""The "Main figures" page: every figure and table of the paper, in its order, with its caption (lyxia, 2026-12-09: "put all
the figures of the paper onto the website's page as a main figures tab"; 2026-12-10: "put the tables on the main figures page
too").

  python3 scripts/build_main_figures.py

Reads the figures and captions from manuscript/main.tex and their numbers from manuscript/main.aux (build the paper
first), renders each paper_figures/*.pdf to a PNG 2,400 pixels wide (pdftoppm) into progress/media/main-figures/ with the PDF
beside it for download, and writes progress/main-figures.html. The paper's text itself stays off the site; only the
figures and tables, with their captions, are shown (the tables converted from their LaTeX to HTML).
"""
import hashlib
import html
import json
import re
import shutil
import subprocess
import sys
import unicodedata
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT/"progress"
MEDIA = SITE/"media"/"main-figures"
TEX = ROOT/"manuscript"/"main.tex"
AUX = ROOT/"manuscript"/"main.aux"
PAGE = dict(id="main-figures", page="main-figures.html", kind="ours", number="00", title="Main figures", nav="Main figures", status="",
            document="", description="Every figure and table of the paper, in order, with its caption.", chips=[])
e = html.escape

# LaTeX of the captions and tables -> text (they use only these commands; anything else stops the build, so nothing slips
# through raw)
SYMBOLS = {"Delta": "Δ", "Omega": "Ω", "pm": "±", "times": "×", "to": "→", "K": "K11", "dagger": "†", "le": "≤", "ge": "≥",
           "langle": "⟨", "rangle": "⟩", "chi": "χ", "nabla": "∇", "cdot": "·", "circ": "°", "beta": "β", "pi": "π", "quad": "", "epsilon": "ε", "varepsilon": "ε", "sqrt": "√"}
NUMBERS = ROOT/"manuscript"/"numbers.tex"
SYMBOLS.update(nodata="…", ne="≠", star="⋆")
BBL = ROOT/"manuscript"/"main.bbl"


def braced(s, i):
    """The text inside the braces that open at s[i], and the index after them."""
    assert s[i] == "{", s[i:i + 40];depth = 0
    for j in range(i, len(s)):
        depth += {"{": 1, "}": -1}.get(s[j], 0)
        if depth == 0:return s[i + 1:j], j + 1
    raise ValueError(s[i:i + 80])


def args(s, cmd, n=1):
    """Every use of a command with n braced arguments: [(arg1, ...), ...]."""
    out, i = [], 0
    while (i := s.find(cmd + "{", i)) >= 0:
        j, got = i + len(cmd), []
        for _ in range(n):x, j = braced(s, j);got.append(x)
        out.append(tuple(got));i = j
    return out


def labels():
    """{label: number} from main.aux (figures 1, 2, ..., tables, sections 3.2, appendices D, ...)."""
    out = {}
    for name, num in re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]*)\}", AUX.read_text()):
        out[name] = num
    return out


def macros():
    """The paper's numbers (numbers.tex, written by manuscript_numbers.py): {name: value}."""
    out = {}
    for line in NUMBERS.read_text().splitlines():
        if line.startswith("\\newcommand{\\"):
            name = line[len("\\newcommand{\\"):line.index("}")];out[name] = braced(line, line.index("}") + 1)[0].replace("{,}", ",")
    return out


def references():
    """{bibtex key: (authors, year)} from main.bbl, for citet and citep."""
    out = {}
    for label, key in re.findall(r"\\bibitem\[\{(.*?)\}\]\{([^}]+)\}", BBL.read_text(), re.S):
        short, year = re.match(r"(.*?)\((\d{4}\w?(?:\\natexlab\{\w\})?)\)", " ".join(label.split())).groups()
        short = re.sub(r"(?<![A-Za-z])(?:[A-Z][a-z]?\.(?:~|-|\s)*)+", "", short)       # initials
        short = short.replace("\\&", "&").replace("{\\'c}", "ć").replace("{\\'e}", "é").replace("~", " ")
        out[key] = (short.replace("{", "").replace("}", "").strip(), re.sub(r"\\natexlab\{(\w)\}", r"\1", year))
    return out


def expand(tex):
    """main.tex with its tables read in and its number macros replaced by their values."""
    tex = re.sub(r"\\input\{(tables/[^}]+)\}", lambda m: (ROOT/"manuscript"/(m.group(1) + ".tex")).read_text(), tex)
    num = macros()
    return re.sub(r"\\([A-Za-z]+)(\{\})?", lambda m: num[m.group(1)] if m.group(1) in num else m.group(0), tex)


def command(m):
    name = m.group(1)
    return SYMBOLS[name] if name in SYMBOLS else m.group(0)


def math(m):
    s = m.group(1)
    s = re.sub(r"\{\\rm\s*([^}]*)\}", r"\1", s)
    s = re.sub(r"\\frac\{?(\d)\}?\{?(\d)\}?", r"\1/\2", s)
    s = re.sub(r"\\sqrt\{([^}]*)\}", lambda x: "√" + x.group(1) if len(x.group(1)) <= 2 else f"√({x.group(1)})", s).replace("\\bar\\chi", "χ̄")
    s = re.sub(r"\\([A-Za-z]+)\s*", lambda m: command(m) if m.group(1) in SYMBOLS else m.group(0).rstrip(), s)   # spaces in math mean nothing
    s = re.sub(r"\^\{([^}]*)\}", lambda x: "<sup>" + x.group(1) + "</sup>", s)
    s = re.sub(r"\^([^\s{<])", r"<sup>\1</sup>", s)
    s = re.sub(r"_\{([^}]*)\}", lambda x: "<sub>" + x.group(1) + "</sub>", s)
    s = re.sub(r"_([\w⋆])", r"<sub>\1</sub>", s)
    s = re.sub(r"\\mathrm\{([^}]*)\}|\\mathbf\{([^}]*)\}", lambda x: x.group(1) or x.group(2), s)
    return s.replace("{", "").replace("}", "")


def cite(m, bib):
    """citet -> Name (2010, 2020); citep -> (Name 2010; Other 2011): the same authors share one name, as natbib writes it."""
    groups = []
    for k in (k.strip() for k in m.group(2).split(",")):
        who, year = bib[k]
        if groups and groups[-1][0] == who:groups[-1][1].append(year)
        else:groups.append((who, [year]))
    if m.group(1) == "t":return "; ".join(f"{who} ({', '.join(ys)})" for who, ys in groups)
    return "(" + "; ".join(f"{who} {', '.join(ys)}" for who, ys in groups) + ")"


def tex_html(cap, lab, bib, where="a caption"):
    cap = re.sub(r"\\label\{[^}]*\}", "", cap).strip()
    cap = re.sub(r"(Figure|Figures|Section|Sections|Appendix|Table)~\\ref\{([^}]+)\}", lambda x: f"{x.group(1)} {lab.get(x.group(2), '?')}", cap)
    cap = re.sub(r"\\ref\{([^}]+)\}", lambda x: lab.get(x.group(1), "?"), cap)
    cap = re.sub(r"\\cite([tp])\{([^}]+)\}", lambda m: cite(m, bib), cap)
    cap = re.sub(r"\{?\\'\{?([A-Za-z])\}?\}?", lambda x: unicodedata.normalize("NFC", x.group(1) + "\u0301"), cap)   # T{\'o}th, Alfv\'en
    cap = cap.replace("\\'e", "é").replace("--", "–").replace("~", " ").replace("\\%", "%").replace("\\&", "&")
    cap = e(cap, quote=False)
    cap = re.sub(r"\$([^$]*)\$", math, cap)
    cap = re.sub(r"\\textit\{([^}]*)\}", r"<em>\1</em>", cap)
    cap = re.sub(r"\\tablenotemark\{(\w)\}", r"<sup>\1</sup>", cap)
    cap = cap.replace("\\,", " ").replace("\\ ", " ")
    cap = re.sub(r"\\([A-Za-z]+)", command, cap)
    cap = cap.replace("{}", "")
    left = re.findall(r"\\[A-Za-z]+|[{}$]", cap)
    if left:sys.exit(f"build_main_figures.py: LaTeX left in {where}: {sorted(set(left))}")
    return " ".join(cap.split())


def items():
    """The paper's figures and tables in its order: [("figure", number, stem, caption html) or ("table", number, html)]."""
    main = labels()
    aux = AUX.with_name("supplement.aux").read_text()
    supplement = dict(re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]*)\}", aux))
    bib, out = references(), []
    for path, own, other, prefix in (
        (TEX, main, supplement, "sup-"),
        (TEX.with_name("supplement.tex"), supplement, main, "main-"),
    ):
        lab = {**own, **{prefix+k: v for k, v in other.items()}}
        tex = expand(path.read_text())
        for kind, body in re.findall(r"\\begin\{(figure|deluxetable)\*?\}(.*?)\\end\{\1\*?\}", tex, re.S):
            label = re.search(r"\\label\{([^}]+)\}", body)[1]
            number = own[label]
            if kind == "figure":
                stem = re.search(r"\\includegraphics\[[^]]*\]\{([^}]+)\}", body)[1].removesuffix(".pdf")
                cap = tex_html(args(body, "\\caption")[0][0], lab, bib, label)
                out.append(("figure", number, stem, cap))
            else:
                out.append(("table", number, table_html(body, lab, bib, number)))
    return out


def table_html(body, lab, bib, num):
    """A deluxetable as an HTML table: caption above, column heads, rows (multicolumn rows as group headings, quad rows
    indented), comments and notes below."""
    where = f"Table {num}"
    cols = re.match(r"\s*\{([lcr]+)\}", body).group(1)
    cap = tex_html(args(body, "\\tablecaption")[0][0], lab, bib, where)
    head_rows = []          # one <tr> per row of \tablehead (rows split at \\; \multicolumn spans, \cline dropped)
    for line in re.split(r"\\\\", args(body, "\\tablehead")[0][0]):
        line = re.sub(r"\\cline\{[^}]*\}", "", line).strip()
        if not line:continue
        ths, i = [], 0
        for cell in (c.strip() for c in re.split(r"(?<!\\)&", line)):
            if cell.startswith("\\multicolumn"):
                n, _, text = args(cell, "\\multicolumn", 3)[0]
                ths.append(f'<th class="c" colspan="{n}">{tex_html(text, lab, bib, where)}</th>');i += int(n);continue
            h = args(cell, "\\colhead")[0][0] if "\\colhead" in cell else cell
            a = {"l": "", "c": "c", "r": "r"}[cols[i] if i < len(cols) else "l"];i += 1
            ths.append(f'<th class="{a}">{tex_html(h, lab, bib, where)}</th>')
        head_rows.append("<tr>" + "".join(ths) + "</tr>")
    data = body[body.index("\\startdata") + len("\\startdata"):body.index("\\enddata")]
    rows = []
    for row in (r.strip() for r in re.split(r"\\\\", data.replace("\\hline",""))):
        if not row:continue
        if row.startswith("\\multicolumn"):
            n, _, text = args(row, "\\multicolumn", 3)[0]
            rows.append(f'<tr class="group"><td colspan="{n}">{tex_html(text, lab, bib, where)}</td></tr>');continue
        cells = re.split(r"(?<!\\)&", row)
        tds = []
        i = 0
        for c in cells:
            if c.strip().startswith("\\multicolumn"):
                span, align, text = args(c, "\\multicolumn", 3)[0]
                tds.append(f'<td class="{align}" colspan="{int(span)}">{tex_html(text, lab, bib, where)}</td>')
                i += int(span)
                continue
            align = cols[i]
            i += 1
            cls = ("indent " if c.strip().startswith("\\quad") else "") + {"l": "", "c": "c", "r": "r"}[align]
            tds.append(f'<td class="{cls.strip()}">{tex_html(c, lab, bib, where)}</td>' if cls.strip() else f"<td>{tex_html(c, lab, bib, where)}</td>")
        if i!=len(cols):raise ValueError((where,row))
        rows.append("<tr>" + "".join(tds) + "</tr>")
    notes = [f"<strong>Note.</strong> {tex_html(c, lab, bib, where)}" for (c,) in args(body, "\\tablecomments")]
    notes += [f"<sup>{k}</sup> {tex_html(t, lab, bib, where)}" for k, t in args(body, "\\tablenotetext", 2)]
    return (f'<p class="cap"><strong>Table {num}.</strong> {cap}</p><div class="table-wrap"><table class="paper-tab"><thead>{"".join(head_rows)}'
            f'</thead><tbody>{"".join(rows)}</tbody></table></div>' + "".join(f'<p class="tab-notes">{n}</p>' for n in notes))


def table_card(num, inner):
    return (f'<article class="card paper-fig paper-table" id="table-{num}"><div class="fig-head"><span class="fig-no">T{num}</span>'
            f'<h3>Table {num}</h3></div>{inner}</article>')


# Each figure is shown at 2 screen pixels per point of its printed width, so its 7-9 pt lettering reads at 14-18 px, close to
# the captions' 17 px (lyxia, 2026-12-10: the lettering was too big and the captions too small, because the figures were
# stretched to the page's full width). Column-wide figures (3.4 in) sit beside their caption.
PX_PER_PT = 2.0
STYLE = """<style>
.ref-body{max-width:1100px;margin:16px auto;font:16px/1.5 var(--font)}
.ref-body input{position:absolute;opacity:0;width:1px;height:1px}
.ref-body label{cursor:pointer;display:inline-block;margin:3px 6px 3px 0;padding:8px 12px;border-radius:6px;border:1px solid var(--line);font:600 14px/1.4 var(--font)}
.ref-body input:checked+label{background:var(--ink);color:white}
.ref-body input:focus-visible+label{outline:3px solid #3982ac;outline-offset:2px}
.ref-body #grid-paper:checked~.ref-guide{display:none}
.ref-body .ref-guide{font-size:16px;color:var(--ink);line-height:1.5}
#conv-waves:checked~.conv-waves,#conv-shocks:checked~.conv-shocks,#conv-flows:checked~.conv-flows,#conv-all:checked~.conv-all{display:block}
#accuracy-reference,#figure-1,#figure-2{scroll-margin-top:90px}
.ref-body section{display:none}
.paper-fig[id],#test-problems,#reference-ranks{scroll-margin-top:90px}
#cost-paper:checked~.cost-paper,#cost-common:checked~.cost-common,#cost-own512:checked~.cost-own512,
#cost-families:checked~.cost-families,#cost-ranks:checked~.cost-ranks{display:block}
#grid-paper:checked~.grid-paper,#grid-256:checked~.grid-256,#grid-128:checked~.grid-128{display:block}
.ref-body .image-link,.ref-body img{display:block;width:100%;height:auto}
.ref-body .method-link{display:inline-block;margin:8px 0}
.ref-body p{margin:10px 0}

.paper-fig video.gallery-movie{display:block;width:100%;max-width:1500px;height:auto;border-radius:6px;border:1px solid var(--line);background:#fff}
.paper-fig .fig-pair{display:block}.paper-fig figure.ours{margin:0}
.paper-fig figcaption.cap{margin-top:14px;font:17px/1.6 var(--font);color:var(--ink);opacity:1;text-align:left;text-transform:none;letter-spacing:normal}
.paper-fig figure.narrow{display:flex;flex-wrap:wrap;gap:16px 32px;align-items:flex-start}
.paper-fig figure.narrow .image-link{flex:0 1 auto}.paper-fig figure.narrow figcaption.cap{flex:1 1 320px;margin-top:0;max-width:760px}
.paper-fig p.cap{margin:0 0 14px;max-width:1100px;font:17px/1.6 var(--font);color:var(--ink)}
.paper-fig p.tab-notes{margin:12px 0 0;max-width:1100px;font:15px/1.6 var(--font);color:var(--ink);opacity:.85}
.table-wrap{overflow-x:auto;max-width:100%}
.paper-tab{border-collapse:collapse;font:14px/1.45 var(--font);font-variant-numeric:tabular-nums;color:var(--ink)}
.paper-tab th{text-align:left;font-weight:600;padding:7px 12px;border-top:1.5px solid var(--ink);border-bottom:1px solid var(--ink);vertical-align:bottom}
.paper-tab td{padding:4px 12px;border-bottom:1px solid #edf0e9;vertical-align:top}.paper-tab tbody tr:last-child td{border-bottom:1.5px solid var(--ink)}
.paper-tab .c{text-align:center}.paper-tab .r{text-align:right}.paper-tab td.indent{padding-left:26px;white-space:nowrap}
.paper-tab tr.group td{padding-top:13px;font-style:italic;color:var(--muted);border-bottom:1px solid var(--line)}
</style>"""


def width_pt(pdf):
    """The printed width of a figure, in points (pdfinfo)."""
    out = subprocess.run(["pdfinfo", str(pdf)], capture_output=True, text=True, check=True).stdout
    return float(re.search(r"Page size:\s+([\d.]+) x", out).group(1))


def card(num, stem, cap):
    png, pdf = f"media/main-figures/{stem}.png", f"media/main-figures/{stem}.pdf"
    stamp = int((SITE/png).stat().st_mtime);px = round(width_pt(SITE/pdf)*PX_PER_PT)
    narrow = px < 700
    return (f'<article class="card paper-fig" id="figure-{num}"><div class="fig-head"><span class="fig-no">{num}</span><h3>Figure {num}</h3>'
            f'<a class="method-link" href="{pdf}">PDF <span>↓</span></a></div>'
            f'<div class="fig-pair"><figure class="ours{" narrow" if narrow else ""}"><a class="image-link" href="{png}?v={stamp}" style="width:{px}px;max-width:100%">'
            f'<img src="{png}?v={stamp}" alt="Figure {num}" loading="lazy"></a>'
            f'<figcaption class="cap"' + ("" if narrow else f' style="max-width:{px}px"') + f'><strong>Figure {num}.</strong> {cap}</figcaption></figure></div></article>')


GALLERY_CAPTION = ("Every test of the suite at its end time, from AthenaK's high-order setup (PPM4/HLLD/RK3): the planar tests at "
                   "512<sup>2</sup>, the 3D tests as the slice through the middle of the box at 256<sup>3</sup> (the Mach 9 decay from its "
                   "second-order setup, since the high-order one does not finish it). Each panel shows the quantity that shows the test "
                   "best: the density (on a log scale for the blasts and the turbulence), the field component B<sub>z</sub> on the Alfvén "
                   "waves, the field strength |B| on the field loops and the current sheet, and the current J<sub>z</sub> on GEM. The "
                   "colours are those of each family of tests on the test pages.")
GALLERY_MOVIE_CAPTION = ("<br><b>Video.</b> The 25 panels follow the paper’s lettering. The bar shows the fraction of each run’s "
                         "duration. The movie uses saved outputs at 128² to 384² for the planar tests and central slices at 256³ "
                         "for the 3D tests.")


# Figures for the site only (not in the paper): (paper figure they follow, file stem in paper_figures/, heading, caption)
# accuracy_time was the paper's Figure 9 until 2026-12-19 (lyxia: cut it from the paper, keep it on this page).
EXTRAS = [("8", "accuracy_time", "Accuracy versus time to accuracy",
           "Accuracy at 256<sup>2</sup> versus time to target. Vertically, we first measure the fractional error against the common "
           "reference of Figure 2(a). On each test we divide by the median error of second-order AthenaK, RAMSES and Athena++. We plot "
           "the median ratio over completed tests out of 14 planar tests. A value of 0.5 means half the baseline error. Horizontally, "
           "the target is the error of AthenaK PLM/HLLE at 256 cells per side. We plot time to target divided by the fastest time on "
           "each test, then the median over targets reached out of 17 tests. Filled circles use one H100 and open squares use 128 CPU "
           "cores. Larger symbols completed more planar tests.")]


def extra_card(stem, title, cap):
    png, pdf = f"media/main-figures/{stem}.png", f"media/main-figures/{stem}.pdf"
    stamp = int((SITE/png).stat().st_mtime);px = round(width_pt(SITE/pdf)*PX_PER_PT)
    return (f'<article class="card paper-fig" id="{stem.replace("_", "-")}"><div class="fig-head"><span class="fig-no">site only</span><h3>{title}</h3>'
            f'<a class="method-link" href="{pdf}">PDF <span>↓</span></a></div>'
            f'<div class="fig-pair"><figure class="ours"><a class="image-link" href="{png}?v={stamp}" style="width:{px}px;max-width:100%">'
            f'<img src="{png}?v={stamp}" alt="{title}" loading="lazy"></a>'
            f'<figcaption class="cap" style="max-width:{px}px"><strong>{title}.</strong> {cap}</figcaption></figure></div></article>')


# Run figure1_reference.py to regenerate the matched panels and their table.
REFERENCE_GRIDS = (256, 128)


def reference_card(num, cap):
    """Figure 2 (paper: accuracy_reference_256, scripts/figure1_reference.py) with the same comparison at 128^2 as a second
    view (lyxia, 2026-12-17: the paper now shows both references; the old common-reference-only figure is gone)."""
    base = 'media/main-figures'
    out = [f'<article class="card paper-fig ref-pair" id="figure-{num}">',
           f'<div class="fig-head" id="accuracy-reference"><span class="fig-no">Figure {num}</span><h3>Common reference vs. each setup’s own finest grid</h3>'
           f'<a class="method-link" href="{base}/reference_pairs.csv" download>Paired values (CSV) ↓</a></div>',
           f'<div class="ref-body" role="group" aria-label="Figure {num} view">']
    for n in REFERENCE_GRIDS:
        out.append(f'<input type="radio" id="grid-{n}" name="ref-grid" {"checked" if n == 256 else ""}>'
                   f'<label for="grid-{n}">{n}²{" (paper)" if n == 256 else ""}</label>')
    out.append('<p class="ref-guide"><b>Left</b> · Error against the analytic target or AthenaK at 4096². '
               '<b>Right</b> · Difference from the same setup at 512², averaged onto the selected grid.</p>')
    for n in REFERENCE_GRIDS:
        stem = f'accuracy_reference_{n}'
        img = f'{base}/{stem}.png?v={int((MEDIA/(stem+".png")).stat().st_mtime)}'
        out.append(f'<section class="grid-{n}"><a class="method-link" href="{base}/{stem}.pdf">{n}² PDF ↓</a>'
                   f'<a class="image-link" href="{img}"><img loading="lazy" src="{img}" alt="Fractional errors at {n}² against a common reference and the same setup at 512²"></a>'
                   + (f'<p class="cap"><strong>Figure {num}.</strong> {cap}</p>' if n == 256 else '') + '</section>')
    return ''.join(out) + '</div></article>'


# Each additional view is generated from the saved measurements by figure2_tests.py.
CONVERGENCE = {
    "waves": ("Waves and field loop", "Grey lines show first-, second- and fourth-order convergence on the waves."),
    "shocks": ("Shock tubes and blasts", "Tóth’s test measures the mean absolute fractional departure of the normal magnetic field between the shocks."),
    "flows": ("Vortices, shear and reconnection", "KH denotes Kelvin–Helmholtz. The current sheet is sensitive to the choice of reference."),
}


def convergence_card(num, cap):
    base = "media/main-figures"
    views = {**CONVERGENCE, "all": ("Original paper figure", cap)}
    out = [f'<article class="card paper-fig" id="figure-{num}"><div class="fig-head"><span class="fig-no">Figure {num}</span>'
           '<h3>How does the error change with resolution?</h3></div>'
           f'<div class="ref-body" role="group" aria-label="Figure {num} test group">']
    for key, (title, _) in views.items():
        checked = " checked" if key == "waves" else ""
        out.append(f'<input type="radio" id="conv-{key}" name="convergence"{checked}>'
                   f'<label for="conv-{key}">{title}</label>')
    for key, (title, caption) in views.items():
        stem = f"convergence_{key}"
        img = f'{base}/{stem}.png?v={int((MEDIA/(stem+".png")).stat().st_mtime)}'
        if key != "all":
            caption = "End-time relative L₁ error against cells per side. The dashed blue curve is second-order AthenaK. " + caption
        out.append(f'<section class="conv-{key}"><a class="method-link" href="{base}/{stem}.pdf">{title} PDF ↓</a>'
                   f'<a class="image-link" href="{img}"><img loading="lazy" src="{img}" alt="Convergence for {title.lower()}"></a>'
                   f'<p class="cap">{caption}</p></section>')
    return ''.join(out) + '</div></article>'


def gallery_card(num=None, paper_cap=None):
    """The test problems: since 2026-12-17 the paper's Figure 1 (test_gallery.pdf, 5 x 5 with Toth's tube; its PNG is the
    movie's poster) with the movie of 25 of them (scripts/test_gallery_movie.py); before that a card above the figures."""
    png = SITE/"media"/"main-figures"/"test_gallery.png"
    if not png.is_file():return ""
    stamp = int(png.stat().st_mtime);src = f"media/main-figures/test_gallery.png?v={stamp}"
    mp4 = png.with_suffix(".mp4")
    if mp4.is_file():                         # the movie (scripts/test_gallery_movie.py), the still as its poster and a link
        vsrc = f"media/main-figures/test_gallery.mp4?v={int(mp4.stat().st_mtime)}"
        body = (f'<video class="gallery-movie" controls loop muted playsinline preload="metadata" poster="{src}" '
                f'aria-label="Evolution of the test problems, with the two static blast panels described below"><source src="{vsrc}" type="video/mp4"></video>')
        cap = (f"<strong>Figure {num}.</strong> {paper_cap}" if num else GALLERY_CAPTION) + " " + GALLERY_MOVIE_CAPTION \
            + f' <a href="{src}">The still at the end time</a>.'
    else:
        body = f'<a class="image-link" href="{src}"><img src="{src}" alt="Every test problem at its end time" loading="lazy"></a>'
        cap = f"<strong>Figure {num}.</strong> {paper_cap}" if num else GALLERY_CAPTION
    head = f'<span class="fig-no">Figure {num}</span>' if num else ""
    return (f'<article class="card paper-fig" id="figure-{num}"><div class="fig-head" id="test-problems">{head}<h3>The test problems</h3>'
            + (f'<a class="method-link" href="media/main-figures/test_gallery.pdf">PDF <span>↓</span></a>' if num else "") + '</div>'
            f'<div class="fig-pair"><figure class="ours">{body}<figcaption class="cap" style="max-width:1100px">{cap}</figcaption></figure></div></article>')


def render(main_html, registry):
    nav = "".join(f'<a href="{e(t["page"])}"' + (' aria-current="page"' if t["id"] == PAGE["id"] else "") + f'><span>{t["number"]}</span>{e(t["nav"])}</a>' for t in registry)
    return f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="color-scheme" content="light"><meta name="description" content="Every figure and table of our MHD comparison paper, in order, with its caption.">
<title>Main figures · MHD Field Notes</title><link rel="stylesheet" href="style.css">{STYLE}</head>
<body data-test="main-figures"><a class="skip-link" href="#main">Skip to the figures and tables</a>
<header class="masthead"><a class="brand" href="index.html"><span class="brand-mark">∿</span><span>MHD <strong>FIELD NOTES</strong></span></a><div class="masthead-meta"><span class="live-dot"></span>LOCAL RESEARCH NOTEBOOK <span class="separator">/</span> MAIN FIGURES</div></header>
<nav class="test-nav" aria-label="Physics tests">{nav}</nav>
<main id="main">{main_html}</main>
<footer><span>Figures by scripts/manuscript_figures.py; page by scripts/build_main_figures.py.</span><span>Built {datetime.now().astimezone().strftime("%Y-%m-%d %H:%M")}</span></footer>
</body></html>'''


def cost_card(num, cap, stem):
    base = "media/main-figures"
    def views(group, options):
        buttons, panels = [], []
        for i, (key, label, caption) in enumerate(options):
            stem = "work_precision" if key == "paper" else "cost_" + key
            url = f"{base}/{stem}"
            img = f"{url}.png?v={int((MEDIA/(stem+'.png')).stat().st_mtime)}"
            buttons.append(f'<input type="radio" id="cost-{key}" name="{group}" {"checked" if not i else ""}>'
                           f'<label for="cost-{key}">{label}</label>')
            panels.append(f'<section class="cost-{key}"><a class="method-link" href="{url}.pdf">{label} PDF ↓</a>'
                          f'<a class="image-link" href="{img}"><img loading="lazy" src="{img}" alt="{group} · {label}"></a>'
                          f'<p class="cap">{caption}</p></section>')
        return ''.join(buttons + panels)

    if stem == "work_precision":
        matched = ('Both matched views use the same runs through 256² on 16 planar tests. The 512² runs supply the '
                   'self-reference. The dotted line stays at '
                   'AthenaK PLM/HLLE’s 256² error against the common reference.')
        curves = views("Cost versus error", [
            ("paper", "Paper · 17 tests", f"<strong>Figure {num}.</strong> {cap}"),
            ("common", "Matched · Common reference", "<strong>Agreement with a shared benchmark.</strong> Each run is compared with the analytic target or AthenaK at 4096². " + matched),
            ("own512", "Matched · Own 512²", "<strong>Consistency under refinement.</strong> Each run is compared with its own setup’s 512² solution averaged onto the coarser grid. A bias shared by both grids can cancel. " + matched)])
        return f"""<article class="card paper-fig ref-pair" id="figure-{num}">
        <div class="fig-head"><span class="fig-no">Figure {num}</span><h3>Cost versus error</h3>
        <a class="method-link" href="#reference-ranks">Compare rankings ↓</a></div>
        <div class="ref-body" role="group" aria-label="Cost versus error">{curves}
        <a href="{base}/reference_cost.csv" download>Matched measurements (CSV) ↓</a></div></article>"""
    ranks = views("Rank by relative cost", [
        ("ranks", "All eligible setups · Paper", f"<strong>Figure {num}.</strong> {cap}"),
        ("families", "One per code family", "Each line follows the highest-ranked setup in its family under the common reference. We keep that setup fixed on the right. The CT and GLM prototypes appear separately."),
    ])
    return f"""<article class="card paper-fig ref-pair" id="figure-{num}">
    <div class="fig-head" id="reference-ranks"><span class="fig-no">Figure {num}</span><h3>How much does the reference change the ranking?</h3></div>
    <div class="ref-body" role="group" aria-label="Ranking comparison">{ranks}
    <details><summary>How we calculate cost and rank</summary>
    <p>We score 27 of 39 setups across all 16 planar tests. Each qualifies by reaching the target under both references on at least 12 of the same tests.</p>
    <p>We interpolate in log error and log time, using seconds on one H100 or 128 CPU cores. If the coarsest grid suffices, its time is an upper bound. Missing or unreached targets count as infinite cost.</p>
    <p>For each test and reference we divide time by the fastest qualifying setup’s time. Cost is the median of those 16 ratios. Both views use the same pool for normalization. Ranks use unrounded values.</p></details>
    <p><a href="{base}/reference_ranks.csv" download>Rankings (CSV) ↓</a> · <a href="{base}/reference_targets.csv" download>Times and target status (CSV) ↓</a></p></div></article>"""


def main():
    MEDIA.mkdir(parents=True, exist_ok=True)
    found = items();figs = [x for x in found if x[0] == "figure"];tabs = [x for x in found if x[0] == "table"]
    stems = [f[2] for f in figs] + [x[1] for x in EXTRAS]
    stems.extend(f"accuracy_reference_{n}" for n in REFERENCE_GRIDS if f"accuracy_reference_{n}" not in stems)
    stems.extend(["cost_common", "cost_own512", "cost_families", "configuration_wave"])
    for stem in stems:
        pdf = ROOT/"paper_figures"/f"{stem}.pdf"
        shutil.copyfile(pdf, MEDIA/f"{stem}.pdf")
        # a fixed width in pixels, so the column-width figures are as sharp as the full-width ones (150 dpi gave them ~500 px)
        subprocess.run(["pdftoppm", "-scale-to-x", "2400", "-scale-to-y", "-1", "-png", "-singlefile", str(pdf), str(MEDIA/stem)], check=True)
    for name in ("configuration-wave", "configuration-pilots", "configuration-sensitivity", "configuration-pairs", "configuration-health", "configuration-review", "planar-start", "mhdale-kh-publication", "mhdale-kh-pairs", "mhdale-kh-remap-cost-128", "mhdale-paper-audit", "mhdale-boost-repeat"):
        shutil.copyfile(ROOT/"docs"/(name+".csv"), MEDIA/(name+".csv"))
    ns = sum(str(f[1]).startswith("S") for f in figs)
    nt = sum(str(t[1]).startswith("S") for t in tabs)
    count = f"{len(figs)-ns} figures · {len(tabs)-nt} tables · Supplement ({ns} figures, {nt} tables)"
    head = (f'<div class="page-heading"><div><div class="eyebrow"><span>Main figures</span><span class="badge">{count}</span></div>'
            f'<h1>The figures and tables of the paper</h1></div></div>')
    registry = json.loads((SITE/"tests.json").read_text());page = dict(PAGE, status=count)
    registry = [page if t["id"] == PAGE["id"] else t for t in registry] if any(t["id"] == PAGE["id"] for t in registry) else [page] + registry
    (SITE/"tests.json").write_text(json.dumps(registry, ensure_ascii=False, indent=2) + "\n")
    body = ""
    for x in found:
        if x[1] == "S1" and x[0] == "table":body+='<h2 id="supplement">Supplementary figures and tables</h2>'
        if x[0] == "figure" and x[2] in ("convergence_waves","work_precision"):
            anchor="analysis-02-convergence" if x[2]=="convergence_waves" else "analysis-03-cost"
            body+=f'<span id="{anchor}"></span>'
        if x[0] == "figure" and x[2] == "test_gallery":
            body += gallery_card(x[1], x[3])
        elif x[0] == "figure" and x[2] == "accuracy_reference_256":
            body += reference_card(x[1], x[3])
        elif x[0] == "figure" and x[2] in ("work_precision", "cost_ranks"):
            body += cost_card(x[1], x[3], x[2])
        else:
            body += card(x[1], x[2], x[3]) if x[0] == "figure" else table_card(x[1], x[2])
        if x[0] == "table" and str(x[1]) == "2":
            body += ('<aside class="card"><div class="ref-body"><b>Coverage and robustness.</b> '
                     'GIZMO’s 2D startup drops the prescribed vertical velocity on four tests. They count toward completion only. '
                     'Excluding the B = 50 blast swaps the two leading single-precision RAMSES II setups. '
                     'Requiring positive pressure at all saved times gives the same leading pair because the target-setting blast also fails that check.<br>'
                     '<a href="media/main-figures/configuration-review.csv">Setup audit</a> · '
                     '<a href="media/main-figures/configuration-sensitivity.csv">Ranking sensitivity</a> · '
                     '<a href="media/main-figures/configuration-pairs.csv">Matched changes</a> · '
                     '<a href="media/main-figures/configuration-health.csv">State checks</a> · '
                     '<a href="media/main-figures/planar-start.csv">Initial states</a> · '
                     '<a href="media/main-figures/configuration-pilots.csv">Pilot results</a><br>'
                     'On both Alfvén waves the stock field returns close to the exact solution after one period, '
                     'hiding much larger errors during propagation. An experimental build retains the vertical velocity. '
                     'These controls are separate from the rankings. '
                     '<a href="media/main-figures/configuration_wave.pdf">Wave histories (PDF)</a> · '
                     '<a href="media/main-figures/configuration-wave.csv">Data</a></div></aside>')
        if x[0] == "figure" and x[2] == "ale_kh":
            body += ('<aside class="card"><div class="ref-body"><b>How to read the comparison.</b> '
                     'The 30-output mean against AthenaK fell from 32.25% to 2.71% with viscosity off. '
                     'Panel (b) uses only the five times shared with the other codes. The lower error at the same grid size '
                     'does not establish a speed advantage. The suite rankings retain the fixed presets and exclude '
                     'MHD-ALE runs that failed the internal energy check.<br>'
                     '<a href="media/main-figures/mhdale-kh-publication.csv">Errors and ranks</a> · '
                     '<a href="media/main-figures/mhdale-kh-pairs.csv">128² boost check</a> · '
                     '<a href="media/main-figures/mhdale-kh-remap-cost-128.csv">128² remap timings</a> · '
                     '<a href="media/main-figures/mhdale-paper-audit.csv">Run audit</a></div></aside>')
        if x[0] == "figure" and x[2] == "kh_frame_spectra":
            body += ('<aside class="card"><div class="ref-body"><b>How closely do the fields agree?</b> '
                     'At 256² the 16-rank MHD-ALE pair shown here differed by 40.4% in the magnetic vector field. '
                     'An eight-rank repeat retained 98.9% of the unboosted magnetic energy, yet the fields differed '
                     'by 46.6%. At each point we take the magnitude of the vector difference, then divide the sum '
                     'by the sum of the unboosted field magnitudes. The unboosted fields differed by 8.6% across '
                     'allocations. <a href="media/main-figures/mhdale-boost-repeat.csv">Paired measurements</a></div></aside>')
        if x[0] == "figure" and x[2] == "enzo_2d":
            body += ('<aside class="card"><div class="ref-body"><b>Follow-up on Orszag–Tang at 128².</b> '
                     'With faster Dedner cleaning, Enzo gained 6.87% in total energy. To land on the output at t = 0.425, '
                     'it took a step about 5,700 times shorter than the next one. The cleaning speed scales inversely with the step. '
                     'Restarting from t = 0.4 and moving the next output to 0.4251 kept pressure positive at all saved times. '
                     'Forcing a similarly short step with the original cleaning coefficient also produced negative pressures. '
                     'The output schedule and the cleaning algorithm interact.</div></aside>')
        body += "".join(extra_card(stem, title, cap) for after, stem, title, cap in EXTRAS if x[0] == "figure" and str(x[1]) == after)
    first = any(x[0] == "figure" and x[2] == "test_gallery" for x in found)       # in the paper: no separate card on top
    # Stamp every linked asset by content so a replaced PDF, poster or movie
    # and its caption stay in sync across browser caches and repeat builds.
    versions = {}
    def version(m):
        url = m[1]
        if url not in versions:
            versions[url] = hashlib.sha256((SITE/url).read_bytes()).hexdigest()[:12]
        return url+"?v="+versions[url]
    body = re.sub(r'(media/main-figures/[\w.-]+)(?:\?v=\d+)?', version, body)
    (SITE/PAGE["page"]).write_text(render(head + ("" if first else gallery_card()) + body, registry))
    print(f"Main figures: {count}; {SITE/PAGE['page']}")


if __name__ == "__main__":
    main()
