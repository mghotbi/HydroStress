#!/usr/bin/env python3
"""Figure 4f. Domestication classes and treatment-specific rhizosphere taxa.

Install: python3 -m pip install numpy matplotlib
Run:     python3 04_fig4f_panel.py
Options: python3 04_fig4f_panel.py --help
To place class colours outside the taxa, use --class-ring outer.
Outputs: PDF, SVG, PNG and a single offline interactive HTML file.

The two rings on the right show host class and taxon. Each class sector
uses the exact angle of its ribbon. No class-specific rescaling is applied.
Read the two sectors for each taxon clockwise, control followed by flooding.
The printed percentages are means across the seven class means.

The default plot uses the full-precision class means embedded at the end of
this file. Use --csv results/fig4f_class_means.csv to substitute a table with the
same nine taxa, seven classes and two treatments. The default settings need no
external data files. Edit the treatment colours and opacity below to customise the plot.

Tested with Python 3.12, NumPy 2.3.5 and Matplotlib 3.10.8. Liberation Sans
matches the original PDF. Arial or DejaVu Sans is used if unavailable.
"""
import argparse
import csv
import json
from math import cos, radians, sin, tan
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import to_rgb
from matplotlib.path import Path as Curve
from matplotlib.patches import Circle, FancyBboxPatch, PathPatch, Rectangle, Wedge

# Labels and ordering, clockwise on the right and top to bottom on the left.
classes = "WP WR ML AL IL MI CH".split()
taxa = ("Bacillus Gaiella 67-14 Trichocladium Ascobolus Humicola "
        "Acidovorax Agromyces Variovorax").split()
treatments = ["control", "flooding"]
markers = ["16S", "ITS", "acdS"]

# Plot colours. The order follows the labels above.
cc = ["#1F5A4E", "#3F8F78", "#86B88F", "#CDBB6A", "#E0994A", "#C96A35", "#9C3B26"]
# Shared treatment colours for ribbons, inner bands and legend.
CONTROL_COLOR = "#9F9D98"   # warm grey
FLOODING_COLOR = "#003FAD"  # cobalt blue
RIBBON_OPACITY = 0.855      # 0 = transparent, 1 = opaque
tc = [CONTROL_COLOR, FLOODING_COLOR]
taxon_col = [
    "#F3B75A", "#B8701A", "#5E3608",  # 16S rRNA gene
    "#CFC9E8", "#8C7DC0", "#3F007D",  # ITS
    "#F6B2DC", "#C2479F", "#6B1A60",  # acdS
]
ink = "#152530"
CURVE_FACTOR = 0.51
W = 170 / 25.4 * 72   # 170 mm, expressed in typographic points
O = np.array([171., 174.])
r = 133.              # Unchanged radius at the ribbon endpoints
CLASS_BAND = 4.5      # Segmented class band on the taxon side, in points
TAXON_BAND = 14.6     # Taxon band, in points
R = r + CLASS_BAND + 3.5 + TAXON_BAND  # The left class arcs span r to R
span = 136.           # Degrees available per side after subtracting the gaps

available_fonts = {item.name for item in font_manager.fontManager.ttflist}
FONT = next(name for name in ["Liberation Sans", "Arial", "DejaVu Sans"]
            if name in available_fonts)
matplotlib.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "svg.hashsalt": "HydroStress_Circle5", "font.family": FONT,
    "axes.unicode_minus": True,
})


def read_means(csv_file=None):
    """Return percentages indexed by treatment, taxon, then host class."""
    if csv_file is None:
        data = np.array(CLASS_MEANS, dtype=float)
    else:
        data = np.full((2, len(taxa), len(classes)), np.nan)
        with Path(csv_file).open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream):
                j = taxa.index(row["Taxon"].strip())
                k = classes.index(row["Class"].strip())
                if "Marker" in row and row["Marker"].strip() != markers[j // 3]:
                    raise ValueError(f"Incorrect marker for {taxa[j]}")
                if not np.isnan(data[0, j, k]):
                    raise ValueError(f"Duplicate row for {taxa[j]} and {classes[k]}")
                data[:, j, k] = float(row["Control_pct"]), float(row["Flooding_pct"])
    if data.shape != (2, 9, 7) or not np.isfinite(data).all():
        raise ValueError("Provide both percentages for all 63 taxon and class pairs.")
    if (data < 0).any() or (data > 100).any() or data.sum() == 0:
        raise ValueError("Percentages must fall between 0 and 100 with at least one positive value.")
    return data


def setup(height):
    global ax, fig
    fig = plt.figure(figsize=(W / 72, height / 72), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(height, 0)
    ax.axis("off")


def save(stem, dpi):
    """Write editable vector files and a high-resolution raster version."""
    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    metadata = {"Title": "Rhizosphere taxa in control and flooded soils",
                "Creator": "HydroStress"}
    fig.savefig(stem.with_suffix(".pdf"), metadata=metadata)
    svg = stem.with_suffix(".svg")
    fig.savefig(svg)
    source = svg.read_text(encoding="utf-8")
    svg.write_text(source.replace("font-family: 'Liberation Sans';",
                                  "font-family: 'Liberation Sans', Arial, sans-serif;"),
                   encoding="utf-8")
    fig.savefig(stem.with_suffix(".png"), dpi=dpi)
    plt.close(fig)


def label(x, y, s, size=8.5, b=False, i=False, al="center", color=ink, angle=0, idx=None):
    text = ax.text(x, y, s, ha=al, va="center", c=color, fontsize=size,
                   fontstyle="italic" if i else "normal",
                   fontweight="bold" if b else "normal", zorder=11, rotation=angle)
    if idx:
        text.set_gid(idx)


def rule(x0, x1, y, c="#b6c0c6", w=.5):
    ax.plot([x0, x1], [y, y], color=c, lw=w, solid_capstyle="butt", zorder=10)


def heading(j):
    return ["16S rRNA gene", "ITS", "acdS"][j]


def class_ink(k):
    return "#112c30" if k in (2, 3, 4) else "#ffffff"


# Positive angles run clockwise in these page coordinates.
def point(radius,theta):
    return O+radius*np.array([cos(radians(theta)),sin(radians(theta))])


def tangent(theta):
    return np.array([-sin(radians(theta)),cos(radians(theta))])


def segment(theta0,theta1,radius):
    # Approximation of a short circular arc with exactly located ends.
    k=4/3*radius*tan(radians(theta1-theta0)/4)
    p,q=point(radius,theta0),point(radius,theta1)
    return [p+k*tangent(theta0),q-k*tangent(theta1),q]


def sector(rad0,rad1,u,v,colour,idx,edge=True,z=6):
    lo,hi=sorted([u,v])
    pp=Wedge(O,rad1,lo,hi,width=rad1-rad0,fc=colour,ec=(np.array(to_rgb(colour))*.57 if edge else 'none'),lw=.48 if edge else 0,zorder=z,joinstyle='round')
    pp.set_gid(idx)
    ax.add_patch(pp)


def bridge(p1,p2,shrink):
    return [O+(p1-O)*shrink,O+(p2-O)*shrink,p2]


def ribbon(sa,sb,ta,tb,t,j,k,shrink):
    """Connect source and target arcs of identical angular length."""
    if sa == sb:
        return
    p=point(r,sa)
    q=point(r,ta)
    a=point(r,tb)
    b=point(r,sb)
    pts=[p]+bridge(p,q,shrink)+segment(ta,tb,r)+bridge(a,b,shrink)+segment(sb,sa,r)
    path=Curve(pts+[pts[0]],[1]+[4]*12+[79])
    h=r*radians(tb-ta)
    item=PathPatch(path,fc=tc[t],ec='white',linewidth=min(.245,h*.101),alpha=RIBBON_OPACITY,zorder=3-.008*h,joinstyle='round')
    item.set_gid(f'ribbon_{t}_{j}_{k}')
    ax.add_patch(item)


def class_slots(a,angle_scale):
    """Assign the seven host-class sectors on the left side of the circle."""
    q=-94.
    cstart=[]
    for k in range(7):
        length=angle_scale*a[:,:,k].sum()
        cstart.append(q)
        sector(r,R,q,q-length,cc[k],f'host_1_{k}')
        label(*point((r+R)/2,q-length/2),classes[k],10.25,True,color=class_ink(k),idx=f'host_0_{k}')
        q-=length+6.
    assert abs(q+6+266)<1e-8
    return np.array(cstart)


def surface_key(x,y,j):
    b=FancyBboxPatch((x,y-4.2),16.7,8.4,boxstyle='round,pad=0,rounding_size=1.1',fc=taxon_col[j],ec=np.array(to_rgb(taxon_col[j]))*.65,lw=.5,zorder=8)
    b.set_gid(f'taxonkey_{j}')
    ax.add_patch(b)


def wave_key(x,y,t):
    top=[(x,y-5.8),(x+11,y-5.8),(x+17,y+.2),(x+28,y+.2)]
    pts=top+[(u,v+5.6) for u,v in top[::-1]]+top[:1]
    b=PathPatch(Curve(pts,[1,4,4,4,2,4,4,4,79]),fc=tc[t],ec='none',alpha=RIBBON_OPACITY)
    b.set_gid(f'treatmentkey_{t}')
    ax.add_patch(b)


def legend(sc):
    xl=370.
    xr=W-6.5
    for m in range(3):
        y=14.5+62*m
        label(xl,y,heading(m),10.75,True,m==2,al='left')
        rule(xl,xr,y+7,'#a2afb5',.55)
        for q in range(3):
            j=3*m+q
            yc=y+16.8+q*14.05
            surface_key(xl+1.4,yc,j)
            label(xl+24,yc,taxa[j],10.,i=j!=2,al='left',idx=f'taxon_{j}')
    label(xl,201,'Domestication class',10.2,True,al='left')
    rule(xl,xr,208,'#a2afb5',.55)
    for k in range(7):
        x=xl+(k+.5)*(xr-xl)/7
        chip=Rectangle((x-7.1,213),14.2,7.8,fc=cc[k],ec="none")
        chip.set_gid(f"domkey_{k}")
        ax.add_patch(chip)
        label(x,227.5,classes[k],8.2,True,color=ink,idx=f"domlabel_{k}")
    label(xl,245,'Treatment' ,10.75,True,al='left')
    rule(xl,xr,252,'#a2afb5',.55)
    for t in (0,1):
        y=262.8+t*15.4
        wave_key(xl+1.5,y,t)
        label(xl+36,y,treatments[t].title(),10.,al='left',idx=f'treatmentlabel_{t}')
    label(xl,298.3,'Ribbon width',10.75,True,al='left')
    rule(xl,xr,305.3,'#a2afb5',.55)
    for l,v in enumerate([5,10,20]):
        y=315.5+12.6*l
        item=Rectangle((xl+1.5,y-v*sc/2),36,v*sc,fc='#829098',ec='none')
        item.set_gid(f'widthkey_{v}')
        ax.add_patch(item)
        label(xl+45,y,str(v)+'%',9.35,al='left')


def external(theta,value,j,t):
    """Use leader lines for the small sectors in the original dataset."""
    here=point(R+2.2,theta)
    bend=point(R+7,theta)
    x,y=bend
    align='left'
    if (j,t)==(8,0):
        x+=12
        y+=1
    elif (j,t)==(8,1):
        x-=14
        y+=3
        align='right'
    else:
        x+=3.8
        if j==5 and t==1:y+=2
    ax.plot([here[0],bend[0],x],[here[1],bend[1],y],lw=.56,c='#65747b',zorder=8,solid_capstyle='round',gid=f'lead_{t}_{j}')
    label(x+(2.2 if align=='left' else -2.2),y,value,8.95,True,al=align,idx=f'mean_{t}_{j}')


def draw(a, stem, dpi=600, shrink=CURVE_FACTOR, class_ring="inner"):
    """Draw the two arcs per taxon in control, flooding order."""
    setup(361.)
    # The class band meets each ribbon directly, with a slim treatment line
    # between the class and taxon rings. The alternative puts classes outside.
    if class_ring == "inner":
        band_in, band_out = r, r + CLASS_BAND
        accent = band_out + 0.65
        taxon_inner, taxon_outer = accent + 2.85, R
    elif class_ring == "outer":
        accent = r
        taxon_inner, taxon_outer = r + 2.7, R - CLASS_BAND - 0.8
        band_in, band_out = R - CLASS_BAND, R
    else:
        raise ValueError("class_ring must be inner or outer")
    ax.set_aspect('equal')
    ax.add_patch(Circle(O,R+1.75,fc='none',ec='#b5c1c6',lw=.49,zorder=4))
    # A single angular scale preserves every class-by-taxon percentage.
    angle_scale=span/a.sum()
    sc=r*radians(angle_scale)
    start=class_slots(a,angle_scale)
    end=start-a.sum((0,1))*angle_scale
    # The two sides use the same scale. The small gaps separate treatments,
    # taxa and markers. Read the ribbon widths at the inner circumference.
    theta=-86.
    for j in range(9):
        for t in range(2):
            length=angle_scale*a[t,j].sum()
            mid=theta+length/2
            sector(taxon_inner,taxon_outer,theta,theta+length,taxon_col[j],f'taxonbar_{t}_{j}')
            sector(accent,accent+2.10,theta,theta+length,tc[t],f'treat_{t}_{j}',False,7)
            # The displayed number is the unweighted mean of seven classes.
            txt='%.1f'%a[t,j].mean()
            # Retain horizontal labels. Four values fit inside the slim arcs.
            if a[t,j].mean() >= 8 and abs(mid) > 37:
                colour='white' if j==7 else ink
                label(*point((taxon_inner+taxon_outer)/2,mid),txt,9.,True,color=colour,idx=f'mean_{t}_{j}')
            else:
                external(mid,txt,j,t)
            pos=theta
            for k in range(7):
                delta=a[t,j,k]*angle_scale
                ribbon(start[k],start[k]-delta,pos,pos+delta,t,j,k,shrink)
                if delta > 0:
                    sector(band_in,band_out,pos,pos+delta,cc[k],f'classband_{t}_{j}_{k}',False,7)
                start[k]-=delta
                pos+=delta
            assert np.isclose(pos,theta+length)
            theta=pos
            if t==0:theta+=.9
        if j<8:theta+=6.6 if j%3==2 else 2.45
    assert np.allclose(start,end) and np.isclose(theta,86.)
    legend(sc)
    label(7.,13.,'f',12.5,True,al='left',idx='panel_letter')   # panel letter, as a-e in Fig. 4
    save(stem, dpi)
    write_explorer(stem, a, class_ring)

# Full-precision class percentages for this exact figure. Each percentage
# uses all reads of the corresponding marker in a pot. After excluding
# libraries with <1,000 reads, pot percentages were averaged within each
# genotype and treatment, then genotype means equally within each class.
# Rows follow the nine taxa above. Columns: WP, WR, ML, AL, IL, MI, CH.
CLASS_MEANS = [
    [  # Control
        # Bacillus
        [9.068042882145212, 9.003944800708364, 8.739386113306622, 8.700224230228283,
         8.138028945499768, 7.646160070862602, 8.278459909430394],
        # Gaiella
        [4.6564718306395445, 4.575670760434296, 4.290411557302005, 4.22846274583398,
         4.321338889492322, 4.138851564811891, 4.455634612931958],
        # 67-14
        [3.5830514195606398, 3.3279286313333527, 3.124917050067179, 3.1942822714142576,
         3.3371415875687944, 3.2945626932880443, 3.4246177081321334],
        # Trichocladium
        [19.931314871513415, 28.630466362719552, 3.3544759828164263, 5.099630806649462,
         8.481957076399782, 12.148225297758694, 7.54526405654279],
        # Ascobolus
        [1.6088211375287016, 2.0399885283154733, 7.5443765099950655, 6.189545397250358,
         7.063377807671416, 4.989551702200725, 2.462594226423253],
        # Humicola
        [1.4397978043388382, 1.0139032007983046, 0.8576180608401677, 1.8067434886952631,
         1.525436411012678, 3.1494216144685674, 0.934120545707799],
        # Acidovorax
        [16.196942588757665, 16.80138847307055, 16.15153038122429, 19.23495461354305,
         24.798376316679327, 15.863010516902355, 12.945484549728405],
        # Agromyces
        [5.149406971436921, 5.137270657504983, 4.082017956128089, 9.612670278636383,
         3.7394160179801617, 4.196946108499762, 4.061141886592265],
        # Variovorax
        [4.861029856187555, 1.8030573249422823, 3.855902351989071, 5.542900293474724,
         6.2122353103527255, 2.692177477587711, 3.4401857528865096],
    ],
    [  # Flooding
        # Bacillus
        [10.231527234031748, 10.28580949340681, 11.237362863217546, 9.950880228767847,
         10.192317695779552, 12.481687522798309, 13.408615459232424],
        # Gaiella
        [5.065499558120843, 4.916161573218394, 5.146983154974095, 4.804438077386381,
         5.319236067588604, 5.839211169382707, 5.742407473762842],
        # 67-14
        [3.7960070998181408, 3.9370281402774943, 3.754296107150051, 3.6799467366883745,
         4.047101590969789, 4.186981694177526, 4.558426119485824],
        # Trichocladium
        [3.295616109950779, 3.382000735305976, 1.849286118443713, 2.048309395304466,
         2.521275705633345, 4.037178623578701, 2.9479879199279466],
        # Ascobolus
        [0.12929575334052268, 0.37403126065648284, 0.7248302887273548, 1.0568794970167084,
         0.0, 0.7997460829324589, 1.4471541382676325],
        # Humicola
        [2.076105724945605, 2.9609560933245773, 1.5937461505401866, 3.120346992824744,
         1.691095628532569, 2.6175678334379295, 3.175314995062529],
        # Acidovorax
        [6.063922749015505, 14.472832383604004, 7.762177987919003, 12.529510632376798,
         6.020412186611533, 4.8429238708663345, 6.866514910751479],
        # Agromyces
        [14.066803496536263, 10.834967751562756, 11.999212082749986, 7.711986136582498,
         9.180270002026466, 14.45522499590785, 22.778350346264848],
        # Variovorax
        [1.1730106211115037, 4.624978254218956, 1.4847994618384952, 1.057656054763782,
         1.1641778069970121, 0.3122316759035204, 0.6374826519014928],
    ],
]


def write_explorer(stem, data, class_ring):
    """Embed the figure, numerical values, and controls in a stand-alone HTML file."""
    svg = Path(stem).with_suffix(".svg").read_text(encoding="utf-8")
    svg = svg[svg.index("<svg"):]
    payload = dict(values=data.tolist(), taxa=taxa, classes=classes, markers=markers,
                   treatments=[t.title() for t in treatments], colors=cc,
                   treatmentColors=tc, position=class_ring)
    page = EXPLORER.replace("@@DATA@@", json.dumps(payload)).replace("@@SVG@@", svg)
    Path(stem).with_suffix(".html").write_text(page, encoding="utf-8")


EXPLORER = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Figure 5 · Domestication classes and rhizosphere taxa</title>
<style>
:root{color:#152530;background:#fff;font:15px/1.4 Arial,sans-serif;--line:#d5dee0;--accent:#205d53}
*{box-sizing:border-box}
body{margin:0 auto;padding:clamp(12px,2.4vw,36px);max-width:1510px}
header{display:flex;align-items:center;justify-content:space-between;gap:12px;border-bottom:1px solid var(--line);padding-bottom:16px}
h1{font-size:clamp(19px,2vw,28px);font-weight:600;line-height:1.2;letter-spacing:-.03em;margin:0}
p{margin:.5em 0;color:#52686e}
button,select{font:inherit;color:inherit;background:white;padding:7px 10px;border:1px solid #bdcbce;border-radius:5px;cursor:pointer}
button:hover,select:hover{border-color:var(--accent)}
button:focus-visible,select:focus-visible{outline:2px solid #2164d0;outline-offset:3px}
button[aria-pressed=true]{color:white;background:#143d38;border-color:#143d38}
#reset{white-space:nowrap;font-size:14px}
nav{display:flex;flex-wrap:wrap;align-items:center;gap:10px 24px;font-size:14px;margin:17px 0}
nav label,.pick{display:flex;gap:8px;align-items:center}
nav label>span,.pick>span{font-weight:bold}
.pick div{display:flex;gap:3px}
main{display:grid;grid-template-columns:minmax(0,1fr) clamp(280px,25vw,355px);gap:clamp(18px,2vw,36px);align-items:start}
figure{margin:0}
svg{display:block;width:100%;height:auto}
svg g[data-pick]{cursor:pointer}
svg g.dim{opacity:.085}
svg g.soft{opacity:.3}
svg g.active path{stroke:#172b35;stroke-width:.7px;stroke-linejoin:round}
aside{padding:10px 0 0 22px;border-left:1px solid var(--line)}
h2{font-size:21px;line-height:1.2;margin:5px 0 8px;letter-spacing:-.015em}
#marker{font-size:13px;font-weight:bold;color:var(--accent)}
#note,figcaption{font-size:13.5px;line-height:1.5;color:#51646a;margin-top:12px}
#note{min-height:44px}
table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:14px}
td,th{padding:9px 5px;text-align:right;border-bottom:1px solid #dfe6e9}
th:first-child{text-align:left;padding-left:3px}
thead th{font-size:13px}
th i{display:inline-block;width:10px;height:10px;border-radius:2px;margin-right:5px}
tbody tr{cursor:pointer}
tbody tr:hover,tbody tr.marked{background:#e8f3f0}
tfoot th,tfoot td{font-weight:bold;border:0}
#unit{font-size:14px;margin:0 0 10px}
#guide{font-size:14px;margin:5px 0 0}
@media(max-width:900px){main{grid-template-columns:1fr}aside{padding:14px 0;border-left:none;border-top:1px solid var(--line)}#note{min-height:auto}body{max-width:810px}}
@media(max-width:600px){nav{gap:9px;justify-content:space-between}nav label,.pick{width:100%;justify-content:space-between}select{max-width:70%}button,select{font-size:13px;padding:6px}#guide{font-size:13px}}
@media print{body{padding:0}header,nav,aside,figcaption{display:none}main{display:block}svg g.dim,svg g.soft{opacity:1}svg g.active path{stroke:none}}
</style></head>
<body>
<header><div><h1>Rhizosphere taxa across domestication classes</h1>
<p id="guide">Hover over a ribbon or coloured arc to trace it. Click to keep a selection. Press Esc to clear it.</p></div><button id="reset">Reset</button></header>
<nav aria-label="Figure filters">
 <label><span>Taxon</span><select id="taxon" aria-label="Taxon"><option value="-1">All taxa</option></select></label>
 <label><span>Class</span><select id="host" aria-label="Domestication class"><option value="-1">All classes</option></select></label>
 <div class="pick"><span>Treatment</span><div id="tr"><button data-t="-1">Both</button><button data-t="0">Control</button><button data-t="1">Flooding</button></div></div>
</nav>
<main><figure><div id="plot">@@SVG@@</div>
<figcaption id="caption"></figcaption></figure>
<aside aria-label="Class means"><div id="marker"></div><h2 id="name"></h2>
<p id="unit">Mean share of reads within the marker (%)</p>
<table aria-label="Percentages for each domestication class"><thead><tr><th>Class</th><th id="c">Control</th><th id="f">Flooding</th></tr></thead>
<tbody id="rows"></tbody><tfoot id="means"></tfoot></table>
<p id="note"></p>
</aside></main>
<script>
const d=@@DATA@@;
const el=id=>document.getElementById(id);
const svg=document.querySelector('#plot svg');
svg.setAttribute('role','img');
svg.setAttribute('aria-label','Maize domestication classes linked to nine rhizosphere taxa under control and flooding');
el('caption').textContent='The '+d.position+' ring on the right identifies the class of each ribbon. Each taxon has two sectors, control followed clockwise by flooding. The printed values are the equally weighted means of the seven class percentages.';
d.taxa.forEach((v,j)=>el('taxon').add(new Option(v,j)));
d.classes.forEach((v,k)=>el('host').add(new Option(v,k)));
const neutral=()=>({t:-1,j:-1,k:-1});
let state=neutral(), hovered=null, lastTaxon=0;
const nodes=[];
for(const group of svg.querySelectorAll('g[id]')){
 const [kind,one,two,three]=group.id.split('_'), a=+one,b=+two,c=+three;
 let key={};
 if(['ribbon','classband'].includes(kind))key={t:a,j:b,k:c};
 else if(['taxonbar','mean','treat','lead'].includes(kind))key={t:a,j:b};
 else if(['taxonkey','taxon'].includes(kind))key={j:a};
 else if(kind==='host')key={k:b};
 else if(['domkey','domlabel'].includes(kind))key={k:a};
 else if(['treatmentkey','treatmentlabel'].includes(kind))key={t:a};
 else continue;
 group.dataset.pick='yes';
 nodes.push({group,kind,key});
 group.addEventListener('pointerenter',ev=>{
  if(ev.pointerType!=='touch'&&Object.entries(key).every(([f,v])=>state[f]===-1||state[f]===v)){
   hovered=key;render();
  }
 });
 group.addEventListener('pointerleave',()=>{hovered=null;render()});
 group.addEventListener('click',()=>{hovered=null;choose(key)});
}
function choose(key){
 const repeat=Object.entries(key).every(([x,v])=>v===state[x]);
 for(const x of Object.keys(key))state[x]=repeat?-1:key[x];
 render();
}
function value(t,j,k){return d.values[t][j][k]}
function mean(t,j){return d.values[t][j].reduce((a,b)=>a+b,0)/7}
function chip(color){return '<i style="background:'+color+'"></i>'}
el('c').innerHTML=chip(d.treatmentColors[0])+'Control';
el('f').innerHTML=chip(d.treatmentColors[1])+'Flooding';
const rows=d.classes.map((name,k)=>{
 const row=el('rows').insertRow();
 row.innerHTML='<th scope="row">'+chip(d.colors[k])+name+'</th><td></td><td></td>';
 row.addEventListener('click',()=>choose({k}));
 return row;
});
function taxonName(j){return j===2?d.taxa[j]:'<i>'+d.taxa[j]+'</i>'}
function render(){
 const s={...state,...hovered};
 el('host').value=state.k;el('taxon').value=state.j;
 for(const btn of el('tr').children)btn.setAttribute('aria-pressed',String(+btn.dataset.t===state.t));
 for(const {group,kind,key} of nodes){
  const match=Object.entries(key).every(([f,v])=>s[f]===-1||s[f]===v);
  const link=kind==='ribbon'||kind==='classband';
  group.classList.toggle('dim',!match&&link);
  group.classList.toggle('soft',!match&&!link);
  group.classList.toggle('active',kind==='classband'&&match&&s.k>=0&&s.j>=0);
 }
 if(s.j>=0)lastTaxon=s.j;
 const j=lastTaxon;
 const m=['16S rRNA gene','ITS','<i>acdS</i>'][Math.floor(j/3)];
 el('marker').innerHTML=m;
 el('name').innerHTML=taxonName(j);
 rows.forEach((row,k)=>{
  row.classList.toggle('marked',k===s.k);
  for(let t=0;t<2;t++)row.cells[t+1].textContent=value(t,j,k).toFixed(2);
 });
 el('means').innerHTML='<tr><th scope="row">Mean</th><td>'+mean(0,j).toFixed(2)+'</td><td>'+mean(1,j).toFixed(2)+'</td></tr>';
 const chosen=s.j>=0&&s.k>=0&&s.t>=0;
 el('note').textContent=chosen?d.classes[s.k]+' · '+d.treatments[s.t]+' · '+value(s.t,j,s.k).toFixed(3)+'% of reads for this marker.'+(value(s.t,j,s.k)===0?' A zero value has no ribbon.':''):'Choose a taxon to compare its seven class means. Select a row to trace that class in the circle.';
}
function reset(){state=neutral();hovered=null;lastTaxon=0;render()}
el('taxon').onchange=e=>{state.j=+e.target.value;render()};
el('host').onchange=e=>{state.k=+e.target.value;render()};
el('tr').onclick=e=>{if(e.target.matches('button')){state.t=+e.target.dataset.t;render()}};
el('reset').onclick=reset;
document.addEventListener('keydown',e=>{if(e.key==='Escape')reset()});
render();
</script></body></html>
'''


def main():
    parser = argparse.ArgumentParser(description="Reproduce the circular Figure 5.")
    parser.add_argument("--class-ring", choices=["inner", "outer"], default="inner",
                        help="Place the domestication class ring inside or outside the taxon ring.")
    parser.add_argument("--csv", type=Path, help="Optional replacement class-means CSV.")
    parser.add_argument("--output-dir", type=Path, default=Path("figures"),
                        help="Directory for PDF, SVG, PNG and HTML (default: figures).")
    parser.add_argument("--dpi", type=int, default=600, help="PNG resolution (default: 600).")
    args = parser.parse_args()
    if args.dpi <= 0:
        parser.error("--dpi must be positive.")
    data = read_means(args.csv)
    name = "Fig4f_waterlogging_responders" + ("_Outer" if args.class_ring == "outer" else "")
    draw(data, args.output_dir / name, dpi=args.dpi, class_ring=args.class_ring)
    print(f"Saved PDF, SVG, PNG and HTML in {args.output_dir.resolve()}")
    print(f"Typeface: {FONT}")


if __name__ == "__main__":
    main()
