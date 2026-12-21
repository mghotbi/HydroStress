#!/usr/bin/env python3
"""Draw circular Figure 5 with contrasting control and flooding ribbons.

Install: python3 -m pip install numpy matplotlib
Run:     python3 Fig5_Contrast.py
Options: python3 Fig5_Contrast.py --help

The default plot uses the full-precision class means embedded at the end of
this file. Use --csv Fig5_class_means.csv to substitute a table with the
same nine taxa, seven classes and two treatments. The default settings need no
external data files. Edit the treatment colours and opacity below to customise the plot.

Tested with Python 3.12, NumPy 2.3.5 and Matplotlib 3.10.8. Liberation Sans
matches the original PDF. Arial or DejaVu Sans is used if unavailable.
"""
import argparse
import csv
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
O = np.array([169., 169.])
R = 156.              # Outer radius
r = 139.              # Inner radius, where the ribbon widths are defined
span = 130.           # Degrees available per side after subtracting the gaps
SIDE_GAP = 14.        # Degrees of blank between the class arcs and the taxon arcs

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
    q=-(90.+SIDE_GAP/2)
    cstart=[]
    for k in range(7):
        length=angle_scale*a[:,:,k].sum()
        cstart.append(q)
        sector(r,R,q,q-length,cc[k],f'host_1_{k}')
        label(*point((r+R)/2,q-length/2),classes[k],10.25,True,color=class_ink(k),idx=f'host_0_{k}')
        q-=length+6.
    assert abs(q+6+(270.-SIDE_GAP/2))<1e-8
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
    xl=365.
    xr=W-11.0
    for m in range(3):
        y=21.6+68*m
        label(xl,y,heading(m),10.75,True,m==2,al='left')
        rule(xl,xr,y+7,'#a2afb5',.55)
        for q in range(3):
            j=3*m+q
            yc=y+17.5+q*15.1
            surface_key(xl+1.4,yc,j)
            label(xl+24,yc,taxa[j],10.,i=j!=2,al='left',idx=f'taxon_{j}')
    label(xl,226,'Treatment',10.75,True,al='left')
    rule(xl,xr,233,'#a2afb5',.55)
    for t in (0,1):
        y=245.3+t*17.6
        wave_key(xl+1.5,y,t)
        label(xl+36,y,treatments[t].title(),10.,al='left')
    label(xl,284.3,'Ribbon width',10.75,True,al='left')
    rule(xl,xr,291.3,'#a2afb5',.55)
    for l,v in enumerate([5,10,20]):
        y=301.5+12.6*l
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
        x+=5.5
        if j==5 and t==1:y+=2
    ax.plot([here[0],bend[0],x],[here[1],bend[1],y],lw=.56,c='#65747b',zorder=8,solid_capstyle='round',gid=f'lead_{t}_{j}')
    label(x+(2.2 if align=='left' else -2.2),y,value,8.95,True,al=align,idx=f'mean_{t}_{j}')


def draw(a, stem, dpi=600, shrink=CURVE_FACTOR, stripe=True):
    """Draw the two arcs per taxon in control, flooding order."""
    setup(348.)
    ax.set_aspect('equal')
    ax.add_patch(Circle(O,R+1.75,fc='none',ec='#b5c1c6',lw=.49,zorder=4))
    label(7.,13.,'f',12.5,True,al='left',idx='panel_letter')   # panel letter, as a-e in Fig. 4
    # A single angular scale preserves every class-by-taxon percentage.
    angle_scale=span/a.sum()
    sc=r*radians(angle_scale)
    start=class_slots(a,angle_scale)
    end=start-a.sum((0,1))*angle_scale
    # The two sides use the same scale. The small gaps separate treatments,
    # taxa and markers. Read the ribbon widths at the inner circumference.
    theta=-(90.-SIDE_GAP/2)
    for j in range(9):
        for t in range(2):
            length=angle_scale*a[t,j].sum()
            mid=theta+length/2
            sector(r,R,theta,theta+length,taxon_col[j],f'taxonbar_{t}_{j}')
            if stripe:
                sector(r,r+1.95,theta,theta+length,tc[t],f'treat_{t}_{j}',False,7)
            # The displayed number is the unweighted mean of seven classes.
            txt='%.1f'%a[t,j].mean()
            if a[t,j].mean()>=8:
                colour='white' if j==7 else ink
                label(*point((r+R)/2+.8,mid),txt,9.,True,color=colour,idx=f'mean_{t}_{j}')
            else:
                external(mid,txt,j,t)
            pos=theta
            for k in range(7):
                delta=a[t,j,k]*angle_scale
                ribbon(start[k],start[k]-delta,pos,pos+delta,t,j,k,shrink)
                start[k]-=delta
                pos+=delta
            assert np.isclose(pos,theta+length)
            theta=pos
            if t==0:theta+=.9
        if j<8:theta+=6.6 if j%3==2 else 2.45
    assert np.allclose(start,end) and np.isclose(theta,90.-SIDE_GAP/2)
    legend(sc)
    save(stem, dpi)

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


def main():
    parser = argparse.ArgumentParser(description="Reproduce the circular Figure 5.")
    parser.add_argument("--csv", type=Path, help="Optional replacement class-means CSV.")
    parser.add_argument("--output-dir", type=Path, default=Path("figures"),
                        help="Directory for the PDF, SVG and PNG (default: figures).")
    parser.add_argument("--dpi", type=int, default=600, help="PNG resolution (default: 600).")
    args = parser.parse_args()
    if args.dpi <= 0:
        parser.error("--dpi must be positive.")
    data = read_means(args.csv)
    draw(data, args.output_dir / "Fig4f_waterlogging_responders", dpi=args.dpi)
    print(f"Saved PDF, SVG and PNG in {args.output_dir.resolve()}")
    print(f"Typeface: {FONT}")


if __name__ == "__main__":
    main()
