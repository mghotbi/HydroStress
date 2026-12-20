import csv, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.path import Path
import matplotlib.patches as patches
mm=1/25.4
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':'black','pdf.fonttype':42,'ps.fonttype':42})
PAL=['#1F5A4E','#3F8F78','#86B88F','#CDBB6A','#E0994A','#C96A35','#9C3B26']
ORD=['WP','WR','ML','AL','IL','MI','CH']
MK=['16S','ITS','acdS']; MKL={'16S':'16S rRNA gene','ITS':'ITS','acdS':'acdS'}
GPAL={'16S':['#F3B75A','#B8701A','#5E3608'],
      'ITS':['#CFC9E8','#8C7DC0','#3F007D'],
      'acdS':['#F6B2DC','#C2479F','#6B1A60']}
CTRL,FLOOD='#58646C','#1766AC'; TRT=['Control','Flooding']
rows=list(csv.DictReader(open('results/fig4f_class_means.csv')))
GEN={mk:[] for mk in MK}
for r in rows:
    if r['genus'] not in GEN[r['marker']]: GEN[r['marker']].append(r['genus'])
def val(mk,t,g,c):
    return float(next(r['mean'] for r in rows if r['marker']==mk and r['treatment']==t
                      and r['genus']==g and r['class']==c))
TAXA=[(mk,g) for mk in MK for g in GEN[mk]]

TOP,BOT=0.952,0.058
GTRT,GTAX,GMK=0.010,0.026,0.044
ntax,nmk=len(TAXA),len(MK)
total=sum(val(mk,t,g,c) for mk,g in TAXA for t in TRT for c in ORD)
SC=((TOP-BOT)-(ntax*GTRT+(ntax-nmk)*GTAX+(nmk-1)*GMK))/total
RY={}; y=TOP
for mk in MK:
    for g in GEN[mk]:
        for t in TRT:
            h=sum(val(mk,t,g,c) for c in ORD)*SC
            RY[(mk,g,t)]=(y,y-h); y-=h+(GTRT if t=='Control' else 0)
        y-=GTAX
    y-=GMK-GTAX
ctot=[sum(val(mk,t,g,c) for mk,g in TAXA for t in TRT)*SC for c in ORD]
gapc=((TOP-BOT)-sum(ctot))/(len(ORD)-1)
CY={}; y=TOP
for j,c in enumerate(ORD):
    CY[c]=(y,y-ctot[j]); y-=ctot[j]+gapc

XC,XT,BW=0.075,0.520,0.046
BWT=0.105
fig=plt.figure(figsize=(78*mm,68*mm)); ax=fig.add_axes([0,0,1,1])

# ribbons: widest first so the thin ones stay visible on top
band=[]; coff={c:CY[c][0] for c in ORD}
for mk,g in TAXA:
    for t in TRT:
        toff=RY[(mk,g,t)][0]
        for c in ORD:
            w=val(mk,t,g,c)*SC
            if w<=0: continue
            a0,a1=coff[c],coff[c]-w; coff[c]=a1
            b0,b1=toff,toff-w; toff=b1
            band.append((w,t,a0,a1,b0,b1))
x0,x1=XC+BW/2,XT-BW/2; xm=(x0+x1)/2
cd=[Path.MOVETO,Path.CURVE4,Path.CURVE4,Path.CURVE4,Path.LINETO,
    Path.CURVE4,Path.CURVE4,Path.CURVE4,Path.CLOSEPOLY]
for w,t,a0,a1,b0,b1 in sorted(band,key=lambda z:-z[0]):
    v=[(x0,a0),(xm,a0),(xm,b0),(x1,b0),(x1,b1),(xm,b1),(xm,a1),(x0,a1),(x0,a0)]
    ax.add_patch(patches.PathPatch(Path(v,cd),facecolor=(CTRL if t=='Control' else FLOOD),
                 edgecolor='none',alpha=0.68,zorder=1))

def lum(hx):
    hx=hx.lstrip('#'); r,g,b=[int(hx[i:i+2],16)/255 for i in (0,2,4)]
    return 0.2126*r+0.7152*g+0.0722*b
def bar(x,y1,y2,fc,lw=0.5,w=None):
    w=BW if w is None else w
    h=y2-y1
    r=min(0.0045,h/2.2)
    ax.add_patch(patches.FancyBboxPatch((x-w/2+r,y1+r),w-2*r,max(h-2*r,1e-4),
                 boxstyle="round,pad=%.4f,rounding_size=%.4f"%(r,r),
                 facecolor=fc,edgecolor='black',lw=lw,zorder=3,mutation_aspect=1))
for j,c in enumerate(ORD):
    y0,y1=CY[c]; bar(XC,y1,y0,PAL[j])
    ax.text(XC,(y0+y1)/2,c,ha='center',va='center',fontsize=5.6,fontweight='bold',
            color='white',zorder=5)
MINH=0.030
for mk in MK:
    for i,g in enumerate(GEN[mk]):
        col=GPAL[mk][i]; tc='black' if lum(col)>0.55 else 'white'
        out=[]
        for t in TRT:
            y0,y1=RY[(mk,g,t)]; bar(XT,y1,y0,col,lw=0.45,w=BWT)
            v=sum(val(mk,t,g,c) for c in ORD)/7
            if y0-y1>=MINH:
                ax.text(XT,(y0+y1)/2,'%.1f'%v,ha='center',va='center',fontsize=4.9,
                        color=tc,fontweight='bold',zorder=6)
            else:
                out.append([(y0+y1)/2,v])
        if len(out)==2 and out[0][0]-out[1][0]<0.026:
            m=(out[0][0]+out[1][0])/2; out[0][0]=m+0.013; out[1][0]=m-0.013
        for yy,v in out:
            ax.text(XT+BWT/2+0.009,yy,'%.1f'%v,ha='left',va='center',fontsize=4.9,
                    color='black',fontweight='bold',zorder=6)

def rib(x0,x1,ya,yb,t,col,alpha=0.68):
    a0,a1,b0,b1=ya+t/2,ya-t/2,yb+t/2,yb-t/2; xm=(x0+x1)/2
    v=[(x0,a0),(xm,a0),(xm,b0),(x1,b0),(x1,b1),(xm,b1),(xm,a1),(x0,a1),(x0,a0)]
    ax.add_patch(patches.PathPatch(Path(v,cd),facecolor=col,edgecolor='none',
                 alpha=alpha,zorder=3))

# ---- right-hand legend ----
XB=0.645; P=0.0455; y=TOP-0.006
for mk in MK:
    ax.text(XB,y,MKL[mk],ha='left',va='center',fontsize=5.8,fontweight='bold',
            fontstyle='italic' if mk=='acdS' else 'normal')
    ax.plot([XB,XB+0.340],[y-0.015]*2,color='#C4CBD1',lw=0.5,zorder=2); y-=P*0.80
    for i,g in enumerate(GEN[mk]):
        ax.add_patch(patches.FancyBboxPatch((XB+0.008,y-0.0085),0.030,0.017,
                     boxstyle="round,pad=0.003,rounding_size=0.004",facecolor=GPAL[mk][i],
                     edgecolor='black',lw=0.4,zorder=3))
        ax.text(XB+0.053,y,g.replace('_',' '),ha='left',va='center',fontsize=5.4,
                fontstyle='normal' if g[0].isdigit() else 'italic'); y-=P
    y-=0.006
y-=0.004
ax.text(XB,y,'Treatment',ha='left',va='center',fontsize=5.8,fontweight='bold')
ax.plot([XB,XB+0.340],[y-0.015]*2,color='#C4CBD1',lw=0.5,zorder=2); y-=P*0.80
for lab,col in (('Control',CTRL),('Flooding',FLOOD)):
    rib(XB+0.008,XB+0.072,y+0.009,y-0.009,0.016,col)
    ax.text(XB+0.082,y,lab,ha='left',va='center',fontsize=5.4); y-=P*0.80
y-=0.004
ax.text(XB,y,'Ribbon width',ha='left',va='center',fontsize=5.8,fontweight='bold')
ax.plot([XB,XB+0.340],[y-0.015]*2,color='#C4CBD1',lw=0.5,zorder=2); y-=P*0.90
for v in (5,10,20):
    h=v*SC
    rib(XB+0.008,XB+0.072,y,y,h,'#58646C',0.68)
    ax.text(XB+0.082,y,'%d%%'%v,ha='left',va='center',fontsize=5.4); y-=P*0.80
ax.set_xlim(0,1); ax.set_ylim(0.02,1.0); ax.axis('off')
fig.savefig('figures/Fig4f_waterlogging_responders.png',dpi=600,facecolor='white')
fig.savefig('figures/Fig4f_waterlogging_responders.pdf',facecolor='white')
print('span %.0f mm'%((XT-XC)*78))
