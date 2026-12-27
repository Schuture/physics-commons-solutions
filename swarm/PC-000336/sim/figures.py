"""Figures from CSV summaries and example field maps. No numerical smoothing or extrapolation."""
import argparse
from pathlib import Path
import csv
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator, FormatStrFormatter

ap=argparse.ArgumentParser()
ap.add_argument('--results',type=Path,default=Path(__file__).resolve().parents[1]/'results')
ap.add_argument('--field',type=Path,default=Path(__file__).resolve().parents[1]/'data'/'field')
args=ap.parse_args()
base=args.results
def read(stem):
    def parse(s):
        try:return float(s)
        except ValueError:return s
    with open(base/(stem+'.csv')) as f:
        return [{key:parse(z) for key,z in row.items()} for row in csv.DictReader(f)]
def select(rows,lowest=0,**kw):
    return sorted([r for r in rows if r['P']>=lowest and all(r[k]==v for k,v in kw.items())],
                  key=lambda r:r['P'])
def column(rows,k):
    return np.array([r[k] for r in rows])
def scale(ax,ticks,log=False,ylim=None,ylabels=None):
    if log:ax.set_yscale("log")
    ax.set_xticks(ticks)
    ax.set_xlim(ticks[0]-.68,ticks[-1]+.68)
    if ylim:ax.set_ylim(ylim)
    if ylabels is not None:
        ax.yaxis.set_major_locator(FixedLocator(ylabels))
        ax.yaxis.set_major_formatter(FormatStrFormatter('%g'))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.grid(True,axis='y',zorder=0,color='#d9e1e8',lw=.7)
    ax.set_axisbelow(True)
def line(ax,r,k,c,m,label,ls='-',dx=0.,lw=1.5,s=4.4,ratio=1.,bars=True,openmarker=False):
    x=column(r,'P')+dx
    y=column(r,k)/ratio
    e=None
    if bars and k+'_lo' in r[0]:
        e=np.stack((y-column(r,k+'_lo')/ratio,column(r,k+'_hi')/ratio-y))
        assert np.min(e)>-1e-12
        e=np.maximum(0.,e)
    ax.errorbar(x,y,e,color=c,marker=m,ls=ls,lw=lw,ms=s,capsize=2.3,
                elinewidth=1.,label=label,mew=1,mfc='white' if openmarker else c)
def legend(ax,pos='best',n=1,fs=8):
    ax.legend(loc=pos,ncols=n,frameon=True,edgecolor='none',facecolor='white',
              framealpha=.89,fontsize=fs,handlelength=2,handletextpad=.55,
              columnspacing=1.,borderpad=.4)
def begin(title,subtitle,shape=(2,2),width=10.2):
    fig,axes=plt.subplots(*shape,figsize=(width,3.18*shape[0]+.85))
    fig.subplots_adjust(left=.081,right=.98,top=.852,bottom=.112,
                        hspace=.36,wspace=.23)
    fig.text(.031,.955,title,size=15,weight='bold')
    fig.text(.032,.916,subtitle,size=9.3,color='#43566b')
    return fig,axes.ravel()
def panel(ax,label,title):
    ax.set_title(label+'   '+title,loc='left',fontweight='semibold',pad=9)
def end(fig,axes,name,note):
    for ax in axes[2:]:ax.set_xlabel(r'Side $P$  (host periods)')
    fig.text(.032,.014,note,fontsize=8.4,color='#43566b')
    dest=base/(name+'.png')
    fig.savefig(dest,dpi=160,facecolor='white')
    plt.close(fig)
    print('saved',dest.name)

ink='#152a42'
teal='#007568'
blue='#2a5ba7'
purple='#804376'
red='#b74323'
gray='#5d6e82'
gold='#a57403'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9.2,'axes.titlesize':10.2,
  'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#a8b6c4',
  'axes.spines.top':False,'axes.spines.right':False,'xtick.color':'#364960',
  'ytick.color':'#364960','xtick.labelsize':8.4,'ytick.labelsize':8.4,
  'legend.frameon':False,'mathtext.fontset':'dejavusans'})

phase=read('phase')
fixed=read('random')
common=read('ordered')
isolated=read('isolated')
scan=read('scan')
styles=[(6,blue,'o'),(8,teal,'s'),(10,purple,'^'),(12,red,'D'),(14,gold,'v'),(16,gray,'X')]
span=range(6,int(max(max(column(phase,'P')),max(column(select(fixed,group='spaced3'),'P'))))+1,3)
f,axes=begin("Identical host and site profiles, different bulk sensitivity",
            r"Pitch 3, $f=0.612$. Every site active. Amplitudes uniform on $[0,8]$. Panels A–C use uniform twists at $N=6$.")
a,b,c,d=axes
panel(a,'A',r'Thouless response under random twists')
line(a,phase,'common_g',gray,'D','Common')
line(a,phase,'g',blue,'o','Independent')
line(a,phase,'typ',red,'s','Independent, typical','--',openmarker=True)
scale(a,span,True)
legend(a,'lower left')
panel(b,'B',r'Modes per frequency per volume, $D$')
line(b,phase,'common_dos',gray,'D','Common')
line(b,phase,'dos',blue,'o','Independent')
scale(b,span)
legend(b)
panel(c,'C','Site inverse participation ratio')
line(c,phase,'common_ipr',gray,'D',r'Common $(P/3)^{-3}$')
line(c,phase,'ipr',blue,'o','Independent')
scale(c,span,True,(.001,1.25),[.001,.01,.1,1])
legend(c)
panel(d,'D',r'Fixed twist, independent $g$ by mesh $N$')
for j,(n,col,m) in enumerate(styles[:5]):
    r=select(fixed,6,N=n,group='spaced3')
    line(d,r,'g',col,m,str(n),dx=.16*(j-1.5),s=3.8,lw=1.1,openmarker=j>0)
scale(d,span,True)
legend(d,'upper right',3)
end(f,axes,'scaling','Bars show pointwise 95% bootstrap ranges. Phase clusters in A–C and tagged draws in D are resampled whole. Some symbols are offset for visibility.')

widths=[(.001,blue,'o'),(.004,teal,'s'),(.010,gold,'^'),(.020,purple,'v'),(.035,red,'D')]
xs=range(6,int(max(column(scan,'P')))+1,3)
f,axes=begin('Stronger independent variations suppress twist response',
    r'Pitch 3, $f=0.612$, fixed twist. Inverse amplitudes $0.1625+wX_i+s$ with uniform $X_i$ and a small common offset $s$.')
a,b,c,d=axes
panel(a,'A',r'Mean $g$ at $N=6$')
panel(b,'B',r'Geometric speed statistic $g_{\rm typ}$ at $N=6$')
panel(c,'C',r'Site inverse participation ratio at $N=6$')
panel(d,'D',r'Mean $g$ at $N=8$')
for ax in [a,b,c,d]:
    key='g' if ax in (a,d) else ('ipr' if ax is c else 'typ')
    for w,col,m in widths:
        r=select(scan,N=8 if ax is d else 6,w=w)
        line(ax,r,key,col,m,('%.3f'%w)[1:],s=4.25)
    scale(ax,xs,True, (.003,1.) if ax is c else (.012,5.),
       [.005,.01,.03,.1,.3,1] if ax is c else [.02,.05,.1,.2,.5,1,2,4])
legend(d,'upper right',1)
a.text(.02,.97,r'$w$ increases from blue to red',fontsize=8.3,transform=a.transAxes,va='top')
end(f,axes,'scan','Legend gives the half-width w. Each bar resamples all crossing levels from a single disorder draw together. Lines connect tested sizes only.')

f,axes=begin('Dilution also produces strong size dependence',
            r'Pitch 1, $f=0.612$, fixed twist. At each active site the amplitude is uniform on $[0,8]$.')
a,b,c,d=axes
panel(a,'A',r'Mean $g/p$ at activation probability $p=0.006$')
panel(b,'B',r'Single activated site, coefficient of $p$ in $g$')
for n,col,m in styles:
    r=select(fixed,N=n,group='velocity',p=.006)
    line(a,r,'g',col,m,str(n),ratio=.006,lw=1.1,s=3.4,openmarker=n!=6)
    r=select(isolated,N=n,group='velocity')
    t={x['P']:x for x in r+select(isolated,N=n,group='isolated')}
    r=[t[j] for j in sorted(t)]
    line(b,r,'g_per_p',col,m,str(n),lw=1.1,s=3.4,openmarker=n!=6)
for ax in (a,b):
    scale(ax,range(4,25,4),True)
    legend(ax,'upper right',3)
panel(c,'C',r'Changing $p$ at $N=6$')
for group,p,col,m in [('velocity',.006,blue,'o'),('velocity',.018,teal,'s'),('dense',.05,red,'^')]:
    r=select(fixed,N=6,group=group,p=p)
    line(c,r,'g',col,m,'p = %.3f'%p,ratio=p)
line(c,select(isolated,N=6,group='velocity'),'g_per_p',gray,None,'Single site','--')
scale(c,range(4,25,4),True)
legend(c,'upper right',1,7.9)
panel(d,'D',r'Sensitivity to the measurement at $N=6$, $p=0.006$')
for name,label,col,m in [('angle','Tilted twist',blue,'o'),('shift','Grid shift',gray,'s'),
    ('order8','Order 8',purple,'^'),('f608','f = .608',red,'v'),('f616','f = .616',teal,'D')]:
    r=select(fixed,N=6,group=name,p=.006)
    ref={x['P']:x['g'] for x in select(fixed,N=6,group='velocity',p=.006)}
    div=np.array([ref[x['P']] for x in r])
    line(d,r,'g',col,m,label,lw=1.2,s=3.8,ratio=div,bars=False)
d.axhline(1.,lw=.8,color=ink,ls='--')
scale(d,range(4,19,2),True,ylabels=[.25,.5,1.,2.,4.,8.])
legend(d,'best',2,7.8)
end(f,axes,'dilution','Legends in A and B give mesh N. C uses g/p. D plots ratios to the default mean g, with uncertainty omitted. A and C use 95% bootstrap ranges.')

if (base/'field.csv').is_file():
    r0=read('field')
    xs=range(6,int(max(column(r0,'P')))+1,3)
    f,axes=begin('Where the electromagnetic energy goes',
                r'Pitch 3, $f=0.612$, fixed twist. Electric and magnetic energy by host cell. Independent amplitudes uniform on $[0,8]$.')
    a,b,c,d=axes
    panel(a,'A','RMS distance between two energy readings')
    panel(b,'B','Inverse participation ratio of the cell energy')
    panel(c,'C',r'Probability of separation greater than $P/4$')
    panel(d,'D','RMS distance with velocity weighting')
    for ax,key in zip(axes,['rms','ipr','tail','rms_g']):
        if ax in [a,b]:
            ctl='order_rms_lo' if ax is a else 'order_ipr_hi'
            label='Bloch lower bound' if ax is a else 'Bloch upper bound'
            line(ax,select(r0,N=6),ctl,gray,None,label,'--',bars=False)
        for j,(n,col,m) in enumerate(styles[:3]):
            rows=select(r0,N=n)
            if rows:line(ax,rows,key,col,m,'N = '+str(n),dx=.22*(j-1),s=4.4,lw=1.2,openmarker=j>0)
        scale(ax,xs,log=(ax is b))
        if ax is not b:ax.set_ylim(bottom=0)
    legend(a,'upper left',2,7.6)
    legend(b,'lower left',2,7.6)
    end(f,axes,'energy','Distances use the nearest image on the torus, in host periods. Bars resample whole tagged draws. The velocity weighting in D can emphasize rare modes.')

    picks=[12,18,27]
    if all((args.field/('N06P%02d_first.txt'%P)).is_file() for P in picks):
        from matplotlib.colors import LogNorm
        fig,axs=plt.subplots(1,3,figsize=(10.5,4.34))
        fig.subplots_adjust(left=.047,right=.866,top=.817,bottom=.18,wspace=.19)
        fig.text(.035,.928,'Field energy in the first reconstructed mode at each size',size=14.5,weight='bold')
        fig.text(.035,.872,r'Pitch 3, $N=6$, fixed twist and $f=0.612$. Each map sums normalized energy along $z$. The peak cell is shifted to the origin.',size=9.3,color=gray)
        for ax,P in zip(axs,picks):
            energy=np.loadtxt(args.field/('N06P%02d_first.txt'%P)).reshape(P,P,P)
            a=-float(P//2)-.5;b=a+P
            im=ax.imshow(energy.sum(2).T,origin='lower',interpolation='nearest',norm=LogNorm(vmin=1.e-9,vmax=1),
                         extent=[a,b,a,b],cmap='magma')
            ax.set_title('P = '+str(P),weight='semibold',pad=5)
            ax.set_xticks(range(-3*(P//6),(P+1)//2,3))
            ax.set_yticks(ax.get_xticks())
        fig.colorbar(im,cax=fig.add_axes([.888,.192,.015,.59]),ticks=10.**np.arange(-9,1,2))
        fig.text(.035,.053,'Axes are cell offsets. All three panels use the same logarithmic color scale, with a floor at 10⁻⁹. These single modes illustrate the statistic.',fontsize=8.6,color=gray)
        fig.savefig(base/'maps.png',dpi=160,facecolor='white')
        plt.close(fig)
        print('saved maps.png')
