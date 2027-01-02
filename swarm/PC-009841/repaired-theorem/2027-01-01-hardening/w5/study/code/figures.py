"""Generate the two-by-two numerical comparison in report.md from the logs."""
import json
import os
from pathlib import Path
base=Path(__file__).resolve().parent
scratch=base.parents[1]/'.tmp'
os.environ.setdefault('MPLCONFIGDIR',str(scratch/'mpl'))
os.environ['OPENBLAS_NUM_THREADS']='1'
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter,PercentFormatter,FixedLocator,NullLocator
import numpy as np

def read(name,n):
    rows=[json.loads(r) for r in (base/(name+'.jsonl')).read_text().splitlines()]
    assert len(rows)==n
    return rows

px=read('prefix',18)
lp=read('large',18)
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'axes.linewidth':.6,
    'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
    'axes.edgecolor':'#8190a0','axes.labelcolor':'#3c4b60','xtick.color':'#3c4b60',
    'ytick.color':'#3c4b60','axes.titleweight':'bold','axes.titlesize':12,
    'axes.titlecolor':'#0d233c','pdf.fonttype':42,'legend.frameon':False,
    'xtick.major.size':3,'ytick.major.size':0,'xtick.major.pad':6,'ytick.major.pad':6,
    'axes.axisbelow':True,'lines.solid_capstyle':'round'})
cols=['#005aa5','#c14d18','#058273','#753594']
marks=['o','s','^','D']
styles=['-',(0,(4,2)),'-',(0,(2,1.7))]
f,axes=plt.subplots(2,2,figsize=(11.6,10.2))
f.subplots_adjust(top=.813,bottom=.105,left=.093,right=.973,hspace=.93,wspace=.26)
f.text(.052,.956,'Spectral separation and inverse stability at finite size',fontsize=19,
       weight='bold',color='#0d233c')
f.text(.052,.926,'Numerical experiments   /   Each point summarizes independent draws at one mode count.',
       fontsize=11,color='#475b70')
def axis(ax,title,ticks,ylog=False):
    ax.set_title(title,loc='left',pad=11)
    ax.set_xscale('log',base=2)
    ax.set_xticks(ticks,labels=[str(x) for x in ticks])
    ax.grid(axis='y',color='#dce2e8',lw=.85)
    ax.set_xlabel('Modes',labelpad=6)
    ax.set_xlim(ticks[0]*.94,ticks[-1]*1.06)
    if ylog:
        ax.set_yscale('log')
        ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(ScalarFormatter())
def yticks(ax,ticks):
    ax.set_yticks(ticks,labels=[f'{v:g}' for v in ticks])

axis(axes[0,0],'Largest squared singular value · mean error',[100,200,400,800,1600,3200],True)
axis(axes[0,1],'Two leading squares straddling the midpoint',[100,200,400,800,1600,3200])
axes[0,1].set_ylim(0,.9)
axes[0,1].yaxis.set_major_formatter(PercentFormatter(1.,decimals=0))
yticks(axes[0,0],[.02,.04,.08,.16])
axes[0,0].set_ylim(.013,.18)
axis(axes[1,0],'Median lower estimate of inverse norm',[400,800,1600,3200,6400],True)
axis(axes[1,1],'Median maximum single-site compression',[400,800,1600,3200,6400],True)
yticks(axes[1,0],[10,20,40,80,160])
yticks(axes[1,1],[.025,.05,.1,.2,.4])
axes[1,0].set_ylim(9,210)
axes[1,1].set_ylim(.022,.59)

for j,(rows,settings,metrics) in enumerate([
        (px,[(.1,4.,.85),(.2,2.,.85),(.5,1.,.95),(.05,12.,.8)],
         [('top_dev','mean'),('passed','mean')]),
        (lp,[(.1,4.),(.2,2.),(.5,1.),(.1,1.)],
         [('invlower','median'),('max_single','median')])]):
    handles=[]
    for h,setting in enumerate(settings):
        selected=sorted((r for r in rows if r['cfg'][:-1]==list(setting)),key=lambda r:r['cfg'][-1])
        assert len(selected)>=4
        x=[r['cfg'][-1] for r in selected]
        label='(' + ', '.join(f'{z:g}' for z in setting) + ')'
        for ax,(key,stat) in zip(axes[j],metrics):
            y=[r['stats'][key][stat] for r in selected]
            line,=ax.plot(x,y,color=cols[h],lw=1.9,marker=marks[h],ms=6,ls=styles[h],
                           markeredgewidth=.8,markeredgecolor='white',label=label)
            if j==0:
                err=[2*r['stats'][key]['se'] for r in selected]
                ax.errorbar(x,y,yerr=err,fmt='none',color=cols[h],lw=1.,capsize=3,alpha=.85)
        handles.append(line)
    text,yy=(('True prefix  ·  (α, ν, f)',.878) if j==0 else ('Prescribed pairs  ·  (α, ν)',.449))
    f.text(.052,yy,text,fontsize=12,weight='bold',color='#0d233c',va='center')
    f.legend(handles=handles,loc='center left',bbox_to_anchor=(.29,yy),ncol=4,
             handlelength=2.6,columnspacing=2.1,labelcolor='#263a50',fontsize=10)
for y in [.899,.473]:
    f.add_artist(plt.Line2D([.052,.974],[y,y],color='#95a8ba',lw=.85,transform=f.transFigure))
f.text(.052,.035,'Top row   /   Whiskers show ±2 Monte Carlo SE. Left axis gives absolute errors. Right panel tests the limiting gap.',
      fontsize=9.8,color='#475b70')
f.text(.052,.014,'Bottom row   /   Conditional Haar completions. Power estimates use 16 iterations. Single-site compressions use direct solves.',
      fontsize=9.8,color='#475b70')
f.savefig(base.parent/'diagnostics.png',dpi=145)
f.savefig(base.parent/'diagnostics.pdf',metadata={'CreationDate':None})
