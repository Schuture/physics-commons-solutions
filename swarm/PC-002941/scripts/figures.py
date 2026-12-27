"""Produce the figures and seed-level statistics in NUMERICS.md.
Use the full-size CSVs. Paper calculations do not use these estimates.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as pp
from matplotlib import ticker as mt

ink,muted,grid='#142F46','#475D72','#CFDBE0'
teal,clay,blue,pale='#007B72','#B94721','#385ABA','#9C739D'
pp.rcParams.update({
    'font.size':10.5, 'font.family':'DejaVu Sans','text.color':ink,
    'xtick.color':muted,'ytick.color':muted, 'axes.labelcolor':ink,
    'axes.titlecolor':ink, 'axes.titleweight':'bold', 'axes.titlesize':12.5,
    'axes.labelpad':6, 'axes.titlepad':12,'axes.spines.top':False,
    'axes.spines.right':False, 'axes.edgecolor':grid,'axes.linewidth':1.2,
    'grid.color':grid, 'grid.linewidth':.75,'axes.axisbelow':True,
    'xtick.major.size':3,'ytick.major.size':3,'legend.frameon':False,
    'legend.fontsize':10, 'legend.handlelength':1.7, 'legend.borderpad':.1,
    'legend.labelspacing':.4,'mathtext.fontset':'dejavusans','lines.linewidth':1.8,
    'xtick.labelsize':9.5,'ytick.labelsize':9.5,
    'savefig.dpi':180})
def canvas(cols,main,sub,h=4.8):
    f,ax=pp.subplots(ncols=cols,figsize=(12.3,h))
    f.subplots_adjust(top=1-1.37/h,bottom=.88/h,left=.077,right=.978,wspace=.30 if cols==2 else .35)
    f.text(.027,1-.39/h,main,weight='bold',size=16.5)
    f.text(.027,1-.69/h,sub,color=muted,size=10.5)
    return f,ax

def finish(f,name,foot):
    f.text(.027,.038,foot,color=muted,size=9.2)
    f.savefig(out/(name+'.png'))
    pp.close(f)

def logaxes(a,title,xlab,ylab='',base=10,logy=True):
    a.set_title(title,loc='left')
    a.set_xscale('log',base=base)
    a.set_xlabel(xlab)
    a.set_ylabel(ylab)
    if logy:a.set_yscale('log')
    a.grid(axis='y',which='major',alpha=.75)

def dots(a,x,y,yerr,clr=teal,key='Matched',marker='o',connect=False):
    a.errorbar(x,y,yerr=yerr,linestyle='-' if connect else 'None',color=clr,
               mec=clr,marker=marker,mew=1.35,mfc='white',ms=5.2,
               ecolor=clr,elinewidth=1.35,capsize=2,label=key,zorder=3)
def ticks(a,val):
    a.set_xticks(val,[str(t) if t>=1 else f'{t:g}'.lstrip('0') for t in val])
    a.xaxis.set_minor_formatter(mt.NullFormatter())
def read(fn):
    return pd.read_csv(d/(fn+'.csv'),float_precision='round_trip')
def summary(g,cols):
    print('   ',len(g),'records')
    for key in cols:
        print('    ',key,g[key].mean(),g[key].sem())
def slopes(g,x,y):
    # One equal-weight log-log least-squares fit for each seed.
    h=np.array([np.polyfit(np.log(abs(v[x])),np.log(v[y]),1)[0]
                 for _,v in g.groupby('seed')])
    print('   ',len(h),'seed slopes, mean, se',h.mean(),h.std(ddof=1)/np.sqrt(len(h)))
def one():
    y=read('line_summary')
    r=read('line_raw')
    f,ax=canvas(3,'On the line, very weak loss survives the gap',
        'Exact cell transfers in 16 samples of 1,048,576 cells. Each point in A and B uses 64 disjoint blocks per sample.',5.1)
    print('Line, block 16384')
    h=y[y.cells==16384]
    a=ax[0]
    logaxes(a,'A   Weak scattering,  k = 0.36',r'Integrated strength  $|W|$',r'Mean $-\log |t_N|\,/\,N$')
    for obj,clr,key,m in [('point',teal,'Points, W > 0','o'),('slab',clay,'Layers, W < 0','s')]:
        v=h[(h.kind==obj)&((h.W>0)|(obj=='slab'))].copy()
        x=abs(v.W)
        a.plot(x,v.pred,color=clr,alpha=.8)
        dots(a,x,v.matched,v.se,clr,key,m)
        u=r[(r.cells==16384)&(r.kind==obj)&((r.W>0)|(obj=='slab'))&(abs(r.W)<.006)]
        print(obj,'|W|<.006')
        slopes(u,'W','matched')
        print('   min/max ratio for full sweep, max relative lag change',
            v.ratio.min(),v.ratio.max(),abs(v.pred_lag8/v.pred-1).max())
    a.set_ylim(1.e-18,2.e-10)
    a.legend(loc='upper left')
    ticks(a,[.001,.003,.01,.03])
    a=ax[1]
    v=h[h.kind=='low']
    logaxes(a,'B   Layers,  λ = 100',r'Host wave number  $k$')
    a.plot(v.k,v.pred_low,color=ink,label=r'$k^6$ law')
    dots(a,v.k,v.matched,v.se)
    ticks(a,[.04,.08,.16,.28])
    a.set_ylim(3.e-16,3.e-9)
    a.legend(loc='upper left')
    print('layers, fixed lambda=100')
    slopes(r[(r.cells==16384)&(r.kind=='low')],'k','matched')
    print('   ratio to k^6 min and max',(v.matched/v.pred_low).min(),(v.matched/v.pred_low).max())
    a=ax[2]
    v=y[(y.kind=='slab')&(y['lambda']==4)]
    logaxes(a,'C   Layers,  λ = 4,  k = 0.36',r'Block length  $N$',base=2)
    a.axhline(v.pred.iloc[0],ls='--',color=ink,linewidth=1.5,label='Leading term')
    dots(a,v.cells,v.host,v.se_host,clay,'Host','s',True)
    dots(a,v.cells,v.matched,v.se,teal,'Matched','o',True)
    a.set_xticks(2**np.arange(8,21,3))
    a.set_xlim(2**7.5,2**20.5)
    a.set_ylim(1.e-15,6.e-6)
    a.legend(loc='center right',bbox_to_anchor=(.98,.43))
    print(v[['cells','matched','se','host','se_host','pred']].to_string(index=False))
    finish(f,'line','Lines in A show the quartic estimates at the shifted momentum p. Error bars give one Monte Carlo standard error across seeds.')
def stackrates():
    y=read('stack_summary')
    r=read('stack_raw')
    r=r[r.cells==65536]
    print('Stack, block 65536')
    f,ax=canvas(3,'The stack distinguishes two low-frequency powers',
        '16 samples of 4,194,304 rows, using matched blocks of 65,536 rows. Radius 0.226 in a unit cell. Normal incidence.',5.1)
    for i in range(3):
        weak=i==2
        v=y[(y.kind==('weak' if weak else 'low'))&(y.cells==65536)]
        x='lambda' if weak else 'k'
        logaxes(ax[i],['A   Maxwell,  λ = 7','B   Scalar,  λ = 7','C   Weak contrast,  k = 1.17'][i],
                'Contrast  λ' if weak else 'Host wave number  $k$',
                r'Mean $-\log |t_N|\,/\,N$' if not i else '')
        for j,(t,pol,key,c,m) in enumerate([(2,'E','2D Maxwell',teal,'o'),(3,'E','3D Maxwell',clay,'s'),
                                              (2,'scalar','2D scalar',blue,'^'),(3,'scalar','3D scalar',pale,'D')]):
            if not weak and (pol=='E')!=(i==0):continue
            print(v.kind.iloc[0],key)
            g=v[(v.pol==pol)&(v.d==t)]
            ax[i].plot(g[x],g.pred,color=c,alpha=.9)
            dots(ax[i],g[x],g.matched,g.se_matched,c,key if weak else key.split()[0],m)
            u=r[(r.kind==g.kind.iloc[0])&(r.pol==pol)&(r.d==t)]
            if not weak:u=u[u.k<=.28]
            slopes(u,x,'matched')
        ticks(ax[i],[.02,.04,.08,.16] if weak else [.07,.14,.28,.56,.84])
        if weak:
            ax[i].set_ylim(1e-19,1e-8)
            ax[i].legend(loc='upper left',fontsize=8.6,ncol=2,columnspacing=.6,handlelength=1.)
        else:
            ax[i].legend(loc='upper left')
            if i==0:ax[i].set_ylim(1.e-11,1.e-6)
    finish(f,'stack',r'Lines show the leading terms in Section 6, proportional to $k^2$, $k^6$ and $\lambda^4$ respectively. Error bars use variation across seeds only.')
def transmission():
    curves=read("kinetic")
    f,ax=canvas(2,'Coherent amplitude and mean power through long stacks',
                'Maxwell waves at normal incidence. Points use 384 independent row sequences. Solid curves use the predictions in Section 59.',5.2)
    for j in [0,1]:
        n='very_long_'+str(j+2)
        v=read(n+'_summary')
        r=read(n+'_raw')
        print('Stack',j+2)
        print(v.iloc[[-1]].to_string(index=False))
        g=r[r.cells==max(r.cells)]
        print('   highest power, fraction of total from top five',max(g.power),g.power.nlargest(5).sum()/g.power.sum())
        a=ax[j]
        logaxes(a,['A   Two dimensions,  k = 0.28','B   Three dimensions,  k = 0.56'][j],
                'Number of rows  $N$','Transmission' if j==0 else '',base=2,logy=False)
        model=curves[curves.d==j+2]
        a.plot(model.cells,model.power,color=teal)
        a.plot(model.cells,model.amp,color=clay)
        dots(a,v.cells,v.power,v.se_power,teal,r'$\langle |t_N|^2 \rangle$','s')
        dots(a,v.cells,v.amp,v.se_complex,clay,r'$|\langle t_N \rangle|$','o')
        a.plot(v.cells,np.exp(-2*v.log_vacuum),ls='--',color=ink,label='Geometric mean of power')
        a.set_xticks(v.cells[::2].tolist()+[v.cells.iloc[-1]])
        a.set_xlim(.72*v.cells.min(),1.35*v.cells.max())
        a.set_ylim(-.04,1.065)
        a.legend(loc='lower left')
    finish(f,'transmission','Host leads. The error scale for the complex mean is the root sum of the squared real and imaginary standard errors, including near zero.')
def tails():
    from check_cdf import survival,dist,quad
    from recombine import moments
    curves=read("kinetic")
    f,ax=canvas(2,'Rare high transmissions and the spread of log loss',
                'The longest Maxwell samples. Predictions use the local transfer statistics. Error bars in B use independent batches.',5.25)
    for a,title in zip(ax,['A   Matched log loss,  384 sequences','B   Host power moments,  recombined']):
        a.set_title(title,loc='left')
        a.grid(axis='y',alpha=.72)
    for j,c,marker in [(0,teal,'s'),(1,clay,'o')]:
        t=j+2
        raw=read('very_long_'+str(t)+'_raw')
        v=curves[curves.d==t].iloc[-1]
        lab=str(t)+'D'
        g=raw[raw.cells==v.cells]
        x=np.sort(g.log_matched.to_numpy())
        z=np.linspace(0,17,250)
        ax[0].step(np.r_[0,x,17],np.r_[0.,np.arange(1,len(x)+1)/len(x),1.],where='post',color=c,lw=1.25)
        ax[0].plot(z,1-survival(z,v.L),ls='--',color=c,label=lab+' prediction')
        q,w=quad(256,v.L+12*np.sqrt(v.L)+1.)
        var=2*w@(q*survival(q,v.L))-v.L**2
        print(lab,'L and sample matched loss',v.L,x.mean())
        print('variance predicted and sample, empirical CDF sup gap',var,x.var(ddof=1),dist(x,v.L))
        T=read('recombine_'+str(t))
        v0=T[['power','power2','power3','power4']]
        v1=moments(v.L,v.D,v.phase,v.mu)
        yy=v0.mean()/v1
        print('power moment ratios',yy.tolist())
        dots(ax[1],np.arange(1.,5.)+.078*(-1)**(1+j),yy,v0.sem()/v1,c,lab+', '+str(len(T))+' batches',marker)
    ax[0].set_xlim(0,17)
    ax[0].set_ylim(-.02,1.04)
    ax[0].set_ylabel('Cumulative probability')
    ax[0].set_xlabel(r'Log amplitude loss  $-\log |t_N|$')
    ax[0].legend(loc='lower right')
    ax[1].axhline(1,color=ink,ls='--',lw=1.2)
    ax[1].set_xticks(range(1,5))
    ax[1].set_ylim(.84,1.11)
    ax[1].set_xlim(.6,4.4)
    ax[1].set_xlabel(r'Moment order  $m$')
    ax[1].set_ylabel(r'Mean $|t_N|^{2m}$ / prediction')
    ax[1].legend(loc='lower right')
    finish(f,'tails','Panel A compares the empirical distribution with (70.3). Panel B uses (70.2) with host leads. The four estimates in each dimension are correlated.')
def streams():
    y=read('long_line_summary')
    r=read('long_line_raw')
    print('streamed dimers')
    f,ax=canvas(2,'Points and layers on the same billion-cell realizations',
                '72 independent streams. Integrated strength W = −0.115 at k = 0.10. The layers have b = 0.01 and λ = 1150.',5.2)
    logaxes(ax[0],'A   Logarithmic loss per cell','Length  $N$',r'Mean $-\log |t_N|\,/\,N$',base=2)
    logaxes(ax[1],'B   Transmission in host leads','Length  $N$','',base=2,logy=False)
    for i,c,m,key in [(0,teal,'s','Layers'),(1,clay,'o','Points'),(2,blue,'^','Layers λ100')]:
        v=y[(y['case']==i)&(y.cells>=2**19)]
        print('case',i)
        print(v.iloc[[-1]].to_string(index=False))
        if i==2:continue
        a=ax[0]
        dots(a,v.cells,v.matched,v.se,c,key+' matched',m,True)
        a.plot(v.cells,v.host,color=c,ls='--',label=key+' host')
        dots(ax[1],v.cells,v.power,v.se_power,c,key+' power',m,True)
        ax[1].errorbar(v.cells,v.amp,yerr=v.se_complex,color=c,linestyle='--',marker=m,
                     markersize=4,capsize=2,label=key+' coherent amplitude')
    for a in ax:
        a.set_xticks(2**np.arange(20,31,2))
        a.set_xlim(2**18.5,2**30.5)
    ax[0].legend(loc='upper right',fontsize=9)
    ax[1].legend(loc='upper right',fontsize=9)
    ax[1].set_ylim(-.04,1.04)
    print('paired difference, longest layers - points')
    g=r[r.cells==max(r.cells)]
    u=g[g['case']==0].set_index('seed')
    v=g[g['case']==1].set_index('seed')
    q=(u-v)[['loss_matched','loss_host']]/max(r.cells)
    summary(q,q.columns)
    finish(f,'streams','The dashed curves in B show the modulus of the complex mean, with the same error convention as for the stacks. Prefixes are correlated.')
def bulk():
    f,ax=canvas(2,'Effective sources fluctuate inside the density gap',
        'Leading dilute fields at a = 10⁻⁵ and λ = 7. Each dot is one realization. The bars show the mean and one standard error.',4.7)
    for j in [0,1]:
        g=read('bulk_samples_'+str(j+2))
        g=g[g.side==g.side.max()]
        print('Bulk',j+2,'max scaled S in protected probes',g[['S0','S1','S2']].values.max())
        print('   modes, points',g.modes.iloc[0],int(2*g.families.iloc[0]*g.side.iloc[0]**(j+2)))
        a=ax[j]
        a.set_title(['A   Two dimensions,  512 × 512','B   Three dimensions,  64 × 64 × 64'][j],loc='left')
        a.axhline(1,color=ink,ls='--',lw=1)
        a.grid(axis='y',alpha=.7)
        for pos,key in enumerate(['scalar','same_cube','dipole','pair_Mie']):
            v=g[g.field==key]
            print(key,'dilute limit',v.dilute.iloc[0])
            summary(v,['low_ratio','variance_ratio'])
            y=v.low_ratio.values
            c=teal if pos<2 else clay
            a.scatter(pos+np.linspace(-.22,.08,len(y)),y,s=22,color=c,alpha=.6)
            a.errorbar([pos+.22],[y.mean()],yerr=[y.std(ddof=1)/np.sqrt(len(y))],fmt='_',ms=11,mew=2,color=c,capsize=4)
        if j==0:a.set_ylabel('Low-mode power / dilute limit')
        a.set_xticks(range(4),['Scalar\npair','Scalar\nwhole cell','Maxwell\ndipole','Maxwell\npair'])
        a.set_ylim(.91,1.09)
    finish(f,'bulk','Power here is a static spectrum averaged over nonzero reciprocal modes below K. It measures the source for the linewidth in Section 24.')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--data',type=Path,default=Path('data'))
    ap.add_argument('--figures',type=Path,default=Path('figures'))
    ap.add_argument('--skip-streams',action='store_true')
    a=ap.parse_args()
    d=a.data
    out=a.figures
    out.mkdir(exist_ok=True,parents=True)
    one()
    stackrates()
    transmission()
    tails()
    bulk()
    if not a.skip_streams:streams()
