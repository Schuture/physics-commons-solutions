"""Tables and vector graphics for the paper, using saved results."""
from pathlib import Path
import os,json
ROOT=Path(__file__).resolve().parents[2]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.tmp'/'mplconfig'))
os.environ.setdefault('XDG_CACHE_HOME',str(ROOT/'.tmp'/'plotcache'))
from ensemble import OUT, np, M, ZC, TF, argparse
from analyze import get_pred,ensemble,pred_cells,bands,contrasts,se
from targets import rho, Kbars
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

PAPER=OUT.parent/'paper'
ink='#1a3146';teal='#007473';purple='#734884';amber='#c4551b';gray='#567185'
pale='#dfebe9';faint='#e4e9ed';light='#8296a5';rose='#ac3051'
cmap=LinearSegmentedColormap.from_list('current',['#092f54','#0e648d','#4f9dbc','#b0d4e4','#f8f9f5','#ffdca1','#ee9650','#bf451f','#781c31'])
mpl.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.titlesize':10.2,'axes.titlecolor':ink,
   'axes.titleweight':'semibold','text.color':ink,'axes.edgecolor':light,
   'axes.labelcolor':ink,'xtick.color':gray,'ytick.color':gray,
   'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.65,
   'axes.axisbelow':True,'xtick.major.width':.6,'ytick.major.width':.6,
   'xtick.major.size':2.6,'ytick.major.size':2.6,'xtick.labelsize':8.4,'ytick.labelsize':8.4,
   'grid.linewidth':.5,'grid.color':faint,'legend.frameon':False,'legend.fontsize':8.6,
   'pdf.fonttype':42,'ps.fonttype':42,'mathtext.fontset':'dejavusans'})
def save(fig,name):
    fig.savefig(PAPER/(name+'.pdf'),bbox_inches='tight',pad_inches=.035,metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
def get(name):
    with np.load(OUT/(name+'.npz')) as f:return dict(f)
def js(name):
    with open(OUT/(name+'.json')) as f:return json.load(f)
def common(ax):
    ax.grid(axis='y');ax.tick_params(pad=3)
def profiles():
    fig,axs=plt.subplots(2,2,figsize=(7.3,3.55),sharey='row',sharex=True)
    fig.subplots_adjust(left=.1,right=.99,hspace=.14,wspace=.085,bottom=.155,top=.79)
    wave=get('launch_pair')
    y=np.linspace(-2.5,2.5,1201)
    t=(wave['x0']+np.arange(len(wave['q0_A']))*wave['dx'])/wave['L']
    sel=(abs(t)<=2.5)
    for j,name in enumerate('AB'):
        ax=axs[0,j]
        ax.set_title('Pattern '+name,pad=6)
        for k,color in enumerate((teal,purple,amber)):
            ax.plot(y,rho(y,k,1-2*j,False),lw=1.4,c=color,label=['Right-moving','Central','Left-moving'][k])
        ax.set(xlim=(-2.5,2.5),ylim=(-.004,.177),yticks=[0,.05,.10,.15])
        common(ax)
        ax=axs[1,j]
        q=wave['q0_'+name]
        ax.fill_between(t[sel],0,abs(q[sel]),color=teal,alpha=.24,linewidth=0)
        ax.plot(t[sel],abs(q[sel]),color=ink,lw=.55)
        ax.set(ylim=(0,None),xlabel=r'Position $X$',xticks=range(-2,3))
        common(ax)
    axs[0,0].set_ylabel(r'Population $\rho_j$')
    axs[1,0].set_ylabel(r'Amplitude $|q_N|$')
    fig.legend(*axs[0,0].get_legend_handles_labels(),ncol=3,loc='upper center',
               bbox_to_anchor=(.54,1.02),handlelength=2.6)
    save(fig,'profiles')

def readout(n=4096):
    fig,axs=plt.subplots(3,2,figsize=(7.3,5.25),sharey='row',sharex=True)
    fig.subplots_adjust(left=.128,right=.99,hspace=.19,wspace=.085,bottom=.102,top=.851)
    edges=np.arange(-2,2.01,.25)
    mid=(edges[1:]+edges[:-1])/2
    raw=bands(ensemble(n),.25)
    p=pred_cells(get_pred()[1],.25)
    for j,name in enumerate('AB'):
        axs[0,j].set_title('Pattern '+name,pad=6)
        for k,(phase,dim) in enumerate([(0,2),(1,2),(1,3)]):
            ax=axs[k,j];common(ax)
            a=raw[:,j,phase,:,dim];d=p[j,phase,:,dim]
            # Top row is an actual measurement of the isolated-position preparation.
            b=raw[:,j,2,:,dim].mean(axis=0) if k==0 else p[j,2,:,dim]
            ax.stairs(b,edges,lw=1.15,color=amber,ls=(0,(3,1.5)),baseline=None,
                      label='Control',zorder=1)
            ax.stairs(d,edges,lw=1.4,color=teal,baseline=None,label='Prediction',zorder=2)
            ax.errorbar(mid,a.mean(axis=0),yerr=1.96*se(a),fmt='o',c=ink,ecolor=ink,lw=.75,
                        mec='white',mew=.36,ms=3.6,capthick=.5,capsize=1.8,label='Field',zorder=3)
            ax.set(xlim=(-2,2),xticks=range(-2,3))
            if j==0:
                ax.set_ylabel([r'Launch  $n_2$',r'Output  $n_2$',r'Output  $I$'][k],labelpad=6)
            if k==2:ax.set_xlabel(r'Position $X$')
        axs[0,j].set_ylim(-.01,.165)
        axs[1,j].set_ylim(bottom=-.007)
    handles=[Line2D([],[],color=teal,lw=1.5,label='Target or kinetic prediction'),
             Line2D([],[],color=ink,ls='',marker='o',ms=3.8,label='From the field'),
             Line2D([],[],color=amber,ls=(0,(3,1.5)),lw=1.2,label='Control')]
    fig.legend(handles=handles,ncol=3,loc='upper center',bbox_to_anchor=(.55,1.),handlelength=2.5)
    save(fig,'readout')

def maps(n=2048):
    d=get('maps_prediction')
    m=get(f'maps_{n}')['observed']
    x,y=d['xi'],d['eta']
    a=d['theory'][-1]
    h=(x[1]-x[0])/2
    values=[v[0]-v[1] for v in (a[:,1],m.mean(axis=0)[:,1],a[:,2])]
    bound=np.ceil(10*np.max(np.abs(values)))*.1
    fig,axes=plt.subplots(3,3,figsize=(7.4,3.9),sharex=True,sharey=True)
    fig.subplots_adjust(left=.134,right=.99,wspace=.08,hspace=.14,bottom=.265,top=.897)
    for j in range(3):
        ax=axes[0,j];ax.set_title(r'$X='+str(j-1)+'$',pad=5)
        for i in range(3):
            ax=axes[i,j]
            im=ax.imshow(values[i][j],cmap=cmap,vmin=-bound,vmax=bound,origin='lower',
                 extent=(x[0]-h,x[-1]+h,y[0]-h,y[-1]+h),aspect='auto',interpolation='nearest')
            ax.set(xticks=(-.5,0,.5),yticks=(.8,1.,1.2))
            if j==0:
                ax.text(-.245,.5,['Kinetic','Field','Free'][i],transform=ax.transAxes,
                        rotation=90,ha='center',va='center',weight='semibold')
            if i==2:ax.set_xlabel(r'$\mathrm{Re}\, z$',labelpad=1.5)
            for side in ax.spines.values():
                side.set_visible(True);side.set_linewidth(.45)
    cb=fig.colorbar(im,cax=fig.add_axes([.292,.086,.54,.028]),orientation='horizontal',ticks=np.linspace(-bound,bound,5))
    cb.set_label('Smoothed density difference     A minus B',labelpad=1)
    cb.outline.set_linewidth(.45)
    print('map scale',bound,'data range',np.min(values),np.max(values))
    save(fig,'maps')

def forecast():
    from forecast import contrasts as pair_stat
    y=pair_stat(bands(ensemble(512),1.)[:,:,:2,1:3])[:,1]
    p=pair_stat(get('forecast_main')['val'])[:,2]
    y=y[:len(p)]
    lim=pair_stat(pred_cells(get_pred()[1],1.,1.))[1]
    fig,axs=plt.subplots(1,2,figsize=(7.1,3.5))
    fig.subplots_adjust(left=.09,right=.985,bottom=.24,top=.89,wspace=.28)
    for j,ax in enumerate(axs):
        lo,hi=min(y[:,j].min(),p[:,j].min()),max(y[:,j].max(),p[:,j].max())
        w=(hi-lo)*.08
        ends=lo-w,hi+w
        ax.grid(True)
        ax.plot(ends,ends,color=ink,lw=1.05)
        ax.axhline(lim[j],lw=1.1,color=amber,ls=(0,(4,3)))
        ax.scatter(y[:,j],p[:,j],s=19,alpha=.82,c=teal if j==0 else purple,
                   linewidth=.45,edgecolor='white',zorder=3)
        ax.set(xlim=ends,ylim=ends,xlabel='Downstream measurement')
        ax.set_title([r'Intensity  $\mathcal{C}$',r'Band population  $\mathcal{S}$'][j],loc='left')
        if j==0:ax.set_ylabel('Forecast from launch scan',labelpad=4)
        ax.set_aspect('equal',adjustable='box')
        ax.tick_params(pad=3)
    fig.legend([Line2D([],[],color=ink,lw=1.05),Line2D([],[],color=amber,lw=1.1,ls=(0,(4,3)))],
               ['Perfect prediction','Continuum prediction for the target'],ncol=2,
               handlelength=2.9,loc='lower center',bbox_to_anchor=(.53,.005))
    save(fig,'comparison')

def optics():
    pilot=js('pilot_summary')['main']
    dev=js('device_summary')['main']
    tx=js('tx_summary')
    ref=tx['main']
    rows=[
         ('32    Dressed reference',pilot['reference'],ink),
         ('32    15 GHz IQ',pilot['IQ_received'],amber),
         ('32    15 GHz amplitude / phase',pilot['AP_delay_received'],amber),
         ('32    15 GHz programmed IQ',dev['loss_0_rx'],amber),
         ('128    Dressed reference',ref['reference'],ink),
         ('128    Cutoff 6',ref['K6'],teal),
         ('128    Cutoff 14, 5% noise',ref['K14p05'],teal),
         ('256    Dressed reference',tx['large']['reference'],ink),
         ('256    Cutoff 14, 1% noise',tx['large']['K14p01'],teal)]
    if (OUT/'stitch_summary.json').is_file():
        a=js('stitch_summary')['main']
        rows[7:7]=[('128    Four slices, quantized',a['quantized_received'],purple),
                   ('128    Four slices, 10% noise',a['noisy_received'],purple)]
    limits=[(-.025,.537),(-.005,.102)]
    ticks=[np.arange(0,.51,.1),np.arange(0,.101,.02)]
    titles=['Intensity contrast  '+r'$\mathcal{C}$','Population contrast  '+r'$\mathcal{S}$']
    # Draw the target calculation as a line. The interval certificates
    # are quoted separately in the text.
    targets=np.array(js('summary')['4096']['contrast_target'])[1]
    fig,axs=plt.subplots(1,2,figsize=(7.27,3.45),sharey=True)
    fig.subplots_adjust(left=.306,right=.988,bottom=.15,top=.845,wspace=.14)
    y=np.arange(len(rows))
    for j,ax in enumerate(axs):
        ax.grid(axis='x',lw=.55)
        ax.axvline(0,color=gray,ls=(0,(3.,2.)),lw=.9)
        ax.axvline(targets[j],color=teal,lw=1.15)
        ax.set(xlim=limits[j],xticks=ticks[j],ylim=(len(rows)-.5,-.65))
        for i,(label,r,c) in enumerate(rows):
            if i and label.split()[0]!=rows[i-1][0].split()[0]:
                ax.axhline(i-.5,color=light,lw=.56)
            t=r['contrast']
            mid=float(t['mean'][1][j])
            err=1.96*float(t['se'][1][j])
            ax.errorbar(mid,i,xerr=err,lw=1.1,ms=4.4,capsize=2.4,mew=.9,
                       fmt='s' if c==ink else 'o',mfc='white' if c==ink else c,
                       color=c,ecolor=c,elinewidth=1.08)
        ax.set_yticks(y,[r[0].split(None,1)[1] for r in rows])
        if j==0:
            for i,(label,_,_) in enumerate(rows):
                num=label.split()[0]
                if not i or num!=rows[i-1][0].split()[0]:
                    ax.text(-.999,i,num,transform=ax.get_yaxis_transform(),ha='left',va='center',fontsize=8.5,color=ink,weight='bold')
            ax.text(-.999,1.045,r'$N$',transform=ax.transAxes,ha='left',va='bottom',fontsize=9,weight='bold',color=ink)

        ax.tick_params(axis='y',length=0,pad=6,labelcolor=ink)
        ax.set_title(titles[j],pad=8)
        ax.spines['left'].set_visible(False)
    fig.legend(handles=[Line2D([0],[0],lw=1.1,c=teal,label='Kinetic limit'),
                 Line2D([0],[0],lw=.9,color=gray,ls='--',label='Free limit')],
               ncol=2,loc='lower center',bbox_to_anchor=(.616,-.027))
    save(fig,'optics')



def tex():
    d=js('summary')
    line=[];nums=[]
    def cell(w,e):return f'$ {w:.5f}'+r'\pm'+f'{e:.5f}$'
    for n in (128,512,2048,4096):
        a=d[str(n)]
        m=np.array(a['contrast_mean']);e=np.array(a['contrast_se'])
        r=a['width_0.25']
        v=[r[k]['bands']['mean_rmse'] for k in ['propagated','free_comparison']]
        line.append(' & '.join([f'{n:,}',str(a['pairs'])]+
               [cell(w,sd) for w,sd in zip(m[1],e[1])]+[f'{q:.5f}' for q in v])+r'\\')
    def command(key,text):nums.append(r'\newcommand{'+chr(92)+key+'}{'+text+'}')
    command('mainContrast',f'{m[1,0]:.4f}'+r'\pm'+f'{e[1,0]:.4f}')
    command('resultscomment',r'At $4{,}096$ poles the launch intensity contrast is '+cell(m[0,0],e[0,0])+
          r'. The RMS error of the three launch band means is '+f"{r['launch']['bands']['mean_rmse']:.5f}"+
          r', compared with '+f"{r['isolated_vs_requested']['bands']['mean_rmse']:.5f}"+
          r' if the assigned locations are those of isolated solitons.')
    command('countPairs',str(a['pairs']))
    (PAPER/'table.tex').write_text('\n'.join(line)+'\n')
    (PAPER/'numbers.tex').write_text('\n'.join(nums)+'\n')
    print('table',*line,sep='\n')

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--only',nargs='+',default=['profiles','readout','maps','optics','forecast','tex'])
    args=ap.parse_args()
    for what in args.only:
        {'profiles':profiles,'readout':readout,'maps':maps,'forecast':forecast,'optics':optics,'tex':tex}[what]()

