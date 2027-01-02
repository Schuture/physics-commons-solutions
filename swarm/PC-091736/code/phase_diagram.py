"""Plot Corollary 15 and the group hierarchy with exact interval endpoints.
Output directory is supplied explicitly or defaults to the submission root.
No point sampling is used to locate the breakpoints.
"""
import argparse
import os
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
os.environ.setdefault("MPLCONFIGDIR",str(Path(".tmp/mpl").absolute()))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from split_law import least

def tiles(k):
    # x = zeta/k = 5 b/(6k). The possible affine pieces in zeta have
    # integer intercepts in 0..k and slopes 3u/8+v with 0<=u<=4,
    # 0<=v<=2. Include all crossings, then merge equal regions.
    a=F(5,3)
    slopes={3*F(i,8)+j for i in range(5) for j in range(3)}
    xn=F(3,2)
    pts={F(0),xn}
    for t,w in combinations(slopes,2):
        pts.update(z for h in range(1,k+1) if 0<(z:=h/abs(t-w)/k)<xn)
    pts=sorted(pts)
    def answer(x):return least(2*k,2*k*x/a,a)
    intervals=[]
    for l,r in zip(pts,pts[1:]):
        q=answer((l+r)/2)
        if intervals:
            assert answer(l)==min(intervals[-1][2],q)
        if intervals and q==intervals[-1][2]:
            intervals[-1][1]=r
        else:intervals.append([l,r,q])
    assert answer(0)==2 and answer(xn)==intervals[-1][2]
    return intervals

def render(out):
    data={k:tiles(k) for k in range(1,13)}
    colors={2:'#1F526A',3:'#22827C',4:'#B0DACA',5:'#FED287',6:'#CE4E33'}
    dark='#102F3D'
    muted='#496272'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,
                         'svg.fonttype':'path','svg.hashsalt':'groups','pdf.fonttype':42})
    fig=plt.figure(figsize=(12.0,7.45),facecolor='white')
    fig.text(.039,.942,'Smallest photon group giving the full information order',
             fontsize=19,weight='bold',color=dark)
    fig.text(.04,.895,r'Phase variance proportional to lag$^{5/3}$    $\cdot$    '
             r'$k=\lfloor j/2\rfloor$    $\cdot$    Rate $\lambda \asymp \delta^{-b}$,  $b>0$',
             fontsize=12,color=muted)
    fig.text(.04,.836,'Photons',fontsize=11,color=dark,weight='bold')
    for q in range(2,7):
        pos=.12+(q-2)*.054
        fig.add_artist(Rectangle((pos,.825),.044,.04,transform=fig.transFigure,color=colors[q],lw=0))
        fig.text(pos+.022,.845,str(q),fontsize=12,color=dark if q in (4,5) else 'white',
                 ha='center',va='center',weight='bold')
    ax=fig.add_axes([.133,.187,.829,.599])
    ax.set_xlim(0,1.5)
    ax.set_ylim(12.5,.5)
    for k,seq in data.items():
        for l,r,q in seq:
            ax.add_patch(Rectangle((float(l),k-.452),float(r-l),.904,facecolor=colors[q],lw=0))
            x=float(l+r)/2
            if abs(x-1)<.025:x+=.045
            ax.text(x,k,str(q),color=dark if q in (4,5) else 'white',weight='bold',
                    fontsize=9.5 if r-l<F(1,16) else 11,ha='center',va='center')
        ax.text(-.162,k,str(k),ha='center',va='center',fontsize=12,weight='bold',color=dark)
        ax.text(-.025,k,f'{2*k}, {2*k+1}',ha='right',va='center',fontsize=11,color=muted)
    ax.text(-.162,.25,r'$k$',ha='center',color=dark,fontsize=12)
    ax.text(-.025,.25,r"Target $j$",ha='right',color=dark,fontsize=11)
    ax.axvline(1,color='white',lw=3.75,zorder=2)
    ax.axvline(1,color=dark,lw=1.35,zorder=3,ls=(0,(3,3)))
    ax.text(1,-.15,'Calibrated onset',ha='center',va='center',fontsize=12,weight='bold',color=dark)
    ax.set_yticks([])
    ax.set_xticks([0,.25,.5,.75,1,1.25,1.5],['0','0.25','0.5','0.75','1','1.25','1.5'])
    ax.tick_params(axis='x',length=0,pad=6,colors=muted)
    for sp in ax.spines.values():sp.set_visible(False)
    ax.set_xlabel(r'Rate exponent relative to calibrated onset     $b\,/\,(6k/5)$',color=dark,labelpad=8,fontsize=12)
    fig.text(.04,.058,'At a boundary, take the smaller neighboring group size. Each moment requires enough stations for '+r'$j\leq 2m-2$.',fontsize=10,color=muted)
    fig.text(.04,.027,r'For $b\leq 0$ the answer is two. Above the plotted range, two suffice until the singleton threshold at $b/(6k/5)=8/3$.',fontsize=10,color=muted)
    fig.savefig(out/'phase_diagram.png',dpi=170)
    fig.savefig(out/'phase_diagram.svg',metadata={'Date':None})
    print('k | right endpoint in b/(6k/5), group size immediately to its left')
    for k,seq in data.items():
        print(k,'|','   '.join(str(r)+', '+str(q) for l,r,q in seq))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--out',type=Path,default=Path(__file__).resolve().parents[1])
    render(ap.parse_args().out)
