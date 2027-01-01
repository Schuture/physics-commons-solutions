"""Rebuild the analytic vector figures. No laboratory measurements."""
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, Circle
from matplotlib import ticker
import numpy as np

N="#17354d"; T="#086965"; R="#ae412e"; G="#485f6f"; B="#1b618f"; L="#dce7ea"; E="#eff6f6"; W="#ffffff"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8.5,"mathtext.fontset":"dejavusans",
                     "text.color":N,"axes.labelcolor":N,"xtick.color":G,"ytick.color":G,
                     "axes.edgecolor":L,"axes.labelsize":8.5,"pdf.fonttype":42,
                     "axes.spines.right":False,"axes.spines.top":False,"axes.linewidth":.75,
                     "xtick.major.size":3,"ytick.major.size":0,"figure.facecolor":"white"})
def phases():
    fig,axs=plt.subplots(1,3,figsize=(7.1,2.85),sharey=True)
    fig.subplots_adjust(.104,.265,.984,.80,wspace=.155)
    for i,(ax,title) in enumerate(zip(axs,["Path leakage","Motion tails","Pair timing"])):
        ax.grid(True,axis="y",c=L,lw=.7)
        ax.set_ylim(.94,2.06)
        ax.set_yticks([1.,1.25,1.5,1.75,2.],["1","","1.5","","2"])
        ax.text(0,1.19,chr(65+i),transform=ax.transAxes,fontsize=10,weight="bold",color=T)
        ax.text(.115,1.19,title,transform=ax.transAxes,fontsize=10,weight="bold")
        ax.axhline(2,c=G,lw=1.3,ls=(0,(3,2)))
        ax.text(.50,1.048,"position camera",color=G,ha="center",transform=ax.transAxes,fontsize=7.5)
    x=np.linspace(0,2.5,201)
    a,b,c=axs
    a.set_ylabel(r"Log cost  $\log n\,/\, [m\log(m/\Delta)]$",labelpad=4)
    a.set_xlim(0,2.5); a.set_xticks([0,1,2])
    a.plot(x,np.full_like(x,2),color=R,lw=2,zorder=2)
    a.plot(x,2-np.minimum(x/2,1),color=T,lw=2)
    a.text(1.43,1.84,"common reset",color=R,ha="center",fontsize=7.6)
    a.text(.13,1.25,"independent\nstages",color=T,fontsize=7.6)
    a.set_xlabel(r"Power slope  $u$"+"\n"+r"$c\propto(\Delta/m)^u$")
    b.set_xlim(0,1); b.set_xticks([0,.5,1],["0","½","1"])
    b.plot([0,1],[1,2],color=R,lw=2)
    b.plot([0,1],[1,1],color=T,lw=2)
    b.text(.035,1.76,"fresh or\nseparable",color=R,fontsize=7.6)
    b.text(.98,1.09,"shared + joint",color=T,ha="right",fontsize=7.6)
    b.set_xlabel(r"Tail index  $1/p$"+"\n"+r"$0$  bounded,  $1$  Laplace")
    c.set_xlim(0,1.5); c.set_xticks([0,.5,1,1.5],["0","½","1","1½"])
    c.plot(x,np.full_like(x,1.5),color=R,lw=2)
    c.plot(x,1+.5*np.maximum(1-x,0),color=T,lw=2)
    c.text(.74,1.59,"accidental pairs",color=R,ha="center",fontsize=7.6)
    c.text(1.435,1.275,"smooth\nresidual",color=T,ha="right",fontsize=7.6)
    c.set_xlabel(r"Error slope  $u$"+"\n"+r"$f\propto m^{-u}$")
    fig.savefig("phases.pdf")
    plt.close(fig)

def bench():
    fig=plt.figure(figsize=(7.1,2.85))
    ax=fig.add_axes([0,0,1,1]); ax.set_axis_off();ax.set_xlim(0,710);ax.set_ylim(0,285)
    def label(x,y,s,col=N,size=8.5,bold=False,ha="center",**kw):
        ax.text(x,y,s,color=col,fontsize=size,fontweight="bold" if bold else "normal",ha=ha,va="center",**kw)
    def box(x0,x1,y0,y1,c=E,edge=L):
        ax.add_patch(FancyBboxPatch((x0,y0),x1-x0,y1-y0,boxstyle="round,pad=0,rounding_size=4",fc=c,ec=edge,lw=.8,zorder=2))
    def line(x1,y1,x2,y2,c=G,lw=1.25,**kw):
        ax.plot([x1,x2],[y1,y2],c=c,lw=lw,solid_capstyle="round",zorder=1,**kw)
    label(0,270,"A",T,11,True,ha="left"); label(22,270,"Four paths of one photon",N,10.2,True,ha="left")
    label(372,270,"B",T,11,True,ha="left"); label(394,270,"Two photons with a shared tilt",N,10.2,True,ha="left")
    line(356,30,356,281,L,.85)
    label(21,234,"Strip",G,8)
    label(129,234,"First fold",G,8); label(233,234,"Second fold",G,8);label(316,234,"Tap",G,8)
    ys=[208,165,122,79]
    for i,y in enumerate(ys):
        ax.add_patch(Rectangle((2,y-17),40,34,facecolor=E if i%2==0 else "#e6eef7",edgecolor=W))
        label(22,y,r"$"+["-3/4","-1/4","+1/4","+3/4"][i]+"$",N)
        out=ys[[0,2,1,3][i]]
        line(42,y,108,out,B)
        line(150,y,212,out,T if i%2==0 else G)
        line(254,y,294,y,T if i==0 else G)
        box(294,337,y-13,y+13,T if i==0 else E,T if i==0 else L)
        label(316,y,["DD","DB","BD","BB"][i],W if i==0 else N,8.1,True)
    for x0,sym in [(108,"A"),(212,"B")]:
        for j in [0,2]:
            box(x0,x0+42,ys[j+1]-10,ys[j]+10)
            label(x0+21,(ys[j]+ys[j+1])/2,r"$"+sym+"$",T,10.2,True)
            label(x0+30,ys[j],"D",T,7.4,True)
            label(x0+30,ys[j+1],"B",G,7.4,True)
    label(169,34,"Even settings retain DD and DB",T,8.6,True)
    label(169,13,"Odd setting reads the sign outputs of the second fold",G,7.55)
    for i,(y,mu,ph) in enumerate([(195,"U","+"),(109,"V","-")]):
        box(376,445,y-17,y+17)
        label(410.5,y,r"$\Delta "+mu+"$",N,10)
        line(445,y,541,y,B)
        line(581,y,642,y,T)
        box(642,706,y-16,y+16,T,T)
        label(674,y,"Count "+str(i+1),W,7.5,True)
    box(463,507,86,218,"#f9eae6","#ecd5ce")
    label(485,152,r"$Z$",R,12,True)
    label(485,234,"Shared",R,7.8)
    label(410,234,"Independent",G,7.8)
    label(561,234,"Overlap",G,7.8)
    box(541,581,86,218)
    line(542,106,580,196,T)
    label(561,152,"50:50",T,8.1,True)
    line(674,179,674,125,G,1.1,ls=(0,(2,2)))
    label(682,152,"&",N,8.2,True,ha="left")
    label(542,52,"Count coincidences",T,8.6,True)
    label(542,27,r"$P_{\rm split}=[1-v\,\mathrm{sinc}^2(\Delta(U-V))]/2$",N,9.5)
    fig.savefig("bench.pdf")
    plt.close(fig)

def test():
    xx=np.arange(113,201)
    fig,ax=plt.subplots(figsize=(7.1,2.25));fig.subplots_adjust(.102,.245,.985,.953)
    def prob(p):return np.array([math.comb(200,int(i))*p**int(i)*(1-p)**(200-int(i)) for i in xx])
    y1,y2=prob(.740195),prob(.88289125)
    ax.set_xlim(120,198);ax.set_ylim(0,.111)
    ax.set_yticks([0,.04,.08],["0","4%","8%"])
    ax.set_axisbelow(True);ax.grid(axis="y",lw=.7,color=L)
    ax.bar(xx,y1,width=.91,color=R,alpha=.89);ax.bar(xx,y2,width=.91,color=T,alpha=.89)
    ax.axvline(167.5,lw=1.15,ls="--",color=N)
    ax.text(166.1,.106,"168 wins",ha="right",va="top",fontsize=8.8,fontweight="bold")
    ax.text(120.5,.078,"Separable ceiling",color=R,weight="bold")
    ax.text(120.5,.066,r"$p=0.740195$",color=R)
    ax.text(185,.081,"HOM",color=T,weight="bold")
    ax.text(185,.068,r"$p\simeq0.883$",color=T)
    ax.set_xlabel("Correct decisions in 200 independent rounds")
    ax.set_ylabel("Probability per score")
    fig.savefig("test.pdf")
    plt.close(fig)

def wavefront():
    fig,(a,b)=plt.subplots(1,2,figsize=(7.1,2.58))
    fig.subplots_adjust(.104,.24,.982,.837,wspace=.32)
    for i,(ax,title) in enumerate(zip((a,b),["Angular order on the disk","A second curvature"])):
        ax.grid(True,axis="y",c=L,lw=.7)
        ax.set_axisbelow(True)
        ax.text(0,1.101,chr(65+i),transform=ax.transAxes,fontsize=10.2,weight="bold",color=T)
        ax.text(.09,1.101,title,transform=ax.transAxes,fontsize=10.2,weight="bold")
    x=np.array([0,3/7,1])
    c1=(1+3*x)/8
    c2=(1-x)/2
    a.plot(x,c1,c=B,lw=1.4,ls=(0,(3,2)))
    a.plot(x,c2,c=R,lw=1.4,ls=(0,(3,2)))
    a.plot(x,np.maximum(c1,c2),c=T,lw=2.2)
    a.set_xlim(0,1)
    a.set_ylim(-.007,.538)
    a.set_yticks([0,1/8,2/7,.5],["0","1/8","2/7","1/2"])
    a.scatter([3/7],[2/7],zorder=5,facecolor=T,edgecolor=W,s=42)
    a.text(3/7,.395,"Hardest",ha='center',weight='bold',fontsize=8.5,color=T)
    a.text(.04,.092,"Same sign",fontsize=7.8,color=B)
    a.text(.962,.127,"Opposite",ha='right',fontsize=7.8,color=R)
    a.vlines(3/7,0,2/7,lw=1,color=T,ls=':')
    a.set_xticks(x,["0","3/7","1"])
    a.set_xlabel(r"Angular fraction  $|p-q|/m$")
    a.set_ylabel(r"Split cost in units of $L$")
    v=np.linspace(0,2,401)
    c=np.minimum(1,.25+v/2)
    g=.5/c
    h=np.where(g<1,1/(4-g),g/(2+g))
    b.set_ylim(1.365,2.045)
    b.set_xlim(0,2)
    b.set_yticks([10/7,5/3,7/4,2],["10/7","5/3","7/4","2"])
    b.set_xticks([0,.5,1,1.5,2],["0","½","1","1½","2"])
    b.set_xlabel(r"Astigmatism rms slope  $v$")
    b.set_ylabel(r"Log cost in units of $L$")
    b.axhline(2,c=G,lw=1.3,ls=(0,(3,2)))
    b.text(.04,1.94,"Position camera",color=G,fontsize=8)
    b.plot(v,2-2*c*h,lw=2.25,c=T)
    b.scatter([.5,1.5],[5/3,10/7],zorder=5,facecolor=T,edgecolor=W,s=38)
    b.text(1.93,1.51,"Defocus limit",color=T,ha="right",fontsize=8)
    b.text(1.87,1.794,"Mode receiver",color=T,ha='right',fontsize=8.5,fontweight='bold')
    fig.savefig("wavefront.pdf")
    plt.close(fig)



def local():
    fig,(a,b)=plt.subplots(1,2,figsize=(7.1,2.31))
    fig.subplots_adjust(.10,.237,.977,.81,wspace=.32)
    for i,(ax,title) in enumerate(zip((a,b),["Layer count at fixed power","Fluctuating propagation strength"])):
        ax.grid(True,axis="y",c=L,lw=.7)
        ax.set_axisbelow(True)
        ax.set_ylim(.945,2.044)
        ax.set_yticks([1,1.25,1.5,1.75,2],["1","1¼","1½","1¾","2"])
        ax.axhline(2,color=G,ls=(0,(3,2)),lw=1)
        ax.text(0,1.115,chr(65+i),transform=ax.transAxes,fontsize=10,weight="bold",color=T)
        ax.text(.09,1.115,title,transform=ax.transAxes,fontsize=9.45,weight="bold")
        ax.set_ylabel(r"Log cost in units of $L$")
    for h,col in [(4,R),(2,B),(1,T)]:
        x=[0,1/(2*h),.625]
        a.plot(x,[1,2-.5/h,2-.5/h],lw=2,color=col)
        a.text(.60,2-.5/h-.116,rf"$h={h}$",va="bottom",ha="right",fontsize=8.2,color=col)
    a.set_xticks([0,1/8,1/4,3/8,.5,.625],["0","⅛","¼","⅜","½","⅝"])
    a.set_xlim(0,.625)
    a.set_xlabel(r"Mixing layers per order  $K/m$")
    for h,col in [(0,R),(.5,B),(1,T)]:
        x=[0,h/2,1]
        b.plot(x,[1,1,2-h/2],lw=2,color=col)
    b.set_xlim(0,1)
    b.set_xticks([0,.25,.5,.75,1],["0","¼","½","¾","1"])
    b.set_xlabel(r"Interaction tail index  $1/p$")
    b.text(.48,1.58,r"$c$ fixed",color=R,fontsize=8,ha="right")
    b.text(.675,1.49,r"$c\sim m^{-1/2}$",color=B,fontsize=8,ha="center",rotation=25)
    b.text(.966,1.145,r"$c\sim m^{-1}$",color=T,fontsize=8,ha="right")
    fig.savefig("local.pdf")
    plt.close(fig)


def thresholds(name,titles):
    fig,(a,b)=plt.subplots(1,2,figsize=(7.1,2.58))
    fig.subplots_adjust(.09,.215,.984,.795,wspace=.285)
    for i,(ax,title) in enumerate(zip([a,b],titles)):
        ax.grid(True,axis="y",color=L,lw=.7)
        ax.set_axisbelow(True)
        ax.set_ylim(.945,2.09)
        ax.set_yticks([1,1.25,1.5,1.75,2],["1","1¼","1½","1¾","2"])
        ax.text(0,1.135,chr(65+i),transform=ax.transAxes,fontsize=10,weight="bold",color=T)
        ax.text(.077,1.135,title,transform=ax.transAxes,fontsize=9.5,weight="bold")
        ax.set_ylabel(r"Log cost in units of $L$")
    return fig,a,b

def thermal():
    fig,a,b=thresholds("thermal",["Clean field","Gaussian displacement"])
    for ax,h in [(a,1),(b,.5)]:
        x=np.linspace(0,1.5,151)
        y=2-h+np.maximum(x-h,0)
        ax.plot(x,2-h+np.abs(x-h),color=R,lw=3)
        ax.plot(x,y,color=T,lw=1.9)
        ax.set_xticks([0,.25,.5,.75,1.,1.25,1.5],["0","¼","½","¾","1","1¼","1½"])
        ax.set_xlabel(r"Brightness slope  $\alpha=\log(1+B)/L$")
        ax.set_xlim(0,1.5)
        ax.axvline(h,color=G,lw=1,ls=(0,(3,2)))
        ax.plot([h],[2-h],marker="o",color=N,ms=4)
    a.text(.03,1.60,"camera",color=R,fontsize=8)
    a.text(.05,1.085,"optical",color=T,fontsize=8)
    a.text(1.355,1.61,"both",color=N,fontsize=8,ha="right")
    b.set_ylim(1.4,2.58)
    b.set_yticks([1.5,1.75,2,2.25,2.5],["1½","1¾","2","2¼","2½"])
    b.text(.55,1.96,"camera",fontsize=8,color=R)
    b.text(.045,1.57,"optical",color=T,fontsize=8)
    b.text(1.30,2.37,"both",fontsize=8,ha="right")
    fig.savefig("thermal.pdf")
    plt.close(fig)


def labels():
    fig,a,b=thresholds("labels",["Extra photons and readout","Internal wave packets"])
    for lam,c in [(1,T),(.65,B),(.3,R)]:
        a.plot([0,lam/2,.68],[2,2-lam,2-lam],color=c,lw=2)
        a.text(.665,2-lam+.073,rf"$\lambda={lam:g}$",fontsize=8,color=c,ha="right")
    a.set_xticks([0,.15,.30,.45,.6],["0","0.15","0.3","0.45","0.6"])
    a.set_xlabel(r"Auxiliary photons per order  $q/m$")
    a.set_xlim(0,.68)
    b.plot([0,1,1.23],[2,1,1],lw=2,color=R)
    b.plot([0,.5,1.23],[2,1,1],lw=2,color=T)
    b.set_xticks([0,.25,.50,.75,1],["0","¼","½","¾","1"])
    b.set_xlabel(r"Visibility slope  $-\log(1-V)/L$")
    b.set_xlim(0,1.23)
    b.text(1.15,1.73,"one-sided\nmismatch",ha="right",color=R,fontsize=8.2)
    b.text(.034,1.23,"opposite\nerrors",color=T,fontsize=8.1)
    fig.savefig("labels.pdf")
    plt.close(fig)

def timing():
    fig,a,b=thresholds("timing",["Clean field","Gaussian displacement"])
    for ax,beta in [(a,1),(b,.5)]:
        gamma=np.linspace(0,1.6,161)
        alpha=.6
        q=np.maximum(alpha+gamma,2-beta+max(alpha-beta,0))
        d=np.maximum.reduce([alpha+gamma,2-np.maximum(alpha-gamma,0),
                             2+alpha-2*beta+0*gamma,np.minimum(2,2+alpha+gamma-2*beta)])
        ax.set_ylim(.90,2.30)
        ax.set_yticks([1,1.2,1.4,1.6,1.8,2,2.2])
        ax.set_xticks([0,.4,.8,1.2,1.6])
        ax.set_xlim(0,1.6)
        ax.set_xlabel(r"Unresolved modes  $\gamma=\log M/L$")
        ax.fill_between(gamma,q,d,color="#d7ebe7")
        ax.plot(gamma,d,color=R,lw=2.5)
        ax.plot(gamma,q,color=T,lw=1.9)
        ax.text(1,2.085,"camera",color=R,fontsize=8,ha="center")
    a.text(.19,1.095,"optical",color=T,fontsize=8,ha="center")
    a.text(.53,1.55,"gap",ha="center",fontsize=8,color=N)
    b.text(.3,1.45,"optical",color=T,fontsize=8,ha="center")
    b.text(.72,1.76,"gap",ha="center",fontsize=8,color=N)
    b.plot([0],[1.6],marker="o",ms=4,color=N,clip_on=False)
    fig.savefig("timing.pdf")
    plt.close(fig)


def squares():
    fig=plt.figure(figsize=(7.1,3.17))
    top=fig.add_axes([0,.575,1,.417])
    top.set_xlim(0,7.1);top.set_ylim(0,1.31);top.axis("off")
    top.text(.04,1.16,"A",color=T,fontsize=10,weight="bold")
    top.text(.29,1.16,"Same moments through degree three",fontsize=9,weight="bold")
    for j,(x,clr,name) in enumerate([(.43,B,"Axial"),(1.45,R,"Diagonal")]):
        top.add_patch(Circle((x,.64),.327,facecolor=E,edgecolor=L,linewidth=1.0))
        for k in range(4):
            phi=k*np.pi/2+j*np.pi/4
            top.add_patch(Circle((x+.314*np.cos(phi),.64+.314*np.sin(phi)),.046,color=clr))
        top.text(x,.059,name,ha="center",color=clr,fontsize=8)
    top.plot([2.16,6.45],[.64,.64],color=N,lw=1.3)
    for x,n in [(3.07,"x"),(4.75,"y")]:
        top.add_patch(FancyBboxPatch((x-.61,.35),1.22,.58,boxstyle="round,pad=0.015,rounding_size=0.06",
                            facecolor=W,edgecolor=T,linewidth=1.35,zorder=3))
        top.text(x,.64,r"$(I-R_"+n+r")/2$",color=T,ha="center",va="center",fontsize=10,zorder=4)
        top.plot([x,x],[.35,.15],color=L,linewidth=1.5)
        top.text(x,.034,"sum discarded",color=G,fontsize=7.3,ha="center")
    for x in (2.38,4.06,5.91):
        top.plot(x,.64,marker=">",ms=5,color=N)
    top.add_patch(FancyBboxPatch((6.00,.39),1.03,.50,boxstyle="round,pad=.018,rounding_size=0.055",
                               linewidth=0,facecolor=N,zorder=3))
    top.text(6.515,.64,"COUNT",color=W,weight="bold",va="center",ha="center",fontsize=8.5)
    ax=fig.add_axes([.045,.117,.917,.288])
    ax.text(-.046,1.33,"B",transform=ax.transAxes,color=T,fontsize=10,weight="bold")
    ax.text(-.007,1.33,"Correct decisions in 100 blinded rounds",transform=ax.transAxes,weight="bold",fontsize=9)
    ax.set_xlim(40,101);ax.set_ylim(0,.29)
    x=np.arange(40,101)
    for p,clr,s in [(.664,B,"upper bound"),(.686428635,R,"control"),(.978974305,T,"local")]:
        y=np.array([math.comb(100,j)*p**j*(1-p)**(100-j) for j in x])
        if clr==B: ax.plot(x,y,ls=(0,(3,2)),lw=1.55,color=B,zorder=4)
        else: ax.bar(x,y,width=.90,color=clr,zorder=2)
    ax.set_xticks([40,50,60,70,82,90,100])
    ax.set_yticks([]);ax.spines['left'].set_visible(False)
    ax.axvline(81.5,color=N,lw=1)
    ax.text(82.25,.223,'pass',color=N,fontsize=8)
    ax.text(41,.119,'camera ceiling\nwith tolerances',color=B,ha='left',fontsize=8)
    ax.plot([55.2,61.8],[.128,.07],color=B,lw=.65)
    ax.text(68.9,.125,'joint errors',color=R,fontsize=8,ha="center")
    ax.text(96.7,.208,'local errors',color=T,fontsize=8,ha="right")
    fig.savefig("squares.pdf")
    plt.close(fig)

def diskdesign():
    from matplotlib.colors import LinearSegmentedColormap
    fig=plt.figure(figsize=(7.1,2.25))
    colors=LinearSegmentedColormap.from_list("redblue",[R,"#f7f9fb",B])
    a=fig.add_axes([0,0,1,1])
    a.set_xlim(0,7.1);a.set_ylim(0,2.25);a.axis("off")
    a.text(.05,2.05,"A",color=T,fontsize=10,weight="bold")
    a.text(.3,2.05,"Input mode basis",color=N,fontsize=9,weight="bold")
    a.text(2.64,2.05,"B",color=T,fontsize=10,weight="bold")
    a.text(2.89,2.05,"Coherent fan-out and readout",color=N,fontsize=9,weight="bold")
    x=np.linspace(-1,1,220);x,y=np.meshgrid(x,x);r2=x*x+y*y
    for j,obj in enumerate([np.ones_like(x),x,y,2*r2-1,x*x-y*y,2*x*y]):
        xpos=.395+(j%3)*.788
        ypos=1.525-.9*(j//3)
        obj[r2>1]=np.nan
        a.imshow(obj,cmap=colors,extent=[xpos-.33,xpos+.33,ypos-.33,ypos+.33],
                 vmin=-1,vmax=1,interpolation="bilinear",origin="lower")
    for x in [2.53]:
        a.plot([x,x],[.17,1.85],color=L,lw=1.15)
    for y in (1.22,.68):
        a.plot([2.73,7.03],[y,y],color=L,lw=.7)
    for j,(s,col) in enumerate([("0",B),("1",T),("2",R)]):
        a.text(3.418+j*.885,1.797,"degree "+s,color=col,weight="bold",ha="center",fontsize=7.8)
    a.text(6.33,1.797,"output ports",color=N,ha="center",weight="bold",fontsize=7.8)
    for i,row in enumerate([["1/20","24/25","—"],["—","7/25","5/13"],["—","—","12/13"]]):
        y=1.49-.54*i
        a.text(2.82,y,"ABC"[i],color=N,weight="bold",ha="center",va="center",fontsize=9)
        for j,s in enumerate(row):
            a.text(3.418+j*.885,y,s,color=G if s=="—" else N,ha="center",va="center",fontsize=9)
        for k in range([3,6,3][i]):
            a.add_patch(Circle((5.852+.197*k,y),.062,facecolor=T))
    fig.savefig("diskdesign.pdf")
    plt.close(fig)


def sectors():
    fig=plt.figure(figsize=(7.1,2.6))
    xx=np.linspace(-1,1,601)
    x,y=np.meshgrid(xx,xx)
    z=x+1j*y
    r2=x*x+y*y
    cm=matplotlib.colors.LinearSegmentedColormap.from_list("ang",[R,"#f7e8d9",W,"#d0e8f1",B])
    fig.text(.02,.925,"A",weight="bold",color=T,fontsize=10)
    fig.text(.054,.925,"A single degree",weight="bold",fontsize=10)
    fig.text(.02,.802,"Normalized shapes at degree 12",fontsize=8.5,color=G)
    for i,h in enumerate([0,6,12]):
        ax=fig.add_axes([.018+.145*i,.315,.136,.38])
        n=(12-h)//2
        p=h+n
        val=sum((-1)**a*math.comb(p,a)*math.comb(n,a)
                *r2**(n-a)*(1-r2)**a for a in range(n+1))*(z**h).real
        val=np.where(r2<=1,val,np.nan)
        ax.imshow(val,extent=(-1,1,-1,1),cmap=cm,vmin=-.59,vmax=.59,
                  origin="lower",interpolation="bilinear")
        ax.add_patch(Circle((0,0),1,fill=False,edgecolor=N,lw=.7))
        ax.set_axis_off()
        ax.text(.5,-.16,r"$h="+str(h)+"$",transform=ax.transAxes,ha="center",fontsize=8.6)
    fig.text(.085,.076,"radial",color=T,ha="center",weight="bold",fontsize=8)
    fig.text(.375,.076,"angular",color=T,ha="center",weight="bold",fontsize=8)
    fig.text(.23,.076,"same degree",color=G,ha="center",fontsize=7)
    fig.text(.49,.925,"B",weight="bold",color=T,fontsize=10)
    fig.text(.524,.925,"Additional log cost per order",weight="bold",fontsize=10)
    ax=fig.add_axes([.555,.23,.415,.58])
    v=np.linspace(0,1,801)
    p=(1-v)/2
    q=1-p
    H=-p*np.log(np.maximum(p,1e-30))-q*np.log(q)
    extra=np.maximum(H-.36,0)
    ax.set(xlim=(0,1),ylim=(0,1.1),xticks=[0,.25,.5,.75,1],
           xticklabels=["0","0.25","0.5","0.75","1"],
           yticks=[0,.36,math.log(2),1.0],yticklabels=["0","0.36",r"$\log 2$","1"])
    ax.grid(True,axis="y",c=L,lw=.7)
    ax.fill_between(v,H+extra,H,color="#fde8df",zorder=1)
    ax.plot(v,H+extra,lw=2,color=R)
    ax.plot(v,H,lw=2,color=T)
    ax.text(.4,.95,"with leakage",ha="left",color=R,fontsize=8)
    ax.text(.14,.46,"clean",ha="left",color=T,fontsize=8)
    ax.set_xlabel(r"Fractional angular order  $h/m$",labelpad=3.5)
    fig.savefig("sectors.pdf")
    plt.close(fig)


def steering():
    from pathlib import Path
    import sys
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
    from pair_readout import dose_lower
    fig=plt.figure(figsize=(7.1,2.7))
    fig.text(.02,.91,"A",weight="bold",color=T,fontsize=10)
    fig.text(.055,.91,"Conditional score bounds",weight="bold",fontsize=10)
    fig.text(.528,.91,"B",weight="bold",color=T,fontsize=10)
    fig.text(.562,.91,"From a score to a dose ratio",weight="bold",fontsize=10)
    a=fig.add_axes([.081,.225,.397,.552])
    k=np.arange(126,201)
    a.set(xlim=(126,200),ylim=(0,.13),yticks=[0,.05,.1],yticklabels=["0","5%","10%"],
          xticks=[130,150,171,185,200])
    a.grid(True,axis="y",c=L,lw=.7)
    for p,color in ((.748,R),(.912,T)):
        y=np.array([math.comb(200,i)*p**int(i)*(1-p)**(200-int(i)) for i in k])
        a.fill_between(k,y,color=color,alpha=.11)
        a.plot(k,y,color=color,lw=1.8)
    a.axvline(171,ls=(0,(2,2)),color=N,lw=.9)
    a.text(169,.119,"171",ha="right",va="top",color=N,weight="bold",fontsize=8.5)
    a.text(131,.082,"camera",va="bottom",color=R,fontsize=8)
    a.text(182,.119,"two nulls",va="bottom",color=T,ha="center",fontsize=8)
    a.set_xlabel("Correct orders in 200 rounds")
    a=fig.add_axes([.578,.225,.391,.552])
    a.set(xlim=(165,200),ylim=(0,8),xticks=[165,171,180,190,200],
          yticks=[0,1,3,5,7],yticklabels=["0","1×","3×","5×","7×"])
    a.grid(True,axis="y",c=L,lw=.7)
    a.axhline(1,lw=1,ls=(0,(3,2)),color=G)
    a.axvspan(191,199,facecolor=T,alpha=.1)
    k=np.arange(165,201)
    a.plot(k,[dose_lower("affine",int(i))[1]/100 for i in k],lw=2,color=T)
    a.scatter([196],[4.82],s=39,facecolor=R,edgecolor=W,zorder=5)
    a.annotate("196 wins\nat least 4.82×",(196,4.82),xytext=(181,5.9),color=R,ha="center",
               arrowprops=dict(arrowstyle="-",color=R,lw=.7),fontsize=8)
    a.set_xlabel("Hypothetical wins")
    fig.savefig("steering.pdf")
    plt.close(fig)


if __name__=="__main__":
    steering()
    sectors()
    squares()
    diskdesign()
    timing()
    labels()
    thermal()
    local()
    phases()
    wavefront()
    bench()
    test()

