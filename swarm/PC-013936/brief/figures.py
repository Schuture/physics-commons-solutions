#!/usr/bin/env python3
"""Vector diagrams for the short paper. Run in this directory."""
import os, re
from fractions import Fraction
from pathlib import Path
from math import sqrt
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":9.2,
                     "svg.fonttype":"path","svg.hashsalt":"paired"})
teal="#00655f"; ink="#112d39"; orange="#bd4818"; grey="#546e78"
lines=Path("../checks/certified.txt").read_text().splitlines()
data=[line.split() for line in lines if line.startswith("RESULT")]
x=[float(Fraction(row[1])) for row in data]
y=[-float(row[2][1:]) for row in data]
dy=[float(row[4][:-1]) for row in data]
assert len(x)==8 and max(dy)<1e-8

def save(fig,name):
    fig.savefig(name+".svg",metadata={'Date':None})
    plt.close(fig)

# Eight certified point estimates, explicitly no curve through the data.
fig=plt.figure(figsize=(7.0,2.10))
ax=fig.add_axes([.086,.20,.884,.66])
ax.set_xscale('log')
ax.set_xlim(.205,12.5);ax.set_ylim(-.014,.264)
for s in ax.spines.values(): s.set_visible(False)
ax.set_yticks([0,.05,.10,.15,.20,.25],["0",".05",".10",".15",".20",".25"])
ax.set_xticks(x,["¼","½","1","2","3","4","5","10"])
ax.tick_params(axis="both",which="both",length=0,colors=ink,pad=3)
ax.yaxis.grid(True,color="#dbe3e4",lw=.7)
ax.vlines(x,0,y,color="#8fbab6",lw=2)
ax.errorbar(x,y,yerr=dy,fmt="o",ms=6.4,color=teal,mec="white",mew=.6,zorder=4)
for i in (1,4):
    ax.plot(x[i],y[i],"o",ms=7.2,color=orange,mec='white',mew=.6,zorder=5)
    ax.annotate(f"{y[i]:.5f}", (x[i],y[i]),xytext=(0,9),textcoords="offset points",
                ha="center",color=orange,fontsize=8.5,fontweight="bold",
                bbox={"facecolor":"white","edgecolor":"none","pad":.3})
fig.text(.085,.935,r"Sixth-cumulant deficit   $300\,\mathcal{C}/d^2$",color=ink,weight="bold",fontsize=10)
fig.text(.972,.935,r"Repulsion   $c/d$  (log scale)",ha="right",color=grey,fontsize=9)
save(fig,"deficit")

# The two possible orderings, arbitrary lengths. Heights in the drawing
# distinguish partners, not a mathematical density.
fig=plt.figure(figsize=(7.0,2.15))
ax=fig.add_axes([0,0,1,1])
ax.set_xlim(-.25,10.35);ax.set_ylim(-.25,4.8);ax.axis("off")
def label(x,y,t,c=ink,**kw):
    ax.text(x,y,t,color=c,ha='center',va='center',**kw)
def intervals(y,overlap):
    left=2.15; right=10.
    middle=(4.45,7.7)
    am,bp=middle if overlap else middle[::-1]
    label(.66,y+.40,"Overlap" if overlap else "Gap",weight="bold",fontsize=10)
    for a,b,z,col,s in ((left,bp,y+.68,teal,"+k"),(am,right,y+.13,orange,"−k")):
        ax.plot([a,b],[z,z],color=col,lw=4.6,solid_capstyle="round")
        label(1.55,z,s,c=col,weight="bold")
        for x in a,b: ax.plot([x,x],[z-.12,z+.12],color=col,lw=1)
    t=["$A_+$","$A_-$" if overlap else "$B_+$","$B_+$" if overlap else "$A_-$","$B_-$"]
    for a,b in zip([left,*middle,right],t):
        ax.plot([a,a],[y-.10,y+.96],ls=(0,(2,2)),lw=.65,color="#8da5ac",zorder=-1)
        label(a,y+1.23,b,fontsize=10)
    for x,txt in [(3.30,r"$a_+$"),(6.075,r"$a_++a_-$" if overlap else r"$a_+-a_-$"),(8.85,r"$a_+$")]:
        label(x,y-.34,txt,fontsize=10,c=grey)
    label(1.10,y-.34,"source",fontsize=8.5,c=grey)
intervals(3.08,True);intervals(.58,False)
save(fig,"intervals")

# The scaled strip and the integrands of the leading residuals.
fig=plt.figure(figsize=(7,2.18))
left=fig.add_axes([.07,.195,.36,.64])
right=fig.add_axes([.595,.195,.36,.64])
for ax in (left,right):
    ax.spines[['top','right']].set_visible(False)
    ax.spines[['bottom','left']].set_color("#9db0b7")
    ax.tick_params(axis="both",length=2.5,color=grey,labelcolor=ink,labelsize=8)
    ax.set_xticks([0,.5,1]); ax.set_xlim(0,1)
t=np.linspace(0,1,200)
left.set_yticks([0,.5,1]); left.set_ylim(0,1)
left.fill_between(t,0,1-t,color="#fae0d2")
left.fill_between(t,1-t,1,color="#dbefed")
left.plot(t,1-t,lw=2,color=ink)
left.text(.08,.22,r"$W_t < 0$",color=orange)
left.text(.50,.75,r"$W_t > 0$",color=teal)
left.text(.5,-.27,r"fraction of tilt  $t$",ha="center",color=grey)
left.set_title(r"Velocity zero  $x=1-t$",loc="left",color=ink,fontsize=10,pad=10)
right.set_ylim(0,2);right.set_yticks([0,1,2]);right.set_xlim(0,1)
right.plot(t,2*t**3,ls=(0,(4,2)),lw=1.9,color=orange)
right.plot(t,t**3*(1+t*t),lw=2,color=teal)
right.fill_between(t,0,t**3*(1+t*t),color="#dbefed")
right.text(.02,1.43,r"fixed sign  $1/2$",color=orange)
right.text(.02,.96,r"BFT  $5/12$",color=teal)
right.set_title("Integrated residual weights",loc="left",color=ink,fontsize=10,pad=10)
right.text(.5,-.54,r"scaled rapidity  $x=k/(b_*\lambda)$",ha="center",color=grey)
save(fig,"strip")

# Read the certified gap midpoints and radii. All values in c^2 units.
lines=Path("../checks/variance.txt").read_text().splitlines()
gaps=[row.split() for row in lines if row.startswith('GAP')]
assert len(gaps)==4
gap=lambda i:1.e6*float(gaps[i][2][1:])
rad=lambda i:1.e6*float(gaps[i][4][:-1])
fig=plt.figure(figsize=(7,1.83))
ax=fig.add_axes([.21,.23,.75,.595])
for s in ax.spines.values():s.set_visible(False)
ax.set_xticks([-10,-5,0,5,10])
ax.tick_params(axis='x',which='both',colors=grey,labelsize=8,length=0)
ax.tick_params(axis='y',which='both',colors=ink,length=0,pad=6)
ax.set_xlim(-11.55,11.55)
ax.set_yticks([1,0],[r'$d_L=c/3$',r'$d_L=0$'])
ax.set_ylim(-.42,1.58)
ax.axvline(0,lw=1,color=ink)
for i in range(2):
    y=1-i
    ax.axhline(y,color="#e1e6e8",lw=.7)
    for sign,idx,col in [(-1,2*i+1,orange),(1,2*i,teal)]:
        x=sign*gap(idx)
        ax.plot([0,x],[y,y],color=col,lw=2.2)
        ax.errorbar([x],[y],xerr=rad(idx),fmt="o",color=col,mec="white",mew=.6,ms=7,zorder=5)
        val=f'{x:+.3f}'.replace('-','−')
        ax.text(x,y+.16,val,color=col,ha='center',va='bottom',fontsize=8.5,weight="bold")
    ax.plot([0],[y],"o",ms=6,color=ink,mec="white",mew=.65)
fig.text(.015,.918,r'$d_R=c$',color=ink,fontsize=10)
for x,txt,col in [(.33,'Fixed tilt',orange),(.585,'BFT',ink),(.84,'Paired',teal)]:
    fig.text(x,.918,txt,color=col,weight="bold",fontsize=9.7,ha='center')
fig.text(.58,.021,r'Variance excess relative to BFT, in units of $10^{-6}c^2$',ha='center',color=grey,fontsize=8.8)
save(fig,"junction")
