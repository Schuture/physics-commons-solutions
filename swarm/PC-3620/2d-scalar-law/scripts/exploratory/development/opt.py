"""Exploratory calculation only, see README.md."""
from model import *
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from step_chain import edges
from scipy.optimize import brentq
def trans(H,x,A,tab,EP):
    # param arrays length nb
    T,k,o=tab
    t=T/(1+T)
    u=(k+x*x-edges(A,x)[0]-.00025) if x else (A-k-.0001)
    def inv(y):
        y=(k-.25 if x else -k)+y
        return np.maximum(0,(y+(1+1/T)*A*A/u-u*(1-t/4))/(y*y-y*u+A*A/T+t*u*u/4))*A/.3
    return eval2(H, EP*.3/A,inv,o,it=22)
def optimize(n):
 for x in [0.,.5]:
    H=grid(x,n)
    for a in [.27,.28,.29,.295,.30,.305,.31,.32,.33,.35]:
        trial=np.array([.2,.25,.30,.35,.4,.5,.6]) if x else np.array([.5,.6,.7,.8,.9,1.,1.1])
        step=np.arange(0,.501,.05)
        T,o=np.meshgrid(trial,step)
        def objective(k,scale=1.,eps=.00008,p=False):
            z=trans(H,x,a,(T.ravel(),k,o.ravel()),eps).reshape(T.shape).max(axis=0)
            if p:return z
            return np.min(z)-scale
        try:
            left,right = (.18,.35) if x else (a-.11,a-.01)
            k=brentq(objective,left,right,xtol=.00005)
            z=objective(k,p=True)
            tau=trial[z.argmin()]
            et=objective(k+(1 if x else -1)*.003)
            print(n,'plus' if x else 'minus',a,'edge %.5f tau %.2f gain3 %.4f'%(k,tau,-et),np.round(z,4),flush=True)
        except ValueError:print('fail',x,a)
if __name__=='__main__':optimize(int(sys.argv[1]))
