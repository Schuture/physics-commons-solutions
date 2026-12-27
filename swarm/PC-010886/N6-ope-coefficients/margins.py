"""Quantitative sign margins for the four two-level functionals on their whole domains.

Run level2.py for the state signs. This computes additional exact lower bounds
on the isolated terms with the weights normalized by the largest component.
"""
from pathlib import Path
from fractions import Fraction as F
from math import factorial as fact
import json
import level2 as q

def quadratic(a,b,c,l,r):
    if a>0 and 2*a*l< -b <2*a*r:return F(4*a*c-b*b,4*a)
    return F(min(c+b*s+a*s*s for s in (l,r)))

def den(d):return 3*d*(2*d-1)*(d+1)

def margin(row,mode):
    L=q.L
    n=L+5+17
    single=mode in ('slo','sup')
    w=q.polynomials(row)
    if single:q.need(all(not any(any(z) for z in v.values()) for v in w[1:]),'single')
    I,i,T,t,A,a,B,b,G,g,O,o=q.coefficients(list(q.grid(w)))
    X=((0,-3,3,6),)
    exp,u,v=q.exps()
    E=(u,v)
    one=((1,),)
    sl,sr,ul,ur=q.LIMITS
    m=max(abs(x) for v in row for x in v)
    base=4**L*8**(2*L)*fact(L)**5*2**L*fact(L+5)**2*q.ONE*m
    q.need(base>0 and exp==(1<<64)**17*fact(17),'normalization')
    WT=q.bracket(T,t,one,one,L+2)
    ward=F(min(l for l,r in WT),base*(8000**(L+2)*fact(L+2))**2)
    identity=q.bracket(I,i,X,X,n)
    a0=q.bracket(A,a,X,E,n)
    b0=q.bracket(B,b,X,E,n)
    g0=q.bracket(G,g,X,E,n)
    o0=q.bracket(O,o,E,X,n)
    values=[]
    for (i,_),(a,_),(b,B),(g,G),(o,_) in zip(identity,a0,b0,g0,o0):
        c=10**6*exp*i
        if single:
            if mode=='slo':z=F(min(c,c+a*sl**2))
            else:
                q.need(a>=0,'increasing')
                z=F(c+a*sr**2)
        else:
            h=ul if mode=='elo' else ur
            q.need(g>=0,'convex')
            if mode=='elo':q.need(max(B*s+2*G*h for s in (sl,sr))<=0,'lower slope')
            else:q.need(min(b*s+2*g*h for s in (sl,sr))>=0,'upper slope')
            z=quadratic(a+o,h*b,c+g*h*h,sl,sr)
        values.append(z)
    q.need(len(values)==(n+1)**2 and min(values)>0 and ward>=0,'sign')
    norm=base*(8000**n*fact(n))**2*10**6*exp*den(q.BOX[1])*den(q.BOX[3])
    return min(values)/norm,ward

def run():
    p=json.loads(Path(__file__).with_name('level2.json').read_text())
    q.need(tuple(map(F,p['box']))==q.BOX and tuple(p['limits'])==q.LIMITS,'box')
    for name in ('slo','sup','elo','eup'):
        s,r=margin(p[name],name)
        print(name,'lower bounds in units of 1e-20')
        print('identity and scalar sum',s*10**20//1,'   Ward contraction',r*10**20//1,flush=True)
    print('PASS all four minima and stress signs on the full rectangle')
if __name__=='__main__':run()
