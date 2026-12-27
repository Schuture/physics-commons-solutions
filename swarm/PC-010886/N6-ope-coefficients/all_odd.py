"""N6 on the earlier rectangle with arbitrary extra odd scalars.
All odd states are tested from E >= J + 1/2. No odd block terms are needed.
Uses the independent polynomial construction of level2.py.
"""
import json
from fractions import Fraction as F
from pathlib import Path
from math import comb
from level2 import (L,BOX,JJ,polynomials,multiply,control,dyadic,certify,scalar,state_leg,
                    value,coefficients,exps,bracket,positive,need,isolated)

def states(w,cut):
    """Same high-energy check as in level2, permitting every odd state."""
    x,y,c,d=BOX
    h=((x+c)/2,(y+d)/2)
    legs=[(x,y),h,(c,d),h,h]
    fixed={}
    for a in JJ:
        for b in range(L+1-a):
            rows=[]
            for poly,ab in zip(w,legs):
                V=[poly.get((a,b,i),(0,0)) for i in JJ]
                entries=multiply(control(L,*ab,8000),V)
                rows.append([q for xy in entries for q in dyadic(*xy)])
            fixed[a,b]=[rows[0]+rows[1]+rows[2],rows[3],rows[4]]
    count=0
    need(cut>=4,'cut')
    for sector in range(3):
        T=[fixed[k][sector] for k in fixed]
        for j in range(max(0,sector-1),cut,2):
            if sector:
                lo=j+F(1,2)
            else:
                lo=3 if j==0 else 5 if j==2 else j+1
            proj=[[j**b if a==p else 0 for a,b in fixed] for p in JJ]
            count+=certify(multiply(control(L,lo,None,2),multiply(proj,T)))
        for k in JJ:
            def term(a,b,i):
                if i>b or k-i>a:return 0
                return (comb(a,k-i)*(2*cut+1)**(a-k+i)*2**(L-a+k-i)*
                        comb(b,i)*cut**(b-i))
            proj=[[term(a,b,i) for a,b in fixed] for i in range(k+1)]
            count+=certify(multiply(control(k,0,1,1),multiply(proj,T)))
    return count

def even_grid(w):
    """The only low terms are the identity, the stress primary and epsilon."""
    I=[state_leg(r,0,0,0) for r in w[:3]]
    T=[state_leg(r,3,2,0) for r in w[:3]]
    V=range(1,L+7)
    E={y:[[state_leg(r,y+n,j,n) for n,j in scalar(y,0)] for r in w[:3]] for y in V}
    for x in V:
        row=[]
        for y in V:
            h=(2*x,x+y,2*y)
            t=[sum(value(p[k],u) for p,u in zip(I,h)) for k in range(2)]
            t+=[sum(c*value(p[k],u) for p,u,c in zip(T,h,(x*x,x*y,y*y))) for k in range(2)]
            for series,u in zip(E[y],h):
                t+=[sum(c*value(p[k],u) for p,c in zip(series,scalar(y,0).values())) for k in range(2)]
            # coefficients() expects six pairs, leave the odd column zero.
            row.append(t+[0,0])
        yield row

def low(w,mode,end):
    I,i,T,t,A,a,B,b,G,g,O,o=coefficients(list(even_grid(w)))
    den,expo1,expo2=exps()
    n=L+5+17
    Qy=((0,-3,3,6),)
    one=((1,),)
    W=bracket(T,t,one,one,L+2)
    need(min(z for z,_ in W)>=0,'stress direction')
    P=bracket(I,i,one,Qy,n)
    def scalar_part(u,v):
        return bracket(u,v,one,(expo1,expo2),n)
    X,Y,Z=scalar_part(A,a),scalar_part(B,b),scalar_part(G,g)
    need(len(X)==len(Y)==len(Z)==len(P)==(n+1)**2,'sizes')
    for (x,_),(y,v),(z,r),(p,_) in zip(X,Y,Z,P):
        need(positive(x,end*y,10**6*den*p+end**2*z,963,1197),mode+' boundary')
        need(z>=0,'convexity')
        for s in (963,1197):
            need((s*v+2*end*r<=0) if mode=='elo' else (s*y+2*end*z>=0),mode+' slope')
    return len(P)

def verify():
    """Two earlier single-correlator rows, then two mixed rows."""
    from level2 import states as even_states, LIMITS
    root=Path(__file__).resolve().parent
    s=json.loads((root/'level2.json').read_text())
    need(tuple(map(F,s['box']))==BOX and LIMITS[:2]==(963,1197),'single limits')
    for mode in ('slo','sup'):
        w=polynomials(s[mode])
        n=even_states(w,True)
        print('PASS',mode,n,'state tests, isolated sizes',isolated(w,mode),flush=True)
    q=json.loads((root/'all_odd.json').read_text())
    need(tuple(map(F,q['box']))==BOX and tuple(q['limits'])==(963,1197,50,3850),'mixed limits')
    for mode,cut,end in (('elo',16,50),('eup',12,3850)):
        w=polynomials(q[mode])
        n=states(w,cut)
        size=low(w,mode,end)
        print('PASS',mode,n,'state tests, isolated size',size,'no odd terms isolated',flush=True)
    print('PASS .963 < lambda_sse < 1.197    .05 < lambda_eee < 3.85',flush=True)

if __name__=='__main__':verify()
