"""Dyadic rational enclosure of the four-position barrier curvature.
All acceptance tests are integer comparisons. No dependence on a floating-point cube root.
"""
from collections import Counter
from time import perf_counter
M=1<<18
def upper_cube_root(N):
    if N==0: return 0
    # Optional fast initial guess; only the exact inequality r^3 >= N matters.
    r=int(N**(1/3))
    while r*r*r<N: r+=1
    return r
counts=Counter()
def good(x,y,d,h):
    # a in [x,x+h]/M, b in [y,y+h]/M, delta in 3*[d,d+h]/M
    lo=(M,x,y)
    hi=(M,x+h,y+h)
    N=M*M+x*x+y*y
    Nmax=M*M+(x+h)**2+(y+h)**2
    m=(max(x-y-h,0)**2,(M-y-h)**2,(M-x-h)**2)
    u=((x-y+h)**2,(M-y)**2,(M-x)**2)
    delta=3*d*M
    D=sum(m)+delta
    if D>=Nmax: return True
    Dmax=sum(u)+delta+3*h*M
    total=0
    best=None
    for i in range(3):
        c=upper_cube_root((hi[i]*(Dmax-u[i])+1)//2)
        linear=6*(hi[i-1]+hi[i-2])-5*lo[i]
        lower=9*m[i]+3*delta
        z0=max(0,linear-lower//hi[i])
        z1=max(0,linear-(lower+6*delta)//hi[i])
        total+=c*z0
        gain=c*(z0-z1)
        if best is None or gain<best: best=gain
    return 10*(D-total+best)+29*N>=0
def recur(x,y,d,h):
    if x<y:
        counts[(h,'ordered')]+=1
        return
    if good(x,y,d,h):
        counts[(h,'bounded')]+=1
        return
    if h==1:
        raise ValueError((x,y,d,h))
    t=h//2
    for i in (x,x+t):
        for j in (y,y+t):
            for k in (d,d+t):
                recur(i,j,k,t)
if __name__=='__main__':
    recur(0,0,0,M)
    tot=0
    for h in sorted({h for h,tag in counts},reverse=True):
        print("width",h,"/",M,"bounded",counts[h,'bounded'],"symmetric",counts[h,'ordered'])
        tot+=(counts[h,'bounded']+counts[h,'ordered'])*h**3
    assert tot==M**3
    print("covered units",tot,"of",M**3,"leaves",sum(counts.values()),"PASS B >= N/10")

