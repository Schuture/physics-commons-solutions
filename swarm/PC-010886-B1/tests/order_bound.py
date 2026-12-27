"""Increment the predictor one shell at a time. All bounds are rational.
The basic directed tabulation on [0,16] is shared with mirror.py.
"""
from mirror import Q,N,T,S,H,tab,upper,sqrtup,esc
if not __debug__:raise RuntimeError("assertions required")
D=Q(21,10**7)
# Use the tabulation only. Redefine the lower bound and the weights.
Z=[(-740,465),(-902,7023),(-1064,975),(-1226,654),(-1388,562),(-1550,321)]
P=list(zip([41,49,57,68,80,94,111,131,154,182,215,253,298,352,415,489,
             577,680,802,945,1115,1315,1550],
          [8,158,200,214,219,218,214,208,200,191,182,171,159,147,133,
           119,104,89,74,60,47,36,35],strict=True))
B=10000
assert N%1000==0
assert all(a>0 and abs(t)<=1550 for t,a in Z+P)
assert sum(v for k,v in Z)==B and sum(v for k,v in P)<B
assert all(t<0 for t,a in Z) and all(t>0 for t,a in P)
assert [t for t,a in P]==sorted(t for t,a in P)
Z=[(t*(N//1000),v) for t,v in Z]
P=[(t*(N//1000),v) for t,v in P]
assert len(tab)>16*N+max(abs(i) for i,a in Z+P)
def lower(t):return Q(tab[abs(t)][0],S)-2*D
def inner(A,C,kernel):
    return sum(a*b*kernel(i-j) for i,a in A for j,b in C)/B**2
def row(t,A):
    return sum((a*upper(t-i) for i,a in A),Q(0))/B
def integrals():
    # For s in the cell compute upper bounds U_i and the time-averaged
    # fourth moments. 4 integral_0^1 (A+t H)^3 = 4 A^3+6 A²H+4 AH²+H³.
    def km(i):return H[min(abs(i),abs(i+1))]
    out=[[0,0] for t,a in P]
    for s in range(-T*N,T*N):
        x=sum(a*km(s-i) for i,a in Z)**3
        y=0
        for l,(i,a) in enumerate(P):
            h=km(s-i)
            u=a*h
            out[l][0]+=h*x
            out[l][1]+=h*(4*y**3+u*(6*y*y+u*(4*y+u)))
            y+=u
    unit=B**3*S**4*N
    return [(Q(x,unit)+Q(1,10**12),Q(y,4*unit)+Q(1,10**12)) for x,y in out]
def main():
    val=inner(Z,[(-t,a) for t,a in Z],lower)-2*row(0,Z)**2/lower(0)
    val+=2*inner(Z,P,lower)-inner(P,P,upper)
    I=integrals()
    cost=Q(0)
    for l,((t,b),(i,j)) in enumerate(zip(P,I,strict=True)):
        factor=esc(t)*12*D*Q(1001,1000)
        u,w=row(t,Z),row(t,P[:l])+Q(b,2*B)*upper(0)
        h=u
        for _ in range(12):
            h=min(u,sqrtup(sqrtup(factor*min(u,h+w)*i)+sqrtup(factor*w*j)))
        cost+=2*b*h/B
    print('delta',D,'grid',N,'cutoff',T,'coefficients',len(Z),len(P))
    print('main term lower times 10^9, rounded down',int(10**9*val))
    print('error upper times 10^9, rounded up',int(10**9*cost)+1)
    print('slack lower times 10^9, rounded down',int((val-cost)*10**9))
    assert val>cost>0
    print('Strict contradiction passed.')
if __name__=='__main__':main()
