"""Independent check of zone geometry, eq. (3), eq. (4), tail condition and widths. No code from the material is used."""
from fractions import Fraction as F
import itertools, json, sys, math
base=sys.argv[1]
O=(F(0),)*3; X=(F(1),F(0),F(0)); W=(F(1),F(1,2),F(0)); U=(F(1),F(1,4),F(1,4)); A=(F(1,2),)*3; K=(F(3,4),F(3,4),F(0))
def det(a,b,c): return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def vol(t):
    e=[tuple(p-q for p,q in zip(t[i],t[0])) for i in (1,2,3)]
    return abs(det(*e))/6
T=[(O,X,W,U),(O,W,U,A),(O,W,A,K)]
print("tet volumes",[str(vol(t)) for t in T],"sum",sum(vol(t) for t in T),"  48*sum =",48*sum(vol(t) for t in T),"(primitive reciprocal cell volume = 4)")
inK=lambda p:1>=p[0]>=p[1]>=p[2]>=0 and sum(p)<=F(3,2)
print("all vertices in K:",all(inK(p) for t in T for p in t))
# Exact pairwise interior-disjointness of the three cones: they share the apex O; volume = 1/12 = vol(BZ)/48 plus containment in K => cover up to measure zero, closed => cover.
# vol(K) computed independently: BZ is |k_i|<=1, |x|+|y|+|z|<=3/2 : 4/3*(3/2)^3 - 6*(1/2*1/2)/3 
print("vol BZ:",F(4,3)*F(27,8)-6*F(1,2)*F(1,2)/3)
# eq (3): exact minimum of |g+k|^2 over the polytope K, by enumeration of faces with exact rational projection
verts=[O,X,W,U,A,K]
# facets of K as inequalities a.k<=c
ineq=[((1,0,0),F(1)),((-1,1,0),F(0)),((0,-1,1),F(0)),((0,0,-1),F(0)),((1,1,1),F(3,2))]
def solve(Mx,rhs):
    n=len(Mx); M=[list(map(F,r))+[F(b)] for r,b in zip(Mx,rhs)]
    for i in range(n):
        p=next((r for r in range(i,n) if M[r][i]!=0),None)
        if p is None: return None
        M[i],M[p]=M[p],M[i]
        M[i]=[x/M[i][i] for x in M[i]]
        for r in range(n):
            if r!=i and M[r][i]!=0: M[r]=[x-M[r][i]*y for x,y in zip(M[r],M[i])]
    return [M[i][n] for i in range(n)]
def minq(g):
    best=None
    for r in range(4):
        for S in itertools.combinations(range(5),r):
            # minimise |k+g|^2 s.t. a_i.k=c_i for i in S: KKT
            n=3+r; Mx=[[F(0)]*n for _ in range(n)]; rhs=[F(0)]*n
            for i in range(3): Mx[i][i]=F(1); rhs[i]=F(-g[i])
            for j,s in enumerate(S):
                a,c=ineq[s]
                for i in range(3): Mx[i][3+j]=F(a[i]); Mx[3+j][i]=F(a[i])
                rhs[3+j]=c
            z=solve(Mx,rhs)
            if z is None: continue
            k=z[:3]
            if all(sum(a[i]*k[i] for i in range(3))<=c for a,c in ineq):
                v=sum((k[i]+g[i])**2 for i in range(3))
                if best is None or v<best[0]: best=(v,tuple(k))
    return best
low={(0,0,0),(-2,0,0),(0,-2,0),(-1,-1,-1),(-1,-1,1),(-1,1,-1),(-1,1,1)}
res=[]
for g in itertools.product(range(-5,6),repeat=3):
    if (g[0]-g[1])%2 or (g[0]-g[2])%2 or g in low: continue
    res.append((minq(g),g))
res.sort()
print("eq (3): smallest min |g+k|^2 over K outside low set:",[(str(r[0][0]),r[1],[str(t) for t in r[0][1]]) for r in res[:5]])
print("   >= 8/3:",res[0][0][0]>=F(8,3))
print("low labels min |q|^2:",[(g,str(minq(g)[0])) for g in sorted(low)])
for c in ("b188","b189","b2"):
    d=json.load(open(f"{base}/{c}/case.json")); n=F(d["index"]); y=n*n; a=F(d["a"],2**24); b=F(d["b"],2**24); cc=d["c"]; H=d["H"]
    print(c,"n",float(n),"a",float(a),"b",float(b),"eq(4):",float(b*(y+F(1,cc))*(1+F(1,cc))),"<",8/3, b*(y+F(1,cc))*(1+F(1,cc))<F(8,3)," tail:",float(b*(y+256)),"<",H*H,b*(y+256)<H*H,
      " rel freq width %.6f%%"%(200*(math.sqrt(b)-math.sqrt(a))/(math.sqrt(b)+math.sqrt(a))), "omega a/(2pi c): %.6f %.6f"%(math.sqrt(a),math.sqrt(b)))
