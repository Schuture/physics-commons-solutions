"""Exact 12-angle reduction of the six-mode disk experiment (D11)."""
from pathlib import Path
from fractions import Fraction as Q
from math import pi, sqrt, cos
from functools import lru_cache
import csv
import sys
import disk_modes as d


class C12:
    """Q[z]/(z^4-z^2+1), z=exp(i pi/6)."""
    __slots__=("v",)

    def __init__(self,x=0):
        if isinstance(x,C12):
            self.v=x.v
        elif isinstance(x,(int,Q)):
            self.v=(Q(x),Q(0),Q(0),Q(0))
        else:
            self.v=tuple(Q(a) for a in x)
            assert len(self.v)==4

    def __add__(self,o):
        return C12([a+b for a,b in zip(self.v,C12(o).v)])

    __radd__=__add__

    def __neg__(self):
        return C12([-a for a in self.v])

    def __sub__(self,o):
        return self+(-o)

    def __rsub__(self,o):
        return (-self)+o

    def __mul__(self,o):
        v=[Q(0)]*7
        for i,a in enumerate(self.v):
            if a:
                for j,b in enumerate(C12(o).v):
                    if b:
                        v[i+j]+=a*b
        for k in range(6,3,-1):
            v[k-2]+=v[k]
            v[k-4]-=v[k]
        return C12(v[:4])

    __rmul__=__mul__

    def conj(self):
        a,b,c,e=self.v
        return C12([a+c,b,-c,-b-e])

    def real_coefficients(self):
        a,b,c,e=self.v
        assert not c and b==-2*e
        return a,-e

    def inverse(self):
        y=self.conj()
        a,b=(self*y).real_coefficients()
        t=a*a-3*b*b
        if not t:
            raise ZeroDivisionError
        return y*C12([a/t,-2*b/t,0,b/t])

    def large(self,threshold):
        """Compare squared modulus with squared rational threshold."""
        a,b=(self*self.conj()-threshold**2).real_coefficients()
        if b>0: return a>=0 or 3*b*b>a*a
        return a>0 and a*a>3*b*b

    def display(self):
        a,b,c,e=self.v
        scale=10**14
        # Round via exact comparisons against half-grid points.
        def real(x,y):
            from math import isqrt
            x*=scale
            y*=scale
            n=abs(y)
            l=isqrt(3*n.numerator**2)//n.denominator
            k=int(x//1)+(l if y>=0 else -l)
            def ge(q):
                w=x-q
                if y>=0:return w>=0 or 3*y*y>=w*w
                return w>=0 and w*w>=3*y*y
            while ge(Q(2*k+1,2)):k+=1
            while not ge(Q(2*k-1,2)):k-=1
            return Q(k,scale)
        return real(a+c/2,b/2),real(b/2+e,c/2)


Z=[C12(1)]
for _ in range(11):
    Z.append(Z[-1]*C12([0,1,0,0]))
assert (Z[1]*Z[11]-1).v==C12(0).v

LABELS=("scene","0","0.7","1")
DIMS=(3,6,3)
NAMES=("A","B","C")


def load_counts(source):
    totals={}
    with open(source,encoding="ascii",newline="") as f:
        for row in csv.reader(f):
            if len(row)!=14 or row[0] not in LABELS:
                raise ValueError("Each row needs input, rotation 0..11 and 12 integer counts.")
            label=row[0],int(row[1])
            if label[1] not in range(12) or label in totals:
                raise ValueError("Invalid or repeated command.")
            v=list(map(int,row[2:]))
            if min(v)<0:raise ValueError("Counts must be nonnegative.")
            totals[label]=v
    if len(totals)!=48:raise ValueError("A complete run needs 48 rows.")
    return totals


def demodulate(data):
    out=[]
    for label,N in zip(LABELS,(d.NS,d.N0,d.NT,d.N1)):
        v=[]
        for i,(j,h) in enumerate(d.KEY):
            g=d.PORT[i]
            n=DIMS[g]
            m=sum(DIMS[:g])
            total=sum(data[label,l][m+k]*Z[(h*(12*k//n-l))%12]
                      for l in range(12) for k in range(n))
            v.append(total*(1/(N*d.G[i])))
        out.append(v)
    return out


@lru_cache(None)
def guards(h):
    return d.terms(h)[0]


def inverse(a):
    if len(a)==1:
        return [[a[0][0].inverse()]]
    (a,b),(c,e)=a
    den=(a*e-b*c).inverse()
    return [[den*e,-den*b],[-den*c,den*a]]


def estimate(data):
    vals=demodulate(data)
    result=[C12()]*8
    for h in range(5):
        J,refs,_,U,_=d.group(h)
        L=guards(h)
        inputs=[]
        for val in vals:
            inputs.append([val[i]-(0 if h else vals[1][i]) for i in J])
        matrix=d.f.mm(d.f.transpose(inputs[-len(J):]),U)
        try:
            B=inverse(matrix)
            bad=any(x.large(l) for row,lim in zip(B,L) for x,l in zip(row,lim))
        except ZeroDivisionError:
            bad=True
        if bad:
            return [C12()]*8,True
        for i,row in zip(J,B):
            result[i]=d.dot(row,inputs[0])
    return [d.dot(row,result)+off for row,off in zip(d.W,d.OFFSET)],False


def example():
    """Construct counts near nominal means, only to test the worksheet."""
    data={}
    for label,r,N in zip(LABELS,[0.53,0,.7,1.],[d.NS,d.N0,d.NT,d.N1]):
        a=0.39 if label=="scene" else 0.
        x,y,z=[float(d.f.ev(row,Q(r)))*sqrt(i+1) for i,row in enumerate(d.Z)]
        for l in range(12):
            row=[]
            for i,n in enumerate(DIMS):
                for k in range(n):
                    theta=a+pi*l/6-2*pi*k/n
                    amps=[x/20+2*24*y*cos(theta)/25,
                          2*7*y*cos(theta)/25+5*z*(1+2*cos(2*theta))/13,
                          12*z*(1+2*cos(2*theta))/13]
                    row.append(round((.5*amps[i]**2/n+0.000001)*N/12))
            data[label,l]=row
    return data


def test():
    for i,x in enumerate(Z):
        assert (x.conj()-Z[-i]).v==C12(0).v
        assert not x.large(Q(1)) and x.large(Q(999,1000))
        for j,y in enumerate(Z):
            assert ((x*y)-Z[(i+j)%12]).v==C12(0).v
            t=x+2*y
            assert (t.inverse()*t-1).v==C12(0).v
    counts=example()
    values,flag=estimate(counts)
    assert not flag
    r=.53
    norms=[sqrt((n+1)*(1+(h!=0))) for n,h in d.KEY]
    real=[2*r*r-1,r,r*r,3*r**3-2*r,r**3,6*r**4-6*r*r+1,
          4*r**4-3*r*r,r**4]
    from math import sin
    errors=[]
    for (n,h),norm,radial,x in zip(d.KEY,norms,real,values):
        a,b=x.display()
        assert h or not b
        errors.append((norm*radial*cos(h*.39)-float(a))**2+
                      (norm*radial*sin(h*.39)-float(b))**2)
    assert sum(errors)<.02**2
    assert estimate({k:[0]*12 for k in counts})[1]
    print("12-angle disk worksheet and guard tests passed (constructed counts, not data)")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    if len(sys.argv)==3 and sys.argv[1]=="--example":
        with open(sys.argv[2],"x",newline="",encoding="ascii") as fp:
            w=csv.writer(fp)
            for key,row in example().items():w.writerow([*key,*row])
    elif len(sys.argv)==2:
        out,flag=estimate(load_counts(sys.argv[1]))
        print("fallback, zero estimate" if flag else "guard passed")
        print("degree, frequency, cosine or radial, sine (where present)")
        for (n,h),x in zip(d.KEY,out):
            a,b=x.display()
            print(n,h,float(a),float(b) if h else "")
    else:
        raise SystemExit("usage: disk_readout.py [--example] COUNTS.csv")

