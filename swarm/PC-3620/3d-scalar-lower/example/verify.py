"""Independent integer check of a layered 1D potential used three times.
No numerical packages are needed. See CERTIFICATE.md for the proof.
Usage from submission/: python3 example/verify.py example/layers140.json [number of workers]
"""
import json
import os
import sys
from fractions import Fraction
from math import isqrt
from pathlib import Path

BITS=220
S=1<<BITS
QB=28
Q=1<<QB
# layer thickness 1/8


def require(test):
    if not test:
        raise ValueError('certificate check failed')


def layer(t):
    # t=(energy-potential)*Q. The exact constant layer exponential
    # is enclosed to 10 units in the last place, entry by entry.
    c=s=S
    for j in range(36,0,-2):
        c=S-((t*c >> (QB+6)) // (j*(j-1)))
        s=S-((t*s >> (QB+6)) // (j*(j+1)))
    b=s>>3
    return c,b,(-t*b)>>QB,c,10,0


def compose(left,right):
    # left is traversed first, so the returned matrix is right times left.
    a,b,c,d,e,k=left
    f,g,h,i,r,l=right
    A=(f*a+g*c)>>BITS
    B=(f*b+g*d)>>BITS
    C=(h*a+i*c)>>BITS
    D=(h*b+i*d)>>BITS
    R=2+((2*(r*max(abs(a),abs(b),abs(c),abs(d))+
              e*max(abs(f),abs(g),abs(h),abs(i))+e*r))>>BITS)
    require(abs(B)>R)
    count=k+l
    if (count & 1)!=(B<0):
        count+=1
    return A,B,C,D,R,count


def check_energy(data,E):
    # Pair adjacent transfers by a balanced product tree to limit enclosure inflation.
    mats=[layer(E-t) for t in data]
    while len(mats)>1:
        pairs=[compose(mats[j],mats[j+1]) for j in range(0,len(mats)-1,2)]
        if len(mats) & 1:
            pairs.append(mats[-1])
        mats=pairs
    a,b,c,d,e,k=mats[0]
    tr=a+d
    margin=abs(tr)-2*e-2*S
    require(margin>0)
    if (k & 1)!=(tr<0):
        k+=1
    return k,margin,e


def ratio(x):
    return '%.12g' % float(x)


def set_layers(q):
    global current_layers, accelerated_endpoint
    current_layers=q
    accelerated_endpoint=None
    if os.environ.get('VERIFY_FAST',os.environ.get('ORBIT_KERNEL','')) not in ('','0'):
        from accelerate import Accelerate,library
        if library.is_file():accelerated_endpoint=Accelerate(q)


def endpoint(E):
    if accelerated_endpoint is not None:return accelerated_endpoint(E)
    return check_energy(current_layers,E)


def endpoints(q,a,b,workers):
    # The input order is b[0], a[0], b[1], ..., a[n-1], b[n].
    energies=[b[0]]+[e for pair in zip(a,b[1:]) for e in pair]
    if workers==1:
        return [check_energy(q,e) for e in energies]
    import multiprocessing
    with multiprocessing.Pool(workers,initializer=set_layers,initargs=(q,)) as pool:
        return pool.map(endpoint,energies,chunksize=1)


def run(path,workers=1):
    data=json.loads(Path(path).read_text(encoding='ascii'))
    q=data['values']
    a=data['a']
    b=data['b']
    n=len(a)
    require(type(q)==list and type(a)==list and type(b)==list)
    require(len(q)>0 and 1<=n and n+1==len(b))
    require(all(type(v)==int for v in q+a+b))
    require(max(abs(v) for v in q)<=Q//2)
    require(min(b)>=-Q//2 and max(b)<=3*Q//2)
    require(all(b[i]<a[i]<b[i+1] for i in range(n)))
    print('layers',len(q),'period',Fraction(len(q),8),'n',n,'energy denominator',Q)
    require(1<=workers<=8)
    checked=endpoints(q,a,b,workers)
    first,margin,err=checked[0]
    require(first==0)
    labels=[]
    for j in range(n):
        ka,ma,ea=checked[2*j+1]
        kb,mb,eb=checked[2*j+2]
        require(ka==kb and ka>first)
        first=ka
        labels.append(ka)
        margin=min(margin,ma,mb)
        err=max(err,ea,eb)
    print('indices of the certified excluded intervals')
    print(*labels)
    print('minimum certified trace margin in units 2^(-220)',margin)
    print('maximum monodromy entry error in units 2^(-220)',err)
    # Three-fold sums of the bands indexed 0,...,n.
    # b[n] begins the last half-line. By ordering only two diagonals are needed.
    low=max(a[i]+a[j]+a[n-1-i-j] for i in range(n) for j in range(n-i))
    high=min(b[i]+b[j]+b[n-i-j] for i in range(n+1) for j in range(n+1-i))
    require(high>low)
    lam=Fraction(high+low-3*(min(q)+max(q)),2*Q)
    require(lam>0)
    d=Fraction(3*(max(q)-min(q)),2*Q)/lam
    require(0<d<=Fraction(1,2))
    gap=Fraction(high-low,Q)/(1+d)/lam
    print('range of q numerators',min(q),max(q))
    print('sum gap numerators',low,high)
    print('pencil test center',lam,ratio(lam))
    print('contrast used',d,ratio(d))
    print('relative gap lower bound',gap,ratio(gap))
    # Bound the side in midpoint wavelengths by rational arithmetic.
    period=Fraction(len(q),8)
    lo=period**2*lam/(1+d)/(2*Fraction(31416,10000))**2
    hi=period**2*lam/(1-d)/(2*Fraction(314159,100000))**2
    print('cell side interval',isqrt(lo.numerator//lo.denominator),
          isqrt(hi.numerator//hi.denominator)+1)
    print('PASS')
    return gap,d,lam


if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('layers140.json'),
        int(sys.argv[2]) if len(sys.argv)>2 else 1)
