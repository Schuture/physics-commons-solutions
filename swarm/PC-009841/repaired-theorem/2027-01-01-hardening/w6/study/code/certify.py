"""Small exact spectral certificates. See README for all inequalities.
The certificate inputs for dense cases are integer complex matrices for exact QR. QR and floating eigensolvers only propose witnesses.
"""
from optics import *
from time import perf_counter
from fractions import Fraction as F
from math import isqrt,gcd
import json
import argparse


M = 8
SCALE = 1 << 248
DIO = 1 << 448
MARGIN = 1 << 352
Q = 1 << 280
ACC = 10**11
V_BITS = 53

def structured(k):
    assert M==8
    # One two-mode pair split over b+b outputs, others on singleton legs.
    b = 5-k//2
    p = []
    for s in range(256):
        val = F(1)
        i = 0
        for j in range(k//2):
            t = b if j==0 else 1
            left = (s>>i & ((1<<t)-1)).bit_count()
            right = (s>>(i+t) & ((1<<t)-1)).bit_count()
            i += 2*t
            val *= F(t*t,3*t*t - 2*left*right)
        p.append(val)
    for bit in range(8):
        for a in range(256):
            if a>>bit & 1:
                p[a] -= p[a^(1<<bit)]
    assert min(p)>=0 and sum(p)==1
    # f is number of clicks on the first 2b modes. Verify Rayleigh exactly.
    def f(a):
        return (a & ((1<<(2*b))-1)).bit_count()
    var = sum(p[a]*f(a)**2 for a in range(256))-sum(p[a]*f(a) for a in range(256))**2
    within = F(0)
    for t in range(256):
        joint = [(s,p[s]*w/16) for s,w in edges(t)]
        marg = sum(z for s,z in joint)
        if marg:
            within += sum(z*f(s)**2 for s,z in joint)-sum(z*f(s) for s,z in joint)**2/marg
    target = {2:8865,4:10614,8:15593}[k]
    assert var>0 and within/var<F(2*target-1,200000)
    return p,within/var

def edges(t):
    return [(t,M)]+[(t^(1<<i),1) for i in range(M)]

def qr_spec(z):
    # Store the input as two integer matrices with one common positive scale.
    parts = [z.real,z.imag]
    den = max(float(v).as_integer_ratio()[1] for part in parts for v in part.ravel())
    return [[[int(v*den) for v in row] for row in part] for part in parts]

def pair_approx(spec,k):
    # Exact complex Gram--Schmidt using integer columns, positive R diagonal.
    re,im = (np.array(z,dtype=object) for z in spec)
    assert re.shape==im.shape==(M,M)
    assert all(type(v) is int for z in (re,im) for v in z.ravel())
    vr = np.zeros((M,M),dtype=object)
    vi = vr.copy()
    cols = []
    for j in range(M):
        a,b = re[:,j].copy(),im[:,j].copy()
        for x,y,h in cols:
            cr = x@a+y@b
            ci = x@b-y@a
            a,b = h*a-cr*x+ci*y, h*b-cr*y-ci*x
            g = gcd(*a,*b)
            assert g>0
            a,b = a//g,b//g
        h = a@a+b@b
        assert h>0
        for x,y,n in cols:
            assert x@a+y@b==0 and x@b-y@a==0
        cols.append((a,b,h))
        if j<k:
            vr += (np.outer(a,a)-np.outer(b,b))*F(1,h)
            vi += (np.outer(a,b)+np.outer(b,a))*F(1,h)
    def trunc(x):
        # Toward zero on the Q grid, multiplying by sqrt(2/3) exactly.
        t = isqrt(2*(x.numerator*Q)**2//(3*x.denominator**2))
        return -t if x<0 else t
    a,b = [np.vectorize(trunc,otypes=[object])(w) for w in (vr,vi)]
    return np.block([[a,b],[b,-a]])

def det_spd(mat):
    # Bareiss with positive pivots on a symmetric integer matrix.
    d = mat.tolist()
    n = len(d)
    prev = 1
    for i in range(n):
        p = d[i][i]
        assert p>0 and type(p) is int
        for s in range(i+1,n):
            for t in range(i+1,s+1):
                d[s][t],r = divmod(p*d[s][t]-d[s][i]*d[t][i],prev)
                assert r==0
        prev = p
    return prev

def qr_probs(spec,k):
    # Real precision, first all real, then all imaginary coordinates.
    a = Q*np.eye(2*M,dtype=object)-pair_approx(spec,k)
    assert np.array_equal(a,a.T)
    low,high = [],[]
    for s in range(1<<M):
        ids = [i for i in range(2*M) if s>>(i%M)&1]
        r = len(ids)
        sub = a[np.ix_(ids,ids)]
        err = r*np.eye(r,dtype=object)
        # Every entry error is <1, so operator error is <=r.
        dlo,dhi = det_spd(sub-err),det_spd(sub+err)
        num = SCALE**2*Q**r
        low.append(isqrt(num//(3**k*dhi)))
        high.append(isqrt(num//(3**k*dlo))+1)
    assert low[-1]<=SCALE<=high[-1]
    for bit in range(M):
        for s in range(1<<M):
            if s>>bit&1:
                a = s^(1<<bit)
                low[s] -= high[a]
                high[s] -= low[a]
    assert min(low)>0 and sum(low)<=SCALE<=sum(high)
    return low,high

def ceil(a,b):
    return -((-a)//b)

def matrix(lo,hi,g,under):
    # Integer Loewner lower/upper approximations to DIO * A(1-g).
    # The perfect rank-one restoration along the stationary vector gives +11'.
    supp = [i for i,x in enumerate(hi) if x]
    assert all(lo[i]>0 for i in supp)
    n = len(supp)
    pos = dict(zip(supp,range(n)))
    a = [[DIO]*n for _ in range(n)]
    z = 1-g
    for i,s in enumerate(supp):
        num = DIO*SCALE*z.numerator
        if under:
            a[i][i] += num//(z.denominator*hi[s])
        else:
            a[i][i] += ceil(num,z.denominator*lo[s])
    p = lo if under else hi
    for t in range(1<<M):
        atoms = [(pos[s],w) for s,w in edges(t) if s in pos]
        if not atoms:
            continue
        d = sum(p[s]*w for s,w in edges(t))
        assert d>0
        coeff = ceil(SCALE*DIO,(2*M)*d) if under else SCALE*DIO//((2*M)*d)
        for i,w in atoms:
            for j,v in atoms:
                a[i][j] -= coeff*w*v
    return a

def check_pos(a):
    # Build an INTEGER lower triangular witness. Test the residual exactly
    # for positive strict diagonal dominance, so A = LL^T + (A-LL^T) > 0.
    n = len(a)
    rows = []
    margin = MARGIN
    budget = [0]*n
    begin = perf_counter()
    for i in range(n):
        if n>512 and i%256==0:
            print('row',i,'of',n,'elapsed',round(perf_counter()-begin,1),flush=True)
        row = []
        for j in range(i):
            b = a[i][j] - sum(x*y for x,y in zip(row,rows[j]))
            x,r = divmod(b,rows[j][j])
            row.append(x)
            budget[i] -= r
            budget[j] -= r
        diag = a[i][i] - sum(x*x for x in row)
        assert diag>=margin
        s = isqrt(diag-margin)
        budget[i] += diag-s*s
        row.append(s)
        rows.append(row)
    assert min(budget)>0

def check_neg(a,v):
    assert len(v)==len(a)
    assert sum(t*sum(x*y for x,y in zip(row,v)) for t,row in zip(v,a))<0

def enclose(lo,hi):
    # Floating point proposes a bracket and vector only. Either candidate
    # could be arbitrary, and the exact integer checks must still pass.
    p = np.array([(x+y)/(2*SCALE) for x,y in zip(lo,hi)])
    gap,err,w = spectrum(p, dense=M<=8,vector=True)
    i = round(gap*ACC)
    low,high = F(i-1,ACC), F(i+1,ACC)
    assert 0<low<high<1
    v = [int(round(t*2**V_BITS)) for t in np.sqrt(p[p>0])*w]
    check_neg(matrix(lo,hi,high,False),v)
    check_pos(matrix(lo,hi,low,True))
    return dict(lower='0.'+str(i-1).zfill(11),upper='0.'+str(i+1).zfill(11),
                support=int((p>0).sum()))

def generate():
    cases = []
    r = np.random.default_rng(491)
    for k in [2,4,8]:
        for j in range(3):
            z = r.standard_normal((M,M)) + 1j*r.standard_normal((M,M))
            cases.append(dict(case='review'+str(j+1),k=k,qr=qr_spec(z)))
    path = DATA/'haar.json'
    if path.exists():
        for row in json.loads(path.read_text()):
            k = row['k']
            r = np.random.default_rng(row['seed'])
            r.standard_normal(128*row['best_index'])
            z = r.standard_normal((M,M)) + 1j*r.standard_normal((M,M))
            cases.append(dict(case='batch_min',k=k,qr=qr_spec(z)))
    (DATA/'qr_inputs.json').write_text(json.dumps(cases,indent=1)+'\n')

def main(only_pairs,extras):
    out = []
    for k in [2,4,8]:
        p,ray = structured(k)
        lo = [int(t*SCALE) for t in p]
        hi = [ceil(t.numerator*SCALE,t.denominator) for t in p]
        out.append(dict(k=k,case='pairs',rayleigh=str(ray),**enclose(lo,hi)))
        print(out[-1],flush=True)
    if not only_pairs:
        data = json.loads((DATA/'qr_inputs.json').read_text())
        if extras:
            data += json.loads((DATA/'optimized_qr.json').read_text())
        for row in data:
            lo,hi = qr_probs(row['qr'],row['k'])
            result = enclose(lo,hi)
            out.append(dict(k=row['k'],case=row['case'],**result))
            print(out[-1],flush=True)
        for k in [2,4,8]:
            t = {2:8865,4:10614,8:15593}[k]
            for key in ['lower','upper']:
                values = [F(row[key]) for row in out if row['case'].startswith('review') and row['k']==k]
                assert len(values)==3 and abs(min(values)-F(t,100000))<F(1,200000)
    if not only_pairs and extras:
        (DATA/'certified.json').write_text(json.dumps(out,indent=2)+'\n')

if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--generate',action='store_true')
    p.add_argument('--pairs-only',action='store_true')
    p.add_argument('--optimized',action='store_true')
    args = p.parse_args()
    if not __debug__:
        raise RuntimeError('Assertions are required')
    if args.generate:
        generate()
    main(args.pairs_only,args.optimized)
