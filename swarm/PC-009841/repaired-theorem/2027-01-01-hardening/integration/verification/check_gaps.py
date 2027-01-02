"""Exact algebraic descriptions of three eight-mode structured gap witnesses.
The eigensolver is not called. The intervals below are proposed rational
endpoints. Both the eigenvalue and its ordering are checked independently.
"""
from fractions import Fraction as Q
from math import lcm,gcd
from fractions import Fraction as F
from math import isqrt

M = 8
SCALE = 1 << 248
DIO = 1 << 448
MARGIN = 1 << 352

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

def ceil(a,b):
    return -((-a)//b)

def matrix(lo,hi,g,under):
    # Integer Loewner lower/upper approximations to DIO * A(g).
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
    for i in range(n):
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




def balanced():
    # Containment on i left and j right modes of the Hadamard block,
    # multiplied by the two remaining independent ordinary pair factors.
    def prob(s):
        i,j = (s&3).bit_count(),(s&12).bit_count()
        if min(i,j)==0:
            v = Q(1,9)
        elif min(i,j)==2:
            v = Q(1)
        elif max(i,j)==1:
            v = Q(1,6)
        else:
            v = Q(1,3)
        for pair in [48,192]:
            if s&pair!=pair:
                v /= 3
        return v
    p = [prob(s) for s in range(256)]
    for bit in range(8):
        for s in range(256):
            if s>>bit&1:
                p[s] -= p[s^(1<<bit)]
    assert min(p)==0 and sum(p)==1 and sum(t>0 for t in p)==40
    return p


def count_kernel(p,b):
    # Group by sorted click counts on the two special legs. Spectator pairs
    # are ignored. Test equality of aggregated rows on EVERY support state.
    def label(s):
        mask = (1<<b)-1
        return tuple(sorted(((s&mask).bit_count(),((s>>b)&mask).bit_count())))
    types = sorted({label(s) for s in range(256) if p[s]})
    n = len(types)
    assert n==1+b*(b+1)//2
    rows = {}
    for s in range(256):
        if p[s]==0:
            continue
        a = label(s)
        row = [Q(0)]*n
        for t,H in edges(s):
            post = [(types.index(label(z)),v*p[z]) for z,v in edges(t) if p[z]]
            total = sum(w for _,w in post)
            assert total>0
            for j,w in post:
                row[j] += Q(H,16)*w/total
        assert sum(row)==1 and min(row)>=0
        assert row==rows.setdefault(a,row)
    return types,[rows[z] for z in types]


def polynomial(K):
    # det(xI-(I-K))/x by Newton identities, descending powers, primitive.
    n = len(K)
    M = [[Q(i==j)-K[i][j] for j in range(n)] for i in range(n)]
    A = M
    coeff = [Q(1)]
    traces = []
    for k in range(1,n+1):
        traces.append(sum(A[i][i] for i in range(n)))
        coeff.append(-sum(x*y for x,y in zip(coeff,reversed(traces)))/k)
        if k<n:
            A = [[sum(x*y for x,y in zip(row,col)) for col in zip(*M)] for row in A]
    assert coeff[-1]==0 and coeff[-2]!=0
    den = lcm(*(x.denominator for x in coeff))
    z = [int(x*den) for x in coeff[:-1]]
    h = gcd(*z)
    return [x//h for x in z]


def value(poly,g):
    a = Q(0)
    for z in poly:
        a = a*g+z
    return a


def exact(k,center):
    p = balanced() if k==8 else structured(k)[0]
    assert p[0]>0 and sum(p)==1
    types,K = count_kernel(p,2 if k==8 else 5-k//2)
    P = polynomial(K)
    lo,hi = Q(center-1,10**11),Q(center+1,10**11)
    assert 0<lo<hi<1
    assert value(P,lo)*value(P,hi)<0
    # Positive at lo, positive on the subspace with vacuum coordinate
    # zero at hi. The sign change forces exactly one eigenvalue in (lo,hi).
    lower = [int(t*SCALE) for t in p]
    upper = [ceil(t.numerator*SCALE,t.denominator) for t in p]
    check_pos(matrix(lower,upper,lo,True))
    B = matrix(lower,upper,hi,True)
    assert len(B)==sum(t>0 for t in p)
    check_pos([row[1:] for row in B[1:]])
    return dict(k=k,case='balanced' if k==8 else 'split',support=len(B),
            lower=f'0.{center-1:011d}',upper=f'0.{center+1:011d}',
            classes=types,kernel=[[str(x) for x in row] for row in K],
            primitive_descending=P)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions are required')
    test = [(2,6147843375),(4,6706412997),(8,11677377855)]
    rows = [exact(k,i) for k,i in test]
    for row in rows:
        print(row['k'],row['case'],row['support'],row['lower'],row['upper'],
              'degree',len(row['primitive_descending'])-1)
        print(row['primitive_descending'])

    assert [x['support'] for x in rows]==[226,100,40]
    assert [len(x['primitive_descending'])-1 for x in rows]==[10,6,3]
    assert rows[-1]['primitive_descending']==[10560,-11004,3299,-252]
    assert rows[-1]['kernel']==[['7/8','1/8','0','0'],['1/16','347/528','17/66','1/44'],
                                 ['0','17/132','241/330','31/220'],['0','1/44','31/110','153/220']]
    print('All class rows, signs and full-support order tests pass')
