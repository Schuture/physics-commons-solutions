"""Four contiguous strips, exact Taylor certificates and a calibrated readout.
See EXPERIMENT.md for the model, ordering of ports and the proof.
All deterministic inequalities use fractions. Unrounded paths in calculations.
"""
from fractions import Fraction as Q
from math import comb, factorial, ceil
from camera_witness import sqrt_up, camera_lower

# Polynomial utilities with coefficients in increasing degree.
def add(*ps):
    out = [Q(0)]*max(map(len, ps))
    for p in ps:
        for i, x in enumerate(p):
            out[i] += x
    return out


def scale(p, x):
    return [x*y for y in p]


def mul(p, q):
    out = [Q(0)]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i+j] += x*y
    return out


def sub(p, q):
    return add(p, scale(q, -1))


def mix(ps, w):
    assert len(ps) == len(w)
    return add(*(scale(p, x) for p, x in zip(ps, w)))


def ev(p, x):
    y = Q(0)
    for u in reversed(p):
        y = u + x*y
    return y


def abscoef(p):
    return sum(map(abs, p))


def bernstein(p, a=-1, b=1, pieces=8):
    """Enclose on [a,b] by Bernstein coefficients on equal subintervals."""
    p = p[:]
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    d = len(p)-1
    out = []
    step = Q(b-a)/pieces
    for start in [a+i*step for i in range(pieces)]:
        r = [sum(p[j]*comb(j, l)*start**(j-l) for j in range(l, d+1))
             * step**l/comb(d, l) for l in range(d+1)]
        out.extend(sum(comb(i, j)*r[j] for j in range(i+1)) for i in range(d+1))
    return min(out), max(out)


def sup(p, pieces=8):
    a, b = bernstein(p, pieces=pieces)
    return max(abs(a), abs(b))


def transpose(m):
    return list(zip(*m))


def mm(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in transpose(b)]
            for row in a]


def inverse(m):
    n = len(m)
    p = [[Q(x) for x in row]+[Q(j == i) for j in range(n)]
         for i, row in enumerate(m)]
    for i in range(n):
        j = next(j for j in range(i,n) if p[j][i])
        p[i], p[j] = p[j], p[i]
        p[i] = scale(p[i], 1/p[i][i])
        for j in range(n):
            if j != i:
                p[j] = sub(p[j], scale(p[i], p[j][i]))
    return [row[n:] for row in p]


P = [[Q(1)], [0, Q(1)], [Q(-1,2),0,Q(3,2)], [0,Q(-3,2),0,Q(5,2)],
     [Q(3,8),0,Q(-30,8),0,Q(35,8)]]
D2 = [3,5,7,9]       # squared Legendre normalizations
nodes = [Q(1),Q(7,10),Q(0),Q(-7,10),Q(-1)]
coll = [[ev(p,u) for p in P] for u in nodes]
ci = inverse(coll)
lagrange = [mix(P,v) for v in transpose(ci)]
# slope norms in normalized Legendre coordinates
slopes2 = [sum(x*x/d for x,d in zip(v[1:],D2)) for v in transpose(ci)]
# approximate inverse, followed by fitted correction, rows per port
W = [[0,227643,0,72362536],
     [0,786739,0,421332]]*2+[
     [18715,0,2565669,0],[-18715,0,-2565669,0],
     [1601452,0,-2547367,0],[-1601452,0,2547367,0]]
W = [scale(row,Q(1,1000)) for row in W]
weights2 = [sum(z*z*d for z,d in zip(row,D2)) for row in W]
# All 3 settings have equal duration. In two settings we count 2 outputs,
# in the third we count 4. The conversion multiplies each count by 3/N.
c_ref = Q(1,2000)
eta_ref = Q(1,2)
dark_ref = Q(2,10**6)
L = 16
trig_err = Q(1,2)**(L+1)/factorial(L+1)
port_err = 4*trig_err


def trig(t, sine=False):
    assert abscoef(t) <= Q(1,2)
    out, r = [Q(0)], [Q(1)]
    for j in range(L+1):
        if j % 2 == int(sine):
            out = add(out,scale(r,Q((-1)**(j//2),factorial(j))))
        r = mul(t,r)
    return out


def resp(c=c_ref, f=Q(0), eta=eta_ref, dark=dark_ref, c2=None):
    """Polynomials approximating expected counts per incident photon in setting."""
    if c2 is None:
        c2=c
    def prob(h, offset,c=c):
        # c + (1-2c)sin^2((u-offset)*h)
        return add([Q(1,2)],scale(trig([-2*h*offset,2*h]),c-Q(1,2)))
    def out(p,s=1):
        return add([dark+eta*s*f/4],scale(p,(1-f)*eta*s))
    pp = []
    for sign in [1,-1]:
        a=prob(Q(1,8),sign*Q(3,4))
        b=prob(Q(1,16),-sign*Q(4,5),c2)
        pp += [out(mul(a,b)), out(mul(a,sub([Q(1)],b)),Q(1,8))]
    a=prob(Q(1,8),0)
    b=add([Q(1,2)],scale(trig([0,Q(1,8)],True),Q(1,2)-c2))
    for fir, tap in [(a,Q(1)), (sub([Q(1)],a),Q(1,100))]:
        pp += [out(mul(fir,b),tap),out(mul(fir,sub([Q(1)],b)),tap)]
    return pp


def variance_poly(pp, crop=4):
    lengths = [sum(z*z*d for z,d in zip(row[:crop],D2)) for row in W]
    return mix(pp,scale(lengths,3)), 3*sum(lengths)*port_err


def describe(pp, verbose=True):
    # Interpolation of provisional response in unnormalized Legendre variables
    funcs = [mix(pp,v) for v in transpose(W)]
    errors = [abscoef(v)*port_err for v in transpose(W)]
    coeff = mm(ci, [[ev(f,u) for f in funcs] for u in nodes])
    resid2, bias2, delta2 = Q(0),Q(0),Q(0)
    for j,(d,f,z,e) in enumerate(zip(D2,funcs,transpose(coeff),errors)):
        interp_err = e*(1+sum(abscoef(q) for q in lagrange))
        resid2 += d*(sup(sub(f,mix(P,z)))+interp_err)**2
        bias2 += d*(sup(sub(f,add([z[0]],P[j+1])))+e)**2
        for k,d0 in enumerate(D2):
            delta2 += Q(d,d0)*(abs(z[k+1]-int(k==j))+e*abscoef(ci[k+1]))**2
    v,ve = variance_poly(pp)
    at_nodes = [ev(v,u)+ve for u in nodes]
    vmax = bernstein(v,pieces=16)[1]+ve
    if verbose:
        print("fit intercept P units", [float(x) for x in coeff[0]])
        print("noiseless raw map, slope Frobenius error upper",float(sqrt_up(delta2)))
        print("noiseless map interpolation bias upper",float(sqrt_up(resid2)))
        print("variance times n at probes upper", [float(x) for x in at_nodes])
        print("variance times n uniform upper",float(vmax))
        print("port maxima upper", [float(sup(p)+port_err) for p in pp])
    return sqrt_up(delta2), sqrt_up(resid2), at_nodes, vmax, coeff, sqrt_up(bias2)


def vnorm2(w):
    return sum(x*x*d for x,d in zip(w,D2))


def centered_moment(v,jump,p):
    """Poisson-vector norm moment upper, p even, via part containing 1."""
    assert p%2==0
    a = [Q(1),Q(0)]
    for n in range(2,p+1):
        a.append(sum(comb(n-1,r-1)*v*jump**(r-2)*a[n-r]
                     for r in range(2,n+1)))
    return a[-1]


def risk_bound(delta,resid,V,Vmax,n0,ncal,cut=Q(1,2),verbose=True):
    assert len(ncal)==5 and delta < cut < 1
    V, Vmax = list(map(Q,V)), Q(Vmax)
    jump = 3*sqrt_up(max(weights2))
    ve = sum(a*v/n for a,v,n in zip(slopes2,V,ncal))
    be = max(sqrt_up(a)*jump/n for a,n in zip(slopes2,ncal))
    vl = mix([mul(p,p) for p in lagrange], [v/n for v,n in zip(V,ncal)])
    v = Vmax/n0 + bernstein(vl,pieces=32)[1]
    j = max([jump/n0]+[jump*sup(p)/n for p,n in zip(lagrange,ncal)])
    e4 = centered_moment(ve,be,4)
    m4 = centered_moment(v,j,4)+6*resid**2*v+4*resid*j*v+resid**4
    probfail = centered_moment(ve,be,12)/(cut-delta)**12
    risk = ((v+resid**2+2*sqrt_up(ve*m4)/(1-cut)
                 +sqrt_up(e4*m4)/(1-cut)**2)/(1-delta)**2+24*probfail)
    if verbose:
        print("total scene + calibration",n0+sum(ncal))
        print("variance upper, error before inverse",float(v))
        print("slope fit variance upper",float(ve))
        print("fallback probability upper",float(probfail))
        print("certified risk upper",float(risk))
    return risk


# Fixed, calibrated protocol. Incident photon budgets.
n_scene = 3_450_000_000
n_ref = [1_770_000_000,1_050_000_000,1_560_000_000,1_050_000_000,1_770_000_000]
n_total = n_scene+sum(n_ref)
limit_nodes = [6_500_000,3_850_000,5_700_000,3_850_000,6_500_000]
drift_nodes = [6_325_000,3_725_000,5_525_000,3_725_000,6_325_000]
limit_v = 6_500_000
limit_delta = Q(8,100)
limit_bias = Q(2,100)
limit_cut = Q(43,100)


def derive(p,j):
    # derivatives divided by j factorial
    return [comb(i,j)*p[i] for i in range(j,len(p))]


def slope_resid(p,order):
    cf = [sum(a*ev(p,u) for a,u in zip(v,nodes)) for v in ci]
    delta2 = sum(Q(D2[order],d)*x**2 for x,d in zip(cf[1:],D2))
    rs2 = D2[order]*abscoef(sub(p,mix(P,cf)))**2
    return delta2,rs2


def shift_errors(pp,rad):
    # bounds for additional errors on the entire interval under static or random shifts
    funcs = [mix(pp,v) for v in transpose(W)]
    delta, bias = Q(0), Q(0)
    for j in range(1, len(funcs[0])):
        ds, bs = zip(*(slope_resid(derive(f,j),idx) for idx,f in enumerate(funcs)))
        delta += sqrt_up(sum(ds))*rad**j
        bias += sqrt_up(sum(bs))*rad**j
    return delta,bias


def certify(verbose=True):
    from itertools import product
    rad = Q(1,1000)
    # No-shift trig truncation error is also valid over the enlarged interval.
    assert (1+rad+Q(3,4))/4 <= Q(1,2)
    max_slope = max_bias = max_v = max_center = max_mid = Q(0)
    # The factor 2*eta*(1-f) multiplies slopes and residuals.
    # Offsets, however large, have no contribution to these errors.
    for c,c2 in product([Q(49,100000),Q(51,100000)],repeat=2):
        pp = resp(c=c,c2=c2)
        delta, residual,*_=describe(pp,False)
        ds,bs = shift_errors(pp,rad)
        # ||scale*B-I||_F <= scale||B-I||_F + 2|scale-1|
        low = Q(98,100)*(1-Q(1,2000000))
        high = Q(102,100)
        max_slope = max(max_slope,high*(delta+ds)+2*max(1-low,high-1))
        max_bias = max(max_bias,high*(residual+bs))
        # Check both bypass endpoints. Some probabilities exceed 1/4.
        for f in [Q(0),Q(1,2000000)]:
            pp = resp(c=c,c2=c2,f=f,eta=Q(51,100),dark=Q(22,10**7))
            v,err = variance_poly(pp)
            max_v = max(max_v,bernstein(v,-1-rad,1+rad,16)[1]+err)
            for i,u in enumerate(nodes):
                v0 = sum(abs(ev(derive(v,j),u))*rad**j for j in range(len(v)))+err
                if abs(u)==Q(7,10):
                    max_mid = max(max_mid,v0)
                elif u==0:
                    max_center = max(max_center,v0)
                assert v0 <= drift_nodes[i] <= limit_nodes[i]
    if verbose:
        print("max slope discrepancy upper",float(max_slope))
        print("max interpolation bias upper",float(max_bias))
        print("variance times n, region upper",list(map(float,[max_v,max_mid,max_center])))
    assert max_slope < Q(".065") < limit_delta and max_bias < Q(".00905") < limit_bias
    assert max_v < drift_nodes[0] < limit_v
    risk = risk_bound(limit_delta,limit_bias,limit_nodes,limit_v,n_scene,n_ref,
                      cut=limit_cut,verbose=verbose)
    assert isinstance(risk,Q) and risk < Q(951,100000)
    lower=camera_lower(False)
    if verbose:
        print("lower bound on camera/charged receiver",float(Q(lower,n_total)))
    assert lower*100 > 315*n_total
    return risk


def readout(counts,budgets=None,cut=limit_cut):
    """Return normalized Legendre estimates as (raw P estimates, squared
    normalizations, fallback flag). Each row contains the eight counts.
    The first row is the scene. Reference rows are ordered by nodes."""
    if budgets is None:
        budgets = [n_scene]+n_ref
    assert len(counts) == len(budgets) == 6
    assert all(len(row)==8 and all(int(x)==x and x>=0 for x in row) for row in counts)
    assert min(budgets)>0
    values = mm([scale(row,Q(3,b)) for row,b in zip(counts,budgets)],W)
    mat = mm(ci,values[1:])             # rows are 1, P1, P2,...
    dsq = sum(Q(d,dk)*(x-int(i==j))**2 for i,(dk,row) in enumerate(zip(D2,mat[1:]))
               for j,(d,x) in enumerate(zip(D2,row)))
    if dsq > cut**2:
        return [Q(0)]*4,D2,True
    return mm([sub(values[0],mat[0])],inverse(mat[1:]))[0],D2,False


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    print("nominal, exact Taylor bounds (decimals for orientation)")
    describe(resp())
    print("robust bounds")
    certify()
