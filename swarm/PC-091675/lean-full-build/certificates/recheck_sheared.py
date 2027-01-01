"""Independent recheck of the certified sheared example (Theorem 3.6) of the paper, using python-flint 0.9.0.
Differentiate in the right-handed orthogonal coordinates (sigma,zeta,z),
with z the Cartesian height. No inputs from the submitted Python scripts.
"""
from flint import arb, ctx
ctx.prec = 192


def enclose(a, b, d):
    return (arb(a)/d).union(arb(b)/d)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


f0 = 1 / (2 * (1 + arb(2).sqrt()).sqrt())
h = f0 + enclose(1, 2, 1000)


def evaluate(k, eta, tor, offset):
    # Set X/k = u and Y/k = v before evaluation. Y = -sin(z).
    u, v = -eta*offset.sin(), -eta*offset.cos()
    x, y = k*u, k*v
    cz = (1-y*y).sqrt()
    nu = (2*tor).sin()
    nup = 2*(2*tor).cos()
    A, Q = nu.cosh(), nu.sinh()
    T = (A*A-k*k).sqrt()
    # sin(xi),cos(xi) by solving X=-C A sin(xi)+Y Q cos(xi),
    # T=C A cos(xi)+Y Q sin(xi). Both angles use the principal branch.
    s = (y*Q*T - cz*A*x)/(A*A-y*y)
    c = (cz*A*T + y*Q*x)/(A*A-y*y)
    sigma = 1 + (y*Q/(cz*A)).atan() - (x/T).atan()
    R = (1+sigma*sigma).sqrt()
    H = 2*R
    G = R+nup/2
    require(T > 0 and sigma > 0 and G > 0 and cz > 0, "chart")
    # Metric diagonal (G/H^2, G, 1). P+i*T/2 = (Bx+i*By)*K.
    P = (cz*s*Q-y*c*A)/2
    beta = (P/H, T/2, x)
    velocity = (P*H/G, T/(2*G), x)
    dX = (-T, -2*nup*P, -y*s*A-cz*c*Q)
    dk = (u*dX[0], u*dX[1], u*dX[2]-v*cz)
    V = 1-s*s+Q*Q  # avoid dependency loss near cos(xi) = 1
    dV = (-2*s*c, 2*Q*A*nup, 0)
    dG = (sigma/R, -2*nu, 0)
    f2 = V/(4*G)+x*x
    f = f2.sqrt()
    require(f > 0 and velocity[1] > 0, "speed")
    df = tuple(((dV[j]-V*dG[j]/G)/(4*G)+2*x*dX[j])/(2*f) for j in range(3))
    along = sum(a*b for a,b in zip(velocity, df))/velocity[1]
    det = sum(dk[i]*(beta[j]*df[l]-beta[l]*df[j])
              for i,j,l in ((0,1,2),(1,2,0),(2,0,1)))
    drift = (2*h/f-1) * det*H/(G*f2)
    return cz/velocity[1], f-f0, along, drift


def main():
    # The original strip and bounds on a different subdivision.
    n = central = side = edge = 0
    for eta in [-1,1]:
        for i in range(16):
            k = enclose(i, i+1, 800)
            for j in range(-40, 40):
                tor = enclose(j, j+1, 500)
                lo = min(0, 6*j)-5
                hi = max(0, 6*(j+1))+5
                for m in range(7):
                    offset = enclose(7*lo+m*(hi-lo), 7*lo+(m+1)*(hi-lo), 3500)
                    rate, delta, along, drift = evaluate(k, eta, tor, offset)
                    tag = (eta,i,j,m)
                    require(0 < rate < 5, ("rate", tag))
                    require(1 < 10*eta*drift < 5, ("drift", tag))
                    n += 1
                    if -10 <= j < 10:
                        require(2000*delta < 1, ("central", tag))
                        central += 1
                    else:
                        require((1 if j >= 10 else -1)*50*along > 1, ("side", tag))
                        side += 1
                    if j in (-40,39):
                        require(250*delta > 1, ("edge", tag))
                        edge += 1
    require((n,central,side,edge) == (17920,4480,13440,448), "counts")
    print("PASS orthogonal chart, 192-bit Arb, both signs")
    print(f"PASS {n} boxes, {central} central, {side} side, {edge} edge")
    print("PASS original strip, strength, derivative, rate and pointwise drift inequalities")


if __name__ == "__main__":
    main()
