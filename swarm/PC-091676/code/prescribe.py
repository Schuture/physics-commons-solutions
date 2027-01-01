"""From a table of desired spatial densities to isospectral NLS fields.

See ../prescribe.md for data and formulas. No field is needed for the
admissibility check, pole sampling, or kinetic prediction.
"""
import argparse
from fractions import Fraction as F
import json
import os
from pathlib import Path

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"
import numpy as np


def parse_decimal(path):
    raw = json.loads(Path(path).read_text(), parse_float=F, parse_int=F)
    x = raw["knots"]
    disks = raw["disks"]
    tables = raw["profiles"]
    if len(x) < 3 or any(v <= u for u, v in zip(x, x[1:])):
        raise ValueError("need at least three strictly increasing spatial knots")
    if not disks or any(y <= a or a <= 0 for _, y, a in disks):
        raise ValueError("each spectral disk must be strictly in the upper half-plane")
    masses = None
    for name, table in tables.items():
        if len(table) != len(disks):
            raise ValueError(f"{name} needs one row per disk")
        for row in table:
            if len(row) != len(x) or min(row) < 0 or row[0] != 0 or row[-1] != 0:
                raise ValueError(f"bad row in {name}, check signs, length, endpoint zeros")
        measured = [sum((v-u)*(r+s)/2 for u, v, r, s in zip(x, x[1:], row, row[1:]))
                    for row in table]
        if masses is not None and measured != masses:
            raise ValueError("the profiles must have exactly equal integral in each disk")
        masses = measured
    if not masses or sum(masses) <= 0:
        raise ValueError("empty pattern")
    return x, disks, tables, masses


def certify(source, depth=12, bits=144):
    """Conservative proof, for exact rational input. Binary subdivisions in x and y."""
    from flint import arb, ctx
    ctx.prec = bits
    ctx.threads = 1
    def A(v):
        return arb(v.numerator) / v.denominator
    _, disks, tables, _ = parse_decimal(source)
    columns = [[A(t) for t in row] for r in tables.values() for row in zip(*r)]
    stack = [(i, x-r, x+r, y-r, y+r, 0) for i, (x, y, r) in enumerate(disks)]
    leaves, worst, level = 0, arb(0), 0
    def dx(x, a, b):
        return max(0, a-x, x-b)
    while stack:
        i, a, b, c, d, l = stack.pop()
        x, y, r = disks[i]
        if dx(x, a, b)**2 + dx(y, c, d)**2 > r*r:
            continue
        pots = []
        for x, y, r in disks:
            r2 = dx(x, a, b)**2 + dx(y, c, d)**2
            R2 = max((a-x)**2, (b-x)**2) + (d+y)**2
            t = A(min(F(1), r2/(r*r)))
            correction = (3*(t-1) - 3*(t*t-1)/2 + (t**3-1)/3)/2
            pots.append(((A(R2/max(r*r, r2)).log()/2-correction)/A(c)).upper())
        bound = max(sum((u*v for u, v in zip(row, pots)), arb(0)).upper()
                    for row in columns)
        if bound < 1:
            worst = max(worst, bound)
            level, leaves = max(level, l), leaves + 1
            continue
        if l >= depth:
            raise ArithmeticError(f"admissibility unresolved in disk {i} at depth {depth} "
                                  f"near {float((a+b)/2):.8g}+{float((c+d)/2):.8g}i")
        for a0, a1 in [(a, (a+b)/2), ((a+b)/2, b)]:
            for c0, c1 in [(c, (c+d)/2), ((c+d)/2, d)]:
                stack.append((i, a0, a1, c0, c1, l+1))
    if not leaves or not worst < 1:
        raise ArithmeticError("no certificate")
    digits = 10
    while True:
        unit = 10**digits
        integer = int((worst*unit).upper().floor().unique_fmpz())+1
        if integer < unit and worst*unit < integer:
            break
        digits += 10
        if digits > bits:
            raise ArithmeticError("raise bit precision to print bound")
    return dict(verified=True, Kf_upper_numerator=integer, denominator=unit,
                bits=bits, leaves=leaves, max_depth=level)


class Pattern:
    def __init__(self, source):
        x, disks, tables, masses = parse_decimal(source)
        self.knots = np.asarray(x, float)
        self.dx = np.diff(self.knots)
        self.pop = {name: np.asarray(tab, float) for name, tab in tables.items()}
        self.cdf = {}
        for name, pop in self.pop.items():
            self.cdf[name] = np.c_[np.zeros(len(disks)), np.cumsum(
                self.dx*(pop[:, 1:]+pop[:, :-1])/2, axis=1)]
        z = np.asarray(disks, float)
        self.center, self.radius = z[:, 0]+1j*z[:, 1], z[:, 2]
        self.mass = np.asarray(masses, float)
        self.M = float(sum(masses))
        if min(self.dx) <= 0 or np.any(self.radius <= 0) or self.M <= 0:
            raise ValueError("invalid or unresolvable numerical scale")
        if not all(np.all(np.isfinite(a)) for a in
                   [*self.pop.values(), self.knots, self.mass, z, self.M]):
            raise ValueError("non-finite data")
        with open(source) as f:
            raw = json.load(f)
        self.bins = np.asarray(raw.get("bins", []), float).reshape(-1, 4)
        if len(self.bins):
            _, y, r, R = self.bins.T
            if not np.all((0 < r) & (r < R) & (R < y)):
                raise ValueError("bin must have 0 < inner < outer < height")

    def R(self, name, X, stream):
        """Spatial primitive of a stream. X and stream are broadcastable."""
        X = np.asarray(X)
        i = np.clip(np.searchsorted(self.knots, X, side="right")-1, 0, len(self.dx)-1)
        d = self.dx[i]
        t = np.clip((X-self.knots[i])/d, 0, 1)
        p = self.pop[name]
        r = p[stream, i]
        s = p[stream, i+1]
        return self.cdf[name][stream, i] + d*(r*t+(s-r)*t**4*(2.5-3*t+t**2))

    def shifts(self, z):
        """K integrated against each disk law, including inside a disk."""
        w = np.asarray(z)[..., None]
        d = abs(w-self.center)
        u = np.minimum(1, (d/self.radius)**2)
        corr = .5*(3*(u-1)-1.5*(u*u-1)+(u**3-1)/3)
        return (np.log(abs(w-self.center.conj())/np.maximum(d, self.radius))-corr)/w.imag

    def draw(self, n, seed):
        """Return unexponentiated norming coordinates in physical units."""
        if n < 1:
            raise ValueError("need at least one pole")
        rng = np.random.default_rng(seed)
        stream = rng.choice(len(self.center), n, p=self.mass/self.M)
        rad = self.radius[stream]*np.sqrt(1-np.cbrt(rng.random(n)))
        z = self.center[stream]+rad*np.exp(2j*np.pi*rng.random(n))
        zet = np.sqrt(rng.uniform(.25, 4., n))*np.exp(2j*np.pi*rng.random(n))
        rank = rng.random(n)
        if len(np.unique(z)) != n:
            raise ArithmeticError("repeat pole in floating point")
        K = self.shifts(z)
        L = n/self.M
        U, Y = [], []
        for name in self.pop:
            lo, hi = (np.full(n, r) for r in self.knots[[0, -1]])
            for _ in range(56):
                x = lo+(hi-lo)/2
                left = self.R(name, x, stream) < self.mass[stream]*rank
                lo, hi = np.where(left, x, lo), np.where(left, hi, x)
            x = (lo+hi)/2
            coeff = self.R(name, x[:, None], np.arange(len(self.mass)))
            U.append(L*x)
            Y.append(L*(x-(K*(coeff-self.mass/2)).sum(axis=1)))
        return dict(z=z, zeta=zet, stream=stream, rank=rank, L=L,
                    names=np.array(list(self.pop)), positions=np.array(U),
                    log_coordinates=np.array(Y))

    def nodes(self, nr, nt):
        """Positive quadrature in normalized radius and polar angle."""
        if nr < 4 or nt < 4:
            raise ValueError("radial and angular orders must be >= 4")
        r, w = np.polynomial.legendre.leggauss(nr)
        r = (1+r)/2
        w = w*3*r*(1-r**2)**2
        unit = (r[:, None]*np.exp(2j*np.pi*(np.arange(nt)+.33)/nt)).ravel()
        z = (self.center[:, None]+self.radius[:, None]*unit).ravel()
        s = np.repeat(np.arange(len(self.mass)), nr*nt)
        return z, s, np.tile(np.repeat(w/nt, nt), len(self.mass))

    def predict(self, edges, T, nr, nt, tolerance=1e-11):
        """Launch, kinetic, free. Last axis is Jensen bin densities then intensity."""
        edges = np.asarray(edges, float)
        z, s, w = self.nodes(nr, nt)
        count = len(z)
        # Diagonal integrand has removable limiting value zero. Co-located
        # nodes of different patches have the same equation and value as well.
        K = np.zeros((count, count))
        for start in range(0, count, 128):
            v = slice(start, start+128)
            h = z[v, None]
            num, den = abs(h-z.conj()), abs(h-z)
            K[v] = np.log(np.divide(num, den, out=np.ones_like(num),
                                   where=den > 0))*w/h.imag
        g = np.stack([(K[:, s == i]).sum(axis=1) for i in range(len(self.mass))])
        tests = []
        for x, y, r, R in self.bins:
            d = np.maximum(r, abs(z-complex(x, y)))
            tests.append(np.maximum(0, np.log(R/d)/np.log(R/r)))
        tests.append(4*z.imag)
        obs = np.asarray(tests)*w
        free = edges+4*z.real[:, None]*T
        def weighted(name, u):
            return (obs@self.R(name, u, s[:, None])).T
        out, res = [], []
        for name in self.pop:
            truth0 = weighted(name, np.broadcast_to(edges, free.shape))
            raw = weighted(name, free)
            u = free.copy()
            for _ in range(600):
                new = free-K@self.R(name, u, s[:, None])
                for j in range(len(self.mass)):
                    new += g[j, :, None]*self.R(name, u, j)
                err = np.max(abs(new-u))
                if err < tolerance:
                    break
                u = .25*u+.75*new
            else:
                raise ArithmeticError("kinetic iteration did not converge, use a finer quadrature")
            out.append([truth0, weighted(name, u), raw])
            res.append(err)
        return np.diff(out, axis=2)/np.diff(edges)[:, None], np.array(res)


def fields(table, data, edges, T, density, nang, guard, cutoff):
    """One numerical grid, with a rectangular-window readout from q only."""
    from field import field, loga
    L = data["L"]
    if T == 0:
        vmax = 0
    else:
        vmax = float(4*np.max(abs(table.center.real)+table.radius)*abs(T))
    limit = max(abs(edges).max(), np.max(abs(table.knots))+vmax)+guard
    side = int(np.ceil(L*limit*density/2))*2
    x = np.arange(-side, side+1)/density
    idx = side+2*np.rint(edges*L*density/2).astype(int)
    if min(np.diff(idx)) <= 0:
        raise ValueError("choose a finer spatial density for these cells")
    bins = table.bins
    if len(bins):
        polar = np.exp(2j*np.pi*(np.arange(nang)+.318309886)/nang)
        probes = ((bins[:, 0]+1j*bins[:, 1])[:, None, None]
                  +bins[:, 2:, None]*polar)
    def acquire(q):
        value = []
        for a, b in zip(idx, idx[1:]):
            mass = np.trapezoid(abs(q[a:b+1])**2)/(b-a)
            v = []
            if len(bins):
                h = loga(q[a:b+1], 1/density, probes).real.mean(axis=-1)
                v = (h[:, 1]-h[:, 0])/np.log(bins[:, 3]/bins[:, 2])*density/(b-a)
            value.append(np.r_[v, mass])
        return np.array(value)
    v = []
    q = []
    for y in data["log_coordinates"]:
        w = np.stack([field(data["z"], data["zeta"], y, t, x, cutoff=cutoff)
                      for t in (0, L*T)])
        v.append([acquire(u) for u in w])
        q.append(w)
    q = np.array(q)
    return dict(x=x, dx=1/density, q=q, readout=np.asarray(v), times=np.array([0., T]),
                bins=bins, indices=idx, edges=x[idx]/L,
                relative_mass=np.trapezoid(abs(q)**2, axis=-1)/density
                              /(4*data["z"].imag.sum())-1)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("--depth", type=int, default=12)
    p.add_argument("--bits", type=int, default=144)
    p.add_argument("--n", type=int, default=128)
    p.add_argument("--seed", type=int, default=87431)
    p.add_argument("--time", type=float, default=.4)
    p.add_argument("--edges", type=float, nargs="+", default=[-1, -.5, 0., .5, 1])
    p.add_argument("--density", type=int, default=24)
    p.add_argument("--angles", type=int, default=64)
    p.add_argument("--cutoff", type=float, default=43.)
    p.add_argument("--guard", type=float, default=1.5)
    p.add_argument("--order", type=int, nargs=2, default=[6, 20], metavar=("NR", "NT"))
    p.add_argument("--out", type=Path)
    p.add_argument("--check-only", action="store_true")
    p.add_argument("--skip-bound", action="store_true")
    args = p.parse_args()
    if not args.skip_bound:
        print("admissibility", json.dumps(certify(args.input, args.depth, args.bits)))
    if args.check_only:
        if args.skip_bound:
            p.error("--check-only needs the bound")
        return
    if not args.out:
        p.error("give --out OUTPUT.npz for the numerical launch")
    if args.density <= 0 or args.guard < 0 or args.angles < 4 or args.cutoff <= 0:
        p.error("invalid grid or cutoff")
    edges = np.array(args.edges)
    if len(edges) < 2 or not np.all(np.diff(edges) > 0):
        p.error("need increasing cell edges")
    tab = Pattern(args.input)
    data = tab.draw(args.n, args.seed)
    data.update(fields(tab, data, edges, args.time, args.density, args.angles,
                       args.guard, args.cutoff))
    # The target prediction uses the numerical grid edges and T only.
    nr, nt = args.order
    coarse, _ = tab.predict(data["edges"], args.time, nr, nt)
    fine, res = tab.predict(data["edges"], args.time, 2*nr, 2*nt)
    data.update(prediction=fine, coarse=coarse, iteration_residual=res)
    change = np.max(abs(fine-coarse), axis=(0, 1, 2))
    print("profiles", data["names"], "L", data["L"])
    print("kinetic mesh change by observable", change, "iteration residual", res)
    print("record mass relative error at both times", data["relative_mass"])
    print("cell edges in X", data["edges"])
    for name, a, b in zip(data["names"], data["readout"], data["prediction"]):
        print(name, "downstream intensity. Measured, kinetic, free")
        print(np.column_stack([a[1, :, -1], b[1, :, -1], b[2, :, -1]]))
    np.savez_compressed(args.out, **data)


if __name__ == "__main__":
    main()

