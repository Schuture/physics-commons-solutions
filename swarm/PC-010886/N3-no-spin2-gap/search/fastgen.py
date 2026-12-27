"""Generate the arrays for local searches in a single pass through the mixed moments."""

from local import *
import local, radial


def exact(N, H, l, mixed, isolated):
    a = 0 if isolated else (l + 1 if l else 3)
    K = H - a - 1
    S, den = radial.lifted(l, K, mixed)
    from accelerate import Projection, gmp

    t = Projection.build(S, den, N, a, mixed)
    U = np.array(gmp.entries(t.mat), object).reshape(*t.shape, 2 if mixed else 1, -1)
    return U.transpose(0, 3, 4, 1, 2), den


def attach(N, H, l, mixed, isolated, U, den):
    path = build.name(N, H, l, mixed, isolated)
    if path.exists():
        return
    a = 0 if isolated else (l + 1 if l else 3)
    Z = W.shift(den, a)
    # Remove the deferred square root on odd powers for O.Template.
    prec = 384
    q = isqrt(2 << (2 * prec))
    X = U[0] * (1 << prec) + U[1] * q
    odd = [i for i, (u, b) in enumerate(radial.indices(N)) if u % 2]
    X[:, odd] = U[1, :, odd].swapaxes(0, 1) * (1 << prec) + (U[0, :, odd].swapaxes(0, 1) // 2) * q
    # Conversion is only used for the initial numerical preconditioner.
    n = max(v.bit_length() for v in X.flat)
    more = max(0, n - 970)
    if more:
        X = X // (1 << more)
    V = np.array(X, float).astype(np.longdouble) * np.ldexp(np.longdouble(1), more - prec)
    np.savez(path, W=V, Z=np.array(list(map(str, Z)), np.longdouble))


def prepare(N, B, degree, region):
    H = local.height(N)
    build.work.mkdir(parents=True, exist_ok=True)
    if (matrix_cache(N, B, degree, region) / "finished").exists():
        return local.compare(N, B, degree, region)
    start = time.time()
    T = {}
    original = local.mixed_moments
    px = neighborhood(region)[-1]
    for l in list(range(H - 1)) + [None]:
        isolated = l is None
        if isolated:
            l = 0
        U, Z = exact(N, H, l, True, isolated)
        attach(N, H, l, True, isolated, U, Z)
        local.prep = lambda *args: (U, Z)
        T[l, isolated] = original(N, H, B, l, isolated, degree, px)
        del U, Z
        print("mixed", N, l, isolated, round(time.time() - start, 2), flush=True)
    local.prep = prep
    local.mixed_moments = lambda n, h, b, l, isolated, d, p: T.pop((l, isolated))
    local.generate(N, B, degree, region)
    print("total", time.time() - start, flush=True)
    local.compare(N, B, degree, region)


if __name__ == "__main__":
    n, b, degree, zone = sys.argv[1:]
    prepare(int(n), int(b), int(degree), zone)
