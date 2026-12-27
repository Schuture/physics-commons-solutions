"""Optional search-time variant of fastgen. Retain the compressed verification
tables for the discovery session only. The independent checker never reads them.
"""

from fastgen import *
import fastgen, verify as V, pickle
from accelerate import Projection, gmp


def construct(N, H, l, mixed, isolated):
    assert mixed
    a = 0 if isolated else (l + 1 if l else 3)
    K = H - a - 1
    S, den = radial.lifted(l, K, mixed)
    t = Projection.build(S, den, N, a, mixed)
    del S
    t.compress(N, 2 * W.ROOT_DEN, 2 * W.ROOT + 1, bits=224 if isolated else 144)
    M = t.mat
    t.mat = None
    pickle.dump(((N, H, l, mixed, isolated), (t, den)), stream, protocol=5)
    del t.rounded
    U = np.array(gmp.entries(M), object).reshape(*t.shape, 2, -1)
    return U.transpose(0, 3, 4, 1, 2), den


def try_both(n, b, degree, zone):
    global stream
    h = height(n)
    root = build.work / "search-only"
    root.mkdir(parents=True, exist_ok=True)
    cached = root / f"compressed-{n}-{h}.pkl"
    if cached.exists() or (matrix_cache(n, b, degree, zone) / "finished").exists():
        return fastgen.prepare(n, b, degree, zone)
    tmp = cached.with_suffix(f".{os.getpid()}.write")
    pairs = list(range(0, h - 1, 2)) + [None]

    def publish(*args):
        for l in pairs:
            k = (n, h, l or 0, False, l is None)
            pair = V.prep(*k, compile_table=True)
            pickle.dump((k, pair), stream, protocol=5)
        stream.flush()
        tmp.replace(cached)
        print("retained", cached, flush=True)
        return do_compare(*args)

    do_compare = local.compare
    fastgen.exact = construct
    local.compare = publish
    with tmp.open("wb") as stream:
        pickle.dump(h + len(pairs), stream)
        fastgen.prepare(n, b, degree, zone)


if __name__ == "__main__":
    n, b, d, zone = sys.argv[1:]
    try_both(int(n), int(b), int(d), zone)
