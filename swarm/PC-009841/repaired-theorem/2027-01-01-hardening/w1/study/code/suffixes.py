"""Direct moving-prefix/frozen-suffix test for general complex directions.

Two routes to every prefix length of a given word. Complex differentiation
uses polarization of real skew derivatives. Test points are exact planted
roots up to floating point error, without typicality or asymptotic claims.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import factorial
from time import monotonic
import argparse
import numpy as np
from fock import amplitudes, state, dg, selected
from jets import const
from root import bundle, planted, norm
from words import vertex


# Lowercase a,b,c are the adjoints of the three null types, uppercase
# the nulls. l is the raw E_11 derivative. P,1,2,3,x,y,s as in words.py.
special = {"a": (0,1), "b": (0,2), "c": (2,1)}


def atom(h, key):
    if key.lower() in special:
        i,j = special[key.lower()]
        G = h.C[i] @ h.C[j].H
        eta = h.eta[i:i+1,j:j+1]
        if key.isupper():
            return G.H, 0.*eta
        return G, -eta
    if key == "l":
        return h.e[0]@h.e[0].H, 0.*h.p0
    return vertex(h,key)


def polar(d):
    # Degree d in z, z^-1, with steps of 2. Project to z^d.
    for q in range(d+1):
        z = np.exp(1j*np.pi*q/(d+1))
        yield z, z**(-d)/(d+1)


def expand(x, n):
    while x.n < n:
        x = x.extend(0.*x)
    return x


def direct(ref, n, word, p):
    """Prefix acts on the entire suffix and suffix acts only on the ket."""
    d = sum(c.lower() in special for c in word)
    result = 0.
    for z, factor in polar(d):
        g, w = const(ref.U,1), const(1.,1)
        for i,c in enumerate(word):
            if i <= p:
                h = bundle(g,ref) if i else ref.h
            G, b = atom(h, c)
            if c.lower() in special:
                G = (G*z)+(G.H*z.conjugate())
                b = b*z
            G, b = expand(G, g.n), expand(b, g.n)
            g = g.extend(1j*G@g/ref.m)
            w = (-1j*w).extend(w*b)
        result += factor*np.array([(w*a).a[-1,0,0] for a in amplitudes(g,ref,n)])
    return result


def forests(word):
    """Return the smallest prefix length admitting each ordered forest."""
    j = len(word)
    for parents in product(*(range(i+1,j+1) for i in range(j))):
        p = 0
        nodes = [[] for _ in range(j+1)]
        for i,t in enumerate(parents):
            nodes[t].append((word[i], tuple(nodes[i])))
            if t != j:
                p = i+1
        yield p,tuple(nodes[-1])


def run(ref,n,word):
    m,j = ref.m,len(word)
    start = monotonic()
    ket = state(ref.U,ref,n)
    rows = selected(ref,n)
    assert rows.any()

    @lru_cache(None)
    def contracted(node):
        name, children = node
        # A real-direction derivative of a Hermitian matrix is Hermitian.
        # The Boolean indicates that a subtree needs complex polarization.
        slots = [contracted(child) for child in children]
        d = sum(s[2] for s in slots)
        mat, scalar = 0.,0.
        for z, factor in polar(d):
            U = const(ref.U,1)
            for G, _, use_pol in slots:
                if use_pol:
                    G = z*G+z.conjugate()*G.conj().T
                assert norm(G-G.conj().T) < 2e-8*(1+norm(G))
                U = U.extend(1j*G@U/m)
            h = bundle(U,ref) if slots else ref.h
            G,b = atom(h,name)
            mat += factor*G.a[-1]
            scalar += factor*b.a[-1,0,0]
        return mat,scalar,bool(d or name.lower() in special)

    @lru_cache(maxsize=12000)
    def ket_action(seq):
        if not seq:
            return ket
        x = ket_action(seq[:-1])
        G,b,_ = contracted(seq[-1])
        return dg(G,x,m,n)/m + b*x

    print(f"m={m} n={n} word={word} start", flush=True)
    # All direct prefix lengths. The last two must agree, since freezing
    # the last single operator changes nothing.
    y = np.array([direct(ref,n,word,p) for p in range(j+1)])
    assert norm(y[j]-y[j-1]) < 1e-11*(1+norm(y[j]))
    if word[-1] in "ABC":
        assert norm(y[j]) < 1e-9*(1+norm(y))
    print("  direct %.2fs"%(monotonic()-start), flush=True)
    cnt = Counter(forests(word))
    data = np.zeros_like(y)
    scale = np.zeros(j+1)
    sizes = np.zeros(j+1,dtype=int)
    for (p,seq),mult in cnt.items():
        term = (-1j)**(j-len(seq))*mult*ket_action(seq)[rows]
        data[p] += term
        scale[p] += norm(term)
        sizes[p] += mult
    z = np.cumsum(data,axis=0)
    norms = np.cumsum(scale)
    assert np.array_equal(np.cumsum(sizes),[factorial(j)//factorial(j-p) for p in range(j+1)])
    err = np.linalg.norm(z-y,axis=1)
    ratios = err/np.maximum(norms,1e-30)
    # Use an absolute allowance as the direct answer can be exactly zero.
    assert np.all(err<1e-10*(1+norms)),(word,err,norms)
    print("  prefix length, allowed forests, direct norm, abs error, error/term L1")
    for p,s in enumerate(np.cumsum(sizes)):
        print(f"  {p:2d} {s:9d} {norm(y[p]):.4e} {err[p]:.3g} {ratios[p]:.3g}")
    print(f"  nodes={contracted.cache_info().currsize} elapsed {monotonic()-start:.2f}s", flush=True)
    contracted.cache_clear()
    ket_action.cache_clear()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--m", type=int,default=7)
    p.add_argument("--n", type=int,default=4)
    p.add_argument("--seed",type=int,default=8759)
    p.add_argument("--words",nargs="+",default=["a3x2","1Ab2s","b1x3c","3ayB"])
    arg = p.parse_args()
    ref = planted(arg.m,arg.seed)
    for w in arg.words:
        run(ref,arg.n,w)
