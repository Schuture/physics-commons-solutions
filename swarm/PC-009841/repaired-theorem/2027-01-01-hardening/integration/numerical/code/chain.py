"""S1 local chain as both a stochastic transition and a law propagator."""
import numpy as np
from common import choose


def fiber(m, mask):
    return [mask] + [mask ^ (1 << i) for i in range(m)]


def step(m, mask, weight, rng):
    """One heat-bath step. Use the auxiliary state if its fiber is empty."""
    i = rng.integers(2*m)
    t = mask if i >= m else mask ^ (1 << int(i))
    states = fiber(m, t)
    weights = [weight(s) for s in states]
    weights[0] *= m
    return states[choose(weights, rng)] if sum(weights) > 0 else t


def diffuse(p):
    """Apply the symmetric half-lazy single flip. p may be a density."""
    m = len(p).bit_length()-1
    x = p*m
    for i in range(m):
        a = 1 << i
        x.reshape(-1, 2, a)[:] += p.reshape(-1, 2, a)[:, ::-1, :]
    return x/(2*m)


class Local:
    """O(m 2^m) application or transpose application, no dense kernel."""
    def __init__(self, w):
        self.w = np.asarray(w, float)
        self.den = diffuse(self.w)
        self.empty = self.den == 0
        self.den[self.empty] = 1

    def apply(self, p):
        q = diffuse(p)/self.den
        return self.w * diffuse(q) + self.empty*q

    def backward(self, f):
        return diffuse((diffuse(f*self.w)+self.empty*f)/self.den)

    def power(self, p, steps):
        p = np.asarray(p, float)
        for _ in range(steps):
            p = self.apply(p)
        return p


def conditional(mask_mass, weights):
    """Ideal fresh evaluation is deterministic here. Fallback at ceil(h/2)."""
    w = weights.sum(axis=1)
    out = weights*(mask_mass / np.where(w > 0, w, 1.))[:, None]
    i = np.flatnonzero(w == 0)
    j = (np.bitwise_count(i)+1)//2
    if len(j) and int(j.max()) >= out.shape[1]:
        out = np.pad(out, ((0, 0), (0, int(j.max())+1-out.shape[1])))
    out[i, j] = mask_mass[i]
    return out


def draw_total(mask, weights, rng):
    if weights.sum() > 0:
        return 2*choose(weights, rng)
    return 2*((mask.bit_count()+1)//2)

