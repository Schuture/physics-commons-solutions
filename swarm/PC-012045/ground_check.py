"""Low-temperature sensitivity check for a specified finite ED bath.

The impurity uses one ground state in a tracked even sector. A separate
charge/parity scan tests the sector at the last impurity Hamiltonian.
This is a ground-state approximation, not the thermal calculation. The
lattice sum and bath fit still use the same Matsubara grid as before.
"""
from collections import deque
import argparse
import json
from pathlib import Path
import time

import numpy as np
from scipy.sparse.linalg import eigsh

from fock import SectorBasis, lanczos_green_matsubara, build_kanamori_terms_ba
from models import model_luo2023
from solvers import solve_ed_cdmft, _orbital_parity_indices
from run_ed_final import pad_bath

HERE = Path(__file__).resolve().parent


class Sector:
    """Fixed spin counts and two parities with a diagonal star bath.

    Mirror parity is explicit in SectorBasis. We also conserve the parity
    of the total x population (both spins and all x baths): pair hopping
    changes this number only by two. No symmetry assumption on the energy
    ordering of these sectors is used when scanning.
    """
    def __init__(self, problem, key):
        up, dn, mirror, xpar = key
        self.key = key
        self.b = SectorBasis(problem.m, up, dn, mirror, problem.mirror)
        self.ix = _orbital_parity_indices(self.b, problem.xmask)[xpar]
        self.int_part = self.project(self.b.build_interaction_csr(problem.terms))
        # A sparse pattern whose signed entries label the individual bath
        # couplings. Only the diagonal and bath amplitudes change between steps.
        labels = np.zeros((problem.m, problem.m))
        self.bath = (problem.parent, np.arange(4, problem.m))
        labels[self.bath] = np.arange(1, problem.m-3)
        links = self.project(self.b.build_onebody_csr(labels + labels.T))
        self.labels = links.data.astype(np.int32)
        self.links = links
        self.pop = (np.arange(1 << problem.m)[:, None] >> np.arange(problem.m)) & 1
        self.pop = self.pop.astype(float)
        self.prev = None

    def project(self, h):
        return h[self.ix, :][:, self.ix].tocsr()

    def operator(self, h):
        e = self.pop @ np.diag(h)
        diag = np.empty(self.b.dim)
        for _, _, u, d, off in self.b.blocks:
            diag[off:off+len(u)*len(d)] = (e[u, None] + e[None, d]).ravel()
        v = h[self.bath]
        # Negative indices index the reversed, sign-reversed part.
        self.links.data = np.r_[0., v, -v[::-1]][self.labels]
        self.links.setdiag(diag[self.ix])
        return self.int_part + self.links

    def minimum(self, h, rng, fresh=False):
        mat = self.operator(h)
        x = rng.normal(size=mat.shape[0])
        x /= np.linalg.norm(x)
        if self.prev is not None and not fresh:
            x = self.prev + .001 * x
        vals, vecs = eigsh(mat, k=1, v0=x, which='SA', tol=2.e-10, maxiter=2500)
        self.prev = vecs[:, 0].copy()
        res = float(np.linalg.norm(mat @ self.prev - vals[0]*self.prev))
        assert res < 1.e-7, res
        return float(vals[0]), res

    def state(self):
        v = np.zeros(self.b.dim)
        v[self.ix] = self.prev
        return v


class GroundState:
    def __init__(self, counts, key, lanczos=120):
        self.parent = np.repeat(np.arange(4), counts)
        modes = list(range(4)) + list(self.parent)
        self.m = len(modes)
        self.mirror = sum(1 << i for i, o in enumerate(modes) if o in (2, 3))
        self.xmask = sum(1 << i for i, o in enumerate(modes) if o in (0, 2))
        self.terms = build_kanamori_terms_ba(3.7, .6)
        self.key = key
        self.lanczos = lanczos
        self.cache = {}
        self.rng = np.random.default_rng(12045)
        self.last_h = None
        self.last_e = None
        self.residuals = []

    def sector(self, key):
        if key not in self.cache:
            self.cache[key] = Sector(self, key)
        return self.cache[key]

    def __call__(self, h, terms, n_corr, odd_mask, iwn, beta, **opts):
        assert n_corr == 4 and odd_mask == self.mirror and not opts['use_boltzmann']
        assert terms == self.terms and h.shape == (self.m, self.m)
        self.last_h = h.copy()
        src = self.sector(self.key)
        up, dn, p, q = self.key
        assert up == dn
        E, resid = src.minimum(h, self.rng)
        self.last_e = E
        self.residuals.append(resid)
        psi = src.state()
        g = np.zeros((4, len(iwn)), complex)
        n = np.zeros(4)
        for orb in range(4):
            norm_sum = 0.
            for sign in (-1, 1):
                tgt = self.sector((up+sign, dn, p ^ (orb//2), q ^ (1-orb%2)))
                apply = src.b.apply_cdag_up if sign > 0 else src.b.apply_c_up
                v = apply(tgt.b, orb, psi)[tgt.ix]
                norm = v @ v
                norm_sum += norm
                if sign < 0:
                    n[orb] = 2 * norm
                g[orb] += lanczos_green_matsubara(tgt.operator(h), v, E, sign, iwn,
                                                 max_iter=self.lanczos)
            assert abs(norm_sum - 1.) < 1.e-10
        return g, dict(n_active=1, gs_sector=self.key[:3], max_ex_weight=0.,
                       n_imp_orb=n.tolist(), E0=E)

    def scan(self, span=2):
        """Test the final candidate in nearby even and odd charge sectors.

        SU(2) symmetry allows minimal |Sz| for each total electron number.
        For the tracked candidate also check |Sz|=1 for a spin degeneracy.
        """
        n0 = sum(self.key[:2])
        checks = []
        for delta in [0] + [d for a in range(1, span+1) for d in (-a, a)]:
            n = n0 + delta
            for p in (0, 1):
                for q in (0, 1):
                    key = ((n+1)//2, n//2, p, q)
                    # A fresh start in every sector, including the tracked one.
                    cached = key in self.cache
                    op = self.sector(key)
                    e, res = op.minimum(self.last_h, self.rng, fresh=True)
                    checks.append(dict(key=list(key), energy=e, residual=res, dE=e-self.last_e))
                    print('sector', key, f'dE={e-self.last_e:+.7f}', flush=True)
                    if not cached:
                        del self.cache[key]
        up, dn, p, q = self.key
        key = (up+1, dn-1, p, q)
        e, res = self.sector(key).minimum(self.last_h, self.rng, fresh=True)
        checks.append(dict(key=list(key), energy=e, residual=res, dE=e-self.last_e))
        return checks


class Pulay:
    """Regularized residual extrapolation, using only the first 20 frequencies."""
    def __init__(self):
        self.pairs = deque(maxlen=6)

    def __call__(self, old, new, mix):
        self.pairs.append(((new-old)[:, :20].ravel(), (1.-mix)*old+mix*new))
        f = np.vstack([x for x, _ in self.pairs])
        a = (f.conj() @ f.T).real
        a += np.eye(len(a)) * max(1.e-16, 1.e-8*np.trace(a))
        coef = np.linalg.solve(a, np.ones(len(a)))
        coef /= coef.sum()
        if np.abs(coef).sum() > 8:
            return self.pairs[-1][1]
        return sum(c * pair[1] for c, pair in zip(coef, self.pairs))


def run(source, layout, key, steps, scan):
    seed = json.loads((HERE / source).read_text())
    init = np.array(seed['sigma_re']) + 1j*np.array(seed['sigma_im'])
    counts = tuple(int(c) for c in layout)
    assert all(a <= b for a, b in zip(seed['bath_counts'], counts))
    bath = pad_bath([np.array(a) for a in seed['bath']], counts)
    settings = dict(U=3.7, J=.6, mode='dimer', dc_mode='hf_sc', beta=145.,
                    n_tot=3., nk=32, n_iw=200, n_fit=80, weight_pow=1.,
                    bath_counts=counts, use_boltzmann=False, k_states=1,
                    max_iter=steps, mix=.6, tol=5.e-4)
    imp = GroundState(counts, key)
    t0 = time.monotonic()
    cpu0 = time.process_time()
    trace = []

    def add(row):
        trace.append(row)
        print(f"{layout} {row['it']:2d} r={row['err']:.5g} E_in={row['eM_in']:+.6f} "
              f"n_imp={row['n_imp']:.5f} t={time.monotonic()-t0:.1f}s "
              f"cpu={time.process_time()-cpu0:.1f}s", flush=True)

    r = solve_ed_cdmft(model_luo2023(), **settings, bath_init=bath, sigma_init=init,
                       mu_init=seed['mu'], iteration_hook=add, impurity_solver=imp,
                       sigma_mixer=Pulay())
    result = {k:v for k,v in r.items() if not k.startswith('_') and k != 'gamma_present'}
    result.update(settings=settings, trace=trace, n_imp=sum(r['n_imp_orb']),
                  n_lat=sum(r['n_orb_ba']), bath=[p.tolist() for p in r['_bath_params']],
                  sigma_re=r['_Sigma'].real.tolist(), sigma_im=r['_Sigma'].imag.tolist(),
                  seed=source, key=list(key), h_final=imp.last_h.tolist(),
                  eigenvalue=imp.last_e, eigen_residuals=imp.residuals,
                  lanczos=imp.lanczos, scan=[], checked=False)
    # Distinguish the two seeds of the balanced-bath calculation.
    suffix = '_from_1212' if source == 'bath_1212.json' and layout == '2222' else ''
    path = HERE / f'ground_{layout}{suffix}.json'

    def save():
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')

    save()
    if scan:
        checks = imp.scan()
        result.update(scan=checks, checked=all(x['dE'] >= -1.e-7 for x in checks))
        save()
    print(path.name, 'r', r['err'], 'D', r['eM_zp_0'], 'checked', result['checked'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--layout', default='2222', choices=['2121','1212','2222'])
    parser.add_argument('--source', default='bath_2121.json')
    parser.add_argument('--sector', type=int, nargs=4, default=[5,5,0,0])
    parser.add_argument('--steps', type=int, default=18)
    parser.add_argument('--no-scan', action='store_true')
    a = parser.parse_args()
    run(a.source, a.layout, tuple(a.sector), a.steps, not a.no_scan)
