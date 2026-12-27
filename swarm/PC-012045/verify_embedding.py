"""Rebuild the dimer RISB embeddings in the physical site basis.

Uses spin-factorized determinants without a parity restriction or the
production Fock or saddle solver. Inputs are the saved R, Lambda and two
chemical potentials. The QP mesh and hopping convention are shared.
"""
from itertools import combinations

import numpy as np
import scipy.sparse as sp
from scipy.linalg import block_diag
from scipy.optimize import brentq
from scipy.sparse.linalg import eigsh
from scipy.special import expit
from models import build_hk_ba_2d, make_kgrid_2d_irred, local_h0_ba


def one_spin():
    """All c_i^dagger c_j matrices on four-electron, eight-mode determinants."""
    basis = list(combinations(range(8), 4))
    index = {s: n for n, s in enumerate(basis)}
    ops = np.zeros((8, 8, len(basis), len(basis)))
    for col, src in enumerate(basis):
        for k, j in enumerate(src):
            remainder = src[:k] + src[k+1:]
            for i in range(8):
                if i in remainder:
                    continue
                dest = tuple(sorted(remainder + (i,)))
                ops[i,j,index[dest],col] = (-1)**(k+dest.index(i))
    return ops


def interaction(ops, u, j):
    """Site A on modes 0,1 and B on 2,3. Up determinants run first."""
    number = np.diagonal(ops[np.arange(4), np.arange(4)], axis1=1, axis2=2)
    dim = ops.shape[-1]
    diag = u*(number.T @ number)
    h = sp.csr_matrix((dim**2, dim**2))
    for x, z in [(0,1),(2,3)]:
        a, b = number[x], number[z]
        diag += (u-2*j)*(np.outer(a,b) + np.outer(b,a))
        diag += (u-3*j)*((a*b)[:,None] + a*b)
        # The spin-exchange term has a plus sign after grouping by spin.
        for i, k in [(x,z), (z,x)]:
            h += j*sp.kron(ops[i,k], ops[k,i]+ops[i,k], format='csr')
    return h + sp.diags(diag.ravel())


def rebuild(row, p, ops, rot, hint, v0, components=None):
    R, lam = np.array(row['R']), np.array(row['Lam'])
    u, j, beta = row['U'], row['J'], row['beta']
    hloc = local_h0_ba(p)
    kx, ky, w = make_kgrid_2d_irred(row['nk'])
    h = build_hk_ba_2d(p, kx, ky)
    hop = h - np.diag(hloc)
    ev, vec = np.linalg.eigh(hop*R[None,:]*R[:,None] + np.diag(lam))
    rho = (vec * expit(beta*(row['mu'] - ev))[:,None,:]) @ vec.transpose(0,2,1)
    dp = np.einsum('k,kii->i', w, rho)
    sq = np.sqrt(dp*(1.-dp))
    # Hybridizations from the kinetic-density matrix
    kinetic = np.einsum('k,kij,j,kji->i', w, hop, R, rho)
    d = kinetic/sq
    bath = (lam-row['mu']) + R*d*(1.-2.*dp)/sq
    dc = np.zeros(4)
    if row['dc_mode'] != 'none':
        n = dp
        if row['dc_mode']=='hf_bare':
            e, v = np.linalg.eigh(h)
            mu0 = brentq(lambda m: 2*w @ expit(beta*(m-e)).sum(axis=1)-3.,
                         e.min()-1.,e.max()+1.,xtol=1.e-13)
            n = np.einsum('k,kij,kj->i', w, v**2, expit(beta*(mu0-e)))
        site = n[:2] + n[2:]
        dc = np.tile(.5*u*site + (u-2.5*j)*site[::-1], 2)
    emb = np.block([[np.diag(hloc-dc-row['mu_emb']), np.diag(d)],
                    [np.diag(d), np.diag(bath)]])
    hs = rot @ emb @ rot.T
    t = sp.csr_matrix(np.einsum('ij,ijab->ab', hs, ops))
    mat = sp.kronsum(t,t,format='csr') + hint
    val, vec = eigsh(mat, k=1, which='SA', v0=v0, tol=2.e-13)
    amp = vec[:,0].reshape(t.shape)
    rdm = rot.T @ np.einsum('ijab,ab->ij', ops, amp @ amp.T) @ rot
    nd = 2*np.diag(rdm[:4,:4])
    if components is not None:
        # Unsubtracted internal energy. Count the intra-dimer hopping
        # in hloc once, and exclude the auxiliary bath and constraints.
        assert row['dc_mode']=='none'
        components.update(kinetic=float(2*R @ kinetic),
                          local=float(hloc @ nd),
                          interaction=float(vec[:,0] @ (hint @ vec[:,0])))
        components['total'] = sum(components.values())
    return dict(energy=abs(val[0]-row['e_emb']),
                qp_density=max(abs(2.*dp-row['n_orb_ba'])),
                physical_density=max(abs(nd-row['nd_imp_ba'])),
                physical_total=abs(nd.sum()-3.),
                residual_df=max(abs(np.diag(rdm[:4,4:])-R*sq)),
                residual_nf=max(abs(np.diag(rdm[4:,4:])+dp-1.)))


def verify(data):
    ops = one_spin()
    rot = block_diag(np.kron([[1.,1.],[1.,-1.]],np.eye(2))/np.sqrt(2), np.eye(4))
    rng = np.random.default_rng(12045)
    matrices = {}
    checks = []
    for row in data['rows']:
        assert row['solver']=='RISB-dimer'
        uj = row['U'], row['J']
        if uj not in matrices:
            matrices[uj] = interaction(ops, *uj)
        m = matrices[uj]
        check = rebuild(row, data['parameters'][row['model']], ops, rot, m,
                        rng.standard_normal(m.shape[0]))
        if max(check.values()) >= 1.e-8:
            raise ValueError((row['model'], uj, row['dc_mode'], check))
        checks.append(check)
    maxima = {key:float(max(c[key] for c in checks)) for key in checks[0]}
    return dict(dimer_points=len(checks), max_abs_error=maxima)


def verify_seeds(data, attempts):
    """Test new starts and compare the unsubtracted energies for distinct roots."""
    refs = {(r['U'],r['J'],r['dc_mode']):r for r in data['rows']
            if r['nk']==96 and r['beta']==145. and r['model']=='L'}
    assert len(attempts)==33
    ops = one_spin()
    rot = block_diag(np.kron([[1.,1.],[1.,-1.]],np.eye(2))/np.sqrt(2), np.eye(4))
    rng = np.random.default_rng(12045)
    distinct, rejected = [], []
    for a in attempts:
        key = tuple(a['key'])
        ref = refs[key]
        if not a['accepted']:
            rejected.append(dict(key=key, label=a['label'], residual=a['err']))
            continue
        assert a['err'] < 1.e-8
        assert abs(a['reference']-ref['eM_phys'])<1.e-8
        assert abs(a['D']-a['reference']-a['difference'])<1.e-10
        if abs(a['difference'])<1.e-7:
            continue
        h = interaction(ops, *key[:2])
        p = data['parameters']['L']
        entry = dict(key=key, label=a['label'], n_even_lower=a['n_even_lower'],
                     D=a['D'], edge_bound=a['edge_bound'])
        # Test the far edge directly at X=(pi,0) for a distinct saddle.
        hk = build_hk_ba_2d(p,np.array([np.pi]),np.array([0.]))[0]
        R = np.array(a['R'])
        hq = (hk-np.diag(local_h0_ba(p))) * R[:,None]*R[None,:]
        hq += np.diag(np.array(a['Lam']) - a['mu'])
        entry['X_lower_even'] = float(np.linalg.eigvalsh(hq[:2,:2])[0])
        for name,row in [('reference',ref), ('alternate',dict(ref,**a))]:
            e = {} if key[2]=='none' else None
            checks = rebuild(row,p,ops,rot,h,rng.standard_normal(h.shape[0]),e)
            assert max(checks.values()) < 1.e-8, checks
            entry[name] = e
        if key[2]=='none':
            entry['delta_energy'] = entry['alternate']['total'] - entry['reference']['total']
        distinct.append(entry)
    return dict(attempts=len(attempts), rejected=rejected, distinct=distinct,
                matched=len(attempts)-len(rejected)-len(distinct))


if __name__ == '__main__':
    import json
    from pathlib import Path
    print(json.dumps(verify(json.loads(Path(__file__).with_name(
        'risb_comparison.json').read_text())), indent=2))
