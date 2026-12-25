"""Exact fermionic Fock-space & Kanamori Hamiltonian in the bonding/antibonding (BA) basis.

Cluster orbitals (4 total, spin-degenerate -> 8 spin-orbitals):
  0: x+  (bonding d_{x^2-y^2},   mirror parity +1)
  1: z+  (bonding d_{3z^2-r^2},  mirror parity +1)
  2: x-  (antibonding d_{x^2-y^2}, mirror parity -1)
  3: z-  (antibonding d_{3z^2-r^2}, mirror parity -1)

Optional bath orbitals (4..4+N_b-1), each assigned a mirror parity p_b in {+1, -1}
(encoded as 0 for +, 1 for -). Total modes per spin: M = 4 + N_b.

Interaction Hamiltonian (exact on-site Kanamori on Ni sites i = A, B):
  H_int = U sum_{i,m} n_{im↑} n_{im↓}
        + U' sum_{i,σ} n_{ixσ} n_{iz,-σ}
        + (U' - J) sum_{i,σ} n_{ixσ} n_{izσ}
        - J_sf sum_i (d_{ix↑}† d_{ix↓} d_{iz↓}† d_{iz↑} + h.c.)
        + J_ph sum_i (d_{ix↑}† d_{ix↓}† d_{iz↓} d_{iz↑} + h.c.)
where for rotationally invariant Kanamori: U' = U - 2J, J_sf = J_ph = J.
For density-density: J_sf = J_ph = 0 (with U' = U - 2J).

Exact symmetries preserved: (N_up, N_dn, P), where P = sum_{odd-parity orbitals, σ} n mod 2 in {0, 1}.
Using vectorized bit manipulation + CSR sparse matrices, sectors up to M=12
(e.g. (6,6,0): dim ~ 427k) are constructed cleanly and fast on 1 CPU core.
"""
from __future__ import annotations
from itertools import combinations
import numpy as np
import scipy.sparse as sp


def build_kanamori_terms_ba(U: float, J: float, Up: float | None = None, kanamori: bool = True):
    """Transform on-site Kanamori interaction from site basis (Ax, Az, Bx, Bz)
    to BA basis (0:x+, 1:z+, 2:x-, 3:z-).

    Returns list of (coeff, (a, sa), (b, sb), (c, sc), (d, sd)) representing
      coeff * c_{a,sa}† c_{b,sb}† c_{c,sc} c_{d,sd}
    (normal ordered). Verified numerically against direct site-basis matrix to 1e-14.
    """
    if Up is None:
        Up = U - 2.0 * J
    Jsf = J if kanamori else 0.0
    Jph = J if kanamori else 0.0
    # Site-basis terms: list of (coeff, (p, sp), (q, sq), (r, sr), (s, ss))
    # Site indices: 0=Ax, 1=Az, 2=Bx, 3=Bz. Spin: 0=up, 1=dn.
    site_terms = []
    for base in (0, 2):  # site A, site B
        x, z = base, base + 1
        # U n_{m↑} n_{m↓} = U c†_{m↑} c†_{m↓} c_{m↓} c_{m↑}
        for m in (x, z):
            site_terms.append((U, (m, 0), (m, 1), (m, 1), (m, 0)))
        # U' (n_{x↑} n_{z↓} + n_{z↑} n_{x↓})
        site_terms.append((Up, (x, 0), (z, 1), (z, 1), (x, 0)))
        site_terms.append((Up, (z, 0), (x, 1), (x, 1), (z, 0)))
        # (U' - J) (n_{x↑} n_{z↑} + n_{x↓} n_{z↓})
        for sp_ in (0, 1):
            site_terms.append((Up - J, (x, sp_), (z, sp_), (z, sp_), (x, sp_)))
        # -J_sf (c†_{x↑} c_{x↓} c†_{z↓} c_{z↑} + h.c.)
        # Normal order: c†_{x↑} c_{x↓} c†_{z↓} c_{z↑} = - c†_{x↑} c†_{z↓} c_{x↓} c_{z↑} = + c†_{x↑} c†_{z↓} c_{z↑} c_{x↓}
        # Double-check on |x↓, z↑> = c†_{x↓} c†_{z↑} |0>:
        #   (-J) c†_{x↑} c_{x↓} c†_{z↓} c_{z↑} c†_{x↓} c†_{z↑}|0>
        #   = (-J) c†_{x↑} c_{x↓} c†_{z↓} (-c†_{x↓})|0>
        #   = (+J) c†_{x↑} c_{x↓} c†_{x↓} c†_{z↓}|0> = +J c†_{x↑} c†_{z↓}|0> = +J |x↑, z↓>.
        # Check normal-ordered (+1)*c†_{x↑} c†_{z↓} c_{z↑} c_{x↓} |x↓, z↑>:
        #   c_{x↓} c†_{x↓} c†_{z↑}|0> = c†_{z↑}|0>; c_{z↑} c†_{z↑}|0> = |0> => +1 |x↑, z↓>.
        # Check coeff is (-J) * (+1)?? Wait! Let's check:
        #   S_x^+ S_z^- = c†_{x↑} c_{x↓} c†_{z↓} c_{z↑} = - c†_{x↑} c†_{z↓} c_{x↓} c_{z↑} = + c†_{x↑} c†_{z↓} c_{z↑} c_{x↓}.
        #   Wait: on |x↓, z↑>: S_x^+ S_z^- |x↓, z↑> = |x↑, z↓>, so -J S_x^+ S_z^- gives -J |x↑, z↓>!
        #   Let's re-check the sign: c_{z↑} c†_{x↓} c†_{z↑}|0> = -c†_{x↓}|0>;
        #   c†_{z↓} (-c†_{x↓})|0> = +c†_{x↓} c†_{z↓}|0>;
        #   c_{x↓} (+c†_{x↓} c†_{z↓})|0> = +c†_{z↓}|0>;
        #   c†_{x↑} c†_{z↓}|0> = +|x↑, z↓>. So c†_{x↑} c_{x↓} c†_{z↓} c_{z↑} |x↓, z↑> = +|x↑, z↓>,
        #   and c†_{x↑} c†_{z↓} c_{z↑} c_{x↓} |x↓, z↑> = +|x↑, z↓>!
        #   And in H_int = -J (S_x^+ S_z^- + S_x^- S_z^+), the coefficient is -J!
        #   Double-check triplet energy: |T0> = (|x↑, z↓> + |x↓, z↑>)/sqrt(2) must have energy U' - J!
        #   <T0| H_int |T0> = U' - J => yes, coeff is -J!
        if Jsf != 0.0:
            site_terms.append((-Jsf, (x, 0), (z, 1), (z, 0), (x, 1)))
            site_terms.append((-Jsf, (z, 0), (x, 1), (x, 0), (z, 1)))
        # +J_ph (c†_{x↑} c†_{x↓} c_{z↓} c_{z↑} + h.c.)
        if Jph != 0.0:
            site_terms.append((Jph, (x, 0), (x, 1), (z, 1), (z, 0)))
            site_terms.append((Jph, (z, 0), (z, 1), (x, 1), (x, 0)))

    # Transformation matrix: d_{site} = sum_{ba} W[site, ba] d_{ba}
    # site: 0=Ax, 1=Az, 2=Bx, 3=Bz; ba: 0=x+, 1=z+, 2=x-, 3=z-
    s2 = 1.0 / np.sqrt(2.0)
    W = np.array(
        [
            [s2, 0.0, s2, 0.0],
            [0.0, s2, 0.0, s2],
            [s2, 0.0, -s2, 0.0],
            [0.0, s2, 0.0, -s2],
        ],
        dtype=np.float64,
    )
    # Accumulate coefficients in BA basis using canonical ordering (sp, a) < (sq, b) and (sr, c) < (ss, d)
    # so spin-up (0) always precedes spin-down (1) in mixed-spin terms!
    agg: dict[tuple, float] = {}
    for coeff, (p, sp_), (q, sq), (r, sr), (s, ss) in site_terms:
        for a in range(4):
            wa = W[p, a]
            if wa == 0.0:
                continue
            for b in range(4):
                wb = W[q, b]
                if wb == 0.0:
                    continue
                if (a, sp_) == (b, sq):
                    continue
                for c in range(4):
                    wc = W[r, c]
                    if wc == 0.0:
                        continue
                    for d in range(4):
                        wd = W[s, d]
                        if wd == 0.0:
                            continue
                        if (c, sr) == (d, ss):
                            continue
                        val = coeff * wa * wb * wc * wd
                        k1 = (a, sp_)
                        k2 = (b, sq)
                        k3 = (c, sr)
                        k4 = (d, ss)
                        sgn = 1.0
                        if (k1[1], k1[0]) > (k2[1], k2[0]):
                            k1, k2 = k2, k1
                            sgn = -sgn
                        if (k3[1], k3[0]) > (k4[1], k4[0]):
                            k3, k4 = k4, k3
                            sgn = -sgn
                        key = (k1, k2, k3, k4)
                        agg[key] = agg.get(key, 0.0) + sgn * val
    terms = [(v, k[0], k[1], k[2], k[3]) for k, v in agg.items() if abs(v) > 1e-13]
    return terms


def _canon_terms(raw_terms):
    agg: dict[tuple, float] = {}
    for coeff, k1, k2, k3, k4 in raw_terms:
        if k1 == k2 or k3 == k4:
            continue
        sgn = 1.0
        if (k1[1], k1[0]) > (k2[1], k2[0]):
            k1, k2 = k2, k1
            sgn = -sgn
        if (k3[1], k3[0]) > (k4[1], k4[0]):
            k3, k4 = k4, k3
            sgn = -sgn
        key = (k1, k2, k3, k4)
        agg[key] = agg.get(key, 0.0) + sgn * coeff
    return [(v, k[0], k[1], k[2], k[3]) for k, v in agg.items() if abs(v) > 1e-13]


def _popcount_parity(states: np.ndarray, odd_mask: int) -> np.ndarray:
    x = states & odd_mask
    p = np.zeros(len(states), dtype=np.int8)
    for bit in range(20):
        if (odd_mask >> bit) & 1:
            p ^= ((x >> bit) & 1).astype(np.int8)
    return p


class SectorBasis:
    """Fock basis for fixed (N_up, N_dn, P) with M orbitals per spin."""

    def __init__(self, M: int, n_up: int, n_dn: int, parity: int | None, odd_mask: int):
        self.M = M
        self.n_up = n_up
        self.n_dn = n_dn
        self.parity = parity
        self.odd_mask = odd_mask

        up_all = np.array([sum(1 << b for b in c) for c in combinations(range(M), n_up)], dtype=np.int32)
        dn_all = np.array([sum(1 << b for b in c) for c in combinations(range(M), n_dn)], dtype=np.int32)
        up_p = _popcount_parity(up_all, odd_mask)
        dn_p = _popcount_parity(dn_all, odd_mask)

        self.up_even = up_all[up_p == 0]
        self.up_odd = up_all[up_p == 1]
        self.dn_even = dn_all[dn_p == 0]
        self.dn_odd = dn_all[dn_p == 1]

        # Build lookup tables for fast integer -> index mapping
        self.up_all = up_all
        self.dn_all = dn_all
        max_state = 1 << M
        self.max_state = max_state

        # Subblocks: (pu, pd) pairs with (pu ^ pd) == parity (or all if parity is None)
        self.blocks = []  # list of (pu, pd, u_arr, d_arr, offset)
        offset = 0
        for pu, u_arr in ((0, self.up_even), (1, self.up_odd)):
            for pd, d_arr in ((0, self.dn_even), (1, self.dn_odd)):
                if parity is not None and (pu ^ pd) != parity:
                    continue
                if len(u_arr) > 0 and len(d_arr) > 0:
                    self.blocks.append((pu, pd, u_arr, d_arr, offset))
                    offset += len(u_arr) * len(d_arr)
        self.dim = offset

        # Map (up_state, dn_state) -> global idx via packed lookup tables per block
        # Actually map up_state -> (pu, local_u_idx) and dn_state -> (pd, local_d_idx)
        self.up_map_p = np.full(max_state, -1, dtype=np.int8)
        self.up_map_i = np.full(max_state, -1, dtype=np.int32)
        self.up_map_p[self.up_even] = 0
        self.up_map_i[self.up_even] = np.arange(len(self.up_even), dtype=np.int32)
        self.up_map_p[self.up_odd] = 1
        self.up_map_i[self.up_odd] = np.arange(len(self.up_odd), dtype=np.int32)

        self.dn_map_p = np.full(max_state, -1, dtype=np.int8)
        self.dn_map_i = np.full(max_state, -1, dtype=np.int32)
        self.dn_map_p[self.dn_even] = 0
        self.dn_map_i[self.dn_even] = np.arange(len(self.dn_even), dtype=np.int32)
        self.dn_map_p[self.dn_odd] = 1
        self.dn_map_i[self.dn_odd] = np.arange(len(self.dn_odd), dtype=np.int32)

        self.block_offset = {}
        self.block_nd = {}
        for pu, pd, u_arr, d_arr, off in self.blocks:
            self.block_offset[(pu, pd)] = off
            self.block_nd[(pu, pd)] = len(d_arr)

    def _apply_one_spin_op(self, states: np.ndarray, a: int, c: int):
        """Apply c_a† c_c to an array of single-spin bitstrings.
        Returns mask (valid), new_states, signs (+1/-1).
        """
        if a == c:
            valid = ((states >> c) & 1) == 1
            return valid, states[valid], np.ones(int(valid.sum()), dtype=np.float64)
        valid = (((states >> c) & 1) == 1) & (((states >> a) & 1) == 0)
        st = states[valid]
        if len(st) == 0:
            return valid, st, np.empty(0, dtype=np.float64)
        lo, hi = (a, c) if a < c else (c, a)
        between_mask = ((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1)
        x = st & between_mask
        cnt = np.zeros(len(st), dtype=np.int8)
        for b in range(lo + 1, hi):
            cnt ^= ((x >> b) & 1).astype(np.int8)
        sgn = np.where(cnt == 0, 1.0, -1.0)
        new_st = st ^ (1 << c) ^ (1 << a)
        return valid, new_st, sgn

    def _apply_pair_same_spin(self, states: np.ndarray, a: int, b: int, c: int, d: int):
        """Apply c_a† c_b† c_c c_d (a < b, c < d) to single-spin bitstrings."""
        # First apply c_d, then c_c, then c_b†, then c_a†
        valid = (((states >> d) & 1) == 1) & (((states >> c) & 1) == 1)
        st0 = states[valid]
        if len(st0) == 0:
            return valid, st0, np.empty(0, dtype=np.float64)
        # sign for removing d then c
        sgn = np.ones(len(st0), dtype=np.float64)
        # bits strictly below d
        m_d = (1 << d) - 1
        x = st0 & m_d
        p = np.zeros(len(st0), dtype=np.int8)
        for bit in range(d):
            p ^= ((x >> bit) & 1).astype(np.int8)
        sgn *= np.where(p == 0, 1.0, -1.0)
        st1 = st0 ^ (1 << d)
        # bits strictly below c
        m_c = (1 << c) - 1
        x = st1 & m_c
        p[:] = 0
        for bit in range(c):
            p ^= ((x >> bit) & 1).astype(np.int8)
        sgn *= np.where(p == 0, 1.0, -1.0)
        st2 = st1 ^ (1 << c)
        # now require a and b empty in st2
        v2 = (((st2 >> b) & 1) == 0) & (((st2 >> a) & 1) == 0)
        if not np.all(v2):
            idx_v = np.nonzero(valid)[0][v2]
            valid = np.zeros(len(states), dtype=bool)
            valid[idx_v] = True
            st2 = st2[v2]
            sgn = sgn[v2]
            if len(st2) == 0:
                return valid, st2, np.empty(0, dtype=np.float64)
        p2 = np.zeros(len(st2), dtype=np.int8)
        x = st2 & ((1 << b) - 1)
        for bit in range(b):
            p2 ^= ((x >> bit) & 1).astype(np.int8)
        sgn *= np.where(p2 == 0, 1.0, -1.0)
        st3 = st2 ^ (1 << b)
        p2[:] = 0
        x = st3 & ((1 << a) - 1)
        for bit in range(a):
            p2 ^= ((x >> bit) & 1).astype(np.int8)
        sgn *= np.where(p2 == 0, 1.0, -1.0)
        st4 = st3 ^ (1 << a)
        return valid, st4, sgn

    def build_onebody_csr(self, h_mat: np.ndarray) -> sp.csr_matrix:
        """Build sparse H_1 = sum_{a,c,σ} h_mat[a,c] c_{aσ}† c_{cσ} (real or complex)."""
        is_c = np.iscomplexobj(h_mat)
        dtype = np.complex128 if is_c else np.float64
        M = self.M
        diag = np.zeros(self.dim, dtype=dtype)
        # Diagonal terms first
        for pu, pd, u_arr, d_arr, off in self.blocks:
            eu = np.zeros(len(u_arr), dtype=dtype)
            ed = np.zeros(len(d_arr), dtype=dtype)
            for a in range(M):
                if abs(h_mat[a, a]) > 1e-15:
                    eu += h_mat[a, a] * ((u_arr >> a) & 1)
                    ed += h_mat[a, a] * ((d_arr >> a) & 1)
            diag[off : off + len(u_arr) * len(d_arr)] = (eu[:, None] + ed[None, :]).ravel()

        rows, cols, vals = [np.arange(self.dim, dtype=np.int32)], [np.arange(self.dim, dtype=np.int32)], [diag]
        # Off-diagonal terms (must conserve parity since h_mat only couples same-parity orbitals)
        for a in range(M):
            for c in range(M):
                if a == c or abs(h_mat[a, c]) < 1e-15:
                    continue
                hc = h_mat[a, c]
                for pu, pd, u_arr, d_arr, off in self.blocks:
                    nu, nd = len(u_arr), len(d_arr)
                    # spin-up hop
                    vu, new_u, sg_u = self._apply_one_spin_op(u_arr, a, c)
                    if len(new_u) > 0:
                        npu = int(self.up_map_p[new_u[0]])
                        if (npu, pd) in self.block_offset:
                            ui_old = np.nonzero(vu)[0].astype(np.int32)
                            ui_new = self.up_map_i[new_u]
                            off_new = self.block_offset[(npu, pd)]
                            nd_new = self.block_nd[(npu, pd)]
                            assert nd_new == nd
                            di = np.arange(nd, dtype=np.int32)
                            cc = (off + ui_old[:, None] * nd + di[None, :]).ravel()
                            rr = (off_new + ui_new[:, None] * nd + di[None, :]).ravel()
                            vv = np.repeat(hc * sg_u, nd)
                            rows.append(rr); cols.append(cc); vals.append(vv)
                    # spin-dn hop
                    vd, new_d, sg_d = self._apply_one_spin_op(d_arr, a, c)
                    if len(new_d) > 0:
                        npd = int(self.dn_map_p[new_d[0]])
                        if (pu, npd) in self.block_offset:
                            di_old = np.nonzero(vd)[0].astype(np.int32)
                            di_new = self.dn_map_i[new_d]
                            off_new = self.block_offset[(pu, npd)]
                            nd_new = self.block_nd[(pu, npd)]
                            ui = np.arange(nu, dtype=np.int32)
                            cc = (off + ui[:, None] * nd + di_old[None, :]).ravel()
                            rr = (off_new + ui[:, None] * nd_new + di_new[None, :]).ravel()
                            vv = np.tile(hc * sg_d, nu)
                            rows.append(rr); cols.append(cc); vals.append(vv)

        R = np.concatenate(rows)
        C = np.concatenate(cols)
        V = np.concatenate(vals)
        return sp.csr_matrix((V, (R, C)), shape=(self.dim, self.dim))

    def build_interaction_csr(self, terms) -> sp.csr_matrix:
        """Build sparse H_int from build_kanamori_terms_ba()."""
        diag = np.zeros(self.dim, dtype=np.float64)
        rows, cols, vals = [], [], []
        # Note: in canonical order (a,sa) < (b,sb) and (c,sc) < (d,sd), spin=0 (up) < spin=1 (dn)
        for coeff, (a, sa), (b, sb), (c, sc), (d, sd) in terms:
            if sa == sb == sc == sd:
                # Same spin term: c_a† c_b† c_c c_d (a < b, c < d)
                is_diag = (a == c and b == d)
                for pu, pd, u_arr, d_arr, off in self.blocks:
                    nu, nd = len(u_arr), len(d_arr)
                    if is_diag:
                        # Canonical order has a < b and c=a < d=b, so c_a† c_b† c_a c_b = - n_a n_b!
                        arr = u_arr if sa == 0 else d_arr
                        hit = (((arr >> a) & 1) & ((arr >> b) & 1)).astype(np.float64)
                        if sa == 0:
                            diag[off : off + nu * nd] -= np.repeat(coeff * hit, nd)
                        else:
                            diag[off : off + nu * nd] -= np.tile(coeff * hit, nu)
                    else:
                        if sa == 0:
                            vu, new_u, sg_u = self._apply_pair_same_spin(u_arr, a, b, c, d)
                            if len(new_u) > 0:
                                npu = int(self.up_map_p[new_u[0]])
                                if (npu, pd) in self.block_offset:
                                    ui_old = np.nonzero(vu)[0].astype(np.int32)
                                    ui_new = self.up_map_i[new_u]
                                    off_new = self.block_offset[(npu, pd)]
                                    di = np.arange(nd, dtype=np.int32)
                                    cc = (off + ui_old[:, None] * nd + di[None, :]).ravel()
                                    rr = (off_new + ui_new[:, None] * nd + di[None, :]).ravel()
                                    vv = np.repeat(coeff * sg_u, nd)
                                    rows.append(rr); cols.append(cc); vals.append(vv)
                        else:
                            vd, new_d, sg_d = self._apply_pair_same_spin(d_arr, a, b, c, d)
                            if len(new_d) > 0:
                                npd = int(self.dn_map_p[new_d[0]])
                                if (pu, npd) in self.block_offset:
                                    di_old = np.nonzero(vd)[0].astype(np.int32)
                                    di_new = self.dn_map_i[new_d]
                                    off_new = self.block_offset[(pu, npd)]
                                    nd_new = self.block_nd[(pu, npd)]
                                    ui = np.arange(nu, dtype=np.int32)
                                    cc = (off + ui[:, None] * nd + di_old[None, :]).ravel()
                                    rr = (off_new + ui[:, None] * nd_new + di_new[None, :]).ravel()
                                    vv = np.tile(coeff * sg_d, nu)
                                    rows.append(rr); cols.append(cc); vals.append(vv)
            else:
                # Mixed spin: canonical ordering gives sa=0 (up), sb=1 (dn), sc=0 (up), sd=1 (dn)!
                # Wait: c_{a↑}† c_{b↓}† c_{c↑} c_{d↓} = - (c_{a↑}† c_{c↑}) (c_{b↓}† c_{d↓})!
                # Check: moving c_{c↑} past c_{b↓}† gives a MINUS sign!
                # Verify on |c↑, d↓> = c_{c↑}† c_{d↓}† |0>:
                #   c_{a↑}† c_{b↓}† c_{c↑} c_{d↓} c_{c↑}† c_{d↓}†|0>
                #   = c_{a↑}† c_{b↓}† c_{c↑} (-c_{c↑}†)|0> = - c_{a↑}† c_{b↓}† |0> = - |a↑, b↓>!
                # Check -(c_{a↑}† c_{c↑})(c_{b↓}† c_{d↓}) |c↑, d↓> = - |a↑, b↓>! EXACT!
                assert sa == 0 and sb == 1 and sc == 0 and sd == 1
                eff = -coeff
                is_diag = (a == c and b == d)
                for pu, pd, u_arr, d_arr, off in self.blocks:
                    nu, nd = len(u_arr), len(d_arr)
                    if is_diag:
                        hu = ((u_arr >> a) & 1).astype(np.float64)
                        hd = ((d_arr >> b) & 1).astype(np.float64)
                        diag[off : off + nu * nd] += (eff * hu[:, None] * hd[None, :]).ravel()
                    else:
                        vu, new_u, sg_u = self._apply_one_spin_op(u_arr, a, c)
                        if len(new_u) == 0:
                            continue
                        vd, new_d, sg_d = self._apply_one_spin_op(d_arr, b, d)
                        if len(new_d) == 0:
                            continue
                        npu = int(self.up_map_p[new_u[0]])
                        npd = int(self.dn_map_p[new_d[0]])
                        if (npu, npd) not in self.block_offset:
                            continue
                        # Note: if a and c have different parity, npu = pu ^ 1; check all match
                        off_new = self.block_offset[(npu, npd)]
                        nd_new = self.block_nd[(npu, npd)]
                        ui_old = np.nonzero(vu)[0].astype(np.int32)
                        di_old = np.nonzero(vd)[0].astype(np.int32)
                        ui_new = self.up_map_i[new_u]
                        di_new = self.dn_map_i[new_d]
                        cc = (off + ui_old[:, None] * nd + di_old[None, :]).ravel()
                        rr = (off_new + ui_new[:, None] * nd_new + di_new[None, :]).ravel()
                        vv = (eff * sg_u[:, None] * sg_d[None, :]).ravel()
                        rows.append(rr); cols.append(cc); vals.append(vv)

        rows.append(np.arange(self.dim, dtype=np.int32))
        cols.append(np.arange(self.dim, dtype=np.int32))
        vals.append(diag)
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(self.dim, self.dim))

    def apply_cdag_up(self, target_basis: "SectorBasis", orb: int, vec: np.ndarray) -> np.ndarray:
        """Compute c_{orb, ↑}† |vec> mapping self (n_up) -> target_basis (n_up+1)."""
        out = np.zeros(target_basis.dim, dtype=vec.dtype)
        for pu, pd, u_arr, d_arr, off in self.blocks:
            nu, nd = len(u_arr), len(d_arr)
            valid = ((u_arr >> orb) & 1) == 0
            if not np.any(valid):
                continue
            st = u_arr[valid]
            p = np.zeros(len(st), dtype=np.int8)
            x = st & ((1 << orb) - 1)
            for bit in range(orb):
                p ^= ((x >> bit) & 1).astype(np.int8)
            sg = np.where(p == 0, 1.0, -1.0)
            new_u = st ^ (1 << orb)
            npu = int(target_basis.up_map_p[new_u[0]])
            if (npu, pd) not in target_basis.block_offset:
                continue
            off_new = target_basis.block_offset[(npu, pd)]
            nd_new = target_basis.block_nd[(npu, pd)]
            assert nd_new == nd
            ui_old = np.nonzero(valid)[0]
            ui_new = target_basis.up_map_i[new_u]
            v_mat = vec[off : off + nu * nd].reshape(nu, nd)
            o_mat = out[off_new : off_new + len(target_basis.up_even if npu == 0 else target_basis.up_odd) * nd].reshape(-1, nd)
            o_mat[ui_new, :] += sg[:, None] * v_mat[ui_old, :]
        return out

    def apply_c_up(self, target_basis: "SectorBasis", orb: int, vec: np.ndarray) -> np.ndarray:
        """Compute c_{orb, ↑} |vec> mapping self (n_up) -> target_basis (n_up-1)."""
        out = np.zeros(target_basis.dim, dtype=vec.dtype)
        for pu, pd, u_arr, d_arr, off in self.blocks:
            nu, nd = len(u_arr), len(d_arr)
            valid = ((u_arr >> orb) & 1) == 1
            if not np.any(valid):
                continue
            st = u_arr[valid]
            p = np.zeros(len(st), dtype=np.int8)
            x = st & ((1 << orb) - 1)
            for bit in range(orb):
                p ^= ((x >> bit) & 1).astype(np.int8)
            sg = np.where(p == 0, 1.0, -1.0)
            new_u = st ^ (1 << orb)
            npu = int(target_basis.up_map_p[new_u[0]])
            if (npu, pd) not in target_basis.block_offset:
                continue
            off_new = target_basis.block_offset[(npu, pd)]
            nd_new = target_basis.block_nd[(npu, pd)]
            assert nd_new == nd
            ui_old = np.nonzero(valid)[0]
            ui_new = target_basis.up_map_i[new_u]
            v_mat = vec[off : off + nu * nd].reshape(nu, nd)
            o_mat = out[off_new : off_new + len(target_basis.up_even if npu == 0 else target_basis.up_odd) * nd].reshape(-1, nd)
            o_mat[ui_new, :] += sg[:, None] * v_mat[ui_old, :]
        return out

    def onebody_rdm_up(self, vec: np.ndarray, orbs: list[int] | None = None) -> np.ndarray:
        """Compute <vec| c_{a↑}† c_{b↑} |vec> for diagonal/same-parity pairs (a, b) in orbs."""
        if orbs is None:
            orbs = list(range(self.M))
        no = len(orbs)
        rdm = np.zeros((no, no), dtype=np.complex128 if np.iscomplexobj(vec) else np.float64)
        for ia, a in enumerate(orbs):
            for ib, b in enumerate(orbs):
                val = 0.0
                if a == b:
                    for pu, pd, u_arr, d_arr, off in self.blocks:
                        nu, nd = len(u_arr), len(d_arr)
                        hit = ((u_arr >> a) & 1).astype(np.float64)
                        v_mat = vec[off : off + nu * nd].reshape(nu, nd)
                        val += np.sum(hit[:, None] * (np.abs(v_mat) ** 2))
                else:
                    for pu, pd, u_arr, d_arr, off in self.blocks:
                        nu, nd = len(u_arr), len(d_arr)
                        vu, new_u, sg_u = self._apply_one_spin_op(u_arr, a, b)
                        if len(new_u) == 0:
                            continue
                        npu = int(self.up_map_p[new_u[0]])
                        if (npu, pd) not in self.block_offset:
                            continue
                        off_new = self.block_offset[(npu, pd)]
                        ui_old = np.nonzero(vu)[0]
                        ui_new = self.up_map_i[new_u]
                        v_mat = vec[off : off + nu * nd].reshape(nu, nd)
                        o_mat = vec[off_new : off_new + len(self.up_even if npu == 0 else self.up_odd) * nd].reshape(-1, nd)
                        val += np.sum(sg_u[:, None] * np.conj(o_mat[ui_new, :]) * v_mat[ui_old, :])
                rdm[ia, ib] = val
        return rdm


def lanczos_green_matsubara(H: sp.csr_matrix, v0: np.ndarray, E0: float, sign: int, iwn: np.ndarray, max_iter: int = 120, tol: float = 1e-12):
    """Continued fraction Lanczos representation of <v0| (iwn - sign*(H - E0))^{-1} |v0>.

    For particle addition (v0 = c†|ψ0>): sign = +1, gives <ψ0| c (iwn - (H-E0))^{-1} c† |ψ0>.
    For hole addition (v0 = c|ψ0>):      sign = -1, gives <ψ0| c† (iwn + (H-E0))^{-1} c |ψ0>.
    """
    norm2 = float(np.vdot(v0, v0).real)
    if norm2 < 1e-15:
        return np.zeros_like(iwn, dtype=np.complex128)
    n = H.shape[0]
    m_max = min(max_iter, n)
    v_prev = np.zeros(n, dtype=v0.dtype)
    v = v0 / np.sqrt(norm2)
    alphas = []
    betas = []
    for k in range(m_max):
        w = H.dot(v)
        a = float(np.vdot(v, w).real)
        alphas.append(a)
        w = w - a * v - (betas[-1] * v_prev if k > 0 else 0.0)
        b = float(np.linalg.norm(w))
        if b < tol or k == m_max - 1:
            break
        betas.append(b)
        v_prev = v
        v = w / b
    # Evaluate continued fraction from the bottom
    # G(z) = norm2 / (z - a0 - b0^2 / (z - a1 - ...)) where z = iwn + sign*E0 if sign=+1
    # Wait: (iwn - sign*(H - E0))^{-1} = sign * (sign*iwn + E0 - H)^{-1}
    z = sign * iwn + E0
    cf = np.zeros_like(iwn, dtype=np.complex128)
    for k in range(len(alphas) - 1, -1, -1):
        denom = z - alphas[k] - (betas[k] ** 2 * cf if k < len(betas) else 0.0)
        cf = 1.0 / denom
    return sign * norm2 * cf


def verify_ba_kanamori():
    """Exact verification: site-basis vs BA-basis isolated dimer eigenvalues (to 1e-13)."""
    U, J = 3.7, 0.6
    Up = U - 2.0 * J
    terms_ba = build_kanamori_terms_ba(U, J, Up, kanamori=True)
    # Build site-basis terms directly
    site_terms = []
    for base in (0, 2):
        x, z = base, base + 1
        for m in (x, z):
            site_terms.append((U, (m, 0), (m, 1), (m, 1), (m, 0)))
        site_terms.append((Up, (x, 0), (z, 1), (z, 1), (x, 0)))
        site_terms.append((Up, (z, 0), (x, 1), (x, 1), (z, 0)))
        for sp_ in (0, 1):
            site_terms.append((Up - J, (x, sp_), (z, sp_), (z, sp_), (x, sp_)))
        site_terms.append((-J, (x, 0), (z, 1), (z, 0), (x, 1)))
        site_terms.append((-J, (z, 0), (x, 1), (x, 0), (z, 1)))
        site_terms.append((J, (x, 0), (x, 1), (z, 1), (z, 0)))
        site_terms.append((J, (z, 0), (z, 1), (x, 1), (x, 0)))
    site_terms = _canon_terms(site_terms)
    # Check several sectors including (2,1), (2,2), (1,1), (3,1)
    tpz, ex, ez = -0.635, 0.776, 0.409
    h_site = np.array([[ex, 0, 0.005, 0], [0, ez, 0, tpz], [0.005, 0, ex, 0], [0, tpz, 0, ez]])
    h_ba = np.diag([ex + 0.005, ez + tpz, ex - 0.005, ez - tpz])
    odd_mask_ba = (1 << 2) | (1 << 3)
    max_err = 0.0
    for nu, nd in [(1, 1), (2, 1), (2, 2), (3, 1), (3, 2)]:
        bs = SectorBasis(4, nu, nd, parity=None, odd_mask=0)
        Hs = (bs.build_onebody_csr(h_site) + bs.build_interaction_csr(site_terms)).toarray()
        es = np.linalg.eigvalsh(Hs)
        eb = []
        for p in (0, 1):
            bb = SectorBasis(4, nu, nd, parity=p, odd_mask=odd_mask_ba)
            Hb = (bb.build_onebody_csr(h_ba) + bb.build_interaction_csr(terms_ba)).toarray()
            eb.append(np.linalg.eigvalsh(Hb))
        eb = np.sort(np.concatenate(eb))
        err = float(np.max(np.abs(es - eb)))
        max_err = max(max_err, err)
        print(f"  Sector ({nu},{nd}) dim={bs.dim}: max|E_site - E_BA| = {err:.3e}")
    assert max_err < 1e-12, f"Mismatch: {max_err}"
    # Also check single-atom (tpz=0) exact atomic multiplets at N=2 (d^8 / 2 e_g electrons):
    # S=1 triplet: U' - J = U - 3J; S=0 singlet (x^2-z^2): U - J; S=0 singlet (xz): U' + J = U - J; S=0 singlet (x^2+z^2): U + J!
    bs1 = SectorBasis(4, 1, 1, parity=None, odd_mask=0)
    h_atom = np.zeros((4, 4))
    # Put 2 electrons on site A only: check isolated 2-orbital energies!
    terms_A = [t for t in site_terms if all(x[0] < 2 for x in t[1:])]
    # restrict to 2-orbital site A
    bA = SectorBasis(2, 1, 1, parity=None, odd_mask=0)
    HA = bA.build_interaction_csr(terms_A).toarray()
    eA = np.sort(np.linalg.eigvalsh(HA))
    expected = np.sort([Up - J, Up + J, U - J, U + J])
    print("  Single-site N=2 (1,1) Kanamori exact:", np.round(eA, 6), "expected:", np.round(expected, 6))
    assert np.max(np.abs(eA - expected)) < 1e-12
    print("  Kanamori BA transformation & signs VERIFIED!")


if __name__ == "__main__":
    verify_ba_kanamori()
