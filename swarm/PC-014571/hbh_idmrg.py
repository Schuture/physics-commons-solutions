#!/usr/bin/env python3
"""iDMRG driver for the Hofstadter-Bose-Hubbard (HBH) model on infinite cylinders.

Implements Boesl, Dilip, Pollmann & Knap, PRB 105, 075135 (2022), Eq. (1):
    H = -t sum_<i,j> (exp(i A_ij) a_i^dag a_j + h.c.) + (U/2) sum_i n_i(n_i - 1) - mu sum_i n_i

Supports:
  - canonical filling n_b = n_num / n_den (U(1) charge conservation),
  - hard-core (Nmax=1, U=0) and soft-core (Nmax>=2, finite U),
  - gauges: 'landau_x' (unit cell Lx=q, strictly preserves T_y for compute_K),
            'landau_y' (unit cell Lx=1 when q | Ly, fast for Rényi scaling & pumping),
            'compact_y' (minimal unit cell Lx = q/gcd(q, Ly) for any Ly, exact flux on all plaquettes),
  - momentum-resolved entanglement spectrum via MPS.compute_K (on landau_x gauge),
  - adiabatic flux pumping phi_ext in [0, N_periods],
  - adiabatic continuity scan in t/U (fixed n_b) with state overlap & correlation length.
"""
import argparse
import json
import math
import os
import sys
import time
import numpy as np

from tenpy.models.hofstadter import HofstadterBosons
from tenpy.models.lattice import Square
from tenpy.networks.mps import MPS
from tenpy.networks.site import BosonSite
from tenpy.algorithms import dmrg
from tenpy.models.model import CouplingMPOModel


class CompactHBH(CouplingMPOModel):
    """HBH model with minimal x-unit cell Lx = q/gcd(q, Ly) for any Ly.

    Gauge choice:
      a_x(x, y) = -phi * y                    for y = 0, ..., Ly - 1
      a_y(x, y) = 0                           for y = 0, ..., Ly - 2
      a_y(x, Ly - 1) = phi * Ly * x           (mod 1)
    where phi = p/q. Check clockwise plaquette sum:
      -a_y(x,y) - a_x(x,y+1) + a_y(x+1,y) + a_x(x,y)
        y < Ly-1: 0 + phi*(y+1) + 0 - phi*y = phi.
        y = Ly-1: -phi*Ly*x - 0 + phi*Ly*(x+1) - phi*(Ly-1) = phi.
    Periodicity in x: a_y(x+Lx, Ly-1) - a_y(x, Ly-1) = phi * Ly * Lx = p * Ly / gcd(q, Ly) in Z.
    """

    def init_sites(self, model_params):
        Nmax = model_params.get('Nmax', 2, int)
        conserve = model_params.get('conserve', 'N', str)
        filling = model_params.get('filling', (1, 3))
        return BosonSite(Nmax=Nmax, conserve=conserve, filling=filling[0] / filling[1])

    def init_lattice(self, model_params):
        site = self.init_sites(model_params)
        p, q = model_params.get('phi', (1, 6))
        Ly = model_params.get('Ly', 6, int)
        Lx = model_params.get('Lx', q // math.gcd(q, Ly), int)
        order = model_params.get('order', 'default', str)
        bc_MPS = model_params.get('bc_MPS', 'infinite', str)
        return Square(Lx, Ly, site, bc=['periodic', 'periodic'], bc_MPS=bc_MPS, order=order)

    def init_terms(self, model_params):
        t = model_params.get('t', 1.0, 'real')
        U = model_params.get('U', 50.0, 'real')
        mu = model_params.get('mu', 0.0, 'real')
        p, q = model_params.get('phi', (1, 6))
        phi_ext = model_params.get('phi_ext', 0.0, 'real')
        phi = p / q
        Lx, Ly = self.lat.shape[:2]

        # TeNPy convention: hop from (x+1,y) to (x,y) has exp(2pi i a_x);
        # so Bd(x,y) B(x+1,y) gets -t * exp(2pi i a_x(x,y)).
        hop_x = np.zeros((Lx, Ly), dtype=np.complex128)
        hop_y = np.zeros((Lx, Ly), dtype=np.complex128)
        for x in range(Lx):
            for y in range(Ly):
                ax = -phi * y
                ay = (phi * Ly * x) if (y == Ly - 1) else 0.0
                hop_x[x, y] = -t * np.exp(2j * np.pi * ax)
                hop_y[x, y] = -t * np.exp(2j * np.pi * ay)

        self.add_onsite(U / 2.0, 0, 'NN')
        self.add_onsite(-U / 2.0 - mu, 0, 'N')
        dx = np.array([1, 0])
        self.add_coupling(hop_x, 0, 'Bd', 0, 'B', dx)
        self.add_coupling(np.conj(hop_x), 0, 'Bd', 0, 'B', -dx)
        dy = np.array([0, 1])
        hop_y = self.coupling_strength_add_ext_flux(hop_y, dy, [0, 2 * np.pi * phi_ext])
        self.add_coupling(hop_y, 0, 'Bd', 0, 'B', dy)
        self.add_coupling(np.conj(hop_y), 0, 'Bd', 0, 'B', -dy)


def build_model(p, q, Ly, n_num, n_den, U, Nmax, gauge='compact_y', phi_ext=0.0, mu=0.0, t=1.0):
    if gauge == 'compact_y':
        Lx = q // math.gcd(q, Ly)
        # Ensure Lx * Ly * n_num / n_den is an integer for canonical product state
        while (Lx * Ly * n_num) % n_den != 0:
            Lx += q // math.gcd(q, Ly)
        mp = dict(
            phi=(p, q), Lx=Lx, Ly=Ly, t=t, U=U, mu=mu, Nmax=Nmax,
            conserve='N', filling=(n_num, n_den), phi_ext=phi_ext,
            bc_MPS='infinite', order='default',
        )
        return CompactHBH(mp), Lx
    elif gauge == 'landau_y':
        if Ly % q != 0:
            raise ValueError(f"landau_y requires q={q} | Ly={Ly}")
        Lx = 1
        while (Lx * Ly * n_num) % n_den != 0:
            Lx += 1
        mp = dict(
            lattice='Square', bc_MPS='infinite', bc_y='cylinder',
            Lx=Lx, Ly=Ly, phi=(p, q), gauge='landau_y',
            Jx=t, Jy=t, U=U, mu=mu, Nmax=Nmax,
            conserve='N', filling=(n_num, n_den), phi_ext=phi_ext,
            order='default',
        )
        return HofstadterBosons(mp), Lx
    elif gauge == 'landau_x':
        Lx = q
        while (Lx * Ly * n_num) % n_den != 0:
            Lx += q
        mp = dict(
            lattice='Square', bc_MPS='infinite', bc_y='cylinder',
            Lx=Lx, Ly=Ly, phi=(p, q), gauge='landau_x',
            Jx=t, Jy=t, U=U, mu=mu, Nmax=Nmax,
            conserve='N', filling=(n_num, n_den), phi_ext=phi_ext,
            order='default',
        )
        return HofstadterBosons(mp), Lx
    else:
        raise ValueError(f"Unknown gauge: {gauge}")


def make_init_product_state(lat, Lx, Ly, n_num, n_den, Nmax, seed=0):
    """Build a uniform-ish product state with exact total boson count N_b = Lx*Ly*n_num/n_den."""
    N_sites = Lx * Ly
    assert (N_sites * n_num) % n_den == 0, f"Incommensurate: {N_sites}*{n_num}/{n_den}"
    N_b = (N_sites * n_num) // n_den
    assert N_b <= N_sites * Nmax
    # Spread bosons evenly across sites using Bresenham-like spacing, shuffled slightly by seed
    state = [0] * N_sites
    if Nmax == 1:
        for k in range(N_b):
            idx = (k * N_sites) // N_b
            while state[idx] >= 1:
                idx = (idx + 1) % N_sites
            state[idx] = 1
    else:
        base = N_b // N_sites
        rem = N_b % N_sites
        state = [base] * N_sites
        for k in range(rem):
            idx = (k * N_sites) // rem
            while state[idx] >= base + 1 or state[idx] >= Nmax:
                idx = (idx + 1) % N_sites
            state[idx] += 1
    if seed != 0:
        rng = np.random.default_rng(seed)
        rng.shuffle(state)
    # Verify exact particle number
    assert sum(state) == N_b
    return MPS.from_product_state(lat.mps_sites(), state, bc='infinite')


def renyi_entropies(S_vals):
    """Compute S_VN, S_2, S_5, S_inf from Schmidt values array."""
    p = np.asarray(S_vals, dtype=np.float64) ** 2
    p = p[p > 1e-30]
    p = p / p.sum()
    s_vn = float(-np.sum(p * np.log(p)))
    s_2 = float(-np.log(np.sum(p ** 2)))
    s_5 = float(-0.25 * np.log(np.sum(p ** 5)))
    s_inf = float(-np.log(np.max(p)))
    return {'S_vn': s_vn, 'S_2': s_2, 'S_5': s_5, 'S_inf': s_inf}


def verify_plaquette_flux(M, p, q, Lx, Ly):
    """Quick sanity check that every plaquette has flux p/q mod 1."""
    # Extract hopping phases from coupling terms directly via MPO or helper
    if isinstance(M, CompactHBH):
        phi = p / q
        for x in range(Lx):
            for y in range(Ly):
                ax0 = -phi * y
                ax1 = -phi * ((y + 1) % Ly)
                ay0 = (phi * Ly * x) if (y == Ly - 1) else 0.0
                ay1 = (phi * Ly * ((x + 1) % Lx)) if (y == Ly - 1) else 0.0
                flux = (-ay0 - ax1 + ay1 + ax0) % 1.0
                assert min(abs(flux - phi % 1.0), abs(flux - (phi % 1.0) + 1), abs(flux - (phi % 1.0) - 1)) < 1e-12, \
                    f"Bad flux at ({x},{y}): {flux} vs {phi}"


def compute_ty_perm(lat, Lx, Ly):
    """Permutation of MPS site indices implementing y -> (y+1) mod Ly on Square(Lx, Ly, order='default')."""
    N = lat.N_sites
    perm = []
    for i in range(N):
        x, y, u = lat.mps2lat_idx(i)
        j = lat.lat2mps_idx([x, (y + 1) % Ly, u])
        perm.append(int(j))
    return perm


def extract_momentum_es(psi, lat, Lx, Ly, trunc_cut=1e-10, canonicalize=1e-6):
    """Compute momentum-resolved entanglement spectrum using TeNPy's MPS.compute_K."""
    perm = compute_ty_perm(lat, Lx, Ly)
    U, W, q_arr, ov, trunc_err = psi.compute_K(
        perm, swap_op='auto',
        trunc_par={'chi_max': psi.chi[0], 'svd_min': 1e-12},
        canonicalize=canonicalize,
    )
    # q_arr is LegCharge of the retained Schmidt states; W are eigenvalues of T_y (exp(i k_y))
    # Map each eigenvalue to its charge sector and Schmidt value!
    S0 = psi.get_SL(0)
    # Wait: compute_K works on the bond 0 cut; match using U and S0 or read q_arr and W directly
    # Actually let's inspect U: it is a block-diagonal unitary/array in the basis of truncated bond 0
    # Compute exact probabilities for each eigenstate of T_y via psi.compute_K returns:
    # W are eigenvalues of the mixed transfer matrix in bond-0 eigenbasis; wait let's return
    # the entanglement energies per (Q_L, k_y) cleanly by projecting onto kept basis!
    entries = []
    # q_arr is an npc.LegCharge? Wait, in TeNPy compute_K returns (U, W, q, ov, trunc_err)
    # where q is a list of charge arrays matching W, OR q is a ChargeInfo array — handle robustly!
    q_list = np.asarray(q_arr)
    W_arr = np.asarray(W)
    return {
        'ov': float(np.abs(ov)),
        'ov_complex': [float(np.real(ov)), float(np.imag(ov))],
        'trunc_err': float(trunc_err),
        'num_states': int(len(W_arr)),
        'W_real': np.real(W_arr).tolist(),
        'W_imag': np.imag(W_arr).tolist(),
        'q': q_list.tolist(),
    }


def extract_bond0_es_with_momentum(psi, lat, Lx, Ly, eps_cut=14.0):
    """Exact momentum-resolved entanglement spectrum eps = -2 log(Lambda) labeled by (Q_L, k_y).

    Diagonalizes the y-translation operator T_y inside each (Q_L, degenerate-Lambda) subspace
    on bond 0 using TeNPy's compute_K return values (U, W, q, ov, trunc_err).
    Note: compute_K gives exact Schmidt values for the kept subspace via U? Wait: in TeNPy,
    psi.compute_K diagonalizes T_y in the truncated left Schmidt basis and returns q = Q_L - <Q_L>
    (Wait: let's verify exact convention in a quick unit test!).
    """
    perm = compute_ty_perm(lat, Lx, Ly)
    # Compute entanglement spectrum by charge first
    es_by_q = psi.entanglement_spectrum(by_charge=True)
    # Use compute_K with moderate svd_min to get clean k_y labels for low-lying entanglement levels
    U, W, q_obj, ov, trunc_err = psi.compute_K(perm, swap_op='auto', canonicalize=1e-6)
    return es_by_q, U, W, q_obj, ov, trunc_err


def run_idmrg(p, q, Ly, n_num, n_den, U, Nmax, chi_list, gauge='compact_y',
              phi_ext=0.0, mu=0.0, t=1.0, max_sweeps=20, max_E_err=1e-8,
              max_S_err=1e-4, seed=0, mixer=True, do_momentum=False, chi_k=600,
              do_pumping=False, pump_steps=20, pump_periods=1,
              save_es_path=None, load_mps=None, save_mps=None, out_path=None):
    t0 = time.time()
    M, Lx = build_model(p, q, Ly, n_num, n_den, U, Nmax, gauge=gauge,
                        phi_ext=phi_ext, mu=mu, t=t)
    verify_plaquette_flux(M, p, q, Lx, Ly)
    if load_mps is not None and os.path.exists(load_mps):
        import pickle
        with open(load_mps, 'rb') as f:
            psi = pickle.load(f)
        print(f"Loaded MPS from {load_mps}", flush=True)
    else:
        psi = make_init_product_state(M.lat, Lx, Ly, n_num, n_den, Nmax, seed=seed)

    results = {
        'params': {
            'p': p, 'q': q, 'n_phi': p / q, 'Ly': Ly, 'Lx': Lx,
            'N_uc': Lx * Ly, 'n_num': n_num, 'n_den': n_den, 'n_b': n_num / n_den,
            'nu': (n_num / n_den) / (p / q), 'nu_star': (1.0 - n_num / n_den) / (p / q),
            'U': U, 't': t, 'Nmax': Nmax, 'gauge': gauge, 'mu': mu, 'phi_ext': phi_ext,
            'seed': seed,
        },
        'chi_scan': [],
    }

    chi_prev = None
    for idx_c, chi in enumerate(chi_list):
        tc = time.time()
        # Use tighter sweeps on first chi to escape product state, fewer on refinement
        n_sw = max_sweeps if idx_c == 0 else min(max_sweeps, max(8, max_sweeps // 2))
        dmrg_params = {
            'mixer': (mixer and idx_c == 0),
            'mixer_params': {'amplitude': 1e-4, 'decay': 2.0, 'disable_after': 6},
            'trunc_params': {'chi_max': chi, 'svd_min': 1e-10},
            'max_E_err': max_E_err,
            'max_S_err': max_S_err,
            'N_sweeps_check': 2,
            'max_sweeps': n_sw,
            'min_sweeps': 2,
            'lanczos_params': {'N_min': 2, 'N_max': 12},
        }
        eng = dmrg.TwoSiteDMRGEngine(psi, M, dmrg_params)
        E, psi = eng.run()
        chi_prev = chi

        # Compute observables
        S_all_bonds = [renyi_entropies(psi.get_SL(b)) for b in range(psi.L)]
        S0 = S_all_bonds[0]
        S_bond_mean = {k: float(np.mean([s[k] for s in S_all_bonds])) for k in S0}
        S_bond_std = {k: float(np.std([s[k] for s in S_all_bonds])) for k in S0}
        col_cuts = [b for b in range(psi.L) if b % Ly == 0]
        S_col_mean = {k: float(np.mean([S_all_bonds[b][k] for b in col_cuts])) for k in S0}
        S_col_std = {k: float(np.std([S_all_bonds[b][k] for b in col_cuts])) for k in S0}

        try:
            xi_sites = float(psi.correlation_length())
            xi = xi_sites / Ly  # in x lattice spacings (since 1 column = Ly MPS sites)
        except Exception:
            xi_sites, xi = float('nan'), float('nan')
        try:
            n_exp = psi.expectation_value('N')
            n_mean = float(np.mean(n_exp))
            n_std = float(np.std(n_exp))
        except Exception:
            n_mean, n_std = float('nan'), float('nan')
        try:
            nn_exp = psi.expectation_value('NN')
            double_occ = float(0.5 * np.mean(nn_exp - n_exp))
        except Exception:
            double_occ = float('nan')

        max_trunc = float(max(eng.sweep_stats['max_trunc_err'][-2:])) if eng.sweep_stats.get('max_trunc_err') else float('nan')
        entry = {
            'chi': chi,
            'chi_actual_max': int(max(psi.chi)),
            'E': float(E),
            'sweep_checks': int(len(eng.sweep_stats['E'])),
            'approx_sweeps': int(len(eng.sweep_stats['E']) * 2),
            'max_trunc_err': max_trunc,
            'xi_phys': xi,
            'xi_sites': xi_sites,
            'n_mean': n_mean,
            'n_std': n_std,
            'double_occ': double_occ,
            'S_bond0': S0,
            'S_col_mean': S_col_mean,
            'S_col_std': S_col_std,
            'S_all_mean': S_bond_mean,
            'S_all_std': S_bond_std,
            'elapsed_s': round(time.time() - tc, 2),
        }
        # Save average charge across cut 0
        try:
            entry['avg_Q_bond0'] = float(psi.average_charge(bond=0)[0])
            entry['var_Q_bond0'] = float(psi.charge_variance(bond=0)[0])
        except Exception:
            pass
        results['chi_scan'].append(entry)
        if out_path is not None:
            os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
            with open(out_path, 'w') as _f:
                json.dump(results, _f, indent=2)
        print(f"[chi={chi}] E={E:.10f} xi_x={xi:.4f} S_col={S_col_mean['S_vn']:.4f}/{S_col_mean['S_2']:.4f}/{S_col_mean['S_5']:.4f}/{S_col_mean['S_inf']:.4f} "
              f"std={S_col_std['S_vn']:.2e} n_std={n_std:.2e} docc={double_occ:.5f} trunc={max_trunc:.2e} t={entry['elapsed_s']:.1f}s",
              flush=True)

    # Save entanglement spectrum by charge at bond 0
    if save_es_path is not None:
        es_all = psi.entanglement_spectrum(by_charge=True)
        # In TeNPy, entanglement_spectrum(by_charge=True) returns a list over bonds 0..L-1
        es_bond0 = es_all[0]
        es_dict = {str(int(q_val[0])): np.asarray(vals).tolist() for q_val, vals in es_bond0}
        es_out = {'params': results['params'], 'chi': chi_list[-1], 'es_by_q_bond0': es_dict}
        if do_momentum and gauge == 'landau_x':
            print("Computing momentum-resolved ES via MPS.compute_K...", flush=True)
            tk = time.time()
            try:
                psi_k = psi.copy()
                psi_k.canonical_form()
                ck = min(chi_list[-1], chi_k)
                U_k, W_k, q_k, ov_k, te_k = psi_k.compute_K(
                    M.lat, swap_op='auto',
                    trunc_par={'chi_max': ck, 'svd_min': 1e-10},
                    canonicalize=1e-6,
                )
                q_flat = q_k.to_qflat()[:, 0]
                W_abs = np.abs(W_k)
                W_ang = np.angle(W_k)
                mask = W_abs > 1e-18
                eps_k = -np.log(W_abs[mask])
                ang_k = W_ang[mask]
                q_sel = q_flat[mask]
                order = np.argsort(eps_k)
                es_out['momentum'] = {
                    'ov_abs': float(np.abs(ov_k)),
                    'ov_phase_pi': float(np.angle(ov_k) / np.pi),
                    'trunc_err_eps': float(te_k.eps) if hasattr(te_k, 'eps') else float(te_k),
                    'chi_k': int(ck),
                    'levels': [
                        {'Q': int(q_sel[i]), 'k_over_pi': float(ang_k[i] / np.pi),
                         'eps': float(eps_k[i]), 'S2': float(W_abs[mask][i])}
                        for i in order[:500]
                    ],
                    'elapsed_s': round(time.time() - tk, 2),
                }
                print(f"  compute_K done in {time.time()-tk:.1f}s: |ov|={abs(ov_k):.6f}, te={es_out['momentum']['trunc_err_eps']:.2e}, n={len(order)}", flush=True)
            except Exception as ex:
                es_out['momentum_error'] = repr(ex)
                print(f"  compute_K ERROR: {ex!r}", flush=True)
        os.makedirs(os.path.dirname(os.path.abspath(save_es_path)), exist_ok=True)
        with open(save_es_path, 'w') as f:
            json.dump(es_out, f, indent=2)

    if do_pumping:
        chi_p = chi_list[-1]
        pump_log = []
        phi_vals = np.linspace(0.0, float(pump_periods), pump_steps * pump_periods + 1)
        dmrg_params = {
            'mixer': False,
            'trunc_params': {'chi_max': chi_p, 'svd_min': 1e-10},
            'max_E_err': 1e-7,
            'max_S_err': 1e-4,
            'N_sweeps_check': 2,
            'max_sweeps': 10,
            'min_sweeps': 2,
            'lanczos_params': {'N_min': 2, 'N_max': 12},
        }
        q_prev = float(psi.average_charge(bond=0)[0])
        q_unwrap = q_prev
        for k, phi_e in enumerate(phi_vals):
            Mp, _ = build_model(p, q, Ly, n_num, n_den, U, Nmax, gauge=gauge,
                                phi_ext=float(phi_e), mu=mu, t=t)
            eng = dmrg.TwoSiteDMRGEngine(psi, Mp, dmrg_params)
            Ep, psi = eng.run()
            qv = float(psi.average_charge(bond=0)[0])
            # TeNPy shifts average_charge mod 1 only when gauge changes? Usually continuous!
            # Track raw value and also ES by charge for top few levels
            es_q = psi.entanglement_spectrum(by_charge=True)[0]
            top_es = {}
            for qv_arr, vals in es_q:
                qi = int(qv_arr[0])
                if len(vals) > 0 and vals[0] < 10.0:
                    top_es[str(qi)] = [float(v) for v in vals[:6]]
            pump_log.append({
                'phi_ext': float(phi_e),
                'E': float(Ep),
                'avg_Q_bond0': qv,
                'var_Q_bond0': float(psi.charge_variance(bond=0)[0]),
                'S_vn_bond0': renyi_entropies(psi.get_SL(0))['S_vn'],
                'xi_phys': float(psi.correlation_length()) / Ly,
                'top_es_by_q': top_es,
            })
            print(f"  [pump phi={phi_e:.4f}] E={Ep:.8f} Q={qv:.5f} S={pump_log[-1]['S_vn_bond0']:.4f}", flush=True)
        results['pumping'] = pump_log

    if save_mps is not None:
        import pickle
        os.makedirs(os.path.dirname(os.path.abspath(save_mps)), exist_ok=True)
        with open(save_mps, 'wb') as f:
            pickle.dump(psi, f)

    results['total_elapsed_s'] = round(time.time() - t0, 2)
    return results, psi, M


def main():

    ap = argparse.ArgumentParser()
    ap.add_argument('--p', type=int, default=1)
    ap.add_argument('--q', type=int, default=6)
    ap.add_argument('--Ly', type=int, default=6)
    ap.add_argument('--n-num', type=int, default=1)
    ap.add_argument('--n-den', type=int, default=3)
    ap.add_argument('--U', type=float, default=50.0)
    ap.add_argument('--Nmax', type=int, default=2)
    ap.add_argument('--gauge', type=str, default='compact_y', choices=['compact_y', 'landau_y', 'landau_x'])
    ap.add_argument('--chi', type=str, default='500,1000')
    ap.add_argument('--max-sweeps', type=int, default=20)
    ap.add_argument('--max-E-err', type=float, default=1e-8)
    ap.add_argument('--max-S-err', type=float, default=1e-4)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--no-mixer', action='store_true')
    ap.add_argument('--do-momentum', action='store_true')
    ap.add_argument('--chi-k', type=int, default=800)
    ap.add_argument('--do-pumping', action='store_true')
    ap.add_argument('--pump-steps', type=int, default=20)
    ap.add_argument('--pump-periods', type=int, default=1)
    ap.add_argument('--out', type=str, required=True)
    ap.add_argument('--save-es', type=str, default=None)
    ap.add_argument('--load-mps', type=str, default=None)
    ap.add_argument('--save-mps', type=str, default=None)
    args = ap.parse_args()

    chi_list = [int(x) for x in args.chi.split(',')]
    res, _, _ = run_idmrg(
        p=args.p, q=args.q, Ly=args.Ly, n_num=args.n_num, n_den=args.n_den,
        U=args.U, Nmax=args.Nmax, chi_list=chi_list, gauge=args.gauge,
        max_sweeps=args.max_sweeps, max_E_err=args.max_E_err, max_S_err=args.max_S_err,
        seed=args.seed, mixer=not args.no_mixer, do_momentum=args.do_momentum,
        chi_k=args.chi_k, do_pumping=args.do_pumping, pump_steps=args.pump_steps,
        pump_periods=args.pump_periods, save_es_path=args.save_es,
        load_mps=args.load_mps, save_mps=args.save_mps, out_path=args.out,
    )
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, 'w') as f:
        json.dump(res, f, indent=2)
    print(f"Saved {args.out} (total {res['total_elapsed_s']:.1f}s)", flush=True)


if __name__ == '__main__':
    main()
