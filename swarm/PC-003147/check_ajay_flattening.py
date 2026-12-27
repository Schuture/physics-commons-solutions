#!/usr/bin/env python3
"""
Targeted 2-core DNS & tertiary-stability check comparing the 2D sheared-slab
5-field Grad-Braginskii MTM model against Ajay, McMillan & Pueschel (2023,
Nucl. Fusion 63, 066024, arXiv:2207.09211, Sec. 3-6):
  1. Time-averaged radial profiles of d_x Te_0(x)/kTe, Qe_em(x), and Qe_es(x)
     at the rational surfaces (x = 0, Lx/2) vs mid-domain (Lx/4, 3Lx/4)
     across L = 12pi, 16pi, 24pi and 96x48.
  2. Extended-window (t_end=140, t_avg=70, seeds 1 & 2) turn-off robustness
     check for full, no_zf_Te, no_zf_psi, and no_zf_phi, plus 96x48 full vs no_zf_Te.
  3. Ajay et al. Sec. 4 tertiary linear stability check atop the time-averaged
     corrugated temperature-gradient profile kTe_eff(x).

Checkpoints results to data/ajay_flattening_check.json.
"""
import json, os, sys, time
from multiprocessing import Pool
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, 'data')
OUT_PATH = os.path.join(DATA_DIR, 'ajay_flattening_check.json')
sys.path.insert(0, SCRIPT_DIR)
from em_drift_fluid_5f import Params5F, EMDriftFluid5F


def run_steady_with_profiles(pdict, rkw):
    p = Params5F(**pdict)
    sim = EMDriftFluid5F(p)
    t_end = rkw['t_end']; t_avg = rkw['t_avg']; dt_max = rkw.get('dt_max', 0.02)
    cfl = rkw.get('cfl', 0.30); seed = rkw.get('seed', 1); amp = rkw.get('amp', 5e-2)
    dt_floor = rkw.get('dt_floor', 2e-4); max_steps = rkw.get('max_steps', 40000)
    wall_limit_s = rkw.get('wall_limit_s', 300.0); diag_interval = 0.5

    t0 = time.time()
    rng = np.random.default_rng(seed)
    st = np.zeros((5, p.Nx, p.Ny // 2 + 1), dtype=complex)
    for f in range(5):
        fh = np.fft.rfft2(rng.normal(size=(p.Nx, p.Ny)) * amp)
        fh *= ((sim.k2 > 0) & (sim.k2 <= 1.5))
        st[f] = fh
    st = sim.apply_turnoffs(st)
    dx = p.Lx / p.Nx; dy = p.Ly / p.Ny; hmin = min(dx, dy)
    kxmax = (p.Nx // 3) * (2.0 * np.pi / p.Lx)
    kymax = (p.Ny // 3) * (2.0 * np.pi / p.Ly)
    k2max = kxmax**2 + kymax**2
    lam_diff = max(p.D2 * k2max + p.nu4 * k2max**2, p.D2_psi * k2max + p.nu4_psi * k2max**2,
                   sim.r11 / max(p.hat_mu, 1e-6), sim.r22 / max(sim.mq, 1e-6))
    dt_cap = min(dt_max, 2.0 / max(lam_diff, 1e-6))

    t = 0.0; next_diag = diag_interval; steps = 0; dt_min_seen = dt_max
    ts = []
    dT0_sum = np.zeros(p.Nx); T0_sum = np.zeros(p.Nx)
    qe_em_x_sum = np.zeros(p.Nx); qe_es_x_sum = np.zeros(p.Nx)
    n_prof = 0

    while t < t_end - 1e-12:
        if steps >= max_steps or (time.time() - t0) > wall_limit_s:
            return {'converged': False, 'reason': 'step_or_wall_limit', 't_stop': float(t), 'steps': steps}
        if steps % 5 == 0:
            um = sim.max_vel(st)
            dt_cfl = cfl * hmin / um
            if dt_cfl < dt_floor:
                return {'converged': False, 'reason': 'cfl_collapse', 't_stop': float(t), 'steps': steps}
            dt = min(dt_cap, dt_cfl)
            dt_min_seen = min(dt_min_seen, dt)
        if t + dt > t_end:
            dt = t_end - t
        st = sim.step_rk4(st, dt)
        t += dt; steps += 1
        if not np.all(np.isfinite(st)):
            return {'converged': False, 'reason': 'nan_blowup', 't_stop': float(t), 'steps': steps}
        if t >= next_diag - 1e-12 or t >= t_end - 1e-12:
            d = sim.diagnostics(st)
            d['t'] = float(t)
            ts.append(d)
            if t >= t_end - t_avg - 1e-9:
                T0_h = np.zeros_like(st[3]); T0_h[:, 0] = st[3][:, 0]
                T0_sum += sim._ir(T0_h)[:, 0]
                dT0_sum += sim._ir(sim.ikx * T0_h)[:, 0]
                w_h, psi_h, _, T_h, q_h = st
                phi_t = (-sim.inv_k2 * w_h).copy(); phi_t[:, 0] = 0.0
                psi_t = psi_h.copy(); psi_t[:, 0] = 0.0
                j_t = (sim.k2 * psi_h).copy(); j_t[:, 0] = 0.0
                T_t = T_h.copy(); T_t[:, 0] = 0.0
                q_t = q_h.copy(); q_t[:, 0] = 0.0
                vx = -sim._ir(sim.iky * phi_t)
                bx = p.hat_beta * sim._ir(sim.iky * psi_t)
                qe_es_x_sum += 1.5 * np.mean(vx * sim._ir(T_t), axis=1)
                qe_em_x_sum += np.mean(bx * (sim._ir(q_t) - sim._ir(j_t)), axis=1)
                n_prof += 1
            next_diag += diag_interval

    avg_rows = [r for r in ts if r['t'] >= t_end - t_avg - 1e-9]
    stats = {}
    for k in ['Qe_es', 'Qe_em', 'Qe_tot', 'P_drive', 'D_coll', 'D_hyp', 'E_tot', 'flat_T', 'r_MR_rms']:
        vals = np.array([r[k] for r in avg_rows])
        stats[k] = float(np.mean(vals))
        bs = np.array_split(vals, 4)
        bmeans = np.array([np.mean(b) for b in bs])
        stats[k + '_se'] = float(np.std(bmeans, ddof=1) / np.sqrt(4))
        mid = len(vals) // 2
        stats[k + '_h1'] = float(np.mean(vals[:mid]))
        stats[k + '_h2'] = float(np.mean(vals[mid:]))
    stats['power_bal_rel'] = float((stats['P_drive'] - stats['D_coll'] - stats['D_hyp']) / max(abs(stats['P_drive']), 1e-12))
    stats['flutter_frac'] = float(stats['Qe_em'] / max(abs(stats['Qe_tot']), 1e-12))

    dT0_mean = dT0_sum / max(n_prof, 1)
    qe_em_x = qe_em_x_sum / max(n_prof, 1)
    qe_es_x = qe_es_x_sum / max(n_prof, 1)
    ir = np.array([0, p.Nx // 2])
    im = np.array([p.Nx // 4, 3 * p.Nx // 4])
    return {
        'converged': True, 'wall_s': round(time.time() - t0, 2), 'steps': steps, 'n_prof': n_prof,
        'stats': stats,
        'profiles': {
            'x': sim.x.tolist(),
            'dT0_over_kTe': (dT0_mean / p.kTe).tolist(),
            'kTe_eff_over_kTe': (1.0 - dT0_mean / p.kTe).tolist(),
            'qe_em_x': qe_em_x.tolist(),
            'qe_es_x': qe_es_x.tolist(),
            'flat_at_x0': float(dT0_mean[0] / p.kTe),
            'flat_at_xmid': float(dT0_mean[p.Nx // 2] / p.kTe),
            'flat_at_rat_mean': float(np.mean(dT0_mean[ir]) / p.kTe),
            'flat_at_inter_mean': float(np.mean(dT0_mean[im]) / p.kTe),
            'flat_time_avg_rms': float(np.sqrt(np.mean((dT0_mean / p.kTe)**2))),
            'flat_max': float(np.max(dT0_mean) / p.kTe),
            'flat_min': float(np.min(dT0_mean) / p.kTe),
            'qe_em_at_rat': float(np.mean(qe_em_x[ir])),
            'qe_em_at_inter': float(np.mean(qe_em_x[im])),
        }
    }


def linear_growth_corrugated(p: Params5F, ky: float, dT0_x: np.ndarray, n_harmonics: int = 16, top_k: int = 4):
    sim = EMDriftFluid5F(p)
    M = n_harmonics
    ms = np.arange(-M, M + 1)
    N = len(ms)
    kxs = ms * sim.k0
    k2s = kxs**2 + ky**2
    kTe_eff_x = p.kTe - dT0_x
    fhat = np.fft.fft(kTe_eff_x) / len(kTe_eff_x)
    KTe_mat = np.zeros((N, N), dtype=complex)
    for i, mi in enumerate(ms):
        for j, mj in enumerate(ms):
            dm = mi - mj
            if abs(dm) < len(kTe_eff_x) // 2:
                KTe_mat[i, j] = fhat[dm % len(kTe_eff_x)]
    B0 = np.zeros((N, N), dtype=complex)
    for i in range(N):
        if i - 1 >= 0: B0[i, i - 1] = 0.5 * p.s0 * ky
        if i + 1 < N:  B0[i, i + 1] = -0.5 * p.s0 * ky
    I = np.eye(N); K2 = np.diag(k2s); K4 = np.diag(k2s**2)
    ohm = np.diag(p.hat_beta + p.hat_mu * k2s)
    Dl = p.D2 * K2 + p.nu4 * K4; Dlp = p.D2_psi * K2 + p.nu4_psi * K4
    B = np.zeros((5*N, 5*N), dtype=complex); A = np.zeros((5*N, 5*N), dtype=complex)
    op, os_, on, oT, oq = 0, N, 2*N, 3*N, 4*N
    B[op:os_, op:os_] = -K2; A[op:os_, op:os_] = Dl @ K2; A[op:os_, os_:on] = B0 @ K2
    A[op:os_, on:oT] = -1j*ky*p.kB*I; A[op:os_, oT:oq] = -1j*ky*p.kB*I
    B[os_:on, os_:on] = ohm; A[os_:on, op:os_] = -B0
    A[os_:on, os_:on] = -1j*ky*p.hat_beta*(p.kn*I + KTe_mat) - sim.r11*K2 - Dlp@ohm
    A[os_:on, on:oT] = B0; A[os_:on, oT:oq] = B0; A[os_:on, oq:5*N] = -sim.r12*I
    B[on:oT, on:oT] = I; A[on:oT, op:os_] = -1j*ky*(p.kn-p.kB)*I; A[on:oT, os_:on] = B0@K2
    A[on:oT, on:oT] = -1j*ky*p.kB*I - Dl; A[on:oT, oT:oq] = -1j*ky*p.kB*I
    B[oT:oq, oT:oq] = 1.5*I; A[oT:oq, op:os_] = -1j*ky*(1.5*KTe_mat - p.kB*I); A[oT:oq, os_:on] = B0@K2
    A[oT:oq, on:oT] = -1j*ky*p.kB*I; A[oT:oq, oT:oq] = -1j*ky*p.kB*I - 1.5*Dl; A[oT:oq, oq:5*N] = -B0
    B[oq:5*N, oq:5*N] = sim.mq*I; A[oq:5*N, oT:oq] = -B0
    A[oq:5*N, os_:on] = 1j*ky*p.hat_beta*KTe_mat - sim.r12*K2; A[oq:5*N, oq:5*N] = -sim.r22*I - sim.mq*Dl
    ev, vec = np.linalg.eig(np.linalg.solve(B, A))
    order = np.argsort(-ev.real)
    xs = np.linspace(0, p.Lx, 128, endpoint=False)
    E = np.exp(1j * np.outer(xs, kxs))
    out = []
    for idx in order[:top_k]:
        v = vec[:, idx]
        ph, ps = v[op:os_], v[os_:on]
        phi_x = E @ ph; psi_x = E @ ps
        p0 = max(abs(phi_x[0]), abs(phi_x[64])) / max(np.max(np.abs(phi_x)), 1e-30)
        s0r = max(abs(psi_x[0]), abs(psi_x[64])) / max(np.max(np.abs(psi_x)), 1e-30)
        bx_hat = 1j * ky * p.hat_beta * ps
        bx_over_phi = float(np.sqrt(np.sum(np.abs(bx_hat)**2) / max(np.sum(np.abs(ph)**2), 1e-30)))
        mtype = 'MTM' if (s0r > 1.5 * p0 and bx_over_phi > 0.5) else 'KBM'
        out.append({'gamma': float(ev[idx].real), 'omega': float(-ev[idx].imag),
                    'mode_type': mtype, 'psi_rat': float(s0r), 'phi_rat': float(p0), 'bx_over_phi': bx_over_phi})
    return out


def worker(args):
    name, pdict, rkw = args
    os.environ['OMP_NUM_THREADS'] = '1'
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    res = run_steady_with_profiles(pdict, rkw)
    return name, pdict, rkw, res


def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    mtm_base = dict(Nx=64, Ny=32, Lx=16*np.pi, Ly=16*np.pi, hat_beta=2.0, hat_mu=0.05,
                    nu=6.0, aT=0.71, s0=0.5, kn=0.5, kTe=5.0, kB=0.0, D2=0.22, D2_psi=0.22, nu4=5e-3, nu4_psi=5e-3)
    nu15_base = {**mtm_base, 'nu': 1.5}
    jobs = [
        ('MTM_64_t70_full_s1',   mtm_base, dict(t_end=70.0, t_avg=35.0, seed=1, wall_limit_s=120.0)),
        ('MTM_64_t140_full_s1',  mtm_base, dict(t_end=140.0, t_avg=70.0, seed=1, wall_limit_s=260.0)),
        ('MTM_64_t140_noTe_s1',  {**mtm_base, 'turnoff_zf_Te': True}, dict(t_end=140.0, t_avg=70.0, seed=1, wall_limit_s=260.0)),
        ('MTM_64_t140_noPsi_s1', {**mtm_base, 'turnoff_zf_psi': True}, dict(t_end=140.0, t_avg=70.0, seed=1, wall_limit_s=260.0)),
        ('MTM_64_t140_noPhi_s1', {**mtm_base, 'turnoff_zf_phi': True}, dict(t_end=140.0, t_avg=70.0, seed=1, wall_limit_s=260.0)),
        ('MTM_64_t140_full_s2',  mtm_base, dict(t_end=140.0, t_avg=70.0, seed=2, wall_limit_s=260.0)),
        ('MTM_64_t140_noTe_s2',  {**mtm_base, 'turnoff_zf_Te': True}, dict(t_end=140.0, t_avg=70.0, seed=2, wall_limit_s=260.0)),
        ('MTM_64_t140_noPsi_s2', {**mtm_base, 'turnoff_zf_psi': True}, dict(t_end=140.0, t_avg=70.0, seed=2, wall_limit_s=260.0)),
        ('MTM_64_t140_noPhi_s2', {**mtm_base, 'turnoff_zf_phi': True}, dict(t_end=140.0, t_avg=70.0, seed=2, wall_limit_s=260.0)),
        ('MTM_96_t60_full_s1',   {**mtm_base, 'Nx': 96, 'Ny': 48}, dict(t_end=60.0, t_avg=30.0, seed=1, wall_limit_s=260.0)),
        ('MTM_96_t60_noTe_s1',   {**mtm_base, 'Nx': 96, 'Ny': 48, 'turnoff_zf_Te': True}, dict(t_end=60.0, t_avg=30.0, seed=1, wall_limit_s=260.0)),
        ('MTM_96_t100_full_s1',  {**mtm_base, 'Nx': 96, 'Ny': 48}, dict(t_end=100.0, t_avg=50.0, seed=1, wall_limit_s=420.0, max_steps=45000)),
        ('MTM_96_t100_noTe_s1',  {**mtm_base, 'Nx': 96, 'Ny': 48, 'turnoff_zf_Te': True}, dict(t_end=100.0, t_avg=50.0, seed=1, wall_limit_s=420.0, max_steps=45000)),
        ('MTM_96_t100_noPsi_s1', {**mtm_base, 'Nx': 96, 'Ny': 48, 'turnoff_zf_psi': True}, dict(t_end=100.0, t_avg=50.0, seed=1, wall_limit_s=420.0, max_steps=45000)),
        ('MTM_96_t100_noPhi_s1', {**mtm_base, 'Nx': 96, 'Ny': 48, 'turnoff_zf_phi': True}, dict(t_end=100.0, t_avg=50.0, seed=1, wall_limit_s=420.0, max_steps=45000)),
        ('MTM_128_t100_full_s1', {**mtm_base, 'Nx': 128, 'Ny': 64}, dict(t_end=100.0, t_avg=50.0, seed=1, wall_limit_s=720.0, max_steps=60000)),
        ('MTM_128_t100_noTe_s1', {**mtm_base, 'Nx': 128, 'Ny': 64, 'turnoff_zf_Te': True}, dict(t_end=100.0, t_avg=50.0, seed=1, wall_limit_s=720.0, max_steps=60000)),
        ('MTM_L12pi_t70_full',   {**mtm_base, 'Nx': 48, 'Ny': 24, 'Lx': 12*np.pi, 'Ly': 12*np.pi}, dict(t_end=70.0, t_avg=35.0, seed=1, wall_limit_s=120.0)),
        ('MTM_L24pi_t70_full',   {**mtm_base, 'Nx': 96, 'Ny': 48, 'Lx': 24*np.pi, 'Ly': 24*np.pi}, dict(t_end=70.0, t_avg=35.0, seed=1, wall_limit_s=260.0)),
        ('NU15_t140_full',       nu15_base, dict(t_end=140.0, t_avg=70.0, seed=1, wall_limit_s=240.0)),
        ('NU15_t140_noTe',       {**nu15_base, 'turnoff_zf_Te': True}, dict(t_end=140.0, t_avg=70.0, seed=1, wall_limit_s=240.0)),
        ('NU15_t140_noPsi',      {**nu15_base, 'turnoff_zf_psi': True}, dict(t_end=140.0, t_avg=70.0, seed=1, wall_limit_s=240.0)),
        ('NU15_t140_noPhi',      {**nu15_base, 'turnoff_zf_phi': True}, dict(t_end=140.0, t_avg=70.0, seed=1, wall_limit_s=240.0)),
    ]

    results = {}
    if os.path.exists(OUT_PATH):
        prev = json.load(open(OUT_PATH))
        results = prev.get('runs', {})
        # Backfill flat_time_avg_rms if resuming from earlier checkpoint
        for rec in results.values():
            if rec['result'].get('converged') and 'flat_time_avg_rms' not in rec['result']['profiles']:
                dT = np.array(rec['result']['profiles']['dT0_over_kTe'])
                rec['result']['profiles']['flat_time_avg_rms'] = float(np.sqrt(np.mean(dT**2)))
        print(f"Resuming: {len(results)} runs already cached.", flush=True)

    todo = [j for j in jobs if j[0] not in results]
    t_all = time.time()
    if todo:
        print(f"Running {len(todo)} remaining jobs on 2 workers...", flush=True)
        with Pool(processes=2) as pool:
            for name, pdict, rkw, res in pool.imap_unordered(worker, todo):
                results[name] = {'params': pdict, 'run_kw': rkw, 'result': res}
                if res['converged']:
                    s = res['stats']; pr = res['profiles']
                    print(f"{name:22s} ({res['wall_s']:5.1f}s) | Qe_es={s['Qe_es']:5.2f}+-{s['Qe_es_se']:.2f} "
                          f"Qe_em={s['Qe_em']:5.2f}+-{s['Qe_em_se']:.2f} ff={100*s['flutter_frac']:4.1f}% "
                          f"pb={100*s['power_bal_rel']:+5.1f}% | flat_rms={s['flat_T']:.2f} "
                          f"tavg_rms={pr['flat_time_avg_rms']:.2f} rat=[{pr['flat_at_x0']:+.2f},{pr['flat_at_xmid']:+.2f}]", flush=True)
                else:
                    print(f"{name:22s} FAILED: {res}", flush=True)

    # Pooled 2-seed t=70..140 turn-off summary
    pooled = {}
    for var, tag in [('full', 'full'), ('no_zf_Te', 'noTe'), ('no_zf_psi', 'noPsi'), ('no_zf_phi', 'noPhi')]:
        r1 = results[f'MTM_64_t140_{tag}_s1']['result']
        r2 = results[f'MTM_64_t140_{tag}_s2']['result']
        if r1['converged'] and r2['converged']:
            s1, s2 = r1['stats'], r2['stats']
            qe_em = 0.5 * (s1['Qe_em'] + s2['Qe_em'])
            qe_em_se = 0.5 * float(np.hypot(s1['Qe_em_se'], s2['Qe_em_se']))
            qe_es = 0.5 * (s1['Qe_es'] + s2['Qe_es'])
            qe_es_se = 0.5 * float(np.hypot(s1['Qe_es_se'], s2['Qe_es_se']))
            qe_tot = 0.5 * (s1['Qe_tot'] + s2['Qe_tot'])
            qe_tot_se = 0.5 * float(np.hypot(s1['Qe_tot_se'], s2['Qe_tot_se']))
            pooled[var] = {
                'Qe_es': qe_es, 'Qe_es_se': qe_es_se,
                'Qe_em': qe_em, 'Qe_em_se': qe_em_se,
                'Qe_tot': qe_tot, 'Qe_tot_se': qe_tot_se,
                'flutter_frac': qe_em / max(abs(qe_tot), 1e-12),
                'pb_s1': s1['power_bal_rel'], 'pb_s2': s2['power_bal_rel'],
            }
    base_p = pooled['full']
    print("\n=== POOLED 2-SEED EXTENDED WINDOW (t=70..140, 64x32) TURN-OFF COMPARISON ===")
    for var, d in pooled.items():
        ratio = d['Qe_em'] / base_p['Qe_em']
        z_em = (d['Qe_em'] - base_p['Qe_em']) / max(np.hypot(d['Qe_em_se'], base_p['Qe_em_se']), 1e-12)
        z_es = (d['Qe_es'] - base_p['Qe_es']) / max(np.hypot(d['Qe_es_se'], base_p['Qe_es_se']), 1e-12)
        d['Qe_em_ratio_vs_full'] = float(ratio)
        d['Qe_em_z_vs_full'] = float(z_em)
        d['Qe_es_z_vs_full'] = float(z_es)
        print(f"  {var:10s}: Qe_es={d['Qe_es']:5.2f}+-{d['Qe_es_se']:.2f} ({z_es:+.2f}s) | "
              f"Qe_em={d['Qe_em']:5.2f}+-{d['Qe_em_se']:.2f} ({ratio:.2f}x, {z_em:+.2f}s) | "
              f"ff={100*d['flutter_frac']:4.1f}% | pb=[{100*d['pb_s1']:+.1f}%, {100*d['pb_s2']:+.1f}%]")

    # Symmetrized radial profile & Ajay Sec. 4 tertiary stability test
    p16 = Params5F(**mtm_base)
    dT_s1 = np.array(results['MTM_64_t140_full_s1']['result']['profiles']['dT0_over_kTe']) * p16.kTe
    dT_s2 = np.array(results['MTM_64_t140_full_s2']['result']['profiles']['dT0_over_kTe']) * p16.kTe
    dT_avg = 0.5 * (dT_s1 + dT_s2)
    dT_sym = 0.5 * (dT_avg + np.roll(dT_avg, p16.Nx // 2))
    idx_rev = (-np.arange(p16.Nx)) % p16.Nx
    dT_sym = 0.5 * (dT_sym + dT_sym[idx_rev])

    tert = []
    for ky in [0.125, 0.25, 0.375, 0.50, 0.625, 0.75, 1.0]:
        mu = linear_growth_corrugated(p16, ky, np.zeros(p16.Nx))[0]
        mc = linear_growth_corrugated(p16, ky, dT_sym)[0]
        ms1 = linear_growth_corrugated(p16, ky, dT_s1)[0]
        pct = 100.0 * (mc['gamma'] / max(mu['gamma'], 1e-9) - 1.0)
        tert.append({'ky': ky, 'uniform': mu, 'corrugated_sym': mc, 'corrugated_s1': ms1, 'rel_change_pct': pct})

    out = {
        'runs': results,
        'pooled_t70_140_2seed': pooled,
        'dT_sym_over_kTe': (dT_sym / p16.kTe).tolist(),
        'tertiary_stability': tert,
    }
    with open(OUT_PATH, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_PATH} (new wall {time.time()-t_all:.1f}s)")


if __name__ == '__main__':
    main()
