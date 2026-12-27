"""
Part 4 of PC-000971: Exact perturbation polymer-stretch / elastic-stress coupling energy budget
for BOTH circular pipe (axisymmetric m=0 primary wave & 3D m!=0 Floquet secondary modes)
and planar channel (2D primary & 3D kz!=0 varicose/sinuous Floquet secondary modes).

Decomposes Re(mu) = Re<dc, A_F dc> / <dc, dc> (Frobenius physical inner product weighted by
cylindrical r dr or channel dy!) into exact physical mechanisms, checking:
  1. Sum of all budget channels == Re(mu) to < 1e-11
  2. Wave advection Re<dc, -(U0 - c ex).grad(dc)> == 0 (incompressibility identity!)
  3. Exact Re=0 Stokes power balance: beta*int|grad du|^2 = -(1-beta)/Wi * Re int (dc : grad du*)
  4. Radial profile b(r) of each destabilizing mechanism vs r=0 pole scaling!
"""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from visco_core import M_S2P, M_P2S


def pipe_floquet_energy_budget(tw_solver, X, Wi, m, gamma_fl, M_F, eigval, eigvec,
                               modes, grads_list, Q_eff, Uhat, c_wave, P_one=None, kappa=None):
    """
    Compute exact physical-space cylindrical volume-weighted Frobenius budget of the
    Floquet eigenmode (eigval, eigvec) around axisymmetric pipe travelling wave (X, Wi).

    Physical inner product:
      <A, B> = sum_{n=-M_F}^{M_F} int_0^1 (A_xx* B_xx + 2 A_xr* B_xr + 2 A_xt* B_xt
                                          + A_rr* B_rr + 2 A_rt* B_rt + A_tt* B_tt) r dr
    Notice factor 2 on off-diagonal symmetric tensor components so Tr(A^H B) is coordinate-invariant!
    """
    pg = tw_solver.pg
    r, D1e, D1o, D2e, D2o, w = pg['r'], pg['D1e'], pg['D1o'], pg['D2e'], pg['D2o'], pg['w_rdr']
    N = pg['Nr']; N6 = 6 * N; Mx = tw_solver.Mx; kx = tw_solver.kx; eps = tw_solver.eps
    if kappa is None:
        kappa = getattr(tw_solver, 'kappa', 0.0)
    P_s2p = np.kron(M_S2P, np.eye(N, dtype=complex))

    # Unpack spin eigvec into physical harmonics dc_phys[n] = [cxx, cxr, cxt, crr, crt, ctt]
    dc_spin = {}
    dc_phys = {}
    du_phys = {}
    Ni6 = 6 * (N - 1)
    for i_n, n in enumerate(modes):
        if P_one is not None:
            vs = P_one @ eigvec[i_n * Ni6:(i_n + 1) * Ni6]
        else:
            vs = eigvec[i_n * N6:(i_n + 1) * N6]
        dc_spin[n] = vs
        vp = P_s2p @ vs
        dc_phys[n] = [vp[j*N:(j+1)*N] for j in range(6)]
        g = grads_list[n]
        du_phys[n] = {k: g[k] @ vs for k in g}

    # Frobenius norm & radial distribution of perturbation conformation & velocity
    frob_weights = [1.0, 2.0, 2.0, 1.0, 2.0, 1.0]
    E_c_r = np.zeros(N)
    E_u_r = np.zeros(N)
    E_ux_r = np.zeros(N)
    E_uperp_r = np.zeros(N)
    E_comp = np.zeros(6)
    for n in modes:
        for j in range(6):
            val_r = frob_weights[j] * np.abs(dc_phys[n][j])**2
            E_c_r += val_r
            E_comp[j] += float(np.sum(w * val_r))
        ur, ut, ux = du_phys[n]['Ur'], du_phys[n]['Ut'], du_phys[n]['Ux']
        E_ux_r += np.abs(ux)**2
        E_uperp_r += np.abs(ur)**2 + np.abs(ut)**2
        E_u_r += np.abs(ux)**2 + np.abs(ur)**2 + np.abs(ut)**2

    E_c_tot = float(np.sum(w * E_c_r))
    E_u_tot = float(np.sum(w * E_u_r))

    # Verify Re=0 Stokes power balance: beta * int |grad du|^2 r dr == -(1-beta)/Wi * Re int (dc : grad du*) r dr
    visc_diss = 0.0
    elast_work = 0.0
    for n in modes:
        g = du_phys[n]
        G_sq = (np.abs(g['Grr'])**2 + np.abs(g['Grt'])**2 + np.abs(g['Grx'])**2
                + np.abs(g['Gtr'])**2 + np.abs(g['Gtt'])**2 + np.abs(g['Gtx'])**2
                + np.abs(g['Gxr'])**2 + np.abs(g['Gxt'])**2 + np.abs(g['Gxx'])**2)
        visc_diss += tw_solver.beta * float(np.sum(w * G_sq))
        # dc : (grad du)* = dc_ij G_ij*  (symmetric dc!)
        cxx, cxr, cxt, crr, crt, ctt = dc_phys[n]
        c_dot_G = (cxx * np.conj(g['Gxx']) + crr * np.conj(g['Grr']) + ctt * np.conj(g['Gtt'])
                   + cxr * np.conj(g['Gxr'] + g['Grx'])
                   + cxt * np.conj(g['Gxt'] + g['Gtx'])
                   + crt * np.conj(g['Grt'] + g['Gtr']))
        elast_work += -((1.0 - tw_solver.beta) / Wi) * float(np.sum(w * np.real(c_dot_G)))

    # Accumulate exact RHS budget channels for every harmonic n!
    channels = [
        'adv_wave',          # -(U_0 - c ex) . grad(dc)  [should sum to ~0]
        'adv_pert_r',        # -du_r * dC_0/dr
        'adv_pert_x',        # -du_x * dC_0/dx
        'adv_pert_christoffel',  # -(du_t/r) * R(C_0)  [cylindrical pipe-specific!]
        'stretch_wave_mean',     # (grad U_0,d=0)^T dc + dc grad U_0,d=0
        'stretch_wave_harm',     # (grad U_0,d!=0)^T dc + dc grad U_0,d!=0
        'stretch_pert_axial',    # du_x gradients (Gxx, Grx, Gtx) stretching C_0
        'stretch_pert_perp',     # du_r, du_t gradients (Grr, Grt, Gtr, Gtt, Gxr, Gxt) stretching C_0
        'relax_linear',          # -(1 + eps*Tr(C_0-I))/Wi * dc
        'relax_trace_fb',        # -(eps/Wi) * Tr(dc) * (C_0 - I)
        'diffusion',             # kappa * Lap(dc)  (0 when kappa=0)
    ]
    bud_r = {ch: np.zeros(N) for ch in channels}
    inv_r = np.diag(1.0 / r); inv_r2 = np.diag(1.0 / r**2); I_N = np.eye(N, dtype=complex)
    spins = [0, 0, +1, -1, +2, -2]

    D1_m0 = D1e if (m % 2 == 0) else D1o
    D1_m1 = D1e if ((m + 1) % 2 == 0) else D1o
    D1_comp = [D1_m0, D1_m1, D1_m1, D1_m0, D1_m0, D1_m0]

    for n in modes:
        rhs = {ch: [np.zeros(N, dtype=complex) for _ in range(6)] for ch in channels}
        for k in modes:
            d = n - k
            if not (-Mx <= d <= Mx):
                continue
            kx_k = (k + gamma_fl) * kx
            kxd = d * kx
            Qd = Q_eff[d]; Ud_r, Ud_x = Uhat[d]
            Qxx, Qxr, Qrr, Qtt = Qd[0:N], Qd[N:2*N], Qd[2*N:3*N], Qd[3*N:4*N]
            dQxx, dQxr, dQrr, dQtt = D1e @ Qxx, D1o @ Qxr, D1e @ Qrr, D1e @ Qtt
            Grr_d = D1o @ Ud_r; Grx_d = D1e @ Ud_x; Gtt_d = Ud_r / r
            Gxr_d = 1j * kxd * Ud_r; Gxx_d = 1j * kxd * Ud_x

            dc = dc_phys[k]
            # 1. adv_wave
            u_shift = (Ud_x - c_wave) if (d == 0) else Ud_x
            for j in range(6):
                rhs['adv_wave'][j] += -(Ud_r * (D1_comp[j] @ dc[j]) + 1j * kx_k * u_shift * dc[j])

            # 2. stretch_wave (split d==0 mean vs d!=0 wave harmonics!)
            sw_key = 'stretch_wave_mean' if (d == 0) else 'stretch_wave_harm'
            rhs[sw_key][0] += 2.0 * (Gxx_d * dc[0] + Grx_d * dc[1])
            rhs[sw_key][1] += Gxr_d * dc[0] + (Gxx_d + Grr_d) * dc[1] + Grx_d * dc[3]
            rhs[sw_key][2] += (Gxx_d + Gtt_d) * dc[2] + Grx_d * dc[4]
            rhs[sw_key][3] += 2.0 * (Gxr_d * dc[1] + Grr_d * dc[3])
            rhs[sw_key][4] += Gxr_d * dc[2] + (Grr_d + Gtt_d) * dc[4]
            rhs[sw_key][5] += 2.0 * Gtt_d * dc[5]

            # 3. adv_pert (radial, axial, Christoffel)
            g = du_phys[k]
            ur, ut, ux = g['Ur'], g['Ut'], g['Ux']
            rhs['adv_pert_r'][0] += -ur * dQxx
            rhs['adv_pert_r'][1] += -ur * dQxr
            rhs['adv_pert_r'][3] += -ur * dQrr
            rhs['adv_pert_r'][5] += -ur * dQtt
            rhs['adv_pert_x'][0] += -1j * kxd * ux * Qxx
            rhs['adv_pert_x'][1] += -1j * kxd * ux * Qxr
            rhs['adv_pert_x'][3] += -1j * kxd * ux * Qrr
            rhs['adv_pert_x'][5] += -1j * kxd * ux * Qtt
            rhs['adv_pert_christoffel'][2] += -(ut / r) * Qxr
            rhs['adv_pert_christoffel'][4] += -(ut / r) * (Qrr - Qtt)

            # 4. stretch_pert_axial (Gxx, Grx, Gtx from du_x!) vs stretch_pert_perp (from du_r, du_t!)
            rhs['stretch_pert_axial'][0] += 2.0 * (Qxx * g['Gxx'] + Qxr * g['Grx'])
            rhs['stretch_pert_axial'][1] += Qxr * g['Gxx'] + Qrr * g['Grx']
            rhs['stretch_pert_axial'][2] += Qtt * g['Gtx']

            rhs['stretch_pert_perp'][1] += Qxx * g['Gxr'] + Qxr * g['Grr']
            rhs['stretch_pert_perp'][2] += Qxx * g['Gxt'] + Qxr * g['Grt']
            rhs['stretch_pert_perp'][3] += 2.0 * (Qxr * g['Gxr'] + Qrr * g['Grr'])
            rhs['stretch_pert_perp'][4] += Qxr * g['Gxt'] + Qrr * g['Grt'] + Qtt * g['Gtr']
            rhs['stretch_pert_perp'][5] += 2.0 * Qtt * g['Gtt']

            # 5. relaxation
            tr_dc = dc[0] + dc[3] + dc[5]
            if d == 0:
                f_diag = (1.0 + eps * (Qxx + Qrr + Qtt - 3.0)) / Wi
                Q_mI = [Qxx - 1.0, Qxr, np.zeros(N), Qrr - 1.0, np.zeros(N), Qtt - 1.0]
            else:
                f_diag = (eps * (Qxx + Qrr + Qtt)) / Wi
                Q_mI = [Qxx, Qxr, np.zeros(N), Qrr, np.zeros(N), Qtt]
            for j in range(6):
                rhs['relax_linear'][j] += -f_diag * dc[j]
                rhs['relax_trace_fb'][j] += -(eps / Wi) * tr_dc * Q_mI[j]

        if kappa > 0.0:
            kx_n = (n + gamma_fl) * kx
            lap_spin = np.zeros(N6, dtype=complex)
            vs = dc_spin[n]
            for j, s in enumerate(spins):
                D1s = D1e if ((m + s) % 2 == 0) else D1o
                D2s = D2e if ((m + s) % 2 == 0) else D2o
                Lap_s = D2s + inv_r @ D1s - ((m + s)**2) * inv_r2 - (kx_n**2) * I_N
                lap_spin[j*N:(j+1)*N] = kappa * (Lap_s @ vs[j*N:(j+1)*N])
            lap_phys = P_s2p @ lap_spin
            for j in range(6):
                rhs['diffusion'][j] += lap_phys[j*N:(j+1)*N]

        # Project onto dc_phys[n] (for Neumann-eliminated kappa>0, row 0 is boundary-constrained;
        # the exact eigenvalue equation holds on interior nodes 1..N-1, while w[0]~O(1/N^2) is tiny!)
        for ch in channels:
            for j in range(6):
                bud_r[ch] += frob_weights[j] * np.real(np.conj(dc_phys[n][j]) * rhs[ch][j])

    bud = {ch: float(np.sum(w * bud_r[ch]) / E_c_tot) for ch in channels}
    bud_sum = sum(bud.values())
    # Peak radius of E_c, E_u, and total production
    r_peak_Ec = float(r[np.argmax(E_c_r)])
    r_peak_Eu = float(r[np.argmax(E_u_r)])
    r_mean_Ec = float(np.sum(w * r * E_c_r) / E_c_tot)
    r_mean_Eu = float(np.sum(w * r * E_u_r) / max(E_u_tot, 1e-30))
    # Centreline velocity diagnostics (r[-1] nearest to axis)
    ux_axis_ratio = float(np.sqrt(E_ux_r[-1] / max(np.max(E_u_r), 1e-30)))
    uperp_axis_ratio = float(np.sqrt(E_uperp_r[-1] / max(np.max(E_u_r), 1e-30)))

    return dict(
        eigval=[float(eigval.real), float(eigval.imag)],
        budget=bud,
        budget_sum=bud_sum,
        budget_err=abs(bud_sum - float(eigval.real)),
        stokes_power_rel_err=abs(visc_diss - elast_work) / max(abs(visc_diss), 1e-30),
        comp_fracs={name: float(E_comp[j] / E_c_tot) for j, name in enumerate(['cxx', 'cxr', 'cxt', 'crr', 'crt', 'ctt'])},
        r_peak_Ec=r_peak_Ec, r_mean_Ec=r_mean_Ec,
        r_peak_Eu=r_peak_Eu, r_mean_Eu=r_mean_Eu,
        ux_axis_ratio=ux_axis_ratio, uperp_axis_ratio=uperp_axis_ratio,
        u_perp_energy_frac=float(np.sum(w * E_uperp_r) / max(E_u_tot, 1e-30)),
    )


def channel_floquet_energy_budget(tw_solver, X, Wi, kz, sym, gamma_fl, M_F, eigval, eigvec,
                                  modes, grads_list, Q_eff, Uhat, c_wave):
    """
    Exact physical-space half-channel volume-weighted Frobenius budget of a 3D spanwise
    Floquet eigenmode around the 2D varicose channel travelling wave.
    """
    cg = tw_solver.cg
    y, D1, w = cg['y'], cg['D1'], cg['w_y']
    M = cg['M']; M6 = 6 * M; Mx = tw_solver.Mx; kx = tw_solver.kx; eps = tw_solver.eps

    dc_phys = {}
    du_phys = {}
    for i_n, n in enumerate(modes):
        v = eigvec[i_n * M6:(i_n + 1) * M6]
        dc_phys[n] = [v[j*M:(j+1)*M] for j in range(6)]
        g = grads_list[n]
        du_phys[n] = {k: g[k] @ v for k in g}

    frob_weights = [1.0, 2.0, 2.0, 1.0, 2.0, 1.0]
    E_c_y = np.zeros(M); E_u_y = np.zeros(M); E_ux_y = np.zeros(M); E_uperp_y = np.zeros(M)
    E_comp = np.zeros(6)
    for n in modes:
        for j in range(6):
            vy = frob_weights[j] * np.abs(dc_phys[n][j])**2
            E_c_y += vy; E_comp[j] += float(np.sum(w * vy))
        ux, uy, uz = du_phys[n]['Ux'], du_phys[n]['Uy'], du_phys[n]['Uz']
        E_ux_y += np.abs(ux)**2
        E_uperp_y += np.abs(uy)**2 + np.abs(uz)**2
        E_u_y += np.abs(ux)**2 + np.abs(uy)**2 + np.abs(uz)**2
    E_c_tot = float(np.sum(w * E_c_y))
    E_u_tot = float(np.sum(w * E_u_y))

    channels = [
        'adv_wave', 'adv_pert_y', 'adv_pert_x',
        'stretch_wave_mean', 'stretch_wave_harm',
        'stretch_pert_axial', 'stretch_pert_perp',
        'relax_linear', 'relax_trace_fb',
    ]
    bud_y = {ch: np.zeros(M) for ch in channels}

    for n in modes:
        rhs = {ch: [np.zeros(M, dtype=complex) for _ in range(6)] for ch in channels}
        for k in modes:
            d = n - k
            if not (-Mx <= d <= Mx): continue
            kx_k = (k + gamma_fl) * kx; kxd = d * kx
            Qd = Q_eff[d]; Ud_y, Ud_x = Uhat[d]
            Qxx, Qxy, Qyy, Qzz = Qd[0:M], Qd[M:2*M], Qd[2*M:3*M], Qd[3*M:4*M]
            dQxx, dQxy, dQyy, dQzz = D1 @ Qxx, D1 @ Qxy, D1 @ Qyy, D1 @ Qzz
            Gyy_d = D1 @ Ud_y; Gyx_d = D1 @ Ud_x; Gxy_d = 1j * kxd * Ud_y; Gxx_d = 1j * kxd * Ud_x
            dc = dc_phys[k]
            u_shift = (Ud_x - c_wave) if (d == 0) else Ud_x
            for j in range(6):
                rhs['adv_wave'][j] += -(Ud_y * (D1 @ dc[j]) + 1j * kx_k * u_shift * dc[j])
            sw_key = 'stretch_wave_mean' if (d == 0) else 'stretch_wave_harm'
            rhs[sw_key][0] += 2.0 * (Gxx_d * dc[0] + Gyx_d * dc[1])
            rhs[sw_key][1] += Gxy_d * dc[0] + (Gxx_d + Gyy_d) * dc[1] + Gyx_d * dc[3]
            rhs[sw_key][2] += Gxx_d * dc[2] + Gyx_d * dc[4]
            rhs[sw_key][3] += 2.0 * (Gxy_d * dc[1] + Gyy_d * dc[3])
            rhs[sw_key][4] += Gxy_d * dc[2] + Gyy_d * dc[4]

            g = du_phys[k]
            ux, uy, uz = g['Ux'], g['Uy'], g['Uz']
            rhs['adv_pert_y'][0] += -uy * dQxx
            rhs['adv_pert_y'][1] += -uy * dQxy
            rhs['adv_pert_y'][3] += -uy * dQyy
            rhs['adv_pert_y'][5] += -uy * dQzz
            rhs['adv_pert_x'][0] += -1j * kxd * ux * Qxx
            rhs['adv_pert_x'][1] += -1j * kxd * ux * Qxy
            rhs['adv_pert_x'][3] += -1j * kxd * ux * Qyy
            rhs['adv_pert_x'][5] += -1j * kxd * ux * Qzz

            rhs['stretch_pert_axial'][0] += 2.0 * (Qxx * g['Gxx'] + Qxy * g['Gyx'])
            rhs['stretch_pert_axial'][1] += Qxy * g['Gxx'] + Qyy * g['Gyx']
            rhs['stretch_pert_axial'][2] += Qzz * g['Gzx']

            rhs['stretch_pert_perp'][1] += Qxx * g['Gxy'] + Qxy * g['Gyy']
            rhs['stretch_pert_perp'][2] += Qxx * g['Gxz'] + Qxy * g['Gyz']
            rhs['stretch_pert_perp'][3] += 2.0 * (Qxy * g['Gxy'] + Qyy * g['Gyy'])
            rhs['stretch_pert_perp'][4] += Qxy * g['Gxz'] + Qyy * g['Gyz'] + Qzz * g['Gzy']
            rhs['stretch_pert_perp'][5] += 2.0 * Qzz * g['Gzz']

            tr_dc = dc[0] + dc[3] + dc[5]
            if d == 0:
                f_diag = (1.0 + eps * (Qxx + Qyy + Qzz - 3.0)) / Wi
                Q_mI = [Qxx - 1.0, Qxy, np.zeros(M), Qyy - 1.0, np.zeros(M), Qzz - 1.0]
            else:
                f_diag = (eps * (Qxx + Qyy + Qzz)) / Wi
                Q_mI = [Qxx, Qxy, np.zeros(M), Qyy, np.zeros(M), Qzz]
            for j in range(6):
                rhs['relax_linear'][j] += -f_diag * dc[j]
                rhs['relax_trace_fb'][j] += -(eps / Wi) * tr_dc * Q_mI[j]

        for ch in channels:
            for j in range(6):
                bud_y[ch] += frob_weights[j] * np.real(np.conj(dc_phys[n][j]) * rhs[ch][j])

    bud = {ch: float(np.sum(w * bud_y[ch]) / E_c_tot) for ch in channels}
    bud_sum = sum(bud.values())
    return dict(
        eigval=[float(eigval.real), float(eigval.imag)],
        budget=bud, budget_sum=bud_sum,
        budget_err=abs(bud_sum - float(eigval.real)),
        comp_fracs={name: float(E_comp[j] / E_c_tot) for j, name in enumerate(['cxx', 'cxy', 'cxz', 'cyy', 'cyz', 'czz'])},
        y_peak_Ec=float(y[np.argmax(E_c_y)]), y_mean_Ec=float(np.sum(w * y * E_c_y) / E_c_tot),
        y_peak_Eu=float(y[np.argmax(E_u_y)]), y_mean_Eu=float(np.sum(w * y * E_u_y) / max(E_u_tot, 1e-30)),
        ux_midplane_ratio=float(np.sqrt(E_ux_y[-1] / max(np.max(E_u_y), 1e-30))),
        uperp_midplane_ratio=float(np.sqrt(E_uperp_y[-1] / max(np.max(E_u_y), 1e-30))),
        u_perp_energy_frac=float(np.sum(w * E_uperp_y) / max(E_u_tot, 1e-30)),
    )
