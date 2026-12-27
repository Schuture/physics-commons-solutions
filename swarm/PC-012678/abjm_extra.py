"""Numerical checks on the restricted ABJM family of arXiv:2411.18396.

Continue the scalar on the same analytic square-root branch as exact_models.py.
Compare the reciprocal solutions at real-metric cuts, and extract metric and
scalar coefficients by Cauchy integrals. No global injectivity test is implied.
"""
import json
from pathlib import Path
import mpmath as mp

from exact_models import abjm_fields

mp.mp.dps = 50


def main():
    # 1. Exact shift identity rho -> rho + i*pi:
    # r(rho+i*pi) = tanh(rho/2 + i*pi/2) = coth(rho/2) = 1/r(rho)
    # Check: u(rho+i*pi) = -u(rho)
    c = mp.mpf('0.25')
    rho = mp.mpf('3.5')
    _, a1, p1, zz1 = abjm_fields(rho, c)
    _, a2, p2, zz2 = abjm_fields(rho + 1j * mp.pi, c)
    _, a_inv, p_inv, zz_inv = abjm_fields(rho, 1 / c)
    assert max(abs(a2/a_inv + 1), abs(zz2 - zz_inv), abs(p2 + p_inv)) < mp.mpf("1e-40")
    shift_id = {
        "c": "0.25", "rho": "3.5",
        "a_rho_plus_ipi_over_a_1overc": mp.nstr(a2 / a_inv, 20),
        "zz_rho_plus_ipi_minus_zz_1overc": mp.nstr(abs(zz2 - zz_inv), 10),
        "phi_rho_plus_ipi": mp.nstr(p2, 20),
        "phi_1overc": mp.nstr(p_inv, 20),
        "phi_diff_neg": mp.nstr(abs(p2 + p_inv), 10),
        "phi_diff_conj": mp.nstr(abs(p2 - mp.conj(p_inv)), 10),
        "note": "Under rho -> rho + i*pi, u -> -u: a_E -> -a_E(1/c), zz -> zz(1/c), varphi -> -varphi(1/c) on the analytic branch near u=0.",
    }

    # Compare the order-three coefficient in the two radial coordinates.
    def get_a_coeffs(c_val):
        # Exact formula for u*a_E(u)*2:
        #   F(u) = sqrt(1+c)*(1-u)*(1+u)*sqrt((1+u)^4 + c*(1-u)^4) / ((1+u)^2 + c*(1-u)^2)
        # Note F(0) = 1. Compute F(u) derivative coefficients in u using high-prec Taylor via Cauchy!
        r_rad = mp.mpf('0.05')
        def F(u):
            p, m = 1 + u, 1 - u
            return mp.sqrt(1 + c_val) * m * p * mp.sqrt(p**4 + c_val * m**4) / (p**2 + c_val * m**2)
        def G(u):
            # sqrt(-zz) = 4*sqrt(c)*u / ((1+u)^2 + c*(1-u)^2)
            return mp.sqrt(6) * mp.atan(4 * mp.sqrt(c_val) * u / ((1 + u)**2 + c_val * (1 - u)**2))
        N = 64
        coeffs_F = []
        coeffs_G = []
        for k in range(6):
            sF = sum(F(r_rad * mp.exp(2j * mp.pi * j / N)) * mp.exp(-2j * mp.pi * j * k / N) for j in range(N)) / (N * r_rad**k)
            sG = sum(G(r_rad * mp.exp(2j * mp.pi * j / N)) * mp.exp(-2j * mp.pi * j * k / N) for j in range(N)) / (N * r_rad**k)
            coeffs_F.append(mp.re(sF))
            coeffs_G.append(mp.re(sG))
        # Exact analytic prediction for c_3 in proper time w:
        # Let's also check via g_rr(u) = (1+c)*((1+u)^4+c*(1-u)^4)/((1+u)^2+c*(1-u)^2)^2
        def gr(u):
            p, m = 1 + u, 1 - u
            return mp.sqrt((1 + c_val) * (p**4 + c_val * m**4)) / (p**2 + c_val * m**2)
        coeffs_gr = [mp.re(sum(gr(r_rad * mp.exp(2j * mp.pi * j / N)) * mp.exp(-2j * mp.pi * j * k / N) for j in range(N)) / (N * r_rad**k)) for k in range(5)]
        # rho_p - rho = -int_0^u (sqrt(gr) - 1)/u du = -sum_{k>=1} (g_k/k) u^k
        # w = u * exp(sum (g_k/k) u^k) => u/w = 1 - g_2/2 w^2 - g_3/3 w^3 + ...
        # Note a_E(w)*2*w = F(u(w)) * (w/u(w))
        # Coeff of w^3 in F(u(w))*(w/u(w)) = F_3 + g_3/3!
        c3_w = coeffs_F[3] + coeffs_gr[3] / 3
        al_w = coeffs_G[1]  # bar_phi = al_w * w + be_w * w^2 + ...
        be_w = coeffs_G[2]
        # With phi=i*bar_phi, 9*c3_w = 2*alpha_bar*beta_bar.
        ward_res = 9 * c3_w - 2 * al_w * be_w
        assert abs(ward_res) < mp.mpf("1e-39")
        return {
            "c": mp.nstr(c_val, 10),
            "F_u2": mp.nstr(coeffs_F[2], 14),
            "F_u3": mp.nstr(coeffs_F[3], 14),
            "g_u2": mp.nstr(coeffs_gr[2], 14),
            "g_u3": mp.nstr(coeffs_gr[3], 14),
            "c3_proper_time": mp.nstr(c3_w, 16),
            "alpha_bar": mp.nstr(al_w, 16),
            "beta_bar": mp.nstr(be_w, 16),
            "ward_9c3_minus_2albe": mp.nstr(ward_res, 10),
        }

    coeff_checks = [get_a_coeffs(mp.mpf(cv)) for cv in ['0.25', '0.5', '1.0', '2.0', '4.0']]

    # At fixed b solve a_E = i b and keep the full complex scalar.
    fixed_b_scan = []
    for b_target in [mp.mpf('10.0'), mp.mpf('50.0')]:
        pts = []
        for cv in [mp.mpf(s) for s in ['0.1', '0.25', '0.5', '0.8', '1.0', '1.25', '2.0', '4.0', '10.0']]:
            # Solve a_E(t + i*y) = i * b_target
            t_g = mp.log(2 * b_target)
            y_g = mp.pi / 2
            eps = mp.mpf('1e-10')
            for _ in range(15):
                _, a, _, _ = abjm_fields(t_g + 1j * y_g, cv)
                f0, f1 = mp.re(a) / b_target, (mp.im(a) - b_target) / b_target
                if max(abs(f0), abs(f1)) < mp.mpf('1e-26'):
                    break
                _, at, _, _ = abjm_fields(t_g + eps + 1j * y_g, cv)
                _, ay, _, _ = abjm_fields(t_g + 1j * (y_g + eps), cv)
                J00, J10 = mp.re(at - a) / (eps * b_target), mp.im(at - a) / (eps * b_target)
                J01, J11 = mp.re(ay - a) / (eps * b_target), mp.im(ay - a) / (eps * b_target)
                det = J00 * J11 - J01 * J10
                t_g -= (J11 * f0 - J01 * f1) / det
                y_g -= (-J10 * f0 + J00 * f1) / det
            _, a, phi, _ = abjm_fields(t_g + 1j * y_g, cv)
            assert abs(a - 1j*b_target) < mp.mpf("1e-20")
            pts.append({
                "c": float(cv),
                "t": mp.nstr(t_g, 12),
                "y_minus_pi2": mp.nstr(y_g - mp.pi / 2, 10),
                "Re_phi": mp.nstr(mp.re(phi), 14),
                "Im_phi": mp.nstr(mp.im(phi), 10),
                "b_times_Re_phi": mp.nstr(b_target * mp.re(phi), 14),
            })
        fixed_b_scan.append({"b_target": float(b_target), "points": pts})

    # Examples with complex c. These are evaluations of the closed
    # formulas, with no assumption that the saddles contribute.
    complex_c = []
    for label, theta in [("theta=pi/3", mp.pi / 3), ("theta=2*pi/3", 2 * mp.pi / 3)]:
        cv = mp.exp(1j * theta)
        phi_B = 4 * mp.sqrt(6) * mp.sqrt(cv) / (1 + cv)
        I_susy = 4 * mp.pi**2 * (1 - cv) / (1 + cv)
        # Location of B: 1 + c*r^2 = 0 => r = i*exp(-i*theta/2) => rho = 2*atanh(i*exp(-i*theta/2))
        r_B = 1j * mp.exp(-1j * theta / 2)
        rho_B = 2 * mp.atanh(r_B)
        # Evaluate the EAdS fields at real rho=6.
        g6, a6, p6, _ = abjm_fields(mp.mpf('6.0'), cv)
        complex_c.append({
            "label": label,
            "theta": mp.nstr(theta, 12),
            "phi_B": mp.nstr(phi_B, 16),
            "I_susy_exact": mp.nstr(I_susy, 18),
            "rho_B_singularity": mp.nstr(rho_B, 16),
            "a_E_at_rho6": mp.nstr(a6, 16),
            "varphi_at_rho6": mp.nstr(p6, 16),
            "g_rhorho_at_rho6": mp.nstr(g6, 16),
            "tilde_chi_h_at_rho6": mp.nstr(2 * a6 * p6, 16),
        })

    out = {
        "shift_identity_rho_to_rho_plus_ipi": shift_id,
        "proper_time_fg_and_ward_identity": coeff_checks,
        "fixed_b_scan_real_c": fixed_b_scan,
        "complex_c_branch": complex_c,
    }
    path = Path(__file__).resolve().with_name("data_abjm_extra.json")
    path.write_text(json.dumps(out, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(f"Wrote {path}")
    print("\n=== Shift identity ===")
    print(" ", shift_id["a_rho_plus_ipi_over_a_1overc"], "zz diff:", shift_id["zz_rho_plus_ipi_minus_zz_1overc"],
          "phi+inv diff:", shift_id["phi_diff_neg"])
    print("\n=== Proper-time FG & Ward identity (9*c3 - 2*al_bar*be_bar = 0) ===")
    for r in coeff_checks:
        print(f"  c={r['c']:4s} F_u3={r['F_u3']:14s} c3_w={r['c3_proper_time']:14s} ward_res={r['ward_9c3_minus_2albe']}")
    print("\n=== Fixed b scan (real c) ===")
    for blk in fixed_b_scan:
        print(f"  b = {blk['b_target']}:")
        for p in blk["points"]:
            print(f"    c={p['c']:5.2f} t={p['t'][:9]:9s} dy={p['y_minus_pi2'][:11]:11s} Re(phi)={p['Re_phi'][:11]:11s} Im(phi)={p['Im_phi'][:11]}")
    print("\n=== Complex c branch ===")
    for r in complex_c:
        print(f"  {r['label']}: phi_B={r['phi_B'][:12]}, I_susy={r['I_susy_exact'][:16]}, rho_B={r['rho_B_singularity'][:18]}")


if __name__ == "__main__":
    main()
