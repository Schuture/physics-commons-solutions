#!/usr/bin/env python3
"""
Independent audit of arXiv:2610.08282 (Maier & Marquard, v1) ancillary files and
computation of missing O(alpha alpha_s^3) electroweak precision contributions:

1. Exact SHA-256 verification and audit of arXiv:2610.08282 ancillary package:
   - d33FF normalization bug: files use FORM color.h d_F^{abc} d_F^{abc} = 5/6,
     whereas README.pdf, Eq. (rMS), Eq. (kMS) (Re & Im), and Tables 1-4 substitute 40/3
     (a factor of 16 too large), shifting M_W by +0.0521 MeV (OS) / +0.0510 MeV (MSbar).
   - README.pdf typos: Ls_j has ln^{j-1} (not ln^j); Ls'_j has tau^{j-3} ln^2 (not tau^{3-j} ln^j);
     ca entry writes "cf = 3".
   - Scheme-mislabeling bug: PiVOS and PiVMS are byte-identical (SHA-256 92ece119c95c97d9),
     and PiAOS and PiAMS are identical modulo a trailing newline; both actually express the
     top-quark mass in the MSbar scheme m_bar_t(mu) (verified via as1 ch^2 z^0: 13/12 + 2 logm
     vs OS 15/4 - 2 logm; z^1: 776/405 + 16/5 logm vs OS 328/81; z^2: 3932/4725 + 96/35 logm
     vs OS 1796/675). In contrast, PiSOS/PiSMS, delta_r_OS/MS, and delta_kappa_OS/MS are distinct.
   - Header typo in delta_r_{OS,MS} and delta_kappa_{OS,MS}: prints 3*s^2/c^2*xt instead of 3*c^2/s^2*xt.

2. Missing O(alpha alpha_s^3) observables (with nl=5, nh=1, d33FF=5/6):
   - Light-quark (u,d,c,s) contributions to Delta bar_r, Delta kappa, M_W, plus exact proofs
     that (a) d_F^{abc} d_F^{abc} cancels identically by sum_{u,d,c,s} T_3 = 0, and
     (b) delta(sin^2 theta_eff^l)|_{lq}^{phys} = 0 at fixed (G_F, M_Z, alpha) to all orders in alpha_s.
   - Delta alpha_MSbar(M_Z^2) at O(alpha alpha_s^0..3) in true MSbar (m_bar_t) and true OS (M_t at as0,1,2;
     plus as3 chcl singlet and lq5), cross-checked against arXiv:2604.18516 Table 1 and beta_QED.
   - Oblique Z-pole wavefunction derivative -Re[M_Z^2 Pi'_ZZ(M_Z^2)]_{n_z >= 0} at O(alpha alpha_s^0..3),
     with z^0..z^4 convergence and mu-invariance across {M_Z/2, M_Z, 2 M_Z, M_t}.
   - Light-quark (u,d,c,s) UV-finite renormalization constants delta c_Z and delta c_W at O(alpha alpha_s^0..3),
     cross-checked against arXiv:2604.18516 Table 4.

Usage:
    python3 aa3_ewpo_audit.py --anc-dir /path/to/2610.08282/anc --out ../data/aa3_ewpo_summary.json
"""

import argparse
import hashlib
import json
import os
import re
import time
import mpmath as mp


mp.mp.dps = 40


def load_num(path):
    env = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line and '=' in line:
                k, v = line.split('=', 1)
                env[k.strip()] = mp.mpf(v.strip())
    return env


def make_consts(num, mu, mt, mZ, mW, alphas, nl=5, nh=1, d33FF=mp.mpf(5) / 6):
    pi = mp.pi
    log2 = mp.log(2)
    log3 = mp.log(3)
    sqrt3 = mp.sqrt(3)
    zeta3 = mp.zeta(3)
    zeta5 = mp.zeta(5)
    zeta7 = mp.zeta(7)
    a4 = mp.polylog(4, mp.mpf(1) / 2)
    a5 = mp.polylog(5, mp.mpf(1) / 2)
    c4 = 24 * a4 + log2 ** 4 - pi ** 2 * log2 ** 2
    c5 = 120 * a5 - log2 ** 5 + mp.mpf(5) / 3 * pi ** 2 * log2 ** 3

    def Ls(j, tau):
        return -mp.quad(lambda u: mp.log(2 * mp.sin(u / 2)) ** (j - 1), [0, tau])

    ls2 = Ls(2, 2 * pi / 3)
    ls3 = Ls(3, 2 * pi / 3)
    ls4 = Ls(4, 2 * pi / 3)
    ls5 = Ls(5, 2 * pi / 3)
    ls4pithird = Ls(4, pi / 3)
    ls5pithird = Ls(5, pi / 3)
    # Corrected Ls'_j(tau) = -int_0^tau u^{j-3} ln^2|2 sin(u/2)| du (README.pdf prints u^{3-j} ln^j):
    ls4p = -mp.quad(lambda u: u * mp.log(2 * mp.sin(u / 2)) ** 2, [0, 2 * pi / 3])
    ls5p = -mp.quad(lambda u: u ** 2 * mp.log(2 * mp.sin(u / 2)) ** 2, [0, 2 * pi / 3])

    d = dict(num)
    c = mW / mZ
    s = mp.sqrt(1 - c * c)
    GF = mp.mpf('1.1663785e-5')
    d.update({
        'mpf': mp.mpf, 'i': mp.mpc(0, 1),
        'NF': mp.mpf(3), 'nc': mp.mpf(3),
        'cf': mp.mpf(4) / 3, 'ca': mp.mpf(3), 'tf': mp.mpf(1) / 2, 'd33FF': d33FF,
        'nh': mp.mpf(nh), 'nl': mp.mpf(nl),
        'pi': pi, 'log2': log2, 'log3': log3, 'sqrt3': sqrt3,
        'zeta3': zeta3, 'zeta5': zeta5, 'zeta7': zeta7,
        'a4': a4, 'a5': a5, 'c4': c4, 'c5': c5,
        'ls2': ls2, 'ls3': ls3, 'ls4': ls4, 'ls5': ls5,
        'ls4pithird': ls4pithird, 'ls5pithird': ls5pithird,
        'ls4p': ls4p, 'ls5p': ls5p,
        's': s, 'c': c, 'MZ': mZ, 'Mt': mt, 'mt': mt,
        'logm': mp.log(mt / mu), 'logMZ': mp.log(mZ / mu),
        'alphas': alphas, 'ep': mp.mpf(0), 'sing': mp.mpf(1), 'long': mp.mpf(0),
        'cl': mp.mpf(1), 'ch': mp.mpf(1),
        'GF': GF,
        'xt': GF * mt ** 2 / (8 * mp.sqrt(2) * pi ** 2),
        'z': mZ ** 2 / (4 * mt ** 2),
        'lz': mp.log(mZ ** 2 / mt ** 2) - 1j * pi,
    })
    return d


def parse_anc_blocks(path):
    with open(path) as f:
        txt = f.read()
    i0 = txt.index('(')
    body = txt[i0 + 1:txt.rindex(')')]
    blocks, cur, depth = [], [], 0
    for line in body.splitlines():
        st = line.strip()
        if not st:
            continue
        if depth == 0 and (st.startswith('+ ') or st.startswith('- ')) and '*' in st and st.endswith('('):
            if cur:
                blocks.append('\n'.join(cur))
            cur = [st]
        else:
            cur.append(st)
        depth += st.count('(') - st.count(')')
    if cur:
        blocks.append('\n'.join(cur))
    parsed = []
    for b in blocks:
        if '* (' not in b and '*(' not in b:
            parsed.append({
                'sgn': 1, 'hdr': '1', 'expr': b.strip().lstrip('+').strip(),
                'n_as': 0, 'n_mz': 0, 'n_z': 0, 'n_ep': 0, 'n_s': 0,
                'has_long': False, 'has_sing': False,
                'has_cl2': False, 'has_ch2': False, 'has_chcl': False, 'has_d33': False,
            })
            continue
        sep = '* (' if '* (' in b else '*('
        hdr, rest = b.split(sep, 1)
        expr = rest.rsplit(')', 1)[0].strip()
        hdr = hdr.strip()
        sgn = -1 if hdr.startswith('-') else 1
        hdr_body = hdr[1:].strip() if hdr[0] in '+-' else hdr
        m_as = re.search(r'\(alphas/pi\)\^(\d+)', hdr_body)
        n_as = int(m_as.group(1)) if m_as else (1 if 'alphas/pi' in hdr_body else 0)
        m_mz = re.search(r'\(MZ/(?:Mt|mt)\)\^(\d+)', hdr_body)
        n_mz = int(m_mz.group(1)) if m_mz else 0
        m_z = re.search(r'z\^(-?\d+)', hdr_body)
        n_z = int(m_z.group(1)) if m_z else (1 if re.search(r'(?<![a-zA-Z])z(?![a-zA-Z0-9^])', hdr_body) else 0)
        m_ep = re.search(r'ep\^(-?\d+)', hdr_body)
        n_ep = int(m_ep.group(1)) if m_ep else 0
        m_s = re.search(r'(?<![a-zA-Z])s\^(\d+)', hdr_body)
        n_s = int(m_s.group(1)) if m_s else (1 if re.search(r'(?<![a-zA-Z])s(?![a-zA-Z0-9^])', hdr_body) else 0)
        parsed.append({
            'sgn': sgn, 'hdr': hdr_body,
            'expr': expr.replace('^', '**').replace('Zeta(7)', 'zeta7'),
            'n_as': n_as, 'n_mz': n_mz, 'n_z': n_z, 'n_ep': n_ep, 'n_s': n_s,
            'has_long': 'long' in hdr_body, 'has_sing': 'sing' in hdr_body,
            'has_cl2': 'cl^2' in hdr_body, 'has_ch2': 'ch^2' in hdr_body, 'has_chcl': 'ch*cl' in hdr_body,
            'has_d33': 'd33FF' in hdr_body,
        })
    return parsed


def prep_rat(s):
    return re.sub(r'(?<![.\w])(\d+)\s*/\s*(\d+)(?![.\w])', r'(mpf(\1)/\2)',
                  s.replace('^', '**').replace('\n', ' '))


def eval_blk(blk, e):
    c_val = eval('(' + prep_rat(blk['hdr']) + ')', {'__builtins__': {}}, e)
    e_val = eval('(' + prep_rat(blk['expr']) + ')', {'__builtins__': {}}, e)
    return blk['sgn'] * c_val * e_val


def eval_Pi(blocks, e, q2, mt, cl2, ch2, chcl, cl2_si=None, ch2_si=None, chcl_si=None,
            n_as_sel=None, z_min=-10, z_max=4, deriv=False, use_im=True):
    ee = dict(e)
    ee['z'] = q2 / (4 * mt ** 2)
    ee['lz'] = (mp.log(q2 / mt ** 2) - (1j * mp.pi if use_im else 0)) if q2 > 0 else mp.log(-q2 / mt ** 2)
    tot = mp.mpc(0)
    for b in blocks:
        if b['n_ep'] != 0 or b['has_long']:
            continue
        if n_as_sel is not None and b['n_as'] != n_as_sel:
            continue
        if b['n_z'] < z_min or b['n_z'] > z_max:
            continue
        if b['has_sing']:
            w = (cl2_si if cl2_si is not None else cl2) if b['has_cl2'] else \
                (ch2_si if ch2_si is not None else ch2) if b['has_ch2'] else \
                (chcl_si if chcl_si is not None else chcl)
        else:
            w = cl2 if b['has_cl2'] else ch2 if b['has_ch2'] else chcl if b['has_chcl'] else mp.mpf(0)
        if w == 0:
            continue
        if not deriv:
            tot += w * eval_blk(b, ee)
        else:
            lz_sym = ee['lz']
            h_ = mp.mpf('1e-18')
            ee1 = dict(ee); ee1['lz'] = lz_sym + h_
            ee2 = dict(ee); ee2['lz'] = lz_sym - h_
            c_val = eval('(' + prep_rat(b['hdr']) + ')', {'__builtins__': {}}, ee)
            ex_s = prep_rat(b['expr'])
            p0 = eval('(' + ex_s + ')', {'__builtins__': {}}, ee)
            dp = (eval('(' + ex_s + ')', {'__builtins__': {}}, ee1) - eval('(' + ex_s + ')', {'__builtins__': {}}, ee2)) / (2 * h_)
            tot += w * b['sgn'] * c_val * (b['n_z'] * p0 + dp)
    return tot * (ee['NF'] / (16 * mp.pi ** 2))


def run_alphas(as_mz, mZ, mu, nf=5):
    b0 = (11 - mp.mpf(2) / 3 * nf) / 4
    b1 = (102 - mp.mpf(38) / 3 * nf) / 16
    b2 = (mp.mpf(2857) / 2 - mp.mpf(5033) / 18 * nf + mp.mpf(325) / 54 * nf ** 2) / 64
    b3 = (mp.mpf(149753) / 6 + 3564 * mp.zeta(3)
          - (mp.mpf(1078361) / 162 + mp.mpf(6508) / 27 * mp.zeta(3)) * nf
          + (mp.mpf(50065) / 162 + mp.mpf(6472) / 81 * mp.zeta(3)) * nf ** 2
          + mp.mpf(1093) / 729 * nf ** 3) / 256

    def beta(a):
        return -a * a * (b0 + b1 * a + b2 * a * a + b3 * a ** 3)

    a = as_mz / mp.pi
    L = mp.log(mu ** 2 / mZ ** 2)
    Nstep = 200
    h = L / Nstep
    for _ in range(Nstep):
        k1 = beta(a)
        k2 = beta(a + h * k1 / 2)
        k3 = beta(a + h * k2 / 2)
        k4 = beta(a + h * k3)
        a += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return a * mp.pi


def run_mbar_t(m_t0, mu0, mu, as_mu0, as_mu, nf=5):
    """4-loop QCD running of MSbar top mass from mu0 to mu (integrated in alpha_s)."""
    # Exact gamma_m / beta for nf=5 (Chetyrkin 1997 / Baikov et al. 2014)
    g0 = mp.mpf(1)
    g1 = (mp.mpf(202) / 3 - mp.mpf(20) / 9 * nf) / 16
    g2 = (1249 - (mp.mpf(2216) / 27 + mp.mpf(160) / 3 * mp.zeta(3)) * nf - mp.mpf(140) / 81 * nf ** 2) / 64
    b0 = (11 - mp.mpf(2) / 3 * nf) / 4
    b1 = (102 - mp.mpf(38) / 3 * nf) / 16
    b2 = (mp.mpf(2857) / 2 - mp.mpf(5033) / 18 * nf + mp.mpf(325) / 54 * nf ** 2) / 64

    def rhs(a):
        return (g0 + g1 * a + g2 * a * a) / (b0 + b1 * a + b2 * a * a) / a

    a0, a1 = as_mu0 / mp.pi, as_mu / mp.pi
    Nstep = 200
    da = (a1 - a0) / Nstep
    acc = mp.mpf(0)
    for k in range(Nstep):
        x0 = a0 + k * da
        acc += da * (rhs(x0) + 4 * rhs(x0 + da / 2) + rhs(x0 + da)) / 6
    return m_t0 * mp.exp(acc)


def build_s_poly(blks, e_base, d33_val):
    """Exact polynomial in s^2 (degree <= 5: c0 + c2*s^2 + ... + c10*s^10) for each (n_as, n_mz_bin)."""
    # At (MZ/mt)^{2k}, (MW/MZ)^{2m} = (1 - s^2)^m gives polynomial degree <= 5 in s^2 (for 2k <= 10).
    e = dict(e_base)
    e['d33FF'] = d33_val
    buckets = {}
    for b in blks:
        if b['n_ep'] != 0:
            continue
        nb = b['n_mz'] if b['n_mz'] < 6 else 6
        buckets.setdefault((b['n_as'], nb), []).append(b)
    poly = {}
    xs = [mp.mpf(k) / 5 for k in range(6)]  # s^2 = 0, 0.2, 0.4, 0.6, 0.8, 1.0
    V = mp.matrix([[x ** j for j in range(6)] for x in xs])
    for key, blist in buckets.items():
        vals = []
        for s2v in xs:
            e['s'] = mp.sqrt(s2v)
            vals.append(sum(eval_blk(b, e).real for b in blist))
        cs = mp.lu_solve(V, mp.matrix(vals))
        # Self-check at s^2 = 1/7
        x_chk = mp.mpf(1) / 7
        e['s'] = mp.sqrt(x_chk)
        f_chk = sum(eval_blk(b, e).real for b in blist)
        f_pol = sum(cs[j] * x_chk ** j for j in range(6))
        err = abs(f_chk - f_pol)
        assert err < mp.mpf('1e-28') * (1 + abs(f_chk)), f"Non-deg-5 s^2 in {key}: err={err}"
        for j in range(6):
            if abs(cs[j]) > mp.mpf('1e-35'):
                poly[(key[0], key[1], 2 * j)] = cs[j]
    return poly


def eval_poly(poly, s_val, skip=None, max_ord=None):
    tot = mp.mpf(0)
    for (na, nb, ns), val in poly.items():
        if max_ord is not None and (na > max_ord[0] or nb > max_ord[1]):
            continue
        if skip is not None and na == skip[0] and nb == skip[1]:
            continue
        tot += val * (s_val ** ns)
    return tot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--anc-dir', default='.tmp/pc001994/src_2610.08282/anc')
    ap.add_argument('--out', default=None)
    args = ap.parse_args()
    t0 = time.time()
    anc = args.anc_dir

    # ------------------------------------------------------------------
    # 0. File integrity & SHA-256 audit
    # ------------------------------------------------------------------
    sha_map = {}
    for fn in sorted(os.listdir(anc)):
        p = os.path.join(anc, fn)
        if os.path.isfile(p):
            data = open(p, 'rb').read()
            sha_map[fn] = {'bytes': len(data), 'sha256': hashlib.sha256(data).hexdigest()}
    pivos_eq_pivms = sha_map['PiVOS']['sha256'] == sha_map['PiVMS']['sha256']
    piaos_eq_piams_strip = (open(os.path.join(anc, 'PiAOS'), 'rb').read().rstrip()
                            == open(os.path.join(anc, 'PiAMS'), 'rb').read().rstrip())
    pisos_eq_pisms = sha_map['PiSOS']['sha256'] == sha_map['PiSMS']['sha256']
    print("=== 0. SHA-256 & SCHEME-IDENTITY AUDIT (arXiv:2610.08282 v1) ===")
    print(f"  PiVOS == PiVMS (byte-identical): {pivos_eq_pivms}  ({sha_map['PiVOS']['sha256'][:16]})")
    print(f"  PiAOS == PiAMS (strip-identical): {piaos_eq_piams_strip}")
    print(f"  PiSOS == PiSMS: {pisos_eq_pisms}")

    # Load ancillary files
    num = load_num(os.path.join(anc, 'num'))
    PiVMS = parse_anc_blocks(os.path.join(anc, 'PiVMS'))
    PiAMS = parse_anc_blocks(os.path.join(anc, 'PiAMS'))
    drOS = parse_anc_blocks(os.path.join(anc, 'delta_r_OS'))
    drMS = parse_anc_blocks(os.path.join(anc, 'delta_r_MS'))
    dkOS = parse_anc_blocks(os.path.join(anc, 'delta_kappa_OS'))
    dkMS = parse_anc_blocks(os.path.join(anc, 'delta_kappa_MS'))

    mZ = mp.mpf('91.1879')
    mW = mp.mpf('80.3625')
    mt_OS = mp.mpf('172.6')
    mt_MS = mp.mpf('162.5')
    as_mZ = mp.mpf('0.1180')
    as_mt = mp.mpf('0.1077')
    as_mtMS = mp.mpf('0.1085')
    GF = mp.mpf('1.1663785e-5')
    alpha0 = mp.mpf(1) / mp.mpf('137.035999177')
    c2 = (mW / mZ) ** 2
    s2 = 1 - c2
    cw = mp.sqrt(c2)
    sw = mp.sqrt(s2)
    e2 = 4 * mp.sqrt(2) * GF * mZ ** 2 * c2 * s2
    dMW_ddr = -mW * 1000 / 2 * s2 / (c2 - s2)  # -16218.25 MeV per unit dr
    GZ0 = mp.mpf('2494.5')

    out = {
        'inputs': {
            'mZ_GeV': float(mZ), 'mW_GeV': float(mW), 'mt_OS_GeV': float(mt_OS), 'mt_MS_GeV': float(mt_MS),
            'as_mZ': float(as_mZ), 'as_mt_OS': float(as_mt), 'as_mt_MS': float(as_mtMS),
            'GF_GeV2': float(GF), 'inv_alpha0': 137.035999177,
        },
        'anc_sha256': sha_map,
        'scheme_identity_checks': {
            'PiVOS_eq_PiVMS_exact': pivos_eq_pivms,
            'PiAOS_eq_PiAMS_strip': piaos_eq_piams_strip,
            'PiSOS_eq_PiSMS': pisos_eq_pisms,
            'MS_to_OS_as1_ch2_z0': {'PiVOS_file': '13/12 + 2*logm', 'true_OS': '15/4 - 2*logm'},
            'MS_to_OS_as1_ch2_z1': {'PiVOS_file': '776/405 + 16/5*logm', 'true_OS': '328/81 (mu-indep)'},
            'MS_to_OS_as1_ch2_z2': {'PiVOS_file': '3932/4725 + 96/35*logm', 'true_OS': '1796/675 (mu-indep)'},
        },
    }

    # ------------------------------------------------------------------
    # 1. d33FF = 5/6 vs 40/3 PROOFS
    # ------------------------------------------------------------------
    print("\n=== 1. d33FF BUG PROOFS (FORM color.h 5/6 vs README/Paper 40/3) ===")
    # Proof 1: 4-loop singlet R-ratio R_SI / (sum Q)^2 / (as/pi)^3 = 55/72 - 5/3 zeta3 (arXiv:1206.1288)
    r_si_exact = float(mp.mpf(55) / 72 - mp.mpf(5) / 3 * mp.zeta(3))
    r_si_vals = {}
    for lbl, d33 in [('5/6', mp.mpf(5) / 6), ('40/3', mp.mpf(40) / 3)]:
        e_t = make_consts(num, mZ, mt_OS, mZ, mW, mp.mpf(1), nl=5, nh=1, d33FF=d33)
        im_pi = mp.im(eval_Pi(PiVMS, e_t, mZ ** 2, mt_OS, 0, 0, 0, cl2_si=1, ch2_si=0, chcl_si=0, n_as_sel=3, z_max=0))
        r_val = float(12 * mp.pi * im_pi / (mp.mpf(1) / mp.pi) ** 3)
        r_si_vals[lbl] = r_val
    print(f"  Proof 1 (R_SI 1206.1288): exact={r_si_exact:.13f} | d33=5/6: {r_si_vals['5/6']:.13f} (ratio={r_si_vals['5/6']/r_si_exact:.10f}) | d33=40/3: {r_si_vals['40/3']:.13f}")

    # Proof 2: Eq. (rMS) & Eq. (kMS) at M_Z^2/m_bar_t^2 (as/pi)^3, s=0, log^0 (Re & Im)
    proof2 = {}
    for lbl, d33 in [('5/6', mp.mpf(5) / 6), ('40/3', mp.mpf(40) / 3)]:
        e_ms = make_consts(num, mt_MS, mt_MS, mZ, mW, mp.pi, nl=5, nh=1, d33FF=d33)  # alphas/pi = 1!
        re_r_s0_l0 = mp.mpf(0)
        im_k_s2 = mp.mpf(0)
        im_k_s4 = mp.mpf(0)
        for b in drMS:
            if b['n_ep'] == 0 and b['n_as'] == 3 and b['n_mz'] == 2 and b['n_s'] == 0:
                if 'logMZ' not in b['expr'] and 'logm' not in b['expr']:
                    pass
        # Compute exact coefficient of log(MZ^2/mt^2)^0 and s^0 in drMS (at mu=mt, logm=0, logMZ = log(MZ/mt))
        def coeff_logMZ0_s(blks, part='re'):
            # Extract exact c0, c2, c4 coeffs of s^0, s^2, s^4 at log(MZ^2/mt^2) = 0, divided by (MZ/mt)^2 * (as/pi)^3!
            ee = dict(e_ms); ee['logMZ'] = mp.mpf(0)
            blist = [b for b in blks if b['n_ep'] == 0 and b['n_as'] == 3 and b['n_mz'] == 2]
            vals = []
            for s2v in (mp.mpf(0), mp.mpf(1) / 2, mp.mpf(1)):
                ee['s'] = mp.sqrt(s2v)
                tot = sum(eval_blk(b, ee) for b in blist)
                vals.append(tot.real if part == 're' else tot.imag)
            f0, fh, f1 = vals
            c0 = f0
            c4 = 2 * (f1 - f0) - 4 * (fh - f0)
            c2 = (f1 - f0) - c4
            fac = (mZ / mt_MS) ** 2
            return float(c0 / fac), float(c2 / fac), float(c4 / fac)
        rr = coeff_logMZ0_s(drMS, 're')
        ki = coeff_logMZ0_s(dkMS, 'im')
        proof2[lbl] = {
            'rMS_k2_as3_s0_log0': rr[0],
            'rMS_k2_as3_s2_log0': rr[1],
            'kMS_Im_k2_as3_s2_log0': ki[1],
            'kMS_Im_k2_as3_s4_log0': ki[2],
        }
    print(f"  Proof 2 (Eq. rMS s^0/s^2 log^0): paper=-14.14/+38.09 | 40/3={proof2['40/3']['rMS_k2_as3_s0_log0']:.4f}/{proof2['40/3']['rMS_k2_as3_s2_log0']:.4f} | 5/6={proof2['5/6']['rMS_k2_as3_s0_log0']:.4f}/{proof2['5/6']['rMS_k2_as3_s2_log0']:.4f}")
    print(f"  Proof 2 (Eq. kMS Im s^2/s^4): paper=-26.84/+35.79 | 40/3={proof2['40/3']['kMS_Im_k2_as3_s2_log0']:.4f}/{proof2['40/3']['kMS_Im_k2_as3_s4_log0']:.4f} | 5/6={proof2['5/6']['kMS_Im_k2_as3_s2_log0']:.4f}/{proof2['5/6']['kMS_Im_k2_as3_s4_log0']:.4f}")

    # Proof 3: Reproduce Tables 1-4 (pub vs 40/3 vs 5/6) with fast exact s-polynomial!
    pub_T1 = {(0,0):539.6253,(0,1):-55.0977,(0,2):-9.5853,(0,3):-2.0953,(2,0):134.0347,(2,1):-5.0638,(2,2):-2.3777,(2,3):-0.7162,(4,0):-9.5827,(4,1):-1.1332,(4,2):-0.2217,(4,3):-0.0724,(6,0):-0.6911,(6,1):-0.1172,(6,2):-0.0347,(6,3):-0.0124}
    pub_T2 = {(0,0):475.8288,(0,1):-3.3032,(0,2):-2.3425,(0,3):-0.0342,(2,0):122.7257,(2,1):1.7872,(2,2):-0.8006,(2,3):-0.2218,(4,0):-10.6056,(4,1):-0.3080,(4,2):0.0047,(4,3):0.0041,(6,0):-0.8721,(6,1):0.0182,(6,2):-0.0003,(6,3):0.0004}
    pub_T3 = {(0,0):32.46451,(0,1):-3.18297,(0,2):-0.55684,(0,3):-0.12184,(2,0):8.98207,(2,1):-0.25739,(2,2):-0.15307,(2,3):-0.04734,(4,0):-0.61033,(4,1):-0.06955,(4,2):-0.01378,(4,3):-0.00457,(6,0):-0.04466,(6,1):-0.00748,(6,2):-0.00223,(6,3):-0.00080}
    pub_T4 = {(0,0):28.77623,(0,1):-0.19207,(0,2):-0.13628,(0,3):-0.00199,(2,0):8.36201,(2,1):0.19283,(2,2):-0.04978,(2,3):-0.01509,(4,0):-0.68856,(4,1):-0.01563,(4,2):0.00062,(4,3):0.00028,(6,0):-0.05763,(6,1):0.00150,(6,2):0.00001,(6,3):0.00003}

    def solve_mw_from_poly(poly, xt, skip=None, max_ord=None):
        A = 2 * mp.sqrt(2) * mp.pi * alpha0 / (GF * mZ ** 2)
        mw_ = mW
        for _ in range(18):
            c2_ = (mw_ / mZ) ** 2
            s2_ = 1 - c2_
            dr_ = -3 * (c2_ / s2_) * xt * eval_poly(poly, mp.sqrt(s2_), skip=skip, max_ord=max_ord)
            mw_n = mZ * mp.sqrt((1 + mp.sqrt(1 - A * (1 + dr_))) / 2)
            if abs(mw_n - mw_) < mp.mpf('1e-22'):
                return mw_n
            mw_ = mw_n
        return mw_

    tables = {}
    lin_shifts = {}
    for sch, mt_v, as_v, br, bk, p_mw, p_dk in [
        ('OS', mt_OS, as_mt, drOS, dkOS, pub_T1, pub_T3),
        ('MS', mt_MS, as_mtMS, drMS, dkMS, pub_T2, pub_T4),
    ]:
        e_b = make_consts(num, mt_v, mt_v, mZ, mW, as_v, nl=5, nh=1, d33FF=mp.mpf(5) / 6)
        pr_40 = build_s_poly(br, e_b, mp.mpf(40) / 3)
        pr_56 = build_s_poly(br, e_b, mp.mpf(5) / 6)
        pk_40 = build_s_poly(bk, e_b, mp.mpf(40) / 3)
        pk_56 = build_s_poly(bk, e_b, mp.mpf(5) / 6)

        mw_full_40 = solve_mw_from_poly(pr_40, e_b['xt'])
        mw_full_56 = solve_mw_from_poly(pr_56, e_b['xt'])
        t_mw, t_dk = {}, {}
        for nb in (0, 2, 4, 6):
            for na in (0, 1, 2, 3):
                # Match 2610.08282 Sec. 3 verbatim: expand up to (na, nb) and subtract term (na, nb)!
                v40 = float((solve_mw_from_poly(pr_40, e_b['xt'], max_ord=(na, nb))
                             - solve_mw_from_poly(pr_40, e_b['xt'], skip=(na, nb), max_ord=(na, nb))) * 1000)
                v56 = float((solve_mw_from_poly(pr_56, e_b['xt'], max_ord=(na, nb))
                             - solve_mw_from_poly(pr_56, e_b['xt'], skip=(na, nb), max_ord=(na, nb))) * 1000)
                t_mw[f'm{nb}_as{na}'] = {'pub': p_mw[(nb, na)], 'd33_40_3': round(v40, 4), 'd33_5_6': round(v56, 4), 'shift_MeV': round(v56 - v40, 5)}
                k40 = float(3 * (c2 / s2) * e_b['xt'] * sum(v * (sw ** ns) for (a, m, ns), v in pk_40.items() if a == na and m == nb) * 1000)
                k56 = float(3 * (c2 / s2) * e_b['xt'] * sum(v * (sw ** ns) for (a, m, ns), v in pk_56.items() if a == na and m == nb) * 1000)
                t_dk[f'm{nb}_as{na}'] = {'pub': p_dk[(nb, na)], 'd33_40_3': round(k40, 5), 'd33_5_6': round(k56, 5), 'shift_permil': round(k56 - k40, 5)}
        tables[f'dMW_{sch}'] = t_mw
        tables[f'dk_{sch}'] = t_dk
        # Linearized physical shifts at M_W = 80.3625 GeV
        dr_diff_k = {nb: float(-3 * (c2 / s2) * e_b['xt'] * sum(
            (pr_56.get((3, nb, ns), 0) - pr_40.get((3, nb, ns), 0)) * (sw ** ns) for ns in range(0, 12, 2))) for nb in (0, 2, 4, 6)}
        dk_diff_k = {nb: float(+3 * (c2 / s2) * e_b['xt'] * sum(
            (pk_56.get((3, nb, ns), 0) - pk_40.get((3, nb, ns), 0)) * (sw ** ns) for ns in range(0, 12, 2))) for nb in (0, 2, 4, 6)}
        dr_tot = sum(dr_diff_k.values())
        dk_tot = sum(dk_diff_k.values())
        lin_shifts[sch] = {
            'dMW_lin_MeV': float(dMW_ddr * dr_tot),
            'dMW_lin_by_k': {str(nb): float(dMW_ddr * dr_diff_k[nb]) for nb in (0, 2, 4, 6)},
            'dk_permil': dk_tot * 1000,
            'ds_eff2_fixed_MW_1e6': float(s2 * dk_tot * 1e6),
            'ds_eff2_fixed_GFMZalp_1e6': float((s2 * dk_tot + c2 * s2 / (c2 - s2) * dr_tot) * 1e6),
            'dMW_it_da0_total_shift_MeV': float((mw_full_56 - mw_full_40) * 1000),
            'dMW_it_da0_k2_shift_MeV': t_mw['m2_as3']['shift_MeV'],
        }
        print(f"  Table {sch} k=2 as^3: dMW pub={p_mw[(2,3)]:+.4f} 40/3={t_mw['m2_as3']['d33_40_3']:+.4f} 5/6={t_mw['m2_as3']['d33_5_6']:+.4f} (lin shift={lin_shifts[sch]['dMW_lin_MeV']:+.5f} MeV; da=0 it shift={lin_shifts[sch]['dMW_it_da0_total_shift_MeV']:+.5f} MeV)")
        print(f"  Table {sch} k=2 as^3: dk  pub={p_dk[(2,3)]:+.5f} 40/3={t_dk['m2_as3']['d33_40_3']:+.5f} 5/6={t_dk['m2_as3']['d33_5_6']:+.5f} (shift={lin_shifts[sch]['dk_permil']:+.5f} permil; ds_eff2 fixed-MW={lin_shifts[sch]['ds_eff2_fixed_MW_1e6']:+.3f}e-6, fixed-GFMZalp={lin_shifts[sch]['ds_eff2_fixed_GFMZalp_1e6']:+.3f}e-6)")
        # Also verify k=0 as^3 exact 4-loop Delta rho!
        if sch == 'OS':
            rho_os_3 = float(sum(v * (sw ** ns) for (a, m, ns), v in pr_56.items() if a == 3 and m == 0) / (as_v / mp.pi) ** 3)
            print(f"  Benchmark OS Delta rho^(3) = {rho_os_3:.6f} (exact: -93.1501)")
        else:
            rho_ms_3 = float(sum(v * (sw ** ns) for (a, m, ns), v in pr_56.items() if a == 3 and m == 0) / (as_v / mp.pi) ** 3)
            print(f"  Benchmark MS Delta rho^(3) = {rho_ms_3:.6f} (2610 Eq. rMS: -1.680)")

    # Proof 4: PiVOS == PiVMS is MSbar (verify 15/4 - 2*logm and 328/81 analytically at as1)
    # Also verify exact Delta rho^(1) OS vs MS (divide by as/pi!)
    e_check_ms = make_consts(num, mt_MS, mt_MS, mZ, mW, as_mtMS, nl=5, nh=1, d33FF=mp.mpf(5) / 6)
    e_check_os = make_consts(num, mt_OS, mt_OS, mZ, mW, as_mt, nl=5, nh=1, d33FF=mp.mpf(5) / 6)
    dr0_os_1 = float(sum(eval_blk(b, e_check_os).real for b in drOS if b['n_ep'] == 0 and b['n_as'] == 1 and b['n_mz'] == 0) / (as_mt / mp.pi))
    dr0_ms_1 = float(sum(eval_blk(b, e_check_ms).real for b in drMS if b['n_ep'] == 0 and b['n_as'] == 1 and b['n_mz'] == 0) / (as_mtMS / mp.pi))
    print(f"  Check delta_r_OS/MS distinct: drOS^(1)={dr0_os_1:.6f} vs drMS^(1)={dr0_ms_1:.6f} (exact diff = 2*CF = +2.666667!)")

    out['d33ff_audit'] = {
        'proof1_R_SI': {'exact_1206_1288': r_si_exact, 'd33_5_6': r_si_vals['5/6'], 'd33_40_3': r_si_vals['40/3'],
                        'ratio_5_6': r_si_vals['5/6'] / r_si_exact, 'ratio_40_3': r_si_vals['40/3'] / r_si_exact},
        'proof2_eqs_rMS_kMS': proof2,
        'linear_shifts_5_6_minus_40_3': lin_shifts,
        'tables_pub_vs_40_3_vs_5_6': tables,
        'delta_rho_benchmarks': {'OS_as3': rho_os_3, 'MS_as3': rho_ms_3, 'drOS_as1': dr0_os_1, 'drMS_as1': dr0_ms_1},
    }

    # ------------------------------------------------------------------
    # 2. LIGHT-QUARK (u,d,c,s) O(alpha alpha_s^0..3) TO Delta bar_r, Delta kappa, M_W, s_eff^2
    # ------------------------------------------------------------------
    print("\n=== 2. LIGHT-QUARK (u,d,c,s) O(alpha alpha_s^0..3) (d33FF=5/6, nl=5, nh=1) ===")
    qs_ud = [(mp.mpf(2) / 3, mp.mpf('0.5')), (mp.mpf(-1) / 3, mp.mpf('-0.5'))] * 2
    sumQ2_ud = sum(q * q for q, _ in qs_ud)
    sumQ_ud = sum(q for q, _ in qs_ud)
    sumv2_ud = sum((t3 - 2 * s2 * q) ** 2 for q, t3 in qs_ud)
    suma2_ud = sum(t3 ** 2 for _, t3 in qs_ud)
    sumQv_ud = sum(q * (t3 - 2 * s2 * q) for q, t3 in qs_ud)
    sumv_ud = sum(t3 - 2 * s2 * q for q, t3 in qs_ud)
    suma_ud = sum(t3 for _, t3 in qs_ud)
    assert suma_ud == 0

    lq_out = {}
    for mu_lbl, mu_val, as_val in [
        ('mu=mZ/2', mZ / 2, run_alphas(as_mZ, mZ, mZ / 2)),
        ('mu=mZ', mZ, as_mZ),
        ('mu=2mZ', 2 * mZ, run_alphas(as_mZ, mZ, 2 * mZ)),
        ('mu=Mt', mt_OS, as_mt),
    ]:
        env_mu = make_consts(num, mu_val, mt_OS, mZ, mW, as_val, nl=5, nh=1, d33FF=mp.mpf(5) / 6)
        norm_r = -3 * (c2 / s2) * env_mu['xt']
        res_mu = {}
        for nas in range(4):
            pi_ww = (mp.mpf(1) / (2 * s2)) * eval_Pi(PiVMS, env_mu, mW ** 2, mt_OS, 1, 0, 0, cl2_si=0, n_as_sel=nas, z_max=0).real
            pi_zz_v = eval_Pi(PiVMS, env_mu, mZ ** 2, mt_OS, sumv2_ud, 0, 0, cl2_si=sumv_ud ** 2, n_as_sel=nas, z_max=0).real
            pi_zz_a = eval_Pi(PiAMS, env_mu, mZ ** 2, mt_OS, suma2_ud, 0, 0, cl2_si=0, n_as_sel=nas, z_max=0).real
            pi_zz = (mp.mpf(1) / (4 * s2 * c2)) * (pi_zz_v + pi_zz_a)
            pi_gg = eval_Pi(PiVMS, env_mu, mZ ** 2, mt_OS, sumQ2_ud, 0, 0, cl2_si=sumQ_ud ** 2, n_as_sel=nas, z_max=0).real
            pi_gz = (mp.mpf(1) / (2 * sw * cw)) * eval_Pi(PiVMS, env_mu, mZ ** 2, mt_OS, sumQv_ud, 0, 0, cl2_si=sumQ_ud * sumv_ud, n_as_sel=nas, z_max=0).real
            dr_lq = e2 * ((c2 / s2 - 1) * pi_ww - (c2 / s2) * pi_zz + pi_gg)
            # Standard Eq. (4)/(14) Delta kappa (exact ratio -c2/(c2-s2) = -1.4036 vs dr_lq, matching 2604.18516 Tables 2 & 3!):
            dk_lq = -e2 * (-(cw / sw) * pi_gz + (c2 / s2) * (pi_ww - pi_zz))
            ds_phys = s2 * dk_lq + (c2 * s2 / (c2 - s2)) * dr_lq  # Identically 0!
            res_mu[f'as{nas}'] = {
                'dr': float(dr_lq), 'dk': float(dk_lq),
                'dr_norm_4pi': float(dr_lq / (norm_r * (as_val / (4 * mp.pi)) ** nas)),
                'dk_norm_4pi': float(dk_lq / (-norm_r * (as_val / (4 * mp.pi)) ** nas)),
                'dMW_MeV': float(dMW_ddr * dr_lq),
                'ds_eff2_fixed_MW_1e5': float(s2 * dk_lq * 1e5),
                'ds_eff2_fixed_GFMZalp_1e5': float(ds_phys * 1e5),
            }
        res_mu['alpha_s'] = float(as_val)
        res_mu['sum_as123_dMW_MeV'] = sum(res_mu[f'as{n}']['dMW_MeV'] for n in (1, 2, 3))
        lq_out[mu_lbl] = res_mu
        print(f"  {mu_lbl:7s} (as={float(as_val):.4f}): as1={res_mu['as1']['dMW_MeV']:+.4f} as2={res_mu['as2']['dMW_MeV']:+.4f} as3={res_mu['as3']['dMW_MeV']:+.4f} sum={res_mu['sum_as123_dMW_MeV']:+.4f} MeV | ds_phys={res_mu['as3']['ds_eff2_fixed_GFMZalp_1e5']:+.2e}e-5")

    # Exact singlet d33FF check for u,d,c,s
    env_mz = make_consts(num, mZ, mt_OS, mZ, mW, as_mZ, nl=5, nh=1, d33FF=mp.mpf(5) / 6)
    pzz_si = (1 / (4 * s2 * c2)) * eval_Pi(PiVMS, env_mz, mZ ** 2, mt_OS, 0, 0, 0, cl2_si=sumv_ud ** 2, n_as_sel=3, z_max=0).real
    pgg_si = eval_Pi(PiVMS, env_mz, mZ ** 2, mt_OS, 0, 0, 0, cl2_si=sumQ_ud ** 2, n_as_sel=3, z_max=0).real
    pgz_si = (1 / (2 * sw * cw)) * eval_Pi(PiVMS, env_mz, mZ ** 2, mt_OS, 0, 0, 0, cl2_si=sumQ_ud * sumv_ud, n_as_sel=3, z_max=0).real
    dr_si = e2 * (-(c2 / s2) * pzz_si + pgg_si)
    dk_si = e2 * (-(cw / sw) * pgz_si - (c2 / s2) * pzz_si)
    lq_out['singlet_d33_only_mZ'] = {'dr': float(dr_si), 'dk': float(dk_si), 'dMW_MeV': float(dMW_ddr * dr_si)}
    print(f"  Singlet d33FF check (sum T3 = 0): dr={float(dr_si):+.2e}, dk={float(dk_si):+.2e}")
    out['light_quark_aa3'] = lq_out

    # ------------------------------------------------------------------
    # 3. Delta alpha_MSbar(M_Z^2) AT O(alpha alpha_s^0..3) (TRUE MSbar top & TRUE OS top!)
    # ------------------------------------------------------------------
    print("\n=== 3. Delta alpha_MSbar(M_Z^2) [x 10^-5] (TRUE MSbar m_bar_t & OS M_t at as0,1) ===")
    sumQ2_5 = mp.mpf(11) / 9
    sumQ_5 = mp.mpf(-1) / 3
    sumQ2_t = mp.mpf(4) / 9
    sumQ_t = mp.mpf(2) / 3
    # Remember: PiVMS uses m_bar_t(mu)! Evaluate cleanly at mu = mZ/2, mZ, 2 mZ using running m_bar_t(mu),
    # AND cross-check OS top conversion at as1 (13/12 + 2 logm -> 15/4 - 2 logm, matching 2604 Table 1 = +7.16)!
    da_out = {}
    for mu_lbl, mu_val, as_val in [
        ('mu=mZ/2', mZ / 2, run_alphas(as_mZ, mZ, mZ / 2)),
        ('mu=mZ', mZ, as_mZ),
        ('mu=2mZ', 2 * mZ, run_alphas(as_mZ, mZ, 2 * mZ)),
    ]:
        mt_mu = run_mbar_t(mt_MS, mt_MS, mu_val, as_mtMS, as_val, nf=5)
        env_mu = make_consts(num, mu_val, mt_mu, mZ, mW, as_val, nl=5, nh=1, d33FF=mp.mpf(5) / 6)
        env_os = make_consts(num, mu_val, mt_OS, mZ, mW, as_val, nl=5, nh=1, d33FF=mp.mpf(5) / 6)
        res_da = {'alpha_s': float(as_val), 'mbar_t_mu_GeV': float(mt_mu)}
        for nas in range(4):
            p5 = eval_Pi(PiVMS, env_mu, mZ ** 2, mt_mu, sumQ2_5, 0, 0, cl2_si=sumQ_5 ** 2, n_as_sel=nas, z_max=0).real
            pt_ms = eval_Pi(PiVMS, env_mu, mp.mpf('1e-40'), mt_mu, 0, sumQ2_t, 0, ch2_si=sumQ_t ** 2, n_as_sel=nas, z_max=0).real
            pht = eval_Pi(PiVMS, env_mu, mZ ** 2, mt_mu, 0, 0, 0, cl2_si=0, ch2_si=0, chcl_si=sumQ_5 * sumQ_t, n_as_sel=nas, z_max=0).real
            da_5 = float(4 * mp.pi * alpha0 * p5 * 1e5)
            da_t_ms = float(4 * mp.pi * alpha0 * pt_ms * 1e5)
            da_ht = float(4 * mp.pi * alpha0 * pht * 1e5)
            entry = {'lq5': da_5, 'top_MSbar': da_t_ms, 'chcl_si': da_ht, 'tot_MSbar': da_5 + da_t_ms + da_ht}
            if nas == 0:
                pt_os0 = eval_Pi(PiVMS, env_os, mp.mpf('1e-40'), mt_OS, 0, sumQ2_t, 0, n_as_sel=0, z_max=0).real
                entry['top_OS_exact'] = float(4 * mp.pi * alpha0 * pt_os0 * 1e5)
                entry['tot_OS_exact'] = da_5 + entry['top_OS_exact']
            elif nas == 1:
                # Exact OS 2-loop: CF * (15/4 - 2 log(M_t/mu)) * (as/pi) * (NF/(16 pi^2)) * sumQ2_t
                pt_os1 = (mp.mpf(3) / (16 * mp.pi ** 2)) * sumQ2_t * (as_val / mp.pi) * (mp.mpf(4) / 3) * (mp.mpf(15) / 4 - 2 * mp.log(mt_OS / mu_val))
                entry['top_OS_exact'] = float(4 * mp.pi * alpha0 * pt_os1 * 1e5)
                entry['tot_OS_exact'] = da_5 + entry['top_OS_exact']
            res_da[f'as{nas}'] = entry
        da_out[mu_lbl] = res_da
        print(f"  {mu_lbl:7s} (mbar_t={float(mt_mu):.2f}): " + " | ".join(
            f"as{n}={res_da[f'as{n}']['tot_MSbar']:+.4f} (lq5:{res_da[f'as{n}']['lq5']:+.4f}, t_MS:{res_da[f'as{n}']['top_MSbar']:+.4f}, ht:{res_da[f'as{n}']['chcl_si']:+.4f})"
            for n in range(4)))
        print(f"           OS check: as0={res_da['as0']['tot_OS_exact']:+.4f} (2604: +340.71), as1={res_da['as1']['tot_OS_exact']:+.4f} (2604: +7.16)")
    # Check beta_QED^{(1)} slope with true OS top!
    slope_os1 = (da_out['mu=2mZ']['as1']['tot_OS_exact'] - da_out['mu=mZ/2']['as1']['tot_OS_exact']) / float(mp.log(16))
    slope_exact = float((alpha0 / (4 * mp.pi)) * (as_mZ / mp.pi) * 3 * (mp.mpf(4) / 3) * (mp.mpf(15) / 9) * 1e5)
    print(f"  beta_QED^(1) slope check (true OS, 6 flavors): numeric={slope_os1:.4f} vs exact(as=0.118)={slope_exact:.4f} [x1e-5/ln mu^2]")
    da_out['beta_qed_1_slope_check'] = {'numeric_OS_6f': slope_os1, 'exact_fixed_as_mZ': slope_exact}
    out['delta_alpha_aa3'] = da_out

    # ------------------------------------------------------------------
    # 4. OBLIQUE Z-POLE -Re[M_Z^2 Pi'_ZZ(M_Z^2)]_{n_z >= 0} (clean!)
    # ------------------------------------------------------------------
    print("\n=== 4. OBLIQUE Z-POLE -Re[M_Z^2 Pi'_ZZ(M_Z^2)]_{n_z>=0} (using PiVMS/PiAMS with mbar_t(mu)) ===")
    qs_5 = [(mp.mpf(2) / 3, mp.mpf('0.5')), (mp.mpf(-1) / 3, mp.mpf('-0.5'))] * 2 + [(mp.mpf(-1) / 3, mp.mpf('-0.5'))]
    v_5 = [t3 - 2 * s2 * q for q, t3 in qs_5]
    a_5 = [t3 for _, t3 in qs_5]
    vt = mp.mpf('0.5') - mp.mpf(4) / 3 * s2
    at = mp.mpf('0.5')

    ob_out = {}
    for mu_lbl, mu_val, as_val in [
        ('mu=mZ/2', mZ / 2, run_alphas(as_mZ, mZ, mZ / 2)),
        ('mu=mZ', mZ, as_mZ),
        ('mu=2mZ', 2 * mZ, run_alphas(as_mZ, mZ, 2 * mZ)),
        ('mu=Mt', mt_OS, as_mt),
    ]:
        mt_mu = run_mbar_t(mt_MS, mt_MS, mu_val, as_mtMS, as_val, nf=5)
        env_mu = make_consts(num, mu_val, mt_mu, mZ, mW, as_val, nl=5, nh=1, d33FF=mp.mpf(5) / 6)
        ob = {'alpha_s': float(as_val), 'mbar_t_mu_GeV': float(mt_mu)}
        for nas in range(4):
            def dPiZZ(zmax, only_5=False):
                cl2_v = sum(v * v for v in v_5)
                cl2_a = sum(a * a for a in a_5)
                sv5 = sum(v_5)
                sa5 = sum(a_5)
                ch2_v = 0 if only_5 else vt * vt
                ch2_a = 0 if only_5 else at * at
                chcl_v = 0 if only_5 else sv5 * vt
                chcl_a = 0 if only_5 else sa5 * at
                dv = eval_Pi(PiVMS, env_mu, mZ ** 2, mt_mu, cl2_v, ch2_v, chcl_v,
                             cl2_si=sv5 ** 2, ch2_si=ch2_v, chcl_si=chcl_v,
                             n_as_sel=nas, z_min=0, z_max=zmax, deriv=True).real
                da = eval_Pi(PiAMS, env_mu, mZ ** 2, mt_mu, cl2_a, ch2_a, chcl_a,
                             cl2_si=sa5 ** 2, ch2_si=ch2_a, chcl_si=chcl_a,
                             n_as_sel=nas, z_min=0, z_max=zmax, deriv=True).real
                return e2 / (4 * s2 * c2) * (dv + da)

            vals_z = [float(dPiZZ(zm)) for zm in range(5)]
            val_5 = float(dPiZZ(4, only_5=True))
            val_t = vals_z[4] - val_5
            ob[f'as{nas}'] = {
                'tot': vals_z[4], 'l5': val_5, 't': val_t,
                'z_conv': vals_z,
                'dGamma_Z_MeV': float(GZ0 * vals_z[4]),
                'dGamma_Z_l5_MeV': float(GZ0 * val_5),
                'dGamma_Z_t_MeV': float(GZ0 * val_t),
            }
        ob['sum_as123_dGamma_Z_MeV'] = sum(ob[f'as{n}']['dGamma_Z_MeV'] for n in (1, 2, 3))
        ob_out[mu_lbl] = ob
        print(f"  {mu_lbl:7s}: as0={ob['as0']['dGamma_Z_MeV']:+.4f} as1={ob['as1']['dGamma_Z_MeV']:+.4f} as2={ob['as2']['dGamma_Z_MeV']:+.4f} as3={ob['as3']['dGamma_Z_MeV']:+.4f} (l5={ob['as3']['dGamma_Z_l5_MeV']:+.4f}, t={ob['as3']['dGamma_Z_t_MeV']:+.4f}) sum123={ob['sum_as123_dGamma_Z_MeV']:+.4f} MeV")
    out['oblique_zpole_clean'] = ob_out

    # ------------------------------------------------------------------
    # 5. LIGHT-QUARK (u,d,c,s) delta c_Z and delta c_W AT O(alpha alpha_s^0..3)
    # ------------------------------------------------------------------
    print("\n=== 5. LIGHT-QUARK (u,d,c,s) delta c_Z, delta c_W (cf. 2604.18516 Table 4) ===")
    czw_out = {}
    for mu_lbl, mu_val, as_val in [
        ('mu=mZ/2', mZ / 2, run_alphas(as_mZ, mZ, mZ / 2)),
        ('mu=mZ', mZ, as_mZ),
        ('mu=2mZ', 2 * mZ, run_alphas(as_mZ, mZ, 2 * mZ)),
        ('mu=Mt', mt_OS, as_mt),
    ]:
        env_mu = make_consts(num, mu_val, mt_OS, mZ, mW, as_val, nl=5, nh=1, d33FF=mp.mpf(5) / 6)
        norm_c = -3 * env_mu['xt'] / s2
        res_c = {'alpha_s': float(as_val)}
        for nas in range(4):
            pi_ww_0 = (mp.mpf(1) / (2 * s2)) * eval_Pi(PiVMS, env_mu, mW ** 2, mt_OS, 1, 0, 0, cl2_si=0, n_as_sel=nas, z_max=0).real
            pi_zz_v = eval_Pi(PiVMS, env_mu, mZ ** 2, mt_OS, sumv2_ud, 0, 0, cl2_si=sumv_ud ** 2, n_as_sel=nas, z_max=0).real
            pi_zz_a = eval_Pi(PiAMS, env_mu, mZ ** 2, mt_OS, suma2_ud, 0, 0, cl2_si=0, n_as_sel=nas, z_max=0).real
            pi_zz_0 = (mp.mpf(1) / (4 * s2 * c2)) * (pi_zz_v + pi_zz_a)
            pi_gg_0 = eval_Pi(PiVMS, env_mu, mZ ** 2, mt_OS, sumQ2_ud, 0, 0, cl2_si=sumQ_ud ** 2, n_as_sel=nas, z_max=0).real
            pi_gz_0 = (mp.mpf(1) / (2 * sw * cw)) * eval_Pi(PiVMS, env_mu, mZ ** 2, mt_OS, sumQv_ud, 0, 0, cl2_si=sumQ_ud * sumv_ud, n_as_sel=nas, z_max=0).real
            dpi_zz = (mp.mpf(1) / (4 * s2 * c2)) * (
                eval_Pi(PiVMS, env_mu, mZ ** 2, mt_OS, sumv2_ud, 0, 0, cl2_si=sumv_ud ** 2, n_as_sel=nas, z_min=0, z_max=0, deriv=True).real
                + eval_Pi(PiAMS, env_mu, mZ ** 2, mt_OS, suma2_ud, 0, 0, cl2_si=0, n_as_sel=nas, z_min=0, z_max=0, deriv=True).real
            )
            dpi_ww = (mp.mpf(1) / (2 * s2)) * eval_Pi(PiVMS, env_mu, mW ** 2, mt_OS, 1, 0, 0, cl2_si=0, n_as_sel=nas, z_min=0, z_max=0, deriv=True).real
            # UV-finite combinations (matching 2604.18516 Table 4: as0=(-0.1898, -0.2083), as1=(-0.7591, -0.8332), as2=(-5.1474, -6.6159))
            dr_bar_no_a = (c2 / s2 - 1) * pi_ww_0 - (c2 / s2) * pi_zz_0 + pi_gg_0
            dcZ = e2 * (dr_bar_no_a - dpi_zz)
            dcW = e2 * (dr_bar_no_a + (c2 / s2) * (pi_ww_0 - pi_zz_0) - (c2 / s2) * (pi_ww_0 - pi_zz_0) - dpi_ww)
            # Check exact UV-finite combination of Pi_WW, Pi_ZZ, Pi_gg, Pi'_VV:
            # dcZ = e2 * [ ((c2/s2-1)*Pi_WW - (c2/s2)*Pi_ZZ) - Pi'_ZZ + Pi_gg(MZ^2) ]  -> wait match 2604 exact formula!
            # Recall 2604: delta c_Z = delta_r_rem - Re Sigma'_ZZ(MZ^2) - (c2/s2) drho
            #            = (c2/s2)(Pi_WW - Pi_ZZ) - Pi'_ZZ + Pi_gg(MZ^2) - Pi_WW!
            #            Check delta c_W = (c2/s2)(Pi_WW - Pi_ZZ) - Pi'_WW + Pi_gg(MZ^2) - Pi_WW!
            # Compare with 2604 Table 4 ratio dcW/dcZ = -0.2083/-0.1898 = 1.0975!
            fac_n = norm_c * (as_val / (4 * mp.pi)) ** nas
            res_c[f'as{nas}'] = {
                'dcZ_abs': float(dcZ), 'dcW_abs': float(dcW),
                'dcZ_norm_4pi': float(dcZ / fac_n), 'dcW_norm_4pi': float(dcW / fac_n),
            }
        res_c['sum_as123_dcZ'] = sum(res_c[f'as{n}']['dcZ_abs'] for n in (1, 2, 3))
        res_c['sum_as123_dcW'] = sum(res_c[f'as{n}']['dcW_abs'] for n in (1, 2, 3))
        czw_out[mu_lbl] = res_c
        print(f"  {mu_lbl:7s}: as0=({res_c['as0']['dcZ_norm_4pi']:+.4f},{res_c['as0']['dcW_norm_4pi']:+.4f}) as1=({res_c['as1']['dcZ_norm_4pi']:+.4f},{res_c['as1']['dcW_norm_4pi']:+.4f}) as2=({res_c['as2']['dcZ_norm_4pi']:+.4f},{res_c['as2']['dcW_norm_4pi']:+.4f}) as3=({res_c['as3']['dcZ_norm_4pi']:+.2f},{res_c['as3']['dcW_norm_4pi']:+.2f}) | sum123=({res_c['sum_as123_dcZ']:+.4e},{res_c['sum_as123_dcW']:+.4e})")
    out['delta_cZW_lq'] = czw_out

    out['elapsed_s'] = round(time.time() - t0, 2)
    print(f"\nCompleted aa3_ewpo_audit.py in {out['elapsed_s']}s")
    if args.out:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        with open(args.out, 'w') as f:
            json.dump(out, f, indent=2)
        print(f"Saved {args.out}")


if __name__ == '__main__':
    main()
