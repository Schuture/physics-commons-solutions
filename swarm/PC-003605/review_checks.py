"""Reproduce the tests added in response to review, in units of wavelength.

Run from any working directory. Results use paths relative to this file.
Use one BLAS thread to keep the tests small and reproducible.
"""
import os
for _name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
              "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_name] = "1"

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, null_space
from scipy.optimize import brentq
from scipy.special import hankel1, jv

from certified_bounds import (
    asym, sym, build_disk_blocks, build_1d_G0, build_2d_tm_dda, build_2d_te_dda,
    solve_dual_certified, solve_posted_dual, solve_real_power_glob,
)

DATA = Path(__file__).resolve().parent / "data"
K = 2 * np.pi


def save(name, data):
    DATA.mkdir(exist_ok=True)
    (DATA / name).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def load(name):
    return json.loads((DATA / name).read_text())


def splitter_problem(R, nr, mt, m_max, chi):
    """Suite 2C. One m=0 input, target |m|<=mt. +/-m share radial blocks."""
    gb, rho, rs, _, sw = build_disk_blocks(R, nr, m_max, K)
    us, ss, osrc, osq, w = [], [], [], [], []
    target = 1 / np.sqrt(2*mt+1)
    c0 = 0.
    for m in range(m_max+1):
        u = sw * jv(m, K*rs)
        am = -1j * np.pi * K**2 * u
        delta = (target if m <= mt else 0.) - float(m == 0)
        w.append(1 if m == 0 else 2)
        us.append(np.conj(1./chi)*np.eye(nr) - gb[m].conj().T)
        ss.append(u if m == 0 else np.zeros(nr, complex))
        osrc.append(2*delta*am)
        osq.append(np.outer(am, am.conj()))
        c0 -= w[-1] * delta**2
    return us, ss, osrc, osq, w, c0, rho


def real_error(rho, mt, b):
    """Project target onto the real-power ellipsoid by a scalar root."""
    t = np.full(mt+1, 1 / np.sqrt(2*mt+1))
    e = np.zeros_like(t)
    e[0] = 1.
    w = np.full_like(t, 2.)
    w[0] = 1.
    q = b / np.array([rho[m] for m in range(mt+1)])

    def L(x):
        return w @ (q * (x-e)**2)

    def S(lam):
        return (t + lam*q*e) / (1. + lam*(1.+q))

    def residual(lam):
        x = S(lam)
        return w @ (x*x) + L(x) - 1.

    hi = 1.
    while residual(hi) > 0.:
        hi *= 2
    ell = brentq(residual, 0., hi, xtol=1e-20)
    x = S(ell)
    ohm = L(t)
    c = 1.-t[0]
    d = ohm/(2*c+ohm)
    return {"ell": ell, "ohmic_cost": ohm, "err_uniform_rp": 2*c*d*d, "err_rp": w @ ((x-t)**2)}


def splitter_point(mt, loss, nr=12, extra=3, R=.25):
    chi = 11.+1j*loss
    m_max = mt+extra
    blocks = splitter_problem(R, nr, mt, m_max, chi)
    u, s, o, O, w, c0, rho = blocks
    # The raw fields reproduce the original search and explain the fallback.
    # The reported errors below use the independent saddle refinement.
    bg = solve_posted_dual(u, s, o, O, [np.ones(nr)], w, c0=c0)
    bl = solve_posted_dual(u, s, o, O, list(np.eye(nr)), w, c0=c0,
                              barrier_schedule=(1e-1,1e-2,1e-3,1e-4,1e-5,1e-7,0.),
                              max_iter=120)
    rp = real_error(rho, mt, (1/chi.conjugate()).imag)
    from splitter_saddle import refine
    args = (blocks, mt, (1/chi.conjugate()).imag, K, rp["ell"])
    glob = refine(*args, shell=False)
    sh = refine(*args, shell=True, initial=bl["psi"] if mt==4 else None)
    eg, es = glob["dual_error"], sh["dual_error"]
    assert rp["err_rp"] <= eg <= es
    print(f"R={R:g} Mt={mt} loss={loss:g} Nr={nr} Mmax={m_max} "
          f"Eg={eg:.7g} Esh={es:.7g} Esh/Eg={es/eg:.5g} "
          f"Zmin={glob['Zmin']:.2g},{sh['Zmin']:.2g}", flush=True)
    return dict(R=R, k0R=K*R, N_rad=int(np.floor(K*R)), M_t=mt, Nr=nr, M_max=m_max,
                chi_re=chi.real, chi_im=loss, zeta=abs(chi)**2/loss,
                **rp, err_glob=eg, err_loc_sh=es, es_over_eg=es/eg,
                err_glob_raw=-bg["bound"], err_shell_raw=-bl["bound"],
                Zmin_g_raw=bg["Z_min_eig"], Zmin_sh_raw=bl["Z_min_eig"],
                global_saddle=glob, shell_saddle=sh)


def splitter():
    sweep = [splitter_point(m, loss) for loss in (1e-2, 3e-3, 1e-3, 3e-4, 1e-4)
             for m in (2, 3, 4)]
    checks = [splitter_point(m, 1e-3, nr, extra) for m in (3, 4)
              for nr, extra in ((12, 7), (18, 3), (24, 3), (24, 7))]
    save("review_splitter.json", {"loss_sweep": sweep, "cutoff_checks": checks})


def strip_geometry(L, ny, nx=1):
    """Broadside incidence, fixed total area t*L, nx layers through thickness."""
    t = .08
    h = np.sqrt((t / nx) * (L / ny))
    ys = -L/2 + (np.arange(ny)+.5) * (L/ny)
    xs = -t/2 + (np.arange(nx)+.5) * (t/nx)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    return np.column_stack([X.ravel(), Y.ravel()]), h


def strip_point(L, ny, nx=1, do_global=True):
    chi = 4.+1e-4j
    a, b = (1/chi).real, -(1/chi).imag
    coords, h = strip_geometry(L, ny, nx)
    n = len(coords)
    G, _ = build_2d_tm_dda(coords, h)
    W = sym(asym(G))
    U = (a+1j*b)*np.eye(n) - G.conj().T
    s = h*np.exp(1j*K*coords[:,0])
    o, O = 1j*(K/L)*s, (K/L)*W
    # Suite 5 intersects a radiation eigenspace with a cutoff on the
    # compression of O. Here O=(K/L)*W, so the filters commute.
    ev, V = eigh(W)
    rec = dict(L=L, nx=nx, ny=ny, N=n, h_area=h, chi_re=chi.real, chi_im=chi.imag)
    H = sym(G)
    for kind, rel in (("suite5", 1e-2*min(1.,L/K)), ("strict", 1e-3)):
        q = V[:, ev <= rel*b]
        if q.shape[1] == 0:
            raise ValueError("empty weak-radiation space")
        ext = np.linalg.eigvalsh(sym(q.conj().T @ H @ q))
        rec[kind] = dict(rho_max=rel*b, dim=q.shape[1], mu_minus=ext[-1]-a, mu_plus=a-ext[0])
    # Compare Gram radiation matrix with J0; this is not a check of the
    # point-cell approximation to the real part or of transverse resolution.
    d = np.linalg.norm(coords[:,None,:]-coords[None,:,:], axis=2)
    exact_W = (K*h)**2/4*jv(0,K*d)
    rec["gram_max_rel"] = np.max(np.abs(W-exact_W))/np.max(exact_W)
    if do_global:
        bg = solve_dual_certified([U],[s],[o],[O],[np.ones(n)],max_iter=65)
        # Re-evaluate at a slightly interior point. The added matrix is
        # shift*(W+bI) >= shift*b*I, so the shift gives a numerical margin.
        psi = bg["psi"][0]
        shift = max(0., (1e-12 - bg["Z_min_eig"])/b)
        psi -= 1j*shift
        Z, z = O+sym(U*psi), o+psi.conjugate()*s
        zmin = np.linalg.eigvalsh(Z)[0]
        assert zmin > 0
        g = .25 * np.vdot(z,np.linalg.solve(Z,z)).real
        pr = np.linalg.solve(U.conj().T, s)
        pu = (K/L)*b*np.vdot(pr,pr).real
        # This is the actual single, aggregate real-power relaxation.
        # It is a useful baseline even if dropping reactive balance is loose.
        rp, _, _ = solve_real_power_glob([U],[s],[o],[O])
        assert pu <= g*(1.+1e-6) and g <= rp*(1.+1e-4)
        from strip_witness import recover
        witness = recover(U, s, b, K/L, bg["psi"][0], g)
        rec.update(B_glob=g, B_glob_raw=bg["bound"], B_rp=rp, P_unif=pu, witness=witness,
                   shift=shift, psi_g=[psi.real,psi.imag], Zmin_g=zmin)
    print("strip", L, nx, ny, *(f"{rec[k]['mu_minus']:+.6g}" for k in ("suite5","strict")),
          *(f"{rec.get(k,0):.7g}" for k in ("B_glob","B_rp","P_unif")), flush=True)
    return rec


def strip():
    length = [1.5,2.,3.,4.,5.,6.,7.,8.,9.,10.]
    sweep = [strip_point(L, int(16*L)) for L in length]
    checks = [strip_point(L, ny, nx, False) for L in (1.5,6.,7.,8.,9.,10.)
              for ny,nx in ((min(28,int(16*L)),1), (int(24*L),1), (int(25*L+.5),2))]
    save("review_strip.json", dict(t=.08, geometry="broadside", main=sweep, mesh_checks=checks))


def spectral_point(loss):
    """Independent primal/dual calculation for the decoupled dielectric model.

    H is positive definite on the source block. For a reactive multiplier
    mu>0 and real-power multiplier beta, let r=beta*b/mu. Minimize over
    mu first. For the separated balance, choose r by a scalar stationarity
    condition. For global balance r >= g and the boundary r=g is active.
    Feasibility and attainment of the two candidate duals are tested below.
    """
    from run_all_experiments import evanescent_block
    G, s = evanescent_block(28, .05, .5, 10*K)
    chi = 5.+1j*loss
    a, b = (1/chi).real, -(1/chi).imag
    H = a*np.eye(len(s))-G
    g = 2/chi.real-a
    h, v = eigh(H)
    w = abs(v.conj().T @ s)**2
    assert h[0] > 0 and g > 0

    def deriv(r):
        return np.sum(w/(h+r)) - np.hypot(b,r)*np.sum(w/(h+r)**2)

    r_sep = brentq(deriv, -h[0]*(1.-1e-12), 0., xtol=1e-15)

    def saddle(r, glob):
        q = ((np.hypot(b,r)+r)/b if r >= 0. else b/(np.hypot(b,r)-r))
        x = .5 * (1+1j*q) * np.linalg.solve(H+r*np.eye(len(s)), s)
        xx = np.vdot(x,x).real
        sx = np.vdot(s,x)
        xhx = np.vdot(x,H@x).real
        y2 = (xhx-sx.real)/g if glob else 0.
        assert y2 >= 0
        D = .5*q*np.sum(w/(h+r))
        cr = sx.real - (xhx-g*y2)
        ci = sx.imag - b*(xx+y2)
        rel = max(abs(cr)/max(abs(xhx),abs(sx.real)), abs(ci)/D, abs(D-sx.imag)/D)
        assert rel < 1.e-8, (rel, cr, ci)
        return dict(r=r, q=q, bound=D, achieved=sx.imag, bulk_norm_sq=y2,
                    reactive_residual=cr, real_power_residual=ci, max_relative_check=rel)

    sg = saddle(g, True)
    sl = saddle(r_sep, False)
    ratio = sg["bound"]/sl["bound"]
    print(f"spectral loss={loss:g} h_min={h[0]:.6f} Bg={sg['bound']:.8g} "
          f"Bsep={sl['bound']:.8g} ratio={ratio:.7g} loss^2 ratio={ratio*loss**2:.7g}")
    return dict(chi_re=chi.real, chi_im=loss, hmin=h[0], hmax=h[-1], g=g,
                global_balance=sg, separate_balances=sl, ratio=ratio, scaled=ratio*loss**2)


def spectral():
    rows = [spectral_point(loss) for loss in (1., .1, .01, .001, .0001)]
    save("review_spectral.json", dict(nx=28, Lx=.5, d=.05, kp_over_k0=10., dielectric=rows))


def te_square(L, nx, d):
    """Suite 3B source and point-cell model, unit x-oriented dipole."""
    h = L/nx
    xs = -L/2+(np.arange(nx)+.5)*h
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    coords = np.column_stack([X.ravel(), Y.ravel()])
    G, _ = build_2d_te_dda(coords, h, K)
    rd = np.array([-L/2-d, 0.])
    dist = np.linalg.norm(coords-rd[None,:],axis=1)
    H0, H1 = hankel1(0, K*dist), hankel1(1, K*dist)
    c1 = (.25j*h) * (K**2*H0-(K/dist)*H1)
    c2 = (.25j*h) * (-K**2*H0+(2.*K/dist)*H1)
    rx, ry = (coords[:,0]-rd[0])/dist, (coords[:,1]-rd[1])/dist
    s = np.concatenate([c1+c2*rx*rx, c2*rx*ry])
    o = (8j/K**2)*np.conj(s)
    return G, s, o


def square_original(loss, nx=6):
    """Reproduce both original Suite 3B initializations, without a convergence claim."""
    L, d = .8, .03
    G, s, o = te_square(L,nx,d)
    chi = 5.+1j*loss
    N = nx**2
    O = np.zeros_like(G)
    U = np.conj(1./chi)*np.eye(2*N)-G.conj().T
    P = list(np.tile(np.eye(N),(1,2)))
    bg = solve_posted_dual([U],[s],[o],[O],[np.ones(2*N)],c0=1.)
    def local(psi):
        return solve_posted_dual([U],[s],[o],[O],P, c0=1.,psi0=psi,
                         barrier_schedule=(1.,1e-1,1e-2,1e-3,1e-4,1e-6,1e-8,0.),max_iter=150)
    warm, cold = local(bg["psi"]), local(None)
    bl = min([bg,warm,cold],key=lambda q:q["bound"])
    rec = dict(L=L, d=d, nx=nx, chi_re=chi.real, chi_im=loss, B_glob=bg["bound"],
               B_warm=warm["bound"], B_cold=cold["bound"], B_pix=bl["bound"],
               Bg_over_Bl=bg["bound"]/bl["bound"], Zmin_g=bg["Z_min_eig"], Zmin_l=bl["Z_min_eig"])
    print(rec, flush=True)
    return rec


def square():
    rows = [square_original(loss) for loss in (.01, .001, .0001)]
    p = np.log(rows[-1]["Bg_over_Bl"]/rows[0]["Bg_over_Bl"])/np.log(100.)
    save("review_square.json", dict(realspace=rows, endpoint_log_slope=p))


def slab_geometry(L, n):
    G, x, dx, sf, _ = build_1d_G0(L, n, K)
    s = np.sqrt(dx)*sf*np.exp(1j*K*x)
    return G, s


def slab_dark(L, n, chi):
    """Use the exact span of the two discrete radiation vectors."""
    G, s = slab_geometry(L,n)
    S = np.column_stack([s, s.conj()])
    Q = null_space(S.conj().T)
    H = (1./chi).real*np.eye(n) - sym(G)
    e, v = eigh(sym(Q.conj().T @ H @ Q))
    return -e[0], e[-1], Q@v[:,[0,-1]], H, G, S


def slab_witness(L, n, chi):
    """Saturate the one-sided absorptance limit even for nonorthogonal waves."""
    minus, plus, modes, H, G, S = slab_dark(L,n,chi)
    p0 = S @ np.linalg.solve(S.conj().T@S, np.array([2j/K,0.]))
    b = -(1./chi).imag
    s = S[:,0]
    W = sym(asym(G))
    slack = (np.vdot(s,p0).imag - np.vdot(p0,W@p0).real - b*np.vdot(p0,p0).real)
    residual = np.vdot(s,p0).real - np.vdot(p0,H@p0).real
    sq_minus = (plus*slack/b-residual)/(minus+plus)
    sq_plus = slack/b-sq_minus
    assert min(sq_plus,sq_minus,plus,minus)>0.
    cross = modes.conj().T @ H @ p0
    coeff = np.sqrt([sq_minus,sq_plus])*1j*np.exp(1j*np.angle(cross))
    p = p0 + modes @ coeff
    U = (1./chi.conjugate())*np.eye(n)-G.conj().T
    c = np.vdot(s,p)-np.vdot(p,U@p)
    A = K*b*np.vdot(p,p).real
    assert max(abs(c),abs(A-1.)) < 1e-8
    print(f"witness chi'={chi.real:g} N={n} L={L:.7g} mu-={minus:.6g} A={A:.12g} |C|={abs(c):.2g}")
    return dict(L=L, N=n, chi_re=chi.real, chi_im=chi.imag, A=A,
                mu_minus=minus, mu_plus=plus, real_slack=slack,
                reactive_residual_p0=residual, sq_minus=sq_minus, sq_plus=sq_plus,
                real_power_residual=c.imag, reactive_residual=c.real,
                p_re=p.real.tolist(), p_im=p.imag.tolist())


def fixed_size(G, s, cr, L, norm):
    """Check coercivity as loss goes to zero. Compare to the uniform fill."""
    I = np.eye(len(s))
    W = sym(asym(G))
    H0 = I/cr - sym(G)
    t = 1.
    while np.linalg.eigvalsh(H0+t*W)[0] < .001 and t < 1e8:
        t *= 2.
    margin = np.linalg.eigvalsh(H0+t*W)[0]
    assert margin > 0.
    seq = []
    for loss in (1e-3,1e-4,1e-5,1e-6):
        chi = cr+1j*loss
        b = -(1./chi).imag
        U = np.conj(1./chi)*I-G.conj().T
        p = np.linalg.solve(U.conj().T,s)
        pu = norm*b*np.vdot(p,p).real
        # Divide the absorption objective by norm*b for the optimizer.
        # This avoids subtracting two much larger powers at small loss.
        psi0 = (1.-1j*t)*(2./margin)
        bg = solve_dual_certified([U],[s],[np.zeros_like(s)],[-I],[np.ones(len(s))],
                                   psi0=psi0,max_iter=80)
        val = norm*b*bg["bound"]
        # A complex rescaling of the stationary current enforces *both*
        # global equations. Save it with the normalized dual multiplier.
        psi = bg["psi"][0]
        v = bg["p_d_list"][0]
        q = v*np.conj(np.vdot(s,v)/np.vdot(v,U@v))
        score = norm*b*np.vdot(q,q).real
        gap = (val-score)/val
        assert abs(gap)<1.e-7 and abs(np.vdot(s,q)-np.vdot(q,U@q))<1.e-8
        seq.append(dict(loss=loss,B_glob=val,P_unif=pu,Bg_over_Pu=val/pu,
                        Zmin_normalized=bg["Z_min_eig"],psi_normalized=[psi.real,psi.imag],
                        p_re=q.real.tolist(),p_im=q.imag.tolist(),achieved=score,
                        relative_gap=gap))
    print(f"below chi'={cr:g} L={L:.7g} t={t:.0f} margin={margin:.5g}",
          *[f"{r['B_glob']:.6g}/{r['P_unif']:.5g}={r['Bg_over_Pu']:.4g}" for r in seq])
    return dict(chi_re=cr,N=len(s),L=L,t=t,margin=margin,loss_sweep=seq)


def threshold():
    below, wits, rows = [], [], []
    for d in load("suite1_1d.json")["dark_thresholds"]:
        cr = d["chi_re"]
        chi = cr+1e-4j
        ld = d["L_dark"]
        # Recompute the dark-mode crossing without a numerical radiation cutoff.
        ld64 = brentq(lambda L: slab_dark(L,64,chi)[0], .2, 2.)
        assert abs(ld-ld64) < 1e-7
        lo, hi = d["points"][1], d["points"][3]
        assert abs(lo["L"]/ld-.96)<1e-12 and abs(hi["L"]/ld-1.04)<1e-12
        rows.append(dict(chi_re=cr, Ld_64=ld64, Ld_24=brentq(lambda L:slab_dark(L,24,chi)[0],.2,2.),
                         below_ratio=lo["B_glob"]/lo["B_loc"], above_ratio=hi["B_glob"]/hi["B_loc"]))
        below.append(fixed_size(*slab_geometry(lo["L"],24),cr,lo["L"],K))
        wits.append(slab_witness(hi["L"],24,chi))
    # Same Gram convention as suite_polish, 2d_tm_square_exact_gram.
    L = .6
    h = L/6
    xs = -L/2+(np.arange(6)+.5)*h
    xx, yy = np.meshgrid(xs,xs,indexing="ij")
    coords = np.column_stack([xx.ravel(),yy.ravel()])
    G,_ = build_2d_tm_dda(coords,h,K,M_th=max(48,int(2*K*L)+32))
    s = h*np.exp(1j*K*coords[:,0])
    sq = fixed_size(G,s,4.,L,K/L)
    ref = next(x for x in load("suite_polish.json")["2d_tm_square_exact_gram"] if x["L"]==L)
    sq["posted_pix_ratio"] = ref["B_glob"]/ref["B_loc_pix"]
    save("review_threshold.json", dict(crossings=rows, slabs_below=below,
                                       slab_witnesses=wits, square_below=sq))


if __name__ == "__main__":
    runs = {f.__name__: f for f in (splitter,strip,threshold,spectral,square)}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part",nargs="?",default="all",choices=["all",*runs])
    part = parser.parse_args().part
    for name, run in runs.items():
        if part in ("all",name):
            run()
