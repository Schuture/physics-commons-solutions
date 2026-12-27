"""Replay the main numerical evidence without CVXPY or a dual optimizer.

All lengths are in wavelengths. Builds comparison matrices directly from
the cell geometry or cylindrical Bessel functions, independently of the
discretization routines in certified_bounds.py. Tolerances are numerical
consistency checks in double precision, not interval certificates.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import json
from pathlib import Path

import numpy as np
from numpy.linalg import eigvalsh, norm, solve
from scipy.linalg import null_space
from scipy.optimize import minimize_scalar
from scipy.special import jv, yv

DATA = Path(__file__).resolve().parent / "data"
K = 2*np.pi


def load(name):
    def invalid(token):
        raise ValueError(f"Unexpected nonfinite value {token} in {name}")
    return json.loads((DATA/(name+".json")).read_text(), parse_constant=invalid)


def require(test, message):
    if not test:
        raise AssertionError(message)


def near(value, ref, rtol=1.e-8, atol=1.e-12):
    np.testing.assert_allclose(value,ref,rtol=rtol,atol=atol)


def complex_array(pair):
    return np.asarray(pair[0])+1j*np.asarray(pair[1])


def herm(M):
    return (M+M.conj().T)/2


def slab(L,n):
    h = L/n
    x = (np.arange(n)+.5)*h
    s = np.sqrt(h)*np.sinc(h)*np.exp(1j*K*x)
    B = np.column_stack((s,s.conj()))
    W = (K/4)*(B @ B.conj().T).real
    R = -K*h*np.sinc(h)**2/2*np.sin(K*abs(x[:,None]-x))
    np.fill_diagonal(R, np.sinc(2*h)-1)
    return R,W,s


def scalar_TM(x,y,h):
    weight = (K*h)**2/4
    dist = np.hypot(x[:,None]-x,y[:,None]-y)
    W = weight*jv(0,K*dist)
    np.fill_diagonal(dist,1.)
    R = -weight*yv(0,K*dist)
    z = K*h/np.sqrt(np.pi)
    np.fill_diagonal(R,-1.-.5*np.pi*z*yv(1,z))
    return R,W,h*np.exp(1j*K*x)


def check_fixed_size(rec,R,W,s,C):
    """Check positivity, the global pair and the uniform fill at each loss."""
    cr = rec["chi_re"]
    I = np.eye(len(s))
    near(eigvalsh(I/cr-R+rec["t"]*W)[0],rec["margin"])
    require(rec["margin"]>0., "Lossless positivity test")
    for row in rec["loss_sweep"]:
        chi = cr+1j*row["loss"]
        U = I/chi.conjugate()-R+1j*W
        b = -(1/chi).imag
        pu = solve(U.conj().T,s)
        near(C*b*norm(pu)**2,row["P_unif"])
        # The objective solved here is the unscaled squared norm.
        psi = complex(*row["psi_normalized"])
        Z = herm(U*psi)-I
        z = s*psi.conjugate()
        eig = eigvalsh(Z)[0]
        require(eig>0.,"Global dual below the crossing")
        near(eig,row["Zmin_normalized"])
        upper = .25*C*b*np.vdot(z,solve(Z,z)).real
        near(upper,row["B_glob"])
        near(upper/row["P_unif"],row["Bg_over_Pu"])
        p = complex_array((row["p_re"],row["p_im"]))
        lower = C*b*norm(p)**2
        near(lower,row["achieved"])
        near(lower,upper,rtol=1.e-7)
        require(abs(np.vdot(s,p)-np.vdot(p,U@p))<1.e-8,"Global current below the crossing")


def check_slabs():
    threshold = load("review_threshold")
    rows = load("review_slab_duals")["rows"]
    ratios = []
    for rec in rows:
        cr,n,L = rec["chi_re"],rec["N"],rec["L"]
        chi = cr+1j*rec["chi_im"]
        R,W,s = slab(L,n)
        I = np.eye(n)
        U = I/chi.conjugate() - R+1j*W
        b = -(1/chi).imag
        psi = complex_array([rec["psi_re"],rec["psi_im"]])
        Z = herm(U*psi[None,:])-K*b*I
        z = s*psi.conj()
        margin = eigvalsh(Z)[0]
        require(margin>1e-14,"Slab dual lacks a positive margin")
        near(margin,rec["Zmin"],rtol=1.e-4,atol=1.e-14)
        val = .25*np.vdot(z,solve(Z,z)).real
        near(val,rec["checked_bound"],rtol=1e-6)
        if rec["L_over_Ld"] < 1.:
            old = next(r for r in threshold["slabs_below"] if r["chi_re"]==cr)
            near(old["L"],L)
            check_fixed_size(old,R,W,s,K)
            g = next(p["achieved"] for p in old["loss_sweep"] if p["loss"]==1e-4)
        else:
            ref = next(r for r in threshold["slab_witnesses"] if r["chi_re"]==cr)
            near(ref["L"],L)
            # Independently verify Theorem 1(b) with-slack hypotheses on V = ker(W) cap ker(O) cap span{s,o,p0}^perp.
            Sr = np.column_stack([s,s.conj()])
            p0 = Sr @ solve(Sr.conj().T@Sr, np.array([2j/K,0.]))
            V = null_space(Sr.conj().T)
            require(norm(W@V)<1e-12 and norm(V.conj().T@p0)<1e-12, "Slab kernel subspace V")
            H = (1/chi).real*I - R
            A = b*I + W
            ev_v = eigvalsh(herm(V.conj().T@H@V))
            nu_m, nu_p = -ev_v[0], ev_v[-1]
            S = (np.vdot(s,p0).imag - np.vdot(p0,A@p0).real)/b
            Delta = np.vdot(s,p0).real - np.vdot(p0,H@p0).real
            require(nu_m>0. and nu_p>0. and S>0. and -nu_m*S<=Delta<=nu_p*S, "Slab Thm 1(b) slack range")
            near(nu_m, ref["mu_minus"])
            near(nu_p, ref["mu_plus"])
            near(S*b, ref["real_slack"])
            near(Delta, ref["reactive_residual_p0"])
            near((Delta+nu_m*S)/(nu_p+nu_m), ref["sq_plus"])
            near((nu_p*S-Delta)/(nu_p+nu_m), ref["sq_minus"])
            p = complex_array([ref["p_re"],ref["p_im"]])
            residual = np.vdot(s,p)-np.vdot(p,U@p)
            require(abs(residual)<2.e-9, "Slab witness balance")
            g = K*b*norm(p)**2
            near(g,1.,rtol=1.e-9)
            near(np.vdot(s,p),2j/K)
            near(s@p,0.,atol=1e-10)
        ratios.append(g/val)

    for rec in threshold["crossings"]:
        for n in [24,64]:
            R,_,s = slab(rec[f"Ld_{n}"],n)
            V = null_space(np.stack([s,s.conj()]))
            a = (1/(rec["chi_re"]+1e-4j)).real
            near(eigvalsh(V.conj().T @ R @ V)[-1],a)
    r = threshold["square_below"]
    n = int(np.sqrt(r["N"]))
    h = r["L"]/n
    xy = (np.arange(n)+.5)*h-r["L"]/2
    R,W,s = scalar_TM(np.repeat(xy,n),np.tile(xy,n),h)
    check_fixed_size(r,R,W,s,K/r["L"])
    print("24-cell comparison with the starting pixel duals, before refinement")
    print(np.array(ratios).reshape(-1,2).round(3))


def check_absorption_lifts():
    """Reconstruct the scalar pixel problems with independent radiation kernels."""
    tab = load("review_absorption_lifts")
    fixed = load("review_threshold")
    require(len(tab["slabs"])==6,"Expected all slab comparisons")
    ratios = []
    max_bal = max_gap = 0.
    min_eig = np.inf
    for r in tab["slabs"]+[tab["tm_square"]]:
        L,N = r["L"],r["N"]
        chi = r["chi_re"]+1j*r["chi_im"]
        if "L_over_Ld" in r:
            R,W,s = slab(L,N)
            C = K
            group = "slabs_below" if r["L_over_Ld"]<1 else "slab_witnesses"
            g = next(x for x in fixed[group] if x["chi_re"]==chi.real)
        else:
            n = int(np.sqrt(N))
            h = L/n
            xy = (np.arange(n)+.5)*h-L/2
            R,W,s = scalar_TM(np.repeat(xy,n),np.tile(xy,n),h)
            C = K/L
            g = fixed["square_below"]
            ev,V = np.linalg.eigh(W)
            Q = V[:,ev<=-1.e-3*(1/chi).imag]
            mu = eigvalsh(Q.T @ R @ Q)[-1]-(1/chi).real
            old = next(x for x in load("suite_polish")["2d_tm_square_exact_gram"] if x["L"]==L)
            near(mu,old["mu_minus"],atol=1.e-8)
            near(old["B_glob"]/old["B_loc_pix"],g["posted_pix_ratio"])
        near(L,g["L"])
        near(N,g["N"])
        if "loss_sweep" in g:
            g = next(x for x in g["loss_sweep"] if x["loss"]==chi.imag)
        I = np.eye(N)
        U = I/chi.conjugate()-R+1j*W
        scale = -C*(1/chi).imag
        near(scale,r["scale"])
        gp = complex_array((g["p_re"],g["p_im"]))
        p = complex_array(r["p"])
        Y = complex_array(r["Y"])
        X = np.outer(p,p.conj())+Y@Y.conj().T
        residual = max(abs(s.conj()*p-np.diag(X@U)))
        lower = scale*np.trace(X).real
        psi = complex_array(r["psi_normalized"])
        Z = herm(U*psi)-I
        z = s*psi.conj()
        eig = eigvalsh(Z)[0]
        near(eig,r["Zmin_normalized"],rtol=1.e-4,atol=1.e-13)
        min_eig = min(min_eig,eig)
        require(eig>1.e-12,"Scalar pixel dual lacks positive margin")
        upper = .25*scale*np.vdot(z,solve(Z,z)).real
        near(lower,r["primal"])
        near(upper,r["dual"])
        gap = abs(upper-lower)/lower
        require(gap<1.e-6 and residual<1.e-9,"Pixel lift consistency")
        max_bal = max(max_bal,residual)
        max_gap = max(max_gap,gap)
        ratio = scale*norm(gp)**2/upper
        near(ratio,r["ratio"])
        ratios.append(ratio)
    print("Matched scalar pixel solutions, slabs below and above")
    print(np.array(ratios[:-1]).reshape(-1,2).round(4))
    print(f"  TM square {ratios[-1]:.5f}, max pixel residual {max_bal:.3g}, "
          f"max relative gap {max_gap:.3g}, min normalized eigenvalue {min_eig:.3g}")


def check_designs():
    # Independent electric-field / magnetic-field layer transfer matrices.
    # For the exp(-i*omega*t) convention each layer maps right to left.
    n = np.sqrt(5.+1.e-4j)
    mat = (n,.25/n.real)
    air = (1.,.25)
    rows = load("suite_polish")["1d_catchup_bragg_exact"]
    for r in rows:
        cfg = r["cfg"]
        defect = (n if cfg["d_type"].startswith("diel") else 1.,cfg["dc"])
        stack = [mat,air]*cfg["nf"]+[defect]+[air,mat]*cfg["nb"]
        T = np.eye(2,dtype=complex)
        length = sum(dx for _,dx in stack)
        near(length,cfg["L_used"])
        require(length<=r["L"]+1e-12, "Bragg stack exceeds allowed region")
        for index,dx in stack:
            angle = K*index*dx
            c,g = np.cos(angle), -1j*np.sin(angle)
            T = T @ np.array([[c,g/index],[g*index,c]])
        E,H = T @ np.ones(2)
        refl, trans = (E-H)/(E+H), 2/(E+H)
        A = 1-abs(refl)**2-abs(trans)**2
        near(A,r["P_best"],rtol=1.e-6,atol=1.e-11)
        if r["L"]==8:
            require(1/A<1.026,"Bragg comparison")
            print(f"Bragg stack fits in {length:.6f}, A={A:.8f}, 1/A={1/A:.6f}")


def check_strip():
    table = load("review_strip")
    t = table["t"]
    require([r["L"] for r in table["main"]]==[1.5,*range(2,11)],"Strip lengths")
    require(all(r["nx"]==1 and r["ny"]==16*r["L"] for r in table["main"]),"Strip grid")
    require(len(table["mesh_checks"])==18,"Strip mesh tests")
    max_res = max_gap = 0.
    for r in table["main"]+table["mesh_checks"]:
        L,nx,ny = r["L"], r["nx"], r["ny"]
        x = np.repeat((np.arange(nx)+.5)*t/nx-t/2,ny)
        y = np.tile((np.arange(ny)+.5)*L/ny-L/2,nx)
        h = np.sqrt(L*t/(nx*ny))
        R,W,s = scalar_TM(x,y,h)
        chi = r["chi_re"]+1j*r["chi_im"]
        a,b = (1/chi).real,-(1/chi).imag
        ev,V = np.linalg.eigh(W)
        for label,rel in (("suite5",.01*min(1.,L/K)), ("strict",.001)):
            Q = V[:,ev<=rel*b]
            check = r[label]
            require(Q.shape[1]==check["dim"],"Strip filter rank")
            lam = eigvalsh(Q.T @ R @ Q)
            near(lam[-1]-a,check["mu_minus"],atol=1e-7)
            near(a-lam[0],check["mu_plus"],atol=1e-7)
        if "B_glob" not in r:
            continue
        C = K/L
        U = np.eye(nx*ny)/chi.conjugate()-R+1j*W
        psi = complex(*r["psi_g"])
        Z = C*W+herm(U*psi)
        z = (1j*C+psi.conjugate())*s
        require(eigvalsh(Z)[0]>0., "Strip dual is not positive definite")
        g = .25*np.vdot(z,solve(Z,z)).real
        near(g,r["B_glob"],rtol=2.e-6)
        w = r["witness"]
        p = complex_array([w["p_re"],w["p_im"]])
        c_resid = np.vdot(s,p) - np.vdot(p,U@p)
        lower = C*b*norm(p)**2
        near(lower,w["achieved"])
        max_res = max(max_res,abs(c_resid))
        max_gap = max(max_gap,abs(g-lower)/g)
        require(abs(c_resid)<2.e-8 and -1.e-7 <= (g-lower)/g < 2e-4,
                f"Strip L={L}, witness residual {c_resid}, bounds {lower}, {g}")
        pu = solve(U.conj().T,s)
        near(C*b*norm(pu)**2,r["P_unif"])
        # Independent one-dimensional real-power dual in the eigenbasis of W.
        w = abs(V.T@s)**2
        def power(tau):
            beta = np.exp(tau)
            return .25*(C+beta)**2*np.sum(w/((C+beta)*ev+beta*b))
        rp = minimize_scalar(power,bounds=(-20.,12.),method="bounded").fun
        near(rp,r["B_rp"],rtol=1.e-5)
        require(r["P_unif"]<=g<=rp+1.e-6,"Uniform/global/real order")
    print(f"Strip: {len(table['main'])} global pairs and {len(table['mesh_checks'])} extra meshes, "
          f"max balance {max_res:.3g}, max relative gap {max_gap:.3g}")
    for label in ("suite5","strict"):
        changes = [(a["L"],b["L"]) for a,b in zip(table["main"],table["main"][1:])
                   if a[label]["mu_minus"]<0.<=b[label]["mu_minus"]]
        print(f"  {label} sign change {changes}")


def check_splitter():
    table = load("review_splitter")
    require({(row["M_t"],row["chi_im"]) for row in table["loss_sweep"]}==
            {(m,v) for m in (2,3,4) for v in (.01,.003,.001,.0003,.0001)},
            "Missing splitter targets or losses")
    require(len(table["cutoff_checks"])==8,"Splitter cutoff tests")
    max_bal = max_diff = 0.
    min_ev = np.inf
    for row in table["loss_sweep"]+table["cutoff_checks"]:
        mt,n,mmax,R = (row[key] for key in ("M_t","Nr","M_max","R"))
        chi = row["chi_re"]+1j*row["chi_im"]
        require(row["N_rad"]==int(K*R), "Order convention")
        dr = R/n
        r = dr*(np.arange(n)+.5)
        scale = np.sqrt(dr*r)
        c = np.pi*K*K
        t = 1/np.sqrt(2*mt+1)
        blocks = []
        for m in range(mmax+1):
            j = jv(m,K*r)
            u = j*scale
            lo = np.minimum.outer(r,r)
            hi = np.maximum.outer(r,r)
            re = -.5*c*np.outer(scale,scale)*jv(m,K*lo)*yv(m,K*hi)
            W = .5*c*np.outer(u,u)
            U = np.eye(n)/chi.conjugate()-re+1j*W
            s = u if m==0 else np.zeros(n)
            d = (t if m<=mt else 0.) - float(m==0)
            blocks.append((1 if m==0 else 2, U, s, u, d))
        # Direct target cost and the real-power ellipsoid projection.
        loss = -(1/chi).imag
        L = err_rp = power = 0.
        lam = row["ell"]
        for m,(w,U,s,u,d) in enumerate(blocks):
            if m>mt:
                continue
            q = loss/(.5*c*np.dot(u,u))
            L += w*q*d*d
            Sm = (t+lam*q*float(m==0))/(1+lam*(1+q))
            err_rp += w*(Sm-t)**2
            power += w*(Sm**2+q*(Sm-float(m==0))**2)
        near(L,row["ohmic_cost"])
        require(L>0., "Unit-norm target should require positive material power")
        near(power,1.)
        near(err_rp,row["err_rp"],atol=1e-19)
        require(err_rp<=row["err_glob"]<=row["err_loc_sh"],"Error ordering")
        near(row["err_loc_sh"]/row["err_glob"],row["es_over_eg"])

        for name,field in (("global_saddle","err_glob"),("shell_saddle","err_loc_sh")):
            saved = row[name]
            p = complex_array(saved["currents"])
            psi = complex_array(saved["psi"])
            if name=="global_saddle":
                near(psi,psi[0])
            C = np.zeros(n,complex)
            err = correction = 0.
            smallest = np.inf
            for pm,(w,U,s,u,d) in zip(p,blocks):
                diff = s-U.conj().T@pm
                C += w*diff.conj()*pm
                a = -1j*c*u
                excess = np.vdot(a,pm)-d
                err += w*abs(excess)**2
                Z = c**2*np.outer(u,u)+herm(U*psi[None,:])
                smallest = min(smallest,eigvalsh(Z)[0])
                # Residual z/2-Zp. At the maximum it vanishes. The exact
                # correction to the Lagrangian is its squared Z^{-1}-norm.
                residual = -.5*(U@(psi*pm))+.5*psi.conj()*diff-a*excess
                correction += w*np.vdot(residual,solve(Z,residual)).real
            require(smallest>0., "Nonpositive splitter Hessian")
            schur = err-(psi@C).real-correction
            near(err,saved["current_error"],rtol=1.e-7,atol=1.e-19)
            near(schur,row[field],rtol=1.e-7,atol=1.e-19)
            bal = abs(C.sum()) if name=="global_saddle" else np.max(abs(C))
            diff = abs(schur-err)/err
            require(bal<1.e-8 and diff<1.e-6,"Unresolved splitter saddle")
            max_bal = max(max_bal,bal)
            max_diff = max(max_diff,diff)
            min_ev = min(min_ev,smallest)
    print("Disk splitter, all stored currents and duals")
    print("  ratios at loss 0.001 for orders 2, 3, 4",
          [round(r["es_over_eg"],5) for r in table["loss_sweep"] if r["chi_im"]==.001])
    print(f"  max balance {max_bal:.3g}, max relative objective difference {max_diff:.3g}, "
          f"min eigenvalue {min_ev:.3g}")


def check_spectral():
    table = load("review_spectral")
    # Independent real exponential form of the fixed evanescent kernel.
    d = table["d"]
    edges = np.r_[0.,np.geomspace(.05*d,table["Lx"],table["nx"])]
    w = np.diff(edges)
    x = edges[:-1]+w/2
    kp = K*table["kp_over_k0"]
    xi = np.sqrt(kp**2-K**2)
    dist = x[:,None]-x[None,:]
    F = np.exp(-xi*abs(dist))*np.sqrt(np.outer(w,w))/(2*xi)
    T = -1j*kp*xi*np.sign(dist)*F
    np.fill_diagonal(F,(np.expm1(-xi*w)+xi*w)/(xi**3*w))
    G = np.block([[kp**2*F-np.eye(len(w)),T],[T,-xi**2*F]])
    si = np.sqrt(w)*np.exp(-xi*(x+d))/(2*xi)
    s = np.r_[kp**2*si,-1j*kp*xi*si]
    for row in table["dielectric"]:
        chi = row["chi_re"]+1j*row["chi_im"]
        a,b = (1/chi).real,-(1/chi).imag
        H = a*np.eye(len(G))-G
        g = 2/chi.real-a
        near(eigvalsh(H)[0],row["hmin"])
        require(row["hmin"]>0. and g>0.,"Spectral sign conditions")
        for key in ("global_balance","separate_balances"):
            rec = row[key]
            r = rec["r"]
            q = (np.hypot(b,r)+r)/b if r>0. else b/(np.hypot(b,r)-r)
            near(rec["q"],q)
            require(row["hmin"]+r>0.,"Evanescent block positivity")
            if key=="global_balance":
                near(r,g)
                y2 = rec["bulk_norm_sq"]
                require(y2>=0., "Negative auxiliary energy")
            else:
                y2 = 0.
            x = .5*(1+1j*q)*solve(H+r*np.eye(len(H)),s)
            sx = np.vdot(s,x)
            near(np.vdot(x,H@x).real,sx.real+g*y2)
            near(sx.imag,b*(norm(x)**2+y2),atol=1.e-18)
            near(sx.imag,rec["bound"],atol=1.e-18)
        near(row["ratio"],row["global_balance"]["bound"]/row["separate_balances"]["bound"])
        near(row["scaled"],row["ratio"]*row["chi_im"]**2)
    print("Spectral model: separate and global currents reproduce dual values")
    print("  loss-squared times ratio", [round(r["scaled"],5) for r in table["dielectric"][-3:]])
    # Also check the zero-slack ratio B_g / B_rp and its b -> 0 limit in this W=0 model.
    cr0 = table["dielectric"][-1]["chi_re"]
    b_min = -(1/(cr0+1j*table["dielectric"][-1]["chi_im"])).imag
    brp_min = norm(s)**2 / b_min
    ratio_rp = table["dielectric"][-1]["global_balance"]["bound"] / brp_min
    a0 = 1./cr0
    g0 = 2./cr0 - a0
    H0 = a0*np.eye(len(G)) - G
    lim_rp = g0*np.vdot(s, solve(H0 + g0*np.eye(len(G)), s)).real / norm(s)**2
    near(ratio_rp, lim_rp, rtol=1e-6)
    near(lim_rp, 0.22284819, rtol=1e-6)
    print(f"  W=0 spectral zero-slack B_g/B_rp at chi''=1e-4: {ratio_rp:.6f} (b->0 limit {lim_rp:.6f})")


def check_theorem_1b_zero_slack():
    """Verify exact primal/dual values for the Theorem 1(b) zero-slack 3x3 cases."""
    H = np.diag([1., -1., 1.])
    s = np.array([1., 0., 0.], dtype=complex)
    o = np.array([1j, 0., 0.], dtype=complex)
    v_minus = np.array([0., 1., 0.], dtype=complex)
    v_plus = np.array([0., 0., 1.], dtype=complex)
    for w1, target_lim in ((0., 0.5), (1., 1.0)):
        W = np.diag([w1, 0., 0.])
        for b in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5):
            A = b*np.eye(3) + W
            U = H + 1j*A
            p0 = np.array([1j/(w1+b), 0., 0.], dtype=complex)
            brp = 1./(w1+b)
            near(np.vdot(o, p0).real, brp)
            # Check v_plus, v_minus belong to V = ker(W) cap ker(O) cap span{s,o,p0}^perp.
            for v, lam in ((v_plus, 1.), (v_minus, -1.)):
                require(norm(W@v) == 0. and abs(np.vdot(s, v)) == 0.
                        and abs(np.vdot(o, v)) == 0. and abs(np.vdot(p0, v)) == 0.,
                        "Reduced kernel subspace membership")
                near(np.vdot(v, H@v).real, lam)
            near(np.vdot(v_plus, H@v_minus), 0.)
            P0 = np.vdot(s, p0).imag
            # Real-power slack b*S = P0 - p0^H A p0 vanishes identically here.
            require(abs(P0 - np.vdot(p0, A@p0).real) <= 1e-12*P0, "Zero slack check")
            H0 = np.vdot(p0, H@p0).real
            Delta = np.vdot(s, p0).real - H0
            sigma = -1.
            nu = 1.
            frac = abs(Delta)/(nu*P0/b - sigma*H0)
            eta = 1. - frac
            t = np.sqrt(eta*frac*P0/b)
            pw = eta*p0 + t*v_minus
            require(abs(np.vdot(s, pw) - np.vdot(pw, U@pw))/max(1., norm(pw)**2) < 1e-12,
                    "Thm 1(b) witness balance")
            near(np.vdot(o, pw).real, eta*brp)
            # Exact primal and boundary dual (plus a strictly interior dual check).
            beta = 1./np.sqrt(1.+b*b)
            alpha = beta*b
            psi = alpha - 1j*beta
            Z = alpha*H + beta*A
            z = o + np.conj(psi)*s
            require(eigvalsh(Z)[0] > -1e-15 and abs(z[1]) == 0., "Boundary dual feasibility")
            bg_dual = 0.25*abs(z[0])**2/Z[0, 0].real
            # Strictly interior dual with Z > 0 approaches bg_dual from above.
            psi_int = alpha*(1.-1e-10) - 1j*beta
            Z_int = herm(U*psi_int)
            z_int = o + np.conj(psi_int)*s
            require(eigvalsh(Z_int)[0] > 0., "Interior dual definiteness")
            bg_int = 0.25*np.vdot(z_int, solve(Z_int, z_int)).real
            near(bg_int, bg_dual, rtol=1e-9)
            x1 = b/(2.*(w1+2.*b))
            y1 = (1.+np.sqrt(1.+b*b))/(2.*(w1+2.*b))
            p2 = np.sqrt(x1*x1 + y1*y1 - x1)
            p_opt = np.array([x1+1j*y1, p2, 0.], dtype=complex)
            require(abs(np.vdot(s, p_opt) - np.vdot(p_opt, U@p_opt))/max(1., norm(p_opt)**2) < 1e-12,
                    "Exact primal balance")
            near(np.vdot(o, p_opt).real, bg_dual, rtol=1e-11)
            require(eta*brp <= bg_dual*(1.+1e-12) and bg_dual <= brp*(1.+1e-12), "Bound ordering")
        near(bg_dual/brp, target_lim, rtol=1e-4)
        # Verify the exact transition threshold (b=sqrt(3) for w1=0; unique positive root
        # b_* ~= 1.170086 of b^3+2b^2-2b-2=0 for w1=1) and the large-b interior branch (b=2).
        if w1 == 0.:
            b_crit = np.sqrt(3.)
        else:
            roots = np.roots([1., 2., -2., -2.])
            b_crit = float(np.real(roots[(abs(roots.imag) < 1e-12) & (roots.real > 0.)][0]))
            near(b_crit, 1.170086486626034, rtol=1e-12)
        c_e = w1 + b_crit
        A_e = b_crit*np.eye(3) + W
        U_e = H + 1j*A_e
        x1 = b_crit/(2.*(w1+2.*b_crit))
        y1 = (1.+np.sqrt(1.+b_crit*b_crit))/(2.*(w1+2.*b_crit))
        near(x1*x1 + y1*y1 - x1, 0., atol=1e-12)
        near(y1, c_e/(1.+c_e*c_e), rtol=1e-12)
        p_e = np.array([x1+1j*y1, 0., 0.], dtype=complex)
        require(abs(np.vdot(s, p_e) - np.vdot(p_e, U_e@p_e)) < 1e-12, "Threshold primal balance")
        beta_e = 1./np.sqrt(1.+b_crit*b_crit)
        alpha_e = beta_e*b_crit
        psi_e = alpha_e - 1j*beta_e
        Z_e = alpha_e*H + beta_e*A_e
        z_e = o + np.conj(psi_e)*s
        require(eigvalsh(Z_e)[0] > -1e-14 and abs(z_e[1]) == 0., "Threshold dual feasibility")
        near(0.25*abs(z_e[0])**2/Z_e[0, 0].real, y1, rtol=1e-12)
        b_hi = 2.0
        c = w1 + b_hi
        A_hi = b_hi*np.eye(3) + W
        U_hi = H + 1j*A_hi
        p_hi = np.array([(1.+1j*c)/(1.+c*c), 0., 0.], dtype=complex)
        require(abs(np.vdot(s, p_hi) - np.vdot(p_hi, U_hi@p_hi)) < 1e-12, "Large-b primal balance")
        beta_hi = (c*c - 1.)/(c*c + 1.)
        alpha_hi = 2.*c/(c*c + 1.)
        psi_hi = alpha_hi - 1j*beta_hi
        Z_hi = herm(U_hi*psi_hi)
        z_hi = o + np.conj(psi_hi)*s
        require(eigvalsh(Z_hi)[0] > 0., "Large-b strict interior dual")
        near(0.25*np.vdot(z_hi, solve(Z_hi, z_hi)).real, c/(1.+c*c), rtol=1e-12)
    print("Theorem 1(b) zero-slack 3x3 checks passed: W=0 -> 1/2, W=diag(1,0,0) -> 1")


def check_TE_ratios():
    table = load("review_square")
    rows = table["realspace"]
    for r in rows:
        near(r["B_pix"],min(r["B_warm"],r["B_cold"],r["B_glob"]))
        near(r["Bg_over_Bl"],r["B_glob"]/r["B_pix"])
    factor = rows[-1]["Bg_over_Bl"]/rows[0]["Bg_over_Bl"]
    slope = np.log(factor)/np.log(rows[0]["chi_im"]/rows[-1]["chi_im"])
    near(slope,table["endpoint_log_slope"])
    print(f"TE square: endpoint factor {factor:.5f}, descriptive slope {slope:.5f}")



def vector_TE(nx,L,d):
    """Analytic Hankel kernel for direct comparison to the TE plane-wave sum."""
    h = L/nx
    xy = (np.arange(nx)+.5)*h-L/2
    xy = np.column_stack([np.repeat(xy,nx),np.tile(xy,nx)])
    n = nx*nx

    def dyadic(diff):
        r = norm(diff,axis=-1)
        direction = diff/r[...,None]
        k = K*r
        a = jv(0,k)+1j*yv(0,k)
        b = (jv(1,k)+1j*yv(1,k))/k
        return (.25j*K*K)*((a-b)[...,None,None]*np.eye(2)
                           + (-a+2*b)[...,None,None]
                           * direction[...,None]*direction[...,None,:])

    diff = xy[:,None,:]-xy[None,:,:]
    diff[np.arange(n),np.arange(n)] = (1.,0.)
    G = (h*h*dyadic(diff)).transpose(2,0,3,1).reshape(2*n,2*n)
    z = K*h/np.sqrt(np.pi)
    diag = -1.-np.pi*z*yv(1,z)/4+1j*(K*h)**2/8
    for a in range(2):
        for b in range(2):
            np.fill_diagonal(G[n*a:n*(a+1),n*b:n*(b+1)], diag if a==b else 0.)
    s = h*dyadic(xy-np.array([-L/2-d,0.]))[:,:,0].T.ravel()
    return G,s,8j/(K*K)*s.conj()


def check_TE_lifts():
    table = load("review_te_lifts")
    require({(r["nx"],r["chi_im"]) for r in table["rows"]}==
            {(n,t) for n in (6,8,10,12) for t in (.01,.001,.0001)},"TE grid checks")
    max_res = max_gap = 0.
    min_margin = np.inf
    for r in table["rows"]:
        G,s,o = vector_TE(r["nx"],r["L"],r["d"])
        chi = r["chi_re"]+1j*r["chi_im"]
        U = np.eye(len(s))/chi.conjugate()-G.conj().T
        for field in ["global_balance","pixel"]:
            pair = r[field]
            p = complex_array(pair["p"])
            Y = complex_array(pair["Y"])
            # The stored factor enforces X >= pp^H by construction.
            X = np.outer(p,p.conj()) + Y@Y.conj().T
            C = s.conj()*p - np.einsum("ij,ji->i",X,U)
            psi = complex_array(pair["psi"])
            if field=="global_balance":
                near(psi,psi[0])
                res = abs(C.sum())/max(1.,abs(np.vdot(s,p)))
            else:
                near(*psi.reshape(2,-1))
                res = np.max(abs(C.reshape(2,-1).sum(axis=0)))
            Z = herm(U*psi)
            z = o+psi.conj()*s
            margin = eigvalsh(Z)[0]
            require(margin>1e-14,"TE dual definiteness")
            lower = 1.+np.vdot(o,p).real
            upper = 1.+.25*np.vdot(z,solve(Z,z)).real
            # Total power includes the vacuum contribution. The real-power
            # envelope controls the primal even without the reactive equations.
            require(1.<=lower<=1.+norm(o)*norm(s)/(-(1/chi).imag),"Purcell envelope")
            near(lower,pair["primal"])
            near(upper,pair["dual"],rtol=1e-6)
            gap = abs(upper-lower)/lower
            require(gap<1e-5 and res<1e-7, f"TE lift gap={gap} residual={res}")
            min_margin = min(min_margin,margin)
            max_gap = max(max_gap,gap)
            max_res = max(max_res,res)
        near(r["ratio_low"],r["global_balance"]["primal"]/r["pixel"]["dual"])
        near(r["ratio_high"],r["global_balance"]["dual"]/r["pixel"]["primal"])
    print(f"Full TE matrices, max residual {max_res:.3g}, max relative gap {max_gap:.3g}, "
          f"min eigenvalue {min_margin:.3g}")
    for n in sorted({r["nx"] for r in table["rows"]}):
        rows = [r for r in table["rows"] if r["nx"]==n]
        y = np.array([r["ratio_low"] for r in rows])
        print(f"  {n} x {n}: {y.round(4)}, endpoint slope {np.log(y[-1]/y[0])/np.log(100.):.5f}")



if __name__=="__main__":
    check_theorem_1b_zero_slack()
    check_slabs()
    check_absorption_lifts()
    check_designs()
    check_strip()
    check_spectral()
    check_TE_ratios()
    check_TE_lifts()
    check_splitter()
    print("Numerical replay passed")

