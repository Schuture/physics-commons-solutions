"""Targeted multigrid polish of unconverged (g > 0.05) S^1 2D soliton rows + convergence row."""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.interpolate import RegularGridInterpolator
from scipy.special import k1


def make_stretched_rho(rho_IR, Nr, rho_core=3.0, frac_core=0.55):
    if rho_IR <= rho_core * 2.0: return np.linspace(0.0, rho_IR, Nr)
    def f(c): return np.sinh(c * frac_core) / np.sinh(c) - rho_core / rho_IR
    c = brentq(f, 1e-4, 20.0)
    return rho_IR * np.sinh(c * np.linspace(0.0, 1.0, Nr)) / np.sinh(c)


def prolong(rho_c, w_c, fields_c, rho_f, w_f):
    Rf, Wf = np.meshgrid(rho_f, w_f, indexing='ij')
    pts = np.stack([np.clip(Rf, rho_c[0], rho_c[-1]), np.clip(Wf, w_c[0], w_c[-1])], axis=-1)
    return tuple(RegularGridInterpolator((rho_c, w_c), arr, method='linear', bounds_error=False, fill_value=None)(pts) for arr in fields_c)


def solve_once(L, beta, rho_IR, Nr, Nw, maxiter=5000, gtol=1e-5, init_state=None, save_profile=False):
    rho = make_stretched_rho(rho_IR, Nr, rho_core=min(3.5, 0.4 * L), frac_core=0.5)
    w = np.linspace(0.0, 0.5 * L, Nw)
    dr = np.diff(rho)[:, None]; dw = w[1] - w[0]
    rc = 0.5 * (rho[:-1] + rho[1:])[:, None]
    dr_t = np.zeros((Nr, 1)); dr_t[0,0]=0.5*dr[0,0]; dr_t[1:-1,0]=0.5*(dr[:-1,0]+dr[1:,0]); dr_t[-1,0]=0.5*dr[-1,0]
    if init_state is not None:
        p1, p2, a1, a2, Aw, Ar = prolong(*init_state, rho, w)
    else:
        R, W = np.meshgrid(rho, w, indexing='ij'); r = np.sqrt(R**2 + W**2 + 1e-30); xs = np.maximum(r, 1e-4)
        H = np.where(r < 1e-4, r / 3.0, 1.0 / np.tanh(xs) - 1.0 / xs)
        if beta > 1.5: H = np.tanh(0.55 * beta * r)
        K = np.where(r < 1e-4, 1.0 - r**2 / 6.0, xs / np.sinh(np.minimum(xs, 50.0)))
        th0 = np.arctan2(R, W); th_inf = 0.5 * np.pi * (1.0 - 2.0 * W / L)
        blend = 1.0 - np.exp(-(R / (0.35 * L))**2); th = (1.0 - blend) * th0 + blend * th_inf
        p1 = H * np.cos(th); p2 = H * np.sin(th)
        a1 = (1.0 - blend) * (1.0 - (1.0 - K) * np.sin(th0)**2) + blend * (2.0 * W / L) * np.cos(th_inf)
        a2 = (1.0 - blend) * ((1.0 - K) * np.sin(th0) * np.cos(th0)) + blend * (2.0 * W / L) * np.sin(th_inf)
        Aw = (1.0 - blend) * (R * (1.0 - K) / (r**2 + 1e-12)) + blend * (np.pi / L)
        Ar = (1.0 - blend) * (-W * (1.0 - K) / (r**2 + 1e-12))
    ww = np.ones((1, Nw)); ww[0, 0] = 0.5; ww[0, -1] = 0.5
    rho_n = rho[:, None]; W_r = 2.0*np.pi*rc*dr*dw*ww; W_ar = W_r/(rc**2)
    W_w = 2.0*np.pi*rho_n*dr_t*dw; W_aw = np.where(rho_n>0, W_w/np.maximum(rho_n**2, 1e-30), 0.0)
    W_pl = 2.0*np.pi*rc*dr*dw; W_n = 2.0*np.pi*rho_n*dr_t*dw*ww
    W_c = np.where(rho_n>0, W_n/np.maximum(rho_n**2, 1e-30), 0.0)
    th_e = 0.5*np.pi*(1.0 - 2.0*w/L)
    def apply_bc(p1, p2, a1, a2, Aw, Ar):
        p2[0,:]=0; p1[0,:]=p1[1,:]; a1[0,:]=1; a2[0,:]=0; Aw[0,:]=0; Ar[0,:]=0
        p1[:,0]=0; p2[:,0]=p2[:,1]; a1[:,0]=a1[:,1]; a2[:,0]=0; Aw[:,0]=Aw[:,1]; Ar[:,0]=0
        p2[:,-1]=0; p1[:,-1]=p1[:,-2]; a1[:,-1]=1; a2[:,-1]=0; Aw[:,-1]=Aw[:,-2]; Ar[:,-1]=0
        p1[-1,:]=np.cos(th_e); p2[-1,:]=np.sin(th_e)
        a1[-1,:]=(2*w/L)*np.cos(th_e); a2[-1,:]=(2*w/L)*np.sin(th_e)
        Aw[-1,:]=np.pi/L; Ar[-1,:]=0; p1[0,0]=0; p2[0,0]=0
    def eg(p1, p2, a1, a2, Aw, Ar):
        tr=-Ar[:-1,:]*dr; ct,st=np.cos(tr),np.sin(tr)
        rp1=p1[:-1,:]*ct-p2[:-1,:]*st; rp2=p1[:-1,:]*st+p2[:-1,:]*ct
        dp1r=(p1[1:,:]-rp1)/dr; dp2r=(p2[1:,:]-rp2)/dr
        ra1=a1[:-1,:]*ct-a2[:-1,:]*st; ra2=a1[:-1,:]*st+a2[:-1,:]*ct
        da1r=(a1[1:,:]-ra1)/dr; da2r=(a2[1:,:]-ra2)/dr
        tw=-Aw[:,:-1]*dw; cw,sw=np.cos(tw),np.sin(tw)
        wp1=p1[:,:-1]*cw-p2[:,:-1]*sw; wp2=p1[:,:-1]*sw+p2[:,:-1]*cw
        dp1w=(p1[:,1:]-wp1)/dw; dp2w=(p2[:,1:]-wp2)/dw
        wa1=a1[:,:-1]*cw-a2[:,:-1]*sw; wa2=a1[:,:-1]*sw+a2[:,:-1]*cw
        da1w=(a1[:,1:]-wa1)/dw; da2w=(a2[:,1:]-wa2)/dw
        Fwr=(Ar[:-1,1:]-Ar[:-1,:-1])/dw-(Aw[1:,:-1]-Aw[:-1,:-1])/dr
        cr=a1*p2-a2*p1; p2m1=p1**2+p2**2-1.0
        E=(np.sum(W_r*(dp1r**2+dp2r**2))+np.sum(W_ar*(da1r**2+da2r**2))
           +np.sum(W_w*(dp1w**2+dp2w**2))+np.sum(W_aw*(da1w**2+da2w**2))
           +np.sum(W_pl*Fwr**2)+np.sum(W_c*cr**2)+np.sum(W_n*(0.25*beta**2)*p2m1**2))
        gp1=np.zeros_like(p1); gp2=np.zeros_like(p2); ga1=np.zeros_like(a1); ga2=np.zeros_like(a2)
        gAw=np.zeros_like(Aw); gAr=np.zeros_like(Ar)
        c=2*W_r/dr; gp1[1:,:]+=c*dp1r; gp2[1:,:]+=c*dp2r
        gp1[:-1,:]-=c*(dp1r*ct+dp2r*st); gp2[:-1,:]-=c*(-dp1r*st+dp2r*ct); gAr[:-1,:]+=2*W_r*(-dp1r*rp2+dp2r*rp1)
        c=2*W_ar/dr; ga1[1:,:]+=c*da1r; ga2[1:,:]+=c*da2r
        ga1[:-1,:]-=c*(da1r*ct+da2r*st); ga2[:-1,:]-=c*(-da1r*st+da2r*ct); gAr[:-1,:]+=2*W_ar*(-da1r*ra2+da2r*ra1)
        c=2*W_w/dw; gp1[:,1:]+=c*dp1w; gp2[:,1:]+=c*dp2w
        gp1[:,:-1]-=c*(dp1w*cw+dp2w*sw); gp2[:,:-1]-=c*(-dp1w*sw+dp2w*cw); gAw[:,:-1]+=2*W_w*(-dp1w*wp2+dp2w*wp1)
        c=2*W_aw/dw; ga1[:,1:]+=c*da1w; ga2[:,1:]+=c*da2w
        ga1[:,:-1]-=c*(da1w*cw+da2w*sw); ga2[:,:-1]-=c*(-da1w*sw+da2w*cw); gAw[:,:-1]+=2*W_aw*(-da1w*wa2+da2w*wa1)
        cf=2*W_pl*Fwr; gAr[:-1,1:]+=cf/dw; gAr[:-1,:-1]-=cf/dw; gAw[1:,:-1]-=cf/dr; gAw[:-1,:-1]+=cf/dr
        cc=2*W_c*cr; gp2+=cc*a1; gp1-=cc*a2; ga1+=cc*p2; ga2-=cc*p1
        cv=W_n*(beta**2)*p2m1; gp1+=cv*p1; gp2+=cv*p2
        return E, (gp1,gp2,ga1,ga2,gAw,gAr)
    sh=(Nr,Nw); ns=Nr*Nw
    def pack(vs): return np.concatenate([v.ravel() for v in vs])
    def unpack(x): return tuple(x[k*ns:(k+1)*ns].reshape(sh) for k in range(6))
    def obj(x):
        vs=list(unpack(x)); apply_bc(*vs); E,gs=eg(*vs)
        gp1,gp2,ga1,ga2,gAw,gAr=[g.copy() for g in gs]
        gp1[1,:]+=gp1[0,:]; gp1[0,:]=0; gp2[0,:]=0; ga1[0,:]=0; ga2[0,:]=0; gAw[0,:]=0; gAr[0,:]=0
        gp2[:,1]+=gp2[:,0]; gp2[:,0]=0; gp1[:,0]=0; ga1[:,1]+=ga1[:,0]; ga1[:,0]=0; ga2[:,0]=0
        gAw[:,1]+=gAw[:,0]; gAw[:,0]=0; gAr[:,0]=0
        gp1[:,-2]+=gp1[:,-1]; gp1[:,-1]=0; gp2[:,-1]=0; ga1[:,-1]=0; ga2[:,-1]=0
        gAw[:,-2]+=gAw[:,-1]; gAw[:,-1]=0; gAr[:,-1]=0
        for g in (gp1,gp2,ga1,ga2,gAw,gAr): g[-1,:]=0
        return E, pack((gp1,gp2,ga1,ga2,gAw,gAr))
    apply_bc(p1,p2,a1,a2,Aw,Ar)
    res=minimize(obj, pack((p1,p2,a1,a2,Aw,Ar)), method='L-BFGS-B', jac=True,
                 options={'maxiter': maxiter, 'ftol': 1e-13, 'gtol': gtol, 'maxcor': 20})
    fields=list(unpack(res.x)); apply_bc(*fields); p1,p2,a1,a2,Aw,Ar=fields
    out = {"L": float(L), "beta": float(beta), "rho_IR": float(rho_IR), "Nr": int(Nr), "Nw": int(Nw),
           "dr_min": float(dr[0,0]), "dr_max": float(dr[-1,0]), "dw": float(dw),
           "E_tot": float(res.fun), "nit": int(res.nit), "success": bool(res.success),
           "grad_inf": float(np.max(np.abs(res.jac))), "phi_mid_axis": float(np.hypot(p1[0,-1],p2[0,-1]))}
    if save_profile:
        tw=-Aw[:,:-1]*dw; cw,sw=np.cos(tw),np.sin(tw)
        wa1=a1[:,:-1]*cw-a2[:,:-1]*sw; wa2=a1[:,:-1]*sw+a2[:,:-1]*cw
        da1w=(a1[:,1:]-wa1)/dw; da2w=(a2[:,1:]-wa2)/dw
        pm=np.maximum(np.hypot(p1[:,1:],p2[:,1:]),1e-30); h1,h2=p1[:,1:]/pm,p2[:,1:]/pm
        B_rho=np.where(rho_n>0, (h1*da1w+h2*da2w)/np.maximum(rho_n,1e-30), 0.0)
        idx=np.unique(np.linspace(1,Nr-2,60).astype(int)); wc=0.5*(w[:-1]+w[1:])
        prof=[]
        for ii in idx:
            rr=float(rho[ii])
            def dbr(rv,wv):
                v=2.0/(L*rv)
                for m in range(1,200):
                    q=2*np.pi*m/L; arg=q*rv
                    if arg>50: break
                    v+=(4.0/L)*q*k1(arg)*np.cos(q*wv)
                return float(v)
            prof.append({"rho":rr,"B_rho_w0":float(B_rho[ii,0]),"B_rho_wmid":float(B_rho[ii,-1]),
                         "B_dirac_w0":dbr(rr,float(wc[0])),"B_dirac_wmid":dbr(rr,float(wc[-1])),
                         "B_r2":float(1.0/rr**2),"B_axion":float(2.0/(L*rr))})
        out["profile"]=prof
    return out, (rho, w, tuple(fields))


def mg(L, beta, rho_IR, Nr, Nw, save_profile=False):
    st=None
    _, st = solve_once(L, beta, rho_IR, max(60, Nr//2), max(28, Nw//2), maxiter=2500, gtol=1e-5, init_state=st)
    out, _ = solve_once(L, beta, rho_IR, Nr, Nw, maxiter=5500, gtol=1e-5, init_state=st, save_profile=save_profile)
    return out


if __name__ == "__main__":
    DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    with open(os.path.join(DATA, "b_curves.json")) as f:
        bc = json.load(f)
    b1_map = {r["beta"]: r["B1"] for r in bc["b1"]}
    with open(os.path.join(DATA, "soliton2d_results.json")) as f:
        sd = json.load(f)
    c_dirac = np.pi * (np.euler_gamma - np.log(2.0))

    print("=== Targeted Multigrid Polish of Unconverged S^1 Rows ===")
    for row in sd["s1_scan"]:
        if row["grad_inf"] > 0.05 or (row["beta"] == 1.0 and row["L"] == 20.0):
            beta, L, rho_IR, Nr, Nw = row["beta"], row["L"], row["rho_IR"], row["Nr"], row["Nw"]
            nr = mg(L, beta, rho_IR, Nr, Nw, save_profile=(beta == 1.0 and L == 20.0))
            tail = (4.0 * np.pi / L) * np.log(rho_IR / L)
            dmu_match = nr["E_tot"] - 4.0 * np.pi * b1_map[beta] - tail
            c_match = dmu_match * L / 4.0
            nr["B1"] = b1_map[beta]; nr["tail"] = float(tail); nr["dmu_match"] = float(dmu_match)
            nr["c_match"] = float(c_match); nr["c_fp_eq"] = float(0.25 * (c_match - np.pi * np.log(2.0)))
            prof = nr.pop("profile", None)
            if prof is not None:
                with open(os.path.join(DATA, "crossover_L20_b1.json"), "w") as pf:
                    json.dump(prof, pf, indent=2)
            print(f"  POLISHED beta={beta:3.1f} L={L:4.1f}: E={row['E_tot']:.5f}->{nr['E_tot']:.5f}  c={row['c_match']:+.4f}->{c_match:+.4f} (Dirac {c_dirac:+.4f})  g={row['grad_inf']:.1e}->{nr['grad_inf']:.1e}")
            row.update(nr)
            sys.stdout.flush()

    print("\n=== Targeted Polish of rho_IR=96.0 Convergence Row (beta=1.0, L=12.0) ===")
    for row in sd["convergence"]:
        if row["rho_IR"] >= 59.0:
            nr = mg(12.0, 1.0, row["rho_IR"], row["Nr"], row["Nw"])
            tail = (4.0 * np.pi / 12.0) * np.log(row["rho_IR"] / 12.0)
            nr["c_match"] = float((nr["E_tot"] - 4.0 * np.pi * b1_map[1.0] - tail) * 12.0 / 4.0)
            print(f"  POLISHED rho_IR={row['rho_IR']:4.1f}: E={row['E_tot']:.5f}->{nr['E_tot']:.5f}  c={row['c_match']:+.4f}->{nr['c_match']:+.4f}  g={nr['grad_inf']:.1e}")
            row.update(nr)
            sys.stdout.flush()

    with open(os.path.join(DATA, "soliton2d_results.json"), "w") as f:
        json.dump(sd, f, indent=2)
    print("SOLITON2D POLISH DONE")
