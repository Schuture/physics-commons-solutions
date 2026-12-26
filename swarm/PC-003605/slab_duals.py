"""Save the candidate pixel multipliers for independent numerical replay.

For the six 24-pixel comparison points this reuses the optimizers and
initializations of Suites 1A and the later CLARABEL comparison. All returned
multipliers are expressed in the absorption form k*b*||p||^2.
"""
from review_checks import K, load, save, slab_geometry
from certified_bounds import asym, sym, solve_posted_dual, solve_dual_clarabel_check
import numpy as np


def run():
    rows = []
    for d in load("suite1_1d.json")["dark_thresholds"]:
        chi = d["chi_re"] + 1.e-4j
        b = -(1./chi).imag
        for index in [1,3]:
            r = d["points"][index]
            L = r["L"]
            n = 24
            I = np.eye(n)
            G, s = slab_geometry(L,n)
            U = np.conj(1./chi)*I - G.conj().T
            W = sym(asym(G))
            pix = list(I)
            loc = solve_posted_dual([U],[s],[np.zeros(n)],[-K*b*I],pix,
                        barrier_schedule=(1e-1,1e-2,1e-3,1e-4,1e-5,1e-6,1e-8,0.),max_iter=120)
            via_power = solve_dual_clarabel_check([U],[s],[1j*K*s],[K*W],pix,tol=1e-9)
            via_norm = solve_dual_clarabel_check([U],[s],[np.zeros(n)],[-K*b*I],pix,tol=1e-9)
            candidates = {"Newton":loc, "CLARABEL-power":via_power, "CLARABEL-norm":via_norm}
            method = min(candidates,key=lambda k:candidates[k]["bound"])
            best = candidates[method]
            psi = best["psi"] - (1j*K if method=="CLARABEL-power" else 0.)
            def evaluate(v):
                Z = sym(U*v[None,:])-K*b*I
                z = s*v.conj()
                ev = np.linalg.eigvalsh(Z)
                return ev[0],.25*np.vdot(z,np.linalg.solve(Z,z)).real
            me,_ = evaluate(psi)
            # If a candidate lies at roundoff distance from the PSD boundary,
            # move into the interior via a uniform real-power multiplier.
            # The change in Z is shift*(W+bI) >= shift*bI.
            shift = max(0.,(1e-13-me)/b)
            psi -= 1j*shift
            margin, bound = evaluate(psi)
            print(f"{chi.real:g} {L/d['L_dark']:.2f} {method} posted={r['B_loc']:.10g} "
                  f"selected={best['bound']:.10g} check={bound:.10g} "
                  f"min={margin:.3g} extra shift={shift:.2g}",flush=True)
            assert margin>1.e-14 and bound>0
            rows.append(dict(chi_re=chi.real,chi_im=chi.imag,L=L,N=n,L_over_Ld=L/d["L_dark"],
                             method=method,posted=r["B_loc"],candidate=best["bound"],
                             extra_shift=shift,psi_re=psi.real.tolist(),psi_im=psi.imag.tolist(),
                             Zmin=margin,checked_bound=bound))
    save("review_slab_duals.json",{"objective":"k0*b*norm(p)^2","rows":rows})


if __name__=="__main__":
    run()
