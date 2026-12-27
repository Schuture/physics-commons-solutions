"""Debye proxy and same-configuration tests of the frequency substitution.
The rank assignment below is a specified sensitivity test, not attributed
to the authors of arXiv:2406.18667. All rates use the energy linewidth.
"""
import numpy as np


def estimates(cfg, pw, harm):
    v, u, rho, N = cfg.vT, cfg.vL, cfg.rho, cfg.N
    n2 = (pw.nx**2 + pw.ny**2).to_numpy()
    k = pw.k.to_numpy()
    if not np.allclose(k, 2*np.pi*np.sqrt(n2)*np.sqrt(rho/N), rtol=1e-12, atol=1e-14):
        raise ValueError("wrong wavevector")
    if len(k) != 74 or (n2 <= 16).sum() != 24:
        raise ValueError("missing wavevectors")
    T = (pw.sT_xy.to_numpy() + pw.sT_pu.to_numpy())/2
    L = (pw.sL_xy.to_numpy() + pw.sL_pu.to_numpy())/2
    pref = 1/(4*rho*v*v)
    D = pref*(T/v**4 + L/u**4)
    Dxy = pref*(pw.sT_xy.to_numpy()/v**4 + pw.sL_xy.to_numpy()/u**4)
    r = dict(PW_D=D[n2 <= 16].mean(), PW_xy=Dxy[n2 <= 16].mean(),
             PW_T=pref*T[n2 <= 16].mean()/v**4, PW_L=pref*L[n2 <= 16].mean()/u**4,
             PW_first=D[n2 <= 2].mean(), PW_middle=D[(n2 > 2) & (n2 <= 8)].mean(),
             PW_outer=D[(n2 > 8) & (n2 <= 16)].mean())
    if not np.allclose([r["PW_D"],r["PW_xy"]],[cfg.B3_pw_avg,cfg.B3_pw_xy],rtol=1e-11,atol=1e-15):
        raise ValueError("inconsistent PW sum")
    # Form a discrete plane-wave spectrum. Each complex half-plane vector
    # represents two real modes. Average squared projections within each
    # degenerate shell and polarization before pairing by increasing frequency.
    wave = []
    for speed, pol, polxy in [(v,T,pw.sT_xy.to_numpy()),(u,L,pw.sL_xy.to_numpy())]:
        for shell in np.unique(n2):
            m = n2 == shell
            km = k[m][0]
            wave += [(speed*km, km**2*pol[m].mean(), km**2*polxy[m].mean())]*(2*int(m.sum()))
    wave.sort(key=lambda q:q[0])
    f, q, qxy = np.asarray(wave[:len(harm)]).T
    w = harm.omega.to_numpy()
    if not (np.diff(w) >= 0).all() or len(w) < 24:
        raise ValueError("missing low eigenfrequencies")
    hxy = harm.gamma_xy.to_numpy()**2
    h = (hxy + harm.gamma_pu.to_numpy()**2)/2
    # Debye count per unit omega divided by omega, times pi/(2*N*vT^2).
    C = pref*(v**-2 + u**-2)
    for count in [8, 24, 32]:
        for label, ratio in (("linear",q/f**2), ("kept",q/w**2), ("full",h/w**2),
                             ("kept_xy",qxy/w**2), ("full_xy",hxy/w**2)):
            r[f"{label}_{count}"] = C*ratio[:count].mean()
    # Frequency-bin analogue of Eq. (7), fit of epsilon density to A omega.
    # Retain the actual Hessian frequencies in BOTH bin membership and weights.
    # Add linear-dispersion and fixed-bin controls for the stable state.
    if cfg.N == 4096 and cfg.model == "IPL12" and cfg.Tp == .03:
        if min(w[-1],f[-1]) <= 1.4:
            raise ValueError("insufficient high-frequency guard for 1.4")
        for lo, hi, step, tag in [(0.,1.4,.10,"main"), (0.,1.4,.05,"fine"),
                                  (.4,1.2,.10,"window")]:
            edges = np.linspace(lo,hi,round((hi-lo)/step)+1)
            mid = (edges[1:]+edges[:-1])/2

            def binned(bins, squares, denom):
                marks = squares/denom**2
                mass = np.histogram(bins, bins=edges, weights=marks)[0]
                return np.pi/(2*N*v**2*step) * (mass @ mid) / (mid @ mid)
            for label, values, q0 in [("avg",h,q),("xy",hxy,qxy)]:
                key = f"{tag}_{label}_"
                r[key+"full"] = binned(w,values,w)
                r[key+"kept"] = binned(w,q0,w)
                r[key+"linear"] = binned(f,q0,f)
                r[key+"denom_linear"] = binned(w,q0,f)
        r["modes_to_1p4"] = int((w<=1.4).sum())
        r["guard"] = w[-1]
    return r
