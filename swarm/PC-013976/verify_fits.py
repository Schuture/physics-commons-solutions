#!/usr/bin/env python3
"""Independent refits and transcription checks for PC-013976.

Uses no analysis-module code. Reconstructs the input means and SEs from hit
counts, then uses simultaneous nonlinear least squares rather than profiling
amplitudes. The independent bound for shifted logs is in certify_limit.py.
"""
import json
import math
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent
TAGS = ("lam1o3", "lam1", "lam01")
SIZES = (101, 201, 401, 801, 1601, 3201, 6401, 12801)
FRACTIONS = ("0.10", "0.20", "0.25", "0.35", "0.40", "0.45", "max")
GRID = tuple(f"{i/100:.2f}" for i in range(10, 101, 5))


def get_points(path):
    lines = path.read_text().splitlines()
    header = dict(tok.split("=") for tok in lines[0].split()[1:])
    n, M, T = [int(header[k]) for k in ["n", "M", "T"]]
    hist = {}
    for l in lines:
        if l.startswith("R "):
            _, r, count, tail, exits = l.split()
            hist[int(r)] = int(count)
            if int(r) < (n-1)//2:
                assert int(exits) == 0
        elif l.startswith("# per_chain_p "):
            chains = [list(map(float, col.split(","))) for col in l.split()[2:]]
        elif l.startswith("# fracs "):
            reported = {col.split(":")[0]: col.split(":")[1:4] for col in l.split()[2:]}
    assert len(chains) == M and sum(hist.values()) == M*T
    data = {}
    for a in FRACTIONS:
        m = n//2 if a == "max" else int(a[-2:])*n//100
        column = -1 if a == "max" else [1,2,5,10,15,20,25,30,35,40,45,48].index(int(a[-2:]))
        hits = [round(T*c[column]) for c in chains]
        total = sum(cnt for r,cnt in hist.items() if r >= m)
        assert total == sum(hits)
        # s^2 = [M sum H_j^2 - (sum H_j)^2] / [M^2 T^2 (M-1)].
        p = total/(M*T)
        se = math.sqrt((M*sum(h*h for h in hits) - total**2)/(M-1))/(M*T)
        d, header_p, header_s = reported[a]
        assert m == int(d)
        assert abs(float(header_p) - p) < 5.1e-11 and abs(float(header_s) - se) < 5.1e-11
        # The original production headers round after adding per-chain means.
        # Resolve exact halfway ties with the checked header field.
        data[a] = (n, float(header_p), float(header_s))
    return data


def nonlinear(y, s, predict, jac, starts, valid):
    """Levenberg-Marquardt fits with simultaneous parameters and analytic derivatives."""
    best = None
    for start in starts:
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            r = least_squares(lambda z: (predict(z) - y)/s, start,
                              jac=lambda z: jac(z)/s[:, None], method="lm",
                              max_nfev=300, gtol=1.e-12, xtol=1.e-13, ftol=1.e-13)
        if r.success and valid(r.x) and (best is None or r.cost < best.cost):
            best = r
    if best is None:
        raise ValueError("No admissible fit")
    return best


def check_mult(n,p,s,w,stored):
    # Fit P = exp(-beta*x) * (A + B exp(-w*x)), with x centred at the
    # geometric mean. Both amplitudes and the exponent vary simultaneously.
    x = np.log(n) - np.mean(np.log(n))
    z = np.exp(-w*x)
    avg = np.exp(np.mean(np.log(p)))
    slope = np.log(p[0]/p[-1]) / (x[-1]-x[0])

    def model(t):
        return (t[0]+t[1]*z)*np.exp(-t[2]*x)

    def jac(t):
        u = np.exp(-t[2]*x)
        return np.column_stack((u, u*z, -x*model(t)))

    starts = [[1.15*avg,-.15*avg, .25], [avg,0.,slope+.08]]
    # Also look for a fit dominated by the faster power.
    if w <= .35:
        starts += [[.05*avg,.95*avg,max(.001,slope-w+.01)],
                   [.40*avg,.60*avg,max(.001,slope-.6*w)]]
    r = nonlinear(p,s,model,jac,starts,lambda t:t[0]>0 and t[2]>=0 and np.all(model(t)>0))
    a,b,beta = r.x
    compare(r,stored,"beta",tol=2.e-6)
    pred0 = stored["C"]*n**(-stored["beta"])*(1+stored["b"]*n**(-w))
    assert np.max(abs(pred0 - model(r.x))/s) < 2.e-5
    assert abs(stored["chi2"] - np.sum(((pred0-p)/s)**2)) < 1.e-7
    return abs(2*r.cost - stored["chi2"]), abs(beta - stored["beta"])


def compare(r, stored, label, tol=2.e-6):
    assert abs(2*r.cost - stored["chi2"]) < 1.e-6, (2*r.cost, stored)
    assert abs(r.x[-1] - stored[label]) < tol, (r.x, stored)
    se = math.sqrt(np.linalg.inv(r.jac.T @ r.jac)[-1,-1])
    assert abs(se - stored["se"]) < max(1.e-6, 1.e-4*se), (se, stored)


def check_reciprocal(n,p,s,fit,log=False,direct=False):
    """Fit using the unscaled c1, c2, q parametrization."""
    x = np.log(n) if log else n
    xlog = np.log(x)
    y = p if direct else 1/p
    sig = s if direct else s/p**2

    def denom(t):
        return t[0]+t[1]*x**t[2]

    def model(t):
        return 1/denom(t) if direct else denom(t)

    def jac(t):
        u = x**t[2]
        J = np.column_stack((np.ones_like(u), u, t[1]*u*xlog))
        return -J/denom(t)[:,None]**2 if direct else J

    starts = [[1.,.01,2.5],[1.,.03,2.]] if log else [[.5,.5,.25],[0.,1.,.2]]
    r = nonlinear(y,sig,model,jac,starts,lambda t:min(t[1:])>0 and np.min(denom(t))>0)
    compare(r,fit,"k" if log else "beta")
    assert np.allclose(r.x[:2], [fit["c1"],fit["c2"]], rtol=5.e-6,atol=1.e-6)


def check_shift(n,p,s,fit,power):
    # For an interior shifted log use a different parametrization with the
    # amplitude evaluated at n_min. The power boundary is always admissible.
    x = np.log(n/n[0])
    assert fit["chi2"] <= power["chi2"] + 1.e-8
    if fit["status"] == "power_limit":
        assert fit["dof"] is None and fit["k"] is None and fit["c0"] is None
        assert abs(fit["chi2"] - power["chi2"]) < 1.e-8
        return
    assert fit["status"] == "interior"

    def model(z):
        amp, d, k = np.exp(z)
        return amp * np.exp(-k*np.log1p(x/d))

    def jac(z):
        _, d, k = np.exp(z)
        return model(z)[:,None]*np.column_stack((np.ones(len(x)),k*x/(x+d),-k*np.log1p(x/d)))

    starts = [np.log([p[0],d,np.log(p[0]/p[-1])/np.log1p(x[-1]/d)]) for d in [2.,20.,200.]]
    r = nonlinear(p,s,model,jac,starts,lambda z: True)
    assert abs(2*r.cost - fit["chi2"]) < 1.e-6
    u = np.exp(fit["log_C"] - fit["k"]*np.log(np.log(n)+fit["c0"]))
    assert np.max(abs(u-model(r.x))/s) < 1.e-4


def capped_check(n,p,s,cap):
    """Reproduce the legacy score. Not used in the uncapped optimization."""
    # Variables are log C, log(d) where d = log n_min + c0, log k.
    x = np.log(n/n[0])
    def err(z):
        logC,d,k = z[0], np.exp(z[1]), np.exp(z[2])
        return (np.exp(logC-k*np.log(x+d))-p)/s
    def jac(z):
        d,k = np.exp(z[1:])
        f = (err(z) + p/s)[:,None]
        return f*np.column_stack((np.ones_like(x),-k*d/(x+d),-k*np.log(x+d)))
    logcap = np.log(cap)
    d = 1.5*logcap
    initial = [logcap,np.log(d),np.log((logcap-np.log(p[0]))/np.log(d))]
    r = least_squares(err,initial,jac=jac,bounds=(-np.inf,[logcap,np.inf,np.inf]),
                      x_scale='jac',max_nfev=1000,gtol=1.e-12,xtol=1.e-13,ftol=1.e-13)
    assert r.success and abs(r.x[0]-logcap)<1.e-7
    print(f"C <= {cap:.0e}, C/cap={np.exp(r.x[0]-logcap):.8f}, "
          f"c0={np.exp(r.x[1])-np.log(n[0]):.5f}, k={np.exp(r.x[2]):.5f}, chi2={2*r.cost:.6f}")

def check_summary(data):
    record = json.loads((ROOT / "result.json").read_text())["fit_summary"]
    for index,tag in enumerate(TAGS):
        a = data["series"][tag]["fits"]["0.25"]
        assert record["n_max"][index] == max(data["series"][tag]["ns"])
        for field,key,digits in (("beta_ranges_varied_w","mult_beta_range",4),
                                 ("chi2_P_ranges_varied_w","mult_chi2_range",2)):
            assert record[field][index] == [round(x,digits) for x in a[key]]
        for field,key in (("uncapped_shifted_log_chi2_P_infimum_at_power_limit","polylog"),
                          ("reciprocal_power_chi2_inverse_P","pade_free"),
                          ("reciprocal_log_chi2_inverse_P","log_corrected"),
                          ("reciprocal_power_chi2_P","pade_P"),
                          ("reciprocal_log_chi2_P","log_corrected_P")):
            assert record[field][index] == round(a[key]["chi2"],3)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable checks.")
    source = Path(sys.argv[1]) if len(sys.argv)>1 else ROOT / "data_summary.json"
    data = json.loads(source.read_text())
    check_summary(data)
    total, windows, errors = 0, 0, []
    for tag,length in zip(TAGS,(7,8,6)):
        series = data["series"][tag]
        assert tuple(series["ns"]) == SIZES[:length]
        files = [get_points(ROOT / "data" / f"prod_{tag}_n{n}.dat") for n in SIZES[:length]]
        print(f"{tag} a=0.25, historical amplitude caps only")
        n,p,s = np.array([row["0.25"] for row in files]).T
        for cap in (1.e5,1.e12):
            capped_check(n,p,s,cap)
        cases = [(a,slice(None),series["fits"][a]) for a in FRACTIONS]
        for cut,sl in (("ge201",slice(1,None)), ("ge401",slice(2,None)), ("omit_largest",slice(None,-1))):
            cases.append(("0.25", sl, series["sensitivity_025"][cut]))
        for a,sl,fit in cases:
            n,p,s = np.array([row[a] for row in files[sl]]).T
            windows += 1
            varied = fit["mult_free_beta"]
            assert tuple(varied) == GRID
            for w,item in varied.items():
                assert item["dof"] == len(n)-3 and item["w"] == float(w)
                try:
                    errors.append(check_mult(n,p,s,float(w),item))
                except Exception as error:
                    raise ValueError((tag,a,sl,w)) from error
                total += 1
            for key,items in (("mult_beta_range",[t["beta"] for t in varied.values()]),
                              ("mult_chi2_range",[t["chi2"] for t in varied.values()])):
                assert fit[key] == [min(items),max(items)]
            for key,log in (("pade_free",False),("log_corrected",True)):
                check_reciprocal(n,p,s,fit[key],log)
                key2 = "log_corrected_P" if log else "pade_P"
                check_reciprocal(n,p,s,fit[key2],log,True)
            check_shift(n,p,s,fit["polylog"],fit["power_P"])
        print(f"{tag}: simultaneous fits agree for {len(cases)} data windows")
    print(f"Checked {total} varied-w and {4*windows} reciprocal fits and the result.json summary.")
    print("Largest varied-w absolute differences in chi2 and beta:",np.max(errors,axis=0))


if __name__ == "__main__":
    main()
