#!/usr/bin/env python3
"""Refit the reference temperature and descriptive log-rate slopes from CSVs."""
import argparse
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit
from audit_rates import PRIMARY, BONDS, ROOT, definition, read_csv

def mct_log(t, log_a, tc, gamma):
    return log_a - gamma * np.log(t - tc)

def fit_relaxation(rows):
    """Fit log(tau) vs T, excluding the high-T and uncrossed points."""
    points = [(float(r["T"]), float(r["tau_Fs_CR"])) for r in rows]
    x, tau = np.array([(t,y) for t,y in points if t<=0.25 and y>0 and np.isfinite(y)]).T
    par, cov = curve_fit(mct_log,x,np.log(tau),p0=[1.,.11,2.5],
                         bounds=([-10,.05,.5],[10,.133,8.]))
    residual = np.log(tau) - mct_log(x,*par)
    return len(x), par, np.sqrt(np.diag(cov)), np.sqrt(np.mean(residual**2))

def slopes(rates, spec, low, high):
    """Unweighted straight lines for log(k) against 1/T on the given interval."""
    rows = [r for r in rates if definition(r)==spec and low<=float(r["T"])<=high]
    x = 1/np.array([float(r["T"]) for r in rows])
    fit = []
    for col in ("kp_unf", "kp_fac"):
        y = np.array([float(r[col]) for r in rows])
        if not np.all(y>0):
            raise ValueError(f"Undefined log-rate in {col}, {spec} on [{low}, {high}]")
        slope, intercept = np.polyfit(x,np.log(y),1)
        rms = np.sqrt(np.mean((np.log(y)-slope*x-intercept)**2))
        fit.append((-slope,rms))
    return len(x), fit[0], fit[1]

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data",type=Path,default=ROOT / "data")
    args = ap.parse_args()
    n, par, err, rms = fit_relaxation(read_csv(args.data / "relaxation_times.csv"))
    print(f"Scattering fit at {n} temperatures (log tau, unweighted)")
    for name, val, se in zip(("log A","T_MCT","gamma"),par,err):
        print(f"{name:8} {val:.6f} +/- {se:.6f} (fit covariance)")
    print(f"log RMSE {rms:.5f}")
    print(f"0.095/T_MCT {0.095/par[1]:.4f}   0.095/0.070 {0.095/.070:.4f}")
    rates = read_csv(args.data / "main_rates.csv")
    print("Descriptive log-rate fits (width, T interval, points, slopes, ratio, log RMSEs)")
    for spec,low,high in [
        (PRIMARY,.095,.150), (PRIMARY,.085,.150), (PRIMARY,.085,.200),
        (("IS","isa=0.25_R=2.50_K=1",20.),.085,.150),
        (BONDS,.105,.150), (("CELL","a=0.30_lc=2.0_Kh=2_Kc=1",10.),.085,.150)]:
        n, (u,ru), (f,rf) = slopes(rates,spec,low,high)
        print(f"{spec[0]:5} {spec[2]:3g}  {low:.3f}-{high:.3f}  {n}  "
              f"unf {u:.5f}  fac {f:.5f}  ratio {u/f:.4f}   {ru:.4f} {rf:.4f}")

if __name__ == "__main__":
    main()
