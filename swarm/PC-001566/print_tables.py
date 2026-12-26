#!/usr/bin/env python3
"""Recreate the validation, thin-film, discretization and cost numbers from the archive.

Use review_spectra.py for the two thick-slab checks and 10 um breakdown.
"""
import os
for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
import numpy as np
import analyze_spectra as A
from review_spectra import ARCHIVE as S, STATIC, ECHO, MOVING, DATA

ORDERS = ("1", "3", "5", "7")
PAIRS = [
    ("c1_eps1e-2", "c1_ref"), ("c1_eps1e-3", "c1_ref"), ("c1_eps1e-4", "c1_ref"),
    ("c1_sr2", "c1_ref"), ("c1_sr4", "c1_ref"),
    ("c1_sr2", "c1_eps1e-3"), ("c1_sr4", "c1_eps1e-3"), ("c1_sr4", "c1_sr2"),
    ("c1_Nk16", "c1_Nk64"), ("c1_sr2", "c1_Nk64"),
    ("c1_M8", "c1_M24"), ("c1_sr2", "c1_M24"), ("c1_M16", "c1_M24"),
    ("c1_dr200", "c1_dr50"), ("c1_sr2", "c1_dr50"),
    ("c1_dz20", "c1_dz5"), ("c1_sr2", "c1_dz5"),
    ("c1_sr2", "c1_dt10"), ("c1_dt14", "c1_dt10"),
    ("c1_sr2", "c1_Rmax14"),
]
THIN = ("siA_w5_L0.05", "nl_L1_strong", "siA_w5_L5.0", "siB_w5_L1.0", "siB_w5_L5.0",
        "c1_sr2", "conv_ref_L5", STATIC, MOVING, ECHO)
COST = ("c1_ref", "scale_naive_L2.0", "conv_ref_L5", "scale_ms4_L1.0", "scale_ms4_L2.0",
        "scale_ms4_L5.0", STATIC, MOVING, ECHO, "siA_w25_L20.0", "siA_w25_L50.0")


def errors(k, ref, side="T"):
    return np.array([100*abs(S[k]["h"+side][h]["U_J"]/S[ref]["h"+side][h]["U_J"]-1)
                     for h in ORDERS])


def airy_reference(m, t0_fs, nfft=65536):
    """Normal incidence, Gaussian-weighted Airy powers on the driver interval."""
    t = (np.arange(m["Nt"]) * m["dt_as"] * .001 - t0_fs)*1e-15
    sigma = m["fwhm_fs"]*1e-15/(2*np.sqrt(np.log(2.0)))
    om0 = 2*np.pi*A.C0/(m["lam0_um"]*1e-6)
    drive = np.exp(-.5*(t/sigma)**2)*np.cos(om0*t)
    spectrum = np.abs(np.fft.rfft(drive, n=nfft))**2
    energy = np.fft.rfftfreq(nfft, m["dt_as"]*1e-18)*2*np.pi*A.HBAR/A.QE
    mask = (energy >= .50) & (energy <= .74)
    e, weight = energy[mask], spectrum[mask]
    amps = A.airy_slab_rt(e, m["L_um"]*1e-6, model=m["model"], T2_fs=m["T2_fs"])
    return [np.trapezoid(np.abs(a)**2*weight, e)/np.trapezoid(weight,e) for a in amps]


def axial_scale():
    """Symbol of the interior staggered derivative for a sinusoidal test wave."""
    for h in (1,3):
        energy = 2*np.pi*A.HBAR*A.C0*h/(2.e-6*A.QE)
        n = np.sqrt(A.eps_si_model(np.array([energy]),model="A"))[0].real
        wavelength = 2000/(h*n)
        for dz in (10,20,40):
            x = 2*np.pi*dz/wavelength
            ratio = 2*((9/8)*np.sin(x/2) - np.sin(3*x/2)/24)/x
            print(f"H{h} test wave, {dz} nm pitch, Re n {n:.6f}, wavelength {wavelength:.4f} nm,"
                  f" cells per period {wavelength/dz:.4f}, derivative change {100*(ratio-1):+.7g}%")


def validation():
    print("Vacuum T and leakage R", *(S["bench_vac2"]["meta"][key] for key in ("T_frac", "R_frac")))
    print("Weighted normal-incidence Airy vs archived finite-beam fluxes")
    for k in ("bench_linL2", "bench_linA3", "bench_linB", "lowfield_sbe"):
        m = S[k]["meta"]
        r, t = airy_reference(m, 48 if k in ("bench_linL2", "lowfield_sbe") else 85)
        print(f"{k:15} theory {r:.7f} {t:.7f}   FDTD {m['R_frac']:.7f} {m['T_frac']:.7f}"
              f"   deltas {m['R_frac']-r:+.7f} {m['T_frac']-t:+.7f}")
    print("Model diagnostics")
    for label in ("A","B"):
        e = np.array([.62,1.86,4.34,5.58])
        n = np.sqrt(A.eps_si_model(e, model=label))
        alpha = 2*n.imag*e*A.QE/(A.HBAR*A.C0)*1e-6
        print(label, "n+i k", n, "absorption coefficient per um", alpha)
    print("Crystal wavelengths and Rayleigh range at L=50 um:",
          50*3.453/2, np.pi*3.453*2.5**2/2)
    print("Peak GW/cm²", A.EPS0*A.C0*4.32e9**2/2*1e-13)
    print("UV oscillator strength in eV^2", (11.921 - 1 - 4.7373)*(10.0**2-.62**2))
    for u in (0.,np.pi):
        print("Band endpoints, gap eV, dipole au",
              np.dot(A.AC_EV-A.AV_EV,np.cos(u*np.arange(4))), np.dot(A.AT_AU,np.cos(u*np.arange(5))))
    for k in ("conv_ref_L5","siA_w25_L20.0","siA_w25_L50.0"):
        print(k,"angular integral / Poynting log, relative difference (%)",
              [100*(S[k]["Parseval_"+side+"_ang"]/S[k]["meta"]["E_"+side+"_J"]-1) for side in "RT"])


def main():
    validation()
    axial_scale()
    print("\n1 um. Absolute percent differences from reference, fixed bands H1 H3 H5 H7, T then R")
    for k, ref in PAIRS:
        print(f"{k:12} {ref:12}", " ".join(f"{v:10.5g}" for side in "TR" for v in errors(k,ref,side)))
    print("\n1 um. Signed changes to c1_sr2 from each named starting case")
    for ref in ("c1_sr4", "c1_dz5", "c1_dr50", "c1_dt10"):
        for side in "TR":
            a, b = S["c1_sr2"]["h"+side], S[ref]["h"+side]
            print(ref, side, "U %", *(f"{100*(a[h]['U_J']/b[h]['U_J']-1):+.7g}" for h in ORDERS),
                  "axis %", *(f"{100*(a[h]['dUdO_0']/b[h]['dUdO_0']-1):+.5f}" for h in ORDERS),
                  "rms change, degrees", *(f"{a[h]['theta_rms_deg']-b[h]['theta_rms_deg']:+.5f}" for h in ORDERS))
    print("\n1 um. Actual dr (nm), dz (nm), dt (as) and radial sampling interval (nm)")
    for k in ("c1_sr2", "c1_dr50", "c1_dr200", "c1_dz5", "c1_dz20", "c1_dt14", "c1_dt10"):
        m = S[k]["meta"]
        print(k,m["dr_nm"],m["dz_nm"],m["dt_as"],m["sr"]*m["dr_nm"])
    print("\nThin-sample diagnostics, fixed order bands H1 H3 H5 H7")
    for k in THIN:
        m = S[k]["meta"]
        print(f"{k} L={m['L_um']} w0={m['w0_um']} R={m['R_frac']} T={m['T_frac']}")
        for which in ("R", "T"):
            d = S[k]["h"+which]
            print("  ",which, "U (J)",*(f"{d[h]['U_J']:.6g}" for h in ORDERS),
                  "centroids",*(f"{d[h]['q_centroid']:.5f}" for h in ORDERS))
    print("\nArchived measurements with one solver thread, timings in s and RSS in MiB")
    for k in COST:
        m = S[k]["meta"]
        print(f"{k:20} {m['L_um']:4.1f} um  sr={m['sr']} M={m['M_lin']} window={m['use_mw']}"
              f" Nt={m['Nt']} Nz={m['Nz_win']}/{m['Nz_glob']} "
              f"{m['wall_s']:8.2f} SBE {m['sbe_wall_s']:7.2f} RSS {m['peak_rss_mb']:6.2f}"
              f" R={m['R_frac']:.7f} T={m['T_frac']:.7f} Rad={m['Rad_frac']:.7f}"
              f" mean nodes {m['mean_sbe_slots']:.2f}")
    with np.load(DATA/"siA_w25_L50.0_axial.npz") as d:
        z = d["z_um"]
        e = d["peak_Ex"].astype(float)
        near = e[(z>=47)&(z<=49)].mean()
        fringe = e[(z>=49.5)&(z<=50)].max()
        print("Sampled axial maxima. Mean at 47-49 and largest at 49.5-50 um, V/m",near,fringe)


if __name__ == "__main__":
    main()
