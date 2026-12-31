# PC-004379: ACCE (Amplitude-Level Complex-Pole CEEX Extraction)

Executable beyond-$Z$-pole pseudo-observable extraction framework for near-$Z$-pole $e^+e^- \to \mu^+\mu^-, \tau^+\tau^-, b\bar b, q\bar q$ ($q=u,d,s,c,b$) analyses across $\sqrt{s} = 87.9\text{--}94.3\text{ GeV}$ (`verdict: partial`).

All four validation suites and all numbers reported across `solution.md`, `result.json`, and this `README.md` are reproduced verbatim from the single final version of the code in this folder.

## Files

- `ew_core.py`: Complex-pole $\leftrightarrow$ running-width mapping with $Z_{\rm pole} = 1/(1 + i\bar\Gamma_Z/\bar M_Z)$, complex $\alpha_{\rm em}(s)$ and $\Pi_{\gamma Z}(s)$, 1-loop $WW/ZZ$ weak boxes (`xi=1`), IR-subtracted $\gamma\gamma/\gamma Z$ QED boxes (`BVR_CBoxGZ` and exact $M_Z\to 0$ limit), $\mathcal{O}(\alpha_s^4)$ QCD + $b$ axial singlet, exact tree-level $\tau/b/c$ mass terms, complex-pole Laurent expansion ($N=0\text{--}3$), and Warsaw-basis dimension-6 SMEFT (vertex, 4-fermion, EW dipole) amplitudes.
- `qed_engine.py`: Deterministic `ACCE-Quad` integrator (`order=0..3`) with coherent YFS/CEEX soft+collinear resummation, finite YFS interference exponent $Y_X^{\rm fin}(c)$, exact $\mathcal{O}(\alpha^1)$ Bardin hard non-soft IFI remainder, exact Hermitian asymmetric interference, and analytic linear $\mathcal{O}(\alpha^1)$ additive/convoluted IFI modes; exclusive multi-photon `ACCE-MC` generator with Ward-verified $2\to 3$ Weyl currents and WT-diff reweighting; fair LEP-style PO baselines (`L0`–`L4`); exact $\mathcal{O}(\alpha^1)$ analytical benchmarks `exact_o1_bardin_ifi` (Bardin et al. NPB 351) and `exact_o1_analytical` (Jadach & Yost `arXiv:1801.08611`).
- `run_validation.py`: Full driver generating all four validation suites (`1`, `2`, `3`, `4`).
- `data/suite1_benchmarks.json`: Internal checks, Ward identities, Laurent convergence, exact $\mathcal{O}(\alpha^1)$ IFI benchmark, physical IFI / `ACRAIC` comparison, and `ACCE-MC` vs `ACCE-Quad`.
- `data/suite2_convergence.json`: Quadrature, perturbative order (`0..3`), $k_0$, partition-truncation, MC-statistics, and weak-box 3-simplex convergence tables.
- `data/suite3_closure.json`: Matched-grid closure tests (`L0`–`L3`, `ACCE_RunningWidth`, SM EW/QED component ablations, tight-hadronic $v_{\rm had}<0.20$, `O3` vs `O2` cross-order, exclusive-cut `ACCE-MC` WT-diff, and `L4` cut-rounding bias).
- `data/suite4_bsm_fim.json`: Pure-PO BSM failure modes, $21\times 12$ normalized response matrix, $\mu$-sector Fisher/SVD identifiability, angular binning convergence, and chiral dipole 95% CL reach.
- `solution.md`: Complete technical report and tables.
- `result.json`: Structured summary of verdict, claim, verification, and open items.

## Reproduction

Requires Python 3 with NumPy and SciPy. Run all self-tests and regenerate all four suites on 1 CPU core:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 ew_core.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 qed_engine.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 run_validation.py
```

Individual suites can be run via `python3 run_validation.py 1`, `2`, `3`, or `4`.

## Headline Regenerated Results (verbatim from `data/*.json`)

- **Propagator equivalence (Suite 1):** Complex-pole (with $Z_{\rm pole}$) vs running-width propagators agree to `7.795e-15` (`hard_dsigma_dcos` to `9.211e-15`), and switching only the propagator (`ACCE_RunningWidth`) closes identically (`chi2/dof = 0.000`, `0.0 sigma`).
- **Exact $\mathcal{O}(\alpha^1)$ IFI benchmark (Suite 1h):** Across all 12 $(\sqrt{s}, v_{\max})$ points (`87.9/91.19/94.69 GeV` $\times$ `0.002/0.05/0.20/0.99`), coherent `ACCE-Quad` (`order=1`, `use_qed_boxes=True`, scaled $\alpha$) agrees with exact analytical Bardin et al. NPB 351 hemisphere $\Delta A_{\rm FB}$ to $\max|\text{err}| = 5.28\times 10^{-6}$ ($\le 7.40\times 10^{-7}$ for $v\le 0.05$, $\le 6.27\times 10^{-7}$ on-peak across all $v_{\max}$; `o1_additive` $\le 5.15\times 10^{-6}$). On-peak at $v<0.99$, $\Delta A_{\rm FB}^{\rm hem} = +0.000255$ (and physical $\mathcal{O}(\alpha^2)$ IFI at $c<0.95$ gives $+0.00079$), matching `arXiv:1801.08611` $\mathcal{O}(\Gamma_Z/M_Z) < 10^{-3}$ suppression.
- **Fair LEP-style PO closure (Suite 3A, 49 obs, 8 params, dof = 41, matched $\mathcal{O}(\alpha^2)$ QED & fixed SM EW inputs):**
  - `L3` (coherent exponentiated IFI): `chi2/dof = 0.000`, `0.0 sigma`.
  - `L0` (inclusive FSR, no IFI): `chi2/dof = 1.02e5` (`dGamma_Z = +120.14 MeV` at bound).
  - `L1` (cut FSR, no IFI): `chi2/dof = 1.11e4` (`dAFB_mu(87.9) = +671.8 sigma`, `dsin2 = -364.6 sigma`).
  - `L2` (additive $\mathcal{O}(\alpha^1)$ IFI): `chi2/dof = 7.73e3` (`dM_Z = -4.64 MeV`, `dGamma_Z = -39.22 MeV`, `dAFB_mu(87.9) = -255.8 sigma`).
  - `L2c` (ISR$\times$FSR-convoluted linear $\mathcal{O}(\alpha^1)$ IFI): `chi2/dof = 3.70` (`dAFB_mu(87.9) = -10.7 sigma`, `dGamma_Z = -0.602 MeV [-6.0 sigma]`, `dsin2 = +5.2 sigma`).
- **Component-sensitivity ablations & cross-order closure (Suites 3A, 3C):** `ACCE_NoImGZ` `chi2/dof = 2.58` (`-14.5 sigma` in `sin^2`), `ACCE_NoWeakBox` `9.43` (`+19.6 sigma` in `Gamma_Z`), `ACCE_EffBornOnly` `13.3` (`-206.0 sigma` in `sin^2`), `ACCE_O1` `242` (`-48.0 sigma` in `Gamma_Z`, max pull `84.6 sigma`), `ACCE_Full_grid16_vs_24` `0.253` (max pull `1.61 sigma`), and `O3` truth vs `O2` fit `chi2/dof = 0.1092` (max pull `+2.325 sigma`, `+0.233 MeV` in `Gamma_Z`).
- **Exclusive-cut MC WT-diff & BSM failure modes (Suites 3B, 4):** 5-parameter WT-diff closes within `[-1.48, +1.15] sigma` MC stat err (`chi2/dof = 1.996`); naive `L4` acollinearity proxy shifts acceptance by `+4.65%` on-peak and `+34.14%` at `94.30 GeV`. Pure-PO (`L3`) fit under `C_ll = +1` at `5 TeV` (`10 TeV`) leaves `chi2_PO = 1014.15` (`63.40`) from `chi2_SM = 1691.84` (`105.76`), with fake `dGamma_Z = -1.2337` (`-0.3085`) MeV; `C_b^Z` at `5 TeV` is absorbed from `56.53` to `0.54` with fake `R_mu/R_tau = -3.99/-4.00 sigma`, `R_b = -2.54 sigma`. `D_7pt_10bin` Fisher SVD gives exact rank `8/9` (`cond = 9.49e11`, parity null vector `+0.7071 C_le^{e mu} - 0.7071 C_le^{mu e}`, `Lam95_marg(C_ll) = 1.56 TeV`).
