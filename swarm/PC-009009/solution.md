# PC-009009 — Redshift-Dependent Merger Rate $R(z)$ of Clustered Primordial Black Holes

**Claim:** Partial result (`verdict: "partial"` in `result.json`).  
**Reproduction (<= 2 CPU cores, fully self-contained, zero external data dependencies):**
```bash
bash run_all.sh
```

---

## Executive Summary

We construct a self-contained, reproducible comoving merger-rate framework $R(z; f_{\rm PBH}, \xi_c, \alpha, \sigma)$ for stellar-mass primordial black holes (PBHs; fiducial $m_c = 30\,M_\odot$, plus $m = 10\,M_\odot$ for the top-hat cluster benchmark) embedded in a collisionless CDM background ($f_{\rm PBH} \equiv \Omega_{\rm PBH}/\Omega_{\rm DM} \in [10^{-8}, 1]$) with power-law initial clustering $\xi(r) = \xi_c (r/x_*)^{-\alpha}$ ($x_* = 1\,\mathrm{Mpc}$, $\alpha = 1.5$ fiducial; $\alpha = 1.2, 1.8$ checked). The pipeline integrates five components from first principles:

1. **Self-contained Newtonian 3-body scattering kernels (`src/threebody_kernels.cpp`, C++17):** Uses Mikkola & Tanikawa (1999) Logarithmic Hamiltonian (LogH) leapfrog with Gragg–Bulirsch–Stoer extrapolation (exact two-body collision regularization) to derive directly:
   - **Suite 1 (`data/kernels_suite1.json`):** Unequal-mass early 3-body collapse over a 30-point $(q, \mu_3)$ hierarchical grid ($y_t \in [1.5, 4.0]$) plus a 12-point $y_t \in [1.0, 4.0]$ grid, benchmarked in `data/benchmark_2404.json` against Raidal, Vaskonen & Veermäe (`arXiv:2404.08416`) Eqs. (81) and (84).
   - **Suite 2 (`data/kernels_suite2.json`, `data/kernels_suite2.csv`):** Equal-mass binary–single scattering across $v_\infty \in [0.03, 3.0]$, $j_0 \in [0.01, 0.5]$, and ODE tolerances $10^{-9}\text{--}10^{-11}$, directly supplying the reference hard-scattering and distant tidal-diffusion constants (`q=1, mu3=0.5, j0=0.01, v_inf=0.1`: $\gamma_{\rm close} = 1.634$, $\overline{\Delta E/E} = 0.458$, median $0.253$, $p_{\rm ej,2} = 0.415$, $\sigma_{\tau 10}/\sigma_{\rm Eq49} = 5.22$, and distant tidal diffusion $C_{\rm diff,\perp} = 6.68 \Rightarrow C_{\rm tide} = 3.005$) with zero energy-conservation failures (`f_badE = 0.0000`, $\max|\Delta E/E| = 1.46\times 10^{-6}$, $\max|\Delta\mathbf{L}| = 3.03\times 10^{-9}$).
2. **Early two-body clustered channel $R_{\rm E2}(z)$ (`src/e2_clustered.py`):** Evaluates Kasai, Kawasaki, Murai & Neda (`arXiv:2604.19316`) Eq. (86) using Ogata (2005) double-exponential Hankel quadrature and exact $j_{\rm req}(x_{\rm lo})=1$ root bracketing (`<0.04%` convergence across all regimes), extended to $z \in [0, 1000]$, controlled weak clustering $\xi_c = 10^{-6}, 10^{-5}$, strong clustering $\xi_c = 10^{-2}\text{--}10^2$, and both monochromatic ($\sigma = 0$) and lognormal ($\sigma = 0.6$) birth mass spectra, benchmarked against `2604.19316` Fig. 5 and the Poisson limit (`2404.08416` Eq. 101).
3. **Early three-body channel $R_{\rm E3}(z)$ and validity boundary (`src/e3_clustered.py`):** Consumes local `data/kernels_suite1.json` with radiation-era decoupling thresholds $\delta_{\rm pair}, \delta_{\rm NN} \ge \delta_{\rm th}(f_{\rm PBH})$ and tracks $\Gamma(y_{\rm dec})$, $f_{\rm crowd} = P(\Gamma(y_{\rm dec}) > 1)$, $\xi(y_{\rm dec})$, and the Kirkwood three-point sensitivity ratio across $\xi_c \in \{0, 10^{-6}, 10^{-5}, 10^{-2}, 1, 10^2\}$. Unified total rates $R_{\rm total} = R_{\rm E2} + R_{\rm E3} + R_{\rm L2} + R_{\rm L3}$ are claimed **only** in the controlled uncrowded regime where $f_{\rm crowd} = 0$ and $\xi(y_{\rm dec}) \le 1$ (on our full multi-channel grid: unclustered $\xi_c = 0$ and weak clustering $\xi_c = 10^{-6}, 10^{-5}$ at $f_{\rm PBH} \le 0.1$, bounded by $\Gamma(y_{\rm dec})=1$ at $f_{\rm PBH} = 0.1765, 0.1641, 0.1027$ respectively, or at fixed $f_{\rm PBH} = 0.1$ by $\xi_c = 1.07\times 10^{-5}$). At $\xi_c = 10^{-6}$ ($\xi(y_{\rm dec}) = 0.025\text{--}0.027$) three-point sensitivity is strictly perturbative (`1.07–1.08×` on $R_{\rm E3}$); at $\xi_c = 10^{-5}$ ($\xi(y_{\rm dec}) = 0.25\text{--}0.27$), both the factorized $R_{\rm E3}$ baseline and the Kirkwood three-point superposition upper envelope (`2.14–2.45×` on $R_{\rm E3}$) are computed across all redshifts. Wherever $f_{\rm crowd} = 1$ or $\xi(y_{\rm dec}) \gg 1$ (including $\xi_c = 0, 10^{-6}, 10^{-5}$ at $f_{\rm PBH} = 1$ and all $\xi_c \ge 0.01$ at $f_{\rm PBH} \ge 10^{-3}$), isolated-triplet $R_{\rm E3}$ is flagged as uncontrolled and excluded from total-rate estimates and LVK comparisons.
4. **Time-step-converged continuous-time jump-diffusion MC in clusters and mixed PBH+CDM halos (`src/halo_mc.cpp`, C++17):** Evolves binaries using exact event-driven (Gillespie) strong encounters, exact bounded focusing-to-geometric distant tidal diffusion $F_{\rm geom}(u) = 1 + 2u - 2u^2\ln(1+1/u) \in [1, 2]$, 2D Jacobi/Wright–Fisher disk diffusion preserving $P_{\rm th}(j) = 2j$ with zero boundary artifact at $j = 1$, and adaptive Strang-split Peters (1964) RK4 GW evolution controlled by $\epsilon_j$ to resolve the diffusive loss-cone crossing time $t_{\rm lc} = j_{\rm lc}^2 / D_0$. Tests both Stasenko (`arXiv:2506.11290`) top-hat clusters and Aljaf & Cholis (`arXiv:2512.12227`) evolving mixed PBH+CDM NFW halos (including Poisson and $\xi_c = 10^{-5}$ isocurvature minihalos) using the Suite-2 parameters read directly from `data/kernels_suite2.json`.
5. **Late dynamical capture $R_{\rm L2}(z) + R_{\rm L3}(z)$ (`src/late_captures.py`), fine-grid LVK crossing analysis & controlled SGWB $\Omega_{\rm gw}(\nu)$ (`src/sgwb_and_unify.py`):** Exact Peters & Mathews (1963) hyperbolic GW capture + causal formation-redshift integration for 3-body binary formation in Press–Schechter and Sheth–Tormen + NFW halos ($z \in [0, 30]$, including $\xi_c = 10^{-5}$), a 120-point fine-$f_{\rm PBH}$ grid with Brent root-finding (`data/lvk_z0_fine_grid.csv`) against LVK GWTC-3 (`17.9–44 Gpc^-3 yr^-1`), and Ajith et al. (2008/2011) IMR stochastic GW backgrounds tested against LVK O3 isotropic SGWB limits (`arXiv:2101.12130`: $\le 5.8\times 10^{-9}$ flat, $\le 3.4\times 10^{-9}$ for $\alpha = 2/3$ at 25 Hz) strictly within the controlled regime.

### Key Quantitative Findings

1. **Controlled unified $R(z)$ for unclustered ($\xi_c = 0$) and weakly clustered ($\xi_c = 10^{-6}, 10^{-5}$) PBHs, plus the exact breakdown boundary:** For $m = 30\,M_\odot$ monochromatic PBHs ($\alpha = 1.5$):
   - **Unclustered ($\xi_c = 0, f_{\rm PBH} \le 0.1$, $\Gamma(y_{\rm dec}) \le 0.634$):** Unified $R_{\rm total,unif}(z=0, 2, 10)$ is `3.88, 21.9, 80.4 Gpc^-3 yr^-1` at $f_{\rm PBH} = 10^{-3}$ (E2-dominated; static-$S_L$ `3.41` at $z=0$), `23.6, 1.14e3, 4.50e3` at $f_{\rm PBH} = 10^{-2}$ (`14.5` static-$S_L$), and `196, 667, 4.38e3` at $f_{\rm PBH} = 0.1$ (`187` static-$S_L$, where calibrated $R_{\rm E3}(0) = 179$ genuinely overtakes $R_{\rm E2,unif}(0) = 16.4$, or `7.76` static-$S_L$).
   - **Weak clustering ($\xi_c = 10^{-6}$ and $10^{-5}$, $f_{\rm PBH} \le 0.1$):** At strictly perturbative $\xi_c = 10^{-6}$ ($\xi(y_{\rm dec}) = 0.025\text{--}0.027$, $\Gamma(y_{\rm dec}) \le 0.668$, `<8%` three-point sensitivity), $R_{\rm total,unif}(z=0, 2, 10)$ is `4.13, 23.3, 86.1` ($f=10^{-3}$), `25.8, 1.23e3, 4.88e3` ($f=10^{-2}$), and `243, 830, 5.50e3` ($f=0.1$; Kirkwood `260, 886, 5.78e3`). At the upper edge $\xi_c = 10^{-5}$ ($\xi(y_{\rm dec}) = 0.25\text{--}0.27 \le 1$, $\Gamma(y_{\rm dec}) \le 0.977 < 1$), full multi-channel unified $R_{\rm total,unif}(z=0, 2, 10)$ rises to `6.32, 36.3, 137` at $f_{\rm PBH} = 10^{-3}$ (E2-dominated; static-$S_L$ `5.55`, Kirkwood indistinguishable at `<0.03%`), `44.7, 2.01e3, 8.18e3` at $f_{\rm PBH} = 10^{-2}$ (static-$S_L$ `27.6`, Kirkwood `28.9` at $z=0$, `46.0` unified), and `785, 2.70e3, 1.71e4` at $f_{\rm PBH} = 0.1$ (`1.78e3, 6.14e3, 3.55e4` under Kirkwood $R_{\rm E3}$; static-$S_L$ `732` factorized to `1.72e3` Kirkwood, with $R_{\rm E2,stat}(0) = 46.8$, $R_{\rm E3}(0) = 686\text{--}1{,}678$, and $R_{\rm L2}+R_{\rm L3}(0) = 3.90\times 10^{-2}$).
   - **Breakdown boundary ($\xi_c \ge 0.01$ or $f_{\rm PBH} = 1$):** For $\alpha = 1.5$, $\xi(y_{\rm dec}) \approx 2.52\times 10^4 \xi_c$. By $\xi_c = 0.01$, $\xi(y_{\rm dec}) = 252$ and $\Gamma(y_{\rm dec}) = 3.70$ already at $f_{\rm PBH} = 10^{-3}$ (Kirkwood/factorized ratio `3,144×`, rising to `1.17×10^6×` at $\xi_c = 1, f = 10^{-2}$ and `1.17×10^8×` at $\xi_c = 100, f = 10^{-4}$). Thus, for $\xi_c \ge 0.01$ (and for $\xi_c = 0, 10^{-5}$ at $f_{\rm PBH} = 1$ where $\Gamma(y_{\rm dec}) = 2.53, 4.70$), isolated-triplet theory is uncontrolled and total rates / LVK comparisons are not claimed; only $R_{\rm E2}(z)$ (e.g. `46.0, 183, 1.18e3` at $\xi_c = 0.01, f = 10^{-3}$) and $R_{\rm L2} + R_{\rm L3}$ are reported separately.
2. **Fine-grid GWTC-3 crossings (`17.9–44 Gpc^-3 yr^-1`) resolve the non-monotonic $S_{L,2604}$ peak-and-trough structure (`data/lvk_z0_fine_grid.csv`, Fig. 9):** Under static $S_{L,2604}$ at $\xi_c = 0$, $R_{\rm total}(z=0)$ rises with $S_L = 1$ to a peak of `120.1 Gpc^-3 yr^-1` at the $N_{cc}=2$ threshold ($f_{\rm PBH} = 7.31\times 10^{-3}$), plunges steeply below the GWTC-3 band to a trough minimum of `5.23 Gpc^-3 yr^-1` at $f_{\rm PBH} = 1.75\times 10^{-2}$ (`9.52, 5.24, 7.59` at $f = 0.0113, 0.0178, 0.0261$), and rises again once $R_{\rm E3}$ overtakes $R_{\rm E2}$. It therefore crosses `17.9` three times (**$f_{\rm PBH} = 2.43\times 10^{-3}$ up, $9.52\times 10^{-3}$ down, $3.94\times 10^{-2}$ up**) and `44.0` three times (**$4.02\times 10^{-3}$ up, $8.11\times 10^{-3}$ down, $5.67\times 10^{-2}$ up**), occupying three disjoint intervals: **$[2.43\times 10^{-3}, 4.02\times 10^{-3}]$**, **$[8.11\times 10^{-3}, 9.52\times 10^{-3}]$**, and **$[3.94\times 10^{-2}, 5.67\times 10^{-2}]$**. Using smooth Hütsi+21 $S_L$ eliminates the dip and yields a single monotonic band crossing at **$f_{\rm PBH} \in [2.43\times 10^{-3}, 4.64\times 10^{-3}]$**. At weak clustering $\xi_c = 10^{-5}$ (static $S_{L,2604}$), the peak rises to `191.2` ($f = 7.05\times 10^{-3}$) and the trough minimum rises to `16.0` (factorized, $f = 1.52\times 10^{-2}$) or `19.6` (Kirkwood, $f = 1.37\times 10^{-2}$), shifting the GWTC-3 intervals to **$[1.85\times 10^{-3}, 3.03\times 10^{-3}]$**, **$[8.76\times 10^{-3}, 1.24\times 10^{-2}]$**, and **$[1.90\times 10^{-2}, 3.20\times 10^{-2}]$** (factorized; or **$[1.85\times 10^{-3}, 3.02\times 10^{-3}]$** and **$[8.80\times 10^{-3}, 2.48\times 10^{-2}]$** under Kirkwood).
3. **Time-step-converged cluster MC refutes Stasenko's $t^{-45/14}$ drop, $t^{-5/8}$ artifact, and $\Omega_{\rm gw} \propto \nu^{-65/28}$ slope:** Reproducing Stasenko (`2506.11290`, $m = 10\,M_\odot, \delta_{\rm PBH} = 1, \sigma = 10\,\mathrm{km\,s}^{-1}, f_{\rm PBH} = 0.01$) with sharp $j_{\rm cut} = 0.5$ yields $R(t_0) = 4.71\times 10^{-3}\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$, 5–200 Myr slope $-3.02$, and 5–50 Hz SGWB slope $-2.22$ ($\Omega_{\rm gw}(25\,\mathrm{Hz}) = 2.74\times 10^{-12}$). With the continuous-time adaptive MC and self-contained Suite-2 kernels at fixed $N = 800{,}000$ binaries, $\epsilon_j = 0.30 \to 0.15 \to 0.075$ converges cleanly to **$R(t_0) = 47.6\pm 5.3 \to 46.8\pm 5.5 \to 44.6\pm 4.5\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$** ($9.9\times 10^3\times$ above sharp $j_{\rm cut}$), **5–200 Myr slope $-0.91 \to -0.89 \to -0.87$**, **post-recoil-ejection merger fraction $f_{\rm ej,mer} = 0.0099 \to 0.0096 \to 0.0094$**, **$\Omega_{\rm gw}(25\,\mathrm{Hz}) = 2.77\times 10^{-9}$** ($1{,}010\times$ boost, near LVK O3's $3.4\times 10^{-9}$ $\alpha = 2/3$ limit), and **5–50 Hz SGWB slope $+0.46$** (positive, refuting $\nu^{-65/28}$). Ablations confirm that removing $j_{\rm cut}$ without hard-binary hardening/$j$-mixing (`noHardJmix`) keeps $R(t_0) = 1.41\times 10^{-2}$ and SGWB slope $-2.13$, while turning off recoil ejection (`noRecoil`) drops $R(t_0)$ to $16.9$ (late slope $-2.68$).
4. **Mixed PBH+CDM halo processing (`2512.12227` Eq. 15 test):** Under `2512.12227`'s orbit-averaged ODEs with proper CDM dilution ($\rho_{\rm int} = f_{\rm PBH}(\Omega_{\rm DM}/\Omega_M)\rho_{\rm env}$, fixed $v_{\rm disp}$, constant $K = 0.20$), $\langle R_{\rm proc}/R_{\rm iso}\rangle_{z\le 2}$ is `+33%` at $f_{\rm PBH} = 1$ (`1.335` pure PS, `1.282` pure ST, `1.331` mixed ODE) and drops monotonically with $f_{\rm PBH}$: **`1.331 -> 1.253 -> 1.170 -> 1.049`** ($f = 1 \to 10^{-3}$). Under continuous-time adaptive MC (`mixed_mc`), $\langle R_{\rm proc}/R_{\rm iso}\rangle_{z\le 2}$ converges to `1.176` vs `1.170` (`0.46%`) on grid/step refinement at $f = 1$, and rises mildly to `1.270` ($f=0.1$), `1.361` ($f=0.01$), and `1.393` ($f=10^{-3}$) because wider early binaries ($a \propto f_{\rm PBH}^{-28/37}$) experience larger dimensionless tidal kicks $\sqrt{D_0 t}/j_{\rm ch} \propto f_{\rm PBH}^{-23/74}$. Including isocurvature minihalos at weak clustering $\xi_c = 10^{-5}$ gives nearly identical boosts (`1.319, 1.358, 1.392` at $f = 0.1, 0.01, 10^{-3}$, vs `1.356, 1.348, 1.392` at $\xi_c = 0$).
5. **Late dynamical captures ($R_{\rm L2}, R_{\rm L3}$):** Subdominant at $z=0$ in all controlled $f_{\rm PBH} \le 0.1$ regimes ($R_{\rm L2}+R_{\rm L3} = 1.07\times 10^{-7}, 8.28\times 10^{-5}, 8.63\times 10^{-2}\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$ for $\xi_c = 0$ and $1.08\times 10^{-7}, 8.50\times 10^{-5}, 3.90\times 10^{-2}$ for $\xi_c = 10^{-5}$ at $f = 10^{-3}, 10^{-2}, 10^{-1}$). At $\xi_c = 0, f = 1$, adding Poisson isocurvature minihalos lifts $R_{\rm L2}(0)$ from `0.341` (adiabatic-only PS, $M \ge 10^4\,M_\odot$) to `2.78` (`16.9` ST) and causal $R_{\rm L3}(0)$ from `1.41e-3` to `10.4` (`18.5` ST). Retaining capped formation-redshift concentrations $c_{\rm iso} = \min(10^3, \max(c_{\rm DM14}, 3.5(1+z_f)))$ lifts $R_{\rm L2}(0)$ by `35–557×` where isocurvature halos collapse early (`272` at $\xi_c=0, f=1$; `0.517` at $\xi_c=10^{-5}, f=0.1$; `63.6` at $\xi_c=10^{-5}, f=1$; `0.119` at $\xi_c=0.01, f=0.1$), and unregularized NFW $R_{\rm L3}$ diverges by `1.43e6×` without relaxation-core regularization ($t_r < t/18$).

---

## 1. Self-Contained Derivation & Verification of Three-Body Kernels

All three-body inputs are generated directly inside this repository by `src/threebody_kernels.cpp` (compiled and run as Step 1 of `run_all.sh`), eliminating all external dependencies.

### 1.1 Integrator, Units & Conservation Checks

In units $G = 1$, inner binary mass $M_{12} = m_0 + m_1 = 1$ ($m_0 = \frac{1}{1+q}$, $m_1 = \frac{q}{1+q}$, $m_2 = \mu_3$), and initial inner semi-major axis $a_0 = 1$, we integrate the exact Newtonian three-body equations of motion using the **Mikkola & Tanikawa (1999)** Logarithmic Hamiltonian ($\Lambda = \ln(T + B) - \ln U$, $B = -E_0$) DKD leapfrog wrapped in 7-level Gragg–Bulirsch–Stoer extrapolation ($n_k \in \{2, 4, 6, 8, 12, 16, 24\}$). This transformation exactly regularizes two-body collisions without gravitational softening, handling ultra-eccentric ($j_0 = 0.01, e_0 = 0.99995$) pericenter passages with machine-scale stability. Termination requires a bound binary $(i, j)$ ($\epsilon_{ij} < 0$), an unbound outward-moving third body $k$ ($\mathbf{R}_k \cdot \mathbf{V}_k > 0$, $\epsilon_k > 0$, $R_k \ge \max(R_{\rm esc}, 10 a_{ij})$, tidal ratio $(m_k/M_{ij})(a_{ij}/R_k)^3 < 5\times 10^{-4}$), or complete three-body ionization when $E_0 > 0$. Any run with $|\Delta E / E_0| > 10^{-5}$ is rejected and counted in `f_badE`.

### 1.2 Suite 2: Binary–Single Scattering Constants (`data/kernels_suite2.{json,csv}`)

For Suite 2, an equal-mass binary ($q = 1, \mu_3 = 0.5$) with isotropic 3D orientation and random mean anomaly encounters a third equal-mass body along an incoming hyperbolic orbit with asymptotic speed $v_\infty$ (in units of $\sqrt{G M_{12}/a_0}$). Close encounters ($r_p \le a_0$) are sampled uniformly in $b^2 \in [0, b(a_0)^2]$; distant flybys ($r_p \in [a_0, r_{p,\max}]$) are log-stratified in $r_p$ with exact importance weights $2\pi (r_p + M_{\rm tot}/v_\infty^2)\,dr_p$ plus the analytic Heggie & Rasio (1996) quadrupole tail for $r_p > r_{p,\max}$. We measure:
- `gamma_close`: MLE power-law index $\hat\gamma = -N / \sum \ln j_i$ of $P(j) = \gamma j^{\gamma-1}$ on surviving close encounters,
- `mean_dE_rel_close` and `med_dE_rel_close`: mean and median of $(E_{\rm fin} - E_0)/E_0$,
- `p_ej2_close`: non-exchange flyby fraction (body 2 escapes),
- `ratio_tau10_to_eq49`: total cross section for $|\log_{10}(\tau_{\rm fin}/\tau_0)| > 1$ divided by `2404.08416` Eq. (49)'s $\pi b_{\Delta j > j_0}^2$,
- `c_diff_perp` $= \Sigma_{\perp}/(G m_3 a_0/v_\infty^2)$ where $\Sigma_\perp = \int_{r_p > a_0} \langle |\Delta \mathbf{j}_\perp|^2 \rangle \, 2\pi b\,db$, yielding the exact thermally averaged Fokker–Planck diffusion prefactor $C_{\rm tide} = \frac{\sqrt{2}}{\pi} C_{\rm diff,\perp}$ passed directly to `halo_mc.cpp` by `run_halo_experiments.py`.

| Run (`kernels_suite2.csv`) | $v_\infty$ | $j_0$ | `tol` | $f_{\rm esc}$ | $f_{\rm ion}$ | $f_{\rm badE}$ | $\max|\Delta E/E|$ | $\gamma_{\rm close}$ | $\overline{\Delta E/E}$ (med) | $p_{\rm ej,2}$ | $\sigma_{\tau 10}/\sigma_{49}$ | $C_{\rm diff,\perp}$ ($C_{\rm tide}$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`ref_v0.1_j0.01`** (`4k+2.5k`) | `0.10` | `0.01` | `1e-10` | `0.960` | `0.000` | **`0.0000`** | `1.46e-6` | **`1.634`** | **`0.458`** (`0.253`) | **`0.415`** | `5.22` | **`6.68`** (**`3.005`**) |
| `conv_tol1e-9` (`1.5k+0.8k`) | `0.10` | `0.01` | `1e-9` | `0.969` | `0.000` | `0.0013` | `4.38e-6` | `1.621` | `0.443` (`0.239`) | `0.407` | `5.21` | `6.27` (`2.825`) |
| `conv_tol1e-11` (`1.5k+0.8k`) | `0.10` | `0.01` | `1e-11` | `0.940` | `0.000` | `0.0000` | `6.43e-8` | `1.640` | `0.466` (`0.233`) | `0.443` | `5.42` | `7.05` (`3.173`) |
| `scan_v0.03_j0.01` | `0.03` | `0.01` | `1e-10` | `0.957` | `0.000` | `0.0000` | `7.02e-7` | `1.701` | `0.475` (`0.263`) | `0.443` | `4.57` | `7.46` (`3.359`) |
| `scan_v0.3_j0.01` | `0.30` | `0.01` | `1e-10` | `0.953` | `0.000` | `0.0000` | `2.10e-7` | `1.587` | `0.311` (`0.109`) | `0.439` | `7.68` | `7.26` (`3.269`) |
| `scan_v1.0_j0.01` | `1.00` | `0.01` | `1e-10` | `0.911` | `0.089` | `0.0000` | `1.80e-7` | `1.336` | `-0.226` (`-0.371`) | `0.625` | `17.8` | `13.73` (`6.181`) |
| `scan_v3.0_j0.01` | `3.00` | `0.01` | `1e-10` | `0.812` | `0.188` | `0.0000` | `2.30e-9` | `0.948` | `-0.192` (`-0.210`) | `0.995` | `49.1` | `23.52` (`10.59`) |
| `scan_v0.1_j0.1` | `0.10` | `0.10` | `1e-10` | `0.957` | `0.000` | `0.0000` | `6.19e-8` | `1.693` | `0.438` (`0.234`) | `0.404` | `5.14` | `6.38` (`2.872`) |
| `scan_v0.1_j0.5` | `0.10` | `0.50` | `1e-10` | `0.963` | `0.000` | `0.0000` | `4.93e-8` | `1.741` | `0.463` (`0.260`) | `0.429` | `4.41` | `7.14` (`3.213`) |

Across two orders of magnitude in ODE tolerance (`1e-9..1e-11`), $\gamma_{\rm close}$ converges to `0.36%` (`1.634` vs `1.640`), $\overline{\Delta E/E}$ to `1.9%`, and $C_{\rm diff,\perp}$ to `5.3%`. Angular momentum is conserved to $\max|\Delta \mathbf{L}| = 3.03\times 10^{-9}$. The `v_inf` scan confirms that deep hard encounters ($v_\infty \le 0.1$) are insensitive to $v_\infty$, whereas near the hard–soft boundary ($v_\infty = 1.0 > v_c = \sqrt{3/4} = 0.866$) encounters switch from hardening to softening ($\overline{\Delta E/E} = -0.226$, $f_{\rm ion} = 0.089$).

### 1.3 Suite 1: Unequal-Mass Early 3-Body Collapse (`data/kernels_suite1.json`, `data/benchmark_2404.json`)

An inner eccentric pair ($M_{12} = 1, a_0 = 1$, $j_0 = \mathrm{clip}(0.1\min(\mu_3, 2)/y_t, 0.005, 0.3)$) starts with isotropic orientation while a third body of mass $\mu_3$ falls in from rest at volume-weighted turnaround distance $y_t \in [1.5, 4.0]$ (`hier_1.5_4.0`, 30 grid points: $q \in \{1, 2, 5, 15, 45\} \times \mu_3 \in \{0.05, 0.15, 0.5, 1.5, 5, 15\}$) or $y_t \in [1.0, 4.0]$ (`all_1.0_4.0`, 12 points). At equal mass ($q = 1, \mu_3 = 0.5, N = 3{,}500$), $f_{\rm esc} = 0.937$ (`1/3500` bad-energy rejections), $p_{\rm ej} = (0.332, 0.319, 0.349)$ (matching exact $1/3$ symmetry), $\gamma = 1.310$, and $E_{\rm fin}/E'$ quantiles are $[2.18, 2.29, 2.56, 3.15, 4.37, 6.57, 9.31]$. At unequal mass, the lightest body dominates ejection ($p_{\rm ej,2} = 0.986$ at $q=1, \mu_3=0.05$; $p_{\rm ej,0} = 0.996$ at $q=45, \mu_3=0.5$).

In `data/benchmark_2404.json` (at $m = 1\,M_\odot, f_{\rm PBH} = 1, z = 0$):
- `2404.08416` Eq. (84) ($\gamma = 1, \mathcal{K}(1) = e\Gamma(25/9, 1) = 3.994 \approx 4$) gives `1.497e5 Gpc^-3 yr^-1`.
- Enforcing the physical pre-ejection lower bound $E' \ge E_{\min}$ (so $E = r E' \ge r E_{\min}$) changes the hardening moment from $\int_1^\infty r^{16/9} e^{-(r-1)} dr = 3.994$ to $\int_1^\infty r^{4\gamma/7} e^{-(r-1)} dr = e\Gamma(11/7, 1) = 1.449$ (a `2.76×` reduction), giving `7.885e4 Gpc^-3 yr^-1` for the analytic $1 + \mathrm{Exp}(1)$ kernel at $\gamma = 1$.
- Our self-contained Suite-1 LogH+BS kernel gives `7.436e4` (`hier_1.5_4.0`) and `8.458e4` (`all_1.0_4.0`) in the `poisson_approx` limit, while the exact $\delta_{\rm th}(1) = 0.156$ integral gives `3.732e5` (explicitly flagged `f_crowd = 1.0`, $\Gamma(y_{\rm dec}) = 2.53$).

---

## 2. Verification, Limiting Cases & Time-Step / Grid Convergence

### 2.1 Exact Limiting-Case & Benchmark Checks

During fine-grid verification of `src/e2_clustered.py`, we also identified and fixed a premature truncation in the Hankel $u$-cutoff (which previously applied the small-$z$ quadratic $G_1(z), G_2(z)$ expansion at large $z = u s$, causing 5–10% quadrature oscillations along fine $f_{\rm PBH}$ scans and up to 8% error at $\xi_c = 0, f = 10^{-2}$). Replacing the fixed $u$-cutoff and Bessel-zero Euler branch with Ogata (2005) double-exponential Hankel quadrature (plus compact Gauss–Legendre for $u_{\rm dec} < 12$ and exact $j_{\rm req}(x_{\rm lo}) = 1$ bracketing) eliminates all quadrature wiggles and reduces `E2` discretization errors to `<0.04%` across all tested regimes (`data/convergence_e2.csv`).

| Check | Reference | This Work | Match |
|---|---|---|---|
| `2604.19316` Eq. (86) hypergeometric `G1`, `G2(alpha=1.5)` | `mpmath` 18-digit series | Exact small-$z$ `0.3 z^2` (`G1`) & exact `G2` | Exact |
| `2604.19316` Fig. 5, $\xi_c=0, f=10^{-3}, m=30\,M_\odot$ | `2404.08416` Eq. (101): `3.16` | `3.41` (`noBcut: 2.84`, `hutsiSL: 3.41`) | 7.8% (`3.41` vs `3.16`) |
| `2604.19316` Fig. 5, $\xi_c=0, f=10^{-2}$ Gaussian-PS vs Hütsi $S_L$ | `2604.19316` Sec. 4.2: "at most $5\times$" | `S_L_2604 = 0.072`, `S_L_hutsi = 0.377` (`5.2x`) | Exact |
| `2604.19316` Fig. 5 peaks ($\alpha=1.5, m=30\,M_\odot$) | Peaks shift by $\xi_c^{-1}$ | $\xi_c=10^{-2}$: $f=5.6\times 10^{-4}, R=61.3$; $\xi_c=1$: $f=5.6\times 10^{-6}, R=0.615$; $\xi_c=10^2$: $f=5.6\times 10^{-8}, R=0.00615$ | `<0.3%` scaling |
| Small-$f$ Poisson matter-torque tail ($\xi_c=0, f\le 10^{-5}$) | $R_{\rm E2} \propto f_{\rm PBH}^2$ | $f=10^{-8}\to 10^{-5}$: $3.73\times 10^{-10}\to 3.73\times 10^{-4}$ | Exact $f^{2.000}$ |
| `halo_mc` Peters (1964) RK4 & Jacobi disk (`selftest`) | Exact $c_0$, $t_{\rm mer}$, $P_{\rm th}(j)=2j$ | $\Delta c_0/c_0 = 7.93\times 10^{-5}$; $t_{\rm mer}/t_{\rm exact} = 0.99996$; $\langle j\rangle = 0.663$ (exact `0.667`), $\langle j^2\rangle = 0.496$ (`0.500`), $P(j>0.99)=0.015$ (`0.020`) | Passed |
| Stasenko (`2506.11290`) sharp $j_{\rm cut}=0.5$ scalings | $-5/8=-0.625$; $-61/28=-2.179$; $-65/28=-2.321$ | `-0.63`; `-2.18`; `-2.22` (min `-2.27`) | 0.1–4% |
| `R_L2` / `R_L3` prefactor checks (`late_prefactor_check.json`) | Peters 1963 / `2404` Eq. (99) | `R_L2` exact `85pi/(12 sqrt(2))`; `R_L3` `4.143e-18` vs `4.233e-18` | 2.1% (`R_L3`) |
| `cosmology_hmf.py` Planck 2018 $\sigma_8$ normalization | `0.811` | `0.8110` | Exact |

### 2.2 Time-Step Convergence of the Cluster Monte Carlo at Fixed $N = 800{,}000$ Binaries (`data/convergence_halo_mc.csv`, Fig. 8)

In the original fixed-logarithmic-step version of `halo_mc.cpp`, `mc_d1_s10` failed to converge with increasing `n_steps` for four coupled reasons:
1. **Unresolved diffusive loss-cone time $t_{\rm lc} = j_{\rm lc}^2 / D_0$:** For $a \sim a_h = 44.4\,\mathrm{AU}$, $j_{\rm lc} = (D_0 t_{\rm gw,circ})^{-1/5} \approx 1.7\times 10^{-3}$ and $t_{\rm lc} \approx 40\,\mathrm{yr}$, whereas fixed log-steps had $\Delta t \gg t_{\rm lc}$ even at $N_{\rm steps} = 1920$, suppressing diffusive loss-cone mergers by $(\Delta t / t_{\rm lc})^{-5/7}$ and artificially pushing binaries into late recoil ejection.
2. **Strong-encounter saturation:** Allowing at most one strong encounter per step saturated $1 - e^{-\tau^{-1}\Delta t} \to 1$ whenever $\tau^{-1}\Delta t > 1$ (reaching $>10^2$ at late times for $N_{\rm steps} = 120$).
3. **Sticky boundary at $j = 1$:** Guarding weak diffusion with `j < 0.999` permanently halted diffusion once a binary reached $j = 1$.
4. **Spurious soft-binary $a^2$ growth in `dj2_rate`:** Integrating $(\Delta j)^2 \propto (b^2 r_p^2)^{-1}$ over $r_p \in [\eta_p a, \infty)$ gives the exact bounded factor $F_{\rm geom}(u) = 1 + 2u - 2u^2\ln(1+1/u) \in [1, 2]$ ($u = \eta_p a \sigma^2 / (3 G m)$), rather than unbounded $(1 + 2u)$.

Replacing the fixed-step loop with exact event-driven (Gillespie) strong encounters + adaptive Strang-split 2D Jacobi disk diffusion ($\Delta t$ capped so $\sqrt{D_0\Delta t/2} \le \epsilon_j \max(j, j_{\rm lc})$ and $D_0\Delta t \le 0.03$) + Peters RK4 GW yields clean convergence at fixed $N = 800{,}000$ binaries (`data/convergence_halo_mc.csv`):

| Integrator (`mc_d1_s10`, $N = 800{,}000$) | Control | Mean steps/bin | $R(t_0)$ [$\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$] | $R(100\,\mathrm{Myr})$ | $R(1\,\mathrm{Myr})$ | Mid slope (`5–200 Myr`) | Late slope (`1–13 Gyr`) | $f_{\rm ej,mer}$ | $f_{\rm ion}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Legacy fixed log-step | `n_steps = 60` | `60` | `145.2 ± 9.2` | `9.40e3` | `1.01e6` | `-0.61` | `-1.29` | `0.1951` | `0.0330` |
| Legacy fixed log-step | `n_steps = 120` | `120` | `129.1 ± 9.0` | `1.41e4` | `1.36e6` | `-0.53` | `-1.27` | `0.1634` | `0.0324` |
| Legacy fixed log-step | `n_steps = 480` | `480` | `104.5 ± 8.2` | `2.50e4` | `2.36e6` | `-0.49` | `-1.16` | `0.0897` | `0.0319` |
| Legacy fixed log-step | `n_steps = 1920` | `1920` | `80.4 ± 7.5` | `4.01e4` | `3.70e6` | `-0.51` | `-1.07` | `0.0464` | `0.0309` |
| **Revised adaptive cont.-time** | `eps_j = 0.60` | `24.4` | `75.1 ± 6.5` | `5.07e4` | `1.01e7` | `-0.74` | `-1.07` | `0.0285` | `0.0292` |
| **Revised adaptive cont.-time** | `eps_j = 0.30` | `45.3` | `47.6 ± 5.3` | `4.09e4` | `1.68e7` | `-0.91` | `-1.08` | `0.0099` | `0.0238` |
| **Revised adaptive cont.-time (prod.)** | **`eps_j = 0.15`** | **`156.9`** | **`46.8 ± 5.5`** | **`4.25e4`** | **`1.72e7`** | **`-0.89`** | **`-1.09`** | **`0.0096`** | **`0.0238`** |
| **Revised adaptive cont.-time (refined)** | **`eps_j = 0.075`** | **`627.0`** | **`44.6 ± 4.5`** | **`4.53e4`** | **`1.67e7`** | **`-0.87`** | **`-1.06`** | **`0.0094`** | **`0.0237`** |

Across a $14\times$ increase in step count (`eps_j = 0.30 -> 0.15 -> 0.075`), $R(t_0)$ agrees within $0.4\sigma$ (`47.6 -> 46.8 -> 44.6`), $f_{\rm ej,mer}$ converges to `0.0096` vs `0.0094`, $f_{\rm ion}$ to `0.0238` vs `0.0237`, and the mid-time slope to `-0.89` vs `-0.87`.

### 2.3 Convergence Across All Other Modules (Controlled Bulk Regimes)

| Module | Coarse | Production | Refined | Prod vs Refined |
|---|---|---|---|---|
| **3-body Suite 2** (`kernels_suite2.json`, $\gamma_{\rm close}$) | `tol=1e-9`: `1.621` | `tol=1e-10`: `1.634` | `tol=1e-11`: `1.640` | **0.36%** |
| **E2** (`convergence_e2.csv`, $\xi_c=0, f=10^{-2}$) | `32×240`: `197.68` | `64×480`: `197.59` | `128×960`: `197.62` | **0.019%** |
| **E2** ($\xi_c=10^{-5}, f=10^{-2}$) | `32×240`: `338.52` | `64×480`: `338.29` | `128×960`: `338.41` | **0.036%** |
| **E2** ($\xi_c=0.01, f=10^{-3}$) | `32×240`: `45.919` | `64×480`: `46.011` | `128×960`: `46.009` | **0.005%** |
| **E3** controlled bulk (`convergence_e3_bulk.csv`, $\xi_c=0, f=0.1$) | `n_E=24`: `179.055` | `n_E=48`: `179.089` | `n_E=96`: `179.070` | **0.011%** |
| **E3** lognormal $\sigma=0.6$ bulk ($\xi_c=0, f=0.01$) | `n_m=6`: `1.231` | `n_m=8`: `1.306` | `n_m=12`: `1.277` | **2.26%** |
| **Cosmo Halo MC** (`mixed_mc_f1`, $\langle R_{\rm proc}/R_{\rm iso}\rangle_{z\le 2}$) | — | `32t×18h×10sh, 8k, eps=0.20`: `1.176` | `48t×24h×20sh, 20k, eps=0.12`: `1.170` | **0.46%** |
| **Late L2** (`convergence_late.csv`, $\xi_c=1, f=0.1, z=0$) | `24×6`: `3.82e-5` | `44×10`: `4.53e-5` | `88×20`: `5.06e-5` | **10.4%** (inner cut `3e-4..1e-2`: `<8%`) |
| **Late L3** (`core_cap=1`, `r_min_frac=3e-4 / 1e-3 / 1e-2`) | `1e-2`: `7.93e-5` | `1e-3`: `8.45e-5` | `3e-4`: `8.41e-5` | **0.44%** (`core_cap=0`: `121`, $1.43\times 10^6\times$ div.) |
| **SGWB** (`convergence_sgwb.csv`, $\Omega_{\rm gw}(25\,\mathrm{Hz})$) | `n_z=150`: `2.720e-12` | `n_z=300`: `2.722e-12` | `n_z=600`: `2.726e-12` | **0.18%** |

---

## 3. Core Results Tables

### 3.1 Redshift-Dependent Merger Rate $R(z)$ and Domain of Validity ($m = 30\,M_\odot, \sigma = 0, \alpha = 1.5$; `data/unified_merger_rates.csv`)

We separate strictly between the **controlled unified regime** (`e3_controlled = 1`: $\Gamma(y_{\rm dec}) < 1$ and $\xi(y_{\rm dec}) \le 1$, where isolated-triplet theory is well-defined and three-point ambiguities are absent or $O(1)$) and the **crowded / strongly clustered regime** (`e3_controlled = 0`: $\Gamma(y_{\rm dec}) > 1$ or $\xi(y_{\rm dec}) \gg 1$), where isolated-triplet $R_{\rm E3}$ is **not** a valid rate estimate and total rates are left blank (`—`).

**A. Controlled Unified Regime (`e3_controlled = 1`, $\xi_c = 0$ and weak clustering $\xi_c = 10^{-6}, 10^{-5}$, $f_{\rm PBH} \le 0.1$):**

| $\xi_c$ | $f_{\rm PBH}$ | $R_{\rm total,unif}(z=0)$ [$\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$] (dom.) | $R_{\rm total,unif}(z=2)$ | $R_{\rm total,unif}(z=10)$ | $R_{\rm E2,unif}(0)$ (`stat`) | $R_{\rm E3}(0)$ (`Kirkwood`) | $R_{\rm L2}+R_{\rm L3}(0)$ | $\Gamma(y_{\rm dec})$ | $\xi(y_{\rm dec})$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `1e-3` | `3.88` (E2) | `21.9` (E2) | `80.4` (E2) | `3.88` (`3.41`) | `2.84e-4` (`—`) | `1.07e-7` | `0.0073` | `0` |
| `0` | `1e-2` | `23.6` (E2) | `1.14e3` (E2) | `4.50e3` (E2) | `23.4` (`14.2`) | `0.272` (`—`) | `8.28e-5` | `0.0725` | `0` |
| `0` | `0.1` | `196` (E3) | `667` (E3) | `4.38e3` (E3) | `16.4` (`7.76`) | `179` (`—`) | `8.63e-2` | `0.634` | `0` |
| `1e-6` | `1e-3` | `4.13` (E2) | `23.3` (E2) | `86.1` (E2) | `4.13` (`3.63`) | `3.41e-4` (`3.64e-4`) | `1.08e-7` | `0.0077` | `0.025` |
| `1e-6` | `1e-2` | `25.8` (E2) | `1.23e3` (E2) | `4.88e3` (E2) | `25.5` (`15.5`) | `0.326` (`0.349`) | `8.31e-5` | `0.0762` | `0.025` |
| `1e-6` | `0.1` | `243` (E3) | `830` (E3) | `5.50e3` (E3) | `26.9` (`12.7`) | `216` (`233`) | `7.39e-2` | `0.668` | `0.027` |
| `1e-5` | `1e-3` | `6.32` (E2) | `36.3` (E2) | `137` (E2) | `6.32` (`5.55`) | `1.10e-3` (`2.35e-3`) | `1.08e-7` | `0.0110` | `0.252` |
| `1e-5` | `1e-2` | `44.7` (E2) | `2.01e3` (E2) | `8.18e3` (E2) | `43.7` (`26.6`) | `1.05` (`2.27`) | `8.50e-5` | `0.109` | `0.253` |
| `1e-5` | `0.1` | `785` (E3) | `2.70e3` (E3) | `1.71e4` (E3) | `99.1` (`46.8`) | `686` (`1.68e3`) | `3.90e-2` | `0.977` | `0.271` |

*(Note: $R_{\rm total,unif}$ applies the Mode-B adiabatic halo transfer factor `halo_ratio_dyn(z)` on top of $R_{\rm E2,stat}$, whereas static-$S_L$ totals at $z=0$ are `3.41, 14.5, 187` for $\xi_c = 0$, `3.63, 15.9, 228` [`246` Kirkwood] for $\xi_c = 10^{-6}$, and `5.55, 27.6, 732` for $\xi_c = 10^{-5}$. For $\xi_c = 10^{-5}$, replacing factorized $R_{\rm E3}$ with the Kirkwood three-point upper envelope shifts $R_{\rm total,unif}(z=0, 2, 10)$ by `<0.03%` at $f=10^{-3}$ (`6.32, 36.3, 137`), `+2.7%` at $f=10^{-2}$ (`46.0, 2.01e3, 8.20e3`; static-$S_L$ `28.9`), and `2.27×` at $f=0.1$ (`1.78e3, 6.14e3, 3.55e4`; static-$S_L$ `1.72e3`), where $\Gamma(y_{\rm dec}) = 0.977$ approaches the crowding boundary $\Gamma = 1$ at $f = 0.1027$.)*

**B. Crowded / Strongly Clustered Regime (`e3_controlled = 0`; total rates NOT claimed):**

| $\xi_c$ | $f_{\rm PBH}$ | $R_{\rm E2,stat}(z=0)$ | $R_{\rm E2,stat}(z=2)$ | $R_{\rm E2,stat}(z=10)$ | $R_{\rm L2}+R_{\rm L3}(0)$ | $\Gamma(y_{\rm dec})$ | $\xi(y_{\rm dec})$ | Kirkwood / factorized | $R_{\rm total}$ status |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `0` | `1.0` | `92.9` | `565` | `6.57e3` | `13.2` | `2.53` | `0` | `1.0` | Uncontrolled (`f_crowd = 1`) |
| `1e-5` | `1.0` | `231` | `1.37e3` | `1.60e4` | `2.45` | `4.70` | `0.429` | `4.07×` | Uncontrolled (`f_crowd = 1`) |
| `0.01` | `1e-3` | `46.0` | `183` | `1.18e3` | `1.85e-7` | `3.70` | `252` | `3,144×` | Uncontrolled (`f_crowd = 1`, $\xi \gg 1$) |
| `0.01` | `1e-2` | `1.18e-10` | `1.08e-9` | `3.26e-8` | `2.09e-5` | `36.8` | `253` | `5,956×` | Uncontrolled (`f_crowd = 1`, $\xi \gg 1$) |
| `1.0` | `1e-3` | `5.34e-128` | `1.51e-126` | `1.58e-125` | `5.43e-8` | `369` | `2.52e4` | `9.30×10^5×` | Uncontrolled (`f_crowd = 1`, $\xi \gg 1$) |
| `1.0` | `1e-2` | `0` | `0` | `0` | `2.17e-6` | `3.67e3` | `2.53e4` | `1.17×10^6×` | Uncontrolled (`f_crowd = 1`, $\xi \gg 1$) |

*(Because $\Gamma(y_{\rm dec}) > 1$ places multiple neighbors inside the decoupling volume and $\xi(y_{\rm dec}) \gg 1$ leaves the 3-point correlation function unconstrained by $\xi(r)$ alone, isolated-triplet $R_{\rm E3}$ values in Table B are recorded in `data/e3_kirkwood_check.csv` strictly as breakdown diagnostics — not as rate estimates or lower bounds.)*

**Controlled Lognormal $\sigma = 0.6$ vs. Monochromatic $\sigma = 0$ ($z=0, m_c = 30\,M_\odot$):**
- $\xi_c = 0, f_{\rm PBH} = 10^{-3}$: $R_{\rm E2}+R_{\rm E3} = 3.41 \to 4.00\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$ (`+17%`; $R_{\rm E3}$ rises `2.84e-4 -> 1.40e-3`, `f_crowd = 0`).
- $\xi_c = 0, f_{\rm PBH} = 10^{-2}$: $14.5 \to 17.9$ (`+23%`; $R_{\rm E3}$ rises `0.272 -> 1.31`, `f_crowd = 0`).
- $\xi_c = 0, f_{\rm PBH} = 0.1$: $187 \to 727$ (`3.9×`; $R_{\rm E3}$ rises `179 -> 719`, with `7.5%` of the heavy-mass triplet tail entering `Gamma > 1`).
- $\xi_c = 10^{-5}, f_{\rm PBH} = 10^{-3}$: $5.55 \to 6.70$ (`+21%`, `f_crowd = 0`); $f_{\rm PBH} = 10^{-2}$: $27.6 \to 35.6$ (`+29%`, `f_crowd = 0`); at $f_{\rm PBH} = 0.1$, `36.7%` of the lognormal triplet tail crosses $\Gamma > 1$ (`f_crowd = 0.367`).

### 3.2 Testing Stasenko (`2506.11290`) Sharp $j_{\rm cut}$ vs. Converged Continuous-Time MC & CDM Dilution ($m=10\,M_\odot, f=0.01$)

| Case (`stasenko_summary.json`) | $R(1\,\mathrm{Myr})$ | $R(100\,\mathrm{Myr})$ | $R(t_0)$ [$\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$] | Mid slope (`5–200 Myr`) | Late slope (`1–13 Gyr`) | $f_{\rm ej,mer}$ | SGWB `5–50 Hz` (min) | $\Omega_{\rm gw}(25\,\mathrm{Hz})$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `sharp_d1_s10` | `9.74e6` | `93.8` | `4.71e-3` | **`-3.02`** | `-0.99` | `0.0000` | **`-2.22`** (`-2.27`) | `2.74e-12` |
| `sharp_d2_s10` | `3.10e6` | `1.37` | `1.86e-2` | `-3.15` | **`-0.63`** | `0.0000` | `-0.72` (`-2.38`) | `2.14e-13` |
| `sharp_d01_s1000` | `4.40e6` | `1.07e4` | `0.373` | `-1.51` | **`-2.18`** | `0.0000` | `-0.40` (`-0.82`) | `3.82e-10` |
| **`mc_d1_s10` (`800k, eps=0.15`)** | `1.72e7` | `4.25e4` | **`46.8 ± 5.5`** | **`-0.89`** | `-1.09` | **`0.0096`** | **`+0.46`** (`-0.53`) | **`2.77e-09`** |
| `conv_mc_d1_s10_eps0p075` (`800k`) | `1.67e7` | `4.53e4` | **`44.6 ± 4.5`** | **`-0.87`** | `-1.06` | **`0.0094`** | — | — |
| `mc_d2_s10` (`400k`) | `9.18e6` | `1.22e4` | `214 ± 23` | `-1.94` | `-0.79` | `0.0469` | `+0.23` (`-0.01`) | `2.46e-09` |
| `mc_d01_s1000` (`400k`) | `5.25e6` | `2.19e4` | `1.50 ± 0.16` | `-1.46` | `-2.15` | `0.0000` | `-0.16` (`-0.52`) | `9.83e-10` |
| `mc_d1_s10_noHardJmix` | `1.19e7` | `633` | `1.41e-2` | `-2.73` | `-1.27` | `0.0000` | **`-2.13`** (`-2.59`) | `1.84e-11` |
| `mc_d1_s10_noTide` | `1.08e7` | `1.39e4` | `89.5 ± 10.3` | `-1.57` | `-1.06` | `0.0717` | `+0.54` (`+0.12`) | `2.44e-09` |
| `mc_d1_s10_noRecoil` | `1.57e7` | `4.81e4` | `16.9 ± 11.0` | `-0.82` | `-2.68` | `0.0000` | `+0.61` (`+0.45`) | `8.74e-09` |
| `mc_d1_s10_gam1 / gam2` | `1.55e7 / 1.65e7` | `7.39e4 / 3.51e4` | `37.2 / 38.3` | `-0.86 / -0.95` | `-1.06 / -1.04` | `0.0123 / 0.0069` | — | — |
| `mc_d1_s10_cdm_0p1` | `6.05e7` | `2.57e4` | `88.7 ± 12.9` | `-1.74` | `-1.66` | `0.0042` | `+0.40` (`+0.17`) | `4.70e-09` |
| `mc_d1_s10_cdm_0p01` | `8.39e7` | `1.23e5` | `336 ± 24` | `-1.52` | `-0.71` | `0.0004` | `+0.06` (`+0.01`) | `8.09e-09` |
| `mc_d1_s10_cdm_0p001` | `4.90e7` | `5.09e5` | `163 ± 15` | `-1.20` | `-1.82` | `0.0000` | `+0.20` (`-0.38`) | `2.68e-08` |

### 3.3 Testing Aljaf & Cholis (`2512.12227`) Eq. (15) & the $z\lesssim 2$ Boost (`data/cosmo_halo_summary.json`)

| Case | $f_{\rm PBH}$ | $\langle R_{\rm proc}/R_{\rm iso}\rangle_{z\le 2}$ | $R_{\rm proc}/R_{\rm iso}(z=0)$ | Halo-only ratio ($z=0$) | $f_{\rm in}(z=0)$ | Cum. ion. |
|---|---:|---:|---:|---:|---:|---:|
| `aljaf_pure_PS` (Eq. 15 baseline) | `1.0` | `1.335` | `1.110` | `1.128` | `0.860` | `0.007` |
| `aljaf_pure_ST` (Sheth–Tormen) | `1.0` | `1.282` | `1.106` | `1.160` | `0.662` | `0.007` |
| `mixed_ode_f1` (CDM ODE) | `1.0` | `1.331` | `1.129` | `1.150` | `0.860` | `0.006` |
| `mixed_ode_f01` | `0.1` | `1.253` | `1.780` | `1.908` | `0.860` | `0.008` |
| `mixed_ode_f001` | `0.01` | `1.170` | `1.250` | `1.291` | `0.860` | `0.010` |
| `mixed_ode_f0001` | `0.001` | `1.049` | `0.980` | `0.977` | `0.860` | `0.010` |
| `mixed_mc_f1` (Suite-2 cont. MC) | `1.0` | `1.176` | `0.975` | `0.971` | `0.860` | `0.007` |
| `mixed_mc_f01` | `0.1` | `1.270` | `2.118` | `2.301` | `0.860` | `0.013` |
| `mixed_mc_f001` | `0.01` | `1.361` | `1.642` | `1.747` | `0.860` | `0.022` |
| `mixed_mc_f0001` | `0.001` | `1.393` | `1.139` | `1.161` | `0.860` | `0.037` |
| `conv_mixed_mc_f1_fine` (`48t×24h×20sh, 20k`) | `1.0` | `1.170` | `1.049` | `1.057` | `0.863` | `0.008` |
| `iso_mc_f1_xi0` ($z\le 30$, +iso) | `1.0` | `1.256` | `1.093` | `1.096` | `0.971` | `0.006` |
| `iso_mc_f01_xi0` ($z\le 30$, +iso) | `0.1` | `1.356` | `1.199` | `1.208` | `0.959` | `0.012` |
| `iso_mc_f001_xi0` ($z\le 30$, +iso) | `0.01` | `1.348` | `1.176` | `1.201` | `0.877` | `0.024` |
| `iso_mc_f0001_xi0` ($z\le 30$, +iso) | `0.001` | `1.392` | `1.196` | `1.237` | `0.827` | `0.054` |
| `iso_mc_f01_xi1e-5` ($z\le 30$, +iso, weak) | `0.1` | `1.319` | `1.197` | `1.204` | `0.963` | `0.016` |
| `iso_mc_f001_xi1e-5` ($z\le 30$, +iso, weak) | `0.01` | `1.358` | `1.179` | `1.202` | `0.885` | `0.024` |
| `iso_mc_f0001_xi1e-5` ($z\le 30$, +iso, weak) | `0.001` | `1.392` | `1.196` | `1.237` | `0.827` | `0.054` |
| `iso_mc_f01_xi1` ($z\le 30$, +iso)* | `0.1` | `1.007` | `1.004` | `1.101` | `0.043` | `0.091` |
| `iso_mc_f001_xi1` ($z\le 30$, +iso)* | `0.01` | `1.101` | `1.046` | `1.114` | `0.404` | `0.126` |

*(Single-bin $z=0$ values at `n_bin = 8000` carry $\sim 15\text{--}20\%$ MC noise, whereas the integrated $\langle R_{\rm proc}/R_{\rm iso}\rangle_{z\le 2}$ converges to `0.46%` between `mixed_mc_f1` and `conv_mixed_mc_f1_fine`. For `iso_mc_*_xi1`, $M_{\max} = 10^{15}\,M_\odot$ truncates already-collapsed cluster-scale overdensities (`f_in = 0.043, 0.404`).)*

### 3.4 Controlled Fine-Grid LVK $z=0$ Crossings & O3 SGWB Consistency ($m = 30\,M_\odot, \sigma = 0, \alpha = 1.5$; `data/lvk_z0_fine_grid.csv`, `data/sgwb_and_lvk_summary.json`, Fig. 9)

Evaluating $R_{\rm total}(z=0) = R_{\rm E2} + R_{\rm E3} + R_{\rm L2} + R_{\rm L3}$ directly on a 120-point fine $f_{\rm PBH}$ grid with Brent root-finding (`xtol = 1e-7`) strictly inside the controlled uncrowded domain ($\Gamma(y_{\rm dec}) \le 1$, i.e., $f_{\rm PBH} \le 0.1765$ for $\xi_c = 0$, $0.1641$ for $\xi_c = 10^{-6}$, and $0.1027$ for $\xi_c = 10^{-5}$) gives:

| Controlled Curve ($z = 0, m = 30\,M_\odot$) | Crossings of `17.9` ($f_{\rm PBH}$) | Crossings of `44.0` ($f_{\rm PBH}$) | Intervals inside GWTC-3 (`17.9–44`) | Peak at $N_{cc}=2$ ($f_{\rm PBH}, R_{\rm tot}$) | Trough min ($f_{\rm PBH}, R_{\rm tot}$) |
|---|---|---|---|---|---|
| **$\xi_c = 0$, static $S_{L,2604}$** | `2.43e-3` (up), `9.52e-3` (down), `3.94e-2` (up) | `4.02e-3` (up), `8.11e-3` (down), `5.67e-2` (up) | `[2.43e-3, 4.02e-3]`, `[8.11e-3, 9.52e-3]`, `[3.94e-2, 5.67e-2]` | `7.31e-3`, `120.1` | `1.75e-2`, `5.23` |
| **$\xi_c = 0$, Hütsi+21 $S_L$** | `2.43e-3` (up) | `4.64e-3` (up) | `[2.43e-3, 4.64e-3]` (monotonic) | — | — |
| **$\xi_c = 10^{-6}$, $S_{L,2604}$ (fact. $R_{\rm E3}$)** | `2.34e-3` (up), `9.70e-3` (down), `3.61e-2` (up) | `3.87e-3` (up), `8.17e-3` (down), `5.24e-2` (up) | `[2.34e-3, 3.87e-3]`, `[8.17e-3, 9.70e-3]`, `[3.61e-2, 5.24e-2]` | `7.28e-3`, `127.9` | `1.71e-2`, `6.19` |
| **$\xi_c = 10^{-5}$, $S_{L,2604}$ (fact. $R_{\rm E3}$)** | `1.85e-3` (up), `1.24e-2` (down), `1.90e-2` (up) | `3.03e-3` (up), `8.76e-3` (down), `3.20e-2` (up) | `[1.85e-3, 3.03e-3]`, `[8.76e-3, 1.24e-2]`, `[1.90e-2, 3.20e-2]` | `7.05e-3`, `191.2` | `1.52e-2`, `16.0` |
| **$\xi_c = 10^{-5}$, $S_{L,2604}$ (Kirkwood $R_{\rm E3}$)** | `1.85e-3` (up) | `3.02e-3` (up), `8.80e-3` (down), `2.48e-2` (up) | `[1.85e-3, 3.02e-3]`, `[8.80e-3, 2.48e-2]` | `7.05e-3`, `191.6` | `1.37e-2`, `19.6` |

- **Robustness to dynamic halo processing (`lvk_z0_halo_boosted_robustness_m30`):** Applying the converged Mode-B adiabatic halo boost ($\langle R_{\rm proc}/R_{\rm iso}\rangle_{z\le 2} = 1.39, 1.36, 1.27$ at $f = 10^{-3}, 10^{-2}, 10^{-1}$) to $R_{\rm E2}$ leaves the three-interval $S_{L,2604}$ peak-and-trough structure intact at $\xi_c = 0$ (trough minimum `6.51` at $f = 1.78\times 10^{-2}$; intervals `[2.03e-3, 3.35e-3]`, `[8.51e-3, 1.02e-2]`, `[3.84e-2, 5.60e-2]`) and $\xi_c = 10^{-6}$ (trough minimum `7.71`), shifts the monotonic Hütsi+21 crossing to `[2.03e-3, 3.35e-3]`, and lifts the $\xi_c = 10^{-5}$ factorized trough minimum from `16.0` to `20.2` (merging the upper two windows into `[9.50e-3, 3.06e-2]`).

- **Why the static-$S_{L,2604}$ curve has three disjoint GWTC-3 intervals (and why coarse 3-point interpolation failed):** In `2604.19316` Eq. (85), $S_L$ stays identically `1.0` until $N_{cc}(f_{\rm PBH}) = 2$ ($f = 7.31\times 10^{-3}$ at $\xi_c = 0$, $7.05\times 10^{-3}$ at $\xi_c = 10^{-5}$), producing a sharp $R_{\rm E2}$ peak well above `44 Gpc^-3 yr^-1`, followed by a steep drop to a trough below `17.9` (at $\xi_c = 0$: `9.52, 5.24, 7.59 Gpc^-3 yr^-1` at $f = 0.0113, 0.0178, 0.0261$, minimum `5.23` at $f = 0.0175$) before $R_{\rm E3} \propto f^3$ lifts the total back across the band (`3.94e-2` to `5.67e-2`). By contrast, the smooth Hütsi+21 $S_L$ turns on gradually near $f \sim 3\times 10^{-3}$, producing a single monotonic crossing `[2.43e-3, 4.64e-3]` (consistent with `2605.15749`'s O4a bound $f_{\rm PBH} \lesssim 10^{-4}\text{--}10^{-2}$). For $\xi_c \ge 0.01$, total-rate LVK crossings are **not claimed** because $f_{\rm crowd} = 1$ and $\xi(y_{\rm dec}) \gg 1$; for $R_{\rm E2}$ alone, our `2604.19316` Fig. 5 benchmark confirms that $R_{\rm E2}$ crosses the GWTC-3 band at $\xi_c = 0.01$ ($f_{\rm PBH} \sim 10^{-4}\text{--}10^{-3}$, peak `61.3`) and peaks strictly below it for $\xi_c \ge 1$ (`0.615` at $\xi_c = 1$).
- **Controlled SGWB (`sgwb_and_lvk_summary.json`):** For $\xi_c = 0$ (E2+E3+L controlled), $\Omega_{\rm gw}(25\,\mathrm{Hz}) = 3.64\times 10^{-10}$ at $f_{\rm PBH} = 10^{-3}$ (below LVK O3 `3.4e-9`), $1.63\times 10^{-8}$ at $f = 10^{-2}$, and $1.85\times 10^{-8}$ at $f = 0.1$ (exceeding O3 `3.4e-9` and `5.8e-9`, with canonical inspiral slopes `+0.57..+0.66`). For strictly perturbative weak clustering $\xi_c = 10^{-6}$, $\Omega_{\rm gw}(25\,\mathrm{Hz}) = 3.88\times 10^{-10}, 1.76\times 10^{-8}, 2.29\times 10^{-8}$ (`2.44e-8` Kirkwood at $f = 0.1$). For upper-edge weak clustering $\xi_c = 10^{-5}$ (E2+E3+L controlled), $\Omega_{\rm gw}(25\,\mathrm{Hz}) = 6.06\times 10^{-10}$ at $f = 10^{-3}$ (below O3; Kirkwood identical), $2.88\times 10^{-8}$ at $f = 10^{-2}$ (`2.89e-8` Kirkwood), and $7.35\times 10^{-8}$ at $f = 0.1$ (`1.68e-7` Kirkwood), with inspiral slopes `+0.58..+0.65`. For $\xi_c = 0.01, f = 10^{-3}$, the `E2+L`-only SGWB gives $\Omega_{\rm gw}(25\,\mathrm{Hz}) = 5.09\times 10^{-9}$; uncontrolled crowded $R_{\rm E3}$ contributions are excluded from SGWB comparisons.

---

## 4. Figures (`figures/`)

All 9 figures were generated by `src/make_plots.py` and visually inspected:
- `fig1_e2_benchmark_fig5.png` — Reproduction of `2604.19316` Fig. 5 ($f_{\rm PBH}\in[10^{-8},1]$, including $\xi_c = 10^{-5}$) + $S_L(z=0)$ vs Hütsi+21 Eq. (60).
- `fig2_unified_R_of_z.png` — Redshift-dependent $R(z)$ decomposition across controlled unclustered ($\xi_c = 0, f = 10^{-3}, 10^{-2}, 0.1$), controlled weak clustering ($\xi_c = 10^{-5}, f = 10^{-2}, 0.1$ with shaded Kirkwood three-point band), and crowded ($\xi_c = 0.01, f = 10^{-3}$, E2 & L only, E3 marked uncontrolled) regimes.
- `fig3_stasenko_vs_contmc.png` — Stasenko sharp $j_{\rm cut}$ vs converged continuous-time MC, ablations (`noHardJmix`, `noTide`, `noRecoil`), and CDM dilution.
- `fig4_cosmo_halo_boost.png` — Testing `2512.12227` Eq. (15) under mixed PBH+CDM ODEs, converged continuous-time MC, and isocurvature minihalos (including $\xi_c = 10^{-5}$).
- `fig5_late_captures.png` — $R_{\rm L2}(z), R_{\rm L3}(z)$ (PS vs ST, adiabatic-only vs +isocurvature, $\xi_c = 0, 10^{-5}, 10^{-2}, 1, 100$).
- `fig6_sgwb_spectra.png` — SGWB test of $\Omega_{\rm gw} \propto \nu^{-65/28}$ vs $\nu^{+2/3}$ + controlled $m=30\,M_\odot$ spectra ($\xi_c = 0$ and $10^{-5}$) vs LVK O3 bounds (`2101.12130`).
- `fig7_spectrum_and_convergence.png` — Controlled monochromatic ($\sigma=0$) vs lognormal ($\sigma=0.6$) rates ($\xi_c = 0$ and $10^{-5}$) + bulk convergence bars across all modules.
- `fig8_mc_timestep_convergence.png` — Fixed-$N = 800{,}000$ time-step convergence of $R(t_0)$ and $f_{\rm ej,mer}$ for `mc_d1_s10`: legacy fixed log-step ($N_{\rm steps} = 60\text{--}1920$) vs revised adaptive continuous-time ($\epsilon_j = 0.6\text{--}0.075$).
- `fig9_lvk_fine_crossings.png` — Fine-grid present-day $R_{\rm total}(z=0)$ vs $f_{\rm PBH}$ GWTC-3 crossings for controlled $\xi_c = 0$ (static $S_{L,2604}$ multi-crossing peak/trough vs monotonic Hütsi+21 $S_L$) and controlled weak clustering $\xi_c = 10^{-5}$ (factorized vs Kirkwood three-point band), with the $\Gamma(y_{\rm dec}) = 1$ crowding boundary shaded.

---

## 5. Sources Consulted, Typo Audits & Scope / Caveats

**Primary literature consulted:**
- Kasai, Kawasaki, Murai & Neda (2026), `arXiv:2604.19316` (Eqs. 11–14, 29, 36–38, 54, 60–86, Fig. 5, GWTC-3 band `17.9–44 Gpc^-3 yr^-1`).
- Stasenko (2025 v3), `arXiv:2506.11290` (PDU 50, 102138; Eqs. 2–38).
- Aljaf & Cholis (2026), `arXiv:2512.12227` (PRD 113, 123001; Eqs. 1–29).
- Raidal, Vaskonen & Veermäe (2024 v2), `arXiv:2404.08416` (Eqs. 46–104).
- Andrés-Carcasona et al. (2026 v2), `arXiv:2605.15749` (LVK O4a PBH bounds).
- Abbott et al. (2021), `arXiv:2101.12130` (LVK O3 isotropic SGWB bounds).
- Classical / methodological inputs: Peters & Mathews (1963) & Peters (1964) quadrupole evolution, Heggie & Rasio (1996) secular tidal eccentricity perturbations, Mikkola & Tanikawa (1999, MNRAS 310, 745) Logarithmic Hamiltonian regularization, Ogata (2005, Publ. RIMS 41, 949) double-exponential Hankel quadrature, Eisenstein & Hu (1998) no-wiggle transfer function, Sheth & Tormen (1999) HMF, Correa et al. (2015, `arXiv:1501.04382`) accretion histories, Dutton & Macciò (2014) NFW concentrations, and Ajith et al. (2008, PRD 77, 104017) IMR energy spectrum.

**Literature typos/discrepancies audited numerically:**
1. **Stasenko (`2506.11290`) Eq. (7):** Prints $1/s_{\rm eq}$ instead of $s_{\rm eq}$ in $\bar x = [s_{\rm eq}/\delta_{\rm PBH}^{1/3}](m/\Omega_{\rm DM}\rho_{\rm crit})^{1/3}$; using $s_{\rm eq}$ reproduces Eqs. (24), (26), and (31).
2. **Raidal et al. (`2404.08416`) Eqs. (88)/(92):** Prints $19\pi/3$ instead of exact Peters & Mathews (1963) $170\pi/3$ ($b_{\max} = (340\pi\eta/3)^{1/7} G M/(c^{5/7} v^{9/7})$, a `2.28×` larger $R_{\rm L2}$ cross section; Eq. (99)'s $R_{\rm L3}$ matches our SI derivation to `2.1%`).
3. **Raidal et al. (`2404.08416`) Eq. (81):** Integrates $r^{16/9}$ holding $E_{\min}$ fixed on final energy ($\mathcal{K}(1) = 3.994$), whereas enforcing the pre-ejection bound $E' \ge E_{\min}$ yields $r^{4\gamma/7}$ (`1.449` at $\gamma = 1$, a `2.76×` difference recorded in `data/benchmark_2404.json`).

**Exact scope and open limitations:**
1. **Crowded / strongly clustered regime ($f_{\rm crowd} = 1$ or $\xi(y_{\rm dec}) \gg 1$):** Where $\Gamma(y_{\rm dec}) > 1$ or $\xi(y_{\rm dec}) \gg 1$ ($\xi_c \ge 0.01$ at $f_{\rm PBH} \ge 10^{-3}$, $\xi_c \ge 1$ at $f_{\rm PBH} \ge 10^{-5}$, and $\xi_c = 0, 10^{-6}, 10^{-5}$ at $f_{\rm PBH} = 1$), the isolated-triplet picture is invalid and three-point correlation uncertainties span $3\times 10^3\text{--}10^8\times$. Even at controlled weak clustering $\xi_c = 10^{-5}$, $R_{\rm E3}$ carries a factor `2.14–2.45` three-point (factorized vs Kirkwood) uncertainty (negligible at $f \le 10^{-2}$, `2.3×` on total rate at $f = 0.1$). Full $N$-body cluster dynamics and specified three-point correlations remain open.
2. **Halo & scattering approximations in Mode B (`halo_mc`):** Independent spherical shells with Correa+2015 accretion histories (no dynamical friction, mass segregation, or subhalo tidal stripping; $M_{\max} = 10^{15}\,M_\odot$ truncates collapsed mass in $\xi_c = 1$ runs); fixed $K = 0.20$ in `mixed_ode`; equal-mass Suite-2 $v_\infty = 0.1$ kernels applied across $a \le a_h$ (whereas $v_\infty = 1.0$ softens binaries with $\overline{\Delta E/E} = -0.226$); single-bin $z = 0$ MC variance is $\sim 15\text{--}20\%$ at `n_bin = 8000` (vs `0.46%` on $\langle R_{\rm proc}/R_{\rm iso}\rangle_{z\le 2}$).
3. **Late-capture model uncertainties:** $R_{\rm L2}(0)$ spans `35–557×` between DM14 and capped ($c \le 10^3$) formation-redshift concentrations where isocurvature halos collapse early, has a `10.4%` HMF/shell grid shift (`44×10` vs `88×20`), and $R_{\rm L3}$ relies on relaxation-core regularization ($t_r < t/18$).
4. **Extended mass functions & spins:** Mode B continuous MC and late captures are monochromatic ($m = 30\,M_\odot$); unequal-mass halo processing and spin/accretion/2.5PN capture evolution remain open.

---

## 6. Inventory of Generated Data Files (`data/`)

Every file below is regenerated from scratch by `bash run_all.sh`:
- `kernels_suite1.json`, `kernels_suite2.json`, `kernels_suite2.csv`, `benchmark_2404.json`
- `e2_benchmark_fig5.csv`, `e2_redshift_grid.csv`, `e2_alpha_sensitivity.csv`, `hyp_cache.npz`, `convergence_e2.csv`
- `e3_benchmark.json`, `e3_redshift_grid.csv`, `e3_kirkwood_check.csv`, `convergence_e3.csv`, `convergence_e3_bulk.csv`
- `stasenko_vs_contmc.csv`, `stasenko_summary.json`, `convergence_halo_mc.csv`
- `cosmo_halo_processing.csv`, `cosmo_halo_summary.json`
- `late_captures_redshift.csv`, `late_captures_zf_boost.csv`, `late_prefactor_check.json`, `convergence_late.csv`
- `unified_merger_rates.csv`, `lvk_z0_fine_grid.csv`, `sgwb_spectra.csv`, `sgwb_and_lvk_summary.json`, `convergence_sgwb.csv`
