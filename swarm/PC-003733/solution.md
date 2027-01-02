# PC-003733: Finite-Temperature, Variable-$Y_e$ Unified Hadron–Quark Crossover Equation of State for Binary Neutron-Star Mergers

## Executive Summary & Scope

**Scope statement (explicit):** This work delivers **Part 1** — construction, microscopic calibration, and 3D thermodynamic auditing of a two-domain finite-temperature ($0 \le T \le 100$ MeV), variable-electron-fraction ($0.05 \le Y_e \le 0.60$), density ($0.05 \le n_B/n_0 \le 7.5$, $n_0 = 0.16\,\mathrm{fm}^{-3}$) hadron–quark crossover EOS derived from a single scalar thermodynamic potential within each of its two density domains ($n_B < 0.12\,\mathrm{fm}^{-3}$: pure Togashi hadronic Helmholtz free energy $F_H(n_B, T, Y_Q)$; $n_B \ge 0.12\,\mathrm{fm}^{-3}$: single scalar log-sum-exp grand-canonical potential $P_{\rm cross}(T, \tilde\mu_B, Y_Q)$; switched directly at $n_B = 0.12\,\mathrm{fm}^{-3}$ without free-energy or pressure matching across the boundary) — **plus** exact general-relativistic (GR) hot/isentropic Tolman–Oppenheimer–Volkoff (TOV) sequences ($s/n_B \in \{0,1,2,3,4\}\,k_B$, $\beta$-equilibrium and neutrino-trapped $Y_L \in \{0.35, 0.40\}$) and Kokkotas–Ruoff-verified Chandrasekhar fundamental radial pulsation frequencies $f_0(M)$ comparing genuine finite-$T$ crossover thermodynamics against cold crossover models with constant-$\Gamma_{\rm th}$ ideal-gas thermal supplements. It does **not** perform 3+1D general-relativistic hydrodynamic (GRHD) merger simulations or compute post-merger gravitational-wave peak frequency shifts $\Delta f_2$ or prompt-collapse threshold shifts $\Delta M_{\rm th}$; cold-star empirical fits such as Bauswein–Baumgarte–Janka (2013) are not applied to hot isentropic stars, and quantitative merger observables remain open.

**Core results:**
1. **Why naive finite-$T$ QHC21 interpolation fails:** Extending QHC21's fixed-$(n_L, n_U) = (1.5, 3.5)\,n_0$ quintic Hermite pressure interpolation directly to finite $(T, Y_e)$ violates thermodynamic convexity ($\chi_{\tilde B} = \partial^2 P/\partial \tilde\mu_B^2 \le 0$) on **4/40** tested $(T, Y_Q)$ slices for HK sharp-cutoff NJL ($\max\bar\xi = 0.829$, worst $\chi = -0.00061\,\mathrm{fm}^{-3}/\mathrm{MeV}$ at $T=100$ MeV, $Y_Q=0$) and **11/40** slices for RG-consistent NJL ($\max\bar\xi = 1.054 > 1$, worst $\chi = -0.00217$, where $\bar\xi = (P_U - P_L - \Delta\mu\, n_L)/[\Delta\mu(n_U-n_L)] > 1$ makes any convex $C^1$ curve mathematically impossible).
2. **Two-domain quark-dominated LSE EOS (`UnifiedLSEQHCEOS`):** Using a single Helmholtz potential (CompOSE Togashi `eos/106`, $w_Q \equiv 0$) for $n_B < 0.12\,\mathrm{fm}^{-3}$ and a single scalar log-sum-exp (LSE) grand-canonical potential $P_{\rm cross}(T, \tilde\mu_B, Y_Q)$ ($\tilde\mu_B \equiv \mu_B + Y_Q \mu_Q$) for $n_B \ge 0.12\,\mathrm{fm}^{-3}$ — combining the exact Maxwell–Legendre-transformed Togashi nuclear EOS ($C^1$ quadratic continuation past $n_{\rm cap}=2.0\,n_0$, $\chi_{\rm cap}=4.5\times 10^{-4}\,\mathrm{fm}^{-3}/\mathrm{MeV}$) with a color-neutral, vector-repulsive, 2SC/CFL 3-flavor NJL quark EOS ($H/G=1.52$, wide $\mu_Q\in[-360,+140]$ MeV, low-$\mu_q$ extended down to $100$ MeV with `1716/1716` global-minimum convergence, and zero-vacuum-leak branch LSE $-\sigma_b \ln N_{\rm br}$ with $\sigma_b=12.0$, $\sigma_P=6.0$, $\Delta_B=25.0\,\mathrm{MeV/fm^3}$) — we export three models in `ft_qhc21t_eos.h5` (2.81 MB, **including the exact LSE quark weight `w_Q`**):
   - **`FT-QHC21T-B`** (HK sharp cutoff $\Lambda'=631.4$ MeV, $g_V/G=1.00$, $H/G=1.52$): **quark-dominated cores** ($w_Q(3.5\,n_0)=0.46$, $w_Q(5.0\,n_0)=1.00$, $w_Q(6.74\,n_0)=1.00$; **$w_Q(n_c[M_{\max}]) = 0.91\text{–}0.96$** across $s=0\text{–}2$, $\beta$-eq & trapped $Y_L$). **0.00% violations** in $s>0$, $C_V>0$ (`0/3,420`), $\chi_{\tilde B}>0$, and $0 < c_s^2 \le 1$ ($[0.0292, 0.9472]$, `0/3,648`) across the exported $n_B \ge n_0$ core grid.
   - **`FT-QHC21T-RG`** (HK RG-consistent minimal scheme $\Lambda=10\Lambda'$, $g_V/G=0.90$, $H/G=1.52$): **quark-dominated cores** ($w_Q(3.5\,n_0)=0.40$, $w_Q(5.0\,n_0)=0.98$, $w_Q(6.74\,n_0)=1.00$; **$w_Q(n_c[M_{\max}]) = 0.83\text{–}0.94$** across $s=0\text{–}2$, $\beta$-eq & trapped $Y_L$; $T_{c,\max} \le 79.5$ MeV even at $s/n_B=4$). **0.00% violations** in $s>0$, $\chi_{\tilde B}>0$, and $0 < c_s^2 \le 1$ ($[0.0284, 0.7879]$, `0/3,648`), and **1/3,420** ($0.03\%$) $C_V<0$ edge point in the exported $n_B \ge n_0, T>0$ grid at $(T=100\,\mathrm{MeV}, n_B=1.10\,n_0, Y_e=0.05)$.
   - **`FT-QHC21T-RG0`** (unpaired RG-consistent control, $H/G=0.00$, $g_V/G=0.90$, **same** $\Delta_B=25.0$): explicitly documented as a **delayed-onset control** ($w_Q(n_c[M_{\max}])=0.00\text{–}0.39$ because $H=0$ lacks diquark condensation pressure), supplemented by **direct pure-$P_Q(\text{RG0})$** ($w_Q\equiv 1$, fine table `fails=0` matching `libnjl.so`).
3. **Exact cold recovery & astrophysical viability:** At $T=0$, $\beta$-eq, quintic Hermite recovers CompOSE `QHC21T_A–D` (`eos/236–239`) quark sectors to **$\le 0.0023\%$** in $P$ and $\le 0.0018\%$ in $n_B$, and recovers full `QHC21T_B` (+ outer crust) to $M_{\max}=2.2007$ vs $2.1993\,M_\odot$ (`0.06%`), $R_{1.4}=11.857$ vs $11.853$ km (`0.004` km), $R_{1.6}=11.980$ vs $11.961$ km (`0.019` km), $R_{2.08}=11.850$ vs $11.809$ km, $\Lambda_{1.4}=393.0$ vs $371.3$. With charge neutrality and $\beta$-equilibrium verified at every profile node (`max |Y_e + Y_\mu - Y_Q| <= 5.2e-10`, `max |\mu_Q + \mu_e| = 0.0` MeV on all $\beta$-eq sequences), our quark-dominated LSE baselines obey PSR J0740+6620, NICER, and GW170817: `FT-QHC21T-B` gives $M_{\max}=2.374\,M_\odot, R_{1.4}=11.852$ km, $\Lambda_{1.4}=472$, $f_0(1.6)=4584$ Hz; `FT-QHC21T-RG` gives $M_{\max}=2.378\,M_\odot, R_{1.4}=11.814$ km, $\Lambda_{1.4}=465$, $f_0(1.6)=4675$ Hz (no outer crust below $10^{-4}\,\mathrm{fm}^{-3}$).
4. **Pure-quark-verified $\Gamma_{\rm th}(n_B, T, Y_e)$ & CFL $\to$ 2SC breaking:** Because $w_Q \ge 0.98$ at $5.0\,n_0$ and $w_Q = 1.00$ at $6.74\,n_0$, `P_cross` tracks **pure NJL quark matter `P_Q`** closely (e.g., `RG`, $5.0\,n_0, Y_e=0.10$: `Gth_cross = 2.86` vs `pure P_Q = 3.09` at $T=20$, `1.84` vs `1.87` at $T=50$, `1.33` vs `1.34` at $T=100$; $6.74\,n_0, Y_e=0.10$: `1.85` vs `2.12` at $T=20$, `1.59` vs `1.63` [`raw: 1.59`] at $T=50$, `1.34` vs `1.34` at $T=100$). Raising $Y_e = 0.10 \to 0.35$ (neutrino trapping) breaks CFL into 2SC and lowers $\Gamma_{\rm th}$ at $5.0\,n_0$: from **$2.86 \to 1.73$** ($T=20$, RG), **$1.84 \to 1.48$** ($T=50$, RG), and **$2.40 \to 1.83$** ($T=20$, B). By contrast, pure unpaired `RG0` ($w_Q\equiv 1$) stays near the relativistic gas value ($\Gamma_{\rm th} = 0.91\text{–}1.32$ across $5.0\text{–}6.74\,n_0$).
5. **Non-monotonic $M_{\max}(s)$ & $M_{b,\max}(s)$ turnover vs constant $\Gamma_{\rm th}$:** Genuine finite-$T$ **`FT-QHC21T-RG`** exhibits a clear **thermal turnover** in maximum gravitational and baryonic masses along $\beta$-eq isentropes: $M_{\max}(s/n_B)$ rises gently from $2.378$ ($s=0$) $\to 2.433$ ($s=1$) $\to 2.464\,M_\odot$ ($s=2$, $T_{c,\max}=58.9$ MeV), then **falls** to $2.436$ ($s=3$, $T_{c,\max}=69.5$ MeV) and $2.394\,M_\odot$ ($s=4$, $T_{c,\max}=79.5$ MeV), while the maximum baryonic mass $M_{b,\max}(s/n_B)$ peaks at $s=1$ ($2.951\,M_\odot$) and drops **below the cold value** ($2.894\,M_\odot$) to $2.747$ ($s=3$) and $2.549\,M_\odot$ ($s=4$) as diquark gaps melt and strange quarks appear — whereas cold QHC + constant $\Gamma_{\rm th}=2.00$ climbs monotonically to $M_{\max}=3.00\,M_\odot$ and $M_{b,\max}=3.37\,M_\odot$. Across **both** thermal matching densities ($1.5\,n_0$ / $3.0\,n_0$), genuine `FT-QHC21T-RG` supports systematically less maximum gravitational and baryonic mass than cold QHC + constant $\Gamma_{\rm th}=2.00$ (`2203.04528`):
   - At $s/n_B = 2\,k_B$: **$\Delta M_{\max}=-0.103 / -0.075\,M_\odot$** and **$\Delta M_{b,\max}=-0.144 / -0.122\,M_\odot$** (vs $\Gamma_{\rm th}=1.80$ [`2609.16330`]: $-0.030 / -0.026\,M_\odot$ and $-0.044 / -0.042\,M_\odot$).
   - At $s/n_B = 3\,k_B$: **$\Delta M_{\max}=-0.331 / -0.255\,M_\odot$** and **$\Delta M_{b,\max}=-0.462 / -0.408\,M_\odot$** (vs $\Gamma_{\rm th}=1.80$: $-0.197 / -0.167\,M_\odot$ and $-0.275 / -0.261\,M_\odot$).
   - **`FT-QHC21T-B` (sharp)** vs $\Gamma_{\rm th}=2.00$ ($1.5 / 3.0\,n_0$): $\Delta M_{\max}=-0.040 / -0.015\,M_\odot$ ($s=2$) and $-0.236 / -0.171\,M_\odot$ ($s=3$), confirming that sharp cutoff keeps a stiffer thermal core than RG-consistent NJL.

---

## 1. Microscopic Components, Benchmarks & Verification

### 1.1 Hadronic Sector & Radial-Mode Solver Verification
- **Togashi `eos/106`** (without electrons, stored as `togashi_subset.npz`, 4.04 MB, `max abs diff = 0.00e+00` vs full CompOSE `eos/106` table on $n_B \in [10^{-4}, 1.5]\,\mathrm{fm}^{-3}, T \le 120$ MeV): $C^1$-in-$\ln n_B$, $C^2$-in-$(T, Y_q)$ cubic-Hermite + `RectBivariateSpline` wrapper (`hadronic_togashi.py`) plus exact relativistic $e^\pm, \mu^\pm, \nu_e/\bar\nu_e, \gamma$ (`leptons.py`, including exact $m=0, T=0$ Weyl limit).
- **Chandrasekhar radial-mode solver (`tov_solver.py`):** Implements the symmetric finite-element Sturm–Liouville discretization of Chandrasekhar (1964) / Kokkotas & Ruoff (2001) Eq. (7) with exact origin regularity $u(r) = r^3 g(r), g'(0)=0$. Verified against the canonical $\Gamma=2, K=100$ ($G=c=M_\odot=1$) polytrope: $\rho_c=1.28\times 10^{-3}$ gives $M=1.4002\,M_\odot, R=14.1544$ km, **$f_0 = 1442.52$ Hz** (matching Kokkotas & Ruoff 2001 to $<0.05\%$), and `QHC21T_B` at $P_c=60\,\mathrm{MeV/fm^3}$ gives **$f_0 = 4114.24$ Hz**.

### 1.2 Quark Sector (`*_wr3.bin`) & Gholami `2512.16720` Benchmark
Compiled C solver (`njl_core.c` $\to$ `libnjl.so`, independently cross-checked against a full 36×36 Nambu–Gorkov diagonalization to `2.30e-15` [sharp] and `1.25e-13` [RG-min], with analytic entropy and density derivatives verified against centered finite differences in `verify_njl_core.py` to $\le 3\times 10^{-6}$):
- **Table construction (`build_quark_table.c`, `extend_muQ.c`, `repair_tables.py`, `prepend_low_muq.py`):**
  1. Fine unpaired `quark_HK_rgmin_H000_wr3.bin` (`13×47×22`) with $\Delta\mu_q=10$ MeV on $[240, 440]$ MeV and $\Delta\mu_q=4$ MeV across strange onset $[440, 520]$ MeV (`fails=0`, resolving the strange-quark chiral jump cleanly).
  2. Paired `quark_HK_sharp_H152_wr3.bin` and `quark_HK_rgmin_H152_wr3.bin` (`13×25×22`, 3 branches: NQM, 2SC, CFL) built on $\mu_q \in [240, 492]$ MeV, $\mu_Q \in [-120, +160]$ MeV, extended to $\mu_Q \in [-360, +160]$ MeV, repaired on skipped/stalled negative-$\mu_Q$ CFL boundary points and low-$T$ 2SC points (warm-started downward from $T=20$ MeV with $T=0$ via $T=0.5$ MeV continuation, repairing `347` [`sharp`] and `282` [`rg_min`] 2SC points).
  3. Prepended $\mu_q \in [100, 125, 150, 175, 200, 220]$ MeV with multi-seed global-minimum checks (`chiSB` vs `NQM`) to all 3 tables (**`1716/1716` converged** in every table), preventing linear-extrapolation corners at $T=80\text{–}100$ MeV, $\mu_B < 840$ MeV.
  *(Note: total branch failure counts `sharp=[11,1515,3558]`, `rg=[17,1820,3848]`, `rg0=[0]` include the 6 low-$\mu_q\le 220$ MeV rows where `2SC`/`CFL` do not exist.)*
- **CompOSE `QHC21T_A–D` quark-sector match ($T=0, \beta$-eq, HK sharp):** `A: 0.0022%`, `B: 0.0023%`, `C: 0.0021%`, `D: 0.0020%` in $P$ ($\le 0.0018\%$ in $n_B$).
- **Gholami et al. (`2512.16720`, RKH, $\mu_Q=\mu_S=0, g_V=0$):** `2SC->CFL` at $T=1$ MeV gives $\mu_{B,c}=1340.3$ MeV, $n_B=6.27 \to 9.02\,n_0$ (paper: $\sim 1340$ MeV, $\sim 6.2 \to \sim 9\,n_0$); exponential CFL thermal suppression at $\mu_B=1500$ MeV ($T=1\to 20$: $P=509.272\to 509.359, s=0\to 0.0340$; $T=100$ melts $\Delta_{1,2}\to 0$, leaving `2SC` with $\Delta_3=92.2$ MeV); $\lambda=\Lambda/\Lambda'$ convergence `1..40` (`0.16%` `10` vs `40`); fine-$\mu_q$ (`1.5` MeV) confirms unpaired $G_D=0$ strange-onset jump at $T=0$ ($n_B: 7.34 \to 8.09\,n_0$, $M_s: 398.3 \to 336.4$ MeV) producing a deep $T=10$ MeV $\Gamma_{\rm th}$ dip (`-2.72` at $7.0\,n_0$, $+0.54$ at $T=25$, $+1.01$ at $T=50$).

---

## 2. Cold Recovery, Naive Quintic Failure & Two-Domain LSE Formulation

### 2.1 Cold `QHC21T_B` Recovery & Finite-$T$ Quintic Failure
| EOS | $M_{\max}\,[M_\odot]$ | $R_{1.4}\,$[km] | $R_{1.6}\,$[km] | $R_{2.08}\,$[km] | $\Lambda_{1.4}$ | $f_0(1.4)\,$[Hz] |
|---|---|---|---|---|---|---|
| CompOSE `QHC21T_B` | 2.1993 | 11.853 | 11.961 | 11.809 | 371.3 | 4103 |
| Quintic ($n_B \ge 10^{-4}\,\mathrm{fm}^{-3}$) | 2.2007 | 11.511 | 11.692 | 11.676 | 392.6 | 4211 |
| Quintic (+ `QHC21T_B` outer crust) | 2.2007 | 11.857 | 11.980 | 11.850 | 393.0 | 4199 |

Fixed-$(1.5, 3.5)\,n_0$ quintic Hermite fails convexity across $(T, Y_Q)$ on **4/40** slices (`SHARP`, $\max\bar\xi=0.829$, worst $\chi=-0.00061$) and **11/40** slices (`RGMIN`, $\max\bar\xi=1.054 > 1$, worst $\chi=-0.00217$), both at $(T=100\,\mathrm{MeV}, Y_Q=0)$.

### 2.2 Two-Domain LSE Crossover, $0.12\,\mathrm{fm}^{-3}$ Switch, Stellar Bridging & Verified $\beta$-Equilibrium (`unified_eos.py`)
The EOS is constructed on **two separate density domains** switched directly at $n_B = 0.12\,\mathrm{fm}^{-3}$ ($0.75\,n_0$), with single-potential thermodynamics holding within each domain separately:
- **Low-density hadronic domain ($n_B < 0.12\,\mathrm{fm}^{-3}$):** Derived strictly from the single CompOSE Togashi (`eos/106`) Helmholtz free-energy potential $F_H(n_B, T, Y_Q)$ ($w_Q \equiv 0$) plus exact relativistic $e^\pm$ and photons.
- **Supranuclear crossover domain ($n_B \ge 0.12\,\mathrm{fm}^{-3}$):** Derived strictly from a single scalar log-sum-exp (LSE) grand-canonical potential on the uniform grid $(T_u\in[0,100]$ step $5$, $\tilde\mu_B\in[600,2400]$ step $10$, $Y_Q\in[0,0.65]$ step $0.025$):
$$P_{\rm cross}(T, \tilde\mu_B, Y_Q) = \sigma_P \ln\!\left[\exp\!\left(\frac{P_H^{\rm quad}(T,\tilde\mu_B,Y_Q)}{\sigma_P}\right) + \exp\!\left(\frac{P_Q(T,\tilde\mu_B,Y_Q) - \Delta_B}{\sigma_P}\right)\right],$$
with quark-dominated baseline **$n_{\rm cap}=2.0\,n_0, \chi_{\rm cap}=4.5\times 10^{-4}\,\mathrm{fm}^{-3}/\mathrm{MeV}, \sigma_P=6.0\,\mathrm{MeV/fm^3}, \Delta_B=25.0\,\mathrm{MeV/fm^3}$**, zero-vacuum-leak branch LSE $P_{\rm env} = \sigma_b[\operatorname{logsumexp}(P_{\rm br}/\sigma_b) - \ln N_{\rm br}]$ ($\sigma_b=12.0$), extended quark $\mu_B$ down to $720$ MeV and $\tilde\mu_B$ down to $740$ MeV, quadratic $T=100$ extrapolation pad ($a_1 \ge 0$), and exact quark weight $w_Q = [1 + \exp((P_H^{\rm quad} - (P_Q - \Delta_B))/\sigma_P)]^{-1}$ stored in `ft_qhc21t_eos.h5`.

**Explicit discontinuity across the $n_B = 0.12\,\mathrm{fm}^{-3}$ domain switch:** Free energies and pressures are **not** matched across $n_B = 0.12\,\mathrm{fm}^{-3}$. At $T = 0$ ($0.119 \to 0.121\,\mathrm{fm}^{-3}$), the LSE quark tail produces a positive pressure step of $+0.428 / +0.301 / +0.267\,\mathrm{MeV/fm^3}$ ($+62.3\% / +43.9\% / +38.9\%$) at $Y_e = 0.10$ and $+0.416 / +0.213 / +0.191\,\mathrm{MeV/fm^3}$ ($+56.7\% / +29.0\% / +26.0\%$) in $\beta$-equilibrium for `B / RG / RG0`. At high temperatures ($T = 80\text{–}100$ MeV), because our NJL quark sector lacks a Polyakov loop, unconfined thermal $q\bar q$ excitations raise $w_Q$ sharply at $0.12\,\mathrm{fm}^{-3}$, lowering $\tilde\mu_B$ and creating a large downward step in $F/n_B$ (and in $P$ for `RG` at $T = 100$ MeV, $Y_e = 0.05$):

| Model ($0.119999 \to 0.120001\,\mathrm{fm}^{-3}$) | $T=0, Y_e=0.05$: $F/n_B$ [MeV], $P$ [MeV/fm$^3$], $w_Q$ | $T=50, Y_e=0.05$ | $T=80, Y_e=0.05$ | $T=100, Y_e=0.05$ | $T=100, Y_e=0.35$ |
|---|---|---|---|---|---|
| `FT-QHC21T-B` | $949.68 \to 947.43$, $0.731 \to 1.124$, $w_Q=0.045$ | $852.41 \to 850.74$, $6.313 \to 6.462$, $0.033$ | $730.61 \to 723.26$, $12.962 \to 13.504$, $0.135$ | $616.95 \to 562.80$, $20.309 \to 22.384$, $0.622$ | $580.81 \to 555.03$, $21.751 \to 23.127$, $0.392$ |
| `FT-QHC21T-RG` | $949.68 \to 948.33$, $0.731 \to 1.013$, $w_Q=0.028$ | $852.41 \to 851.12$, $6.313 \to 6.420$, $0.025$ | $730.61 \to 721.71$, $12.962 \to 13.536$, $0.161$ | **$616.95 \to 546.58$, $20.309 \to 17.426$, $0.541$** | $580.81 \to 534.31$, $21.751 \to 22.114$, $0.542$ |
| `FT-QHC21T-RG0` | $949.68 \to 949.09$, $0.731 \to 0.969$, $w_Q=0.013$ | $852.41 \to 851.38$, $6.313 \to 6.516$, $0.020$ | $730.61 \to 715.66$, $12.962 \to 14.780$, $0.258$ | $616.95 \to 502.63$, $20.309 \to 20.536$, $0.761$ | $580.81 \to 508.71$, $21.751 \to 22.625$, $0.674$ |

*(Full $(T \in \{0,20,50,80,100\}, Y_e \in \{0.05,0.10,0.35,0.60\})$ switch tables are stored under `handoff_seam_0p12` in `full_results.json`.)*

**How stellar profiles bridge the $0.12\,\mathrm{fm}^{-3}$ switch:** Every TOV isentrope (`build_isentropic_profile` + `attach_low_density_crust`) combines the 27 native Togashi nodes below $0.048\,\mathrm{fm}^{-3}$ with the 38-point log-spaced grid $n_B \in [0.05, 1.30]\,\mathrm{fm}^{-3}$ (65 nodes total). The two nodes straddling the switch are $n_{B,9} = 0.110447\,\mathrm{fm}^{-3}$ ($0.690\,n_0$, pure Togashi domain, $w_Q = 0$) and $n_{B,10} = 0.120613\,\mathrm{fm}^{-3}$ ($0.754\,n_0$, LSE domain). Across all 30 stellar sequences ($s/n_B \in \{0..4\}$, $\beta$-eq and $Y_L \in \{0.35, 0.40\}$, all 3 models), the temperature at the switch stays $T \le 55.1$ MeV (well below the $T \ge 80$ MeV thermal $q\bar q$ regime) with $w_Q(n_{B,10}) \in [0.012, 0.055]$; both $P$ and $\varepsilon$ increase strictly across $[n_{B,9}, n_{B,10}]$ (e.g., `RG` $\beta$-eq: $P = 0.604 \to 0.941\,\mathrm{MeV/fm^3}$, $F/n_B = 949.12 \to 948.32$ MeV at $s=0$; $T = 52.83 \to 54.96$ MeV, $P = 6.775 \to 7.930\,\mathrm{MeV/fm^3}$, $F/n_B = 829.79 \to 825.72$ MeV at $s=4$), and zero nodes are dropped by `ColdOrIsentropicEOS`. Inside TOV integration (`tov_solver.py`), `ColdOrIsentropicEOS` bridges $[n_{B,9}, n_{B,10}]$ by piecewise log-linear interpolation of $\ln\varepsilon(\ln P)$ and $\ln n_B(\ln P)$ (and linear interpolation of $c_s^2(\ln P)$ from the finite-difference gradient $\mathrm{d}P/\mathrm{d}\varepsilon$), with no thermodynamic Maxwell/Gibbs phase-equilibrium construction across $0.12\,\mathrm{fm}^{-3}$.

**Verified charge neutrality and $\beta$-equilibrium (`unified_eos.py` `beta_eq`):** To eliminate non-neutral endpoint fallbacks and the derivative jump at $Y_Q = h_Y = 0.008$, `thermo_core` uses a smooth boundary-shrinking centered stencil $h_y = \min(0.008, Y_Q, 0.65 - Y_Q)$ (bit-for-bit identical to centered $h_Y = 0.008$ on $[0.008, 0.642]$, hence unchanged on the exported $Y_e \in [0.05, 0.60]$ HDF5 grid), and `beta_eq` scans multiple $Y_Q$ brackets across $[y_{\rm lo}, 0.60]$ (plus exact neutral CFL $Y_Q = 0, \mu_Q = \mu_e = 0$ with thermal $e^\pm$ pairs whenever $\mu_Q(0^+) \ge 0$), verifies $|Y_e + Y_\mu - Y_Q| \le 10^{-5}$ on every candidate root, selects the global minimum of total Helmholtz free energy $F_{\rm tot}$, and raises an error rather than returning a non-neutral endpoint. At $T = 0, n_B = 0.204574\,\mathrm{fm}^{-3}$ without muons, `FT-QHC21T-RG` now returns $Y_Q = Y_e = 0.0453457$ with $\mu_Q = -128.270$ MeV and $\mu_e = +128.270$ MeV. Across all 15 $\beta$-eq stellar sequences (975 nodes), $\max |Y_e - Y_Q| \le 5.2\times 10^{-10}$ and $\max |\mu_Q + \mu_e| = 0.0$ MeV; across all 15 trapped-neutrino sequences (975 nodes), $\max |Y_e - Y_Q| \le 2.5\times 10^{-13}$, $\max |Y_e + Y_\nu - Y_L| \le 2.5\times 10^{-13}$, and $\max |\mu_Q + \mu_e - \mu_\nu| \le 1.3\times 10^{-7}$ MeV on 974/975 nodes (with a single $0.27$ MeV [$0.11\%$ of $\mu_e$] cubic-spline corner residual at `RG`, $Y_L=0.40, s=0, n_B = 0.223405\,\mathrm{fm}^{-3}$, recorded in `eq_audit` of `full_results.json`).

---

## 3. Full 3D Thermodynamic Audit (`core`: $n_B \ge n_0$; `low`: $n_B < n_0$)

| Model / Grid | $\max|\Delta_{\rm Leg} F|$ | $\max|\Delta_{\rm Leg}\varepsilon|$ | Med. Maxwell $(T, n_B, Y_e)$ | $s<0$ | $C_V<0$ | $\chi_{\tilde B}\le 0$ | $\partial\mu_Q/\partial Y_e<-1$ | $[c_s^2]_{\min,\max}$ (bad) | `low` $c_s^2$ bad / $P'<0$ |
|---|---|---|---|---|---|---|---|---|---|
| `B` (audit, 1120) | $1.55\times 10^{-7}$ | $2.27\times 10^{-13}$ | (0.86%, 0.17%, 0.70%) | 0.00% | **0.00%** (0/936) | 0.00% | 3.17% | [0.0230, 1.2880] (0.19%) | 0.00% / 0.00% |
| `RG` (audit, 1120) | $2.57\times 10^{-7}$ | $2.27\times 10^{-13}$ | (1.15%, 0.15%, 0.62%) | 0.00% | 0.21% (2/936) | 0.00% | 2.98% | [0.0226, 0.7268] (**0.00%**) | 0.00% / 0.00% |
| `RG0` (audit, 1120) | $7.47\times 10^{-7}$ | $4.55\times 10^{-13}$ | (0.90%, 0.07%, 0.81%) | 0.00% | 2.03% (19/936) | 0.00% | 3.37% | [0.0233, 3.3497] (0.87%) | 0.00% / 0.00% |
| `B` (export, 9216) | $3.61\times 10^{-7}$ | $4.55\times 10^{-13}$ | (0.41%, 0.01%, 0.26%) | 0.00% | **0.00%** (0/3420) | 0.00% | 2.93% | [0.0292, 0.9472] (**0.00%**) | 0.38% / 0.22% |
| `RG` (export, 9216) | $3.00\times 10^{-7}$ | $4.55\times 10^{-13}$ | (0.46%, 0.01%, 0.24%) | 0.00% | **0.03%*** (1/3420) | 0.00% | 1.64% | [0.0284, 0.7879] (**0.00%**) | 0.38% / 0.24% |
| `RG0` (export, 9216) | $8.51\times 10^{-7}$ | $4.55\times 10^{-13}$ | (0.42%, 0.01%, 0.23%) | 0.00% | 0.85%† (29/3420) | 0.00% | 1.21% | [0.0300, 133.2] (0.69%†) | 0.38% / 0.22% |

\*Single edge point in `FT_QHC21T_RG` export (`1/3,420` core $T>0$ points): $(T=100\,\mathrm{MeV}, n_B=1.10\,n_0, Y_e=0.05)$ ($C_V=-13.98, w_Q=0.83$).  
†In delayed-onset `FT_QHC21T_RG0`, `29/3,420` $C_V<0$ points and `25/3,648` $c_s^2>1$ points cluster around the narrow $T=40\text{–}60$ MeV, $n_B=4.4\text{–}4.9\,n_0$ crossing where thermal unpaired quarks abruptly overtake $P_H^{\rm quad}$ (peaking at $c_s^2=133.2$ at $T=60, 4.40\,n_0, Y_e=0.15$).  
`low` ($0.05\,n_0 \le n_B < n_0$, `5,568` points) `cs2 <= 0` (`21` pts, $0.38\%$, e.g. $T=0, 0.58\,n_0, Y_e=0.15$) and `chi_tilde = NaN` (`1,017` pts, all at $n_B \le 0.646\,n_0$, where $d\tilde\mu_B/dn_B \le 0$) originate from Togashi `eos/106`'s sub-saturation nuclear liquid-gas spinodal, while `low` `dP/dn_B < 0` (`0.22–0.24%`) also includes the unmatched $n_B = 0.12\,\mathrm{fm}^{-3}$ domain switch at $T = 100$ MeV (Table in §2.2); all other datasets in `ft_qhc21t_eos.h5` are 100% finite everywhere.

---

## 4. Physics Results: $w_Q$ Decomposition, $\Gamma_{\rm th}$, and Hot/Isentropic TOV

![Cold recovery, LSE quark weight w_Q(n_B), Gamma_th cross vs pure P_Q at T=50 MeV, and diquark gap melting at 5.0 n_0](fig1_eos_gamma_th.png)

### 4.1 Explicit Decomposition: $w_Q$, `P_cross`, Pure $P_Q$, and Pure $P_H^{\rm quad}$
At $n_B = 5.00\,n_0$ ($w_Q=0.97\text{–}1.00$) and $6.74\,n_0$ ($w_Q=1.00$), **`FT-QHC21T-B` and `FT-QHC21T-RG` directly recover pure microscopic NJL quark matter**:

| Model | $Y_e$ | $n_B/n_0$ | $T=20$: $w_Q$ / cross / pureQ / pureH | $T=50$: $w_Q$ / cross / pureQ / pureH | $T=100$: $w_Q$ / cross / pureQ |
|---|---|---|---|---|---|
| `B` (sharp) | 0.10 | 3.50 | 0.42 / 3.32 / 2.86 / 1.74 | 0.31 / 2.43 / 1.70 / 1.65 | 0.91 / 1.17 / 1.41 |
| `B` (sharp) | 0.10 | **5.00** | **0.99 / 2.40 / 2.60** / 1.63 | **0.98 / 1.88 / 1.87** / 1.51 | **1.00 / 1.46 / 1.48** |
| `B` (sharp) | 0.10 | **6.74** | **1.00 / 0.76 / 0.42\*** / 2.06 | **1.00 / 1.15 / 1.11** / 2.20 | **1.00 / 1.36 / 1.36** |
| `B` (sharp) | 0.35 | **5.00** | **0.99 / 1.83 / 2.00** / 1.64 | **0.97 / 1.57 / 1.53** / 1.48 | **1.00 / 1.34 / 1.36** |
| `B` (sharp) | 0.35 | **6.74** | **1.00 / 2.15 / 2.57** / 2.01 | **1.00 / 1.22 / 1.18** / 2.14 | **1.00 / 1.32 / 1.31** |
| `RG` (rg_min) | 0.10 | 3.50 | 0.38 / 2.79 / 1.89 / 1.74 | 0.34 / 1.88 / 1.49 / 1.65 | 0.99 / 1.03 / 1.25 |
| `RG` (rg_min) | 0.10 | **5.00** | **0.98 / 2.86 / 3.09** / 1.63 | **0.98 / 1.84 / 1.87** / 1.51 | **1.00 / 1.33 / 1.34** |
| `RG` (rg_min) | 0.10 | **6.74** | **1.00 / 1.85 / 2.12** / 2.06 | **1.00 / 1.59 / 1.63** / 2.20 | **1.00 / 1.34 / 1.34** |
| `RG` (rg_min) | 0.35 | **5.00** | **0.99 / 1.73 / 1.84** / 1.64 | **0.99 / 1.48 / 1.50** / 1.48 | **1.00 / 1.22 / 1.21** |
| `RG` (rg_min) | 0.35 | **6.74** | **1.00 / 1.97 / 2.29** / 2.01 | **1.00 / 1.31 / 1.30** / 2.14 | **1.00 / 1.23 / 1.22** |
| `RG0` ($H=0$) | 0.10 | 5.00 | 0.00 / 1.17 / **0.91** / 1.63 | 0.19 / −0.43 / **1.08** / 1.51 | 1.00 / 0.41 / **1.21** |
| `RG0` ($H=0$) | 0.10 | 6.74 | 0.60 / −0.58 / **1.32** / 2.06 | 0.91 / −0.10 / **1.30** / 2.20 | 1.00 / 0.84 / **1.31** |
| `RG0` ($H=0$) | 0.35 | 6.74 | 0.54 / −0.65 / **1.22** / 2.01 | 0.82 / −0.18 / **1.20** / 2.14 | 1.00 / 0.75 / **1.26** |

\*Note on `B` (`sharp`) at $(6.74\,n_0, Y_e=0.10, T=20)$: raw `P_env` satisfies $s\ge 0$ strictly at every $(\mu_B, \mu_Q)$, but fixed-$Y_Q=0.10$ crosses `CFL <-> 2SC` coexistence where $\mu_Q$ drops $81.1 \to 58.5$ MeV ($T=0 \to 20$), lowering $\tilde\mu_B$ by $-13.2$ MeV and $P$ by $-13.3\,\mathrm{MeV/fm^3}$ (`Gth_pureQ_raw = -12.24`, smoothed `pureQ = +0.42`, `cross = +0.76`). Meanwhile, at $3.50\,n_0$ ($w_Q=0.31\text{–}0.44$), LSE mixing genuinely elevates `Gth_cross` above both `pureQ` and `pureH` (e.g. `RG, T=20, Ye=0.10`: `2.79` vs `1.89` / `1.74`) — showing why explicit `w_Q` reporting is essential.

**Microscopic gap melting (`FT-QHC21T-RG`, $5.0\,n_0$):** At $Y_Q=0.02$, CFL melts sharply into 2SC between $T=50$ and $60$ MeV ($\Delta_{1,2}: [167.42, 156.69]\to [0, 0]$, $\Delta_3: 191.14 \to 244.00$ MeV, $M_s: 293.76 \to 438.68$ MeV), then declines to $\Delta_3=203.20$ MeV at $T=100$. At $Y_Q=0.40$ (neutrino trapping), $5.0\,n_0$ is already 2SC at $T=0$ ($\Delta=[0,0,252.49] \to [0,0,211.60]$ MeV at $T=100$).

### 4.2 Exact GR Hot/Isentropic TOV Families & Thermal Comparison vs Constant $\Gamma_{\rm th}$
![Hot/isentropic TOV gravitational Mmax(s), baryonic Mbmax(s), thermal envelope expansion R1.6(s), and exact GR mass shifts vs constant Gamma_th](fig2_hot_tov_merger.png)

**Why cold-star merger universal fits are excluded from hot isentropes:** Empirical post-merger universal relations such as the prompt-collapse threshold fit $M_{\rm th}(M_{\max}, R_{1.6})$ of Bauswein, Baumgarte & Janka (2013) are calibrated strictly on **cold ($T=0$), nonrotating** stellar parameters; similarly, dynamical radius scalings for $f_2$ are not valid for uniformly heated spherical stars. Along hot isentropes, low-density thermal envelope inflation swells $R_{1.6}$ from $12.06$ km ($s=0$) to $18.12$ km ($s=3$) (Fig. 2c), causing cold-star fits to misbehave unphysically, and making spherical hot-star radius differences $\Delta R_{1.6}$ sensitive in sign to the thermal matching density $n_{\rm ref}$ (`-0.311` km at $1.5\,n_0$ vs `+0.106` km at $3.0\,n_0$ for RG $s=2$ vs $\Gamma_{\rm th}=2.00$). We therefore report **strictly exact GR equilibrium observables** ($M_{\max}$, $M_{b,\max}$, $R_{1.4}$, $R_{1.6}$, $R_{2.0}$, $\Lambda_{1.4}$) and **Chandrasekhar fundamental radial pulsation frequencies** ($f_0(1.6\,M_\odot)$, $f_0(2.0\,M_\odot)$), leaving quantitative merger $\Delta M_{\rm th}$ and $\Delta f_2$ to future 3+1D GRHD simulations (cf. Kaplan et al. 2014; Blacker, Bauswein & Typel 2023).

| Model | Cond. | $s/n_B$ | $M_{\max}$ | $M_{b,\max}$ | $w_Q(n_c)$ | $R_{1.4}$ | $R_{1.6}$ | $R_{2.0}$ | $\Lambda_{1.4}$ | $f_0(1.6)\,$[Hz] | $f_0(2.0)\,$[Hz] | $T_{c,\max}$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `B` | $\beta$-eq | 0 | 2.3743 | 2.8900 | **0.92** | 11.852 | 12.094 | 12.473 | 472 | 4584 | 3814 | 0.0 |
| `B` | $\beta$-eq | 1 | 2.4646 | 2.9987 | **0.96** | 12.311 | 12.488 | 12.767 | 504 | 4184 | 3736 | 51.4 |
| `B` | $\beta$-eq | 2 | 2.5223 | 2.9997 | **0.94** | 14.090 | 13.957 | 13.806 | 757 | 2933 | 3127 | 67.8 |
| `B` | $\beta$-eq | 3 | 2.5272 | 2.8744 | **0.71** | 19.691 | 18.208 | 16.294 | 3020 | 1373 | 1968 | 80.1 |
| `B` | $\beta$-eq | 4 | 2.5124 | 2.6998 | **0.86** | — | — | 25.656 | — | — | 626 | 90.3 |
| `B` | $Y_L=0.35$ | 0 / 2 | 2.4629 / 2.5325 | 2.9215 / 2.9440 | **0.93 / 0.94** | 13.947 / 16.027 | 13.805 / 15.415 | 13.628 / 14.674 | 496 / 832 | 3507 / 2532 | 3505 / 2901 | 0 / 59.0 |
| `B` | $Y_L=0.40$ | 0 / 2 | 2.4668 / 2.5303 | 2.9000 / 2.9169 | **0.91 / 0.91** | 14.686 / 16.897 | 14.381 / 16.045 | 13.991 / 15.032 | 547 / 908 | 3189 / 2314 | 3341 / 2764 | 0 / 57.5 |
| `RG` | $\beta$-eq | 0 | 2.3778 | 2.8944 | **0.94** | 11.814 | 12.064 | 12.450 | 465 | 4675 | 3874 | 0.0 |
| `RG` | $\beta$-eq | 1 | 2.4333 | 2.9505 | **0.91** | 12.279 | 12.461 | 12.749 | 521 | 4234 | 3761 | 41.1 |
| `RG` | $\beta$-eq | 2 | 2.4637 | 2.9123 | **0.92** | 14.044 | 13.918 | 13.779 | 747 | 2968 | 3140 | 58.9 |
| `RG` | $\beta$-eq | 3 | 2.4363 | 2.7473 | **0.77** | 19.586 | 18.117 | 16.234 | 2883 | 1392 | 1973 | 69.5 |
| `RG` | $\beta$-eq | 4 | 2.3938 | 2.5489 | **0.75** | — | — | 25.465 | — | — | 616 | 79.5 |
| `RG` | $Y_L=0.35$ | 0 / 2 | 2.4120 / 2.4774 | 2.8454 / 2.8629 | **0.93 / 0.84** | 13.873 / 15.967 | 13.741 / 15.357 | 13.582 / 14.641 | 508 / 830 | 3620 / 2561 | 3522 / 2917 | 0 / 51.9 |
| `RG` | $Y_L=0.40$ | 0 / 2 | 2.4120 / 2.4730 | 2.8190 / 2.8332 | **0.92 / 0.83** | 14.573 / 16.825 | 14.287 / 15.977 | 13.924 / 14.993 | 547 / 909 | 3197 / 2342 | 3373 / 2784 | 0 / 50.8 |
| `RG0` | $\beta$-eq | 0 / 2 | 2.6750 / 2.6606 | 3.3616 / 3.2119 | 0.00 / 0.17 | 11.794 / 14.009 | 12.047 / 13.890 | 12.439 / 13.760 | 467 / 727 | 4726 / 2990 | 3981 / 3177 | 0 / 57.7 |

**Genuine finite-$T$ vs cold + constant $\Gamma_{\rm th}$ exact hot-TOV shifts ($\Delta X \equiv X_{\rm gen} - X_{\rm const}$; gravitational $\Delta M_{\max}$, baryonic $\Delta M_{b,\max}$, $\Delta R_{1.6}$, and radial mode $\Delta f_0(1.6\,M_\odot)$):**

| Model ($s/n_B$, $n_{\rm ref}$) | $\Gamma_{\rm th}=1.50$ | $\Gamma_{\rm th}=1.75$ | $\Gamma_{\rm th}=1.80$ (`2609.16330`) | $\Gamma_{\rm th}=2.00$ (`2203.04528`) |
|---|---|---|---|---|
| `B` ($s=2$, $1.5\,n_0$) | $\Delta M=+0.124, \Delta M_b=+0.175, \Delta R_{1.6}=+0.24$ km, $\Delta f_0=-361$ Hz | $+0.050, +0.074, -0.07, +49$ | $+0.034, +0.052, -0.12, +117$ | $-0.040, -0.051, -0.34, +350$ |
| `B` ($s=2$, $3.0\,n_0$) | $+0.119, +0.187, -0.18, -91$ | $+0.048, +0.074, -0.12, +84$ | $+0.035, +0.053, -0.09, +98$ | $-0.015, -0.031, +0.03, +113$ |
| `B` ($s=3$, $1.5\,n_0$) | $+0.092, +0.121, +1.00, -399$ | $-0.067, -0.094, -0.69, +159$ | $-0.101, -0.140, -0.89, +170$ | **$-0.236, -0.328, -1.11, +103$** |
| `B` ($s=3$, $3.0\,n_0$) | $+0.084, +0.134, -0.21, -103$ | $-0.056, -0.090, -0.06, +70$ | $-0.081, -0.131, +0.10, +41$ | **$-0.171, -0.282, +0.85, -134$** |
| `RG` ($s=2$, $1.5\,n_0$) | $+0.061, +0.081, +0.25, -374$ | $-0.014, -0.021, -0.04, +29$ | $-0.030, -0.044, -0.10, +101$ | **$-0.103, -0.144, -0.31, +339$** |
| `RG` ($s=2$, $3.0\,n_0$) | $+0.056, +0.091, -0.10, -136$ | $-0.013, -0.021, -0.03, +21$ | $-0.026, -0.042, -0.01, +37$ | **$-0.075, -0.122, +0.11, +56$** |
| `RG` ($s=3$, $1.5\,n_0$) | $-0.005, -0.015, +1.02, -415$ | $-0.163, -0.228, -0.61, +158$ | $-0.197, -0.275, -0.82, +172$ | **$-0.331, -0.462, -1.08, +116$** |
| `RG` ($s=3$, $3.0\,n_0$) | $-0.010, -0.007, +0.39, -247$ | $-0.143, -0.220, +0.52, -48$ | $-0.167, -0.261, +0.64, -55$ | **$-0.255, -0.408, +1.23, -189$** |
| `RG0` ($s=2$, $1.5\,n_0$) | $+0.015, +0.011, +0.26, -380$ | $-0.025, -0.040, -0.03, +25$ | $-0.034, -0.051, -0.09, +96$ | $-0.073, -0.105, -0.30, +337$ |

Notice the key structural separation: core-controlled maximum gravitational and baryonic mass shifts ($\Delta M_{\max}, \Delta M_{b,\max}$) are robustly negative across both $n_{\rm ref} = 1.5\,n_0$ and $3.0\,n_0$ for $\Gamma_{\rm th} \ge 1.75$ (reflecting genuine quark-core thermal softening), whereas envelope-controlled radius and radial-mode shifts ($\Delta R_{1.6}$, $\Delta f_0(1.6)$) depend strongly on where $\varepsilon_{\rm th}$ is matched (even flipping sign between $1.5\,n_0$ and $3.0\,n_0$ at $s=3$). Along $\beta$-eq isentropes of **`FT-QHC21T-RG`**, $\Gamma_{\rm th}(1.5, 2.5, 3.5, 5.0\,n_0)$ is: $s=1$: $(1.82, 1.81, 2.45, 2.32)$; $s=2$: $(1.76, 1.71, 1.67, 1.78)$; $s=3$: $(1.71, 1.52, 1.26, 1.58)$; $s=4$: $(1.62, 1.29, 1.07, 1.48)$. For **`FT-QHC21T-B`**: $s=1$: $(1.79, 1.90, 3.17, 2.15)$; $s=2$: $(1.76, 1.75, 2.20, 1.76)$; $s=3$: $(1.71, 1.63, 1.64, 1.61)$; $s=4$: $(1.64, 1.46, 1.34, 1.56)$.

### 4.3 Core-vs-Envelope Decomposition & Fixed-Baryonic-Mass Stability (`hot_core_analysis.py`)
Decomposing each star's radius at $n_B = n_0$ into supranuclear core $R_{\rm core}(n_B \ge n_0)$ and sub-saturation thermal envelope $R_{\rm env}(n_B < n_0) = R - R_{\rm core}$ (stored in `hot_core_diagnostics.json`, `n_pc=28`) quantitatively explains both why total $R_{1.6}(s)$ breaks cold-star universal fits and how genuine finite-$T$ quark softening compresses heavy cores at fixed conserved baryonic mass $M_b$:

| Sequence (`FT-QHC21T-RG`) | $M=1.60\,M_\odot$: $R = R_{\rm core} + R_{\rm env}$ (`env %`) | $M_b=2.60\,M_\odot$: $n_c/n_0$, $R_{\rm core}$ [km], $f_0$ [Hz] | $M_b=2.80\,M_\odot$: $n_c/n_0$, $R_{\rm core}$ [km], $f_0$ [Hz] |
|---|---|---|---|
| Genuine $s=0$ | $12.064 = 11.109 + 0.955$ (`7.9%`) | $2.93$, $11.939$, $3272$ | $3.31$, $12.049$, $2462$ |
| Genuine $s=1$ | $12.461 = 11.069 + 1.392$ (`11.2%`) | $2.88$, $11.908$, $3221$ | $3.20$, $12.025$, $2579$ |
| Genuine $s=2$ | $13.918 = 10.864 + 3.054$ (`21.9%`) | $2.82$, $11.904$, $2817$ | **$3.16$, $11.995$, $2290$** |
| $\Gamma_{\rm th}=1.80$, $s=2$ (@$1.5 / 3.0\,n_0$) | $14.015 / 13.924$ (`22.4% / 21.8%`) | $2.77 / 2.78$, $11.932 / 11.913$, $2863 / 2882$ | $3.08 / 3.09$, $12.032 / 12.043$, $2390 / 2396$ |
| $\Gamma_{\rm th}=2.00$, $s=2$ (@$1.5 / 3.0\,n_0$) | $14.229 / 13.813$ (`23.4% / 20.8%`) | $2.66 / 2.70$, $12.019 / 11.997$, $2810 / 2921$ | $2.88 / 2.92$, $12.145 / 12.127$, $2532 / 2583$ |
| Genuine $s=3$ | $18.117 = 9.908 + 8.209$ (**`45.3%`**) | **$2.90$, $11.756$, $1916$** | **Unstable** ($M_b > M_{b,\max}=2.747\,M_\odot$) |
| $\Gamma_{\rm th}=1.80$, $s=3$ (@$1.5 / 3.0\,n_0$) | $18.937 / 17.478$ (`50.7% / 42.9%`) | $2.54 / 2.60$, $11.831 / 11.853$, $2036 / 2218$ | Stable: $2.78 / 2.84$, $11.972 / 12.011$, $1972 / 2096$ |
| $\Gamma_{\rm th}=2.00$, $s=3$ (@$1.5 / 3.0\,n_0$) | $19.201 / 16.889$ (`57.5% / 40.6%`) | $2.31 / 2.46$, $11.843 / 11.987$, $1792 / 2220$ | Stable: $2.48 / 2.64$, $12.093 / 12.144$, $1853 / 2181$ |

At $M=1.60\,M_\odot$, the sub-saturation envelope grows $8.6\times$ between $s=0$ and $s=3$ ($0.955 \to 8.209$ km, reaching $45.3\%$ of $R_{1.6}$, and $57.5\%$ for $\Gamma_{\rm th}=2.00$ at $1.5\,n_0$) while $R_{\rm core}$ *contracts* ($11.109 \to 9.908$ km). At fixed conserved $M_b = 2.60$ and $2.80\,M_\odot$, genuine finite-$T$ `FT-QHC21T-RG` produces a **consistently denser, smaller supranuclear core** (higher $n_c$ and smaller $R_{\rm core}$) across both matching densities; however, the **fundamental radial pulsation frequency shift $\Delta f_0$ does not have a uniform sign at fixed $M_b$**:
- At $M_b = 2.60\,M_\odot$ (well below $M_{b,\max}$), $\Delta f_0$ relative to $\Gamma_{\rm th} = 2.00$ **changes sign with the matching density $n_{\rm ref}$**: at $s/n_B = 3$, genuine `RG` gives $1916$ Hz versus $1792$ Hz ($\Delta f_0 = +124$ Hz) for $\Gamma_{\rm th} = 2.00$ matched at $1.5\,n_0$ and $2220$ Hz ($\Delta f_0 = -304$ Hz) matched at $3.0\,n_0$ (and at $s/n_B = 2$, $2817$ Hz vs $2810$ Hz at $1.5\,n_0$ and $2921$ Hz at $3.0\,n_0$). Because $f_0$ is a global stellar mode sensitive to outer-envelope expansion as well as core stiffness, the strong envelope inflation of $\Gamma_{\rm th}=2.00$ matched at $1.5\,n_0$ ($R = 16.35$ km vs $15.19$ km for genuine `RG` at $s=3, M_b=2.60\,M_\odot$) depresses its $f_0$ below genuine `RG` despite its lower central density.
- Closer to the collapse limit at $M_b = 2.80\,M_\odot$, core thermal softening dominates across both matching densities: genuine `RG` lowers $f_0$ at $s=2$ ($2290$ Hz vs $2390 / 2396$ Hz for $\Gamma_{\rm th}=1.80$ and $2532 / 2583$ Hz for $\Gamma_{\rm th}=2.00$, i.e. $\Delta f_0 = -242 / -293$ Hz vs $\Gamma_{\rm th}=2.00$) and loses static equilibrium altogether at $s=3$ ($M_b > M_{b,\max} = 2.747\,M_\odot$), while both $\Gamma_{\rm th}=1.80$ and $2.00$ remain stable at both matching densities.

For the sharp-cutoff variant `FT-QHC21T-B` (also saved in `hot_core_diagnostics.json`), the envelope inflates similarly ($R_{\rm env}$: $0.975$ km [`8.1%`] at $s=0$ to $8.333$ km [`45.8%`] at $s=3$), $\Delta f_0$ at $s=3, M_b=2.60\,M_\odot$ likewise changes sign vs $\Gamma_{\rm th}=2.00$ ($2097$ Hz vs $1764 / 2118$ Hz), and its stiffer thermal core keeps $M_b=2.80\,M_\odot$ marginally stable at $s=3$ ($n_c=3.19\,n_0$, $R_{\rm core}=11.873$ km, $f_0=1693$ Hz — denser and lower in $f_0$ than constant $\Gamma_{\rm th}=2.00$'s $n_c=2.48 / 2.61\,n_0$, $R_{\rm core}=12.100 / 12.126$ km, $f_0=1827 / 2108$ Hz).

---

## 5. Convergence & Crossover-Parameter Sensitivity

| Test | Settings | Key Output | Rel. Change |
|---|---|---|---|
| **NJL quadrature** (`RKH, CFL, T=50`) | $(8,10,10)\to(12,16,16)\to\dots\to(48,52,52)$ | $P=529.48833491\to 529.48833732$ | $<10^{-10}$ |
| **Gap tolerance** (`HK rg_min, T=50`) | $10^{-4}\to 10^{-6}\to 10^{-8}\to 10^{-10}\to 10^{-12}$ | $P=324.390903524\to 324.390903530$ | $<3\times 10^{-11}$ |
| **RG cutoff $\lambda=\Lambda/\Lambda'$** | $1\,(\text{sharp})\to 2\to 5\to 10\to 20\to 40$ | $P=431.83\to 507.87\to 526.81\to 529.49\to 530.16\to 530.32$ | `0.16%` (`10` vs `40`) |
| **Quark $\mu_q$ step** (`T=50, \mu_Q=-40`) | $\Delta\mu_q = 28\to 14\to 7$ MeV | $P(1600)=360.07534\to 360.33080\to 360.33273$ | `0.0005%` (`14` vs `7`) |
| **TOV `dr_max`** (`RG, s=0, P_c=65`) | $0.20\to 0.10\to 0.05\to 0.025\to 0.0125$ km | $M=1.5532452\to 1.5532393$, $R=11.998880\to 11.998858$, $\Lambda=261.84\to 261.84$, $f_0=4743.4\to 4740.9$ Hz | $<0.001\%$ ($M,R,\Lambda$); $0.05\%$ ($f_0$) |

**Crossover-parameter sensitivity (`FT-QHC21T-RG`, all 7 variants: `0.00%` bad $s, \chi_{\tilde B}, c_s^2$, `0.00%` low $c_s^2$/$P'<0$, `0.48%` $C_V<0$ at the single $(T=100, n_0)$ corner):**

| Variant ($n_{\rm cap}/n_0, \chi_{\rm cap}, \sigma_P, \Delta_B$) | $M_{\max}(s=0)$ | $R_{1.4}(s=0)$ | $\Lambda_{1.4}(s=0)$ | $M_{\max}(s=3)$ | $R_{1.6}(s=3)$ | $\max c_s^2$ |
|---|---|---|---|---|---|---|
| Baseline `(2.0, 4.5e-4, 6, 25)` | 2.3762 | 11.813 | 476.4 | 2.4374 | 18.115 | 0.7260 |
| `(2.0, 4.5e-4, 6, 30)` | 2.4042 | 11.783 | 469.5 | 2.4629 | 18.078 | 0.7349 |
| `(2.0, 4.5e-4, 8, 25)` | 2.3765 | 11.929 | 492.7 | 2.4392 | 18.330 | 0.7082 |
| `(2.0, 4.5e-4, 10, 30)` | 2.4037 | 11.978 | 496.9 | 2.4607 | 18.465 | 0.7085 |
| `(1.8, 4.5e-4, 6, 25)` | 2.3663 | 12.045 | 556.6 | 2.4481 | 18.162 | 0.6575 |
| `(2.0, 4.0e-4, 6, 25)` | 2.3873 | 11.831 | 489.1 | 2.4470 | 18.115 | 0.7796 |
| `(2.0, 5.0e-4, 6, 25)` | 2.3692 | 11.795 | 462.1 | 2.4237 | 18.115 | 0.6699 |

Because cores are quark-dominated ($w_Q(n_c)=0.85\text{–}0.97$), varying $\chi_{\rm cap}\in[4,5]\times 10^{-4}$ shifts $M_{\max}$ by only $\pm 0.009\,M_\odot$.

---

## 6. Key Limitations & Caveats

1. **No 3+1D GRHD or merger $\Delta M_{\rm th}, \Delta f_2$ estimates:** Only static/isentropic spherical TOV sequences and linear Chandrasekhar radial modes are computed here. Cold-star universal relations (such as Bauswein et al. 2013) do not apply to hot thermally inflated isentropic stars; quantitative post-merger GW peak frequency shifts $\Delta f_2$ and prompt-collapse threshold shifts $\Delta M_{\rm th}$ require 3+1D GRHD simulations with differential rotation, shock heating, and neutrino transport.
2. **Two-domain construction & unmatched $0.12\,\mathrm{fm}^{-3}$ switch:** Single-potential thermodynamic consistency holds separately within $n_B < 0.12\,\mathrm{fm}^{-3}$ (pure Togashi Helmholtz $F_H$) and $n_B \ge 0.12\,\mathrm{fm}^{-3}$ (LSE grand-canonical $P_{\rm cross}$ with phenomenological parameters $n_{\rm cap}=2.0\,n_0, \chi_{\rm cap}=4.5\times 10^{-4}, \sigma_P=6.0, \Delta_B=25.0, \sigma_b=12.0$ and mollifiers $\sigma_T=5, \sigma_{\tilde\mu}=20, \sigma_Y=0.03$), but free energy and pressure are **not** matched across $0.12\,\mathrm{fm}^{-3}$. At $T = 0$, the pressure step is $+0.267\text{–}+0.428\,\mathrm{MeV/fm^3}$ ($Y_e=0.10$) and $+0.191\text{–}+0.416\,\mathrm{MeV/fm^3}$ ($\beta$-eq); at $T = 100$ MeV, $Y_e = 0.05$, unconfined NJL thermal $q\bar q$ pairs ($w_Q = 0.541\text{–}0.761$) cause $F/n_B$ to drop by $-54.15$ (`B`), $-70.37$ (`RG`: $616.95 \to 546.58$ MeV, with $P: 20.309 \to 17.426\,\mathrm{MeV/fm^3}$), and $-114.32$ MeV (`RG0`). Stellar profiles ($s/n_B \le 4$) remain below $T \le 55.1$ MeV at the switch and bridge $[0.110447, 0.120613]\,\mathrm{fm}^{-3}$ by log-linear interpolation in `ColdOrIsentropicEOS` rather than a Maxwell/Gibbs phase match. LSE mixing also elevates $\Gamma_{\rm th}^{\rm cross}$ above both pure-$P_Q$ and pure-$P_H^{\rm quad}$ in the $w_Q\sim 0.3\text{–}0.5$ window ($3.5\,n_0$).
3. **Omitted QCD degrees of freedom & residual edge points:** No Polyakov loop (driving both the $T=80\text{–}100$ MeV discontinuity at $0.12\,\mathrm{fm}^{-3}$ and the 1/3,420 exported $C_V<0$ edge point in `RG` at $T=100, 1.10\,n_0, Y_e=0.05$), no CFL Goldstone/kaon condensation, no hyperons/pions, and localized $1.21\text{–}2.93\%$ $\partial\mu_Q/\partial Y_e<-1$ MeV points near liquid-gas / `CFL <-> 2SC` coexistence. In unpaired `FT-QHC21T-RG0` at the same $\Delta_B=25.0$, delayed deconfinement leaves `29/3,420` $C_V<0$ and `25/3,648` $c_s^2>1$ points near $T=40\text{–}60$ MeV, $n_B=4.4\text{–}4.9\,n_0$ (pure-$P_Q(\text{RG0})$ is reported separately). On one trapped-neutrino node (`RG`, $Y_L=0.40, s=0, n_B=0.223405\,\mathrm{fm}^{-3}$), a $4\times 10^{-4}\,\mathrm{fm}^{-3}$ cubic-spline oscillation near the $T=0$ liquid-gas saturation corner leaves a $0.27$ MeV ($0.11\%$) residual in $\mu_Q + \mu_e - \mu_\nu$ while charge neutrality and lepton conservation hold to $5.6\times 10^{-16}$.
4. **Outer crust truncation:** TOV stars use `nb_min = 1e-4 fm^-3` (shifting cold absolute radii down by $\sim 0.34$ km uniformly across genuine and constant-$\Gamma_{\rm th}$ sequences; matching `QHC21T_B` outer crust restores $R_{1.4}=11.857$ vs $11.853$ km).

---

## 7. Reproducibility, Packaged Files & Exact Ordered Commands

All files required to use the finite-temperature EOS and verify every number and figure are packaged directly in this folder:
- **Packaged EOS & benchmark data:** `ft_qhc21t_eos.h5` (2.81 MB, 3 models × 9,216 grid points including `w_Q`), `quark_HK_sharp_H152_wr3.bin`, `quark_HK_rgmin_H152_wr3.bin`, `quark_HK_rgmin_H000_wr3.bin`, `togashi_subset.npz` (4.04 MB, extracted from CompOSE `eos/106`, `https://compose.obspm.fr/eos/106`, storing columns `[0, 1, 5]` i.e. $P/n_B$, $s/n_B$, $F/(n_B m_n)-1$ over $n_B \in [10^{-4}, 1.5]\,\mathrm{fm}^{-3}$, $T \le 120$ MeV, $Y_q \in [0.01, 0.65]$), and `compose/QHC21T_{A,B,C,D}/{eos.nb, eos.t, eos.thermo, eos.mr}` (from CompOSE `eos/236–239`, `https://compose.obspm.fr/eos/236`–`239`).
- **Source code & generated outputs:** `njl_core.c`, `build_quark_table.c`, `extend_muQ.c`, `repair_tables.py`, `prepend_low_muq.py`, `njl_api.py`, `leptons.py`, `hadronic_togashi.py`, `tov_solver.py`, `unified_eos.py`, `run_full_analysis.py`, `hot_core_analysis.py`, `bench_gholami25.py`, `convergence_njl.py`, `verify_njl_core.py`, `make_figures.py`, `cold_eos_comparison.csv`, `gholami25_benchmark.json`, `convergence_njl.json`, `full_results.json`, `hot_core_diagnostics.json`, `fig1_eos_gamma_th.png`, `fig2_hot_tov_merger.png`.

### 7.1 Using the Packaged Tables to Reproduce the Full Analysis & Figures
```bash
# 1. Rebuild ft_qhc21t_eos.h5, cold_eos_comparison.csv, full_results.json, and figures (~48 min on 1 core)
python3 run_full_analysis.py
python3 make_figures.py

# 2. Reproduce core-vs-envelope & fixed-M_b diagnostics for RG and B (hot_core_diagnostics.json, ~12 min)
python3 hot_core_analysis.py

# 3. Compile libnjl.so and verify the NJL C solver, Gholami et al. benchmark, convergence & QHC21T_A-D (~4 min)
#    (njl_api.py and verify_njl_core.py also auto-compile libnjl.so if absent)
gcc -O3 -shared -fPIC njl_core.c -lm -o libnjl.so
python3 verify_njl_core.py
python3 convergence_njl.py
```

### 7.2 Regenerating All Three `quark_HK_*_wr3.bin` Tables from Scratch
No undocumented intermediate `*_wr.bin` or `H000_w.bin` inputs are needed; `repair_tables.py` reads `*_w.bin` directly (repairing both skipped negative-$\mu_Q$ CFL boundary points and low-$T$ 2SC points) and builds the fine unpaired `H000` table directly:
```bash
gcc -O3 -shared -fPIC njl_core.c -lm -o libnjl.so
gcc -O3 build_quark_table.c -lm -o build_quark_table
gcc -O3 extend_muQ.c -lm -o extend_muQ

# Build base tables (mu_q in [240, 492], mu_Q in [-120, +160]) and extend to mu_Q in [-360, +160]
./build_quark_table HK sharp  1.52 quark_HK_sharp_H152.bin  1.0
./extend_muQ        HK sharp  1.52 quark_HK_sharp_H152.bin  quark_HK_sharp_H152_w.bin  1.0
./build_quark_table HK rg_min 1.52 quark_HK_rgmin_H152.bin 10.0
./extend_muQ        HK rg_min 1.52 quark_HK_rgmin_H152.bin quark_HK_rgmin_H152_w.bin 10.0

# Build fine H=0 table + repair negative-muQ CFL & low-T 2SC (*_w.bin -> *_wr2.bin)
python3 repair_tables.py

# Prepend low mu_q = [100, 125, 150, 175, 200, 220] MeV (*_wr2.bin -> *_wr3.bin)
python3 prepend_low_muq.py
```
End-to-end verification of this regeneration chain against all three packaged `*_wr3.bin` tables reproduces `LSEQuarkEOS.PQ_u` to `0.0` (exact bit-for-bit match on `rg_min H=0`), `max |ΔP_Q| = 1.19e-5 MeV/fm^3` (`sharp H/G=1.52`), and `0.014 MeV/fm^3` (`rg_min H/G=1.52`, `< 1.5e-5` relative).

---

## 8. References

1. G. Baym et al., Rep. Prog. Phys. **81**, 056902 (2018), [arXiv:1707.04966](https://arxiv.org/abs/1707.04966).
2. G. Baym et al., Astrophys. J. **885**, 42 (2019), [arXiv:1903.08963](https://arxiv.org/abs/1903.08963).
3. T. Kojo, G. Baym, and T. Hatsuda, Astrophys. J. **934**, 46 (2022), [arXiv:2111.11919](https://arxiv.org/abs/2111.11919); CompOSE `eos/236–239`.
4. H. Togashi et al., Nucl. Phys. A **961**, 78 (2017); CompOSE `eos/106`.
5. Y.-J. Huang et al., Phys. Rev. Lett. **129**, 181101 (2022), [arXiv:2203.04528](https://arxiv.org/abs/2203.04528).
6. H. Gholami, M. Hofmann, and M. Buballa, Phys. Rev. D **111**, 014006 (2025), [arXiv:2408.06704](https://arxiv.org/abs/2408.06704).
7. H. Gholami, M. Hofmann, D. Mroczek, and J. Noronha-Hostler, [arXiv:2512.16720](https://arxiv.org/abs/2512.16720).
8. W. Sun, G. J. Mathews, and A. Kedia, [arXiv:2609.16330](https://arxiv.org/abs/2609.16330).
9. A. Bauswein, T. W. Baumgarte, and H.-T. Janka, Phys. Rev. Lett. **111**, 131101 (2013).
10. J. D. Kaplan et al., Astrophys. J. **790**, 19 (2014), [arXiv:1306.4034](https://arxiv.org/abs/1306.4034).
11. S. Blacker, A. Bauswein, and S. Typel, Phys. Rev. D **108**, 063032 (2023), [arXiv:2304.01971](https://arxiv.org/abs/2304.01971).
12. K. D. Kokkotas and J. Ruoff, Astron. Astrophys. **366**, 565 (2001).
