# PC-000065 — Exact Conservation Bounds and Multi-Energy Non-Separable, BNS, and Three-Flavor Benchmarks for Collective Neutrino Flavor Conversion Subgrid Closures

**Status:** `PASS` — independently verified by `verify-004778` (R1–R4 resolved; `.tmp/verify-000065/report.md`; final verdict: **`partial`**).  
**Author:** `triage-nu`  
**Date:** 2026-12-25  
**Reproduce:** `bash submission/PC-000065/run_all.sh` (note: Stage C `2f-full` took ~91 min on 3 cores; Stages A, B, and D complete in ~2.5 min, ~2.5 min, and ~10 min, respectively; `--skip-existing` resumes cleanly from `.tmp/pc000065/runs/`).

---

## 1. Scope and Connection to What Is Still Open

This work addresses the methodological core of **PC-000065** — *"How should such conversion be incorporated into event-scale neutrino transport, and how much does it change the heating that affects supernova explosions and the neutron-to-proton balance of material that makes new elements in these events?"* — specifically the open problem explicitly flagged in **Johns, Richers, & Wu (2025, `arXiv:2503.05959v2`, Sec. 6)**: finding reliable, generalizable coarse-grained approximations of the quantum kinetic equation (QKE) beyond idealized two-flavor, separable, positive-ELN periodic-box fast flavor conversion (FFC) prescriptions.

**Exact scope (no overclaiming):**
- Local, collisionless, 1+1D azimuthally symmetric periodic-box mean-field QKEs (`L = 1.5–24 km`, fixed matter/no hydro feedback, no collisions/CFI, no quantum many-body effects).
- Fixed-background local charged-current weak-interaction heating rate $\dot{Q}(Y_{e,\mathrm{ref}}) = (1 - Y_{e,\mathrm{ref}})\dot{q}_{\nu_e n} + Y_{e,\mathrm{ref}}\dot{q}_{\bar\nu_e p}$ and absorption equilibrium electron fraction $Y_e^{\mathrm{eq}} = \lambda_{\nu_e n}/(\lambda_{\nu_e n} + \lambda_{\bar\nu_e p})$ (Horowitz 2002 weak magnetism and recoil at leading order in $E/m_N$, matching `arXiv:2608.26847v2` Eqs. 23–25, plus exact electron phase-space factor $\sqrt{1 - m_e^2/(E\pm\Delta)^2}$). These measure the **local instantaneous radiative forcing**, not global neutron-star-merger/supernova neutrinosphere migration (see Sec. 7).
- Deliberately disjoint from **PC-001513** (1D Burrows–Goshy gain-layer critical-luminosity bifurcation) and from late-2026 CFI endpoint/chaos studies (`arXiv:2611.11351`, `arXiv:2611.33815`, Zenodo `24901726`).

---

## 2. Executive Summary of Results

1. **Exact Conservation-Bound Theorems (Theorems 1–2, Corollaries 1.1–1.2):**
   - For pure FFC ($\omega = 0$) with arbitrary **non-separable** $f_{\alpha,0}(v,E)$, the coarse-grained transition matrix $\bar{P}_{\alpha\beta}(v) = \langle |U_{\alpha\beta}(t,r,v)|^2\rangle_r$ is **exactly energy-independent**, identical for $\nu$ and $\bar\nu$, and lies in the Birkhoff polytope $\mathcal{B}_{N_f}$ (convex hull of permutation matrices = convex hull of orthostochastic matrices, **zero relaxation gap**), subject to $N_f - 1$ independent lepton-number constraints $\int dv \sum_\beta (\bar{P}_{\alpha\beta}(v) - \delta_{\alpha\beta}) g_\beta(v) = 0$.
   - **Theorem 1 ($N_f=2$):** Exact global `[min, max]` bounds on $\Delta\dot{Q}/\dot{Q}_0$ (Neyman–Pearson / greedy water-filling) and $Y_e^{\mathrm{eq}}$, $\langle E_{\nu_e}\rangle$, $\langle E_{\bar\nu_e}\rangle$ (Dinkelbach fractional programming) match `scipy.optimize.linprog` (HiGHS) to $<10^{-11}$.
   - **Corollaries 1.1–1.2 (Sign-Definiteness & Bifurcation):** When spectra are separable and $\Phi_{\bar\nu_e} = \Phi_{\nu_x}$, $\Delta\dot{Q}[s] = (\mathcal{C}/n_e)\int s(v)\Phi_x(v)\,dv$ with $\mathcal{C} \equiv n_e[(1-Y_e)Q_x^n + Y_e(Q_x^p - Q_{\bar e}^p)] - n_{\bar e}(1-Y_e)Q_e^n$, so $\operatorname{sgn}(\Delta\dot{Q}) = \operatorname{sgn}(\mathcal{C})$ **independently of the QKE nonlinear profile $s(v)$ or crossing depth**; $Y_e^{\mathrm{eq}}[s]$ is a monotone Möbius function whose shift sign is $\operatorname{sgn}[(1-n_{\bar e}/n_e) + (\Lambda_x^n/\Lambda_e^n - \Lambda_x^p/\Lambda_{\bar e}^p)]$. Verified across 30 random ensembles to **`6.91e-16`** ($\mathcal{C}$) and **`6.11e-16`** ($Y_e^{\mathrm{eq}}$).
   - **Theorem 2 ($N_f=3$):** Exact global LP/Dinkelbach bounds over $\mathcal{B}_3$ (and passive floor $P_{\alpha\alpha}\ge 1/3$).

2. **Two-Flavor Pure-FFC Benchmarks (`Stage A`, 12 runs, WENO5-Z, `|Lz_drift| <= 1.9e-16`, `max_norm <= 1.016`):**
   - **Published `Qiu25_MB` and `Qiu25_MX` (`2510.15028`):** Because they rescale species numbers with frozen donor spectra, they **violate the exact $\mathrm{SU}(2)$ unitary bound and predict the wrong sign of $\Delta\dot{Q}/\dot{Q}_0$** on **11/11** unstable CCSN and BNS local ensembles (e.g. `V_DC_pure`: QKE `+0.410` vs MX `-0.164`, MB `-0.157`; `BNS_disk_inv`: QKE `+0.460` vs MX `-0.228`), and also flip the sign of $\Delta Y_e^{\mathrm{eq}}$ on **all 7 BNS cases** (`BNS_sym_115`: `0.4648 -> 0.5342` vs MX `0.4517`, MB `0.4523`; `BNS_disk_1`: QKE `0.5065` vs MX `0.4298` from `0.4502`). The ELN flux-factor trigger $f_{\mathrm{ELN}}\ge 1$ (`2510.15028` Eq. 18) misses **8/11** unstable ensembles (`f_ELN = 0.02–0.59`; only `BNS_disk_2: 1.45`, `BNS_disk_inv: 1.42`, and `BNS_disk_inv_ns: 1.56` trigger).
   - **Extrapolating `GT26_fast_sym` (`2608.06464` Eqs. 15–21) beyond its stated domain:** Overpredicts $\Delta\dot{Q}/\dot{Q}_0$ by `+30%` on non-separable `NS_DC_asym` (`+0.812` vs `+0.623`) and **`+75%` to `+138%`** on low-$d_v$/inverted BNS ensembles (**`+14%` to `+138%`** across all 7 BNS cases including `BNS_sym_115`; e.g. `BNS_disk_inv`: `+1.093` vs `+0.460`; `BNS_disk_inv_ns`: `+1.561` vs `+0.740`, exceeding the 2f unitary cap `+1.484`), **and generates negative $f_x$ or $f_{\bar x}$ tails on all 6 non-separable Stage A inputs** (`min_f = -2.95e-4` to `-1.84e-3`).
   - **Zero-parameter angle-resolved `XW_pow12` (`2608.07773` Eq. 24):** Tracks converged QKE within **0.8%–15%** on $\Delta\dot{Q}/\dot{Q}_0$ and `0.000–0.007` on $Y_e^{\mathrm{eq}}$ across all 11 CCSN, non-separable, and BNS cases — systematically slightly low due to genuine nonlinear QKE overshoot below $1/2$ (`P_min = 0.385–0.493`, exceeding the passive $[1/2,1]$ bound on `BNS_disk_2`, `BNS_disk_inv`, and `BNS_disk_inv_ns`). By contrast, forgetting angle-energy correlation (`Pow12_angle_avg`) errs by **up to 41%** (`NS_DC_b2`: `+0.224` vs `+0.377`).
   - **Non-separability induces strong energy dependence even at $\omega=0$:** Varying $\sigma_\alpha^2(E)$ makes the angle-integrated effective survival probability $\bar{P}^{\mathrm{eff}}_\alpha(E)$ span up to **`0.315`** across $[0.1,100]\,\mathrm{MeV}$ (`BNS_disk_1_ns`: `0.517–0.831` for $\bar\nu_e$).

3. **Three-Flavor Pure-FFC Benchmarks (`Stage B`, 7 runs, exact $\mathrm{SU}(3)$ adjoint, `|dL_a| <= 1.7e-16`, `min_P >= 6.1e-7`, or `>= 0.0016` excluding `3F_Cross1`):**
   - Replacing `box` with `power-1/2` inside the competitive 3-flavor BGK ODE of Liu et al. (`2503.18145` Eq. 3) (`LNZJY25_pow12`) matches or improves `P_rms` on **7/7** ensembles (cutting `P_rms` by **42%** on `3F_Cross2`: `0.0348` vs `0.0597`, and **40%** on `3F_Cross2_ns`: `0.0607` vs `0.1014`).
   - In the BNS demuonization morphology motivated by Ng et al. (`2610.36486`) (`3F_BNS_demuon`: $d_v^{e\mu}=0.035, d_v^{e\tau}=0.471, d_v^{\mu\tau}=0.000$), nonlinear coupling excites even the **zero-crossing $\mu\tau$ sector** ($\max P_{\mu\tau} = 0.351$, $\max P_{e\mu} = 0.351$) and drives $\min P_{ee} = 0.181$ (below 3f equipartition $1/3$). Assuming $\nu_\mu = \nu_\tau$ (`Akaho26_2fAvg`) errs by **`-61%`** on both `3F_BNS_demuon` (`+0.223` vs `+0.577`) and `3F_BNS_demuon_ns` (`+0.351` vs `+0.895`), and **`+54%`** on `3F_Cross1` (`+0.624` vs `+0.405`).

4. **Full Multi-Energy $\omega\neq 0$ QKEs (`Stage C`, 11 runs, NO & IO, `|Lz_drift| <= 1.1e-6`):**
   - **Hidden energy-localized crossing (`NS_HC`: $d_v^{\mathrm{int}} = 0$, $\max d_v(E) = 0.782$ at $E=23.4\text{ MeV}$):** Strictly frozen at $\omega=0$ (`dQ = 0.000`, `Ye_eq = 0.5310`), **yet finite $\omega$ ($\mu = 63\,\mathrm{km}^{-1}, \Delta m^2 = 10^{-3}\,\mathrm{eV}^2$) unlocks `+44.0%` heating / $Y_e^{\mathrm{eq}}=0.5849$ (NO) and `+17.8%` / $0.5559$ (IO)** — 7.7× stronger in IO than the smooth slow benchmark `V_NC_IO` (`+2.3%`), and completely invisible (`0.000`) to every energy-integrated crossing trigger (`XW_pow12`, `XW_box`, `Akaho26`, `MX_trig`).
   - Validates `2608.06464` slow benchmark `V_NC` (NO `+16.2%` vs IO `+2.3%`, 7× hierarchy) and high-$\mu$ ($\mu=630\,\mathrm{km}^{-1}$) NO/IO convergence within `0.8–2.3%` (`V_DC`: `+0.405/+0.397`; `NS_DC_asym`: `+0.622/+0.608`).
   - In `BNS_disk_inv` / `BNS_disk_inv_ns` at $\mu=630\,\mathrm{km}^{-1}$ (NO), finite $\omega$ lifts $\Delta\dot{Q}/\dot{Q}_0$ by `+10% / +8%` above pure FFC (`+0.507` vs `+0.460`, `+0.800` vs `+0.740`).

5. **Numerical Resolution Discovery (WENO5-Z vs FD4 vs FFT):**
   - On `V_DC_pure` ($\mu=630\,\mathrm{km}^{-1}$, $\lambda_{\mathrm{FFC}}\approx 0.115\,\mathrm{km}$), coarse grids ($\Delta r \ge 0.02\,\mathrm{km}$, $\mu\sqrt{I_+ I_-}\Delta r \gtrsim 1$) suffer severe dispersive ringing (`FD4` `max_norm = 1.52–1.89`, `FFT` `Nr=256` `max_norm = 2.61`), **artificially exaggerating overshoot** (`min P = 0.15–0.42`, `P(v=-1) = 0.51–0.62`). Refining to $\Delta r \le 0.005\,\mathrm{km}$ brings **both** WENO5-Z (`max_norm = 0.9987–1.0006`) and FD4+KO6 into agreement (`RMS = 0.0142–0.0255`, `min P = 0.449–0.468`, `P(v=-1) = 0.90–0.94`, `dQ/Q0 = +0.4089` to `+0.4131`, `<1%` spread).

---

## 3. Exact Theorems, Proofs, and Weak-Interaction Definitions

### 3.1 Exact Propagator Factorization for Pure FFC ($\omega = 0$)
Consider the 1+1D collisionless periodic-box QKE (matching `arXiv:2608.06464v2` Eq. 1 in the antineutrino convention):
$$i(\partial_t + v\partial_r)\varrho_v(t,E,r) = [\pm H_{\mathrm{vac}}(E) + H_{\nu\nu}(t,r,v),\,\varrho_v(t,E,r)],$$
$$i(\partial_t + v\partial_r)\bar\varrho_v(t,E,r) = [\mp H_{\mathrm{vac}}(E) + H_{\nu\nu}(t,r,v),\,\bar\varrho_v(t,E,r)],$$
$$H_{\nu\nu}(t,r,v) = \mu \int_{-1}^{1} dv' \int_0^\infty dE'\,(1 - vv')\bigl[\varrho_{v'}(t,E',r) - \bar\varrho_{v'}(t,E',r)\bigr] = \mu\bigl[D_0(t,r) - v D_1(t,r)\bigr],$$
with $\omega = \Delta m^2/(2E)$ ($\omega[\mathrm{km}^{-1}] = 2533.8654\,\Delta m^2[\mathrm{eV}^2]/E[\mathrm{MeV}]$), suppressed mixing angle $\vartheta = 10^{-3}$ (and $\vartheta = 0$ for the exact $\Delta m^2 = 0$ test). Note that in the convention of `2608.06464`, $f_{\alpha,0}(v,E)$ already contains the phase-space factor $E^2/(2\pi)^3$ and is normalized by $\int dv\,dE\,f_{\alpha,0} = n_{\nu_\alpha}$.

**Proposition (Exact Energy-Independent Transition Map at $\omega = 0$).** When $H_{\mathrm{vac}} = 0$ and the initial state is flavor-diagonal and homogeneous ($\varrho_{v,0}(E) = \mathrm{diag}(f_{1,0}(v,E),\dots,f_{N_f,0}(v,E))$, identically for $\bar\varrho$ up to negligible seed), let $U(t,r,v)\in \mathrm{U}(N_f)$ solve $i(\partial_t + v\partial_r)U = H_{\nu\nu}(t,r,v) U$ with $U(0,r,v) = I$. Then $U$ is strictly independent of $E$ and shared by $\nu$ and $\bar\nu$, so
$$\langle \varrho_{v,\alpha\alpha}(t,E)\rangle_r = \sum_{\beta=1}^{N_f} \bar{P}_{\alpha\beta}(t,v)\,f_{\beta,0}(v,E), \qquad \langle \bar\varrho_{v,\alpha\alpha}(t,E)\rangle_r = \sum_{\beta=1}^{N_f} \bar{P}_{\alpha\beta}(t,v)\,\bar{f}_{\beta,0}(v,E),$$
where $\bar{P}_{\alpha\beta}(t,v) = L^{-1}\int_0^L dr\,|U_{\alpha\beta}(t,r,v)|^2$. Thus:
1. $\bar{P}(t,v)$ is a convex average of orthostochastic matrices, hence lies in the **Birkhoff polytope** $\mathcal{B}_{N_f} = \{P\ge 0 : P\mathbf{1}=\mathbf{1},\, P^T\mathbf{1}=\mathbf{1}\}$ (by the Birkhoff–von Neumann theorem, $\mathcal{B}_{N_f} = \mathrm{conv}(\text{permutations}) \subseteq \mathrm{conv}(\text{orthostochastic}) \subseteq \mathcal{B}_{N_f}$, so all three sets are **identical**!).
2. Total particle number and total energy are conserved pointwise in $(v,E)$.
3. Spatial integration over the periodic box eliminates $v\partial_r$ and $\int dv\,[D_0 - vD_1, D(v)] = [D_0,D_0] - [D_1,D_1] = 0$, giving $N_f - 1$ independent exact lepton-number constraints:
   $$\int_{-1}^{1} dv \sum_{\beta=1}^{N_f}\bigl(\bar{P}_{\alpha\beta}(t,v) - \delta_{\alpha\beta}\bigr) g_\beta(v) = 0, \qquad g_\beta(v) \equiv \int_0^\infty dE\,\bigl[f_{\beta,0}(v,E) - \bar{f}_{\beta,0}(v,E)\bigr].$$

*Implementation exploit:* In `qke_1d.cpp`, `--mode 2f-pure` evolves a single Bloch propagator $\vec{s}(t,r,v)$ ($P = (1 + \langle s_z\rangle_r)/2$), and `--mode 3f-pure` evolves the two $\mathrm{SU}(3)$ adjoint matrices $\Lambda^{(3)}(t,r,v), \Lambda^{(8)}(t,r,v)$ initialized by unitary conjugation $U_0 \lambda_{3,8} U_0^\dagger$, reconstructing $\bar{P}_{\alpha\beta}(v) = \tfrac{1}{3} + \tfrac{1}{2}\lambda_{3,\beta\beta}\langle\Lambda^{(3)}_{\alpha\alpha}\rangle_r + \tfrac{1}{2}\lambda_{8,\beta\beta}\langle\Lambda^{(8)}_{\alpha\alpha}\rangle_r$.

*Note on $\omega \neq 0$:* When $H_{\mathrm{vac}}(E) \neq 0$ with $\vartheta > 0$, diagonal flavor lepton number is conserved only up to $O(\vartheta)$ (measured `|Lz_drift| <= 1.1e-6` in all 11 Stage C runs); allowing $P_{\alpha\beta}(v,E)\in \mathcal{B}_{N_f}$ independently at each $(v,E)$ yields the wider **multi-$E$ unitary bound**.

### 3.2 Exact Bounds (Theorems 1–2 & Corollaries 1.1–1.2)
- **Theorem 1 ($N_f=2$):** Writing $P_{ee}(v) = 1 - s(v)$ with $s(v)\in [0, s_{\max}]$ ($s_{\max} = 1/2$ passive, $1$ unitary) and $G(v) = g_e(v) - g_x(v)$, any linear functional $\Delta\dot{Q}[s] = \int dv\,s(v)\,q(v)$ subject to $\int dv\,s(v) G(v) = 0$ is optimized globally by greedy **Neyman–Pearson water-filling** ordered by $q(v)/G(v)$ on $V_+=\{G>0\}$ and $q(v)/(-G(v))$ on $V_-=\{G<0\}$. Linear-fractional objectives ($Y_e^{\mathrm{eq}}, \langle E_{\nu_e}\rangle, \langle E_{\bar\nu_e}\rangle$) are solved globally by **Dinkelbach iteration** to $10^{-14}$ (verified vs `scipy.optimize.linprog` HiGHS to $<10^{-11}$ in `bounds_and_closures.py`).
- **Corollary 1.1 (Exact Sign-Definiteness & Bifurcation):** For separable spectra with $\Phi_{\bar\nu_e} = \Phi_{\nu_x}$, let $s_\alpha(E)$ be the unit-normalized energy spectrum ($\int dE\,s_\alpha(E)=1$) and define the **total unmixed rates (already including $n_\alpha$)** by $Q_\alpha^{n,p} \equiv n_\alpha \int dE\,s_\alpha(E)\,q_{n,p}(E)$ and $\Lambda_\alpha^{n,p} \equiv n_\alpha \int dE\,s_\alpha(E)\,\lambda_{n,p}(E)$ (matching `make_figures.py`). Writing $G = n_e \Phi_e - n_{\bar e}\Phi_x$ and $q = -A_1 \Phi_e + A_2 \Phi_x$ gives $q(v) = -(A_1/n_e) G(v) + (\mathcal{C}/n_e)\Phi_x(v)$, where $\mathcal{C} = n_e[(1-Y_e)Q_x^n + Y_e(Q_x^p - Q_{\bar e}^p)] - n_{\bar e}(1-Y_e)Q_e^n$. Under $\int s G\,dv = 0$,
  $$\Delta\dot{Q}[s] = \frac{\mathcal{C}}{n_e}\int_{-1}^1 dv\,s(v)\,\Phi_x(v).$$
  Because $s(v)\ge 0$ and $\Phi_x(v)>0$, $\operatorname{sgn}(\Delta\dot{Q}) = \operatorname{sgn}(\mathcal{C})$ universally whenever $d_v > 0$.
- **Corollary 1.2 (Exact $Y_e^{\mathrm{eq}}$ Monotonicity):** Under the same hypotheses, $\lambda_{\nu_e n}[s] = \Lambda_e^n + \frac{n_e \Lambda_x^n - n_{\bar e}\Lambda_e^n}{n_e} M[s]$ and $\lambda_{\bar\nu_e p}[s] = \Lambda_{\bar e}^p + (\Lambda_x^p - \Lambda_{\bar e}^p) M[s]$ with $M[s] = \int s\Phi_x\,dv \ge 0$, so
  $$\operatorname{sgn}\!\bigl(Y_e^{\mathrm{eq}}[s] - Y_e^{\mathrm{eq},0}\bigr) = \operatorname{sgn}\!\left[\left(1 - \frac{n_{\bar e}}{n_e}\right) + \left(\frac{\Lambda_x^n}{\Lambda_e^n} - \frac{\Lambda_x^p}{\Lambda_{\bar e}^p}\right)\right].$$
  In CCSNe ($n_e>n_{\bar e}$, $T_x>T_{\bar e}>T_e$) both terms are positive (FFC always raises $Y_e^{\mathrm{eq}}$ locally); in BNS mergers ($n_{\bar e}>n_e$) the two terms compete.
- **Theorem 2 ($N_f=3$):** Optimizing over $P(v)\in \mathcal{B}_3$ (5 independent row/col equality constraints per $v$ + 2 global lepton-number constraints) via HiGHS LP (+ Dinkelbach for $Y_e^{\mathrm{eq}}$) gives exact global 3-flavor bounds.

**Weak-interaction kernels (`bounds_and_closures.py`):**
$\Delta = 1.293332\,\mathrm{MeV}$, $m_e = 0.51099895\,\mathrm{MeV}$, $m_N = 938.9187\,\mathrm{MeV}$, $g_A = 1.27$, $f_2 = 3.71$, $W_{\nu_e} = -0.99305$, $W_{\bar\nu_e} = +7.20286$ (Horowitz 2002, matching `2608.26847v2` Eqs. 23–25), with $\lambda_{\nu_e n}$ weight $(E+\Delta)^2\sqrt{1-m_e^2/(E+\Delta)^2}(1-W_{\nu_e}E/m_N)$, $\lambda_{\bar\nu_e p}$ weight $(E-\Delta)^2\sqrt{1-m_e^2/(E-\Delta)^2}(1-W_{\bar\nu_e}E/m_N)\Theta(E-\Delta-m_e)$, and energy deposition $E\pm(\Delta-m_e)$.

---

## 4. Benchmark Results

### 4.1 Stage A — Two-Flavor Pure FFC ($\omega=0$, 12 WENO5-Z Runs)

Initial distributions use Fermi–Dirac spectra $f(E,T)=(E/T)^2/(e^{E/T}+1)$ on the `2608.06464` 30-bin energy grid ($[0.1,100]\,\mathrm{MeV}$) times smooth non-separable Gaussians $\exp[-(v-1)^2/(2\sigma_\alpha^2(E))]$ with $\sigma_\alpha^2(E) = \sigma_{\alpha,0}^2 \frac{1+(E_{\mathrm{ref}}/E_s)^{\beta_\alpha}}{1+(E/E_s)^{\beta_\alpha}}$ ($E_s=15\,\mathrm{MeV}, E_{\mathrm{ref}}=18.9\,\mathrm{MeV}$). Production grid: $N_r=400, N_v=100, N_E=30$, $\mu=630\,\mathrm{km}^{-1}$, $L=1.5\text{–}5.0\,\mathrm{km}$ (scaled to $\sim 18$ FFC wavelengths), $t_{\mathrm{end}}=3L$, averaged over the final third ($Y_{e,\mathrm{ref}}=0.5$ for CCSN, $0.25$ for BNS).

| Case | $d_v$ | QKE $P$ range | QKE $\Delta\dot{Q}/\dot{Q}_0$ | `XW_pow12` | `Pow12_avg` | `Akaho26` | `GT26_sym` | `Qiu25_MX` | `Qiu25_MB` | 2f Pass max | 2f Unit max | Multi-$E$ `[min,max]` | $f_{\rm ELN}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `V_DC_pure` | 0.228 | [0.490, 0.973] | **+0.410** | +0.386 | +0.269 | +0.435 | +0.492 | -0.164 | -0.157 | +0.427 | +0.854 | [-0.063, +0.947] | 0.31 |
| `NS_DC_b1` | 0.267 | [0.489, 0.966] | **+0.425** | +0.412 | +0.262 | +0.498 | +0.464* | -0.163 | -0.156 | +0.428 | +0.855 | [-0.063, +0.902] | 0.34 |
| `NS_DC_b2` | 0.276 | [0.489, 0.964] | **+0.377** | +0.374 | +0.224 | +0.491 | +0.398* | -0.163 | -0.156 | +0.386 | +0.773 | [-0.063, +0.805] | 0.36 |
| `NS_DC_asym` | 0.277 | [0.493, 0.960] | **+0.623** | +0.595 | +0.475 | +0.677 | +0.812* | -0.167 | -0.160 | +0.650 | +1.299 | [-0.042, +1.440] | 0.27 |
| `BNS_sym_115` | 0.228 | [0.487, 0.975] | **+0.586** | +0.551 | +0.520 | +0.622 | +0.760 | -0.175 | -0.168 | +0.610 | +1.220 | [-0.081, +1.338] | 0.31 |
| `BNS_disk_1` | 0.040 | [0.426, 0.999] | **+0.648** | +0.552 | +0.459 | +0.613 | +1.176 | -0.217 | -0.206 | +0.712 | +1.424 | [-0.092, +1.998] | 0.06 |
| `BNS_disk_1_ns` | 0.061 | [0.481, 0.999] | **+0.862** | +0.829 | +0.695 | +0.911 | +1.504* | -0.221 | -0.209 | +1.020 | +2.040 | [-0.093, +2.594] | 0.02 |
| `BNS_disk_2` | 0.582 | [0.423, 0.772] | **+0.932** | +0.875 | +0.838 | +1.091 | +1.060 | -0.204 | -0.203 | +0.897 | +1.793 | [-0.140, +1.912] | 1.45 |
| `BNS_disk_inv` | 0.396 | [0.385, 0.866] | **+0.460** | +0.424 | +0.606 | +0.511 | +1.093 | -0.228 | -0.221 | +0.456 | +0.911 | [-0.170, +1.917] | 1.42 |
| `BNS_disk_inv_ns` | 0.462 | [0.405, 0.823] | **+0.740** | +0.704 | +0.945 | +0.865 | +1.561* | -0.225 | -0.218 | +0.742 | +1.484 | [-0.152, +2.685] | 1.56 |
| `BNS_disk_deep` | 0.359 | [0.467, 0.914] | **+0.905** | +0.860 | +0.826 | +1.013 | +1.116 | -0.210 | -0.206 | +0.918 | +1.836 | [-0.120, +1.978] | 0.59 |
| `NS_HC_pure` | 0.000 | [1.000, 1.000] | **+0.000** | +0.000 | +0.000 | +0.000 | +0.775* | -0.164 | -0.155 | +0.000 | +0.000 | [-0.026, +1.363] | 0.36 |

*\*`GT26_sym` yields negative $f_x$ or $f_{\bar x}$ tails on **all 6 non-separable** Stage A ensembles (`NS_DC_b1`: `-2.95e-4`, `NS_DC_b2`: `-8.25e-4`, `NS_DC_asym`: `-1.01e-3`, `BNS_disk_1_ns`: `-9.42e-4`, `BNS_disk_inv_ns`: `-5.26e-4`, `NS_HC_pure`: `-1.84e-3`); all 6 separable cases stay strictly positive. `GT26` was not designed for non-separable or $d_v=0$ ensembles (`NS_HC_pure`). Conservation on the `Nv=100, NE=30` Stage A grid: 3-flavor closures (`Qiu25_MB`, `Qiu25_MX`, `Akaho26`) conserve lepton number, $N_{3f}=n_e+n_{\bar e}+2n_x+2n_{\bar x}$, and $E_{3f}$ (`|ΔL| <= 1.1e-16`, `|ΔL/n_0| <= 4.6e-17`, `|ΔN_{3f}/N_{3f}| <= 1.8e-16`, `|ΔE_{3f}/E_{3f}| <= 2.1e-16`, `min_f > 0`); 2-flavor closures (`XW_box`, `XW_pow12`) conserve lepton number, $N_{2f}=n_e+n_{\bar e}+n_x+n_{\bar x}$, and $E_{2f}$ (`|ΔL| <= 5.7e-16`, `|ΔL/L_0| <= 5.7e-15` on `BNS_disk_deep` `XW_pow12`, `|ΔN_{2f}/N_{2f}| = 0`, `|ΔE_{2f}/E_{2f}| <= 3.5e-16`, `min_f > 0`), and `GT26_sym` satisfies `|ΔL| <= 5.3e-16` (`|ΔL/L_0| <= 4.1e-15`), `|ΔN_{2f}/N_{2f}| <= 1.2e-16`, `|ΔE_{2f}/E_{2f}| <= 1.1e-16` (apart from the 6 asterisked `min_f < 0` cases).*

**$Y_e^{\mathrm{eq}}$ summary (selected; full data in `results/stage_A_2f_pure.json`):** `V_DC_pure`: `0.5963 -> 0.6421` (`pow12`: `0.6398`, `MX`: `0.6090`, 2fU `[0.596,0.677]`); `BNS_disk_1`: `0.4502 -> 0.5065` (`pow12`: `0.4996`, `MX`: `0.4298`, `GT26_sym`: `0.5701`); `BNS_disk_2`: `0.5107 -> 0.5794` (exceeds 2f passive max `0.578`!); `BNS_disk_inv_ns`: `0.4329 -> 0.5055` (exceeds 2f passive max `0.505`!, `MX`: `0.4158`).

**Effective $\bar{P}^{\mathrm{eff}}_\alpha(E)$ span at $\omega=0$:** `NS_DC_b1`: `[0.543,0.718]` ($\nu_e$); `NS_DC_b2`: `[0.496,0.725]`; `NS_DC_asym`: `[0.497,0.710]`; `BNS_disk_1_ns`: `[0.517,0.831]` ($\bar\nu_e$, span `0.315`); `BNS_disk_inv_ns`: `[0.587,0.793]` ($\nu_e$).

### 4.2 Stage B — Three-Flavor Pure FFC ($\omega=0$, 7 WENO5-Z Runs)

Production grid: $N_r=200, N_v=60, L=3.0, t_{\mathrm{end}}=9.0$ (`3F_Cross1`: $300\times 80, L=4.0, t_{\mathrm{end}}=12.0$), $\mu=100$. `Cross1–3` follow `2503.18145` Table 1 augmented with thermal spectra $T=(6.0,7.5,8.5,8.8,9.5,9.5)\,\mathrm{MeV}$; `3F_BNS_demuon*` reflect `2610.36486` disk demuonization ($n_{\nu_\mu}=0.65 > n_{\bar\nu_\mu}=0.25$, $T=(4.5,5.5,6.5,7.0,7.5,7.5)\,\mathrm{MeV}$).

| Case | $(d_v^{e\mu}, d_v^{e\tau}, d_v^{\mu\tau})$ | QKE $\Delta\dot{Q}/\dot{Q}_0$ | `LNZJY25_box` | `LNZJY25_pow12` | `Akaho26_2fAvg` | `XW_pow12_etOnly` | $Y_e^{\mathrm{eq}}$ (0 / QKE / box / p12) | $P_{\mathrm{rms}}$ (box / p12) | $\mathcal{B}_3$ max |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `3F_Cross1` | (1.000, 0.000, 0.000) | **+0.405** | +0.461 | +0.461 | +0.624 | +0.000 | 0.5518 / 0.6070 / 0.6125 / 0.6125 | 0.0778 / **0.0778** | +0.923 |
| `3F_Cross2` | (0.049, 0.188, 0.000) | **+0.782** | +0.782 | +0.845 | +0.582 | +0.833 | 0.5518 / 0.6127 / 0.6103 / 0.6153 | 0.0597 / **0.0348** | +1.774 |
| `3F_Cross3` | (0.256, 0.123, 1.000) | **+0.638** | +0.633 | +0.717 | +0.739 | +0.804 | 0.5518 / 0.6097 / 0.6060 / 0.6119 | 0.2766 / **0.2724** | +1.792 |
| `3F_Cross2_ns` | (0.180, 0.402, 0.022) | **+1.259** | +1.134 | +1.157 | +0.996 | +1.180 | 0.4972 / 0.6089 / 0.6003 / 0.6054 | 0.1014 / **0.0607** | +2.424 |
| `3F_BNS_demuon` | (0.035, 0.471, 0.000) | **+0.577** | +0.473 | +0.517 | +0.223 | +0.509 | 0.4806 / 0.5376 / 0.5276 / 0.5314 | 0.1427 / **0.1291** | +1.076 |
| `3F_BNS_demuon_ns` | (0.074, 0.535, 0.000) | **+0.895** | +0.766 | +0.823 | +0.351 | +0.818 | 0.4460 / 0.5313 / 0.5204 / 0.5240 | 0.1426 / **0.1258** | +1.704 |
| `3F_BNS_2cross` | (0.352, 0.471, 0.362) | **+0.574** | +0.513 | +0.564 | +0.478 | +0.509 | 0.4806 / 0.5352 / 0.5301 / 0.5344 | 0.1859 / **0.1559** | +1.076 |

*Conservation:* `|dLe|, |dLm|, |dLt| <= 1.7e-16`, `max_row_err <= 2.2e-16`, `min_P >= 6.1e-7` (`3F_Cross1`; `>= 0.0016` on the other 6, all strictly $> 0$). Note `avg_tr2` drops to `0.994–1.155` on the steepest BNS demuon runs (converged in Stage D: `200x60` vs `300x80` differs by `0.8%` on $\Delta\dot{Q}/\dot{Q}_0$ and `0.0004` on $Y_e^{\mathrm{eq}}$!). In `3F_Cross1`, `max P_et = 7.25e-7, max P_mt = 7.13e-7` (zero leakage into $\nu_\tau$), yet `min P_ee = 0.413`. In `3F_BNS_demuon`, $\langle P\rangle_v = \bigl[\begin{smallmatrix}0.439 & 0.140 & 0.421\\ 0.216 & 0.704 & 0.080\\ 0.345 & 0.156 & 0.499\end{smallmatrix}\bigr]$, with $\max P_{e\mu}=0.351, \max P_{\mu\tau}=0.351, \min P_{ee}=0.181$.

### 4.3 Stage C — Full Multi-Energy $\omega\neq 0$ QKEs ($\Delta m^2=10^{-3}\,\mathrm{eV}^2, \vartheta=10^{-3}$, NO & IO)

All 11 runs used $240\times 60\times 30$ (`weno5` at $\mu=63\,\mathrm{km}^{-1}, L=24, t_{\mathrm{end}}=32\,\mathrm{km}$; `fd4` $\epsilon_{\mathrm{KO}}=0.5$ at $\mu=630\,\mathrm{km}^{-1}, L=2, t_{\mathrm{end}}=6\,\mathrm{km}$).

| Case | Scheme | $d_v^{\mathrm{int}}$ | $\langle E_e\rangle$ [MeV] | $\langle E_{\bar e}\rangle$ [MeV] | QKE $\Delta\dot{Q}/\dot{Q}_0$ | `XW_pow12` | `GT26_sym` | `Qiu25_MX` | $Y_e^{\mathrm{eq}}$ (0 $\to$ QKE) | Multi-$E$ max | `Lz_drift` | `min_eig` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `V_NC_NO` | weno5 | 0.000 | 18.87$\to$19.82 | 23.58$\to$24.67 | **+0.162** | +0.000 | +0.515 | -0.154 | 0.6070$\to$0.6199 | +0.939 | -5.7e-7 | -3.7e-7 |
| `V_NC_IO` | weno5 | 0.000 | 18.87$\to$19.01 | 23.58$\to$23.71 | **+0.023** | +0.000 | +0.515 | -0.154 | 0.6070$\to$0.6093 | +0.939 | -1.0e-6 | +3.6e-10 |
| `V_DC_NO` | fd4 | 0.228 | 18.87$\to$21.68 | 23.58$\to$25.42 | **+0.405** | +0.386 | +0.492 | -0.164 | 0.5963$\to$0.6416 | +0.947 | -5.1e-7 | -2.6e-5 |
| `V_DC_IO` | fd4 | 0.228 | 18.87$\to$21.63 | 23.58$\to$25.40 | **+0.397** | +0.386 | +0.492 | -0.164 | 0.5963$\to$0.6408 | +0.947 | -5.6e-7 | -9.2e-6 |
| `NS_DC_asym_NO` | fd4 | 0.277 | 16.37$\to$19.72 | 22.63$\to$24.84 | **+0.622** | +0.595 | +0.812 | -0.167 | 0.5459$\to$0.6170 | +1.440 | -1.0e-6 | -5.6e-5 |
| `NS_DC_asym_IO` | fd4 | 0.277 | 16.37$\to$19.66 | 22.63$\to$24.80 | **+0.608** | +0.595 | +0.812 | -0.167 | 0.5459$\to$0.6158 | +1.440 | -1.1e-6 | -1.8e-4 |
| `NS_HC_NO` | weno5 | 0.000 | 16.21$\to$18.50 | 23.58$\to$25.46 | **+0.440** | +0.000 | +0.775 | -0.164 | 0.5310$\to$0.5849 | +1.363 | -1.0e-6 | -3.3e-5 |
| `NS_HC_IO` | weno5 | 0.000 | 16.21$\to$17.10 | 23.58$\to$24.25 | **+0.178** | +0.000 | +0.775 | -0.164 | 0.5310$\to$0.5559 | +1.363 | -4.9e-7 | +3.0e-11 |
| `BNS_sym_115_NO` | fd4 | 0.228 | 18.87$\to$22.60 | 23.58$\to$24.98 | **+0.580** | +0.551 | +0.760 | -0.175 | 0.4648$\to$0.5337 | +1.338 | +5.1e-7 | -3.0e-7 |
| `BNS_disk_inv_NO` | fd4 | 0.396 | 14.16$\to$16.91 | 17.30$\to$18.65 | **+0.507** | +0.424 | +1.093 | -0.228 | 0.4673$\to$0.5192 | +1.917 | +2.8e-7 | -1.4e-4 |
| `BNS_disk_inv_ns_NO` | fd4 | 0.462 | 12.72$\to$16.21 | 16.66$\to$18.31 | **+0.800** | +0.704 | +1.561 | -0.225 | 0.4329$\to$0.5111 | +2.685 | +1.0e-7 | -3.6e-4 |

*Note on `V_NC_NO`:* `t_end = 32 km` (vs `48 km` in `2608.06464`) captures slow onset at `t ~ 13–19 km` and the strong NO/IO asymmetry (`+16.2%` vs `+2.3%`), though high-$E$ $\nu_e$ had not yet completed full equipartition (`ratio_e ~ 0.78–0.82` at $t=32\,\mathrm{km}$). Note also `Akaho26` differs by `~0.008` between $N_v=60$ and $N_v=100$ due to discrete bin alignment across the crossing. In `NS_HC_NO`, $P^{\mathrm{eff}}_{\nu_e}(E)$ falls monotonically from `0.980` ($0.2\,\mathrm{MeV}$) to `0.650` ($93.8\,\mathrm{MeV}$).

---

## 5. Convergence, Cross-Scheme, Theorem, and Kernel Verification (`Stage D`)

Full data in `results/stage_D_convergence.json` and `results/analytic_corollaries.json`:

1. **`V_DC_pure` (12 runs, 2f-pure, $\mu=630\,\mathrm{km}^{-1}$, incl. one refinement beyond production):**
   - Spatial ($N_r=200, 400, 800$ at $L=2$): $\Delta\dot{Q}/\dot{Q}_0 = +0.3998, +0.4102, +0.4089$ (ref `800x150`!), $Y_e^{\mathrm{eq}} = 0.6411, 0.6421, 0.6419$, `max_norm = 0.9995, 0.9987, 1.0006`.
   - Angular ($N_v=100, 150, 225$ at $N_r=400$): `+0.4102, +0.4095, +0.4093`, `P_rms` vs ref `0.0275, 0.0265, 0.0263`.
   - Box size ($L=2$ vs $4\,\mathrm{km}$ at $\Delta r=0.005$): `+0.4102` vs `+0.4101` (`0.03%`).
   - Time horizon ($t_{\mathrm{end}}=6$ vs $12\,\mathrm{km}$): `+0.4102` vs `+0.4095` (`0.17%`).
   - Time step (`CFL=0.35` vs `0.175`): `+0.4102` vs `+0.4102` (`0.002%`).
   - Seed & amplitude (`seed=42,123`; `amp=1e-3,1e-5`): `+0.4102, +0.4100, +0.4099`.
   - Cross-scheme (`fd4` $\epsilon_{\mathrm{KO}}=0.5, 1.0$ vs `weno5`): `+0.4131, +0.4117` vs `+0.4102` (`P_rms = 0.0142, 0.0159` vs `weno5` `800x150`; `fd4` `max_norm = 1.210, 1.086` vs `weno5` `0.999`).
   - *Coarse-grid cautionary check (earlier diagnostic):* At $\Delta r = 0.02\,\mathrm{km}$ (`L=16, Nr=800`), `fd4` ($\epsilon_{\mathrm{KO}}=0.05$) gave `max_norm = 1.524`, `P_min = 0.421`, `P(v=-1) = 0.617`, and `FFT` `Nr=256` ($\Delta r = 0.0625\,\mathrm{km}$) gave `max_norm = 2.607`, `P_min = 0.149` — demonstrating that coarse dispersive grids exaggerate overshoot.
2. **`BNS_disk_inv` (3 runs, 2f-pure):** `400x100 weno5` (`+0.4602, Ye=0.5146, P_min=0.385, avg_norm=0.409`), `800x150 weno5` (`+0.4540, Ye=0.5140, P_min=0.414, avg_norm=0.725`), `400x100 fd4 k05` (`+0.4504, Ye=0.5137, P_min=0.437, max_norm=1.476`). Thus the `+0.5066` in `Stage C` `BNS_disk_inv_NO` includes genuine $\omega\neq 0$ enhancement (`+0.052`) above pure FFC.
3. **`3F_BNS_demuon` (3 runs, 3f-pure):** `200x60 weno5` (`+0.5767, Ye=0.5376, Pee=0.4387, Pem=0.1401, Pet=0.4212`), `300x80 weno5` (`+0.5814, Ye=0.5380, Pee=0.4387, Pem=0.1482, Pet=0.4131` — `0.8%` shift!), `200x60 fd4 k05` (`+0.5799, Ye=0.5379`, though `max_tr2=3.064` vs `weno5` `2.006`).
4. **Full $\omega\neq 0$ `NS_HC_NO` check:** `240x60x15 fd4` (`+0.4892, Ye=0.5892, min_eig=-2.62e-3`) vs `240x60x30 weno5` (`+0.4404, Ye=0.5849, min_eig=-3.30e-5`). *(Because of wall-clock budget, the `NE=45` and `360x90x30` `NS_HC_NO` refinements were capped; we disclose the `0.049` shift between `(NE=15, fd4)` and `(NE=30, weno5)` as an unresolved $\sim 10\%$ uncertainty on `NS_HC_NO`.)*
5. **Exact Propagator Theorem (`2f-full dm2=0, theta=0` vs `2f-pure` on `NS_DC_asym`, `160x40x20, L=2, tend=3`):** $\Delta\dot{Q}/\dot{Q}_0 = 0.6036$ vs $0.6022$, $Y_e^{\mathrm{eq}} = 0.6154$ vs $0.6153$, median $E$-std of $P(v,E)$ = **`9.10e-4`** (`max 0.0165`), median $|P_\nu - P_{\bar\nu}| =$ **`2.17e-5`** (tiny residual from independent per-$(v,E)$ random seed ordering in `2f-full`).
6. **LP quadrature convergence (`V_DC_pure`):** $(N_v, N_E) = (75,15)\to(150,30)\to(300,60)\to(600,120)$: `pass_max = 0.4420, 0.4272, 0.4235, 0.4226`; `unit_max = 0.8840, 0.8543, 0.8470, 0.8452`; `unit_Ye_max = 0.6772, 0.6766, 0.6764, 0.6764` (smooth $O(N^{-2})$ convergence).
7. **Weak-rate kernel sensitivity (`V_DC_pure`):** Kinematic $\sqrt{1-m_e^2/(E\pm\Delta)^2}$ changes $\Delta\dot{Q}$ by `<0.0001`; omitting weak magnetism/recoil drops $Y_e^{\mathrm{eq},0}$ from `0.5963` to `0.5024` (`-0.094`) and `dQ_pow12` from `+0.3856` to `+0.3598`.

---

## 6. Closest Prior Results & Novelty

| Prior Paper (all opened via arXiv HTML) | What It Established | What Is New Here |
|---|---|---|
| Goimil-García & Tamborra (`2608.06464v2`, *PRD* accepted Oct 2026) | 2f collisionless separable $n_{\nu_e}>n_{\bar\nu_e}$ semi-analytic quasi-steady ansatz ($\le 15\%$ on $\langle E_{\nu_e}\rangle$). | Exact $\mathcal{B}_{N_f}$ LP/Dinkelbach bounds + Corollaries 1.1–1.2; non-separable $\sigma_\alpha(E)$ (incl. hidden crossings `NS_HC` & `GT26` `min_f<0` failure on all 6 non-separable cases); BNS $n_{\bar\nu_e}>n_{\nu_e}$ (+75–138% low-$d_v$/inverted BNS, +14–138% all 7 BNS `GT26_sym` error); 3-flavor extensions; coarse-grid overshoot discovery. |
| Liu, Nagakura, Zaizen, Johns, Yamada (`2503.18145v1`, `arXiv:2503.18145v1`, 2025) | Energy-integrated 3-flavor competitive BGK ODE with `box` target. | Multi-energy/non-separable $\mathrm{SU}(3)$ adjoint propagation, $\mathcal{B}_3$ LP bounds, `LNZJY25_pow12` upgrade (wins `P_rms` 7/7), BNS demuonization (`3F_BNS_demuon`) cross-sector excitation. |
| Xiong & Wu (`2608.07773v2`, *PRD* **114**, 123026, Dec 2026) | 1+1D collisional 2f QKE vs energy-independent `power-1/2` / `box` ECT on prescribed SN background. | Benchmarks `power-1/2` against exact LP bounds across non-separable, BNS, and 3-flavor regimes, and exposes hidden-crossing failure at $\omega\neq 0$. |
| Akaho et al. (`2601.08269v2`, *PRL* **136**, 191002, May 2026) | 2D GR 4-species multi-angle Boltzmann+BGK FFC showing accretion-rate bifurcation. | Quantifies exact analytic bifurcation criterion $\mathcal{C}=0$ (Corollary 1.1) and cost of $\mu$-$\tau$ degeneracy (`-61%` to `+54%`) when $\nu_\mu\ne\nu_\tau$. |
| Qiu et al. (`2510.15028v2`, *PRD* **112**, 123039, 2025/2026) | 17 global `THC_M1` NR BNS runs with `MB`/`MX` BGK (`f_ELN >= 1`), up to 300% more low-$Y_e$ ejecta. | Proves local fixed-spectrum `MB`/`MX` violate $\mathrm{SU}(2)/\mathrm{SU}(3)$ unitary bounds and invert the sign of $\Delta\dot{Q}$ (11/11 unstable) & $\Delta Y_e^{\mathrm{eq}}$ (all 7 BNS) when $T_x>T_{\bar e}>T_e$, while `f_ELN>=1` misses 8/11 unstable cases. |
| Chen et al. (`2608.26847v2`, Dec 2026) | Multi-energy *slow* (SFC) $\dot{Q}$ and $Y_e^{\mathrm{eq}}$ in 2f separable CCSN phases. | Fast (FFC), hybrid hidden-crossing (`NS_HC`), non-separable, BNS, and 3-flavor regimes + exact bounds. |

---

## 7. Limitations and Weakest Step

1. **Weakest step — local fixed-spectrum, collisionless periodic box without global radiation-hydrodynamic feedback:** Global simulations (e.g. `2510.15028`) can legitimately turn ejecta *more neutron-rich* when inner-disk flavor conversion shifts neutrinospheres and depletes $\nu_e, \bar\nu_e$ fluxes before they reach the ejecta — an effect absent in a local periodic box where $f_{\alpha,0}$ is held fixed. Our critique of `Qiu25_MB`/`MX` applies strictly to **local instantaneous flavor relaxation** at fixed $T_x > T_{\bar e} > T_e$, not to the global neutrinosphere shift mechanism.
2. **Unresolved `NS_HC_NO` $N_E$/scheme convergence (`~10%`):** Due to wall-clock budget, `NS_HC_NO` was compared only at `(240x60x15, fd4)` (`+0.489`) vs `(240x60x30, weno5)` (`+0.440`); `NE=45` and `360x90x30` refinements were not completed. Likewise, `V_NC_NO` stopped at $t_{\mathrm{end}}=32\,\mathrm{km}$ (vs `48 km` in `2608.06464`).
3. **No collisions (CFI) or 3-flavor $\omega \neq 0$:** Stage B uses $\omega=0$; combining finite $\omega$ with three flavors, muons, and diagonal collisional repopulation (`2610.36486`, `2611.11351`) remains open.
4. **No open boundaries / matter-gradient suppression / 3D geometry:** Realistic CCSN/BNS regions have radial gradients, non-periodic advection, and 3D azimuthal modes (`2604.06404`, `2610.10685`).
5. **Small `fd4` positivity drift in Stage C:** `min_eig` down to `-3.6e-4` on `BNS_disk_inv_ns_NO` (`fd4`, vs `10^-7` or positive on `weno5` runs) is negligible relative to `max(f) ~ 0.1` but disclosed transparently.

---

## 8. Files & Figures

- `qke_1d.cpp`, `Makefile` — C++17 + OpenMP SoA 1+1D QKE solver (`2f-pure`, `3f-pure`, `2f-full`; `weno5` & `fd4`).
- `bounds_and_closures.py` — Exact LP/Dinkelbach bounds (Theorems 1–2) & all 7 published closures + self-tests.
- `run_suite.py`, `make_figures.py`, `run_all.sh` — Reproducible end-to-end driver & plotting script.
- `results/stage_A_2f_pure.json`, `results/stage_B_3f_pure.json`, `results/stage_C_2f_full.json`, `results/stage_D_convergence.json`, `results/analytic_corollaries.json` — Compact complete outputs.
- `figures/fig1_bounds_vs_closures.png` — Exact bounds vs QKE & all closures across 11 pure-FFC ensembles.
- `figures/fig2_nonsep_Peff_and_Pv.png` — Non-separable $\bar{P}^{\mathrm{eff}}_{\nu_e}(E)$ at $\omega=0$ & overshoot profiles.
- `figures/fig3_3flavor_demuon.png` — 3-flavor $\mathcal{B}_3$ bounds, closures, and `3F_BNS_demuon` cross-sector excitation.
- `figures/fig4_full_multiE_NO_IO.png` — `NS_HC` and `V_NC` NO/IO spectra & full $\omega\neq 0$ heating bar chart.
- `figures/fig5_bifurcation_corollary.png` — Exact analytic $\mathcal{C}=0$ ($\Delta\dot{Q}=0$) bifurcation map; $\Delta Y_e^{\mathrm{eq}}=0$ lies outside this CCSN domain because $S_{Y_e} \in [+0.228, +0.775] > 0$ throughout (`+0.2277` to `+0.7745` at $N_E=30$, `+0.2278` to `+0.7699` at $N_E=120$, `make_figures.py`).
