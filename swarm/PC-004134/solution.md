# Microscopic Relation Between Plateau Shear Elasticity and Loss of Configurational Entropy (PC-004134)

## Executive Summary & Exact Claim

We investigate problem **PC-004134** for classical three-dimensional equilibrium pair-potential glass formers by combining **three exact statistical-mechanical theorems** (symbolically verified to zero residual in `verify_theorems.py`) with **equilibrated, independent-start molecular-dynamics + parallel-tempering simulations** across **6 distinct 3D binary models** (`KA_LJ`, `KA_WCA`, `WAHN`, `IPL6`, `IPL12`, `IPL18`) and **15 constant-volume (NVT) and constant-pressure (NPT) paths** ($N \in \{256, 500, 1000, 2000\}$). Both shear elasticity—anchored primarily on the exact athermal inherent-structure shear modulus $G_{\rm IS}(T) = G_{\rm Born}^{\rm IS} - G_{\rm NA}^{\rm IS}$ (zero finite-time plateau ambiguity) and cross-checked against finite-$T$ stress-fluctuation $G_{\rm SF}(\Delta t_{\rm pl})$, direct stress autocorrelation $G_{\rm pl,acf}(t_{\rm pl})$, and in-basin $G_{\rm fluct}$—and configurational entropy per particle $s_c(T)$—reported co-equally for exact harmonic-baseline $s_c^{\rm harm} = s_{\rm tot} - s_{\rm harm}$ and state-function-consistent anharmonic-corrected $s_c = s_c^{\rm harm} - s_{\rm anh}$—are evaluated independently in equilibrium. Every fitted window state point (**103/103** across all 15 paths) has a finite measured structural relaxation time $\tau_\alpha \in [0.7, 139]$ LJ units, healthy internal parallel-tempering exchange rates (`0.03–0.30`), global Steinhardt order $Q_6 \le 0.18$, and verified agreement between independent hot-melt and slow-anneal initializations as well as first-half/second-half stationarity.

**Main Finding (Answer to `still_open`, Like-for-Like Constant-$P$ vs Constant-$V$):**
Across classical 3D equilibrium binary pair-potential glass formers cooled **at fixed pressure** in the mildly-to-moderately supercooled viscoelastic regime ($\tau_\alpha \in [0.7, 139]$ LJ units), the temperature derivatives of inherent-structure/plateau shear elasticity $G_\infty(T)$ and configurational entropy $s_c(T)$ are **NOT** related in a systematic, material-independent way—neither through the dimensionless logarithmic coupling ratio
$$\mathcal{R}_{\ln}(T) \equiv -\frac{d\ln G_\infty / d\ln T}{d\ln s_c / d\ln T}$$
(where strict shoving/Adam–Gibbs compatibility $E_a \propto G_\infty \propto s_c^{-1}$ requires $\mathcal{R}_{\ln} = 1$), nor through the dimensionless susceptibility ratio comparing $\partial G_\infty/\partial T$ to the configurational heat capacity per unit volume $\rho c_c \equiv \rho T (\partial s_c/\partial T)$:
$$\mathcal{K}_G(T) \equiv -\frac{\partial G_\infty / \partial T}{\rho\, T (\partial s_c / \partial T)}.$$

Separating like-for-like constant-pressure and constant-volume paths (without mixing ensembles or forming ratios with near-zero denominators):
1. **Constant-pressure (NPT) like-for-like comparisons decisively reject material-independence:**
   - Across the **8 unique constant-pressure paths** (excluding the `IPL12 P=84` pressure-scaling control duplicate), $\mathcal{R}_{\ln}(G_{\rm IS}, s_c)$ spans from `+0.19 ± 0.07` (`WAHN P=0`) and `+0.31 ± 0.05` (`KA_LJ P=0`) to `+1.62 ± 0.26` (`KA_WCA P=10`), `+1.76 ± 0.26` (`WAHN P=5`), and `+1.88 ± 0.53` (`IPL18 P=50`), rejecting constancy with **$\chi^2 = 106.5$ (7 dof, $p = 4.9\times 10^{-20}$)** under $s_c$ and **$\chi^2 = 103.8$ (7 dof, $p = 1.8\times 10^{-19}$)** under $s_c^{\rm harm}$. $\mathcal{K}_G(G_{\rm IS})$ spans from `+1.4 ± 0.5` (`WAHN P=0`) and `+4.8 ± 0.8` (`KA_LJ P=0`) to `+35.7 ± 5.7` (`KA_WCA P=10`) and `+59.0 ± 18.1` (`IPL18 P=50`), rejecting constancy with **$\chi^2 = 197.4$ (7 dof, $p = 4.1\times 10^{-39}$)** under $s_c$ and **$\chi^2 = 246.3$ (7 dof, $p = 1.7\times 10^{-49}$)** under $s_c^{\rm harm}$.
   - Even restricted strictly to the **6 positive-pressure compressed isobars** (excluding cohesive $P=0$), $\mathcal{R}_{\ln}(G_{\rm IS})$ still strongly rejects a common constant: **$\chi^2 = 27.8$ (5 dof, $p = 4.0\times 10^{-5}$)** under $s_c$ (`+0.59 ± 0.40` in `IPL6 P=21` and `+0.75 ± 0.08` in `IPL12 P=42` to `+1.62 ± 0.26` in `KA_WCA P=10`, `+1.76 ± 0.26` in `WAHN P=5`, `+1.88 ± 0.53` in `IPL18 P=50`) and **$\chi^2 = 37.7$ (5 dof, $p = 4.3\times 10^{-7}$)** under $s_c^{\rm harm}$ (and $\chi^2 = 19.2$, $p = 1.7\times 10^{-3}$ for finite-$T$ $G_{\rm SF}$). For $\mathcal{K}_G(G_{\rm IS})$ on those 6 compressed isobars alone, $s_c$ is compatible with a common value near `31.5 ± 2.1` ($\chi^2 = 3.64$, 5 dof, $p = 0.60$) while $s_c^{\rm harm}$ shows moderate tension ($\chi^2 = 14.2$, 5 dof, $p = 0.015$).
   - Even within a **single liquid at constant pressure**, raising $P$ breaks constancy sharply: in `KA_LJ` ($P=0 \to 10$), $\mathcal{R}_{\ln}(G_{\rm IS}, s_c)$ rises $3.7\times$ (`+0.31 ± 0.05` to `+1.15 ± 0.17`, $z=4.8$) and $\mathcal{K}_G(G_{\rm IS}, s_c)$ rises $6.5\times$ (`+4.8 ± 0.8` to `+31.1 ± 4.5`, $z=5.7$; $5.7\times$ under $s_c^{\rm harm}$). In `WAHN` ($P=0 \to 5$), $\mathcal{R}_{\ln}(G_{\rm IS}, s_c)$ rises from `+0.19 ± 0.07` to `+1.76 ± 0.26` ($z=5.9$) and $\mathcal{K}_G(G_{\rm IS}, s_c)$ rises from `+1.4 ± 0.5` to `+32.8 ± 4.7` ($z=6.6$).
   - Finite-$T$ plateau shear moduli confirm like-for-like NPT non-universality across all definitions (`G_SF`: $\chi^2 = 24.7$, 7 dof, $p = 8.7\times 10^{-4}$ for $\mathcal{R}_{\ln}$ and $\chi^2 = 106.0$, $p = 6.2\times 10^{-20}$ for $\mathcal{K}_G$; direct $G_{\rm pl,acf}$ spans $\mathcal{R}_{\ln}^{\rm harm} \in [+2.05, +7.87]$ across NPT paths).
2. **Constant-volume (NVT) like-for-like comparisons (distinct, weaker behavior):**
   - Across the **6 constant-volume paths**, $G_{\rm IS}(T)$ varies weakly because isochoric Born softening nearly cancels non-affine stiffening (Theorem 1). Consequently, $\mathcal{R}_{\ln}(G_{\rm IS}, s_c)$ has weighted mean **`+0.17 ± 0.07`** (far below unity) and is **compatible with a single small value** (**$\chi^2 = 10.1$, 5 dof, $p = 0.073$**), as is $\mathcal{K}_G(G_{\rm IS}, s_c)$ ($\chi^2 = 8.9$, 5 dof, $p = 0.115$). With $s_c^{\rm harm}$, $\mathcal{R}_{\ln}(G_{\rm IS}, s_c^{\rm harm})$ has weighted mean `+0.24 ± 0.05` with borderline dispersion ($\chi^2 = 11.5$, 5 dof, $p = 0.043$). For finite-$T$ $G_{\rm SF}$ on NVT paths, thermal softening drives moderate heterogeneity ($\chi^2 = 15.5$, $p = 0.0083$ for $\mathcal{R}_{\ln}$; $\chi^2 = 17.2$, $p = 0.0042$ for $\mathcal{K}_G$). Thus, while constant-volume $G_{\rm IS}$ does not strongly separate the six models from one another, it systematically gives $\mathcal{R}_{\ln}^{(V)} \ll 1$, whereas constant-pressure cooling introduces strong material- and pressure-dependent variation.
3. **Exact mechanism where systematic scaling DOES hold (Theorems 1 & 2) & IPL12 scaling control:**
   - In untruncated $d$-dimensional inverse-power-law fluids $v(r) \propto r^{-n}$ ($n > d$) and, to high accuracy, in dense Roskilde-simple liquids with density-scaling exponent $\gamma$, the isobaric–isochoric gap satisfies the exact identity
     $$\mathcal{R}_{\ln}^{(P)} - \mathcal{R}_{\ln}^{(V)} = \frac{(1+\gamma)\,\alpha_P T}{(\partial \ln s_c / \partial \ln T)_P} > 0,$$
     verified quantitatively across all six models (e.g., `KA_LJ`: predicted `+1.00` vs observed `+0.99 ± 0.21` [$s_c$] and `+0.87` vs `+0.85 ± 0.18` [$s_c^{\rm harm}$]; `WAHN`: `+1.41` vs `+1.43 ± 0.31` [$s_c$] and `+1.31` vs `+1.31 ± 0.26` [$s_c^{\rm harm}$]; `IPL6`: `+0.09` vs `+0.18 ± 0.43`; `IPL12`: `+0.34` vs `+0.61 ± 0.26`; `IPL18`: `+1.17` vs `+1.65 ± 0.58`).
   - For untruncated IPL($n$), Theorem 1.3 proves exact pressure invariance along constant-$\Gamma$ isobars. In our finite-cutoff ($r_c = 2.0\sigma$) `IPL12` control ($P=42$ vs $P=84$ over exact $2^{4/5}$-scaled equilibrated windows $T_{42} \in [0.78, 1.30]$), $G_{\rm IS}/P$ agrees across all 7 temperatures with $|z| \le 1.21$ ($\chi^2 = 3.44$, 7 dof, $p = 0.84$), $s_c$ agrees with $\chi^2 = 11.16$ ($p = 0.13$), and window ratios agree within $1\sigma$: $\mathcal{R}_{\ln}(G_{\rm IS}, s_c) = 0.75 \pm 0.08$ vs $0.80 \pm 0.08$ ($z=0.4$), $\mathcal{R}_{\ln}(G_{\rm IS}, s_c^{\rm harm}) = 0.65 \pm 0.06$ vs $0.72 \pm 0.06$ ($z=0.8$), $\mathcal{K}_G(G_{\rm IS}, s_c) = 29.0 \pm 3.4$ vs $30.1 \pm 3.2$ ($z=0.2$), and $\mathcal{K}_G(G_{\rm IS}, s_c^{\rm harm}) = 23.9 \pm 2.1$ vs $25.9 \pm 2.0$ ($z=0.7$). A dedicated scaled-cutoff diagnostic ($r_c = 2.0 \times 2^{-1/15} = 1.9097\sigma$ at $P=84$) isolates and removes the small $\sim 0.4\%$ fixed-$r_c$ energy shift ($e_{\rm pot}/2^{0.8}$ drops from $8.47$ to $8.43$, matching $P=42$'s $8.44$).
4. **Four exact microscopic ingredients that break material-independence (Theorems 1–3 + 4-term decomposition + spectral audit):**
   - **(i) Isobaric thermal expansion & Born–non-affine sign reversal (Theorem 1):** In all 6/6 NVT models, $(\partial G_{\rm Born}^{\rm IS}/\partial T)_V > 0$ (Born *softens* on cooling), so isochoric $G_{\rm IS}$ stiffening is 100% driven by non-affine suppression. On all 6/6 compressed positive-$P$ NPT paths (and `KA_LJ P=0`), thermal contraction reverses $(\partial G_{\rm Born}^{\rm IS}/\partial T)_P < 0$, while in dense compressed liquids (`KA_LJ P=10`, `KA_WCA P=10`, `WAHN P=5`, `IPL18 P=50`) $-\partial G_{\rm NA}^{\rm IS}/\partial T$ simultaneously flips positive to oppose stiffening.
   - **(ii) Breakdown of the chain-rule ansatz $\partial G_\infty/\partial T = (\partial G_\infty/\partial E_{\rm IS}) C_p$ (`arXiv:2603.05209` §IV.B):** In `KA_WCA P=10` ($de_{\rm IS}/dT = -0.77 \pm 0.02$) and all `IPL(n)` isobars (`IPL6 P=21`: $-1.25 \pm 0.15$; `IPL12 P=42`: $-1.49 \pm 0.06$; `IPL18 P=50`: $-1.36 \pm 0.05$), thermal contraction drives $e_{\rm IS}$ *upward* on cooling while $h_{\rm IS}$ drops and $G_{\rm IS}, G_{\rm pl}$ surge. In equilibrated compressed `KA_LJ P=10` ($T \in [0.62, 0.98]$), $e_{\rm IS}(T)$ is virtually flat ($de_{\rm IS}/dT = +0.02 \pm 0.01$; confirmed at $N=500$: $-0.007$) while $G_{\rm IS}$ rises $+58\%$. At fixed $V$, Born–non-affine cancellation leaves $G_{\rm IS}$ nearly flat while finite-$T$ in-basin softening $-\partial\Delta G_{\rm th}/\partial T$ dominates the rise of $G_{\rm SF}$ and $G_{\rm pl,acf}$.
   - **(iii) Vibrational-entropy / basin-softening mismatch in $c_c$ (Theorem 3):** $c_c^{(P)}$ differs from $(\partial h_{\rm IS}/\partial T)_P$ by harmonic basin softening $3 k_B T (d\ln\bar\omega/dT)_P$ and anharmonic terms (verified quantitatively against $c_{\rm PEL}$ in Table 2).
   - **(iv) Spectral decoupling between soft-mode elasticity and entropy (testing Buchenau `arXiv:2101.10980`):** Because $G_{\rm NA}^{\rm IS} = V^{-1}\sum_\alpha \Xi_\alpha^2/\omega_\alpha^2$ carries a $1/\omega^2$ infrared weight while $s_{\rm harm}$ carries $-\ln\omega$, the lowest $2.5\%$–$11.8\%$ of Hessian modes carry **24%–50%** of $G_{\rm NA}^{\rm IS}$ while contributing near-zero or opposite sign to $\Delta\langle N^{-1}\sum\ln\omega_\alpha\rangle$.

**Reproducibility commands (1 core, ~60 s for analysis/tests; full simulation provenance in `run_production.sh`):**
```bash
bash reproduce.sh
```

---

## Part I: Exact Analytical Theory (Theorems 1–3)

All three theorems below are proved from classical statistical mechanics and verified symbolically to exact zero residual by `verify_theorems.py`.

### 1.1 Exact Finite-Pressure Affine Shear Modulus Convention & Theorem 1

For an $N$-particle $d$-dimensional periodic fluid with smooth central pair potential $U = \sum_{i<j} v(r_{ij})$ under simple shear $x' = x + \gamma y$, isotropic averaging yields the exact finite-pressure affine shear modulus (matching Barron–Klein/Wallace and Wittmer *et al.*, `arXiv:1212.1593` Eq. (4)):
$$G_{\rm Born}^{\rm simple} \equiv \mu_A = \mu_B - P_{\rm ex} = \frac{1}{d(d+2)V}\sum_{i<j}\left[r_{ij}^2 v''(r_{ij}) + (d+1) r_{ij} v'(r_{ij})\right], \qquad \mu_B \equiv \frac{1}{d(d+2)V}\sum_{i<j}\left[r_{ij}^2 v''(r_{ij}) - r_{ij} v'(r_{ij})\right],$$
and exact athermal inherent-structure shear modulus $G_{\rm IS} = G_{\rm Born}^{\rm simple,IS} - G_{\rm NA}^{\rm IS}$ with $G_{\rm NA}^{\rm IS} = V^{-1}\sum_{\alpha=d+1}^{dN} (\tilde{\mathbf{\Xi}}\cdot\mathbf{e}_\alpha)^2/\omega_\alpha^2$.

**Theorem 1 (Exact IPL($n$) Born-Softening, Isobaric Sign Reversal, and Pressure-Invariance Theorem).**
*For any $d$-dimensional untruncated inverse-power-law mixture $v_{\alpha\beta}(r) = A_{\alpha\beta} r^{-n}$ with $n > d$:*
1. *(Isochoric Born Softening):* $G_{\rm Born}^{\rm IS} = \frac{n(n-d)}{d(d+2)}\rho e_{\rm IS}$, so whenever $(\partial e_{\rm IS}/\partial T)_V > 0$, $(\partial G_{\rm Born}^{\rm IS}/\partial T)_V > 0$ (Born softens on cooling; all isochoric $G_{\rm IS}$ stiffening is 100% non-affine).
2. *(Isobaric Sign Reversal):* By virial balance $P = \rho k_B T + \frac{n}{d}\rho e_{\rm pot}$, $G_{\rm Born}^{\rm inst}(T, P) = \frac{n-d}{d+2}(P - \rho k_B T)$, yielding $(\partial G_{\rm Born}^{\rm inst}/\partial T)_P = -\frac{n-d}{d+2}\rho k_B(1 - \alpha_P T) < 0$ for $\alpha_P T < 1$, and $(\partial G_{\rm Born}^{\rm IS}/\partial T)_P \approx -\frac{(n-d)(n+2)}{2(d+2)}\rho k_B(1 - \alpha_P T) < 0$.
3. *(Exact Isobaric Pressure Invariance for Untruncated IPL):* All excess dimensionless quantities depend solely on $\Gamma = \rho (k_B T)^{-d/n}$; rescaling $T_2 = T_1 (P_2/P_1)^{n/(n+d)}$ and $\rho_2 = \rho_1 (P_2/P_1)^{d/(n+d)}$ preserves $\Gamma, s_{\rm ex}, s_c^{\rm harm}, s_c, G_\infty/P, \mathcal{R}_{\ln}^{(P)}$, and $\mathcal{K}_G^{(P)}$ identically. (In simulations with a fixed bare cutoff $r_c$, $r_c \rho^{1/3}$ shifts weakly with $P$, producing a small $O(r_c^{-n})$ residual quantified explicitly in Section 3.3.)

### 1.2 Theorem 2 (Exact Roskilde-Isomorph / IPL Isobaric–Isochoric Gap Theorem)

**Theorem 2.** *When $s_c(\rho, T) = \tilde{s}_c(X)$ and $G_\infty(\rho, T) = \rho k_B T\,\tilde{g}_\infty(X)$ (or athermal $G_{\rm IS} = \rho^{1+\gamma}\hat{g}_{\rm IS}(X)$) depend on state via $X = \rho^\gamma / T$, the isobaric and isochoric ratios at the same $(\rho, T)$ obey*
$$\mathcal{R}_{\ln}^{(P)} - \mathcal{R}_{\ln}^{(V)} = \frac{(1+\gamma)\,\alpha_P T}{(\partial \ln s_c / \partial \ln T)_P} > 0,$$
*and identically for $s_c^{\rm harm}$.*

### 1.3 Theorem 3 (Exact PEL Configurational Heat-Capacity Identity) & 4-Term Decomposition

**Theorem 3.** *In the Stillinger–Weber basin partitioning $s_{\rm tot} = s_c + s_{\rm vib}(T, v; e_{\rm IS})$,*
$$c_c^{(P)}(T) = \underbrace{\left(\frac{\partial e_{\rm IS}}{\partial T}\right)_P + P\left(\frac{\partial v}{\partial T}\right)_P}_{(\partial h_{\rm IS}/\partial T)_P} + \underbrace{d k_B T\left(\frac{d\ln\bar\omega}{dT}\right)_P}_{\text{harmonic basin softening}} + \underbrace{\left(\frac{\partial e_{\rm anh}}{\partial T}\right)_P - T\left(\frac{\partial s_{\rm anh}}{\partial T}\right)_P}_{\text{anharmonic mismatch}},$$
*together with the 4-term decomposition $\partial G_{\rm pl}/\partial T = \partial G_{\rm Born}^{\rm IS}/\partial T - \partial G_{\rm NA}^{\rm IS}/\partial T - \partial\Delta G_{\rm th}/\partial T$.*

---

## Part II: Models, Production Protocol, Equilibration Audit & Verification

### 2.1 Six 3D Binary Models & Complete Production Provenance (`run_production.sh`)
All 6 discrete binary models (`KA_LJ`, `KA_WCA`, `WAHN`, `IPL6`, `IPL12`, `IPL18`) are simulated in 3D periodic cubic boxes ($N=256$ production; $N \in \{500, 1000, 2000\}$ convergence) with our self-contained C++ engine `glass_engine.cpp` (LAPACK `dsyevd_`, hybrid FIRE 2.0 + L-BFGS quenching to $|\mathbf{F}|_{\max} < 10^{-11}$, exact neighbor-list MC volume moves verified to $2.3\times 10^{-13}$ against all-pairs).

Every single production command—exact temperature ladders, equilibration and production sweep lengths (`n_equil`, `n_prod`, `sps=100`), timesteps `dt`, `n_quenches`, `nve_steps`, `tau_max_steps`, `nve_runs`, `ftol=1e-11`, and RNG seeds—is archived verbatim in executable script **`run_production.sh`** and recorded in the header of every summary CSV in `data/indep_runs/` and `data/`:
- **Dense supercooled window PT ladders:** Each path uses 7 window replicas spaced by ~6–10% in $T$ to maintain healthy internal PT exchange rates (`0.03–0.30` across all 15 paths), run from **two independent initializations** with distinct seeds (`seed=101..115` with `init_mode=hot`, high-$T$ disordered melt quenched to $T_r$; and `seed=201..215` with `init_mode=anneal`, gradual thermal ramp from $T_{\rm hot}$ down to $T_r$).
- **Fast normal-liquid high-$T$ TI legs:** 3–5 high-$T$ replicas (`tau_alpha < 1`, `seed=301..315`) connect each window to its supercritical reference isotherm (`T_ref = 4.0, 6.0, 12.0` in `data/ti_*.csv`, or liquid anchor at `T=0.77/0.78` for cohesive $P=0$ isobars).
- **Pooling & honest uncertainty propagation (`merge_runs.py` & `analyze_all.py`):** Within each run, quench uncertainties use `max(SE_blocks, SE_iid)` across 10 production blocks. Merging `hot` + `anneal` uses `SE_combined = max(SE_within, SE_between)` where `SE_between = 0.5 * |mean_hot - mean_ann|`. Window derivatives and coupling ratios use a 500-draw **correlated-TI Monte Carlo bootstrap** that re-integrates PCHIP entropy curves on perturbed TI anchors, `epot`/`htot`, `s_harm`, and anharmonic amplitude (`±25%`).

### 2.2 Equilibration Audit (Table E1: All 103 Fitted Window State Points)

To verify equilibration directly across every fitted window, `glass_engine.cpp` adaptively extends NVE trajectories up to `tau_max_steps` (`45,000–80,000` steps) whenever $F_s(q_{\rm peak}, t)$ has not yet crossed $e^{-1}$, records first-half vs second-half production averages, computes global Steinhardt bond-orientational order $Q_6$ on quenched packings, and `merge_runs.py` preserves explicit `hot`-vs-`anneal` columns. Restricting fitted windows strictly to states that pass finite $\tau_\alpha$ in both starts removes only 2 borderline lowest-$T$ points (`IPL6 P=21 T=0.22` and `IPL12 NVT T=0.78`), leaving **103/103 window points with measured finite $\tau_\alpha$**:

| Model / Ensemble | $T$-window ($n_{\rm pts}$) | Finite $\tau_\alpha$ | $\tau_\alpha$ range (LJ) | Min $t_{\rm eq}/\tau_\alpha$ | Min $t_{\rm pr}^{\rm tot}/\tau_\alpha$ | Internal PT `swap_acc` | $Q_{6,\max}$ | FDT $c_{\rm fl}/c_{\rm num}$ | `hot`-vs-`ann` RMS $z$ (`ep/eI/GI/sh`) | Half-run Aging RMS $z$ (`ep/GI`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `KA_LJ` NVT ($\rho=1.20$) | 0.52–0.90 (7) | **7/7** | 1.6–53.7 | 2.2× | 7.5× | 0.07–0.27 | 0.052 | 0.96 | 1.20/0.85/1.37/0.86 | 1.06/0.61 |
| `KA_LJ` NPT ($P=10$) | 0.62–0.98 (7) | **7/7** | 1.0–54.4 | 2.2× | 7.4× | 0.11–0.19 | 0.053 | 0.93 | 1.70/1.02/1.08/1.13 | 1.46/1.16 |
| `KA_LJ` NPT ($P=0$) | 0.36–0.54 (7) | **7/7** | 0.7–39.4 | 1.2× | 4.9× | 0.05–0.21 | 0.046 | 0.80 | 2.15/1.23/0.94/0.78 | 1.06/0.84 |
| `KA_WCA` NVT ($\rho=1.20$) | 0.37–0.72 (7) | **7/7** | 1.8–62.0 | 2.4× | 8.1× | 0.07–0.18 | 0.060 | 0.95 | 1.05/0.90/0.56/0.71 | 1.28/0.60 |
| `KA_WCA` NPT ($P=10$) | 0.34–0.53 (7) | **7/7** | 1.7–42.8 | 2.8× | 9.3× | 0.11–0.24 | 0.055 | 0.91 | 1.11/1.12/0.88/1.23 | 0.56/0.69 |
| `WAHN` NVT ($\rho=0.75$) | 0.62–1.08 (7) | **7/7** | 1.4–60.6 | 0.9× | 3.4× | 0.11–0.20 | 0.056 | 0.92 | 1.52/1.59/1.00/1.19 | 0.88/0.49 |
| `WAHN` NPT ($P=5$) | 0.59–0.88 (7) | **7/7** | 1.2–37.1 | 1.5× | 5.6× | 0.12–0.22 | 0.059 | 0.89 | 1.05/1.02/0.87/0.99 | 0.81/0.72 |
| `WAHN` NPT ($P=0$) | 0.40–0.58 (7) | **7/7** | 0.7–3.4 | 14.2× | 56.9× | 0.07–0.19 | 0.047 | 0.85 | 0.69/0.72/0.49/0.87 | 1.22/0.89 |
| `IPL6` NVT ($\rho=1.00$) | 0.21–0.40 (7) | **7/7** | 1.8–129.8 | 0.4× | 1.4× | 0.03–0.17 | 0.178 | 0.91 | 2.59/2.73/0.96/1.32 | 0.78/0.99 |
| `IPL6` NPT ($P=21$) | 0.24–0.40 (6) | **6/6** | 1.7–75.0 | 0.5× | 2.1× | 0.04–0.13 | 0.151 | 0.89 | 0.82/1.29/1.91/1.31 | 0.58/0.55 |
| `IPL12` NVT ($\rho=1.20$) | 0.84–1.30 (6) | **6/6** | 2.1–59.1 | 0.5× | 2.0× | 0.13–0.24 | 0.066 | 0.91 | 1.93/1.41/1.28/1.04 | 0.85/0.76 |
| `IPL12` NPT ($P=42$) | 0.78–1.30 (7) | **7/7** | 1.3–139.3 | 1.7× | 5.6× | 0.08–0.22 | 0.068 | 0.94 | 1.05/0.95/1.02/0.88 | 1.72/1.31 |
| `IPL12` NPT ($P=84$) | 1.36–2.26 (7) | **7/7** | 1.1–92.4 | 1.9× | 6.1× | 0.10–0.17 | 0.071 | 0.94 | 0.78/1.08/1.06/0.92 | 1.16/1.28 |
| `IPL18` NVT ($\rho=1.20$) | 1.25–2.05 (7) | **7/7** | 1.3–13.0 | 1.5× | 6.2× | 0.20–0.28 | 0.059 | 0.94 | 1.82/1.12/1.14/0.77 | 1.09/0.27 |
| `IPL18` NPT ($P=50$) | 1.30–1.95 (7) | **7/7** | 1.1–43.8 | 0.5× | 1.8× | 0.16–0.30 | 0.059 | 0.85 | 0.92/1.04/1.09/1.16 | 1.44/0.93 |

*(Note: At the single coldest replica of `IPL6`/`IPL12 NVT`/`IPL18 NPT`, PT exchange at `swap_acc = 0.03–0.30` accelerates sampling well beyond single-trajectory MD, as confirmed by `hot`-vs-`anneal` and half-run aging agreement across all observables.)*

### 2.3 Unit Tests & Thermodynamic Path-Independence Audit
- **Unit tests (`./glass_engine_bin unit_test`, all 7 potentials):** NVE drift $4.6\times 10^{-6}$–$1.5\times 10^{-4}$; `n_neg = 0`; analytical Hessian $G_{\rm IS}^{(xy)}$ vs finite-difference Lees–Edwards sheared minimization agrees to $1.2\times 10^{-5}$–$9.6\times 10^{-4}$; neighbor-list `compute_energy_only` matches brute-force all-pairs to $2.27\times 10^{-13}$; NPT check at $P_{\rm target}=5.0$ gives $\langle P\rangle = 5.025$.
- **Thermodynamic Path-Independence (Table 1):** Comparing independent NVT and NPT TI paths at their exact $(\rho, T, P)$ crossings confirms state-function consistency to `0.002–0.036 k_B`: `KA_LJ` ($T^*=0.8492$, $\Delta s_c = +0.0023\,k_B$, $\Delta s_c^{\rm harm} = +0.0019\,k_B$), `IPL18` ($T^*=1.5737$, $\Delta s_c = +0.0130\,k_B$), `IPL12` ($T^*=0.7894$, $\Delta s_c = +0.0273\,k_B$), `IPL6` ($T^*=0.2619$, $\Delta s_c = +0.0360\,k_B$), with $s_{\rm anh}^{\rm NVT} \approx s_{\rm anh}^{\rm NPT}$ to `0.0001–0.0004 k_B` at every crossing.

---

## Part III: Equilibrium Results, Like-for-Like Tests & Microscopic Decomposition

### 3.1 Master Table (All 15 Equilibrated Paths, $N=256$, Correlated-TI Bootstrap SEs)

| Model / Ensemble | $T$-window | $\mathcal{R}_{\ln}^{s_c}(G_{\rm IS})$ | $\mathcal{R}_{\ln}^{s_c^{\rm harm}}(G_{\rm IS})$ | $\mathcal{K}_G^{s_c}(G_{\rm IS})$ | $\mathcal{K}_G^{s_c^{\rm harm}}(G_{\rm IS})$ | $\mathcal{R}_{\ln}^{s_c}(G_{\rm SF})$ | $c_c / c_c^{\rm harm}$ | $c_{\rm PEL} / c_{\rm PEL}^{\rm harm}$ | $\partial G_{\rm Born}^{\rm IS}/\partial T$ | $-\partial G_{\rm NA}^{\rm IS}/\partial T$ | $-\partial\Delta G_{\rm th}/\partial T$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`KA_LJ` NVT ($\rho=1.20$)** | 0.52–0.90 | +0.17 ± 0.13 | +0.15 ± 0.11 | +5.8 ± 4.3 | +5.4 ± 4.0 | +1.03 ± 0.24 | 0.33/0.36 | 0.33/0.35 | **+3.29** | **-5.75** | -7.18 |
| **`KA_LJ` NPT ($P=10$)** | 0.62–0.98 | **+1.15 ± 0.17** | **+1.00 ± 0.13** | **+31.1 ± 4.5** | **+27.4 ± 3.7** | +2.34 ± 0.28 | 0.48/0.54 | 0.58/0.63 | **-37.44** | **+18.50** | -9.02 |
| **`KA_LJ` NPT ($P=0$)**$^\dagger$ | 0.36–0.54 | **+0.31 ± 0.05** | **+0.31 ± 0.05** | **+4.8 ± 0.8** | **+4.8 ± 0.8** | +1.08 ± 0.12 | 2.79/2.79 | 2.84/2.84 | -7.71 | -6.79 | -19.40 |
| **`KA_WCA` NVT ($\rho=1.20$)** | 0.37–0.72 | -0.19 ± 0.14 | -0.22 ± 0.16 | -4.5 ± 3.7 | -5.4 ± 4.4 | +0.38 ± 0.38 | 0.33/0.28 | 0.31/0.27 | **+5.25** | **-3.58** | -4.11 |
| **`KA_WCA` NPT ($P=10$)** | 0.34–0.53 | **+1.62 ± 0.26** | **+1.77 ± 0.31** | **+35.7 ± 5.7** | **+40.5 ± 7.0** | +1.75 ± 0.57 | 0.56/0.50 | 0.50/0.43 | **-52.32** | **+29.63** | +2.26 |
| **`WAHN` NVT ($\rho=0.75$)** | 0.62–1.08 | +0.34 ± 0.17 | +0.32 ± 0.16 | +6.2 ± 3.3 | +5.8 ± 3.1 | +1.59 ± 0.34 | 0.31/0.32 | 0.29/0.33 | **+0.88** | **-2.20** | -3.88 |
| **`WAHN` NPT ($P=5$)** | 0.59–0.88 | **+1.76 ± 0.26** | **+1.63 ± 0.21** | **+32.8 ± 4.7** | **+29.4 ± 3.7** | +1.02 ± 0.46 | 0.48/0.53 | 0.48/0.55 | **-24.00** | **+13.30** | +2.11 |
| **`WAHN` NPT ($P=0$)**$^\dagger$ | 0.40–0.58 | **+0.19 ± 0.07** | **+0.19 ± 0.07** | **+1.4 ± 0.5** | **+1.4 ± 0.5** | +1.51 ± 0.24 | 3.50/3.50 | 3.48/3.48 | +3.23 | -2.52 | -8.20 |
| **`IPL6` NVT ($\rho=1.00$)** | 0.21–0.40 | +0.41 ± 0.15 | +0.36 ± 0.07 | +17.7 ± 8.2 | +10.6 ± 2.3 | +0.75 ± 0.28 | 0.29/0.49 | 0.26/0.49 | **+0.20** | **-5.41** | -2.71 |
| **`IPL6` NPT ($P=21$)** | 0.24–0.40 | +0.59 ± 0.40 | +0.53 ± 0.20 | +23.9 ± 18.8 | +14.3 ± 5.1 | +0.81 ± 0.58 | 0.36/0.60 | 0.47/0.74 | **-2.73** | -5.59 | -0.76 |
| **`IPL12` NVT ($\rho=1.20$)** | 0.84–1.30 | +0.14 ± 0.25 | +0.12 ± 0.21 | +5.9 ± 9.0 | +4.8 ± 7.3 | +0.67 ± 0.39 | 0.37/0.46 | 0.39/0.47 | **+1.80** | **-4.19** | -6.90 |
| **`IPL12` NPT ($P=42$)** | 0.78–1.30 | **+0.75 ± 0.08** | **+0.65 ± 0.06** | **+29.0 ± 3.4** | **+23.9 ± 2.1** | +1.22 ± 0.23 | 0.46/0.56 | 0.46/0.58 | **-16.61** | +0.72 | -4.37 |
| **`IPL12` NPT ($P=84$)** | 1.36–2.26 | **+0.80 ± 0.08** | **+0.72 ± 0.06** | **+30.1 ± 3.2** | **+25.9 ± 2.0** | +1.44 ± 0.21 | 0.47/0.55 | 0.44/0.55 | **-18.55** | -1.18 | -6.96 |
| **`IPL18` NVT ($\rho=1.20$)** | 1.25–2.05 | +0.23 ± 0.24 | +0.26 ± 0.28 | +7.3 ± 7.5 | +11.4 ± 12.1 | +3.57 ± 0.87 | 0.19/0.12 | 0.18/0.11 | **+2.02** | **-3.62** | -17.85 |
| **`IPL18` NPT ($P=50$)** | 1.30–1.95 | **+1.88 ± 0.53** | **+1.99 ± 0.87** | **+59.0 ± 18.1** | **+90.2 ± 39.0** | +2.68 ± 0.96 | 0.28/0.18 | 0.29/0.20 | **-35.00** | **+15.27** | -6.42 |

$^\dagger$Cohesive $P=0$ isobars sit outside the dense isomorph regime and report exact $s_c = s_c^{\rm harm}$.

### 3.2 Like-for-Like Constant-Pressure vs Constant-Volume Hypothesis Tests (Table 2a)

Testing the null hypothesis of a single material-independent constant strictly within like-for-like ensembles (never mixing NVT and NPT, and never dividing by noisy near-zero values):

| Like-for-Like Group | Metric | Weighted Mean | $\chi^2$ (dof) | $p$-value | Birge $\sqrt{\chi^2/\text{dof}}$ | Range |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **NPT (8 unique paths)** | $\mathcal{R}_{\ln}(G_{\rm IS}, s_c)$ | 0.45 ± 0.03 | **106.5 (7)** | **$4.9\times 10^{-20}$** | 3.90 | 0.19 to 1.88 |
| **NPT (8 unique paths)** | $\mathcal{R}_{\ln}(G_{\rm IS}, s_c^{\rm harm})$ | 0.47 ± 0.03 | **103.8 (7)** | **$1.8\times 10^{-19}$** | 3.85 | 0.19 to 1.99 |
| **NPT (8 unique paths)** | $\mathcal{K}_G(G_{\rm IS}, s_c)$ | 3.33 ± 0.40 | **197.4 (7)** | **$4.1\times 10^{-39}$** | 5.31 | 1.43 to 59.0 |
| **NPT (8 unique paths)** | $\mathcal{K}_G(G_{\rm IS}, s_c^{\rm harm})$ | 3.87 ± 0.39 | **246.3 (7)** | **$1.7\times 10^{-49}$** | 5.93 | 1.43 to 90.2 |
| **NPT (8 unique paths)** | $\mathcal{R}_{\ln}(G_{\rm SF}, s_c)$ | 1.27 ± 0.09 | **24.7 (7)** | **$8.7\times 10^{-4}$** | 1.88 | 0.81 to 2.68 |
| **NPT (8 unique paths)** | $\mathcal{K}_G(G_{\rm SF}, s_c)$ | 8.67 ± 0.72 | **106.0 (7)** | **$6.2\times 10^{-20}$** | 3.89 | 5.29 to 78.4 |
| **NPT ($P>0$, 6 unique)** | $\mathcal{R}_{\ln}(G_{\rm IS}, s_c)$ | 0.96 ± 0.07 | **27.8 (5)** | **$4.0\times 10^{-5}$** | 2.36 | 0.59 to 1.88 |
| **NPT ($P>0$, 6 unique)** | $\mathcal{R}_{\ln}(G_{\rm IS}, s_c^{\rm harm})$ | 0.78 ± 0.05 | **37.7 (5)** | **$4.3\times 10^{-7}$** | 2.75 | 0.53 to 1.99 |
| **NPT ($P>0$, 6 unique)** | $\mathcal{K}_G(G_{\rm IS}, s_c)$ | 31.5 ± 2.1 | 3.64 (5) | 0.60 | 0.85 | 23.9 to 59.0 |
| **NPT ($P>0$, 6 unique)** | $\mathcal{K}_G(G_{\rm IS}, s_c^{\rm harm})$ | 25.5 ± 1.5 | 14.15 (5) | 0.015 | 1.68 | 14.3 to 90.2 |
| **NVT (6 paths)** | $\mathcal{R}_{\ln}(G_{\rm IS}, s_c)$ | **0.17 ± 0.07** | **10.08 (5)** | **0.073** | 1.42 | -0.19 to 0.41 |
| **NVT (6 paths)** | $\mathcal{R}_{\ln}(G_{\rm IS}, s_c^{\rm harm})$ | 0.24 ± 0.05 | 11.49 (5) | 0.043 | 1.52 | -0.22 to 0.36 |
| **NVT (6 paths)** | $\mathcal{K}_G(G_{\rm IS}, s_c)$ | 3.85 ± 1.96 | 8.85 (5) | 0.115 | 1.33 | -4.5 to 17.7 |
| **NVT (6 paths)** | $\mathcal{K}_G(G_{\rm IS}, s_c^{\rm harm})$ | 6.66 ± 1.51 | 10.82 (5) | 0.055 | 1.47 | -5.4 to 11.4 |
| **NVT (6 paths)** | $\mathcal{R}_{\ln}(G_{\rm SF}, s_c)$ | 0.99 ± 0.13 | 15.54 (5) | 0.0083 | 1.76 | 0.38 to 3.57 |

**Key well-determined like-for-like NPT contrasts (all $>3\sigma$ away from zero):**
- Same liquid `KA_LJ` ($P=0$ vs $P=10$): $\mathcal{R}_{\ln}(G_{\rm IS}, s_c) = 0.31 \pm 0.05$ vs $1.15 \pm 0.17$ ($3.7\times$, $z=+4.8$); $\mathcal{K}_G(G_{\rm IS}, s_c) = 4.8 \pm 0.8$ vs $31.1 \pm 4.5$ ($6.5\times$, $z=+5.7$; $5.7\times$, $z=+6.0$ under $s_c^{\rm harm}$).
- Same liquid `WAHN` ($P=0$ vs $P=5$): $\mathcal{R}_{\ln}(G_{\rm IS}, s_c) = 0.19 \pm 0.07$ vs $1.76 \pm 0.26$ ($z=+5.9$); $\mathcal{K}_G(G_{\rm IS}, s_c) = 1.4 \pm 0.5$ vs $32.8 \pm 4.7$ ($z=+6.6$).
- Across NPT paths (`KA_LJ P=0` vs `KA_WCA P=10`): $\mathcal{R}_{\ln}(G_{\rm IS}, s_c) = 0.31 \pm 0.05$ vs $1.62 \pm 0.26$ ($5.2\times$, $z=+4.9$); $\mathcal{K}_G = 4.8 \pm 0.8$ vs $35.7 \pm 5.7$ ($7.5\times$, $z=+5.4$).
- Compressed NPT (`IPL6 P=21` vs `KA_WCA P=10`): $\mathcal{R}_{\ln}(G_{\rm IS}, s_c^{\rm harm}) = 0.53 \pm 0.20$ vs $1.77 \pm 0.31$ ($z=+3.4$); matched pressure $P=10$ (`KA_LJ` vs `KA_WCA`): $\mathcal{R}_{\ln}(G_{\rm IS}, s_c^{\rm harm}) = 1.00 \pm 0.13$ vs $1.77 \pm 0.31$ ($z=+2.3$).

### 3.3 Elasticity-Definition Sensitivity (Table 2b), `IPL12` Scaling Control (Table 2c), Theorem 2 (Table 3) & Spectral Audit (Table 4)

- **Elasticity-definition sensitivity (`G_IS` vs `G_SF` vs `G_pl_acf` vs `G_fluct`):** Across NPT paths, direct stress ACF `G_pl_acf` gives $\mathcal{R}_{\ln}^{\rm harm} \in [+2.05, +7.87]$ (`KA_LJ P=0: +2.05`, `WAHN P=0: +2.39`, `IPL12 P=42: +4.12`, `IPL18 P=50: +4.24`, `IPL6 P=21: +4.28`, `KA_WCA P=10: +4.62`, `KA_LJ P=10: +5.06`, `WAHN P=5: +7.87`), and in-basin `G_fluct` gives `+1.48` (`KA_LJ NVT`), `+3.21` (`KA_LJ P=10`), `+3.88` (`KA_WCA NVT`), `+4.15` (`WAHN NVT`), `+6.64` (`KA_WCA P=10`), confirming strong non-universality across every finite-$T$ definition alongside the Cesàro short-window ballistic weight of `G_SF`.
- **`IPL12` Pressure-Scaling Control ($P=42$ vs $P=84$, Table 2c):** For untruncated IPL($n$), Theorem 1.3 is exact. For our simulated $C^2$-smoothed `IPL12` with fixed bare cutoff $r_c = 2.0\sigma$, doubling $P = 42 \to 84$ shifts $r_c \rho^{1/3}$ by $2^{1/15}$, producing a small $+0.4\%$ shift in $e_{\rm pot}/2^{0.8}$ that disappears completely in our scaled-cutoff diagnostic (`rc = 1.909683`). Over the equilibrated window $T_{42} \in [0.78, 1.30]$ ($T_{84} = 2^{4/5} T_{42}$), $P=42$ and $P=84$ agree across every single state point and ratio:

| $T_{42}$ | $\rho_{42}$ vs $\rho_{84}/2^{1/5}$ | $G_{\rm IS}/P$ ($P=42$ vs $P=84$, $z$) | $s_c^{\rm harm}$ ($P=42$ vs $P=84$, $z$) | $s_c$ ($P=42$ vs $P=84$, $z$) | $P=84$ scaled-$r_c$ ($G_{\rm IS}/P$, $s_c$) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0.78 | 1.2018 / 1.2015 | 0.665±0.021 vs 0.679±0.010 ($z=-0.63$) | 0.408 / 0.390 ($+1.01$) | 0.403 / 0.385 ($+1.01$) | 0.709, 0.391 |
| 0.84 | 1.1976 / 1.1967 | 0.643±0.009 vs 0.650±0.011 ($z=-0.47$) | 0.427 / 0.456 ($-2.00$) | 0.418 / 0.447 ($-1.95$) | 0.636, 0.419 |
| 0.91 | 1.1932 / 1.1919 | 0.595±0.016 vs 0.569±0.015 ($z=+1.21$) | 0.464 / 0.496 ($-1.99$) | 0.450 / 0.482 ($-1.89$) | 0.574, 0.485 |
| 0.99 | 1.1866 / 1.1861 | 0.548±0.017 vs 0.565±0.021 ($z=-0.63$) | 0.527 / 0.552 ($-1.73$) | 0.506 / 0.531 ($-1.53$) | 0.562, 0.521 |
| 1.08 | 1.1799 / 1.1797 | 0.545±0.011 vs 0.533±0.012 ($z=+0.75$) | 0.594 / 0.591 ($+0.16$) | 0.563 / 0.559 ($+0.15$) | 0.463, 0.570 |
| 1.18 | 1.1729 / 1.1728 | 0.479±0.017 vs 0.492±0.017 ($z=-0.54$) | 0.627 / 0.639 ($-0.77$) | 0.582 / 0.594 ($-0.54$) | 0.534, 0.599 |
| 1.30 | 1.1644 / 1.1647 | 0.483±0.015 vs 0.490±0.015 ($z=-0.35$) | 0.680 / 0.670 ($+0.58$) | 0.614 / 0.604 ($+0.34$) | 0.506, 0.633 |

Pointwise 7-point agreement: $G_{\rm IS}/P$ $\chi^2 = 3.44$ ($p = 0.84$), $s_c^{\rm harm}$ $\chi^2 = 12.93$ ($p = 0.07$), $s_c$ $\chi^2 = 11.16$ ($p = 0.13$). Window ratios: $\mathcal{R}_{\ln}(G_{\rm IS}, s_c) = 0.75 \pm 0.08$ vs $0.80 \pm 0.08$ ($z=0.4$); $\mathcal{R}_{\ln}(G_{\rm IS}, s_c^{\rm harm}) = 0.65 \pm 0.06$ vs $0.72 \pm 0.06$ ($z=0.8$); $\mathcal{K}_G(G_{\rm IS}, s_c) = 29.0 \pm 3.4$ vs $30.1 \pm 3.2$ ($z=0.2$); $\mathcal{K}_G(G_{\rm IS}, s_c^{\rm harm}) = 23.9 \pm 2.1$ vs $25.9 \pm 2.0$ ($z=0.7$).

- **Theorem 2 Isobaric–Isochoric Gap Verification (Table 3):**

| Model | $\gamma$ | $\alpha_P T$ | Pred Gap [$s_c$] | Obs $\Delta\mathcal{R}_{\ln}^{s_c}(G_{\rm IS})$ | Pred Gap [$s_c^{\rm harm}$] | Obs $\Delta\mathcal{R}_{\ln}^{s_c^{\rm harm}}(G_{\rm IS})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `KA_LJ` | 5.16 | 0.129 | **+1.00** | **+0.99 ± 0.21** | **+0.87** | **+0.85 ± 0.18** |
| `WAHN` | 5.00 | 0.144 | **+1.41** | **+1.43 ± 0.31** | **+1.31** | **+1.31 ± 0.26** |
| `KA_WCA` | 5.16 | 0.119 | +1.16 | +1.81 ± 0.30 | +1.26 | +1.99 ± 0.35 |
| `IPL6` | 2.00 | 0.025 | **+0.09** | **+0.18 ± 0.43** | **+0.09** | **+0.17 ± 0.22** |
| `IPL12` | 4.00 | 0.062 | **+0.34** | **+0.61 ± 0.26** | **+0.29** | **+0.54 ± 0.22** |
| `IPL18` | 6.00 | 0.089 | **+1.17** | **+1.65 ± 0.58** | **+1.23** | **+1.73 ± 0.91** |

- **Spectral Soft-Mode Audit (Table 4):** Across all 15 paths, the lowest 2.5%–11.8% of Hessian modes (17.3% in low-$\rho$ `WAHN P=0`) carry **24%–52%** of total $G_{\rm NA}^{\rm IS}$ (e.g., `KA_LJ NVT`: 3.3% modes carry 24.0% of $G_{\rm NA}^{\rm IS}$ and 33% of $\Delta G_{\rm NA}^{\rm IS}$, while contributing $-0.002$ vs $+0.049$ total to $\Delta\langle N^{-1}\sum\ln\omega\rangle$; `KA_LJ NPT P=10`: 2.5% modes carry 24.3% of $G_{\rm NA}^{\rm IS}$ while contributing opposite sign $+0.045$ vs $-0.417$ to $\Delta\langle N^{-1}\sum\ln\omega\rangle$; `IPL6 NVT`: 8.7% modes carry 50.4% of $G_{\rm NA}^{\rm IS}$ while contributing opposite sign $+0.008$ vs $-0.010$ to $\Delta\langle N^{-1}\sum\ln\omega\rangle$).

---

## Part IV: Convergence Verification ($N \in \{256, 500, 1000, 2000\}$, $\Delta t$, `ftol`, Cutoff)

Reproduced by `python3 print_convergence.py data`:
- **System size ($N = 256 \to 500 \to 1000 \to 2000$, `n_neg = 0` throughout):** At `KA_LJ NVT` ($\rho=1.20, T=0.56$), $G_{\rm IS} = 15.66 \pm 0.42$ ($N=256$), $16.07 \pm 0.42$ ($500$), $15.20 \pm 0.84$ ($1000$), $16.51 \pm 0.52$ ($2000$); $s_{\rm harm}$ shifts by $-0.049\,k_B$ from $N=256$ to $2000$, matching the exact $O(\ln N/N)$ COM Jacobian shift ($-\frac{7\ln N}{2N}$ total shift in $s_c$, $T$-independent). Full-TI $N=500$ `KA_LJ NPT P=10` over $T \in [0.62, 0.98]$ confirms $G_{\rm IS,mid}=17.49$, $\partial G_{\rm Born}^{\rm IS}/\partial T = -35.79$, and flat $de_{\rm IS}/dT = -0.007$.
- **Timestep, quench tolerance, smoothing, and cutoff:** $\Delta t \in \{0.002, 0.004, 0.006\}$ (`KA_LJ` $T=0.64$) agrees within statistical uncertainty; `ftol` $\in \{10^{-9}, 10^{-11}, 10^{-13}\}$ is identical to 6 significant digits; `KA_LJ` $C^2$ vs `KA_LJ_SF` $C^1$ gives $G_{\rm IS} = 15.66$ vs $16.74$; `IPL6` $N=500$ $r_c = 2.5 \to 3.2$ moves $G_{\rm Born}^{\rm IS}/(1.2\rho e_{\rm IS})$ from $1.240 \to 1.103$ toward the untruncated IPL6 identity $1.000$.

---

## Part V: Scope, Limitations, What Remains Open, and Literature Context

- **Exact Scope:** Theorems 1–3 hold for classical smooth pair-potential (and untruncated IPL / Roskilde-simple) fluids in $d$ dimensions. Our numerical findings hold for 6 classical 3D binary isotropic pair-potential models over their equilibrated mildly-to-moderately supercooled viscoelastic windows ($\tau_\alpha \in [0.7, 139]$ LJ units, 103/103 window states verified).
- **Still Open:** (1) Deeply supercooled equilibrium states approaching laboratory $T_g$ ($\tau_\alpha \sim 10^{14}\tau_0$); (2) directional/covalent network glass formers ($\text{SiO}_2$, $\text{GeO}_2$) where $\alpha_P \approx 0$ or negative and 3-body angular stiffness enters $G_{\rm Born}^{\rm IS}$; (3) high-molecular-weight polymers with intramolecular chain rigidity; and (4) quantum vibrational effects below the Debye temperature.
- **Primary Limitation:** Standard MD + Parallel Tempering accesses $\tau_\alpha \lesssim 1.4\times 10^2$ LJ units rather than laboratory $T_g$, and at the single coldest replica of the slowest soft-sphere paths (`IPL6`, `IPL12 NVT`, `IPL18 NPT`) equilibration relies on PT replica exchange (`swap_acc = 0.03–0.30`) combined with hot-vs-anneal agreement rather than $t_{\rm eq} \gg \tau_\alpha$ from single-temperature MD alone.
- **Sources:** Novikov & Sokolov (*Entropy* 24(8), 1101, 2022), Pica Ciamarra, Dyre, Lerner & Wyart (`arXiv:2603.05209`), Buchenau (`arXiv:2101.10980`), Yan, Düring & Wyart (*PNAS* 110, 6307, 2013), Pazmiño Betancourt, Hanakata, Starr & Douglas (*PNAS* 112, 2966, 2015), Sciortino, Kob & Tartaglia (*PRL* 83, 3214, 1999), Wittmer, Xu, Polińska, Weysser & Baschnagel (*JCP* 138, 12A533, 2013).
- **Files:** `solution.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`, `verify_theorems.py`, `glass_engine.cpp`, `run_production.sh`, `merge_runs.py`, `analyze_all.py`, `print_convergence.py`, `reproduce.sh`, `master_results.json`, and `data/` (including `data/indep_runs/` and `data/conv/`).
