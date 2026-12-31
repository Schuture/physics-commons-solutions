# Microscopic Relation Between Plateau Shear Elasticity and Loss of Configurational Entropy (PC-004134)

## Executive Summary & Exact Revised Claim

We investigate problem **PC-004134** for classical three-dimensional equilibrium pair-potential glass formers by combining **three exact statistical-mechanical theorems** (symbolically verified to zero residual in `verify_theorems.py`) with **equilibrated, independent-start molecular-dynamics + parallel-tempering simulations** across **5 verified amorphous 3D binary models** (`KA_LJ`, `KA_WCA`, `WAHN`, `IPL12`, `IPL18`) and **13 constant-volume (NVT) and constant-pressure (NPT) paths** ($N \in \{256, 500, 1000, 2000\}$). A sixth model (`IPL6`, binary 80:20 $r^{-6}$) was tested and is excluded from the headline amorphous supercooled tests because direct independent-start diagnostics show spontaneous crystalline ordering ($Q_6 = 0.13\text{--}0.34$) whenever equilibrated at $T \le 0.30$ (Section 2.2).

Both shear elasticity—anchored primarily on the exact athermal inherent-structure shear modulus $G_{\rm IS}(T) = G_{\rm Born}^{\rm IS} - G_{\rm NA}^{\rm IS}$ (zero finite-time plateau ambiguity) and cross-checked against finite-$T$ stress-fluctuation $G_{\rm SF}(\Delta t_{\rm pl})$, direct stress autocorrelation $G_{\rm pl,acf}(t_{\rm pl})$, and in-basin $G_{\rm fluct}$—and configurational entropy per particle $s_c(T)$—reported co-equally for exact harmonic-baseline $s_c^{\rm harm} = s_{\rm tot} - s_{\rm harm}$ and state-function-consistent anharmonic-corrected $s_c = s_c^{\rm harm} - s_{\rm anh}$—are evaluated independently in equilibrium. Every fitted window state point across the 13 verified amorphous paths (**69/69**) is strictly in the **clearly supercooled regime** with finite measured structural relaxation time $\tau_\alpha \in [3.0, 162.5]$ LJ units (excluding all normal-liquid/onset states with $\tau_\alpha < 3$), healthy internal parallel-tempering exchange rates (`0.08–0.42`), individual-run amorphous bond-orientational order $Q_{6,\max}^{\rm indep} \le 0.081$ across both hot-melt and slow-anneal starts, and half-run stationarity.

**Main Finding (Revised Narrowed Answer to `still_open`, Strictly at $\tau_\alpha \ge 3$):**
Define the dimensionless logarithmic coupling ratio
$$\mathcal{R}_{\ln}(T) \equiv -\frac{d\ln G_\infty / d\ln T}{d\ln s_c / d\ln T}$$
(where strict shoving/Adam–Gibbs compatibility $E_a \propto G_\infty \propto s_c^{-1}$ requires $\mathcal{R}_{\ln} = 1$) and the dimensionless susceptibility ratio comparing $\partial G_\infty/\partial T$ to the configurational heat capacity per unit volume $\rho c_c \equiv \rho T (\partial s_c/\partial T)$:
$$\mathcal{K}_G(T) \equiv -\frac{\partial G_\infty / \partial T}{\rho\, T (\partial s_c / \partial T)}.$$

Evaluating strictly like-for-like constant-pressure and constant-volume paths over clearly supercooled amorphous windows ($\tau_\alpha \in [3.0, 162.5]$ LJ units, 5 models, 13 paths):
1. **Constant-pressure susceptibility ratio $\mathcal{K}_G(G_{\rm IS})$ rejects material/pressure-independence across isobars:**
   - Across the **7 unique constant-pressure paths** (excluding the `IPL12 P=84` pressure-scaling control duplicate), $\mathcal{K}_G(G_{\rm IS}, s_c)$ spans from `+14.0 ± 1.6` (`WAHN P=0`) and `+15.3 ± 1.4` (`KA_LJ P=0`) to `+26.4 ± 4.9` (`WAHN P=5`), `+27.5 ± 6.1` (`KA_WCA P=10`), `+27.8 ± 6.7` (`IPL18 P=50`), `+30.1 ± 5.3` (`IPL12 P=42`), and `+38.2 ± 10.2` (`KA_LJ P=10`), rejecting constancy with **$\chi^2 = 24.59$ (6 dof, $p = 4.1\times 10^{-4}$)** under $s_c$ and **$\chi^2 = 24.34$ (6 dof, $p = 4.5\times 10^{-4}$)** under $s_c^{\rm harm}$. This persists under the stricter $\tau_\alpha \ge 5$ cut ($\chi^2 = 17.85$, 6 dof, $p = 6.6\times 10^{-3}$ under $s_c$; $\chi^2 = 17.67$, $p = 7.1\times 10^{-3}$ under $s_c^{\rm harm}$) and under every leave-one-path-out jackknife deletion ($\chi^2 \in [17.84, 22.97]$, $p \le 3.15\times 10^{-3}$ under $s_c$; $p \le 1.76\times 10^{-3}$ under $s_c^{\rm harm}$).
   - Physically, cohesive zero-pressure supercooled liquids (pooled `14.73 ± 1.04`) sit **~2× lower ($z = +4.79$ under $s_c$, $z = +4.66$ under $s_c^{\rm harm}$)** than compressed positive-pressure isobars (pooled `28.65 ± 2.71` under $s_c$, `27.52 ± 2.54` under $s_c^{\rm harm}$). Restricted strictly to the **5 positive-pressure compressed isobars**, $\mathcal{K}_G(G_{\rm IS})$ is compatible with a single band near `28.7 ± 2.7` ($\chi^2 = 1.21$, 4 dof, $p = 0.88$ under $s_c$; $\chi^2 = 2.20$, $p = 0.70$ under $s_c^{\rm harm}$).
   - Finite-$T$ stress-fluctuation $\mathcal{K}_G(G_{\rm SF}, s_c)$ across the 7 unique isobars gives $\chi^2 = 32.74$ (6 dof, $p = 1.2\times 10^{-5}$; $s_c^{\rm harm}$: $\chi^2 = 32.55$, $p = 1.3\times 10^{-5}$; 5 compressed isobars: $\chi^2 = 12.31$, 4 dof, $p = 0.015$). However, over narrow supercooled windows where $\tau_\alpha$ varies by an order of magnitude, the moving Cesàro plateau time $t_{\rm pl}(\tau_\alpha)$ makes $G_{\rm SF}$ noisy and window-dependent, so exact athermal $G_{\rm IS}$ is the primary quantitative observable.
2. **Narrowed finding for the logarithmic slope ratio $\mathcal{R}_{\ln}(G_{\rm IS})$ strictly at $\tau_\alpha \ge 3$:**
   - **Once normal-liquid/onset states ($\tau_\alpha < 3$) and ordered `IPL6` states are excluded, material-independence of $\mathcal{R}_{\ln}(G_{\rm IS})$ across the 7 unique constant-pressure isobars is at most borderline and NOT decisively rejected:** $\mathcal{R}_{\ln}(G_{\rm IS}, s_c)$ spans `+0.52 ± 0.05` (`KA_LJ P=0`) to `+1.02 ± 0.18` (`WAHN P=5`) with weighted mean **`0.604 ± 0.036`** ($\chi^2 = 12.62$, 6 dof, **$p = 0.049$**; $s_c^{\rm harm}$: weighted mean `0.587 ± 0.035`, $\chi^2 = 11.97$, **$p = 0.063$**; stricter $\tau_\alpha \ge 5$: $\chi^2 = 9.00$, $p = 0.173$; dropping either `KA_LJ P=0` or `WAHN P=5` gives $p = 0.21$). Restricted to the **5 positive-pressure compressed isobars**, $\mathcal{R}_{\ln}(G_{\rm IS}, s_c)$ has weighted mean **`0.760 ± 0.072`** ($\chi^2 = 5.25$, 4 dof, **$p = 0.263$**; $s_c^{\rm harm}$: `0.672 ± 0.064`, $\chi^2 = 8.34$, **$p = 0.080$**). For finite-$T$ $G_{\rm SF}$, $\mathcal{R}_{\ln}(G_{\rm SF}, s_c)$ gives $\chi^2 = 24.74$ (6 dof, $p = 3.8\times 10^{-4}$) across 7 isobars and $\chi^2 = 11.08$ (4 dof, $p = 0.026$) across 5 compressed isobars.
   - *(Why the earlier broad-window rejection disappeared:)* Earlier windows extending down to $\tau_\alpha \approx 0.7$ mixed near-spinodal $P=0$ states (where $c_c$ rose to `2.8–3.5`, depressing $\mathcal{R}_{\ln}$ to `0.19–0.31`) with onset compressed-isobar states (where $s_c(T)$ flattened, inflating $\mathcal{R}_{\ln}$ to `1.15–1.88`).
   - **Strict shoving / Adam–Gibbs proportionality ($\mathcal{R}_{\ln} = 1$) is nonetheless decisively rejected:** in clearly supercooled constant-pressure liquids, $\mathcal{R}_{\ln}(G_{\rm IS}, s_c) = 0.604 \pm 0.036$ ($z = -10.9$ below unity across 7 isobars; `0.587 ± 0.035`, $z = -11.7$ under $s_c^{\rm harm}$) and `0.760 ± 0.072` ($z = -3.3$ below unity across 5 compressed isobars; `0.672 ± 0.064`, $z = -5.2$ under $s_c^{\rm harm}$).
3. **Constant-volume (NVT) vs constant-pressure (NPT) separation & exact Theorems 1–2:**
   - Across the **5 constant-volume paths** at $\tau_\alpha \ge 3$, isochoric Born softening cancels non-affine stiffening (Theorem 1), collapsing $\mathcal{R}_{\ln}^{(V)}(G_{\rm IS}, s_c)$ to weighted mean **`0.056 ± 0.080`** (ranging from `-0.35 ± 0.17` in `KA_WCA NVT` to `+0.31 ± 0.20` in `WAHN NVT`, compatible with a single near-zero value: $\chi^2 = 8.62$, 4 dof, $p = 0.071$; $s_c^{\rm harm}$: `0.068 ± 0.075`, $\chi^2 = 8.34$, $p = 0.080$; $\mathcal{K}_G$: `1.58 ± 2.72`, $\chi^2 = 8.57$, $p = 0.073$). This lies $z = +6.24$ below constant-pressure `0.604 ± 0.036`, and is predicted quantitatively by Theorem 2's thermal-expansion gap
     $$\mathcal{R}_{\ln}^{(P)} - \mathcal{R}_{\ln}^{(V)} = \frac{(1+\gamma)\,\alpha_P T}{(\partial \ln s_c / \partial \ln T)_P} > 0$$
     across all 5 models (`KA_LJ`, `KA_WCA`, `WAHN`, `IPL12`, `IPL18`, Table 3).
   - For untruncated IPL($n$), Theorem 1.3 proves exact pressure invariance along constant-$\Gamma$ isobars. In our finite-cutoff ($r_c = 2.0\sigma$) `IPL12` control ($P=42$ vs $P=84$), $G_{\rm IS}/P$ agrees across all 5 supercooled temperatures ($\chi^2 = 3.02$, $p = 0.70$) and all 7 equilibrated temperatures ($\chi^2 = 3.44$, $p = 0.84$), $s_c$ agrees ($\chi^2 = 8.55$, $p = 0.13$ on 5 pts; $\chi^2 = 8.84$, $p = 0.26$ on 7 pts), and window ratios agree within $1\sigma$ ($\mathcal{R}_{\ln} = 0.61 \pm 0.10$ vs $0.69 \pm 0.12$, $z = +0.5$; 5-pt matched `0.69 ± 0.08`), while a scaled-cutoff run (`rc = 1.9097`) removes the small $0.4\%$ fixed-$r_c$ energy shift.
4. **Microscopic mechanisms breaking naive elasticity–entropy proportionality (Theorems 1–3 + spectral audit):**
   - **(i) Isobaric thermal expansion & Born–non-affine sign reversal (Theorem 1):** In all 5/5 NVT models, $(\partial G_{\rm Born}^{\rm IS}/\partial T)_V > 0$ (Born *softens* on cooling), whereas in all 7/7 NPT paths, thermal contraction drives $(\partial G_{\rm Born}^{\rm IS}/\partial T)_P < 0$ (large negative Born stiffening), partially opposed by $+\partial G_{\rm NA}^{\rm IS}/\partial T$ on compressed and zero-pressure isobars.
   - **(ii) Breakdown of the chain-rule ansatz $\partial G_\infty/\partial T = (\partial G_\infty/\partial E_{\rm IS}) C_p$ (`arXiv:2603.05209` §IV.B):** Strictly at $\tau_\alpha \ge 3$, thermal contraction drives $e_{\rm IS}$ *upward* on cooling in `KA_WCA P=10` ($de_{\rm IS}/dT = -0.79 \pm 0.04$), `IPL12 P=42` ($-1.42 \pm 0.10$), `IPL12 P=84` ($-1.25 \pm 0.13$), and `IPL18 P=50` ($-1.24 \pm 0.08$) while $G_{\rm IS}$ rises steeply, and $e_{\rm IS}(T)$ is flat in `KA_LJ P=10` ($+0.02 \pm 0.03$; confirmed at $N=500$: $+0.035$).
   - **(iii) Vibrational-entropy / basin-softening mismatch in $c_c$ (Theorem 3):** $c_c^{(P)}$ differs from $(\partial h_{\rm IS}/\partial T)_P$ by harmonic basin softening $3 k_B T (d\ln\bar\omega/dT)_P$ and anharmonic terms (quantitatively verified against $c_{\rm PEL}$ in Table 2).
   - **(iv) Spectral decoupling between soft-mode elasticity and entropy (testing Buchenau `arXiv:2101.10980`):** Because $G_{\rm NA}^{\rm IS} = V^{-1}\sum_\alpha \Xi_\alpha^2/\omega_\alpha^2$ weights soft modes as $1/\omega^2$ while $s_{\rm harm}$ carries $-\ln\omega$, the lowest $2.5\%$–$14.6\%$ of Hessian modes carry **21%–48%** of $G_{\rm NA}^{\rm IS}$ while contributing weakly or with opposite sign to $\Delta\langle N^{-1}\sum\ln\omega_\alpha\rangle$.

**Reproducibility commands (1 core, ~70 s for analysis/tests; full simulation provenance in `run_production.sh`):**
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

## Part II: Models, Production Protocol, Equilibration Audit & `IPL6` Diagnostic

### 2.1 Verified Amorphous Models & Complete Production Provenance (`run_production.sh`)
All 5 verified amorphous binary models (`KA_LJ`, `KA_WCA`, `WAHN`, `IPL12`, `IPL18`) are simulated in 3D periodic cubic boxes ($N=256$ production; $N \in \{500, 1000, 2000\}$ convergence) with our self-contained C++ engine `glass_engine.cpp` (LAPACK `dsyevd_`, hybrid FIRE 2.0 + L-BFGS quenching to $|\mathbf{F}|_{\max} < 10^{-11}$, exact neighbor-list MC volume moves verified to $2.3\times 10^{-13}$ against all-pairs).

Every production command—exact temperature ladders, equilibration and production sweep lengths (`n_equil`, `n_prod`, `sps=100`), timesteps `dt`, `n_quenches`, `nve_steps`, `tau_max_steps`, `nve_runs`, `ftol=1e-11`, and RNG seeds—is archived verbatim in **`run_production.sh`** and recorded in the header of every CSV in `data/indep_runs/`, `data/conv/`, and `data/`:
- **Clearly supercooled PT windows ($\tau_\alpha \ge 3$):** Each path uses a 4–7 replica supercooled PT ladder with ~4–8% $T$ spacing (`swap_acc = 0.08–0.42`), run from **two independent initializations** with distinct seeds (`init_mode=hot` and `init_mode=anneal`).
- **Normal-liquid high-$T$ TI legs:** 4–6 fast normal-liquid replicas ($\tau_\alpha < 1$) connect each supercooled window to its supercritical reference isotherm (`T_ref = 4.0, 6.0, 12.0` in `data/ti_*.csv`, or liquid anchors at `T=0.77` for `KA_LJ P=0` and `T=0.71` for `WAHN P=0`).
- **Pooling, un-averaged per-run $Q_6$, and honest uncertainty propagation (`merge_runs.py` & `analyze_all.py`):** Within each run, quench SEs use `max(SE_blocks, SE_iid)` across 10 blocks. Merging `hot` + `anneal` uses `SE_combined = max(SE_within, SE_between)` where `SE_between = 0.5 * |mean_hot - mean_ann|`, explicitly preserves `Q6_hot`, `Q6_ann`, and **`Q6_max_indep = max(Q6_hot, Q6_ann)`** (so individual-run ordering is never masked by averaging), and reports both `z_rms` and `z_max` between independent starts. Coupling ratios use a 500-draw **correlated-TI Monte Carlo bootstrap**.

### 2.2 Equilibration Audit (Table E1: 69/69 Clearly Supercooled Amorphous States) & `IPL6` Exclusion

| Model / Ensemble | $T$-window ($n_{\rm pts}$) | Finite $\tau_\alpha \ge 3$ | $\tau_\alpha$ range (LJ) | Min $t_{\rm eq}/\tau_\alpha$ | Min $t_{\rm pr}^{\rm tot}/\tau_\alpha$ | Internal PT `swap_acc` | $Q_{6,\max}^{\rm indep}$ | FDT $c_{\rm fl}/c_{\rm num}$ | `hot`-vs-`ann` RMS $z$ (`ep/eI/GI/sh`) | `hot`-vs-`ann` max $|z|$ (`ep/eI/GI`) | Aging RMS $z$ (`ep/GI`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `KA_LJ` NVT ($\rho=1.20$) | 0.520–0.720 (5) | **5/5** | 5.3–53.7 | 2.2× | 7.5× | 0.15–0.27 | **0.052** | 0.95 | 1.35/0.68/1.04/0.77 | 2.79/1.20/1.68 | 1.04/0.67 |
| `KA_LJ` NPT ($P=10$) | 0.620–0.768 (5) | **5/5** | 5.1–78.1 | 1.3× | 4.7× | 0.26–0.30 | **0.055** | 0.87 | 2.49/1.41/0.83/1.04 | 4.60/2.41/1.79 | 0.34/0.76 |
| `KA_LJ` NPT ($P=0$) | 0.335–0.424 (7) | **7/7** | 3.5–73.0 | 1.4× | 4.9× | 0.30–0.42 | **0.051** | 0.83 | 1.60/1.37/0.44/1.03 | 2.87/2.88/0.78 | 1.60/0.90 |
| `KA_WCA` NVT ($\rho=1.20$) | 0.370–0.560 (5) | **5/5** | 4.5–62.0 | 2.4× | 8.1× | 0.08–0.18 | **0.062** | 0.95 | 0.89/0.90/0.57/0.46 | 1.46/1.63/0.94 | 1.35/0.31 |
| `KA_WCA` NPT ($P=10$) | 0.335–0.446 (6) | **6/6** | 3.6–77.0 | 1.4× | 4.8× | 0.23–0.28 | **0.062** | 0.92 | 1.46/0.92/1.28/1.43 | 2.56/1.80/2.91 | 0.61/1.15 |
| `WAHN` NVT ($\rho=0.75$) | 0.620–0.830 (5) | **5/5** | 3.4–56.4 | 1.6× | 5.7× | 0.23–0.28 | **0.057** | 0.93 | 1.67/0.80/0.72/1.39 | 3.13/1.43/1.03 | 0.75/0.82 |
| `WAHN` NPT ($P=5$) | 0.580–0.713 (5) | **5/5** | 6.2–162.5 | 1.2× | 3.7× | 0.23–0.31 | **0.052** | 0.87 | 1.15/0.77/1.34/0.29 | 2.06/1.50/2.06 | 1.46/1.03 |
| `WAHN` NPT ($P=0$) | 0.318–0.398 (6) | **6/6** | 4.9–129.3 | 0.8× | 2.8× | 0.21–0.32 | **0.048** | 0.84 | 1.16/1.30/1.00/1.10 | 1.77/1.82/1.39 | 0.90/1.10 |
| `IPL12` NVT ($\rho=1.20$) | 0.840–1.140 (6) | **6/6** | 3.7–56.1 | 1.1× | 3.8× | 0.33–0.41 | **0.064** | 0.96 | 1.65/1.17/0.91/0.75 | 2.52/2.02/1.81 | 0.79/1.11 |
| `IPL12` NPT ($P=42$) | 0.780–1.080 (5) | **5/5** | 3.7–139.3 | 1.7× | 5.6× | 0.10–0.22 | **0.073** | 0.94 | 1.09/0.92/1.02/0.88 | 2.14/1.65/1.68 | 1.71/1.54 |
| `IPL12` NPT ($P=84$) | 1.358–1.724 (4) | **4/4** | 7.3–92.4 | 1.9× | 6.1× | 0.15–0.17 | **0.081** | 0.91 | 1.01/0.86/1.11/0.76 | 1.70/1.15/1.79 | 1.15/1.65 |
| `IPL18` NVT ($\rho=1.20$) | 1.250–1.580 (4) | **4/4** | 5.2–13.0 | 1.5× | 6.2× | 0.24–0.28 | **0.059** | 0.95 | 2.25/1.15/0.53/0.87 | 2.67/1.87/0.87 | 0.76/0.34 |
| `IPL18` NPT ($P=50$) | 1.280–1.660 (6) | **6/6** | 3.0–25.5 | 1.7× | 6.6× | 0.31–0.38 | **0.062** | 0.91 | 1.89/1.01/0.89/1.25 | 3.91/1.36/1.21 | 0.78/0.84 |

*(Note: Every single individual hot and annealed run across all 13 paths satisfies $Q_6 \le 0.081$, strictly inside the amorphous liquid range $0.03\text{--}0.08$. Where isolated intermediate temperatures show small `0.1%–0.2%` `epot` fluctuations between starts yielding `|z_ep| ~ 3.1–4.6` relative to tight within-run block SEs, `G_IS` agrees within `|z| <= 2.9` everywhere and `merge_runs.py` explicitly inflates `SE_combined = max(SE_within, 0.5*|hot - ann|)` so between-start dispersion is fully propagated into all bootstrap uncertainties.)*

**Exclusion of Binary 80:20 `IPL6` (Crystallization Diagnostic):**
In the earlier submission, `IPL6 NVT` ($T=0.21\text{--}0.255$) and `IPL6 NPT P=21` ($T=0.22\text{--}0.24$) reached individual-run $Q_6 = 0.21\text{--}0.245$ with $3\text{--}5\sigma$ `hot`-vs-`anneal` discrepancies in $e_{\rm pot}$ and $e_{\rm IS}$, and those ordered states entered the `IPL6` anharmonic fit. Re-running `IPL6` on warmer ladders starting at $T = 0.275$ with longer equilibration (`n_equil=220, n_prod=420`, archived in `data/indep_runs/IPL6_*` and reported by `analyze_all.py`) confirms that binary 80:20 `IPL6` still nucleates crystalline order whenever equilibrated at $T \le 0.30$: `IPL6 NVT` reaches $Q_6(\text{hot}/\text{ann}) = 0.343/0.241$ at $T=0.275$ (with $\tau_{\rm hot}=0$, glassy/crystalline arrest), $0.096/0.122$ at $T=0.288$, and $0.082/0.109$ at $T=0.302$; `IPL6 NPT P=21` reaches $0.098/0.192$ at $T=0.275$, $0.101/0.142$ at $T=0.288$, and $0.089/0.130$ at $T=0.302$. Only at $T \ge 0.333$ ($\tau_\alpha \lesssim 4\text{--}5$) does `IPL6` remain strictly amorphous ($Q_6 \le 0.085$, matching its $T=4.0$ liquid baseline $0.072\text{--}0.087$). Accordingly, all ordered and disagreeing `IPL6` states (and the contaminated `IPL6` anharmonic fit) have been removed completely from the main analysis; `IPL6` is retained only in the unit-test suite and high-$T$/cutoff Theorem 1 check (`N=500`, `rc=2.5 -> 3.2`).

### 2.3 Unit Tests & Thermodynamic Path-Independence Audit
- **Unit tests (`./glass_engine_bin unit_test`, all 7 potentials):** NVE drift $4.6\times 10^{-6}$–$1.5\times 10^{-4}$; `n_neg = 0`; analytical Hessian $G_{\rm IS}^{(xy)}$ vs finite-difference Lees–Edwards sheared minimization agrees to $1.2\times 10^{-5}$–$9.6\times 10^{-4}$; neighbor-list `compute_energy_only` matches brute-force all-pairs to $2.27\times 10^{-13}$; NPT check at $P_{\rm target}=5.0$ gives $\langle P\rangle = 5.025$.
- **Thermodynamic Path-Independence:** Comparing independent NVT and NPT TI paths at their exact $(\rho, T, P)$ crossings confirms state-function consistency to `0.007–0.024 k_B`: `KA_LJ` ($T^*=0.8492$, $\Delta s_c = -0.0241\,k_B$, $\Delta s_c^{\rm harm} = -0.0245\,k_B$, $s_{\rm anh} = -0.0068/-0.0063$) and `IPL18` ($T^*=1.5737$, $\Delta s_c = +0.0066\,k_B$, $\Delta s_c^{\rm harm} = +0.0065\,k_B$, $s_{\rm anh} = -0.1614/-0.1613$).

---

## Part III: Equilibrium Results, Like-for-Like Tests & Microscopic Decomposition

### 3.1 Master Table (All 13 Verified Amorphous Paths, Strictly $\tau_\alpha \ge 3$, $N=256$, Correlated-TI Bootstrap SEs)

| Model / Ensemble | $T$-window | $\mathcal{R}_{\ln}^{s_c}(G_{\rm IS})$ | $\mathcal{R}_{\ln}^{s_c^{\rm harm}}(G_{\rm IS})$ | $\mathcal{K}_G^{s_c}(G_{\rm IS})$ | $\mathcal{K}_G^{s_c^{\rm harm}}(G_{\rm IS})$ | $\mathcal{R}_{\ln}^{s_c}(G_{\rm SF})$ | $c_c / c_c^{\rm harm}$ | $c_{\rm PEL} / c_{\rm PEL}^{\rm harm}$ | $\partial G_{\rm Born}^{\rm IS}/\partial T$ | $-\partial G_{\rm NA}^{\rm IS}/\partial T$ | $-\partial\Delta G_{\rm th}/\partial T$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`KA_LJ` NVT ($\rho=1.20$)** | 0.520–0.720 | +0.07 ± 0.13 | +0.06 ± 0.12 | +2.5 ± 5.4 | +2.4 ± 5.2 | -0.74 ± 0.37 | 0.42/0.44 | 0.42/0.43 | **+4.69** | **-5.82** | +13.00 |
| **`KA_LJ` NPT ($P=10$)** | 0.620–0.768 | +0.97 ± 0.27 | +0.92 ± 0.24 | **+38.2 ± 10.2** | **+37.1 ± 9.6** | +0.46 ± 0.55 | 0.60/0.62 | 0.65/0.67 | **-40.76** | **+9.47** | +20.77 |
| **`KA_LJ` NPT ($P=0$)**$^\dagger$ | 0.335–0.424 | **+0.52 ± 0.05** | **+0.52 ± 0.05** | **+15.3 ± 1.4** | **+15.3 ± 1.4** | +0.13 ± 0.18 | 1.73/1.73 | 1.74/1.74 | **-37.25** | +8.35 | +23.39 |
| **`KA_WCA` NVT ($\rho=1.20$)** | 0.370–0.560 | -0.35 ± 0.17 | -0.38 ± 0.18 | -10.7 ± 5.2 | -11.8 ± 5.8 | -1.08 ± 0.63 | 0.41/0.37 | 0.41/0.38 | **+7.94** | **-2.45** | +7.85 |
| **`KA_WCA` NPT ($P=10$)** | 0.335–0.446 | +0.92 ± 0.21 | +0.97 ± 0.23 | **+27.5 ± 6.1** | **+30.1 ± 6.9** | -0.36 ± 0.39 | 0.73/0.67 | 0.81/0.76 | **-50.30** | **+26.25** | +30.21 |
| **`WAHN` NVT ($\rho=0.75$)** | 0.620–0.830 | +0.31 ± 0.20 | +0.29 ± 0.19 | +6.8 ± 4.8 | +6.5 ± 4.6 | -0.50 ± 0.90 | 0.37/0.39 | 0.39/0.41 | **+1.71** | **-3.80** | +4.46 |
| **`WAHN` NPT ($P=5$)** | 0.580–0.713 | +1.02 ± 0.18 | +0.98 ± 0.17 | **+26.4 ± 4.9** | **+25.8 ± 4.7** | +1.11 ± 0.24 | 1.04/1.06 | 1.11/1.14 | **-29.42** | **+8.45** | -0.29 |
| **`WAHN` NPT ($P=0$)**$^\dagger$ | 0.318–0.398 | **+0.61 ± 0.07** | **+0.61 ± 0.07** | **+14.0 ± 1.6** | **+14.0 ± 1.6** | -0.17 ± 0.17 | 2.02/2.02 | 1.97/1.97 | **-28.29** | +7.30 | +29.34 |
| **`IPL12` NVT ($\rho=1.20$)** | 0.840–1.140 | +0.23 ± 0.16 | +0.20 ± 0.13 | +10.8 ± 7.3 | +8.6 ± 5.7 | +1.24 ± 0.52 | 0.30/0.37 | 0.31/0.39 | **+1.76** | **-5.49** | -12.14 |
| **`IPL12` NPT ($P=42$)** | 0.780–1.080 | **+0.61 ± 0.10** | **+0.54 ± 0.08** | **+30.1 ± 5.3** | **+25.1 ± 3.9** | +0.71 ± 0.30 | 0.49/0.59 | 0.44/0.53 | **-16.09** | -1.77 | +1.09 |
| **`IPL12` NPT ($P=84$)** | 1.358–1.724 | **+0.69 ± 0.12** | **+0.65 ± 0.11** | **+39.0 ± 6.6** | **+34.8 ± 5.7** | +1.02 ± 0.26 | 0.59/0.66 | 0.58/0.66 | **-16.57** | -12.54 | +1.47 |
| **`IPL18` NVT ($\rho=1.20$)** | 1.250–1.580 | +0.29 ± 0.57 | +0.33 ± 0.63 | +11.9 ± 21.2 | +19.1 ± 32.3 | -1.86 ± 1.99 | 0.23/0.14 | 0.20/0.12 | **+1.17** | **-5.21** | +20.54 |
| **`IPL18` NPT ($P=50$)** | 1.280–1.660 | +0.73 ± 0.18 | +0.62 ± 0.17 | **+27.8 ± 6.7** | **+34.2 ± 9.1** | +0.32 ± 0.44 | 0.61/0.49 | 0.60/0.48 | **-32.63** | **+11.21** | +12.59 |

$^\dagger$Cohesive $P=0$ isobars sit outside the dense isomorph regime and report exact $s_c = s_c^{\rm harm}$.

### 3.2 Like-for-Like Constant-Pressure vs Constant-Volume Hypothesis Tests (Table 2a, Strictly $\tau_\alpha \ge 3$)

All figures below match `analyze_all.py` and `master_results.json` identically:

| Like-for-Like Group | Metric | Weighted Mean | $\chi^2$ (dof) | $p$-value | Birge $\sqrt{\chi^2/\text{dof}}$ | Range |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **NPT (7 unique paths)** | $\mathcal{R}_{\ln}(G_{\rm IS}, s_c)$ | **0.604 ± 0.036** | 12.62 (6) | **0.049** | 1.45 | 0.520 to 1.021 |
| **NPT (7 unique paths)** | $\mathcal{R}_{\ln}(G_{\rm IS}, s_c^{\rm harm})$ | **0.587 ± 0.035** | 11.97 (6) | **0.063** | 1.41 | 0.520 to 0.981 |
| **NPT (7 unique paths)** | $\mathcal{K}_G(G_{\rm IS}, s_c)$ | 16.51 ± 0.97 | **24.59 (6)** | **$4.1\times 10^{-4}$** | 2.02 | 13.98 to 38.23 |
| **NPT (7 unique paths)** | $\mathcal{K}_G(G_{\rm IS}, s_c^{\rm harm})$ | 16.57 ± 0.96 | **24.34 (6)** | **$4.5\times 10^{-4}$** | 2.01 | 13.98 to 37.10 |
| **NPT (7 unique paths)** | $\mathcal{R}_{\ln}(G_{\rm SF}, s_c)$ | 0.240 ± 0.095 | **24.74 (6)** | **$3.8\times 10^{-4}$** | 2.03 | -0.356 to 1.109 |
| **NPT (7 unique paths)** | $\mathcal{K}_G(G_{\rm SF}, s_c)$ | 2.66 ± 2.26 | **32.74 (6)** | **$1.2\times 10^{-5}$** | 2.34 | -7.96 to 28.26 |
| **NPT ($P>0$, 5 unique)** | $\mathcal{R}_{\ln}(G_{\rm IS}, s_c)$ | **0.760 ± 0.072** | 5.25 (4) | **0.263** | 1.15 | 0.614 to 1.021 |
| **NPT ($P>0$, 5 unique)** | $\mathcal{R}_{\ln}(G_{\rm IS}, s_c^{\rm harm})$ | **0.672 ± 0.064** | 8.34 (4) | **0.080** | 1.44 | 0.544 to 0.981 |
| **NPT ($P>0$, 5 unique)** | $\mathcal{K}_G(G_{\rm IS}, s_c)$ | 28.65 ± 2.71 | 1.21 (4) | 0.876 | 0.55 | 26.42 to 38.23 |
| **NPT ($P>0$, 5 unique)** | $\mathcal{K}_G(G_{\rm IS}, s_c^{\rm harm})$ | 27.52 ± 2.54 | 2.20 (4) | 0.699 | 0.74 | 25.07 to 37.10 |
| **NPT ($P>0$, 5 unique)** | $\mathcal{R}_{\ln}(G_{\rm SF}, s_c)$ | 0.648 ± 0.150 | 11.08 (4) | 0.026 | 1.66 | -0.356 to 1.109 |
| **NPT ($P>0$, 5 unique)** | $\mathcal{K}_G(G_{\rm SF}, s_c)$ | 16.79 ± 4.15 | 12.31 (4) | 0.015 | 1.75 | -7.53 to 28.26 |
| **NVT (5 paths)** | $\mathcal{R}_{\ln}(G_{\rm IS}, s_c)$ | **0.056 ± 0.080** | 8.62 (4) | **0.071** | 1.47 | -0.353 to 0.309 |
| **NVT (5 paths)** | $\mathcal{R}_{\ln}(G_{\rm IS}, s_c^{\rm harm})$ | **0.068 ± 0.075** | 8.34 (4) | **0.080** | 1.44 | -0.375 to 0.334 |
| **NVT (5 paths)** | $\mathcal{K}_G(G_{\rm IS}, s_c)$ | 1.58 ± 2.72 | 8.57 (4) | 0.073 | 1.46 | -10.74 to 11.91 |
| **NVT (5 paths)** | $\mathcal{K}_G(G_{\rm IS}, s_c^{\rm harm})$ | 2.24 ± 2.62 | 8.30 (4) | 0.081 | 1.44 | -11.83 to 19.09 |
| **NVT (5 paths)** | $\mathcal{R}_{\ln}(G_{\rm SF}, s_c)$ | -0.307 ± 0.258 | 12.35 (4) | 0.015 | 1.76 | -1.862 to 1.240 |
| **NVT (5 paths)** | $\mathcal{K}_G(G_{\rm SF}, s_c)$ | -12.18 ± 7.38 | 11.26 (4) | 0.024 | 1.68 | -63.86 to 44.76 |

**Pooled-group contrasts, leave-one-path-out (LOO) jackknife, and stricter $\tau_\alpha \ge 5.0$ robustness checks (`analyze_all.py`):**
- *Pooled contrasts:* $\mathcal{K}_G(G_{\rm IS}, s_c)$ separates cohesive $P=0$ (`14.73 ± 1.04`) from compressed $P>0$ (`28.65 ± 2.71`) at **$z = +4.79$** ($s_c^{\rm harm}$: $z = +4.66$), and NPT from NVT (`1.58 ± 2.72`) at $z = +5.17$; $\mathcal{R}_{\ln}(G_{\rm IS}, s_c)$ separates NPT (`0.604 ± 0.036`) from NVT (`0.056 ± 0.080`) at $z = +6.24$ and rejects unity $\mathcal{R}_{\ln}=1$ at $z = -10.9$ (all 7; $z = -11.7$ under $s_c^{\rm harm}$) and $z = -3.3$ (compressed 5; $z = -5.2$ under $s_c^{\rm harm}$).
- *LOO jackknife on `NPT_unique_7`:* Removing any single isobar still rejects $\mathcal{K}_G(G_{\rm IS})$ constancy ($\chi^2 \in [17.84, 22.97]$, 5 dof, $p \in [3.4\times 10^{-4}, 3.15\times 10^{-3}]$ under $s_c$; $\chi^2 \in [19.20, 22.61]$, $p \le 1.76\times 10^{-3}$ under $s_c^{\rm harm}$), whereas removing either `KA_LJ P=0` or `WAHN P=5` moves $\mathcal{R}_{\ln}(G_{\rm IS}, s_c)$ to $p = 0.21$.
- *Stricter $\tau_\alpha \ge 5.0$ cut (all 13 paths retain $\ge 4$ points):* `NPT_unique_7`: $\mathcal{R}_{\ln}(G_{\rm IS}, s_c)$ weighted mean `0.647 ± 0.049` ($\chi^2 = 9.00$, $p = 0.173$; $s_c^{\rm harm}$: $\chi^2 = 7.47$, $p = 0.279$); $\mathcal{K}_G(G_{\rm IS}, s_c)$ rejects constancy at **$\chi^2 = 17.85$ ($p = 6.6\times 10^{-3}$)** ($s_c^{\rm harm}$: $\chi^2 = 17.67$, $p = 7.1\times 10^{-3}$). `NPT_posP_5`: $\mathcal{R}_{\ln}$ `0.901 ± 0.105` ($\chi^2 = 1.11$, $p = 0.89$); $\mathcal{K}_G$ `30.5 ± 3.7` ($\chi^2 = 4.11$, $p = 0.39$). `NVT_all_5`: $\mathcal{R}_{\ln}$ `0.135 ± 0.102` ($\chi^2 = 9.13$, $p = 0.058$).

### 3.3 Elasticity-Definition Sensitivity, `IPL12` Scaling Control (Table 2c), Theorem 2 (Table 3) & Spectral Audit

- **Elasticity-definition sensitivity (`G_IS` vs `G_SF` vs `G_pl_acf` vs `G_fluct`):** Over the narrow clearly supercooled windows ($\tau_\alpha \ge 3$), $G_{\rm SF}(t_{\rm pl})$ exhibits strong sensitivity to the moving Cesàro averaging time $t_{\rm pl}(\tau_\alpha)$, producing noisy or negative apparent slopes on several paths (`KA_LJ NVT`, `KA_WCA NVT`, `KA_WCA P=10`, `WAHN P=0`), whereas direct stress-ACF `G_pl_acf` gives $\mathcal{R}_{\ln}^{\rm harm} \in [+0.16, +5.02]$ across NPT paths (noisy at fixed $t_{\rm pl}$) and in-basin `G_fluct` gives `+1.58` (`KA_LJ NVT`), `+3.01` (`KA_LJ P=10`), `+6.08` (`KA_WCA NVT`), `+5.55` (`KA_WCA P=10`), `+3.18` (`WAHN NVT`), `+1.77` (`WAHN P=5`). Because $G_{\rm IS}$ avoids finite-time plateau ambiguity completely, our headline tests rest on exact athermal $G_{\rm IS}$ while reporting all finite-$T$ estimators transparently.
- **`IPL12` Pressure-Scaling Control ($P=42$ vs $P=84$, Table 2c):** For untruncated IPL($n$), Theorem 1.3 is exact. For our simulated $C^2$-smoothed `IPL12` with fixed bare cutoff $r_c = 2.0\sigma$, doubling $P = 42 \to 84$ shifts $r_c \rho^{1/3}$ by $2^{1/15}$, producing a small $+0.4\%$ energy shift removed completely by our scaled-cutoff diagnostic (`rc = 1.909683`). Both the 5-point supercooled window ($T_{42} \in [0.78, 1.08]$) and full 7-point window ($T_{42} \in [0.78, 1.30]$) pass pointwise and ratio checks:

| $T_{42}$ | $\rho_{42}$ vs $\rho_{84}/2^{1/5}$ | $G_{\rm IS}/P$ ($P=42$ vs $P=84$, $z$) | $s_c^{\rm harm}$ ($P=42$ vs $P=84$, $z$) | $s_c$ ($P=42$ vs $P=84$, $z$) | $P=84$ scaled-$r_c$ ($G_{\rm IS}/P$, $s_c$) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0.78 | 1.2018 / 1.2015 | 0.665±0.021 vs 0.679±0.010 ($z=-0.63$) | 0.408 / 0.390 ($+1.01$) | 0.391 / 0.372 ($+0.96$) | 0.709, 0.378 |
| 0.84 | 1.1976 / 1.1967 | 0.643±0.009 vs 0.650±0.011 ($z=-0.47$) | 0.427 / 0.456 ($-2.00$) | 0.405 / 0.434 ($-1.76$) | 0.636, 0.405 |
| 0.91 | 1.1932 / 1.1919 | 0.595±0.016 vs 0.569±0.015 ($z=+1.21$) | 0.464 / 0.496 ($-1.99$) | 0.436 / 0.468 ($-1.68$) | 0.574, 0.471 |
| 0.99 | 1.1866 / 1.1861 | 0.548±0.017 vs 0.565±0.021 ($z=-0.63$) | 0.527 / 0.552 ($-1.73$) | 0.491 / 0.516 ($-1.30$) | 0.562, 0.507 |
| 1.08 | 1.1799 / 1.1797 | 0.545±0.011 vs 0.533±0.012 ($z=+0.75$) | 0.594 / 0.591 ($+0.16$) | 0.547 / 0.544 ($+0.13$) | 0.463, 0.555 |
| 1.18 | 1.1729 / 1.1728 | 0.479±0.017 vs 0.492±0.017 ($z=-0.54$) | 0.627 / 0.639 ($-0.77$) | 0.566 / 0.578 ($-0.46$) | 0.534, 0.583 |
| 1.30 | 1.1644 / 1.1647 | 0.483±0.015 vs 0.490±0.015 ($z=-0.35$) | 0.680 / 0.670 ($+0.58$) | 0.598 / 0.588 ($+0.29$) | 0.506, 0.618 |

Pointwise agreement: 5 supercooled pts $G_{\rm IS}/P$ $\chi^2 = 3.02$ ($p = 0.70$), $s_c$ $\chi^2 = 8.55$ ($p = 0.13$); all 7 pts $G_{\rm IS}/P$ $\chi^2 = 3.44$ ($p = 0.84$), $s_c^{\rm harm}$ $\chi^2 = 12.93$ ($p = 0.07$), $s_c$ $\chi^2 = 8.84$ ($p = 0.26$). Window ratios agree within $1\sigma$: supercooled $\tau_\alpha \ge 3$ ($\mathcal{R}_{\ln} = 0.61 \pm 0.10$ vs $0.69 \pm 0.12$, $z=+0.5$; 5-pt matched `0.69 ± 0.08`; $\mathcal{R}_{\ln}^{\rm harm} = 0.54 \pm 0.08$ vs $0.65 \pm 0.11$, $z=+0.8$; $\mathcal{K}_G = 30.1 \pm 5.3$ vs $39.0 \pm 6.6$, $z=+1.0$) and full 7-point ($\mathcal{R}_{\ln} = 0.74 \pm 0.08$ vs $0.78 \pm 0.08$; $\mathcal{R}_{\ln}^{\rm harm} = 0.65 \pm 0.06$ vs $0.72 \pm 0.06$).

- **Theorem 2 Isobaric–Isochoric Gap Verification (Table 3, Strictly $\tau_\alpha \ge 3$):**

| Model | $\gamma$ | $\alpha_P T$ | Pred Gap [$s_c$] | Obs $\Delta\mathcal{R}_{\ln}^{s_c}(G_{\rm IS})$ | Pred Gap [$s_c^{\rm harm}$] | Obs $\Delta\mathcal{R}_{\ln}^{s_c^{\rm harm}}(G_{\rm IS})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `KA_LJ` | 5.16 | 0.111 | **+0.64** | **+0.91 ± 0.30** | **+0.60** | **+0.86 ± 0.27** |
| `KA_WCA` | 5.16 | 0.110 | **+0.77** | **+1.27 ± 0.27** | **+0.81** | **+1.35 ± 0.29** |
| `WAHN` | 5.00 | 0.147 | **+0.62** | **+0.71 ± 0.27** | **+0.60** | **+0.69 ± 0.26** |
| `IPL12` | 4.00 | 0.056 | **+0.26** | **+0.38 ± 0.19** | **+0.23** | **+0.35 ± 0.16** |
| `IPL18` | 6.00 | 0.086 | **+0.49** | **+0.43 ± 0.60** | **+0.42** | **+0.29 ± 0.65** |

- **Spectral Soft-Mode Audit (Table 4, Strictly $\tau_\alpha \ge 3$):** Across all 13 paths, the lowest 2.5%–14.6% of Hessian modes carry **21.1%–47.7%** of total $G_{\rm NA}^{\rm IS}$ while contributing near-zero or opposite sign to $\Delta\langle N^{-1}\sum\ln\omega_\alpha\rangle$ (e.g., `KA_LJ NVT`: 3.3% modes carry 24.0% of $G_{\rm NA}^{\rm IS}$ while contributing $-0.001$ vs $+0.043$ total to $\Delta\langle\ln\omega\rangle$; `KA_LJ NPT P=10`: 2.5% modes carry 21.1% of $G_{\rm NA}^{\rm IS}$ while contributing opposite sign $+0.017$ vs $-0.171$; `KA_WCA NPT P=10`: 4.7% modes carry 28.6% while contributing opposite sign $+0.030$ vs $-0.211$; `IPL18 NPT P=50`: 10.5% modes carry 40.7% while contributing opposite sign $+0.081$ vs $-0.181$).

---

## Part IV: Convergence Verification ($N \in \{256, 500, 1000, 2000\}$, $\Delta t$, `ftol`, Cutoff)

Reproduced by `python3 print_convergence.py data` and `analyze_all.py`:
- **System size ($N = 256 \to 500 \to 1000 \to 2000$, `n_neg = 0` throughout):** At `KA_LJ NVT` ($\rho=1.20, T=0.56$), $G_{\rm IS} = 15.66 \pm 0.42$ ($N=256$), $16.07 \pm 0.42$ ($500$), $15.20 \pm 0.84$ ($1000$), $16.51 \pm 0.52$ ($2000$); $s_{\rm harm}$ shifts by $-0.049\,k_B$ from $N=256$ to $2000$, matching the exact $O(\ln N/N)$ COM Jacobian shift ($T$-independent).
- **Full-TI $N=500$ `KA_LJ NPT (P=10)` convergence check (legacy vs equilibrated PT + dense TI):**
  - *Legacy 3-point coarse-TI run (`conv/KA_LJ_NPT_P10_N500_summary.csv`):* On $T \in [0.62, 0.98]$ (3 temperatures: `0.62, 0.75, 0.98`), this legacy run gave **$\mathcal{R}_{\ln}(G_{\rm IS}, s_c) = 0.65 \pm 0.10$** ($\mathcal{R}_{\ln}^{\rm harm} = 0.58 \pm 0.08$) and **$\mathcal{K}_G(G_{\rm IS}, s_c) = 23.4 \pm 3.1$** (vs `1.15 ± 0.17` and `31.1 ± 4.5` in the earlier wide-window $N=256$ run). Its coldest fitted state ($T=0.62$) had no measured $\tau_\alpha$ (`tau_alpha = 0`), PT swap acceptance was `0`, and it omitted the intermediate TI nodes $T=1.25$ and $T=2.60$, causing a `-0.08 k_B` PCHIP quadrature shift in $s_{\rm tot}$ despite matching $N=256$'s $h_{\rm tot}(T)$ to `0.003–0.006`.
  - *Upgraded equilibrated PT + dense-TI $N=500$ run (`conv/KA_LJ_NPT_P10_N500_eq_summary.csv`):* Running $N=500$ with a 6-replica supercooled PT ladder (`swap_acc = 0.09–0.13`, $Q_6 \le 0.039$, finite $\tau_\alpha \in [3.8, 61.2]$ across all 5 supercooled points $T \in [0.62, 0.78]$, including $\tau_\alpha = 47.9$ at $T=0.62$) plus the full dense TI leg (`0.98, 1.25, 1.70, 2.60, 4.00`) eliminates the discrepancy completely: on the matched supercooled window $T \in [0.62, 0.78]$, $N=500$ yields **$\mathcal{R}_{\ln}(G_{\rm IS}, s_c) = 0.89 \pm 0.19$** ($\mathcal{R}_{\ln}^{\rm harm} = 0.84 \pm 0.18$), **$\mathcal{K}_G(G_{\rm IS}, s_c) = 34.5 \pm 7.0$**, $\partial G_{\rm Born}^{\rm IS}/\partial T = -40.38$, and flat $de_{\rm IS}/dT = +0.035$, matching $N=256$ (`0.97 ± 0.27`, `0.92 ± 0.24`, `38.2 ± 10.2`, `-40.76`, `+0.02`) within $0.3\sigma$. Even on the wide $T \in [0.62, 0.98]$ window, the dense-TI $N=500$ run gives $\mathcal{R}_{\ln} = 1.12 \pm 0.12$ ($\mathcal{R}_{\ln}^{\rm harm} = 1.00 \pm 0.09$) and $\mathcal{K}_G = 28.8 \pm 2.7$, matching the earlier $N=256$ values (`1.15 ± 0.17`, `1.00 ± 0.13`, `31.1 ± 4.5`).
- **Timestep, quench tolerance, smoothing, and cutoff:** $\Delta t \in \{0.002, 0.004, 0.006\}$ (`KA_LJ` $T=0.64$) agrees within statistical uncertainty; `ftol` $\in \{10^{-9}, 10^{-11}, 10^{-13}\}$ is identical to 6 significant digits; `KA_LJ` $C^2$ vs `KA_LJ_SF` $C^1$ gives $G_{\rm IS} = 15.66$ vs $16.74$; `IPL6` $N=500$ $r_c = 2.5 \to 3.2$ moves $G_{\rm Born}^{\rm IS}/(1.2\rho e_{\rm IS})$ from $1.240 \to 1.103$ toward the untruncated IPL6 identity $1.000$.

---

## Part V: Scope, Limitations, What Remains Open, and Literature Context

- **Exact Scope:** Theorems 1–3 hold for classical smooth pair-potential (and untruncated IPL / Roskilde-simple) fluids in $d$ dimensions. Our numerical findings hold for 5 verified amorphous classical 3D binary isotropic pair-potential models over their clearly supercooled equilibrium windows ($\tau_\alpha \in [3.0, 162.5]$ LJ units, 69/69 verified states).
- **Still Open:** (1) Whether $\mathcal{R}_{\ln}(G_{\rm IS})$ develops significant material-dependence across constant-pressure glass formers at higher statistical precision or deeper supercooling approaching laboratory $T_g$ ($\tau_\alpha \sim 10^{14}\tau_0$); (2) directional/covalent network glass formers ($\text{SiO}_2$, $\text{GeO}_2$) where $\alpha_P \approx 0$ or negative and 3-body angular stiffness enters $G_{\rm Born}^{\rm IS}$; (3) high-molecular-weight polymers with intramolecular chain rigidity; and (4) quantum vibrational effects below the Debye temperature.
- **Primary Limitations:** Standard MD + Parallel Tempering accesses $\tau_\alpha \lesssim 1.6\times 10^2$ LJ units rather than laboratory $T_g$; at the coldest replica of `WAHN P=0` ($\tau_\alpha \approx 129$), single-replica $t_{\rm eq}/\tau_\alpha \approx 0.8$ relies on healthy PT replica exchange (`swap_acc = 0.21–0.32`) verified by independent starts and stationarity; finite-$T$ stress-fluctuation $G_{\rm SF}(t_{\rm pl})$ shows Cesàro window-length ambiguity over narrow supercooled windows; and binary 80:20 `IPL6` crystallizes ($Q_6 > 0.10\text{--}0.34$) before reaching an equilibrated supercooled window.
- **Sources:** Novikov & Sokolov (*Entropy* 24(8), 1101, 2022), Pica Ciamarra, Dyre, Lerner & Wyart (`arXiv:2603.05209`), Buchenau (`arXiv:2101.10980`), Yan, Düring & Wyart (*PNAS* 110, 6307, 2013), Pazmiño Betancourt, Hanakata, Starr & Douglas (*PNAS* 112, 2966, 2015), Sciortino, Kob & Tartaglia (*PRL* 83, 3214, 1999), Wittmer, Xu, Polińska, Weysser & Baschnagel (*JCP* 138, 12A533, 2013).
- **Files:** `solution.md`, `README.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`, `verify_theorems.py`, `glass_engine.cpp`, `run_production.sh`, `merge_runs.py`, `analyze_all.py`, `print_convergence.py`, `reproduce.sh`, `master_results.json`, and `data/` (including `data/indep_runs/` and `data/conv/`).
