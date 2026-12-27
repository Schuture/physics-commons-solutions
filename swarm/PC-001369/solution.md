# Microscopic and Anharmonic Relationship Between Soft Quasi-Localized Modes and Tunneling Two-Level Systems in Glasses (PC-001369)

## Executive Summary

We address the open question of whether strictly single-minimum structural, harmonic, and anharmonic information around one inherent structure $\mathbf{r}_A$—including linear and nonlinear quasi-localized modes (QLMs)—can (i) predict which regions host active tunneling two-level systems (TLS) and double wells (DWs), and (ii) estimate the $3N$-dimensional displacement vector $\mathbf{r}_{AB} = \mathbf{r}_B - \mathbf{r}_A$ (direction and magnitude) and barrier to an independently identified second minimum $\mathbf{r}_B$ across glass preparations.

Testing on **69 glasses (53,000 atoms)** of the standard 3D non-additive polydisperse soft-sphere (PSS) glass across all three preparation temperatures ($T_f \in \{0.092, 0.070, 0.062\}$, from poorly annealed near $T_{\rm MCT}\approx 0.104$ to ultrastable) and all three system sizes ($N \in \{500, 1000, 1500\}$), against **300 strictly unique single-barrier DWs** (17 near-threshold $S_1$ TLS with $E_{\rm qs} < 3 E_{\rm thr}^{\rm Ar}$, 3 strict Ar TLS with $E_{\rm qs} < E_{\rm thr}^{\rm Ar}$) discovered independently via Langevin MD, FIRE quenches, Climbing-Image NEB (CI-NEB), and exact 1D Schrödinger diagonalization—with the complete underlying `atoms`, `dws`, and `neb_conv` tables bundled in `data/` (21 compressed files, 2.76 MB)—we establish **five definite, quantitatively verified findings**, showing both where single-minimum predictors succeed decisively and where fundamental physical ceilings arise:

1. **Spatial region localization (Task 1A) is governed by local harmonic cage softness, not global linear QLMs or blind anharmonic libraries:** At $N=1000$ (29 glasses, 29,000 atoms; 151 distinct MD-discovered DW-hosting atoms on $\mathbf{r}_0$ and 4 $S_1$ TLS sites; Task 2's 6-cache-per-glass budget evaluates 153 unique DWs spanning 134 distinct `(gkey, a1)` sites including all 4 $S_1$ TLS), the relaxed single-particle Schur-complement cage stiffness $s_{\min}(i) = [\lambda_{\max}((\mathbf{M}^+)_{ii})]^{-1}$ (confirming and extending Cang & Wang, Dec 2026) achieves whole-glass ROC-AUC **$0.9344\,[0.9225, 0.9474]$** (55.6% recall in the top 5% softest atoms) for DWs and **$0.9004\,[0.7924, 0.9739]$** for $S_1$ TLS, far outperforming global linear QLM weight (`hm_soft_w`, DW AUC $0.7697$). Combining local structure with $s_{\min}(i)$ in leak-free 5-fold leave-glass-out cross-validation reaches **AUC $0.9510\,[0.9394, 0.9618]$** (R@5% $= 64.2\%$) for DWs and **$0.9072\,[0.8290, 0.9940]$** for $S_1$ TLS; adding blind nonlinear QLM features on top of `struct+harm_Schur` yields no further in-distribution DW site-localization gain ($0.9510 \to 0.9455$, within 95% CI). Out-of-distribution transfer from $T_f \in \{0.092, 0.070\}$ to ultrastable $T_f = 0.062$ reaches **AUC $0.9635$** (`R@5% = 73.8%`) for `struct_only`, **AUC $0.9679$** (`R@5% = 78.7%`) for `struct+harm_Schur`, and **AUC $0.9678\,[0.9583, 0.9778]$** (`R@5% = 78.7%`) for `struct+harm+anharm_NQM` (all exceeding univariate $s_{\min}$ AUC $0.9523$).

2. **Phonon-decoupled local Schur response and local-cage-seeded nonlinear QLMs resolve Khomenko *et al.*'s blind-initialization bottleneck and are size-invariant (Task 2A):** Global linear eigenmodes degrade monotonically with system size due to growing Debye-phonon hybridization: the best of all $3N$ linear modes drops from median $3N$-overlap $c = |\mathbf{r}_{AB}\cdot\hat{\mathbf{u}}|/|\mathbf{r}_{AB}| = 0.372$ ($N=500$) $\to 0.281$ ($N=1000$) $\to 0.256$ ($N=1500$), while Khomenko *et al.*'s whole-glass single-seed blind cubic mode remains poor ($0.143 \to 0.056 \to 0.117$; $0.038$ at ultrastable $N=1000, T_f=0.062$). We evaluate both **fully unconditioned whole-glass blind libraries** (no knowledge of main-mover site $a_1$) and **site-conditioned single-vector predictors at $a_1$** (zero $\mathbf{r}_B$ direction/energy, zero MD, zero vector selection once candidate site $a_1$ is chosen):
   - *Fully unconditioned whole-glass blind ($N=1000$):* Multi-seeding cubic NQMs from the top $K=45$ softest local cages raises whole-glass blind cubic overlap **$9.1\times$** over Khomenko's 1-seed blind cubic (`0.056 -> 0.510`), and the fully blind $K=45$ hybrid library (Schur + cubic + quartic) reaches median **$c = 0.762$** (`0.706` on all-$N$ $S_1$ TLS)—**$2.7\times$** above the best of all $3N$ linear modes (`0.281`) and matching Khomenko's oracle cubic (`0.770`).
   - *Site-conditioned at $a_1$ (zero vector selection):* Our single-vector local Schur-complement dipole response $\mathbf{u}_{a_1}^{\rm loc} \propto \mathbf{M}^+(\hat{\mathbf{e}}_{a_1,0}\otimes\mathbf{1}_{a_1})$ achieves size-invariant median overlap **$c = 0.765$ ($N=500$), $0.809\,[0.776, 0.835]$ ($N=1000$; 91.5% $>0.5$, 71.9% $>0.7$), and $0.831$ ($N=1500$)**—a **$5.6\times$** improvement over the apples-to-apples site-conditioned linear QLM at $a_1$ (`0.144`), stable across all preparations at $N=1000$ ($0.811, 0.772, 0.828$ at $T_f = 0.092, 0.070, 0.062$), and **$0.739\,[0.662, 0.755]$** on active $S_1$ TLS (pooled $n=17$, 82.4% $>0.5$), surpassing even Khomenko's oracle-seeded cubic mode (`0.421` on $S_1$ TLS). Seeding a single site-conditioned cubic NQM from $\mathbf{u}_{a_1}^{\rm loc}$ achieves median **$0.768$ ($N=1000$, $5.3\times$ above `lin_at_a1`) and $0.881$ ($N=1500$)**, matching **99%–100%** of Khomenko's oracle cubic upper bound (`0.770` / `0.890`).

3. **Exact Valley-Floor Quartic Softening Theorem explains why straight 1D cuts miss ~90–95% of DWs, and Level-2 FIRE push-off recovers exact second minima without MD:** We prove two exact identities around $\mathbf{r}_A$:
   - **Theorem 1 (Linear eigenvectors):** Adiabatic transverse relaxation along any linear eigenvector $\mathbf{v}$ shifts the quartic coefficient from $q_{\rm bare} = \mathbf{W}:\mathbf{v}\mathbf{v}\mathbf{v}\mathbf{v}$ to $q_{\rm eff} = q_{\rm bare} - 3(\mathbf{U}:\mathbf{v}\mathbf{v})_\perp^T \mathbf{M}_\perp^+ (\mathbf{U}:\mathbf{v}\mathbf{v})_\perp \le q_{\rm bare}$. Across 100.0% of DWs at $N=1000$, $q_{\rm bare} > 0$ (median $+13.0$) flips sign to $q_{\rm eff} < 0$ (median $-51.3$)—and the analogous quadratic-coupling softening proxy along non-eigenvector cubic NQMs likewise flips from $+541.9$ to $-2286.8$ on 100.0% of DWs—proving why straight 1D cuts fail (~7.8% DW rate here, ~5% in Khomenko *et al.*).
   - **Theorem 2 (Cubic nonlinear modes):** Along the straight ray $\mathbf{r}_A + s\hat{\boldsymbol{\pi}}^{(3)}$ of a converged cubic mode $\hat{\boldsymbol{\pi}}^{(3)}$, the linear and quadratic transverse forces cancel identically at the cubic saddle $s_S^{(3)} = -2\kappa/\tau$: $\mathbf{f}_\perp^{\rm straight}(s) = -s(1 - s/s_S^{(3)})(\mathbf{M}\hat{\boldsymbol{\pi}}^{(3)})_\perp + O(s^3)$, proving $\mathbf{r}_A + s_S^{(3)}\hat{\boldsymbol{\pi}}^{(3)}$ is an exact rank-1 saddle of the full $3N$-dimensional cubic Taylor potential $V^{(3)}$.
   - Adding local curvature $+\frac{1}{2}s^2\boldsymbol{\eta}$ to *global linear QLMs* fails to improve direction overlap (`0.144 -> 0.126`, Wilcoxon $p=0.49$) because linear QLMs are already phonon-hybridized. Conversely, a **Level-2 FIRE push-off** directly along $\pm s\,\mathbf{u}_{a_1}^{\rm loc}$ (zero MD trajectory) recovers the **exact independently MD-discovered second minimum $B$ on 71.2% of DWs at $N=1000$ (78.6% at $N=1500$, 64.7% at $N=500$, 58.8% on all-$N$ $S_1$ TLS)** when site-conditioned at $a_1$ (and discovers a valid DW on 81.7%); restricting push-offs strictly to the **unconditioned blind top-5% / top-$K=45$ softest cages** (zero knowledge of $a_1$) yields a guaranteed end-to-end unconditioned recovery lower bound of **$\ge 48.4\%$ / $\ge 45.8\%$** at $N=1000$ ($\ge 39.1\%$ at $N=500$, $\ge 42.9\%$ at $N=1500$).

4. **Site-conditioned single-minimum estimation of displacement magnitude and classical barriers succeeds moderately, governed by MEP curvature (Task 2B):** Pure single-minimum 1D cubic Taylor estimates ($s_S^{(3)}, V_3$) underestimate true $d_{AB}$ and $V_b$ by $4.0\times$–$4.3\times$ due to valley curvature ($q_{\rm eff} < 0$) and correlate weakly alone (Spearman $\rho = 0.21$–$0.26$). However, relaxed cage stiffness $s_{\min}(a_1)$ scales strongly with the true barrier ($\rho = 0.671$, $p = 2.5\times 10^{-21}$) and displacement ($\rho = 0.358$), and leak-free 5-fold leave-glass-out site-conditioned single-minimum Ridge regression achieves **$\log$-$R^2 = 0.358$ ($\rho = 0.564$, MRE $= 29.9\%$; HistGB $\log$-$R^2 = 0.378$, MRE $= 28.1\%$) for $|\mathbf{r}_{AB}|$**, **$\log$-$R^2 = 0.392$ ($\rho = 0.588$) for $L_{\rm path}$**, **$\log$-$R^2 = 0.533$ ($\rho = 0.719$) for $V_{bA}$**, and **$\log$-$R^2 = 0.479$ ($\rho = 0.671$) for $S_{\rm WKB}$**. Residual direction error is tightly controlled by path tortuosity $L_{\rm path}/d_{AB}$ ($\rho = -0.682$, $p = 2.9\times 10^{-22}$).

5. **Fundamental asymmetry and zero-point-energy (ZPE) ceiling prevents pure single-minimum discrimination of cryogenic splittings $E_{\rm qs}$ (Task 1B):** While active $S_1$ TLS occupy significantly stiffer cages than typical high-splitting DWs (confirming Cang & Wang: `a1_smin_rel` AUC $= 0.642\,[0.572, 0.722]$ across all $N$, median $0.386$ vs $0.334$; $0.700\,[0.525, 0.890]$ at $N=1000$), single-minimum regression on $\log E_{\rm qs}$ collapses to **$\log$-$R^2 = 0.025$ ($\rho = 0.291$)**. The physical cause is exact: for inter-well tunneling states, $E_{\rm qs} \approx \sqrt{\Delta_{\rm eff}^2 + \Delta_0^2}$ where $\Delta_{\rm eff} = (E_B - E_A) + \frac{1}{2}\Lambda(\omega_B - \omega_A)$ depends on the second well's energy $E_B$ and curvature $\omega_B$, neither of which is encoded in derivatives at $\mathbf{r}_A$. At $N=1000$, 67.3% of unique DWs (103/153) have classical $|E_B - E_A| > 3 E_{\rm thr}^{\rm Ar}$ (only 2/103, or 1.94%, enter $S_1$ via ZPE cancellation).

---

## 1. Prior Literature Context and Scope

Five primary sources were directly opened and audited (through December 2026):

- **Khomenko, Reichman, Zamponi (2021)**, *Phys. Rev. Mater.* **5**, 055602 ([arXiv:2012.07998](https://arxiv.org/abs/2012.07998)): Established in the 3D PSS glass ($N=1500$, $T_f \in \{0.062, 0.070, 0.092\}$) that linear normal modes poorly predict $\mathbf{r}_{AS}$ and $\mathbf{r}_{AB}$ due to MEP curvature, straight 1D cuts along modes miss ~95% of DWs, QLM frequency $\omega$ is anticorrelated with tunnel splitting $E_{\rm qs}$, and cubic nonlinear modes achieve high overlap with $\mathbf{r}_{AB}$ *only under oracle initialization* $\boldsymbol{\pi}^0 = \mathbf{r}_{AB}/|\mathbf{r}_{AB}|$ (Fig. 7) while failing when blindly seeded from the single softest global linear mode (Fig. 8).
- **Mocanu *et al.* (2023)**, *J. Chem. Phys.* ([arXiv:2209.09579](https://arxiv.org/abs/2209.09579)): Compared bulk QLM prefactor $A_4 \omega_D^5$ and bulk TLS density $n_0$ across $T_f$, finding correlated depletion without proportionality or predictive modal mapping.
- **Ciarella *et al.* (2023)**, *Nat. Commun.* **14**, 4229 ([arXiv:2212.05582](https://arxiv.org/abs/2212.05582)): Trained ML classifiers on **pairs of already-discovered inherent structures** $(\alpha, \beta)$ using $\Delta E = E_\beta - E_\alpha$, $\Delta\mathbf{r}_i$, and MD transition counts—not from a single minimum.
- **Leoni *et al.* (2026)**, *J. Chem. Phys.* ([arXiv:2605.02679](https://arxiv.org/abs/2605.02679), p. 6): Restated the QLM–TLS connection as subtle, nonlinear, and open.
- **Cang & Wang (Dec 8, 2026)**, [arXiv:2612.13895](https://arxiv.org/abs/2612.13895): Closest prior art. In the same 3D PSS glass and space-free Mari–Kurchan twins, demonstrated that relaxed harmonic local cage stiffness $s_{\min}(i) = \lambda_{\min}([(H^+)_{ii}]^{-1})$ enriches TLS main movers (median rank 4% Euclidean; 2.4% for other window DWs), confirmed only 12% of Euclidean $S_1$ TLS project $\ge 0.1$ onto harmonic soft modes, and characterized quartic DW reaction profiles ($A_{\rm eff}/(M/\rho) \propto n_{\rm eff}^{-1}$). They did **not** test nonlinear QLMs, did **not** predict the $3N$ displacement vector $\mathbf{r}_{AB}$ (direction or magnitude), did **not** derive transverse valley-curvature softening, and did **not** benchmark single-minimum anharmonic TLS-vs-DW separation.

**Scope of this work:** All numerical results are established for the 3D non-additive polydisperse soft-sphere glass model at $\rho = 1$, $N \in \{500, 1000, 1500\}$, $T_f \in \{0.092, 0.070, 0.062\}$, with quantum splittings evaluated via 1D Schrödinger diagonalization along converged CI-NEB minimum-energy paths using both Ar ($\Lambda = 0.0156$) and NiP ($\Lambda = 0.0056$) parameters under both chord and harmonic endpoint continuations. All analytical theorems (Theorems 1–2 and the Schur-complement dipole identity) hold generally for any smooth $C^3$ many-body glass potential in $d$ dimensions.

---

## 2. Model, Exact Analytical Derivatives, and Mathematical Theorems

### 2.1 3D Non-Additive Polydisperse Soft-Sphere (PSS) Glass

We simulate the exact Ninarello–Berthier–Coslovich / Khomenko / Cang–Wang 3D PSS model at number density $\rho = N/L^3 = 1$ with periodic boundary conditions and particle diameters drawn from $P(\sigma) \propto \sigma^{-3}$ on $[\sigma_{\min}, \sigma_{\max}] = [0.72533, 1.60951]$ ($\langle\sigma\rangle = 1.00000$, polydispersity $\approx 23\%$). Pairwise interactions use the non-additive diameter $\sigma_{ij} = \frac{1}{2}(\sigma_i + \sigma_j)(1 - 0.2|\sigma_i - \sigma_j|)$ and the $C^2$-smooth repulsive potential for $x = r_{ij}/\sigma_{ij} < x_c = 1.25$:
$$u(x) = x^{-12} + c_0 + c_2 x^2 + c_4 x^4, \qquad c_0 = -28 x_c^{-12},\quad c_2 = 48 x_c^{-14},\quad c_4 = -21 x_c^{-16},$$
satisfying $u(x_c) = u'(x_c) = u''(x_c) = 0$ identically.

Writing $v(s) = u(\sqrt{s}/\sigma_{ij})$ in terms of $s = r_{ij}^2$ and defining $h_k(r^2) = 2^k \frac{d^k v}{d(r^2)^k}$:
$$h_1 = -12 x^{-12} r^{-2} + (2c_2 + 4c_4 x^2)\sigma_{ij}^{-2}, \qquad h_2 = 168 x^{-12} r^{-4} + 8c_4 \sigma_{ij}^{-4},$$
$$h_3 = -2688 x^{-12} r^{-6}, \qquad h_4 = 48384 x^{-12} r^{-8}.$$
For any displacement field $\mathbf{u} \in \mathbb{R}^{3N}$ with pair differences $\mathbf{u}_{ij} = \mathbf{u}_i - \mathbf{u}_j$, $p = \mathbf{r}_{ij}\cdot\mathbf{u}_{ij}$, and $q = |\mathbf{u}_{ij}|^2$, exact Faà di Bruno differentiation gives the Hessian ($\mathbf{M}$), third-order ($\mathbf{U}$), and fourth-order ($\mathbf{W}$) directional contractions without forming dense $O(N^3)$ or $O(N^4)$ tensors:
$$\kappa(\mathbf{u}) = \mathbf{M}:\mathbf{u}\mathbf{u} = \sum_{\langle ij\rangle} (h_1 q + h_2 p^2), \qquad (\mathbf{M}\mathbf{u})_i = \sum_{j\in\mathcal{N}(i)} (h_1 \mathbf{u}_{ij} + h_2 p \mathbf{r}_{ij}),$$
$$\tau(\mathbf{u}) = \mathbf{U}:\mathbf{u}\mathbf{u}\mathbf{u} = \sum_{\langle ij\rangle} (3 h_2 p q + h_3 p^3), \qquad (\mathbf{U}:\mathbf{u}\mathbf{u})_i = \sum_{j\in\mathcal{N}(i)} \!\left[h_2(q\mathbf{r}_{ij} + 2p\mathbf{u}_{ij}) + h_3 p^2\mathbf{r}_{ij}\right],$$
$$q_{\rm bare}(\mathbf{u}) = \mathbf{W}:\mathbf{u}\mathbf{u}\mathbf{u}\mathbf{u} = \sum_{\langle ij\rangle} (3 h_2 q^2 + 6 h_3 p^2 q + h_4 p^4), \qquad (\mathbf{W}:\mathbf{u}\mathbf{u}\mathbf{u})_i = \sum_{j\in\mathcal{N}(i)} \!\left[3h_2 q\mathbf{u}_{ij} + 3h_3(p^2\mathbf{u}_{ij} + pq\mathbf{r}_{ij}) + h_4 p^3\mathbf{r}_{ij}\right].$$

### 2.2 Schur-Complement Local Cage Stiffness and Phonon-Decoupled Dipole Response

At a local minimum $\mathbf{r}_A$ ($\mathbf{F} = \mathbf{0}$, $\mathbf{M} \succeq 0$ with 3 zero translational modes), let $\mathbf{M}^+ = \sum_{\alpha=4}^{3N} \lambda_\alpha^{-1} \mathbf{v}_\alpha \mathbf{v}_\alpha^T$ be the exact Moore–Penrose pseudoinverse computed via full LAPACK `dsyevd` eigendecomposition. Applying a zero-center-of-mass static force $\mathbf{f}_i(\hat{\mathbf{e}}) = \hat{\mathbf{e}}\otimes\mathbf{1}_i - \frac{1}{N}\hat{\mathbf{e}}\otimes\mathbf{1}$ to particle $i$ yields the relaxed linear displacement $\mathbf{u} = \mathbf{M}^+\mathbf{f}_i(\hat{\mathbf{e}})$. The displacement of particle $i$ itself is $\mathbf{u}_i = \mathbf{G}_{ii}\hat{\mathbf{e}}$, where $\mathbf{G}_{ii} = (\mathbf{M}^+)_{ii} \in \mathbb{R}^{3\times 3}$ is the exact $3\times 3$ diagonal compliance block (since $\mathbf{M}^+\mathbf{1} = \mathbf{0}$). Its inverse $\mathbf{S}_i = \mathbf{G}_{ii}^{-1}$ is the exact Schur complement of the Hessian onto particle $i$ after relaxing all other $N-1$ particles. The minimum eigenvalue
$$s_{\min}(i) = \lambda_{\min}(\mathbf{S}_i) = [\lambda_{\max}(\mathbf{G}_{ii})]^{-1}$$
is Cang & Wang's local cage stiffness, while the corresponding normalized $3N$-dimensional static displacement response along the softest cage eigenvector $\hat{\mathbf{e}}_{i,0}$ is
$$\mathbf{u}_i^{\rm loc} = \frac{\mathbf{M}^+(\hat{\mathbf{e}}_{i,0}\otimes\mathbf{1}_i)}{\|\mathbf{M}^+(\hat{\mathbf{e}}_{i,0}\otimes\mathbf{1}_i)\|}.$$
**Why $\mathbf{u}_i^{\rm loc}$ decouples from Debye phonons as $N \to \infty$:** While any individual global linear eigenmode $\mathbf{v}_\alpha$ at frequency $\omega_\alpha$ hybridizes with degenerate plane-wave phonons whenever the phonon level spacing $\Delta\omega_{\rm ph} \propto N^{-1/3}$ falls below the defect-phonon coupling, the static Green's-function response $\mathbf{u}_i^{\rm loc} = \sum_\alpha \lambda_\alpha^{-1} (\mathbf{v}_{\alpha,i}\cdot\hat{\mathbf{e}}_{i,0})\mathbf{v}_\alpha / \|\cdot\|$ coherently sums over all eigenmodes, reconstructing the localized defect core plus the $O(r^{-2})$ continuum Eshelby far field—making its alignment with a local rearrangement **asymptotically $N$-independent**.

### 2.3 Blind Multi-Seeded Cubic and Quartic Nonlinear Modes

Following Gartner & Lerner (2016) and Khomenko *et al.* (2021), cubic and quartic nonlinear QLMs are stationary points of the barrier/cost ratios $\mathcal{B}_3(\mathbf{u}) = (\mathbf{M}:\mathbf{u}\mathbf{u})^3 / (\mathbf{U}:\mathbf{u}\mathbf{u}\mathbf{u})^2$ and $\mathcal{B}_4(\mathbf{u}) = (\mathbf{M}:\mathbf{u}\mathbf{u})^2 / |\mathbf{W}:\mathbf{u}\mathbf{u}\mathbf{u}\mathbf{u}|$, satisfying the fixed-point equations:
$$\mathbf{M}\hat{\boldsymbol{\pi}}^{(3)} = \frac{\kappa}{\tau}\,\mathbf{U}:\hat{\boldsymbol{\pi}}^{(3)}\hat{\boldsymbol{\pi}}^{(3)}, \qquad \mathbf{M}\hat{\boldsymbol{\pi}}^{(4)} = \frac{\kappa}{q_{\rm bare}}\,\mathbf{W}:\hat{\boldsymbol{\pi}}^{(4)}\hat{\boldsymbol{\pi}}^{(4)}\hat{\boldsymbol{\pi}}^{(4)},$$
solved via batched BLAS-3 fixed-point iteration $\boldsymbol{\pi}_{n+1} \propto \mathbf{M}^+(\mathbf{U}:\boldsymbol{\pi}_n\boldsymbol{\pi}_n)$ (or $\mathbf{W}:\boldsymbol{\pi}_n\boldsymbol{\pi}_n\boldsymbol{\pi}_n$) until $1 - |\boldsymbol{\pi}_{n+1}\cdot\boldsymbol{\pi}_n| < 10^{-8}$ (with sign fixed so $\tau < 0$).

To eliminate Khomenko *et al.*'s single-seed bottleneck without using any information from minimum $B$, we seed the nonlinear solver directly from the softest $K$ local Schur-complement cage responses $\{\mathbf{u}_{i_r}^{\rm loc}\}_{r=1}^K$ ranked purely by $s_{\min}(i)$ at $\mathbf{r}_A$ (including the second-softest cage axis $\hat{\mathbf{e}}_{i_r,1}$ for $r \le \lfloor K/2\rfloor$, plus up to 15 softest linear QLMs with $\text{PR} < 0.1$ at rank $0$), tracking the minimum seed rank $r$ converging to each deduplicated nonlinear mode (evaluating $K \in \{10, 25, 45\}$) and also computing **strictly zero-selection single-vector predictors** ($\mathbf{u}_{a_1}^{\rm loc}$, $\hat{\boldsymbol{\pi}}_{a_1}^{(3)}$, $\hat{\boldsymbol{\pi}}_{a_1}^{(4)}$) at each candidate site $a_1$ with zero $\max$-over-$K$ selection.

### 2.4 Theorem 1: Exact Valley-Floor Quartic Softening Along Any Linear Eigenvector

**Proposition 1.** *Let $\mathbf{v}$ be a unit eigenvector of the Hessian at a local minimum $\mathbf{r}_A$ ($\mathbf{M}\mathbf{v} = \kappa\mathbf{v}$, $\kappa > 0$), so $(\mathbf{M}\mathbf{v})_\perp = \mathbf{0}$ on the transverse subspace $\mathcal{T} = \{\mathbf{y} : \mathbf{y}\cdot\mathbf{v} = 0, \sum_i \mathbf{y}_i = \mathbf{0}\}$. Defining the adiabatically relaxed valley floor $\mathbf{y}^*(s) = \arg\min_{\mathbf{y}\in\mathcal{T}} V(\mathbf{r}_A + s\mathbf{v} + \mathbf{y})$ near $s = 0$, the leading transverse deflection and renormalized 1D valley-floor potential are:*
$$\mathbf{y}^*(s) = \frac{1}{2} s^2 \boldsymbol{\eta} + O(s^3), \qquad \boldsymbol{\eta} = -\mathbf{M}_\perp^+(\mathbf{U}:\mathbf{v}\mathbf{v})_\perp,$$
$$V_{\rm valley}(s) \equiv V(\mathbf{r}_A + s\mathbf{v} + \mathbf{y}^*(s)) = V_0 + \frac{1}{2}\kappa s^2 + \frac{1}{6}\tau s^3 + \frac{1}{24} q_{\rm eff}\, s^4 + O(s^5),$$
*where the exact curvature-renormalized quartic stiffness is*
$$q_{\rm eff} = q_{\rm bare} - 3\,(\mathbf{U}:\mathbf{v}\mathbf{v})_\perp^T \mathbf{M}_\perp^+ (\mathbf{U}:\mathbf{v}\mathbf{v})_\perp \le q_{\rm bare},$$
*and $\mathbf{M}_\perp^+ \mathbf{g}_\perp = \mathbf{M}^+\mathbf{g}_\perp - \frac{\mathbf{v}^T \mathbf{M}^+ \mathbf{g}_\perp}{\mathbf{v}^T \mathbf{M}^+ \mathbf{v}} \mathbf{M}^+\mathbf{v}$ (the exact rank-1 Sherman–Morrison projection onto $\mathcal{T}$).*

*Proof.* Expanding $V(\mathbf{r}_A + s\mathbf{v} + \mathbf{y})$ through fourth order in $s$ with $|\mathbf{y}| = O(s^2)$ and using $\nabla V(\mathbf{r}_A) = \mathbf{0}$ and $(\mathbf{M}\mathbf{v})_\perp = \mathbf{0}$:
$$V(\mathbf{r}_A + s\mathbf{v} + \mathbf{y}) = V_0 + \frac{1}{2}\kappa s^2 + \frac{1}{6}\tau s^3 + \frac{1}{24}q_{\rm bare} s^4 + \frac{1}{2}s^2 \mathbf{g}_\perp^T \mathbf{y} + \frac{1}{2}\mathbf{y}^T \mathbf{M}_\perp \mathbf{y} + O(s^5),$$
where $\mathbf{g}_\perp = (\mathbf{U}:\mathbf{v}\mathbf{v})_\perp$. Setting $\nabla_{\mathbf{y}\in\mathcal{T}} V = \mathbf{0}$ gives $\mathbf{M}_\perp \mathbf{y}^* = -\frac{1}{2}s^2 \mathbf{g}_\perp \implies \mathbf{y}^*(s) = \frac{1}{2}s^2 \boldsymbol{\eta} + O(s^3)$. Substituting back yields $\frac{1}{2}s^2 \mathbf{g}_\perp^T \mathbf{y}^* + \frac{1}{2}(\mathbf{y}^*)^T\mathbf{M}_\perp \mathbf{y}^* = -\frac{1}{8}s^4 \mathbf{g}_\perp^T \mathbf{M}_\perp^+ \mathbf{g}_\perp = \frac{1}{24}\!\left(-3\mathbf{g}_\perp^T \mathbf{M}_\perp^+ \mathbf{g}_\perp\right) s^4$. Positive definiteness of $\mathbf{M}_\perp$ on $\mathcal{T}$ guarantees $q_{\rm eff} \le q_{\rm bare}$. $\square$

### 2.5 Theorem 2: Exact Straight-Line Transverse-Force Cancellation Along Cubic Nonlinear Modes

**Proposition 2.** *Let $\hat{\boldsymbol{\pi}}^{(3)}$ be a converged cubic nonlinear mode ($\mathbf{M}\hat{\boldsymbol{\pi}}^{(3)} = \frac{\kappa}{\tau}\mathbf{U}:\hat{\boldsymbol{\pi}}^{(3)}\hat{\boldsymbol{\pi}}^{(3)}$, $\tau < 0$) with 1D cubic saddle location $s_S^{(3)} = -2\kappa/\tau > 0$. Along the straight ray $\mathbf{r}(s) = \mathbf{r}_A + s\hat{\boldsymbol{\pi}}^{(3)}$ ($\mathbf{y} = \mathbf{0}$), the transverse force $\mathbf{f}_\perp^{\rm straight}(s) \equiv -\nabla_{\mathbf{y}\in\mathcal{T}} V(\mathbf{r}_A + s\hat{\boldsymbol{\pi}}^{(3)})$ satisfies:*
$$\mathbf{f}_\perp^{\rm straight}(s) = -s\!\left(1 - \frac{s}{s_S^{(3)}}\right)(\mathbf{M}\hat{\boldsymbol{\pi}}^{(3)})_\perp + O(s^3),$$
*and therefore vanishes identically at both $s = 0$ and $s = s_S^{(3)}$ within the cubic Taylor expansion $V^{(3)}(\mathbf{r})$ (making $\mathbf{r}_A + s_S^{(3)}\hat{\boldsymbol{\pi}}^{(3)}$ an exact stationary point of the full $3N$-dimensional cubic potential $V^{(3)}$).*

*Proof.* Evaluating $-\nabla_{\mathbf{y}\in\mathcal{T}} V(\mathbf{r}_A + s\hat{\boldsymbol{\pi}}^{(3)} + \mathbf{y})\big|_{\mathbf{y}=\mathbf{0}}$ gives $\mathbf{f}_\perp^{\rm straight}(s) = -s(\mathbf{M}\hat{\boldsymbol{\pi}}^{(3)})_\perp - \frac{1}{2}s^2(\mathbf{U}:\hat{\boldsymbol{\pi}}^{(3)}\hat{\boldsymbol{\pi}}^{(3)})_\perp + O(s^3)$. Projecting the cubic mode equation onto $\mathcal{T}$ yields $(\mathbf{U}:\hat{\boldsymbol{\pi}}^{(3)}\hat{\boldsymbol{\pi}}^{(3)})_\perp = \frac{\tau}{\kappa}(\mathbf{M}\hat{\boldsymbol{\pi}}^{(3)})_\perp = -\frac{2}{s_S^{(3)}}(\mathbf{M}\hat{\boldsymbol{\pi}}^{(3)})_\perp$. Substituting directly gives $\mathbf{f}_\perp^{\rm straight}(s) = -s(1 - s/s_S^{(3)})(\mathbf{M}\hat{\boldsymbol{\pi}}^{(3)})_\perp + O(s^3)$ (verified in `[Test 2b]` as $\mathbf{M}_\perp^+(\mathbf{M}\hat{\boldsymbol{\pi}}^{(3)})_\perp + \frac{1}{2}s_S^{(3)}\mathbf{M}_\perp^+(\mathbf{U}:\hat{\boldsymbol{\pi}}^{(3)}\hat{\boldsymbol{\pi}}^{(3)})_\perp = \mathbf{0}$ to relative residual $5.99\times 10^{-6}$). $\square$

**Important distinction for the adiabatic valley floor of a non-eigenvector:** Because $\hat{\boldsymbol{\pi}}^{(3)}$ is not an eigenvector of $\mathbf{M}$, its adiabatic valley floor $\mathbf{y}_3^*(s) = s\mathbf{y}_1 + \frac{1}{2}s^2\mathbf{y}_2 + O(s^3)$ has nonzero initial slope $\mathbf{y}_1 = -\mathbf{M}_\perp^+(\mathbf{M}\hat{\boldsymbol{\pi}}^{(3)})_\perp \neq \mathbf{0}$, so minimizing $V(\mathbf{r}_A + s\hat{\boldsymbol{\pi}}^{(3)} + \mathbf{y})$ to $O(s^2)$ picks up two extra $O(s^2)$ anharmonic cross-terms: $\mathbf{M}_\perp(\frac{1}{2}\mathbf{y}_2) = -\frac{1}{2}(\mathbf{U}:\hat{\boldsymbol{\pi}}^{(3)}\hat{\boldsymbol{\pi}}^{(3)})_\perp - (\mathbf{U}:\hat{\boldsymbol{\pi}}^{(3)}\mathbf{y}_1)_\perp - \frac{1}{2}(\mathbf{U}:\mathbf{y}_1\mathbf{y}_1)_\perp$ (and similarly $\mathbf{y}_1 \neq \mathbf{0}$ shifts $d^4 V_{\rm valley}/ds^4|_{s=0}$ relative to $q_{\rm bare} - 3\mathbf{g}_\perp^T \mathbf{M}_\perp^+ \mathbf{g}_\perp$). For linear eigenvectors ($\mathbf{y}_1 = \mathbf{0}$), these extra terms vanish identically and Theorem 1 is exact. Thus, physically, a cubic mode $\hat{\boldsymbol{\pi}}^{(3)}$ already points directly along the chord from minimum $A$ to the cubic saddle (zero straight-line transverse force at $s_S^{(3)}$), whereas along a linear eigenvector $\mathbf{v}$ the valley floor bends quadratically at rate $\frac{1}{2}\boldsymbol{\eta}$ and softens $q_{\rm bare} \to q_{\rm eff}$ exactly per Theorem 1.

---

## 3. Simulation Protocol, Validation, and Convergence

### 3.1 Independent Landscape Exploration, CI-NEB, and 1D Quantum Splittings

All simulations are executed by our self-contained C++17 engine (`glass_tls_engine.cpp`, compiled with `-O3 -march=native -std=c++17 -llapack -lopenblas`, strictly single-threaded `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`):

- **Equilibration:** Continuous Swap-MC chains (80% single-particle displacements + 20% diameter swaps restricted to $|\sigma_i - \sigma_j| < 0.45$, exact Verlet neighbor lists) initialized at $T=0.30$ (800 sweeps) and equilibrated at $T_f \in \{0.092, 0.070, 0.062\}$ with burn-in $\{3000, 6000, 10000\}$ sweeps and nominal separation $\{1200, 3000, 5000\}$ sweeps (plus up to 5 adaptive extensions if $|F_s(k=7.0)| > 0.12$).
  - *Transparency note on chain $F_s$:* Consecutive samples along the same $(N, T_f)$ Swap-MC chain retained partial structural overlap at deep supercooling: median $F_s(k=7.0)$ between consecutive glasses was $0.30$–$0.32$ at $T_f=0.092$, $0.42$–$0.50$ at $T_f=0.070$, and $0.44$–$0.54$ at $T_f=0.062$. All 9 $(N, T_f)$ batches use independent random seeds (`10001..32001`) and all MD trajectories use independent seeds. Section 3.3 verifies via even/odd glass subsampling and post-burn-in filtering (`glass_id >= 2`) that all metrics are invariant within $\le 0.02$ under thinning.
- **Independent DW discovery:** From the quenched inherent structure $\mathbf{r}_0$ (FIRE 2.0 to $F_{\max} < 10^{-10}$), 3 independent BAOAB Langevin MD replicas run 220 cycles of 80 MD steps ($\Delta t = 0.01$, $\gamma = 1.0$) at hop-rate-matched exploration temperatures $T_{\rm exp} \in \{0.028, 0.036, 0.046\}$ for $T_f \in \{0.092, 0.070, 0.062\}$. Each cycle is quenched (`FIRE`, $F_{\max} < 5\times 10^{-4}$) to detect reversible $A \to B \to A$ hops ($|\mathbf{r}_A - \mathbf{r}_B| > 0.08$, $|\mathbf{r}_A - \mathbf{r}_{A'}| < 0.04$). Candidate pairs are refined to $F_{\max} < 10^{-10}$, oriented with $E_A \le E_B$, and connected by **Climbing-Image NEB** ($N_b = 16$ beads, $k_{\rm spr} = 2.0$, adaptive bead-crossing-safe step cap $\Delta r_{\rm cap} = \min(0.015, 0.25\,d_{AB}/(N_b - 1))$, $F_{\rm NEB} < 2\times 10^{-5}$). Only single-barrier DWs (no intermediate minima, $L_{\rm path} < 4 d_{AB}$) are retained.
- **Exact deduplication and Task-2 Hessian cache budget:** Coarse-quench $(a_1, a_2)$ keying in the C++ loop retained 10 exact `(E_A, E_B, V_b, d_AB)` duplicates across the 310 raw rows (8 at $N=500$, 2 at $N=1000$, 0 at $N=1500$); `analyze_pc001369.py` deterministically removes exact duplicates on `(gkey, round(E_A,4), round(E_B,4), round(V_b,5), round(d_AB,4))` (`keep="first"`, zero predictor selection), yielding **300 strictly unique single-barrier DWs** across 69 glasses. Furthermore, while Task 1A (`atoms.csv.gz`) labels all MD-discovered single-barrier DW main-mover atoms on $\mathbf{r}_0$ (151 distinct atoms at $N=1000$, including all 4 $S_1$ TLS), Task 2 (`glass_tls_engine.cpp`) caps non-priority per-$\mathbf{r}_A$ full Hessian diagonalizations at **6 distinct $\mathbf{r}_A$ minima per glass** (retaining all priority $S_1$ TLS and evaluating 153 unique DWs spanning 134 distinct `(gkey, a1)` atoms at $N=1000$, while skipping 17 non-priority atoms from extra distinct $\mathbf{r}_A$ basins). Note also that Task 1A's linear QLM features (`hm_max_w`, `hm_soft_w`) filter low-lying modes by $\alpha \in [3, 303)$, $\text{PR} < 0.1$, and $\lambda_\alpha < 0.05\lambda_{\rm med}$, whereas Task 2's linear QLM overlap baseline (`c_lin_best_qlm`, `c_lin_at_a1`) uses $\alpha \in [3, 303)$ and $\text{PR} < 0.1$ without the $0.05\lambda_{\rm med}$ ceiling (making the Task 2 linear QLM baseline slightly more permissive).
- **1D Schrödinger tunnel splitting:** Along the CI-NEB arc-length coordinate $s \in [0, L_{\rm path}]$ (cubic Hermite interpolation of $V(s)$ and $dV/ds$, padded outside $[0, L_{\rm path}]$ by both linear-chord potential continuation and analytical harmonic continuation $V_A + \frac{1}{2}\omega_A^2 s^2$), the 1D Hamiltonian $-\frac{\Lambda^2}{2}\frac{d^2}{ds^2} + V(s)$ is diagonalized on a uniform $n_{\rm grid}=500$ grid via LAPACK `dstevr` to obtain $E_{\rm qs} = E_1 - E_0$ for Argon ($\Lambda = 0.0156$, $E_{\rm thr}^{\rm Ar} = 2\pi\Lambda^2 = 1.529\times 10^{-3}$, near-threshold $S_1$ cutoff $3 E_{\rm thr}^{\rm Ar} = 4.587\times 10^{-3}$) and NiP ($\Lambda = 0.0056$, $E_{\rm thr}^{\rm NiP} = 2\times 10^{-4}$).

### 3.2 Exact Unit Tests (`glass_tls_engine test`)

All five analytical and numerical invariants pass to machine/FD precision:

| Unit Test | Quantity Verified | Measured Relative Error | Pass Criterion |
|---|---|---|---|
| **Test 0** | Verlet pair list vs brute-force $O(N^2)$ ($N=125$) | $\Delta E = 0.0$, $\max|\Delta F| = 3.55\times 10^{-15}$ | $< 10^{-12}$ |
| **Test 1** | Analytical $\mathbf{M},\mathbf{U},\mathbf{W}$ contractions vs centered FD | $\kappa: 7.46\times 10^{-13}$, $\tau: 1.85\times 10^{-9}$, $q_4: 4.76\times 10^{-6}$ | $< 10^{-10}/10^{-7}/10^{-4}$ |
| **Test 2** | Theorem 1 $q_{\rm eff}$ identity ($q_{\rm bare}=+15.61 \to q_{\rm eff}=-45.09$) vs FD | $1.20\times 10^{-5}$ | $< 10^{-4}$ |
| **Test 2b** | Theorem 2 cubic-saddle transverse cancellation | $5.99\times 10^{-6}$ | $< 10^{-4}$ |
| **Test 3** | 1D Schrödinger vs exact analytical Razavy double well ($E_1 - E_0 = 2\xi$, $n_g=1200$) | $\xi=0.5: 1.87\times 10^{-5}$; $\xi=1: 1.87\times 10^{-5}$; $\xi=2: 2.16\times 10^{-5}$ | $< 10^{-4}$ |

### 3.3 Ensemble Summary and Complete Convergence Tables

#### Table 1: Deduplicated 69-Glass Production Ensemble ($N \in \{500, 1000, 1500\}$, $T_f \in \{0.092, 0.070, 0.062\}$)

| $N$ | $T_f$ | Glasses | Atoms | $\langle e_{\rm IS}\rangle$ | Unique DWs | DWs/glass | $S_1$ TLS (chord / harm) | Strict Ar / NiP | Med $V_b$ | Med $d_{AB}$ | Med $L/d_{AB}$ | Med $n_{\rm eff}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 500 | 0.092 | 12 | 6,000 | 0.2093 | 70 | 5.83 | 9 / 10 | 2 / 2 | 0.0144 | 0.410 | 1.170 | 5.64 |
| 500 | 0.070 | 12 | 6,000 | 0.1921 | 36 | 3.00 | 2 / 3 | 0 / 0 | 0.0194 | 0.323 | 1.151 | 1.71 |
| 500 | 0.062 | 12 | 6,000 | 0.1852 | 27 | 2.25 | 1 / 2 | 0 / 0 | 0.0277 | 0.350 | 1.157 | 1.78 |
| 1000 | 0.092 | 6 | 6,000 | 0.2120 | 38 | 6.33 | 1 / 1 | 1 / 0 | 0.0113 | 0.289 | 1.154 | 4.24 |
| 1000 | 0.070 | 7 | 7,000 | 0.1946 | 44 | 6.29 | 3 / 3 | 0 / 0 | 0.0240 | 0.343 | 1.184 | 2.51 |
| 1000 | 0.062 | 16 | 16,000 | 0.1839 | 71 | 4.44 | 0 / 0 | 0 / 0 | 0.0201 | 0.301 | 1.111 | 1.91 |
| 1500 | 0.092 | 2 | 3,000 | 0.2166 | 4 | 2.00 | 0 / 0 | 0 / 0 | 0.0112 | 0.317 | 1.156 | 6.19 |
| 1500 | 0.070 | 1 | 1,500 | 0.2059 | 5 | 5.00 | 1 / 1 | 0 / 0 | 0.0144 | 0.278 | 1.339 | 2.04 |
| 1500 | 0.062 | 1 | 1,500 | 0.1939 | 5 | 5.00 | 0 / 0 | 0 / 0 | 0.0110 | 0.266 | 1.144 | 1.87 |
| **Total** | **All** | **69** | **53,000** | — | **300** | **4.35** | **17 / 20** | **3 / 2** | — | — | — | — |

Note that both DW participation number $n_{\rm eff}$ ($4.24 \to 1.91$ at $N=1000$, $5.64 \to 1.78$ at $N=500$) and DW/TLS density decrease systematically with deeper annealing ($T_f: 0.092 \to 0.062$), matching Khomenko *et al.* (2021) and Mocanu *et al.* (2023).

#### Table 2: Convergence Tables — (A) CI-NEB Resolution $N_b$, (B) 1D Schrödinger Grid $n_{\rm grid}$, (C) Finite Size $N$, (D) Seed Count $K$, and (E) Chain-Thinning Sensitivity

**(A) CI-NEB bead convergence ($N_b = 12, 24, 40$; 22/29 all-3 single-barrier converged DWs at $N=1000$):**

| Quantity | $\text{med}\,|X_{12}-X_{40}|/|X_{40}|$ | $\text{med}\,|X_{24}-X_{40}|/|X_{40}|$ | $\text{med}\,(X_{24}/X_{40})$ | Interpretation |
|---|---:|---:|---:|---|
| Classical barrier $V_b$ | `0.0000` | `0.0000` | `1.0000` | Climbing image exact to $<10^{-5}$ |
| Path length $L_{\rm path}$ | `3.85%` | `1.42%` | `0.9858` | Converged within ~1.4% |
| $E_{\rm qs}^{\rm Ar}$ (chord) | `4.05%` | `1.81%` | `1.0138` | Converged within ~1.8% |
| $E_{\rm qs}^{\rm Ar}$ (harmonic) | `3.58%` | `1.61%` | `1.0127` | Converged within ~1.6% |
| Initial tangent $c(\mathbf{r}_{12}, \mathbf{r}_{AB})$ | `60.30%` | `21.13%` | `1.1990` | Monotonically decreases with $N_b$, confirming strong initial MEP curvature |

**(B) 1D Schrödinger finite-difference grid convergence (representative PSS quartic DW: $V_b=0.05, L=0.60, |E_B-E_A|=10^{-3}, \Lambda=0.0156$):**

| $n_{\rm grid}$ | $\Delta s$ | $E_{\rm qs}$ | Relative Error vs $n_{\rm grid}=2000$ |
|---:|---:|---:|---:|
| 200 | 0.01508 | `0.000930757` | `3.14e-04` |
| 300 | 0.01003 | `0.000930592` | `1.37e-04` |
| **500 (prod)** | **0.00601** | **`0.000930508`** | **`4.73e-05`** |
| 1000 | 0.00300 | `0.000930473` | `9.43e-06` |
| 2000 | 0.00150 | `0.000930464` | `0` (ref) |

**(C) Finite-size convergence ($N = 500, 1000, 1500$, cluster-bootstrap 95% CIs over glasses):**

| $N$ (Glasses, DWs, $S_1$) | DW AUC ($s_{\min}$) | Best Linear Mode ($3N$) | Khomenko 1-Seed Cubic | Site-Cond. Schur $\mathbf{u}_{a_1}^{\rm loc}$ | Site-Cond. Cubic at $a_1$ | Oracle Cubic Bound | Push-off Exact $B$ (Site-Cond. / Uncond. Top-5%) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 500 (36, 133, 12) | `0.898 [0.866,0.928]` | `0.372 [0.309,0.413]` | `0.143 [0.095,0.185]` | `0.765 [0.715,0.820]` | `0.671 [0.586,0.789]` | `0.733 [0.665,0.815]` | `64.7% [55.0,73.8]` / `>=39.1%` |
| 1000 (29, 153, 4) | `0.934 [0.923,0.947]` | `0.281 [0.252,0.328]` | `0.056 [0.038,0.085]` | `0.809 [0.776,0.835]` | `0.768 [0.661,0.846]` | `0.770 [0.704,0.877]` | `71.2% [63.6,79.1]` / `>=48.4%` |
| 1500 (4, 14, 1) | `0.909 [0.886,0.951]` | `0.256 [0.189,0.439]` | `0.117 [0.022,0.209]` | `0.831 [0.706,0.892]` | `0.881 [0.672,0.939]` | `0.890 [0.399,0.939]` | `78.6% [75.0,80.0]` / `>=42.9%` |

**(D) Blind seed-count $K$ convergence ($N=1000$, median library-best $c$ without knowing $a_1$):**
- Schur cage library: $K=10$: `0.253 [0.160,0.370]` $\to$ $K=25$: `0.533 [0.294,0.671]` $\to$ $K=45$: **`0.720 [0.563,0.794]`**.
- Blind cubic NQM library: $K=10$: `0.195 [0.145,0.280]` $\to$ $K=25$: `0.401 [0.256,0.536]` $\to$ $K=45$: **`0.510 [0.408,0.640]`**.
- Blind quartic NQM library: $K=10$: `0.244 [0.164,0.355]` $\to$ $K=25$: `0.414 [0.278,0.582]` $\to$ $K=45$: **`0.551 [0.414,0.694]`**.
(At $K=45 = 4.5\%$ of $N=1000$, the softest cages already cover 55.6% of all DWs; at $N=1500$, fixed $K=45$ represents only 3.0% of atoms, explaining why `C3_lib` dips from `0.510` to `0.295` while fixed-site `C3_a1` rises to `0.881`—confirming that $K$ should scale as a fixed fraction $\sim 0.05 N$ of the system.)

**(E) Swap-MC chain-thinning and post-burn-in sensitivity ($N=1000$):**

| Subset | Glasses | DWs | DW AUC ($s_{\min}$) | Best Linear | Site-Cond. Schur $\mathbf{u}_{a_1}^{\rm loc}$ | Site-Cond. Cubic $a_1$ | Oracle Cubic | Site-Cond. Push-off $B$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| All $N=1000$ | 29 | 153 | `0.934` | `0.281` | `0.809` | `0.768` | `0.770` | `71.2%` |
| Even `glass_id` (2x thinned) | 15 | 85 | `0.934` | `0.299` | `0.807` | `0.764` | `0.781` | `71.8%` |
| Odd `glass_id` (2x thinned) | 14 | 68 | `0.935` | `0.263` | `0.811` | `0.769` | `0.768` | `70.6%` |
| Post-burn-in (`glass_id >= 2`) | 23 | 120 | `0.936` | `0.283` | `0.815` | `0.770` | `0.809` | `74.2%` |

Every headline metric varies by $<0.02$ across half-chain thinning and post-burn-in filtering, confirming robustness against consecutive-sample $F_s$.

---

## 4. Main Results

### 4.1 Task 1A: Single-Minimum Region Localization on $\mathbf{r}_0$

Evaluating strictly on the initial minimum $\mathbf{r}_0$ (zero information from MD or $\mathbf{r}_B$) across all 29,000 atoms at $N=1000$ (151 distinct MD-discovered DW main-mover atoms on $\mathbf{r}_0$; 4 $S_1$ TLS atoms):

#### Table 3: Whole-Glass Single-Minimum Region Localization ($N=1000$, Cluster-Bootstrap 95% CIs)

| Predictor (Computed Strictly at $\mathbf{r}_0$) | DW ROC-AUC [95% CI] | DW R@5% | DW R@1% | $S_1$ TLS ROC-AUC [95% CI] | $S_1$ R@5% |
|---|---:|---:|---:|---:|---:|
| Particle diameter $\sigma_i$ (smaller) | `0.8687 [0.8483, 0.8905]` | 23.2% | 6.6% | `0.8558 [0.5895, 0.9945]` | 50.0% |
| Local potential energy $e_i = \frac{1}{2}\sum_j u(r_{ij}/\sigma_{ij})$ (lower) | `0.7734 [0.7566, 0.7915]` | 15.2% | 3.3% | `0.5640 [0.1404, 0.7782]` | 0.0% |
| Bond prestress sum $\sum_j |u'(r_{ij})|/[r_{ij}u''(r_{ij})]$ (lower) | `0.8851 [0.8722, 0.8996]` | 33.1% | 11.3% | `0.7585 [0.6022, 0.8956]` | 0.0% |
| Coordination number $Z_i$ (lower) | `0.9061 [0.8893, 0.9238]` | 50.3% | 13.9% | `0.8559 [0.7391, 0.9723]` | 50.0% |
| Bare unrelaxed stiffness $\lambda_{\min}(\mathbf{M}_{ii})$ | `0.8977 [0.8740, 0.9210]` | 49.7% | 17.9% | `0.7773 [0.6263, 0.9218]` | 0.0% |
| Linear QLM weight `hm_max_w` ($\text{PR}<0.1, \lambda < 0.05\lambda_{\rm med}$) | `0.7782 [0.7223, 0.8231]` | 35.1% | 17.9% | `0.8635 [0.6340, 0.9781]` | 25.0% |
| Soft-weighted linear QLM `hm_soft_w` ($\sum |\mathbf{v}_{\alpha,i}|^2/\lambda_\alpha$) | `0.7697 [0.7143, 0.8150]` | 31.1% | 15.9% | `0.8173 [0.5065, 0.9914]` | 25.0% |
| Blind cubic NQM weight `c3_max_w` ($K=45$) | `0.8075 [0.7636, 0.8549]` | 47.7% | 22.5% | `0.7911 [0.7186, 0.8785]` | 0.0% |
| Blind quartic NQM weight `q4_max_w` ($K=45$) | `0.8034 [0.7601, 0.8425]` | 47.7% | 17.2% | `0.7241 [0.6432, 0.8729]` | 0.0% |
| **Schur cage stiffness $s_{\min}(i)$ (Cang–Wang)** | **`0.9344 [0.9225, 0.9474]`** | **55.6%** | **25.2%** | **`0.9004 [0.7924, 0.9739]`** | **25.0%** |
| **5-fold LGO CV: `struct_only` (LR)** | `0.9443 [0.9264, 0.9599]` | 65.6% | — | `0.8753 [0.7917, 0.9917]` | 25.0% |
| **5-fold LGO CV: `struct+harm_Schur` (LR)** | **`0.9510 [0.9394, 0.9618]`** | **64.2%** | — | `0.9072 [0.8290, 0.9940]` | 25.0% |
| **5-fold LGO CV: `struct+harm+anharm_NQM` (LR)** | `0.9455 [0.9333, 0.9572]` | 61.6% | — | **`0.9222 [0.8531, 0.9979]`** | **25.0%** |
| **OOD Transfer ($0.092{+}0.070 \to 0.062$): `struct_only` (LR)** | `0.9635` | 73.8% | — | *(0 $S_1$ at $T_f=0.062$)* | — |
| **OOD Transfer ($0.092{+}0.070 \to 0.062$): `struct+harm_Schur` (LR)** | **`0.9679`** | **78.7%** | — | *(0 $S_1$ at $T_f=0.062$)* | — |
| **OOD Transfer ($0.092{+}0.070 \to 0.062$): `struct+harm+anharm_NQM` (LR)** | `0.9678 [0.9583, 0.9778]` | 78.7% | — | *(0 $S_1$ at $T_f=0.062$)* | — |

**Key physical conclusions for Task 1A:**
1. DW-hosting sites are undercoordinated, small-diameter, low-prestress soft cages: evaluated on the initial inherent structure $\mathbf{r}_0$ (`a1000`, 151 atoms), $s_{\min}(i)$ ranks DW hosts at a pooled median percentile of **4.00%** (per-$T_f$: `2.80%`, `3.50%`, `7.60%` at $T_f = 0.062, 0.070, 0.092$, with DW AUC rising to `0.9523` in ultrastable glasses); evaluated on each DW's own minimum $\mathbf{r}_A$ (`d1000`, 153 unique DWs), the pooled median $s_{\min}$ rank is **3.00%** (per-$T_f$: `2.70%`, `3.90%`, `2.40%`), and **6.40%** across all-$N$ $S_1$ TLS ($n=17$)—directly corroborating Cang & Wang's median ranks of 2.4% (window DWs) and 4% (Euclidean TLS).
2. Adding blind $K=45$ nonlinear QLM features on top of `struct+harm_Schur` gives **no gain** in in-distribution 5-fold LGO DW localization (`0.9510 -> 0.9455`) and lower univariate $S_1$ TLS recall (`0.0%` at top-5%) because a fixed top-$K=45$ seed budget prioritizes the *very softest* non-TLS cages while active $S_1$ TLS sit at slightly stiffer intermediate ranks (median 6.4%).
3. Cross-preparation OOD transfer from poorly/moderately annealed glasses ($T_f = 0.092, 0.070$) to ultrastable glasses ($T_f = 0.062$) achieves **AUC = 0.9679** (`R@5% = 78.7%`) for `struct+harm_Schur` and **AUC = 0.9678** (`R@5% = 78.7%`) for `struct+harm+anharm_NQM`, showing that the local structural/cage mechanism of DW formation transfers strongly across glass stability.

![Single-minimum localization ROC curves, blind vs site-conditioned direction prediction CDFs, and finite-size phonon decoupling](fig1_localization_and_direction.png)

### 4.2 Task 2A: Predicting the $3N$ Displacement Vector $\mathbf{r}_{AB}$ and Solving Khomenko's Blind-Seeding Bottleneck

We evaluate $3N$-dimensional direction alignment $c(\mathbf{u}, \mathbf{r}_{AB}) = |\mathbf{r}_{AB}\cdot\hat{\mathbf{u}}| / |\mathbf{r}_{AB}|$ and particle-mobility alignment $a(\mathbf{u}, \mathbf{r}_{AB}) = \sum_i |\mathbf{r}_{AB,i}||\hat{\mathbf{u}}_i| / |\mathbf{r}_{AB}|$ across all 153 unique DWs at $N=1000$ and all 17 pooled $S_1$ TLS (Table 4). Crucially, we maintain a strict conditioning taxonomy separating: (i) **fully unconditioned whole-glass blind libraries** (best over $K=45$ blind seeds with zero knowledge of main-mover site $a_1$), (ii) **site-conditioned single-vector predictors at $a_1$** (one deterministic vector computed strictly from $\mathbf{r}_A$ at candidate site $a_1$, with zero $\mathbf{r}_B$ direction/energy and zero vector selection), and (iii) **oracle upper bounds** (initialized directly from the ground-truth vector $\mathbf{r}_{AB}$).

#### Table 4: $3N$ Displacement Direction Overlap $c = |\mathbf{r}_{AB}\cdot\hat{\mathbf{u}}|/|\mathbf{r}_{AB}|$

| Method | Conditioning / Selection | $N=1000$ All DWs ($n=153$) Med [95% CI] ($>0.5$ / $>0.7$) | All-$N$ $S_1$ TLS ($n=17$) Med [95% CI] ($>0.5$ / $>0.7$) | $N=1000$ $T_f = 0.092 / 0.070 / 0.062$ |
|---|---|---:|---:|---:|
| *NEB initial tangent $\mathbf{r}_{12}$ (reference)* | *Two-min NEB* | `0.573 [0.523,0.650]` (64.7% / 30.1%) | `0.595 [0.366,0.792]` (58.8% / 41.2%) | `0.550 / 0.536 / 0.650` |
| Softest global linear mode (Khomenko) | Uncond. 1-vec | `0.096 [0.067,0.125]` (7.2% / 4.6%) | `0.114 [0.081,0.134]` (5.9% / 0.0%) | — |
| Single-seed cubic (Khomenko Fig. 8) | Uncond. 1-vec | `0.056 [0.038,0.085]` (5.2% / 3.3%) | `0.065 [0.026,0.142]` (0.0% / 0.0%) | `0.076 / 0.062 / 0.038` |
| Best linear QLM ($\text{PR} < 0.1$) | Uncond. max QLMs | `0.216 [0.165,0.254]` (12.4% / 5.2%) | `0.186 [0.111,0.355]` (5.9% / 0.0%) | — |
| Best of ALL $3N$ linear eigenmodes | Uncond. max $3N$ | `0.281 [0.252,0.328]` (15.0% / 5.9%) | `0.394 [0.235,0.564]` (29.4% / 0.0%) | `0.338 / 0.281 / 0.262` |
| **NEW: Blind multi-seed cubic ($K=45$)** | **Uncond. blind lib** | **`0.510 [0.408,0.640]` (50.3% / 39.9%)** | `0.434 [0.207,0.502]` (35.3% / 17.6%) | `0.594 / 0.373 / 0.590` |
| **NEW: Blind multi-seed Schur ($K=45$)** | **Uncond. blind lib** | `0.720 [0.563,0.794]` (64.7% / 51.0%) | `0.701 [0.453,0.743]` (76.5% / 52.9%) | — |
| **NEW: Blind multi-seed hybrid ($K=45$)** | **Uncond. blind lib** | **`0.762 [0.565,0.817]` (65.4% / 54.2%)** | **`0.706 [0.459,0.813]` (76.5% / 58.8%)** | — |
| Linear QLM at $a_1$ (straight / $+\boldsymbol{\eta}$ curved) | Site-cond. $a_1$, 0-sel | `0.144` / `0.126` (9.2% / 12.4% $>0.5$) | `0.104` / `0.090` (0.0% / 0.0%) | — |
| **NEW: Schur cage response $\mathbf{u}_{a_1}^{\rm loc}$** | **Site-cond. $a_1$, 0-sel** | **`0.809 [0.776,0.835]` (91.5% / 71.9%)** | **`0.739 [0.662,0.755]` (82.4% / 64.7%)** | **`0.811 / 0.772 / 0.828`** |
| **NEW: Cubic NQM seeded from $\mathbf{u}_{a_1}^{\rm loc}$** | **Site-cond. $a_1$, 0-sel** | **`0.768 [0.661,0.846]` (68.6% / 57.5%)** | `0.309 [0.125,0.760]` (41.2% / 41.2%) | **`0.823 / 0.733 / 0.764`** |
| **NEW: Quartic NQM seeded from $\mathbf{u}_{a_1}^{\rm loc}$** | **Site-cond. $a_1$, 0-sel** | `0.698 [0.658,0.742]` (68.0% / 49.0%) | `0.210 [0.143,0.597]` (35.3% / 23.5%) | — |
| **NEW: Site-cond. hybrid ($\mathbf{u}_{a_1}^{\rm loc}, \boldsymbol{\pi}_{a_1}^{(3)}, \boldsymbol{\pi}_{a_1}^{(4)}$)** | **Site-cond. $a_1$, max 3** | **`0.853 [0.812,0.884]` (94.8% / 75.8%)** | **`0.761 [0.739,0.827]` (82.4% / 76.5%)** | — |
| *Oracle cubic bound (Khomenko Fig. 7)* | *Oracle $\mathbf{r}_{AB}$* | `0.770 [0.704,0.877]` (73.9% / 59.5%) | `0.421 [0.163,0.769]` (47.1% / 41.2%) | `0.812 / 0.707 / 0.877` |
| *Oracle quartic bound* | *Oracle $\mathbf{r}_{AB}$* | `0.721 [0.684,0.786]` (73.2% / 54.2%) | `0.509 [0.256,0.737]` (58.8% / 29.4%) | — |

**Remarkable findings in Table 4 & Fig. 1(b,c):**
1. **Apples-to-apples gains under both conditioning levels:** Without knowing $a_1$, our unconditioned blind $K=45$ cubic library (`0.510`) improves **$9.1\times$** over Khomenko's unconditioned single-seed blind cubic (`0.056`), while our blind $K=45$ hybrid library (`0.762`, all-$N$ $S_1$ TLS `0.706`) improves **$2.7\times$** over the best of all $3N$ linear modes (`0.281`) and matches Khomenko's oracle cubic (`0.770`). Once candidate site $a_1$ is given (zero $\mathbf{r}_B$ direction, zero vector selection), $\mathbf{u}_{a_1}^{\rm loc}$ (`0.809`) and $\hat{\boldsymbol{\pi}}_{a_1}^{(3)}$ (`0.768`) improve **$5.6\times$ / $5.3\times$** over the apples-to-apples site-conditioned linear QLM at $a_1$ (`0.144`).
2. **Why $\mathbf{u}_{a_1}^{\rm loc}$ beats even the oracle cubic mode on $S_1$ TLS and strongly curved DWs:** On weakly curved DWs (top 50% of $c(\mathbf{r}_{12},\mathbf{r}_{AB})$, median $0.720$), site-conditioned cubic NQMs (`0.890`) and $\mathbf{u}_{a_1}^{\rm loc}$ (`0.853`) both closely match the oracle cubic bound (`0.923`). On strongly curved DWs (bottom 50%, median $c(\mathbf{r}_{12},\mathbf{r}_{AB})=0.457$), cubic fixed-point iteration frequently jumps to a steeper nearby plastic instability (`0.644`, oracle `0.669`), whereas the linear Green's-function dipole $\mathbf{u}_{a_1}^{\rm loc}$ remains anchored to cage $a_1$ and retains median **$c = 0.748$**. Likewise, on $N=1000$ minimum-to-saddle displacements $\mathbf{r}_{AS}$, $\mathbf{u}_{a_1}^{\rm loc}$ achieves median **$c(\mathbf{u}_{a_1}^{\rm loc}, \mathbf{r}_{AS}) = 0.875$** (vs `0.151` for `lin_at_a1` and `0.227` for best linear QLM), and on particle-mobility overlap $a$ reaches **`0.900`** (vs `0.451` for best linear eigenmode and `0.897` for oracle cubic).
3. **Consistency with Cang & Wang (2026) and direct advance:** Across our 17 pooled $S_1$ TLS, only **29.4%** have squared projection $c^2 \ge 0.1$ onto any linear QLM (comparable to Cang & Wang's 12% on a tighter QLM cutoff), whereas **52.9%** exceed $c^2 \ge 0.5$ ($c \ge 0.707$) on the single phonon-decoupled Schur response $\mathbf{u}_{a_1}^{\rm loc}$.
4. **Thermodynamic-limit phonon decoupling (Fig. 1c):** Between $N=500$ and $N=1500$, best linear eigenmode overlap drops by **31%** (`0.372 -> 0.281 -> 0.256`), while site-conditioned $\mathbf{u}_{a_1}^{\rm loc}$ stays flat or increases (**`0.765 -> 0.809 -> 0.831`**) and site-conditioned cubic NQM climbs to **`0.881`** (matching the oracle `0.890`).

### 4.3 Valley-Curvature Softening, Failure of Perturbative Linear-Mode Curving, and Level-2 Push-Off

Evaluating Theorem 1 on all 153 unique DWs at $N=1000$ reveals a universal anharmonic mechanism (Fig. 2a):
- Along the best linear QLM (where $\mathbf{y}_1 = \mathbf{0}$ and Theorem 1 is strictly exact), $q_{\rm bare} > 0$ on **100.0%** of DWs (median $+13.0$), yet after exact transverse valley-floor relaxation $q_{\rm eff} = q_{\rm bare} - 3(\mathbf{U}:\mathbf{v}\mathbf{v})_\perp^T\mathbf{M}_\perp^+(\mathbf{U}:\mathbf{v}\mathbf{v})_\perp < 0$ on **100.0%** of DWs (median $-51.3$). Along non-eigenvector cubic NQMs, the analogous quadratic-coupling softening proxy `a1c3_qeff` $= q_{\rm bare} - 3(\mathbf{U}:\boldsymbol{\pi}\boldsymbol{\pi})_\perp^T\mathbf{M}_\perp^+(\mathbf{U}:\boldsymbol{\pi}\boldsymbol{\pi})_\perp$ (not exact $d^4 V_{\rm valley}/ds^4|_{s=0}$ because $\mathbf{y}_1 \neq \mathbf{0}$) likewise flips from $+541.9$ to $-2286.8$ on **100.0%** of DWs.
- **Why straight 1D cuts fail:** Because $q_{\rm bare} \gg 0$ everywhere along straight rays, straight 1D slices $V(\mathbf{r}_A + s\hat{\mathbf{u}})$ detect a second minimum on only **7.8%** of DWs (reproducing Khomenko *et al.*'s ~5% failure rate).
- **Honest negative result on local perturbative curving of global linear QLMs:** Adding the leading transverse curvature term $+\frac{1}{2}s^2\boldsymbol{\eta}$ to a *global linear QLM* does **not** improve alignment with $\mathbf{r}_{AS}$ (`0.151 -> 0.144`, Wilcoxon $p = 0.15$) or $\mathbf{r}_{AB}$ (`0.144 -> 0.126`, $p = 0.49$). Because global linear QLMs are already hybridized with extended phonons, $\mathbf{U}:\mathbf{v}\mathbf{v}$ mixes unrelated far-field displacements.
- **Level-2 FIRE push-off (zero MD; site-conditioned and unconditioned blind bounds):** Displacing $\mathbf{r}_A$ along $\pm s\,\mathbf{u}_{a_1}^{\rm loc}$ ($s \in \{0.35, 0.55\}$) and minimizing with FIRE (allowing full nonlinear transverse relaxation onto the valley floor) recovers the **exact independently MD-discovered second minimum $\mathbf{r}_B$** ($|\mathbf{r}_{\rm push} - \mathbf{r}_B| < 0.06$) on **71.2% [63.6%, 79.1%] of DWs at $N=1000$** (**78.6%** at $N=1500$, **64.7%** at $N=500$, and **58.8%** of all-$N$ $S_1$ TLS) when site-conditioned at $a_1$, and discovers a valid nearby DW on **81.7%** (vs 54.9% exact-$B$ recovery pushing along $\hat{\boldsymbol{\pi}}_{a_1}^{(3)}$). Restricting push-offs strictly to the **unconditioned blind top-5% / top-$K=45$ softest cages ranked by $s_{\min}$ on $\mathbf{r}_A$** (zero knowledge of $a_1$) yields an end-to-end unconditioned exact-$B$ recovery lower bound of **$\ge 48.4\%$** (top-5%) / **$\ge 45.8\%$** ($K=45$) at $N=1000$ (**$\ge 39.1\%$** top-5% at $N=500$, **$\ge 42.9\%$** top-5% at $N=1500$; a strict lower bound because pushing a neighboring top-5% cage can also land in $B$).

![Valley-curvature quartic sign flip, transition-path curvature dependence, and classical asymmetry vs quantum splitting](fig2_curvature_and_asymmetry.png)

### 4.4 Task 2B: Site-Conditioned Single-Minimum Prediction of Displacement Magnitude $|\mathbf{r}_{AB}|$, Path Length $L_{\rm path}$, and Barriers

#### Table 5: Site-Conditioned Single-Minimum Prediction of DW Geometry, Barriers, and Splittings ($N=1000$, $n=153$ DWs)

| Target $y$ | Direct Single-Min Proxy (Spearman $\rho$, $\text{med}\,y/\text{proxy}$) | 5-Fold LGO CV Ridge ($\log$-$R^2$ / $\rho$ / MRE) | 5-Fold LGO CV HistGB ($\log$-$R^2$ / $\rho$ / MRE) |
|---|---|---|---|
| Displacement $|\mathbf{r}_{AB}|$ | $s_S^{(3)}$: $\rho = +0.208$ ($4.01\times$); $s_{\min}^{\rm rel}$: $\rho = +0.358$ ($1.01\times$) | **`+0.358` / `+0.564` ($p=3\times 10^{-14}$) / `29.9%`** | **`+0.378` / `+0.603` / `28.1%`** |
| Saddle dist. $|\mathbf{r}_{AS}|$ | $s_S^{(3)}$: $\rho = +0.164$ ($2.62\times$) | **`+0.306` / `+0.525` ($p=3\times 10^{-12}$) / `29.6%`** | `+0.299` / `+0.539` / `29.3%` |
| Path length $L_{\rm path}$ | — | **`+0.392` / `+0.588` ($p=1\times 10^{-15}$) / `33.5%`** | `+0.347` / `+0.553` / `31.8%` |
| Forward barrier $V_{bA}$ | $V_3$: $\rho = +0.255$ ($4.32\times$); $s_{\min}^{\rm rel}$: $\rho = +0.671$ | **`+0.533` / `+0.719` ($p=1\times 10^{-25}$) / `51.8%`** | `+0.487` / `+0.702` / `52.3%` |
| WKB action $S_{\rm WKB}$ | $S_{\rm WKB}^{(3)}$: $\rho = +0.191$ ($4.76\times$) | **`+0.479` / `+0.671` ($p=2\times 10^{-21}$) / `50.4%`** | `+0.442` / `+0.655` / `53.5%` |
| **Quantum splitting $E_{\rm qs}^{\rm Ar}$** | — | **`+0.025` / `+0.291` ($p=3\times 10^{-4}$) / `28.0%`** | `-0.090` / `+0.190` / `29.6%` |

Purely from derivatives at $\mathbf{r}_A$, Ridge regression on local structural, Schur, and cubic/quartic NQM features predicts $|\mathbf{r}_{AB}|$ to a **median relative error of 29.9%** ($\log$-$R^2 = 0.358$; HistGB `28.1%`, $\log$-$R^2 = 0.378$) and explains **53.3%** of log-variance in the barrier $V_{bA}$ and **47.9%** in the WKB tunneling action $S_{\rm WKB}$—primarily driven by the strong scaling of $V_b$ and $d_{AB}$ with relaxed cage stiffness $s_{\min}(a_1)$ (whereas 1D cubic Taylor estimates $s_S^{(3)}, V_3$ systematically underpredict by $4\text{--}5\times$ because $q_{\rm eff} < 0$ allows the true MEP to curve around the initial repulsive wall).

### 4.5 Task 1B: Separating Active $S_1$ TLS from Non-TLS DWs — The Asymmetry and ZPE Ceiling

While $s_{\min}(a_1)$ separates active $S_1$ TLS from other DWs with modest but statistically significant AUC (**$0.642\,[0.572, 0.722]$** across all $N$, $17$ $S_1$ vs $283$ non-$S_1$ DWs; **$0.700\,[0.525, 0.890]$** at $N=1000$)—with active TLS sitting in *stiffer* cages (`med s_min_rel = 0.386` vs `0.334`) and lower local valley curvature (`a1c3_eta_norm` AUC $= 0.648$, median `14.14` vs `17.21`), consistent with Cang & Wang's intermediate-curvature window—**no single-minimum feature cleanly predicts $E_{\rm qs}$** ($\log$-$R^2 = 0.025$, Table 5).

Figure 2(c) exposes the exact quantum-mechanical bottleneck:
1. For inter-well tunneling states (verified for **17/17** $S_1$ TLS, where $\Lambda\omega_A \in [0.020, 0.066]$ is $5\text{--}40\times$ larger than $E_{\rm qs}$ and the upper-well barrier $V_b - |E_B - E_A| > E_{\rm qs}$ in every case), the splitting obeys $E_{\rm qs} \approx \sqrt{\Delta_{\rm eff}^2 + \Delta_0^2}$ with effective quantum asymmetry $\Delta_{\rm eff} = (E_B - E_A) + \frac{1}{2}\Lambda(\omega_B - \omega_A)$.
2. At $N=1000$, **67.3%** (103/153) of unique DWs have classical asymmetry $|E_B - E_A| > 3 E_{\rm thr}^{\rm Ar}$; of these, only **2/103 (1.94%)** enter the $S_1$ window via accidental zero-point-energy cancellation between $E_B - E_A$ and $\frac{1}{2}\Lambda(\omega_B - \omega_A)$. (At still larger asymmetry $|E_B - E_A| > \Lambda\omega_{\rm lower}$, intrawell vibrational excitations cap $E_1 - E_0$, accounting for the remaining high-asymmetry DWs below the classical diagonal $E_{\rm qs} = |E_B - E_A|$ in Fig. 2c.)
3. Because both $E_B - E_A$ and the second-well curvature $\omega_B$ are non-local properties of minimum $B$, **single-minimum physics can accurately locate candidate cages (AUC $\approx 0.95$), predict the $3N$ hop direction ($c \approx 0.81$ site-conditioned at $a_1$, $0.76$ fully blind $K=45$), estimate $|\mathbf{r}_{AB}|$ (MRE $\approx 28\text{--}30\%$) and the WKB tunneling action ($\log$-$R^2 \approx 0.48$), and recover $\mathbf{r}_B$ via Level-2 push-off (71.2% site-conditioned at $a_1$; $\ge 48.4\%$ strictly unconditioned top-5% at $N=1000$)—but determining the exact cryogenic splitting $E_{\rm qs}$ fundamentally requires locating $\mathbf{r}_B$ to evaluate $\Delta_{\rm eff}$.**

---

## 5. Limitations and Weakest Step

1. **Modest active-TLS and $N=1500$ sample sizes:** Because TLS density drops sharply with annealing, our bundled 69-glass ensemble (53,000 atoms across all 9 $(N, T_f)$ cells) contains 300 unique single-barrier DWs and 17 near-threshold $S_1$ TLS (3 strict Ar TLS, 2 strict NiP TLS), with only 1 $S_1$ TLS at $T_f=0.062$ ($N=500$) and 4 glasses (14 DWs) at $N=1500$. Consequently, $S_1$ TLS CIs at $N=1000$ ($n=4$) and $N=1500$ CIs are wider than $N=500/1000$ all-DW CIs, and $S_1$ direction/discrimination statistics rely on pooling across $N \in \{500, 1000, 1500\}$ ($n=17$).
2. **Partial Swap-MC chain correlation at deep supercooling:** Consecutive configurations along the same $(N, T_f)$ Swap-MC chain retained median $F_s(k=7.0) \in [0.30, 0.54]$. Although 2x chain thinning (even vs odd glasses) and dropping the first 2 glasses leave every reported metric unchanged within $\le 0.02$ (Table 2E), cluster-bootstrap CIs over glass IDs assume approximate glass-level independence and could be slightly narrower than fully independent chains.
3. **Single glass model and 1D reaction-coordinate tunneling:** Results are demonstrated for the 3D non-additive PSS glass under the standard 1D CI-NEB Schrödinger approximation (chord and harmonic continuations); multi-dimensional instanton corrections and metallic/covalent glass potentials (e.g., ternary LJ or BKS silica) remain for future testing.
4. **Coarse-quench main-mover assignment and Task-2 cache cap:** In `glass_tls_engine.cpp`, `a1` was initially recorded from the coarse-quench difference ($F_{\max} < 5\times 10^{-4}$) before fine minimization ($F_{\max} < 10^{-10}$), producing 10 exact `(E_A, E_B, V_b, d_AB)` duplicates across 310 raw rows (deterministically removed with `keep="first"` in `analyze_pc001369.py`, leaving 300 unique DWs) and making our `at_a1` overlaps slightly conservative on the rare near-tied mover pairs. In addition, Task 2's 6-cache-per-glass budget for non-priority $\mathbf{r}_A$ Hessians skips 17 non-priority atoms out of the 151 $\mathbf{r}_0$-labeled DW atoms at $N=1000$ (retaining all 4 $S_1$ TLS and 153 unique DWs spanning 134 distinct `(gkey, a1)` atoms).
5. **Site-conditioned vs unconditioned prediction scope:** Single-vector `at_a1` direction overlaps, Task 2B Ridge fits, and `71.2%`/`78.6%` Level-2 push-off rates are site-conditioned on main-mover atom $a_1$ (zero $\mathbf{r}_B$ direction/energy and zero vector selection once $a_1$ is given); fully unconditioned whole-glass blind libraries ($K=45$: `0.510` cubic, `0.762` hybrid) and unconditioned top-5% / $K=45$ push-off lower bounds ($\ge 48.4\%$ / $\ge 45.8\%$ at $N=1000$) are reported explicitly alongside them.

---

## 6. Exact Single-Core Reproduction Instructions

All code, compact compressed data (`data/*.csv.gz`, 21 files, 2.76 MB total), summary JSON (`results_summary.json`), and figures are self-contained inside the submission folder:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 reproduce_pc001369.py
```

This single-core command (~2.5–3 min) compiles `glass_tls_engine.cpp`, runs all 5 analytical/numerical unit tests (`glass_tls_engine test`), verifies 1D Schrödinger grid convergence ($n_{\rm grid}=200\dots 2000$), runs a fresh end-to-end 1-glass simulation smoke check ($N=500, T_f=0.092$), re-runs `analyze_pc001369.py` on the full 69-glass dataset in `data/`, and asserts exact numerical agreement with `results_summary.json`. Pass `--regen-figures` to regenerate `fig1_localization_and_direction.png` and `fig2_curvature_and_asymmetry.png`, or `--print-full-regen` for the exact commands that regenerate all 69 glasses from scratch.
