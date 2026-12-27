# PC-003907: Nonlinear Quasilocalized Modes on Approaching Unjamming

## Executive Summary

We test the conjecture posed in Sec. VI of Kapteijns, Richard, and Lerner (*Phys. Rev. E* **101**, 032130, 2020; `arXiv:1912.10930v2`) regarding cubic ($\hat{\boldsymbol{\pi}}_3$), quartic ($\hat{\boldsymbol{\pi}}_4$), and pseudo-harmonic ($\hat{\boldsymbol{\pi}}_{\mathrm{PHM}}$) nonlinear quasilocalized excitations (NQEs) in frictionless, repulsive, athermal sphere packings approaching the unjamming transition ($\delta z \to 0^+$). We combine exact analytical differentiation (verified to $\sim 10^{-16}$ against 60-digit `Decimal` finite differences), an $\mathcal{H}$-preconditioned Riemannian Barzilai–Borwein solver that converges 100% of harmonic modes across 4 decades of pressure to median equation residual $\sim 10^{-11}$–$10^{-9}$, and ensemble simulations across **2D harmonic spheres** ($N=1024$ [14 seeds, 122/126 PD] and $N=4096$ [3 seeds, 26/27 PD], $p \in [10^{-5}, 10^{-1}]$, 148 PD packings total, 444 modes/kind), **3D harmonic spheres** ($N=1000$ [6 seeds, 39/42 PD], $p \in [10^{-4}, 10^{-1}]$, 117 modes/kind), a **Richard et al. (2023) Stage-2 spring-biased 2D catalog** ($N=4096$, 4 independent chains `seeds 701–704`, 27/28 PD packings shipped in `data/spring_bias_packings_2d4k.npz`, $p \in [10^{-4}, 10^{-1}]$, 147 harvested modes), and a **2D Hertzian ($\alpha=5/2$) comparison** ($N=1024$ [7 seeds, 35/35 PD], $p \in [10^{-5}, 10^{-1}]$).

**Bottom-line findings (with exact scope):**

1. **Identity & hybridization robustness (YES, clearly supported):** In repulsive harmonic sphere packings ($\alpha=2$), cubic, quartic, and PHM NQEs remain well-defined and converged (`444/444` per kind in 2D, `117/117` per kind in 3D, `0/1776` in 2D and `0/468` in 3D with $\chi \le 0$ across all harmonic and NQE modes) down to $p = 10^{-5}$ ($\delta z_{\mathrm{iso}} \approx 0.012$ in 2D) and $p = 10^{-4}$ ($\delta z_{\mathrm{iso}} \approx 0.126$ in 3D). Mutual alignment tightens toward unjamming: $|\hat{\boldsymbol{\pi}}_4 \cdot \hat{\boldsymbol{\pi}}_3|$ rises from $0.9933 \to 0.9992$ ($N=1024$, 2D), $0.9963 \to 0.9993$ ($N=4096$, 2D), and $0.9917 \to 0.9990$ ($N=1000$, 3D), while $|\hat{\boldsymbol{\pi}}_4 \cdot \hat{\boldsymbol{\pi}}_{\mathrm{PHM}}| \ge 0.9997$. For the lowest harmonic mode $\hat{\boldsymbol{\psi}}_0$, overlap rises to $0.990$ (quartic) / $0.985$ (cubic) at $p=10^{-5}$ in 2D ($N=1024$). Crucially, when $\hat{\boldsymbol{\psi}}_m$ strongly hybridizes with the first phonon band ($\omega_2/\omega_{\mathrm{ph},1} \in [0.80, 1.00)$, $n=73$), single-mode overlap drops to $0.446$ (quartic) / $0.437$ (cubic), yet the NQE retains $0.960$ (quartic) / $0.946$ (cubic) squared projection onto the lowest-6 harmonic subspace while reducing participation ratio to $Ne_4/Ne_2 = 0.174$ ($0.165$ cubic) — cleanly separating soft localized cores from extended acoustic modes.
2. **Exact harmonic geometric simplification & Hertzian singularity (new analytic + numerical result):** Because $\phi''' \equiv \phi'''' \equiv 0$ on open contact interiors ($r_{ij} < l_{0,ij}$) for harmonic spheres, $U^{(3)}$ and $U^{(4)}$ are purely geometric:
   $$\tau(\mathbf{z}) = 3 \sum_{\langle ij\rangle} \frac{k l_{0,ij}}{r_{ij}^2} u_\parallel u_\perp^2, \qquad \chi(\mathbf{z}) = 3 \sum_{\langle ij\rangle} \frac{k l_{0,ij}}{r_{ij}^3} u_\perp^2\!\left(u_\perp^2 - 4 u_\parallel^2\right).$$
   Because low-frequency harmonic buckling modes are overwhelmingly transverse (median $f_\perp^2 = 0.9987$ in 2D and $0.9971$ in 3D), $\chi > 0$ holds universally for harmonic spheres (`0/1776` 2D, `0/468` 3D). By contrast, for **Hertzian spheres ($\alpha=5/2$)**, writing $x = 1 - r/l_0 \sim p^{2/3}$, $\phi'''(r) = -\frac{3}{4 l_0^3}x^{-1/2} < 0$ and $\phi''''(r) = -\frac{3}{8 l_0^4}x^{-3/2} < 0$ diverge as $-p^{-1/3}$ and $-p^{-1}$ respectively, so both $\psi_4 p^4$ and the negative cross term $6\psi_3 p^2 b$ (which is $12\times$ larger than $\psi_4 p^4$ at $u_\parallel = x^{1/2}u_\perp$) enter at the exact same $x^{1/2} \sim p^{1/3}$ scaling as the positive transverse term $+3\psi_2 b^2$ and cancel it at leading order. Consequently, for $m=0$, $\chi(\hat{\boldsymbol{\psi}}_0) \le 0$ rises from $1/7$ ($14\%$, $p=10^{-1}$) to $6/7$–$7/7$ ($86\%$–$100\%$, $p \le 10^{-2}$), quartic NQE convergence collapses from `6/7` ($10^{-1}$) to `0/7` ($10^{-3}, 10^{-5}$; total `8/35` for $m=0$, `24/105` for $m=0,1,2$), and cubic NQEs all have $\chi \le 0$ for $p \le 10^{-2}$ and stiffen to $6.5\times \omega_{h0}$ ($7.11\times 10^{-2} / 1.09\times 10^{-2}$ at $p=10^{-5}$) — whereas Hessian-only PHMs stay `7/7` converged (`35/35` for $m=0$, `105/105` for $m=0,1,2$) with median $|\hat{\boldsymbol{\pi}}_{\mathrm{PHM}}\cdot\hat{\boldsymbol{\psi}}_0| = 0.723$–$0.868$.
3. **Frequency scaling $\omega \propto \delta z$ (only partially supported — steeper in bulk catalogs than lowest modes, but not established at $\delta z \to 0^+$):** The distinction between *lowest* and *bulk* characteristic frequency is critical near unjamming because the Richard et al. (2023) halo pulls unbiased dipole seeds onto $\hat{\boldsymbol{\pi}}_0$. In our reproducible 4-chain Stage-2 spring-biased 2D $N=4096$ catalog (`seeds 701–704`, 27/28 PD packings, 67 quartic and 80 cubic modes; `61/67` quartic and `67/80` cubic modes sit at exact unbiased stationary points with `ov_unb >= 0.99`), bulk cubic frequencies follow $\omega_c^{\mathrm{bulk}} \propto \delta z^{+0.746 \pm 0.243}$ (95% CI `[+0.013, +1.190]`, $R^2=0.924$, $\delta z \le 0.35$, $n=4$ pressures, 15 modes; unbiased-relaxed $\omega_c^{\mathrm{unb}}$: $+0.552 \pm 0.300$, $R^2=0.812$) and $+0.790 \pm 0.065$ (95% CI `[+0.661, +0.907]`, $R^2=0.975$, $\delta z \le 1.0$, $n=6$, 49 modes; $\omega_c^{\mathrm{unb}}$: $+0.640 \pm 0.117$). Bulk quartic frequencies over $\delta z \le 1.0$ ($n=4$ pressures with nonzero counts, 40 modes; `0` quartic modes harvested at $p=10^{-3}, 10^{-4}$) give $\omega_q^{\mathrm{bulk}} \propto \delta z^{+0.938 \pm 0.071}$ (95% CI `[+0.847, +0.991]`, $R^2=1.000$; $\omega_q^{\mathrm{unb}}$: $+0.863 \pm 0.152$). Lowest modes scale more weakly: $\omega_{4,0} \propto \delta z^{+0.617 \pm 0.060}$ (2D $N=1024$), $+0.590 \pm 0.062$ (2D $N=4096$), $+0.515 \pm 0.164$ (3D $N=1000$). Single-bond linear dipole Rayleigh quotients $\omega_{\mathrm{dip}} = \sqrt{(\mathbf{u}^T\mathcal{H}\mathbf{u})/(\mathbf{u}^T\mathbf{u})}$ scale much more weakly ($\delta z^{+0.23}$–$^{+0.29}$) at these sizes, while compliance-based $\omega_{\mathrm{dip},k1}$ is nearly flat ($\delta z^{+0.007}$–$^{+0.012}$). Thus bulk NQEs soften faster than lowest modes, but linear $\omega \propto \delta z^1$ scaling in the $\delta z \to 0^+$ limit remains unresolved.
4. **Core size scaling $\xi \propto \delta z^{-1/2} \propto p^{-1/4}$ (unresolved — finite-size limited):** Ensemble-averaged dipole radial-energy core size in 2D $N=4096$ gives $\xi_{1,\mathrm{dip}}^{\mathrm{ens}} \propto \delta z^{-0.745 \pm 0.208} \propto p^{-0.403 \pm 0.110}$ ($R^2=0.83$), amplitude core peak gives $\xi_{\pi,q0}^{\mathrm{ens}} \propto \delta z^{-0.432 \pm 0.282} \propto p^{-0.233 \pm 0.151}$ ($R^2=0.51$), and the 4-chain Stage-2 catalog gives $\xi_{1,q}^{\mathrm{bulk}} \propto \delta z^{-0.355 \pm 0.129}$ ($\delta z \le 1.0$, $n=4$, $R^2=0.928$) while $\xi_{1,c}^{\mathrm{bulk}}$ is flat ($\delta z^{-0.046 \pm 0.163}$, $\delta z \le 0.35$, $n=4$, $R^2=0.086$). Lowest-mode radial-energy cores $\xi_1, \xi_2, \xi_3$ and participation volume $Ne$ suffer severe finite-size scatter/cutoff at $N \le 4096$ (2D) and $N=1000$ (3D, where $L/2 \approx 5.7 < \xi_3$, unlike Shimada et al. 2018's $N=1.024\times 10^6$). Thus we do **not** claim a converged measurement of $\delta z^{-1/2}$.
5. **Unilateral contact-opening breakdown of cubic barrier predictions (new negative finding):** Although Kapteijns et al.'s infinitesimal anharmonic laws persist ($\tau_3^2/(\kappa_3\chi_3) \approx 0.96$–$1.35$, $\chi_4 Ne_4 \approx 2.5$–$7.4$ in 2D and $8.4$–$17.7$ in 3D, $\omega_3/\omega_4 \approx 1.11$–$1.25$), the smooth-potential cubic barrier/saddle distance $s_c = 2\kappa_3/|\tau_3| \propto \delta z^{+0.33\text{–}0.62}$ shrinks *slower* than the median contact-opening distance $s_{\mathrm{bp,med}} \propto \delta z^{+1.03\text{–}1.19}$ (2D) / $+1.00$ (3D). Consequently, for harmonic spheres $s_c/s_{\mathrm{bp}}$ (first contact break along $+\mathbf{z}$) spans `4.5–355.6` and $s_c/s_{\mathrm{bp,med}}$ rises from `0.00–0.02` to `0.09–0.53`, so along the straight ray to $s_c$ hundreds of initial contacts open and new contacts form (`p=1e-5`, $m=0$ cubic: median `n_open=353`, `n_new=12.5` in 2D $N=1024$; `n_open=111`, `n_new=12.0` in 2D $N=4096$), driving $|(\Delta U(s_c) - U_3(s_c))/U_3(s_c)|$ from $9.1\times$ ($p=10^{-1}$) to $3{,}098.0\times$ ($N=1024$) and $5{,}003.7\times$ ($N=4096$) at $p=10^{-5}$. By contrast, in Hertzian spheres $s_c/s_{\mathrm{bp}} = 0.7$–$5.0$ and $s_c/s_{\mathrm{bp,med}} = 0.00$ (giving `err=0.1–0.6`, though at $p \le 10^{-2}$ this is evaluated on stiff $6.5\times\omega_{h0}$, $\chi\le 0$ cubic modes with `n_open=1, n_new=0`). Also, Kapteijns et al.'s perturbative prefactors $f(L)/L^2$ and $g(L)/L^4$ (Eqs. 15–16) diverge as $\delta z \to 0^+$ ($f/L^2$: $0.123 \to 6.247$ at $N=4096$) consistent with softening $\omega_{\mathrm{ph},1}^2 \sim \mu/L^2 \sim \delta z/L^2$.

---

## 1. Model, Exact Derivatives, and Algorithm

### 1.1 Model and Units
Following Giannini et al. (`arXiv:2309.08784v2`, *J. Chem. Phys.* **160**, 034502, 2024), we simulate 50:50 bidisperse athermal frictionless spheres in $d \in \{2, 3\}$ with periodic boundary conditions, unit particle mass $m = 1$, diameters $2R_s = 1.0$, $2R_l = 1.4$, and pair potential:
- **Harmonic ($\alpha = 2$, constant spring stiffness $k=1$):** $\phi(r) = \frac{1}{2}k(l_0 - r)^2 H(l_0 - r)$, $l_0 = R_i + R_j$.
- **Hertzian comparison ($\alpha = 5/2$, $\epsilon = 1$):** $\phi(r) = \frac{\epsilon}{\alpha}(1 - r/l_0)^\alpha H(l_0 - r)$. Frequencies are reported in units of $\sqrt{\bar{k}_{\mathrm{eff}}/m}$, where $\bar{k}_{\mathrm{eff}} = \langle \phi''(r_{ij}) \rangle$ (identically $1$ for harmonic spheres).

Packings are initialized randomly at high density ($\phi_0 = 1.02$ in 2D, $0.84$ in 3D for harmonic; $1.15$ for 2D Hertzian) and sequentially decompressed via outer log-pressure secant/bisection steps on $L$ with inner fixed-$L$ minimization using SciPy FORTRAN `L-BFGS-B` followed by Levenberg–Marquardt damped sparse Newton (`SuperLU` with `permc_spec='MMD_AT_PLUS_A'`). Iterative rattler removal keeps only particles with $z_i \ge d+1$. Finite-size-corrected excess coordination is $\delta z_{\mathrm{iso}} = 2N_c/N_{\mathrm{nr}} - 2d + (2d-2)/N_{\mathrm{nr}}$.

### 1.2 Exact Pairwise Derivatives and $\mathcal{H}$-Preconditioned NQE Solver
Writing $q = \frac{1}{2}r^2$, $\mathbf{x}_{ij} = \mathbf{x}_j - \mathbf{x}_i$, $\mathbf{z}_{ij} = \mathbf{z}_j - \mathbf{z}_i$, $p_{ij} = \mathbf{x}_{ij}\cdot\mathbf{z}_{ij}$, $b_{ij} = \mathbf{z}_{ij}\cdot\mathbf{z}_{ij}$, and $\psi_n = (r^{-1}\partial_r)^n \phi(r)$ (evaluated on open contact interiors $r < l_0$):
$$\kappa(\mathbf{z}) = \sum_{\langle ij\rangle}(\psi_2 p_{ij}^2 + \psi_1 b_{ij}), \quad \tau(\mathbf{z}) = \sum_{\langle ij\rangle}(\psi_3 p_{ij}^3 + 3\psi_2 p_{ij} b_{ij}), \quad \chi(\mathbf{z}) = \sum_{\langle ij\rangle}(\psi_4 p_{ij}^4 + 6\psi_3 p_{ij}^2 b_{ij} + 3\psi_2 b_{ij}^2).$$
For **harmonic spheres** ($\phi' = -k(l_0-r)$, $\phi''=k$, $\phi'''=\phi''''=0$), these reduce identically to (with $u_\parallel = p_{ij}/r$, $u_\perp^2 = b_{ij} - u_\parallel^2$):
$$\kappa(\mathbf{z}) = \sum_{\langle ij\rangle} k\!\left(u_\parallel^2 - \frac{l_0-r}{r}u_\perp^2\right), \quad \tau(\mathbf{z}) = 3\sum_{\langle ij\rangle}\frac{kl_0}{r^2} u_\parallel u_\perp^2, \quad \chi(\mathbf{z}) = 3\sum_{\langle ij\rangle}\frac{kl_0}{r^3} u_\perp^2(u_\perp^2 - 4u_\parallel^2).$$
All formulas are verified against 60-digit `Decimal` central finite differences of $U(\mathbf{x}+s\mathbf{z})$ in `verify_derivatives.py`:
- $\alpha=2.0$ (harmonic): rel. errors $(\kappa,\tau,\chi,\mathcal{H}) = (2.52\times 10^{-16},\, 0.00,\, 4.17\times 10^{-16},\, 2.52\times 10^{-16})$; geometric identity rel. errors $(\tau,\chi) = (8.05\times 10^{-16},\, 1.39\times 10^{-15})$; RHS FD checks: `quartic 7.17e-10`, `cubic 4.58e-10`, `phm 1.88e-9`.
- $\alpha=2.5$ (Hertzian): rel. errors $(3.46\times 10^{-16},\, 1.02\times 10^{-15},\, 1.07\times 10^{-15},\, 1.15\times 10^{-16})$; RHS FD checks: `quartic 6.77e-10`, `cubic 2.89e-9`, `phm 1.88e-9`.
- $\alpha=3.0$: rel. errors $(3.37\times 10^{-16},\, 3.83\times 10^{-16},\, 1.69\times 10^{-16},\, 1.69\times 10^{-16})$; RHS FD checks: `quartic 1.62e-9`, `cubic 5.30e-9`, `phm 1.88e-9`.

The NQE cost functions (Kapteijns et al. 2020 Eqs. 12, 31; Richard et al. 2023 Eq. 4) on the zero-COM unit sphere $|\mathbf{z}|=1$ are:
$$F_4 = 2\ln\kappa - \ln\chi \quad(\chi>0), \qquad F_3 = 3\ln\kappa - 2\ln|\tau|, \qquad F_{\mathrm{PHM}} = 2\ln\kappa - \ln\!\sum_{\langle ij\rangle} b_{ij}^2.$$
Their gradients satisfy $\nabla F_k = w_k\kappa^{-1}(\mathcal{H}\mathbf{z} - c_k \mathbf{r}_k(\mathbf{z}))$ with $w_4=w_{\mathrm{PHM}}=4$, $w_3=6$, and $c_k = \kappa/\mathrm{denom}_k$. Preconditioning by the positive-definite operator $\mathcal{H}^{-1}$ on the zero-COM subspace gives the exact guaranteed descent direction $\mathbf{d}_k(\mathbf{z}) = c_k \mathcal{H}^{-1}\mathbf{r}_k(\mathbf{z}) - \mathbf{z}$ (eliminating the $10^4$–$10^{10}$ conditioning of $\mathcal{H}$ near unjamming). Combined with Barzilai–Borwein step sizing and Armijo backtracking, it converges using a single cached `SuperLU` factorization per packing.

We compute the lowest $n_{\mathrm{low}}=6$ non-translational eigenmodes $\hat{\boldsymbol{\psi}}_0,\dots,\hat{\boldsymbol{\psi}}_5$ via shift-invert `eigsh` on $(\mathcal{H}+10^{-13}d_{\max}\mathcal{I})^{-1}$, verifying $\lambda_1 > 0$ (`is_pd=1`). For modes $m=0,1,2$ we run quartic (from $\hat{\boldsymbol{\psi}}_m$), cubic (from $\hat{\boldsymbol{\pi}}_4$, fallback $\hat{\boldsymbol{\psi}}_m$), and PHM (from $\hat{\boldsymbol{\psi}}_m$), orienting cubic modes so $\tau_3 < 0$. We also compute linear force-dipole responses $\mathbf{u} = \mathcal{H}^{-1}\mathbf{f}_{ij}$ on random contacting pairs per packing, plus Richard et al. (2023) Stage-2 spring-biased catalogs in `spring_bias_check.py` (`k_b = median(g2) = 1.0`, `max_blocks_q = max_blocks_c = 12` spatial blocks per packing, `max_bias = 5` attempts = 0–4 added contacting-bond springs, exact Woodbury rank-$m$ solver) across 4 independently generated 2D harmonic chains ($N=4096$, `seeds 701–704`, $p \in [10^{-4}, 10^{-1}]$, 27/28 PD packings shipped in `data/spring_bias_packings_2d4k.npz`).

### 1.3 Convergence Diagnostics & Excluded / Soft-Shear States
| Ensemble | PD / total packings | Median $\max_i|\mathbf{f}_i|$ | Median `eig_res0` | `quartic` ok (med `eq_res`) | `cubic` ok (med `eq_res`) | `phm` ok (med `eq_res`) |
|---|---:|---:|---:|---:|---:|---:|
| 2D Harmonic ($N=1024$: 122/126; $N=4096$: 26/27) | 148/153 (96.7%) | $1.70\times 10^{-13}$ | $5.30\times 10^{-12}$ | 444/444 ($7.47\times 10^{-11}$) | 444/444 ($1.48\times 10^{-9}$) | 444/444 ($7.48\times 10^{-11}$) |
| 3D Harmonic ($N=1000$, 6 seeds) | 39/42 (92.9%) | $2.07\times 10^{-13}$ | $1.63\times 10^{-12}$ | 117/117 ($7.92\times 10^{-11}$) | 117/117 ($1.54\times 10^{-9}$) | 117/117 ($7.68\times 10^{-11}$) |
| 2D Hertzian ($N=1024$, 7 seeds) | 35/35 (100.0%) | $1.23\times 10^{-12}$ | $1.15\times 10^{-12}$ | `8/35` ($m=0$); `24/105` ($m=0,1,2$; $9.49\times 10^{-10}$) | `35/35` ($m=0$); `105/105` ($m=0,1,2$; $4.71\times 10^{-11}$) | `35/35` ($m=0$); `105/105` ($m=0,1,2$; $6.48\times 10^{-11}$) |

**Non-PD exclusions:** 5/153 2D harmonic (`N=1024`: `s=2 p=3e-4`, `s=11 p=3e-5`, `s=13 p=1e-2`, `s=14 p=1e-4`; `N=4096`: `s=102 p=3e-2`, all with $\max_i|\mathbf{f}_i| \le 4.8\times 10^{-11}$ and $\lambda_1 < 0$) and 3/42 3D harmonic (`s=302 p=3e-4, 1e-4` with $\max_i|\mathbf{f}_i| = 2.9\times 10^{-4}, 1.6\times 10^{-4}$ and $\lambda_1 < 0$; `s=305 p=3e-4` with $\max_i|\mathbf{f}_i| = 4.2\times 10^{-15}$ and $\lambda_1 < 0$) are strictly excluded from all statistics.

**Negative shear modulus ($\mu \le 0$) among fixed-box PD packings:** Because our Newton polish fixes the periodic box shape without relaxing simple-shear strain $\gamma$, a small fraction of $\lambda_1 > 0$ packings near unjamming have $\mu \le 0$: **12/122** in 2D $N=1024$ (concentrated at $p \le 10^{-4}$, plus `s=4 p=3e-3`), **1/26** in 2D $N=4096$ (`s=101 p=1e-5`, $\mu = -4.88\times 10^{-4}$, $\lambda_1 = +5.41\times 10^{-6}$), **1/39** in 3D $N=1000$ (`s=303 p=3e-3`, $\mu = -4.91\times 10^{-3}$, $\lambda_1 = +8.71\times 10^{-5}$), and **0/35** in 2D Hertzian. All remain true fixed-box local minima ($\lambda_1 > 0$, $\max_i|\mathbf{f}_i| \sim 10^{-13}$).

---

## 2. Quantitative Results

### 2.1 2D Harmonic Spheres: $N=1024$ (14 seeds) vs $N=4096$ (3 seeds)

#### $N=1024$ (medians over PD packings; $\alpha=2.0$, $k=1$, $L\approx 37.5$ at $p=10^{-5}$)
| $p_{\mathrm{target}}$ | $\delta z_{\mathrm{iso}}$ | PD/tot | $\omega_{h0}$ | $\omega_{q0}$ | $\omega_{c0}$ | $\omega_{\mathrm{dip}}$ | $|\hat{\pi}_4\cdot\hat{\psi}_0|$ | $|\hat{\pi}_3\cdot\hat{\psi}_0|$ | $|\hat{\pi}_4\cdot\hat{\pi}_3|$ | $|\hat{\pi}_4\cdot\hat{\pi}_{\mathrm{PHM}}|$ | `sub_q0` | $\omega_3/\omega_4$ | $Ne_{h0}$ | $Ne_{q0}$ | `spm_c0` | $\chi_4 Ne_4$ | $s_c/s_{\mathrm{bp}}$ | $s_c/s_{\mathrm{bp,med}}$ | $|\Delta U - U_3|/|U_3|$ at $s_c$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1e-1 | 1.4570 | 14/14 | 6.02e-2 | 8.63e-2 | 9.64e-2 | 5.28e-1 | 0.8381 | 0.8463 | 0.9933 | 0.9999 | 0.8773 | 1.167 | 403.8 | 48.0 | 1.317 | 7.40 | 4.5 | 0.01 | 9.1 |
| 3e-2 | 0.9046 | 14/14 | 4.44e-2 | 5.40e-2 | 6.34e-2 | 4.31e-1 | 0.8402 | 0.8440 | 0.9956 | 0.9999 | 0.9587 | 1.190 | 309.0 | 62.3 | 1.098 | 6.53 | 8.9 | 0.01 | 36.4 |
| 1e-2 | 0.5296 | 13/14 | 3.24e-2 | 4.34e-2 | 5.23e-2 | 3.34e-1 | 0.9008 | 0.9308 | 0.9941 | 1.0000 | 0.9565 | 1.187 | 259.9 | 59.3 | 1.147 | 5.39 | 11.6 | 0.02 | 22.9 |
| 3e-3 | 0.2803 | 14/14 | 2.29e-2 | 3.02e-2 | 3.60e-2 | 2.45e-1 | 0.8107 | 0.8218 | 0.9944 | 0.9999 | 0.9476 | 1.199 | 298.8 | 60.8 | 1.058 | 5.22 | 61.6 | 0.04 | 113.5 |
| 1e-3 | 0.1531 | 14/14 | 1.43e-2 | 1.73e-2 | 2.09e-2 | 1.87e-1 | 0.9219 | 0.8980 | 0.9976 | 0.9999 | 0.9803 | 1.208 | 314.7 | 132.0 | 1.067 | 4.25 | 42.2 | 0.08 | 275.7 |
| 3e-4 | 0.0842 | 13/14 | 9.24e-3 | 1.12e-2 | 1.37e-2 | 1.55e-1 | 0.9289 | 0.9224 | 0.9985 | 0.9999 | 0.9885 | 1.212 | 281.5 | 84.5 | 1.072 | 4.16 | 27.9 | 0.10 | 542.8 |
| 1e-4 | 0.0411 | 13/14 | 8.16e-3 | 9.90e-3 | 1.22e-2 | 1.31e-1 | 0.8572 | 0.8201 | 0.9978 | 1.0000 | 0.9888 | 1.212 | 282.0 | 134.6 | 1.043 | 3.35 | 66.8 | 0.15 | 634.8 |
| 3e-5 | 0.0209 | 13/14 | 4.84e-3 | 5.58e-3 | 6.72e-3 | 1.33e-1 | 0.9916 | 0.9896 | 0.9994 | 1.0000 | 0.9968 | 1.218 | 269.5 | 155.6 | 0.977 | 4.12 | 71.0 | 0.21 | 1822.8 |
| 1e-5 | 0.0123 | 14/14 | 3.59e-3 | 3.85e-3 | 4.69e-3 | 1.08e-1 | 0.9895 | 0.9853 | 0.9992 | 0.9999 | 0.9993 | 1.221 | 313.2 | 219.0 | 0.964 | 3.55 | 56.3 | 0.53 | 3098.0 |

#### $N=4096$ (3 independent chains: `s=101, 102` in `main2d`, `s=103`/`b2d_4k` in `saved2d4k`; $L\approx 75.0$ at $p=10^{-5}$)
| $p_{\mathrm{target}}$ | $\delta z_{\mathrm{iso}}$ | PD/tot | $\omega_{h0}$ | $\omega_{q0}$ | $\omega_{c0}$ | $\omega_{\mathrm{dip}}$ | $|\hat{\pi}_4\cdot\hat{\psi}_0|$ | $|\hat{\pi}_3\cdot\hat{\psi}_0|$ | $|\hat{\pi}_4\cdot\hat{\pi}_3|$ | `sub_q0` | $\omega_3/\omega_4$ | $Ne_{q0}$ | $\xi_{1,h}^{\mathrm{ens}}$ | $\xi_{1,q}^{\mathrm{ens}}$ | $\xi_{1,c}^{\mathrm{ens}}$ | $\xi_{3,q}^{\mathrm{ens}}$ | $\xi_{\pi,q}^{\mathrm{ens}}$ | `spm_c0` | $\chi_4 Ne_4$ | $s_c/s_{\mathrm{bp}}$ | $s_c/s_{\mathrm{bp,med}}$ | err at $s_c$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1e-1 | 1.4634 | 3/3 | 3.53e-2 | 5.09e-2 | 5.96e-2 | 4.93e-1 | 0.6598 | 0.6537 | 0.9963 | 0.6880 | 1.159 | 154.5 | 1.89 | 1.88 | 1.95 | 8.54 | 4.75 | 1.307 | 7.24 | 9.8 | 0.00 | 38.6 |
| 3e-2 | 0.8937 | 2/3 | 2.56e-2 | 3.60e-2 | 4.09e-2 | 3.72e-1 | 0.5466 | 0.5443 | 0.9975 | 0.8585 | 1.121 | 59.6 | 1.44 | 1.43 | 1.42 | 10.17 | 3.75 | 1.353 | 7.10 | 19.6 | 0.00 | 100.9 |
| 1e-2 | 0.5264 | 3/3 | 1.74e-2 | 3.02e-2 | 3.52e-2 | 3.21e-1 | 0.7381 | 0.7460 | 0.9973 | 0.7400 | 1.214 | 214.7 | 2.16 | 1.65 | 1.64 | 5.96 | 2.25 | 0.993 | 4.30 | 17.9 | 0.01 | 145.7 |
| 3e-3 | 0.2753 | 3/3 | 1.27e-2 | 1.68e-2 | 2.04e-2 | 2.17e-1 | 0.5897 | 0.5661 | 0.9961 | 0.9434 | 1.202 | 287.2 | 4.67 | 2.71 | 0.75 | 11.11 | 3.25 | 1.073 | 3.54 | 11.6 | 0.01 | 143.4 |
| 1e-3 | 0.1587 | 3/3 | 7.14e-3 | 9.63e-3 | 1.23e-2 | 1.26e-1 | 0.8949 | 0.9091 | 0.9958 | 0.9577 | 1.206 | 251.9 | 1.65 | 1.60 | 1.61 | 7.22 | 6.75 | 1.043 | 3.89 | 6.5 | 0.02 | 415.6 |
| 3e-4 | 0.0797 | 3/3 | 6.47e-3 | 8.84e-3 | 1.03e-2 | 1.25e-1 | 0.7402 | 0.7392 | 0.9990 | 0.9712 | 1.230 | 56.8 | 3.99 | 1.37 | 0.90 | 3.03 | 22.75 | 1.077 | 3.36 | 13.8 | 0.02 | 492.1 |
| 1e-4 | 0.0447 | 3/3 | 3.40e-3 | 4.47e-3 | 5.43e-3 | 1.18e-1 | 0.9593 | 0.9526 | 0.9993 | 0.9942 | 1.215 | 319.0 | 4.72 | 4.64 | 3.23 | 23.69 | 13.75 | 0.992 | 2.53 | 355.6 | 0.05 | 1462.9 |
| 3e-5 | 0.0231 | 3/3 | 3.07e-3 | 3.56e-3 | 4.29e-3 | 9.92e-2 | 0.9484 | 0.9408 | 0.9993 | 0.9899 | 1.207 | 178.0 | 1.73 | 1.70 | 1.57 | 8.55 | 11.75 | 1.059 | 4.79 | 85.4 | 0.07 | 2893.8 |
| 1e-5 | 0.0129 | 3/3 | 2.28e-3 | 2.70e-3 | 3.35e-3 | 7.25e-2 | 0.8795 | 0.8653 | 0.9993 | 0.9761 | 1.235 | 123.2 | 3.63 | 2.18 | 1.75 | 8.50 | 16.75 | 1.013 | 5.05 | 66.3 | 0.09 | 5003.7 |

*(Ensemble radial profiles at $N=4096$ come from `saved2d4k_profiles.npz` [`s=103`/`b2d_4k`]; `main2d` saved per-mode $\xi_1,\xi_2,\xi_3$ in CSVs without an `.npz` file because the run was halted after `s=102`.)*

#### Hybridization Bins (2D Harmonic, $p \le 10^{-2}$, all modes $m=0,1,2$)
| $\omega_2/\omega_{\mathrm{ph},1}$ | $n$ | Quartic $|\hat{\pi}_4\cdot\hat{\psi}_m|$ (IQR) | `sub_proj` | $Ne_4/Ne_2$ | Cubic $|\hat{\pi}_3\cdot\hat{\psi}_m|$ | `sub_proj` | $Ne_3/Ne_2$ | PHM $|\hat{\pi}_{\mathrm{PHM}}\cdot\hat{\psi}_m|$ | `sub_proj` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $[0.00, 0.50)$ | 50 | 0.9584 (0.779–0.994) | 0.9930 | 0.638 | 0.9455 | 0.9923 | 0.624 | 0.9607 | 0.9937 |
| $[0.50, 0.80)$ | 148 | 0.5933 (0.128–0.836) | 0.9744 | 0.261 | 0.5655 | 0.9719 | 0.248 | 0.6136 | 0.9750 |
| $[0.80, 1.00)$ | 73 | 0.4457 (0.201–0.636) | 0.9601 | 0.174 | 0.4374 | 0.9463 | 0.165 | 0.4413 | 0.9569 |
| $[1.00, 1.25)$ | 18 | 0.2346 (0.073–0.418) | 0.9804 | 0.144 | 0.2309 | 0.9725 | 0.136 | 0.2081 | 0.9795 |
| $[1.25, 1.60)$ | 7 | 0.1056 (0.055–0.369) | 0.9930 | 0.488 | 0.1774 | 0.9914 | 0.443 | 0.1205 | 0.9930 |
| $[1.60, 2.50)$ | 5 | 0.0971 (0.059–0.572) | 0.9895 | 0.312 | 0.0747 | 0.9876 | 0.334 | 0.0906 | 0.9900 |
| $[2.50, \infty)$ | 5 | 0.0334 (0.020–0.057) | 0.9997 | 0.869 | 0.0503 | 0.9995 | 0.849 | 0.0340 | 0.9997 |

*(For $\omega_2/\omega_{\mathrm{ph},1} > 1$, higher modes $m=1,2$ frequently converge back onto the softest localized excitation in the low-frequency subspace, explaining `sub_proj -> 0.9997`.)*

#### Kapteijns et al. (2020) Eqs. (15)–(16) Prefactors (2D Harmonic, $m=0$ medians)
Using Eqs. (15)–(16) of `arXiv:1912.10930v2`, $(\omega_4^2 - \omega_2^2)/\omega_4^2 \sim f(L)\omega_4^2$ and $1 - |\hat{\boldsymbol{\pi}}_4 \cdot \hat{\boldsymbol{\psi}}_0| \sim g(L)\omega_4^4$:

| $p_{\mathrm{target}}$ | $N=1024$: $f/L^2$ | $g/L^4$ | $N=4096$: $f/L^2$ | $g/L^4$ |
|---:|---:|---:|---:|---:|
| 1e-2 | 0.139 | 0.016 | 0.123 | 0.007 |
| 1e-3 | 0.562 | 0.316 | 0.865 | 0.654 |
| 1e-4 | 2.068 | 4.408 | 1.231 | 3.224 |
| 1e-5 | 4.396 | 41.588 | 6.247 | 71.963 |

Both $f(L)/L^2$ and $g(L)/L^4$ (computed in `final_summary.json` using the ensemble median $L$ per state; per-packing $L$ agrees to $\le 0.001$ in $f/L^2$) agree closely between $N=1024$ and $N=4096$ at fixed $p$, confirming the $L^2$ and $L^4$ phonon-hybridization scaling of Eqs. (20, 25), while **growing with decreasing $\delta z$** roughly as $\delta z^{-1}$ (for $f/L^2$, matching $\omega_{\mathrm{ph},1}^{-2} \propto L^2/\mu \propto L^2/\delta z$ in Eq. 24) and $\delta z^{-2}$ (for $g/L^4$, matching $\omega_{\mathrm{ph},1}^{-4}$).

### 2.2 Stage-2 Spring-Biased Bulk Catalog (2D Harmonic, $N=4096$, `seeds 701–704`, 27/28 PD)
Generated and reproduced by `spring_bias_check.py` (`max_blocks_q = max_blocks_c = 12`, `max_bias = 5`, i.e., 0–4 added contacting-bond Hookean springs with $k_b = 1.0$, using an exact Woodbury rank-$m$ update; packings archived in `data/spring_bias_packings_2d4k.npz`; `seed=702, p=1e-4` is non-PD and excluded).

| $p_{\mathrm{target}}$ | $\delta z_{\mathrm{iso}}$ | $\omega_{\min}$ | $n_q$ | $\omega_q^{\mathrm{raw}}$ | $\omega_q^{\mathrm{unb}}$ | $Ne_q$ | $\xi_{1,q}$ | `ov_unb_q` | $n_c$ | $\omega_c^{\mathrm{raw}}$ | $\omega_c^{\mathrm{unb}}$ | $Ne_c$ | $\xi_{1,c}$ | `ov_unb_c` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1e-1 | 1.4604 | 3.52e-2 | 27 | 1.17e-1 | 1.10e-1 | 40.4 | 1.75 | 1.000 | 31 | 1.50e-1 | 1.48e-1 | 46.9 | 1.75 | 1.000 |
| 3e-2 | 0.8924 | 2.66e-2 | 12 | 9.59e-2 | 7.63e-2 | 50.4 | 1.75 | 1.000 | 17 | 1.09e-1 | 1.01e-1 | 45.4 | 1.75 | 1.000 |
| 1e-2 | 0.5335 | 2.22e-2 | 20 | 6.20e-2 | 6.20e-2 | 64.3 | 1.75 | 1.000 | 17 | 7.98e-2 | 4.93e-2 | 87.9 | 1.75 | 1.000 |
| 3e-3 | 0.2854 | 1.10e-2 | 5 | 3.34e-2 | 3.34e-2 | 78.8 | 2.75 | 1.000 | 6 | 3.63e-2 | 3.03e-2 | 72.2 | 2.25 | 1.000 |
| 1e-3 | 0.1647 | 9.99e-3 | 0 | — | — | — | — | — | 5 | 3.61e-2 | 3.61e-2 | 60.3 | 1.75 | 1.000 |
| 3e-4 | 0.0855 | 6.79e-3 | 3 | 1.08e-2 | 1.08e-2 | 316.1 | 3.75 | 1.000 | 3 | 1.65e-2 | 1.65e-2 | 34.7 | 2.25 | 1.000 |
| 1e-4 | 0.0447 | 4.78e-3 | 0 | — | — | — | — | — | 1 | 1.02e-2 | 1.27e-2 | 584.7 | 2.25 | 0.246 |

Across all 147 harvested modes (`67` quartic, `80` cubic), **61/67** quartic (`53/67` with `n_springs = 0`) and **67/80** cubic (`57/80` with `n_springs = 0`) sit at exact unbiased stationary points (`ov_unb >= 0.99`), with per-pressure median overlap against the lowest harmonic mode $|\hat{\boldsymbol{\pi}}\cdot\hat{\boldsymbol{\psi}}_0| \le 0.45$ (`0.025–0.446` cubic, `0.091–0.411` quartic). In the unjamming window $\delta z \le 0.35$, `11/15` cubic modes (`13/15` with `ov_unb >= 0.99`) and `7/8` quartic modes (`8/8` with `ov_unb >= 0.99`) have `n_springs = 0`, while the single $p=10^{-4}$ cubic mode (`seed=701, n_springs=3`) relaxes to a distinct unbiased minimum (`ov_unb = 0.246`, $\omega: 1.02\times 10^{-2} \to 1.27\times 10^{-2}$). The steep drop in yield at $p \le 10^{-3}$ reflects the physical mechanism of Section 1.2: because low-$p$ buckling modes are overwhelmingly transverse ($f_\perp^2 \approx 0.999$), longitudinal Hookean springs along existing contacts add only $O(k_b u_\parallel^2) \ll k_b |\mathbf{z}_{ij}|^2$ and weakly suppress distant halos. Consequently, bulk cubic frequencies scale as $\omega_c^{\mathrm{raw}} \propto \delta z^{+0.746 \pm 0.243}$ ($\delta z \le 0.35$, $n=4$; $+0.790 \pm 0.065$ for $\delta z \le 1.0$, $n=6$) and $\omega_c^{\mathrm{unb}} \propto \delta z^{+0.552 \pm 0.300}$ ($+0.640 \pm 0.117$ for $\delta z \le 1.0$), while quartic bulk frequencies over $\delta z \le 1.0$ ($n=4$ pressures with nonzero counts) give $+0.938 \pm 0.071$ ($\omega_q^{\mathrm{unb}}$: $+0.863 \pm 0.152$). This supports faster-than-lowest-mode softening in the bulk but does **not** establish asymptotic $\omega \propto \delta z^1$ scaling.

### 2.3 3D Harmonic Spheres ($N=1000$, 6 seeds, $L \approx 11.4$ at $p=10^{-4}$)
| $p_{\mathrm{target}}$ | $\delta z_{\mathrm{iso}}$ | PD/tot | $\omega_{h0}$ | $\omega_{q0}$ | $\omega_{c0}$ | $\omega_{\mathrm{dip}}$ | $|\hat{\pi}_4\cdot\hat{\psi}_0|$ | $|\hat{\pi}_3\cdot\hat{\psi}_0|$ | $|\hat{\pi}_4\cdot\hat{\pi}_3|$ | `sub_q0` | $\omega_3/\omega_4$ | $Ne_{q0}$ | $\xi_{1,h}^{\mathrm{ens}}$ | $\xi_{1,q}^{\mathrm{ens}}$ | $\xi_{1,c}^{\mathrm{ens}}$ | `spm_c0` | $\chi_4 Ne_4$ | $s_c/s_{\mathrm{bp}}$ | $s_c/s_{\mathrm{bp,med}}$ | err at $s_c$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1e-1 | 3.8630 | 6/6 | 1.14e-1 | 1.38e-1 | 1.50e-1 | 6.00e-1 | 0.8224 | 0.8363 | 0.9917 | 0.9376 | 1.120 | 15.6 | 2.19 | 1.72 | 1.69 | 1.007 | 17.65 | 6.8 | 0.02 | 13.9 |
| 3e-2 | 2.2804 | 6/6 | 5.00e-2 | 5.52e-2 | 6.71e-2 | 4.54e-1 | 0.9552 | 0.9503 | 0.9952 | 0.9845 | 1.106 | 48.1 | 2.89 | 2.10 | 1.92 | 1.351 | 11.10 | 9.8 | 0.03 | 25.7 |
| 1e-2 | 1.3138 | 6/6 | 3.86e-2 | 4.92e-2 | 5.79e-2 | 2.91e-1 | 0.9251 | 0.8743 | 0.9917 | 0.9751 | 1.187 | 79.1 | 2.88 | 2.00 | 1.25 | 1.024 | 11.95 | 35.7 | 0.05 | 31.7 |
| 3e-3 | 0.7189 | 6/6 | 2.27e-2 | 2.50e-2 | 2.91e-2 | 2.37e-1 | 0.9287 | 0.9498 | 0.9940 | 0.9891 | 1.180 | 51.3 | 3.21 | 2.14 | 1.53 | 1.178 | 8.39 | 60.2 | 0.05 | 102.5 |
| 1e-3 | 0.4086 | 6/6 | 1.63e-2 | 1.84e-2 | 2.24e-2 | 2.00e-1 | 0.9490 | 0.9357 | 0.9931 | 0.9866 | 1.184 | 76.5 | 2.21 | 2.23 | 1.73 | 1.033 | 9.23 | 67.3 | 0.08 | 237.9 |
| 3e-4 | 0.2233 | 4/6 | 1.28e-2 | 1.49e-2 | 1.85e-2 | 1.81e-1 | 0.9426 | 0.9331 | 0.9970 | 0.9779 | 1.245 | 49.7 | 1.78 | 2.29 | 1.34 | 0.998 | 8.90 | 41.9 | 0.14 | 591.4 |
| 1e-4 | 0.1259 | 5/6 | 8.35e-3 | 9.83e-3 | 1.19e-2 | 1.56e-1 | 0.8545 | 0.8693 | 0.9990 | 0.9784 | 1.209 | 25.7 | 1.66 | 1.63 | 1.63 | 1.043 | 9.50 | 39.9 | 0.09 | 68.6 |

### 2.4 2D Hertzian Comparison ($\alpha=5/2$, $N=1024$, 7 seeds, $m=0$)
| $p_{\mathrm{target}}$ | $\delta z_{\mathrm{iso}}$ | `harm` $\chi \le 0$ | `quartic` ok | `cubic` ok ($\chi \le 0$) | `phm` ok ($\chi \le 0$) | $|\hat{\pi}_{\mathrm{PHM}}\cdot\hat{\psi}_0|$ | $\omega_{h0}/\sqrt{\bar{k}_{\mathrm{eff}}}$ | $\omega_{c0}/\sqrt{\bar{k}_{\mathrm{eff}}}$ | $s_c/s_{\mathrm{bp,med}}$ | err at $s_c$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1e-1 | 1.9746 | 1/7 | 6/7 | 7/7 (3/7) | 7/7 (0/7) | 0.8644 | 6.37e-2 | 1.01e-1 | 0.00 | 0.6 |
| 1e-2 | 1.1504 | 6/7 | 1/7 | 7/7 (7/7) | 7/7 (4/7) | 0.7233 | 4.83e-2 | 1.51e-1 | 0.00 | 0.2 |
| 1e-3 | 0.5374 | 7/7 | 0/7 | 7/7 (7/7) | 7/7 (5/7) | 0.8652 | 2.85e-2 | 9.01e-2 | 0.00 | 0.5 |
| 1e-4 | 0.2390 | 6/7 | 1/7 | 7/7 (7/7) | 7/7 (4/7) | 0.8436 | 1.80e-2 | 7.58e-2 | 0.00 | 0.1 |
| 1e-5 | 0.1022 | 7/7 | 0/7 | 7/7 (7/7) | 7/7 (4/7) | 0.8678 | 1.09e-2 | 7.11e-2 | 0.00 | 0.1 |

### 2.5 Bootstrap Power-Law Fits (2000 resamples; unjamming window $\delta z \le 0.35$ in 2D, $\le 0.85$ in 3D)
| Observable | 2D $N=1024$ ($n=6$) | 2D $N=4096$ ($n=6$) | 3D $N=1000$ ($n=4$) | Predicted |
|---|---:|---:|---:|---:|
| $\delta z_{\mathrm{iso}}$ vs $p$ | $+0.556 \pm 0.012$ | $+0.540 \pm 0.004$ | $+0.512 \pm 0.038$ | $+0.5$ |
| $\mu$ vs $\delta z_{\mathrm{iso}}$ | $+1.115 \pm 0.066$ | $+1.086 \pm 0.297$ | $+0.823 \pm 0.134$ | $+1.0$ |
| $\omega_c^{\mathrm{bulk}}$ vs $\delta z$ (Stage-2) | — | **$+0.746 \pm 0.243$** (95% CI `[+0.013,+1.190]`, $n=4$); $+0.790\pm 0.065$ (CI `[+0.661,+0.907]`, $\delta z\le 1$, $n=6$) | — | $+1.0$ |
| $\omega_q^{\mathrm{bulk}}$ vs $\delta z$ (Stage-2) | — | $+0.938 \pm 0.071$ (CI `[+0.847,+0.991]`, $\delta z\le 1$, $n=4$; `0` at $10^{-3},10^{-4}$) | — | $+1.0$ |
| $\omega_{q0}$ vs $\delta z$ (lowest) | $+0.617 \pm 0.060$ | $+0.590 \pm 0.062$ | $+0.515 \pm 0.164$ | $+0.8$ (Weibull) |
| $\omega_{c0}$ vs $\delta z$ (lowest) | $+0.612 \pm 0.060$ | $+0.590 \pm 0.058$ | $+0.491 \pm 0.168$ | $+0.8$ (Weibull) |
| $\omega_{\mathrm{dip},q}^{\mathrm{nohalo}}$ vs $\delta z$ | $+0.468 \pm 0.135$ | $+0.666 \pm 0.067$ | $+0.752 \pm 0.183$ | $+1.0$ |
| $\omega_{\mathrm{dip}}$ (Rayleigh) vs $\delta z$ | $+0.235 \pm 0.045$ | $+0.287 \pm 0.078$ | $+0.230 \pm 0.062$ | $+1.0$ (if pure core) |
| $\xi_{1,\mathrm{dip}}^{\mathrm{ens}}$ vs $\delta z$ ($p$) | — | $-0.745 \pm 0.208$ ($-0.403\pm 0.110$) | $+0.153\pm 0.085$ (box-limited) | $-0.5$ ($-0.25$) |
| $\xi_{\pi,q0}^{\mathrm{ens}}$ vs $\delta z$ ($p$) | — | $-0.432 \pm 0.282$ ($-0.233\pm 0.151$) | box-saturated ($4.25$) | $-0.5$ ($-0.25$) |
| $\xi_{1,c}^{\mathrm{bulk}}$ vs $\delta z$ (Stage-2) | — | $-0.046 \pm 0.163$ ($n=4$, $R^2=0.086$; $\xi_{1,q}^{\mathrm{bulk}}$: $-0.355\pm 0.129$, $\delta z\le 1$, $n=4$) | — | $-0.5$ |
| $s_{c0}$ vs $\delta z$ | $+0.332 \pm 0.106$ | $+0.539 \pm 0.080$ | $+0.623 \pm 0.386$ | $+0.5$ |
| $s_{\mathrm{bp,med},0}$ vs $\delta z$ | **$+1.028 \pm 0.021$** | **$+1.192 \pm 0.033$** | **$+0.996 \pm 0.118$** | $+1.0$ (if $u_\parallel\sim\delta z$) |
| $\mathrm{spm}_{c0}$ vs $\delta z$ | $+0.034 \pm 0.013$ | $+0.015 \pm 0.013$ | $+0.068 \pm 0.070$ | $0$ |
| $\chi_4 Ne_4$ vs $\delta z$ | $+0.100 \pm 0.054$ | $-0.098 \pm 0.130$ | $-0.058 \pm 0.110$ | $0$ |

---

## 3. Scope, Limitations, and Reproduction

### Limitations / What Remains Open
- **Core-size exponent not converged at $N \le 4096$:** Shimada et al. (2018) required $N=1.024\times 10^6$ ($L=100$) in 3D at $p=10^{-3}$ because $\xi_3 \approx 10\xi_1$ reaches the box size. Our 3D runs ($N=1000$, $L\approx 11.4$) and 2D runs ($N=4096$, $L\approx 75$, 3 chains; $N=1024$, 14 chains) confirm overlap/hybridization, harmonic-vs-Hertzian dichotomy, $\tau_3^2\sim\kappa_3\chi_3$, $\chi_4 Ne_4 \sim O(1)$, and contact-breaking breakdown cleanly, but leave a precision measurement of $\xi_1,\xi_2,\xi_3 \propto \delta z^{-1/2}$ and $Ne \propto \delta z^{-1}$ (requiring $N \ge 10^5$–$10^6$ in 3D / $N \ge 10^4$–$10^5$ with large ensembles in 2D) **open**.
- **Low Stage-2 yield at $p \le 10^{-3}$:** In our 4-chain `spring_bias_2d4k.csv` catalog (`seeds 701–704`, 27/28 PD packings, 12 blocks/packing, up to 4 contacting-bond bias springs), yields drop sharply at $p \le 10^{-3}$ (`n_q = 0, 3, 0` and `n_c = 5, 3, 1` at $p = 10^{-3}, 3\times 10^{-4}, 10^{-4}$) because longitudinal springs along existing contacts weakly stiffen transverse buckling modes ($f_\perp^2 \approx 0.999$). Larger ensembles and transverse/non-contacting biasing schemes are needed to pin down the bulk $\omega_c^{\mathrm{bulk}}$ and $\omega_q^{\mathrm{bulk}}$ exponents in the $\delta z \to 0^+$ limit.
- **Unresolved `N=4000` 3D chain:** Pre-generated `l3d_4k` ran out of wall-time before completing Newton polish; 3D finite-size scaling above $N=1000$ remains open.
- **Fixed-box shear instabilities near unjamming:** 12/122 (2D $N=1024$), 1/26 (2D $N=4096$), and 1/39 (3D $N=1000$) PD packings have $\mu \le 0$ at fixed periodic box shape; shear-stabilized packings and quasistatic shear toward yielding remain open.
- **No `main2d` $N=1024$ `.npz` profile file:** `main2d` was halted during `N=4096` generation, so ensemble `.npz` profiles cover 2D $N=4096$ (`saved2d4k_profiles.npz`), 3D $N=1000$ (`saved3d_profiles.npz`, `extra3d_profiles.npz`), and 2D Hertzian $N=1024$ (`hertz2d_profiles.npz`, `hertz2d_b_profiles.npz`).

### Exact References Opened
1. G. Kapteijns, D. Richard, and E. Lerner, *Nonlinear quasilocalized excitations in glasses: True representatives of soft spots*, Phys. Rev. E **101**, 032130 (2020) — opened `arXiv:1912.10930v2` (full HTML).
2. M. Shimada, H. Mizuno, M. Wyart, and A. Ikeda, *Spatial structure of quasi-localized vibrations in nearly jammed amorphous solids*, Phys. Rev. E **98**, 060901(R) (2018) — opened `arXiv:1804.08865v1` (full HTML) and v2 abstract.
3. D. Richard, G. Kapteijns, and E. Lerner, *Detecting low-energy quasilocalized excitations in computer glasses*, `arXiv:2303.12887v1` (2023) — opened full HTML.
4. J. A. Giannini, E. Lerner, F. Zamponi, and M. L. Manning, *Scaling regimes and fluctuations of observables in computer glasses approaching the unjamming transition*, J. Chem. Phys. **160**, 034502 (2024) — opened `arXiv:2309.08784v2` (full HTML).
5. Later abstracts opened via arXiv: `2610.09619`, `2608.20049`, `2607.23603`, `2605.04986`, `2512.03407`, `2404.12735`, `2312.06427` (none test cubic/quartic NQEs approaching unjamming in repulsive harmonic sphere packings). Exact queries recorded in `searches.txt`.

### Reproduction Command (self-contained)
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" \
  python3 reproduce_verify.py
```
This runs in a few seconds, verifies all exact 60-digit `Decimal` derivatives & geometric identities, recomputes every summary table from the shipped `data/` files, checks exact agreement with `data/final_summary.json` to `<1e-12`, verifies the shipped Stage-2 packings archive (`data/spring_bias_packings_2d4k.npz`) and catalog (`data/spring_bias_2d4k.csv`), and reports exact convergence diagnostics. To regenerate the Stage-2 spring-biased catalog directly from the shipped packings run `python3 spring_bias_check.py --from-packings --workers 2` (or omit `--from-packings` to regenerate both the 4-chain $N=4096$ packings and `data/spring_bias_2d4k.csv` from scratch); full main-ensemble regeneration uses `hybrid_suite.py` (`--suite main2d|main3d|hertz2d --workers 2`).
