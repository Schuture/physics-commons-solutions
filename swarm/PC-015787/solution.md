# A Unified Generalized Multi-Redshift Mass-Sheet and Shape Transformation (GMST) Formalism for Cluster-Scale Time-Delay Cosmography

**Problem ID:** PC-015787  
**Verdict target:** `result` (constructs and applies an explicit residual mass-sheet and shape-degeneracy marginalization formalism to two real published cluster-lensed supernova systems, MACS J0138.0$-$2155 [SNe Encore & Requiem] and PLCK G165.7+67.0 [SN H0pe], while explicitly documenting remaining open extensions listed under *Still Open*).

---

## 1. Summary of Main Results

We formulate and apply the **Generalized Multi-Redshift Mass-Sheet and Shape Transformation (GMST)** formalism for cluster-scale time-delay cosmography, unifying four recent ingredients that previously existed separately: (i) multi-plane line-of-sight (LOS) effective angular diameter distances (Teodori 2026, `arXiv:2602.02802`), (ii) position-preserving local shape degeneracies (ShaDes) in $\ker[\mathsf{A}]$ bounded by convergence positivity, multiplicity, and parity (Williams et al. 2026, `arXiv:2609.27147`; Meena et al. 2026, `arXiv:2610.15999`), (iii) the mass-sheet-invariant contrast likelihood $\mathcal{L}^{\rm C}$ removing the hidden source-position prior (Lombardi 2026, `arXiv:2612.02902`), and (iv) Bayesian marginalization over Type Ia supernova (SN Ia) absolute magnifications (Pascale et al. 2025, `arXiv:2403.18902`) and spherical Jeans stellar kinematics of the brightest cluster galaxy (BCG) and member galaxies (Granata et al. 2025, `arXiv:2412.13250`). This directly addresses the residual-MSD gap highlighted in Treu (2026, `arXiv:2610.19598`, Sec. IV.D) and complements parametric multi-model comparisons such as Bazzanini et al. (2026, `arXiv:2606.25205v4`, Sec. 4.4), which note that Bayesian model averaging over three halo parametrizations is a first robustness assessment rather than a full exploration of lens-model systematics.

Key quantitative findings on real published cluster data:

1. **Multi-redshift compensation (defeating rigid-model multi-$z$ breaking):** On MACS J0138.0$-$2155 (23 gold multiple images across 8 systems and 4 spectroscopic redshifts $z_s \in \{0.767, 1.949, 3.152, 3.420\}$, lever arm $\Delta w = 0.40$), a smooth $H^1$-regularized compensating perturbation $\mathcal{P}_{\rm comp}(\lambda_{\rm int}, \boldsymbol{\kappa}_{\rm los}, r_c)$ absorbs the entire multi-redshift deflection mismatch of an internal mass sheet $\lambda_{\rm int} = 1 - \kappa_c$ simultaneously at all 23 image positions to $\|\mathsf{A}\mathbf{m}_{\rm comp} + \mathsf{C}_{\rm off}\mathbf{c}_{\rm comp} - \mathbf{r}\|_\infty \le 1.0\times 10^{-11}$ arcsec (reducing the maximum deflection residual from `0.3659"` for an uncompensated uniform sheet `m=0` at $\lambda_{\rm int}=0.90$ to `0.2129"` $= 0.90 \times 0.2365"$, i.e., exact baseline residual scaling) at a cost of only $\mathrm{rms}(\Delta\kappa_{\rm comp}) = 0.02066$ per $|\Delta\lambda_{\rm int}| = 0.10$ ($0.01536$ if constant source offsets $\mathbf{c}_s$ are permitted; $0.01568$ in the continuum basis limit $s/s_{\rm crit} = 0.25$). Across $\lambda_{\rm int} \in [0.90, 1.25]$, all 23 images preserve exact positions, parities, and $\kappa \ge 0$, with $\Delta t_{1b,1a}$ and $\Delta t_{1d,1a}$ shifting by $\sim 74\text{--}75\%$ of the pure single-plane MST rate ($\Delta t \propto \lambda_{\rm int}$).
2. **Hidden source-position prior vs. contrast likelihood:** On the same 23 MACS J0138 images, the exact single-plane MST invariance holds to $|\Delta\log\mathcal{L}^{\rm C}| \le 1.5\times 10^{-11}$ across $\lambda \in [0.7, 1.3]$ while the default marginalized likelihood $\mathcal{L}^{\rm G}$ shifts by exact $2K\ln\lambda$ ($-5.7066$ vs. $-5.7068$ at $\lambda=0.7$; $+4.1976$ vs. $+4.1978$ at $\lambda=1.3$ for $K=8$). Along the multi-redshift GMST ($\lambda_{\rm int} \in [0.85, 1.15]$), $\log\mathcal{L}^{\rm C}$ varies by only $0.26$ nats (solely from the Jacobian acting on the nonzero baseline residual $\chi^2_0 = 3.40$), whereas $\log\mathcal{L}^{\rm G}$ shifts by $+8.12$ nats, artificially breaking the degeneracy. In a free-sheet parametric fit, $\mathcal{L}^{\rm G}$ shifts $\kappa_0$ from $+0.047$ ($\mathcal{L}^{\rm C}$) to $+0.082$.
3. **Limber LOS variance vs. internal sheet masking:** Using a flat-$\Lambda$CDM nonlinear (Eisenstein–Hu + Takahashi et al. 2012 Halofit) Limber integral (20" top-hat smoothing, converged to 6 significant digits), the differential convergence dispersions relative to $z_{\rm SN} = 1.949$ are $\sigma(\Delta\kappa_{1.949,0.767}) = 0.0062$, $\sigma(\Delta\kappa_{1.949,3.152}) = 0.0027$, and $\sigma(\Delta\kappa_{1.949,3.420}) = 0.0031$. Thus cosmological LSS alone rarely masks a $|\kappa_c| = 0.10$ internal sheet (median $\mathrm{rms}\,\Delta\kappa_{\rm comp} = 0.02074$ with LOS vs. $0.02066$ without, 5th percentile $0.01206$), whereas for $|\kappa_c| = 0.03$ it cuts the 5th-percentile compensating cost by $60\%$ ($0.00620 \to 0.00248$).
4. **Explicit residual-MSD + ShaDes error budget for MACS J0138.0$-$2155 (SN Encore) under the stated Gaussian prior:**
   - *Short baseline $\Delta t_{1b,1a} = -39.8^{+3.9}_{-3.3}$ days (current — prior-free prediction vs. cutoff-sensitive $H_0$):* Without ShaDes, `comp_only_no_ShaDes` + Limber LOS + full SN Ia magnification + BCG kinematics gives $\lambda_{\rm int} = 1.023 \pm 0.091$ and $\Delta t_{1b,1a} = -36.0 \pm 2.4$ d ($6.8\%$, $H_0 = 65.5^{+8.5}_{-7.0}\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$; compared to $63.9^{+7.0}_{-5.4}$ with no MSD). Adding smooth homogeneous ShaDes ($\sigma_{\Delta\kappa} = 0.02$, macro-multiplicity enforced) inflates $\sigma(\Delta t_{1b,1a})$ to $12.6$ days ($33.2\%$, $H_0 = 76.4^{+23.9}_{-22.8}$), and $\sigma_{\Delta\kappa} = 0.05$ (`map_H1`, $N_{\rm MC} = 20{,}000$, ESS $= 642.0$) inflates it to $25.3$ days ($54.1\%$, $\Delta t_{1b,1a} = -46.8 \pm 25.3$ d). Because the short-baseline fractional model uncertainty exceeds $30\text{--}50\%$, $\Delta t_{1b,1a}$ is the **prior-free prediction**: translating it to $H_{0,\rm now}$ via $P(H_0) = P_0(H_0)\int d(\Delta t_{\rm mod})\,p(\Delta t_{\rm mod})\,p(\Delta t_{\rm obs} \mid (70/H_0)\Delta t_{\rm mod})$ exhibits strong upward skew (from the $+H_0$ slice width in the convolution plus truncation at $\Delta t_{1b,1a} < 0$) and **strong prior/cutoff sensitivity** at $\sigma_{\Delta\kappa}=0.05$ (`SNfull+BCG`, $N_{\rm MC}=20{,}000$): $H_{0,\rm now} = 90.3^{+26.0}_{-31.7}$ (mean $88.2$, std $25.5$) on flat $[30, 130]$, **$106.2^{+45.7}_{-41.5}$** (mean $108.0$, std $40.2$, a $+15.9$ median jump from lifting the hard upper cutoff) on flat $[20, 200]$, and $78.8^{+31.1}_{-30.8}$ (mean $79.0$, std $26.9$) on log-flat $[30, 130]$ ($P_0(H_0) \propto 1/H_0$).
   - *Long reappearance baseline $\Delta t_{1d,1a} \approx 3168$ days (forecast, 1% timing error):* Under the exact same GMST marginalization with current full SN Ia (incl. micro/millilensing) + BCG kinematics, $H_0 = 71.5 \pm 5.1\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$ ($7.1\%$ in $\Delta t_{1d,1a}$) at $\sigma_{\Delta\kappa}=0.02$ (`dk02_highESS_30k`, $N_{\rm MC}=30{,}000$, ESS $= 4583.8$), $67.9^{+4.0}_{-2.9}$ ($7.6\%$ in $\Delta t_{1d,1a}$) at $\sigma_{\Delta\kappa}=0.02$ with macro-multiplicity (ESS $= 172.2$), and $71.3^{+6.0}_{-5.8}$ ($8.0\%$ in $\Delta t_{1d,1a}$) at $\sigma_{\Delta\kappa}=0.05$ (ESS $= 642.0$).
   - *ShaDes erode template-level SN Ia magnification breaking:* If microlensing and millilensing uncertainties were eliminated (`SNphot`: $\mu_{1a} = 21.8^{+1.2}_{-1.3}$, $\mu_{1b} = 32.4^{+2.4}_{-2.2}$), a rigid compensated sheet (`comp_only_no_ShaDes`) pins $\lambda_{\rm int} = 1.141 \pm 0.041$ and future $H_0 = 76.9^{+2.4}_{-2.3}$ (std $2.27$, $3.0\%$). Turning on even smooth $2\%$ rms ShaDes (`dk02_highESS_30k`, $N_{\rm MC}=30{,}000$, ESS $= 383.0$) lets local $\Delta\kappa$ and shear at images `1a`/`1b` decouple $\mu_{1a}, \mu_{1b}$ from the global sheet, shifting $\lambda_{\rm int} = 1.034 \pm 0.092$ and more than doubling the future $H_0$ error to $72.0^{+5.1}_{-4.8}$ (std $4.81$, $6.7\%$).
   - *BCG vs. member kinematics caveat:* Inside the Granata et al. (2025) BCG aperture $R_{\rm ap} = 0.6''$ ($2.89$ kpc), $71.8\%$ of the projected mass belongs to the BCG itself and $28.2\%$ to DM+other components (dropping to $40.7\%$ BCG / $59.3\%$ DM+other inside $R_{\rm eff} \approx 2.5'' = 12$ kpc). Under global-MST scaling (plus the optimistic 3D-localization and SIS caveats in Sec. 2.3), adding the 13 members shrinks $\sigma(\Delta t_{1d,1a})/\Delta t_{1d,1a}$ from $7.6\%$ to $2.4\%$ (`dk=0.02` + macro-multiplicity, ESS $= 52.6$), but that gain disappears if the internal sheet acts only on the smooth DM halo while member galaxies remain fixed.
   - *Finite-core internal sheet:* For cored sheets $\kappa_c(\theta) = \kappa_{c0} r_c^2/(\theta^2 + r_c^2)$ with $r_c \ge 10''$ at $\lambda_{\rm int} = 0.90$, the 3D mass contribution inside $R_{\rm ap}=0.6''$ shifts $\sigma_{\rm BCG}^2/\sigma_{\rm BCG,0}^2$ by only $+0.0030$ ($0.9052$ vs. $0.9022$ at $r_c = \infty$).
5. **Re-analysis of PLCK G165.7+67.0 (SN H0pe) with continuous $\lambda_l$:** Extending the discrete 7-model magnification weighting of Pascale et al. (2025) (`arXiv:2403.18902`, Table 1) with an explicit continuous residual-MST parameter $\lambda_l$ per model ($\Delta t \to \lambda_l \Delta t$, $\mu \to \lambda_l^{-2}\mu$, preserving the MST-invariant combination $\Delta t \sqrt{\mu}$) reduces Model 5's dominance in `phot_spec` from weight $0.87$ ($N_{\rm eff} = 1.32$, $H_0 = 73.9^{+6.8}_{-5.4}$) to $0.67$ ($N_{\rm eff} = 2.01$, $\lambda = 1.040 \pm 0.064$, $H_0 = 76.0^{+8.7}_{-6.9}$) for $\sigma_\lambda = 0.10$, and to $0.42$ ($N_{\rm eff} = 3.36$, $\lambda = 1.127 \pm 0.134$, $H_0 = 79.9^{+11.5}_{-8.8}$) for a flat prior $\lambda \in [0.5, 1.5]$. Notably, the upward shift $\lambda > 1$ ($\mu \to \lambda^{-2}\mu < \mu$) acts in the same direction as the $>1$ mag magnification overestimate reported independently across SN H0pe lens models by Agrawal et al. (2026, `arXiv:2510.07637v2`, Abstract).

---

## 2. Exact Mathematical Formalism

Consider a baseline cluster mass model $\mathcal{M}_0(\boldsymbol{\theta})$ at deflector redshift $z_d$, normalized to a reference source redshift $z_r$ (here $z_r = z_{\rm SN} = 1.949$), with $N$ observed multiple images at $\boldsymbol{\theta}_i$ belonging to $K$ source families at redshifts $z_{s,k}$. Define the FRWL angular diameter distance ratio $w_k \equiv \frac{D_A(z_d, z_k)/D_A(0, z_k)}{D_A(z_d, z_r)/D_A(0, z_r)}$ (so $w_r = 1$) and time-delay scale $\tau_0 \equiv \frac{1+z_d}{c} D_A(0, z_d)$.

### 2.1 Multi-Plane Lens Equation with Internal Sheet, LOS Sheets, and Shape Perturbation

In the thin-sheet tidal approximation (neglecting $\mathcal{O}(\Gamma_{\rm los}^2)$ and $\mathcal{O}(\Gamma_c \Gamma_{\rm los}) \sim 10^{-3}$ shear cross-terms; Teodori 2026 Eqs. 1, 20–28, 55), let $\kappa_d \equiv \kappa_{\rm los}(z_d, 0)$, $\kappa_k \equiv \kappa_{\rm los}(z_k, 0)$, and $\kappa_{kd} \equiv \kappa_{\rm los}(z_k, z_d)$. Define the LOS-dressed distance ratio
$$\hat{w}_k \equiv w_k \frac{1 - \kappa_{kd}}{1 - \kappa_k} \frac{1 - \kappa_r}{1 - \kappa_{rd}}, \qquad \hat{w}_r = 1.$$
Define the effective cluster potential at $z_r$:
$$\psi_{\rm eff}(\boldsymbol{\theta}) = \lambda_{\rm int}\,\psi_0(\boldsymbol{\theta}) + (1 - \lambda_{\rm int})\,\psi_c(\boldsymbol{\theta}; r_c) + \sum_{j=1}^{N_c} m_j \psi_j(\boldsymbol{\theta}),$$
where $\kappa_c \equiv 1 - \lambda_{\rm int}$, $\psi_c(\boldsymbol{\theta}; r_c)$ is either the exact uniform sheet ($\frac{1}{2}|\boldsymbol{\theta}|^2$ for $r_c = \infty$) or a cored sheet $\kappa_c(\theta) = r_c^2/(\theta^2 + r_c^2)$ with exact analytic 3D Abel deprojection $\rho_c(r) = \frac{\Sigma_{\rm crit} r_c}{2(r^2+r_c^2)^{3/2}}$ and $M_{3{\rm D},c}(r) = 2\pi \Sigma_{\rm crit} r_c^2 [\operatorname{arsinh}(r/r_c) - r/\sqrt{r^2+r_c^2}]$ (vanishing identically at $r_c = \infty$), and $\{\psi_j\}_{j=1}^{N_c}$ are compact basis functions (Plummer, Meena et al. 2026 Eq. 3; Gaussian cross-check).

Relating the physical cluster deflection $\boldsymbol{\alpha}_{\rm true}$ on the lens plane $\boldsymbol{\beta}_d = (1-\kappa_d)\boldsymbol{\theta}$ via $\frac{1-\kappa_{rd}}{1-\kappa_r}\frac{D_{rd}}{D_r}\boldsymbol{\alpha}_{\rm true}((1-\kappa_d)\boldsymbol{\theta}) = \boldsymbol{\alpha}_{\rm eff}(\boldsymbol{\theta})$, the lens equation at source redshift $z_k$ reads
$$\frac{\boldsymbol{\beta}_k(\boldsymbol{\theta})}{1 - \kappa_k} = \boldsymbol{\theta} - \hat{w}_k \boldsymbol{\alpha}_{\rm eff}(\boldsymbol{\theta}).$$

### 2.2 Exact Multi-Redshift Compensation & Decomposition

Requiring every observed image $\boldsymbol{\theta}_i$ (in source family $s(i)$ at redshift $z_k$) to satisfy $\boldsymbol{\theta}_i - \hat{w}_k(\lambda_{\rm int}\boldsymbol{\alpha}_0 + \kappa_c\boldsymbol{\alpha}_c + \boldsymbol{\alpha}_{\mathcal{P}}) = \lambda_s \boldsymbol{\beta}_s^{(0)} + \mathbf{c}_s$ (where $\boldsymbol{\beta}_s^{(0)} = \boldsymbol{\theta}_i - w_k \boldsymbol{\alpha}_0(\boldsymbol{\theta}_i)$ for an exact baseline) yields the **exact linear constraint system**
$$\mathsf{A}\,\mathbf{m} + \mathsf{C}_{\rm off}\,\mathbf{c} = \mathbf{r}(\lambda_{\rm int}, \boldsymbol{\kappa}_{\rm los}, r_c),$$
where row block $i$ of $\mathsf{A} \in \mathbb{R}^{2N\times N_c}$ is $[\boldsymbol{\alpha}_j(\boldsymbol{\theta}_i)]_{j=1}^{N_c}$, row block $i$ of $\mathsf{C}_{\rm off}$ is $+\hat{w}_{k(i)}^{-1}\mathbb{I}_2$ on the columns of source $s(i)$ (implemented via `GMSTOperator.build_c_off` and recomputed with per-draw $\hat{w}_{k(i)}$ when `include_los=True`), and
$$\mathbf{r}_i = \frac{1 - \lambda_s}{\hat{w}_k}\,\boldsymbol{\theta}_i + \left(\lambda_s \frac{w_k}{\hat{w}_k} - \lambda_{\rm int}\right)\boldsymbol{\alpha}_0(\boldsymbol{\theta}_i) - (1 - \lambda_{\rm int})\boldsymbol{\alpha}_c(\boldsymbol{\theta}_i; r_c).$$
We use $\lambda_s = \lambda_{\rm int}$ (`same`; Teodori's choice $\lambda_s = \lambda_{\rm int}\hat{w}_k/w_k$ cancels the $\boldsymbol{\alpha}_0$ term).

**Limiting cases (verified analytically and numerically):**
- *Single source plane ($w_k \equiv 1$, $\boldsymbol{\kappa}_{\rm los} = 0$, $r_c = \infty$, $\mathbf{c} = 0$):* $\mathbf{r} \equiv \mathbf{0} \implies \mathbf{m}_{\rm comp} \equiv \mathbf{0}$, recovering Falco et al. (1985) MST identically ($\Delta t \to \lambda_{\rm int}\Delta t$, $\mu \to \lambda_{\rm int}^{-2}\mu$).
- *Pure homogeneous ShaDes ($\lambda_{\rm int} = 1$, $\boldsymbol{\kappa}_{\rm los} = 0$):* $\mathbf{r} \equiv \mathbf{0} \implies \mathbf{m} \in \ker[\mathsf{A}]$ (Meena et al. 2026 Eqs. 1–2).
- *General multi-redshift GMST:* Given a positive-definite prior metric $\mathsf{M}$ on $\mathbb{R}^{N_c}$ (we test `basis_l2`, `map_L2` $= \langle (\Delta\kappa)^2\rangle_{\rm ell}$, `map_H1` $= \langle (\Delta\kappa)^2 + s_{\rm crit}^2|\nabla\Delta\kappa|^2\rangle_{\rm ell}$, and `LTM` weighted by $(\kappa_0(\boldsymbol{\theta}_c)+0.05)^{-2}$), the unique minimum-$\mathsf{M}$-norm compensating solution is
  $$\mathbf{m}_{\rm comp} = \mathsf{M}^{-1}\mathsf{A}^{\mathsf T}(\mathsf{A}\mathsf{M}^{-1}\mathsf{A}^{\mathsf T})^{-1}\mathbf{r}$$
  (extended by the KKT saddle system with `C_off = +1/w_hat_k` when $\mathbf{c} \neq \mathbf{0}$). The general exact-position solution is $\mathbf{m} = \mathbf{m}_{\rm comp} + \mathbf{m}_{\rm hom}$, with $\mathbf{m}_{\rm hom} \in \ker[\mathsf{A}]$ drawn from $\mathcal{N}(0, \sigma_{\Delta\kappa}^2 (\mathsf{M}|_{\ker})^{-1})$ normalized so $\mathbb{E}[\mathrm{rms}(\Delta\kappa_{\rm hom})^2] = \sigma_{\Delta\kappa}^2$.
- *Finite positional uncertainty (`ShaDes+`):* Incorporating Lombardi's (2026) linearized contrast precision $\mathsf{\Theta}_{\rm cont}$ on deflections (eliminating per-family constant source shifts analytically), the Bayesian Gaussian posterior over all $N_c$ coefficients around $\mathbf{m}_{\rm comp}$ is $\delta\mathbf{m} \sim \mathcal{N}\!\left(\mathbf{0},\, [\mathsf{M}/z_{\rm scale}^2 + \mathsf{A}^{\mathsf T}\mathsf{\Theta}_{\rm cont}\mathsf{A}]^{-1}\right)$.

### 2.3 Observables and Physical Bounds

1. **Arrival times at $z_r$:** Matching Teodori (2026) Eq. (46) and Meena et al. (2026) Eq. (7),
   $$\tau(\boldsymbol{\theta}; \boldsymbol{\beta}_r) = \tau_0 \frac{D_r}{D_{rd}} \frac{(1-\kappa_d)(1-\kappa_r)}{1-\kappa_{rd}} \left[\frac{1}{2}|\boldsymbol{\theta} - \boldsymbol{\beta}_{\rm eff}|^2 - \psi_{\rm eff}(\boldsymbol{\theta})\right],$$
   where $\boldsymbol{\beta}_{\rm eff} = \lambda_{\rm int}\boldsymbol{\beta}_r^{(0)} + \mathbf{c}_r$ in exact-position mode, and is updated to the inverse-covariance ($B_k$-)weighted perturbed source mean across the observed images of each family in finite-$\sigma_{\rm pos}$ (`ShaDes+`) mode.
2. **Magnifications:** $\mu_i = \bigl[(1-\kappa_{k(i)})^2 \det(\mathbb{I} - \hat{w}_{k(i)} \nabla\boldsymbol{\alpha}_{\rm eff}(\boldsymbol{\theta}_i))\bigr]^{-1}$.
3. **Physical surface mass density positivity:** $\kappa_{\rm phys} \propto \kappa_{\rm eff}(\boldsymbol{\theta}) \ge 0$ everywhere on the active image-plane grid.
4. **Parity, local image type, arrival-time order, and multiplicity:** Preserve $\mathrm{sgn}(\det A_i)$ and eigenvalue signs (minimum/saddle/maximum) at all 23 observed images; enforce $\Delta t_{1b,1a} < 0 < \Delta t_{1d,1a}$; and check image multiplicity via vectorized grid triangle-containment (both *strict*, requiring exact baseline counts `[7,5,5,7,7,7,3,3]`, and *macro*, allowing `{5, 7}` — i.e., `0` or `+2` extra images above the smooth count of 5 — on systems `0, 3, 4, 5` near the unresolved jellyfish galaxy JF2 micro-caustic and exact `[5, 5, 3, 3]` on systems `1, 2, 6, 7`).
5. **BCG and member stellar kinematics:** Because both Abel inversion and the Mamon & Łokas (2005) spherical Jeans integral (constant stellar anisotropy $\beta_{\rm anis} \sim \mathcal{U}(-0.3, 0.3)$, Hernquist light profile with $r_{\rm eff}=12$ kpc, aperture $R_{\rm ap}=0.6''$, Gaussian seeing FWHM $= 0.8''$) are strictly linear in $\kappa(R)$, we precompute the linear functional
   $$\sigma_{\rm los,BCG}^2 = \frac{1-\kappa_r}{1-\kappa_{rd}}\left[\lambda_{\rm int} w_0(\beta_{\rm anis}) + (1-\lambda_{\rm int}) w_{\rm sh}(\beta_{\rm anis}; r_c) + \mathbf{w}_{\rm B}(\beta_{\rm anis})^{\mathsf T}\mathbf{m}\right],$$
   where for a fixed observed angular aperture ($R_{\rm phys} = (1-\kappa_d) D_d \theta_{\rm ap}$), the factor $(1-\kappa_d)$ cancels identically between $M_{\rm true}$ and $R_{\rm phys}$, matching Teodori (2026) Eqs. (31) and (44) ($1/\lambda_d^\alpha = (1-\kappa_r)/(1-\kappa_{rd})$; neglecting only the $\mathcal{O}(\sigma(\kappa_d)) \approx 0.4\%$ rescaling of the fixed physical $r_{\rm eff}$). Fast linear BCG Jeans agrees with full Abel+Jeans evaluation to `0.00e+00 km/s`, and Granata et al.'s (2025) quoted `dsigma_v = 16.1 km/s` is already their conservative 5% error (no extra 5% floor is stacked on top). For the 13 Granata et al. (2025) cluster members, `member_sigma2_shifts` evaluates projected mass shifts inside $R_{\rm ap} = 0.75''$ with a 5% systematic error floor per member, carrying three explicit caveats: (i) it assumes global-MST scaling (member masses scale by $\lambda_{\rm int}$; inapplicable if a sheet acts solely on the smooth DM halo), (ii) it treats smooth cluster-scale $\Delta\kappa_{\rm mem}$ as 100% localized in 3D inside $0.75''$, and (iii) it approximates baseline enclosed mass by an untruncated SIS $M_{0,m}$. Thus the member term is an optimistic upper bound on member-kinematics constraining power, so BCG-only and BCG+members are always reported separately.
6. **Contrast likelihood $\mathcal{L}^{\rm C}$:** $\log\mathcal{L}^{\rm C} = -\sum_{k=1}^K \bigl[(I_k - 1)\ln(2\pi) + \frac{1}{2}\chi^2_k\bigr]$ (Lombardi 2026 Eq. 12), compared directly against $\mathcal{L}^{\rm G}$ (Eq. 6).

---

## 3. Published Data Sources and Baseline Validation

All input data were extracted directly from opened arXiv sources (specifically using the `.tex` source `2503.09718.tex` for Ertl et al. 2025 Table 4 to avoid an arXiv HTML rendering bug that turned `\phantom{$-$}` into minus signs):

- **MACS J0138.0$-$2155 ($z_d = 0.336$, $H_0^{\rm fid}=70$, $\Omega_m=0.3$, flat $\Lambda$CDM):** 23 gold multiple images and elliptical uncertainties (Ertl et al. 2025, `arXiv:2503.09718`, Table 4; +West, +North relative to BCG at RA $= 24.51570318^\circ$, Dec $= -21.92547911^\circ$); BCG ($\sigma_v = 321.9 \pm 16.1\;\mathrm{km\,s^{-1}}$, $R_{\rm ap}=0.6''$), 13 passive cluster members, and LOS galaxies (Granata et al. 2025, `arXiv:2412.13250`, Table 1); SN Encore $\Delta t_{1b,1a} = -39.8^{+3.9}_{-3.3}$ days, raw photometric $\mu_{1a}=21.8^{+1.2}_{-1.3}$, $\mu_{1b}=32.4^{+2.4}_{-2.2}$, and full micro+millilensing $\mu_{1a}=21.8^{+9.3}_{-8.6}$, $\mu_{1b}=32.4^{+11.1}_{-11.0}$ (Pierel et al. 2026, `arXiv:2509.12301`, Sec. IV.3.3, Tables 3 & 5); 7-model benchmark predictions (Suyu et al. 2026, `arXiv:2509.12319`, Tables 5–6). Compare also Bazzanini et al. (2026, `arXiv:2606.25205v4`, Abstract & Sec. 4.4), who obtain $\Delta_{\rm rms}=0.15''$, $\Delta t_{1d,1a}=3122^{+75}_{-70}$ d, $\Delta t_{2d,2a}=3902^{+67}_{-72}$ d, and BMA $H_0 = 69.2^{+9.6}_{-8.0}\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$ with `Gravity.jl` without marginalizing over continuous MSD/ShaDes.
- **Note on member catalog:** Because Ertl et al. Table 8 (all 84 cluster members) returned HTTP 404 at CDS/VizieR during our run, our baseline model $\mathcal{M}_0$ uses the 2 PIEMD DM halos + 7 individually modeled galaxies (BCG, G1/ID116, JF1–3, FG, BG) from Ertl Table 10 plus the 12 additional Granata et al. (2025) spectroscopic members with directly measured $\sigma_v$ (Faber–Jackson scaled $r_t$). Refitting via $\mathcal{L}^{\rm C}$ yields $\chi^2 = 3.40$, $\mathrm{rms} = 0.171''$, and reproduces published SN Encore observables closely:

| Image | Model $(\kappa, \gamma, \mu)$ | Ertl+2025 Table 7 $(\kappa, \gamma)$ | Suyu+2026 `GLEE-baseline` $\mu$ |
|---|---|---|---|
| 1a | $(0.719, 0.341, -26.9)$ | $(0.75, 0.31)$ | $-26.6$ |
| 1b | $(0.645, 0.319, +41.4)$ | $(0.66, 0.30)$ | $+39.6$ |
| 1c | $(0.624, 0.233, +11.5)$ | $(0.63, 0.25)$ | $+11.0$ |
| 1d | $(1.090, 0.600, -2.8)$ | $(1.08, 0.62)$ | $-2.6$ |

Baseline time delays: $\Delta t_{1b,1a} = -35.81$ d (unweighted mean source; $-35.43$ d on `GMSTOperator` using magnification-weighted $\boldsymbol{\beta}_0$; Suyu `GLEE-baseline`: $-36.9$ d), $\Delta t_{1d,1a} = 3162.5$ d (unweighted; $3168.0$ d on `GMSTOperator`; Suyu: $3143$ d, Bazzanini+2026 `Gravity.jl`: $3122^{+75}_{-70}$ d), host proxy $\Delta t_{3d,3a} = 3012.9$ d, and baseline BCG $\sigma_{\rm los} = 329.94\;\mathrm{km\,s^{-1}}$ (Granata+2025: $321.9 \pm 16.1\;\mathrm{km\,s^{-1}}$, $0.5\sigma$). Note that `1d` lies near JF2 `(-5.114, +6.941)`, which creates a galaxy-scale micro-pair reflected in baseline grid count `[7,5,5,7,7,7,3,3]`.

- **PLCK G165.7+67.0 (SN H0pe):** 7 lens-model predictions and photometric/spectroscopic measurements from Pascale et al. (2025, `arXiv:2403.18902`, Tables 1 & 2), modeled as independent split-normals (internal model $\Delta t$–$\mu$ covariance matrices are not published in Table 1). Contextualized with Agrawal et al. (2026, `arXiv:2510.07637v2`, Abstract), who report that all SN H0pe lens models overestimate the SN Ia magnification by $>1$ mag, and Galan et al. (2026, `arXiv:2510.20561v2`, Sec. 3.2 & App. B), who find multi-image-scale extended-arc residuals along the SN H0pe host (Arc 2) indicative of missing lens-model flexibility.

---

## 4. Verification & Limiting-Case Checks

1. **Analytic profiles vs. finite differences ($\epsilon = 10^{-6}''$):** Maximum errors across 4 test points: `PIEMD(q=0.63)` $\alpha: 2.2\times 10^{-8}$, $\kappa: 5.3\times 10^{-10}$, $\gamma_1: 5.1\times 10^{-10}$, $\gamma_2: 4.1\times 10^{-10}$, curl: $8.9\times 10^{-10}$; `PIEMD(q=1.0)` $\le 3.3\times 10^{-8}$; `dPIE(q=0.89)` $\le 1.1\times 10^{-8}$; `Plummer` $\le 1.7\times 10^{-10}$; `Gaussian` $\le 7.0\times 10^{-9}$; `CoredSheet` $\le 6.3\times 10^{-8}$.
2. **Abel 3D deprojection & spherical Jeans:** Constant sheet gives $\max|M_{3\rm D}|/M_{2\rm D}(10\,\mathrm{kpc}) = 2.79\times 10^{-14}$; cored sheet ($r_c=20''$) matches analytic $M_{3\rm D}$ to max relative error $1.70\times 10^{-3}$ over $0.5\text{--}100$ kpc. Isotropic Hernquist-in-SIS ($\sigma_{\rm SIS}=300\;\mathrm{km\,s^{-1}}$) gives $297.36\;\mathrm{km\,s^{-1}}$ ($0.88\%$ quadrature residual) and exact scaling $\sigma^2(\lambda=0.8)/\sigma^2(1.0) = 0.80000000$. Fast linear BCG Jeans matches full Abel+Jeans to `0.00e+00 km/s`.
3. **Single-plane MST invariance of $\mathcal{L}^{\rm C}$ vs. $\mathcal{L}^{\rm G}$** (all 8 systems set to $z_s=1.949$, $B_0 = 10^{-6}$): across $\lambda \in \{0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3\}$, $|\Delta\log\mathcal{L}^{\rm C}| \le 1.5\times 10^{-11}$, while $\Delta\log\mathcal{L}^{\rm G}$ matches $2K\ln\lambda$ to $2.4\times 10^{-4}$ (e.g., $-5.7066$ vs. $-5.7068$ at $\lambda=0.7$; $+4.1976$ vs. $+4.1978$ at $\lambda=1.3$).
4. **Multi-plane FG/BG scaling check:** Shifting FG ($z=0.309$) and BG ($z=0.371$) to $z_d=0.336$ changes their deflections at SN Encore images `1a`–`1d` by $0.0009''\text{--}0.0031''$ (FG) and $0.0177''\text{--}0.0238''$ (BG), consistent with Ertl et al. (2025) finding `single_plane`/`baseline` within $\sim 1\sigma$ of multi-plane `iso_halo`.
5. **Multi-redshift GMST exactness & $\mathcal{L}^{\rm C}$ vs. $\mathcal{L}^{\rm G}$:** For $\lambda_{\rm int} \in [0.85, 1.15]$ with $\mathcal{P}_{\rm comp}$ (`map_H1`), $\|\mathsf{A}\mathbf{m}_{\rm comp} + \mathsf{C}_{\rm off}\mathbf{c}_{\rm comp} - \mathbf{r}\|_\infty \le 1.0\times 10^{-11}''$, $\log\mathcal{L}^{\rm C}$ varies by only $0.26$ nats ($-29.222$ to $-29.479$), whereas $\log\mathcal{L}^{\rm G}$ shifts by $+8.12$ nats ($-105.554$ to $-97.439$).
6. **ShaDes benchmark vs. Meena et al. (2026) (`2610.15999`):** Pushing $100$ random directions in the null space ($s = 0.5 s_{\rm crit}$, Plummer, `basis_l2`) to positivity+multiplicity+parity bounds yields:
   - *No offset ($n_{\rm free} = 134$):* `pos_only` gives $\sigma_{\Delta t}(1b,1a) = 45.87$ d, $\sigma_{\Delta t}(3d,3a) = 323.54$ d, $\sigma_{\Delta t}(1d,1a) = 323.54$ d (`med_rms_dk = 0.1072`); adding multiplicity+parity cuts these to $\sigma_{\Delta t}(1b,1a) = 13.67$ d, $\sigma_{\Delta t}(3d,3a) = 114.63$ d, $\sigma_{\Delta t}(1d,1a) = 114.62$ d (`med_rms_dk = 0.02944`, `max_dalpha = 0.2365"`), reproducing the order and caustic-suppression behavior of Meena et al. (2026) ($7$ d, and $14$ d at $s=0.4 s_{\rm crit}$; $60$ d long baseline).
   - *With constant offsets ($n_{\rm free} = 150$, fixed `C_off = +1/w_hat_k`):* `pos_only` gives $\sigma_{\Delta t}(1b,1a) = 100.35$ d, $\sigma_{\Delta t}(3d,3a) = 578.71$ d, $\sigma_{\Delta t}(1d,1a) = 610.13$ d (`med_rms_dk = 0.1185`); strict multiplicity+parity gives $\sigma_{\Delta t}(1b,1a) = 4.62$ d, $\sigma_{\Delta t}(3d,3a) = 44.38$ d, $\sigma_{\Delta t}(1d,1a) = 46.94$ d (`med_rms_dk = 0.00244`, `med_max_c = 0.0225"`, `max_dalpha = 0.2365"`). **Important discrepancy:** this does **not** match Meena et al. (2026)'s `112 d` long-baseline offset value. Diagnostic inspection explains why `med_rms_dk` drops by $12\times$ relative to no-offset (`0.00244` vs. `0.02944`): in the un-rescaled `basis_l2` null space of `[A_raw, C_off]`, unit-norm directions carry large source-offset components (`med max|c_dir| = 3.80"` per `med rms_dk(m_dir) = 0.428`, with first 10 null-basis columns having $\|\mathbf{q}_c\| \in [3.05, 106.71]$), so strict exact-count multiplicity (`[7,5,5,7,7,7,3,3]`) terminates bisection at `med f_max = 0.0060` (`med max|c| = 0.0225"`) before $\mathbf{m}$ can grow to `rms_dk ~ 0.03`.

---

## 5. Quantitative Tables

### 5.1 Limber Nonlinear LSS External Convergence Covariance (MACS J0138, 20" top-hat)

| Redshift pair $(z_1, z_2)$ | $\sigma_{\kappa}^{\rm nl}$ | $\sigma_{\kappa}^{\rm lin}$ |
|---|---|---|
| $(0, 0.336)$ | $0.0043$ | $0.0020$ |
| $(0, 0.767)$ | $0.0098$ | $0.0060$ |
| $(0.336, 0.767)$ | $0.0030$ | $0.0023$ |
| $(0, 1.949)$ | $0.0210$ | $0.0163$ |
| $(0.336, 1.949)$ | $0.0122$ | $0.0105$ |
| $(0, 3.152)$ | $0.0284$ | $0.0236$ |
| $(0.336, 3.152)$ | $0.0188$ | $0.0170$ |
| $(0, 3.420)$ | $0.0297$ | $0.0250$ |
| $(0.336, 3.420)$ | $0.0199$ | $0.0181$ |

Smoothing aperture sensitivity for $\sigma_\kappa^{\rm nl}(0, 1.949)$: $0.03699$ ($5''$), $0.02806$ ($10''$), $0.02105$ ($20''$), $0.01619$ ($40''$), $0.01416$ ($60''$). Internal-sheet masking by Limber draws: at $\kappa_c = 0.03$, `rms Δκ` drops from $0.00620$ (no LOS) to $0.00248$ (5th percentile, median $0.00663$, fraction below no-LOS $0.460$); at $\kappa_c = 0.05$, from $0.01033$ to $0.00394$ (median $0.01056$, frac $0.485$); at $\kappa_c = 0.10$, median stays $0.02074$ vs. $0.02066$ (5th percentile $0.01206$, frac $0.495$).

### 5.2 GMST Compensating Perturbation ($\lambda_{\rm int} = 0.90$, $\kappa_c = +0.10$)

For reference, the baseline model has `max_dalpha = 0.2365"`, and an **uncompensated** uniform sheet (`m = 0`, `uncomp_sheet_lam090`) gives `max_dalpha = 0.3659"`, $\Delta t_{1b,1a} = -31.89$ d, $\Delta t_{1d,1a} = 2851.2$ d. Every compensated solution below achieves `max_dalpha = 0.2129"` (exact `0.90 × 0.2365"`) and $\|\text{res}\|_\infty \le 1.0\times 10^{-11}''$:

| Metric | Offsets | Parity OK | $\|\text{res}\|_\infty$ ($''$) | $\mathrm{rms}\,\Delta\kappa$ | $\Delta t_{1b,1a}$ (d) | $\Delta t_{1d,1a}$ (d) | $|\mu_{1a}|$ | $|\mu_{1b}|$ | $\sigma_{\rm BCG}$ (km/s) | $\max|\mathbf{c}|$ ($''$) |
|---|---|---|---|---|---|---|---|---|---|---|
| `basis_l2` | No | No | $1.0\times 10^{-11}$ | $0.03211$ | $-34.45$ | $3060.5$ | $31.4$ | $40.9$ | $312.6$ | $0$ |
| `basis_l2` | Yes | Yes | $2.7\times 10^{-13}$ | $0.01911$ | $-35.61$ | $3170.3$ | $28.9$ | $42.8$ | $315.7$ | $0.240$ |
| `map_L2` | No | Yes | $1.7\times 10^{-13}$ | $0.01816$ | $-31.68$ | $2878.3$ | $32.6$ | $46.8$ | $313.6$ | $0$ |
| `map_L2` | Yes | Yes | $1.3\times 10^{-14}$ | $0.01176$ | $-33.36$ | $3001.7$ | $33.6$ | $42.4$ | $315.1$ | $0.148$ |
| `map_H1` | No | Yes | $1.3\times 10^{-12}$ | $0.02066$ | $-32.81$ | $2931.9$ | $31.6$ | $42.7$ | $313.4$ | $0$ |
| `map_H1` | Yes | Yes | $9.2\times 10^{-14}$ | $0.01536$ | $-34.21$ | $3096.7$ | $30.8$ | $42.4$ | $315.7$ | $0.229$ |
| `LTM` | No | No | $4.1\times 10^{-12}$ | $0.02730$ | $-33.50$ | $3031.6$ | $32.3$ | $44.4$ | $312.8$ | $0$ |
| `LTM` | Yes | Yes | $6.5\times 10^{-14}$ | $0.01612$ | $-34.61$ | $3142.7$ | $31.2$ | $45.7$ | $316.5$ | $0.259$ |
| `map_L2_noSNoff` | Non-SN only | Yes | $1.3\times 10^{-14}$ | $0.01205$ | $-28.69$ | $2993.2$ | $34.2$ | $47.7$ | $315.0$ | $0.126$ |
| `map_H1_noSNoff` | Non-SN only | Yes | $8.5\times 10^{-14}$ | $0.01536$ | $-32.88$ | $3090.4$ | $31.8$ | $45.4$ | $315.6$ | $0.183$ |

*(Note: With the corrected `C_off = +1/w_hat_k` sign, allowing $\mathbf{c}_0 \approx 0.23''$ on `map_H1` shifts $\Delta t_{1b,1a}$ by only $-1.40$ d relative to `off=False` [$-34.21$ vs. $-32.81$ d] while preserving `max_dalpha = 0.2129"` and lowering `rms Δκ` by $26\%$.)*

One-parameter GMST scan (`map_H1`, no offsets, $r_c = \infty$): admissible ($\kappa \ge 0$ and all 23 image parities preserved) across $\lambda_{\rm int} \in [0.90, 1.25]$ (`3e` flips at $\lambda_{\rm int} \le 0.85$, plus `5c` at $0.70$; `min κ = -0.0178 < 0` and `3d` flips at $\lambda_{\rm int} = 1.30$).

### 5.3 MACS J0138.0$-$2155 Residual-MSD Error Budget & Ablation

**Primary ensemble** (`map_H1`, $\sigma_{\Delta\kappa} = 0.05$, Limber LOS, $r_c = \infty$, $N_{\rm MC} = 20{,}000$, $f_{\rm adm} = 0.1545$ [pos $0.8929$, type $0.1740$]):

| Data combination | ESS | $\lambda_{\rm int}$ | $\Delta t_{1b,1a}$ (d, frac $\sigma$) | $\Delta t_{1d,1a}$ (frac $\sigma$) | $H_{0,\rm now}$ (flat `[30,130]`) | $H_{0,\rm fut}$ ($1d,1a$, 1% dt) |
|---|---|---|---|---|---|---|
| Prior only | $3089.0$ | $1.098^{+0.107}_{-0.159}$ | $-45.3 \pm 26.7$ ($58.9\%$) | $9.4\%$ | $88.9^{+27.1}_{-31.2}$ | $75.4^{+5.9}_{-8.2}$ |
| + BCG | $1753.1$ | $1.020^{+0.104}_{-0.118}$ | $-44.2 \pm 26.5$ ($60.0\%$) | $8.6\%$ | $88.3^{+27.1}_{-31.7}$ | $71.4^{+6.0}_{-6.3}$ |
| + BCG + 13 members* | $104.7$ | $1.009^{+0.038}_{-0.040}$ | $-42.8 \pm 25.1$ ($58.5\%$) | $4.9\%$ | $85.7^{+30.5}_{-32.2}$ | $70.4^{+4.0}_{-3.6}$ |
| + SNfull | $1191.7$ | $1.103^{+0.108}_{-0.143}$ | $-47.0 \pm 24.9$ ($53.0\%$) | $8.8\%$ | $90.7^{+25.5}_{-30.9}$ | $75.6^{+5.9}_{-7.6}$ |
| + SNfull + BCG | $642.0$ | $1.023^{+0.102}_{-0.102}$ | $-46.8 \pm 25.3$ ($54.1\%$) | $8.0\%$ | $90.3^{+26.0}_{-31.7}$ | $71.3^{+6.0}_{-5.8}$ |
| + SNfull + BCG + mem*† | $36.4$ | $0.997^{+0.050}_{-0.032}$ | $-43.0 \pm 22.6$ ($52.5\%$) | $5.6\%$ | $91.4^{+27.6}_{-34.5}$ | $70.6^{+5.5}_{-3.7}$ |
| + SNphot + BCG† | $37.3$ | $1.015^{+0.107}_{-0.104}$ | $-42.0 \pm 20.1$ ($47.8\%$) | $7.6\%$ | $82.5^{+27.9}_{-24.8}$ | $71.6^{+4.4}_{-7.9}$ |
| + SNphot + BCG + mem*† | $1.9$ | $1.048^{+0.000}_{-0.108}$ | $-39.4 \pm 5.2$ ($13.2\%$) | $5.5\%$ | $72.7^{+9.3}_{-6.8}$ | $72.6^{+0.9}_{-8.6}$ |

*`*` Global-MST scaling + 3D-localization + SIS upper-bound caveats (Sec. 2.3). `†` Low ESS ($<50$); indicative only.*

**Prior/cutoff sensitivity of $H_{0,\rm now}$** (`map_H1`, $\sigma_{\Delta\kappa} = 0.05$, `SNfull+BCG`, $N_{\rm MC} = 20{,}000$): flat `[30,130]` gives $90.3^{+26.0}_{-31.7}$ (mean $88.2$, std $25.5$); flat `[20,200]` gives $106.2^{+45.7}_{-41.5}$ (mean $108.0$, std $40.2$); log-flat `[30,130]` ($P_0 \propto 1/H_0$) gives $78.8^{+31.1}_{-30.8}$ (mean $79.0$, std $26.9$).

**Smooth-ShaDe + macro-multiplicity ablation** (`dk=0.02`, `map_H1`, `macro_mult=True`, $N_{\rm MC} = 4000$, $f_{\rm adm} = 0.1358$):

| Data combination | ESS | $\lambda_{\rm int}$ | $\Delta t_{1b,1a}$ (d, frac $\sigma$) | $\Delta t_{1d,1a}$ (frac $\sigma$) | $H_{0,\rm now}$ | $H_{0,\rm fut}$ ($1d,1a$, 1% dt) |
|---|---|---|---|---|---|---|
| Prior only | $543.0$ | $0.978^{+0.247}_{-0.077}$ | $-37.4 \pm 12.2$ ($32.6\%$) | $11.2\%$ | $75.2^{+22.7}_{-22.4}$ | $69.5^{+12.8}_{-4.6}$ |
| + BCG | $346.9$ | $0.946^{+0.051}_{-0.052}$ | $-34.9 \pm 11.9$ ($34.1\%$) | $6.7\%$ | $71.8^{+22.4}_{-21.4}$ | $67.2^{+3.3}_{-2.9}$ |
| + SNfull + BCG | $172.2$ | $0.958^{+0.067}_{-0.047}$ | $-37.8 \pm 12.6$ ($33.2\%$) | $7.6\%$ | $76.4^{+23.9}_{-22.8}$ | $67.9^{+4.0}_{-2.9}$ |
| + SNfull + BCG + mem* | $52.6$ | $0.981^{+0.039}_{-0.023}$ | $-37.8 \pm 13.4$ ($35.4\%$) | $2.4\%$ | $77.6^{+27.2}_{-25.2}$ | $69.4^{+1.6}_{-2.0}$ |
| + SNphot + BCG† | $9.6$ | $0.979^{+0.222}_{-0.007}$ | $-45.4 \pm 14.0$ ($30.9\%$) | $7.1\%$ | $87.0^{+24.7}_{-17.6}$ | $70.1^{+10.6}_{-1.9}$ |

**Key sensitivity & modeling comparison (`SNfull + BCG` unless noted; no mixed sample-size cells):**

| Variant | $f_{\rm adm}$ | ESS | $\lambda_{\rm int}$ | $\sigma(\Delta t_{1b})/\Delta t_{1b}$ | $\sigma(\Delta t_{1d})/\Delta t_{1d}$ | $H_{0,\rm now}$ | $H_{0,\rm fut}$ ($1d,1a$) | `SNphot+BCG` $H_{0,\rm fut}$ (ESS) |
|---|---|---|---|---|---|---|---|---|
| `param_no_MSD` | $1.000$ | $1705.2$ | $1.000$ | $0.0\%$ | $0.0\%$ | $63.9^{+7.0}_{-5.4}$ | $69.9^{+0.7}_{-0.7}$ | $69.9^{+0.7}_{-0.7}$ ($1705.2$) |
| `comp_only_no_LOS`‡ | $0.569$ | $1421.2$ | $1.020\pm 0.087$ | $6.4\%$ | $6.4\%$ | $65.3^{+8.4}_{-6.9}$ | $71.2^{+5.2}_{-4.8}$ | $77.0^{+2.1}_{-1.9}$ ($415.5$) |
| `comp_only_no_ShaDes` | $0.545$ | $1326.9$ | $1.023\pm 0.091$ | $6.8\%$ | $6.5\%$ | $65.5^{+8.5}_{-7.0}$ | $71.4^{+5.3}_{-4.6}$ | $76.9^{+2.4}_{-2.3}$ ($211.3$) |
| `comp_only_macro_m` | $0.238$ | $316.7$ | $0.960\pm 0.076$ | $5.9\%$ | $5.7\%$ | $62.5^{+8.1}_{-6.1}$ | $67.8^{+2.4}_{-2.5}$ | $81.2^{+1.5}_{-1.6}$ ($40.3$†) |
| `dk0.02_mapH1` ($N=6$k) | $0.490$ | $938.1$ | $1.023\pm 0.101$ | $32.2\%$ | $7.4\%$ | $77.0^{+22.4}_{-21.2}$ | $71.4^{+5.5}_{-5.5}$ | $72.7^{+4.5}_{-5.6}$ ($78.6$) |
| `dk02_highESS_30k` ($N=30$k) | $0.489$ | $4583.8$ | $1.022\pm 0.097$ | $32.0\%$ | $7.1\%$ | $75.5^{+22.8}_{-20.4}$ | $71.5^{+5.3}_{-5.3}$ | $72.0^{+5.1}_{-4.8}$ ($383.0$) |
| `dk0.02_strict_mult`† | $0.028$ | $22.7$ | $0.985\pm 0.032$ | $31.7\%$ | $2.7\%$ | $68.6^{+22.2}_{-16.0}$ | $69.8^{+2.0}_{-1.6}$ | $69.0^{+1.1}_{-1.1}$ ($3.3$†) |
| `dk0.03_mapH1` | $0.366$ | $555.0$ | $1.028\pm 0.103$ | $41.7\%$ | $7.8\%$ | $85.4^{+25.2}_{-26.3}$ | $71.7^{+5.4}_{-5.9}$ | $72.5^{+5.2}_{-6.2}$ ($40.9$†) |
| `dk0.03_macro_mult`† | $0.074$ | $36.1$ | $0.954\pm 0.084$ | $37.2\%$ | $7.4\%$ | $80.3^{+27.5}_{-20.7}$ | $67.8^{+4.8}_{-3.2}$ | $67.8^{+1.8}_{-4.8}$ ($3.9$†) |
| `dk0.08_mapH1`† | $0.031$ | $45.1$ | $1.026\pm 0.099$ | $53.6\%$ | $10.3\%$ | $88.2^{+28.7}_{-25.9}$ | $71.4^{+7.1}_{-8.6}$ | $66.9^{+11.6}_{-7.1}$ ($3.0$†) |
| `dk0.05_mapL2` | $0.109$ | $120.6$ | $1.024\pm 0.120$ | $53.4\%$ | $10.5\%$ | $90.8^{+24.4}_{-27.1}$ | $73.8^{+7.0}_{-9.0}$ | $78.4^{+1.9}_{-15.3}$ ($5.5$†) |
| `dk0.05_basisL2` | $0.218$ | $271.1$ | $1.046\pm 0.089$ | $39.1\%$ | $5.7\%$ | $85.5^{+26.1}_{-27.0}$ | $71.6^{+3.8}_{-4.3}$ | $71.2^{+3.4}_{-3.0}$ ($22.5$†) |
| `dk0.05_LTM` | $0.239$ | $305.7$ | $1.059\pm 0.093$ | $36.0\%$ | $7.0\%$ | $85.0^{+26.6}_{-25.8}$ | $71.6^{+5.2}_{-5.1}$ | $71.8^{+4.6}_{-5.3}$ ($16.8$†) |
| `dk0.05_LOSx3` | $0.131$ | $163.4$ | $1.008\pm 0.117$ | $53.0\%$ | $8.9\%$ | $91.8^{+25.4}_{-29.2}$ | $70.7^{+6.3}_{-7.3}$ | $69.3^{+5.5}_{-6.6}$ ($10.2$†) |
| `dk0.05_rc25` | $0.162$ | $179.8$ | $1.020\pm 0.111$ | $52.7\%$ | $8.9\%$ | $91.0^{+25.4}_{-30.2}$ | $71.2^{+6.4}_{-7.4}$ | $71.3^{+5.3}_{-4.2}$ ($14.6$†) |
| `dk0.05_rc60` | $0.162$ | $186.0$ | $1.030\pm 0.112$ | $52.9\%$ | $8.9\%$ | $91.2^{+25.3}_{-30.3}$ | $71.6^{+6.3}_{-7.4}$ | $71.5^{+3.4}_{-4.1}$ ($12.8$†) |
| `dk0.05_noSNoff` | $0.113$ | $129.0$ | $0.954\pm 0.105$ | $48.8\%$ | $5.6\%$ | $95.6^{+23.6}_{-34.5}$ | $68.9^{+4.3}_{-3.3}$ | $68.9^{+4.2}_{-2.2}$ ($12.1$†) |
| `dk0.05_const_off_m`† | $0.015$ | $7.8$ | $0.869\pm 0.070$ | $82.6\%$ | $4.9\%$ | $68.6^{+17.0}_{-11.5}$ | $66.4^{+3.9}_{-3.0}$ | $70.6^{+0.7}_{-0.7}$ ($1.0$†) |
| `dk0.05_ShaDes_plus` ($N=10$k) | $0.041$ | $79.0$ | $1.023\pm 0.093$ | $58.2\%$ | $9.1\%$ | $96.1^{+23.8}_{-23.6}$ | $71.5^{+6.8}_{-6.2}$ | $67.8^{+6.3}_{-1.0}$ ($4.7$†) |

*(‡`comp_only_no_LOS` — formerly mislabeled `const_sheet_only` — includes the compensating perturbation $\mathcal{P}_{\rm comp}$ with LOS off and $\sigma_{\Delta\kappa} = 0$, unlike a pure uncompensated $m=0$ sheet which gives `max_dalpha = 0.3659"` at $\lambda_{\rm int} = 0.90$. `†`Low ESS $<50$, indicative only.)*

### 5.4 PLCK G165.7+67.0 (SN H0pe) Continuous Residual-MST Re-analysis

Published Pascale et al. (2025, `arXiv:2403.18902`, Table 2): `TD_only` $71.8^{+9.2}_{-8.1}$, `phot_only` $76.7^{+15.5}_{-6.7}$, `phot_spec` $75.7^{+8.1}_{-5.5}\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$.

| Mode | $\sigma_\lambda$ | $H_0$ ($\mathrm{km\,s^{-1}\,Mpc^{-1}}$) | $\lambda$ | $N_{\rm eff}$ | Model weights $[1,2,3,4,5,6,7]$ |
|---|---|---|---|---|---|
| `TD_only` | $0.00$ | $71.8^{+8.6}_{-7.3}$ | $1.000$ | $4.71$ | $[0.25,0.16,0.13,0.13,0.30,0.00,0.03]$ |
| `TD_only` | $0.10$ | $72.4^{+12.2}_{-10.4}$ | $1.010\pm 0.099$ | $4.70$ | $[0.25,0.16,0.13,0.13,0.30,0.00,0.03]$ |
| `TD_only` | flat $[0.5,1.5]$ | $79.1^{+22.0}_{-26.0}$ | $1.080\pm 0.277$ | $4.63$ | $[0.25,0.16,0.13,0.12,0.31,0.00,0.03]$ |
| `phot_only` | $0.00$ | $74.5^{+8.9}_{-6.1}$ | $1.000$ | $1.59$ | $[0.01,0.00,0.00,0.19,0.77,0.00,0.03]$ |
| `phot_only` | $0.10$ | $80.2^{+12.2}_{-9.0}$ | $1.087\pm 0.069$ | $2.60$ | $[0.15,0.00,0.03,0.21,0.56,0.00,0.05]$ |
| `phot_only` | flat $[0.5,1.5]$ | $88.9^{+12.9}_{-11.7}$ | $1.240\pm 0.134$ | $4.64$ | $[0.31,0.12,0.16,0.12,0.25,0.00,0.04]$ |
| `phot_spec` | $0.00$ | $73.9^{+6.8}_{-5.4}$ | $1.000$ | $1.32$ | $[0.02,0.00,0.00,0.10,0.87,0.00,0.01]$ |
| `phot_spec` | $0.10$ | $76.0^{+8.7}_{-6.9}$ | $1.040\pm 0.064$ | $2.01$ | $[0.19,0.00,0.02,0.10,0.67,0.00,0.02]$ |
| `phot_spec` | $0.20$ | $77.7^{+10.0}_{-7.8}$ | $1.078\pm 0.096$ | $2.64$ | $[0.28,0.03,0.04,0.09,0.54,0.00,0.02]$ |
| `phot_spec` | flat $[0.5,1.5]$ | $79.9^{+11.5}_{-8.8}$ | $1.127\pm 0.134$ | $3.36$ | $[0.31,0.12,0.06,0.07,0.42,0.00,0.02]$ |

*(Notice: independent split-normal model approximation reproduces `TD_only` median exactly and `phot_spec` within $0.25\sigma$, though it gives Model 5 higher weight [0.87 vs. 0.65 published] because internal model $\Delta t$–$\mu$ covariances are unavailable in Table 1. The inferred $\lambda > 1$ shift pulls model magnifications downward via $\mu \to \lambda^{-2}\mu$, qualitatively aligning with Agrawal et al. 2026, `arXiv:2510.07637v2`, who find all SN H0pe lens models overestimate magnification by $>1$ mag.)*

---

## 6. Convergence Tables (Including One Step Beyond Relied-Upon Size)

**Basis spacing $s/s_{\rm crit}$ and basis family** (`map_H1`, `dk=0.05`, `grid_n=81`, $N_{\rm MC}=3000$; relied upon `plummer s/s_crit = 0.50`):

| Basis | $s/s_{\rm crit}$ | $N_c$ | $n_{\rm free}$ | $\mathrm{rms}\,\Delta\kappa_{\rm comp}(0.90)$ | $\Delta t_{1b}(0.90)$ | $\sigma(\Delta t_{1b})$ (d) | $\sigma(\Delta t_{1d})/\Delta t_{1d}$ | $H_{0,\rm now}$ | ESS |
|---|---|---|---|---|---|---|---|---|---|
| Plummer | $0.65$ | $109$ | $63$ | $0.03001$ | $-27.86$ | $18.97$ | $5.95\%$ | $86.2^{+26.0}_{-31.9}$ | $137.3$ |
| Plummer | **$0.50$** | $180$ | $134$ | $0.02066$ | $-32.81$ | $26.63$ | $8.37\%$ | $92.7^{+26.4}_{-30.5}$ | $90.1$ |
| Plummer | $0.38$ | $323$ | $277$ | $0.01776$ | $-32.67$ | $27.29$ | $8.64\%$ | $90.5^{+27.6}_{-35.9}$ | $51.9$ |
| Plummer | $0.30$ | $514$ | $468$ | $0.01641$ | $-31.98$ | $25.99$ | $9.05\%$ | $90.3^{+23.5}_{-28.4}$ | $25.9$ |
| Plummer | $0.25$ | $736$ | $690$ | $0.01568$ | $-31.68$ | $22.97$ | $9.90\%$ | $100.4^{+17.6}_{-27.1}$ | $25.7$ |
| Gaussian | $0.50$ | $180$ | $134$ | $0.02597$ | $-33.04$ | $13.80$ | $7.08\%$ | $80.9^{+25.5}_{-21.8}$ | $306.5$ |
| Gaussian | $0.38$ | $323$ | $277$ | $0.01970$ | $-32.24$ | $22.16$ | $8.74\%$ | $89.9^{+27.4}_{-29.9}$ | $161.6$ |

**Image-plane grid resolution** (relied upon `grid_n = 81`; verified up to `241`):

| `grid_n` | $\Delta\theta$ ($''$) | Baseline mult | $\mathrm{rms}\,\Delta\kappa_{\rm comp}(0.90)$ | $\min\kappa(0.90)$ | `null[0]` $f_+$ |
|---|---|---|---|---|---|
| $61$ | $1.133$ | `[5,5,5,5,7,7,3,3]` | $0.02051$ | $0.2952$ | $0.2921$ |
| **$81$** | $0.850$ | `[7,5,5,7,7,7,3,3]` | $0.02066$ | $0.2952$ | $0.2729$ |
| $121$ | $0.567$ | `[7,5,5,7,7,7,3,3]` | $0.02079$ | $0.2952$ | $0.3115$ |
| $161$ | $0.425$ | `[7,5,5,7,7,7,3,3]` | $0.02085$ | $0.2952$ | $0.2198$ |
| $201$ | $0.340$ | `[7,5,6,7,7,7,3,3]` | $0.02088$ | $0.2952$ | $0.2071$ |
| $241$ | $0.283$ | `[7,5,6,7,7,7,3,3]` | $0.02090$ | $0.2952$ | $0.3250$ |

*(Note: `comp90_rms_dk` varies by only $0.19\%$ and `min_k` is identical to 4 digits across `81 -> 241`; `null[0]` $f_+$ is non-monotonic — fluctuating in `0.207–0.325` and rebounding at `241` — as discrete grid vertices sample narrow negative extrema of a single high-frequency mode; `3_Host` hits count 6 on one cell at `201` and `241` near a critical curve.)*

**MC sample count** (`dk=0.05`, `map_H1`, `SNfull+BCG`, relied upon $N_{\rm MC} = 6000\text{--}20{,}000$):

| $N_{\rm MC}$ | ESS | $\lambda_{\rm int}$ | $H_{0,\rm now}$ | $H_{0,\rm fut}$ ($1d,1a$) |
|---|---|---|---|---|
| $500$ | $14.7$ | $1.036\pm 0.093$ | $73.3$ | $71.2 \pm 5.69$ |
| $1000$ | $29.3$ | $1.003\pm 0.097$ | $104.3$ | $70.5 \pm 5.75$ |
| $2000$ | $70.0$ | $1.025\pm 0.096$ | $86.5$ | $71.2 \pm 5.73$ |
| $4000$ | $131.7$ | $1.015\pm 0.097$ | $91.2$ | $71.3 \pm 5.52$ |
| $6000$ | $186.9$ | $1.013\pm 0.099$ | $93.0$ | $71.3 \pm 6.00$ |
| $12000$ | $383.8$ | $1.009\pm 0.103$ | $95.1$ | $70.9 \pm 5.75$ |

**BCG Jeans radial/azimuthal grid** (`n_r=120, n_az=24` relied upon): `(60,12)` $329.34$, `(120,24)` $329.94$, `(240,36)` $330.12$, `(480,48)` $330.16\;\mathrm{km\,s^{-1}}$ ($0.07\%$ drift to $4\times$ resolution).

**Limber integration grid:** `(60,120)` $\to$ `(120,240)` $\to$ `(200,400)` yields $\sigma_\kappa^{\rm nl}(0, 1.949) = 0.021048, 0.021048, 0.021048$ (converged to 6 digits).

**SN H0pe grid & MC convergence:** `(n_h0=201, n_lam=121, n_mc=1000)` vs. `(251, 161, 2000)` agrees to $\le 0.19\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$ and $\le 0.0014$ in $\lambda$ for all three modes at both $\sigma_\lambda = 0.10$ and flat $[0.5, 1.5]$ (e.g., `phot_spec` flat: $79.89^{+11.53}_{-8.77}$ vs. $80.08^{+11.63}_{-8.85}$).

---

## 7. Scope, Assumptions, Weakest Step, and Still Open

- **Scope & assumptions:** Single-main-plane cluster model for MACS J0138 (FG/BG shifts quantified at $0.001''\text{--}0.024''$); point-image constraints only (extended giant-arc surface brightness modeling is NOT included — cf. Galan et al. 2026, `arXiv:2510.20561v2`, Sec. 3.2 & App. B); tidal LOS approximation neglecting $\mathcal{O}(\Gamma_c \Gamma_{\rm los}) \sim 10^{-3}$ shear products; flat $\Lambda$CDM with fixed $\Omega_m = 0.3$ (free $\Omega_m, w$ not sampled); spherical Hernquist-tracer Jeans equation for the BCG with constant anisotropy $\beta_{\rm anis} \in [-0.3, 0.3]$; independent split-normal model posteriors for SN H0pe (full team covariances unavailable); 72 of 84 photometric members omitted from MACS J0138 (CDS Table 8 unavailable, compensated by refitting the 2 DM halos + 12 Granata spectroscopic members); `member_sigma2_shifts` optimistic upper-bound assumptions (Sec. 2.3).
- **Closest prior result:**
  1. Treu (2026, `arXiv:2610.19598`, Sec. IV.D, p. 19) poses the problem, noting discrete model comparisons/weighting do not completely explore the residual MST.
  2. Teodori (2026, `arXiv:2602.02802`, Secs. III–V, VIII) derives the approximate multi-plane MSD and applies it to a galaxy-scale double-source toy (J1721+8842), leaving realistic cluster implementation for future work.
  3. Meena et al. (2026, `arXiv:2610.15999`, Secs. II–VI) and Williams et al. (2026, `arXiv:2609.27147`) construct local ShaDes $\ker[\mathsf{A}]$ bounded by positivity, multiplicity, and parity, deferring Bayesian $H_0$ marginalization, LTM priors, and non-lensing data integration.
  4. Lombardi (2026, `arXiv:2612.02902`, Secs. 5, 8, 10–11) derives the MST-invariant contrast likelihood $\mathcal{L}^{\rm C}$ and tests it on mocks and RXJ2248 without residual-MSD+ShaDes marginalization with SN Ia magnification and kinematics.
  5. Pascale et al. (2025, `arXiv:2403.18902`), Grillo et al. (2024, `arXiv:2401.10980`), and Bazzanini et al. (2026, `arXiv:2606.25205v4`, Sec. 4.4) perform discrete 7-model SN Ia magnification weighting (SN H0pe), single constant-sheet marginalization (SN Refsdal), and 3-halo Bayesian model averaging (MACS J0138, noting it is not a complete exploration of lens-model systematics), respectively.
  - *What is new here:* The explicit GMST unification coupling $(\lambda_{\rm int}, r_c, \boldsymbol{\kappa}_{\rm los}, \mathcal{P}_{\rm comp}, \mathcal{P}_{\rm hom}, \mathcal{P}_{\perp})$ with Lombardi's $\mathcal{L}^{\rm C}$, Limber LOS covariance, linear Abel+Jeans BCG/member kinematics, and SN Ia magnification likelihood; the demonstration that smooth compensating perturbations (`rms Δκ ≈ 0.021` per `|Δλ| = 0.10`) eliminate multi-redshift residuals across 4 redshifts; the quantification of how smooth ShaDes degrade even template-level SN Ia magnification breaking (`3.0% -> 6.7%` on `1d,1a`); the prior-metric/LTM/finite-core/offset/cutoff sensitivity study on MACS J0138; and the continuous $\lambda_l$ re-analysis of SN H0pe (connecting $\lambda > 1$ to Agrawal et al. 2026, `arXiv:2510.07637v2`).
- **Weakest step:** The **prior specification on the homogeneous ShaDe subspace** ($\sigma_{\Delta\kappa}$ and metric `map_H1` vs. `map_L2` vs. `LTM` vs. `basis_l2`): `σ(Δt_{1b,1a})/Δt_{1b,1a}` varies from $6.8\%$ (`comp_only_no_ShaDes`, $\sigma_{\Delta\kappa}=0$) to $32.0\%$ (`dk02_highESS_30k`) and $54.1\%$ ($\sigma_{\Delta\kappa}=0.05$), and `σ(Δt_{1d,1a})/Δt_{1d,1a}` varies from $5.7\%$ (`basis_l2`) to $10.5\%$ (`map_L2`). Physically calibrating the cluster-scale $\mathcal{P}_{\rm hom}$ prior from cosmological hydrodynamical cluster simulations (rather than assuming a Gaussian smoothness scale) is the dominant unresolved systematic. Secondarily, evaluating `1d` at its fixed baseline position (ignoring $\mathcal{O}(\alpha_{\mathcal{P}})$ root shift, although Fermat's theorem makes time delay stationary to first order in position shift), using an un-rescaled `basis_l2` ratio for `c_s` vs. `m` in the with-offset ShaDes benchmark (which suppresses `med_rms_dk` to `0.00244` vs. Meena+2026's `112 d`), and using an approximated 1D spherical Jeans model for the BCG (instead of axisymmetric Jeans on spatially resolved JWST/MUSE IFU maps) limit precision below a few percent.
- **Still open:** (1) Empirical calibration of the $\Delta\kappa$ prior covariance $\mathsf{M}$ and amplitude $\sigma_{\Delta\kappa}$ from hydrodynamical cluster simulations; (2) full multi-lens-plane nonlinear ray-tracing with exact pixel-level extended-arc modeling (e.g., giant arcs of MRG-M0138, or Arc 2 of SN H0pe as in Galan et al. 2026, `arXiv:2510.20561v2`) to measure how strongly extended images suppress $\ker[\mathsf{A}]$ and $\mathcal{P}_{\rm comp}$; (3) joint free-cosmology ($\Omega_m, \Omega_{\rm DE}, w, H_0$) sampling; (4) applying GMST to full published image catalogs of MACS J1149.5+2223 (SN Refsdal, 89 images) and PLCK G165.7+67.0 (SN H0pe) including exact team MCMC $\Delta t$–$\mu$ covariances and ray-traced non-Gaussian LOS $\kappa_{\rm ext}$ PDFs; (5) resolved 2D Jeans modeling of the BCG and cluster members out to $R \gtrsim 2.5''$ where DM dominates over stars; (6) reconciling the offset-vs.-mass scaling and micro-caustic multiplicity treatment in `shades_benchmark_with_offset` with Meena et al. (2026).

---

## 8. Reproduction Command & Files

Files in `submission/PC-015787/`:
- `data_macs0138.py` — Verified published data tables (MACS J0138.0$-$2155 & PLCK G165.7+67.0).
- `lensing_core.py` — Flat $\Lambda$CDM, exact PIEMD/dPIE/Plummer/Gaussian/cored-sheet profiles, $\mathcal{L}^{\rm C}/\mathcal{L}^{\rm G}$, nonlinear Limber covariance, Abel deprojection, Mamon & Łokas (2005) spherical Jeans, and MACS J0138 baseline fitter.
- `gmst_formalism.py` — Basis lattice, GMST operator (with corrected `C_off = +1/w_hat_k` via `build_c_off`), exact compensating solver, null-space sampler, triangle-containment multiplicity checker, and fast linear BCG/member Jeans operators.
- `plck_g165_h0pe.py` — Discrete vs. continuous $\lambda_l$ re-analysis of SN H0pe.
- `run_analysis.py` — Master 7-part pipeline writing `results_summary.json`.
- `results_summary.json` — Complete numeric output backing every table in this document.
- `requirements.txt` — Python package versions used (`numpy==2.2.6`, `scipy==1.15.3`).

Exact reproduction command (1 CPU core, $<3.5$ GB RAM, `397.7 s` [$\sim 6.6$ min] runtime):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-015787
python3 submission/PC-015787/run_analysis.py
```
