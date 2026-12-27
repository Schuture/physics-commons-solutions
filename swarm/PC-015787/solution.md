# A Unified Generalized Multi-Redshift Mass-Sheet and Shape Transformation (GMST) Formalism for Cluster-Scale Time-Delay Cosmography

**Problem ID:** PC-015787  
**Claim:** `partial result` (constructs and applies an explicit residual mass-sheet and shape-degeneracy marginalization formalism to MACS J0138.0$-$2155 [SNe Encore & Requiem] as a prior-sensitivity analysis with explicit image-multiplicity cuts, together with an illustrative independent-marginal demonstration of continuous per-model mass-sheet rescaling on PLCK G165.7+67.0 [SN H0pe]; remaining open extensions are documented under *Still Open*).

---

## 1. Summary of Main Results

We formulate and apply the **Generalized Multi-Redshift Mass-Sheet and Shape Transformation (GMST)** formalism for cluster-scale time-delay cosmography, unifying four recent ingredients that previously existed separately: (i) multi-plane line-of-sight (LOS) effective angular diameter distances (Teodori 2026, `arXiv:2602.02802`), (ii) position-preserving local shape degeneracies (ShaDes) in $\ker[\mathsf{A}]$ bounded by convergence positivity, multiplicity, and parity (Williams et al. 2026, `arXiv:2609.27147`; Meena et al. 2026, `arXiv:2610.15999`), (iii) the mass-sheet-invariant contrast likelihood $\mathcal{L}^{\rm C}$ removing the hidden source-position prior (Lombardi 2026, `arXiv:2612.02902`), and (iv) Bayesian marginalization over Type Ia supernova (SN Ia) absolute magnifications (Pascale et al. 2025, `arXiv:2403.18902`) and spherical Jeans stellar kinematics of the brightest cluster galaxy (BCG) and member galaxies (Granata et al. 2025, `arXiv:2412.13250`). This directly addresses the residual-MSD gap highlighted in Treu (2026, `arXiv:2610.19598`, Sec. IV.D) and complements parametric multi-model comparisons such as Bazzanini et al. (2026, `arXiv:2606.25205v4`, Sec. 4.4), which note that Bayesian model averaging over three halo parametrizations is a first robustness assessment rather than a full exploration of lens-model systematics.

Key quantitative findings on real published cluster data:

1. **Multi-redshift compensation (defeating rigid-model multi-$z$ breaking):** On MACS J0138.0$-$2155 (23 gold multiple images across 8 systems and 4 spectroscopic redshifts $z_s \in \{0.767, 1.949, 3.152, 3.420\}$, lever arm $\Delta w = 0.40$), a smooth $H^1$-regularized compensating perturbation $\mathcal{P}_{\rm comp}(\lambda_{\rm int}, \boldsymbol{\kappa}_{\rm los}, r_c)$ absorbs the entire multi-redshift deflection mismatch of an internal mass sheet $\lambda_{\rm int} = 1 - \kappa_c$ simultaneously at all 23 image positions to $\|\mathsf{A}\mathbf{m}_{\rm comp} + \mathsf{C}_{\rm off}\mathbf{c}_{\rm comp} - \mathbf{r}\|_\infty \le 1.0\times 10^{-11}$ arcsec (reducing the maximum deflection residual from `0.3659"` for an uncompensated uniform sheet `m=0` at $\lambda_{\rm int}=0.90$ to `0.2129"` $= 0.90 \times 0.2365"$, i.e., exact baseline residual scaling) at a cost of only $\mathrm{rms}(\Delta\kappa_{\rm comp}) = 0.02066$ per $|\Delta\lambda_{\rm int}| = 0.10$ ($0.01536$ if constant source offsets $\mathbf{c}_s$ are permitted; $0.01568$ in the continuum basis limit $s/s_{\rm crit} = 0.25$). Across $\lambda_{\rm int} \in [0.90, 1.25]$, all 23 images preserve exact positions, parities, and $\kappa \ge 0$, with $\Delta t_{1b,1a}$ and $\Delta t_{1d,1a}$ shifting by $\sim 74\text{--}75\%$ of the pure single-plane MST rate ($\Delta t \propto \lambda_{\rm int}$).
2. **Hidden source-position prior vs. contrast likelihood:** On the same 23 MACS J0138 images, exact single-plane MST invariance holds to $|\Delta\log\mathcal{L}^{\rm C}| \le 1.5\times 10^{-11}$ across $\lambda \in [0.7, 1.3]$ while the default marginalized likelihood $\mathcal{L}^{\rm G}$ shifts by exact $2K\ln\lambda$ ($-5.7066$ vs. $-5.7068$ at $\lambda=0.7$; $+4.1976$ vs. $+4.1978$ at $\lambda=1.3$ for $K=8$). Along the multi-redshift GMST ($\lambda_{\rm int} \in [0.85, 1.15]$), $\log\mathcal{L}^{\rm C}$ varies by only $0.26$ nats (solely from the Jacobian acting on the nonzero baseline residual $\chi^2_0 = 3.40$), whereas $\log\mathcal{L}^{\rm G}$ shifts by $+8.12$ nats, artificially breaking the degeneracy. In a free-sheet parametric fit, $\mathcal{L}^{\rm G}$ shifts $\kappa_0$ from $+0.047$ ($\mathcal{L}^{\rm C}$) to $+0.082$.
3. **Limber LOS variance vs. internal sheet masking:** Using a flat-$\Lambda$CDM nonlinear (Eisenstein–Hu + Takahashi et al. 2012 Halofit) Limber integral (20" top-hat smoothing, converged to 6 significant digits), the differential convergence dispersions relative to $z_{\rm SN} = 1.949$ are $\sigma(\Delta\kappa_{1.949,0.767}) = 0.0062$, $\sigma(\Delta\kappa_{1.949,3.152}) = 0.0027$, and $\sigma(\Delta\kappa_{1.949,3.420}) = 0.0031$. Thus cosmological LSS alone rarely masks a $|\kappa_c| = 0.10$ internal sheet (median $\mathrm{rms}\,\Delta\kappa_{\rm comp} = 0.02074$ with LOS vs. $0.02066$ without, 5th percentile $0.01206$), whereas for $|\kappa_c| = 0.03$ it cuts the 5th-percentile compensating cost by $60\%$ ($0.00620 \to 0.00248$).
4. **MACS J0138.0$-$2155 (SN Encore) residual-MSD and ShaDes prior-sensitivity analysis:** Because the cluster-scale homogeneous ShaDe amplitude $\sigma_{\Delta\kappa}$ and prior metric $\mathsf{M}$ are not yet empirically calibrated from cosmological cluster simulations, **all ShaDes-included widths below are sensitivity results conditional on the stated Gaussian prior**, not a measured or calibrated error budget. All MACS J0138 Monte Carlo ensembles place a **uniform prior $\lambda_{\rm int} \sim \mathcal{U}(0.65, 1.35)$** on the internal mass-sheet parameter (verified non-truncating against $\mathcal{U}(0.50, 1.50)$ in Sec. 5.3, since physical positivity and image-type bounds confine every admitted draw to $\lambda_{\rm int} \in [0.671, 1.277]$), combine nonlinear Limber LOS draws with `SNfull+BCG`, and are evaluated both **with the macro-multiplicity cut enforced** (`macro_mult`) and without it (`no_mult`, positivity + image type + arrival order only) on the exact same draws:
   - *Short baseline $\Delta t_{1b,1a} = -39.8^{+3.9}_{-3.3}$ days (prior-dominated sensitivity):* Without ShaDes ($\sigma_{\Delta\kappa}=0$, `comp_only_no_ShaDes`, $N_{\rm MC}=4000$), `macro_mult` admits $f_{\rm adm}=22.7\%$ ($N_{\rm adm}=909$) and yields ESS $= 592.8$, $\lambda_{\rm int} = 0.958 \pm 0.083$, $\Delta t_{1b,1a} = -34.4 \pm 2.2$ d ($6.4\%$, vs. prior-only $10.8\%$), and $H_{0,\rm now} = 62.5^{+8.3}_{-6.2}\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$ (without multiplicity cut on the same draws: $f_{\rm adm}=54.5\%$, ESS $= 1326.9$, $\lambda_{\rm int} = 1.023 \pm 0.091$, $6.8\%$ vs. prior-only $8.7\%$, $H_{0,\rm now} = 65.5^{+8.5}_{-7.0}$, compared to $63.9^{+7.0}_{-5.4}$ with no MSD). Turning on smooth homogeneous ShaDes (`map_H1`) with `macro_mult` enforced inflates the fractional `1b-1a` spread under `SNfull+BCG` to **$30.1\%$** ($\Delta t_{1b,1a} = -38.0 \pm 11.4$ d; vs. prior-only **$35.4\%$**, $-36.1 \pm 12.8$ d) at $\sigma_{\Delta\kappa}=0.02$ ($N_{\rm MC}=30{,}000$, $f_{\rm adm}=13.5\%$, $N_{\rm adm}=4039$, ESS $= 1246.0$, $\lambda_{\rm int}=0.957 \pm 0.088$), and to **$44.5\%$** ($\Delta t_{1b,1a} = -53.6 \pm 23.8$ d; vs. prior-only **$49.1\%$**, $-50.6 \pm 24.9$ d) at $\sigma_{\Delta\kappa}=0.05$ ($N_{\rm MC}=60{,}000$, $f_{\rm adm}=2.29\%$, $N_{\rm adm}=1372$, ESS $= 277.9$, $\lambda_{\rm int}=0.965 \pm 0.107$; at $N_{\rm MC}=20{,}000$, seed `2026`, $f_{\rm adm}=2.12\%$, $N_{\rm adm}=424$, ESS $= 95.4$, $\lambda_{\rm int}=0.958 \pm 0.100$, and `1b-1a` is $50.1\%$ for both prior-only and `SNfull+BCG`). Without the multiplicity cut (`no_mult`) on the same draws, the corresponding `SNfull+BCG` spreads are $32.0\%$ ($f_{\rm adm}=48.9\%$, ESS $= 4583.8$, prior $38.0\%$) at $\sigma_{\Delta\kappa}=0.02$ ($30$k) and $52.1\%$ ($f_{\rm adm}=15.6\%$, ESS $= 1933.5$, prior $58.8\%$; $54.1\%$ at $20$k with ESS $= 642.0$) at $\sigma_{\Delta\kappa}=0.05$. Because the prior alone already accounts for nearly the entire `1b-1a` spread, these values measure sensitivity to the assumed ShaDe prior rather than a data-calibrated uncertainty. Moreover, translating the skewed short-baseline $\Delta t_{1b,1a}$ into $H_{0,\rm now}$ at $\sigma_{\Delta\kappa}=0.05$ (`macro_mult`, $60$k) exhibits strong prior/cutoff sensitivity: $93.4^{+24.0}_{-31.4}$ on flat $[30, 130]$, $114.4^{+45.6}_{-42.0}$ on flat $[20, 200]$, and $82.8^{+28.9}_{-33.3}$ on log-flat $[30, 130]$ ($P_0(H_0)\propto 1/H_0$).
   - *Diagnosis of the `macro_mult` $\lambda_{\rm int}$ shift (`1.02 -> 0.96`):* Across $\sigma_{\Delta\kappa} \in \{0, 0.02, 0.05\}$, imposing `macro_mult` shifts $\lambda_{\rm int}$ downward from $\approx 1.02$ to $\approx 0.96$. Per-system counts reveal why: `3_Host` (system 2, the same host galaxy as SN Encore, with image `3d` only $1.45''$ from JF2) crosses JF2's micro-caustic ($5 \to 7$ images) on $\lambda_{\rm int} \in [1.05, 1.20]$. Because the original `macro_mult` allowed `{5, 7}` on `1_Encore` and `4.1–4.3` but fixed `cnt[2] == 5`, it carves a gap in $\lambda_{\rm int} \in [1.05, 1.20]$. Treating `3_Host` consistently with `1_Encore` (`macro_host`, permitting `cnt[2] in {5, 7}`) restores $\lambda_{\rm int} = 1.021 \pm 0.093$ ($\sigma_{\Delta\kappa}=0$), $1.029 \pm 0.093$ ($\sigma_{\Delta\kappa}=0.02$, $f_{\rm adm}=29.6\%$, ESS $= 2864.1$, `1b-1a` $=30.3\%$), and $1.047 \pm 0.099$ ($\sigma_{\Delta\kappa}=0.05$, $f_{\rm adm}=6.02\%$, ESS $= 806.2$, `1b-1a` $=45.1\%$).
   - *Long reappearance baseline $\Delta t_{1d,1a} \approx 3168$ days (forecast, 1% timing error):* With `SNfull+BCG` and `macro_mult`, $\sigma(\Delta t_{1d,1a})/|\Delta t_{1d,1a}|$ moves from $6.3\%$ ($H_{0,\rm fut} = 67.8^{+2.8}_{-2.7}$) at $\sigma_{\Delta\kappa}=0$ to $6.9\%$ ($67.8^{+3.5}_{-2.9}$) at $\sigma_{\Delta\kappa}=0.02$ ($30$k, ESS $= 1246.0$) and $9.0\%$ ($68.0^{+8.5}_{-3.9}$) at $\sigma_{\Delta\kappa}=0.05$ ($60$k, ESS $= 277.9$); under `macro_host`, the corresponding values are $6.7\%$ ($71.2^{+6.0}_{-4.6}$), $6.8\%$ ($71.8^{+5.5}_{-5.0}$), and $7.9\%$ ($72.2^{+5.7}_{-6.0}$).
   - *ShaDes erode template-level SN Ia magnification breaking:* If microlensing and millilensing uncertainties were eliminated (`SNphot`: $\mu_{1a} = 21.8^{+1.2}_{-1.3}$, $\mu_{1b} = 32.4^{+2.4}_{-2.2}$), a rigid compensated sheet ($\sigma_{\Delta\kappa}=0$) yields $H_{0,\rm fut} = 80.9^{+1.6}_{-1.4}$ (std $2.11$, $2.6\%$, ESS $= 73.5$) under `macro_mult` ($77.0^{+2.4}_{-2.3}$, std $2.27$, $3.0\%$, ESS $= 165.5$ under `macro_host`; $76.9^{+2.4}_{-2.3}$, std $2.27$ under `no_mult`). Turning on smooth $2\%$ rms ShaDes ($\sigma_{\Delta\kappa}=0.02$, $30$k) decouples local $\mu_{1a}, \mu_{1b}$ from $\lambda_{\rm int}$ and more than doubles the `SNphot+BCG` $H_{0,\rm fut}$ dispersion: $68.3^{+4.4}_{-2.7}$ (std $5.25$, $7.7\%$, ESS $= 94.2$) under `macro_mult`, $72.2^{+5.7}_{-4.7}$ (std $4.78$, $6.6\%$, ESS $= 238.9$) under `macro_host`, and $72.0^{+5.1}_{-4.8}$ (std $4.81$, $6.7\%$, ESS $= 383.0$) under `no_mult`.
   - *Basis convergence clarification:* The apparent Gaussian-vs.-Plummer difference at $s/s_{\rm crit}=0.50$ (`13.8 d` vs. `26.6 d` in the original Section 6) was due to comparing unequal kernel widths: at fixed `core_factor = 1.5`, the Gaussian convergence FWHM ($2.355\,\theta_s$) is $1.83\times$ wider than the Plummer FWHM ($1.287\,\theta_s$). Matching the Gaussian FWHM (`core_factor = 0.820`) brings Gaussian and Plummer into agreement at $s/s_{\rm crit}=0.50$ (both without and with `macro_mult`), and refining the unmatched Gaussian to $s/s_{\rm crit}=0.25$ converges toward Plummer (Sec. 6).
   - *BCG vs. member kinematics caveat & finite-core sheet:* Inside the Granata et al. (2025) BCG aperture $R_{\rm ap} = 0.6''$ ($2.89$ kpc), $71.8\%$ of the projected mass belongs to the BCG itself and $28.2\%$ to DM+other components ($40.7\%$ BCG / $59.3\%$ DM+other inside $R_{\rm eff} \approx 2.5'' = 12$ kpc). Under optimistic global-MST scaling (Sec. 2.3), adding the 13 members shrinks $\sigma(\Delta t_{1d,1a})/|\Delta t_{1d,1a}|$ from $6.9\%$ to $2.4\%$ (`dk=0.02`, $30$k, `macro_mult`, ESS $= 421.0$), but that gain disappears if the internal sheet acts only on the smooth DM halo while member galaxies remain fixed. For cored sheets $\kappa_c(\theta) = \kappa_{c0} r_c^2/(\theta^2 + r_c^2)$ with $r_c \ge 10''$ at $\lambda_{\rm int} = 0.90$, the 3D mass contribution inside $R_{\rm ap}=0.6''$ shifts $\sigma_{\rm BCG}^2/\sigma_{\rm BCG,0}^2$ by only $+0.0030$ ($0.9052$ vs. $0.9022$ at $r_c = \infty$).
5. **Illustrative continuous-$\lambda_l$ reweighting demonstration on PLCK G165.7+67.0 (SN H0pe):** Pascale et al. (2025, `arXiv:2403.18902`, Appendix D) fit 5D multivariate Gaussian Mixture Models to unpublished joint $(\Delta t_{ab}, \Delta t_{cb}, \mu_a, \mu_b, \mu_c)$ MCMC samples. Approximating Table 1's 1D medians and 68% intervals as independent split-normals omits internal model and observational correlations and gives a $\sigma_\lambda = 0$ `phot_spec` baseline of $73.9^{+6.8}_{-5.4}\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$ (Model 5 weight $0.87$) instead of the published $75.7^{+8.1}_{-5.5}$ (Model 5 weight $\sim 0.65$), a baseline offset comparable to the $\sigma_\lambda = 0 \to 0.10$ median change. **We therefore present this Table 1 calculation strictly as an illustrative demonstration rather than a measured shift in $H_0$.** Introducing a continuous per-model $\lambda_l$ ($\Delta t \to \lambda_l\Delta t$, $\mu \to \lambda_l^{-2}\mu$, preserving $\Delta t\sqrt{\mu}$) illustrates three structural effects: (i) de-concentrating single-model weight in `phot_spec` (Model 5 weight drops from $0.87$ [$N_{\rm eff}=1.32$] to $0.67$ [$N_{\rm eff}=2.01$] at $\sigma_\lambda=0.10$ and $0.42$ [$N_{\rm eff}=3.36$] for flat $\lambda \in [0.5, 1.5]$), (ii) widening the $H_0$ posterior half-width from $\pm 6.1$ to $\pm 7.8$ ($+28.5\%$) and $\pm 10.2\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$ ($+66.5\%$), and (iii) favoring $\lambda > 1$ ($\mu \to \lambda^{-2}\mu$), matching the sign of the $>1$ mag magnification overestimate reported independently across SN H0pe lens models by Agrawal et al. (2026, `arXiv:2510.07637v2`). A $\sigma_\lambda = 0$ correlation diagnostic (Sec. 5.4) confirms that adding internal lens-model $(\Delta t, \mu)$ correlation moves the baseline upward toward the published value and reduces Model 5's weight.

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

### 2.2 Exact Multi-Redshift Compensation, Decomposition, and Sampling Priors

Requiring every observed image $\boldsymbol{\theta}_i$ (in source family $s(i)$ at redshift $z_k$) to satisfy $\boldsymbol{\theta}_i - \hat{w}_k(\lambda_{\rm int}\boldsymbol{\alpha}_0 + \kappa_c\boldsymbol{\alpha}_c + \boldsymbol{\alpha}_{\mathcal{P}}) = \lambda_s \boldsymbol{\beta}_s^{(0)} + \mathbf{c}_s$ (where $\boldsymbol{\beta}_s^{(0)} = \boldsymbol{\theta}_i - w_k \boldsymbol{\alpha}_0(\boldsymbol{\theta}_i)$ for an exact baseline) yields the **exact linear constraint system**
$$\mathsf{A}\,\mathbf{m} + \mathsf{C}_{\rm off}\,\mathbf{c} = \mathbf{r}(\lambda_{\rm int}, \boldsymbol{\kappa}_{\rm los}, r_c),$$
where row block $i$ of $\mathsf{A} \in \mathbb{R}^{2N\times N_c}$ is $[\boldsymbol{\alpha}_j(\boldsymbol{\theta}_i)]_{j=1}^{N_c}$, row block $i$ of $\mathsf{C}_{\rm off}$ is $+\hat{w}_{k(i)}^{-1}\mathbb{I}_2$ on the columns of source $s(i)$ (implemented via `GMSTOperator.build_c_off` and recomputed with per-draw $\hat{w}_{k(i)}$ when `include_los=True`), and
$$\mathbf{r}_i = \frac{1 - \lambda_s}{\hat{w}_k}\,\boldsymbol{\theta}_i + \left(\lambda_s \frac{w_k}{\hat{w}_k} - \lambda_{\rm int}\right)\boldsymbol{\alpha}_0(\boldsymbol{\theta}_i) - (1 - \lambda_{\rm int})\boldsymbol{\alpha}_c(\boldsymbol{\theta}_i; r_c).$$
We use $\lambda_s = \lambda_{\rm int}$ (`same`; Teodori's choice $\lambda_s = \lambda_{\rm int}\hat{w}_k/w_k$ cancels the $\boldsymbol{\alpha}_0$ term).

**Limiting cases (verified analytically and numerically):**
- *Single source plane ($w_k \equiv 1$, $\boldsymbol{\kappa}_{\rm los} = 0$, $r_c = \infty$, $\mathbf{c} = 0$):* $\mathbf{r} \equiv \mathbf{0} \implies \mathbf{m}_{\rm comp} \equiv \mathbf{0}$, recovering Falco et al. (1985) MST identically ($\Delta t \to \lambda_{\rm int}\Delta t$, $\mu \to \lambda_{\rm int}^{-2}\mu$).
- *Pure homogeneous ShaDes ($\lambda_{\rm int} = 1$, $\boldsymbol{\kappa}_{\rm los} = 0$):* $\mathbf{r} \equiv \mathbf{0} \implies \mathbf{m} \in \ker[\mathsf{A}]$ (Meena et al. 2026 Eqs. 1–2).
- *General multi-redshift GMST:* Given a positive-definite prior metric $\mathsf{M}$ on $\mathbb{R}^{N_c}$ (we test `basis_l2`, `map_L2` $= \langle (\Delta\kappa)^2\rangle_{\rm ell}$, `map_H1` $= \langle (\Delta\kappa)^2 + s_{\rm crit}^2|\nabla\Delta\kappa|^2\rangle_{\rm ell}$, the 2D UV-convergent biharmonic/Matérn-1 metric `map_H2` $= \langle (\Delta\kappa)^2 + 2s_{\rm crit}^2|\nabla\Delta\kappa|^2 + s_{\rm crit}^4(\nabla^2\Delta\kappa)^2\rangle_{\rm ell}$, and `LTM` weighted by $(\kappa_0(\boldsymbol{\theta}_c)+0.05)^{-2}$), the unique minimum-$\mathsf{M}$-norm compensating solution is
  $$\mathbf{m}_{\rm comp} = \mathsf{M}^{-1}\mathsf{A}^{\mathsf T}(\mathsf{A}\mathsf{M}^{-1}\mathsf{A}^{\mathsf T})^{-1}\mathbf{r}$$
  (extended by the KKT saddle system with `C_off = +1/w_hat_k` when $\mathbf{c} \neq \mathbf{0}$). The general exact-position solution is $\mathbf{m} = \mathbf{m}_{\rm comp} + \mathbf{m}_{\rm hom}$, with $\mathbf{m}_{\rm hom} \in \ker[\mathsf{A}]$.
- *Sampling priors for Bayesian marginalization:* In all MACS J0138 ensembles we draw:
  1. Internal mass-sheet parameter $\lambda_{\rm int} \sim \mathcal{U}(0.65, 1.35)$ (checked against $\mathcal{U}(0.50, 1.50)$ in Sec. 5.3, verifying that physical positivity and image-type cuts confine all admitted draws strictly inside $[0.671, 1.277]$ so the $[0.65, 1.35]$ bounds do not truncate the posterior).
  2. Multi-plane LOS convergences $\boldsymbol{\kappa}_{\rm los} \sim \mathcal{N}(\mathbf{0}, \Sigma_{\rm Limber})$ from the flat-$\Lambda$CDM nonlinear Limber covariance (Sec. 5.1).
  3. Homogeneous ShaDe perturbation $\mathbf{m}_{\rm hom} \sim \mathcal{N}(\mathbf{0}, \sigma_{\Delta\kappa}^2 (\mathsf{M}|_{\ker})^{-1})$ normalized so $\mathbb{E}[\mathrm{rms}(\Delta\kappa_{\rm hom})^2] = \sigma_{\Delta\kappa}^2$ on the active image-plane grid. Because $\sigma_{\Delta\kappa}$ and $\mathsf{M}$ are chosen rather than calibrated from hydrodynamical cluster simulations, we sweep $\sigma_{\Delta\kappa} \in \{0, 0.02, 0.03, 0.05, 0.08\}$ and all five metrics as a sensitivity analysis.
  4. BCG orbital anisotropy $\beta_{\rm anis} \sim \mathcal{U}(-0.3, 0.3)$.
- *Finite positional uncertainty (`ShaDes+`):* Incorporating Lombardi's (2026) linearized contrast precision $\mathsf{\Theta}_{\rm cont}$ on deflections (eliminating per-family constant source shifts analytically), the Bayesian Gaussian posterior over all $N_c$ coefficients around $\mathbf{m}_{\rm comp}$ is $\delta\mathbf{m} \sim \mathcal{N}\!\left(\mathbf{0},\, [\mathsf{M}/z_{\rm scale}^2 + \mathsf{A}^{\mathsf T}\mathsf{\Theta}_{\rm cont}\mathsf{A}]^{-1}\right)$.

### 2.3 Observables and Physical Bounds

1. **Arrival times at $z_r$:** Matching Teodori (2026) Eq. (46) and Meena et al. (2026) Eq. (7),
   $$\tau(\boldsymbol{\theta}; \boldsymbol{\beta}_r) = \tau_0 \frac{D_r}{D_{rd}} \frac{(1-\kappa_d)(1-\kappa_r)}{1-\kappa_{rd}} \left[\frac{1}{2}|\boldsymbol{\theta} - \boldsymbol{\beta}_{\rm eff}|^2 - \psi_{\rm eff}(\boldsymbol{\theta})\right],$$
   where $\boldsymbol{\beta}_{\rm eff} = \lambda_{\rm int}\boldsymbol{\beta}_r^{(0)} + \mathbf{c}_r$ in exact-position mode, and is updated to the inverse-covariance ($B_k$-)weighted perturbed source mean across the observed images of each family in finite-$\sigma_{\rm pos}$ (`ShaDes+`) mode.
2. **Magnifications:** $\mu_i = \bigl[(1-\kappa_{k(i)})^2 \det(\mathbb{I} - \hat{w}_{k(i)} \nabla\boldsymbol{\alpha}_{\rm eff}(\boldsymbol{\theta}_i))\bigr]^{-1}$.
3. **Physical surface mass density positivity:** $\kappa_{\rm phys} \propto \kappa_{\rm eff}(\boldsymbol{\theta}) \ge 0$ everywhere on the active image-plane grid.
4. **Parity, local image type, arrival-time order, and multiplicity cuts:** Every ensemble requires preservation of $\mathrm{sgn}(\det A_i)$ and local image type (minimum/saddle/maximum) at all 23 observed images, positive BCG and member $\sigma^2$, and arrival-time ordering $\Delta t_{1b,1a} < 0 < \Delta t_{1d,1a}$. We evaluate image multiplicity across all 8 systems via vectorized grid triangle-containment (baseline grid counts `[7,5,5,7,7,7,3,3]`) and distinguish four explicit admissibility levels throughout Sec. 5.3 and Sec. 6:
   - `no_mult`: positivity, image type, positive $\sigma^2$, and arrival order only (**no multiplicity cut**);
   - `macro_mult`: adds the macro-multiplicity cut allowing `{5, 7}` (0 or $+2$ unresolved images from the jellyfish galaxy JF2 micro-caustic) on systems `0, 3, 4, 5` and exact `[5, 5, 3, 3]` on systems `1, 2, 6, 7`;
   - `macro_host`: diagnostic variant of `macro_mult` that also allows `{5, 7}` on system `2` (`3_Host`, the same host galaxy as `1_Encore`, whose image `3d` lies $1.45''$ from JF2 and crosses JF2's micro-caustic on $\lambda_{\rm int} \in [1.05, 1.20]$);
   - `strict_mult`: requires exact baseline grid counts `[7,5,5,7,7,7,3,3]` on all 8 systems.
5. **BCG and member stellar kinematics:** Because both Abel inversion and the Mamon & Łokas (2005) spherical Jeans integral (constant stellar anisotropy $\beta_{\rm anis} \sim \mathcal{U}(-0.3, 0.3)$, Hernquist light profile with $r_{\rm eff}=12$ kpc, aperture $R_{\rm ap}=0.6''$, Gaussian seeing FWHM $= 0.8''$) are strictly linear in $\kappa(R)$, we precompute the linear functional
   $$\sigma_{\rm los,BCG}^2 = \frac{1-\kappa_r}{1-\kappa_{rd}}\left[\lambda_{\rm int} w_0(\beta_{\rm anis}) + (1-\lambda_{\rm int}) w_{\rm sh}(\beta_{\rm anis}; r_c) + \mathbf{w}_{\rm B}(\beta_{\rm anis})^{\mathsf T}\mathbf{m}\right],$$
   where for a fixed observed angular aperture ($R_{\rm phys} = (1-\kappa_d) D_d \theta_{\rm ap}$), the factor $(1-\kappa_d)$ cancels identically between $M_{\rm true}$ and $R_{\rm phys}$, matching Teodori (2026) Eqs. (31) and (44) ($1/\lambda_d^\alpha = (1-\kappa_r)/(1-\kappa_{rd})$; neglecting only the $\mathcal{O}(\sigma(\kappa_d)) \approx 0.4\%$ rescaling of the fixed physical $r_{\rm eff}$). Fast linear BCG Jeans agrees with full Abel+Jeans evaluation to `0.00e+00 km/s`, and Granata et al.'s (2025) quoted `dsigma_v = 16.1 km/s` is already their conservative 5% error (no extra 5% floor is stacked on top). For the 13 Granata et al. (2025) cluster members, `member_sigma2_shifts` evaluates projected mass shifts inside $R_{\rm ap} = 0.75''$ with a 5% systematic error floor per member, carrying three explicit caveats: (i) it assumes global-MST scaling (member masses scale by $\lambda_{\rm int}$; inapplicable if a sheet acts solely on the smooth DM halo), (ii) it treats smooth cluster-scale $\Delta\kappa_{\rm mem}$ as 100% localized in 3D inside $0.75''$, and (iii) it approximates baseline enclosed mass by an untruncated SIS $M_{0,m}$. Thus the member term is an optimistic upper bound on member-kinematics constraining power, so BCG-only and BCG+members are always reported separately.
6. **Contrast likelihood $\mathcal{L}^{\rm C}$:** $\log\mathcal{L}^{\rm C} = -\sum_{k=1}^K \bigl[(I_k - 1)\ln(2\pi) + \frac{1}{2}\chi^2_k\bigr]$ (Lombardi 2026 Eq. 12), compared directly against $\mathcal{L}^{\rm G}$ (Eq. 6).

---

## 3. Published Data Sources and Baseline Validation

All input data were extracted directly from opened arXiv sources (specifically using the `.tex` source `2503.09718.tex` for Ertl et al. 2025 Table 4 to avoid an arXiv HTML rendering bug that turned `\phantom{$-$}` into minus signs):

- **MACS J0138.0$-$2155 ($z_d = 0.336$, $H_0^{\rm fid}=70$, $\Omega_m=0.3$, flat $\Lambda$CDM):** 23 gold multiple images and elliptical uncertainties (Ertl et al. 2025, `arXiv:2503.09718`, Table 4; +West, +North relative to BCG at RA $= 24.51570318^\circ$, Dec $= -21.92547911^\circ$); BCG ($\sigma_v = 321.9 \pm 16.1\;\mathrm{km\,s^{-1}}$, $R_{\rm ap}=0.6''$), 13 passive cluster members, and LOS galaxies (Granata et al. 2025, `arXiv:2412.13250`, Table 1); SN Encore $\Delta t_{1b,1a} = -39.8^{+3.9}_{-3.3}$ days, raw photometric $\mu_{1a}=21.8^{+1.2}_{-1.3}$, $\mu_{1b}=32.4^{+2.4}_{-2.2}$, and full micro+millilensing $\mu_{1a}=21.8^{+9.3}_{-8.6}$, $\mu_{1b}=32.4^{+11.1}_{-11.0}$ (Pierel et al. 2026, `arXiv:2509.12301`, Sec. IV.3.3, Tables 3 & 5); 7-model benchmark predictions (Suyu et al. 2026, `arXiv:2509.12319`, Tables 5–6). Compare also Bazzanini et al. (2026, `arXiv:2606.25205v4`, Abstract & Sec. 4.4), who obtain $\Delta_{\rm rms}=0.15''$, $\Delta t_{1d,1a}=3122^{+75}_{-70}$ d, $\Delta t_{2d,2a}=3902^{+67}_{-72}$ d, and BMA $H_0 = 69.2^{+9.6}_{-8.0}\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$ with `Gravity.jl` without marginalizing over continuous MSD/ShaDes.
- **Note on member catalog:** Because Ertl et al. Table 8 (all 84 cluster members) returned HTTP 404 at CDS/VizieR, our baseline model $\mathcal{M}_0$ uses the 2 PIEMD DM halos + 7 individually modeled galaxies (BCG, G1/ID116, JF1–3, FG, BG) from Ertl Table 10 plus the 12 additional Granata et al. (2025) spectroscopic members with directly measured $\sigma_v$ (Faber–Jackson scaled $r_t$). Refitting via $\mathcal{L}^{\rm C}$ yields $\chi^2 = 3.40$, $\mathrm{rms} = 0.171''$, and reproduces published SN Encore observables closely:

| Image | Model $(\kappa, \gamma, \mu)$ | Ertl+2025 Table 7 $(\kappa, \gamma)$ | Suyu+2026 `GLEE-baseline` $\mu$ |
|---|---|---|---|
| 1a | $(0.719, 0.341, -26.9)$ | $(0.75, 0.31)$ | $-26.6$ |
| 1b | $(0.645, 0.319, +41.4)$ | $(0.66, 0.30)$ | $+39.6$ |
| 1c | $(0.624, 0.233, +11.5)$ | $(0.63, 0.25)$ | $+11.0$ |
| 1d | $(1.090, 0.600, -2.8)$ | $(1.08, 0.62)$ | $-2.6$ |

Baseline time delays: $\Delta t_{1b,1a} = -35.81$ d (unweighted mean source; $-35.43$ d on `GMSTOperator` using magnification-weighted $\boldsymbol{\beta}_0$; Suyu `GLEE-baseline`: $-36.9$ d), $\Delta t_{1d,1a} = 3162.5$ d (unweighted; $3168.0$ d on `GMSTOperator`; Suyu: $3143$ d, Bazzanini+2026 `Gravity.jl`: $3122^{+75}_{-70}$ d), host proxy $\Delta t_{3d,3a} = 3012.9$ d, and baseline BCG $\sigma_{\rm los} = 329.94\;\mathrm{km\,s^{-1}}$ (Granata+2025: $321.9 \pm 16.1\;\mathrm{km\,s^{-1}}$, $0.5\sigma$). Note that `1d` and `3d` both lie near JF2 `(-5.114, +6.941)`, which creates a galaxy-scale micro-pair reflected in baseline grid count `[7,5,5,7,7,7,3,3]`.

- **PLCK G165.7+67.0 (SN H0pe):** 7 lens-model 1D marginalized predictions and photometric/spectroscopic measurements from Pascale et al. (2025, `arXiv:2403.18902`, Tables 1 & 2). Because Pascale et al. (2025, Appendix D) fit 5D multivariate GMMs to unpublished joint $(\Delta t_{ab}, \Delta t_{cb}, \mu_a, \mu_b, \mu_c)$ MCMC samples, modeling Table 1 as independent split-normals drops internal correlations and serves strictly as an illustrative demonstration (Sec. 5.4). Contextualized with Agrawal et al. (2026, `arXiv:2510.07637v2`, Abstract), who report that all SN H0pe lens models overestimate the SN Ia magnification by $>1$ mag, and Galan et al. (2026, `arXiv:2510.20561v2`, Sec. 3.2 & App. B), who find multi-image-scale extended-arc residuals along the SN H0pe host (Arc 2) indicative of missing lens-model flexibility.

---

## 4. Verification & Limiting-Case Checks

1. **Analytic profiles vs. finite differences ($\epsilon = 10^{-6}''$):** Maximum errors across 4 test points: `PIEMD(q=0.63)` $\alpha: 2.2\times 10^{-8}$, $\kappa: 5.3\times 10^{-10}$, $\gamma_1: 5.1\times 10^{-10}$, $\gamma_2: 4.1\times 10^{-10}$, curl: $8.9\times 10^{-10}$; `PIEMD(q=1.0)` $\le 3.3\times 10^{-8}$; `dPIE(q=0.89)` $\le 1.1\times 10^{-8}$; `Plummer` $\le 1.7\times 10^{-10}$; `Gaussian` $\le 7.0\times 10^{-9}$; `CoredSheet` $\le 6.3\times 10^{-8}$.
2. **Abel 3D deprojection & spherical Jeans:** Constant sheet gives $\max|M_{3\rm D}|/M_{2\rm D}(10\,\mathrm{kpc}) = 2.79\times 10^{-14}$; cored sheet ($r_c=20''$) matches analytic $M_{3\rm D}$ to max relative error $1.70\times 10^{-3}$ over $0.5\text{--}100$ kpc. Isotropic Hernquist-in-SIS ($\sigma_{\rm SIS}=300\;\mathrm{km\,s^{-1}}$) gives $297.36\;\mathrm{km\,s^{-1}}$ ($0.88\%$ quadrature residual) and exact scaling $\sigma^2(\lambda=0.8)/\sigma^2(1.0) = 0.80000000$. Fast linear BCG Jeans matches full Abel+Jeans to `0.00e+00 km/s`.
3. **Single-plane MST invariance of $\mathcal{L}^{\rm C}$ vs. $\mathcal{L}^{\rm G}$** (all 8 systems set to $z_s=1.949$, $B_0 = 10^{-6}$): across $\lambda \in \{0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3\}$, $|\Delta\log\mathcal{L}^{\rm C}| \le 1.5\times 10^{-11}$, while $\Delta\log\mathcal{L}^{\rm G}$ matches $2K\ln\lambda$ to $2.4\times 10^{-4}$ (e.g., $-5.7066$ vs. $-5.7068$ at $\lambda=0.7$; $+4.1976$ vs. $+4.1978$ at $\lambda=1.3$).
4. **Multi-plane FG/BG scaling check:** Shifting FG ($z=0.309$) and BG ($z=0.371$) to $z_d=0.336$ changes their deflections at SN Encore images `1a`–`1d` by $0.0009''\text{--}0.0031''$ (FG) and $0.0177''\text{--}0.0238''$ (BG), consistent with Ertl et al. (2025) finding `single_plane`/`baseline` within $\sim 1\sigma$ of multi-plane `iso_halo`.
5. **Multi-redshift GMST exactness & $\mathcal{L}^{\rm C}$ vs. $\mathcal{L}^{\rm G}$:** For $\lambda_{\rm int} \in [0.85, 1.15]$ with $\mathcal{P}_{\rm comp}$ (`map_H1`), $\|\mathsf{A}\mathbf{m}_{\rm comp} + \mathsf{C}_{\rm off}\mathbf{c}_{\rm comp} - \mathbf{r}\|_\infty \le 1.0\times 10^{-11}''$, $\log\mathcal{L}^{\rm C}$ varies by only $0.26$ nats ($-29.222$ to $-29.479$), whereas $\log\mathcal{L}^{\rm G}$ shifts by $+8.12$ nats ($-105.554$ to $-97.439$).
6. **ShaDes benchmark vs. Meena et al. (2026) (`2610.15999`):** Pushing $100$ random directions in the null space ($s = 0.5 s_{\rm crit}$, Plummer, `basis_l2`) to positivity+multiplicity+parity bounds yields:
   - *No offset ($n_{\rm free} = 134$):* `pos_only` gives $\sigma_{\Delta t}(1b,1a) = 45.87$ d, $\sigma_{\Delta t}(3d,3a) = 323.54$ d, $\sigma_{\Delta t}(1d,1a) = 323.54$ d (`med_rms_dk = 0.1072`); adding strict multiplicity+parity cuts these to $\sigma_{\Delta t}(1b,1a) = 13.67$ d, $\sigma_{\Delta t}(3d,3a) = 114.63$ d, $\sigma_{\Delta t}(1d,1a) = 114.62$ d (`med_rms_dk = 0.02944`, `max_dalpha = 0.2365"`), reproducing the order and caustic-suppression behavior of Meena et al. (2026) ($7$ d, and $14$ d at $s=0.4 s_{\rm crit}$; $60$ d long baseline).
   - *With constant offsets ($n_{\rm free} = 150$, fixed `C_off = +1/w_hat_k`):* `pos_only` gives $\sigma_{\Delta t}(1b,1a) = 100.35$ d, $\sigma_{\Delta t}(3d,3a) = 578.71$ d, $\sigma_{\Delta t}(1d,1a) = 610.13$ d (`med_rms_dk = 0.1185`); strict multiplicity+parity gives $\sigma_{\Delta t}(1b,1a) = 4.62$ d, $\sigma_{\Delta t}(3d,3a) = 44.38$ d, $\sigma_{\Delta t}(1d,1a) = 46.94$ d (`med_rms_dk = 0.00244`, `med_max_c = 0.0225"`, `max_dalpha = 0.2365"`). **Important discrepancy:** this does **not** match Meena et al. (2026)'s `112 d` long-baseline offset value because in the un-rescaled `basis_l2` null space of `[A_raw, C_off]`, unit-norm directions carry large source-offset components relative to $\mathbf{m}$, so strict exact-count multiplicity terminates bisection at `med max|c| = 0.0225"` before $\mathbf{m}$ can grow to `rms_dk ~ 0.03`.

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

| Metric | Offsets | Parity OK | $\lVert\text{res}\rVert_\infty$ ($''$) | $\mathrm{rms}\,\Delta\kappa$ | $\Delta t_{1b,1a}$ (d) | $\Delta t_{1d,1a}$ (d) | $\lvert\mu_{1a}\rvert$ | $\lvert\mu_{1b}\rvert$ | $\sigma_{\rm BCG}$ (km/s) | $\max\lvert\mathbf{c}\rvert$ ($''$) |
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

*(With `C_off = +1/w_hat_k`, allowing $\mathbf{c}_0 \approx 0.23''$ on `map_H1` shifts $\Delta t_{1b,1a}$ by only $-1.40$ d relative to `off=False` [$-34.21$ vs. $-32.81$ d] while preserving `max_dalpha = 0.2129"` and lowering `rms Δκ` by $26\%$.)*

One-parameter GMST scan (`map_H1`, no offsets, $r_c = \infty$): positivity ($\kappa \ge 0$) and all 23 image parities are preserved across $\lambda_{\rm int} \in [0.90, 1.25]$ (`3e` flips at $\lambda_{\rm int} \le 0.85$, plus `5c` at $0.70$; `min κ = -0.0178 < 0` and `3d` flips at $\lambda_{\rm int} = 1.30$). On the $81\times 81$ grid, `macro_mult` (`cnt[2]==5`) holds at $\lambda_{\rm int} \in \{0.90, 0.95, 1.00, 1.25\}$ but fails at $\{1.05, 1.10, 1.15, 1.20\}$ because system 2 (`3_Host`, whose image `3d` lies $1.45''$ from JF2) crosses JF2's micro-caustic (`cnt[2] = 7` at `1.10, 1.15, 1.20`, and `8` at `1.05` from a critical-curve cell hit); `macro_host` (`cnt[2] in {5, 7}`) passes at `0.90, 0.95, 1.00, 1.10, 1.15, 1.20, 1.25`.

### 5.3 MACS J0138.0$-$2155 Residual-MSD & ShaDes Prior-Sensitivity Analysis

All ensembles below draw $\lambda_{\rm int} \sim \mathcal{U}(0.65, 1.35)$ with flat-$\Lambda$CDM nonlinear Limber LOS covariance, $r_c = \infty$, and `map_H1` (unless otherwise specified). **Because the Gaussian ShaDe amplitude $\sigma_{\Delta\kappa}$ is uncalibrated and the prior alone already accounts for nearly the entire short-baseline $\Delta t_{1b,1a}$ dispersion, all ShaDes-included widths are sensitivity results rather than a measured error budget.**

**Table 5.3a — Direct Multiplicity-Cut Comparison on Identical Draws** (`map_H1`, Limber LOS, $\lambda_{\rm int} \sim \mathcal{U}(0.65, 1.35)$):

| Ensemble ($N_{\rm MC}$, seed) | Mult. cut | $f_{\rm adm}$ ($N_{\rm adm}$) | Prior-only $\sigma(\Delta t_{1b})/\lvert\Delta t_{1b}\rvert$ | `SNfull+BCG` ESS | $\lambda_{\rm int}$ | `SNfull+BCG` $\Delta t_{1b,1a}$ (d, frac $\sigma$) | $\Delta t_{1d,1a}$ (frac $\sigma$) | $H_{0,\rm fut}$ ($1d,1a$) | `SNphot+BCG` $H_{0,\rm fut}$ (ESS) |
|---|---|---|---|---|---|---|---|---|---|
| $\sigma_{\Delta\kappa}=0$ (`4k`, 3000) | `no_mult` | $54.5\%$ ($2179$) | $8.7\%$ | $1326.9$ | $1.023 \pm 0.091$ | $-36.0 \pm 2.4$ ($6.8\%$) | $6.5\%$ | $71.4^{+5.3}_{-4.6}$ | $76.9^{+2.4}_{-2.3}$ ($211.3$) |
| $\sigma_{\Delta\kappa}=0$ (`4k`, 3000) | `macro_mult` | $22.7\%$ ($909$) | $10.8\%$ | $592.8$ | $0.958 \pm 0.083$ | $-34.4 \pm 2.2$ ($6.4\%$) | $6.3\%$ | $67.8^{+2.8}_{-2.7}$ | $80.9^{+1.6}_{-1.4}$ ($73.5$) |
| $\sigma_{\Delta\kappa}=0$ (`4k`, 3000) | `macro_host` | $44.2\%$ ($1768$) | $8.4\%$ | $1070.8$ | $1.021 \pm 0.093$ | $-35.9 \pm 2.5$ ($6.8\%$) | $6.7\%$ | $71.2^{+6.0}_{-4.6}$ | $77.0^{+2.4}_{-2.3}$ ($165.5$) |
| $\sigma_{\Delta\kappa}=0$ (`4k`, 3000) | `strict_mult` | $3.17\%$ ($127$) | $2.1\%$ | $113.5$ | $0.995 \pm 0.024$ | $-35.4 \pm 0.8$ ($2.2\%$) | $1.4\%$ | $69.8^{+1.2}_{-1.2}$ | $71.0^{+1.5}_{-1.1}$ ($4.0$†) |
| $\sigma_{\Delta\kappa}=0.02$ (`30k`, 6000) | `no_mult` | $48.9\%$ ($14672$) | $38.0\%$ | $4583.8$ | $1.022 \pm 0.097$ | $-38.0 \pm 12.2$ ($32.0\%$) | $7.1\%$ | $71.5^{+5.3}_{-5.3}$ | $72.0^{+5.1}_{-4.8}$ ($383.0$) |
| $\sigma_{\Delta\kappa}=0.02$ (`30k`, 6000) | **`macro_mult`** | **$13.5\%$ ($4039$)** | **$35.4\%$** | **$1246.0$** | **$0.957 \pm 0.088$** | **$-38.0 \pm 11.4$ ($30.1\%$)** | **$6.9\%$** | **$67.8^{+3.5}_{-2.9}$** | **$68.3^{+4.4}_{-2.7}$ ($94.2$)** |
| $\sigma_{\Delta\kappa}=0.02$ (`30k`, 6000) | `macro_host` | $29.6\%$ ($8867$) | $34.5\%$ | $2864.1$ | $1.029 \pm 0.093$ | $-38.5 \pm 11.7$ ($30.3\%$) | $6.8\%$ | $71.8^{+5.5}_{-5.0}$ | $72.2^{+5.7}_{-4.7}$ ($238.9$) |
| $\sigma_{\Delta\kappa}=0.02$ (`30k`, 6000) | `strict_mult` | $2.65\%$ ($795$) | $37.0\%$ | $276.8$ | $0.997 \pm 0.036$ | $-39.4 \pm 11.2$ ($28.4\%$) | $2.9\%$ | $69.7^{+1.9}_{-1.8}$ | $70.0^{+1.7}_{-1.8}$ ($23.5$†) |
| $\sigma_{\Delta\kappa}=0.05$ (`20k`, 2026) | `no_mult` | $15.5\%$ ($3089$) | $58.9\%$ | $642.0$ | $1.023 \pm 0.098$ | $-46.8 \pm 25.3$ ($54.1\%$) | $8.0\%$ | $71.3^{+6.0}_{-5.8}$ | $71.6^{+4.4}_{-7.9}$ ($37.3$†) |
| $\sigma_{\Delta\kappa}=0.05$ (`20k`, 2026) | `macro_mult` | $2.12\%$ ($424$) | $50.1\%$ | $95.4$ | $0.958 \pm 0.100$ | $-48.8 \pm 24.4$ ($50.1\%$) | $8.9\%$ | $67.9^{+8.1}_{-4.1}$ | $69.7^{+9.3}_{-2.7}$ ($5.7$†) |
| $\sigma_{\Delta\kappa}=0.05$ (`60k`, 20260) | `no_mult` | $15.6\%$ ($9361$) | $58.8\%$ | $1933.5$ | $1.022 \pm 0.102$ | $-48.8 \pm 25.4$ ($52.1\%$) | $8.2\%$ | $71.3^{+6.1}_{-5.9}$ | $70.6^{+6.1}_{-5.5}$ ($129.4$) |
| $\sigma_{\Delta\kappa}=0.05$ (`60k`, 20260) | **`macro_mult`** | **$2.29\%$ ($1372$)** | **$49.1\%$** | **$277.9$** | **$0.965 \pm 0.107$** | **$-53.6 \pm 23.8$ ($44.5\%$)** | **$9.0\%$** | **$68.0^{+8.5}_{-3.9}$** | **$66.5^{+4.1}_{-1.9}$ ($16.3$†)** |
| $\sigma_{\Delta\kappa}=0.05$ (`60k`, 20260) | `macro_host` | $6.02\%$ ($3611$) | $48.7\%$ | $806.2$ | $1.047 \pm 0.099$ | $-51.7 \pm 23.3$ ($45.1\%$) | $7.9\%$ | $72.2^{+5.7}_{-6.0}$ | $70.7^{+6.2}_{-5.3}$ ($56.4$) |
| $\sigma_{\Delta\kappa}=0.05$ (`60k`, 20260) | `strict_mult` | $0.72\%$ ($434$) | $52.3\%$ | $72.3$ | $0.995 \pm 0.071$ | $-50.2 \pm 27.0$ ($53.8\%$) | $6.3\%$ | $70.0^{+3.4}_{-3.9}$ | $69.3^{+3.0}_{-3.3}$ ($5.4$†) |

*(Note: At $\sigma_{\Delta\kappa}=0.05$ under `macro_mult`, $\sigma(\Delta t_{1b,1a})$ in days is stable between $20$k [$24.4$ d vs. $24.9$ d prior] and $60$k [$23.8$ d vs. $24.9$ d prior]; the fractional shift $50.1\% \to 44.5\%$ reflects Monte Carlo fluctuation in the median denominator $-48.8 \to -53.6$ d of the skewed truncated distribution. `†` Low ESS $<50$; indicative only.)*

**Table 5.3b — Data Ablation with `macro_mult` Enforced at $\sigma_{\Delta\kappa} = 0.05$** (`map_H1`, $N_{\rm MC} = 60{,}000$, $f_{\rm adm} = 2.29\%$, $N_{\rm adm} = 1372$):

| Data combination | ESS | $\lambda_{\rm int}$ | $\Delta t_{1b,1a}$ (d, frac $\sigma$) | $\Delta t_{1d,1a}$ (frac $\sigma$) | $H_{0,\rm now}$ (flat `[30,130]`) | $H_{0,\rm fut}$ ($1d,1a$, 1% dt) |
|---|---|---|---|---|---|---|
| Prior only | $1372.0$ | $1.169^{+0.077}_{-0.244}$ | $-50.6 \pm 24.9$ ($49.1\%$) | $10.6\%$ | $91.0^{+26.4}_{-29.8}$ | $78.3^{+5.0}_{-12.6}$ |
| + BCG | $694.2$ | $0.957^{+0.073}_{-0.056}$ | $-49.7 \pm 25.1$ ($50.5\%$) | $8.7\%$ | $90.6^{+27.0}_{-32.3}$ | $67.8^{+6.6}_{-4.1}$ |
| + BCG + 13 members* | $54.6$ | $0.976^{+0.023}_{-0.037}$ | $-54.0 \pm 22.3$ ($41.2\%$) | $4.7\%$ | $96.4^{+21.7}_{-33.9}$ | $68.7^{+2.9}_{-3.9}$ |
| + SNfull | $594.8$ | $1.178^{+0.066}_{-0.246}$ | $-52.2 \pm 23.7$ ($45.3\%$) | $10.2\%$ | $92.1^{+25.1}_{-29.0}$ | $78.3^{+5.2}_{-12.2}$ |
| + SNfull + BCG | $277.9$ | $0.965^{+0.094}_{-0.062}$ | $-53.6 \pm 23.8$ ($44.5\%$) | $9.0\%$ | $93.4^{+24.0}_{-31.4}$ | $68.0^{+8.5}_{-3.9}$ |
| + SNfull + BCG + mem*† | $19.5$ | $0.976^{+0.029}_{-0.043}$ | $-50.2 \pm 21.4$ ($42.7\%$) | $4.4\%$ | $95.1^{+17.5}_{-18.2}$ | $67.3^{+3.8}_{-2.8}$ |
| + SNphot + BCG† | $16.3$ | $0.949^{+0.037}_{-0.058}$ | $-49.5 \pm 17.9$ ($36.1\%$) | $7.3\%$ | $89.9^{+24.1}_{-25.0}$ | $66.5^{+4.1}_{-1.9}$ |
| + SNphot + BCG + mem*† | $4.8$ | $0.966^{+0.011}_{-0.033}$ | $-48.2 \pm 11.5$ ($23.9\%$) | $3.1\%$ | $86.0^{+10.9}_{-18.0}$ | $67.2^{+2.5}_{-2.1}$ |

**Table 5.3c — Data Ablation with `macro_mult` Enforced at $\sigma_{\Delta\kappa} = 0.02$** (`map_H1`, $N_{\rm MC} = 30{,}000$, $f_{\rm adm} = 13.46\%$, $N_{\rm adm} = 4039$):

| Data combination | ESS | $\lambda_{\rm int}$ | $\Delta t_{1b,1a}$ (d, frac $\sigma$) | $\Delta t_{1d,1a}$ (frac $\sigma$) | $H_{0,\rm now}$ (flat `[30,130]`) | $H_{0,\rm fut}$ ($1d,1a$, 1% dt) |
|---|---|---|---|---|---|---|
| Prior only | $4039.0$ | $0.977^{+0.251}_{-0.081}$ | $-36.1 \pm 12.8$ ($35.4\%$) | $11.4\%$ | $73.6^{+24.8}_{-22.4}$ | $69.4^{+12.7}_{-4.7}$ |
| + BCG | $2585.8$ | $0.946^{+0.056}_{-0.057}$ | $-34.3 \pm 12.3$ ($35.8\%$) | $6.6\%$ | $70.3^{+24.3}_{-21.2}$ | $67.2^{+3.1}_{-3.2}$ |
| + BCG + 13 members* | $819.3$ | $0.985^{+0.030}_{-0.029}$ | $-35.7 \pm 12.0$ ($33.7\%$) | $2.4\%$ | $72.2^{+24.1}_{-21.7}$ | $69.0^{+1.8}_{-1.7}$ |
| + SNfull | $2151.6$ | $1.020^{+0.217}_{-0.098}$ | $-39.2 \pm 11.7$ ($30.0\%$) | $10.9\%$ | $76.7^{+22.8}_{-20.7}$ | $77.8^{+4.9}_{-11.7}$ |
| + SNfull + BCG | $1246.0$ | $0.957^{+0.059}_{-0.055}$ | $-38.0 \pm 11.4$ ($30.1\%$) | $6.9\%$ | $75.1^{+22.5}_{-20.0}$ | $67.8^{+3.5}_{-2.9}$ |
| + SNfull + BCG + mem* | $421.0$ | $0.987^{+0.029}_{-0.028}$ | $-39.0 \pm 11.2$ ($28.6\%$) | $2.4\%$ | $76.6^{+22.4}_{-19.6}$ | $69.0^{+1.9}_{-1.7}$ |
| + SNphot + BCG | $94.2$ | $0.967^{+0.056}_{-0.039}$ | $-41.6 \pm 9.8$ ($23.6\%$) | $7.3\%$ | $78.3^{+20.0}_{-18.4}$ | $68.3^{+4.4}_{-2.7}$ |
| + SNphot + BCG + mem*† | $33.5$ | $0.987^{+0.034}_{-0.028}$ | $-41.6 \pm 9.9$ ($23.8\%$) | $2.3\%$ | $78.7^{+20.5}_{-18.3}$ | $69.2^{+1.8}_{-1.7}$ |

*`*` Global-MST scaling + 3D-localization + SIS upper-bound caveats (Sec. 2.3). `†` Low ESS $<50$; indicative only.*

**Prior/cutoff sensitivity of $H_{0,\rm now}$ (`SNfull+BCG`, $\sigma_{\Delta\kappa} = 0.05$):**
- `macro_mult` ($60$k): flat `[30,130]` gives $93.4^{+24.0}_{-31.4}$ (mean $90.4$, std $25.0$); flat `[20,200]` gives $114.4^{+45.6}_{-42.0}$ (mean $115.6$, std $40.1$); log-flat `[30,130]` ($P_0 \propto 1/H_0$) gives $82.8^{+28.9}_{-33.3}$ (mean $81.6$, std $26.9$).
- `no_mult` ($60$k): flat `[30,130]` gives $92.7^{+24.9}_{-31.1}$ (mean $90.0$, std $25.2$); flat `[20,200]` gives $110.4^{+46.2}_{-41.7}$ (mean $111.7$, std $40.5$); log-flat `[30,130]` gives $81.1^{+30.9}_{-31.8}$ (mean $81.0$, std $27.0$). (At $20$k `no_mult`: $90.3^{+26.0}_{-31.7}$, $106.2^{+45.7}_{-41.5}$, and $78.8^{+31.1}_{-30.8}$.)

**Uniform $\lambda_{\rm int}$ prior-range check** ($\mathcal{U}(0.65, 1.35)$ vs. $\mathcal{U}(0.50, 1.50)$, `map_H1`, Limber LOS): across $\sigma_{\Delta\kappa} = 0.00$ ($4$k), $0.02$ ($10$k), and $0.05$ ($10$k, both `no_mult` and `macro_mult`), widening the uniform prior to $[0.50, 1.50]$ admits **zero samples outside $[0.671, 1.277]$**:
- $\sigma_{\Delta\kappa}=0.00$ (`no_mult`): admitted $\lambda_{\rm int} \in [0.734, 1.277]$ on $[0.65, 1.35]$ vs. $[0.706, 1.276]$ on $[0.50, 1.50]$ (`SNfull+BCG` $\lambda_{\rm int} = 1.021 \pm 0.090$ vs. $1.019 \pm 0.092$; `1b-1a` $6.7\%$ vs. $6.8\%$).
- $\sigma_{\Delta\kappa}=0.02$ (`no_mult`): $[0.689, 1.277]$ vs. $[0.683, 1.277]$ ($\lambda_{\rm int} = 1.015 \pm 0.096$ vs. $1.013 \pm 0.097$; `1b-1a` $31.2\%$ vs. $30.9\%$).
- $\sigma_{\Delta\kappa}=0.05$ (`no_mult`): $[0.690, 1.277]$ vs. $[0.671, 1.277]$ ($\lambda_{\rm int} = 1.022 \pm 0.101$ vs. $1.030 \pm 0.108$; `1b-1a` $54.0\%$ vs. $52.6\%$).
- $\sigma_{\Delta\kappa}=0.05$ (`macro_mult`): $[0.754, 1.275]$ vs. $[0.778, 1.276]$ ($\lambda_{\rm int} = 0.960 \pm 0.109$ vs. $0.963 \pm 0.112$).
Thus physical positivity and image-type bounds strictly enclose the admissible region well inside $[0.65, 1.35]$.

**Table 5.3d — Modeling & Prior-Metric Sensitivity Comparison** (`SNfull + BCG` unless noted; multiplicity cut explicitly stated on every row):

| Variant ($N_{\rm MC}$) | Mult. cut | $f_{\rm adm}$ | ESS | $\lambda_{\rm int}$ | Prior-only $\Delta t_{1b}$ | `SNfull+BCG` $\Delta t_{1b}$ | $\Delta t_{1d}$ | $H_{0,\rm now}$ | $H_{0,\rm fut}$ ($1d,1a$) | `SNphot+BCG` $H_{0,\rm fut}$ (ESS) |
|---|---|---|---|---|---|---|---|---|---|---|
| `param_no_MSD` (2k) | `none` | $1.000$ | $1705.2$ | $1.000$ | $0.0\%$ | $0.0\%$ | $0.0\%$ | $63.9^{+7.0}_{-5.4}$ | $69.9^{+0.7}_{-0.7}$ | $69.9^{+0.7}_{-0.7}$ ($1705.2$) |
| `comp_only_no_LOS`‡ (4k) | `none` | $0.569$ | $1421.2$ | $1.020\pm 0.087$ | $8.0\%$ | $6.4\%$ | $6.4\%$ | $65.3^{+8.4}_{-6.9}$ | $71.2^{+5.2}_{-4.8}$ | $77.0^{+2.1}_{-1.9}$ ($415.5$) |
| `comp_only_no_ShaDes` (4k) | `none` | $0.545$ | $1326.9$ | $1.023\pm 0.091$ | $8.7\%$ | $6.8\%$ | $6.5\%$ | $65.5^{+8.5}_{-7.0}$ | $71.4^{+5.3}_{-4.6}$ | $76.9^{+2.4}_{-2.3}$ ($211.3$) |
| `comp_only_macro_m` (4k) | `macro` | $0.227$ | $592.8$ | $0.958\pm 0.083$ | $10.8\%$ | $6.4\%$ | $6.3\%$ | $62.5^{+8.3}_{-6.2}$ | $67.8^{+2.8}_{-2.7}$ | $80.9^{+1.6}_{-1.4}$ ($73.5$) |
| `dk0.02_mapH1` (6k) | `none` | $0.490$ | $938.1$ | $1.023\pm 0.101$ | $37.6\%$ | $32.2\%$ | $7.4\%$ | $77.0^{+22.4}_{-21.2}$ | $71.4^{+5.5}_{-5.5}$ | $72.7^{+4.5}_{-5.6}$ ($78.6$) |
| `dk0.02_strict_mult` (6k) | `strict` | $0.023$ | $51.3$ | $1.008\pm 0.035$ | $39.7\%$ | $28.7\%$ | $2.5\%$ | $78.5^{+19.0}_{-20.6}$ | $70.2^{+1.8}_{-1.7}$ | $70.8^{+3.1}_{-2.1}$ ($6.0$†) |
| `dk0.03_mapH1` (6k) | `none` | $0.366$ | $555.0$ | $1.028\pm 0.103$ | $48.3\%$ | $41.7\%$ | $7.8\%$ | $85.4^{+25.2}_{-26.3}$ | $71.7^{+5.4}_{-5.9}$ | $72.5^{+5.2}_{-6.2}$ ($40.9$†) |
| `dk0.03_macro_mult` (6k) | `macro` | $0.073$ | $105.5$ | $0.954\pm 0.103$ | $39.8\%$ | $33.3\%$ | $8.2\%$ | $88.1^{+22.5}_{-27.1}$ | $68.1^{+7.5}_{-3.7}$ | $67.3^{+3.6}_{-4.0}$ ($11.6$†) |
| `dk0.08_mapH1`† (8k) | `none` | $0.031$ | $45.1$ | $1.026\pm 0.099$ | $60.3\%$ | $53.6\%$ | $10.3\%$ | $88.2^{+28.7}_{-25.9}$ | $71.4^{+7.1}_{-8.6}$ | $66.9^{+11.6}_{-7.1}$ ($3.0$†) |
| `dk0.05_mapL2` (6k) | `none` | $0.108$ | $120.6$ | $1.024\pm 0.120$ | $56.5\%$ | $53.4\%$ | $10.5\%$ | $90.8^{+24.4}_{-27.1}$ | $73.8^{+7.0}_{-9.0}$ | $78.4^{+1.9}_{-15.3}$ ($5.5$†) |
| `dk0.05_basisL2` (6k) | `none` | $0.218$ | $271.1$ | $1.046\pm 0.088$ | $53.5\%$ | $39.1\%$ | $5.7\%$ | $85.5^{+26.1}_{-27.0}$ | $71.6^{+3.8}_{-4.3}$ | $71.2^{+3.4}_{-3.0}$ ($22.5$†) |
| `dk0.05_LTM` (6k) | `none` | $0.239$ | $305.7$ | $1.059\pm 0.093$ | $48.7\%$ | $36.0\%$ | $7.0\%$ | $85.0^{+26.6}_{-25.8}$ | $71.6^{+5.2}_{-5.1}$ | $71.8^{+4.6}_{-5.3}$ ($16.8$†) |
| `dk0.05_LOSx3` (6k) | `none` | $0.131$ | $163.4$ | $1.008\pm 0.117$ | $55.3\%$ | $53.0\%$ | $8.9\%$ | $91.8^{+25.4}_{-29.2}$ | $70.7^{+6.3}_{-7.3}$ | $69.3^{+5.5}_{-6.6}$ ($10.2$†) |
| `dk0.05_rc25` (6k) | `none` | $0.162$ | $179.8$ | $1.020\pm 0.111$ | $57.6\%$ | $52.7\%$ | $8.9\%$ | $91.0^{+25.4}_{-30.2}$ | $71.2^{+6.4}_{-7.4}$ | $71.3^{+5.3}_{-4.2}$ ($14.6$†) |
| `dk0.05_rc60` (6k) | `none` | $0.162$ | $186.0$ | $1.030\pm 0.112$ | $56.8\%$ | $52.9\%$ | $8.9\%$ | $91.2^{+25.3}_{-30.3}$ | $71.6^{+6.3}_{-7.4}$ | $71.5^{+3.4}_{-4.1}$ ($12.8$†) |
| `dk0.05_noSNoff` (6k) | `none` | $0.113$ | $129.0$ | $0.954\pm 0.105$ | $59.5\%$ | $48.8\%$ | $5.6\%$ | $95.6^{+23.6}_{-34.5}$ | $68.9^{+4.3}_{-3.3}$ | $68.9^{+4.2}_{-2.2}$ ($12.1$†) |
| `dk0.05_const_off_m`† (2k) | `macro` | $0.015$ | $7.8$ | $0.869\pm 0.070$ | $66.6\%$ | $82.6\%$ | $4.9\%$ | $68.6^{+17.0}_{-11.5}$ | $66.4^{+3.9}_{-3.0}$ | $70.6^{+0.7}_{-0.7}$ ($1.0$†) |
| `dk0.05_ShaDes_plus` (10k) | `none` | $0.041$ | $79.0$ | $1.023\pm 0.093$ | $61.0\%$ | $58.2\%$ | $9.1\%$ | $96.1^{+23.8}_{-23.6}$ | $71.5^{+6.8}_{-6.2}$ | $67.8^{+6.3}_{-1.0}$ ($4.7$†) |

*(‡`comp_only_no_LOS` includes the compensating perturbation $\mathcal{P}_{\rm comp}$ with LOS off and $\sigma_{\Delta\kappa} = 0$, unlike a pure uncompensated $m=0$ sheet which gives `max_dalpha = 0.3659"` at $\lambda_{\rm int} = 0.90$. `†` Low ESS $<50$, indicative only.)*

**Table 5.3e — Five-Metric Sensitivity Comparison WITH `macro_mult` and `macro_host` Enforced** ($\sigma_{\Delta\kappa}=0.02$, $N_{\rm MC}=6000$, seed `3000`, including the 2D UV-convergent `map_H2` metric):

| Metric | Cut | $f_{\rm adm}$ | ESS | $\lambda_{\rm int}$ | Prior-only $\Delta t_{1b}$ (d, %) | `SNfull+BCG` $\Delta t_{1b}$ (d, %) | $\Delta t_{1d}$ | $H_{0,\rm fut}$ ($1d,1a$) |
|---|---|---|---|---|---|---|---|---|
| `map_H2` | `macro_mult` | $11.95\%$ | $251.5$ | $0.963\pm 0.081$ | $10.29$ ($28.0\%$) | $8.75$ ($22.7\%$) | $4.8\%$ | $68.7^{+3.2}_{-2.3}$ |
| `map_H2` | `macro_host` | $29.92\%$ | $607.4$ | $1.036\pm 0.087$ | $10.34$ ($28.1\%$) | $9.04$ ($23.4\%$) | $4.9\%$ | $71.4^{+3.8}_{-3.6}$ |
| `map_H1` | `macro_mult` | $13.75\%$ | $265.4$ | $0.955\pm 0.092$ | $12.92$ ($34.9\%$) | $12.03$ ($30.4\%$) | $7.2\%$ | $67.8^{+4.0}_{-3.0}$ |
| `map_H1` | `macro_host` | $29.20\%$ | $577.7$ | $1.032\pm 0.095$ | $12.82$ ($33.7\%$) | $11.93$ ($30.1\%$) | $7.1\%$ | $71.8^{+5.6}_{-5.2}$ |
| `map_L2` | `macro_mult` | $11.58\%$ | $197.8$ | $0.954\pm 0.086$ | $13.57$ ($35.4\%$) | $12.36$ ($32.3\%$) | $8.3\%$ | $67.3^{+3.1}_{-3.3}$ |
| `map_L2` | `macro_host` | $27.40\%$ | $512.8$ | $1.043\pm 0.096$ | $13.96$ ($34.7\%$) | $12.90$ ($33.0\%$) | $8.5\%$ | $73.3^{+6.8}_{-6.7}$ |
| `basis_l2` | `macro_mult` | $10.25\%$ | $204.0$ | $0.976\pm 0.080$ | $9.49$ ($26.9\%$) | $7.69$ ($19.8\%$) | $3.6\%$ | $69.6^{+2.8}_{-2.2}$ |
| `basis_l2` | `macro_host` | $31.63\%$ | $647.6$ | $1.052\pm 0.081$ | $9.25$ ($26.0\%$) | $7.72$ ($20.5\%$) | $3.6\%$ | $71.3^{+2.7}_{-2.8}$ |
| `LTM` | `macro_mult` | $8.93\%$ | $154.3$ | $0.989\pm 0.101$ | $9.27$ ($23.9\%$) | $7.09$ ($18.2\%$) | $5.3\%$ | $69.7^{+5.4}_{-2.7}$ |
| `LTM` | `macro_host` | $33.28\%$ | $712.2$ | $1.083\pm 0.079$ | $9.02$ ($24.0\%$) | $7.49$ ($19.4\%$) | $4.2\%$ | $72.3^{+3.2}_{-3.1}$ |

*(Across all five prior metrics with `macro_mult` enforced at $\sigma_{\Delta\kappa}=0.02$, `SNfull+BCG` $\sigma(\Delta t_{1b,1a})/|\Delta t_{1b,1a}|$ spans $18.2\%\text{--}32.3\%$ [$\Delta t_{1d,1a}$: $3.6\%\text{--}8.3\%$], reinforcing why ShaDes spreads must be interpreted as prior-sensitivity benchmarks; likewise, the downward $\lambda_{\rm int}$ shift under `macro_mult` vs. `macro_host` occurs uniformly across every metric.)*

### 5.4 PLCK G165.7+67.0 (SN H0pe): Illustrative Independent-Marginal Demonstration

**Scope caveat (not a measured shift in $H_0$):** Published Pascale et al. (2025, `arXiv:2403.18902`, Table 2 & Appendix D) posteriors — `TD_only` $71.8^{+9.2}_{-8.1}$, `phot_only` $76.7^{+15.5}_{-6.7}$, and `phot_spec` $75.7^{+8.1}_{-5.5}\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$ (Model 5 weight $\sim 0.65$) — are computed using 5D multivariate Gaussian Mixture Models fitted to unpublished joint $(\Delta t_{ab}, \Delta t_{cb}, \mu_a, \mu_b, \mu_c)$ MCMC samples. Because Table 1 provides only 1D marginalized medians and 68% intervals, our independent split-normal approximation drops internal $(\Delta t, \mu)$ correlations and yields a $\sigma_\lambda = 0$ `phot_spec` baseline of $73.9^{+6.8}_{-5.4}$ (Model 5 weight $0.87$) and `phot_only` $74.5^{+8.9}_{-6.1}$ (Model 5 weight $0.77$). Since this $\sim 1.8\text{--}2.2\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$ baseline mismatch is comparable to the $\sigma_\lambda = 0 \to 0.10$ median movement, **the table below is presented strictly as an illustrative demonstration of how continuous per-model $\lambda_l$ reweighting de-concentrates single-model weights ($N_{\rm eff}$), widens the posterior half-width, and pulls $\lambda > 1$, NOT as a measured shift in SN H0pe $H_0$:**

| Mode | $\sigma_\lambda$ | Illustrative $H_0$ ($\mathrm{km\,s^{-1}\,Mpc^{-1}}$) | Half-width | $\lambda$ | $N_{\rm eff}$ | Model weights $[1,2,3,4,5,6,7]$ |
|---|---|---|---|---|---|---|
| `TD_only` | $0.00$ | $71.8^{+8.6}_{-7.3}$ | $7.94$ | $1.000$ | $4.71$ | $[0.25,0.16,0.13,0.13,0.30,0.00,0.03]$ |
| `TD_only` | $0.10$ | $72.4^{+12.2}_{-10.4}$ | $11.32$ | $1.010\pm 0.099$ | $4.70$ | $[0.25,0.16,0.13,0.13,0.30,0.00,0.03]$ |
| `TD_only` | flat $[0.5,1.5]$ | $79.1^{+22.0}_{-26.0}$ | $23.97$ | $1.080\pm 0.277$ | $4.63$ | $[0.25,0.16,0.13,0.12,0.31,0.00,0.03]$ |
| `phot_only` | $0.00$ | $74.5^{+8.9}_{-6.1}$ | $7.50$ | $1.000$ | $1.59$ | $[0.01,0.00,0.00,0.19,0.77,0.00,0.03]$ |
| `phot_only` | $0.10$ | $80.2^{+12.2}_{-9.0}$ | $10.60$ | $1.087\pm 0.069$ | $2.60$ | $[0.15,0.00,0.03,0.21,0.56,0.00,0.05]$ |
| `phot_only` | flat $[0.5,1.5]$ | $88.9^{+12.9}_{-11.7}$ | $12.30$ | $1.240\pm 0.134$ | $4.64$ | $[0.31,0.12,0.16,0.12,0.25,0.00,0.04]$ |
| `phot_spec` | $0.00$ | $73.9^{+6.8}_{-5.4}$ | $6.10$ | $1.000$ | $1.32$ | $[0.02,0.00,0.00,0.10,0.87,0.00,0.01]$ |
| `phot_spec` | $0.10$ | $76.0^{+8.7}_{-6.9}$ | $7.83$ | $1.040\pm 0.064$ | $2.01$ | $[0.19,0.00,0.02,0.10,0.67,0.00,0.02]$ |
| `phot_spec` | $0.20$ | $77.7^{+10.0}_{-7.8}$ | $8.88$ | $1.078\pm 0.096$ | $2.64$ | $[0.28,0.03,0.04,0.09,0.54,0.00,0.02]$ |
| `phot_spec` | flat $[0.5,1.5]$ | $79.9^{+11.5}_{-8.8}$ | $10.15$ | $1.127\pm 0.134$ | $3.36$ | $[0.31,0.12,0.06,0.07,0.42,0.00,0.02]$ |

**Correlation diagnostic at $\sigma_\lambda = 0$ (`phot_spec`, `diagnose_correlation_effect`):** Using symmetric Gaussian marginals from Table 1, introducing positive internal lens-model $(\Delta t, \mu)$ correlation $\rho_{\rm mod}$ (the expected MST-like direction since $\Delta t < 0$ scales with $-\lambda$ and $\mu$ with $\lambda^{-2}$) moves the $\sigma_\lambda=0$ baseline from $73.92^{+8.36}_{-5.99}$ (Model 5 weight $0.771$, $N_{\rm eff}=1.59$) at $\rho_{\rm mod}=0$ to $75.02^{+10.64}_{-6.71}$ ($w_5=0.721$, $N_{\rm eff}=1.76$) at $\rho_{\rm mod}=0.5$ and $75.50^{+10.53}_{-7.02}$ ($w_5=0.698$, $N_{\rm eff}=1.85$) at $\rho_{\rm mod}=0.8$ (with $\rho_{\rm obs,\mu}=0.5$: $74.59$ [$w_5=0.754$] at $\rho_{\rm mod}=0.5$ and $75.04$ [$w_5=0.730$] at $\rho_{\rm mod}=0.8$). This corroborates that omitted internal model correlations drive the Table 1 baseline mismatch; a calibrated SN H0pe continuous-$\lambda_l$ inference therefore requires the collaboration's joint $(\Delta t, \mu)$ MCMC/GMM samples (listed in *Still Open*).

**MST-invariant diagnostic (`mst_invariant_summary`):** The product $I_{ij} \equiv |\Delta t_{ij}|\sqrt{\mu_c}$ is strictly invariant under $\lambda_l$ ($\Delta t \to \lambda_l\Delta t$, $\mu \to \lambda_l^{-2}\mu$). Comparing Table 1 against `OBS_PHOT` ($I_{ab}=295.7$, $I_{cb}=122.5$) explains why continuous $\lambda_l$ selectively de-concentrates weight: every model favors $\lambda_l > 1$ in `phot_spec`, and Model 1 (GLAFIC: $I_{ab}=321.1$, $I_{cb}=154.8$) is close to Model 5 ($I_{ab}=290.1$, $I_{cb}=137.9$) in MST-invariant space — differing primarily by $\lambda_1 = 1.114 \pm 0.053$ ($\sigma_\lambda=0.10$, weight $0.02 \to 0.19$) or $1.168 \pm 0.073$ (flat, weight $0.31$; vs. Model 5 $\lambda_5 = 1.025 \pm 0.057$, weight $0.42$). By contrast, Models 6 (WSLAP+: $I_{ab}=1578.6$, $I_{cb}=1979.4$) and 7 (Zitrin-LTM: $I_{ab}=286.1$, $I_{cb}=82.0$) remain non-MST-equivalent and keep weight $0.00$ and $0.02$ even under flat $\lambda_l \in [0.5, 1.5]$.

---

## 6. Convergence Tables (Including Basis-Width Resolution & Multiplicity-Cut Convergence)

**Table 6.1 — Basis spacing $s/s_{\rm crit}$ and basis family** (`map_H1`, $\sigma_{\Delta\kappa}=0.05$, `grid_n=81`, `no_mult`, $N_{\rm MC}=6000$; relied upon `plummer s/s_crit = 0.50`):

At fixed `core_factor = 1.5`, the Plummer convergence $\kappa(r) \propto (r^2 + \theta_s^2)^{-2}$ has $\mathrm{FWHM} = 2\sqrt{\sqrt{2}-1}\,\theta_s = 1.287\,\theta_s$, whereas the Gaussian convergence $\kappa(r) = \exp(-r^2/(2\theta_s^2))$ has $\mathrm{FWHM} = 2\sqrt{2\ln 2}\,\theta_s = 2.355\,\theta_s$ — **$1.83\times$ wider**. Matching the Gaussian FWHM to Plummer (`core_factor = 0.820`) eliminates the `13.8 d` vs. `26.6 d` discrepancy immediately at $s/s_{\rm crit} = 0.50$, and refining the unmatched Gaussian (`core_factor = 1.5`) down to $s/s_{\rm crit} = 0.25$ converges directly toward Plummer:

| Basis (`core_factor`) | $s/s_{\rm crit}$ | $N_c$ | $n_{\rm free}$ | $\mathrm{rms}\,\Delta\kappa_{\rm comp}(0.90)$ | $f_{\rm adm}$ | ESS | Prior $\sigma(\Delta t_{1b})$ (d, %) | `SNfull+BCG` $\sigma(\Delta t_{1b})$ (d, %) | $\sigma(\Delta t_{1d})/\lvert\Delta t_{1d}\rvert$ |
|---|---|---|---|---|---|---|---|---|---|
| Plummer (`1.500`) | $0.65$ | $109$ | $63$ | $0.03001$ | $0.204$ | $249.8$ | $22.44$ ($53.0\%$) | $18.93$ ($42.9\%$) | $5.70\%$ |
| Plummer (`1.500`) | **$0.50$** | $180$ | $134$ | $0.02066$ | $0.154$ | $215.5$ | $26.39$ ($58.2\%$) | $23.48$ ($51.1\%$) | $8.03\%$ |
| Plummer (`1.500`) | $0.38$ | $323$ | $277$ | $0.01776$ | $0.102$ | $87.8$ | $29.13$ ($62.2\%$) | $26.95$ ($54.7\%$) | $7.55\%$ |
| Plummer (`1.500`) | $0.30$ | $514$ | $468$ | $0.01641$ | $0.059$ | $68.2$ | $29.44$ ($59.9\%$) | $25.78$ ($50.6\%$) | $8.56\%$ |
| Plummer (`1.500`) | $0.25$ | $736$ | $690$ | $0.01568$ | $0.037$ | $46.0$ | $29.95$ ($60.5\%$) | $30.89$ ($61.1\%$) | $9.90\%$ |
| Gaussian (`0.820`, FWHM-matched) | $0.50$ | $180$ | $134$ | $0.02033$ | $0.157$ | $184.6$ | $26.89$ ($58.5\%$) | $25.22$ ($51.7\%$) | $8.17\%$ |
| Gaussian (`0.820`, FWHM-matched) | $0.38$ | $323$ | $277$ | $0.01737$ | $0.100$ | $111.5$ | $27.47$ ($57.6\%$) | $25.42$ ($60.2\%$) | $8.27\%$ |
| Gaussian (`0.820`, FWHM-matched) | $0.30$ | $514$ | $468$ | $0.01617$ | $0.052$ | $55.2$ | $28.75$ ($59.8\%$) | $23.18$ ($43.1\%$) | $8.99\%$ |
| Gaussian (`1.500`, unmatched) | $0.50$ | $180$ | $134$ | $0.02597$ | $0.356$ | $536.3$ | $17.66$ ($47.2\%$) | $14.06$ ($35.6\%$) | $6.72\%$ |
| Gaussian (`1.500`, unmatched) | $0.38$ | $323$ | $277$ | $0.01970$ | $0.247$ | $298.6$ | $22.20$ ($52.3\%$) | $20.91$ ($47.0\%$) | $8.49\%$ |
| Gaussian (`1.500`, unmatched) | $0.30$ | $514$ | $468$ | $0.01721$ | $0.120$ | $137.3$ | $24.68$ ($54.8\%$) | $22.71$ ($44.1\%$) | $8.83\%$ |
| Gaussian (`1.500`, unmatched) | $0.25$ | $736$ | $690$ | $0.01623$ | $0.080$ | $90.6$ | $26.75$ ($56.7\%$) | $22.99$ ($47.3\%$) | $8.88\%$ |

**Table 6.1b — 2D UV-convergent $H^2$ (biharmonic / Matérn-1) metric convergence** (`map_H2`, $\sigma_{\Delta\kappa}=0.05$, `no_mult`, $N_{\rm MC}=6000$):

In 2D, the $H^1$ norm has logarithmically UV-divergent pointwise/shear variance as $s/s_{\rm crit} \to 0$, causing $f_{\rm adm}$ in Table 6.1 to fall steadily ($0.154 \to 0.037$). By contrast, $H^2(\Omega) \hookrightarrow C^0(\Omega)$ is UV-convergent in 2D: `map_H2` retains $3\times$ higher $f_{\rm adm}$ at $s/s_{\rm crit}=0.25$ ($0.108$ vs. $0.037$, ESS $118.6$ vs. $46.0$), keeps prior $\sigma(\Delta t_{1b,1a})$ stable at $22.5\text{--}25.8$ d across $s/s_{\rm crit}=0.50\text{--}0.25$, and converges smoothly between Plummer and Gaussian:

| Basis (`core_factor`) | $s/s_{\rm crit}$ | $N_c$ | $\mathrm{rms}\,\Delta\kappa_{\rm comp}(0.90)$ | $f_{\rm adm}$ | ESS | Prior $\sigma(\Delta t_{1b})$ (d, %) | `SNfull+BCG` $\sigma(\Delta t_{1b})$ (d, %) | $\sigma(\Delta t_{1d})/\lvert\Delta t_{1d}\rvert$ |
|---|---|---|---|---|---|---|---|---|
| Plummer (`1.500`) | $0.50$ | $180$ | $0.02708$ | $0.204$ | $265.3$ | $22.47$ ($58.5\%$) | $20.30$ ($44.6\%$) | $6.56\%$ |
| Plummer (`1.500`) | $0.38$ | $323$ | $0.02391$ | $0.179$ | $194.0$ | $24.82$ ($61.2\%$) | $23.30$ ($53.3\%$) | $7.54\%$ |
| Plummer (`1.500`) | $0.30$ | $514$ | $0.02219$ | $0.132$ | $149.6$ | $24.27$ ($54.3\%$) | $22.61$ ($44.4\%$) | $7.34\%$ |
| Plummer (`1.500`) | $0.25$ | $736$ | $0.02125$ | $0.108$ | $118.6$ | $25.80$ ($59.2\%$) | $25.57$ ($49.3\%$) | $7.87\%$ |
| Gaussian (`1.500`, unmatched) | $0.50$ | $180$ | $0.03959$ | $0.374$ | $687.7$ | $13.23$ ($37.2\%$) | $10.55$ ($27.2\%$) | $4.77\%$ |
| Gaussian (`1.500`, unmatched) | $0.38$ | $323$ | $0.03132$ | $0.330$ | $441.8$ | $17.97$ ($49.5\%$) | $15.92$ ($42.3\%$) | $6.25\%$ |
| Gaussian (`1.500`, unmatched) | $0.30$ | $514$ | $0.02656$ | $0.250$ | $324.0$ | $20.11$ ($51.0\%$) | $18.34$ ($43.2\%$) | $6.66\%$ |
| Gaussian (`1.500`, unmatched) | $0.25$ | $736$ | $0.02470$ | $0.199$ | $233.8$ | $22.21$ ($54.2\%$) | $20.37$ ($45.2\%$) | $7.66\%$ |

**Table 6.2 — Basis cross-check WITH `macro_mult` enforced** (`map_H1`, $\sigma_{\Delta\kappa}=0.02$, $N_{\rm MC}=4000$, seed `4100`):

| Basis (`core_factor`) | $s/s_{\rm crit}$ | $f_{\rm adm}$ | ESS | $\lambda_{\rm int}$ | Prior $\sigma(\Delta t_{1b})$ (d, %) | `SNfull+BCG` $\sigma(\Delta t_{1b})$ (d, %) | $\sigma(\Delta t_{1d})/\lvert\Delta t_{1d}\rvert$ |
|---|---|---|---|---|---|---|---|
| Plummer (`1.500`) | $0.50$ | $13.85\%$ | $160.5$ | $0.965$ | $13.20$ ($36.6\%$) | $10.95$ ($28.1\%$) | $7.33\%$ |
| Plummer (`1.500`) | $0.38$ | $11.33\%$ | $110.3$ | $0.959$ | $13.63$ ($35.7\%$) | $12.66$ ($33.1\%$) | $7.77\%$ |
| Gaussian (`0.820`, FWHM-matched) | $0.50$ | $12.37\%$ | $137.2$ | $0.963$ | $13.44$ ($35.9\%$) | $12.35$ ($32.3\%$) | $6.41\%$ |
| Gaussian (`0.820`, FWHM-matched) | $0.38$ | $10.65\%$ | $106.9$ | $0.961$ | $13.43$ ($36.5\%$) | $11.96$ ($34.4\%$) | $8.20\%$ |
| Gaussian (`1.500`, unmatched) | $0.50$ | $15.42\%$ | $272.6$ | $0.975$ | $8.76$ ($24.0\%$) | $6.91$ ($18.9\%$) | $5.95\%$ |
| Gaussian (`1.500`, unmatched) | $0.38$ | $17.10\%$ | $240.3$ | $0.960$ | $10.80$ ($29.1\%$) | $9.34$ ($24.7\%$) | $6.68\%$ |

*(With FWHM matched, prior-only $\sigma(\Delta t_{1b,1a})$ agrees to $\le 1.6\%$ [$13.20\text{--}13.63$ d] across Plummer and Gaussian at both spacings under `macro_mult`.)*

**Table 6.3 — Image-plane grid resolution** (relied upon `grid_n = 81`; verified up to `241`):

| `grid_n` | $\Delta\theta$ ($''$) | Baseline mult | $\mathrm{rms}\,\Delta\kappa_{\rm comp}(0.90)$ | $\min\kappa(0.90)$ | `null[0]` $f_+$ |
|---|---|---|---|---|---|
| $61$ | $1.133$ | `[5,5,5,5,7,7,3,3]` | $0.02051$ | $0.2952$ | $0.2921$ |
| **$81$** | $0.850$ | `[7,5,5,7,7,7,3,3]` | $0.02066$ | $0.2952$ | $0.2729$ |
| $121$ | $0.567$ | `[7,5,5,7,7,7,3,3]` | $0.02079$ | $0.2952$ | $0.3115$ |
| $161$ | $0.425$ | `[7,5,5,7,7,7,3,3]` | $0.02085$ | $0.2952$ | $0.2198$ |
| $201$ | $0.340$ | `[7,5,6,7,7,7,3,3]` | $0.02088$ | $0.2952$ | $0.2071$ |
| $241$ | $0.283$ | `[7,5,6,7,7,7,3,3]` | $0.02090$ | $0.2952$ | $0.3250$ |

*(Note: `comp90_rms_dk` varies by only $0.19\%$ and `min_k` is identical to 4 digits across `81 -> 241`; `null[0]` $f_+$ fluctuates non-monotonically in `0.207–0.325` as discrete grid vertices sample narrow negative extrema of a single high-frequency mode; `3_Host` hits count 6 on one cell at `201` and `241` near a critical curve.)*

**Multiplicity-cut grid stability (`grid_n = 81` vs. `121`, $\sigma_{\Delta\kappa}=0.02$, $N_{\rm MC}=4000$, seed `9000`) & Newton root audit:** Refining the multiplicity grid from `grid_n = 81` ($\Delta\theta = 0.850''$) to `121` ($\Delta\theta = 0.567''$) keeps `macro_host` virtually unchanged ($f_{\rm adm} = 29.05\% \to 31.37\%$, ESS $= 367.5 \to 395.5$, $\lambda_{\rm int} = 1.029 \to 1.042$, `SNfull+BCG` $\Delta t_{1b,1a} = 30.2\% \to 30.1\%$, $\Delta t_{1d,1a} = 6.6\% \to 6.4\%$), while `macro_mult` resolves the JF2 micro-caustic on `3_Host` even more sharply ($f_{\rm adm} = 12.25\% \to 8.88\%$, ESS $= 150.1 \to 124.7$, $\lambda_{\rm int} = 0.955 \to 0.956$, `SNfull+BCG` $\Delta t_{1b,1a} = 31.1\% \to 29.8\%$, $\Delta t_{1d,1a} = 7.0\% \to 5.2\%$). Continuous-space Newton root polishing on `3_Host` along $\mathcal{P}_{\rm comp}(\lambda_{\rm int})$ confirms `grid161` count `7` across $\lambda_{\rm int} \in \{1.05, 1.10, 1.15, 1.20\}$ (and `5` at `1.00, 1.25`), locating the extra saddle root at `(-4.935, 6.322)` ($0.644''$ from JF2) at $\lambda_{\rm int}=1.05$ and `(-4.656, 5.904)` ($1.134''$ from JF2) at $\lambda_{\rm int}=1.10$.

**Table 6.4 — MC sample count convergence (`dk=0.05`, `map_H1`, `SNfull+BCG`, both `no_mult` and `macro_mult`):**

| Cut | $N_{\rm MC}$ (seed) | $f_{\rm adm}$ ($N_{\rm adm}$) | ESS | $\lambda_{\rm int}$ | Prior $\Delta t_{1b}$ | `SNfull+BCG` $\Delta t_{1b}$ | $\Delta t_{1d}$ | $H_{0,\rm fut}$ ($1d,1a$) |
|---|---|---|---|---|---|---|---|---|
| `no_mult` | $500$ (5000) | — | $14.7$ | $1.036\pm 0.093$ | — | $68.5\%$ | — | $71.2 \pm 5.69$ |
| `no_mult` | $1000$ (5000) | — | $29.3$ | $1.003\pm 0.097$ | — | $35.2\%$ | — | $70.5 \pm 5.75$ |
| `no_mult` | $2000$ (5000) | — | $70.0$ | $1.025\pm 0.096$ | — | $54.5\%$ | — | $71.2 \pm 5.73$ |
| `no_mult` | $4000$ (5000) | — | $131.7$ | $1.015\pm 0.097$ | — | $54.2\%$ | — | $71.3 \pm 5.52$ |
| `no_mult` | $6000$ (5000) | — | $186.9$ | $1.013\pm 0.099$ | — | $49.4\%$ | — | $71.3 \pm 6.00$ |
| `no_mult` | $12000$ (5000) | — | $383.8$ | $1.009\pm 0.103$ | — | $48.6\%$ | — | $70.9 \pm 5.75$ |
| `macro_mult` | $5000$ (5100) | $2.08\%$ ($104$) | $20.1$ | $0.949\pm 0.115$ | $43.5\%$ | $44.6\%$ | $9.5\%$ | $67.3 \pm 6.73$ |
| `macro_mult` | $10000$ (5100) | $2.16\%$ ($216$) | $55.5$ | $0.967\pm 0.091$ | $45.1\%$ | $36.3\%$ | $7.8\%$ | $67.8 \pm 5.51$ |
| `macro_mult` | $20000$ (2026) | $2.12\%$ ($424$) | $95.4$ | $0.958\pm 0.100$ | $50.1\%$ | $50.1\%$ | $8.9\%$ | $67.9 \pm 6.32$ |
| `macro_mult` | $40000$ (5100) | $2.31\%$ ($924$) | $186.1$ | $0.961\pm 0.098$ | $48.9\%$ | $41.9\%$ | $8.5\%$ | $67.8 \pm 5.98$ |
| `macro_mult` | $60000$ (20260) | $2.29\%$ ($1372$) | $277.9$ | $0.965\pm 0.107$ | $49.1\%$ | $44.5\%$ | $9.0\%$ | $68.0 \pm 6.34$ |

**BCG Jeans radial/azimuthal grid** (`n_r=120, n_az=24` relied upon): `(60,12)` $329.34$, `(120,24)` $329.94$, `(240,36)` $330.12$, `(480,48)` $330.16\;\mathrm{km\,s^{-1}}$ ($0.07\%$ drift to $4\times$ resolution).

**Limber integration grid:** `(60,120)` $\to$ `(120,240)` $\to$ `(200,400)` yields $\sigma_\kappa^{\rm nl}(0, 1.949) = 0.021048, 0.021048, 0.021048$ (converged to 6 digits).

**SN H0pe grid & MC convergence:** `(n_h0=201, n_lam=121, n_mc=1000)` vs. `(251, 161, 2000)` agrees to $\le 0.19\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$ and $\le 0.0014$ in $\lambda$ for all three modes at both $\sigma_\lambda = 0.10$ and flat $[0.5, 1.5]$ (e.g., `phot_spec` flat: $79.89^{+11.53}_{-8.77}$ vs. $80.08^{+11.63}_{-8.85}$).

---

## 7. Scope, Assumptions, Weakest Step, and Still Open

- **Scope & assumptions:** Single-main-plane cluster model for MACS J0138 (FG/BG shifts quantified at $0.001''\text{--}0.024''$); point-image constraints only (extended giant-arc surface brightness modeling is NOT included — cf. Galan et al. 2026, `arXiv:2510.20561v2`, Sec. 3.2 & App. B); tidal LOS approximation neglecting $\mathcal{O}(\Gamma_c \Gamma_{\rm los}) \sim 10^{-3}$ shear products; flat $\Lambda$CDM with fixed $\Omega_m = 0.3$ (free $\Omega_m, w$ not sampled); uniform prior $\lambda_{\rm int} \sim \mathcal{U}(0.65, 1.35)$ (verified non-truncating against $[0.50, 1.50]$); uncalibrated Gaussian prior on $\ker[\mathsf{A}]$ (hence all ShaDes-included results are sensitivity results rather than a measured error budget); spherical Hernquist-tracer Jeans equation for the BCG with constant anisotropy $\beta_{\rm anis} \in [-0.3, 0.3]$; independent split-normal Table 1 approximation for SN H0pe (strictly illustrative, not a measured $H_0$ shift, because Pascale et al. 2025's 5D GMM/MCMC covariances are unpublished); 72 of 84 photometric members omitted from MACS J0138 (CDS Table 8 unavailable, compensated by refitting the 2 DM halos + 12 Granata spectroscopic members); `member_sigma2_shifts` optimistic upper-bound assumptions (Sec. 2.3).
- **Closest prior result:**
  1. Treu (2026, `arXiv:2610.19598`, Sec. IV.D, p. 19) poses the problem, noting discrete model comparisons/weighting do not completely explore the residual MST.
  2. Teodori (2026, `arXiv:2602.02802`, Secs. III–V, VIII) derives the approximate multi-plane MSD and applies it to a galaxy-scale double-source toy (J1721+8842), leaving realistic cluster implementation for future work.
  3. Meena et al. (2026, `arXiv:2610.15999`, Secs. II–VI) and Williams et al. (2026, `arXiv:2609.27147`) construct local ShaDes $\ker[\mathsf{A}]$ bounded by positivity, multiplicity, and parity, deferring Bayesian $H_0$ marginalization, LTM priors, and non-lensing data integration.
  4. Lombardi (2026, `arXiv:2612.02902`, Secs. 5, 8, 10–11) derives the MST-invariant contrast likelihood $\mathcal{L}^{\rm C}$ and tests it on mocks and RXJ2248 without residual-MSD+ShaDes marginalization with SN Ia magnification and kinematics.
  5. Pascale et al. (2025, `arXiv:2403.18902`), Grillo et al. (2024, `arXiv:2401.10980`), and Bazzanini et al. (2026, `arXiv:2606.25205v4`, Sec. 4.4) perform discrete 7-model SN Ia magnification weighting (SN H0pe), single constant-sheet marginalization (SN Refsdal), and 3-halo Bayesian model averaging (MACS J0138, noting it is not a complete exploration of lens-model systematics), respectively.
  - *What is new here:* The explicit GMST unification coupling $(\lambda_{\rm int}, r_c, \boldsymbol{\kappa}_{\rm los}, \mathcal{P}_{\rm comp}, \mathcal{P}_{\rm hom}, \mathcal{P}_{\perp})$ with Lombardi's $\mathcal{L}^{\rm C}$, Limber LOS covariance, linear Abel+Jeans BCG/member kinematics, and SN Ia magnification likelihood; the demonstration that smooth compensating perturbations (`rms Δκ ≈ 0.021` per `|Δλ| = 0.10`) eliminate multi-redshift residuals across 4 redshifts; the multiplicity-bounded sensitivity study on MACS J0138 (including quantifying how smooth $2\%$ ShaDes erode template-level `SNphot+BCG` breaking on `1d-1a` and diagnosing the `3_Host` JF2 micro-caustic effect); and an illustrative continuous-$\lambda_l$ reweighting demonstration on SN H0pe Table 1.
- **Weakest step:** The **uncalibrated Gaussian prior specification on the homogeneous ShaDe subspace** ($\sigma_{\Delta\kappa}$ and metric `map_H1` vs. `map_L2` vs. `LTM` vs. `basis_l2`): on MACS J0138 under `macro_mult`, `σ(Δt_{1b,1a})/|Δt_{1b,1a}|` ranges from $6.4\%$ (`comp_only`, $\sigma_{\Delta\kappa}=0$) to $30.1\%$ ($\sigma_{\Delta\kappa}=0.02$; prior-only $35.4\%$) and $44.5\%$ ($\sigma_{\Delta\kappa}=0.05$, $60$k; prior-only $49.1\%$), and `σ(Δt_{1d,1a})/|Δt_{1d,1a}|` varies across metrics (`5.7%` to `10.5%` without multiplicity cut). Empirically calibrating the cluster-scale $\mathcal{P}_{\rm hom}$ prior from cosmological hydrodynamical cluster simulations (to turn these sensitivity benchmarks into a measured error budget) is the dominant unresolved systematic. Secondarily, evaluating `1d` at its fixed baseline position (stationary to first order by Fermat's theorem), using an un-rescaled `basis_l2` ratio for `c_s` vs. `m` in the with-offset ShaDes benchmark, using an approximated 1D spherical Jeans model for the BCG, and lacking published joint 5D MCMC/GMM $(\Delta t, \mu)$ samples for SN H0pe limit precision.
- **Still open:** (1) Empirical calibration of the $\Delta\kappa$ prior covariance $\mathsf{M}$ and amplitude $\sigma_{\Delta\kappa}$ from hydrodynamical cluster simulations to upgrade sensitivity bands to a calibrated error budget; (2) full multi-lens-plane nonlinear ray-tracing with exact pixel-level extended-arc modeling (e.g., giant arcs of MRG-M0138, or Arc 2 of SN H0pe as in Galan et al. 2026, `arXiv:2510.20561v2`) to measure how strongly extended images suppress $\ker[\mathsf{A}]$ and $\mathcal{P}_{\rm comp}$; (3) joint free-cosmology ($\Omega_m, \Omega_{\rm DE}, w, H_0$) sampling; (4) applying GMST to full published image catalogs of MACS J1149.5+2223 (SN Refsdal, 89 images) and PLCK G165.7+67.0 (SN H0pe) with exact collaboration 5D MCMC/GMM $(\Delta t, \mu)$ posteriors and ray-traced non-Gaussian LOS $\kappa_{\rm ext}$ PDFs; (5) resolved 2D Jeans modeling of the BCG and cluster members out to $R \gtrsim 2.5''$ where DM dominates over stars; (6) reconciling the offset-vs.-mass scaling and micro-caustic multiplicity treatment in `shades_benchmark_with_offset` with Meena et al. (2026).

---

## 8. Reproduction Command & Files

Files in this directory:
- `data_macs0138.py` — Verified published data tables (MACS J0138.0$-$2155 & PLCK G165.7+67.0).
- `lensing_core.py` — Flat $\Lambda$CDM, exact PIEMD/dPIE/Plummer/Gaussian/cored-sheet profiles, $\mathcal{L}^{\rm C}/\mathcal{L}^{\rm G}$, nonlinear Limber covariance, Abel deprojection, Mamon & Łokas (2005) spherical Jeans, and MACS J0138 baseline fitter.
- `gmst_formalism.py` — Basis lattice, GMST operator (with `C_off = +1/w_hat_k` via `build_c_off`), exact compensating solver, null-space sampler, triangle-containment multiplicity checker, and fast linear BCG/member Jeans operators.
- `plck_g165_h0pe.py` — Illustrative independent-marginal continuous-$\lambda_l$ demonstration and $\sigma_\lambda=0$ correlation diagnostic for SN H0pe.
- `run_analysis.py` — Master 7-part pipeline writing `results_summary.json`.
- `results_summary.json` — Complete numeric output backing every table in this document.
- `requirements.txt` — Python package versions used (`numpy==2.2.6`, `scipy==1.15.3`).

Exact reproduction command (run inside the submission directory; 1 CPU core, $<3.5$ GB RAM, `947.7 s` [$\sim 15.8$ min] runtime):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 run_analysis.py
```
