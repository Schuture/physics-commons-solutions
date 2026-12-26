# PC-015572: Rigorous Bounds and Empirical Constraints on the DESI DR1+DR2 Combined E-Value for Dynamical Dark Energy

**Verdict:** `partial` (DESI DR2 LSS/mock catalogs and DR1+DR2 matched-mock BAO fits remain non-public as of 2026-12-26; see §1.1. Exact bounds, self-consistent Planck columns, Table IV sensitivity, PSD-feasible constraints, public `DESI1.5` phase-matched ShapeFit$\times$BAO constraints, and synthetic phase-matched mock BAO calibration are completed here; measuring DESI's true DR1–DR2 BAO cross-covariance and bounding true pipeline offsets at the $\sim 0.01\text{--}0.035\,\sigma_{\mathrm{DR2}}$ level require DESI's non-public DR2 catalogs and `iron`/`Kibo`/`Loa` pipelines.)

---

## 1. Executive Summary and Public Data Audit

### 1.1 Public Data Availability (checked 2026-12-25)

We audited DESI public servers, GitHub, arXiv (through Dec 2026), and papers citing or related to arXiv:2607.28918v3:

| Source | Status | What is available |
|---|---|---|
| `https://data.desi.lbl.gov/public/dr2/` | **401 Authorization Required** | DR2 LSS catalogs and mock catalogs are **not public** (we did not bypass access control). |
| `https://data.desi.lbl.gov/doc/releases/dr2/` | **404 Not Found** | `doc/releases/` lists only EDR and DR1. |
| `https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params/` | Public | DR2 BAO cosmology chains (`cobaya/`), `iminuit/` fits, README pointing to `CobayaSampler/bao_data`. |
| `https://github.com/CobayaSampler/bao_data` | Public | Official DR1 (12-element) and DR2 (13-element) Gaussian BAO mean vectors and covariance matrices (identical to `arXiv:2607.28918v3` repo `data/`). |
| `https://data.desi.lbl.gov/public/dr1/vac/dr1/full-shape-bao-clustering/v1.0/` | Public | DR1 `EZmock/` (1000 realizations of `bao-recsym_*.h5` and `spectrum-poles_*.h5`), `AbacusSummit/` (25 cutsky mocks), and data clustering measurements. **DR1 only** — no DR2 counterparts. |
| `https://github.com/dforero0896/DESI1.5` (companion to `arXiv:2602.18761`, JCAP 2026) | **Public** | **100 phase-matched EZmock $6\times 6$ cross-covariance matrices** for **DR1 ShapeFit** `(q_iso^SF, q_ap^SF, dm, df)` $\times$ **DR2 BAO** `(q_iso^BAO, q_ap^BAO)` across LRG1, LRG2, LRG3+ELG1, LRG3, ELG2, and QSO. |
| `arXiv:2606.23936v3` (Dec 2026, Forero-Sánchez et al.) | Public | DR1 P+B ShapeFit $\times$ DR2 BAO cross-correlation Table 4 (LRG1, LRG2, LRG3) with bootstrap $1\sigma$ mock errors ($\sigma_r \approx 0.08\text{--}0.12$). |
| `https://github.com/jinyoungkim927/desi-evalue-paper` (`arXiv:2607.28918v3`, Oct 2026) | Public | Reference e-value analysis code and DR1/DR2 BAO data files (no later paper solves PC-015572). |
| Zenodo API (`zenodo.org/api/records`) | **403 anti-bot page** | Returned an unblock/anti-bot page; we did not attempt to bypass it. |

**Bottom line on data:** No public DR1+DR2 phase-matched *post-reconstruction BAO* mock fits exist. However, `dforero0896/DESI1.5` provides real public 100-mock phase-matched **DR1 ShapeFit $\times$ DR2 BAO** cross-covariances, which allow an empirical 3-block PSD bridge (§5), QSO cross-covariance check (§5.3), and proxy conditional e-value (§5.4).

### 1.2 Key Findings (All New Beyond `arXiv:2607.28918v3`)

1. **Exact reproduction & quadrature-bias finding (§2, §3):** Our independent implementation (`analyze_evalues.py`, GL-128 vs `scipy.integrate.quad` max error $6.75\times 10^{-14}$) reproduces `arXiv:2607.28918v3` to 5–6 significant digits at baseline Planck triple (a) with the $30\times 30$ `linspace` grid ($M_{\mathrm{DR1}}=1.05352$, $M_{\mathrm{DR2}}=33.97379$, equal avg $17.51365$, DR3-time $11.4417$, $M_{\mathrm{joint}}(1/3)=66.70886$, one-fraction min $64.73488$ at $\alpha_1=0.30965$, $b^*=0.015966\,\sigma_{\mathrm{DR2}}$). We also find that `endpoint=True` `linspace` carries an $O(1/n)$ endpoint bias of **$-6.56\%$** at $30\times 30$ relative to the exact continuous flat-prior box integral (`midpoint 120×120` and `Gauss-Legendre 60×60` agree to 8 digits: $M_{\mathrm{DR1}}=1.12406$, $M_{\mathrm{DR2}}=36.35720$, equal avg $18.74063$, $M_{\mathrm{joint}}(1/3)=71.38878$, one-fraction min $69.27631$, $b^*=0.017272$).
2. **Exact multivariate strictly-nested covariance $\Sigma_{12} = C_{2M}$ (§3.1, §4.1):** For the 11 matched quantities, $C_{1M} - C_{2M} \succ 0$ ($\lambda_{\min} = 0.01409 > 0$; $\sqrt{\lambda_k} \in [0.4701, 0.7033]$), so the exact strictly-nested covariance $\Sigma_{12} = C_{2M}$ (derived from the exact thinned-Poisson + nested-footprint identity, §6.1) is strictly PSD-feasible — a model not tested in `arXiv:2607.28918v3`. Because $X_{2M}$ is sufficient for $(w_0,w_a)$ given $(X_{1M}, X_{2M})$ modulo the tiny $\Delta z_{\mathrm{eff}}=0.004$ shifts and the unmatched DR1 QSO $D_V$ term, **$M_{\mathrm{joint}}(C_{2M}) \approx 0.94\,M_{\mathrm{DR2}}$** across every Planck column and covariance product ($31.91$ at (a), $358.59$ at (b), **$8.20$ at (c)**, $1330.21$ at (d) for released $30\times 30$). By contrast, the scalar one-fraction model $\Sigma_{12}=\alpha_1 C_{1M}$ inverts the physical bin-by-bin correlation ordering (putting its largest canonical correlation $0.709$ in ELG2, the *most* improved bin) and inflates $M_{\mathrm{joint}}(\alpha_1=1/3)/M_{\mathrm{DR2}}$ to $1.83\times\text{--}2.42\times$ (released cov) or $2.82\times\text{--}4.36\times$ (Table IV cov); the corresponding one-fraction minima satisfy $M_{\mathrm{1f,min}}/M_{\mathrm{DR2}} = 1.79\times\text{--}2.33\times$ (released) and $2.27\times\text{--}3.17\times$ (Table IV).
3. **Complete matrix across self-consistent Planck 2018 columns (b)–(d) and both covariance products (§4):** Under the released CobayaSampler likelihood covariance ($30\times 30$, threshold $20$):
   - **(c) `+lensing+BAO` $(0.6766, 0.3111, 147.21)$:** **No** model-free, exact-nested, DESI-check, per-bin, or even scalar one-fraction statistic reaches 20 ($M_{\mathrm{DR2}}=8.70$, equal avg $4.67$, $M_{\mathrm{joint}}(1/3)=15.92$, one-frac min $15.56$, exact nested $8.20$, DESI-check $7.38\text{--}8.45$, per-bin $\gamma_b C_{2M,b}$ min $3.39$). Consequently, the Proposition 4 composite-null worst case across self-consistent columns (b)–(d) fails to reject under every tested structured family (and even with Table IV summaries, only the unphysical scalar one-fraction model crosses 20 at (c): $M_{\mathrm{1f,min}}=34.54$, whereas $M_{\mathrm{DR2}}=15.22$, exact nested $14.37$, and all four DESI-check completions $17.86\text{--}19.69$ stay below 20).
   - **(b) `+lensing` $(0.6736, 0.3153, 147.09)$ & (d) `TT,TE,EE+lowE` $(0.6727, 0.3166, 147.05)$:** Every structured family clears 20 (released $30\times 30$: exact nested $358.59$ / $1330.21$, one-frac min $832.69$ / $3296.75$, per-bin $\gamma_b C_{2M,b}$ min $139.03$ / $506.44$), and even canonical-correlation caps up to $\rho=0.30$ stay above 20 ($26.27$ / $99.54$). Yet **even there**, the coherent pipeline-offset tolerance stays tiny: **$b^* = 0.025\text{--}0.029\,\sigma_{\mathrm{DR2}}$ at (b) and $0.031\text{--}0.035\,\sigma_{\mathrm{DR2}}$ at (d)** — and per-quantity nested worst-case drops to $9.25$ at (b).
4. **Common-mode offset vulnerability (§4.3):** Contrary to the intuition that common-mode shifts cancel (which holds only for the difference null test $d = \Delta X_2 - \Delta X_1$), **common-mode offsets $\delta_1 = \delta_2 = \pm b\,\sigma_{\mathrm{DR2}}$ deflate $M_{\mathrm{joint}}$ just as strongly as DR2-only offsets** ($b^* = 0.01575$ vs $0.01597$ for $M_{\mathrm{joint}}(1/3)$ and $0.01051$ vs $0.01051$ for exact nested $C_{2M}$ at (a)). Worst-direction Mahalanobis bounds are $\|C_{2M}^{-1/2}\delta\|_2 \le 0.0646$ ($M_{\mathrm{joint}}(1/3)$) and $0.0427$ ($M_{\mathrm{joint}}(C_{2M})$) at (a).
5. **Empirical `DESI1.5` 3-block PSD bridge & QSO check (§5):**
   - Replacing `arXiv:2607.28918v3`'s zero DR1-QSO $\times$ DR2-QSO cross-covariance with `DESI1.5`'s empirical QSO correlation $r=[0.092, 0.045]$ shifts $M_{\mathrm{joint}}(1/3)$ by only $+1.31\%$ to $+1.41\%$ across columns (a)–(d) ($+1.28\%$ to $+1.39\%$ for $C_{2M}$); DESI's $\sqrt{N_1/N_2}=0.766$ gives $+3.67\%$ to $+3.84\%$; and exact nested $0.601$ or $\alpha_1=1/3$ on $D_V$ give $+6.38\%$ and $+6.49\%$ at (a) ($66.71 \to 67.65\text{--}71.04$; $M_{\mathrm{joint}}(C_{2M}): 31.91 \to 32.35\text{--}33.93$): **harmless**.
   - In **ELG2**, `DESI1.5` measures $r(q_{\mathrm{iso}}^{\mathrm{SF,DR1}}, q_{\mathrm{iso}}^{\mathrm{BAO,DR2}}) = +0.009 \pm 0.101$. Via the exact 3-block Schur complement bridge, if the true DR1 pre- vs post-recon correlation is $\rho_{\mathrm{rec}} = 0.80$ ($0.85, 0.90$), **$\alpha_1 = 1/3$ violates PSD in $98.7\%$ ($100\%, 100\%$)** of 2000 mock-sampling draws (median $\|K\|_2 = 1.27, 1.46, 1.77$), while exact nested $\Sigma_{12}=C_{2M}$ stays PSD-feasible in $68.8\%$ ($29.8\%, 4.4\%$) of draws (and $97.2\%$ at $\rho_{\mathrm{rec}}=0.70$, vs $26.0\%$ for $\alpha_1=1/3$).
   - A 5-bin proxy $M_{\mathrm{joint}}(\mathrm{DR1\_SF} \to \mathrm{DR2\_BAO})$ using real `DESI1.5` correlations and `arXiv:2411.12021` App. A DR1 ShapeFit vectors gives $89.7$ at (a) (16–84% mock-sampling range $[56.1, 218.7]$) and $23.4$ at (c), down from $491.7$ / $107.2$ if treated as independent — **caveat:** pre-recon ShapeFit is not DR1 post-recon BAO, and omits BGS/Ly$\alpha$.
6. **Synthetic phase-matched LRG2-like mock BAO fits (§6):** Exact 3D Fourier-mode covariance (shared cosmic variance + thinned-Poisson shot noise + bin-averaged spherical Bessels + exact analytical PP diagonal variance) matches DESI DR2 LRG2 Fisher errors ($\sigma_{\mathrm{iso}}=0.00693$, $\sigma_{\mathrm{AP}}=0.02345$ vs DESI $0.00702, 0.02330$). Pure nested footprint (`S1`) and pure thinned completeness (`S2`) confirm $\Sigma_{12} = C_2$ **exactly** in Fisher space (`rel_frob = 0.000`). Changing $s_{\min}: 50 \to 60\,h^{-1}\,\mathrm{Mpc}$ with a residual nonlinear broadband ($c_{\mathrm{NL}}=0.15$, `S3`) and/or damping mismatch (`S7`) produces a noiseless relative pipeline offset of only **$|\Delta\alpha|/\sigma_{\mathrm{DR2}} = 0.0005\text{--}0.0007$** ($20\times\text{--}30\times$ below $b^*=0.016\,\sigma_{\mathrm{DR2}}$). Pre-recon DR1 vs post-recon DR2 (`S5`) yields mock $r_{\mathrm{iso}}=+0.355$, $r_{\mathrm{AP}}=+0.186$ (close to `DESI1.5` LRG2 $+0.388, +0.121$), and a fixed-amplitude diagnostic (`B_0=B_2=1`: $\sigma_{\mathrm{DR2}}=[0.00709, 0.02338]$, $r_{\mathrm{iso}}=0.671$, $r_{\mathrm{AP}}=0.683$) proves that low quadrupole BAO wiggle S/N ($1.43$ standalone, $1.37$ broadband-marginalized, $1.81$ conditional on $\xi_0$; vs $\xi_0$ wiggle S/N $10.59$) with free $B_2$ causes non-Gaussian $\alpha_{\mathrm{AP}}$ tails that inflate $\sigma(\alpha_{\mathrm{AP}})$ to $0.050$ and suppress $r_{\mathrm{AP}}$ below Fisher.

---

## 2. Theoretical Setup, PSD Feasibility, and Exact Proofs

### 2.1 Flat $w_0 w_a$CDM Mixture E-Value

With fixed background $(h, \Omega_m, r_d)$ and $\Omega_r = 9.0\times 10^{-5}$ (matching `arXiv:2607.28918v3`; sensitivity checked at $\Omega_r = 9.24\times 10^{-5}$ and $0$ in §3.2), flat $w_0 w_a$CDM has $\Omega_{\mathrm{DE}} = 1 - \Omega_m - \Omega_r$ and
$$E(z; w_0, w_a) = \sqrt{\Omega_m(1+z)^3 + \Omega_r(1+z)^4 + \Omega_{\mathrm{DE}}(1+z)^{3(1+w_0+w_a)}\exp\!\left(-\frac{3 w_a z}{1+z}\right)},$$
$$D_M(z)/r_d = \frac{c}{100 h r_d}\int_0^z \frac{dz'}{E(z')}, \qquad D_H(z)/r_d = \frac{c}{100 h r_d E(z)}, \qquad D_V(z)/r_d = \left[z\left(\frac{D_M}{r_d}\right)^2\frac{D_H}{r_d}\right]^{1/3}.$$
The reference prior $\pi$ is uniform on $[-1.5, -0.5] \times [-2.0, 1.0]$ (evaluated both on the exact $30\times 30$ `linspace` grid of `arXiv:2607.28918v3` and in the continuous flat-prior limit via `Gauss-Legendre 60×60` / `midpoint 120×120`). For a Gaussian likelihood $X \sim \mathcal{N}(\mu(\theta), C)$ and null $H_0: (w_0, w_a) = (-1, 0)$,
$$M = \sum_{g=1}^G w_g \exp\!\left(A_g^T e - \tfrac{1}{2} D_g^T C^{-1} D_g\right), \quad D_g = \mu(\theta_g)-\mu(H_0),\; A_g = C^{-1} D_g,\; e = X-\mu(H_0).$$
Since $\mathbb{E}_{H_0}[M] = \sum_g w_g = 1$ for any fixed proper discrete or continuous $\pi$, Markov's inequality gives $\mathbb{P}_{H_0}(M \ge 20) \le 0.05$.

### 2.2 Joint DR1+DR2 Distribution and Schur-Complement PSD Feasibility

Let $X_1 \in \mathbb{R}^{12}$ (DR1) and $X_2 \in \mathbb{R}^{13}$ (DR2) share $n=11$ matched quantities ($D_V$ for BGS; $D_M, D_H$ for LRG1, LRG2, LRG3+ELG1, ELG2, Ly$\alpha$), with unmatched DR1 QSO $D_V$ and DR2 QSO $(D_M, D_H)$. Denote matched sub-vectors $X_{1M}, X_{2M}$ with published covariances $C_{1M}, C_{2M}$ and cross-covariance $\Sigma_{12} = \mathrm{Cov}(X_{1M}, X_{2M})$.

- **PSD feasibility (Schur complement):** The joint covariance $\begin{pmatrix} C_{1M} & \Sigma_{12} \\ \Sigma_{12}^T & C_{2M} \end{pmatrix} \succeq 0$ holds **if and only if** the whitened canonical-correlation matrix $R = C_{1M}^{-1/2}\Sigma_{12} C_{2M}^{-1/2}$ satisfies $\|R\|_2 \le 1$, i.e. all 11 canonical correlations $\sigma_k(R) \le 1$ (and strict positive definiteness of the conditional covariance $S_c = C_{2M} - \Sigma_{12}^T C_{1M}^{-1}\Sigma_{12} \succ 0$ requires $\|R\|_2 < 1$).
- **Exact combined e-value (DR1 once + DR2$|$DR1):** With $B = \Sigma_{12}^T C_{1M}^{-1}$ (embedded in $\mathbb{R}^{11\times 12}$ with zero on DR1 QSO), residual $r = e_{2M} - B e_1$, conditional shift $D_{c,g} = D_{2M,g} - B D_{1,g}$, and unmatched DR2 QSO $X_{2U}$ independent,
  $$M_{\mathrm{joint}}(\Sigma_{12}) = \sum_{g=1}^G w_g \exp\!\left(L_{1,g} + L_{U,g} + D_{c,g}^T S_c^{-1} r - \tfrac{1}{2} D_{c,g}^T S_c^{-1} D_{c,g}\right).$$
  For any fixed $\Sigma_{12}$ with $S_c \succ 0$, $\mathbb{E}_{P(\Sigma_{12})}[M_{\mathrm{joint}}(\Sigma_{12}) \mid X_1] = M_{\mathrm{DR1}}$ and $\mathbb{E}_{P(\Sigma_{12})}[M_{\mathrm{joint}}(\Sigma_{12})] = 1$. By Proposition 4 of `arXiv:2607.28918v3`, $\inf_{a \in A} M_{\mathrm{joint}}(\Sigma_{12}(a))$ is a valid composite-null e-value over any pre-specified family $A$ (not narrowed after inspecting the data).
- **Analytic gradient for canonical-correlation caps $\|R\|_2 \le \rho$:** Writing whitened variables $u_i = C_{iM}^{-1/2} e_{iM}$, $G_{i,g} = C_{iM}^{-1/2} D_{iM,g}$, $Y_{i,g} = u_i - G_{i,g}$, and $Q = (I - R^T R)^{-1}$, we have the exact identity
  $$L_{c,g}(R) = \tfrac{1}{2}(u_2 - R^T u_1)^T Q (u_2 - R^T u_1) - \tfrac{1}{2}(Y_{2,g} - R^T Y_{1,g})^T Q (Y_{2,g} - R^T Y_{1,g}),$$
  yielding the exact gradient implemented in `optimize_canonical_cap()` (`analyze_evalues.py`) for projected gradient descent with exact SVD clipping $\sigma_k \leftarrow \min(\sigma_k, \rho)$.

### 2.3 Exact Thinned-Poisson & Nested-Footprint Identity ($\Sigma_{12} = C_2$)

Consider a nested survey where DR2 covers volume $V_2$ with mean galaxy density $\bar n_2$, and DR1 covers a sub-volume $V_1 = f_V V_2$ ($f_V \le 1$) observed with completeness fraction $p = \bar n_1/\bar n_2 \le 1$ (so each DR2 galaxy in $V_1$ enters DR1 independently with probability $p$, $N_1 | N_2 \sim \mathrm{Bin}(N_2, p)$). Then:
1. $\mathrm{Cov}(\delta_1, \delta_2) = \frac{\mathrm{Cov}(N_1, N_2)}{\lambda_1 \lambda_2} = \frac{p \lambda_2}{(p\lambda_2)\lambda_2} = \frac{1}{\lambda_2}$, so the shot-noise cross-spectrum is $1/\bar n_2$.
2. In each Fourier cell $(k, \mu)$ with $N_{k,2} = V_2 k^2 \Delta k\,\Delta\mu/(2\pi^2)$ modes ($N_{k,1} = f_V N_{k,2}$ in the overlap), $\hat P_2 = f_V \hat P_{2,\mathrm{ov}} + (1 - f_V) \hat P_{2,\mathrm{new}}$, so the overlap factor $f_V$ cancels:
   $$\mathrm{Cov}(\hat P_1, \hat P_2) = f_V \cdot \frac{2(P_{12} + 1/\bar n_2)^2}{f_V N_{k,2}} = \frac{2(P_{12} + 1/\bar n_2)^2}{N_{k,2}}.$$
   Whenever the estimator and clustering signal are unchanged ($P_{12} = P_1 = P_2$), this equals $\mathrm{Var}(\hat P_2)$ identically — **so $\Sigma_{12} = C_2$**, independent of both $f_V$ and $p$!
3. The same cancellation holds for the configuration-space Poisson-Poisson diagonal variance: $\mathrm{Cov}_{\mathrm{PP}}(\hat\xi_{\ell,1}(s_i), \hat\xi_{\ell',2}(s_j)) = \delta_{\ell\ell'}\delta_{ij} \frac{2(2\ell+1)}{V_2 \bar n_2^2 V_{\mathrm{shell}}(s_i)} = \mathrm{Var}_{\mathrm{PP}}(\hat\xi_{\ell,2}(s_i))$.
4. Therefore, for an idealized strictly-nested survey with unchanged estimator ($C_{1M} \succ C_{2M}$), the exact cross-covariance is **$\Sigma_{12} = C_{2M}$**, with canonical correlations $\sqrt{\lambda_k(C_{1M}^{-1/2} C_{2M} C_{1M}^{-1/2})} \in [0.4701, 0.7033]$ (smallest in the *most-improved* bin ELG2: $0.4701, 0.5445$; largest in the *least-improved* bin LRG1: $0.6650, 0.7033$). Moreover, $X_{1M} | X_{2M} \sim \mathcal{N}(X_{2M}, C_{1M}-C_{2M})$ carries no information about $\theta$ (modulo $\Delta z_{\mathrm{eff}}$), so $M_{\mathrm{joint}}(C_{2M})$ reduces to $\approx M_{\mathrm{DR2}}$ (observed ratio $0.939\text{--}0.945$).
5. By contrast, `arXiv:2607.28918v3`'s scalar one-fraction model $\Sigma_{12} = \alpha_1 C_{1M}$ yields canonical correlations $\alpha_1 / \sqrt{\lambda_k}$, **inverting the physical ordering** (highest $0.709$ in ELG2, lowest $0.474$ in LRG1) and driving $S_c = C_{2M} - \alpha_1^2 C_{1M}$ near singularity in ELG2 as $\alpha_1 \to \alpha_{\max} = 0.4701$. That singular denominator amplifies $(1-\alpha_1)\mu$ and inflates $M_{\mathrm{joint}}(\alpha_1=1/3)$ to $1.83\times\text{--}2.42\times M_{\mathrm{DR2}}$ (released cov) and $2.82\times\text{--}4.36\times M_{\mathrm{DR2}}$ (Table IV cov).

### 2.4 Exact 3-Block PSD Bridging Theorem

Given positive-definite correlation blocks $R_{11}$ (`DR1_BAO`), $R_{ss}$ (`DR1_SF`), $R_{22}$ (`DR2_BAO`) and known cross-blocks $R_{1s}$ (`DR1_BAO`$\times$`DR1_SF`), $R_{s2}$ (`DR1_SF`$\times$`DR2_BAO`, measured from `DESI1.5`), the $3\times 3$ block correlation matrix is PSD **if and only if** the base Schur complements $S_1 = R_{11} - R_{1s} R_{ss}^{-1} R_{1s}^T \succeq 0$, $S_2 = R_{22} - R_{s2}^T R_{ss}^{-1} R_{s2} \succeq 0$, and
$$R_{12} = R_{1s} R_{ss}^{-1} R_{s2} + S_1^{1/2} K S_2^{1/2}, \qquad \|K\|_2 \le 1.$$
Hence a candidate $R_{12}^{\mathrm{cand}}$ is PSD-feasible iff $\|S_1^{-1/2}(R_{12}^{\mathrm{cand}} - R_{1s} R_{ss}^{-1} R_{s2}) S_2^{-1/2}\|_2 \le 1$, and the exact entrywise feasible interval is $(R_{12})_{ij} \in [M_{0,ij} \pm \|S_1^{1/2} e_i\|_2 \|S_2^{1/2} e_j\|_2]$.

### 2.5 Exact Pipeline-Offset Deflation Formula

Under $H_0$ with mean offset $\delta_1$ on $X_1$ and $\delta_2$ on $X_2$ (so $r$ shifts by $\delta_y = \delta_{2M} - B \delta_1$), each simple likelihood ratio has exact expectation $\exp(A_{1,g}^T \delta_1 + A_{U,g}^T \delta_{2U} + A_{c,g}^T \delta_y)$. Therefore:
- For a coherent pattern $\pm b\,v$, convexity implies $\sup_{|t|\le b} \mathbb{E}_{H_0, t v}[M] = \max_{\pm} \sum_g w_g \exp(\pm b\,A_g^T v)$, and $b^*$ solves $M / \sup_{|t|\le b} \mathbb{E}[M] = 20$.
- For an arbitrary-direction Mahalanobis ball $\|C^{-1/2}\delta\|_2 \le b$, the supremum of the convex log-MGF $\phi(u) = \log \sum_g w_g \exp(v_g^T u)$ ($v_g = C^{1/2} A_g$) is attained on the sphere $\|u\|_2 = b$ and solved by fixed-point KKT iteration ($u \parallel \nabla \phi(u)$) from extremal grid directions.

---

## 3. Baseline Reproduction of `arXiv:2607.28918v3` and Quadrature Convergence

### 3.1 Exact Reproduction Check (Baseline Mixed Triple (a), Released Cov, $30\times 30$ `linspace`)

| Quantity | `arXiv:2607.28918v3` | This work (standalone) | Match |
|---|---:|---:|---|
| $M_{\mathrm{DR1}}$ | 1.0535 | 1.05352 | exact |
| $M_{\mathrm{DR2}}$ | 33.97 | 33.97379 | exact |
| $M_{\mathrm{DR2}}^{\mathrm{no\,LRG2}}$ | 0.49 | 0.4930 | exact |
| Equal-weight $(M_1+M_2)/2$ | 17.51 | 17.51365 | exact |
| DR3-time sum $(M_1 + 3 M_2)/9$ | 11.44 | 11.4417 | exact |
| $\alpha_{\max}$ (1-frac PSD limit) | 0.4701 | 0.47010 | exact |
| $M_{\mathrm{joint}}(\alpha_1 = 1/3)$ | 66.7 | 66.70886 | exact |
| $M_{\mathrm{joint}}(\alpha_1 = 1/3)$, no DR2 QSO | 90.2 | 90.19941 | exact |
| One-fraction min ($\arg\min \alpha_1$) | 64.7 (0.31) | 64.73488 (0.30965) | exact |
| DESI check (3 completions) | 28.9–33.7 | 28.894, 30.987, 33.696 | exact |
| Per-bin nested-cap min | 16.2 | 16.164 | exact |
| Per-qty nested-cap min | 1.09 | 1.093 | exact |
| Full cap $\rho = 0.30, 0.50, 0.70, 0.75$ | 2.3, 0.09, 0.005, 0.003 | 2.293, 0.0888, 0.0052, 0.0030 | exact |
| Block-diag cap $\rho = 0.30, 0.50, 0.70, 0.75$ | 6.2, 0.35, 0.016, 0.007 | 6.181, 0.3491, 0.0157, 0.0069 | exact |
| Offset $b^*$: 1-frac (1/3) / DR2-11 / DR1-side | 0.0160 / 0.0111 / 1.66 | 0.01597 / 0.01110 / 1.6627 | exact |
| Null test $\chi^2_{11}$ ($\alpha_1=0, 1/3, 0.47$) | 5.80 / 11.40 / 19.0 | 5.80 / 11.40 / 18.99 | exact |
| $M_{\mathrm{DR2}}$ with Table IV cov | 68.4 | 68.447 | exact |

GL-128 distance quadrature matches `scipy.integrate.quad` (`epsabs=epsrel=1e-13`) to max absolute error $6.75\times 10^{-14}$.

### 3.2 Prior Grid / Quadrature Convergence Table & $\Omega_r$ Sensitivity (Baseline (a), Released Cov)

| Rule | $n\times n$ ($G$) | $M_{\mathrm{DR1}}$ | $M_{\mathrm{DR2}}$ | Eq. avg | $M_{\mathrm{1f}}(1/3)$ | $M_{\mathrm{1f,min}}$ | $M_{\mathrm{nested}}(C_{2M})$ | $b^*(1/3)$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `linspace` | $15\times 15$ (225) | 0.98437 | 30.77513 | 15.87975 | 60.20007 | 58.46543 | 28.91163 | 0.014540 |
| `linspace` | $30\times 30$ (900) | 1.05352 | 33.97379 | 17.51365 | 66.70886 | 64.73488 | 31.90999 | 0.015966 |
| `linspace` | $60\times 60$ (3600) | 1.08856 | 35.15539 | 18.12198 | 69.02899 | 66.98635 | 33.01982 | 0.016608 |
| `linspace` | $120\times 120$ (14400) | 1.10625 | 35.75377 | 18.43001 | 70.20392 | 68.12652 | 33.58185 | 0.016937 |
| `linspace` | $240\times 240$ (57600) | 1.11514 | 36.05485 | 18.58500 | 70.79511 | 68.70021 | 33.86464 | 0.017104 |
| `midpoint` | $60\times 60$ (3600) | 1.12410 | 36.35720 | 18.74065 | 71.38878 | 69.27631 | 34.14862 | 0.017279 |
| `midpoint` | $120\times 120$ (14400) | 1.12407 | 36.35720 | 18.74063 | 71.38878 | 69.27631 | 34.14862 | 0.017274 |
| `gauss` | $30\times 30$ (900) | 1.12406 | 36.33182 | 18.72794 | 71.34137 | 69.23540 | 34.12809 | 0.017268 |
| `gauss` | $60\times 60$ (3600) | **1.12406** | **36.35720** | **18.74063** | **71.38878** | **69.27631** | **34.14862** | **0.017272** |

`linspace` (`endpoint=True`) halves its error per doubling of $n$ ($O(1/n)$ endpoint bias: $-6.56\%$ at $30\times 30$), while `midpoint 120×120` and `gauss 60×60` converge to 8 significant digits. (Note: the $30\times 30$ `linspace` rule is itself a valid discrete uniform e-value; we report both $30\times 30$ for direct comparison with `arXiv:2607.28918v3` and `gauss 60×60` for the continuous flat-prior box.)

**Radiation density $\Omega_r$ sensitivity** (baseline (a), released $30\times 30$): $\Omega_r = 9.0\times 10^{-5}$ gives $(M_1, M_2, M_{\mathrm{1f}}(1/3), M_{\mathrm{nest}}) = (1.0535, 33.974, 66.709, 31.910)$; $\Omega_r = 9.24\times 10^{-5}$ gives $(1.0525, 33.856, 66.468, 31.800)$ ($-0.35\%$); $\Omega_r = 0$ gives $(1.0922, 38.784, 76.532, 36.406)$.

---

## 4. Exact DR1+DR2 Combined E-Values Across All Planck 2018 Columns and Covariance Products

### 4.1 Released CobayaSampler Likelihood Covariance ($30\times 30$ `linspace`; `gauss 60×60` in §4.2)

Planck 2018 Table 2 columns (as in `arXiv:2607.28918v3` App. B.3): (a) baseline mixed triple $(0.6766, 0.3111, 147.05)$, (b) self-consistent `TT,TE,EE+lowE+lensing` $(0.6736, 0.3153, 147.09)$, (c) self-consistent `+lensing+BAO` $(0.6766, 0.3111, 147.21)$, (d) self-consistent `TT,TE,EE+lowE` $(0.6727, 0.3166, 147.05)$. Threshold for $\alpha = 0.05$ is **20**.

| Statistic | (a) Mixed | (b) +lensing | (c) +lens+BAO | (d) CMB-only | Comp. min (b–d) |
|---|---:|---:|---:|---:|---:|
| $M_{\mathrm{DR1}}$ | 1.054 | 2.889 | 0.649 | 4.805 | 0.649 |
| $M_{\mathrm{DR2}}$ | 33.974 | 381.733 | **8.696** | 1416.687 | **8.696** |
| $M_{\mathrm{DR2}}^{\mathrm{no\,LRG2}}$ | 0.493 | 2.374 | 0.222 | 5.550 | 0.222 |
| Equal avg $(M_1+M_2)/2$ | **17.514** | 192.311 | **4.672** | 710.746 | **4.672** |
| DR3-time $(M_1+3M_2)/9$ | **11.442** | 127.565 | **2.971** | 472.763 | **2.971** |
| Precision $(M_1+2M_2)/3$ | 23.000 | 255.452 | **6.013** | 946.059 | **6.013** |
| DR1-free $M_{\mathrm{DR2}}/2$ | **16.987** | 190.866 | **4.348** | 708.343 | **4.348** |
| $w_2^*$ for $S=20$ ($w_1+w_2=1$) | 0.5755 | 0.0452 | 2.4048 (none) | 0.0108 | — |
| 1-frac $\alpha_1=0$ (indep.) | 1025.08 | 30238.29 | 158.93 | 185286.48 | 158.93 |
| 1-frac $\alpha_1=1/3$ | 66.709 | 862.225 | **15.919** | 3427.570 | **15.919** |
| 1-frac min ($\arg\min \alpha_1$) | 64.735 (0.310) | 832.694 (0.311) | **15.556** (0.311) | 3296.753 (0.311) | **15.556** |
| **Exact nested $\Sigma_{12}=C_{2M}$** | 31.910 | 358.591 | **8.196** | 1330.214 | **8.196** |
| Nested ratio $M_{\mathrm{nest}}/M_{\mathrm{DR2}}$ | 0.9393 | 0.9394 | 0.9426 | 0.9390 | — |
| Per-qty nested diag $\alpha_i=C_{2,ii}/C_{1,ii}$ | 25.953 | 285.437 | **6.806** | 1045.455 | **6.806** |
| DESI check: regression $C_{1M}\mathrm{diag}(\alpha_i)$ | 28.894 | 319.109 | **7.380** | 1180.545 | **7.380** |
| DESI check: sym $D^{1/2} C_{1M} D^{1/2}$ | 30.987 | 344.694 | **7.852** | 1281.128 | **7.852** |
| DESI check: per-bin $\rho C_{1b}^{1/2} C_{2b}^{1/2}$ | 33.696 | 378.948 | **8.451** | 1417.953 | **8.451** |
| DESI check: per-bin $\rho s_1 \bar R s_2$ | 31.556 | 352.509 | **7.972** | 1313.403 | **7.972** |
| Per-bin nested cap (`[0, min C2/C1]`) | **16.164** | 182.630 | **4.197** | 677.176 | **4.197** |
| **Per-bin scaled nested $\gamma_b C_{2M,b}$** | **12.527** | 139.031 | **3.386** | 506.436 | **3.386** |
| Per-bin DESI span `[0.25, 0.49]` | **12.009** | 116.382 | **3.001** | 418.048 | **3.001** |
| Per-bin DESI $\pm 0.1$ | **4.969** | 42.356 | **1.349** | 143.122 | **1.349** |
| Per-bin full PSD ($0.95\alpha_{\max,b}$) | **0.466** | **3.028** | **0.151** | **9.099** | **0.151** |
| Per-qty nested cap `[0, C2/C1]` | **1.093** | **9.252** | **0.339** | 30.686 | **0.339** |

All four DESI consistency-check completions are strictly PSD in every bin (max canonical correlations: $0.698$ for regression/sym, $0.694$ for per-bin $\sqrt{C_1}\sqrt{C_2}$ and $\bar R$). All release-difference null tests $d = (X_{2M}-\mu_{2M,0})-(X_{1M}-\mu_{1M,0})$ are consistent with zero (insensitive to column (a)–(d) to $<0.01$): $\chi^2_{11} = 5.80$ ($p=0.886$, indep.), $9.18$ ($0.605$, $\alpha_1=0.25$), $11.40$ ($0.411$, $\alpha_1=1/3$), **$12.88$ ($0.301$, exact nested $C_{2M}$)**, $14.14$ ($0.225$, $\alpha_1=0.40$), $14.26$ ($0.219$, DESI reg.), $18.99$ ($0.061$, $\alpha_1=0.47$). Note that bold entries are $<20$ (fail to reject).

### 4.2 Continuous Flat Prior (`Gauss-Legendre 60×60`, Released Cov) vs DR2 Table IV Summary Cov ($30\times 30$)

| Statistic | Cov / Grid | (a) Mixed | (b) +lensing | (c) +lens+BAO | (d) CMB-only |
|---|---|---:|---:|---:|---:|
| $M_{\mathrm{DR2}}$ | rel GL60 | 36.357 | 408.513 | **9.306** | 1516.070 |
| Equal avg | rel GL60 | **18.741** | 205.794 | **4.999** | 760.589 |
| 1-frac $\alpha_1=1/3$ / min | rel GL60 | 71.389 / 69.276 | 922.713 / 891.110 | **17.036 / 16.648** | 3668.019 / 3528.025 |
| Exact nested $C_{2M}$ | rel GL60 | 34.149 | 383.747 | **8.771** | 1423.531 |
| Per-bin nested / $\gamma_b C_{2M,b}$ | rel GL60 | **17.298 / 13.406** | 195.443 / 148.784 | **4.491 / 3.623** | 724.682 / 541.964 |
| $M_{\mathrm{DR2}}$ | Tab IV $30^2$ | 68.447 | 928.966 | **15.215** | 3864.064 |
| Equal avg | Tab IV $30^2$ | 34.750 | 465.928 | **7.932** | 1934.434 |
| 1-frac $\alpha_1=1/3$ / min | Tab IV $30^2$ | 220.315 / 169.634 | 3639.999 / 2714.244 | 42.917 / 34.544 | 16836.221 / 12239.587 |
| Exact nested $C_{2M}$ (PSD: True) | Tab IV $30^2$ | 64.422 | 874.510 | **14.370** | 3636.109 |
| DESI check (4 completions) | Tab IV $30^2$ | 84.54–94.74 | 1182.79–1335.81 | **17.86–19.69** | 5057.73–5753.84 |
| Per-bin nested / $\gamma_b C_{2M,b}$ | Tab IV $30^2$ | 30.482 / 25.439 | 415.128 / 341.590 | **6.920 / 5.957** | 1720.267 / 1396.579 |

Even using the narrower Table IV summary errors, **exact nested $C_{2M}$ ($14.37$) and all four DESI consistency-check completions ($17.86\text{--}19.69$) stay below 20 at column (c)**; only the unphysical scalar one-fraction model crosses 20 (`42.92` at $\alpha_1=1/3$, inflated $2.82\times$ over $M_{\mathrm{DR2}}$ because LRG3+ELG1's narrower Table IV error amplifies the ELG2 singular-eigenvalue effect).

### 4.3 Canonical-Correlation-Capped PSD Bounds & Start-Count Convergence (Released $30\times 30$)

| Cap $\rho$ | (a) bd / full | (b) bd / full | (c) bd / full | (d) bd / full | (a) conv: bd (25/80), full (18/50) |
|---:|---:|---:|---:|---:|---|
| 0.10 | 151.35 / 104.20 | 3249.71 / 2172.48 | 28.08 / **19.94** | 16937.21 / 11129.60 | — |
| 0.18 | 38.94 / 20.55 | 668.87 / 333.67 | **8.19 / 4.58** | 3116.73 / 1505.00 | 38.93708 / 38.93708, 20.55070 / 20.55070 |
| 0.22 | 20.63 / **9.62** | 319.40 / 138.74 | **4.60 / 2.31** | 1413.68 / 589.42 | 20.62550 / 20.62550, 9.62233 / 9.62233 |
| 0.30 | **6.18 / 2.29** | 78.68 / 26.27 | **1.54 / 0.63** | 316.50 / 99.54 | 6.18050 / 6.18050, 2.29307 / 2.29299 |
| 0.50 | **0.35 / 0.089** | **2.80 / 0.57** | **0.12 / 0.036** | **9.02 / 1.63** | 0.34911 / 0.34911, 0.08882 / 0.08881 |
| 0.70 | **0.016 / 0.0052** | **0.064 / 0.015** | **0.0079 / 0.0035** | **0.15 / 0.029** | 0.01565 / 0.01565, 0.00517 / 0.00517 |
| 0.75 | **0.0069 / 0.0030** | **0.021 / 0.0059** | **0.0042 / 0.0025** | **0.043 / 0.010** | — |

The first cap containing $\alpha_1=1/3$ ($\sigma_{\max}=0.709$) or exact nested $C_{2M}$ ($\sigma_{\max}=0.703$) is $\rho \approx 0.70\text{--}0.75$, where the worst-case $M_{\mathrm{joint}}$ collapses to $\le 0.043$ in **every** Planck column (including (d)!). Multi-start convergence matches to 4–6 significant digits everywhere.

### 4.4 Pipeline-Offset Tolerances $b^*$ (Threshold 20; Released $30\times 30$)

| Offset scenario | (a) Mixed | (b) +lensing | (c) +lens+BAO | (d) CMB-only |
|---|---:|---:|---:|---:|
| 1-frac (1/3), coherent $\pm b\sigma_{\mathrm{DR2}}$ (11 matched) | 0.01597 | 0.02889 | None ($M<20$) | 0.03480 |
| 1-frac (1/3), galaxies only (9 matched) | 0.02091 | 0.03859 | None | 0.04677 |
| 1-frac (1/3), Ly$\alpha$ only (2 matched) | 0.06484 | 0.11195 | None | 0.13323 |
| 1-frac (1/3), Mahalanobis $\|C_{2M}^{-1/2}\delta\|_2 \le b$ | 0.06455 | 0.11594 | None | 0.13942 |
| 1-frac (1/3), DR1-side $\pm b\sigma_{\mathrm{DR1}}$ (11 matched) | 1.66267 | 2.80387 | None | 3.31782 |
| **1-frac (1/3), common-mode $\delta_1=\delta_2=\pm b\sigma_{\mathrm{DR2}}$** | **0.01575** | **0.02849** | None | **0.03433** |
| 1-frac argmin, coherent $\pm b\sigma_{\mathrm{DR2}}$ | 0.01632 | 0.02967 | None | 0.03578 |
| Exact nested $C_{2M}$, coherent $\pm b\sigma_{\mathrm{DR2}}$ | **0.01051** | **0.02502** | None | **0.03093** |
| **Exact nested $C_{2M}$, common-mode $\delta_1=\delta_2$** | **0.01051** | **0.02503** | None | **0.03094** |
| Exact nested $C_{2M}$, Mahalanobis $\|C_{2M}^{-1/2}\delta\|_2 \le b$ | 0.04270 | 0.10068 | None | 0.12407 |
| DESI check (reg.), coherent $\pm b\sigma_{\mathrm{DR2}}$ | **0.00877** | **0.02366** | None | **0.02942** |
| DR2 alone, coherent $\pm b\sigma_{\mathrm{DR2}}$ (11 matched / all 13) | 0.01110 / 0.01009 | 0.02532 / 0.02298 | None | 0.03120 / 0.02832 |
| DR2 alone, Mahalanobis (all 13) | 0.04417 | 0.09977 | None | 0.12260 |

*Table IV ($30\times 30$) coherent $b^*$:* (a) `0.01991` (1/3), `0.01483` (nested), `0.01519` (DR2-11); (b) `0.03111`, `0.02726`, `0.02751`; (c) `0.01153` (1/3), `None` (nested/DR2); (d) `0.03669`, `0.03301`, `0.03325`. *`GL 60×60` released cov:* (a) `0.01727` (1/3), `0.01179` (nested), `0.01236` (DR2-11); (b) `0.03071`, `0.02668`, `0.02699`; (d) `0.03690`, `0.03285`, `0.03314`.

**Key insight:** Even in the strongest CMB-only column (d) where $M_{\mathrm{DR2}}=1417$, a coherent relative **or common-mode** systematic offset of only **$0.029\text{--}0.035\,\sigma_{\mathrm{DR2}}$** erases rejection — and for the exact nested model or DESI-check model at baseline (a), only **$0.0088\text{--}0.0105\,\sigma_{\mathrm{DR2}}$** suffices.

---

## 5. Empirical Phase-Matched Constraints from Public `DESI1.5` (100 EZmocks)

### 5.1 Extracted `DR1 ShapeFit × DR2 BAO` Cross-Correlations (`dforero0896/DESI1.5`)

Column ordering `[q_iso^SF, q_ap^SF, dm, df, q_iso^BAO, q_ap^BAO]` is verified against DR2 Table IV ($\sigma_{q_{\mathrm{iso}}}, \sigma_{q_{\mathrm{AP}}}, r(q_{\mathrm{iso}}, q_{\mathrm{AP}})$: e.g. LRG2 $0.00701, 0.02263, +0.0105$ vs released $0.00702, 0.02330, +0.0185$). Matrices show small asymmetry ($\le 0.0058$) in the SF block from MCMC rounding; after symmetrizing $\frac{1}{2}(R+R^T)$, every $6\times 6$ matrix is strictly PSD ($\lambda_{\min} \ge 0.147$ mock, $\ge 0.360$ chain-blockdiag). Approximate 100-mock sampling error is $(1-r^2)/\sqrt{99} \approx 0.08\text{--}0.10$.

| Bin | $r(q_{\mathrm{iso}}^{\mathrm{SF}}, q_{\mathrm{iso}}^{\mathrm{BAO}})$ | $r(q_{\mathrm{AP}}^{\mathrm{SF}}, q_{\mathrm{AP}}^{\mathrm{BAO}})$ | $r(q_{\mathrm{iso}}^{\mathrm{SF}}, q_{\mathrm{AP}}^{\mathrm{BAO}})$ | $r(q_{\mathrm{AP}}^{\mathrm{SF}}, q_{\mathrm{iso}}^{\mathrm{BAO}})$ | Canon. $2\times 2$ / $4\times 2$ | `2606.23936` P+B ($r_{\mathrm{iso}}, r_{\mathrm{AP}}$) |
|---|---:|---:|---:|---:|---|---|
| LRG1 | $+0.126$ | $+0.134$ | $-0.081$ | $-0.029$ | [0.201, 0.074] / [0.245, 0.076] | $+0.38^{+0.08}_{-0.07}, +0.15^{+0.10}_{-0.11}$ |
| LRG2 | $+0.388$ | $+0.121$ | $-0.049$ | $+0.190$ | [0.393, 0.155] / [0.395, 0.160] | $+0.48^{+0.09}_{-0.10}, +0.10^{+0.11}_{-0.11}$ |
| LRG3+ELG1 | $+0.378$ | $+0.198$ | $+0.145$ | $+0.142$ | [0.413, 0.155] / [0.423, 0.174] | — |
| LRG3 only | $+0.245$ | $+0.277$ | $-0.050$ | $-0.010$ | [0.399, 0.197] / [0.439, 0.236] | $+0.30^{+0.08}_{-0.08}, +0.08^{+0.09}_{-0.10}$ |
| ELG2 | $+0.009$ | $+0.096$ | $-0.027$ | $+0.176$ | [0.217, 0.026] / [0.258, 0.064] | — |
| QSO | $+0.092$ | $+0.275$ | $+0.045$ | $-0.105$ | [0.296, 0.103] / [0.311, 0.157] | — |

### 5.2 3-Block PSD Bridge on `(DR1_BAO, DR1_SF, DR2_BAO)`

Using $R_{1s} = \rho_{\mathrm{rec}} R_{11}^{1/2} R_{ss}^{1/2}$ (tested for $\rho_{\mathrm{rec}} \in [0.50, 0.95]$; see §6.2 where our synthetic same-DR1 mock `S6` yields Fisher $\rho_{\mathrm{rec}} \approx 0.67\text{--}0.68$), we report exact PSD-feasible intervals for $r_{\mathrm{iso}}$ and $r_{\mathrm{AP}}$ plus $\|K\|_2$ for $R_{12}=0$ (`K0`), $\alpha_1=1/3$ (`K13`), exact nested $C_{2M}$ (`Knest`), and DESI $\rho_d$ (`Kdesi`); $\|K\|_2 > 1$ violates PSD:

| Bin ($\rho_d$) | $\rho_{\mathrm{rec}}$ | $r_{\mathrm{iso}}$ feasible | $r_{\mathrm{AP}}$ feasible | $K_0$ | $K_{1/3}$ | $K_{\mathrm{nest}}$ | $K_{\mathrm{DESI}}$ |
|---|---:|---|---|---:|---:|---:|---:|
| LRG1 (0.694) | 0.70 | $[-0.615, +0.800]$ | $[-0.601, +0.806]$ | 0.20 | 0.60 | 0.92 | 0.91 |
| LRG1 (0.694) | 0.80 | $[-0.489, +0.700]$ | $[-0.474, +0.708]$ | 0.28 | 0.70 | **1.08** | **1.07** |
| LRG1 (0.694) | 0.90 | $[-0.313, +0.551]$ | $[-0.298, +0.561]$ | 0.43 | 0.95 | **1.47** | **1.45** |
| LRG2 (0.692) | 0.70 | $[-0.399, +0.915]$ | $[-0.607, +0.803]$ | 0.42 | 0.72 | 0.67 | 0.86 |
| LRG2 (0.692) | 0.80 | $[-0.257, +0.847]$ | $[-0.480, +0.704]$ | 0.57 | 0.84 | 0.77 | 1.00 |
| LRG2 (0.692) | 0.90 | $[-0.069, +0.733]$ | $[-0.304, +0.556]$ | 0.88 | **1.14** | **1.04** | **1.35** |
| LRG3+ELG1 (0.643) | 0.80 | $[-0.251, +0.858]$ | $[-0.449, +0.726]$ | 0.60 | 0.79 | 0.75 | 0.88 |
| LRG3+ELG1 (0.643) | 0.90 | $[-0.061, +0.744]$ | $[-0.271, +0.583]$ | 0.93 | **1.05** | 1.00 | **1.18** |
| **ELG2 (0.611)** | 0.70 | $[-0.714, +0.692]$ | $[-0.641, +0.780]$ | 0.22 | **1.03** | 0.73 | 0.90 |
| **ELG2 (0.611)** | 0.80 | $[-0.603, +0.578]$ | $[-0.518, +0.676]$ | 0.30 | **1.24** | 0.87 | **1.08** |
| **ELG2 (0.611)** | 0.90 | $[-0.443, +0.415]$ | $[-0.345, +0.523]$ | 0.47 | **1.72** | **1.21** | **1.51** |

Conditioning on all 4 SF parameters `(q_iso, q_ap, dm, df)` with zero partial correlation to `(dm, df)` gives nearly identical bounds (e.g., LRG2 $\rho_{\mathrm{rec}}=0.80$: $r_{\mathrm{iso}} \in [-0.257, +0.847]$; ELG2: $[-0.596, +0.571]$). **2000-draw mock-sampling MC on ELG2** (`results_diagnostics.json`): accounting for $\sigma_r = (1-r^2)/\sqrt{99}$, $\alpha_1=1/3$ violates PSD (`K13 > 1`) in **$74.0\%$** of draws at $\rho_{\mathrm{rec}}=0.70$ (med $1.06$), **$98.7\%$** at $0.80$ (med $1.27$), and **$100.0\%$** at $0.85\text{--}0.90$, whereas exact nested $C_{2M}$ remains PSD-feasible in **$97.2\%$** ($0.70$), **$68.8\%$** ($0.80$), $29.8\%$ ($0.85$), and $4.4\%$ ($0.90$). (Using `arXiv:2606.23936` P+B LRG2 $r_{\mathrm{iso}}=+0.48$, scalar Cauchy-Schwarz yields $r_{\mathrm{iso}}^{\mathrm{BAO}} \in [+0.050, +0.814]$ at $\rho_{\mathrm{rec}}=0.90$, strictly excluding independence; $[-0.142, +0.910]$ at $0.80$.)

*Caveat:* The mock sampling noise of 100 EZmocks ($\sigma_r \approx 0.10$) explains why LRG1 jumps from $+0.126$ (`DESI1.5` P-only) to $+0.38$ (`2606.23936` P+B), and true $\rho_{\mathrm{rec}}$ is not publicly measured from matched DR1 mocks in this analysis, so ELG2 disfavors $\alpha_1=1/3$ conditionally on $\rho_{\mathrm{rec}} \gtrsim 0.70\text{--}0.80$ rather than unconditionally.

### 5.3 Unmatched QSO Cross-Covariance Check & 5-Bin Proxy `DR1_SF → DR2_BAO`

**QSO (`DR1 DV × DR2 (DM, DH)`):** Across all 4 Planck columns, replacing zero correlation with `DESI1.5`'s empirical $r=[0.092, 0.045]$ shifts $M_{\mathrm{joint}}(1/3)$ by $+1.31\%$ to $+1.41\%$ ($+1.28\%$ to $+1.39\%$ for $C_{2M}$); DESI's $\sqrt{N_1/N_2}=0.766$ gives $+3.67\%$ to $+3.84\%$ ($+3.55\%$ to $+3.72\%$); and exact nested $\min(1, s_2/s_1)=0.601$ or $\alpha_1=1/3$ on $D_V$ give $+6.38\%$ and $+6.49\%$ at (a) ($M_{\mathrm{1f}}(1/3) = 66.71 \to 67.65 / 69.27 / 70.96 / 71.04$; $M_{\mathrm{nest}} = 31.91 \to 32.35 / 33.10 / 33.89 / 33.93$; even a negative $r_{\mathrm{iso}}=-0.3$ gives $60.42 / 28.97$). At (c), all choices remain below 20 ($15.92\text{--}16.52$ for 1/3, $8.20\text{--}8.50$ for nested). Thus neglecting DR1–DR2 QSO correlation does **not** drive any conclusion.

**Proxy 5-bin `DR1_SF → DR2_BAO` (`arXiv:2411.12021` App. A + `DESI1.5` empirical $2\times 2$ cross-corr; omits BGS and Ly$\alpha$):**

| Column | $M_{\mathrm{DR1,SF}}$ (5 bins) | $M_{\mathrm{DR2,BAO}}$ (5 bins) | $M_{\mathrm{joint}}$ (indep.) | $M_{\mathrm{joint}}$ (`DESI1.5` emp.) |
|---|---:|---:|---:|---:|
| (a) Mixed | 3.48 | 18.63 | 491.74 | 89.74 |
| (b) +lensing | 6.19 | 122.07 | 5781.02 | 773.96 |
| (c) +lens+BAO | 2.44 | 5.84 | 107.18 | 23.42 |
| (d) CMB-only | 8.37 | 345.80 | 22319.52 | 2544.97 |

At (a), `sc_min_eig = 2.20e-5` (PSD), and 500 draws perturbing $R_{q2}$ by $\sigma_r=(1-r^2)/\sqrt{99}$ yield `[p05, p16, p50, p84, p95] = [38.3, 56.1, 99.0, 218.7, 356.8]`. Because `DR1_SF` is pre-recon $P(k)$ (itself giving $3.48$ at (a), with LRG2 $D_V/r_d = 15.6756 \pm 0.2761$ shifted $-0.2289$ relative to DR1 BAO $15.9045 \pm 0.1963$, i.e. $-1.17\,\sigma_{\mathrm{BAO}}$ or $-0.83\,\sigma_{\mathrm{SF}}$) and uses `LRG3` ($z=0.92$) paired with `LRG3+ELG1` ($z=0.934$), this is strictly a **proxy consistency check**, not a substitute for DR1-BAO $\times$ DR2-BAO.

---

## 6. Synthetic Phase-Matched LRG2-Like Mock BAO Experiment

### 6.1 Physical Model

We simulate LRG2 ($z=0.706$, flat Planck 2018 $\Lambda$CDM, Eisenstein–Hu 1998 linear/no-wiggle $P(k)$ normalized to $\sigma_8=0.8102$, $b=2.0$, $f=\Omega_m(z)^{0.545}=0.818$, $\Sigma_{\mathrm{FoG}}=3.5\,h^{-1}\mathrm{Mpc}$) on $V_2 = 3.6\times 10^9\,(h^{-1}\mathrm{Mpc})^3$, $n_2 = 5.0\times 10^{-4}\,(h/\mathrm{Mpc})^3$, $k \in [0.002, 2.0]\,h/\mathrm{Mpc}$, using the exact mode covariance of §2.3 transformed to bin-averaged $(\xi_0(s), \xi_2(s))$ ($\Delta s = 4\,h^{-1}\mathrm{Mpc}$, $s \in [50, 150]\,h^{-1}\mathrm{Mpc}$) plus the exact analytical Poisson-Poisson diagonal variance. Every mock pair is fitted with a `CubicSpline` AP-shifted $(\xi_0, \xi_2)$ template, exact WLS broadband marginalization ($a_0 + a_1/s + a_2/s^2$ per multipole), 3-start $\alpha_{\mathrm{AP}}$ guard, and weak positive-amplitude penalty ($B_0, B_2 \ge 0.1$). Every scenario is cross-checked against the exact linear-order **Fisher-sandwich** formula $C_{12} = F_1^{-1}(J_1^T C_1^{-1} C_{\xi,12} C_2^{-1} J_2) F_2^{-1}$.

### 6.2 Scenario Results (`n_k = 320, n_mu = 16`)

| Scenario | $n_{\mathrm{ok}}$ | $\sigma_{\mathrm{DR2}}$ Mock (Fisher) | $r_{\mathrm{iso}}$ Mock (F) | $r_{\mathrm{AP}}$ Mock (F) | Rel. Frob. (F): nest / $\alpha_1$ / sym | Noiseless $\Delta\alpha/\sigma_2$ | Mock $\Delta\alpha/\sigma_2 \pm \mathrm{SE}$ |
|---|---:|---|---|---|---|---|---|
| S1 Nested footprint ($f_V=0.52$) | 400/400 | [.0068, .0519] ([.0067, .0225]) | +.620 (+.721) | +.543 (+.721) | **.000 / .000 / .000** | [0, 0] | $[-.065, -.069]\pm[.060, .059]$ |
| S2 Thinned compl. ($n_1/n_2=0.45$) | 399/400 | [.0070, .0440] ([.0067, .0225]) | +.721 (+.775) | +.582 (+.791) | **.000** / .026 / .015 | [0, 0] | $[+.051, -.016]\pm[.044, .057]$ |
| S3 Hybrid + $s_{\min}\,50\to 60$ + NL | 400/400 | [.0068, .0544] ([.0069, .0234]) | +.606 (+.692) | +.417 (+.697) | .055 / .008 / .005 | **$[-.0005, -.0007]$** | $[-.026, +.032]\pm[.073, .066]$ |
| S4 Hybrid + $s_{\min}\,50\to 60$ lin | 400/400 | [.0070, .0500] ([.0067, .0225]) | +.635 (+.689) | +.526 (+.695) | **.000** / .011 / .006 | [0, 0] | $[+.039, -.067]\pm[.059, .062]$ |
| S5 Pre-DR1 vs post-DR2 | 396/400 | [.0069, .0466] ([.0068, .0231]) | **+.355** (+.416) | **+.186** (+.408) | .032 / .046 / .022 | $[-.0030, -.0015]$ | $[+.135, +.019]\pm[.124, .110]$ |
| S6 Same-DR1 pre vs post | 400/400 | [.0103, .0682] ([.0096, .0324]) | +.584 (+.684) | +.420 (+.666) | .146 / .056 / .028 | [0, 0] | $[+.036, +.131]\pm[.074, .064]$ |
| S7 Damping mismatch + NL | 400/400 | [.0076, .0537] ([.0069, .0234]) | +.536 (+.690) | +.374 (+.696) | .109 / .006 / .005 | $[-.0007, -.0003]$ | $[+.075, +.030]\pm[.068, .071]$ |

**Verification of $\sigma(\alpha_{\mathrm{AP}})$ mock vs Fisher (`results_diagnostics.json`):** At $V_2=3.6\times 10^9\,(h^{-1}\mathrm{Mpc})^3$ ($s\ge 50\,h^{-1}\mathrm{Mpc}$), the linear quadrupole BAO wiggle has S/N $= 1.425$ standalone ($1.372$ after $a_0+a_1/s+a_2/s^2$ broadband marginalization; $1.807$ conditional on $\xi_0$ in the full covariance), compared to monopole wiggle S/N $= 10.59$. Allowing $B_2$ to float down to $0.1$ creates a non-Gaussian wing that doubles $\sigma(\alpha_{\mathrm{AP}})$ ($0.0235 \to 0.050$) and reduces $r_{\mathrm{AP}}$ ($0.697 \to 0.42\text{--}0.48$ in `S3`; $0.408 \to 0.186$ in `S5`, closely paralleling `DESI1.5` LRG2's $r_{\mathrm{iso}}=+0.388, r_{\mathrm{AP}}=+0.121$). Fixing $B_0=B_2=1$ on `S3` (300 mocks, $C_{\mathrm{joint}}$ min eig $1.67\times 10^{-9}$) collapses mock results right onto Fisher: $\sigma_{\mathrm{DR1}}=[0.01071, 0.03706]$ (F: $[0.01060, 0.03560]$), $\sigma_{\mathrm{DR2}}=[0.00709, 0.02338]$ (F: $[0.00693, 0.02345]$), $r_{\mathrm{iso}}=0.671$ (F: $0.692$), $r_{\mathrm{AP}}=0.683$ (F: $0.697$).

### 6.3 Convergence Table on `S3` ($N_k, N_\mu, N_{\mathrm{mocks}}$)

| $(N_k, N_\mu, N_{\mathrm{mocks}})$ | $n_{\mathrm{ok}}$ | $\sigma_{\mathrm{DR2}}$ Mock (Fisher) | $r_{\mathrm{iso}}$ Mock (F) | $r_{\mathrm{AP}}$ Mock (F) | Noiseless $\Delta\alpha/\sigma_2$ |
|---|---:|---|---|---|---|
| (200, 12, 200) | 200/200 | [.00818, .04780] ([.00693, .02339]) | +.723 (+.692) | +.433 (+.697) | $[-.00042, -.00079]$ |
| (320, 16, 300) | 299/300 | [.00699, .05747] ([.00693, .02345]) | +.582 (+.692) | +.379 (+.697) | $[-.00049, -.00065]$ |
| (320, 16, 500) | 499/500 | [.00711, .05219] ([.00693, .02345]) | +.584 (+.692) | +.428 (+.697) | $[-.00049, -.00072]$ |
| (480, 20, 500) | 500/500 | [.00698, .05146] ([.00693, .02347]) | +.590 (+.692) | +.441 (+.697) | $[-.00050, -.00073]$ |
| (640, 24, 800) | 800/800 | [.00716, .05045] ([.00693, .02349]) | +.554 (+.692) | +.478 (+.697) | $[-.00048, -.00074]$ |

Fisher values and noiseless $s_{\min}$ offsets converge to $<0.3\%$ from $(200, 12)$ through $(640, 24)$; mock sampling fluctuations narrow as $N_{\mathrm{mocks}}^{-1/2}$.

---

## 7. Honest Scope: What Can and Cannot Be Determined Without DR2 Catalogs

**Established rigorously from public products:**
1. Exact reproduction of `arXiv:2607.28918v3`, plus quantification of the $-6.56\%$ $30\times 30$ `linspace` endpoint bias vs the continuous flat-prior box.
2. Exact DR1+DR2 combined e-values and PSD-feasible bounds across all four Planck 2018 columns (a)–(d) and both covariance products, including the exact strictly-nested $\Sigma_{12}=C_{2M}$ solution ($M_{\mathrm{nest}} \approx 0.94\,M_{\mathrm{DR2}}$), showing that the self-consistent `+lensing+BAO` column (c) stays below 20 under every tested model-free, nested, DESI-check, and per-bin model (released cov).
3. Exact proof that common-mode offsets fail to cancel in $M_{\mathrm{joint}}$, and that coherent offset tolerances remain $\le 0.035\,\sigma_{\mathrm{DR2}}$ even for CMB-only column (d) ($\le 0.011\,\sigma_{\mathrm{DR2}}$ for nested/DESI-check at (a)).
4. Empirical `DESI1.5` confirmation that QSO cross-covariance is harmless (`DESI1.5` raw: $+1.31\%$ to $+1.41\%$ across (a)–(d); $\sqrt{N_1/N_2}$: $+3.67\%$ to $+3.84\%$; nested/$\alpha_1=1/3$ at (a): $\le +6.49\%$) and that ELG2 disfavors the scalar $\alpha_1=1/3$ model in $98.7\%$ of mock-sampling draws at $\rho_{\mathrm{rec}}=0.80$ ($74.0\%$ at $0.70$).
5. Exact synthetic proof that pure nested/thinned geometry yields $\Sigma_{12}=C_2$, and that broadband-marginalized $s_{\min}: 50\to 60\,h^{-1}\mathrm{Mpc}$ shifts induce $|\Delta\alpha|/\sigma_{\mathrm{DR2}} \sim 5\text{--}7\times 10^{-4}$ (far below $b^*=0.016$).

**Cannot be determined without DESI's non-public DR2 catalogs and pipelines:**
- The true empirical DR1–DR2 post-reconstruction BAO cross-covariance (including `iron` vs `Loa` spectroscopic reduction, BGS $M_r < -21.35$ vs $-21.5$, `altmtl` fiber assignment, `IterativeFFT` shift-field noise, `RascalC` covariance tuning, Ly$\alpha$ DLA/BAL/metal/continuum updates, and revised systematic budgets).
- Whether DESI's actual relative DR1–DR2 pipeline offset satisfies the extreme $0.009\text{--}0.035\,\sigma_{\mathrm{DR2}}$ tolerance (for reference, DESI DR1 post-unblinding updates alone moved BAO fits by up to $0.6\,\sigma$).
- Therefore, **no outside analyst can certify the exact realized DR1+DR2 combined e-value**; only the model-free pre-registered weighted average (or DESI releasing phase-matched DR1+DR2 mock BAO fits) resolves PC-015572.

---

## 8. Weakest Step and Figures

**Weakest step:** In §5.2, the 3-block PSD bridge assumes $R_{1s} = \rho_{\mathrm{rec}} R_{11}^{1/2} R_{ss}^{1/2}$ with scalar $\rho_{\mathrm{rec}}$ and relies on 100-mock `DESI1.5` correlations ($\sigma_r \approx 0.10$); while ELG2 strongly disfavors $\alpha_1=1/3$ for $\rho_{\mathrm{rec}} \ge 0.80$, we did not directly measure $\rho_{\mathrm{rec}}$ from the 1000 public DR1 `EZmock` `bao-recsym` + `spectrum-poles` `.h5` files (running ShapeFit on 1000 `P(k)` spectra exceeds scope), so ELG2's tension with $\alpha_1=1/3$ is conditional on $\rho_{\mathrm{rec}}$. Second, in §6, the synthetic model is Gaussian+Poisson in $k$-space (no survey mask, fiber assignment, or nonlinear 3-point shift-field mode coupling).

Figures generated by `make_figures.py`:
- `figures/fig1_planck_and_models.png`: DR1+DR2 combined e-values across Planck columns (a)–(d) for released vs Table IV covariances.
- `figures/fig2_caps_and_offsets.png`: Canonical-correlation cap bounds, pipeline-offset tolerances $b^*$, and prior quadrature convergence.
- `figures/fig3_desi15_and_mocks.png`: `DESI1.5` 3-block PSD bridge intervals and synthetic mock vs Fisher cross-correlations.

---

## 9. References (all opened and read)

1. Kim, J., Mota, D. F., & Tamosiunas, A. (2026), *An E-value Reanalysis of DESI's Dynamical Dark Energy Signal*, `arXiv:2607.28918v3` (Oct 2026) and companion repository `https://github.com/jinyoungkim927/desi-evalue-paper`.
2. DESI Collaboration (2025), *DESI DR2 Results II: Measurements of Baryon Acoustic Oscillations and Cosmological Constraints*, `arXiv:2503.14738v3` (Table I, Sec. III.3.1, fn. 12, Table IV).
3. DESI Collaboration (2024), *DESI 2024 III: Baryon Acoustic Oscillations from Galaxies and Quasars*, `arXiv:2404.03000` (Table 2, DR1 tracer counts).
4. DESI Collaboration (2024), *DESI 2024 V: Full-Shape Galaxy Clustering from Galaxies and Quasars*, `arXiv:2411.12021` (App. A ShapeFit-only covariances).
5. Forero-Sánchez, D. et al. / DESI Collaboration (2026), *Cosmological constraints from a joint DESI DR1 Full-Shape and DR2 BAO*, `arXiv:2602.18761` (JCAP 2026) and companion repository `https://github.com/dforero0896/DESI1.5`.
6. Forero-Sánchez, D. et al. / DESI Collaboration (2026), *Cosmological constraints from the DESI DR1 Bispectrum Full-Shape and DR2 BAO*, `arXiv:2606.23936v3` (Dec 2026, Table 4 bootstrap cross-correlation errors).
7. Data servers inspected: `https://data.desi.lbl.gov/public/dr2/` (401), `https://data.desi.lbl.gov/doc/releases/`, `https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params/README.md`, `https://data.desi.lbl.gov/public/dr1/vac/dr1/full-shape-bao-clustering/v1.0/`, and `https://github.com/CobayaSampler/bao_data`.

---

## 10. Reproduction Command (1 CPU core, <3 GB RAM, fully offline from `submission/PC-015572/data/`)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-015572 \
  python3 submission/PC-015572/analyze_evalues.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-015572 \
  python3 submission/PC-015572/analyze_desi15_psd.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-015572 \
  python3 submission/PC-015572/synthetic_bao_mocks.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-015572 \
  python3 submission/PC-015572/run_diagnostics.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-015572 \
  python3 submission/PC-015572/make_figures.py
```

Total runtime on 1 CPU core: ~18 min (`analyze_evalues.py`: 488 s; `analyze_desi15_psd.py`: 4 s; `synthetic_bao_mocks.py`: 411 s; `run_diagnostics.py`: ~185 s; `make_figures.py`: 2 s). All small data files (`data/`, 10 KB) and output JSONs (`results_*.json`) are stored inside `submission/PC-015572/`.
