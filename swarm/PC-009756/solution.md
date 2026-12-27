# PC-009756: Predicting Catastrophic Shear Failure from a Precursor

## 1. Executive Summary and Scoped Claim

**Verdict recommendation:** `result` (scoped strictly to unnotched 2D athermal quasistatic simple shear in the two simulated models below; no claim of universality across 3D systems, thermal/finite-rate loading, or experiments).

We study both parts of PC-009756—(a) **specimen-by-specimen forecasting** of brittle shear-band failure strain $\gamma_f$ from unloaded or early-loading observables (strict out-of-sample cross-validation, zero leakage), and (b) **predicting the distribution $P(\gamma_f)$** across repeated specimens as annealing changes at controlled system size $L$—using two complementary 2D AQS models:

1. **2D lattice elastoplastic model (EPM)** matching Pollard & Fielding (*Phys. Rev. Research* **4**, 043037, 2022; `arXiv:2103.06782v2`), across $N \in \{64, 128, 256, 512\}$ ($N^2$ sites), Gaussian initial stress disorder $l_0 \in [0.025, 0.150]$, plus non-Gaussian Beta and Weibull threshold ensembles at $N=128$ ($250$–$400$ specimens per ensemble for $N \le 128$; $100$–$200$ for $N=256$; $60$ for $N=512$).
2. **2D swap-equilibrated polydisperse soft-disk glass** matching Ozawa, Berthier, Biroli & Tarjus (*Phys. Rev. Research* **4**, 023227, 2022; `arXiv:2102.05846v2`), at controlled $N=1024$ ($L=32$) across four finite-time swap-quenched preparation states $T_{\rm ini} \in \{0.035, 0.055, 0.075, 0.100\}$ ($n=30, 30, 30, 25$), with $\Delta\gamma$/`ftol` convergence tests and finite-size scaling at $N=2048$ ($n=12$ at $T_{\rm ini}=0.035, 0.075$) and $N=4096$ ($n=4$ at $T_{\rm ini}=0.035$).

**Main findings:**
- **Tested summary-feature forecasts lose skill across the weakest-link $\to$ cooperative-nucleation crossover, while the full unloaded stress field retains strong information.** In the 2D Gaussian EPM ($N=128, n=300$), held-out 5-fold CV $R^2$ of the unloaded weakest-site gap `x1_weakest` falls from $0.9891\,[0.9708, 0.9990]$ ($\rho = 1.000$, CRPS skill $+0.938$) at $l_0=0.025$ (where $f_{\rm 1st}=0.983$ of specimens fail on the first event) to $0.2474$ at $l_0=0.040$ ($f_{\rm 1st}=0.363$), $0.0917$ at $l_0=0.050$ ($f_{\rm 1st}=0.090$), and $0.0048$ at $l_0=0.060$ (where `min_w2` peaks at $0.0700\,[0.0141, 0.1211]$, `all_unloaded_ridge` gives $0.0819\,[-0.0166, 0.1646]$, and `early_g1+0.02` gives $0.1295\,[0.0199, 0.2191]$ on $n=181$ surviving specimens). Across **all 10 originally tested unloaded and early-loading regression models** in `results/epm_forecast_deep.csv` (`x1_weakest`, `min_w2`, `min_w4`, `min_w8`, `min_line`, `all_unloaded_ridge`, `all_unloaded_hgbr`, `early_g1+0.01`, `early_g1+0.02`, `early_g1+0.05`) for $l_0 \in [0.075, 0.150]$ ($f_{\rm 1st}=0.000$, mean pre-failure events $20.3$–$928.6$), held-out 5-fold CV $R^2$ is $\le 0.0952$: the two highest point estimates are $0.0952\,[-0.0654, +0.2500]$ for `early_g1+0.05` ($l_0=0.075, n=108$) and $0.0608\,[-0.0002, +0.1227]$ for unloaded `min_line` ($l_0=0.125, n=300$, which under exact force balance `init_bal=1` equals the uniform zero-mode mean `gap_mean` identically and drops to $R^2=-0.0006$ once `gap_mean - 1` is subtracted), all remaining models give $R^2 \le 0.0471$, and **every 95% bootstrap CI among all 50 (model, $l_0$) pairs includes zero**. Crucially, this breakdown is **limited to those tested summary features and regression models**, not an information-theoretic loss of predictability in the full unloaded stress field: re-running the exact same initial fields with independent post-yield random draws (`epm2d_replay.c`, `results/epm_replay_forecast.csv`) as a parameter-free forecast gives $R^2_{\rm rerun} = 0.9382\,[0.9146, 0.9550]$ at $l_0=0.060$, $0.8931\,[0.8542, 0.9228]$ at $l_0=0.075$, $0.7933$ at $l_0=0.090$, and $0.7151$ at $l_0=0.100$ (Pearson $r = 0.969\text{–}0.853$, estimating Bayes-optimal $R^2_{\rm Bayes}$; deterministic $l_w=0$ replay $R^2_{\rm det0} = 0.910\text{–}0.786$), eroding strongly only at $l_0=0.125$ ($r=0.562$, unshrunk $R^2_{\rm rerun}=0.0228$) and $l_0=0.150$ (brittle/ductile branching, $r=-0.018$), and degrading smoothly with increasing post-yield noise amplitude $l_w$ (`results/epm_replay_lw_sweep.csv`). Moreover, a strictly unloaded static Eshelby-nucleus diagnostic (`epm2d_unloaded_nuclei.c`, `results/epm_unloaded_nuclei_forecast.csv`, zero pre-failure rearrangements) already lifts 5-fold CV $R^2$ to $+0.3510\,[+0.2076, +0.4739]$ at $l_0=0.060$ (`g2d_span`) and $+0.3516\,[+0.2316, +0.4771]$ at $l_0=0.075$ (`g1d_k4`) before falling to $+0.0770$ at $l_0=0.090$ and $+0.0370$ at $l_0=0.100$—decomposing full-field predictability into static Eshelby nuclei ($l_0 \le 0.075$) plus cumulative pre-failure Eshelby stress redistribution ($l_0 = 0.040\text{–}0.100$). The linear-Gaussian MI upper bounds in `results/epm_forecast_deep.csv` ($\le 0.1438$ nats overall, $\le 0.0655$ nats for `min_line`, $\le 0.0586$ nats for `all_unloaded_ridge`, $\le 0.0088$ nats for `x1_weakest` for $l_0 \ge 0.075$) bound **only those 10 tested models**, not the full 2D stress field.
- **Zero-free-parameter analytical prediction of $P(\gamma_f)$ across annealing and size in the 2D Gaussian EPM (`PF_corr_2ax`, `PF_corr_2ax_S`).** Extending Pollard & Fielding Eqs. (28)–(33) with exact divergence-free force-balance initial stress autocorrelation $C(r)/C(0) = \mathrm{IFFT}[G^2](r)/\mathrm{IFFT}[G^2](0)$ (negative along the shear-band axes: $C(0,1)/C(0) = -0.19128$, $C(0,2)/C(0) = -0.17254$ at $N=128$) and two-axis Eshelby quadrupole union $r_{2\rm ax} = 1 - (1 - r_{1\rm ax})^2$ (plus optional self-consistent pre-failure stress loss $\Sigma(\gamma) + F_X(\Sigma(\gamma)) = \gamma$ in `PF_corr_2ax_S`, fixing the printed $\sum \to \prod$ typo in Eq. 31, starting $n \ge 1$, and conditioning on pre-trigger survival):
  - **Cutoff-converged regime ($l_0 \le 0.075$, 16 Gaussian ensembles):** `PF_corr_2ax` achieves mean **$\mathrm{KS} = 0.1071$, $W_1 = 0.00109$, $\mathrm{NLL} = -3.795$, $\mathrm{CRPS} = 0.00316$**, and `PF_corr_2ax_S` achieves **$\mathrm{KS} = 0.1155$, $W_1 = 0.00124$, $\mathrm{NLL} = -3.785$, $\mathrm{CRPS} = 0.00318$** (note `PF_corr_2ax` slightly edges `PF_corr_2ax_S` here), vs. weakest-link `WL_r1` ($\mathrm{KS}=0.6005$), corrected `PF_eq33_M2` ($\mathrm{KS}=0.2975$), literal `PF_eq29_lit` ($\mathrm{KS}=0.3496$), and the 3-parameter in-sample Weibull ceiling ($\mathrm{KS}=0.0428, \mathrm{CRPS}=0.00309$).
  - **Fixed-truncation single-pass extension ($l_0 \le 0.125$, 21 ensembles, $M=8, N_{\rm ev}=24$):** `PF_corr_2ax_S` maintains mean $\mathrm{KS} = 0.1282, W_1 = 0.00155, \mathrm{NLL} = -3.748, \mathrm{CRPS} = 0.00325$ (vs. `WL_r1` `0.6956`, `PF_eq33_M2` `0.4142`, `PF_eq29_lit` `0.4755`; excluding $N=64, l_0=0.100$ where 3-parameter Weibull MLE misfits, `CRPS` is `0.00318` vs. Weibull `0.00306`). However, for $l_0 \ge 0.100$, the single-pass boost saturates at $s_\infty^{(1)} = \frac{1}{2}|E(0,0)| = 0.285395$, so `PF_corr_2ax_S` **is not converged as $N_{\rm ev} \to \infty$** (drifting to `KS = 0.388` at $l_0=0.100$ and `0.708` at $l_0=0.125$ by $N_{\rm ev}=200$; see §5.2).
  - **Error-cancellation diagnosis:** Literal Eq. (29)'s index shift $E(m+n')$ systematically *overshoots* $\langle\gamma_f\rangle$ while corrected `PF_eq33_M2` systematically *undershoots*, canceling against omitted autocorrelation/two-axis/pre-failure-stress physics.
- **Sharp negative/null results in the 2D atomistic glass (`N=1024`, $L=32$).** All tested brittle samples ($100\%$) fail via an abrupt stress drop ($\langle\Delta\sigma_f\rangle = 0.1937 \to 0.1111$ from $T_{\rm ini}=0.035$ to $0.100$), while the delay $\langle\gamma_f - \gamma_{\rm first}\rangle$ nearly triples ($0.0211 \to 0.0564$). Residual initial shear stress trivially shifts $\gamma_{\rm peak}$ at deep annealing ($\rho(\sigma_0, \gamma_{\rm peak}) = -0.415, p=0.0225$ at $T_{\rm ini}=0.035$; $-0.487, p=0.0063$ at $T_{\rm ini}=0.055$), and finite-$N$ polydisperse diameter-draw fluctuations $\phi_{\rm eff}$ strongly correlate with $G_0$ ($\rho = +0.765\text{ to }+0.913$) and $e_0$ ($\rho = +0.939\text{ to }+0.975$). Beyond those trivial bulk/preload effects, **no tested unloaded observable** (lowest Hessian eigenmodes $\lambda_1$, exact analytical cubic fold strain $\gamma_{\rm fold,min}$, coarse-grained fields, frozen-shell Patinet local yield strains $R_p=4.0$) **or causal early-loading observable** (early microplastic activity, first-event screening $\kappa_e^2$, Mäkinen plastic-strain fits) beats the null on held-out 5-fold CV for $\gamma_f$ ($R^2 \le 0.0690$, all 95% CIs straddling $0$). For $P(\gamma_f \mid T_{\rm ini})$, uncalibrated Patinet weakest-link/PF predictions overpredict $\langle\gamma_f\rangle$ by $+0.017\text{ to }+0.049$ due to the frozen shell elevating local yield strains ($\langle\gamma_y^{\rm pat}\rangle \approx 0.19\text{–}0.21$), and leave-one-$T_{\rm ini}$-out scaled models (`Patinet_WL_scaled_LOTO`, `Gauss_from_e0_LOTO`) fail to outperform the pooled null (`Null_pooled_LOTO` $\mathrm{KS}=0.176\text{–}0.239$) because $\langle\gamma_f\rangle$ stays nearly flat ($0.0865\text{–}0.0929$) while $\mathrm{std}(\gamma_f)$ broadens ($0.0130 \to 0.0198$). Furthermore, early-loading Mäkinen fits ($\gamma \le 0.04$) systematically overpredict brittle $\gamma_{\rm peak}$ by $+0.0425\text{ to }+0.0512$ with non-significant specimen-by-specimen rank correlation ($p \ge 0.116$), and Fu et al.'s screening parameter $\kappa_e^2$ at the first microplastic event is $1.61\text{–}1.85\times$ larger than at the shear band with null correlation to $\gamma_f$ ($p \ge 0.157$).

---

## 2. Prior-Art Audit (Opened Primary Sources Only)

All cited papers below were downloaded and inspected directly before summarizing:

| Paper | Key result | Relation to `still_open` |
| --- | --- | --- |
| Pollard & Fielding, *PRR* **4**, 043037 (2022), `arXiv:2103.06782v2` | Minimal 2D lattice EPM; derives Eqs. (28)–(33) for $P_{\rm cumul}(\gamma_f)$ in strong Gaussian annealing. | Contains printed $\sum \to \prod$ typo in Eq. (31), $n=0$ lower limit in Eq. (33), shifted $E(m+n')$ in Eq. (29), and omits force-balance stress autocorrelation, two-axis union, survival denominator, and $\Sigma(\gamma)$. Does not test CV forecasting or atomistic glasses. |
| Mäkinen, Parmar, Bonfanti & Alava (2025), `arXiv:2507.04271v1` | Fits early plastic strain $\gamma_p = A \gamma^\alpha e^{\gamma/\gamma_0}$ to extrapolate yield in ductile metallic glass simulations. | Ductile regime only; here we test it directly in the brittle atomistic glass and find $+0.0425\text{ to }+0.0512$ bias on $\gamma_{\rm peak}$ and null specimen-by-specimen correlation. |
| Kumar & Procaccia (2026), `arXiv:2602.10677v2` / `doi:10.1073/pnas.2607028123` | Analytic nonlinear screened-elasticity theory of shear-band instability and displacement profile. | Predicts a critical accumulated stress criterion, not unloaded/early forecasting of specimen-by-specimen $\gamma_f$ or $P(\gamma_f)$. |
| Fu, Jin, Kumar & Procaccia (2026), `arXiv:2606.08540v2` | Tests screened soft-mode shear-band instability in 2D AQS simulations. | Infers screening parameters post hoc from the largest stress drop; here we measure $\kappa_e^2$ at the *first* microplastic event and find it is $1.61\text{–}1.85\times$ larger than at the shear band and uncorrelated with $\gamma_f$. |
| Pingua, Rautela, Chatterjee, Karmakar, Chaudhuri & Sengupta (2025), `arXiv:2506.17129` | Reports early localized cascading events in silica and metallic glass AQS simulations. | Studies cascade likelihood vs. ductility/preparation; does not forecast $\gamma_f$ or $P(\gamma_f)$. |
| Divoux et al., *Soft Matter* **20**, 6868 (2024), `arXiv:2312.14278v1` | Review of ductile-to-brittle transition and yielding open questions. | Survey; confirms failure forecasting and $P(\gamma_f)$ remain open. |
| Ozawa, Berthier, Biroli & Tarjus, *PRR* **4**, 023227 (2022), `arXiv:2102.05846v2` | Atomistic 2D polydisperse soft-disk glass with extrinsically seeded soft spots; studies mean yielding vs. $T_{\rm ini}$ and disorder. | Uses seeded soft spots rather than unnotched specimen-by-specimen forecasting of $P(\gamma_f)$. |
| Richard, Rainone & Lerner (2021), `arXiv:2104.02441v1` | Finite-size study of macroscopic discontinuous stress drops vs. mechanical disorder $\chi$ in AQS structural glasses. | Studies thermodynamic-limit drop existence, not precursor forecasting or $P(\gamma_f)$. |

---

## 3. Models and Numerical Verification

### 3.1 2D Lattice Elastoplastic Model (`epm2d.c`, `epm2d_r_probe.c`)
- Square periodic lattice $N \times N$ ($N \in \{64, 128, 256, 512\}$), continuum-wavevector Fourier Eshelby propagator:
  $$G(\mathbf{q}) = -\frac{4 q_x^2 q_y^2}{(q_x^2 + q_y^2)^2} \quad (\mathbf{q} \neq 0), \qquad G(\mathbf{0}) = 0.$$
- **Initial conditions:** Gaussian (`dist=0`, $l_{\rm raw} \sim \mathcal{N}(0, l_0^2)$, $l_c = 1$), Beta (`dist=1`, $l_{\rm raw} = 2B-1$, $B \sim \mathrm{Beta}(\alpha,\alpha)$, $\alpha = \frac{1}{2}(l_0^{-2}-1)$, $l_c = 1$), and Weibull thresholds (`dist=2`, $l=0$, $l_c \sim \mathrm{Weibull}(k,\lambda)$ with std $l_0$ and mean $1$).
- **Exact initial force balance (`init_bal=1`):** For `dist != 2`, Fourier modes $\mathbf{q} \neq 0$ are projected via $\hat{l}_{\rm bal}(\mathbf{q}) = -G(\mathbf{q})\hat{l}_{\rm raw}(\mathbf{q})$ (preserving the $\mathbf{q}=0$ mode), giving exact divergence-free initial force balance and effective site standard deviation $\sigma_{\rm eff} = l_0\sqrt{C(0)}$, where $C(0) = \mathrm{IFFT}[G^2](0,0)$.
- **Extremal AQS driving:** Advance uniformly by $\Delta\gamma = \min_i (l_{c,i} - l_i)$. Yielded sites relax to $l_{\rm new} \sim \mathcal{N}(0, l_w^2)$ with $l_w = 0.02$ (or $l_{\rm new}=0$ and post-yield Weibull threshold with $l_0=0.5$ for `dist=2`), redistributing stress drop $\Delta l$ via hybrid direct real-space ($n_a \le 4$) or radix-2 2D FFT ($n_a > 4$) propagation with uniform zero-mean subtraction.
- **Eshelby kernel and force-balance autocorrelation check** (`verify_checks.py` Check 1):

| $N$ | $E(0,0)$ | $E(0,1)$ | $\mathrm{var\_fac}=C(0)$ | $C(0,1)/C(0)$ | $C(0,2)/C(0)$ | $C(0,3)/C(0)$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 128 | $-0.57070$ | $+0.07908$ | $0.45203$ | $-0.19128$ | $-0.17254$ | $-0.03081$ |
| 256 | $-0.57077$ | $+0.07902$ | $0.45206$ | $-0.19127$ | $-0.17250$ | $-0.03080$ |
| 512 | $-0.57079$ | $+0.07901$ | $0.45206$ | $-0.19127$ | $-0.17248$ | $-0.03079$ |

### 3.2 2D Swap-Equilibrated Soft-Disk Glass (`glass2d.c`, `analyze_glass_modes.py`)
- Exact Ozawa–Berthier–Biroli–Tarjus model (`arXiv:2102.05846v2`): $f(d) = A d^{-3}$, $d_{\min}/d_{\max} = 0.449$, $d_{\min} = 0.7245$, $\rho = 1$, non-additivity $\epsilon_{\rm NA} = 0.2$, $r^{-12}$ potential with $C^2$ cutoff at $r_c = 1.25\,d_{ij}$ ($C_0=-28 x_c^{-12}, C_1=48 x_c^{-14}, C_2=-21 x_c^{-16}$).
- Swap Monte Carlo ($P_{\rm swap} = 0.2$), Lees-Edwards PBC with cell list + Verlet neighbor list, FIRE 2.0 energy minimization ($\Delta t = 0.02, \Delta t_{\max} = 0.055, \alpha_0 = 0.25$).
- Local yield probe (Patinet–Vandembroucq–Falk style frozen-matrix shell): radius $R_p = 4.0$ on a $4\times 4$ grid ($\Delta\gamma_p = 0.002, \gamma_{\max,p} = 0.25$), computing patch virial $\tau_y$ over mobile–mobile plus half mobile–frozen pairs.
- Primary brittle failure strain `gam_f`: largest stress drop occurring with $\gamma \le 0.125$ and $\sigma_{\rm prev} \ge 0.75\,\sigma_{\rm peak}$ (preventing selection of late post-yield stick-slip); also records `gam_peak`, `gam_drop03`, `gam_drop05`, `gam_first_ev`.
- **Implementation verification:**
  - Cell-list vs. brute force at $\gamma = 0.37$: $\Delta U = 0.000$, $\Delta\sigma = 0.000$, $\Delta G_B = 0.000$, $\Delta f_{\max} = 1.421\times 10^{-14}$.
  - Central finite-difference force & stress checks: force error $9.109\times 10^{-9}$, stress error $3.100\times 10^{-10}$.
  - Exact sparse Hessian analytical cubic coefficient $\kappa_3$ vs. FD: relative error $6.718\times 10^{-9}$; force-response vector $\Xi$ vs. FD: max error $2.874\times 10^{-7}$.
- **Equilibration caveat (reported honestly):** In un-staged direct swap MC tests at $N=1024$ (`seed=101`), inherent-structure energy drifted as $e_{\rm IS} = 0.1617 \to 0.1586 \to 0.1541$ at $T=0.035$ and $0.1778 \to 0.1755$ at $T=0.075$ with increasing sweep count. Thus `Tini=0.035` (`sw=4000`) is a deeply annealed **finite-time swap-quenched** state (not proven fully equilibrated at $T=0.035$), so we index ensembles directly by measured $e_0$ and $G_0$ as well as $T_{\rm ini}$.

---

## 4. Derivation of `PF_corr_2ax_S` (Zero-Free-Parameter Extension of PRR 4, 043037)

Starting from Pollard & Fielding's shear-band nucleation hazard integral (Eq. 28 of `arXiv:2103.06782v2`),
$$P_{\rm cumul}(\gamma) = 1 - \exp\!\left[-N^2 \int_0^\gamma r(g')\,f_{\rm eff}(g')\,dg'\right],$$
we incorporate four exact corrections/ingredients (`pf_corr_theory.py`), introducing **zero free parameters**:

1. **Eq. (31) typo fix, $n \ge 1$, and survival denominator:** The printed sum $\sum_m (1-p_{n,m})^2$ in Eq. (31) is corrected to the product $\prod_{m=1}^M (1-p_{n,m})^2$ (probability that none of the $M$ neighbors on either side yields); the cascade product starts at $n=1$ (after the trigger yields); the boost after $n$ contiguous events is $B_{n,m} = \sum_{j=0}^{n-1} E(0, m+j)$ (not the shifted $E(m+n')$ of literal Eq. 29); and $p_{n,m}$ conditions on neighbor $m$ not having yielded prior to the trigger.
2. **Exact force-balance initial stress autocorrelation:** Because $\hat{l}_{\rm bal}(\mathbf{q}) = -G(\mathbf{q})\hat{l}_{\rm raw}(\mathbf{q})$, the Gaussian initial stress field has normalized spatial autocorrelation $\rho_m = C(0,m)/C(0) = \mathrm{IFFT}[G^2](0,m)/\mathrm{IFFT}[G^2](0,0)$, which is **negative** along the shear-band axes ($\rho_1 = -0.19128, \rho_2 = -0.17254, \rho_3 = -0.03081$ at $N=128$). Conditioned on the triggering site having $l(0) = 1 - \Sigma(\gamma)$, neighbor $m$ starts at
   $$l_m \mid l(0) \sim \mathcal{N}\!\left(\mu_m, \sigma_m^2\right), \quad \mu_m = \rho_m (1-\Sigma), \quad \sigma_m = \sigma_{\rm eff}\sqrt{1 - \rho_m^2},$$
   giving
   $$p_{n,m} = \frac{\Phi\!\left(\frac{1-\Sigma-\mu_m}{\sigma_m}\right) - \Phi\!\left(\frac{1-\Sigma-B_{n,m}-\mu_m}{\sigma_m}\right)}{\Phi\!\left(\frac{1-\Sigma-\mu_m}{\sigma_m}\right)}.$$
   Because $\mu_m < 0$, neighbors of a soft site are systematically *stronger* than average, suppressing premature shear-band runaway.
3. **Two-axis Eshelby quadrupole union:** Since $E(x,y)$ boosts positively along both the $x$ and $y$ axes, taking independent nucleation opportunities along the two orthogonal axes gives $r_{2\rm ax}(\gamma) = 1 - (1 - r_{1\rm ax}(\gamma))^2$.
4. **Self-consistent pre-failure stress loss:** Neglecting $O(l_w)$ residual post-yield stress, mean stress follows $\Sigma(\gamma) + F_X(\Sigma(\gamma)) = \gamma$ with $X = 1 - l(0) \sim \mathcal{N}(1, \sigma_{\rm eff}^2)$. Differentiating gives $\frac{d\Sigma}{d\gamma} = \frac{1}{1 + f_X(\Sigma)}$, so $f_{\rm eff}(\gamma) = f_X(\Sigma(\gamma)) / [1 + f_X(\Sigma(\gamma))]$.

**Known analytical approximations:** One-point conditioning on site $0$ only (omitting multi-site conditioning along the growing $n$-site line), contiguous-line events only (omitting non-contiguous skipping), independent $x$/$y$ axes, and unit pre-failure drop $\Delta l = 1$.

For non-Gaussian Beta initial fields (`N=128`), we also evaluate a **Gaussian-copula extension** (`PF_corr_2ax_S_copula`) mapping the empirical post-balance marginal CDF of sample $0$ to normal scores while retaining $\rho_m = C(0,m)/C(0)$.

---

## 5. Results: Part I — 2D Lattice EPM

### 5.1 Tested Summary-Feature Forecasts vs. Full-Field Replay (`N=128`, Gaussian)

#### Tested unloaded and early-loading regression models (strict 5-fold CV)
From `results/epm_forecast_deep.csv`, we evaluate all 10 tested feature/model combinations: 7 unloaded models computed strictly from the initial gap field (`x1_weakest`, `min_w2`, `min_w4`, `min_w8`, `min_line`, 13-feature `all_unloaded_ridge`, 13-feature `all_unloaded_hgbr`) and 3 causal early-loading Ridge models conditioned on specimens surviving past $\gamma_1 + \delta$ (`early_g1+0.01`, `early_g1+0.02`, `early_g1+0.05`, requiring $n \ge 35$ surviving specimens). Table 5.1a reports all 10 models across $l_0 \in [0.025, 0.150]$:

| $l_0$ | $n$ | $\langle\gamma_f\rangle \pm \mathrm{std}$ | $f_{\rm 1st}$ | $\langle n_{\rm pre}\rangle$ | `x1_weakest` $R^2$ [95% CI] | `min_w2` $R^2$ | `min_w4` / `min_w8` $R^2$ | `min_line` $R^2$ [95% CI] | `all_unloaded_ridge` / `hgbr` $R^2$ | `early_g1+0.01` $R^2$ ($n$) | `early_g1+0.02` $R^2$ ($n$) | `early_g1+0.05` $R^2$ [95% CI] ($n$) |
| --- | ---: | --- | ---: | ---: | --- | ---: | --- | --- | --- | --- | --- | --- |
| 0.025 | 300 | $0.93328 \pm 0.00522$ | 0.983 | 0.02 | **+0.9891** [+0.9708, +0.9990] | +0.0060 | −0.0061 / +0.0001 | −0.0028 [−0.0094, +0.0031] | +0.9883 / +0.9350 | — | — | — |
| 0.040 | 300 | $0.89887 \pm 0.00577$ | 0.363 | 1.02 | +0.2474 [+0.1326, +0.3362] | +0.0455 | −0.0026 / −0.0076 | +0.0045 [−0.0274, +0.0337] | +0.2731 / +0.3231 | +0.3781 (70) | — | — |
| 0.050 | 300 | $0.88016 \pm 0.00605$ | 0.090 | 3.08 | +0.0917 [+0.0268, +0.1479] | +0.0391 | +0.0008 / −0.0100 | +0.0090 [−0.0130, +0.0311] | +0.1512 / +0.1333 | +0.2325 (179) | +0.2246 (74) | — |
| 0.060 | 300 | $0.86457 \pm 0.00616$ | 0.023 | 7.21 | +0.0048 [−0.0220, +0.0293] | **+0.0700** | +0.0075 / −0.0068 | +0.0071 [−0.0311, +0.0455] | +0.0819 / +0.0652 | +0.0693 (265) | +0.1295 (181) | — |
| 0.075 | 300 | $0.84506 \pm 0.00648$ | 0.000 | 20.32 | −0.0060 [−0.0176, +0.0042] | +0.0456 | +0.0243 / −0.0005 | +0.0066 [−0.0321, +0.0413] | +0.0352 / +0.0100 | +0.0471 (298) | +0.0150 (289) | +0.0952 [−0.0654, +0.2500] (108) |
| 0.090 | 300 | $0.82890 \pm 0.00609$ | 0.000 | 45.35 | −0.0055 [−0.0188, +0.0075] | +0.0146 | −0.0081 / +0.0161 | +0.0249 [−0.0061, +0.0535] | −0.0025 / −0.0514 | −0.0066 (300) | −0.0078 (300) | +0.0174 [−0.0390, +0.0631] (248) |
| 0.100 | 300 | $0.82145 \pm 0.00543$ | 0.000 | 83.88 | +0.0041 [−0.0090, +0.0174] | −0.0025 | +0.0037 / +0.0020 | +0.0225 [−0.0137, +0.0563] | −0.0171 / −0.0296 | +0.0030 (300) | +0.0082 (300) | −0.0261 [−0.0653, +0.0075] (297) |
| 0.125 | 300 | $0.81120 \pm 0.00555$ | 0.000 | 268.36 | −0.0069 [−0.0138, +0.0004] | −0.0039 | −0.0058 / −0.0190 | +0.0608 [−0.0002, +0.1227] | +0.0227 / +0.0243 | −0.0268 (300) | −0.0183 (300) | −0.0289 [−0.0461, −0.0142] (300) |
| 0.150 | 150 | $0.82949 \pm 0.06822$ | 0.000 | 928.61 | −0.0322 [−0.0719, −0.0126] | +0.0000 | −0.0250 / −0.0262 | −0.0245 [−0.0600, −0.0003] | −0.1310 / −0.1187 | −0.0560 (150) | −0.0615 (150) | −0.0783 [−0.3195, −0.0280] (150) |

Key observations across all 10 tested models for $l_0 \in [0.075, 0.150]$:
- Across all 50 (model, $l_0$) evaluations in $l_0 \in [0.075, 0.150]$, the two highest CV $R^2$ point estimates are **`early_g1+0.05` at $l_0=0.075$** ($R^2 = +0.0952\,[-0.0654, +0.2500]$, $\rho=+0.305, p=0.0013$, evaluated on the $n=108/300$ specimens surviving past $\gamma_1 + 0.05$, where survival conditioning imposes $\gamma_f > \gamma_1 + 0.05$ and links $\gamma_f$ to $\gamma_1$ and cumulative events `np_g1p05`) and **`min_line` at $l_0=0.125$** ($R^2 = +0.0608\,[-0.0002, +0.1227]$, $\rho=+0.247, p=1.57\times 10^{-5}$, $n=300$). All other tested models give $R^2 \le 0.0471$, and **all 50 bootstrap 95% CIs on $R^2$ straddle or fall below zero** ($\max R^2_{\rm lo} = -0.00018$).
- **Physical origin of the `min_line` signal:** Under exact initial force balance (`init_bal=1`), $G(q_x, 0) = G(0, q_y) = 0$, so every horizontal row mean and vertical column mean of the initial gap field equals the global mean `gap_mean` $= 1 - \bar{l}_0$ identically ($\max|\text{min\_line\_mean} - \text{gap\_mean}| = 0.00$; `verify_checks.py` Check 6). Because a uniform initial stress offset $\bar{l}_0 \sim \mathcal{N}(0, l_0^2/N^2)$ shifts the entire loading trajectory uniformly by $-\bar{l}_0$, `min_line` simply tracks this trivial zero-mode preload offset (expected variance fraction $(l_0/N)^2/\mathrm{Var}(\gamma_f) = 0.008, 0.013, 0.021, 0.031$ at $l_0 = 0.075, 0.090, 0.100, 0.125$). Subtracting the uniform offset ($\tilde{\gamma}_f = \gamma_f - (\text{gap\_mean} - 1)$) collapses `min_line` CV $R^2$ from $+0.0249, +0.0225, +0.0608$ to $+0.0011, -0.0011, -0.0006$ at $l_0 = 0.090, 0.100, 0.125$ (and drops `all_unloaded_ridge` at $l_0=0.125$ from $+0.0227$ to $-0.0420$).
- **Scope of linear-Gaussian MI upper bounds:** The column `mi_gauss_ub_nats` $= -\frac{1}{2}\ln(1 - \max(0, R^2_{\rm hi}))$ in `results/epm_forecast_deep.csv` bounds **only the specific regression models tested** ($\le 0.1438$ nats for `early_g1+0.05`, $\le 0.0655$ nats for `min_line`, $\le 0.0586$ nats for `all_unloaded_ridge`, $\le 0.0088$ nats for `x1_weakest` at $l_0 \ge 0.075$), NOT the mutual information between the full 2D unloaded stress field and $\gamma_f$.

#### Full unloaded stress-field predictability: independent post-yield replay & static Eshelby-nucleus decomposition
To separate (i) failure of our 10 originally tested summary-feature models from (ii) static unloaded Eshelby-nucleus structure, (iii) cumulative pre-failure plastic stress redistribution, and (iv) post-yield stochasticity ($l_{\rm new} \sim \mathcal{N}(0, l_w^2)$ with $l_w = 0.02$), we ran two complementary diagnostics on the **exact same initial stress fields**:
1. **Independent post-yield replay (`epm2d_replay.c`, `results/epm_replay_forecast.csv`):** Re-running the full AQS trajectory with independent post-yield random draws (`post_seed_offset = 1000000`, verified bit-for-bit `max_diff = 0` on the original RNG stream) and with deterministic zero-noise relaxation (`lw = 0`). Using the independent re-run $\gamma_f^{\rm rerun}$ directly as a parameter-free forecast of $\gamma_f$ gives $R^2_{\rm rerun} = 1 - \sum(\gamma_f - \gamma_f^{\rm rerun})^2 / \sum(\gamma_f - \bar{\gamma}_f)^2$. By the law of total variance for two conditionally i.i.d. trajectories given $l_{\rm init}$, the Bayes-optimal full-field predictability is $R^2_{\rm Bayes} = 1 - \frac{\mathbb{E}[\mathrm{Var}(\gamma_f \mid l_{\rm init})]}{\mathrm{Var}(\gamma_f)} = \mathrm{Corr}(\gamma_f, \gamma_f^{\rm rerun}) \approx \frac{1}{2}(1 + R^2_{\rm rerun})$.
2. **Strictly unloaded single-seed Eshelby-nucleus precursors (`epm2d_unloaded_nuclei.c`, `results/epm_unloaded_nuclei_forecast.csv`):** With **zero pre-failure rearrangements**, scan candidate trigger sites in ascending unloaded gap order on the undisturbed initial field and record the smallest strain $\gamma_0$ at which a single deterministic event triggers a 1D-line Eshelby cascade of size $\ge 4$ (`g1d_k4`) or a 2D undisturbed single-seed spanning cascade (`g2d_span`), evaluated via strict 5-fold CV.

| $l_0$ | $n$ | $\langle n_{\rm pre}\rangle$ | Best 10-model CV $R^2$ | Unloaded `g1d_k4` CV $R^2$ [95% CI] | Unloaded `g2d_span` CV $R^2$ [95% CI] (bias) | Direct re-run $R^2_{\rm rerun}$ [95% CI] | Pearson $r$ ($R^2_{\rm Bayes}$) | Det. $l_w=0$ $R^2_{\rm det0}$ |
| --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: |
| 0.025 | 300 | 0.02 | +0.9891 | +0.9359 [+0.8531, +0.9930] | +0.9359 [+0.8531, +0.9930] (+0.0001) | **+0.9963** [+0.9919, +0.9994] | +0.9983 (0.9982) | +0.9988 |
| 0.040 | 300 | 1.02 | +0.3781 | **+0.4525** [+0.2922, +0.6108] | +0.4352 [+0.2806, +0.5955] (+0.0018) | **+0.9615** [+0.9448, +0.9750] | +0.9807 (0.9808) | +0.9825 |
| 0.050 | 300 | 3.08 | +0.2325 | **+0.4588** [+0.3172, +0.5827] | +0.4585 [+0.3160, +0.5806] (+0.0028) | **+0.9507** [+0.9291, +0.9656] | +0.9753 (0.9754) | +0.9730 |
| 0.060 | 300 | 7.21 | +0.1295 | +0.3024 [+0.1568, +0.4286] | **+0.3510** [+0.2076, +0.4739] (+0.0033) | **+0.9382** [+0.9146, +0.9550] | +0.9691 (0.9691) | +0.9098 |
| 0.075 | 300 | 20.32 | +0.0952 | **+0.3516** [+0.2316, +0.4771] | +0.3046 [+0.1945, +0.4100] (+0.0034) | **+0.8931** [+0.8542, +0.9228] | +0.9471 (0.9466) | +0.9521 |
| 0.090 | 300 | 45.35 | +0.0249 | +0.0657 [+0.0075, +0.1217] | +0.0770 [+0.0091, +0.1445] (+0.0044) | **+0.7933** [+0.7260, +0.8488] | +0.8970 (0.8967) | +0.9040 |
| 0.100 | 300 | 83.88 | +0.0225 | +0.0031 [−0.0135, +0.0184] | +0.0370 [−0.0076, +0.0847] (+0.0026) | **+0.7151** [+0.6038, +0.8054] | +0.8530 (0.8575) | +0.7858 |
| 0.125 | 300 | 268.36 | +0.0608 | −0.0074 [−0.0145, −0.0015] | +0.0066 [−0.0204, +0.0337] (−0.0048) | +0.0228 [−0.3661, +0.2929] | +0.5619 (0.5114) | −2.2254* |
| 0.150 | 150 | 928.61 | +0.0000 | −0.0039 [−0.1064, +0.0186] | +0.0023 [−0.0353, +0.0197] (−0.0402) | −3.5816 [−17.02, −1.22] | −0.0182 (—) | −1.8603* |

*\*At $l_0=0.025$, `g2d_span` matches $\gamma_f$ to $<10^{-5}$ on all $295/300$ specimens with $f_{\rm 1st}=1$; on the 5 specimens where the first event arrests, its Eshelby kick softens neighbors and lowers $\gamma_f$ below the undisturbed single-seed threshold. At $l_0=0.125$, `det0` sends $2/300$ trajectories onto the post-yield ductile tail ($\gamma_f \ge 0.90$; Spearman $\rho_{\rm det0} = +0.5645$; $n=298$ mutually brittle pairs give $r = +0.5144$). At $l_0=0.150$, $8/150$ original, $13/150$ re-run, and $12/150$ `det0` trajectories enter $\gamma_f \ge 0.90$ ($n=130$ mutually brittle original/re-run pairs give $r = +0.1595, \rho = +0.1777$). Second post-yield seed check (`post_seed_offset = 2000000`): $R^2_{\rm rerun} = 0.8777$ ($l_0=0.060$) and $0.9146$ ($l_0=0.075$).*

**Post-yield noise amplitude ($l_w$) sensitivity (`results/epm_replay_lw_sweep.csv`, $N=128, n=300$):** Keeping the exact same Gaussian initial fields and varying the post-yield stress relaxation width $l_w$ directly demonstrates how post-yield stochasticity controls the full-field predictability ceiling:
- At $l_0 = 0.060$: as $l_w$ increases across $\{0.005, 0.020, 0.050, 0.100, 0.200\}$, $R^2_{\rm rerun}$ drops monotonically as $0.9955 \to 0.9382 \to 0.7165 \to 0.2951 \to -0.2280$ (Pearson $r$: $0.9978 \to 0.9691 \to 0.8581 \to 0.6448 \to 0.3569$).
- At $l_0 = 0.075$: $R^2_{\rm rerun}$ drops as $0.9913 \to 0.8931 \to 0.6277 \to 0.2131 \to -0.3032$ (Pearson $r$: $0.9957 \to 0.9471 \to 0.8127 \to 0.6116 \to 0.2958$).

**Pre-failure event horizon (`epm2d_horizon.c`, `results/epm_horizon_forecast.csv`, $N=128, n=300$):** Advancing only the first $K_{\rm pre} \in \{0, 1, 2, 5, 10, 20, 40\}$ deterministic ($l_w=0$) AQS steps before evaluating the static 2D single-seed runaway strain `g2d_span` bridges $K_{\rm pre}=0$ to full `det0` replay and reveals how rapidly scar predictability builds up:
- $l_0=0.060$ (median pre-failure steps $6.0$): all-specimen CV $R^2$ rises $0.351 \to 0.584 \to 0.811 \to 0.906$ at $K_{\rm pre}=0, 2, 5, 10$ (on strictly unfailed specimens: $0.351 \to 0.515\,[n=283] \to 0.608\,[n=208] \to 0.820\,[n=48]$; bias shrinks $+0.0033 \to -0.00002$).
- $l_0=0.075$ (median $17.0$): CV $R^2$ rises $0.305 \to 0.533 \to 0.800 \to 0.937$ at $K_{\rm pre}=0, 5, 10, 20$ (unfailed: $0.305 \to 0.463\,[n=293] \to 0.661\,[n=255] \to 0.717\,[n=96]$; bias $+0.0034 \to +0.00004$).
- $l_0=0.090$ (median $32.5$): CV $R^2$ stays modest through $K_{\rm pre}=10$ ($0.077 \to 0.167, n=300$ unfailed) before climbing to $0.519$ ($0.372$ on $n=277$ unfailed) at $K_{\rm pre}=20$ and $0.871$ ($0.613$ on $n=78$ unfailed) at $K_{\rm pre}=40$.
- $l_0=0.100$ (median $51.0$): CV $R^2$ stays near null through $K_{\rm pre}=10$ ($0.037 \to 0.054, n=300$ unfailed), rising to $0.207$ at $K_{\rm pre}=20$ and $0.601$ ($0.414$ on $n=254$ unfailed) at $K_{\rm pre}=40$.
Thus at $l_0=0.090\text{–}0.100$, the nucleating scar is not present in the unloaded field or even after the first 10 rearrangements—it is assembled deterministically across the middle-to-late pre-failure trajectory.

Together, this establishes a **three-tier predictability hierarchy** across the brittle regime:
1. **Static unloaded Eshelby nuclei ($l_0 = 0.040\text{–}0.075$):** Replacing naive order statistics / window averages with static unloaded single-seed Eshelby precursors (`g1d_k4`, `g2d_span`) recovers strictly positive 5-fold CV $R^2 = 0.30\text{–}0.46$, showing the original 10 summary-feature models missed anisotropic Eshelby coupling. Notice that static undisturbed nuclei collapse precisely at $l_0 = 0.090\text{–}0.100$ (`0.077` $\to$ `0.037`), matching the exact boundary where single-pass `PF_corr_2ax_S` loses $N_{\rm ev}$ convergence (§5.2).
2. **Pre-failure Eshelby scar accumulation ($l_0 = 0.040\text{–}0.100$):** The remaining gap between static undisturbed nuclei ($0.30\text{–}0.46$ at $l_0 \le 0.075$; $0.04\text{–}0.08$ at $l_0=0.090\text{–}0.100$) and full-field replay ($R^2_{\rm rerun} = 0.962 \to 0.715$, $R^2_{\rm Bayes} \ge 0.85$)—along with the systematic $+0.0018\text{ to }+0.0044$ positive bias of undisturbed single-seed thresholds—arises from cumulative pre-failure plastic stress redistribution, which remains nearly deterministic under the standard $l_w = 0.02 \ll l_c = 1$.
3. **Post-yield stochastic erosion ($l_0 = 0.125\text{–}0.150$ or larger $l_w$):** Only when $\langle n_{\rm pre}\rangle = 268\text{–}929$ (or $l_w$ is raised to $\ge 0.10$) does post-yield randomness substantially erode full-field predictability.

Notice also the non-monotonic failure-strain width $\mathrm{std}(\gamma_f)$ peaking inside the cooperative-nucleation crossover: $0.00522 \to 0.00648$ ($l_0=0.075$) $\to 0.00543$ ($l_0=0.100$) at $N=128$, and similarly $0.00480 \to 0.00457 \to 0.00467 \to 0.00550 \to 0.00586$ ($l_0=0.075$) $\to 0.00410$ ($l_0=0.100$) at $N=256$. At $l_0=0.150$ ($N=128$), $8/150$ specimens ($5.3\%$) enter a ductile/post-yield branch ($\gamma_f \ge 0.90$), inflating $\mathrm{std}(\gamma_f)$ to $0.06822$.

**Non-Gaussian distributions and size-scaling replay checks (`results/epm_replay_forecast.csv`):** The same breakdown of the tested summary-feature models holds for **Beta** ($N=128, n=250$; `all_unloaded_ridge` $R^2$: $0.4112$ at $l_0=0.040 \to 0.0529$ at $0.060 \to 0.0067$ at $0.080 \to -0.0076$ at $0.100$; note `early_g1+0.05` reaches $0.2010\,[-0.0071, +0.3749]$ on $n=97$ at $l_0=0.080$ and `min_line` reaches $0.0376\,[-0.0157, +0.0893]$ at $l_0=0.100$) and **Weibull** thresholds (`all_unloaded_ridge` $R^2$: $0.1206$ at $l_0=0.040 \to -0.1115$ at $0.060 \to -0.0816$ at $0.080 \to -0.0451$ at $0.100$). In independent post-yield replay:
- **Gaussian size-scaling checks:** Strong full-field replay predictability persists across lattice sizes—at $N=256$ ($n=200$), $R^2_{\rm rerun} = 0.8695\,[0.8136, 0.9080]$ ($r=0.937$, $R^2_{\rm det0}=0.932$) at $l_0=0.060$ and $0.8834\,[0.8359, 0.9204]$ ($r=0.942$, $R^2_{\rm det0}=0.943$) at $l_0=0.075$ (vs. best tested CV $R^2 = 0.042$ and $0.020$); at $N=64$ ($n=400$), $R^2_{\rm rerun} = 0.9686$ at $l_0=0.050$ and, at $l_0=0.075$, $R^2_{\rm det0} = 0.9471$ and Spearman $\rho = 0.9498$ (with 399/400 mutually brittle pairs giving $R^2_{\rm rerun} = 0.9243, r = 0.962$, while 1/400 re-run trajectory jumps to the $\gamma_f \ge 0.90$ post-yield tail).
- **Beta vs. Weibull post-yield noise contrast ($N=128, n=250$):** **Beta** ($l_w = 0.02$) mirrors Gaussian closely ($R^2_{\rm rerun} = 0.9781, 0.9315, 0.8871, 0.6645$; $r = 0.989, 0.966, 0.948, 0.832$ at $l_0 = 0.04, 0.06, 0.08, 0.10$), whereas **Weibull** thresholds—which redraw much larger post-yield threshold disorder ($l_{0,\rm post} = 0.50$)—lose full-field replay predictability much earlier ($R^2_{\rm rerun} = 0.0595\,[-0.1899, +0.2613], r = 0.516, \rho = 0.542$ at $l_0 = 0.040, \langle n_{\rm pre}\rangle = 24.7$; and $r = -0.028, \rho = 0.167$ at $l_0 = 0.060$, where $4/250$ original and $7/250$ re-run trajectories enter $\gamma_f \ge 0.90$, with mutually brittle $n=239$ pairs giving $r=0.164, \rho=0.216$).

### 5.2 Zero-Free-Parameter Ablation for $P(\gamma_f)$ (16 Cutoff-Converged & 21 Fixed-Truncation Ensembles)

From `results/epm_ablation_metrics.csv` ($M=8, N_{\rm ev}=24$ for `PF_corr_*` and `PF_eq33_M8`; $M=2, N_{\rm ev}=16$ for `PF_eq33_M2` and `PF_eq29_lit`). Note on outliers: at `N=64, l0=0.100`, $6/400$ runs ($1.5\%$) have post-yield $\gamma_f \ge 0.90$ ($1.0203, 1.0439, 1.0643, 1.2067, 1.3476, 1.4628$; raw mean/std $0.83440/0.04913$ ddof=0) and are excluded ($n=394$, mean/std $0.82897/0.00809$ ddof=0); for transparency, `PF_corr_2ax_S` gives `KS = 0.1983` ($W_1=0.00829, \mathrm{NLL}=-2.806$) on the raw $n=400$ sample vs. `KS = 0.2108` ($W_1=0.00353, \mathrm{NLL}=-3.270$) on filtered $n=394$, so outlier exclusion does not flatter its KS. At that same ensemble, 3-parameter `Weibull_insample` MLE hits a numerical misfit ($\mathrm{KS}=0.5615, \mathrm{CRPS}=0.00922$).

**Cutoff-converged subset ($l_0 \le 0.075$, 16 ensembles; primary headline comparison):**

| Model (free params) | Mean KS (16) | Mean $W_1$ (16) | Mean NLL (16) | Mean CRPS (16) |
| --- | ---: | ---: | ---: | ---: |
| `Weibull_insample` (3, ceiling) | 0.0428 | 0.00030 | −3.834 | 0.00309 |
| **`PF_corr_2ax` (0)** | **0.1071** | **0.00109** | **−3.795** | **0.00316** |
| **`PF_corr_2ax_S` (0)** | **0.1155** | **0.00124** | **−3.785** | **0.00318** |
| `PF_corr_1ax` (0) | 0.2463 | 0.00300 | −3.636 | 0.00366 |
| `PF_eq33_M2` (0, fixed Eq. 31) | 0.2975 | 0.00510 | −3.125 | 0.00493 |
| `PF_eq33_M8` (0, fixed Eq. 31) | 0.3046 | 0.00526 | −3.058 | 0.00503 |
| `PF_eq29_lit` (0, literal shift) | 0.3496 | 0.00523 | −3.275 | 0.00513 |
| `WL_r1` (0, weakest-link) | 0.6005 | 0.02080 | +3.358 | 0.01730 |

**All 21 brittle Gaussian ensembles (fixed truncation $M=8, N_{\rm ev}=24$; note $l_0 \ge 0.100$ is not $N_{\rm ev}$-converged below):**

| Model (free params) | Mean KS (all 21) | Mean $W_1$ (all 21) | Mean NLL (all 21) | Mean CRPS (all 21) | Mean KS (excl. 64/0.100) | Mean CRPS (excl. 64/0.100) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `Weibull_insample` (3, ceiling) | 0.0672 | 0.00089 | −3.772 | 0.00336 | 0.0424 | 0.00306 |
| `PF_corr_2ax_S` (0, fixed $N_{\rm ev}=24$) | 0.1282 | 0.00155 | −3.748 | 0.00325 | 0.1241 | 0.00318 |
| `PF_corr_2ax` (0, fixed $N_{\rm ev}=24$) | 0.1524 | 0.00195 | −3.653 | 0.00351 | 0.1538 | 0.00347 |
| `PF_corr_1ax` (0, fixed $N_{\rm ev}=24$) | 0.2407 | 0.00308 | −3.612 | 0.00371 | 0.2430 | 0.00367 |
| `PF_eq33_M2` (0, fixed Eq. 31) | 0.4142 | 0.00871 | −2.161 | 0.00739 | 0.4075 | 0.00728 |
| `PF_eq33_M8` (0, fixed Eq. 31) | 0.4282 | 0.00915 | −1.706 | 0.00781 | 0.4188 | 0.00765 |
| `PF_eq29_lit` (0, literal shift) | 0.4755 | 0.00875 | −2.764 | 0.00770 | 0.4570 | 0.00721 |
| `WL_r1` (0, weakest-link) | 0.6956 | 0.03545 | +8.459 | 0.03141 | 0.6804 | 0.02993 |

**Error-cancellation diagnostic (`mean_pred - mean_emp` at $N=128$):** Across $l_0 = 0.040 \to 0.125$, `WL_r1` severely undershoots ($-0.00567 \to -0.09928$), corrected `PF_eq33_M2` systematically undershoots ($-0.00113 \to -0.03023$, $\mathrm{KS}=0.082 \to 0.969$, $\mathrm{NLL}=-3.748 \to +5.903$), and literal `PF_eq29_lit` systematically *overshoots* ($+0.00172 \to +0.02062$, $\mathrm{KS}=0.136 \to 0.899$). In contrast, at fixed $(M=8, N_{\rm ev}=24)$, `PF_corr_2ax_S` keeps bias inside $[-0.00294, +0.00253]$ across all 21 ensembles ($N=64,128,256,512$), with KS $= 0.044\text{–}0.221$ and NLL $= -4.068\text{ to }-3.270$. At the crossover $l_0=0.040$, `PF_eq33_M2` achieves slightly lower KS ($0.0820$ vs. $0.1242$ at $N=128$; $0.1273$ vs. $0.2206$ at $N=256$) because `PF_corr_2ax_S` exhibits a mild $+0.00135$ to $+0.00182$ overshoot there (from 1-point conditioning / contiguous-line approximation).

**First-event failure probability $f_{\rm 1st}$** (`PF_corr_2ax_S` vs. empirical): $N=64, l_0=0.050$: $0.242$ vs. $0.270$; $N=128, l_0=0.040$: $0.328$ vs. $0.363$; $N=128, l_0=0.050$: $0.075$ vs. $0.090$; $N=256, l_0=0.040$: $0.146$ vs. $0.195$; $N=256, l_0=0.050$: $0.019$ vs. $0.015$; $N=512, l_0=0.025$: $0.926$ vs. $0.850$.

**Convergence / non-convergence in truncation $(M, N_{\rm ev})$ (`N=128`):**
Using the $N=128$ kernel (`results/epm_pf_corr_convergence.csv`), `(8,24)` and `(16,48)` agree to $3\times 10^{-5}$ at $l_0=0.050$ (`0.88195` vs. `0.88192`, `KS=0.149` vs. `0.148`). Extending to $N_{\rm ev}=200$ using the $N=512$ Eshelby kernel (avoiding periodic wrapping) reveals the exact domain of convergence of the single-pass theory:

| $l_0$ ($\langle\gamma_f\rangle$) | $(8,24)$ pred (KS) | $(16,48)$ pred (KS) | $(16,100)$ pred (KS) | $(16,200)$ pred (KS) | Status |
| --- | --- | --- | --- | --- | --- |
| 0.050 (0.88016) | 0.88197 (0.1508) | 0.88195 (0.1492) | 0.88195 (0.1492) | 0.88195 (0.1492) | **Converged** |
| 0.075 (0.84506) | 0.84522 (0.0759) | 0.84509 (0.0680) | 0.84517 (0.0692) | 0.84526 (0.0707) | **Converged** |
| 0.100 (0.82145) | 0.82209 (0.1516) | 0.82304 (0.1816) | 0.82483 (0.2683) | 0.82686 (0.3884) | **Drifting** |
| 0.125 (0.81120) | 0.80880 (0.1898) | 0.81224 (0.1581) | 0.81758 (0.4320) | 0.82310 (0.7075) | **Diverging** |

*Mechanism of divergence at $l_0 \ge 0.100$:* The single-pass cumulative boost saturates at $s_\infty^{(1)} = \sum_{j=1}^{\infty} E(0,j) = \frac{1}{2}|E(0,0)| = 0.285395$ (checked numerically on $N=512$: `sum(E1d[1:256]) = 0.285389`). Thus when $1 - \Sigma(\gamma) \gtrsim 0.285$, individual step failure probabilities $p_{n,m}$ decay before triggering every event, forcing $\prod_{n=1}^{N_{\rm ev}} [1 - \prod_{m=1}^M (1-p_{n,m})^2] \to 0$ as $N_{\rm ev} \to \infty$ (bias reaches $+0.01189$ and $\mathrm{KS}=0.7075$ at $l_0=0.125, N_{\rm ev}=200$). Therefore, only $l_0 \le 0.075$ (16 ensembles) constitutes our cutoff-converged zero-free-parameter result; $l_0=0.090\text{–}0.125$ requires multi-pass / non-contiguous cooperative-cluster theory rather than larger single-pass $N_{\rm ev}$.

**Non-Gaussian EPM tests (`N=128`):**
- **Beta** (`n=250`, `results/epm_beta_copula_metrics.csv`): `PF_corr_2ax_S_copula` attains `KS = 0.273, 0.091, 0.173, 0.125` ($W_1 = 0.0011\text{–}0.0029$) at $l_0 = 0.04, 0.06, 0.08, 0.10$, and `PF_corr_2ax_S_gauss_sd` attains `KS = 0.104, 0.166, 0.160, 0.137`, strongly outperforming `PF_eq33` (`0.154–0.797`) and `WL_r1` (`0.156–1.000`).
- **Weibull thresholds** (`n=250`): remain weakly brittle at $l_0=0.04, 0.06$ (`mean=0.8204/0.7938, std=0.0097/0.0312`) and cross into ductile/non-overshoot behavior at $l_0=0.08, 0.10$ (`mean=0.8884/1.0463, std=0.2242/0.2862`).

**Independent empirical runaway-rate baselines (`epm_dist_deep.csv`):** Direct single-seed MC runaway probes (`R1D_MC`, mean `KS=0.307, W1=0.00550`; `R2D_MC`, mean `KS=0.463, W1=0.00918`) underperform `PF_corr_2ax_S` because they omit the exact negative force-balance spatial autocorrelation $C(0,m)<0$ (giving `R2D_MC` mean $0.8554$ vs. empirical $0.8646$ at $l_0=0.060$, and $0.8294$ vs. $0.8451$ at $l_0=0.075$).

---

## 6. Results: Part II — 2D Swap-Equilibrated Soft-Disk Glass

### 6.1 Ensemble Summary, Convergence, and Finite-Size Scaling (`results/glass_summary_stats.csv`)

| Tag | $N$ ($L$) | $T_{\rm ini}$ | $n$ | $\langle e_0\rangle$ | $\langle G_0\rangle$ | $\langle\gamma_f\rangle \pm \mathrm{std}$ | $\langle\gamma_{\rm pk}\rangle \pm \mathrm{std}$ | $\langle\Delta\sigma_f\rangle$ | $\langle\gamma_{\rm 1st}\rangle$ | $\langle\gamma_y^{\rm pat}\rangle$ | med $\kappa_{e,\rm 1st}^2$ / $\kappa_{e,\rm drop}^2$ |
| --- | --- | ---: | ---: | ---: | ---: | --- | --- | ---: | ---: | ---: | --- |
| `glass_N1024_T0.035` | 1024 (32) | 0.035 | 30 | 0.1532 | 7.428 | 0.0874 $\pm$ 0.0130 | 0.0751 $\pm$ 0.0089 | 0.1937 | 0.0663 | 0.2063 | 0.1013 / 0.0628 (1.61$\times$) |
| `glass_N1024_T0.055` | 1024 (32) | 0.055 | 30 | 0.1596 | 6.748 | 0.0865 $\pm$ 0.0154 | 0.0787 $\pm$ 0.0160 | 0.1617 | 0.0616 | 0.2014 | 0.1112 / 0.0630 (1.77$\times$) |
| `glass_N1024_T0.075` | 1024 (32) | 0.075 | 30 | 0.1700 | 6.024 | 0.0929 $\pm$ 0.0174 | 0.0798 $\pm$ 0.0173 | 0.1261 | 0.0453 | 0.1986 | 0.1233 / 0.0665 (1.85$\times$) |
| `glass_N1024_T0.100` | 1024 (32) | 0.100 | 25 | 0.1867 | 5.560 | 0.0866 $\pm$ 0.0198 | 0.0820 $\pm$ 0.0188 | 0.1111 | 0.0303 | 0.1905 | 0.1271 / 0.0777 (1.64$\times$) |
| `glass_N2048_T0.035` | 2048 (45.3) | 0.035 | 12 | 0.1552 | 7.599 | 0.0825 $\pm$ 0.0133 | 0.0711 $\pm$ 0.0084 | 0.1632 | 0.0609 | — | — |
| `glass_N2048_T0.075` | 2048 (45.3) | 0.075 | 12 | 0.1689 | 6.165 | 0.0901 $\pm$ 0.0147 | 0.0780 $\pm$ 0.0152 | 0.0899 | 0.0463 | — | — |
| `glass_N4096_T0.035` | 4096 (64) | 0.035 | 4 | 0.1527 | 7.365 | 0.0816 $\pm$ 0.0042 | 0.0749 $\pm$ 0.0071 | 0.1341 | 0.0605 | — | — |

All samples are brittle (`brittle_frac = 1.0`, valid `gam_drop05` on $30/30, 30/30, 30/30, 24/25, 12/12, 12/12, 4/4$).
**$\Delta\gamma$ and `ftol` convergence** (same 6 seeds, $N=1024, T_{\rm ini}=0.035$, `verify_checks.py` Check 3):
- $\Delta\gamma = 2\times 10^{-4}$ vs. $5\times 10^{-4}$: $|\delta\gamma_{\rm pk}|$ median $0.00020$ (max $0.00040$), $|\delta\gamma_{\rm d05}|$ median $0.00010$, $|\delta\gamma_f|$ median $0.00015$, $|\delta G_0|$ max $0.00\times 10^0$.
- `ftol` $= 10^{-10}$ vs. $10^{-8}$: $|\delta\gamma_{\rm pk}| = 0.00000$, $|\delta\gamma_{\rm d05}| = 0.00000$, $|\delta\gamma_f| = 0.00000$, $|\delta G_0|$ max $1.10\times 10^{-4}$.

### 6.2 Controls: Residual Preload $\sigma_0$ and Finite-$N$ Diameter-Draw $\phi_{\rm eff}$

- **Trivial preload shift:** $\rho(\sigma_0, \gamma_{\rm peak}) = -0.415\,(p=0.0225)$ at $T_{\rm ini}=0.035$, $-0.487\,(p=0.0063)$ at $0.055$, vanishing at $0.075\,(+0.001)$ and $0.100\,(-0.081)$. For $\gamma_f$, $\rho(\sigma_0, \gamma_f)$ is non-significant everywhere ($p \ge 0.119$).
- **Finite-$N$ packing fluctuation $\phi_{\rm eff}$:** Because each specimen draws $N=1024$ i.i.d. particle diameters, $\phi_{\rm eff}$ fluctuates sample-by-sample and drives $G_0$ ($\rho = +0.780, +0.765, +0.913, +0.835$) and $e_0$ ($\rho = +0.939, +0.944, +0.975, +0.958$). At $T_{\rm ini}=0.100$ ($n=25$), $\phi_{\rm eff}$ correlates positively with $\gamma_{\rm peak}$ ($+0.481$) and strongly negatively with the post-peak delay $\gamma_f - \gamma_{\rm peak}$ ($-0.723$), canceling out into $\rho(\phi_{\rm eff}, \gamma_f) = -0.042$; once residualized on $\phi_{\rm eff}$, `e0` and `G0` show no consistent correlation with preload-corrected $\gamma_{\rm peak} + \sigma_0/G_0$ (`res_e0`: $-0.180, +0.139, +0.321, -0.092$; `res_G0`: $-0.100, +0.034, -0.052, +0.209$).
- **Preload-corrected $\gamma_{\rm peak} + \sigma_0/G_0$ exploratory correlations (`verify_checks.py` Check 5):** Only two uncorrected univariate ranks reach $p<0.05$, neither consistent across $T_{\rm ini}$ nor surviving multiple-testing correction: `gam_fold_min` at $T_{\rm ini}=0.035$ ($\rho=+0.370, p=0.0445$; vs. $-0.052, -0.043, +0.227$ at $0.055, 0.075, 0.100$) and `gam_first_ev` at $T_{\rm ini}=0.075$ ($\rho=-0.396, p=0.0303$; vs. $+0.264, -0.073, +0.081$). Also note in `verify_checks.py` Check 5 that raw `e0` and `lam_1` reach $+0.505$ and $+0.506$ at $T_{\rm ini}=0.100$, matching the finite-$N$ $\phi_{\rm eff}$ draw noted above.

### 6.3 Individual-Specimen Forecasting (Strict 5-Fold CV) and Literature Tests

From `results/glass_forecast_metrics.csv` ($T_{\rm ini}=0.035, 0.055, 0.075$; $n=30$ — note `cv_forecast_full` in `analyze_epm_deep.py:97` returns `None` for `len(y) < 30`, so $T_{\rm ini}=0.100, n=25$ is evaluated in an auxiliary check below with `KFold(n_splits=5, shuffle=True, random_state=42)` and `StandardScaler`):
- **$\gamma_f$ forecasting:** Across all four $T_{\rm ini}$, no single unloaded or causal early-loading feature set beats the null reliably:
  - `patinet_min_only`: $R^2 = +0.0690\,[-0.367, +0.375]$ ($0.035$), $+0.0018\,[-0.056, +0.059]$ ($0.055$), $-0.0433$ ($0.075$), $+0.0665$ ($0.100$, `RidgeCV`, $\rho=+0.254, p=0.221$).
  - `lam_1_only`: $R^2 = -0.1398$ ($0.035$), $+0.0310\,[-0.099, +0.160]$ ($0.055$), $+0.0114\,[-0.382, +0.230]$ ($0.075$), $-0.0001$ ($0.100$, `RidgeCV`).
  - `gam_fold_min_only`: $R^2 = -0.0011$ ($0.035$), $-0.0139$ ($0.055$), $-6.0587$ ($0.075$), $-0.0132$ ($0.100$, `RidgeCV`).
  - `first_event+kappa = (kap2_first_core, gam_first_ev, dsig_first_ev)`: $R^2 = -0.0232$ ($0.035$), $-0.0103$ ($0.055$), $-0.0432$ ($0.075$), $-0.0186$ ($0.100$, `RidgeCV`).
  - High-dimensional `all_unloaded` Ridge severely overfits $n=30$ ($R^2 = -4.08, -5.80, -9.25$ for $\gamma_f$; $-2.26, -0.99, -27.59$ for $\gamma_{\rm peak}$).
- **$\gamma_{\rm peak}$ at $T_{\rm ini}=0.100$ ($n=25$, exact CV setup sensitivity):** Auxiliary $R^2$ is skill vs. fold-mean baseline, $R^2 = 1 - \mathrm{SSE}/\mathrm{SSE}_{\rm fold\,mean}$ (note sklearn `r2_score` gives `+0.1679` vs. `+0.1816` below). Using `RidgeCV(alphas=np.logspace(-2, 4, 15))`, `bulk` ($e_0, G_0, P_0, \sigma_0$) gives $R^2=+0.1816$ ($\rho=+0.475, p=0.016$) and `phi_eff` gives $R^2=+0.1449$ ($\rho=+0.478, p=0.016$). Using fixed `Ridge(alpha=1.0)`, `bulk` drops to $R^2=-0.0005$ ($\rho=+0.308, p=0.134$) while `phi_eff` retains $R^2=+0.1334$ ($\rho=+0.470, p=0.018$), confirming that the apparent `bulk` $R^2$ is sensitive to regularization at $n=25$ and reflects the finite-$N$ `phi_eff` draw (note at $T_{\rm ini}=0.075$, $\rho(\phi_{\rm eff}, \gamma_{\rm peak}) = -0.303$, opposite sign).
- **Mäkinen et al. (`arXiv:2507.04271v1`) brittle test ($\gamma \le 0.04$):** Fitting $\gamma_p = A \gamma^\alpha e^{\gamma/\gamma_0}$ systematically **overpredicts** brittle $\gamma_{\rm peak}$ by $+0.0425\text{ to }+0.0512$ across all four $T_{\rm ini}$ (`0.1230` vs. `0.0751`, `0.1300` vs. `0.0788`, `0.1229` vs. `0.0804`, `0.1317` vs. `0.0872`), with non-significant specimen-by-specimen rank correlation ($\rho = +0.181, +0.167, -0.310, -0.282$; $p = 0.338, 0.405, 0.116, 0.289$).
- **Fu et al. (`arXiv:2606.08540v2`) screening parameter $\kappa_e^2$:** Measured from the core displacement field, $\kappa_{e,\rm first}^2$ at the first microplastic event is $1.61\text{–}1.85\times$ larger than $\kappa_{e,\rm drop}^2$ at the catastrophic shear band, and shows null correlation with $\gamma_f$ ($\rho = +0.005, +0.128, +0.100, +0.292$; $p = 0.980, 0.502, 0.599, 0.157$).

### 6.4 Predicting $P(\gamma_f \mid T_{\rm ini})$ (`results/glass_dist_metrics.csv`)

| $T_{\rm ini}$ | `Weibull_insample` KS (NLL) | `Gauss_insample` KS (NLL) | `Patinet_WL_0param` KS (bias) | `Patinet_PF_0param` KS (bias) | `Null_pooled_LOTO` KS (NLL) | `Gauss_from_e0_LOTO` KS (NLL) | `Patinet_WL_scaled_LOTO` KS (NLL) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.035 | 0.112 (−3.008) | 0.137 (−2.942) | 0.778 (+0.0449) | 0.845 (+0.0489) | 0.216 (−2.857) | 0.206 (−2.917) | 0.434 (−2.637) |
| 0.055 | 0.098 (−1.948*) | 0.174 (−2.774) | 0.682 (+0.0360) | 0.760 (+0.0412) | 0.239 (−2.751) | 0.248 (−2.754) | 0.252 (−2.694) |
| 0.075 | 0.100 (−2.665) | 0.104 (−2.651) | 0.546 (+0.0262) | 0.636 (+0.0314) | 0.205 (−2.574) | 0.197 (−2.582) | 0.230 (−2.515) |
| 0.100 | 0.112 (−2.539) | 0.115 (−2.524) | 0.363 (+0.0171) | 0.466 (+0.0234) | 0.176 (−2.452) | 0.274 (−2.374) | 0.222 (−2.380) |

*\*In-sample 3-parameter Weibull MLE tail quirk on $n=30$ at $T_{\rm ini}=0.055$ raises NLL to $-1.948$ vs. Gaussian $-2.774$.* Neither zero-parameter Patinet nor leave-one-$T_{\rm ini}$-out scaled models beat the pooled null reliably across $T_{\rm ini}$.

---

## 7. Limitations and Weakest Step

1. **Tested-model scope of the EPM forecasting negative result:** In the 2D Gaussian and Beta EPM ($l_w = 0.02$), the sharp drop in specimen-by-specimen CV $R^2$ across $l_0 = 0.040\text{–}0.100$ applies **only to the tested low-order summary features and Ridge/HGBR models**. As shown by independent post-yield replay (§5.1), the full unloaded 2D stress field still determines $\ge 85\%$ of the failure-strain variance through $l_0 = 0.100$ ($R^2_{\rm rerun} = 0.938$ at $0.060$, $0.893$ at $0.075$, $0.715$ at $0.100$); whether spatial ML models (e.g., CNNs/GNNs) or nonlocal analytical precursors can extract this signal without running the full elastoplastic trajectory remains open.
2. **Finite-time swap aging at $T_{\rm ini}=0.035$:** Direct swap MC at `seed=101` shows continuing slow decay of $e_{\rm IS}$ up to $16\text{k}$ sweeps; deeply annealed atomistic runs are finite-time swap-quenched rather than strictly equilibrated at $0.035$, though ensembles are transparently ordered by measured $e_0$ and $G_0$.
3. **Small atomistic sample counts and finite-$N$ $\phi_{\rm eff}$ spread:** $N=1024$ has $n=25\text{–}30$ (wide 95% CV CIs, overfitting of high-dimensional `all_unloaded` Ridge), and $N=4096$ has only $n=4$ (supporting qualitative drop-scaling, not precise tail width). Larger $N$ and $n \ge 200$ would tighten mutual-information upper bounds and resolve whether the Patinet frozen-shell bias can be eliminated by larger $R_p$ or soft-matrix probes.
4. **Analytical approximations and single-pass saturation in `PF_corr_2ax` / `PF_corr_2ax_S`:** Single-point conditioning on site $0$ only, contiguous-line propagation only, independent $x$/$y$ axes, and unit pre-failure stress drop leave a small $+0.001\text{ to }+0.002$ overshoot at the crossover ($l_0=0.040\text{–}0.050$). Critically, because the single-pass boost saturates at $s_\infty^{(1)} = \frac{1}{2}|E(0,0)| = 0.285395$, taking $N_{\rm ev} \to \infty$ causes `PF_corr_2ax_S` to drift/diverge at $l_0 = 0.100$ (`KS=0.388` at $N_{\rm ev}=200$) and $l_0 = 0.125$ (`KS=0.708`, bias `+0.0119`); thus the cutoff-converged claim is strictly scoped to $l_0 \le 0.075$ (16 ensembles), while $l_0=0.090\text{–}0.125$ is reported only at fixed truncation $N_{\rm ev}=24$.
5. **2D pure-shear, zero-temperature scope:** Both models exclude 3D geometry, thermal activation, finite shear rate, and advection/finite-strain effects. Results do not assert universal behavior outside these 2D AQS models.

---

## 8. Reproduction and Package Inventory

### Fast reproduce command (recomputes all tables, checks, and figures from included CSVs on 1 CPU core)
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 bash reproduce.sh
```
If the 8 Beta/Weibull sample-0 `*_gap0.bin` files are absent from `epm_data/`, `reproduce.sh` regenerates them automatically from `epm2d.c` (< 1 s). Outputs land in `results/` (`epm_forecast_deep.csv`, `epm_dist_deep.csv`, `epm_ablation_metrics.csv`, `epm_pf_corr_convergence.csv`, `epm_beta_copula_metrics.csv`, `epm_replay_forecast.csv`, `epm_replay_lw_sweep.csv`, `epm_unloaded_nuclei_forecast.csv`, `epm_horizon_forecast.csv`, `glass_summary_stats.csv`, `glass_forecast_metrics.csv`, `glass_dist_metrics.csv`, `glass_N1024_T*_merged.csv`) and `figs/` (`fig1_epm_crossover.png`, `fig2_epm_distributions.png`, `fig3_glass_results.png`, `fig4_glass_fss.png`).

### Recompiling and regenerating raw simulation data from scratch
```bash
gcc -O3 -march=native -Wall epm2d.c -lm -o epm2d
gcc -O3 -march=native -Wall epm2d_replay.c -lm -o epm2d_replay
gcc -O3 -march=native -Wall epm2d_unloaded_nuclei.c -lm -o epm2d_unloaded_nuclei
gcc -O3 -march=native -Wall epm2d_horizon.c -lm -o epm2d_horizon
gcc -O3 -march=native -Wall epm2d_r_probe.c -lm -o epm2d_r_probe
gcc -O3 -march=native -Wall glass2d.c -lm -o glass2d
```
- EPM runs: `./epm2d N dist l0 seed_start nsamples 1 out_prefix 0` (`dist`: `0`=Gauss, `1`=Beta, `2`=Weibull; `init_bal=1` for exact force balance).
- Independent post-yield EPM replay runs: `./epm2d_replay N dist l0 seed_start nsamples 1 out_csv 1000000 5 [lw]`.
- Unloaded Eshelby-nucleus and horizon probes: `./epm2d_unloaded_nuclei 128 l0 3000 nsamples 400 out_csv` and `./epm2d_horizon 128 l0 3000 300 out_csv`.
- Glass runs: `./glass2d` (run mode flags documented in source header) followed by `python3 analyze_glass_modes.py` on dumped `cfg`/`drop`/`first` `.bin` configurations (excluded from this compact submission archive; their extracted `*_modes.csv`, `*_patinet.csv`, `*_traj.csv`, and `*_summary.csv` files are included in `glass_data/`).

### Files in this submission
- C sources: `epm2d.c`, `epm2d_replay.c`, `epm2d_unloaded_nuclei.c`, `epm2d_horizon.c`, `epm2d_r_probe.c`, `glass2d.c`
- Analysis / theory / plotting / checks: `pf_theory.py`, `pf_corr_theory.py`, `analyze_epm_deep.py`, `analyze_epm_replay.py`, `analyze_glass_modes.py`, `analyze_glass.py`, `verify_checks.py`, `make_figures.py`, `reproduce.sh`
- Data: `epm_data/` (30 EPM summary CSVs, 6 `r_probe_*.csv`, 19 `replay_N*.csv`, 8 `replay_lw_*.csv`, 9 `nuc_*.csv`, and 4 `horizon_*.csv` files; Beta/Weibull `*_gap0.bin` included and also regenerated automatically if absent), `glass_data/` (26 CSVs: 4×`N=1024` summary/traj/patinet/modes, 2×convergence summary/traj, 3×FSS `N=2048/4096` summary/traj)
- Reproduced outputs: `results/`, `figs/`
- Documentation: `solution.md`, `README.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`
