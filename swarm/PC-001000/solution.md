# Unified Analytical and Numerical Test of Milky Way Cosmic-Ray Confinement Halo Mechanisms (`PC-001000`)

**Reproduce end-to-end (offline from bundled `data/` snapshot):** `bash run_all.sh`

---

## Executive Summary

We derive exact Laplace-domain Green's functions, time-domain cosmic-ray (CR) age distributions $G(t)$, effective grammages, and $^{10}\text{Be}$ survival fractions for the competing Milky Way CR confinement-halo mechanisms, and test them head-to-head on a **non-redundant, unified CRDB v4.2 dataset** (**283 points**: the homogeneous 7-year AMS-02 spanning tree `Be/C`, `B/O`, `C/O`, `N/O` from `2011/05–2018/05`, $\phi=636.6\text{ MV}$, plus all 17 published pre-AMS $^{10}\text{Be}/^9\text{Be}$ points across `0.037–1.52 GeV/n`; algebraically redundant `B/C ≈ (B/O)/(C/O)` and `Be/B ≈ (Be/C)/(B/C)` are excluded from the primary fit and evaluated only as derived consistency checks; **peer-reviewed AMS-02 $^{10}\text{Be}/^9\text{Be}$ is absent from CRDB v4.2**, while the **provisional** 14.5-year AMS-02 measurement over `0.34–18.2 GeV/n` in `PoS(ECRS2026)015` is excluded from fitting and compared strictly as an explicitly labelled provisional overlay) using identical `DRAGON2/Evoli2019` cumulative fragmentation cross-sections, Bethe–Bloch ionization losses, adiabatic cooling, radioactive decay ($^{10}\text{Be}\to^{10}\text{B}$), per-experiment Gleeson–Axford solar modulation, and **matched inner-halo extent bounds ($H, H_1 \le 25\text{ kpc}$)**.

**Five headline findings (all quantitatively verified and convergence-checked):**

1. **Finite-Péclet limit of Schroer (2026) Appendix A Eqs. (3, 13–15) vs main-text Eq. (2) approximation.** The exact stable-nucleus ($\Delta\to 1$) outer-zone conductance in Schroer (2026, `arXiv:2604.01815`) Appendix A Eqs. (3) and (13)–(15) reduces to $u_2/(e^{\mathrm{Pe}_2}-1) = [D_2/(H_2-H_1)]\,\mathrm{Pe}_2/(e^{\mathrm{Pe}_2}-1)$ with $\mathrm{Pe}_2 = u_2(H_2-H_1)/D_2$, of which main-text Eq. (2) is a stated approximation replacing this term by $D_2/(H_2-H_1)$.
   - For $u_1=0, \gamma_H=1$, Eq. (15) reduces exactly (`0.0` error) to replacing $u_2 + D_2/(H_2-H_1)$ with $u_2/(1-e^{-\mathrm{Pe}_2})$; at Schroer's fiducial parameters and $10\text{ TV}$ ($\mathrm{Pe}_2=1.54$), main-text Eq. (2) differs by `26.65%` relative to Eq. (2) (`-21.04%` relative to exact).
   - For $u_1=9\text{ km s}^{-1}, \gamma_H=2.7$, adiabatic cooling at $z=H_1$ renormalizes the effective jump speed in Eq. (13) to $u_{2,\rm eff} = u_1 + \frac{2+\gamma_H}{3}(u_2 - u_1) = 558.9\text{ km s}^{-1}$ (vs $u_2 = 360\text{ km s}^{-1}$). When $u_2$ is replaced by $u_{2,\rm eff}$ in **both** expressions, using the finite-$\mathrm{Pe}_2$ factor reduces the $10\text{ TV}$ error relative to exact Eq. (15) from `-15.11%` to `+0.16%`. By contrast, keeping literal $u_2 = 360\text{ km s}^{-1}$ without the $u_{2,\rm eff}$ replacement leaves Eq. (2) as printed `+9.70%` off at $10\text{ TV}$ (partial cancellation of omitted adiabatic cooling and overestimated outer diffusion), while literal $u_2/(1-e^{-\mathrm{Pe}_2})$ alone is `+38.94%` off.
2. **Exact age-tail degeneracy theorem between power-law self-generated halos and giant 3D CGM halos.** For $D(z)=D_1(1+|z|/z_c)^\alpha$ ($u=0, H\to\infty$), $G(t)\propto t^{-1/(2-\alpha)}$ at $t\gg z_c^2/D_1$ for $1<\alpha<2$, while $\alpha=2$ produces an exponential branch-point cutoff $t^{-3/2}e^{-D_1 t/(4z_c^2)}$. Thus $\alpha=4/3$ — bracketed by our converged coupled nonlinear Evoli et al. (2018) PDE fits ($\alpha_{\rm eff}\in[1.26,1.70]$ on `3–12 kpc` for $R_d=10\text{ kpc}$ and $[1.14,1.36]$ for $R_d=20\text{ kpc}$ at $100\text{--}1000\text{ GV}$) — shares the **exact $t^{-3/2}$ asymptotic tail class** of an infinite 3D giant CGM disk (Li & Taylor 2026), while outer flux-tube expansion steepens $D_{zz}(z)$ beyond $\alpha=2$ ($\alpha_{\rm outer}\approx 2.5\text{--}2.9$) and restores box-height independence. Meanwhile, Schroer's two-zone outflow introduces an advective return cutoff $t_b = 4D_2/u_2^2$ (`0.484 Myr` at `10 GV` for matched best-fit `B_eROSITA_H2_30` with $D_2/D_1=0.0190$, vs `25.51 Myr` if $D_2=D_1$).
3. **Unified non-redundant 283-point fit (`NE=480, n_z_quad=32` for 1D; converged `Nz_in=72, Nk=96, NE=240, H_box=70 kpc, tol=1e-6` FV+BDF2 flux-tube solver for Model A; fixed `DRAGON2/Evoli2019` XS, $\Sigma_H=8.21\,M_\odot\text{ pc}^{-2}$, matched $H, H_1 \le 25\text{ kpc}$):**
   - Phenomenological broken-diffusion small halo `S1_break` ($k=8$): **$\chi^2=201.7/275$ ($\chi^2/\text{dof}=0.73$, AIC $=217.7$)**, unconstrained interior optimum $H=20.78\text{ kpc}$, $^{10}\text{Be}/^9\text{Be}=15.6/17$ (derived checks: `B/C=51.9/67`, `Be/B=86.8/66`).
   - Matched-extent two-zone eROSITA outflow `B_eROSITA_H2_30` ($k=8, H_2=30\text{ kpc}, H_1\le 25\text{ kpc}$): **$\chi^2=217.3/275$ ($\chi^2/\text{dof}=0.79$, AIC $=233.3$, $\Delta\chi^2=+15.6$ vs `S1_break`)**, unconstrained interior optimum $H_1=21.90\text{ kpc}$, $^{10}\text{Be}/^9\text{Be}=21.7/17$ (derived `B/C=49.3`, `Be/B=91.6`; identical plateau at `H2=40 kpc`: `217.2/275`). Adding $\chi_s=0.4\text{ g cm}^{-2}$ at $H_2=30\text{ kpc}$ gives `216.0/275` (hitting $H_1=25\text{ kpc}$), whereas forcing $D_2=D_1$ degrades the fit to `325.7/276` (`+108.4`).
   - **Geometry-limited** eROSITA-bubble extent `B_eROSITA_H2_14` ($H_2=14\text{ kpc}$, capping $H_1\le 13.5\text{ kpc}$): **$\chi^2=242.3/275$** (`+40.6` vs unconstrained `S1_break`, vs `+22.0` against geometry-matched `S1_break_H13p5 = 220.3/275`). Raw published Schroer (2026) parameters ($H_1=5\text{ kpc}$) without XS shifts give **`909.7/283`** (`Be/C=533.5`, $^{10}\text{Be}/^9\text{Be}=71.1$, derived `Be/B=312.6`).
   - Converged coupled nonlinear self-generated wave PDE `A_selfgen` ($k=7$, no ad-hoc break, no free $H$, conservative FV+BDF2 + $R_d=10\text{ kpc}$ flux-tube expansion; grid-refined `<1.04%`, box-height invariant `<0.015%` across `70–120 kpc` and `<0.19%` down to `25 kpc`): **$\chi^2=293.3/276$ ($\chi^2/\text{dof}=1.06$, AIC $=307.3$, $\Delta\text{AIC}=+89.6$ vs `S1_break` and $+74.0$ vs `B_eROSITA_H2_30`)**, $^{10}\text{Be}/^9\text{Be}=11.5/17$, physical disk Alfvén speed $v_{A,\max}=16.4\text{ km s}^{-1}$ (hitting $B_0=8.0\,\mu\text{G}, z_{\rm gas}=0.30\text{ kpc}$ on fixed XS; `A_selfgen_freen0`, $k=8$: `293.1/275`; widening flux-tube scale to $R_d=20\text{ kpc}$ gives strictly interior optimum `A_selfgen_Rd20 = 264.5/276`, AIC `278.5`, still trailing `S1_break` and `B_eROSITA_H2_30`).
   - Pure-diffusion 2D giant CGM halos (`C`, no advection): **$\chi^2=678.9\text{--}852.0/276$** across `2–2070 GV` (`BC_hybrid` adding outer outflow $u_2$: `469.0/276`; adding disk-driven inner advection $u_1=36.3\text{ km s}^{-1}$ + break `C_McM_CGM_br_adv`, $k=8$: **`285.5/275`**, cutting `C`'s $\chi^2$ by `-393.4`, though driving $^{10}\text{Be}/^9\text{Be}=45.3/17$ and still trailing `S1`/`B_H2_30` by `+68–84` diagonally and `+40–67` under correlated errors). Restricting to **$R\ge 10\text{ GV}$ (201 non-redundant AMS-02 points)** reverses the order: `C_McM_CGM_br = 88.0` (`10–100 GV`: **`31.7/120`**, out-of-sample $^{10}\text{Be}/^9\text{Be}=28.2/17$) vs `S1_break = 96.9` and `B_eROSITA_H2_30 = 108.8`, confirming that `C`'s full-range penalty is driven by omitted low-energy advection ($2\text{--}10\text{ GV}$).
   - **Spanning-tree & covariance robustness:** Alternative non-redundant trees (`{B/C, Be/B, C/O, N/O + 10Be/9Be}`: `S1=217.9` vs `B_H2_30=227.3`, $\Delta=+9.4$; `{Be/O, B/O, C/O, N/O + 10Be/9Be}`: `S1=198.3` vs `B_H2_30=213.5`, $\Delta=+15.2$) and explicit shared-species statistical covariance (`S1=200.5` vs `B_H2_30=216.2`, $\Delta=+15.6$) reproduce the exact same modest diagonal gap.
4. **Under correlated systematics or XS profiling, matched `S1_break` and `B_eROSITA_H2_30` statistically tie, whereas converged `A_selfgen` trails both (no longer achieving the lowest AIC or tying under XS profiling).**
   - Under correlated systematic covariance on the 283-pt set ($\ell = 0.5, 1.0, 2.0\text{ dec}$), `S1_break` (`198.4 / 260.3 / 349.8`, AIC `214.4 / 276.3 / 365.8`) and `B_eROSITA_H2_30` (`200.3 / 260.9 / 347.9`, AIC `216.3 / 276.9 / 363.9`) tie within $|\Delta\chi^2| \le 1.9$ (identical ties occur across `NR_BC_BeB`, `NR_O_star`, joint 2D energy × shared-species covariance up to $\rho_{\rm shared} = 0.5$, and the legacy 416-pt set; widening matched bounds to $H, H_1 \le 40\text{ kpc}$ at $H_2=50\text{ kpc}$ yields interior optima $H\approx 27\text{ kpc}$ vs $H_1\approx 33\text{--}35\text{ kpc}$ with `B` ahead by `-1.4 / -3.5 / -5.8`). Fully refitting converged `A_selfgen` ($k=7, R_d=10\text{ kpc}$) under correlated systematics narrows its diagonal gap to **`210.8 / 271.6 / 360.4` (AIC `224.8 / 285.6 / 374.4`)**, remaining `+8.5` to `+10.5` AIC behind the leading `S1`/`B` pair at every $\ell$.
   - Profiling 5 Gaussian-prior XS nuisances pulls `S1_break` to `138.8` data (`+16.8` prior = `155.6`, $H=11.91\text{ kpc}$) and **both** `B_eROSITA_H2_30` and `B_eROSITA_H2_14` to `138.9` data (`+21.1/21.2` prior = `160.0`, $H_1=12.50/12.40\text{ kpc}$) — tying in data $\chi^2$ ($\Delta\chi^2_{\rm data} = 0.1$, $\Delta\chi^2_{\rm tot} = 4.4$) via `~3σ` pulls (`frag_scale=1.30–1.33`, `be9_scale=1.36–1.40`). Converged `A_selfgen` pulls strictly interior (`B0=2.05 uG, z_gas=1.17 kpc, xi_W=1.19e-4, eps_CR=0.031, vA_max=22.8 km/s`) to **`161.9` data + `14.1` prior = `176.0`** (`+20.4` total / `+23.1` data behind `S1_break` and `+16.0` total / `+23.0` data behind `B_eROSITA`), **not tying** under XS profiling.
5. **Updated normalization-free $^{10}\text{Be}/^9\text{Be}$ forecasts and unfitted comparison with provisional AMS-02 data (`PoS(ECRS2026)015`):**
   - Matched-extent `B_eROSITA_H2_30` ($r(10/0.5)=1.910$) vs `S1_break` ($2.125$): under energy-independent $\sigma_{\rm XS}=10\%$, their pure-shape divergence is $\Delta\chi^2 = 19.3$ (shape `19.2`) in an AMS-02-band `3%`/bin benchmark and `40.5` at `50 GeV/n 3%`, but rank-2 Woodbury marginalization collapses this nearly linear log-ratio difference to `1.4` (`1.9` at `50 GeV/n 3%`) once a $\pm 3\%$ energy-dependent XS slope uncertainty is included.
   - By contrast, separation of **inner-halo models (`S1`/`B_H2_30`) from extended power-law / giant-CGM halos (`A`/`C`)** is **curvature-driven** and survives **both** $\sigma_{\rm XS}=10\%$ and $\sigma_{\rm slope}=5\%$: for `AMS02 3%` (`50 GeV/n 3%`), `B_H2_30` vs `C` stays at **`19.7` (`133.8`)**, `B_H2_30` vs converged `A` ($r=3.006$, stable `3.006–3.008` across $H_{\rm box}=25\text{--}120\text{ kpc}$) stays at **`33.6` (`238.0`)**, and `S1` vs `C` stays at **`18.2` (`121.1`)**.
   - **Provisional AMS-02 comparison (`0.34–18.2 GeV/n`, `PoS(ECRS2026)015`, unfitted):** The 17 digitized provisional AMS-02 $^{10}\text{Be}/^9\text{Be}$ bins exhibit an empirical shape rise $r_{\rm emp}(10/0.5)\approx 1.905$ that provisionally aligns with the flatter inner-halo shapes of `B_eROSITA_H2_30` (pure-shape $\chi^2=15.1$), `B_eROSITA_H2_14` (`15.8`), and `S1_break` (`19.7`), while disfavoring the steeper rises of `C_McM_CGM_br` (`46.7`) and converged `A_selfgen` (`91.5`; `A_selfgen_Rd20`: `110.8`) — subject to release of final peer-reviewed AMS-02 tables and systematic covariance matrices.

---

## 1. Exact Analytical Laplace Transforms, Age Distributions, and Limiting Cases

All formulas are implemented and checked symbolically (`SymPy`) and numerically (`mpmath`, `dps=40`, Talbot contour inversion) in [src/age_distributions.py](src/age_distributions.py) with outputs in [data/age_dist_checks.json](data/age_dist_checks.json). Length units are kpc, time units Myr ($10^{28}\text{ cm}^2\text{ s}^{-1}=0.033146\text{ kpc}^2\text{ Myr}^{-1}$, $1\text{ km s}^{-1}=1.02271\times 10^{-3}\text{ kpc Myr}^{-1}$), and $^{10}\text{Be}$ mean lifetime $\tau_{^{10}\text{Be}}=1.387/\ln 2 = 2.0010\text{ Myr}$.

For a symmetric thin-disk source $\delta(z)$ solving $-\partial_z[D\partial_z f - u f] + s f = \delta(z)$ (with $s = 1/(\gamma\tau_d)$ for decay survival $F(R)=\tilde{G}(s)=f(0,s)/f(0,0)$):

### 1.1 Exact Green's functions $f(0,s)$ and Schroer (2026) Appendix A vs Eq. (2)

- **(S) Single-zone small halo** ($|z|\le H$, constant $D_1$, $u=0$):
  $$f_S(0,s)=\frac{\tanh\!\left(H\sqrt{s/D_1}\right)}{2\sqrt{D_1 s}}, \qquad f_S(0,0)=\frac{H}{2D_1}.$$
- **(B) Two-zone eROSITA outflow** (Schroer 2026, `arXiv:2604.01815`: $(D_1,u_1)$ for $|z|<H_1$, $(D_2,u_2)$ for $H_1\le|z|\le H_2$, absorbing BC $f(H_2)=0$). Integrating the adiabatic term $-(du/dz)(1/3)\partial_p(Ip)$ for $I\propto p^{-\gamma_H}$ across $z=H_1$ yields the Robin jump condition (Schroer Appendix A Eq. 13, verified by SymPy):
  $$D_1 f_1'(H_1^-)+u_{\rm jump} f(H_1)-D_2 f_2'(H_1^+)=0, \qquad u_{\rm jump}=\frac{2+\gamma_H}{3}(u_2-u_1).$$
  With $\alpha_\pm^{(i)} = (u_i \pm \sqrt{u_i^2+4D_i s})/(2D_i)$, $\Delta_i=\alpha_+^{(i)}-\alpha_-^{(i)}$, Zone-2 Dirichlet conductance $\phi_2(s)=-D_2[\alpha_-^{(2)}-\alpha_+^{(2)}e^{-\Delta_2(H_2-H_1)}]/(1-e^{-\Delta_2(H_2-H_1)})$, and $K_2=u_{\rm jump}+\phi_2(s)$, Zone-1 basis functions yield the exact closed-form `f0_two_zone(s)` (matching Schroer Appendix A Eqs. 3, 12–15). Full momentum-coupled $^{10}\text{Be}$ propagation is handled directly by our PDE solver `solve_two_zone_1d` (Sec. 2).
  - **Finite-Péclet limit of Schroer Appendix Eqs. (3, 13–15) vs main-text Eq. (2):** In Schroer's Appendix A, Eqs. (3) and (13)–(15) give the exact analytical grammage (assuming $I_{a,H_1}\propto p^{-\gamma_H}$), of which main-text Eq. (2) is explicitly presented as an approximation ("the grammage can be approximated as..."). Taking the stable-nucleus limit ($\Delta \to 1$, so $\beta_+ = u_2/D_2, \beta_- = 0$) in the final term of Schroer Eq. (13) yields identically (verified symbolically in `age_distributions.py`):
    $$-D_2\frac{\beta_- - \beta_+ e^{(\beta_- - \beta_+)(H_2 - H_1)}}{1 - e^{(\beta_- - \beta_+)(H_2 - H_1)}} = \frac{u_2}{e^{\mathrm{Pe}_2}-1} = \frac{D_2}{H_2 - H_1}\frac{\mathrm{Pe}_2}{e^{\mathrm{Pe}_2}-1}, \qquad \mathrm{Pe}_2 = \frac{u_2(H_2-H_1)}{D_2}.$$
    - For **$u_1=0, \gamma_H=1$**, $u_2 + u_2/(e^{\mathrm{Pe}_2}-1) = u_2/(1-e^{-\mathrm{Pe}_2})$, so Eq. (15) reduces exactly to
      $$f_B(0,0)\Big|_{u_1=0,\,\gamma_H=1} = \frac{H_1}{2D_1}\!\left(1 + \frac{D_1/H_1}{u_2/(1 - e^{-\mathrm{Pe}_2})}\right),$$
      whereas main-text Eq. (2) replaces $u_2/(1-e^{-\mathrm{Pe}_2})$ by $u_2 + D_2/(H_2-H_1)$, matching at $\mathrm{Pe}_2 \gg 1$ and $\mathrm{Pe}_2 \ll 1$ but differing at intermediate $\mathrm{Pe}_2 \sim 1\text{--}10$.
    - For **$u_1 \neq 0, \gamma_H \neq 1$** (specifically Schroer's fiducial $u_1 = 9\text{ km s}^{-1}, \gamma_H = 2.7$), the Zone-1/interface terms in Eq. (13) combine in the $u_1 H_1/D_1 \ll 1$ regime into the **adiabatically renormalized effective speed** $u_{2,\rm eff} = u_1 + \frac{2+\gamma_H}{3}(u_2 - u_1) = 558.9\text{ km s}^{-1}$ (vs $u_2 = 360\text{ km s}^{-1}$), giving $C \approx D_1/H_1 + u_{2,\rm eff} + [D_2/(H_2-H_1)]\,\mathrm{Pe}_2/(e^{\mathrm{Pe}_2}-1)$. Note that replacing $u_2$ by $u_{2,\rm eff}$ in **both** Eq. (2) and the finite-$\mathrm{Pe}_2$ form is essential for accuracy at $u_1=9\text{ km s}^{-1}, \gamma_H=2.7$; evaluating literal $u_2$ without $u_{2,\rm eff}$ incurs a `+38.94%` error at 10 TV in $u_2/(1-e^{-\mathrm{Pe}_2})$ (while literal Eq. (2) as printed is `+9.70%` off due to partial cancellation):

| $R$ [GV] | $\mathrm{Pe}_2$ | $t_b=4D_2/u_2^2$ [Myr] | $u_1=0, \gamma_H=1$: $(f_{\rm ex}-f_{\rm Eq.2})/f_{\rm Eq.2}$ | $u_1=0$: Eq. (15) closed form err | $u_1=9, \gamma_H=2.7$: Eq. (2) printed (lit. $u_2$) | $u_1=9, \gamma_H=2.7$: lit. $u_2/(1-e^{-\mathrm{Pe}_2})$ | $u_1=9, \gamma_H=2.7$: Eq. (2) w/ $u_{2,\rm eff}$ | $u_1=9, \gamma_H=2.7$: $\mathrm{Pe}_2$ form w/ $u_{2,\rm eff}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 194.23 | 0.503 | 0.054% | `0.0` | +16.02% | +16.08% | +11.67% | +11.69% |
| 100 | 38.75 | 2.523 | 0.948% | `0.0` | +17.33% | +18.44% | +2.24% | +2.71% |
| 300 | 17.96 | 5.444 | 3.057% | `1.84e-16` | +23.04% | +26.80% | -0.17% | +1.42% |
| 1,000 | 7.73 | 12.645 | 9.347% | `0.0` | +25.54% | +37.28% | -4.38% | +0.70% |
| 10,000 | 1.54 | 63.376 | **26.647%** (`-21.04%` wrt exact) | **`0.0`** | **+9.70%** | **+38.94%** | **-15.11%** | **+0.16%** |

  (Evaluated at Schroer's fiducial $D_1=6.6\times 10^{28}(R/10\text{ GV})^{0.7}\text{ cm}^2\text{ s}^{-1}$, $D_2(10\text{ TV})/(H_2-H_1)=7.2\times 10^{28}\text{ cm}^2\text{ s}^{-1}\text{ kpc}^{-1}$, $H_1=5\text{ kpc}, H_2=14\text{ kpc}, u_2=360\text{ km s}^{-1}$. At 10 GV, the `+11.67%` offset in the $u_{2,\rm eff}$ columns comes from neglecting inner-halo advection $u_1$ in the Zone-1 propagator.)

- **(A) Power-law inhomogeneous halo proxy** ($D(z)=D_1(1+|z|/z_c)^\alpha, u=0, H\to\infty$, exact Bessel solutions verified by SymPy to $\le 3.25\times 10^{-16}$ for $\alpha\in\{1/2, 1, 4/3, 3/2\}$ and identically zero for $\alpha=2$):
  $$f_A(0,s)=\frac{K_\nu(\xi_0)}{2\sqrt{D_1 s}\,K_{\nu+1}(\xi_0)}\quad(\alpha<2),\qquad \nu=\frac{\alpha-1}{2-\alpha},\ \xi_0=\frac{2z_c}{2-\alpha}\sqrt{\frac{s}{D_1}},$$
  with $I_\mu/I_{\mu-1}$ for $\alpha>2$ ($\mu=(\alpha-1)/(\alpha-2)$), and exact power-law $f_A(0,s)=z_c/[D_1(1+\sqrt{1+4sz_c^2/D_1})]$ at $\alpha=2$. For $1<\alpha<2$, small-$s$ Bessel asymptotics yield $G_A(t)\propto t^{-1/(2-\alpha)}$; for $\alpha=2$, the branch point $s_b=-D_1/(4z_c^2)$ imposes an exponential cutoff $t^{-3/2}e^{-D_1 t/(4z_c^2)}$. Verified numerically on $[3000,10000]\text{ Myr}$:

| $\alpha$ | Measured $d\ln G/d\ln t$ | Analytic asymptote $-1/(2-\alpha)$ |
|---:|---:|---:|
| 1.200 | $-1.154$ | $-1.250$ |
| $4/3$ | $-1.373$ | **$-1.500$** (matches 3D CGM!) |
| 1.500 | $-1.806$ | $-2.000$ |
| 2.000 | $-22.846$ | exponential cutoff $e^{-D_1 t/(4z_c^2)}$ |

- **(C) Infinite 3D giant CGM disk** ($R_d$, uniform $D$, $R_H=z_H\to\infty$, Li & Taylor 2026 limit):
  $$G_C(t)=\frac{(4\pi Dt)^{-3/2}\,(\pi R_d^2)^{-1}\int_{\rm disk}e^{-|\mathbf{r}_{\rm obs}-\mathbf{r}'|^2/(4Dt)}\,d^2r'}{f_C(R_{\rm obs},0,s=0)}.$$
  At $R_{\rm obs}=0$, this reduces to $G_C(t)=\sqrt{D}/(R_d\sqrt{\pi t})\,(1-e^{-R_d^2/(4Dt)})$, verified against 2D quadrature to `7.99e-5` (integral `0.999974`).

### 1.2 Limiting-case & Talbot verification

- Small halo Talbot ($M=48$) vs 2000-term eigenfunction series: `9.44e-16`.
- Two-zone $(u_1,u_2\to 0, D_2=D_1, H_2=H)$ vs small halo: grammage `1.89e-11`, $G(t)$ `5.20e-11`.
- Two-zone $u_2\to\infty$ vs small halo of height $H_1$: `1.69e-10`.
- Talbot contour convergence on matched best-fit `B_eROSITA_H2_30` at 10 GV (vs $M=96$, [data/age_comparison.json](data/age_comparison.json)): `M=24: 4.69e-16`, `M=48: 0.0`, `M=96: 0.0`.
- Matched best-fit `B_eROSITA_H2_30` ($D_2/D_1=0.0190, u_2=294\text{ km s}^{-1}, H_1=21.90\text{ kpc}$) has $t_b = 4D_2/u_2^2 = 0.484\text{ Myr}$ ($\mathrm{Pe}_2=222.5$) at 10 GV and $9.42\text{ Myr}$ ($\mathrm{Pe}_2=11.43$) at 300 GV (vs `25.51` / `496.7 Myr`, `52.7×` larger, if $D_2=D_1$). Geometry-limited `B_eROSITA_H2_14` ($D_2/D_1=0.00194, L_2=0.5\text{ kpc}$) has $t_b=0.0278\text{ Myr}$ at 10 GV with virtually identical $\mathrm{Pe}_2 = 215.6$. See [fig1_age_distributions.png](fig1_age_distributions.png).

---

## 2. Non-Redundant Data, Cross-Sections, Gas Templates, and Transport Solvers

- **CRDB v4.2 data** ([data/SOURCES.md](data/SOURCES.md), fetched 2026-12-26T00:01Z; Maurin 2026 `arXiv:2609.07630`):
  - **Why non-redundant ratios:** Among the 5 elements `{Be, B, C, N, O}`, at most 4 elemental ratios are algebraically independent. Fitting all 6 AMS-02 ratios (`B/C, Be/C, Be/B, B/O, C/O, N/O`) as independent measurements counts information twice because `(B/O)/(C/O)` agrees with `B/C` to median `0.92%` (`rms(diff/err)=0.45`) and `(Be/C)/(B/C)` agrees with `Be/B` to median `1.43%` (`rms=0.55`).
  - **Primary non-redundant fit (`NR_2021`, 283 pts):** The homogeneous 7-year AMS-02 spanning tree (`2011/05–2018/05`, `2021PhR...894....1A`, $\phi=636.6\text{ MV}$): `Be/C` (67), `B/O` (66), `C/O` (67), `N/O` (66), plus all 17 published pre-AMS $^{10}\text{Be}/^9\text{Be}$ points (0.0374–1.52 GeV/n; per-dataset $\phi$). **Peer-reviewed AMS-02 $^{10}\text{Be}/^9\text{Be}$ returns 0 rows in CRDB v4.2** and is excluded from fitting. A **provisional** 14.5-year AMS-02 conference measurement covering `0.34–18.2 GeV/n` (`PoS(ECRS2026)015`, `doi:10.22323/1.528.0015`, Ocampo-Peleteiro for the AMS Collaboration, online 2026-11-13) has now been reported; because official numerical tables and systematic covariance matrices are not yet released, it is excluded from primary fitting and compared only as an explicitly labelled **provisional, digitized, unfitted** overlay (Sec. 4, [data/provisional_AMS02_ECRS2026_Be_ratios.csv](data/provisional_AMS02_ECRS2026_Be_ratios.csv)).
  - **Derived consistency checks (not fitted):** AMS-02 `B/C` (67 pts, 7-yr) and `Be/B` (66 pts, 5-yr `2011/05–2016/05`, $\phi=678.6\text{ MV}$).
  - **Alternative non-redundant spanning trees & covariance checks (Sec. 3.2):** `NR_BC_BeB` (`B/C, Be/B, C/O, N/O + 10Be/9Be`, 283 pts), `NR_O_star` (`Be/O, B/O, C/O, N/O + 10Be/9Be`, 282 pts), explicit shared-species statistical covariance on `NR_2021` (propagating shared `C` and `O` flux statistical variances from `crdb_AMS02_{C,O}_R.csv`, `max_abs_corr=0.0981`), and legacy 416-pt reconciliation.
  - **Out-of-sample (OOS) external checks:** `DAMPE B/C` (13 pts, 12.5–4160 GeV/n, $\phi=509.3\text{ MV}$), `CALET B/C` (20 pts, 9.2–2200 GeV/n, $\phi=517.0\text{ MV}$), `Voyager1-HET-Aend B/C` (5 pts, 0.024–0.085 GeV/n, $\phi=0.0\text{ MV}$ LIS).
- **Nuclear cross-sections:** `DRAGON2/Evoli2019` cumulative fragmentation table (`dragon2_frag_evoli2019.dat`, 187 pairs, 160 bins, 10–$10^6$ MeV/n) across the 14-isotope DAG (`56Fe, 28Si, 24Mg, 20Ne, 16O, 15N, 14N, 13C, 12C, 11B, 10B, 10Be, 9Be, 7Be`), plus Letaw et al. (1983) baseline inelastic XS (and a Tripathi 1996-style nuisance test with $-C_E$ overlap and isospin term $+0.91(A-2Z)/A$). ISM composition $n_{\rm He}/n_{\rm H}=0.10$, He nuclear enhancement `1.21`.
- **Gas templates:** 1D baseline $\Sigma_H=8.21\,M_\odot\text{ pc}^{-2}$ ($\mu_{\rm ISM}=1.4\,\Sigma_H=2.40\text{ mg cm}^{-2}$, Ferrière 2001 / Schroer 2026; sensitivity test at McMillan local `12.44`). 2D McMillan (2017): $M_H=1.23\times 10^{10}M_\odot$, $\Sigma_H(8.2)=12.44\,M_\odot\text{ pc}^{-2}$. 2D Nakanishi-like: $M_H=5.79\times 10^9 M_\odot$, $\Sigma_H(8.2)=7.17\,M_\odot\text{ pc}^{-2}$. CGM: Maller & Bullock (2004)-like cored power-law ($r_c=10\text{ kpc}, 3\beta=1.2$, $M_H(<250\text{ kpc})=1.01\times 10^{11}M_\odot$); eROSITA hot-only $\beta$-profile (Zhang et al. 2024 `2401.17308`, $M_H(<250\text{ kpc})=3.04\times 10^{10}M_\odot$).
- **Three unified solvers** ([src/transport_solvers.py](src/transport_solvers.py), all using $\gamma_{\rm inj}=2.25$ and exact particle-conserving Bethe–Bloch ionization loss):
  1. `solve_two_zone_1d`: Exact Zone-1/Zone-2 spatial propagator + Gauss–Legendre adjoint Green's function for $^{10}\text{Be}\to^{10}\text{B}$ (Schroer Eqs. 5–11) + backward-Euler upwind momentum PDE (`NE=480, n_z_quad=32`). Verified to `0.00` to `9.43e-16` relative error vs `f0_two_zone` (no losses). **Matched inner-halo extent bound:** $H, H_1 \le 25.0\text{ kpc}$ (with geometric constraint $H_1 \le \min(25.0, H_2 - 0.5)\text{ kpc}$ for two-zone models).
  2. `solve_selfgen_profile` + `solve_nuclei_on_1d_profile`: Coupled nonlinear steady-state Evoli et al. (2018) Eqs. (1)–(2) CR + Alfvén-wave PDEs ($D_{kk}=c_k|v_A|k^{7/2}W^{1/2}$ with dimensionless Kolmogorov outflow BC and symmetric Jacobi scaling, unit-tested to `3.65e-15`), upgraded to **conservative finite-volume discretization in $z$** (including smooth odd $v_A(z)=v_{A,\rm mag}(z)\tanh(z/h_d)$ and exact cell volumes), **variable-step second-order BDF2** in momentum $p$ (ionization) and $\ln p$ (adiabatic cooling) for both protons and heavy nuclei, an **$N_k$-independent wave injection kernel** centered at exact $\ln k_0$ ($\sigma_{\ln k}=0.25$, $l_0=10\text{ pc}$), a **fixed physical free-streaming ceiling** $D_{\max}=\frac{1}{3}c(20\text{ kpc})$ applied only when evaluating $D_{zz}$ (with a tiny $10^{-18}$ positivity floor inside the wave march), an **inner-invariant stretched $z$-grid** ($N_{z,\rm in}=72$ on $z\le 25\text{ kpc}$ plus log-spaced outer cells to $H_{\rm box}=70\text{ kpc}$), and **1D expanding flux-tube geometry** $A(z)=1+(z/R_d)^2$ using Evoli et al. (2018)'s fixed Galactic disk radius $R_d=10\text{ kpc}$ (zero extra free parameters; sensitivity check at $R_d=20\text{ kpc}$, and planar $A\equiv 1$ streaming-saturation diagnostic in Sec. 5). Production settings: $H_{\rm box}=70\text{ kpc}, N_{z,\rm in}=72, N_k=96, N_E=240\text{ (BDF2)}, \text{tol}=10^{-6}$ (converging in `63` iterations to `8.4e-7`).
  3. `solve_giant_halo_2d`: Finite-volume sparse `splu` cylindrical $(R,z)$ solver ($R_H=z_H=250\text{ kpc}$, `NR=38, Nz=38, NE=58`), extended to 0.015–5000 GeV/n with Bethe–Bloch loss, 14 isotopes, CGM templates, and optional hybrid outflow $u_2(z\ge H_1)$ (`BC_hybrid`).

---

## 3. Unified Head-to-Head Model Comparison

### 3.1 Stage 1 baseline fits (non-redundant 283 pts, diagonal total errors, fixed `DRAGON2/Evoli2019` XS, matched $H, H_1 \le 25\text{ kpc}$)

| Model | $k$ | $\chi^2$/dof | $\chi^2_{\rm red}$ | $\chi^2_{\rm tr}$ | AIC | BIC | `Be/C` (67) | `B/O` (66) | $^{10}$Be/$^9$Be (17) | `C/O` (67) | `N/O` (66) | Der `B/C` (67) | Der `Be/B` (66) | OOS `DAMPE` (13) | OOS `CALET` (20) | OOS `VOY1` (5) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `B_pub_fixed` (Schroer 2026 raw, $H_1=5$) | — | 909.7 | — | — | — | — | 533.5 | 135.3 | **71.1** | 111.0 | 58.7 | 104.2 | **312.6** | — | — | — |
| `S0_unbroken` ($H\le 25$, no break) | 6 | 386.9/277 | 1.40 | 234.6 | 398.9 | 420.8 | 116.9 | 103.9 | 13.8 | 72.0 | 80.3 | 143.5 | 80.7 | 151.5 | 23.4 | 14.0 |
| **`S1_break`** ($H\le 25$, interior $H=20.8$) | 8 | **201.7/275** | **0.73** | **97.9** | **217.7** | **246.9** | 65.0 | 17.3 | **15.6** | 57.3 | 46.5 | 51.9 | 86.8 | 18.4 | 16.3 | 11.1 |
| `S1_break_H13p5` (matched $H\le 13.5$) | 8 | 220.3/275 | 0.80 | 118.3 | 236.3 | 265.5 | 69.8 | 23.1 | 25.4 | 61.4 | 40.5 | 83.9 | 118.0 | 16.2 | 19.8 | 11.3 |
| **`B_eROSITA_H2_30`** (matched $H_1\le 25$) | 8 | **217.3/275** | **0.79** | **110.3** | **233.3** | **262.5** | 72.9 | **15.6** | 21.7 | 55.3 | 51.7 | **49.3** | 91.6 | 13.5 | 15.5 | 11.1 |
| **`B_eROSITA_H2_40`** (matched $H_1\le 25$) | 8 | **217.2/275** | **0.79** | **110.2** | **233.2** | **262.4** | 72.9 | **15.6** | 21.7 | 55.3 | 51.7 | **49.3** | 91.5 | 13.5 | 15.6 | 11.1 |
| `B_eROSITA_H2_14` (geom-lim $H_1\le 13.5$) | 8 | 242.3/275 | 0.88 | 137.1 | 258.3 | 287.4 | 76.2 | 21.4 | 39.5 | 59.2 | 46.0 | 76.9 | 112.3 | 16.7 | 15.5 | 11.1 |
| `B_eROSITA_D2eq1` ($H_2=30, D_2=D_1$) | 7 | 325.7/276 | 1.18 | 190.2 | 339.7 | 365.2 | 98.3 | 72.5 | 19.5 | 69.3 | 66.2 | 129.1 | 111.2 | 110.7 | 16.7 | 12.4 |
| `B_eROSITA_D2eq1_H2_14` ($H_2=14, D_2=D_1$) | 7 | 379.6/276 | 1.38 | 231.4 | 393.6 | 419.1 | 116.9 | 99.9 | 14.6 | 74.6 | 73.6 | 162.0 | 118.2 | 137.8 | 22.4 | 14.0 |
| `B_eROSITA_chis04` ($H_2=30, \chi_s=0.4$) | 8 | 216.0/275 | 0.79 | 118.1 | 232.0 | 261.2 | 79.8 | 15.5 | 22.7 | 59.4 | 38.6 | 59.4 | 95.9 | 11.1 | 17.6 | 21.4 |
| `B_eROSITA_chis04_H2_14` ($H_2=14, \chi_s=0.4$) | 8 | 272.1/275 | 0.99 | 172.6 | 288.1 | 317.3 | 91.9 | 30.8 | 49.8 | 68.2 | 31.3 | 114.8 | 152.1 | 18.1 | 23.6 | 25.0 |
| **`A_selfgen`** (Evoli+2018 PDE, $R_d=10$) | 7 | **293.3/276** | **1.06** | 161.5 | **307.3** | **332.8** | 77.3 | 72.7 | **11.5** | 81.5 | 50.2 | 200.3 | 272.4 | 82.0 | 30.0 | **10.9** |
| `A_selfgen_freen0` ($R_d=10, n_0$ free) | 8 | 293.1/275 | 1.07 | 161.4 | 309.1 | 338.3 | 77.3 | 72.7 | 11.5 | 81.5 | 50.2 | 200.1 | 272.1 | 82.0 | 30.0 | 10.9 |
| `A_selfgen_Rd20` ($R_d=20$ geom. check) | 7 | 264.5/276 | 0.96 | 141.4 | 278.5 | 304.0 | 67.2 | 54.1 | 20.2 | 72.8 | 50.3 | 139.5 | 177.1 | 76.8 | 21.7 | 10.9 |
| `C_McM_CGM_unbr` (2D CGM) | 5 | 785.3/278 | 2.82 | 581.1 | 795.3 | 813.6 | 353.8 | 204.5 | 22.8 | 81.5 | 122.8 | 231.9 | 109.7 | 71.8 | 20.5 | 1848.2 |
| `C_McM_CGM_br` (2D CGM+br) | 7 | 678.9/276 | 2.46 | 492.5 | 692.9 | 718.4 | 297.6 | 175.6 | 19.3 | 64.7 | 121.7 | 256.8 | 132.7 | **8.6** | 24.6 | 1687.3 |
| `C_Nak_CGM_br` (2D Nak+CGM) | 7 | 852.0/276 | 3.09 | 664.4 | 866.0 | 891.5 | 347.7 | 239.1 | 77.5 | 66.9 | 120.7 | 283.7 | 40.1 | 13.3 | 34.8 | 2097.3 |
| `C_McM_eROS_br` (2D eROS CGM) | 7 | 684.9/276 | 2.48 | 501.0 | 698.9 | 724.4 | 301.5 | 180.3 | 19.2 | 65.2 | 118.7 | 259.1 | 126.1 | **8.4** | 25.0 | 1709.3 |
| `C_McM_noCGM_br` (2D disk only) | 7 | 806.3/276 | 2.92 | 618.6 | 820.3 | 845.8 | 331.8 | 259.5 | 27.3 | 69.2 | 118.6 | 316.4 | 52.3 | 10.4 | 33.7 | 2173.7 |
| **`BC_hybrid`** (2D CGM+$u_2$) | 7 | **469.0/276** | 1.70 | 326.8 | 483.0 | 508.5 | 141.6 | 164.6 | 20.6 | 58.7 | 83.5 | 233.7 | 72.5 | 132.5 | 20.8 | 841.9 |

**Best-fit parameters & boundary hits (disclosed transparently):**
- `S0_unbroken`: $D_0(10\text{ GV})=17.2\times 10^{28}\text{ cm}^2\text{ s}^{-1}$, $\delta=0.566$, $H=14.57\text{ kpc}$ (interior), $u_1=12.8\text{ km s}^{-1}$, $(q_C,q_N)=(0.799, 0.065)$.
- `S1_break`: $D_0=17.2\times 10^{28}$, $\delta=0.732$, **$H=20.78\text{ kpc}$ (interior!)**, $u_1=21.2\text{ km s}^{-1}$, $R_b=113\text{ GV}$, $\delta_{\rm hi}=0.345$, $(q_C,q_N)=(0.796, 0.064)$.
- `S1_break_H13p5`: $D_0=12.4\times 10^{28}$, $\delta=0.689$, $H=13.50\text{ kpc}$ (capped), $u_1=19.5\text{ km s}^{-1}$, $R_b=130\text{ GV}$, $\delta_{\rm hi}=0.314$.
- `B_eROSITA_H2_30`: $D_0=17.9\times 10^{28}$, $\delta_1=0.865$, **$H_1=21.90\text{ kpc}$ (interior!)**, $u_1=22.4\text{ km s}^{-1}$, $u_2=294\text{ km s}^{-1}$, $D_2/D_1=0.0190$, $(q_C,q_N)=(0.793, 0.063)$. (`B_eROSITA_H2_40` is identical except $D_2/D_1=0.0425$, preserving $(D_2/D_1)/L_2=0.00235\text{ kpc}^{-1}$.)
- `B_eROSITA_H2_14` (geometry-limited): $D_0=12.4\times 10^{28}$, $\delta_1=0.809$, $H_1=13.50\text{ kpc}$ (bound `H2-0.5`), $u_1=20.8\text{ km s}^{-1}$, $u_2=326\text{ km s}^{-1}$, $D_2/D_1=0.00194$.
- `B_eROSITA_chis04` ($H_2=30$): $D_0=22.9\times 10^{28}$, $\delta_1=0.900$ (bound), $H_1=25.00\text{ kpc}$ (bound), $u_1=29.1\text{ km s}^{-1}$, $u_2=690\text{ km s}^{-1}$, $D_2/D_1=0.0261$ (reproducing Schroer's qualitative shift $u_2\to 600\text{--}700\text{ km s}^{-1}$ when $\chi_s=0.4\text{ g cm}^{-2}$ without the $H_2=14$ geometric penalty!).
- `A_selfgen` (converged FV+BDF2, $R_d=10\text{ kpc}$, $H_{\rm box}=70\text{ kpc}$): $B_0=8.00\,\mu\text{G}$ (upper bound), $z_{\rm gas}=0.30\text{ kpc}$ (lower bound), $\xi_W=1.28\times 10^{-3}$ ($\log_{10}\xi_W=-2.891$, interior), $\epsilon_{\rm CR}=0.305$ (interior), **$v_{A,\max}=16.4\text{ km s}^{-1}$** (interior; correcting the earlier non-conservative disk-advection bug that masked $v_{A,\max}\approx 92\text{ km s}^{-1}$), $(q_C,q_N)=(0.810, 0.068)$. Emergent halo (`3–12 kpc` $\alpha_{\rm eff}$ / `10–40 kpc` $\alpha_{\rm outer}$): `10 GV: z_c=2.62 kpc, α=1.26/2.86`; `100 GV: 1.98 kpc, 1.56/2.66`; `300 GV: 1.87 kpc, 1.65/2.57`; `1000 GV: 1.82 kpc, 1.70/2.52`. Freeing $n_0$ (`A_selfgen_freen0`, $\log_{10}n_0=-2.50$ bound) gives virtually identical $\chi^2=293.1/275$. Widening the flux-tube expansion scale to $R_d=20\text{ kpc}$ (`A_selfgen_Rd20`) yields strictly interior parameters ($B_0=7.50\,\mu\text{G}, z_{\rm gas}=0.54\text{ kpc}, \xi_W=9.05\times 10^{-4}, \epsilon_{\rm CR}=0.202, v_{A,\max}=16.7\text{ km s}^{-1}$; `100–1000 GV: z_c=2.03–2.18 kpc, α_eff=1.14–1.36, α_outer=2.09–2.14`) and $\chi^2=264.5/276$ (`AIC=278.5`), while freeing Evoli et al. (2018)'s turbulence injection scale $l_0\in[5,150]\text{ pc}$ (`A_selfgen_freel0`, $k=8, R_d=10\text{ kpc}$, [data/deep_checks.json](data/deep_checks.json)) relieves the $B_0$ and $z_{\rm gas}$ bounds ($B_0=3.23\,\mu\text{G}, z_{\rm gas}=0.53\text{ kpc}, \xi_W=7.80\times 10^{-4}, \epsilon_{\rm CR}=0.096, v_{A,\max}=15.6\text{ km s}^{-1}, l_0=149.9\text{ pc}$) and improves $\chi^2$ to `243.9/275` (`AIC=259.9`, $^{10}\text{Be}/^9\text{Be}=14.2$, $r(10/0.5)=2.445$) — still trailing `S1_break` (`+42.2`) and `B_eROSITA_H2_30` (`+26.6`).
- `C_McM_CGM_br`: $D_0(1\text{ GV})=8.78\times 10^{28}$, $\delta=0.491$, $R_d=9.17\text{ kpc}$, $R_b=419\text{ GV}$, $\delta_{\rm hi}=0.144$ (`OOS DAMPE=8.6/13` vs `VOY1=1687/5`). `BC_hybrid`: $D_0=5.80\times 10^{28}$, $\delta=0.587$, $R_d=32.0\text{ kpc}$ (bound), $H_1=1.50\text{ kpc}$ (bound), $u_2=37.6\text{ km s}^{-1}$.

See [fig2_model_fits.png](fig2_model_fits.png) and [fig4_selfgen_and_10be7be.png](fig4_selfgen_and_10be7be.png).

### 3.2 Diagnostics: $H_2$-invariance plateau, $H/H_1$ profiles, spanning-tree/covariance robustness, and $R\ge 10\text{ GV}$ test

- **Updated $H_2$-invariance plateau ($H_1 \le \min(25, H_2 - 0.5)$, `NE=480`):** Removing the earlier artificial $H_1 \le 15\text{ kpc}$ cap shows that the previous plateau at $H_1 = 15.0\text{ kpc}$ ($\chi^2 = 396.1$ on 416 pts) was a bound artifact. With matched $H_1 \le 25\text{ kpc}$, $H_2 = 10, 14, 20\text{ kpc}$ are **geometry-limited** ($H_1 = H_2 - 0.5$), while the **true unconstrained $\mathrm{Pe}_2 \gg 1$ $H_2$-invariance plateau** begins at $H_2 \ge 25\text{--}30\text{ kpc}$ around an interior optimum $H_1 \approx 21.9\text{ kpc}$ (283-pt) / $23.0\text{ kpc}$ (416-pt), keeping $(D_2/D_1)/(H_2 - H_1)$ invariant across a $4\times$ span in $H_2$:

| $H_2$ [kpc] | 283-pt $\chi^2$ | 283-pt $H_1$ [kpc] | 283-pt $(D_2/D_1)/L_2$ [kpc$^{-1}$] | 283-pt $u_2$ [km/s] | 416-pt $\chi^2$ | 416-pt $H_1$ [kpc] | 416-pt $(D_2/D_1)/L_2$ [kpc$^{-1}$] | Regime |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 10 | 291.7 | 9.50 | 0.00559 | 360 | 546.6 | 9.50 | 0.00684 | Geometry-limited ($H_1=H_2-0.5$) |
| 14 | 242.3 | 13.50 | 0.00385 | 326 | 421.4 | 13.50 | 0.00453 | Geometry-limited ($H_1=H_2-0.5$) |
| 20 | 218.8 | 19.50 | 0.00263 | 301 | 358.7 | 19.50 | 0.00297 | Geometry-limited ($H_1=H_2-0.5$) |
| 25 | **217.3** | **21.89** | **0.00234** | 294 | **352.1** | **23.01** | **0.00246** | **Unconstrained $H_2$-invariance plateau** |
| 30 | **217.3** | **21.90** | **0.00234** | 294 | **352.0** | **23.03** | **0.00246** | **Unconstrained $H_2$-invariance plateau** |
| 40 | **217.2** | **21.90** | **0.00235** | 294 | **351.9** | **23.02** | **0.00247** | **Unconstrained $H_2$-invariance plateau** |
| 50 | **217.2** | **21.90** | **0.00236** | 294 | **351.9** | **23.01** | **0.00248** | **Unconstrained $H_2$-invariance plateau** |
| 100 | **216.9** | **21.86** | **0.00238** | 293 | **351.5** | **22.95** | **0.00250** | **Unconstrained $H_2$-invariance plateau** |

- **Fixed-$H_1$ (`B`, $H_2=H_1+15\text{ kpc}$) and fixed-$H$ (`S1`) scans on 283-pt `NR_2021` (fixed `DRAGON2/Evoli2019` XS):**
  - `S1_break`: $H=4\to 5\to 8\to 12\to 16\to 20\to 22\to 25\text{ kpc}$ gives $\chi^2=482.8\to 410.7\to 294.6\to 232.0\to 208.5\to \mathbf{201.8}\to 202.0\to 204.9$ ($^{10}\text{Be}/^9\text{Be}: 107.4\to 16.1\to 14.0$), exhibiting a clean interior minimum at $H\approx 20.8\text{ kpc}$.
  - `B_eROSITA`: $H_1=3\to 5\to 8\to 12\to 15\to 20\to 22\to 25\text{ kpc}$ gives $\chi^2=630.2\to 447.4\to 325.2\to 255.8\to 232.4\to 218.1\to \mathbf{217.3}\to 219.0$ ($^{10}\text{Be}/^9\text{Be}: 146.4\to 21.6\to 18.6$), exhibiting an analogous interior minimum at $H_1\approx 21.9\text{ kpc}$.
- **Non-redundant spanning-tree robustness, shared-species covariance, and legacy 416-pt reconciliation (`NE=480`):**

| Dataset / Covariance | $N_{\rm pts}$ | `S1_break` ($H\le 25$) | `S1_break_H13p5` ($H\le 13.5$) | `B_eROSITA_H2_30` ($H_1\le 25$) | `B_eROSITA_H2_14` ($H_1\le 13.5$) | $\Delta\chi^2$ (`B30 − S1`) | $\Delta\chi^2$ (`B14 − S1`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`NR_2021` (`Be/C, B/O, C/O, N/O + 10Be`, primary diag)** | 283 | **201.7** ($H=20.8$) | 220.3 | **217.3** ($H_1=21.9$) | 242.3 | **+15.6** | +40.6 |
| `NR_2021` + shared-species stat cov (`max_corr=0.098`) | 283 | **200.5** | — | **216.2** | 240.9 | **+15.6** | +40.4 |
| `NR_BC_BeB` (`B/C, Be/B, C/O, N/O + 10Be`, diag) | 283 | **217.9** ($H=25.0$) | 265.9 | **227.3** ($H_1=23.6$) | 268.4 | **+9.4** | +50.5 |
| `NR_O_star` (`Be/O, B/O, C/O, N/O + 10Be`, diag) | 282 | **198.3** ($H=23.3$) | 232.9 | **213.5** ($H_1=24.0$) | 254.2 | **+15.2** | +55.9 |
| Legacy redundant 6-ratio set (diag, for reconciliation) | 416 | 327.8 ($H=24.6$) | 408.9 | 352.0 ($H_1=23.0$) | 421.4 | +24.3 | +93.6 |

  Every non-redundant spanning tree yields the exact same modest matched-extent diagonal gap (`+9.4` to `+15.6`), and incorporating shared-`C`/`O` statistical cross-ratio covariances shifts $\Delta\chi^2$ by only `0.02` (`15.62 → 15.64`).
- **Fair $R\ge 10\text{ GV}$ and advective giant-CGM check:**
  - Restricting to $R\ge 10\text{ GV}$ (201 non-redundant AMS-02 points, excluding $^{10}\text{Be}/^9\text{Be}$): `C_McM_CGM_br = 88.0` (`10–100 GV`: **`31.7/120`**; out-of-sample $^{10}\text{Be}/^9\text{Be}$ eval: **`28.2/17`**) vs `S1_break = 96.9` and `B_eROSITA_H2_30 = 108.8`.
  - Adding disk-driven inner advection $u_1$ + break directly to the 250-kpc giant CGM halo (`C_McM_CGM_br_adv`, $k=8$, [data/deep_checks.json](data/deep_checks.json)) slashes its full-range $\chi^2$ by `-393.4` (`678.9 → 285.5/275`, $\chi^2/\text{dof}=1.04$, $D_0=3.66\times 10^{28}$, $\delta=0.702$, $R_d=31.9\text{ kpc}$, $u_1=36.3\text{ km s}^{-1}$, $R_b=138\text{ GV}$, $\delta_{\rm hi}=0.319$), directly confirming that omitted $2\text{--}10\text{ GV}$ advection caused pure-diffusion `C`'s full-range penalty; however, the strong $36.3\text{ km s}^{-1}$ disk wind shortens low-energy $^{10}\text{Be}$ residence time ($^{10}\text{Be}/^9\text{Be}=45.3/17$, `0.165` at `0.5 GeV/n`, flattening $r(10/0.5)$ from `2.607` to `2.075`) and leaves it behind `S1`/`B_H2_30` both diagonally (`+68–84`) and under correlated errors (`240.2/309.8/414.7`).

### 3.3 Stage 2: Correlated systematic covariance sensitivity ($\mathrm{Cov}_{ij}=\delta_{ij}\sigma_{\rm stat,i}^2+\sigma_{\rm syst,i}\sigma_{\rm syst,j}e^{-|\log_{10}(E_i/E_j)|/\ell}$)

| Dataset & $\ell$ [dec] | `S0` (refit) | `S1_break` ($H\le 25$) | `B_H2_30` ($H_1\le 25$) | `B_H2_14` ($H_1\le 13.5$) | `A_selfgen` ($R_d=10$, eval / **refit**) | `C_McM_CGM_br` (eval / refit) | `BC_hybrid` (eval) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`NR_2021` (283 pts), $\ell=0.5$** | 259.7 | **198.4** (AIC **214.4**) | **200.3** (AIC 216.3) | 220.2 | 212.3 / **210.8** (AIC 224.8) | 358.0 / — | 297.5 |
| **`NR_2021` (283 pts), $\ell=1.0$** | 339.2 | **260.3** (AIC **276.3**) | **260.9** (AIC 276.9) | 286.9 | 274.8 / **271.6** (AIC 285.6) | 496.3 / 496.6 | 398.1 |
| **`NR_2021` (283 pts), $\ell=2.0$** | 460.3 | 349.8 (AIC 365.8) | **347.9** (AIC **363.9**) | 381.3 | 368.6 / **360.4** (AIC 374.4) | 742.8 / — | 571.7 |
| `NR_2021` wider bound ($H,H_1\le 40, H_2=50$), $\ell=0.5/1.0/2.0$ | — | 198.3 / 260.1 / 349.5 | **196.9 / 256.6 / 343.7** | — | — | — | — |
| `NR_2021` joint 2D cov ($\ell=0.5$, $\rho_{\rm shared}=0.0/0.3/0.5$) | — | 198.3 / 204.4 / 234.0 | 200.1 / 207.8 / 240.0 | 219.9 / 227.4 / 261.1 | — | — | — |
| `NR_2021` joint 2D cov ($\ell=1.0$, $\rho_{\rm shared}=0.0/0.3/0.5$) | — | 259.4 / 263.9 / 297.6 | 260.0 / 266.9 / 303.6 | 285.9 / 293.3 / 332.8 | — | — | — |
| `NR_BC_BeB` (283 pts), $\ell=0.5 / 1.0 / 2.0$ | — | 195.4 / 242.6 / 307.1 | **194.3 / 241.3 / 306.2** | 205.2 / 253.0 / 318.7 | — | — | — |
| `NR_O_star` (282 pts), $\ell=0.5 / 1.0$ | — | 182.2 / 234.5 | **183.8 / 233.5** | 208.1 / 264.4 | — | — | — |
| Legacy 416 pts, $\ell=0.5 / 1.0 / 2.0$ | — | 301.8 / 387.8 / 510.0 | **302.3 / 387.4 / 508.5** | 328.0 / 417.1 / 542.2 | — | — | — |

Extended checks in [src/deep_checks.py](src/deep_checks.py) ([data/deep_checks.json](data/deep_checks.json)) establish three key results under correlated systematics: (i) across all three spanning trees and the legacy 416-pt set, matched `S1_break` and `B_eROSITA_H2_30` tie within $|\Delta\chi^2| \le 1.9$ (and remain within $+0.6$ to $+6.0$ even under joint 2D energy × shared-species covariance up to $\rho_{\rm shared} = 0.5$); (ii) lifting the matched bound to $H, H_1 \le 40\text{ kpc}$ ($H_2 = 50\text{ kpc}$) yields unconstrained interior optima ($H \approx 27\text{ kpc}$ vs $H_1 \approx 33\text{--}35\text{ kpc}$) with `B` ahead by `-1.4 / -3.5 / -5.8`, confirming the tie is not an artifact of the `25 kpc` cap; and (iii) **full correlated-covariance refits of converged `A_selfgen`** ($R_d=10\text{ kpc}, k=7$; $B_0=7.99/7.52/6.30\,\mu\text{G}$, $v_{A,\max}=17.1\text{--}17.5\text{ km s}^{-1}$, $^{10}\text{Be}/^9\text{Be}=11.4\text{--}11.6/17$, $r(10/0.5)=2.975\text{--}3.000$) reach `210.8 / 271.6 / 360.4` (`AIC = 224.8 / 285.6 / 374.4`), narrowing the diagonal gap substantially (`+91.6 → +10.5–12.5`) yet **no longer tying or beating `S1_break` and `B_eROSITA_H2_30` in AIC** (`+8.5` to `+10.5` AIC behind the leader at every $\ell$).

### 3.4 Stage 3: Cross-section, gas, inelastic, solar-modulation, and $\gamma_{\rm inj}$ nuisance tests (283-pt `NR_2021`, `NE=480`)

- **5-nuisance XS profile likelihood** (Gaussian priors $\sigma_{\rm frag}=0.10, \sigma_\delta=0.03, \sigma_{\rm Be}=0.10, \sigma_{^{10}\text{Be}}=0.15, \sigma_{^9\text{Be}}=0.15$):
  - `S1_break`: data **`138.8`**, prior `16.8`, total **`155.6`**, **$H=11.91\text{ kpc}$**, $D_0=14.0\times 10^{28}$, $\delta=0.711$, $u_1=35.1\text{ km s}^{-1}$ (`frag=1.299, frag_δ=+0.008, be=0.853, be10=1.004, be9=1.356`).
  - `B_eROSITA_H2_30`: data **`138.9`**, prior `21.1`, total **`160.0`**, **$H_1=12.50\text{ kpc}$**, $D_0=15.5\times 10^{28}$, $\delta_1=0.860$, $u_1=35.8\text{ km s}^{-1}$, $u_2=422\text{ km s}^{-1}$ (`frag=1.329, frag_δ=+0.025, be=0.844, be10=1.024, be9=1.401`).
  - `B_eROSITA_H2_14`: data **`138.9`**, prior `21.2`, total **`160.0`**, **$H_1=12.40\text{ kpc}$** (strictly interior below `13.5 kpc` — so `H2=14` and `H2=30` converge to the exact same XS-profiled optimum!).
  - `A_selfgen` (converged $R_d=10\text{ kpc}, k=7$, [data/deep_checks.json](data/deep_checks.json)): data **`161.9`**, prior **`14.1`**, total **`176.0`**, with all transport parameters pulling strictly interior to textbook Evoli+2018 scales ($B_0=2.05\,\mu\text{G}, z_{\rm gas}=1.17\text{ kpc}, \xi_W=1.19\times 10^{-4}, \epsilon_{\rm CR}=0.031, v_{A,\max}=22.8\text{ km s}^{-1}$) via `frag=1.329 (+3.3σ), frag_δ=+0.048 (+1.6σ), be=0.932, be10=0.952, be9=1.064`. Unlike `S1_break` vs `B_eROSITA` ($\Delta\chi^2_{\rm data}=0.1, \Delta\chi^2_{\rm tot}=4.4$), converged `A_selfgen` **does not tie** under XS profiling, trailing `S1_break` (`155.6`) by `+20.4` total (`+23.1` data) and `B_eROSITA` (`160.0`) by `+16.0` total (`+23.0` data).
- **One-at-a-time systematic variations (`NR_2021` 283-pt $\chi^2_{\rm tot}$, matched `S1_break` vs `B_H2_30` vs geometry-limited `B_H2_14`):**

| Variation | `S1_break` ($H\le 25$) | `S1` $^{10}$Be/$^9$Be | `B_H2_30` ($H_1\le 25$) | `B30` $^{10}$Be/$^9$Be | `B_H2_14` ($H_1\le 13.5$) | `B14` $^{10}$Be/$^9$Be | $\Delta\chi^2$ (`B30 − S1`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Baseline (`NE=480`) | **201.7** | 15.6 | **217.3** | 21.7 | 242.3 | 39.5 | **+15.6** |
| `EPOS_10Be_shift` (prim $/3$, sec $\times 3$) | 290.1 | 49.1 | 345.3 | 61.1 | 449.1 | 104.9 | +55.2 |
| `Tripathi_inel` (corrected, $-C_E$) | 245.2 | 13.5 | 260.1 | 16.5 | 305.0 | 33.0 | **+14.9** |
| `McMillan_SigmaH` ($12.44\,M_\odot\text{ pc}^{-2}$) | 207.0 | 19.8 | 225.8 | 31.0 | 303.6 | 60.9 | **+18.8** |
| $\phi - 100\text{ MV}$ (`536.6 MV`) | 190.7 | 14.9 | 204.7 | 20.6 | 225.3 | 35.4 | **+14.0** |
| $\phi + 100\text{ MV}$ (`736.6 MV`) | 213.2 | 16.3 | 230.2 | 22.7 | 259.9 | 43.6 | **+17.0** |
| $\gamma_{\rm inj}=2.15$ | 208.8 | 14.8 | 222.7 | 19.9 | 255.0 | 39.5 | **+13.9** |
| $\gamma_{\rm inj}=2.35$ | 196.2 | 16.6 | 213.5 | 23.7 | 232.1 | 39.4 | **+17.3** |

Matching halo extents reduces the apparent `McMillan_SigmaH` and `Tripathi_inel` penalties on `B` dramatically (`+96.6 → +18.8` and `+59.8 → +14.9`), confirming that the earlier large divergence under those variations was dominated by the $H_1 \le 13.5\text{ kpc}$ boundary cap.

---

## 4. $^{10}\text{Be}/^9\text{Be}$ (and $^{10}\text{Be}/^7\text{Be}$) Degeneracy-Breaking Forecasts and Comparison with Provisional AMS-02 Data

Using exact Sherman–Morrison marginalization over a multiplicative $^{10}\text{Be}/^9\text{Be}$ cross-section normalization nuisance in log-ratio space ($\mathrm{Cov} = \mathrm{diag}(\sigma_{\rm rel}^2) + \sigma_{\rm XS}^2 \mathbf{1}\mathbf{1}^T$, $\phi=600\text{ MV}$) on the revised 283-pt matched-extent fits, we quantify model separation for `HELIX` (8 bins, `0.2–3.0 GeV/n`), an `AMS-02`-range benchmark (12 bins, `0.4–12 GeV/n` — noting that `0.34–18.2 GeV/n` has already been measured **provisionally** in `PoS(ECRS2026)015`, while final peer-reviewed tables and systematic covariance matrices remain unpublished in CRDB v4.2), and a higher-energy `NextGen` benchmark (15 bins, `0.4–50 GeV/n`). See [fig3_10be9be_forecast.png](fig3_10be9be_forecast.png).

**Shape ratios (normalization-free):**
- $^{10}\text{Be}/^9\text{Be}$ at $(0.5, 2, 10, 40)\text{ GeV/n}$ and $r(10/0.5)$ / $r(40/2)$:
  - `S1_break`: `(0.131, 0.162, 0.279, 0.495)`, `2.125` / `3.046`
  - **`A_selfgen` (converged $R_d=10$):** `(0.144, 0.224, 0.434, 0.603)`, **`3.006`** / `2.688` (`A_selfgen_Rd20`: `3.158`)
  - **`B_eROSITA_H2_30` (matched):** `(0.136, 0.161, 0.260, 0.447)`, **`1.910`** / `2.783`
  - `B_eROSITA_H2_14` (geom-lim): `(0.154, 0.187, 0.312, 0.509)`, `2.029` / `2.724`
  - `C_McM_CGM_br`: `(0.122, 0.178, 0.317, 0.463)`, `2.607` / `2.605`
  - `BC_hybrid`: `(0.153, 0.208, 0.348, 0.490)`, `2.279` / `2.352`
- $^{10}\text{Be}/^7\text{Be}$ $r(10/0.5)$: `B_H2_30` `1.560`, `B_H2_14` `1.661`, `S1` `1.741`, `BC` `1.897`, `C` `2.129`, `A_selfgen` `2.491`.

**XS-marginalized $\Delta\chi^2$ benchmark table (`0%` / `10%` / `∞` pure-shape $\sigma_{\rm XS}$):**

| Model Pair | `HELIX 5%` | `HELIX 3%` | `AMS02-band 5%` | `AMS02-band 3%` | `AMS02-band 1.5%` | `NextGen 50 GeV/n 3%` | `NextGen 1.5%` |
|---|---|---|---|---|---|---|---|
| **`B_H2_30` vs `C`** | 63.7 / **57.2** / 57.0 | 176.9 / **158.5** / 158.3 | 97.0 / **69.3** / 68.7 | 269.6 / **191.4** / 190.9 | 1078.2 / **764.0** / 763.4 | 288.6 / **189.5** / 188.9 | 1154.4 / **756.1** / 755.6 |
| **`B_H2_30` vs `A`** | 160.3 / **90.1** / 87.9 | 445.3 / **246.3** / 244.1 | 620.7 / **147.9** / 138.0 | 1724.0 / **393.3** / 383.4 | 6896.1 / **1543.5** / 1533.4 | 2201.3 / **400.1** / 389.3 | 8805.1 / **1568.0** / 1557.2 |
| **`A` vs `C`** | 126.8 / **7.3** / 3.5 | 352.1 / **13.6** / 9.8 | 289.8 / **18.4** / 12.7 | 805.0 / **41.0** / 35.3 | 3220.0 / **147.0** / 141.2 | 1103.8 / **48.5** / 42.2 | 4415.0 / **175.1** / 168.7 |
| **`B_H2_30` vs `S1`** | 3.6 / **2.49** / 2.45 | 10.1 / **6.85** / 6.82 | 8.1 / **6.95** / 6.92 | 22.5 / **19.3** / 19.2 | 90.1 / **77.0** / 76.9 | 64.9 / **40.5** / 40.3 | 259.6 / **161.4** / 161.2 |
| `B_H2_14` vs `S1` (geom-lim) | 72.9 / **2.53** / 0.33 | 202.4 / **3.16** / 0.92 | 90.3 / **3.11** / 1.30 | 250.7 / **5.45** / 3.61 | 1002.9 / **16.3** / 14.4 | 241.8 / **32.5** / 31.2 | 967.0 / **126.1** / 124.9 |
| **`S1` vs `C`** | 38.2 / **36.0** / 35.9 | 106.0 / **99.8** / 99.8 | 52.1 / **34.5** / 34.2 | 144.7 / **95.2** / 94.9 | 578.8 / **379.8** / 379.4 | 147.7 / **122.6** / 122.4 | 590.7 / **489.8** / 489.6 |
| **`B_H2_30` vs `BC`** | 107.7 / **27.5** / 24.9 | 299.3 / **71.9** / 69.3 | 288.1 / **31.2** / 25.8 | 800.3 / **77.2** / 71.8 | 3201.3 / **292.6** / 287.1 | 835.6 / **115.3** / 110.9 | 3342.4 / **448.1** / 443.7 |
| `B_H2_30` vs `B_H2_14` | 56.1 / **2.66** / 0.99 | 155.9 / **4.44** / 2.74 | 112.9 / **4.53** / 2.28 | 313.7 / **8.61** / 6.32 | 1254.8 / **27.6** / 25.3 | 387.7 / **10.9** / 8.66 | 1550.8 / **36.9** / 34.6 |

**Sensitivity to energy-dependent $^{10}\text{Be}/^9\text{Be}$ XS slope uncertainty (exact rank-2 Woodbury marginalization, $\mathrm{Cov}=\mathrm{diag}(\sigma_{\rm rel}^2)+\sigma_{\rm XS}^2\mathbf{1}\mathbf{1}^T+\sigma_{\rm slope}^2\mathbf{x}\mathbf{x}^T$ with $x_i=\ln(E_i/2\text{ GeV/n})$, $\sigma_{\rm XS}=10\%$; [data/deep_checks.json](data/deep_checks.json)):**

| Model Pair | `AMS02-band 3%` ($\sigma_{\rm slope} = 0\% / 3\% / 5\%$) | `NextGen 50 GeV/n 3%` ($\sigma_{\rm slope} = 0\% / 3\% / 5\%$) |
|---|---:|---:|
| `B_H2_30` vs `S1_break` (baseline $H\approx 21\text{--}22\text{ kpc}$) | 19.3 / **1.4** / 0.5 | 40.5 / **1.9** / 1.2 |
| `B_H2_30_XS` vs `S1_break_XS` (XS-profiled $H\approx 12\text{ kpc}$, $r=2.022$ vs $2.159$) | 7.8 / **0.8** / 0.5 | 9.3 / **2.3** / 2.2 |
| **`B_H2_30` vs `C_McM_CGM_br`** | 191.4 / **27.2** / **19.7** | 189.5 / **134.9** / **133.8** |
| **`B_H2_30` vs `A_selfgen`** | 393.3 / **49.3** / **33.6** | 400.1 / **241.1** / **238.0** |
| **`S1_break` vs `C_McM_CGM_br`** | 95.2 / **21.5** / **18.2** | 122.6 / **121.2** / **121.1** |
| `A_selfgen` vs `C_McM_CGM_br` | 41.0 / **8.2** / 6.7 | 48.5 / **21.2** / 20.7 |

This reveals a sharp structural dichotomy: separating **inner-halo confinement (`S1`/`B_H2_30`) from extended power-law / giant-CGM confinement (`A`/`C`)** is **curvature-driven** (non-linear in $\ln E$) and survives even $\pm 5\%$ energy-dependent XS slope uncertainty (`Δχ² = 18.2–33.6` at AMS-02 `3%`, `121–238` at `50 GeV/n 3%`), whereas distinguishing `B_H2_30` from `S1_break` is nearly linear in $\ln E$ and requires controlling the $^{10}\text{Be}/^9\text{Be}$ XS energy slope to better than $\sim 1\text{--}2\%$.

### 4.1 Unfitted comparison with provisional AMS-02 Be isotope ratios (`PoS(ECRS2026)015`)

Ocampo-Peleteiro (for the AMS Collaboration, 29th ECRS, `PoS(ECRS2026)015`, `doi:10.22323/1.528.0015`, online 2026-11-13) has presented **provisional** 14.5-year AMS-02 $^{10}\text{Be}/^9\text{Be}$ and $^{10}\text{Be}/^7\text{Be}$ measurements spanning `0.34–18.2 GeV/n` (17 ratio bins centered at `0.42–16.9 GeV/n`, total errors `5.8–10.9%` across `0.4–10 GeV/n` and up to `20.4%` at `16.9 GeV/n`), covering our `0.4–12 GeV/n` AMS-02 benchmark band. Because these measurements are **provisional**, not yet in CRDB v4.2, and lack released numerical tables and systematic covariance matrices, they are **excluded from all fits** and compared below strictly as an **unfitted, provisional, diagonal-error check** using values digitized from lossless embedded Fig. 8a/8b images ([data/provisional_AMS02_ECRS2026_Be_ratios.csv](data/provisional_AMS02_ECRS2026_Be_ratios.csv), [data/deep_checks.json](data/deep_checks.json); overlaid on [fig3_10be9be_forecast.png](fig3_10be9be_forecast.png) and [fig4_selfgen_and_10be7be.png](fig4_selfgen_and_10be7be.png)):

| Model (unfitted, $\phi=600$ MV) | Model $r(10/0.5)$ ($^{10}$Be/$^9$Be) | Prov. $^{10}$Be/$^9$Be $\chi^2_{\rm raw}$ (17 pts) | Prov. $\chi^2_{\rm norm,10\%}$ | Prov. $\chi^2_{\rm shape}$ ($\sigma_{\rm XS}\to\infty$) | Optimal scale $\alpha_{\rm opt}$ | Prov. $^{10}$Be/$^7$Be $\chi^2_{\rm raw}$ | Prov. $^{10}$Be/$^7$Be $\chi^2_{\rm shape}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| *Provisional AMS-02 data (digitized)* | *1.905* (emp.) | — | — | — | — | *1.336* (emp. $r$) | — |
| **`B_eROSITA_H2_30`** (matched) | **1.910** | 112.3 | **19.2** | **15.1** | 1.221 | **52.0** | **31.2** |
| `B_eROSITA_H2_14` (geom-lim) | 2.029 | **21.5** | **16.1** | **15.8** | 1.044 | 75.4 | 44.5 |
| **`S1_break`** (small halo) | 2.125 | 95.6 | 22.9 | **19.7** | 1.190 | 62.4 | 58.0 |
| `BC_hybrid` (2D CGM+$u_2$) | 2.279 | 28.1 | 20.9 | 20.8 | 0.954 | 241.8 | 82.7 |
| `C_McM_CGM_br` (2D giant CGM) | 2.607 | 66.8 | **47.8** | **46.7** | 1.091 | 137.5 | 136.1 |
| `A_selfgen` (converged $R_d=10$) | 3.006 | 207.3 | **93.4** | **91.5** | 0.831 | 841.0 | 222.2 |
| `A_selfgen_Rd20` ($R_d=20$) | 3.158 | 116.7 | **110.8** | **110.8** | 0.942 | 455.1 | 255.5 |

**Provisional qualitative takeaway and robustness (`provisional_AMS02_robustness` in [data/deep_checks.json](data/deep_checks.json)):** Under diagonal total errors, the provisional AMS-02 $^{10}\text{Be}/^9\text{Be}$ energy rise ($r_{\rm emp}(10/0.5)\approx 1.905$) closely tracks the flatter inner-halo shapes of `B_eROSITA_H2_30` ($1.910$, pure-shape $\chi^2=15.1$), `B_eROSITA_H2_14` ($2.029$, `15.8`), and `S1_break` ($2.125$, `19.7`), with the `+19–22%` normalization offset ($\alpha_{\rm opt}=1.19\text{--}1.22$) echoing our Stage 3 XS-profiling shift toward $H\approx 12\text{ kpc}$; this diagonal ordering is stable across average solar modulation $\phi=500/600/700\text{ MV}$ (`B_H2_30`: `15.2/15.1/15.1`, `S1`: `21.1/19.7/18.5`, `C`: `54.3/46.7/40.2`, `A`: `102.5/91.7/82.1`). Under assumed bin-to-bin systematic correlations ($\ell=0.5\text{ dec}, f_{\rm syst}^2=50\%$ / $\ell=1.0\text{ dec}, f_{\rm syst}^2=80\%$ + 10% norm), `A_selfgen` remains disfavored (`49.9 / 61.5` vs `23.1 / 41.2` for `B_H2_30` and `23.1 / 40.0` for `S1`), while `C_McM_CGM_br`'s penalty narrows (`30.3 / 42.7`). Crucially, because the provisional total errors are `6–11%` (larger than our `3%` benchmark), adding a rank-2 Woodbury energy-dependent XS slope nuisance ($\sigma_{\rm slope}=0/3/5\%$ + 10% norm) leaves `B_H2_30` (`19.2/19.2/19.2`) and `S1` (`23.0/20.0/19.5`) unchanged while reducing `C_McM_CGM_br` (`47.9 → 19.0 → 13.9`) and `A_selfgen` (`93.6 → 29.3 → 18.0`). Thus, definitive discrimination still requires official peer-reviewed AMS-02 tables and systematic covariance matrices, tighter Be XS slope constraints, and higher-energy (`>20–50 GeV/n`) measurements.

---

## 5. Numerical Convergence, Box-Height Stability, & Cross-Code Benchmarks

### 5.1 Root-cause diagnosis of Round-1 Model A non-convergence & 1D planar streaming-saturation theorem

Reproducing the Round-2 reviewer diagnostics on the earlier Model A code (`chi2 = 231.6` at `72×72, NE=90, H_box=25` jumping to `361.0`/`472.9` at `NE=180/360`, `296.2` at `108×108 tol=1e-6`, and `1934.6`/`6469.2` at `H_box=45/70`) revealed **four numerical bugs** plus **one physical 1D-planar theorem**:
1. **First-order backward Euler at `NE=90`:** $O(1/N_E)$ discretization error in ionization/adiabatic cooling shifted `B/O` by `~3.6%` (`NE=90 → 1440` moved $\chi^2$ `231.6 → 579.8`). Fixed via vectorized variable-step **BDF2** in both proton (`solve_cr_f`) and heavy-nucleus (`solve_nuclei_on_1d_profile`) sweeps.
2. **`Nk`-dependent wave-injection kernel `g_k`:** Setting $\sigma_{\ln k}=1.5\,\Delta\ln k$ centered on the nearest grid node `logk[ik0]` changed the physical injection profile whenever `Nk` varied (`+65` $\chi^2$ jump at `108×108`). Fixed to constant physical width $\sigma_{\ln k}=0.25$ centered at exact $\ln k_0$.
3. **Non-conservative disk advection at `iz=0` and stretched-grid `dz_m`:** Omitting outgoing `+vA*I[0]` at `iz=0` while subtracting `-vA[0]*I[0]/dz_m` at `iz=1` injected a phantom disk particle source that masked an unphysically fast disk wind ($v_{A,\max}\approx 92\text{ km s}^{-1}$). Fixed via exact conservative finite-volume fluxes divided by cell volume `vol[i]` on all cells `0..Nz-2` with smooth odd $v_A(z)=v_{A,\rm mag}(z)\tanh(z/h_d)$ (forcing the physical disk speed $v_{A,\max}\approx 16.4\text{ km s}^{-1}$, matching Evoli et al. 2018's $15.4\text{ km s}^{-1}$).
4. **`H_box`-dependent wave floor injected inside the wave march + coarsening inner grid:** Clamping `F_cur >= W_floor_k` (with $D_{\max}=c H_{\rm box}/3$) at every `z`-step continuously injected artificial $1/H_{\rm box}$ turbulence into the outer halo while coarsening the inner `z`-grid. Fixed by evolving the wave PDE with a $10^{-18}$ positivity floor, applying a fixed physical ceiling $D_{\max}=\frac{1}{3}c(20\text{ kpc})$ solely when forming $D_{zz}$, and freezing the inner $z$-grid on $z\le 25\text{ kpc}$ independent of $H_{\rm box}$.
5. **1D planar streaming-saturation theorem:** Even with all four numerical bugs fixed, strictly planar 1D geometry ($A(z)\equiv 1$, uniform $B_0$, bounded $v_A\le v_{A,\max}$) cannot be $H_{\rm box}$-independent: for $z\gg h_d$ in the diffusive regime ($R\gtrsim 100\text{ GV}$), the escaping proton flux $-D_{zz}\partial_z f\approx Q_{\rm CR}/2$ is constant with $z$, so streaming growth $\Gamma_{\rm CR}W=\frac{16\pi^2 v_A}{3k B_0^2}p^4 v|\partial_z f|=\gamma_0(k)W$ never decays with $z$ and balances the nonlinear Kolmogorov cascade ($\propto W^{3/2}$) at a strictly positive asymptotic wave floor $W_\infty(k)>0$ (finite $D_\infty(R)<\infty$). Hence $\int_0^{H_{\rm box}} dz/D_{zz}$ grows linearly with $H_{\rm box}$ until $H_{\rm box}\gg D_\infty/v_A$ (hundreds of kpc), shifting `B/O` by `32.1%` across `H_box = 25–120 kpc` (`model_A_planar_box_diagnostic` below). Including 1D expanding flux-tube geometry $A(z)=1+(z/R_d)^2$ with Evoli et al. (2018)'s fixed disk radius $R_d=10\text{ kpc}$ (zero extra free parameters; planar for $z\ll R_d$, spherical $z^{-2}$ flux dilution for $z\gg R_d$) restores rapid outer-halo $D_{zz}(z)$ growth and achieves $<0.2\%$ box-height invariance across `25–120 kpc` (`0.015%` across `70–120 kpc`).

### 5.2 Refinement, box-height stability, and cross-code tables

Every solver was refined at least one step beyond production on the revised best-fit optima:

| Solver | Configuration (reference = bold top row) | $\chi^2_{\rm tot}$ | $r(10/0.5)$ | `max_rel` `B/O` | `max_rel` `Be/C` | `max_rel` `B/C` | `max_rel` `Be/B` | `max_rel` $^{10}$Be/$^9$Be |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **1D `B_H2_30`** | **`NE=960, n_z_quad=48`** | — | — | 0 | 0 | 0 | 0 | 0 |
| (backward-Euler $O(1/N_E)$) | **`NE=480, n_z_quad=32` (prod)** | 217.3 | 1.910 | **1.03%** | **1.01%** | **0.97%** | **0.097%** | **0.35%** |
| | `NE=240, n_z_quad=24` | — | — | 3.08% | 3.03% | 2.91% | 0.32% | 1.05% |
| | `NE=120, n_z_quad=24` | — | — | 7.15% | 7.01% | 6.73% | 0.61% | 2.33% |
| **1D `A_selfgen` grid** | **`Nz_in=108, Nk=144, NE=480, tol=1e-7`** (`72 it`) | 303.01 | 3.034 | 0 | 0 | 0 | 0 | 0 |
| ($R_d=10, H_{\rm box}=70$, BDF2) | **`Nz_in=72, Nk=96, NE=240, tol=1e-6` (prod)** (`63 it`) | **293.26** | **3.006** | **0.83%** | **0.85%** | **0.66%** | **0.21%** | **1.04%** |
| | `Nz_in=48, Nk=64, NE=120, tol=1e-4` (`46 it`) | 307.14 | 2.973 | 2.26% | 2.17% | 1.79% | 0.47% | 2.04% |
| **1D `A_selfgen` box** | **`H_box=120 kpc` (`72/96/240, tol=1e-6`)** | 293.23 | 3.0061 | 0 | 0 | 0 | 0 | 0 |
| ($R_d=10$ flux tube) | **`H_box=70 kpc` (prod)** | **293.26** | **3.0062** | **0.015%** | **0.015%** | **0.014%** | **0.001%** | **0.001%** |
| | `H_box=45 kpc` | 293.29 | 3.0064 | 0.037% | 0.037% | 0.035% | 0.001% | 0.003% |
| | `H_box=25 kpc` | 293.72 | 3.0081 | 0.193% | 0.191% | 0.185% | 0.008% | 0.039% |
| *Planar `A` diag.* ($R_d=\infty$) | `H_box = 120 / 70 / 45 / 25 kpc` (fixed params) | — | 2.41–2.78 | **0 / 12.8 / 21.7 / 32.1%** | — | — | — | — |
| **2D `C_McM_CGM_br`** | **`NR=Nz=50, NE=76, R_H=z_H=400 kpc`** | — | — | 0 | 0 | 0 | 0 | 0 |
| | **`NR=Nz=38, NE=58, R_H=z_H=250 kpc` (prod)** | 678.9 | 2.607 | **2.54%** | **2.15%** | **2.37%** | **0.49%** | **1.08%** |
| | `NR=Nz=30, NE=44, R_H=z_H=250 kpc` | — | — | 2.69% | 2.36% | 2.54% | 0.71% | 1.36% |
| | `NR=Nz=26, NE=38, R_H=z_H=250 kpc` | — | — | 3.17% | 2.54% | 2.38% | 0.70% | 0.57% |
| **Cross-code 1D vs 2D** | `uniform_slab, Nz=48, u=0, no losses` | — | — | — | — | 1.71% | — | 7.75% |
| **Cross-code 1D vs 1D-prof** | `Nz=120, h_d=0.10 kpc, u=0, no losses, w/ β(R)` | — | — | 2.19% | 2.18% | 2.12% | 0.78% | 16.88% (med 12.70%) |
| **Cross-code 1D vs 1D-prof** | `Nz=120, h_d=0.02 kpc, u1=20 km/s + full losses` | — | — | **1.57%** | **1.29%** | **1.35%** | **0.21%** | **5.47%** |
| **Cross-code 1D vs 1D-prof** | `Nz=120, h_d=0.10 kpc, u1=20 km/s + full losses` | — | — | **2.27%** | **2.51%** | **2.20%** | **0.80%** | 14.81% |

- **Direct refitted-optimum stability of converged `A_selfgen` (`A_selfgen_refit_stability` in [data/deep_checks.json](data/deep_checks.json)):** Beyond fixed-parameter refinement, directly refitting `A_selfgen` at `H_box = 120 kpc` (`72, 96, NE=240, tol=1e-6`) reproduces the `H_box = 70 kpc` optimum identically ($\chi^2 = 293.23$ vs `293.26`, $r(10/0.5)=3.0074$ vs `3.0062`, all 7 parameters unchanged to 4 decimals), and directly refitting on the refined grid `(Nz_in=108, Nk=144, NE=480, H_box=70 kpc, tol=1e-7)` yields $\chi^2 = 295.49$ (`Δχ² = +2.23`, `10Be/9Be = 11.6`), $r(10/0.5) = 3.0337$ (`+0.9%`), and interior parameters within `~1%` ($\log_{10}\xi_W=-2.900, \epsilon_{\rm CR}=0.309, v_{A,\max}=16.14\text{ km s}^{-1}$). Likewise, the correlated-covariance ($\ell=1.0$) and 5-nuisance XS-profiled optima are invariant across `H_box = 45–120 kpc` (`271.61/271.61/271.61` and `176.02/176.02/176.00`).
- **Why `1D` vs `1D-profile` differs on $^{10}\text{Be}/^9\text{Be}$:** At $T=0.103\text{ GeV/n}$, $^{10}\text{Be}$'s decay length is $L_{\rm dec}=0.252\text{ kpc}$, comparable to the Gaussian disk half-thickness $h_d=0.10\text{ kpc}$ used in `solve_nuclei_on_1d_profile` (vs zero-thickness $\delta(z)$ in `solve_two_zone_1d`). The exact analytic Gaussian-vs-delta attenuation factor $\exp(h_d^2/2L_{\rm dec}^2)\,\mathrm{erfc}(h_d/\sqrt{2}L_{\rm dec})=0.7483$ matches the measured attenuation (and shrinking $h_d$ to `0.02 kpc` cuts the `u1=20 km/s` $^{10}\text{Be}/^9\text{Be}$ difference to `5.47%` and stable ratios to `1.29–1.57%`).

---

## 6. Scope, Limitations, and Weakest Step

- **Strict scope:** Steady-state 1D (`S0, S1, A, B`) and 2D azimuthally symmetric (`C, BC`) isotropic diffusion solvers without diffusive reacceleration ($D_{pp}=0$), anisotropic/parallel-perpendicular GMF diffusion (e.g. UF23), 3D eROSITA bubble geometry, or cosmic-ray antiprotons/leptons/gamma rays. Peer-reviewed AMS-02 $^{10}\text{Be}/^9\text{Be}$ tables and covariance matrices are not yet in CRDB v4.2; the provisional `0.34–18.2 GeV/n` conference points (`PoS(ECRS2026)015`) are compared unfitted only.
- **Primary caveats & weakest step:**
  1. **Weakest step — Nuclear cross-section & energy-dependent systematics (plus thin-disk vs finite-$h_d$ offset):** Only `DRAGON2/Evoli2019` cumulative fragmentation XS were directly loaded (with `Letaw`/corrected-`Tripathi`-style inelastic and parameterized `be10_epos_shift` / 5-parameter nuisance profiling). Because `S1_break` and `B_eROSITA` (`H2=30` and `H2=14`) all drop from `H/H1 = 13.5–21.9 kpc` to `11.9–12.5 kpc` (and $\Delta\chi^2_{\rm data}\to 0.1$, $\Delta\chi^2_{\rm tot}\to 4.4$) under just 5 multiplicative/tilt XS nuisances, **absolute halo heights and `S1` vs `B` preference remain nuclear-XS limited**, and an energy-dependent $^{10}\text{Be}/^9\text{Be}$ XS slope error collapses the linear-in-$\ln E$ `B_H2_30` vs `S1_break` forecast. Likewise, finite disk thickness ($h_d=100\text{ pc}$) attenuates low-energy $^{10}\text{Be}$ by `~25%` at `0.1 GeV/n` relative to a $\delta(z)$ disk.
  2. **Model `A_selfgen` geometry & physical bounds:** Fixing all four numerical bugs and adding Evoli et al. (2018)'s $R_d=10\text{ kpc}$ 1D flux-tube dilution makes `A_selfgen` grid-converged (`<1.04%`, refined refit `295.49` vs `293.26`) and box-height invariant (`<0.015%` across `70–120 kpc`, `<0.19%` down to `25 kpc`). On fixed DRAGON2 XS with fixed $l_0=10\text{ pc}$, `A_selfgen` ($R_d=10$) hits $B_0=8.0\,\mu\text{G}$ and $z_{\rm gas}=0.30\text{ kpc}$ bounds (`chi2=293.3`; widening to $R_d=20\text{ kpc}$ gives strictly interior params and `264.5`, and freeing $l_0\in[5,150]\text{ pc}$ relieves $B_0\to 3.23\,\mu\text{G}, z_{\rm gas}\to 0.53\text{ kpc}$ with `243.9/275`, still trailing `S1_break` and `B_eROSITA_H2_30`), while under 5-nuisance XS profiling all parameters move strictly interior ($B_0=2.05\,\mu\text{G}, z_{\rm gas}=1.17\text{ kpc}, \xi_W=1.19\times 10^{-4}, v_{A,\max}=22.8\text{ km s}^{-1}$) yet total $\chi^2$ (`176.0`) still trails `S1_break` (`155.6`) and `B_eROSITA` (`160.0`). Anisotropic cascading, helium self-generation, or reacceleration in Model A remain open.
  3. **Model `C` pure-diffusion setup:** Evaluated without inner-halo $u_1$ advection or reacceleration (matching Li & Taylor 2026); restricting to $R\ge 10\text{ GV}$ brings `C_McM_CGM_br` (`88.0`) ahead of `S1_break` (`96.9`) and `B_eROSITA_H2_30` (`108.8`).
  4. **Solar modulation & covariance:** Force-field Gleeson–Axford approximation only; exponential correlation ansatz ($\ell=0.5, 1.0, 2.0\text{ dec}$), shared-species statistical covariance, and joint 2D energy × species covariance ($\rho_{\rm shared}\le 0.5$) rather than unreleased full AMS-02 systematic covariance matrices. Converged `A_selfgen` was fully refitted under $\ell=0.5, 1.0, 2.0\text{ dec}$ (`210.8/271.6/360.4`), while `BC_hybrid` was evaluated at its diagonal optimum (and `C_McM_CGM_br` refitted at $\ell=1.0$). Provisional AMS-02 `PoS(ECRS2026)015` comparisons use digitized Fig. 8 points with diagonal total errors pending official release.

## 7. Sources Consulted (all opened directly)

- Evoli, Blasi, Morlino & Aloisio (2018), *PRL* 121, 021102 — `https://arxiv.org/html/1806.04153`
- Schroer (2026) — `https://arxiv.org/html/2604.01815`
- Li & Taylor (2026) — `https://arxiv.org/html/2606.23317`
- Maurin, Ferronato Bueno & Derome (2022), *A&A* 667, A25 — `https://arxiv.org/abs/2203.07265`
- Maurin (2026), *EPJC* 86, 1446 (CRDB v4.2) — `https://arxiv.org/html/2609.07630`
- Chernyshov, Ivlev & Dogiel (2024), *A&A* 686, A165 — `https://arxiv.org/abs/2309.04772`
- Di Mauro, Korsmeier & Cuoco (2024), *PRD* 109, 123003 — `https://arxiv.org/abs/2311.17150`
- Zhao, Bi, Fang & Yin (2024), *PRD* 109, 083036 — `https://arxiv.org/abs/2402.04659`
- Ocampo-Peleteiro, J. (for the AMS Collaboration) (2026), *29th ECRS*, `PoS(ECRS2026)015`, `doi:10.22323/1.528.0015` — `https://pos.sissa.it/528/015/pdf` (provisional AMS-02 $^{10}\text{Be}/^9\text{Be}$ and $^{10}\text{Be}/^7\text{Be}$ over `0.34–18.2 GeV/n`)
- Data provenance: [data/SOURCES.md](data/SOURCES.md) (CRDB v4.2 REST API, DRAGON2 `Evoli2019` GitHub raw, and digitized provisional AMS-02 Fig. 8 overlay).
