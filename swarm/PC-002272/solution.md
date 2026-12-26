# PC-002272: Joint Accretion, Halo Assembly, and Clustering Corrections to Merger-Rate Bounds on Extended PBH Populations

## Executive Summary

We construct and converge a self-consistent, continuous-redshift coupled population calculation for an initial log-normal **number** distribution of primordial black holes (PBHs), $p_{N,i}(m_i; M_{c,N}, \sigma)$ with initial dark-matter mass fraction $f_i$, evolved from recombination ($z_{\rm rec}=1100$) to $z=0$ in Planck 2018 flat $\Lambda$CDM ($\Omega_m=0.315$, $\Omega_\Lambda=0.685$, $\Omega_b=0.0493$, $h=0.674$, $\sigma_8=0.811$, $n_s=0.965$, maximum baryonic fraction increment $F_{b,\max}=\Omega_b/\Omega_c=0.1855$). Coupling mass growth, compound-Poisson-boosted Sheth–Tormen halo assembly (bracketing **both** evolved `f^1_evol` and initial `f^1_init` Poisson seeding), cohort-resolved mass memory (2nd-order geometric-midpoint freezing in $\ln m$ and $\ln(1+z)$), cosmic baryon depletion, channel-exact binary orbital hardening ($e2$: $r^{3p/37}$, $e3$: $r^{p/7}$), evolving disruption $S_1(t_{\rm eq})S_2(t,f_z)$, early 2/3-body and collapsed-cohort-only late halo 2/3-body channels, and mass-ratio-modulated initial spatial clustering (Poisson $\xi_0=0$ vs. Dizon 2025 $q^{-6/5}$ scaling) against a calibrated LVK O1–O4a selection function (`LIGO-T2000012` ASDs, Ajith et al. 2008 IMR waveform, Finn & Chernoff 1993 projection CDF, scalar $c_{\rm cal}=0.7994$, public 86-event GWTC-4.0 catalog), we perform an exact three-way ablation:

- **Model A (Fixed masses):** Zero baryonic accretion; halo assembly tracked for late channels.
- **Model B (Separable / Konovalov & Postnov 2026 style):** Uncoupled accretion down to fixed $z_{\rm cut}=10$, no baryon depletion, no Poisson halo-assembly feedback, no early-binary orbital hardening, instantaneous virialization at $z_{\rm cut}=10$.
- **Model C (Jointly coupled):** Continuous redshift coupling of accretion, baryon depletion, Sheth–Tormen + PBH compound-Poisson white-noise halo assembly, cohort-resolved mass reshaping, channel-exact orbital hardening (Jeans-like constant specific AM $a\propto r^{-1}, p=7$ vs. zero-AM $a\propto r^{-3}, p=15$), global disruption $S_2(t,f_z)$, and collapsed-cohort-only late halo captures.

**Headline quantitative findings (production resolution `n_z=220` for BHL, `n_z=55` for PR/A, `n_m=31`, `n_v=24`, `n_Mh=80`, `n_sig_m=5.5`; `prod` vs `fine` `N_exp` = `0.62%`):**

1. **Park–Ricotti (PR) radiative feedback suppresses accretion shifts below $10^{-4}$:** At $(M_{c,N}=20\,M_\odot,\sigma=0.6,f_i=10^{-4})$, fractional mass growth is $\Delta M/M=3.410\times 10^{-5}$ ($c_{s,\rm in}=5$ km/s), $7.114\times 10^{-6}$ ($10$ km/s), $3.928\times 10^{-7}$ ($23$ km/s), $2.650\times 10^{-8}$ ($40$ km/s), and $2.268\times 10^{-9}$ ($c_{s,\rm in}=25c_s$, matching `2607.06737` Sec. 2.3). Across all 20 `PR_23` grid points in $M_{c,N}\in[1,100]\,M_\odot$, $\sigma\in[0,1.5]$, $f_{i,\max}^{(C)}/f_{i,\max}^{(A)}=1.000$ ($\Delta N_{\rm exp}/N_{\rm exp}\le 5.92\times 10^{-5}$ even at $c_{s,\rm in}=5$ km/s).
2. **Eddington-capped BHL ($\lambda_{\rm Edd}=1$, $\xi_0=0$, Jeans hardening) produces sign-flipping shifts vs. Model A and 4×–66× tighter bounds than separable Model B (robust across both `f^1_evol` and `f^1_init` Poisson brackets):**
   - **Vs. Model A (`f^1_evol`, Jeans):** Tightens at low initial mass ($0.014\times$ at $(1,0)$; $0.047\times$ at $(1,0.6)$; $0.110\times$ at $(3,0)$; $0.164\times$ at $(3,0.6)$), crosses near $10\,M_\odot$ ($1.009\times$ at $(10,0)$; $0.908\times$ at $(10,0.6)$), and relaxes at high mass ($7.55\times$ at $(30,0)$; $4.27\times$ at $(30,0.6)$; $31.69\times$ at $(100,0)$; $11.30\times$ at $(100,0.6)$). Under conservative **`f^1_init`** (no $D_{\rm iso}^2$ Mészáros growth on late-accreted baryons): $0.045\times$ at $(1,0)$, $0.024\times$ at $(1,0.6)$, $0.313\times$ at $(3,0)$, $3.36\times$ at $(10,0)$, $27.01\times$ at $(30,0)$, $18.03\times$ at $(30,0.6)$, $66.75\times$ at $(100,0)$. Zero-AM hardening (`f^1_evol`) tightens further to $0.0027\times$ at $(1,0)$, $0.406\times$ at $(10,0)$, and $4.42\times$ at $(30,0)$.
   - **Vs. separable Model B ($z_{\rm cut}=10$):** Coupled Model C is tighter at **19 of 20** grid points under **both** `f^1_evol` ($C_J/B = 0.015\text{–}0.307\times$; $1.719\times$ only at $(1,0)$) and `f^1_init` ($0.044\text{–}0.192\times$; $5.565\times$ only at $(1,0)$). Model B violates the cosmic baryon budget ($f_{z=0}-f_i>F_{b,\max}=0.1855$) at **18 of 20** `BHL_edd1` points, whereas Model C enforces it strictly (exhausting `100.0%` globally at **19/20** points, and `57.9%` at $(1,0)$).
3. **Apples-to-apples $z_{\rm cut}=10$ control isolates every mechanism:** Forcing $z_{\rm reion}=10$ in Model C (`f^1_evol`) matches $z_{\rm reion}=7$ identically at $M_{c,N}=10,30\,M_\odot$ and gives $C_{10,J}/B=0.010\text{–}0.056$ across all 6 benchmarks (`(3,0)`–`(30,1.0)`), proving the gap vs. Model B arises from cohort coupling + baryon depletion + Poisson halo assembly (up to $8.8\times$ at $(30,0)$: `7.17e-3` $\to$ `8.17e-4`) + orbital hardening, not the $z=10\to 7$ window. Removing the DM mini-halo boost collapses `BHL_edd1` growth to $\sim 1.00\times$ and recovers **Model A identically** (`6/6` benchmarks).
4. **Extended-mass `e3` dominance and main theoretical systematics:** In coupled `BHL_edd1`, promoted low-mass `e3` pairs contribute **44–92%** of LVK $N_{\rm exp}$ across all 20 grid points (`88–92%` for $M_{c,N}\ge 10\,M_\odot, \sigma\ge 0.6$, vs. $0.6\text{–}2.9\%$ in `PR_23`). Because Eq. (12) of `2605.15749` omits $\bar{\mathcal{F}}(m_1,m_2)$ and diverges as $(M/(2\langle m\rangle))^{-5.6813}$, `m_rat3_floor` $\in\{0.25,0.50,1.00\}$ shifts $f_{i,\max}^{(C)}$ by $[2.92,4.53,8.99]\times 10^{-4}$ at $(30,0.6)$ and $[1.59,5.06,12.6]\times 10^{-4}$ at $(30,1.0)$; a simple $P(m_3<\min(m_1,m_2))$ proxy suppresses the `e3` kernel by `0.144 / 0.209 / 0.371` across those floors.
5. **Initial clustering (`xi0=1`) & GWTC-4.0 catalog bounds:** With $G(q)=(1+\xi_0)q^{-6/5}$, $\xi_0=1$ boosts $\mathcal{R}_{e2}$ by $2.572\times$ at $(10,1.2,f_i=10^{-2})$ (pure $q^{-6/5}$: $3.215\times$). At $f_{i,\max}$, $\xi_0=1$ vs. $\xi_0=0$ shifts `BHL_edd1` `fC_J` by **`+0.07%` to `+9.41%`** (max at `(100,0)`; `<0.2%` at `(10,0.6)` and `(30,0.6)`), and shifts `PR_23` by **`-30.26%` (`(1,1.5)`) to `+67.28%` (`(1,0)`)** (within `±2.4%` for $M_{c,N}\ge 10\,M_\odot, \sigma\ge 0.6$ and `M_cN >= 30 Msun`). Treating all 86 public GWTC-4.0 events as potential PBHs ($N_{95}=102.9$) relaxes `PR_23` bounds by $6.55\text{–}8.84\times$ ($1.06\times 10^{-4}\to 7.27\times 10^{-4}$ at $(30,0.6)$).

![Joint accretion, halo assembly, and clustering summary](figures/coupled_ablation_and_Rz.png)

*Figure 1: (a) Coupled vs. fixed-mass bound ratio $f_{i,\max}^{(C)}/f_{i,\max}^{(A)}$ (`f^1_evol`) for PR-23 and Eddington-capped BHL (`Jeans`, `zero-AM`). (b) Channel-resolved $\mathcal{R}(z)$ at $(M_{c,N}=20\,M_\odot,\sigma=0.6,f_i=10^{-4})$ separating in-band early (`e2+e3`) from collapsed-cohort-only out-of-band IMBH late (`l2+l3`) channels. (c) Absolute 95% CL O1–O4a bounds at $\sigma=0.6,\xi_0=0$, showing both `f^1_evol` and `f^1_init` Poisson brackets alongside `2605.15749` O4a and GWTC-4.0 ultra-conservative ($N_{95}=102.9$) points. (d) Cohort-resolved $z=0$ mass reshaping $dF/d\ln m$ for `C_coupled BHL-1` vs. initial `p_{N,i}` (narrow notches in dashed `p_{N,i}` and sawtooth above $10^4\,M_\odot$ reflect histogramming 31 discrete mass nodes into 65 log bins).*

---

## 1. Source Verification & Equation Audit

Every cited equation was checked directly against cached arXiv HTML text in `.tmp/html/`:

1. **Carr, Iovino, Perna, Vaskonen & Veermäe (`arXiv:2601.06024v2`, 1 Apr 2026), Eq. (33):** Prints $f_{\rm PBH}^{-21/37} \psi(m_1)\psi(m_2)/(m_1 m_2)$, which equals `2605.15749` Eq. (11)'s $f_{\rm PBH}^{53/37}\psi(m_1)\psi(m_2)/(m_1 m_2)$ iff $\int \psi\,d\ln m = f_{\rm PBH}$ ($-21/37 = 53/37-2$). We normalize $\psi$ to $1$ and show $f^{53/37}$ explicitly.
2. **Andrés-Carcasona et al. (`arXiv:2605.15749v2`, 15 Jul 2026), Eqs. (11)–(12):**
   - Eq. (11): $\psi(m)\equiv \rho_{\rm PBH}^{-1} d\rho_{\rm PBH}/d\ln m$, so $[\psi(m_1)\psi(m_2)/(m_1 m_2)]dm_1 dm_2 = \psi(m_1)\psi(m_2)d\ln m_1 d\ln m_2$ (no $1/m^2$ factor; $\psi_w = w_N(1)w_N(2)\,m_1 m_2/\langle m\rangle_{N,i}^2$).
   - Eq. (12): early 3-body prefactor $7.9\times 10^4\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$ with $\gamma=1$, $\mathcal{K}=4$, $\gamma/(28/9-\gamma)=9/19$ (effective `1.497e5`), exponent $179/259 - 2122/333 = \mathbf{-5.6813}$ on $M/(2\langle m\rangle)$, $144/259+47/37$ on $f_{\rm PBH}$, $-27/37$ on $\langle m\rangle$, $-10/7$ on $4\eta$, and $-6/7$ on $t/t_0$. We omit $\bar{\mathcal{F}}(m_1,m_2)$ (using $q\le 100$) and audit both `m_rat3_floor` and a $P(m_3<\min(m_1,m_2))$ proxy below.
3. **Konovalov & Postnov (`arXiv:2607.06737v2`, 16 Nov 2026), Eqs. (1)–(13), (19)–(21), (34):** Dolgov–Silk Eq. (13) ($\int\psi\,dM=1$, $\gamma=1/(2\sigma^2)$); PR $c_s^{\rm in}=25c_s$ (Sec. 2.3); late 2-body Eq. (19) ($\delta_{\rm eff}=10^5$); late 3-body Eqs. (20)–(21) ($\delta_{\rm eff}=10^7$, $\kappa_{\min}=5$, $\gamma_a=2$, $\sigma_v=1$ km/s).
4. **Dizon (`arXiv:2506.06648v4`, 24 Nov 2025 / rev. Aug 2026), Eqs. (11), (19), (21)–(22), Fig. 1:** $\lambda=\delta_c/\sqrt{2\sigma_r}$ is dimensionally consistent; Eq. (22) ($n_p=0,\delta_c=0.56$) converges cleanly for $q\ge 1.5$ (`0.469, 0.324, 0.117, 0.0562, 0.0107` at $q=1.5,2,5,10,50$, matching $\sim 0.75 q^{-6/5}$), while the exact equal-mass endpoint $q=1$ ($w_1=w_2=1$) has a non-integrable $(\sigma_{\min}-\sigma_r)^{-1}$ pole. We therefore adopt the Fig. 1 fit $G(q)=(1+\xi_0)q^{-6/5}$.
5. **Context papers opened:** `arXiv:2610.28723v1` (Carr et al., Oct 2026, Poisson clusters & qualitative mass segregation), `arXiv:2412.11921v1` (Jangra, Dec 2024), `arXiv:2403.18895v1` (Agius et al., Mar 2024), `arXiv:2510.14877v2` (Agius et al., Feb 2026).

---

## 2. Physical Model & Numerical Method

Implementation: [pbh_coupled_solver.py](pbh_coupled_solver.py) and [control_z10_and_decomp.py](control_z10_and_decomp.py).

- **Background IGM & Accretion:** Smooth RecFast/ROM08 $T_{\rm gas}(z)=2.7255(1+z)/(1+137/(1+z))$ (floor $0.01 T_{\rm CMB}$) and $x_e(z)$ paired with the `SPIK20`-style streaming rms $v_{\rm rel}=30\min((1+z)/1000,1)$ km/s (`n_v=24` 3D Maxwellian quadrature). BHL (with field DM mini-halo dress $M_{\rm eff}/M=1+(1-f)3(1000/(1+z))$) and PR rates (with $r_B(c_{s,\rm in})$-enclosed halo mass) use **exact exponential RK2 in $\ln m$**.
- **Compound-Poisson halo assembly & cohort memory:** Eisenstein–Hu (1998) zero-baryon transfer ($\sigma_8=0.811$) plus exact compound-Poisson PBH white-noise variance:
  $$\sigma_{\rm iso}^2(M_h, z) = f_{\rm PBH}\left(\frac{\Omega_c}{\Omega_m}\right)\frac{\langle m^2\rangle_N/\langle m\rangle_N}{M_h}\,D_{\rm iso}^2(z), \qquad D_{\rm iso}(z) = 1 + \frac{3}{2}\frac{1+z_{\rm eq}}{1+z}.$$
  Because late-accreted baryons at $z\sim 10\text{–}30$ should not receive the full $z_{\rm eq}\to z$ Mészáros growth factor while pure Poisson seeding from initial PBHs ignores baryon-enhanced halo growth, we bracket **both** `f^1_evol` (using $(f_{\rm curr}, m_{\rm curr})$) and `f^1_init` (using $(f_i, m_i)$). Sheth–Tormen (1999) HMF is integrated with **trapezoid weights in $\ln M_h$** (`n_Mh=80`). Newly collapsed fractions $\Delta F_k$ freeze at 2nd-order geometric-midpoint mass $m_{\rm coh}=\sqrt{m_{\rm prev}m_{\rm curr}}$ and $z_{\rm coh}=\sqrt{(1+z_{\rm prev})(1+z)}-1$, conserving PBH number to $\le 2.2\times 10^{-16}$.
- **Channel-exact orbital hardening & cohort-local late rates:**
  - Early-binary counts (`base_e2_w`, `base_e3_w`) are fixed at formation $(f_i, m_i, \langle m\rangle_{N,i}, \langle m^2\rangle_{N,i}, S_1(f_i, G(q_i)))$.
  - For pair growth $r_{\rm pair}=\sqrt{(m_{1,f}/m_{1,i})(m_{2,f}/m_{2,i})}$ at fixed eccentricity $j=\sqrt{1-e^2}$, $a\propto r^{-\alpha}$ gives $t_{\rm GW}\propto r^{-p}$ with $p=4\alpha+3$ (`Jeans` $\alpha=1, p=7$; `zero-AM` $\alpha=3, p=15$). Because $P(t_i<T)\propto T^{3/37}$ for `e2` ($t^{-34/37}$) and $P(t_i<T)\propto T^{\gamma/7}$ for `e3` (`2605.15749` Eq. 12, $\gamma=1, t^{-6/7}$), the exact hardening boosts are:
    - **`e2`:** $r^{3p/37}$ (`Jeans`: $r^{21/37}$; `zero-AM`: $r^{45/37}$);
    - **`e3`:** $r^{p/7}$ (`Jeans`: $r^1$; `zero-AM`: $r^{15/7}$).
  - Global $S_2(t,f_{z,\rm global})$ disrupts early 2-body binaries; detector selection $\langle VT(z,m_1,m_2)\rangle$ is evaluated at accreted masses; **late halo 2/3-body captures (`L2`, `L3`) are strictly gated to virialized collapsed cohorts only (`cohorts_z >= z`)**, using cohort-local $f_c=\min(f_i\langle m\rangle_c/\langle m\rangle_i,1)$.
- **Selection function & GWTC-4.0:** `LIGO-T2000012` ASDs (`aligo_O3actual_L1.txt`, `aligo_O4low.txt`, HTTP 200; Zenodo `16740128`/`16740117` HTTP 403, not bypassed), Ajith et al. (2008) non-spinning IMR, Finn & Chernoff (1993) CDF (`200k` MC, seed `42`), $T_{\rm O3,eff}=0.90$ yr, $T_{\rm O4a}=0.3463$ yr, SNR threshold `8.0`, scalar **$c_{\rm cal}=0.7994$**; `GWTC-4.0` public catalog ([gwtc4_86_summary.json](data/gwtc4_86_summary.json)): `86/129` events complete (`FAR <= 0.68/yr`, $m_1\in[3.66,137.0]\,M_\odot$, $m_2\in[1.42,101.0]\,M_\odot$, $z_{\max}=1.06$, `235.7` d span).

### Table 1: Selection-Function Calibration & Blind Validation vs. `2605.15749` O4a

| Mode | $M$ or $M_{c,N}$ [$M_\odot$] | $\langle m\rangle_N$ [$M_\odot$] | Published $f_{\max}$ | Model $f_{\max}$ | Ratio (model/pub) |
|---|---:|---:|---:|---:|---:|
| Mono (cal.) | 0.6 | 0.6 | $5.863\times 10^{-3}$ | $3.506\times 10^{-3}$ | 0.598 |
| Mono (cal.) | 1.0 | 1.0 | $2.182\times 10^{-3}$ | $2.022\times 10^{-3}$ | 0.927 |
| Mono (cal.) | 3.0 | 3.0 | $7.114\times 10^{-4}$ | $6.720\times 10^{-4}$ | 0.945 |
| Mono (cal.) | 10.0 | 10.0 | $2.470\times 10^{-4}$ | $2.401\times 10^{-4}$ | 0.972 |
| Mono (cal.) | 30.0 | 30.0 | $1.067\times 10^{-4}$ | $1.083\times 10^{-4}$ | 1.015 |
| Mono (cal.) | 100.0 | 100.0 | $1.034\times 10^{-4}$ | $1.169\times 10^{-4}$ | 1.131 |
| Mono (cal.) | 200.0 | 200.0 | $2.409\times 10^{-4}$ | $2.603\times 10^{-4}$ | 1.080 |
| $\sigma=0.6$ (blind) | 1.0 | 1.2 | $3.694\times 10^{-3}$ | $1.435\times 10^{-3}$ | 0.389 |
| $\sigma=0.6$ (blind) | 3.0 | 3.6 | $7.506\times 10^{-4}$ | $4.643\times 10^{-4}$ | 0.619 |
| $\sigma=0.6$ (blind) | 10.0 | 12.0 | $2.530\times 10^{-4}$ | $1.702\times 10^{-4}$ | 0.673 |
| $\sigma=0.6$ (blind) | 30.0 | 35.9 | $1.454\times 10^{-4}$ | $1.063\times 10^{-4}$ | 0.731 |
| $\sigma=0.6$ (blind) | 100.0 | 119.7 | $2.196\times 10^{-4}$ | $1.644\times 10^{-4}$ | 0.749 |

---

## 3. Limiting Cases, Conservation, and Convergence Checks

### Table 2: Limiting-Case & Analytical Verification

| Test | Configuration | Result |
|---|---|---|
| Limit 1: Zero accretion C vs. A | $M_{c,N}=20,\sigma=0.6,f_i=10^{-3}$ | Relative diff in $N_{\rm exp}$ = **`9.044e-10`** |
| Limit 2: `2607`-style ($z_{\rm cut}=10$, PR, `edd=None`) | $f_{\rm ref}=10^{-4}, n_z=120$ | growth `1.000x`, $\mathcal{R}_{L2}=1.10\times 10^{-8}$, $\mathcal{R}_{L3}=5.18\times 10^{-12}$ |
| Limit 2: `2607`-style ($z_{\rm cut}=10$, BHL, `edd=1.0`) | $f_{\rm ref}=10^{-6}, n_z=120$ | growth `1.987e4x` ($f_{z=0}=0.0199$), $\mathcal{R}_{L2}=6.14\times 10^{-4}$, $\mathcal{R}_{L3}=3.19\times 10^{10}$ |
| Limit 2: `2607`-style ($z_{\rm cut}=10$, BHL, `edd=None`) | $f_{\rm ref}=10^{-6}$ (vs. $f_i=10^{-4}$)* | growth **`1.639e6x`** (`edd=None`, $e^{20}$ clip) vs. `1.352e4x` at $f_i=10^{-4}$* |
| Limit 3: Dizon+`xi0=1` vs. Poisson ($\xi_0=0$) | $M_{c,N}=10,\sigma=1.2,f_i=10^{-2}$, no acc. | $\mathcal{R}_{e2}$ ratio = **`2.572x`** (pure $q^{-1.2}$: `3.215x`; $0.75 q^{-1.2}$: `3.446x`) |
| Hardening ODE: Jeans ($\alpha=1$, `e2=21/37`, `e3=1`) | Exact integrating factor, $r_f\in\{2,5,10\}$, fixed $j$ | max rel. err **`1.57e-7`** (`e2`), **`2.77e-7`** (`e3`) |
| Hardening ODE: Zero-AM ($\alpha=3$, `e2=45/37`, `e3=15/7`) | Exact integrating factor, $r_f\in\{2,5,10\}$, fixed $j$ | max rel. err **`1.60e-7`** (`e2`), **`2.82e-7`** (`e3`) |
| Number conservation ($\sum_k\Delta F_k\sum_j w_{N,j}-1$) | All runs | $\le$ **`2.22e-16`** |

*\*Why $f_i=10^{-4}$ gave smaller `edd=None` growth (`1.352e4x`) than `edd=1.0` (`1.987e4x`): at $f_i=10^{-4}$ uncapped BHL pushes $f_{\rm curr}>1.0$ around $z\simeq 14.9$, shutting off the $(1-\min(f,1))$ DM mini-halo dress before $z=10$. At `2607.06737`'s $f_{\rm ref}=10^{-6}$ (or exact uncapped ODE), `edd=None` far exceeds `edd=1.0` (`1.639e6x`, still limited by the `exp(20)` step guard). On discrete log-$z$ grids, Model B's hard `z > z_cut_sep` step also overshoots $z=10$ slightly (`n_z=220`: $z_{\rm stop}=9.662$, `11,313x` vs. `9,996x` at `n_z=880`).*

### Table 3: Joint & Isolated Convergence (`C_coupled BHL_edd1`, $M_{c,N}=20\,M_\odot,\sigma=0.6,f_i=10^{-4}$)

| Sweep / Level | $(n_m,n_z,n_v,n_{M_h},n_{\sigma_m})$ | Growth $z=0$ | $F_{\rm halo}(0)$ | $N_{\rm exp,tot}$ | $\mathcal{R}_{\rm tot}(0)$ | Cons. err |
|---|---|---:|---:|---:|---:|---:|
| Joint `coarse` | $(17,55,14,40,4.5)$ | 1856.3865 | 0.96003 | 0.172415 | $1.264\times 10^7$ | `0.00e+00` |
| Joint `mid` | $(25,110,20,60,5.0)$ | 1856.4760 | 0.95939 | 0.166439 | $1.231\times 10^7$ | `2.22e-16` |
| **Joint `prod`** | **$(31,220,24,80,5.5)$** | **1856.4750** | **0.95916** | **0.165610** | **$1.214\times 10^7$** | **`1.11e-16`** |
| Joint `fine` | $(61,440,48,160,6.5)$ | 1856.4753 | 0.95904 | 0.164588 | $1.171\times 10^7$ | `1.11e-16` |
| Iso `n_z=55/110/220/440` | vary $n_z$ | 1856.38–.48 | 0.9598–.9591 | 0.1779 / 0.1708 / **0.1656** / 0.1640 | — | — |
| Iso `n_m=17/31/61` | vary $n_m$ | 1856.4751 | 0.9592 | 0.1630 / **0.1656** / 0.1657 | — | — |
| Iso `n_sig=4.5/5.5/6.5` | vary $n_{\sigma_m}$ | 1856.4751 | 0.9591–.9592 | 0.1654 / **0.1656** / 0.1662 | — | — |
| Iso `n_Mh=40/80/160/320` | vary $n_{M_h}$ | 1856.4751 | 0.9594–.9591 | 0.1653 / **0.1656** / 0.1657 / 0.1657 | — | — |
| Iso `n_v=14/24/48` | vary $n_v$ | 1856.4751 | 0.9592 | 0.1658 / **0.1656** / 0.1655 | — | — |

Production vs. `fine` agrees to **`0.621%`** in $N_{\rm exp,tot}$ (wrt `fine`; `0.617%` wrt `prod`) and **`3.679%`** in out-of-band $\mathcal{R}_{\rm tot}(0)$ (dominated by `R_L3`, reduced from `7.30%` after raising `n_sig_m` to `5.5` and excluding uncollapsed field PBHs). Isolated `prod` vs. finest drifts are `0.95%` ($n_z$), `0.04%` ($n_m$), `0.35%` ($n_{\sigma_m}$), `0.06%` ($n_{M_h}$), and `0.04%` ($n_v$).

---

## 4. Main Results: 3-Way Ablation, `z_cut=10` Control, and Systematics

### Table 4: Eddington-Capped BHL (`BHL_edd1`, $\xi_0=0$) 3-Way Ablation (`f^1_evol` & `f^1_init` Brackets)

| $M_{c,N}$ | $\sigma$ | $f_A$ | $f_B$ (`z10`) | $f_{C,\rm J}$ (`evol`) | $f_{C,\rm 0}$ (`evol`) | $f_{C,\rm J}$ (`init`) | $C_J/A$ | $C_J/B$ | `init`/A | `init`/B | Bar. `B` / `C` | `[e2, e3]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|:---:|
| 1.0 | 0.0 | $2.02\times 10^{-3}$ | $1.65\times 10^{-5}$ | $2.83\times 10^{-5}$ | $5.39\times 10^{-6}$ | $9.16\times 10^{-5}$ | **0.014** | 1.719 | 0.045 | 5.565 | N / 0.58 | `[0.46, 0.54]` |
| 1.0 | 0.6 | $1.44\times 10^{-3}$ | $2.20\times 10^{-4}$ | $6.76\times 10^{-5}$ | $2.96\times 10^{-6}$ | $3.51\times 10^{-5}$ | **0.047** | 0.307 | 0.024 | 0.160 | N / 1.00 | `[0.32, 0.68]` |
| 1.0 | 1.0 | $8.34\times 10^{-4}$ | $8.20\times 10^{-4}$ | $1.60\times 10^{-4}$ | $6.48\times 10^{-6}$ | $9.93\times 10^{-5}$ | 0.192 | 0.195 | 0.119 | 0.121 | **Y** / 1.00 | `[0.43, 0.57]` |
| 1.0 | 1.5 | $3.33\times 10^{-4}$ | $1.58\times 10^{-3}$ | $3.35\times 10^{-4}$ | $1.68\times 10^{-5}$ | $2.72\times 10^{-4}$ | 1.007 | 0.212 | 0.817 | 0.172 | **Y** / 1.00 | `[0.40, 0.60]` |
| 3.0 | 0.0 | $6.72\times 10^{-4}$ | $4.78\times 10^{-3}$ | $7.39\times 10^{-5}$ | $1.77\times 10^{-5}$ | $2.11\times 10^{-4}$ | **0.110** | **0.015** | 0.313 | **0.044** | **Y** / 1.00 | `[0.41, 0.59]` |
| 3.0 | 0.6 | $4.64\times 10^{-4}$ | $7.73\times 10^{-4}$ | $7.60\times 10^{-5}$ | $5.59\times 10^{-6}$ | $9.47\times 10^{-5}$ | 0.164 | 0.098 | 0.204 | 0.122 | **Y** / 1.00 | `[0.19, 0.81]` |
| 3.0 | 1.0 | $2.58\times 10^{-4}$ | $7.69\times 10^{-4}$ | $1.40\times 10^{-4}$ | $9.17\times 10^{-6}$ | $9.49\times 10^{-5}$ | 0.541 | 0.182 | 0.368 | 0.123 | **Y** / 1.00 | `[0.21, 0.79]` |
| 3.0 | 1.5 | $1.76\times 10^{-4}$ | $1.27\times 10^{-3}$ | $3.15\times 10^{-4}$ | $2.89\times 10^{-5}$ | $1.95\times 10^{-4}$ | 1.791 | 0.249 | 1.110 | 0.154 | **Y** / 1.00 | `[0.22, 0.78]` |
| 10.0 | 0.0 | $2.40\times 10^{-4}$ | $1.52\times 10^{-2}$ | $2.42\times 10^{-4}$ | $9.76\times 10^{-5}$ | $8.07\times 10^{-4}$ | 1.009 | **0.016** | 3.360 | **0.053** | **Y** / 1.00 | `[0.51, 0.49]` |
| 10.0 | 0.6 | $1.70\times 10^{-4}$ | $3.17\times 10^{-3}$ | $1.55\times 10^{-4}$ | $3.03\times 10^{-5}$ | $4.56\times 10^{-4}$ | 0.908 | **0.049** | 2.681 | 0.144 | **Y** / 1.00 | `[0.11, 0.89]` |
| 10.0 | 1.0 | $1.35\times 10^{-4}$ | $2.67\times 10^{-3}$ | $2.09\times 10^{-4}$ | $3.64\times 10^{-5}$ | $4.19\times 10^{-4}$ | 1.546 | 0.078 | 3.098 | 0.157 | **Y** / 1.00 | `[0.10, 0.90]` |
| 10.0 | 1.5 | $1.78\times 10^{-4}$ | $3.99\times 10^{-3}$ | $4.61\times 10^{-4}$ | $1.01\times 10^{-4}$ | $7.67\times 10^{-4}$ | 2.591 | 0.116 | 4.309 | 0.192 | **Y** / 1.00 | `[0.12, 0.88]` |
| 30.0 | 0.0 | $1.08\times 10^{-4}$ | $4.56\times 10^{-2}$ | $8.18\times 10^{-4}$ | $4.79\times 10^{-4}$ | $2.93\times 10^{-3}$ | **7.55** | **0.018** | 27.01 | **0.064** | **Y** / 1.00 | `[0.56, 0.44]` |
| 30.0 | 0.6 | $1.06\times 10^{-4}$ | $1.16\times 10^{-2}$ | $4.54\times 10^{-4}$ | $1.72\times 10^{-4}$ | $1.92\times 10^{-3}$ | 4.27 | **0.039** | 18.03 | 0.165 | **Y** / 1.00 | `[0.09, 0.91]` |
| 30.0 | 1.0 | $1.37\times 10^{-4}$ | $8.84\times 10^{-3}$ | $5.06\times 10^{-4}$ | $1.81\times 10^{-4}$ | $1.64\times 10^{-3}$ | 3.69 | 0.057 | 11.99 | 0.186 | **Y** / 1.00 | `[0.08, 0.92]` |
| 30.0 | 1.5 | $2.72\times 10^{-4}$ | $1.19\times 10^{-2}$ | $9.63\times 10^{-4}$ | $4.17\times 10^{-4}$ | $2.17\times 10^{-3}$ | 3.55 | 0.081 | 7.98 | 0.182 | **Y** / 1.00 | `[0.10, 0.90]` |
| 100.0 | 0.0 | $1.17\times 10^{-4}$ | $1.42\times 10^{-1}$ | $3.71\times 10^{-3}$ | $2.84\times 10^{-3}$ | $7.80\times 10^{-3}$ | **31.69** | **0.026** | 66.75 | **0.055** | **Y** / 1.00 | `[0.51, 0.49]` |
| 100.0 | 0.6 | $1.64\times 10^{-4}$ | $4.36\times 10^{-2}$ | $1.86\times 10^{-3}$ | $1.13\times 10^{-3}$ | $5.20\times 10^{-3}$ | 11.30 | 0.043 | 31.59 | 0.119 | **Y** / 1.00 | `[0.08, 0.92]` |
| 100.0 | 1.0 | $2.78\times 10^{-4}$ | $3.18\times 10^{-2}$ | $1.87\times 10^{-3}$ | $1.11\times 10^{-3}$ | $4.62\times 10^{-3}$ | 6.72 | 0.059 | 16.61 | 0.145 | **Y** / 1.00 | `[0.09, 0.91]` |
| 100.0 | 1.5 | $6.70\times 10^{-4}$ | $3.72\times 10^{-2}$ | $3.12\times 10^{-3}$ | $2.18\times 10^{-3}$ | $5.05\times 10^{-3}$ | 4.65 | 0.084 | 7.54 | 0.136 | **Y** / 1.00 | `[0.11, 0.89]` |

*Note:* Late channels (`l2+l3`) contribute `<0.01%` of LVK $N_{\rm exp}$ everywhere. Super-Eddington `BHL_edd10` (6 benchmarks) gives $C_J/A = 0.119\text{–}8.533$, $C_J/B = 0.017\text{–}0.765$ (`barC=1.000` on 6/6). `PR_23` gives $C_J/A = 1.000$ and `0/20` baryon violations.

### Table 5: Apples-to-Apples $z_{\rm cut}=10$ Control & Decomposition (`BHL_edd1`, $n_z=160$)

| $(M_{c,N},\sigma)$ | `A` | `B (z10)` | `C10` noTorq | `C10` noPois | `C10_J` (`evol`) | `C10_J` (`init`) | `C10` zero-AM | `C10` noMH | `C7_J` | `C10_J/B` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| (3, 0.0) | $6.72\times 10^{-4}$ | $5.53\times 10^{-3}$ | $1.42\times 10^{-4}$ | $2.08\times 10^{-4}$ | $5.26\times 10^{-5}$ | $2.07\times 10^{-4}$ | $1.51\times 10^{-5}$ | $6.72\times 10^{-4}$ | $7.30\times 10^{-5}$ | **0.010** |
| (10, 0.0) | $2.40\times 10^{-4}$ | $1.55\times 10^{-2}$ | $4.55\times 10^{-4}$ | $8.55\times 10^{-4}$ | $2.42\times 10^{-4}$ | $8.07\times 10^{-4}$ | $9.61\times 10^{-5}$ | $2.40\times 10^{-4}$ | $2.42\times 10^{-4}$ | **0.016** |
| (10, 0.6) | $1.70\times 10^{-4}$ | $3.35\times 10^{-3}$ | $4.57\times 10^{-4}$ | $4.59\times 10^{-4}$ | $1.54\times 10^{-4}$ | $4.57\times 10^{-4}$ | $3.03\times 10^{-5}$ | $1.70\times 10^{-4}$ | $1.54\times 10^{-4}$ | **0.046** |
| (30, 0.0) | $1.08\times 10^{-4}$ | $4.56\times 10^{-2}$ | $1.20\times 10^{-3}$ | $7.17\times 10^{-3}$ | $8.17\times 10^{-4}$ | $2.93\times 10^{-3}$ | $4.77\times 10^{-4}$ | $1.08\times 10^{-4}$ | $8.17\times 10^{-4}$ | **0.018** |
| (30, 0.6) | $1.06\times 10^{-4}$ | $1.21\times 10^{-2}$ | $8.79\times 10^{-4}$ | $2.17\times 10^{-3}$ | $4.53\times 10^{-4}$ | $1.92\times 10^{-3}$ | $1.71\times 10^{-4}$ | $1.06\times 10^{-4}$ | $4.53\times 10^{-4}$ | **0.038** |
| (30, 1.0) | $1.37\times 10^{-4}$ | $9.03\times 10^{-3}$ | $9.57\times 10^{-4}$ | $1.73\times 10^{-3}$ | $5.06\times 10^{-4}$ | $1.65\times 10^{-3}$ | $1.81\times 10^{-4}$ | $1.37\times 10^{-4}$ | $5.06\times 10^{-4}$ | **0.056** |

*Values for `C10_J (init)` are verbatim from `control_z10_and_decomp.json` (`n_z=160`); they match `z_reion=7` `f^1_init` in Table 4 closely because baryons are depleted before $z=10$ at $M_{c,N}\ge 10\,M_\odot$.*

### Table 6: Systematic Audits (`m_rat3_floor`, $\bar{\mathcal{F}}$ Proxy, `r_pair_cap`, `R_L3` Depletion, `GWTC-4.0`, `xi0`)

- **Early 3-body clamp & omitted $\bar{\mathcal{F}}(m_1,m_2)$ (`C_coupled BHL_edd1`, $M_{c,N}=20,\sigma=0.6,f_i=10^{-4}$):**
  - `r_pair_cap`: `10.0` $\to N_{\rm tot}=0.1139$ (`-31%`); `100.0` $\to 0.1656$; `inf` $\to 0.1656$ (cap `100` inactive).
  - `m_rat3_floor` on $N_{\rm exp}$: `0.25` $\to 0.6651$ (`e3=0.6568`), `0.50` $\to 0.1656$ (`e3=0.1573`), `1.00` $\to 0.0134$ (`e3=0.0051`).
  - `m_rat3_floor` on $f_{i,\max}^{(C)}$: `(10, 0.6)` $\to [1.11, 1.54, 3.13]\times 10^{-4}$; `(30, 0.6)` $\to [2.92, 4.53, 8.99]\times 10^{-4}$; `(30, 1.0)` $\to [1.59, 5.06, 12.6]\times 10^{-4}$.
  - `P(m_3 < min(m_1, m_2))` $\bar{\mathcal{F}}$ proxy suppression on the `e3` kernel: `0.144` (`floor=0.25`), `0.209` (`0.50`), `0.371` (`1.00`).
- **Collapsed-only `R_L3(z=0)` IMBH depletion audit (`20, 0.6, 10^{-4}`):** Total collapsed-only $\mathcal{R}_{L3}(0)=1.214\times 10^7\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$ (out of band, $N_{\rm exp,l3}=9.37\times 10^{-14}$), dominated by the cohort freezing at $z=10.19$ ($dF=0.0121$, $\langle m\rangle_c=2.53\times 10^5\,M_\odot$, local $f_c=1.000$). Its dimensionless depletion ratio is **$\mathcal{R}_{L3} t_0 / n_{\rm PBH,cohort} = 1.18\times 10^4 \gg 1$**, proving that the un-depleted `2607.06737` Eq. (20) extrapolation strongly violates PBH number conservation once extrapolated to $M\sim 5\times 10^5\,M_\odot$ IMBHs!
- **GWTC-4.0 86-event bins (`N_both` / Garwood `N95`):** sub-solar $[0.1,1)$: `0/3.00`; NS $[1,3)$: `0/3.00` (`N_m2=2`); lower-gap $[3,5)$: `0/3.00` (`N_m1=1`); stellar $[5,50)$: `63/77.70`; PISN $[50,120)$: `4/9.15`; IMBH $[120,300)$: `0/3.00` (`N_m1=1`). Full-catalog ultra-conservative $N_{95}=102.9$ relaxes `PR_23` $f_{i,\max}$ to `1.79e-3` `(10,0)`, `1.37e-3` `(10,0.6)`, `1.20e-3` `(10,1.0)`, `7.09e-4` `(30,0)`, `7.27e-4` `(30,0.6)`, `1.00e-3` `(30,1.0)` (`6.55–8.84×`).
- **Spatial correlation (`xi0=1` vs. `0`, all 20 points):**
  - `BHL_edd1`: `+0.07%` `(100,1.5)` to `+9.41%` `(100,0)` (`+0.09%` at `(10,0.6)`, `+0.13%` at `(30,0.6)`, `+4.25%` at `(30,0)`, `+1.53%` at `(1,1.5)`).
  - `PR_23`: `-30.26%` `(1,1.5)` and `-27.61%` `(1,1.0)` to `+15.77%` `(3,0)` and `+67.28%` `(1,0)` (within `±2.4%` for $M_{c,N}\ge 10\,M_\odot,\sigma\ge 0.6$ and `M_cN >= 30 Msun`).

---

## 5. Limitations & Honest `partial` Scope

1. **Missing $\bar{\mathcal{F}}(m_1,m_2)$ and `m_rat3_floor` systematic:** Omitting $\bar{\mathcal{F}}(m_1,m_2)$ in `2605.15749` Eq. (12) overestimates `e3` by $\sim 2.7\text{–}7\times$ under our $P(m_3<\min(m_1,m_2))$ check, and the steep $(M/(2\langle m\rangle))^{-5.6813}$ power law introduces a factor-$2\text{–}3\times$ systematic on extended BHL $f_{i,\max}$.
2. **Poisson seeding ambiguity (`f^1_evol` vs. `f^1_init`):** Brackets a $1.2\text{–}4.2\times$ systematic on `BHL_edd1` bounds (`f^1_evol` upper-limits halo assembly by applying $D_{\rm iso}^2$ to late-accreted baryons; `f^1_init` lower-limits it by ignoring grown-mass Poisson noise).
3. **Out-of-band IMBH `R_L3` & global baryon exhaustion:** 19/20 `BHL_edd1` Model C runs exhaust `100%` of cosmic baryons (leaving no gas for standard galaxy formation unless radiative feedback suppresses accretion, as in `PR_23`!), and `R_L3*t0/n_PBH = 1.18e4` invalidates un-depleted Eq. (20) extrapolation to $\sim 2.5\times 10^5\,M_\odot$ IMBHs.
4. **Selection function & eccentricity:** Scalar-calibrated non-spinning ASD/IMR proxy (Zenodo `16740128`/`16740117` HTTP 403; blind $\sigma=0.6$ ratio `0.619–0.749` for $M_{c,N}\ge 3\,M_\odot$, `0.389` at $1\,M_\odot$; `GWTC-6.0` not yet included). Hardening scalings assume fixed eccentricity $j=\sqrt{1-e^2}$.

---

## 6. Deliverables & Reproduction

All outputs live in `submission/PC-002272/`:
- Scripts: [pbh_coupled_solver.py](pbh_coupled_solver.py), [control_z10_and_decomp.py](control_z10_and_decomp.py)
- Data: [gwtc4_86_summary.json](data/gwtc4_86_summary.json)
- Results: [selection_calibration.json](results/selection_calibration.json), [limiting_case_checks.json](results/limiting_case_checks.json), [ablation_3way.json](results/ablation_3way.json), [sensitivity_and_Rz.json](results/sensitivity_and_Rz.json), [convergence_tables.json](results/convergence_tables.json), [control_z10_and_decomp.json](results/control_z10_and_decomp.json)
- Figure: [coupled_ablation_and_Rz.png](figures/coupled_ablation_and_Rz.png)

Reproduction command (`500.2 s` on 4 workers + `316.2 s` on 1 worker = `13m42s` total):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-002272/pbh_coupled_solver.py && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-002272/control_z10_and_decomp.py
```
