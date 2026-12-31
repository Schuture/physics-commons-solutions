# PC-011566 · Scaled-up test of Ji’s soft-mode TLS-density relation and microscopic double-well audit in three 3D model glasses

**Partial result.** Scaling the 3D glass library from 30 to 460 configurations ($N=500$, $\rho=0.58$) across IPL12, IPL6 and attractive TLJ interactions resolves both terms of Ji’s zero-parameter band relation in matched energy windows strictly inside $E<W$ with matched avoided-crossing tunneling cutoffs $\Delta_0^{\rm exact}\ge\Delta_{\min}$. All seven ensembles populate Ji’s nonlinear-mode band $\sqrt{8/3}\le x\le\sqrt3$ in $u=\omega/\omega_D\in[0.04,0.16]$ (30 of 585 distinct modes in $I$; 1 to 8 hits per ensemble). Across the seven ensembles, pooled direct single-barrier bistable TLS counts in strictly in-support windows ($u_0\in I$, $E<W$, $\Delta_{\min}=10^{-4}W$) yield $K=4$ vs. Ji’s expected $\mu_{\rm Ji}=7.65$ ($K/\mu_{\rm Ji}=0.52$) in $[0.05,0.70)W$ at $\Lambda=0.0156$ and $K=5$ vs. $\mu_{\rm Ji}=10.88$ ($K/\mu_{\rm Ji}=0.46$) in $[0.10,0.50)W$ at $\Lambda=0.025$. Extending to $\Lambda=0.040$ ($[0.05,0.70)W$, where $u_0(E_l)=0.170\text{--}0.200$ slightly exceeds $0.16$) increases counts to $K=24$ vs. $\mu_{\rm Ji}=50.30$ ($K/\mu_{\rm Ji}=0.48$) and exposes a systematic stability trend: $\widehat n_{\rm direct}/\widehat n_{\rm Ji}$ falls from $2.72$ to $0.67$ to $0.21$ along the monotonic IPL12 annealing series ($T_p=0.70\to0.35\to0.18$) and from $0.66$ to $0.26$ in IPL6 ($T_p=0.35\to0.09$), with 95% intervals excluding unity from below at $\Lambda=0.060$ for the most annealed IPL12 ($R=0.063$, $[0.003,0.696]$) and IPL6 ($R=0.115$, $[0.017,0.665]$) ensembles.

Microscopically, even where macroscopic densities agree within an order of magnitude, every discovered tunneling double well violates the single-minimum quartic soft-potential assumptions: real minimum-energy-path (MEP) barriers exceed $V_b^{\rm SPM}=3\omega_0^4/(8\chi_*)$ by a median factor of $4.8\text{--}8.2$, arc lengths exceed $s_{\max}^{\rm SPM}=2\sqrt3\,\omega_0/\sqrt{\chi_*}$ by $1.9\text{--}2.2\times$, effective MEP quartic stiffness $\chi_{\rm MEP}=384V_b/s_{\max}^4$ is $0.18\text{--}0.55\,\chi_*$, exact 1D WKB actions exceed $\ln(W/E)$ by $3.7\text{--}7.6\times$, and spatial overlap with localized cubic modes drops sharply as path curvilinearity $s_{\max}/\delta$ grows (median overlap $0.26\text{--}0.65$; only 2/17 reference-attached TLS at $\Lambda=0.040$ and 0/19 at $\Lambda=0.060$ fall in Ji’s local band along the hop vector). Thus the barrier height $V_b$, curvilinear path length $s_{\max}$ and softer effective anharmonicity $\chi_{\rm MEP}$ along the reaction coordinate—none of which are captured by a single-minimum quartic expansion—control individual tunneling states, while finite-size harmonic scaling ($\alpha_{\rm MLE}<4$ at $N=500$) and finite-time exploration coverage remain open limitations for establishing a universal cross-glass law.

The earlier posted kernel-density ratios and out-of-domain ($E\ge W$) comparisons from the 30-configuration pilot remain withdrawn and are documented in §5 for traceability alongside `data/raw.zip`.

## 1. Models, scaled-up ensembles, and relation to prior work

We study the same three $C^2$-smoothed 3D polydisperse glass models as in the pilot ($N=500$, $\rho=0.58$, $P(\sigma)\propto\sigma^{-3}$ on $[1,2.22]$, $\sigma_{ij}=(\sigma_i+\sigma_j)(1-0.2|\sigma_i-\sigma_j|)/2$, unit mass, $\hbar=\Lambda$): stiff repulsive IPL12 ($q^{-12}$, $q_c=1.25$), soft repulsive IPL6 ($q^{-6}$, $q_c=1.25$), and attractive TLJ ($4(q^{-12}-q^{-6})$, $q_c=1.75$).

To overcome the $0/0$ sparsity of the 30-configuration pilot without changing the pair potentials or box size, we built `tls_explorer_scaled.cpp` (`explore_scaled.sh`), preserving exact swap Monte Carlo detailed balance (verified against exact pair sums to `mc_tr_err = 0`, `mc_sw_err < 1e-11`), FIRE quenches to $g_{\rm rms}<10^{-11}$, Langevin MD ($dt=0.005$, $\gamma=1$), and 13-image climbing-image NEB. Two protocol improvements address the pilot’s bottlenecks:
1. A 250-sweep high-$T$ thermalization at $\max(1.6T_p,0.5)$ precedes $1000\text{--}1800$ swap MC sweeps at $T_p$, and ensemble sizes increase by $10\text{--}22\times$ to $40\text{--}90$ independent configurations per ensemble (460 total). Mean inherent-structure energy $e_{\rm IS}$ now decreases monotonically with $T_p$ in IPL12 ($2.633\pm0.043 \to 2.530\pm0.048 \to 2.484\pm0.050$) and IPL6 ($1.092\pm0.015 \to 1.036\pm0.018$). In TLJ, low swap acceptance at $T_p=0.18$ ($4.7\%$) and random-diameter packing variance leave $e_{\rm IS}=1.901\pm0.155$ statistically indistinguishable from $T_p=0.70$ ($1.808\pm0.110$), though $\omega_D$ and $\chi_*$ stiffen substantially ($25.23\to27.61$ and $1402\to2440$).
2. Instead of a single high exploration temperature that stepped over low-barrier double wells into multi-barrier avalanches, each configuration runs a 3-temperature Langevin ladder ($900$ steps per replica, quenches every $150$ steps, two-stage polish $10^{-6}\to10^{-10}$ on detected hops) spanning roughly $0.35\times$, $0.60\times$, and $1.0\times$ the pilot exploration temperature. This raises the clean single-barrier (`n_min = 0`) fraction among accepted NEB paths from 57% (69/122 in the pilot) to 77% (600/778, with 120 observed reversible transitions). To focus NEB effort where tunneling is possible, transitions with classical asymmetry $|\Delta E|>0.40$ (nearly $9\times$ above the largest $|\Delta E|=0.0456$ of any TLS hit even without an asymmetry cut) skip NEB after the first 15 configurations per ensemble; those first 105 configurations run completely unfiltered NEB (240 accepted paths, 113 with $|\Delta E|>0.40$, 0 passing any $E<W$ screen). For accepted paths with $|\Delta E|\le0.15$, normalized hop displacement vectors $\hat{\mathbf e}_{\rm hop}$ are saved for direct overlap checks against soft modes in the same configuration.

Compared with the platform record—[Mocanu et al.](https://arxiv.org/html/2209.09579v3) (quartic amplitude vs. TLS trends), [Ciarella et al.](https://arxiv.org/pdf/2212.05582) (candidate-transition predictors), and [Cang & Wang](https://arxiv.org/pdf/2612.13895) (near-threshold counts vs. integrated soft-mode counts)—this study tests [Ji’s](https://arxiv.org/pdf/2112.10105) full zero-parameter band relation $n_0=C_0 D_L(\omega_0)f(\omega_0)$ directly on matched configurations, matched $E<W$ energy bins, and matched avoided-crossing tunneling cutoffs $\Delta_0\ge\Delta_{\min}$, and directly tests the quartic reaction-coordinate assumption on the discovered double wells.

## 2. Scaled-up nonlinear-mode spectrum and Ji’s band estimator

From each of the 460 reference minima, localized harmonic seeds ($\omega_h<0.35\omega_D$, participation ratio $\mathrm{PR}<0.12$) are extracted via sparse conjugate-gradient non-affine modulus evaluation and shift-invert Lanczos eigensolves (verified against dense `scipy.linalg.eigh` to $<10^{-9}$ on `cfg_0000` of every ensemble). Each of the 901 harmonic seeds is refined by minimizing $3\ln(H:\mathbf z\mathbf z)-2\ln|U^{(3)}:\mathbf z\mathbf z\mathbf z|$ with L-BFGS-B (`maxiter=800`, retry `1200`), and exact local analytic derivatives give $(\omega,\kappa,\chi)$ and $x=|\kappa|/(\sqrt\chi\,\omega)$. All 901 refinements converged, every distinct mode had $\chi>0$, and deduplication within each configuration at $|\mathbf z_i\cdot\mathbf z_j|\ge0.99$ leaves 762 distinct nonlinear directions (sensitivity across $0.98\text{--}0.999$ changes counts by at most 1 per ensemble). Eight of 901 seeds retained `grad_inf` $>10^{-4}$; none is a kept band hit.

Following [Ji, Eqs. (9)–(10) and Fig. 2](https://arxiv.org/pdf/2112.10105), with $a=\sqrt{8/3}$, $b=\sqrt3$, $u=\omega/\omega_D$, $I=[0.04,0.16]$, $\bar u=0.10$, $m$ distinct directions in $I$ and $k$ of them in $a\le x\le b$:
$$
\widehat f_{\rm band}(u_0)=\frac{b\,u_0}{(b-a)\bar u}\frac{k}{m},
$$
with exact Clopper–Pearson 95% binomial intervals on $k/m$. The harmonic scale uses the cumulative estimator $A_4^{(1)}=5n_{\rm fit}/(3Nn_{\rm cfg}\omega_{\rm fit}^5)$ with $\omega_{\rm fit}=\min(0.20\omega_D,\max(1.15\langle\omega_{T1}\rangle,2.2))$, alongside the maximum-likelihood power-law exponent $\alpha_{\rm MLE}=[\langle\ln(\omega_{\rm fit}/\omega_h)\rangle]^{-1}-1$ to audit whether the $N=500$ spectrum follows $\omega^4$.

| Ensemble | $n_{\rm cfg}$ | $e_{\rm IS}\pm\text{SE}$ | $\omega_D$ | $A_4\omega_D^5$ ($n_{\rm fit}$, $\alpha_{\rm MLE}$) | $\chi_*$ [95% BS CI] | $k/m$ in $I$ (below / above) | $\widehat f_{\rm band}(0.10)$ [95% CP CI] | Sensitivity ($I_{\rm nar}$ / $<\omega_{T1}$ / fixed $\chi_*$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| IPL12 0.70 | 90 | $2.633\pm0.043$ | 13.84 | 14.5 (125, $0.20\pm0.11$) | 215.8 [174, 270] | 3/95 (76 / 16) | 0.552 [0.115, 1.565] | 3/78 / 3/86 / 3/95 |
| IPL12 0.35 | 60 | $2.530\pm0.048$ | 14.80 | 20.5 (118, $0.43\pm0.13$) | 330.8 [256, 399] | 5/81 (68 / 8) | 1.079 [0.356, 2.417] | 4/66 / 5/80 / 3/81 |
| IPL12 0.18 | 60 | $2.484\pm0.050$ | 15.33 | 25.0 (144, $0.63\pm0.14$) | 483.5 [419, 561] | 5/91 (83 / 3) | 0.961 [0.316, 2.161] | 3/66 / 5/91 / 1/91 |
| IPL6 0.35 | 90 | $1.092\pm0.015$ | 7.07 | 12.7 (110, $0.21\pm0.12$) | 31.1 [25, 36] | 5/91 (28 / 58) | 0.961 [0.316, 2.161] | 5/84 / 5/90 / 7/91 |
| IPL6 0.09 | 60 | $1.036\pm0.018$ | 7.68 | 20.5 (118, $0.39\pm0.13$) | 54.0 [44, 62] | 8/85 (25 / 52) | 1.646 [0.726, 3.096] | 6/67 / 8/85 / 6/85 |
| TLJ 0.70 | 60 | $1.808\pm0.110$ | 25.23 | 25.5 (147, $0.43\pm0.12$) | 1402.4 [1062, 1848] | 3/94 (91 / 0) | 0.558 [0.116, 1.581] | 3/70 / 3/92 / 2/94 |
| TLJ 0.18 | 40 | $1.901\pm0.155$ | 27.61 | 24.7 (95, $0.82\pm0.19$) | 2439.9 [2074, 3114] | 1/48 (46 / 1) | 0.364 [0.009, 1.936] | 0/31 / 1/48 / 1/48 |

Three spectral findings stand out (Fig. 3A):
1. **Interaction dependence of $x$**: soft-repulsive IPL6 has $61\text{--}64\%$ of modes in $I$ **above** $x=\sqrt3$ (local double wells whose second quartic well lies lower than $s=0$), yielding the highest $\widehat f_{\rm band}(0.10)=0.96\text{--}1.65$; attractive TLJ has $96\text{--}97\%$ **below** the spinodal $\sqrt{8/3}$, yielding the lowest $\widehat f_{\rm band}(0.10)=0.36\text{--}0.56$; IPL12 sits in between, with its above-$\sqrt3$ tail shrinking sharply on annealing ($16.8\%\to9.9\%\to3.3\%$).
2. **Robustness of the band population**: restricting to $I_{\rm nar}=[0.06,0.14]$ yields 24/462 band hits, restricting seeds strictly below the first transverse wave $\omega_{T1}$ yields 30/572 (identical numerators), and replacing per-mode $\chi_i$ with ensemble-median $\chi_*$ yields 23/585 (notably dropping IPL12 $T_p=0.18$ from 5/91 to 1/91).
3. **Finite-$N$ harmonic exponent and phonon-hybridization audit**: at $N=500$, $\omega_{\rm fit}=0.20\omega_D$ exceeds the first transverse phonon frequency $\omega_{T1}\approx0.18\omega_D$; hybridization above $0.75\omega_{T1}$ pushes localized modes above $\mathrm{PR}=0.12$, depressing the empirical exponent from $\alpha_{\rm MLE}=0.76\text{--}2.89$ (for $\omega_h\le0.75\omega_{T1}$) down to $0.20\text{--}0.82$ (for $\omega_h\le\omega_{\rm fit}$) and lowering $A_4^{(1)}\omega_D^5$ by $5\text{--}6\times$ relative to a sub-phonon cutoff (`data/scaled_alpha_audit.json`). Because Ji Eq. (9) does not require a specific power law for $D_L(\omega_0)$, §3.2 also evaluates Ji’s prediction directly using the nonparametric empirical density $D_L^{\rm emp}$ counted from the 31–122 localized harmonic modes inside each matched bin’s $[\omega_0(E_h),\omega_0(E_l)]$ interval (`check_empirical_dos.py`, `data/scaled_empirical_dos.csv`).

## 3. Matched $E<W$ comparison with exact avoided-crossing $\Delta_0$

For every ensemble and $\Lambda\in\{0.0156,0.025,0.040,0.060\}$, Ji’s characteristic scales $\bar\omega=(\Lambda\chi_*/2)^{1/3}$ and $W=\Lambda(\Lambda\chi_*/96)^{1/3}$ are fixed purely from $\chi_*$ before reading any paths. To guarantee strict adherence to $E<W$ across all interactions without clamping $\ln(W/E)$, we evaluate matched dimensionless energy bins $[E_l,E_h)=[0.05,0.70)W$ ($\ln(W/E)\in[0.357,2.996]$) and $[0.10,0.50)W$ ($\ln(W/E)\in[0.693,2.303]$), as well as the pilot’s fixed $[0.5,1.0)E_{\rm thr}$ bin at $\Lambda=0.0156$.

For the observation-time cutoff $\Delta_{\min}$, the pilot’s detilted-potential proxy `gap_detilt500` can be inflated by zero-point energy differences $\frac12\Lambda(\omega_R-\omega_L)$ between unequal-curvature wells even when true tunneling is negligible. Here we compute the **exact avoided-crossing tunnel splitting**
$$
\Delta_0^{\rm exact}=\min_\alpha\bigl[\epsilon_1(\alpha)-\epsilon_0(\alpha)\bigr]
$$
by sweeping a linear tilt $\alpha s$ across the 1D Hermite-interpolated NEB potential on a 500-point grid (`pad=0.30`), and apply the **identical** $\Delta_{\min}$ in both Ji’s bin-averaged integral
$$
\widehat n_{\rm Ji}=\frac{1}{E_h-E_l}\int_{E_l}^{E_h}\frac{\rho\ln(2E/\Delta_{\min})}{6\Lambda[\ln(W/E)]^2}A_4^{(1)}\omega_0(E)^4\,\widehat f_{\rm band}(u_0(E))\,dE
$$
and the direct count $\widehat n_{\rm direct}=K/(n_{\rm cfg}V(E_h-E_l))$. A path enters our primary strict count $K$ when: (i) `n_min == 0` (clean single-barrier double well), (ii) $\epsilon_1-\epsilon_0\in[E_l,E_h)$, (iii) combined ground+first-excited probability weight exceeds $0.05$ on both sides of the barrier crest, (iv) $|\Delta E|\le E_h$, and (v) $\Delta_0^{\rm exact}\ge\Delta_{\min}$ (primary $\Delta_{\min}=10^{-4}W$, swept across $10^{-6}\text{--}10^{-2}W$).

### 3.1 Strictly in-support windows vs. higher-count sweep

In $[0.05,0.70)W$ at $\Lambda=0.0156$ and in $[0.10,0.50)W$ at $\Lambda=0.025$, **all seven ensembles** satisfy both $E_h<W$ and $u_0([E_l,E_h])\subset[0.04,0.16]$ with $\omega_0\le\omega_{\rm fit}$. At $\Lambda=0.025$ in $[0.05,0.70)W$, 4/7 ensembles remain strictly inside $u_0\le0.16$ while the three lowest-$T_p$ ensembles reach $u_0(E_l)=0.163\text{--}0.171$. At $\Lambda=0.040$ and $0.060$, $[0.05,0.70)W$ stays strictly inside $E<W$ while $u_0(E_l)$ reaches $0.170\text{--}0.200$ ($\Lambda=0.040$) and $0.194\text{--}0.229$ ($\Lambda=0.060$); in $[0.10,0.50)W$ at $\Lambda=0.040$, the three high-$T_p$ ensembles remain strictly in support ($u_0\le0.159$, pooled $K=5$ vs. $\mu_{\rm Ji}=5.91$, $K/\mu_{\rm Ji}=0.85$).

| Bin & $\Lambda$ ($\Delta_{\min}=10^{-4}W$) | Ensembles in $u_0\in I$ | Pooled $K$ (all 7) | Pooled $\mu_{\rm Ji}$ (all 7) | Pooled $K/\mu_{\rm Ji}$ | In-support $K/\mu_{\rm Ji}$ |
|---|---:|---:|---:|---:|---:|
| $[0.05,0.70)W$, $\Lambda=0.0156$ | 7 / 7 | 4 | 7.65 | 0.52 | 0.52 (4 / 7.65) |
| $[0.10,0.50)W$, $\Lambda=0.0250$ | 7 / 7 | 5 | 10.88 | 0.46 | 0.46 (5 / 10.88) |
| $[0.05,0.70)W$, $\Lambda=0.0250$ | 4 / 7 | 9 | 19.65 | 0.46 | 0.56 (4 / 7.09) |
| $[0.10,0.50)W$, $\Lambda=0.0400$ | 3 / 7 | 11 | 27.86 | 0.39 | 0.85 (5 / 5.91) |
| $[0.05,0.70)W$, $\Lambda=0.0400$ | 0 / 7 ($u_0\le0.20$) | 24 | 50.30 | 0.48 | — |
| $[0.05,0.70)W$, $\Lambda=0.0600$ | 0 / 7 ($u_0\le0.23$) | 28 | 113.18 | 0.25 | — |

In the pilot’s narrow fixed bin $[0.5,1.0)E_{\rm thr}$ at $\Lambda=0.0156$, all 7 ensembles now have nonzero $\widehat n_{\rm Ji}\in[0.00098,0.0212]$, while $K=0$ remains consistent with the tiny expected count (pooled $\mu_{\rm Ji}=1.92$ across 460 configurations; $P(K=0)=e^{-1.92}=0.15$).

### 3.2 Ensemble-by-ensemble comparison and stability divergence

The table below gives ensemble-level densities and ratios $R=\widehat n_{\rm direct}/\widehat n_{\rm Ji}$ in $[0.05,0.70)W$ at $\Delta_{\min}=10^{-4}W$ (95% intervals combine exact Garwood Poisson bounds on $K$ with Clopper–Pearson bounds on $k/m$; uncertainty in $A_4$ and $\chi_*$ is additional).

| Ensemble | $\Lambda=0.025$: $\widehat n_{\rm Ji}$ | $K$ | $\widehat n_{\rm direct}$ | $R$ [95% $K+f$ CI] | $\Lambda=0.040$: $\widehat n_{\rm Ji}$ | $K$ (all / 1k / p0.9) | $\widehat n_{\rm direct}$ | $R$ [95% $K+f$ CI] | $\Lambda=0.060$: $R$ [95% CI] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| IPL12 0.70 | 0.00208 | 1 | 0.00207 | 0.99 [0.01, 26.7] | 0.00285 | 7 (9 / 7 / 8) | 0.00775 | 2.72 [0.39, 27.0] | 1.21 [0.17, 12.0] |
| IPL12 0.35 | 0.00787 | 1 | 0.00269 | 0.34 [0.004, 5.79] | 0.01076 | 5 (5 / 5 / 6) | 0.00720 | 0.67 [0.10, 4.74] | 0.36 [0.06, 2.36] |
| IPL12 0.18 | 0.01300 | 2 | 0.00475 | 0.37 [0.02, 4.01] | 0.01779 | 3 (3 / 3 / 3) | 0.00381 | 0.21 [0.02, 1.90] | **0.063 [0.003, 0.70]** |
| IPL6 0.35 | 0.00706 | 2 | 0.00790 | 1.12 [0.06, 12.3] | 0.00965 | 3 (3 / 3 / 4) | 0.00633 | 0.66 [0.06, 5.83] | 0.49 [0.07, 3.45] |
| IPL6 0.09 | 0.02990 | 3 | 0.01479 | 0.49 [0.05, 3.28] | 0.04090 | 4 (4 / 4 / 4) | 0.01054 | 0.26 [0.04, 1.50] | **0.115 [0.017, 0.67]** |
| TLJ 0.70 | 0.00229 | 0 | 0.00000 | 0 [0, 12.9] | 0.00313 | 2 (2 / 2 / 2) | 0.00178 | 0.57 [0.02, 9.89] | 0.25 [0.01, 4.40] |
| TLJ 0.18 | 0.00212 | 0 | 0.00000 | 0 [0, 143] | 0.00290 | 0 (0 / 0 / 1) | 0.00000 | 0 [0, 55.8] | 0.34 [0.01, 48.5] |

![Scaled-up nonlinear mode band and direct vs Ji comparison](figures/fig3_scaled_ji_test.png)

**Figure 3.** **A**, All 762 distinct nonlinear modes in $(u,x)$ across IPL12, IPL6 and TLJ; filled black-edged points mark the 30 band hits in $I=[0.04,0.16]$. **B**, Direct single-barrier TLS density $\widehat n_{\rm direct}$ versus Ji’s band prediction $\widehat n_{\rm Ji}$ in $[0.05,0.70)W$ at $\Lambda=0.025$ (filled) and $\Lambda=0.040$ (open). **C**, Ratio $R=\widehat n_{\rm direct}/\widehat n_{\rm Ji}$ across ensembles with 95% $K+f$ intervals.

**Sensitivity checks.**
- *Observation-time cutoff $\Delta_{\min}/W$*: sweeping $\Delta_{\min}/W$ across four decades ($10^{-6},10^{-4},10^{-3},10^{-2}$) at $\Lambda=0.040$ changes total $K$ smoothly ($25\to24\to22\to15$) and preserves the stability drop identically: IPL12 $R$ falls $1.79\to0.44\to0.14$ at $10^{-6}W$, $2.72\to0.67\to0.21$ at $10^{-4}W$, and $2.42\to0.84\to0.30$ at $10^{-2}W$; IPL6 falls $0.43\to0.17$, $0.66\to0.26$, and $0.91\to0.40$.
- *Grid and outer-domain sensitivity*: doubling the 1D Schrödinger grid from 500 to 1,000 points changes median gap on strict TLS hits by $0.06\%\text{--}0.23\%$ and changes **zero** counts ($K_{1000}=K_{500}$ in all 7 ensembles at all four $\Lambda$). Extending the quadratic outer continuation from `pad=0.30` to `0.90` (1,750 points) shifts median gaps by $2.0\%\text{--}13.3\%$, raising total $K$ slightly at $\Lambda=0.040$ ($24\to28$).
- *Multi-dip and asymmetry cuts*: including multi-dip paths (`n_min > 0`) changes $K$ at $\Lambda=0.040$ from 24 to 26 (only IPL12 $T_p=0.70$ adds 2); dropping $|\Delta E|\le E_h$ adds only 2 zero-point-compensated paths across all 7 ensembles (total 26).
- *Nonparametric empirical $D_L^{\rm emp}(\omega_0)$ without the $A_4^{(1)}\omega_0^4$ extrapolation*: replacing $A_4^{(1)}\omega_0^4$ in Ji Eq. (9) with the directly counted harmonic density $D_L^{\rm emp}=n_h/(3Nn_{\rm cfg}(\omega_0(E_l)-\omega_0(E_h)))$ removes the $\omega_{\rm fit}>\omega_{T1}$ phonon-hybridization underestimate ($D_L^{\rm emp}/D_L^{A_4}=1.81\text{--}3.58\times$ in $[0.10,0.50)W$ at $\Lambda=0.025$ and $4.15\text{--}7.52\times$ in $[0.05,0.70)W$ at $\Lambda=0.0156$; `data/scaled_empirical_dos.csv`). Pooled expectations increase accordingly, reducing $K/\mu_{\rm Ji}^{\rm emp}$ to $0.038$ ($4/104.76$) in $[0.05,0.70)W$ at $\Lambda=0.0156$, $0.132$ ($5/37.85$) in $[0.10,0.50)W$ at $\Lambda=0.025$, $0.078$ ($9/115.76$) in $[0.05,0.70)W$ at $\Lambda=0.025$, and $0.212$ ($24/113.07$) in $[0.05,0.70)W$ at $\Lambda=0.040$, while preserving the $7.4\times$ annealing drop in IPL12 ($R_{\rm emp}=0.908\to0.254\to0.122$ at $\Lambda=0.040$) and $R_{\rm emp}\le0.25$ across IPL6 and TLJ.
- *Exploration temperature ladder*: at $\Lambda=0.040$, the 24 strict hits arise across all three temperature rungs (`rep 0: 8`, `rep 1: 5`, `rep 2: 11`), confirming that low-$T_{\rm exp}$ sampling is essential (especially for TLJ $T_p=0.70$, where 2/2 hits came from `rep 0`, and IPL12 $T_p=0.18$, where 2/3 came from `rep 0`).

**Interpretation of the stability drop and 4× exploration-time convergence check.** As stability increases in IPL12 and IPL6, $\chi_*$ increases ($216\to484$ in IPL12; $31\to54$ in IPL6), pushing $\omega_0\propto\chi_*^{1/3}$ upward so $\widehat n_{\rm Ji}$ rises by $4\text{--}6\times$, whereas $\widehat n_{\rm direct}$ falls by $\sim2\times$ in IPL12 at the baseline $1\times$ MD duration (`900` steps/replica). To test whether finite-time thermal search completeness accounts for the $R<1$ values, we re-ran the first 20 configurations of `ipl12_Tp0.70` and `ipl12_Tp0.18` for **4× longer MD duration** (`3600` steps/replica, `10,800` steps/configuration; `data/scaled_tconv_paths.zip`, `analyze_exploration_convergence.py`, `data/scaled_tconv.json`). Over $1\times\to2\times\to3\times\to4\times$ duration, cumulative single-barrier paths grow nearly linearly in both ensembles (`19 → 44 → 65 → 87` = $4.6\times$ in `Tp=0.70`; `12 → 22 → 38 → 47` = $3.9\times$ in `Tp=0.18`), and in `ipl12_Tp0.18` strict TLS counts rise from $K=1\to2$ ($R_{A_4}=0.21\to0.43$) at $\Lambda=0.040$ and from $K=1\to5$ ($R_{A_4}=0.10\to0.48$) at $\Lambda=0.060$ (while `ipl12_Tp0.70` rises from $K=0\to2$, $R_{A_4}=0\to1.55$, at $\Lambda=0.060$). Thus the $1\times$ direct densities are **strictly finite-exploration-time lower bounds** on the complete-landscape TLS density: the apparent $R<1$ exclusion at $1\times$ duration in `ipl12_Tp0.18` at $\Lambda=0.060$ cannot refute Ji's magnitude on its own, though the relative gap between `Tp=0.70` and `Tp=0.18` persists at $4\times$ duration ($R_{A_4}=1.55$ vs. $0.48$).

## 4. Microscopic diagnosis: what the single-minimum soft-mode spectrum misses

Directly addressing the open question of which non-spectral property controls tunneling states, we compare every strict bistable TLS in $[0.05,0.70)W$ directly against Ji’s single-minimum quartic soft-potential model (SPM), which predicts symmetric-well barrier $V_b^{\rm SPM}=3\omega_0^4/(8\chi_*)$, separation $s_{\max}^{\rm SPM}=2\sqrt3\,\omega_0/\sqrt{\chi_*}$, quartic stiffness $\chi_{\rm MEP}\equiv384V_b/s_{\max}^4=\chi_*$, and WKB action $S_{\rm WKB}^{\rm SPM}=\ln(W/E)$.

| Quantity (median [IQR] over strict TLS hits) | $\Lambda=0.0156$ ($N=4$) | $\Lambda=0.025$ ($N=9$) | $\Lambda=0.040$ ($N=24$) | $\Lambda=0.060$ ($N=28$) |
|---|---:|---:|---:|---:|
| Barrier ratio $V_b/V_b^{\rm SPM}$ | 8.18 [5.75, 10.61] | 5.65 [5.11, 8.41] | 4.94 [2.96, 9.14] | 4.76 [2.83, 6.02] |
| Path-length ratio $s_{\max}/s_{\max}^{\rm SPM}$ | 2.04 [1.91, 2.12] | 1.92 [1.75, 2.06] | 2.12 [1.86, 2.49] | 2.21 [1.87, 2.55] |
| Curvilinearity $s_{\max}/\delta$ | 1.06 [1.04, 1.11] | 1.09 [1.06, 1.18] | 1.14 [1.09, 1.26] | 1.22 [1.12, 1.27] |
| Effective anharmonicity $\chi_{\rm MEP}/\chi_*$ | 0.53 [0.44, 0.61] | 0.55 [0.14, 0.75] | 0.29 [0.11, 0.55] | 0.18 [0.07, 0.39] |
| Exact WKB action $S_{\rm WKB}^{\rm exact}/\ln(W/E)$ | 7.57 | 3.71 | 5.42 | 5.78 |
| Max QLM overlap $|\hat{\mathbf e}_{\rm hop}\cdot\mathbf z_{\rm QLM}|$ | 0.65 [0.34, 0.91] | 0.35 [0.23, 0.88] | 0.28 [0.17, 0.77] | 0.26 [0.20, 0.48] |
| Ref.-attached $x_{\rm hop}$ in Ji band $[\sqrt{8/3},\sqrt3]$ | 1 / 3 | 2 / 5 | 2 / 17 | 0 / 19 |

![Microscopic breakdown of the quartic single-minimum assumption](figures/fig4_microscopic_breakdown.png)

**Figure 4.** **A**, Every strict bistable TLS at $\Lambda=0.040$ has both a higher barrier ($V_b>V_b^{\rm SPM}$) and a softer effective quartic curvature ($\chi_{\rm MEP}<\chi_*$) than the single-minimum soft-potential prediction. **B**, Maximum spatial overlap between hop displacement vectors and localized cubic modes in the same configuration decreases as curvilinearity $s_{\max}/\delta$ grows. **C**, Exact 1D WKB action along the NEB profile versus Ji’s SPM action $\ln(W/E)$ across all 65 strict TLS hits ($3.7\text{--}7.6\times$ above 1:1).

Four concrete microscopic conclusions emerge:
1. **Curvilinear barrier softening ($\chi_{\rm MEP}\ll\chi_*$) and longer, higher barriers ($V_b\approx5\text{--}8\,V_b^{\rm SPM}$, $s_{\max}\approx2\,s_{\max}^{\rm SPM}$)**: Every single strict TLS at every $\Lambda$ (65/65 pooled records) sits strictly above $V_b^{\rm SPM}$ and nearly all sit strictly below $\chi_*$. Along a real curvilinear reaction coordinate that bends around steric obstacles ($s_{\max}/\delta\approx1.06\text{--}1.48$), the true barrier is both wider and softer in quartic curvature than a 4th-order Taylor expansion at a single minimum predicts.
2. **Deep-tunneling action ($S_{\rm WKB}^{\rm exact}\approx5\text{--}7$ vs. $\ln(W/E)\approx0.7\text{--}2.0$)**: Real TLS in $[0.05,0.70)W$ have much smaller tunnel splittings $\Delta_0$ and larger WKB actions than the quartic SPM assumes at $\Delta_0\sim E$; their observed splitting $E=\sqrt{\delta\varepsilon_{\rm eff}^2+\Delta_0^2}$ is governed by classical asymmetry $|\Delta E|$ (modulated by zero-point energy difference) plus the true barrier/path-length action $S_{\rm WKB}^{\rm exact}$, not by the single-minimum cubic/quartic ratio $x$.
3. **Partial QLM alignment and band mismatch**: While nearly straight hops ($s_{\max}/\delta\lesssim1.10$) can align closely with a localized cubic mode (overlaps up to $0.95$), more curved hops ($s_{\max}/\delta\gtrsim1.12$) decouple (overlaps $0.00\text{--}0.28$). Moreover, evaluating exact local 4th-order derivatives directly along $\hat{\mathbf e}_{\rm hop}$ at the reference minimum (`drift_ref < 0.05`) puts only **2/17** ($\Lambda=0.040$) and **0/19** ($\Lambda=0.060$) real tunneling transitions inside Ji’s band $[\sqrt{8/3},\sqrt3]$ (at $\Lambda=0.040$, 7/17 lie below $\sqrt{8/3}$ and 8/17 lie above $\sqrt3$).
4. **Unbiased candidate-path rankings on the 105 unfiltered configurations**: Among 240 unfiltered accepted paths at $\Lambda=0.060$ (6 strict TLS hits in $[0.05,0.70)W$), pooled ROC-AUC is highest for small asymmetry (`0.954`), followed by barrier (`0.731`) and action proxy (`0.718`), whereas after restricting to $|\Delta E|\le0.70W$ (6 positives vs. 15 negatives), small-barrier and small-action AUCs invert to `0.011` because ultra-shallow double wells ($V_b\lesssim0.02$) have tunnel splittings *above* $0.70W$, leaving only intermediate-barrier double wells inside the energy window.

5. **Cross-ensemble multiplicative density decomposition (`decompose_density.py`, `data/scaled_decomposition.json`)**: Across all seven ensembles, the observed strict single-barrier density factorizes identically as
$$
\widehat n_{\rm direct} = \rho_{1\text{b}}(|\Delta E|\le0.40)\;\times\;\frac{P(|\Delta E|\le E_h\mid 1\text{b})}{\delta E}\;\times\;P(\text{TLS}\mid 1\text{b},|\Delta E|\le E_h).
$$
At $\Lambda=0.040$ ($[0.05,0.70)W$), the asymmetry density near zero $P(|\Delta E|\le E_h\mid 1\text{b})/\delta E$ varies by an order of magnitude across interactions—from $21.4\text{--}29.7$ in IPL6 to $9.2\text{--}14.0$ in IPL12 to $2.6\text{--}5.0$ in TLJ—while median barrier height $V_b$ over single-barrier $|\Delta E|\le0.40$ paths rises from $0.089\text{--}0.099$ (IPL6) to $0.152\text{--}0.179$ (IPL12) to $0.254\text{--}0.276$ (TLJ), and conditional tunneling acceptance $P(\text{TLS}\mid |\Delta E|\le E_h)$ spans $0.14\text{--}0.46$ (excluding TLJ $T_p=0.18$ with $0/1$). Across the seven ensembles (exploratory rank correlations, $n=7$), $\widehat n_{\rm direct}$ correlates most strongly with lower median barrier $V_b$ ($\rho_S=-0.86$ at $\Lambda=0.040$, $-0.93$ at $\Lambda=0.060$), higher small-asymmetry concentration ($\rho_S=+0.79$, $+0.96$), and higher single-barrier DW density $\rho_{1\text{b}}$ ($\rho_S=+0.82$, $+0.86$), whereas the residual $R=\widehat n_{\rm direct}/\widehat n_{\rm Ji}$ tracks scaled barrier $V_b/W$ ($\rho_S=+0.82$ at $\Lambda=0.040$, $+0.61\text{--}0.68$ at $\Lambda=0.060$), participation ratio ($\rho_S=+0.75$, $+0.61\text{--}0.68$), and MEP quartic softening $\chi_{\rm MEP}/\chi_*$ ($\rho_S=-0.61$, $-0.54\text{--}-0.68$).

Thus the order-of-magnitude agreement of pooled finite-time densities arises despite strong microscopic breakdown of the single-minimum quartic map, and the non-spectral properties that actually control individual tunneling states and cross-model variation—barrier height $V_b$, asymmetry concentration near zero, curvilinear arc length $s_{\max}$ (effective stiffness $\chi_{\rm MEP}$), and rearranging participation—are not determined by single-minimum $D_L(\omega)$ and $x$.

## 5. Continuity with the 30-configuration pilot audit

All Round 1 pilot checks remain intact and reproducible from `data/raw.zip` (30 configurations, 56 harmonic starts, 47 distinct directions, 36 in $I$, 0 in band; 122 accepted NEB paths; 0 counts in $[0.5,1.0)E_{\rm thr}$ at $\Lambda=0.0156$; `figures/fig1_ji_relation_test.png` and `figures/fig2_dw_micro_predictors.png`). As established in Round 1, the originally posted density ratios relied on Gaussian smoothing (bandwidth $\ge0.30$) in place of Ji’s band estimator and evaluated windows up to $3E_{\rm thr}$ (at $\Lambda=0.060$) and $10E_{\rm thr}$ (at all $\Lambda$) outside $E<W$, and remain withdrawn. The finite-step cutoff-crossing audit (`data/steps.csv`) likewise remains in the folder.

## 6. Reproduction and verification

With Python 3.10+, NumPy, SciPy, and Matplotlib installed, run from this folder:

```bash
python3 test_methods.py
python3 test_scaled_methods.py
python3 verify.py
python3 verify_scaled.py
```

Both raw archives are committed in `data/`: `data/raw.zip` (30-configuration pilot) and `data/scaled_raw.zip` (460-configuration scaled library with compact exact binaries, NEB path CSVs, skipped high-$|\Delta E|$ logs, and low-$|\Delta E|$ hop vectors). To rebuild all tables and figures from the committed archives:

```bash
python3 summarize_and_plot.py
python3 analyze_scaled.py --workers 2
python3 check_empirical_dos.py
python3 decompose_density.py
python3 analyze_exploration_convergence.py
python3 plot_scaled.py
```

To regenerate the configurations and NEB paths from seeds with a C++17 + OpenMP compiler (`g++`), run `bash explore.sh replay` (pilot) and `bash explore_scaled.sh scaled_replay` followed by `python3 analyze_scaled.py --from-explorer scaled_replay --out scaled_rebuilt --workers 2` and `python3 verify_scaled.py --root scaled_rebuilt`. See `report.md` for environment details and file inventory.
