# PC-005757 · The sign and magnitude of the quark-disconnected neutral-pion-pole contribution to hadronic light-by-light scattering in lattice QCD

**Partial result.** [BMW 2025, Appendix B.2](https://arxiv.org/html/2305.04570#A2.SS2) reports a negative linearized shift of **$-1.33(19)\times10^{-11}$** after extrapolation in $a^2$. This is the only continuum-extrapolated input for the disconnected shift used here. [Lin et al. 2025](https://arxiv.org/html/2411.06349v2#A1.SS6) find a positive shift on two finite-spacing ensembles. The checks below leave the origin of this difference and the physical continuum, infinite-volume answer open.

## Executive Summary

In isospin-symmetric QCD at physical isospin-averaged quark masses, let $C=F_{\rm conn}$ and $D=F_{\rm disc}$ be the two parts of the pion transition form factor (TFF). Choose the pion phase so that $C(0,0)>0$. Write the pion-pole contribution to the muon anomalous magnetic moment from hadronic light-by-light (HLbL) scattering as $A[F]=B[F,F]$, with the first entry on the double-virtual vertex and the second on the single-virtual vertex. The requested observable is

$$
\delta A=\left.\frac{d A[C+\varepsilon D]}{d\varepsilon}\right|_0
        =B[D,C]+B[C,D].
$$

A positive $\delta A$ means constructive interference. It is important to specify both the contraction and the observable when comparing signs.

1. **Contractions.** With equal $u,d$ propagators, the light, strange and optional charm vector loops have charge weights $1,-1,2$ relative to the connected charge factor. The extra fermion loop supplies a minus sign. Neither this algebra nor the common phase changes tested in Section 1 determine the sign of the averaged interference. These checks give no explanation for the opposite published signs.
2. **Two decay observables.** Christ et al. find an imaginary $\pi^0\to e^+e^-$ amplitude ratio of $-2.88(1.43)\%$ on 24ID. Lin et al. find $D(0,0)/C(0,0)=+1.45(25)\%$ on 24D. With diagonal errors the nominal separation is $2.99\sigma$, and the first ratio is just $2.02\sigma$ from zero. These different observables on similar ensembles motivate a matched check. They leave kinematic, pion-mass and lattice-spacing effects open.
3. **Momentum dependence.** At $Q^2=1\ \mathrm{GeV}^2$, the digitized equal-virtuality bands give $Q^2D=-0.598(13)$ MeV for BMW and $+0.572(24)$ MeV for Lin's point sources. Matching the virtualities clarifies the sign difference. The magnitude of the integral also depends on the continuation away from this diagonal and on long-distance contributions (Sections 3–4).
4. **Decay-amplitude comparison.** At $m_\pi=135$ MeV, the total $C_7^{Wr}$ of Lin et al. 2025 predicts an isospin-symmetric correction of $+2.12(20)\%$ of the anomaly normalization. Taking the continuum column of [Lin et al. 2026, Table 1](https://arxiv.org/html/2608.31024v1#S0.T1) (reconstructed isospin-symmetric sum $+0.50(86)\%$) as the main comparison gives a modest $+1.83\sigma$ difference under diagonal quoted errors ($-0.83\sigma$ for Mainz 2019). On the two individual coarse ensembles the nominal differences are larger—$+4.30\sigma$ on 32Dfine ($+0.35(36)\%$) and $+5.79\sigma$ on 24D ($+0.22(26)\%$)—but those finite-spacing figures rely on the unverified assumption that discretization effects between the coarse Iwasaki+DSDR ensembles and the finer Iwasaki ensembles used for Lin 2025's $C_7^{Wr}$ (together with unquantified slope systematics) are small (Section 5.2). This comparison does not settle the HLbL sign.
5. **Evidence on the shift.** BMW's $-1.33(19)\times10^{-11}$ is the sole continuum-extrapolated input here. [Mainz 2019, Sec. IV.4.3](https://arxiv.org/html/1903.09471#S4.SS4.SSS3) gives $-1.0(5)\times10^{-11}$ from a mass fit without a continuum extrapolation of this contribution, assigning 50% uncertainty. The illustrative mean $-1.29(18)\times10^{-11}$ combines one continuum-extrapolated and one non-extrapolated input and has no separate continuum interpretation (Section 6.1). Lin's finite-spacing 64I result is $+1.59(10)\times10^{-11}$.

## 1. Wick contractions and the scope of the sign checks

### 1.1 Relative signs in the isospin limit

Take $J_\mu=\sum_f Q_f\bar f\gamma_\mu f$ with $(Q_u,Q_d,Q_s,Q_c)=(2,-1,-1,2)/3$ and $P^0=(\bar u\gamma_5 u-\bar d\gamma_5 d)/\sqrt2$. Use $P^{0\dagger}=-P^0$ at $x$ and currents at $(z,\mu),(y,\nu)$. For Hermitian Euclidean gamma matrices and $G_u=G_d=G_l$, define

$$
\begin{aligned}
T_{\mu\nu}(z,y)&=\mathrm{tr}[G_l(x,z)\gamma_\mu G_l(z,y)\gamma_\nu G_l(y,x)\gamma_5],\\
H_\mu(z)&=\mathrm{tr}[G_l(x,z)\gamma_\mu G_l(z,x)\gamma_5],\\
L_\nu(y)&=\mathrm{tr}[\gamma_\nu (G_l-G_s+2G_c)(y,y)] .
\end{aligned}
$$

Here the trace is over spin and color. Drop $2G_c$ for a three-flavor current. Before space-time sums and projection, the two contributions to $\langle J_\mu J_\nu P^{0\dagger}\rangle$ are

$$
\begin{aligned}
\mathcal C_{\rm conn}&=q\,[T_{\mu\nu}(z,y)+T_{\nu\mu}(y,z)],\\
\mathcal C_{\rm disc}&=-q\,[H_\mu(z)L_\nu(y)+H_\nu(y)L_\mu(z)],\qquad
q=(Q_u^2-Q_d^2)/\sqrt2=\sqrt2/6 .
\end{aligned}
$$

Indeed, the direct Wick signs before conjugating the pion are $-$ for one loop and $+$ for two. On the loop containing the pion and one current, the flavor factor is $(Q_u-Q_d)/\sqrt2$. Multiplication by the isolated-loop charge $Q_u+Q_d$, $Q_s$ or $Q_c$ gives $q,-q,2q$. Both contractions with an isolated pion contain $\mathrm{tr}[\gamma_5(G_u-G_d)(x,x)]$ and vanish here. In the degenerate $l,s$ limit the light and strange vector loops cancel. This statement concerns those flavors only.

The minus in $\mathcal C_{\rm disc}$ is a Wick sign. For instance, $\gamma_5$-Hermiticity gives $T_{\nu\mu}(y,z)=T_{\mu\nu}(z,y)^*$, while $H$ and $L$ are separately imaginary for these local insertions. For $H=ih$ and $L=i\ell$, one must retain $HL=-h\ell$. The ensemble average of the product and its projection still carry dynamical information.

### 1.2 Algebra and a small Wilson-lattice test

[verify_wick_signs.py](code/verify_wick_signs.py) enumerates the six Grassmann pairings and uses a single seeded $2^3\times4$ SU(3) link field with Wilson masses $(0.15,0.30,0.80)$ in lattice units. [The numerical record](data/wick_checks.json) gives the sites and indices. This is a check on contraction code at fixed sites, before ensemble averaging or TFF extraction.

| Test | Observed absolute residual or change |
|---|---:|
| $\gamma_5$-Hermiticity of the three Wilson operators and inverses, maximum | $1.02\times 10^{-16}$ |
| $G_l-G_s=(m_s-m_l)G_lG_s$, using $\gamma_5 G_s^\dagger\gamma_5$ for $G_s$ | $1.73\times10^{-16}$ |
| Same difference with $G_sG_l$ | $1.73\times10^{-16}$ |
| Direct light-minus-strange vector trace vs the two complete intermediate-site sums | $1.92\times10^{-17}$ and $1.83\times10^{-17}$ |
| Degenerate light plus strange contribution | $0$ |
| Reversing the pion source sign or $\gamma_5$ at the source, or multiplying both currents by $i$ or by $-1$, maximum change of $\mathcal C_{\rm disc}/\mathcal C_{\rm conn}$ | $1.25\times10^{-14}$ |

The resolvent follows by inserting $D_s-D_l=(m_s-m_l)I$ between inverses of $D_l$ and $D_s$. The two products coincide under this assumption. This checks the mass ordering and algebra underlying [Lin, Supplement A.6](https://arxiv.org/html/2411.06349v2#A1.SS6) and [BMW, Appendix B.1](https://arxiv.org/html/2305.04570#A2.SS1). The intermediate sum covers the **full** operator domain. For a control, restricting the sum to the time slice of $y$ inserts a projector between the propagators. This changes the toy vector trace by $2.40\times10^{-4}$ in absolute value. We draw no conclusion about either group's source support, action or estimator implementation.

**Independent charged-operator check.** In the light sector write $Q=S+\tau^3/2$, extending $S$ by the heavy charges. For $T_+=|u\rangle\langle d|$, $T_-=T_+^\dagger$, replace the pair $(\tau^3/2,\tau^3)$ in the isovector current and pion by $(T_-,T_+)$ or $(T_+,T_-)$. Retain the common source factor $-1/\sqrt2$. The flavor traces satisfy $\mathrm{tr}_l[(\tau^3/2)\tau^3]=\mathrm{tr}_l[T_-T_+]=\mathrm{tr}_l[T_+T_-]=1$. With two isoscalars or two neutral isovectors the connected flavor trace contains an odd power of $\tau^3$ and vanishes. In the disconnected case the isolated isovector trace vanishes, as does the pion–isoscalar trace. The surviving mixed terms require both positions for $S$.

The function `charged_correlator` builds $48\times48$ flavor, spin and color matrices including these off-diagonal vertices. It constructs propagator blocks for each site pair, contracts each permutation along its cycles and separates isolated loops by flavor. The neutral traces and their final coefficients are not inputs to that function. For three choices of sites and indices, two charge assignments and four components (connected, light, strange, charm), the largest relative difference from the neutral calculation is $3.1\times10^{-15}$. The [record](data/wick_checks.json) includes all 24 comparisons as real and imaginary parts. Giving both off-diagonal vertices the same charge yields zero in every component. This tests the specified physical-basis SU(2) identity.

### 1.3 What can be compared across calculations

* A consistent overall change of the pion phase, current phases or sign of the antisymmetric tensor multiplies the extracted $C,D$ by the same factor. It cancels in $D/C$ wherever $C\ne0$. In the real TFF convention a common sign reversal also cancels in the two products in $\delta A$. No comparison of momentum frames follows from this argument.
* [ETMC, Secs. II.2–II.3](https://arxiv.org/html/2308.12458#S2.SS3) uses charged fields in a twisted-mass calculation. Section 1.2 does not implement ETMC's Eq. (20). Finite-spacing isospin breaking, charged-field phases, current renormalization and the heavy-current normalization in that analysis are outside our test. Section 3.2 reads the plotted components directly from their figure.
* For the trace orderings relevant to [Su, Liu and Sun, Sec. III](https://arxiv.org/html/2607.27868v1#S3.SS3), distinguish two operations. Write $Y=G_l(y,x)$. With an ordinary adjoint, $\mathrm{tr}[\gamma_\nu Y\gamma_5G_l(x,y)]=\mathrm{tr}[\gamma_\nu YY^\dagger\gamma_5]$. Cyclically moving the last $\gamma_5$ around the trace and then through $\gamma_\nu$ gives a minus sign. Moving it through **$Y^\dagger$** instead has no such justification. On the example field, $\mathrm{tr}[\gamma_\nu Y\gamma_5Y^\dagger]$ divided by the preceding direct trace is about $1.638\,i$. For one connected orientation the analogous ratio is $1.229-2.131\,i$. Anticommutation with a current does not test these latter orderings. The examples establish no sign cancellation between implementations and identify no error in the authors' calculations.

## 2. Which quantities have opposite signs?

The comparison distinguishes published shifts in $a_\mu$ (units of $10^{-11}$), ratios of form factors, ratios of projected correlators and ratios of decay amplitudes. The pole shifts address the integral directly. The other quantities help compare the underlying signals.

| Source | Quantity and treatment | Result or observation |
|---|---|---|
| [BMW 2025, Appendix B.2, Fig. 16](https://arxiv.org/html/2305.04570#A2.SS2) | Light-minus-strange vector loop, linearization of the master formula, linear continuum fit in $a^2$ | $-1.33(19)$ |
| [Mainz 2019, Sec. IV.4.3, Fig. 13](https://arxiv.org/html/1903.09471#S4.SS4.SSS3) | Difference with and without disconnected diagrams, physical-mass fit only for this term | $-1.0(5)$, including the assigned 50% uncertainty |
| [Lin et al. 2025, Eqs. (S43)–(S44), Fig. S7](https://arxiv.org/html/2411.06349v2#A1.SS6) | Connected and disconnected form factors paired, $r_{\rm cut}=1.8$ fm, finite spacing | 24D $+1.92(27)$ point source or $+1.70(23)$ stochastic, 64I $+1.59(10)$ |
| [Mainz E250, Fig. 4](https://arxiv.org/html/2311.07330) and [follow-up](https://arxiv.org/html/2503.11428) | Double-virtual $D/C$ at finite spacing, preliminary | Negative central values in the samples in Section 3.1 |
| [ETMC 2023, Fig. 4](https://arxiv.org/html/2308.12458#S2.SS5) | Euclidean amplitude at $\tau=0$, orbit 10, including charm | Negative central values in Section 3.2 |
| [Christ et al., Table III](https://arxiv.org/html/2208.03834) | $\pi^0\to e^+e^-$ on 24ID | Negative central ratios for both parts (below) |
| [Su, Liu and Sun, Tables I–II](https://arxiv.org/html/2607.27868v1#S4) | C24P29 at $m_\pi=292.7(1.2)$ MeV and $a=0.10530(18)$ fm | $D/C=+0.78(30)\%$ for equal virtualities, $+0.82(52)\%$ for the $2:1$ case and $+0.96(1.13)\%$ for the single-virtual case |
| [JLQCD 2012, Figs. 3–4](https://arxiv.org/html/1206.1375) | Normalized on-shell amplitude, same finite-size prescription | Central value decreases from $1.011(19)$ to $1.005(20)$, a statistically weak effect |
| [Mainz 2016, Fig. 9](https://arxiv.org/html/1607.08174#S4.SS3.SSS4) | Two-flavor E5 time-dependent amplitude | The plotted disconnected component includes a factor $-100$ |

The TFF sign on C24P29 is the **prior partial result** in the problem record. For example, the first ratio uses the hybrid-method columns $100(1.63/209.5)$. The two central values have the same sign at that kinematic point. A full pole integral at physical masses requires other momenta and control of the lattice limits. BMW and Lin discuss light-minus-strange loops. The ETMC figure also displays a charm loop. The choice of sea quarks alone does not specify the current in the measured loop.

We take the Lin shifts as quoted. Their description of Fig. S7 pairs one connected and one disconnected form factor. This specifies a cross term. From the plot alone we have not verified the normalization of the two placements in the integrated result. Section 4.1 specifies which terms we include.

### 2.1 A comparison on the 24ID/24D ensemble type

[Christ et al., Tables I and III](https://arxiv.org/html/2208.03834) quote $a^{-1}=1.015$ GeV and $m_\pi=140$ MeV for 24ID. [Lin et al. 2025, Table 1 and Table S I](https://arxiv.org/html/2411.06349v2#A1.SS2) quote $a^{-1}=1.023(2)$ GeV and $m_\pi=142.6(3)$ MeV for 24D. Similar simulation parameters make this comparison informative. We do not assume identical sampled configurations or analysis procedures.

| Quantity | Disconnected $d$ | Connected $c$ | $100d/c$ in percent |
|---|---:|---:|---:|
| 24ID $\operatorname{Im}\mathcal A$ (eV) | $-1.11(55)$ | $38.58(54)$ | $-2.88\pm1.43$ |
| 24ID $\operatorname{Re}\mathcal A$ (eV) | $+0.62(40)$ | $-23.06(40)$ | $-2.69\pm1.74$ |
| 24D $F(0,0)$, $SO(3)$ ($10^{-3}\,\mathrm{GeV}^{-1}$) | $+4.1(7)$ | $283.0(1.6)$ | $+1.45\pm0.25$ |
| 24D $F(0,0)$, $SO(4)$ (same units) | $+4.1(7)$ | $284.6(1.7)$ | $+1.44\pm0.25$ |

For each ratio $R=100d/c$, propagate the errors as $\sigma_R^2=10^4[(\sigma_d/c)^2+(d\,\sigma_c/c^2)^2]$. The $SO(3)$ ratio minus the imaginary-amplitude ratio is $4.326\pm1.447$ percentage points, giving $2.99$ in units of the quadrature error ($2.98$ for $SO(4)$). These diagnostics set both within-ratio and between-study covariances to zero. The two 24D TFF averages share data. The ratios use the separate connected and disconnected columns before the listed mass and volume corrections.

At leading electromagnetic order the on-shell two-photon cut relates the absorptive decay amplitude to $\pi^0\to\gamma\gamma$ in the physical limit, which motivates looking at the imaginary part. The lattice estimators involve different projections, and equality of their finite-lattice ratios has not been demonstrated here. The imaginary-amplitude ratio alone is $2.02$ nominal standard errors from zero. The separation is neither a significance for a common-observable discrepancy nor a way to exclude kinematic, mass, volume or lattice-spacing dependence.

## 3. Comparing the published plots

The numerical inputs in this section are digitizations of vector graphics. The error bars are approximate. We have used diagonal errors when making local averages or fitting curves. Adjacent band samples can be highly correlated, so the objective functions below do not give calibrated significances.

### 3.1 Equal photon virtualities

The first three data columns are $Q^2D(-Q^2,-Q^2)$ in MeV, interpolated at the same $Q^2$ from [BMW Fig. 16](https://arxiv.org/html/2305.04570#A2.SS2) and [Lin Fig. S6](https://arxiv.org/html/2411.06349v2#A1.SS6). The last column uses [Mainz Fig. 4 and Eq. (8)](https://arxiv.org/html/2311.07330), inverse-variance averaging $100D/C$ within $0.12\ \mathrm{GeV}^2$ of the stated point. The ensembles, actions and methods still differ. At $2.50\ \mathrm{GeV}^2$ the BMW band extends beyond its plotted data points. The E250 column uses nearby samples only, with the highest at $1.45\ \mathrm{GeV}^2$.

| $Q^2$ ($\mathrm{GeV}^2$) | BMW, finest | Lin 24D, point | Lin 24D, $U(1)$ | E250 ratio (%) |
|---:|---:|---:|---:|---:|
| 0.24 | $-0.453(24)$ | $+0.587(53)$ | $+0.554(45)$ | $-1.72(22)$ |
| 0.50 | $-0.642(22)$ | $+0.715(32)$ | $+0.721(25)$ | $-1.53(19)$ |
| 1.00 | $-0.598(13)$ | $+0.572(24)$ | $+0.598(15)$ | $-1.33(14)$ |
| 1.50 | $-0.448(10)$ | $+0.402(16)$ | $+0.404(12)$ | $-0.90(17)$ |
| 2.00 | $-0.299(12)$ | $+0.281(12)$ | $+0.275(8)$ | — |
| 2.50 | $-0.167(30)$ | $+0.200(10)$ | $+0.199(6)$ | — |

For Lin point-source values $y_L$ and BMW values $y_B$, minimizing $\sum (y_L-\kappa y_B)^2/(\sigma_L^2+\kappa^2\sigma_B^2)$ at 21 equally spaced virtualities from $0.15$ to $2.15\ \mathrm{GeV}^2$ gives $\kappa=-0.958$ with diagonal objective $53.35$ for 20 nominal degrees of freedom. The ratio varies from about $-1.30$ at $0.24$ to $-0.90$ at $1.50$. A constant rescaling is at best descriptive. For finite $D(0,0)$ the product $Q^2D$ vanishes at the origin for either sign.

### 3.2 ETMC flavor components

[ETMC Fig. 4](https://arxiv.org/html/2308.12458#S2.SS5) shows $\widetilde A(\tau)$ for spatial momentum squared $10(2\pi/L)^2\simeq0.516\ \mathrm{GeV}^2$. At $\tau=0$, dividing out the plotting factor ten and normalizing to the connected component gives the following percentages.

| Ensemble | Light | Strange | Charm | Sum |
|---|---:|---:|---:|---:|
| cC211 | $-1.18(11)$ | $+0.36(9)$ | $-0.05(13)$ | $-0.87(19)$ |
| cD211 | $-1.36(13)$ | $+0.44(11)$ | $-0.19(18)$ | $-1.11(25)$ |

Here the errors use the plotted disconnected uncertainties in quadrature with the connected central value held fixed. The light contribution dominates these particular sums. The time slice precedes the transform to the TFF, and its spatial momentum is distinct from a photon virtuality. Agreement of the sum with a plotted total would check plot reading only.

## 4. Integral conventions and numerical sensitivity

### 4.1 Both placements of the disconnected TFF

For $Q_1,Q_2\ge0$, $\tau=\cos\theta$ and $Q_3^2=Q_1^2+Q_2^2+2Q_1Q_2\tau$, put $X_{ij}=X(-Q_i^2,-Q_j^2)$ with $Q_0=0$. Following [BMW Eq. (16)](https://arxiv.org/html/2305.04570#S2.SS2) and [Nyffeler 2016](https://arxiv.org/html/1602.03398), use

$$
B[X,Y]=\left(\frac{\alpha}{\pi}\right)^3
\int_0^\infty dQ_1\int_0^\infty dQ_2\int_{-1}^{1}d\tau\,
\left[w_1 X_{13}Y_{20}+w_2 X_{12}Y_{30}\right].
$$

**Momentum labels.** [Lin et al. 2025, Eq. (1)](https://arxiv.org/pdf/2411.06349v2#page=1) writes the first product as $Y_{10}X_{23}$. This is the ordering obtained by interchanging the dummy variables $Q_1,Q_2$ in the first term above. With this ordering the corresponding weight in **our** notation is $w_1(Q_2,Q_1,\tau)$. The measure and $Q_3^2$ are unchanged. The second product already agrees. Section 4.2 tests this change of variables. It is a prescription for translating the formulas and does not establish which arguments either code actually passed to its weight function.

Thus each kernel has **two** linear terms. In general $B[D,C]$ and $B[C,D]$ need not be equal. For fixed $C,D$ one has

$$
A[C+D]-A[C]=\delta A+A[D].
$$

The extra term matters when identifying a quoted shift as a derivative. For a check on the $(64,36,50)$ grid in Section 4.2 take the BMW $z$ expansion as a test shape $C_*$ with $A[C_*]=58.282310$ in units of $10^{-11}$. With $D_*=-0.015C_*$, the code gives $\delta A_*=-1.748469$, $A[D_*]=0.013114$ and a finite difference of $-1.735356$. The derivative equals $-0.030A[C_*]$, with equal contributions from the two placements for this proportional example. This test does not estimate the actual Mainz quadratic term.

### 4.2 Integration checks

[hlbl_pi0_kernel.py](code/hlbl_pi0_kernel.py) implements the weight functions and mapped Gauss–Legendre quadrature. The integration variables for momenta are $Q=0.35(1+u)/(1-u+0.70/Q_{\max})$ in GeV. At the tabulated extrema in [Nyffeler's Table 3](https://arxiv.org/pdf/1602.03398#page=11), the code gives $w_1=4.563,-0.0044$ and $w_2=0.495$. The script also checks angular endpoint expansions. The pion mass in the pole kernel is $0.1349768$ GeV. The rescaling in Section 5.2 applies to a separate calculation.

| $(n_Q,n_\tau,Q_{\max}/\mathrm{GeV})$ | VMD | LMD+V | BMW $z$ expansion |
|---|---:|---:|---:|
| (24,16,10) | 56.64929 | 62.85021 | 58.18459 |
| (32,20,20) | 56.64481 | 62.92102 | 58.26133 |
| (48,28,30) | 56.64260 | 62.93281 | 58.27466 |
| (64,36,50) | 56.64221 | 62.93962 | 58.28231 |
| (96,48,80) | 56.64206 | 62.94193 | 58.28493 |
| (128,64,120) | 56.64203 | 62.94279 | 58.28589 |

These are full test integrals in units of $10^{-11}$. The VMD inputs are $M_V=0.77$ and $F_\pi=0.092277$ GeV. The last column uses the rounded coefficients for one analysis variation in [BMW Appendix A](https://arxiv.org/html/2305.04570#A1). This is a reference shape for the following exercises. The difference between the last row and the $(64,36,50)$ row is below $0.004$ for these three tests. This compares grids only. Model and lattice uncertainties are separate.

**Check with distinct shapes.** For the $p=2$ free-intercept fit to BMW data in Section 4.3, the two placements are unequal. The [grid and cutoff tests](data/pheno_and_systematics.json) keep both input functions fixed.

| $(n_Q,n_\tau,Q_{\max}/\mathrm{GeV})$ | $B[D,C_*]$ | $B[C_*,D]$ | Sum ($10^{-11}$) |
|---|---:|---:|---:|
| (32,20,50) | $-0.572053$ | $-0.376141$ | $-0.948194$ |
| (64,36,50) | $-0.572026$ | $-0.376116$ | $-0.948142$ |
| (96,48,50) | $-0.572024$ | $-0.376115$ | $-0.948139$ |
| (96,48,80) | $-0.572024$ | $-0.376144$ | $-0.948169$ |

On the $(64,36,50)$ grid, $[A[C_*+D]-A[C_*-D]]/2$ also gives $-0.948142$, whereas $A[C_*+D]-A[C_*]=-0.944138$ includes $A[D]=+0.004004$. All entries are in units of $10^{-11}$. The extra digits allow the numerical checks to be reproduced. They carry no implication about physical accuracy.

On this grid, relabeling both the first product and its weight as in Section 4.1 gives $-0.931060$ from $w_1$ and $-0.017082$ from $w_2$, again $-0.948142$. As a control, changing the first product alone gives $-1.106308$. This deliberately mismatched example shows why the kernel arguments matter. We do not attribute this mismatch to either collaboration.

### 4.3 Low virtuality and the radial cutoff

The finest point in [BMW's shift plot](data/bmw2025_amu_disc.csv) is $-0.860(181)$ compared with $+1.92(27)$ for Lin's 24D point sources. The magnitudes differ by a factor of about 2.2 even though some equal-virtuality magnitudes in Section 3 are close. Two sensitivity checks illustrate why extracting the shift from those curves alone is hazardous.

**Continuation of diagonal data.** The [fit script](code/verify_pheno_and_systematics.py) uses, for $s=Q_1^2,t=Q_2^2$,

$$
D(-s,-t)=\frac{c_0+c_1(s+t)}{[(1+s/M^2)(1+t/M^2)]^p}.
$$

The fits use 46 digitized BMW rest-frame points for $Q^2D$ and 31 E250 ratios. For E250 we multiply the ratios by the BMW $z$ expansion evaluated on the diagonal. In both calculations this **total** TFF substitutes for the connected shape in the integral. This is an approximation even at matched masses and spacing. The assumed form supplies the unequal-virtuality and single-virtual values.

| Data | $p$ | $10^3 c_0$ ($\mathrm{GeV}^{-1}$) | $M$ (GeV) | Diagonal $\chi^2$/dof | $\delta A$ ($10^{-11}$) |
|---|---:|---:|---:|---:|---:|
| BMW | 2 | $-0.573\pm0.815$ | 0.775 | 42.3/43 | $-0.948$ |
| BMW | 2 | 0 fixed | 0.762 | 42.8/44 | $-0.829$ |
| BMW | 2 | $-3.4$ fixed | 0.880 | 58.6/44 | $-1.584$ |
| BMW | 2.5 | $-1.758\pm0.543$ | 1.052 | 38.6/43 | $-1.113$ |
| E250 | 2 | $-4.186\pm1.578$ | 0.980 | 33.9/28 | $-1.843$ |
| E250 | 2 | 0 fixed | 0.744 | 38.6/29 | $-0.978$ |
| E250 | 2.5 | $-3.914\pm1.202$ | 1.262 | 33.6/28 | $-1.753$ |

At $p=2$, forcing the BMW intercept to have the magnitude of Lin's 64I $D(0,0)$ and a negative sign increases the diagonal objective by $16.33$. The quoted $c_0$ errors are local fit errors in the chosen model. Changing $p$ changes the inferred intercept. Further, a symmetric term proportional to $(s-t)^2$ times a decaying function is invisible at $s=t$ but can change the single-virtual slice. There is no significance or systematic interval assigned here from these fits.

**Radial slices.** [Lin et al. 2025, Fig. S7](https://arxiv.org/html/2411.06349v2#A1.SS6) describe a cut at $1.8$ fm on the disconnected side, with the connected side fully integrated. From the [plotted samples](data/lin2025_amu_rslice.csv), undo the factor ten for disconnected curves and use a uniform Riemann sum with the median sample spacing $\Delta r\simeq0.208$ fm. Errors below are $\Delta r\sqrt{\sum_i \sigma_i^2}$. With unknown bin correlations these are neither bounds nor estimates of a truncation error.

| Series ($10^{-11}$) | $r\le1.8$ fm | $1.8<r\le3.0$ fm | All plotted $r>1.8$ fm | All sampled bins |
|---|---:|---:|---:|---:|
| 64I connected | $50.533(151)$ | $4.977(83)$ | $5.038(93)$ | $55.571(177)$ |
| 64I disconnected | $1.565(50)$ | $-0.743(154)$ | $-0.711(212)$ | $0.854(218)$ |
| 24D disconnected | $2.117(159)$ | $-0.746(405)$ | $-0.403(467)$ | $1.714(493)$ |

Both disconnected series have negative central sums in the $1.8$–$3.0$ fm window. All three series include the first positive-radius point at $0.222$ fm. The connected sum differs from the authors' $59.08(47)$ in Table S V. The approximate sums leave open how much of the tail is correlated noise. We make no correction to the published numbers on this basis.

### 4.4 Checking the extrapolations

Using the six points digitized from BMW Fig. 16 with weights $1/\sigma_i^2$ gives the following checks. The variable of the linear and quadratic fits is $a^2$. Errors are from the diagonal weighted least-squares normal matrix, without an extra scale factor.

| Fit to BMW data | Intercept or constant ($10^{-11}$) | $\chi^2$/dof |
|---|---:|---:|
| Linear, all six | $-1.337\pm0.188$ | 3.36/4 |
| Quadratic, all six | $-0.872\pm0.433$ | 1.94/3 |
| Linear, omit coarsest | $-1.252\pm0.235$ | 3.00/3 |
| Linear, finest three | $-0.869\pm0.336$ | 0.18/1 |
| Constant, finest three | $-0.914\pm0.100$ | 0.20/2 |

The first fit reproduces BMW's published $-1.33(19)$ to digitization accuracy. The remaining fits use subsets or alternative forms on the same data. They illustrate sensitivity to the continuum fit.

For [Mainz Fig. 13](data/mainz2019_damu_disc.csv) we instead fit $b(m_K^2-m_\pi^2)$ through the origin. At $(0.4956^2-0.1350^2)\ \mathrm{GeV}^2$ the result is $-1.010\pm0.314$ in the same units. This is a **mass extrapolation only**. The fit has no $a$ term and its error does not replace the 50% assigned by Mainz.

## 5. Two indirect checks

### 5.1 A vector-mixing model

A simple mass-mixing model illustrates how a negative sign can arise. In the ideal nonstrange and strange vector basis, use electromagnetic couplings $(1/(3\sqrt2),-1/3)$, a $\pi^0\rho V$ vertex $(g,0)$ and the squared-mass matrix

$$
\begin{pmatrix}M_n^2+2\delta & \sqrt2\delta\\ \sqrt2\delta & M_s^2+\delta\end{pmatrix}.
$$

Here $M_n,M_s$ are **vector masses**, distinct from the quark masses. Expanding the matrix propagator to first order in $\delta$ and subtracting its diagonal unmixed value gives for the isoscalar leg

$$
\frac{D}{C}\bigg|_{\rm model}
=-2\delta\left(\frac{1}{Q^2+M_n^2}-\frac{1}{Q^2+M_s^2}\right).
$$

The sign is negative for $M_s>M_n$ and $\delta>0$. For illustration set $2\delta=M_\omega^2-M_\rho^2$, $M_n=M_\omega$, $M_s=M_\phi$ and $(M_\rho,M_\omega,M_\phi)=(0.77526,0.78266,1.01946)$ GeV. The on-shell model ratio is $-0.773\%$. The script averages the two assignments of $\rho$ and $\omega$ propagators times this factor on the isoscalar leg and uses a VMD reference for $C$. It gives $\delta A=-0.689\times10^{-11}$. Fitting just the normalization of this shape to the 45 BMW rest-frame points with $Q^2>0.05\ \mathrm{GeV}^2$ gives a poor description ($\chi^2_{\rm diag}/\mathrm{dof}\simeq1672/44$). This is an illustration of model dependence. It carries no weight in Section 6.1.

### 5.2 The $C_7^{Wr}$ comparison at 135 MeV

Define $K=F_\pi F(0,0)$ and $K_0=1/(4\pi^2)$. In isospin symmetry, the anomaly condition and [Lin et al. 2026, Eqs. (8)–(12)](https://arxiv.org/html/2608.31024v1#S0.SS0.SSS0.Px2) give for the **sum of contractions**

$$
\Delta K^{\rm IS}=K-K_0=
\left[\widehat{\mathcal K}^{(3)}(m_\pi^2)-\widehat{\mathcal K}^{(3)}(0)\right]_{\delta m=0}.
$$

IS denotes the isospin-symmetric correction. The isospin-breaking entries of Table 1 are excluded. Use the linear chiral term from [Lin et al. 2025, Eq. (S45)](https://arxiv.org/html/2411.06349v2#A1.SS7) with the chiral intercept identified with $K_0$ for the total. Higher-order mass terms are neglected. This matching of a fitted slope to the finite-mass correction is an approximation.

**Mass and normalization.** The 2026 paper uses two coarse Iwasaki+DSDR ensembles with nearly physical pion masses: 24D ($a^{-1}=1.023(2)$ GeV, $m_\pi=143.1(3)$ MeV) and 32Dfine ($a^{-1}=1.378(5)$ GeV, $m_\pi=142.9(7)$ MeV), and performs a two-point linear extrapolation in $a^2$ to the continuum. [The text preceding Eq. (17) and the caption of Table 1](https://arxiv.org/html/2608.31024v1#S0.SS0.SSS0.Px3) specify that the quark-mass insertion is rescaled by $(m_\pi^{\rm iso}/m_\pi^{\rm lat})^2$ with $m_\pi^{\rm iso}=0.135$ GeV on each ensemble (relative factors $0.8900$ on 24D and $0.8925$ on 32Dfine). We evaluate the $C_7^{Wr}$ formula directly at $0.135$ GeV; the Table 1 entries are already rescaled. For $c=C_7^{Wr}/(10^{-3}\ \mathrm{GeV}^{-2})$ the predicted percentage and its propagated error are

$$
P=-\frac{100}{K_0}\frac{64}{3}(0.135)^2\,10^{-3}\,c
  =-1.534920876\,c,\qquad \sigma_P=1.534920876\,\sigma_c.
$$

**Reference columns and errors.** [Lin et al. 2026, Table 1](https://arxiv.org/html/2608.31024v1#S0.T1) reports the connected and disconnected isospin-symmetric terms separately across three columns: continuum ($+0.25(46)\%$ connected, $+0.25(73)\%$ disconnected), 32Dfine ($+0.31(19)\%$, $+0.04(31)\%$), and 24D ($+0.36(16)\%$, $-0.14(20)\%$). For each column we reconstruct the IS sum at zero covariance and round its quadrature error to two decimal places: $+0.50(86)\%$ in the continuum (unrounded error $0.8628\%$), $+0.35(36)\%$ on 32Dfine ($0.3636\%$), and $+0.22(26)\%$ on 24D ($0.2561\%$). As consistency checks, linearly extrapolating the two reconstructed ensemble sums in $a^2$ (weights $-1.2278$ for 24D and $+2.2278$ for 32Dfine) yields $+0.51(87)\%$, matching the continuum sum within rounding, and the combined IS decay widths in SM Eq. (S1) ($7.82(13)$ eV continuum, $7.80(6)$ eV on 32Dfine, and $7.78(4)$ eV on 24D versus $\Gamma^{\rm ABJ}=7.743(16)$ eV) imply $\Delta K^{\rm IS}/K_0\approx+0.50(83)\%$, $+0.37(37)\%$, and $+0.24(24)\%$ (linearized, subtracting $\sigma_{\rm ABJ}=0.016$ eV in quadrature), closely matching our zero-covariance quadrature errors. The table below uses unrounded predictions and $z=(P-R)/\sqrt{\sigma_P^2+\sigma_R^2}$ with uncorrelated errors between prediction and reference $R$, taking each published $C_7^{Wr}$ error directly.

| Input | $c$ | $P$ (%) | Continuum $R$ (%) | $z_{\rm cont}$ | 32Dfine $R$ (%) | $z_{\rm 32Dfine}$ | 24D $R$ (%) | $z_{\rm 24D}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Lin 2025 connected | $-0.61(11)$ | $+0.94(17)$ | $+0.25(46)$ | $+1.40$ | $+0.31(19)$ | $+2.46$ | $+0.36(16)$ | $+2.48$ |
| Lin 2025 disconnected from 64I | $-0.77(7)$ | $+1.18(11)$ | $+0.25(73)$ | $+1.26$ | $+0.04(31)$ | $+3.48$ | $-0.14(20)$ | $+5.82$ |
| **Lin 2025 total** | $-1.38(13)$ | **$+2.12(20)$** | **$+0.50(86)$** | **$+1.83$** | $+0.35(36)$ | $+4.30$ | $+0.22(26)$ | $+5.79$ |
| [Mainz 2019 total, Eq. (57)](https://arxiv.org/html/1903.09471#S4.SS2) | $+0.16(18)$ | $-0.25(28)$ | $+0.50(86)$ | $-0.83$ | $+0.35(36)$ | $-1.31$ | $+0.22(26)$ | $-1.23$ |

Using the unrounded sum errors changes the Lin 2025 total $z$-values only slightly: $+1.827$ (continuum; $+1.80$ against the directly extrapolated ensemble sum, or $+1.89$ against the SM Eq. (S1) implied width error), $+4.263$ (32Dfine), and $+5.846$ (24D); for Mainz 2019 the unrounded values are $-0.823$, $-1.304$, and $-1.236$.

**Why the continuum comparison is the main result.** We take the continuum comparison ($+1.83\sigma$ for the Lin 2025 total and $-0.83\sigma$ for Mainz 2019) as our main decay-amplitude result rather than the finite-spacing 32Dfine ($+4.30\sigma$) or 24D ($+5.79\sigma$) differences. Treating those larger finite-spacing significances as physical tensions would assume that discretization effects between the compared ensembles are small relative to the $0.26$–$0.36\%$ reference uncertainties. That assumption is not justified here for three reasons. First, the ensembles and gauge actions do not match: Lin 2025 extracts $C_7^{Wr,\rm conn}$ from the finer Iwasaki ensembles 48I ($a^{-1}=1.731(3)$ GeV) and 32IcH ($a^{-1}=1.785(5)$ GeV) and $C_7^{Wr,\rm disc}$ from 64I ($a^{-1}=2.355(5)$ GeV), whereas 24D ($a^{-1}=1.023(2)$ GeV) and 32Dfine ($a^{-1}=1.378(5)$ GeV) use a coarser Iwasaki+DSDR action (making the statistical datasets disjoint, while introducing an action and lattice-spacing mismatch), and Mainz 2019 Eq. (57) comes from a continuum-and-chiral fit (whose $a^2$ term does not enter the disconnected shift fit of Section IV.4.3). Second, discretization effects on the coarse DSDR ensembles are not bounded below the finite-spacing statistical errors: Lin 2025 Tables S I–S II show $3$–$7\%$ lattice-spacing shifts in $F(0,0)$ on 32Df (32Dfine) and 24D relative to the continuum (and exclude 24DH from the mass-slope fit for coarse-spacing artifacts); Lin 2026 itself estimates $\sim20\%$ relative $O(a^2\Lambda_{\rm QCD}^2)$ discretization effects on $\Delta K/K_0$, while its connected IS term $\Delta K^{\rm IS,conn}/K_0$ arises from a $\sim90\%$ cancellation between opposite-sign $\sim-1.6\%$ and $+2.0\%$ pieces (Fig. 1) whose discretization shifts need not cancel equally; and although the 24D and 32Dfine IS sums in Table 1 agree statistically ($+0.22(26)\%$ vs $+0.35(36)\%$, a $0.3\sigma$ difference, with $\Delta K^{\rm IS,disc}/K_0$ moving from $-0.14(20)\%$ to $+0.04(31)\%$, $0.5\sigma$), the two-point linear-$a^2$ continuum extrapolation shifts the central IS sum to $+0.50\%$ and widens its uncertainty to $0.86\%$, showing that $O(a^2)$ shifts of order $0.5$–$0.8$ percentage points are not excluded by these two ensembles. Third, as Lin et al. state after Eq. (S45), the quoted connected-slope error is purely statistical and omits chiral-truncation (from the $m_\pi\approx340$ MeV point), finite-volume, and excited-state systematics; higher-order chiral terms and any connected–disconnected covariance are also outside this diagonal-error model.

**Interpretation of the separate rows.** The anomaly fixes the sum. Assigning separate chiral intercepts and identifying their subtractions with the corresponding $\widehat{\mathcal K}^{(3)}(0)$ terms requires further input. For example, equal and opposite $O(m_\pi^2)$ shifts in those subtractions would affect the two rows while leaving the total unchanged. Lin's disconnected coefficient also uses a vanishing disconnected chiral intercept to extract a slope from 64I alone. The exact light-minus-strange cancellation at $m_l=m_s$ does not by itself imply that assumption at $m_l\to0$ with $m_s$ fixed. Hence the separate rows are conditional diagnostics. The raw 24D ratio $D(0,0)/C(0,0)$ in Section 2.1 is neither a $C_7$ coefficient nor the subtracted $\Delta K^{\rm IS,disc}/K_0$. We keep it out of the mass-rescaled table.

## 6. Interpretation and open questions

### 6.1 Which number is continuum-extrapolated?

**BMW 2025 gives $-1.33(19)\times10^{-11}$**, the only continuum-extrapolated input here for the requested derivative. BMW linearizes its pole formula and extrapolates the disconnected shift in $a^2$. We quote its uncertainty unchanged, without an additional allowance for the sign discrepancy.

Mainz 2019's $-1.0(5)\times10^{-11}$ is **non-extrapolated in lattice spacing for this term**. Mainz finds $-1.0(3)$ from the mass fit and assigns 50% uncertainty in view of the limited continuum information. Use $0.5$ as the assigned uncertainty, without adding another $0.3$ in quadrature. A continuum treatment elsewhere in the paper for the TFF or the full pole contribution does not change the status of this particular estimate. Moreover, Section IV.4.3 describes a difference between calculations with and without the disconnected contribution. At fixed shapes such a difference includes $A[D]$ as well as the interference (Section 4.1). We have not extracted a separate Mainz derivative.

Treating the two negative shifts as comparable and their errors as independent, take $w_i=\sigma_i^{-2}$ and express each $x_i$ in units of $10^{-11}$. The original inverse-variance calculation then gives

$$
\bar x=\frac{\sum w_ix_i}{\sum w_i}=-1.2884,\qquad
(\sum w_i)^{-1/2}=0.1776,\qquad
\sum w_i(x_i-\bar x)^2=0.381 .
$$

Thus $-1.29(18)\times10^{-11}$ ($\chi^2/\mathrm{dof}=0.38/1$) is only a **mixed average of one continuum-extrapolated and one non-extrapolated input**. Because the arithmetic ignores the different definitions and extrapolations, we do not use this number as a continuum estimate.

[WP25, Sec. 6.3](https://arxiv.org/html/2505.21476v3) carries the disconnected term as an uncertainty. For scale, adding BMW's shift or Lin's positive 64I shift to the updated connected central value $59.4$ in the WP25 footnote gives $58.07$ or $60.99$, respectively, in units of $10^{-11}$. These are conditional central values. The underlying calculations can share inputs.

### 6.2 What remains open

The tested common phases and resolvent identities did not explain the opposite signs. They do not cover every projection, frame, estimator, current normalization or implementation. Neither an implementation error nor its location can be inferred from these tests. The 24ID/24D comparison does not exclude the effects of virtuality, pion mass, lattice spacing, volume or statistical fluctuations.

A discriminating test would use the same configurations, current definitions and source positions. First compare the light-minus-strange loop and pion–vector trace before projection, including the factors of $i$ and the Wick sign. Next compare both current orderings and the resulting $D/C$ at the same photon momenta. Finally integrate the same $C,D$ with both linear placements and compare the cutoff dependence with correlated uncertainties. A physical determination would also need the single-virtual and unequal-virtuality information and controlled continuum and volume limits. This reanalysis supplies neither a new lattice determination in those limits nor an explanation of the discrepancy.

## 7. Reproduction and sources

Run `sh run.sh` with the supplied [data](data/). [README.md](README.md) describes the dependencies and the optional digitization. [published_inputs.json](data/published_inputs.json) lists the main table entries, their units and sources. The papers are also linked at the quantities they support.

* [verify_wick_signs.py](code/verify_wick_signs.py) generates [wick_checks.json](data/wick_checks.json) for Section 1.
* [hlbl_pi0_kernel.py](code/hlbl_pi0_kernel.py) generates [hlbl_analysis_summary.json](data/hlbl_analysis_summary.json) for Sections 2–4 and the arithmetic in Section 6.1. It also reads the Mainz ancillary [TFF table](data/mainz2019_TFF.dat) as a separate integral check.
* [verify_pheno_and_systematics.py](code/verify_pheno_and_systematics.py) generates [pheno_and_systematics.json](data/pheno_and_systematics.json) for the low-virtuality fits, slice sums, Section 5 and the WP25 illustration.
* [validate_revision.py](code/validate_revision.py) checks the three records. It independently recomputes the mixed average, all BMW continuum sensitivity refits and the Mainz mass fit, the 24ID/24D, ETMC $\tau=0$ and C24P29 ratios, the vector-mixing on-shell ratio, the WP25 illustration, and the 135 MeV predictions with their errors across all three columns (continuum, 32Dfine, 24D) of Table 1 of arXiv:2608.31024 (together with the linear-$a^2$ and SM Eq. (S1) consistency checks). It also compares the stored charged and neutral components, checks the integral expansions, resums the radial samples and verifies package metadata.
* [extract_pdf_data.py](code/extract_pdf_data.py) documents the optional extraction of vector graphics from the arXiv sources. The supplied CSV files suffice to reproduce the analyses without network access.
