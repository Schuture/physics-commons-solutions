# PC-013896 · Strong sphaleron rate above 0.6 GeV in a classical SU(3) model

**Partial result.** With fixed three-flavor running, the model gives $\Gamma_s/T^4=0.00893$, $0.00416$ and $0.00284$ at 1, 2 and 3 GeV. At 1 GeV the scale variation gives $[0.00416,0.02366]$ and the separate plateau systematic gives $[0.00739,0.01430]$. The preliminary 4D fit of Barroso, Moore and Weber is higher by factors of 2.78, 2.63 and 2.58 at these three temperatures. The physical continuum rate and the temperature at which it follows weak coupling remain unsettled.

## 1. Observable and scope

At $\theta=0$ and zero chemical potentials write $q=g^2 F^a_{\mu\nu}\widetilde F^{a\mu\nu}/(32\pi^2)$ and $Q(t)=\int_0^t dt'\int_V d^3x\,q(t',\mathbf x)$. The target is

$$
R_{\rm QCD}(T)=\frac{\Gamma_s(T)}{T^4}
=\lim_{t\to\infty}\lim_{V\to\infty}
  \frac{\operatorname{Var}Q(t)}{Vt\,T^4}
=\frac{G^>_{qq}(0,\mathbf 0)}{T^4}
$$

for two degenerate quarks at the physical average light mass and a physical strange quark. The estimate $R$ models gluonic topology change. Quarks enter the running coupling and the electric screening used in the conductivity. We neglect the light masses in the hard thermal inputs and use a running strange mass. There are no dynamical fermion fields in the classical evolution. In particular the model does not resolve the long-time feedback of axial charge on topology. [Moore and Tassler, Sec. II A](https://arxiv.org/pdf/1011.1167) discuss the time-scale assumption behind identifying a microscopic transition rate with a diffusion coefficient. That identification for the strict physical zero-frequency limit is an additional uncertainty here.

Three earlier results have different roles.

* C. Bonanno, F. D'Angelo, M. D'Elia, L. Maio and M. Naviglio, [*Sphaleron Rate of $N_f=2+1$ QCD*, Phys. Rev. Lett. 132, 051903 (2024)](https://arxiv.org/abs/2308.01287v3), Table II, give five physical-point 4D determinations at 0.230–0.570 GeV. They use a spectral reconstruction from Euclidean correlators with continuum and zero-smoothing extrapolations. Their fitted curves above 0.570 GeV are extrapolations.
* **Preliminary 4D evidence extends above 0.570 GeV.** M. Barroso, G. D. Moore and J. H. Weber, [*Sphaleron Rate from Lattice Gauge Theory*, Lattice 2023 poster](https://indico.fnal.gov/event/57249/contributions/270661/attachments/169511/227503/PosterLattice2023.pdf), report near-physical $2+1$ results over 0.2–3 GeV. Section 4 evaluates their fit.
* [Guin and Sharma, arXiv:2604.07256](https://arxiv.org/abs/2604.07256) already map rates for thermal ultrasoft gauge fields over a wide temperature range. Here the limited contribution is a finite-spacing interpolation, a mapping with **fixed** three-flavor inputs, and a comparison with the 4D results. We withdraw the earlier inference of a unique coupling prescription from axis ticks.

## 2. Finite-spacing data and the plateau

### 2.1 What enters the fit

Let $A=aN_cg^2T$, $s=\tilde\sigma=\sigma_c/(N_cg^2T)$ and $N_c=3$. The `su3_bodeker_sphaleron.cpp` mode `bodeker` keeps the electric-field inertia and adds damping and **unprojected** Gaussian noise. This extends the overdamped Bödeker description phenomenologically. The code alternates half thermostat and link-drift steps, a magnetic kick, then the reversed half steps. It estimates changes in Chern–Simons number from cooled links using a geodesic interpolation and an improved clover magnetic field. The built-in winding-one test gives 0.9634, 0.9845, 0.9919 for $N_s=12,16,20$ (`inputs/selftest.txt`). This tests the operator on smooth fields. It does not calibrate fluctuations on rough thermal configurations.

The posted run archive provides 237 lag measurements for 33 simulations (`inputs/lattice_lags.json`). We take the 23 `bodeker` rows with $A\le 2$, $N_s A\ge16$ and identifiers not beginning with `conv_`, including the three pilots. For each run the primary estimator uses the recorded lag nearest $\min(16,\max(4,0.45t_{\rm meas}))$ in lattice units. In the normalization of the code, writing $d=\Delta t/a$,

$$
F_{\rm bare}=\frac{(4\pi)^4\langle(\Delta N_{\rm CS})^2\rangle}
 {N_s^3 d\,(ag^2T)^4},\qquad
F=(1-0.10232 A)^4 F_{\rm bare}.
$$

We retain the submitted rescaling based on [Moore and Tassler, Eq. (4.1)](https://arxiv.org/pdf/1011.1167). This is a convention motivated by a thermodynamic spacing correction. Applying its fourth power to the inertial rate at the bare $s$ does not remove all real-time cutoff effects. For example, the factor at $A=1.5$ is 0.514. All quoted spacings and matched volumes below use the bare $A$.

**All four fitted runs below $s=0.29$ have the same spacing $A=1.5$.** The 0.10 point is a pilot. Here and below the quoted fit errors use the reported diagonal weights.

<!-- low -->

| $\tilde\sigma$ | $aN_cg^2T$ | $N_s$ | Windows | Lag in units of $a$ | Rescaled $F$ | Slope estimate |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.04 | 1.5 | 12 | 24 | 8 | 5.94 ± 0.92 | 4.59 ± 1.12 |
| 0.08 | 1.5 | 12 | 24 | 8 | 7.20 ± 1.70 | 6.19 ± 2.19 |
| 0.10 | 1.5 | 12 | 8 | 8 | 10.36 ± 3.72 | 7.20 ± 4.77 |
| 0.15 | 1.5 | 12 | 24 | 8 | 6.89 ± 1.34 | 6.32 ± 2.05 |

<!-- /low -->

The next fitted conductivity is 0.30. At that value, the $N_s A=18$ non-pilot runs give $F=7.39\pm1.05$, $6.64\pm1.00$ and $8.52\pm1.41$ for $A=1,1.5,2$. The volume and step checks in [Fig. 4](figures/fig4_convergence_checks.png) also refer to 0.30. These consistency checks leave the small-$s$ cutoff dependence unresolved. The central $2+1$ mapping requires **$s=0.0763$ to $0.2003$ over 0.5–100 GeV**, including values between 0.15 and 0.30 without a fitted point there. [Fig. 3](figures/fig3_universal_bodeker_curve.png) shows the sampling.

### 2.2 Fit and systematic prescription

For the 23 individual rescaled measurements of $F=\Gamma_s/(\alpha_s^4 T^4)$ we minimize $\sum_i [(F_i-F(s_i;G))/\delta F_i]^2$ with the interpolation

$$
 F(s;G)=\left[G^{-2}+(s/\kappa)^2\right]^{-1/2},\qquad
 \kappa=132/27=4.889 .
$$

The fit gives $G_0=7.05\pm0.42$ with $\chi^2/{\rm dof}=27.47/22$. Omitting the pilots gives $6.88\pm0.42$. Using only the four low-$s$ rows gives $6.57\pm0.69$. Allowing $\kappa$ to float gives $5.59\pm0.29$ with $G_0=6.71\pm0.40$. Thus even the turnover shape and normalization merit caution. These are conditional least-squares errors. The lag summaries do not establish independence of all windows or provide their full covariance.

We estimate the **plateau systematic** by varying the common normalization $G$ at fixed $\kappa$. First consider two alternatives to the nominal fit.

* **Lag estimator.** A weighted straight-line fit of the mean squared displacement to $c_0+Dd$ per run allows a lag-independent offset. It uses $4\le d\le0.75t_{\rm meas}$, falling back to $d\ge2$ if fewer than two lags qualify. Refitting the 23 slopes gives $G_{\rm slope}=6.17\pm0.46$ ($34.16/22$). The lags overlap, so this is an estimator check with approximate weights.
* **Hamiltonian comparison.** [Moore and Tassler, Table III and Sec. V](https://arxiv.org/pdf/1011.1167) give Hamiltonian values $7.81(20),8.51(16),9.18(23),10.41(22),11.45(26)$ for $A=0.60,0.75,1.00,1.20,1.50$. We use the rows up to the nominal spacing of the four low-$s$ points. Even the finest value is above $G_0$. The $A=1.50$ entry gives the upper endpoint 11.45. We also tabulate the 7.81 variation. Table III relates different spacings to different effective couplings via Eq. (5.2). These values serve as a proxy for the uncertainty in the small-$s$ normalization. They are outside the fit.

The Hamiltonian comparison changes the dynamics as well as the cutoff. Let $\mathcal E=ga^2 E$ denote the lattice electric field. In the archived `hamiltonian` run at $A=1$ the code projects Gauss's law before measurement, giving $\langle \mathcal E^2\rangle/(ag^2T)=0.668$ per component and $F=8.40\pm1.33$. The four low-$s$ Langevin runs have $\langle \mathcal E^2\rangle/(ag^2T)=0.994$–$0.999$. Turning the damping down in an unprojected ensemble need not reproduce a Gauss-constrained ensemble.

The slope and Hamiltonian scenarios alone span $G=6.17$–$11.45$. We also check whether this range captures the central estimates at other spacings before propagating the systematic to the rates.

### 2.3 Separate spacing check at $\tilde\sigma=0.10$

We added small runs at three spacings, keeping them **outside the 23-run fit**. All have bare $N_s A=18$. Each independently seeded chain starts from cold links, thermalizes for six damping times and supplies two measurement windows. The evolution step, snapshot interval and window length in units of $(N_cg^2T)^{-1}$ are 0.075, 1.5 and 24. The Wilson cooling depth is $1.6875/A^2$ in lattice units. This gives 0.75 at $A=1.5$, compared with 1.5 in the original pilot. The dimensionless combination $\tau_{\rm cool}(N_cg^2T)^2$ is held fixed using the bare lattice spacings.

In this table the argument is the **time lag** $\ell=\Delta t\,N_cg^2T$, with primary lag 12 (eight snapshot intervals). This matches $d=8$ at $A=1.5$ in Section 2.1. We first average squared increments over all starting times inside each window, then average the two windows in a chain. The errors are standard errors across independent chains. “Omit one” gives the range of means obtained by omitting one chain at a time. The last column translates each primary central value $F_A(12)$ into an equivalent normalization using the inverse of the interpolation,

$$
 G_A=\left[F_A(12)^{-2}-(0.10/\kappa)^2\right]^{-1/2}.
$$

<!-- spacing -->

| $A$ | $N_s$ | Chains | $F_{\rm bare}(12)$ | $F(6)$ | $F(12)$ | $F(18)$ | Omit one, $F(12)$ | $G_A$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1.2 | 15 | 12 | 9.75 ± 1.71 | 6.40 ± 1.03 | 5.77 ± 1.01 | 7.37 ± 1.55 | [5.06, 6.16] | 5.81 |
| 1.5 | 12 | 12 | 14.07 ± 4.07 | 6.50 ± 1.26 | 7.22 ± 2.09 | 8.40 ± 3.22 | [5.61, 7.78] | 7.30 |
| 2.0 | 9 | 12 | 19.71 ± 3.14 | 7.43 ± 1.12 | 7.89 ± 1.26 | 7.41 ± 1.51 | [7.13, 8.48] | 7.99 |

<!-- /spacing -->

For a paired check at $A=1.5$, we repeated the same 12 seeds with the original pilot's cooling depth of 1.5. At $\ell=12$ this gives $F=6.67\pm1.88$, a change of $-0.56\pm0.31$ relative to depth 0.75. The error on the change uses within-chain differences (`paired_cooling.csv`). The repeated histories are a measurement check and contribute no additional independent samples.

At this conductivity the original fit gives $F=6.98$. The slope and Hamiltonian scenarios alone give $[6.12,11.15]$. The $A=1.2$ mean falls 0.35 below that range, less than its standard error. The coarsest minus finest difference is $2.12\pm1.61$, combining the independent sampling errors in quadrature. The bare values differ more strongly. These comparisons give little leverage for a spacing extrapolation. We widen the systematic to include the three new central estimates. [Fig. 5](figures/fig5_spacing_check.png) shows the individual chain means and all six lags against the slope-to-Hamiltonian range. Points are offset horizontally for visibility.

We take $G_-$ and $G_+$ to be the minimum and maximum of $G_0$, $G_{\rm slope}$, the Table III comparison values in Section 2.2 and the three $G_A$. This gives

$$
 [G_-,G_+]=[5.81,11.45],\qquad
 G_0=7.05\pm0.42\ {\rm(fit)}\,{}^{+4.40}_{-1.24}\ {\rm(plateau)} .
$$

This is a sensitivity range based on central values. We retain the sampling errors in the table separately. Changing $G$ moves all temperatures together. The short histories, correlated lag columns, bare matching and common assumption about the shape of $F$ limit the interpretation. We infer neither a continuum intercept nor a confidence interval from these runs.

## 3. Temperature dependence and comparison with weak coupling

### 3.1 Thermal inputs

We use [four-loop running](https://arxiv.org/abs/hep-ph/9701390) in $\overline{\rm MS}$ with three active flavors at **every** temperature, $\Lambda_{\overline{\rm MS}}^{(3)}=0.338$ GeV as used by [Bonanno et al.](https://arxiv.org/pdf/2308.01287), and $g^2=4\pi\alpha_s(\mu)$. The numerical prescription in `running_and_matching.py` uses the four-loop asymptotic expansion at $\max(\mu,10^6\Lambda)$ followed by integration of the truncated beta function. The strange mass runs from $m_s(2\,{\rm GeV})=0.0934$ GeV with the [three-loop mass anomalous dimension](https://arxiv.org/abs/hep-ph/9703284). We use the leading thermal mass with a Fermi integral for the strange contribution, following the one-loop term of [Laine, Schicho and Schröder](https://arxiv.org/abs/1911.09123),

$$
 \frac{m_D^2}{T^2}=g^2\left[1+\frac{2+h_F(m_s(\mu)/T)}{6}\right],\qquad
 h_F(x)=\frac{6}{\pi^2}\int_0^\infty dy\,y^2
 \frac{e^{-\sqrt{y^2+x^2}}}{(1+e^{-\sqrt{y^2+x^2}})^2}.
$$

Here $h_F(0)=1$. The mass routine uses the massless approximation once $m_s(2\,{\rm GeV})/\mu<10^{-4}$. The color conductivity uses the self-consistent prescription of [Moore and Tassler, Eqs. (1.3)–(1.5)](https://arxiv.org/pdf/1011.1167), with the next-to-leading logarithmic constant from [Arnold and Yaffe](https://arxiv.org/abs/hep-ph/9912306),

$$
 \gamma=3\alpha_s T\left[\ln(m_D/\gamma)+3.0410\right],\qquad
 \sigma_c=\frac{m_D^2}{3\gamma},\qquad
 s=\frac{m_D^2}{9g^2T\gamma}.
$$

Using these formulas at GeV temperatures is an extrapolation. For example $g(2\pi T)=1.54$ at $T=1$ GeV. A positive solution alone is no test of perturbative accuracy. In fact, with $b=3\alpha_s T$ and constant $C$, the equation has $\gamma=b W_0(e^C m_D/b)$, where $W_0$ is the principal Lambert function. This also holds at leading log ($C=0$). The earlier root-loss criterion $m_D/b=e$ only corresponds to a logarithm of one at leading log.

### 3.2 Rates and separate variations

Define $R(T;\mu,G)=\alpha_s^4(\mu)F(s(T,\mu);G)$ and $R_c=R(T;2\pi T,G_0)$. The unit in the third column multiplies the central rate and **all three intervals** in its row. The last column is a dimensionless ratio.

<!-- rates -->

| $T$ (GeV) | $\tilde\sigma$ | Unit | Central | Fit only | Scale only | Plateau only | $R/R_{\rm MT}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.5 | 0.0763 | $10^{-3}$ | 23.66 | [22.27, 25.05] | [8.934, 93.61] | [19.55, 38.05] | 0.109 |
| 0.57 | 0.0799 | $10^{-3}$ | 19.25 | [18.12, 20.38] | [7.634, 68.74] | [15.91, 30.93] | 0.114 |
| 0.6 | 0.0812 | $10^{-3}$ | 17.81 | [16.77, 18.86] | [7.192, 61.38] | [14.72, 28.62] | 0.116 |
| 1 | 0.0945 | $10^{-3}$ | 8.934 | [8.411, 9.456] | [4.164, 23.66] | [7.389, 14.3] | 0.135 |
| 2 | 0.1117 | $10^{-3}$ | 4.164 | [3.922, 4.406] | [2.215, 8.934] | [3.448, 6.627] | 0.159 |
| 3 | 0.1214 | $10^{-3}$ | 2.842 | [2.677, 3.006] | [1.6, 5.607] | [2.355, 4.507] | 0.172 |
| 5 | 0.1334 | $10^{-3}$ | 1.846 | [1.74, 1.952] | [1.102, 3.358] | [1.531, 2.914] | 0.189 |
| 10 | 0.1494 | $10^{-3}$ | 1.102 | [1.039, 1.164] | [0.6992, 1.846] | [0.915, 1.728] | 0.211 |
| 100 | 0.2003 | $10^{-6}$ | 288 | [272, 303.7] | [207.4, 411.9] | [240.4, 440.7] | 0.278 |
| $10^{5}$ | 0.3425 | $10^{-6}$ | 24.12 | [22.95, 25.26] | [20.07, 29.23] | [20.55, 34.08] | 0.443 |
| $10^{10}$ | 0.5632 | $10^{-6}$ | 2.263 | [2.179, 2.342] | [2.027, 2.533] | [1.998, 2.861] | 0.630 |
| $10^{12}$ | 0.6483 | $10^{-6}$ | 1.138 | [1.101, 1.173] | [1.035, 1.255] | [1.018, 1.392] | 0.683 |

<!-- /rates -->

* **Fit only** uses $G_0\pm\delta G_{\rm fit}$ at $2\pi T$.
* **Scale only** uses $4\pi T$ (lower) and $\pi T$ (upper), rerunning the thermal inputs at fixed $G_0$.
* **Plateau only** uses $G_-$ and $G_+$ at $2\pi T$. For example at 1 GeV, $G_{\rm slope}$ and the Hamiltonian choices $G=7.81$ and $11.45$ give 0.00783, 0.00988 and 0.01430, respectively. Including the spacing check, the plateau variation is about $-17\%$ to $+60\%$.

We propagate these inputs through $F$ without approximating the change by a fixed percentage. Its logarithmic sensitivity to $G$ is $[1+(sG/\kappa)^2]^{-1}$. The **joint** range in `rates_2p1.csv` is $[R(T;4\pi T,G_-),R(T;\pi T,G_+)]$. It varies the scale and plateau together and leaves the nominal fit error separate. The ranges are diagnostics. They omit other uncertainties, including the prescription for real-time matching, higher orders and the uncertainty in the imposed coefficient.

### 3.3 Same-theory weak-coupling test

For the **same** $g$, $m_D$ and $\gamma$ the overdamped Moore–Tassler estimate is

$$
 R_{\rm MT}=132\,\frac{g^2T^2}{m_D^2}
     [\ln(m_D/\gamma)+3.0410]\,\alpha_s^5
   =\alpha_s^4\frac{\kappa}{s},\qquad
 \frac{R_c}{R_{\rm MT}}=\frac{s}{\sqrt{s^2+(\kappa/G_0)^2}} .
$$

The published coefficient is $132\pm4$ and we fix its central value. In the high-temperature limit $m_D^2/(g^2T^2)\to 3/2$ at fixed flavor content. Then $m_D/(3\alpha_s T)$ grows as $1/g$ and the Lambert function in Section 3.1 grows to leading order as $\ln(1/g)$. Thus the imposed asymptote scales as $\alpha_s^5\ln(1/g)$, whereas on the plateau the leading variation is $\alpha_s^4$.

In the model $s$ grows with temperature and the ratio rises from 0.135 at 1 GeV to 0.211 at 10 GeV and 0.683 at $10^{12}$ GeV. Even that last point has $s=0.648$, below $\kappa/G_0=0.693$. The limiting ratio of one is built into the interpolation. [Fig. 2](figures/fig2_nf_correction_and_mD.png) shows the thermal inputs and the weak-coupling comparison.

We can also check the large-$s$ behavior directly in the classical lag data. At the largest simulated $s=5$ the overdamped expression gives $F_{\rm MT}=0.978$. The single $A=1.5$ run there gives $1.199\pm0.118$ at the selected lag $d=16$ and $1.077\pm0.182$ at $d=32$. Fitting all 23 slope estimates with $\kappa$ free yields $4.87\pm0.27$, compared with $5.59\pm0.29$ from the selected lags. This estimator sensitivity limits the test even in the classical theory. Neither this large-$s$ point nor the imposed limit establishes the physical onset temperature.

## 4. Comparison with 4D results

### 4.1 Preliminary Lattice 2023 fit

[Barroso, Moore and Weber, Eq. (7) and Fig. 4](https://indico.fnal.gov/event/57249/contributions/270661/attachments/169511/227503/PosterLattice2023.pdf) use 4D Euclidean HISQ ensembles with $N_\tau=8,10,12,16$, physical strange mass and $m_l/m_s=1/20$. They use the topological charge in half the Euclidean time extent and flow the two bounding slices to identify crossings of a saddle point. This construction assumes negligible instanton contamination. They flag difficulties correcting large flow depths on some low-temperature coarse lattices. The poster labels the result preliminary. The fit for $0.2$–$3$ GeV has the form

$$
 \frac{\Gamma_s}{T^4}
 =\left[14.6(6)+\frac{23.7\pm 2.5}{N_\tau^2}\right]\alpha_s^4(1.6\pi T),
 \qquad P(T)=14.6\,\alpha_s^4(1.6\pi T)\quad (N_\tau\to\infty).
$$

The poster describes a gradient-flow determination of the coupling and five-loop evolution near Eqs. (4)–(5). For a common running convention we evaluate $P$ with the same fixed-three-flavor **four-loop** running used in Section 3, retaining the **poster scale** $1.6\pi T$. This compares the continuum fit formula without reconstructing the original lattice coupling. The displayed error is only $0.6\,\alpha_s^4(1.6\pi T)$, correlated across temperatures. The numbers are evaluations of one fit, with no refit of our model to 4D data.

<!-- poster -->

| $T$ (GeV) | $\alpha_s(1.6\pi T)$ | $10^3 P$ (coeff. error) | $10^3 R_c$ | $10^3 R_{\rm scale,hi}$ | $P/R_c$ | $P/R_{\rm scale,hi}$ | $10^3 R_{\rm joint,hi}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.57 | 0.25042 | 57.416 ± 2.360 | 19.249 | 68.736 | 2.983 | 0.835 | 110.946 |
| 0.6 | 0.24511 | 52.695 ± 2.166 | 17.814 | 61.383 | 2.958 | 0.858 | 99.049 |
| 1 | 0.20302 | 24.801 ± 1.019 | 8.934 | 23.660 | 2.776 | 1.048 | 38.054 |
| 1.5 | 0.17916 | 15.044 ± 0.618 | 5.607 | 12.958 | 2.683 | 1.161 | 20.781 |
| 2 | 0.16555 | 10.965 ± 0.451 | 4.164 | 8.934 | 2.633 | 1.227 | 14.298 |
| 2.5 | 0.15640 | 8.735 ± 0.359 | 3.358 | 6.863 | 2.601 | 1.273 | 10.964 |
| 3 | 0.14967 | 7.327 ± 0.301 | 2.842 | 5.607 | 2.578 | 1.307 | 8.945 |

<!-- /poster -->

At 1, 2 and 3 GeV the poster central values exceed the upper **scale-only** edge by 4.8%, 22.7% and 30.7%. The first excess is comparable to the 4.1% coefficient uncertainty. Changing the plateau alone at central scale also leaves the poster higher. Varying scale and plateau together covers all three central poster values. This comparison shows sensitivity to the assumed normalization and scale. It gives no statistical significance for a discrepancy. We restrict the fit to its stated range in `poster_comparison.csv` and Fig. 1.

![Figure 1. Three-flavor rates, lattice results and extrapolations. The right panel compares the preliminary fit with the upper scale edge, with and without the plateau variation.](figures/fig1_rate_matching.png)

### 4.2 Measurements and extrapolations of Bonanno et al.

At the upper physical-mass measurement of [Bonanno et al., Table II](https://arxiv.org/pdf/2308.01287), $T=0.570$ GeV, the reported $0.045\pm0.012$ is 2.34 times $R_c$. The five central data/model ratios at 0.230–0.570 GeV range from 2.13 to 2.79. At the low end perturbation theory is particularly uncertain. For context the pure-glue numbers of [Barroso Mancha and Moore, Table 2 and Sec. 7](https://arxiv.org/pdf/2210.05507) were obtained at $N_\tau=10$ and are separate from the physical-flavor comparison.

The [logarithmic](https://arxiv.org/src/2308.01287v3/anc/sphaleron_rate_2p1QCD_vs_T_ans_log.dat) and [power-law](https://arxiv.org/src/2308.01287v3/anc/sphaleron_rate_2p1QCD_vs_T_ans_pow.dat) curves are evaluated at 0.570 GeV and at 0.600–10.000 GeV in steps of 0.050 GeV. All 190 logarithmic central values lie within the scale-only range, with ratios to $R_c$ of 2.26 at 0.57 GeV and 1.13 at 10 GeV. The power-law central values at 5 and 10 GeV are $3.53\times10^{-4}$ and $7.74\times10^{-5}$, or 0.320 and 0.111 times the lower scale edges. Relative to the lower **joint** edges they are 0.386 and 0.133.

For comparison with the original submission, $\ln(R_{\rm lo}/v)/(\delta v/v)$ for power-law value $v$ and tabulated error $\delta v$ gives 3.73 and 6.94 with the scale-only edge, or 3.12 and 6.36 with the joint edge. These are descriptive distances in units of the extrapolation's fractional error. The extrapolated values are correlated, the model ranges have no assigned probabilities and the fit-form uncertainty is unaccounted for. We withdraw the statistical exclusion claim.

## 5. What remains open

There is preliminary 4D information through 3 GeV. A controlled continuum temperature dependence for the physical-mass Wightman limit, the explanation of the normalization gap, and the approach to the same theory's weak-coupling regime are still needed. The data here constrain a classical interpolation. They do not separate lattice-induced damping, Gauss-law treatment, finite-lag bias and hard quantum dynamics. In particular [Moore and Tassler, Sec. V](https://arxiv.org/pdf/1011.1167) show how the classical Hamiltonian screening dynamics can depend on the regulator. The extension to high temperatures is conditional throughout.

## 6. Reproduction

Run from this folder with Python 3.10 or newer, NumPy, SciPy and Matplotlib.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 running_and_matching.py
python3 analyze_spacing.py
python3 match_and_analyze.py
python3 paper_tables.py
python3 verify_analysis.py
python3 make_figures.py
```

The scripts use the packaged [inputs](inputs/README.md). `paper_tables.py` checks the embedded numerical tables against the generated outputs. `matching_summary.json` gives the fit selections, variants, comparison points and auxiliary pure-gauge and variable-flavor results. The columns `G0_slope`, `G0_7p81` and `G0_11p45` in `rates_2p1.csv` give the central-scale rates for each reference choice. The fixed 2+1-flavor calculation uses only `Nf2p1`. The `SM` scenario changes flavor content with scale and is not used to extrapolate the theory in the question. `pert_tables.csv` and `pert_summary.json` record the perturbative inputs. `extrapolation_check.csv` records the grid comparison. For the 33 historical runs the analysis starts from the reported lag summaries. The original trajectories are outside that archive.

`verify_analysis.py` checks the fitted $G_0$ via the one-dimensional normal equation and the lag-slope errors via a QR decomposition. It checks all 237 lag conversions against the rounded displacements, inverts the integrated four-loop running equation, evolves $m_s$ by quadrature, integrates the Fermi term by parts and solves for $\gamma$ with $W_0$. Relative changes from using this independent implementation are below 0.05% for the rates and intervals in Section 3.2 and on the 192-temperature comparison grid, and below 0.07% for the 61 poster evaluations. This numerical check keeps the same model and input scales.

For the new spacing check, `analyze_spacing.py` reads the archived trajectories and verifies every lag against the C++ output. A separate calculation in `verify_analysis.py` checks the standard errors by a chain jackknife and verifies the paired differences. See `spacing_check.csv` for all lags and `spacing_chains.json` for per-chain data. To repeat the self-test and optionally regenerate these simulations in a separate directory, use

```sh
g++ -O3 -ffp-contract=off -std=c++17 -fopenmp su3_bodeker_sphaleron.cpp -o sph
OMP_NUM_THREADS=1 ./sph --selftest
python3 run_spacing.py ./sph fresh_histories
python3 analyze_spacing.py --inputs fresh_histories --output fresh_results
```

The simulation driver includes the paired cooling check. It runs serially with one OpenMP thread and skips finished history/log pairs. The packaged runs used GCC 11.4.0 and libstdc++. Different compilers or random-number library implementations can change trajectories. Regeneration is optional for checking the archived estimates.
