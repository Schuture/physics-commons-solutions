# PC-011337 · How much of the far-forward NEC contrast survives fragmentation?

**Partial result.** In a running-coupling Balitsky–Kovchegov (rcBK) plus Pythia 8.319 model, showering and fragmentation with the hard pair connected to the remnant substantially reduce the low-angle nuclear contrast at two benchmarks. At $89$ GeV the inclusive normalized Au/p ratio in the lowest band rises from $0.7292\pm0.0108$ for the hard pair to $0.9673\pm0.0032$ in the final state. Halving the nuclear initial-condition factor still changes the final ratio by $+0.01741\pm0.00276$. These are Monte Carlo (MC) errors within the model. The location of a hadron-level plateau and the precision attainable on $Q_s$ remain open.

## 1. Observable and scope

In the Breit frame the positive $z$ axis points along the target. The energy correlator is

$$
 H_T(\theta)=\theta^2\sum_i \int d\sigma_T\,
 \frac{E_i}{E_T}\,\delta(\theta^2-\theta_i^2),\qquad T=p,\mathrm{Au}.
$$

We compare **shapes** at fixed $x_B,Q^2$. Overall factors such as the target area, the event rate and the choice of beam energy per nucleon versus per nucleus cancel in each normalization. There are two distinct questions.

* For a parton curve, how stable is the angle where $H_T$ reaches half its value at a specified reference angle? Section 2 tests the small-angle calculation of [Liu, Liu, Pan, Yuan and Zhu](https://arxiv.org/pdf/2301.01788), including its sensitivity to the upper transverse momentum limit.
* For a generated event sample, how does the Au/p ratio of normalized band heights change between the hard pair and the final state, and when the nuclear input changes? Sections 3–4 test this in one fragmentation model. A ratio below one in a single band does not locate a transition.

[Ke, Liu, Shi, Wang and Zhou](https://arxiv.org/pdf/2609.04964) already found strong dilution with exclusive eHIJING events. Our added test is the response of this binned observable in a simpler model at several kinematics, with the same colour channel at both nuclear settings. The $89$ GeV benchmark samples one point inside their Fig. 3 window. Their calculation includes nonlinear initial-state showering. Our generator, normalization and final-particle selection differ from theirs.

Energies are per electron–nucleon collision. The [EIC beam tables](https://indico.bnl.gov/event/11538/contributions/48986/attachments/34920/56826/2021.06.03.ecce_computing_status%20%281%29.pdf#page=13) give about $89$ GeV for $18\times110$ GeV $e+\mathrm{Au}$ and $141$ GeV for $18\times275$ GeV $e+p$. We retain the posted `EIC_140` label for a common-energy **hypothetical** Au/p comparison. The $318$, $1300$ and $3464$ GeV labels are also kinematic benchmarks, with no assumed gold running or luminosity. Here $y=Q^2/(x_B s)$. A point with $0<y<1$ passes only this DIS kinematic test.

## 2. A finite-reference parton marker

### 2.1 Definition and numerical input

Write $H_T^{\rm LL}(\theta;L)$ for the leading-logarithmic small-angle expression with $\ell_{\min}=10^{-3}$ GeV and $\ell_t<L$. We define

$$
 H_T^{\rm LL}(h_T(a;L);L)=\tfrac12 H_T^{\rm LL}(a;L),\qquad 0<h_T<a.
$$

We solve this equation directly with a bracketed root finder. The working reference is $a=0.5$ rad, the forward interval used for the earlier angular test. We repeat the construction at $0.3$ rad and, as a wide-angle diagnostic, $1.3$ rad. **No flat region is assumed.** Even a pure $H\propto\theta^2$ would have $h=a/\sqrt{2}$, independent of any density scale.

`nec_cgc_parton.py` uses the posted Balitsky running-coupling kernel and

$$
 S(r,0)=\exp\left[-\frac{(r^2 Q_{s0}^2)^{1.119}}{4}
                 \ln\!\left(e+\frac1{r\Lambda}\right)\right],\quad
 Q_{s0}^2=0.168\,c_A A^{1/3}\ {\rm GeV}^2.
$$

Here $A=197$ for gold, $(A,c_A)=(1,1)$ for the proton, $Y=\ln(0.01/x)$, $\Lambda=0.241$ GeV, $C^2=7.2$, $n_f=3$ and $\alpha_{\rm max}=0.7$. We define the **evolved** $Q_s$ by $S(\sqrt{2}/Q_s,Y)=e^{-1/2}$. For example, at $x=10^{-3}$ the proton scale is $0.6074$ GeV and the two gold scales are $1.5998$ and $1.0858$ GeV for $c_A=1,0.5$. Halving $c_A$ changes the dipole distribution over a range of momenta and $x$.

We evolve on a log-$r$ grid with fourth-order Runge–Kutta. At $Y=4.6$ the gold $Q_s$ values for $(N_r,N_\phi,\Delta Y)=(100,16,0.08),(160,24,0.04),(220,32,0.02)$ are $1.9852,1.9757,1.9703$ GeV respectively, with interpolation in $Y$ where needed. The middle grid is used below. This is a separate discretization check from the cutoff variation.

### 2.2 Why the previous plateau moved

The step function in Eqs. (9), (12) of the [Liu et al. supplement](https://arxiv.org/pdf/2301.01788#page=9) gives $\xi>1/2$. Set $u=1-\xi$ and $k=\frac{u}{2\xi}Q\theta$. The bound $k\le Q\theta/2$ survives. It does not specify a half-plateau angle.

For clarity, the azimuthal average of the kernel in Eq. (14), including $u$, can be written

$$
 \overline K=k^2\left[-\xi+\frac{u\ell^2+2\xi k^2}{B}
                  -\frac{\xi k^4 A_k}{B^3}\right],\qquad
 A_k=k^2+u\ell^2,\quad B^2=A_k^2-4u^2k^2\ell^2.
$$

This follows by averaging $1/(A_k-2uk\ell\cos\phi)$ and its square, which give $1/B$ and $A_k/B^3$. In the normalization of the code,

$$
 H^{\rm LL}=2\pi\int_{1/2}^1\frac{d\xi}{\xi}
 \int_{\ell_{\min}}^L d\ell\,\ell F_g(x_B,\ell)\,\overline K.
$$

For fixed $\xi<1$ and $k\gg \ell$, expansion gives $\overline K\simeq u(\xi^2+u^2)\ell^2$. To check the endpoint, put $\mathbf p=\mathbf k-\boldsymbol\ell$, $D=\xi k^2+u p^2$. Before averaging,

$$
 \sqrt K=\sqrt u\,kp\left|\frac{\mathbf k}{D}-\frac{\mathbf p}{p^2}\right|
 \le \frac{\sqrt u\,k\ell}{D}[(1+\xi)p+\xi k]
 \le \ell\left[\frac{1+\xi}{2\sqrt{\xi}}+\sqrt u\right].
$$

The first inequality follows by adding and subtracting $\mathbf p/D$ and using $|p^2-k^2|\le\ell(p+k)$. The second uses $D\ge 2\sqrt{u\xi}\,kp$ and $D\ge \xi k^2$. Thus for finite $L$ the angular limit of the *mathematical kernel* can be integrated even near $\xi=1$. It is

$$
 H^{\rm LL}(\infty;L)=(\ln 2-7/12)\,2\pi\int_{\ell_{\min}}^L d\ell\,\ell^3 F_g(x_B,\ell).
$$

At $x_B=10^{-3}$ the truncated Au second moment including $2\pi$ grows from $4.798$ to $6.702$ GeV$^2$ between $L=25$ and $200$ GeV. At $Q^2=10$ GeV$^2$, $H(40;L)/H(\infty;L)$ is $0.9905$ and $0.8874$ respectively. Both the formal limiting value and how closely $40$ approaches it depend on the momentum cutoff.

### 2.3 Cutoff and reference checks

The old event-generator table ends at $30$ GeV. For this test we transform the stored $S(r,Y)$ afresh using $F_g=(2\pi)^{-1}\int r\,dr\,J_0(\ell r)S(r,Y)$ through **420 GeV**. The interpolator rejects out-of-range evaluations. Increasing $L$ adds log-momentum quadrature panels while keeping the previous nodes. We use 64 Gauss points in the variable $t$ where $u=t^2/2$, and 32 per log-momentum panel, with the azimuthal integral above.

The cutoff table covers the same 23 Au points at $c_A=1$. Each percentage is $100\max_i|h_i(a;L)/h_i(a;200)-1|$. The last column **only diagnoses the withdrawn extrapolation**. It uses $H(40)/2$ as a target for the mathematical kernel outside its domain, with no physical angle assigned to it.

| $L$ (GeV) | $a=0.3$ | $a=0.5$ | $a=1.3$ | Old diagnostic $h(40)Q/Q_s$ |
|---:|---:|---:|---:|---:|
| 25  | 0.05845% | 0.18981% | 1.55692% | 3.12–5.07 |
| 50  | 0.01454% | 0.04659% | 0.35256% | 3.51–7.62 |
| 100 | 0.00302% | 0.00965% | 0.07123% | 3.80–11.46 |
| 200 | reference | reference | reference | 3.90–16.38 |
| 400 | 0.00078% | 0.00250% | 0.01832% | 3.91–20.11 |

At $a=0.5$ the maximum change of the **height** $H(a)$ is $1.173\%$ for $25$ versus $200$ GeV and $0.0191\%$ for $400$ versus $200$ GeV. For $h(0.5;200)$, increasing the orders to $(96,64)$, inserting geometric midpoints in the transform grid and lowering $\ell_{\min}$ to $10^{-4}$ GeV separately change the roots by at most $1.4\times10^{-6}$, $4.4\times10^{-6}$ and $1.5\times10^{-12}$ in relative terms. The original two-component kernel with 32 azimuthal points agrees with the analytic average within $10^{-12}$ at eight angles for each of three Au benchmarks. These checks quantify numerical changes within the specified model.

| $a$ (rad) | Au $h(a;200)$ (rad) | $hQ/Q_s$ | Au $h$ at the nominal 140 GeV, $10^{-3},10$ point |
|---:|---:|---:|---:|
| 0.3 | 0.1765–0.2154 | 0.133–1.198 | 0.2130 |
| 0.5 | 0.2375–0.3587 | 0.222–1.612 | 0.3408 |
| 1.3 | 0.3430–0.8965 | 0.555–2.711 | 0.7110 |

At $L=200$ GeV a separate test repeats the half-height construction with the massless **finite-angle** dipole integral (supplement Eqs. (3)–(4), $2E_q<Q$, $x_F=x_B$). Here $k_z=k_t\cot\theta$, $E=k_t/\sin\theta$, $1-z=(E-k_z)/Q$ and $0<k_t<(Q/2)\sin\theta$. Across the scan $h_{\rm full}/h_{\rm LL}-1$ ranges from $-1.08\%$ to $+3.57\%$ at $a=0.5$, but from $-2.93\%$ to $+77.95\%$ at $1.3$. The latter maximum occurs at $x_B=0.003,\ Q^2=100$ GeV$^2$. This is why we use $1.3$ only for comparison. Cutoff stability alone says little about finite-angle corrections.

At the nominal central point and $L=200$ GeV, $h_p(0.5)=0.2731$ rad, compared with $0.3408$ and $0.3201$ rad for Au at $c_A=1$ and $0.5$. The log secant $\ln(h_1/h_{0.5})/\ln(Q_{s,1}/Q_{s,0.5})$ at this reference is $0.161$ there and spans $0.017$–$0.552$ across the scan. A common conversion coefficient is unsupported.

All 23 roots are below $0.5$ rad **by construction** for $a=0.5$. With $a=1.3$ three are at or below $0.5$ rad (318 GeV at $x_B=0.003$, and 1300 GeV at $0.001$ and $0.0003$, all at $Q^2=100$ GeV$^2$). All roots at these finite references lie below $\pi$ by design. The old one-point and six-point counts and the inference of a kinematic barrier are withdrawn. These finite-reference counts do not measure accessibility of a plateau. [The numerical appendix](tables.md) lists each point.

### 2.4 Independent numerical cross-check

`angle_audit.py` keeps the evolved $S(r)$ and its interpolation rule, but integrates the transform by parts using $d[rJ_1(\ell r)]/dr=\ell rJ_0(\ell r)$. It uses the derivative of the spline, ordinary radial panels, a single 144-node log-$\ell$ rule, 52 nodes linear in $\xi$ and the two Cartesian components of the original kernel at 28 azimuths. It evaluates $H(h)/H(a)$ at the saved roots. Across four points (including the largest cutoff change), three reference angles and $L=25,200,400$ GeV, the largest absolute deviation from $1/2$ is $3.93\times10^{-6}$ or less. The maximum relative change in the reference height is $1.69\times10^{-5}$. A higher-order repeat of the finite-angle integral at those points shifts its roots by at most $3.45\times10^{-6}$ in relative terms. See [the audit data](angle_audit.json).

## 3. Event model and normalized band ratios

### 3.1 What is simulated

We sample $\gamma^*g^*\to q\bar q$ using the dipole weight, with light flavours $u,d,s$ in the ratio $4:1:1$. If $z,1-z$ are the two minus-momentum fractions, the momentum fraction in the dipole table is

$$
 x_g=x_B\left(1+\frac{m_f^2+k_{1t}^2}{zQ^2}
              +\frac{m_f^2+k_{2t}^2}{(1-z)Q^2}\right).
$$

The event calculation retains the posted $30$ GeV momentum grid, $\min(z,1-z)\ge0.002$ and the sampling restriction $k_{1t}^2/[k_{1t}^2+z(1-z)Q^2+m_f^2]<0.999$. It uses a tabulated proposal distribution, importance weights and systematic resampling. The upper cut on $x_g$ is $0.01$ at the two main points. Where a looser cut is used we freeze $F_g$ at $x=0.01$ for $x_g>0.01$. These cuts, interpolation and the small-$x$ model are held fixed in the MC error calculation.

For a single gluon the pair carries colour $T^a_{ij}$, whose projection on the singlet is proportional to $\mathrm{Tr}\,T^a=0$. In the octet model the quark connects to the remnant diquark and the antiquark to the remnant quark. We use a $\mathrm{Beta}(1/2,1)$ remnant split clipped to $[0.02,0.98]$, with the transverse recoil shared by the endpoints. Pythia 8.319 applies a time-like shower and Lund fragmentation. The original switch to a separate singlet pair and singlet remnant is a counterfactual test of colour connections. **No singlet fraction, uncertainty or prior enters the response calculation.**

This is a one-remnant model for either target. Nuclear dependence enters through the dipole table. The pair exhausts the photon's minus momentum and the code assigns the leftover target plus momentum to the on-shell remnant. It neglects the photon plus component in that assignment and the remnant minus component in the hard scattering. The momentum check compares final particles with the assembled shower input for successful events in the first 200 attempts of each batch. At the two baseline benchmarks, the largest absolute energy or momentum component discrepancy divided by the input energy is below $2.2\times10^{-10}$. It tests the shower and fragmentation step, leaving the approximate incoming DIS kinematics and the nuclear breakup model untested. There is no nonlinear multi-gluon initial-state shower here.

### 3.2 Normalization and controls

For $b=[l_b,u_b)$ and $N_T$ accepted events define

$$
 B_{Tb}=\frac{l_bu_b}{u_b^2-l_b^2}\,
 \frac1{N_T}\sum_{\rm events}\sum_{i\in b}\frac{E_i}{Q/(2x_B)},
 \qquad P_{Tb}=\frac{B_{Tb}}{\sum_j B_{Tj}},
 \qquad R_b(c_A)=\frac{P_{\mathrm{Au},b}(c_A)}{P_{p,b}}.
$$

The prefactor uses the geometric centre in $\theta$ and the bin width in $\theta^2$. The three heights sum to one after normalization. This is the posted discrete convention, so the ratio depends on the other two bins too. At 89 GeV the edges in radians are $(0.20,0.35,0.60,1.00)$, elsewhere $(0.10,0.25,0.50,1.00)$. $R$ below means the first bin. Only Section 2 normalizes to a single reference angle.

* `hard_qq` uses both pre-shower partons. `hard_EQ2` keeps individual partons satisfying $2E_q<Q$. The matched comparisons below use the hard and final states of the same accepted events.
* `had_all` uses **all** Pythia final particles after fragmentation and decays, including nonhadronic decay products. `had_EQ2` keeps those with $2E_i<Q$. Neither selection simulates a detector. For the latter the exact bound in the usual first bin is $p_T\le E_i\sin\theta < (Q/2)\sin(0.25)$, about $0.39$ GeV at $Q^2=10$ GeV$^2$.
* We also retain the original **fixed-$x$ comparison** $D=(1-R_{\rm had,cut})/(1-R_{\rm det})$. $R_{\rm det}$ is computed deterministically from the finite-angle massless $2E_q<Q$ formula with $x_F=x_B$, using $2\int_b H(\theta)\,d\theta/\theta$ in the band estimator. It differs from the sampled hard ratio because it lacks the event generator's $x_g$ and sampling cuts. At the nominal central point $R_{\rm det}=0.51316,0.51311,0.51311$ at $L=25,200,400$ GeV. We use $200$ GeV. The MC error on $D$ holds this reference fixed. $D$ is a contrast ratio and can have either sign.
* The fraction $f_{\ge}$ of Au low-bin `had_EQ2` energy in events with **at least one** hard quark satisfying $2E_q\ge Q$ labels the whole event. It includes remnant fragments. It does not identify the ancestor of an individual particle or give an additive background subtraction.

### 3.3 Statistical design

`octet_replicas.py` rebuilds a pool of 300,000 weighted configurations for **each** independent batch and target. Within a batch the three samples $p,\mathrm{Au}(1),\mathrm{Au}(0.5)$ have separate pool, event and shower random streams. The two ratios then share the **same** proton sample. We exclude events with failed hadronization from both matched profiles and retain counts by target. For each observable we pool energy sums before normalizing. [The appendix](tables.md) gives the sample sizes, rejections, $x_g$ clipping, band ratios and checks with disjoint samples.

`qs_identifiability.py` computes the signed change and the two finite slopes

$$
 \delta R=R(0.5)-R(1),\qquad S_c=\frac{\delta R}{-0.5},\qquad
 S_Q=\frac{\delta R}{\ln[Q_s(x_B,0.5)/Q_s(x_B,1)]}.
$$

The denominator of $S_Q$ is $-0.38753$ at $x_B=10^{-3}$. This labels the change of an **initial condition** by the evolved scale at $x_B$. It is a two-point secant along a model variation, with $x_g$ sampled in the events.

For $m$ batches we delete batch $j$ jointly from all three targets, then redo the sums, normalization, ratios, differences and slopes. The MC variance of any statistic $t$ is estimated by

$$
 \widehat V(t)=\frac{m-1}{m}\sum_{j=1}^m(t_{(-j)}-\bar t_{(-)})^2 .
$$

In particular $\widehat V(\delta R)=\widehat V(R_{0.5})+\widehat V(R_1)-2\widehat{\mathrm{Cov}}(R_{0.5},R_1)$. This includes fluctuations of the hard pool and the shared proton denominator. It estimates sampling error at fixed model and numerical settings. All new error bars below are one MC standard error. No collider counting error, model probability or detector resolution is folded into them.

## 4. What the octet simulations constrain

### 4.1 Matched hard and final states

The $89$ GeV benchmark has $x_B=0.003$, $Q^2=18$ GeV$^2$ and first bin $[0.20,0.35)$ rad. The nominal $140$ GeV point has $x_B=0.001$, $Q^2=10$ GeV$^2$ and first bin $[0.10,0.25)$ rad. The two rows per energy compare the inclusive selections and the same individual-energy criterion before and after fragmentation. The last column is computed on matched events, retaining the covariance.

| $\sqrt{s}$ (GeV) | Selection | Hard $R(1)$ | Final $R(1)$ | Final minus hard |
|---:|---|---:|---:|---:|
| 89 | inclusive | 0.7292 ± 0.0108 | 0.9673 ± 0.0032 | 0.2381 ± 0.0112 |
| 89 | $2E<Q$ | 0.5701 ± 0.0188 | 0.9591 ± 0.0037 | 0.3890 ± 0.0186 |
| 140 | inclusive | 0.8421 ± 0.0054 | 0.9665 ± 0.0009 | 0.1244 ± 0.0053 |
| 140 | $2E<Q$ | 0.4991 ± 0.0241 | 0.9664 ± 0.0014 | 0.4673 ± 0.0243 |

At 89 GeV the 12 batches of 5,000 attempts per target retained 59,977 proton, 59,995 Au(1) and 59,996 Au(0.5) events. At the nominal 140 GeV benchmark all 30 batches of 10,000 per target succeeded. The results are conditional on successful hadronization. The possible bias from failures is outside the MC error.

The cut comparison gives $D=0.0982\pm0.0090$ at 89 GeV and $0.0690\pm0.0030$ at 140 GeV against the fixed-$x$ reference. At the latter point the final low-bin energy passing the cut is $87.8\pm1.5$ times the cut hard energy for protons and $299\pm16$ times for Au(1). These ratios compare total energies in the selections. They do not separate a signal from a background. The event-class fractions $f_{\ge}$ for Au(1) are $0.6989\pm0.0027$ and $0.8899\pm0.0009$ respectively. Thus cutting on the *particle* energy still admits substantial energy in events with a hard quark above the cut.

### 4.2 Response to the nuclear input

All rows below use the baseline octet topology. The MC errors on the shifts account for the proton sample common to the two columns.

| GeV | Final selection | $R(1)$ | $R(0.5)$ | $\delta R$ | $S_c$ | $S_Q$ |
|---:|---|---:|---:|---:|---:|---:|
| 89 | inclusive | 0.96729 ± 0.00325 | 0.98470 ± 0.00312 | 0.01741 ± 0.00276 | −0.03481 ± 0.00551 | −0.04401 ± 0.00697 |
| 89 | $2E<Q$ | 0.95910 ± 0.00373 | 0.97787 ± 0.00314 | 0.01877 ± 0.00329 | −0.03754 ± 0.00657 | −0.04746 ± 0.00831 |
| 140 | inclusive | 0.96651 ± 0.00085 | 0.98352 ± 0.00100 | 0.01701 ± 0.00081 | −0.03401 ± 0.00162 | −0.04388 ± 0.00209 |
| 140 | $2E<Q$ | 0.96641 ± 0.00144 | 0.98130 ± 0.00157 | 0.01489 ± 0.00146 | −0.02979 ± 0.00291 | −0.03843 ± 0.00376 |

For example, at 140 GeV the estimated covariances of $R(1)$ and $R(0.5)$ are $5.40\times10^{-7}$ inclusive and $1.22\times10^{-6}$ with the cut. As a check we delete batches within each target independently, keeping the same proton deletion in both ratios, and sum the three target variance contributions. This gives errors of $0.00096$ and $0.00146$ on $\delta R$. Splitting the same data into five disjoint 60,000-event groups gives shifts spanning $0.01394$–$0.02032$ and $0.01085$–$0.01836$. The corresponding estimates of the error on the full-sample mean are $0.00103$ and $0.00126$. These are cross-checks on the same data.

At the nominal 140 GeV point the three inclusive Au(1)/p ratios run from $0.9665\pm0.0009$ through $1.0285\pm0.0016$ to $1.0642\pm0.0024$. For the cut they are $0.9664\pm0.0014$, $0.9955\pm0.0013$, $1.0353\pm0.0015$. Normalizing each shape ties its bins together. The inclusive Au(1) heights themselves **decrease** from $0.53521\pm0.00039$ through $0.29138\pm0.00035$ to $0.17341\pm0.00025$ in this normalization. The increasing ratio therefore has a different interpretation from a rising $H_{\rm Au}$ reaching a plateau.

![Normalized final and hard profiles at the nominal 140 GeV point](profiles.png)

**Figure 1.** The upper panels compare Au(1) hard and final heights. The lower panels give final Au/p ratios for both nuclear settings. Each distribution is normalized separately over eight logarithmic bins here. Some MC bars are smaller than the symbols. The lines connect bin estimates and carry no information on the shape within a bin.

### 4.3 Replaying the two posted comparisons

The nominal 140 GeV entry in the original facility scan and the corresponding entry in the variation study were sampled separately. In the former, both ratios used the same proton events. In the latter, the proton hard pairs were reused but the remnant and fragmentation were generated again. We replayed the original sequences, retained ten blocks of 1,000 attempts per sample and deleted corresponding blocks jointly. We verified that the individual ratio estimates and their errors reproduce the posted values. These conditional errors omit independent redraws of the importance pool. The replay also retains the original treatment of failed hadronizations for comparison. It does not contribute events to Sections 4.1–4.2.

| Original run | Selection | $\delta R$ | $S_Q$ |
|---|---|---:|---:|
| facility scan | inclusive | 0.02894 ± 0.00688 | −0.07467 ± 0.01776 |
| facility scan | $2E<Q$ | 0.02542 ± 0.00976 | −0.06560 ± 0.02519 |
| variation study | inclusive | 0.02135 ± 0.00779 | −0.05509 ± 0.02010 |
| variation study | $2E<Q$ | 0.02086 ± 0.01393 | −0.05382 ± 0.03594 |

The larger point estimates in the facility scan came with substantial sampling uncertainty. The 300,000-event estimates in Section 4.2 supersede them. The 60,000-event rerun reported in the review gave changes around $0.015$–$0.016$, within the spread of our five disjoint groups for each selection.

The 11 original octet settings applied symmetrically to both targets, including the baseline, give half-ranges of $0.01042$ inclusive and $0.01519$ with the cut. The individual conditional MC errors span $0.00299$–$0.01032$ and $0.00517$–$0.01329$ respectively. The extrema were selected from noisy estimates, some sharing events. Their half-range has no calibrated coverage. [Appendix F](tables.md#f-historical-10000-event-samples) gives the individual values.

### 4.4 Varying fragmentation within the octet model

At the nominal 140 GeV benchmark we repeat the comparison for two of the posted Lund variations with independent pools and showers for each setting. Both targets use the same parameters. In the order `StringZ:aLund`, `StringZ:bLund` (GeV$^{-2}$), `StringPT:sigma` (GeV), the settings are $(0.30,1.50,0.25)$ and $(1.00,0.60,0.50)$, labelled hard and soft. The baseline uses the Pythia 8.319 defaults $(0.68,0.98,0.335)$. All three have `TimeShower:pTmin` set to $0.5$ GeV. Run `python3 octet_replicas.py --check-settings` to query the initialized generator. We add the MC variances of the two independent ensembles when subtracting the reference. The choices probe specific changes within one generator. They carry no weights or assumed confidence level.

Each variation uses eight independent batches of 10,000 events per target and nuclear setting. In the table, $\Delta_{\rm Lund}$ means the indicated setting minus baseline. The last column compares two paired nuclear responses. The two Lund comparisons share the same baseline.

| Setting | Selection | $\Delta_{\rm Lund}R(1)$ | $\delta R$ in this setting | $\Delta_{\rm Lund}\delta R$ |
|---|---|---:|---:|---:|
| hard | inclusive | −0.0099 ± 0.0028 | 0.0209 ± 0.0019 | +0.0039 ± 0.0021 |
| hard | $2E<Q$ | −0.0103 ± 0.0048 | 0.0160 ± 0.0024 | +0.0011 ± 0.0028 |
| soft | inclusive | +0.0101 ± 0.0017 | 0.0128 ± 0.0020 | −0.0042 ± 0.0022 |
| soft | $2E<Q$ | +0.0215 ± 0.0035 | 0.0058 ± 0.0039 | −0.0091 ± 0.0042 |

For the cut, changing to the soft parameters at $c_A=1$ moves $R$ in the same direction as halving $c_A$ at the baseline parameters. The two shifts are comparable in magnitude. The response to changing $c_A$ itself is smaller in the soft run, with appreciable MC uncertainty. Thus interpretation of one band depends on the fragmentation parameters even within the octet channel. This comparison gives no estimate of how well other measurements could constrain those parameters or separate their effects using several bins.

### 4.5 Scope of the scan

[Appendices B–C](tables.md#b-octet-samples) compare the original facility kinematics using the same octet analysis. Ratios at different points can depend on $x_B$, $Q^2$, the $x_g$ cut and $y$. For a specified $x_B,Q^2$ the LL marker in Section 2 has no explicit beam-energy dependence. The event calculation also depends on $y$ through the photon polarization weights. These comparisons do not isolate a beam-energy effect.

Two auxiliary points allow $x_g<0.02$. The Au(1) fractions with $x_g>0.01$ are $(20.12\pm0.27)\%$ at $140$ GeV, $x_B=0.002,\ Q^2=25$ GeV$^2$, and $(23.26\pm0.28)\%$ at $318$ GeV, $x_B=0.003,\ Q^2=100$ GeV$^2$. Their results depend on the freezing prescription for these events. Neither main benchmark samples that region.

Across the eight baseline points from 140 to 3464 GeV, the smallest and largest cut $D$ estimates are $-0.0493\pm0.0094$ and $0.0942\pm0.0137$. The errors refer to those individual points. This replaces the old facility range with the larger octet samples and $L=200$ GeV reference. The upper endpoint is at $1300$ GeV, $x_B=10^{-4}$, $Q^2=100$ GeV$^2$. There the inclusive $\delta R=0.0037\pm0.0058$ is consistent with zero within MC errors, while the cut gives $0.0124\pm0.0038$.

At the lower endpoint ($140$ GeV, $x_B=0.0003$, $Q^2=4$ GeV$^2$) we find $\delta R=+0.0084\pm0.0021$ inclusive and $-0.0211\pm0.0078$ with the cut. Here the cut $R(1)=1.0177\pm0.0034$ is above unity. A negative $D$ labels a reversal of the sign relative to the fixed-$x$ contrast. Each of the seven auxiliary points has six independent batches of 5,000 attempts per target. Their error estimates are less precise than those for the nominal 140 GeV benchmark.

The old GBW scan, alternative cuts, native proton DIS check and charm runs are retained as historical controls in `pythia_nec_results.json`. In particular, the old low-bin energy-cut charm ratio at $1300$ GeV, $Q^2=100$ GeV$^2$, was $0.915\pm0.056$ with weak charm decays disabled. Its error is a single-sample block estimate. The study provides no corresponding precision estimate on the nuclear scale from charm.

## 5. Implications for the open question

At the two benchmarks, final particles show a smaller nuclear contrast than the matched hard pair, even with the individual-energy cut. Changing the nuclear input nevertheless shifts the final shapes by more than the estimated MC errors. Dilution of a contrast does not by itself imply poor determination of the underlying parameter.

We withdraw both sets of projected fractional $Q_s$ errors from the old facility table, including the nominal $0.14$–$0.23$ without the topology switch and $1.04$–$1.66$ with it. The former used an uncalibrated spread divided by a noisy slope. The latter also treated a disconnected singlet pair as an uncertainty in the one-gluon channel. There is no independent constraint on such a contribution in this study. The projected rejection significances are withdrawn as well. The standalone command `python3 archival_check.py` reconstructs the four withdrawn entries for comparison. It supplies no input to the revised analysis.

The simulation estimates a *bin ratio*. It depends on normalization and can move even if there is no plateau in the observed interval. The finite-reference partonic angles do not calibrate a final-state angle. The secant in Section 4.2 varies the whole dipole distribution and does not supply a local inverse relation for $Q_s$. A quantitative extraction would require a resolved angular feature or a validated shape fit, constraints on remnant and fragmentation effects, and correlated experimental and theory errors. The single-gluon model leaves nonlinear initial-state radiation, higher orders, nuclear breakup and detector response outside this test. Whether a measurable transition permits a useful $Q_s$ extraction at EIC or future collider energies remains open.

## 6. Reproduction

Run from the folder containing this file. `requirements.txt` pins the numerical libraries, plotting package and Pythia binding. Use `python3 -m pip install -r requirements.txt` in a suitable Python environment for regeneration. Reading the saved data with `python3 verify.py` requires only NumPy beyond the standard library.

| Command | Work performed |
|---|---|
| `bash run_all.sh --verify` | Check saved results, including a separate scalar reconstruction of band ratios, slopes and jackknife errors, repeat the analysis after deleting the archival singlet records in memory, and verify headline consistency across `README.md`, `result.json` and `solution.md` (plus `ISSUE.md` and `RESPONSE.md` when present). |
| `bash run_all.sh --analysis` | Rebuild `qs_identifiability_results.json`, `tables.md` and `profiles.png` from the stored samples and parton results, then check them. |
| `bash run_all.sh --from-grid` | Also recompute the transforms, scan and `angle_audit.json` starting from `rcbk_dipoles.npz`. |
| `bash run_all.sh --full` | Regenerate the BK grid, parton scan, historical controls and independent generator samples, then redo the analysis and checks. This is the longest option. |

`study_config.py` specifies the kinematics, sample sizes and seeds. `python3 octet_replicas.py EIC_140_x1e-3_Q10` regenerates just the nominal sample. The files in `replicas/` contain heights per accepted event before shape normalization, counts, pool diagnostics and the random seeds. A batch contains all three targets. The auxiliary profile fields in the JSON are left null for sparse selections (fewer than 15 particles in any target bin, or an empty leave-one-out bin). `python3 pythia_nec_study.py --central-replay` regenerates `historical_blocks.json`, stopping after the two historical comparisons. The separate `nec_cgc_parton_results.json` contains the scan, numerical checks, evolved scales and deterministic band references.
