# PC-004480 — RG flow competition on the spin-glass critical line in a field for $6<D<8$

**Result (partial).** For fixed $6<D<8$, [Moore and Bray, arXiv:1102.1675, Sec. IV, discussion after Eq. (25)](https://arxiv.org/pdf/1102.1675#page=4) estimated the low-field Bray–Roberts couplings $w_1\sim |r_0|^{(D-6)/4}$ and $w_2\sim |r_0|^{3(D-6)/4}$. These estimates place a small positive-field segment of the de Almeida–Thouless (AT or dAT) line in the perturbative Gaussian basin. The change in the shape of the AT line at $D=8$ is due to [Green, Moore and Bray (1983)](https://doi.org/10.1088/0022-3719/16/22/008) and [Fisher and Sompolinsky (1985)](https://doi.org/10.1103/PhysRevLett.54.1063). Section 4.1 recovers the estimates from the one-loop quartic flow and uses them as the low-field input to a conditional argument. Suppose the critical initial data vary continuously along the physical line through its zero-temperature endpoint. If the low-field matching applies to the lattice and that endpoint lies in the open critical basin of a distinct zero-temperature fixed point, the line must cross at least one basin boundary at positive field and temperature. The endpoint assignment and the location and number of boundaries remain open, including at $D=7$.

---

## 1. Summary of main results

We consider the short-range Edwards–Anderson Ising spin glass in a uniform field. Write $G^*$ for the Gaussian fixed point of the finite-temperature replicon theory and $Z^*$ for the candidate non-Gaussian fixed point of the $T=0$ Bethe $M$-layer expansion. The problem assumes a continuous finite-temperature dAT line and local irrelevance of temperature at $Z^*$.

**Low field.** Put $|r_0|\propto T_c(0)-T$. For $H\to0^+$ on the line at fixed $6<D<8$, the matching estimates of [Moore and Bray (2011), arXiv:1102.1675, discussion after Eq. (25)](https://arxiv.org/pdf/1102.1675#page=4) are
$$
 w_1(l^*)\sim |r_0|^{(D-6)/4},\qquad
 w_2(l^*)\sim |r_0|^{3(D-6)/4}.
$$
Powers of $|r_0|$ here suppress dimension-dependent matching amplitudes. [Green, Moore and Bray (1983)](https://doi.org/10.1088/0022-3719/16/22/008) and [Fisher and Sompolinsky (1985)](https://doi.org/10.1103/PhysRevLett.54.1063) identified the change at $D=8$ from $H_{\rm AT}^2\propto |r_0|^3$ above eight dimensions to $H_{\rm AT}^2\propto |r_0|^{D/2-1}$ for $6<D<8$. Section 4.1 spells out the fixed-$D$ matching in the one-loop equations of Moore and Read. The ratio $w_2/w_1$ tends to zero, so the matched path approaches the origin along the $w_1$-axis. Local stability then suffices to put an initial segment with $H>0$ in the Gaussian basin.

**Near zero temperature.** Local irrelevance describes trajectories already close to $Z^*$. Whether the $M=1$ lattice transition at $(0,H_c)$ flows there is an additional physical question. If it does, and the critical trajectory varies continuously into a region attracted to $Z^*$, a segment with small positive $T$ flows there as well. Section 4.3 gives the resulting boundary argument, with the assumptions needed to translate it into field intervals. It allows more than one boundary or an intervening critical regime.

**Distinguishing critical behavior.** At $G^*$ the correlation-length and anomalous-dimension exponents are $\nu_R=1/2$, $\eta_R=0$. Near eight dimensions, the one-loop $T=0$ calculation of [Angelini, Palazzi, Parisi and Rizzo](https://arxiv.org/abs/2502.21089) gives $\nu=1/2+\epsilon/16+O(\epsilon^2)$ and $\eta=-\epsilon/16+O(\epsilon^2)$ with $\epsilon=8-D$. Section 3 estimates the next terms under the leading large-length Bethe Ansatz, using quadrature and Monte Carlo integration,
$$
\begin{aligned}
\nu &= \tfrac12+\tfrac{\epsilon}{16}+(0.0150\pm0.0035)\epsilon^2+O(\epsilon^3),\\
\eta &= -\tfrac{\epsilon}{16}-(0.0415\pm0.0035)\epsilon^2+O(\epsilon^3),\\
\theta &= 2-\tfrac{\epsilon}{4}-(0.0384\pm0.0128)\epsilon^2+O(\epsilon^3).
\end{aligned}
$$
The quoted uncertainties estimate sampling error only. In particular, these series do not establish $Z^*$ at $D=7$. With the central coefficients the two-loop beta polynomial has a negative discriminant for its nonzero roots there (Section 3.3). The length-scale estimate in Section 5 and the finite-connectivity Bethe calculations in Section 6 provide context for the small-$T$ limit. Neither assigns a physical point on the $D=7$ lattice line to $Z^*$.

---

## 2. Prior work and scope

- J. E. Green, M. A. Moore and A. J. Bray, [*Upper critical dimension for the de Almeida-Thouless instability in spin glasses*](https://doi.org/10.1088/0022-3719/16/22/008), J. Phys. C **16**, L815 (1983), and D. S. Fisher and H. Sompolinsky, [*Scaling in Spin-Glasses*](https://doi.org/10.1103/PhysRevLett.54.1063), Phys. Rev. Lett. **54**, 1063 (1985), give the $D=8$ crossover in the weak-field AT-line shape. This concerns the locus of critical points. It is distinct from the stability question along that locus.
- M. A. Moore and A. J. Bray, [*Disappearance of the de Almeida-Thouless line in six dimensions*](https://arxiv.org/pdf/1102.1675), Phys. Rev. B **83**, 224408 (2011), review this crossover in Eqs. (1)–(2). Section IV, immediately after Eq. (25), estimates both initial cubic couplings of the reduced theory, including the fluctuation-generated quartic term in $w_2$. They also discuss the Gaussian basin (Fig. 1) and note that $w_2$ is negligible compared with $w_1$ as $|r|\to0$.
- M. A. Moore and N. Read, [*Multicritical point on the de Almeida-Thouless line in spin glasses in $d>6$ dimensions*](https://arxiv.org/pdf/1801.09779), Phys. Rev. Lett. **120**, 130602 (2018), Eqs. (3)–(21), give the one-loop matching to the reduced theory of [A. J. Bray and S. A. Roberts, J. Phys. C **13**, 5405 (1980)](https://doi.org/10.1088/0022-3719/13/29/019), denoted by BR below. They find low-field Gaussian behavior and a perturbative multicritical point just above six dimensions. The runaway flow beyond it does not determine a high-field universality class.
- P. Charbonneau, Y. Hu, A. Raju, J. P. Sethna and S. Yaida, [Phys. Rev. E **99**, 022132 (2019)](https://arxiv.org/abs/1808.02767), Eqs. (1)–(2), give the minimal-subtraction two-loop replicon flow used in Section 4.2. They discuss sensitivity to the choice of scheme at large couplings.
- M. C. Angelini, S. Palazzi, G. Parisi and T. Rizzo, [PNAS **122**, e2511882122 (2025)](https://arxiv.org/abs/2502.21089), develop the one-loop $T=0$ expansion about eight dimensions. Their [long-range study](https://arxiv.org/abs/2602.03488) also discusses the open question of attraction on the finite-temperature line.
- M. C. Angelini et al., [Phys. Rev. Lett. **128**, 075702 (2022)](https://arxiv.org/abs/2103.17080), discuss the distinction between the strictly zero-temperature theory and the small-temperature limit. See also M. C. Angelini, G. Parisi and F. Ricci-Tersenghi, [EPL **121**, 27001 (2018)](https://arxiv.org/abs/1708.09581), on the large-connectivity expansion.

---

## 3. Two-loop estimates from the $T=0$ Bethe $M$-layer expansion in $D=8-\epsilon$

### 3.1 One-loop normalization and pole conditions

This calculation extrapolates the leading large-length Bethe distribution of [Angelini et al., arXiv:2502.21089v2, Supplementary Information (SI), Eq. (S3)](https://arxiv.org/pdf/2502.21089#page=11) to two loops. We assume that the leading singular terms are captured by that distribution, the cubic diagrams below, and the indicated subtractions. The expansion is through relative order $1/M^2$. The pole tests check this prescription internally. They do not establish that corrections to the distribution leave the simple poles unchanged.

Set $m=\xi^{-1}$, $\epsilon=8-D$, $u=g m^{-\epsilon}$ and $u_{\rm eff}=u/(4\pi)^{D/2}$. Here $g$ is the microscopic loop parameter of order $1/M$. The $u$ in the finite-temperature matching in Section 4.1 is a different coupling. Use susceptibilities with constant tree amplitudes divided out, including the sign of $\chi_2^{\rm dis}$, so that their tree values are $m^{-2}$, $m^{-4}$ and $m^{-6}$ for $\chi_2,\chi_2^{\rm dis},\chi_3$, respectively. Then [Eqs. (28)–(33), (42) of the same work](https://arxiv.org/pdf/2502.21089#page=7) give
$$
\begin{aligned}
\chi_2m^2 &= 1+\tfrac12 u_{\rm eff}I_4+O(u^2),\\
1+\tfrac12\Pi_d &= \frac{m^4\chi_2^{\rm dis}}{(\chi_2m^2)^2}
                 =1-u_{\rm eff}I_2+O(u^2),\\
\Gamma_3 &= \chi_3/\chi_2^3=1-u_{\rm eff}I_3+O(u^2),\\
\frac{\partial t}{\partial m^2} &= 1+u_{\rm eff}\frac{8+\epsilon}{120}\Gamma(\epsilon/2)+O(u^2).
\end{aligned}
$$
Here $t$ is the reduced distance from the zero-temperature transition with tree slope set to one. The integrals are
$$
 I_1=\tfrac16\Gamma(\epsilon/2-1),\quad I_2=\tfrac1{12}\Gamma(\epsilon/2),\quad
 I_3=\tfrac18\Gamma(\epsilon/2),\quad I_4=\tfrac1{30}\Gamma(\epsilon/2).
$$
In particular, differentiating the term $-m^2u_{\rm eff}(I_4+I_1)/2$ in the mass relation gives the stated coefficient since
$-(1-\epsilon/2)(I_4+I_1)/2=(8+\epsilon)\Gamma(\epsilon/2)/120$.

Use $\bar u=u_{\rm eff}e^{-\gamma_E\epsilon/2}$ and the corresponding rescaling of the renormalized coupling. In this convention, through finite order, `mlayer_2loop_exact.py` gives
$$
 e^{\gamma_E\epsilon/2}(I_1,I_2,I_3,I_4)=
 \left(-\frac1{3\epsilon}-\frac16,\frac1{6\epsilon},\frac1{4\epsilon},\frac1{15\epsilon}\right)+O(\epsilon).
$$
The first three observables have zero one-loop finite parts. The slope has $2/(15\epsilon)+1/60+O(\epsilon)$ multiplying $\bar u$. Its finite term $f_t=1/60$ contributes $-1/450$ to the coefficient of $\lambda^2$ in the logarithmic derivative of the slope. Including this term and expanding the reciprocal for $\nu$ gives the constant $5/256$ in the second-order formula below.

In units $a=\rho=1$ and $P_{b3}(0)=1/4$, the nontrivial part of the edge measure, after taking out common decay and field factors, is
$$
 P_L^{\rm nt}(J)=-2L\delta(J)+L^2e^{-L|J|},\qquad
 \int_{\mathbb R}P_L^{\rm nt}(J)\,dJ=0.
$$
The tree normalizations used for the graph amplitudes are $C_2^{\rm tree}=1$, $D_2^{\rm tree}(L)=-L/2$ and $C_3^{\rm tree}=1$.

**Mass inversion.** Write $s_1=I_1/2$ and $s_1'=-I_4/2$ with the common exponential factor above understood, and denote the corresponding two-loop self-energy coefficients by $s_2,s_2'$. With $\tau$ the bare mass parameter, the ratio
$$
 \frac{m^2}{\tau}=\frac{1+\bar u_\tau s_1+\bar u_\tau^2 s_2}{1+\bar u_\tau s_1'+\bar u_\tau^2s_2'}
$$
is used through second order. Expand $\tau/m^2=1+c_1\bar u_m+c_2\bar u_m^2$ and substitute $\bar u_\tau=\bar u_m(1-\epsilon c_1\bar u_m/2)+O(\bar u_m^3)$. This gives
$$
 c_1=-s_1+s_1',\qquad
 c_2=s_1^2-s_1s_1'-\tfrac\epsilon2(s_1-s_1')^2-s_2+s_2'.
$$
Keeping one-loop terms through finite order and two-loop terms through simple poles gives the following counterterms.
$$
\begin{aligned}
\chi_2 m^2 &= 1 + \frac{\bar{u}_m}{30\epsilon} + \bar{u}_m^2\left(\underbrace{\frac{1}{900\epsilon^2} - \frac{1}{450\epsilon}}_{\mathrm{CT}_{\chi_2}} - s_2'\right), \\
1 + \frac{\Pi_d}{2} &= 1 - \frac{\bar{u}_m}{6\epsilon} + \bar{u}_m^2\left(\underbrace{+\frac{1}{90\epsilon}}_{\mathrm{CT}_{\Pi}} + p_2^{\mathrm{bare}}\right), \\
\Gamma_3 &= 1 - \frac{\bar{u}_m}{4\epsilon} + \bar{u}_m^2\left(\underbrace{+\frac{1}{60\epsilon}}_{\mathrm{CT}_{\Gamma_3}} + g_2^{\mathrm{bare}}\right), \\
\frac{\partial t}{\partial m^2} &= 1 + \bar{u}_m\left(\frac{2}{15\epsilon} + \frac{1}{60}\right) + \bar{u}_m^2\left(\underbrace{\frac{1}{45\epsilon^2} - \frac{11}{1800\epsilon}}_{\mathrm{CT}_t} + (1-\epsilon)(-s_2 + s_2')\right).
\end{aligned}
$$

Denote the double- and simple-pole coefficients at order $\bar u_m^2$ by $(a_2,a_1)$, $(p_2,p_1)$, $(g_2,g_1)$ and $(t_2,t_1)$ in the order displayed. Use
$$
 \lambda=\bar u_m(\chi_2m^2)^4(1+\Pi_d/2)\Gamma_3^2,\qquad
 \beta(\lambda)=-\frac{\epsilon}{2}\bar u_m\partial_{\bar u_m}\lambda .
$$
We suppress the bar on this rescaled $\lambda$. Inverting the series, the logarithmic derivatives with respect to $m^2$ at fixed $g$ of $\chi_2,\chi_2^{\rm dis},\partial t/\partial m^2$ at $\lambda_c$ are $-1+\eta/2,-2+\overline\eta/2,1/(2\nu)-1$, respectively. Finiteness of these three derivatives and the beta function imposes
$$
 a_2=-\frac{1}{120},\qquad p_2=\frac{7}{120},\qquad g_2=\frac{47}{480},\qquad t_2=-\frac{2}{75}.
$$
One way to check these numbers is to put $L=4/30-1/6-2/4=-8/15$, the pole residue in $(\lambda-\bar u_m)/\bar u_m^2$ at leading order. For a factor $1+\bar u_m R/\epsilon+\bar u_m^2 R_2/\epsilon^2+\cdots$, the logarithmic derivative in the renormalized coupling has a $\lambda^2/\epsilon$ coefficient $(R^2+LR-2R_2)/2$. Setting this to zero for $R=1/30,-1/6,-1/4,2/15$ recovers the four targets. For the vertex factor $\Gamma_3$, the condition follows from finiteness of the beta function once the other factors in $\lambda$ are finite under logarithmic differentiation.

In the beta polynomial $\beta=-\epsilon\lambda/2+(4/15)\lambda^2+b_3\lambda^3$ the cubic coefficient is invariant under the tested rescaling $\bar u_m\mapsto \bar u_m(1+\alpha\epsilon)$. For $\omega=-2\beta'(\lambda_c)$ the resulting formulas, through second order, are
$$
 b_3=-4a_1-p_1-2g_1,\qquad
 \lambda_c=\frac{15}{8}\epsilon-\frac{3375}{256}b_3\epsilon^2,\qquad
 \omega=-\epsilon-\frac{225}{32}b_3\epsilon^2 .
$$
With $\theta=2+\eta-\overline{\eta}$, the exponents at the perturbative zero are
$$
\begin{aligned}
  \eta &= -\frac{\epsilon}{16} + \left(-\frac{1125}{128}a_1 - \frac{225}{512}p_1 - \frac{225}{256}g_1\right)\epsilon^2, \\
  \overline{\eta} &= +\frac{3\epsilon}{16} + \left(-\frac{1125}{128}a_1 - \frac{2925}{512}p_1 + \frac{675}{256}g_1\right)\epsilon^2, \\
  \theta &= 2 - \frac{\epsilon}{4} + \left(\frac{675}{128}p_1 - \frac{225}{64}g_1\right)\epsilon^2, \\
  \nu &= \frac{1}{2} + \frac{\epsilon}{16} + \left(\frac{5}{256} + \frac{225}{128}a_1 + \frac{225}{512}p_1 + \frac{225}{256}g_1 + \frac{225}{128}t_1\right)\epsilon^2.
\end{aligned}
$$
Two combinations eliminate the second-order shift in $\lambda_c$ (and hence $g_1$) at this order.
$$
\overline{\eta} + 3\eta = \frac{225}{32}(-5a_1 - p_1)\epsilon^2, \qquad \nu + \eta - \frac{1}{2} = \frac{5}{256}(-360a_1 + 90t_1 + 1)\epsilon^2.
$$

### 3.2 Diagram census and numerical estimates

For a connected two-loop graph with $n$ external vertices of degree two and internal vertices of degree three, the degree sum and $I-V+1=2$ give two internal vertices and $I=n+3$ edges. We enumerate loopless multigraphs without bridges. A triple edge would saturate and isolate its two internal endpoints, so multiplicities through two suffice. The enumeration in `graph_census_2loop` identifies graphs up to external and internal permutations, then counts placements with the external labels distinguished. The denominator counts internal automorphisms fixing those labels times factorials of parallel-edge multiplicities.

| Function | Topology | Placements | Denominator | Weight |
| :--- | :--- | ---: | ---: | ---: |
| Two-point | $G_{2,a}$, nested bubble | 1 | 2 | $1/2$ |
| Two-point | $G_{2,b}$, kite | 1 | 2 | $1/2$ |
| Three-point | $G_{3,a}$, bubble on an edge of a triangle | 3 | 2 | $3/2$ |
| Three-point | $G_{3,b}$, triangle at a vertex | 3 | 1 | $3$ |
| Three-point | $G_{3,c}=K_{2,3}$ | 1 | 2 | $1/2$ |

The canonical edges for each graph are in `results_exact.json`. In this prescription an independent tadpole gives zero upon integration over $J$ because the loop energy is proportional to $\sigma^2=1$ and the nontrivial measure has zero integral. We follow [SI Section S2.3.1, Eq. (S109)](https://arxiv.org/pdf/2502.21089#page=27) in neglecting contracted lines, which cost a propagator in the leading infrared power counting. Applying that argument at two loops forms part of the Ansatz.

#### A. Gauss–Legendre quadrature for $G_{2,a}$ and $G_{3,a}$

We insert the bubble of SI Eq. (S51) in parallel with the other line of $G_{2,a}$ or on an edge of the triangle in $G_{3,a}$. The code evaluates expressions regular at equal bubble lengths. It checks the bubble normalization and the two-point expression at a test point to $10^{-12}$. An independent triangle sample at lengths $(1.2,0.8,1.5)$ gives $-1.1306$ compared with $-1.1314$ from SI Eq. (S66).

For the inner to outer length ratio $w$, write the smooth numerator as $a_0+a_1w+\cdots$ near the singular endpoint. Subtract $a_0/(1+w)^2+(a_1+2a_0)w/(1+w)^2$ to remove the first two terms and integrate these subtractions analytically with beta functions. The remainder uses $w=y/(1-y)$ and Gauss–Legendre quadrature. For each double-pole value $p$ listed in the headings, define $R(e)=e[f(e)-p/e^2]$. The estimates use $2R(0.001)-R(0.002)$. The changes with grid and with $e$ are separate numerical checks, neither of which bounds higher-loop errors.

**Table 3.1.** Gauss–Legendre estimates of the simple poles of $G_{2,a}$ and $G_{3,a}$. The poles in the column headings denote the double-pole coefficients. For $G_{3,a}$ the stored grid label $(n,n,m)$ denotes $n$ nodes for each of three fraction variables and $m$ nodes for the length ratio.

| Diagram / Grid | $d(-S_{2a})/dm^2$ (pole $-1/60$) | $-S_{2a}'$ (pole $-1/900$) | $\Pi_{2a}/2$ (pole $+1/60$) | $(1-\epsilon)S_{2a}'$ (pole $+1/900$) |
| :--- | :---: | :---: | :---: | :---: |
| $G_{2,a}$ $(40,40,80)$ | $+0.01654342$ | $+0.00404590$ | $-0.01749995$ | $-0.00515701$ |
| $G_{2,a}$ $(60,60,160)$ | $+0.01654343$ | $+0.00404590$ | $-0.01749996$ | $-0.00515701$ |

| Diagram / Grid | $G_{3,a}$ (pole $+1/240$) | $G_{3,a} + \mathrm{CT}_{\Gamma_3}(+1/60)$ |
| :--- | :---: | :---: |
| $G_{3,a}$ $(16,16,60)$ | $-0.03213740$ | $-0.01547073$ |
| $G_{3,a}$ $(24,24,100)$ | $-0.03213741$ | $-0.01547075$ |
| $G_{3,a}$ $(28,28,140)$ | $-0.03213741$ | $-0.01547075$ |

**Table 3.2.** Residuals $R(\epsilon)$ and the scaled $G_{3,a}$ at the highest grids.

| $\epsilon$ | $G_{2,a}$: $d(-S_{2a})/dm^2$ | $G_{2,a}$: $-S_{2a}'$ | $G_{2,a}$: $\Pi_{2a}/2$ | $G_{3,a}$: $\epsilon^2 G_{3,a}$ (lim $1/240=0.004167$) | $G_{3,a}$: res |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $0.050$ | $+0.01627400$ | $+0.00402057$ | $-0.01719208$ | $0.00256771$ | $-0.03197921$ |
| $0.020$ | $+0.01642513$ | $+0.00403341$ | $-0.01736560$ | $0.00352556$ | $-0.03205557$ |
| $0.010$ | $+0.01648252$ | $+0.00403925$ | $-0.01743089$ | $0.00384573$ | $-0.03209337$ |
| $0.005$ | $+0.01651254$ | $+0.00404248$ | $-0.01746497$ | $0.00400609$ | $-0.03211463$ |
| $0.001$ | $+0.01653721$ | $+0.00404520$ | $-0.01749291$ | $0.00413453$ | $-0.03213278$ |

#### B. Monte Carlo integration of $G_{2,b}$, $G_{3,b}$ and $K_{2,3}$

For each edge of length $L$, the signed measure is $2L$ times the difference between a normalized symmetric exponential law of rate $L$ and a point mass at zero. Expanding the product therefore amounts to a sum over subsets of retained edges with sign $(-1)^{E-|S|}$ for subset $S$ of $E$ edges. We use the same couplings and fields in all subsets of a sample. The code keeps the masks connecting all external vertices (16, 20 and 21, respectively). It minimizes over the four internal spin configurations at each external configuration. Internal fields are uniform on $[-B_v,B_v]$, with $B_v=1+\sum_{e\ni v}|J_e|$, and the result is multiplied by the sampled area.

For the kite we compute $J_{\rm eff}=-(E_{++}-E_{+-}-E_{-+}+E_{--})/4$ from the minimized energies, use $2|J_{\rm eff}|$ for the connected amplitude, and count zero effective couplings for the disconnected part with tolerance $10^{-11}(1+\sum_e|J_e|)$. The constant for disconnected masks cancels in the signed sum. For the three-point amplitude, `exact_C3_from_E_vec` sums over four antipodal pairs of outer spin configurations. For each pair, optimizing against single-spin flips bounds each of the three signed outer fields in an interval. Equal energy of the pair fixes their sum. Inclusion–exclusion for the cross section of this box gives the field integral used in the estimator.

As a check on these kernels, `verify_kernels.py` enumerates all subsets, including disconnected ones, and all spin configurations on small test cases. For three external spins it clips the degeneracy plane by the inequalities for all competing configurations and evaluates the polygon area directly. This checks the box calculation independently of the length sampling.

Lengths are rescaled to sum to one. We use arcsine and Dirichlet importance sampling, with the inverse proposal density included. Here are the endpoint subtractions and normalization checks used in `mlayer_2loop_mc.py` and `mlayer_2loop_checks.py`.

- **Kite.** The length-sector variable is $s=t/(1+a)$, where $s=x_1+x_2+x_5$ and $a=(x_1+x_2)/s$. The split fractions in $x_1+x_2$ and $x_3+x_4$ are $u,v$. For $y=(au,a(1-u),1-a)$ put $P(y)=\sum_{i<j} y_i y_j$ and $f=v(1-v)$. The leading coefficients subtracted before integration in $dt/t$ for $(B_c,B_d,B_m)$ are $aP(y)(-f^2,f,-f)$, respectively. Integrating and multiplying by two gives $(-1/120,1/24,-1/24)$, since $\int_{\rm simplex}P=1/8$, $\int_0^1 f\,dv=1/6$ and $\int_0^1 f^2\,dv=1/30$. Gauss–Legendre orders 16 and 24 give the same finite $\log[1/(1+a)]$ terms to the displayed precision, $(0.00209309,-0.01046543,0.01046543)$.
- **Three-point diagrams.** We use a factor $2^6\prod_i x_i/1024$ times the graph weight and $U^{-4}$ at $D=8$. Here $U=ab+bc+ca$ for the three path lengths between the two internal vertices. For $G_{3,b}$ the singular corner is a triangle of total length $s$. Its subtraction in $ds/s$ uses $3P(y)P(z)$ with $y,z$ the normalized length triples and the simplex Jacobians understood. The integrated coefficient per placement is $(1/8)^2=1/64$. The two-loop double pole assigned to the three placements is $2\cdot3/64=3/32$. At $s=0.005$ the directly sampled coefficient per placement is $0.01459\pm0.00151$, consistent with $1/64=0.015625$.
- **Four-edge cycles.** For a cycle of total length $r$ the auxiliary calculation integrates over the two normalized groups of lengths with Jacobian $r^3(1-r)$. For $r=0.10,0.03,0.01,0.003$, the values of $r$ times the resulting density are $0.000567(23),0.000135(6),0.000043(2),0.0000122(6)$ for $K_{2,3}$ and $0.00302(29),0.000819(73),0.000281(31),0.000074(7)$ for $G_{3,b}$. Parentheses denote estimated sampling errors in the last digits. The decrease supports the assumed absence of an additional logarithmic subdivergence in this sector. Finite samples alone do not establish the limiting power.

**Tree check for $K_{2,3}$.** The six masks `27,30,39,45,54,57` each omit two edges $i,j$ with disjoint endpoints. The remaining graph is a chain through all five spins. Along either of its two-edge sections, integrating $2|J_{\rm eff}|$ over the middle field gives $4|J_1J_2|$ (the effective coupling is the half-overlap of two intervals of lengths $2|J_1|,2|J_2|$). Thus the field integral for the chain is $16\prod_{\rm retained}|J_e|$. Averaging over the exponential magnitudes and including the weight $1/2$ gives $x_i x_j/(2U^4)$ per mask. At fixed pair sums $a,b,c$ the two lengths in each pair split uniformly in the simplex measure. Averaging the six numerators gives $U/4$ and the Jacobian is $abc$. With $c=1-a-b$ and $(p,q)=(a/c,b/c)$ the reference integral is
$$
 \frac14\int_{a,b>0,\,a+b<1}\frac{abc}{U^3}\,da\,db
 =\frac14\int_0^\infty\!\int_0^\infty \frac{pq}{(p+q+pq)^3}\,dq\,dp
 =\frac18\int_0^\infty\frac{dp}{(1+p)^2}=\frac18.
$$
The spin minimization on these masks gives $0.12632\pm0.00208$ with $200\,000$ samples. This subset check is separate from the signed sum over all 21 masks.

**Table 3.3.** Convergence of the simple-pole estimates. Agreement is the absolute difference divided by the quadrature sum of the two estimated standard errors. For $K_{2,3}$ the two $\mathrm{Dir}(0.5)$ runs are compared with one another, and each alternative proposal is compared with their combined value. Only the two $\mathrm{Dir}(0.5)$ estimates enter the combination.

| Diagram | Run / Resolution | Value $\pm$ 1 SE | Agreement |
| :--- | :--- | :---: | :---: |
| $G_{2,b}$ ($B_c$) | $n_t = 12$ (`N_base=400k`, seed 2026) | $-0.005388 \pm 0.000229$ | $0.66\sigma$ |
| $G_{2,b}$ ($B_c$) | $n_t = 24$ (`N_base=200k`, seed 9999) | $-0.005620 \pm 0.000264$ | |
| **$G_{2,b}$ ($B_c$)** | **Combined (inv.-var.)** | **$-0.005487 \pm 0.000173$** | |
| $G_{2,b}$ ($B_d$) | $n_t = 12$ | $+0.042972 \pm 0.000569$ | $0.36\sigma$ |
| $G_{2,b}$ ($B_d$) | $n_t = 24$ | $+0.042665 \pm 0.000639$ | |
| **$G_{2,b}$ ($B_d$)** | **Combined (inv.-var.)** | **$+0.042836 \pm 0.000425$** | |
| $G_{2,b}$ ($B_m$) | $n_t = 12$ | $-0.042812 \pm 0.001070$ | $0.61\sigma$ |
| $G_{2,b}$ ($B_m$) | $n_t = 24$ | $-0.043812 \pm 0.001249$ | |
| **$G_{2,b}$ ($B_m$)** | **Combined (inv.-var.)** | **$-0.043235 \pm 0.000812$** | |
| $K_{2,3}$ | $\mathrm{Dir}(1.0)$, $N=8\times 10^5$ | $+0.021021 \pm 0.000440$ | $0.22\sigma$ |
| $K_{2,3}$ | $\mathrm{Dir}(0.35)$, $N=4\times 10^5$ | $+0.021946 \pm 0.000857$ | $1.17\sigma$ |
| $K_{2,3}$ | $\mathrm{Dir}(0.5)$, $N=8\times 10^5$ | $+0.020897 \pm 0.000281$ | $0.09\sigma$ |
| $K_{2,3}$ | $\mathrm{Dir}(0.5)$, $N=1.6\times 10^6$ | $+0.020933 \pm 0.000269$ | |
| **$K_{2,3}$** | **Combined $\mathrm{Dir}(0.5)$ ($N=2.4\times 10^6$)** | **$+0.020916 \pm 0.000194$** | |
| $G_{3,b}$ | $n_s = 12$ (`N_base=200k`, seed 201) | $+0.061868 \pm 0.004456$ | $0.65\sigma$ |
| $G_{3,b}$ | $n_s = 24$ (`N_base=100k`, seed 202) | $+0.056995 \pm 0.006040$ | |
| **$G_{3,b}$** | **Combined (inv.-var.)** | **$+0.060150 \pm 0.003586$** | |

The two grids for each subtracted integral are combined with inverse-variance weights. `results_2loop.json` records the samples per quadrature node and the seeds. `results_2loop_checks.json` contains the independent checks, including the $\mathrm{Dir}(0.35)$ sample. They do not enter the exponent estimates.

#### C. Combining the poles

Given the subtractions in Parts A and B, the assigned double-pole contributions and counterterms sum to the consistency targets of Section 3.1.
$$
\begin{aligned}
a_2 &= (-1/900+1/900)-1/120=-1/120,\\
p_2 &= 1/60+1/24=7/120,\\
g_2 &= 1/240+3/32+0=47/480,\\
t_2 &= 1/45-1/60+1/900-1/24+1/120=-2/75 .
\end{aligned}
$$
The rational arithmetic is exact under those assignments. Some leading coefficients are inputs to the numerical subtractions, so the residuals are consistency checks. For the simple poles, $t_{1,2b}=B_m-B_c-1/120$ includes the product of $-\epsilon$ with the double pole of $S'_{2b}$. Using the unrounded entries of Tables 3.1 and 3.3 gives
$$
\begin{aligned}
a_1 &= 0.001824+B_c=-0.003664\pm0.000173,\\
p_1 &= -0.006389+B_d=0.036447\pm0.000425,\\
g_1 &= -0.015471+G_{3,b}+K_{2,3}=0.065595\pm0.003591,\\
t_1 &= 0.011386+t_{1,2b}-11/1800=-0.040806\pm0.000831 .
\end{aligned}
$$
Here the deterministic terms are rounded for display. The error estimates propagate the sampling variances of $B_c,B_d,B_m,G_{3,b},K_{2,3}$, reusing each variable wherever it occurs but neglecting covariances between the three kite observables from shared draws. They are approximate standard errors. They omit quadrature and endpoint bias, numerical tolerances, the large-length approximation, and series truncation.

### 3.3 Scaling diagnostics and the limits of extrapolation

To compare candidate basins, approach a point of the line transversely from the disordered side. For thermal distance $t_\perp$ normal to that line, test $\xi\propto |t_\perp|^{-\nu}$ and replicon susceptibility $\chi_R\propto \xi^{2-\eta}$. The finite-temperature Gaussian prediction is $(\nu_R,\eta_R,\gamma_R)=(1/2,0,1)$. At $Z^*$, the zero-temperature connected susceptibility gives $\nu>1/2$ and $\eta<0$ to first order near $D=8$. Using those exponents for measurements at $T>0$ assumes the observables probe the same scaling fields, as discussed in [Angelini et al., Conclusions](https://arxiv.org/pdf/2502.21089#page=8).

For the $T=0$ cluster observables, Eqs. (18)–(20) of that paper give $X_3=D-\theta$ and $X_d=\theta$ at the interacting fixed point, where $\chi_3^2/\chi_2^3\propto\xi^{X_3}$ and $|\chi_2^{\rm dis}|/\chi_2\propto\xi^{X_d}$. The zero-temperature tree theory instead gives $X_3=6$ and $X_d=2$ from $\chi_q\propto\xi^{4q-6}$ and $|\chi_2^{\rm dis}|\propto\xi^4$. In particular, the disconnected cluster observable has no established thermal counterpart here. Table 3.4 leaves the corresponding finite-temperature Gaussian entries blank. In the BR theory the linear eigenvalue for a cubic coupling is $(6-D)/2$, or $6-D$ for its square. The $T=0$ exponent $\omega$ refers to the rescaled coupling of Section 3.1.

**Table 3.4.** Low-order series evaluated formally at $D=7,7.5$. The quoted uncertainties propagate the estimated Monte Carlo errors only. The Padé column uses $f_0+f_1\epsilon/[1-(f_2/f_1)\epsilon]$ for a series $f_0+f_1\epsilon+f_2\epsilon^2$, with $X_3$ and $X_d$ obtained from the approximant for $\theta$.

| Observable | Thermal $G^*$ ($D=7$) | $Z^*$ 1-loop ($D=7$) | $Z^*$ 2-loop ($D=7$) | $Z^*$ Padé $[1/1]$ ($D=7$) | $Z^*$ 1-loop ($D=7.5$) | $Z^*$ 2-loop ($D=7.5$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $\nu$ | $0.5000$ | $0.5625$ | $0.5775 \pm 0.0035$ | $0.582$ | $0.5313$ | $0.5350 \pm 0.0009$ |
| $\eta$ | $0.0000$ | $-0.0625$ | $-0.1040 \pm 0.0035$ | $-0.186$ | $-0.0313$ | $-0.0416 \pm 0.0009$ |
| $\overline{\eta}$ | — | $+0.1875$ | $+0.1844 \pm 0.0099$ | $+0.184$ | $+0.0938$ | $+0.0930 \pm 0.0025$ |
| $\theta$ | — | $1.7500$ | $1.7116 \pm 0.0128$ | $1.705$ | $1.8750$ | $1.8654 \pm 0.0032$ |
| $\gamma = (2-\eta)\nu$ | $1.0000$ | $1.1563$ | $1.2110 \pm 0.0084$ | — | $1.0781$ | $1.0918 \pm 0.0021$ |
| $D_f = \frac{D-\theta+2-\eta}{2}$ | — | $3.6563$ | $3.6962 \pm 0.0080$ | — | $3.8281$ | $3.8381 \pm 0.0020$ |
| $X_3$ | — | $5.250$ | $5.288 \pm 0.013$ | $5.295$ | $5.625$ | $5.635 \pm 0.003$ |
| $X_d$ | — | $1.750$ | $1.712 \pm 0.013$ | $1.705$ | $1.875$ | $1.865 \pm 0.003$ |
| $\omega$ | — | $-1.0000$ | $+0.0757 \pm 0.0508$ | $-0.4818 \pm 0.0118$ | $-0.5000$ | $-0.2311 \pm 0.0127$ |
| $\lambda_c$ | — | $1.8750$ | $3.8919 \pm 0.0953$ | — | $0.9375$ | $1.4417 \pm 0.0238$ |
| $\overline{\eta} + 3\eta$ | — | $0$ | $-0.1275 \pm 0.0068$ | — | $0$ | $-0.0319 \pm 0.0017$ |
| $\nu + \eta - 1/2$ | $0$ | $0$ | $-0.0264 \pm 0.0021$ | — | $0$ | $-0.0066 \pm 0.0005$ |

**Check on the extrapolation.** The central estimate is $b_3=-0.1530\pm0.0072$. Factoring out the Gaussian root, the discriminant of
$$
 \beta(\lambda)/\lambda=-\epsilon/2+(4/15)\lambda+b_3\lambda^2
$$
is $(4/15)^2+2b_3\epsilon$. It changes sign at $\epsilon_{\rm max}\simeq0.2324$ for the central coefficient and equals $-0.2349$ at $D=7$. Thus **both** dimensions in the table lie outside the range of real nonzero roots of this polynomial. The entries for $\lambda_c$ are evaluations of its small-$\epsilon$ series. At $D=7$, even the sign of $\omega$ differs between direct truncation and Padé. This is a limitation of the extrapolation and leaves the existence and stability of a physical $Z^*$ at $D=7$ open.

---

## 4. RG flow competition along the dAT line in $6<D<8$

### 4.1 Low-field matching and entry into the Gaussian basin

**Prior results and the role of this section.** [Moore and Bray, arXiv:1102.1675, Sec. IV, discussion after Eq. (25)](https://arxiv.org/pdf/1102.1675#page=4) already estimated $w_1\sim |r_0|^{(D-6)/4}$ and $w_2\sim |r_0|^{3(D-6)/4}$ for $6<D<8$. They identify the box diagram with four cubic vertices as the source of the dominant quartic in $w_2$. Their near-six-dimensional estimates also display factors $(D-6)^{1/2}$ and $(D-6)^{3/2}$, respectively. At fixed $D$ these factors are part of the amplitudes. The change in the small-field AT line at $D=8$ was identified by [Green, Moore and Bray, J. Phys. C **16**, L815 (1983)](https://doi.org/10.1088/0022-3719/16/22/008) and [Fisher and Sompolinsky, Phys. Rev. Lett. **54**, 1063 (1985)](https://doi.org/10.1103/PhysRevLett.54.1063). Here we work through the fixed-$D$ limit of [Moore and Read's one-loop matching, Eqs. (3)–(21)](https://arxiv.org/pdf/1801.09779#page=2), retain the $8-D$ dependence of the induced quartic, and isolate the local basin statement needed in Section 4.3. We claim no new low-field exponents or crossover dimension.

**Matching scale.** Write $\delta=D-6>0$ (Moore and Bray's $\epsilon$ in this calculation), $r_0=r(0)$ and $w_0=w(0)>0$. The positive thermal distance $|r_0|$ below $T_c(0)$ incorporates the shift of $T_c$. We use [Moore and Read, Eqs. (3)–(6)](https://arxiv.org/pdf/1801.09779#page=2), which neglect mass corrections in the loop denominators except to first order in the equation for $r$. With $l$ increasing towards the infrared and $\eta=-2w^2/3$, the unreduced equations become
$$
\begin{aligned}
 \dot w&=-\tfrac{\delta}{2}w-w^3, &
 \dot r&=(2-\tfrac{10}{3}w^2)r,\\
 \frac{d(h^2)}{dl}&=\big(\tfrac{D+2}{2}+\tfrac13 w^2\big)h^2, &
 \dot y&=\big[4-D+(\tfrac43-B)w^2\big]y+Aw^4 .
\end{aligned}
$$
Here $A>0$ and $B$ are constants, and $h(0)$ is proportional to the uniform field $H$ to leading order. Define
$$
 \Delta(l)=\int_0^l w(s)^2\,ds
 =\tfrac12\log\!\left[1+\tfrac{2w_0^2}{\delta}(1-e^{-\delta l})\right].
$$
Then $w(l)=w_0e^{-\delta l/2-\Delta(l)}$ and $|r(l)|=|r_0|e^{2l-10\Delta(l)/3}$. Match when the longitudinal and anomalous mass squared reaches unity, $|r(l^*)|=1$, while the replicon is critical. As $|r_0|\to0$ at fixed $\delta>0$, $\Delta(l^*)$ tends to a finite limit, giving
$$
 e^{-l^*}=|r_0|^{1/2}e^{-5\Delta(l^*)/3},\qquad
 w_* \equiv w(l^*)=C_w |r_0|^{\delta/4}[1+o(1)]
$$
with $C_w=w_0\exp[-(1+5\delta/6)\Delta(\infty)]$. The star on a running coupling in this section denotes the matching scale.

**Quartic crossover.** The bare quartic decays as $e^{-(D-4)l}$ and the source $w^4$ as $e^{-2(D-6)l}$. The rates coincide when $2(D-6)=D-4$, i.e. at $D=8$. Set $Y=y/w^4$. Dividing the quartic equation by $w^4$ and subtracting $4Y\dot w/w$ gives
$$
\begin{aligned}
 \dot Y &= A+\left[D-8+(\tfrac{16}{3}-B)w^2\right]Y,\\
 Y(l) &= e^{F(l)}\left[Y(0)+A\int_0^l e^{-F(s)}\,ds\right],\\
 F(l) &= (D-8)l+(\tfrac{16}{3}-B)\Delta(l).
\end{aligned}
$$
For $6<D<8$, the homogeneous term decays and the integral times $e^{F(l)}$ tends to $1/(8-D)$ since $F'(l)\to D-8$. Consequently $y(l)/w(l)^4\to A/(8-D)$ in these equations. The coefficient tends to $A/2$ as $D\downarrow6$, in agreement with the leading Moore–Read expression near six. The Moore–Read limit holds $\delta l$ fixed as $\delta\downarrow0$, whereas here $l^*\to\infty$ first at fixed $D$. At $D=8$, $Y(l)\sim Al$. For $D>8$ the integral converges, so the generic leading $y(l)\propto e^{-(D-4)l}$ includes both the bare term and a finite renormalization.

The leading projected AT conditions are $Q_*\simeq1/(2w_*)$ and $h_*^2\simeq2y_*Q_*^3=y_* /(4w_*^3)$. Undoing the field rescaling gives $h(0)^2=h_*^2 e^{-(D+2)l^*/2-\Delta(l^*)/3}$. Thus for $6<D<8$ the power is $e^{-(D-2)l^*}\propto |r_0|^{D/2-1}$, recovering the Green–Moore–Bray and Fisher–Sompolinsky AT-line law. The same equations give $|r_0|^3$ for $D>8$ and a factor $l^*$ multiplying that cubic power at $D=8$. This appearance of $D=8$ concerns the shape of the AT line close to zero field. The $T=0$ expansion about eight dimensions in Section 3 concerns a different limit. The line shape alone does not locate a change of basin.

**Reduced couplings.** At leading order in the projection of Moore and Read, Eqs. (18)–(19), $w_1(l^*)=w_*-3u_*Q_*$ and $w_2(l^*)=3y_*Q_*$. The other quartic $u$ obeys the same form of flow with different constants, so $u_*Q_*=O(w_*^3)$ for $6<D<8$. Also $y_*/w_*^2=O(w_*^2)$, the size of the relative correction in the leading AT conditions. Within this matching,
$$
 w_1(l^*)=w_*+O(w_*^3),\qquad
 w_2(l^*)=\frac{3A}{2(8-D)}\,w_*^3[1+o(1)] .
$$
This recovers the two Moore–Bray powers. The amplitudes depend on the flow truncation and the projection of the massive modes. As anticipated by Moore and Bray, $w_2/w_1\propto |r_0|^{(D-6)/2}\to0$. At $D=7$ the powers of $|r_0|$ are $1/4,3/4,1/2$ and $5/2$ for $w_1,w_2,w_2/w_1$ and $H_{\rm AT}^2$, respectively. The function `projected_point` in `verify_results.py` checks the matching by integrating the original quartic expression (Moore and Read, Eq. (14)) without imposing the asymptotic form of $y$.

**Local conclusion.** With the replicon mass tuned, the BR flow is $\dot{\mathbf w}=-(\delta/2)\mathbf w+O(\|\mathbf w\|^3)$. Hence $d\|\mathbf w\|^2/dl=-\delta\|\mathbf w\|^2+O(\|\mathbf w\|^4)$ is at most $-\delta\|\mathbf w\|^2/2$ in a sufficiently small ball. The vanishing of both couplings puts the matched points inside this ball for sufficiently small $|r_0|$. The vanishing ratio specifies the tangent along the positive $w_1$-axis. This gives a low-field interval $0<H<H_1(D)$ flowing to $G^*$ in the perturbative theory. It requires neither a global basin map nor control of large couplings. The same local reasoning applies to analytic higher-order corrections that preserve the linear term and to regular changes of coupling coordinates. Applying it to the physical lattice assumes the matching remains valid there. At exactly $H=0$ the other modes are soft too, so we use the one-sided limit.

### 4.2 Numerical checks in the two reduced flows

The local argument in Section 4.1 uses only the linearization. To illustrate its range, `rg_flow_competition.py` also scans rays in two **truncated** systems, [Moore and Read, Eqs. (26)–(27)](https://arxiv.org/pdf/1801.09779#page=3) for one-loop BR and [Charbonneau et al., Eqs. (1)–(2)](https://arxiv.org/pdf/1808.02767#page=2) for two-loop minimal subtraction through $O(g^5)$. Radii and angles refer to the coupling coordinates of the particular equations. Neither radius is a physical field. The saddle labeled $Z$ in the BR literature and the data files is denoted by $S$ here to distinguish it from the candidate $T=0$ fixed point $Z^*$.

The numerical classifier stops at radius $10^{-4}$ (inward) or $2.5$ (outward). If neither event occurs before the time limit, it labels the trajectory inward if its radius has fallen below half its initial value. The limit is $l=80$ for BR and $l=\max(40,14/(D-6))$ for the two-loop scan. The code bisects between initial radii $0.001$ and $2$ when their classifications differ. A star $\star$ means that the outer test at radius $2$ was classified inward, so the search did not bracket a boundary. These are finite-time estimates assuming a single crossing per bracketed ray. The scan cannot establish unboundedness or resolve every possible crossing.

**One loop at $D=7$.** In the $(w_1,w_2)$ plane, the code recovers $U=(0.204124,0)$ and $S=(0.009837,0.141449)$, with infrared eigenvalues $(-0.25624,1.00000)$ at $S$. On the $w_1$-axis $\dot w_1=-\delta w_1/2+12w_1^3$, giving $w_{1,U}=\sqrt{\delta/24}$ analytically. For angles $0,0.1,0.25,\arctan(1/2),0.75,1,\pi/2,2,2.5,\pi$ in radians, the estimated radii are
$$
 (0.20412,\ 0.42521,\ 1.11032,\ \star,\ 1.06080,\ 0.31115,\ 0.13420,\ 0.11084,\ 0.11492,\ 0.20412).
$$

**Table 4.1. Two-loop minimal-subtraction scan** from `results_rg_flow.json`. The seven rays use angles $0,0.2,\arctan(1/2),0.8,\pi/2,2.2,\pi$. The additional angular scan covers $0.50$ to $1.30$ in steps of $0.05$ radians. Intervals in column three refer only to the sampled angles, and a dash means no additional scan. The last columns give roots found and eigenvalues of the infrared flow.

| $D$ | Estimated radii | Angles with $\star$ in additional scan | Saddle $S$ (eigenvalues) | Unstable $U$ (eigenvalues) |
| :---: | :--- | :--- | :--- | :--- |
| $6.005$ | $[0.0268, 0.0322, 0.0480, 0.1801, 0.0407, 0.0230, 0.0268]$ | none ($\max r = 0.715$) | $(0.02824, 0.00196)$ ($[+0.0050, -0.0013]$) | $(0, 0.04075)$ ($[+0.0021, +0.0050]$) |
| $6.020$ | $[0.0533, 0.0640, 0.0956, 0.3600, 0.0811, 0.0458, 0.0533]$ | $[0.95, 1.30]$ | $(0.05617, 0.00390)$ ($[+0.0203, -0.0051]$) | $(0, 0.08106)$ ($[+0.0084, +0.0203]$) |
| $6.050$ | $[0.0834, 0.1001, 0.1495, 0.5688, 0.1268, 0.0717, 0.0834]$ | $[0.90, 1.30]$ | $(0.08790, 0.00610)$ ($[+0.0517, -0.0129]$) | $(0, 0.12684)$ ($[+0.0213, +0.0517]$) |
| $6.500$ | $[0.2366, 0.2841, 0.4242, \star, 0.3596, 0.2034, 0.2366]$ | — | $(0.24924, 0.01719)$ ($[+0.6116, -0.1332]$) | $(0, 0.35958)$ ($[+0.2378, +0.6121]$) |
| $7.000$ | $[0.3105, 0.3728, 0.5567, \star, 0.4718, 0.2669, 0.3105]$ | — | $(0.32703, 0.02247)$ ($[+1.3310, -0.2713]$) | $(0, 0.47180)$ ($[+0.5041, +1.3322]$) |
| $7.500$ | $[0.3602, 0.4325, 0.6459, \star, 0.5473, 0.3096, 0.3602]$ | — | $(0.37936, 0.02600)$ ($[+2.0995, -0.4117]$) | $(0, 0.54728)$ ($[+0.7832, +2.1015]$) |

The change in the finite scan between $D=6.005$ and $6.020$ is consistent with the basin collision near $d_{\rm col}\simeq 6.01$ reported by [Charbonneau et al., Fig. 2](https://arxiv.org/pdf/1808.02767#page=3). That number comes from their analysis. Our limited search for roots and ray crossings cannot exclude a strong-coupling fixed point. The large-coupling behavior is also sensitive to the renormalization scheme (their Section III).

**Near six dimensions.** Moore and Read's leading small-$\delta$ matching criterion is $w(l_M^*)=\sqrt{\delta/24}$. It yields the dependence $|r_{0,M}|\propto\delta^{-5/3}(1/13)^{2/\delta}$ as $\delta\downarrow0$. For comparison, solving that criterion using the unexpanded one-loop $w(l)$ and $r(l)$ at $w_0=1$ gives $|r_{0,M}|$ of $1.95\times10^{-20},8.96\times10^{-10},1.09\times10^{-3},7.27\times10^{-2},2.48\times10^{-1},3.94\times10^{-1}$ at $D=6.1,6.2,6.5,7,7.5,7.9$, respectively (field `r0_M` in `mcp_1loop`). These are illustrative bare thermal parameters. Continuing the criterion to $D=7$ does not yield a controlled prediction of a lattice boundary field.

### 4.3 Conditional basin change on the critical line

**Hypotheses.** Fix $6<D<8$. Use the continuous line of the problem and suppose it extends to the endpoint $(0,H_c)$. Parameterize it by $s$ increasing from $0$ at $(T_c,0)$ to $1$ at $(0,H_c)$, with $T,H>0$ in the interior. Work on $I=(0,1]$ to avoid assigning the zero-field critical theory to the reduced replicon problem. We assume the following for the physical short-range model.

1. The low-field matching in Section 4.1 describes the tuned lattice theory sufficiently close to $s=0$ that its trajectory enters the Gaussian basin.
2. A distinct $Z^*$ persists at this $D$ and the critical $M=1$ endpoint $(0,H_c)$ flows to it.
3. Both fixed points are attracting on the relevant part of the **critical surface**, with continuous dependence of the critical initial data and finite-scale RG flow on $s$, including from $T>0$ at the cold endpoint. This uses the stipulated local irrelevance of temperature at $Z^*$ and presumes no further untuned instability along the line.

These requirements distinguish local attraction from the microscopic basin assignment in item 2. In particular, a negative temperature eigenvalue by itself says nothing about which neighborhood the short-range critical trajectory reaches.

**Argument.** Let $I_G,I_Z\subset I$ be the parameters whose flows tend to $G^*,Z^*$, respectively. They are relatively open under item 3. A trajectory in either basin enters a local attracting neighborhood after a finite flow time, and so do nearby critical trajectories by continuity. They are disjoint because a single flow cannot converge to two distinct fixed points. The scaling tests in Sections 1 and 3.3 are ways to distinguish the candidate limits. The argument does not depend on extrapolated exponents at $D=7$.

Thus $(0,s_1)\subset I_G$ and $(s_2,1]\subset I_Z$ for some $0<s_1\le s_2<1$. Define the ends of the two intervals adjoining the endpoints by
$$
 s_G=\sup\{a\in I:(0,a)\subset I_G\},\qquad
 s_Z=\inf\{a\in I:(a,1]\subset I_Z\}.
$$
Disjointness gives $0<s_1\le s_G\le s_Z\le s_2<1$. The point $s_G$ is approached from within $I_G$ and cannot itself lie in $I_G$, since openness would extend the interval. It cannot lie in the other open basin either. The same reasoning from the right applies at $s_Z$. Hence at least one basin boundary occurs at **positive temperature and positive field**.

If $H$ increases strictly along this branch, put $H_G^*=H(s_G)$ and $H_Z^*=H(s_Z)$. The conditional assignments are
$$
 0<H<H_G^*\ \longrightarrow\ G^*,\qquad
 H_Z^*<H\le H_c\ \longrightarrow\ Z^*,\qquad
 0<H_G^*\le H_Z^*<H_c .
$$
If the field is not a one-to-one coordinate, the interval statements apply in $s$ along the branch. Equality of the two boundaries would give a direct change. A strict gap leaves the intervening flows undetermined, including the possibility of other critical behavior or reentry. Perturbative runaway gives no identification with $Z^*$. A first-order segment would violate the assumed continuous critical line.

---

## 5. Length scales in the $M$-layer argument

At $T=0$ the growing loop parameter is $u=g m^{D-8}$ with $g\propto1/M$. Setting $u$ of order one suggests a Ginzburg length $\xi_G^{(8)}\sim M^{1/(8-D)}$. Independently, the cluster scaling in [Angelini et al., Eqs. (14)–(17)](https://arxiv.org/pdf/2502.21089#page=4) involves $\Delta E\,\xi^\theta$. If one uses the thermal window $\Delta E\sim T$ as a cutoff for that **excitation-energy** scaling, it gives a length $\xi_T\sim T^{-1/\theta}$. Equating the two scales yields the heuristic estimate
$$
 T_{\rm cross}(D,M)\sim M^{-\theta/(8-D)}.
$$
Replacing an excitation-energy argument by a temperature window is an extra hypothesis. It is distinct from the RG temperature scaling field near $Z^*$, which would vary as $T b^{y_T}$ with $y_T<0$ under coarse graining by $b$. The latter decreases with $b$, whereas the window variable $T b^\theta$ grows. Local temperature irrelevance alone therefore does not derive this crossover estimate.

**Table 5.1.** Dimensionless factor $M^{-\theta_1/(8-D)}$ with $\theta_1=2-(8-D)/4$ and unit prefactor.

| $D$ | $\epsilon = 8-D$ | $\theta_1$ | $-\theta_1/\epsilon$ | $M = 1$ | $M = 10$ | $M = 100$ | $M = 1000$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $6.5$ | $1.5$ | $1.625$ | $-1.083$ | $1.00\times 10^{0}$ | $8.25\times 10^{-2}$ | $6.81\times 10^{-3}$ | $5.62\times 10^{-4}$ |
| $7.0$ | $1.0$ | $1.750$ | $-1.750$ | $1.00\times 10^{0}$ | $1.78\times 10^{-2}$ | $3.16\times 10^{-4}$ | $5.62\times 10^{-6}$ |
| $7.5$ | $0.5$ | $1.875$ | $-3.750$ | $1.00\times 10^{0}$ | $1.78\times 10^{-4}$ | $3.16\times 10^{-8}$ | $5.62\times 10^{-12}$ |
| $7.9$ | $0.1$ | $1.975$ | $-19.750$ | $1.00\times 10^{0}$ | $1.78\times 10^{-20}$ | $3.16\times 10^{-40}$ | $5.62\times 10^{-60}$ |

For example, the comparison gives $M^{-1.75}$ at $D=7$ with the first-order $\theta_1$. It illustrates how the two scales could be widely separated at large $M$. It neither fixes the prefactor nor controls the limit $M=1$. In particular $M$ counts layers, while $z$ is the coordination number. Taking $M\to\infty$ at fixed $z$ gives a locally tree-like problem. It does not take the fully connected limit $z\to\infty$.

---

## 6. Finite-connectivity Bethe estimates

The calculation in `bethe_finiteT_dAT.py` concerns the Bethe lattice with $z=3,14,16$ and Gaussian bonds of variance $1/(z-1)$. The choice $z=14$ matches the coordination of a seven-dimensional hypercubic lattice, without its short loops. The zero-field $T_c$ follows by quadrature from $(z-1)\mathbb E[\tanh^2(J/T_c)]=1$. At nonzero field, population dynamics estimates the cavity distribution and the leading eigenvalue of the squared-response transfer operator. The instability is at $(z-1)\lambda_R=1$. At $T=0$ the bond integral for transmitting a perturbation at cavity field $h$ is $\Pr(|J|>|h|)=\operatorname{erfc}(|h|\sqrt{(z-1)/2})$. The remaining average is sampled.

At positive temperature write $\beta=1/T$, $m=\tanh(\beta h_{\rm tot})$, $m_k=\mathbb E[m^k]$. We estimate the total-field density $P_1(0)$ in a window of half-width $\max(0.02,0.25/\sqrt z)$, and form the Sherrington–Kirkpatrick (SK) proxies
$$
 w_1^{\rm SK}=\beta^3\mathbb E[(1-m^2)^3],\quad
 w_2^{\rm SK}=\beta^3\mathbb E[2m^2(1-m^2)^2],\quad
 \lambda_{\rm LA}^{\rm SK}=\beta^2(1-4m_2+3m_4).
$$
For a chain of length $L$, with connected spin covariance $C_{0L}$ and endpoint magnetizations $m_0,m_L$, the sampled correlations are $G_R=\mathbb E[C_{0L}^2]$ and $G_{\rm LA}=G_R-2\mathbb E[C_{0L}m_0m_L]$.

**Table 6.1.** Selected Bethe estimates from `results_bethe_finiteT.json`. The field search uses populations of $60\,000$ at $T=0$ and $40\,000$ at $T>0$. The positive-temperature check of $(z-1)\lambda_R$ uses $80\,000$, and the moments and chain observables use $400\,000$ samples. Departures from unity show residual numerical error. The digits of the fitted fields identify the runs, with no comparable precision implied for the physical fields.

| $z$ | $T_c$ | $H_c(0)$ | $T$ | $H_{\mathrm{dAT}}(T)$ | $(z-1)\lambda_R$ | $m_2$ | $P_1(0)$ | $w_1^{\mathrm{SK}}$ | $w_2^{\mathrm{SK}}$ | $\lambda_{\mathrm{LA}}^{\mathrm{SK}}$ | $G_{\mathrm{LA}}/G_R\,(L=1,2)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $3$ | $0.528833$ | $0.35842$ | $0.5024$ | $0.0029$ | $1.0008$ | $0.0607$ | $2.609$ | $6.70$ | $0.64$ | $3.143$ | $(0.859, 0.828)$ |
| $3$ | | | $0.2909$ | $0.1162$ | $1.0053$ | $0.5876$ | $0.795$ | $9.80$ | $4.38$ | $0.716$ | $(0.130, 0.081)$ |
| $3$ | | | $0.0529$ | $0.3080$ | $1.0061$ | $0.9449$ | $0.517$ | $199.44$ | $99.02$ | $0.117$ | $(0.006, -0.013)$ |
| $14$ | $0.924686$ | $1.25663$ | $0.8785$ | $0.0059$ | $1.0010$ | $0.0528$ | $1.905$ | $1.27$ | $0.11$ | $1.053$ | $(0.825, 0.755)$ |
| $14$ | | | $0.6473$ | $0.1965$ | $0.9868$ | $0.3814$ | $0.643$ | $1.48$ | $0.56$ | $0.469$ | $(0.202, 0.102)$ |
| $14$ | | | $0.3699$ | $0.6006$ | $0.9941$ | $0.7385$ | $0.366$ | $2.83$ | $1.38$ | $0.087$ | $(-0.011, 0.031)$ |
| $14$ | | | $0.0925$ | $1.0965$ | $1.0221$ | $0.9591$ | $0.222$ | $27.37$ | $13.91$ | $-0.024$ | $(0.019, -0.002)$ |
| $16$ | $0.934572$ | $1.33330$ | $0.8878$ | $0.0149$ | $0.9996$ | $0.0542$ | $1.856$ | $1.23$ | $0.11$ | $1.025$ | $(0.818, 0.748)$ |
| $16$ | | | $0.5140$ | $0.3959$ | $0.9939$ | $0.5691$ | $0.475$ | $1.85$ | $0.83$ | $0.239$ | $(0.046, 0.010)$ |
| $16$ | | | $0.0935$ | $1.1665$ | $0.9843$ | $0.9622$ | $0.202$ | $24.62$ | $12.33$ | $-0.003$ | $(0.015, -0.088)$ |

**Small-temperature check.** If the field density is smooth on a scale $T$ around zero with a nonzero finite limit there, set $x=h_{\rm tot}/T$ and $v=\tanh x$. The leading prefactors of $P_1(0)/T^2$ in the two proxies are
$$
 \int_{-1}^1 (1-v^2)^2\,dv=\frac{16}{15},\qquad
 \int_{-1}^1 2v^2(1-v^2)\,dv=\frac8{15}.
$$
At the lowest tabulated temperatures for $z=3,14,16$, the ratios $w_1^{\rm SK}/[(16/15)P_1(0)/T^2]$ are $1.0117,0.9896,0.9988$ and $w_2^{\rm SK}/w_1^{\rm SK}$ are $0.4965,0.5081,0.5007$. These are consistent with the predicted ratio $1/2$ over the sampled range. The fixed density window and finite populations limit the inference as $T\to0$.

For the longitudinal/anomalous proxy the analogous leading integral $\int_{-1}^1(1-3v^2)\,dv$ vanishes. The small and sometimes negative estimates of $G_{\rm LA}/G_R$ at short distances in Table 6.1 do not determine the asymptotic spectrum. [Angelini et al.](https://arxiv.org/pdf/2103.17080#page=13) explain the importance of the mode degeneracy in the direct $T=0$ problem. Neither these short-chain measurements nor the SK proxies supply the matched couplings of Section 4.1. In particular, comparing the proxy magnitudes with the radii in Section 4.2 would not establish that the physical line has left the Gaussian basin.

---

## 7. What remains open

- **The physical endpoints.** At low field the Gaussian assignment is perturbative. At high field, even assuming local temperature irrelevance, attraction of the $M=1$ critical endpoint to $Z^*$ and continuity into its basin from $T>0$ require physical input. Identifying the temperature eigenvalue specifically with $-\theta$ would require a finite-temperature analysis.
- **The extent of the basins.** Section 4.3 locates the possible boundaries only as ends of intervals on the critical line. It gives neither a numerical field for the hypercubic model at $D=7$ nor a decision between a common boundary and an intermediate regime. The perturbative multicritical point near $D=6^+$ does not settle this at $D=7$.
- **The zero-temperature expansion.** The second-order estimates use the leading large-length Ansatz and the diagram rules of Section 3. The graph census and pole checks do not control corrections to that Ansatz or all possible contributions from subleading terms. The disagreement between extrapolations at $\epsilon=1$ leaves the fate of $Z^*$ at $D=7$ unresolved. The conditional boundary argument is independent of the second-order estimates.

---

## 8. Reproduction

Run `python3 verify_results.py` from the directory containing this file for a quick check using only the Python standard library and the supplied data. It tests the Section 4.1 powers against direct quadrature at $l=40,60$, reconstructs the estimates from the stored nodes, checks the discriminant of the central polynomial with rational arithmetic, and prints the derived series and low-temperature ratios. At $D=7$ it prints the log slopes for $w_1,w_2,H_{\rm AT}^2$ on three Simpson grids. At $D=8$ it checks the linear growth of $y/w^4$ with $l$. The flow constants are illustrative and are specified in the code.

With NumPy and SciPy installed, `python3 verify_kernels.py` runs the small spin-enumeration and polygon checks of Section 3.2.

For a full rerun the numerical scripts use Python, NumPy, SciPy and SymPy. The reference versions are Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and SymPy 1.14.0. Random streams use the seeds specified in each script. The following commands use one thread and write into a separate directory.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 mlayer_2loop_exact.py --outdir reproduced
python3 mlayer_2loop_mc.py --outdir reproduced
python3 mlayer_2loop_checks.py --outdir reproduced
python3 rg_flow_competition.py --outdir reproduced
python3 bethe_finiteT_dAT.py --outdir reproduced
python3 verify_results.py --data reproduced
```

| Output | Contents |
| :--- | :--- |
| `results_exact.json` | Symbolic pole relations, graph census, unit tests and Tables 3.1–3.2 |
| `results_2loop.json` | Main samples, node estimates and combined coefficients for Sections 1 and 3 |
| `results_2loop_checks.json` | Auxiliary checks for Section 3.2, including the alternative Dirichlet sample in Table 3.3 |
| `results_rg_flow.json` | BR and two-loop scans in Section 4.2 and scale factors in Section 5 |
| `results_bethe_finiteT.json` | Population dynamics results and chain estimates for Table 6.1. A `null` value for `rLA12` means that at least one of the two longitudinal/anomalous estimates is nonpositive. |

The second command reads `results_exact.json` from the same output directory, falling back to the supplied copy beside the script if needed. For a short functional test use `--smoke` with `mlayer_2loop_mc.py` and `bethe_finiteT_dAT.py`. Those runs use smaller samples and write files ending in `_smoke.json`. They do not reproduce the full tables. Running without `--outdir` writes beside the scripts.
