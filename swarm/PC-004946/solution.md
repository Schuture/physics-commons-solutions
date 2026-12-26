# PC-004946 — Two-loop lattice matching for the sextic Higgs interaction in thermal SMEFT

**Partial result.** The calculation below relates the three-dimensional $\overline{\mathrm{MS}}$ couplings to parameters of the lattice action. It addresses a prerequisite for testing $B_0+B_1$ using the same theory at the same temperature. The perturbative benchmarks in Section 5 contain no lattice measurement of nucleation suppression. The continuum-extrapolated comparison remains open, as do the statistical and dynamical prefactors needed for a physical rate per unit time and volume.

## 1. Matching through two loops

### Conventions

After integrating out the temporal gauge fields, take a single Higgs doublet with

$$
V_0=m_3^2|\Phi|^2+\lambda_3|\Phi|^4+c_{6,3}|\Phi|^6,\qquad
|\Phi|^2=\tfrac12\sum_{i=0}^3\phi_i^2,\qquad
D_i=\partial_i+i g_3\tfrac{\sigma^a}{2}A_i^a+i\tfrac{g_3'}{2}B_i .
$$

Use the Wilson $\mathrm{SU}(2)$ gauge action, the $\mathrm{U}(1)$ plaquette with parameter $\gamma$ and the nearest-neighbour scalar action of [Laine and Rajantie, Sec. 5.2](https://arxiv.org/pdf/hep-lat/9705003#page=11), adding the local sextic. Here $\gamma=1$ gives the compact choice used for the numerical mass check and $\gamma\to\infty$ the non-compact limit. The matching calculation uses Feynman gauge. The mass sign agrees with [Chala, Dashko and Guedes](https://arxiv.org/pdf/2510.26878) and is opposite to the sign in the benchmark script's potential $-m^2|\Phi|^2+\cdots$.

Write $\lambda=\lambda_3(\mu)$, $c=c_{6,3}(\mu)$ and define

$$
I=I_a(0)=\frac{\Sigma}{4\pi a},\quad L=\ln\frac{6}{a\mu}+\zeta,\quad
D=\frac{\Sigma^2}{4}-\delta,\quad F=16\pi^2,\quad
A=9g_3^2+3g_3'^2 .
$$

We use $\Sigma=3.175911535625$, $\zeta=0.08849(1)$, $\delta=1.942130(1)$, $\rho=-0.313964(1)$, $\kappa_1=0.958382(1)$ and $\kappa_4=1.204295(1)$ from [Laine and Rajantie, Appendix D](https://arxiv.org/pdf/hep-lat/9705003). Thus $I\simeq0.25273101/a$ and $D\simeq0.579474$.

### Matching prescription

The following order of evaluation keeps the bare couplings in the indicated tadpoles. It retains selected higher-order terms when used without re-expansion. Only contributions that survive as $a\to0$ at the stated loop orders are included.

1. **Field normalization.** The sextic gives no wave-function counterterm through two loops. For a connected two-point graph at zero background the loop count is $\frac12\sum_v(n_v-2)$, where $n_v$ is the valence of vertex $v$. A sextic alone uses two loops and gives a momentum-independent double tadpole.

2. **Sextic coupling.**

   $$
   c_{6,L}=c+\frac{204c^2}{F}L .
   $$

3. **Quartic coupling.**

   $$
   \lambda_L=\lambda-12c_{6,L}I+\delta\lambda^{(2)},\qquad
   \delta\lambda^{(2)}=-\frac{c}{F}\left[(2A-96\lambda)L+2AD\right].
   $$

4. **Mass parameter.** Evaluate the known super-renormalizable two-loop mass term $R$ with the **renormalized quartic $\lambda_3(\mu)$** in both its logarithmic and finite parts. In this mass relation, **$\lambda_L$ enters only the $I$ term and $c_{6,L}$ only the $I^2$ term**. Item 3 already accounts for the dependence of $\lambda_L$ on $c_{6,L}$.

   $$
   m_L^2=m_3^2(\mu)-\left(\tfrac32g_3^2+\tfrac12g_3'^2+6\lambda_L\right)I
         -36c_{6,L}I^2+R\big(\lambda_3(\mu)\big).
   $$

   Here $R(t)=\delta m_{\rm sr}^{2,(2)}(t)$ is **only the two-loop part** of [Laine and Rajantie, Eqs. (33)–(34)](https://arxiv.org/pdf/hep-lat/9705003#page=12),

   $$
   \begin{aligned}
   R(t)&=-\frac{(P+A t-12t^2)L+K+A tD}{F},\\
   P&=\tfrac{51}{16}g_3^4-\tfrac98g_3^2g_3'^2-\tfrac5{16}g_3'^4,\\
   K&\simeq4.9941g_3^4-0.88600g_3^2g_3'^2+
     (0.00932+1.66290/\gamma^2)g_3'^4 .
   \end{aligned}
   $$

   The cited theory has $c=0$. The choice of quartic when $c\ne0$ is part of the prescription here. The script evaluates $K$ from the lattice constants in Eq. (33), and $A t D\simeq(5.2153g_3^2+1.7384g_3'^2)t$.

At **strict two-loop order**, inserting only the one-loop quartic shift in the mass tadpole yields

$$
m_L^2=m_3^2(\mu)-\left(A/6+6\lambda\right)I
       +36c I^2+R(\lambda)+O(\hbar^3).
$$

The coefficient is $(-6)(-12)-36=+36$, or $+2.299427\,c/a^2$ for the whole sextic term. For $c=0$ the expression reduces to Eq. (33) of Laine and Rajantie. Since $R$ starts at two loops and $\lambda_L-\lambda$ at one, inserting $\lambda_L$ into $R$ would first change the result at **three** loops.

### Scale check for the mass

Keep $a,g_3^2,g_3'^2$ fixed and let a dot denote the total derivative with respect to $\ln\mu$. Use the running at the orders considered here,

$$
\dot L=-1,\quad
\beta_c=204c^2/F,\quad
\beta_\lambda=-c(2A-96\lambda)/F,\quad
\beta_{m_3^2}=-(P+A\lambda-12\lambda^2)/F .
$$

The explicit $L$ in $R(\lambda)$ cancels $\beta_{m_3^2}$ at $c=0$. To isolate the $c/a$ contribution, collect terms proportional to $cI$. The running of $c$ starts at $c^2$, and $R(\lambda)$ contains no $I$. The only candidate is therefore

$$
\left.\dot m_L^2\right|_{cI}
=-6I\left[\beta_\lambda+\frac{c}{F}(2A-96\lambda)\right]=0 .
$$

The second term in brackets comes from differentiating $\delta\lambda^{(2)}$ in item 3.

For a control, **change only** the argument of $R$ in item 4. The difference, control minus prescribed mass, is

$$
\Delta=R(\lambda_L)-R(\lambda)
=-\frac{\lambda_L-\lambda}{F}
 \left\{\left[A-12(\lambda_L+\lambda)\right]L+AD\right\}.
$$

To order $cI$, $\lambda_L-\lambda$ contributes $-12cI$. Consequently

$$
\left.\Delta\right|_{cI}=\frac{12cI}{F}\big[(A-24\lambda)L+AD\big],
\qquad
\left.\dot\Delta\right|_{cI}=-\frac{12cI}{F}(A-24\lambda).
$$

The latter is the uncancelled scale dependence in the control. At this order the derivative tests the coefficient of $L$ alone. The numerical comparison in Section 4 also tests the finite part. Neither check fixes the remaining higher-loop mass terms.

### Origin of the sextic terms

Write $\phi_0=v+h$ and denote derivatives of $V_0$ at this background by $V_{i_1\cdots i_n}$. The radial and three transverse eigenvalues of the **potential** Hessian are

$$
M_{\rm rad}^2=m_3^2+3\lambda v^2+\tfrac{15}{4}c v^4,\qquad
M_G^2=m_3^2+\lambda v^2+\tfrac34 c v^4 .
$$

Their sum $4m_3^2+6\lambda v^2+6cv^4$ multiplies $I/2$ in the one-loop scalar potential difference. Cancelling the $v^2$ and $v^4$ pieces gives $-6\lambda I$ and $-12cI$ in the mass and quartic.

At two loops the scalar figure-eight contributes $\sum_{ij}V_{iijj}I^2/8=(6\lambda+18cv^2)I^2$. The one-loop scalar counterterm insertion contributes $-(12\lambda+36cv^2)I^2$. The terms with one factor $I$ and one mass-dependent tadpole remainder cancel for each scalar. Cancelling the net $-18cv^2 I^2$ gives the $+36cI^2$ mass term in the strict expansion. The scalar sunset difference is

$$
-\frac{L}{12F}\sum_{ijk} V_{ijk}^2
=-\frac{L}{F}\left(6\lambda^2v^2+24c\lambda v^4+\tfrac{51}{2}c^2v^6\right).
$$

The opposite coefficients in the potential, with the $1/2,1/4,1/8$ normalizations, account for the $12\lambda^2,96c\lambda,204c^2$ terms multiplying $L/F$.

The sextic creates no gauge vertex. At order $c g_3^2$ or $c g_3'^2$ the local gauge contribution comes from the scalar mass dependence of the gauge–scalar seagull and sunset. With the couplings included in the real antisymmetric generators $T_b$, write $-\sum_b T_b^2=C\,\mathbf 1_4$. For each scalar $i$ the coefficients of $C I [I_a(m_i)-I]$ from the seagull, sunset and one-loop gauge mass insertion are $3/2,-1/2,-1$, respectively. For example, the sunset integral contains the products $2I_i I_T+2I_j I_T-I_i I_j$ with weight $-1/4$ per ordered scalar pair, where $I_k=I_a(m_k)$ and $T$ denotes the vector. Summing both scalar positions gives $-(2+2-1-1)/4=-1/2$. The gauge mass insertion is $-(A/6)I=-2CI$ in the scalar Hessian, with weight $1/2$.

After this cancellation the local scalar-mass coefficient of the seagull is $\Sigma^2/4$ and the sunset gives $L-\delta$, in units of $C/F$. See [Laine, Eqs. (57), (63) and (68)](https://arxiv.org/pdf/hep-lat/9504001#page=12) for the $\mathrm{SU}(2)$ reduction. Thus

$$
C=\tfrac34g_3^2+\tfrac14g_3'^2=A/12,\qquad
\left.\Delta V_{\rm gauge}\right|_{\lambda,c}
=\frac{C}{F}(6\lambda v^2+6cv^4)(L+D).
$$

This reproduces $-A\lambda(L+D)/F$ in the mass and gives $-2Ac(L+D)/F$ in the quartic.

[The symbolic calculation](derive_and_verify_counterterms.py) checks these contractions, the $O(4)$ normal-ordering coefficient, the loop expansion and the scale derivatives. [The FFT calculation](verify_lattice_integrals_fft.py) tests the lattice integrals separately. With generic unequal dimensionless masses $0.17,0.23,0.29$ at $N=48$ the seagull and sunset trigonometric identities agree to within $10^{-13}$. The $N=64$ finite-difference check fits a quadratic to four masses with $m_b/m_a=0.85$ and $m_T/m_a=1.35$. The extrapolated $\Sigma^2/4$ and $\delta$ are $2.5263$ and $1.9466$, giving $D_{\rm fit}=0.5797$ versus $0.5795$ from the tabulated constants. The fitted combination benefits from cancellation. These fixed-volume fits are numerical checks, and the matching uses the published constants. The raw results are in [lattice_fft_results.json](lattice_fft_results.json).

## 2. Hypercharge sign in the quartic

The gauge contraction above fixes the relative sign of the two gauge terms in $\beta_\lambda$. The $\mathrm{SU}(2)$ sextic contribution in [Chala, Dashko and Guedes, Eq. (6)](https://arxiv.org/pdf/2510.26878#page=4) is $-18c g_3^2$ in their pole normalization. [Equation (B2)](https://arxiv.org/pdf/2510.26878#page=11) prints $+6c g_3'^2$. The same scalar mass insertion is weighted by $3g_3^2/4$ and $g_3'^2/4$ for the two groups. This yields **$-6c g_3'^2$** for the hypercharge term, the sign used in Section 1. The known mass terms $-9\lambda g_3^2$ and $-3\lambda g_3'^2$ check the relative sign and normalization. For the analogous insertion of $c_8|\Phi|^8$, the script obtains $-(30g_3^2+10g_3'^2)c_8$ in the sextic counterterm, also differing in the Abelian sign from Eq. (B2). The matching and benchmarks set $c_8=0$.

## 3. Higher-order terms and limitations

Since $c$ is dimensionless in three dimensions, the two-loop matching leaves higher-loop sensitivity to the cutoff. In particular, inserting $\delta\lambda^{(2)}$ from item 3 in the $I$ term of item 4 generates the factorizable contribution

$$
-6 I\delta\lambda^{(2)}=\frac{6cI}{F}\left[(2A-96\lambda)L+2AD\right].
$$

The $L$ term supplies the scale cancellation in Section 1. It is **already included** when using $\lambda_L$ in that tadpole. The $I^2$ term likewise uses $c_{6,L}$ from item 2. The prescription keeps $R$ evaluated at $\lambda_3(\mu)$ throughout.

A separate three-loop scalar diagram has four propagators between two vertices (the basketball). Write $B_3=a^4\sum_x G(x)^4$ for its **dimensionless** lattice sum, with $G$ the scalar propagator of mass dimension one. The dimensionful integral is $B_3/a$. Contracting the two fourth derivatives of the interaction with factors $-1/24$ for unlike vertices and $-1/48$ for identical ones gives the counterterm contributions

$$
\delta m^2_{\rm bsk}=72c\lambda B_3/a,\qquad
\delta\lambda_{\rm bsk}=324c^2 B_3/a .
$$

The following sums use periodic boxes in lattice units with the massless zero mode omitted.

| Lattice $N$ (massless periodic) | $B_3$ | $G(0)^4$ | $B_3 - G(0)^4$ |
|---:|---:|---:|---:|
| 32 | 0.0040127 | 0.0036430 | 0.0003698 |
| 48 | 0.0042330 | 0.0037844 | 0.0004485 |
| 64 | 0.0043539 | 0.0038567 | 0.0004972 |
| 80 | 0.0044312 | 0.0039006 | 0.0005306 |
| 96 | 0.0044852 | 0.0039300 | 0.0005552 |

A separate fit on $N=96$ uses six nonzero masses $z=ma$ from $0.08$ to $0.25$ and the basis $1,z\ln z,z$. The intercept is $0.00482361$ and the $z\ln z$ coefficient is $0.001967$ (long-distance estimate $4/(64\pi^3)=0.002016$). Section 4 uses the rounded intercept $B_3=0.004824$. This is a finite-box estimate without a controlled infinite-volume error.

The scalar diagram is displayed separately from the prescription in Section 1. Other contributions, including three-loop gauge–sextic terms of order $c g_3^2/a$ and $c g_3'^2/a$ and four-loop terms of order $c^2/a^2$, are outside the calculation. The scale cancellation alone gives no bound on their coefficients.

## 4. Mass prescription at the benchmark

Use the original counterterm table's fixed inputs for $\Lambda=670$ GeV, $T=89.65$ GeV, with $\mu=g_3^2$,

$$
x=-\lambda_3(\mu)/g_3^2=0.1561,\qquad
y=m_3^2(\mu)/g_3^4=0.2371,\qquad
x'=g_3'^2/g_3^2=0.3097,\qquad c=0.01465.
$$

The temperature and $\Lambda$ identify the original example. The test holds the four **3D inputs** above fixed to isolate the change in the mass prescription. Section 5 corrects a separate step in the four-dimensional input matching and gives different 3D parameters at those labels. In particular, the $x$ and $y$ used here are the original table's values.

At $ag_3^2=0.25$, the inputs give $I/g_3^2=1.01092404$, $L=3.26654383$ and $c_{6,L}=0.01555568$. To reproduce the substitution test, use the **full** item 3 expression for $\lambda_L$ in both calculations. In particular it includes $-12(c_{6,L}-c)I/g_3^2=-0.01098687$ in addition to the strict one- and two-loop quartic shifts. This gives $\lambda_L/g_3^2=-0.35643409$.

With $\gamma=1$, varying just the argument of $R$ gives the following values. The digits shown allow the calculation at fixed inputs to be checked.

| Argument of the known two-loop term | $R/g_3^4$ | $m_L^2/g_3^4$ | $cI$ part of $(d m_L^2/d\ln\mu)/g_3^4$ |
|---|---:|---:|---:|
| $\lambda_3(\mu)$ (prescription) | $-0.04521449$ | $0.10861835$ | $0$ |
| $\lambda_L$ (control only) | $+0.02871885$ | $0.18255169$ | $-0.01539079$ |

Thus $\Delta/g_3^4=+0.07393334$, or **$+31.18\%$ of $y$**, for the full substitution of item 3 into $R$. The $L$ and finite parts contribute $+0.06663408$ and $+0.00729926$, respectively. The pure gauge polynomial $K$ cancels. The term proportional to $cI$ alone gives $+0.05675001$, or $+23.94\%$ of $y$. The larger figure includes higher powers from the unexpanded expressions. These are shifts in a bare mass parameter, with the renormalized $y$ fixed. Neither percentage measures an error in the bounce exponent.

Run [derive_and_verify_counterterms.py](derive_and_verify_counterterms.py) to reproduce the symbolic projections and the numerical test (see `mass_rg_check` and `mass_prescription_check` in [counterterm_results.json](counterterm_results.json)). The script checks the mass subtraction against the factored difference in Section 1.

[An independent numerical check](verify_mass_prescription.py) evaluates Eq. (33) directly in decimal arithmetic. It extracts the $cI$ contribution to the scale derivative by symmetric differences in $\ln\mu$ and in two auxiliary multipliers of $c$ and $I$. The latter vary the explicit powers while keeping $a$ fixed in $L$.

### Counterterm hierarchy

The entries below are individual contributions in units of $g_3^2$ for the quartic and $g_3^4$ for the mass. Split $\delta\lambda^{(2)}$ into the pieces proportional to $L$ and $D$ in item 3. The three-loop $L$ contribution to the mass comes from $-6 I\delta\lambda^{(2)}$ in the **prescribed** tadpole. Its $27.0\%$ entry and the $31.18\%$ substitution test compare different quantities. The last column estimates the separate basketball diagram in Section 3. Mass percentages in parentheses are relative to $y$.

| $ag_3^2$ | $-12cI$ | $\delta\lambda^{(2)}$ from $L$ | $\delta\lambda^{(2)}$ from $D$ | $(c_{6,L}-c)/c$ | $36c I^2$ | Mass from $L$ at three loops | $\delta m^2_{\rm bsk}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.125 | $-0.35544$ | $-0.012800$ | $-0.001068$ | $+7.494\%$ | $+2.1559$ | $+0.15528$ ($+65.5\%$) | $-0.00635$ ($-2.68\%$) |
| 0.250 | $-0.17772$ | $-0.010559$ | $-0.001068$ | $+6.182\%$ | $+0.5390$ | $+0.06405$ ($+27.0\%$) | $-0.00318$ ($-1.34\%$) |
| 0.350 | $-0.12694$ | $-0.009472$ | $-0.001068$ | $+5.545\%$ | $+0.2750$ | $+0.04104$ ($+17.3\%$) | $-0.00227$ ($-0.96\%$) |
| 0.500 | $-0.08886$ | $-0.008319$ | $-0.001068$ | $+4.870\%$ | $+0.1347$ | $+0.02523$ ($+10.6\%$) | $-0.00159$ ($-0.67\%$) |

## 5. Perturbative benchmarks and the open test

[The benchmark script](smeft_benchmarks.py) uses tree-level four-dimensional input matching, the dimensional-reduction expressions of [Liu, Qin and Bian, Appendix A.2](https://arxiv.org/pdf/2601.05793#page=31), and the perturbative bounce prescription of [Liu, Qin and Bian](https://arxiv.org/pdf/2512.05565). The four-dimensional scale is $\bar\mu=T$ and the three-dimensional scale is $\bar\mu_3=g^2 T$, where $g$ is the input four-dimensional gauge coupling. The examples assume that the temporal gauge fields can be integrated out. They omit one-loop pole matching of the four-dimensional inputs.

**Correction to the benchmark inputs.** In the last term of [Eq. (A.21)](https://arxiv.org/pdf/2601.05793#page=33), $-12T c_6 L_b\mu_h^2/(4\pi)^2$, the original script inserted the squared pole mass $M_h^2$. Here $c_6=\Lambda^{-2}$ is four-dimensional and $L_b=2\ln(\bar\mu/T)-2[\ln(4\pi)-\gamma_E]$. The cited matching formulas use the coefficient of $+H^\dagger H$ in the potential,

$$
\mu_h^2=-m_{\rm 4D}^2=-\tfrac12 M_h^2+\tfrac34 c_6 v_0^4,
$$

where $v_0$ is the tree-level vacuum expectation value. See [Croon et al., Eq. (A.14)](https://arxiv.org/pdf/2009.10080#page=50) and [Eq. (B.76)](https://arxiv.org/pdf/2009.10080#page=78), also [Qin and Bian, Eqs. (A7) and (B6)](https://arxiv.org/pdf/2407.01981#page=20). The table below uses this coefficient. This correction changes the matched quartic and leaves the 3D mass in this script unchanged.

For the radial leading-order profile $\phi_b$, with $\phi_b'(0)=0$ and $\phi_b(\infty)=0$, the script integrates

$$
\begin{aligned}
B_0 &=4\pi\int_0^\infty r^2 dr\left[\tfrac12(\phi_b')^2+V_{\rm LO}(\phi_b)-V_{\rm LO}(0)\right],\\
B_1 &=4\pi\int_0^\infty r^2 dr\left[\tfrac12 Z_{\rm NLO}(\phi_b)(\phi_b')^2+V_{\rm NLO}(\phi_b)-V_{\rm NLO}(0)\right].
\end{aligned}
$$

The wave-function term in $B_1$ is a continuum correction distinct from lattice field matching in Section 1. $\Lambda$ and $T$ are in GeV. The last column is a sensitivity check with $g_3'$ set to zero **after** matching and all other 3D parameters held fixed.

| $\Lambda$ | $T$ | $x$ | $y$ | $c_{6,3}$ | $B_0$ | $B_1$ | $B_0+B_1$ | $B_0+B_1$ at $g_3'=0$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 570 | 58.88 | 0.3784 | 2.4207 | 0.00712 | 148.6 | $-30.4$ | 118.3 | 122.0 |
| 600 | 71.19 | 0.3093 | 1.1498 | 0.01031 | 119.0 | $-32.2$ | 86.8 | 91.2 |
| 670 | 93.65 | 0.1808 | 0.3487 | 0.01610 | 116.0 | $-44.6$ | 71.5 | 81.8 |
| 670 | 89.65 | 0.1849 | 0.2370 | 0.01465 | 58.6 | $-28.0$ | 30.6 | 34.7 |
| 700 | 96.84 | 0.1417 | 0.1416 | 0.01618 | 51.9 | $-29.0$ | 22.9 | 28.0 |

Each column is rounded separately. Shooting and profile integration use the same step, $0.01$ in $r\sqrt{V_{\rm LO}''(0)}$. At $(670,89.65)$ the corrected $x=0.18492903$ and $y=0.23704193$ give $B_0+B_1=30.5952$. Common steps of $0.02$ and $0.005$ give $30.5952$ and $30.5950$, respectively. The step variation is a numerical check, with no estimate of perturbative uncertainty.

To separate the two changes, the script also reproduces the original input at that point. Using $M_h^2$ in Eq. (A.21) gives $x=0.15609297$ and $B_0+B_1=44.8290$ at the same step of $0.01$. Keeping that input and restoring the original shooting and integration steps of $0.02$ and $0.005$ gives $44.8527$. See `quartic_input_check` and `common_step_check` in the [benchmark data](smeft_benchmark_results.json). The file also contains scale estimates and illustrative sweep times based on an assumed cost per site. These do not establish a total computational cost.

A test of the perturbative prediction requires lattice measurements of the same $\mathrm{SU}(2)\times\mathrm{U}(1)$ theory with the sextic interaction, at matched parameters and temperatures in the first-order regime. The lattice suppression must be extrapolated to the continuum with volume effects and matching uncertainties controlled. A rate comparison also requires a consistent separation of the exponential and the statistical and real-time dynamical prefactors. The mass check in Section 4 and the perturbative estimates above leave this accuracy question open.

See [README.md](README.md) for reproduction commands.
