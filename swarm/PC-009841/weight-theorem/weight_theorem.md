# Local weights below the curve

**Threshold Gaussian boson sampling**  
From a fitted field to the joint absolute error of a local query

The fixed-record calculation uses a free Haar rotation. A separate integral with a real Jacobian accounts for the dependence of the selected record on that rotation. The final bound sums over every mask and photon count, including zeros. The local estimate starts with high-precision internal readings.

## Contents

1. [Standing assumptions and notation](#sec1)
2. [Local weight theorem below the curve](#sec2)
3. [Ordered list of results](#sec3)
4. [Order of choices](#sec4)
5. [Likelihood and inverse estimates](#sec5)
6. [Obtaining a pilot from the circuit and the bits](#sec6)
7. [The fields, the two occupation windows and the reference scale](#sec7)
8. [Plane, spin and moment estimates](#sec8)
9. [Rectangular harmonics and the two cutoffs](#sec9)
10. [Evaluating one fixed record in polynomial bit cost](#sec10)
11. [Integrating over roots and removing the windows](#sec11)
12. [Certification and the final comparison to physical probabilities](#sec12)
13. [Uniformity and the local sampling interface](#sec13)
14. [What is checked by computer and how to rerun it](#sec14)

**Source edition**  
Chen and Qian, manuscript and Supplemental Material supplied with the repaired theorem, January 1, 2027. The linked list gives the argument in dependency order. The detailed entries reproduce and rearrange the relevant proofs with their original result identifiers, formulas and equation numbers. Source locations refer to the manuscript and supplement TeX files unless otherwise indicated.

<a id="sec1"></a>

## 1. Standing assumptions and notation

This is the local weight calculation in Yixiong Chen and Qingyun Qian, *Polynomial-time classical simulation of lossless Gaussian boson sampling with threshold detectors*. It follows the sampled, fixed-power implementation with eight formal variables in W11. Entry 30 also records the optional five-variable identity (S72). The deterministic quadrature and precision variants W11a and W11b (`sm_cost.tex:lem:w2quad, lem:w2bits`) are separate refinements. The central issue is that the circuit which determines a fit also supplies the rotation used to evaluate it. The theorem gives the error before and after this selection.

### Model and data

◦ `main.tex:sec:result, eq:state (1), eq:params (2), sec:input, eq:transition-intro (6)`  
◦ `app_closed.tex:app:closed, A.1`  
◦ `app_transfer.tex:sec:Kinputs, M.1`

All logarithms are natural except when a base is shown. The symbol $\mathbf{1}$ denotes an indicator. Superscript $T$ means transpose, $\dagger$ adjoint and an overbar entrywise conjugation on vectors or matrices. Let $m$ be the number of modes and $k$ the number of squeezed inputs. Fix the limiting filling $0<\alpha\le1$ and the mean $0<\nu=\sinh^2 r<\infty$ at common strength $r$ on each of the first $k$ modes. The rest are vacuum. Put

$$
\lambda=\tanh r=\sqrt{\nu/(1+\nu)},\quad
\rho=\alpha\nu,\quad d=(1+\rho)^{-1},\quad p=1-d,\quad
\beta=(1+(2-\alpha)\nu)d^2,\quad
1-\beta=\nu[\alpha(3+\rho)-2]d^2 .
$$

Throughout, $\alpha(3+\rho)<2$, or $\beta>1$. Thus $\alpha<2/3$. At the fixed point take integral $k$ with $|k-\alpha m|\le2$, including $k=\lceil\alpha m\rceil$. Eventually $k\ge3$ and $m-k\ge2$. For sequences use $(\alpha_m,\nu_m)=(k/m,\nu_m)\to(\alpha,\nu)$. Finite-model coefficients, exponents and centers always use the actual ratios and mean, e.g. $d_m=(1+\alpha_m\nu_m)^{-1}$. The same letters without subscripts denote their limits in limiting statements. Call such a strict point informative. Fixed errors are positive constants independent of size. Strict margins are chosen at an interior point. No uniformity up to the curve is required.

Let $U$ be a lossless passive unitary, drawn once from normalized Haar measure on $\mathrm U(m)$. Write $R$ for its first $k$ columns and $q_{\rm pair}=\lambda^2$ for the input pair parameter. Use a Fock space with vacuum $|0\rangle$, creation $a_i^\dagger$ and annihilation $a_i$, represented by multiplication and differentiation on polynomials with squared monomial norms $\prod_i n_i!$. Inner products are linear in the second argument. Total $n$ gives $\operatorname{Sym}^n\mathbb{C}^m$, with $\Gamma(U)$ induced by the column action on the variables. Write $D_n(b)=\binom{b+n-1}n$ for its dimension in $b$ modes, $D_{-1}(b)=0$, $D_n(0)=\mathbf{1}_{\{n=0\}}$, $(x)_j=\prod_{l=0}^{j-1}(x+l)$. Use the positive pair phase and the normalized state

$$
|\Psi_U\rangle=(1+\nu)^{-k/4}
\exp\left(\frac{\lambda}{2}\sum_{ij}(RR^T)_{ij}a_i^\dagger a_j^\dagger\right)|0\rangle
=\sum_{n\ {\rm even}}|\Psi_n(U)\rangle .\tag{1}
$$

The component $\Psi_n$ includes its amplitude. The bit string is the mask $S\subseteq\{1,\ldots,m\}$, $S_i=\mathbf{1}_{\{i\in S\}}$, $h=|S|$. The threshold projector $\Pi_S$ selects occupations of support exactly $S$. Set

$$
P_U(n,S)=\|\Pi_S\Psi_n(U)\|^2,\qquad
P_U(S)=\sum_{n\ge0,\ n\ {\rm even}}P_U(n,S),\qquad
\overline P=\mathbb{E}_U P_U .
$$

True probability means $\mathrm{d} U\,P_U(S)$, with $n$ included by the joint law when needed. Total variation is half the $\ell^1$ distance. For masks $s,t$ write $s\sim t$ when they differ in one bit. From $s$ take an intermediate mask $t$ with probability $H(s,t)=(m\mathbf{1}_{\{s=t\}}+\mathbf{1}_{\{s\sim t\}})/(2m)$. For the local redraw from $t$ use $mP_U(t)$ and $P_U(s)$ at each one-bit neighbor $s$ of $t$ (`app_excursion.tex:thm:gap`, N1–N2). In general the two draws using weights $w$ in place of $P_U$ define $K_w$, with any probability fallback on a zero sum. Thus the mask query sums over photon totals.

### Scalar conventions for the field

◦ `app_info.tex:eq:K (E2), eq:phi (E3), eq:Ffg (E4), lem:F1`  
◦ `app_inverse.tex:sec:F9, lem:F8`  
◦ `app_transfer.tex:sec:Kinputs`

For $b,x\ge0$ put $\mathsf{D}(b,x)=(b+x)\log(b+x)-b\log b-x\log x$, $0\log0=0$. Write $D_{\rm b}(r'\|d)=r'\log(r'/d)+(1-r')\log((1-r')/(1-d))$. Define

$$
\begin{aligned}
f_0(x)&=\tfrac12\mathsf{D}(\alpha,x)-\mathsf{D}(1,x)+x\log\lambda,\\
K(z)&=z\log(1+\rho)-\tfrac\alpha2\log(1+\nu)+
\max_{x\ge0}\{f_0(x)+\mathsf{D}(1-z,x)\},\quad 0\le z\le1,\\
\phi(u')&=\int_0^\infty e^{-s}D_{\rm b}(d e^{u'}e^{-(e^{u'}-1)s}\|d)\,\mathrm{d} s,\quad 0\le u'\le-\log d .
\end{aligned}
$$

Use the unique positive solution $z$ of $z=\phi'(K'(z))$ in $(0,1)$, justified in entry 03. Put

$$
\gamma=e^{-K'(z)},\quad q=1-\gamma,\quad c=1-z,\quad
t=d/\gamma,\quad a_0=1-t,\quad u=a_0/t,\quad \ell=q/\gamma,\quad
x_\circ=cu,\qquad \mu_*=\rho-x_\circ .
$$

Here $0<q<p$, $0<a_0<p<\lambda$ and $x_\circ,\mu_*>0$. Use $\mathcal I=K(z)-zK'(z)+\phi(-\log\gamma)$ and independent reference bits $P_{\rm ref}$ with dark parameter $d_m$. The target for a single scaled field and bit is $w_i\sim\mathcal{CN}(0,q)$, with density $(\pi q)^{-1}\exp(-|w_i|^2/q)$ and conditional dark probability $t e^{-|w_i|^2/\gamma}$. Its marginal dark probability is $t/(1+q/\gamma)=d$. A standard circular normal has complex variance one. Use the actual target in the finite equations. The auxiliary prefixes and heterodyne observations in the proof are defined in entries 02 and 10.

### Root and record

◦ `main.tex:eq:field-main (12)`  
◦ `app_weight.tex:lem:W1, eq:xmu (I3), int:record, eq:align (I5), eq:Wstar (I11)`  
◦ `app_transfer.tex:sec:Kinputs`

Use Euclidean and induced operator norms, $\|\cdot\|_F$ for Frobenius norm, $[a,b]=a^\dagger b/m$ and $\|a\|_m^2=[a,a]$. Real maps on complex vectors use two real coordinates per site with real inner product $\operatorname{Re} a^\dagger b$. Set $\mathcal K b=\lambda RR^T\bar b$, with input quadrature eigenvalues $s=\lambda,-\lambda,0$ on active real, active imaginary and inactive coordinates. At the center use $C_s=d/(1-s)$ with weights $\alpha/2,\alpha/2,1-\alpha$ on these values of $s$. Brackets $\langle\cdot\rangle$ for lists denote this average or its actual finite trace version in entry 04. In particular $\langle C\rangle=1$ by $1/(1-\lambda^2)=1+\nu$. The Husimi or heterodyne observation is the coherent vector measurement specified in entry 02. Let $w\in\mathbb{C}^m$ be a proposed scaled field. Use $v$ for a trial in a small fixed interval about $a_0$ and keep $c$ fixed when varying $v$.
Define

$$
\begin{aligned}
t_v&=1-v,\quad A=w/\sqrt d,\quad T_i=t_v|A_i|^2,\quad R_i=t_v e^{-T_i},\\
M_i&=\mathbf{1}_{i\in S} A_i/(1-R_i),\quad B_v=M-cA,\quad \mathcal B=\sqrt d B_v,\quad
Y=vM+t_v A,\\
L_v(s)&=(s-v)/(t_v-c(s-v)),\qquad H_v=UL_vU^\dagger,\\
F(w)&=w-H_v\mathcal B,\quad D=M'_v(A)-cI,\quad J=F'(w)=I-H_vD .
\end{aligned}
$$

$L_v$ acts on active real, active imaginary and inactive input quadratures
in the indicated order. The primes are real derivatives, and $c$ is
held fixed as $v$ varies. The denominators stay positive on a compact
trial interval. Multiplication by $t_v I-c(\mathcal K-vI)$ shows
$F=0$ iff $\mathcal K M=Y$. At a root put

$$
\mu=[M,Y],\qquad
x=\frac{1}{m}\sum_{i\in S}\frac v{t_v}
\left(\frac1{1-R_i}-\frac{T_iR_i}{(1-R_i)^2}\right).
$$

Both are real. Their target limits are $\mu_*=\rho-x_\circ>0$ and $x_\circ>0$.
For $P_i=R_i$ on dark and $1-R_i$ on click the reference weight is

$$
\frac{\log W_*}{m}=-\frac{k}{2m}\log(1+\nu)+f_0(x)-x\log v
-\mu+v[M,M]+t_v[A,A]+\frac1m\sum_i\log(P_i/t_v).
$$

On the dark sites $t_v|A_i|^2+\log(P_i/t_v)=0$, giving the form of $W_*$ in (I11). In a finite $f_0$ use $\alpha_m$ in place of $\alpha$. The limiting filter also has the form $L_{a_0}(s)=(C_s-\gamma)/(zC_s+c\gamma)$ by substituting $t=d/\gamma$ and $z=1-c$. At a root the response on a dark mode vanishes, and $M^\dagger A$ is real and nonnegative.
A regular root has $\det_{\mathbb{R}}J\ne0$. Its incidence coordinates are
$(U,S,w)$ at fixed $v$. On this set $\mathcal R_v$ integrates by
$\mathrm{d} U$ and sums over masks and all regular roots. For fixed $U,S$ the
regular roots are isolated, hence countable. The local graphs of roots
over $U$ form a countable atlas by second countability. Restrictions and
sums can be made measurable by disjoint chart partitions.
At a root $Y'=U^\dagger\mathcal B$ satisfies $UL_vY'=w$. Call
$(S,w,Y')$ a base. The complex span of the two real active lists
of $Y'$ and its inactive vector is the input triple. Its image is
$P_0\mathbb{C}^m$, with projection $P_0$ and complement $Q_0=I-P_0$.
Let $P_I$ project onto the rotated inactive input space, $P_d$ onto
dark coordinates, $Z=P_I M$, $V_d=P_d A$.
Take $e_1,e_2,e_3$ by orthonormalizing $A,M,Z$ with positive pivots,
and put $P_3=e_3e_3^\dagger$. These span the triple since
$\sqrt d U^\dagger M=(I+cL_v)Y'$ with positive multipliers,
and $M-Z,Y$ span the two active images. The length conditions proved
below ensure all the necessary pivots. The first two matched images
are fixed by the base. The image $b=e_3$ of the remaining input line,
with phase fixed by the residual in this orthogonalization, completes
a *record*. Thus a record determines both frames. The last
identification $V$ between complementary spaces has dimension $m-3$.

A base test to tolerance $e$ requires $|v-{a_0}|\le e$ and that the empirical
law of $(w_i,S_i)$ be within $e$ of the target in bounded Lipschitz
distance and second moment. The metric tests real functions of supremum
norm and Lipschitz constant at most one, with the bit a discrete
coordinate. The separate image test uses $(w_i,S_i,\sqrt m\, b_i)$
with target extended by an independent standard circular normal, and
again tests second moments. Alignment is
$|\log v-f_0'(x)|\le C_{\rm al}/m$ at the actual $k/m$, for a fixed
$C_{\rm al}>0$. We call the record admissible if the specified base
and image tests and alignment hold. These conditions depend only on the record before the choice of $V$.
Fixed test errors will be shrunk in a specified order. When they tend
to zero and $m\to\infty$, expectations of continuous tests of at most
quadratic growth converge. Indeed truncate the squared norm at a fixed
height, use weak convergence and subtract from the second moment to
control the excess, then double the truncation height to control the
tail. In particular a finite list of strict consequences holds at
sufficiently small fixed errors for all sufficiently large $m$, by
contradiction along sequences. The order of limits is essential here. Fix the requested error before choosing the tolerance.
The input and image frames can also be expressed by normalizing the real and imaginary active parts and the inactive part of $U^\dagger M$ separately, and taking their images $f_1,f_2,f_3$. These have the same complex span as the $e_i$ by the positive sector multipliers above. The unconditioned last rotation $V$ at fixed record has Haar law in the reference calculation. A root chosen using $U,S$ will be handled by integration over all regular roots. Only the base, image and alignment are required in a fixed-record estimate. Stability tests on the completion are separate. Whenever the triple is used, the normalized Gram pivots have positive lower bounds from the base test and the field equation (entries 06 and 17). Regularity alone would not give these bounds.

### Window and pin

◦ `app_weight.tex:eq:split2 (I8), lem:W2, lem:W3`  
◦ `app_transfer.tex:sec:Kinputs, sec:Kpin`  
◦ `sm_transfer.tex:sm:K1470`

Use $N_{123}=\mathrm{d}\Gamma(P_0)$ and $N_3=\mathrm{d}\Gamma(P_3)$,
where $\mathrm{d}\Gamma(E)=\sum E_{ij}a_i^\dagger a_j$. Insert
$W=w_{123}(N_{123}/m)w_3(N_3/m)$ immediately to the right of $\Pi_S$.
The smooth windows take values in $[0,1]$, equal one within
$\epsilon_L/2,\epsilon_3/2$ of $\mu,0$ respectively and zero outside
$\epsilon_L,\epsilon_3$. Take the second width small first, then the first,
as in W2. Let $\mathfrak T$ be the integer band
$|n-k\nu|\le\sqrt m\log m$ or one of the bands obtained by changing
either integer endpoint by at most one. Intersect with the nonnegative
even integers after making this choice. For each band use

$$
P_{{\rm w},n}=\mathbf{1}_{\mathfrak T}(n)\|\Pi_S W\Psi_n\|^2,\qquad
{P_{\mathrm{w}}}=\sum_n P_{{\rm w},n},\qquad {P_{\mathrm{pin}}}=\|\Pi_S W\Psi_{n_b}\|^2 .
$$

Here $n_b$ is the sum of the two nearest even integers to $mx,m\mu$
(ties rounded down as in W2). There is no band condition on $n_b$.
Since $P_3\le P_0$, the two window factors commute. The only contraction
used here is $\|\Pi_S W\Psi_n\|\le\|\Psi_n\|$, so ${P_{\mathrm{w}}}\le1$.
Use the smooth transition specified in entry 36. Here and below $\Pi_S W$ means first act by $W$, then detect. Split a total as $r+L$ with $r$ the residual and $L$ the matched count, both nonnegative even. The line window acts inside each matched degree. Sum the split amplitudes before squaring. In $n_b$ each rounding maps $s\ge0$ to $2\lceil(s-1)/2\rceil$. No physical count is reassigned to this pin.

### Readings, candidates and errors

◦ `main.tex:sec:input`  
◦ `app_transfer.tex:sec:Kinputs, lem:T8, lem:T9`  
◦ `app_excursion.tex:conj:E, sec:joint`

An internal reading $\mathfrak r$ consists of dyadics approximating each real component of the matrix and the real mean to absolute error at most $2^{-b(m)}$ for a prescribed polynomial $b$. The integers $m,k$ and requested mask are exact. Use the finite binary format of the paper with canonical integer fields and prescribed fractional lengths. A matrix reading can be nonunitary. The readings are common to all masks and precede the fresh evaluator coins. For the fixed-record subroutine use readings of that exact record and completion, at the corresponding polynomial precision, with two integer endpoints fixed. A trial or band can be selected from the admissible list using the readings before the weight coins.

◦ `app_transfer.tex:sec:slack, sec:Kprob, sec:thresholds, lem:T8`  
◦ `sm_transfer.tex:sm:K1880, lines 1175--1205`  
◦ `app_cost.tex:sec:w11-procedure`

A pilot is the finite prefix estimate of entries 10–14. The coarse pilot tests distance up to a global sign and the fine pilot initializes a damped solve for each tilt. A trial belongs to the equally spaced grid with $\lceil m^2(v_+-v_-)\rceil$ subintervals of a fixed short rational interval $[v_-,v_+]$ about $a_0$. At the ideal data a *geometric candidate* is a regular zero satisfying the base, inner pilot, field, frame and fixed unshifted inverse tests with the relaxed margins of entries 34 and 39. An *eligible* candidate passes the image and alignment tests too. A *pass* means a numerical attempt accepted by the search of entries 39–40. It tests the Euclidean residual, inverse bound, both pilot gaps and normalizations, coarse distance up to sign, sorted coarse masses, field norm, Gram and frame pivots, separate base and joint empirical conditions and alignment. Inconclusive attempts are rejected. Localization uses the larger pilot neighborhood and the phase tests in entry 34. It is used only in the proof. The estimator uses the accepted numerical record with the supplied circuit.

<a id="sec2"></a>

## 2. Local weight theorem below the curve

◦ `app_cost.tex:lem:W11, int:coordinate (Corollary 14)`  
◦ `app_transfer.tex:lem:T9 (Theorem 16), int:transferseq (Corollary 17)`  
◦ `main.tex:eq:mass-main (13)`  
◦ `app_excursion.tex:eq:evaluator (N4), eq:w2joint (N5)`  
◦ `app_access.tex:sec:localuniform`

**Theorem.** Fix $0<\alpha\le1$, $0<\nu<\infty$ with $\rho=\alpha\nu$ and $\alpha(3+\rho)<2$. Take $k$ integral, $|k-\alpha m|\le2$. For each fixed $B>0$ there are a polynomial internal precision, a randomized classical evaluator with a polynomial bit cap on every query and coin string, and a threshold $m_0$. They work for $m\ge m_0$ uniformly in the indicated counts. The constants can be fixed at the center, with slack, for every sequence $(k/m,\nu_m)\to(\alpha,\nu)$ eventually, hence on a neighborhood. A finite cover gives common choices of cost bounds and a program on any fixed compact subset of the strict informative region. Margins, pilot depths, the cover and the switch are existential.

**Reference estimate within the evaluator.** For any fixed $d_{\rm W}>0$, at sufficiently small fixed record tolerance the window calculation at every admissible record and each of the at most nine bands gives nonnegative dyadics $y_n$ with

$$
\sum_n y_n\le\min(1,m^{C_2}W_*),\qquad
\mathbb{E}_V\sup_{\rm readings}\sum_n\mathbb{E}_{\rm coins}|y_n-P_{{\rm w},n}|
\le m^{-d_{\rm W}}W_*,\qquad C_2=O_{\alpha,\nu}(1+d_{\rm W}).
$$

The choices precede the record and its completion. In the joint application put $C_3=3$, $D_1=\lceil B+C_3+12\rceil$, $d_{\rm W}=D_1+3$. For each supplied retained $n$ the clipped downward-rounded coordinate $z_n$ *before* rescaling obeys the same cap and $\mathbb{E}_V\sup_{\rm readings}\mathbb{E}_{\rm coins}|z_n-P_{{\rm w},n}|\le m^{-D_1-3}W_*$. Here $C_2$ can be common. The transferred vector uses the sum cap exponent $C_{\rm cap}=C_2+2$ and conditional error power $D_1$. For the scalar conditional estimate alone, take $d_{\rm W}=D_1$, sum the windowed vector and use $C_{\rm cap}=C_2$. These are estimates of squared norms.

**Window comparison.** For each trial tilt on the grid and each band, let $\Omega_{\rm loc}$ be the set of regular roots satisfying the localization tests of entry 34. With counting measure on the roots over Haar circuits and masks, entry 36 bounds the norm of the difference of the projected amplitudes through $Km$ by $O_{j,K}(m^{-j/4})$ in the integrated square-sum norm for each fixed word order $j$ and $K>\rho+1$. Here one first compares the windows within the band. The true tail outside the band costs less than every fixed inverse power in squared norm. This comparison is after $\Pi_S$ and at the original center. In particular for every fixed $D_0'>0$, uniformly over the trials and bands,

$$
\int_{\Omega_{\rm loc}}\left(\sum_n|P_{{\rm w},n}-P_U(n,S)|
+|{P_{\mathrm{pin}}}-P_U(n_b,S)|\right)\mathrm{d}\mathcal R_v
=O_{D_0'}(m^{-D_0'}).
$$

The second summand compares a single, possibly out-of-band coordinate. It is needed to bound the determinant-weighted integral, before applying any acceptance test to $V$ (`app_transfer.tex:lem:T7, lem:T9`).

**Physical estimate.** On a mask query choose any passing candidate and its band before the weight coins, returning zero on no acceptance. The error guarantee is uniform over measurable such selections, with a polynomially capped rule for the cost claim. The dyadic output $\widehat P_U(n,S)$ is zero off the chosen band, is nonnegative and has sum at most one for this mask. With $\widehat P_U(S)=\sum_n\widehat P_U(n,S)$,

$$
\mathbb{E}_{U\sim\mathrm{Haar}}\sup_{\mathfrak r}\sum_S\sum_{n\ge0,\ n\ {\rm even}}
\mathbb{E}_{\rm coins}|\widehat P_U(n,S)-P_U(n,S)|\ \le\ m^{-B}.\tag{N5}
$$

$$
\mathbb{E}_{U\sim\mathrm{Haar}}\sup_{\mathfrak r}\sum_S
\mathbb{E}_{\rm coins}|\widehat P_U(S)-P_U(S)|\ \le\ m^{-B}.\tag{N4}
$$

Equation (N4) is Criterion E. The sum includes masks of zero true mass. There is no conditioning on successful search. For every fixed $D>0$ the true probability that some reading gives no pass or a pass representing a nonlocalized root is $O_D(m^{-D})$. Here localization is the event of entry 34 with a single unshifted pilot witness, stable derivative and frame bounds and the prescribed phase tests. The elementary circuit tail from (N5) is $\Pr_U\{\sup_{\mathfrak r}\sum_{S,n}\mathbb{E}_{\rm coins}|\widehat P_U(n,S)-P_U(n,S)|>t'\}\le m^{-B}/t'$ for $t'>0$. Thus an exceptional fraction $\delta$ costs a factor $1/\delta$. For any allowed choice fixed before the coins, on drawing $(n,S)$ from the true law, a relative error above $t'$ at the drawn positive coordinate has joint probability at most $m^{-B}/t'$. The same statement holds for a drawn mask by (N4). These last tail statements are consequences by Markov's inequality. They give no pointwise relative guarantee on a prescribed neighbor.

**Bit cost.** For the fixed-power sampled implementation, write $R_{\rm cost}=C_R(m+1)^2$, $C_R\ge2^{16}$ as in entry 30. With the fixed site cutoff $k_0$ and inner and outer sample counts $N_i,N_o$ chosen below put

$$
S_0=\sum_{l=0}^{\min(m,k_0)}\binom ml3^l,\qquad
Z_0=(1+N_i)(1+N_o)(1+S_0).
$$

The two pilots and the guarded search over the whole grid cost $O(R_{\rm cost}^{600})$ indexed bit operations, the W11 sampled vector $O(R_{\rm cost}^{320}Z_0)$. Working values for W11 use $O(R_{\rm cost}^{20})$ bits, and $O(R_{\rm cost}^{30})$ suffices for solver working precision and internal readings. Separate polynomial scratch is allowed. Sequential scanning at most squares the indexed bounds with the paper's slack. See `sm_cost.tex:sec:w11-bits`, (S70)–(S71), and `sm_access.tex:sec:w2work, int:costs, sec:w2table`, Table S7. Both $k_0$ and the sample exponents of $m+1$ are $O_{\alpha,\nu}(1+d_{\rm W})$. Since $S_0\le(k_0+1)(3m)^{k_0}$, the bit degree in $m$ per query is $O_{\alpha,\nu}(1+B)$ at a fixed strict point.

**Use by the sampler.** With tolerance floor $\epsilon,\delta\ge c_{\rm acc}(m+1)^{-a_{\rm acc}}$, $0<\epsilon,\delta<1$, $a_{\rm acc}\ge0,\ c_{\rm acc}>0$ fixed, the fixed-power proof sets $A_{\rm TV}=2\lceil a_{\rm acc}\rceil+1$ and $B=B_E=A_{\rm TV}+22$. See `sm_access.tex:sec:w2constants`, lines 698–709. The single bottom state has weight one. At each of the $2m$ layers $i$ of size $j=\min(i,m)$ replace $m$ by $j$ in (N4)–(N5), using a separate table for each layer. The path uses counts $\lceil jk/m\rceil$. For each attempt generate entries as needed, using independent coins and reusing the same entry within that attempt. With $w_j(s)=\max(2^{-j^2},\widehat P_j(s))$ the expected table error is at most $j^{-B}+2^{j-j^2}\le2j^{-B}$ eventually. For a horizontal redraw use $j w_j(t)$ at the intermediate mask $t$ and $w_j(s)$ for its one-bit neighbors. In particular (N4) and S3 give the one-step bound, with $\pi=P_{U_j}$ on masks and expectation over the independent table coins after fixing readings,

$$
\mathbb{E}_{U_j}\sup_{\mathfrak r}\mathbb{E}_{\rm coins}\sum_s\pi(s)\|K_{w_j}(s,\cdot)-K_\pi(s,\cdot)\|_{\mathrm{TV}}\le j^{-B}+2^{j-j^2}.
$$

The sampler chooses the horizontal move with probability $1/2$ and each vertical direction with probability $1/4$. A vertical proposal preserves the string or adds or removes a final dark bit. It uses the ratio of new to old weights capped at one, holding on absent edges. A fresh joint vector supplies the final number draw. See `app_excursion.tex:lem:P3, sec:joint`, lines 139 and 214–243, and entry 50. The precision in this theorem is internal. The external logarithmic readings with an independently fixed mean, perturbation and polar coupling in `app_access.tex:sec:data`, and the excursion in `app_excursion.tex:lem:P3` belong to the subsequent sampling deduction. In particular one must not use the external digit lengths as the precision of a root query. The adaptive cost prescription of `sm_access.tex:sec:w2constants`, lines 703–709, uses $D_1=80$, $C_3=3$ and the width-dependent form of W11. The local fixed-power assertion here uses only the displayed $B$ prescription. Entries 30 and 48 retain the variable-width estimates to specify the scope of those bounds.

### How to read the proof

Entries are numbered in use order. Each has a source strip with file, labels, original line spans and printed equation tags. An unnumbered display is located by its result or enclosing section and lines. Section letters, S numbers and equation tags inside the calculations retain the manuscript's numbering. The record definitions, statement, dependency list and choices give a short route to entries 31–42. For a check from first principles, follow all entries. They incorporate the needed derivations from both documents, with the hypotheses adjacent to their use. Entries X1 and X2 are the outside theorem inputs. Standard elementary identities are justified at use or in the conventions below. The final two sections record the finite checks and source issues.

**Names with local scope.** In C1 and the optical estimate $r$ is a strength, in the packets $r,s$ are counts. A spin $J$ is unrelated to the field Jacobian or the scalar function $J(t)$ in F1. $h$ in the transfer moment is a positive increment, also written $h_*$. $t=1-a_0$ at the target, $t_v=1-v$ at a fit. In the spin certificate $a=a_0$ and $v$ is a spin variable. In F1 the pair $(t,a)$ at full readout equals $(\ell,1-a_0)$. In the cost calculation $R$ denotes $R_{\rm cost}$, and the scalar accuracy scale $H$ is logarithmic for the fixed-power prescription. Use the fixed $\log m$ convention of `app_cost.tex:eq:w2correct` and `sm_cost.tex:sec:w11-bits`, lines 366–377. The general width bounds use $H\ge\log(m+1)$. At fixed constants, $K_i\log(m+1)-K_i\log m=O(1/m)$ for either cutoff. Round upward with the stated slack. The fixed powers for sampling use $m+1$. Integers $N_i,N_o$ there count samples. $C,c$ without a fixed definition in a bound are finite positive constants with the fixed data of that entry. Write $\mathcal M=\sqrt d M$ and use $P_{\rm click}=I-P_d$. On a Fock space $\Pi_j$ with a numerical subscript denotes the projection to total $j$ on the space under discussion. The complement is $Q=Q_0\mathbb{C}^m$, with dimension $B'=m-3$, and the clicked image there has dimension $h'=h-1$ under the record tests (entry 23). See `guide.tex:sec:guide`, `app_info.tex:app:info`, and `sm_access.tex:sec:w2constants`.

<a id="sec3"></a>

## 3. Ordered list of results

The 50 numbered entries include the intermediate calculations and the local redraw consequence. X1 and X2 count separately. Jointly stated lemmas share one entry. The links lead to the precise hypotheses, estimates, proofs and the full file and label references. The equation numbers in this list are those in the paper and supplement.

### Likelihood and inverse estimates

[**01 · C1**](#step01)  
`app_closed.tex:lem:C1 (A1,A2)`

The pair count is negative binomial of shape $k/2$ and parameter $\lambda^2$. At fixed total the Haar mean state is flat, also on an unread subgroup at fixed subtotal. The generating function gives a Gaussian tail through proportional deviations.

[**X1 · Meckes and Meckes**](#stepX1)  
`app_info.tex:eq:w5haar (E1)`

Meckes and Meckes, arXiv:1210.2681v3, Corollary 17. For Haar dimension $M$ and Hilbert–Schmidt Lipschitz constant $L$, the two-sided deviation at $s$ costs $2\exp(-Ms^2/(12L^2))$.

[**02 · F2**](#step02)  
`app_info.tex:lem:F2 (E2--E4), int:optimum (E5,E6), sm_info.tex:sm:E101 (S18--S21)`

At fractions $f,g$ of bits and heterodyne data the normalized log likelihood converges in joint $L^1$ to the maximum of $K(z)+(g-z)K'(z)+f\phi(K'(z))$. Use the full-read mean and the speed bound (S18).

[**03 · F1**](#step03)  
`app_info.tex:lem:F1, sm_info.tex:sm:E460 (S22)`

The required full and prefix roots at $f\beta>1$ are unique interior maxima with derivative of the fixed-point map strictly below one. Use (S22) and both rational sign calculations.

[**X2 · Schultz**](#stepX2)  
`sm_inverse.tex:sm:G48 (S7.1)`

Schultz, arXiv:math/0308192v1, Theorem A. Independent real Gaussian orthogonal ensemble matrices have almost sure polynomial norm convergence to a free semicircular family in the normalization of X2.

[**04 · F7**](#step04)  
`app_inverse.tex:lem:F7 (G1), sm_inverse.tex:sm:G48 (S27)`

Bounded nearly trace-centered paired lists up to small rank, with product of second moments strictly below one, give a uniform inverse on a disk, prescribed subspace compressions and a simultaneous clipped log estimate.

[**05 · F8**](#step05)  
`app_inverse.tex:lem:F8 (G.1), sm_inverse.tex:sm:G455 (S28)`

The input and response filters are centered and their limiting second moments have product $<1$. The limiting log identity determines the reference density.

[**06 · F9**](#step06)  
`app_inverse.tex:lem:F9 (G2), sm_inverse.tex:sm:G542 (S29)`

For a typical field and feasible near-match of two images the conditional inverse and all sparse compressions hold except with probability $\exp(-c_4\varepsilon^2m)$ at fixed accuracy $\varepsilon$.

[**07 · F10–F11**](#step07)  
`app_inverse.tex:lem:F10, lem:F11, sm_inverse.tex:sm:G895 (S30)`

Transfer these bounds to every qualifying approximate root with true probability $1-o(1)$. Damping by $1/m$ reaches a locally unique root within a constant times the normalized residual.

### Obtaining a pilot from the circuit and the bits

[**08 · W6**](#step08)  
`app_edge.tex:lem:W6, sm_edge.tex:sm:H87 (S26)`

For deterministic classes the upper edge failure has speed $m$, capped traces speed $m^2$ at fixed slack. Use also the full-read version with bounded dimension changes.

[**09 · F4**](#step09)  
`app_edge.tex:lem:F4, sm_edge.tex:sm:H152`

Under the true prefix law the top squared singular value approaches the separated value $b_+$ and the second is at most $b_*+\eta$ except with exponentially small probability for fixed $\eta>0$.

[**10 · F3**](#step10)  
`app_pilot.tex:lem:F3 (H1), sm_pilot.tex:sm:I87 (S31)`

At fixed polynomial histories on the same unitary, empirical observable moments converge by the centered Gaussian recursion with signed bit rule. For fixed polynomial tests the $L^b$ error is $O_b(m^{-1/2}+\Delta_m)$ with deterministic input errors $\Delta_m$.

[**11 · F5**](#step11)  
`app_pilot.tex:lem:F5 (H2,H3), sm_pilot.tex:sm:I332, sm:I484 (S32)`

The positive eigenline, normalized and refined by finitely many nonlinear updates, gives the prefix field law and limiting upper bound $4(q_*(f,0)-q_j(f))$ on expected squared normalized consecutive distance.

[**12 · F6 and F13**](#step12)  
`app_pilot.tex:lem:F6, lem:F13, sm_pilot.tex:sm:I652 (S33)`

A sufficiently late prefix then sufficient fixed depth give typicality and small full residual with arbitrarily high fixed probability. A fixed coarse pilot agrees in mean square up to sign with the finer ones to prescribed accuracy.

[**13 · F12(a,b), S1**](#step13)  
`app_excursion.tex:thm:gap, lem:S1 (N1,N2), sm_excursion.tex:sm:D125 (S75--S80)`

For any passive unitary the optical neighborhood variance bound (S75) holds. The redraw is positive semidefinite and has gap at least $1/[17m(1+\sinh^2r)]$.

[**14 · F12(c,d)**](#step14)  
`app_pilot.tex:lem:F12, sm_pilot.tex:sm:I707 (S34,S35)`

Amplify at the unshifted circuit to conditional mask failure $\le Ce^{-c\sqrt m}$ outside a Haar set of mass $\le Ce^{-cm}$. The capped procedure can achieve polynomially many bits on success.

### The fields, the two occupation windows and the reference scale

[**15 · W1**](#step15)  
`app_weight.tex:lem:W1 (I1--I3), sm_weight.tex:sm:J49`

The finite coherent-state substitution cancels the linear term at a root. The remaining site operators are positive, trace one, with vanishing first moments. The finite cutoff precedes the limit.

[**16 · W7**](#step16)  
`app_weight.tex:lem:W7 (I4), sm_weight.tex:sm:J129`

At $x=x_\circ$, $f_0'(x)=\log a_0$ and $0<x<x_*<\rho$. With the number and anomalous moments in (I3), (I4) gives the strict small-spin margin.

[**17 · F14**](#step17)  
`app_weight.tex:lem:F14 (I5--I7), sm_weight.tex:sm:J273 (S36)`

On the matched triple the limiting response has $1-f_0''(x_\circ)x'>0$. Fixed complementary tests control its change. The stable branch and a grid of mesh at most $m^{-2}$ yield alignment with F12 failure bounds.

[**18 · W2**](#step18)  
`app_weight.tex:lem:W2 (I8--I13), sm_weight.tex:sm:J689 (S37)`

After inserting both windows the shifted contour permits dropping remote angles and the near third-line window at mean squared amplitude cost at most $W_*e^{-c_0m}$. At retained angles the action has the quadratic loss (I13).

[**19 · W3**](#step19)  
`app_weight.tex:lem:W3 (I14), app_transfer.tex:sec:Kpin, sm_transfer.tex:sm:K2195`

Phase separation and a scalar overlap of size at least $c m^{-3/2}$ give $\mathbb{E}_V{P_{\mathrm{pin}}}\ge c_b'm^{-2}W_*\ge m^{-3}W_*$, without a band test on the pin.

### Plane, spin and moment estimates

[**20 · C2**](#step20)  
`app_closed.tex:lem:C2 (A9), sm_closed.tex:sm:A327`

The spatial summands are multiplicity free on each magnetic line. Their dimensions are differences of adjacent products of symmetric-power dimensions. Haar twirling is scalar there.

[**21 · C3**](#step21)  
`app_closed.tex:lem:C3 (A10), sm_closed.tex:sm:A394`

Odd input spins vanish at an even total. The exact mass at an even spin is the rising-factorial ratio (A10).

[**22 · C4 and the color transform**](#step22)  
`app_rates.tex:lem:C4, eq:plane-log (B5), sec:rates`

Only the flat and input log estimates through the endpoints and the elementary Legendre boost bound are used. Flat dimension can exceed particle count.

[**23 · W4–W5**](#step23)  
`app_weight.tex:lem:W4, lem:W5`

The clicked image in the complement has dimension $h-1$ with a gap on its positive singular values. The plane factor has mean one and polynomial second moment. Conditional on the plane the paired rotations are common.

[**24 · W8**](#step24)  
`app_spin.tex:lem:W8, eq:spin (J1), sm_spin.tex:app:cert to w3:outcome (S41--S65, Tables S2--S4)`

Every strict informative center passes the strict trial test at every positive spin fraction, including the endpoint. Use (S41)–(S65), the tilings and the analytic small-ratio estimate.

[**25 · J, two-color estimates**](#step25)  
`app_spin.tex:sec:inputspin, eq:rot2, eq:tune, eq:combined (J2--J4), sm_spin.tex:sm:L119 (S38--S40)`

Tune the empirical fugacity to the actual mean of the two residual counts. The dimension times input and measurement spin factors is bounded by $m^C\exp(CD^2-\eta J^2/m)$ for squared displacement budget $D^2$.

[**26 · W10**](#step26)  
`app_spin.tex:lem:W10`

For some fixed $h_*>0,C_{10}$, $\mathbb{E}_V({P_{\mathrm{w}}}+{P_{\mathrm{pin}}})^{1+h_*}\le m^{C_{10}}W_*^{1+h_*}$ simultaneously for all nine bands on sufficiently accurate aligned records.

### Rectangular harmonics and the two cutoffs

[**27 · K, rectangular algebra**](#step27)  
`app_rect.tex:eq:liftrect, eq:recteval, eq:harmonic (K1--K3), sm_rect.tex:sm:M93, sm:flat-inversion (S66--S68)`

The harmonic ladders are orthogonal and inequivalent. The trace transform has nonnegative ladder coefficients with the flat estimate and inversion (S66)–(S68).

[**28 · W9 prime and projected bound**](#step28)  
`sm_rect.tex:sm:M347, lem:W9p, sm:projected-inversion (S69), app_rect.tex:app:rect (lines 105--267)`

The original transform loses a fixed multiple of $m$ times the squared mixing angle in the exponent. After projection the boost coefficient is at most $(C_++\varepsilon)/4$ in (S69).

[**29 · W9**](#step29)  
`app_rect.tex:lem:W9, sm_rect.tex:sm:M347`

First remove pairs with $|r-s|>K_2H$, then keep $i+j\le\lceil K_3H\rceil$ for the rest. Conditional mean square for each discarded contraction is at most $e^{-A_1H}$ on the specified planes.

### Evaluating one fixed record in polynomial bit cost

[**30 · W11**](#step30)  
`app_cost.tex:lem:W11 (L1--L11), sm_cost.tex:sm:N182, sec:w11-bits, sm:five-markers (S70--S72)`

The Haar mean of the worst-reading summed absolute coin error at an admissible record is $\le m^{-d_{\rm W}}W_*$. The proof gives tapers, a corrected product, marker extraction, sampling budgets, absolute forward errors and caps.

[**31 · Corollary 14**](#step31)  
`app_cost.tex:int:coordinate`

At each supplied $n$ the pre-rescaling clipped coordinate attains power $D_1+3$ with a common cap $\min(1,m^{C_2}W_*)$ before T9.

### Integrating over roots and removing the windows

[**32 · T1–T3**](#step32)  
`app_transfer.tex:lem:T1, lem:T2, lem:T3 (M1--M3), sm_transfer.tex:sm:K265`

Sum regular roots with the absolute real determinant. Reference mass costs $e^{\eta m}$, the clipped log mean is within $\eta m$ of zero and its deviations have Gaussian tails even at an arbitrary third image.

[**33 · M, restricted divergence**](#step33)  
`app_transfer.tex:eq:div (M4), sm_transfer.tex:sec:div`

Seven moving-column divergences give a positive pivot and centers within any fixed tolerances of $\mu,0$, with exponentially small conditional failure at those tolerances.

[**34 · T5–T6**](#step34)  
`app_transfer.tex:lem:T5, lem:T6 (M5), sm_transfer.tex:sm:K854 (S73)`

Rare bases have inner-pass probability below $e^{-c_1m}$. Common bases have localization failure at most $e^{-2c_5m}$. Multiplicity is at most two unshifted and $2(1+2/\epsilon_N)^{13}$ after each phase pair.

[**35 · T7a**](#step35)  
`app_transfer.tex:lem:T7a (M6--M9), sm_transfer.tex:sm:K1093 (S74)`

A fixed word with $l$ designations, even with a frozen suffix, costs $O(m^{-l/4})$ in array norm. For small shifts the $j$th centered power has integrated squared norm $O(m^{-j/2})$ at the original center.

[**36 · T7**](#step36)  
`app_transfer.tex:lem:T7, sm_transfer.tex:sm:K1470`

The integrated absolute probability errors for the full band vector against the physical array and the separate pinned comparison are smaller than any fixed inverse power on localized roots.

### Certification and the final comparison to physical probabilities

[**37 · K-A**](#step37)  
`app_transfer.tex:lem:Klike, sm_info.tex:sm:Klike-alt`

At fixed slack $\epsilon>0$ above $\mathcal I$ the true normalized log likelihood has upper tail at most $2e^{-c_\epsilon m/\log^2(m+1)}+e^{1-c_\epsilon\sqrt m/\log(m+1)}$. Use the direct F2 and optical proof.

[**38 · M, grid bound**](#step38)  
`app_transfer.tex:eq:all-images (M10)`

Any event of probability at most $e^{-c_6m}$ over both image and completion at each passing base costs at most $3m^2 C(2)^{1/2} e^{(\varepsilon+2\eta-c_6/2)m}$ on the likelihood event over the full grid.

[**39 · T8**](#step39)  
`app_transfer.tex:lem:T8, sm_transfer.tex:sm:K1880`

Every numerical pass represents an eligible regular root. Except for true mass $O_D(m^{-D})$ for each fixed $D$, all allowed readings have a pass and every geometric candidate is localized.

[**40 · S15, bit accounting**](#step40)  
`sm_access.tex:sec:w2primitive, sec:w2solver, sec:w2table`

Fixed-precision elementary evaluations, inertia, both spectral starts, the damped grid solves and all tests fit the polynomial caps, including failed attempts.

[**41 · T4**](#step41)  
`app_transfer.tex:lem:T4, app_transfer.tex:sec:Kcharge`

The unconditional determinant charge at a fixed record is at most $m^{2-D_1}e^{M_0}W_*$, where $M_0$ is the mean clipped log determinant. On exceptional sets use the probability to the power $1/q_H$.

[**42 · T9**](#step42)  
`app_transfer.tex:lem:T9 (Theorem 16), app_excursion.tex:eq:evaluator (N4), eq:w2joint (N5)`

Integrate the pin before selection to get at most $6m^{C_3+1}$ reference mass per trial on the good record set with the factor $e^{M_0}$. Sum the nonnegative error charges to obtain (N5) and (N4).

### Uniformity and the local sampling interface

[**43 · Corollary 10**](#step43)  
`app_weight.tex:int:fitseq`

The finite pilots, thresholds, radii and inverse bounds work along every sequence approaching the center, preserving the two F12 failure scales.

[**44 · Corollary 11**](#step44)  
`app_weight.tex:int:packseq`

The packet and pinned bounds hold uniformly over aligned records and nine bands using the actual scalar and exponential data.

[**45 · Corollary 12**](#step45)  
`app_spin.tex:int:spinseq`

Fix strict trials, plane tests and moment exponents at the center. They work on all approaching sequences.

[**46 · Corollary 13**](#step46)  
`app_rect.tex:int:rectseq`

The two cutoff constants in order have the same sequence property, also for $\log(m+1)\le H=o(m)$.

[**47 · Corollary 15**](#step47)  
`app_cost.tex:int:evalseq`

One W11 estimator and its precision and loop caps work along every such sequence, including the coordinate estimate.

[**48 · Corollary 17**](#step48)  
`app_transfer.tex:int:transferseq, sm_transfer.tex:sm:K2752 (Tables S5,S6)`

With pilots and word orders fixed, the original-center shifted bound, projected errors, all-reading search and joint transfer persist along these sequences.

[**49 · O, local uniformity**](#step49)  
`app_access.tex:sec:localuniform`

A diagonal contradiction gives a common neighborhood and onset. Rational rectangles with slack yield the compact assertion.

[**50 · S3**](#step50)  
`app_excursion.tex:lem:S3 (N3)`

The average one-step total variation error of redraw is bounded by the table's sum of absolute mask-weight errors, with arbitrary fallback on a zero fiber.

<a id="sec4"></a>

## 4. Order of choices

◦ `sm_transfer.tex:sm:K2752, tab:transfer-order (S5), tab:Kpowers (S6)`  
◦ `sm_access.tex:sec:w2constants (S15.3)`  
◦ `app_weight.tex:int:fitseq, preceding order paragraph`

The order of dependence differs from the order in which an evaluation runs. In particular, W11 determines the precision to demand from the search. An *existence choice* uses convergence or a simultaneous neighborhood without an effective modulus. An *effective choice* can use earlier margins, including existence choices. A fixed program stores finitely many rational numbers and integers. Physical digits come from the inputs.

**1.** **Physical data and target.** Fix the center, positive rational compact bounds, branch and target $B$ first. For the sampling use fix $a_{\rm acc},c_{\rm acc}$, an integer upper bound within one and a rational positive lower bound for $c_{\rm acc}$. For a uniform neighborhood allow the spare power in `app_access.tex:sec:localuniform`. Use actual scalar data on transverse brackets. Strict interior scalar choices are effective with sufficiently accurate names. For the F8, F14 and W7 integrals bound the integrands after exponential density removal by polynomials using $1-R_i\ge v$. Integrate the tail bounds by parts, subdivide a compact interval and refine to strict slack.

**2.** **Stability first.** Fix multiplier bounds and a strict second-moment product margin $\chi<1$. Obtain the F7 disk and inverse bound before requesting sparse accuracy. In F9 reserve slack for finitely many perturbations. Fix the small compression error $\varepsilon$ before taking the fraction $c_3\varepsilon^2/\log(\mathrm e/\varepsilon)$, typicality threshold, conditional rate and onset. F10 fixes its failure rate before its volume errors. With the notation of `app_transfer.tex:sec:slack`, reserve $C_U,\zeta_U,\delta_U$ for the relaxed inverse, compression and fraction with $2K_0\zeta_U<1/4$ for the multiplier bound $K_0$. Choose $d_0$ small so $C_UK_0^2d_0\le1/2$ and $2C_U^2K_0^3d_0\le\zeta_U$, then the uniqueness radius $\mathfrak b<\min(d_0\sqrt{\delta_U},\sqrt q/10)$. Take the clip $\kappa$ strictly below the reciprocal inverse bounds for F7 and localization. This $K_0,d_0,\kappa$ is local to the inverse calculation. The joint margins and onset are existence choices.

**3.** **Fixed windows and moments.** Reserve the limiting Gram and pivot gaps, the positive derivative margin from (I7) and the W2 Hessian margin. Choose the angular neighborhood and radii $r_-<1<1+\eta$ for the third-image coefficient, then $\epsilon_3$, then $\epsilon_L$ and the record tolerance. The contour coefficient may be a sufficiently close rational to the W2 choice. Take fixed $C_{\rm al}>0$ and $C_3=3$. Choose the W7 small-spin range first, then a finite cover by strict W8 trials on the remaining compact interval, then the common empirical and W6 plane-test accuracies. W6 and F4 use fixed errors before meshes, count neighborhoods and rates. W10 takes a small $h_*>0$, then $C_{10}$. In its notation $h_*<\min(1,c/(c+C),c_e/(1+C_e))$ suffices for local rates $c,C$, exceptional rate $c_e$ and crude growth $C_e$. These simultaneous choices are existential and precede $D_1$.

**4.** **Coarse pilot.** Fix its prefix $f_0<1$, $f_0\beta>1$ and then finite depth $j_0$ by F13 for a small fixed fraction of $\mathfrak b$. Next choose the nested spectral intervals, normalization, distance and mass thresholds and the coarse subset fraction. The separation of the positive top line at a fixed prefix can be bracketed by the unique minimum in W6. For both pilots the analysis at fixed prefix and nonlinear depth takes $m\to\infty$ before linear depth tends to infinity, then sends the heterodyne fraction down to zero. This order gives finite constants by existence. The program uses zero heterodyne fraction.

**5.** **Accuracy powers.** Set

$$
D_1=\lceil B+C_3+12\rceil,\qquad j=4\lceil B+8\rceil,\qquad
d_{\rm W}=D_1+3 .
$$

Here $j$ is the moment order for T7 with fixed $K>\rho+1$ and word length bound at least $j$. Fix W11 with this power, its cap and an outer admissibility tolerance before the transfer rates. The addition of three pays once for the joint coordinates before normalization. The scalar route alone uses $d_{\rm W}=D_1$.

**6.** **W11 cutoffs.** Use `app_rect.tex:lem:W9`, `app_cost.tex:lem:W11` and `sm_cost.tex:sm:N182`. Choose common majorants $C\ge10$ large and $0<c\le1$ small for the inequalities there, with small-spin slack fixed first. At logarithmic width $H$ choose $K_0^2>(d_{\rm W}+C+6)/c$, $P_0'=1+K_0^2$, $L_1=C P_0'$ covering the squared packet, plane, spin and tuple losses, and $A_1=L_1+2d_{\rm W}+20$. In entry 29 choose $T_1,T_2,T_3$ for $Z=P_0'$ and then $K_2$. Repeat with $Z=P_0'+K_2+2$ before choosing $K_3>K_2+2$. Only now set $d_0=\lceil K_3H\rceil$. Both integer cutoffs have the stated two-unit rounding allowance. The choices use linear upper bounds on $K_0^2,K_2,K_3$ in $1+d_{\rm W}$.

**7.** **Corrections, averaging and cap.** Take

$$
\begin{aligned}
F_0&=C(P_0'+K_3+1),& L_2&=L_1+C(P_0'+K_3+1),\\
A&=L_2+d_{\rm W}+C+20,& F&=2F_0+C .
\end{aligned}
$$

Here $A,F$ are local error exponents. Choose a fixed integer $k_0$ with $0.08(k_0+1)>F_0+A+1$, or (L5) for the variable-width schedule. Use

$$
n_i=\lceil F+2A+5\rceil,\quad n_o=\lceil L_1+2d_{\rm W}+17\rceil,\quad
N_i=(m+1)^{n_i},\quad N_o=(m+1)^{n_o}.
$$

Choose $h_* C_b>C_{10}+d_{\rm W}+6$, $C_2=C_b+3$, $C_{\rm cap}=C_2+2$ in the joint comparison. These finite budgets are effective given the majorants. The constants in the corrected-product norm precede $k_0$. Set $q_H=2(1+h_*)/h_*$, $C_H=\max(C_{\rm cap},C_{10}/(1+h_*))$.

**8.** **Conditional rates, then base accuracy.** Choose the F14 derivative accuracy and the complementary F9 tolerances first. Include the forcing direction and its imaginary multiple. Choose the joint image tests with a strict target inside the numerical hat thresholds. Fix the image rate $r_b$, response rate $r_a$, rare and common rates $c_1,c_5$, and the determinant derivative rate. Take

$$
0<c_6<\min(c_1,2c_5,r_b,r_a),\quad r_{\min}=\min(c_1,c_5),\quad
2\eta<r_{\min}/q_H,\quad 2\eta+\varepsilon<c_6/2.
$$

For instance $\eta<\min(r_{\min}/(4q_H),c_6/16)$, $\varepsilon<c_6/8$ suffice. Shrink the base tolerance last for T2, T3 and the likelihood comparison. In the translated count take $0<\epsilon_N<1$ with $2C_P\epsilon_N<\mathfrak b/2$ for the pilot Lipschitz constant $C_P$. Rates and the simultaneous margins are existential.

**9.** **Fine pilot and acceptance.** Fix separate base hats, displacement budget, rational trial interval $[v_-,v_+]$ with strict endpoint signs, and stricter anchor errors, in this order. Choose a finer prefix near one and then its depth. Choose extra mass tests, smaller fractions for both pilots, then the circuit and Hamming radii. Amplify only unshifted tests. At the final circuit use (M10) on the entire grid. The grid has $\lceil m^2(v_+-v_-)\rceil$ equal subintervals and at most $3m^2$ values. Use $\mathfrak b/120,\mathfrak b/60,\mathfrak b/30$ for the constructed, tested and relaxed distances, then $\mathfrak b/4$ for localization. Use $C_{\rm al}/(4m), C_{\rm al}/(2m), C_{\rm al}/m$ for alignment. Each real band endpoint is enclosed to error below $1/4$ and rounded inward before intersecting with even integers. There are at most nine bands. These tests are effective once the margins and depths are fixed.

**10.** **Precision, then solver caps.** Use $R=R_{\rm cost}$, $N_{\rm op}=R^{30}Z_0$, $L_0=R^8$, twelve applications of (S71) giving $L=L_{12}$, then

$$
b_{\rm out}=m^2+8\lceil\log_2(m+2)\rceil+16,\qquad
b_{\rm work}=b_{\rm out}+2L+2\lceil\log_2(N_{\rm op}+2)\rceil+16 .
$$

Choose $p_m=p_{\rm test}$ at least $\max(m^2,b_{\rm work}+L+\lceil\log_2(N_{\rm op}+2)\rceil+16)$, for instance an integer multiple of $R^{22}$. Next $N_F=\lceil C_{\rm step}m(p_m+m)\rceil$, where $C_{\rm step}=10$ works eventually. Use residual target $2^{-3p_m}$, acceptance test $2^{-2p_m}$, arithmetic error at most $2^{-4p_m}$. For the guarded Lipschitz bound $L_F$ choose

$$
b_s=6p_m+(N_F+4)\lceil\log_2(2L_F+2)\rceil+4\lceil\log_2(m+2)\rceil.
$$

Now set the directional bits and the power length of entry 40, then the internal reading precision. On a failed guard reject the attempt. Choose one passing trial and band before fresh coins. Return zero on no pass. Use downward cap and rounding with at most one rescaling of excess mass.

**11.** **Onset and uniformity.** Take $m$ large after all fixed choices, including fixed word length. The sequence conclusions 43–48 and diagonal selection 49 give a common onset on a neighborhood. Take a finite rational cover with buffer for a strict compact set, enlarge the switch to cover all its programs and rounding slack. The onset, cover and switch are existence choices. Small-size enumeration and path and polar guards in the sampler do not enter the local asymptotic estimate.

### Dependency table

| **Inputs** | **Next choices or bounds** | **Used for** |
| --- | --- | --- |
| Fixed data and F1–F2 | F7–F11, W6, F3–F6, F13 and S1 | Stable unshifted pilot and neighborhood enlargement in F12 |
| F8, F9, W1, W6 and W7 | F14 and W2, then W3 | Matched counts, two windows and the pinned lower bound |
| C1–C4 as used in 01 and 20–22 | W4–W6 and W7–W8 | Plane and spin bounds of entry 25 |
| Entries 18, 23, 25 | W10 and, separately, K and W9 | Moment for clipping and transfer, and two cutoffs for W11 |
| W2, W5, W9 and W10 | W11 and Corollary 14 | Conditional error and cap before selection |
| F7–F14, T1–T3 and divergence | T5–T6, T7a then T7 | Multiplicity and projected window errors |
| F2, S1, K-A, T1–T3, T5 and F14 | All images, T8 and finite search | All-reading acceptance and soundness |
| W10, W11 and T2–T3 | T4, then W3, T6–T8 with T1 | T9 for all masks and counts, then local uniformity and S3 |

### Proof of the theorem

Entries 01–17 establish the scalar, inverse and pilot inputs for the search. Entries 18–31 condition on a fixed record. They establish the first estimate without conditioning the free rotation on acceptance. Entries 32–42 remove this restriction. The proof of (N5) closes in entry 42. Entries 43–50 prove the stated uniformity and the consequences for queries. Each numbered entry gives its full statement or the part used, followed by the calculation. The labels in the source strips refer to the two original documents. A displayed number such as (M2) is the paper's equation tag, even when its lemma has a different number.

**Reading the source numbers.** A and S1 give the sector and spin algebra in 01, 20–21. B gives the rate and color estimates in 22. E and S5 give X1, 02–03 and 37. F and S6 give 08–09. G and S7 give X2 and 04–07. H and S8 give 10–12 and 14. I and S9 give 15–18 and 23, with the pin in M and S13.7 at 19. J, K, L and S10–S12 give 24–31. M and S13 give the remaining transfer argument in 32–42. N and S14 give 13 and 50. O and S15 give 40 and 49. Tables S5 and S6, reproduced after the proof of Corollary 17 in entry 48, correspond to the choices above and power accounting below. Entries 43–48 are the sequence versions at the ends of I through M, with the separate coordinate corollary 14 already used in entry 31.

**Elementary conventions used across entries.** For a density ratio $l$ the expectation of $\log l$ under the numerator is the integral of $l\log l$ under the denominator. Factoring conditional densities adds these logarithms. Nonnegativity follows from $u\log u\ge u-1$. A directional derivative of a squared norm is $2\operatorname{Re}\langle v,\dot v\rangle$. Summing this identity and using Cauchy–Schwarz justifies the measurement speed comparison. Moments of centered real Gaussians are sums over covariance pairings by differentiating $\exp(t^T\Sigma t/2)$, with complex tests obtained by linearity. Polar coordinates of independent real standard normals split into uniform directions and independent squared radii of gamma shape half the real dimension and common scale two. Changing those radii to fractions and their sum yields the Dirichlet laws used below. An equivariant endomorphism of an irreducible unitary module is scalar since an eigenspace is invariant. Between inequivalent irreducibles an intertwiner vanishes by its kernel and range. In particular the two-color decomposition will be derived directly. The background references to Schur–Weyl duality and invariant theory in `sm_closed.tex:sm:A327, sm:A394` are not additional hypotheses.

### How the estimates combine

This is a short proof from the numbered results. The full derivations follow. The symbols in this reduction have the meanings of the standing assumptions. For an array of projected vectors the norm squared will mean the integral of the sum of their squared Hilbert norms. It includes the masks whenever the integral is over $\mathcal R_v$.

**Obtain a list before evaluating weights.** Entries 01–03 give the joint likelihood and a transverse scalar root. Entries 04–07 supply the centered inverse, its robustness on small sets and a basin for the damped solve. The prefix edge, regression and sign comparison (08–12) put a finite pilot near that basin with arbitrarily high fixed probability. Entries 13–14 enlarge the event at the unshifted circuit. Entries 15–17 identify the empirical split centers and show that variation of the trial tilt crosses the alignment test, so fixed tolerances and a polynomial grid suffice. No test that uses all the unknown exact roots will be needed.

**Compute a vector at a fixed record.** Insert the two windows before threshold detection. By 18 the mean squared amplitude loss at remote angles and in the extra occupation truncation is exponentially small on scale $W_*$. For amplitudes $u,v$ use

$$
\sum_n|\|u_n\|^2-\|v_n\|^2|
\le\left(\sum_n\|u_n-v_n\|^2\right)^{1/2}
\left(\left(\sum_n\|u_n\|^2\right)^{1/2}
+\left(\sum_n\|v_n\|^2\right)^{1/2}\right).
$$

This follows by factoring the difference of squared norms, then applying the reverse triangle inequality and Cauchy–Schwarz. It holds also with integration included. The second factor is controlled here by the first-moment packet bound (I12) and the triangle inequality. Keep the independent pinned comparison of 19 for normalization.

Split the remaining Haar rotation into a plane and an orientation (20–23). The sign (J1) proved in 24 and the small-spin bound of 16 give the uniform spin sum in 25. Entry 26 gives a moment above one even with the pin included. The transform and inversion in 27–28 first suppress widely separated counts and then high degrees at close counts (29). Entry 30 estimates the remaining contractions by a bounded-degree site correction and two independent averaging steps. It keeps absolute error at the record scale through digitization. In 31 restrict the sums to a supplied total before estimating their errors. For the transferred vector apply 41 once to these coordinates, including excess-mass rescaling. This gives the required exponent $D_1$ against the windowed array, averaged over the still free $V$.

**Integrate before selecting.** Entry 32 gives a density on bases, a uniform conditional image and remaining rotation, and the absolute real determinant. At a fixed record write $M_0$ for the mean clipped log determinant. The price $e^{\eta m}$ in the reference mass is affordable for exceptional events only. Entries 33–36 localize the two original occupation centers and control translated multiplicity. This makes the projected window error smaller than any requested fixed inverse power on localized roots, even for the extra pin. Entries 37–39 show that all passing choices are localized on true data apart from an event of this size. Entry 40 shows how to generate the list with the stated bit caps. True mass alone would give no bound on the mass returned at a zero-probability mask. For those outputs as well, use the cap and the exceptional-set bound of 41.

On a common base and a nonexceptional image in 42, the part of the pinned mean lost to nonlocalization or to a log determinant below $M_0-\log m$ is at most half the lower bound of 19, by 26 and 32. Thus the remaining pinned integral at this record dominates $\tfrac12 m^{-C_3-1} e^{M_0}W_*$. The integrated numerator is at most $2+o(1)$ by 34 and 36. The resulting bound $6m^{C_3+1}$ on the integral of $e^{M_0}W_*$ converts the unconditional error factor $m^{2-D_1}$ from 41 into $6m^{C_3+3-D_1}$ per trial and band. Sum over at most $27m^2$ pairs. Since $5+C_3-D_1\le-B-7$, even the weaker $162m^{-B-6}$ used in 42 suffices. The window term has power $2-j/4\le-B-6$ after summation. Adding the exceptional charges proves (N5) eventually. Entry 42 gives the domination justifying the supremum, including arbitrary allowed selection before the coins. Summing coordinates gives (N4). Entries 43–49 take these choices to compact ranges and 50 verifies the probability and redraw consequences.

**Elementary bounds used in several calculations.** For integer $n\ge1$ one can use
$\log n!=(n+1/2)\log n-n+\tfrac12\log(2\pi)+O(1/n)$.
Indeed consecutive differences of $\log n!-(n+1/2)\log n+n$ equal
$1-(n+1/2)\log(1+1/n)=O(n^{-2})$ by Taylor expansion. For the constant let $I_j=\int_0^{\pi/2}\cos^j u\,\mathrm{d} u$. Integrating by parts gives $j I_j=(j-1)I_{j-2}$ and monotonicity squeezes $I_{2n+1}/I_{2n}$ between $2n/(2n+1)$ and one. Hence for $b_n=4^{-n}\binom{2n}n$,
$I_{2n}=\pi b_n/2$ and $I_{2n+1}=1/((2n+1)b_n)$ imply $b_n\sim1/\sqrt{\pi n}$. Substitution determines the constant in the factorial formula. Half-integers follow from the Gaussian integral and the gamma recurrence. Separate zero factorials before using it.

For independent bounded real tests in intervals of lengths $l_i$, the log moment generating function of each centered test vanishes with its first derivative at zero. Its second derivative is the tilted variance, at most $l_i^2/4$ by comparison to the midpoint. Integrate twice, multiply the moment bounds and apply Markov at $4s/\sum_i l_i^2$. A two-sided deviation of the sum by $s>0$ costs at most $2e^{-2s^2/\sum_i l_i^2}$ for positive denominator, and constant lists have zero deviation. A unit-ball packing with separation $\epsilon$ in real dimension $d'$ has at most $(1+2/\epsilon)^{d'}$ points by the volumes of disjoint radius-$\epsilon/2$ balls. A maximal packing is a net.

**Approximation and perturbation conventions.** For uniform polynomial approximation in entry 04 rescale a compact real interval to $[0,1]$. For continuous $g$ the binomial average of $g(i/n)$ at parameter $x$ is a polynomial in $x$. Uniform continuity controls $|i/n-x|<\tau'$ and the complementary probability is at most $1/(4n(\tau')^2)$ by the variance. This proves the approximation by sending $n$ to infinity and then $\tau'$ to zero. The continuous functional calculus passages for self-adjoint operators use this approximation on a common spectral interval. In particular a unital injective $*$-homomorphism between $C^*$-algebras is isometric. Spectra can only shrink since inverses are preserved. If the norm of a positive element decreased, a continuous function zero through the smaller norm and nonzero at the larger norm would give a nonzero element mapped to zero. Apply this to $B^\dagger B$ for the general case. For the semicircle moments, the density in X2 has odd moments zero and even moments $\binom{2j}j/(j+1)$ by the substitution $s=2\cos u$ and the preceding integrals. These are the noncrossing pair counts by conditioning on the partner of the first letter. The equal-color pair rule is free because in a product of centered blocks of successively different colors, pairings isolating a block cancel by centering. A shortest edge connecting distinct blocks in a remaining noncrossing pairing would have to skip an entire block by the color rule, forcing an isolated intervening block. Single-variable moments and freeness determine all joint moments by expanding into centered blocks.

For the eigenvalue and singular-value comparisons in the inverse and numerical tests, the $j$th largest eigenvalue of a Hermitian matrix is the maximum over $j$-dimensional subspaces of the minimum unit Rayleigh quotient. The span of the first $j$ eigenvectors attains it, and any such subspace meets the span of the last $n-j+1$ eigenvectors in dimension $n$. For singular values use the norm on unit vectors instead, by applying the same calculation to the positive square and taking a square root. A perturbation of norm $\eta$ changes every such minimum, and hence the maximum, by at most $\eta$. Restricting to a subspace of codimension $r$ loses at most $r$ dimensions in these intersections, giving the finite-rank interlacing comparisons.

<a id="sec5"></a>

## 5. Likelihood and inverse estimates

<a id="step01"></a>

### 01 · C1 · Photon sectors and the Haar average

**Scope of C1.** The symbol $b_N$ is the probability of $N$ pairs and $q_{\rm pair}=\lambda^2$. A fixed count law conditional on $n$ is used only when the sector has positive mass. For $n=0$ the mask is empty. For $n>0$ there are $\binom{n-1}{h-1}$ compositions with prescribed support of size $1\le h\le\min(n,m)$ and zero otherwise.

◦ `app_closed.tex:lem:C1, eq:pairlaw (A1), eq:w4hyper (A2) / lines 42--118`

**Lemma C1 (number, support and tails).** 

$$
b_N(\nu)=\Pr(n=2N)=(1+\nu)^{-k/2}\frac{(k/2)_N}{N!}q_{\rm pair}^N,
\qquad \overline P(S\mid n)=\frac{\binom{n-1}{h-1}}{D_n(m)}
\quad(n>0).\tag{A1}
$$

For $k/m\ge a_*>0$, $0<\nu_*\le\nu\le\nu^*<\infty$ and
$\rho_m^0=k\nu/m$, write $p_m^0=\rho_m^0/(1+\rho_m^0)$. For any fixed
$b_*>0$, uniformly in these bounds, eventually

$$
\overline P\{|n-k\nu|+|h-mp_m^0|>C_{b_*}\sqrt{m\log m}\}
\le m^{-b_*}.
$$

Both deviations divided by $\sqrt m$ are uniformly tight. At fixed
$(\alpha,\nu)$ and $k=\alpha m+O(1)$ one can instead center at
$\rho m,pm$.

*Proof.*  A single mode has probability
$(1+\nu)^{-1/2}4^{-j}\binom{2j}j q_{\rm pair}^j$ at degree $2j$. The generating
function for the total number of pairs is $((1-q_{\rm pair})/(1-q_{\rm pair}u))^{k/2}$.
This proves normalization and the first formula since the rotation
preserves degree. In particular
$\mathbb{E} n=k\nu$, $\operatorname{Var} n=2k\nu(1+\nu)$, and the input ray conditional on $n$
is $X^N$, $X=\sum_{i\le k}x_i^2$, independent of $\nu$.
Any invariant subspace of the degree $n$ representation is spanned by a
selection of monomials by the diagonal torus. Its complexified infinitesimal
operators $x_i\partial_j$ move a unit of degree between sites, connecting all
monomials. Thus the Haar mean projector is the normalized identity.
There are $\binom{n-1}{h-1}$ positive compositions on a given support.

Here are usable tail constants. Put $q_{\rm pair}^*=\nu^*/(1+\nu^*)$,
$t_0=-\tfrac14\log q_{\rm pair}^*$ and $M_1=\sqrt{q_{\rm pair}^*}/(1-\sqrt{q_{\rm pair}^*})^2$.
The second derivative of the log moment generating function is
$2kq_{\rm pair}e^{2t}/(1-q_{\rm pair}e^{2t})^2\le2mM_1$ for $|t|\le t_0$.
For $u\le2mM_1t_0$, use $t=\pm u/(2mM_1)$ to bound the two-sided number
tail by $2\exp(-u^2/(4mM_1))$.
There is a useful sharper count estimate without a conditioning
penalty. By factorial cancellation at $n>0$,

$$
\overline P(h\mid n)
=\frac{\binom mh\binom{n-1}{h-1}}{\binom{m+n-1}n}
=\frac{\binom nh\binom{m-1}{m-h}}{\binom{m+n-1}m}.
$$

This is sampling $m$ items without replacement from $m+n-1$ items of
which $n$ are marked. For the moment generating function average the
product of $m$ distinct weights, each $e^t$ on a mark and $1$ elsewhere.
This is at most the $m$th power of the average weight. Indeed replacing
two extreme weights by their common average preserves terms using
exactly one of the two in sum and increases or preserves every term
using both. Iteration converges to equal weights because each replacement
decreases the sum of squared deviations by half the squared range.
Thus the moment generating function is bounded by the binomial one with
success probability $n/(m+n-1)$ and the same mean. Its centered log is
at most $mt^2/8$ since the second derivative per trial is a Bernoulli
variance. Chernoff's inequality at $\pm4u/m$ gives

$$
\overline P\{|h-mn/(m+n-1)|>u\mid n\}\le2e^{-2u^2/m}.\tag{A2}
$$

At vacuum use the center zero. The difference of this center from
$mp_m^0$ is $\le1+|n-k\nu|$, by comparison with $mn/(m+n)$ and
the derivative of $x/(1+x)$.
For $u\le2mM_1t_0$ the combined tail at $3u+1$ is consequently
$\le2e^{-u^2/(4mM_1)}+2e^{-2u^2/m}$.
Take $u=2\sqrt{\max(1,M_1)(b_*+2)m\log m}$ and
$C_{b_*}=4u/\sqrt{m\log m}$. The only eventual restrictions are
$1\le u\le2mM_1t_0$ and absorption of the constant factor.

For tightness the one- and two-site empty probabilities are, by counting,
$(m-1)/(m+n-1)$ and $(m-1)(m-2)/[(m+n-1)(m+n-2)]$ for $m\ge3$.
The latter is at most the square of the former. Thus
$\operatorname{Var}(h\mid n)\le m/4$, and
$|\mathbb{E}(h\mid n)-mn/(m+n)|\le1$.
Chebyshev's inequality and the same Lipschitz bound give a uniform
$O(D^{-2})$ tail at combined width $D\sqrt m$ for $D\ge4$.
A bounded change of the centers preserves tightness. □

<a id="stepX1"></a>

### X1 · Meckes and Meckes · Haar concentration

◦ `app_info.tex:eq:w5haar (E1) / lines 45--59`

For a real $L$-Lipschitz function on $\mathrm U(M)$ with the
Hilbert–Schmidt distance we use

$$
\Pr(|h-\mathbb{E} h|>s)\le 2\exp[-Ms^2/(12L^2)].\tag{E1}
$$

Write $c_H=1/12$ for the constant in the exponent of (E1). It follows
from Corollary 17 (p. 13) of Elizabeth Meckes and Mark Meckes,
*Spectral measures of powers of random matrices*,
[arXiv:1210.2681v3](https://arxiv.org/abs/1210.2681v3), applied to
$h,-h$. It applies to a Haar frame or a uniform complex unit vector by
retaining columns. A tangential Lipschitz bound gives a chordal one with
factor $\pi/2$ by diagonalizing the relative unitary and using principal
arguments. Realification multiplies the Frobenius norm of a complex linear
map by $\sqrt2$.

Here the single-factor specialization of the one-sided inequality on the product group has $M$ equal to its only dimension. Apply it to each sign and add the probabilities. For the metric comparison, each eigenangle $|\theta|\le\pi$ satisfies $|\theta|\le(\pi/2)|1-e^{i\theta}|$. Square and sum. Restriction to columns is a contraction for the Frobenius norm.

<a id="step02"></a>

### 02 · F2 · Likelihood for bits and continuous observations

Uses entries [01](#step01), [X1](#stepX1)  ·  [Back to the list](#sec3)

For laws $P,Q$ with $P$ absolutely continuous with respect to $Q$, write $D(P\|Q)=\mathbb{E}_P\log(\mathrm{d} P/\mathrm{d} Q)$. Mutual information $I$ is this divergence of the joint law from the product of its marginals. All mixed data laws here use the ideal circuit. The fractions $f,g$ will denote the limiting fractions of sites read as bits and by heterodyne, respectively.

◦ `app_info.tex:eq:K (E2), eq:phi (E3), lem:F2 (6), eq:Ffg (E4) / lines 61--95`

**The mixed experiment.** Read bits on $i$ predetermined sites and measure $j$ other predetermined
sites by the Husimi measurement $|v\rangle\langle v|\mathrm{d}^2v/\pi$, with
$|v\rangle=e^{-|v|^2/2}\sum_{l\ge0}v^l|l\rangle/\sqrt{l!}$.
Report $w=\sqrt{d_m}v$. The reference $\mathsf R$ is the independent
product of bits of dark probability $d_m$ and circular normals with
density $\gamma(w)=\pi^{-1}e^{-|w|^2}$. Write $O$ for the data,
$\mathcal L=\log(\mathrm{d} P_U^{i,j}/\mathrm{d}\mathsf R)(O)$,
$\mathsf{D}(b,x)=(b+x)\log(b+x)-b\log b-x\log x$, $0\log0=0$.
With binary relative entropy $D_{\rm b}$ define

$$
\begin{aligned}
K(z)&=z\log(1+\rho)-\tfrac\alpha2\log(1+\nu)\\
&\quad+\max_{x\ge0}\{\tfrac12\mathsf{D}(\alpha,x)+x\log\lambda+
\mathsf{D}(1-z,x)-\mathsf{D}(1,x)\},\quad 0\le z\le1,
\end{aligned}\tag{E2}
$$

$$
\begin{aligned}
\phi(u)&=\int_0^\infty e^{-s}D_{\rm b}(d e^u e^{-(e^u-1)s}\|d)\,\mathrm{d} s,
\quad 0\le u\le-\log d .
\end{aligned}\tag{E3}
$$

**Theorem 6 (F2, likelihood surface).** For any sequence of the indicated experiments with
$(i/m,j/m)\to(f,g)$ in the closed triangle $f,g\ge0,\ f+g\le1$,

$$
\frac{\mathcal L}m\ \longrightarrow\
\mathcal F(f,g)=\max_{0\le z\le1}
\{K(z)+(g-z)K'(z)+f\phi(K'(z))\}
\quad\text{in joint }L^1 .\tag{E4}
$$

The $L^1$ errors in this assertion are uniform in the counts, evaluating the
limit at the grid point, for each prescribed choice of sites. With $j=0$
one may use $\overline P$ of those bits in place of $\mathsf R$.
In particular $m^{-1}I(U;S)\to\mathcal I=\mathcal F(1,0)$.

◦ `sm_info.tex:sm:E101 (S5.1), eq:w5speed (S18), eq:w5fluct (S19), eq:w5project (S20), eq:PDE (S21) / lines 8--282`

**The gap used in the mixed observation.** In the real coordinate model $a=(x+\partial_x)/\sqrt2$ the vacuum has wavefunction $\pi^{-1/4}e^{-x^2/2}$. The normalized successive creations are an orthonormal basis since the commutator gives their norms and orthogonality, and their span consists of polynomials times this Gaussian. Orthogonality to all these functions forces the Fourier transform of the product with the Gaussian to have all derivatives zero at zero. That transform is entire by Cauchy–Schwarz, hence the product vanishes. The unitary dilation $f(x)\mapsto e^{-r/2}f(e^{-r}x)$ conjugates $a$ to $(e^{-r}x+e^r\partial_x)/\sqrt2=\cosh r\,a-\sinh r\,a^\dagger$. Tensor with the inactive identities and conjugate by the passive rotation. These transformed annihilators kill (1), as also follows by differentiation of the exponential. Thus the transformed number operator has spectral gap one. Adding independent vacuum modes preserves it. For the resulting vacuum $\psi$, discard the zero coefficient of $B\psi$ and majorize every other squared coefficient by its number times its squared modulus. This proves the commutator bound used below. The change of basis on the doubled column has norm at most $\cosh r+\sinh r=e^r$. For domain details the occupation proof in `sm_excursion.tex:sm:D125`, (S77) and following, is reproduced in entry 13.

#### S5.1  Proof of the likelihood surface F2

*Proof.*  We first establish concentration and control the conditional projections. At clicked modes we work directly with the conditional law.

**Grid increments.** Set $F_m(i/m,j/m)=\mathbb{E}\mathcal L/m$. A forward difference times $m$
is the mean divergence of the next site conditional on $U,O$. The chain
rule proves this, and adding a site to the conditioning increases this
mean by a conditional mutual information. Permutation symmetry after Haar
averaging therefore gives nonnegative increments nondecreasing in both
counts where defined. The bit increment is bounded by $-\log\min(d_m,1-d_m)$.
For the continuous one use the density bound $1/(\pi d_m)$ from the projector
and $\mathbb{E}|w|^2=1$, giving upper bound $1-\log d_m$. Indeed integration of
coherent monomials gives $\mathbb{E} v=\langle a\rangle$ and
$\mathbb{E}|v|^2=1+\langle a^\dagger a\rangle$, and the Haar mean occupation is
$k\nu/m$. All these entropies are finite by the density bound and the
quadratic reference cost. Paths through the coordinatewise minimum give
uniform Lipschitz bounds. By a diagonal extraction on a countable dense set
and a finite mesh, every subsequence has a uniformly convergent further
subsequence on the grids with Lipschitz limit $F$, convex in either
variable separately.

**Fluctuations.** Write $p^0$ for the outcome density against counting times area measure.
When computing the density, flip each measured bit independently with
probability $\eta=(m+1)^{-4}$, giving $p^\eta$, and define
$B=\log(p^\eta/\mathsf R)$ evaluated on the original data. Then

$$
\mathbb{E}_{p^0}|B-\mathcal L|
\le-i\log(1-\eta)+i\eta .
$$

Indeed $p^\eta\ge(1-\eta)^i p^0$ and on the increase set
$p^0\log(p^\eta/p^0)\le p^\eta-p^0$ whose integral is bounded by the
probability of any flip. The ratio under one bit change is between
$\eta/(1-\eta)$ and its reciprocal for the smoothed density, so the
corresponding change of $B$ is $O_\nu(\log(m+1))$ with the bit reference
constant included. The full unscaled Husimi density is proportional to
$\exp(-\|v\|^2+\operatorname{Re} v^\dagger\lambda RR^T\bar v)$ by the optical state.
The precision for $\sqrt2(\operatorname{Re} v,\operatorname{Im} v)$ lies between $1-\lambda$ and
$1+\lambda$. Every scaled marginal has covariance eigenvalues in
$[d_m/(1+\lambda),d_m/(1-\lambda)]$ in the $\sqrt2$ convention. Each
smoothed bit string has density at least $\eta^i$ times that marginal.
In particular $|B|\le C(m\log(m+1)+\|w\|^2)$ for a constant depending
only on compact physical bounds.

At fixed $U$ we claim $\operatorname{Var}_{p^0} B\le C m\log^2(m+1)$. On each continuous
site embed $|l\rangle$ as
$\pi^{-1/2}e^{-|v|^2/2}\bar v^l/\sqrt{l!}$ in $L^2(\mathbb{C},\mathrm{d}^2v)$.
The optical and additional annihilators there are
$\partial_{\bar v}+v/2$ and $\partial_v+\bar v/2$. Their adjoints are
$-\partial_v+\bar v/2$ and $-\partial_{\bar v}+v/2$. Differentiation gives
the two independent oscillator commutators. Acting on the Gaussian with both
creators gives polynomials with leading monomials $\bar v^a v^b$. They span
densely since a Gaussian-weighted orthogonal function has an entire Fourier
transform with all derivatives zero at zero. Thus the embedding adds vacuum
and multiplication implements the measurement. Use the canonical vacuum
annihilators $b_l$ for the optical state times these extra vacua. They are
obtained from passive rotation and single-mode squeezing
$a\mapsto(a-\lambda a^\dagger)/\sqrt{1-\lambda^2}$ on active modes.
The joint number operator in these modes has gap one above this state
$\psi$. Consequently

$$
\operatorname{Var} B\le\sum_l\|[b_l,B]\psi\|^2 .
$$

In replacing $b_l$ by all physical and additional annihilators and creators
the squared cost is at most $e^{2r}$ with $\sinh^2 r=\nu$. On a bit only
$0\leftrightarrow1$ contributes, with coefficient one and squared cost at
most twice the squared maximum change per site. Unread sites commute.
The continuous cost is at most a constant times the mean squared real
gradient in $w$.

For any vector-valued wavefunction $h$, $(\partial\|h\|^2)^2/\|h\|^2 \le4\|\partial h\|^2$ wherever nonzero. Represent $p^\eta$ as such a
squared norm by stacking the projected amplitudes of the original bits
multiplied by square roots of the flip probabilities. Summing the derivative
bounds over reported bits removes those probabilities. The derivatives
are linear combinations of the two pairs of oscillators, with scaling
bounded by $C/\sqrt{d_m}$. Their total squared norms are $O(m+k\nu)$ by
the mean energy. Thus under $p^\eta$ the gradient of its log has squared
mean norm $O(m)$, also under $p^0$ by domination. The Gaussian reference
contributes $4\mathbb{E}\|w\|^2=O(m)$. These calculations are valid first for a
bounded smooth truncation of $B$ of derivative at most one, with a smooth
spatial cutoff equal to one on a ball of radius $N$ and zero beyond $2N$,
gradient $O(1/N)$. The state is a smooth Gaussian vector on the continuous
coordinates, as follows also by differentiating its convergent coherent
expansion on compact sets. The growth estimate and Gaussian tails remove
the cutoff in state norm and in its gradient error. Dominated convergence
for the differences and gradient, or lower semicontinuity of the closed
number form, removes the truncation. This proves the variance claim.

For $U_s=e^{sX}U$ with $X^\dagger=-X$ the state derivative is
$a^\dagger X a\,\psi$ in matrix notation. In the canonical vacuum basis
write $a=C b+D b^\dagger$, with norms at most $\sqrt{1+\nu},\sqrt{\nu}$.
After subtracting a pure phase tangent only the two creations with matrix
$C^\dagger X D$ remain. Their norm is at most
$\sqrt{2\nu(1+\nu)}\|X\|_{\rm F}$ by the two vacuum contractions.
Integrating this speed also bounds TV for any measurement, since half the
integral of the difference of two squared norms is at most the distance of
the unit vectors by Cauchy–Schwarz. In particular

$$
\|P_U-P_{U'}\|_{\mathrm{TV}}\le4(1+\nu)\|U-U'\|_{\rm F}.\tag{S18}
$$

The squared-norm derivative bound above gives second score moment at most
$8\nu(1+\nu)$ for $\|X\|_{\rm F}=1$ for each of $p^0,p^\eta$.
In $\partial_s\mathbb{E}_{p^0} B$, pair $B-\mathbb{E}_{p^0}B$ with the original score
and use domination for the smoothed score from $\partial_s B$.
The resulting Lipschitz bound is $O(\sqrt m\log(m+1))$. For this
differentiation one may integrate the derivative along the path first on
compact sets. The integrals of the absolute differentiated terms are finite
uniformly along the path by the growth estimate, score bounds and Gaussian
moments. Fubini and passage to the full set are then valid.
Equation (E1) gives $O(\log(m+1))$ mean fluctuation of the
conditional mean. We have proved uniformly on the grids

$$
\mathbb{E}|\mathcal L/m-F_m|\le C\log(m+1)/\sqrt m .\tag{S19}
$$

This bounds fluctuations about the finite mean. A rate for its deterministic
bias will not be needed.

**Conditional projections.** Work on a subsequence giving $F$, at an interior differentiability point,
along any grid approximation. Write $\mathcal H=(U,O)$ and
$b=m-i-j$. Subject the $b$ unread modes to a hypothetical simultaneous
heterodyne measurement $W$. For a site $a$ let $D_a$ be its marginal
divergence against $\gamma$ conditional on $\mathcal H$.
Put $\bar D=b^{-1}\sum_a D_a$. The mean tends to $F_g$ since two fixed
width secants in $g$ bound the next grid slope and both tend to $F_g$
as the widths decrease. The slope after one extra continuous measurement
has that same limit. To get convergence in $L^1$, reveal $l=\lfloor hm\rfloor$
more such sites chosen uniformly without replacement for fixed
$0<h<1-f-g$. The expected increase in log density given $\mathcal H$ and
these locations is their joint divergence, bounded below by the sum of
the original one-site divergences by the chain rule. Average over locations
and divide by $l$. The result dominates $\bar D$ pointwise and by
(S19), permutation symmetry and conditional Jensen tends
in $L^1$ to $[F(f,g+h)-F(f,g)]/h$. Send $h$ to zero. This bounds the
positive part of $\bar D-F_g$ by $o(1)$ in mean, and the mean convergence
handles the negative part.

The difference of the two successive slopes just considered is the
conditional mutual information of two distinct unread coordinates, averaged
over the past, hence tends to zero. By Pinsker and Jensen their conditional
joint law differs from the product in mean TV by $o(1)$. Write

$$
v=\mathbb{E}(W\mid\mathcal H),\qquad q_0=\|v\|^2/b,\qquad
C_0=\mathbb{E}[(W-v)(W-v)^\dagger\mid\mathcal H].
$$

We will use

$$
b^{-1}\|W\|^2\to1\text{ in each finite }L^s,\qquad
b^{-2}\mathbb{E}\operatorname{tr} C_0^2\to0,\qquad \mathbb{E}(q_0-p)_+\to0 .
$$

Indeed, after ignoring the past outcomes the unread vector is Gaussian
conditional on $U$. Its mean squared norm divided by $b$ is a compressed
covariance trace of Haar mean one and Lipschitz constant $O(1/\sqrt b)$ by
the Frobenius trace inequality. Apply (E1). At fixed $U$,
diagonalize the real covariance. In each centered moment of order $2l$ of
the normalized squared length, independent centered squares must occur in
groups of at least two, giving $O_l(b^{-l})$. The marginal coordinate
moments are uniformly bounded at every fixed order. In the off-diagonal
covariance replace each variable by its truncation at modulus $A$. The
truncated conditional covariance has mean absolute value at most $2A^2$
times the mean TV just proved and is bounded by $2A^2$. Removal of the
truncation in squared mean costs $O(A^{-2})$ by conditional Jensen,
Cauchy–Schwarz and bounded eighth moments, for both joint and product
terms. Hence $\mathbb{E}|(C_0)_{ab}|^2=o(1)$ for distinct sites. Diagonal entries
cost $O(1/b)$ in the normalized sum. Finally $C_0\succeq d_m I$ by the
coherent first and second moments in each unit direction applied to the
conditional state, since $\langle a^\dagger a\rangle\ge|\langle a\rangle|^2$.
Taking conditional expectations of the length proves the last assertion.

Set $q=q_0\wedge p$ temporarily and take a conditionally independent
copy $W'$ given $\mathcal H$. The Gram matrix of $(v,W,W')$ divided
by $b$ is within $o_P(1)$ of

$$
\begin{pmatrix}q&q&q\\q&1&q\\q&q&1\end{pmatrix}.
$$

Indeed the conditional second moment of the centered cross product is
$\operatorname{tr} C_0^2$, while a cross term with $v$ has second moment at most
$\|v\|^2\sqrt{\operatorname{tr} C_0^2}$. Use the preceding bounds and Jensen for
$q_0^2$. Rotate the unread block and these vectors by a fresh Haar $V$.
The past observations are unchanged, and for the rotated circuit the
conditional laws are pushed forward by $V$ by covariance of the coherent
measurement. The joint distribution is preserved. For fixed vectors the
three projections onto one row of $V$ are given by a row of independent
standard circular normals divided by its Euclidean norm. Before the
division by its length relative to $\sqrt b$, the projections with
$1/\sqrt b$ scaling are jointly proper Gaussian with the normalized Gram
covariance (up to transpose). The relative length tends to one. Uniformly
for Gram matrices in bounded sets the normalization error tends to zero
against bounded Lipschitz tests, by tight second moments before normalization.
Positive square roots vary continuously even at a singular covariance.
Thus in the row averages we can use the comparison triple

$$
Z,\qquad Z+\sqrt{1-q}\,G,\qquad Z+\sqrt{1-q}\,G',
$$

where at the given $q$ the independent circular normals have variances
$q,1,1$. This comparison allows $q$ to remain random.

For clarity, for a bounded real Lipschitz $h$, put
$H(s,q)=\mathbb{E} h(s+\sqrt{1-q}G)$. The mean square of the difference of the
one-site conditional test and $H(v_a,q)$ equals

$$
\mathbb{E}[(h(W_a)-H(v_a,q))(h(W'_a)-H(v_a,q))].
$$

Rotate and apply the triple comparison. The comparison expectation vanishes
by independence given $Z,q$. The unbounded Gram tail is negligible by
tightness, so the square tends to zero. The conditional single-site density
is uniformly bounded and Lipschitz in its argument. Indeed the trace distance
of two coherent projectors is $\sqrt{1-e^{-|z-z'|^2}}\le |z-z'|$
by the expansion of the inner product. Include the factor $1/(\pi d_m)$
and the rescaling by $1/\sqrt{d_m}$. The comparison normal has variance
at least $d$. For a fixed compact set approximate density evaluations by
integrals against translates of a Lipschitz bump of integral one supported
on a ball of radius $\eta$. The bias is $O(\eta)$ uniformly for both laws.
Apply the test comparison on a finite $\eta$-net, then send $\eta$ to zero.
This proves mean uniform density approximation on compacts. On tails,
for either density $a(s)$,

$$
|a(s)\log(a(s)/\gamma(s))|
\le C(1+|s|^2)a(s)+\gamma(s)/\mathrm e .
$$

Fourth moments in expectation, including those of $v_a$ by Jensen,
control the integrals there. Continuity of $x\log x$ on bounded intervals
gives $L^1$ approximation of the divergence.

The Gaussian divergence is $|v_a|^2-q-\log(1-q)$. Average over the
unread sites and use $q_0-q\to0$ in $L^1$. Thus
$-\log(1-q)\to F_g$ in $L^1$ and $0\le F_g\le-\log d$. This argument
also proves, on every prescribed unread subset $B'$ of positive limiting
fraction, that

$$
\mathbb{E}\|v_{B'}\|^2/|B'|\ \longrightarrow\ 1-e^{-F_g}\tag{S20}
$$

by permutation symmetry. The probability of darkness if an unread site
is instead read by threshold is $\pi d_m$ times its conditional scaled
density at zero. It is therefore
$d(1-q)^{-1}\exp(-|v_a|^2/(1-q))+o_{L^1}(1)$.
By the same row comparison $|v_a|^2$ tends in law to $(1-e^{-F_g})X$,
$X$ a unit exponential. Bounded continuity of the binary divergence and
the bit secants prove

$$
F_f=\phi(F_g)\quad\text{almost everywhere in the open triangle}.\tag{S21}
$$

The argument uses differentiability almost everywhere in the interior.
We reach the bits-only edge by continuity of the surface.

**Initial data.** With only heterodyne measurements let $\Sigma_U$ be the $2j$-dimensional
real covariance of the reported vector in the $\sqrt2$ convention.
Gaussian divergence gives $F_m(0,j/m)=\mathbb{E} Z_m$ with
$Z_m=-(2m)^{-1}\log\det\Sigma_U$, since the mean trace is $2j$.
The covariance is a compression of an orthogonal conjugate by the
realification of $U$ of a bounded positive diagonal with common lower
bound. Differentiating along the segment of two covariances gives a
Lipschitz constant $O(m^{-1/2})$ by the Frobenius trace inequality.
Consequently $\log\mathbb{E} e^{m Z_m}=m\mathbb{E} Z_m+O(1)$ by Jensen and integration of
(E1) for $m(Z_m-\mathbb{E} Z_m)$. At zero the Gaussian density gives
$e^{m Z_m}=d_m^{-j}$ times the probability of vacuum on the $j$ sites.
C1 yields

$$
\mathbb{E} e^{mZ_m}=d_m^{-j}\sum_{N\ge0} b_N\,D_{2N}(m-j)/D_{2N}(m).
$$

For $j/m\to z<1$ Stirling's inequalities give (E2) on any bounded
interval of $x=2N/m$, with $O(\log m)$ log error at actual ratios,
including zero by separating zero factorials. Use the largest term, a
linear number of terms and density of the grid. The discarded tail is
exponentially below the $N=0$ term when the interval is large, by Markov
with $\mathbb{E} e^{s n}=[(1-\lambda^2)/(1-\lambda^2e^{2s})]^{k/2}$ at a fixed
$0<s<-\log\lambda$. At $j=m$ only vacuum contributes. Lipschitz continuity
then handles all sequences approaching one.

◦ `app_info.tex:int:optimum (E.1), eq:xz (E5), eq:J (E6) / lines 109--152`

We have now identified the initial surface with $K$ on the entire edge. Its convexity follows from the grid increments just proved. Thus the derivative calculation at this point uses no conclusion from the maximizer argument in entry 03.

#### E.1  The maximizing coordinate and the transition

**Input and output derivatives.** Two scalar functions connect this surface to the reconstruction
algorithm. The first accounts for the remaining photon density.
The second gives the response of a threshold observation.
For $z<1$ the maximizing density and the derivative are specified by

$$
(1+\alpha/x)\left(\frac{1-z+x}{1+x}\right)^2=1+\alpha/\rho,\qquad
K'(z)=\log\frac{1+\rho}{1+x/(1-z)} .\tag{E5}
$$

The $x$ derivative of the objective is half the log of the ratio in the
first equality. The left side tends to infinity at zero and to one at infinity, with
derivative of sign
$(2z-\alpha)x^2+\alpha(3z-2)x-\alpha(1-z)$.
For $2z\le\alpha$ this is negative. Otherwise there is just one change
from negative to positive. Thus there is exactly one transverse crossing.
The envelope derivative follows by differentiation. At $z=1$ the left side
is $x(x+\alpha)/(1+x)^2<1$, hence the maximum there is at zero. For
$z\uparrow1$ the solutions are bounded by $x(0)=\rho$ and must tend to zero.
From $x\le C(1-z+x)^2$ we get $x=O((1-z)^2)$ by absorbing $2Cx^2$.
Thus $K'(1)=-\log d$ by continuity. Substitution and implicit differentiation
give $K(0)=K'(0)=0$, $x'(0)=-2\rho(1+\nu)/(1+\rho)$ and $K''(0)=\rho\beta$.
The curve $K$ is convex by the increment argument. Its derivative is strictly
increasing since it is analytic in the interior, nondecreasing and nonconstant.

For $t=e^u-1$, $a=d(1+t)$, $X$ a unit exponential, one has

$$
J(t)=\phi'(u)=\mathbb{E}\frac{tXa}{e^{tX}-a}
=\sum_{l\ge1}\frac{t d^l(1+t)^l}{(1+lt)^2}.\tag{E6}
$$

In the interior differentiate under the integral on compact parameter
intervals where the log odds grow at most linearly and the differentiated
integrand has an integrable exponential envelope. Use
$\partial_u(e^{-X}a e^{-tX})=\partial_X(X e^{-X}a e^{-tX})$ and integrate
by parts against the binary log odds. The derivative of the log odds is
$-t/(1-ae^{-tX})$ and the boundary terms vanish. Geometric summation
gives the series. Each summand has derivative in $t$ of sign
$1+t+l(l-1)t^2>0$. The integrand is bounded by
$tX/(e^{tX}-1)\le1$, yielding continuous one-sided limits and $J(\rho)<1$.
At zero use geometric domination to obtain
$\phi(0)=\phi'(0)=0$, $\phi''(0)=1/\rho$. Thus $\phi$ is convex.

◦ `sm_info.tex:sm:E101 (S5.1) / lines 283--320`

**Identification.** We use the derivative identities (E5) and (E6),
proved following F2 in the paper, and convexity of $\phi$.
Let $F_*$ denote the maximum in (E4). It is Lipschitz and convex
as a maximum of affine functions with bounded slopes. The tangent inequality
for $K$ gives $F_*(0,g)=K(g)$. At a differentiability point each maximizing
affine function has gradient equal to the gradient of the maximum, so
$F_*$ solves (S21). Put $E=F-F_*$. Almost everywhere
$E_f=H E_g$, where $H$ averages $\phi'$ along the segment joining the two
$g$ derivatives. By separate convexity in $g$ this has a nondecreasing
version in $g$ for almost every $f$, with values in $[0,1]$. The integral
below is Lipschitz in $f$. By absolute continuity on lines, Fubini and
one-dimensional integration by parts for monotone functions,

$$
\frac{\mathrm{d}}{\mathrm{d} f}\int_0^{1-f}E^2\mathrm{d} g
=-E(f,1-f)^2+[H E^2]_0^{1-f}-\int_{(0,1-f)} E^2\mathrm{d}_g H\le0
$$

almost everywhere, using interior endpoint traces for $H$. This integral
starts at zero. Continuity gives equality of the surfaces throughout the
closed triangle. Subsequence uniqueness and (S19) prove
(E4). Failure of uniform grid convergence would supply a
contradictory subsequence by compactness.

For bits alone the Haar mean given the observed count $h$ is uniform
over its locations. By C1 the full count divided by $m$ tends to $p$.
Indeed $n/m\to\rho$ by the number generating function and, given $n>0$,
the count has the hypergeometric law of the number of marked objects
in $n$ draws without replacement from $m$ marked and $n-1$ unmarked objects,
by counting compositions. The prescribed subcount is another hypergeometric
draw, so $h/m\to fp$ by the variance bound $O(m)$. Stirling or the entropy
bound for a sublinear block gives
$\mathbb{E}\log\binom ih=-i[d_m\log d_m+(1-d_m)\log(1-d_m)]+o(m)$.
The count entropy is at most $\log(m+1)$. Thus the divergence of this mean
law from the bit product is $o(m)$. The expected negative part of a log
density under its own law is at most $1/\mathrm e$, by
$-x\log x\le1/\mathrm e$. This proves the $L^1$ change of reference.
□

<a id="step03"></a>

### 03 · F1 · Transverse scalar crossing

Uses entries [02](#step02)  ·  [Back to the list](#sec3)

In this entry $t=e^u-1$ is the argument of (E6). In particular the factors $1+t$, $h=t/(\rho-t)$ and $q=t/(1+t)$ in the rational comparisons are positive in the interior.

◦ `app_info.tex:lem:F1 / lines 153--168`

**Lemma F1 (crossing and curvature).** At $g=0$ the maximizer in (E4) is zero for $f\beta\le1$.
Otherwise for $0\le g<1$ it is the unique interior solution of
$z=g+f\phi'(K'(z))$. At that solution the derivative of the right side
is strictly below one. At $g=1$ the maximizer is one. The maximizing
coordinate is continuous on the triangle. $\mathcal F(f,0)>0$ holds
exactly for $f\beta>1$.

In the variable $u=K'(z)$ the derivative of the objective is
$g+fJ(e^u-1)-z$. The slope comparisons in Supplemental Material, Sec. S5.2 show that every
interior crossing is downward. Their computer-assisted step uses
a $7\times6$ integer coefficient table with one negative entry
controlled analytically, and a second rational sign comparison.
At $g=0$ the initial slope changes sign at $f\beta=1$ since
$K''(0)\phi''(0)=\beta$. This gives the claimed threshold.

◦ `sm_info.tex:sm:E460 (S5.2), eq:Jineq (S22) / lines 321--445`

#### S5.2  The crossing in F1

*Proof.*  Use $0<t<\rho$, $K'(z(t))=\log(1+t)$, $q=t/(1+t)$,
$h=t/(\rho-t)$ and $a=d(1+t)$. Primes on $J,z$ in this proof mean
$t$ derivatives. We first prove

$$
J<\frac{h}{1+h},\qquad
\frac{tJ'}{J}<1-q+h-(1+h)J .\tag{S22}
$$

The integrand in (E6) is strictly below $tXa/(1-a+tX)$ for
positive $X$. The latter is concave in $X$, so its mean is at most
$ta/(1-a+t)=t/\rho$. For the second assertion put
$S_j=\sum_{n\ge0}a^n/(1+nq)^j$. Here
$J=q(1-q)aS_2$, $h=qa/(1-a)$, $tq'=q(1-q)$, $ta'=qa$ and
$tS_2'=S_1-S_2-2(1-q)(S_2-S_3)$. Substitution reduces the claim to

$$
(1+h)S_2-S_1+2(1-q)(S_2-S_3)-(1+h)(1-q)qa S_2^2>0 .
$$

Expand at fixed $q$ in $a$. The constant term is zero. For $n\ge1$
write $x=nq$, $A_i=(1+iq)^{-2}$, $M_j=q\sum_{i=0}^{j-1}A_i$.
The coefficient from the first three terms excluding $hS_2$ is
$x(1-2q-x)/(1+x)^3$. The remaining coefficient, by convolution, is
$q\sum_{i+j=n-1}A_i[1-(1-q)(A_j+M_j)]$.
Left and right sums for the integral of $(1+y)^{-2}$ give

$$
\frac{jq}{1+jq}\le M_j\le\frac{jq}{1+jq}+q(1-A_j).
$$

Thus the bracket is at least $q^2+(1-q)(q+jq)A_j$.
In the symmetric convolution replace $q+jq$ by $(x+q)/2$. For
$l=1+iq$, $r'=1+jq$, use $l+r'=2+x-q$ and

$$
A_i A_j=\frac{A_i+A_j+2/(lr')}{(l+r')^2}
\ge\frac{A_i+A_j}{(2+x-q)^2}+\frac{8}{(2+x-q)^4}.
$$

The resulting lower bound on the coefficient, divided by $x$, is

$$
\frac{1-2q-x}{(1+x)^3}+\frac{q^2}{1+x}
+(1-q)(x+q)\left[\frac{1}{(1+x)(2+x-q)^2}+\frac4{(2+x-q)^4}\right].
$$

For a reproducible finite expansion clear the denominators, obtaining

$$
[(1-2q-x)+q^2(1+x)^2](2+x-q)^4+
(1-q)(x+q)[(1+x)^2(2+x-q)^2+4(1+x)^3].
$$

Set $x=q+Y$, $q=X/(1+X)$ and multiply by $(1+X)^5$. The coefficient
of $Y^i X^j$ is entry $(i,j)$ starting at zero of

$$
\begin{pmatrix}
16&48&72&112&112&32\\24&84&188&336&320&112\\
16&74&210&400&408&160\\9&38&113&260&296&120\\
3&6&31&105&127&50\\0&-1&6&26&30&11\\0&0&1&3&3&1
\end{pmatrix}.
$$

One can check each row first using $2+x-q=2+Y$ and
$(1+X)(1+x)=1+2X+(1+X)Y$. The negative monomial is covered by
$3Y^4+X^2Y^6\ge2\sqrt3 XY^5$. This is strictly positive including
$Y=0$, and absolute convergence gives (S22).

For the input slope put $w=z/(1-z)$, $c=h+q$ and
$D=h(1+h)w^2+2hcw+2c^2$. The density in (E5) is
$x=q/[h(1+w)]$ by the second equality there. Substitution in the first gives

$$
\alpha^{-1}-1=B:=\frac{c(c-w)(hw+c)}{qw(1+h)(hw+2c)},\qquad 0<w\le c .
$$

Here $B_w=-c^2D/[qw^2(1+h)(hw+2c)^2]<0$.
With $th'=h(1+h)$, implicit differentiation gives

$$
\begin{aligned}
R(w):=\frac{tz'}z
&= -\frac{h(1+h)B_h+q(1-q)B_q}{w(1+w)B_w}\\
&=1-q+h-(1+h)z+\frac zD\big[
h(1+h)(h-w)+q\{h^2(w^2+2w+3)\\
&\qquad\qquad+h(w^2+1)\}+2q^2 h(w+2)+2q^3\big].
\end{aligned}
$$

The partial derivatives include $c=h+q$. If $z\le J$ then $w<h$ and
$R(w)>tJ'/J$ by (S22). To compare when $z\ge J$, hold
$h,q$ fixed. The derivative of $wR(w)$ times $[(1+w)D]^2$, at
$w=cY/(1+Y)$, multiplied by $(1+Y)^4/c^4$, has coefficients in
increasing powers of $Y$ given by

$$
\begin{gathered}
4(h+1-q),\quad4(3h^2+(7-2q)h+4(1-q)),\\
2(3h+4)(2h^2+(5-q)h+3(1-q)),\\
4(h+1)(h+2)^2(h+1-q),\quad2(h+1)^3(h+2)(1-q).
\end{gathered}
$$

For instance this expansion uses the numerator $N=wR(w)(1+w)D$
and the polynomial $N'[(1+w)D]-N[(1+w)D]'$ before substitution.
All coefficients are positive, including the leading one for the endpoint
$w=c$. Thus $wR(w)$ increases from zero, in particular $z'>0$.
Compare at $w=J/(1-J)<h$, where the preceding bound on $R$ holds
by its explicit formula. This gives $tz'/(1-z)>tJ'/(1-J)$ when $z\ge J$.

In the variable $u=K'(z)$ the objective has first derivative
$g+fJ(t)-z(t)$. At an interior zero,
$f\le z/J$ and $f\le (1-z)/(1-J)$ since $0\le g\le 1-f$.
Thus its derivative in $t$ is strictly negative there by the two comparisons.
For $0<g<1$ the endpoint signs are positive and negative since $J(\rho)<1$.
All roots cross strictly downward, so there is just one. For $g=0$,
$z/J\to1/\beta$ at zero and $z/J$ is strictly increasing wherever
$z/J\le1$. Every component below one must start at zero, since a crossing
of one can only be upward. The terminal ratio exceeds one. Thus the
derivative is negative throughout if $f\beta\le1$, and changes from positive
to negative exactly once otherwise. This includes the case of equality by
strict increase on any proposed initial component. The value at zero is zero
for $g=0$, proving the sign. For $g=1$ use strict convexity of $K$ and
the supporting tangents. Compactness and uniqueness imply continuity of
the maximizer.  □

**What is locally strict.** At an interior optimum the second derivative in $u$ is
$(1+t)(fJ'-z')<0$. Also $K''=1/[(1+t)z']>0$ there.
The second derivative in $z$ at that point is the displayed negative
quantity times $(K'')^2$. By continuity there is a common negative upper
bound on a closed interval about that optimum for all nearby physical
parameters and measurement fractions in the triangle. The gap outside
the interval stays positive after shrinking the parameter neighborhood,
by uniqueness and compactness. On compact subsets of this regime the
bounds can be chosen uniformly by a finite cover. The interval and slope
bounds at one strict point can also be obtained by searching strict rational
brackets and using the geometric series tails locally where $a<1$.
At $g=0,u=0$ the right second derivative is $(f-1/\beta)/\rho$.
The curvature is local: it degenerates at criticality. The surface in $(f,g)$ itself is convex and along a segment
with constant optimizer it is affine. Its first derivatives in the open
triangle are $\phi(K'(z)),K'(z)$ by sandwiching a difference quotient
between the two optimizing affine slopes and using continuity. In
particular (S20) applies at every interior point.

**Consequence for the full reading.** At $f=1,g=0$ the right side has derivative $\phi''(K'(z))K''(z)<1$ at the positive solution. Since $0<K'(z)<-\log d$, $d<\gamma<1$ and $0<q<p$. Substituting $K'=-\log\gamma$ in (E5) gives $1+x/(1-z)=\gamma/d$ and therefore $x=cu$. The inequality $a_0<p$ uses $d/\gamma>d$, while $p\le\nu/(1+\nu)=\lambda^2<\lambda$. This verifies the input interval for entry 05.

<a id="stepX2"></a>

### X2 · Schultz · Strong convergence of three real Gaussian matrices

◦ `sm_inverse.tex:sm:G48 (S7.1) / lines 61--68`

Use Hanne Schultz, *Non-commutative Polynomials of Independent Gaussian Random Matrices. The Real and Symplectic Cases*, [arXiv:math/0308192v1](https://arxiv.org/abs/math/0308192v1), Theorem A (p. 3, normalization on p. 2), with three GOE and zero imaginary variables. For each $m$ let $X,Y,Z$ be independent real symmetric $m\times m$ matrices with independent centered Gaussian upper triangular entries of variance $1/m$ off the diagonal and $2/m$ on it. For a variance-one free semicircular triple $(x,y,z)$ in a faithful tracial model, almost surely, simultaneously for noncommutative polynomials $P$,

$$
\lim_{m\to\infty}\|P(X,Y,Z)\|=\|P(x,y,z)\|.
$$

Here freeness means that alternating products of trace-centered elements from successively different generated algebras have trace zero. A variance-one semicircular variable has density $\sqrt{4-s^2}/(2\pi)$ on $[-2,2]$. The extension to matrix coefficients, the trace computation and the passage to complex Haar matrices are supplied in entry 04. The discussion after Theorem 1.2 of Collins and Male mentioned at this location is background. The norm input used here is Schultz alone.

<a id="step04"></a>

### 04 · F7 · Inverse on a disk, sparse compressions and clipped logarithm

Uses entries [X1](#stepX1), [X2](#stepX2)  ·  [Back to the list](#sec3)

**Order of the two inverse estimates.** First fix the disk for the inverse. The accuracy of its compression, the allowable test dimension and family size, and the tolerances for perturbing the lists are chosen afterwards. The deterministic lists in the lemma can later be random by conditioning if the remaining rotation is still Haar. This independence condition will be enforced by disintegration.

◦ `app_inverse.tex:lem:F7, eq:logint (G1) / lines 9--54`

A paired diagonal is a real symmetric map on $\mathbb{C}^m\simeq\mathbb{R}^{2m}$ diagonal
on the two real quadratures of each site in a unitary basis. Write
$\langle T\rangle=(2m)^{-1}\operatorname{tr}_{\mathbb{R}}T$ and use the same brackets for a
limiting trace. We complexify the real matrices when evaluating a scalar
resolvent at complex $v$. Coordinate subspaces indexed by sites include
both quadratures.

**Lemma F7 (Haar inverse and compressions).** Let $L,D$ be deterministic real symmetric maps of norm at most $K_0$
and $\langle L^2\rangle\langle D^2\rangle\le\chi<1$.
Let $H=VLV^\dagger$ for a complex Haar unitary between the spaces.
Admissibility at $\tau$ requires
$|\langle L\rangle|,|\langle D\rangle|\le\tau$, and each map equal to
a paired diagonal plus a symmetric map of real rank at most $\tau m$.
There exist $B>1,C<\infty,\tau_*,c_*>0$, depending only on $K_0,\chi$,
such that for admissibility at $\tau_*$ and all sufficiently large $m$

$$
\sup_{|v|\le B}\|(I-vHD)^{-1}\|\le C
\quad\text{except with probability at most }e^{-c_*m}.
$$

Fix $1<b<B$. There is $c_1>0$ depending only on the same data and $b$
such that for each fixed $0<\varepsilon<1$ one can choose
$0<\tau\le\tau_*$ and then $m_0$, with the following consequence for
all admissible lists at $\tau$ and $m\ge m_0$. For any predetermined
family of at most $\exp(c_1\varepsilon^2 m)$ subspaces of dimension at most
$c_1\varepsilon^2 m$ each,

$$
\sup_{E,\ |v|\le b}
\|P_E(I-vHD)^{-1}H P_E\|\le\varepsilon
$$

together with the inverse bound, except with probability at most
$\exp(-c_1\varepsilon^2m)$. Real subspaces are complexified in this formula.

For any fixed $0<\kappa<1/C$, then any fixed $\omega>0$, sufficiently small
$\tau$ gives

$$
\left|\frac1{2m}\sum_{i=1}^{2m}\log\max(s_i(I-HD),\kappa)\right|\le\omega\tag{G1}
$$

outside a set of probability $\le\exp(-c_\omega m^2)$ at large $m$, where
$s_i$ are singular values. This last event is simultaneous for admissible
$D$ diagonal in real symmetric two-by-two blocks in one prescribed basis,
up to the rank error. $L$ remains deterministic. Here $c_\omega$ may also
depend on $\kappa,K_0,\chi$.

◦ `sm_inverse.tex:sm:G48 (S7.1) / lines 9--60`

#### S7.1  Proof of the Haar inverse estimate F7

*Proof.*  We take $0\le\chi<1$ since the other case is empty.

**Finite words.** For a fixed length use centered bounded symmetric factors alternately of
the form $V T V^\dagger$ and $T'$ with deterministic multipliers.
For words beginning and ending with the conjugated side the bilinear
means on deterministic unit vectors are $O(m^{-1/2})$ uniformly.
Here and below constants for a word can depend on its length and a common
operator norm bound. To prove this, transport the vector from right to
left, revealing the image of one new complex direction at a time.
Conditional on the pairs already exposed, the unused map is Haar on the
complex complements, by invariance under their unitaries. Ignore queries
of zero fresh length. For a fresh image direction $u$, uniform on a
complement of complex dimension $M=m-O(1)$,

$$
\mathbb{E}(u^\dagger T u)=O(1/m),\qquad
\mathbb{E} |u^\dagger T u|^2=O(1/m).
$$

The real mean is the real normalized trace on that complement and the
imaginary mean vanishes because the complex structure is skew and the
compression symmetric. The second bound follows by (E1)
on real and imaginary parts with Lipschitz constant at most $2\|T\|$.
For every previously exposed unit vector $p$,
$\mathbb{E}|p^\dagger T u|^2\le 2\|T\|^2/M$ by isotropy in the real sphere.
Each step transports the old-span part isometrically and the fresh part
to a bounded length times $u$. After the next multiplier the expected
norm of the projection on the enlarged exposed span is at most the old
expected error times the norm bound plus $O(m^{-1/2})$, by these estimates
on an orthonormal basis. Starting with zero error proves the induction
without dividing by a small fresh length. The final fresh image has mean
absolute overlap $O(m^{-1/2})$ with the test vector, which proves the claim.
Splitting complexified tests into real and imaginary parts only changes
the constant. Interchanging the spaces is allowed since $V^\dagger$ is Haar.

Summing over a deterministic orthonormal basis gives vanishing mean
normalized trace for every alternating centered word, absorbing one
deterministic endpoint into a test for an even word. This proves scalar
freeness in moments when the separate moments converge, by applying it
to centered powers. Telescoping bounds the Lipschitz constants for fixed
bilinear words and normalized trace words by $O(1)$ and $O(m^{-1/2})$
respectively, since normalized trace costs at most $1/\sqrt{2m}$ times
Frobenius norm. Hence fixed deviations cost $\exp(-c m)$ and
$\exp(-c m^2)$. If the traces of the factors are at most $\tau$ in
absolute value, subtracting them changes any of these fixed words by
$O(\tau)$ in operator norm. These statements apply without any paired
diagonal hypothesis.

**Strong convergence for continuous profiles.** First let the two pairs of quadrature lists be fixed continuous functions
of $j/m$, $1\le j\le m$, centered in the limit. We need norm convergence
for the pair $(H,D)$, in addition to moment convergence. The external input is X2.

◦ `sm_inverse.tex:eq:word (S27) / lines 70--354`

Here are the trace and extension details. In the expected normalized
trace of a word of length $2s$, Gaussian pairings require equal colors
and identify endpoints of each paired edge of the trace cycle in one
of the two possible orders, from the covariance
$(\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/m$ for entries $ij,kl$.
There are at most $s+1$ free vertices since the quotient graph is
connected with at most $s$ edges. The power of $m$ is the number of
vertices minus $s+1$. Equality requires a tree traversed twice,
necessarily in opposite directions on each edge. Cutting at a leaf
removes two adjacent paired steps, so the leading pairings are exactly
the noncrossing equal-color pairings, each with coefficient one by the
reverse construction. Odd moments vanish. In the variance expansion only
pairings connecting the two cycles remain and the same connected bound
with two trace divisors gives $O(m^{-1})$. These are the moments of the
free semicircular triple (equivalently the recursion pairing the first
letter and independently matching the two resulting intervals).
In particular the empirical cdf of each variable tends in probability
to the semicircle cdf $F_{\rm sc}$, by polynomial approximation on a
fixed compact spectral interval using the norm theorem. Trace and norm
convergence extend to continuous functions of individual variables by
that approximation. For norm convergence with fixed matrix coefficients,
the polynomial evaluation map into bounded matrix sequences modulo
norm-null sequences is an isometric $*$-homomorphism on the generated
limiting algebra by the norm theorem. On every fixed matrix amplification
it remains injective entry by entry, hence isometric by the $C^*$ identity.
Repeating on every subsequence gives convergence, since the quotient norm
is the limsup. One can work throughout on probability-one subsequences
with all the required trace convergences.

Apply the two profiles of $D$ to $F_{\rm sc}(X)$ and those of $L$ to
$F_{\rm sc}(Y)$ in the two-by-two real representation. Conjugate the latter
by the realification of $\exp(i\pi F_{\rm sc}(Z))$, using cosine and
sine in the two-by-two blocks. The resulting pair therefore has a joint
norm and trace limit with faithful trace, in a matrix algebra over the
semicircular model. In the real eigenbases of $X,Y$ the lists approach
the prescribed lists in supremum norm. Indeed the empirical cdfs converge
uniformly in probability by monotonicity on a finite mesh and continuity
of the limit, so the ordered transformed eigenvalues differ uniformly from
$j/m$ by $o_P(1)$. The connecting unitary is
$O_1\operatorname{diag}(e^{i\theta_j})O_2$, where, conditional on the ordered
eigenvalues and the eigenbasis of $Z$, the orthogonals are independent
Haar by orthogonal invariance of the independent GOEs and random eigenvector
signs. Repeated eigenvalues have zero probability by the nonzero
discriminant polynomial. Also $\max_j|\theta_j-\pi j/m|=o_P(1)$.

For a complex Haar $V$, the real and imaginary parts of $V^T V$ are
commuting symmetric matrices, since it is symmetric unitary. Diagonalize
them simultaneously and take ordered square-root angles in $[0,\pi)$.
Removing those phases and the right orthogonal leaves a unitary complex
orthogonal matrix, hence a real orthogonal. Independent external Haar
orthogonals on the two sides preserve the law and angles, so both factors
in this representation can be taken independent Haar given the angles.
For each fixed positive $r$, $m^{-1}\operatorname{tr}_{\mathbb{C}}(V^T V)^r$ has mean zero
by phase invariance and Lipschitz constant at most $2r/\sqrt m$.
Equation (E1) and trigonometric approximation give convergence
of the angle empirical law to uniform on $[0,\pi)$ in probability,
as the cut point is null in the limit. A finite mesh gives the same
quantile estimate. Couple the two representations using the same
orthogonals. The operator-norm difference is $o_P(1)$ by the angle bound
and continuity of the profiles. This proves the required strong limit in
probability. The centered word argument establishes scalar freeness of
the two variables in this two-by-two representation.

**A norm estimate.** For centered factors $T_1,\ldots,T_l$ from alternating free algebras
with faithful trace, denote the trace norm of degree two by $\|\cdot\|_2$.
Then

$$
\|T_1\cdots T_l\|\le(l+1)\prod_i\|T_i\|_2+
\sum_i\|T_i\|\prod_{j\ne i}\|T_j\|_2 .\tag{S27}
$$

In the trace Hilbert space of the generated algebra the vacuum and
alternating tensors of centered factors span densely by successive
centering. Their inner products are tensor inner products for matching
sequences and zero otherwise. To see this, multiply the adjoint of the
first word by the second. Different adjacent algebras at the junction
give a centered alternating trace, zero. For matching algebras split
the product at the junction into its trace and centered part. Only the
trace contributes, giving the recursion. Left multiplication by a
centered factor creates on the vacuum or a word starting on the other
side. On a matching first slot it contracts to the scalar part or
multiplies and projects to the centered part. Creation and contraction
have norm at most $\|T_i\|_2$ by the tensor formula and trace
Cauchy–Schwarz, and centered multiplication at most $\|T_i\|$.
In a product read from the right, after the first creation or centered
multiplication all later steps create by alternation. Thus there are
$l+1$ possible splits into contractions and creations, or one centered
multiplication at a specified position. Summing the norm bounds gives
(S27) since the left representation is faithful.

Put $K=2(1+K_0)$, $\chi_1=(1+\chi)/2$ and choose
$1<B<b_1<b_0$ with $b_0\sqrt{\chi_1}<1$, for example by
dividing the interval from one to $1/\sqrt{\chi_1}$ into four
equal parts. Fix $1<b<B$ for the compression claim.
For limits with norm bounds $K$ and product of second moments at most
$\chi_1$, (S27) bounds $b_0^l\|(HD)^l\|$ by

$$
b_0^l\{(2l+1)\chi_1^{l/2}+2lK^2\chi_1^{(l-1)/2}\}.
$$

Consequently, with $r_0=b_0\sqrt{\chi_1}$ in this paragraph, the sum
of all the power bounds, including the zeroth, is at most

$$
S_0=\frac{1+r_0+2b_0 K^2}{(1-r_0)^2}.
$$

Indeed sum $(2l+1)r_0^l+2l b_0 K^2 r_0^{l-1}$ over $l\ge0$.
The series for the inverse in the limiting algebra converges absolutely
and uniformly for $|v|\le b_0$ and has norm at most $S_0$.

To transfer this estimate use the statistic
$Z=\min_{|v|\le b_0}s_{\min}(I-vHD)$. At fixed $v$ the least
singular value converges in probability to the corresponding lower
spectral bound in the limiting model. Indeed if $T=I-vHD$ and
$M=(1+b_0 K^2)^2$, its square is $M-\|MI-T^*T\|$ by positivity.
This uses only polynomial norm convergence. The finite and limiting
lower bounds are $K^2$-Lipschitz in $v$, by testing on all unit vectors
in the respective faithful representations. A finite mesh gives
convergence of the minima. In particular for fixed profiles
$\mathbb{E} Z\ge3/(4S_0)$ eventually by boundedness. The minimum itself is
$2b_0 K^2$-Lipschitz in $V$ by telescoping. Hence

$$
\Pr\{Z<1/(2S_0)\}\le
2\exp[-m/(768 b_0^2 K^4 S_0^2)]
$$

by (E1). The constants in the exponent depend only on
$K_0,\chi$. The onset for a particular pair of profiles is qualitative.

**Uniform reduction to finitely many profiles.** We give the order of choices to handle possible outliers of the lists.
For small $\zeta>0$ assume $\tau_*\le\zeta$. Clip the paired parts to
$[-K_0,K_0]$. If the exceptional rank is $r$, at most $r$ eigenvalues
can lie above the interval and at most $r$ below, by the min–max principle
on the kernel of the perturbation. The new rank error is at most $3r$
and has norm at most $2K_0$. Reorder pairs in a square grid of cells
of diameter $\le\zeta$ in $[-K_0,K_0]^2$. If there are $N$ cells, replace
their fractions by multiples of $1/J$ summing to one, each changed by
at most $1/J$, where $J\ge 4N/\zeta$. This is done by rounding down,
then rounding up the largest remainders. Use constant representatives
on successive intervals of the specified lengths. Interpolate linearly
just across their boundaries on intervals of total length at most $\zeta$
and subtract the limiting scalar trace from both profiles. This is a
finite set of choices fixed independently of $m$.

After a permutation, for all but $O(\zeta m)+O(N)$ pairs the list and
the profile before centering differ by at most $\zeta$, by matching
within cells and discarding interpolation sites. The trace subtracted is
$O_K(\zeta+N/m)$ from the trace and rank bounds. Consequently each actual
map is the corresponding centered profile at the mesh, plus an error of
norm $O_K(\zeta+N/m)$ and a symmetric error of bounded norm supported
on a deterministic subspace of real dimension $O_K(\zeta m+N)$.
The bounds here can for example be obtained by counting $2N$ endpoint
roundings for the original intervals and $2N$ for the interpolations,
then adding $N m/J+\zeta m$ unmatched sites and the clipped rank.
The mesh moments of the finite profiles approach their integrals.
Telescoping the squares and bounding the normalized trace of a rank $r$
map by $r\|\cdot\|/(2m)$ shows that the limiting profile second-moment
product is $\le\chi_1$ for all pairs used, by taking $\zeta$ sufficiently
small and $m$ sufficiently large. Absorb the norm errors first into the
profile matrices. By telescoping $HD$ the minimum
singular value changes by at most $O_K(b_0(\zeta+N/m))$, which we
make at most $1/(4S_0)$. Thus on $|v|\le b_0$ the inverse norm with
these intermediate matrices is at most $C_0=4S_0$.
We may take the maximum onset of the finitely many norm estimates.

**A compression estimate given an inverse bound.** Suppose a deterministic pair of multipliers of norms $\le K$ has inverse
bound $A$ on a disk of radius $r_2$, with failure probability at most
$e^{-c m}$. Take $r_1<r_2$ fixed. On the good set, Cauchy's formula gives
$\|(HD)^j\|\le A r_2^{-j}$. Thus
$R_v=(I-vHD)^{-1}H$ on $|v|\le r_1$ is approximated through degree $d_0$
by $\sum_{j=0}^{d_0}v^j(HD)^jH$, with error at most
$AK(r_1/r_2)^{d_0+1}/(1-r_1/r_2)$. For an accuracy $0<e<1$ make this
$<e/100$. For fixed unit tests the real and imaginary parts of the
bilinear form of $R_v$ are bounded by $AK$ and Lipschitz on this good
set with constant at most
$2K(A+r_1 A^2K^2)$ in $V$. This follows from the inverse identity between
the two endpoints, without requiring a path in the good set. Extend each
part with the same Lipschitz constant by the infimum of its values plus
that constant times distance, then clip to $[-AK,AK]$. Its mean has
magnitude $<e/25$ for sufficiently small absolute trace bounds and large
$m$. Indeed the polynomial terms have mean $O_{d_0,K,r_1}(m^{-1/2}+ |\langle L\rangle|+|\langle D\rangle|)$ by the odd word estimate, and
outside the good set the bounded extension and the fixed polynomial cost
$O_{d_0,K,A,r_1}(e^{-c m})$ in expectation (here the exponential is in
base $\mathrm e$).

Equation (E1) gives an exponent proportional to $e^2 m$
with constant independent of $d_0$. A $1/4$-net of the complexified unit
sphere in dimension $s$ has size $\le9^{2s}$ by disjoint balls, and
testing on both nets bounds the operator norm by twice the largest
bilinear value, by two triangle inequalities. Take deviations $e/12$ on
each real and imaginary part. A disk mesh of spacing at most
$e/[8(1+A^2K^3)]$ suffices, since the inverse identity gives Lipschitz
constant $A^2K^3$ in $v$ for $R_v$. The mesh size is independent of $m$.
Union bounding gives compression $\le e$ on any predetermined family
of size $\le\exp(c' e^2 m)$ and dimensions $\le c'e^2 m$, except with
probability $\le\exp(-c'e^2m)$, at large $m$. Take $c'$ small compared
to $c$ and to the concentration coefficient divided by $2+4\log9$.
This separates the accuracy dependence of the trace tolerances and size
threshold from the coefficient in the exponent.

**Restoring the rank errors.** Apply the preceding estimate with $(r_1,r_2)=(b_1,b_0)$ on the output
exceptional space $P$ (also denoting its projection) at fixed accuracy
$e<1/(4Kb_0)$. Write $D_{\rm new}=D+E$, $E=PEP$ and $\|E\|\le 2K$.
For $u=(I-vH D_{\rm new})^{-1}f$ the defining equation is equivalent to

$$
u=(I-vHD)^{-1}f+vR_v E Pu .
$$

After projection it has a unique solution for $Pu$ of norm $\le2C_0\|f\|$,
since $\|v P R_v P E\|\le1/2$. Substitution gives a full inverse bound
$C_1=C_0(1+4b_0 C_0 K^2)$. For the input rank error use
$(I-v V^\dagger D_{\rm new} V L)^{-1}$, which has the same uniform bound
on the disk by adjoint and conjugation. Here $L$ still denotes the
intermediate list and $D_{\rm new}$ is deterministic. Apply the compression
estimate in these reversed coordinates with $(r_1,r_2)=(B,b_1)$
on the deterministic input exceptional space at the same fixed accuracy.
Restoring that rank term gives $C_2=C_1(1+4b_0 C_1 K^2)$ on $|v|\le B$.
All length, trace and dimension requirements in these two uses are fixed
independently of $\zeta$. Choose it small enough for them, for the singular value perturbation and for the
second moments, then $\tau_*\le\zeta$ and the common onset.

For an explicit exponent after these restorations take $C=2C_2$.
Uniformly over the lists just considered, the minimum singular value
on $|v|\le B$ is at least $1/C_2$ with probability at least $3/4$
eventually. Apply the same Lipschitz estimate for this minimum as for
$Z$, with $S_0$ replaced by $C_2$ and $b_0$ by $B$. This gives
the first assertion with
$c_*=1/(1536 B^2 K^4 C_2^2)$ at large $m$, absorbing the factor two.
Apply the compression estimate to the actual lists at $(b,B)$ for
the requested $\varepsilon$. For example with
$L_*=2K(C+b C^2K^2)$ one may take

$$
c_1=\frac{\min(c_*,1/(1728 L_*^2))}{8(2+4\log9)} .
$$

Indeed the deviations $\varepsilon/12$ in (E1) have
coefficient $1/(1728 L_*^2)$, the log cost of the sphere and family
nets is at most $c_1(1+4\log9)\varepsilon^2m$, and the disk mesh and
constant factors are absorbed eventually at each fixed accuracy.
This proves the first two claims and explains why the inverse constant
precedes the compression accuracy.

**The simultaneous clipped log.** For fixed deterministic admissible lists, on the inverse event all singular
values at $v=1$ exceed $\kappa$ and

$$
\frac{1}{2m}\log|\det_{\mathbb{R}}(I-HD)|
=-\sum_{j\ge1}\frac{\langle(HD)^j\rangle}{j}.
$$

Indeed the spectral radius is $\le 1/B$ and the series tail is bounded by
$\sum_{j>J} CB^{-j}/j$ by Cauchy's formula. One can also obtain the
identity by summing the scalar log series over complex eigenvalues with
multiplicity and taking real parts. The clipped functional is bounded
everywhere. Discard a fixed small series tail and use the even word
estimate on the finite sum, adding the bounded costs on the exceptional
set. Thus its mean is within $\omega/4$ of zero by choosing $\tau$ small
and $m$ large. For singular values in decreasing order,
$\sum_i (s_i(A)-s_i(B'))^2\le\|A-B'\|_{\rm F}^2$.
For example, apply the eigenvalue inequality to symmetric dilations with
off-diagonal blocks $A,A^*$ and $B',B'^*$. The eigenvalue inequality
follows by expanding the squared difference in the two eigenbases and
bounding the mixed term by its ordered pairing, since squared overlaps
form a doubly stochastic matrix. Hence the clipped functional has Lipschitz
constant $O_K(1/(\kappa\sqrt m))$ in $V$, giving tails
$\exp(-c_{\omega,\kappa,K}m^2)$ by (E1).

For simultaneity, clip the block part as before. Cover its bounded
two-by-two symmetric blocks in operator norm to fixed error $\eta$ on
each site, using at most $(1+C_K/\eta)^{3m}$ cells. Use as representative
in each nonempty cell an actual admissible $D$ including its rank error.
Two members differ by a map of norm $\le2\eta$ and a map of rank
$\le6\tau m$ and norm $\le4K$. Thus the functional changes by
$O_K((\eta+\sqrt\tau)/\kappa)$ by the same singular value inequality.
Choose $\eta,\tau$ small and union bound on the representatives. This
proves (G1) also for a choice of $D$ depending on $V$.
The proof works for any prescribed block basis in the statement.
□

For sparse site sets of size $\le s m$, $s\le1/2$, the logarithm of their
number is at most $m[-s\log s-(1-s)\log(1-s)]$, by the binomial expansion.
Thus one may take $s=c_2\varepsilon^2/\log(\mathrm e/\varepsilon)$ with
sufficiently small $c_2$ in the compression claim. Projecting to a fixed
complement and adjoining finitely many fixed test vectors costs at most
that fixed number in dimension. The exponents here are obtained by fixed
inequalities, while the onset for strong norm convergence is existential.

<a id="step05"></a>

### 05 · F8 · Centering and strict derivative product

Uses entries [03](#step03)  ·  [Back to the list](#sec3)

◦ `app_inverse.tex:sec:F9 (G.1), lem:F8 / lines 63--115`

#### G.1  The conditioned block

For the rest of the field analysis suppose $\beta>1$, so $\alpha<1$.
Take the F1 maximizer at $(1,0)$, and define

$$
q=1-e^{-K'(z)},\quad\gamma=1-q,\quad c=1-z,\quad
t=d/\gamma,\quad {a_0}=1-t,\quad u={a_0}/t,\quad\ell=q/\gamma .
$$

Thus $0<q<p$, $0<{a_0}<p<\lambda$ and the density in (E5) is $cu$.
Here ${a_0}$ is the central tilt. On active real, active imaginary
and inactive quadratures the input covariance (in the $\sqrt2$
convention), limiting fractions and filter are

$$
C=(d/(1-\lambda),d/(1+\lambda),d),\quad
f_s=(\alpha/2,\alpha/2,1-\alpha)_s,\quad
L_s=\frac{C_s-\gamma}{zC_s+c\gamma}.
$$

The three $L_s$ are distinct by strict monotonicity in $C_s$ and nonzero
by $0<{a_0}<\lambda$. Brackets for these lists use the weights $f_s$ at
the limit. At finite size $L$ acts on the actual quadratures.
For a scaled field $w\in\mathbb{C}^m$ and bits $S$ define

$$
\begin{gathered}
T_i=|w_i|^2/\gamma,\quad R_i=t e^{-T_i},\qquad
\mathcal M_i=\mathbf{1}_{i\in S}\,w_i/(1-R_i),\quad B=\mathcal M-cw,\\
H=ULU^\dagger,\quad F=w-HB,\quad D=B'(w),\quad J=I-HD .
\end{gathered}
$$

$J$ here is a real Jacobian, distinct from (E6). All site derivatives
through order two are bounded at this point and on a small fixed parameter
neighborhood since $1-R_i\ge {a_0}>0$ and polynomials times $e^{-T_i}$ are
bounded. The site maps have at most linear growth. Write
$\|w\|_m=\|w\|/\sqrt m$.
The target law is $w\sim\mathcal{CN}(0,q)$ with conditional dark
probability $R=t e^{-|w|^2/\gamma}$. Its marginal dark probability is $d$.
A record is typical at tolerance $e$ if its site empirical law of field
and bit has bounded Lipschitz distance $\le e$ from this law and second
moment error $\le e$. The tests in the distance have sup norm and Lipschitz
constant $\le1$ with Euclidean plus discrete distance. Weak convergence
and convergence of second moments imply convergence for every continuous
test of at most quadratic growth. Indeed use the bounded truncations
$\min(|w|^2,A)$ and then let $A$ increase to bound the remaining squared
mass. Every use at a fixed tolerance with strict slack follows by this
truncation and compact approximation or by contradiction along tolerances
tending to zero. The same convention applies to tuples of scaled columns.

**Lemma F8 (input and output identities).** Write $l_2=\langle L^2\rangle$ at the limit and $d_2$ for the limiting
normalized real trace of $D^2$. For tolerances tending to zero,

$$
\begin{gathered}
\langle L\rangle=0,\quad \langle D\rangle\to0,\quad l_2d_2<1,\\
\mathbb{E}\bar wB=zq,\qquad \mathbb{E}|B|^2=b_0=z(z+c\gamma),\qquad
K(z)-zK'(z)=\log\gamma-\langle\log(zC+c\gamma)\rangle .
\end{gathered}
$$

◦ `sm_inverse.tex:sm:G455 (S7.2), eq:w5input (S28) / lines 364--423`

#### S7.2  Identities for F8

*Proof.*  The input identities hold on the interior input curve
$Q(z)=1-e^{-K'(z)}$, $\gamma=1-Q(z)$, $c=1-z$, with ${a_0},u$ varying
accordingly. In fact $L_s=(\lambda_s-{a_0})/(1-a_0z-c\lambda_s)$,
$\lambda_s=\lambda,-\lambda,0$. Putting $b=1-a_0z$ gives

$$
b(b^2-c^2\lambda^2)\langle L\rangle
=\alpha c\lambda^2 b-a_0b^2+(1-\alpha)a_0c^2\lambda^2=0
$$

by (E5) at $x=ca_0/(1-{a_0})$, after multiplying by
${a_0} b^2\lambda^2$ in that equality. Thus
$\langle\gamma/(zC+c\gamma)\rangle=1$, from
$1-zL=\gamma/(zC+c\gamma)$. Also $1+cL=C/(zC+c\gamma)$ and
$\langle C\rangle=1$. Both sides of the last identity in the lemma
vanish at zero and have derivative $z\gamma'/\gamma$. Differentiating
$\langle L\rangle=0$ gives

$$
Q'(z)=\frac{\gamma l_2}{1-zc l_2},\qquad
1-zc l_2=\langle(1-zL)(1+cL)\rangle
=\langle\gamma C/(zC+c\gamma)^2\rangle>0 .\tag{S28}
$$

At full readout write $h=\mathbf{1}_{\rm click}/(1-R)-1$ and
$r_1=R/(1-R)$. Under the target $T=\ell X$ with $X$ unit exponential,
and $h$ takes values $-1,r_1$ of probabilities $R,1-R$. Its conditional
mean is zero and second moment $r_1$. Then $B=(z+h)w$ gives the stated
moments since $\mathbb{E} T r_1=z$ by (E6). The tangential and radial
eigenvalues of $D$ in the site phase are $z+h$ and
$z+h-2\mathbf{1}_{\rm click}TR/(1-R)^2$. Their mean gives limiting trace zero.
For a uniform norm estimate note that
$TR/(1-R)\le T/(e^T-1)\le1$ with the continuous convention at zero.
Thus on a click the radial entry before subtracting $c$ has modulus
at most $1/(1-R)$ and $\|D\|\le c+1/{a_0}$ for all records.
For the square use

$$
C_j=\mathbb{E}[T^jR/(1-R)^2]\quad(j=1,2),\qquad K_i=\mathbb{E}[T^2r_1^i]\quad(1\le i\le3),
\qquad C_2=K_1+K_2.
$$

Here $C_j$ with a numerical index denotes an integral. A sector index on $C$ denotes the input variance.
For $J_{\rm out}(\ell)=\phi'(\log(1+\ell))$,

$$
\begin{aligned}
\ell J_{\rm out}'(\ell)&=z+qC_1-C_2,\qquad
\mathbb{E} r_1=C_1+z/\ell,\\
2(K_2+K_3)&=2C_1-C_2/q,\qquad K_1=\ell(2z-C_2).
\end{aligned}
$$

The first derivative holds by $\ell\partial_\ell R=(q-T)R$ at fixed
$X,d$. For the other three identities apply $\mathbb{E} f'(T)=\mathbb{E} f(T)/\ell$
to $Tr_1,T^2r_1(1+r_1),T^2r_1$, which vanish at zero, using
$r_1'=-r_1(1+r_1)$ at fixed $t$. The integrals have exponential tails
and bounded denominators locally. Squaring the eigenvalues and averaging
gives

$$
\begin{aligned}
d_2&=z^2+\mathbb{E} r_1-2[z^2+(C_1-z)]+2(K_2+K_3)\\
&=2z-z^2-C_1+z/\ell+2(K_2+K_3)
=zc+\gamma\partial_q[\phi'(-\log(1-q))].
\end{aligned}
$$

Combining (S28) with F1's strict derivative bound proves
$l_2d_2<1$.  □

<a id="step06"></a>

### 06 · F9 · Inverse after prescribing images

Uses entries [X1](#stepX1), [04](#step04), [05](#step05)  ·  [Back to the list](#sec3)

**Which images are conditioned on.** The unprimed $Y$ in the following conditional statement is the input vector called $Y'$ in the base at the start of this article. The symbol $w'$ is the image proposed for $LY$. At a zero, $w'=w$. The unscaled output $Y$ of W1 is a different vector. The two-image conditional law is used here without acceptance tests.

◦ `app_inverse.tex:lem:F9, eq:F9 (G2) / lines 121--147`

**Lemma F9 (conditional inverse at fixed accuracy).** There are $C_0,c_3,c_4>0$ depending only on the strictly informative
physical point such that for every sufficiently small fixed
$\varepsilon>0$ one can take
$\delta=c_3\varepsilon^2/\log(\mathrm e/\varepsilon)$, a sufficiently small
fixed $e_0>0$ and then $m_0$. For each $m\ge m_0$, fix any record
$(w,S)$ typical to $e_0$ and any feasible complex Gram data for

$$
Y=U^\dagger B,\qquad w'=ULY,\qquad \|w'-w\|_m\le e_0 .
$$

Precisely, prescribe $Y,w'$ for which $(Y,LY)$ and $(B,w')$ have
identical complex Gram matrices. Use the uniform completion of the
isometry between these pairs. Then, except with conditional probability
at most $\exp(-c_4\varepsilon^2 m)$,

$$
\|J^{-1}\|\le C_0,\qquad
\max_{|E|\le\delta m}\|P_E J^{-1}H P_E\|\le\varepsilon .\tag{G2}
$$

The second test ranges over all site sets in one draw. The probability
bound is uniform in the fixed data. The exceptional completions may vary
with the record. A fixed finite list of test directions can be added to
the complementary compression below. The conclusions persist with slack
in a fixed neighborhood in normalized field norm, Hamming fraction and
circuit operator norm, including segment averages of derivatives at fixed
bits and circuit.

◦ `sm_inverse.tex:sm:G542 (S7.3), eq:blockdets (S29) / lines 424--599`

#### S7.3  The conditioned inverse in F9 and its accuracy

*Proof.*  Put $Y_+=\operatorname{Re} Y_{1:k}$, $Y_-=\operatorname{Im} Y_{1:k}$, and let $Y_0$ be the
inactive vector. In the limit of vanishing tolerances the three squared
lengths divided by $m$ and the active cross term satisfy

$$
\|Y_s\|_m^2\to u_s=f_s z(zC_s+c\gamma),\qquad
Y_+^T Y_-/m\to0 .
$$

Indeed the moments of the lengths with rows $1,L_s,L_s^2$ are
$\|B\|_m^2,\operatorname{Re}(B^\dagger w')/m,\|w'\|_m^2$ tending to $b_0,zq,q$ by F8.
For the proposed lengths these moments follow from $\langle C\rangle=1$,
$\langle L\rangle=0$ and $zC+c\gamma=\gamma/(1-zL)$, using
$zL=Cz/(zC+c\gamma)-z\gamma/(zC+c\gamma)$ or
$L/(1-zL)=(C-\gamma)/\gamma$.
The Vandermonde is invertible. The imaginary part of $Y^\dagger LY$
is $(L_--L_+)Y_+^T Y_-$ and that of $B^\dagger w$ is zero.
All $u_s>0$. The limiting complex Gram determinant divided by $m^2$
is $b_0q-(zq)^2=\gamma z q>0$.

The complex span of the two real active lists and the inactive vector
reduces $L$ and has dimension three eventually. On the output take
$e_1,e_2$ by complex Gram–Schmidt of $w',B$ in that order. These are
within $o(1)$ in Euclidean norm of

$$
w/\sqrt{mq},\qquad (B-zw)/\sqrt{m\gamma z}
$$

respectively. Reveal the remaining image $e_3$ in the triple by
choosing a unit completion on the input side using only the prescribed
data. Its output law is uniform on the unit sphere perpendicular to
$e_1,e_2$. Conditional on it, the remaining unitary is Haar on the
complements. Let $P$ be the output triple projection, $Q_0=I-P$,
$H_1=PHP$. Then $H$ has zero off-blocks for this splitting.
The entries of $PDP$ involving $e_3,ie_3$ have arbitrarily small
fixed absolute value except with probability $\exp(-c m)$ for sufficiently
small tolerances. For a diagonal entry its expectation is the normalized
trace up to $O(1/m)$. For the mixed entry on the third line it is zero by
skew symmetry, and the remaining entries have zero mean by symmetry of
the vector. Apply (E1) to each entry with Lipschitz constants
at most $2\|D\|$.

**The two nontrivial blocks.** The first two modes of the limiting compressions split into radial
$(e_1,e_2)$ and phase $(ie_1,ie_2)$ pairs. For $D$ the site ratios are
real, while for $H$ all mixed entries are multiples of the active cross
term or vanish on the inactive space. Let $g_0=\sqrt{\gamma z/q}$,
$u_1=(1,0)^T$ and $v_1=(g_0,-z)^T$. In this paragraph $L_r=L$
and $L_t$ exchanges the active entries of $L$. On the two pairs the
limiting matrices of $H$ are

$$
H_s=(a_s u_1u_1^T-l_s v_1v_1^T)/z,\quad
l_s=\langle L L_s\rangle,\qquad
a_s=g_0^2\langle LL_s/(1-zL)\rangle,\quad s=r,t .
$$

Indeed substitute $LY/\sqrt{mq}$ and $(1-zL)Y/\sqrt{m\gamma z}$ for
the input basis, using $u_s=f_s z\gamma/(1-zL_s)$ with the sector
index in this last identity. The entries are
$g_0^2\langle L^2L_s/(1-zL)\rangle,g_0 l_s,\langle(1-zL)L_s\rangle$,
giving the matrix. Multiplication by $i$ exchanges the active quadratures.
The length moment $q$ gives $a_r=1$, $l_r=l_2$ and
$|l_t|\le l_2$ by Cauchy–Schwarz. Also $a_t<1$ since the active
weights are equal and $l/(1-zl)$ is strictly increasing on the list range.

For $D$ the two blocks are

$$
D_t=\begin{pmatrix}z&g_0\\g_0&v\end{pmatrix},\quad zv=z^2+C_1-2z,\qquad
D_r=D_t-R_0,\quad R_0=
2\begin{pmatrix}\gamma K_1/q&\sqrt{\gamma/(qz)}K_2\\
\sqrt{\gamma/(qz)}K_2&K_3/z\end{pmatrix}.
$$

For example, the phase entries use $\mathbb{E} Th=0$, $\mathbb{E} Th^2=z$ and
$\mathbb{E} Th^3=\mathbb{E} T(r_1^2-r_1)=C_1-2z$ in the two coordinates $w,hw$.
For the radial correction only clicks contribute, with $h=r_1$,
giving the three integrals $K_i$. Set $a_{\rm aux}=g_0^2-zv$.
For $T_*=(u_1,v_1)$ one has $T_*^TD_t T_*=\operatorname{diag}(z,-za_{\rm aux})$.
Using $\det(I-AB)=\det(I-BA)$ gives

$$
\begin{aligned}
\det(I-H_tD_t)&=(1-a_t)(1-l_t a_{\rm aux}),\\
\det(I-H_rD_r)&=\frac{(R_0)_{11}}{z}
\left[1-l_2\{a_{\rm aux}+2(K_3-K_2^2/K_1)\}\right].
\end{aligned}\tag{S29}
$$

In the second computation the Schur remainder for $T_*^T R_0 T_*$
is $z^2((R_0)_{22}-(R_0)_{12}^2/(R_0)_{11})$.
F8 gives

$$
d_2-a_{\rm aux}=2(K_2+K_3),\qquad d_2-(K_2+K_3)=zc+K_1/(2\ell q)>0 .
$$

Thus $|a_{\rm aux}|<d_2$ and the expression in braces is below $d_2$.
Both determinants are strictly positive. In $I_P-H_1PDP$ the last two
real columns approach identity columns, so the determinant approaches
the product just proved, up to the arbitrarily small errors indicated
above. A fixed inverse bound follows, for instance by bounding the other
five singular values by $1+\|H\|\|D\|$.

**The complementary block.** Let $H_0=Q_0 H Q_0$ on the complement, $D_{00}=Q_0 D Q_0$ there,
and $R_*=(I-H_0D_{00})^{-1}H_0$. The multipliers for this Haar map
are paired up to bounded rank. To remove three complex directions, use
a unitary taking them to three coordinate axes in a paired basis, equal
to identity off their combined span with those axes. Conjugating and
deleting the axes changes the paired form by bounded rank and normalized
traces of the first two powers by $O(1/m)$. The strict second moment
margin follows from F8. Given all three images apply F7 to

$$
Q_0\operatorname{ran} P_E+\operatorname{ran}(Q_0DP)+\mathcal T
$$

for all $|E|\le\delta m$, where $\mathcal T$ is the span of any fixed
number of additional directions determined before the complementary
unitary. Thus $I-H_0D_{00}$ has bounded inverse and the compressions of
$R_*$ have norm at most $e$ with failure at most $\exp(-c e^2 m)$
for each sufficiently small fixed $e$, with $\delta$ as in F7. The
dimension $m-3$ only changes the constants. Since

$$
S_*=I_P-H_1(PDP+PDQ_0 R_* Q_0DP)
$$

differs from the preceding finite block by at most
$\|H_1\|\|D\|^2 e$, its inverse is bounded uniformly for small $e$.
In $Ju=f$ the complementary equation gives
$Q_0u=(I-H_0D_{00})^{-1}Q_0 f+R_*Q_0DPu$. Substitution gives a
bounded inverse on the whole space, with constant independent of $e$,
and

$$
J^{-1}H=Q_0 R_* Q_0+
(P+Q_0R_*Q_0DP) S_*^{-1}H_1(P+PDQ_0R_*Q_0).
$$

Here $R_*$ is real symmetric by the identity moving $H_0$ across its
resolvent. The compression to $E$ has norm at most
$e+C'(\|P_E P\|+\|D\| e)^2$ by the same complementary test.

For the first two columns $\|P_E e_j\|\le C''e$ simultaneously after
taking $\delta$ sufficiently small as above and typicality sufficiently
strict. Indeed for any $A>0$,

$$
m^{-1}\sum_{i\in E}|w_i|^2\le A\delta+
m^{-1}\sum_i (|w_i|^2-A)_+ .
$$

The target excess is $q e^{-A/q}$, so take $A$ of order
$1+\log(1/e)$, then use typicality, $|B_i|\le C|w_i|$, the bound on
$w'-w$ and the Gram pivots. For $e_3$,
$\mathbb{E}\|P_E e_3\|^2\le |E|/(m-2)$. Apply (E1) to the norm,
which is 1-Lipschitz, and take the union bound from F7. Taking $e$ a
small constant times $\varepsilon$ and reducing $c_3,c_4$ gives the
stated claim. This proof also gives the complementary estimate
conditionally on a *fixed* third image meeting the finite block
and column bounds. Under that conditioning one must check those bounds
or impose the extra image tests. The sphere draw has already been made.

**Neighborhoods.** Small operator changes in $H,D$ preserve inverse bounds with a factor
of two and change $J^{-1}H$ by at most a constant times the change by
the inverse identity. For changed bits and fields discard the flipped
sites and those where either endpoint of the proposed segment differs
from the old field in modulus of the difference by more than $b_2$.
At most the Hamming fraction plus the sum of the normalized squared
distances divided by $b_2^2$ is discarded. Off these sites the derivative
changes by $O(b_2)$ also on the segment. The remaining change $E_0$
is supported on $P_0'$ of size at most $\delta m/2$, with norm at most
twice a fixed multiplier bound $K$. Write $R=J^{-1}H$ after the small
operator changes. Solve for the $P_0'$ component first as in F7. If
$2K\|P_0' R P_0'\|\le1/2$, the new inverse has norm bounded by a fixed
constant and the correction to $R$ is

$$
R P_0' E_0 (I_{P_0'}-P_0' R P_0' E_0)^{-1}P_0' R .
$$

Testing on sets of size $\le\delta m/2$ costs at most $4K$ times the
squared old compression bound on the union. Thus for sufficiently small
initial $\varepsilon$ one can allow, for example, three times that
accuracy at half the fraction and a larger fixed inverse constant.
Choose operator and $b_2$ thresholds small first and then normalized
distances and Hamming fraction. The same holds for averaged $D$ on
segments, so integrating $F'$ between two zeros in a small common ball
proves local uniqueness. Finitely many perturbations are allowed with
prior slack. Scalar parameters varying in a small neighborhood are covered
by the same proof since the derivatives of $D$ in those parameters are
bounded.  □

<a id="step07"></a>

### 07 · F10–F11 · Simultaneous stability and damped local solution

Uses entries [02](#step02), [04](#step04), [05](#step05), [06](#step06)  ·  [Back to the list](#sec3)

In the next statement the tolerance of an approximate solution tests both empirical typicality and the residual in $\|\cdot\|_m$. Bounds under true probability concern one mask drawn from the circuit. The passage to a summed absolute error, including the output at other masks, requires the later integration of all eligible roots.

◦ `app_inverse.tex:lem:F10 (F10--F11), lem:F11 (F10--F11) / lines 157--165`

**Lemma F10–F11 (transfer and local solver).** Fix a small compression accuracy and reserve the slack in F9. There
exist fixed positive typicality and normalized residual tolerances such
that, with probability $1-o(1)$ in the true experiment, every field
meeting these two tests satisfies the relaxed inverse and compression
bounds. With tolerances sufficiently small, the iterates
$w\gets w-J^{-1}F/m$ from any such field converge to a locally unique
zero at normalized distance $O(\|F\|_m)$ from the start.

◦ `sm_inverse.tex:sm:G895 (S7.5), eq:volref (S30) / lines 767--875`

#### S7.5  Transfer and the local solve in F10 and F11

*Proof.*  Use the product of Haar probability, reference bits of dark
probability $d$, and Lebesgue measure on $\mathbb{C}^m$. Given any
$\omega\in(0,1/4)$, for sufficiently small fixed typicality tolerance
$e$ and sufficiently small fixed $\sigma>0$, then all sufficiently large
$m$, the measure of the typical fields with $\|F\|_m\le\sigma$ is at most

$$
(\pi\mathrm e\,\sigma^2)^m\exp[m(-\mathcal I+\omega)] .\tag{S30}
$$

If failure of the stronger F9 tests is imposed, multiply the right side
by $\exp(-c_F m)$, with $c_F>0$ fixed before $\omega,e,\sigma$.
This also holds for additional fixed-error tests with uniform exponential
failure under the same completion law, reducing $c_F$ if necessary.

First compare the field and bit reference to the product target density.
The mean under the target of the per-site log ratio of conditional label
probability to reference is $\phi(-\log\gamma)$ by (E3).
The field density has target log mean $-\log(\pi\mathrm e q)$.
These log functions are continuous of at most quadratic growth, so
on the indicated set the reference volume is bounded by
$(\pi\mathrm e q)^m\exp[m(-\phi(-\log\gamma)+o_e(1))]$.

Next $Y=U^\dagger B$ at fixed record is uniform on the sphere of radius
$\|B\|$. Its three fractional squared lengths have Dirichlet parameters
$k/2,k/2,m-k$ by normalizing independent squared real normals.
A feasible near match requires fractions close to
$u_s/b_0=f_s(zC_s+c\gamma)/(z+c\gamma)$ by F9. Their density at
fractions $r_s$ is
$\Gamma(m)\prod_s r_s^{m f_{s,m}-1}/\Gamma(m f_{s,m})$
where $f_{s,m}$ uses $k/m$ (the product includes the denominators).
On this compact interior neighborhood Stirling bounds the supremum
of its log divided by $m$ by

$$
\left\langle\log\frac{zC+c\gamma}{z+c\gamma}\right\rangle+
o_{e,\sigma}(1)+o_m(1).
$$

Drop the cross condition in bounding this probability. Given $Y$, the
parallel component of $w'=ULY$ along $B$ is fixed, and the perpendicular
component is uniform on a sphere in complex dimension $m-1$ with squared
radius $m r_*$. For $Y$ allowing a near match, including its cross condition,

$$
r_*=\|LY\|_m^2-\frac{|Y^\dagger LY/m|^2}{\|B\|_m^2}
=q-(zq)^2/b_0+o_{e,\sigma}(1)
=q\gamma/(z+c\gamma)+o_{e,\sigma}(1)
$$

with vanishing finite parameter errors understood. Project off the line
through the target perpendicular component. The remaining fraction of
squared length has law $\mathrm{Beta}(m-2,1)$, so the near-match
probability is at most $(\sigma^2/r_*)^{m-2}$. The two missing powers
cost $O_\sigma(1)$ in log at fixed $\sigma$. Only after revealing both
constraints do we charge conditional failure. Adding the normalized logs,
the term in addition to $\log(\pi\mathrm e\sigma^2)$ is, up to the
specified errors,

$$
-\phi(-\log\gamma)+\langle\log(zC+c\gamma)\rangle-\log\gamma
=-\mathcal I
$$

by F8 and F2. This proves (S30). The limit in size is taken at fixed $\sigma$.

**From volume to existence.** Take $7\omega<c_F$. By F7 with error $\omega/2$ one can fix $\kappa>0$
such that outside $\exp(-\Omega(m^2))$ Haar probability the clipped log
bound holds for every sufficiently typical field and every mask meeting
that typicality. Here $D$ has symmetric two-by-two site blocks,
$\langle D\rangle$ is small and F8 supplies the product margin.
Consider a putative center $w_0$ failing the relaxed conclusions with
$\|F(w_0)\|_m\le\omega\sigma/4$. For real SVD
$J(w_0)=O_1\operatorname{diag}(s_i)O_2^T$ let

$$
G=O_2\operatorname{diag}(1/\max(s_i,\kappa))O_1^T.
$$

Then $\|J(w_0)G\|\le1$, $\|G\|\le1/\kappa$ and
$|\det G|\ge e^{-\omega m}$. Consider $w_0+Gv$ for $v$ uniform on
$\|v\|_m\le(1-\omega)\sigma$. Fix outer typicality for (S30)
and the clipped log, then take $\sigma$ small for $\kappa$, the
robustness radius and those outer tests, then tighten center typicality.
The entire ellipsoid is in the outer tests by Cauchy–Schwarz and norm
continuity. Every point there fails the stronger conclusions, since
a passing point transfers its relaxed bounds back to the center by
the deterministic neighborhood argument.

For a row $a$ the fourth moment of $a^Tv$ is at most
$3\|a\|^4 m^2\sigma^4/[(2m)(2m+2)]$, by rotational invariance and
normalizing real Gaussians. Each complex site of $Gv$ thus has fourth
moment $O(\sigma^4/\kappa^4)$. The bounded second site derivatives
and $\|H\|=O(1)$ give expected squared normalized Taylor remainder
$O(\sigma^4/\kappa^4)$. Markov bounds its norm by $\omega\sigma/2$
on at least half the ball for sufficiently small $\sigma$. There the
normalized residual is $\le\sigma$. Its image has volume at least

$$
\tfrac12 e^{-\omega m}
\frac{\pi^m m^m ((1-\omega)\sigma)^{2m}}{m!}
\ge(\pi\mathrm e\,\sigma^2)^m e^{-5\omega m}
$$

eventually by Stirling. This gives a pointwise volume charge for the
existence of any failing center. The event may be taken in the completed
measure, since projections of these Borel tests are analytic sets.

Divide the failure version of (S30) by this charge. By F2
the likelihood relative to the bit product with dark probability $d$
is at most $\exp[m(\mathcal I+\omega)]$ outside $o(1)$ true probability
(the change from $d_m$ costs $o(m)$ uniformly). The remaining bound
is $\exp[(7\omega-c_F)m]$. The clipped-log exception has the same Haar
probability in the true experiment. This proves F10. In particular the
all-fields conclusion is for a typical *observed mask and circuit*
and is obtained by a volume argument, without any union bound over
possible fitted fields.

◦ `sm_inverse.tex:sm:G895 (S7.5) / lines 891--906`

**Local solve.** Let $A$ bound the inverse in a reserved neighborhood. In Euclidean norm
the site Taylor remainder for a step $h$ is at most
$C(\sum_i|h_i|^4)^{1/2}\le C\|h\|^2$. A damped step therefore leaves
residual at most

$$
(1-1/m)\|F\|+C A^2\|F\|^2/m^2\le(1-1/(2m))\|F\|
$$

for large $m$ since the initial norm is $O(\sqrt m)$. The total step
length is at most $2A$ times that initial norm. Tighten the initial
normalized bound to keep this strictly inside the neighborhood, closing
the induction. Completeness gives a zero, unique locally by the segment
test of F9. The remaining path length from any iterate obeys the same
bound with its current residual. Thus $O(m(D'+\log(m+1)))$ steps suffice
for Euclidean error $2^{-D'}$ with an effective count once the inverse
bound and initial slack are fixed.  □

**Measurability of the existence test.** Here is one way to justify the completed-measure assertion in S7. The ambient products are finite dimensional with the discrete mask included. Any Borel set there can be represented as a projection of a closed set with an extra sequence of natural numbers as witness. Indeed closed sets have this property, open sets are countable unions of closed sets, and such projections allow countable unions by a first coordinate selector and countable intersections by interlacing witness sequences. The sets for which both they and their complements have the property therefore form a sigma algebra containing the open sets.

For the further projection onto a finite-probability space of circuits and masks, cover the remaining complete separable witness space (including the proposed field) by a tree of countably many nested closed sets, with the children covering their parent and diameter at most $2^{-l}$ at level $l$. Use intersections with balls from a countable dense set. Enclose each restricted projection in a measurable hull of its outer measure, inside its closure and the preceding hull. Such a hull exists by intersecting measurable covers with measures tending to the infimum. The children's hulls cover the parent hull up to a null set by minimality. Outside the countable union of these null sets, each point in the first hull therefore follows a branch. It belongs to the closure of each restricted projection on this branch, so take points of the closed set with projected coordinates tending to the given point and witnesses in the successive closed sets. The witnesses are Cauchy. Closedness gives an actual witness in the limit. Thus the projection agrees with its hull up to a null set.

<a id="sec6"></a>

## 6. Obtaining a pilot from the circuit and the bits

<a id="step08"></a>

### 08 · W6 · Edge of the independent compression

Uses entries [04](#step04), [X1](#stepX1)  ·  [Back to the list](#sec3)

The independent compression in W6 uses a deterministic row partition. The partition in F4 comes from the sampled bits. Conditioning on the labels of those bits would not by itself justify W6 for that partition. Entry 09 accounts for this difference of laws.

◦ `app_edge.tex:app:edge (F) / lines 9--56`

Suppose $\beta>1$, $0<f\le1$ and $f\beta>1$. Measure a fixed prefix of
$\lfloor fm\rfloor$ sites. Use diagonal weight $W=1,0,\omega$ on clicked,
dark and unread rows respectively, with $\omega=1-d^2$. The limiting
fractions are $c_1=fp,fd,c_2=1-f$. Let $A$ be conjugation on the active
inputs, zero elsewhere, and $H=UAU^\dagger$. In this section the
$\lambda_i$ are the decreasing squared singular values of
$W^{1/2}RR^T W^{1/2}$, including zeros. By unitary congruence
diagonalization of a complex symmetric matrix the real symmetric operator
$W^{1/2}H W^{1/2}$ has eigenvalues $\pm\sqrt{\lambda_i}$. Equivalently
multiplication by $i$ pairs the positive and negative eigenvectors of the
antilinear map, whose square has the singular-value squares. Orthogonal
real eigenbases for positive eigenvalues are complex orthonormal since
their imaginary multiples lie in negative eigenspaces. This also proves
the diagonalization, by completing on the complex kernel.

For a density $x>0$ use the unique $0<z<1$ with $c_1d_1+c_2d_2=x$ and

$$
y=\sqrt{x/(\alpha+x)},\qquad d_1=\frac z{1-z},\qquad
d_2=\frac{\omega z}{1-\omega z},\qquad
t(x)=\frac{x}{(1+x)yz},\qquad
\chi=\frac{c_1d_1^2+c_2d_2^2}{x^2}.
$$

The equation increases from zero to infinity since $c_1>0$.
Using $z\,\mathrm{d} x/\mathrm{d} z=x+x^2\chi$ gives

$$
t'/t=\frac1{x(1+x)}-\frac{\alpha}{2x(\alpha+x)}
-\frac1{x(1+x\chi)}.
$$

This has the sign of
$\chi-(2x^2+3\alpha x+\alpha)/[(2-\alpha)x^2+\alpha x]$.
The subtracted ratio decreases strictly, its derivative numerator being
$\alpha(3\alpha-4)x^2-2\alpha(2-\alpha)x-\alpha^2$.
The function $\chi$ is nondecreasing, since as a function of
$r=d_1/d_2>1$ it has derivative
$2c_1c_2(r-1)/(c_1 r+c_2)^3$ and $r$ increases.
At $x=\rho$ one has $y=\lambda$, $z=(1+\rho)/(2+\rho)$,
$d_1=1+\rho$, $d_2=\rho$ and $\chi=1+f/\rho$.
In particular

$$
P(x)=(x+(2/\alpha-1)x^2)(\chi-1)/(1+x)^2,\quad
x t'/t=(P(x)-1)\frac{\alpha(1+x)}{2(\alpha+x)(1+x\chi)},
\qquad P(\rho)=f\beta .
$$

Thus $t$ decreases from infinity to a unique minimum at
$x_*\in(0,\rho)$ and then increases to one. Write
$b_*=t(x_*)^2$, $b_+=t(\rho)^2=(\omega/\lambda)^2$,
so $b_*<b_+<1$. Let $x_-(s)$ be the decreasing-branch solution of
$t(x)^2=s>b_*$.

◦ `app_edge.tex:lem:W6 / lines 79--93`

**Lemma W6 (Haar edge and capped traces).** For deterministic groups with the indicated limiting ratios and independent
Haar circuit, for every fixed $\eta>0$,
$\Pr(\lambda_1>b_*+\eta)\le e^{-c_\eta m}$. For fixed $b_*<b<s$,

$$
T_{b,s}=\frac1m\sum_i\frac{\lambda_i\wedge b}{s-(\lambda_i\wedge b)}
\ \longrightarrow\ x_-(s)
$$

with probability of deviation by $\eta$ at most
$e^{-c_{\eta,b,s}m^2}$. Constants depend also on the physical point and
$f$. They apply at large $m$ uniformly in a sufficiently small fixed
neighborhood of the group, weight and dimension ratios. In particular
bounded dimension changes are allowed. Ordinary traces without capping
at the indicated spectral distance have at least the speed $m$.

◦ `sm_edge.tex:sm:H87 (S6.1), eq:centeredge (S26) / lines 8--61`

#### S6.1  The spectral edge in W6

*Proof.*  For $0<x<x_*$ put

$$
L_0=y A(I-y A)^{-1}-xI,\qquad D_0=z W(I-z W)^{-1}-xI .
$$

The first uncentered mean is $\alpha y^2/(1-y^2)=x$, and its second
moment is $\alpha y^2(1+y^2)/(1-y^2)^2=x+2x^2/\alpha$.
For the output these are $x,x^2\chi$. Thus the centered product of
second moments divided by $[x(1+x)]^2$ is $P(x)<1$. Multiplication,
in the given order, gives

$$
I-H W/t(x)=(1+x)(I-y H)
\left(I-\frac{U L_0U^\dagger D_0}{x(1+x)}\right)(I-z W).\tag{S26}
$$

Indeed the subtracted product after clearing denominators is
$[(1+x)yH-xI][(1+x)zW-xI]/x$. For any $b>b_*$ the inverse on
$\sqrt b\le t\le2$, if nonempty, is bounded at fixed mesh points by
F7 except with probability $e^{-\Omega(m)}$. Here the branch lies in
a compact subinterval of $(0,x_*)$ and the product margin, multiplier
bounds and outer inverse bounds are uniform. Since
$\|HW\|\le1$, choose the mesh with change in $1/t$ less than half the
reciprocal inverse bound, and invert throughout by a Neumann series.
Nonzero spectra of $HW$ and $W^{1/2}H W^{1/2}$ agree. This excludes
all squared singular values $\ge b$, since they are at most one.

For $t=t(x)$ on this branch, (S26) and (G1)
with $\kappa$ below the middle inverse gap give convergence in probability
of $m^{-1}\log|\det_{\mathbb{R}}(I-HW/t)|$ to

$$
2\log(1+x)+2\langle\log(1-yA)\rangle+2\langle\log(1-zW)\rangle .
$$

Use the edge bound also on a small fixed interval about $t$ to ensure
separation there. The determinant on the left is
$\prod_i(1-\lambda_i/t^2)$. Its normalized log has second derivative
in $\log t$ bounded there by the uniform separation. For a fixed small
difference step the first derivative differs from its difference quotient
by at most a constant times the step, on that event. First take $m$ large
at the two endpoints, then send the step to zero. The limiting derivative
is $2x$ since half the differential of the display is
$\mathrm{d} x/(1+x)-x(\mathrm{d}\log y+\mathrm{d}\log z)=x\,\mathrm{d}\log t$. The finite derivative
is $2m^{-1}\sum_i\lambda_i/(t^2-\lambda_i)$, equal to $2T_{b,s}$ with
high probability for $s=t^2$ and the stated $b$. The capped statistic
is bounded and thus converges in mean. Its Lipschitz constant is
$O_{b,s}(1/\sqrt m)$ by the singular value inequality in F7, since the
scalar capped function of the singular value on $[0,1]$ is Lipschitz and
the matrix is $2$-Lipschitz in Frobenius norm by telescoping. Use
(E1) for the stronger tail. A finite number of tests uses
the minimum of their rates. The strict margins give common exponents
for converging ratios. If no fixed neighborhood and onset worked, one
could choose failures at ratios converging to the limit with $m$ tending
to infinity, contradicting these estimates with a slightly reduced
exponent.  □

<a id="step09"></a>

### 09 · F4 · Separated line under the true prefix law

Uses entries [01](#step01), [X1](#stepX1), [08](#step08)  ·  [Back to the list](#sec3)

◦ `app_edge.tex:lem:F4 / lines 100--110`

**Lemma F4 (true prefix gap).** For the prescribed prefix in the joint true experiment and every fixed
$\eta>0$, for all sufficiently large $m$,

$$
\Pr\{|\lambda_1-b_+|>\eta\ \text{or}\ \lambda_2>b_*+\eta\}
\le \exp(-c_\eta m).
$$

The exponent depends on the physical point, $f$ and $\eta$. By Markov
the conditional probability over records is $\le e^{-c_\eta m/2}$ for
all circuits except Haar probability $\le e^{-c_\eta m/2}$.

◦ `sm_edge.tex:sm:H152 (S6.2) / lines 62--324`

#### S6.2  The outlier and the true prefix law in F4

*Proof.*  We first use deterministic groups of the limiting proportions and
fixed $n=2N$ with $n/m\to\rho$. Write $h$ for clicked rows,
$b_0$ for unread rows and

$$
g_j=[v^j]\prod_i(1-\lambda_i v)^{-1/2},\qquad
G_j=\mathbb{E}_{\mathrm{Haar}}g_j,\qquad \mathrm{d} T=(g_N/G_N)\mathrm{d}\mathrm{Haar} .
$$

The norm squared of the degree-$2j$ sector of the pair exponential
with unscaled pairing $W^{1/2}RR^T W^{1/2}$ is $g_j$. Diagonalize by
unitary congruence and use the one-mode coefficients
$4^{-l}\binom{2l}l$. Before multiplication by the row weights that norm
squared is $(k/2)_j/j!$. Thus C1 gives

$$
G_j=\frac{(k/2)_j}{j!\,D_{2j}(m)}
\sum_{l=0}^{2j}D_{2j-l}(h)D_l(b_0)\omega^l .
$$

When $2j/m\to x>0$ the log divided by $m$ tends to

$$
F(x)=\tfrac12\mathsf{D}(\alpha,x)-\mathsf{D}(1,x)
-c_1\log(1-z)-c_2\log(1-\omega z)-x\log z .
$$

In fact Stirling gives the last three terms by maximizing
$\mathsf{D}(c_1,x-w)+\mathsf{D}(c_2,w)+w\log\omega$ on $[0,x]$.
For two positive classes the negative second derivative and the endpoint
derivatives force the split $x-w=c_1d_1,\ w=c_2d_2$ by equality of marginal
derivatives. For $c_2=0$ the limiting maximizer is zero since
$\log\omega<0$. A zero finite group uses only its allowed count.
The log of a nonzero summand has $O(\log m)$ Stirling error at actual
ratios even for a sublinear group, by the integer factorial estimates.
Continuity and a rounded maximizing split suffice. Differentiation gives
$F'(x)=\log t(x)$. Also $g_N/G_N\le e^{O(m)}$ since all $\lambda_i\le1$,
so fixed capped trace deviations in W6 are negligible under $T$.

**The largest singular value under the tilt.** For $l=\lceil r m\rceil$ and small fixed $r>0$, adding $l$ to the
exponent of $\lambda_1$ gives
$g_{N+l}\ge \lambda_1^l g_N/(2l+1)$. The ratios of successive central
binomial weights are increasing and $4^{-l}\binom{2l}l\ge1/(2l+1)$ by
the largest binomial coefficient. Since

$$
\log(G_{N\pm l}/G_N)=\pm l\log b_++O(r^2m)+o(m)
$$

by Taylor near $\rho$, the tilted mass on $\lambda_1\ge b_++\eta$
is exponentially small after choosing $r$ sufficiently small.
For the lower tail choose
$\max(b_*,b_+-\eta)<b<s<b_+$. Set
$H_j=[v^j]\prod_{i\ {\rm odd}}(1-\lambda_i v)^{-1}$.
We have $g_j\le H_j\le(2j+1)g_j$. Replacing each even entry by its
preceding odd one gives the first inequality, padding with zeros as
necessary. Replacing by the following odd one gives a lower bound on
$g_j$ with only the first odd exponent halved, costing at most $2j+1$.
The $H_j$ are log-concave. For each geometric sequence the lower
triangular Toeplitz matrix has nonnegative two-by-two minors by direct
substitution, and convolution preserves this by matrix multiplication
and Cauchy–Binet on each finite truncation. Adjacent minors give the
claim.

On $\lambda_1\le b$, normalizing $H_j s^{-j}$ gives the law of a sum
of independent geometrics with ratios $\lambda_i/s$ for odd $i$. Its
variance is $O_{b,s}(m)$, and its mean differs from $mT_{b,s}/2$ by
$O_{b,s}(1)$ by the alternating sum bound for a decreasing list.
Since $x_-(s)<x_*<\rho$, off a small fixed capped-trace deviation the
mean lies a fixed multiple of $m$ below $N-l$ if $r$ is sufficiently
small. The mode must then be below $N-l$. Indeed Chebyshev puts
$1-o(1)$ of the probability within $m^{2/3}$ of the mean. Nondecrease
up to $N-l$ would force order $m$ subsequent terms of size at least a
constant times $m^{-2/3}$. A point mass at zero also has the required
mode. It follows that $g_N\le H_N\le s^l H_{N-l}\le(2N+1)s^l g_{N-l}$.
The resulting mass bound $(2N+1)s^lG_{N-l}/G_N$ is exponentially small
after reducing $r$. These arguments use no global smoothness of
$\log g_N$.

**A coherent direction for the tilt.** Draw $a_0$ independently uniform on the complex unit sphere of the support
of $W$, and reweight this joint law by
$|a_0^\dagger W^{1/2}RR^T W^{1/2}\bar a_0|^{2N}$.
The circuit marginal is $T$. Indeed the overlap of the weighted sector
with $a_0^{\otimes n}$ is a scalar depending only on $n$ times the $N$-th
power of the displayed quadratic form. The integral of its squared
modulus extracts the squared norm divided by the dimension by the
symmetric-sector twirl. Conditional on $a_0$ put
$y_0=W^{1/2}a_0/\|W^{1/2}a_0\|$, $u=U^\dagger y_0$.
The tilt factors as $\|W^{1/2}a_0\|^{2n}|\sum_{j\le k}u_j^2|^n$.
Only the direction $u$ is biased for this fixed $y_0$, leaving a uniform
completion between complex complements. Rotate the common phase of
$y_0,u$ to make $\ell=u^\dagger A u$ nonnegative, and set
$\tau=\sum_{j\le k}|u_j|^2$. The active real and imaginary lists are
then perpendicular, with squared lengths $(\tau+\ell)/2,(\tau-\ell)/2$.

Before tilting, $\tau\sim\mathrm{Beta}(k,m-k)$ by independent normals,
independent of $D=(\ell/\tau)^2\sim\mathrm{Beta}(1,(k-1)/2)$.
To see the latter take two independent standard real normal lists
$x,y$ of length $k$. Put $a=\|x\|^2$, $b=x^Ty$, $c=\|y\|^2$.
Conditional on $x$, $b/\sqrt a$ and $c-b^2/a$ are independent normal
and chi-square of $k-1$ degrees, with unit variance for the normal.
The change of variables has factor $a^{-1/2}$. Multiplying densities
gives $(ac-b^2)^{(k-3)/2}e^{-(a+c)/2}$ up to a constant.
At given $a+c$ the normalized coordinates $(a-c,2b)/(a+c)$ have
density proportional to $(1-r^2)^{(k-3)/2}$ on the unit disk.
Their squared radius is $D$. The tilt adds $n$ and $n/2$ to the
respective first beta shapes. Therefore under it

$$
\tau\longrightarrow\frac{\alpha+\rho}{1+\rho},\qquad
\ell\longrightarrow\frac{\sqrt{\rho(\alpha+\rho)}}{1+\rho}.
$$

Fixed deviations cost $e^{-c m}$ by writing beta variables as ratios
of independent gammas and using the transform $(1-s)^{-a}$ at shape $a$.
For the untilted first shape one in $D$, a fixed positive deviation has
probability $(1-D_{\rm threshold})^{(k-1)/2}$. The tilted limits give
$\tau+\ell>\alpha$ and $\tau-\ell<\alpha$ with fixed margins, since
$\sqrt{\rho(\alpha+\rho)}>(1-\alpha)\rho$.

**No second outlier.** Fix $\sqrt{b_*}<t<1$. The number of singular values above $t$ is the
positive index of the real form

$$
(U^\dagger s,A U^\dagger s)-t(s,W^{-1}s)
$$

on the support, by congruence. Here $(\ ,\ )$ denotes the real inner
product. Raise the weight of the line of the unread component of $y_0$
to one if the component is nonzero. This increases the form and makes
$y_0$ a weight-one vector. The remaining inverse weights in $y_0^\perp$
on the support are a diagonal $K\ge I$, $\|K\|\le1/\omega$, with group
counts changed by at most one from the original groups. Conditional on
$u,y_0$ the enlarged form is

$$
(a u+V s',A(a u+V s'))-t|a|^2-t(s',K s'),\quad a\in\mathbb{C} ,
$$

where $V$ is a uniform complex frame into $u^\perp$. We prove negativity
on the whole real hyperplane $\operatorname{Re} a=0$ with exponentially small failure.

By real orthogonal symmetry on active coordinates and unitary symmetry on
inactive ones, $u$ can be supported on two active and one inactive
coordinates. Take their complex span plus one extra active coordinate,
denote this space by $\mathcal D$, and zero $A$ there to get $A_0$.
Put $A_{\mathcal D}=A|_{\mathcal D}$. For both $A'=A,A_0$,

$$
tK-V^*A'V\ \succeq\ c_t I
$$

except with probability $\le e^{-c_t' m}$, uniformly for the prescribed
$u$. Here $*$ denotes real adjoint. Indeed the compression of $A'$ to
$u^\perp$ is antilinear symmetric of norm at most one and complex rank
at most $k$. By the diagonalization at the start of Appendix F it is,
in a unitary basis, a convex combination of conjugations times diagonal
signs on $k$ entries and zeros elsewhere. Choose independent signs
of prescribed means on those entries. The signs can be removed by phases.
For $K^{-1/2}V^*A'V K^{-1/2}$ the expected norm is thus at most
$\sqrt{b_*}+o(1)$ by convexity and W6 in dimension $m-1$ with zeros
on the remaining output coordinates. All norms are $\le1$ there, and
$k\le m-1$ eventually. The norm is $2$-Lipschitz on the frame, giving
the assertion by (E1) and congruence.

Let $H_0=tK-V^*A_0 V$, $P=P_{\mathcal D}$, $\Pi=P_{\mathcal D\cap u^\perp}$.
With fixed errors of exponentially small probability,

$$
M=P V H_0^{-1}V^*P=c_m\Pi+o_P(1)
$$

on $\mathcal D$, where $c_m\ge0$ is bounded and independent of $u$ for
these dimensions and $K$. For the proof clip $H_0$ from below at $c_t$.
Spectral clipping is Frobenius 1-Lipschitz for self-adjoint matrices,
by expanding in their two eigenbases and bounding the differences of
the clipped eigenvalues by the original differences. Use the inverse
identity for the clipped matrix. Thus each of the finitely many entries
has a fixed Lipschitz bound in $V$. Its expected matrix is zero on
$\mathbb{C} u$ and scalar on the remaining complex subspace of $\mathcal D$,
since it is real symmetric and invariant under all unitary conjugations
fixing $u$ there. Rotating $u$ within $\mathcal D$ does not change the
scalar because $A_0$ vanishes there. The two positivity events and
(E1) give the claim.

There is $\eta_0>0$ with $c_m\le1-\eta_0$ eventually. Indeed put
$B=P V H_0^{-1/2}$ on the good event. Then $BB^*=M$ and
$I-B^*A_{\mathcal D}B\succeq c_t I/\|H_0\|$, by conjugating the positivity
bound for $A$. The norm of $H_0$ is at most $t/\omega+1$. The nonzero
eigenvalues of $B^*A_{\mathcal D}B$ agree with those of
$M^{1/2}A_{\mathcal D}M^{1/2}$ by polar decomposition. In the latter
matrix replace $M$ by $c_m\Pi$ to any small fixed error using uniform
continuity of the square root on the compact bounded positive matrices
of this dimension. Testing the extra active real direction gives $c_m$
for this replacement. The events have positive probability eventually,
forcing the deterministic gap.

At fixed $a$, maximize over $s'$ by completing the square. The resulting
form on $\mathbb{C} u$ is the compression of

$$
A_{\mathcal D}(I-MA_{\mathcal D})^{-1}-tI .
$$

Indeed the positive matrix for the square is
$H_0-V^*P A_{\mathcal D}P V$ and the added quadratic matrix is
$A_{\mathcal D}P V(H_0-V^*P A_{\mathcal D}P V)^{-1}V^*P A_{\mathcal D}$.
Multiplying out gives the displayed inverse. Replace $M$ by $c_m\Pi$
with arbitrarily small fixed error by the gap for $c_m$. Let $J_c$ denote
the compression to $\mathbb{C} u$ of
$A_{\mathcal D}(I-c_m A_{\mathcal D})^{-1}$.
Since $\Pi=I_{\mathcal D}-P_{\mathbb{C} u}$, the inverse identity gives the
compression before subtracting $tI$ as $J_c(I+c_m J_c)^{-1}$.
Indeed the resulting compression $X$ satisfies $X=J_c-c_m J_c X$.
All eigenvalues of $J_c$ are at least $-1/(1+c_m)$, so this scalar
transform is increasing with uniformly bounded derivative. In the phase
chosen above, $J_c$ is diagonal in $u,iu$ by perpendicularity of the
active lists. Its $iu$ entry is

$$
\frac{\tau-\ell}{2(1-c_m)}-\frac{\tau+\ell}{2(1+c_m)} .
$$

Compare with an *untilted* uniform $u$ with the same conditional
frame law and the same $K$. Then the weights in these two terms converge
to $\alpha/2,\alpha/2$ with exponential tails. The enlarged frame before
changing the phase of the first column is Haar. That phase leaves the
index and gap unchanged. By W6 for the enlarged weights, the full form
is bounded above by $-\eta_2(|a|^2+\|s'\|^2)$ outside exponentially small
probability for some $\eta_2>0$. Hence at $a=i$ its maximum is at most
$-\eta_2$. The approximations already proved, applied with errors below
$\eta_2/4$ in the final form, force the deterministic comparison value
with weights $\alpha/2,\alpha/2$ and this same $c_m$ to be strictly
negative after subtracting $t$. Under the tilt the first weight decreases
and the second increases by fixed margins, up to arbitrarily small errors
with exponential tails. The transformed entry thus retains a negative
margin. Homogeneity covers all purely imaginary $a\ne0$ after maximizing
over $s'$, and the positivity estimate for $A$ handles $a=0,s'\ne0$.
This proves the hyperplane claim. A real positive subspace of dimension
two must intersect that hyperplane, so there is at most one singular
value above $t$. Taking $t^2$ between $b_*$ and
$\min(1,b_*+\eta)$ proves the second-value bound under $T$.

**From the tilt to the optical law.** The total $n$, number $l$ of photons in unread rows, and prefix click
count $h$ divided by $m$ have limiting values $\rho,c_2\rho,c_1$,
respectively, with exponentially small probability of any fixed deviation.
The number generating function gives the first assertion by exponential
Markov at small positive and negative exponents. Given $n/m$ in a
sufficiently small fixed neighborhood, represent the uniform composition
by independent geometrics of mean $n/m$ conditioned on sum $n$. Their
product has the same mass at each composition of that sum. Multiplying by
$D_n(m)$ and using Stirling shows the conditioning costs $O(\sqrt m)$.
The exponential moments of the geometric variables and the bounded click indicators
give the two other assertions by the same Markov inequalities.

Given these counts and a specified prefix mask, the spectral events are
invariant under all row rotations within the clicked group. Twirl the
threshold projector over that group on its $n-l$ sector. The result is
a nonnegative scalar times identity by irreducibility, strictly positive
for counts of positive probability. The scalar cancels in the conditional
probability. Thus for these events the conditional density against Haar
can be taken to be the squared sector norm for containment in the two
support groups with the prescribed split, divided by its mean. This
squared norm with factor $\omega^l$ is one nonnegative summand of the
weighted norm for $g_N$ in a common normalization. By the formula for
$G_N$ the density is bounded by the tilt density times

$$
\frac{\sum_j D_{n-j}(h)D_j(b_0)\omega^j}
{D_{n-l}(h)D_l(b_0)\omega^l}.
$$

The normalized log ratio tends to zero at the limiting counts by the
maximizing split, since $d_2(\rho)=\rho$ and $c_1 d_1(\rho)=f\rho$.
All tilt rates above use strict margins at the limiting ratios,
a fixed number of trace tests and fixed Lipschitz constants. Choose a
common positive rate by using half the margins on sufficiently close
ratios, as in W6. Then shrink the count neighborhood so the normalized
log ratio is below half that rate, using continuity of the entropies and
Stirling. Average the conditional estimates and include the exponential
count tails. This proves F4.  □

<a id="step10"></a>

### 10 · F3 · Regression for a finite history on one unitary

Uses entries [X1](#stepX1), [02](#step02), [05](#step05)  ·  [Back to the list](#sec3)

Husimi scaling gives the three real variances in this entry directly. On an active coherent outcome $b$ the density is proportional to $\exp(-|b|^2+\lambda\operatorname{Re} b^2)$. Its two coordinates are independent with variances $1/[2(1-\lambda)]$ and $1/[2(1+\lambda)]$. Multiplication by $\sqrt{d_m}$ gives the F8 list divided by two. The inactive result sets $\lambda=0$ in this calculation. A passive change of variables has real Jacobian one.

◦ `app_pilot.tex:sec:pilot-spaces (H.1), lem:F3, eq:joint (H1) / lines 9--96`

Fix $\beta>1$ and $f<1$ with $f\beta>1$. The proof uses a disjoint
heterodyne block of limiting fraction $g\in(0,1-f)$. For two nested
prefixes use the same block outside the larger one. The full
heterodyne vector before threshold measurements is denoted by $Z=U\xi$.
Its input coordinates are independent centered Gaussians with independent
quadratures of variances $C_{m,s}/2$, using the list of F8 with $d_m$
and the actual squeezing. This follows from the full Husimi density
in F2. The letter $A_i$ here denotes a scaled iterate, and $i$ indexes
queries.

#### H.1  Probability spaces and limit order

The regression proof will condition on $(\xi,Z)$ and randomized marks
in a positive channel. A separate continuation of *observable
moments* gives the physical mixed experiment. It performs no conditioning
on a latent continuous value at a clicked site. Finally, for a fixed
prefix and fixed nonlinear depth $j$, compare to mixed iterates after
$t$ linear steps in the order

$$
m\longrightarrow\infty,\qquad t\longrightarrow\infty,\qquad
g\downarrow0 .
$$

The mixed proof uses one common sign throughout each trajectory. For two
prefixes compare fields on the common unread block before minimizing
over signs. To design the data-only pilot for a fixed tolerance, take
$f$ sufficiently near one, then $j$ sufficiently large for that $f$.
These are finite constants. No mixed data, noise or linear warmup steps
are used by the implemented pilot.

#### Joint polynomial regression

Every use of $U$ exposes part of the same rotation. The
following rule determines which part of the next vector can
still be treated as a fresh random direction.

**Lemma F3 (finite histories).** Use a fixed partition into finitely many classes of positive limiting
proportions formed by the prefixes, heterodyne and unread blocks, with
a positive fraction unread. A site of a smaller prefix's unread class
may be measured by the larger prefix. In a fixed finite interlacing use

$$
B_i=\eta_i(A_1,\ldots,A_{i-1},O)-\sum_{j<i}c_{ij}A_j,\quad
Y_i=U^\dagger B_i,\quad X_i=L_i Y_i,\quad A_i=UX_i .
$$

The functions are fixed sitewise rotation-equivariant polynomials in
available complex coordinates and conjugates, respecting conjugation,
with real coefficients depending on class and available bit. A continuous
datum is available as input only on the heterodyne block. The deterministic
sector entries of $L_i$ are bounded, converge and have limiting normalized
trace zero. Use the centerings below. Empirical polynomial averages of
the fields and observable site data on each class converge in every
finite $L^b$ in the true mixed experiment to the scalar moments below.
Tests may include a heterodyne outcome on sites with no bit measurement,
measured additionally without using it in the updates. Field moments
alone have the same limits on each class.

More precisely for each fixed polynomial average and $b<\infty$ the
$L^b$ error is $O_b(m^{-1/2}+\Delta_m)$, where $\Delta_m$ bounds the
errors of the deterministic proportions, physical parameters, filter
entries and any converging polynomial coefficients, including centerings,
from the stated limits. Constants depend also on the fixed histories,
tests and limiting data. For deterministic coefficients converging without
a specified rate this estimate asserts convergence. The rate does not
apply to a growing history or to the later approximation by nonpolynomial
updates.

**Scalar rule.** Draw a class with its limiting fraction. Integrate over standard circular
$Z$ independently of the class. On a bit site the dark integral replaces
this Gaussian by mass $d$ at zero, and the click integral is the ordinary
integral minus the dark term. A repeated bit is evaluated only once.
The rule is signed and is used to compute moments. Form $A_j=a_j Z+G_j$
in the rule, with centered jointly proper Gaussian residuals independent
of base data. Proper means $\mathbb{E} G_i G_j=0$. Use Wick expansion until
positivity of their covariance has been established. With
$\partial_z=(\partial_x-i\partial_y)/2$ for $z=x+iy$, put

$$
\begin{aligned}
c_{ij}&=\mathbb{E}\partial_{A_j}\eta_i,\qquad
\ell_i=\mathbb{E}\bar Z B_i,\qquad u_{ji}=\mathbb{E}\bar B_j B_i-\ell_j\ell_i,\\
a_i&=\ell_i\langle C L_i\rangle,\qquad
\mathbb{E}\bar G_j G_i=u_{ji}\langle L_jL_i\rangle+
\ell_j\ell_i\langle C L_jL_i\rangle-a_j a_i\quad (j\le i).
\end{aligned}\tag{H1}
$$

Here and below scalar filters use limiting entries and brackets have
the F8 weights. Conjugation symmetry makes these numbers real.
Everything needed for $c_{ij}$ and $B_i$ uses only earlier fields, so
the recursion is triangular.

◦ `sm_pilot.tex:sm:I87 (S8.1), eq:residual-grams (S31) / lines 9--219`

#### S8.1  Proof of the finite history rule F3

*Proof.*  For $0\le s<1$ insert a factor

$$
h_s(Z_i)=\frac{d_m}{1-s}\exp[-s|Z_i|^2/(1-s)]
$$

on dark and $1-h_s$ on click, using the full $Z=U\xi$. For
$0\le s\le p/2$ these give conditional probabilities for independent marks
eventually since $d_m<1-p/2$. At $s=1$ replace a dark factor by
$\pi d_m$ times a point mass at zero acting on the joint area density.
This is exact for the physical law of the observable data. Indeed dark
means projection on vacuum, obtained by evaluating the coherent projector
at zero. Inclusion and exclusion on distinct sites gives the click
projectors, and integrating unused continuous outcomes gives identity.
At a marked site of the scalar rule use mass $d$ times a circular
Gaussian of variance $1-s$, with variance zero interpreted as a point mass.
For regularization add a fresh independent standard circular vector times
$\sigma>0$ after forming each $B_i$ and each $X_i$. Include the $B$ noise
in $u$ and add $\sigma^2\mathbf{1}_{i=j}$ in the last covariance.
Recompute all scalar centerings for this modified rule. A deterministic
vanishing perturbation of the implemented centerings can be added
unchanged throughout the interpolation.

**Haar regression on the positive interval.** Expose the initial pair $(\xi,Z)$ and the marks. Since the marks depend
on the unitary only through $Z$, the remaining identification is Haar
between the complex complements. At either type of query the image of
a fresh perpendicular component is uniform on the opposite sphere of
its length, and conditional on this image the unused identification
is again Haar. This follows from left and right invariance covering each
fiber of a given isometry on the exposed span. Expose each independent
noise just before its use. Normalize complex inner products by $m$.
The normalized squared lengths of $\xi,Z$ tend to one.

The induction keeps two empirical descriptions. On the input the
$Y_i-\ell_i\xi$ are jointly proper normals independent of type, the base
input and past input noises. On the output the $A_i-a_i Z$ are jointly
proper normals independent of class, $Z$, marks and past output noises.
Each independence statement is in its own scalar description. At the
start the input coordinates have their given laws by type. The output
is an independent standard circular vector rescaled to length $\|\xi\|$.
The limiting base law follows, including the conditional coin probabilities.
The paired columns after projection off the initial pair have limiting
Gram matrix

$$
\begin{gathered}
(Y_i^\perp,B_i^\perp)=(Y_i-\ell_i\xi,B_i-\ell_i Z),\qquad
(X_i^\perp,A_i^\perp)=(X_i-a_i\xi,A_i-a_i Z),\\
\begin{pmatrix} u&0\\0&\Sigma\end{pmatrix},\qquad
\Sigma_{ji}=u_{ji}\langle L_jL_i\rangle+
\ell_j\ell_i\langle C L_jL_i\rangle-a_j a_i+\sigma^2\mathbf{1}_{j=i}.
\end{gathered}\tag{S31}
$$

The first line uses limiting projection coefficients. The exact finite
projections use the empirical correlations divided by the initial
squared length and give the same limits.

Before the adjoint query the projection on $Z$ tends to $\ell_i$.
For every earlier $G_j$, including those of other trajectories, proper
Gaussian integration by parts gives

$$
\mathbb{E}\bar G_j\eta_i=\sum_{l<i}\Sigma_{jl}\mathbb{E}\partial_{A_l}\eta_i .
$$

For polynomials this just pairs $\bar G_j$ with each unbarred factor
in turn. Thus $B_i-\ell_i Z$ has zero limiting projection on all the
$A^\perp$ columns. Its remaining correlations are $u_{ji}$ with the
earlier $B^\perp$ columns. If $u_-$ is their Gram matrix and $b$ this
column of correlations, the regression coefficients tend to $u_-^{-1}b$
and the fresh squared length divided by $m$ tends to
$u_{ii}-b^*u_-^{-1}b$. This is at least $\sigma^2$ since the new independent
output noise has that variance and is orthogonal to every past column
in the limit. Transport to the input therefore gives the indicated
combination of earlier $Y^\perp$ plus a proper independent innovation
of the remaining variance. This realizes the law with Gram $u$.

For the forward query the limiting projection of $L_iY_i$ onto $\xi$
is $\ell_i\langle C L_i\rangle$. To see the other orthogonality explicitly,
on each type a real quadrature filter acts as
$\lambda_0 y+\lambda_1\bar y$, with coefficients the half sum and half
difference of the two entries. Paired against any $Y_j^\perp$, $j\le i$,
the filtered base term has zero correlation by independence. The residual
term gives $u_{ji}\langle L_i\rangle=0$, since the conjugate term pairs
to zero by properness. The input noise gives zero as well.
For the $X_j$ correlations, real and imaginary residual covariances are
each $u_{ji}/2$, with mixed covariances zero by reality and properness.
The filtered base has variances $C_s/2$ before the filters, so the
correlation after subtracting the base term is exactly $\Sigma_{ji}$
in (S31). The regression is therefore on the
earlier $X^\perp$ alone, and the Schur variance is at least $\sigma^2$
by the fresh input noise. Transport gives the stated output Gaussian
innovation. These statements include the first query with empty regression
and prove by induction strict positivity of both Gram blocks at positive
noise.

**Empirical justification and rates.** We justify this induction simultaneously for the Gram entries and
every fixed polynomial average. At fixed positive noise and a fixed
positive-channel point keep two estimates for each average. Its deviation
from its limit has $L^b$ norm $O_b(m^{-1/2}+\Delta_m)$ at every fixed
order, and for each fixed tolerance the failure probability is
$O_L(m^{-L})$ for every fixed $L$. For independent Gaussian columns with
bounded covariances by type both follow by the following elementary bound.
Conditional on an old array, for a fresh centered independent polynomial
value $g_i$ per site with uniformly bounded moments through $2l$,

$$
\mathbb{E}\left|\frac1m\sum_i a_i g_i\right|^{2l}
\le C_l m^{-l}\frac1m\sum_i |a_i|^{2l}
$$

with the $a_i$ fixed by that array. Expand the product. Only index
partitions with multiplicities at least two survive, giving at most $l$
distinct indices. For each partition sum absolute values using
$\sum |a_i|^j\le m(m^{-1}\sum|a_i|^{2l})^{j/(2l)}$ and multiply.
The same proof covers centered bounded coins. A positive-proportion class
costs only a constant. Conditional means in the initial marking step are
handled by first using independent standard output coordinates. Replacing
them by the radially rescaled coordinates costs $O_b(m^{-1/2}+\Delta_m)$
in each weighted average by the bounded gradient of $h_s$, the polynomial
growth of the weights and concentration of both squared lengths about
their deterministic means. Restrict first to lengths bounded below after
normalization. The discarded probability is smaller than any inverse
power by the moment bound about the deterministic means. This also
explains why a slow deterministic drift does not reduce the fixed-error
probability estimate.

To implement a transported innovation, project an independent circular
normal vector off the finite old span, then normalize and multiply by
the prescribed length. The empirical inner products with the old
columns are $O_b(m^{-1/2})$ by the displayed bound. The Gram inverse
and the square roots of the positive Schur variances are smooth with
bounded derivatives on a small fixed neighborhood of the limiting
data. On that neighborhood the projection coefficients of the fresh
normal are $O_b(m^{-1/2})$, and its normalized length is
$1+O_b(m^{-1/2})$ in the same moment sense. Regression coefficients
and the required normalized query lengths differ from their limits by
$O_b(m^{-1/2}+\Delta_m)$. Expanding any fixed polynomial and applying
Hölder to products of coefficients and empirical moments transfers
both estimates through the update. Fixed-error estimates use continuity
and a finite union bound on the required moments. On exceptional sets
the actual queried columns have at most polynomially growing absolute
moments by direct finite-depth expansion using bounded entries of $U$,
the base moments and the independent noise moments. The base coins are
bounded. Cauchy–Schwarz with the arbitrary fixed powers of the exceptional
probabilities absorbs this polynomial growth. Both estimates therefore use the regression inverse only on the good event. These arguments
justify the induction jointly for the finitely many histories.

**Continuation of the observable averages.** Fix first all degrees, queries, a test average $A$ and an even integer
$2l$. Let $\mu(s,\sigma)$ denote its scalar moment. The limiting scalar
recursion, centerings included, consists of polynomials in $s,\sigma$
because Wick expansion uses covariances only and the marked base variance is
$1-s$. No inverse regression matrices enter that recursion. Use the
modified scalar coefficients in the finite algorithm, with any specified
vanishing coefficient errors added as constants. For a fixed $\sigma>0$
consider $\mathbb{E}|A-\mu(s,\sigma)|^{2l}$ with the marked integration rule.
Only the positive channel and the endpoint will require a probability law.

Expanding in entries of $U,\bar U$ and site data at fixed depth produces
at most $O(m^K)$ monomials for some fixed $K$ with bounded deterministic
coefficients on $[0,1]$ at fixed $\sigma$. Integrate independent noises
and collapse repeated bit indicators before expanding clicks. Unused
marks integrate out because their two factors sum to one. Each term
uses the full heterodyne law only at a bounded number of sites,
independent of $m$. At fixed $U$ the real covariance on those sites in
the $\sqrt2$ convention is $I+E$ with common positive lower and finite
upper bounds. Every entry of $E$ has mean zero by phase invariance,
permutation symmetry and the exact scale $d_m$. Each entry is
$O_\nu(1)$-Lipschitz by the real conjugation formula, so
$\mathbb{E}_U\|E\|^j=O_j(m^{-j/2})$ for each fixed $j$ by (E1).
No entrywise independence is required.

Expand the Gaussian density on this fixed-dimensional block along $I+tE$
at $t=0$ through degree $N>2K+2l+2$. The remainder has absolute bound

$$
C_N\|E\|^{N+1}(1+\|Z\|^{C_N})e^{-c\|Z\|^2}.
$$

Indeed each differentiation of the inverse inserts one $E$ between
bounded inverses, that of the determinant logarithm gives a trace of
such products, and derivatives of the exponent add at most quadratic
coordinate factors at each step. The segment is uniformly positive
definite. Integrals of the envelope times any fixed coordinate polynomial
and the expanded marks are bounded uniformly through $s=1$ since
$h_s\le2$ for $s\le1/2$, and
$\int h_s\,\mathrm{d}^2 Z=\pi d_m/s\le2\pi$ thereafter, with the stated
mass at the endpoint. The total remainder after Haar averaging is
$O(m^{K-(N+1)/2})=o(m^{-l})$.

Each retained coefficient is a polynomial in $s$ of bounded degree
because the base standard Gaussian times $h_s$ is $d_m$ times a circular
Gaussian of variance $1-s$. Degree bounds are independent of $m$ since
$K,N$ and the number of used sites are fixed. Lagrange interpolation
at one more point than this degree in $(0,p/2)$ gives the bound
$O_l((m^{-1/2}+\Delta_m)^{2l})$ at one from the positive-channel moment
bounds, with the same order for the remainder. The exact endpoint
expression is a polynomial in $\sigma$ of bounded degree by finite
expansion since the physical data law is independent of the noises.
Interpolate from finitely many fixed positive values to zero. At this
endpoint the integrand uses only observables, so the result is a genuine
nonnegative moment. Taking roots and increasing $2l$ gives the claim.
If a continuous variable is retained on the common unread class, the
covariance of the residuals there is the limit of the Gram of
$A_i-a_i Z$ and hence positive semidefinite. Summing the two bit integrals
restores the ordinary Gaussian base for field-only tests, which proves
the class assertion.  □

For comparison, if $B=\mathbf{1}_{\rm het}Z$ and $L$ alternates between zero
and the filter $(1,-1,0)$, then although both are centered, the limiting
output energy along the latter subsequence is
$g(1-g)\alpha+g^2\langle C L^2\rangle>0$ by (H1).
Entry convergence in F3 avoids this obstruction. Also a positive joint
law with a continuous Gaussian marginal $Z$ cannot have a positive
dark submeasure at $Z=0$. Only the observable interpolation was used.

<a id="step11"></a>

### 11 · F5 · Scalar updates and spectral initialization

Uses entries [02](#step02), [03](#step03), [05](#step05), [06](#step06), [08](#step08), [09](#step09), [10](#step10)  ·  [Back to the list](#sec3)

◦ `app_pilot.tex:eq:ysolve (H2), eq:ideal (H3), lem:F5 / lines 104--201`

#### Two scalar updates

Let $Q(y)=1-e^{-K'(y)}$, $J_q=\phi'(-\log(1-q))$ and
$j_q=q/(\rho+q)$. The one-field scalar rule at state $q$ will be

$$
A=qZ+\sqrt{q(1-q)}\,G,\qquad G\ \text{independent standard circular}.
$$

It starts with $A=0,q=0$. For $0<q<p$ the dark submeasure of $A$
is $d$ times the circular normal of variance $q(1-q)$, while the total
law has variance $q$. Thus the observable conditional dark probability is
$R_q=d(1-q)^{-1}\exp(-|A|^2/(1-q))$, also valid at $q=0$.
Use $\eta=Z$ on the heterodyne block, $A$ on unread sites and zero on
dark. On clicks choose a rule as follows, with the indicated $z$.

$$
\eta_{\rm L}=\frac{1+\rho}{\rho+q}A,\quad z=g+fj_q,\qquad
\eta_{\rm N}=\frac{A}{1-R_q},\quad z=g+fJ_q .
$$

Here unread means ignored by that trajectory. With $\tau=(1-z)(1-q)$
solve

$$
\frac{(1-y)(1-Q(y))}{y}=\frac{\tau}{z},\qquad
\tau_y=(1-y)(1-Q(y)).\tag{H2}
$$

For $0<z<1$ the left side decreases strictly from infinity to zero.
Define the update by

$$
B=\eta-(1-z)A,\quad L=\frac{y}{z(1-y)}
\left(\frac C{yC+\tau_y}-I\right),\quad
A_{\rm next}=U L U^\dagger B,\quad q_{\rm next}=Q(y).\tag{H3}
$$

All division in lists is entrywise. F8 gives $\langle L\rangle=0$.

The subtractions in (H3) implement the centerings
of F3. Supplemental Material, Sec. S8.2 verifies the scalar update and passes from polynomial
tests to the smooth site response at each fixed depth.

**Fixed points and scalar rates.** Write $q_*(f,g)=Q(z_*)$ for the nonlinear fixed point
$z_*=g+fJ_{Q(z_*)}$ from F1 and $q_L(g)=Q(z_L)$ for the linear one
$z_L=g+fj_{Q(z_L)}$. Use the positive roots at $g=0$ in the present
regime. The linear rule has the same uniqueness and strict crossing
by the F1 proof. Indeed for $q=t/(1+t)$ and $h=t/(\rho-t)$ we have
$j_q<t/\rho$, and writing $j=j_q$,

$$
1-q+h-(1+h)j-tj'/j=\frac{h\rho-q^2}{\rho+q}>0 .
$$

Here $h\rho>t>q^2$ and $j$ has the same initial slope as $J(t)$.
Both roots persist continuously as $g\downarrow0$ by strict crossing
and local differentiability. If $q=Q(v)$ is below its fixed point
and $q+g>0$, then $v<z$ by the sign of the crossing residual.
Also $z$ is at most the fixed coordinate by monotonicity. Comparing
the two sides of (H2) at $v$ and $z$ puts $y$ strictly
between them. Hence both iterations from zero at $g>0$ increase to
their fixed points. At $g=0$ nonlinear iteration from $q_L(0)>0$
increases to $q_*(f,0)$ by the strict comparison on clicks.
Denote its states by $q_j(f)$, including $q_0(f)=q_L(0)$.

There is geometric convergence at each strict fixed point. Write
$z=z(q)$ for the chosen output rule and $T(q)=Q(y)$ for the update.
At a fixed point with $y=z$, implicit differentiation gives

$$
T'(q)=Q'(z)\,
\frac{(1-z)/z+(1-q)z'(q)/z^2}
{(1-q)/z^2+(1-z)Q'(z)/z}\in(0,1).
$$

The denominator minus the numerator including $Q'$ is
$(1-q)(1-Q'z')/z^2>0$ by strict crossing. A small interval therefore
has contraction factor $\theta<1$, entered after finitely many steps
by monotonicity. For $g=0$ these choices can be common for $f$ near
one by continuity, first using the iteration at one with strict slack.
In particular $0\le q_*(f,0)-q_j(f)\le C\theta^j$ there. Strict brackets,
derivative bounds and finite entry into such an interval are effective
at a given interior point by continuity with effective local enclosures
from (E6), (E5) and (H2).

**Lemma F5 (spectral initialization and refinement).** Use $q_L=q_L(0)$ for this prefix. In the real spectral problem of F4
let $v$ be a real unit eigenvector for the largest positive eigenvalue
of $W^{1/2}H W^{1/2}$. Set

$$
M_L=P_{\rm unread}+\frac{1+\rho}{\rho+q_L}P_{\rm click},\qquad
R_L=d(I-M_L)+(1-q_L)M_L .
$$

Normalize $R_L^{-1}HW^{1/2}v$ to norm $\sqrt{mq_L}$ to obtain $w(f,0)$.
Use zero fallback on ties or undefined operations. Take $j$ nonlinear
steps (H3) with $g=0$ starting there at $q_L$, using only
$U$ and prefix bits, to obtain $w(f,j)$. For fixed $f,j$ the prefix
empirical law of field and bit converges in probability with second
moments to the F9 target with $q$ replaced by $q_j(f)$. The remaining
empirical field alone has the corresponding circular Gaussian limit.
Moreover

$$
\limsup_{m\to\infty}\mathbb{E}\|w(f,j+1)-w(f,j)\|_m^2
\le 4(q_*(f,0)-q_j(f)) .
$$

◦ `sm_pilot.tex:sm:I332 (S8.2) / lines 221--313`

#### S8.2  The scalar dynamics

**Checking the scalar rule.** In the ordinary Gaussian integral $\mathbb{E}[Z\mid A]=A$, whereas the dark
term sets $Z=0$. At a threshold site testing $Z$ against a function of $A$ and the
bit gives the same result as testing $\eta_{\rm N}$, provided the
products are absolutely integrable under the ordinary and the marked
integrals. Polynomial growth suffices for all tests used here. This uses a signed integral only on the $Z$ side.
The click integrals of $\bar Z A$ and $|A|^2$ are $q$ and $q-dq(1-q)$.
Their ratio at positive $q$ gives the linear rule. Thus
$\eta_{\rm L}$ is the orthogonal projection of $\eta_{\rm N}$ on the
space of bit-dependent multiples of $A$ in the positive observable law.
The squared norms at a bit site are $q+(1-q)j_q$ and $q+(1-q)J_q$,
respectively. For the second use
$\mathbb{E} |A|^2 R_q/(1-R_q)=(1-q)J_q$ by (E6).
Consequently $j_q<J_q$ at $0<q<p$ because $(1-R_q)^{-1}$ varies on
a continuous range on clicks. They agree at zero. Including all classes,

$$
\mathbb{E}\bar Z\eta=\mathbb{E}|\eta|^2=q+(1-q)z,\qquad
\mathbb{E}\bar A\eta=q,\qquad \mathbb{E}\partial_A\eta=1-z .
$$

For the last equality use Gaussian integration by parts with
$(\bar A-q\bar Z)/(q(1-q))$ in each of the ordinary and marked
integrals, or differentiate at zero where the average slope is $1-g$.
At zero $B=\mathbf{1}_{\rm het}Z$. Expanding at any state gives
$\ell_i=z$ and $u_{ii}=z\tau$ in (H1).
For $D_C=C/(yC+\tau_y)-I$, the new projection and squared norm are

$$
\frac y{1-y}\langle C D_C\rangle=Q(y),\qquad
\frac y{(1-y)^2}\langle (y C+\tau_y)D_C^2\rangle=Q(y).
$$

For the second expression substitute $z\tau=z^2\tau_y/y$ in
(H1) after adding back $a_i^2$. To evaluate, use
$\langle C^2/(yC+\tau_y)\rangle=(1-\tau_y)/y$ from F8 and
$\langle C\rangle=1$, then expand the square. This proves the one-field
recursion, with residual variance $Q(y)(1-Q(y))$.

**Passing to the smooth maps at fixed depth.** For the polynomial approximants, on each class the ordinary field has
law $aZ+\sqrt v G$ in the scalar rule, for its actual scalar projection
$a$ and variance $v$. The dark measure is $d$ times the centered normal
of variance $v$. Near every ideal positive-time state,
$v>0$ and $a^2/(a^2+v)<p$, so the ratio of the dark density to the
total one is at most $d(a^2+v)/v<1$. These observable one-field moments
determine a law by Gaussian tails. To pass from F3 to weak empirical
convergence in probability, from every subsequence extract one with all
monomial averages converging almost surely by a diagonal choice. The
bounded second moments imply tightness and higher moments pass all
polynomial integrals to weak limits. The unique limit is therefore
the indicated law. On unread or continuous classes apply the same
argument to $(A,Z)$. Continuous tests of fixed polynomial growth converge
also in expectation by higher moment bounds. This applies in particular
to the squared difference of a polynomial update and the desired update
on that polynomial trajectory.

Approximate $(1-R_q)^{-1}$ by real polynomials in $x=|A|^2$ in
$L^2(x e^{-x/q}\mathrm{d} x)$ at the ideal state. To prove density take
a function orthogonal to all polynomials. Its Laplace transform against this measure
is analytic about zero by Cauchy–Schwarz, with all derivatives zero.
Continuation to the imaginary axis and Fourier uniqueness give zero.
This controls the $L^2$ error after multiplying by $A$ in both ordinary
and marked integrals, by the bounded ratio of their radial densities.
The mean derivative error is controlled by the integration by parts
formula and Cauchy–Schwarz for the same integrals. Include the computed
F3 centerings of each approximant. Thus the centered step and all its
one-field scalar parameters approximate those for (H3) at
the desired input parameters. Once a polynomial is fixed the errors vary
continuously on a small neighborhood of that input, by Gaussian integration
and the fixed denominator gap for the desired map.

Choose polynomials backwards in the trajectory. Prescribe a small error
per step and for the final scalar outputs. Once the last map is chosen,
its continuity specifies an admissible incoming scalar error. Use that
error as the preceding step's outgoing requirement and continue, with
the first step exact. This works for any finite collection of trajectories
in the proof, by imposing the smallest incoming tolerances at common
steps. The filters and desired rule coefficients stay at their prescribed
deterministic values. If the error of a step evaluated on its polynomial
input has limiting mean square at most $\xi^2$ in normalized norm, the
root mean square difference of the two output fields is bounded in limsup
by $C(\xi+\Delta)$ where $\Delta$ is the preceding root mean square
difference. Indeed use the operator bound and the Lipschitz constant of
the desired centered rule, finite since $R_q\le d/(1-q)<1$ and
$x e^{-x}$ is bounded. Iterating this inequality at fixed depth and
sending $\xi$ to zero proves convergence for bounded Lipschitz tests in
probability, for second moments in $L^1$ and for the expected inner
products with $Z$ on nonthreshold sites by Cauchy–Schwarz. In particular
for two such fields the difference between their expected squared
distances per coordinate on any two classes tends to zero. For fixed
polynomial approximants this holds by (H1) after summing
the bit integrals, even if the two trajectories use different prefixes.
The mean square comparison then gives the assertion for the desired maps.
It requires no positive joint law of hidden amplitudes at bit sites.

◦ `sm_pilot.tex:sm:I484 (S8.3), eq:unread (S32) / lines 314--450`

#### S8.3  From the spectral line to the nonlinear pilot

*Proof.*  Take $g>0$ first and iterate the linear rule from zero with mixed
data. Use subscripts $s,t$ for time, so $L_t$ is the filter at state
$q_t$, $z_t=g+fj_{q_t}$, $c_t=1-z_t$. The notation $q_t$ in this
paragraph refers to this linear trajectory. Write
$B_t=\mathbf{1}_{\rm het} Z+(M_t-c_t)A_t$, where $M_t$ denotes the linear
slopes (zero on heterodyne and dark). Denote limiting empirical inner
products by $R_{st}=\mathbb{E}\bar A_s A_t$ from F3. Its formula gives

$$
R_{s+1,t+1}=\langle L_s L_t\rangle\mathbb{E}\bar B_s B_t+
z_s z_t\langle (C-I)L_sL_t\rangle .
$$

The right side is affine in $R_{st}$ with coefficient
$\langle L_sL_t\rangle\mathbb{E}[(M_s-c_s)(M_t-c_t)]$. Indeed
$A_s=q_s Z+G_s$ and $\mathbb{E}\bar G_s G_t=R_{st}-q_s q_t$, and all other
terms contain only $Z$, slopes, bits and the two scalar states.
The intercept is continuous in those states. For adjacent times the
coefficient tends at the linear fixed point $z=z_L,q=q_L(g)$ to

$$
\langle L^2\rangle\{z(1-z)+(1-q) f\rho/(\rho+q)^2\}<1.
$$

In fact $\mathbb{E} M=1-z$,
$\mathbb{E} M^2=1-f-g+fp(1+\rho)^2/(\rho+q)^2$, and its variance is the
bracket. At $y=z$ the filter is the one from F8 at that point of the
input curve. The strict inequality is exactly
$Q'(z)f\,\partial_q j_q<1$ by (S28).
The limiting coefficient is nonnegative. The limiting affine map
fixes $q$ by evaluating at two copies of the identical field.
Thus $|R_{t,t+1}-q|$ eventually obeys a recursion bounded by a fixed
factor below one times the previous error plus a quantity tending to
zero. Iterating and splitting at any fixed late time gives convergence
to zero. Since the one-time norms tend to $q$ as well,
$\lim_t\limsup_m\mathbb{E}\|A_{t+1}-A_t\|_m^2=0$.

Write $\simeq$ for vanishing root mean squared normalized distance
in the three successive limits $m\to\infty,\ t\to\infty,\ g\downarrow0$,
using limsups. For the next calculation let
$q=q_L$, $z=fj_q$, $\gamma=1-q$, $\mathcal C=U C U^\dagger$.
All linear coefficients converge to these limiting ones. Replacing the
auxiliary block by unread sites costs $O(\sqrt g)$ in root mean square by
the class second moments of $Z,A_t$ and the bounded filter. Consequently

$$
A_t\simeq (\mathcal C-\gamma I)(z\mathcal C+(1-z)\gamma I)^{-1}
(M_L-(1-z)I)A_t .
$$

Multiplying by the bounded denominator and collecting yields
$[\mathcal C(I-M_L)+\gamma M_L]A_t\simeq0$. The three entries of $R_L$
are $d$ on dark, $\gamma$ on unread and
$\gamma(1+\rho)\omega/(\rho+q)$ on click, all positive.
Substitution gives $d(I-M_L)R_L^{-1}=I-W/\omega$. Using
$\mathcal C=d(I-\lambda H)^{-1}$ and multiplying on the left by
$I-\lambda H$ gives

$$
(I-(\lambda/\omega)HW)R_L A_t\simeq0 .
$$

Left multiplication by $W^{1/2}$ puts this in the self-adjoint
eigenproblem of F4. In that mixed experiment the prefix marginal is
exactly the true one. Off the exponentially small F4 event all eigenvalues
on the complement of the real top line are separated from $\omega/\lambda$
by a fixed positive gap. Hence $W^{1/2}R_L A_t$ approaches the real span
of $v$ in normalized root mean square. Substitution back into the last
display gives the same assertion for $A_t$ and the line of
$R_L^{-1}HW^{1/2}v$. Its unnormalized generating vector has norm at least
the top eigenvalue divided by $\|R_L\|$, by the eigenvector equation.
For fixed $g,t$ the exceptional events cost $o(1)$ by F3's fourth moments.
The normalized length of $A_t$ tends to $\sqrt{q_L}$ in these limits.
The distance to one of two vectors of prescribed length on a line is
at most twice the distance to the line plus the error in length
by orthogonal projection. We have proved

$$
\min_\pm\|A_t\mp w(f,0)\|_m\simeq 0
$$

where for a scalar distance this means convergence to zero in root
mean square.

Follow with $j$ nonlinear steps on the same mixed data, producing
$A_{t,j}$ with scalar $q_{t,j}$. For each fixed $j$ these states tend
to $q_j(f)$ as $t\to\infty$ then $g\downarrow0$. The denominator gap and
all filter bounds are uniform on a small neighborhood of these finitely
many limiting states. Apply the preceding comparison inductively with
the *same* sign from the linear comparison. The desired rules are
odd on bit and unread sites. On the disappearing heterodyne sites the
cost is bounded in root mean square by the two class norms of $Z,A_{t,j}$
times $\sqrt g$ and fixed multipliers, plus the previous comparison error.
On other sites use the Lipschitz constants and scalar continuity, with
coefficient errors bounded by a vanishing constant times the field
norm. Thus the distance to the signed $w(f,j)$ vanishes in the same
three limits. Both signs of the empirical mixed field, jointly with a bit where
present and omitting any heterodyne outcome, converge to the same
limiting symmetric law on each class. Apply the bounded Lipschitz
and second moment comparisons to each sign before making the random
choice. Since the marginal law of the data-only vector does not depend
on $t,g$, this proves its asserted empirical convergence. No bit needs
to be observed together with an amplitude at the same site.

Let $B'$ be a deterministic positive-proportion group unread by the
mixed experiment. Write $v_f=\mathbb{E}[Z_{B'}\mid U,O_f]$, where $O_f$
includes the mixed data actually used. F1 and (S20) imply
$\mathbb{E}\|v_f\|^2/|B'|\to q_*(f,g)$.
Using additionally measured heterodyne coordinates on $B'$ as tests
in F3 gives

$$
\lim_m \frac{\mathbb{E}\|(A_{t,j})_{B'}-v_f\|^2}{|B'|}
=q_*(f,g)-q_{t,j}.\tag{S32}
$$

Indeed the expected cross product with $v_f$ equals that with $Z_{B'}$
by measurability, and the latter divided by $|B'|$ tends to $q_{t,j}$
as does the squared field norm there. For two consecutive iterates the
triangle inequality in root mean square on $B'$ bounds their distance
by the sum of two square roots from (S32). The cross-class
comparison after F3 gives this same bound on all sites. Pass through
the three limits, using the common sign. This proves the claimed bound
on successive squared distances by monotonicity of the scalar states.
□

**Finite linear residual identity.** As a direct check on this initialization let $q=q_L$, $z=fj_q$,
$\gamma=1-q$, $\mathcal C=U C U^\dagger$, and let $F_L$ be the linear
fixed-point residual

$$
F_L(w)=w-(\mathcal C-\gamma I)[z\mathcal C+(1-z)\gamma I]^{-1}
[M_L-(1-z)I]w .
$$

For $w=w(f,0)$ and $s$ the positive top value, the exact identity is

$$
[zd I+(1-z)\gamma(I-\lambda H)]F_L(w)
=(1-\lambda s/\omega)R_L w .
$$

Indeed the clearing calculation in F5 is an equality before the errors
are dropped, giving $(I-(\lambda/\omega)HW)R_L w$ on the right.
This reduces as displayed since $HW$ acts on $HW^{1/2}v$ by $s$.
The left multiplier has smallest eigenvalue at least
$z d+(1-z)\gamma(1-\lambda)>0$. Thus the normalized linear residual
has failure $\le C_\eta e^{-c_\eta m}$ at each fixed tolerance $\eta$
by F4. This conclusion uses the linear fixed-point map, distinct from
the nonlinear full-record equation of F6.

<a id="step12"></a>

### 12 · F6 and F13 · Residual and comparison of signs

Uses entries [05](#step05), [06](#step06), [10](#step10), [11](#step11)  ·  [Back to the list](#sec3)

The two limits use the same measured data on the overlap of the prefixes. Comparing independent copies of fields with the correct one-site laws would not prove the sign comparison.

◦ `app_pilot.tex:lem:F6 (F6 and F13), lem:F13 (F6 and F13) / lines 209--221`

**Lemma F6 and F13 (residual and sign comparison).** For every fixed tolerance and fixed $\xi>0$, for $f<1$ sufficiently
close to one and every sufficiently large fixed $j$ depending on $f$,
the pilot $w(f,j)$ is typical for the full record and has full F9
normalized residual within the tolerance with probability at least
$1-\xi$ eventually. For every $\varepsilon>0$ there is a coarse
$(f_0,j_0)$ such that for all fixed $f_0<f<1$ and sufficiently large
fixed $j$ depending on $f$,

$$
\limsup_m \mathbb{E}\min_\pm\|w(f,j)\mp w(f_0,j_0)\|_m^2<\varepsilon .
$$

◦ `sm_pilot.tex:sm:I652 (S8.4), eq:w5pilotrate (S33) / lines 470--511`

#### S8.4  Residuals and sign comparison

*Proof.*  For F6 and F13 compare two pilots on nested prefixes. For $f$ near one, the scalar fixed points differ from the full ones
by $O(1-f)$ by the strict crossing and implicit differentiation.
By the scalar rate, the coefficients at step $j$ thus differ from the
full coefficients by $O(1-f+\theta^j)$. At $y=z$ the filter reduces
to F8. The site changes away from the omitted block are bounded by
$C(1-f+\theta^j)|w_i|$ by the denominator gap and boundedness of
$T e^{-T}$. Filling the omitted bits costs at most $C$ times the field
norm on that block, whose squared normalized value tends in mean to
$(1-f)q_j(f)$ by F5. The expected squared change in the next step
therefore yields

$$
\limsup_m\mathbb{E}\|F(w(f,j))\|_m^2\le C(1-f+\theta^j)\tag{S33}
$$

by F5 and the triangle inequality. The empirical bounded Lipschitz
tests lose at most $2(1-f)$ on the omitted block, and the prefix target
depends continuously on $q_j$ by the explicit Gaussian and conditional
bit probabilities. The second moment follows from F5 on both blocks.
Markov gives the first assertion.

For two prefixes use a common auxiliary block and a common $B'$ beyond
both. Measurements on disjoint sites commute. In this mixed experiment
the two conditioning data sets are nested, so the two conditional
means are nested orthogonal projections of the same square-integrable
vector. The limiting expected squared distance per site of the means
is $q_*(f,g)-q_*(f_0,g)$. Apply (S32) on the common unread
block at both ends. F3 transfers the squared distance between the two
mixed fields to all sites before minimizing over signs. Comparing to the
two data-only trajectories and minimizing over their relative sign then
gives the root mean square limsup bound

$$
\sqrt{q_*(f_0,0)-q_{j_0}(f_0)}
+\sqrt{q_*(f,0)-q_*(f_0,0)}
+\sqrt{q_*(f,0)-q_j(f)} .
$$

The common mixed experiment has the correct marginal for both nested
prefixes. The first and third terms can be made arbitrarily small at
their respective fixed fractions. The middle term is small uniformly
over $f>f_0$ by monotonicity from the same projections and continuity
at one. Choose $f_0$ first, then $j_0$, then $j$ for each $f$.  □

<a id="step13"></a>

### 13 · F12(a,b), S1 · Optical comparison on the mask graph

◦ `app_excursion.tex:thm:gap (18), lem:S1 (18), eq:gap-strong (N1), eq:click-energy (N2) / lines 13--34`

**Theorem 18 (F12(a,b) and S1, local chain).** Take $d_0\ge m\ge1$ modes in a product of undisplaced squeezed vacua of strengths $0\le r_j\le r<\infty$, with arbitrary phases. Apply any passive unitary. Let $\pi$ be the joint click law on any $m$ output modes, leaving the others unread. In particular $d_0=m$ gives the full mask, with any number of active inputs. For masks $s,t$ let $s\sim t$ mean Hamming distance one. Define

$$
H(s,t)=\frac{m\mathbf{1}_{\{s=t\}}+\mathbf{1}_{\{s\sim t\}}}{2m}.
$$

From $s$ draw $t$ by $H$, then draw $s'$ with weights $m\pi(t)$ at $t$ and $\pi(s')$ at each neighbor. Use any probability law if the normalizer vanishes. On $\mathrm{supp}\pi$ this kernel $K_\pi$ is reversible and positive semidefinite. Its spectral gap satisfies

$$
\operatorname{gap}(K_\pi)\ \ge\
\frac{1}{(11+4\sqrt2)(1+\sinh^2 r)m}
\ \ge\ \frac{1}{17(1+\sinh^2 r)m}\ \ge\ \frac{1}{2G_r m},
\quad
G_r=e^{2r}(2C_r+1),\quad C_r=8(40e^{2r}+1)^2 .\tag{N1}
$$

Here the gap is one minus the largest eigenvalue on mean-zero functions, with gap one on a singleton. The physical number $\mathsf N_{\rm obs}$ in the measured modes satisfies, for every $\pi(t)>0$,

$$
\mathbb{E}[\mathsf N_{\rm obs}\mid t]\le
[1+(\cosh r+\sqrt2\sinh r)^2]\,|t|\le C_r m .\tag{N2}
$$

All constants are explicit. None depends on the unitary, on the number of unread modes or on any minimum nonzero weight. In particular independent attenuation before detection is allowed here. Mix each measured mode with an additional vacuum by a beam splitter and leave its other port unread.

◦ `sm_excursion.tex:sm:D125 (S14.1), eq:nbhd (S75), eq:click-dirichlet (S76), eq:click-bog (S77), eq:click-isometry (S78), eq:click-compress (S79), eq:click-stay (S80) / lines 8--139`

#### S14.1  Proof of the optical variance bound

*Proof.*  We prove the comparison in Theorem 18 of Appendix N.
Let $\pi$ be the click law on the measured modes and $H$ the
proposal that stays put with probability one half and otherwise
flips a uniformly chosen bit. The key estimate holds for every
real function $f$ on masks and every choice of real numbers $x_t$.

$$
\begin{aligned}
\operatorname{Var}_\pi f&\le G'_r\sum_t\left[
m\pi(t)(f(t)-x_t)^2+\sum_{s\sim t}\pi(s)(f(s)-x_t)^2\right],\\
G'_r&=\tfrac{17}{2}(1+\sinh^2 r)\le G_r .
\end{aligned}\tag{S75}
$$

In particular one can use $G_r$ throughout. The displayed comparisons of constants follow from $\cosh r,\sinh r\le e^r$ and $C_r\ge 8(40e^{2r})^2$.

**The auxiliary distribution.** Let $q_t=\sum_s\pi(s)H(s,t)$. The redraw at $q_t>0$ is exactly $\pi(s')H(s',t)/q_t$. If $\pi(s)>0$ and $H(s,t)>0$ then $q_t>0$. Thus fallback is never reached from the support and the redraw remains there. The joint stationary flow

$$
\pi(s)K_\pi(s,s')=
\sum_{t:q_t>0}\frac{\pi(s)H(s,t)\pi(s')H(s',t)}{q_t}
$$

is symmetric and is a sum of positive rank-one forms. Summing over $s$ proves stationarity. This also proves positive semidefiniteness in $L^2(\pi)$. Subtracting the quadratic form from $\sum_s\pi(s)f(s)^2$ gives

$$
\langle f,(I-K_\pi)f\rangle_\pi
=\min_{(x_t)}\sum_{s,t}\pi(s)H(s,t)(f(s)-x_t)^2 .\tag{S76}
$$

Indeed the minimizer is the conditional mean at every $q_t>0$, and zero-mass columns cost zero. Minimizing (S75) therefore gives $\operatorname{Var}_\pi f\le2mG'_r\langle f,(I-K_\pi)f\rangle_\pi$. Diagonalizing the real self-adjoint matrix on the mean-zero subspace gives (N1), including simplicity of the stationary eigenvalue when the support has at least two points.

**Vacuum coordinates.** Use the occupation basis $|n\rangle$ of a finite number of modes, $n=(n_1,\ldots,n_d)\in\mathbb N_0^d$, with $a_i|n\rangle=\sqrt{n_i}|n-e_i\rangle$ (zero at $n_i=0$), $a_i^\dagger|n\rangle=\sqrt{n_i+1}|n+e_i\rangle$. Both $a$ and $a^\dagger$ denote columns. A vector of states has squared norm the sum of the component squared norms. In the power series representation $|n\rangle$ is $z^n/\sqrt{\prod_i n_i!}$, so $a_i=\partial_{z_i}$ and $a_i^\dagger$ multiplies by $z_i$.

For any complex symmetric $D$ of operator norm at most $\lambda=\tanh r$ write

$$
C=(I-DD^*)^{-1/2},\qquad \bar C=(I-D^*D)^{-1/2},\qquad
b=C(a-Da^\dagger).
$$

Here $*$ is the matrix adjoint. Then

$$
a=C b+D\bar C b^\dagger,\qquad
a^\dagger=D^* C b+\bar C b^\dagger,\qquad
\|C\|_{\mathrm{op}}\le\cosh r,\quad \|D\bar C\|_{\mathrm{op}}\le\sinh r .\tag{S77}
$$

To check this, factor $D=V\operatorname{diag}(\lambda_j)V^T$ with $V$ unitary and $\lambda_j\in[0,\lambda]$. In fact the real-linear map $z\mapsto D\bar z$ is self-adjoint in $\operatorname{Re}(z^*w)$ and anticommutes with multiplication by $i$. Multiplying positive eigenvectors by $i$ spans the negative eigenspaces. A real orthonormal basis on the positive subspace is complex orthonormal since it is real orthogonal to its $i$ multiple. Complete by a complex orthonormal basis of the kernel. These columns give the factorization. In the coordinates $V^*a$ the transformation to $V^*b$ reads $\cosh s\,a_j-\sinh s\,a_j^\dagger$ with $\tanh s=\lambda_j$. Inversion gives (S77).

These are complete oscillator coordinates. Here are details to justify the number gap and domain statements. In one mode realize $a=(x+\partial_x)/\sqrt2$, $a^\dagger=(x-\partial_x)/\sqrt2$ on the Hermite basis of $L^2(\mathbb{R})$. Starting from $\pi_{\rm circ}^{-1/4}e^{-x^2/2}$, where $\pi_{\rm circ}$ denotes the circle constant, apply $(a^\dagger)^j/\sqrt{j!}$. Integration by parts, $[a,a^\dagger]=1$ and annihilation of the initial vector give orthonormality and the stated actions. The polynomials multiplying the Gaussian have consecutive degrees and nonzero leading coefficients. If a function is orthogonal to them all, its product with the Gaussian has all moments zero and an entire Fourier transform by Cauchy–Schwarz with exponential weights. Its transform is zero by Taylor expansion. For clarity, convolution of this integrable product with a normal density of any positive variance then vanishes by writing the density as a Gaussian Fourier integral and using Fubini. As the variance decreases to zero these convolutions converge to the product in $L^1$, by continuity of translations there (first approximate by continuous compactly supported functions). Thus the product and the original function vanish. The unitary $h(x)\mapsto e^{-s/2}h(e^{-s}x)$ conjugates $a$ to $(e^{-s}x+e^s\partial_x)/\sqrt2$. It preserves parity. Tensor products and the passive rotations (unitaries on each symmetric tensor power) give the claim in finite dimension.

The normalized joint $b$-vacuum has series proportional to $\exp(z^TDz/2)$ by the differential equations, since multiplication by $\exp(-z^TDz/2)$ reduces them to zero derivatives. It has moments of all orders in physical number. In the diagonal modes the squared-coefficient series in total number is a product of factors proportional to $(1-\lambda_j^2 t^2)^{-1/2}$, finite for $t>1$ sufficiently close to one. Multiplying by a polynomial of degree at most $l$ gives a vector with at most $l$ excitations in the $b$ basis, by (S77) applied to each creation. Such polynomials still have finite number moments, by the creation coefficients. On arbitrary vectors with finite physical number expectation the displayed linear formulas follow by truncation in physical number. Indeed the truncations converge also under $a,a^\dagger$ by the basis formulas, the right sides defining $b,b^\dagger$ are bounded in this graph norm, and the transformed annihilators and creators are closed by their occupation actions. The formulas hold on finite physical number vectors by the above unitary realization. More explicitly, dilating a Hermite polynomial times a Gaussian in either direction leaves a Schwartz function. The differential annihilation and creation formulas on such functions agree with the closed sequence operators by integration by parts against every Hermite basis element. Passive rotations preserve finite total-number support and the number form. In particular mask projections, diagonal in physical occupations, cause no domain loss on the circuit state.

**Subtracting the clicked photons without a change of probability law.** Let $B=U\operatorname{diag}(\tanh r_j)U^T$ after absorption of the squeezing phases into the columns of $U$, and write $\psi$ for the normalized output, the $b$-vacuum for $D=B$. Let $v_t=\Pi_t\psi$ with $\Pi_t$ the record projector, so $\|v_t\|^2=\pi(t)$. Fix a mask $t$ with $l=|t|$ and remove the measured dark modes, whose occupations on this subspace are zero. Let $E$ be the real coordinate embedding of the remaining $d=l+d_0-m$ modes into all $d_0$ modes. The remaining coordinates are the clicked ones and the unread ones. Use independent integration variables $x_i\in[0,1]$ on the clicked sites, with Lebesgue measure on the cube. These variables are separate from the constants $x_t$ of (S75). Set $X_{ii}=\sqrt{x_i}$ on clicked sites and $1$ on unread sites, $X$ diagonal, $W=EX$.

Define $J$ on the mask subspace by its values on basis vectors, suppressing dark coordinates,

$$
(J|n\rangle)(x)=
\left(\prod_{i\in t}\sqrt{n_i}\, x_i^{(n_i-1)/2}\right)
|n-\mathbf{1}_t\rangle .\tag{S78}
$$

Here $\mathbf{1}_t$ is the indicator vector of the clicks. Empty products and integration over a zero-dimensional cube have value one. This is an isometry into the space of square-integrable vectors on the cube. The output basis indices are distinct and $\int_0^1 n_i x_i^{n_i-1}\mathrm{d} x_i=1$. In particular the photon subtraction bias is canceled exactly.

Put $g_x=(Jv_t)(x)$. In the series for $\psi$, set the measured dark coordinates to zero, differentiate once at each clicked coordinate and then substitute $Xz$ for the remaining variables. A monomial missing any click is killed, so this is precisely $g_x$. It is a polynomial of degree at most $l$ times a constant times

$$
\exp(z^TDz/2),\qquad D=W^*BW,\qquad \|D\|_{\mathrm{op}}\le\lambda .
$$

Each differentiation either lowers polynomial degree or multiplies by a linear form. The equality $W^*=W^T$ uses the real coordinate map. If $d=0$ all remaining states are scalars, with empty number sums. In the $D$-vacuum coordinates, denoted by $b$ locally, we have

$$
\|b g_x\|^2\le l\|g_x\|^2,\qquad
\|F b^\dagger g_x\|^2\le
(\operatorname{rank} F+l)\|g_x\|^2
\quad\text{for every matrix }F\text{ with }\|F\|_{\mathrm{op}}\le1 .
$$

For the latter commute each annihilator through its paired creator in the squared norm. The result is $\operatorname{tr}(F^*F)\|g_x\|^2+\|\overline F b g_x\|^2$. This estimate does not cost the number of unread modes.

From (S78), the unnormalized measured energy in $v_t$ is $l\|v_t\|^2$ plus $\int\|P_t a g_x\|^2\mathrm{d} x$, where $P_t$ restricts the remaining coordinates to the $l$ clicked sites. Equation (S77) bounds this last integrand by
$(\cosh r\sqrt l+\sinh r\sqrt{2l})^2\|g_x\|^2$, using the rank bound for $P_tD\bar C$. Integrate and divide by $\pi(t)>0$ to prove (N2).

**The part preserving a mask.** We need cancellation between annihilation and creation to obtain the stated dependence on squeezing. For $v$ supported on $t$, with finite number expectation, (S78) gives

$$
\Pi_t a v=J^* W a Jv+\Delta_- v,\qquad
\Pi_t a^\dagger v=J^* W a^\dagger Jv+\Delta_+ v .\tag{S79}
$$

The $a$ on the left has $d_0$ components, that on the right has $d$. The adjoint $J^*$ acts componentwise on functions of $x$, after the indicated pointwise operations. Both errors vanish in dark and unread components. On a clicked site of occupation $n\ge2$ the compressed lowering coefficient on the right before correction is

$$
\sqrt n(n-1)\int_0^1 x^{n-1}\mathrm{d} x=(n-1)/\sqrt n .
$$

At $n=1$ both projected lowering actions vanish. The correction lowers with coefficient $1/\sqrt n$ for $n\ge2$ and the raising correction is its adjoint, with coefficient $1/\sqrt{n+1}$ for $n\ge1$. Other coordinates integrate to one. This proves
$\|\Delta_\pm v\|\le\sqrt{l/2}\|v\|$ by injectivity of each nonzero shift. The formulas extend from basis sums by truncation since the integrated physical number after $J$ equals the original total number less $l$ on normalized vectors.

Put $R_1=BW$, so $W,R_1$ are contractions and $D=W^*R_1$. Using (S77) in dimension $d$ gives

$$
W a-R_1a^\dagger=A b+F b^\dagger,\qquad
A=(W-R_1D^*)C,\qquad F=(WD-R_1)\bar C .
$$

Both matrices are contractions. Indeed

$$
\begin{aligned}
(W-R_1D^*)^*(W-R_1D^*)&=W^*W-2DD^*+D R_1^*R_1D^*\le I-DD^*,\\
(WD-R_1)^*(WD-R_1)&=D^*W^*WD-2D^*D+R_1^*R_1\le I-D^*D .
\end{aligned}
$$

The creation matrix has rank at most $m$ because $WD-R_1=-(I-WW^*)R_1$ and $WW^*$ is identity on unread sites. Hence
$\|(W a-R_1a^\dagger)g_x\|\le(\sqrt l+\sqrt{l+m})\|g_x\|$.
Taking the integrated norm, applying the contraction $J^*$ and adding the two corrections in (S79) gives

$$
\|\Pi_t(a-Ba^\dagger)v_t\|
\le[\sqrt l+\sqrt{l+m}+(1+\lambda)\sqrt{l/2}]\sqrt{\pi(t)}
\le(1+2\sqrt2)\sqrt{m\pi(t)} .\tag{S80}
$$

**Changing a bit and completing the optical comparison.** Return to the full vacuum modes $b=C(a-Ba^\dagger)$ for $D=B$. Set $\hat f=\sum_s f(s)\Pi_s$. The vector $\hat f\psi$ is even in total parity. The passive transformations and the dilations preserve parity, so after its vacuum projection is removed it has at least two $b$ excitations in every nonzero component. Its squared norm after removal is $\operatorname{Var}_\pi f$. Since $b\psi=0$ and the projectors resolve the identity,

$$
2\operatorname{Var}_\pi f\le\|b\hat f\psi\|^2
=\sum_t\|\Pi_t b(\hat f-x_t)\psi\|^2 .
$$

Without the parity restriction the same number argument gives the coefficient one on the left.

Fix $t$ and put $w_s=f(s)-x_t$. Besides $s=t$, only neighbors contribute. For $\Pi_t a$ on neighbors the only possible starting mask is $s=t\cup\{j\}$ at site $j\notin t$, with occupation one there. The squared coefficient is one, and distinct $j$ are distinct vector components. The squared norm of this part is at most $d_-=\sum_{s\sim t,\,|s|>|t|}\pi(s)w_s^2$. For $\Pi_t a^\dagger$ the input is $s=t\setminus\{j\}$ with zero occupation at $j$, giving the bound $d_+=\sum_{s\sim t,\,|s|<|t|}\pi(s)w_s^2$. Hence for $a-Ba^\dagger$ the neighbor norm is at most
$\sqrt{d_-}+\lambda\sqrt{d_+}\le\sqrt{2(d_-+d_+)}$.
No orthogonality after multiplication by $B$ is required.
Together with (S80) and $\|C\|_{\mathrm{op}}\le\cosh r$, Cauchy–Schwarz gives

$$
\|\Pi_t b(\hat f-x_t)\psi\|^2
\le (1+\sinh^2 r)\big[(1+2\sqrt2)^2+2\big]
\big[m\pi(t)w_t^2+d_-+d_+\big] .
$$

The first bracket is $11+4\sqrt2<17$. Hence one can replace $17$ by $11+4\sqrt2$ in the gap bound. Using $17$ makes the comparison rational at a rational upper mean. Summing and dividing by two proves (S75) for all $x_t$, including at masks of zero weight. This completes the proof. □

<a id="step14"></a>

### 14 · F12(c,d) · Amplification of the unshifted pilot

Uses entries [X1](#stepX1), [02](#step02), [03](#step03), [06](#step06), [07](#step07), [09](#step09), [11](#step11), [12](#step12), [13](#step13)  ·  [Back to the list](#sec3)

In (S34) all occupations in a click subspace with more than one photon make zero contribution to its commutator across the vacuum boundary. The estimate is therefore for actual bit differences at the observed circuit. Neither the number of observed clicks nor the positive gap on the prefix is presumed constant on the enlarged event.

◦ `app_pilot.tex:lem:F12 (F12(c,d)) / lines 228--240`

**Lemma F12(c,d) (amplification and finite computation).** Choose fixed outer typicality and stability tests as in F9–F11, with
slack. A sufficiently accurate fixed pilot followed by the local solve
reaches a typical stable zero except with probability
$\le C\exp(-c\sqrt m)$ for all sufficiently large $m$. More precisely,
outside a Haar set of probability $\le C e^{-c m}$, conditional failure
over masks is $\le C e^{-c\sqrt m}$. The constants depend on the physical
point, thresholds and chosen pilot. In particular any prescribed inverse
power is available eventually with the same pilot. For any polynomial
bit target $D'$ there is a capped polynomial-bit procedure on sufficiently
precise internal readings giving Euclidean error $2^{-D'}$ up to the
common sign on the success event.

◦ `sm_pilot.tex:sm:I707 (S8.5), int:flip (S34), eq:w5ham (S35) / lines 512--723`

#### S8.5  Amplification and finite computation in F12

*Proof.*  At a fixed circuit let $\psi$ be the optical state, $N$ the
occupation vector and $S=S(N)$ its threshold mask, of law $\pi$.
For real $f$ on all masks take $F=f(S(N))$ as a diagonal operator
on the Fock basis and write $\Delta_i f=f(S\triangle\{i\})-f(S)$.
Only $N_i=1$ contributes to $[a_i,F]$ and only $N_i=0$ to
$[a_i^\dagger,F]$. Each coefficient has occupation factor one and
the images of distinct contributing basis vectors are orthogonal.
Consequently

$$
\|[a_i,F]\psi\|^2+\|[a_i^\dagger,F]\psi\|^2
=\mathbb{E}_{\psi}\!\left[\mathbf{1}_{\{N_i\le1\}}(\Delta_i f)^2\right]
\le\mathbb{E}_\pi(\Delta_i f)^2 .\tag{S34}
$$

In particular higher occupations contribute to a formal bit flip
but drop out of both commutators. The number gap in vacuum coordinates
and the change of oscillator basis, of squared norm at most $e^{2r}$,
give

$$
\operatorname{Var}_\pi f\le G_{\rm flip}\sum_i\mathbb{E}_\pi(\Delta_i f)^2,\qquad
G_{\rm flip}=e^{2r}.
$$

Here one uses the transformed annihilators that kill $\psi$, as in
F2. This is the form of the neighborhood bound needed below, also
obtainable with a different constant from (S75) at $x_t=f(t)$.
We can take a common upper bound for $G_{\rm flip}$ on a compact
squeezing interval.

**Amplifying a stable event.** For a compact event $\mathcal A$ in circuit and mask with joint
probability at least $0.95$, the set of circuits at which its section
has mass at least $1/2$ has Haar measure at least $0.9$ by averaging.
It is compact since the mask set is finite and the probabilities are
continuous by (S18). Inner approximation gives such a
compact event from a measurable event with slightly higher probability.
Apply (E1) to the distance to this circuit set.
Its mean is $O(1/\sqrt m)$ by using the mass at zero in the lower tail.
Thus outside Haar probability at most $e^{-c_\eta m}$ a circuit is
within any fixed $\eta>0$ in Frobenius norm of some circuit in that
set. Take $\eta$ small using (S18). The good strings at
the latter circuit have mass at least $1/4$ at the former.

At the given circuit let $D$ be Hamming distance to this set of strings.
Then $\mathbb{E} D^2\le4\operatorname{Var} D\le4G_{\rm flip} m$ by Cauchy–Schwarz on $D>0$ and the variance bound.
Enlarge $G_{\rm flip}$ to at least one. For $M(t)=\mathbb{E} e^{tD}$ and
$0<t\le1/(2\sqrt{G_{\rm flip} m})$, applying the same bound to $e^{tD/2}$ gives

$$
M(t)-M(t/2)^2\le G_{\rm flip} m(e^{t/2}-1)^2 M(t)\le G_{\rm flip} mt^2 M(t).
$$

Use $-\log(1-x)\le2x$ through $1/4$, iterate
$\log M(t)\le 2\log M(t/2)+2G_{\rm flip} mt^2$ and let the iteration number
tend to infinity at fixed $m$ (the variable is bounded). This gives
$\log M(t)\le t\mathbb{E} D+4G_{\rm flip} mt^2\le2$ at the stated upper endpoint.
For any fixed $\xi>0$,

$$
\Pr_\pi(D>\xi m)\le\exp(2-\xi\sqrt m/(2\sqrt{G_{\rm flip}})) .\tag{S35}
$$

This proves the neighborhood principle. If extra events at the new
data have joint failure $\le e^{-c m}$, impose them by Markov, losing
at most $e^{-c m/2}$ in each of the two probability estimates.

**Simultaneity for a typical observed pair.** In particular the F10 conclusion itself admits the two probability
rates of F12 after decreasing the fixed field tolerances and reserving
further slack in the inverse and compression bounds. To see this, use
as initial event the F10 conclusion for *all* eligible fields at
the given mask and circuit, with stronger constants than desired. Take
a compact subset as above. Suppose $(U',S')$ is in the enlargement of
a pair $(U,S)$ in this subset. Any $w$ meeting the new, tighter
typicality test meets the old one because changing bits increases
bounded Lipschitz distance by at most the Hamming fraction. The second
moment is unchanged. If $E$ is the set of differing sites,

$$
\|F(w;U,S)-F(w;U',S')\|_m
\le C(\|U-U'\|\|w\|_m+\|P_E w\|_m).
$$

This follows by telescoping and the site growth bound. The right side
is below half the old residual threshold by the squared-tail bound
of F9, choosing the enlargement and tighter typicality tolerance after
the old threshold. Thus every new eligible field with residual less
than half that old threshold qualifies at the old data. The neighborhood
proof of F9 transfers its inverse and compression bounds. A sufficiently
small fixed variation of the scalar multipliers and site-map parameters
is allowed too by bounded parameter derivatives, with linear growth
allowed in the residual itself. The probability is over one observed circuit and mask, with the conclusion simultaneous for all eligible fields of that pair.

**Stability under this enlargement.** First choose the outer constants for the solver and any fixed number
of perturbations in F9. Choose stronger tests at the initial pilot so
the total solver travel lies strictly inside the desired ball.
F6 and F10 give arbitrarily high fixed probability of those initial
tests. Add the F4 gap and location, including a lower bound on the top
eigenvalue, and the following tests on a finite list of vectors.
On every site subset of size at most $\xi_0 m$ the normalized squared
mass must be small for all pilot iterates, and for $\sqrt m v$ and
$\sqrt m H W^{1/2}v$ at initialization. Each prescribed small mass
is available with high probability by first truncating the second
moment in F5 then taking $\xi_0$ small. For the two spectral vectors
use $H W^{1/2}v$ proportional to $R_L w(f,0)$ with proportionality
bounded by $C/\sqrt m$ by normalization, and
$v=W^{1/2}H W^{1/2}v/\lambda_{\rm top}$ with the positive eigenvalue
bounded below. The choices of required mass and then fraction can be
made after fixing the finite depth.

Use this compact good event in the neighborhood principle. Impose F4
again on the new data. If primes indicate new objects, the difference
of the two spectral matrices applied to the old top vector is bounded by

$$
2\|U'-U\|+\|(W'^{1/2}-W^{1/2})v\|
+\|(W'^{1/2}-W^{1/2})H W^{1/2}v\|.
$$

This follows by telescoping and the operator bounds. Both weight errors
are controlled by the two mass tests. The old top eigenvalue is separated
from the new complementary eigenvalues by a fixed margin if both F4
location tolerances are small enough. Expanding in the new eigenbasis
bounds the norm outside the new top line by this residual divided by
that margin. Align the sign. The lower bound on the initialization
norm, the mass test on its image and bounded $R_L^{-1}$ give arbitrarily
small normalized starting error. At each subsequent fixed step the
new error is at most a fixed constant times the previous error, circuit
change and old field mass in norm on flipped sites. This follows by
splitting the weight change at the old field and then applying the
Lipschitz bound at the new bits. Choose the required masses and
neighborhood small enough for this finite recursion. The full residual
has the same continuity bound, and the empirical tests persist by
Cauchy–Schwarz, Hamming fraction and target sign symmetry.
F9 transfers the geometric bounds. The local solve succeeds with
the claimed probabilities. If comparison of roots is desired, use the
old root as an approximate root at the new data. Its small-set mass is
controlled by typicality or by the old displacement from the pilot.
F11 makes the displacement small and local uniqueness identifies this
zero with the one reached from the new pilot.

The same proof with just the F4 and mass tests upgrades the fixed-error
empirical assertions of F5 for each fixed $f,j$ to these two probability
rates. For F6 choose the fraction and depth for a smaller tolerance first.
A finite number of pilots, common-sign comparisons with slack and fixed
continuous tests stable under the same enlargement are allowed. In
particular this gives fixed-tolerance consistency, and a diagonal choice
of pilots with errors tending to zero if no rate in $m$ is prescribed.
For example take tolerances $1/l$, $l=1,2,\ldots$, with fixed
fraction and depth chosen separately for each, and increase the size
switches so both failure bounds for the selected tolerance are at most
$m^{-3}$. This gives a deterministic sequence of designs with vanishing
normalized residual and typicality error in probability. For any
coupling of the Haar circuits across sizes, almost every circuit sequence
eventually has the asserted conditional success by summability. The diagonal choice illustrates convergence. For the complexity bound the algorithm uses one fixed design at the chosen margins. Any field meeting the local tests suffices.

**Precision and caps.** Use the actual $k/m$ and squeezing consistently in the field equation.
At large $m$ these perturbations preserve all fixed margins. For the
scalar roots isolate strict brackets near the chosen positive solutions,
bounded away from the endpoints. The equations are (E5),
(H2) and F1 including its linear variant. All crossings
used here are transverse, as are the input root and the monotone scalar
solve. The series (E6) and its local derivatives have geometric
tails times polynomials on compact interior intervals. For a target
of $P$ bits an $O(P+1)$ number of terms with a fixed large multiplier
suffices there. Logarithms and exponentials can be bounded by rescaling
to bounded arguments and summing the power series with a geometric or
factorial tail, and square roots by rational bisection. For example use
$\log x=2\sum_{j\ge0}[(x-1)/(x+1)]^{2j+1}/(2j+1)$ after power-of-two
rescaling to $[1,2]$, also computing $\log 2$ this way. Taylor's formula
on arguments of size polynomial in $m$ uses polynomially many terms
and guard bits by the factorial bound. Use two trisection probes and
retain a shorter bracket as soon as one sign is certified. With a strict
local derivative bound one probe is separated by a constant times the
width in function value. The nested scalar solves have fixed depth and
bounded local sensitivity. Thus polynomial-bit targets cost polynomial
bit time. A finite initial bracket search can be hardwired on the
chosen neighborhoods or by increasing precision until strict signs and
derivative bounds are certified.

For initialization power $I+W^{1/2}H W^{1/2}$ to $m^2$ on every real
basis vector, selecting a column of nearly largest norm and normalizing.
This real symmetric matrix is positive semidefinite with top value
$\Lambda$ bounded away from one on the good event. Every complementary
value is at most $r_1\Lambda$ for fixed $r_1<1$. Some column has top
component at least $\Lambda^{m^2}/\sqrt{2m}$ in magnitude, and each has
complementary norm at most $(r_1\Lambda)^{m^2}$. Even a column within a
factor of two of maximal length gives vanishing directional error.
Norm growth at most $2^{m^2}$ and telescoping allow
$O(m^2+\log(m+1))$ guard bits to preserve this comparison. If the pilot
itself is tested to a higher precision one may increase the power to a
fixed multiple of $m^2+P$ and the guard proportionally. The initialization
sign is immaterial.

Use $N=O(m(D'+m))$ damped steps for a final ideal error
$\le2^{-D'-m}$, with a sufficiently large constant by F11. The
finite-depth initialization only needs small fixed error, since a
nearby initial vector at the exact data satisfies the solver bounds with
slack and reaches the same local root up to sign. For the step arithmetic
use neighborhoods with inverse bound doubled and norm $\le C\sqrt m$.
The inverse identity and bounded site derivatives give a polynomial
Lipschitz bound $m^{C'}$ per step including data and coefficient
perturbations, with a possible fixed multiplier. Round to dyadics after
linear solves. Rational elimination on dyadic matrices has polynomial
bit cost by clearing denominators and using minors for the successive
Schur entries, whose bit sizes are bounded by the determinant expansion.
Use $D'+O(m+(N+1)\log(m+1))$ bits with sufficiently large constants,
in addition to the initialization guards, for internal readings and local
arithmetic. Indeed the accumulated error is bounded by summing the
geometric propagation of the per-step errors with factor $m^{C'}$,
so it can be kept below $2^{-D'-m}$ throughout. The ideal paths stay
strictly inside the bounds, justifying the perturbation induction.
Set fixed polynomial work and magnitude caps with fallback on singular
or inconclusive operations. They can be chosen to cover the good paths,
yielding a worst-case bit bound. Constants for pilot choice, margins and
the onset need only exist. This is an internal precision assertion. Using
short external input readings requires the separate circuit and squeezing
couplings.  □

<a id="sec7"></a>

## 7. The fields, the two occupation windows and the reference scale

<a id="step15"></a>

### 15 · W1 · Finite recentering and site moments

Uses entries [05](#step05), [06](#step06)  ·  [Back to the list](#sec3)

**Coherent notation.** In the following entries $|z))=\exp(za^\dagger)|0\rangle$ is unnormalized and $|z\rangle=e^{-|z|^2/2}|z))$. In these coordinates $\int e^{-|z|^2}\bar z^i z^j\mathrm{d}^2z/\pi=\mathbf{1}_{i=j}i!$ by polar integration, so coefficientwise coherent integration is the identity. Write $D_b=\exp(b a^\dagger-\bar b a)$ for displacement when the argument is an amplitude. Its action $D_b|z))=e^{-|b|^2/2-\bar b z}|z+b))$ follows by differentiating in a real parameter multiplying $b$. The dimensions $D_r(B)$ always have a mode argument.

◦ `app_weight.tex:lem:recenter (W1), lem:W1, eq:W1 (I1), eq:nui (I2) / lines 10--64`

Continue at a strictly informative point with the scalars of F8.
Let $A=w/\sqrt d$ be the unscaled field and $0<v<1$ the tilt in the field equation.
For clarity, the conventions connecting the inverse and the packet
calculation are

$$
w=\sqrt d\,A,\qquad \mathcal M=\sqrt d\,M,\qquad
B=\mathcal M-cw=\sqrt d\,(M-cA)
$$

at the central tilt $a_0$. The first two quantities on the left
are the scaled field and response of F9.
Write $\Pi_S$ for the threshold projector of mask $S$,
$|h\rangle$ for the normalized coherent state and
$|h))=\exp(h^T a^\dagger)|0\rangle$ for the unnormalized one.
Put $t_v=1-v$, $u_v=v/t_v$, $\mathsf K=\lambda RR^T$ and
$\mathcal K b=\mathsf K\bar b$. In this section

$$
\begin{gathered}
R_i=t_v e^{-t_v|A_i|^2},\qquad
M_i=\mathbf{1}_{i\in S} A_i/(1-R_i),\\
H_v=(\mathcal K-vI)[t_v I-c(\mathcal K-vI)]^{-1},\qquad
F_v=A-H_v(M-cA).
\end{gathered}
$$

The frame $R$ and scalar $R_i$ are distinct. The denominator has
eigenvalues at least $t_v-c(\lambda-v)=z(1-v)+c(1-\lambda)>0$.
At $v={a_0}$ the eigenvalues of $H_{a_0}$ are exactly $L_s$ in the input
quadratures of F8, and $F_{a_0}$ is the F9 equation divided by $\sqrt d$.
At other $v$ use $L_s(v)=(\lambda_s-v)/(t_v-c(\lambda_s-v))$.
Keep $c$ fixed along this variation. In particular
$1+cL_s(v)=t_v/(t_v-c(\lambda_s-v))>0$.

**Lemma W1 (finite recentering).** Let $b=\mathcal K M-vM-t_v A$, let $P_i$ be $R_i$ on dark,
$1-R_i$ on click, and set

$$
G_0=\operatorname{Re}(M^\dagger\mathcal K M)-v\|M\|^2-2t_v\operatorname{Re}(A^\dagger M)+t_v\|A\|^2 .
$$

Then $b=0$ if and only if $F_v=0$. With normalized coherent states,
unitary displacement $D_h$ by $h$, and thermal state
$\vartheta_{u_v}=\sum_{j\ge0}t_v v^j |j\rangle\langle j|$,

$$
P_U(S)=(1+\nu)^{-k/2}e^{G_0}\prod_i(P_i/t_v)
\lim_{D\to\infty}
\langle\Xi_{\le D}|\bigotimes_i\varpi_i|\Xi_{\le D}\rangle .\tag{I1}
$$

Here $\Xi_{\le D}$ uses total creation degree at most $D$ in
$\exp((a^\dagger)^T\mathsf K a^\dagger/(2v)+b^Ta^\dagger/\sqrt v)|0\rangle$.
On dark use vacuum for $\varpi_i$. On click put
$\mu_i=\sqrt v(A_i-M_i)$, $\mu_{0i}=-\sqrt v M_i$ and

$$
\varpi_i=\frac{D_{\mu_i}\vartheta_{u_v}D_{\mu_i}^\dagger
-R_i|\mu_{0i}\rangle\langle\mu_{0i}|}{1-R_i}.\tag{I2}
$$

These are positive trace-one operators with zero mean annihilation.

◦ `sm_weight.tex:sm:J49 (S9.1) / lines 8--47`

#### S9.1  Finite recentering in W1

*Proof.*  Multiplication by the denominator of $H_v$ gives $-b$.
Use coherent resolution of identity by integration with $\mathrm{d}^2\zeta/\pi$
(which follows by integrating the monomials), subtracting the atom
at zero on click and keeping only that atom on dark. At
$Z=\sqrt v(\zeta-M)$ direct expansion gives

$$
\begin{aligned}
-\|\zeta\|^2+\operatorname{Re}(\zeta^\dagger\mathsf K\bar\zeta)
&=-t_v\|\zeta-A\|^2+G_0-\|Z\|^2\\
&\quad+\operatorname{Re}(Z^\dagger\mathsf K\bar Z)/v+2\operatorname{Re}(Z^\dagger b)/\sqrt v .
\end{aligned}
$$

The last three terms exponentiate to the squared modulus of the
formal coherent overlap. Under the extracted Gaussian the continuous
site measure has mass $1/t_v$ and $Z_i$ has circular variance $u_v$
and mean $\mu_i$. A centered Gaussian mixture of coherent projectors
has weights $u_v^j/(1+u_v)^{j+1}$ by angular integration and the radial
gamma integral, and displacement translates coherent projectors.
The atom has mass $R_i/t_v$ and image $\mu_{0i}$, zero on dark.
Factoring the stated masses gives (I1) at the limit. Indeed,
grouping the overlap by numbers of quadratic and linear factors, every
degree cutoff has absolute value bounded by

$$
\exp[-\|Z\|^2/2+\lambda\|Z\|^2/(2v)+\|Z\|\|b\|/\sqrt v].
$$

After squaring and restoring the Gaussian the leading quadratic at
infinity in $\zeta$ is $-(1-\lambda)\|\zeta\|^2$ on each coordinate
subspace. This justifies dominated convergence on each of the finitely
many signed terms at fixed $m$.

The quadratic form of the inverse displaced thermal on the subtracted
coherent state is
$t_v^{-1}\exp[(v^{-1}-1)|\mu_i-\mu_{0i}|^2]=1/R_i$
by its diagonal spectrum. Cauchy–Schwarz after inserting the positive
square root and its inverse on this vector proves positivity.
Trace and centering follow from $1-R_i$ and $\mu_i-R_i\mu_{0i}=0$.
The cutoff is necessary in general. For one active mode at $A=0$ the
uncut squared norm includes
$\sum_{j\ge0}\binom{2j}j4^{-j}(\lambda/v)^{2j}$, divergent for
$v\le\lambda$ by Stirling.  □

◦ `app_weight.tex:eq:xmu (I3) / lines 74--101`

On a click set $T=t_v|A_i|^2$. Subtract the coherent number and
anomalous moments from the displaced thermal ones, namely
$u_v+|\mu_i|^2,\mu_i^2$ before subtraction. This gives

$$
n_i=\operatorname{tr}(\varpi_i a_i^\dagger a_i)
=u_v\left(\frac1{1-R_i}-\frac{T R_i}{(1-R_i)^2}\right),\qquad
s_i=\operatorname{tr}(\varpi_i a_i^2)=-\frac{v A_i^2R_i}{(1-R_i)^2}.\tag{I3}
$$

Both vanish on dark. Write $[h_i]=m^{-1}\sum_i h_i$, $x=[n_i]$ and
at a root $Y=vM+t_v A=\mathcal K M,\ \mu=M^\dagger Y/m$.
This $Y$ is the unscaled matched output, distinct from the F9 input.
At the target $v={a_0},t_v=t$, $T$ has mean $\ell$ and exponential law.
For the site expectations use $r_1=R/(1-R)$ with the scalar
$R=t e^{-T}$ at the center. As in the proof of F8 put

$$
C_j=\mathbb{E}[T^j R/(1-R)^2]\quad(j=1,2),\qquad
K_i=\mathbb{E}[T^2r_1^i]\quad(1\le i\le3),\qquad C_2=K_1+K_2 .
$$

These integrals use the law of $T$, before sampling the bit.
The limiting values are

$$
x=cu,\qquad \mu=(1+u)\ell+u z=\rho-x .
$$

Indeed the conditional click probability $1-R$ gives
$\mathbb{E} n_i=u(1-\mathbb{E} T r_1)$, $\mathbb{E}|M|^2=(\ell+z)/t$ and
$\mathbb{E}\bar M A=\ell/t$. Use $(1+u)(1+\ell)=1/d$ for the sum identity.
Both limits are strictly positive.

<a id="step16"></a>

### 16 · W7 · Curvature at the full readout

Uses entries [05](#step05), [08](#step08), [11](#step11), [15](#step15)  ·  [Back to the list](#sec3)

◦ `app_weight.tex:lem:W7, eq:smallspin (I4) / lines 103--121`

**Lemma W7 (central inequalities).** For full readout define

$$
F(y)=\tfrac12\mathsf{D}(\alpha,y)+\mathsf{D}(p,y)-\mathsf{D}(1,y),\qquad
f_0(y)=\tfrac12\mathsf{D}(\alpha,y)-\mathsf{D}(1,y)+y\log\lambda .
$$

At the limiting $x$ put

$$
\begin{gathered}
D_0=f_0''(x)=\frac1{x(1+x)}-\frac1{2x(1+x/\alpha)},\\
C_+=x+\mathbb{E}(n_i^2+|s_i|^2),\quad B_p=x(1+x/p),\quad G=1/l_2-d_2 .
\end{gathered}
$$

Then $f_0'(x)=\log {a_0}$, $0<x<x_*<\rho$ with $x_*$ from W6 at $f=1$,
and

$$
D_0^{-1}=C_++u^2G,\qquad B_p\le C_+<2B_p,\qquad
-F''(x)+1/C_+>1/B_p .\tag{I4}
$$

◦ `sm_weight.tex:sm:J129 (S9.2) / lines 48--77`

#### S9.2  The central inequalities W7

*Proof.*  Exponentiating $2 f_0'(x)$ and using (E5) gives
${a_0}^2=x^2/(c+x)^2$. The strict projection comparison in the scalar
updates gives $z>q/(\rho+q)$. Substituting $x=c(\gamma/d-1)$ shows
$p+x-\omega(c+x)=d[z(\rho+q)-q]>0$. Therefore
$e^{2F'(x)}=(1+\alpha/\rho)((p+x)/(c+x))^2> (1+\alpha/\rho)\omega^2=e^{2F'(\rho)}$.
Since $F'=\log t(\cdot)$ in Appendix F at $f=1$ and $x<\rho$, the shape in W6
implies $x<x_*$. Here $t(\cdot)$ denotes the spectral function of Appendix F.

Square (I3) and multiply by the click probability before
integrating. The two square terms in $TR/(1-R)^2$ add, giving

$$
(C_+-x)/u^2=1+\mathbb{E} r_1-2C_1+2(K_2+K_3)=d_2+c^2
$$

by F8. On the input curve $x=cu$ and $\log {a_0}=f_0'(x)$.
Differentiating with respect to $z$ gives
$u'/[u(1+u)]=D_0(-u+cu')$.
Using $\ell=1/[d(1+u)]-1$ and (S28) yields

$$
\frac{\ell'}{1+\ell}=
\frac{u^2D_0}{1-x(1+u)D_0}=\frac{l_2}{1-zc l_2}.
$$

The first denominator cannot vanish by the preceding undivided equation
and $u,D_0>0$. Hence $D_0^{-1}=x(1+u)+u^2(1/l_2-zc)=C_++u^2G$.
F8 gives $G>0$. Cauchy–Schwarz on the clicks gives
$\mathbb{E} n_i^2\ge x^2/p$. Since $\alpha\le1$,
$D_0\ge1/[2x(1+x)]\ge1/(2B_p)$, proving the upper bound. Finally
$F''(x)=D_0-1/B_p$, giving the strict inequality.  □

<a id="step17"></a>

### 17 · F14 · Matched frame, response and grid alignment

Uses entries [04](#step04), [05](#step05), [06](#step06), [07](#step07), [12](#step12), [14](#step14), [15](#step15), [16](#step16)  ·  [Back to the list](#sec3)

◦ `app_weight.tex:sec:weight (I) / lines 130--135`

#### Three matched modes and response

The algebraic equation alone gives
$M^\dagger Y=v\|M\|^2+t_v M^\dagger A\ge0$
at a root, since $M_i$ is a nonnegative multiple of $A_i$. This is
strict unless $M=0$, equivalent at a root to $A=0$.
To normalize the three input lists below we must check separately that each is nonzero. A regular root can fail this test.

◦ `app_weight.tex:int:record (I.1), eq:align (I5), eq:phi-packet (I6), lem:F14, eq:xprime (I7) / lines 162--253`

For the frame and count analysis henceforth restrict to roots with
$|v-{a_0}|$ and the F9 typicality error of $(\sqrt d A,S)$ sufficiently
small and $m$ sufficiently large. All estimates below are on that locus. The real and imaginary active
lists of $U^\dagger M$ are perpendicular by taking the imaginary part
of $M^\dagger\mathcal K M$. Their lengths, and that of the inactive list,
divided by $\sqrt m$ are denoted $b_1,b_2,b_3$. These stay bounded below
by positive constants. Indeed the scaled input of $M$ is
$(I+cL(v))U^\dagger\sqrt d(M-cA)$ at this root. The F9 Vandermonde
calculation applies with $L(v)$ since the scaled root satisfies the
corresponding exact match. Hence as the tolerances vanish the squared
lengths tend to $(1+cL_s)^2 u_s/d>0$ in sector order.

Normalize each list, with the first two taken real, and take their images
$f_1,f_2,f_3$ under $U$. Their complex span is the F9 triple $P_0$,
also denoting its projection. Put $Q_0=I-P_0$. Then

$$
M=\sqrt m(b_1 f_1+i b_2 f_2+b_3 f_3),\quad
Y=\lambda\sqrt m(b_1 f_1-i b_2 f_2),\quad
\mu=\lambda(b_1^2-b_2^2).
$$

Call the real span of $f_1,if_2,f_3$ radial and its multiple by $i$
the phase space within the triple. The two vectors $A,M$ are in the
radial span with nonsingular limiting Gram after scaling, by F9.
Take $e_3$ a radial unit vector perpendicular to them.
Define

$$
Z_1=\frac{\lambda}{\sqrt\mu}(b_1 f_1-i b_2 f_2),\qquad
Z_2=\frac{\lambda}{\sqrt\mu}(i b_2 f_1+b_1 f_2).
$$

Thus $Y=\sqrt{m\mu}\,Z_1$, $M^\dagger Z_2=0$ and the pair matrix on
the three modes is
$Z_1Z_1^T+Z_2Z_2^T=\lambda(f_1 f_1^T+f_2 f_2^T)$ by cancellation of
cross terms. A record fixes the bit mask, field, parameter, input and
output frames. Its remaining identification $V$ in dimension $m-3$ is
Haar in the conditional *reference* estimates. One must separately
transfer such estimates when selecting a field under the true law.

**The three tests.** The base fixes the field and mask near the central tilt. Their F9
typicality gives the lengths and Gram pivots above. The next test is
joint and involves the additional image. A good record to tolerance
$e$, before alignment, has $|v-{a_0}|\le e$ and empirical law of
$(\sqrt d A_i,\mathbf{1}_{i\in S},\sqrt m\,e_{3,i})$ within $e$ of the F9
target times an independent standard circular normal, in bounded
Lipschitz distance and second moments. Finally, given these
images the reference completion is tested by F9, including the
forcing direction in the response calculation below. Thus we
test the base, the additional image and the completion separately.

Call a good record *aligned* if in addition

$$
|\log v-f_0'(x)|\le C/m ,\tag{I5}
$$

where $C>0$ is fixed and $f_0$ uses actual $k/m$ and squeezing.
The $x$ here is the empirical $[n_i]$. As the record errors tend to zero
the scaled frame columns have uniformly integrable squared moduli, since
they are bounded linear combinations of $A,M,\sqrt m\,e_3$ by the Gram
bounds. To see that $\max_{i,j}|f_{j,i}|=o(1)$ along such sequences,
truncate the scaled columns at fixed large norm. The contribution of a
bounded entry after squaring and rescaling is $O(1/m)$, while any one
remaining squared entry is bounded by the full normalized tail. For fixed small
errors this yields a small fixed bound, which is the constant-error
regime used here.

The following function will play two roles. Its tilt derivative
measures the change in the residual count, and its value is the
log normalization of a product of site maps.

$$
\Phi(v,\zeta,h)=\frac{v\|h\|^2}m+
\frac1m\sum_{i\in S}\log\!\left(\frac{e^{t_v|\widetilde A_i|^2}}{t_v}-1\right),
\qquad\widetilde A=(\zeta-vh)/t_v .\tag{I6}
$$

**Lemma F14 (alignment along the fitted branch).** At the central tilt, with the joint third-image law just specified
and before imposing (I5), the derivative of the residual
density $x$ from the matched-subspace calculation along $v=a_0e^\sigma$
is

$$
x'=C_++u^2\frac{r_0G}{G+2r_0},\qquad
r_0=C_2K_2/K_1,\qquad 1-D_0 x'>0.\tag{I7}
$$

For every sufficiently small fixed record tolerance a prescribed
polynomial grid near ${a_0}$ gives a good root meeting (I5)
with the failure bounds of F12. The statement concerns exact roots
located to polynomially many bits, with slack in the tests. In the
estimates one can demand fixed margins for the derivative of the
alignment mismatch throughout a short fixed interval of the local
solution branch.

◦ `sm_weight.tex:sm:J273 (S9.3), eq:E12 (S36) / lines 78--359`

**Gram identities for the radial form below.** The first two columns there use only entry 15. At the target, $[A,A]$ and $[A,M]$ tend to $g=\ell/t=q/d$ by conditional expectation on $A$, and $[M,M]\to g+z/t$. Thus the limiting $A$ and $M-A$ are orthogonal in the normalized Gram matrix and have squared norms $g$ and $g_2=z/t$. From $Y=A+a_0(M-A)$ one gets $[Y,Y]\to g+a_0^2g_2$. The identity $Y=\mathcal K M$ gives $[M,Y]\to\mu_*$. On the real radial axes the sum and difference of the two active squared components of $M$ are $[Y,Y]/\lambda^2$ and $[M,Y]/\lambda$, respectively. This also derives the input to the orthogonalization without invoking the later divergence calculation. The other $C_2$ in (I7) denotes $K_1+K_2$ from entry 15.

#### S9.3  Matched and full response in F14

*Proof.*  First compute in the matched space $P_0$, holding it fixed during
this calculation and projecting the response there. Evaluate the count
on all sites. Then transfer the scalar derivative to the full branch.

First work at a variable tilt $v$ on a regular branch. Put
$D=M'_v-cI$, where the prime on $M$ means the real amplitude derivative,
and $N=M-A$. With a dot denoting $\partial/\partial\log v$ at fixed
amplitude, let $B_*=\dot M-u_v M'_v N$ and $W'=A'+u_v N$ where
$A'$ is the derivative along the solution. Differentiation gives

$$
(\mathcal K-vI)(M'_v A'+\dot M)=t_v A'+vN .
$$

Substitute $W'$ and multiply by the inverse tilt denominator. The full
response and count derivative are

$$
(I-H_vD)W'=H_v B_*,\qquad
x'=V_0+\frac{2t_v}{m}\operatorname{Re}(B_*^\dagger W').\tag{S36}
$$

For the matched calculation project the right side and compress in the
first equation. Here $V_0$ denotes the count derivative for variation
$A'=-u_v N$. On dark $B_*=0$, and on click

$$
B_*=-u_v\frac R{(1-R)^2}\left(2-T\frac{1+R}{1-R}\right)A .
$$

Indeed $\dot R=u_v(T-1)R$, $N=r_1 A$ and the radial derivative of $M$
is $1/(1-R)-2TR/(1-R)^2$. Differentiating $n_i$ in $T$, with
$\partial_T R=-R$, gives the same scalar multiplying $A$, hence the
real gradient is $2t_v B_{*,i}$ and the count identity follows.
Here $R=t_v e^{-T}$, $T=t_v|A_i|^2$ and $r_1=R/(1-R)$.
The derivative refers to the residual density. The matched density
is $\mu$. Evaluate at the central tilt in the reduced calculation below.

**The reduced calculation.** Use $\Phi$ and $\widetilde A$ from (I6).
At fixed $\zeta,h$ the derivative in $\log v$ equals
$[n_i(v,\widetilde A)]+v\|M_v(\widetilde A)-h\|_m^2$.
Indeed $\partial_{\log v}\widetilde A=u_v(\widetilde A-h)$, so the
click log contributes
$(u_v+v|\widetilde A_i|^2-2v\operatorname{Re}\overline{\widetilde A_i}h_i)/(1-R_i)$
which agrees after (I3) and completing the square.
At ${a_0},Y,M$ the displacement square and its first derivative vanish and
$\widetilde A'=-uN$. Thus $V_0$ is the second derivative there.

For $F_1(\sigma,b)=-b\mu+\Phi(a_0e^\sigma,\sqrt b Y,\sqrt b M)$,
the limiting Hessian entries at $(0,1)$ are

$$
\begin{aligned}
(F_1)_{bb}&=-K_1,\qquad (F_1)_{\sigma b}=-u(2z-K_1-2K_2),\\
(F_1)_{\sigma\sigma}&=V_0=x+u^2(1+5C_1-4z-z/\ell-K_1-4K_2-4K_3).
\end{aligned}
$$

For details, on clicks the argument of $s\mapsto\log(e^s-1)$ is
$bL-\log(1-v)$ with $L=(1-tR-v)^2|M_i|^2/(1-v)$ and $R$ held at
its central value. At zero, $L=T$, $L'=-uT(1+2r_1)$,
$L''=L'+2u^2Tr_1^2$. The first two derivatives of the log map
are $1/(1-R),-R/(1-R)^2$ there. Multiplying by $1-R$ to integrate
over clicks gives, in the displayed order, the three expressions

$$
-\mathbb{E} r_1 T^2,\quad
u(\ell+z)+\mathbb{E}[L'-r_1 T(L'+u)],\quad
u(\ell+z)+\mathbb{E}[L''+u+u^2-r_1(L'+u)^2].
$$

Use $\mathbb{E} r_1=C_1+z/\ell$, $\mathbb{E} Tr_1=z$ and
$\mathbb{E} Tr_1^2=C_1-z$ to get the claimed entries.

In the limiting triple the third column and row of the centered
derivative compression vanish, and the third and phase projections
of the forcing vanish. For the third coordinate this follows from
independent circularity, zero normalized trace of $D$ and the joint
empirical law. For the phase coordinates of $A,N$ use real site ratios.
Consequently only the two radial coordinates of $W'$ enter the pairing,
even though $H_{a_0}$ can also produce a third component. The effective
equation there is $(H_r^{-1}-D_r)W'_{\rm rad}=B_{*,{\rm rad}}$ in
the two orthonormal coordinates of F9. Indeed one can first project
the equation in (S36) to them, since the derivative is zero
on the remaining third mode and the phase block is nonsingular.
From F9,

$$
H_r^{-1}=\begin{pmatrix} z&g_0\\g_0&(g_0^2-1/l_2)/z\end{pmatrix}.
$$

In the basis $A,N$ the normalized squared lengths are $\ell/t,z/t$
and the limiting cross product is zero. Thus the bilinear form matrix
of $H_r^{-1}-D_r$ and pairings with $B_*$, multiplied by $t/m$, are

$$
\begin{pmatrix}2K_1&2K_2\\2K_2&2K_3+a_{\rm aux}-1/l_2\end{pmatrix},
\qquad
\binom{V_1}{V_N}=-u\binom{2z-K_1-2K_2}{2(C_1-z)-K_2-2K_3}.
$$

The matrix follows by multiplying both sides of $H_r^{-1}-D_r$
by $\operatorname{diag}(\sqrt\ell,\sqrt z)$, and the vector by multiplying
the site $B_*$ by $t\bar A$ and $t\bar N$ and integrating.
To check the elimination substitute

$$
C_2=K_1+K_2,\quad C_1=K_2+K_3+C_2/(2q),\quad
2z=K_1/\ell+C_2,\quad 1/q=1+1/\ell.
$$

The Schur complement is
$2K_3+a_{\rm aux}-1/l_2-2K_2^2/K_1=-G-2r_0$
using $a_{\rm aux}=d_2-2(K_2+K_3)$. The eliminated forcing is
$V_N-V_1K_2/K_1=-u r_0$. Moreover

$$
\begin{aligned}
(V_0+V_1^2/K_1-C_+)/u^2
&=-4z-2z/\ell-K_1+3C_2/q+(2z-K_1-2K_2)^2/K_1\\
&=K_2+K_2^2/K_1=r_0 .
\end{aligned}
$$

The correction in (S36) is
$V_1^2/K_1-2u^2 r_0^2/(G+2r_0)$. This gives (I7),
with strictness since $D_0^{-1}=C_++u^2G$, $G>0$ and $r_0>0$.

**Transfer to the full response.** Here the full map cannot be replaced by its compression solely by
invertibility. We spell out the required tests at a near match.
Use the frames of F9 for $Y_{\rm in}=U^\dagger B$, $w'=ULY_{\rm in}$,
where $B$ is in scaled variables at ${a_0}$. At an approximate match, take
$\mathcal P$ to be the complex triple obtained from the two real active
lists and inactive vector of $Y_{\rm in}$ as in F9. Orthogonalize the
second active list against the first in their real coordinates.
The prescribed images of $LY_{\rm in},Y_{\rm in}$ span a complex plane
inside $\mathcal P$. Use the unit line in $\mathcal P$ perpendicular to
that plane for the additional image, testing all its phases. At a root
these spaces are exactly the triple and plane above by $1+cL_s>0$.
At nearby $v$ use $L(v)$ and $\sqrt d(M_v-cA)$ in these definitions.
The two plane vectors in the image need only be $w',B$ before imposing
a root. For the response statistic at nonroots use the two expressions
in (S36) as definitions, including $V_0$ computed from the
site variation $-u_v(M_v-A)$; (S36) is already written at the variable tilt $v$. At an exact root these are the derivatives along the branch.

First fix the accuracy for the additional image. Conditional on the two
constraints its empirical test holds except with probability $e^{-c m}$
for all sufficiently typical bases. Indeed project an independent vector
of standard circular entries off the two fixed vectors and normalize.
The projected-away squared length has a sum of two exponential laws.
The full squared length is a sum of $m$ such laws. Thus after multiplying
the normalized column by $\sqrt m$, its normalized distance to the
independent vector is small at any fixed tolerance with exponential
tails by the exponential transforms. For bounded Lipschitz tests of
the independent column and prescribed site data, independent summands
in $[-1,1]$ have fixed-error deviations $\le2e^{-m s^2/2}$ at error
$s$, by the exponential moment bound for bounded centered variables.
Their expectation is the base average of the test integrated over one
Gaussian coordinate, still bounded Lipschitz. A finite sup-norm net
on a fixed large compact box suffices, by discretizing the box and
test values using the Lipschitz bound. The omitted fractions are bounded
by the second moments divided by the squared box radius. The column's
second moment after scaling is one exactly. A fixed fine phase net
works by circularity and the uniform second moment. This proves the
empirical assertion. In particular all the quadratic-growth tests for
the reduced calculation are available with any fixed errors after
tightening tolerances.

Next apply F9, adding $Q_0 B_*$ and $iQ_0B_*$ to the test directions, with
$P_0=P_{\mathcal P}$ and $Q_0=I-P_0$. The matched block is uniformly
invertible by (S29), including the third mode with the
centered columns small. All finite-block quantities at near matches are
as close to their limiting ones as required by the Gram estimates, since
the normalized columns are close to their displayed formulas in F9
and $D$ is bounded. For the actual linear solve the block equations are

$$
\begin{aligned}
S_* P_0 W'&=H_1(P_0 B_*+P_0 D Q_0 R_* Q_0 B_*),\\
Q_0 W'&=R_* Q_0(B_*+D P_0 W') .
\end{aligned}
$$

The perturbation of the matched matrix and the normalized error in its
right side versus the matched solve are $O(e)$ at complementary
compression accuracy $e$. Hence the normalized difference of the
matched solutions is $O(e)$, and $\|W'\|_m\le C$. The second equation
gives

$$
\frac{|B_*^\dagger Q_0 W'|_{\mathbb{R}}}m\le C e,\qquad
\sup_{|E|\le\delta m}\|P_E Q_0 W'\|_m\le C e ,
$$

where $|\cdot|_{\mathbb{R}}$ means absolute real part. For the second inequality
test against real unit vectors supported on $E$, using that their $Q_0$
projections and the two terms after $R_*$ are all in the tested space.
The first uses the direction $Q_0B_*$ itself. The $P_0$ component has
arbitrarily small normalized mass on all sufficiently small sets by
the bounded coefficients in the empirical frame. Consequently the full
scalar derivative has the required fixed-error comparison to
(I7) with exponentially small failure under the
conditional reference law. The transfer therefore includes both the
test on $Q_0 B_*$ and the small-set tests for the full response. The response
*vector* need not be close in full norm to the reduced one.

**Radial coordinates for the transfer test.** Use the reduced derivative calculation of F14
as an input. At the target, solving with $W'$ confined and the
equation projected to the matched triple gives a scalar $x'_*$ with
$s_*=1-f_0''(x_\circ)x'_* >0$.
We make explicit which three-dimensional calculation this means, in the scalar notation of Appendix M, Sec. M.1: $t=d/\gamma$, $a_0=1-t$, $u=a_0/t$, $\ell=q/\gamma$, the limiting fitted residual density $x_\circ=cu$ with $f_0'(x_\circ)=\log a_0$, the limiting matched density $\mu_*=\rho-x_\circ$, and $L_v(s)=(s-v)/(t_v-c(s-v))$ for $s=\lambda,-\lambda,0$.
Put $g_2=z/t$, $g=q/d$, $y_2=g+a_0^2g_2$.
In the radial axes consisting of the active real direction,
$i$ times the active imaginary direction and the inactive direction,
the normalized input coordinates of $M$ and $Y$ are respectively
$b=(b_1,b_2,b_3)^T$ and $\lambda(b_1,-b_2,0)^T$, with

$$
b_1^2=\tfrac12(y_2/\lambda^2+\mu_*/\lambda),\quad
b_2^2=\tfrac12(y_2/\lambda^2-\mu_*/\lambda),\quad
b_3^2=g+g_2-y_2/\lambda^2,\qquad b_j>0 .
$$

Indeed $[Y,Y]\to y_2$ and $[M,Y]\to\mu_*$. Put
$b_A=(\lambda(b_1,-b_2,0)^T-a_0b)/t$ and take the orthogonal matrix
$E$ with first columns $b_A/\sqrt g,(b-b_A)/\sqrt{g_2}$,
choosing either sign for the third column. The Gram identities
of Sec. S13.2 justify this orthogonalization. The radial matrix of $H$
is $\widetilde H=E^T\operatorname{diag}(L_{a_0}(\lambda),L_{a_0}(-\lambda),L_{a_0}(0))E$.
For a target site put $T=t|A_i|^2$, $R=t e^{-T}$, $D'=1-R$ and

$$
d_A=|A_i|(1/\sqrt g,R/(D'\sqrt{g_2}))^T,\quad
m_r=1/D'-2TR/(D')^2,\quad
b_r=-u R(2-T(1+R)/D')/(D')^2 .
$$

Use expectation over the Gaussian amplitude alone in

$$
\widetilde D=\operatorname{diag}\big(\mathbb{E}[D'm_r d_A d_A^T]-c I_2,0\big),\qquad
\widetilde B=\begin{pmatrix}\mathbb{E}[D'b_r |A_i| d_A]\\0\end{pmatrix}.
$$

On a click the first two columns have the site phase of $A_i$
and real coefficients $d_A$ for the scaled columns.
The derivative on the radial axis is $m_r$ and on dark sites
the response derivative vanishes. This gives the indicated
averages, with the click probability $D'$ included.
The extra circular column gives zero mixed entries, and its
centered diagonal is zero by F8. The phase axes decouple by the
same radial and circular symmetry, with zero source there.
Thus the reduced sign input is precisely positivity of
$1-f_0''(x_\circ)x'_*$ for

$$
x'_*=\lim V_0+
2t\,\widetilde B^T(I-\widetilde H\widetilde D)^{-1}
\widetilde H\widetilde B ,
$$

where $\lim V_0$ is the target expectation of the site derivative
defined by the site variation in (S36). The strict sign comes from the limiting site law.
For a finite root we need control of the derivative in addition to
feasibility.

**Continuity with slack.** We record why these extra conclusions, including the small masses of
$W'$, can be transferred from F9's completion law. For small changes
of circuit in operator norm, scalar, field in normalized norm and bits in
Hamming fraction, the scaled lists $B,Y_{\rm in},w'$ vary by small
normalized norm. Use the bounded derivatives, linear growth and old
field mass on the flipped set. Gram–Schmidt in the fixed number of
coordinates is continuous in this metric when the normalized pivots
are bounded below. Thus the projections on the matched triple and
fixed plane vary by small operator norm. A unit vector in the remaining
line can be chosen close by projection and normalization, and the
empirical test is phase invariant with slack. The same argument works
for the root frame using the separate input lists. Mass bounds on old
columns follow from the empirical tests.

For the full response, $B_*$ and the site variation in $V_0$ vary by
small normalized vector norm and small scalar error, respectively,
using the formulas involving $R,T$ and the uniform denominator bound.
The change in $D$ splits into a small-norm part and a bounded map on
a small site set by F9. Its application to the original $W'$ is therefore
small in normalized norm, using the just established simultaneous
small-mass test. Subtract the two linear equations in (S36)
and apply the perturbed inverse bound to see that $W'$ varies by a small
normalized norm. This also preserves its mass tests with slack and
controls the scalar response. Here one chooses the desired response
error first, the allowed mass error small relative to it, the tested
site fraction next and the field, bit and parameter change last.
For finitely many enlargements use successively stronger starting
thresholds. In transferring these consequences one need not transfer
the entire family of complementary tests used to prove them.

Apply the failure version of (S30) at ${a_0}$ with these extra
conclusions. Their joint conditional failure bound uses the minimum of
the fixed exponents for the third image and the augmented F9 test,
decreased to absorb prefactors. These exponents are fixed before choosing
the small volume errors and residual radius. A center failing relaxed
tests forces every point of the small ellipsoid to fail the strict
tests by the continuity just proved. Thus F10 applies verbatim to give
the simultaneous conclusions for near matches of the observed data
with probability $1-o(1)$. Use a pilot meeting the tighter inner
tolerances with arbitrarily high fixed probability by F6. F11 gives a
root still in the margins, and the neighborhood argument of F12 applies
using the stated continuity and extra mass tests. All subsequent uses
are deterministic on this one enlarged success event.
This supplies the response and stability estimates for the
interval and grid argument in Appendix I. □

◦ `app_weight.tex:sec:weight (I) / lines 262--305`

**The interval and grid.** At the limiting center choose $0<\eta<1-D_0 x'$ by (I7).
With the fixed errors just described sufficiently small, the derivative
of
$\Delta(\sigma)=\log(a_0e^\sigma)-f_0'(x(\sigma))$
on any root branch staying in a sufficiently small neighborhood is
between $\eta$ and a fixed finite constant. This follows from
$\Delta'=1-f_0''(x)\,\mathrm{d} x/\mathrm{d}\sigma$, since $x$ stays near its
positive target and $f_0$ has smooth derivatives there. The same tests
give $\|A'\|_m\le C$ by $A'=W'-u_v(M_v-A)$. The implicit function
theorem starts the branch at the center root with nonsingular Jacobian.
Choose a fixed $h>0$ so that $Ch$ leaves the field strictly inside
the neighborhood and $a_0e^{[-h,h]}$ stays in the allowed scalar
neighborhood. Any endpoint of a maximal branch inside this interval
has a limit by the derivative bound, still with invertible Jacobian,
so the branch covers $[-h,h]$. Shrink $h$ first if needed so that
the initial pilot has sufficiently small residual at every parameter
there, by the uniform scalar derivative bounds and normalization.
The same local solve at each parameter reaches this branch by uniqueness
in the common ball, choosing the initial center residual small enough
to keep the solver displacement in that ball.

Then tighten the center accuracy to have $|\Delta(0)|<\eta h/4$,
using W7, continuity at the limiting empirical values and the solver
displacement. The inner pilot accuracies and perturbation radii in the
preceding probability argument can be chosen this small without changing
the outer tests or $h$. Thus the signs straddle zero even at $\pm h/2$.
Use predetermined rational grid endpoints in the outer portions of
the interval in $v$, with their logarithmic coordinates strictly between
$-h,-h/2$ and $h/2,h$, respectively. The endpoint signs and these
choices persist for converging finite parameters. A mesh at most $m^{-2}$
in $v$ yields $O(m^{-2})$ absolute mismatch at some grid point by
the bounded derivative and the positive lower bound on $v$.
This has slack for (I5) with any fixed $C>0$ at large $m$.
F12 computes with enough guard bits to retain all fixed margins and
this $1/m$ margin. For empirical tests at fixed tolerance use a finite
net of piecewise linear tests with rational breakpoints on a large box
together with separate second moment tests. Tail probabilities are bounded
as above. Their target values are integrals against Gaussian densities
and the explicit bit probabilities, computable to fixed slack by truncation
and compact quadrature. No test of all sparse subspaces is required.
These estimates concern existence and computation on the good event.
An acceptance rule for arbitrary inputs and errors for weights selected
by it require separate transfer estimates.  □

<a id="step18"></a>

### 18 · W2 · Coherent packets and joint saddle estimate

Uses entries [01](#step01), [05](#step05), [06](#step06), [15](#step15), [16](#step16), [17](#step17)  ·  [Back to the list](#sec3)

Use positive pivots on the input and output frames as in 17. The quadratic on the two matched active input directions has the same squeezing as the original active subspace, since the two normalized real lists are orthogonal. On their real orthogonal complement in the active space it leaves $k-2$ equal squeezed modes. The remaining inactive directions stay in vacuum. This gives the product and the sector coefficient in (I8) by the calculation of entry 01.

◦ `app_weight.tex:eq:split2 (I8), eq:psil (I9), eq:packet (I10), eq:Wstar (I11), eq:firstmoment (I12), lem:W2, eq:localgauss (I13) / lines 386--453`

#### The windowed amplitude

Use $v$ for the actual aligned tilt and $t=1-v$.
Write $\widehat v$ for a separate trial tilt, with
$t_{\widehat v}=1-\widehat v$. Put $Q=Q_0\mathbb{C}^m$ and $I_Q$ for Fock embedding with vacuum on $P_0$. For even $r$ let $\chi_r$ be the normalized squeezed sector on the remaining $k-2$ active inputs in dimension $m-3$ and $g_r=\lambda^r((k-2)/2)_{r/2}/(r/2)!$. Direct factorization of (1) gives

$$
P_U(S)=(1+\nu)^{-k/2}\sum_{n\ {\rm even}}\left\|
\sum_{r+L=n}\sqrt{g_r}\Pi_S\big(\psi_L\otimes\Gamma(V)\chi_r\big)\right\|^2 .\tag{I8}
$$

All counts $r,L$ are even. For $L>0$,

$$
\psi_L=c_Le^{-L/2}\int e^{-iL\varphi}|\zeta))\frac{\mathrm{d}\theta\mathrm{d}\varphi}{(2\pi)^2},
\quad \zeta=e^{i\varphi}\sqrt L(Z_1\cos\theta+Z_2\sin\theta),\quad
c_L=e^{L/2}2^{L/2}(L/2)!\,L^{-L/2}.\tag{I9}
$$

This is phase extraction followed by the two-dimensional real Gaussian moment formula, its radial $L$th moment being $2^{L/2}(L/2)!$. Both integrals are over one period. At zero take vacuum. The change of generating columns need only hold as a polynomial identity in each sector.

For $h\in P_0$ use (I6) at the trial $\widehat v$ and define the product $\mathcal W$ of the following operators divided individually by their Hilbert–Schmidt norms.

$$
S_i|z))=e^{-\sqrt {\widehat v}\,\bar h_i z}\Pi_{S_i}|\zeta_i+\sqrt {\widehat v} z)).
$$

The squared norms are $e^{{\widehat v}|h_i|^2}$ on dark, and $e^{{\widehat v}|h_i|^2}(t_{\widehat v}^{-1}\exp(t_{\widehat v}|\widetilde A_i|^2)-1)$ on clicks. In fact the kernel of $S_i^\dagger S_i$ on coherent inputs $z',z$ on a click is

$$
e^{|\zeta_i|^2+\sqrt {\widehat v}[(\bar\zeta_i-\bar h_i)z+(\zeta_i-h_i)\bar z']+{\widehat v}\bar z'z}
-e^{-\sqrt {\widehat v}(\bar h_i z+h_i\bar z')}.
$$

On dark use the second exponential alone. Integrating on the coherent diagonal gives the traces, or completing the square gives after normalization exactly (I2) at $\widetilde A$ displaced further by $\sqrt {\widehat v}(M_{\widehat v}(\widetilde A)-h)$, with the corresponding displacement of vacuum on dark. In particular at $v,Y,M$ one gets the centered product. The scalar linear factors cancel on $Q$, hence extracting degree $r$ there gives

$$
\Pi_S\big(|\zeta))\otimes\chi\big)= e^{m\Phi/2}{\widehat v}^{-r/2}\mathcal W I_Q\chi
\qquad(\chi\in\operatorname{Sym}^r Q).\tag{I10}
$$

In this expression the mask projection acts on the tensor product under the orthogonal-mode identification.

In particular $W_*$ uses the fitted $v$, whereas the unstarred
exponent is evaluated at the trial $\widehat v$. The central
$a_0$ fixes the limiting neighborhood. All three differ in role
from the physical filling $\alpha_m$ and accuracy exponent $a_{\rm acc}$.
Define for $y=r/m,l=L/m$

$$
E=f_0(y)-y\log {\widehat v}-l+\Phi,\quad E_*=f_0(x)-x\log v-\mu+\Phi(v,Y,M),
\qquad W_*=(1+\nu)^{-k/2}e^{mE_*}.\tag{I11}
$$

Use actual $k/m$ in $f_0$. For the vector integrand of a split including all factors and the square root of the physical prefactor,

$$
\mathbb{E}_V\|\mathsf u_{r,L,\theta,\varphi}\|^2\le m^C W_* e^{m(E-E_*)}.\tag{I12}
$$

Indeed $g_r/D_r(m-3)=m^{O(1)}e^{mf_0(y)}$ by Stirling uniformly for bounded densities (both upper and lower polynomial factors). The averaged input projector is flat, and $\|\mathcal W\|_{\rm HS}=1$. The bound holds for every trial ${\widehat v},h$.

**Lemma W2 (curvature and two windows).** Take the inward integer endpoints of $|n-k\nu|\le\sqrt m\log m$,
allowing either endpoint to change by at most one before restriction
to even counts. Restrict (I8) to any such band and insert two smooth windows before $\Pi_S$, each between zero and one. The first is one for $|L/m-\mu|\le \epsilon_L/2$ and zero above $\epsilon_L$, the second one for occupation of $e_3$ below $\epsilon_3m/2$ and zero above $\epsilon_3m$. Call this probability expression ${P_{\mathrm{w}}}$. Use ${P_{\mathrm{pin}}}$ for the expression with the total restriction replaced by the single total obtained by adding the nearest even counts to $mx,m\mu$, rounding ties down.
For $s\ge0$ use $2\lceil(s-1)/2\rceil$, giving $0,2,4$ at $1,3,5$. The pinned total may lie outside the total window. For sufficiently small fixed $\epsilon_3$ and then $\epsilon_L$ and record tolerance, both expressions admit the following estimates.

Shift $\theta$ by $i\kappa D_0(y-x)$ for a fixed real $\kappa$. Discard angles outside a fixed small neighborhood of $0\bmod\pi$ and remove the second window inside. The squared norm cost of these amplitude changes, summed over totals and averaged over $V$, is at most $W_*e^{-c_0m}$. At retained angles there are trials giving

$$
E-E_*\le-c_0[(y-x)^2+(l-\mu)^2+\sin^2\theta]+C/m .\tag{I13}
$$

Here $\theta$ on the right denotes the real angle. The shifted contours are used only after inserting the windows.
All the estimates use the same split neighborhoods on
$|n-k\nu|\le\sqrt m\log m+2$. This enlargement changes the allowed
density by at most $2/m$ and keeps the strict margins below.

◦ `sm_weight.tex:sm:J689 (S9.4), eq:tangent (S37) / lines 360--402`

#### S9.4  Joint windows in W2

*Proof.*  First use the limiting empirical calculation. The real phase $\varphi$ can be suppressed by using the same scalar phase on $h$ as on $\zeta$. At ${\widehat v}=v$ the concave function $\log(t^{-1}e^{ts}-1)$ has derivative $t/(1-R_i)$ at $s=|A_i|^2$ on clicks. Its tangent bounds $\Phi$ from above by a constant plus

$$
\frac1m\left(v\|h\|^2+t^{-1}(\zeta-vh)^\dagger G_1(\zeta-vh)\right)\tag{S37}
$$

where $G_1$ is the compression of the diagonal $\mathbf{1}_{\rm click}/(1-R_i)$ to $P_0$. The minimum over $h$ uses $h=N_1\zeta$, $N_1=G_1(t+vG_1)^{-1}$, and is $\zeta^\dagger N_1\zeta/m$ for this quadratic. Since $G_1 A=M$, $N_1Y=M$. Thus the bound is exact at the center, with $Z_1^\dagger N_1 Z_1=1$ and $Z_2^\dagger N_1 Z_1=0$.

On $i$ times the radial space the true amplitude derivative $M'_v$ agrees with $G_1$ on the two coordinates generated by $iA,iM$. On $e_3,ie_3$ it has scalar compression $c$ by the trace calculation of F8 and independent circularity, with mixed entries zero. In contrast $G_1$ has extra diagonal one there. Set $G_\varphi=G_1-zP_{\mathbb{C} e_3}$ in the limit, $N_\varphi=G_\varphi(t+vG_\varphi)^{-1}$. On the phase block let $\mathcal K_\varphi$ denote the pair map in real coordinates, the positive outer square of $Z_2$ minus that of $iZ_1$. By the matrix determinant lemma and the same identities with $N_\varphi Y=M$,

$$
2(1-Z_2^\dagger N_\varphi Z_2)
=\frac{\det(tI-(\mathcal K_\varphi-vI)G_\varphi)}
{\det(tI+v G_\varphi)}>0 .
$$

Indeed factor the numerator matrix as $[tI-c(\mathcal K_\varphi-vI)](I-H_{v,\varphi}(G_\varphi-cI))$. The first factor is positive definite and the second determinant equals the positive phase determinant of (S29) since the centered third column vanishes.

At $l=\mu$ take $h=M\cos\theta+\sqrt{m\mu}N_\varphi Z_2\sin\theta$. The true Hessian along phase variations of $\zeta,h$ is precisely the Hessian of (S37) with $G_\varphi$ replacing $G_1$, since the gradient of the click log sum in amplitude coordinates is $2tM$. The second derivative of the circular path adds the same gradient term as for the tangent. Hence the quadratic coefficient is $-\mu(1-Z_2^\dagger N_\varphi Z_2)<0$. If the extra component of $Z_2$ is multiplied by any complex scalar of modulus at most $1+\eta$ with $\eta$ sufficiently small, doing the same to the trial's corresponding component preserves the strict gap. Indeed the additional two directions have equal derivative $c$ and the extra contribution is nonnegative times squared modulus. For arbitrarily distant real angles, use (S37) with the minimizing $N_1$ and multiply the extra component of $Z_2$ by a scalar of small fixed modulus $r_-$. At zero scaling the upper quadratic gives at least the previous loss times $\sin^2\theta$ since both matrices agree on the first two modes and the third contribution has been dropped. The strict bound persists at small $r_-$.

**Joint radial and angular expansion.** For complex $g_1,g_2$, $\zeta=\sqrt m(Z_1g_1+Z_2g_2)$ put
$\Psi=\Phi-\operatorname{Re}(g_1^2+g_2^2)$. Its stationary equations in $g,h$ are

$$
h=P_0M_{\widehat v}(\widetilde A),\qquad
g_j=M_{\widehat v}(\widetilde A)^\dagger Z_j/\sqrt m .
$$

These follow by real differentiation, with the conjugation in the second equation due to the real part of a square. Substitution gives the reduced field equation of F14. The reduced inverse is nonsingular there by F9. The stationary branch through $g=(\sqrt\mu,0),h=M$ exists smoothly by the implicit function theorem applied to the reduced equation. At the limiting law it stays radial for real $\sigma=\log({\widehat v}/v)$, since conjugating the radial coefficients conjugates the projected response by the independent circular law on the additional direction and real ratios on $A,M$. Thus $g_1$ is real and $g_2$ imaginary. The derivative of the stationary value in $\sigma$ equals the partial derivative in F14. Its first two derivatives at zero are $x,x'$ from that lemma because the squared displacement has zero derivative there.

Choose $i\sqrt\mu\,\kappa=g_2'(0)$ and $l'=2\sqrt\mu\,g_1'(0)$. Use $\sigma=D_0(y-x)$ with limiting $D_0$, and

$$
(g_1,g_2)=\sqrt l\,(\cos(\theta+i\kappa\sigma),\sin(\theta+i\kappa\sigma)),\qquad
h=\sqrt{l/\mu}\,M\cos\theta+\sqrt{ml}\,N_\varphi Z_2\sin\theta+
\sigma\cos\theta\,H_1 ,
$$

where $H_1=h_{\rm stat}'(0)-l'M/(2\mu)$. Restore $e^{i\varphi}$ in the two long vectors. At $\theta=0,l=\mu+l'\sigma$ this trial matches the stationary derivative. Moreover $\operatorname{Re}\sum g_j^2=l$ exactly. In coordinates $\sigma,l-\mu-l'\sigma$ the mixed second derivative of $-l+\Phi$ is zero since the first derivative in the second coordinate vanishes along the stationary branch and we match its tangent. Its second derivative in the second coordinate is $-K_1/\mu^2$ by F14. Mixed terms with the real angle vanish by the same radial conjugation symmetry (reversal of $\theta$). Thus on adding $f_0(y)-y\log {\widehat v}$, the quadratic part of the full difference is

$$
-\tfrac12 D_0(1-D_0x')(y-x)^2
-\frac{K_1}{2\mu^2}(l-\mu-l'\sigma)^2
-\mu(1-Z_2^\dagger N_\varphi Z_2)\theta^2 .
$$

It is strictly negative definite. Small fixed errors in the trial derivative choices are allowed. Use the limiting coefficients in the empirical radial basis with actual centers. All derivatives through order two of these averaged expressions converge uniformly on small compact parameter boxes as the empirical tolerances vanish. Indeed the site log is a quadratic plus a constant and $\log(1-t_{\widehat v} e^{-t_{\widehat v}|\widetilde A|^2})$, with bounded field derivatives including the mixed tilt derivatives on the boxes. The composed tests through order two have at most quadratic growth in the scaled frame entries, so truncate the tails by uniform integrability and use uniform continuity on the rest. At the empirical center the exact first derivatives vanish by stationarity except the $y$ derivative $O(1/m)$ by alignment. Taylor's inequality proves (I13). At the split rounded from the center one may equally use zero shift at cost $O(1/m)$ per mode.

**Using the extra occupation window.** Contour translation is exact since the coherent vector is entire and periodic in $\theta$ with locally bounded norm. If a complex $z'$ multiplies the extra component of $Z_2$, the coefficient of $(z')^j$ is exactly the amplitude with $j$ photons on $e_3$ before the measurement, since $Z_1$ and $Q$ have no such component. Apply Cauchy's formula in the Hilbert space of square-integrable vector amplitudes over $V$. For angles bounded away from zero modulo $\pi$, (I12) on $|z'|=r_-$ gives strict exponential loss at the reference counts. Coefficients kept in the window cost at most $m^{O(1)}r_-^{-\epsilon_3m}$ in norm, so choose $\epsilon_3$ small. Near the angles, on $|z'|=1+\eta$ at the reference counts there is no exponential growth by the local angular calculation. The discarded coefficients cost $O((1+\eta)^{-\epsilon_3m/2})$ in norm by geometric summation. Choose the radial range after these choices so that continuity preserves both exponential savings with slack, even with the prescribed shift. The two radii use only the angular estimates at modified $z'$. Choose $\epsilon_L$ and the record tolerances sufficiently small to keep both radii in that range since $x+\mu$ tends to $\rho$. Triangle inequality over the polynomially many counts and bounded angle integrals proves the claim. □

<a id="step19"></a>

### 19 · W3 · Lower bound from the separately rounded split

Uses entries [01](#step01), [15](#step15), [17](#step17), [18](#step18)  ·  [Back to the list](#sec3)

The pin tests the single coordinate $n_b$ of the windowed state without a band. Different roots at the same mask can have different pins. Uniformity here is in records, before integrating by (M1).

◦ `app_weight.tex:lem:W3, eq:test (I14) / lines 463--485`

**Lemma W3 (pinned split lower bound).** Uniformly at sufficiently small fixed record tolerance with alignment,
$\mathbb{E}_V{P_{\mathrm{pin}}}\ge c_b' m^{-2}W_*\ge m^{-3}W_*$
eventually for a fixed $c_b'>0$.

The proof is in Sec. M.8. It keeps one rounded split
$(r,L)$ in the mean over the free completion $V$. The scalar test,
in the notation here with $B$ an orthonormal frame of the triple,
$\mathcal W_{i,*}$ evaluated at $Y,M$, $N_i$ the site number,
$\xi$ the input number phase and $u'\in\mathbb{C}^3$ the displacement variable,
has integrand

$$
e^{-i(L\varphi+r\xi)} e^{m(\Phi-\Phi_*)/2-\|u'\|^2/2}
\prod_i\operatorname{tr}(\mathcal W_{i,*}^\dagger\mathcal W_i
e^{i\xi N_i}D_{(Bu')_i}) .\tag{I14}
$$

The integral has modulus at least a constant times $m^{-3/2}$.
Its three angles shrink on scale $m^{-1/2}$. The displacement
$u'$ stays on scale one, with the factor $e^{-\|u'\|^2/2}$
in (I14). At fixed nonzero displacement and central angles
the centered overlap has a nonzero subsequential limit along
tightening records by the same quadratic expansion.

◦ `app_transfer.tex:sec:Kpin (M.8) / lines 805--825`

#### M.8  The pinned normalizer

We detail the W3 input to fix its polynomial cost. Only this
subsection needs the packet facts of W1 and
W2 beyond the definitions. We show that their
rounded-split estimates give $\mathbb{E}_V{P_{\mathrm{pin}}}\ge c_b' m^{-2}W_*$
at sufficiently small fixed record accuracy with alignment,
hence $C_3=3$ eventually. The transfer below also works with
any fixed W3 exponent $C_3$.

Averaging the phase of $V$ separates the residual counts,
so a single rounded split gives a lower bound. Pair its
amplitude with the centered site product as in (I14).
A positive fraction of clicked sites controls contributions
away from the center. At the center the three angles have width
$m^{-1/2}$ and the displacement stays of order one. The limiting
complex Gaussian integral is nonzero, giving modulus at least
$c m^{-3/2}$ for the scalar test. Squaring and restoring the
factor of order $m W_*$ gives W3. Supplemental Material, Sec. S13.7 proves the uniform lower
bound.

◦ `sm_transfer.tex:sm:K2195 (S13.7), int:compact-sites (S13.7) / lines 1298--1487`

#### S13.7  Proof of the pinned bound W3

*Proof.*  We need a lower bound before the numerical selection.
Phase averaging removes interference between different splits.
It then suffices to test the amplitude against one operator
of Hilbert–Schmidt norm at most one.

**Keeping one split after phase averaging.** Use $r,L$ nearest even to $mx,m\mu$. These are positive and of
order $m$. At fixed total $n_b=r+L$, different residual counts
have different characters under $V\mapsto e^{i\psi}V$.
Both windows and $\Pi_S$ are fixed in this integral. Consequently
Haar averaging removes all cross terms between different counts.
We keep the one split $(r,L)$ in the mean of the squared norm.
At this split the first window equals one since $|L-m\mu|\le1$. For the second window, on the occupation of $e_3$, we use the estimate of W2.

Use the matched columns $f_i$ and $Z_i$ of Appendix I.
The definitions of $Q,I_Q,g_r,c_L,\zeta$ in
(I8) and (I9) apply at this split.
Set the trial tilt $\widehat v$ equal to the fitted $v$. Write $\mathcal S_i$ for the site map $S_i$ defining (I10), $\mathcal W_i$ for its Hilbert–Schmidt normalization and $e^{m\Phi}=\prod_i\|\mathcal S_i\|_{\rm HS}^2$.
A star means $\zeta=Y,h=M$ at this tilt. This fixes the scale
(I11). Use W2 at the rounded split to retain real angles $\theta$ near $0\bmod\pi$ and remove the $e_3$ window there. The root mean squared amplitude error is $\le e^{-c'm}\sqrt{W_*}$
including the physical prefactors, decreasing $c'>0$ if necessary.
Here one uses W2 at the rounded split where zero contour shift
is permitted. The trial has $h=e^{i\varphi}\sqrt{L/(m\mu)} (M\cos\theta+H_2\sin\theta)$ for a matched column $H_2$ of norm
$O(\sqrt m)$, and
$m(\Phi-\Phi_*)\le C-c'm|\theta|_{\bmod\pi}^2$ at retained
angles. This follows from W2's real angular bound with
$|r/m-x|,|L/m-\mu|\le1/m$. For a fixed displacement away from zero the following bound suffices.

The Haar average of the normalized input projector is identity
divided by $D_r(m-3)=\binom{m-4+r}r$ by irreducibility on symmetric
tensors. Thus the mean squared amplitude for this near part equals

$$
\frac{(1+\nu)^{-k/2}g_r c_L^2 e^{-L} v^{-r} e^{m\Phi_*}}
{D_r(m-3)}
\left\|\int_{\rm near} e^{-iL\varphi+m(\Phi-\Phi_*)/2}
\mathcal W I_Q\big|_{\operatorname{Sym}^r Q}
\frac{\mathrm{d}\theta\,\mathrm{d}\varphi}{(2\pi)^2}\right\|_{\rm HS}^{\,2}.
$$

Uniform Stirling bounds on the positive compact count ratios give

$$
\begin{aligned}
g_r&\asymp m^{-1/2}\exp\big(m(\mathsf{D}(k/m,r/m)/2+(r/m)\log\lambda)\big),\\
D_r(m-3)&\asymp m^{-1/2}e^{m\mathsf{D}(1,r/m)} .
\end{aligned}
$$

The fixed shifts in the two shape parameters cost bounded
ratios, by the gamma recurrence and the positive densities.
Also $c_L^2\sim\pi L$.
The scalar outside the norm is therefore between constant multiples
of $m W_*$, since the two roundings cost $O(1)$ in the log.

**No cancellation of the pinned test.** Pair the integral with $\mathcal W_* I_Q|_{\operatorname{Sym}^r Q}$,
of Hilbert–Schmidt norm at most one. For $B_0=(e_1,e_2,e_3)$,
the vacuum projection on the matched modes is
$\int_{\mathbb{C}^3}e^{-\|u'\|^2/2}D_{B_0u'}\,\mathrm{d}^6u'/\pi^3$,
where $D_b=\exp(a^\dagger(b)-a(b))$.
This follows by inserting its coherent kernel
$\exp(\bar z'z+\bar z'b-\bar b z-\|b\|^2/2)$ and integrating the
three complex Gaussians. Insert also a full number phase $\xi$
to select $r$ since vacuum is imposed on the other modes.
The result is (I14) with $B=B_0$ and $N_i$ the site number. Use normalized angular measures and
$\mathrm{d}^6u'/\pi^3$. Trace exchange is justified by the integrable
Gaussian times the product of Hilbert–Schmidt norm bounds.
The substitution $(\theta,\varphi)\mapsto(\theta+\pi,\varphi+\pi)$
preserves the integrand since $L$ is even, so the two arcs add.
Use the arc about zero and principal representatives for the other angles.

**Compact clicked sites.** Each site overlap has modulus at most one. A set of at least $c_{\rm site}m$ clicks for some $c_{\rm site}>0$ has $|A_i|$ in a compact subinterval of $(0,\infty)$
and $\sqrt m\, |(B_0)_{ij}|$ uniformly bounded, by the target
probability and the three column norms. At exact radius
$\sqrt{m\mu}$ with $\theta=0,u'=0$, on these sites $\mathcal W_i$
is conjugated by the number phase $\varphi$ from its central
value. An entry at output $b'$, input $a'$ has phase
$(b'-a')\varphi+a'\xi$ after the input rotation.
The entries at $(1,0),(2,0)$ are nonzero since
$Y_i=(1-t_v R_i)M_i\ne0$. At input one the output-one and
output-two entries are proportional, with nonzero factors, to
$1-\bar M_iY_i$ and $2Y_i-\bar M_iY_i^2$, which cannot both vanish.
These entries force $\varphi=\xi=0\bmod 2\pi$ at modulus one.
Quantitatively their squared moduli as weights have the first two
and at least one of the last two uniformly positive by compactness.
For the weighted mean of unit phases the loss in squared modulus is
the sum over pairs of twice the product of the weights times
$1-\cos$ of the phase difference. The indicated pairs give a
positive definite quadratic loss near zero and a strict loss away
from zero. Equivalently, for unit Hilbert–Schmidt vectors $g_1,g_2$ the squared
distance modulo scalar phase is $2(1-|\langle g_1,g_2\rangle|)$,
here at least $c'(\varphi^2+\xi^2)$.

On these compact sites the distance changes by at most
$C(|\theta|+1/m+\|u'\|/\sqrt m)$ by the smooth maps and bounded
first number and displacement derivative norms there (for large
right side use the trivial distance bound). Squaring with
$(x-y)^2\ge x^2/2-y^2$ when $x\ge y$, and the zero lower bound
otherwise, gives a log modulus upper bound
$-c''(\varphi^2+\xi^2)+C'(\theta^2+m^{-2}+\|u'\|^2/m)$.
Use this estimate to a fixed small positive power and the bound
one to the remaining power. The W2 angular estimate and the
Gaussian factor absorb the positive terms. The resulting majorant is

$$
C\exp\big(-c'''\{m\theta^2+m\varphi^2+m\xi^2+\|u'\|^2\}\big).
$$

To check the phase, take any sequence with tolerances tending to
zero and $m\to\infty$. Put $d_i=m^{-1/2}+\sum_j|(B_0)_{ij}|$.
Then $\sum d_i^2=O(1)$ and $\max d_i=o(1)$ by uniform integrability
of the squared scaled columns. Absorb the factor
$e^{m(\Phi-\Phi_*)/2}$ into the changing maps, so that they are
divided only by their central norms. They are holomorphic in the
independent increments $\delta\zeta_i,\delta\bar h_i$.
The linear term in the central log overlap is
$\bar M_i\delta\zeta_i$ with zero coefficient of $\delta\bar h_i$,
by differentiating the site squared norm in these variables
holding the conjugate variables fixed. Remove this linear
exponential from each map. Its remaining Hilbert–Schmidt norm
is uniformly bounded on a fixed complex polydisc. Indeed the log
squared norm has uniformly bounded real Hessian by the site norm
formula, using $t_v^{-1}-1>0$ and Gaussian decay in the nonlinear
term. The linear part has just been subtracted. Cauchy estimates
on a smaller disc give bounded derivatives through order three.
Holomorphy into the Hilbert–Schmidt space follows also by finite
matrix-entry truncation and the same local norm bound, applying
Cauchy's formula to the entries and summing the squared bounds
by the circle mean.

In the overlap, move the adjoint of the input unitaries to the
central vector. Its corresponding derivatives are uniformly bounded
by fixed number moments. By the W1 site formula
the central input state is vacuum on dark, and on clicks is bounded
above by $(1-R_i)^{-1}$ times a thermal state of mean $v/t_v$
displaced by $\sqrt v(A_i-M_i)$, a bounded displacement. Thermal
number moments are finite by the geometric series. Displacing by
a bounded amplitude adds bounded constants to the annihilators and
creators, so moments through any fixed degree remain uniformly
bounded. This proves the derivative assertion by differentiating
the number and Weyl factors. The resulting scalar overlap after
removing the linear exponential starts at one, and has a common logarithm near that point.
Indeed, if $C$ bounds its first derivative on a common disc in the
increment variables, take a smaller radius at most $1/(2C)$.
The overlap stays within $1/2$ of one there. Use the branch of
$\log$ vanishing at one, with uniformly bounded derivatives through
order three by the chain rule.

On a fixed ball in $(\sqrt m\theta,\sqrt m\varphi,\sqrt m\xi,u')$
all site perturbations are $O(d_i)$ and the quadratic Taylor
remainders in the logs sum to at most
$C_{\rm ball}\sum_i d_i^3\le C_{\rm ball}(\max_i d_i)\sum_i d_i^2=o(1)$.
This last limit holds along the tightening sequence. A fixed
empirical tolerance by itself gives only a fixed bound on the
largest row. Indeed the
angle derivatives of the amplitudes at rescaled order $j\ge1$
cost $O(d_i m^{-(j-1)/2})$ by the bounded matched coefficients.
At exact radius the extracted exponent $M^\dagger\delta\zeta$
has first derivatives $0,im\mu$ in $\theta,\varphi$ by
$M^\dagger Z_2=0$. Its rescaled quadratic terms are bounded and
its higher remainder is $O(m^{-1/2})$ by the norm bounds.
The input number phase contributes $imx$ to the $\xi$ derivative,
and displacement has zero derivative by centering in W1. Thus
the linear terms cancel the extraction phases up to bounded
count roundings. At the rounded radius the change in the vector
arguments is $O(m^{-1/2})$ in Euclidean norm. The removed scalar
exponential acquires a bounded real log constant
$(\sqrt{L/(m\mu)}-1)m\mu$ plus $o(1)$ on the ball.
In the other logs the first derivatives in these amplitude
variables vanished after removal, so the change is $o(1)$ by
Cauchy–Schwarz against the bounded sum of squared perturbations.

Pass to a subsequence with convergent rescaled quadratic
coefficients and real constant. The rescaled integrand tends to
a positive constant times a centered complex Gaussian exponential.
Its real quadratic part is strictly negative definite by the
majorant (apply the bound on every fixed ball and then on rays).
Its integral is nonzero. Whiten the real part and orthogonally
diagonalize the symmetric imaginary part. Each one-dimensional
factor is $\sqrt{2\pi}(1+i\lambda')^{-1/2}$ with real $\lambda'$,
by continuation from positive real Gaussian precision. Dominated
convergence gives a nonzero limit after the three angular
rescalings. Thus the scalar test has modulus $\ge c' m^{-3/2}$
uniformly for sufficiently small fixed tolerances with alignment.
If no uniform constant worked, choose successively sizes $m\ge j$
with tolerances at most $1/j$ and rescaled modulus below $1/j$.
The nonzero subsequential limit just obtained contradicts this choice.
The displacement variables were not rescaled. Squaring and using
the $m W_*$ prefactor, then subtracting the exponentially small
W2 error in root mean square, proves the announced pinned bound.
The lower bound is on the conditional mean before selection. □

<a id="sec8"></a>

## 8. Plane, spin and moment estimates

<a id="step20"></a>

### 20 · C2 · Spatial and color decomposition

Uses entries [01](#step01)  ·  [Back to the list](#sec3)

◦ `app_closed.tex:lem:C2, eq:twocopy (A9) / lines 279--310`

#### The multiplicity-free equal-count space

Write $I$ for the normalized input projector in the sector, $F_b$ for the
normalized identity in a fixed $b$-plane of modes, and $M$ for the
uniform mixture on occupations of exact support $S$. Take $F_h$ on $S$.
For a Hermitian observable $A'$ put

$$
L_{A'}=D_n(m)\operatorname{tr}(A'\Gamma(U)I\Gamma(U)^\dagger),\qquad
L=L_M=P_U(S\mid n)/\overline P(S\mid n).
$$

In two copies use variables $u,v$, called colors, and define
$E=u\cdot\partial_v$, $F=v\cdot\partial_u=E^\dagger$, and
$H=[E,F]=\deg_u-\deg_v$ on bihomogeneous polynomials.
They commute with the simultaneous spatial action. A color weight $t$
has bidegrees $(n+t,n-t)$. In weight zero let $Q_J$ project onto the
$J(J+1)$ eigenspace of $FE$. Set
$p_{A'}(J)=\operatorname{tr}[(A'\otimes A')Q_J]$, $p_b=p_{F_b}$. These are probabilities
for states. A signed observable need not give nonnegative values.

**Lemma C2 (two-copy identity).** For every integer $n\ge0$ (also odd) and $m\ge2$, $Q_0,\ldots,Q_n$ are the irreducible summands, with spatial
highest weights $(n+J,n-J,0,\ldots)$, and

$$
\begin{aligned}
\mathbb{E}_U L_{A'}^2&=\sum_{J=0}^n p_I(J)p_{A'}(J)/p_m(J),\\
p_b(J)&=\frac{D_{n+J}(b)D_{n-J}(b)}{D_n(b)^2}
\frac{(2J+1)(b-1)}{(n+J+1)(b+n-J-1)},\qquad b\ge2 .
\end{aligned}\tag{A9}
$$

In one mode the only spin is $n$. The first formula works for any input
state in place of $I$ and for any trace of $A'$.

◦ `sm_closed.tex:sm:A327 (S1.4) / lines 61--119`

#### S1.4  The color decomposition in C2

*Proof.*  The following elementary highest-weight argument also fixes the
normalization of a spin. In a nonzero invariant subspace, take a spatial
torus weight that is lexicographically maximal. It is killed by
$u_i\partial_{u_j}+v_i\partial_{v_j}$ for $i<j$, since these operators
in the complexified Lie algebra raise that weight. Such a polynomial is
invariant under adding any multiple of row $i$ of $(u,v)$ to row $j$.
On the dense set $u_1\ne0$, $D_{12}=u_1v_2-u_2v_1\ne0$ first eliminate
rows $j>2$, then set $u_2$ to zero, leaving $v_2=D_{12}/u_1$.
In weight zero, every surviving monomial becomes

$$
u_1^{n-l}v_1^{n-l}D_{12}^l,\qquad 0\le l\le n.
$$

They have distinct spatial weights and extend as polynomials everywhere.
For $J=n-l$ this vector has eigenvalue $J(J+1)$ under $FE$ since
$E,F$ kill the minor. Each eigenspace is invariant and has exactly one
highest line. A proper nonzero invariant subspace and its orthogonal
complement within that eigenspace would require two lines. Any further
eigenvalue would also require a highest vector. This proves irreducibility
and completeness. An intertwining isomorphism preserves highest weights,
so different summands are inequivalent.

For the full color action the spatial highest lines at weights
$-J\le t\le J$ have representatives

$$
D_{12}^{n-J}u_1^{J+t}v_1^{J-t}.
$$

Indeed $E,F$ differentiate the last two powers and annihilate the
minor. A change of colors multiplies the minor by the determinant
and acts on the remaining homogeneous polynomial by the symmetric
power. The resulting color module is
$\det^{n-J}\otimes\operatorname{Sym}^{2J}\mathbb{C}^2$. In particular one may
compress to odd degrees and use unequal counts $n\pm t$ whenever
the half-sum $n$ is integral. Physical parity enters C3.

For dimensions, use the self-adjoint color Casimir
$\mathcal A=FE+(H/2)(H/2+1)$, commuting with $E,F$ by the commutators
$[H,E]=2E$, $[H,F]=-2F$. In weight $t>0$,
$EF=FE+2t$ is invertible. Thus $E$ maps weight $t-1$ onto weight $t$.
On the image of spin $J$ under $E^t$ the squared raising factor is
$J(J+1)-t(t+1)$. Consequently weight $t\ge0$ consists of one image
of each spin $J\ge t$. Subtract dimensions at $J$ and $J+1$ in $b$
modes to obtain

$$
D_{n+J}(b)D_{n-J}(b)-D_{n+J+1}(b)D_{n-J-1}(b).
$$

Division by $D_n(b)^2$ and cancellation give (A9).
For $b=1$ compute $FE$ on $u_1^n v_1^n$. Both $FE$ and its projectors
restrict to smaller spatial subspaces, first by deleting unused modes
and then by unitary covariance. This justifies using the same $p_b$
in larger dimension.

Averaging $(\Gamma(U)I\Gamma(U)^\dagger)^{\otimes2}$ gives an
intertwiner, hence a scalar on each summand by Schur's lemma. Taking
the trace there gives the scalar $p_I(J)/(D_n(m)^2p_m(J))$. Testing
against $(A')^{\otimes2}$ proves the identity. The same reasoning with
$A'\otimes A''$ gives the polarized formula. □

<a id="step21"></a>

### 21 · C3 · Input spin masses

Uses entries [20](#step20)  ·  [Back to the list](#sec3)

◦ `app_closed.tex:lem:C3, eq:pI (A10) / lines 319--327`

**Lemma C3 (input spins).** For $n=2N$ and $k=1$ only $J=n$ occurs. For $k\ge2$ put $K=k/2$. Odd spins vanish.
At $J=2l$, $s=N-l$,

$$
p_I(J)=\frac{(N!)^2\binom{2l}l^2(K-1/2)_s(K+N)_l}
{J!\,s!\binom{2J}J(J+3/2)_s(K)_N}.\tag{A10}
$$

◦ `sm_closed.tex:sm:A394 (S1.5) / lines 120--190`

#### S1.5  Input spin weights in C3

*Proof.*  Restrict to the $k$ active coordinates. Write
$X=u^Tu$, $Y=v^Tv$, $Z=u^Tv$, $D=XY-Z^2$. The input vector is
$P=X^NY^N$ up to normalization, invariant under real $O(k)$ on both
colors simultaneously. Its spin projection retains this invariance.
We give the two-vector invariant calculation directly.
In weight $J$ the corresponding highest color vectors satisfy $Ef=0$.
For real $u\ne0$, replace $v$ by $v-Zu/X$ using this equation. An
orthogonal change then brings $u$ and the orthogonalized $v$ to the first and
second axes. Reflections force even degrees on both axes. Bihomogeneity
shows that $f$ is proportional to
$X^{(n+J)/2}(Y-Z^2/X)^{(n-J)/2}=X^J D^s$ when $n-J=2s$,
and zero otherwise. This polynomial identity on real arguments holds
over $\mathbb{C}$. Conversely $X^J D^s$ is highest. C2's raising factors show
that the invariant zero-weight line is spanned by

$$
H_J=\frac{F^J}{J!}X^JD^s
=[t^J](X+2tZ+t^2Y)^J D^s,\qquad
\|H_J\|^2=\binom{2J}J\|X^JD^s\|^2.
$$

Indeed the successive squared lowering factors at weights $t=J,\ldots,1$
are $(J+t)(J-t+1)$. Dividing their product by $(J!)^2$ gives this binomial.

Here is the norm computation in detail. Set $C_\partial=\partial_u\cdot \partial_v$, $d_s=2s(k+2s-3)$, with terms multiplied by $d_0$ omitted.
The gradients of $D$ are $2(uY-vZ)$ and $2(vX-uZ)$. Their dot product is
$-4ZD$, their squared bilinear lengths are $4YD,4XD$, and
$C_\partial D=-2(k-1)Z$. Taking the two divergences gives
$\Delta_u D=2(k-1)Y$, $\Delta_v D=2(k-1)X$. The product rule gives

$$
\begin{aligned}
\Delta_v(X^jD^s)&=d_s X^{j+1}D^{s-1},\\
\Delta_u(X^jD^s)&=4j(K+j-1+2s)X^{j-1}D^s+d_s X^jY D^{s-1},\\
C_\partial(X^jD^s)&=-d_s X^j Z D^{s-1},\\
C_\partial(Zf)&=Z C_\partial f+(k+\deg f)f
\quad(f\text{ homogeneous}).
\end{aligned}
$$

Thus the adjoint of multiplying by $D$, namely
$\Delta_u\Delta_v-C_\partial^2$, takes $X^JD^s$ for $s\ge1$ to
$X^JD^{s-1}$ times

$$
\begin{aligned}
&d_s[4(J+1)(K+J+2s-2)+d_{s-1}+k+2J+4s-4]\\
&\quad =16s(J+s+1/2)(s+K-3/2)(J+s+K-1).
\end{aligned}
$$

The $d_{s-1}$ term uses $XY-Z^2=D$. Starting with
$\|X^J\|^2=4^JJ!(K)_J$ from the Laplacian formula at $s=0$, multiplication
of these factors yields

$$
\|X^JD^s\|^2=4^n J!\,s!(J+3/2)_s(K-1/2)_s(K)_{J+s},
\qquad \|P\|^2=4^n(N!)^2(K)_N^2 .
$$

Averaging separately over two real unit vectors computes
$\langle P,H_J\rangle/\|P\|^2$, because independent orthogonal averaging
projects onto the radial line $P$ with value one there. At $X=Y=1$,
$Z^2$ has the beta law with parameters $1/2,K-1/2$, by taking the ratio
of one squared normal to the sum of $k$ squares. The term with $2i$
mixed factors in $H_J$ is
$(2l)!\,4^i Z^{2i}(1-Z^2)^s/[(2i)!(l-i)!^2]$. Its power average uses
$(1/2)_i(K-1/2)_s/(K)_{i+s}$. Summing gives

$$
\frac{\langle P,H_J\rangle}{\|P\|^2}
=\binom{2l}l\frac{(K-1/2)_s}{(K)_s}
\sum_{i=0}^l\binom li\frac{l!}{(l-i)!(K+s)_i}
=\binom{2l}l\frac{(K-1/2)_s(K+N)_l}{(K)_N}.
$$

For the sum, multiply by $(a)_l/l!$ with $a=K+s$ to obtain
$\sum_i\binom li\binom{a+l-1}{l-i}=\binom{a+2l-1}l$ by multiplying two
binomial series. Divide $|\langle P,H_J\rangle|^2$ by
$\|P\|^2\|H_J\|^2$, use $J+s=N+l$, and cancel to get
(A10). □

<a id="step22"></a>

### 22 · C4 and the color transform · Flat and input rates, and a boost bound

Uses entries [20](#step20), [21](#step21)  ·  [Back to the list](#sec3)

The input law in (A10) vanishes for odd $J$. No logarithm of that zero is taken. The dimension formula for a flat state is used at all admissible integer $J$.

◦ `app_rates.tex:lem:C4, eq:plane-log (B5) / lines 194--202`

**C4, flat and input part.** For this calculation set $r_0=n/m$, $\alpha_m=k/m$, $x=J/m$, $J=2l$ for the even input, $K=k/2$, $N=n/2$, $c_l=4^{-l}\binom{2l}l$, $A_m=r_0(1+r_0/\alpha_m)$. The rates from `app_rates.tex:sec:rates`, B.1, are

$$
I_b(y)=2\mathsf{D}(b,r_0)-\mathsf{D}(b,r_0+y)-\mathsf{D}(b,r_0-y),\quad
I_b'(y)=2(\operatorname{artanh}(y/r_0)-\operatorname{artanh}(y/(r_0+b)))
$$

with derivative taken in the interior. Differentiating the entropy gives the difference of inverse hyperbolic tangents.
The flat and input log estimates also hold separately for arbitrary
comparable positive dimensions and counts. More precisely, take
$n/m=r_0$ and the dimension ratios $b$ (flat) and $\alpha_m=k/m$ (input)
in compact positive intervals. Uniformly through $0\le J\le n$,

$$
\log p_{bm}(J)=-mI_b(J/m)+O(\log m),\qquad
\log p_I(J)=-mI_{\alpha_m}(J/m)/2+O(\log m)\tag{B5}
$$

for integer dimensions, with even $n,J$ for the input.

◦ `app_rates.tex:sec:rates (B) / lines 206--250`

*Proof.*  For $u,c$ bounded above and away from zero, Stirling gives

$$
D_{um}(cm)=e^{m\mathsf{D}(c,u)}
\sqrt{\frac{c}{2\pi m u(c+u)}}(1+O(m^{-1})).
$$

This follows by multiplying $\binom{(c+u)m}{um}$ by $c/(c+u)$.
The log error after subtracting entropy remains $O(\log m)$ uniformly
through $u=0$, with $D_0=1$. In C2 the smooth dimension prefactors
cancel to $1+O(x+m^{-1})$ at small $x$, and the rational factor is

$$
\frac{2J+1}{m r_0(1+r_0/c)}(1+O(x+m^{-1}))
$$

for $b$ modes replaced by $cm$ modes. On the whole interval the rational
factor and its reciprocal are at most polynomial in $m$.

For the input substitute $(u)_s=\Gamma(u+s)/\Gamma(u)$ into C3.
Use $\Gamma(2J+1)=4^J\Gamma(J+1/2)\Gamma(J+1)/\sqrt\pi$
and $\Gamma(J+3/2)/\Gamma(J+1/2)=J+1/2$. The exact expression becomes

$$
\sqrt{\pi}(J+1/2)c_l^2
\frac{\Gamma(N+1)^2}{\Gamma(N-l+1)\Gamma(N+l+3/2)}
\frac{\Gamma(K)}{\Gamma(K-1/2)}
\frac{\Gamma(K+N-l-1/2)\Gamma(K+N+l)}{\Gamma(K+N)^2}.
$$

For $J\le c_0m$ use
$\Gamma(y+v)=\sqrt{2\pi}\,e^{-y} y^{y+v-1/2}(1+O(1/y))$
for the displayed fixed shifts. The powers $y^y$ give $e^{-mI_{\alpha_m}(x)/2}$,
since $N\pm l=m(r_0\pm x)/2$ and $K=m\alpha_m/2$. The remaining powers,
excluding the initial $\sqrt{\pi}(J+1/2)c_l^2$, are

$$
\frac{N}{(N-l)^{1/2}(N+l)}
K^{1/2}
\frac{K+N}{(K+N-l)(K+N+l)^{1/2}}
=\sqrt{\frac2{m A_m}}(1+O(x)).
$$

For $l\ge1$, $c_l=(\pi l)^{-1/2}(1+O(l^{-1}))$.
At $J=0$ this computation instead gives
$\sqrt m\,p_I(0)\sim\sqrt{\pi/(2A_m)}$, a factor $\pi/4$ of the
growing-spin extrapolation. For the log bound on the full interval
only $N-l$ can approach zero among the large scales above. Use the
factorial bound for $N-l\ge1$ and $\Gamma(1)=1$ at zero. All log errors
are $O(\log m)$.
These two calculations use only the dimension and input formulas
of C2 and C3. In particular the flat dimension can exceed the
number of particles, proving (B5) on the stated range.

◦ `app_rates.tex:sec:rates (B) / lines 46--65`

**The color bound for entry 25.** Let $P_J$ be the Legendre polynomial normalized at one.
Set $c_z=\cosh(z/2),s_z=\sinh(z/2)$. The color matrix with diagonal
$c_z$ and off-diagonal $s_z$ is $\exp(z\sigma_x/2)$ with $\sigma_x$
the exchange matrix. Its weight-zero compression commutes with spatial
unitaries. Apply it to the highest vectors of C2. The minor is unchanged
since the color determinant is one. Keeping equal powers at the first
coordinate gives the spin scalar

$$
\sum_{l=0}^J\binom Jl^2 c_z^{2J-2l}s_z^{2l}
=P_J(\cosh z)=\frac1\pi\int_0^\pi
(\cosh z+\sinh z\cos t)^J\,\mathrm{d} t.
$$

The first equality follows by Leibniz's rule in
$P_J(w)=\partial_w^J(w^2-1)^J/(2^J J!)$.
For the integral take the constant Fourier coefficient of
$(c_z+s_z e^{it})^J(c_z+s_z e^{-it})^J$.
In particular $|P_J(\cos\theta)|\le1$ for real $\theta$.
The coefficients of $e^{kz}$ in $P_J(\cosh z)$ are nonnegative, by
expanding the integral with coefficients $(1\pm\cos t)/2$. The leading
one is $4^{-J}\binom{2J}J\ge1/(2J+1)$ by the largest binomial term.
Thus $P_J(\cosh z)\ge e^{Jz}/(2J+1)$ on $z\ge0$.

<a id="step23"></a>

### 23 · W4–W5 · Clicked complement and random plane factor

Uses entries [16](#step16), [18](#step18), [20](#step20), [22](#step22)  ·  [Back to the list](#sec3)

◦ `app_weight.tex:lem:W4 (W4--W5), lem:W5 (W4--W5) / lines 487--500`

**Lemma W4–W5 (clicked subspace).** Put $E=Q_0\operatorname{ran} P_{\rm click}$, $h'=\dim E$, $B'=m-3$. Then $h'=|S|-1$ and the positive singular values of $Q_0 P_{\rm click}$ stay uniformly bounded below. The restriction $\mathcal W I_Q$ acts on $\mathrm{Fock}(E)$ times the vacuum bra on the remaining modes of $Q$. In the conditional Haar average one can first draw the plane $V^\dagger E$, then a Haar rotation into $E$. With

$$
T_r=\frac{D_r(B')}{D_r(h')}\|\Pi_{\operatorname{Sym}^r E}\Gamma(V)\chi_r\|^2
$$

one has $\mathbb{E} T_r=1$, $\mathbb{E} T_r^2\le m^C$ for $r/m$ in a sufficiently small fixed neighborhood of $x$. For the normalized projection $\tau_r$, a packet contraction with operator $X$ from $r$ to $s$ on $E$, normalized by $\sqrt{D_r(B')D_s(B')}$, is $\sqrt{T_rT_s}$ times the contraction with $\tau_r,\tau_s$ normalized by $\sqrt{D_r(h')D_s(h')}$. A zero projection gives zero contribution.

*Proof.*  $M$ lies on clicks while the Gram of the dark restrictions of $A,\sqrt m e_3$ stays nonsingular by empirical convergence. This proves the intersection and the singular-value bound by the principal angles, equivalently by restricting the rank-three compression of $P_{\rm click}$ to $P_0$. On coherent inputs from $Q$ the scalar factors cancel and the ket depends only on the clicked coordinates of the input. This proves the factorization and the contraction identity follows by normalization. The conditional plane and rotation assertion follows from unitary invariance. The first moment is irreducibility, the second C2 with flat projection, $k-2$ active modes and actual dimensions. By (B5) in C4 each term has, up to fixed polynomial factors, exponential rate at $J/m=y$

$$
I_1(y)-I_\alpha(y)/2-I_p(y)
$$

where the total density in the flat rates is $r/m$ and the subscripts here are replaced by actual fractions $B'/m,(k-2)/m,h'/m$. To see the sign, write $v=r/m,\ q_b=v/(v+b)$, $F_s(u)=\operatorname{artanh}(uy/v)$. The rate derivative is
$-[F_s(1)+2F_s(q_{B'/m})-F_s(q_{(k-2)/m})-2F_s(q_{h'/m})]$.
By $F''(x)<0$ from W7, $q_{(k-2)/m}+2q_{h'/m}<1+2q_{B'/m}$ with strict slack for all these ratios. Convexity and monotonicity on $[q_{B'/m},1]$ bound the three subtracted evaluations by the endpoint chord. Thus the rate is nonpositive through the endpoint by continuity, proving the polynomial bound. □

To spell out the chord argument, let $a'=q_{B'/m}$. The three arguments $u_i=q_{(k-2)/m},q_{h'/m},q_{h'/m}$ lie in $[a',1]$ eventually. Write $u_i=a'+(1-a')\theta_i$. Their sum bound gives $\sum_i\theta_i\le1$. For $y<v$, $F_s$ is increasing and convex there by differentiating $\operatorname{artanh}(uy/v)$. Hence $\sum_i F_s(u_i)\le 2F_s(a')+F_s(1)$. The rate starts at zero, so integrating its nonpositive derivative proves the sign, and continuity covers $y=v$. For the rotation factor condition on the single plane, normalize both projections there, and use the same randomly chosen isometry into $E$. Each projection contributes its length, producing exactly the two square roots of $T$.

<a id="step24"></a>

### 24 · W8 · Strict spin comparison throughout the informative region

Uses entries [03](#step03), [05](#step05), [15](#step15), [16](#step16)  ·  [Back to the list](#sec3)

**Use of the certificate.** In (J1) $x=x_\circ$ is the limiting residual density. The target of the two charts in S10.3 is (S43). The proof of (J1) here uses the global W8 certificate, including the analytic part at the thin end. W8a is an alternative on a smaller domain. Its C5 comparison is unnecessary here.

◦ `app_spin.tex:eq:spin (J1) / lines 9--28`

All scalar definitions here are at the *limiting* target of F8 with $\beta>1$. Let $F_c$ be $F$ of W7 up to $x_*$ and its tangent continuation above $x_*$. For every $b>0$ use the entropy difference
$I_b(y)=2\mathsf{D}(b,x)-\mathsf{D}(b,x+y)-\mathsf{D}(b,x-y)$ for $0\le y\le x$,
including $b>x$. With two colors at one site put

$$
H_\varphi=(e^{i\varphi}a_1^\dagger a_2+e^{-i\varphi}a_2^\dagger a_1)/2,\quad
N=N_1+N_2,\qquad
G(\Delta,\sigma)=\max_\varphi\mathbb{E}\log\operatorname{tr}(\varpi_i^{\otimes2}e^{\Delta N+\sigma H_\varphi}).
$$

Here $\varpi_i$ is from W1, and the maximum is after the site expectation. Define the parameter region $\mathcal O$ by the following strict test, in addition to $\beta>1$. For every $0<y\le x$ there must exist $\sigma\ge0,\ \Delta\in\mathbb{R},\ a_0e^{\Delta+\sigma/2}<1$ with

$$
F_c(x-y)+F_c(x+y)-2F(x)+I_p(y)+G(\Delta,\sigma)-2x\Delta-y\sigma<0.\tag{J1}
$$

This definition uses only two physical scalars, one one-dimensional expectation and elementary optimizations. At fixed tilts with strict margin the log is continuous by W1, has a uniform lower bound by Jensen, and has a uniform upper bound by the displaced thermal term. In detail, the moment at base $s>1$ of a displaced thermal state with displacement $b$ and mean ${a_0}/(1-{a_0})$ is

$$
\frac{1-{a_0}}{1-a_0s}
\exp\left(\frac{(1-{a_0})(s-1)|b|^2}{1-a_0s}\right),\qquad a_0s<1 ,
$$

by its coherent Gaussian mixture. The displacement in the dominating thermal is uniformly bounded, and the denominator $1-R_i$ is bounded below by ${a_0}$. This also gives uniform fixed derivatives in the transform variables on compact subsets with margin. Indeed insert powers of total number and use a slightly larger base, as the two observables commute and $|H_\varphi|\le N/2$.

◦ `app_spin.tex:lem:W8, thm:spin (W8) / lines 39--40`

**Lemma W8 (global spin inequality, computer-assisted).** Every fixed point with $\beta>1$ belongs to $\mathcal O$.

◦ `sm_spin.tex:w3:target (S10.3), app:cert (S10.3), sec:cert (S10.3), w3:inputs (S41), w3:state (S42), w3:targeteq (S43) / lines 88--195`

#### S10.3  Hypotheses and target

*Proof.*  We prove W8 from scalar identities for the fit. The
certificate treats the spin fraction as an additional variable.
The two bounds use the same site trace but different estimates
of the projected input contribution.
Throughout, the physical scalars are fixed at their limiting values.
There is no limit in the size of a circuit in this proof.
All numerical constants and finite tests in the global certificate
are effective and universal.
A strict tilt selected for a given point and spin need not have
a uniform margin as these vary. Convergence of the scalars suffices. The test is independent of both constants in the accuracy promise.

Here are the precise inputs from the previous appendices.
By (2), $0<\alpha\le1$,
$\nu=\sinh^2 r$ with $0<r<\infty$,
$\rho=\alpha\nu$, $d=1/(1+\rho)$, $p=1-d$ and
$\beta=(1+(2-\alpha)\nu)/(1+\rho)^2>1$.
Subtracting the denominator from the numerator gives
$\nu(2-\alpha(3+\rho))$, so this is precisely the informative side.
Use the positive solution of F1 at full threshold readout and no
auxiliary observations. In the notation of F8 we take $0<q<p$,
$0<z<1$ satisfying (S41) below, with

$$
e=1-q,\qquad t=d/e,\qquad a=1-t,\qquad u=a/t,\qquad
\ell=q/e,\qquad p=1-te .
$$

Throughout the certificate $e$ denotes this scalar, and $0<a<p$ is the
recentering parameter. The global calculation uses only the following identities for the solution.
The field variable $T$ has density $\exp(-T/\ell)/\ell$ on the
positive half-line. Set

$$
\begin{aligned}
E&=\exp(-T),\quad R_0=tE,\quad I=1-R_0,\\
z&=\mathbb{E}[T R_0/I],\quad X=1-z,\quad x=uX,\\
(1+\alpha/x)\left(\frac{X+x}{1+x}\right)^2&=1+\alpha/\rho .
\end{aligned}\tag{S41}
$$

These are the output and input equations of Appendix E and the
density of W7. In the output equation of F1, its auxiliary
variables $t,a$ are respectively $\ell,t$ here. Its unit exponential
is $T/\ell$. In the input equation $q=1-\exp(-K'(z))$ with
$K'(z)=\log((1+\rho)/(1+x/X))$ by $x/X=u$.
The conditional click probability is $I$, with $\mathbb{E} I=p$ since
$\mathbb{E} E=1/(1+\ell)=e$. On a dark site use vacuum. On a click use the centered
state of W1. After a common phase rotation, it has the form

$$
\varpi=I^{-1}\left(\mathbb{E}_{\xi}|\xi\rangle\langle\xi|
-R_0|\xi_0\rangle\langle\xi_0|\right),
\quad \xi\sim\mathcal{CN}(-r_0\sqrt{uT},u),\quad
\xi_0=-(1+r_0)\sqrt{uT},\quad r_0=R_0/I .\tag{S42}
$$

Indeed $T=t|A_i|^2$, $M_i=A_i/I$ on a click and the displaced
thermal is the mixture of normalized coherent projectors against
the circular Gaussian of the displayed mean and complex variance.
Here the Fock basis is $|k\rangle$, $k\ge0$, with
$a_1|k\rangle=\sqrt k\,|k-1\rangle$ for positive $k$,
$a_1|0\rangle=0$, and
$|\xi\rangle=\exp(-|\xi|^2/2)\sum_{k\ge0}\xi^k|k\rangle/\sqrt{k!}$.
The circular Gaussian with mean $\mu$ and variance $u$ has density
$(\pi u)^{-1}\exp(-|\xi-\mu|^2/u)$ in the complex plane.
Taking the centered mixture at $\mu=0$ gives the geometric
thermal weights $u^k/(1+u)^{k+1}$ by angular integration and
$\int_0^\infty s^k\exp(-s)\,ds=k!$. Translating the amplitudes
displaces the state. The two means of W1,
$\sqrt a(A_i-M_i)$ and $-\sqrt a M_i$, give the two amplitudes
in (S42) after rotating $A_i$ to be nonnegative.
We use positivity and trace one from W1.

For $b>0$ let $\mathsf{D}(b,n)=(b+n)\log(b+n)-b\log b-n\log n$,
with $0\log0=0$. The entropy and rate conventions of W7 and
Appendix B give

$$
F_{\rm pl}(n)=\tfrac12\mathsf{D}(\alpha,n)+\mathsf{D}(p,n)-\mathsf{D}(1,n),\qquad
I_b(y)=2\mathsf{D}(b,x)-\mathsf{D}(b,x-y)-\mathsf{D}(b,x+y).
$$

Write $F_c$ for $F_{\rm pl}$ up to its inflection point $x_*$ and
its tangent there for $n\ge x_*$. W7 supplies $0<x<x_*$
and $F_{\rm pl}''(x)<0$. For clarity,
$n F_{\rm pl}''(n)=1/(1+n)-\alpha/(2(\alpha+n))-p/(p+n)$.
Multiplying by $2(1+n)(\alpha+n)(p+n)$ gives a quadratic with
negative constant $-\alpha p$ and leading coefficient
$2-\alpha-2p=(2-\alpha(1+\rho))/(1+\rho)>0$.
Thus the sign changes just once on the positive axis,
$F_c$ is concave and $F_c\le F_{\rm pl}$.

For the two color annihilators $a_1,a_2$, let
$N_{\rm col}=a_1^\dagger a_1+a_2^\dagger a_2$,
$H_\varphi=(\exp(i\varphi)a_1^\dagger a_2+ \exp(-i\varphi)a_2^\dagger a_1)/2$ and

$$
G=\max_\varphi \mathbb{E}\log\operatorname{tr}\left(\varpi^{\otimes2}
\exp(\Delta N_{\rm col}+\sigma H_\varphi)\right).
$$

Here the expectation includes the bit and the field, and the phase
is common to the sites.

In this notation the strict inequality in (J1)
takes the following form.

For each $0<y\le x$ there exist finite $\Delta\in\mathbb R$,
$\sigma\ge0$ with $a\exp(\Delta+\sigma/2)<1$ such that

$$
F_c(x-y)+F_c(x+y)-2F_{\rm pl}(x)+I_p(y)+G-2x\Delta-y\sigma<0 .\tag{S43}
$$

This is membership in $\mathcal O$.

◦ `sm_spin.tex:sec:trial (S10.4), eq:trial (S44), eq:alternatives (S45), eq:clicktrace (S46) / lines 196--317`

#### S10.4  Two bounds and the exact trace

Let $v=y/x$, $P=x/(1+x)$, $k_0=x/(p+x)$, $w=x/(\alpha+x)$.
Use

$$
s_\pm=\exp(\Delta\pm\sigma/2)
=\frac{\sqrt{(1\pm v)(1\pm wv)}}{1\pm Pv},
\qquad D=1-P^2v^2.\tag{S44}
$$

Since $P\le w<1$, comparison of the two factors under each
root with $1\pm Pv$ gives $s_+\ge1\ge s_-\ge0$.
For $v<1$ use the half-sum of the logarithms for $\Delta$ and
their difference for $\sigma$. We verify below that
$g_+=u(s_+-1)<1$, equivalent to $as_+<1$.
At $v=1$ initially put $s_-=0$.

Define $f(r)=(1+r)\log(1+r)-r$ and $b_c(r)=f(r)-f(cr)/c$.
Subtracting the value and the linear term at $x$ from
$\mathsf{D}(b,x(1+r))$ leaves $-x b_{x/(x+b)}(r)$, by factoring $x+b$
and $x$ out of the two logarithms. The formula includes $r=-1$.
On using $F_{\rm pl}$ on both sides, the $\mathsf{D}(p,\cdot)$ terms
cancel against $I_p$, leaving $x\sum_\pm(b_P(\pm v)-b_w(\pm v)/2)$.
Using the tangent at $x$ on the plus side instead removes the
entire nonlinear contribution of $F_{\rm pl}$ there, leaving
$x b_{k_0}(v)$ on that side. Both are upper bounds by the shape
proved above. The cost of the trial is
$-x\sum_\pm (1\pm v)\log s_\pm$.
For $r=\pm v$, after adding the corresponding cost to the first
choice and dividing by $x$, the coefficients of
$\log(1+r),\log(1+Pr),\log(1+wr)$ are respectively
$0,-1/x,\alpha/(2x)$. Thus the two upper bounds are

$$
\begin{aligned}
Q&=G-\log D+\tfrac\alpha2\log(1-w^2v^2),\\
Q_{\rm tan}&=Q+x[b_{k_0}(v)-b_P(v)+b_w(v)/2].
\end{aligned}\tag{S45}
$$

We will certify strict negativity of one of these bounds after
multiplication by $D/(at^2ev^2)>0$.

The phase maximum is attained at zero. To prove this, set
$b=(s_++s_-)/2$ and $d'=(s_+-s_-)/2$.
On each total-number $n$ subspace, identified with the symmetric
power of $\mathbb C^2$ by normalized occupation vectors, the
operator $\Delta N_{\rm col}+\sigma H_\varphi$ is the sum over
the $n$ factors of the matrix with diagonal $\Delta$ and
off-diagonals $(\sigma/2)\exp(\pm i\varphi)$. Indeed the term
changing one particle from color two to one has coefficient
$\sqrt{(n_1+1)n_2}$ before the scalar multiplier, by the occupation
normalizations. The summands commute. Exponentiating therefore gives
the symmetric power of the matrix $M$ with diagonal $b$ and
off-diagonals $d'\exp(\pm i\varphi)$, also defined by continuity
when $s_-=0$. For positive $s_-$ each block is bounded below by
$s_-^n$ times the identity, giving a lower trace bound by Jensen
when the mean number is bounded.
In the unnormalized two-mode coherent kernel, summing
$(\bar z^T M z')^n/n!$ gives $\exp(\bar z^T M z')$.
Expand both cross factors. A monomial
$\bar z_1^i(z'_1)^j\exp(b\bar z_1 z'_1)$ is the kernel of
$(a_1^\dagger)^i b^{N_1} a_1^j$ by the annihilation eigenvalue
identity, and the other color has the reversed powers.
At powers $i,j$ the trace coefficient of
$(d')^{i+j}\exp(\mathrm{i}(i-j)\varphi)/(i!j!)$ (with the imaginary unit
in the exponential) is

$$
\left|\operatorname{tr}\big(\varpi (a_1^\dagger)^i b^{N_1}a_1^j\big)\right|^2 .
$$

The two traces are conjugate by adjunction. If $D_i$ denotes the
trace inside the modulus for $i=j$, Cauchy–Schwarz bounds the
coefficient by $D_iD_j$. Summing the resulting majorant gives
$(\operatorname{tr}\varpi (b+d')^{N_1})^2$ by the binomial expansion on each
number vector. These expansions can first be made with both single-site
states compressed to finite number cutoff. The same sums bound the
tails by convergence of the exponential moments, or one can pass
on total-number subspaces where the norm is at most $s_+^{N_{\rm col}}$.
Indeed for $s\ge1$, $as<1$, Gaussian integration and the positive
subtraction in (S42) give

$$
\operatorname{tr}\varpi s^{N_1}\le
\frac{\exp((s-1)r_0^2 uT/(1-u(s-1)))}{I(1-u(s-1))}.
$$

This is uniformly bounded in $T$ at a fixed strict margin since
$I\ge a>0$ and $T\exp(-2T)$ is bounded. Thus the expansion converges
absolutely and its value at zero phase is maximal site by site.
It also gives a lower bound at this phase from the $i=j=0$
term, $(\operatorname{tr}\varpi b^{N_1})^2\ge 2^{-2\operatorname{tr}\varpi N_1}$ since $b\ge1/2$.
The mean number is uniformly bounded by the same moment estimate
at any $1<s<1/a$. These bounds justify continuity of the expected
log at $s_-=0$ by domination. At $v=1$ the cost of $\log s_-$
has coefficient zero, and $r\log r\to0$ at zero in the entropy
calculation. After proving strictness there, keep $s_+$ fixed and
take $s_->0$ small enough to retain it. This proves the finite-tilt
assertion at the endpoint.

For the maximizing phase put

$$
\begin{aligned}
g_\pm&=u(s_\pm-1),\quad h=1-g_+,\quad l=1-g_-,\quad
\mathcal U=(h+l)/2,\quad j=hl/\mathcal U,\quad b=r_0g_+/h,\\
S&=2Tr_0^2g_+/h,\quad L=T[1-j(1-b)^2],\quad
K'=2T[1-h(1-b)^2].
\end{aligned}
$$

In this calculation $b$ is the row scalar and $K'$ is the displayed exponent. For two normalized coherent
projectors in the sum and difference coordinates, the kernel is
$\exp((g_+|\xi_+|^2+g_-|\xi_-|^2)/u)$.
The continuous Gaussian coordinates have means
$-\sqrt{2uT}r_0,0$ and variances $u,u$. Completing the two squares
multiplies their integral by $\exp(S)/(hl)$, divides the first
mean by $h$ and changes the variances to $u/h,u/l$.
Thus a single original coordinate has new mean
$-r_0\sqrt{uT}/h$ and variance $u/j$.
Fixing one coordinate at the atom in place of its integration
multiplies the tilted integral by the tilted marginal density
divided by the original density there, namely $j\exp L$.
For both atoms the difference coordinate is zero, and the joint
density ratio is $hl\exp K'$. Inclusion and exclusion, with the
dark trace equal to one, gives

$$
\begin{aligned}
\operatorname{tr}_{\rm click}&=\frac{\exp S}{hl} f_0,\qquad
f_0=\frac{1-2R_0 j\exp L+R_0^2hl\exp K'}{I^2}>0,\\
G&=-p\log(hl)+\mathbb{E}[I(S+\log f_0)] .
\end{aligned}\tag{S46}
$$

◦ `sm_spin.tex:sec:cancel (S10.5), w3:scalars (S47), w3:roots (S48), w3:geom (S49), w3:rowdefs (S50), eq:row (S51), eq:maincert (S52), eq:smallt (S53), w3:diff (S54), w3:increment (S55), eq:certtangent (S56), w3:zeta (S57), eq:certscaled (S58) / lines 318--538`

#### S10.5  Removing vanishing factors

Write $\langle A\rangle=\int_0^\infty A(Y)\exp(-Y)\,dY$.
Extracting one $E$ gives $\mathbb{E}[E A(T)]=e\langle A(qY)\rangle$
by $1+1/\ell=1/q$. Henceforth in these integrals $T=qY$.
Use

$$
\chi=\max(a,q),\quad H=a/\chi,\quad K=q/\chi,\quad
\phi_i(b)=\sum_{n\ge0}\frac{b^n}{(n+i)!},\quad
L_i(b)=\int_0^1\frac{r^{i-1}}{1-rb}\,dr\quad(b<1).
$$

In particular $\phi_i(b)=\int_0^1\exp(rb)(1-r)^{i-1}\,dr/(i-1)!$
by integration of the series. Let

$$
\begin{aligned}
d_I&=\frac{\chi}{I}=\frac1{H+tKY\phi_1(-T)},\quad
m_0=H d_I,\quad \zeta=KYd_I=T/I,\\
M&=\langle Y d_I\rangle,\quad M_2=\langle YE d_I\rangle,\quad
Z=KM,\quad z=te Z,\\
B&=1-az,\quad F=1-(1+a)z/2,\quad P_0=X/B,\\
H_0&=\frac{M(H+tK)}{1+Ht e^2 M},\quad
H_1=\frac{H_0-1}t=\frac{M_2-(e+ae^2)M}{\chi(1+Ht e^2 M)},\\
W&=\frac{2H_0 F}{B^2},\quad R=W/2-Z/B,\quad
P=aP_0=1-t/B,\quad w=1-t^2eW .
\end{aligned}\tag{S47}
$$

Here $F$ is a scalar. The identity $I=a+tT\phi_1(-T)$
gives $d_I$, and $I+tE=1$ gives $M=\chi+tM_2$.
This and $\chi(H+tK)=p=1-te$ give the second $H_1$ formula.
For $w$, (S41) gives $w=P_0^2/(1+\alpha/\rho)$.
Use $\alpha=x(1-w)/w$ to obtain

$$
1-w=\frac{1-P_0^2}{1-x/\rho},\qquad
1-P_0^2=2tzF/B^2,\qquad
1-x/\rho=(q+ae z)/p .
$$

Substitution gives (S47). The identities involving physical parameters
apply on the physical set.

Subtract half the squared difference of the two roots from
their mean square in (S44). Rationalizing the difference
gives $1\pm(1+w)v/2-t^2ev^2c_\pm$ for the numerator, with

$$
\begin{aligned}
c_\pm&=\frac{t^2eW^2}{2(\sqrt{1\pm v}+\sqrt{1\pm wv})^2},\quad
G_t=1/B-te(W/2+vc_+),\quad G_m=1/B-te(W/2-vc_-),\\
g&=G_t/(1+Pv),\quad g_+=av g,\quad
g_-=-avG_m/(1-Pv),\quad E_p=G_t/H_+,\\
H_+&=h(1+Pv)=1+atev(R+vc_+),\qquad
l(1-Pv)=1-atev(R-vc_-).
\end{aligned}\tag{S48}
$$

Indeed $1/B-P_0=z/B$, giving the two expressions for the
denominators and $E_p=g/h$. We may bound $0\le c_-\le W/2$
since $1-wv\ge1-w=t^2eW$. Multiplying and averaging gives

$$
\begin{aligned}
U_1&=c_++c_--ate(R+vc_+)(R-vc_-),\quad
C_0=((1-Pv)c_++(1+Pv)c_-)/2,\\
N&=Dhl=1+atev^2U_1,\qquad
Y_c=D\mathcal U=1+atev^2(C_0-PR),\\
j&=N/Y_c,\qquad J=(C_0-PR-U_1)/Y_c,\qquad
1-j=atev^2 J .
\end{aligned}\tag{S49}
$$

The $N,J$ here have no count or spin meaning.

**One integration row.** Introduce the regular quantities

$$
\begin{aligned}
L_d&=((1-Pv)G_t+(1+Pv)G_m)/2,\quad
t_j=2DeJ,\quad t_1=2L_d^2/Y_c-G_tG_m,\\
X_j&=D(1+j)te vJ,\quad Z_h=v(aP_0^2+teU_1)-Ng,\quad b=R_0 m_0 v E_p,\\
L_b&=Te vJ+j\zeta E E_p(2-b),\qquad
K_b=2g(T+\zeta R_0(2-b)),\\
V&=2X_j+(1+R_0)Z_h+E_pR_0[D-m_0v(X_j+R_0Z_h)],\\
A_1&=E(t_1+2\zeta E_p V)-2t jD L_b^2\phi_2(L)+E N K_b^2\phi_2(K'),\\
A&=t_j(1-j\zeta)+m_0 A_1,\qquad
C=vA/D-2\zeta E E_p,\quad b_0=m_0 v t^2 E C .
\end{aligned}\tag{S50}
$$

Then $L=avtL_b$, $K'=avK_b$ by expanding $(1-b)^2$
and using $hE_p=g$. We claim

$$
\begin{aligned}
A&=\frac{D I}{at^2Ev^2}(f_0-1+S),\qquad b_0=f_0-1,\\
\frac{D\mathbb{E}[I(\log f_0+S)]}{at^2ev^2}
&=\left\langle A-m_0 D t^2 E C^2 L_2(-b_0)\right\rangle .
\end{aligned}\tag{S51}
$$

For verification, expand both exponentials in $DI^2(f_0-1)$
as $1+u'+(u')^2\phi_2(u')$. Divide all contributions including
$DI^2 S$ by $Iat^2Ev^2$.
The constant terms before division are

$$
D\{2R_0 I(1-j)+R_0^2[(g_+-g_-)^2/(2\mathcal U)+g_+g_-]\},
$$

since $hl-1+2(1-j)-g_+g_-=2(\mathcal U^2-hl)/\mathcal U$.
Since $D(g_+-g_-)=2avL_d$, this gives $t_j+m_0 E t_1$.
The part $-2DR_0jT(1-j)$ of the linear terms gives $-t_j j\zeta$.
The remaining linear terms, including $DI^2 S$, before division
are $2T R_0^2 av E_p/I$ times

$$
-Dj^2(2-b)+Nh I+NhR_0(2-b)+DI
=-2D(j^2-1)+(1+R_0)(Nh-D)+b(Dj^2-R_0Nh).
$$

Using $D(j^2-1)=-avX_j$, $Nh-D=av Z_h$ and $m_0 I=a$
makes the last expression $av V$. The two quadratic remainders
are $-2DR_0j(avtL_b)^2\phi_2(L)$ and
$R_0^2 N(avK_b)^2\phi_2(K')$. This proves the formula for $A$.
Solving for $f_0-1$ and inserting $S$ gives $b_0$. Finally
$\log(1+b_0)=b_0-b_0^2 L_2(-b_0)$ since $b_0>-1$, and
extracting $E$ gives (S51). The correction being
subtracted is nonnegative on every integration segment.

**Outside the integral.** Before scaling, the part of $Q$ outside the row is
$-p\log N-te\log D+(\alpha/2)\log(1-w^2v^2)$.
Put $A_0=(Pv)^2$, $A_w=(wv)^2$. Using $\alpha=x(1-w)/w$
and $-\log(1-b)=bL_1(b)$ gives the scaled expression

$$
-p\frac{DU_1}{t} L_1(1-N)
+\frac{D}{t}\left[aP_0^2 L_1(A_0)-\frac{XWw}2 L_1(A_w)\right].\tag{S52}
$$

In the first prefactor alone we may omit $D(c_++c_-)/t\ge0$
for an upper bound. With regular roots, $t$ can first be canceled
in $c_\pm/t$. For the last $L_1$ any lower argument in $[0,A_w]$
suffices. An alternative for the entire second term is

$$
\begin{aligned}
&\frac X{B^2}[-1+z/2+F(teW-H_1 w)]D L_1(A_0)\\
&\quad -\frac{XWw}2 (w+P)(1/B-teW)v^2D L_1[A_0,A_w] ,
\end{aligned}\tag{S53}
$$

where brackets with two entries denote the first divided difference,
the derivative for coincident arguments. Collect $L_1(A_0)$
using $aX-F=t(-1+z/2)$ and $1-H_0w=t(teW-H_1w)$.
For the difference use $w-P=t(1/B-teW)\ge0$.
On $[0,1)$ the integral definitions show that
$(1-b)L_1(b)$ decreases from one to zero and
$H_*(b)=(1-b)L_1'(b)=L_1(b)-L_2(b)$ increases from $1/2$ to one.
For the latter equality differentiate $bL_1(b)$ and use
$bL_2(b)=L_1(b)-1$. The endpoint limits follow by bounded
convergence. Thus, integrating $L_1'$ along the segment,

$$
D L_1[A_0,A_w]\ge H_*(A_0)L_1((A_w-A_0)/D)\ge H_*(A_0).\tag{S54}
$$

Only a lower bound is needed in this term. Each scalar lower
endpoint substituted for either positive factor in the product
in (S54) is first clamped below at zero. Thus the
product is a lower bound even with coarse enclosures.

**Optional tangent.** Let $h_f(b)=f(b)/b^2=L_1(-b)-L_2(-b)$ by twice integrating
$f''(b)=1/(1+b)$, with removable values understood.
The scaled difference $Q_{\rm tan}-Q$ is

$$
\mathcal T=\frac{DX}{t^3e}
\left[P h_f(Pv)-k_0 h_f(k_0v)
+\tfrac12(h_f(v)-w h_f(wv))\right].\tag{S55}
$$

Define

$$
\begin{aligned}
B_0&=HX+t(H+tK),\quad l_p=(H+tK)/B_0,\quad k_0=HX/B_0,\\
\Lambda&=(k_0-P)/(t^2e)=HX/(BB_0),\\
C_c&=(W/2-\Lambda)/t=(1-z/2+F H_1-HXte/B_0)/B^2,\\
c_1&=1/B+l_p-teW,\qquad c_2=k_0/B+l_p-teW .
\end{aligned}
$$

Indeed $1-k_0=tl_p$, $HB=aB_0+Ht^2e$ and
$F=X+tz/2$. Also $t^3eC_c=(1-w)/2+P-k_0=-xF_{\rm pl}''(x)>0$.
For the list $\mathcal B=(1,w,P,k_0)$ we obtain

$$
\frac{\mathcal T}{DX}=\int_0^1(1-r)
\left[\frac{C_c}{(1+vr)(1+wvr)}
-\frac{\Lambda v r(c_1+c_2vr)}{\prod_{b\in\mathcal B}(1+bvr)}
\right]\,dr .
$$

In fact subtract the two fractions in each pair in
(S55) under the integral for $h_f$ and use
$(1+vr)(1+wvr)-(1+Pvr)(1+k_0vr)=tvr(c_1+c_2vr)$.
The reciprocal product has convex logarithm since
$-\log(1+bvr)$ is convex. It is therefore convex.
With $0\le c_*\le c_1+\min(0,c_2v)$, Jensen under the probability
density $6r(1-r)$ of mean $1/2$ gives

$$
\mathcal T\le DX\left[\frac{C_c}{2}
-\frac{\Lambda v c_*}{6\prod_{b\in\mathcal B}(1+bv/2)}\right].\tag{S56}
$$

**Separating a small ratio.** For $K=1$ and $J<0$ use

$$
1-j\zeta=m_0-\zeta[T\phi_2(-T)+a\phi_1(-T)-atev^2J].
$$

Indeed $I=a+tT\phi_1(-T)$ and $T\phi_2(-T)=1-\phi_1(-T)$.
For $T\ge0$,

$$
\begin{aligned}
\zeta&\le\frac{T}{1-\exp(-T)}\le1+T/2+T^2/12,\qquad
\zeta\le1+T,\qquad \zeta E\le1,\\
\langle\zeta\rangle&\le1+q/2+q^2/6\le2,\qquad
\langle\zeta T\phi_2(-T)\rangle\le q/2+q^2/6 .
\end{aligned}\tag{S57}
$$

The quadratic bound follows since the coefficients through degree
two in $(1-T/2+T^2/12)(\exp T-1)-T$ vanish and the others are
$(n-3)(n-4)/(12n!)$. The linear bounds follow from
$\exp T\ge1+T$. Use
$\zeta T\phi_2(-T)\le T/(1-\exp(-T))-1$ and integrate
$\langle Y\rangle=1$, $\langle Y^2\rangle=2$ for the last two.
As $-t_j>0$, $a=Hq$ and $p=q(H+t)$, this gives

$$
\begin{aligned}
\frac{D Q}{at^2ev^2}
&\le q C_q+\langle m_0 C_m\rangle-\frac{DXWw}{2t}L_1(A_w),\\
C_q&=-(H+t)\frac{DU_1}{t}L_1(1-N)
+\frac{H P_0^2}{t}D L_1(A_0)
-t_j(1/2+q/6+2H(1-J)),\\
C_m&=t_j+A_1-Dt^2 E C^2 L_2(-b_0).
\end{aligned}\tag{S58}
$$

We can drop the last term of the upper bound or replace its
$L_1$ factor by a lower bound. In $C_m$ the $C$ still uses the
full $A$, and $m_0$ is applied once outside $C_m$.

◦ `sm_spin.tex:sec:cover (S10.6), w3:corner (S59) / lines 539--589`

#### S10.6  Domain and the corner

Use ordinary coordinates $(a,K,s)$ for $H=1$ and $(q,H,s)$ for
$K=1$, where $s=\sqrt{1-v}$. The unit cubes are sufficient because
$0<a,q<1$ and $0<v\le1$. The following domains include extra faces.

• Group 0 has $H=1$ and either $K\ge1/64$ or $s\le63/64$.
The complementary corner lies in $K\le1/64,\ v\le1/32$ since
$1-(63/64)^2=127/4096$.

• Groups 1 and 2 have $K=1$ and respectively
$H\in[1/64,1]$ and $H\in[2^{-68},1/64]$.

• The analytic end requires $K=1$ and $0<H\le2^{-68}$.
The proof below extends it through $H=2^{-60}$.

The chart seam is $H=K=1$ with the same $\chi$ on both charts.
The ordinary tests enclose upper bounds for physical points only.
Thus an enclosure may use known physical signs, even if its
box meets a singular face.

For $H=1$ extend in $(a,K,v)$ to
$[0,1]\times[0,1/64]\times[0,1/32]$ using $q=aK$,
$m_0=(1+tKY\phi_1(-T))^{-1}$, $\zeta=KYm_0$.
Use the second expression for $H_1$ at large $a$ and
$(H_0-1)/t$ at small $a$. Form the function

$$
\begin{aligned}
\mathcal C={}&-p(DU_1/t)L_1(1-N)
+\frac X{B^2}[-1+z/2+F(teW-H_1w)]D L_1(A_0)\\
&+ DX\left(\frac{C_c}2-\frac{7\Lambda v c_1}{48(1+v/2)^4}\right)
+\langle A\rangle .
\end{aligned}\tag{S59}
$$

Here $U_1/t$ is evaluated by canceling $t$ in the two root
terms. Provided $c_1>0$ and $c_1/8+c_2v>0$, the Jensen bound
applies with $c_*=7c_1/8$. Enlarging the product to $(1+v/2)^4$,
omitting the divided difference and omitting the loss in
(S51) can only increase the bound at physical points.
Only the explicit function (S59) will be differentiated.
At $K=v=0$, $M=M_2=1$, $X=B=1$, $W=2/(1+t)$,
$H_1=-1/(1+t)$, $k_0=1/(1+t)$ and $C_c=0$.
Then $G_t=G_m=1/(1+t)$, $C_0=t^2/(2(1+t)^2)$,
$U_1=t(2t-1)/(1+t)^2$ and $J=C_0-a/(1+t)-U_1$.
Thus $A=2J+1/(1+t)^2$. Substitution gives

$$
\mathcal C(a,0,0)
=-a(2t-1)/(1+t)^2-1+2t/(1+t)+w/(1+t)+A=0
$$

after $a=1-t$, $w=1-2t^2/(1+t)$. Strict negativity of both
partials in $K,v$ on this entire box therefore suffices, by
integration first in $K$ and then in $v$. This uses no physicality
assumption at intermediate points. The derivative certification and
domination at infinity are given below.

◦ `sm_spin.tex:sec:verythin (S10.7), w3:cqbound (S60), eq:rough (S61), w3:negative (S62), w3:comparison (S63) / lines 590--857`

#### S10.7  Analytic end of the second chart

Here we prove the strict sign for $0<H=a/q\le 2^{-60}$.
In particular there are eight full dyadic bands of overlap with
group 2. All decimal bounds in this argument denote exact rationals.
Put $L_H=2+\log(1/H)$ and $\delta_H=H L_H$. We have
$0<a\le H<10^{-18}$ and $\delta_H<4\cdot10^{-17}$, by monotonicity
of $H L_H$ and $\log 2<0.7$ (the exponential series through
degree three suffices).

**Uniform geometry.** Since $I\le a+T$, $\zeta\ge Y/(H+Y)$. On $(0,H)$, $(H,1)$
and $(1,\infty)$ the integral of the deficit $H/(H+Y)$ against
$\exp(-Y)$ is at most $H$, $H\log(1/H)$ and $H$ respectively.
Using (S57),

$$
1-\delta_H\le M=\langle\zeta\rangle\le1+q/2+q^2/6\le5/3,
\quad q/2\le X=1-teM\le2q+\delta_H,\qquad w\le (X/B)^2.
$$

For the lower bound on $X$, multiply the upper bound on $M$ by
$1-q$. For the upper bound, $1-te=q+ae\le2q$.
Here $t\le B\le1$, $t/2\le F\le1$ and $H+t=1+He$.
Since $H_0=M(1+He)/(1+Hez)$, we have
$0\le H_0-M\le (5/3)He$. Thus

$$
.99<W<3.4,\qquad |R|\le 2e .
$$

Indeed $R=((H_0-M)F+M(F-B))/B^2$, $F-B=-tz/2$ and
$z\le 5e/3$. In (S48) the squared root sums lie between
$1-w$ and respectively $8,4$. Consequently

$$
0\le c_\pm\le W/2,\qquad c_++c_-\ge3t^2eW^2/16,\qquad
0\le G_t,G_m\le1/B<1.01 .
$$

The lower bounds on $G_t,G_m$ follow from the signs of $s_\pm-1$,
and $vc_-\le W/2$ gives the upper bound on $G_m$.
In particular $0\le g_+<2a<1$, $0\le g,E_p<1.01$,
$P\le 2a$ and $D\ge1-4a^2$. The product subtracted in $U_1$
has absolute value at most $14ae$ because $(2+1.7)^2<14$.
Equations (S49) give

$$
.17e<U_1<4,\quad |N-1|\le4a,\quad |Y_c-1|\le2a .
$$

To control $J$ even when $e$ is small, write

$$
Y_c(2J+U_1)=2C_0-U_1-2PR+(Y_c-1)U_1 .
$$

The first difference costs at most $14ae+2a(U_1+14ae)$
by the expression for $2C_0$, and $2|PR|\le8ae$. Hence

$$
|2J+U_1|\le30a(e+U_1),\quad -3<J<0,\quad
|1-j|\le3a,\quad |t_j+eU_1|\le200a .
$$

Here $30a(e+U_1)<U_1$ gives the sign, and $t_j=2DeJ$ gives
the last bound.

Use (S58). Since $N\ge1$,
$L_1(1-N)\ge1/N\ge1-4a$. The first term of $C_q$ is at most
$-U_1+20a$ by $D\ge1-4a^2$ and $(H+t)/t\ge1$.
The second is at most $2H$ by $P_0\le1$ and $D L_1(A_0)\le1$.
The last is bounded by $(eU_1+200a)(2/3+8H)$.
In particular

$$
C_q\le-U_1/3+400H\le
\begin{cases}
-.05 & (q\le10^{-4}),\\
-.0005 & (10^{-4}<q\le .99),\\
400H & (q>.99).
\end{cases}\tag{S60}
$$

When $q>.99$ keep the last term outside the integral in
(S58). It is below $-.2$ since
$X\ge q/2$, $w=1-t^2eW>.96$, $W>.99$, $D>.999$ and
$L_1(A_w)\ge1$.

**Rough integral bounds.** We will use

$$
|t_j+A_1|\le 10^3(1+T)^2\exp(T/10),\qquad
\left\langle m_0(1+T)^2\exp(T/10)\right\rangle\le100\delta_H.\tag{S61}
$$

Indeed $|L_d|\le1.01$ by convex combination, so $|t_1|<4$.
The formulas give $|Z_h|\le6$, $|X_j|\le7$, $0\le b\le1.01$,
$|V|\le14+12+1.01(1+7+6)<41$.
Using $\zeta E\le1$ gives $|L_b|\le3T+2.1$ and
$|K_b|\le2.02(T+2)$. Both are at most $5(1+T)$, so at either
exponent $\phi_2\le\exp(5a(1+T))/2\le2\exp(T/10)$.
The first constant in (S61) therefore dominates
$6+4+2(1.01)41+(2.02+1.01)25\cdot2$.
For the second, $m_0\le\min(1,H(1+T)/Y)$ by (S57).
The ranges $Y\le H$ and $H<Y\le1$ cost at most $5H$ and
$10H\log(1/H)$ since $T\le Y$. Above one bound by $H$ times
$\int_0^\infty(1+Y)^3\exp(-.9Y)\,dY<24$, by expanding the cube
and using $i!/(.9)^{i+1}$ for each moment.
Since $C_m\le t_j+A_1$, the positive error is at most
$10^5\delta_H<4\cdot10^{-12}$. This proves strictness for
$q\ge10^{-4}$ by (S60) and the restored term when
$q>.99$.

**A negative row at the reference point.** For $q<10^{-4}$ and $T\le1$ keep $n=m_0$ and $v$ fixed.
We define a reference by substituting into the regular formulas
(S48)–(S50). This avoids taking a physical
parameter limit with $n$ independent. Set

$$
\begin{gathered}
a=q=T=P=w=0,\quad t=e=B=D=W=E=R_0=1,\\
\zeta=1-n,\quad N=Y_c=j=H_+=1.
\end{gathered}
$$

Denote a reference value by a superscript $\circ$.
Set $b_*=\sqrt{1+v}-1$, $d_*=1-\sqrt{1-v}$ and
$g_*=b_*/v$. The root formulas give
$vG_t^\circ=b_*$, $vG_m^\circ=d_*$,
$U_1^\circ=(d_*-b_*)/v^2$, $J^\circ=-U_1^\circ/2$ and
$E_p^\circ=g^\circ=g_*$. The identity
$2(d_*-b_*)=b_*^2+d_*^2$ gives
$t_1^\circ=U_1^\circ=-t_j^\circ$. Then

$$
X_j^\circ+Z_h^\circ=-g_*,\quad V^\circ=g_*(nb_*-1),\quad
L_b^\circ=(1-n)g_*(2-nb_*),\quad K_b^\circ=2L_b^\circ .
$$

With $\phi_2(0)=1/2$, this yields

$$
\begin{aligned}
S_*&=t_j^\circ+A_1^\circ
=(1-n)g_*^2[2(nb_*-1)+(1-n)(2-nb_*)^2],\\
A^\circ&=nS_*,\qquad b_0^\circ=n v C^\circ
=n^2v^2 S_*-2n(1-n)b_*=-b_*n(1-n)\Omega,\\
\Omega&=2+2b_*n(2n-1)(1-b_*n)-b_*^3 n^3(1-n).
\end{aligned}
$$

For comparison with the polynomial form in the manuscript,
$1+b_0^\circ=n^2+2n(1+b_*)(1-n)(1-b_*n)^2 +(1-n)^2(1-b_*n)^4$, by multiplication.
We have $0\le b_*\le1/2$,
$2(1-b_*n)\le\Omega\le3$. For the lower bound put $u'=b_* n$.
Then $\Omega-2(1-u')=4u'n(1-u')+2(u')^2-(u')^3(1-n)\ge0$.
It follows that $1+b_0^\circ\ge5/8$ and $-3/2\le C^\circ\le0$.

Write $\mathcal L(C,\kappa)=C^2 L_2(-\kappa C)$,
$\kappa=nv t^2E$, and $d_0=Dt^2E$, so
$C_m=t_j+A_1-d_0\mathcal L(C,\kappa)$.
Since $L_2(-b_0^\circ)\ge1/2$,

$$
n^2 v^2 C_m^\circ\le n^2 v^2(S_*-(C^\circ)^2/2)
= b_* n(1-n)
\left[2-\Omega-\tfrac12 b_* n(1-n)\Omega^2\right].
$$

Replace $\Omega^2$ by $4(1-b_*n)^2$ in this upper bound.
Expanding the other $\Omega$ reduces the bracket to at most

$$
-b_* n^2\left[2(1-b_*n)(1-b_*(1-n))-b_*^2n(1-n)\right]
\le -.4 b_* n^2 ,
$$

because the bracket on this line is at least $1/2-1/16$.
Consequently

$$
C_m^\circ\le S_*-(C^\circ)^2/2\le-.06 n(1-n)\tag{S62}
$$

by $b_*/v=1/(1+\sqrt{1+v})\ge.4$. The inequality extends by
continuity at $n=0$ or $v=0$.

**Uniform perturbation at fixed $n,v$.** Let $\theta=q+T+w$. The following estimates apply to the whole
range $q<10^{-4},\ T\le1$. We give details since a bound divided
by $1-v$ would not suffice.
Use $[U]$ to denote an upper bound for $|U-U^\circ|/\theta$,
and $\|U\|$ for an upper bound on both absolute values.
Add bounds on sums and use $[UV]\le[U]\|V\|+[V]\|U\|$.
Here $a\le10^{-18}\theta$, $w\le (2q+\delta_H)^2/t^2<10^{-6}$,
and $[e],[E]\le1$, $[R_0]\le2$.
Since $1-n=t\zeta\phi_1(-T)$, we have
$|\zeta-(1-n)|\le2(a+T/2)$ by the integral for $\phi_1$.
We may take $[\zeta]\le 3$.
The quantities $P,1/B,N,Y_c,j,D,H_+,t,1/Y_c,1/D$
have change bounds below $10^{-14}$ by the geometry above.
Also $a P_0^2\le a$.

First, $[W]\le3$ from $W=(1-w)/(t^2e)$.
The sum of roots in either $c_\pm$ is at least $.999$ and changes
by at most $w$ since $|\sqrt{1\pm wv}-1|\le w$.
Its inverse square changes by at most $3w$. The numerator
$t^2eW^2=(1-w)W$ has change bound $4$, so $[c_\pm]\le10$.
Thus $[U_1]\le30$ by the $14ae$ estimate, and $[J]\le20$ by
the estimate for $2J+U_1$. Applying the product rule for changes to
(S48) gives $[G_t],[G_m]\le20$ since
$[te]\le 2$ and $W/2+c_\pm\le3.4$.
Dividing by $1+Pv$ and $H_+$, or taking the weighted mean in
$L_d$, gives $[g],[E_p],[L_d]\le30$. In particular $[b]\le40$.
We list the remaining bounds with enough arithmetic to reproduce them.
The small additive allowances of one in the following estimates
dominate all terms with factors of change at most $10^{-14}$.

$$
\begin{aligned}
[t_j]&\le1+2(20+3)<60,\\
[t_1]&\le1+4(1.01)^2\cdot30+2(1.01)20<300,\\
[X_j]&\le1+2.01(20+2\cdot3)<100,\\
[Z_h]&\le1+30+2\cdot4+1.01\cdot30<100,\\
[L_b]&\le 1+3+1.01(3\cdot1.01\cdot2+2\cdot1.01\cdot2
+2\cdot30\cdot2+2\cdot1.01\cdot40)<300,\\
[K_b]&\le 2[30\cdot3+1.01(1+2(3+2\cdot2)+40)]<500,\\
[V]&\le1+200+200+12+33\cdot14+1.01(100+100+12)<2000 .
\end{aligned}
$$

For $L_b$ the term containing $T$ was compared directly with zero.
For $K_b$ we used $\zeta R_0\le1$. For $V$,
$[E_pR_0]\le33$ and $[R_0Z_h]\le100+12$.
Here $\|L_b\|\le6$, $\|K_b\|\le7$.
As $|L|,|K'|\le7a$, the integral defining $\phi_2$ gives values
at most one and changes from $1/2$ at most $14a$.
Thus, for $A_1$, the change bound is less than $10^5$, as seen by
summing

$$
4+2\cdot2\cdot1.01\cdot41+300
+2(3\cdot1.01\cdot41+2\cdot30\cdot41+2\cdot1.01\cdot2000)
$$

for the first product and
$2+2.02\cdot12\cdot300+1.01(49+14\cdot500)$ for the other two.
Using $\|1-j\zeta\|\le4$ gives $[A]\le2\cdot10^5$.
Then $\|A\|\le10^4$ from (S61) and the same bounds
on its summands, so $[C]\le3\cdot10^5$ from its two terms.

It remains to compare the loss. Keep the actual $0<\kappa\le nv$
throughout. We have $1+\kappa C=f_0>0$ and, since $C^\circ\le0$,
$1+\kappa C^\circ\ge 1+nv C^\circ\ge5/8$.
The function $\mathcal L=(\kappa C-\log(1+\kappa C))/\kappa^2$
is convex in $C$. In fact with $u'=(1+\kappa C)/(1+\kappa C^\circ)$,

$$
\begin{aligned}
\mathcal L(C,\kappa)-\mathcal L(C^\circ,\kappa)
-\frac{C^\circ(C-C^\circ)}{1+\kappa C^\circ}
= \frac{u'-1-\log u'}{\kappa^2}\ge0 .
\end{aligned}
$$

Since $|C^\circ|\le3/2$, the tangent slope has absolute value
at most $3$. Also $\mathcal L(C^\circ,\kappa)\ge(C^\circ)^2/2$
by the integral for $L_2$ at $-\kappa C^\circ\ge0$.
Thus with $0<d_0\le1$ and $(C^\circ)^2/2<2$ we get

$$
d_0\mathcal L(C,\kappa)\ge (C^\circ)^2/2
-3|C-C^\circ|-2(1-d_0).
$$

Here $1-d_0\le 4a^2+2a+T\le3\theta$.
Combining the change bounds and (S62) yields

$$
C_m\le -.06 m_0(1-m_0)+2\cdot10^6(q+T+w)\quad(T\le1).\tag{S63}
$$

**Integrating the comparison.** We have $w\le 8q^2+6\delta_H^2$ by
$w\le(2q+\delta_H)^2/t^2$ and
$(2q+\delta_H)^2\le6q^2+3\delta_H^2$.
By (S61) and $\langle m_0Y\rangle\le2H$,
the positive error from (S63) times $m_0$
is at most $2\cdot10^8\delta_H(3q+6\delta_H^2)$.
For $T>1$ use $m_0\le Hq(1+T)$ and the moment integral
less than $24$ above to add at most $24000Hq$.
On $H\le Y\le2H$ we have $a\le T\le2a$ and
$a+tT/(1+T)\le I\le a+T$. Hence $1/3\le m_0\le.51$ and
this interval has weight at least $.99H$.
The negative term after multiplication by $m_0$ contributes at most
$-.003H$ since $.06\cdot.99\cdot.49/9>.003$.
Using (S60), our final upper bound for $q<10^{-4}$ is

$$
-.05q-.003H+2\cdot10^8\delta_H(3q+6\delta_H^2)+24000Hq<0 .
$$

Indeed the positive coefficient of $q$ is less than $10^{-6}$ and
that of $H$ is at most $12\cdot10^8 H^2 L_H^3<10^{-20}$,
by monotonicity of $H^2 L_H^3$ and $2^{-120}44^3<10^{-30}$.
This completes the analytic proof including $v=1$ in the limiting
trial convention.

◦ `sm_spin.tex:sec:arith (S10.8), w3:product (S64) / lines 858--1001`

#### S10.8  Enclosure arithmetic

The accompanying code evaluates the enclosures in
Sec. S10.10 with two arithmetic implementations.
Both used Ubuntu 22.04.5 LTS, x86-64 (AMD EPYC 7302),
glibc 2.35, g++ 11.4.0, C++17, OpenMP and GMP 6.3.0 with
64-bit limbs. The optimization flags were `-O3`,
`-fopenmp`, `-fno-fast-math`,
`-ffp-contract=off` and `-fno-strict-aliasing`.
The first implementation used Arb real balls in FLINT 3.6.0
(distributed with python-flint 0.9.0), 128-bit working precision
and outward `mag` bounds. The second used separately
linked MPFR 4.2.2 with 160-bit directed endpoints. Both builds
had thread-local MPFR storage. The exact tiling check used Python
3.10.19 and the symbolic checks used Python 3.12.16 with SymPy 1.14.0.

Working precision specifies arithmetic operations. Wide enclosures
can have few accurate bits. The calculation assumes correct library
inclusions, integer arithmetic, compilation and execution, including
thread-local storage. Host elementary functions require no
correct-rounding hypothesis.

The input to each local calculation is a dyadic box. Finite machine
numbers used for endpoints are taken as their exact dyadic values
by `arb_set_d`. Floating estimates can choose work, including
a mesh, but cannot certify a sign. All domain guards used in a
deduction compare balls or rigorous endpoints. Domain failure requests
subdivision, except that failure of an optional improvement may
simply discard it. The recorded negative bound is itself checked
by converting it back to a ball and comparing it to the computed
upper endpoint. No sign comparison is delegated to a decimal
rendering.

**Models and products.** Use four normalized coordinates in $[-1,1]$, the first three for
the parameter box and the fourth for the current $Y$ segment.
For a coordinate interval $[l,r]$ enclose
$(r+l)/2+(r-l)\xi_i/2$ by ball operations. A model represents

$$
c+L+Q+\epsilon,\qquad |\epsilon|\le R ,
$$

where $L,Q$ are homogeneous of degrees one and two with ball
coefficients. For each fixed choice of the physical parameters
all coefficients used in integrating a segment can be chosen
jointly, independently of the fourth coordinate. Pointwise
errors may depend on all four coordinates. Write $\lambda,\eta$
for the sums of upper absolute coefficients of $L,Q$.
An enclosure of the range adds each diagonal term $b\xi_i^2$
as $b/2$ with additional radius $|b|/2$, and includes the other
nonconstant terms in the radius by absolute value. Absolute
values in radii always mean upper bounds.

Addition and subtraction use coefficient arithmetic and add radii.
For multiplication keep the convolution through total degree two.
For primed data on the second factor, the omitted part has radius at most

$$
(\eta+R)(\lambda'+\eta'+R')+\lambda(\eta'+R')
+|c|R'+|c'|R .\tag{S64}
$$

Indeed this charges $(Q+\epsilon)(L'+Q'+\epsilon')$,
$L(Q'+\epsilon')$ and the two constant times error terms.
The square uses this formula with identical arguments.
For a unary function let $b_0',b_1',b_2'$ enclose its value, first
derivative and half second derivative at $c$ and let $r_3$ bound
the absolute remainder divided by the cubed increment in absolute
value. Store

$$
b_0'+b_1'(L+Q)+b_2'L^2,\qquad
R_{\rm new}=|b_1'|R+|b_2'|h(2\lambda+h)+r_3(\lambda+h)^3,
\qquad h=\eta+R .
$$

This follows by expanding the two powers of $L+Q+\epsilon$.

**Elementary functions.** For a reciprocal with positive center and positive range of lower
endpoint $l$, take $r_3=1/(c^3 l)$ by the finite geometric identity.
For a positive square root take $3/(8c^{5/2})$. Indeed, setting
$r=\sqrt{x/c}$, the absolute quotient is
$(r+3)/(8c^{5/2}(r+1)^3)$ by factoring the polynomial in $r$,
and $r\ge0$. For the exponential use $\exp(u)/6$ with $u$ the
upper endpoint of the range, which includes the center.
All these constants are enclosed by the library.

For $L_i$ and $\phi_i$ use the definitions of Sec. S10.5.
The code needs $i=1,2$ for the former and $i=1,2,3$ for the latter.
If $|c|\le1/8$, evaluate the Taylor series about zero through degree
20 for $L_i$ and 12 for $\phi_i$ using Horner's rule, propagating
the three coefficients at $c$. For a step $P\mapsto bP+d$ at $b=c$
the triple $(p_0,p_1,p_2)$ becomes
$(cp_0+d,p_0+cp_1,p_1+cp_2)$.
Widen each result by $2^{-50}$. In fact the tails of the three
coefficients are bounded respectively by the sums, starting at
$n=21$ or $13$, of

$$
\frac{\binom n2\,8^{2-n}}{n+i},
\qquad
\frac{\binom n2\,8^{2-n}}{(n+i)!}.
$$

These second-coefficient bounds also cover the lower orders.
Each successive ratio is at most $(n+1)/(8(n-1))<1/4$,
and $4/3$ times either first term for $i=1$ is below $2^{-50}$.
For larger arguments, start with $-\log(1-c)$ or $\exp(c)$
and the two normalized derivatives. Subtract the successive
constant terms and divide by the variable. Coefficients of the
quotient of $(p_0,p_1,p_2)$ by the variable are
$u=p_0/c$, $v'=(p_1-u)/c$, $(p_2-v')/c$. Center division
requires exclusion of zero. The library supplies $\log(1+x)$,
$\exp(x)$ and $\sqrt{x}$ directly.

The cubic remainder coefficient of $L_i$ is bounded by its second
coefficient at $c$ divided by $1-u$, where $u<1$ is the range
upper endpoint. Expand $1/(1-rx)$ about $x=c$ with exact
geometric remainder. The extra factor over the second coefficient
under the integral is $r/(1-rx)\le 1/(1-u)$.
For $\phi_i$ the integral with the exponential gives
$r_3\le\max(1,\exp u)/(i+3)!$ by integrating
$r^3(1-r)^{i-1}/(6(i-1)!)$. For $i=3$ the code may use the
larger $i=2$ bound.
In the corner, propagate both derivatives by the ordinary product
and chain rules on models. The two less immediate rules are
$L_1'=1/(1-b)-L_2$ and $\phi_i'=\phi_i-i\phi_{i+1}$,
from $bL_1(b)=-\log(1-b)$ and the exponential integral.
One differentiates the smooth expression, never a sign choice
or an error radius.

**Integration.** In each segment include the length $r-l$ and the weight
$\exp(-Y)$ in the row. In zero-based order the model slots are
four linear terms, four squares, then the products $01,02,03,12,13,23$.
Averaging over the fourth coordinate kills slots $3,10,12,13$
and replaces slot $7$ by one third of its coefficient added to
the constant term. Keep the full error. The result is independent
of the fourth coordinate and can be used in all later segments.
This procedure is valid because the product and unary rules
construct a common polynomial for each whole segment. In particular
a bound on $d_I$ varying with $Y$ is implemented by a fixed
midpoint and a pointwise error. It is never substituted as a
polynomial coefficient free to change with $Y$.
The loop starts at zero and takes the previous right endpoint as
the next left endpoint. It requires strict progress, checks the
stop value exactly and uses the same stored segments for the
preliminary and final sums. This proves coverage of the finite
integrals for any mesh the program selects.

◦ `sm_spin.tex:w3:tails (S10.9), w3:tailtest (S65) / lines 1002--1095`

#### S10.9  Infinite tails and differentiation

Here the tails of the two preliminary integrals have to be bounded
in absolute value. On $H=1$ their unweighted rows are bounded by $Y$
since $d_I\le1$. On $K=1$ use $Y d_I=\zeta\le1+Y$.
On the corner, $|\partial_K E|\le Y$ and
$|\partial_K m_0|\le Y$ since
$\partial_K(KY\phi_1(-aKY))=Y\exp(-aKY)$, including $a=0$.
The $v$ derivatives vanish. Thus $4(1+Y)^3$ covers the corner
preliminary values and derivatives. The ordinary and corner
cutoffs are respectively $160$ and $224$, and the preliminary
allowance is $2^{-150}$ for each value and each derivative.

For the final ordinary tail, delete the log loss and the term in
$\phi_2(L)$, both nonpositive. The following bounds are checked
on the parameter box,

$$
g_+<3/4,\quad 1/2<j<3,\quad |E_p|,|g|,|N|<3,\quad
|J|<4,\quad |t_1|<30,\quad |Z_h|<8,\quad |X_j|<12.
$$

At physical points $0\le b\le3$ since $g_+\ge0$ and $h>0$.
Then $\zeta R_0\le1$, $|K_b|\le6(T+2)$,
$K'\le1.5T+3$ and

$$
\exp(-Y)E\phi_2(K')\le\tfrac12\exp(3-Y/2).
$$

Also $|V|\le24+16+3(1+12+8)=103$.
Thus a weighted upper bound on either $A$ or $t_j+A_1$
is $10^4(1+Y)^2\exp(-Y/2)$, since
$8(1+3)+30+6\cdot103+3\cdot144\cdot27/2<10^4$.
On the extracted branch multiply this by $m_0\le2H$ for $Y\ge160$.
The final allowance $2^{-45}$, multiplied by an upper bound on $H$
on the extracted branch, is used only as an upper error.

For the corner all bounds are on the full box. The checked
$t_j,t_1,j,J,E_p,g,G_t,G_m,N,Z_h,X_j$ are below 10
in modulus with both partials below 100 in modulus.
Write $U=1+Y$ and use a prime for either partial.
Here $T\le Y/64$, $|T'|\le Y$, $m_0,E,R_0\le1$ with derivatives
bounded by $Y$. We have $\zeta=KY m_0$, $|\zeta'|\le U^2$ and
$\zeta E\le1$ also on the boundary, by continuity.
Further $0\le M\le1$ and $|M'|\le2$ from the preliminary integrals,
so $0\le z\le1/64$, $|z'|\le2$. Thus $0\le P\le1$,
$|P'|\le3$ by $P=a(1-z)/(1-az)$, and $|D|\le1$, $|D'|\le1$.
We get $|b|\le10/32$, $|b'|\le15U$ and
$|(\zeta E)'|,|(\zeta R_0)'|\le2U^2$.
Consequently $|L|,|K'|\le8+Y/64$ by

$$
|L_b|\le 10T/32+100(2+10/32),\qquad
|K_b|\le20(T+2+10/32).
$$

Here and below $K'$ without a differentiation operator denotes the
exponent in (S46).

For more detail put $\|f\|_\diamond=|f|+\max_i|\partial_i f|$ for a
generic row function, with $i=K,v$. This norm is submultiplicative.
The two factorizations above give
$\|L_b\|_\diamond,\|K_b\|_\diamond\le10^4U^2$.
Indeed the derivative of $Te vJ$ costs at most
$(10+10+10+100)U$, that of $j E_p(\zeta E)(2-b)$ at most
$6000+600U^2+1500U$, and that of $K_b$ at most
$200(Y+3)+20(Y+6U^2+15U)$.
Each $\phi_2$ factor has norm at most
$3\cdot10^4 U^2\exp(8+Y/64)$ by the chain rule.
The norm of $V$ is bounded by
$220+220U+110U(2+2U(110+110U))<10^5U^3$.
Using $\|\zeta\|_\diamond\le3U^2$ in (S50)
therefore bounds the norm of $A$ by
$10^{18}U^8\exp(8+Y/64)$. For example the two terms with
$\phi_2$ together cost at most
$U(440+110U)10^8 U^4\cdot3\cdot10^4 U^2\exp(8+Y/64)$,
and the other terms cost at most
$110(1+330U^2)+U^2(110+6U^2\cdot110\cdot10^5 U^3)$.
This integrable domination after weighting justifies the partial
derivatives, with one-sided extensions on the faces. Denominators
of the corner formulas and the domains of the elementary functions
are checked by the ball tests. The integral allowance for the
corner value and each partial is $2^{-45}$.

For an explicit check of all these allowances use, for
$\lambda>k/(1+b)$,

$$
\int_b^\infty (1+Y)^k\exp(-\lambda Y)\,dY
\le\frac{(1+b)^k\exp(-\lambda b)}{\lambda-k/(1+b)} .\tag{S65}
$$

This follows from the tangent bound on $\log(1+Y)$.
For the preliminary estimates insert $(b,k,\lambda)=(160,1,1)$
or $(224,3,1)$ with factors $1,4$. For the final estimates use
$(160,2,1/2)$ or $(224,8,63/64)$ with factors $2\cdot10^4$
or $10^{18}\cdot3^8$. Replacing the exponential in the numerator
by $(10/27)^{\lfloor\lambda b\rfloor}$ gives strict rational
inequalities at the stated allowances. Here $2.7<\exp(1)<3$ by
the exponential series through degree four and its geometric tail.

◦ `sm_spin.tex:sec:w8-map (S10.10), tab:w8-outside (S2), tab:w8-row (S3) / lines 1096--1276`

#### S10.10  Expression map for the interval certificate

Tables S2 and S3 map the
real inequalities to functions in the accompanying code.
The constructor `Chart` sets the physical variables and
its method `spin` sets $v$. The constructor `Optical`
evaluates the common algebra. The methods `head`,
`H1`, `smallCommon`, `jensen` and
`measure` belong to this object. The same expressions
are evaluated over quadratic models for ordinary boxes and over
pairs of derivatives with values for the corner.

**Table S2.** The two optical bounds. A change of formula at a cutoff selects a valid bound on a whole box.

| Quantity | Functions | Interpretation |
| --- | --- | --- |
| Inputs and $M,M_2$ in (S47) | `Chart, integrate, Optical, H1` | `chi,H,K` are the chart scalars. `di` is $d_I$. Either formula for $H_1$ is exact. The second removes the vanishing $t$. |
| Roots in (S48) | `Optical` | `wm` is $s^2+t^2eWv=1-wv$ with $s=\sqrt{1-v}$, and `cpbar,cmbar` are $c_\pm/t^2$ with the quotient canceled. Mode R uses $[0,W/2]$ for $c_-$ when a denominator is unresolved. |
| First log in (S52) | `Optical, head, logL` | `head()` is `DU` times $L_1(1-N)$. `DU` is $D U_1/t$ directly or with cancellation. Mode U keeps just $-Dae(R+vc_+)(R-vc_-)$. This omission is only in the prefactor. Both `-p` and `-(H+t)` multiply by a negative sign. |
| Other logs in (S52) | `ordinary, lc, logL` | Mode F uses `dc` for $D L_1(A_0)$, evaluated directly or by its monotone endpoint bounds. `last` is $L_1(A_w)$ or a lower bound. It has nonpositive multiplier. |
| Small $t$ form (S53) | `smallCommon, dd, ldpoint, Lval` | Mode D uses `smallCommon()` times `dc`. In `dd`, $r_0=(w+P)(1/B-teW)\ge0$ and $r=t r_0v^2/D$. The factor `h*f` bounds the divided difference times $D$ from below by (S54), including the option $f=1$. |
| Tangent in (S55), (S56) | `ordinary, tangent, hf, jensen` | T uses the exact increment, with `hf` equal to $h_f$. J uses the lesser lower endpoint for $c_1,c_1+c_2v$ as $c_*$, only when positive. `La` is $\Lambda$ and `Cc` is $C_c$. No suffix means the first bound suffices. Each candidate is taken after the common integral. |

**Table S3.** Translation of the measurement and the two special regions. The log loss has one exterior $m_0$ factor whether or not $q$ is extracted.

| Quantity | Functions | Interpretation |
| --- | --- | --- |
| Integration variables | `Chart, integrate, average` | `cell.T,E,m,zeta` are $T,E,m_0,\zeta$. The weight includes the full segment length before averaging. |
| Atom subtraction in (S50) | `Optical, measure, phi` | `base+rz` is $2X_j+(1+R_0)Z_h$. The variable `b` is $r_0g_+/h$. The two $\phi_2$ arguments are $avK_b$ and $avtL_b$. The variable `full` equals $A$ on either branch. |
| Log loss in (S51) | `measure, logL` | `C` uses `full`. With `fac`$=tR_0$, `b0`$=\mathtt{fac}\,m_0 v C$. The unextracted path subtracts $m_0 D\,\mathtt{fac}\, C^2 L_2(-b_0)$. Omitting the loss increases the bound. |
| Extraction in (S58) | `ordinary, measure` | Mode S requires the second chart, $J<0$ and $C_q<0$. Replace $qC_q$ by an upper endpoint of $C_q$ times a nonnegative lower bound for $q$. Omit the last $w$ term. Subtract the loss without the exterior $m_0$ inside $t_j+A_1$ and multiply the entire row by $m_0$. |
| Majorant (S59) | `spin, critical, Dual, jensen, measure` | Mode C uses ordinary positive roots in $v$, canceled $U_1/t$, $7c_1/8$ and $(1+v/2)^4$. It omits both the divided difference and the log loss. The two derivatives are taken on this expression only. |

**Enclosure choices.** The midpoint tests below choose between valid bounds.
Only enclosure tests establish signs for whole boxes.

**1.** For $T>3/8$ throughout a segment with $1-tE$
bounded away from zero one may use $d_I=\chi/(1-tE)$.
Otherwise evaluate the reciprocal in (S47).
On the ordinary path a lower bound on its denominator is

$$
b_*=\underline H+
\frac{\underline t\,\underline K\,\underline Y}{1+\overline T},
$$

using nonnegative lower bounds, by $1-\exp(-T)\ge T/(1+T)$.
If the denominator enclosure does not give a lower bound above
$b_*/2$, require $b_*>0$ and use the interval $[0,1/b_*]$
as midpoint and pointwise error.
On the second chart, $\zeta=(1-m_0)/(t\phi_1(-T))$ is
interchangeable with $Y d_I$ when its denominator is positive.
This optional choice is made in the reciprocal calculation for
ordinary boxes when the segment starts above the estimated $H$,
the estimated $T$ is below $1/2$ and $t\phi_1(-T)$ exceeds
$1/2$ throughout. For $H_1$ use $(H_0-1)/t$ at estimated
$t>1/2$, the expression with divisor $\chi$ otherwise.

**2.** The ordinary minus root uses $1-wv=s^2+t^2eWv$.
Use mode R if this or the squared root sum cannot be bounded
away from zero. Evaluate the prefactor `DU` directly if
$\underline t>1/16$. Otherwise use the canceled form when the
root is regular and the enclosure of
$t(\mathtt{cpbar}+\mathtt{cmbar})$ has lower endpoint above $-1$.
The remaining cases use mode U.

**3.** Select the outside bound separately. First try S on the
second chart with midpoint estimates of $H,q$ below $0.04,0.34$,
requiring the signs in Table S3 and $\underline t>0$.
If S has not been selected, choose F for $\underline t>1/16$
and D otherwise.

**4.** Evaluate $D L_1(A_0)$ as a model if $\overline A_0<7/8$.
Otherwise enclose it by evaluating the decreasing function at
the endpoints clipped to $[0,1]$. Use a nonnegative lower
argument for $L_1(A_w)$ when $\overline A_w\ge7/8$.
In mode D, use $H_*(A_0)$ directly below the stored cutoff
$0.8$, and a lower endpoint estimate by monotonicity otherwise.
When $\underline D>0$, take $L_1(r)$ in (S54) as
a model if $\overline r<7/8$ and at a nonnegative lower argument
otherwise. When $\underline D\le0$ retain just $H_*(A_0)$
or its lower bound. Explicitly, for the two scalar replacements
in `dd`, let $b_-=\max(0,\underline A_0)$ and
$r_-=\max(0,\underline r)$, requiring the argument used to be
below one. Use respectively

$$
h=\max(0,\underline{H_*(b_-)}),\qquad
f=\max(0,\underline{L_1(r_-)}).
$$

An independent check of all 683 D leaves for each arithmetic
found 230 replacements of $h$ and 118 of $f$, with 118 joint
replacements. Their lower endpoints exceeded $0.48$ and $0.98$,
respectively, so both clamps leave the recorded bounds unchanged.

**5.** A log loss is considered only for $\underline D>0$ and
either mode S or estimated $a<0.6$. The segment must have
estimated $T<32$ and $\underline b_0>-7/8$. Retain the loss if
the trial weighted integral has positive lower bound or its
estimated error is less than a quarter of the absolute midpoint.
In S this decision can use the integral before multiplication
by $m_0$. The retained row always includes the exterior factor.
Either decision is valid since one can delete the whole
nonnegative loss on that segment.

**6.** If the first sign test does not already give a negative
upper endpoint, the verifier considers T with
$\underline t>5/8$, $\underline e>1/2$, then J if still needed.
Failure of the extra margin required for acceptance can
instead lead to subdivision. The program never integrates
a minimum of the two alternatives.

◦ `sm_spin.tex:w3:outcome (S10.11), int:ceilings (S4) / lines 1277--1398`

#### S10.11  Results and verification of the tiling

Each bisection produces two children
with one common boundary for every split. It starts with
$4352,4096,16864,128$ roots in groups $0,1,2$ and the corner
(group 3), respectively. The ordinary cubes start with sixteenths throughout
and the following modifications. For group 0 split the first
$K$ interval at $1/64$ and truncate the last $s$ interval at
$63/64$ for the lower piece. For group 1 start the first $H$
interval at $1/64$. For group 2 replace the $H$ grid by
$[2^{-j},2^{1-j}]$ for $7\le j\le68$, and split the first
$q$ interval at $1/64$. The corner starts with $32,2,2$
equal subdivisions in $a,K,v$ respectively. Depth starts at
zero in each root. Certification requires acceptance everywhere
before exceeding depth 22 or any work limit.

The verifier writes the actual six endpoints and certified upper
bounds of every accepting leaf in hexadecimal. An independent
calculation reads them as exact rationals and checks
nondegeneracy, depth, signs and the following tiling identity.
For a three-dimensional half-open box, add the unit masses
at its eight vertices with signs $(-1)^j$ where $j$ is the number
of upper coordinates. Sum over the accepted boxes, then subtract
the masses for the whole target domain of Sec. S10.6.
Use two adjacent boxes for group 0. The resulting finitely
supported integer array must vanish. Indeed its cumulative sum
over vertices coordinatewise at most any chosen point is exactly
the covering multiplicity minus the target indicator, by expanding
the three differences of step functions. This checks multiplicity
one on the half-open domain and zero outside, even if a gap and
an overlap have equal volume. Taking closures commutes with finite
unions. Thus closed leaves cover exactly the desired closed set,
allowing shared boundary faces. The pointwise majorants in those
leaves apply on their closed boxes at every physical point.

**Outcome.** Both calculations accepted 33671 ordinary leaves and 132
derivative boxes, with no unresolved boxes. Table S4
compares the largest upper endpoints. Arb and MPFR
used the same boxes, modes and 5686959 accepted panels, counting
a segment shared by the preliminary integrals and measurement
once and counting both derivatives together. The binary64 comparison
calculation used a different partition (124395 ordinary leaves
and 512 derivative boxes). Its extrema give an aggregate comparison.

**Table S4.** Largest certified upper bounds, rounded up to eight significant figures. Groups 0–2 bound the scaled expressions selected on individual leaves. The two partials refer to (S59) and share the same boxes. Counts, depths and acceptance margins apply to Arb and MPFR. Binary64 gives a comparison on a different partition.

| Quantity | Leaves | Max. depth | Panels | Binary64 | Arb | MPFR |
| --- | --- | --- | --- | --- | --- | --- |
| 0 | 9596 | 12 | 937089 | $-6.4948458\cdot10^{-7}$ | $-8.6747002\cdot10^{-6}$ | $-8.6758189\cdot10^{-6}$ |
| 1 | 6213 | 6 | 591809 | $-1.2503740\cdot10^{-6}$ | $-1.4145589\cdot10^{-5}$ | $-1.4148655\cdot10^{-5}$ |
| 2 | 17862 | 2 | 4143574 | $-4.9251403\cdot10^{-25}$ | $-3.9532481\cdot10^{-23}$ | $-3.9532759\cdot10^{-23}$ |
| $\partial_K\mathcal C$ | 132 | 2 | 14487 | $-3.5924389\cdot10^{-2}$ | $-3.9477530\cdot10^{-2}$ | $-3.9477532\cdot10^{-2}$ |
| $\partial_v\mathcal C$ |  |  |  | $-2.5051380\cdot10^{-2}$ | $-2.5226508\cdot10^{-2}$ | $-2.5226508\cdot10^{-2}$ |

Require both the internal upper bound and its outward stored
endpoint to be strictly below $-2^{-17}$ in groups 0 and 1,
below $-2^{-10}\underline H$ in group 2 and below
$-5/128,-103/4096$ respectively for the $K,v$ partials.
Here $\underline H$ is the left ratio endpoint. Both the first
test and its independent repetition reject equality, including equality
after rounding. Every recorded Arb and MPFR endpoint passes.
The binary64 comparison lies outside these margin tests. For example,
replacing a first derivative bound by exactly $-5/128$ fails
this test. Each of the four signed vertex arrays vanished in
both calculations. An independent check filled the group 0
notch temporarily with one auxiliary box and marked each open
cell of the compressed coordinate grids exactly once. Their sizes
were $51\times62\times67$, $33\times39\times28$,
$19\times124\times29$ and $35\times3\times2$ respectively.

MPFR rounds down for lower endpoints and up for upper endpoints.
Products use sign monotonicity or the extrema of endpoint
products, reciprocation reverses same-sign endpoints, elementary
functions use monotonicity and unsigned errors round up. The
two arithmetics share the real formulas and model rules.
Before decimal rounding the MPFR endpoints were strictly smaller
in all 33935 comparisons. Both searches were independently
reproduced. Evaluating the fixed Arb boxes with MPFR also verified every recorded Arb bound independently of the search.

The accompanying Lean supplement proves the vertex-array
criterion for arbitrary finite families, including equality of
closed unions. It also checks the corner base value and the
reference inequality and log comparison leading to
(S63), conditional on the stated changes in
$t_j+A_1,C,Dt^2E$. Its final inequality uses the bounds on
$H,\delta_H,\delta_H^3/H$. The rational calculation checks the arrays. The optical reduction and the bounds on changes are analytic inputs. The interval operations are checked separately.

It follows from (S59) that the omitted corner of group
0 has strict sign wherever $K+v>0$. In the rest of the certified
domain the chosen bound is negative directly. The case
$0<H\le2^{-60}$ was proved analytically in Sec. S10.7.
The trial is admissible in all three arguments, with the
finite-tilt perturbation in Sec. S10.4 for $v=1$.
Undoing the positive scaling in (S45)
proves W8. The trial for $v<1$ is an explicit
function of the limiting scalars and $v$. At $v=1$ the choice of
the perturbation is existential. The table bounds scaled expressions and derivatives. The resulting strict margin for the unscaled spin exponent depends on the parameters. □

**Use in subsequent estimates.** At a fixed informative point first choose a positive cutoff on
$y/x$ for the small-spin argument of W7. On the compact remaining
ratio interval, choose at each center a strict finite trial
with rational tilts and $\sigma\ge0$, using continuity of
the entropies and the trial cost. Choose its neighborhood small
enough to retain half the strict cost and admissibility margins.
Only then take a finite subcover. The least of these finitely
many retained margins is positive. Continuity in the scalar
inputs follows from F1, the simple inflection, (S42)
and the local uniform moment bound in Sec. S10.4, using
$T=\ell Y$ for the original law. This permits choosing the finite
list before tightening other tolerances and before taking $m$ to
infinity. The resulting compactness constants at fixed parameters
are existential.

<a id="step25"></a>

### 25 · J, two-color estimates · Two colors, empirical fugacity and the uniform spin bound

Uses entries [08](#step08), [15](#step15), [16](#step16), [17](#step17), [18](#step18), [20](#step20), [22](#step22), [23](#step23), [24](#step24)  ·  [Back to the list](#sec3)

◦ `sm_spin.tex:sm:L26 (S10.1), line 9`  
◦ `app_weight.tex:eq:smallspin (I4)`

**Origin of the small-spin coefficient.** In the square of $2H_\varphi$ the two mixed products have expectation $2n_i(n_i+1)$ using $aa^\dagger=1+a^\dagger a$. The two equal products have sum of expectations $2|s_i|^2\cos(2\varphi)$. Centering gives zero first moment. The maximal averaged variance is therefore $C_+/2$. At $\Delta=0$ the log moment has upper quadratic part $C_+\sigma^2/4$, with uniform cubic remainder by the exponential margin in 24. Taking $\sigma=2y/C_+$ gives $-y^2/C_++O(y^3)$ after subtracting $y\sigma$. The first three terms in (J1) and the entropy term contribute $(F''(x)+1/B_p)y^2+O(y^3)$. Their sum with the cost has negative quadratic coefficient by (I4). This specifies the slack to reserve before tuning the empirical input.

◦ `app_spin.tex:eq:rot2 (J2), sec:inputspin (J.2), eq:tune (J3) / lines 50--118`

#### Two-color estimates for the residual packets

Assume membership in $\mathcal O$ for the rest of the weight analysis. The notation $x_0$ will mean the limiting $x$ in W7, while $x$ in a count window is the actual record value. All estimates are uniform for sufficiently small fixed record errors with alignment. Fix $K_0$. In the central range

$$
|r-mx|+|L-m\mu|\le K_0\sqrt{m\log m},\qquad
|\sin\theta|\le K_0\sqrt{\log m/m},
$$

retain the shifted kets of W2. Represent them by (I10) using the trial $\widehat v=v$ at the fitted tilt $v_{\rm fit}=v$ of F14 (the subscript distinguishes it from local transform variables) and

$$
h=e^{i\varphi}\sqrt{l/\mu}M\cos\widehat\theta,
\qquad \widehat\theta=\theta+i\kappa_0(r/m-x)
$$

with the sign change near $\pi$ understood and the same fixed
$\kappa_0$ as in Appendix K, chosen within the strict
W2 margin around $\kappa D_0$. We use this shifted cosine also in
Appendix L, including in the Hilbert–Schmidt norms and
the compensating scalar in (I10). The unnormalized identity
holds for every matched $h$ and trial tilt $\widehat v$. At the center the first derivatives of $E$ along the contour vanish up to alignment error. The bounded Hessian and (I12) therefore bound the absolute value of the coefficient of $\sqrt{D_r(m-3)}\mathcal W I_Q\Gamma(V)\chi_r$ by $m^{C(K_0)}\sqrt{W_*}$. After removing a common phase the two long trial vectors differ from $Y,M$ in total squared norm $O(\log m)$. In a small fixed neighborhood write

$$
\mathfrak d^2=m[(r/m-x)^2+(L/m-\mu)^2+\sin^2\theta].
$$

The same argument gives bounds by $m^C e^{C\mathfrak d^2}$ in the indicated units and total squared difference $O(\mathfrak d^2)$.

Take two such packets labeled $1,2$ at counts $r,s$, put $N=(r+s)/2,k'=(r-s)/2$ and use $h'$ for the clicked dimension. Set

$$
X=\Pi_s I_E^\dagger \mathcal W_2^\dagger\mathcal W_1 I_E\Pi_r,\qquad
L_E=\sqrt{D_r({h'})D_s({h'})}\,\langle\tau_s|X|\tau_r\rangle ,
$$

where $I_E$ is Fock embedding with vacuum outside $E$. Then $\|X\|_1\le1$ by Hilbert–Schmidt Cauchy–Schwarz. Conditional on the plane in W5, the projected states have a common uniform spatial rotation in $E$. Here $L_E$ denotes a scalar contraction. In Appendix M the same symbol denotes a differential operator.

For a two-color matrix $T$ let

$$
\mathcal F_X(T)=\operatorname{tr}[(X\otimes X^\dagger)\Gamma_{2N}(T)]
=\sum_{J\ge|k'|}p_J\,\mathcal D^J_{k',-k'}(T)
\quad(\det T=1).
$$

For general complex $T$ include $\det(T)^{N-J}$ in each summand by the color decomposition in C2. For example at $r=s=2$, on the spin-zero component $T=bI$ acts by $b^4$ while the bare spin-zero matrix is one. In spatial $\operatorname{Hom}(\operatorname{Sym}^r,\operatorname{Sym}^s)$ a central phase $e^{i\theta}$ acts by $e^{i(s-r)\theta}$. Unequal counts therefore require a different central character. The trace uses the component taking counts $(s,r)$ to $(r,s)$. Here $\mathcal D^J$ is the normalized magnetic matrix of $\operatorname{Sym}^{2J}\mathbb{C}^2$. Define $\omega_J$ to be the spin weight of $\tau_r\otimes\tau_s$. By C2's decomposition the spatial dimension is $d_{N,J}=D_N({h'})^2p_{h'}(J)$ evaluated at equal total $N$ per color, and

$$
\mathbb{E}_{\rm rot}|L_E|^2\le\sum_J \mathsf D_J\omega_J |p_J|,\qquad
\mathsf D_J=D_r({h'})D_s({h'})/d_{N,J}.\tag{J2}
$$

Indeed the twirled cross operator between the input vector and its color exchange is a scalar times identity on each spatial factor between the two magnetic lines. The absolute scalar is at most $\omega_J/d_{N,J}$ by Cauchy–Schwarz since exchange preserves the spin projector. Contraction with $X\otimes X^\dagger$ proves the bound. For the same reason the spin coefficients for the rank-one block $|\tau_s\rangle\langle\tau_r|$ have moduli bounded by $\omega_J$.

#### J.2  Input bounds and empirical fugacity

Write $\lambda_i$ for the squared singular values in W6 on the plane. Conditional on nonvanishing sectors, both $\tau$'s are number projections of the same product of squeezers in the Takagi basis, of squared parameters $\lambda_i/b$ for *any* $b>\max_i\lambda_i$. Choose $b$ by

$$
m^{-1}\sum_i\lambda_i/(b-\lambda_i)=N/m.\tag{J3}
$$

W6 at two numbers bracketing $b_0=e^{2F'(x_0)}$ on the inverse branch ensures a solution in an arbitrarily small fixed neighborhood, uniformly as $N/m$ approaches $x_0$, with a fixed gap from the edge. This uses $x_0<x_*$. All plane assertions below need only finitely many W6 tests with fixed strict errors, and have exponentially small exceptional probability. More explicitly, convergence at a finite mesh plus the uniform derivative bounds on compact intervals separated from the edge gives uniform trace accuracy. Central differences and bounded second derivatives there give any fixed accuracy of the first derivative by taking the mesh small. Thus the number variance per mode

$$
\frac2m\sum_i\frac{b\lambda_i}{(b-\lambda_i)^2}
$$

is close to $-2b_0 x_-'(b_0)=-1/F''(x_0)$, positive. These estimates hold also for a sufficiently small fixed neighborhood of $N/m$, with prescribed fixed errors.

Write $P_b$ for the photon count law of this tilted product.
Real rotations of two identical copies preserve the input.
Resolving the invariant line at spin $J$ bounds $\omega_J$
by $(2J+1)P_b(N+J)P_b(N-J)/(P_b(r)P_b(s))$. The denominator
is only polynomially small in the central range because of
(J3). On the measurement side apply the two-color
transform to the site product and use the strict trials in
(J1). Supplemental Material, Sec. S10.2 gives the input and measurement estimates,
including the changes of the site parameters.

For the estimates that follow let $D^2$ bound the total squared
changes of the long vectors from the phase-rotated center, including
the count displacements in units of $\sqrt m$ squared. Take
$D/\sqrt m$ sufficiently small.

◦ `sm_spin.tex:sm:L119 (S10.2), eq:omegatune (S38), eq:centralspin (S39) / lines 39--68`

#### S10.2  Two-color estimates and the empirical tilt

Write $P_b$ for the one-copy photon count law. The two probabilities $P_b(r),P_b(s)$ are at least $m^{-C}$ in the central range. To prove this, tilt each separately by $e^{uN_1}$ to exact mean $r$ or $s$. The log generating function is

$$
\Lambda_b(u)=\tfrac12\sum_i\log\frac{1-\lambda_i/b}{1-e^{2u}\lambda_i/b}.
$$

Its second derivative is comparable to $m$ near zero and its first three derivatives are $O(m)$ there. Hence $|u|=O(\sqrt{\log m/m})$ and undoing the tilt costs $e^{O(\log m)}$. At the tilted center use Fourier inversion on pair counts. A positive fraction of squared parameters belong to a compact subinterval of $(0,1)$ by the mean and upper gap. Their characteristic functions have modulus bounded by $e^{-c\theta^2}$ on $[-\pi,\pi]$ from the explicit factors. Taylor on scale $1/\sqrt m$ gives center probability comparable to $1/\sqrt m$ by the dominated Gaussian integral. For $r=s$ with $r/m$ in the small fixed neighborhood no initial tilt is necessary.

The product of two identical squeezed copies is invariant under real rotations mixing the colors, by its quadratic exponent. In a spin $J$ summand the invariant line is proportional to $(z_1^2+z_2^2)^J$ in the degree $2J$ model by using eigenvariables $z_1\pm iz_2$. Its extreme mass is $4^{-J}\binom{2J}J$ by factorial normalization (sum the two central binomial series). Projecting the product first onto total $2N$ and then onto magnetic weight $k'$ thus bounds

$$
\omega_J\le (2J+1)\frac{P_b(N+J)P_b(N-J)}{P_b(r)P_b(s)} .\tag{S38}
$$

For small fixed $\varepsilon>0$, one obtains, with $A_{\rm in}=-1/(2F''(x_0))$,

$$
\begin{aligned}
\mathsf D_J&\le m^C e^{(1/B_p+\varepsilon)J^2/m},&
\omega_J&\le m^C e^{-(1/(2A_{\rm in})-\varepsilon)J^2/m}
\qquad (J\le c_0m).
\end{aligned}\tag{S39}
$$

For $\mathsf D_J$ use the C2 dimension at actual ${h'}/m,N/m$ and concavity in the two occupations for the numerator, then Taylor. For the other use opposite Chernoff tilts of size $J/\Lambda_b''(0)$ and the variance and third derivative bounds.

For limiting $y=J/m>0$ the upper rates for these factors are $I_p(y)$ and
$\mathsf F(y)=F_c(x_0+y)+F_c(x_0-y)-2F(x_0)$
up to arbitrarily small fixed errors. This means that along any limiting spin fraction as tolerances tend to zero and W6 tests are refined the limsup is at most the stated value, including the endpoint. The dimension bound follows by Stirling. For the input,
$m^{-1}\Lambda_b'(u)$ tends to $x_-(b_0e^{-2u})$ on compact subintervals of $u<\tfrac12\log(b_0/b_*)$. Integrate from zero, using W6 on a mesh. The Chernoff upper exponent for density $v$ optimized over this interval is

$$
F_c(v)-F(x_0)-(v-x_0)F'(x_0).
$$

Indeed for $0<v<x_*$ the optimal $u$ equals $F'(x_0)-F'(v)$ by inversion, and differentiating the optimized bound in $v$ and comparing at $x_0$ gives the formula. At $v\ge x_*$ take the upper endpoint limit. At zero take $u\to-\infty$, using continuity and $v F'(v)\to0$ or the explicit decaying mean. Adding the two rates proves the claim. For every compact spin-ratio range away from zero a finite list of strict trials suffices by continuity, also for nearby actual counts including $N/m>x_0$ with $J=N$. Since $F$ is strictly concave near $x_0$, $\mathsf F(y)<0$ for $y>0$. No exact geometric tail for the finite photon distribution is required.

◦ `sm_spin.tex:eq:pJ (S40) / lines 72--87`

**Measurement bounds.** Taking Hilbert–Schmidt inner products of the two ordered product maps on corresponding spatial basis vectors in the two magnetic lines gives

$$
|p_J|\le\operatorname{tr}[(\mathcal W_1^\dagger\mathcal W_1\otimes
\mathcal W_2^\dagger\mathcal W_2)\Pi_{r,s}\Pi_J]
$$

on all modes. Indeed use Cauchy–Schwarz, with equal squared norm sums by color exchange. The initial common vacuum restriction outside $E$ commutes with counts and color, so can be dropped against positive operators. Dephase the two input counts by relative phase averaging of $e^{\Delta N_{\rm tot}+\sigma H_{\varphi,\rm tot}}$, where both generators sum over sites. In spin $J$ the diagonal magnetic entry at $k'$ for the second exponential is at least $e^{(J-|k'|)\sigma}/(2J+1)$ by keeping the binomials of $J-|k'|$ in both colors and using the Legendre bound in Appendix B. The extra diagonal cosh factors are at least one. It follows for fixed tilts with margin that

$$
\begin{aligned}
\log|p_J|\le{}&mG_{\rm emp}(\Delta,\sigma)-2N\Delta-J\sigma
+C(\log m+D^2)+C\sqrt m D(|\Delta|+\sigma),
\end{aligned}\tag{S40}
$$

where $G_{\rm emp}$ uses the empirical average of the *centered* states before the phase maximum. Here $D=O(\sqrt{\log m})$ in the central range and $D=O(\mathfrak d)$ for a diagonal integrand $r=s$ near the center. Independent common phases on the packets merely shift the phase maximum for this transverse generator.

For details of the error, let $\Delta_i$ bound the local parameter changes from the phase-rotated center in the two long vectors of each map, with $\sum\Delta_i^2=O(D^2)$. For changes through one the log trace is Lipschitz with constant $C(|\Delta|+\sigma)$ in those parameters. Indeed the displaced-product formula following (I9) has bounded first parameter derivatives in trace norm weighted on both sides by $s^{N/2}$ for some $s>\max(1,e^{\Delta+\sigma/2})$ with $v_{\rm fit}s<1$. Differentiate the Gaussian mixture of the displaced thermal for this bound. For the subtracted term the factor $R_i$ absorbs the coherent exponential and any fixed powers of the displacement since ${v_{\rm fit}}(s-1)<1-{v_{\rm fit}}$ and the growing displacement has modulus at most $\sqrt {v_{\rm fit}}\,|\widetilde A_i|+O(1)$, as follows directly from its formula. The geometric denominator is bounded below. At dark sites use the displaced vacuum. The extra exponential margin permits one transform derivative as well. The trace is bounded below by Jensen using bounded first moments. At zero tilt its parameter derivative is zero since it equals one. This proves the claimed Lipschitz bound. Larger changes cost at most $C(1+\Delta_i^2)$ in the upper bound on log by thermal domination and the same lower bound at center. Summing gives (S40) including the magnetic error. For general unitary conjugates of a traceless two-color boost the same perturbation estimate applies before replacing the unperturbed trace by its maximum.

◦ `app_spin.tex:eq:combined (J4) / lines 119--135`

The centered log average for each fixed pair of tilts converges along vanishing tolerances to the target uniformly in phase by the exponential margin, continuity and a finite net. Only convergence as the tolerance decreases is used here. At $\Delta=0$ the linear coefficient in $\sigma$ is exactly zero, the quadratic at most $(C_++o(1))/4$ by the variance calculation, and the cubic remainder uniform. For $J\le c_0m$ take $\sigma=2J/[m(C_++\varepsilon/2)]$, using slightly smaller internal errors, and absorb the last term by Young's inequality. This yields

$$
|p_J|\le m^C e^{CD^2-J^2/[m(C_++\varepsilon)]}.
$$

A small positive fixed tilt gives an exponential bound on $|p_J|$ by itself at every spin ratio bounded away from zero for sufficiently small $D/\sqrt m$. Combining (S39) with W7 for small spins and the finite strict trials of (J1) for all remaining spins proves, uniformly,

$$
\mathsf D_J \omega_J |p_J|\le m^C e^{CD^2-\eta J^2/m}
\qquad (|k'|\le J\le N)\tag{J4}
$$

for some fixed $\eta>0$. Choose the small-spin interval first. At each remaining ratio
choose a rational trial with strict slack and an open neighborhood
preserving half its margins. Take a finite subcover of the compact
ratio interval only after these neighborhoods are fixed. Choose
common empirical, plane and parameter radii small enough for all
the selected trials. On macroscopic spins the extra $D/\sqrt m$ errors can be taken below half the fixed margin.

<a id="step26"></a>

### 26 · W10 · A moment strictly above one

Uses entries [08](#step08), [18](#step18), [19](#step19), [23](#step23), [25](#step25)  ·  [Back to the list](#sec3)

All moment estimates in this entry average over the plane and the rotation together. The choice of $h$ uses fixed strict inequalities. No inverse power requested later has to be inserted in the exponent of this moment.

◦ `app_spin.tex:lem:W10 / lines 136--147`

**Lemma W10 (moment above one on $\mathcal O$).** At each point in $\mathcal O$ there exist fixed $h>0,C_{10}$
such that $\mathbb{E}_V({P_{\mathrm{w}}}+{P_{\mathrm{pin}}})^{1+h}\le m^{C_{10}}W_*^{1+h}$ on
sufficiently accurate aligned records. This holds simultaneously
for all nine endpoint pairs in W2.

*Proof.*  For a single retained vector put $Y_0=\|\mathsf u\|^2/W_*$. W2 gives $\mathbb{E} Y_0\le m^C e^{-c\mathfrak d^2}$. On the typical planes if $\mathfrak d^2\le c'm$ for small fixed $c'$, (J2), (J4) for identical packets and W5 yield
$\mathbb{E}\mathbf{1}_{\rm typ}Y_0^2\le m^C e^{C\mathfrak d^2}$.
Indeed the scalar before the normalized contraction in these units is at most $m^Ce^{C\mathfrak d^2}$ using the trial in this appendix, and the plane factor has bounded polynomial second moment. Conditional first moments on any plane are bounded by $T_r$ times the unconditional bound of (I12) by irreducibility within $E$ and W4, using the W2 trial. Thus atypical planes cost exponentially little in first moment by W5, W6 and Cauchy–Schwarz. Outside the small neighborhood the first moment is exponentially small by W2. All individual squared norms in these units have crude bound $e^{Cm}$ by the coherent norm, bounded scaled columns and $|\log W_*|=O(m)$, including the discarded angle and extra-window contributions (the extra window is a contraction). On those contributions use their squared norm after integration and the W2 exponential bound. Taking a small positive $h$ suffices. On the typical near part use
$\mathbb{E}\mathbf{1}_{\rm typ}Y_0^{1+h}\le(\mathbb{E} Y_0)^{1-h}(\mathbb{E}\mathbf{1}_{\rm typ}Y_0^2)^h$
and choose $h$ so $c(1-h)>Ch$. On the other parts multiply the exponential first-moment estimates by the crude bound to power $h$. Minkowski in $L^{2(1+h)}$ over the vectors, the angle integrals and polynomially many counts proves W10 with powers independent of any later accuracy requests. □

<a id="sec9"></a>

## 9. Rectangular harmonics and the two cutoffs

<a id="step27"></a>

### 27 · K, rectangular algebra · Lift, trace transform and flat inversion

Uses entries [20](#step20)  ·  [Back to the list](#sec3)

◦ `app_rect.tex:eq:liftrect (K1), eq:recteval (K2), eq:harmonic (K3) / lines 9--97`

#### Rectangular harmonics and their exact trace transform

Work in $B\ge2$ modes. Write $\mathcal H_j=\operatorname{Sym}^j\mathbb{C}^B$,
$D_j(B)=\binom{B+j-1}j$ and $D_{-1}(B)=0$. In the polynomial model
the normalized occupation basis is $z^\gamma/\sqrt{\gamma!}$,
$\gamma!=\prod_i\gamma_i!$. Creation multiplies, annihilation differentiates.
A block $X:\mathcal H_r\to\mathcal H_s$ has matrix entries in orthonormal bases.
Use the slot order $(r,s)$, input first. On matrix entries the Hilbert–Schmidt
inner product, conjugate linear in slot one, is the Fischer inner product on the
corresponding polynomial in $Z,Y$ of bidegree $(r,s)$, with the input label on $Z$.
Here each monomial has squared norm its multi-factorial. In particular no
complex conjugation is applied to a matrix entry on forming this polynomial.

The normalized lift to counts $r+1,s+1$ is

$$
{\cal E} X=\sum_b a_b^\dagger X a_b/\sqrt{(r+1)(s+1)} .
$$

The map $v\mapsto(a_b v)_b/\sqrt n$ at $n>0$ is isometric by the number identity.
Writing the lift between these two isometries proves operator-norm contraction.
Trace-norm contraction of its adjoint follows by duality, including on nonsquare
blocks. Without the scalar division the two actions are multiplication by
$P=\sum_b Z_bY_b$ and differentiation by $D=\sum_b\partial_{Z_b}\partial_{Y_b}$.
Their commutator $[D,P]=B+\deg_Z+\deg_Y$ follows by the product rule.
If $F$ is harmonic ($DF=0$) of degree $(i,j)$ then
$DP^lF=l(B+i+j+l-1)P^{l-1}F$ by summing the commutator $l$ times.
Consequently the squared norm multiplier of the normalized $l$-fold lift is

$$
\Lambda_{ij}(l)=\frac{l!(B+i+j)_l}{(i+1)_l(j+1)_l},
\qquad (x)_l=\prod_{u=0}^{l-1}(x+u).\tag{K1}
$$

Multiplication by $P$ is injective. Its range has orthogonal complement
$\ker D$, so iteration gives the direct sum of these lifted harmonics for
$r-i=s-j=l\ge0$. Moving all possible powers of $P$ to the other side by
adjunction proves orthogonality of different ladders and shows that each
harmonic space has dimension
$h_{ij}=D_i(B)D_j(B)-D_{i-1}(B)D_{j-1}(B)>0$.
When $B=1$ there is only one nonzero ladder, with
$\min(i,j)=0$. Here the dimension $h^\prime$ eventually exceeds one.

The color decomposition used here is C2. More precisely, for $r+s=2N$ even,
$\mathcal H_r\otimes\mathcal H_s$ has one spatial summand of each spin
$|k'|\le J\le N$, $k'=(r-s)/2$, with magnetic weight $k'$ in
$\det^{N-J}\otimes\operatorname{Sym}^{2J}\mathbb{C}^2$ and spatial multiplicity space of dimension
$d_{N,J}=D_{N+J}(B)D_{N-J}(B)-D_{N+J+1}(B)D_{N-J-1}(B)$.
The same partition rule uses half-integers at odd total.
The commutant on $\operatorname{Hom}(\mathcal H_r,\mathcal H_s)$
has dimension $\min(r,s)+1$, since its invariant tensors become the
commutant on $\mathcal H_r\otimes\mathcal H_s$ just by reordering the factors.
Our $\min(r,s)+1$ nonzero orthogonal equivariant projectors already exhaust
that dimension. A proper invariant subspace of one summand or an equivalence
between distinct summands would give another independent intertwiner.
Thus the summands are irreducible and inequivalent.

For this block take the bidegree $(i,j)$ polynomial $F_{ij}(X)$ of the trace
$\operatorname{tr} X e^{a^\dagger Z}e^{Ya}$ and let $H_{ij}(X)$ be its harmonic projection.
It is zero unless $r-i=s-j=l\ge0$. In factorial coordinates
$F_{ij}(X)=\sqrt{\binom ri\binom sj}({\cal E}^*)^l X$.
Indeed, for occupations $\gamma,\eta$ with sizes $i,j$, respectively, the
entry $X_{\eta+\nu,\gamma+\nu}$ with $|\nu|=l$ contributes to the trace
coefficient times $\sqrt{\gamma!\eta!}$ the multiplier
$\sqrt{(\nu+\gamma)!(\nu+\eta)!/(\gamma!\eta!)}/\nu!$.
In the adjoint it has the same square root times
$l!/(\nu!\sqrt{r!s!/(i!j!)})$ from all orders of removal.

On the ladder lifted from $(i,j)$, $(\mathcal E^*)^l\mathcal E^l$ acts by
$\Lambda_{ij}(l)$, whereas all other ladders are killed by lowering and
projecting to $\ker D$ there. Since
$\binom ri\binom sj\Lambda_{ij}(l)=D_l(B+i+j)$,
for normalized $\tau_s,\tau_r$ put $I_{ij}=H_{ij}(|\tau_s\rangle\langle\tau_r|)$.
Then

$$
L_E=\sqrt{D_r(B)D_s(B)}\langle\tau_s|X|\tau_r\rangle
=\sum_{r-i=s-j\ge0}
\frac{\sqrt{D_r(B)D_s(B)}}{D_{r-i}(B+i+j)}
\langle I_{ij},H_{ij}(X)\rangle .\tag{K2}
$$

The superscript $\#$ keeps $i+j\le d_0$ on the operator and in this sum.

For $T\in\mathbb{C}^{2\times2}$ put
$\mathcal F_X(T)=\operatorname{tr}[(X\otimes X^\dagger)\Gamma_{2N}(T)]$, with $T$ acting
on the colors, from counts $(s,r)$ to $(r,s)$. Then

$$
\begin{aligned}
\mathcal F_X\begin{pmatrix}1&u\\v&1\end{pmatrix}
&=\sum_{r-i=s-j=l\ge0} c_{ij}u^iv^j G_{l,l,B+i+j}(uv),
\qquad c_{ij}=\|H_{ij}(X)\|^2, \\
G_{l,l',b}(w)&=\sum_{q=0}^{\min(l,l')}
\frac{l^{\underline q}(l')^{\underline q}}{q!(b)_q}w^q .
\end{aligned}\tag{K3}
$$

◦ `sm_rect.tex:sm:M93 (S11.1), sm:flat-inversion (S11.2), eq:suinv (S66), eq:flatrect (S67), eq:w2far (S68) / lines 7--92`

For the unitary orthogonality used in inversion, average $D_J(U) B D_{J'}(U)^\dagger$ over $\mathrm{SU}(2)$ for a matrix unit $B$ between two symmetric powers. The average intertwines the actions by invariance. Each symmetric power is irreducible since the torus separates its monomials and the two infinitesimal raising and lowering maps connect adjacent monomials with nonzero coefficients. Thus the average vanishes between unequal dimensions. At equal spin it is the identity times $\operatorname{tr} B/(2J+1)$ by the trace. Taking entries gives both Kronecker deltas and the reciprocal dimension used in (S66). Spatial irreducibility in 20 gives the corresponding identity for (J2).

#### S11.1  Rectangular algebra and flat inversion

To check the coefficient in (K3) before
splitting the ladders take two blocks $X=|x^{\otimes s}\rangle\langle y^{\otimes r}|$
and $X'=|x'^{\otimes s}\rangle\langle y'^{\otimes r}|$ in the two slots,
with the second adjointed. Choosing $i$ of the $r$ copies of $y'$ and $j$
of the $s$ copies of $x$ to transfer gives

$$
\binom ri\binom sj
\langle y,x\rangle^l\langle x',y'\rangle^l
\langle y,y'\rangle^i\langle x',x\rangle^j .
$$

The two occupation normalizations agree after exchanging the counts and hence cancel. Lowering the
first block $l$ times gives
$\langle y,x\rangle^l|x^{\otimes j}\rangle\langle y^{\otimes i}|$,
so this is precisely the inner product of the two reduced tensors, with
$X'$ first. Pure powers span by polynomial coefficient comparison.
At $(i+q,j+q)$ the squared norm of the reduced ladder before the binomial
factors is $1/\Lambda_{ij}(q)$ times that at $(i,j)$, by adjunction of the $q$ lifts. Multiplying by the binomial ratio proves
(K3). For general $T$ use the prefactor
$T_{11}^rT_{22}^s$ and $u=T_{12}/T_{11}$, $v=T_{21}/T_{22}$
by polynomial continuation. All the coefficients on the right in
(K3) are nonnegative. Cross terms of different ladders
vanish at every coefficient, so
$\mathcal F_{X-X^\#}=\mathcal F_X-\mathcal F_{X^\#}$.
This remains true of the spin coefficients defined next.

#### S11.2  Inversion and a uniform flat estimate

For $\det T=1$ write
$\mathcal F_X(T)=\sum_{J\ge |k'|}p_J(X)\mathcal D^J_{k',-k'}(T)$
using C2, where $\mathcal D^J$ is the matrix in the normalized weight basis of
$\operatorname{Sym}^{2J}$. Put $T=U_1\operatorname{diag}(e^{\sigma/2},e^{-\sigma/2})U_2$,
$U_1,U_2\in{\rm SU}(2)$, $\sigma\ge0$, and $\omega=|(U_1U_2)_{12}|$.
Then

$$
|p_J(X)|\le(2J+1)^2e^{-\sigma J}\sup_{U_1,U_2}|\mathcal F_X(T)|.\tag{S66}
$$

Indeed integrate against the conjugates of
$\mathcal D^J_{k',J}(U_1),\mathcal D^J_{J,-k'}(U_2)$.
Unitary orthogonality leaves $p_J(X)e^{\sigma J}/(2J+1)^2$.
Each matrix element has modulus at most one. At $\sigma=0$ one group
integration gives factor $2J+1$.

For $l,l',b$ comparable to $m$ we use a zero-free disk of fixed radius and

$$
\log G_{l,l',b}(w)=\frac{ll'}{b}w+O(m|w|^2),\qquad \log G(0)=0 .\tag{S67}
$$

Here is a proof with a computable radius. Substitution of the coefficients gives
$w(1-w)G''+(b+(l+l'-1)w)G'-ll'G=0$. In the formal series
$G'/G=\sum_{n\ge0}a_n w^n$, $a_0=ll'/b$, and

$$
(b+n)a_n=-(l+l'-n)a_{n-1}
-\sum_{i+j=n-1}a_i a_j+\sum_{i+j=n-2}a_i a_j\quad(n\ge1).
$$

Take $A\ge1$ bounding $ll'/(bm)$, $1+(l+l')/b$ and $m/b$.
The nonnegative series $y=A(1+w y+(w+w^2)y^2)$ majorizes
$|a_n|/m$ coefficientwise. Iteration from zero at $w_*=(32A^2)^{-1}$
stays below $2A$, by substitution, so the series converges there.
Integrate the logarithmic derivative and exponentiate on $|w|\le w_*/2$.
The Taylor coefficients equal those of $G$, proving nonvanishing and the
stated remainder (one can take $2A/w_*$). This proof also permits zero
or small $l,l'$ if the bounds on $A$ hold.

For $\omega$ bounded below by a positive constant and sufficiently small
fixed $\sigma$ one has, for comparable indices,

$$
\left|T_{11}^lT_{22}^{l'}G_{l,l',b}(uv)\right|
\le \exp[-c m+O(\log m+(l-l')^2/m)] .\tag{S68}
$$

The left polynomial before modulus is the coefficient of $z_1^l z_2^{l'}$
in $\det(I-\operatorname{diag}(z_1,z_2)T)^{-b}$ divided by $D_l(b)D_{l'}(b)$.
Expand in $T_{12}T_{21}z_1z_2$ to verify this coefficient.
On the two circles of radius $z=(l+l')/(2b+l+l')$ the single inverse
determinant at $\sigma=0$ is a trace on two-mode Fock space
(sum the geometric series in the eigenvalues of a scaled unitary).
Its modulus is at most $(1-z)^{-2}$ minus $z(1-|T_{11}|)$,
by bounding each number diagonal by one before the radial factor and
retaining the deficit at $(1,0)$. The radii stay in a compact subinterval
of $(0,1)$, so the relative loss persists for small $\sigma$ by continuity.
Raising to $b$ gives the negative term. The cost
$(1-z)^{-2b}z^{-l-l'}/(D_l(b)D_{l'}(b))$ has the displayed log bound by
Stirling and Taylor at $(l+l')/2$ of
$(b+x)\log(b+x)-b\log b-x\log x$, whose second derivative is $O(1/m)$
between the two counts. This also handles a zero diagonal of $T$.

<a id="step28"></a>

### 28 · W9 prime and projected bound · Decay of the original and projected transforms

Uses entries [08](#step08), [16](#step16), [17](#step17), [18](#step18), [19](#step19), [23](#step23), [24](#step24), [25](#step25), [27](#step27)  ·  [Back to the list](#sec3)

◦ `app_rect.tex:app:rect (K) / lines 105--267`

#### The record and hypotheses for the informative calculation

In the rest of this appendix and in Appendix L take a fixed strict informative point in $\mathcal O$,
meaning the strict spin test of Appendix J, equation (J1). The use of that
test is exactly through the estimates below. W8 supplies it for $\beta>1$.
Use the following data and inputs from Appendices I and J and the definition of the reference completion in
Sec. I.1. All fixed errors in the record and the empirical plane tests can
be chosen sufficiently small with strict slack. Every limit below is first at
these fixed choices. They can be made common along convergent physical
sequences by Corollaries 11 and 12.

**Record data.** Use a good aligned record in the sense of Sec. I.1.
As in Appendix J, $v_{\rm fit}=v$ is the tilt of F14. The fit lies within the fixed
tolerance of the central tilt. The joint bounded Lipschitz and
second-moment tests apply to the scaled field, mask and scaled radial
third image, and the alignment uses the actual ratio $k/m$.
$S$ denotes the mask. At the aligned tilt ${v_{\rm fit}}$ in a compact subinterval of $(0,1)$ let
$t=1-{v_{\rm fit}}$, $A\in\mathbb{C}^m$ be the fitted field in the unscaled convention, and put

$$
R_l=t e^{-t|A_l|^2},\qquad M_l=\mathbf{1}_{\{l\in S\}}A_l/(1-R_l),
\qquad Y={v_{\rm fit}}M+tA=\lambda RR^T\bar M.
$$

$R_l$ is scalar. Here $Y$ denotes a vector, separate from the polynomial
variable $Y$. The centered one-site input state is vacuum on dark sites.
On a click it is

$$
\varpi_l=\frac{D_{\sqrt {v_{\rm fit}}(A_l-M_l)}\vartheta_{{v_{\rm fit}}/t}
D_{\sqrt {v_{\rm fit}}(A_l-M_l)}^\dagger-R_l|-\sqrt {v_{\rm fit}} M_l\rangle\langle-\sqrt {v_{\rm fit}} M_l|}
{1-R_l},
$$

with normalized coherent ket, thermal state of indicated mean and Weyl
displacement $D_b$. Its first moment vanishes. Write $n_l,s_l$ for its
number and annihilator-square moments, zero on dark and on clicks

$$
n_l=\frac {v_{\rm fit}} t\left(\frac1{1-R_l}-\frac{t|A_l|^2 R_l}{(1-R_l)^2}\right),
\qquad s_l=-{v_{\rm fit}} A_l^2R_l/(1-R_l)^2 .
$$

Set $x=m^{-1}\sum_l n_l$, $\mu=M^\dagger Y/m$.
These stay positive with fixed margins. The centered complement has projection
$Q_0=I-\mathcal Y\mathcal Y^\dagger$ for the isometry
$\mathcal Y=(f_1,f_2,f_3)$ of matched columns of Appendix I. The first two are images
of normalized real and imaginary active lists of $U^\dagger M$, the last
of the normalized inactive complex list. Write

$$
M=\sqrt m(b_1 f_1+i b_2 f_2+b_3 f_3),\quad
Z_1=Y/\sqrt{m\mu},\qquad Z_2=\lambda(i b_2 f_1+b_1 f_2)/\sqrt\mu .
$$

The $b_i$ have fixed positive lower and upper bounds. All field and scaled
frame lengths are $O(\sqrt m)$. A fixed positive fraction of sites are
clicks with $|A_l|$ bounded above and away from zero and
$\sqrt m |f_{i,l}|$ bounded. This is the compact-site bound in the proof of W3 (Sec. M.8, Supplemental Material, Sec. S13.7).
The alignment condition is $|\log {v_{\rm fit}}-f_0'(x)|\le C/m$ with

$$
\mathsf{D}(b,y)=(b+y)\log(b+y)-b\log b-y\log y,\qquad
f_0(y)=\tfrac12\mathsf{D}(k/m,y)-\mathsf{D}(1,y)+y\log\lambda .
$$

Use $0\log0=0$ throughout.
For $P_c$ the coordinate projector on clicks, $E=Q_0\operatorname{ran} P_c$ has dimension
${h'}=|S|-1\asymp m$ and $Q_0P_c$ has a fixed positive gap on its nonzero
singular values by W4. $B'=m-3$. At a fixed record the remaining
identification $V$ of complements has the reference Haar law.

**Packets.** Take $H\ge\log(m+1)$, $H=o(m)$, and set $u_0=H/m$. Statements on this range
mean that they hold along every such sequence, with constants independent of
the sequence. In particular one may take $H$ a fixed multiple of $\log m$.
Fix $K_0\ge1$, put $P_0'=1+K_0^2$, and use even residual and matched counts
$r,L$ satisfying

$$
|r-mx|+|L-m\mu|\le K_0\sqrt{mH},\qquad
|\sin\theta|\le K_0\sqrt{u_0},\qquad -\pi/2\le\theta\le\pi/2 .
$$

Use $\widehat\theta=\theta+i\kappa_0(r/m-x)$, where $\kappa_0$ is a
fixed sufficiently close rational approximation to $\kappa D_0$ in W2.
Use a full phase $\varphi$ and put

$$
\zeta=e^{i\varphi}\sqrt L(Z_1\cos\widehat\theta+Z_2\sin\widehat\theta),
\qquad h=e^{i\varphi}\sqrt{L/(m\mu)}M\cos\widehat\theta .
$$

This is the shifted-cosine convention of
Appendix J. In particular the norms below and the scalar
in (L1) use the same $h$.
Set $|z))=\exp(za^\dagger)|0\rangle$ in one mode. With $\Pi_l$ the
nonvacuum projector on a click and vacuum projector otherwise define

$$
S_l|z))=e^{-\sqrt {v_{\rm fit}}\,\bar h_l z}\Pi_l|\zeta_l+\sqrt {v_{\rm fit}} z)),\qquad
\mathcal W_l=S_l/\|S_l\|_{\rm HS},\quad \mathcal W=\bigotimes_l\mathcal W_l .
$$

From the coherent integral in Appendix I, putting $\widetilde A=(\zeta-{v_{\rm fit}}h)/t$,

$$
\|S_l\|_{\rm HS}^2=e^{{v_{\rm fit}}|h_l|^2}
\begin{cases}t^{-1}e^{t|\widetilde A_l|^2}-1& l\in S,\\1&l\notin S.\end{cases}
\qquad m\Phi({v_{\rm fit}},\zeta,h)=\sum_l\log\|S_l\|_{\rm HS}^2 .
$$

After removal of the common phase the deviations from $(Y,M)$ have site
lengths $\Delta_l$ with $\sum_l\Delta_l^2\le C P_0'H$, by the bounds on the
vectors and the two central widths. On the selected compact sites
$\Delta_l\le C K_0\sqrt{u_0}$. For two packets add the two deviations.

For packets $1,2$ with residual counts $r,s$, write
$X=\Pi_s I_E^\dagger\mathcal W_2^\dagger\mathcal W_1 I_E\Pi_r$,
where $\Pi_r$ selects total $r$ and $I_E$ embeds Fock space with vacuum
off $E$. Thus $\|X\|_1\le1$ by Hilbert–Schmidt Cauchy–Schwarz.
W4 says $\mathcal W I_Q$ on $Q=Q_0\mathbb{C}^m$ vanishes on nonvacuum in
$Q\ominus E$. W5 gives a plane $V^\dagger E$ followed by an independent
uniform spatial rotation into $E$. With $\chi_r$ the normalized residual
sector of $k-2$ active modes let

$$
\widetilde\tau_r=\Pi_{\operatorname{Sym}^r E}\Gamma(V)\chi_r,\quad
T_r=\frac{D_r(B')}{D_r({h'})}\|\widetilde\tau_r\|^2,\quad
\tau_r=\widetilde\tau_r/\|\widetilde\tau_r\| .
$$

A zero projection makes the entire paired contribution zero.
W5 gives $\mathbb{E} T_r^2\le m^{C_T}$ uniformly near the limiting residual density.
The normalized states rotate together.

**Spin hypotheses and dependence on the width.** Denote the limiting values by $x_0,p$ and set $B_p=x_0(1+x_0/p)$,
$C_+=x_0+\lim\operatorname{avg}(n_l^2+|s_l|^2)$ at the target law.
W7 gives $B_p\le C_+<2B_p$ and a strict small-spin margin.
We need the rotation bound (J2), the estimates
(S39) and (S40) of Supplemental Material,
Sec. S10.2, and the combined bound (J4)
including macroscopic spins.
On a plane satisfying finitely many W6 tests let
$\omega_J$ be the spin weight of $\tau_r\otimes\tau_s$,
$\mathsf D_J=D_r({h'})D_s({h'})/d_{N,J}$. For any fixed block $Z$,

$$
\mathbb{E}_{\rm rot}|L_E(Z)|^2\le\sum_J\mathsf D_J\omega_J |p_J(Z)|,\qquad
|p_J(|\tau_s\rangle\langle\tau_r|)|\le\omega_J .
$$

For sufficiently small fixed $\varepsilon>0$, fix $d,e,\gamma>0$
with $d-e<1/(C_++\varepsilon)-\gamma$.
Through some fixed positive spin fraction,

$$
\begin{aligned}
\mathsf D_J&\le e^{C H+dJ^2/m},&
\omega_J&\le e^{C P_0'H-e J^2/m},&
|p_J(X)|&\le e^{C P_0'H-J^2/[m(C_++\varepsilon/4)]}.
\end{aligned}
$$

Here $d$ may be taken just above $1/B_p$ and $e$ just below
$-F''(x_0)$, $F(y)=\tfrac12\mathsf{D}(\alpha,y)+\mathsf{D}(p,y)-\mathsf{D}(1,y)$.
Above any fixed positive fraction $\omega_J$ and $|p_J(X)|$ separately
decay exponentially in $m$. On the whole spin interval use
$\mathsf D_J\omega_J |p_J(X)|\le e^{C P_0'H-\gamma J^2/m}$,
decreasing $\gamma$ if necessary. The exceptional plane probability is
$\le e^{-cm}$. Constants in these estimates can be taken independent of
fixed $K_0$.

For clarity about this last use of Appendix J beyond logarithmic windows, its
empirical tilt (J3) gives exact mean $(r+s)/2$ with a fixed spectral
gap and variance comparable to $m$. Re-tilting to $r$ or $s$ costs at most
$C(r-s)^2/m$ in log by the mean value theorem and the variance bounds on
a fixed interval. The Fourier estimate at the tilted center costs $O(\log m)$.
Thus the denominator loss in (S38) is at most $C P_0'H$ in log.
In (S40) the log errors are bounded by $C(\log m+\sum\Delta_l^2)$
plus $C\sqrt{m\sum\Delta_l^2}(|\Delta|+\sigma)$ for the two scalar tilts
and a term $O(|r-s|\sigma)$. At a small-spin tilt proportional to $J/m$,
Young's inequality absorbs the linear terms using arbitrarily small fixed
slack in $J^2/m$. For fixed macroscopic trials they are $o(m)$.
The actual densities still lie in the same fixed neighborhoods.
Thus these uses of the estimates in Appendix J require no rate for convergence of
the empirical tests and no change of their fixed accuracies.

◦ `sm_rect.tex:sm:M347 (S11.3), eq:complexboost (S69) / lines 93--105`

#### S11.3  Discarded transforms and inversion in W9

*Proof.*  We prove for small fixed $\sigma\ge0$ that

$$
\begin{aligned}
|\mathcal F_X(T)|&\le\exp(C P_0'H+C m\sigma^2-c m\omega^2),\\
|\mathcal F_{X^\#}(T)|&\le
\exp\left(C(P_0'+K_2+2)H+
m[(C_++\varepsilon)\sigma^2/4-c'\omega^2]\right)
\quad(|r-s|\le (K_2+2)H).
\end{aligned}\tag{S69}
$$

$C,c,c'$ are independent of fixed $K_2,K_3$, once $m$ is sufficiently
large for those choices.

◦ `sm_rect.tex:lem:W9p (S11.4) / lines 106--190`

#### S11.4  Unprojected transform and compact-site loss (W9 prime)

Fourier project the two input and output count pairs by diagonal unitary
phases on the two sides of $T$. Work on all modes with the vacuum on the
three matched modes in both colors. The W4 factorization removes the other
vacuum restrictions, since color preserves total number on $Q\ominus E$.
The two matched vacuum projectors commute with the color action when
inserted jointly in both colors. They therefore combine into a single
projector between the two halves of the positive diagonal boost.
Use in each color the identity

$$
I_Q I_Q^\dagger=\int_{\mathbb{C}^3} e^{-\|b\|^2/2}D_{\mathcal Y b}\,\mathrm{d}^6 b/\pi^3.
$$

Indeed insertion of coherent kets gives an ordinary complex Gaussian
integral with exponent $-\|b\|^2$ plus the two linear source terms,
which deletes precisely the matched inner product.

Before the count and vacuum restrictions the trace is the pairing of the
product maps $\mathcal W_2\otimes\mathcal W_1$ and
$\mathcal W_1\otimes\mathcal W_2$ with the color operator on their input.
Right multiplication of the second map by the left unitary and half boost,
and of the first by the adjoint of the right unitary and the other half
boost, leaves a unitary displacement between the maps. The diagonal phases
only change row and column phases of the combined unitary. Each pairing
factors over sites. Squared norms of the two maps are traces against
unitary conjugates of the boost with generator a traceless Hermitian
two-color matrix of norm $1/2$. The derivative of each centered log trace
at zero vanishes because the two number means agree and each first
annihilation moment is zero. The uniform second derivative and the
perturbation bound of Appendix J following (S40), valid also for a conjugate of
the boost, give a product of norms at most

$$
\exp(Cm\sigma^2+C\sqrt{m P_0'H}\,\sigma+C P_0'H).
$$

Here the last term absorbs sites with deviation above one.
This estimate gives integrability against the fixed Gaussian weights.
It also justifies the trace manipulations by finite number cutoffs followed
by Hilbert–Schmidt convergence, using a slightly larger tilt in the
same exponential number margin.

At a selected site in the centered maps and at zero boost, move the
unitaries together by covariance of displacement. The modulus of the
pairing of normalized maps is at most $1-c\omega^2$ uniformly over the
two-component displacement $b$. To prove this statement, a proportionality
of the maps would give equality of the ratios of coherent output coefficients
$(2,1)$ and $(1,2)$ to $(1,1)$ wherever these are defined. Their values
are the two affine amplitudes divided by $\sqrt2$. Thus, in some ordering,
for both colors $i=1,2$,

$$
\zeta_i+\sqrt {v_{\rm fit}}(U_0 z+b)_i=\zeta_{3-i}+\sqrt {v_{\rm fit}} z_i
$$

for all $z\in\mathbb{C}^2$, with $U_0$ the combined unitary, $|(U_0)_{12}|=\omega$.
This forces $U_0=I$ and $\sqrt {v_{\rm fit}} b_i=\zeta_{3-i}-\zeta_i$.
The exponential prefactor on the coherent ket, including $-\bar b^Tz$,
then gives $b_i=\sqrt {v_{\rm fit}}(h_{3-i}-h_i)$.
Since the parameters are the two phase multiples of $Y_l,M_l$ and
$Y_l-{v_{\rm fit}}M_l=t A_l\ne0$, the phases agree and $b=0$.

For the local quantitative assertion take a tangent on which the difference
of the two unit maps has derivative zero modulo scalar phase at equality.
The two differentiated affine identities give $\dot U_0=0$ by the
coefficients of $z$ and the same relations for $\dot b$ and the varying
amplitudes by their constants. The differentiated scalar prefactor then
forces the relative phase derivative to vanish, hence $\dot b=0$.
The common phase is free. On the transverse finite-dimensional unit tangent
bundle at equality the continuous norm of this derivative therefore has
strictly positive minimum by compactness. Bounded second derivatives give
a uniform lower bound on distance modulo phase by a constant times
$\omega$ nearby. For unit vectors this squared distance is twice one minus
the modulus of the pairing. On compact sets off equality use continuity and
strict inequality. To prove uniform decay at large displacement,
approximate the compact families of Hilbert–Schmidt vectors by finite
number truncations, whose displacement matrix entries are polynomials
times $e^{-\|b\|^2/2}$ by the coherent kernel. The unitaries preserve these
truncations and have norm one.

At each selected site the tilted unit vectors change by
$O(\sigma+K_0\sqrt{u_0})$ in norm, by compactness and the exponential
number margin. Keeping the displacement between them makes the bound
independent of its size. The triangle inequality for distance modulo phase and
$(x-y)_+^2\ge x^2/2-y^2$ preserve a log loss $-c'\omega^2$ at a cost
$C(\sigma^2+K_0^2u_0)$. Multiply over the selected fraction, use unit
overlap elsewhere, integrate phases and Gaussian weights, and use
$2\sqrt{mP_0'H}\,\sigma\le P_0'H+m\sigma^2$. This proves the first
bound of (S69).

◦ `sm_rect.tex:sm:projected-inversion (S11.5) / lines 191--276`

#### S11.5  Projected transform and inversion

At the real transverse boost $T=\exp(\sigma\sigma_x/2)$ with $\sigma_x$
the color exchange, all matrix coefficients have modulus $\le e^{J\sigma}$.
Completing the square in the small-spin measurement bound and using
exponential decay for the remaining spins gives

$$
|\mathcal F_X(T)|\le \exp(CP_0'H+m(C_++\varepsilon/4)\sigma^2/4)
$$

for all sufficiently small $\sigma$. The polynomial number of terms is
absorbed in $CP_0'H$. Here $u=v=w=\tanh(\sigma/2)$, and for retained
indices the diagonal and flat factors in (K3) have log

$$
(N+rs/{h'})w^2+O(d_0 w^2+mw^4).
$$

Indeed the diagonal log is $-N\log(1-w^2)$ and
$l^2/({h'}+i+j)=rs/{h'}+O(i+j)$ in (S67).
The ratio $(N+rs/{h'})/m$ is arbitrarily close to $B_p$ by the fixed record
margins and the shrinking widths. Given slack $\varepsilon$ take the
record errors small, then $w$ small and $m$ large so $d_0/m$ is small.
Positivity gives

$$
\sum_{i+j\le d_0}c_{ij}w^{i+j}
\le \exp\big(CP_0'H+m(C_+-B_p+\varepsilon/2)w^2\big).
$$

Sums use the admissible bidegrees of (K3).

For small $\sigma,\omega$ put $w^2=(|u|^2+|v|^2)/2$. Pair $\min(i,j)$
powers and use $i-j=r-s$ to bound
$|u^iv^j|\le 2^{|r-s|/2}w^{i+j}$. After removal of determinant-one diagonal
phases the polar decomposition is the product of a positive boost and a
unitary with real positive diagonals $\sqrt{1-\omega^2}$.
To first order their off-diagonals combine to $b+h,-\bar b+\bar h$ with
$|b|=\omega$, $|h|\le\sigma/2$, by Hermitian symmetry of the boost
generator. Division by diagonals $1+O(\sigma+\omega)$ changes the
off-diagonals by $O((\sigma+\omega)^2)$. Thus

$$
\operatorname{Re}(uv)\le\sigma^2/4-\omega^2+O((\sigma+\omega)^3),\qquad
w^2\le\sigma^2/4+\omega^2+O((\sigma+\omega)^3).
$$

Also $T_{11}T_{22}=(1-uv)^{-1}$ and the difference of their log moduli
is $O(\sigma)$, as it vanishes at zero boost. The log modulus of the
diagonal and flat factors is at most

$$
(N+rs/{h'})\operatorname{Re}(uv)+O(|r-s|\sigma+d_0 w^2+mw^4).
$$

The combined quadratic coefficients per mode before slack are at most
$C_+/4$ and $C_+-2B_p<0$. The term in $|r-s|$ and the unmatched powers
cost $O((K_2+2)H)$ in log. Taking the remaining slack small enough proves
the second line of (S69) near the diagonal.

Away from it retain $T_{12}^iT_{21}^j$ and apply (S68) to
the remaining polynomial. The coefficient bound
$c_{ij}\le\binom ri\binom sj$ follows from trace-norm contraction and
$\|X\|_1\le1$. For $i+j\le d_0=o(m)$ its log upper bound is
$O(d_0\log(em/d_0))=o(m)$, by $\binom nu\le(en/u)^u$ for $u>0$.
Here and in bounds with $em$ the letter $\mathrm e$ denotes Euler's
number. This cost and the factor $e^{O(d_0)}$ are absorbed in the
exponential loss, uniformly for fixed cutoffs at sufficiently large $m$.

For high spins of the retained block we also need an operator bound.
The projector onto one ladder is

$$
\mathcal E^l \operatorname{proj}_{\ker D}(\mathcal E^*)^l/\Lambda_{ij}(l).
$$

The adjoint contractions take trace norm to at most one, the harmonic
projection contracts Hilbert–Schmidt norm, and the lifts contract operator
norm. Hence the projected operator norm is at most
$\binom ri\binom sj/D_l({h'}+i+j)$.
Since $D_{v+1}({h'})/D_v({h'})=({h'}+v)/(v+1)$ is bounded near the two counts,

$$
\sqrt{D_r({h'})D_s({h'})}\|X^\#\|_{\mathrm{op}}
\le \exp[O(\log m+d_0\log(\mathrm e m/d_0))].
$$

The magnetic matrix unit on the spatial multiplicity space has trace norm
$d_{N,J}$ and the paired block has operator norm $\|X^\#\|_{\mathrm{op}}^2$.
Therefore $\mathsf D_J|p_J(X^\#)|\le e^{o(m)}$. At any fixed fraction
of the spin interval away from zero the exponential decay of $\omega_J$
absorbs this. Through a sufficiently small fraction take
$\sigma=2J/[m(C_++\varepsilon)]$ in (S66). The second bound of
(S69) gives
$|p_J(X^\#)|\le\exp[C(P_0'+K_2+2)H-J^2/(m(C_++\varepsilon))]$.
Consequently the summands in the rotation bound, for both the original and
retained blocks, obey a Gaussian bound with positive rate independent of
$K_3$. The explicit choice rule after Lemma W9 in Appendix K
uses these estimates to select the two cutoffs. □

<a id="step29"></a>

### 29 · W9 · From a count-difference cutoff to a degree cutoff

Uses entries [25](#step25), [27](#step27), [28](#step28)  ·  [Back to the list](#sec3)

The two uses of the inversion bound differ in what must be dominated on the part of the group outside the small angular range. For the first cutoff only the original transform occurs. For the second one subtracts the projected transform and must retain the loss depending on $K_2$. This accounts for the change of $Z$ below.

◦ `app_rect.tex:lem:W9 / lines 268--277`

**Lemma W9 (two successive cutoffs).** For fixed $K_0$ and $A_1\ge1$ choose $K_2,K_3$ in this order.
On the above planes the conditional mean square of $L_E$ when
$|r-s|>K_2H$, and of $L_E-L_E^\#$ otherwise with $d_0=\lceil K_3 H\rceil$,
is at most $\exp(-A_1H)$. One can take both constants
$O(1+K_0^2+A_1)$. Enlarging the first cutoff by at most two is allowed
if $K_3$ is chosen for $K_2+2$. The degree cutoff $d_0$ may also be rounded upward by up to two. In particular the logarithmic assertion
holds with $H=\log m$ for $m\ge2$ (the lower bound $\log(m+1)$ can be
reduced to $\log m$ throughout).

◦ `app_rect.tex:app:rect (K) / lines 286--318`

**An explicit choice rule.** Choose a common $C\ge 2$, $0<c\le1$ so that the summand bounds are
$\exp(C ZH-cJ^2/m)$, the unitary angular bounds
$\exp(C ZH-cm\omega^2)$, $\mathsf D_J\le\exp[C(H+J^2/m)]$
for small spins and the real boost bound at argument $w$ is
$\exp[C(P_0'H+mw^2)]$. Enlarge $C$ to absorb all polynomial spin
counts, inversion factors and fixed sums as an extra $\exp(CH)$.
For omission take $Z=P_0'$, using just the original block. Choose

$$
T_1^2=(A_1+C(Z+3)+5)/c,\quad
T_2^2=(A_1+C(Z+4+T_1^2)+5)/c,\qquad T_3=2T_2+1 .
$$

The spin tail above $T_1\sqrt{mH}$ and the unitary inversion outside
$\omega\le T_2\sqrt{u_0}$ below that spin each cost at most
$e^{-(A_1+2)H}$ in the rotation sum. Inside, the unitary diagonal
prefactor has modulus at most one and $|u|,|v|\le T_3\sqrt{u_0}$.
Compare (K3) termwise with both arguments equal to
$2T_3\sqrt{u_0}$, using the full real transform whose diagonal prefactor
is at least one. This gains $2^{-|r-s|}$ for omission and $2^{-d_0}$
for projection of the discarded part. Take

$$
K_2>\frac{A_1+C(Z+5+T_1^2+4T_3^2)+5}{\log 2}
$$

as the next integer. For projection repeat the choices of $T_1,T_2,T_3$
with $Z=P_0'+K_2+2$, using the sum of the two bounds for the difference
outside the small angular range. Choose $K_3>K_2+2$ by the same last
lower bound with the new values. The discarded transform is the difference
of transforms by orthogonality. Increasing $d_0$ by up to two preserves $d_0=o(m)$ and only decreases the factor $2^{-d_0}$ in the discarded-transform estimate. The other bounds are uniform for this bounded increase. The three errors sum to at most the
claimed mean square for large $m$. All choices are linear in
$P_0'+A_1$ for the squared radii and the cutoff constants. The condition
$d_0=o(m)$ was used only after choosing them. □

<a id="sec10"></a>

## 10. Evaluating one fixed record in polynomial bit cost

<a id="step30"></a>

### 30 · W11 · Absolute error before transfer

Uses entries [01](#step01), [15](#step15), [18](#step18), [19](#step19), [23](#step23), [25](#step25), [26](#step26), [27](#step27), [28](#step28), [29](#step29)  ·  [Back to the list](#sec3)

The fixed-record algorithm uses the two dimensions $B',h'$ of entry 23. The operator $X$ to be contracted takes an $r$-particle input into an $s$-particle output, so a coefficient of type $(i,j)$ satisfies $r-i=s-j$. The ordered tuples come from pairing the terms in the same sector of (I8), including both orders. The contraction formulas below use eight markers. The caps apply even on invalid data.

◦ `app_cost.tex:lem:W11, eq:packet-coeff (L1), eq:inputnorm (L2), eq:genmeas (L3), eq:w2local (L4), eq:w2correct (L5) / lines 10--220`

**Lemma W11 (absolute bit evaluation on $\mathcal O$).** Fix the strict informative center in $\mathcal O$ and $d_{\rm W}>0$.
There exist one capped polynomial-bit estimator, a record tolerance,
a size threshold, a precision polynomial and $C_2$, all chosen before
the record and completion. For every size beyond the threshold,
every good aligned record of Sec. I.1 at this tolerance
and every allowed pair of band endpoints, it estimates the vector
of windowed weights of Appendix I with

$$
\mathbb{E}_V\sup_{\text{admissible readings}}
\sum_n \mathbb{E}_{\rm coins}|\widehat P_n-{P_{\mathrm{w}}}(n)|\le m^{-d_{\rm W}}W_* .
$$

The average is over Haar completions $V$ at the record. The estimator
is nonnegative, its sum on every admissible reading and coin string is
at most $\min(1,m^{C_2}W_*)$, and it uses the two integer endpoints of the number band. Either
may differ by one from its nominal value. For a fixed band all readings in
the supremum refer to the same exact record and completion and have a
common polynomial accuracy requirement in bits. The algorithm is capped
on arbitrary data. One can take $C_2=O_{\alpha,\nu}(1+d_{\rm W})$.

#### Scale, windows and reduction to a tensor norm

Use the actual fitted tilt $v_{\rm fit}$ and the scale $W_*$
of (I11). The scalar ranges and the quadratic growth
of the log norms give $e^{-Cm}\le W_*\le e^{Cm}$. For each
allowed band, ${P_{\mathrm{w}}}(n)$ is the squared norm in sector $n$
after the two commuting contractions of W2 and the threshold
projector, and zero off the band. The windows act on $L$ and
on the occupation of the line $e_3$ orthogonal to $A,M$.
Orthogonality of the sectors gives $\sum_n{P_{\mathrm{w}}}(n)\le1$.
W10 supplies fixed $h_*>0,C_{10}$ such that
$\mathbb{E}_V(\sum_n{P_{\mathrm{w}}}(n)+{P_{\mathrm{pin}}})^{1+h_*}\le m^{C_{10}}W_*^{1+h_*}$,
where ${P_{\mathrm{pin}}}$ denotes the corresponding single pinned total in W3.

We prove the stronger conditional estimate $e^{-d_{\rm W}H}W_*$ with cap
$e^{C_2H}W_*$ on the range of $H$ in Appendix K. For the polynomial cap
use $H=\log(m+1)$ or a rounded logarithm and enlarge $C_2$.
The physical number band is unchanged in this assertion.
Fix integer cutoffs in the order given below. Use linear tapers in the two
central ranges of Appendix K, one through half-width, zero from full width on.
The W2 hypothesis is exponential squared-amplitude loss
$W_* e^{-c m}$ in mean over $V$ on removing far angles and removing the
third-mode window on near angles after the contour shift. Equations (I13)
and (I12) give on the latter

$$
\mathbb{E}_V\|\mathsf u_{r,L,\theta,\varphi}\|^2
\le m^C W_* e^{-cm[(r/m-x)^2+(L/m-\mu)^2+\sin^2\theta]} .
$$

These estimates use auxiliary trials. The actual vector is unchanged on
choosing the evaluation trial of Appendix K by (I10). The strict W2 quadratic
margin permits $\kappa_0$ as chosen there.
The central matched counts eventually have first window one.
The number of counts and ordered pairs at fixed physical densities is
polynomial (at most $O(m^3)$ including totals). The angle measures are
probability measures. Thus the $\ell^2$ amplitude error on the array of
totals, in root mean square in $V$ and units $\sqrt{W_*}$, is bounded by
$m^C(e^{-cm}+e^{-cK_0^2H})$ after changing $C,c$, by the triangle
inequality. The norm of the true array in these units is polynomial by
W10. For arrays $u,v$ the sum of absolute squared-norm differences is
at most $\|u-v\|_2(\|u\|_2+\|v\|_2)$, including after taking expectations
with Cauchy–Schwarz. We may therefore fix $K_0^2=O(1+d_{\rm W})$ to make this
error $\le e^{-(d_{\rm W}+5)H}W_*$.

By (I8), (I9) and (I10), the retained vector is the angle
integral of $\sqrt{D_r(B')}\mathcal W I_Q\Gamma(V)\chi_r$ times the
tapers and

$$
c(r,L;\theta,\varphi)=
\frac{(1+\nu)^{-k/4}\sqrt{g_r}\,2^{L/2}(L/2)!\,L^{-L/2}
e^{-iL\varphi} e^{m\Phi/2} {v_{\rm fit}}^{-r/2}}{\sqrt{D_r(B')}} ,
\quad
g_r=\lambda^r\frac{((k-2)/2)_{r/2}}{(r/2)!}.\tag{L1}
$$

Here $L>0$ eventually. In the angular measure fold $\theta$ modulo $\pi$
and shift $\varphi$ by $\pi$ on the second half. Since $L$ is even, the
two halves agree and the folded measure is uniform of mass one. The complex
shift of $\theta$ is applied before the tapers. The absolute coefficient
is at most $\sqrt{W_*}\exp(CP_0'H)$ by Appendix J (central packets).
In detail the log ratio of its square to $W_*$ differs by $O(\log m)$
from $m(E-E_*)$ of Appendix I at this trial, by Stirling. The empirical first
derivatives at the center vanish except for the $O(1/m)$ alignment
mismatch, and the Hessian in the three real variations is bounded by the
site log formula and the frame norms. This gives the asserted dependence
on $K_0$ even if the evaluation trial itself has no negative curvature.

After squaring, a pair contributes
$c(r,L)\overline{c(s,L')}\sqrt{T_rT_s}\,L_E$ times the tapers, with
$r+L=s+L'=n$. All estimates up to clipping can be restricted to typical
planes. Atypical planes have probability $e^{-\Omega(m)}$.
Their true weight costs $m^{O(1)}e^{-\Omega(m)}W_*$ by W10 and Hölder,
and their estimated weight at the cap costs at most
$e^{C_2H-\Omega(m)}W_*$. There is no plane test in the algorithm.
On typical planes $\mathbb{E} T_rT_s\le m^{C_T}$ by W5. W9 therefore bounds the
mean square cost of omitting counts and projecting, with only the above
coefficient, plane and count losses. Choose $A_1$ after these losses.

Set $d_1=\max(1,d_0)$, $\delta_1=\sqrt{d_1/m}$ and multiply the
*squared* Fischer norm on degree $b$ by $\delta_1^b$.
For $i+j=b\le d_0$ on typical planes,

$$
\|I_{ij}\|^2\le \exp[C(P_0'+K_3+1)H]\,\delta_1^{-b}.\tag{L2}
$$

Use (K3) for the input rank-one block at the transverse
boost with $\tanh(\sigma/2)=\delta_1$. All terms are nonnegative and
the diagonal and flat factors are at least one. The absolute spin
coefficients are bounded by $\omega_J$. Completing the square using the
input spin bound costs $CP_0'H+C m\delta_1^2$ in log and macroscopic
spins are exponentially suppressed since $\sigma=o(1)$.

If a measurement error tensor has squared weighted norm $F^2$ and is
independent of the final spatial rotation given the plane, restricting to
$E$ and projecting harmonically are contractions in each bidegree.
A fixed bidegree error after these operations has pairing second moment
at most $\|I_{ij}\|^2 F^2\delta_1^{-b}/h_{ij}$ by the irreducibility
proved in Appendix K and Haar averaging of the rank-one projector.
Here

$$
h_{ij}\ge {h'}^b/(2i!j!),\qquad
\frac{\sqrt{D_r({h'})D_s({h'})}}{D_{r-i}({h'}+i+j)}\le C^{b+1}.
$$

Indeed the subtracted fraction in the dimension is
$ij/[({h'}+i-1)({h'}+j-1)]=o(1)$, and the count increments in the last ratio
are uniformly bounded. The two inverse weights cost $(m/d_1)^b$,
canceled up to $C^b$ by the dimension since $i!j!\le d_1^b$.
Cauchy–Schwarz on the polynomially many bidegrees thus bounds the total
second moment cost by $\exp[C(P_0'+K_3+1)H] F^2$ before packet factors.
This use of rotation is on exact record data only.

#### Recovering the measurement by a sum of Gaussians

Use ambient sources $Z,Y$ restricted by an isometry into $E$ and its
complex conjugate respectively. Write $N$ for the local number operator
within a site trace and $b=\mathcal Y u'$ for a matched displacement.
Extract bidegrees $i-j=r-s$ from

$$
\begin{aligned}
&\int e^{-ir\xi-\|u'\|^2/2}\prod_{l=1}^m B_l(Z_l,Y_l)
\frac{\mathrm{d}\xi}{2\pi}\frac{\mathrm{d}^6 u'}{\pi^3},\\
& B_l(Z_l,Y_l)=\operatorname{tr}\mathcal W_{2,l}^\dagger\mathcal W_{1,l}
e^{i\xi N}D_{b_l} e^{a^\dagger Z_l}e^{Y_l a}.
\end{aligned}\tag{L3}
$$

Indeed the displacement integral inserts the matched vacuum projector
as in Appendix K, and the phase to its left selects count $r$. The trace forces
the other count to be $s$. The sources act only in $E$, so W4 removes
the other modes of $Q$. We approximate before restriction.
Coefficientwise cyclic traces are justified by the following bounds.

For a monomial $Z_l^pY_l^q$ denote its coefficient times $\sqrt{p!q!}$ by
$B_{l;pq}$. With $\rho_2=\mathcal W_{2,l}^\dagger\mathcal W_{2,l}$
and $\rho'_1$ the corresponding state after appending the phase and
displacement to $\mathcal W_{1,l}$, one has for $0<\tau'\le\tau'_0$

$$
|B_{l;pq}|^2\le
\operatorname{tr}\rho'_1\binom Np\,\operatorname{tr}\rho_2\binom Nq
\le C(\tau')^{-p-q}\exp(C\Delta_l^2+C\tau'|b_l|^2).\tag{L4}
$$

The two maps in Hilbert–Schmidt Cauchy–Schwarz are multiplied on the
right by creation powers $p,q$. Their squared norms divided by the
factorials give the two traces since $(a^\dagger)^p a^p/p!=\binom Np$.
Use $(1+\tau')^N\ge(\tau')^p\binom Np$.
On a click the normalized state from Appendix I following (I9) is bounded above
in positive order by $1/{v_{\rm fit}}$ times a displaced thermal state of mean ${v_{\rm fit}}/t$.
Its displacement has modulus at most $C(1+\Delta_l)+|b_l|$, since
$|A_l-M_l|$ is uniformly bounded there. At dark sites use the displaced
vacuum with the same bound. The thermal moment at number base $1+\tau'$
and displacement $d'$ is
$t(t-{v_{\rm fit}}\tau')^{-1}\exp[t\tau' |d'|^2/(t-{v_{\rm fit}}\tau')]$
by integration of its complex Gaussian coherent mixture. Choose
$\tau'_0$ with ${v_{\rm fit}}\tau'_0<t/2$. This proves (L4) and
the degree-zero coefficient separately has modulus at most one.

With $u_0=H/m$ as in Appendix K, use $\tau'=u_0^{1/10}$, $R_b=\sqrt m\,u_0^{0.48}$ and
$R_\phi=u_0^{0.44}$. Restrict the six real displacement coordinates
to $[-R_b,R_b]$ and taper the circular distances of $\xi$ and
$\varphi_1-\varphi_2$ from zero between $R_\phi/2$ and $R_\phi$.
For the logarithmic version one may use $\tau'=m^{-1/10}$,
$R_b=\log^2 m$ and $R_\phi=m^{-0.44}$. In the first phase put

$$
Q_l=n_lZ_lY_l+\tfrac12(\bar s'_l Z_l^2+s'_l Y_l^2),
\quad s'_l=e^{2i\varphi_1}s_l,\quad
A_l^0=B_l(0,0)e^{Q_l},\quad D_l^0=B_l-A_l^0 .
$$

A single auxiliary variable $\zeta'$ counts the sites at which
we choose $D_l^0$ in $\prod_l(A_l^0+\zeta'D_l^0)$. The difference
has zero constant term even when $B_l(0,0)=0$. On
$|\zeta'|\le\mathcal R=u_0^{-0.08}$ the product norm is bounded by
$e^{F_0H}$ with $F_0=C(P_0'+K_3+1)$, independently of the eventual
cutoff. Use $\mathcal R=m^{0.08}$ for the logarithmic version.
Supplemental Material, Sec. S12.1 proves the norm and tail bounds.

Cauchy's formula in $\zeta'$ for the product as one vector bounds the
norm error on setting $\zeta'=1$ after degree $k_0$ by
$2e^{F_0H}\mathcal R^{-(k_0+1)}$ when $\mathcal R\ge2$.
Thus for desired norm accuracy $e^{-A H}$ take

$$
k_0=\left\lceil\frac{(F_0+A+2)H}{0.08\log(1/u_0)}\right\rceil ,\tag{L5}
$$

or a fixed integer with $0.08(k_0+1)>F_0+A+1$ for the fixed-power version
with $H=\log m$.
Separate norm bounds on every subset would lose the cancellation that
this one auxiliary variable preserves. For example the central click
third moment is $(\sqrt {v_{\rm fit}} A_l)^3 R_l(1+R_l)/(1-R_l)^3$ by the displaced
thermal formula. On a fixed fraction it is bounded away from zero.
Bounding the product by the product of sums of the two norms with the
second weighted by $m^{0.08}$ would cost at least
$(1+c m^{0.08}\delta_1^{3/2})^{c'm}$, superpolynomial at logarithmic
cutoff.

**Sampling powers with explicit loss accounting.** For each outer tuple average independent uniform $\xi$ and six cube
coordinates. Weight by $(2R_b)^6 e^{-ir\xi-\|u'\|^2/2}/\pi^3$ and the
phase tapers. Its target is (L3) at those outer angles.

◦ `sm_cost.tex:sm:N182 (S12.1) / lines 7--126`

#### S12.1  Gaussian representation and analytic summation

We continue the proof of W11 in Appendix L. Cutting off
displacements and angles first gives a region where the terms
beyond quadratic order can be summed by counting corrected sites.

**Displacement and phase cutoffs.** For the growing accuracy version use

$$
\tau'=u_0^{1/10},\quad R_b=\sqrt m\,u_0^{0.48},\quad
R_\phi=u_0^{0.44}.
$$

Keep the six real displacement coordinates in $[-R_b,R_b]$ and apply
half-to-full linear tapers at $R_\phi$ in the circular distances of $\xi$
and $\varphi_1-\varphi_2$ from zero. For the fixed-power logarithmic cutoff
one may instead use $\tau'=m^{-1/10}$, $R_b=\log^2 m$,
$R_\phi=m^{-0.44}$, with the same proof.
Through total degree $d_0$ the number of ambient monomials is
$\binom{2m+d_0}{d_0}\le \exp[C_{K_3}H\log(\mathrm e/u_0)]$.
This number occurs only in an error bound. At most $d_0$ sites contribute
a nonconstant factor. Thus (L4) bounds the norm, apart from
$e^{C\tau'\|u'\|^2}$, by
$\exp[C_{K_0,K_3}H\log(\mathrm e/u_0)]$.
For large $m$ the bare Gaussian leaves $e^{-\|u'\|^2/4}$ or better.
The cube tail costs at most a constant times $e^{-R_b^2/8}$ times the
last norm bound, by retaining an integrable Gaussian.
Since $R_b^2/(H\log(\mathrm e/u_0))\to\infty$ this is smaller than
$e^{-A H}$ for any fixed $A$.

On the selected compact clicked sites at centered parameters and zero
displacement, changing the phase conjugates each map by number rotations.
The constant coefficient is a sum of unit phases with weights the squared
matrix entries of the unit map. The entry with output $n_o$ and input $n_i$
has phase $(n_o-n_i)(\varphi_1-\varphi_2)+n_i\xi$.
Entries $(1,0),(2,0)$ are nonzero since $Y_l\ne0$ there, and at least
one of $(1,1),(2,1)$ is nonzero since differentiating the two coherent amplitudes
would otherwise require both $1-\bar M_lY_l=0$ and $2-\bar M_lY_l=0$.
Thus equality of the phases forces both angle differences zero modulo
$2\pi$. Their weighted covariance matrix for these generators is positive
definite. Compactness, Taylor expansion at zero and continuity away from
it give a log modulus loss at least $c(|\xi|_{\rm circ}^2+ |\varphi_1-\varphi_2|_{\rm circ}^2)$. As in W9$'$, the loss survives
with a smaller $c$ and additive cost $C(\Delta_l^2+|b_l|^2)$ by
unit-vector distance and bounded derivatives. On any monomial at least
a fixed fraction of these sites retain degree zero. In the cube the total
cost is $O(P_0'H+R_b^2)$, while outside the inner taper the gain is
$\Omega(mR_\phi^2)$. This dominates both the cost and
$H\log(\mathrm e/u_0)$, giving the asserted phase truncation.
For the fixed-power widths the respective comparisons are
$\log^4 m\gg\log^2m$ and $m^{0.12}\gg\log^4m$.

**Analytic summation over corrected sites.** Use the first phase at the aligned center and define

$$
Q_l=n_lZ_lY_l+\tfrac12(\bar s'_l Z_l^2+s'_l Y_l^2),
\quad s'_l=e^{2i\varphi_1}s_l,\quad
A_l^0=B_l(0,0)e^{Q_l},\quad D_l^0=B_l-A_l^0 .
$$

This subtraction has zero constant even at a zero of $B_l(0,0)$.
Set $t_l=\Delta_l+|b_l|+|\xi|_{\rm circ} +(1+|A_l|)|\varphi_1-\varphi_2|_{\rm circ}$.
Then $\sum_l t_l^2\le C(P_0'H+R_b^2+mR_\phi^2)$.

On sites with $t_l$ below a small fixed threshold the factorial-normalized
coefficients of $D_l^0$ in degrees one and two are $O(t_l)$ and in higher
degree $d$ are bounded by $C^{d+1}$. For the latter use
(L4) at fixed $\tau'$ and the series for $e^{Q_l}$, since in degree $2v$ the sum of absolute coefficients is bounded by $C^v/v!$
and $\sqrt{(2v)!}/v!\le2^v$. For the former, at exact coincidence the
first moments vanish and the quadratic is $Q_l$ by W1. We detail why
the derivative comparison is uniform even at a large $|A_l|$.
At central parameters $\zeta_c,h_c$ with common phase write a perturbation
as $(z,\bar h')$ in the holomorphic variables of $S_l$.
Divide $S_l$ by its central norm and by $\exp(\bar h_c z)$.
The real log squared norm has zero linear term after this division.
Indeed differentiating the displayed squared norm gives
$2\operatorname{Re}(\bar h_c z)$ before it, by $h_c=e^{i\varphi_1}M_l$ and
$\zeta_c-{v_{\rm fit}} h_c=t e^{i\varphi_1}A_l$, including dark sites.
Its Hessian is uniformly bounded since the nonlinear log remaining after
the quadratic is $\log(1-t e^{-t|\widetilde A_l|^2})$ on clicks.
Hence the modified norm is bounded above and below on a fixed complex
polydisk. The same upper bound with any fixed input number power on the
right follows from the displaced thermal moment on that disk. Cauchy
estimates for the holomorphic maps give bounded derivatives on a smaller
polydisk, in these weighted Hilbert–Schmidt norms. This argument can
be made first on matrix entries and then on all finite unit tests by
Cauchy–Schwarz. Renormalizing is Lipschitz there up to a common scalar
phase. The scalar multiplies $B_l$ and $B_l(0,0)$ together.
Input rotation and displacement derivatives insert number or creation and
annihilation factors, bounded by the same fixed moments on a bounded
displacement disk, using $D_b^\dagger a D_b=a+b$.
The change of center from the second phase is at most
$C(1+|A_l|)|\varphi_1-\varphi_2|_{\rm circ}$. This proves the low-degree claim.

Put $\mathcal R=u_0^{-0.08}$. On $|\zeta'|\le\mathcal R$, in the squared
weighted norm used for (L2),

$$
\|A_l^0+\zeta'D_l^0\|_{\delta_1}^2
\le 1+C\{\delta_1^2+\mathcal R^2(\delta_1 t_l^2+\delta_1^3)\}
$$

on the small sites. Indeed the constant is orthogonal to positive degrees,
and summing $(d+1)C^{2d+2}\delta_1^d$ from $d=3$ costs $O(\delta_1^3)$.
On the other sites the same argument with (L4) gives

$$
\|A_l^0+\zeta'D_l^0\|_{\delta_1}^2
\le e^{C\Delta_l^2+C\tau'|b_l|^2}
(1+C\delta_1^2+C\mathcal R^2\delta_1/\tau').
$$

The number of such sites is at most a constant times $\sum t_l^2$.
These bounds multiply on disjoint variables and remain upper bounds after
total-degree truncation. In log scale $m\delta_1^2=d_1$,
$m\mathcal R^2\delta_1^3=O_{K_3}(m u_0^{1.34})=o(H)$,
$\mathcal R^2(\delta_1/\tau')\sum t_l^2 =O_{K_0,K_3}(m u_0^{1.12})=o(H)$,
and $\tau'\|b\|^2=O(m u_0^{1.06})=o(H)$.
In particular the norm of the product is $\le e^{F_0 H}$ with
$F_0=C(P_0'+K_3+1)$, independent of the eventual subset cutoff.
For the fixed-power widths take $\mathcal R=m^{0.08}$.
The last three costs there are bounded respectively by
$O(m^{-0.34}\log^{3/2}m)$, $O(m^{-0.12}\sqrt{\log m})$
and $O(m^{-0.1}\log^4m)$ for fixed width constants.

◦ `app_cost.tex:sec:cost (L) / lines 221--270`

In the sampling calculation $F_0$ is fixed before cutting off the number of corrected sites. In the Hilbert norm, the cross term of two independent centered draws has expectation zero by conditioning on either draw. This cancellation is performed at fixed outer angles for the inner mean and at fixed circuit for the outer mean.

The truncated product has norm $\le 2e^{F_0H}$ by the same contour
sum. The second moment in the Hilbert norm is at most $e^{F H}$
with $F=2F_0+C$, since $R_b=O(\sqrt m)$.
Independence makes the centered cross terms vanish, so averaging divides the mean squared fluctuation by the sample count. The cube volume and
the sum of tapers are bounded by fixed powers of $m$, so a spare
$C H$ in the norm exponent covers integration of bias.

Here is one explicit recipe for the integer budgets. Take $C\ge10$
large enough for the preceding inequalities and all fixed factors
described next, always enlarging it before choosing cutoffs.

**1.** Use $K_0$ as above. Let $L_1=C P_0'$ bound in units of $H$ the
log of the product of the squared packet-pair factor divided by
$W_*^2$, the plane second-moment bound, and the square of the number
of ordered tuples. Also include the combined spin sum for the unprojected
second moment. Each log is at most $C'P_0'H$ by the packet and spin
bounds and W5. Apply W9 with $A_1=L_1+2d_{\rm W}+20$.

**2.** Let $L_2=L_1+C(P_0'+K_3+1)$ also cover the input pairing estimate.
In (L5) take $A=L_2+d_{\rm W}+C+20$, including the cube
volume bound. Take at least $e^{(F+2A+4)H}$ inner samples.
After squaring the bias and adding variance the tensor error is at most
$e^{-2(L_2+d_{\rm W}+5)H}$ for large $m$, enlarging $C$ for the volume.
This error is independent of the final orientation at fixed outer
angles and plane. Thus W9 and the tensor pairing bound give squared
error $\le e^{-(2d_{\rm W}+8)H}$ in $W_*$ units on typical planes, including
the ordered sums, before outer sampling error.

**3.** The exact scalar at fixed angles has second moment after plane and
rotation averaging on the typical set bounded by $e^{L_1H}$ in those units
including the squared tuple count, by (J4). The approximating scalar
therefore has bound $e^{(L_1+3)H}$. Use at least
$e^{(L_1+2d_{\rm W}+16)H}$ independent outer samples per ordered pair.
Condition first on the circuit to divide the variance, then integrate on
the typical set. Triangle inequality over ordered tuples or Cauchy–Schwarz
with the squared tuple count gives summed absolute error $\le e^{-(d_{\rm W}+4)H}W_*$ for large $m$.

**4.** Clip each real coordinate at zero and at
$\min(1,e^{C_b H}W_*)$, with $h_* C_b>C_{10}+d_{\rm W}+6$.
The cost on the true array is at most
$m^{C_{10}} e^{-h_*C_bH}W_*$ by applying W10 to the sum. Divide by
the sum when it exceeds one. The removed mass is at most the previous
summed error because the true array has sum at most one. There are $O(m)$
coordinates, so use $C_2=C_b+3$ for large $m$. These choices give spare
powers for rounding and for finitely many alternative band endpoints.

The notation $C$ in this recipe can be instantiated by taking maxima and
sums of absolute constants in the cited bounds, including the reciprocal
loss constants. In particular $L_1,L_2,A,F$ and both sample exponents
are $O_{\alpha,\nu}(1+d_{\rm W})$, with no dependence on $k_0$.
No reciprocal of a likelihood is used.

◦ `app_cost.tex:sec:w2markers (L.3), eq:w2one (L6), eq:raw-contract (L7), eq:w2H (L8), eq:w2det (L9), eq:w2extract (L10) / lines 271--426`

#### L.3  Scalar contraction with eight markers

The following implementation also removes the per-correction power loops.
Write $g=\sqrt {v_{\rm fit}}$, $e_\xi=e^{i\xi}$ and temporarily suppress the site
index. Let $z$ be a coherent integration variable, $Z,Y$ the two sources,
$b$ the displacement and $L_z=Z+b$. On a click use $\gamma=1,0$ with
signs $+,-$, on dark only $\gamma=0$ with sign $+$. For each such term set

$$
\begin{aligned}
d_\gamma&=1-\gamma {v_{\rm fit}} e_\xi,\\
q_\gamma&=-|b|^2/2-\bar b Z-g\bar h_1 e_\xi L_z
+\gamma\bar\zeta_2(\zeta_1+g e_\xi L_z),\\
f_\gamma&=Y-\bar b-g\bar h_1e_\xi+\gamma g\bar\zeta_2 e_\xi,\qquad
l_\gamma=-g h_2+\gamma g(\zeta_1+g e_\xi L_z).
\end{aligned}
$$

Then the local term in $B_l$ including its sign is

$$
\frac{\operatorname{sign}_\gamma}
{\|S_1\|_{\rm HS}\|S_2\|_{\rm HS}d_\gamma}
\exp(q_\gamma+ f_\gamma l_\gamma/d_\gamma).\tag{L6}
$$

In fact the last four operators in the trace send $|z))$ to
$|e_\xi(z+Z+b)))$ times
$\exp(Yz-|b|^2/2-\bar b(z+Z))$. The two projected output coherent kets
pair to the positive exponential minus one on clicks and to one on dark
sites. Include the map prefactors and the trace density $e^{-|z|^2}/\pi$.
The exponent is $-d_\gamma|z|^2+f_\gamma z+l_\gamma\bar z+q_\gamma$,
whose integral is (L6) by completing the square or by
expansion under $\operatorname{Re} d_\gamma\ge 1-{v_{\rm fit}}>0$.
Each term is a scalar times the exponential of a polynomial of degrees
one and two, after taking out the constant. The same is true of $A_l^0$.
For subset $J$ of corrected sites take $D_l^0$ on $J$ and $A_l^0$
elsewhere. Expand each corrected factor into at most three terms by
(L6) and $-A_l^0$. Every resulting product has form

$$
c_* \exp(\tfrac12 (z,y)^T G(z,y)+b_*^T(z,y))
$$

in ambient source columns $z,y$, with $(z,y)$ denoting the stacked column.
$G$ is symmetric, supported on the two coordinates per site, and the scalar
is the product of the site constants. There is no division by $B_l(0,0)$.

**Projection and unnormalized input.** Put $P_E$ for the orthogonal projector on $E$ and define

$$
S_* =P_E(RR^T-f_1 f_1^T-f_2 f_2^T)P_E^T,\qquad
d_r^*=\frac{((k-2)/2)_{r/2}}{(r/2)!} .
$$

The normalized input sector on the residual modes before projection is
the homogeneous pair power divided by $\sqrt{d_r^*}$ by C1. Removing
the two real active directions subtracts the displayed two rank-one terms.
Projection in the ordinary tensor power compresses the symmetric matrix
by $P_E,P_E^T$. Thus $\widetilde\tau_r$ has polynomial
$[t^{r/2}]\exp(t w^T S_* w/2)/\sqrt{d_r^*}$.
In ambient coordinates a basis-free formula is

$$
P_E=Q_0 P_c
(P_c Q_0 P_c+MM^\dagger/\|M\|^2)_{\rm click}^{-1} P_c Q_0 .
$$

Indeed $Q_0P_c$ has kernel on clicks spanned by $M$ by W4 and $M\in\operatorname{ran} P_c\cap\operatorname{ran}(I-Q_0)$, and the inverse on the positive singular directions
divides by their squared singular values. This proves the formula by the
singular value decomposition.

The desired contraction in unnormalized form is

$$
\mathcal C_{ij}(X)=
\frac{\sqrt{D_r(B')D_s(B')}}{D_{r-i}({h'}+i+j)}
\left\langle H_{ij}(|\widetilde\tau_s\rangle\langle\widetilde\tau_r|),
H_{ij}(X)\right\rangle .\tag{L7}
$$

Its retained sum equals $\sqrt{T_rT_s}\,L_E^\#$ by W5, including at
zero projection by continuity of the unnormalized expression.
On bidegree $(i,j)$ use the harmonic projector

$$
\sum_{l=0}^{\min(i,j)}a_lP^lD^l,\qquad
a_0=1,\quad a_{l+1}=-a_l/[(l+1)({h'}+i+j-l-2)] .
$$

Applying $D$ cancels consecutive terms by the commutator, with the final
lowering zero, and the difference from the original vector is in $\operatorname{ran} P$.
This is the orthogonal projector. Move one projection to the other side
and each $P^l$ back as $D^l$. The pairing reduces to a sum of
two lowered Fischer polynomials with coefficients $a_l$.

**A precise marker layout.** Use commuting scalar markers $(x_1,x_2,x_3,x_4,p_1,p_2,t_1,t_2)$.
The first four mark the two source degrees of measurement and conjugated
input, the next two the lowerings and the last two the ket and bra pair
numbers. Use six independent ambient variable columns
$q=(z,y,u,v,w,w')$ of length $m$ each. Form the symmetric matrix $H_q$
and linear column $b_q$ from the polynomial

$$
\begin{aligned}
\tfrac12 q^T H_q q+b_q^T q
={}& \tfrac12(x_1z,x_2y)^T G(x_1z,x_2y)+b_*^T(x_1z,x_2y)
+x_3u^T w \\
&+\tfrac{t_1}{2}(w+x_4v)^T\bar S_*(w+x_4v)
+\tfrac{t_2}{2}(w')^T S_*w' .
\end{aligned}\tag{L8}
$$

Use a symmetric contraction matrix $V_q$ with only the following upper
blocks and their ordinary transposes, using the convention

$$
\begin{array}{c|ccccc}
\text{block}&(z,y)&(u,v)&(z,u)&(y,v)&(w,w')\\ \hline
V_q&p_1P_E&p_2\bar P_E&P_E&\bar P_E&I_m
\end{array}
$$

To verify the layout, take any isometry $J:\mathbb{C}^{h'}\to E$ temporarily.
The two source embeddings on the measurement are $J,\bar J$.
On the conjugated input they are $\bar J,J$. A derivative pair on
two embedded sources therefore contracts with the product of the first
embedding and the transpose of the second. This gives the four
$P_E$ or $\bar P_E$ entries. On a ket the annihilation exponential
translates the polynomial variable and the creation exponential multiplies
by the indicated linear exponential. In the conjugated trace of
$|\widetilde\tau_s\rangle\langle\widetilde\tau_r|$ the ket matrix is
$\bar S_*$ and the bra matrix $S_*$. The internal factorial pairing
between $w,w'$ uses the full ambient identity because the sector vectors
already have the projections. The two cross-source blocks give factorial
pairing of the remaining slots. This follows directly from
$[\exp(\partial_z\partial_u)z^a u^b]_{0}=\mathbf{1}_{a=b}a!$.

Set $A_q=V_q H_q$ and define the formal scalar

$$
\begin{aligned}
\mathcal Z&=\det(I-A_q)^{-1/2}
\exp(\tfrac12 b_q^T(I-A_q)^{-1}V_q b_q),\\
\log\mathcal Z&=\sum_{l\ge1}\frac{\operatorname{tr} A_q^l}{2l}
+\tfrac12 b_q^T\sum_{l\ge0}A_q^l V_q b_q .
\end{aligned}\tag{L9}
$$

It equals
$[\exp(\tfrac12\partial^T V_q\partial) \exp(\tfrac12 q^T H_q q+b_q^Tq)]_{q=0}$.
For a real positive definite covariance this identity follows by integrating
against the centered Gaussian. Its linear generating function is
$\exp(v^T V_qv/2)$, so monomial integrals agree with the differential
operator by comparing coefficients. Completing the square for small real
symmetric $H_q$ gives the first line. Each Taylor coefficient in the
quadratic and linear entries is polynomial in the covariance entries, by
the second line or the finite differential calculation. Equality on a real
open set proves it for all complex symmetric entries coefficientwise.
Every quadratic and every linear term in (L8) has positive
degree in $x_1,\ldots,x_4,t_1,t_2$. Hence after substitution the constant
matrix of $I-A_q$ is the identity and the determinant root has constant one.
There is no analytic convergence or condition-number assumption on $A_q$.

For a scalar term $c_*$ return the contribution

$$
\frac{c_*\sqrt{D_r(B')D_s(B')}}{
D_{r-i}({h'}+i+j)\sqrt{d_r^*d_s^*}}
\sum_{l=0}^{\min(i,j)} a_l(l!)^2
[x_1^i x_2^j x_3^i x_4^j p_1^l p_2^l t_1^{s/2} t_2^{r/2}]\mathcal Z .\tag{L10}
$$

Each $l!$ comes from one lowering exponential. This formula proves the
conjugation order and includes the unprojected sector normalizations.
The inner-product convention in (L7) is essential.

◦ `app_cost.tex:sec:w11-procedure (L.4), eq:slots (L11) / lines 427--501`

#### L.4  Evaluation in algorithmic order

A polynomial entry is a dense array on the box
$(d_0,d_0,d_0,d_0,d_0,d_0,s/2,r/2)$, including zero indices,
in lexicographic or mixed-radix order. It has

$$
W=(d_0+1)^6(1+s/2)(1+r/2)\tag{L11}
$$

slots. Multiply by convolution, dropping any sum of indices outside
the box. No index can subsequently decrease. With
$R_0=4d_0+(s+r)/2$, powers beyond $R_0$ contribute zero by the
positive-degree observation. In particular truncation by this bound
retains every required term. The coefficient extraction in the last step is Eq. (L10).

```
Contract(r,s,site terms)
    assemble c*, Hq, bq and Vq as in the marker layout
    A = Vq Hq
    F = 0
    P = identity
    for order = 1,...,R0
        F += transpose(bq) * P * Vq * bq / 2
        P = P * A
        F += trace(P) / (2 * order)
    Z = 1
    P = 1
    for order = 1,...,R0
        P = P * F / order
        Z += P
    sum the extracted coefficients on i+j <= d0 and r-i = s-j >= 0
    return that sum
```

The first sum through $A_q^{R_0-1}$ in the linear contribution suffices
since both linear sources have positive marked degree.
For a joint query the following is the real algorithm prior to the digital
rules. All averaged samples use fresh coins.

```
Query(circuit,mask,band)
    fix one T8 candidate before estimator coins, or return zero
    compute matched record, PE and S*, initialize all totals to zero
    for even n in band
        for ordered nonnegative even splits r+L=s+L'=n
            skip if |r-s| exceeds the first cutoff or a count taper is zero
            repeat the outer budget
                sample two folded angles and two full phases independently
                shift angles, form count and real-angle tapers
                repeat the inner budget
                    sample a full phase xi and six uniform cube coordinates
                    form displacement and phase tapers
                    compute the one-site constants and exponentials
                    y = 0
                    for each subset of sites of size at most k0
                        for each signed choice at the selected sites
                            y += Contract(r,s,chosen product)
                    record y times phase tapers and the measure factor
                record inner mean times packet pair and outer tapers
            add the outer mean to coordinate n
    clip real parts and normalize excess mass, round down and return
```

Here the measure factor is $(2R_b)^6 e^{-ir\xi-\|u'\|^2/2}/\pi^3$
and the packet pair is $c(r,L)\overline{c(s,L')}$ from
(L1). The sum in `Contract` uses the
coefficient of the computed $Z$ in (L10).
Angles after folding, including the phases used in the phase test, use the
same representative. Work with zero off the chosen band. T8 and the
sampler switch are external to the fixed-record subroutine.
For uniform draws one can skip a term with a zero taper, or compute it on
the surrounding bounded domain and multiply by zero. The analytic
error proof is on the sum over subsets before contraction. The subset
enumeration is deterministic. We sum over all subsets of the specified sizes.

Supplemental Material, Sec. S12.2 derives the bit budget including error propagation through
the polynomial arithmetic and the comparison of nearby readings.
In particular the absolute rounding loss can be made smaller than
$2^{-m^2}$ on the guarded computation.

◦ `sm_cost.tex:sec:w11-bits (S12.2), sm:N597 (S12.2), eq:w2tight (S70), eq:bitrec (S71) / lines 127--377`

#### S12.2  Absolute bit budget

*Proof.*  For the finite evaluation in W11 we bound absolute rounding
errors even when signed terms nearly cancel. All exponents in
the following conservative implementation are upper bounds.
Use $R=C_R(m+1)^2$ with a fixed integer $C_R\ge2^{16}$ large enough to
bound by $R/4$ every dimension, count, marker order, $R_0$, and integer
index in a local factorial or power. Include in $C_R$ upper bounds on
all scalar data ranges, reciprocal fixed gaps, their fixed products in
the primitive formulas, and the fixed schedule constants. This is an
internal work bound, unrelated to the external precision.
For the growing schedule it suffices to treat $H/m$ below a small fixed
constant and the asymptotic estimates are used only along $H=o(m)$.
For an implementation with a fixed power promise the excluded sizes
belong to the finite fallback.

**Operations.** Use $N_i,N_o$ inner and outer samples. Set

$$
S_0=\sum_{j=0}^{\min(m,k_0)}\binom mj3^j,\qquad
N_{\rm op}=R^{30}(1+N_i)(1+N_o)(1+S_0).
$$

One matrix product costs at most $O(R^3 W^2)$ scalar operations,
$W\le R^8$, and a contraction costs $O(R^{20})$ by the two power loops
and coefficient extractions. Specifically precompute $V_qb_q$ once
and use successive $P$ in the first loop for both the trace and linear
term. There are $O(R)$ dense products or matrix-vector and scalar products,
so $O(R^4 W^2)$ suffices, bounded by $O(R^{20})$. This includes construction of the dense
matrices and at most $R^3$ extracted triples. Generate a subset in
increasing order and its choices by counters with $O(m)$ work per
output. The $O(m^3)$ ordered counts, matrix preparations, draws,
averages, tests and bookkeeping fit in $N_{\rm op}$ with the stated
slack. Here one elementary evaluation, a rounded inverse of a primitive
matrix, or a uniform coordinate can be counted as a scalar operation
before paying its bit cost below.
For fixed $k_0$, $S_0\le(k_0+1)(3m)^{k_0}$.
If $N_i\le C(m+1)^{n_i}$, $N_o\le C(m+1)^{n_o}$ this gives exponent
$60+k_0+n_i+n_o$ in $m+1$. With (L5) use

$$
x^{k_0}S_0\le(1+3x)^m\le\exp(3H),\qquad x=H/m\le1.
$$

Indeed multiplying a term with $j\le k_0$ by $x^{k_0}$ costs no more
than multiplying by $x^j$, and extending the latter sum only increases it.
Thus $\log S_0\le3H+k_0\log(m/H)=O(H)$.
The constants in $O(H)$ depend on $d_{\rm W}$ when that exponent is varied.
For the version with a fixed $d_{\rm W}$ and variable $H$ they are independent
of the allowed accuracy power. In either schedule
$\log_2(N_{\rm op}+2)\le R^2$ eventually. The bit analysis uses this
logarithm, even when the number of samples is large.

**A smaller arithmetic bound at fixed powers.** It is useful to keep the actual dimensions in this count. Let
$M=m+1$, $L_m=1+\log M$. Then $W=O(M^2 L_m^6)$ and $R_0=O(M)$.
There are $O(M)$ matrix products and matrix-vector or scalar products
of dimension at most $6m$ per contraction. Even dense multiplication
therefore costs $O(M^8 L_m^{12})$ scalar operations per signed product.
At most $O(\sqrt M L_m)$ totals lie in the band.
For each such total at most $O(\sqrt{M L_m})$ residual counts $r$
meet the central taper, and only $O(L_m)$ choices of $s$ meet the
difference cutoff. The other two counts are then fixed. One may scan
all $O(M^3)$ triples to select these. Forming the input matrices,
projector by a dense solve, and the scalar and site data also fits
within the contraction count, charging an elementary function as one
arithmetic primitive. This gives

$$
O\big(M^9 L_m^{15}(1+S_0)(1+N_i)(1+N_o)\big)\tag{S70}
$$

arithmetic operations per vector after T8, using constant-many index
operations per marker addition. Stream the tuples and signed products.
Keep only a constant number of dense matrix polynomials and the scalar
accumulators, hence $O(M^4 L_m^6)$ working scalar slots apart from
primitive scratch and control. For fixed power exponents the absolute
bit rules below cost $O(R^{240})$ per scalar even allowing separate
elementary scratch work. With indexed arrays one thus obtains, for
example, $O(M^{490+k_0+n_i+n_o})$ bit operations by absorbing
$L_m^{15}=O(M)$. We retain the larger $R$-based bounds in the table
to include the growing-$H$ estimates without a change of notation.
For comparison, tabulating all ambient scalar monomials of degrees
through $D=\lceil c\log m\rceil$ with fixed $c>0$ uses
$\binom{2m+D}D=\prod_{j=1}^D(2m+j)/j\ge (2m/D)^D$ slots.
This one array already has log size $\Omega((\log m)^2)$.

**Primitive values and domains.** Use polynomial-size guards for all input ranges, strict rational lower
bounds on positive denominators, and the exact integer feasibility tests.
At an accepted exact record there is a fixed positive margin on
${v_{\rm fit}},t,\lambda,x,\mu$ and the frame normalizations after scaling.
By W4 the click inverse has a fixed spectral gap. If the matrix
perturbation is below half the gap, the inverse norm is at most twice the
old bound by the geometric series, and the identity
$B^{-1}-A^{-1}=B^{-1}(A-B)A^{-1}$ controls sensitivity.
Use exact elimination on rounded dyadics with a rational singular-value
guard and round once. All scaled entries are bounded by $C\sqrt m$.
A restriction to central counts with $r,L>0$ can be guarded by larger
fixed density intervals whose boundaries are outside the taper support.
The elementary formulas may be evaluated on the full folded angle
interval and phase circles and throughout the cube. Complex sines
and cosines have bounded imaginary arguments. The denominators of the
local analytic terms satisfy $|d_\gamma|\ge t$ and the squared site
norms are at least $\min(1,{v_{\rm fit}}/t)$.
In evaluating $\log\|S_l\|^2$ use the quadratic plus
$\log(1-t e^{-t|\widetilde A_l|^2})-\log t$ on clicks.
The remaining logs are at positive bounded density ratios or explicit
positive integers. Compute powers of positive scalars of order at most
$R$ as logarithm times the integer followed by exponentiation, or by
the listed factorial formulas. No log of a canceled coefficient occurs.

For explicit slack one can take $L_0=R^8$ to bound the base-two log of
the absolute values plus one, the Lipschitz bounds plus one and the inverse
margins plus one for the primitive quantities. Here primitives end at
the site constants and their linear and quadratic coefficients,
the packet and scale scalars, compact projectors, and dimension,
factorial and taper factors. To see sufficiency, on the doubled bounds
the field, frame, displacement and packet coordinates and their first
variations under unit component errors are bounded by $R^2$ from the
linear sums and fixed-gap divisions. In particular a normalized column
uses the length lower bound before division, and the inverse formula
above costs at most an additional matrix dimension per matrix norm.
The local exponents are quadratic in these data with fixed-gap
coefficients, with magnitude and derivative bounded by $R^5$ after
enlarging $C_R$. Summing at most $m$ such terms and differentiating
the positive logs costs at most $R^6$ using the rewritten formula.
Factorials use at most $1+R\log_2 R$ bits, as do half-integer rising
products up to a constant factor. Scalar products and reciprocals of
the fixed number of elementary exponentials and norms in a primitive
have log size and derivative log at most $R^8$ by these bounds and the
lower margins. They can also be evaluated by taking out real log scales
before forming products. The perturbation bound includes the individual
elementary evaluations within a primitive, by the same product and
reciprocal inequalities, using half-margins. Tapers are Lipschitz
with constants bounded by $R^2$ after increasing $C_R$. Use circular
distance, a Lipschitz function on the circle. If a perturbed parameter
moves across the support edge, extend the bounded formula through it
and multiply by the continuous taper. The count guarded at zero is never
near its support at large size.

**Rounding an entire series.** Use fixed-point absolute rounding after real arithmetic operations.
One common majorant for magnitudes and first perturbations after a layer is
$2^{L_d}$ with

$$
L_{d+1}=4096 R\left[L_d+10\lceil\log_2(R+2)\rceil+
\lceil\log_2(N_{\rm op}+2)\rceil+1\right].\tag{S71}
$$

Here a layer can be a product of at most $R$ prior scalar or matrix
arrays, a sum of their successive powers with bounded scalar coefficients,
or a sum of at most $N_{\rm op}$ prior entries or such products.
Products in a power loop must use successive multiplication by a fixed
prior array. For example one coefficient of a length-$R$ product is
a sum with at most $(R+2)^{10R}$ choices of indices and marker slots.
Complex multiplication adds at most $2^{2R}$ absolute terms. With
$2^{L_d}+1$ as prior bound, a derivative marks one factor and uses
the prior variation bound there. For a rounding injected into any
partial product only the suffix propagates it, with at most the same
choices and lengths. The recursion $P_l=P_{l-1}F/l$ has this property
as well since $1/l\le1$. An error in a partial sum has coefficient one
in the rest of that sum. These counts, scalar coefficient factors,
the number of sum terms and the factor $R$ for the marked position fit
in (S71), including a margin of one at every intermediate.
This argument uses product length inside each power loop. Iterating a
worst-case product-size recurrence once per scalar gate could give a
spurious exponential bit bound.

For specificity use at most twelve layers after primitives. Form $c_*$
and the arrays in (L8), then $A_q,V_qb_q$, then powers,
then contractions and the trace-log sum, then the scalar exponential
series, the harmonic extraction with its factorial factors, the subset
sum, the weighted inner sum, the packet product with outer sum, and the
ordered count sum. For the final two layers allow the cap calculation
and the reduction of excess mass. The coefficients $a_l$ can be formed
by a single product of the explicit rational factors, or as primitives
by integer products. Averaging divides by exact positive sample counts.
For excess mass divide by $\max(1,\sum y_n)$ on the nonnegative clipped
array. This has a fixed denominator floor, and each min or max operation
is Lipschitz in both arguments. For all these layers let $L=L_{12}$,
which is $O(R^{20})$ when $\log_2(N_{\rm op}+2)\le R^2$.
For instance this controls cancellation of a signed sum of $S_0$ large
values even if the exact answer is zero.

**Working and output precision.** Put

$$
\begin{aligned}
b_{\rm out}&=m^2+8\lceil\log_2(m+2)\rceil+16,\\
b_{\rm work}&= b_{\rm out}+2L+2\lceil\log_2(N_{\rm op}+2)\rceil+16 .
\end{aligned}
$$

Use $L+3$ sign and integer bits and $b_{\rm work}$ fractional bits
per real component, and $b_{\rm work}$ fair bits per uniform
coordinate. Couple the latter to truncations of ideal uniforms. With
each primitive evaluation and scalar rounding error at most
$2^{-b_{\rm work}}$ and record input error smaller than this, telescoping
at every intermediate gives at most
$N_{\rm op}2^{L+2-b_{\rm work}}<2^{-b_{\rm out}-4}$.
Consider stopping at a first violation of a margin. Up to that step
all perturbations lie in the enlarged domains used in the
recurrence, and the estimate is smaller than half any compulsory
margin, including reciprocal margins as small as $2^{-L}$.
The resulting contradiction excludes such a stop on admissible data.
Failed guards, time or storage overflows give zero on other inputs.
Use the upper cap rounded *down* from a lower enclosure, obtained by
subtracting the absolute error bound from its approximation and taking the
positive part. Clip and round each coordinate down to $b_{\rm out}$.
If their sum exceeds one divide by that exact dyadic sum and round down
again using integer arithmetic. The cap error and the two grid errors are
$O(2^{-b_{\rm out}})$ per coordinate. The map $y\mapsto y/\max(1,\|y\|_1)$ on nonnegative arrays has $\ell^1$ Lipschitz
constant two by adding and subtracting the same-denominator fraction.
Thus the entire final discrepancy is below $2^{-m^2}$ for large $m$.
As $W_*\ge e^{-Cm}$ this fits the reserved slack. For the bit cost use exact multiplication into a double-length
temporary before rounding any two fixed-point operands. A rational
coefficient multiplication or division is rounded by integer division
with remainder on a bounded multiple of the operand lengths.
Powers of a prior array use a fresh accumulator of the same precision
for each output coefficient. These rules include complex coefficients
by real and imaginary components. The comparison is
pointwise in the coupled coins for every reading of each exact record,
which permits the supremum in W11 after taking the rotation mean square.

Set $p_m=p_{\rm test}(m)$ in T8. Choose this polynomial at least
$b_{\rm work}+L+\lceil\log_2(N_{\rm op}+2)\rceil+16$ and at least $m^2$.
For example take an integer multiple of $R^{22}$ by the preceding
bounds. T8 uses $2^{-3p_{\rm test}}$ as residual target,
$2^{-2p_{\rm test}}$ as test and errors at most $2^{-4p_{\rm test}}$.
By its inverse and slack conclusion this gives record data within
$2^{-p_{\rm test}}$ of the exact data, even after choosing any passing
candidate. Use T8's $b_s$ for propagation through all $N_F$
steps. The spectral start uses $b_s$ plus the directional guards
of Sec. S15.2.2. These choices follow the contraction
precision, so $p_{\rm test}$ is fixed before the solver is costed.

**Finite schedules.** Use integer $H$ for an adaptive budget, for instance
$\lceil\log_2((m+1)/\tau)\rceil$ where $\tau$ is a power of two in $(\epsilon\delta/512,\epsilon\delta/256]$ as in `main.tex:sec:proof-main`.
Take integral upper bounds on exponents in powers of two,
using $2^{\lceil2b\rceil H}$ in place of $e^{bH}$ for sample counts
or cap multipliers (adjust $C_2$ upward). In (L5)
one may use $\frac12\lfloor\log_2(m/H)\rfloor$ as a positive lower
bound on $\log(m/H)$ when $m/H\ge2$. The powers in the taper widths
are rational. Evaluate them to the working precision, with errors
covered by the Lipschitz estimate. For the fixed-power schedule take
integer powers of $m+1$ and round $K_i\log m$ up from rational upper
enclosures within one. This changes either integer cutoff by at most
two, already allowed in W9. Compute the two real band endpoints once from the internal
mean and enclose each to absolute error below $1/4$. Round inward
(ceiling on the left and floor on the right) before restricting to
even counts. Each endpoint may differ by one from the ideal integer,
so there are at most nine pairs. Use the enlarged band of W2 for all
split estimates and the band shrunk by two for the generating-function
tail in T7. Sum the fixed-pair charges over the nine possibilities.
These rules require
no exact comparison with an unknown real. This proves W11. □

◦ `sm_cost.tex:sm:five-markers (S12.5), eq:w2five (S72) / lines 711--750`

**Optional storage identity.** The sampled proof and bit caps above use the full box (L11). The storage observation in `main.tex:sec:weights-main`, lines 691–696, uses the identity below. This substitution does not enter the error budget or require the precision refinement W11b.

#### S12.5  Five markers for the same extraction

There is a further reduction of the storage bound. In (L8)
and (L9) make the substitution

$$
x_1=x_3=X_1,\qquad x_2=x_4=X_2,\qquad t_1=t_2=T_0,
$$

retaining $p_1,p_2$. Call the resulting scalar series $\mathcal Z_5$.
For any target $r-i=s-j\ge0$ and $0\le l\le\min(i,j)$,

$$
\begin{aligned}
&[x_1^i x_2^j x_3^i x_4^j p_1^l p_2^l t_1^{s/2}t_2^{r/2}]\mathcal Z
\\
&\quad=[X_1^{2i} X_2^{2j} p_1^l p_2^l T_0^{(r+s)/2}]\mathcal Z_5 .
\end{aligned}\tag{S72}
$$

To prove uniqueness in this coefficient sum, use the differential
contraction identity, before substituting. Every surviving term pairs
all variables. If $l$ contractions use each of the $(z,y)$ and $(u,v)$
blocks and $a_1,a_2$ use $(z,u),(y,v)$, the four source exponents
must be

$$
l+a_1,\ l+a_2,\ l+a_1,\ l+a_2.
$$

The two merged exponents therefore fix these at $i,j,i,j$.
For pair exponents $t_1^{b_1}t_2^{b_2}$ the number of $w$ variables
is $i+2b_1-j$, counting one per $u$ and deleting one per $v$
in the shifted pair term. The number of $w'$ variables is $2b_2$.
Thus $2(b_2-b_1)=i-j=r-s$. The merged sum
$b_1+b_2=(r+s)/2$ determines $b_1=s/2$, $b_2=r/2$. This proves
(S72) including zero degrees. Positive degree in the
non-lowering variables is preserved, so substitution is well defined
even before truncating the power loops.

Apply the same pseudocode on the box with upper indices
$(2d_0,2d_0,d_0,d_0,(r+s)/2)$. For a fixed pair one can replace
$d_0$ in the first and second upper indices by the respective maxima
of retained $i,j$ and in both lowering indices by their minimum,
returning zero if there are no targets. This is coordinatewise
truncation after merging. The unchanged power cap $R_0$ suffices.
Write $W_5=(2d_0+1)^2(d_0+1)^2(1+(r+s)/2)$ for the first box size.

<a id="step31"></a>

### 31 · Corollary 14 · A coordinate before rescaling

Uses entries [18](#step18), [26](#step26), [29](#step29), [30](#step30)  ·  [Back to the list](#sec3)

◦ `app_cost.tex:int:coordinate (14) / lines 502--533`

**Corollary 14 (W11 at one supplied total before transfer).** With the same common choices as W11, freeze the good aligned record
and both integer endpoints. For any supplied even $n$ in this band
take the clipped, downward-rounded coordinate $z_n$ before any
rescaling of the vector. For any requested $D_1>0$ choose the W11
budgets at $d_{\rm W}=D_1+3$. With a common cap exponent $C_2$,

$$
0\le z_n\le\min(1,m^{C_2}W_*),\qquad
\mathbb{E}_V\sup_{\rm readings}\mathbb{E}_{\rm coins}
|z_n-P_{{\rm w},n}|\le m^{-D_1-3}W_* .
$$

All coordinates use the same candidate chosen before the estimator
coins. This estimate is independent of T9 and of the sampler.

*Proof.*  Restrict the ordered tuples in the preceding calculation to
$r+L=s+L'=n$. For the W2 omissions use the squared amplitude error
at this coordinate, bounded by the sum over all totals. Passing
to probabilities uses $|\|u\|^2-\|v\|^2|\le \|u-v\|(2\|u\|+\|u-v\|)$ and Cauchy–Schwarz.
On typical planes the W9 and tensor errors and the outer variance
were charged in absolute value or mean square with the entire
tuple count. Restriction to this subset only decreases those
majorants. On the complement use W10 for the target and the
common cap for the estimate. The same W10 moment controls clipping
since $P_{{\rm w},n}\le{P_{\mathrm{w}}}$. All bounds hold before normalizing
excess total mass. Couple each allowed reading to the exact-record
calculation at the same $V$ and coins as in Supplemental Material, Sec. S12.2.
The uniform absolute discrepancy is below $2^{-m^2}$, absorbed by the
spare powers since $W_*\ge e^{-Cm}$. Thus the supremum of the
mean coin errors is dominated at each $V$ before integration.
The same argument with $H$ gives $e^{-(D_1+3)H}W_*$ and the
corresponding exponential cap. □

<a id="sec11"></a>

## 11. Integrating over roots and removing the windows

<a id="step32"></a>

### 32 · T1–T3 · Incidence measure, reference mass and determinant

Uses entries [X1](#stepX1), [04](#step04), [05](#step05), [06](#step06), [15](#step15)  ·  [Back to the list](#sec3)

Write $\mathrm{d}\Lambda_v$ for the reference base measure on the right of (M1), namely counting masks, integrating $\varrho_v(w)\mathrm{d}^{2m}w$ and taking the prescribed input direction law of $Y'$. Use $\mathrm{d} b$ for the conditional sphere law of the third image. At a base denote the remaining Haar identification of the two complex complements of the prescribed pair by $\mathcal T$. It has dimension $m-2$. Factoring it into the third image and the remaining rotation gives $(b,V)$. The determinant will enter exactly once. All densities here are at fixed $v$ and use the unnormalized counting of roots on the left of (M1).

◦ `app_transfer.tex:sec:Kmeasure (M.2), lem:rootint (T1--T3), lem:T1 (T1--T3), lem:T2 (T1--T3), lem:T3 (T1--T3), eq:T1 (M1), eq:T3 (M2), eq:T2 (M3) / lines 230--274`

#### M.2  Integration over the regular incidence set

The search selects a root after observing the circuit. To
integrate over such choices, we first sum over all regular
roots and then disintegrate at a fixed record.

**Lemma T1–T3 (root measure, reference mass and clipped determinant).** For nonnegative measurable $G$ supported on the base locus,

$$
\int G\,\mathrm{d}\mathcal R_v
=\sum_S\int\mathrm{d}^{2m}w\,\varrho_v(w)
\int\mathrm{d}\pi_w(Y',b)\int\mathrm{d} V\,|\det_{\mathbb{R}}J|G .\tag{M1}
$$

Here $\varrho_v(w)$ is the density of $F$ at zero given $S,w$ with Haar
$U$. The conditional law $\pi_w$ is given below. At singular points on
the right set the integrand to zero.
For each $\eta>0$, at sufficiently small fixed base tolerance,

$$
\sum_S\int\mathrm{d}^{2m}w\,\varrho_v(w)\int\mathrm{d}\pi_w\, W_*\le e^{\eta m}.\tag{M2}
$$

All such reference integrals are restricted to the indicated base
locus. For fixed sufficiently small $\kappa>0$, put
$\mathsf J=\sum_{i=1}^{2m}\log\max(s_i(J),\kappa)$ and
$M_0=\mathbb{E}_V\mathsf J$ at a record, with $s_i$ singular values. Uniformly
even for arbitrary $b$, with sufficiently small fixed base tolerance,

$$
|\det_{\mathbb{R}}J|\le e^{\mathsf J},\qquad \lvert M_0\rvert\le\eta m,\qquad
\Pr_V(|\mathsf J-M_0|>y)\le2e^{-c_\kappa y^2}\quad(y\ge0).\tag{M3}
$$

The determinant inequality is equality if $\|J^{-1}\|\le1/\kappa$.
These estimates hold before testing $b$ or imposing alignment.

At fixed $S,w$ start with $Y'$ uniform on the sphere of
squared radius $\|\mathcal B\|^2$. The two real active lengths,
the angle between their directions and the remaining length
are constrained by matching the Gram matrices of $(Y',L_vY')$
and $(\mathcal B,w)$. Given these scalars, take the active
directions uniformly at the prescribed angle and the inactive
direction independently and uniformly. Match the two pairs,
then draw $b$ uniformly on the remaining complex sphere. This
defines $\pi_w$. Only the rotation $V$ remains.

◦ `sm_transfer.tex:sm:K265 (S13.1) / lines 9--177`

#### S13.1  Root measure, determinant and divergence

*Proof.*  Let $H_B=\|\mathcal B\|^2$. At fixed $S,w$ the vector $Y'$ is uniform
on the complex sphere of squared radius $H_B$. Write $p_s$ for its
three squared-length fractions, $L_s=L_v(s)$ for this calculation,
and $\xi$ for the cosine between the real active lists. Gaussian polar
coordinates give the Dirichlet density $d_m(p_s)$ with parameters
$(k/2,k/2,m-k)$ in $p_+,p_-$, and independently the density

$$
a_k(\xi)=\frac{\Gamma(k/2)}{\sqrt\pi\,\Gamma((k-1)/2)}
(1-\xi^2)^{(k-3)/2}.
$$

For $w'=UL_vY'$ let $y=\mathcal B^\dagger w'/\sqrt{H_B}$ and
$r=\|w'\|^2-|y|^2$. Then

$$
y=\sqrt{H_B}\left(\sum_s p_s L_s+
i(L_--L_+)\sqrt{p_+p_-}\,\xi\right),\qquad
r+|y|^2=H_B\sum_s p_s L_s^2 .
$$

Solving at $w'=w$ is unambiguous. The absolute Jacobian to
$(\operatorname{Re} y,\operatorname{Im} y,r)$ equals

$$
\mathcal D=H_B^2\sqrt{p_+p_-}\,|L_--L_+|
\prod_{s<s'}|L_s-L_{s'}|.
$$

Indeed add $|y|^2$ to the last coordinate, expand in the $\xi$ column
and use $p_0=1-p_+-p_-$ in the remaining two rows.

By F8, in the limit of tightening the base tests,

$$
(H_B,\mathcal B^\dagger w,\|w\|^2)/m\longrightarrow
(z(z+c\gamma),zq,q).
$$

The middle entry is always real. The solution has $\xi=0$ and
$H_B p_s/m\to f_s z(z C_s+c\gamma)$. Indeed summing the proposed
values with factors $1,L_s,L_s^2$ gives the three limits, using
$1-zL_{a_0}(s)=\gamma/(zC_s+c\gamma)$ and $\langle L_{a_0}\rangle=0$.
All lengths and $r/m\to r_0=q\gamma/(z+c\gamma)$ have positive
normalized margins. The input lists, rescaled by $\sqrt m$, are
orthogonal with lengths bounded above and below. The coefficient
matrix taking them to the scaled columns $A,M,Z$ is invertible with
a common inverse bound by $1+cL_s>0$ and $L_+\ne L_-$. This proves
the asserted frame margins.

Given the scalars, take the two active directions by uniform real
rotations at the given cosine and the inactive direction uniformly
and independently. Given $Y'$, the perpendicular direction of $w'$
is uniform on the complex sphere in dimension $m-1$, independent
of these orientations, by Haar invariance fixing $\mathcal B$.
Its Lebesgue volume per unit $r$ and probability angle is
$\pi^{m-1}r^{m-2}/(m-2)!$. At zero of $F$ fix this direction to be
that of the perpendicular part of $w$. The remaining isometry
$\mathcal T$ after matching $Y',L_vY'$ to $\mathcal B,w$ is Haar
in dimension $m-2$. Reveal $b$ uniformly on its output sphere and
then $V$ Haar on the remaining complement. This gives $\pi_w$ and

$$
\varrho_v(w)=\frac{d_m(p_s)a_k(0)}{\mathcal D}\,
\frac{(m-2)!}{\pi^{m-1}r^{m-2}}.
$$

Outside feasible interior coordinates use zero on the locus under
consideration. This computation includes the three scalar widths in
addition to the $2m-3$-dimensional angular variable.

The incidence formula requires density at an exact level. The
sphere and frame charts above are smooth there. In fact taking
a unitary to a list of orthonormal images is locally a projection
in coordinates obtained by completing the list by Gram–Schmidt
from fixed nearby axes. Together with $\mathcal D\ne0$ this proves
full real rank of $U\mapsto F$. In a circuit chart $(u_1,u_2)$ use a
nonsingular $2m$-column minor $F_{u_1}$. At a regular root solve for
$u_1=u_1(w,u_2)$. The Jacobian to $(u_1,u_2)$ has modulus
$|\det J|/|\det F_{u_1}|$. Haar chart density divided by the
denominator is the density with respect to $(F,u_2)$ at zero.
For continuous tests supported in smaller charts this expression
and the sphere disintegration agree at zero by continuity from
almost every level. Thus they give the same conditional measure.
Subdivide into countably many injective neighborhoods, partition
disjointly and apply nonnegative integration. This proves (M1),
including the sign of the determinant power.

Write $\hat f_s=k/(2m),k/(2m),1-k/m$ in the three sectors.
Stirling bounds on the compact margins give

$$
d_m(p_s)\le C m\exp\!\left(m\sum_s\hat f_s\log(p_s/\hat f_s)\right),
\quad a_k(0)\le C\sqrt m,\quad
\frac{(m-2)!}{\pi^{m-1}r^{m-2}}\le C\sqrt m\,(\pi {\rm e}\,r/m)^{-m}.
$$

Since $\mathcal D\ge c' m^2$, no power of $m$ remains. Let $\delta_0>0$
be an arbitrary fixed log error per mode. By shrinking the base
tolerance and then taking $m$ large, the resulting upper bound on
$m^{-1}\log\varrho_v$ is

$$
-\log(\pi{\rm e}\,r_0)+
\left\langle\log\frac{zC+c\gamma}{z+c\gamma}\right\rangle+\delta_0 .
$$

Compare $P_{\rm ref}(S)\mathrm{d}^{2m}w$ to the product target law. The
normalized log density ratio on the locus is at most
$\log(\pi{\rm e}\,q)-\phi(-\log\gamma)+\delta_0$, by averaging the
Gaussian and conditional bit log densities. These are continuous
on each bit class with at most quadratic growth. Adding the bounds
gives $-\mathcal I+2\delta_0$ by the F8 identity. At the same time

$$
\left|\frac1m\log\frac{W_*}{P_{\rm ref}(S)}-\mathcal I\right|\le\delta_0 .
$$

Indeed $-\mu+v[M,M]=-t_v[M,A]$ cancels $t_v[A,A]$ in the limit,
as $\mathbb{E}(\bar M A)=\mathbb{E}|A|^2=\ell/t$ at the target. The remaining
limit is
$-\tfrac\alpha2\log(1+\nu)+f_0(x_\circ)-x_\circ\log {a_0}-\log t+ \phi(-\log\gamma)$, equal to $\mathcal I$ by
$\mathsf{D}(c,x_\circ)=-c\log t-x_\circ\log {a_0}$ and $d=t\gamma$.
In particular $e^{-C m}\le W_*\le e^{C m}$ on the base locus and
$W_*$ is independent of $b,V$. Integrating the product target law
and taking $3\delta_0\le\eta$ proves (M2).

For (M3), we spell out the order of the clip and the log
accuracy in the F7 log estimate. The inputs from
F7 are its uniform inverse in a disk and its proof's
fixed-degree centered trace conclusion. Use bounded paired diagonal
lists up to bounded rank changes, with small normalized trace errors
and product of normalized second moments below $\chi<1$.
In our case the input triple
reduces $L_v$ and its complement has a Haar identification. Compress
both multipliers to the complementary spaces. Conjugating removed
directions to axes by unitaries equal to identity off the span of the
directions and axes changes a bounded matrix by bounded rank.
The site derivative is paired diagonal in site phases. Its limiting
normalized real trace is zero, and the strict second moment product
bound is F8. Continuity at $v={a_0}$ suffices for all these tests, uniformly
in $b$. Deleting the matched rows and columns (or padding with identity)
changes the clipped sum by $O_\kappa(1)$ by rank interlacing on a
bounded singular interval.

Write $T_0$ for the product of the two compressed multipliers in
output coordinates. F7 gives $\|(I-\xi T_0)^{-1}\|\le C_R$ for
$|\xi|\le b_0$, with $b_0>1$, outside probability $e^{-r_Rm}$,
for all sufficiently small trace errors. The bounds $C_R,b_0$
use only the norm and second moment margins. Fix
$0<\kappa<\min(1,1/C_R)$, decreasing it also for the later localization
test. On this event the clip is inactive. Cauchy's integral
formula gives $\|T_0^j\|\le C_R b_0^{-j}$. Integrating the real
log determinant derivative from zero to one therefore gives

$$
\frac{\log|\det(I-T_0)|}{2(m-3)}
=-\sum_{j\ge1}\frac{\operatorname{tr}_{\mathbb{R}}(T_0^j)}{2(m-3)j} .
$$

Cut this series at a fixed degree making the absolute tail
$\le C_R b_0^{-j}/(b_0-1)$ smaller than the desired fixed error.
For each retained word the expected normalized real trace can
be made arbitrarily small by F7's alternating centered trace bound,
subtracting the small means by telescoping at this fixed degree.
Removing the inverse failure event costs $O_j(e^{-r_Rm})$ for
these bounded words. On failure the normalized clipped log itself
is bounded by a constant depending on the clip and the norm
bound. Thus the mean estimate follows by shrinking trace and
base errors after choosing the degree, allowing for $2m$ real
singular values. The map $V\mapsto J$ has Frobenius
Lipschitz constant bounded by $2\sqrt2\|L_v\|\|D\|$ by telescoping.
The singular values are jointly $1$-Lipschitz in Euclidean norm for
this metric by the singular-value comparison inequality. Thus
$\mathsf J$ has Lipschitz constant at most
$4\sqrt m\|L_v\|\|D\|/\kappa$. Haar concentration proves the tail.
For example if $K_0\ge1$ bounds both multiplier norms, take
$c_\kappa=c_H\kappa^2/(32 K_0^4)$ for $m\ge6$, using $m-3\ge m/2$.
In particular for every fixed $r'>0$,

$$
\mathbb{E}_V \exp(r'|\mathsf J-M_0|)\le
C(r')=1+2r'\int_0^\infty e^{r'y-c_\kappa y^2}\mathrm{d} y.
$$

This bound will be used before any selection. □

<a id="step33"></a>

### 33 · M, restricted divergence · Moving derivatives and both occupation centers

Uses entries [X1](#stepX1), [04](#step04), [05](#step05), [06](#step06), [17](#step17), [32](#step32)  ·  [Back to the list](#sec3)

The conditional statements below concern all of $\mathcal T$ or, when an image is already fixed, the stated subset of completions. The real derivative of a vector in these statements includes its dependence on the root. Differentiating with that vector held fixed would give different divergence terms.

◦ `app_transfer.tex:eq:div (M4) / lines 284--343`

**Invariant derivatives.** On a regular local graph over $U$ put $\partial_X f(U)= (\mathrm{d}/\mathrm{d} s)_{s=0} f(e^{sX}U)$ for $X^\dagger=-X$, differentiating
the root as well. Extend complex linearly. A Frobenius-orthonormal
real basis $(X_l)$ of skew matrices is also a complex orthonormal
basis of the full matrix space. For a moving field $E=\sum_l a_lX_l$
define

$$
L_E=\frac1m\sum_l a_l\partial_{X_l},\qquad
\eta(E)=-\frac1m\sum_l\partial_{X_l}a_l,\qquad
L_E^*=L_{E^\dagger}-\eta(E^\dagger).
$$

This is the formal adjoint for compactly supported pairings in
$\mathcal R_v$. Indeed fixed invariant derivatives have zero divergence,
and $E^\dagger=-\sum_l\bar a_l X_l$. One integrates in the circuit charts
with pulled-back Haar volume. The Jacobian from (M1) is already
included by this choice of volume.

For $f_n=\Pi_S\Psi_n$, differentiation of the passive action gives
$L_E f_n=m^{-1}\Pi_S\mathrm{d}\Gamma(E)\Psi_n$, since $E$ only acts on
what is to its right. For $i=1,2,3$ write

$$
E_{Zi}=Z e_i^\dagger/\sqrt m,\quad E_{iV}=e_iV_d^\dagger/\sqrt m,\quad
E_{ZV}=ZV_d^\dagger/m,\quad E_{ii}=e_ie_i^\dagger.
$$

For any of the first three fields $E$, $N=L_{E^\dagger}$ satisfies
$N f_n=0$. Indeed $\mathrm{d}\Gamma(hg^\dagger)=a^\dagger(h)a(g)$
where annihilation is conjugate linear. The annihilator in $Z$ kills
a ket supported on rotated active inputs, and creation in $V_d$ maps
into the orthogonal complement of the mask. These are identities for
the full function on each regular graph.

**Trace calculation.** For $u_1=Z$, $v_1\in\{A,M,Z,V_d\}$, or
$v_1=V_d$, $u_1\in\{A,M,Z\}$, we claim

$$
\eta(u_1v_1^\dagger/m)=[M,u_1][v_1,Y]+o(1).\tag{M4}
$$

Here and below $o(1)$ in a conditional center statement means that
for any fixed error $\epsilon>0$ sufficiently tight tests and all
large $m$ give that error except with probability $\le e^{-r_\epsilon m}$
over $\mathcal T$. The rate may depend on $\epsilon$.
Only the indicated *moving* columns are covered.
The trace calculation proving (M4) is in Supplemental
Material, Sec. S13.2. Write $g=\ell/t$, $b_I=(1-\alpha)t/(t+a_0c)$
and $Z_0=b_I z$ for the limiting quantities there.
Define the exact complex scalars

$$
p_0=\eta(E_{ZV}),\qquad
\omega_i=\eta(E_{Zi})\eta(E_{iV})/p_0,\qquad
\omega_{123}=\sum_{i=1}^3\omega_i .
$$

Here $p_0$ denotes a divergence. It tends to
$tZ_0d\gamma g=d q Z_0>0$. Express $\sqrt m\,e_i$ by the three
columns and the bounded Gram coefficients just differentiated.
Then $\omega_i=[M,\sqrt m\,e_i][\sqrt m\,e_i,Y]+o(1)$.
As $Y$ belongs to the first two matched directions, we have
$\omega_{123}=\mu+o(1)$ and $\omega_3=o(1)$ with the stated
conditional quantifiers.

◦ `sm_transfer.tex:sec:div (S13.2) / lines 178--358`

#### S13.2  Conditional stability and the restricted divergence

We specify the probabilistic inputs used at one phase. All accuracies
in this paragraph are fixed. For every sufficiently small compression
threshold $\zeta>0$ the conditional calculation of
F9 gives a common inverse bound $C_J$, a positive
fraction $\delta_s$ and a rate $r_s>0$ with

$$
\|J^{-1}\|\le C_J,\qquad
\max_{|E|\le\delta_s m}\|P_E J^{-1}H_vP_E\|\le\zeta
$$

except on conditional probability at most $e^{-r_s m}$ at sufficiently
typical bases. Here $P_E$ projects onto the coordinate modes of $E$.
This statement is over the whole $\mathcal T$ given the base.
A fixed number of additional compression directions are allowed
in the complementary block in F9. We also use its following details.

**1.** For any fixed image accuracy, failure of the image test costs
$e^{-r_bm}$ for some $r_b>0$, once the base tolerance is small enough.
Indeed project a vector of independent standard circular Gaussians
off the two prescribed directions and normalize it to length $\sqrt m$.
The squared norm lost is the sum of two independent mean-one exponentials,
and the total squared norm has exponential bounds at fixed relative
errors by its generating function $(1-t')^{-m}$. This couples the
normalized column to the independent vector at arbitrarily small
fixed $\|\cdot\|_m$ error with exponential failure. For a fixed bounded
Lipschitz test use the independent bounded-variable concentration
inequality before projection. Its conditional expectation is a bounded
Lipschitz test of the base after Gaussian averaging. A finite mesh of
values and coordinates suffices on a fixed compact box since all tests
have unit bound and Lipschitz constant. Outside the box use the second
moment bound, and for the extra second moment use the exact length.
This proves the assertion, also with finitely many phase rotations
and, by continuity, an entire circle at a slightly larger tolerance.

**2.** Conditional on a sufficiently accurate image, the part of F9
using $V$ applies with exponential failure. In particular for
$H_0=Q_0H_v Q_0$, $D_{00}=Q_0 D Q_0$ on $Q_0$, the inverse of
$I-\xi H_0D_{00}$ is bounded on $|\xi|\le b_0$ for a fixed $b_0>1$.
The compressions of $R_*=(I-H_0D_{00})^{-1}H_0$ on

$$
Q_0\operatorname{ran} P_E+\operatorname{ran}(Q_0DP_0)+\operatorname{span}_{\mathbb{R}}\{\text{additional directions}\}
$$

are as small as prescribed, by F7 with prior choice of the error,
then the fraction and tolerances. The Schur complement
$I_{P_0}-H_1(P_0DP_0+P_0DQ_0 R_*Q_0DP_0)$, $H_1=P_0 H_v P_0$,
has bounded inverse by F9's two block determinants.
The hypotheses at $v$ near ${a_0}$ follow from the same calculation.
The lengths just proved converge, $L_v$ and the site derivatives
converge in multiplier norm to their values at ${a_0}$ for the same $A$,
and the joint test gives the limiting third-column compressions and
small mass on sparse sets. For example every scaled matched column
is a bounded combination of $A,M,\sqrt m\,e_3$, so truncation of
squared norms bounds its mass on all sufficiently small subsets.
The finitely many matrix entries of $P_0DP_0$ use continuous tests
of at most quadratic growth. These arguments retain strict margins
in F8 and F9. We use the estimate on $V$ only for good third images.

**Trace calculation.** We prove (M4) for the seven pairs of moving columns
specified in Appendix M, using the invariant derivatives and
formal adjoints defined there.

Set $R_J=J^{-1}$. For a skew direction $X$ differentiation gives

$$
\dot A=R_J(XA-H_v X B_v),\quad
\dot M=M'_v\dot A,\quad
\dot V_d=P_d\dot A,\quad
\dot Z=XZ-P_I XM+P_I M'_v\dot A .
$$

These follow from $\dot H_v=XH_v-H_v X$, $A=H_vB_v$, and
$\dot P_I=XP_I-P_I X$.
Directly from the basis definition,

$$
m^2\eta(u_1 v_1^\dagger/m)
=\sum_l\big((\partial_{X_l} v_1)^\dagger X_l u_1
-(X_l v_1)^\dagger\partial_{X_l}u_1\big).
$$

If $\dot u_1$ contains $T(Xh)$ with $Tz=T_+z+T_-\bar z$, put
$\operatorname{tr}_+(T)=\operatorname{tr}(T_+)/m$. The corresponding sum before its minus sign is

$$
\sum_l(X_l v_1)^\dagger T(X_l h)
=m\operatorname{tr}_+(T)\,v_1^\dagger h-\bar h^T T_-\bar v_1 .
$$

Indeed $\sum_l\overline{(X_l)_{ij}}(X_l)_{ab}=\delta_{ia}\delta_{jb}$,
and $\overline{(X_l)_{ab}}=-(X_l)_{ba}$ in the antilinear term.
After division by $m^2$ the latter term is $O(m^{-1})$ since both
columns have norm $O(\sqrt m)$ and $T$ is bounded. A term in the
other column gives the conjugate with the two roles exchanged.
For a scalar $s$ in a frame coefficient the additional contribution
for multiplying $u_1$ is $-m^{-2}\partial_{u_1v_1^\dagger}s$,
and for multiplying $v_1$ the same expression with $\bar s$.
The normalized Gram entries and their smooth functions on the
pivot margins have bounded first derivatives in unit Frobenius
directions by the variation formulas. Since
$\|u_1v_1^\dagger\|_F=O(m)$ the additional terms are $O(m^{-1})$.

For reference, the required limiting traces are

$$
\begin{array}{c|rrrr}
T&I&M'_v&P_d&P_I M'_v\\ \hline
\operatorname{tr}_+(T R_J)&1&c&d&(1-\alpha)c\\
\operatorname{tr}_+(T R_J H_v)&0&0&0&(1-\alpha)cL_{a_0}(0).
\end{array}
$$

Here is a verification using F7. Replace the full inverse by the
complementary inverse padded with identity. Both inverses are bounded
on the preceding events and their difference has bounded rank by
the inverse identity. This costs $O(1/m)$ in each normalized trace,
as does deletion of the matched coordinates from the other factors.
Cauchy's formula on the F7 disk gives
$\|(H_0D_{00})^j\|\le C b_0^{-j}$ and thus a geometric truncation
error $\le C b_0^{-j}/(b_0-1)$ after degree $j$. Choose the finite
degree first for the desired accuracy.

For real parts use the centered alternating word conclusion of the
proof of F7, for normalized real trace. At fixed degree, small trace
errors can be subtracted at arbitrarily small cost by telescoping.
In the following reductions the symbols denote the compressed
multipliers, up to bounded rank. Use $M'=cI+D$, with $H,D$ centered,
$H=H_v$. For an output factor $T=I,M',P_d$, split $T$ into mean
and centered part before $(HD)^j$ or $(HD)^j H$. Every nonconstant
word is alternating and centered. For $P_I(cI+D)$, the term starting
$P_I D$ gives centered alternating words after centering $P_I$ or
replacing it by its scalar mean, with or without the final $H$.
In $cP_I(HD)^j$ for $j\ge1$ combine $P_I H$ into one input factor.
In $cP_I(HD)^j H$ for $j\ge1$ cyclically combine $HP_I H$.
Splitting each combined factor into centered and scalar parts leaves
a nonempty centered alternating word in each case. For $j=0$ the
two remaining traces are $c(1-\alpha)$ and $c(1-\alpha)L_{a_0}(0)$.
These input products are symmetric because $P_I$ and $H$ are jointly
diagonal on the input. The real part of $\operatorname{tr}_+$ is precisely the
normalized real trace. For the imaginary part first replace the
compressed lists, after moving the removed modes to axes, by their
paired diagonal versions in the input and site phase gauges.
The error for the fixed words is $O(1/m)$ by rank. Conjugation of
the connecting Haar unitary preserves its law and conjugates the
complex trace, so the imaginary mean is zero for these versions.
For either part, a normalized fixed trace word is $O(m^{-1/2})$-Lipschitz
by telescoping in Frobenius norm and using trace Cauchy–Schwarz.
Haar concentration and the inverse events give the claimed fixed-error
probabilities. In particular the small trace tolerances are chosen
after the word degree.

For a column $u_1$ collect the vectors $h$ of its variation multiplied
by their limiting traces into $\Lambda_{u_1}$. The table gives

$$
\Lambda_A=A,\quad\Lambda_M=cA,\quad \Lambda_{V_d}=dA,\quad
\Lambda_Z=Z-b_I B_v,\qquad b_I=(1-\alpha)t/(t+a_0c).
$$

Indeed $1+cL_{a_0}(0)=t/(t+a_0c)$. Thus the limit of $-\eta$ is that of
$[v_1,\Lambda_{u_1}]-[\Lambda_{v_1},u_1]$.
Write $g=\ell/t$, $Z_0=b_I z$. The limiting entries are

$$
\begin{aligned}
{}[A,A]=[A,M]&=g,&[M,M]&=g+z/t,\\
[Z,M]=[Z,Z]&=Z_0,&[A,Z]&=-u Z_0,\\
[V_d,A]=[V_d,V_d]&=d\gamma g,&[V_d,M]&=0,\\
[Z,V_d]&=-d\gamma Z_0(u+g/z).
\end{aligned}
$$

For the first row condition on $A$ and use
$\mathbb{E} T R/(1-R)=z$ from the output scalar equation,
$T=t|A|^2$, $R=t e^{-T}$. For $Z$ use the inactive length above
multiplied by $(1+cL_{a_0}(0))^2/d$ and $[Y,Z]=0$. The dark entry
is $\mathbb{E} T e^{-T}=\ell/(1+\ell)^2$.
Project $Z$ onto the perpendicular pair $A,M-A$, using
$[M-A,Z]=(1+u)Z_0$, $[M-A,M-A]=z/t$.
The residual is on $e_3$, with vanishing normalized pairing against
$V_d$ by the image test, which gives the last entry.
Substituting, the four values of $-\eta$ in row $Z$ are
$-Z_0(g,g+uz,0,t d\gamma g)$ in the order $A,M,Z,V_d$.
In column $V_d$ the three values are
$-td\gamma g(g,g+z/t,Z_0)$. These are the negatives of the products
in (M4), since $[M,Y]=g+uz$ at the limit.

These values give the limiting centers in Appendix M.
In particular the denominator $p_0$ in those centers has a
strictly positive limit.

<a id="step34"></a>

### 34 · T5–T6 · Common bases and multiplicity under translation

Uses entries [X1](#stepX1), [06](#step06), [07](#step07), [09](#step09), [11](#step11), [12](#step12), [14](#step14), [32](#step32), [33](#step33)  ·  [Back to the list](#sec3)

◦ `app_transfer.tex:sec:slack (M.3), eq:shift-witness (M5), lem:T5 (T5--T6), lem:T6 (T5--T6) / lines 345--515`

#### M.3  Localization, candidates and multiplicity

**Uniform uniqueness.** Take $K_0\ge1$ bounding $\|D\|,\|H_v\|$ and the site Lipschitz constant
of $D$ in $w$ on the parameter interval. These are global bounds
at fixed bits because $1-R_i\ge v$ and all positive derivatives
of $M_v$ are bounded there. Fix a relaxed inverse bound $C_U$,
a relaxed compression threshold $\zeta_U$ with $2K_0\zeta_U<1/4$,
and a fraction $\delta_U>0$. Require these estimates at just one
of two roots. For the segment from it to a point of normalized
distance $\le\mathfrak b$, the change of the averaged derivative
$D$ is the sum of a term of norm $\le K_0 d_0$ and a term of norm
$\le2K_0$ supported on at most $m\mathfrak b^2/d_0^2$ sites.
Indeed split by whether the endpoint coordinate displacement exceeds
$d_0$. Choose $d_0$ so $C_U K_0^2 d_0\le1/2$ and
$2 C_U^2 K_0^3 d_0\le\zeta_U$. After the first change the inverse
norm is at most $2C_U$ and the compression norm for $J^{-1}H_v$
is at most $2\zeta_U$ by the inverse identity. Choose
$\mathfrak b<d_0\sqrt{\delta_U}$, also below $\sqrt q/10$.
For the second change $E=P_T E P_T$ solve
$y=J_1^{-1}b'+J_1^{-1}H_v E P_T y$, first on $T$, where $J_1$
is the first changed matrix. Its restricted perturbation norm is
$\le4K_0\zeta_U<1/2$. Thus the averaged Jacobian is invertible.
Two zeros within this distance coincide by the fundamental theorem
of calculus. The argument applies at every circuit, even for atypical
fields, with these bounds at the first root only. The same proof
gives a uniform inverse bound for nearby derivatives, also with
small operator changes in $H_v$ and a small fraction of changed
bits added to $T$. To keep a compression on a new set $T'$ use the
old bound on $T\cup T'$ on both sides of the correction
$J_1^{-1}H_v E(I-P_T J_1^{-1}H_v P_T E)^{-1}P_T J_1^{-1}H_v$.
The extra compression cost is at most twice the squared former
compression bound times $2K_0$. These estimates explain the choice
of stronger starting thresholds and a smaller final fraction for
any fixed number of perturbations in F9. Choose $\zeta$ sufficiently
small first, then the fraction given by F9, retaining room inside
the relaxed constants here for the unshifted cutoffs below.

**The pilot used for counting.** Fix one rational prefix fraction $f<1$ with $f\beta>1$ and a fixed depth $j_c$,
as chosen below using F13. Count $\lfloor fm\rfloor$
prefix sites. In the notation of F4 and
F5, use the prefix weight $W_c$ of F4 and set
$H_c h=RR^T\bar h$, $\mathcal A=W_c^{1/2}H_cW_c^{1/2}$.
Use $M_L,R_L$ and the positive solution $q_L=Q(fq_L/(\rho+q_L))$
of F5. For a real unit direction $h$ in the real form of $\mathbb{C}^m$,
let $\mathcal P(U,h)$ denote the F5 pilot starting from that
direction and using $j_c$ nonlinear steps of (H3),
with $g=0$. Thus the normalization acts on $R_L^{-1}H_c W_c^{1/2}h$
and sets its length to $\sqrt{m q_L}$.
These fixed parameters are interior and $R_L$ has bounded inverse
by F5. All updates are odd. At fixed bits on a normalization margin
$\ge c_N>0$, $\mathcal P$ is Lipschitz from unit directions and
operator distance in $U$ to $\|\cdot\|_m$, with constant $C_P$
independent of $S,U,m$. In fact
$\|x/\|x\|-y/\|y\|\|\le 2\|x-y\|/c_N$ for norms $\ge c_N$,
the linear filters telescope, and each site derivative is bounded by
the denominator gap and boundedness of $z'e^{-z'}$ for $z'\ge0$.
For example iterate $C_{j+1}=L_j C_j+2L_j B_j$ with $L_j$ bounding
the product of filter norm and site Lipschitz constant including
the subtraction, $B_j$ bounding normalized field length, and
$B_{j+1}=L_j B_j$. This proof needs no condition on a segment of
unit starting vectors.

F4 supplies a limiting top eigenvalue $\lambda_+=\sqrt{b_+}$ separated
from zero and from a limiting upper bound $\sqrt{b_*}<\lambda_+$
for the second eigenvalue of this real symmetric operator.
Indeed $\mathcal A h=B\bar h$ for complex symmetric
$B=W_c^{1/2}RR^TW_c^{1/2}$. Its square is $BB^\dagger$ and
multiplication by $i$ exchanges the two signs of each nonzero
real eigenvalue. Thus the positive eigenvalues with real multiplicity
are the nonzero singular values with complex multiplicity. F4
controls their squares. Use nested closed intervals around $\lambda_+$ and nested upper cutoffs
for the second eigenvalue all strictly between $\sqrt{b_*}$ and
the smallest lower endpoint. The *inner pilot test* at zero phase
uses the actual simple top line, a fixed lower bound for the
normalization, and distance of $w$ from the pilot up to sign at
most $\mathfrak b/30$. Include fixed small upper bounds on mass
on all subsets of at most a fixed positive fraction of sites for
the top vector, $H_c W_c^{1/2}$ applied to it, and all iterates
including the initialized field. Mass means the norm on the
subset, in normalized units for fields of size $\sqrt m$, in
ordinary units for unit vectors and their images. These maxima
are computed by sorting. Use strict successive relaxations for
all bounds. The outer pilot test uses radius $\mathfrak b/4$.
On a fixed simple gap, the top line varies Lipschitzly up to sign.
To see this, apply the new matrix minus the old eigenvalue to the
old vector and project off the new top line. The norm off that line
is at most the residual divided by the separation from the rest
of the spectrum. A unit vector on the line can then be chosen
within twice this distance. With the preceding pilot estimates
and the triangle inequality for the mass tests this gives a fixed
operator neighborhood taking inner tests to any strict relaxation.

**Phases and the localized set.** At fixed base put

$$
U_\vartheta=(P_0-P_3+e^{-i\theta'}P_3+e^{-i\theta}Q_0)U,\qquad
\vartheta=(\theta,\theta')\in(\mathbb{R}/2\pi\mathbb Z)^2 .
$$

This fixes $A,M,\mathcal B,Y,Y'$ and $w$. Indeed the input span
of $Y',L_vY'$ maps to $\operatorname{span}_{\mathbb{C}}(A,M)$, which is
fixed pointwise. The action on the whole $\mathcal T$ is right
multiplication by the indicated phases on the remaining input line
of the triple and its complement. In particular it preserves Haar
measure there. The output projections $P_0,P_3$ are unchanged,
although $e_3$ can acquire a phase.

Use the following set $\Omega_{\rm loc}$ on the base locus, independently
of alignment and the image test. Require the outer pilot test at zero,
upper field bounds and lower Gram pivots with slack. On the entire
torus impose the following conditions.

**1.** Impose inverse and sparse compression bounds strictly inside
the relaxed bounds above, $|p_0|\ge p_{\min}>0$ strictly below the
limiting pivot, and
$|\omega_{123}-\mu|\le\epsilon_L/8$, $|\omega_3|\le\epsilon_3/8$.

**2.** Both phase derivatives of $\log|\det_{\mathbb{R}}J|$ have magnitude
at most $C'\sqrt m$.

**3.** With the larger top interval $\mathcal D_+$, for each phase
there exists a real unit vector $h_\vartheta$ satisfying

$$
\begin{gathered}
h_\vartheta\in\operatorname{ran}\mathbf{1}_{\mathcal D_+}(\mathcal A(U_\vartheta)),\qquad
\|R_L^{-1} H_c(U_\vartheta)W_c^{1/2}h_\vartheta\|\ge c_N,\\
\min_{\varsigma=\pm1}\|w-\varsigma\mathcal P(U_\vartheta,h_\vartheta)\|_m
\le\mathfrak b/4 .
\end{gathered}\tag{M5}
$$

There need be no common direction or sign as the root or phase
varies. Closed inequalities afford the same slack in later open
neighborhoods. The spectral condition is closed since it says
$\operatorname{dist}(\mathcal A,\mathcal D_+)h_\vartheta=0$ by continuous functional
calculus on eigenvalues. Projection of this closed constraint with
the two inequalities along a compact unit sphere is closed.
Intersect over phases. This gives measurable tests without selecting
any witnesses.

**Terminology.** A geometric candidate at $S,v,U$ is an exact regular root satisfying
the base, inner pilot, field, frame and fixed unshifted inverse tests
with the relaxed acceptance margins specified in T8. It need not
pass the image or alignment test. A candidate eligible for the
estimator satisfies those two tests as well. An actual numerical
pass represents an eligible root. An image under a phase pair is
$(U_\vartheta,S,w)$ with preimage $(U,S,w)$. At a fixed translated
circuit it is again a root for $S,v$ and is regular for preimages
from $\Omega_{\rm loc}$. When counting at a
circuit, count different fields, including both signs. The third
image $b$ used in disintegration is a separate object.

**Lemma T5–T6 (common bases and counting).** Fix the preceding widths and margins with strict slack. There are
$c_1,c_5>0$ such that, for sufficiently small fixed base tolerance,
every feasible base at all large sizes has the following dichotomy.
It is common if its inner pilot event has conditional probability
at least $e^{-c_1m}$ over $\mathcal T$, and rare otherwise. At a common
base the conditional probability of failure of localization is at
most $e^{-2c_5m}$. Except for third images of probability at most
$e^{-c_5m}$ at that base, the failure probability given $b$ over $V$
is at most $e^{-c_5m}$.

For every circuit, every mask and fixed trial there are at most two
localized roots. For every fixed phase pair and translated circuit
there are at most $2(1+2/\epsilon_N)^{13}$ preimages from this set,
where $0<\epsilon_N<1$ and $2 C_P\epsilon_N<\mathfrak b/2$.
These counting assertions are deterministic for every size at which
the stated margins hold. They apply at both common and rare bases.

◦ `sm_transfer.tex:sm:K854 (S13.3), eq:phase-centers (S73) / lines 359--482`

#### S13.3  Counting under phase rotations

*Proof.*  Let $r_P>0$ be a Frobenius radius taking the inner pilot test
to an intermediate test leaving strict room before the outer one.
At a common base, the distance to the inner event on $\mathrm U(m-2)$
is $1$-Lipschitz. Its mean is at most
$\sqrt{(c_1m+\log 2)/(c_H(m-2))}$ by the lower tail at zero.
With $c_1\le c_H r_P^2/64$ this is below $r_P/2$ eventually.
Failure of the intermediate test has probability at most
$2e^{-c_H m r_P^2/8}$ for $m\ge4$. This applies at every fixed phase
by invariance of $\mathcal T$, including the phase of $b$.
The fixed-accuracy conditional inverse and divergence estimates
above apply at each such phase as well, with strengthened constants.

For the phase nets we need operator estimates. Write
$s=|\Delta\theta|+|\Delta\theta'|$ using shortest representatives.
At the same field

$$
\begin{gathered}
\|\Delta U\|\le s,\quad \|\Delta H_v\|\le2\|L_v\|s,\quad
\|\Delta P_I\|\le2s,\\
\|\Delta J\|\le2\|D\|\|L_v\|s,\qquad
\|\Delta R_J\|\le\|R_J^{\rm new}\|\|\Delta J\|\|R_J^{\rm old}\|.
\end{gathered}
$$

The site derivative stays fixed. Neumann inversion first extends
an inverse margin to a fixed radius. Compressions then vary by
$O(s)$ uniformly in the coordinate subset. Also
$\|\Delta Z\|_m\le 2\|M\|_m s$ and the orthogonalized frame is
$O(s)$-close in Euclidean norm. In the exact trace computation
all operator factors change by $O(s)$, so each trace does too by
$|\operatorname{tr}_+(T)|\le\|T\|$. The antilinear corrections change by $O(s/m)$
by telescoping. For the frame coefficient contributions use the
direction $u_1v_1^\dagger/m$, of bounded Frobenius norm changing
by $O(s)$. Its two real skew components $(G-G^\dagger)/2$ and
$(G+G^\dagger)/(2i)$, for $G=u_1v_1^\dagger/m$, have the same bounds.
The variation formulas divided by $\sqrt m$ then change by $O(s)$
in norm. Differentiating the normalized Gram formulas, whose first
two ordinary derivatives are bounded on the margins, gives
$O(s/m)$ for the change of these contributions. Division by the
pivot with its fixed lower bound gives

$$
|\Delta p_0|+|\Delta\omega_{123}|+|\Delta\omega_3|\le C_\omega s .\tag{S73}
$$

All constants here are dimension independent. In particular the
full-rank phase on $Q_0$ was estimated in operator norm. The pilot
bounds also use operator distance. Thus a rectangular torus net
of step below one fourth the smallest required continuity radius
suffices for these tests. The resulting top eigenvector at each phase
already supplies (M5).

For the determinant derivative choose a smooth function $h_0$ on
the bounded squared singular interval equal to $\tfrac12\log x$
above the squared inverse margin and constant below half that
margin, using a smooth interpolation strictly below the margin.
For $T=J^T J$ in real form, a phase derivative of
$\operatorname{tr} h_0(T)$ is $\operatorname{tr} h_0'(T)\dot T$, by approximating the derivative
uniformly by polynomials and integrating. Write the phase action on
the input as above. Then $T,\dot T$ are bounded in operator norm
and Lipschitz in Frobenius norm in $\mathcal T$ with fixed constants,
by the product formula and the norm-one phase generators. For two
real symmetric matrices, in the two eigenbases the entries of a
difference of functions are the entries of the matrix difference
times scalar divided differences. This bounds the Frobenius Lipschitz
constant of $h_0'$ by $\sup|h_0''|$. Trace Cauchy–Schwarz gives
a Lipschitz bound $C_D\sqrt m$ for the derivative in $\mathcal T$,
and $C_D m$ in the phases, enlarging $C_D$ also for the two mixed
phase derivatives. The mean derivative is zero by invariance of the
whole completion and differentiation under its finite integral.
Use a phase net of step $\le1/m$ with at most $(2\pi m+2)^2$ points.
At threshold $C'\sqrt m/2$ the union probability for both derivatives
is at most

$$
4(2\pi m+2)^2 \exp(-c_H (C')^2m/(8 C_D^2)).
$$

Thus one can make it $\le e^{-L m}$ for any fixed $L$ by taking
$c_H(C')^2/(8 C_D^2)>L+1$. The net error $2C_D$ fits in the remaining
half for large $m$. On the inverse event these are the desired
derivatives. This proof never differentiates the clipping kink in T2.

Take $2c_5$ strictly below all rates in this finite union, after the
chosen accuracies. Shrinking the base tolerance preserves these rates.
Markov's inequality applied to the conditional failure probability
in $V$ proves the third-image assertion.

For counting at zero phase, the two signed pilot balls have diameters
at most $\mathfrak b/2$. For the translated count fix
$S,v,\vartheta,\widetilde U$. If the preimage set is nonempty take
just one unshifted witness $U^{(0)}$ and its root. Then
$\widetilde U-e^{-i\theta}U^{(0)}$ has complex rank at most three.
The difference of the weighted pair matrices has complex rank at most
six by expanding the difference of the two products. Its antilinear
real form has rank at most twelve. The common phase conjugates
$\mathcal A(U^{(0)})$ by a real orthogonal transformation.
If the new spectral subspace for $\mathcal D_+$ had dimension above
thirteen, it would contain a nonzero vector both in the kernel of
the perturbation and perpendicular to that former top line.
The two Rayleigh bounds contradict the strict second cutoff.
Consequently this one real subspace of dimension at most thirteen
works for every preimage. In its admissible unit directions take a
maximal $\epsilon_N$-separated family. Disjoint balls of radius
$\epsilon_N/2$ give cardinality at most $(1+2/\epsilon_N)^{13}$.
Two preimages assigned the same net point and sign by
(M5) have distance at most
$\mathfrak b/2+2 C_P\epsilon_N<\mathfrak b$ in normalized norm.
Both solve the equation at $\widetilde U$ with the required inverse
and sparse bounds there. Uniform uniqueness gives the same root.
It recovers $P_0,P_3$ using $\widetilde U$, hence the same preimage
by the negative phases. This proves T6. □

**Bounds outside the localized set.** If one localized root is present at zero phase, any geometric
candidate there agrees with it up to sign by the same pilot distance
and uniqueness. The equation is odd and localization is sign
invariant. Without such a witness, roots tested only for
$\|w\|_m\le R_0$ and $\|J^{-1}\|\le C_0$ are still finite.
They are separated in the maximum site norm by
$d_1=1/(2C_0K_0^2)$, since the whole segment Jacobian average is
otherwise invertible by the small norm argument. Disjoint products of
open complex discs of radius $d_1/2$ fit in the Euclidean ball of
radius $(R_0+d_1/2)\sqrt m$. Dividing volumes bounds the number by
$[{\rm e}(1+2R_0/d_1)^2]^m$ using $m!\ge(m/{\rm e})^m$.
This crude count will never multiply a probabilistic error.
Only localized preimages are translated in the estimates below.

<a id="step35"></a>

### 35 · T7a · Variable and frozen words at the original center

Uses entries [32](#step32), [33](#step33), [34](#step34)  ·  [Back to the list](#sec3)

In this entry $\vartheta$ translates a base by the phases of entry 34. A coefficient fixed at an earlier point of a derivative expansion is called frozen. To estimate a word one must keep track of which derivatives still act on which coefficients. In particular the center in the last estimate is evaluated before translation. The enlarged supports used below are measurable subsets of the regular incidence manifold and inherit its measure.

◦ `app_transfer.tex:sec:frozen (M.4), eq:word-support (M6), lem:frozen (T7a), lem:T7a, eq:mixed-word (M7), eq:T7 (M8), eq:T7shift (M9) / lines 525--616`

#### M.4  A mixed-word estimate with frozen coefficients

A derivative along a moving frame also differentiates the
frame itself. In the next step we need powers with the frame
held fixed, because the windows refer to a single record.

Fix $K>\rho+1$ and put $\Delta=m^{-1/2}$. A smaller nonnegative
cutoff in the mixed-word lemma follows by restriction. For an array $g$ define
$\|g\|_\Omega^2=\int_\Omega\sum_{0\le n\le Km}\|g_n\|^2\,\mathrm{d}\mathcal R_v$.
All constant-direction derivatives below are in the invariant
frame, in the written order, without symmetrization.

**Supports.** For a maximal fixed word length $d_w$ take $R_w=d_w+1$ and use
unshifted open sets of regular roots

$$
\Omega_{\rm loc}\subset\Omega_0\Subset\Omega_1\Subset
\cdots\Subset\Omega_{R_w}.\tag{M6}
$$

Increase the unshifted pilot distance through values strictly
between $\mathfrak b/4$ and $\mathfrak b/2$. Relax the unshifted
gap, top location, normalization, field norm, Gram, inverse,
sparse compression and pivot tests with fixed slack, keeping
the relaxed uniqueness constants and positive denominator margins
even on the last closure. These are all the required support tests. Include the coarse
mass tests with successively larger upper bounds if used. The
supports impose no bounded Lipschitz or alignment tests.
For instance subdivide each available slack into $R_w+2$ equal pieces.
At fixed size the closures are compact inside the regular graph
locus by the bounded field, compact circuit group, positive
Gram and inverse margins and continuity of the tests there. Every
one has multiplicity at most two by the unshifted argument in T6.
For some $s_0>0$ independent of $m$,
$\Phi_\vartheta(\Omega_{\rm loc})\subset\Omega_0$ for
$|\theta|+|\theta'|\le s_0$, with
$\Phi_\vartheta(U,S,w)=(U_\vartheta,S,w)$. This follows from the
operator estimates for (S73) and the unshifted
gap. No torus test is differentiated by a cutoff.

**Words.** A scalar $a'$ is admissible if its derivatives of order $r\ge0$
in any fixed unit Frobenius directions have modulus $\le A_r m^{r/2}$.
A column $g$ is admissible if $\|g\|\le A_0$ and the corresponding
derivative norms are $\le A_r m^{(r-1)/2}$ for $r\ge1$.
The functions are smooth single-valued functions of the incidence
point on the enlarged supports. Their bounds hold uniformly in the
root charts. The operator differentiates at fixed $S,v$.
One can use complex directions by writing each as a sum of a real
skew direction and $i$ times another, enlarging the $r$th constants
by at most $2^r$. An ordinary vertex is
$a' L_{g h^\dagger}+b'$ for admissible scalars and columns.
This includes pure multiplications. Allow fixed finite sums by
linearity. A designated vertex is
$B_i=L_{E_{ii}}-\omega_i$. A word denotes composition, with the
rightmost factor acting first. In $[W]_{\rm fr}$ put all coefficients
of the vertices, expanded in the fixed basis $X_l$, in front of the
ordered basis derivatives. All derivatives then act on the final
array alone. For example the frozen product of the derivative
parts with matrices $G_1,G_2$ acts on $f_n$ as
$m^{-2}\Pi_S\mathrm{d}\Gamma(G_2)\mathrm{d}\Gamma(G_1)\Psi_n$.
The order reverses since the inner fixed matrix remains fixed
when the outer derivative differentiates the ket.

**Lemma T7a (variable and frozen words).** For any fixed word $W$ as above of length $\le d_w$ with $l$
designated vertices and $f_n=\Pi_S\Psi_n$,

$$
\|W f\|_{\Omega_0}+\|[W]_{\rm fr} f\|_{\Omega_0}
\le C_{d_w}\Delta^{l/2}.\tag{M7}
$$

The same bound, with a change of constant, holds if just a suffix
is frozen and all preceding vertices act on that entire expression.
The proof also estimates auxiliary unfrozen words containing
null derivatives, their formal adjoints and two-body differences.
Constants may depend on the stated coefficient bounds.
For $I=123$ or $3$ and fixed integer $0\le j\le d_w$,

$$
\int_{\Omega_0}\sum_{n\le Km}
\|\Pi_S(N_I/m-\omega_I)^j\Psi_n(U)\|^2\,\mathrm{d}\mathcal R_v
\le C_j m^{-j/2}.\tag{M8}
$$

If $|\theta|,|\theta'|\le m^{-3/4}$ then

$$
\int_{\Omega_{\rm loc}}\sum_{n\le Km}
\|\Pi_S(N_I/m-\omega_I(U))^j\Psi_n(U_\vartheta)\|^2\,
\mathrm{d}\mathcal R_v(U,S,w)\le C'_j m^{-j/2}.\tag{M9}
$$

The last center and the measure are evaluated at the original circuit.

◦ `sm_transfer.tex:sm:K1093 (S13.4), eq:phase-cost (S74) / lines 508--871`

#### S13.4  Moving and frozen words in T7a

*Proof.* *Coefficient and cutoff bounds.*
For fixed $r\ge1$ the derivatives of the unscaled columns $A,M,Z,V_d$
have norm at most $C_r m^{r/2}$. At order one this follows from the
displayed variations. In the differentiated equation $A-H_vB_v=0$
move the unique highest field derivative to the left with coefficient
$J$. In every other term, invariant derivatives of $H_v$ have bounded
operator norm, by differentiating its conjugations in the prescribed
order. A product of lower field derivatives of positive orders
$r_i$ with $\sum r_i\le r$ has sitewise product norm bounded by the
product of their Euclidean norms, at most $C_r m^{\sum r_i/2}$.
All positive site derivatives are bounded, since the denominator
is separated from zero and each nonconstant differentiated Gaussian
factor is bounded after multiplication by a fixed polynomial.
Terms with no differentiated field are $O_r(\sqrt m)$.
Apply the inverse bound and then the product rule to the other columns,
including the factors $P_I$. Dividing by $\sqrt m$ gives the column
class. A normalized Gram entry has $r$th derivatives
$O_r(m^{(r-1)/2})$ for $r\ge1$, by distributing derivatives between
two such columns. Smooth functions of the Gram entries on the pivot
margins retain this stronger bound by the chain rule. Hence the
orthonormalized $e_i$ are admissible columns.

For admissible $g,h$, $\eta(gh^\dagger)$ is an admissible scalar.
Write $\partial_{ij}$ for the complexified invariant derivative
in the fixed matrix unit $E^{\rm unit}_{ij}$. Expanding the
definition of $\eta$ in this constant basis gives

$$
\eta(gh^\dagger)=-\frac1m\sum_{i,j}
\big((\partial_{ij}g)_i\bar h_j+
g_i(\partial_{ij}\bar h)_j\big).
$$

In the first sum, for each $i$ contract the $j$ index first. The direction
$\sum_j\bar h_j E^{\rm unit}_{ij}$ has Frobenius norm $\|h\|$.
The remaining $m$ summands cost $O(1)$ each before division by $m$.
In the second sum contract $i$ first, giving a direction of norm
$\|g\|$ for every $j$. Here
$\partial_G\bar h=\overline{\partial_{-G^\dagger}h}$ since
complex conjugation of the coefficients of $G$ in the real skew
basis gives $-G^\dagger$.
Under $r$ external derivatives, if $r_1$ hit the differentiated
column and $r-r_1$ hit the direction, the two bounds multiply to
at most $C_r m^{r_1/2}m^{(r-r_1)/2}$. This works with arbitrary
ordered directions, as the inner basis units are constant. Therefore
$p_0$, $1/p_0$ and the $\omega_i$ are admissible scalars, using
the lower pivot bound and the product and chain rules.

The support tests are locally $C\sqrt m$-Lipschitz in the metric
pulled back from the group. Indeed the site derivative changes at
most by a constant times the unscaled field change. Use the inverse
identity, also under each compression and then the maximum over
subsets. Use the scalar estimate for $p_0$, the column bounds for
Gram entries, and the pilot line estimate for the sign-minimized
distance. Between consecutive sets use a function $0\le\chi\le1$
equal to one on the smaller closure, supported inside the larger,
with gradient at most $C_\chi\sqrt m$. For example multiply
piecewise linear ramps of the finitely many tests, supported before
the next thresholds, extending by zero beyond the denominator
margins. Equivalently the distance in the pulled-back metric to
the smaller closure must increase by at least a fixed multiple of
$m^{-1/2}$ before the first exit, by these local bounds. A distance
ramp gives the same cutoff. Thus $|L_G\chi|\le C_\chi'\Delta$
for each of the bounded directions used in the integrations by
parts. These compact Lipschitz cutoffs permit one weak derivative
by local smoothing in charts and a finite partition of unity.
No second cutoff derivative is used.

**Ordered contractions.** For a scalar or column $a_0'$ form
$m^{-s}\partial_{G_1}\cdots\partial_{G_s}a_0'$
with the $s\ge1$ matrix directions held fixed during this operation.
Each is an outer product of admissible columns with an admissible
scalar factor. Allow $k'$ external unit derivatives to hit the
whole expression. Its scalar and column bounds, respectively, are

$$
C_{s,k'}\Delta^s m^{k'/2},\qquad
C_{s,k'}\Delta^s m^{(k'-1)/2}.
$$

Indeed, if $k_0'$ hit the differentiated coefficient and $k_i'$
hit the $i$th direction, multilinearity bounds the product by
$m^{-s}m^{(s+k_0')/2}\prod_i m^{k_i'/2}$
times a constant, gaining $m^{-1/2}$ for the column. The directions
are bounded in Frobenius norm, including this estimate for their
derivatives by Leibniz. This proves the assertion when a previously
frozen slot is later varied. For matrix coefficients distribute the
ordered hits over the scalar and both columns, preserving order on
each part, and apply the conjugation rule above. Extracting $\Delta^s$
leaves a sum of ordinary coefficients, including an untouched
column wherever there was no hit. A single hit on an ordinary vertex
gives at most four such vertices, from the three first-order factors
and the scalar term.

For use twice below let $A_1=a'L_{gh^\dagger}+b'$ and
$R=R_1\cdots R_s$. There is the exact formula

$$
A_1 [R]_{\rm fr} f
=[A_1 R]_{\rm fr}f+
\Delta\sum_{i=1}^s[R_1\cdots R_{i-1}\,
\mathcal C(A_1,R_i)\,R_{i+1}\cdots R_s]_{\rm fr}f .
$$

In $\mathcal C(A_1,R_i)$ apply
$m^{-1/2}\partial_{a'g h^\dagger}$ just to the coefficients of
$R_i$ in the fixed basis. Its direction is held fixed. The Leibniz
rule gives this identity because the only alternatives for this
derivative are hitting one coefficient and reaching the array.
In particular no derivative has been commuted past another.
Each commutator of two ordinary vertices is also $\Delta$ times a
bounded sum of ordinary vertices. Subtract the two one-hit formulas.
For the frozen first-order parts the bracket of fixed directions
is $m^{-1}L_{HG-GH}$ for $[L_G,L_H]$, because the fields have
the form $XU$. The two matrix products are rank-one with admissible
scalar factors. The unused $m^{-1}/\Delta$ is bounded by one.
This proves closure including nonconstant multipliers.

**Ordinary words.** On any of the supports, a frozen product with $r$ derivative slots
contracts the array of all fixed matrix-unit derivatives against
a tensor of Frobenius norm bounded by the product of the $r$
direction norms, times the scalar factors. Take Cauchy–Schwarz
in those slots before summing masks. The remaining sum over roots
costs at most two per mask. The mask projections at the far left
are orthogonal and sum to identity. On degree $n$,

$$
\sum_{ij}(a_i^\dagger a_j)^\dagger a_i^\dagger a_j
=\sum_j a_j^\dagger(\mathsf N+m)a_j
=\mathsf N(\mathsf N+m-1),
$$

where $\mathsf N$ is total number. Thus the squared derivative tensor
sum, iterating from the outermost operator in the reversed order,
is bounded in integrated norm squared by
$2[K(K+1)]^r$, since each derivative has its $1/m$ and
$\sum_n\|\Psi_n\|^2=1$. This argument needs only pointwise coefficient
bounds and a multiplicity bound. With multiplicity $M$ replace two
by $M$. For an ordinary variable word apply the one-hit identity
successively from the right. At step $s+1$ this gives at most
$1+4s$ alternatives per term, with no negative power of $\Delta$.
Expanding derivative versus multiplication leaves at most two
choices per vertex. Hence all fixed ordinary variable words have
bounded norms.

**Special factors and local adjoints.** Tag occurrences of the null derivatives $N=L_{E^\dagger}$ above,
their formal adjoints $N^*=L_E-\eta(E)$, and

$$
\mathcal D_i=L_{E_{ZV}}L_{E_{ii}}-L_{E_{Zi}}L_{E_{iV}}
$$

as special. Unmarked ordinary factors can occur anywhere. At the
right end $\mathcal D_i f$ is exactly $\Delta$ times a bounded sum
of ordinary words applied to $f$. Indeed the coefficient hits have
that form by the one-hit formula. Put $G=Z/\sqrt m$, $V_0=V_d/\sqrt m$,
$e=e_i$. In the frozen difference the two-body parts of

$$
\mathrm{d}\Gamma(ee^\dagger)\mathrm{d}\Gamma(GV_0^\dagger)
-\mathrm{d}\Gamma(eV_0^\dagger)\mathrm{d}\Gamma(Ge^\dagger)
$$

cancel by commutation of the annihilators. The remaining one-body
matrix is $(e^\dagger G)eV_0^\dagger-(V_0^\dagger G)ee^\dagger$.
This costs an additional $1/m$ times an ordinary normalized
derivative. The identity holds with $\Pi_S$ still on the far left.

Induct on the number $l$ of tags. The claim is norm at most
$C\Delta^{l/2}$ on $\Omega_s$ whenever $s+l\le R_w$.
The length is arbitrary fixed, and constants can depend on it.
The base case was just proved. If a null or $\mathcal D_i$ occurs,
move one such factor rightward by the commutator identity
$XY=YX+[X,Y]$. In each error summand expand the two involved
factors, using $[AB,C]=A[B,C]+[A,C]B$ and its right-product
version. It has a $\Delta$ and loses exactly one or two tags,
including the moving tag. By induction its norm is
$O(\Delta^{1+(l-2)_+/2})$ or smaller, where $x_+=\max(x,0)$.
The terminal term vanishes for a null. For $\mathcal D_i$ it
costs $\Delta$ with one fewer tag by the exact terminal identity,
which can be differentiated by all the preceding factors.
This case needs only the induction hypotheses on $\Omega_s$,
so it also works on $\Omega_{s+1}$ when $s+l\le R_w$.

If all tags are adjoints, move one to the left by the same
commutator argument and write the principal term $N^*g$ with
$l-1$ tags in $g$. Use the cutoff from $\Omega_s$ to $\Omega_{s+1}$.
Two separate first-order integrations by parts give

$$
\begin{aligned}
\|\chi N^*g\|^2-\|\chi Ng\|^2
&=\langle g,\chi^2[N,N^*]g\rangle\\
&\quad+\langle g,(N\chi^2)N^*g\rangle
-\langle g,(L_E\chi^2)Ng\rangle .
\end{aligned}
$$

The scalar product is conjugate linear in the first slot, and
$L_E$ is the derivative part of $N^*$. The first case gives
$\|\chi Ng\|\le C\Delta^{l/2}$. The commutator is $\Delta$
times ordinary insertions so its pairing costs
$O(\Delta\,\Delta^{(l-1)/2}\Delta^{(l-1)/2})$ by induction on the
larger support. The other terms are bounded by
$C\Delta\|g\|_{\Omega_{s+1}}(\|\chi N^*g\|+\|\chi Ng\|)$.
Use $2xy\le x^2+y^2$ to absorb half the unknown square and use
the $l-1$ bound on $g$. This proves the induction. All commutations
in an induction step precede its cutoff. In particular every
boundary term has an available outer norm.

For each $i$, the following identity has all scalar multipliers
on the indicated side,

$$
\begin{aligned}
p_0 B_i={}&-(L_{E_{ZV}}-p_0)L_{E_{ii}}+\mathcal D_i\\
&+(L_{E_{Zi}}-\eta(E_{Zi}))L_{E_{iV}}
+\eta(E_{Zi})(L_{E_{iV}}-\eta(E_{iV})).
\end{aligned}
$$

Expansion cancels the second-order products without differentiating
$p_0$ on the left. The only uncancelled terms are
$p_0L_{E_{ii}}$ and $-\eta(E_{Zi})\eta(E_{iV})$.
The tags on the four summands are respectively the adjoint for
$E_{ZV}$, the two-body difference, and the adjoints for $E_{Zi}$
and $E_{iV}$. Left multiplication
by $1/p_0$ is ordinary. Substitute this identity for every designated
vertex. There are at most $4^l$ terms of atomic length at most
$3d_w$ (count a product inside $\mathcal D_i$ as two).
This proves the variable word estimate.

**Freezing, with a remainder bound.** Induct on suffix length for $P[R]_{\rm fr}f$, where $P$ is any
variable prefix. The induction includes ordinary and designated
vertices in either string, total length $\le d_w$. Length zero of
the suffix is the variable case. Write the suffix as $A_1R'$,
use the one-hit identity solved for $[A_1R']_{\rm fr}f$ and
apply $P$ on the left. The leading term has prefix $PA_1$ and
suffix $R'$ with exactly the old total $l$ of designations.
In every other term the suffix is shorter by one, $A_1$ disappears
and one later vertex becomes ordinary. A factor $\Delta$ pays
for the loss of at most two designations. The induction applies
even when $P$ differentiates the new contraction, by the external
derivative estimate. More explicitly, after $e$ coefficient hits
the contribution to the norm from each resulting term is at most

$$
C_{d_w}\Delta^e\Delta^{(l-2e)_+/2}
\le C_{d_w}m^{-l/4}.
$$

This also describes ordered Leibniz forests. Each derivative that
hits a coefficient sends a forward edge to that vertex. A component
of $r\ge2$ vertices has $r-1$ edges and one terminal vertex since
the graph is acyclic with outdegree at most one and strictly
increasing indices along edges. Incoming derivatives at a vertex
are contracted in their inherited order, fixing each slot, and
at most one derivative from that component reaches $f$.
Interlaced components leave their terminal derivatives in their
original order. At most $2e$ vertices are in nonsingleton components.
The suffix proof keeps untouched singleton differences intact.
This proves (M7).

**Dependence on length.** For clarity one possible coarse majorant for single vertices is as
follows. Put $d'=d_w+1$, $L=3d'$, and take $A_0'\ge2$ bounding the
scaled coefficient seminorms through order $8d'+8$ of the original
vertices and the displayed special and substitution factors, including
the two pivot multipliers. The estimates refer to a vertex written as
one scalar times a rank-one derivative plus one scalar multiplication.
For a fixed sum expand first and add the resulting bounds.
Take $C_\chi'\ge1$ bounding
$|N\chi|/\Delta,|L_E\chi|/\Delta$ in the adjoint steps. Recursively put

$$
A_{i+1}'=2^{100d'}(1+A_i')^{16},\qquad A'=A_{8d'+8}' .
$$

Each new one-hit or bracket coefficient uses at most one additional
derivative and at most sixteen old factors or pairings per product
term. Indeed a direction has three factors, a differentiated
coefficient has at most three, and a constant matrix product has two
outer products with a single inner pairing. The external Leibniz
count for each product at order $k'$ is at most $16^{k'}$,
covered by the recursion. Along one chain there are at most $d_w$
hits in the freezing induction, at most $d_w$ commutator or terminal
reductions that lower the tag count, and at most $L$ ordinary
coefficient hits. Commuting the principal term merely permutes
vertices. In the adjoint inequality the branch estimating $Ng$
reduces its tag count before using another adjoint step. Commutator
branches replace the participating products by products of no
greater atomic length. Thus the displayed number of seminorms
suffices.

With $T=4096(1+L)$ an ordinary base norm bound is

$$
H_0=\sqrt2\, [\,2(1+4L)(A')^3(1+\sqrt{K(K+1)})\,]^L .
$$

Use $H_l=16 T^2(1+C_\chi')^2 H_{l-1}$ for the tag induction.
To verify this count, there are at most $L$ crossings, each with
at most four product pairs and four choices of commuted atoms,
with at most ten single-vertex summands (two sets of four hits
and two matrix products). The terminal correction has at most ten
summands. Thus the null case and the error from moving an adjoint
each cost $\le T H_{l-1}$ in units $\Delta^{l/2}$.
In those units put $X=\|\chi N^*g\|/\Delta^{l/2}$, $H=H_{l-1}$.
The inequality just proved gives
$X^2\le(T^2+T)H^2+4 C_\chi' H(X+T H)$, which fits the stated recursion
including the crossing error. Finally $2(1+4d')^{d'}4^{d'}H_{d'}$
suffices for (M7), with the corresponding sums
of absolute constants for finite linear combinations. The particular
majorant is inessential. No degree growing with $m$ is used here.

Two equivalent ways to track the inductions may help check the
constants. In the tag induction measure the norms in units
$\Delta^{l/2}$. The cost of crossing a neighbor with one tagged
factor, or of a right-end correction, is at most $K' H$ where
$H$ bounds the normalized norms of the finitely many lower-tag
terms in the current step, including all crossings
(zero is allowed for an empty list), and
$K'=T(1+C_\chi')^2$. A localized adjoint square obeys
$X^2\le Y^2+K'H^2+K'H(X+Y)$ with $Y$ the null comparison norm
on the next larger support, using also the norm of $g$ in $H$.
Thus $X\le Y+2K'H$ by factoring $X^2-Y^2$.
The rightward argument is available for $s+l\le R_w+1$
when $l>0$, as every error it calls has fewer tags and its
terminal terms either vanish or lose a tag. The leftward argument
uses $s+l\le R_w$. Together the two traversals cost at most
$(2L+3)K'H$, within the displayed recursion.

In freezing one may keep a finite sum of ordinary vertices as
one letter after each hit. Label a vertex of scalar size $a'\ge0$ and
designation $i\in\{0,1\}$ by weight $a't_0^i$, $t_0=m^{-1/4}$.
The hit of vertices of sizes $a',b'$ has size $a'b't_0^2$ and
designation zero, so its weight does not exceed the old product.
The variable estimate applies with a common constant to these
finite sums after their sizes are factored out, by the preceding
coefficient bounds and the fixed depth. With $s$ frozen positions
there are $s$ alternatives (one leading term and $s-1$ hits),
all with one fewer frozen position. Iteration gives a factor
$s!$ on that common constant and preserves the weight bound.

**The original center at a translated circuit.** For $I=123$ or $3$, freeze the $j$th power of the corresponding
sum of $B_i$. There are at most $3^j$ words. In the reversed
generator order the same sum occurs at every position, giving
exactly $\Pi_S(N_I/m-\omega_I)^j\Psi_n$. Squaring gives
(M8). In particular a threshold projection has not
been put between generators.

Make the change of variables $\Phi_\vartheta$ in (M1).
At fixed base it translates $\mathcal T$, including the phase
of its third image before conditioning on it. The orbit through
a localized root consists of regular roots, the inverse phase
recovers the preimage, and $P_0,P_3$ stay fixed. Thus the ratio
of the original to the translated density is
$|\det J(U)|/|\det J(U_\vartheta)|$. It and its reciprocal are
bounded by

$$
D(\vartheta)=
\exp\{C'\sqrt m(\min(|\theta|,\pi)+\min(|\theta'|,\pi))\}.\tag{S74}
$$

Indeed integrate the two derivatives along shortest arcs, whose
lengths are bounded by the indicated minima even on later periods.
For $|\theta|,|\theta'|\le m^{-3/4}$ the image is in $\Omega_0$
eventually and $D^{1/2}\le e^{C'm^{-1/4}}$.
Expand at $\omega_I(U_\vartheta)$. In the norm in
(M9) before squaring, the term of power $l$ in
the newly centered operator is at most

$$
e^{C'm^{-1/4}}\binom jl (2C_\omega)^{j-l}
m^{-3(j-l)/4}\sqrt{C_l}\,m^{-l/4}.
$$

This follows from (S73) at the same $w$, and
(M8) on the image. Summing and squaring proves
(M9) with
$C'_j=e^{2C'}(1+2C_\omega)^{2j}\max_{l\le j} C_l$. □

**What the translated estimate controls.** The count on translated roots bounds the integral of squared norms at the translated circuit. The coefficients and the reference measure in the claimed moment still belong to the original graph. Both the freezing rule and the bound on the change of center are needed for this reason. The two choices of the generator are the projector onto the entire matched triple and the projector onto its third line.

<a id="step36"></a>

### 36 · T7 · Projected amplitude error and the true tail

Uses entries [01](#step01), [18](#step18), [34](#step34), [35](#step35)  ·  [Back to the list](#sec3)

Because $\Pi_S$ need not commute with the window, a tail estimate on the bare number distribution alone cannot remove this window. The argument applies the projected estimate of entry 35 at the translated circuit, always integrating over the original roots. For a count-dependent choice of a single coordinate such as $n_b$ the squared norm is bounded by the sum of squared norms over all coordinates.

◦ `app_transfer.tex:lem:window (T7), lem:T7 / lines 628--644`

#### Removing the two windows

We apply T7a to both occupation generators and integrate
their phase shifts. The norm to control is the one
*after* threshold projection.

**Lemma T7 (projected window error).** With the windows specified below, for every fixed $D_0'>0$,
uniformly in the trials and bands above,

$$
\int_{\Omega_{\rm loc}}\left(\sum_n|P_{{\rm w},n}-P_U(n,S)|
+|{P_{\mathrm{pin}}}-P_U(n_b,S)|\right)\mathrm{d}\mathcal R_v
=O_{D_0'}(m^{-D_0'}).
$$

The estimate is for the full sum over masks. A polynomial number
of trials is allowed by increasing $D_0'$.

◦ `sm_transfer.tex:sm:K1470 (S13.5) / lines 872--994`

#### S13.5  Window error after projection

*Proof.*  On the real line choose the two windows using the step
obtained by integrating and normalizing
$\psi(s)=\exp(-(1-s^2)^{-2})$ for $|s|<1$, zero elsewhere.
Scale the transitions to the intervals from half-width to full
width. For the third window one can reflect the transition at zero.
Fix integer $j\ge1$. On $[0,K]$ write

$$
1-w_I(l)=(l-\omega_I)^j q_I(l).
$$

Use the quotient off the plateau and zero inside. Apply the same
definition on the real line and multiply $q_I,w_I$ for Fourier
inversion by a smooth cutoff of this type equal to one on $[0,K]$
and supported in $[-1,K+1]$. Every denominator off a plateau
is at distance at least $3\min(\epsilon_L,\epsilon_3)/8$
from its complex pole. On a plateau the quotient is identically
zero including any point where division would be undefined.

We give details of uniform Fourier constants. For $s$ in the bump
put $d_s=1-|s|$. On the complex disc of radius $d_s/32$,
$1-z'^2$ differs from $1-s^2$ by at most $(1-s^2)/8$.
Hence $\operatorname{Re}(1-z'^2)^{-2}\ge1/(8d_s^2)$. Cauchy's bound on the
$k'$th derivative is
$k'! (32/d_s)^{k'}e^{-1/(8d_s^2)}$.
Maximizing in $1/d_s$ and using $k'!\ge(k'/{\rm e})^{k'}$
gives $64^{k'}(k'!)^{3/2}$, with the endpoint extensions smooth.
For the integrated step use $\int\psi\ge e^{-16/9}$ from $|s|\le1/2$.
Choose $\epsilon_L,\epsilon_3<1$ and put $b=\min(\epsilon_L,\epsilon_3)$,
$r=3b/8$. For a bound $A B^{k'}(k'!)^{3/2}$ one scaled step may
use $A=8,B=256/b$, and the reciprocal power off the plateau may
use $A=(2/r)^j,B=2/r$ by Cauchy's formula. Products use the
product of the $A$'s and the sum of the $B$'s by Leibniz.
The complement $1-w_I$ adds one to $A$. Thus for each Fourier
function $A_j=2\cdot 8^4(2/r)^j$, $B_j=4\cdot256/b+2/r$ suffice,
including the two cutoff steps. With
$\widehat f(\tau)=(2\pi)^{-1}\int f(l)e^{-i\tau l}\mathrm{d} l$,
integrate by parts $k'=\lfloor(|\tau|/(2 B_j))^{2/3}\rfloor$
times. Using $k'!\le(k')^{k'}$ when $k'\ge1$ gives the uniform
envelope

$$
|\widehat f(\tau)|\le F_j e^{-c_j|\tau|^{2/3}},\qquad
F_j=(K+2) A_j/\pi,\qquad c_j=(\log2)(2 B_j)^{-2/3}.
$$

Before projection use $1-w_{123}w_3=(1-w_{123})+w_{123}(1-w_3)$.
At each root the two inverse Fourier integrands on $\Psi_n$,
after projection, are respectively

$$
\begin{aligned}
&\widehat q_{123}(\tau)\,
\Pi_S(N_{123}/m-\omega_{123}(U))^j e^{i\tau N_{123}/m}\Psi_n(U),\\
&\widehat w_{123}(\tau)\widehat q_3(\tau')\,
\Pi_S(N_3/m-\omega_3(U))^j
e^{i(\tau N_{123}+\tau' N_3)/m}\Psi_n(U).
\end{aligned}
$$

The coefficients and the powers here are evaluated at the original
root by the scalar quotient identity. On a degree $n$ ket the
exponential sends $\Psi_n(U)$ to
$e^{in\tau/m}\Psi_n(U_{\tau/m,-\tau'/m})$. Indeed multiply the
one-body phase by $e^{-i\tau/m}$ and inspect its values on
$P_0-P_3,P_3,Q_0$. It acts only on the ket, and does not transport
the scalar quotient or its center. This gives the exact reason
for the original center in (M9). With the absent
variable set to zero, in the box $\max(|\tau|,|\tau'|)\le m^{1/4}$
the array norm before Fourier weights is $\le\sqrt{C'_j}m^{-j/4}$
by that estimate.

Outside the box, apply (S74) and the raw tensor
estimate at the translated images with multiplicity
$M=2(1+2/\epsilon_N)^{13}$ from T6. If $C_\Omega$ bounds the
two original center moduli, then binomial expansion gives the
norm bound

$$
\sqrt M\big(C_\Omega+\sqrt{3K(K+1)}\big)^j
D(\tau/m,-\tau'/m)^{1/2}.
$$

The extra $\sqrt3$ per derivative bounds the Frobenius norm of
either projector. This argument works at each fixed frequency pair,
without an inclusion in $\Omega_0$ or any new pilot test.
For $x\ge0$,

$$
\sqrt m\min(x/m,\pi)\le\pi^{1/3} m^{-1/6} x^{2/3}.
$$

For $x\le\pi m$ use $x^{1/3}\le(\pi m)^{1/3}$ in $x/\sqrt m$.
For $x\ge\pi m$ use $x^{2/3}\ge(\pi m)^{2/3}$.
Thus for $m\ge(C'\pi^{1/3}/c_j)^6$ the square-root density cost
uses at most half the decay in each variable. Let
$L(b')=\int_\mathbb{R} e^{-b'|\tau|^{2/3}}\mathrm{d}\tau =3\Gamma(3/2)(b')^{-3/2}$.
In dimension $s=1,2$ the remaining integral outside the box is
bounded by

$$
F_j^s L(c_j/4)^s e^{-c_j m^{1/6}/4}.
$$

This handles all periods. Minkowski's integral inequality applies
using these pointwise envelopes even when the Fourier coefficients
depend on the root. The total error in array norm through $Km$ is
therefore at most $C_{j,K}(m^{-j/4}+e^{-c_jm^{1/6}/4})$.

For the true tail, C1 gives
$\mathbb{E} e^{s n}=[(1-\lambda^2)/(1-\lambda^2 e^{2s})]^{k/2}$.
Take $s_0>0$ with $z_0=\lambda^2 e^{2s_0}<1$ and put
$A_{\rm tail}=z_0/(1-z_0)^2$. The second derivative of the log
moment is $\le2m A_{\rm tail}$ for $|s|\le s_0$.
For $x_m=\sqrt m\log m-2$ use $|s|=x_m/(2mA_{\rm tail})$ eventually.
Every allowed band omits true mass at most
$2e^{-x_m^2/(4m A_{\rm tail})}$ at any circuit after summing masks,
and the integral costs at most twice this by T6. All bands and
$n_b$ lie below $Km$ on the base locus eventually by fixed slack.
The true array has squared norm at most two on $\Omega_{\rm loc}$.
For a subset of its coordinates, even one chosen separately at
each root, use

$$
\sum_n\big|\|f'_n\|^2-\|f_n\|^2\big|
\le\sum_n \|f'_n-f_n\|\,(\|f'_n\|+\|f_n\|).
$$

Integrate and apply Cauchy–Schwarz, bounding the norm of the
windowed array by the original norm plus its error. Use the band
once and the singleton $\{n_b\}$ once. This proves T7 by taking
$j\ge4D_0'$. No inequality comparing the probabilities of two
successive noncommuting projections is used. □

<a id="sec12"></a>

## 12. Certification and the final comparison to physical probabilities

<a id="step37"></a>

### 37 · K-A · One likelihood event at the final circuit

Uses entries [X1](#stepX1), [02](#step02), [03](#step03), [13](#step13)  ·  [Back to the list](#sec3)

Use the actual dark and click parameters at finite size. The speed required in S5.6 is exactly (S18). The limiting mean for all bits is $\mathcal I$ by entries 02 and 03. Thus no rate of convergence of this mean is required.

◦ `app_transfer.tex:sec:Kprob (M.6), lem:Klike (K-A) / lines 654--667`

#### M.6  True probability of failures at any root

We apply a single likelihood bound at the final circuit. The exceptional
event will be independent of which root the algorithm selects.

**Lemma K-A (a one-sided likelihood tail).** For every fixed $\epsilon>0$ and all large $m$,

$$
\Pr_{\rm true}\{\log(P_U(S)/P_{\rm ref}(S))>m(\mathcal I+\epsilon)\}
\le 2\exp(-c_\epsilon m/\log^2(m+1))
+\exp(1-c_\epsilon\sqrt m/\log(m+1)).
$$

No rate of convergence of the F2 mean is required.

◦ `sm_info.tex:sm:Klike-alt (S5.6) / lines 843--914`

#### S5.6  A direct one-sided estimate for transfer

We derive the explicit constant in Lemma K-A
using only the limiting F2 mean and a single smoothing scale.
Working directly at the final circuit allows the bits to change without transporting an entire torus of tests. We use
S1's variance inequality, with a constant
$G\ge1$ depending only on a bound on squeezing. Setting its auxiliary
values equal to the test itself gives for every real function on masks
and every circuit,

$$
\operatorname{Var}_\pi F_0\le G\sum_S\pi(S)\sum_{S'\sim S}|F_0(S)-F_0(S')|^2,
\qquad \pi(S)=P_U(S),
$$

where neighbors differ by one bit. We also use the circuit speed
bound of F2 and `app_access.tex:sec:data`, lines 169–186. In
Frobenius chord distance the TV Lipschitz constant of the mask
law is at most $4(1+\nu)$. In particular the sum of absolute
probability derivatives along a unit skew direction is at most
$8(1+\nu)$. These inputs are uniform in $U$.

*Proof.*  For a real $L$-Lipschitz function in Hamming distance take
$X$ to be its centered value under $\pi$, $M(s)=\mathbb{E}_\pi e^{sX}$.
For $|s|L\le1$ the change of $F_0=e^{sX/2}$ along a bit edge
out of $S$ is at most $|s|L F_0(S)$, since $e^{u/2}-1\le u$
for $0\le u\le1$. Hence

$$
M(s)-M(s/2)^2\le G m s^2L^2 M(s).
$$

For $|s|\le(2\sqrt{Gm}L)^{-1}$, $L>0$, taking logs gives
$\log M(s)\le2\log M(s/2)+2Gm s^2 L^2$.
Iterate, using $2^j\log M(s/2^j)\to0$ at each fixed size by centering
and finite support. Thus $\log M(s)\le4Gm s^2L^2$ and either
one-sided tail at distance $y$ is at most
$\exp(1-y/(2\sqrt{Gm}L))$. This also applies when some masks have
zero probability.

Smooth the likelihood only in this proof. Pass $\pi$ through
independent flips of probability $1/(m+1)$ to get $\pi^+$. Then
$\pi^+\ge (m/(m+1))^m\pi\ge e^{-1}\pi$ and
$\pi^+(S)\ge(m+1)^{-m}$. Put

$$
Z_U(S)=\log(\pi^+(S)/P_{\rm ref}(S)),\qquad
g(U)=\sum_S\pi(S)Z_U(S).
$$

The log likelihood on true data is at most $Z_U+1$.
For adjacent reported masks every summand in the channel probability
changes by a ratio between $1/m$ and $m$. Consequently one may take

$$
L_m=1+\log(m+1)+|\log(d/p)|+|\log\min(d,p)|
$$

for the Hamming Lipschitz constant of $Z_U$, and $mL_m$ for a
uniform bound on its magnitude. The mean $\mathbb{E}_U g(U)$ is at most the
mean unsmoothed log likelihood since the difference is minus an
expected relative entropy. Along a unit skew direction,

$$
|\dot g|\le m L_m\sum_S|\dot\pi(S)|
+\sum_S\frac{\pi(S)}{\pi^+(S)}|\dot\pi^+(S)|
\le8(1+\nu)(m L_m+{\rm e}),
$$

using contraction of the signed derivative by the channel.
Shortest path length is at most $\pi/2$ times chord distance by
principal angles (here $\pi$ in the factor is the circle constant).
Apply Haar concentration at $\epsilon m/4$, and the preceding
conditional mask bound at $\epsilon m/4$. For large $m$ the F2
mean is at most $m(\mathcal I+\epsilon/4)$ and $1\le\epsilon m/4$.
For example eventually $L_m\le 3\log(m+1)$ and the chord Lipschitz
bound for $g$ is at most $16\pi(1+\nu)m\log(m+1)$.
One may take

$$
c_\epsilon=\min\left\{
\frac{c_H\epsilon^2}{16(16\pi(1+\nu))^2},
\frac{\epsilon}{24\sqrt G}\right\},
$$

decreasing it for a common upper bound on the mean parameter if needed. □

<a id="step38"></a>

### 38 · M, grid bound · All images over passing bases

Uses entries [06](#step06), [17](#step17), [32](#step32), [33](#step33), [34](#step34), [37](#step37)  ·  [Back to the list](#sec3)

◦ `app_transfer.tex:sec:Kprob (M.6), eq:all-images (M10) / lines 677--753`

**Charging every image.** Use a deterministic interval $[v_-,v_+]$ strictly inside $(0,1)$
containing ${a_0}$ in its interior, with fixed rational endpoints chosen
sufficiently close to ${a_0}$. Take the endpoints and equal subdivisions,
$N=\lceil m^2(v_+-v_-)\rceil$ subintervals. Thus the mesh is at
most $m^{-2}$ and the grid $\mathcal G_m$ has at most $3m^2$ elements.
For every fixed $\varepsilon>0$, choose the base error small enough
for $|\log(W_*/P_{\rm ref})/m-\mathcal I|\le\varepsilon/2$.
Outside the exceptional set in Lemma K-A with
$\epsilon=\varepsilon/2$, denoting the good event by $\mathcal H$,

$$
P_U(S)\le e^{\varepsilon m} W_*
$$

holds simultaneously for all those bases over the mask. This single
event is independent of any choice of root.

Write $\mathcal B_v^{\rm pass}$ for the passing base locus, including
the trial and base tolerances, before the third image is chosen.
For each trial let $\mathcal X_v$ be a measurable event on the
incidence coordinates with conditional probability at most $e^{-c_6m}$
over the full $\mathcal T=(b,V)$ at every such base. For this purpose
define failure of inverse-dependent tests also at singular points.
Then

$$
\begin{aligned}
&\Pr_{\rm true}\big(\mathcal H,\ \exists v\in\mathcal G_m,\
\exists\text{ regular root on the base locus in }\mathcal X_v\big)\\
&\quad\le\sum_{v\in\mathcal G_m}\int
\mathbf{1}_{\mathcal B_v^{\rm pass}}\mathbf{1}_{\mathcal H}\mathbf{1}_{\mathcal X_v}
P_U(S)\,\mathrm{d}\mathcal R_v\\
&\quad\le e^{\varepsilon m}\sum_{v\in\mathcal G_m}
\int W_*\,\mathbb{E}_{b,V}(\mathbf{1}_{\mathcal X_v}|\det J|)\,\mathrm{d}\Lambda_v\\
&\quad\le 3m^2 C(2)^{1/2}
\exp\{(\varepsilon+2\eta-c_6/2)m\}.
\end{aligned}\tag{M10}
$$

Here $\mathrm{d}\Lambda_v$ denotes the base measure in (M1),
including the sum over $S$, the density $\varrho_v$ and the
conditional orientations of $Y'$, restricted to the base locus.
The first inequality counts only regular roots over passing bases.
This restriction is needed for the comparison to $W_*$ and the
conditional probability bound.
Next use (M1). By (M3),
$\mathbb{E}_{b,V}|\det J|^2\le C(2)e^{2\eta m}$ even for the integral
over *all* $b$. Cauchy–Schwarz costs $e^{-c_6m/2}$ and
(M2) costs the second $e^{\eta m}$. There is no factor
for $2^m$ masks or for the number of possible readings. This
estimate applies in particular to failure of the image test itself.
For failure of localization together with the inner pilot event
use $e^{-c_1m}$ on rare bases and $e^{-2c_5m}$ on common ones.
The rate for the determinant derivative can be fixed in T5 and
included here. No shifted test or comparison of Haar densities
conditional on a selected root enters this argument.

**The alignment test at a grid root.** Use the variable-tilt equations (S36) of F14 and their
compression to the matched triple. At the center write $x'_*$ for
(I7) and $s_*=1-f_0''(x_\circ)x'_*>0$.
The two complementary test directions $Q_0 B_*,iQ_0B_*$ are
deterministic given a record, before drawing $V$. As shown in F14,
the correction to the reduced derivative is bounded by a constant
times the fixed compression error, with convergence of the reduced
entries as the base and image tolerances shrink. These bounds persist
for $v$ near the center without multiplying a tolerance by $m$.
Consequently for

$$
G_{\rm al}=\log v-f_0'(x)
$$

the event of a singular derivative matrix or
$|G_{\rm al}'-s_*|>s_*/4$ has conditional probability
$\le e^{-r_a m}$ at all sufficiently typical bases, for some
$r_a>0$. This uses the fixed-accuracy compression first, then
the image accuracy and its exponential estimate, then the base
accuracy. It is an assertion over $b,V$ and requires no alignment.
We can include it in (M10).

<a id="step39"></a>

### 39 · T8 · Certification at all readings

Uses entries [06](#step06), [07](#step07), [09](#step09), [11](#step11), [12](#step12), [14](#step14), [17](#step17), [30](#step30), [34](#step34), [37](#step37), [38](#step38)  ·  [Back to the list](#sec3)

◦ `app_transfer.tex:sec:thresholds (M.7), lem:T8 / lines 754--804`

#### M.7  Finding and certifying a candidate

The estimates so far concern exact roots. We must find one
using finite readings and show that every accepted candidate
has the margins needed for transfer.

**Lemma T8 (acceptance and localization).** For any sufficiently small prescribed outer record tolerance,
fixed $C_{\rm al}>0$ and polynomial output precision requirement
there is a polynomially capped search on sufficiently precise
internal readings. Every pass represents a nearby exact regular
eligible root of the ideal data. With true probability $1-O_D(m^{-D})$
for every fixed $D$, simultaneously for all allowed readings,
at least one grid trial passes, and every geometric candidate
at every trial is localized. The search uses the unshifted pilot
only. The maximum over sparse compressions and
the tests on shifted circuits enter only the proof.

*Proof.*  We first specify the order for the exact construction. Use
the margins of T5, tightened where needed for local perturbations.
Choose the coarse pilot by F13 for a small fixed fraction of
$\mathfrak b$. Establish the available common and rare rates, fixing
the joint image accuracy, then take base tolerance small for
(M10) as detailed in Table S5.
In particular choose $c_6>0$ strictly smaller than
$\min(c_1,2c_5,r_b,r_a)$ and require
$2\eta+\varepsilon<c_6/2$. The union of the fixed number of failures
has conditional probability $\le e^{-c_6m}$ eventually. The image
error used here is strictly inside the numerical image margin.
Use separate tests of the base alone and of the joint image. Thus
the image exponent remains valid after any further tightening of the base test.
By Lemma K-A and (M10), on the true data
outside every inverse power, all geometric candidates are localized,
all the specified grid roots have the image test, and all have the
stated derivative sign. These conclusions hold regardless of the
initialization, solver or subsequent choices.

A single unshifted pilot witnesses existence. Amplify its
success before testing the grid, then use the simultaneous
estimate above at the final circuit. Numerical certification
uses separate margins for the base, image and alignment. For
$N_F$ damped steps at Lipschitz bound $L_F$ and target parameter
$p_m$, a sufficient starting precision is

$$
b_s=6p_m+(N_F+4)\lceil\log_2(2L_F+2)\rceil+
4\lceil\log_2(m+2)\rceil .
$$

The spectral powers must reach this precision including the
normalization and fixed pilot updates. Supplemental Material, Sec. S13.6 and Supplemental
Material, Sec. S15.2.2 give the guards. This proves T8. □

◦ `sm_transfer.tex:sm:K1880 (S13.6) / lines 995--1297`

#### S13.6  Localization and certification in T8

*Proof.*  We follow the choices in the proof of T8 in Appendix M.
First construct the branch of exact solutions through the
central tilt. Then compare finite trajectories with this branch,
uniformly in the readings.

**Producing the unshifted branch.** Here are the remaining inputs from F4,
F5, F6,
F13, F10–F11 and
F12.
For any one fixed prefix with $f\beta>1$ the gap and top location
tests, at fixed accuracy, fail with exponentially small true
probability. Each fixed finite pilot has the empirical second
moment convergence of F5. For a sufficiently late fine prefix
and large but fixed update count, its pilot $w_f$ is arbitrarily
typical for the full string and has arbitrarily small fixed normalized
residual at ${a_0}$, with probability at least $0.99$ eventually.
For each prescribed mean-square discrepancy a fixed coarse pilot
can be chosen first so that the limsup expected squared normalized
distance up to sign to every sufficiently late such fine pilot
is below that discrepancy. F10 asserts with probability $1-o(1)$
that every sufficiently typical field of sufficiently small fixed
residual at ${a_0}$ has the needed inverse and sparse estimates,
with reserve for fixed perturbations. We give the neighborhood and
solver details to specify the use of F12.

Choose fixed neighborhoods of the F10 estimates on which the
Jacobian inverse is bounded by $C_F$, by the perturbation argument in Sec. M.3 of the paper. For a center field $w_f$ as above,
the same holds at $v$ sufficiently near ${a_0}$ since the multiplier
and derivative changes are $O(|v-{a_0}|)$ uniformly, including the
site derivative. The derivative of $M_v(A)$ in $v$ is bounded
by $C|A_i|$ at site $i$. Thus at this field
$\|F_v^{\rm sc}(w_f)\|_m\le \|F_{a_0}^{\rm sc}(w_f)\|_m+C|v-{a_0}|$,
where $F_v^{\rm sc}$ denotes our scaled equation $F$ at $v$.
Take the interval short enough that the whole trajectory below
stays in the neighborhood and within a distance to the fine
pilot as small as needed for the base tests and coarse pilot
distance. At any such point a step
$w_{\rm new}=w-J^{-1}F/m$ has

$$
\|F(w_{\rm new})\|\le(1-1/m)\|F(w)\|+
C\|F(w)\|^2/m^2\le(1-1/(2m))\|F(w)\|.
$$

The Hessian in Euclidean norm is bounded by a constant by the
site second derivatives. The last inequality holds for $\|F\|=O(\sqrt m)$
eventually. Total displacement is at most $2C_F\|F(w_f)\|$,
so the step bound and the neighborhood condition close by induction,
giving a zero. In a sufficiently small common ball about $w_f$
the segment averages are invertible by the same sparse argument
at $w_f$. All these roots are unique there and form a smooth
branch by the implicit function theorem with room to spare at
the endpoints.

The choices just made can be met with uniform slack. First fix a
normalized displacement budget strictly smaller than the available
radius, the desired base error times a sufficiently small constant
and $\mathfrak b/1000$. Changes of bounded Lipschitz tests are bounded
by normalized norm differences, and second moment changes by these
differences times the sum of normalized norms. Choose the rational
endpoints so the preceding displacement bound uses less than half
the budget from the parameter change. Put
$\sigma_0>0$ strictly below the smaller endpoint distance from
$\log {a_0}$ in log coordinates, also for the actual parameters
eventually. After fixing this interval, require the fine pilot to have sufficiently
small residual and typicality at ${a_0}$ so the remaining displacement
budget suffices and
$|G_{\rm al}({a_0})|<s_*\sigma_0/8$ at the resulting zero.
This follows from $f_0'(x_\circ)=\log {a_0}$ and continuity of the
count test. We use a fixed error here. F13 and Markov allow the
distance between the coarse and fine pilots to be below
$\mathfrak b/1000$ up to sign with failure below $0.005$ eventually,
by choosing the coarse discrepancy first below
$0.002(\mathfrak b/1000)^2$ and taking the fine prefix and depth
last. The prefixes may be rational. Indeed the upper bound in
F13 for this root mean squared discrepancy is the sum of the
square roots of the coarse and fine scalar deficits from their
respective fixed points, and the square root of the difference
of the two fixed points. The middle change of fixed point is
uniformly small for all sufficiently late fractions by continuity
at one. Take a rational coarse fraction there, then a sufficient
integer depth, then a rational fine fraction and its depth.
Both use $\lfloor fm\rfloor$ sites at the chosen fraction.
The coarse choice therefore preceded every small base error
that depends on its concentration rate.

For completeness, amplify the strict pilot conditions before
drawing a conclusion about numerical success. On an old event
of probability $>0.96$ impose these preliminary unshifted conditions
with additional slack, including F10 at the fine starting field.
The top vectors, their $H_c W_c^{1/2}$ images and all fields of
both fixed pilots may be required to have arbitrarily small fixed
mass on every subset of sufficiently small positive fractional
size. For fields this follows by truncating the squared norms
using F5, separately on the two positive proportions. For an
initialized pilot, the unnormalized image is proportional to
$R_L w(f,0)$ and has bounded norm. The top eigenvector is obtained
from that image by $W_c^{1/2}$ divided by the top eigenvalue
bounded below. This proves the mass statements. The inner coarse
mass thresholds and their subset fraction are fixed before T5.
For perturbations one can impose further, smaller masses on a
smaller fraction for the two pilots, chosen after the fine one.
These latter tests concern only this old event. The probability
budget follows by the two bounds $0.99,0.005$ above and the finitely
many errors tending to zero. Use a compact subevent of mass $>0.95$
by regularity of probability on the compact circuit space times
the finite mask set.

The circuits whose conditional probability of this subevent is
at least $1/2$ have Haar probability at least $0.9$. The mean
Frobenius distance to this circuit set is at most
$\sqrt{\log(2/0.9)/(c_Hm)}$ by the lower tail at zero.
For any fixed sufficiently small $s>0$, outside
$2e^{-c_Hm s^2/4}$ eventually there is such an old circuit at
distance $\le s$. Its good masks have probability at least
$1/4$ under the new circuit by the circuit speed bound.
Distance in bits to these masks is $1$-Lipschitz. The negative
tail from the proof of Lemma K-A bounds its mean by
$2\sqrt{Gm}(1+\log4)$ since the distance is zero with probability
at least $1/4$. Hence for every fixed $\delta'>0$, the probability
of distance above $\delta'm$ is bounded by
$\exp(1-\delta'\sqrt m/(4\sqrt G))$ eventually at this circuit.
This is the neighborhood argument of F12 with explicit tails.
It only needs existence of a nearby old pair. The compact set
also makes the neighborhood events measurable.

At the new data impose both unshifted gaps by F4. To see exactly
what is stable, change $U$ by at most $s$ in Frobenius norm and flip
a set $T$ of at most $\delta'm$ bits. The changed weight factors
are supported on $T$ with bounded norm. The old top vector $u_c$
has residual in the new matrix at its old eigenvalue at most

$$
C\big(s+\|P_T u_c\|+\|P_T H_c W_c^{1/2}u_c\|\big)
$$

by expanding first the right weight factor and then the left one.
The spectral projection estimate already proved uses the new
second cutoff and the old top interval. The new top vector is
therefore close up to sign. For the normalization, the change of
$R_L^{-1}$ on the old image costs at most a constant times its
mass on $T$. At the next update the normalized discrepancy is
at most a fixed constant times the preceding one plus
$C(s+\|P_T w_{\rm old}\|_m)$, by site Lipschitz bounds and
zero value at zero. Iterate for the finite depths of both pilots.
The extra old mass thresholds can be taken so small that all
changes are as small as desired, then $\delta'$ and $s$ sufficiently
small. The argument gives persistence of the coarse mass tests
on their original fraction by the triangle inequality. Empirical
tests at the fine field change by a small amount, with an additional
$2\delta'$ for the bit labels. The residual changes by at most
a constant times $s$, the field distance and the old field mass
on $T$. F9 robustness at the old fine field gives the inverse and
segment estimates at the new fine field on the required neighborhood.
This proves the unshifted construction with all slacks on the
amplified event. It has required no perturbation of a shifted
spectral subspace.

**From a finite grid to alignment.** Apply the all-roots event of (M10) at the new data.
The constructed roots are geometric candidates at every grid point.
Between the grid points the branch has
$\|w'\|\le C\sqrt m$ and $\|w''\|\le C m$ in $\log v$.
Indeed the first partial parameter derivative of $F$ costs
$C\sqrt m$, its second pure derivative the same, its mixed
derivative has bounded operator norm and its field Hessian is
bounded. Differentiate the implicit equation twice and use the
common inverse. The count summands have bounded partial derivatives
through order two for $v$ in the trial interval by their displayed
Gaussian formulas. Therefore $|x'|\le C$ and
$|x''|\le C(1+\|w''\|_m+\|w'\|_m^2)\le C\sqrt m$.
The density $x$ stays in a positive compact interval. Thus
$|G_{\rm al}''|\le C\sqrt m$ throughout the interval.
A log grid spacing at most $m^{-2}/v_-$ costs $O(m^{-3/2})$
in the derivative. Hence $s_*/2\le G_{\rm al}'\le2s_*$
everywhere eventually. The two endpoint values have opposite
signs by the anchor inequality at ${a_0}$. A nearest grid point
to a zero has mismatch at most $2s_* m^{-2}/v_-$, inside
$C_{\rm al}/(4m)$ eventually. This proof checks slopes at
exact roots only. A fixed tolerance for a slope has not been
used as an $O(1/m)$ tolerance for a mismatch.

**Numerical tests and precision.** Use three nested margins, from stronger to weaker, for each
upper bound (reverse for lower bounds). The exact construction
satisfies the first, the algorithm tests the second, and the
third describes a geometric or eligible candidate. For the
coarse pilot distance take $\mathfrak b/120,\mathfrak b/60, \mathfrak b/30$ respectively. For alignment take
$C_{\rm al}/(4m),C_{\rm al}/(2m),C_{\rm al}/m$.
The further localization distance is $\mathfrak b/4$.
Other geometric margins are separated by fixed positive gaps.
Finite rational choices in these open gaps suffice.

Choose a polynomial integer $p_m\ge m^2$ after the downstream
precision estimates, large enough that data errors $\le2^{-p_m}$
meet W11 for the exact record. On every grid point start at the
fine pilot and perform a fixed $N_F=\lceil C_{\rm step}m(p_m+m)\rceil$
damped steps with guards on the inverse and field norm. Choose
$C_{\rm step}$ so the displayed contraction and displacement
bounds give Euclidean residual below $2^{-3p_m}$ on the exact
successful path with slack. For example $C_{\rm step}=10$ works
eventually since $C\sqrt m\,e^{-N_F/(2m)}<2^{-3p_m-1}$. Test $\|F(w)\|_2<2^{-2p_m}$ in ordinary Euclidean norm, the
bound on $\|J^{-1}\|$, the two pilot gaps and normalization bounds, distance to
the coarse pilot up to sign, sorted coarse masses, field norm,
Gram and frame pivots, the separate base and joint empirical
conditions including $b$, and alignment. Reject inconclusive
attempts. Use evaluation errors $\le2^{-4p_m}$ for the numerical
quantities, apart from the fixed rational targets with their own
reserved slack. The actual sparse and torus bounds are analytical
tests only.

Here are details ensuring the two directions of this comparison.

**1.** For the empirical tests, bound the second moments, hence the
probability outside a fixed large coordinate box by the moment
bound divided by the squared radius. On a sufficiently fine fixed
mesh use continuous linear interpolation on a triangulation,
separately for the two labels, tapering over one mesh outside.
The hat functions are bounded Lipschitz with fixed constants.
For a bounded unit Lipschitz test the resulting integral error
is bounded by the sum of absolute hat discrepancies plus twice
the mesh diameter and twice the sum of the two tail probabilities.
Indeed the interpolant on a simplex is a convex combination of
nodal values within the diameter of the evaluation point, for
each of the two measures. Use a separate test of
the second moment. Thus finitely many strict hat thresholds imply
the required tests, and sufficiently accurate empirical laws imply
the stronger hat bounds. Fix rational targets to within a small
part of the slack by compact-box Gaussian integration with bounded
tails. The base tests use only the first field and labels. The
joint hats are fixed before shrinking the base tests for the
image rate.

**2.** For spectral and inverse bounds one may count signs at
rational thresholds by inertia of a symmetric rational matrix,
using $J^T J$ for singular values. On a zero diagonal use a nonzero
off-diagonal two-by-two pivot if there is one, otherwise discard
the zero row. With permutations, Schur entries are ratios of
bordered minors of the original matrix, so bit lengths are
polynomial in the dimension and input bit lengths after clearing
dyadic denominators. Weyl's inequality with rounding enclosures
and strict gaps gives the desired tests. The guarded spectral
initialization of Sec. S15.2.2 takes both pilots to
starting error below $2^{-b_s}$, including the fixed nonlinear
steps and conversion to Euclidean norm. Each trajectory keeps
one consistent sign.

**3.** On the guards the Newton map has a Lipschitz bound
$L_F\le (m+1)^{C_F'}$ at any two guarded endpoints, also for
the data in component norm. This follows from the inverse
identity, the site derivative bounds, $\|F\|=O(\sqrt m)$
and the factor at most $\sqrt2m$ to convert component to
Frobenius error. It needs no inverse bound on a segment
joining two computed paths. Increase $L_F$ to cover the
polynomial sensitivity of all finite tests and conversions to
frame data on the pivot margins. For example take

$$
b_s=6p_m+(N_F+4)\lceil\log_2(2L_F+2)\rceil+
4\lceil\log_2(m+2)\rceil .
$$

Use starting, data and local step errors below $2^{-b_s}$,
taking more internal bits for the spectral powers and elementary
computations. Telescoping for $N_F$ steps costs at most
$(2L_F+2)^{N_F+2}2^{-b_s}$, sufficient also for the final tests.
Exact rational solves on rounded matrices have polynomial cost
by the same minor bounds. The fixed interior scalar roots can
be evaluated by the bracket and separated trisection method of
F12 since the crossings are transverse. On the
brackets the series for $\phi'$ has a geometric tail, and the
other smooth functions use range reduction and series as detailed in entry 40. Rational brackets, integer loop caps and
precision exponents can be fixed by existence. On successful
ideal trajectories the errors stay within every compulsory guard
by induction. On arbitrary data reject on any guard or cap
failure. This specifies a polynomial $b(m)$ covering all these
internal bits and a worst-case polynomial bit cap.

**4.** On any pass let $w_0$ be the computed value. For the ideal
data $\|F(w_0)\|\le2\cdot2^{-2p_m}$ and
$\|J(w_0)^{-1}\|\le C_0$ with the relaxed margin. The map
$y\mapsto y-J(w_0)^{-1}F(y)$ on the Euclidean ball of radius
$4 C_0 2^{-2p_m}$ about $w_0$ has Lipschitz constant at most
$4 C_0^2 K_0^2 2^{-2p_m}\le1/2$ eventually. It maps the ball into
itself. Its unique zero of $F$ inherits the relaxed tests by
continuity and the explicit precision gaps. Polynomial precision
losses still give error $\le2^{-p_m}$ in the record and completion,
using the ambient representation of W11. This argument works
on every attempted string satisfying the internal reading promise,
even outside the amplified event.

For one reading we try at most one field per grid value. Even
over all readings, for this fixed-length guarded implementation,
at most two distinct exact roots per grid value can be represented
by passes at fixed $S,U$. Indeed the two successful fine initial
fields agree up to sign to $O(2^{-b_s})$ by the tested gap,
increasing the pilot working precision for its fixed updates.
The equations are odd in the field. After aligning signs, the
two guarded paths differ by at most
$4(2L_F+2)^{N_F+2}2^{-b_s}$ by the endpoint comparison above.
Their associated zeros are therefore closer than $d_1$ in
Euclidean norm and coincide. In the later estimates we allow
even the larger set of all eligible candidates. On the true
success event all trials have the exact construction with the
stronger geometric and image margins and at least one has the
stronger alignment margin. They survive every allowed reading
where required. This proves T8. □

<a id="step40"></a>

### 40 · S15, bit accounting · Finite implementation of the search and query cost

Uses entries [03](#step03), [09](#step09), [11](#step11), [14](#step14), [15](#step15), [17](#step17), [30](#step30), [34](#step34), [39](#step39)  ·  [Back to the list](#sec3)

◦ `sm_access.tex:sec:w2work, int:costs (Table S7), sec:w2table (lines 409--449)`  
◦ `sm_cost.tex:sec:w11-bits`

**Local rows of the cost table.** Use $R=R_{\rm cost}$, $Z_0$ from the statement and the dimension guards in entry 30. The following rows give upper orders for indexed operations. The columns after the module are arithmetic calls, bits per value, and total bit operations including primitive scratch.

$$
\begin{aligned}
\text{Scalar rules and two pilots}\quad &R^{160}&R^{36}&\quad R^{600}\\
\text{Damped solves and T8, whole grid}\quad &R^{160}&R^{36}&\quad R^{600}\\
\text{One assembled W11 contraction}\quad &R^{20}&R^{20}&\quad R^{100}\\
\text{Sampled W11 vector}\quad &R^{30}Z_0&R^{20}&\quad R^{320}Z_0 .
\end{aligned}
$$

The $R^{36}$ includes exact elimination lengths. Solver operating and reading precision is covered by $O(R^{30})$. For the fixed sample powers the tighter vector count of (S70) also yields $O((m+1)^{490+k_0+n_i+n_o})$ indexed bits. None of these bounds charges an entire run of the excursion to one query.

◦ `sm_access.tex:sec:w2primitive (S15.2.1) / lines 191--240`

#### S15.2.1  Fixed-precision subroutines

A useful common convention is to round after matrix solves and elementary
evaluations. Here are explicit primitive bounds with slack. If the target
has $b$ fractional bits and both the input bit lengths and the required
integer lengths are $\le W$, $W\ge b+10$, assume exponential and
trigonometric arguments of modulus $\le W$ and log or reciprocal
arguments at distance at least $2^{-W}$ from zero. Use at most
$O(W^{12})$ bit operations and $O(W^4)$ scratch bits for one
elementary value at the supplied dyadic arguments.
For an exponential of real or imaginary argument use $32(W+1)$ Taylor
terms, or increase the constant for complex arguments.
The factorial bound $n!\ge(n/\mathrm e)^n$ and successive tail ratio
$\le1/2$ give error $<2^{-W-4}$.
Integer arithmetic with a common denominator consisting of the input
denominator to this power times the last factorial uses
$O(W^2+W\log W)$ bits. For logs reduce by powers of two to $[1,2]$,
then sum $2\sum_{l\ge0} y^{2l+1}/(2l+1)$ with $y=(x-1)/(x+1)$,
$|y|\le1/3$, through $4(W+1)$ terms, using the same series for $\log2$.
The geometric tail remains adequate after multiplication by $O(W)$.
Square roots of nonnegative rationals are enclosed by bisection, with
$O(W)$ comparisons of integer squares. Use the geometric arctangent
series at $1/5,1/239$ for
$\pi=16\arctan(1/5)-4\arctan(1/239)$, which follows by
the tangent addition law and the interval $(3,4)$.
For rational inputs of comparable bit length use their integer
denominators in the same formulas. These constructions cover complex
arithmetic by real components. Composed functions use extra
precision for the derivative bounds before rounding, already accounted
for in the respective guards.

For a real symmetric or complex Hermitian dyadic matrix of dimension
$\le R$ and bit length $W$, exact congruence gives inertia.
If no diagonal is nonzero, replace one remaining coordinate vector by
the sum with another axis having nonzero off-diagonal pairing,
using a factor $i$ if necessary, to obtain a nonzero pivot.
These two axes in the current Schur complement can be treated as
original remaining axes modulo pivot projections. The modified pivot
is removed immediately, so its column in the original basis is a sum
of at most two original axes. Drop zero rows with their columns and
count null directions. To see the minor bound used in Appendix D, write each uneliminated Schur entry as the determinant with its row and column bordering the pivot block divided by the pivot determinant. This follows by triangular block elimination. Clear a common dyadic denominator first. The determinant expansion has at most $R!$ terms each of $O(RW)$ bits, including the bounded change of basis. This costs $O(R(W+\log R))$ bits per minor. Eigenvalues can be enclosed by dyadic
bisection with $O(W+\log R)$ probes per ordered eigenvalue to $W$ places,
starting with the maximum entry times dimension. At an eigenvalue
probe the inertia also gives equality counts. Apply to the Hermitian
square for singular values, testing squared margins. The error of
rounded input entries in operator norm is at most twice the dimension
times the entry error. Min–max on unit vectors bounds each eigenvalue
perturbation by this norm. Guarded inverses use the inverse identity
already given. These solve and test procedures need no exact eigenbasis.

◦ `sm_access.tex:sec:w2solver (S15.2.2), int:pilot-power (S15.2.2) / lines 241--393`

#### S15.2.2  Field solver and candidate tests

The following specifies the numerical part of F12, F14 and T8 for the
cost count. The strict margins in these lemmas, including success on the
amplified event, are hypotheses. In this subsection $j$ denotes the
current layer size and $R=C_R(m+1)^2$ can be the terminal upper bound.
Use the corresponding local bound for calculations at size $j$.

**Scalar rules.** Write $\alpha'=k/j$, $\rho=\alpha'\nu$, $d=(1+\rho)^{-1}$.
For $0<z<1$ find the positive $x$ satisfying

$$
(1+\alpha'/x)\left(\frac{1-z+x}{1+x}\right)^2
=1+\alpha'/\rho,\qquad
Q(z)=1-\frac{1+x/(1-z)}{1+\rho}.
$$

For $q=Q(z)$ set $t=q/(1-q)$ and

$$
J_q=\sum_{l\ge1}\frac{t[d(1+t)]^l}{(1+lt)^2},
\qquad j_q=q/(\rho+q).
$$

The scalar $z$ solves $z=fJ_{Q(z)}$ for the nonlinear target,
$z=fj_{Q(z)}$ for the linear start, with $f\beta>1$ for each selected
prefix including $f=1$ for the full-field coefficients.
F1 and the fixed-point calculation in Appendix H supply uniqueness and strict
slope on the positive branch. The $x$ equation is transverse.
Use fixed rational interior brackets, possibly smaller as a function of
the prefix and step. On a compact subinterval $d(1+t)\le1-\gamma_0$
the series tail after $l_0$ terms is at most
$t(1-\gamma_0)^{l_0+1}/\gamma_0$. Thus $O_{\gamma_0}(W)$ terms suffice
at $W$ places. Use trisection probes at both thirds of each bracket.
With derivative of fixed sign and modulus at least $g_0>0$ nearby,
one value has modulus at least $g_0$ times a sixth of the width.
Certifying one sign shrinks the interval to at most $2/3$ of its old length,
including when a probe equals a root. $O(W)$ iterations suffice with
$W+O(1+\log W)$ bits for internal scalar tests after fixing margins.
A constant enlargement of $W$ also covers rounding the series products
and sums. In detail, round the geometric ratio and each power
to $2^{-W'}$ with $W'=2W+C$ and fixed sufficient $C$. At ratio
at most $1-\gamma_0/2$ the propagated power error is
$\le 6\cdot2^{-W'}/\gamma_0$ by the geometric sum, including
the error of the ratio. Each denominator $1+lt\ge1$ and its
derivative is $l=O(W)$. A further $O((1+W)^3)$ multiplier
bounds the absolute cost of all remaining products, divisions
and sums on the compact brackets. With enlarged $C$ the total
is below $2^{-W-3}$. Nested $x$, $z$
and update solves have fixed nesting depth. Cache successive scalar
updates to adequate precision, since their finite number and the
derivatives at all selected steps are bounded at the fixed parameters.
One can search for the initial brackets with rational intervals and
strict signs, using derivative enclosures to verify local transversality,
or hardwire them. A capped search may stop with failure on other inputs.

**Pilot precision for the guarded search.** At layer size $j$ use $m=j$ in T8 and $p_m=p_{\rm test}(j)$.
Take $N_F$ and $b_s$ from the propagation estimate in T8.
The following rule gives each starting field Euclidean error
below $2^{-b_s}$ up to one sign. In particular it controls two
accepted readings of the same exact input. For the fixed-accuracy
application in F12 the shorter initialization there suffices.

For each prefix use the diagonal $W$ of F4 and the real operator
$B=W^{1/2}H_c W^{1/2}$ of the counting argument in T5.
Test the top interval and the next eigenvalue bound by inertia.
The positive semidefinite $I+B$ has largest eigenvalue
$\lambda'_1\in[1+g_s,2]$ on the tested gap, and the second is at most
$(1-\gamma_s)\lambda'_1$, with fixed $g_s,\gamma_s>0$.

Use a common bound $C(j+1)^C\ge1$ on the amplification of an error
in a unit direction through the guarded F5 normalization and fixed
updates, including conversion from $\|\cdot\|_j$ to Euclidean norm.
Such a bound follows from the normalization margin and bounded
site derivatives in the pilot comparison of T5. Set

$$
b_{\rm dir}=b_s+\lceil\log_2(C(j+1)^C)\rceil+8,\qquad
l=\left\lceil(10b_{\rm dir}+10j+10)/\gamma_s\right\rceil .
$$

Apply $(I+B)^l$ to all $2j$ real coordinate vectors. Some starting
vector has top component of magnitude at least $1/\sqrt{2j}$.
Consequently a column of at least half the maximum length has
normalized orthogonal component at most
$2\sqrt{2j}(1-\gamma_s)^l$. This is below $2^{-b_{\rm dir}-3}$.
Take the largest computed squared length, comparing dyadics.
Absolute column error below $2^{-5b_{\rm dir}}$ preserves the
factor two since the maximum length is at least $1/\sqrt{2j}$.
The normalization loss is $O(\sqrt j)$ and the distance of a unit
vector to the nearer signed top vector is at most twice its
orthogonal component. Thus the direction error is below
$2^{-b_{\rm dir}}$ with room for rounding. Use the F5
initialization and recurrence (H3) at $g=0$, testing
the fixed normalization and denominator margins. In that recurrence
the entries of $C$ are $d/(1-s)$ for $s=\lambda,-\lambda,0$.
The left side of (H2) has negative derivative bounded
away from zero on the chosen compact brackets by monotonicity of
$Q$ and positivity of $1-Q$. Reserve half the starting error for
these finite computations. Oddness preserves the common sign.

**Root and tests.** Use $c=1-z$ from the $f=1$ target and the F14 grid of mesh at most
$j^{-2}$ on a fixed rational interval around the target tilt.
For each $v$ on the grid, $A=w/\sqrt d$, and $M_v(A)$ as in W1 at tilt
$v$, form the real maps

$$
L_v(s)=\frac{s-v}{1-v-c(s-v)},\quad
F=w-U L_v U^\dagger\sqrt d\,(M_v(A)-cA),\quad J=\partial_w F.
$$

The scalar denominator is positive since $s<1$, $0<c<1$.
Compute the two real derivatives per site directly by product and
quotient rules. Start at the fine pilot and use
$w\gets w-J^{-1}F/j$ for the $N_F$ steps of T8.
That proof gives the contraction, total displacement and comparison
of guarded endpoints. Use the three margins there, including the
two pilot gaps, the separate base and image tests and the alignment
test. For the residual use an upper bound at most $2^{-2p_{\rm test}}$
with error at most $2^{-4p_{\rm test}}$, leaving slack at the
target $2^{-3p_{\rm test}}$. Reject on failed inverse or range
guards. Sorting squared coordinates computes the largest subset
masses. T8 implements the empirical comparisons with finitely many
hats. The torus and sparse compression bounds enter the analysis
only. Select the first passing trial before drawing estimator coins.

**Cost of precision.** On a doubled inverse and norm neighborhood one damped step has Lipschitz
constant at most $C(j+1)^C$ for simultaneous entry errors by the inverse
identity, bounded site derivatives and matrix products. The same bound
controls rounding injected into that step. For powers the individual
multiplication bound is $O((j+1)^C)$ acting on a propagated error,
and input changes contribute also the sizes of preceding powers
$\le 3^l$. Expansion of the product gives an absolute log loss
$O(l\log(j+1))$. Normalizing the selected column costs at most
$O(\sqrt j)$ in Lipschitz factor by the lower bound on its length.
The approximation holds up to sign for each near-maximal column on the tested gap. The remaining pilots
have fixed depth. The Newton error bound follows by summing the geometric
upper bounds on the propagation through the capped step count.
In particular $N_F=O(jp_m)$ and $b_s=O(jp_m\log(j+1))$ since
$p_m\ge j^2$ and $L_F$ is polynomial. The power count is
$O(jp_m\log(j+1))$. Including the column accuracy and the
propagation through the powers, it suffices to use

$$
O\big(b_{\rm dir}+l\log(j+1)+N_F\log(j+1)\big)
=O\big(jp_m\log^2(j+1)\big)
$$

fractional bits for working values and readings, with sufficiently
large fixed constants. In particular
$W_F=C_F R^{30}$ bounds working bits including signs and integer parts,
with $p_{\rm test}=O(R^{22})$. Exact solves and elementary functions
can use separate polynomial scratch and are rounded after evaluation.
When a comparison is unstable outside the promised good domain T8
requires only soundness of acceptance at an actual regular root.
Its local residual and inverse tests give that guarantee irrespective
of earlier search errors. On the amplified good domain all steps
needed for acceptance have the stronger margins. Thus rejection on a
violated numerical guard is consistent with both guarantees.

◦ `sm_access.tex:sec:w2table (S15.2.3) / lines 450--473`

Here are checks on the slack in these large exponents. With $R$ bounding
the dimension, dyadic lengths $O(R^{34})$ for path work and $O(R^{30})$
for solver work, a common dyadic denominator gives exact minor lengths
$O(R(W_F+\log R))$ in the solver. This is sharper than clearing unrelated
denominators. Hermitian squares double the denominator exponent plus
$O(\log R)$ extra numerator bits, fitting $O(R^{36})$.
The powers in the pilot take $O(R^{24})$ matrix steps, the damped
solver takes $O(R^{24})$ solves per grid point. An inertia test of all
singular values takes $O(R^{30})$ bisection rounds times $O(R)$ probes
per round with $O(R^3)$ arithmetic each. A real scalar solve with
nested transversal equations and geometric series is bounded by
$O((W_F+1)^4)$ primitive operations. The four linear factors allow
probes for the outer root, probes for an inner $x$ root, a geometric
series and evaluations of integer powers within that series. The
successive fixed pilot steps do not nest these solves. Dyadic probe
arguments may be rounded before evaluating their functions.
These counts fit $O(R^{160})$ even on the full grid and cover
sorted masses by direct pairwise comparisons. The crude elementary
cost $O((R^{36})^{12})$ per call still fits $O(R^{600})$.
For the W11 vector the primitive precision $O(R^{20})$ gives per-value
scratch bounded by $O(R^{80})$, elementary cost $O(R^{240})$,
and simple ring arithmetic costs $O(R^{60})$ per scalar operation.
The $R^{100}$ contraction row starts with the assembled scalar inputs,
so includes no numerical elementary exponential calls.

<a id="step41"></a>

### 41 · T4 · Conditional charge with the determinant

Uses entries [26](#step26), [30](#step30), [31](#step31), [32](#step32)  ·  [Back to the list](#sec3)

We now return to the joint evaluator. The coordinate $z_n$ in 31 has already been clipped. Any division to enforce the unit sum occurs once for the whole vector. The supremum in the conditional statement refers to readings of the exact record and completion, so it includes the recordings found by the finite search.

◦ `app_transfer.tex:sec:Kcharge (M.9), lem:T4 / lines 826--905`

#### M.9  Estimator error and normalization

**Bands and the joint W11 interface.** Compute the two integer band endpoints once from high precision
internal data. Enclose each real endpoint to error below $1/4$
and round the approximation inward to an integer. Each resulting
endpoint differs from the ideal integer endpoint by at most one,
so at most $3^2=9$ integer bands need to be considered at fixed
ideal parameters. No exact test at an irrational boundary is needed.
Each comparison below first fixes both integers and an exact record.

For joint output pass $D_1$ to Corollary 14. At the same trial and fixed band this gives the coordinates before normalization with error exponent $D_1+3$. The calculation there precedes transfer and
uses the ordered count pairs at each total. Denote the clipped
nonnegative array by $z$, the exact windowed vector by $p_{\rm w}$,
and the common coordinate cap by $m^{C_2}W_*$. For $Z'=\sum_n z_n>1$
use

$$
\|z-z/Z'\|_1=Z'-1\le\|z-p_{\rm w}\|_1,
$$

since $\sum_nP_{{\rm w},n}\le1$. Divide in this case and round
down at mesh at most $2^{-m^2}$, exactly once as in W11.
There are at most $m^2$ coordinates eventually. Thus the output sum is
bounded by $\min(1,m^{C_{\rm cap}}W_*)$ with $C_{\rm cap}=C_2+2$.
The triangle inequality gives cost
$2m^2 m^{-D_1-3}W_*+m^2 2^{-m^2}\le m^{-D_1}W_*$
eventually in the $V$ expectation of the supremum of the mean coin
error, using $W_*\ge e^{-Cm}$. The scalar version uses
$C_{\rm cap}=C_2$ and W11 directly. Write $e(V)$ for the
respective supremum of mean coin error against the windowed target
on this record. In both cases

$$
0\le e(V)\le {P_{\mathrm{w}}}+m^{C_{\rm cap}}W_*,\qquad
\mathbb{E}_V e(V)\le m^{-D_1}W_* .
$$

The supremum is over readings allowed for this exact record,
including its completion. At finite precision it can equivalently
be taken over a finite set of digit strings. In particular all
coins for this comparison are fresh after the search.

**Lemma T4 (conditional charging).** For each fixed admissible record set
$q_H=2(1+h)/h$ and $C_H=\max(C_{\rm cap},C_{10}/(1+h))$.
For every measurable $\mathcal X$ of completions,

$$
\mathbb{E}_V\mathbf{1}_{\mathcal X}|\det J|({P_{\mathrm{w}}}+{P_{\mathrm{pin}}}+m^{C_{\rm cap}}W_*)
\le 2 C(q_H)^{1/q_H}m^{C_H}\Pr_V(\mathcal X)^{1/q_H}
e^{M_0}W_* .
$$

Also $\mathbb{E}_V|\det J|e(V)\le m^{2-D_1}e^{M_0}W_*$ eventually.

*Proof.*  Use Hölder with $q_H,q_H,1+h$ on the indicator, the
clipped exponential centered at $M_0$, and the last parenthesis.
The reciprocals sum to one. Apply (M3), its exponential
moment bound and W10. On $\mathsf J\le M_0+\log m$ use
$|\det J|\le m e^{M_0}$ and W11. On the complement apply
the first inequality and the T2 tail. The cost in units of
$e^{M_0}W_*$ is bounded by

$$
m^{1-D_1}+2 C(q_H)^{1/q_H}m^{C_H}
(2e^{-c_\kappa\log^2 m})^{1/q_H}
\le m^{2-D_1}
$$

eventually for each fixed choice of the exponents. □

If $\mathcal X$ is an event over $b,V$ of conditional probability
at most $e^{-r m}$ at every base, use T4 at each admissible $b$,
then $M_0\le\eta m$ and

$$
\int\mathbf{1}_{\rm adm}\Pr_V(\mathcal X\mid b)^{1/q_H}\mathrm{d} b
\le \left(\int\Pr_V(\mathcal X\mid b)\mathrm{d} b\right)^{1/q_H}.
$$

Here $\mathrm{d} b$ is conditional sphere probability. This is Jensen's
inequality, extending the integrand by zero when a record is
inadmissible. By (M2), the integrated charge per trial and
band is at most

$$
2 C(q_H)^{1/q_H} m^{C_H} e^{(2\eta-r/q_H)m}.
$$

At inadmissible images we integrate just the indicator probabilities. W10 and W11 enter on the admissible set.

<a id="step42"></a>

### 42 · T9 · Normalization and transfer after selection

Uses entries [19](#step19), [26](#step26), [31](#step31), [32](#step32), [34](#step34), [36](#step36), [39](#step39), [40](#step40), [41](#step41)  ·  [Back to the list](#sec3)

The hypotheses of T9 are now all available. They are W3 in 19, W10 in 26 and the joint W11 input in 30–31 and 41, with W8 in 24 supplying the domain. For the search and translation estimates use 32–40. Neither the plane tests in 25 nor membership in the set of common bases is a numerical acceptance test.

◦ `app_transfer.tex:lem:T9 (16) / lines 906--1004`

**Theorem 16 (T9, transfer at fitted roots).** Under the inputs specified above, the evaluator that uses a
passing candidate and its band, chosen before its weight coins,
and returns zero on no acceptance, satisfies Criterion E for any
polynomially capped selection rule. Under the joint W11 input
it satisfies the joint estimate (N5).
The error bound itself is uniform over all measurable pre-coin
selections from the passing list.

*Proof.*  Fix a trial. At a common base call a third image exceptional if
the conditional failure probability of localization given that image
exceeds $e^{-c_5m}$. By T5 it has sphere probability at most
$e^{-c_5m}$. On common bases and nonexceptional images restrict
the records to the admissible ones. Denote this record set by
$\mathcal G$. In particular membership in $\mathcal G$ is decided
before revealing $V$. The following is a bound for each record
of $\mathcal G$, with its entire completion still free.
Take $\kappa$ strictly smaller than the reciprocal of the localization
inverse bound. The event
$\Omega_{\rm loc}\cap\{\mathsf J\ge M_0-\log m\}$ excludes
conditional probability at most
$\delta_m=e^{-c_5m}+2 e^{-c_\kappa\log^2 m}$.
By Hölder and W10 the excluded pinned mean costs at most
$m^{C_{10}/(1+h)}\delta_m^{h/(1+h)}W_* \le\frac12 m^{-C_3}W_*$ eventually. On the retained set the
determinant is exactly the exponential of the clipped log,
at least $e^{M_0}/m$. Hence W3 implies

$$
\mathbb{E}_V \mathbf{1}_{\Omega_{\rm loc}}|\det J|{P_{\mathrm{pin}}}
\ge \tfrac12 m^{-C_3-1} e^{M_0} W_* .
$$

We take this lower bound *before* applying the numerical acceptance event and the inner pilot test in $V$. Conditioning on selection could change the pinned expectation.

Integrate by (M1). By T7 the integral of the left side
over $\mathcal G$ is at most that of $P_U(n_b,S)$ over localized
roots plus $o(1)$. The latter is at most two by $P_U(n_b,S)\le P_U(S)$
and the unshifted T6 count, even when different roots pin different
totals and some pinned totals lie outside the band. We have proved
the key polynomial bound per trial

$$
\int_{\mathcal G} e^{M_0} W_*\,\mathrm{d} b\,\mathrm{d}\Lambda_v
\le 6 m^{C_3+1}
$$

eventually. The exponent is independent of $D_1$. The polynomial scale comes from comparing the lower bound with the determinant present to the upper bound from T7. Fixed errors on the normalized log scale in T2 or T3 would cost an exponential factor.

It remains to bound the error after selection, uniformly over readings. Let $\mathcal E$ be the true-data failure
event of T8 enlarged to include every mask at which any reading
has no pass or permits a nonlocalized pass. Its true mass is
smaller than every inverse power by T8. For fixed $U,S$, on the
zero-output or nonlocalized branch, the true-weight part of the
error is $\le P_U(S)\mathbf{1}_{\mathcal E}$. The returned part on the
nonlocalized branch is at most the cap. On the localized branch
bound by the absolute window error and the conditional estimator
error of the represented exact root. Thus a bound uniform in the
reading is obtained by adding $P_U(S)\mathbf{1}_{\mathcal E}$ to the sum,
over all trials, their bands and eligible exact roots at this
$U,S$, of

$$
\mathbf{1}_{\Omega_{\rm loc}^c}\,m^{C_{\rm cap}}W_*+
\mathbf{1}_{\Omega_{\rm loc}}\big(\|p_{\rm w}-P_U(\,\cdot\,,S)\|_1+e(V)\big)
$$

in the joint case, with the scalar absolute error in the scalar
case. Randomizing the choice before drawing fresh estimator coins
also satisfies the same bound by averaging. This pointwise domination also permits taking a
separate supremum at each mask. Integrate the nonnegative sums
over $U$ and sum masks.

**1.** The nonlocalized cap charge uses the event of an inner
pilot pass and failure of localization. It has conditional
probability at most $\exp(-\min(c_1,2c_5)m)$ at every base.
The joint event bound after T4 applies to eligible records.

**2.** The localized window charge is bounded by T7, summed over
all trials and bands. There is no multiplication by the number
of masks, and the power $j$ can be chosen as large as necessary
after the windows are fixed.

**3.** On rare bases, estimator error is charged only where the
inner test passed. On common bases with exceptional third image,
charge the entire exceptional image. Each case uses the joint
event bound with $r\ge r_{\min}=\min(c_1,c_5)$. The preceding
cap charge also has this rate.

**4.** On $\mathcal G$ use the unconditional T4 bound for $e(V)$
at each record and the polynomial integral just proved. The
charge is at most $6 m^{C_3+3-D_1}$ per trial and band.

Choose $2\eta<r_{\min}/q_H$ and
$2\eta+\varepsilon<c_6/2$ after fixing all these rates.
For example take $\eta<\min(r_{\min}/(4q_H),c_6/16)$,
$\varepsilon<c_6/8$. There are at most $27m^2$ trial-band
pairs. For arbitrary $B>0$ use

$$
D_1=\lceil B+C_3+12\rceil,\qquad j=4\lceil B+8\rceil .
$$

The last charge is $\le162\,m^{-B-6}$, the polynomial part of the
window charge is $O(m^{-B-6})$, and every other term is smaller
than every fixed inverse power. The required sum is at most $m^{-B}$
eventually. The same exponents apply to the scalar estimate.
This completes the proof of T9. □

<a id="sec13"></a>

## 13. Uniformity and the local sampling interface

<a id="step43"></a>

### 43 · Corollary 10 · Fit along converging parameters

Uses entries [02](#step02), [03](#step03), [04](#step04), [06](#step06), [09](#step09), [10](#step10), [11](#step11), [12](#step12), [14](#step14), [17](#step17), [39](#step39)  ·  [Back to the list](#sec3)

◦ `app_weight.tex:int:fitseq (10) / lines 344--371`

**Corollary 10 (Fitting along convergent parameters).** At a strict informative center fix the desired outer errors with
strict slack. One may choose the fractions, finite pilot depths, tests,
grid interval, inverse bounds, radii and internal precision rule at that
center, before taking any sequence $k/m\to\alpha$, $\nu_m\to\nu$.
With these choices the F1–F14 conclusions used for fitting hold
eventually along every such sequence. In F12 and F14 the conditional
failure is at most $C e^{-c\sqrt m}$ outside a Haar set of mass at
most $C e^{-cm}$, with common positive constants. The center choices
also work in one neighborhood for all sufficiently large sizes.

*Proof.*  To check this, fix the choices with extra slack at
that point. Along any sequence of actual parameters converging to it,
the F2 and F3 estimates apply with those limiting data, the F7 tests
have the same fixed bounds, and the remaining inequalities on scalar
parameters are continuous with strict margins. The sequential limits
in Appendix H used to select a finite pilot are taken only at the center. The
finite iterates for the varying data use the actual parameters or
coefficients tending to the same ones. The preceding proof gives the
same high fixed initial probability eventually on each such sequence.
The concentration exponents after enlargement can use the same radii
and compact physical bounds. If an onset and neighborhood with these
choices failed, select a violating size $\ge j$ and parameter within
$1/j$ for each $j$ to contradict this sequential assertion. Exact field
and alignment equations always use the actual parameters when applying
these conclusions at finite sizes. This argument supplies only the
fitting part of local uniformity. The later bounds on weights and the
coupling to finite external readings are separate. □

<a id="step44"></a>

### 44 · Corollary 11 · Packets along converging parameters

Uses entries [15](#step15), [16](#step16), [18](#step18), [19](#step19), [23](#step23), [43](#step43)  ·  [Back to the list](#sec3)

◦ `app_weight.tex:int:packseq (11) / lines 502--522`

**Corollary 11 (Packet estimates along convergent parameters).** Fix an informative center, fixed outer margins and the windows of W2.
After choosing sufficiently small fixed errors at the center, W1–W5
and W7 hold eventually with the same bounds on every sequence
$(k/m,\nu_m)\to(\alpha,\nu)$, uniformly over aligned records and the
nine band choices. The empirical quantities and the functions in
(I5) and (I11) use the actual parameters.

*Proof.*  The response sign is strict by (I7). All Gram
pivots, nonzero singular gaps and interior scalar bounds used in W1,
W2, W4 and W5 have fixed slack at the target. Failure at arbitrarily
small tolerances and arbitrarily large sizes approaching the target
would give a sequence with vanishing tolerances. On that sequence
the joint empirical law and second moments in Sec. I.1
give convergence of the quadratic-growth tests by truncation. The
W2 Taylor coefficients and the plane moment margins thus satisfy
the same strict inequalities. The only size-sensitive linear term
uses the actual $C/m$ alignment. The W3 argument in
Sec. M.8 uses exactly this tightening sequence and the
two count errors of at most one. Its lower constant and onset can
therefore be chosen in the same order. □

<a id="step45"></a>

### 45 · Corollary 12 · Spin along converging parameters

Uses entries [08](#step08), [16](#step16), [24](#step24), [25](#step25), [26](#step26), [44](#step44)  ·  [Back to the list](#sec3)

◦ `app_spin.tex:int:spinseq (12) / lines 148--162`

**Corollary 12 (Spin estimates along convergent parameters).** Fix a strict informative center. The trials, plane tests, exponents
and record tolerances in (J4) and W10 can be chosen
there before any sequence of physical parameters approaching it.
They work eventually on every such sequence.

*Proof.*  W8 supplies membership at the center. The small-spin comparison
uses the strict W7 margin, and the finite subcover above uses only
open inequalities. The W6 trace tests have fixed accuracy and their
plane ranks divided by $m$ converge to the same interior values as
the record tolerances shrink. Apply Corollary 11
with these margins. The W10 moment calculation uses a fixed small
$h$, the enlarged band $|n-k\nu_m|\le\sqrt m\log m+2$ and the
separate pinned count. Nonnegativity bounds each allowed band's
weight by that on the enlargement. □

<a id="step46"></a>

### 46 · Corollary 13 · Cutoffs along converging parameters

Uses entries [27](#step27), [28](#step28), [29](#step29), [44](#step44), [45](#step45)  ·  [Back to the list](#sec3)

◦ `app_rect.tex:int:rectseq (13) / lines 319--332`

**Corollary 13 (Rectangular truncation along convergent parameters).** At the center of Corollary 12, fix the desired
exponents and central width. The two W9 cutoff constants, in order,
can be fixed there for every approaching sequence, including
$\log(m+1)\le H=o(m)$.

*Proof.*  The finite algebra uses actual dimensions. The flat and compact-site
bounds use only positive lower bounds on the dimension fractions,
click fraction in a compact annulus and spectral margins.
Corollaries 11 and 12 supply these
uniformly. In the estimates with $H$ the deviations divided by $m$
in squared norm are $O(H/m)$, and the remaining losses are bounded
by the same multiples of $H$. Thus the choice for the count difference
precedes that for the degree with the same strict inequalities. □

<a id="step47"></a>

### 47 · Corollary 15 · Evaluation along converging parameters

Uses entries [30](#step30), [31](#step31), [44](#step44), [45](#step45), [46](#step46)  ·  [Back to the list](#sec3)

◦ `app_cost.tex:int:evalseq (15) / lines 540--553`

**Corollary 15 (Evaluation along convergent parameters).** For fixed requested exponents choose the margins, estimator,
precision and loop bounds of W11 at a strict informative
center. One choice works eventually on every sequence
$(k/m,\nu_m)\to(\alpha,\nu)$ for all passing records and allowed
endpoint pairs, including Corollary 14.
The adaptive error and cap estimates hold for $\log(m+1)\le H=o(m)$.

*Proof.*  Use Corollaries 11, 12
and 13. The ordered sums use actual dimensions,
the central Gaussian loss about $mx,m\mu$ and the actual $W_*$.
The finite budgets depend only on these common bounds, the compact scalar ranges, the two cutoff constants chosen in order and the requested exponent. The tapers and the absolute forward error estimates remain valid even at a threshold of a rounded coordinate. The same guards therefore work throughout. For growing
$H$ the operation counts retain their displayed dependence on $H$,
and the exponential omissions remain negligible since $H=o(m)$. □

<a id="step48"></a>

### 48 · Corollary 17 · Transfer along converging parameters

Uses entries [42](#step42), [43](#step43), [44](#step44), [45](#step45), [46](#step46), [47](#step47)  ·  [Back to the list](#sec3)

◦ `app_transfer.tex:int:transferseq (17) / lines 1019--1098`

**Corollary 17 (Transfer along convergent parameters).** Fix a strict informative center and a target power $B$.
Choose the margins, windows, finite coarse and fine pilots (including
prefixes and depths), rational trial interval, tests, caps and precision
polynomials at that center in the order of
Table S5. One such program works on
*every* sequence $m\to\infty$, $(k/m,\nu_m)\to(\alpha,\nu)$.
More precisely, with the chosen margins, T1–T6 hold eventually with
common constants. For every fixed word order $j$, fixed $K$ as in T7
and $I=123,3$, the shifted array satisfies

$$
\sup_{v\in\mathcal G_m}\
\sup_{\max(|\theta|,|\theta'|)\le m^{-3/4}}
\int_{\Omega_{\rm loc}}\sum_{n\le Km}
\|\Pi_S(N_I/m-\omega_I(U))^j\Psi_n(U_\vartheta)\|^2
\,\mathrm{d}\mathcal R_v(U,S,w)\le C'_{j,K}m^{-j/2}.
$$

The center and measure are unshifted. The resulting window-removal
error in amplitude-array norm through $Km$ is $O_{j,K}(m^{-j/4})$.
T7 holds for every allowed endpoint pair, including the separate pinned
comparison. For every fixed $D>0$, the true mass of the event

$$
\{\exists\ \text{admissible internal reading with no pass, or a pass
representing a nonlocalized root}\}
$$

is $O_D(m^{-D})$. This is the all-readings conclusion of T8 with
the pilots fixed first. T9 gives the joint bound $m^{-B}$ for the
same program. Eventual sizes may initially depend on the sequence.

*Proof.*  Corollary 10 freezes the finite pilots after
their auxiliary limits at the center. F3 centers covariances at
$d_m=(1+(k/m)\nu_m)^{-1}$, and F4 keeps strict separation at these
prefixes. F7–F11 give the same fixed-error inverse, log and
compression bounds with strict room in the Gram pivots.
Corollaries 11, 12,
13 and 15 give the packet and
last-rotation inputs, including W11 before selection. Compute the
field, empirical $x,\mu$, alignment, exponential weights and count
centers with the actual ratio and internal mean. Pilot approximations
and contour directions used only to strict fixed slack may be chosen
at the limit.

For T1–T3 the normalized errors are fixed before taking limits.
The densities, traces and determinant bounds depend on continuous
scalar data and fixed positive lower bounds for the pivots, radii and
clipping threshold. The T5 concentration rates follow from the same
strict gaps between tests and fixed dimensions removed from the
completion. T6 uses the same uniqueness and packing radii. In T7a,
at any fixed order the nested supports, smooth cutoff derivatives,
restricted divergence bounds and coefficient bounds use only these
margins and the sector cap $Km$. The finite word induction therefore
has the same constants. In the translated estimate the center shift
is controlled by the actual phase displacement, and the density
and multiplicity bounds hold for each phase pair. This proves the
displayed estimate by (M9), without a rate for
$|k/m-\alpha|+|\nu_m-\nu|$. The Fourier envelopes and the far-frequency
cost are unchanged. The generating-function tail uses
$\sqrt m\log m-2$ about $k\nu_m$ with a common $s_0>0$.
The squared-norm comparison then gives T7 in summed absolute
coordinates.

For T8, Lemma K-A needs only the eventual F2 mean
upper bound at fixed slack. The common squeezing bound controls the
F12 enlargement. The image, phase and response tests, including
$Q_0 B_*$, are charged together by (M10) over the
whole finite grid. The strict F14 derivative and endpoint signs survive
on the constructed branch. Interpolation at mesh $m^{-2}$ beats the
actual $C_{\rm al}/m$ mismatch tolerance. The numerical guards compare
every admissible reading to the same exact tests. Thus no union over
readings or choice of pilot after seeing the sequence enters the
probability bound. T4 and T9 use the same powers as in
Table S6. For an adaptive budget $\log(m+1)\le H\le C'\log(m+1)$ with $C'$ fixed, the W11 error can instead be
$e^{-D_1H}W_*$, using $D_1+3$ before rescaling. Its cap is a fixed
power of $m$ on this range, so T4 multiplies the good-record charge
by at most $m^2$ as before. The complementary determinant tail and
all other exceptional charges still beat every fixed inverse power.
This is the sequence estimate used in Sec. [N.4](#step50). □

◦ `sm_transfer.tex:sm:K2752 (S13.8), tab:transfer-order (S5), tab:Kpowers (S6) / lines 1488--1620`

#### S13.8  Order of choices and powers for transfer

There are two orders to keep distinct. Table S5
gives the order in which one fixes the constants. For example,
the displacement budget and the trial interval determine the
accuracy required of the fine pilot. Table S6
follows the estimates as they enter the proof. T3 permits
exponential losses, which can be absorbed on exceptional records.
On the remaining records T9 needs a polynomial bound. The
pinned estimate in entry 19 supplies it by comparison with
a physical probability.

In both tables E denotes effective dependence on the preceding
inputs and X an existential choice. Sec. S15.3
relates these choices to the numerical precision and sample counts.

**Table S5.** Order of choices for transfer. The three sets of thresholds have strict gaps. The shifted tests use (M10).

| Stage | Status | Choices and dependencies |
| --- | --- | --- |
| 1. Parameters | X and E | Fix $\alpha,\nu$ interior, $a_{\rm acc},c_{\rm acc}$ and requested power. Use actual finite scalar roots on transverse brackets. Set F9 multipliers and compression accuracy for a finite number of perturbations, then the fraction, relaxed inverse bounds and $\mathfrak b$. Fix the clip $\kappa$ below both the F7 and inverse cutoffs. |
| 2. Windows | X | Take $\epsilon_3$ then $\epsilon_L$ by W2. Fix alignment constant, $C_3$, $h,C_{10}$ and the small record neighborhood for W3 and W10. Fix center, Gram and pivot margins. These choices precede $D_1$. |
| 3. Coarse pilot | X and E | Fix the coarse prefix and finite depth for F13 at a fixed fraction of $\mathfrak b$, then spectral, distance, normalization and mass thresholds, then the coarse subset fraction. Fix $D_1,j$ by T9, W11 accuracy and cap, and an outer admissibility tolerance. |
| 4. Rates | X | Choose the F14 derivative error and all F9 complementary accuracies before their rates. Choose joint image tests, including the strict target for the numerical image hats, then $r_b,r_a,c_1,c_5$ and $c_6$. A fixed determinant rate $L$ suffices. Shrink the base tolerance last for T2, T3 and the likelihood comparison with $2\eta<r_{\min}/q_H$ and $2\eta+\varepsilon<c_6/2$. |
| 5. Fine pilot | X | Fix the separate base hats, displacement budget, then rational trial interval, then the stricter anchor errors. Choose the fine prefix and depth, then the extra mass tests and smaller subset fractions for both pilots and the circuit and Hamming radii. The amplified event uses only unshifted tests. At the final circuit apply Lemma K-A and (M10) to the whole grid before selection. |
| 6. Search | E given margins | Use mesh at most $m^{-2}$ with at most $3m^2$ values. Check only the unshifted tests of T8. Use the thresholds $\mathfrak b/(120,60,30)$ for distance (componentwise division) and $(1/4,1/2,1) C_{\rm al}/m$ for alignment. Inverse and residual certify an exact zero. |
| 7. Evaluation | E given caps | Fix W11 arithmetic precision first, then $p_m$, $N_F$ and $b_s$ of T8. Use residual target $2^{-3p_m}$, test $2^{-2p_m}$, arithmetic error $\le2^{-4p_m}$. Choose one passing trial and one band before drawing coins for W11. Apply the downward cap. Return zero if none passes. Use a fresh evaluation for the final conditional number draw. |

**Table S6.** Powers for $m\to\infty$ after the choices of Table S5. Constants can depend on the physical point and the margins fixed at that stage. $B$ enters through the displayed accuracy choices and their descendants. Lower rates $c'$ are positive at fixed accuracy and may approach zero as the accuracy increases.

| Result | Domain and constants | Cost or error |
| --- | --- | --- |
| T1 | Regular, base only. E | Exact coarea. Scalar inverse Jacobian $O(m^{-2})$, density prefactors $O(m),O(m^{1/2}),O(m^{1/2})$. |
| T2 | Every $b$, F7. X for mean, E for tails given clip | Matched deletion $O_\kappa(1)$ in the sum, $\lvert M_0\rvert\le\eta m$, tail $2e^{-c_\kappa y^2}$, exponential moment $C(r')$. |
| T3 | Base, F8. X thresholds | Reference integral $\le e^{\eta m}$, normalized log comparison within fixed $\delta_0$. T9 gives the polynomial bound. |
| Divergence | Whole completion, F7, F9. X | Corrections $O(m^{-1})$, finite-word truncation $O(b_0^{-j})$, fixed-word trace deviations $O(e^{-c'm^2})$, total failure at fixed accuracy $\le e^{-c'm}$. |
| T5 | Common base, fixed pilot. X rates | Rare pass $<e^{-c_1 m}$. Common failure $\le e^{-2c_5m}$, exceptional image $\le e^{-c_5m}$. Phase derivative net $O(m^2)e^{-c'(C')^2m}$, threshold $C'\sqrt m$. |
| T6 | All localized preimages. E | At zero $\le2$, at each translation $\le 2(1+2/\epsilon_N)^{13}$. The bound is uniform in frequency and size. |
| T7a | Fixed length $d_w$, $K$, enlarged supports. E | Order $r\ge1$ column and scalar derivatives $O_r(m^{(r-1)/2})$ and $O_r(m^{r/2})$. A hit costs $m^{-1/2}$, $l$ designations give norm $O_{d_w}(m^{-l/4})$. Power $j$ squared norm $O_j(m^{-j/2})$, center transport $O(m^{-3/4})$. |
| T7 | Fixed windows, localized, C1. E | Amplitude and integrated probability error $O_j(m^{-j/4}+e^{-c_jm^{1/6}/4})$ through $Km$. True omitted mass $O(e^{-c'\log^2 m})$. One pinned total costs no extra power. |
| T8 | True law, S1, F2, F4–F6, F9–F14. X | Initial $1-o(1)$ and fixed high probabilities enter only before amplification. Neighborhood cost $O(e^{-c'\sqrt m})$, Lemma K-A $O(e^{-c'\sqrt m/\log(m+1)})$, (M10) $O(m^2e^{(\varepsilon+2\eta-c_6/2)m})$. Slope interpolation $O(m^{-3/2})$, mismatch $O(m^{-2})$ at one trial. Zero error in Euclidean distance $O(2^{-2p_m})$. |
| W3, T4 | Admissible, W2, W10, W11. X inputs, E powers | Pinned test $\gtrsim m^{-3/2}$, squared prefactor $\asymp mW_*$, use $m^{-3}W_*$. Conditional error $\le m^{2-D_1}e^{M_0}W_*$, tail in the same reference units $O(m^{C_H}e^{-c_\kappa\log^2 m/q_H})$. |
| T9 | All trials, readings, masks, totals. E given inputs | Good integral $\le6m^{C_3+1}$ per trial. Exceptional terms $O(m^{C_H+2}e^{(2\eta-r_{\min}/q_H)m})$. At most $27m^2$ trial-band pairs. Joint W11 uses $d_{\rm W}=D_1+3,C_2+2$, extra grid loss $\le m^2 2^{-m^2}$ per record. Final polynomial charges $O(m^{C_3+5-D_1}+m^{2-j/4})$. |

<a id="step49"></a>

### 49 · O, local uniformity · Neighborhoods and compact ranges

Uses entries [43](#step43), [44](#step44), [45](#step45), [46](#step46), [47](#step47), [48](#step48)  ·  [Back to the list](#sec3)

◦ `app_access.tex:sec:localuniform (O.1) / lines 9--78`

#### O.1  Local uniformity on the informative side

We deduce a common neighborhood and size threshold from
Corollaries 10, 11, 12,
13, 15 and 17.
Fix a strict informative center $(\alpha_0,\nu_0)$ and a fixed target
power in (N5), with one spare power.
All algorithmic choices in T8–T9 and W11 use fixed rational slack or
integer powers. Fix them at this center, with spare strict margins as
in Tables S5 and S6. Use actual $\alpha_j=k/j$, $\nu$ in the coefficients
of the finite model, including the variance scale $d_j=(1+\alpha_j\nu)^{-1}$,
$\lambda$, the scalar root and response equations, the empirical tilt,
the matched frame, alignment, exponential action and total band. The
pilot and contour approximations that require only a fixed strict
accuracy can be chosen uniformly by continuity.

The following estimates hold with these choices along any sequence
$j\to\infty$, $(k/j,\nu)\to(\alpha_0,\nu_0)$.

**1.** F2 supplies the same limiting normalized likelihood surface and
interior derivatives at unique optimizers. Its concentration bounds use
only a positive lower reference mass and a compact upper bound on
squeezing and inverse covariance. Its initial log sum uses the actual
C1 probabilities, so changing the ratios by $o(1)$ changes the limiting
Stirling expression continuously. The limit equation and uniqueness
argument use only these limits. F1 gives transverse scalar crossings at
the selected prefixes with $f\beta>1$, a strict condition. T8 and the pilot use F2 only for limiting comparisons and for estimates at fixed errors.

**2.** F3 is used for bounded converging lists of filter values and fixed
polynomial depths. The needed centered covariance entries are centered
exactly by $d_j$, and their fixed moments are $O_l(j^{-l/2})$ uniformly
by the compact covariance bounds in F3. Its fixed-degree interpolation
therefore has the same vanishing remainder. W6 uses strict trace and
edge tests on a fixed finite mesh and F4 fixed separated spectral intervals.
The entropy comparisons in F4 are normalized by $j$ with strict rate
slack and count ratios in fixed neighborhoods. These hypotheses persist
on the sequence. Thus F5, F6 and F13 give the same comparisons for
each chosen finite pilot. The auxiliary limits in these lemmas select
a fixed prefix and fixed depth at the center, independent of $j$.

**3.** F7 is used with its fixed-error uniform inverse and compression
estimates on bounded lists satisfying moment, centering and small-rank
tolerances. F8–F11 give the limiting Gram systems, robustness, and
fixed high probability of finding the local basin. The conditional
length fractions stay positive and the limiting normalized logs are
continuous at the center. The comparisons to beat a positive
exponential rate in F10 and T1–T3 need only fixed errors in the
normalized logs. The F12 neighborhood argument uses a common squeezing bound.
Lemma K-A uses the eventual F2 mean upper bound at
fixed slack. Equation (M10) charges image, phase
and derivative failures simultaneously over each finite grid.
The reduced F14 sign has strict slack. The constructed local branch
has strict endpoint signs and interpolation supplies the $O(1/j)$
alignment test. The shifted estimate (M9) at the
original center gives the full T7 array control along these
sequences. T8 is simultaneous over readings, with the pilot fixed
before the sequence, by Corollary 17.

**4.** W2–W3 use the empirical $x,\mu$ and actual alignment. The pinned
total need not lie in the band. C1 bounds the tail around the actual
$k\nu$, and the entropy and Gram bounds of W5 use actual dimensions.
W7 and W8 give strict slack at the limit for small ratios and finitely
many strict trials on the remaining compact spin interval. Appendix J uses the
actual empirical tilt. The bounds in Appendices K and L use precisely these
margins. All growing exponents from T4 and T9 are paid as in
Appendix [N.4](#step50). A center multiplied by $\sqrt j$ always uses the actual density.

Thus the fixed program attains the required accuracy eventually
on every sequence approaching the center. This gives a common
radius and size threshold $j_0$. Otherwise we could choose, for
each $l$, a violation at distance $<1/l$ and size $j\ge l$,
contradicting the sequential conclusion. The same argument permits any schedule
$\log j\le H_j\le C'\log(j+1)$ with fixed $C'$ in the mixed cost
argument, using its stated two error terms. The switch may depend on $C'$.

◦ `app_access.tex:sec:localuniform, lines 80--94`

**Cover and readings.** Restrict terminal parameters to half of each valid ball. If a layer has size $j$ its count $\lceil jk/m\rceil$ gives a ratio within $1/j$ of $k/m$. Thus all sufficiently large layers are in the original ball. On a fixed compact subset choose a finite family of rational open rectangles with closures inside the smaller balls, with still smaller rectangles covering the compact set. At large sizes the reading error is less than the common buffer. The first containing larger rectangle selected by rational comparisons is then valid. Take the maximum of the finitely many precision and cost bounds and onsets. Extra fractional digits can be rounded to a component program's prescription with a guard bit, using a further guard bit for the input error. The external mean choice in the paper is independent of the circuit. For a supremum over internal readings, dominate the nonnegative error by the sum over all applicable programs. With $L$ programs the spare power gives $L m^{-B-1}\le m^{-B}$ eventually. The finite switch can also absorb this last requirement.

<a id="step50"></a>

### 50 · S3 · From absolute weight error to a redraw

Uses entries [13](#step13), [42](#step42), [49](#step49)  ·  [Back to the list](#sec3)

◦ `app_excursion.tex:lem:S3, eq:w4fiber (N3) / lines 52--93`

#### Perturbing the local kernel

We compare two redraw laws on each neighborhood before
averaging over the intermediate mask. This order avoids
dividing the final bound by a small probability.

**Lemma S3 (average kernel error).** For any nonnegative weights $w$ on masks use the same update $K_w$,
with any fallback on a zero fiber. Write $\delta_w=\sum_s|w(s)-\pi(s)|$.
Then

$$
\sum_s\pi(s)\|K_w(s,\cdot)-K_\pi(s,\cdot)\|_{\mathrm{TV}}\le\delta_w .
$$

For $0\le\mu\le b'\pi$ a subprobability and $l\ge1$,

$$
\|\mu K_\pi^l-\mu(1)\pi\|_1
\le b'(1-1/(2G_rm))^l,\qquad
\|\mu K_w^l-\mu K_\pi^l\|_{\mathrm{TV}}\le l b'\delta_w .
$$

The same bounds hold with $G'_r$ from (S75).

*Proof.*  For vectors $p,w\ge0$ with sums $s,t$ and arbitrary probability
fallback on division by zero,

$$
s\|p/s-w/t\|_{\mathrm{TV}}\le \sum_i|p_i-w_i|.\tag{N3}
$$

If both sums are positive use
$\|p-sw/t\|_1\le\|p-w\|_1+|s-t|$. If $t=0$ use TV at most one,
and if $s=0$ the left side vanishes. Apply this to the joint masses
$\pi(s)H(s,t)$ and $w(s)H(s,t)$ at fixed $t$ for the auxiliary kernel
$H$. Normalizing in $s$ gives the stated second draws since $2mH$
is $m$ at the center and one at each neighbor. Sum in $t$ and use
convexity under the first draw to get the first claim.
For the second, the density $\mu/\pi$ on the support has
$L^2(\pi)$ norm at most $b'$. Removing its mean is an orthogonal
projection. Apply S1 and reversibility to contract the resulting norm
and bound $L^1(\pi)$ by $L^2(\pi)$. For the last estimate telescope
from the left, with exact steps first. Every exact prefix remains
dominated by $b'\pi$ by stationarity, and every suffix is TV-contracting.
The same one-step bound in expectation holds for a fresh independent
random table by conditioning on it, including a table generated as needed.
□

◦ `app_excursion.tex:lem:P3 (line 139), lem:S3, eq:w4fiber (N3), sec:joint (N.4, lines 183--243)`

**Probability statement and sampling weights.** For each fixed circuit $U$ and common reading $\mathfrak r$, take $\pi$ in S3 to be the true mask law and generate the table with fresh evaluator coins. Put $e_{Sn}=\widehat P_U(n,S)-P_U(n,S)$ for each mask and even total. Summing over totals within each mask and applying the triangle inequality gives

$$
\mathbb{E}_{\rm coins}\delta_{\widehat P}
=\sum_S\mathbb{E}_{\rm coins}\left|\sum_n e_{Sn}\right|
\le \sum_S\sum_n\mathbb{E}_{\rm coins}|e_{Sn}|.
$$

Take the supremum over common readings and then the Haar mean. Thus (N5) gives (N4), which bounds the mean one-step error from stationarity by S3. For a positive coordinate with true mass $p'$, the joint probability contribution of a relative error above $t'$ is at most $p'\mathbb{E}|\widehat p'-p'|/(p't')$ by Markov. Sum over positive coordinates and use (N5), or (N4) for a mask. Zero coordinates contribute to absolute error even though they have no probability under the draw. Applying Markov instead to the nonnegative sum after the supremum proves the stated circuit tail. For the floor, each of the $2^j$ entries increases by at most $2^{-j^2}$. This proves the table bound even with lazy generation by coupling to the full table. For the final number draw use fresh coins and (N3) with $p_n=P_U(n,S)$ and the unfloored returned vector. If the latter sums to zero take the least even number at least $|S|$ as in N.4. Multiply the conditional TV by $P_U(S)$ before summation. The extra error, measured with a true mask, is bounded in Haar mean by $m^{-B}$ plus $O(m^2 2^{-m^2})$ for the finite categorical draw. The latter term follows by rounding a cumulative distribution at the mesh and summing over at most $m^2$ boundaries. An earlier error in the mask law simply adds by contraction of TV under the common conditional kernel. This completes the local theorem. □

<a id="sec14"></a>

## 14. What is checked by computer and how to rerun it

◦ `guide.tex:sec:verifyguide`  
◦ `sm_status.tex:tab:status, int:replays`  
◦ `sm_info.tex:sm:E460`  
◦ `app_spin.tex:lem:W8`  
◦ `sm_spin.tex:app:cert, sec:arith, w3:tails, sec:w8-map, w3:outcome, int:ceilings`

From `materials/weight-theorem/` run

```
python3 verify.py
python3 verify.py --mpfr --lean
```

The first command checks the article, symbolic calculations and stored certificates. The second repeats these checks, recomputes the MPFR bounds and runs Lean. Either flag works alone. Use Python 3.10 or later with SymPy and assertions enabled. The interval replay needs a C++17 compiler with OpenMP and the MPFR and GMP headers and libraries. Lean needs matching prebuilt Mathlib, with `LEAN_PATH` or `MATHLIB_PACKAGES` set if needed. The check here used MPFR 4.2.2 and Lean 4.35.0.

The verifier locates `../repaired-theorem/` relative to its own file. Use `--materials DIR` to supply that directory or its parent. The paths below use these abbreviations.

```
H=../repaired-theorem/2027-01-01-hardening
V=$H/integration/verification
S=$H/w3/study/code
```

The verifier checks the order and prerequisite links of the 52 entries and the agreement of 124 display tags between editions. To compare with the manuscript, add `--paper DIR` pointing to its TeX sources. The default is the `paper/` directory under `repaired-theorem/`. If it contains only PDFs or is absent, the verifier reports that it skips the source comparison. With the sources, expect 121 numbered displays matching after normalization of labels and spacing, the F1 matrix and Tables S4–S6. The state (1) and conclusions (N4) and (N5) are restated. The verifier compares the short checks with their logs line by line apart from the elapsed time of the w1 calculation. Missing required inputs stop verification.

**F1, entry 03.** Entry 03 reproduces the matrix and five coefficients from `sm_info.tex:sm:E460`, lines 365–406. In a temporary tree the verifier copies `V/check_signs.py` unchanged and stages `weight_theorem.tex` as `paper/app_info.tex` for its historical lookup. The script reconstructs the polynomial exactly. Its sole negative monomial $-XY^5$ is dominated by $3Y^4+X^2Y^6$. It verifies the implicit derivative and the degree-four polynomial for increasing $wR(w)$, whose five coefficients are positive in the stated range. Expect *F1 matrix, dominance terms, implicit derivative and all five slope coefficients agree* in `V/signs.txt`. Its other output of 637 coefficients and degree 47 is for C5, outside the global W8 route.

**Field fit and divergence.** For the field-fit row (F4–F14, W1–W6) of `guide.tex:sec:verifyguide`, use `H/w5/study/code/identities.py` with `H/w5/study/code/identities.txt` and `H/w1/study/code/identities.py` with `H/w1/study/code/logs/identities.txt`. The w5 script covers the W6 slope, F8 centering, F9 block determinants, W7 and reduced F14 identities. The w1 script verifies the squared scalar Jacobian of (M1), seven contractions and pivot in (M4), click forcing and gradient, and finite skew-basis tests. Expect *F14 reduced response OK* and the covariance check in dimensions 1 through 5.

**W8, entry 24.** For `V/check_w8.py` and `V/replay_mpfr.py`, see Appendix J (`app_spin.tex:lem:W8`) and Section S10 (`sm_spin.tex:app:cert` through `w3:outcome`). The Arb certificates are
`V/w8/group0.tsv.gz`, `V/w8/group1.tsv.gz`, `V/w8/group2.tsv.gz`, `V/w8/group3.tsv.gz`.
The four MPFR certificates have the same filenames under `V/w8/mpfr/`. After the reductions (S41)–(S58), the selected scaled upper bounds must be strictly below $-2^{-17}$ in groups 0 and 1, and $-2^{-10}\underline H$ in group 2, with $\underline H$ the left ratio endpoint. In group 3 the two upper partials of the corner function in (S59) must be strictly below $-5/128$ and $-103/4096$ for $K$ and $v$. The charts, omitted notch, corner base value, analytic interval $0<a/q\le 2^{-60}$, endpoint perturbation and positive rescalings are proved in entry 24. Together these imply (J1). Binary64 is a comparison only.

`V/check_w8.py` checks the geometry by signed vertices, counts, stored strict margins, equality rejection and ceilings against Table S4. `V/check_cells.py` checks the compressed cells. Compare `V/w8.txt` and `V/cells.txt`. Expect groups of 9596, 6213, 17862 and 132, with 33935 strict MPFR improvements and *Independent compressed-cell check passed.* These checks use stored intervals.

`V/replay_mpfr.py` uses `S/replay.cpp` with `bounds.hpp`, `optics.hpp`, `dual.hpp`, `models.hpp` and `mpfr_intervals.hpp`, working on temporary copies. It checks the actual MPFR upper bounds on the prescribed boxes, including modes, panels and lower endpoints above $0.49$ and $0.99$ where the two replacements occur. See `V/mpfr.txt`. The replay counts each box once. The 33671 ordinary boxes and both partials on each of the 132 corner boxes give $33671+2\cdot132=33935$ bound comparisons. The driver reports

```
Verified 33803 leaves and 5686959 panels.
Totals for H, L and both 230 118 118
All stored MPFR ceilings, modes, panel counts and lower sign tests passed.
```

The exact checks `S/budgets.py`, `S/algebra.py` and `S/approach.py` compare with the same stems under `S/outputs/` ending in `.txt`. Expect 68 rational checks including tail allowances (S65), 138 identities or local assignments and 17 approach and critical coefficients. The last check also covers comparisons beyond the fixed-center argument.

**Lean.** `V/check_lean.sh` checks the files under `V/lean/` and ends with *Checked all seven files.* `W3.lean` covers the W8 tiling criterion and selected scalar comparisons. `Polar.lean`, `Slots.lean` and `Five.lean` check finite polar expansion, counts and the optional reduced marker index. `Tags.lean` and `Freeze.lean` check the ordered support and freezing inductions of entry 35. `W6.lean` includes finite cap, fiber and redraw comparisons. The helper also runs
`../repaired-theorem/2026-12-31-repair/repair/lean/Finite.lean`
for `Threshold.fiber`, `Threshold.factor` and `Threshold.endRow`, ending with *Finite.lean passed.* These are checks of specified finite statements. The optical reductions, limiting estimates and their uniformity arguments remain analytic.
