# How many coefficients fit in one exposure?

## Result and method

**Proved.** In weak incoherent light with a flat rectangular pupil, let $n_Q$ be the least number of photons for which the minimax expected sum of squared errors through order $m$ is at most $\tau^2$, and let $n_D$ be its camera counterpart. Use $0<\tau\le 1/10$ fixed. Uniformly for $0<\Delta\le 1/4$, as $m\to\infty$,
$$
\begin{aligned}
 k&=\lceil m/2\rceil,\qquad s_j(c)=\frac{(c/4)^j}{j!},\\
 n_Q&\asymp_\tau s_k(\Delta)^{-2}
       =\left[k!\left(\frac{4}{\Delta}\right)^k\right]^2,\\
 n_D&\asymp_\tau \frac{1}{r_m(\Delta)^2s_m(2\Delta)^2}
       =\frac{1}{r_m(\Delta)^2}\left[m!\left(\frac{2}{\Delta}\right)^m\right]^2 .
\end{aligned} \tag{1}
$$
Here $\asymp_\tau$ allows multiplicative constants depending only on $\tau$. The scalar $r_m^2$ is given below by a positive definite polynomial Gram matrix of size $m$. In particular it involves no unknown image and no optimization over experiments or estimators. The counts in (1) match within constant factors even if $\Delta$ tends to zero arbitrarily fast. Simpler explicit laws are
$$
 \log n_Q\sim m\log(m/\Delta),\qquad
 \log n_D\sim 2m\log(m/\Delta),\qquad
 \log(n_D/n_Q)\sim m\log(m/\Delta). \tag{2}
$$
All three equivalences are uniform. For a given exposure this means **twice as many recoverable coefficients asymptotically** whenever the recoverable order diverges. Section 9 gives the inverse laws up to a bounded number of coefficients. At a given order the camera-to-quantum cost ratio grows throughout the specified range. More precisely it is within constant factors of
$$
 r_m^{-2}\left[\frac{m!}{k!}\,2^{m-2k}\Delta^{k-m}\right]^2.
$$

**Short proof of the requested endpoint.** The [five-page brief](brief.pdf) includes a [printable receiver card](receiver_card.pdf). [LOG_LAW.md](LOG_LAW.md) independently proves (2) with a finite-difference optical receiver. It does not need the sharper count estimates or any numerical evidence. The proof below gives (1).

**Mechanism.** Balance the degree between two bounded response amplitudes. A calibrated superposition of pupil polynomials gives each amplitude, and photon counting after two-mode interference gives the product. This is a single nonadaptive measurement on each photon using only the first $k+1$ pupil modes and their complement. The corresponding obstruction for *any* joint receiver comes from purifying opposite Chebyshev perturbations of an arcsine density. The camera has to recover the entire degree from one intensity. Its dark fringes improve its sensitivity in a way that can be represented by adding two halves of a Fourier transform before taking a derivative. The initial finite-difference and trace-norm method gives (2). For (1), scaled Fourier inversion and purification retain the constants inside the powers.

**Minimum number of count categories (proved in [PORTS.md](PORTS.md)).** A second attaining implementation rotates the same $k+1$ pupil modes within each parity, then interferes neighboring rotated modes, all in one fixed network with just $m+1$ outcome labels per photon. For any fixed single-photon measurement with fewer labels repeated independently, the worst-case risk is at least 1 regardless of exposure.

**A fractional camera law (proved in [FRINGES.md](FRINGES.md)).** For $L=\log(1/\Delta)=O(m^{1/3})$, including every polynomially shrinking width,
$$
 n_D\asymp \frac{\Delta^{2/3}}{m^2}\left[m!(2/\Delta)^m\right]^2
$$
with constants depending only on $\tau$ and the bound on $L/m^{1/3}$. For $L=o(m^{1/3})$, (F12) gives the sharper $r_m^2\sim (\pi/2)e^{-8G/\pi}m^2[(1+1/\Delta)(1+2/\Delta)]^{1/3}$ with Catalan's constant $G$. More generally, $\log(r_m/m)\sim L/3$ when $L\to\infty$ and $L=o(m)$, but $\log(r_m/m)\sim L/2$ when $L/m\to\infty$. The dark-fringe correction changes because a reflected oscillation can be cancelled by lower degrees only on the faster side of the fold. This side has angular fraction $2/3$ in Chebyshev coordinates.

For $L$ comparable to $m$, [CROSSOVER.md](CROSSOVER.md) proves a variational formula for the term linear in $m$ in $\log r_m$. It comes from unequal weights on odd and even harmonics of the passband.

**Additional receiver comparison (proof in [SORTER.md](SORTER.md)).** A pupil sorter that counts Legendre modes and interferes adjacent modes pays an extra factor $\asymp_\tau 4^{\lfloor m/2\rfloor}$ over $n_Q$, even allowing optimal biased data processing. This comparison tests a growing-order effect hidden by the same power of $\Delta$ at fixed order. Mixing distinct pupil modes of the same parity is the key difference in the attaining receiver.

**Optical design rule (proved in [MIXING.md](MIXING.md)).** If each output can mix only a band of $s$ consecutive pupil modes, $s/m\to r\in[0,1/2]$, then the extra log photon cost per degree tends to $\log2-h(r)$, where $h(r)=-r\log r-(1-r)\log(1-r)$ by continuity. The same holds for arbitrary sets of $s$ modes when $\log(1/\Delta)=o(m)$. Any $s=o(m)$ restriction in either model retains the full exponential penalty uniformly in width. This concerns the net mode composition of an output, so it is compatible with building a dense interferometer from many two-port gates.

**Precision and bias (proved in [PRECISION.md](PRECISION.md)).** The ideal quantum threshold is $\asymp \tau^{-2}s_k(\Delta)^{-2}$ with absolute constants for all $m\ge1$ and $0<\tau\le1/10$. An optional countable measurement removes bias exactly. For the camera at fixed $m,\Delta$ and $\tau\downarrow0$, the factor multiplying $\tau^{-2}$ grows as $[\log(1/\tau)/\log\log(1/\tau)]^{2m-1}$ up to constants depending on $m,\Delta$. This separate limit is one reason to allow bias.

**Exact collective advantage in a sharper limit (proved in [COLLECTIVE.md](COLLECTIVE.md)).** For $m\to\infty$, $\tau\to0$, $m\tau\to\infty$, the normalized count $\tau^2s_k(\Delta)^2n_Q$ tends to $4/\pi^2$ at odd orders and $289/(16\pi^2)$ at even orders. Single-photon measurements with classical feedforward attain the odd constant but pay a strictly larger constant at even orders. A joint measurement of two commuting spin observables achieves the even constant. The two hard coefficients at even order use the population and coherence of the same pair of modes.

**Grouping incoming photons (proved in [BLOCKS.md](BLOCKS.md)).** Even at the fixed tolerance $\tau=0.1$, at even orders the asymptotic photon cost of measuring photons individually with arbitrary classical feedforward exceeds the joint cost by a factor at least $1271/1151>1.10$. At $n=\lceil1200/(2\pi s_k^2)\rceil$ the minimum maximum number of incoming photons per joint group is of order $s_{k-1}^{-2}$ if no quantum state passes between groups. This threshold concerns incoming groups. Most photons can be rejected immediately after mode selection.

**Fixed-tolerance quantum risk curve (proved in [TRANSITION.md](TRANSITION.md)).** Even for fixed $\tau$, $2\pi s_k(\Delta)^2 n_Q$ converges along each parity to a constant independent of the width sequence. We identify it by a limiting decision problem with one real coherent state, one independent Poisson observation and two unknowns on a rectangle. At odd order the Poisson observation can be dropped. This is a variational result with a joint receiver.

**Asymptotically exact camera cost and ratio (proved in [CAMERA_LIMIT.md](CAMERA_LIMIT.md)).** At fixed tolerance the camera also has a count formula with vanishing relative error. The only scalar statistical problem needed is the minimax squared error of a bounded normal mean. The nuisance optimization reduces to a single parameter measuring the contrast of the dark fringes. Together the two fixed-tolerance risk formulas give the relative-error equivalent (D3) for $n_D/n_Q$.

**Sensitivity to background (proved for a separate model in [BACKGROUND.md](BACKGROUND.md)).** Suppose an entering photon instead comes with probability $\epsilon$ from a known diffuse sky with density comparable to $1/(1+x^2)$ on the full line. For fixed $0<\epsilon\le1/4$ the quantum and camera costs are then both of order $[m!(2/\Delta)^m]^2/m^2$ within factors depending on the background and tolerance. The ratio stays bounded. The appendix quantifies the return of the advantage as $\epsilon$ decreases.

**Finite sensor (proved in [FIELD.md](FIELD.md)).** Suppose the camera records positions out to radius $R\ge1$ and the number of photons outside. Uniformly in $R,\Delta$, its log threshold is asymptotic to
$$
 2m\big[\log(m/\Delta)+\max(0,\log(m/R))\big].
$$
At fixed width and fixed field the leading log cost is four times the quantum log cost. A sensor of fixed total active length split into strips spread over a radius proportional to $m$ can regain the full-field log law. In either case $m+o(m)$ pixels and one outside count suffice at log precision.

**Scope.** Write $u=X/\Delta$ and let $\mu$ have any probability density $W(u)=\Delta F(\Delta u)$ on $[-1,1]$. Use $a_j=\sqrt{2j+1}P_j$, with $P_j(1)=1$ the Legendre polynomial. The target is $\beta_j=\int a_j\,d\mu$ for $1\le j\le m$, with $\beta_0=1$ known. The risk is the expectation of $\sum_{j=1}^m(\widehat\beta_j-\beta_j)^2$. In the minimax risk we take the supremum over these densities and then the infimum over allowed measurements and all estimators, including biased ones. The achievability proofs allow any probability measure. All converses hold on the stated class of densities. They require no square integrability or promise about higher coefficients. The support center, half-width bound and pupil are known.

Let $\lambda(dt)=dt/2$ on $[-1,1]$. In $L^2(\lambda)$ a point has unit pupil vector $\psi_u(t)=\exp(-i\Delta tu)$. The joint state is $\rho_\mu^{\otimes n}$ with $\rho_\mu=\int|\psi_u\rangle\langle\psi_u|\,d\mu(u)$. An ideal camera gives $n$ independent positions with density
$$
 p_\mu(x)=\int\frac{\sin^2(x-\Delta u)}{\pi(x-\Delta u)^2}\,d\mu(u).
$$
Use the continuous value at zero. Every entering photon is charged, including any in a zero-output channel.

**Finite examples (computer-assisted, exact inequalities).** At $\Delta=1/4$ and $\tau=0.1$, the [five-output recipe in Appendix I §6](PORTS.md) uses three modes and the complement. One rotation and a printed six-decimal readout suffice for $m=4$ with **95,110,783 photons**. Every camera estimator needs at least **16,799,157,733**, a factor of at least 176. The full-precision networks of Appendix I §5 suffice with 94,524,357 photons for $m=4$ and 207,695,752,805 photons for $m=6$. The latter compares with a necessary camera budget of 72,687,674,609,152,587, a factor of at least 349,971. See [CERTIFICATES.md](CERTIFICATES.md) for both sides of both thresholds with the separate-setting construction and [BENCH.md](BENCH.md) for an alternative three-arm design. The analytic proofs of (1)–(2) do not use any finite-order computation.

**Literature comparison (source checks).** This normalization follows [Tsang, Eqs. 6–8, 12–18, 21 and 24–25](https://arxiv.org/pdf/2010.11084v4#page=3). The adjacent-mode construction there gives the fixed-order variance scaling in Eq. 48, with a leading-order bias caveat on p. 7. Eq. 50 treats the Gaussian camera, and Eq. 63 conjectures a scaling for a sinc camera submodel. Section V asks about reconstruction with positivity. [Tsang, Theorem 1 and Proposition 1](https://arxiv.org/pdf/2010.03518v4#page=6) give small-object, fixed-order information and measurement results for moments. [Tan and Tsang, §V](https://arxiv.org/pdf/2308.04317v2#page=7) report numerical gaps at higher orders. [Tsang, §§9–10 and §13 item 6](https://arxiv.org/pdf/2607.21524v2#page=50) studies local sensitivity spectra and discusses the distinction from global reconstruction. [Wang et al.](https://arxiv.org/pdf/2501.15685v3) study prior-dependent feature thresholds. Here the factorials, the bases inside the powers, the bounded cost factor for simultaneous estimation, and a camera correction all come from a global risk calculation.

### The camera factor

Let $\nu(du)=du/(\pi\sqrt{1-u^2})$ and use its real orthonormal basis $C_0=1$, $C_j=\sqrt2\,T_j$ for $j\ge1$, where $T_j(\cos\theta)=\cos(j\theta)$. Set $b_j(z)=C_j(z)-C_j(0)$. On polynomials $H$ vanishing at zero, define
$$
 \begin{aligned}
 g_H(z)&=(1-|z|)H(z),\qquad -1\le z\le 1,\\
 \|H\|_A^2&=\int_{-1}^1 |g_H'(z)|^2\,dz+
 \frac1\Delta\int_0^1|g_H'(z)+g_H'(z-1)|^2\,dz,\\
 r_m&=\min_{x_1,\ldots,x_{m-1}\in\mathbb R}
      \left\| b_m+\sum_{j=1}^{m-1}x_j b_j\right\|_A .
 \end{aligned} \tag{3}
$$
In particular $r_m^2=1/(G^{-1})_{mm}$ for the Gram matrix of $b_1,\ldots,b_m$ in (3). Reflection preserves the norm, so the two parities are orthogonal. Multiplying $b_j$ by $i^j$ and allowing real coefficients in that phased basis gives the same residual. We will show
$$
 c_0m\le r_m\le C m/\sqrt{\Delta}. \tag{4}
$$
Thus (2) already follows from (1) by Stirling's formula, since the contribution from (4) and from rounding $m/2$ is $O(\log(m/\Delta))$ and the remaining linear terms are $O(m)$. For fixed $\Delta$, (1) also gives the polynomial $m^{-2}$ factor for $n_D$ relative to $s_m(2\Delta)^{-2}$.

## Proof

All estimates below are analytic. Letters such as $C$ in inequalities denote absolute, possibly changing constants. We write $\lesssim$ for an upper bound up to such a constant and use Euclidean or Hilbert space norms unless specified.


### 1. A scaled Fourier matrix

We give the common estimate behind the receiver and both lower bounds. For $0<c\le1/2$, consider
$$
 B_{ij}=\iint p_i(t)e^{\pm i ctu} C_j(u)\,d\sigma(t)d\nu(u),\qquad
 (\sigma,p)=(\lambda,a)\ \text{or}\ (\nu,C).
$$
Write $d_j=\sqrt{s_j(c)}$, $D=\operatorname{diag}(d_j)$. Then
$$
 B=D E D,\qquad
 \|E\|\le C,\qquad \|(E_{II})^{-1}\|\le C \tag{5}
$$
for the full operator on $\ell^2$ and every finite principal section $I$. Parities decouple. Row phases of modulus one can be inserted at will. Also
$$
 d_l/d_j=(\sqrt c/2)^{l-j}\sqrt{j!/l!}\quad(l\ge j). \tag{6}
$$

To prove (5), if $\kappa_i$ is the leading coefficient of $p_i$, write $M_{il}=\int p_i(t)t^l\,d\sigma$. Then $M_{ii}=1/\kappa_i$. Below degree $i$ and at opposite parity the entries vanish. Otherwise
$$
 \frac{M_{i,i+2h}}{M_{ii}}=
 \frac{(i+2h)!}{i!\,4^h h!(i+\alpha)_h},\qquad
 \alpha=\begin{cases}3/2&(\lambda),\\1&(\nu).\end{cases}
$$
Here $(v)_h$ is the rising factorial. For $\lambda$, apply Rodrigues' formula and integrate by parts $i$ times. The remaining ratio of integrals of $t^{2h}(1-t^2)^i$ and $(1-t^2)^i$ is $(1/2)_h/(i+3/2)_h$. For $\nu$, expand $\cos^{i+2h}\theta$ into exponentials. The leading coefficients are
$$
 \kappa_i^\lambda=\sqrt{2i+1}\,2^{-i}{2i\choose i},\qquad
 \kappa_i^\nu=2^{i-1/2}\quad(i\ge1).
$$
Both are 1 at index zero. In particular $\kappa_i^\lambda/2^i$ decreases from 1 to $\sqrt{2/\pi}$ by the ratio of successive terms and Stirling's formula.

Set $\Lambda_{ii}=2^i/\kappa_i$. Define the upper triangular matrix
$$
 X^\sigma_{i,i+2h}=
 2^{2h}\frac{M_{i,i+2h}}{M_{ii}}\frac{d_{i+2h}}{d_i}
 =\frac{(c/4)^h\sqrt{(i+2h)!/i!}}{h!\,(i+\alpha)_h}
 \le\frac{(c/2)^h}{h!},
$$
with zeros elsewhere. Indeed $(i+2h)!\,i!/(i+h)!^2\le {2h\choose h}\le 4^h$. The Taylor series gives
$$
 E=\Lambda^\sigma X^\sigma Z(X^\nu)^\mathsf{T}\Lambda^\nu,\qquad Z_{jj}=(\pm i)^j.
$$
The off-diagonal parts of the $X$ matrices have row and column sums at most $e^{c/2}-1$. Thus $\|X^\sigma Z(X^\nu)^\mathsf{T}-Z\|\le e^c-1<1$, also after compression. The $\Lambda$ matrices and their inverses are bounded. This proves (5).

We need one further form for the quantum converse. With indices starting at zero, Gaussian elimination without pivoting gives
$$
 B=L\,\operatorname{diag}(s_j(c)\,\omega_j)\,U, \tag{7}
$$
where $\omega_j$ here denotes a scalar pivot, $|\omega_j|\asymp1$, and $L,U$ are lower and upper unit triangular, preserving parity. For $j\ge i$,
$$
 |L_{ji}|+|U_{ij}|+|(L^{-1})_{ji}|+|(U^{-1})_{ij}|\le C d_j/d_i.
$$
In fact factor $E=L_0\,\operatorname{diag}(\omega_j)\,U_0$. Each trailing Schur complement is bounded by (5) and the formula for eliminating an initial principal block. Each pivot is bounded away from zero because its reciprocal is the last diagonal entry of the inverse leading section ending there. The entries of $L_0,U_0$ are thus bounded. Entries of their inverses are bounded too, by the last row and column of the inverse leading sections multiplied by the last pivot. All these identities are consistent on finite sections. Take $L=DL_0D^{-1}$ and $U=D^{-1}U_0D$ entrywise. Now (6) gives bounded operators with bounded inverses by summable row and column estimates, and the factorization holds entrywise by finite sums.

When $c\le1/4$, the bounds on the entries in (7) hold with the **extra factor** $R^{-(j-i)}$, $R=3/2$. On every finite leading section repeat the proof for $E_{ij}R^{j-i}$ and $E_{ij}R^{i-j}$. In the series proof of (5) each triangular off-diagonal at distance $2h$ acquires at most $R^{2h}$. The bound on the difference from $Z$ before multiplying by the $\Lambda$ matrices becomes $e^{cR^2}-1<1$. This applies to the compression of the infinite product as well, by absolute convergence of the reweighted sums. Diagonal similarity on the finite sections reweights the triangular factors in exactly the same way. The two choices give the extra decay for the upper and lower triangles respectively.

For use in converting the loss, write
$$
 a_l=\sum_{j=0}^l A_{lj} C_j,\qquad
 |A_{lj}|\le C,\qquad A_{ll}\ge1\quad (l\ge1). \tag{8}
$$
Indeed, in the generating function $(1-2z\cos\theta+z^2)^{-1/2}$ expand each of the two factors $(1-ze^{\pm i\theta})^{-1/2}$. The exponential coefficients at order $l$ are $h_r h_{l-r}$, $h_r=4^{-r}{2r\choose r}\lesssim(r+1)^{-1/2}$. Multiplication by $\sqrt{2l+1}$ keeps each coefficient bounded. The diagonal follows from the ratio of the leading coefficients.

### 2. Quantum receiver

Take $c=\Delta$, $(\sigma,p)=(\lambda,a)$ and the negative sign in (5). Use the leading section $I=0,\ldots,k$. For each $0\le j\le k$ choose a pupil vector $v_j$ in the span of $a_0,\ldots,a_k$ so that $f_j(u)=\langle v_j,\psi_u\rangle$ has exactly the coefficients of $T_j$ in the first $k+1$ Chebyshev coordinates. Explicitly, the conjugate vector of its pupil coordinates is the row
$$
 \alpha_j e_j^\mathsf{T} B_{II}^{-1},\qquad
 \alpha_0=1,\quad \alpha_j=1/\sqrt2\quad(j\ge1).
$$
The functions $f_j$ are real. The even and odd blocks of $B$ are real and purely imaginary respectively, so the corresponding products with the inverse have real entries. Equation (5) gives
$$
 \|v_j\|\lesssim\frac{1}{d_k d_j},\qquad
 |[C_l]f_j|\lesssim d_l/d_j\quad(l>k)
$$
with zero at opposite parity. Here $[C_l]$ denotes a series coefficient. These series converge absolutely and uniformly, by (6) and boundedness of $C_l$. Thus, for example with $q=1/2$,
$$
 \|f_j-T_j\|_\infty\lesssim
 \frac{\Delta}{k}\,q^{(k-1-j)_+}. \tag{9}
$$
For $j\le k-1$, use $d_{k+1}/d_{k-1}\lesssim\Delta/k$, then (6). For $j=k$, use $d_{k+2}/d_k$. In particular all $f_j$ are bounded by an absolute constant.


For each $l=1,\ldots,m$, put $a=\lfloor l/2\rfloor$, $b=\lceil l/2\rceil$, and $\gamma_l=2$ except $\gamma_1=1$. The setting is the spectral measurement of
$$
 O_l=\frac{\gamma_l}{2}\left(|v_a\rangle\langle v_b|+|v_b\rangle\langle v_a|\right).
$$
This specifies a mode sorter and an interferometer by ordinary diagonalization of a Hermitian matrix of rank at most two in the specified pupil span. Output its eigenvalue, including zero on the complement. The second moment at any point is bounded by
$$
 \|O_l\psi_u\|^2\lesssim(d_kd_b)^{-2}
   =s_k(\Delta)^{-2}(d_k/d_b)^2. \tag{10}
$$
The mean is $\int\gamma_l f_a f_b\,d\mu$. Under $f_j\mapsto T_j$ these means would be
$$
 z_1=t_1,\qquad z_l=t_l+t_{l\bmod 2}\quad(l\ge2),\qquad t_j=\int T_j\,d\mu .
$$
Use the affine reconstruction $\beta=v_*+\sum_l w_l z_l$ given by solving these identities with $t_0=1$, then applying (8) with $\int C_j\,d\mu=\sqrt2\,t_j$ for $j\ge1$. Here $v_*, w_l$ are real vectors of length $m$. By (8), $\|w_l\|\lesssim (m-l+1)^{3/2}$, since a single column for $l\ge2$ has norm $O(\sqrt{m-l+1})$ and for $l=1$ at most $m$ columns are summed.

On each photon choose setting $l$ with probability proportional to $\|w_l\|d_k/d_b$, denoted by $\pi_l$. Average the vector $w_l O_l^{\rm out}/\pi_l$ and add $v_*$. This random splitting can be fixed in advance as a single optical network. Equation (10) bounds the sum of variances by
$$
 \frac{C}{n\,s_k(\Delta)^2}
 \left(\sum_l\|w_l\|d_k/d_b\right)^2
 \lesssim \frac{1}{n\,s_k(\Delta)^2}.
$$
The sum is bounded because each $b$ occurs at most twice, $m-l+1\le 2(k-b)+2$, and (6) decays geometrically. Likewise (9) bounds the norm of the entire bias vector by
$$
 C\frac{\Delta}{k}\sum_l \|w_l\|q^{(k-1-b)_+}\lesssim\frac{\Delta}{k}.
$$
This proves quantum achievability, with no photons for alignment or any other pilot.

### 3. Quantum obstruction

We will use the following testing fact for both experiments. If two target vectors are distance $d$ apart, any estimator has maximum risk at least $d^2(1-\mathrm{TV})/8$, where TV is the total variation distance of the data laws. Classify by the nearer target and use squared loss at least $d^2/4$ on a mistake. The sum of the two testing errors is at least $1-\mathrm{TV}$.

Use the two densities $d\mu_\pm=(1\pm T_m/2)d\nu$. By (8) the difference in the last target is $A_{mm}/\sqrt2\ge1/\sqrt2$. Let $H$ be multiplication by $T_m$ in the $C_j$ basis. Its operator norm is at most 1, and the cosine product formula gives
$$
 H_{ab}=0\quad\text{unless } a+b\ge m,\quad a+b\equiv m\pmod 2
$$
where both conditions are required for a nonzero entry. In the pupil basis the states are $B(I\pm H/2)B^\dagger$ by expansion in $L^2(\nu)$. Use (7) and set
$$
 G=UHU^\dagger,\qquad M_\pm=U(I\pm H/2)U^\dagger.
$$
Both $M_\pm$ lie between positive constant multiples of the identity. Their lower Cholesky factors $R_\pm$ with positive diagonal are defined consistently by leading sections. They are bounded since each section is bounded, and $R_\pm R_\pm^\dagger=M_\pm$ entrywise.

Here is the key bound for the first $h+1$ rows and columns, $0\le h<k$. Denote their compression by $[h]$. We claim
$$
 \|G_{[h]}\|_{\rm HS}
 \lesssim \frac{s_k(\Delta)}{s_h(\Delta)}
    \sqrt{k-h+1}\, 2^{-(k-h)} . \tag{11}
$$
To see this, in $G_{ij}$ sum over $a\ge i$, $b\ge j$. Each term has size at most $C d_a d_b/(d_i d_j)$. We give details on the decay, since a bound missing even one factor of $\sqrt\Delta$ would affect odd orders. Write $l=\lfloor m/2\rfloor$. The sequence $d_j$ is decreasing and log-concave by (6), so $d_a d_b\le d_k d_l$ for $a+b\ge m$. For $i,j\le h$, $d_i d_j\ge d_h^2$ at even $m$, and $d_i d_j\ge d_h d_{h-1}$ at odd $m$ by opposite parity, the case $h=0$ then being zero. Hence the ratio to this point is at most
$$
 \frac{s_k}{s_h}\begin{cases}
 1 & (m=2k),\\
 \sqrt{k/h} & (m=2k-1,\ h\ge1).
 \end{cases}
$$


The square root is at most $\sqrt{k-h+1}$. Now use the extra factors in (7). The total sum of their products over all such entries and terms is at most
$$
 \sum_{p,q\ge0}\ \sum_{t\ge m-2h+p+q}(t+1)R^{-t}
 \lesssim (m-2h+1)R^{-(m-2h)}\lesssim 2^{-(k-h)} .
$$
Here $p=h-i$, $q=h-j$, $t=(a-i)+(b-j)$, and $R^2>2$. Entrywise absolute summation dominates the Hilbert–Schmidt norm, proving (11).

On finite sections the Cholesky map is Lipschitz in Hilbert–Schmidt norm with an absolute constant on this spectral interval. Indeed interpolate the two matrices linearly. For $M=RR^\dagger$ along that segment, $R^{-1}\dot M R^{-\dagger}=Y+Y^\dagger$ with $Y=R^{-1}\dot R$ lower triangular with real diagonal. The usual positive-diagonal recursion is differentiable on positive definite matrices. Thus $\|Y\|_{\rm HS}\le\|R^{-1}\dot M R^{-\dagger}\|_{\rm HS}$ and both $\|R\|,\|R^{-1}\|$ are bounded. Integrate the bound on $\dot R$.

Use as purifying vectors the Hilbert–Schmidt matrices
$$
 V_\pm=L\operatorname{diag}(s_j\omega_j) R_\pm.
$$
They have norm 1 and $V_\pm V_\pm^\dagger=\rho_{\mu_\pm}$. Row $h<k$ of $R_+-R_-$ has norm bounded by a constant times (11), since it is included in the corresponding leading section. Later rows have bounded norm. Hence
$$
 \|V_+-V_-\|_{\rm HS}^2
 \lesssim s_k^2\sum_{h<k}(k-h+1)4^{-(k-h)}+\sum_{h\ge k}s_h^2
 \lesssim s_k^2. \tag{12}
$$
For $n$ copies, the TV of any measurement outcomes is at most $\sqrt{1-|\langle V_+,V_-\rangle|^{2n}}\le\sqrt n\,\|V_+-V_-\|_{\rm HS}$. Indeed the measurement can ignore the purifying system, and the difference of two pure-state projectors has eigenvalues $\pm\sqrt{1-|\langle v,w\rangle|^2}$ on their span when distinct. Thus TV is at most $1/2$ for $n\le c_1 s_k^{-2}$ with an absolute $c_1>0$. The testing bound exceeds $1/100$, proving the quantum converse.

### 4. The camera noise norm

Let $p_0=p_\nu$ for the reference density and use the weight
$$
 w(x)=\frac{x^2}{\sin^2 x+\Delta^2},\qquad \|p\|_w^2=\int_{\mathbb R}w(x)|p(x)|^2\,dx.
$$
Uniformly over the objects, $w p_\mu\lesssim1$. For $|x|\le1$ use $\sin^2 x\gtrsim x^2$ and the bounded sinc. Else use $|x-\Delta u|\gtrsim |x|$ and $|\sin(x-\Delta u)|\le|\sin x|+\Delta$. In the opposite direction,
$$
 p_0(x)\gtrsim(\sin^2 x+\Delta^2)/(1+x^2).
$$
To see this, replace the denominator in the point intensity by $C(1+x^2)$ and average its numerator. Symmetry gives $\sin^2 x\,\mathbb E_\nu\cos^2(\Delta u)+\cos^2 x\,\mathbb E_\nu\sin^2(\Delta u)$, and $\mathbb E_\nu u^2=1/2$. Also $p_0$ is bounded below on $|x|\le1$ from the sinc itself. Consequently, for the bandlimited contrasts $p$ below,
$$
 \int |p|^2/p_0\lesssim\|p\|_w^2 . \tag{13}
$$
Indeed the only additional term needed is $C\int |p|^2$, which is bounded by $C'\int x^2|p|^2$ by Plancherel and the interval Poincaré inequality for the Fourier transform supported on $[-2,2]$ with zero boundary values. The latter integral is controlled by $\|p\|_w^2$.

With $\widehat p(y)=\int e^{iyx}p(x)\,dx$, the camera transfer function is triangular by autocorrelation of the pupil. In particular
$$
 \widehat{p_\mu-p_0}(2z)=g_H(z),\qquad
 H(z)=\int e^{2i\Delta zu}\,d(\mu-\nu)(u),
$$
using zero outside $[-1,1]$ for $g_H$. More generally write $\mathcal P H$ for the inverse transform of $g_H(y/2)$, also for test polynomials. We have
$$
 \|\mathcal P H\|_w^2=
 \frac{(1-r)\int_{-1}^1|g_H'|^2+
 r\int_0^1|g_H'(z)+g_H'(z-1)|^2\,dz}
 {4\pi\Delta\sqrt{1+\Delta^2}}
 \asymp \|H\|_A^2,\qquad
 r=(\sqrt{1+\Delta^2}-\Delta)^2. \tag{14}
$$
Indeed summing two geometric series gives
$$
 (\sin^2 x+\Delta^2)^{-1}=
 \frac{1}{\Delta\sqrt{1+\Delta^2}}\sum_{j\in\mathbb Z}r^{|j|} e^{2ijx}.
$$
Apply Plancherel to $x\,\mathcal P H$. Its transform is $g_H'(y/2)/(2i)$ and shifts by $2j$ overlap in positive measure only for $j=0,\pm1$. Combining the three terms gives (14), since $1-r\asymp\Delta$ and $r\asymp1$. The derivative is the usual weak derivative of a continuous function vanishing at the band edges. This step uses the zeros and the full field of view of the ideal camera.



### 5. Stable control at the last camera degree

Let $P=\sum_{j=1}^m x_j i^j b_j$ with real $x_j$, and set $t_j=m-j+1$ for this and the remaining camera sections. We have
$$
 \|b_j\|_A\lesssim j/\sqrt\Delta,\qquad
 |x_j|\lesssim \frac{t_j^2}{j}\|P\|_A,\qquad
 |x_m|\le\|P\|_A/r_m . \tag{15}
$$
For the first, $|T_j'(z)|\le j/\sqrt{1-z^2}$ in the interior, and $1-|z|$ suppresses the endpoint singularities. For the second, put $Q=(1-z^2)P=(1+|z|)g_P$. Then $\|Q'\|_2\lesssim\|g_P'\|_2$ by the boundary condition. For $y_l=[C_l]Q$, $|l y_l|\lesssim\|Q'\|_2$ by differentiating the cosine series of $Q(\cos\theta)$ and using $\int_0^\pi|\sin\theta\,Q'(\cos\theta)|^2d\theta\le\|Q'\|_2^2$. Multiplication by $\sin^2\theta$ gives
$$
 4y_{j+2}=2 i^{j+2}x_{j+2}-i^j x_j-i^{j+4}x_{j+4},\qquad j\ge1.
$$
Terms past degree $m$ in $P$ are zero. Thus $i^j x_j=-4\sum_{h\ge1}h y_{j+2h}$, proving the bound. The last inequality in (15) follows from (3). This proves (4) as well.

Use (5) with $c=2\Delta$, $\sigma=\nu$, plus sign, and multiply row $l$ by $i^{-l}$ to obtain real entries. Restrict to positive indices in both variables and continue to call this matrix $B=D E D$. Write $I=\{1,\ldots,m\}$ and $J=\{m+1,\ldots\}$. The coordinates of the physical $H$ in the phased basis $i^l b_l$ are exactly
$$
 x=B\eta,\qquad \eta_j=\int C_j\,d\mu,\quad j\ge1. \tag{16}
$$
Indeed the mass contrast is zero, and $H(0)=0$ determines the missing constant. The series can be used even for singular measures by (5)–(6), which imply absolute uniform convergence of the double Chebyshev series, also with one derivative in $z$ by the polynomial bound $\|T_l'\|_\infty\le l^2$.

For each polynomial $P$ in (15), take $\eta_I=B_{II}^{-1} x_I$ and $\eta_J=0$ in (16), and call the resulting function $\mathcal J P$. Its first $m$ coordinates agree with $P$. Higher coordinates are bounded by
$$
 |[\mathcal J P]_l|\lesssim\sum_{j\le m}(d_l/d_j)|x_j|,\qquad l>m,
$$
by the block identity $B_{JI}B_{II}^{-1}=D_J E_{JI}E_{II}^{-1}D_I^{-1}$. For clarity, two useful sums following from (6) and (15) are
$$
 \begin{aligned}
 \sum_{j<m}\frac{d_m}{d_j}|x_j|&\lesssim
  \frac{\sqrt{\Delta/m}}{m}\|P\|_A,\\
 \sum_{l>m} l d_l&\lesssim m d_{m+1}. 
 \end{aligned}\tag{17}
$$
In the first sum retain the last ratio $d_m/d_{m-1}=\sqrt{\Delta/(2m)}$, use a geometric bound for the others and $1/j\le t_j/m$. The second follows by the same geometric decay. Combining (15)–(17),
$$
 \|\mathcal J P-P\|_A
 \lesssim\frac{m d_{m+1}}{\sqrt\Delta\,d_m}
  \left(\frac1{r_m}+\frac{\sqrt{\Delta/m}}m\right)\|P\|_A
 \lesssim m^{-1/2}\|P\|_A . \tag{18}
$$
Hence $\|\mathcal P\mathcal J P\|_w\asymp \|P\|_A$ for large $m$ uniformly.


### 6. Camera reconstruction and its bias

The implementation uses the known signed contrasts
$$
 p_j(x)=\int \frac{\sin^2(x-\Delta u)}{\pi(x-\Delta u)^2}\, C_j(u)d\nu(u),\qquad 1\le j\le m,
$$
with the same convention at zero. Form the exact Gram matrix $K_{ij}=\int w p_i p_j$. Let $A_m=(A_{lj})_{1\le l,j\le m}$ and let $A_0=(A_{l0})_{1\le l\le m}$. For the observed positions $X_1,\ldots,X_n$ output
$$
 A_0+A_m K^{-1}
 \left(\frac1n\sum_{h=1}^n w(X_h)p_j(X_h)-\int w p_0p_j\right)_{1\le j\le m}. \tag{19}
$$
The span $S$ of the contrasts consists precisely of the real functions $\mathcal P\mathcal J P$ in §5. The $m$ contrasts are linearly independent since $B_{II}$ is invertible. More explicitly, $p_j$ has the transform obtained by setting $\eta=e_j$ in (16). In expectation (19) projects $p_\mu-p_0$ orthogonally in $L^2(w\,dx)$ onto $S$, then applies the map
$$
 \mathcal R:\mathcal P\mathcal J P\mapsto A_m B_{II}^{-1}x_I
$$
and adds the known constant. The exact functions in $S$ matter here. Projecting onto just their polynomial approximations could amplify small errors in the low orders.

We claim
$$
 \|\mathcal R\|_{\rm HS}\lesssim\frac1{s_m(2\Delta)r_m}. \tag{20}
$$
Indeed $B_{II}^{-1}=D_I^{-1}E_{II}^{-1}D_I^{-1}$. Expand into rank-one terms, with the $i$th column of $A_m$ of length $O(\sqrt{t_i})$ by (8), and the coordinate functional $x_j$ on $S$. Use the triangle inequality for the Hilbert–Schmidt norm, (15), (17) applied to the individual functional bounds, and (18). This gives
$$
 \|\mathcal R\|_{\rm HS}
 \lesssim s_m^{-1}
 \left(\sum_{i=1}^m\sqrt{t_i}\frac{d_m}{d_i}\right)
 \left(\frac1{r_m}+\frac{\sqrt{\Delta/m}}m\right)
 \lesssim \frac1{s_m r_m},
$$
where (4) is used in the last step. For each unit vector $p\in S$, $w(X)p(X)$ has second moment at most $C\int w p^2=C$ since $w p_\mu\lesssim1$. This bounds the covariance operator in an orthonormal basis of $S$ by $C I$ per photon. The sum of variances in (19) is at most $C\|\mathcal R\|_{\rm HS}^2/n$.

For bias, only $\eta_J$ needs to be considered. The first $m$ output coordinates it creates can also be produced by the vector
$$
 e=B_{II}^{-1}B_{IJ}\eta_J
 =D_I^{-1}E_{II}^{-1}E_{IJ}D_J\eta_J .
$$
As $|\eta_j|\le\sqrt2$, $\|D_J\eta_J\|\lesssim d_{m+1}$. Hence $\|A_m e\|\lesssim\sum_{i\le m}\sqrt{t_i}d_{m+1}/d_i\lesssim\sqrt{\Delta/m}$. After subtracting the contrast of $e$, the remaining coordinates on $J$ are
$$
 D_J(E_{JJ}-E_{JI}E_{II}^{-1}E_{IJ})D_J\eta_J .
$$
Each is bounded by $C d_l d_{m+1}$ at $l\in J$. Using (14), (15) and (17) bounds the remaining camera density in weighted norm by $C m s_{m+1}/\sqrt\Delta$. Orthogonal projection followed by (20) then contributes at most $C\sqrt\Delta/m$ to the bias norm, by (4). This proves the asserted camera achievability including arbitrary unobserved structure.

### 7. Camera obstruction

Let $P$ be a minimizer in (3) in phased coordinates with $x_m=1$, so $\|P\|_A=r_m$. Form $v=B_{II}^{-1}x_I$. Using (17) and (4),
$$
 \sum_{j<m}(d_m/d_j)|x_j|\lesssim m^{-1/2}.
$$
Thus $s_m v_m=(E_{II}^{-1})_{mm}+O(m^{-1/2})$. The diagonal term has modulus bounded below by the scalar Schur complement argument used for (7), with indices now starting at 1. Therefore
$$
 |v_m|\asymp s_m^{-1},\qquad
 |v_j/v_m|\lesssim d_m/d_j\quad(j<m).
$$
Let $h=\sum_{j\le m,\,j\ge1}(v_j/v_m)C_j$. The sum of absolute values of the lower coefficients is $O(\sqrt{\Delta/m})$, so $\|h\|_\infty\le\sqrt2+o(1)$ and $\int a_m h\,d\nu\ge 1-o(1)$ by (8). Use the two densities $d\mu_\pm=(1\pm h/2)d\nu$. They have unit mass and for large $m$ dominate a constant multiple of $\nu$. Their last targets are separated by at least $0.9$. The camera difference is $\mathcal P\mathcal J P/v_m$. By (13), (14) and (18),
$$
 \int \frac{(p_{\mu_+}-p_{\mu_-})^2}{p_{\mu_-}}
 \lesssim s_m(2\Delta)^2 r_m^2 .
$$
For product data, one plus this chi-squared divergence is raised to the power $n$, by multiplying likelihood ratios. TV is at most half the square root of the product divergence by Cauchy–Schwarz. Thus for $n\le c_2/(s_m^2r_m^2)$ with a sufficiently small absolute $c_2>0$, TV is at most $1/2$. The testing inequality proves the camera converse. This completes (1).

### 8. Fixed order and the sinc camera conjecture

**Proved.** For each fixed $m$, as $\Delta\downarrow0$ at fixed tolerance, the quantum cost has order $\Delta^{-2\lceil m/2\rceil}$, and the camera cost has order $\Delta^{-2}$ for $m=1$ or $\Delta^{-2m+1}$ for $m\ge2$. Indeed, §2 already gives the vanishing bias and §3 needs no large-order limit. To apply §§5–7 at fixed $m$, improve (18) by keeping parity. For $l>m\ge j$ the block coefficient is zero unless $l-j\ge2$, in which case (6) supplies $O(\Delta)$ with summable decay in $l$ for fixed $m$. Thus the left side of (18) is $O_m(\sqrt\Delta)\|P\|_A$. In §7 only $j\le m-2$ enter the error in $s_m v_m$, each with $d_m/d_j=O_m(\Delta)$ and $|x_j|\lesssim_m r_m=O_m(1/\sqrt\Delta)$. This suffices for the same lower bound. The other biases and perturbation errors tend to zero directly. Now $r_1^2=4/3$ and for $m\ge2$, $\sqrt\Delta\,r_m$ has a positive finite limit by [FRINGES §1](FRINGES.md). In particular as the width shrinks at fixed order the cost ratio is bounded at $m=1$ and grows at every $m\ge2$.

The same camera powers also hold for the specific local bound in [Tsang, Eqs. 55–63](https://arxiv.org/pdf/2010.11084v4#page=9) with the rectangular pupil. To see this directly, take any fixed true rescaled density $W_0$ with nonzero variance, including the uniform example, and the degree-$m$ orthogonal polynomial score $c_m$ for $W_0$. In that submodel the derivative of the target is a nonzero constant, since $a_m$ has degree $m$. The camera per-photon Fisher information is the integral of the squared density derivative divided by $p_{W_0}$. It is comparable to the squared weighted norm in (14), with constants permitted to depend on $W_0$. The lower comparison follows from $w p_{W_0}\lesssim 1$. For the upper comparison use (13) with $W_0$ in place of $\nu$. The second moment matrix of $(\cos(\Delta u),\sin(\Delta u)/\Delta)$ converges to the positive definite second moment matrix of $(1,u)$, so the numerator averaged against $W_0$ is bounded below by a constant times $\sin^2 x+\Delta^2\cos^2 x$. The rest of that argument is unchanged. The characteristic function of the signed object $c_m W_0$ has first term a nonzero constant times $\Delta^m z^m$ by orthogonality, with $C^1$ remainder $O_m(\Delta^{m+1})$ on the band. The folded derivative kills $z$ and is nonzero for $z^m$ at every $m\ge2$ by its leading coefficient. Equation (14) gives information of order $\Delta^2$ for $m=1$ and $\Delta^{2m-1}$ otherwise. This proves the conjectured scaling in this pupil model. No local unbiasedness assumption was used in the minimax bounds.

### 9. Inverse law for one exposure

**Proved.** Let $M_X(n,\Delta,\tau)$ be the largest order recoverable with $n$ photons, with value zero if even the first coefficient is out of reach. Put $L=\log n$ and write $\mathcal W$ for the nonnegative inverse of $w\mapsto we^w$. Then in the regime where either recoverable order diverges,
$$
 \begin{aligned}
 M_Q&=\frac{L}{\mathcal W(2L/(e\Delta))}+O_\tau(1),\\
 M_D&=\frac{L}{2\mathcal W(L/(e\Delta))}+O_\tau(1),\qquad
 M_Q/M_D\longrightarrow 2 .
 \end{aligned} \tag{21}
$$
The additive errors are uniform. This is a statement about the number of jointly recoverable coefficients in the specified loss.

Indeed, for $f(x)=x\log(2x/(e\Delta))$, Stirling's formula, (1) and (4) give
$$
 \log n_X(m,\Delta,\tau)=c_X f(m)+O_\tau(\log(m/\Delta)),\quad c_Q=1,\quad c_D=2 .
$$
For odd quantum orders replacing $m+1$ by $m$ costs only one derivative on this scale. Since $f'(x)=\log(2x/\Delta)$, the remainder is absorbed by shifting the degree up and down by a fixed integer depending only on $\tau$ for all sufficiently large $m$. The thresholds are nondecreasing in order by dropping coordinates. If either $M_X$ diverges then $L/\log(1/\Delta)\to\infty$ by the lower bound, so both real solutions $x_X$ of $c_X f(x_X)=L$ diverge. Bracketing by integers a fixed distance on either side of these solutions proves the additive bounds. Finally $0<\mathcal W(2z)-\mathcal W(z)<\log 2$ for $z>0$, by taking logs in the defining equation. This gives the ratio.

**Optional enforcement of positivity (proved).** The closed set of possible targets for probability measures is the compact convex hull of the curve $(a_j(u))_{j=1}^m$ on $[-1,1]$. Finite mixtures give the convex hull, and any such mixture can be reduced to at most $m+1$ atoms by varying the weights along an affine dependence until a weight vanishes. This also proves compactness, so approximation by finite mixtures includes every measure. Approximating atoms by narrow intervals gives the same closure for densities. Euclidean projection onto the hull can only reduce the squared error to any true target by the projection inequality. This optional step uses only the observed coefficients. A representing measure need not be the actual scene.

## Reproduction

The analytic proofs here and in the appendices are self-contained. The typeset version is [thresholds.pdf](thresholds.pdf). The offline [workbench.html](workbench.html) displays certified intervals and computes the four estimates for either of the two simplified order-four recipes. Run `python3 -B submission/reproduce.py` from the run root to check all finite examples, the printed matrix, the group-size proof constants and the worksheet data. The recorded output is in [verification.txt](verification.txt). To check each example separately use

```sh
python3 -B submission/verify.py
python3 -B submission/verify_ports.py
python3 -B submission/five.py
python3 -B submission/bench.py
python3 -B submission/worksheet.py --check
```

The next commands give the full-precision five-category receiver, the alternative receiver with separate settings, and the camera residual (3) with comparison scales, respectively.

```sh
python3 -B submission/ports.py 4 1/4 --full
python3 -B submission/receiver.py 4 1/4 --full
python3 -B submission/camera_factor.py 6 1/4
```

The research computations use the Python standard library. Only the optional PDF build uses Tectonic, via `python3 -B submission/paper/build.py`.

## What remains open

**Scope of the proof.** At fixed tolerance the sharper equivalents (T2) and (D2) specify the factors variationally. Their limiting decision problems have not been evaluated numerically. The result is for the projected detail on the given support. It does not assert uniform convergence of the full image. The receiver is ideal, with precisely calibrated amplitudes, no background and a known origin. An important next step is to quantify which calibration errors and dark counts change the law, since the high-order projections count very rare events.
