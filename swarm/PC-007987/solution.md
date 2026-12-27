# PC-007987. Two Fock-space regularizations of the opposite-action DSSYK pair on $\mathrm{KL}(-2,1)$

## Summary and scope

**Partial result.** Neither R1 nor R2 reproduces the gravitational area law throughout the conical-defect interval. For R1 with the standard factorized chord insertion, the normalized two-point kernel also fails a spin-zero probe test. **The general consistency of the opposite-action pair and its exact finite-$G$ two-point function remain open.**

* **Density (Theorems 2 and 3).** Write $q=e^{-\hbar/2}$, $Q=q^{-1}>1$ and $\hbar=16\pi G$. R1 reorganizes the divergent product directly. The modulus of the paired density then loses the entire $4\pi\alpha/\hbar$ entropy term. R2 reorganizes the Jacobi-triple-product expression. At $J=0$ it has the correct leading slope below $\alpha=\pi$ and the opposite slope above it. These tests concern the stated prescriptions with the chiral DSSYK factor held fixed.
* **Why the oscillator survives this test.** On $\alpha_-=\pi+2i\xi$, R1 defines one positive measure for the $Q$-oscillator. Another is $w_G(\xi)\,d\xi=\cosh\xi\,e^{-2\xi^2/\log Q}\,d\xi$. Section 3.1 shows that, after normalization, both reproduce **all** vacuum moments in $T=2\sinh\xi/\sqrt{Q-1}$. At $Q=2.5$ both have second moment $1.5$ in $X=2\sinh\xi$ and $1$ in $T$. The sum of two continuations of $w_G$, times $e^{-\pi^2/\hbar}$, gives the exact **unperiodized** $\rho_{(+2,1)}$ (Section 3.3). Theorem 2 excludes only the R1 density.
* **Microscopic and saddle tests (Theorems 1 and 4).** The fourth-moment bound applies under the unitary-generator and disorder hypotheses of Section 2. General complex-fermion hopping terms lie outside them. Section 5 tests a particular identification of classical holonomies with homogeneous bilocal saddle parameters.
* **Probe (Theorem 5).** Section 6 compares the R1 energy-basis kernel to an independent free-scalar calculation on the $J=0$ geometry. For fixed weights with regular normalization the R1 probe limit has an algebraic tail. The antipodally normalized bulk spectrum decays as $e^{-2\pi|\tilde\omega|}$. This comparison does **not** establish a mismatch for matter coupled to the two-image continuation of $w_G$. The density identity leaves the two-point prescription undetermined.

## 1. What the density tests compare

We use [Blommaert, Tietto and Verlinde (BTV), v2](https://arxiv.org/pdf/2606.26241v2), with equation numbers from the PDF. The opposite-action proposal is Eq. (6.3). In both R1 and R2 we use the formal rule of Eq. (6.4),

$$
 (z;q^{-1})_\infty\ \longmapsto\ (qz;q)_\infty^{-1},
 \qquad (z;q)_\infty=\prod_{j=0}^\infty(1-zq^j).
$$

It replaces $1/(1-q^{-m})$ by $-q^m/(1-q^m)$ in the formal logarithm. This is a reorganization of a series, with no analytic continuation in $q$ through $|q|=1$ assumed. A list of arguments in a Pochhammer symbol denotes a product. Independent signs mean a product over all sign choices.

Following BTV Eq. (2.12), use $\alpha_\pm=\alpha\pm i\delta$ with $\alpha,\delta$ real, $0<\alpha<2\pi$, and

$$
 E=\frac{\alpha_+^2+\alpha_-^2}{8\pi^2},\qquad
 J=-\frac{i(\alpha_+^2-\alpha_-^2)}{8\pi^2},\qquad
 M=\frac{1-E}{8G},\qquad A=2\pi r_+=\alpha .
$$

For the matrices with $a=d=1,b=0,c=\mp2$, BTV Eqs. (4.2) and (5.29) give the basic chiral amplitudes

$$
 \rho_{(\mp2,1)}(z)=-2 e^{\mp z^2/\hbar}
       \sin(z/2)\sinh(2\pi z/\hbar).
$$

Thus at fixed interior angles

$$
 \lim_{\hbar\downarrow0}\hbar\log
   \left|\rho_{(-2,1)}(\alpha_+)\rho_{(+2,1)}(\alpha_-)\right|
       =4\pi\alpha .
$$

Equivalently, the leading log density is $4\pi\alpha/\hbar=A/(4G)$. Multiplying a proposal by an angle-independent normalization can change a constant in this limit. It cannot change the slope in $\alpha$.

**Basic amplitude and periodization.** BTV Eqs. (4.32), (4.39) and (5.28) distinguish a basic amplitude from its sum over $4\pi$ shifts. With the convention above, the convergent chiral sum is

$$
 \sum_{n\in\mathbb Z}\rho_{(-2,1)}(z+4\pi n)
 =-\frac{\sqrt{\hbar}}{4\sqrt{\pi}}\,
 e^{\pi^2/\hbar-\hbar/16}(q;q)_\infty
 \underbrace{(e^{\pm i z};q)_\infty}_{\rho_+(z)}.
$$

For example, completing the squares on the left gives the difference of two $4\pi$-periodic Gaussian sums centered at $\pm\pi$, multiplied by $-e^{\pi^2/\hbar}\sin(z/2)$. Poisson summation selects odd Fourier labels and the Jacobi triple product gives the right side. The half-angle here follows from Eq. (5.29). A literal $\sin(z)$ as printed in Eq. (4.36) would vanish at $z=\pi$, where the DSSYK product is nonzero. The proportionality and the equivalent Jacobi representation are checked in `results.json`, `chiral_periodization`.

We keep $\rho_+$ fixed as in BTV Eqs. (4.34) and (6.2). On the open interval the unshifted chiral term dominates the sum at fixed $\alpha,\delta$ as $\hbar\downarrow0$. In the other chirality the Gaussian has the opposite sign. The unsuppressed image sum in that sector is precisely what needs a prescription. Matching one basic amplitude does not sum its images.

## 2. Theorem 1. Fourth moments with unitary generators

Consider $H=\sum_I J_I O_I$ on a finite-dimensional space with normalized trace $\tau$. In this statement $O_I$ are fixed traceless **Hermitian unitaries** with $O_I O_J=\omega_{IJ}O_J O_I$ ($\omega_{IJ}=\pm1$). The real $J_I$ are independent, centered, with $\mathbb E J_I^2=\sigma_I^2$, $V=\sum_I\sigma_I^2>0$ and
$\mathbb E J_I^4-3\sigma_I^4\le C\sigma_I^4$ for a uniform $C\ge0$. Put $\mu_{2k}=\mathbb E\,\tau(H^{2k})$. Then

$$
 \frac{\mu_4}{\mu_2^2}
 \le 3+C\frac{\sum_I\sigma_I^4}{V^2}
 \le 3+C\frac{\max_I\sigma_I^2}{V}.
$$

In particular the bound is $3$ at every size for real Gaussian couplings. With bounded excess kurtosis and $\max_I\sigma_I^2/V\to0$, the limiting upper bound is $3$. This excludes convergence of these moments to the $Q>1$ oscillator moments, for which $\mu_2=1$ and $\mu_4=2+Q$.

**Proof.** Independence and centering give $\mu_2=V$. For two different indices each must occur twice, giving three pairings in the ordered sum for $\mu_4$. Two give the trace of the identity and the crossing gives $\tau(O_I O_J O_I O_J)=\omega_{IJ}$. Counting the all-equal term just once gives

$$
 \mu_4=\sum_{I,J}\sigma_I^2\sigma_J^2(2+\omega_{IJ})
        +\sum_I(\mathbb E J_I^4-3\sigma_I^4).
$$

The bounds follow from $\omega_{IJ}\le1$ and $\sum_I\sigma_I^4\le V\max_I\sigma_I^2$. For the oscillator of Section 3.1 one has $T^2|0\rangle=|0\rangle+|2\rangle$, of squared norm $1+[2]_Q!=2+Q$ in the unnormalized basis.

For equal-variance Gaussian Majorana SYK with the usual phases and rescaling to unitary strings of even length $p$, the average crossing is

$$
 q(N,p)=\binom Np^{-1}\sum_{r=0}^p(-1)^r\binom pr\binom{N-p}{p-r}.
$$

At $(N,p)=(8,4),(12,4),(16,4),(20,4),(100,10)$ it gives $0.08571,-0.03434,-0.01978,0.04892,0.07914$, respectively, with moment ratio $2+q(N,p)$ (see `finite_N_syk`).

**Scope of the unitary hypothesis.** For clarity, circular Gaussian coefficients can also multiply **unitary** matrices $U_I$ in $H=\sum_I H_I$, $H_I=J_I U_I+\overline{J_I}U_I^\dagger$. For independent such coefficients, $\mathbb E H_I^2=V_I\mathbf 1$ and $\mathbb E H_I^4=3V_I^2\mathbf 1$, where $V_I=2\mathbb E|J_I|^2$. Indeed only equal numbers of $J_I$ and $\overline{J_I}$ survive. For $I\ne J$, $|\tau(H_I H_J H_I H_J)|\le\tau(H_I^2 H_J^2)$ by Hilbert–Schmidt Cauchy–Schwarz. Taking expectations bounds each pairing by $V_I V_J$, giving the same Gaussian bound. The unitarity condition is essential to this argument.

**Complex-fermion counterexample.** General complex-fermion monomials are outside the theorem. On the full two-mode Fock space,
$O=c_1^\dagger c_2=|10\rangle\langle01|$ has $O^2=0$ and $O^\dagger O=|01\rangle\langle01|$. For $H=JO+\bar J O^\dagger$,

$$
 H^2=|J|^2 P,\qquad
 P=|10\rangle\langle10|+|01\rangle\langle01|,\qquad \tau(P)=\tfrac12.
$$

A circular Gaussian with $\mathbb E|J|^2=v$ has $\mathbb E|J|^4=2v^2$. Thus $\mu_2=v/2$, $\mu_4=v^2$ and $\mu_4/\mu_2^2=4$ (matrix check at $v=1$ in `complex_fermion_hopping`). This invalidates an unrestricted extension of the bound. It supplies no double-scaled construction. Correlated couplings, for instance a common random scale on all terms, and nonunitary generators also require separate analysis.

## 3. Theorem 2. The R1 density and the oscillator moment problem

Applying the formal rule directly to the anti-chiral product in BTV Eq. (6.2) defines R1,

$$
 \rho_-^{\mathrm{R1}}(a)=\frac{1}{(q e^{ia},q e^{-ia};q)_\infty}.
$$

It yields a positive oscillator weight on a shifted imaginary line. Its continuation to the conical-defect domain fails the area test. This conclusion depends on **which weight is continued and how**.

### 3.1 Two distinct positive measures with the oscillator moments

Let $L=\log Q=\hbar/2$, $X=2\sinh\xi$ and $T=X/\sqrt{Q-1}$. On the oscillator side $T=A+A^\dagger$, $AA^\dagger-QA^\dagger A=1$, $A|0\rangle=0$. In the unnormalized basis $|n\rangle=(A^\dagger)^n|0\rangle$,

$$
 [n]_Q=\frac{Q^n-1}{Q-1},\quad
 \langle n|m\rangle=[n]_Q!\,\delta_{nm},\qquad
 T|n\rangle=|n+1\rangle+[n]_Q|n-1\rangle .
$$

Here $\langle0|0\rangle=1$. Compare the following unnormalized densities with respect to **$d\xi$** on $\mathbb R$,

$$
 \begin{aligned}
 w_R(\xi)&=\rho_-^{\mathrm{R1}}(\pi+2i\xi)
   =\frac{1}{(-qe^{2\xi},-qe^{-2\xi};q)_\infty},\\
 w_G(\xi)&=\cosh\xi\,e^{-2\xi^2/L}.
 \end{aligned}
$$

The $\cosh\xi$ in $w_G$ is the Jacobian $dx/d\xi$ for $x=\sinh\xi$. The Gaussian in $\operatorname{arsinh}x$ is a weight with respect to $dx$ (see [Cohl and Volkmer, Eqs. (35)–(38)](https://arxiv.org/pdf/2410.00246)). In all moment comparisons $\langle f\rangle_w=\int f w\,d\xi/Z_w$, with $Z_w=\int w\,d\xi$. Both weights are even and strictly positive. They are distinct even after normalization. For instance $w_R$ has a pole at $\xi=(L+i\pi)/2$ and $w_G$ is entire, so the two cannot be proportional on the real axis. The map $\xi\mapsto T$ is one-to-one there.

**Normalization.** Completing the square gives $Z_G=\sqrt{\pi L/2}\,e^{L/8}$. For $Z_R$ put $z=e^{2\xi}$ and $\theta(z;q)=(z,q/z;q)_\infty$. Since $w_R=(1+z)/\theta(-z;q)$, the substitution $z\mapsto1/z$ makes the two terms in its integral equal. Partitioning the positive axis into intervals $q^n[q,1]$ gives

$$
 Z_R=\int_0^\infty\frac{dz}{z\theta(-z;q)}
 =\int_q^1\frac{dz}{z\theta(-z;q)}
     \sum_{n\in\mathbb Z} q^{n(n-1)/2}z^n
 =L(q;q)_\infty .
$$

Here $\theta(-q^nz;q)=q^{-n(n-1)/2}z^{-n}\theta(-z;q)$, the summands are positive and the last step is the Jacobi triple product. At $Q=2.5$, $Z_R=0.4140356348\ldots$ and $Z_G=1.3452998274\ldots$.

**All orders.** Write $w=\cosh\xi\,u(\xi)$ for either weight. Then

$$
 u_R(\xi)=\frac{2e^\xi}{\theta(-e^{2\xi};q)},\qquad
 u_G(\xi)=e^{-2\xi^2/L},\qquad
 u(\xi+L/2)=Q^{-1/2}e^{-2\xi}u(\xi).
$$

For $u_R$ the shift follows from $\theta(z/q;q)=-(z/q)\theta(z;q)$. For $u_G$ it follows by completing the square. The ratio $u_R/u_G$ is positive, continuous and $L/2$-periodic on the real line, hence bounded. All exponential moments used below exist.

For $U(s)=\int_{\mathbb R}e^{s\xi}u(\xi)\,d\xi$, a real shift gives
$U(s+2)=Q^{(s+1)/2}U(s)$. Since $U(-1)=U(1)$, for every integer $j$ we obtain

$$
 F_j:=\langle e^{2j\xi}\rangle_w
 =\frac{U(2j+1)+U(2j-1)}{2U(1)}
 =\frac{Q^{j(j+1)/2}+Q^{j(j-1)/2}}{2}.
$$

This gives the same polynomial moments in $X$ for both measures. Odd moments vanish, and the binomial expansion yields

$$
 \langle X^{2k}\rangle_w
 =\sum_{j=-k}^k(-1)^{k-j}\binom{2k}{k-j}Q^{j(j+1)/2}.
$$

To identify these with the **oscillator** moments, use the monic polynomials $p_n(X)=h_n(X/2\mid q)$ defined by

$$
 Xp_n=p_{n+1}+(Q^n-1)p_{n-1},\qquad p_0=1,\quad p_1=X.
$$

The recurrence gives

$$
 p_n(2\sinh\xi)=\sum_{r=0}^n(-1)^r {n\brack r}_Q\,e^{(n-2r)\xi},
 \qquad {n\brack r}_Q=\frac{[n]_Q!}{[r]_Q![n-r]_Q!}.
$$

For instance, if $C_{n,r}={n\brack r}_Q$, the coefficient identity in the recurrence is

$$
 C_{n,r}+C_{n,r-1}+(Q^n-1)C_{n-1,r-1}
 =C_{n,r}+Q^{n+1-r}C_{n,r-1}=C_{n+1,r},
$$

with out-of-range coefficients zero. For $n=2k>0$, the terms $r$ and $2k-r$ have the same coefficient. Inserting $F_{k-r}$ therefore replaces the average of the two powers by the first power in the sum. The [finite $Q$-binomial identity](https://dlmf.nist.gov/17.2.E35) gives

$$
 \begin{aligned}
 \langle p_{2k}(X)\rangle_w
 &=Q^{k(k+1)/2}\sum_{r=0}^{2k}
   (-1)^r {2k\brack r}_Q Q^{r(r-1)/2-kr}\\
 &=Q^{k(k+1)/2}\prod_{\ell=0}^{2k-1}(1-Q^{\ell-k})=0 .
 \end{aligned}
$$

The zero comes from $\ell=k$. Odd $p_n$ average to zero by parity. On the Fock side the same recurrence implies
$p_n(\sqrt{Q-1}\,T)|0\rangle=(Q-1)^{n/2}|n\rangle$. The two normalized integrals and the vacuum functional thus agree on a monic polynomial basis. In particular

$$
 \langle X^{2k}\rangle_{w_R}=\langle X^{2k}\rangle_{w_G}
     =(Q-1)^k\langle0|T^{2k}|0\rangle .
$$

The two distinct measures establish Hamburger moment indeterminacy for each $Q>1$. For comparison, the coefficient of $|k\rangle$ in $T^k|0\rangle$ is one, so $\mu_{2k}=\|T^k|0\rangle\|^2\ge [k]_Q!\ge Q^{k(k-1)/2}$. The Carleman sum $\sum_{k\ge1}\mu_{2k}^{-1/(2k)}$ thus converges. This alone would leave a sufficient uniqueness test inconclusive.

**What the moments determine.** Write $d\nu_R=w_R\,d\xi/Z_R$ and $d\nu_G=w_G\,d\xi/Z_G$. The function $d\nu_G/d\nu_R-1$ is bounded by the periodicity above, nonzero, and orthogonal in $L^2(\nu_R)$ to every polynomial in $T$. Interchanging $R$ and $G$ gives the converse example. Thus the Fock polynomials span a proper subspace even after closure in either measure. The moment match alone supplies neither a complete spectral basis in the full continuous space nor a choice of self-adjoint extension on the original Fock space. See also [DLMF §18.28(vii)](https://dlmf.nist.gov/18.28.vii) and [Berg and Ismail, §5](https://arxiv.org/pdf/math/9405213).

**Numerical check at $Q=2.5$.** The two $X$ columns are normalized quadratures. The two reference columns come from the vacuum recurrence in exact rational arithmetic.

| $2k$ | $\langle X^{2k}\rangle_{w_R}$ | $\langle X^{2k}\rangle_{w_G}$ | $(Q-1)^k\mu_{2k}$ | $\mu_{2k}=\langle0\vert T^{2k}\vert0\rangle$ |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 | 1 |
| 2 | 1.5 | 1.5 | 1.5 | 1 |
| 4 | 10.125 | 10.125 | 10.125 | 4.5 |
| 6 | 183.515625 | 183.515625 | 183.515625 | 54.375 |
| 8 | 8084.2587890625 | 8084.2587890625 | 8084.2587890625 | 1596.890625 |

At 50 decimal digits, Gauss–Legendre quadrature on unit panels with 48 nodes per panel and $|\xi|\le12$ gives maximum relative discrepancy below $3\times10^{-50}$ in the recorded run. Doubling the order from 24 to 48 at cutoff 8 changed these moments by at most $6.60\times10^{-38}$ relatively. Extending the cutoff from 8 to 12 at order 48 changed them by at most $1.41\times10^{-35}$. A second integration uses tanh–sinh quadrature at 70 digits on $|\xi|\le14$ with the analytic $Z_R$ and $Z_G$ above. Its maximum relative discrepancy in $X$ through order eight is below $10^{-60}$ (`moment_crosscheck`). These are numerical diagnostics, separate from the all-orders argument. The relative change of $w_R/w_G$ between $0$ and $L/4$ is $1.76305\times10^{-9}$, resolving their small shape difference. See `R1_qinv_hermite` in `results.json`.

**Correction of the earlier example.** The former $w_a=1/\theta(-\sqrt q\,e^{2\xi};q)$ and $w_b=e^{-2\xi^2/L}$ obey the shift of $u$ above *without* the $\cosh\xi$ factor in the integration weight. Thus $\langle X^2\rangle=2(\sqrt Q-1)=1.1622776602\ldots$ for each at $Q=2.5$, whereas the oscillator requires $Q-1=1.5$. They are retained only as negative controls in `negative_controls_wrong_moment_problem`.

### 3.2 R1 on the conical-defect domain

The cancellation can be seen without an asymptotic expansion. Factoring out the zeroth terms of the chiral product and using $\alpha_-=\overline{\alpha_+}$ gives the exact identity

$$
 \left|\rho_+(\alpha_+)\rho_-^{\mathrm{R1}}(\alpha_-)\right|
 =\left|(1-e^{i\alpha_+})(1-e^{-i\alpha_+})\right|
 =4|\sin(\alpha_+/2)|^2 .
$$

Consequently $\hbar\log|\rho_+\rho_-^{\mathrm{R1}}|\to0$ at fixed interior angles. It cannot give the gravitational slope $4\pi$ of Section 1. For example, the following entries are $\hbar\log|\rho_+\rho_-^{\mathrm{R1}}|$ from the products (`R1_kl21_failure`).

| $(\alpha,\delta)$ | Gravitational limit $4\pi\alpha$ | $\hbar=0.2$ | $0.1$ | $0.05$ | $0.02$ |
|---|---:|---:|---:|---:|---:|
| $(1,0)$ | 12.56637 | −0.01681 | −0.00840 | −0.00420 | −0.00168 |
| $(2,0)$ | 25.13274 | 0.20822 | 0.10411 | 0.05205 | 0.02082 |
| $(1.5,0.6)$ | 18.84956 | 0.16035 | 0.08018 | 0.04009 | 0.01604 |

### 3.3 A different continuation gives the basic gravitational density exactly

For the second weight in Section 3.1 take
$\xi_A=(a-\pi)/(2i)$ and $\xi_B=(a+\pi)/(2i)$. Then
$\cosh\xi_A=\sin(a/2)$ and $\cosh\xi_B=-\sin(a/2)$. Since $2L=\hbar$,

$$
 \begin{aligned}
 e^{-\pi^2/\hbar}\,[w_G(\xi_A)+w_G(\xi_B)]
 &=e^{-\pi^2/\hbar}\sin(a/2)
        \left[e^{(a-\pi)^2/\hbar}-e^{(a+\pi)^2/\hbar}\right]\\
 &=-2 e^{a^2/\hbar}\sin(a/2)\sinh(2\pi a/\hbar)
   =\rho_{(+2,1)}(a).
 \end{aligned}
$$

This equality of entire functions holds at finite $\hbar>0$, including for $a=\alpha_-$. It uses the **unnormalized density functions**. Continuing the normalized differentials would introduce the common factor $1/(2i Z_G)$ with the displayed orientations. Positivity applies on real $\xi$ and is not assumed after continuation. The 15 comparisons in `cosh_gaussian_continuation` include $\alpha>\pi$ and complex angles, with maximum relative discrepancy below $1.2\times10^{-49}$.

For the first weight, $w_R(\xi_B)=w_R(\xi_A)$ by imaginary periodicity. Adding those two images merely doubles R1. Thus the failure in Section 3.2 is specific to R1 even among weights with identical oscillator moments. The identity for $w_G$ recovers the basic anti-chiral amplitude, with no prescription yet for the divergent full periodization, a worldline path integral, or two matter insertions. Section 6.3 explains why the last question matters.

## 4. Theorem 3. The R2 density after the Jacobi rewrite

Now use BTV Eq. (6.6) first, as suggested in footnotes 36 and 37. To avoid confusing the base with the oscillator parameter $Q>1$, write $h=\hbar/8$ and $r=e^{-h}=q^{1/4}$. For $(a,b,c,d)=(1,0,2,1)$ the base in BTV Eq. (6.7) is $r^{-1}$. For the angle $z=\alpha_-$ set $u=-i\sqrt r\,e^{iz/2}$. Termwise reorganization gives

$$
 R_2(z)=-\frac1{\sqrt2}\left[
       \frac1{\theta(ru;r)}+\frac1{\theta(u/r;r)}
       +(z\to-z)\right].
$$

Here $R_2=\rho_{(+2,1)}^{\mathrm{R2}}$ and $\sqrt{-2}=i\sqrt2$. The theta identities $\theta(ru;r)=-u^{-1}\theta(u;r)$ and $\theta(r/u;r)=\theta(u;r)$ reduce this to

$$
 R_2(z)=\sqrt{2r}\sin(z/2)
        \left[\frac1{\theta(u;r)}-\frac1{\theta(-u;r)}\right].
$$

Indeed the two unreflected reciprocals sum to $-(u+r/u)/\theta(u;r)$, with $u+r/u=2\sqrt r\sin(z/2)$. The result is even and $2\pi$-periodic, since $z\mapsto z+2\pi$ exchanges the two theta denominators and reverses the sine.

### 4.1 Modular form and restricted agreement

The Jacobi triple product and Poisson summation give the exact identities

$$
 \theta(\pm u;r)
  =\frac{\sqrt{2\pi/h}}{(r;r)_\infty}\, S_\pm(z),\qquad
 S_\pm(z)=\sum_{m\in\mathbb Z}e^{-(z\pm\pi-4\pi m)^2/\hbar}.
$$

For example, $(r;r)_\infty\theta(u;r)$ is the Fourier series
$\sum_n e^{-hn^2/2}e^{in(z+\pi)/2}$. For fixed $0<\operatorname{Re}z<\pi$, $m=0$ dominates both sums. Relative to it the first competing term in $S_+$ has modulus $e^{-8\pi(\pi-\operatorname{Re}z)/\hbar}$. The remaining images in either sum are bounded at that order or smaller. Using

$$
 (r;r)_\infty\sqrt{h/(2\pi)}
   =e^{-\pi^2/(6h)+h/24}\,(\tilde r;\tilde r)_\infty,\qquad
 \tilde r=e^{-4\pi^2/h},
$$

and subtracting the two leading reciprocals gives

$$
 R_2(z)=-\sqrt2\,e^{-\pi^2/(3\hbar)-11\hbar/192}
       \rho_{(+2,1)}(z)
       \left[1+O\!\left(e^{-8\pi(\pi-|\operatorname{Re}z|)/\hbar}\right)\right]
$$

for fixed $0<|\operatorname{Re}z|<\pi$, extending by evenness. The estimate is for interior points. It is not uniform across $\operatorname{Re}z=\pi$.

The relative discrepancies of $R_2$ from this leading expression at $z=0.9\pi$ are $1.3864\times10^{-7}$ for $\hbar=0.5$ and $7.1572\times10^{-18}$ for $\hbar=0.2$. The first-image scale predicts both. Values that reach the working precision in `R2_analysis.convergence_0_to_pi` measure numerical roundoff.

### 4.2 Failure on the upper part of the physical interval

At $J=0$, $z=\alpha=2\pi\sqrt E$. For fixed $0<\alpha<2\pi$, the chiral factor has

$$
 \lim_{\hbar\downarrow0}\hbar\log|\rho_+(\alpha)|
   =2\pi\alpha-\alpha^2-\frac{2\pi^2}{3}.
$$

This follows from Section 1 and the same modular formula for $(q;q)_\infty$. By reflection $R_2(\alpha)=R_2(2\pi-\alpha)$. Hence

$$
 \lim_{\hbar\downarrow0}\hbar\log|\rho_+(\alpha)R_2(\alpha)|
   =\begin{cases}
    4\pi\alpha-\pi^2,&0<\alpha<\pi,\\
    7\pi^2-4\pi\alpha,&\pi<\alpha<2\pi .
   \end{cases}
$$

On $\pi<\alpha<2\pi$, or $1/4<E<1$, the leading log density **decreases** with area. The overall normalization cannot repair this. The following samples at $\hbar=0.01$ are from `R2_analysis.profile_hbar_0p01`.

| $\alpha/\pi$ | $\hbar\log\lvert\rho_+ R_2\rvert$ | Predicted R2 limit | Gravitational slope continued from below $\pi$, $4\pi\alpha-\pi^2$ |
|---:|---:|---:|---:|
| 0.10 | −5.9485 | −5.9218 | −5.9218 |
| 0.50 | 9.8731 | 9.8696 | 9.8696 |
| 0.99 | 29.2244 | 29.2140 | 29.2140 |
| 1.01 | 29.2244 | 29.2140 | 30.0036 |
| 1.25 | 19.7480 | 19.7392 | 39.4784 |
| 1.50 | 9.8731 | 9.8696 | 49.3480 |
| 1.90 | −5.9485 | −5.9218 | 65.1394 |

The last column aligns the constant on the lower interval.

**A normalization-independent check for both prescriptions.** Take $\alpha_1=\pi/2$ and $\alpha_2=3\pi/2$. Reflection gives equal paired densities at the two angles in both R1 and R2. The R2 value is nonzero because each real-angle factor $1-2r^{j+1/2}\sin(\alpha/2)+r^{2j+1}$ in $\theta(u;r)$ is positive and strictly smaller than its counterpart in $\theta(-u;r)$. In the basic gravitational product the ratio (second angle over first) is instead

$$
 \frac{\sinh^2(3\lambda)}{\sinh^2(\lambda)}
  =(3+4\sinh^2\lambda)^2>9,\qquad \lambda=\pi^2/\hbar>0 .
$$

The difference persists in the leading area term, since $\hbar$ times the logarithm of this ratio tends to $4\pi^2$. This compares the prescriptions with the unperiodized product in Section 1. The independent product evaluation in `verify_results.py` gives ratios $1,1$ and $2.26890\times10^9$ at $Q=2.5$ for R1, R2 and that product, respectively.

At the endpoint $\alpha=2\pi$ both $R_2$ and the basic $\rho_{(+2,1)}$ vanish by their sine factors. A floating-point logarithm of an approximate zero is not evidence for an endpoint discrepancy.

### 4.3 Poles and Fourier coefficients

The zeros of $\theta(u;r)$ are simple at $u=r^j$ for $j\in\mathbb Z$. The two denominators have disjoint zero sets. Their union gives simple poles of $R_2$ at

$$
 z=(2m+1)\pi+\frac{i\hbar}{4}(k+\tfrac12),\qquad m,k\in\mathbb Z .
$$

They become dense along the indicated vertical lines as $\hbar$ decreases. At any fixed $\hbar>0$ the function is meromorphic. At $z_p=\pi+ih$ we have $u=r$ and $r\theta'(r;r)=(r;r)_\infty^2$, so

$$
 |\operatorname{Res}_{z_p}R_2|=\frac{\sqrt2(1+r)}{(r;r)_\infty^2}.
$$

For $c_n=\pi^{-1}\int_0^\pi R_2(z)\cos(nz)\,dz$, shift the equivalent periodic integral of $R_2(z)e^{inz}$ up by $2ih$. Exactly one pole is crossed per period. Thus $|c_n|\sim|\operatorname{Res}_{z_p}R_2|e^{-nh}$ as $n\to+\infty$ at fixed $\hbar$. At $\hbar=1$ the residue magnitude is about $1.41133\times10^{10}$, and the scaled ratios $|c_n|e^{nh}/|\operatorname{Res}|$ at $n=12,20,30$ are approximately $0.95710,0.99399,0.99950$ using 128 midpoint panels on $[0,\pi]$.

In BTV Eq. (6.15) the trumpet is $\cos(\ell z/2)$, so mode $n$ corresponds to $\ell=\pm2n$. The formal cap coefficients contain $e^{+\hbar\ell^2/16}$ for $c=2,d=1$. They are not the ordinary decaying Fourier coefficients of this regularization. BTV Eq. (6.8) states a smoothness equation for an individual product. We draw no general exclusion from the shift behavior of a sum of such terms. The obstruction used here is the slope in Section 4.2, specific to R2.

## 5. Theorem 4. A conditional homogeneous-saddle test

For the translation-invariant ansatz of [Blommaert, Tietto and Verlinde, Eqs. (2.11)–(2.13)](https://arxiv.org/pdf/2509.18462), use

$$
 e^{g(\tau)/2}=\frac{b}{\sin(\theta-b\tau)},\qquad
 \tau=\frac{\tau_2-\tau_1}{2\beta_{\rm bil}}\in[-1/4,0],
 \qquad
 \cos(\theta+b/4)=0,\quad \beta_{\rm bil}=\frac b{\sin\theta}.
$$

Reversing the overall action leaves the stationary equations unchanged. It does not select a contour or a branch. In particular the bilocal length $\beta_{\rm bil}$ and the gravitational holonomies $\beta_\pm$ are different quantities.

BTV Eqs. (2.25), (2.42) and (2.43) impose $d\beta_\pm-c\alpha_\pm=\pm2\pi$. At $J=0$, test the specific identification $\theta_\pm=\alpha/2$, $b_\pm^{\rm saddle}=\beta_\pm$ for $(c,d)=(-2,1)$. The anti-chiral parameter is then $b=-2\pi-2\alpha$. The argument of the sine runs from $-\pi/2$ at $-1/4$ to $\alpha/2\in(0,\pi)$ at $0$. It has one simple zero,

$$
 \tau_*=-\frac{\alpha}{4(\pi+\alpha)},\qquad
 \frac{\tau_{12}^*}{\beta_{\rm bil}}=\frac{\alpha}{2(\pi+\alpha)} .
$$

Here $\beta_{\rm bil}=-(2\pi+2\alpha)/\sin(\alpha/2)<0$. The attempted normalized bilocal $e^{\Delta_-[g(\tau)-g(0)]}$ behaves locally as a constant times $(\tau-\tau_*)^{-2\Delta_-}$, singular for $\operatorname{Re}\Delta_->0$. This need not be a meromorphic pole for noninteger $2\Delta_-$. The fractional locations for $E=0.05,0.25,0.64,0.99$ are $0.15451,0.25000,0.30769,0.33277$, respectively (`gsigma_saddle.interior_poles`). This obstructs using this branch as a regular real Euclidean saddle.

For comparison, choosing $b=2\pi-2\alpha=2\pi v$ in both sectors, $v=1-2\sqrt E$, gives after continuation about the Euclidean midpoint and normalization there

$$
 C_{\rm sym}(t)=\cosh^{-2D}(\pi v t/\beta_{\rm bil}),\qquad D=\Delta_++\Delta_- .
$$

The scale in the cosh is $\pi v/\beta_{\rm bil}=\sin(\pi\sqrt E)/2$ where the length is nonzero. For $v<0$ the signed length is negative, and at $v=0$ the direct length vanishes. This formula by itself gives no positive-temperature interpretation on those branches. The unshifted bilocal is finite at coincidence, in contrast to the $1/\tau_{12}$ short-distance singularity of a **same-sided** free three-dimensional scalar. For an **antipodal** comparison, both functions are finite at zero. The principal-series propagator in Section 6.1 has real-time zeros for real $s\ne0$, which a single cosh power lacks.

Even if one puts $\beta_{\rm bil}=2\pi/\sqrt E$ by hand, takes $v\to1$ at fixed $u=\sqrt E\,t$ and identifies $D$ with the bulk dimension, the match is dimension-dependent. For $D=1/2$ both give $1/\cosh(u/2)$. For $D=1$ and $u=1.5$, the bulk gives $u/\sinh u=0.70446$ versus $\cosh^{-2}(u/2)=0.59659$ (`gsigma_saddle`). These examples test the chosen saddle dictionary only.

## 6. Theorem 5. The normalized R1 two-point kernel fails a probe test

Here the test is the spectral shape of a scalar correlator on one spin-zero $\mathrm{KL}(-2,1)$ saddle. We compare the matter kernel with the external state densities stripped off, normalized at zero frequency. This fixes a particular dictionary. A successful exact realization with this dictionary would have to reproduce the same probe limit. We do not calculate a fully periodized finite-$G$ correlator.

### 6.1 Independent bulk benchmark on the same geometry

**Geometry and choice of probe.** For $J=0$, BTV Eq. (2.27) gives

$$
 ds_E^2=d\chi^2+\alpha^2\sin^2\chi\,dx^2+4\pi^2\cos^2\chi\,dy^2,\qquad
 (x,y)\sim(x+1,y)\sim(x-2,y+1).
$$

The two translations generate the full integer lattice. Thus $d=1$ adds no further quotient to the spinless conical geometry. The $-4\pi$ shift of angular potential has trivial effect on this scalar. We make no identification of quantum amplitudes for different fillings on the basis of this metric alone. In Lorentzian static coordinates put $u=\sqrt E\,t$, $\tilde r=r/\sqrt E$, $\tilde\varphi=\sqrt E\,\varphi$. Then

$$
 ds^2=-(1-\tilde r^2)du^2+\frac{d\tilde r^2}{1-\tilde r^2}
           +\tilde r^2d\tilde\varphi^2,\qquad
 \tilde\varphi\sim\tilde\varphi+\alpha,\qquad \alpha=2\pi\sqrt E .
$$

Euclidean $iu$ has period $2\pi$. Consider a minimally coupled free scalar of mass $m^2=1+4s^2$, $s\in\mathbb R$, at $\tilde r=0$ with the regular Euclidean prescription and no additional interaction on the defect. Only the angular zero mode couples to a rotationally invariant source at the tip. Its radial and time equations are unchanged by the angular period. The factor $2\pi/\alpha$ from normalizing the angular delta function cancels in a normalized two-point function.

**Free calculation.** For the reference geometry with angular period $2\pi$, let $\ell$ be distance from the source. Away from $\ell=0$, the invariant equation is
$f''+2\cot\ell\,f'-m^2 f=0$. Thus $y=\sin\ell\,f$ obeys $y''-4s^2y=0$. Regularity at $\pi$ and $f(\pi)=1$ give

$$
 f(\ell)=\frac{\sinh(2s(\pi-\ell))}{2s\sin\ell},\qquad
 G_s(u)=f(\pi+iu)=\frac{\sin(2su)}{2s\sinh u}.
$$

Use the continuous limit at $s=0$. For $m^2=D(2-D)$, continuation gives $\sinh((1-D)u)/[(1-D)\sinh u]$. This is the **antipodal** convention $G_s(0)=1$. The same-sided Bunch–Davies function is the boundary value $G_s(u+i(\pi-\epsilon))$ for $\epsilon\downarrow0$, in agreement with [Kim et al., Eqs. (2.21) and (4.18)–(4.22)](https://arxiv.org/pdf/2612.04480).

Write $\alpha_{1,2}=\alpha\mp\hbar\tilde\omega/2$. From Section 1,
$\Delta M=M_1-M_2=2\sqrt E\,\tilde\omega$. The transform with frequency $2\tilde\omega$ conjugate to $u$ is

$$
 \widehat G_s(\tilde\omega)=
 \int_{\mathbb R} e^{2i\tilde\omega u}G_s(u)\,du
 =\frac{\pi\sinh(2\pi s)}
 {4s\cosh(\pi(s+\tilde\omega))\cosh(\pi(s-\tilde\omega))}.
$$

One derivation uses $\int_0^\infty\sin(au)/\sinh u\,du=(\pi/2)\tanh(\pi a/2)$ on the two sine terms from the cosine transform. The imaginary time shift by $i(\pi-\epsilon)$ multiplies the spectrum by $e^{2\tilde\omega(\pi-\epsilon)}$. At $s=0.6,\tilde\omega=0.35$ we integrated the antipodal and shifted ($\epsilon=0.3$) functions directly at 35-digit precision. On $[-55,55]$ the relative discrepancies were $1.66\times10^{-25}$ and $2.13\times10^{-24}$, respectively. Extending the range to $[-80,80]$ reduced the larger discrepancy to $3.46\times10^{-35}$ (`sds3_ft_max_rel_err_cutoff_80`).

For the comparison below use the symmetric, unshifted ratio

$$
 B_s(x)=\frac{\widehat G_s(x)}{\widehat G_s(0)}
       =\frac{\cosh^2(\pi s)}{\cosh(\pi(s+x))\cosh(\pi(s-x))}.
$$

It decays as $4\cosh^2(\pi s)e^{-2\pi|x|}$. Euler reflection gives

$$
 \prod_{\sigma,\eta=\pm1}\Gamma(\tfrac12+i\sigma s+i\eta x)
 =\frac{\pi^2}{\cosh(\pi(s+x))\cosh(\pi(s-x))}.
$$

**Supplementary Virasoro vertex check.** To isolate the direct vertex in the proposed comparison, take the $C_0$ of [Collier, Eberhardt and Zhang, Eqs. (2.17)–(2.19)](https://arxiv.org/pdf/2304.13650), analytically continued to $b=b_+=e^{i\pi/4}\mathsf b$, $b_-=\bar b$, $\hbar=4\pi\mathsf b^2$. Put

$$
 P_j=\frac{i\alpha_j}{4\pi b},\qquad P_0=\frac{i\alpha}{4\pi b},
 \qquad P_m=sb+\frac{i}{2b},\qquad
 V=\left|\frac{C_0^{(b)}(P_1,P_2,P_m)}
                 {C_0^{(b)}(P_0,P_0,P_m)}\right|^2.
$$

This uses the conjugate momenta in the other sector. $V$ tests the normalized product of two three-point factors. It is conditional on this choice of vertex and omits the sewing of the full two-point amplitude. In particular, no sum over $\alpha_j+4\pi n_j$ or absolute normalization follows from it.

At $\alpha=1.5$, $s=0.6$ the following values approach the free result as $\mathsf b$ decreases. Rows are labeled by $w=\sqrt E\,\tilde\omega$ (`vtft_C0_convergence`). The last column compares the smallest displayed $\mathsf b$ with $B_s$.

| $w$ | $\tilde\omega$ | $V(0.45)$ | $V(0.32)$ | $V(0.22)$ | $B_s$ | Relative difference |
|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 0.4189 | 0.81272 | 0.79673 | 0.79253 | 0.79132 | 0.00152 |
| 0.25 | 1.0472 | 0.07046 | 0.06204 | 0.06001 | 0.05944 | 0.00955 |

For reproducibility, let $B=b+b^{-1}$, $f_b=\log\Gamma_b$, $\epsilon=ib\tilde\omega$, and $D_\epsilon f(z)=f(z+\epsilon)+f(z-\epsilon)-2f(z)$. In the ratio all numerator terms depending on $P_1+P_2$ and the $P_m$ denominator cancel, leaving

$$
 \log V=2\operatorname{Re}\sum_{\sigma=\pm1}
 \big[D_\epsilon f_b(B/2+\sigma iP_m)-D_\epsilon f_b(B+2\sigma iP_0)\big].
$$

The code moves all arguments into the right half-plane by the $b$ shift of Eq. (2.18) in the cited paper and combines the integrals of Eq. (2.19) before quadrature. Their polynomial subtraction terms cancel. Changing from three shifts and 22 decimal digits to five shifts and 32 digits changes these ratios by less than $6\times10^{-22}$ relatively. This numerical stability check is separate from the finite-$\mathsf b$ differences in the table and from the free-field calculation used in the tail test.

### 6.2 Exact R1 matter kernel and its domain

An ordinary DSSYK matter chord with crossing weight $q^{\Delta_+}$ gives the diagonal insertion $q^{\Delta_+\hat n_+}$ on chord states. This represents the contracted pair of matter insertions, with eigenvalue one in the vacuum. See [Berkooz et al., Section 3 and Eq. (C.5)](https://arxiv.org/pdf/1811.02584). With $\theta_j=\alpha_{j+}/2$ and vacuum spectral measure $(q,e^{\pm 2i\theta_j};q)_\infty\,d\theta_j/(2\pi)$, the kernel with the measures removed is

$$
 G_{\Delta_+}(\alpha_{1+},\alpha_{2+};q)
 =\frac{(q^{2\Delta_+};q)_\infty}
 {(q^{\Delta_+} e^{\frac i2(\pm\alpha_{1+}\pm\alpha_{2+})};q)_\infty}.
$$

We start with $\operatorname{Re}\Delta_+>0$. Take the anti-chiral diagonal insertion $t^{\hat n_-}$, $t=Q^{\Delta_-}=q^{-\Delta_-}$, with the same vacuum normalization. R1 applies the product rule of Section 1 to the resulting formal $Q$ kernel,

$$
 G_{\Delta_-}^{\mathrm{R1}}(\alpha_{1-},\alpha_{2-};q)
 =\frac{(q^{1-\Delta_-}e^{\frac i2(\pm\alpha_{1-}\pm\alpha_{2-})};q)_\infty}
 {(q^{1-2\Delta_-};q)_\infty}.
$$

For the pair we use the tensor product insertion $q^{\Delta_+\hat n_+}\otimes Q^{\Delta_-\hat n_-}$, with the explicit spectral kernel

$$
 G^{\mathrm{R1}}_{\Delta_+,\Delta_-}(\alpha_1,\alpha_2)
 =\frac{(q^{2\Delta_+};q)_\infty}{(q^{1-2\Delta_-};q)_\infty}
 \frac{(q^{1-\Delta_-}e^{\frac i2(\pm\alpha_{1-}\pm\alpha_{2-})};q)_\infty}
      {(q^{\Delta_+}e^{\frac i2(\pm\alpha_{1+}\pm\alpha_{2+})};q)_\infty}.
$$

To check the anti-chiral prescription, let $\alpha_{j-}=\pi+2i\xi_j$, $X_j=2\sinh\xi_j$. Section 3.1 fixes
$\langle p_n^2\rangle=(Q-1)^n[n]_Q!=q^{-n(n+1)/2}(q;q)_n$ for either normalized measure. The $q^{-1}$-Hermite Mehler formula ([Berg and Ismail, Eqs. (5.8)–(5.9)](https://arxiv.org/pdf/math/9405213)) gives

$$
 \begin{aligned}
 K_t(\xi_1,\xi_2)
 &=\sum_{n\ge0}\frac{t^n q^{n(n+1)/2}}{(q;q)_n}\,p_n(X_1)p_n(X_2)\\
 &=\frac{(-tq e^{\pm(\xi_1+\xi_2)},tq e^{\pm(\xi_1-\xi_2)};q)_\infty}
              {(t^2q;q)_\infty}\\
 &=G_{\Delta_-}^{\mathrm{R1}}(\pi+2i\xi_1,\pi+2i\xi_2;q).
 \end{aligned}
$$

The pointwise series holds for $|t|<q^{-1/2}$, i.e. $\operatorname{Re}\Delta_-<1/2$. The number operator insertion $t^{\hat n_-}$ is bounded only for $|t|\le1$. Beyond the series domain the expression used here is the meromorphic product. In particular at $\Delta_-=1/2$ its denominator has a simple zero, giving a pole for generic angles. The principal-series and $\Delta_-=0.7$ examples below use the product prescription, without assuming a convergent trace for an unbounded insertion.

For $q=0.35$, $(\xi_1,\xi_2)=(0.4,-0.25)$, $\Delta_-=-0.4$, the discrepancies of the sums through $n=N$ relative to the product are $1.90\times10^{-5}$, $1.50\times10^{-9}$ and $9.34\times10^{-18}$ at $N=10,20,40$, respectively. At $N=80$ the discrepancy is $3.60\times10^{-34}$ at 55-digit working precision (`poisson_kernel_conv`). This is a check of the polynomial kernel, independent of any prescription for gluing its continuations.

### 6.3 The R1 mismatch and its limits

Set $J=0$, so $\alpha_{j+}=\alpha_{j-}=\alpha_j$. Keep $0<\alpha<2\pi$, $\tilde\omega$ and the weights fixed and take
$\alpha_{1,2}=\alpha\mp\hbar\tilde\omega/2$.
For the ratio to the equal-angle value, all angle-independent factors and both factors involving the sum of the angles cancel. The remaining phases are $e^{\pm i(\alpha_1-\alpha_2)/2}=q^{\pm i\tilde\omega}$. Write

$$
 F_q(d,x)=\frac{\Gamma_q(d+ix)\Gamma_q(d-ix)}{\Gamma_q(d)^2},
 \qquad
 \Gamma_q(z)=\frac{(1-q)^{1-z}(q;q)_\infty}{(q^z;q)_\infty},
$$

and denote by $F$ the same expression with ordinary gamma functions. Direct substitution gives

$$
 \frac{G^{\mathrm{R1}}_{\Delta_+,\Delta_-}(\alpha_1,\alpha_2)}
      {G^{\mathrm{R1}}_{\Delta_+,\Delta_-}(\alpha,\alpha)}
 =\frac{F_q(\Delta_+,\tilde\omega)}
        {F_q(1-\Delta_-,\tilde\omega)}
 \ \xrightarrow{\hbar\downarrow0}\
 R(\tilde\omega):=
 \frac{F(\Delta_+,\tilde\omega)}
      {F(1-\Delta_-,\tilde\omega)} .
$$

Here $\Gamma_q\to\Gamma$ as $q\uparrow1$ away from poles ([DLMF 5.18.10](https://dlmf.nist.gov/5.18.E10)). We compare well-defined, nonzero equal-angle normalizations and regular frequencies. The formula extends meromorphically after cancellation. An example at a pole of the raw kernel refers only to the resulting normalized limit. A singular bare vertex does not acquire a physical definition by this operation.

As a check of the cancellation at finite $q$, we evaluated both the full products and the $q$-gamma ratio with $q=0.4$, $\tilde\omega=0.35$, $\Delta_+=0.65+0.2i$ and $\Delta_-=0.3-0.25i$. The maximum relative discrepancy at $\alpha=1.5,4.5$ was $4.59\times10^{-41}$ in the 40-digit run (`qgamma_identity_max_rel_err`).

**Tail test.** For fixed complex $d$, [Stirling’s formula](https://dlmf.nist.gov/5.11.E9) gives

$$
 |\Gamma(d+ix)\Gamma(d-ix)|\sim 2\pi |x|^{2\operatorname{Re}d-1}e^{-\pi |x|}
 \quad(x\in\mathbb R,\ |x|\to\infty).
$$

The exponential factors in $R$ cancel, giving

$$
 |R(x)|\sim
 \left|\frac{\Gamma(1-\Delta_-)}{\Gamma(\Delta_+)}\right|^2
 |x|^{2\operatorname{Re}(\Delta_++\Delta_--1)} .
$$

Whenever this prefactor is finite and nonzero, no fixed choice of such weights reproduces the $e^{-2\pi|x|}$ tail in Section 6.1. This is a statement about the **limiting functions**, taking $\hbar\downarrow0$ first and then $|x|\to\infty$. It does not presume a uniform high-frequency limit at finite $G$.

For $\Delta_+=\Delta_-=\tfrac12+is$ one has $|R|=1$ at real frequency. For conjugate weights $\Delta_+=\overline{\Delta_-}=\tfrac12+is$ one has $R=1$. Both statements already hold for the normalized $q$ ratios. For equal real weights in $(0,1)$ the power is $4\Delta_+-2$. At $\Delta_\pm=1/2$ the cancelled ratio is $1$, subject to the bare pole described in Section 6.2. Using the bounded anti-chiral insertion $Q^{-\Delta_-\hat n_-}$ for $\operatorname{Re}\Delta_->0$ replaces $1-\Delta_-$ by $1+\Delta_-$, again yielding an algebraic tail.

As a control, two ordinary $q$ kernels with conjugate weights have probe limit
$F(\tfrac12+is,x)F(\tfrac12-is,x)=B_s(x)$, where $B_s$ is the normalized bulk spectrum. For $\alpha=1.5$, $s=0.6$ and $x=0.4$, the last two columns below use $\Delta_\pm=0.7$. The other columns use the principal-series weights just specified. See `pair_compare_wt_0p4_sm_0p6` in `results.json`.

| $\hbar$ | Both bases $q$, conjugate | R1 modulus, equal | R1 modulus, conjugate | R1, real | R1, real bounded |
|---:|---:|---:|---:|---:|---:|
| 0.20 | 0.826351 | 1 | 1 | 2.204688 | 0.753947 |
| 0.10 | 0.819766 | 1 | 1 | 2.204776 | 0.753871 |
| 0.05 | 0.816494 | 1 | 1 | 2.204798 | 0.753852 |
| 0.02 | 0.814537 | 1 | 1 | 2.204804 | 0.753847 |
| Limit | 0.813235 | 1 | 1 | 2.204805 | 0.753846 |

**Two-point scope for $w_G$.** The polynomial Poisson kernel $K_t$ of Section 6.2 on the real $\xi$ line uses only the recurrence and the norms. Replacing the integrating measure by $w_G\,d\xi/Z_G$ while explicitly retaining the same one-branch kernel, analytic continuation and normalization would leave the ratio above unchanged. This conditional observation does not define the correlator for the **two-image** density in Section 3.3. Indeed $\xi_B=\xi_A-i\pi$, or $\pi+2i\xi_B=a+2\pi$. This sends $X\mapsto-X$, so $p_n\mapsto(-1)^n p_n$. Continuing one endpoint to the other image changes $K_t$ to $K_{-t}$, whereas changing both leaves $K_t$ unchanged. For example, at $q=0.35$, $\Delta_-=-0.4$, $(\alpha_1,\alpha_2)=(1.1,0.7)$ the sums through $n=100$ give $K_{AA}=0.395514$ and $K_{AB}=3.811821$ (`image_kernel_parity`). Here the subscripts specify which image is used at each endpoint.

A joint continuation can therefore involve mixed terms that the one-variable density does not specify. One must give the matter matrix elements between images, their relative weights and the normalization of the resulting two-point function. **The two-point comparison for that prescription remains open.** Theorem 5 establishes a mismatch only for the R1 kernel tested here. We have not derived an R2 matter kernel either.

**What the sign of the action tells us.** The particular theta modification

$$
 \frac{G_{\Delta}^{\mathrm{R1}}(\alpha_1,\alpha_2;q)
       (q^{1-2\Delta},q^{2\Delta};q)_\infty}
      {\prod_{\sigma_1,\sigma_2=\pm 1}
        \theta(q^{1-\Delta}e^{i(\sigma_1\alpha_1+\sigma_2\alpha_2)/2};q)}
   =G_{\Delta}(\alpha_1,\alpha_2;q)
$$

is an algebraic cancellation by the definition of $\theta$ (`theta_tautology_rel_err`). It identifies this specific modification with the ordinary kernel. It does not classify possible regularizations.

In the conjugate Virasoro vertex of Section 6.1, $b_-=\overline{b_+}$ gives the convergent base $e^{-2\pi i b_-^2}=\bar q=q$, while $e^{2\pi i b_-^2}=Q$. The basic gravitational densities also admit a description with $c=-2$ and $+2$ in the two chiralities. These facts are compatible with more than one description of the sign change. In particular Section 3.3 realizes the anti-chiral density using a measure with the $Q=q^{-1}$ oscillator moments. Neither the base used to write a convergent product nor the failed R1 comparison determines whether an opposite-action theory can implement $q\mapsto q^{-1}$ for matter.

## 7. Reproduction

Run these commands in the folder containing `verify_kl21.py`, with Python 3 and `mpmath` 1.3.0. No input data, network access or external libraries beyond `mpmath` are needed.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify_kl21.py --review
python3 verify_kl21.py
python3 verify_results.py
```

The first Python command prints the review checks as JSON and leaves the files unchanged. The second Python command regenerates `results.json` alongside the script. The last command uses only the Python standard library. It enumerates the chord pairings through degree eight, checks the moment polynomial coefficient by coefficient, and independently tests the hopping trace, reflected angles and principal-series example against the stated formulas. `result.json` records the scope of the claim separately. The code compares the weights independently with a rational recurrence, checks the two-image formula against the chiral wavefunction, and tests the nilpotent hopping matrix. The full run also includes the independent 70-digit integration and evaluates the density products, saddle locations, scalar transforms, Virasoro vertex and matter kernels. Relative discrepancies mean $\lvert{\rm computed}/{\rm reference}-1\rvert$ and are formed before conversion to ordinary JSON numbers. The displayed exact identities and scope restrictions rely on the arguments above, independently of agreement at sample points.

## 8. Relation to earlier work

The target is the opposite-action proposal and open probe question of [BTV, Section 6.1](https://arxiv.org/pdf/2606.26241v2), including the limited range of the density match discussed there. The formal product rule has its precedent in [Dimofte, Gaiotto and Gukov, Eq. (2.25) and Section 3.1](https://arxiv.org/pdf/1112.5179). The probe dictionary in [Marini, Qi and Verlinde, Section 5](https://arxiv.org/pdf/2604.21014) treats a different near-de Sitter setup. It does not supply the finite-$G$ $\mathrm{KL}(-2,1)$ comparison left open here. The other sources are linked at the equations where they enter.
