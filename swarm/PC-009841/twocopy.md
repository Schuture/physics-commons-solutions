# The two-copy calculation

**Proved, with one exact polynomial sign check** in [certificate.py](certificate.py). The argument is for sequences. Let $n$ be even, $k/m\to\alpha>0$, $n/m\to\rho>0$ and $h/m\to\rho/(1+\rho)$, where $h$ is the number of clicked modes. Use $D_l(a)=\binom{a+l-1}l$, with $D_{-1}=0$. Let $S$ be any fixed set of $h$ modes. Let $P_{U,n}(S)$ denote the conditional probability of this **exact support** at total $n$ and put
\[
 L_{n,S}(U)=D_n(m) P_{U,n}(S)/\binom{n-1}{h-1}.
\]
Write
\[
 A=\rho(1+\rho/\alpha),\qquad B=\rho(1+\rho),\qquad C=\rho(2+\rho).
\]
We will show, if $\alpha(3+\rho)>2$, that
\[
 \lim\mathbb E_U L_{n,S}^2=
 \frac B C \left[1-2A(1/B-1/C)\right]^{-1/2}. \tag{1}
\]
The limit in (1) concerns typical sectors, with no restriction on the locations of the clicks. This is sufficient for the full law. All $o(1)$ estimates along **every** such sequence are uniform over windows whose relative widths go to zero, by subsequence selection.

## 1. Three spin distributions

Set $\mathcal H=\operatorname{Sym}^n\mathbb C^m$ and $D=D_n(m)$. Consider three trace-one operators on $\mathcal H$.

* $I$ denotes the pure input projector onto the normalized vector proportional to $(\sum_{i\le k}(a_i^\dagger)^2)^{n/2}|0\rangle$.
* $F$ is the identity divided by $D$.
* $M$ is the diagonal projector onto occupations with support $S$, divided by $\binom{n-1}{h-1}$.

For clarity $I$ here denotes the **input**. The decomposition of $\mathcal H^{\otimes 2}$ under the same unitary on both factors is multiplicity free with highest weights $(n+J,n-J)$, $0\le J\le n$. This is the two-copy twirl used, for example, in [Kolarovszki et al., (21), (26), (29)](https://arxiv.org/pdf/2604.15258). To see also the spin labels, regard the copies as two colors of bosons. In $\operatorname{Sym}^{2n}(\mathbb C^m\otimes\mathbb C^2)$ the joint decomposition is $\bigoplus_{\lambda}\mathbb S_\lambda\mathbb C^m\otimes\mathbb S_\lambda\mathbb C^2$ over two-row partitions. This follows by applying Schur–Weyl duality to each tensor power, then taking common permutation invariants, which pair two identical symmetric-group irreducibles once. The second Schur module is $\det^{n-J}\otimes\operatorname{Sym}^{2J}$, of spin $J$. Equal color populations pick out its one-dimensional magnetic weight zero. Write $Q_J$ for the corresponding projector in $\mathcal H^{\otimes2}$ and $p_T(J)=\operatorname{tr}(T^{\otimes2}Q_J)$ for $T=I,F,M$. Haar averaging in each irrep gives
\[
 \mathbb E_U L_{n,S}^2 = \sum_{J=0}^n p_I(J)\frac{p_M(J)}{p_F(J)},\qquad
 p_F(J)=\frac{D_{n+J}(m)D_{n-J}(m)}{D^2}
 \frac{(2J+1)(m-1)}{(n+J+1)(m+n-J-1)}. \tag{2}
\]
Indeed $L_{n,S}=D\,\operatorname{tr}(M U^{\otimes n} I (U^\dagger)^{\otimes n})$, and the dimension in $p_F$ is the difference of the color-weight $J$ and $J+1$ dimensions, by counting one copy of each spin $\ge J$ at weight $J$.

On the colors use $R(z)=\exp(z\sigma_x/2)$ where $\sigma_x$ exchanges colors, and let $\Gamma$ act on all bosons by tensor powers. The matrix coefficient at zero magnetic weight in spin $J$ is $P_J(\cosh z)$, the Legendre polynomial. In fact with $c=\cosh(z/2)$ and $d=\sinh(z/2)$ it is $\sum_{l=0}^J\binom Jl^2 c^{2(J-l)}d^{2l}$ by expanding two monomials, the Legendre formula. Define
\[
 f_T(\cosh z)=\operatorname{tr}(T^{\otimes2}\Gamma(R(z)))
 =\sum_J p_T(J)P_J(\cosh z).
\]
Operators on the equal-color sector are extended by zero. We use the elementary integral
\[
 P_J(\cosh z)=\pi^{-1}\int_0^\pi(\cosh z+\sinh z\cos u)^J\,du,
\]
obtained by taking the constant Fourier term of $(c+d e^{iu})^J(c+d e^{-iu})^J$. In particular for real $z\ge0$,
\[
 P_J(\cosh z)\ge c_0 e^{Jz}/\sqrt{1+J\min(z,1)} . \tag{3}
\]
Integrate near zero over a sufficiently small constant times the reciprocal square root in (3), using $1-\cos u\le u^2/2$.

## 2. The input

Let $s=n/2$ in this file, $b=k/2$, and $G_s=(b)_s/s!$ with rising factorials. Coefficient extraction gives
\[
 f_I(\cosh z)=\frac{[x^s y^s]}{G_s^2}
 \int_0^{2\pi}\!
 \big[(1-x)(1-y)-d^2(x(1+e^{-i\phi})+y(1+e^{i\phi}))\big]^{-b}\frac{d\phi}{2\pi}. \tag{4}
\]
For one mode and two colors take a pair exponential on the ket with symmetric matrix $\operatorname{diag}(xe^{-i\phi},y)$, and on the bra with $\operatorname{diag}(e^{i\phi},1)$. Such exponentials are $\exp(a^\dagger K (a^\dagger)^t/2)|0\rangle$ and their formal duals. Their overlap is $\det(1-HK)^{-1/2}$ for bra matrix $H$, by unitary congruence for the squared norm and polarization of each homogeneous coefficient in the symmetric matrix entries. The squared norm for diagonal $K$ follows by the binomial series. Conjugating the ket matrix by $R(z)$ and its transpose gives the bracket in (4). Take the product over $k$ modes. The two coefficients fix the ket pair counts, the phase fixes the first bra count, and the total fixes the other. At $z=0$ the coefficient is $G_s^2$.

**Central limit on the scale $\sqrt m$.** Under $p_I$, $J/\sqrt m\Rightarrow |N(0,A)|$. Here and below $N(0,A)$ has variance $A$. For every fixed $l$, take the coefficient of $(d^2)^l$ in (4). The term with $x^a y^{l-a}$ in the $l$th power of the linear form has phase average $\binom la^2$, by Vandermonde. Its remaining coefficient factors, apart from $(b)_l/l!$, are
\[
 \frac{[x^{s-a}] (1-x)^{-b-l}}{G_s}
 \frac{[y^{s-l+a}] (1-y)^{-b-l}}{G_s}
 \longrightarrow \frac{w^l}{(1-w)^{2l}},\qquad w=\rho/(\rho+\alpha).
\]
This follows by cancellation of factorials with fixed shifts. On the spin side $[u^l]P_J(1+2u)=(J+l)!/((J-l)!(l!)^2)$, taken as zero for $J<l$. Thus the expectations of $\prod_{i=0}^{l-1}(J(J+1)-i(i+1))/m^l$ tend to $(2l-1)!!\,A^l$. Induction gives the moments of $J(J+1)/m$ and the limit is determined by its moment generating function near zero, that of the square of a centered real Gaussian. This proves the assertion.

**Tails.** Define the entropy and its difference by
\[
 D(a,u)=(a+u)\log(a+u)-a\log a-u\log u,\qquad
 I_a(x)=2D(a,\rho)-D(a,\rho+x)-D(a,\rho-x),
\]
using $0\log 0=0$. Here $D$ with parentheses is distinct from the dimension $D_l$. For $J/m\to x\in[0,\rho]$,
\[
 \limsup m^{-1}\log p_I(J)\le-\tfrac12 I_\alpha(x),\qquad
 \lim m^{-1}\log p_F(J)=-I_1(x). \tag{5}
\]
The second follows by Stirling in (2). For the first, for real $z\ge0$ discard the phase constraint in (4), replacing both phases by one. This increases the coefficient by its nonnegative expansion in $d^2$. Bound at $x_{\rm var}=y_{\rm var}=t<e^{-z}$ to get
\[
 f_I(\cosh z)\le t^{-n}[(1-te^z)(1-te^{-z})]^{-k/2}/G_s^2.
\]
Use (3). The parameters $t e^{\pm z}$ can be optimized independently subject to the larger being first, their optimal values being $(\rho\pm x)/(\alpha+\rho\pm x)$. Limits of interior choices suffice for endpoints. Since $2\log G_s/m\to D(\alpha,\rho)$ this proves (5).

For every small $\eta>0$ there are $c,C_0>0$ such that for $\sqrt m\le u\le c m$,
\[
 \Pr_{p_I}(J\ge u)\le C_0(1+u/\sqrt m)\exp[-(1/(2A)-\eta)u^2/m]. \tag{6}
\]
To avoid a polynomial loss in (6), use $w_m=n/(n+k)$ at both variables after discarding the phases. The bivariate series of one mode is $[(1-x)(1-y)-2d^2(x+y)]^{-1/2}$. Its nonnegative coefficients tilted by $w_m$ in both variables and normalized define a lattice law. For all small real $z$ the masses at $(0,0),(1,0),(0,1)$ are uniformly bounded below. The maximum point mass for $k$ independent copies is $O(1/k)$ by Fourier inversion, since those three atoms bound the characteristic function in modulus by $\exp(-c_1|\theta|^2)$ on $[-\pi,\pi]^2$ (square the modulus and pair the atoms). At $z=0$ the point $(s,s)$ has probability $\asymp 1/k$ by Stirling. Consequently
\[
 f_I(\cosh z)\le O(1)
 \left[\frac{(1-w_m)^2}{1-2w_m\cosh z+w_m^2}\right]^{k/2}
 \le O(1)\exp\big(m((A+o(1))z^2/2+O(z^4))\big).
\]
Use $z=u/(Am)$ in (3), whose lower bound up to a constant is increasing in $J$, and reduce $c$ to get (6).

## 3. The mask, including intermediate deviations

For site occupations $a,b>0$ let $d_{ab}(z)$ be the diagonal matrix element of $\Gamma(R(z))$ there. Then
\[
 d_{ab}(z)=\sum_l\binom al\binom bl c^{a+b-2l}d^{2l},\qquad
 f_M(\cosh z)=\mathbb E\prod_{i=1}^h d_{a_i b_i}(z), \tag{7}
\]
where $a,b$ in the expectation are independent uniform positive compositions of $n$ into $h$ parts. The one-site equal-variable generating function is
\[
 H(t,z)=\sum_{a,b\ge1} t^{a+b} d_{ab}(z)
 =\frac1{(1-te^{z/2})(1-te^{-z/2})}-\frac2{1-t\cosh(z/2)}+1. \tag{8}
\]
This follows by taking the trace over both colors in the eigenbasis of $R$, subtracting the two axes and restoring the origin. For $z\ge0$ take $0<t<e^{-z/2}$.

Here are the estimates we need.
\[
\begin{split}
 &\frac{m\,p_M(J)}{2J+1}\longrightarrow C^{-1}e^{-v^2/C},\qquad
 \frac{m\,p_F(J)}{2J+1}\longrightarrow B^{-1}e^{-v^2/B}
                   &&(J/\sqrt m\to v<\infty), \tag{9}\\
 &\frac{p_M(J)}{p_F(J)}\le K_\eta\exp[(1/B-1/C+\eta)J^2/m]
                   &&(\sqrt m\le J\le c_\eta m). \tag{10}
\end{split}
\]
For $p_F$, the ratio of dimensions in (2) equals
\[
 \prod_{l=1}^J\frac{(m+n+l-1)(n-l+1)}{(n+l)(m+n-l)} .
\]
Its logarithm for $J\le c_\eta m$ is $-J^2/(mB)+o(1)J^2/m+O(J^3/m^2)$ by expanding about $n,m+n$. The other factor in (2) is comparable to $(2J+1)/m$ and has the stated central asymptotic.

For $p_M$, we first give a uniform bound in a complex strip. For $0\le\sigma\le c_2$ small and $|\theta|\le\pi$,
\[
 |f_M(\cosh(\sigma+i\theta))|
 \le K \exp\{m[(C+o(1))\sigma^2/4+O(\sigma^4)]-c_3 m\theta^2\}. \tag{11}
\]
Indeed, each site matrix element is a moment generating function with positive weights, by diagonalizing the Hermitian generator. For $(a,b)=(1,2)$ it is $(3\cosh(3z/2)+\cosh(z/2))/4$. Thus its modulus at $\sigma+i\theta$ is at most its value at $\sigma$ times $e^{-c_4\theta^2}$, by the two consecutive atoms argument. All other moduli are at most the corresponding value at $\sigma$.

Use in (7) the independent site law proportional to $t_m^{a+b}d_{ab}(\sigma)$, with $t_m=1-h/n$. It has the three atoms $(1,1),(1,2),(2,1)$ uniformly positive and a uniform exponential tail. The probability of the two prescribed sums is $O(1/m)$ by Fourier inversion as before. Except on an event of probability $e^{-\Omega(m)}$ there are at least $c_5 m$ sites of type $(1,2)$, by a binomial tail bound. At $\sigma=0$ the two sums are at their means and have joint probability $\asymp 1/m$ by Stirling. Consequently the modulus in (11) is at most $K e^{-c_3m\theta^2}[H(t_m,\sigma)/H(t_m,0)]^h$, absorbing $m e^{-\Omega(m)}$ by taking $c_3$ small. Now $d''_{ab}(0)=(a+b+2ab)/4$. At zero the site law is two independent positive geometrics of mean $n/h$. This gives the indicated quadratic coefficient and the fourth-order remainder is uniform by (8).

For fixed real $u$, $f_M(\cos(u/\sqrt m))\to e^{-Cu^2/4}$. Here are details justifying the conditioning. At $\sigma=0$ with probability tending to one even conditional on the sums, all site occupations are $O(\log m)$ by the uniform exponential tails and the $O(m)$ cost of conditioning. Also $\sum a_i b_i=n^2/h+o_P(m)$ by the fourth centered moment bound $O(m^2)$ for an independent sum, followed by the same conditioning. The logarithm of each factor in (7) at $iu/\sqrt m$ equals $-u^2(a_i+b_i+2a_i b_i)/(8m)+O_u((a_i+b_i)^4/m^2)$ on this event, since its generator has norm at most $(a_i+b_i)/2$ and the function is even. The product is bounded by one everywhere. Using Legendre inversion,
\[
 \frac{m p_M(J)}{2J+1}=\frac m2\int_0^\pi f_M(\cos\theta)P_J(\cos\theta)\sin\theta\,d\theta .
\]
By the integral in Section 1, $|P_J(\cos\theta)|\le1$ and $P_J(\cos(u/\sqrt m))\to\pi^{-1}\int_0^\pi e^{ivu\cos w}dw$. Apply (11) and dominated convergence. The resulting radial Gaussian Fourier integral in two dimensions is $C^{-1}e^{-v^2/C}$, proving (9).

To keep the prefactor in (10), let
\[
 Q^*_J(w)=\tfrac12\int_{-1}^1 \frac{P_J(t)}{w-t}\,dt .
\]
For $s=\sigma+i\theta,\ \sigma>0$ we have
\[
 |Q^*_J(\cosh s)|\le
 \frac{K e^{-(J+1)\sigma}}{\sqrt{J+1}\sqrt{1-e^{-2\sigma}}}.
\]
For completeness, expanding at infinity and solving the Legendre equation gives
\[
 Q^*_J(\cosh s)=
 \frac{\sqrt\pi\,J!}{\Gamma(J+3/2)}
 e^{-(J+1)s}\sum_{l\ge0}
 \frac{(1/2)_l(J+1)_l}{l!(J+3/2)_l} e^{-2ls}.
\]
Indeed, the Cauchy integral solves $((1-w^2)y')'+J(J+1)y=0$ by transferring the differential operator on the kernel to $t$ and integrating by parts. Its first nonzero term in $w^{-1}$ is $2^J(J!)^2 w^{-J-1}/(2J+1)!$ by Rodrigues integration. In the $s$ variable the equation is $y''+\coth(s)y'-J(J+1)y=0$. Substitution gives the displayed successive coefficient ratio $(l+1/2)(J+1+l)/((l+1)(J+3/2+l))$. The series converges for $\sigma>0$ and gives the bound by the binomial series and Stirling.

By Cauchy's formula,
\[
 p_M(J)=\frac{2J+1}{2\pi i}\oint f_M(w)Q^*_J(w)\,dw
\]
around the ellipse $w=\cosh(\sigma+i\theta)$, $-\pi\le\theta\le\pi$. Use $|dw|\le K(\sigma+|\theta|)d\theta$ and (11). For $\sqrt m\le J\le c_\eta m$ set $\sigma=2J/(Cm)$. The prefactor apart from $2J+1$ is bounded by
\[
 K\,\frac{\sigma/\sqrt m+1/m}{\sqrt{(J+1)\sigma}}=O(1/m).
\]
The exponent is at most $-(1/C-\eta/3)J^2/m$ for $c_\eta$ sufficiently small and $m$ large. Combining with the lower bound for $p_F$ proves (10).

## 4. Large deviations of the mask spin

Put $p=\rho/(1+\rho)$ in this section. If $J/m\to x\in[0,\rho]$, (3), (7), nonnegative coefficient bounding in (8) and Stirling applied to $\binom{n-1}{h-1}$ give
\[
 \limsup m^{-1}\log p_M(J)\le -I_M(x),\qquad
 I_M(x)=\sup_{z\ge0}\{xz-g(z)\},
\]
\[
 g(z)=\inf_{0<t<e^{-z/2}}\{p\log H(t,z)-2\rho\log t-2pD(1,\rho)\}. \tag{12}
\]
We prove the key comparison
\[
 I_M(x)+\tfrac12 I_\alpha(x)>I_1(x)
       \quad(0<x\le\rho,\ \alpha\ge 2/(3+\rho)). \tag{13}
\]

The optimizing $t$ is unique and interior. The site sum $a+b$ has positive variance, and as $t$ increases its mean increases from $2$ to infinity. Introduce
\[
 N=\tfrac12\partial_{\log t}\log H,\qquad X=\partial_z\log H .
\]
At the optimum $N=1+\rho$. The log generating function is strictly convex with positive definite Hessian in $(\log t,z)$, since the joint support of the sum and the spin component spans the plane (already $(1,1)$ has more than one spin component). Thus $g$ is smooth and strictly convex with positive second derivative by the Schur complement. We have $g(0)=g'(0)=0$ and $g'(z)=pX$ increasing to $\rho$. For the last assertion, it is bounded above by $pN$, and $g(z)\ge \rho z-O(1)$ by retaining in $H$ the maximal spin-component terms of two fixed pairs $a,b\ge1$ with $a+b$ bracketing $2N$. Both terms have positive coefficients by expanding in the two eigenmodes of $\sigma_x$. Take a weighted geometric mean with mean total $2N$ to cancel the $\log t$ term. Therefore $I_M'(x)=z$ for $0<x<\rho$ at the unique $g'(z)=x$.

We have $I_a'(x)=2(\operatorname{atanh}(x/\rho)-\operatorname{atanh}(x/(\rho+a)))$, increasing in $a$. It suffices to take $\alpha=2/(3+\rho)$. Put $u=x/\rho=X/N$, $w=\rho/(\rho+\alpha)$. The desired derivative comparison is
\[
 z>\operatorname{atanh}u-2\operatorname{atanh}(pu)+\operatorname{atanh}(wu). \tag{14}
\]
All arguments of $\operatorname{atanh}$ are in $(0,1)$. To check it, set
\[
 H_0=\frac{t\cosh(z/2)}{1-t\cosh(z/2)},\quad
 E=\frac{t\sinh(z/2)}{1-t\cosh(z/2)} .
\]
Then $0<E<1,\ H_0>E$, $e^z=(H_0+E)/(H_0-E)$, and (8) becomes
\[
 H=\frac{H_0^2+(1+2H_0)E^2}{1-E^2},\quad
 2N=(1+H_0)(H_0\partial_{H_0}+E\partial_E)\log H,\quad
 2X=(E(1+H_0)\partial_{H_0}+(H_0+E^2)\partial_E)\log H.
\]
Use positive variables $b,y$ with $a=1+b,\ e=b,\ h_0=b+y,\ E=e/a,\ H_0=h_0/a$. Write
\[
\begin{aligned}
 c&=a h_0^2+(a+2h_0)e^2,\quad D_0=a c(a^2-e^2),\\
 T&=(a+h_0)((a h_0^2+(a+3h_0)e^2)(a^2-e^2)+e^2 c),\\
 V&=e(a h_0+e^2)((2a+3h_0)(a^2-e^2)+c).
\end{aligned}
\]
Thus $N=T/D_0,\ X=V/D_0$. Since $p=(N-1)/N$ and $w=(N-1)(N+2)/(N(N+1))$, exponentiating twice (14) and clearing positive denominators gives $W(+1)-W(-1)>0$, where
\[
 W(j)=(h_0+je)^2(T^2+j(T-D_0)V)^2(T-jV)
        (T^2(T+D_0)-j(T-D_0)(T+2D_0)V).
\]
**Computer-assisted exact check.** [certificate.py](certificate.py) differentiates the rational expression independently, verifies $T,V,D_0$ and expands this difference in $\mathbb Z[b,y]$. All 637 nonzero coefficients are positive. The [output](certificate.txt) gives the degree and checksums. This proves (14). Integration from zero proves (13) in the interior. At $\rho$ one can pass to the endpoint because $I_M$ is nondecreasing and $I_1-I_\alpha/2$ continuous, with a strictly positive gap already accumulated on any closed subinterval of the interior.

## 5. Recovering the second moment

For $\alpha(3+\rho)>2$,
\[
 1/B-1/C<1/(2A).
\]
By (5), (12) and (13), the contribution to (2) from $J\ge c m$ is exponentially small for each fixed $c>0$. Otherwise a subsequence of maximizing terms has $J/m\to x\in[c,\rho]$ violating the strict rate inequality. For $R\sqrt m\le J\le c m$ use (6) and (10) with $c$ and $\eta$ sufficiently small. Binning by $l\le J/\sqrt m<l+1$ bounds the contribution by a constant times
\[
 \sum_{l\ge\lfloor R\rfloor}(1+l)
 \exp\big(-(1/(2A)-\eta)l^2+(1/B-1/C+\eta)(l+1)^2\big),
\]
which tends to zero. On bounded scales (9) is uniform by subsequence selection, and Section 2 gives weak convergence. Taking $R\to\infty$ gives
\[
 \lim \mathbb E L_{n,S}^2=\frac B C\mathbb E\exp((1/B-1/C)Z^2),
 \qquad Z\sim N(0,A).
\]
This is (1). Even at and beyond the boundary, (9) and the input central limit imply divergence by keeping bounded scales and then sending $R$ to infinity. The separate cycle argument gives a stronger obstruction directly for clicks without even knowing $n$.

