# A sharp scalar obstruction for binary media and a test on short reciprocal vectors

**Theorem 52 (proved).** Use the mid-gap variables and normalized profile \(V\) of [NOTES.md](NOTES.md), in either three-dimensional problem. Let \(0<\delta\le1/2,\ Y=\log(2/\delta),\ 0<\eta\le1\), and \(e\) be an arbitrary unit vector. Define
\[
  E=\sum_{\substack{|q|\le 2+\eta\\q\notin \mathbb R e\ \cup\ e^\perp}} |v_q|,
            \qquad A=\sum_{0<|q|\le2+\eta}|v_q|.
\]
The sums are finite on every given lattice. We have
\[
  \begin{split}
  w_{\rm sc}&\le (3\cdot10^6+80/\eta)\delta^2+4\delta E,\\
  w_{\rm M}&\le (10^{2004}Y^2+80/\eta)\delta^2+4\delta E,\\
  w_{\rm sc},\,w_{\rm M}&\le 10^4(1+A)^2\delta^2/\eta .             \tag{L52}
  \end{split}
\]
Thus in particular **only the frequencies up to \(2+\eta\)** need be planar plus axial, or have bounded absolute sum. Every higher frequency is unrestricted. One can use a different axis for each profile and gap. The proof of the last line needs only Theorem 1. The first two use Theorems 22 and 23.

**Theorem 53 (proved).** In the scalar 3D problem let \(W_{\rm bin}\) be the supremum over gaps with \(V\) two-valued in \(\{-1,1\}\) and \(E=0\) for some axis at \(\eta=1\). Then
\[
       10^{-10}\delta^2/Y\ \le\ W_{\rm bin}(\delta)
                                \ \le\ (3\cdot10^6+80)\delta^2 .    \tag{L53}
\]
The lower examples have a cubic cell of side at most
\[
     2\cdot10^{13}M,\qquad M=\left\lceil6.4\cdot10^6\delta^{-2}
                                             \log(16/\delta)\right\rceil
\]
in mid-gap wavelengths. The positive phase in each of a stack of equal slabs is an interval centred on its midplane with **smoothly varying thickness** between \(1/4\) and \(3/4\) of the slab thickness. The slab thickness in mid-gap wavelengths is between \(10^{-9}/\sqrt Y\) and \(2\cdot10^{-8}/\sqrt Y\). The bounding graphs have slopes below \(1/10\). Both signs occur in every slab. Thus (L53) also holds if the lower class is restricted to this geometry.

**Theorem 54 (proved).** In either scalar dimension 2 or 3, for each \(0<\delta\le1/2\), the unrestricted \(W_d(\delta)\) equals the supremum over binary profiles made from smooth layers. More precisely any closed subinterval strictly inside a gap is avoided by such a binary medium, with positive spectral points on both sides. One can keep the lattice in the original coordinates and require all interfaces to be graphs over parallel planes with slopes smaller than any prescribed positive number. This result has **no bound from below on layer thickness**. It imposes no restriction on \(E\). [CUBIC.md](CUBIC.md) gives the Maxwell reduction to binary media by a different construction.

**Idea.** An exterior free correction controls the change of the operator after matching the low Fourier coefficients. For Maxwell one pays also for the longitudinal part in this correction. For scalar waves the cost decreases as the inverse square of the cutoff. One can realize the desired low coefficients exactly by varying a duty fraction in many parallel slabs. The widths are obtained from a contraction using a Fourier cutoff of bounded convolution norm. All arguments through §4 are **proved**.

## 1. A low-frequency comparison

For scalar let \(L=-\Delta\), for Maxwell let \(L=\operatorname{curl}^2\) on the full electric space. For real bounded \(U\) put
\[
 H_U=L-\lambda I-\lambda\delta U,\qquad
      d_U=\inf_{\|u\|=1}\|H_U u\|,\qquad k_U=\lambda\delta\|U\|_\infty ,
\]
using unit vectors in the free operator domain. Let \(P_R\) cut to \(|\xi|\le R\) in ordinary Fourier variables and, in Maxwell, to the transverse subspace there. Assume \(R^2>\lambda>0\). The inverse of \(L-\lambda I\) on the exterior \(I-P_R\) has norm at most \(\alpha=(R^2-\lambda)^{-1}\) in scalar and \(\alpha=\max((R^2-\lambda)^{-1},1/\lambda)\) in Maxwell. Denote by \(b_U\) the same infimum for the compression of \(H_U\) to the range of \(P_R\). Then
\[
 \begin{split}
        d_U&\le b_U+\alpha k_U^2,\\
        b_U&\le 2d_U+2\alpha k_U^2\qquad
                        \text{if }\alpha(d_U+k_U)\le 1/2 .          \tag{L54}
 \end{split}
\]
For the first inequality add the exterior inverse applied to \((I-P_R)\lambda\delta Uu\) to a low vector. This cancels its exterior residual, with added error at most \(\alpha k_U^2\), and increases or preserves its norm. For the other direction a full unit vector with residual norm \(d\) has exterior norm at most \(\alpha(d+k_U)\). Its low compression then has residual norm at most \(d+\alpha k_U(d+k_U)\) before normalization, and norm at least \(\sqrt{1-\alpha^2(d+k_U)^2}\) if the square root is real. Let \(d\to d_U\), proving (L54). Always \(d_U\le k_U\) by unit vectors with free spectral support shrinking to \(\lambda\). All estimates are on the whole space.

If \(1+\delta U=\rho_U\) has positive lower and finite upper bounds, write \(d'_U\) for the spectral distance at \(\lambda\) of \(\rho_U^{-1/2}L\rho_U^{-1/2}\). By the same change of vectors as (4) in NOTES,
\[
          (\operatorname*{ess\,inf}\rho_U)d'_U
                          \le d_U\le\|\rho_U\|_\infty d'_U.          \tag{L55}
\]
If \(\lambda\) is inside a gap of this operator at relative width \(w'\), we have \(d'_U\le \lambda w'/2\) by the symmetric interval of radius \(d'_U\) and monotonicity of relative width. Positive spectral points on both sides always exist here. Indeed if \(0<c\le\rho_U\le C\), take squared wave number \(2\lambda c C/(c+C)\), transverse in Maxwell. The trial quotient in (4) at energy \(\lambda\) is at most \(\lambda(C-c)/(C+c)\) by the pointwise bound for \(\big||k|^2/\rho_U-\lambda\big|\), with vanishing cutoff error. This gives a positive point in the corresponding closed interval about every \(\lambda>0\), hence points arbitrarily close to zero and arbitrarily large. Possible zero spectrum in Maxwell therefore does not affect (L55) at positive energies.

For profiles on the same cell, \(P_R(U-V)P_R\) depends only on Fourier coefficients at \(|q|\le2R\). Its norm is at most the sum of their absolute differences, by Fourier translation. For bounded measurable profiles one can first use trigonometric averages converging in cell \(L^2\), uniformly bounded, by convolution with products of the nonnegative mass-one kernels in §3 below. Multiplication then converges strongly by testing bounded functions of compact support and density. This proves the same assertion in that case. In particular the compressed infima differ by at most \(\lambda\delta\) times the sum.

## 2. The short reciprocal vectors

Set \(\lambda=1,\ R=1+\eta/2\), so \(\alpha\le1/\eta\). Work first with \(\delta\le\min(1/30000,\eta/100)\). Define
\[
                U=V_{\mathbb R e}+V_{e^\perp}-v_0 ,
\]
where the two terms project onto the indicated frequency spaces, including zero. Each has modulus at most 1. Indeed average translates in the perpendicular subspace over larger and larger cubes. This preserves the bound and gives convergence in cell \(L^2\) by the action on each character, then approximation by finite sums. The result is a function of the projected spatial coordinates and periodic there. To justify this also for irrational directions, the retained frequencies are a discrete subgroup of the indicated subspace, a lattice in their span. For example take a maximal independent set of them. Modulo its integral span only finitely many points of the discrete group occur in its bounded fundamental box. Thus all the retained frequencies lie in one fixed integer subdivision of that span's lattice, which can be extended along the missing dimensions. Pull back the corresponding Fourier series from its torus. Its \(L^2\) and essential bounds agree by averaging on characters or translating in the omitted directions. More directly one can take a basis of the retained subgroup, map the original torus by the corresponding character coordinates, and use uniform measure on that torus (its nontrivial Fourier coefficients vanish by independence of the basis). Consequently \(U\) is a sum of the required type and \(\|U\|_\infty\le3\). Only the mixed coefficients counted in \(E\) can contribute to the compressed difference. By (4) and (L54)
\[
             w\le4d_V\le 8d_U+76\delta^2/\eta+4\delta E .           \tag{L56}
\]

In the scalar case the proof of [EVOLUTION U.4](EVOLUTION.md) for \(U/3\) and contrast \(3\delta\) gives directly
\[
                   d_U\le 2(2\cdot10^4+2)(3\delta)^2 .
\]
In Maxwell write \(1+\delta U=(1-3\delta)(1+\gamma W)\) with \(W=(U+3)/6\) and \(\gamma=6\delta/(1-3\delta)\le7\delta\). Now \(0\le W\le1\). Constant multiplication of the density rescales all spectral points by one factor, preserving relative widths. Thus (L55) and [Theorem 23](SLABS.md) give \(d_U\le 10^{2000}(7\delta)^2 Y^2\), also true when 1 is in the spectrum. This proves the first two lines of (L52) by (L56). For \(\delta>1/30000\) use \(w\le4\delta\). If \(\delta>\eta/100\) but still small, one may use (L56) itself for \(\delta\le\eta/12\) since (L54) only needs \(6\delta/\eta\le1/2\) and \(3\delta<1\). Above \(\eta/12\), \(4\delta\le48\delta^2/\eta\).

For the last line take instead \(U\) equal to the whole finite Fourier sum through \(2+\eta\), and put \(a=1+A\). If \(\delta a>\eta/100\) use \(w\le4\delta\). Otherwise \(\|U\|_\infty\le a\), \(b_U=b_V\). In scalar apply Theorem 1 to \(U/a\) with contrast \(a\delta\). In Maxwell apply it to \((U+a)/(2a)\) with contrast \(2a\delta/(1-a\delta)\le3a\delta\), using a constant rescaling as above. Their absolute sums off the mean are at most 1 and \(1/2\) respectively. By (L55) in both cases \(d_U\le300a^2\delta^2\). The two lines of (L54) imply \(w\le8d_U+4(2a^2+1)\delta^2/\eta\), which suffices.

## 3. Exact binary realization of low Fourier coefficients

Use period coordinates \(y=(y_1,y')\) on the unit torus. First give a quantitative construction along \(y_1\). For any positive integer \(J\), take \(N\ge1000J\) an integer. Let \(u=u(y)\) be a real trigonometric polynomial of degree below \(2J\) in \(y_1\), with \(\|u\|_\infty\le3/8\). In the slab of width \(1/N\) about \(y_1=n/N\), use value \(+1\) for
\[
              |y_1-n/N|\le f_n(y')/(2N)
\]
and \(-1\) elsewhere, with periodic interpretation. We claim the \(N\) fractions can be chosen smooth between \(1/4\) and \(3/4\), so the **whole Fourier coefficient as a function of \(y'\)** at each \(|j|\le J\) equals that of \(u\). For each derivative in an ordinary real direction of the \(y'\) variables,
\[
       \max_n\|\partial f_n\|_\infty\le\|\partial u\|_\infty.        \tag{L57}
\]

At fixed \(y'\), denote by a hat the discrete Fourier transform with normalization \(1/N\). The layer coefficient at \(j\) is exactly
\[
              2\widehat f_j-\mathbf1_{j=0}
                +2\sum_{k\ge1}\frac{(-1)^k(\pi j/N)^{2k}}{(2k+1)!}
                                            \widehat{f^{2k+1}}_j    \tag{L58}
\]
by integrating over the intervals. Define \(w_j=\max(0,\min(1,2-|j|/J))\). On the discrete sequence let \(T_p\) multiply Fourier coefficients by \(w_j(j/(2J))^p\), supported on \(|j|<2J\). For positive even \(p\),
\[
                    \|T_p\|_{\infty\to\infty}\le100(p+1)^2 .       \tag{L59}
\]
Here are details. The sum of the absolute second differences of this multiplier extended by zero is at most \(10(p+1)^2/J\). For the continuous piecewise smooth function \(w(x)(x/(2J))^p\) interpolate \(w\) by the same tent with plateau. On the four intervals in \([-2J,2J]\) the absolute second derivative is at most \(p(p-1)/(4J^2)+p/J^2\), and the four jumps of first derivative have absolute size at most \(1/J\). The second differences integrate the second derivative measure against unit-width hat functions with sum one. Consequently the convolution kernel on residues \(n\) is bounded by \(5J/N\) and, for \(0<|n|\le N/2\), by
\[
                \frac{10(p+1)^2}{JN}\left(\frac N{4|n|}\right)^2
\]
after multiplying by \(|1-e^{2\pi i n/N}|^2\) and summing by parts. Split the sum at \(|n|=N/J\) and use an integral bound on the tail to get (L59).

Set \(f_n^0=(1+u(n/N,y'))/2\). Solve
\[
             f=f^0-\sum_{k\ge1}
                 \frac{(-1)^k(2\pi J/N)^{2k}}{(2k+1)!}
                                           T_{2k}(f^{2k+1}).       \tag{L60}
\]
On the unit ball in the maximum norm the correction and its Lipschitz constant are bounded by
\[
        \sum_{k\ge1}100(2k+1)^2(2\pi/1000)^{2k}/(2k)!<.02
\]
by the first term and the geometric ratio bound \(10^{-4}\). The map preserves the ball and successive iterates converge geometrically to the unique solution there. In particular \(5/16-.02\le f_n\le11/16+.02\). The solution is smooth by the finite-dimensional implicit function theorem (the derivative in \(f\) of the correction has norm below .02 and the series is entire). Differentiating gives (L57). At \(|j|\le J\) the multiplier uses \(w_j=1\) and the sampled coefficient of \(u\) agrees exactly with its integral by the degree bound. Thus (L60) yields the desired equality in (L58).

The same construction works for any fixed polynomial in \(y\) with \(\|u\|_\infty<1\) by taking \(J\) large enough and then \(N\) sufficiently large. Indeed the sum in (L60) and its derivative bound tend to zero. In that variant the positive and negative thickness fractions are bounded below by \((1-\|u\|_\infty)/4\).

### The quantitative gap

Take the scalar ladder of [Theorem 6](LADDER.md) at contrast \(\delta/8\), using \(M\) in Theorem 53 and period \(T=2\cdot10^{13}M\). In physical coordinates at trial energy 1 use its additive representation
\[
          U(x)=-\delta^{-1}\sum_{i=1}^3 Q(x_i),\quad
               \|U\|_\infty\le1/8,\quad
        d_U\ge .011/(M-3/2)>6.8\cdot10^{-10}\delta^2/Y .            \tag{L61}
\]
These follow from L.1 and L.7 of LADDER, since \(\log(16/\delta)\le2.5Y\) and \(\|\delta^{-1}Q\|_\infty\le1/24\).

Put
\[
        B=10^5\sqrt Y,\quad J=\lceil B T/\pi\rceil,\quad N=1000J .
\]
In period coordinates \(y=x/T\), apply the multiplier \(w_j\) above separately to each 1D summand of \(U\). It equals \(2\mathcal F_{2J}-\mathcal F_J\) where \(\mathcal F_j\) denotes convolution on the unit circle with the mass-one kernel \(j^{-1}|\sum_{\ell=0}^{j-1} e^{2\pi i\ell y}|^2\), as seen by expansion. Thus each filtered summand has norm at most \(1/8\), and their sum \(u\) has norm at most \(3/8\). It agrees with \(U\) in Fourier coefficients for every \(|q|\le2B\). Use (L60) for \(u\), giving a binary \(V\) that agrees there as well.

The physical slab thickness \(h=T/N\) satisfies \(10^{-8}<h\sqrt Y<4\cdot10^{-8}\). To check slopes, a 1-periodic trigonometric polynomial of degree at most \(2J\) has derivative bounded by \(4\pi e J\) times its supremum. Indeed continue it to a complex strip, using the maximum modulus bound on the disk for the polynomial after removing the negative powers, or on the reciprocal disk for the opposite sign. At height \(v\) the norm grows by at most \(e^{4\pi J|v|}\). Use the circle formula for the derivative on a disk of radius \(1/(4\pi J)\). Apply (L57) in the two transverse coordinates, divide by \(2N\) to convert to slopes and use the \(1/8\) bound on each summand. This gives a Euclidean norm below \(1/10\). The two interfaces in every slab and those of adjacent slabs are disjoint.

In (L54) take \(R=B,\ \alpha=1/(B^2-1)\). Equality of the low compressions and (L61) give
\[
 d_U\le b_U+\alpha\delta^2/64
         \le 2d_V+(2+1/64)\alpha\delta^2 .
\]
Here the second inequality uses \(\alpha(d_V+\delta)\le2\alpha\delta\le1/2\). Since \((2+1/64)\alpha<2.1\cdot10^{-10}/Y\), we obtain \(d_V>2\cdot10^{-10}\delta^2/Y\). By (L55) there is a gap containing 1, with relative width at least \(10^{-10}\delta^2/Y\). For the centre bounds take the positive spectral points at tests \(1/4,3\) as in L.7 of LADDER. In particular \(1/2<\lambda_{\rm mid}<3\). Thus in the requested units the period and slab thickness satisfy the stated bounds. Also \(3\sqrt{\lambda_{\rm mid}}<2B\), so \(E=0\) at the actual centre for the first axis, by the low-frequency agreement. This proves Theorem 53.

## 4. Arbitrary scalar media

Take a fixed admissible scalar profile \(U\) on a lattice with basis matrix \(B\) in the original coordinates and a closed interval \([s_1,s_2]\) strictly inside a gap. We use \(s_1>0\). Uniformly on it \(d_U\ge c>0\) by (L55), with \(c\) equal to \(1-\delta\) times the distance of the interval to the original spectrum. Put \(k=s_2\delta\). Choose \(R\) so large that \(\alpha_*=(R^2-s_2)^{-1}>0\) satisfies \(2\alpha_* k<1/2,\ 3\alpha_* k^2<c/4\). It suffices to choose binary \(V\) with
\[
                    \sum_{|q|\le2R}|\widehat V(q)-\widehat U(q)|
                                                 <c/(4k).
\]
Indeed applying (L54) with \(\alpha\le\alpha_*\) gives uniformly
\[
  c\le d_U\le b_U+\alpha_*k^2
        \le b_V+c/4+\alpha_*k^2\le 2d_V+c/4+3\alpha_*k^2.
\]
This implies spectral exclusion by (L55).

Work in coordinates \(y=B^{-1}x\). Approximate \(U\) by a real trigonometric polynomial \(u(y)\) with supremum strictly below 1 and the required agreement at the finite set of frequencies. Indeed first shrink \(U\) by a factor arbitrarily close to 1 and then use products of the positive kernels \(\mathcal F_j\) from §3, whose multipliers tend to 1 at each index. Choose \(J\) greater than the degree of \(u\) in \(y_1\) and than all absolute first indices of the indicated physical frequencies. Apply §3 with \(N\) arbitrarily large. The binary layer pattern agrees with \(u\) at the required indices, proving the exclusion.

In physical space the interfaces in the lift to \(\mathbb R^d\) are the equations
\[
      c_1\cdot x=n/N\pm f_{n\bmod N}(c_2\cdot x,\ldots,c_d\cdot x)/(2N),
                               \qquad n\in\mathbb Z
\]
where \(c_i\) are the rows of \(B^{-1}\). Derivatives of the small term on the right are \(O_{B,u}(1/N)\) to first order by (L57), independently of the layer. Along the unit normal \(c_1/|c_1|\) the difference of the two sides thus has derivative at least \(|c_1|/2\) for large \(N\) and goes to opposite infinities in the two directions. It has a unique zero on each such line. Implicit differentiation gives global smooth graphs with slopes tending uniformly to zero. The layers keep their strict ordering by the fraction bounds. All periods of the original lattice remain periods.

The positive spectral points on either side established in §1 now ensure a bounded gap of the required kind. Let the inner intervals approach both edges. Monotonicity and continuity of relative width give one inequality of Theorem 54, the other by subclass inclusion. There is no assertion that a maximizing medium exists.

## 5. Checks and limitations

**Numerical.** The pilot lamella.py matched low Fourier coefficients for a sinusoidal plus planar target using 19 slabs and a \(30^2\) transverse grid. The maximum coefficient discrepancy was below \(5\cdot10^{-16}\). It tested scalar and electric Bloch matrices at two displacements, including exterior orders about one and two times the slab frequency. At the second displacement the two scalar minimum absolute additive eigenvalues were about .02820 and .02795. The analogous electric ones were .02690 and .02482. No band opening is inferred from this small test. At \(N=1000J\) the analytic bound for the contraction was below .018, and the actual contraction ratios sampled at \(J=2,10\) were below \(2\cdot10^{-6}\). The script also checks the multiplier and difference estimates. In shell_comparison.py the largest sampled ratio for the first exterior error to its bound was below .14, and tests include the opposite projection, numerical constants, and oblique layers. The gap tests on the original ladder are in LADDER L.8.

**Limitations.** The scalar exterior bound decays as \(R^{-2}\). The longitudinal part prevents that conclusion for the electric Maxwell operator, which is why the lower example does not follow for Maxwell. Also Theorem 54 does not make a square obstruction for nearly flat interfaces alone plausible from the separation argument. Arbitrary low-frequency mixed terms can be encoded in tiny changes in the interfaces. In Theorem 53 it is the extra restriction on their Fourier coefficients that gives the upper bound.
