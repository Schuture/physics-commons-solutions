# Which disk features become visible first?

**Theorem 30. Proved.** Use the disk model of A1 with independent photons, no displacement or sky and known efficiencies. In the mode arm allow any one of the broad-noise models of B2 at power $z$, including zero, with the same quantifiers. For detector P take $z\le1$ here. The comparison camera sees the ideal Airy positions. At total degree $m$ let $h$ be an allowed absolute angular order, $0\le h\le m$ with $m-h$ even. Put
$$
     q=(m-h)/2,\quad B_{m,h}=\binom m q,\quad
            W_{m,h}=m!\,\Delta^{-m}\,B_{m,h},\qquad
            e_m=m\bmod 2 .
$$
Write $A\preceq B$ in this chapter for $A\le C m^C B$ with **no width dependence** in the factor, and $A\equiv_p B$ for both inequalities. The targets are normalized real Zernike coordinates as in D11. For **one** such coordinate, abbreviate $W=W_{m,h}$. Then
$$
 \begin{aligned}
      W+zW^2 &\preceq \eta_Q n_Q
                 \preceq \Delta^{-e_m} W+z W^2,\\
          \Delta W^2 &\preceq \eta_D n_D\preceq W^2 .              \tag{Z2}
 \end{aligned}
$$
At any degree, any nonempty set of its coordinates obeys (Z2) with the **largest** $W$ in that set and the same fixed total squared tolerance. One joint receiver for the set suffices. The lower bounds hold with all other coefficients unrestricted, even for exactly one cosine or sine. [B13](PARITY.md) closes the one-power width slack on the optical side of (Z2). [B14](RINGS.md) gives a finite formula for the camera side of both (Z2) and (Z3).

For **all** degrees one through $m$ use $W_*=m!(2/\Delta)^m=1/S$. Uniformly in $0<\Delta\le1/4$, the full-vector laws are
$$
 \begin{aligned}
    \eta_Q n_Q&\equiv_p s_k^{-2}+z W_*^2,
        \qquad s_k=(\Delta/4)^k/k!,\quad k=\lceil m/2\rceil,\\
          \Delta W_*^2&\preceq \eta_D n_D\preceq W_*^2 .           \tag{Z3}
 \end{aligned}
$$
In particular the optical law agrees with the **constant-factor interval answer up to powers of the degree**, even at superexponentially small widths. This strengthens the $O(m)$ error in log counts. It does not establish the exact polynomial factors on the disk.

### A second phase diagram inside the leading one

At fixed or polynomially decreasing width all logarithms in (Z2) and (Z3) are specified to $O(\log m)$. More generally let $\log(1/\Delta)=o(m)$, $D_m=\log(m!/\Delta^m)$ and $H(t)=-t\log t-(1-t)\log(1-t)$ with $0\log0=0$. Then with $h/m\to v$ put $H_v=H((1-v)/2)$. Clean optics costs $D_m+m H_v+o(m)$ on the log scale and direct imaging costs $2D_m+2mH_v+o(m)$. Near-radial coefficients cost $2^{m+o(m)}$ times as much as purely angular ones optically, and $4^{m+o(m)}$ times as much on the camera. This statement compares specified, normalized coordinates at equal degree and tolerance.

In particular at leakage $z=\exp(-D_m-\xi m+o(m))$, the optical log count is
$$
               D_m + m\left[H_v+(H_v-\xi)_+\right]+o(m).
                                                                    \tag{Z4}
$$
Thus at $0<\xi<\log2$ part of a single degree has already lost an exponential factor to the leakage and part is still clean to this precision. With log budget $D_m+b m+o(m)$ in detected units the limiting fraction of the degree's **real coordinates** recoverable together is
$$
      2 H_{[0,1/2]}^{-1}
      \left(\left[\min\{b,(b+\xi)/2\}\right]_{[0,\log 2]}\right)
                                                                    \tag{Z5}
$$
where brackets clip to the indicated interval. This concerns subsets of the prescribed Zernike coordinates chosen in advance. For clean optics drop the second entry in the minimum. For the camera at log budget $2D_m+b m+o(m)$ replace the minimum by $b/2$.

Indeed Stirling gives $\log B_{m,h}=m H(q/m)+O(\log m)$ uniformly. The right side of (Z4) increases with $q$ and the angular levels $h>0$ have two real coordinates each. Any fixed margin below the affordability boundary suffices jointly by (Z2), any fixed margin above is impossible even individually. Shrink the margin and use continuity of the inverse, also at the endpoints. This proves (Z4)–(Z5). The term of order $m$ would disappear from the comparison of leading $m\log(m/\Delta)$ exponents alone.

## 1. Disk harmonics and their transform

Let the reference measure be normalized area $d\lambda=2r\,dr\,d\theta/(2\pi)$. For a signed integer angular order use its absolute value $h$ in the radial part. Put $j=h+2n,\ p=h+n$. Write the complex basis as
$$
     Z_{j,\pm h}(r,\theta)=\sqrt{j+1}\,R_j^h(r)e^{\pm i_{\rm imag}h\theta},
     \qquad R_j^h(r)=r^h P_n(r^2),\qquad
     P_n(t)=\frac{t^{-h}}{n!}\frac{d^n}{dt^n}\{t^{n+h}(t-1)^n\}.
$$
The dependence of $P_n$ on $h$ is suppressed. At positive $h$ multiply the real and imaginary parts of the plus function by $\sqrt2$ for the real targets. The leading coefficient of $P_n$ is $B_{j,h}=\binom jn$. Integration by parts and the beta integral give, for $l\ge j$ of this parity, $p_l=(l+h)/2,\ q_l=(l-h)/2$,
$$
 M_{jl}=\int_0^1\sqrt{j+1}R_j^h(r)r^l 2r\,dr
       =\frac{\sqrt{j+1}\,p_l!q_l!}
                      {((l+j)/2+1)!\,((l-j)/2)!}.                \tag{Z6}
$$
The moment is zero if $h\le l<j$ of this parity. This proves orthonormality using $M_{jj}=1/(\sqrt{j+1}B_{j,h})$, and the dimension count proves completeness for each polynomial space. The $n$ radial roots in $t$ are distinct and in $(0,1)$, since otherwise the polynomial of its interior sign changes has degree below $n$ and nonzero pairing for weight $t^h$.

Also $|R_j^h(r)|\le1$. One proof is to apply the two-dimensional rotation with diagonal $r$ and opposite off-diagonal entries $\pm\sqrt{1-r^2}$ to all $j$ factors of a tensor product. Take the expectation in the normalized equal sum of binary words with $p$ zeros and $n$ ones. The result is
$$
         \sum_{a=0}^n (-1)^a\binom pa\binom na
                                  r^{j-2a}(1-r^2)^a
$$
by pairing words differing in $a$ positions of each kind. This equals $R_j^h$ by the product rule in its definition. The transformation is orthogonal.

### A uniformly invertible core

For the transform with kernel $\exp(-i_{\rm imag} \delta v\cdot u)$ between two unit disks, $0<\delta\le1/2$, each angular order is invariant. In its radial basis write
$$
  \lambda_j(\delta,h)=\frac{(\delta/2)^j}{j!(j+1)B_{j,h}},
  \quad D=\operatorname{diag}\sqrt{\lambda_j},\qquad
           \mathcal B=D E D,\qquad E=X Z X^\top ,
$$
where $Z_{ll}=(-i_{\rm imag})^l$ and $X$ is upper unit triangular with
$$
      X_{j,j+2s}=\frac{(\delta/2)^s\sqrt{(p+1)_s(n+1)_s}}
                           {s!(j+2)_s}
                 \le\frac{(\delta/2)^s}{s!}.                     \tag{Z7}
$$
Parentheses in this equation are rising factorials. Indeed the two exponentials in angular differences give a rank-one radial term $(-i_{\rm imag}\delta/2)^l r^l r'^l/(p_l!q_l!)$ for each $l$. Equation (Z6) then gives the factorization, valid also in real angular bases. The middle matrix differs from $Z$ in absolute row and column sums by at most $e^\delta-1<1$. Thus all its principal sections have bounded inverses, and the modulus of the last diagonal entry of any leading inverse is bounded below by a positive constant by the one-index Schur complement. The bounds are uniform in $h$. A common phase $(-i_{\rm imag})^h$ times a real matrix is understood when using real coefficients.

The scale has the factorial ratio
$$
  \frac{\lambda_{j+2}}{\lambda_j}
    =\frac{(\delta/2)^2(p+1)(n+1)}
                           {(j+1)(j+2)^2(j+3)}
   \le\frac{\delta^2}{(j+1)^2}.                                  \tag{Z8}
$$
The ratio is also at least $c\delta^2/(j+3)^3$. In particular a bounded number of additional orders in an inverse costs at most a polynomial in $j+1,1/\delta$.

### Synthesizing an amplitude

Suppose a polynomial $F$ in one angular order $h$ has degree at most $j$ of the appropriate parity and $\|F\|_\infty\le B$. Use the inverse leading section through $T=j+2b$, $b\ge0$ fixed, on its basis coefficients padded by zeros. It gives a pupil vector $v$ with
$$
 \begin{aligned}
   \|v\| &\le C B/\sqrt{\lambda_T\lambda_j},\\
   \sup_{|u|\le1}|\langle v,e_{\delta u}\rangle-F(u)|
       &\le C B\sqrt{T+3}\sqrt{\lambda_{T+2}/\lambda_j}.           \tag{Z9}
 \end{aligned}
$$
Indeed the norm bound follows from $D^{-1}E_{II}^{-1}D^{-1}$ and the coefficient $\ell^2$ norm at most $B$. For the higher harmonics of this angular order the forced tail matrix is $D_J E_{JI} E_{II}^{-1}D_I^{-1}$ as in B1 (L8), now with $J$ the remaining degrees and $I$ the leading degrees. Bound each coefficient and sum using the point bound and (Z8). Conjugating the vector or reversing the sign of the angular order supplies the stated amplitude convention. Both signs are available. The same argument works for one real angular shape.

**Relation to existing analysis.** The scale in (Z7) is classical in origin. [Slepian, 1964, §6.2, (96)–(97)](https://www.math.ucdavis.edu/~saito/data/ONR15/PSWF-IV.pdf#page=26) has precisely the leading small-bandwidth factorial for a fixed Hankel order and radial index, with his normalization $|\gamma_{h,n}|$ having first term $\sqrt\delta\,\lambda_{h+2n}/2$. We need control uniform in both indices, prescribed Zernike coordinates with all higher ones unknown, the direct intensity experiment, and upper and lower photon costs for arbitrary biased estimation. The scaled finite systems above supply that control without identifying individual singular functions.


## 2. A single contrast for both lower bounds

Use (Z7) at $\delta=2\Delta$. Take the inverse leading block through $m$ on one angular shape, **omitting the constant** at $h=0$. Apply it to the last coordinate and normalize the result to have last input coefficient one. The resulting function $G$ in the object disk is real because the common phase cancels. Its integral is zero. It has the chosen real Zernike coefficient one, and the earlier coefficient sum in absolute value is at most $C\sqrt{\lambda_m/\lambda_{m-2}}=O(\Delta/m)$ by (Z8), with zero if there are no earlier terms. This uses the inverse pivot bound for the indicated principal block. Therefore $\|G\|_{L^2(\lambda)}=1+o(1)$. The transform
$$
       g(v)=\int e^{-2i_{\rm imag}\Delta v\cdot u}G(u)\,d\lambda(u)
$$
has supremum at most $C\sqrt m\,\lambda_m$ for $|v|\le1$. Indeed the last output coordinate is $O(\lambda_m)$ with the lower ones zero and the tail bound is as in (Z9), now applied to the last output times its normalization. In the radial case the omitted constant output is determined by $g(0)=0$ and is bounded by the same sum. In particular $\lambda_m=1/((m+1)W)$.

Use the two object densities with respect to normalized area
$$
       1-\tfrac12\int |G|d\lambda+\tfrac12(|G|\pm G).
$$
They are nonnegative with a common uniform component of weight at least $1/4$ and target difference one. At risk $\tau^2$ a nearest-target decision has each error probability at most $4\tau^2$.

### Optical converse

The ideal operator contrast $D$ has kernel $g((t-s)/2)$ up to sign convention. It satisfies
$$
                         \|D\|_1\preceq W^{-1}.                    \tag{Z10}
$$
Indeed approximate by the Taylor polynomial through $6m$ in the two coordinates of $v$. In Hilbert–Schmidt norm this polynomial is at most $C\sqrt m\,\lambda_m$ plus the negligible truncation error. Its rank is $O(m^2)$ by its coordinate degrees. The trace norm of the omitted terms is bounded by $C\sum_{l>6m}(2\Delta)^l/l!$, expanding the phase in $(t-s)\cdot u$ and summing the absolute binomial coefficients of separable rank-one terms. This is negligible even compared with $1/W^2$ by $B_{m,h}\le2^m$ and Stirling. This proves (Z10).

Telescoping gives a cost at least $1/\|D\|_1$ up to a constant in detected photon units, also for Poisson data and known erasure. For the second term use the trace-norm proof of B2 §4 with the entire $D$ as its Hermitian trace-norm part. For known replacement the adverse state is $|D|/\|D\|_1$ and the purification cost is $O(\|D\|_1^2/z)$. For random rotations pinch that state at the constant pupil mode, mix in the constant projector as there and use (S4) in its eigenbasis. The bright-mode population is bounded below by $\cos^2\Delta$ on every point. Thus the transported factorization there gives the same bound with rotations satisfying the almost-sure power cap and the **same channel** on both inputs. All its inequalities concern rank-one pinching and apply on the disk. In P the sum of absolute probability differences on any POVM is at most $\|D\|_1$ before the dark floor. The conditional Poisson affinity calculation there gives the same lower bound even for adaptive settings. This proves $W+zW^2\preceq\eta_Q n_Q$ for the indicated quantifiers.

### Direct converse with the full Airy record

The transform of the intensity difference is the product of the camera transfer $H(t)$ in A2 and $g(t/2)$. We show that the difference at position $y$ is bounded by
$$
                   C m^C W^{-1}(1+|y|)^{-3}.                     \tag{Z11}
$$
For details, replace $g$ temporarily by its Taylor polynomial through $6m$. In the disk $|v|\le2$ the error and its first eight derivatives are $o(1/W^2)$ by the factorial tail with $4\Delta$ in place of $2\Delta$ above, differentiating termwise. On the unit disk the polynomial has supremum $\preceq1/W$. On every line through the origin expand in Chebyshev polynomials on the unit interval. Each coefficient is at most twice this supremum. Also $|T_j(x)|\le\cosh(6m\sqrt{4/m^2})$ for $j\le6m$ and $|x|\le1+2/m^2$ by $\cosh u\ge1+u^2/2$. Thus the larger disk retains this bound up to polynomial factors. On $|v|\le1+1/m^2$ all partial derivatives through order eight obey that bound as well, by the ordinary polynomial derivative inequality (R2) on coordinate intervals of length proportional to $m^{-2}$, decreasing the available radius by $1/(8m^2)$ at each step.

Return to the true $g$ and multiply by a smooth radial cutoff equal to one up to radius one and zero from $1+1/m^2$ on, with derivatives through eight bounded polynomially by rescaling a fixed step. The inverse Fourier transform after substitution $v=t/2$ is bounded by $C m^C W^{-1}(1+|y|)^{-8}$ by integration by parts. Convolve this with the Airy intensity, at most $C(1+|y|)^{-3}$ by (C2). Because $H$ vanishes beyond radius two this convolution is exactly the intensity difference. The inequality $(1+|y|)/(1+|y-x|)\le1+|x|$ proves (Z11).

The common uniform part gives (C5) with $S=\Delta$ in A2's notation. Its integration argument on every unit radial interval, now with (Z11), bounds the single-position chi-squared divergence by $C m^C/(\Delta W^2)$. The testing proof of A2 gives the lower camera bound.

## 3. Upper bounds with controlled bias

We give the estimators simultaneously for degrees $m/2\le j\le m$. For each $j$ use $h$ for the desired angular order at that degree, $n=(j-h)/2$. In (Z9) we will use only $j'$ between $m/5$ and $m$ in place of $j$. Choose $b=0$ if $\Delta<m^{-100}$ and $b=100$ otherwise. With $\delta=\Delta$ or $\delta=2(1-1/m)\Delta$, the right side of (Z9) for the point error is then $O(B m^{-99})$ by (Z8). The vector norm is at most $C m^C B/\lambda_{j'}$. Indeed the extra factorial ratios are only needed in the second case, where $1/\Delta\le m^{100}$. Constants are independent of $h$.

### Direct upper bound

Use the characteristic function at $2(1-1/m)v$ for $|v|\le1$. Divide by the transfer there, which is at least $m^{-2}$ by the disk of radius $1/m$ inscribed in the overlap. This gives a bounded observation with mean the required plane wave for (Z9) at $\delta=2(1-1/m)\Delta$. Apply (Z9) to the normalized target itself, $j'=j$. Its supremum is $O(\sqrt m)$. Integrate the observation against the synthesized vector, of norm at most $C m^C W_{j,h}$ since $(1-1/m)^{-m}$ is bounded. The resulting statistic has absolute value at most $C m^C W_{j,h}$ and uniform bias $o(m^{-3})$.

### A bounded split of a real-rooted radial polynomial

To use optical interference we need point amplitudes with bounded sizes as well as affordable pupil norms. Expand the complex normalized target as a sum of at most three products $F_1 F_2$. In each product use polynomials with signed angular orders $h_i$ and degrees $j_i$ satisfying
$$
 \begin{gathered}
   j_i=j/2+O(1),\quad j_i\le\lceil j/2\rceil,\qquad
   j_1+j_2\le j,\quad h_1+h_2=h,\\
   \|F_i\|_\infty\le C m^{10},\qquad
   \binom{j_i}{(j_i-|h_i|)/2}^{\!2}
                               \le C m^C B_{j,h}.                \tag{Z12}
 \end{gathered}
$$
Here each $F_i$ has its own single angular order, so (Z9) applies after choosing signs. We prove the decomposition explicitly.

For the usual case, write the roots of $P_n$ in increasing order. Assign alternate roots to the two factors, giving degrees $n_1,n_2$ in $t=r^2$ differing by at most one. Use nonnegative angular orders $h_i$ with $h_i+2n_i=j_i$, $j_1=\lfloor j/2\rfloor,\ j_2=\lceil j/2\rceil$. When $n$ is odd give the extra root to the second. These choices work whenever $h\ge1$ or $n$ is even. Give each factor the multiplier $(\sqrt{j+1}B_{j,h})^{1/2}$ and the power $r^{h_i}e^{i_{\rm imag}h_i\theta}$ in addition to its assigned monic product. Then the product is the desired polynomial. We have $|h_i-h/2|\le1$.

To bound the factors, for real $0\le t\le1$ put $w=t+i_{\rm imag}m^{-4}$. The real polynomial $(j+1)t^h P_n(t)^2$ is bounded on the interval by $j+1$. Its modulus at $w$ is at most $C(j+1)$ by its Taylor series at $t$ and (R2) iterated on the unit interval, giving derivative bounds $(C m^2)^b(j+1)$ at order $b$. Thus the product of the absolute factors computed with $|w|$ in the radial powers is at most $C\sqrt m$. Their ratio in either direction is polynomial as well. The numbers $\log|w-\xi|$ at consecutive roots $\xi$ decrease then increase, and lie between $-4\log m$ and $\log2$. The absolute alternating sum is at most $3\log(2m^4)$ by pairing adjacent terms and using total variation, allowing one unpaired term. The power of $|w|$ in either ratio has exponent of modulus at most one. Hence the ratio is at most $(2m^4)^4$. Each individual factor on the real interval has smaller or equal modulus than at the displaced argument, proving the stated supremum bound.

The exception is $h=0$ with $n$ odd. Here the radial polynomial is the ordinary Legendre polynomial $P_n^{\rm Leg}(2t-1)$, denoted $L_n^*(t)$. For $n\ge3$ use
$$
 L_n^*(t)=\frac{2n-1}{n}(2t-1)L_{n-1}^*(t)
                             -\frac{n-1}{n}L_{n-2}^*(t).
$$
This follows by Legendre orthogonality, leading coefficients, parity and evaluation at one. For $tL_{n-1}^*$ split the even number of roots equally, and add $r e^{\pm i_{\rm imag}\theta}$ to the two factors. Each degree is $n$. For $L_{n-1}^*$ omit the added factors. For $L_{n-2}^*$ alternate the roots, with zero angular orders and maximum total degree per factor $n-1$. The same bounds hold including normalization and bounded scalar coefficients. The finite case $n=1$ is outside the large-$m$ range in use.

Finally the two binomials in any product in (Z12) differ by at most a polynomial factor by adjacent factorial ratios. Their product is bounded by the binomial at the summed upper and lower indices by counting choices from two disjoint sets. The latter is within a polynomial of $B_{j,h}$, since the summed indices differ by bounded integers from $j,n$. This proves (Z12).


### Optical upper bound

For each product synthesize $F_1$ and $\overline{F_2}$ by (Z9) with $\delta=\Delta$. Write the vectors as $v_1,v_2$. From (Z12) we obtain
$$
      \max_i\|v_i\|^2\preceq \Delta^{-e_j}W_{j,h},\qquad
                         \|v_1\|\|v_2\|\preceq W_{j,h}.             \tag{Z13}
$$
For the maximum use $2^{2j_i}(j_i!)^2\le C m^C j!$ by the central binomial estimate and $2j_i\le j+e_j$. For the product use $2^{j_1+j_2}j_1!j_2!\le C m^C j!$ and $j_1+j_2\le j$. Equation (Z12) gives the binomial in each estimate. In particular the possible width cost of the odd degree does **not** enter the noisy term.

Use the Hermitian real or imaginary part of $|v_2\rangle\langle v_1|$, and the fixed real-coordinate normalization. Its point mean is within $o(m^{-3})$ of the required component of the product by (Z9) and (Z12). Its operator norm is at most $C m^C W_{j,h}$ and its point second moment at most $C m^C\Delta^{-e_j} W_{j,h}$, by (Z13) and the bounded point amplitudes. As in A3 undo known independent random rotations in mean by the adjoint inverse after polar compensation, adding $C z$ times the squared norm to the variance bound up to constants. For known replacement subtract the background and divide by the signal fraction. For P use spectral counting on the at-most-two-dimensional range and subtract known dark means. This gives the upper bound in (Z2).

For a subset of a degree, divide the resources equally between the tests. This costs only polynomial factors, and the total bias tends to zero even summing the errors of $O(m^2)$ targets. The same holds for the degrees $m/2$ to $m$ together. For all $j\le m$,
$$
         W_{j,h}\le W_*,\qquad
         \Delta^{-e_j} W_{j,h}\preceq s_k^{-2}.
$$
Indeed $W_{j,h}\le j!(2/\Delta)^j$ and $s_k^{-2}\equiv_p \Delta^{-e_m} W_*$. Moving down by one degree saves at least a factor $1/\Delta$, covering the parity change. Lower degrees $j<m/2$ together can use the A1–A4 constructions. At maximal degree $\lfloor m/2\rfloor$ their clean optical count upper bound is $e^{L/2+o(L)}$, their extra broad-noise term $z e^{L+o(L)}$, and their camera upper bound $e^{L+o(L)}$. All are negligible in the respective upper bounds of (Z3), and one can use a smaller fixed tolerance for this separate block. This proves both upper bounds in (Z3).

## 4. Lower bounds for the full vector

The most radial allowed $h$ in (Z2) has $W_{m,h}\equiv_p W_*$ by the central binomial estimate. This gives the camera and broad-noise lower bounds. For the clean optical term including the odd width power we can reduce a line experiment to a disk experiment. Use the clean 1D hard pair of B2 with target separation $>0.7$ on the interval. Embed its object in the disk along $u_y=0$. The full vector separation in the disk is at least $0.7\sqrt{\pi/4}$, since the univariate test polynomial of unit interval norm (a unit combination of nonconstant Legendre coordinates) has disk norm at most $\sqrt{4/\pi}$ by the marginal density $2\sqrt{1-x^2}/\pi$. The constant part cancels.

On the line pupil, the map
$$
      f(t_x)\longmapsto (\sqrt\pi/2) f(t_x)
                  \quad\text{on the disk }(t_x,t_y)
$$
is a contraction by the same marginal inequality. It gives the exact embedded disk state upon success with fixed probability $\pi/4$ on each ideal plane wave. Implement the contraction with a failure flag by the complementary square root. The flagged output cannot be more distinguishable than the two incident line experiments. For example, with Poisson inputs independently thin by this probability. With fixed counts one may condition on a binomial success count at least half its mean, discarding surplus successes. The event tends to probability one and is independent of the hypothesis. Thus the B2 clean test at a small fixed multiple of $s_k^{-2}$ gives the same obstruction for the embedded pair. Erasures can be simulated after filtering and the same reduction applies if incident counts are fixed with very small efficiency. As throughout A1–B2 approximate the two line measures by densities inside the disk using trace-norm continuity of point projectors and convergence of the finitely many coefficients at each fixed budget. Data processing extends this clean lower bound to the three additional models. This proves (Z3).

## 5. In-support calibration at this precision

For the disk rotation row an unknown stable independent law costs at most a polynomial factor more at comparable efficiencies, using point probes on the disk. Here is a direct argument, also useful for (Z2). For any of the uncorrected Hermitian observables $K$ in the construction write $M_K=\|K\|$ and $R_K=\sup_{|x|\le\Delta}\|K e_x\|$. Its vectors lie in a polynomial space through degree at most $2m$ for large $m$. The following argument applies to the $j\ge m/2$ block. Use A5 for lower orders.

Test the output in the polynomial space through degree $6m$ by the rank-one and superposition effects of A5. Use the scene and calibration inputs from the degree-$10m$ grid below with the same illumination on each chosen setting. Minimize the largest normalized residual between the interpolated response integrated against an image candidate and the observed scene response. By the proof of (J8), including its trace-norm argument, the ideal difference $D$ between the true and fitted state then satisfies
$$
          \|D\|_1\le C m^C/\sqrt N
$$
on a common event of failure probability at most $e^{-m}$ with detected resources $N$ per batch. This alone would be insufficient when $R_K/M_K$ is small. Use in addition the observed and interpolated response **of $K$ itself**. Each measured mean has error at most
$$
  C m^C\left[(R_K+\sqrt z M_K)/\sqrt N+M_K/N\right]                \tag{Z14}
$$
by (J7) and (K7) applied separately to the spectral probabilities. Indeed their signed eigenvalue multipliers give a sum of absolute weighted square roots bounded by the root second moment times the square root of the polynomial number of outcomes. Include its normalized residual in the fit. The trace-norm argument gives the same bound on the ideal functional error because $\|\mathcal E-I\|_{1\to1}\le 2\sqrt z$. At the upper budgets in (Z2), (Z13) and $W\ge1$ absorb $M_K/N$ as well after polynomial enlargement. One may use the nominal (unshrunk) upper bounds for these errors as the normalization in the fit. Projection to a polynomial-radius target ball handles the exceptional event.

To make the uniform interpolation here explicit, use ordinary total-degree polynomials truncated at $b=10m$ in the point projector series. Evaluate on $b+1$ Chebyshev roots for a signed radius in $[-1,1]$ and $2b+1$ equally spaced angles on a circle for each radius. Negative radius means the opposite direction. A polynomial of total degree at most $b$ has radial degree at most $b$ and angular frequencies at most $b$. Ordinary cosine interpolation on the radial roots and Fourier interpolation in the angle reproduce it exactly, with supremum norm at most $2(b+1)(2b+1)$ times the largest node value by the coefficient formulas. To avoid multi-valuedness at the origin one can first project the interpolating polynomial onto the actual disk polynomial span by $L^2$ orthogonal projection in normalized area. This costs only a polynomial factor in supremum norm by the Zernike bounds. The angular interpolant before projection is used only at positive radius, with an arbitrary assigned value at the origin for integration in normalized area. The interpolation residual for a contraction is at most $C m^C(2\Delta)^{10m+1}/(10m+1)!$ including a polynomial fitting factor. This is $o(1/N)$ at the budgets in question, which are at most $m^C\exp(2L+O(m))$ for fixed noise bounds. For $K$ scale by $M_K$. Only polynomially many measurements and commands are required. The same estimates work for finitely many settings with polynomially growing list length. Taking a sufficiently large additional polynomial number of photons gives the same upper bounds at the precision of (Z2)–(Z3), charging all calibration. The lower bounds already apply when the law is given. Unknown detector normalization or other sources of drift are outside this argument.

