# Why a fixed number of extra photons loses the exponent gain

**Theorem 11. Proved.** This is a restriction on the analyzer of a tagged pair, under the source assumptions of [PAIRS](PAIRS.md). There is a resource distinction even between two-photon measurements. Bare passive linear optics on each pair gives no improvement in the **leading log exponent** over separable measurements at increasing degree, though a strict finite-count advantage is possible as in [PAIR_TEST](PAIR_TEST.md). The proof also covers a fixed number of additional photons per analyzer and arbitrarily many modes.

## 1. Statement

Use the two geometries, parameters $a,F_1,F_2,\eta$ and iid pairs of Theorem 8. For an integer $r\ge1$, let $n_{[r]}$ allow all event effects in the ultraweakly closed cone of finite sums of products **over pairs** of positive rank-one operators, each on a test vector of Schmidt rank at most $r$ between the two photons. An arbitrary single-member effect is allowed if the other photon is erased. This includes adaptive choices on successive pairs based on all previous classical outcomes. We charge incident source photons as before.

For each **fixed** $r$,
$$
 \boxed{\displaystyle
 e^{-C_r m}\frac{a^{-2m}F_1}{\eta}
     \left(\frac{\Delta}{R_1}\right)^{2(r-1)}
 \le n_{[r]}\le e^{C m}\frac{a^{-2m}F_1}{\eta}.}                 \tag{W1}
$$
One can also take the lower bound of (P1) for joint measurements. Thus
$$
 \log(\eta n_{[r]})=2m\log(m/\Delta)+\log F_1
                 +O_r(m+\log(m/\Delta)).
$$
This holds even for arbitrarily fast shrinkage of $\Delta$. For $\log(1/\Delta)=O(m)$, (W1) has just the same $\doteq$ precision as the first law of (P1). It does not exclude even an exponential gain inside this precision. It does exclude any improvement in the coefficient of $L=m\log(m/\Delta)$. For fixed $\Delta,\eta$ and a fixed shared Laplace shift with no residual the respective coefficients are 2 at **every bounded rank** and 1 with the $O(m)$ ranks constructed in [PAIR_OPTICS](PAIR_OPTICS.md). [GROWTH](GROWTH.md) below determines the leading rank needed to attain the full exponent in this example. [TRADEOFF](TRADEOFF.md) gives the full interpolation of leading exponents for Theorem 8.

For the Gaussian timing mixture of [TIMING](TIMING.md) the same conclusion holds with $R_1=\max(\Delta,\sigma\sqrt m)$ and $F_1$ of Theorem 10. The realization of the residual fraction can even be furnished to a bounded-rank observer for this lower bound.

### Resource interpretation

Passive linear optics followed by counting on one pair, with arbitrary vacuum modes and at most $q$ additional photons supplied separately, has $r\le q+2$. This rank restriction for linear optics has a precedent in [Calsamiglia](https://arxiv.org/pdf/quant-ph/0108108), in particular the rank-two observation after Eq. (13). Here is the direct argument for the version we use.

Refine all outputs, including discarded ports, to a complete occupation list, and first fix a pure auxiliary input. List the $b\le q+2$ outgoing photons, repeating slots when occupations exceed one. The amplitude as a function of input waves $v,w$ is a sum over ordered choices of two different slots $i,j$ of
$$
 \alpha_i(v)\beta_j(w) C_{ij}.
$$
Indeed propagate both input creation operators by the single-particle interferometer and expand them in output modes. $C_{ij}$ includes the auxiliary output amplitude for the remaining slots and normalization factors. Thus the functional has rank at most $b$, by collecting terms with fixed $i$. An auxiliary superposition of photon numbers has just one such sector for each refined outcome. For mixed inputs or coarse outputs sum positive effects. Conditional passive circuits with destructive counting give the same conclusion branch by branch. On a specified record, defer number measurements on the already removed ports and apply the selected later circuits on the remaining ports and fresh inputs, using the branch's particular choices. This gives the same amplitude from one passive transformation, since later gates act on disjoint modes from the removed ports. All uses of additional photons on a branch count toward $q$. The bound includes arbitrarily fine finite mode analysis and limits of these effects.

The argument assumes that no ancillary entanglement is already carried in other degrees of freedom of the two source photons. For example a fixed auxiliary state of Schmidt rank $s$ embedded in the two source photons instead multiplies the rank bound by at most $s$, by expanding that state. Compare the distinct Bell measurement problem of [Laha & van Loock](https://arxiv.org/pdf/2606.24591). An experiment that interferes many **different** pairs together, shares auxiliary quantum states across pair analyzers or employs nonlinear gates is not covered by the passive consequence. In the competing joint law the finite construction uses growing ancillary resources and pays for failures.

## 2. A quantitative Wronskian estimate

We need the following elementary bound with exponential, rather than factorial, losses at **fixed rank**. Let $b_1,\ldots,b_s$ be polynomials of degree at most $D\ge1$, orthonormal for the ordinary monomial coefficient inner product over $\mathbb C$. Write $\|\cdot\|_1$ for the coefficient sum of moduli. Then
$$
 \|\mathcal W(b_1,\ldots,b_s)\|_1\ge e^{-C_s D},\qquad
 \mathcal W=\det(b_i^{(j-1)})_{i,j=1}^s .                         \tag{W2}
$$

Here are details. There is a circle $|z|=\rho$, $1\le\rho\le2$, where $|b_1|\ge e^{-CD}$ everywhere. Factor out the leading coefficient and $\prod_\alpha\max(1,|\alpha|)$ over roots, whose product in absolute value is at least $2^{-D}$ by expanding coefficients in $\ell^1$. Each remaining factor on the circle is bounded below by $|\rho-|\alpha||/\max(1,|\alpha|)$. For $|\alpha|\ge4$ this is at least $1/2$, and otherwise the log of this lower bound has integral at least $-C$ on $[1,2]$. Sum logs and choose a radius.

For every unit combination $b$ of the remaining polynomials, the polynomial $h=b_1 b'-b_1' b$ has coefficient Euclidean norm at least $e^{-CD}$. In fact integrate $(b/b_1)'=h/b_1^2$ on that circle. For a suitable constant $c$, $\sup_{|z|=\rho}|b-cb_1|\le e^{CD}\|h\|_2$, since norms on $|z|\le2$ cost $e^{CD}$ for coefficients of degree $\le 2D$. Taking the circle rms bounds the coefficient norm of $b-cb_1$ below by 1 by orthogonality and $\rho\ge1$. Thus the map from the $s-1$ orthonormal coefficients to the corresponding $h$ polynomials has all singular values at least $e^{-CD}$. Orthogonalize the latter polynomials, of degrees at most $2D$. By the determinant transformation and the induction hypothesis at $s-1$, their original Wronskian has coefficient norm at least $e^{-C_s D}$. But
$$
 \mathcal W(b_1 b_2'-b_1'b_2,\ldots,b_1 b_s'-b_1'b_s)
                  = b_1^{s-2}\mathcal W(b_1,\ldots,b_s).
$$
This follows by dividing all original columns or rows of functions by $b_1$ and using the product rule, which gives triangular derivative transformations, then expanding at the constant function 1. It holds as a polynomial identity by continuity. Since $\|b_1\|_1\le\sqrt{D+1}$ and coefficient sums are submultiplicative, this proves (W2) by induction starting at $s=1$.

### A diagonal derivative cannot be too small

Let $T(x,y)$ be a polynomial in two $d$-vectors of degree at most $D$ in each vector, whose bivariate coefficient matrix has rank at most $r$. Fix an arbitrarily small box $I$ centered at zero. Then at some $x_0\in I$ an order less than $r$ derivative in $y$ satisfies
$$
 \max_{|\gamma|<r}|\partial_y^\gamma T(x_0,x_0)|
                \ge e^{-C_{r,I}D}\|T\|_1 .                        \tag{W3}
$$
First let $d=1$ and use the interval $[-1,1]$. Write $T=\sum_{i=1}^s a_i(x)b_i(y)$ with $s\le r$ and the $b_i$ orthonormal in coefficient norm. Unless $T=0$, some $a_i$ has coefficient sum at least $e^{-C_r D}\|T\|_1$. Multiplication by the adjugate of the matrix in (W2) expresses $a_i\mathcal W$ as a linear combination of the diagonal derivatives, with coefficient polynomials of norm at most $e^{C_r D}$ by the product rule or expansion. By the polynomial product bound (M3) in [MOTION](MOTION.md), in its form $\|fg\|_1\ge e^{-C(\deg f+\deg g+1)}\|f\|_1\|g\|_1$ proved there, and (W2), one derivative must have coefficient sum at least $e^{-C_r D}\|T\|_1$. The polynomial coefficient bound of THEORY on a real interval gives the desired value.

For any $d$ there are $x_*,y_*$ in the half-sized box with $|T(x_*,y_*)|\ge e^{-C_I D}\|T\|_1$, by that same coefficient bound in $2d$ variables. Let $L(t)$ be the affine line from $x_*$ at $-1$ to $y_*$ at 1, allowing a constant line. The polynomial $T(L(s),L(t))$ has coefficient sum at least this value, still of rank at most $r$ since restriction acts on each factor. Use the 1D conclusion and the chain rule with bounded direction. This proves (W3), with $x_0$ even in the half-sized box.


## 3. Entire pupil amplitudes and an arbitrarily thin diagonal

As in PAIRS §2 it suffices initially to take $R=R_Z>\Delta$ with no residual. Write $w=R/m$, $\delta=\Delta/R$ and use the same trace class weights $L_z$. For a Schmidt-rank-$\le r$ vector $v$ in the two-photon pupil define
$$
 T(x,y)=\langle v,e_{z+Rx}\otimes e_{z+Ry}\rangle,\qquad
 M=\|T\|_1,\qquad S^2=\langle v,(L_z\otimes L_z)v\rangle .
$$
The coefficient matrix has rank at most $r$ on every rectangular block by expanding the vector into products. As in (P2), the coefficient sum at combined degree $i$ is at most $S(CR)^i/i!$, by using the total frequency degree for the inverse square root weight. In particular $M\le e^{Cm}S$, and $M=0$ only for the zero vector by density. For a nonzero vector the sum from degree $k$ onwards is at most $e^{Cm}w^k S$.

Let $Y$ be uniform on $[-\kappa,\kappa]^d$, with small fixed $\kappa>0$, and $U,V$ independent with the negative test law of THEORY, independent of $Y$. We prove, uniformly in $|h|\le1$,
$$
 \left(\mathbb E|T(Y+h+\delta U,Y+h+\delta V)|^2\right)^{1/2}
 \ge e^{-C_r m}\delta^{r-1} M
       \left[\min(1,M/S)\right]^\nu,\qquad
 \nu=C'_r/\log(C''_r/w)\le 1/2 .                                \tag{W4}
$$
The constants may also depend on the box. The explicit $\delta^{r-1}$ is needed when its reciprocal can exceed any fixed exponential in $m$.

Set $\lambda_0=\log^+(S/M)$ and
$$
 D=\left\lceil C_3 m+\lambda_0/\log(C''_r/w)\right\rceil .
$$
Truncate in a **rectangle** of degrees $\le D$ separately in the two variables. This preserves the rank bound. On $|x|_\infty,|y|_\infty\le4$, the sum of absolute monomials outside this rectangle including derivatives through order $r$ is at most $S(C_r R/D)^D$. Indeed the discarded total degree exceeds $D$ and the derivative factors $i^r$ can be absorbed in the exponential base. Given any fixed $A$, this tail is at most $M e^{-A D}$ by choosing $C_3$ large enough after $C''_r$, using $C_r R/D\le e^{-A}w/C''_r$. Throughout the proof the constants in bounds of type $e^{C_r D}$ on fixed boxes are independent of $C_3,C''_r$. In particular the full function and its derivatives through order $r$ are bounded on that region by $M e^{C_r D}$ using the truncated coefficient sum $\le M$ and this tail estimate.

Translate the rectangular polynomial by $h$ in both arguments. Its coefficient sum is at least $e^{-CD}M$ by the inverse translation bound and the tail estimate. Use (W3) on the box of radius $\kappa/2$ and take $A$ large enough to retain its derivative lower bound for the entire function. There are $x_0$ with $|x_0|_\infty\le\kappa/2$ and $|\gamma|<r$ with
$$
 |\partial_y^\gamma T(x_0+h,x_0+h)|\ge M e^{-C_r D}.
$$
Let $b=e^{-C_4 D}$ for a sufficiently large fixed $C_4$. For $|Y-x_0|_\infty\le b$ and $|U|_\infty\le b$ the same derivative at $(Y+h+\delta U,Y+h+\delta U)$ is at least half this big, by the derivative upper bounds. The two restrictions have joint probability at least $c b^{2d}$ since the test density dominates a constant times uniform volume. Conditional on them the law of $V$ dominates $c b^d$ times the law of $U+b W$ for $W$ uniform on $[-1,1]^d$, taking $b$ small enough.

At those arguments expand the second variable with increment $\delta b W$ to degree $r-1$. The polynomial in $W$ has a coefficient of size at least $c_r(\delta b)^{r-1}M e^{-C_r D}$, by the previous derivative. Its rms is at least a constant times this by the coefficient estimate at fixed degree. The remainder is bounded by $M e^{C_r D}(\delta b)^r$ and costs at most half this lower bound by choosing $C_4$ sufficiently large. Integrating the restricted events gives an rms at least $\delta^{r-1}M e^{-C_5 D}$. Choose $C'_r\ge C_5$ and $C''_r$ so that $\log C''_r\ge2 C'_r$, then $C_3$ as above. This proves (W4). In particular only the **diagonal derivatives** were first approximated to fixed exponential accuracy. Approximating the whole probability additively to that accuracy would fail on sufficiently thin diagonals.

## 4. From diagonal control to testing

Use the effect $E=|v\rangle\langle v|$. Hold the shared displacement at $z$ and let $d(z)$ denote the signed difference of its two probabilities, so the function evaluated at the two image coordinates is $|T(\delta U,\delta V)|^2$. By moment matching in the two variables combined, only terms of degree at least $m$ survive. One amplitude in each product must have degree at least $k$. Consequently
$$
 |d(z)|\le C\delta^m M\min(M,e^{Cm}w^k S).
$$
Let $p(z)$ denote the square of the left side of (W4). With $x=M/S$ and $B=e^{Cm} w^k$, use
$\min(x,B)\max(1,x^{-\nu})\le B+B^{1-\nu}$ and
$w^{-k\nu}\le e^{C'_r k}$. Then
$$
 |d(z)|\le e^{C_r m}\,\delta^{m-r+1} w^k S\sqrt{p(z)}.           \tag{W5}
$$
For the exponential common law take $h=0$ in (W4) and the same narrower $P_*$ as in (P6) with $g=dP_Z/dP_*$, $\int g^2dP_*\le C$. For the uniform ball take $h=-z/R$, $P_*=P_Z$, $g=1$ and $\kappa$ sufficiently small. In either case $\int p(z)dP_*(z)\le e^{Cm}\operatorname{tr} S_- E$ by the same displacement-law domination. Cauchy–Schwarz now proves
$$
 \frac{(\operatorname{tr}(S_+-S_-)E)^2}{\operatorname{tr} S_- E}
   \le \operatorname{tr}W E,\qquad
 W=e^{C_r m}\delta^{2m-2(r-1)} w^{2k}
             \int L_z\otimes L_z\, g^2\,dP_*,
$$
with trace at most $e^{C_r m} a^{2m} w^{-2\ell}\delta^{-2(r-1)}$.

The proof after (P6) works verbatim with the new generating tests. In detail use $2S_+-S_-+W$ for the squared positive probability divided by the negative probability, tensorize on generating tests, then extend by sums, limits and partial trace over missing photons. Restoring the independent residual shifts by local random unitaries preserves the cone. Averaging over erasures and testing gives (W1) when $R_1=R_Z>\Delta$. If $R_1=R_2$ the lower bound follows already from the joint lower bound in (P1). One member per pair attains the upper bound.

For Theorem 10 condition on each residual variance fraction. For $P\le1/2$ remove the residual first. If the surviving common radius dominates, the present proof applies within the same exponential constants. Otherwise the clean scale suffices. For $P>1/2$ remove the common part and apply the independent Gaussian bound even for joint measurements, since the independent radius is within a fixed factor of $\sigma\sqrt m$. For tensorization, in the cases where an unrestricted lower bound was used, (8) of THEORY applied to two independent photons gives the same squared difference inequality with $W=4YY^*$ by Hilbert–Schmidt Cauchy–Schwarz, as in TIMING §2. All bounds are uniform in the conditioned values and therefore combine as before.

**Scope.** The rank-two consequence and the order-two HOM advantage are compatible. The factor $\delta^{2(r-1)}$ in (W1) is small at fixed $m$ and sufficiently small width. In contrast, as $m$ grows any fixed reduction in the degree costs only $O_r(\log(m/\Delta))$ in the logarithm. The growing-order distinction is between bounded and increasing rank, even when every optical circuit sees just two image photons at a time.

