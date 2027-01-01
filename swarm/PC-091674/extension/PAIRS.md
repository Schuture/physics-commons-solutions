# A collective advantage from motion shared by just two photons

**Theorem 8. Proved.** The time correlation of a pointing error can change the optimum *measurement class*. A joint two-photon measurement suffices to remove the shared part of the motion at leading order. Even adaptive single-photon measurements cannot generally do this. At fixed width, fixed efficiency and fixed Laplace motion shared within pairs, the respective logarithmic coefficients are **1 and 2**. This concerns arbitrary objects and all the prescribed coordinates, including the odd ones. Merely measuring a difference has a reflection ambiguity.

## 1. Experiment and theorem

Use the incident photon loss, target and interval or disk of [THEORY](THEORY.md). Here source photons arrive in known, independent pairs in distinguishable temporal modes. The two positions within a pair are
$$
 x_1=\Delta U+Z+G_1,\qquad x_2=\Delta V+Z+G_2.
$$
$U,V$ are independent draws from $\mu$. The shared shift $Z$ and the iid residual shifts $G_i$ are independent of one another and the image draws. All three are unreported. The state is the mixture of the product of pupil projectors at these positions. Each photon suffers independent, mode-independent erasure with efficiency $\eta>0$ *before* the permitted receiver. The budget counts both incident photons, including losses. There are no other imperfections in this theorem. All motion laws are known.

Each of $Z,G$ can be zero, uniform on a ball of radius $r$, or have density proportional to $r^{-d}\exp[-(|x|/r)^p]$ with $1\le p<\infty$ fixed, $0<r\le1$. Fixed equivalent norms are allowed for the exponential densities. Take $\mathbb E|Z|^2+\mathbb E|G|^2\le1/8$. Put $R_Z=r_Z m^{1/p_Z}$, with $p_Z=\infty$ for the uniform ball and $R_Z=0$ for no shared shift. Define $R_G$ the same way. Write
$$
 R_1=\max(\Delta,R_G,R_Z),\quad R_2=\max(\Delta,R_G),\qquad
 F_i=(R_i/m)^{2l},\quad a=\Delta/m,\quad l=\lfloor m/2\rfloor .
$$

Let $n_{\rm sep}$ allow even a global POVM separable over **individual photons**. We include all POVMs whose event effects are in the ultraweak closure of the cone of finite sums of products of positive rank-one operators. Thus all finite-outcome local measurements with classical coordination are covered, in any order. Indeed local positive factors are limits of increasing finite sums by inserting finite-rank projections between their square roots, and sums or probability integrals of product effects remain in the closed cone. $n_{\rm joint}$ allows every measurement, without these restrictions. With the uniform meaning of $\doteq$ in THEORY,
$$
 \boxed{\displaystyle
 n_{\rm sep}\doteq\frac{a^{-2m} F_1}{\eta},\qquad
 n_{\rm joint}\doteq\frac{a^{-2m}}{\eta/F_1+\eta^2/F_2}.}        \tag{P1}
$$
The continuous position camera has $\log(\eta n_D)=2m\log(1/a)+O(m+\log(1/\Delta))$. The two-photon term wins when $\eta$ exceeds $F_2/F_1$ at the stated precision. At fixed efficiencies, shared Gaussian motion of fixed positive scale and no residual gives coefficients $(1,3/2,2)$ for joint, separable and camera at fixed width. For fixed Laplace motion they are $(1,2,2)$. Replacing the shared motion by **independent** draws with the same one-photon law gives $(2,2,2)$ in the latter example. At any shared strength the independent residual still needs control, according to $R_2$.

The joint receiver below is a POVM on the *two-photon tensor space*. It requires coherent access to relative and sum pupil coordinates. We do not claim implementation with only passive beam splitters, vacuum ancillas and two counters. The one-photon experiment in [EXPERIMENT](EXPERIMENT.md) has a separate design and prediction.

### Easy directions

One member of each pair gives independent photons. Condition 1 of [MOTION](MOTION.md) holds for their total displacement with radius $R_1$, by symmetry, independence and the moment bounds there, including the case $R_1=m$ where that condition needs no high moment. This proves the separable upper bound by Theorem 7. If desired the $12m$ moment bound holds here also at the endpoint. The camera upper bound follows from the same construction on one member. Clean independent positions on both members can simulate the blurred camera with its correlations by adding the shifts after detection, so [CAMERA](CAMERA.md) with zero jitter gives the lower bound including efficiency.

For the joint lower bound use the same testing pair as THEORY §3. A flag indicating the two erasures is free. Given both detections the state can be simulated from two independent photons affected only by the $G_i$. With one detection it can be simulated from one photon with only the dominant displacement ($G$, $Z$, or zero according to the maximum in $R_1$). Simulate the other shifts by common random unitary translations, independent of $\mu$. In the optical converses of THEORY and MOTION the two hypotheses have (8) with squared perturbation norm at most $e^{Cm}a^{2m}/F_i$ for the corresponding single photon. The proof of (9) works for a product with different $z_j$, with $\sum_j z_j$ in place of $nz$ since $1-\prod(1+z_j)^{-1}\le\sum z_j$. Average over flags using Cauchy–Schwarz on the square root. The expected sum is at most
$$
 n e^{Cm}a^{2m}(\eta/F_1+\eta^2/F_2).
$$
This proves the joint lower bound. The remaining directions are the separable converse and two-photon construction.

## 2. Why separable measurements cannot use the correlation at this scale

If $R_1=R_2$, the joint lower bound already suffices. Otherwise remove the residual motion for this converse. It can be added by independent local operations, which preserve separability of the effects pulled back through them. Put $R=R_Z>\Delta$, $w=R/m$, $\delta=\Delta/R$ and $k=m-l$. The proof works with arbitrarily small $\delta$. It bounds the contrast of product effects even if their probabilities are extremely small.

### A product inequality for pupils

For a pupil vector $v$ define the entire response
$$
 A(s)=\langle v,e_{z+R s}\rangle,\quad
 M_A=\sum_I |[s^I]A|,\qquad S_A^2=\langle v,L_z v\rangle .
$$
Here $L_z=U_z L U_z^*$ with $U_z e_x=e_{z+x}$ and $L$ diagonal in any degree-adapted polynomial pupil basis with eigenvalue $2^{-j}$ in degree $j$. It is positive, with finite trace bounded in the two geometries. Use $B,M_B,S_B$ for a second vector $v'$. For every $i$, the degree-$i$ coefficient sum is bounded by $S_A(CR)^i/i!$. Indeed a monomial of degree $i$ in $t$ has pupil norm at most one and is supported in degrees through $i$, costing at most $2^{i/2}$ in the inverse square root of $L$. Use Cauchy–Schwarz and the multinomial theorem. Consequently
$$
 M_A\le e^{Cm} S_A,\qquad
 \sum_{|I|\ge k}|[s^I]A|\le e^{Cm} w^k S_A .                     \tag{P2}
$$
The second bound follows by extracting $(CR)^k/k!$ from the exponential tail and $k\ge m/2$. The functions vanish identically only for zero vectors, by polynomial density. We omit such vectors.

Let $Y$ be uniform on a fixed box $[-\kappa,\kappa]^d$, $0<\kappa<1$, and $|u|,|v_0|\le1$. For a constant $C_0$ depending on the box and a sufficiently large fixed $C_1$ we prove
$$
 \left(\mathbb E|A(Y+\delta u)B(Y+\delta v_0)|^2\right)^{1/2}
 \ge e^{-Cm} M_A M_B
  \left[\min(1,M_A/S_A,M_B/S_B)\right]^\nu,
 \qquad \nu=\frac{C_0}{\log(C_1/w)}\le1/2 .                     \tag{P3}
$$
For polynomials through degree $D\ge1$, the left side is at least $e^{-C_2 D}$ times the product of their coefficient sums before translation. Indeed the inverse translations have coefficient $\ell^1$ norm at most $2^D$ on each monomial. The geometric mean argument for (M3) in MOTION bounds the coefficient norm of a product below by the product of the two norms times $e^{-C D}$ (use the largest coefficient of each polynomial). The coefficient bound on a fixed real box in THEORY finishes the assertion, including conversion of $\ell^2$ to $\ell^1$.

Put $\lambda_0=\max(0,\log(S_A/M_A),\log(S_B/M_B))$. Choose
$$
 D=\left\lceil C_3 m+\lambda_0/\log(C_1/w)\right\rceil.
$$
For $|s|_\infty\le2$ the absolute coefficient tail beyond $D$, with each coefficient weighted by $2^{|I|}$, is at most $S_A( C_4 R/D)^D$ once $C_3$ is large, by the factorial estimate. Choose $C_1$ large first, then $C_3$ so large that $C_4 R/D\le e^{-(C_2+10)} w/C_1$. This tail is at most $M_A e^{-(C_2+10)D}$, and likewise for $B$. The truncated coefficient sums are at least half the full sums. Their product approximation has uniform error at most $3 M_A M_B 2^D e^{-(C_2+10)D}$ on this box. Subtracting this error from the polynomial lower bound proves (P3), with e.g. $C_0=C_2+1$. The constants can be fixed in this order as $C_2$ is independent of $C_1,C_3$. Allowing $D$ to depend on the response avoids a trace-distance truncation that could swamp very small signals.

### Bounding an arbitrary product effect

For each $z$ consider the rank-one product test $E=|v\rangle\langle v|\otimes |v'\rangle\langle v'|$. First hold the common shift at $z$. Let $d(z)$ be the signed difference in the expectation of $E$ between $\mu_+^{\otimes2}$ and $\mu_-^{\otimes2}$. Let $p(z)$ be its negative expectation with **additional** common shift $R Y$. Expanding the two products by telescoping, every term uses the moment-matched difference in one of the two independent object draws. Thus
$$
 |d(z)|\le C\delta^m\big[
        \min(M_A,e^{Cm}w^k S_A)\,M_A M_B^2
       +\min(M_B,e^{Cm}w^k S_B)\,M_B M_A^2\big].                   \tag{P4}
$$
Indeed in $|A(\delta u)|^2$ terms of degree at least $m$ have one index of degree at least $k$, and (P2) controls all such coefficients absolutely. The other term is identical with $A,B$ exchanged.

Apply (P3) before averaging over the negative object to bound $\sqrt{p(z)}$ below. Then
$$
 |d(z)|\le e^{Cm} \delta^m w^k S_A S_B\sqrt{p(z)} .               \tag{P5}
$$
To verify the power in (P5), write $x=M_A/S_A$, $y=M_B/S_B$. The first term after division requires
$$
 \min(x,e^{Cm}w^k)y\max(1,x^{-\nu},y^{-\nu})\le e^{C'm}w^k .
$$
Use $x,y\le e^{Cm}$ and $\min(x,b)x^{-\nu}\le b^{1-\nu}$. The loss $w^{-k\nu}$ is at most $e^{C_0 k}$. This proves the bound for both terms.

For the exponential densities of the theorem, let $P_*$ be the narrower law in MOTION §1. The true $P_Z$ dominates $e^{-Cm}$ times the law of $z+R Y$, $z\sim P_*$, and $g=dP_Z/dP_*$ satisfies $\int g^2 dP_*\le C$, by that density calculation. For the **uniform ball** use instead a common interior box, as detailed below. In the exponential case, integrating (P5) and using Cauchy–Schwarz gives for the actual two output states $S_\pm$
$$
 \frac{(\operatorname{tr}(S_+-S_-)E)^2}{\operatorname{tr} S_- E}
       \le \operatorname{tr} W E,\qquad
 W=e^{Cm}\delta^{2m}w^{2k}\int L_z\otimes L_z\,g^2\,dP_* .         \tag{P6}
$$
Indeed the first factor after squaring is $\int p(z)dP_*$, bounded by $e^{Cm}\operatorname{tr} S_- E$. Here and below the fraction is zero if both probabilities vanish, and infinite for positive numerator over zero. In particular
$\operatorname{tr}W\le e^{Cm}a^{2m}w^{-2l}$.

For a uniform ball take $\kappa$ so small that the centered box lies in the ball of radius $1/2$. In (P3) any common extra translation by a vector of norm at most one in the scaled variable is allowed, since the inverse translation costs at most $3^D$ per polynomial and one may use the Taylor tail on $|s|_\infty\le3$ with larger constants. Thus for every $z$ in the ball take $Y$ shifted by $-z/R$. The resulting $p(z)$ uses the **same centered box** in physical coordinates and is bounded by $C\operatorname{tr}S_- E$. Integrate (P5) with respect to $P_Z$ to obtain (P6) with $P_*=P_Z,g=1$.

### From the test bound to unlimited classical coordination

Set $B_0=2S_+-S_-+W$. By (P6) and the identity $p_+^2/p_-=2p_+-p_-+(p_+-p_-)^2/p_-$, every product test has
$$
 \frac{(\operatorname{tr} S_+ E)^2}{\operatorname{tr} S_- E}
             \le \operatorname{tr} B_0 E.
$$
This extends to sums by Cauchy–Schwarz and to the closure by lower semicontinuity, since all the operators paired with effects are trace class. In particular use an identity factor for an undetected photon. **Before summing**, the inequalities can be multiplied across all pairs on a fully product test, since each right side on that test is nonnegative. This needs no assertion that $B_0$ is positive on entangled vectors. For each missing photon take partial trace on the corresponding factor. If both photons of a pair are lost use the scalar 1. Again extend the resulting test inequality to the whole separable cone. For any finite partition of the measurement outcomes sum over its event effects to get
$$
 1+\chi^2\le (1+\operatorname{tr} W)^{N_{\rm live}}
$$
where $N_{\rm live}$ counts pairs with at least one detection. This also applies to a binary decision event, sufficient to bound total variation. Conditioning on the erasure flags and averaging gives the bound $(1+(2\eta-\eta^2)\operatorname{tr}W)^{n/2}$ for one plus the divergence with flags included. The testing argument of THEORY §3 proves the separable lower bound in (P1).

## 3. Two coordinates of a pair

It remains to achieve the second term of the joint bound. Write $w=R_2/m$, $T=\Delta/\sqrt w$, $b=T/m=a/\sqrt w\le\sqrt a$. For a real direction $\theta$ with $|\theta|\le1$ define
$$
 F(z)=\mathbb E e^{z\theta\cdot U},\quad
 D(z)=F(z)F(-z),\qquad
 H(z)=F'(z)F(-z)+F(z)F'(-z).
$$
Here $F$ is local notation for the directional transform. Both $D,H$ are even. They are the transforms of $\theta\cdot(U-V)$ with weights one and $\theta\cdot(U+V)$ respectively. We will estimate $D,\Delta H$ on the disk $|z|\le4T$. Only real optical settings are needed.

Given both detections, change variables on the two-photon pupil to
$$
 t_1=\lambda(s+t),\qquad t_2=\lambda(s-t),\qquad \lambda=1/4
$$
and restrict to $s,t\in B$. This is an orthogonal restriction followed by change of variables with normalization. Its success probability is $(2\lambda^2)^d$, independent of all positions, by the Jacobian. Conditional on passage, the state for given positions factors into the pupil vectors
$$
 e_{\lambda(x+X)}(t),\qquad e_{\lambda(y+Y+2Z)}(s),
 \qquad
 x=\Delta(U-V),\quad y=\Delta(U+V),\quad X=G_1-G_2,\quad Y=G_1+G_2 .
$$
The relative factor sees only residual motion. The other factor needs at most one power of $y$. Crucially $(X,Y)$ has the law of $(X,-Y)$ by negating and exchanging $G_1,G_2$.

### Observables for the two transforms

For each even $j\le 2m$ we prove existence of two Hermitian tests whose conditional means estimate
$$
 \frac{(\theta\cdot x)^j}{j! w^{j/2}}
              \quad\text{and}\quad
 (\theta\cdot y)\frac{(\theta\cdot x)^j}{j! w^{j/2}}.              \tag{P7}
$$
They have uniform point bias at most $e^{Cm} w^{-3m}a^{4m+1}$ and second moment at most $e^{Cm}$. Averaging over $U,V$ gives the coefficients of $(z/T)^j$ in $D,\Delta H$. Here “test” means a real-valued observation obtained by spectral measurement. The settings are allowed to depend on the motion laws.

Use §2 of MOTION for displacement $X$, with $J=4m$, $H_{\rm pad}=2m$, $D_{\rm pol}=6m$, scale $t_0/\sqrt w$ and target the first polynomial in (P7). The proof of (M3) is unchanged. In the tail estimate the sum above $2m$ is bounded by $\sum_{h>2m}(C t_0 m\sqrt w)^h/h!$, as small as needed exponentially by choosing $t_0$ small. The derivative right side after scaling is bounded in norm by $e^{Cm}$, since the factor $w^{-j/2}$ cancels. Therefore there is a polynomial $q(x)$ solving (M4) with this new target and
$$
 m^i |[x^\nu]q|\le e^{Cm} w^{-i/2},\qquad i=|\nu|\le 6m .          \tag{P8}
$$
Take its even part, still a solution by symmetry of $X$. For the second target use $q(x)\theta\cdot y$, since $\mathbb E Y q(x+X)=0$. The translated mean of these polynomials agrees with (P7) through total degree $4m$ in $x,y$.

Synthesize $q$ on the relative pupil by the balanced operators of MOTION §3 through pupil degree $12m$, accounting for $\lambda$ by a factor $\lambda^{-i}$. Call this matrix $K$. Its norm is at most $e^{Cm} w^{-3m}$, but its root second moment on the relative input is at most $e^{Cm}$. In fact each even term of degree $i$ uses only pupil degrees $\ge i/2$ on both sides. The rms response of that part of a plane wave is bounded by $e^{Cm} w^{i/2}$ by Taylor projection and the $12m$ moment bound for $X$ at radius $R_2$. This cancels (P8). For the second factor synthesize $1$ or $\theta\cdot y$ through degree $12m$ with norm at most $e^{Cm}$, **after averaging the common shift**. Specifically synthesize the ordinary dual observable on that pupil, accounting for $\lambda$, and apply the inverse compressed characteristic multiplier for $2Z$ as in (6) of THEORY. It has bounded inverse since $\mathbb E|Z|^2\le1/8$ and $\lambda=1/4$. The averaged point response agrees through degree $12m$ with the desired constant or linear polynomial in its argument $y+Y$. The product test therefore has the required root second moment even with dependence of $X,Y$, by the center norm bound.

For completeness, averaging $X,Y$ can perturb the Taylor match. Before that averaging but after $Z$ the response agrees through total degree $12m$ with $q(x)$ or $q(x)\theta\cdot y$. For derivatives of order $\le4m$ at zero after all shifts, the error relative to (P7) is at most
$$
 e^{Cm} w^{-3m} w^{8m}
$$
by the Taylor remainder proof of (M9), using the $12m$ moment bound for $(X,Y)$. Correct these derivatives exactly on the product polynomial block as in MOTION §3. The tests are monomials of differences in each pupil argument with the scale $\lambda$, still with a right inverse of norm at most $e^{Cm}$ by an inscribed cube. The compressed multiplier for the joint shift has real part at least
$$
 1-2\lambda^2\mathbb E (|X|+|Y|+2|Z|)^2\ge 1- 3\lambda^2
$$
by $\mathbb E(|X|^2+|Y|^2)=4\mathbb E |G|^2$ and the assumed second moments. Thus the correction norm is at most $e^{Cm} w^{5m}$, adequate even by operator norm. The mean through order $4m$ is now exact. Taylor's remainder on $|x|,|y|\le2\Delta$ costs at most $e^{Cm} w^{-3m} a^{4m+1}\le e^{Cm} a^{m+1}$, proving the stated properties of (P7).

### Error of the observed transforms

Split the pairs among polynomially many settings, including the direction grid specified below. Assign zero to failures and divide by the known probability $\eta^2(2\lambda^2)^d$. Form the two polynomials of degree $2m$ from the sample means. Their errors uniformly on $|z|\le4T$, maximized over the directions, have joint root mean square at most
$$
 e^{Cm}\{(n\eta^2)^{-1/2}+w^{-3m}a^{4m+1}+b^{2m+1}\}.                   \tag{P9}
$$
This follows by the triangle inequality, (P7), $|z/T|\le4$ and the Taylor remainder of the true transforms. The latter uses $|\theta\cdot(U\pm V)|\le2$ and $T\le\sqrt{m\Delta}$. Take an image law fitting these two empirical polynomials in the displayed maximum sup norm, using its **true** transforms. The true object is an eligible competitor. For an explicit measurable fit one may enumerate rationally weighted finite probability measures on a countable dense subset of $B$ and choose the first with objective within $n^{-1/2}$ of the infimum. Uniform approximation of the integrals follows from continuity on compact sets, and the disk supremum can be taken over a countable dense set. Therefore the two fitted transforms differ from the original ones by at most twice the empirical error plus $n^{-1/2}$. This fit need not recover the full image.


## 4. Stable recovery including the phase

Let subscripts $1,2$ denote any two images, and $\epsilon$ bound both $|D_1-D_2|$ and $\Delta|H_1-H_2|$ on $|z|\le4T$. We prove
$$
 \big|\mathbb E_1(\theta\cdot U)^j-\mathbb E_2(\theta\cdot U)^j\big|
       \le e^{Cm} b^{-j}w^{-(j\bmod 2)/2}\epsilon ,
               \qquad 1\le j\le m.                              \tag{P10}
$$
Expanding a reciprocal series at zero could encounter zeros of $F$ well inside the region of interest. The contour here avoids them.

First, $G(z)=D_1(z)D_2(z)$ has $G(0)=1$ and modulus at most $e^{4|z|}$. There is a circle of radius $\rho\in[T,2T]$ on which $|G|\ge e^{-C T}$. Here is a proof. Choose $R_0\in[5T,6T]$ with no boundary zero. There are at most $C T$ zeros counting multiplicity in the disk of radius $R_0$. To see this divide $G$ by the disk Blaschke factors
$$
 \frac{R'(z-\alpha)}{(R')^2-\bar\alpha z},\qquad R'=2R_0,
$$
for just these zeros. Each factor has modulus one on the outer boundary and at most $1/2$ at zero. The maximum modulus bound at zero for the quotient proves the count. Now use the same factors at $R'=R_0$ for all those zeros. The log modulus of this zero-free quotient is harmonic, at most $4R_0$ and nonnegative at zero. It is bounded below by $-C T$ on $|z|\le2T$ by the disk Poisson formula applied to $4R_0$ minus this harmonic function, since the Poisson kernel is bounded there by a constant times its value at zero. Each factor on $|z|=\rho$ has modulus at least $|\rho-|\alpha||/(9T)$. The average log of this lower bound over $\rho\in[T,2T]$ is bounded below by an absolute constant, by integrability of $\log|s|$ on $[-1,1]$ after rescaling. Some radius gives the claimed bound for the product. The same lower bound holds on the real segment $[0,\rho]$ since $F(x)\ge e^{-|x|}$ there. On this combined path each $F_i(\pm z)$ and $D_i(z)$ is bounded above and below in modulus by $e^{\pm C T}$.

On the path use
$$
 \frac{F_i'(z)}{F_i(z)}
       =\frac{D_i'(z)+H_i(z)}{2D_i(z)}.                           \tag{P11}
$$
Indeed the sign from differentiating $F_i(-z)$ cancels its corresponding term in $H_i$. By Cauchy's formula $|D_1'-D_2'|\le C\epsilon/T$ there. Other needed bounds are $|D_i'|+|H_i|\le4e^{4T}$. The difference of the two right sides of (P11) is at most $e^{Cm}\epsilon(1/T+1/\Delta)$. Multiply by the bounded quotient $F_1/F_2$ and integrate its derivative starting at zero, along the segment then around the circle, a distance at most $C T$. As $F_1(0)=F_2(0)=1$, this proves
$$
 |F_1-F_2|\le e^{Cm}\epsilon(1+T/\Delta)
           \le e^{C'm} w^{-1/2}\epsilon
$$
on and inside the circle, using the maximum modulus principle on the difference.

For even powers the half power can be removed. If $T\ge1/20$, then $w\ge\Delta/m$ gives $w^{-1/2}\le m/T\le20m$. Otherwise on this circle write the even and odd parts of $F_i$ as $E_i,O_i$. Then $|O_i|\le C T$ and $|E_1+E_2|\ge1$ by $|F_i(z)-1|\le e^{2T}-1$. Since $D_i=E_i^2-O_i^2$, the difference in even parts is at most $e^{Cm}(1+T w^{-1/2})\epsilon\le e^{C'm}\epsilon$ by $\Delta/w\le m$. Cauchy extraction, with $j!\le m^j$ and $\rho\ge T$, proves (P10). This is why measuring just one power of the sum is enough, even at superexponentially small width.

For $j\le m$ the largest factor in (P10) apart from $e^{Cm}$ is at most $a^{-m}w^l$, since incrementing by two increases it, and passing from an odd degree to the next even multiplies it by $\sqrt w/b=w/a\ge1$. Use a tensor equispaced direction grid of degree $m$ on a fixed cube inside $B$. The moment differences in (P10) are polynomials in $\theta$, with coefficients the mixed moment differences times multinomial coefficients. The interpolation and coefficient bounds of [CALIBRATION](CALIBRATION.md) and THEORY imply loss of only $e^{Cm}$ in recovering all moments and converting to the target. Thus (P9) gives root risk at most
$$
 e^{Cm} a^{-m} w^l \{(n\eta^2)^{-1/2}+w^{-3m}a^{4m+1}+b^{2m+1}\}.
$$
The deterministic terms vanish uniformly. For example $a^{-m}w^l b^{2m+1}=b^{m+1}w^{-(m\bmod2)/2}\le b^m$ by $a\le w$, and
$$
 a^{-m}w^l\, w^{-3m}a^{4m+1}
       =a (a/w)^{3m} w^l\le a^{l+1}.
$$
With $n\ge e^{C'm}a^{-2m}F_2/\eta^2$ the statistical term is below the required tolerance. Choose the cheaper of this receiver and one photon per pair. Since the smaller cost and the reciprocal of the sum of reciprocal costs differ by at most two, this completes (P1).

