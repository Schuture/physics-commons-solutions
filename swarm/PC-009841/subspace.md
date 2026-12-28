# Keeping the support of the residual measurement

**Proved analytically.** We give a sufficient scalar inequality for the **physical** TV problem at fixed $\beta>1$. We verify it in [weak.md](weak.md) analytically for all sufficiently small fixed squeezing at any fixed positive filling, and in [scalar.md](scalar.md) with computer assistance for all fixed $\beta>1$. In particular the proof handles the examples of [opposite.md](opposite.md). The reason is that the complementary measurement has an exact support constraint in addition to centering. We can condition on its whole support before expanding the rotation.

## 1. Sufficient condition

Use $x,\lambda,\alpha,p,\nu_i$ of recenter.md, the target empirical field and bit law, $D(b,v)$ of packet.md, and
\[
 \begin{split}
  F(v)&=\tfrac12 D(\alpha,v)+D(p,v)-D(1,v),\\
  b(v)&=(1+\alpha/v)((p+v)/(1+v))^2,\qquad
       B_p=x(1+x/p),\\
  I_p(y)&=2D(p,x)-D(p,x+y)-D(p,x-y).
 \end{split}
\]
Let $x_*$ be the minimum point of $b$ from spectrum.md and use the notation
\[
         F_c(v)=
             \begin{cases}F(v)&v\le x_*,\\
                      F(x_*)+(v-x_*)F'(x_*)&v>x_*.
             \end{cases}
\]
Then $0<x<x_*$ by (1) of fixedplane.md. In the next expression $H_\varphi=(e^{i\varphi}a_1^\dagger a_2+e^{-i\varphi}a_2^\dagger a_1)/2$ and $\mathcal N$ denotes total number on the two colors. Put
\[
 G(\delta,\sigma)=
       \max_\varphi\mathbb E\log\operatorname{tr}
                       \nu_i^{\otimes2} e^{\delta\mathcal N+\sigma H_\varphi}.
\]
Take the maximum **after** averaging. In fact one can set $\varphi=0$. For $T=\exp(\delta I+\sigma\sigma_x/2)$ with the off-diagonal of phase $\varphi$, the site trace of $\Gamma(T)$ expands into a sum over the two numbers of transferred particles. For each pair of numbers its coefficient at zero phase is a squared modulus times positive factors, since the two local states are equal. To verify this, write $T_{11}=T_{22}=b$, $|T_{12}|=d$ and expand the coherent kernel into the two cross exponentials. The coefficient of $d^{i+j} e^{i(i-j)\varphi}/(i!j!)$ is $|\operatorname{tr}\nu_i (a^\dagger)^i b^N a^j|^2$, with the site subscript held fixed here. Absolute convergence follows by Cauchy–Schwarz followed by the binomial theorem with $b+d$ below the exponential moment radius. This also gives domination for taking the phase maximum.

Here is the condition. For every $0<y\le x$ there must exist real $\delta$, $\sigma\ge0$ with $a e^{\delta+\sigma/2}<1$ such that
\[
   F_c(x-y)+F_c(x+y)-2F(x)+ I_p(y)
                     +G(\delta,\sigma)-2x\delta-y\sigma<0 .       \tag{1}
\]
When $\sigma=0$ the phase is immaterial. As in the finite tilt proof of packetspin.md, strictness gives a finite list with a fixed gap on each closed interval away from zero. The condition holds in an interval about zero with a negative quadratic bound at **all** fixed points in question. Indeed let $A=-1/(2F''(x))$. By (4) of fixedplane.md,
\[
                 \frac1{2A}>\frac1{B_p}-\frac1{C_+},
                       \qquad B_p\le C_+<2B_p .                 \tag{2}
\]
Use the transverse variance of recenter.md with $\delta=0$ and $\sigma=2y/C_+$.

The function $F_c$ is at most $F$ above $x_*$ by convexity there. Thus (1) is no stronger than the unconditioned rate test of packetspin.md. A useful weaker upper bound on the first three terms **involving $F$** in (1) is
\[
                       F(x-y)-F(x)+y F'(x),                    \tag{3}
\]
by concavity of $F_c$ and the tangent at $x$. This version, which ignores the entire upper number tail, will be used at weak squeezing.

## 2. The exact support and the conditional rotation

Work on the three-mode records of packet.md. Denote the complex residual space by $Q$ as there and $B=m-3$. Let $P_{\rm c}$ denote projection onto the clicked sites. Set
\[
                      E=Q\,\operatorname{ran} P_{\rm c},
                                  \qquad h'=\dim E .
\]
On our records $h'=h-1$ where $h$ counts the clicks. Indeed $M$ is supported on those sites. On the vacuum sites the restrictions of $A$ and the additional direction orthogonal to $M,A$ have a nonsingular limiting Gram by the joint law, with the usual length normalizations. So $M$ spans the whole intersection of $P_0$ with the clicked space. This also gives a fixed singular value gap for the nonzero singular values of the map from the clicked space to $E$.

The operator $X$ in (2) of packetspin.md is supported on the Fock space of $E$ on both sides. On a coherent input $z\in Q$ the scalar exponential multiplying the output of the tensor of site maps is exactly one by $h_{\rm trial}\in P_0$ in (7) of packet.md. At a vacuum site the projected coherent output is independent of its amplitude. Thus the entire operator on input kets depends on $z$ only through the clicked coordinates. In particular it takes a vacuum bra on the orthogonal complement of $E$ in $Q$. This proves the claim by the coherent series. We use this on the central integrands after the additional-mode cutoff was removed in curvature.md, and in the local moment bound of transfer.md. No approximation is involved in this support property.

Reveal the plane $V^\dagger E$ under the conditional Haar completion. It is uniform, leaving a Haar rotation inside $E$ after selecting plane bases. For an even $r$ let
\[
         T_r=\frac{D_r(B)}{D_r(h')}
                  \|\Pi_{\operatorname{Sym}^r E}\Gamma(V)\chi_r\|^2 .
\]
It has mean one and is exactly the containment likelihood of containment.md with $B,h',k-2,r$ in place of the corresponding sizes and count. The projected vector after normalization is the $r$-particle sector of a pair matrix whose squared singular values $\lambda_i$ before the common squeeze are those of the active pair compression to the plane. Write $\tau_r$ for its normalized ket, allowing any definition if its norm vanishes. Then (2) of packetspin.md equals $\sqrt{T_r T_s}$ times the corresponding scalar with dimension $h'$, the new input kets and a uniform internal rotation. All of these assertions follow by projection of the pair polynomial and the elementary symmetric-power twirl. The change in $B,h',k$ by bounded integers has no effect on the limiting rate and strict inequalities.

For $r/m$ in a sufficiently small fixed neighborhood of $x$ and sufficiently small fixed record tolerances,
\[
                               \mathbb E T_r^2\le m^{C}.         \tag{4}
\]
Indeed use the three-spin calculation in Section 1 of separation.md with the actual ratios at size $B$. The log rate comparison there is nonpositive **at those very ratios**, since $F''$ is strictly negative there. The input bound by the real-rotation invariant line in Section 1 of twocopy.md or (2) of fixedplane.md and the two exact dimension formulas have Stirling errors $O(\log m)$ uniformly up to both end spins. This yields (4) after summation.

## 3. Input spin estimates

We give the conditions used on the uniform plane. Outside probability $e^{-c m}$ for any chosen sufficiently small fixed tolerances we have the upper edge bound $\lambda_1\le b(x_*)+\epsilon$ and the trace limits of (2) of spectrum.md at finitely many fixed points above $b(x_*)$, with arbitrarily small fixed errors. Use Section 1 of that file. For the trace assertions the functions are capped with slack and concentrate exponentially, and continuity permits derivative estimates by difference quotients with bounded higher derivatives. The assertions hold simultaneously for the neighborhoods used in the argument by compactness and continuity as in fixedplane.md. We use some sufficiently small fixed neighborhoods of $r/m=s/m=x$ at each physical point.

For $N=(r+s)/2$ let $\kappa$ give mean count $N$ to the Gaussian with squared pair amplitudes $\lambda_i/\kappa$, as in Section 2 of fixedplane.md. Then $\kappa$ is arbitrarily close to $b(x)$, strictly above the largest squared singular value by a fixed margin, and the variance divided by $2m$ is arbitrarily close to $A$. For $r,s$ in the central windows, the probabilities of these two counts in this Gaussian are both bounded below by inverse powers. Tilt separately to each count, costing $O((r-s)^2/m)=O(\log m)$ in log by Taylor with the uniform variance and derivative bounds. At the tilted mean use the elementary local estimate in that section. In (7) of transfer.md only $r=s$ is needed at the slightly greater deviations from $x$, so these probabilities again have polynomial lower bounds.

As in (2) of fixedplane.md, the input spin distribution is bounded by a polynomial times the product of the count probabilities at $N-J,N+J$. This works with $r\ne s$ as in packetspin.md, by first taking the real rotation invariant line at combined total $2N$ before projecting to the two counts. At small spins use the Chernoff estimate with exponent $-(1/(2A)-\epsilon)J^2/m$ as in (2) there. At $J/m=y$ bounded away from zero take the lower-number tilt as in (3) there, and for the upper use $\kappa'=b(x+y)$ when $x+y<x_*$, or $\kappa'=b(x_*-\epsilon')$ for $x+y\ge x_*$ with small fixed $\epsilon'>0$. More precisely a tilt to a fixed density $z'\in(0,x_*)$ gives the tangent bound
\[
                    F(z')+(x\pm y-z')F'(z')-F(x)
                                          \mp y F'(x)
\]
for the individual log probability divided by $m$, up to arbitrarily small errors. This follows by integrating the trace as in fixedplane.md, with tilt $\frac12\log(\kappa/b(z'))$ and the limiting derivative equal to the smaller inverse of $b$. Only a compact interval strictly above the edge is used for each trial, so finite trace tests by a fixed mesh suffice. Taking infima over trials yields exactly the first three terms in (1) involving $F$, after adding the two bounds. This includes $x-y=0$ by approximation from the right. A fixed finite selection suffices on compact sets with strict gaps. This proves the desired input estimates. In particular for the input alone there is exponential decay at every spin beyond a fixed positive fraction by the lower count tail.

## 4. Upper moments, rotation truncation and cost

On the plane event just specified, repeat the estimates in packetspin.md with dimension $h'$, $B_0$ there replaced by the actual version of $B_p$, and input estimates from Section 3 here. The small-spin gap and upper bound $C_+<2B_p$ are (2) here. The measurement trace and its complex-angle tests are exactly the old ones. Indeed the inclusion of the additional spatial vacuum modes commutes with every color rotation, so the color transform and spin projections on the supported operators are identical in either space. Conditions (1)–(2) thus supply (5)–(6) of packetspin.md with the new dimension. For the perturbed diagonal calculation in (7) of transfer.md we can decrease the fixed local neighborhood after fixing the spin gap and list of tests, exactly as there. Consequently the original normalized scalar on the smaller dimension has polynomial second moment on the central integral, and its harmonic truncation has arbitrary inverse polynomial mean-square error over the internal rotation. The omitted difference-count bound remains the same.

For the $(1+h_0)$ moment with some fixed $h_0>0$ in (6) of transfer.md, on good planes the conditional estimate (7) there acquires the factor $T_r^2$. Average by (4) here. On excluded planes the first moment of the squared vector norm has an additional exponential saving compared with (9) of packet.md. The mean over the internal rotation in that formula includes only $T_r$ times the same trace by support and irreducibility. Thus use Cauchy–Schwarz with (4) and the exponential plane probability. Here the mean bound can take the optimizing trial and the complex angular contour of curvature.md. The crude bound $e^{Cm}$ on the ratio to $W_*$ allows the same interpolation to the required small positive $h_0$. All other exponentially small errors in curvature.md are handled in the full conditional Haar mean with that crude bound. This proves the required moment and permits discarding bad planes for the approximation theorem at arbitrary inverse polynomial accuracy. More explicitly clip the returned estimate at a fixed sufficiently high power of $m$ times $W_*$ as in Section 3 of transfer.md. The clipped estimator on a bad plane costs an exponentially small amount, and the true windowed mass there is exponentially small by the moment just proved. On good planes the scalar mean errors after the factor $\sqrt{T_r T_s}$ still have the required size by $\mathbb E\sqrt{T_r T_s}\le1$. No plane test is needed by the algorithm.

For computational details, the measurement integrals of packetcost.md can be used exactly as written with the formal variables restricted to $E$ and the harmonic projection and binomial divisors using $h'$. Orthogonal restriction costs at most one. The input tensors are those of the normalized projected pair state on this space, so (1) of packetcost.md follows from Section 3 here and its proof by the real transverse boost. One may avoid normalizing the projected ket in the algorithm. Use the compressed pair matrix in the ambient output coordinates on each leg, with the same original ket normalizations as before compression, and use the prefactor $\sqrt{D_r(B)D_s(B)}$ in the original scalar before expansion on $E$. This implements exactly the product of the normalized formula and $\sqrt{T_rT_s}$ by linearity. In particular no division by an arbitrarily small sector norm or choice of a Takagi basis is required. The projection onto $E$ can be computed by inverting the restriction of $P_{\rm c} Q P_{\rm c}$ to the clicked space orthogonal to $M$, by the gap in Section 2, then using the usual Gram projection formula. The finite-precision estimates of packetcost.md still apply. This proves (1) of transfer.md and the full sampling result under the scalar condition (1) here.

