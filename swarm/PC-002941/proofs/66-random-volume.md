# 66. Maxwell linewidth with a random number of clusters per cube

**Proved.** We give the changes needed for (19.4)–(19.5) in the example (64.1). There are three issues. The geometry has a bounded but random number of clusters per cube. The radius of influence of a resampled input has a tail estimate in probability. Finally the strict static fluctuation has to be checked at the specified fixed contrast.

## 66.1 Blocks, changes of one label and the covariance identity

Use the integer-cube implementation of Section 64.1. A label is the entire iid input at a cube. One may add an independent uniform origin for the stationary space, with no change to the stationary field law. This also gives the representation (12.1) with a single label type. Group the balls by the cube of their original anchors, in the same slots used in Section 64. Include zero blocks on unused slots in the matrix $M$ of (20.1), and zero plane data there. Its inverse $B$ is identity on the unused slots. All misalignments between a physical unit cube and these indices are bounded by a fixed constant. One can use the enlarged cluster index instead of the physical cube in mixed norms on the balls. Each norm bounds the other up to constants, by a sum over only boundedly many neighboring indices.

Thus the estimates (11.6), (20.2)–(20.6) and the mixed-norm bounds of Section 22.1 hold. In the proofs, replace the number of balls per cluster by the bound on the number of balls in one slot list. Use a fixed larger neighborhood in the near terms of (20.3), with minimum inter-ball distance $\gtrsim a$ also across lists. In the distant part the lattice convolution is preceded by summing ball integrals over occupied slots per index and followed by repetition of a constant on the occupied slots there. The resulting norm factors are bounded by $C\sqrt f$ at either end. This proves (20.3) with the same smallness since $f a^{-d}=O(\sqrt a)$. In particular no large-$p$ estimates on the self inverse in a physical ball have been presumed for (20.3). The near-$2$ estimates in (11.6) and Section 22 use only bounded multiplicity, summable high tails at fixed scale and the $f$ gain from two restrictions. The proof for (19.7) uses the same bounded multiplicity.

For a single resampling, the volume in (12.2) now has the random bound (64.2). Use Hölder first in space with exponent $r'>2$ for each field. In probability use exponents $6,6,6$ for the two field norms and the factor $d_j^{1-2/r'}$ to get an $L^2$ bound rapidly decreasing in the distance. The bound with just one field in the changing set follows the same way. When a difference of fields converges in $4,r'$ norm, take probability exponents $4,6,12$ to retain a rapid factor. The estimate applies also to the indexed indicator of a cluster list by Section 64.2, summing over a fixed physical enlargement. In the iteration for (12.3), convergence of its inhomogeneous term in global joint $L^2$ needs a uniform moment on the iterates. Here the contraction (11.7) gives a uniform stationary $L^{r_1}$ bound for some $r_1>2$. Use Hölder on the product of probability and one cube with the changing-set measure $\mathbb E d_j$ to bound the tails, and local $L^2$ convergence for a fixed finite region. This supplies the assertion also for (12.3).

Now (12.4)–(12.6) and the spectral bound for $Z_0$ apply. The continuity in (12.5) follows from (11.6) with the just proved exponents, and the change on the paired input has the correct marginals. In particular (19.10) follows with its $O(\sqrt\kappa)$ error. The same replacement gives (22.3)–(22.4) with the $O(\kappa^{1/8})$ error. At fixed $\kappa$ the differences of (20.7) are summable in $L^2$ over anchor cubes by the estimates below, so (22.5) and hence (22.2) hold. To make explicit why a new indexing creates no term in (22.5), the polarization difference on the whole physical space has the equation there with $I-I'$. The two decompositions by lists can be summed separately **inside the difference** by writing the difference as that of the two list indicators times the original field plus the new list indicator times the field difference. The rapidly decreasing volume estimate and the fixed-$\kappa$ summable bounds prove absolute convergence in the required paired norm. The subtraction of the common mean disappears. The matrices $M_l$ of (12.5) are real symmetric at zero by (12.9) applied also with the two equal end configurations, justified by the paired estimates above.

## 66.2 Higher cumulants with probabilistic locality

Here is the replacement for (20.8). In a mixed difference of $s$ distinct labels use independent original and replacement coordinates. At each of the $2^s$ corners the whole configuration has its original law. Write $q\ge2$ for a probability norm exponent. There are translation-covariant nonnegative envelopes for
$$
 \left\|\Delta_{l_1}\cdots\Delta_{l_s}
           b_j(\kappa u,\kappa v)\right\|_{L^q}
$$
whose sum over the distinct lists is bounded by
$$
          (Cqs)^{Cs}\,\kappa^{-\varepsilon(2s+1)}
                       \quad(s\ge1),\qquad \varepsilon=1/100 . \tag{66.1}
$$
The envelopes are independent of momenta on the compact scaled range and of the parameter on the smaller disk. At fixed $\kappa$ the same assertion of finiteness holds with any fixed spatial moments and fixed momentum derivatives. At order zero the deterministic $C\kappa^{-\varepsilon}$ bound still applies.

To prove this, use the mixed differences of $M$ first. If an input changes an occupied slot or its indexing, bound the block difference by the absolute kernel size. When the two lists are preserved, use the same separated-center derivative estimates as in (20.9). Both bounds for $M_{ij}$ use a majorant $g_\kappa(i-j)$ with mass $O(\kappa^{-\varepsilon})$ by (20.2), including the self term in case of a changed list. Thus the single difference has $L^q$ envelope
$$
            C g_\kappa(i-j)
             \exp(-c\,\operatorname{dist}(l,\{i,j\})^{1/2}/q)
$$
by (64.2). For $k$ differences group the corners into $2^{k-1}$ single differences in the most distant incident label. This gives the same estimate times $2^{k-1}$ with that largest distance. The sum over $k$ labels costs at most $(C q k)^{C k}g_\kappa(i-j)$, by counting at radius $R$ at most $(C(1+R)^d)^k$ possibilities and summing the tail, or maximizing half the exponential times this polynomial. The two endpoint plane factors have the corresponding estimates with a single spatial center. This includes the change of occupancies.

Use the product and inverse difference rules of Section 20.3. Each term has at most $s$ nontrivially differenced factors, using Hölder on these with exponents at most $qs$. All the intervening inverse factors use the deterministic bounds (20.4). Each differenced factor sees the original product marginals at all its corners. For the estimate just proved this is sufficient, since the pair for a single difference differs in just one iid input. The number of summands and the summation over internal locations are exactly those in Section 20.3, giving (66.1) with the stated envelope. The estimates on differentiated factors at fixed $\kappa$ insert polynomial weights along paths, still summable. Distinctness between factors can be dropped in the summation of their nonnegative envelopes as there.

To use Section 21 on finite input sets, replace each $X_i$ by its conditional expectation given the inputs in the set. Mixed differences on those inputs satisfy (66.1) by integrating out the unused coordinates in common and using Jensen's inequality. In Section 21.2 use for each subtracted group a fresh independent array of dummy labels with the correct marginal laws instead of fixed values. The zero-marginal subtraction is still valid by conditioning on the dummy inputs. In each signed term from (21.3), after the telescoping, the arguments for a **single** differenced function have the product law in the labels, and its original and dummy corners are coupled exactly as needed for (66.1). This follows because the different label measures are products even though copies at one label may agree across functions. Bound by Hölder on the $r$ functions with exponent $r$, retaining the total coefficient cost from (21.3). The same tree of Section 21.2 now has $L^r$ envelopes at its vertices. Summing them by Section 21.3 and using $\sum s_i\le2(r-1)$ proves (21.1), since the extra factors $r^{C\sum s_i}$ are permitted. Conditional expectations on increasing finite sets converge in all fixed finite powers by boundedness at fixed $\kappa$ and approximation by cylinder functions. This proves (21.1) for the actual variables, first on each finite sum using the common envelopes. It proves the required finite weighted summability as well. This step avoids assuming deterministic stabilization over all possible Poisson inputs.

## 66.3 Positivity at fixed contrast

Fix a real unit $e$ and vary all $b$'s as in (65.5) using $T(u)=1-d(e^T u)^2$. Let $C_0(s)$ be the static matrix of (11.3) for this modified law at zero momentum. We show
$$
 e^* C_0'(0)e=
       \frac{4d a\nu f^2\alpha_\lambda^2}{s_d}
                   \mathbb E[T(u)^2 (2ab)^{-d-1}]
                        +o(f^2 a^{-d})>0,
       \qquad \alpha_\lambda=\lambda/(1+\lambda/d).             \tag{66.2}
$$
This is a shape derivative at fixed contrast.

Split the static projection at a fixed small $X$ as in Section 29. Use $U=X\lambda I(1+\lambda (1-X^2)\Pi I)^{-1}X$ at momentum zero, with $\Pi(0)=0$. Equation (31.1) gives $C_0$ also for this possibly anisotropic variation. Indeed if $Z=\lambda I(e-\Pi Z)$, then $X Z=U(e-\Pi XZ)$, so $e-\Pi XZ=F_e$ of Section 31.1, and $P_0 Z=P_0 U F_e$. Thus $e^* C_0'(0)e=\langle F_e,U' F_e\rangle$ there. We have $F_e=e+O(f)$ in stationary $L^2$ and $\|U'\|\le C f$ by Section 29.2, using $\rho_{\rm ball}=r/a=a^{1/(2d)}$ and the smaller pair list here. In particular $\langle e,U'e\rangle$ suffices with error $O(f^2)$.

For this constant test use the self inverses and the linear interaction in the calculation of (29.10). The constant ends on a self block give exactly $(1+\lambda/d)^{-1}$ for the free projection. The removed smooth self part and interactions between different clusters cost $O(f)$ in the compressed block algebra and in its derivative, with $X$ fixed. The singular partner block and its derivative have norm $O(f a^{-d})$. Two or more such interactions, including one differentiation, cost $O((f a^{-d})^2)$. Restoring the two constant ends adds the factor $C f$. All these errors are $o(f^2 a^{-d})$ since $f a^{-d}\to0$. Derivatives falling just on the constant ends vanish. The surviving ordered pair sum on each anchor is the derivative of
$$
          -2 f^2\alpha_\lambda^2\,\frac{T(u)}{s_d(2ab)^d}.
$$
The same mean-value property as in Section 29.4 gives this formula exactly for the linear partner term. Taking expectation proves (66.2).

It remains to link this static derivative to the actual covariance (22.2). At $\rho=1$, $u=v=0$ in (19.8) and (22.3), denote the mean matrix of (19.8) by $C^\kappa_0(s)$. For fixed $\kappa$, apply (64.4) to $B_j(0,0)$ of (20.7). The deterministic summable changes for the $b$ variables follow from Section 62.2 and the fixed-$\kappa$ summable inverse difference proof of Section 20.3. No parking site is changed in this derivative. Since the score in cube zero lies in the orthogonal difference space for that label, (22.5) gives
$$
            \partial_s C^\kappa_0(0)
              =\mathbb E[S_0 N^\kappa_0(0,0;1)] .
                                                               \tag{66.3}
$$
Here there is just one input type including all unused slots. The mean of (20.7) equals $C^\kappa_0$ by its cube partition argument, with $\rho=1$.

For clarity the derivatives on the left converge to $C_0'(0)$ as $\kappa\downarrow0$. For each fixed small $s$ the means converge to $C_0(s)$ by strong convergence of $K(D)$ in (19.6) to $\Pi(D)$ and the uniform inverse bound, including the zero mode. Their second $s$ derivatives are uniformly bounded. To see this in moving-ball coordinates, the self blocks are unchanged. The off-diagonal first and second derivatives have summable majorants uniform in $\kappa$ by (20.2), using at least one spatial derivative and boundedly many close balls with positive separation at fixed $a$. The undifferentiated inverse is uniformly bounded in stationary squared norm by compression. The coordinate identification is unitary in this norm, namely the expectation of the sum of squared ball norms in an original cube equals the stationary occupied squared norm by the same translation of pieces as in Section 65.2. Hence the inverse identity bounds both derivatives uniformly, with no derivatives on the constant inputs or the final ball integrals. The fixed-$\kappa$ justification of differentiating the stationary operators is by those same block majorants. A finite difference of size $h$ now gives error $O(h)$ uniformly, proving derivative convergence.

By (22.4), the right side of (66.3) converges to $\mathbb E[S_0 M_0]$ with the static matrix (12.5) for the single cube label. Thus $\mathbb E|e^*M_0 e|^2$ is at least $|e^*C_0'(0)e|^2/\mathbb E S_0^2>0$. This proves strict positivity in (19.2).

All the estimates of Sections 19–22 needed for Section 23 have now been verified. The static tensor is scalar by isotropy. For the covariance map, (22.1) at $u=v=0$ is equivariant under signed permutations about the center of a cube: the law of the marked anchors and final balls has this symmetry, and each block in (20.7) just groups the anchors in the transformed cube. The ordering of slots cancels in that integral. Hence $\mathfrak C[\mathbf1]=\alpha_*\mathbf1$ as used there. The full averaged matrix at fixed momentum has the larger stabilizer symmetry as in Section 63.3. Section 23 now gives (19.4)–(19.5) with the asserted positive constant.

**Numerical.** [check_mixing.py](../scripts/check_mixing.py) checks (66.2)'s two-body derivative by multipole matching for both signs of contrast, and tests the polynomial factors in the probabilistic envelope. See [output](../data/check_mixing.txt). The combinatorial identity and block estimates also use the small tests linked in Sections 20–22.
