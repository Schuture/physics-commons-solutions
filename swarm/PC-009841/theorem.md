# Polynomial sampling of the full threshold law

## Theorem and conventions

**Proved, with computer assistance.** Fix $0<\alpha\le1$, $0<r<\infty$, $0<\epsilon,\delta<1$. At size $m$ take $k=\lceil\alpha m\rceil$ active inputs with identical squeezing $r$, and vacuum elsewhere. Let $P_U$ denote the joint law of the $m$ ideal threshold results at the output of the supplied lossless interferometer $U$. There exists a randomized classical algorithm of worst-case cost polynomial in $m$ whose output law $Q_U$ satisfies, for **every** $m$,
\[
                   \Pr_{U\sim{\rm Haar}}\{\|Q_U-P_U\|_{\rm TV}>
                        \epsilon\}\le\delta .
\]
The active count is supplied, the fixed physical parameters are efficiently specified, and a polynomial number of input bits per matrix entry suffices. We work in a phase convention in which the pair matrix is $\lambda RR^t$, with $R$ the active columns of $U$ and $\lambda=\tanh r$. A common phase does not affect probabilities. A predetermined choice of active coordinates can be permuted to the first $k$.

The order of quantifiers matters. For each fixed tuple there is one polynomial-time algorithm at **all** sizes. On one side of the transition the proof chooses finite constants, including a switch size, by existence. These are finitely many integers and rational margins independent of $m$ and $U$. The result gives neither a uniform cost in the physical and error parameters nor a recommended finite-size implementation of that branch. The executable reference implementation covers the other branch including the transition. The two computer-assisted sign proofs use [exact integers](certificate.py) and [enclosures with rounding bounds](rounding.md). No claim depends on a fit or on extrapolating observed runtimes.

What follows assembles the proof. The linked sections are parts of the proof, including the detailed estimates and the computational rules. In particular the later estimates in §§3–5 below replace the near-critical restrictions in the first version of the conditional evaluation argument.

## 1. The split and the closed region

Put
\[
 s=\sinh^2 r,\qquad \rho=\alpha s,\quad d=(1+\rho)^{-1},\quad
 p=1-d,\qquad
 \beta=\frac{1+(2-\alpha)s}{(1+\rho)^2}.
\]
The inequality $\beta\le1$ is precisely $\alpha(3+\rho)\ge2$.

For $\beta\le1$ use [containment, §5](containment.md). Propose the physical total $n$ and the support $S$ of a uniform weak composition of $n$. The pair count has probabilities $(1+s)^{-k/2}(k/2)_j \lambda^{2j}/j!$ at $n=2j$. The score $L_0$ is the coefficient of $z^j$ in
\[
                \det(1-zD^\dagger D)^{-1/2},
       \qquad D=(RR^t)_{S,S},
\]
divided by its Haar mean. Accept with probability $\min(L_0,m)/m$, with the stated total and retry caps. The [two-copy calculation](twocopy.md) and [critical rates](rates.md) give the spin estimates in (3) of containment. At equality the second moment can diverge. The one-sided coefficient bound in §§3–4 of containment still makes the normalized score close in mean absolute error to the likelihood of **exact** support. The proof averages over both total and support and discards the total in the output. Its finite test, precision estimates and finite fallback give the claimed Haar quantifier. The only computation used as a lemma here is [the sign check](certificate.txt) in the two-copy calculation.

## 2. The weight problem when $\beta>1$

We prove that for every fixed $B>0$ a randomized nonnegative evaluator, using fresh randomness at each call, satisfies
\[
           \mathbb E_{U,{\rm coins}}\sum_S
                      |\widehat P_U(S)-P_U(S)|\le m^{-B}          \tag{A}
\]
eventually. We allow $k=\alpha m+O(1)$ throughout. Uniformity for a bounded rounding error follows by taking an arbitrary sequence with that bound in all the limits. This error criterion permits both false positives and misses, and controls their **total** mass. It is important that the expectation does not weight the absolute errors by a further factor $P_U(S)$.

Here is the field used in the algorithm. Let $K,\phi$ be (1) of [entropy](entropy.md). Solve
\[
 z=\phi'(K'(z)),\quad z>0,\qquad
 q=1-e^{-K'(z)},\quad a=1-\frac d{1-q},\quad c=1-z.
\]
There is a unique positive root with strict slope, by [optimal, §1](optimal.md), also at read fraction one. In unscaled variables and for trial $v$ near $a$, write
\[
 \begin{split}
     \mathcal K b&=\lambda RR^t\bar b,\qquad R_i(v,A)=(1-v)e^{-(1-v)|A_i|^2},\\
     M_i&=\mathbf1_{\{i\in S\}}A_i/(1-R_i(v,A)),\\
     H_v&=(\mathcal K-vI)((1-v)I-c(\mathcal K-vI))^{-1},\\
     F_v(A)&=A-H_v(M-cA).
 \end{split}
\]
At a root $\mathcal K M=vM+(1-v)A=:C$. This cancels the linear source in the centered representation of [recenter](recenter.md). The limiting empirical law for a typical fit at $a$ is circular Gaussian $A_i$ of variance $q/d$, with conditional vacuum probability $R_i(a,A)$. Let $x$ be the empirical residual photon density in (1) of [packet](packet.md), with $v$ as number parameter, and $\mu=M^\dagger C/m$. At the target law these approach $a(1-z)/(1-a)$ and $\rho-a(1-z)/(1-a)$.

The following is the weight algorithm. Tests have inner and outer margins as detailed in [transfer, §5](transfer.md).

1. Use two fixed prefix fractions below one and above $1/\beta$, with fixed numbers of refinements in [efficient, §1](efficient.md). Each initialization uses a real symmetric eigenproblem on the weighted pair matrix and then finitely many nonlinear filter operations. Divide the resulting fields by $\sqrt d$ to use the variables above. The first initialization is for a distance test up to sign. The second initializes the solver.
2. Scan a prescribed rational grid of spacing $m^{-2}$ on a short fixed interval about $a$. Use damped Newton steps of size $1/m$ to solve $F_v=0$ at each $v$. Use a polynomial cap, bounded inverse and norm tests and residual cutoff $2^{-m^D}$ for sufficiently large fixed $D$. Require both initialization checks, the empirical and basis tests of packet and transfer, and
\[
                   \left|v-\frac{\lambda\sqrt{x(k/m+x)}}{1+x}
                                      \right|\le C_1/m .
\]
   Take the first passing value. Return zero on failure. The grid is independent of the circuit.
3. Compute the matched columns and coherent integral in (4)–(7) of [packet](packet.md). Use only $|n-ks|\le\sqrt m\log m$, residual and matched counts within $K_0\sqrt{m\log m}$ of $mx,m\mu$ in total absolute deviation, and angles with $|\sin\theta|\le K_0\sqrt{\log m/m}$ on the shifted contour of [curvature, §3](curvature.md). In each squared norm retain ordered pairs of splits with residual count difference at most $K_2\log m$. On the space $E$ of [subspace, §2](subspace.md) project the residual operator in each cross term onto harmonic labels $i+j\le\lceil K_3\log m\rceil$. Use the contraction and integration algorithm of [packetcost](packetcost.md) with the restrictions and normalizations of subspace §4. Return the real part clipped to $[0,\min(1,m^{C_2}W_*)]$, with $W_*$ from (8) of packet. No sampling from a distribution of fitted fields, conditional Haar completions or quantum observations is needed.


### Why the fit succeeds

The [entropy law](entropy.md) gives the log likelihood per mode against independent bits under the physical joint law, with limit $\mathcal I(1)$. For arbitrarily small fixed error the two initializations give a close pair and the fine one gives the target empirical law and small normalized residual, initially at high fixed probability. The chain of lemmas is [iteration](iteration.md) for polynomial moments, [forecast](forecast.md) and [prediction, §1](prediction.md) for spectral isolation, [efficient](efficient.md) for removing auxiliary observations, [recenter, §2](recenter.md) for passage to full masks and [transfer, §1](transfer.md) for using both fractions. The auxiliary observations occur only in the analysis.

[Stability](stability.md) controls the complementary Haar rotation, and [field, §§2–6](field.md) proves local invertibility and small compressions to sparse sets, including the two finite-dimensional determinant tests. Its volume bound cancels the cost $\exp(m\mathcal I(1))$ to leading exponential order. An inverse bound for **averages** of derivatives holds in a ball in normalized Euclidean distance. Thus a small normalized residual suffices for the damped solver and for uniqueness on a fixed ball there. The concentration argument (13) of field and the two spectral bounds upgrade the fixed success probability to failure smaller than every inverse polynomial for each fixed tolerance. This uses the neighborhood inequality of [mixing](mixing.md). The strict slope needed for the grid is (4) of [curvature](curvature.md), replacing the near-critical second derivative estimate in [alignment, §2](alignment.md). Sections 3–4 of alignment transfer it and give the grid assertion. Any accepted numerical solution, including on exceptional input, is within exponentially small distance of a regular exact root with looser margins by the contraction argument in transfer §5.

## 3. Which conditional estimates suffice

Fix one grid point. Use scaled field $w=\sqrt d A$ for the integration in (3) of transfer. Let $J$ be the real field Jacobian. Given the field, string and the matched input coordinates $Y$ there, two complex directions are fixed. Reveal the image of a third direction and write $V$ for the complementary Haar map of dimension $m-3$. The labels in [packet, §1](packet.md) are precisely these data. For a root sum the measure on the completion is multiplied by $|\det_{\mathbb R}J|$. The algorithm uses the **actual** completion. The Haar calculations are integrations of its error.

Use two smooth amplitude windows, one on the matched count and one on the count on the additional line perpendicular to $A,M$ inside the matched space. For any exact eligible root, denote by $P_w$ the squared-norm probability in (6) of packet, using these windows **before** the pattern projection, and the indicated total cutoff. Similarly let $P_b$ keep just the total equal to the sum of the nearest even integers to $mx,m\mu$ and use the same two windows, with no total cutoff. Each is at most one because the window operators commute and are contractions. Write $W=W_*$. We need the following three estimates on the records for arbitrarily large fixed $D_1$, some fixed $h>0$ and constants $C$ independent of $D_1$ in the first two estimates.
\[
 \begin{split}
 \mathbb E_V P_b&\ge m^{-C}W,\\
 \mathbb E_V(P_b+P_w)^{1+h}&\le m^C W^{1+h},\\
 \mathbb E_{V,{\rm coins}}|P_w-\widehat P|&\le m^{-D_1}W .
 \end{split}                                                     \tag{B}
\]
Here $\widehat P$ is the conditional evaluation at the given root, prior to imposing its acceptance test on the pilots. The clipping power may depend on $D_1$. We also need the **integrated** window replacement on good roots, negligible true mass of failures and negligible returned mass on exceptional accepted roots.

### Localization

The two vacuum constraints are essential. The ket has no inactive input excitations, and the projected bra has no photons on the vacuum outputs. [Null, §§1–3](null.md) uses the resulting annihilating derivatives and their integration-by-parts adjoints to bound the centered powers of the two count operators acting before the measurement. The bounds are on the integrated squared norms of amplitudes, with the field allowed to depend on the circuit. In [localize, §§1–3](localize.md) the Fourier tails of a smooth cutoff offset the possible variation of the determinant when phases change. Use the **two-phase** version in [curvature, §§4–5](curvature.md). The concentration test for both phases is made on the Haar map of dimension $m-2$ **before** the third image is revealed. Haar disintegration and Markov then give the required conditional bounds for all but an exponentially small fraction of third vectors on common base records.

These lemmas give the integrated amplitude error smaller than every inverse power on the good roots, also for a polynomial list of totals. The multiplicity on those sets is bounded at each grid point by the net and local uniqueness argument in localize §1. Therefore the integrated probability error has the same property by Cauchy–Schwarz and normalization. This applies to $P_w$ versus the true truncated probability and to $P_b$ versus its unwindowed pinned total. For the latter, even a root-dependent choice of the total is harmless since we bounded the sum of squared errors. The omitted total tail for $P_w$ has superpolynomially small total mass uniformly in $U$. Sections 2 and 4 of localize with curvature §5 give the two assertions on failures and exceptions. In particular, small failure probability **on true strings alone** would not justify setting the estimated weights on atypical strings.

### Counts and angles in (B)

At fixed aligned records, the matched count window puts the residual and matched densities in a sufficiently small fixed neighborhood of $(x,\mu)$ for either total restriction. Curvature §§1–4 gives a strictly negative quadratic upper bound about these densities and angle $0$ modulo $\pi$. The statement for distant angles uses the additional count window. The Cauchy bounds with radius below one at distant angles and above one at small angles allow keeping only small angles **without** that second window at exponentially small cost in conditional mean squared norm relative to $W$. Thus for the lower bound in (B) we use [packet, §3](packet.md) at the rounded split on a real neighborhood of zero and its translate by $\pi$. Different splits are orthogonal in the completion mean by its common phase. For the upper bounds use the shifted small-angle contour and the Gaussian bound of curvature §3. This replaces the global count and angle estimate of [radial](radial.md). On reducing to the central windows of step 3 the first amplitude window is identically one. All omitted parts negligible in the first moment with an exponential saving also have a sufficiently small positive moment beyond one by interpolation with the crude exponential upper bound in [transfer, §3](transfer.md).


## 4. Controlling the remaining rotation

The second moment after centering can be exponentially large even at the reference densities. We use the exact support
\[
                     E=Q\,\operatorname{ran}P_{\rm click}
\]
in the complementary space $Q$. This has dimension $|S|-1$ on the records. The site maps of packet, restricted to residual inputs, see only this space. In particular the support statement applies to the cross terms between **different** residual counts and to the perturbed coherent vectors. Condition first on the plane $V^\dagger E$, then use the rotation within $E$. [Subspace, §§2–3](subspace.md) proves that the change in normalization for a diagonal term is a containment likelihood with polynomial second moment. Its proof uses [separation, §1](separation.md) and the spectral edge and transform of [spectrum, §1](spectrum.md). The residual density is strictly below the minimum point of the squared singular-value curve. See the strict Cauchy–Schwarz argument at (1) of [fixedplane](fixedplane.md). This gives a strict margin for the count tilt on a typical plane.

The joint spin bound for the input and the measurement on this space is the key remaining hypothesis. At small spin the strict inequality is (2) of subspace, from [recenter, §3](recenter.md). At positive macroscopic spin it is (1) of subspace. To see where the computational proof enters, write temporarily $v$ for spin divided by the residual count, and $w=x/(\alpha+x),\ P=x/(1+x)$ at the limiting parameters. One trial suffices for the measurement with two color eigenvalues
\[
               s_\pm=\frac{\sqrt{(1\pm v)(1\pm wv)}}{1\pm Pv}.
\]
One takes the better of two upper estimates on the input. [Scalar](scalar.md) gives the reduction and removes common vanishing factors. The [interval verifier](spin_bound.cpp) with [arithmetic proof](rounding.md) treats the two parameter charts and the corner at zero spin on the critical curve. [Thin](thin.md) treats the full remaining ratio $0<a/q\le 2^{-68}$ analytically. The strict bound at $v=1$ yields a finite admissible trial by continuity. This covers every positive macroscopic spin. Only finitely many fixed tests with positive margins are needed away from the small-spin interval at any fixed physical point. In particular there is no need for a uniform margin as the physical point varies.

Use these bounds in [packetspin, §§1–4](packetspin.md), in the dimension and with the input specified in subspace §4. The harmonic inversion for unequal counts uses [rectangular](rectangular.md) and [secondstep](secondstep.md). It gives arbitrary inverse polynomial mean-square error on the good planes after the logarithmic difference and degree cutoffs, in the normalization of the smaller space. For perturbations of the central counts and angles the second moment bound has a loss exponential in the squared scaled distance to the center. Interpolation with the decreasing first moment, as in transfer §3, gives the middle line of (B). Subspace §4 justifies averaging the plane factors, including exponentially exceptional planes. This proves (B) for the exact harmonic truncation, allowing the clipping loss by increasing $C_2$.

Logarithmic degree alone would permit a tensor with superpolynomially many entries. [Packetcost, §§1–5](packetcost.md) replaces the measurement tensor by quadratic exponentials with corrections at a bounded number of sites. It contracts these with the Gaussian input using a bounded number of formal variables as in [logdegree, §5](logdegree.md). The fixed accuracy in the exponent of the error determines the number of corrected sites and the polynomial Monte Carlo cap. The compressed input can be used **without normalizing it**, by subspace §4. This avoids division by a tiny projected norm on an exceptional plane. Consequently (B) holds for the polynomial evaluation, including its coins.

## 5. Returning to the actual circuit

We give the combination of estimates to specify exactly which versions of the transfer lemmas are used. Write $d\nu$ for $dw$ times the density at zero and the conditional measure on all the other record data before $V$ in (3) of [transfer](transfer.md), with a sum over strings understood. At fixed grid point the root sum measure is $d\nu\,dV\,|\det J|$. The clipped log determinant $\mathcal L$ in (4) there has conditional mean $M_0$ and subgaussian deviations of constant scale. It equals $\log|\det J|$ where the inverse bound holds, and dominates it everywhere. For arbitrarily small fixed $\eta$ the total integral of $e^{M_0}W$ against $d\nu$ is at most $e^{\eta m}$, by (5) there. This uses the entropy identity again. This exponential estimate is used only on exponentially rare events.

On the common bases with good third vectors, restrict the $V$ integral to the outer pilot and simultaneous good conditions of [localize](localize.md) with [curvature, §5](curvature.md). Their complement has exponentially small probability. Restrict also to $\mathcal L\ge M_0-\log m$. The first two bounds of (B) and Hölder give
\[
                \int_{\rm restricted}|\det J|P_b\,dV
                                  \ge m^{-C_3}e^{M_0}W .
\]
On integrating the left side we obtain a bounded result. Indeed the integrated window replacement of §3 applies here with looser pilot margins, and the unrestricted single-total probability is at most $P_U(S)$. Local uniqueness and the outer pilot give bounded multiplicity. Thus on these record data
\[
                          \int e^{M_0} W\,d\nu\le O(m^{C_3}).
\]
On $\mathcal L\le M_0+\log m$ use the last line of (B), losing only $m e^{M_0}$ in passing to the root integral. On the complement use the middle bound of (B), polynomial clipping and the subgaussian tail with Hölder, exactly as in (8) of transfer. We get arbitrary inverse polynomial error after integrating on these records. At a given circuit the selected root can be charged to the sum over all eligible roots since absolute errors are nonnegative.

For the rest of the argument apply localize §4. At a rare base the inner pilot event is exponentially rare, and at a common base the bad third vectors are exponentially rare before the determinant weight. Failures of the required simultaneous good conditions among accepted roots on the other bases have the same bound. The returned weight costs at most $m^{C_2}W$. The exponential volume estimate and the determinant concentration above suffice to pay for these events. Use curvature §5 for the version integrating first over the third vector and the completion together. True mass lost on these failures, or on returning zero, is negligible by the amplified success and stability statements of §3. These arguments require no evaluation of the common or rare classification by the algorithm. Summation over the polynomial grid now gives (A).

The order of choices prevents a dependence of the exponential rarity threshold on the final empirical accuracy. Fix stability constants, local windows, scalar gaps and the positive moment $h$ first. Choose the coarse pilot to obtain the distance margins for uniqueness. Fix its site tolerances, the phase tests and exponential rates as in localize §2. Then tighten the record tolerances and scalar interval enough for the volume estimates. Choose the fine pilot after that. Conditional errors can be assigned any fixed powers after the polynomial losses are known. Use the nested choices for $K_0,K_2,K_3$ in packetspin and then the integration accuracy of packetcost. The cutoff on total and the interval endpoints for the count and angle tests allow slack as in packetcost §5. The grid and all loops have polynomial caps, with zero or bounded fallbacks. Field §7, transfer §5 and packetcost §5 give polynomial bit cost, including sufficiently small additive error even on summing over $2^m$ strings. The transfer to exact roots uses margins on accepted checks, so rounding the matrix need not select exactly the same root as an ideal real-arithmetic algorithm.


## 6. Sampling from these weights

Use (A) with $B=12$ in the following procedure, proved in [growth](growth.md).

* Starting from $U_m=U$, successively align the last column to the last coordinate by a unitary update on their span and delete that coordinate. Each $U_j$ is Haar marginally. Use $k_j=\lceil j k_m/m\rceil$, so the count changes by at most one and its rounding error from $\alpha j$ is bounded.
* At constant size $j_0$ (or directly at $m$ if smaller), use finite enumeration to suitably small constant TV error. The construction in [containment, §5](containment.md) uses a total cutoff and the pair polynomial. At each subsequent size $j$ propose appending a vacuum bit to the previous string. Accept with probability the new weight divided by the old weight capped at one. On rejection run $(j-1)^2$ or $j^2$ steps of the old local chain and retry, for at most $j$ trials. On acceptance run $j^2$ steps of the new chain. Use any fallback on exhaustion.
* At dimension $i$, a local step keeps the current string as auxiliary string with probability $1/2$, otherwise flips a uniformly chosen bit to make the auxiliary string. Resample from this auxiliary string and its one-bit neighbors by weights, multiplying the center weight by $i$. Use arbitrary fallbacks for zero denominators. All ratio draws use bounded bits.

By [mixing, §§1–3](mixing.md) the exact local chain has gap $\Omega_r(1/i)$ on **every** network. The consecutive ideal laws, with an appended zero, have uniformly positive overlap since the underlying pair matrices differ by bounded rank. The mass entering any one of the ideal retries from the exact previous law is pointwise dominated by the old law, and the accepted mass of any one trial by the new law. This is why stationary mean errors suffice. Telescoping with exact steps first gives a mean TV cost $O_r(j^{-9})+\exp(-\Omega_r(j))$ per stage including exhaustion and incomplete mixing, by growth §2. This argument also averages fresh evaluator randomness. Growth §3 controls rounding in the nested matrices. For fixed $\epsilon,\delta$ choose $j_0$ so the tail of the convergent sum is below $\epsilon\delta/3$ and the large-size estimates hold. Allocate less than $\epsilon\delta/3$ each to the initial finite evaluation and remaining precision errors. TV contraction and Markov give the asserted probability at each $m$.

All bounds in this construction are worst-case polynomial time, including at matrices for which the output may be inaccurate. The proof needs no sampling at interpolating squeezing parameters. This completes the theorem.


## 7. Stronger error guarantee

**Also proved, with computer assistance.** Both error parameters may be inverse polynomials with any fixed powers. For $\beta\le1$ see §5 of [fixedplane.md](fixedplane.md), which at equality uses the small-window estimate in [continuation.md](continuation.md). For $\beta>1$ use (A) in [excursion.md](excursion.md) in place of §6 above. The new construction uses a reversible chain on layers of increasing dimension and then on layers interpolating two Haar matrices by bounded-rank changes. A Dirichlet energy estimate gives inverse polynomial probability of reaching the top. Reversing the paths proves domination of the arrival subprobability by the top estimated weights. This holds even with erroneous weights in the other layers. In particular the earlier constant-error accumulation at small sizes is avoided. The constants and degree in the proof can depend on the prescribed powers.


**Additional observations.** [Joint counts](marks.md) gives the modifications to also return the total photon number and selected counts, including a sampler in a prescribed pure fixed-number sector. [Mixed detectors](mixed.md) allows a positive fraction of resolving sites in part of the phase diagram. Neither extension is required in the proof of the threshold theorem.

## 8. An additional finite validation procedure

**Proved separately, with computer assistance for eventual success.** The [return experiment](validation.md) gives an alternative with no unknown tuning or switch size supplied to the algorithm. Its preliminary search takes polynomial expected time at each fixed tuple. It uses a [finite one-sided check](audit.md) and [conditional second moments](twirltest.md). This last result concerns an alternative implementation with randomized preliminary work. The worst-case polynomial result of §§1–7 uses fixed constants and is independent of these additional arguments.
