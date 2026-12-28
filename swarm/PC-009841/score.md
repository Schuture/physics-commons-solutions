# A rank-two law for the optical score

**Proved analytically.** For the original prefix experiment at every fixed $0<f<1$, the derivative of the log likelihood on the unitary group has an asymptotically rank-two form. It is estimable with the same order of network products as an optimal prediction. In particular we identify the Fisher information density and give an exact sensitivity law for infinitesimal network rotations.

Let $\mathcal D$ be the network and the measured prefix with its actual outcomes. Let $S=S(\mathcal D)$ be the skew-Hermitian matrix representing the score in the convention
\[
      \left.\partial_t\log P_{e^{tK}U}(\text{prefix})\right|_{t=0}
          =\operatorname{Re}\operatorname{tr} S^\dagger K
\]
for skew-Hermitian $K$. Set the score to zero at zero probability. A prefix is taken on a predetermined set of modes whose fraction tends to $f$. Put $q=Q_*$, $z=z_*$ from [efficient.md](efficient.md), $\gamma=1-q$. Then
\[
    m^{-2}\mathbb E\|S\|_{\rm F}^2\to 2zq/\gamma,\qquad
    m^{-2}\|S\|_{\rm F}^2\to 2zq/\gamma\quad\text{in }L^1.         \tag{1}
\]
In the strict regime $f\beta>1$ let $A$ be the estimator field after $j$ nonlinear refinements of efficient.md. At any $a\in\mathbb C$ set $R_q(a)=d\gamma^{-1}\exp(-|a|^2/\gamma)$. Form $B$ by applying the following functions to the components of $A$:
\[
 b(a,\mathrm{vac})=-a,\qquad
 b(a,\mathrm{click})=\frac{R_q(a)}{1-R_q(a)}a,\qquad
 b(a,\mathrm{unread})=0 .
\]
We prove
\[
 \widehat S_j=\gamma^{-1}(B A^\dagger-A B^\dagger),\qquad
       \lim_{j\to\infty}\limsup_m
                  m^{-2}\mathbb E\|S-\widehat S_j\|_{\rm F}^2=0 . \tag{2}
\]
The two nonzero singular values of the score divided by $m$ in the limit are both $\sqrt{zq/\gamma}$, and the remaining sum of squared singular values at this scale tends to zero in mean. The direction of the ambiguity $A\mapsto -A$ cancels in (2). For $f\beta\le1$ take the zero estimator. The result only concerns the leading mean-square scale. It does not assert a bound of order one on the unnormalized error, nor a TV sampling theorem.

## 1. Fisher information from two-site rotations

Use for $i<j$ the two generators with $K_{ij}=1/\sqrt2$ or $i_{\rm imag}/\sqrt2$, $K_{ji}=-\bar K_{ij}$ and all other entries zero, where $i_{\rm imag}^2=-1$. They form an orthonormal basis of the off-diagonal directions for the real Frobenius metric. The diagonal score vanishes by number measurement. Fix such a pair and condition on the network and all prefix observations except those on this pair. For the directional derivative, vary just these two rows. This preserves the likelihood of the other observations exactly. The remaining state $D$ on the two sites is then rotated by the optical unitary with skew-adjoint generator $J=\sum_{a,b}K_{ab}a_a^\dagger a_b$. All fixed moments of its total number are bounded in mean, uniformly in the size. Indeed forgetting the outside outcomes gives the original Gaussian marginal, and one-site number moments are bounded by radial moments of the heterodyne coordinates as in entropy.md.

For any measurement on the pair the directional Fisher information conditional on the outside is at most $4\operatorname{tr}D J^\dagger J$. Purify $D$, differentiate the measurement probabilities and use Cauchy–Schwarz separately in each measured component. On number $n$ the generator has norm at most $n\|K\|$. Thus this conditional Fisher upper bound has bounded second moment by the unconditional fourth number moment. Similarly the second derivative of each pair-outcome probability is bounded uniformly along the rotation by a constant times the conditional second number moment. This follows by differentiating the evolution twice, or by splitting into total-number sectors since these measurements preserve the total.

Remove the two sites from the prefix. Apply optimal.md there and use an independent Haar rotation in the unread space. For the two chosen sites one can therefore use fields $a_i,a_j$ converging jointly in law to independent circular normals with variance $q$. For example, for $q>0$ use the two entries of the leading unit direction scaled by the square root of $q$ times the unread dimension, allowing an independent uniform phase. For $q=0$ use zeros. The conditional vacuum probabilities on the two sites are $R_q(a_i),R_q(a_j)$ up to $o_P(1)$, and the bits are conditionally independent up to $o_P(1)$ in probabilities by the mutual information argument in Section 2 of optimal.md. These marginal approximations also hold at every fixed rotation angle with the correspondingly rotated fields. Indeed the leading eigenspace transforms equivariantly and the rotated circuit has the same joint law with the other outcomes, so any finite list of fixed angles is allowed. Thus the derivatives of the two marginal probabilities equal those of $R_q(a_i),R_q(a_j)$ with fields rotated by $K$, up to $o_P(1)$. First use a fixed difference quotient and then send its step to zero using the preceding second-derivative bounds and tightness of the fields. The joint vacuum probability on both sites has derivative zero by invariance of the double vacuum, also true for the product $R_q(a_i) R_q(a_j)$. Hence all pair-outcome derivatives have the same limits as for the corresponding independent bit formulas. A site with no measurement contributes the constant one.

The limiting outcome probabilities are strictly positive almost surely since $q<p$. Consequently the conditional Fisher information has the same limit in distribution and in mean as for these rotated independent-bit formulas, using uniform integrability above. Their logarithmic derivative is the inner product with $K$ of
\[
              \gamma^{-1}(b a^\dagger-a b^\dagger)
\]
on the pair, with $b_i=b(a_i,O_i)$ and $O_i$ the outcome or unread type. Indeed it is $2\gamma^{-1}\operatorname{Re}\sum_i\bar b_i(Ka)_i$. In this scalar experiment $\mathbb E[b_i\mid a_i]=0$ and at a measured site
\[
           \mathbb E|b_i|^2=\mathbb E|a_i|^2
                    \frac{R_q(a_i)}{1-R_q(a_i)}
                          =\gamma J_q .
\]
This includes $q=0$. Averaging the pair types with limiting measured fraction $f$ and summing the basis components gives the first assertion of (1), since $z=f J_q$. For $z=0$ all conclusions follow by nonnegativity.

## 2. Cross moment with a polynomial field in the auxiliary experiment

Use the mixed experiment in [iteration.md](iteration.md) with measured fractions $f,g>0$, $f+g<1$. Denote its score by $S^{\rm mix}$, and retain only entries on the nonheterodyne sites, using the projection $\Pi$ onto those sites. For each off-diagonal generator in this block the mean squared score is bounded by a constant by exactly the two-site argument above, with the outside including heterodyne measurements. In particular $m^{-2}\mathbb E\|\Pi S^{\rm mix}\Pi\|_{\rm F}^2$ is bounded. The subblock score has conditional mean $\Pi S\Pi$ given $\mathcal D$, by integrating out the heterodyne observations. The bound and identity use only differentiations of regular likelihoods. Zero-probability outcomes have zero first derivative by nonnegativity. Differentiation under the integral follows also by Cauchy–Schwarz between the optical state and its norm-bounded derivative.

Let a finite polynomial trajectory of (5)–(6) of iteration.md give an output field $A$. On a pair of nonheterodyne sites test the corresponding component of $S^{\rm mix}$ by a polynomial function of their fields and bit outcomes, averaging over a uniform pair of given types. We need the following limiting rule. In the scalar moment calculation write the final field as $a Z+\sqrt v G$ with $Z$ the scaled latent heterodyne variable, $a$ real, $G$ independent circular normal. Suppose $v>0$, $a^2/(a^2+v)<p$. For two independent scalar sites write their fields as $u_i,u_j$ and put
\[
                 \mu=\frac{a}{a^2+v}u,\qquad
                 \gamma'=\frac{v}{a^2+v}.
\]
Given $u$ the mark probability is $R=d(\gamma')^{-1}\exp(-|\mu|^2/\gamma')$. For measured sites draw a bit by this rule, otherwise leave the site unread. Define $b'$ by the same formula as $b$ with argument $\mu$ and probability $R$. Then the limiting cross moment is the mean product of the scalar test and the component along $K$ of
\[
                 (\gamma')^{-1}(b'\mu^\dagger-\mu (b')^\dagger).
                                                                   \tag{3}
\]
The independence is between these two scalar sites before forming the test. We give details because the score itself is not a polynomial.

First take the positive channel of iteration.md with parameter $\lambda$ in a small fixed interval $[0,p/2]$. Generate $Z=U\xi$ as there. On a nonheterodyne pair the directional density derivative in the cross moment can be taken by differentiating just the two label weights at fixed $\xi$. The other labels and heterodyne coordinates are unchanged, and the test multiplies the derivative without being differentiated. Let $F_\lambda(x)=d_m(1-\lambda)^{-1}\exp[-\lambda |x|^2/(1-\lambda)]$. One differentiated factor in a vacuum term is
\[
          -\frac{2\lambda}{1-\lambda} F_\lambda(Z_i)
                                  \operatorname{Re}(\bar Z_i K_{ij}Z_j).
\]
For the complementary outcome use its negative. Thus on the positive interval the rule for expectations uses an extra polynomial in the two latent variables multiplied by the vacuum weight and a **difference of the test evaluated at the two possible labels**. This replacement is at the differentiated site only. Equivalently one can use the original test with each site's actual label and multiply by the derivative divided by its label probability. At fixed positive-channel parameter bounded away from $p$ the latter factor for a click is continuous of polynomial growth, since its probability is bounded below. For no click the ratio is already a polynomial. The empirical moment proof of iteration.md applies in this latter representation, including bounded continuous functions of the base latent variables and the labels of polynomial growth in the latent variable. For a uniform pair the limit factors across the two sites in the empirical calculation, by taking products of averages and removing coincidences. In particular no evaluation of the trajectory with a changed label is needed for the limiting argument.

Here is justification of continuation for this calculation. Average the polynomial test times the likelihood derivative first over Haar and the data. For a fixed $K$, left-invariance gives the negative expectation of the explicit directional derivative of the test by integration by parts. This derivative is polynomial, obtained by replacing one occurrence at a time of $U$ or $U^\dagger$ by $K U$ or $-U^\dagger K$ with reported data fixed. Its expansion has polynomial size and bounded degree. The same identity holds at the ideal channel by the physical differentiation argument above. The polynomial continuation lemma therefore applies if the limiting cross moment on the positive interval is polynomial. In its scalar form it is indeed polynomial. After expanding in the independent residual normals, the only possible pole is the single $1/(1-\lambda)$ displayed above. The marked site contributes at least one $Z_i$ or conjugate and integration against the marked circular normal of variance $1-\lambda$ either vanishes or supplies at least one power of $1-\lambda$. This proves polynomiality, including the parameters of the polynomial trajectory. The moment result first applies with positive added noise in the trajectory and then at zero by the same polynomial interpolation as in iteration.md.


To evaluate this polynomial at one, integrate at parameters tending to one with $v>0$ by continuity near the stated endpoint. This can be done in the signed scalar integrals, with the differentiated label weights and without division by a signed probability. Given the field $u$, the unmarked $Z$ is a circular normal of mean $\mu$ and variance $\gamma'$. Integrating the vacuum factor at one gives $R$. Integrating its translation derivative in direction $h$ gives
\[
                     -2 R\,\operatorname{Re}(\bar\mu h)/\gamma',
\]
by differentiating the convolution with that Gaussian. The complement has the opposite derivative. At the other site the formal conditional mean of $Z$ given its field and label is $\mu+b'$ by the same calculation as (7) of iteration.md. Therefore summing the two derivative terms gives $2(\gamma')^{-1}\operatorname{Re}(b')^\dagger K(\mu+b')$. The term quadratic in $b'$ has zero real part. This proves (3), equivalently by using the variance-$1-\lambda$ Gaussian integrals before taking the limit.

## 3. Saturation and removal of the pilots

Apply Section 2 after the linear warm-up and $j$ nonlinear refinements of efficient.md in the mixed experiment. The score test uses the final field to form $\gamma^{-1}(B A^\dagger-A B^\dagger)$ as in (2), restricted to $\Pi$. The test uses the **fixed** $q,\gamma$ of the original target prefix. In (3) the limiting scalar field at fixed depths now has $a=q_{t,j}(g)$ and $v=a(1-a)$, so that $\mu=u,\ \gamma'=1-a$.

We justify these substitutions for nonpolynomial functions. At fixed depths, approximate the ideal field by polynomial trajectories as in Section 4 of efficient.md. The mean squared $\|\cdot\|_m$ error can be made arbitrarily small there, with $\|x\|_m=\|x\|/\sqrt m$. For polynomial trajectories the empirical squared norms converge in mean square to their deterministic limits by continuation of the products of empirical moments. For the ideal trajectory the same norm convergence in probability follows by approximation. Its fixed higher norm moments are bounded by those of the initial and heterodyne vectors, since all updates are bounded in norm by a fixed multiple of the preceding norm plus the observation norm. Thus its normalized squared norms converge in mean square as well. For the passage between trajectories, the norm of their difference also has arbitrarily small limiting fourth moment as the approximation is improved. Indeed its second moment is small, and both trajectories have limiting bounded sixth moments of the normalized norms, uniformly along the approximations by the convergence of each polynomial trajectory's norm moments to powers of the scalar norm. Apply interpolation. Each $b$ is uniformly Lipschitz with at most linear growth. Consequently the normalized Frobenius norm (divide by $m$) of the difference of the matrix tests is arbitrarily small in mean square by Cauchy–Schwarz. For a fixed polynomial trajectory the output functions $b$ in the test can themselves be approximated by polynomials in the two Gaussian norms of iteration.md, with convergence of the mean squared normalized matrix error by empirical moment convergence. More explicitly, each squared empirical norm of an approximation error uses a test of polynomial growth and its square uses a pair of sites. Their limiting scalar distributions on their types are Gaussian combinations with determinate moments. As in efficient.md, weak convergence and higher moment bounds therefore permit these continuous tests. The limiting norm of the matrix error is bounded by the single-site root-mean-square error times a bounded scalar norm. These approximations preserve the score cross moment by Cauchy–Schwarz and the uniform Fisher bound on $\Pi$. On the scalar side of (3) continuity follows by the same Gaussian formulas, with $\gamma'>d$ in a neighborhood of each fixed limiting state and all coefficients bounded there. This proves the substitutions.

In order $m\to\infty,t\to\infty,g\downarrow0,j\to\infty$ the scalar $a$ tends to $q$ by efficient.md. Thus the limiting cross moment of the matrix test and the mixed score, normalized by $m^2$, tends to $2zq/\gamma$ by summing the two-generator calculation from Section 1 on $\Pi$. In the same limits the squared normalized Frobenius norm of the test tends in $L^1$ to this constant. Indeed the one-site empirical law gives
\[
          \|A\|_m^2\to q,\qquad
          \|B\|_m^2\to\gamma z,\qquad A^\dagger B/m\to0
\]
on the retained sites. These limits use the scalar mark probability at $a\to q$, the vanishing fraction of omitted sites, and concentration of empirical moments by the same approximation. The Gram limits directly give the trace assertion for this two-vector matrix.

Replace the fields of the mixed calculation on $\Pi$ by the data-only ones in (2). For fixed $j$ the change in their normalized Euclidean norms of the differences, up to a common sign, tends to zero in probability in the preceding three limits by (10) and Section 4 of efficient.md. This gives the same convergence in mean square of the normalized matrix difference. To see the moment control in the iterated limits, at each fixed depth the mixed norms have converging fixed moments, with limiting values bounded uniformly in depth by the scalar trajectory. For fixed $j$ the data-only norms are deterministically bounded after normalization by the $\sqrt{m q_L}$ initialization and the uniform linear growth bounds. This proves the claimed mean-square replacement, using for instance Cauchy–Schwarz and truncation.

The new matrix does not use the pilot observations, so for its cross moment we can replace the mixed score by $\Pi S\Pi$ exactly. The omitted rows and columns of $S$ have normalized squared norm of mean $O(g)$ by the per-generator bound of Section 1. In the data-only test the same omitted entries have mean squared norm at most $C_j g$ after normalization, by symmetry of the unread sites and the fixed-depth norm bounds. The $g\downarrow0$ limit precedes increasing $j$. Hence on removing $\Pi$, both the cross moment with the true score and the second moment of the test converge, in the double limit in (2), to the first limit in (1). This proves (2) by polarization. The Gram limits after the same replacement give the two limiting singular values for the test (orthogonalize $A,B$). Singular values change individually by at most the Frobenius norm of the error. The residual sum of squares is bounded by the error squared by best rank-two approximation, or by projecting off the column span of the test. Together with the mean-square estimate these facts prove all the remaining assertions of (1)–(2).

