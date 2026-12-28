# Exact likelihood after partial access to the network

**Proved analytically, with a rational implementation of the finite identity.** For a specified prefix or full mask, suppose a classical procedure knowing the mask has made $l_0$ adaptive products with either $U$ or $U^\dagger$. After at most $3l_0$ total matched directions, one can calculate the exact likelihood of the observed transcript conditional on that mask and a fixed photon total. This uses a polynomial in the dimension and in one symmetric-power dimension with $O(l_0)$ modes. In particular the arithmetic cost for photon totals $O(m)$ is polynomial for fixed $l_0$, quasipolynomial for polylogarithmic $l_0$, and $\exp(o(m))$ for any $l_0=o(m)$. The posterior is against Haar on all unrevealed directions. Section 3 gives a quantitative sense in which the leading sensitivity of the true likelihood is captured by $O(\log m)$ matches in the prefix problem. It does not give TV control under replacing the whole unobserved isometry.

## 1. Revealing directions

For a fixed proposed string $s_0$, any adaptive transcript including the coins and the orthogonalized queries under the Haar reference leaves a Haar isometry on the orthogonal complements, as in [adaptive.md](adaptive.md). Enlarge the matched input subspace to the complex span of the real and imaginary parts of the active restriction of each input direction and its inactive restriction. The inactive part need not be split into real vectors. It takes at most $3l_0$ matched pairs in all to learn its image. Use an orthonormal basis of real active vectors followed by an orthonormal inactive basis. This is a valid adaptive enlargement, querying only new complements, and the known images can be changed to this basis by linear combinations. Fix a realized enlarged transcript $\mathcal T$ of $l$ matches with $a$ active. Write $Y$ for their $m\times l$ complex orthonormal output frame and $d_0=m-l$. The unknown map between the remaining $d_0$-dimensional spaces is Haar. The real active input basis change preserves the identical squeezing.

The circuit likelihood of a proposed event is $P_U(s_0)/\bar P(s_0)$. Its conditional expectation at fixed $\mathcal T$ under Haar is the likelihood of this enlarged transcript under the true posterior against the same transcript under Haar. The statement uses the likelihood at the desired conditioning, with the fixed-total probabilities in both numerator and denominator if retaining the total. The enlargement here matters. We evaluate the likelihood **with** the extra information. The original transcript likelihood would integrate over the extra matches.

At fixed total $2s$ the pair-exponential input splits according to $2i$ photons in the known modes and $2j$ in their complement, $i+j=s$. Under the complement Haar twirl, cross terms with different $j$ disappear by phase, and the state on the complement with $2j$ photons becomes flat by the symmetric-power twirl. The unnormalized input sector weights before division by $(k/2)_s/s!$ are $(a/2)_i/i!$ and $((k-a)/2)_j/j!$ respectively, in the rising-factorial convention. Thus we only need a generating series for known squeezed inputs in $Y$ and a thermal complement.

## 2. Formula and cost

Take formal variables $y,t$ for the pair amplitude in the known active modes and the geometric parameter on the complement. Let $\mathcal Y$ be the $2m$ by $2l$ realification of $Y$ in two real components per mode, and $\mathcal Y_i$ its two rows at output $i$. Define diagonal $2l$ by $2l$ covariance $V$ with entries
\[
        \frac{1-t}{1-y}-1,\quad \frac{1-t}{1+y}-1
                \quad\text{at each known active mode},
       \qquad -t,-t\quad\text{at each known inactive mode}.
\]
Use the formal Gaussian moment functional $\mathcal W_V$ on real variables $x\in\mathbb R^{2l}$. It takes odd powers to zero on each coordinate and a power $2i$ to $(2i-1)!!V_{jj}^{\,i}$ for coordinate $j$, with zeroth value one. It multiplies on different coordinates. This is a polynomial operation, including when some diagonal entries are negative. Put
\[
 \begin{split}
 u_i&=(1-t)\exp[-\|\mathcal Y_i x\|^2/2],\\
 H(y,t)&=(1-y^2)^{-a/2}(1-t)^{-d_0}
       \mathcal W_V\left(\prod_{i\in S_0}u_i\prod_{i\in S_1}(1-u_i)\right),
 \end{split}                                                       \tag{1}
\]
where $S_0,S_1$ are the measured vacuum and clicked sites, disjoint, with no factor on unread sites. Then
\[
 \mathbb E_{\rm Haar}[P_{U,2s}(s_0)\mid\mathcal T]
  =\frac{s!}{(k/2)_s}
       \sum_{i+j=s}
         \frac{((k-a)/2)_j}{j!\,D_{2j}(d_0)}
                           [y^{2i}t^{2j}]H(y,t) .                 \tag{2}
\]
Here $D_N(d)=\binom{d+N-1}{N}$ and if $d_0=0$ keep only $j=0$ using $D_0(0)=1$. The formula also covers zero known or residual active inputs.

To prove it, the real covariance of the **unscaled** Husimi coordinates (real and imaginary components multiplied by $\sqrt2$) with these independent squeezed, vacuum and thermal modes is
\[
                  (1-t)^{-1}(I+\mathcal Y V\mathcal Y^t).
\]
For a set $D$ the vacuum probability is
\[
      (1-t)^{|D|}\det(I+\mathcal Y_D V\mathcal Y_D^t)^{-1/2}
                                 =\mathcal W_V\prod_{i\in D}u_i.
\]
The determinant follows by the density at zero as in cycles.md. The second identity follows for positive independent entries of $V$ by Gaussian integration, then coefficientwise by polynomial identity, since at degree $n$ in $V$ only degree $2n$ in $x$ contributes. Substituting the displayed $V$ is valid at the origin. Apply inclusion-exclusion to get (1) after multiplying by the reciprocal normalization of the known squeezed and thermal complement inputs. The measurement preserves total photon number and the thermal complement is number diagonal, forcing identical known-mode totals on both sides. Thus the coefficient in (2) contains the known squeezed weight and the trace over all residual occupations of the given total. The remaining factor supplies the missing weight and normalizes that trace, exactly as in Section 1.

To compute (1) through total degree $N=2s$ in $y,t$, keep monomials of weight at most $2N$ with weight one per $x$ and two per $y,t$. This works since $V$ has zero constant term. There are at most
\[
                    (N+1)^2\binom{2N+2l}{2l}
\]
monomials. Multiplication, Gaussian contraction, and ordinary coefficient extraction cost a polynomial in this bound and $m+N$. When $N=O(m)$ the logarithm of the binomial is $O(l\log(2+m/l))$ for $l>0$. Rational frame data give polynomial bit lengths in $m+N$ and the input bit length. For example clear the entry denominators jointly, take a power $O(N)$ of the resulting integer for the frame products, and use powers polynomial in $m+N$ of $(2N+2m)!$ for all binomial, power-series and Gaussian contractions. The number of expanded terms is at most exponential in a polynomial and each numerator has polynomial bit length. For exact real product queries the complexity assertion here counts arithmetic operations on the revealed numbers. On a supplied orthonormal frame an inverse-exponential additive error can also be obtained by polynomial bit accuracy, by this same coefficient bound applied to first derivatives on the entrywise unit ball. These bounds do not address ill-conditioned choices of query bases by an unspecified external algorithm.

The likelihood without the hidden total uses the ordinary negative-binomial sum in sampler.md. A cutoff $N=Cm$ gives exponentially small **mean omitted probability mass over observed transcripts and outputs** by the negative-binomial tail and the tower property for each proposed mask. There is no assertion of a uniform relative tail bound for rare individual transcripts.

The [finite rational routine](fiber_checks.py) implements (1)–(2) with Python's standard library. The [diagnostic](fiber_checks.txt) compares against expanding the known squeezed polynomial and every possible residual Fock input directly on small rational complex interferometers. It includes genuine mixed sectors with active modes on both sides, inactive directions, partial strings and full strings.


## 3. What the posterior still sees after spectral queries

Here $0<f<1$ is fixed and the total is hidden. For every fixed $\eta>0$ take the score algorithm of [score.md](score.md), including the spectral products in efficient.md and then two extra adjoint queries on the two output vectors in (2) of score.md. Enlarge as in Section 1. This takes $O_\eta(\log m)$ products. On the zero side take no queries. Denote by $\Pi$ projection off the matched **output** subspace, of residual dimension $d_0=m-O_\eta(\log m)$, padding to deterministic size if necessary. We have
\[
                    \limsup_m m^{-2}\mathbb E_{\rm true}
                           \|\Pi S\Pi\|_{\rm F}^2\le\eta,          \tag{3}
\]
where $S$ is the optical score, since both columns spanning the estimate are in the matched subspace. The initial power method can be run to arbitrarily small inverse polynomial error, setting a bounded-norm fallback at a degenerate initialization. Its normalized field error up to sign vanishes in mean square and fourth moment for fixed depth by the deterministic norm bounds. Thus (2) of score.md still applies.

Given the prefix, enlarged transcript and coins in the true joint experiment, the remaining isometry has density $L$ on $U(d_0)$ proportional to the true prefix probability at that completion. Here identify both complements with coordinate spaces by a choice of bases determined by the transcript. The **left** logarithmic derivative of $L$ is exactly $\Pi S\Pi$ restricted to the output complement. This follows by varying only the residual isometry, on which all the adaptive queries and answers stay unchanged. Thus (3) is an average bound on its Fisher information. The following are consequences, with errors averaged over true histories.

1. Reveal an additional fixed number $h$ of independent-of-the-isometry uniform orthonormal input directions in the remaining space, and their images. The joint conditional transcript law of these extra matches is within $O(\sqrt{h\eta})+o(1)$ in mean TV of ordinary Haar matching. The same holds with the roles of input and output swapped.
2. Apply a random conjugate of a fixed traceless skew-Hermitian generator $K$ of Frobenius norm at most one to the residual output space for a fixed time $t$. The mean TV change in the joint law, **including** the independent conjugating frame, is at most $O(|t|\sqrt\eta)+o(1)$. One could for example use a fixed-angle rotation of a uniform two-plane.

For the first, fix an input $h$-frame $X$ and let $G$ be the density of its images under $L$ relative to their Haar law, also viewed as a function on the residual unitary group. It is the right average of $L$ over the subgroup fixing $X$. In right-increment coordinates the squared norm of its gradient divided by $G$, integrated over Haar, is bounded by
\[
                \mathbb E_L\|\mathcal P_X(S_R)\|_{\rm F}^2,
\]
where $S_R$ is the right-increment score of $L$, and $\mathcal P_X$ projects skew-Hermitian matrices off the Lie algebra of the stabilizer of $X$. Indeed the gradient of $G$ lies in that orthogonal complement. In differentiating $G(V)=\int L(VH)dH$, a right increment is conjugated by $H^{-1}$ before acting on $L(VH)$. This conjugation preserves the two subspaces. Cauchy–Schwarz with weight $L$ gives the inequality. Averaging over $X$ now costs at most $2h/d_0$ times the full Fisher information. The projection keeps entries with at least one index in $X$, and the expected squared norm of the columns in $X$ is the fraction $h/d_0$.

Apply the Haar Poincaré inequality with constant $O(1/d_0)$ to $\sqrt G$, whose squared gradient integral is a quarter of this projected Fisher bound. The inequality follows from the log-Sobolev inequality used in [separation.md](separation.md) by expanding at a constant function. The square root can first be regularized by adding a positive constant to $G$. Its variance bounds the squared TV distance to Haar by Cauchy–Schwarz on $|\sqrt G-1|(\sqrt G+1)$. Left and right score norms agree pointwise. Jensen and (3) give the assertion. For the reversed experiment use left averaging.

For the second consequence, the mean squared pairing of a fixed skew-Hermitian matrix with a Haar conjugate of $K$ is at most its squared norm divided by $d_0^2-1$. Indeed the conjugation average of the rank-one operator for $K$ is scalar on traceless skew-Hermitians and zero on the center, with trace at most one. For the scalar assertion any nonzero conjugation-invariant real subspace of the traceless skew-Hermitians contains a nonconstant diagonal by diagonalizing, then every traceless diagonal by permuting two distinct entries and taking differences, then the entire space by diagonalization. Integrate the absolute derivative of $L$ along the fixed flow, translating Haar in the integral, and bound the directional first moment by the root mean square under $L$. This gives the second conclusion by (3).

These are small changes of the residual network in specific metrics. For Haar replacement of the **entire** remaining isometry the same Poincaré proof only gives an upper bound of order $\sqrt{m\eta}$ for TV. The current order of limits cannot make this sufficient.

