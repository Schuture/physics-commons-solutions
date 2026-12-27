# 46. From periodic fluctuations to a large block of prescribed labels

**Proved.** We prove the equivalences of Section 45.3. The main point is the direction from a zero limiting variance to an identity for **every** periodic label input, even one with probability zero. A test solely on typical finite boxes would not give this direction.

## 46.1 Local limits and variance

Couple the iid periodic array to the infinite one by taking the labels of the latter on a centered cube of $N^d$ indices. On any fixed finite set of cells, $F_N\to F$ in joint mean square. Here is a proof that does not require a rate of convergence in stochastic homogenization.

Approximate $F,J$ by fields $F_{\rm a},J_{\rm a}$ arbitrarily accurately in stationary $L^2$, of means $\mathbf1,H$ respectively. For the fluctuations use finite sums of smooth annular multipliers applied to bounded functions of finitely many labels and the within-cell coordinate. Apply the gradient projection to the multipliers for $F$ and the orthogonal projection off gradients to those for $J$. The approximation follows from the translation spectral representation. One first removes frequencies near zero and infinity on the centered fields, uses the projection there (the fields already have the required gradient and divergence constraints), then uses density for the input to these bounded multipliers. All resulting convolution kernels are Schwartz. The same formulas evaluated on the periodic labels give periodic $F_{\rm a,N},J_{\rm a,N}$ with the respective mean and constraints, because the multipliers act at the torus frequencies and vanish at zero. On a fixed set of cells these converge to the chosen approximants in joint mean square by locality and the kernel tails. They are uniformly bounded for a fixed approximation. Also $w_N\to w$ there in the cell norm by construction. Thus the limiting cell norm in mean square of
$w_N F_{\rm a,N}-J_{\rm a,N}$ is arbitrarily small. On the torus,
$$
    c_w\|F_N-F_{\rm a,N}\|_2
                       \le \|w_N F_{\rm a,N}-J_{\rm a,N}\|_2
$$
by pairing with the gradient difference and using divergence-free fluxes. Square, take expectations, and use integer shift invariance of the torus law to obtain the same estimate for expected squares on one cell. This proves the convergence by letting the approximation improve. It also proves convergence of $J_N$ locally in joint mean square by boundedness and convergence of $w_N$, and hence $\mathbb E H_N\to H$.

For a resampled label at zero use the same coupling, with the renewed value also common to the two arrays. Denote the analogue of (45.3) integrated on a period cube by $d_N(i,j)$. Then
$$
      d_N(i,j)=N^d\big(H_N(i)-H_N(j)\big),\qquad
      d_N(i,j)\longrightarrow d(i,j)\quad\text{in } L^2.
                                                               \tag{46.1}
$$
The first equality follows by integrating the two terms separately against the periodic gradients and fluxes. For convergence, (45.2) and the change-volume estimate of (12.2) bound the tail of the integral in label $L^2$ by an absolutely summable deterministic majorant, uniform in $N$ on the centered cube since periodic changes are at least the nearest-image distance away. On a fixed finite set of cells the integrals converge in probability by local mean-square convergence and boundedness of weights converging in measure. For example after the fields have been replaced by their limits use integrability of their product and truncate that product at a large magnitude. The integrals on a fixed set have bounded third moments by (45.2), so truncation gives convergence in $L^2$. This proves (46.1).

Order the torus labels as the restriction to the cube of the lexicographic order of Section 12.1. Conditional differences $\mathcal D_{j,l}^{N} H_N$ are orthogonal entry by entry. By (46.1), $N^d\mathcal D_{j,l}^{N} H_N$ is the conditional mean of the translated defect $d_N$ given the original labels through $(j,l)$, integrating out its replacement. For labels at distance tending to infinity from the ordering cut faces of the cube, these conditional means converge after recentering in $L^2$ to $M_l$. To check, represent the translated $d_N$ in a centered cube about the chosen label. The set of preceding inputs in this representation agrees with the lexicographic one on every fixed neighborhood for large enough distance. By (46.1) the defect can be approximated uniformly in $L^2$ for all sufficiently large $N$ by a function of finitely many nearby inputs and the replacement. On such a function the conditional expectations agree. This also proves uniform convergence for the indices a distance at least $\sqrt N$ from the faces. On the vanishing fraction of remaining labels use the uniform $L^2$ bound. Thus (45.4) follows by summing the orthogonal contributions divided by $N^d$.

A second order of the labels is useful. Give each input an independent continuous uniform priority, independent of all the original labels. Condition throughout on all priorities, and use their increasing order in the torus calculation. By the same recentering and finite-input approximation, the covariance formula now has on the right
$$
      \sum_l\mathbb E[M_l^{\rm r} B M_l^{\rm r}],\qquad
      M_l^{\rm r}=\mathbb E\big[d(i,j)\mid
          \text{all priorities and original labels up to the chosen priority}\big].
                                                               \tag{46.2}
$$
Here the origin label of type $l$ is the chosen one. The left side of (45.4) has not changed. This proof uses a finite ordering at each $N$ and only conditional expectation on subsets in infinite volume.

In particular (45.4) already gives one inclusion of (45.5). If all periodic tensors act on $e$ as $H$ does, then $H_N e$ is constant and $A_{\rm fl}e=0$.

## 46.2 What zero variance implies locally

Suppose $A_{\rm fl}e=0$. Taking $B=\mathbf1$ in (46.2) gives $M_l^{\rm r}e=0$ a.s. For any bounded test of finitely many original labels, restrict to the event that the chosen label comes last among those labels and itself. On this event the test is known under the conditioning. The event has positive probability and is independent of the labels and of the defect. Therefore the expectation of the test times $d(i,j)e$ is zero. Increasing the finite sets proves that the expectation of $d(i,j)e$ over the replacement $j$ alone is zero given all original labels. By (12.9) with a third independent value as intermediary, $d(i,j)e$ is the difference of two such conditional expectations. Consequently
$$
                        d(i,j)e=0\qquad\text{a.s.}             \tag{46.3}
$$
The same holds at any site and for replacing any fixed finite set of labels by independent copies. Telescope over the individual replacements, using (12.9) for the finite sequence of samples, which all have the original law. Conditioning on a positive probability event for the new labels preserves (46.3). This is stronger than just one particular martingale difference being zero.

## 46.3 Inserting a periodic block

Fix a deterministic periodic label configuration with tensor $H_b$. For integer $L\to\infty$ replace all inputs inside an index cube approximating $L\Lambda$, $\Lambda=(-1/2,1/2)^d$, by independent labels conditioned to be close to this periodic configuration. Use a common tolerance tending to zero, positive at each $L$, so the event has positive probability by full support. Use primes for the new fields $F',J'$ and weights. By continuity on a compact label cube and the uniform tail assumption, on compact subsets of the **interior** after scaling $x=L y$, $w'$ differs from the periodic weight $w_b$ by $o(1)$ in $L^2$ per cell uniformly. On compact subsets of the exterior, $w'-w$ has this property with stretched exponential decay in $L$. Across the boundary the fields will be used through gradient and flux tests.

The differences $Z_L=F'-F$, $Y_L=J'-J$ are globally square integrable in physical space a.s. for each $L$, by (12.3) for the finitely many changes. They are respectively curl free and divergence free. Thus
$$
     \|Z_L\|_{L^2(\mathbb R^d)}+\|Y_L\|_{L^2(\mathbb R^d)}
                       \le C\|(w'-w)F\|_{L^2(\mathbb R^d)}    \tag{46.4}
$$
by $Y_L=w' Z_L+(w'-w)F$, orthogonality of gradients and solenoidal fields by Fourier transform, and the uniform positive bounds on the weights. These statements are for individual coupled samples outside null sets. The fact that the probability of the conditioning can tend rapidly to zero has no effect on (46.4).

Here and below weak limits refer to the rescaled coordinates $y=x/L$. We can choose a deterministic sequence of coupled samples along which the following hold.

* The original $F,J$ converge weakly in local $L^2$ to $\mathbf1,H$. On each fixed bounded cube the $L^r$ norms of $F$ are bounded.
* The right side of (46.4) in scaled norm is bounded and its part outside $2\Lambda$ tends to zero. Also (46.3) holds for the full change at every step.

Indeed the local averages in the first assertion converge against smooth compact tests in probability, by approximating the cell integrals by functions of finitely many independent labels. The variance of the average for a bounded such approximant is $O(L^{-d})$, and the $L^1$ approximation error bounds that in the average. Replacing the test by its value at each cell index costs $O(1/L)$ in expectation. This also proves the assertion on normalized integrals of $|F|^r$ using (45.2), decreasing $r\le6$ if needed. The old labels keep their original law. Outside $2\Lambda$ the squared source norm tends to zero in expectation by Hölder using the stretched exponential tail in distance to the changed cube and (45.2), summing shells. Inside use the old field bound alone. Take increasing finite collections of test functions from a countable dense set on enlarging cubes, with the norm and tail events, to make the stated choices. Local boundedness then gives the weak convergence.

Extract weak $L^2(\mathbb R^d)$ limits $Z,Y$ of the scaled differences, and write
$$
              P=\mathbf1+Z,\qquad Q=H+Y
$$
for the local weak limits of the changed fields and fluxes. The gradient and divergence constraints pass to all limits. We use the elementary fact that the product of a weakly converging gradient column with a weakly converging divergence-free column converges distributionally to the product of the limits, with local $L^2$ bounds on both columns. To see this take potentials of mean zero on a ball larger than the test support. Curl-free $L^2$ fields admit these locally by smoothing and taking the potentials of the smooth fields on the ball, with the mean-zero Poincaré bound. For completeness the bound on an interior cube follows by averaging successively in each coordinate and the one-dimensional fundamental theorem with Cauchy–Schwarz. One can use such nested cubes throughout. The bounded $H^1$ potentials have a subsequence converging strongly in $L^2$ near the test support by cutoff and Fourier series truncation. Integrate by parts moving the derivative onto the test function. Uniqueness of the product limit gives the assertion.

On the interior of $\Lambda$ apply this argument to $F',J'$ paired with the periodic correctors and fluxes for $w_b$, whose rescaled weak limits are $\mathbf1,H_b$ by period averaging. The two pairings $F_b^* J'$ and $J_b^* F'$ differ by $F_b^*(w'-w_b)F'$, which goes to zero in $L^1$ on compact subsets. Indeed $(w'-w_b)F_b\to0$ in local $L^2$ inside by boundedness, convergence per cell and truncating the fixed periodic $L^2$ field. On the exterior use the old fields instead of the periodic ones. There $(w'-w)F$ tends to zero in local $L^2$ by the local $L^r$ bound. We conclude, almost everywhere,
$$
           Q=H_b P \ \text{inside }\Lambda,\qquad
           Q=H P   \ \text{outside }\Lambda .                 \tag{46.5}
$$
No bound on traces at the block boundary is needed.

The scaled version of (46.3) says the integral of $F'^*(w'-w)F e$ is zero (using symmetry of the defect to orient the factors). The contribution beyond $2\Lambda$ can be removed with $o(1)$ error. The term containing $Z_L$ follows by the two scaled $L^2$ estimates. For the term containing $F$ on both sides, use that $|w'-w|$ equals either zero or $|\lambda|$, so its absolute integral is controlled by the squared source norm divided by $|\lambda|$. Use a smooth spatial cutoff equal to one on $2\Lambda$. The remaining integrand is $(J'^* F-F'^*J)e$, so the gradient-flux product limit on the **whole** cutoff region and (46.5) imply
$$
               \left(\int_\Lambda P^*\right)(H_b-H)e=0 .        \tag{46.6}
$$

The square matrix $\int_\Lambda P$ is invertible. In fact $Z,Y$ are global square integrable gradient and divergence-free differences, so $\int Z^*Y=0$. If $\int_\Lambda P b=0$ for a constant $b$, use (46.5) in the quadratic form of this identity. It gives
$$
       0=\int_{\Lambda^c}(Zb)^* H(Zb)
           +\int_\Lambda (P b)^* H_b (P b) +|\Lambda|\, b^*H b .
$$
Both mixed terms inside vanish by the zero average. Hence $b=0$ by positivity. This proves the claim, and now (46.6) gives $(H_b-H)e=0$. Since the periodic configuration was arbitrary this completes (45.5).

**Numerical.** [check_periodic.py](../scripts/check_periodic.py) compares the variance and conditional single-change sums on finite arrays, with two orders, and tests the invertibility and energy inequalities on an auxiliary tensor inclusion calculation. See [the output](../data/check_periodic.txt). The finite arrays test identities used in the proof. They do not replace the convergence or the large-block step.
