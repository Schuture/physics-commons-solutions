# 45. A periodic test for the bulk linewidth coefficients

**Proved, with Section 46.** There is a way to prove strict positivity of the static fluctuation used for Maxwell without the force estimates in Section 12.3. It suffices to compare tensors of periodic input configurations, with no averaging over configurations. This gives a criterion even when *one-site effects after conditioning* might appear to cancel. We give the precise equivalence and a general scalar result too. Sections 47–49 use the criterion in the wave problem, allowing anisotropy.

## 45.1 Input model

Work in $d=2,3$ with independent identically distributed site labels on $\mathbb Z^d$, allowing finitely many independent types per site. Their spaces are compact metric spaces and the laws have full support on them. An anchored binary indicator $I_j=I(j+\cdot)$ on $Q_0=[0,1)^d$ is a continuous, shift-equivariant function into cell $L^2$ of the label configuration. Suppose the uniform change in this norm on agreeing to distance $R$ about $j$ is at most $C e^{-cR^\alpha}$ for some $\alpha>0$. Include the usual independent translation for the stationary model. In the scalar test below assume the exact gap. For the Maxwell static test it is unnecessary. We refer to (8.1), its Section 14 variant, and the two versions in Section 19 as the ball examples here. All satisfy the input hypothesis by the estimates used for (41.1). We keep the fixed nonzero admissible contrast $\lambda$ and write $w=1+\lambda I$.

Use integer periods of common length $N$ in all coordinates. A periodic choice means a choice of the **labels**, followed by the same infinite-space rule for producing $I$. Periodizing the material cut from a random realization could produce different results. Under the gap assumption the same gap holds on all periodic configurations. Indeed every smooth compact frequency cutoff in the gap annihilates the centered field. The corresponding convolution on anchored lifts vanishes for all configurations by continuity in cell $L^2$, summable convolution tails and full support. Here we include zero for the centered gap, using the constant $\bar I$ of the stationary model. In particular every periodic indicator has the same cell-averaged fraction $\bar I$.

## 45.2 Scalar theorem

Use $V=I-\bar I$ and the stationary Newton energy
$$
        \mathbb E\, V G(D)V,\qquad
        G(q)=\theta_h(q)/|q|^2,
$$
where $\theta_h$ is zero near zero and one for $|q|\ge K$, with smooth transition. Apply $G(D)$ to the right-hand $V$. On each periodic input use the corresponding spatial average over a period, equivalently the energy for the zero-mean inverse Laplacian by the gap. Then
$$
 \sigma^2>0\quad\Longleftrightarrow\quad
       \text{two periodic input choices have different Newton energies},
                                                               \tag{45.1}
$$
where $\sigma^2$ is (10.9). If positive, the conclusion (16.2)–(16.4) holds for the law of Section 45.1 at **any** fixed contrast.

To prove the equivalence use the cell observable $Y_j=\int_{Q_j} V G(D)V$. It is bounded, continuous in the inputs and rapidly local. This follows from the $L^2$ cube block estimates of Section 41.2, splitting at half the distance for the locality assertion. Section 6.2 proves one direction. For the converse, if the periodic averages all agree, the sum of the changes of $Y_j$ over the entire lattice upon replacing a **single** label is zero for every such configuration pair. Indeed read larger and larger centered cubes of the two configurations and extend periodically. In one period cube the sum of differences is zero. Each fixed term converges and the summand is bounded by $C_M(1+|j|)^{-M}$ for every fixed $M$ since the nearest changed input is at that distance up to a fixed factor. This proves the zero sum. Now in (12.1) use the scalar, discrete representation of $Y$. With $\mathcal D_{0,l}$ the conditional difference for the label of type $l$ at zero,
$$
                \sigma^2=\sum_l\mathbb E
                          \left|\sum_j\mathcal D_{0,l}Y_j\right|^2 .
$$
Insert the orthogonal differences into the covariance sum and translate the common input to zero as in (22.5). Absolute convergence follows from the same local bounds. The inner sum vanishes by conditional expectation of the sum of single-label changes, proving (45.1).

In fact the scalar linewidth assertion holds for all stationary laws satisfying the second form of (41.1) with the gap and $\sigma^2>0$. One need only extend the cumulant estimate of Section 16.3. For fixed internal convolution displacements each anchored integral of the at most six translated $V$ factors there is a bounded Lipschitz test of the listed cells in that proof. Telescope the factors and bound an integral of the change in one by its cell $L^2$ norm times a constant. The separation into independent groups of approximants can now be replaced by the factorization estimate of Section 43.1 with (41.1), with at most $6\cdot2^d$ cells per word. This retains $(Cr)^{Cr}$ for the bound in (16.10) since all displacements still have exactly the same absolute kernel bounds. The differentiated estimates and (16.9) use the same argument, with polynomial weights absorbed for each fixed derivative count. All subsequent scalar graph and spectral steps are unchanged. If $\sigma^2=0$, the same proof at that scale gives the point mass instead of a Cauchy density, namely the transform $-1/(m^2\zeta)$ in (16.2). It gives no lower bound at a smaller scale.

## 45.3 Static tensor test

For Maxwell use the stationary static fields of Sections 11–12 at $p=0$. Thus $F$ has mean identity, gradient columns, and $J=w F$ has divergence-free columns and mean $H$. Write $H_{\rm per}$ for the corresponding real symmetric tensor on any periodic input, with periodic gradient corrections of mean zero. These fields exist uniquely by projection and compression as in (11.3), applied on the corresponding space. The tensors have the lower and upper bounds of (11.4). On an iid cube of labels of side $N$, continued periodically, also write $H_N,F_N,J_N$ for these periodic objects.

For the static test assume, for some $r>2$,
$$
       \|F\|_{6,r}+\sup_N
          \left(\mathbb E\|F_N\|_{L^r(Q_0)}^6\right)^{1/6}<\infty .
                                                               \tag{45.2}
$$
The first norm is defined in Section 11.3. This holds in the ball examples for every fixed contrast with $a$ small as there, and for general indicators of Section 45.1 at sufficiently small fixed contrast. Indeed for small contrast the stationary $L^6$ estimate follows by the inverse series using the projection bound, and on tori the same $L^6$ bound per unit volume follows identically. The projection bound is uniform in $N$, either by dilation or by the physical-space transference of Section 11.3 with uniform observation position on a torus of side $N$. Integer shift invariance then gives the sixth moment on $Q_0$. For the ball examples repeat Section 11.3 with the law from iid periodic labels and observation position in a unit cell. The translation action now wraps about the torus and the zero frequency is removed on **each realization**, i.e. use exactly the projection with symbol $\Pi(0)=0$. The projection bounds by transference hold unchanged. The smooth low cutoff estimates are by absolute summation on the periodically repeated lift, with the same expected cell norms. The high kernels have summable tails on just this lift, and distinct balls including periodic copies have the same separation. Thus the occupied-space remainder, self inverses and recovery bounds of Section 11.3 apply uniformly in $N$. This proves (45.2).

Let
$$
   \mathfrak C[B]=\sum_l\mathbb E[M_l B M_l],\qquad
               A_{\rm fl}=\mathfrak C[\mathbf1],
$$
where $M_l$ is the single-label static matrix of (12.5). These real symmetric matrices exist by (12.2), (12.3) and (12.9). For clarity, at $p=0$ the proof of (12.3) needs stationary convergence of its iterates only in some $L^{r_1}$ with $r_1>2$, ensured for arbitrary fixed contrast by (11.7) independently of (45.2). The deterministic bound on changed volume follows by squaring the cell $L^2$ change of the indicator. The other formulas at zero use only (45.2), rapid decay of these volumes and the ordinary static gradient equations. In particular for two samples differing by independent resampling of one label the increment
$$
            d(i,j)=\int_{\mathbb R^d} F_i^*(w_i-w_j)F_j
                                                               \tag{45.3}
$$
is in label $L^2$, with $i$ the original label, $j$ its replacement. The real matrices satisfy $d(i,j)=-d(j,i)=d(i,j)^*$ by (12.9), and $M_l$ is the conditional expectation of $d(i,j)$ given the original inputs through that label in the chosen order.

We claim the following formulas for every constant matrix $B$.
$$
 \begin{split}
          \mathbb E H_N&\longrightarrow H,\\
      N^d\,\mathbb E[(H_N-\mathbb E H_N) B (H_N-\mathbb E H_N)]
                               &\longrightarrow\mathfrak C[B].
 \end{split}                                                               \tag{45.4}
$$
$$
       \boxed{\displaystyle
       \ker A_{\rm fl}=
          \bigcap_{\rm periodic\ inputs}\ker(H_{\rm per}-H).}               \tag{45.5}
$$
Thus if two allowed periodic tensors have nonsingular difference, $A_{\rm fl}$ is positive definite. More generally one can use all pairwise differences in (45.5), since the first limit of (45.4) puts $H$ in the closed convex hull. Formula (45.4) identifies the covariance in the attenuation formula with a limit of computations on random periodic cells. The test uses all output components for each specified input. It is weaker than requiring positivity on all entries or on every scalar quadratic measurement.

**Context.** Compare Duerinckx, Gloria and Otto, [Theorem 2, (1.16)–(1.17), and Proposition 2.9(ii)](https://arxiv.org/pdf/1602.01717) for periodization of the fluctuation tensor and nondegeneracy in the iid random conductance model. Also compare Duerinckx, Fischer and Gloria, [Lemmas 4.1–4.2](https://arxiv.org/pdf/1910.04088) for sufficient conditions and genericity for Gaussian coefficients with integrable correlations. The label-to-indicator rule here may have constrained, infinite-range dependence, and changing one input need not have a fixed sign. We prove both formulas directly in Section 46.
