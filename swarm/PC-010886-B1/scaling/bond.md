# The normalization of a microscopic bond

**Proved.** The pin used in $d_R$ is a hard cube boundary, invisible in convergence of ordinary critical moments without further work. Here is a way of identifying the unit without assuming convergence of a critical model in bounded domains. Use [O1–O10](germ.md) and [N1, N4, N6](screen.md). Compare [D. Goel, Propositions 5.1–5.2](https://hexagonmath.org/pdf/2612.07009v1) for the construction of a regularly varying thermal coordinate.

## V4. The component of a single observation

Define the lattice variables
\[
   L_R=(B_b-g_1)/d_R,\qquad Z_R=\sigma_0/\sqrt{g_R}
\]
and for a continuum observation $F$ separated from zero put
$\Lambda(F)=\mathbb E[A_v(0)F]$ using the radius convention of O3. The vector $v$ is normalized with positive pair coefficient. For a fixed cylinder $F_R$ in the corresponding lattice smears there are positive numbers $a_R\asymp1$, independent of $F$, such that
\[
  \mathbb E[L_R F_R]=a_R\Lambda(F)+o(1),
      \qquad \mathbb E[Z_R F_R]\longrightarrow \mathbb E[\Phi(0)F] .
                                                        \tag{V4}
\]
We allow bounded continuous cylinders, polynomials and fixed real exponentials of linear smears, supported in a bounded set a positive distance from zero. The last point insertion is the one in O1.

For the bond, take a small Euclidean sphere of radius $s$ in the gap. Replace $L_R$ by its conditional mean on a cube shell of radius $\lfloor sR/10\rfloor$. By (A2) and the fixed-increment conclusion used in B3, its limsup norm is at most $C s^{-E}$ with $C$ independent of $s$ (the mesh threshold can depend on $s$). It is mean zero and even. For the even, centered part $F^\circ$ of $F$ use (N6),
\[
 \limsup_R|\mathbb E[L_R F_R]|
        \le C s^{-E}\|\mathbb E[F^\circ\mid\mathcal G_s]\|_2 .
\]
When passing to the even part one can subtract its lattice expectation, or the limiting constant. Fix a sphere of radius $b>s$ still in the gap. Its germ projection of $F^\circ$ transported to unit coordinates has, on further prediction to $s$, the action of $(s/b)^D$. Thus the last bound tends to $C|\Lambda(F)|$ by simplicity (O10). This inference is valid for the cylinders above. Indeed at fixed positive gaps (A2) allows approximation with errors controlled by the $L^1$ norm in the exterior. The stronger $L^2$ truncation and convergence needed for the continuum prediction follow from Wick domination giving uniform exponential moments of linear smears.

Choose $F^0$ to be the product of two nonnegative spin smears of positive integrals in small separated balls away from zero. Then $\Lambda(F^0)>0$ by (O5), and (E1) gives $\mathbb E[L_R F_R^0]\asymp1$. Set $a_R=\mathbb E[L_R F_R^0]/\Lambda(F^0)$ for sufficiently large $R$. Applying the bound to $F-\Lambda(F)F^0/\Lambda(F^0)$ gives the first formula of (V4). For the spin, test first against products of smears. Almost every tuple, including the fixed point at zero, obeys (B1), and the Wick majorant remains integrable with one point fixed. This proves the second formula for polynomials. To extend, the same fixed-shell conditional bound is $C_b$ by (A2) and (A1+), and the continuum functional is bounded by using the single-spin projection. On any fixed finite list of smears polynomials approximate a bounded continuous function in limiting $L^2$. The squared errors against each fixed polynomial converge by weak convergence and uniform integrability. Truncate exponentials similarly. In both parts one may replace a bounded smear test by uniformly bounded step tests converging to it in $L^2$ with the same support gap, by the row bound, approximation on compact ranges and uniform moments. Translations of the centre by a lattice displacement converging in scaled coordinates are therefore allowed. Lattice symmetries allow all coordinate bond orientations, since $v$ is invariant under orthogonal transformations and the test can first be rotated.

## V5. Squeezing by annular fields

Fix $1<b<c<D_0$ and use the max-norm band $A=\{b\le |x|_\infty\le c\}$. Define
\[
  J(t)=\frac{\Lambda(\exp(t\Phi(1_A)))}{\mathbb E\exp(t\Phi(1_A))}.
\]
For $\lambda>0$ let $J_\lambda(t)$ denote the same ratio on $\lambda A$. Dilation gives
$J_\lambda(t)=\lambda^{-E}J(t\lambda^{3-\Delta})$.
In the lattice infinite volume put a nonnegative field $t/W_R$ on the sites with $z/R\in\lambda A$, where $W_R=R^3\sqrt{g_R}$. By (V4) the gain of $B_b$ divided by $d_R$ in this field is
$a_R J_\lambda(t)+o(1)$ at fixed $t$. Here the subscript on $B_b$ denotes the original bond, unrelated to the inner radius $b$.

This gain is increasing in $t$ by Griffiths. It is at most $d_{\lfloor\lambda R\rfloor}/d_R$ by pinning that inner layer to plus. If one also compares with the state in the field pinned plus at radius $\lfloor\lambda D_0 R\rfloor$, that gain is at least $d_{\lfloor\lambda D_0 R\rfloor}/d_R$. The two gains with and without this latter pin differ by a quantity whose limsup tends to zero as $t\to\infty$. Indeed (N1) gives a uniformly small variation distance for the law of the layer at $\lfloor\lambda R/2\rfloor$, comparing these two states. Condition there. The oscillation of the mean of the bond is $O_\lambda(d_R)$ by (A2), and its conditional law has no field inside this layer. This is where a **relative** estimate on the pin cost at the bond scale is needed.

Take any subsequential limit $a>0$ of $a_R$. At $\lambda=1$ the preceding bounds show that $J(t)$ increases to a finite $J(\infty)$. Taking $\lambda=D_0^{-1}$ for the opposite comparison yields
\[
                  aJ(\infty)\le1\le a D_0^E J(\infty).
\]
In particular the limit is positive and every two cluster points of $a_R$ have ratio at most $D_0^E$. Let $D_0\downarrow1$, choosing new bands as necessary. Thus $a_R\to a>0$. For general $\lambda$, using the bands at $\lambda$ and $\lambda/D_0$, we now have
\[
 \lambda^{-E}D_0^{-E}\le
 \liminf_R \frac{d_{\lfloor\lambda R\rfloor}}{d_R}
 \le\limsup_R \frac{d_{\lfloor\lambda R\rfloor}}{d_R}
 \le\lambda^{-E}D_0^E .
\]
This proves
\[
                 d_{\lfloor\lambda R\rfloor}/d_R\to\lambda^{-E},
             \qquad v_{\lfloor\lambda R\rfloor}/v_R\to\lambda^Y . \tag{V5}
\]
The convergence is locally uniform on $(0,\infty)$ by monotonicity of $d$ and continuity of the limiting ratio.

## V6. Mixed moments at separated sites

Consider any fixed finite number of the translated normalized spin and centered bond variables $Z_R,L_R$ with centres tending to distinct continuum points $x_i$. Their joint product moment converges to the product-insertion moment with fields $\Phi(x_i)$ and $a A_v(x_i)$ respectively. Define this last moment by placing the corresponding germ variables on small disjoint spheres of radii $h$ about the points, with factors $h^{-\Delta}$ and $ah^{-E}$. The spin germ variable is $\sigma$ of O1. The result is independent of small radii by prediction. The convergence is uniform on compact sets away from coincidences, and the limiting function is continuous. Indeed the displaced and dilated representatives are continuous in $L^2$ and bounded in $L^\infty$ at fixed radii. It suffices to prove convergence along every such sequence of centres.

Replace each lattice variable by its conditional mean $X_{i,R}$ on a small cube shell well inside its sphere. This preserves the product moment by nearest-neighbour separation. All replacements are bounded with bounds independent of $R$ by (A2). Choose a separate collar outside each sphere, disjoint with gaps from all other spheres and collars. With readings $Y_i$ of N4 on these collars, the error in
\[
 \mathbb E\prod_i X_{i,R}\ \simeq\
       \mathbb E\prod_i\mathbb E[X_{i,R}\mid Y_i]
\]
has limsup at most $C_N t^{-N}$. Replace factors one at a time. The difference at a step is an expected posterior covariance for the $i$-th reading. Average any other noises independently, so the remaining factors form a bounded spin test on the outside. Apply (N4).

For fixed $t$, the law of the joint data converges in total variation by N4. For each individual posterior mean its numerator density converges in $L^2(\gamma)$ by compactness there and uniqueness of the limit. To see uniqueness test against a bounded continuous cylinder in the readings. Integrating its noises leaves a bounded continuous spin cylinder supported on the collar. In this test we may undo the shell replacement. Formula (V4) identifies the limiting weighted distribution as that of the germ variable on the corresponding sphere with the stated factor. This proves convergence of the individual posterior ratios, and of the product expectation against the joint law. Explicitly, take subsequences giving almost sure convergence of all numerator and denominator densities against their noise laws. Vanishing marginal denominators have zero joint data probability. The bounded ratios and total variation convergence give the assertion.

As $t\to\infty$ the continuum posterior means converge to conditional means on the separate exact collars, by the prediction argument in N4. The expectation of the product of these latter means is the original continuum product moment. For instance one can condition successively, using conditional independence given the observations of each collar for its inside and outside. That independence follows by the fixed-collar step of N4, or by the separating germ in the collar, splitting its observations into inside, outside and the surface of zero Lebesgue volume. This proves (V6), including cases with many microscopic bond insertions.

**Computer-assisted (certified) on finite cases, numerical on a model spectrum.** [pin_band.py](../tests/pin_band.py) and [output](../tests/pin_band.txt) compute the two annular field comparisons by exact integer transfer on strips of widths two to four. They also check the small-radius spectral suppression algebra for three trial levels. The smallness in the double limit is proved in N1.

