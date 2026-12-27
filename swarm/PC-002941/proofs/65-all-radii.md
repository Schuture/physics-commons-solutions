# 65. Positive on-shell coefficient throughout the imposed band

**Proved.** Use the isotropic two-point clusters of Section 64. The main issue in using the score test uniformly as $|p|\uparrow K/2$ is the lack of uniform symbol bounds in (41.4) for a transition confined between $2|p|$ and $K$. We use the form of the exact correction to resolve this issue in the **mean derivative**. Uniformity of a covariance approximation at the threshold will not be needed.

## 65.1 Multipliers and a flat factor

Write $t=|p|$, $0<t<K/2$. Let $G_p(h)$ be $F_{p,t^2}(h)$ of Section 41.2 for scalars, and $-t^2 F_{p,t^2}(h)$ for vectors. Use these conventions in this section only. Thus on $|h|\ge K$ their formulas are
$$
 \frac{1}{|h|^2+2p\cdot h},\qquad
 \frac{(h+p)(h+p)^T-t^2\mathbf1}{|h|^2+2p\cdot h}.
                                                               \tag{65.1}
$$
The scalar version includes $p=0$ by taking a smooth cutoff below the gap. For a fixed real unit $e$, a transverse vector in the vector case, let
$$
      A_p(s)=\mathbb E_s\int_{Q_0} V(x)\,
                           e^*[G_p(D)(V e)](x)\,dx .
$$
In the scalar case take $e=1$. Here $V=I-2\nu f$ and $\mathbb E_s$ uses (64.3)–(64.4). At every fixed $p$ the integral observable satisfies the assumptions of (64.4). Indeed the cube-block bounds of Section 41.2, the volume estimate and the deterministic rapidly local influence of the $b$ changes give the summable change and uniform tail bounds. Its variance per volume exists by (41.1) and the same block estimates. The mean can be computed equivalently in the stationary law, since the shifted inputs change only marks conditional on the fully stationary anchor process.

Use a high cutoff $\psi(h)$ zero for $|h|\le2K$, one beyond $3K$. The high part of $G_p$ employs $\psi$ times (65.1), with uniform symbol estimates. For the remaining part, let $P_K,Y_K$ be as in (62.1) and set
$$
                  J_c=J-A(v,w)+\nu v\,dx .
$$
As $P_K*J_c=\nu v\,dx$, we have the **exact identity**
$$
         V=2\mathbf1_{B_r}*\operatorname{div}
                                [(\mathbf1-P_K*)J_c] .         \tag{65.2}
$$
The scalar $r$ is the ball radius. Here $\mathbf1-P_K*$ means identity minus the smoothing convolution. In particular when the two factors of $V$ in the low part of $A_p(s)$ are expressed by (65.2), its multiplier acquires $(1-\chi(h/K))^2$. The resulting symbol, with $1-\psi$ and the two divergence factors, is uniformly smooth with compact support for $0\le t<K/2$. Below $K$ it is zero. Above $K$ the denominator in (65.1) is at least $|h|(|h|-K)$. All powers of its reciprocal from any fixed number of derivatives are absorbed by the flat factor at $K$. Thus no bound on a derivative of the $t$-dependent cutoff of Section 41 is required.

The contribution of this low part to $A_p'(0)$ is $O_K(a f^2)$. Here are details on differentiating (65.2). The current $J_c$ has variation bounded per unit cube. Its derivative tested against a smooth vector field on a cube, allowing bounded enlargement to cover all segments meeting that cube, costs $C a$ times the field supremum plus first-derivative supremum. Indeed $J$ is fixed and all segment speeds and the derivative of $v$ are $O(a)$ by Section 62.3's argument, which applies also to the single pair. This estimate uses smooth local tests, or the sum of such suprema with a partition of unity, without a sharp truncation of a moving segment. To implement the multiplier calculation on both ends, smooth each $J_c$ first by a fixed even Fourier cutoff equal to one on the low support. Its convolution and differentiated convolution are bounded pointwise by $C$ and $C a$. Normalized ball convolution $\mathbf1_{B_r}*/f$ has norm one on bounded functions. The intervening smooth compact multiplier has uniformly integrable kernel. The mean inner product has the asserted derivative bound, with both volume factors restored. Moving the cutoffs and derivatives between stationary factors follows by ordinary integrable convolution and invariance after smoothing, or by pairing (65.2) with the smooth cutoffs first.

## 65.2 The high part and its sign

At high frequency the symbols in (65.1) have principal terms $|h|^{-2}$ and $\Pi(h)$ respectively. More precisely their cut-off remainders relative to those high principal terms have symbol orders $-3$ and $-1$, uniformly, by differentiating the rational formulas. The high kernels off zero are therefore
$$
                     \Phi(x)+R_s(x),\qquad Q(x)+R_v(x),
$$
with (29.8) and, for $0<|x|\le1$,
$$
 \begin{split}
    |\nabla R_s(x)| &\le C_K(1+|\log |x||+|x|^{2-d}),\\
    |\nabla R_v(x)| &\le C_K |x|^{-d}.
 \end{split}                                                    \tag{65.3}
$$
For the principal terms the removed low part has bounded derivatives on this box by compact frequency support, also for the distributional logarithm in dimension two. For a remainder of order $-j$ the gradient on a dyadic annulus of radius $L\ge 1$ costs $C_N L^{d+1-j}(1+L|x|)^{-N}$ by rescaling and integration by parts. Summing gives (65.3), including the logarithm for exponent zero. The full high kernels and gradients decay rapidly at infinity, uniformly. Constants may depend on the fixed $K$.

The high part annihilates constants, so in its mean calculation replace $V$ by $I$. Integrate on the moving balls, assigning output balls to their original anchor cubes. This gives the same mean as integrating on the physical cube. Indeed split each such assigned integral by the intersected physical cubes, shift their indices to zero, then sum over the finitely many possible assignments. The single-ball self terms are independent of translation and have zero derivative, even for a distributional self kernel. Distinct anchors have fixed positive separation and give $O_K(a f^2)$ in the derivative by (65.3) and the summable distant bounds. For each partner pair the relative speed is $2a T(u)u$. The leading kernel derivatives are harmonic in each of the two disjoint balls, hence their double integrals are $f^2$ times the center values as in (29.9). The mean number of anchors per volume is $\nu$, by (61.3). The remainder derivatives in the two orders of the pair are bounded by $C_K a f^2(1+|\log a|+a^{2-d})$ and $C_K a f^2 a^{-d}$, respectively, by (65.3). All differentiations in moving coordinates are justified by these summable bounds and the positive distances at the fixed $a$.

For the scalar choose $T(u)=1$. With $s_d$ the surface area of the unit sphere this gives
$$
       A_p'(0)=-\frac{4a\nu f^2}{s_d}\,
                     \mathbb E(2ab)^{1-d}
                          +o(f^2 a^{2-d}) .                   \tag{65.4}
$$
For the vector choose $T(u)=1-d(e^T u)^2$. Then
$$
       A_p'(0)=-\frac{4d a\nu f^2}{s_d}\,
              \mathbb E\left[T(u)^2(2ab)^{-d-1}\right]
                          +o(f^2 a^{-d}) .                    \tag{65.5}
$$
The signs use the two orders of each pair, $\Phi'(r)=-r^{1-d}/s_d$ and $e^T Q(ru)e=T(u)/(s_d r^d)$. The second expectation has a strictly positive angular factor. In fact $\mathbb E T^2=2(d-1)/(d+2)$, from $\mathbb E u_1^4=3\mathbb E u_1^2u_2^2$ by a $45$ degree rotation and $\sum u_i^2=1$. All small remainders are uniform in the stated $p,e$ range.

## 65.3 Conclusions

Taking $a$ sufficiently small once, (64.5) gives positive variance of the forward matrix element for either equation at every $0<t<K/2$. In the vector problem multiplication by $-t^2$ is invertible at each such $t$. Thus the positive output norm in (41.6) follows for each real transverse unit vector. The variance matrix there is scalar on the transverse space by invariance under rotations and reflections fixing $p$. One justification of this invariance, since the zero-frequency variance uses a box, is to integrate the covariance of the stationary **smoothed** field $Y$ of Section 41 against all translations. Use a radial Schwartz kernel of integral one. The covariance is integrable by the two-cell bounds of Section 41.2 applied to each convolution, and the integral is unchanged by smoothing at frequency zero by (41.5)–(41.6). Equivalently the continuous density near zero obtained in Section 41.3 transforms equivariantly. It follows that positivity holds on the whole complex transverse space. By (41.7) this proves the asserted (41.2). The second version of (41.1) and Sections 43–44 give the weak-contrast linewidth. In (43.1) the limit is an equality since the mean matrices and their transverse restrictions have the full stabilizer symmetry. This holds for the radiation term by the same covariance argument or directly by its spectral integral.

Finally (65.4) at $p=0$ is exactly the derivative for the Newton statistic of Section 45.2. Its variance $\sigma^2$ is strictly positive by (64.5). The last paragraph of Section 45.2 now proves the fixed-contrast scalar assertion of Section 64. This uses a single law with summable correlations in (41.1).

**Numerical.** [The tests](../data/check_mixing.txt) include (64.4) on a power of the half-separation, the angular variance in (65.5), and the suppression of reciprocal powers of the smallest denominator by a flat cutoff. The near-threshold test is illustrative. No interval endpoints are inferred by sampling.
