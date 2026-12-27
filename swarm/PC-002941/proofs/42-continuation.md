# 42. The forward variance cannot have a persistent null polarization

**Proved.** We prove (41.2) by continuing a **vector** of quadratic observables in a complex incident wave number. The continued vector develops a large covariance at an ordinary part of the diffuse spectrum. This argument is performed on the coefficient (38.6). It uses no analytic continuation assumption on the physical averaged resolvent through a continuous spectrum.

## 42.1 The quadratic variance formula

Write $u=V-m_a$, in anchored coordinates, so that $\mathbb E_a u=0$. For $h,k\in\mathbb R^d$ write
$$
  U_j(h)=\int_{Q_0} e^{-ih\cdot x}u(j+x)\,dx,\qquad
  C_l(h,k)=\mathbb E_a\overline{U_0(h)}U_l(k),\qquad
  S(h,k)=\sum_l e^{-ih\cdot l} C_l(h,k),\quad s(h)=S(h,h).
$$
These functions are smooth with locally bounded derivatives by (41.1). The spectral density of $u$ after stationary suspension is $(2\pi)^{-d}s(h)$ as in Section 41.3. Thus $s\ge0$ is even, vanishes inside the gap, and is strictly positive on some open subset of $|h|>K$, by positive total mass. Write $d\bar h=dh/(2\pi)^d$.

For compactly supported smooth complex scalar $f$ let $\mathcal Z_u(f)$ denote (41.4) with both $V$'s replaced by $u$. Then
$$
 \begin{split}
 \|\mathcal Z_u(f)\|_{\mathcal D}^2
  ={}&\int |f(h)|^2s(h)^2\,d\bar h\\
  &+\sum_{G\ne0}\int \overline{f(h)}f(h+G)|S(h,h+G)|^2\,d\bar h\\
  &+\sum_G\int \overline{f(h)}f(-h+G)|S(-h,-h+G)|^2\,d\bar h\\
  &+\mathcal E(f),\qquad
                |\mathcal E(f)|\le C\left(\int|f(h)|\,d\bar h\right)^2 ,
 \end{split}                                                   \tag{42.1}
$$
where $G\in2\pi\mathbb Z^d$. In the first line we separated the zero reciprocal displacement from the second. For vector output sum the formulas over entries. This identity will distinguish the quadratic pairing terms by size even for a non-Gaussian law.

For verification, in cell $j$ the contribution of the input cube $j-b$ is
$$
              \int f(h)e^{ih\cdot b}
                    \overline{U_j(h)} U_{j-b}(h)\,d\bar h .
$$
Compute (41.3) with output cells $0,l$, input cells $-b,l-c$ respectively. The integral weight is $\overline{f(h)}f(k)e^{-ih\cdot b+ik\cdot c}$. Subtracting the two means removes one pairing. The contribution of the joint fourth cumulant, defined by subtracting the three pairings from the fourth moment of these centered entries, satisfies the last bound in (42.1). Indeed the cumulant is uniformly rapidly decreasing in $\max(|b|,|c|,|l|)$. A four-point set of diameter $D>0$ splits across a gap of at least $D/4$ by joining points closer than $D/4$ and taking components. The factorization errors for moments on this split decay rapidly by (41.1), with uniformly bounded Lipschitz norms of products of up to four Fourier integrals. The cumulant is zero for the factorized law, immediately for a singleton split by centering, and for a two-two split by the pairing subtraction. The same estimates hold for fixed derivatives. This proves the cumulant bound by summation.

One remaining pairing gives
$\overline{C_l(h,k)}C_{l+b-c}(h,k)$.
Put $m=l+b-c$, so the phase becomes $e^{-ih\cdot m+ih\cdot l+i(k-h)\cdot c}$. Summing on $c$ imposes $k=h+G$, giving the first two lines. The other pairing gives $C_{l-c}(-h,k)\overline{C_{l+b}(-h,k)}$ because $u$ is real. Using $l-c,l+b,l$ as variables makes the last sum impose $k=-h+G$, giving the third line. The comb identities are just Fourier series of periodized smooth tests. All these operations are valid after the frequency integrations. For instance in the first pairing $l,m$ have rapid decay in all fixed amplitude derivative bounds, and integration by parts in $k$ gives summability of the remaining $c$ sum. For the other pairing use the same argument in $k$ with $l$ as the remaining summation index, allowing polynomial weights in $l-c$. This proves (42.1) with the stated normalizations.

We will also use
$$
       \|\mathcal Z(f)-\mathcal Z_u(f)\|_{\mathcal D}
                          \le C\sup_{G\in 2\pi\mathbb Z^d}|f(G)|.
                                                               \tag{42.2}
$$
Indeed the purely periodic term has zero variance. In the linear term with the random factor on the right transpose the convolution onto $m_a$, replacing $f(h)$ by $f(-h)$. This is allowed in the quotient (41.3), by shifting each input cube to cube zero and summing over the old output cubes with absolute Lipschitz convergence. Both linear terms are then single-cell integrals of $u$ times a periodic coefficient with $L^2$ norm at most $\|m_a\|_2\sup_G|f(G)|$ by Fourier series. This proves the estimate by (41.3).

## 42.2 A pole in complex momentum

Fix $n$. Work in an orthonormal frame of $n^\perp$ in the vector case. Use smooth $\theta$ as in Section 41.2, zero up to some radius $r_0<K$, one for $|h|\ge K$. For complex $z$, here denoting a wave number, consider the scalar or transverse matrix
$$
      f_z(h)=\frac{\theta(h)N_z(h)}{|h|^2+2z\,n\cdot h},
 \qquad N_z(h)=
    \begin{cases}
       1&\text{scalar},\\
       z^2\mathbf1-h_\perp h_\perp^T&\text{vector},
    \end{cases}\qquad h_\perp=T(n)h .
                                                               \tag{42.3}
$$
The $h_\perp$ expression is used only in the vector formula. For real $0<t<r_0/2$ this is the symbol of (41.6) on the transverse frame, with an extra factor $t^2$ for the vector case. It is analytic as a symbol of order zero on the connected domain consisting of $|z|<r_0/2$ and the upper half-plane. On compact subsets the denominator has a uniform lower bound times $|h|^2$ on the support, by inspection for bounded $h$ and by the dominant term for large $h$. Thus
$$
                      e\longmapsto\mathcal Z(f_z)e
                                                               \tag{42.4}
$$
is an analytic family of maps from the finite-dimensional input space into a fixed Hilbert space. We show it has full column rank **somewhere** in the upper half-plane.

Choose $T>0$ so the sphere
$$
             \Sigma_T=\{h: |h+Tn|=T\}
$$
has a relatively open patch where $s(h)>0$ and $N_T(h)$ is invertible. Indeed take $h$ in the open positivity set with $n\cdot h<0$, using evenness and openness, and let $T=-|h|^2/(2n\cdot h)$. In the vector case avoid $|h_\perp|=T$, or equivalently $n\cdot h=-T$ on the sphere. This removes only the cone $|n\cdot h|=|h_\perp|$. The choices of $T$ include an open interval by varying $|h|$ slightly. Impose the following additional exclusions.

* No nonzero reciprocal vector lies on $\Sigma_T$.
* Among the spheres in the variable $h$ given by $h\in\Sigma_T$ and by $\pm h+G\in\Sigma_T$, keep only transverse intersections or disjointness, except for $h+0$ and the pair $h,-h$.

These exclude at most countably many choices. For the first exclusion each nonzero $G$ gives at most one $T$. For the second, the distance of the centers is $|G|$ for the plus sign and $|G+2T n|$ for the minus sign. Coincidence or tangency for $G\ne0$ thus imposes a finite set of values per $G$. The spheres for $h,-h$ meet only at $h=0$, which the cutoff avoids.

Take $z=T+i\epsilon$, $0<\epsilon\ll1$. Multiply $f_z$ by a fixed smooth compact cutoff equal to one up to radius $4T+2K+1$ and denote this part by $g_z$. The remaining tail has bounded order-zero symbol seminorms uniformly down to $\epsilon=0$. By (41.4), (42.2), and the exclusion at reciprocal frequencies,
$$
      \|\mathcal Z(f_z)e-\mathcal Z_u(g_z)e\|_{\mathcal D}
                              \le C\|e\| .                   \tag{42.5}
$$

## 42.3 Separation of the diagonal contribution

Apply (42.1) to the output entries of $g_z e$. For $\|e\|=1$ the sum of the first lines has lower bound $c/\epsilon$. Indeed take a compact smaller patch of positive surface area as above. There $s$, the least singular value of $N_z$ and the cutoffs are bounded below in a fixed neighborhood. The band of normal thickness $\epsilon$ has volume $\gtrsim\epsilon$, and the absolute denominator is $\le C\epsilon$ there.

The entire remainder of (42.1) is $O((1+|\log\epsilon|)^2)$ uniformly on unit inputs. To verify it, on the compact support
$$
              \|g_z(h)\|\le \frac{C}{\epsilon+
                                      \big||h+Tn|-T\big|}.
                                                               \tag{42.6}
$$
Near the sphere use $|n\cdot h|\ge c>0$ since the origin is cut out, and away from it use the real denominator. This proves the $L^1$ logarithm for the last line. Only finitely many $G$ enter. All other products have at most one singular factor locally, or two factors on transversely crossing smooth hypersurfaces. In the latter case use the two signed distances as two of the local coordinates with bounded Jacobian in a smaller chart. Compactness gives finitely many charts. Integrating (42.6) there gives at most two logarithms, since $d\ge2$. For $h,-h$ the support avoids the common point. The factors involving $S$ are bounded. This proves the estimate. In particular (42.5) gives
$$
          \inf_{\|e\|=1}\|\mathcal Z(f_{T+i\epsilon})e\|_{\mathcal D}
                                  \ge c'\epsilon^{-1/2}
                                                               \tag{42.7}
$$
for all small enough $\epsilon$. This argument separates one quadratic pairing by analytic continuation. It would be invalid to discard the connected terms by a Gaussian assumption at the **original** momentum.

Take as many fixed continuous linear functionals on the output Hilbert space as input dimensions, choosing them to give a nonsingular square matrix at one of the points of (42.7), for example by projection onto the image there. Its determinant for the analytic family (42.4) has only isolated zeros on the connected domain. Thus on $[0,r_0/2)$ full rank fails at most at a discrete set without accumulation there. Let $r_0$ approach $K$ to cover all compact subintervals up to $t_{\max}$, including the left endpoint zero for the nonaccumulation assertion. By (41.6)–(41.7) this proves (41.2).

**Numerical.** [check_on_shell.py](../scripts/check_on_shell.py) compares the quadratic formula with exact sign enumeration including coherent aliases and a nonzero connected term. It also tests the leading $1/\epsilon$ growth in (42.7) squared by radial quadrature on a sector. The checks in [the output](../data/check_on_shell.txt) use auxiliary inputs for the variance identities, independent of the actual medium examples.
