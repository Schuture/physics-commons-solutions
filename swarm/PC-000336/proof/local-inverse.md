# An estimate independent of spectral type

**Theorem R′ (proved).** Take the **unmodulated** medium of [C′](jitter.md), the stationary isotropic Poisson parent packing with an identical pair at every parent, independent isotropic orientations and fully independent uniform individual displacements (J1). There is no layer pattern in this law. At the parameters there, or in [L′](shorter.md), and on every Borel $I\subset J^\circ$,
$$
   \mathbb E\operatorname{tr}P_x 1_I(T)P_x\le U^{9000}|I| .            \tag{RA1}
$$
Here $P_x$ is the unit cube projection and the trace uses the energy norm. On untwisted finite tests made by restriction as in [O, Section 1](collars.md), also at every fixed $f\in J$, for the **unweighted pencil**,
$$
   \Pr\big\{\|P_x(D_{\rm op}-fW)^{-1}P_y\|>t\big\}
                       \le U^{9000}/t\qquad (t>0).                 \tag{RA2}
$$
$x,y$ are arbitrary unit cells on the test. No decay in $|x-y|$ is claimed here. These estimates apply uniformly in the parent geometry and orientations, including with all the $-$ coordinates fixed. A more general version below is needed for the [lower density in the unmodulated law](independent.md). The proof uses no gap estimate on any local sample and no assumption of localization in this law. The finite-volume result is conditional and holds with only separation, cover and displacement hypotheses.

The argument uses the [weighted response (I2)](weighted.md) and the **deterministic** part (DA5)–(DA6) of [D′](density.md). In D′ we bounded a local inverse in probability by spatial decay on successively larger volumes. Here we obtain the requisite inverse bound just from the crossing argument itself, by a small auxiliary change of spectral parameter that is concentrated near one or two observations. [Small tests](../code/local_inverse.py) and [output](../data/local_inverse.log) include a finite-dimensional pencil with a zero kernel, reciprocal roots and the exponent iteration.

## 1. Conditional version and auxiliary weights

Use the untwisted tori, interior parents (distance $>h/2$ even from the faces of their own cell), separation, cover, $Q$, $D$, $F$, $d$ and bounds of I, Section 1. In particular $U\ge 2^{10000}$, $h^{-1}\le U^{331}$, $d\ge U^{-1}$, $2d\le f\le F$ on $J_{2d}$, $hF\le D^6$, $d\le D<10^{-32}$ and $\|Q-I\|_\infty\le D^3$. For $J$ we use the centered interval of the construction. It suffices that the displayed bounds hold on the enlarged interval, together with $F\le U$, $1/F\le1$ and the same tests as there. We use these hypotheses also when the width is reduced. $Q=I$ in the unmodulated application. We condition on all the data of I prior to the interior $+$ coordinates. Allow any joint law of those remaining coordinates with Lebesgue density for which every coordinate conditioned on the others has density at most $2^{80}$ on $[0,1]$. No lower bound is needed. Orientations and all these auxiliary data are fixed in taking derivatives. There are at most $U^{996}$ scalar coordinates per cell by separation.

Let $W$ be the pair of weights in (1), and put
$$
               W_\mu=W+\mu I_6,\qquad \|\mu\|_\infty\le D^4
$$
with $\mu$ any **real scalar constant on each conventional cell**, independent of the moving coordinates. Write $G_\mu=(D_{\rm op}-fW_\mu)^{-1}$. These auxiliary weights are used only in the proof. The two relevant deterministic estimates persist.

* Let $q$ be any strictly positive Lipschitz function with $|\nabla q|\le(d/16)q$, write $q_i$ for its value at parent $i$, and $\alpha=(i,k)$ for its moving coordinates. At any frequency $f_j\in J_{2d}$ and real representative (magnetic field real, electric field imaginary), the response to their individual motions, **before dividing by the norm**, satisfies
$$
  \sum_\alpha q_i^2\,|\langle\Psi,\partial_\alpha W_\mu\,\Psi\rangle|
                     \ge 10^{-16} D^2 \|q\Psi\|_{W_\mu}^2 .         \tag{RA3}
$$
The derivative is that of the transported weights. Indeed the metric response on the moving annulus is now $(1+\mu)M_X$ in both components, $\mu$ being constant there. In the proof of (I2) use $H_s=H'+\Pi[(Q-I+\mu I)H']$ and $E_s=E'+\Pi[(\varepsilon Q-I+\mu I)E']$. The equipartition estimate, norm bounds $1.1$ on the pair and $.41$ from below for $E_s$, and derivative bound $20F$ are unchanged by the same curl and divergence inequalities. The magnetic error is $\le3D^3$ instead of $2\kappa$, and the electric error $\le1.2D$ as before. In (I3) the extra term is bounded by $2D^4$, so the $10D^2$ bound still holds. The gradient of the scalar test in the integration by parts of (I4) vanishes outside the annulus where the factor $1+\mu$ is the actual weight. One can divide the divergence estimate by that constant here, with loss below two. More explicitly, to integrate the **unweighted** term, replace the field paired with the gradient by its flux divided by $1+\mu$ on the entire support of the scalar test. They agree where its gradient is nonzero. There are no faces inside the support. This keeps the cost under $10^4hF$ for the first-order terms as in (I4). The extra factor in the shape form contributes at most $100D^4$ in the summed estimate after the same normalization. The error $2\cdot10^6 D^3$ suffices in (I4), whereas (J6)–(J8) for the static expression still give $10^{-14}D^2$ before the error. This proves (RA3) with slack.

* Each fixed-volume inverse exists almost surely at a fixed $f\in J$. Its norm has a half moment bounded uniformly over these $\mu$ and laws **at that volume**. Indeed the slice estimates (J9)–(J10) of [J](pairs.md) use positive weights between $1/2$ and 32 and the relative determinant and inverse derivatives of the motion. On the support of the coordinate transport, the old weights are scalar and the new ones are their products by the same change-of-coordinate metric, including for nonzero $\mu$. Thus the relative derivative bounds persist. Equation (RA3) with $q=1$ gives (J11) up to a fixed numerical factor by the same scalar compression at almost every parameter. Integrate (J10) on the slices at cost at most $2^{80}$ by conditioning. The proof of (J12) therefore gives an upper bound $C_{\rm vol}|I'|$ for meeting any small interval $I'$ about $f$, with a finite volume-dependent constant uniform in $\mu$ and the conditional laws. This gives the claim by integrating the tail since $W_\mu\ge I/2$ and the zero part is separated. It is important only for initializing a supremum, not for its final size.

For an individual moving coordinate let $M_\alpha(f,\mu)$ count crossings with multiplicity as in (DA4). For fixed other coordinates split $[0,1]$ into $4\cdot10^6$ equal intervals, and take a starting value $t_0$ uniform in each. With $X_\alpha$ the norm of $P_c G_\mu P_c$ at that starting value for the conventional cell $c$ containing the parent, the number of crossings in the interval is at most
$$
                          U^{1020}(1+X_\alpha^{1/8}) .               \tag{RA4}
$$
This holds whenever the starting inverse exists. For clarity, in (DA5) one may take $C_*=10^9 h^{-1}$ by $hF\le1$, the slope $1000/h$, the divergence and curl estimates there and the inverse bound 70. Use $K_0=10^4(1+F)C_*\le U^{335}$ and all 64 steps. The rank is at most $U^{1010}(1+X_\alpha)^{3/64}$. The complex weight increment on the disk of radius $10^{-6}$ has norm $\le80|s|$ since $\mu$ is constant on the cell. Thus elimination of $B_0$ costs at most two by $300\cdot80\cdot10^{-6}<1/2$. The determinant count then costs at most the rank times $\log(1+160 F X_\alpha)/\log4$. This is bounded by (RA4), using $3/64<1/8$ and $\log(1+t)\le 32(1+t^{1/16})$. These arguments on the local cubes include the static response exactly as in (DA5).

In averaging (RA4) keep the old marginal law of all other coordinates and give this one the independent uniform on the selected interval. The resulting law is still admissible, since marginalizing one coordinate preserves the conditional upper bound on each of the others by averaging that bound. Thus the starting inverse exists almost surely. This is why no assumption of uniformly positive conditional densities was needed.

## 2. From large local inverse to a crossing

On the finite torus let $x,y$ be centers of one or two conventional cells and let $r(z)$ be cyclic maximum-norm distance to their union of centers. Take $q(z)=\exp(-d r(z)/16)$ and put $V$ equal to $q^2$ at the center of each cell throughout that cell. We have
$$
    q^2/2\le V\le2q^2,\qquad
    \sum_i q_i^2\le U^{1002} .                                      \tag{RA5}
$$
Indeed compare to values at centers, and bound the sum over cells by twice the sum at one peak on $\mathbb Z^3$. With the maximum distance bounded below by one third the sum of coordinate distances, the latter is at most $(1+48/d)^3$. We count only interior moving parents, and the same bound $U^{1002}$ works for the sum over coordinates. Define
$$
                  X=\|\sqrt V G_\mu \sqrt V\| .
$$
This controls $\|P_x G_\mu P_y\|$ by compression on the left and right.

If $X>t>4/f$, there exists a real $s$, $|s|<1/(ft)$, at which
$$
             (D_{\rm op}-f(W_\mu+s V I_6))\Psi=0,\quad\Psi\ne0.      \tag{RA6}
$$
In fact $\sqrt V G_\mu\sqrt V$ is self-adjoint and the static part of its weighted spectral decomposition costs norm $\le 2/f$. The remainder is compact by finite-volume discreteness off zero. At a spectral extremum of modulus $X$ the approximate unit eigenvectors consequently have a convergent subsequence, by applying the inverse of that extremum minus the static part to the compact images. Thus there is an eigenvalue of modulus $X$, giving (RA6) by multiplication, at $s$ equal to its reciprocal divided by $f$.

Suppose $\|\mu\|_\infty+\ell\le D^4$, and restrict to $-\ell<s<\ell$. Each relevant ordered positive frequency as a function of $s$ is strictly decreasing there, by form comparison under the strictly positive addition in both blocks. More explicitly $V$ has positive minimum at a fixed volume, so an increase by $\Delta>0$ increases each block in form ratio by at least $1+\Delta\min V/32$. In (2) this bounds the new frequency above by the previous frequency divided by that factor, using also comparison of the quotient masses. The roots $s_j$ for ranks meeting the target are locally Lipschitz functions of the displacement coordinates by this slope bound and the uniform Lipschitz bounds of the transported pencil at fixed volume. Indices not meeting the target in the open interval may be treated by clipping the solution to the endpoints, with the corresponding endpoint used if the entire frequency curve is on one side. These clipped functions are Lipschitz by the same comparison near $f$, with at most finitely many relevant ranks.

At almost every displacement vector, at every interior root, for a common real representative of the eigenspace of (RA6),
$$
       \partial_\alpha s_j
        =-\frac{\langle\Psi,\partial_\alpha W_{\mu+s_j V}\Psi\rangle}
                   {\langle\Psi,V\Psi\rangle}.
$$
Take the derivative in the numerator at **fixed** $s_j$. At a multiple root all the ordered root derivatives coincide wherever all exist since the order does not change. To verify the formula, vary one coordinate by a small amount, transport the moving region and take a normalized kernel vector at the new root. Projection onto the old isolated kernel has error tending to zero, by the old residual estimate at fixed volume. For the different ranks colliding at this root, take vectors orthonormal in the new transported $V$ metric. This is possible even at distinct nearby roots, by subtraction of their two equations at the same displaced coordinate and target $f$. Their limits along a subsequence span the old eigenspace by positive definiteness of $V$. Testing against that eigenspace gives zero compression of $\partial_\alpha W_{\mu+s_j V}+(\partial_\alpha s_j)V$. This proves the formula for **any** one old representative and simultaneously every coordinate. Slice differentiation and Fubini suffice.

By (RA3)–(RA5) the weighted absolute sum of these derivatives is at least $10^{-18}D^2$, because $W_{\mu+s_j V}\ge I/2$. Integrate this inequality over the parameter cube against its joint density. On each coordinate slice use the conditional upper bound and the clipping argument of (DA8), this time with values $s_j$ in $(-\ell,\ell)$. A rank crossing such a value contributes a kernel vector to (RA6), counted there at this parameter value. Thus
$$
 \Pr\{\text{a root in }(-\ell,\ell)\}
 \le \frac{10^{18}2^{80}}{D^2}
       \sum_{\alpha=(i,k)}q_i^2
          \int_{-\ell}^\ell \mathbb E M_\alpha(f,\mu+s V)\,ds .     \tag{RA7}
$$
The expectations on the right are over the **other** coordinates. The argument is valid first for partitions of the clipped curves and then by increasing variation over nested partitions. For almost every height the number of segments crossing that height is at most the actual number of preimages, before taking limits. Flat intervals and endpoint levels require no extra term.

## 3. A bound with no volume factor

At each fixed side define $Y_l$, $l=0,1,\ldots$, as the supremum of $1+\mathbb E X^{1/2}$ over all admissible coordinate laws, one or two centers and
$$
           \|\mu\|_\infty\le D^4(1-2^{-l-1}).
$$
The common bound from Section 1 at this side is finite and independent of $l$. For $t\ge t_l=2^{l+3}/(fD^4)$ take $\ell=1/(ft)$ in (RA7). The new perturbation is permitted at index $l+1$. At every starting inverse in (RA4) take one peak at the corresponding parent cell. Its compression is dominated by that new $X$. Jensen's inequality and (RA4)–(RA7) give
$$
        \Pr\{X>t\}\le U^{2100}\,t^{-1}Y_{l+1}^{1/4}.                \tag{RA8}
$$
Indeed use $4\cdot10^6$ intervals, $1/f\le U$, $D^{-2}\le U^2$ and (RA5). This estimate is valid for all the choices in the supremum at $l$. Integrating the half moment below and above $t_l$ gives
$$
 Y_l\le 1+\sqrt{t_l}+U^{2100} t_l^{-1/2}Y_{l+1}^{1/4}
                            \le U^{3000} 2^l Y_{l+1}^{1/4}.
$$
For the second inequality $f\le U$ and $D^{-1}\le U$ suffice. Iterate in the logarithm, using the common fixed-side bound only in the remainder multiplied by $4^{-k}$ after $k$ steps. Since $\sum_{l\ge0}4^{-l}=4/3$, $\sum l4^{-l}=4/9$, we obtain $Y_0,Y_1\le U^{5000}$ **independent of side**. This proves (RA2) by (RA8) and the trivial bound at smaller $t$, even throughout the perturbation range of $Y_0$.

Finally (RA4) gives $\mathbb E M_\alpha(f,\mu)\le U^{3000}$ for any one coordinate, again for the range of $Y_0$. At ordinary levels in $I$, as opposed to roots in (RA6), (RA3) and the argument of (DA7) yield
$$
             \sum_\alpha q_i^2|\partial_\alpha f_j|
                   \ge 10^{-16} f_j D^2\|q\Psi_j\|_{W_\mu}^2
$$
for almost all coordinates, with normalized real representatives as in I. Take a single peak at $x$. Sum over ranks, integrate on each coordinate as in (DA8) with the conditional density bound and use (RA5), $1/f_j\le U$. This proves (RA1) on the finite test since $q\ge1/2$ on that cell and the squared basis norms add to the trace even at degeneracies. It passes to infinite volume by continuous filters and finite orthonormal lists as in D′, Section 4, for the unmodulated medium with $\mu=0$. This completes the proof. All finite-volume estimates are for **real** untwisted tests on the full complex Hilbert space using the real structure. A complex Bloch vector need not furnish the same individual positional response.

