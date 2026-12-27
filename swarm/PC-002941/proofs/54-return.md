# 54. Return to the low shell and proof of the rate

**Proved.** We finish (50.3). We use $\|\cdot\|_{\rho,M}$ from Section 51 and $N,\rho,C,\mu,h_*$ from Section 53. All $O_M$ bounds on symbols in this section refer to that norm unless otherwise specified. The choice $\kappa\le\rho<2\kappa$ allows cutoffs at scale $\kappa$ as well as $\rho$ with unchanged orders. Constants can depend on the medium, contrast and all the finite steps of the reduction.

## 54.1 Errors before the second separation

The exact $T'$ in (53.1) and the version $Q-\tau-\mu-C$ truncated in Section 53.3 have inverse bounds $C'/\operatorname{Im}\tau$ in the upper half of $|\tau-\kappa^2|<\kappa^2/2$. Indeed they are $Q-\tau$ plus adjoint-symmetric analytic functions with derivative of norm $O(\kappa^2)$ there, by (52.1), (53.1) and the uniform bounds for $S$. Integrating the derivative vertically estimates their imaginary parts as in Section 16.2. Truncation costs $O(\kappa^{2(A_0+1)})=o(\Gamma)$ in operator norm by analyticity on a fixed small disk with uniform bounds. Since $T^{-1}=S (T')^{-1} S^\dagger$ and $S-1=O(\kappa^4)$, at $\operatorname{Im} z$ comparable to $\Gamma$ we have
$$
    \Gamma G_p(z)=
            \Gamma\langle 1,(Q-\tau-\mu-C)^{-1}1\rangle+o(1).
                                                               \tag{54.1}
$$
In particular changes of variables on the forcing and observation create only a vanishing error. Here $1$ on the right is in label space.

## 54.2 The second separation

Use $Y(q)=\chi(q/\kappa)$ from Section 16.2, and set
$$
        A=Q-\tau-\mu,\qquad R_s=(1-Y^2)/A .
$$
Define the quotient to be zero inside the removed ball. The multiplier $R_s$ splits into smooth annuli of radius $r$ from order $\kappa$ to order one, with bounds $C_M r^{-2}$ in $\|\cdot\|_{\rho,M}$. Indeed the bare inverse with $\mu=0$ has these bounds by rescaling the cutoff as in Section 51.2, since $|q|\ge2\kappa$ on its support. To restore $\mu$, on each annulus use a slightly enlarged cutoff equal to one there and the geometric series in the cutoff times $\mu/(Q-\tau)$. Its norm in the weighted Fourier sum is $O_M(\kappa^4 r^{-2})$. The enlargement at the first annulus stays at radius strictly above $\sqrt{3/2}\,\kappa$. The weighted sums for multipliers are submultiplicative using the weight $(1+\rho|\nu|)^M$. This proves the estimate for any fixed $M$ for small enough $\kappa$. At fixed small $\kappa$ the symbols are smooth to all orders by ordinary inversion. The estimates are uniform and analytic in $\tau$ on the indicated disk.

In particular $R_s C$ has operator norm $O(\kappa^2)$. The same elimination as (16.5), now on the lattice space with diagonal $A$, gives the constant element of
$$
                \left(A-Y C(1-R_s C)^{-1}Y\right)^{-1} .
                                                               \tag{54.2}
$$
As $Y(p)=1$, $R_s(p)=0$, no input or observation factors are needed. Keep the terms containing at most $A_0$ factors of $C$, still with outer $Y$'s. The omitted operator is $O(\kappa^4(\kappa^2)^{A_0})=o(\Gamma)$. Both the retained and the full insertions have norm $O(\kappa^4)$ with derivative $O(\kappa^2)$ on a smaller disk by analyticity. They have the requisite adjoint symmetry, so the inverse estimates and scaled error argument of (54.1) apply.

We show the stronger estimate
$$
 \left\| Y\sum_{l=2}^{A_0} C(R_s C)^{l-1}Y\right\|_{\rho,M}
                              \le C_M\kappa^{N+1}             \tag{54.3}
$$
on anchored symbols. This will control the fluctuation, while we keep even very small real shifts in the mean. For two factors and a single annulus of radius $r$ between, each end factor can be restricted in both arguments to $O(r)$ by smooth cutoff multiplication. Indeed the exterior $Y$ and the interior annulus already make these restrictions, so one can insert the corresponding multipliers on both sides of each $C$. By (53.7) and the product bounds this gives
$$
           C_M\kappa^{2N-2h_*}\sum_{r\gtrsim\kappa} r^{2h_*-2}.
$$
It is at most $C_M\kappa^{N+1}$ for all three cases of (53.7). For $h_*=1$ use $N\ge5$ to absorb the logarithm. For $l\ge3$ the first and last annuli are distinct factors. At either end the factor together with its adjacent inverse costs at most
$$
          C_M \kappa^{N-h_*}\sum_{r\gtrsim\kappa} r^{h_*-2}
                 \le C_M \kappa^{N-2}(1+|\log\kappa|).
$$
The $l-2$ interior insertions cost $O_M(\kappa^4)$ each, and the $l-3$ remaining inverses $O_M(\kappa^{-2})$ each. These bounds prove (54.3), including $N=4$. All the products are of fixed lengths, so the changes of constants and of the ball counts in (51.4) are harmless.

Write $\mu_{\rm eff}$ for $\mu$ plus the mean multiplier of the retained insertion of (54.2). Write the rest of that insertion as
$$
                      t\,Y b Y,\qquad t=\kappa^N
$$
with canonical $b$. Here we mean the retained sum including the term of degree one in $C$. The outer $Y$'s are explicitly outside the definition of $b$; one may insert additional smooth exterior cutoffs equal to one on their support and vanishing at radii $> 3.5\kappa$ in making the estimates. The arguments for (54.3) and (53.8) still apply with those cutoffs, since $3.5\sqrt2<6$. The mean is $O_M(\kappa^4)$ with all fixed scaled momentum derivatives of that order, and $\partial_\tau\mu_{\rm eff}=O_M(\kappa^2)$ on a smaller disk. In particular the scaled derivatives of its imaginary part at complex $\tau$ are $O(\kappa^2 \operatorname{Im}\tau)$ upstairs. For the canonical part we have
$$
 \begin{split}
    \|b\|_{\rho,M}&\le C_M,\\
    \mathcal H(\kappa u,\kappa v;\tau)
         :=\mathbb E_a [b(\kappa u,\kappa v)b(\kappa v,\kappa u)]
                       &\longrightarrow H_*(u,v)
 \end{split}                                                     \tag{54.4}
$$
on $|u|,|v|\le3$ with every fixed number of scaled derivatives, when $\tau/\kappa^2\to1$. For this last assertion use (53.8), the uniform convergence of the conditioned coefficients and (54.3). At the limit the two factors are adjoints. The definition in (54.4) is exactly (16.7) since distinct anchors are orthogonal after (51.3). The cumulant bounds at every order required in (16.10) follow from Section 51.3. Fixed-order derivatives can also be taken at each fixed small $\kappa$ without requiring a single $\kappa$ threshold uniform in derivative order. The atom series before the inversions have all fixed polynomial moments, and smooth deterministic reciprocal multipliers have all of them at fixed $\kappa$.

## 54.3 Resolvent and time signal

Define
$$
    b_*(n)+i c(n)=\int
           \frac{\chi(v)^2 H_*(n,v)}{|v|^2-1-i0}
                                     \frac{dv}{(2\pi)^d}.
                                                               \tag{54.5}
$$
The imaginary part is exactly (50.2). In the following definition the energy argument of $\mu_{\rm eff}$ is $\tau$, with resolution chosen from $\kappa$ and held fixed:
$$
          \kappa^2-m^2 E_0-\mu_{\rm eff}(p,m^2 E_0)=0,\qquad
                      E_*=E_0-\Gamma b_*(n)/m^2 .            \tag{54.6}
$$
Take the unique real root near $\kappa^2/m^2$ by the just-proved size and derivative bounds.

Here we specify the application of Sections 17–18 to (54.2). The diagonal is $Q-\tau-\mu_{\rm eff}$, and the centered insertion is $W=t Y b Y$. On the low support $Q(q)=|q|^2$. Use (17.1) with (54.4), so after division by $\Gamma=t^2\kappa^{d-2}$ its scaled equation is (17.2) with the new $\mu_{\rm eff}$. For $\operatorname{Im}z=h\Gamma$ with $h$ fixed large, the scaled damping parameter is
$$
                \delta=h\kappa^{2N+d-4}.
$$
All estimates in Section 17.1 hold verbatim except that the limit of $S(u)$ is the integral (54.5) with $n$ replaced by $u$, times $\chi(u)^2$. Indeed only the smooth bounds and the limit for the numerator are used. At $u=n$ this proves the second limit of (17.3) with $c_*=c(n)$.

The formulas in Section 17.3 hold on the torus with (51.1) by the same Fourier inversion, now summing lattice indices instead of integrating within unit cells. In detail, use (51.1) at each insertion and ordinary inverse Fourier series for the intervening multipliers. The two shifts of that insertion supply exactly its symbol at the two adjacent momenta. Its anchor gives the phase of (17.9). The stationary expectation at output site zero fixes the last anchor up to the final output shift, which can be set to zero **as anchor** by translating all anchors together. The common phase is one because the two exterior momenta agree. Equivalently replace the mean at zero by its spatial average over expanding lattice cubes and anchor the last insertion in that cube instead of the output, with vanishing boundary error by summable shift moments. These operations use absolute spatial sums at each fixed finite order, by (51.4) and smooth Fourier multipliers. Summation by parts or Fourier inversion of the periodic edge integrands as in Section 17.3 then gives (17.7)–(17.8). Only the zero reciprocal displacement occurs because the momenta are at most $3\kappa$ and the orders are $O(|\log\kappa|)$. The cancellation in Section 17.4 is exact.

In Section 18 the parameter $v$ in the graph bounds becomes $h\kappa^{2N+2d-4}$. Identity (18.7) is unchanged and $v^{1/2}\le\kappa^3$ still holds. The shell error outside the annulus in (18.2) is $O(\delta/\kappa)$ as before. The graph bound therefore gives (17.5), with constants allowed to depend on the finite reduction. In (17.6) the ratio $t/\Gamma=\kappa^{-N-d+2}$ is only a fixed power, overcome by taking $A_1$ large as there. This proves the scaled resolvent limit first on the open upper set. The estimates (54.1)–(54.3) return it to the original physical response. Finally the measures in (18.8) are those of the **original** wave operator, so Section 18.4 gives both assertions of (50.3), including when the limiting Cauchy law degenerates to a mass at zero in an exceptional direction. This completes the finite-order proof.

**Numerical.** [The final rows of the order tests](../data/check_harmonic.txt) give the two-insertion bound before constants, divided by $\kappa^N$, on short dyadic scales. The compensated expansion and graph tests are in [check_resolvent.py](../scripts/check_resolvent.py).
