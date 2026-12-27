# 35. Keeping the cells at the two ends fixed

**Proved.** Deforming a ball past a rough source does not in general differentiate the source in $L^2$. This section makes the positions in the finitely many affected cells into integration variables. It also establishes (34.2) for the deformation $h$ in the absence of Bragg peaks. Only Sections 14 and 28–29, and the elementary bounds of Section 34, are used.

## 35.1 Inverse coordinates

Use a set $J\subset\mathbb Z^d$ of size at most a fixed $J_0$. This letter in Section 35 denotes sites. Later take all sites within distance $10\sqrt d$ of either of two specified unit cubes in the label coordinates, allowing also for the bounded origin shift. This gives a fixed $J_0$. Condition on the auxiliary $X_j^0$ and all jitters except those in $J$. At first hold $b$ fixed. Write
$$
                    d_j=X_j+c_j,\qquad j\in J ,
$$
so the locations in these clusters are obtained simply by applying the deformation to $d_j+z_{j,b'}$ for each offset indexed by $b'$. Solve for the input jitter given $d_J$ by using (14.4) with the substitutions
$$
   X_j=d_j-c_j,\quad u_{j,b'}=d_j+z_{j,b'}\quad (j\in J).
                                                               \tag{35.1}
$$
In particular the last formula is used also in $Y$ on these sites. All other inputs in (14.4) are unchanged. Only the linear $X$ term at these sites still depends on $c$. The extra absolute derivative in sup norm is $\le C J_0 K^d$ by (14.5). Its absolute kernel is summable with arbitrarily many fixed moments uniformly in $J$ for fixed $K$. By taking the original contraction constant a little smaller, the new one is still $<1/2$. The forcing differs at most by $C J_0 K^d$ from setting the selected jitters to zero, on any fixed bounded range of $d_J$, by the same kernel estimate and the factorial in the series. Thus the map stays in the original ball for small enough $K$. These statements apply to either the finite-regularity deformations of Section 28 or the ones constructed below.

Write $c^J$ for the new solution. The inverse jitter coordinates are
$$
          \zeta_j=d_j-X_j^0-c_j^J,\qquad j\in J.                \tag{35.2}
$$
Indeed substituting back into (14.4) verifies both inverse identities by uniqueness whenever the resulting inputs are in support. The matrix $\partial_{d_J} c_J^J$ has sup norm $O(J_0 K^d)$ by contraction, so the Jacobian $\det(1-\partial_{d_J}c_J^J)$ is positive. We can integrate over $\|d_j-X_j^0\|_\infty\le1/10$ when the original jitter half width is $<1/100$, since the correction has norm at most $1/32$. The inverse map is one-to-one there by its derivative bound and the density vanishes near the boundary. The geometry retains uniform cluster separation for all these $d_J$, including where the density is zero, by the $1/4$ neighbor difference bound of Section 14.1. Equation (14.4) still gives the exact gap. These facts will justify applying estimates to the operator throughout a continuation in an integration parameter.

## 35.2 Derivative estimates on the intensity adjustment

We prove that $h$ obtained by (14.11) in this variant satisfies (34.2). A direct repeated estimate of composition with a map having Lipschitz constant slightly larger than one could lose the radius in the derivative bounds. Formula (35.1) makes the $h$ arguments at the chosen site *translations*.

For $\alpha=1/2$, $r=1,2$ use the norms
$$
       |F|_{r,\delta}=\sum_{m\ge0}
       \frac{\delta^m}{m!M_m}\|D^m F\|_{C^{r,\alpha}},           \tag{35.3}
$$
where $\delta>0$ will be small and fixed. On sequences use bounded-sequence-valued functions of the parameter, with sup norm on the range. On finite-dimensional variables take multilinear operator norms. Use the sum of the supremum norms through order $r$ and the last Hölder seminorm. Products, including tensor contractions of norm at most one, have norm at most $C_r$ times the product of these norms, by the product rule and $M_j M_k\le M_{j+k}$. Constants for combining $k$ factors can be taken $\le C^{k+1}$. All estimates with infinite positive series may first be used on the partial sums through any derivative order.

We detail two composition estimates. For a map $F$ into a bounded range, with $C^{2,\alpha}$ norm bounded by a fixed constant (a constant translation of the range is harmless for periodic outer functions), set
$$
       p(F)=\sum_{m\ge1}\frac{\delta^m}{m!M_m}
                         \|D^m F\|_{C^{2,\alpha}} .
$$
The order-zero summand in $|h\circ F|_{2,\delta}$ is at most $C\|h\|_{C^{2,\alpha}}$. The remaining sum is at most
$$
      C\sum_{k\ge1}
         \frac{\|D^k h\|_{C^{2,\alpha}}}{k!M_k}
                                       (C\,p(F))^k.             \tag{35.4}
$$
Indeed compose $D^k h$ with $F$ before estimating each coefficient in the chain rule of Section 34.1. By differentiating this tensor field up to twice and taking the Hölder difference its $C^{2,\alpha}$ norm is bounded by $C\|D^k h\|_{C^{2,\alpha}}$, uniformly in $k$. The product bound and the same weight calculation yield (35.4).

* For $F=q+u$ with fixed $q$ and $|u|_{2,\delta}\le\delta/(2C)$ this gives
$$
      |h(q+u)-h(q)|_{2,\delta}
                    \le C'(1+\delta^{-1})|h|_{2,\delta}|u|_{2,\delta}.
                                                               \tag{35.5}
$$
For the order-zero summand use the mean value bound for the value difference and the chain rule for the first two derivatives, each containing a derivative of $u$. In the Hölder estimate for the second derivative use $\|D^2 h\|_{C^{0,\alpha}}$ and the bounded Lipschitz norm of $u$ in the composition. The other summands follow from (35.4) since $p(F)\le |u|_{2,\delta}$.
* For a fixed outer function $r_0$ satisfying (34.2), including any fixed derivative of the jitter density, the composition has bounded norm if $p(F)$ is sufficiently small depending on $r_0$ and the bound on $F$ in $C^{2,\alpha}$. Indeed the coefficients of (35.4) grow at most exponentially. In particular this applies to $F(y)=y+q+u(y)$ on a fixed cube, with bounded $q$, $\delta$ sufficiently small and $|u|_{2,\delta}$ sufficiently small. Here $p(F)\le C\delta+|u|_{2,\delta}$. The same bounds hold for $r=1$ and with a fixed derivative of $r_0$ as outer function by decreasing $\delta$.

To apply these facts set $J=\{0\}$, fix the offset $b'$ at which the intensity is evaluated, and write $d_0=y-z_{0,b'}$ with $y$ in a fixed cube, e.g. $[-2,2]^d$. Use the larger domain of (35.1) here, solely to evaluate the density. Let $c^*$ solve (14.4) for $\zeta_0=0$. We claim, with the norm taken in $y$,
$$
             |c^J-c^*|_{2,\delta}\le C_1 K^d                 \tag{35.6}
$$
if $|h|_{2,\delta}\le\epsilon_0$ for a sufficiently small fixed $\epsilon_0$. First choose $\delta$ small for the second composition estimate, then $\epsilon_0$ small compared with $\delta$, then $K$ small. The constants are independent of the hierarchy radii and of $a$ small. The following bounds verify the claim by iteration from $c^*$.

At site zero the new inputs of $h$ are $y+z_{0,b''}-z_{0,b'}$ for the various offsets $b''$. Thus these $h$ terms have norm at most $|h|_{2,\delta}$ by translation. The other local factors at that site have bounded norms, using (35.1) and assuming (35.6) for the iterate. All site-zero terms in the difference of the two fixed point equations have total norm at most $C K^d$, by the pointwise kernel bound (14.5) and product estimates with at most exponential growth in the degree before the factorial. At every other site the change from the reference $h$ term is bounded by (35.5) times the change of $c$ there, with $q$ the constant reference argument. For the terms of degree $\ge2$ use the product difference, changing one factor at a time. The total contribution of the other sites to the new difference in norm is bounded by
$$
        C\big((1+\delta^{-1})\epsilon_0+
                   K[1+(1+\delta^{-1})\epsilon_0]\big)\,
                              |c^{\rm iterate}-c^*|_{2,\delta}.
$$
Here one uses the kernel mass estimates (14.5) and $\sum C^m m K^{m-1}/m!=O(K)$ starting at $m=2$. These calculations with sequence-valued norms are componentwise estimates with suprema before the summation in derivative order. Hence (35.6) follows by taking this last coefficient below $1/2$ and $C_1$ large fixed, then taking $C_1 K^d$ small enough for (35.5). Passing bounds through a uniform limit in each output component follows by compactness for every fixed order on the cube, retaining the supremum and Hölder bounds by limits. Equivalently the derivatives are those of the contracting implicit equation, and the partial sums of the bounds pass to the limit.

For the density $f_h$ the conditional summand in this cube is, with $r$ the jitter density,
$$
 r(y-z_{0,b'}-X_0^0-c_0^J(y))
                         \det(1-\partial_y c_0^J(y)).
$$
It vanishes on a fixed neighborhood of the cube boundary and may be extended by zero before periodization. Subtract $r(y-z_{0,b'}-X_0^0)$. The difference is bounded in $|\cdot|_{1,\delta}$ by
$C(|c_0^*|+K^d)$.
For the determinant use (35.6), since its nonconstant terms contain at least one derivative. For the density use the integral of the composed first derivative times the change of argument, with the second composition estimate (the constant $c_0^*$ enters only as a bounded translation). Periodization only changes constants since support is fixed and there is a zero collar. Now $\mathbb E |c_0^*|\le C K$ by (28.10) and the $O(K^d)$ effect of fixing one jitter. The baseline density averages to one by Section 14.3. Consequently
$$
                             |f_h-1|_{1,\delta}\le C K .
$$
The conditional estimate (28.10) requires only the small initial $C^1$ bound on $h$ and mean zero. Independence of the auxiliary inputs from the offsets is preserved.

Estimate (14.10) commutes with all the directional derivatives in (35.3), with the same constant. To see uniformity in the tensor order one can apply the heat kernel estimates there directly to tensor-valued data using the multilinear norm, taking a supremum over the extra directions. The determinant remainder $\mathcal N$ in (14.11) is at least quadratic in $D h$. Thus the iteration (14.11) maps the ball $|h|_{2,\delta}\le\epsilon_0$ into itself, with output bounded by $C(K+\epsilon_0^2)$. Choose $\epsilon_0$ and then $K$ accordingly. Starting at zero this is exactly the iteration already proved convergent in Section 28.3. Compactness as in (35.6) gives the same norm bound at the limit. This proves (34.2) for $h$. All estimates allow requiring $K$ smaller before the later choices of $b_0,a$ and the hierarchy radii.

## 35.3 A direction excluding two ends

Fix positions via (35.1) at all $j\in J$. In addition fix $b_j$ there. Outside $J$ vary every $b_j$ by the same addition $s$. By Section 34.1 the centers and their corrections satisfy (34.2) in $s$, uniformly for allowable parameters. Indeed the fixed point equation with substitutions has (34.2) as a map of the unknowns and real parameters. The factorial series uses multilinear maps bounded by $C^m$ at degree $m$ and has analytic majorants on the bounded range, and $h$ has just been treated. The estimates also include derivatives in the bounded number of inverse coordinates $d_J$ and hence the Jacobian in (35.2).

The strict derivative sign (29.5) still holds in physical space, uniformly in these choices. In (29.7) the velocities are now exactly zero on the fixed sites, and the same estimates as there hold outside. This follows from the direct dependence in (14.4) and the modified contraction as for (14.13), since the sites in $J$ make no direct contribution to the $s$ variation. The expansions (29.9) and (29.10) therefore have the **same** leading terms with their sums restricted to $j\notin J$, and the same error bounds. Their proofs use only the separation, velocity, and sampling estimates. The loss in the sampling lower bound is at most
$$
        \sum_{j\in J}|u_j|^2
               \le J_0\,\frac{|B_{b_0}|}{(2\pi)^d}\|u\|^2
$$
by Fourier inversion and Cauchy–Schwarz for the band-limited field. Choose $b_0$ small enough at the stage of (29.10), then $a$ as there. We have this sign for the entire range of (35.2) used for integration.

**Numerical.** [check_decay.py](../scripts/check_decay.py) checks the inverse Jacobian on a finite projection, holds three neighboring centers and a distant center fixed, and tests the discarded-sample inequality in two and three dimensions. See [output](../data/check_decay.txt).
