# 4O. Can loss be invisible to every order on an interval?

**Proved.** On the line, for a fixed law, complete cancellation on an interval in the sense of *frequency-tested Taylor coefficients of the infinite-volume exponent* implies actual transparency in the Lyapunov sense. We prove a dichotomy valid even for singular correlations, with an explicit positive-square recursion in Section 4P for its finite-order alternative. There is no assumption of convergence of perturbation theory at a real energy.

## O1. Statement and conventions

Let the point process be stationary with a deterministic positive lower spacing bound. A random translate of a periodic example is allowed. Use either point potentials with strength $v=W$ or nonoverlapping dielectric layers with a given $b>0$ and contrast $v=\lambda>-1$. Use (2.1) with this comb, with arbitrary intensity. Use the expected log norm per length in the limit as in F1. No mixing or ergodicity is needed for this convention. Let $I$ be an open interval of positive **energies**. Smooth compact tests in energy or wavenumber are equivalent here by change of variables.

For every $\varphi\in C_c^\infty(I)$ the real function
$$
         G_\varphi(v)=\int_I \varphi(E)\,\gamma(E,v)\,dE           \tag{4O.1}
$$
is $C^\infty$ on the admissible real contrast range. Take $v_0$ in this range such that $G_\varphi(v_0)=0$ for every such test. For example, $v_0=0$ always works. Exactly one of the following alternatives holds.

* For some finite $r\ge1$ there is a **nonzero positive locally finite measure** $\mathcal L$ on $I$ such that
$$
    G_\varphi(v_0+h)= h^{2r}\int_I\varphi\,d\mathcal L
                                 +O_\varphi(|h|^{2r+1}).        \tag{4O.2}
$$
  This holds for every test. A nonnegative test with positive leading integral witnesses positive loss on a positive-measure set in its support at every sufficiently small nonzero $h$.
* For every compact $J\subset I$ there is $h_J>0$ such that
$$
          \gamma(E,v_0+h)=0
                  \quad (E\in J,\ |h|<h_J).                   \tag{4O.3}
$$
  On a neighborhood of $J$ the powers of all lengths are bounded below by a strictly positive constant and the spectrum is purely absolutely continuous there, almost surely, for each such $h$. The constants can be uniform on $J$ for these $h$ after reducing $h_J$. Power refers to the individual sample with identical leads.

In particular the second conclusion holds if $G_\varphi$ is flat at $v_0$ for every test, even if one knows only that the interval is lossless a.e. for a sequence of distinct contrasts tending to $v_0$. A common interval is essential in that assertion. The theorem says nothing of this kind for pointwise cancellations at one frequency. Also, vanishing of Taylor coefficients of **finite samples** after a subsequent limit needs justification before it can be used here.

For a stealth gap and $v_0=0$, $I\subset(0,K^2/4)$, Section 4F gives $r\ge2$ in the first alternative and identifies the fourth-order test exactly. One can decide to continue at order six by testing the additional marked diffraction in (4F.4). Section 4P identifies the test to make at every subsequent order. The statement for a reference $v_0\ne0$ is useful for varying the contrast **keeping the same positions** after designing a band as in Section 4H. The alternative does not presume that the band survives such a change.

## O2. Complex energy and complex contrast

We give details of the analytic argument. Work locally over a compact real energy interval, and near a fixed real contrast $v_0$. Use complex energy $z=x+i y$ and complex contrast $v$. On a **unit** cell the physical matrices in $(u,u')$ and their inverses are uniformly bounded on compact parameter sets, and analytic by the interval and jump formulas. The cell bounds
$$
 c\|(u,u')_{\rm in}\|^2\le\int_{\rm cell}|u|^2\,dx'
       \le C\|(u,u')_{\rm in}\|^2
$$
hold uniformly. For points one of the intervals between jumps or cuts has a fixed minimum length by the count bound. Use bounded inverse transfers and compactness on that free interval. For layers take a piece of fixed minimum length in either phase. Integrals or sums of $|u|^2$ at the points are bounded above by $C\|(u,u')_{\rm in}\|^2$ as well. Adopt half-open cells for jumps. The probability of a point on a fixed cut is zero by stationarity.

In a small wedge
$$
      0<y<y_0,\qquad |\operatorname{Im}v|<c_0 y,\qquad
                 |\operatorname{Re}v-v_0|<a_0                 \tag{4O.4}
$$
the flux $\operatorname{Im}\bar u u'$ drops over each unit cell by at least $c y\|(u,u')_{\rm in}\|^2$. For points the drop is
$y\int |u|^2-\operatorname{Im}v\sum |u(x_i)|^2$.
For layers the density of the drop is
$[y(1+\operatorname{Re}v\, I_b)+x\operatorname{Im}v\, I_b]|u|^2$
with $I_b$ the layer indicator. The estimates prove the claim by choosing $c_0$ small. It is enough that the integrated drop holds at the cuts.

Use the constant traveling basis $C$ of Section 2 with derivative scale one. Use input $(0,1)$ in it. At the cuts the moduli of the upper and lower traveling components $a,b'$ satisfy $|a|^2-|b'|^2\le-1$. The prime on $b'$ here names a component. In particular $|a/b'|\le1$. Write $F_N(z,v)$ for the expectation of the analytic log of the final lower component divided by $N$, using $N$ unit cells. These functions can be chosen uniformly bounded on a sufficiently small local wedge. Indeed, writing a step as $M$, each ratio of successive lower components is
$$
                 M_{22}(1+(M_{21}/M_{22}) a/b').
$$
On the real slice $|M_{22}|^2=1+|M_{21}|^2$, so by uniform boundedness and continuity the modulus of the term added to one is $\le r_0<1$ also in the local wedge. The first factor has a bounded analytic log there by staying within half the modulus of its value at the center real parameters, taking the initial argument in $(-\pi,\pi]$. Add these step logs. This convention is measurable, and expectation preserves holomorphy by the uniform bounds. It gives smooth boundary values locally at each finite $N$ by the same argument and finite-product bounds, with no need for derivative bounds independent of $N$ at the boundary.

On the real slice $\operatorname{Re}F_N$ differs from the expected normalized log norm by at most $(\log 2)/N$ in this basis. Thus it converges pointwise there to $\gamma$ by subadditivity. Take a subsequential locally uniform limit $F$ in the wedge, using Cauchy estimates on smaller polydisks and diagonal selection. We only need **one** such limit. In particular, writing $F_n^*(z)=[h^n]F(z,v_0+h)$ for a complex Taylor coefficient,
$$
                 |F_n^*(x+iy)|\le C(C_0/y)^n                  \tag{4O.5}
$$
by Cauchy's formula in contrast, reducing $y_0$ if necessary. This estimate is independent of any boundary regularity of the exponent.

## O3. Smooth tested dependence and removal of the possible flat remainder

For $s$ a nonnegative integer put
$$
 \Phi_s(x,y)=\zeta(y)\sum_{l=0}^s
            \frac{(-1)^l y^{2l+1}}{(2l+1)!}\,\varphi^{(2l)}(x),
$$
where $\zeta$ is one near zero and supported inside the available height. Work locally and use partitions of unity. Then $\Phi_s=0$, $\partial_y\Phi_s=\varphi$ at zero, and $\Delta\Phi_s=O_\varphi(y^{2s+1})$ there. As in F3 the tested boundary real part of $F_N$ at a real $v$ is
$-\int\operatorname{Re} F_N\,\Delta\Phi_s\,dx\,dy$.
Pass to the limit by bounded convergence on the boundary and in the interior. The identity holds with $G_\varphi(v)$ on the left and $F$ on the right. The right side has continuous real derivatives in $v$ of every order $n<2s+2$, by (4O.5) also at nearby real centers. Choosing $s$ as large as desired proves the smoothness assertion and gives
$$
      G_\varphi^{(n)}(v_0)/n!
                =-\int\operatorname{Re}F_n^*\,\Delta\Phi_s\,dx\,dy .
                                                               \tag{4O.6}
$$

We recall two elementary facts about boundary values used below. An analytic function bounded by $C y^{-m}$ above a real interval, for fixed integer $m\ge0$, has a distributional boundary value there. On a smaller rectangle take $m+1$ analytic primitives in succession. Integration vertically from a fixed positive height shows that the first $m$ integrations reduce the bound successively to $O(1+|\log y|)$ and the last gives a continuous extension to the boundary, with uniform convergence on compact horizontal subintervals. For $m=0$ use one primitive directly. Bounds are uniform in families with the indicated bound by fixing the constants of integration on the top segment. The distributional limit follows by differentiating in $x$. In particular (4O.6) is the boundary pairing of $\operatorname{Re}F_n^*$: apply the harmonic identity at height shifted by $\eta>0$ to $F_n^*(z+i\eta)$ and let $\eta$ decrease to zero by the estimate on $\Delta\Phi_s$.

Second, two such analytic functions above and below with the same distributional boundary value glue analytically. Take the same sufficient number of primitives. Their continuous limits differ on the interval by a polynomial of degree less than the number of integrations, since the corresponding distributional derivative is zero (one can also smooth in $x$ first). Subtract that polynomial on one side. The continuous function thus obtained is analytic by the triangle integral test, splitting triangles at the real segment and translating the two parts slightly into the respective open regions. Differentiate back. On smaller compact sets uniform bounds on the original primitives give uniform bounds on the continuation by Cauchy estimates, since the polynomial is controlled by its values at a fixed finite set of distinct points in the segment. This last assertion is for **fixed** $m$.

If there is a least order $n$ for which some derivative in (4O.6) is nonzero on $I$, Taylor's formula gives the expansion. Nonnegativity of every $G_\varphi$ for nonnegative tests and both signs of the contrast increment forces $n$ even and its coefficient a positive distribution, hence a locally finite positive measure as in F1. Indeed a general real test is a difference of two nonnegative tests. This proves (4O.2). Otherwise the boundary real part of **each** $F_n^*$ is zero locally. Glue it to $-\overline{F_n^*(\bar z)}$ below. The reflected functions are now analytic on a common energy neighborhood, and satisfy (4O.5) with $|y|$ on both sides.

It is crucial here to control the growth **as $n$ increases**. Use a circle of fixed radius $R>0$ inside the neighborhood centered at any $z$ in a smaller rectangle about the real interval, $|\operatorname{Im}z|<R/2$. By the sub-mean inequality for the logarithm of the modulus,
$$
 \begin{split}
 \log |F_n^*(z)|
 &\le \log C+n\log C_0
    -\frac{n}{2\pi}\int_0^{2\pi}
              \log|\operatorname{Im}z+R\sin t|\,dt\\
 &=\log C+n\log(2C_0/R).                                    \tag{4O.7}
 \end{split}
$$
For the integral, multiply the sine expression by $2i e^{it}/R$. The resulting quadratic has both roots on the unit circle. Each root contributes mean zero to the log modulus, by the mean-value property first with the root scaled inside the disk and then by integrability of the logarithmic singularity in the limit. The same factorization of zeros in a disk and the mean-value property on the nonvanishing part give the sub-mean inequality. The two exceptional points of the circle cost nothing. An identically zero coefficient already satisfies the resulting bound.

Thus the Taylor series really converges on a bidisk of positive radius about the real pair. It agrees with $F$ above the interval, first at positive height in the Taylor disk of (4O.4), then by uniqueness on the overlap. For real $v$ near $v_0$ the continuation is purely imaginary on the real energy segment. The boundary test therefore gives $\gamma(E,v)=0$ a.e. locally on that segment. On a compact $J\subset I$ use a finite cover with slack. In particular the size of the contrast neighborhood can be taken uniform. If instead we started with zeros at a sequence converging to $v_0$, the smooth tested functions have every derivative zero there, since a least nonzero Taylor term could not have such zeros. This proves the flatness implication at the level of a.e. energies.

## O4. From an a.e. zero interval to uniformly bounded products

We prove the stronger assertions in O1. This step works for **any** real reference contrast with zero exponent a.e. on an open interval. It also supplies the analytic coordinates used in Section 4P.

At fixed real $v$ and upper energy $z$, the flux construction of Section 3.2 works verbatim at integer cuts. Use the unit-cell integral bounds of O2. At noninteger cuts inside a cell the rays are uniformly separated and have fluxes comparable to squared norms on compact subsets of the upper energy half-plane, by bounded cell condition numbers and the sign of the flux derivative. For the future ray use control by flux at the right cut, and for the past ray use the left. The growth rate upstairs is given by the stationary mean log stretch of the past ray. It is also $\operatorname{Re}F(z,v)$. Indeed the input $(0,1)$ has flux $-1$ and so is separated from the future ray, whose flux is positive. Its component on the growing line is bounded away from zero on these compact subsets, giving the same rate for the modulus of the output lower component by the flux sign and the separation of the two output rays. Here and below rates on the upper half-plane use these fixed real physical parameters.

The identities (3.5) hold without independent label approximations. Repeat a sample of $N$ **actual cells** periodically as a word of unit transfers with its weights and point jumps. Even if layers are cut at the seam the repeated equation has the same one-cell bounds. Its periodic rate and derivative have the formulas of Section 3.2. The two stationary rays at a cut at least $l$ cells from either seam differ from the original ones by $O(e^{-c l})$, uniformly on compact subsets of the upper half-plane, by the disk contraction in that section. For the integrals over the cell the same comparison holds, using the original common physical transfer inside the cell. Hence taking expected periodic averages gives convergence of the rate and the right sides in (3.5) locally uniformly. Harmonic convergence gives convergence of derivatives, as there.

If $\gamma=0$ a.e. on the interval, O3 at order zero alone gives analytic continuation across the interval of $F$ at this fixed $v$, purely imaginary on the real segment. Thus writing $U=\operatorname{Re}F$ we have
$$
             U(x+i y)/y-\partial_y U(x+i y)=O(y^2)
$$
locally there by odd reflection. Equations (3.5) and (3.10) imply that the two bounded Schur functions $s_+,\overline{s_-}$ of Section 3.4 approach one another in mean square, in the probability space and locally in real energy. The average over the unit cell equals the expectation at a single cut here by full stationarity, with the weight bounded below. By taking distributional boundary tests as in O3, the boundary values at this cut agree almost surely. To use one common event, take a countable dense set of tests in $L^1$ on compact subintervals, and use the uniform bound one. Do this at all integer cuts.

Glue $s_+(z)$ above to $\overline{s_-(\bar z)}$ below. This gives an analytic function on each local disk of continuation bounded by one by continuity. On compact subintervals the modulus on the real segment is uniformly **less** than one, with a bound independent of the sample, cut and $v$ in any compact contrast set admitting the common zero interval. Indeed at any fixed positive height in the disk the modulus stays uniformly below one by the flux estimates. If uniform strictness failed on a smaller compact set, take a locally uniformly convergent subsequence of the bounded analytic functions and use the interior maximum principle on its limit. Cauchy estimates thus also give a uniform complex neighborhood with strictness.

Here are explicit coordinates. Put $w_j(z)=-s_-(z)$, continued at cut $j$ by this gluing, and $f^\sharp(z)=\overline{f(\bar z)}$. Use
$$
     Q_j(z)=(1-w_j w_j^\sharp)^{-1/2}
                    \begin{pmatrix}1&w_j\\w_j^\sharp&1\end{pmatrix}
                                                               \tag{4O.8}
$$
with the root positive on the segment. These analytic matrices are uniformly bounded with bounded inverses on smaller neighborhoods, are stationary and are transfers of the form in G1 on the real axis. Their second columns are the past rays in the fixed traveling basis since the slope there is $i(w_j-1)/(w_j+1)$. The first columns are the future rays by $w_j^\sharp=-s_+(z)$. Let $M_j$ be the unit step in that same basis. Thus
$$
      Q_{j+1}^{-1} M_j Q_j=
                      \operatorname{diag}(\alpha_j,\alpha_j^{-1}),
                       \qquad \alpha_j^\sharp=\alpha_j^{-1}.
                                                               \tag{4O.9}
$$
The first identity continues analytically from above, the second from the real line by conjugacy of the diagonal entries there. All quantities have measurable versions, e.g. by taking vertical limits and Taylor continuation or by the integral formulas in O3. The identities hold simultaneously over the local neighborhoods by continuity.

This proves uniform boundedness of every real product at the cuts. Arbitrary ends change the bounds only by uniform constants. Hence $\gamma=0$ everywhere on the indicated intervals by definition, and (3.2) gives the power assertion. The cutoff and resolvent proof of H4, using the cell estimates of O2, proves the spectral assertion. If a simultaneous event for a range of $v$ is desired, take the countably many cuts, rational contrasts in that range and exhaust compact subintervals. The uniform **product** bounds pass to every contrast by continuity for finite products. That is enough for all the spectral and power statements. This proves O1.

For use in the next section we record the uniform estimate, with $Y=\operatorname{Im}z>0$ in the smaller neighborhood,
$$
 \left|\prod_{j=l}^{l+n-1}\alpha_j(z)^2\right|
                      \le C e^{-c nY},\qquad n\ge1 .           \tag{4O.10}
$$
The future solution has positive flux comparable to squared norm there, by (4O.8) and the strict disk bound. Each cell decreases this flux by at least $c Y$ times the incident flux by (3.4). The comparison with norms is needed only at the two ends. For the lower half-plane the same estimate holds for the inverse product with $|Y|$.

**Numerical.** [check_dichotomy.py](../scripts/check_dichotomy.py) tests the integrated complex flux inequality for both models, the projective disk estimate and the logarithmic mean in (4O.7). See [output](../data/check_dichotomy.txt). The existence of the bidisk in this proof uses analytic estimates, with no numerical convergence assumption.
