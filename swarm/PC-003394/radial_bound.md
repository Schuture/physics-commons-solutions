# Checks on the radial branch

These two inequalities supplement the numerical tests in Sections 1 and 3 of [the solution](solution.md). They concern a specified set of dimensionless coefficients or a given profile. The map from temperature to these data is numerical.

## A lower bound close to coexistence

Use the reduced fields and action of Section 3. Write
$$p=d/\sqrt b,\qquad k=a/\sqrt b,\qquad F=\sqrt{-y}/x,$$
and let $V(u,j)$ be the reduced potential in the integrand, with $V(0,j_f)=0$. For
$$0.91\le p<1,\qquad k\ge2.6,\qquad F\ge2.15,$$
any nontrivial finite-action stationary radial bubble in this model satisfies $B>153.3$. This check avoids a thin-wall shooting extrapolation.

To see this, first minimize pointwise over the real $j$ field,
$$
V(u,j)\ \ge\ P_{p,k}(u)=
\tfrac14\left[u^4-2u^2+p^2-(p-ku^2)_+^2\right],
\qquad X_+=\max(0,X).
$$
This expression increases weakly with both $p$ and $k$. It is bounded below by $-(1-p^2)/4\ge-\delta$, with $\delta=(1-0.91^2)/4$, since $(p-ku^2)_+\le(1-u^2)_+$. On $0\le |u|\le u_0=3/4$ we have the stronger bound $V\ge P_{0.91,2.6}(u)\ge0$. Indeed, as a function of $u^2$, $P_{0.91,2.6}$ starts at zero, has a single maximum on its first quadratic piece, and decreases on its second piece up to $u^2=1$. Its value at $u_0$ is positive.

Write $B/(4\pi F)=K+J$ with $K>0$ the integrated gradient energy and $J$ the integrated potential. A dilation replacing the fields at $z$ by their values at $z/\lambda$ gives $\lambda K+\lambda^3 J$. Stationarity implies $K+3J=0$. Thus $J<0$ and the original stationary action is the maximum under these dilations. The profile must cross $|u|=u_0$ on its way to the false phase. Denote the last crossing radius by $R$.

For the dilated configuration the interior contributes at least $-\delta(\lambda R)^3/3$. In the exterior use $z^2\ge(\lambda R)^2$ and
$$\tfrac12 u'^2+\tfrac12 j'^2+V\ge |u'|\sqrt{2P_{0.91,2.6}(u)}.$$
The exterior contribution is therefore at least $(\lambda R)^2 s$, where $s=\int_0^{3/4}\sqrt{2P_{0.91,2.6}(u)}\,du$. This argument does not require monotonic fields. Taking $\lambda R=2s/\delta$ gives
$$
 B\ \ge\ \frac{16\pi F}{3}\frac{s^3}{\delta^2}.
$$
[radial_bound.py](radial_bound.py) uses 1024 rational subintervals and the smaller endpoint value in each, valid by the single-maximum property. It rounds square roots down by integer arithmetic and uses $\pi>3.14$. It checks $s>0.1988$ and $B>153.3$. To check the arithmetic independently, run `python3 radial_bound.py` with only the standard library.

[branch_checks.py](branch_checks.py) evaluates additional bubbles at $p=0.89,0.90,0.91$ and samples the matching inequalities between the last point and $T_c$ for each mass in [the scan](data/bounce_check.json). The conditional inequality is analytic. Its application to the matching trajectory and the search below $p=0.91$ are numerical. In particular, this file does not certify a global minimum across all temperatures, histories or EFT corrections.

## Stability of the zero-singlet sphaleron against singlet fluctuations

In Section 5 notation set $V_-=\max(-M^2,0)$. In each partial wave the reduced radial perturbation $u=\xi\,\delta s$ obeys $u(0)=0$. Cauchy–Schwarz gives $|u(\xi)|^2\le\xi\int_0^\infty |u'|^2\,d\xi$. Hence
$$
\int_0^\infty\left[|u'|^2+\left(M^2+\frac{\ell(\ell+1)}{\xi^2}\right)|u|^2\right]d\xi
\ge
\left(1-\int_0^\infty \xi V_-\,d\xi\right)\int_0^\infty |u'|^2\,d\xi .
$$
This is a sufficient test for the decoupled singlet block. [The numerical check](data/branch_checks.json) integrates to $\xi=30$ on two radial meshes at 33 cooling temperatures at the restored crossing, checking that the negative part has vanished in the tail of the numerical profiles. Neither this test nor the seed tests establish global uniqueness or determine the full gauge–Higgs spectrum.
