# Checking the previous claim and locating its obstruction

**Analytic check and corollary.** I used Qingyun Qian's [Physics Commons #10746](https://github.com/OpenRSI-Foundation/physics-commons/issues/10746) as the starting point, specifically commit [f66ade7](https://github.com/QingyunQian/OpenProblemHunter/tree/f66ade7e8369921e510ceda692f1084fef2d2295/problems/PC-009841). The scope in [proof.md](https://github.com/QingyunQian/OpenProblemHunter/blob/f66ade7e8369921e510ceda692f1084fef2d2295/problems/PC-009841/proof.md) and [filling.md](https://github.com/QingyunQian/OpenProblemHunter/blob/f66ade7e8369921e510ceda692f1084fef2d2295/problems/PC-009841/filling.md) is all $r>0$ at full filling plus an interval touching full filling for $\sinh^2 r<1$. It uses fixed TV and Haar tolerances. This is a posted claim. No assumption about its review status is needed.

I checked the normalization in [correction.md](https://github.com/QingyunQian/OpenProblemHunter/blob/f66ade7e8369921e510ceda692f1084fef2d2295/problems/PC-009841/correction.md). For $Y\sim{\rm Beta}(K,b)$ the norm squared of the shifted Jacobi polynomial of degree $h$ with parameters $b-1,K-1$ is $(K)_h(b)_h(K+b-1)/(h!(K+b-1)_h(K+b+2h-1))$. Indeed by Rodrigues integration by parts the norm equals the leading coefficient $(K+b+h-1)_h/h!$ times the ratio of the beta integrals with both arguments raised by $h$ to their original value. This yields the corrected factor $(K+b+2h-1)/(K+b+h-1)$ in the projected squared mass after the moment integral, and at degree one the Haar occupation weight is $n(m-k)/[(m+n)k]$. The latter follows directly by projecting the means $nH_{ii}/k$ on centered occupations, whose uniform-composition covariance on the zero-sum space is $n(m+n)/(m(m+1))$ and using $H_{ii}\sim{\rm Beta}(k,m-k)$ at partial filling.

The key distinction in the posted proof is between a trace and an operator norm on a fixed occupation degree. Its pair revelation argument is consistent with this distinction. For geometric variables with parameter $q$ the linear factor of variance one loses squared norm $q^2/2$ on average when unresolved positive pairs are symmetrized. Indeed the lost variance is the positive-pair probability times one quarter of the conditional mean squared difference, which is two by memorylessness after scaling. The conditioning on total is handled there by unused sites and a tilt. Its [sampler](https://github.com/QingyunQian/OpenProblemHunter/blob/f66ade7e8369921e510ceda692f1084fef2d2295/problems/PC-009841/algorithm.md) averages occupation polynomials over the exact mask and proposes from uniform compositions. The result here independently proves sampling in the prior regimes (a sufficiently small width below one always lies on the sampling side), without using an angular tail bound from that claim.

## Why fixed angular truncation fails across the new boundary

For $\alpha(3+\rho)\le2$, the TV error of the ideal fixed-degree truncated, clipped and normalized sampler of that form tends to **one in Haar probability**, for any fixed degree. This includes the sampler which knows the total and uses degree at most a fixed constant separately in each retained sector. We mean the mathematical prescription of projecting the number likelihood, then conditioning on the mask, taking positive part and normalizing. Changes on sectors of total probability $o(1)$ or implementation errors $o(1)$ in mean TV leave the conclusion unchanged.

Here are details showing the mean square bound needed for the obstruction in [sampler.md](sampler.md), without taking the formula for all angular weights as an assumption. Work at fixed $j$ and $n/m\to\rho$, and use the uniform composition measure $\nu$. With $\phi_\gamma(x)=\prod_i\binom{x_i}{\gamma_i}$, consider
\[
 h_b(x)=\sum_{|\gamma|=j} b_\gamma\phi_\gamma(x),
 \qquad \sum_i(\eta_i+1)b_{\eta+e_i}=0\quad(|\eta|=j-1).
\]
As in #10746, this space is the orthogonal degree $j$ piece, with
\[
 \|h_b\|_\nu^2=N_j\sum_\gamma|b_\gamma|^2,\qquad
 N_j=D_{n-j}(m+2j)/D_n(m)\longrightarrow[\rho(1+\rho)]^j.
\]
For a direct verification, the constraint says the coefficient polynomial $\sum b_\gamma t^\gamma$ is translation invariant in the all-ones direction, so the dimension is $D_j(m)-D_{j-1}(m)$. In $h_b$, one may replace $\binom xe$ by $\sum_l\binom el(-u)^{e-l}\binom xl$ for every $u$. For independent geometrics of mean $u$ these polynomials are orthogonal with squared norms $[u(1+u)]^e$, by multiplying their generating functions $(1+(1+u)t)^x/(1+ut)^{x+1}$ and taking the geometric expectation. Hence $h_b$ is orthogonal to lower degrees for every such product measure. Extract the coefficient of $(u/(1+u))^n$ after removing the normalizing power for the product law, for both orthogonality and squared norm. The dimensions exhaust all degrees through $n$ by summing, or by eliminating one coordinate and using triangularity of the binomial basis.

Let $\sigma_j$ be the $j$-particle reduced state of the input. Uniformly choosing $j$ of $n$ particles gives
\[
 \mathbb E_{P^{\rm number}_{U,n}} \phi_\gamma
  =\binom nj\langle\gamma|U^{\otimes j}\sigma_j(U^\dagger)^{\otimes j}|\gamma\rangle .
\]
The diagonal operators with entries $b_\gamma$ in the constraint space belong to the top harmonic irrep of dimension $D_j(m)^2-D_{j-1}(m)^2$. To see this, their symbols on $v^{\otimes j}$ are $\sum_\gamma b_\gamma j! |v|^{2\gamma}/\gamma!$ where the power is coordinatewise. The constraints are exactly annihilation by the complex Laplacian. The symbol identification of all operators with bidegree $(j,j)$ is bijective by expansion. The Laplacian kernel has the stated dimension by adjointness to multiplication by $\|v\|^2$ in the factorial inner product. It contains the highest weight monomial $v_1^j\bar v_m^j$ of weight $(j,0,\ldots,0,-j)$ (or the exchanged convention), whose Weyl dimension already equals the kernel dimension. Thus Schur orthogonality, summing a Euclidean orthonormal basis of $b$'s, bounds the expected squared likelihood mass in degree $j$ by
\[
 \frac{\binom nj^2\operatorname{tr}(\sigma_j^2)}
 {N_j(D_j(m)+D_{j-1}(m))}.
\]
The numerator is $O_j(m^j)$, for example by the input calculation in twocopy.md. In fact the coefficient of $u^j$ in $f_I(\cosh z)/c^{2n}$, $u=d^2/c^2$ in that file's notation, is exactly $\binom nj^2\operatorname{tr}(\sigma_j^2)$. Expanding the rotation on symmetrized particles, choose $j$ from each color to change colors. This exchanges the two chosen particle sets, giving the reduced purity by the swap identity, with all other particles contributing their unchanged factor. Equivalently the inclusion of the two color sectors into the symmetric tensor power is the normalized sum over color assignments. For each initial assignment the possible final assignments changing $j$ in both directions number $\binom nj^2$. On the spin side the polynomial is the $p_I$ average of
\[
 (1-u)^{n-J}\sum_l\binom Jl^2 u^l.
\]
Its coefficient is bounded in absolute value by a fixed constant times $\sum_{l\le j} n^{j-l}\mathbb E_{p_I}(1+J)^{2l}=O_j(m^j)$ by Section 2 of twocopy.md. This proves the desired $O_j(1)$ bound per degree.

Summing finitely many orthogonal degrees preserves the bound. Conditional expectation onto the mask contracts the squared norm. The resulting signed density has mean one in each sector, so taking its positive part and normalizing cannot increase its squared norm. On atypical totals use the reference law, at $o(1)$ cost. Finally projecting the resulting joint density to $(U,S)$ again contracts the squared norm, proving (4) of sampler.md. This gives the claimed TV obstruction. In particular improving only the high-degree trace estimate of #10746 cannot solve the remaining regime by this truncation.

