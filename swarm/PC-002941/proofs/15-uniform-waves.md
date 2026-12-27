# 15. Wave results for the law with absolutely continuous diffraction

**Proved.** Use (14.1)–(14.12) with all the indicated parameters fixed before the propagation experiment. We verify the changes required in the earlier proofs. In particular the counterexamples do not depend on allowing a Bragg component in the density fluctuations.

## 15.1 One dimension

Take $a>0$ small, $0\le b\le a$ (back to the width notation), and $K>0$ sufficiently small. Write
$$
          C_j=(Y_{j,+}+Y_{j,-})/2,\qquad
          S_j=(Y_{j,+}-Y_{j,-})/2 .
$$
Use (2.1) and (2.3) with the center and separation replaced by $C_j,S_j$ as described below. Then the following hold.

* At **each** fixed nonzero strength or admissible nonzero slab contrast there is no interval of zero Lyapunov exponent anywhere on the positive axis. In fact $\gamma>0$ Lebesgue-a.e. there.
* For some $p_*>0$ with $2p_*<K$, (4.1) holds for $0<p\le p_*$ with the other restrictions there and the spectral density for this law. It is strictly positive in the coefficient. Thus the weak-contrast term is quartic at each fixed $0<k<p_*$ for both models, and (4.2) holds with positive coefficient for every fixed nonzero slab contrast. In (4.2) use $D_j=(1-b+b^2)/3-2S_j+4S_j^2+4C_j^2$.
* The localization conclusions (C1)–(C3) hold with $q_0<2p_*$ and sufficiently small $\epsilon_0$, including a whole low interval at fixed slab contrast.

### Cell convention

Use physical cuts $d_j=j+(X_{j-1}+X_j)/2$, independent of the half-separations. Each lies in a host gap with uniform space to both sides, by the nearest-neighbor shift bound, (14.3) and the smallness choices. The cell lengths $d_{j+1}-d_j$ are bounded above and below, and $d_j-j$ is bounded. For algebra use a host extension from the cut to the nominal boundary $j$. With $P$ and $U$ the host and inclusion transfers of Section 4B, this gives the cell matrix
$$
 M_j=P(1/2-C_j-S_j-b/2)\ U\ P(2S_j-b)\ U\
                                  P(1/2+C_j-S_j-b/2).
 \tag{15.1}
$$
In fact the physical matrix between the cuts is $P(d_{j+1}-j-1)M_j P(j-d_j)$, since the host factors compose by adding their lengths. This identity allows negative arguments of host transfers in (15.1). There is no overlap of physical inclusions. Endpoint changes are uniformly bounded on compact energy sets, also in the $(u,u'/p)$ coordinates at the real energies of Section 4 since $E/p^2$ is bounded there.

Use the analytic Taylor coefficients in $W$ of (15.1) at fixed $p$, in scaled coordinates. They obey (2.2)–(2.3) with the following interpretation. The explicit expression for $x_j$ applies everywhere. For $B_j$ use $(pY_j^{(2)})_{12}$, writing $Y^{(2)}$ for the matrix coefficient of order two in (2.2) to avoid confusion with the positions in (14.3). The piecewise formula for the integral in (2.3) is analytically continued in $C_j,S_j$ by using the same successive pieces with oriented lengths. The two outer host integrals may therefore be signed. These statements follow by analyticity of the individual transfers in their lengths and the identities on the open set with positive host lengths. For the uniform error in (2.2) one can also work in physical coordinates before scaling. The entries and length derivatives are entire in $W$ on a common compact parameter neighborhood, and changing the derivative scale costs at most $C/p$. At first order $X_j$ is bounded because the zero mass eliminates the pole. At order two the scaled limit is
$$
          B_j(0)=iD_j/2,\qquad p\operatorname{Im}(Y_j^{(2)})_{11}
                          \longrightarrow D_j/2 .
 \tag{15.2}
$$
For the second identity with positive lengths put $p=0$ in the sine integral in Section 2.3 by a limit. The ordered integral of $(x-y)$ against two copies of the zero-mass measure is $-\int F_j^2$ by integrating in the intermediate variable. This proves (15.2) by the same continuation, including first derivatives. Removal of the scale pole in $pY_j^{(2)}$ also follows by direct diagonal scaling of analytic physical matrices.

### The small-scattering argument

Set $\chi_*=\chi(\cdot/K)$. The first moment now has a part above the cutoff:
$$
 C=(1-\mathcal P_K)\{X+[h(u)]_b\}
       -\sum_{m\ge2} [\chi_*(t)(-it)^{m-1}](D)
                                 ( [Y^m]_b/m!),
 \tag{15.3}
$$
where the brackets on offsets refer to the two-sign average of Section 14. Accordingly in (2.5) use $\chi_*$, the actual moments, and add to $u_j^*$ the multiplier
$$
             -2 e^{-ip} f r\,
                   \frac{1-\chi_*(t)}{e^{it}-e^{iq}}
$$
on $X+[h(u)]_b$. This follows by expansion of (2.3) and (15.3), and gives the same exact (2.4). For $2p$ in a compact subinterval of $[0,K)$ all the required smooth multiplier bounds hold by the divided-difference argument of Section 2.2 with $K$ fixed. The displacement range is bounded, so the factorials absorb the powers and moment-derivative bounds. All inputs are rapidly local, with a finite extra neighborhood from the auxiliary random shifts.

The transformed coefficient (2.7) therefore has limits $g_j\to D_j/2$ and $B_j\to iD_j/2$ with first derivatives in the half-separations. These convergences hold with summable uniform derivative majorants by Section 14, the smooth multiplier bounds and the analytic expansions. The contribution to $g_j$ of the commutator is $O(p)$ for fixed $K$. By (14.12)–(14.13),
$$
 \sum_l |\partial_{A_l} C_j|
 +\sum_l |\partial_{A_l} S_j-\mathbf1_{l=j}|
        \le C (K+\|h\|_{C^1}).
$$
The inequalities hold with coordinatewise majorants of these masses. Also $|C_j|$ is bounded and $S_j\le 2a(1+\|h'\|_\infty)$. Differentiating $D_j/2$ now gives $-\mathbf1_{j=l}$ up to a kernel of mass $O(a+K+\|h\|_{C^1})$. Choose $a,K$ small enough, then $p_*$ sufficiently small, to obtain both strict bounds (2.9), again with the stated type of majorants. The independent uniform labels $A_l$ are still available for the projection in (2.12), proving that lower bound for $0\le p\le p_*$.

Here are further details on using the spectral and product arguments with these changes.

1. In Sections 3.1–3.3 use the physical cuts for the complex rays, spectra and characteristic determinants. Flux and trace estimates have uniform cell constants by the host gaps and bounded cell lengths. The integral $\langle\cdot\rangle$ uses the interval $[d_0,d_1]$ and the normalization is still per unit length by bounded displacement. Periodically repeating the **inputs** and recomputing all shifts with the fixed function $h$ gives a periodic medium with $d_n-d_0=n$. Compactness and finite-coordinate approximation apply to the larger product of independent labels. Formula (3.9) follows at $d_0$ using a fixed short host interval relative to $d_0$ in Section 3.4.
2. For (4.3)–(4.7) differentiate only the $A_j$. The physical cuts do not change. The transfers from physical cuts to nominal boundaries telescope exactly on the period. The energy crossing form is evaluated on the physical solution. When one label changes, total remote position variation is rapidly small by (14.5) and the contraction majorants. The local trace bounds are uniform at the cuts by the same host interval argument. Thus (4.6)–(4.8) hold. For the damped direction, use the contraction estimate first at physical cuts. Transport by the real host matrix at $E$ to the nominal boundaries for the change of variables in (4.9). At energy $E+i\eta$ the physical cell in these coordinates differs from (15.1) at $E$ by $O(\eta/p)$ as in Section 4.3. The extra coordinate changes at the remote cut use only finitely many nearby inputs. This proves (4.1)–(4.2).
3. In Section 4C use blocks of cells between physical cuts, with determinants $D_{l,N}$ defined there. The endpoint changes from (15.1) are independent of $A$ and contribute no extra derivative in (C5). The raw derivative cost for omitted labels is again $O(|W|/p)$ times a summable kernel of finite first moment, by analyticity of (15.1), its label independence at $W=0$ for the nominal cuts, and (14.13). The estimate (C4) holds by (14.5) and weighted contraction with $K$ fixed. For (C8), when changing even an auxiliary label use the kernel bound plus a bounded finite-range contribution to the physical cell matrices from the moving cuts. The one-cell replacements used to compare complex log determinants require only the flux bounds for each matrix separately. For (C13) the physical $12$ entry is bounded below uniformly for small $p_*$ since at zero energy and zero strength it equals the positive physical cell length. The trace estimates and generalized eigenfunction step are unchanged with the cuts $d_j$ and the cell norm on $[d_j,d_{j+1}]$. Bounds on fixed unit cells follow by covering them with a bounded number of neighboring physical cells. The constant medium needed to populate the spectrum is exhibited next.

### All positive energies

The support includes $X_j=0$ for all $j$. Take constant positive heights with constant phase $\pi/2$ and zero jitter, so the winner is the site itself. For constant $A_j=A$, oddness of $h$ gives $c=0$ and actual half-separation $s=A+h(A)$, which ranges over an open interval. Use $a$ small enough that these separations still satisfy the small geometrical bounds of Section 4B (in particular $s<1/4$, $2s>b$). Choose irrational $s$ as in (B2). At this background put $d_*=1+h'(A)>0$. Increasing $A_0$ at unit speed gives actual separation increments $d_*\mathbf1_{j=0}$ in the half-separations and center increments $d_* c'_j$. Differentiating (14.4), or (15.3), gives
$$
           \sum_j c'_j e^{-ijt} =
                 i\,\frac{\chi_*(t)d_* \sin(ts)}
                      {1-\chi_*(t)+\chi_*(t)d_* \cos(ts)} .
 \tag{15.4}
$$
Indeed the full transformed average exponential has center derivative $-it d_*\cos(ts)$ and half-separation derivative $-t d_*\sin(ts)$. The additional unprojected $c$ on the left of (14.4) supplies $1-\chi_*$ in the denominator. The changes are summable by (14.13). Cancel the common factor $d_*$ in (B5) and use (15.4) for $i f_s(t)$. On $|t|<K$ it is $i\tan(st)$, in the transition it is analytic and flat at $3K$, and it vanishes for $3K<|t|\le\pi$. Thus all three arguments in B3 apply. This proves the all-energy assertion.

## 15.2 Two and three dimensions

Fix the nonzero contrast as in Section 8, and use the shifts, offsets, projection and deformation of Section 14. For each sufficiently small fixed $K>0$ and all sufficiently small $a>0$ (possibly depending on $K$) the no-atom conclusion of Section 8 holds with $k_0=K/4$ for scalar and Maxwell waves. Equations (10.2) and (11.2) hold with their respective positive coefficients computed for **this** law. In particular these are stationary ergodic media with continuous inputs in every cube, no nonzero sample periods, no Bragg peaks, and all longitudinal near-field corrections retained in the Maxwell result. We prove each extension here.

Write $\eta=K+\|h\|_{C^1}$ in this subsection. Constants in the following geometric estimates are independent of small $a,K$. Label tails need only be summable at each fixed $K$, with the uniform mass estimates in (14.13). The ingredients which change in the proofs are as follows.

* Clusters have bounded displacement from their reference cubes. Any cube meets balls from at most a fixed number of neighboring clusters. Estimates for integrals on balls use a fixed enlargement of a cube where needed. Thus the bounds on occupied volumes, per-cluster expected squared norms and kernel tails of Section 9 still hold, using the separation of **clusters**, even when two different clusters happen to meet one reference cube. For example the norm of the restriction to any one named ball squared in expectation is bounded by a fixed multiple of $\|I F\|^2$, by summing the occupied integrals in the enlarged cube. In (9.11) use the separation $\gtrsim\sqrt a$ for the other families of that cluster and a fixed lower bound to all other clusters. Within a pair the center difference is $2A_{v,j}(v+O(\eta))$. In Section 11.3 the same grouping of sources works in the mixed norms by summing over a bounded enlargement or using the summable kernel bounds. In particular the compression remainder there is still $O(f a^{-d}+f)$. The radii are $a^{1+1/(2d)}$ as in (8.1).
* Differentiating a single $A_{v,j}$ moves its own two balls with velocities $\pm v+O(\eta)$ and all other balls with total absolute speed $O(\eta)$ by (14.13) and the bounded size of each cluster. For simultaneous increases of all labels of a single family, the latter bound holds per cluster for the changes beyond the two prescribed velocities. In differentiating a single label the tails still obey a deterministic rapidly decreasing majorant. The gap holds if all labels of a given family are changed simultaneously by a small amount with the same function $h$ and with (14.4) recomputed. This uses the strict contraction in an enlarged parameter range. The exact uniform marginal is needed only at the original law.
* One may compare a band-limited field on the displaced cluster to the same field at its reference midpoint. For frequency support in $|q|\le\rho\le1/2$, the root mean squared supremum of the gradient on a fixed enlargement of a cube is at most $C\rho\|U\|$. Indeed apply the fixed smooth cutoff estimate of Section 9.1 to the gradient and use its cell norm bound by the physical Fourier support. Thus moving the evaluation point any bounded distance costs $O(\rho)\|U\|$ in this norm. The exact midpoint sampling identity (9.1) is unchanged.

### The local test

For the packet proof in Section 8 the auxiliary labels simply join the independent inputs. Apply its variation argument to each half-separation. Scalar and Maxwell collars and estimates still meet the stated hypotheses by the first two observations above. We give the changes in the contradictions of Section 9 to make the smallness requirements precise.

For the scalar cutoff in (9.2) use a function equal to one up to $0.30 K$ and zero above $0.40 K$, with $k\le K/4$. Fix $K$ first. The constants in the singularity remainders and decay at infinity of (9.3) may depend on this $K$. Then the derivation through (9.5) works as written with the displaced clusters. In the cancellation, the cell integral of the stationary product can equivalently be written as the expected sum of ball integrals for the cluster of index zero. To see this partition each ball by the observation cells, then translate each part by its cluster index and sum. All sums here involve boundedly many neighbors. This holds also for the shape derivative after taking the derivative of the entire cluster integral.

In the partner contribution one may replace the low field by its value at the reference midpoint, to error $O(K)+o_{a\to0}(1)$ in root mean squared supremum, by the gradient bound above and (9.4). The leading kernel averaged over a pair is still the Newton gradient at its center difference. Its product with the relative velocity differs from the unwarped one by $O(\eta a^{1-d})$. The extra partner terms due to velocities of other families have the same upper bound per cluster. Their field factors are bounded uniformly as $a\to0$ by (9.4) or the original global $H^2$ estimate. Thus (9.6) holds with an added error bounded by
$$
       C(K+\eta) k^2 f^2 a^{1-d}+o_{a\to0;K}(k^2 f^2 a^{1-d}).
$$
Here $C$ is independent of small $K$ because the leading gradient comparison uses only the fixed smooth cutoff on the low-field gradient and the uniform $H^2$ bound. The sampling lower bound is uniform after taking $a$ small at fixed $K$, since $\|F\|$ is bounded below and $\|F-U\|\to0$. By (14.12) take $K$ small enough, then $a$ sufficiently small at that $K$. The nonzero partner term again contradicts (8.11).

For (9.7)–(9.14), use the same scaled low cutoff for $U_0$ and the same order of choices. Equation (9.9) now has constants allowed to depend on fixed $K$. The replacement by $c_\lambda u_j$ in (9.12) costs $[O(K)+o_{a\to0;K}(1)]\sqrt f$ by the low-field comparison. In (9.13) the kernel at the center difference and the relative velocity introduce a relative scale error $O(\eta)$, i.e. an absolute error of order $\eta f^2 a^{-d-1}$ in mean, also when the leading form is zero. The motion of all other balls costs the same order in the partner terms by the total velocity bound and (9.8), with constants independent of $K$. Thus the right side of (9.14) is at most $C(K+\eta)+o_{a\to0;K}(1)$. If there were arbitrarily small fixed $K$ for which arbitrarily small $a$ failed, take a diagonal sequence with these errors and all the fixed-$K$ remainders tending to zero. The sampling, rank and planar compactness contradictions of Section 9.3 apply directly along it. The kernel in (9.1) can be fixed on this sequence. This proves the asserted order of quantifiers for the no-atom statement.

### The two tested loss coefficients

For (10.1)–(10.12) the proof needs only the gap, regular cell-volume and locality bounds, and different periodic averages for (10.9). All the former hypotheses hold by Section 14. Here is a proof of the last one that does not rely on analyticity of $h$. Choose the constant background $X=0$ as in Section 15.1 with constant half-separations in each family. On this support the projection and deformation are periodic with period one. Vary the half-separation in one family. The derivative of the static scalar energy on the torus is
$$
            2\sum_B \int_B d_B\cdot\nabla(G*I).
$$
This follows by translating the balls as in (8.11) or by the center formula in Section 10.3. Self interactions cancel. For the selected pair the leading term is
$$
       -\frac{4 f^2 |v|}{s_d}(2A_v |v|)^{1-d},
$$
using the singular part of the periodic Green function. The error is $O(\eta f^2 a^{1-d})+O(f^2 a^{(1-d)/2})$ by the velocity, direction and separation estimates above, including the partner terms of other pairs. It cannot cancel the leading term for the stipulated choices. Hence (10.9) is strictly positive and the scalar bin result follows.

For Sections 11–13 order the additional independent inputs at each site together with the half-separations in Section 12.1. Resampling **any** one of them satisfies (12.2) with a summable majorant for each fixed $K$. Indeed the dependence of $X$ on the extra inputs has finite range and the tail of center changes from (14.4) is rapid. The displacement bound for the symmetric differences in a reference cell uses only a bounded enlargement. All fluctuation formulas now sum over the enlarged set of input types. To prove positivity one still needs only the selected half-separation label. Equation (12.13) has error $O(\eta f^2 a^{-d-1})+o_{a\to0;K}(f^2 a^{-d-1})$ by the same partner estimates, now with constant transverse input. The leading matrix remains invertible. The separated-frequency argument in Section 13 is unaffected, proving (11.2)–(13.7).

**Numerical.** The [finite spectral-hole and derivative tests](../data/check_uniform.txt) include shifts large enough to move centers across nominal cell cuts. The analytical sign tests use smallness thresholds, with no claim of a specified cutoff size in this version.
