# A launch for a single shot

**Status. Proved.** There is a different way of sampling the *same* compression rule. It controls the errors simultaneously at all spatial positions on a list of observation planes specified in advance. With this preparation a finite list of macroscopic intensity and spectral measurements has **polylogarithmic integrated error**, even allowing all phases to be chosen after the pole list is fixed. Thus the square-root fluctuations of the independent protocol are avoidable. The kinetic equation determines which quantities to balance, before generating any waveform.

The large constants in the proof are unsuitable for estimating a practical shot count. The result is a sampling and resolution theorem. The independent-ensemble tests elsewhere in this submission use the original law. The stationary field and fluctuation results for that law need not hold for a balanced sample.

## 1. Construction and theorem

Take a finite list of profiles as in [proof.md](proof.md), with common marginal \(m\). Assign each a list of times in a bounded Euler interval. Let \(P\ge1\) be the number of profile and time combinations, which may grow with \(N\). Include the launches of interest. Set
\[
             \Lambda=\log(2+N),\qquad R_*=P\Lambda^7,\qquad R_*=o(N).
\]
Fix any compact spectral probes inside the open half-plane and a bounded Euler position range. There exists a deterministic choice of \(N\) common labels consisting of a pole \(z\) and a number \(r\in(0,1)\) for each. Use \(r\) in the conditional position quantile of each profile at that \(z\), then use (1),(2) of the main proof. Allow arbitrary complex factors \(\zeta_i\) with \(|\log|\zeta_i||\le C R_*\), selected separately per field. For every prescribed profile and time, every cell in range of physical length \(\ell\gg R_*\), and every such factor list, one has
\[
 \begin{split}
 \left\|\log|a_{AB}|+L G(F_B-F_A)\right\|_{L^1}&\le C'R_*,\\
 \left|\int_{LA}^{LB}|q_N|^2\,dx-4L\int\eta(F_B-F_A)\,dA\right|&\le C'R_* .
 \end{split}                                                        \tag{B1}
\]
The first line uses probe area or normalized angular measure on any of a fixed list of circles. One can also attach arbitrary end pieces of total length \(O(\ell)\) and total energy \(O(R_*)\) while keeping the continuum comparison on the core. Constants are uniform under these choices. Smooth or two-circle integrated spectral tests consequently have error \(O(R_*)\), as do hard counts on components isolated by fixed gaps. For the latter, bracket the indicator on the compact by smooth functions that agree on the support. No knowledge of the balanced list is needed to make the measurements. For instance a measured cell average of a fixed smooth spectral test has error
\(O(R_*/\ell+\ell/L)\) relative to the local value at the midpoint.

The guarantee at the listed times uses continuum information at those times in selecting *representative samples of one joint distribution*. It does not prescribe time-dependent norming parameters freely. Each draw is a single NLS solution. In fact there are estimates at unlisted times as well, as explained in §5.

Here are the coordinates used for balancing. On label space take the probability \(d\mu=m(z)dA(z)\,dr/M\). Let \(Y(z,r)\) be the compressed conditional quantile for the profile. For each combination \(a\) define \(X_a(z,r)\) uniquely by
\[
                   h(X_a,T_a,z)-v(z)T_a=Y(z,r).
\]
This uses the positive slope and bounded displacement of (3). The image of \(\mu\) in \((z,X_a)\) has density \(f(X,T_a,z)/M\) by that same equation. All these densities are uniformly bounded in a common compact by §2 of the main proof. Choose representatives away from the null sets where the definitions might be ambiguous.

## 2. Simultaneous rounding

For each \(a\) the requirement on labels is
\[
  \left|\#\{i:(\Re z_i,\Im z_i,X_{a,i})\in Q\}
          -N\mu\{(\Re z,\Im z,X_a)\in Q\}\right|
       \le D=C P\Lambda^6                                              \tag{B2}
\]
for every axis-parallel box \(Q\), with any endpoint conventions. We also require \(|z_i-z_j|\ge N^{-4}\) for \(i\ne j\). We give the construction to cover even measurable spectral dependence. It uses target integrals and choices of representatives in sets of positive measure. Computational complexity with an arbitrary measurable target is not asserted.

Enclose all projected labels strictly inside one rectangular box. In each of the three coordinates use dyadic subdivisions down to a common depth \(J=\lceil 3\log_2(2+N)\rceil\). Include as rows all products of three dyadic intervals at any of those levels, for every \(a\), with a fixed half-open convention. Each label has indicator vector \(v_0\) of squared norm \(d=P(J+1)^3\), writing \(\bar v=\int v_0\,d\mu\).

First select a pool of \(K_0=N^2\) separated labels. If \(S_k=\sum_{i\le k}(v_{0,i}-\bar v)\), at each step minimize \(S_k^t(v_0-\bar v)\) among patterns of positive measure outside the forbidden disks of radius \(N^{-4}\) around previous poles. There are finitely many patterns. Pick any allowed representative of the selected pattern. The excluded probability is at most \(C K_0 N^{-8}\) by bounded area density. Thus the minimum is at most the conditional average, bounded above by \(C\|S_k\|_1 K_0 N^{-8}\le C d K_0^2 N^{-8}\), by comparing each conditional row mean with its unconditioned value. Since \(\|v_0-\bar v\|^2\le4d\), expansion of the squared norm gives \(\|S_{K_0}\|^2\le C K_0 d\). With weights \(N/K_0\) on the pool this costs at most \(C\sqrt d\) discrepancy per row at target count \(N\). An alternative is to sample the pool and retain one passing those two tests. A separated pool with this discrepancy exists also by the union bound for close pairs and Markov applied to the independent sum's squared norm.

Now round the weights to 0 or 1 using the classical floating-variable argument of Beck and Fiala, see [Bansal, §3.1](https://websites.umich.edu/~ipco2019conf/bansal1.pdf#page=5). Keep the total exactly \(N\). With \(s\) fractional variables, keep fixed all row sums having more than \(2d\) fractional variables as well. There are strictly fewer than \(s/2\) such rows by incidence counting. If any fractional variables remain then \(s\ge2\) by the integral total, so there is a nonzero direction preserving the specified linear equations. Move along it until a variable hits an endpoint, fixing all previously integral variables. A row once released can accumulate error at most \(2d\), since only those remaining variables can change. This gives discrepancy \(O(d)\) on each dyadic row and preserves separation.

A box with endpoints on the finest grid partitions into \(O((J+1)^3)\) such products by binary interval decomposition. Enclosing and enclosed boxes for an arbitrary \(Q\) differ by a boundary layer of \(\mu\)-mass \(O(2^{-J})\) by bounded projected densities. Bracketing proves (B2).

## 3. A bound for every cut

We prove the remaining estimates from (B2) and separation alone. They therefore give a sufficient condition also for other balancing schemes. Fix a plane \(a\) and position \(X\). Use signs \(s_i=+1\) if \(X_{a,i}\le X\), and \(-1\) otherwise. These are **references** and do not have to maximize a determinant. Each of the two spectral lists at the cut has rectangle discrepancy at most \(D\) from its density \(L F_X^{\rm cut}\) or \(L(m-F_X^{\rm cut})\), respectively, where \(F_X^{\rm cut}=F(X,T_a,\cdot)\) denotes a cumulative, not a derivative.

Here and below work on a fixed large spectral rectangle inside the upper half-plane or any larger fixed such rectangle needed for the probes. For a smoothed logarithm \(G_\rho(z,w)\), equal to \(G\) outside \(|z-w|<\rho=N^{-12}\) and constant in its singular part inside \(\rho/2\), one has
\[
 \left|\sum_{s_i=+1}G_\rho(z,z_i)-L G F_X^{\rm cut}(z)\right|
           \le C D\Lambda ,                                           \tag{B3}
\]
uniformly, and likewise for the second list with its own density. Indeed, interpolate the singular part smoothly on the fixed scaled annulus, with bounds \(C/(\rho+|z-w|)^k\) for derivatives of orders \(k=1,2\). The corner value, side integrals of absolute first derivatives and rectangle integral of the absolute mixed derivative are \(O(\Lambda)\). Expand a function of the two coordinates from one corner by the fundamental theorem of calculus, using the two first-derivative integrals and the mixed-derivative integral. Integrating this expansion against the discrepancy and interchanging integrals bounds each term by \(D\) times the corresponding quantity above. Replacing the smoothed continuum potential by the original costs \(O(N\rho^2)\) by the integrable logarithmic difference. This proves (B3), including on the label list itself with a self term of size \(O(\Lambda)\). The same proof works with any larger fixed power in \(\rho\).

Define \(d_i\) by (L7) of [local-law.md](local-law.md) for the chosen signs, allowing negative margins. By (B3),
\[
 d_i=2\eta_i L s_i [h(X,T_a,z_i)-h(X_{a,i},T_a,z_i)]+O(R_*).
\]
Since the slope in \(X\) is bounded above and below by positive constants on this region, this gives
\[
 d_i\ge c L |X-X_{a,i}|-C R_*.
\]
In particular, for any spectral square \(Q'\) of side \(u\), any \(R\ge R_*\), and fixed \(b>1\),
\[
       \#\{i:d_i\le bR,\ z_i\in Q'\}
                       \le C_b(Ru^2+D).                                \tag{B4}
\]
Indeed the position interval has length at most \(C_b R/L\) and the projected density is bounded. This also gives at most \(C_b R\) labels overall.

Use the determinant-one matrix \(E\) in (L8) at the cut. As there and in §6 of the local proof, retain unchanged residues for labels with \(d_i>bR\) to define \(E_{\rm tail}\). For labels in this tail the forcing and operator in (L3) are exponentially small in \(bR\) up to polynomial factors in \(N\), by separation. This bounds every fixed Laurent coefficient of \(E_{\rm tail}-I\) by an exponentially small quantity for large \(N\). The quotient \(E E_{\rm tail}^{-1}\) multiplied by the Blaschke product of the remaining \(k\) labels factors into \(2k\) elementary contractions. In particular the first Laurent coefficient of \(E-I\) has norm \(O(R_*)\) by taking \(R=R_*\). By (11) of the main proof this gives the cumulative intensity within \(O(R_*)\) of \(4\sum_{s_i=+1}\eta_i\). Using (B2) with the height weight, by layer cake, now gives (B1) for intensity.



## 4. Projection and ordinary cut scattering

We supply the deterministic version of the small-value step since it is essential to the conclusion for every choice of phases. In §2 of [taper.md](taper.md) use the reference signs just chosen. We show that for any end transfer \(T\) of energy \(O(R_*)\), either \(P_0=(TE)_{11}\) or \(P_0=(E^{-1}T)_{11}\) has
\[
                 \|\log|P_0|\|_{L^4}\le C R_* .                       \tag{B5}
\]
Use geometric levels \(R=\lambda^j R_0\) for \(j\ge0\), \(R_0=C_*R_*\), with the same choice of large fixed \(\lambda\) as in that proof for exponent 4. Use \(b=100\), then choose the fixed large rectangle with margins as in its initialization, possible by the count \(C_bR\) in (B4). In this section \(C_*\) can be made as large as needed after fixing the rectangle and the disk radius \(r_0\) below.

At any level remove the disks about all poles of radii \(N^{-12}\exp(-R/R_0)\), calling their union \(X_R\). Its area and intersection lengths with probe circles are at most \(C N^{-11}\exp(-R/R_0)\). For the active labels \(d_i\le bR\), summing (B4) over dyadic distances (or using layer cake) gives off these disks
\[
 \sum_{\mathrm{active},\ |z_i-z|<20r_0}G(z,z_i)
  \le C_b\left[R r_0^2(1+|\log r_0|)
                      +D(1+\Lambda+R/R_0)\right]\le R/\lambda .        \tag{B6}
\]
Choose \(r_0\) small enough, then \(C_*\) large. In the second term we used \(D\Lambda\le C R_*\). With the same excluded disks, summing on a fixed large rectangle for active labels at the **fixed threshold** \(bR_*\) gives an upper bound \(C(R_*+D R/R_0)\) on their entire Green sum.

For clarity, at level \(R\) the tail matrix differs from identity by at most \(e^{-bR/4}\) off \(X_R\). Indeed the denominator loss in evaluating (L8) is at most \(N^{12}\exp(R/R_0)\), the other factors outside the exponential are polynomial by separation, and the tail forcing contains \(e^{-bR/2}\). For the fixed threshold \(bR_*\), the evaluation bound on the smaller excluded disks \(X_R\) means that the log norm of this fixed tail is at most \(C+R/R_0\), by the same estimate without requiring closeness to identity. The quotient bound and the fixed-threshold Green sum just proved thus give
\[
    \log\|E\|\le C(R_*+(1+D)R/R_0)\quad\text{off }X_R .
\]
Taking \(C_*\) large makes this less than \(R\). With \(W_R=E E_{\rm tail}^{-1}\) at level \(R\), both \(W_R^{\pm1}\) differ from \(E^{\pm1}\) by at most \(e^{-4R}\) there. Here we used determinant one to control inverses and contraction of \(T\) for the same bound on projected entries. These give the two estimates of (A3) of the taper proof.

In addition, on the enlarged rectangle and the circles,
\[
       \|\log\|E\|\|_{L^4}\le C R_*,\qquad
       \|\log\|W_R\|\|_{L^4}\le C R_*
\]
uniformly in the level. Indeed work off \(X_{R_0}\), where the fixed-threshold tail is close to identity and all larger tails are too. On \(X_{R_0}\) both log norms are bounded by \(\sum_{i=1}^N G(z,z_i)\), by inner factorization with all poles for \(E\) and the active poles for \(W_R\). This sum has \(L^8\) norm at most \(CN\) on area and circles by the uniform one-log bound. Hölder and \(|X_{R_0}|\le C N^{-11}\) suffice. Thus the submean upper bound for the local analytic function in the taper proof is now \(C r_0^{-2}R_*\), still at most \(R/\lambda\) for large \(C_*\). This also proves the positive part of (B5).

The local disk inequalities (A4) and the initialization in that proof now hold verbatim, using the \(C_bR\) count and the energy bound \(O(R_*)\). In its covering argument the error in the level recursion is now \(C N^{-11}e^{-\lambda^j}\). This is small enough for initialization and for all fixed tiles, and its sum weighted by \(R^4\) is \(O(R_0^4)\). This proves (B5). It uses no maximizing sign condition, only the finite quotient identities and the three estimates just checked.

At the two cuts of a cell, subtract (B3) outside disks of radius \(N^{-12}\) around the poles. For the signed first-channel increment \(G_{\rm inc}\) this gives
\[
   G_{\rm inc}=L G(F_B-F_A)+O(R_*),\qquad
   \eta\ell-G_{\rm inc}\ge c\ell-O(R_*),
\]
by positivity of \(h_X\) for every compact probe. The \(L^1\) cost of the disks in the first equality is negligible by the \(O(N)\) bound in \(L^2\). Also \(G_{\rm inc}\) has \(L^2\) norm \(O(\ell)\), since (B2) gives \(O(\ell+D)\) labels between the two spatial cuts and the signs only increase. Now apply §3 of the taper proof, with (B5) and the fourth-power log norm bound above. Outside a set of area and angular measures \(O((R_*/\ell)^4+N^{-11})\) the second rank-one term is exponentially smaller than the first. The first has log modulus \(-G_{\rm inc}\) plus the two projected logs. On the omitted set use the same \(O(\ell)\) bound in \(L^2\) on the measured log by an auxiliary disk, the entire-function upper bound and disk factorization. Cauchy–Schwarz bounds the omitted integrals by \(O(R_*)\). This finishes (B1).

## 5. Between designed times

The characteristic \(X(T,z,r)\) for every label is uniformly Lipschitz in bounded Euler time since \(h_X>0\) and \(h_T,v\) are bounded there. The target law has the same property under this coupling. If an unlisted time is within \(\delta\) of a listed one for a profile, bracket any position interval in (B2) by expansion and contraction by \(C\delta\). The continuum mass cost after scaling is \(O(N\delta)\). Hence the entire proof applies there with \(D+C N\delta\) replacing \(D\), and \(C(R_*+N\delta\Lambda)\) in place of \(R_*\). In particular a mesh of order \(\sqrt N/\Lambda^3\) times over a bounded interval gives a uniform \(O(\sqrt N\Lambda^4)\) integrated bound for all cuts and times. With a fixed list and a single time of interest the stronger \(O(\Lambda^7)\) bound applies. These are sufficient bounds. No optimal exponent of the logarithm is claimed.


## 6. A practical rank adjustment

**Heuristic design and numerical test.** The simultaneous rounding proof is for general targets and all cuts on specified planes. This experiment uses a cheaper procedure for the main pair. We give no proof of the box guarantee for this heuristic. The design gets only the targets, nominal readout planes and cuts. It has no access to any wave measurement.

Start with a scrambled 3D Sobol net of size \(N\). Use the first coordinate to pick a patch in proportion to its mass and the conditional residual as a radial quantile. Use the next as angular quantile and the last as rank \(r_i\). Take independent annular norming multipliers. The two arms use the identical pole list, ranks and multipliers. At these poles precompute the continuum threshold \(b_{ij}=F(X_j,T_j,z_i)/m(z_i)\) for both arms at \(T=0,1/2\) on the nine edges of quarter cells in \([-1,1]\). Use exact spatial CDF formulas at zero and interpolated thresholds at the other plane. For each patch \(c\) use
\[
           v_i=(1,\Re(z_i-c)/.2,\Im(z_i-c)/.2)^t,
   \qquad A_{\cdot j}=\sum_{i\ {\rm in\ patch}}v_i(1_{r_i<b_{ij}}-b_{ij}).
\]
Seek to reduce the squared Frobenius norm of \(A\) by moving ranks, only inside their original bins of width \(1/\lceil\sqrt N\rceil\). In each of six sweeps visit the patch labels in random order. With the other terms held fixed, it is enough to sort the thresholds inside the bin and test each intervening interval. Take a uniform point in the best strictly improving interval if there is one. Ignore candidate intervals of width below \(10^{-13}\) and improvements below \(10^{-9}\). Then use the unchanged preparation rule. The middle plane \(T=1/4\) is held out throughout the adjustment. [balanced.py](code/balanced.py) implements this protocol. An [example](results/balanced_example_512.npz) includes both ranks and the two corresponding sets of six fields at 512 poles.

**Measurements.** These are RMS deviations of single-trial downstream contrasts from the continuum, ordered \(\mathcal C,\mathcal S\). The first column uses all 256 independent pairs from the main experiment. Each other entry uses the specified number of independent scrambles, paired before and after adjustment. “Moved” gives the percentage of ranks changed.

| \(N\) | Independent | Sobol | Adjusted | Scrambles | Moved |
|---:|---:|---:|---:|---:|---:|
|128|.15292, .02625|.09551, .01650|.05786, .00890|64|42.15%|
|512|.06547, .01111|.03234, .00571|.01554, .00226|64|25.78%|
|2048|.03219, .00543|.01418, .00207|.00429, .00060|32|13.20%|
|4096|.02345, .00349|.00970, .00124|.00172, .00031|16|10.07%|

At 4096 the adjusted downstream measurements are \(.442764\pm.000417,\ .083146\pm.000058\) (one standard error), compared to \(.443345,.083358\). The small population offset of about −.00021 exceeds three standard errors. At the held-out middle plane we obtain \(-.53224\pm.00179,-.11299\pm.00025\) compared to \(-.53518,-.11316\). RMS single-trial errors of the three populations in these eight quarter cells at launch, final and middle are .000530, .000586 and .002205. With no adjustment on the same net they are .000883, .002718 and .002395. Thus the additional accuracy is especially pronounced at the designed final cuts. This is not evidence that all planes have the smaller error.

**Checks.** [balanced_summary.json](results/balanced_summary.json) compares the continuum calculation at 8 by 24 and 14 by 48 polar quadrature. The largest changes in the quarter-cell bands and intensities over all planes are below \(6.5\,10^{-7}\) and \(1.5\,10^{-6}\). As a check on the fields and direct measurement, the first two scrambles at each size were redone at 28 instead of 16 samples per \(1/M\), 96 instead of 32 angles, and cutoff 46 instead of 39, using both layouts and three planes. Largest absolute population changes per individual cell are below .00387, .000915, .000162 and .000047 respectively, and intensity changes below .000355, .000025, .000010 and .000006. These are empirical resolution checks. The rank threshold interpolation is a design tool. The direct field results test the actual chosen ranks.

