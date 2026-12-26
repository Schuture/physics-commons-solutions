**Summary — proved.** I obtain estimates for mutually separated intervals of the periodic spin-$1/2$ antiferromagnet, using the symmetric six-vertex transfer matrix. The route to the coefficient $1/3$ works with differences of two mutual informations. It uses spectral counting to get continuity in growing dimensions, reflection to change the circumference, and a local identification of the charge-neutral low-energy observables with two chiral currents. I also obtain a uniform first-difference asymptotic and, in Appendices G–M and P–R, an additive constant $s_*$ such that $S_N(n)=\frac13\log[(N/\pi)\sin(\pi n/N)]+s_*+o(1/\log(2+n))$ uniformly over even $N\ge2n$ as $n\to\infty$. The additional proofs use the entropy response to local perturbations and either two-site translations or the insertion of two columns in the transfer matrix. For the spectrum and observables I give three routes. The first uses Pei’s December 24, 2026 torus theorem. The second uses the March 2026 plane theorem of Duminil-Copin et al. These inputs are from unrefereed preprints. The third derives the current limits by a wave equation. Its version in Appendix U has a direct cylinder argument in place of the published planar random-cluster theorem. No numerical extrapolation or replica continuation is used.

# Separated intervals in the antiferromagnetic Heisenberg chain

## 1. Geometry and strategy

All logarithms are natural. We use $N$ for the even circumference ($L$ of the question) and $S_N(0)=0$. Our Hamiltonian is
\[
 H_N=\sum_{x\ {\rm mod}\ N}\sum_{a=1}^3 S_x^a S_{x+1}^a,\qquad S_x^a=\sigma_x^a/2 .
\]
We may conjugate it by $G=\prod_{x\ {\rm odd}}2S_x^z$. This preserves locality and the entropies of all subsets. Write $\omega_N$ for the ground state, using the conjugated basis in transfer-matrix arguments. Purity, translation invariance of interval entropies and a sharp total magnetization $\sum S_x^z=0$ hold as in the problem. We give precise transfer references below.

**Proved.** For a bipartite state write $I(A:C)=S(A)+S(C)-S(AC)$. Take four consecutive arcs $B,G_1,D,G_2$ around the ring, with $|B|=n$ and $|G_i|=r$. Throughout, sets of sites stand also for their full matrix algebras. Purity gives
\[
 F_N(n,r):=I_N(B:D)-I_N(G_1:G_2)=S_N(n)+S_N(n+2r)-2S_N(r).        \tag{1}
\]
Strong subadditivity on overlapping intervals makes $S_N$ concave on the integers. For instance discard the last site from the second argument of the mutual information of one site with the next $j$ sites. By (19) the information cannot increase, giving $2S_N(j)\ge S_N(j-1)+S_N(j+1)$. Its symmetry about $N/2$ makes it nondecreasing up to the midpoint. We will use both facts with (1). We use standard finite-dimensional entropy facts in the form of Longo–Xu [LX, (4), (5) and Theorem 2.2] and Frenkel [F, Theorem 6]. In particular, data processing for a channel follows also from the positive-part formula in Section 4.

**Strategy.** First take intervals of positive limiting fractions of a circle. For the upper bound one has to control optimized measurements even if their matrices change with $N$. A summable expansion of correlations into products will handle this problem. It is also essential to calculate which operators can act at low energies. After two phase averages we will bound the mutual information above and below by that of two chiral currents, up to a loss small compared to $\log(n/r)$ for large $n/r$. A uniform comparison of different circumferences then allows $N/n$ to diverge. The last step is a telescoping argument. We give the details of the comparison because a result only for fixed fractions would not by itself answer the question.

In the mathematical sections, **proved** applies to the statements and derivations under that heading up to the next status heading. References to input theorems specify their scope. Some are preprint theorems, identified as such in the sources section. Appendix C gives a separate proof of the logarithmic upper bound from published inputs alone. Appendix D recovers the sharp lower bound using the plane Gaussian free field theorem, independently of the torus theorem. [FUSION.md](FUSION.md), Appendix S, gives another proof of the logarithmic upper bound, valid also for the spin-one chain of (18) in [K] and the antiferromagnetic sign of (20). It requires no critical-model theorem as an input. [STIFFNESS.md](STIFFNESS.md) and [SPIN_WINDOWS.md](SPIN_WINDOWS.md), Appendices X and Y, give a logarithmic lower bound for the classical mutual information from measuring the spins along one axis for this entire antiferromagnetic family. [BOOST.md](BOOST.md), [LINE.md](LINE.md) and [TRIPLETS.md](TRIPLETS.md) use the spin stiffness and a local energy moment to reach the sharp lower coefficient at spin one. At spin $1/2$ the same approach gives (AB8), an independent sharp lower bound via the boost identity (Z7), without supplying a gap, a scaling-limit theorem or a spectral counting formula. The checks with small matrices are labelled **numerical** and play no role in the implications. A separate exact integer certificate in AA.5 is used for the spin-one lower result only.

**Guide to the alternative proof.** Two supplements give a second route to the leading result. [BETHE.md](BETHE.md) proves the sector energy and row pressure expansions (E1), including bounds on the logarithmic corrections. [CURRENTS.md](CURRENTS.md) derives the full low-energy spectrum and the operator identifications from the plane height limit. This gives the following way to check the argument without assuming any of the December preprint theorems.

1. Use Appendix A for (2),(3) and the strip norm bound. Use Appendix C.1 for the coarse pressure (C2). These suffice for (7)–(13) by the proofs in Sections 2.2–2.3. Use (14), the reflection estimate (18) through the middle inequality, and the first comparison (C4) of Appendix C.2.
2. Use (E1) and F.1–F.4 of the supplements to get compactness and the heat-trace constraint (F5). F.5 invokes D.1–D.2 below for neutral plane probes, with the additional uniformity supplied by (F4). F.6–F.11 then prove (4) with $f$ in place of $f_0$, (5),(6), (30) and the identifications of (55). The actual value of the bulk constant is immaterial.
3. The stated spectral and operator conclusions replace the remaining inputs in Section 2.1, Section 5 and Section 10.2. In particular the gap in Section 3.3 is now available. Continue with Sections 3–4 and 6–10. The same reflection and information bounds apply. Separately, the simpler proof in Appendices C–D gives a logarithmic upper bound and the sharp lower bound without any spectral identification.

**Route using published inputs.** [WAVES.md](WAVES.md), Appendix N, replaces the use of the plane height theorem in step 2. Use F.1–F.4, omitting the last paragraph of F.2, then N.1–N.9 using the parts of F.5–F.11 specified there. The lattice spectral bound (N1), the plane symmetry (N6) and the near-monotonicity (N8) give concentration at the wave speed. N.4–N.6 pass this to a linear wave identity on the circle. N.7–N.9 determine the commutators, charge normalization and multiplicities. Continue as in step 3. This increases the length of the spectral argument but needs no preprint theorem as a premise. I use ideas from the preprints cited throughout the argument, particularly for the Bethe analysis, row comparison and cuts in the random-cluster model.

**Route with no external critical-model theorem.** [SEAM.md](SEAM.md), Appendix U, gives a variant of this third proof. For this reading start with Appendix A and (7)–(10), then (S5) for spin $1/2$ and (E1) as in U.1. U.2–U.5 prove $\liminf N d_N\ge\pi/4$ by evaluating an eigenvalue on a cylinder with a phase at a seam and exploring open components twice. U.6 uses the strict margin over $\pi/6$ for both (C2) and comparison of states on arbitrary larger rings. These steps replace C.1 and F.1. Use (11)–(14), (18) through its middle inequality, (C4)–(C5) and F.3–F.4. U.7–U.8 give the precise modifications to N.1–N.9, including how to omit F.2, by using one subsequence of square tori for the wave equation. No convergence of a field in the plane needs to be assumed. Continue as in step 3.

**Checking the information inputs directly.** In §4.1 we include a matrix proof of the finite relative entropy formula (19). [DUALITY.md](DUALITY.md), Appendix O, verifies cyclicity and the commutant identity for the two currents using only the oscillator representation. It also verifies both directions of the comparison with finite fermion probes used in §7.2. Appendix B checks their exhaustion value. Thus one can check the calculation without importing any general results on the algebras of a conformal field theory. With this choice and Appendix N the remaining external model theorem is [DST], which can in turn be avoided by Appendix U.

**Guide to the additive error.** The Task itself is concluded in §9. Section 10 proves the uniform difference from the infinite-chain entropy, (68). For the absolute additive constant the following arguments are additional parts of these notes. The bounds (L1), (P2), (Q2) and (R1) imply milestone 2(a). One may use the spectral and operator conclusions of any of the three routes above.

1. Appendix G below uses analytic interpolation of a finite transfer circuit to prove a curvature inequality and a version for arbitrary pure states.
2. [STRESS.md](STRESS.md), Appendix H, uses [BETHE.md](BETHE.md) to estimate two diagonal matrix elements of the flux of the energy current. [FIELDS.md](FIELDS.md), Appendix I, upgrades this to an operator bound (I1) on entire low-energy windows by reflection, localization and spin-current commutators.
3. [RESPONSES.md](RESPONSES.md), Appendix J, bounds the log vectors giving entropy gradients and uses the circuit inequality to calculate the local response at one end of an interval. [DILATION.md](DILATION.md), Appendix K, combines this with the two local conservation identities and a first spatial harmonic. It proves a response estimate with errors summable over successive doublings of length.
4. [TRANSLATION.md](TRANSLATION.md), Appendix L, implements a rigid two-site translation on separated intervals to sufficient precision. It relates that response estimate to *finite differences* of the entropies. The summation and the proof of (L1) are in L.7.
5. [SUM_RULE.md](SUM_RULE.md), Appendix M, independently identifies the coefficient in (L17) by a lattice commutator calculation. In this way one can avoid the entropy calculation by chiral fermions in §§7.2–9 for the coefficient. Use §§3–6, the operator approximations in §7.1, §§10.2–10.4 and §§10.7–10.8 together with G–L through (L17) and Appendix M. Only the circuit inequality in G is needed for these steps. Its corollary on minimum curvature invoking (54) is separate. By (67) the infinite-chain result of L.7 already gives the bounded remainder on finite rings. For the uniform constant in (L1) use also the comparable-size argument of §§10.5–10.6 and (68), fixing its coefficient by (L17) if §9 is omitted.
6. [WIDTH.md](WIDTH.md), Appendix P, is a different way to turn the response into an entropy increment. This time the first difference is in the circumference at fixed block length. Use the same inputs through K and M.3. It avoids L and §§10.5–10.6, and gives explicit rates of convergence in (P2), including the absolute additive error on all rings. A principal step is the trace-norm estimate (P3) for changing the circumference by two with the block fixed. Summing at the midpoint uses two such estimates and purity. For this proof, too, the continuum entropy calculation can be omitted.
7. [SCALES.md](SCALES.md), Appendix Q, improves (P2) by retaining a power of the ratio of the block length to the circumference in the one-step error. It gives (Q2) with big-oh bounds on the rates. This step uses (P3) and (P10) and supplies a refinement of P.5–P.6.
8. [MODULAR.md](MODULAR.md), Appendix R, proves the little-oh rate in the summary. It identifies the limiting flux error (R2) as a product of oppositely moving currents. The entropy variation is orthogonal to this contribution, by (R5)–(R8) using the two current spaces of O.1–O.2. This additional improvement uses O.1–O.2 even if one takes the following shorter route to (Q2).

In the combination of F, N and G–M there is even a way to omit duality entirely for the Task and the bounded error in 2(a). For this reading use the first paragraph of §10.2 from the spectral conclusions of N.9, including the realization (55). Use only §6.1 and the point cutoff of §6.3, §7.1 for bounded approximations and §§10.7–10.8 for the power estimates. In I.2 the cyclicity needed there has a direct proof in that representation. By F.7, N.9 and F.11 the whole Hilbert space is generated on the vacuum by words of smooth spin rotations and spacetime translations. By F.4 the rotations can be fragmented into arbitrarily short pieces. If a vector is orthogonal to local words on the vacuum in one arc, move each of the small factors there by independent spatial translations and allow a neighborhood of small time variations within the arc. The matrix element vanishes on this open set, hence for all relative positions by the uniqueness principle of F.3. The terminal translation fixes the vacuum. Thus the vector is zero. In J.2 use (F21), with the whole Hilbert space as $\mathcal E_0$, for the scalar point assertion. For selfadjoint contractions pass to effects by adding one and dividing by two. These observations replace the uses of §§10.3–10.4 in I–M and P–Q. To fix the coefficient in §10.6 *if also proving the uniform convergence of the additive error* by this route, after obtaining (L17) with Appendix M, one can compare $n/N\to1/4$, $r/N\to1/(4q)$ by (67) to $S(n)-S(r)=\frac13\log q+o(1)$ at fixed $q$. The comparison error is bounded independently of $q$. Divide by $\log q$ and let $q\to\infty$ to get $C_*=1/3$.

**Further consequences for Schmidt weights.** [VARIANCE.md](VARIANCE.md), Appendix V, proves that the variance of $-\log\rho_{N,n}$ in the block state is $(1/3+o(1))\log n$ uniformly for $N\ge2n$, with the analogues of (53) and (68). This uses (V2) to control the high-energy tails of entropy gradients and (V12) to find their limit for four intervals. [GAUSSIAN.md](GAUSSIAN.md), Appendix W, proves a central limit theorem for the negative log Schmidt weights sampled according to their own probabilities. It gives the second term in the asymptotic log rank for retaining any fixed weight. These results are separate from the proofs of the Task and 2(a).

## 2. Transfer matrices and counting levels

### 2.1. Inputs and normalizations — proved

The torus input is [P], the December 24 paper by Yan Ru Pei. The row estimates are based on [T], the December 25 paper by the same author. Both were public by the cutoff. Appendix A includes proofs for the row estimates, extended to phase twists in the norm bound.

* Use [T, (1.12), (1.13), (2.1)–(2.8), Theorem 3 and Lemma 3.1] at $\lambda=0$ on an even ring. Thus $a=1-u,\ b=u,\ c=1$, the local weights act as $a$ on equal bits, and as $\left(\begin{smallmatrix} b&1\\1&b\end{smallmatrix}\right)$ on the two unequal bits. $T_N(u)$ is the auxiliary trace of their ordered product. The matrices are commuting normal matrices, with $T_N(u)^*=T_N(1-\bar u)$. Their common Perron vector at $u=1/2$ in the zero-magnetization sector is the unique ground vector $\Omega_N$ of $G H_N G^{-1}$. For any joint eigenvector, use $\Lambda(u)$ for its eigenvalue and $\Lambda_0(u)$ for the ground eigenvalue. Put
\[
 r_N(u)=\Lambda(u)/\Lambda_0(u),\quad g_N(u)=-\log |r_N(u)|,\quad
 D=g_N(1/2),\quad v=\pi/2 .
\]
The denominator has no zero on $0\le\Re u\le1$, $|r_N|\le1$ there, $|r_N(0)|=1$ and the physical excitation energy is
\[
 \epsilon=\tfrac12\partial_x g_N(0),\qquad x=\Re u.                \tag{2}
\]
The two-row inversion estimate [T, (3.3)] is
\[
 \left|\frac{\Lambda(z)\overline{\Lambda(-\bar z)}}{(1-z^2)^N}-1\right|
 \le 3|\tan(\pi z/2)|^N,\quad |\Re z|<1/2.                       \tag{3}
\]
This includes the ground eigenvalue. These parts of [T] do not use the spin-correlation theorems of that paper.
* Put $\mathcal T_N=2^N T_N(1/2)$ (weights $1,1,2$), $\lambda_N=\|\mathcal T_N\|$ and $U_N=\mathcal T_N/\lambda_N$. We use [P, Theorem 7(a),(b), (1.16)–(1.18)] for even $N$ and even row counts $M$. Part (b), the height limit, is used in Section 5. Part (a) gives, with $f_0$ as in [P, (1.17)], and $M/N\to t\in(0,\infty)$,
\[
 e^{-f_0 N M}Z_{N,M}\to e^{\pi t/6}\mathcal Z(t),
 \qquad Z_{N,M}=\operatorname{Tr}\mathcal T_N^M,\qquad
 \mathcal Z(t)=\left(\sum_{k\in\mathbb Z}e^{-\pi t k^2}\right)^2
                \prod_{p\ge1}(1-e^{-2\pi t p})^{-2}.
\]
Moreover it gives convergence in $\ell^1(\mathbb Z^2)$ for the contributions at fixed horizontal and vertical periods $2k,2l$ of the height. In particular at fixed $k$, i.e. total magnetization $-k$, the right side is restricted to this $k$ in one of the sums. This follows by summing the factor $t^{-1/2} e^{-\pi l^2/t}$ over $l$, which gives $\sum_j e^{-\pi t j^2}$ by the Fourier series of the periodized Gaussian. These are the only parts of the torus theorem we require.

**Spectral consequences.**

For clarity we include the derivation of just the spectral information needed here, also consistent with [P, Theorem 7(c)]. We have
\[
 \log\lambda_N=N f_0+\pi/(6N)+o(N^{-1}),\qquad
 Z_{N,M}=O(e^{f_0NM})                                               \tag{4}
\]
for $M/N$ in a compact subset of $(0,\infty)$. Indeed the second assertion follows by subsequences. For an integer $m\ge2$ use
\[
 Z_{N,mN}/Z_{N,N}\ \le\ \lambda_N^{(m-1)N},
 \qquad \lambda_N^{mN}\ \le\ Z_{N,mN}
\]
by the real spectrum and even powers. Taking logarithms, the two inequalities bound the liminf and limsup of $N(\log\lambda_N-N f_0)$, respectively, from below by $\pi/6+(\log\mathcal Z(m)-\log\mathcal Z(1))/(m-1)$ and from above by $\pi/6+(\log\mathcal Z(m))/m$. Send $m\to\infty$ and use $\mathcal Z(m)\to1$.

The full spectrum of $ND$ in bounded windows tends with multiplicity to
\[
 \pi k^2+\pi j^2+2\pi\sum_{p\ge1}p(n_{p,+}+n_{p,-}),
 \qquad k,j\in\mathbb Z,\quad n_{p,\pm}\in\mathbb Z_{\ge0},           \tag{5}
\]
only finitely many occupations nonzero. This holds also for fixed $k$, using cutoffs outside the list. Indeed (4) gives
\[
 \operatorname{Tr} U_N^M\longrightarrow \mathcal Z(t)
          \qquad (M/N\to t>0,\ N,M\ {\rm even}).                  \tag{6}
\]
The right hand side is exactly the heat trace of (5), and similarly for fixed $k$. For each eigenvalue use a point mass of weight $x=e^{-ND}$ at $x$ on $[0,1]$, counting multiplicities and taking $x=0$ for zero row eigenvalues. Its sum over all levels has every moment converging by taking $M=(m+1)N$ in (6), $m\ge0$. Thus the finite measures converge weakly by polynomial approximation to the same construction on (5). Away from zero we can divide by $x$ and count the levels in any window whose boundary avoids the limiting atoms. Apply this separately for fixed $k$ as well. There are no extra levels from escaping sectors because the finite sum over relevant $k$ in any fixed window exhausts the limiting count. In particular the absolute row gap $d_N=\min_{\Omega_N^\perp}D$ satisfies $Nd_N\to\pi$.


### 2.2. Comparison on the scale of a level spacing — proved

Write $K_N=N(G H_N G^{-1}-E_0(N))/v$ for the nonnegative generator in rescaled units. For all levels and all even $N$,
\[
 \epsilon\ \ge\ v\tanh(D/2).                                      \tag{7}
\]
In addition, for every sequence on which $ND$ stays bounded,
\[
 N\epsilon/v-ND\longrightarrow0 .                                \tag{8}
\]
This last precision is important. An $o(1)$ estimate for the unscaled energy alone would not justify the argument.

For (7) map the strip to the unit disc by $\phi(u)=\tan(\pi(u-1/2)/2)$. Apply the two-point Schwarz lemma to $r_N\circ\phi^{-1}$ at $0$ and $\phi(x)$ as $x\downarrow0$. If $d=|r_N(1/2)|$, then
$|r_N(x)|\le (d+|\phi(x)|)/(1+d|\phi(x)|)$. Since $|\phi(x)|=1-\pi x+O(x^2)$, (2) gives (7).

Here are details for (8), adapting the harmonic argument of [T, Proposition 3.2] to this scale. On compact subsets of $|\Re z|<1/2$, (3) shows that for large $N$ there are no zeros and
\[
 g_N(z)+g_N(-\bar z)=O(e^{-cN}) .                                 \tag{9}
\]
All constants in such estimates can depend on the compact set. Suppose $ND$ is bounded. Any locally uniform limit of a subsequence of the bounded analytic functions $r_N$ in the open physical strip is constant of modulus one by the maximum principle. Hence no compact subset of the open strip contains zeros for large $N$. Harnack's inequality from the center gives local bounds on the nonnegative harmonic functions $Ng_N$ throughout that strip.

For clarity, on a disc of radius $a<1/2$ centered at $iy_0$, use the Poisson kernel and pair boundary points $t$ and $-\bar t$. In a smaller concentric disc, for $x>0$,
\[
 c x J_N-O(e^{-c'N})\ \le\ g_N(z)\ \le\ C x J_N+O(e^{-c'N}),
 \qquad J_N=\int_{\Re t>0,\ |t-iy_0|=a}(\Re t)g_N(t)\,|dt| .          \tag{10}
\]
Indeed the kernel difference has numerator proportional to
$(a^2-|z-iy_0|^2)4x\Re t$ and denominator $|z-t|^2|z+\bar t|^2$. The error term from (9) is harmonic and exponentially small there with its first derivatives. Thus $\partial_x g_N(iy_0)\ge cJ_N-O(e^{-c'N})$. The estimate at one interior point implies $N J_N$ is bounded, and (9) yields local bounds across the edge. The other edge follows by $g_N(1-\bar z)=g_N(z)$.

Consequently any subsequence has a further subsequence along which $Ng_N$ tends, with derivatives locally up to the edges, to a nonnegative harmonic function $h$ on the strip with zero edge values. Its restriction to the real segment is $h(x)=h(1/2)\sin(\pi x)$. One way to see this is to map the strip by $e^{i\pi u}$ to the upper half plane and then to the disc. The positive harmonic function there is the Poisson integral of a positive measure supported only at the two ends of the strip, since it extends continuously by zero on the rest of the boundary. The two kernels in strip coordinates are proportional to $e^{\pm\pi\Im u}\sin(\pi\Re u)$. The measure representation follows by taking weak limits of the boundary values on radii tending to one, whose integrals are fixed by the mean value property. Now (2) proves (8). Conversely bounded $N\epsilon$ forces bounded $ND$ by (7). This proves convergence of the low spectrum of $K_N$ with multiplicities and also identifies the row time and the Hamiltonian time on that spectrum.


### 2.3. Counting the entire spectrum — proved

We need a bound stronger than convergence of finitely many levels. Let $\mathcal N_N(X)$ count the eigenvalues of $K_N$ at most $X$, including multiplicities. There is an absolute $C$ such that, for $X\ge0$,
\[
 \log\mathcal N_N(X)\ \le\ C\sqrt{(1+X)\log(2+X)} .                \tag{11}
\]
First, for even $4\le M\le N$, rotation of the isotropic weight array and (4) give
\[
 \operatorname{Tr} U_N^M
 =\lambda_N^{-M}\operatorname{Tr}\mathcal T_M^N
 \le \lambda_N^{-M}\lambda_M^{N-M} Z_{M,M}\le C e^{C N/M}.       \tag{12}
\]
These inequalities include small circumferences by increasing the constants. Put $E=vX/N$. When $E\le v/2$, (7) implies $D\le C X/N$ for the levels being counted. From (12),
$\log\mathcal N_N(X)\le C+C N/M+C M X/N$. Choose an even $M$ comparable to $N/\sqrt{1+X}$, or use the trivial bound for bounded $N$.

For $E>v/2$ a zero of a row eigenvalue at $1/2$ would make that argument useless. Average $g_N$ over the levels being counted and denote the resulting function by $G_N$. This nonnegative superharmonic function satisfies
\[
 G_N(1/4)\le C(1+E)
\]
by (10) and its derivative estimate at $0$, now used for *all* eigenvectors. Take a small absolute $a_0>0$ such that $e^{2a_0}<3/2$ and put $\delta=a_0/N$. On the annulus $\delta\le |z-1/2|\le 3/8$, the minimum principle applied with the harmonic barrier
$\log((3/8)/|z-1/2|)/\log((3/8)/\delta)$ gives a point $z$ of the inner circle with
\[
 G_N(z)\le C(1+E)\log N .                                         \tag{13}
\]
There are finitely many logarithmic singularities, all with value $+\infty$, so the principle applies also by deleting small discs about them.

Entrywise, $|T_N(z)|\le e^{2a_0} T_N(1/2)$ and
$|T_N(z)-T_N(1/2)|\le(e^{2a_0}-1)T_N(1/2)$. These follow by expanding the products of local weights, whose relative changes are bounded by $2\delta$. Positivity of the Perron vector gives $|\Lambda_0(z)|\ge\Lambda_0(1/2)/2$. By normality, the sum of $|r_N(z)|^M$ over all joint eigenvectors is a trace of an alternating product of $T_N(z)$ and its adjoint divided by $|\Lambda_0(z)|^M$. Bound this trace entrywise, and use Jensen's inequality in the opposite direction on the levels being counted. This gives
\[
 \mathcal N_N(X)e^{-M G_N(z)}
 \ \le\ \sum |r_N(z)|^M
 \ \le\ (2e^{2a_0})^M\operatorname{Tr} U_N^M .
\]
Consequently $\log\mathcal N_N(X)\le C(N/M+M(1+E)\log N)$. Optimizing at $M\asymp \sqrt{N/((1+E)\log N)}$ proves (11), since $X>N/2$. If the optimizing value is below four, $N\log2$ already suffices. The argument with (10) only requires $N$ above a fixed threshold. Absorbing smaller $N$ gives the assertion.

## 3. Locality, product expansions and reflection

### 3.1. Local propagation — proved

We recall a direct finite-range estimate to specify which norm is used. For physical time $s$, write $\tau_s$ for conjugation by $e^{isH}$, with $H$ either the original or conjugated Hamiltonian, possibly with bonds deleted. If $A,C$ are supported on disjoint sets $X,Y$ at distance $d$ in the ring, then
\[
 \|[\tau_s(A),C]\|\le 4|X|\|A\|\|C\|
     \sum_{l\ge d}\frac{(6|s|)^l}{l!}
 \ \le\ 4 |X|\|A\|\|C\| e^{-\mu d}(e^{6e^\mu|s|}-1)              \tag{14}
\]
for every $\mu>0$. Indeed, differentiate the commutator using only the bonds meeting $X$ in the commutator with $A$. By Jacobi, the term commuting the sum of those evolved bonds with the evolving commutator gives norm-preserving rotation. The remainder is bounded by $2\|A\|$ times the sum of the commutator norms for the evolved bonds against $C$. Iterate the resulting integral inequality. The initial norm is at most twice the product of the norms and is zero on disjoint supports. There are at most $2|X|$ first bonds and at most three choices at each subsequent step, each bond has norm at most one, and a contributing path needs at least $d$ bonds. The iterated remainder tends to zero by the factorial. This proves (14).

In particular evolution on a ring can be replaced by evolution on an arc with cut boundary bonds, with an exponentially small error for times sufficiently short compared with the distance from the original support to the cuts. Indeed Duhamel bounds the difference by the time integral of the commutators with those two bonds for the cut evolution. All these bounds allow an operator supported on a macroscopic arc. They also apply to time $t$ for $K_N$ by putting $s=Nt/v$.

### 3.2. A filter for separated intervals — proved

Suppose two arcs have distance $\ge bN$ for fixed $b>0$. There are constants depending on $b$ such that the state on the two arcs admits a decomposition
\[
 \rho=\sum_i x_i\otimes y_i,\qquad
 \sum_i\sqrt{\|x_i\|_1\|y_i\|_1}\le C_b .                                 \tag{15}
\]
Here $\|\cdot\|_1$ is the trace norm. The factors need not be positive. Moreover, up to an error going to zero with $N$, truncation at rescaled energy $R$ takes at most
$2\mathcal N_N(R)$ terms with trace error at most $C_b e^{-c_b R^{2/3}}$ for large $R$. We give the proof because rank bounds on the low levels by themselves do not control entropy.

Choose a real even smooth function $w$ with $w(0)=1$, supported in $[-a,a]$, and with Fourier transform decaying as $C e^{-c|u|^{2/3}}$. The constant $a>0$ can be as small as desired. For instance take the density of the sum of independent uniforms on $[-s_l,s_l]$, $s_l=c_0 l^{-3/2}$, starting at $l=1$ and adding one more uniform of half-width strictly larger than $\sum_l s_l$. Scale to fit the desired support and normalize at zero. Its Fourier transform is a product of sinc functions, at least $c|u|^{2/3}$ of which have modulus at most $1/2$ for large $|u|$. Fourier inversion gives smoothness and the extra uniform makes the value at zero positive. Put
\[
 p(u)=\frac12-\frac1\pi\int_0^a w(t)\frac{\sin(tu)}t\,dt .
\]
For $u\ge0$, $|p(u)|\le C e^{-c u^{2/3}}$, as follows by integrating $p'=-\widehat w/(2\pi)$ and using Fourier inversion at zero.

For norm-one operators $A,C$ in the indicated arcs take an orthonormal eigenbasis $e_i$ of $K_N$ of energies $u_i$. Write $a_i=\langle\Omega_N,Ae_i\rangle\langle e_i,C\Omega_N\rangle$, with $b_i$ defined by exchanging $A,C$. Both sequences have $\ell^1$ norms at most one. With $\alpha_t=\tau_{Nt/v}$, we have
\[
 \omega_N(AC)
 =\sum_i p(u_i)(a_i+b_i)+\mathcal E_N(A,C) .                      \tag{16}
\]
Indeed $\sum_i(a_i+b_i)/2=\omega_N(AC)$, and
$-2i\sum_i\sin(tu_i)(a_i+b_i)$ is the difference of
$\omega_N([\alpha_t(A),C])$ at $t$ and $-t$. Thus by (14) the error has modulus at most
$C N^2\exp((-\mu b+6e^\mu a/v)N)$. Choose first $\mu$ large and then $a$ small so this is $\le C e^{-5N}$. Expanding the error on matrix units gives at most $4^N$ terms, each with product of trace norms $\le C e^{-5N}$. Even their square roots sum to an exponentially small quantity. Each product functional in $a_i,b_i$ has factors of norm at most one. For $u_i>R$ summing the square root of the filter bound with (11) over unit bins costs at most $C_b e^{-c_b R^{2/3}}$ after adjusting constants, since $\sqrt{R\log(2+R)}=o(R^{2/3})$. This proves (15) and the truncation assertion. Applying separate channels to the two parties preserves these estimates by trace-norm contractivity.

The same proof applies to a vacuum, a nonnegative pure point generator satisfying (11), and any two operator algebras which commute for $|t|\le a$ under the evolution of the first. The error is then zero. In that case the series on the right of (16) is realized by a trace-class operator on the tensor product of two copies of the vacuum Hilbert space, by using rank-one functionals. It need only give the state when restricted to the indicated algebras.

### 3.3. Comparison of positive effects on two rings — proved

For even $N\ge m$ sufficiently large and any effect $0\le A\le1$ on a common arc of length at most $m/2$,
\[
 \omega_N(A)\le C\,\omega_m(A)^{1/4}.                               \tag{17}
\]
Bases on the two arcs are matched, using the same starting parity. This is a version of the two-direction reflection calculation in [T, (4.5)–(4.7)]. We include the argument for general effects.

For integers $s,p\ge1$, consider
$\operatorname{Tr}(\mathcal T_N^s A\mathcal T_N^s)^p$.
Cut the torus vertically into strips of widths $m/2$ and $N-m/2$ with the insertions in the first strip. Contracting over the horizontal arrows at these cuts gives a trace of a product of two matrices. By Hilbert–Schmidt Cauchy–Schwarz its square in modulus is at most the product of the contractions of each strip with its adjoint. Reflection in a vertical line and reversal of every arrow preserve the weights $1,1,2$ and the horizontal boundary labels. On vertical row states the reflected copy of $A$ is complex conjugated and permuted by order reversal and spin flip, giving another effect $\widetilde A$ on the second half of the doubled strip. In detail, a strip matrix has the left-cut string as row index and right-cut string as column index. The reflection interchanges them, complex conjugation conjugates all weights, and the reversal of arrows restores the horizontal labels while flipping all vertical bits. Thus the two doubled contractions are
\[
 \operatorname{Tr}\big(\mathcal T_m^s(A\otimes\widetilde A)\mathcal T_m^s\big)^p,
 \qquad \operatorname{Tr}\mathcal T_{2N-m}^{2sp}.
\]
Take $p$-th roots and send $p$ to infinity, using positivity of the sandwiched effects. With
$\Delta_{m,N}=\log\lambda_m+\log\lambda_{2N-m}-2\log\lambda_N$ we get
\[
 \omega_N(A)^2\le
 \|U_N^s A U_N^s\|^2
 \le e^{2s\Delta_{m,N}}\|U_m^s(A\otimes\widetilde A)U_m^s\|
 \le e^{2s\Delta_{m,N}}\big(\omega_m(A)+3e^{-sd_m}\big).           \tag{18}
\]
For the last step replace the second effect by $1$ and expand $U_m^s$ as the ground projection plus a remainder of norm $e^{-sd_m}$. By (4),
$2\Delta_{m,N}\le(\pi/3+o(1))/m\le d_m/2$ uniformly for $N\ge m$, since $1/(2N-m)\le 2/N$. If $0<q=\omega_m(A)<1$ take $s=\lceil \log(1/q)/d_m\rceil$. If $q=0$ send $s$ to infinity, and if $q=1$ the claim is automatic. This proves (17).


## 4. Mutual information with growing matrix sizes

### 4.1. Controlling the large likelihood ratios — proved

For finite systems let $E_t(P,Q)=\operatorname{Tr}(P-tQ)_+$, the maximum of $\operatorname{Tr}A(P-tQ)$ over effects. For density matrices the integral formula of [F, Theorem 6], changing variables on the two half-lines in that formula, reads
\[
 D(P\|Q)=\int_1^\infty\left(\frac{E_t(P,Q)}t+\frac{E_t(Q,P)}{t^2}\right)\,dt .       \tag{19}
\]
The changes of variable in [F] are $t=s/(s-1)$ for $s>1$ and $t=(1-s)/(-s)$ for $s<0$. 
For a direct check, if the support of $P$ is not contained in that of $Q$, the first integral diverges by testing on $\ker Q$. Otherwise work on the support of $Q$, set $D_0=P-Q$ and $h(s)=\operatorname{Tr}((Q+sD_0)\log(Q+sD_0))$. Then $D(P\|Q)=h(1)-h(0)-h'(0)$. For $0\le s<1$ the logarithm integral
$\log B=\int_0^\infty ((1+u)^{-1}1-(B+u)^{-1})du$
for $B>0$ gives $h'(s)=\operatorname{Tr}(D_0(1+\log(Q+sD_0)))$, by cyclicity. A second differentiation gives
\[
 h''(s)=\int_0^\infty\sum_i\frac{z_i(u)^2}{(1+s z_i(u))^2}\,du ,
 \quad z_i(u)\text{ the eigenvalues of }(Q+u)^{-1/2}D_0(Q+u)^{-1/2}.
\]
The differentiations on compact subintervals follow from positivity and the integrable resolvent bounds at infinity. Integrate against $1-s$ up to one by monotone convergence from Taylor's formula with upper endpoint tending to one. Each eigenvalue contributes $z-\log(1+z)$. For $z>0$ this is the integral of $x/(1+x)$ up to $z$, for $-1<z<0$ the integral of $x/(1-x)$ up to $-z$. For $x>0$ the count of $z_i(u)>x$ is the count of eigenvalues of $P-(1+x)Q$ greater than $xu$, by congruence. Its integral over $u>0$ is $E_{1+x}(P,Q)/x$. Similarly the integrated count of $z_i(u)<-x$ for $0<x<1$ is $\operatorname{Tr}((1-x)Q-P)_+/x$. Interchanging nonnegative integrals and using respectively $t=1+x$ and $t=1/(1-x)$ gives (19).

The same representation implies data processing because the dual of a channel takes effects to effects. In particular $I(P)=D(P\|P_1\otimes P_2)$ is uniformly bounded and uniformly trace-norm continuous on any family satisfying
\[
 E_t(P,P_1\otimes P_2)\le C t^{-\eta},\qquad t\ge1,\quad \eta>0.     \tag{20}
\]
Here continuity compares members on the same spaces with a modulus independent of their dimensions. Indeed first truncate the integral at a large constant, bounding $E_t(Q,P)\le1$, and then use the Lipschitz estimate $\|\Delta P\|_1+t\|\Delta Q\|_1$ on $E_t$. For one-sided comparisons it suffices that (20) hold on the side whose information we bound above, by nonnegativity of the discarded tail on the other side.

If (15) holds, then
\[
 P\le M\sigma_1\otimes\sigma_2,\qquad M=2 C_b^2,                  \tag{21}
\]
for some density matrices $\sigma_i$. In fact $\Re Z\le (|Z|+|Z^*|)/2$ by polar decomposition and Cauchy–Schwarz. Apply this to $x_i\otimes y_i$ and use for $\sigma_1$ the mixture of $(|x_i|+|x_i^*|)/(2\|x_i\|_1)$ with weights proportional to $\sqrt{\|x_i\|_1\|y_i\|_1}$, omitting zero terms, and similarly for $\sigma_2$. Keeping just the matching terms of the product proves (21). The square roots in (15) are relevant. A classical perfectly correlated pair uniform on $d$ letters has an expansion with $\sum_i\|x_i\|_1\|y_i\|_1=1$ and information $\log d$.

More generally suppose $P$ is within trace norm $\delta$ of a positive matrix satisfying (21), without requiring that matrix to be normalized. For $u\ge1$ take
$C_i=P_i^{1/2}(P_i+\sigma_i/u)^{-1/2}$, with the inverse on the support. These are contractions, $C_i\sigma_i C_i^*\le u P_i$ and
$\|(1-C_i)P_i^{1/2}\|_2^2\le 1/u$ where $\|\cdot\|_2$ is Hilbert–Schmidt norm. Indeed factor $P_i^{1/2}$ through $(P_i+\sigma_i/u)^{1/2}$ by a contraction. The squared Hilbert–Schmidt distance of the two square roots is at most $1/u$ by operator monotonicity of the square root and taking traces. This monotonicity also follows by integrating $x(x+s)^{-1}$ against $ds/(\pi\sqrt s)$. Applying $C_1\otimes C_2$ changes a purification vector of $P$ by at most $2/\sqrt u$, so the resulting matrix is within $4/\sqrt u$ in trace norm. We conclude
\[
 E_{M u^2}(P,P_1\otimes P_2)\le \delta+4/\sqrt u.                  \tag{22}
\]
In particular (15) gives (20), including for states obtained by local channels.

### 4.2. Long exterior arcs — proved

For $n\ge r$ consider the geometry (1) with $N\ge m=4(n+2r)$. For any fixed upper bound on $n/r$, (20) holds uniformly for the pair $B,D$ on these rings. To see this, write $P,Q$ for the two states on $J=G_2 B G_1$ on the rings $N,m$, respectively. From (17),
\[
 \delta_K=\operatorname{Tr}(P-KQ)_+\le\max_{0\le q\le1}(Cq^{1/4}-Kq)
       \le C' K^{-1/3},\quad K\ge1 .                              \tag{23}
\]
A purification of $P$, viewed as a rectangular matrix $X$ with $XX^*=P$, has the same reduced state on $B,D$ up to an isometry of the purifying space, which here is $D$. Set $R=KQ+(P-KQ)_+\ge P$ and $Z=R^{-1/2}X$. Then $\|Z\|\le1$, $X=\sqrt R Z$, and
\[
 \|X-\sqrt{KQ}\,Z\|_2^2\le\|\sqrt R-\sqrt{KQ}\|_2^2\le\delta_K .
\]
The vector $\sqrt{KQ}\,Z$ is obtained from a purification of $Q$ by an operator of norm at most $\sqrt K$ on the purifying system alone. For example take the canonical purification $\sqrt Q$ and multiply on the right by $\sqrt K Z$. Other purifications differ by isometries on the Schmidt supports, directly by singular value decomposition. After discarding the gaps we obtain an approximation in trace norm $3\sqrt{\delta_K}$ to the state on $B,D$ of the large ring. It satisfies (21) with $M$ replaced by $K M$, by applying the filter to the second factor of (21) for the small ring. The latter has the required separation by a fixed fraction, so that $M$ is uniformly bounded. Taking $K=u$ in (22) proves (20), for example with $\eta=1/18$ for large $t$. All constants can depend on the upper bound on $n/r$.

We record two consequences.
1. The same conclusion holds for every $N$ with $N\ge2(n+2r)$, since the intermediate circumferences are covered by (15). For $I(G_1:G_2)$ in this range there is even an absolute bound independent of $n/r\ge1$. Take $G_1$ as a block of length $r$ with buffers of length $r$ on both sides. Its exterior contains $G_2$, so use the preceding result at ratio one and data processing. Small fixed lengths cause no exception to (20). For first-system dimension $d$ use block entries of $P$ on that system. Their trace norms are at most one by trace duality, so the $d^2$ matrix units give (15) with constant $d^2$. One also has the elementary bound $I(A:C)\le 2\log \dim A$, obtained by purifying and enlarging $C$.
2. If the states on $J$ of two rings converge to each other in trace norm, then, at bounded $n/r$ in this geometry, their informations $I(B:D)$ differ by $o(1)$. Indeed use canonical purifications on the same space. For density matrices $P,Q$ their vector distance is at most $2\sqrt{\|P-Q\|_1}$, by comparing both with the square root of $Q+(P-Q)_+$. The claim follows by partial trace and (20). The information of the two gaps also has this continuity.

### 4.3. Upgrading product tests to trace norm — proved

Suppose two sequences of bipartite states satisfy the truncation conclusion of Section 3.2 on the same finite spaces, allowing constants independent of the index of the sequence. If the differences of their expectations on products of contractions tend uniformly to zero, then their trace distance tends to zero. In fact a tensor $Z$ that is a sum of $l$ products satisfies
\[
 \|Z\|_1\le l\sup_{\|A\|,\|C\|\le1}|\operatorname{Tr}Z(A\otimes C)|.
\]
Choose a basis of the span of the first trace-class factors maximizing the absolute value of the determinant among columns of norm at most one. Its coordinate functionals have norm one by column replacement. Extend them by Hahn–Banach and represent them by contractions under trace duality. In that basis the trace norms of the second factors are individually bounded by the displayed supremum. Apply this to the difference of the truncated tensors. Their combined rank bound is $C\exp(C\sqrt{(1+R)\log(2+R)})$. First send the sequence index to infinity with $R$ fixed and then $R$ to infinity. The rank bound times the discarded error tends to zero.


### 4.4. A first consequence — proved

Already (1) and Section 4.2 imply $S_N(n)\le C\log(1+n)$ uniformly for $1\le n\le N/2$. For $n\le N/4$ take $r=\lfloor n/2\rfloor$ for $n\ge2$. Then $2(S_N(n)-S_N(r))\le I_N(B:D)\le C$ and iterate. For $N/4<n\le N/2$ use concavity and $S_N(0)=0$ to bound by a constant times $S_N(\lfloor N/4\rfloor)$. The same reasoning shows
\[
 S_N(n')-S_N(n)\le C\qquad(n\le n'\le 2n,\quad n'\le N/2)        \tag{24}
\]
when $n'\le N/4$. For (24) at the top end, the first differences of a concave function are nonincreasing. An interval of length $\asymp N$ ending at $\lfloor N/4\rfloor$, starting at $\lceil N/8\rceil$, has bounded entropy increase by the first part, hence all subsequent first differences are $O(1/N)$. This proves (24) throughout, splitting at $\lfloor N/4\rfloor$ if necessary and absorbing small rings into $C$. Of the torus inputs this step has used only the partition-function convergence [P, Theorem 7(a)].


## 5. The limit of the zero-magnetization sector

In this section the macroscopic circle has length one. All limits are along even $N$. The Hilbert spaces may change with $N$. We specify the identifications used for strong and weak operator convergence.

### 5.1. Operators on one row — proved

Write $q=h/2$, with $h$ the six-vertex height which is higher by one on the left of an arrow. In sector $k=0$ a row of vertical arrow bits determines $q$ on the row of faces up to a constant. With up spin an up arrow the jump across site $x$ from left to right is $-S_x^z$. Fix the face with index zero to have even height, for example take $q_0=0$, and use the step function $q_N$ constant on the intervals of length $1/N$ corresponding to faces. The matrices
\[
 V_N(a)=\exp\!\left(i\int_0^1 a(x) q_N(x)\,dx\right),
 \quad a\in C^\infty(\mathbb R/\mathbb Z,\mathbb R),\quad
 \int_0^1 a=2\pi d,\quad d\in\mathbb Z                               \tag{25}
\]
are well-defined on this sector regardless of integer shifts of $q_N$. They multiply by addition of the tests. If $a$ is supported in an arc, they have diagonal unitary extensions supported in that arc enlarged by at most a few sites. In fact start at a face just before the support, use the known parity of its height, and reconstruct the remaining heights in the arc from its spins. Changing the starting value of $q$ by an integer has no effect. This also works across the coordinate seam by the zero spatial period. The extensions are scalar phases times products of on-site rotations. A change of height parity would give the scalar $(-1)^d$, so parity is fixed throughout. For $a=-f'$ with $f$ periodic we have exactly
\[
 V_N(-f')=\exp\!\left(-i\sum_x f(x/N)S_x^z\right)                   \tag{26}
\]
in the zero sector, labelling the site at the corresponding step discontinuity. We use the right side as extension in (26).

### 5.2. A bound on an actual time slice — proved

Distributional convergence of a two-dimensional height alone does not give convergence on a prescribed row. We derive a separate estimate, working in the stationary cylinder with ends weighted by $\Omega_N$. More precisely, for any $s\ge0$ give an $s$-row configuration the product of its weights at $u=1/2$ times the two boundary components of $\Omega_N$, divided by $\Lambda_0(1/2)^s$. The weights are nonnegative and sum to one. Summing off an end row gives the same prescription, so the increments are stationary. The spatial period is zero.

Index the face to the left of site $j$ by $j$ on each slice, writing $q_{j,d}$ for its height divided by two on slice $d$. Continue the height on the cover, without reducing increments modulo one. Let $\Delta_N^{\rm sp}>0$ be the first excitation energy of the Hamiltonian, bounded below by $c/N$ by (5) and (7). For real $\alpha_j$ we claim that
\[
 \mathbb E\left(\sum_j\alpha_j(q_{j,s}-q_{j,0})\right)^2
 \ \le\ 2s\left\{\frac{2}{\pi}\sum_j\alpha_j^2+
        \frac1{4\Delta_N^{\rm sp}}\sum_j(\alpha_j-\alpha_{j+1})^2\right\}.                 \tag{27}
\]
In particular if $\alpha_j$ is the integral of a fixed smooth $a$ over the face interval, this is $O_a(s/N)$, for **both parities** of $s$.

To prove it use the deformed transfers $T_\alpha(u)$ of Appendix A. With a horizontal bit one pointing left, the change of $q$ upwards across that edge is minus $m(x_j)=x_j-1/2$. Thus the characteristic function with minus sign at argument one on the left of (27) is
$\langle\Omega_N,U_\alpha^s\Omega_N\rangle$, where
$U_\alpha=T_\alpha(1/2)/\Lambda_0(1/2)$ is a selfadjoint contraction. Set $R_\alpha=T_\alpha(0)$, a unitary, and
\[
 F(u)=\langle R_\alpha\Omega_N,T_\alpha(u)\Omega_N\rangle/\Lambda_0(u).
\]
This is analytic and bounded by one in the physical strip by (A2), with $F(0)=1$. The derivative formula in Appendix A and reality of $\Omega_N$ give
\[
 L=-F'(0)=\sum_j(1-\cos\alpha_{j+1})\,t_j\le\tfrac12\sum_j\alpha_j^2,
 \qquad t_j=\omega_N(S_j^+S_{j+1}^-+S_j^-S_{j+1}^+)\in[0,1]
\]
in the conjugated basis, with $S^\pm=S^x\pm i S^y$. The derivative $L$ is real. For the same strip map as in Section 2.2 the two-point Schwarz lemma gives
\[
 |1-F(1/2)|^2\le (L/\pi)(1-|F(1/2)|^2).
\]
Indeed at $x$ and $1/2$ one has
$(1-|F(x)|^2)(1-|F(1/2)|^2)\ge(1-|\phi(x)|^2)|1-\overline{F(x)}F(1/2)|^2$.
Divide by $2\pi x$ and let $x\downarrow0$. In particular
$1-\Re F(1/2)\le 2L/\pi$.

Put $Y=\sum\alpha_j S_j^z$. Its mean is zero. Since $R_\alpha$ is translation times $e^{iY}$, in the ground vector
\[
 \|(R_\alpha-1)\Omega_N\|^2\le\omega_N(Y^2)
 \le \frac{\omega_N([Y,[G H_N G^{-1},Y]])}{2\Delta_N^{\rm sp}}
 = \frac{\sum_j t_j(\alpha_j-\alpha_{j+1})^2}{4\Delta_N^{\rm sp}} .
\]
The middle bound is the spectral gap applied to $Y\Omega_N$ and the equality follows by commuting each spin-flip term twice. For unit vectors $v,w$ and $\|z\|\le1$,
$1-\Re\langle v,z\rangle\le\|v-w\|^2+2(1-\Re\langle w,z\rangle)$
by the squared triangle inequality. Use $v=\Omega_N$, $w=R_\alpha\Omega_N$, $z=U_\alpha\Omega_N$. We obtain the braces of (27) as an upper bound for $1-\omega_N(U_\alpha)$. On $[-1,1]$ one has $1-u^s\le s(1-u)$. Apply this, replace $\alpha$ by $t\alpha$ and divide by $t^2$ as $t\to0$. The cylinder is finite at this step, so the second moment follows by ordinary differentiation. This proves (27).

**Using the area limit.** Take even $N,M$ with $M/N\to T\in(0,\infty)$. Under conditioning on periods $(0,2l)$ of $h$, $l\in\mathbb Z$ fixed, [P, Theorem 7(a),(b), (1.16)–(1.18)] gives the following limit, modulo additive integers, in coordinates of periods $1,T$,
\[
 q(x,y)=\beta+ly/T+\Phi(x,y).                                      \tag{28}
\]
Here $\beta$ is uniform modulo one, independent of the mean-zero torus Gaussian free field $\Phi$ of covariance $(2\pi)^{-1}(-\Delta)^{-1}$ with constant mode removed. The factor is $(2/\pi)/4$ because $q=h/2$. The cited convergence is joint in the periods, the constant modulo the period, and negative Sobolev spaces for the fluctuations. Each fixed sector has positive limiting probability. In particular (28) gives characteristic functions of smooth area tests of integral in $2\pi\mathbb Z$. Under conditioning just on spatial period zero, we sum over $l$ by tightness in [P, Theorem 7(a)]. The limiting weights are proportional to $e^{-\pi l^2/T}$.

Here is how we use (28) for a vacuum expectation of row probes on slices $0,l_N$, with $l_N$ even and $l_N/N\to t\ge0$. In the stationary cylinder replace the two rows by smooth forward averages in time of width $\eta>0$, in macroscopic units, using a probability density supported in $(0,\eta)$. In comparing with a torus of length $M$ take the slice spacing $T/M$, keeping the height constant on face cells. Jensen and (27) show that the expected error in the product of exponentials is $O(\sqrt{\eta+1/N})$ for fixed spatial tests, uniformly for $M/N$ close to $T$. Indeed each height difference in such an average spans at most $\eta M/T+2$ steps. The lifts at both original rows can be taken from a common height with the fixed parity, because the rows are at even distance. The averaged tests still have integrals in $2\pi\mathbb Z$. We may arrange that the chosen face at the initial slice has even height in [P], by the parity convention of that theorem.

Take $T>t+2\eta$ and use an even number $s_N$ of rows covering the two averaging bands, $s_N/N\to t+\eta$. Summing over this cylinder with the averaged insertion gives a matrix $A_N$ on sector zero between its boundary rows, normalized by $\Lambda_0(1/2)^{s_N}$. It is well-defined from these rows and the intermediate arrows, since the height lift is immaterial. Its entries are bounded in modulus by those of $U_N^{s_N}$ by positivity, hence $\|A_N\|\le1$. The averaged vacuum expectation is $\langle\Omega_N,A_N\Omega_N\rangle$. Replacing it by the normalized torus trace
\[
 \frac{\operatorname{Tr}_{k=0}(U_N^{M-s_N}A_N)}
      {\operatorname{Tr}_{k=0}U_N^M}
\]
costs at most $(\operatorname{Tr}U_N^{M-s_N}-1)+(\operatorname{Tr}U_N^M-1)$, by evenness of the outside power and the ground projection. This bound tends to zero as $T\to\infty$ after $N\to\infty$, uniformly for $\eta$ small, by (6).

Thus for fixed $T$ and $\eta$ we can use (28) on the trace. The test centers may move with $N$, since the smooth area tests converge with all derivatives and the fluctuations are tight in a fixed negative Sobolev space. The deterministic drift is handled separately. With $T$ fixed, let $\eta\downarrow0$ in the limiting field. The spatial pairing is continuous in time in mean square, as is also seen in the next calculation. Finally let $T\to\infty$. These estimates show that the resulting two-row law for the exponentials indeed determines their vacuum limit. In particular this argument requires no assumed continuity of a discrete height on microscopic scales.

### 5.3. The limiting vacuum and semigroup — proved

For any $t\ge0$ let $l_N$ be nonnegative even integers with $l_N/N\to t$. Then
\[
 \langle V_N(a)\Omega_N,U_N^{l_N} V_N(b)\Omega_N\rangle
   \longrightarrow
 \langle V(a)\Omega,e^{-tK} V(b)\Omega\rangle .                     \tag{29}
\]
We define every object on the right. Let $\mathcal H$ be the $L^2$ space of a uniform variable $\beta\in\mathbb R/\mathbb Z$ and independent centered circular complex Gaussians $q_p$ for $p\ge1$, independent of $\beta$, with
\[
 \mathbb E |q_p|^2=\frac{1}{8\pi^2 p},\qquad q_{-p}=\bar q_p .
\]
$\Omega=1$ and $V(a)$ multiplies by $\exp(i\int a q)$ for the random distribution $q(x)=\beta+\sum_{p\ne0}q_p e^{2\pi i p x}$. The semigroup is stationary Brownian motion modulo one in $\beta$ of variance $1/(2\pi)$ per unit time before reduction, and stationary Ornstein–Uhlenbeck evolution on each $q_p$ with correlation factor $e^{-2\pi p t}$. Its positive generator $K$ has exactly the list (5) with $k=0$, by Fourier series in the first coordinate and the two real Hermite polynomial bases at each $p$. Indeed the Gaussian conditional expectation with correlation $\rho$ multiplies degree $m$ Hermite polynomials by $\rho^m$, by their exponential generating function. Write $j$ for the Fourier index of $\beta$ and $P_j$ for the projection to that sector.

To prove (29), the left side is exactly the stationary cylinder expectation of $V_N(b)$ on its initial row and the conjugate of $V_N(a)$ on its last row. Apply Section 5.2. In (28), for $p>0$ the covariance of a mode with its conjugate at time separation $t\in[0,T]$ is
\[
 \frac{e^{-2\pi p t}+e^{-2\pi p(T-t)}}{8\pi^2p(1-e^{-2\pi p T})}.
\]
Indeed this is the periodization of the line Green kernel of $-\partial_y^2+(2\pi p)^2$, times $1/(2\pi)$. Different positive modes are independent. The spatial mean of $\Phi$ has increment variance $t(1-t/T)/(2\pi)$, by integrating the mean-zero Green kernel of $-\partial_y^2$ on the time circle. Its increments are independent of the spatial mean of $q$ modulo one at the initial time, by the independent uniform $\beta$. The mixing weights of $l$ at $k=0$ are proportional to $e^{-\pi l^2/T}$, so $lt/T\to0$ in probability as $T\to\infty$ for fixed $t$. This gives the stated stationary two-time law, including $t=0$. All uses of the two torus limits concern bounded observables.

### 5.4. Identifying all low-energy vectors — proved

One can embed the lattice zero-magnetization spaces isometrically in $\mathcal H$, sending $\Omega_N$ to $\Omega$, so that
\[
 V_N(a)\longrightarrow V(a),\qquad e^{itK_N}\longrightarrow e^{itK}     \tag{30}
\]
strongly, also for adjoints. Operators on an embedded subspace are extended by zero. In addition, for a cutoff outside (5), the rescaled low-energy subspaces eventually **equal** the corresponding subspace of $\mathcal H$ under these identifications, and generators there converge in norm.

Here is a construction. The vectors $V(a)\Omega$ span a dense subspace by uniqueness of Fourier transforms on finitely many real Gaussian coordinates and the circle, followed by density of cylinder functions. A countable subfamily suffices. Apply (29) with $l_N=mN$ for all $m\ge0$. Polynomial approximation on $[0,1]$ gives convergence of the Gram matrices after inserting any continuous function of $|U_N|^N$ versus $e^{-K}$. For each distinct limiting energy use a continuous cutoff around its exponential, separating it from the other levels. By (5) this projects exactly to the associated cluster for all sufficiently large $N$. The same clusters work for $K_N$ by (7)–(8). Their dimensions agree with the limiting multiplicities. For each such level choose finitely many vectors from the countable family with projections forming a basis. Perform Gram–Schmidt on both sides and match these bases. The Gram convergence implies convergence of each fixed projection of every $V_N(a)\Omega_N$. Match a slowly increasing number of whole clusters in this way and extend the isometries arbitrarily into the remaining orthogonal complements. Unit norms and completeness in the limit give strong convergence of the vectors. Multiplication of the $V_N$ and density now give strong convergence of the operators and their adjoints. The spectral statement and the second convergence in (30) follow from (8) and the matched clusters. This uses multiplicities to exclude additional low-energy states orthogonal to all row probes.


## 6. Local currents and two consequences of locality

### 6.1. Momenta can also be accessed locally — proved

On $\mathcal H$ let $\Pi(g)$ be the momentum smeared with a smooth real $g$. Our conventions are as follows. For the constant coordinate use $-i\partial_\beta$ on the circle, with eigenvalues $2\pi j$. In each normalized real sine or cosine coordinate $q_*$ of frequency $w_p=2\pi p$, the vacuum variance is $1/(4\pi w_p)$. Multiplying wave functions by the square root of the Gaussian density identifies the space with Lebesgue $L^2$ and the momentum $\Pi_*$ there is $-i\partial_{q_*}$. Thus
\[
 K_*=\Pi_*^2/(4\pi)+\pi w_p^2 q_*^2-w_p/2,\qquad K_{\rm mean}=-\partial_\beta^2/(4\pi).
\]
These have precisely the Hermite and circle evolutions in Section 5. $\Pi(g)$ is the linear combination with the Fourier coefficients of $g$ in that real basis. The corresponding exponentials are ordinary translations, defined by finite-mode limits. Indeed the squared norm of the omitted momentum on the vacuum is the sum of $\pi w_p$ times the squared omitted real coefficients. This tends to zero, and finite-coordinate vectors are dense. The same construction applies to exponentials of linear combinations of the nonconstant position and momentum coordinates. Associated scalar commutation phases follow from $[q_*,\Pi_*]=i$ by translating wave functions, then taking the limit. In particular
\[
 Q(f)=-q(f')=\int f\,\partial_x q,\qquad
 [Q(f),\Pi(g)]=-i\int f'g ,
\]
where commutators of fields may equivalently be read as Weyl relations. The vacuum variances are
\[
 \|Q(f)\Omega\|^2=\|\Pi(f)\Omega/(2\pi)\|^2
     =\sum_{p>0}p|f_p|^2,\qquad f_p=\int_0^1 f(x)e^{-2\pi i p x}dx .       \tag{31}
\]

For $g$ supported in a proper arc, $T(g)=e^{i\Pi(g)}$ is a strong limit, with adjoint, of magnetization-preserving lattice unitaries supported in any prescribed slightly larger arc. To see this choose positive times $s\downarrow0$ for which $\int g/s$ is an integer (any times if the integral is zero) and use
\[
 e^{isK} V(2\pi g/s)e^{-isK}V(2\pi g/s)^*.                         \tag{32}
\]
Up to scalar phase this tends strongly to $T(g)$. In the constant coordinate, writing $d=\int g/s$, its multiplier on mode $j$ is $e^{i\pi s(j^2-(j-d)^2)}$. In a nonconstant coordinate the position evolves to
$q_*\cos(w_p s)+\Pi_*\sin(w_p s)/(2\pi w_p)$. Hence the resulting position coefficient is $2\pi g_*(\cos(w_ps)-1)/s$ and the momentum coefficient is $g_*\sin(w_ps)/(w_ps)$. They tend to $0,g_*$ in the corresponding variance norms by smoothness. This proves the assertion for (32).

Use (30) at each fixed $s$ and then let $s$ decrease sufficiently slowly with $N$. The lattice formula (32) may use evolution cut at the ends of the slightly larger arc by (14), since $s=o(1)$ in scaled units. The operator at time zero in (32) is a product of single-site unitaries up to phase. All scalar phases needed for convergence can be removed in advance and cancel in conjugations. For any fixed finite set of $g$'s these choices can be made simultaneously, by convergence on a countable dense set of vectors and uniform norm bounds. We will also use the elementary diagonal version with successively larger finite sets.

### 6.2. The neutral restriction — proved

Denote the $j=0$ subspace of $\mathcal H$ by $\mathcal H_c$, and its projection by $P_0$. Both $Q(f)$ and $\Pi(g)$ preserve it. For a proper open arc $I$, let $\mathcal J(I)$ on $\mathcal H_c$ be generated as a von Neumann algebra by the two kinds of exponentials for real smooth functions compactly supported in $I$.

This is the tensor product of two ordinary chiral $U(1)$ current nets, one with the circle orientation reversed. In fact the two fields
\[
 J_\pm(f)=2^{-1/2}\big(Q(f)\pm\Pi(f)/(2\pi)\big)                  \tag{33}
\]
commute with each other, have vacuum variances $\sum_{p>0}p|f_p|^2$, and commutators $\mp i\int f'g/(2\pi)$ within a chirality. The mixed covariance vanishes. These calculations use the elementary oscillator representation above. The vacuum is Gaussian for the linear observables, so the vacuum expectations of all Weyl words agree with the two independent Fock currents in the normalization of [BT, Lemmas 3.1 and 3.3, Section 3, and Proposition 3.8]. This gives the unitary identification by taking spans of words on the vacua, which are dense by the coordinate model and the current Fock construction. The time evolution translates the two currents in opposite directions at speed one by the oscillator formula. In particular the algebras for separated arcs commute for a nonempty interval of relative times.

We use two facts about the ordinary current net. The vacuum is cyclic for any nonempty open arc and the algebra for its complementary open arc has commutant equal to the interval algebra. These are [LX, Theorems 2.3 and 2.6] for the local Möbius net, with trivial grading. The current identification as such a net and as the gauge fixed point of the complex chiral fermion is [BT, Proposition 3.8]. To verify the hypotheses for the tensor product, fix $I$ and rotate the second circle to carry the reflected image of $I$ to $I$. This also matches the complementary intervals. The two algebras in question and the vacuum are thus jointly unitarily equivalent to those for the ordinary product of two currents with the same orientation, for this one complementary pair. The latter product is a local Möbius net by the diagonal action, since the rotation energies add, their zero space consists only of the product vacuum, and vacuum cyclicity follows by taking products. Thus the two theorems give the required facts for our pair as well. Only the representation on $\mathcal H_c$ is used for these facts.

See O.1–O.2 in [DUALITY.md](DUALITY.md) for a direct proof of both facts with these test spaces. One can use that proof to take the oscillator formulas themselves as the definition of the two currents.

For any sequence of contractions $A_N$ supported on arcs tending to $\bar I$, compress to magnetization zero, embed as in Section 5 and take a weak operator subsequential limit $X$ on $\mathcal H$. Such subsequences exist by separability. Then
\[
 P_0 X|_{\mathcal H_c}\in\mathcal J(I).                            \tag{34}
\]
Indeed $X$ commutes with all $V(a)$ and $T(g)$ supported compactly inside the complementary arc. Their local lattice approximants preserve magnetization and converge strongly with adjoints, so commute in the limit even for the weakly converging $A_N$. Apply this to $V(-f')$ and $T(g)$, which preserve $\mathcal H_c$, and use the stated duality. In particular if $f=1$ in a neighborhood of $\bar I$,
\[
 T(\theta f)^* X T(\theta f)
       =e^{-i\theta\Pi(1)} X e^{i\theta\Pi(1)},                     \tag{35}
\]
because $f-1$ is supported in the complement. This statement is on all of $\mathcal H$ and $\Pi(1)$ acts there by $2\pi j$.

### 6.3. Shrinking intervals and trace distance — proved

If instead the supports shrink on the unit circle to a point $x_0$, then every such $X$ satisfies
\[
 X\Omega=\langle\Omega,X\Omega\rangle\,\Omega .                    \tag{36}
\]
We give the details at the point, where loss of a constant mode would be problematic. First $X$ commutes with $T(\theta)$ for any constant $\theta$. Approximate the constant function one by smooth functions zero near $x_0$, in the norm given by its mean and the squared seminorm $\sum_{p>0}p|f_p|^2$. To verify the approximation, translate $x_0$ to zero and put
\[
 u_m(x)=\frac{\sum_{p=1}^m \cos(2\pi p x)/p}{\sum_{p=1}^m 1/p}.
\]
This equals one at zero and tends to zero in that norm since its squared seminorm is $1/(4\sum_{p=1}^m 1/p)$. For each fixed $m$, $1-u_m$ can be cut to zero in a neighborhood of zero with arbitrarily small $H^1$ error, since it vanishes at zero. The same construction, first subtracting the value at zero, applies to every smooth function. Formula (31) and the finite-mode translation representation give the required strong continuity, including the mean coordinate. Thus $X$ preserves $j$, and on $\mathcal H_c$ commutes with the full currents. Their global algebra is irreducible, directly from the finite-mode irreducibility of position and momentum and density of finite-coordinate vectors. For example, commuting with all finite-mode matrix units forces the matrix elements on vectors with vacuum tails to equal those of a scalar. This proves (36).

For even $N\ge m$ and intervals $A$ of length $a_m=o(m)$,
\[
 \|\rho_{N,A}-\rho_{m,A}\|_1\ \longrightarrow\ 0\quad(m\to\infty) .  \tag{37}
\]
To prove this take arbitrary norm-one tests $A_m$ on the intervals, at a fixed location by translation. Average the tests over global $z$ rotations, which does not change either expectation and preserves the norm bound and support. Center at $\omega_m(A_m)$ and call the result $Y_m$. It has norm at most two. Choose a smooth probability density $w$ with support in a sufficiently short fixed scaled time interval about zero, and let $Z_m=\int w(t)\alpha_t^{(m)}(Y_m)\,dt$, with generator $K_m$. Then $\|Z_m\Omega_m\|\to0$. Indeed $Z_m\Omega_m$ is a rapidly decreasing spectral multiplier of $K_m$ on $Y_m\Omega_m$. The high-energy tail is uniformly small in norm by the uniform bound on $Y_m$, and on any fixed low-energy subspace the projections go to zero by (36), centering and the finite-dimensional cluster identification. This works on every subsequence by taking further weak limits.

Replace the evolution by evolution cut inside an arc of length $\lfloor m/2\rfloor$ centered at the tests. The norm error goes to zero by (14), with the support of $w$ chosen sufficiently short. The resulting $Z_m^{\rm cut}$ is the same operator on the two rings. Apply (17) to $(Z_m^{\rm cut})^*Z_m^{\rm cut}/4$. Its expectation on $N$ tends to zero. By (14) again, on $N$ we can restore the full evolution for the same physical times $mt/v$, with error going to zero uniformly in $N\ge m$. Stationarity and Cauchy–Schwarz now give $\omega_N(A_m)-\omega_m(A_m)\to0$. Choosing the tests realizing trace duality proves (37). In particular the local thermodynamic limit exists also by this argument, since (37) includes fixed lengths.


## 7. How much information two currents carry

### 7.1. Finite probes and two elementary tools — proved

For separated open arcs $I,D$ on the unit circle, denote by $\mathcal I_c(I,D)$ the supremum of finite output mutual informations from the vacuum of $\mathcal J(I),\mathcal J(D)$. A probe in this definition is a pair of unital completely positive maps (UCP maps), from two arbitrary finite matrix algebras into the respective local algebras. The output state is evaluated on $A\otimes C$ by taking the vacuum expectation of the product of their images. This is a state by complete positivity and commutation, also seen by applying the two positive Choi matrices in commuting algebras. Finite direct sums can be probed as well by first pinching a matrix algebra into blocks.

**Approximating probes.** If a unital algebra of operators closed under adjoints generates a von Neumann algebra, a UCP map on $M_d$ into the latter can be approximated strongly on matrix units by UCP maps built from the generating algebra and continuous functional calculus. We recall details which will also apply to the lattice approximations. Complete positivity means that the Choi matrix $C=[\phi(e_{ij})]$ is positive, and unitality means $\sum_i C_{ii}=1$. Necessity follows by applying the amplified map to the positive matrix $[e_{ij}]$. Sufficiency follows by writing the entries as sums $C_{ij}=\sum_k b_{ki}^* b_{kj}$.

Approximate $\sqrt C$ strongly by uniformly bounded selfadjoint matrices of operators. For clarity, the usual density argument first approximates in the weak operator topology by algebra elements. For a finite tuple of vectors the projection onto the closure of its diagonal algebra orbit has entries in the commutant, hence the tuple acted on by any bicommutant element is in that closure. Taking selfadjoint parts gives weak density for selfadjoints and convexity gives strong density there by separation on finite vector tuples. A bounded continuous cutoff vanishing at infinity and equal to the identity on the target spectrum makes the approximations uniformly bounded. Indeed strong convergence of selfadjoints on all vectors implies strong convergence of the resolvents at $\pm i$ by the resolvent identity, then of continuous functions vanishing at infinity by uniform approximation. The same argument applies to matrix algebras. With approximate square root $B$ form
\[
 C'=B^*B+\varepsilon\,1_d\otimes 1,\quad D'=\sum_i C'_{ii},\qquad
 \widetilde C_{ij}=(D')^{-1/2} C'_{ij}(D')^{-1/2}.                  \tag{38}
\]
This always gives a UCP map. For fixed $\varepsilon>0$ all operations are strongly continuous on the indicated bounded families, since $D'\ge d\varepsilon$. Take the strong approximation and then $\varepsilon\downarrow0$. In a finite-dimensional approximating algebra all functions in the construction remain in the algebra. When replacing generators by uniformly bounded concrete operators on other spaces, one can implement the same construction at each fixed polynomial and cutoff before taking any further approximation limit.

**Cost of averaging phases.** For an ensemble of finite bipartite states $\rho_z$ of probabilities $p_z$, with mean $\bar\rho$,
\[
 \sum_z p_z I(\rho_z)-I(\bar\rho)
 \le S(\bar\rho)-\sum_z p_z S(\rho_z)=\sum_z p_z D(\rho_z\|\bar\rho).       \tag{39}
\]
This follows by subtracting the two nonnegative marginal entropy increases. When the ensemble is obtained by a common channel from unit vectors $\xi_z$, the last expression is bounded by the entropy of their mixture by (19). This includes finite restrictions of vector states in infinite dimension because the span of the finitely many input vectors is finite dimensional. The nonzero eigenvalues are those of the Gram matrix of $\sqrt{p_z}\xi_z$.

If the vectors are samples of a Lipschitz map of $[0,1]^a$, $a=1$ or $2$, into the unit sphere with constant $L_*$, this entropy is at most
\[
 C+2\log(1+L_*).                                                    \tag{40}
\]
Indeed their average squared distance from the span of the values on an $m$ by $m$ grid (or $m$ points) is at most $2L_*^2/m^2$. This bounds the sum of eigenvalues beyond the first $m^2$ by the variational principle. For the random index $i$ with probabilities the decreasing eigenvalues, summing this tail gives $\mathbb E\sqrt i\le C(1+L_*)$. Comparing to the normalized weights $e^{-\sqrt i/(1+L_*)}$ gives (40), since the sum of the weights is at most $2(1+L_*)^2$.

We will use smooth cutoffs $f$ equal to one on an arc of length $b$ and zero outside a slightly larger arc, with transition widths comparable to $r$ on the two sides, $0<r\lesssim b$. Uniformly when the enlargement fits in the circle they can be chosen with
\[
 \sum_{p>0}p |f_p|^2\le C(1+\log(1+b/r)).                         \tag{41}
\]
Take fixed smooth rescaled transitions. The $L^1$ norms of $f,f',f''$ are $O(b+r),O(1),O(1/r)$. Sum the squares of the resulting bounds $\min(C(b+r),C/p,C/(rp^2))$ with weight $p$. This form of the estimate is independent of the entire circle size relative to the first arc.

### 7.2. Comparison to complex fermions — proved

Write $a<b<c<d<a+1$ for successive endpoints of $I,D$ in circle coordinates, $s(z)=|\sin(\pi z)|$, and
\[
 \mathcal L(I,D)=\frac16\log\frac{s(c-a)s(d-b)}{s(d-a)s(c-b)} .      \tag{42}
\]
For one chiral complex fermion this is the two-interval mutual information in [LX, Definition 3.17, Theorem 3.18, $r=1$ there], by the Cayley change of variable or Möbius invariance. In particular it is the limit of the finite CAR (canonical anticommutation relations) mutual informations for increasing dense finite test spaces on the two arcs, by [LX, Theorem 2.2(2), Lemma 3.1 and Proposition 3.4]. Concretely the fermion of [LX, Section 3.1] uses the Hardy projection on $L^2(S^1,\mathbb C)$, the complex fermion in [BT, Section 3.2]. Interchanging the conventions for occupied and empty modes does not change the formula. We use the positive relative entropy convention of [LX, (4) and Theorem 3.18]. Appendix B gives a direct proof for the finite-test exhaustion in exactly the required form.

Suppose the gaps have sizes comparable to $r$ and $I$ has length $b_0\gtrsim r$. Put
$h(z)=1+\log(1+\log(1+z))$. Then
\[
 2\mathcal L(I,D)-C h(b_0/r)\le \mathcal I_c(I,D)\le 2\mathcal L(I,D).  \tag{43}
\]
Here and below the constants are uniform for fixed bounds on the indicated comparisons of lengths.

We give details of this step to address both the grading and the possibly infinite index of a fixed-point inclusion. Take finite-dimensional complex test spaces supported in the respective arcs. Order the fermion modes of the first arc before the second. In the tensor description of the exterior space, an odd operator of the second carries the parity of the first as a string. The vacuum and both marginals are even. Thus the tensor-product marginals agree with the CAR marginals, because odd expectations vanish on both descriptions and even operators have no string. The ordinary matrix mutual information is precisely the finite graded relative entropy in the cited result. Gauge-invariant local operators are even and use the ordinary tensor product throughout.

For the upper bound in (43), [BT, Proposition 3.8] identifies each current algebra on the charge-zero Hilbert space with the restriction of the gauge fixed local fermion algebra. Its finite-mode fixed algebras generate it. Indeed polynomials in finitely many local fermions generate the full algebra, one may take bounded strong-star approximants by the density argument above, and their gauge averages still lie in the finite-mode algebras and converge strongly by bounded convergence. Restrict to the invariant subspace. For two chiralities take products of the two finite fixed algebras. By (38), all probes are approximable there. In applying (38) one can perform the polynomial and normalization steps before restriction to charge zero. Each operator in the finite fixed algebra preserves that subspace, so restriction respects all the indicated operations. The resulting maps on the full finite CAR spaces are themselves UCP. At each finite stage data processing bounds their information by the sum for the two finite complex fermions, at most $2\mathcal L$ by [LX, Theorem 2.2(4)]. Ordinary entropy continuity on the fixed output matrices proves the upper bound.

For the reverse bound take the same finite CAR spaces for one chirality, and average just the first arc over charge rotations. Finitely many equally spaced phases more numerous than the dimension of its one-particle test space implement exact dephasing in its particle number. The finite restriction is globally gauge invariant, so after the average it is block diagonal for the two local numbers separately. Its ordinary information equals that accessible on the two finite fixed algebras, by block pinching. Such a restriction is a probe of the current net by [BT, Proposition 3.8]. Indeed the matrix of this state can be recovered by taking the expectation of the corresponding fixed blocks, killing off-block entries.

The average can be performed on the full fermion vacuum by the unitaries $e^{2\pi i\theta J(f)}$, $0\le\theta\le1$, where $J$ is the chiral current and $f$ equals one on the first arc, zero on the second, as in (41). This follows from [BT, Lemmas 3.1–3.3, Theorem 3.4 and the selfadjointness discussion following it]. In detail the commutator with a fermion smeared with $g$ is the fermion smeared with $\pm fg$ on the finite-energy core. This bounded commutator extends to the domain by closedness. For smooth $g$ supported on either arc it exponentiates by differentiation to the required scalar action. Extend to $L^2$ functions by the CAR norm bound. The squared vacuum norm of $J(f)$ is $\sum_{p>0}p|f_p|^2$ by the mode commutator and vacuum annihilation in [BT, Section 3.3, Lemma 3.1]. Consequently the vector curve has Lipschitz constant at most $C\sqrt{1+\log(1+b_0/r)}$. All rotated finite states have the original information. Equations (39)–(41) give a loss at most $C h(b_0/r)$ independent of the finite spaces. Let them exhaust the intervals and take the two independent chiralities. This proves (43).


For a check independent of the fermion-net identification in [BT], use O.3–O.4. In particular O.4 proves approximation of each current group by finite gauge-invariant local fermion operators, and the reverse inclusion needed for the averaged state follows from (O2)–(O3). Monotonicity under increasing finite test spaces follows also from the determinant inequality in Appendix B.

## 8. Returning to lattice mutual information

We prove the following statement for two arcs whose limiting fractions are fixed and positive. The limits take $N\to\infty$, with the lattice endpoints divided by $N$ tending to the indicated endpoints. Take arcs $B,D$ with both complementary gaps of length $r$ and $B$ of length $b\ge r$. In this section $b,r$ are fractions, not numbers of sites. Write $B_N,D_N$ for the lattice arcs. Let $\widehat B,\widehat D$ be obtained by increasing the two arcs by $r/4$ at each end. Then
\[
\begin{split}
 \liminf_N I_N(B_N:D_N)&\ge 2\mathcal L(B,D)-C h(b/r),\\
 \limsup_N I_N(B_N:D_N)&\le 2\mathcal L(\widehat B,\widehat D)+C h(b/r).
\end{split}                                                        \tag{44}
\]
The displayed $C$ is absolute. Intermediate estimates which are taken to zero before using (44) may depend on the fixed geometry.

### 8.1. Lower bound — proved

Any pair of finite probes on the current algebras can be approximated on the lattice. To check this for one probe, use (38) with the algebra of polynomials in the Weyl unitaries $V(-f')$ and $T(g)$ supported compactly in the limiting arc. For each fixed approximating expression substitute the magnetization-preserving lattice unitaries of Sections 5 and 6, with the cuts still inside the arc. Use the same adjoints, fixed continuous cutoffs and normalization (38). On the zero-magnetization subspaces all the operations converge strongly with adjoints by (30) and (32). This assertion on the varying spaces uses the embedded projections as the units, which converge strongly to $1$. In the limit the generators preserve $j=0$, so that their restriction there gives exactly the approximating expression. In particular every fixed choice of the two expressions gives convergence of all output matrix elements, including joint ones, by strong convergence on both sides. The concrete maps are UCP on the entire lattice algebras by (38), irrespective of how they act at high energy. Finite-dimensional continuity and data processing give $\liminf I_N\ge\mathcal I_c(B,D)$. Apply (43).

### 8.2. Maps from the lattice into a slightly enlarged current algebra — proved

We will need the following construction. If $\bar I\subset J$ are proper arcs, there is a normal UCP map
\[
 \mathcal R:\mathcal B(\mathcal H_c)\longrightarrow\mathcal J(J)
 \quad\text{fixing }\mathcal J(I)\text{ pointwise}.                 \tag{45}
\]
Here is a direct proof. Set $K'=J^{\rm comp}$, the open complementary arc. The vacuum expectation of $XY$, $X\in\mathcal J(I),Y\in\mathcal J(K')$, is represented on $X\otimes Y$ by a trace-class $T$ by Section 3.2. Indeed the generator on $\mathcal H_c$ has (11) by (5),(11), and there is exact commutation over a time interval by (33). For a finite sum $Z=\sum_i X_i\otimes Y_i$ write $\pi(Z)=\sum_i X_iY_i$. Then
\[
 \|\pi(Z)\Omega\|^2=\operatorname{Tr}((\Re T)Z^*Z)
                \le\operatorname{Tr}(|\Re T| Z^*Z).
\]
Purify $|\Re T|$ to a vector $\zeta$ on $\mathcal H_c\otimes\mathcal H_c\otimes\ell^2$, suppressing the identity on the last factor. The map $Z\zeta\mapsto\pi(Z)\Omega$ is a well-defined contraction, extends by continuity and then by zero on the orthogonal complement, and intertwines $X\otimes Y$ with $XY$. Indeed the indicated closed span is reducing. Its range is dense by vacuum cyclicity for $I$. The partial isometry in its polar decomposition is thus a coisometry and still intertwines, since the absolute value commutes with the source representation. Its adjoint $W$ is an isometry satisfying $(X\otimes Y\otimes1)W=WXY$. Now take
$\mathcal R(Z)=W^*(Z\otimes1\otimes1)W$. It fixes $\mathcal J(I)$ and its range commutes with $\mathcal J(K')$, giving (45) by duality. This formula also shows directly that it is continuous on bounded sets for weak operator convergence.

For any lattice arc tending to $I$, compress its observables to lattice magnetization zero, embed and compress further to $\mathcal H_c$. Make this a UCP map on $\mathcal H_c$ by filling the orthogonal complement of the embedded lattice space by the scalar ground expectation before the last compression. More explicitly, if $\iota_N$ denotes the isometry of Section 5, and $A^{(0)}$ the magnetization-zero compression, the map is
\[
 A\mapsto P_0\big(\iota_N A^{(0)}\iota_N^*
            +\omega_N(A)(1-\iota_N\iota_N^*)\big)|_{\mathcal H_c}.
\]
Postcompose with (45). Denote the resulting UCP map by $\Gamma_N$. If a bounded sequence of observables has weak operator limit $X$ in the sense of (34), then
\[
 \Gamma_N(A_N)\ \longrightarrow\ X_{00}:=P_0 X|_{\mathcal H_c}
 \quad\text{weakly}.                                                \tag{46}
\]
This follows since the filling term tends weakly to zero, and (34) puts the limit in the fixed algebra. No uniform operator-norm approximation on the lattice unit ball is asserted.

### 8.3. Two rotations and their cost — proved

Enlarge $B$ by $r/8$ at each end to get $B'$, and by $r/2$ to get $B''$. Use corresponding lattice arcs up to rounding. Choose smooth real cutoffs $f,g$ as in (41), with $f=1$ on a neighborhood of $\overline{B'}$ and supported compactly inside $B''$, and $g=1$ on a neighborhood of $\overline{B''}$ and zero on a neighborhood of $\bar D$. We use the following two families.

* $R_{y,N}=\exp(2\pi i y\sum_x g(x/N)S_x^z)$. It acts on $B''_N$ by a constant phase rotation and trivially on $D_N$. On sector zero it converges strongly for each fixed $y$ to $\exp(-2\pi i y Q(g))$ by (26).
* $W_{x,N}$ is the lattice approximation to $T(x f)$ from (32), with the Hamiltonian cut at the ends of $B''_N$. It is supported in $B''_N$ and preserves its magnetization. After scalar phase adjustment it converges strongly with adjoints on sector zero to $T(x f)$.

For a positive integer $M$, use the uniform independent samples $x,y\in\{0,1/M,\ldots,(M-1)/M\}$. Form the ensemble of vectors
\[
 W_{x,N} R_{y,N}\Omega_N ,
\]
and denote by $\sigma_N$ the averaged restriction to $B'_N,D_N$. We take $M=M_N\to\infty$ sufficiently slowly, as detailed below. The restriction is a pair of local channels on the original state on $B''_N,D_N$, since the constant rotation on $B''_N$ can be used in place of $R_{y,N}$ there. Thus (15), (20) and the truncation estimate in Section 3.2 apply with constants depending on the fixed geometry.

There are two bounds to check. First, the cost of forgetting the labels is at most $C h(b/r)+o(1)$ in (39). For fixed $M$ the Gram matrix converges to that of the corresponding samples of
\[
 (x,y)\ \longmapsto\ T(x f)\exp(-2\pi i y Q(g))\Omega .
\]
These two unitaries commute since $g'=0$ on the support of $f$. By (31),(41) the Lipschitz constant of the map is at most $C\sqrt{1+\log(1+b/r)}$. Apply (40) and take $M$ slowly enough that the entropy error is $o(1)$.

Second, when the labels are supplied, each branch on $B'_N,D_N$ can recover the original state on $B_N,D_N$ up to trace error tending uniformly to zero. For the inverse of $W_{x,N}$ on the first side, use the adjoint of the same expression with the time-zero on-site rotations restricted to $B'_N$ and evolution cut at the ends of $B'_N$. Undo the constant $z$ rotation as well and discard the added sites. To justify this in operator norm on tests on $B_N$, the forward conjugation by $W_{x,N}$ consists of two on-site conjugations and two evolutions of opposite times $o(N)$ in physical units. For the first evolution in the order applied to the test, replace both candidate evolutions by the one on an intermediate arc strictly between $B$ and $B'$. The errors are $O(e^{-cN})$ by (14), and the next on-site conjugations agree there. The last evolutions now agree up to $O(e^{-cN})$ by (14) at the larger cuts. The same reasoning works for the inverse. The exponent $c$ can be chosen larger than $5$ by taking $\mu$ large and then $N$ large, since all the times divided by $N$ tend to zero. Thus on joint tests the matrix-unit expansion as in Section 3.2 gives trace error $o(1)$. This argument does not require $W_{x,N}$ to factorize across the ends of $B'_N$. The one-sided continuity following (20) for the original separated state and data processing imply the required lower bound on every branch information. Together with (39) we obtain
\[
 I_N(B_N:D_N)\le I(\sigma_N)+C h(b/r)+o(1).                         \tag{47}
\]

Choose the diagonal sequence explicitly in the sense of limits. For each fixed $M$ choose the times in (32) tending to zero so that the strong convergences, also for adjoints, hold for that finite grid. Increase $M$ by steps, with thresholds so large that the following hold for all $N$ in step $M$. The scaled times are below $1/M$, Gram entropy differs from its limiting grid value by less than $1/M$, and the errors for the $W_{x,N}$ and their adjoints on the first $M$ elements of a fixed countable dense set are below $1/M$ uniformly in the grid. Phase choices are immaterial to Gram entropy. This is possible by the fixed-grid assertions. By boundedness the strong approximation is then uniform on the grids on any fixed vector. These choices do not depend on test observables.

### 8.4. The upper bound, including changing probes — proved

Use (46) on $B'_N,D_N$, with target arcs $\widehat B,\widehat D$. Call the maps $\Gamma_N^1,\Gamma_N^2$ and let $\sigma_N^c$ be the finite state
\[
 \sigma_N^c(A\otimes C)=
 \langle\Omega,\Gamma_N^1(A)\Gamma_N^2(C)\Omega\rangle .
\]
We show
\[
 \|\sigma_N-\sigma_N^c\|_1\longrightarrow0.                          \tag{48}
\]
Consider arbitrary contractions $A_N,C_N$ on $B'_N,D_N$. Pass to a subsequence with weak limits of the zero-sector compressions $X,Y$ on $\mathcal H$. For the tests of $\sigma_N$, the effective first observable is
\[
 A'_N=M_N^{-2}\sum_{x,y} R_{y,N}^* W_{x,N}^* A_N W_{x,N} R_{y,N},
\]
supported on $B''_N$. Since $W_{x,N}$ preserves magnetization and $R_{y,N}$ acts with constant parameter there, $A'_N$ connects the ground vector only to magnetization sectors divisible by $M_N$. Every bounded energy window therefore sees only $k=0$, by (5),(7),(8).

On that sector the $y$ rotation drops out of the matrix elements. The weak limit of $A'_N$ is
\[
 \int_0^1 T(x f)^* X T(x f)\,dx
 =\int_0^1 e^{-ix\Pi(1)}X e^{ix\Pi(1)}\,dx=\sum_j P_j X P_j .          \tag{49}
\]
Indeed the strong approximations in Section 8.3 hold uniformly on the grids, and bounded weak convergence is uniform in matrix elements between vectors in compact sets, here continuous images of $[0,1]$. This gives the Riemann sum limit. The second equality uses (35), and the last uses the integer spectrum of $\Pi(1)/(2\pi)$.

Apply (16) to $A'_N,C_N$ with the separation of $B''_N,D_N$. At any fixed energy cutoff outside the limit spectrum, the finite sum converges by (49), weak convergence on the second side and (30). More explicitly, the low cluster projections match and $p(K_N)$ on each tends in norm to the scalar $p$ at that energy. Both orders of the product are covered. In the limit the intermediate states contributing to either order have $k=j=0$ since one matrix element joins the ground state through (49). The tail vanishes uniformly as the cutoff increases. The answer is therefore the continuum expression (16) on $\mathcal H_c$ for $X_{00},Y_{00}$, which by (34) have separated supports. We may take the filter time support small enough for both the lattice estimate and the exact continuum commutation. Thus the resulting number is
$\langle\Omega,X_{00}Y_{00}\Omega\rangle$.

This last number is also the limit for $\sigma_N^c$, by applying (16) in the continuum to the two images, using (46) and first truncating at fixed energy. This use of (16) is important because products of weakly convergent operators do not generally converge weakly. The argument on arbitrary subsequences proves uniform convergence on product tests, by contradiction. For $\sigma_N^c$ the truncated expansion in Section 3.2 applies after composition with the maps since they are contractions, and for $\sigma_N$ it holds by Section 8.3. Section 4.3 gives (48).

Finally (20) and (48) give $I(\sigma_N)\le I(\sigma_N^c)+o(1)$, and $I(\sigma_N^c)\le\mathcal I_c(\widehat B,\widehat D)$ by definition. Apply (43) and (47) to conclude (44).


## 9. Circumference comparison and conclusion — proved

Return to integer lengths $n,r$. Fix $q\ge1$ and take $n,r\to\infty$ with $n\ge r$, $n/r\to q$ and $N\ge2(n+2r)$. Then
\[
 \limsup\left|I_N(B:D)-\frac23\log q\right|\le C h(q)             \tag{50}
\]
with an absolute $C$. First pass to a subsequence where $n/N$ tends to a strictly positive $b$ and $r/N$ tends to $r_0=b/q$. For the lower term of (44),
\[
 2\mathcal L(B,D)=\frac23\log
       \frac{\sin(\pi(b+r_0))}{\sin(\pi r_0)}.
\]
For the upper term the numerator is unchanged and $r_0$ in the denominator becomes $r_0/2$. Since $b+2r_0\le1/2$, each expression differs from $(2/3)\log q$ by an absolute bounded quantity. This proves the required estimate whenever the limiting fraction is positive, uniformly in its value.

Now suppose $n/N\to0$. For fixed $A\ge4$ take the next even integer $m$ at or above $A(n+2r)$, eventually at most $N$. The previous paragraph applies on the $m$-ring. We have
\[
 \lim_{A\to\infty}\limsup
   \|\rho_{N,G_2 B G_1}-\rho_{m,G_2 B G_1}\|_1=0.                  \tag{51}
\]
Otherwise choose a violating diagonal sequence with $A\to\infty$ and $N\ge m$, contradicting (37). The uniform continuity statement of Section 4.2 applies to both rings with constants depending on $q$ but independent of $A$. Hence (51) holds also with the absolute difference of $I(B:D)$ in place of the norm. In this step $q$ is held fixed. Taking $A\to\infty$ proves (50) in the remaining case. General sequences are covered by subsequences.

By (1), the absolute bound on the gap-pair information in Section 4.2, and (24) at most twice since $n+2r\le3n$, we get
\[
 \limsup\left|S_N(n)-S_N(r)-\tfrac13\log(n/r)\right|
             \le C_1 h(q) .                                        \tag{52}
\]
All constants in (52) are independent of $q$. For any fixed integer $q\ge2$, set $r=\lfloor n/q\rfloor$. Thus for every $n\ge n_0(q)$, uniformly for $n\le N/4$, the expression inside (52) is at most $C_1h(q)+1$. We can take $n_0(q)\ge q$. Iterate $n\mapsto\lfloor n/q\rfloor$ from $\ell\le N/4$ down to the first length below $n_0(q)$. The logarithms telescope exactly and there are at most $1+\log\ell/\log q$ steps. The bounded-length remainder is uniformly bounded by the dimension estimate $S_N(n)\le n\log 2$. For $N/4<\ell\le N/2$ start instead at $\lfloor N/4\rfloor$, using (24) at most twice and a bounded change in the logarithm. It follows that
\[
 \limsup_{\ell\to\infty}\sup_{\substack{N\ {\rm even}\\N\ge2\ell}}
 \left|\frac{S_N(\ell)}{\log\ell}-\frac13\right|
       \le\frac{C_1 h(q)+1}{\log q}.
\]
Taking $q\to\infty$ gives zero. In particular both iterated limits in the question equal $1/3$. The proof also gives the uniform leading term with $\log[(N/\pi)\sin(\pi\ell/N)]$ replacing $\log\ell$, since the arguments differ by a factor between $2/\pi$ and $1$. This last statement is about a relative $o(1)$ error, and a bounded additive remainder is proved by the further arguments ending in L or P.



## 10. Exact asymptotics of differences, slopes and the finite-size correction

### 10.1. A strengthening — proved

Set $s(x)=|\sin\pi x|$ as in (42). The following more precise statement holds uniformly over even rings. For $r,n\le N/2$ tending to infinity with $n/r$ in any fixed compact subset of $(0,\infty)$,
\[
 S_N(n)-S_N(r)=\frac13\log\frac{s(n/N)}{s(r/N)}+o(1).               \tag{53}
\]
Even the first differences satisfy, uniformly for $1\le n\le N/2$ as $n\to\infty$,
\[
 n\big(S_N(n)-S_N(n-1)\big)=
     \frac{\pi n}{3N}\cot(\pi n/N)+o(1).                            \tag{54}
\]
For instance, in the thermodynamic limit $n(S(n)-S(n-1))\to 1/3$. These are statements about differences. By themselves they allow a slowly varying additive correction to the entropy.

Sections 1–9 proved the requested coefficient without identifying observables which change the magnetization. For (53) we will identify the whole limiting algebra of an interval. We include the construction since assuming conformal covariance of the entropy differences at the outset would bypass a significant part of the problem. The key extra symmetry is the ordinary spin-$SU(2)$ action on the **finite** chains.

### 10.2. All magnetizations — proved

For fixed $k\in\mathbb Z$ let $\Omega_{N,k}$ be the normalized positive Perron vector of $T_N(1/2)$ at total $S^z=-k$. Its row eigenvalue relative to $\Lambda_0(1/2)$ is $1-O_k(1/N)$ by (4)–(6). By (5),(7),(8) the vector has excitation energy $\epsilon_{N,k}$ with $N\epsilon_{N,k}/v\to\pi k^2$. For all sufficiently large $N$ it is the ground vector in its sector with a gap $\ge c_k/N$ there. Indeed the first limiting level in the sector is simple, and bounded rescaled energies can only come from bounded $ND$. The vector is invariant under cyclic permutation by positivity.

In Section 5.2 use these end vectors and divide by their own row eigenvalue to the power $s$. The bound $O_{a,k}(s/N)$ on the left of (27) for a fixed smooth spatial test remains valid. Here are the details, since differentiating the bound there with a nonzero energy offset would fail.

* First consider $s=1$ and take $\alpha_j$ to be the integral of the test over the corresponding cell. Divide the test by a fixed positive constant if necessary so $\sum_j|\alpha_j|\le 2$. In the Schwarz argument for $F$ keep the original denominator $\Lambda_0(u)$ but replace the two vectors by $\Omega_{N,k}$. The derivative $L$ gains $2\epsilon_{N,k}=O_k(1/N)$, by (A4), and the remainder of $L$ is $O_a(1/N)$ as before. The estimate on $\|(R_\alpha-1)\Omega_{N,k}\|^2$ is $O_{a,k}(1/N^2)$, since we can center $Y$ in the double commutator bound with the sector gap, and its mean is $-k\sum\alpha_j/N$. Consequently the defect $1-\langle\Omega_{N,k},U_\alpha\Omega_{N,k}\rangle$ is $O_{a,k}(1/N)$. Changing to the sector denominator at $1/2$ costs at most $O_k(1/N)$. The real one-step increment $Z$ paired with these coefficients has $|Z|\le1$. Thus $Z^2\le3(1-\cos Z)$, giving $\mathbb E Z^2=O_{a,k}(1/N)$. Undoing the fixed scaling changes only the constant.
* The boundary rows form a stationary reversible Markov chain with transition matrix
$P_{ij}=T_{ij} v_j/(\lambda v_i)$, using the symmetric row on this sector with Perron data $(\lambda,v)$. The invariant probabilities are $v_i^2$. Given the boundary rows, choices of internal horizontal bits are independent between steps. Reversing one step and flipping all horizontal bits preserves the weights and negates $Z$. Equivalently the twisted matrix at $1/2$ is Hermitian for every real phase. With $b(i)$ the conditional mean of the outgoing increment given row $i$, the conditional mean of the incoming one is $-b(i)$. Hence increments $d\ge1$ steps apart have covariance $-\langle b,P^{d-1}b\rangle$ in the invariant inner product. The spectrum of $P$ is in $[-1,1]$, and
$\sum_{d=1}^{s-1}(s-d)u^{d-1}\ge0$ on that interval, by pairing consecutive terms when $u<0$. The second moment of the sum of $s$ increments is therefore at most $s\mathbb E Z^2$ as claimed.

Use [P, Theorem 7(a),(b)] at spatial period $2k$. In (28) add $kx$ in the height $q$ on the cover. The two-time calculation of Sections 5.2–5.4 goes through in this sector using $\Omega_{N,k}$ and the sector normalization. In particular the trace errors there use the trace restricted to $k$, with its Perron eigenvalue divided out. Their vanishing as $T\to\infty$ follows from (6) restricted to $k$ with the factor $e^{-\pi k^2 T}$ removed. The row observables can be taken with smooth functions $a$ supported in any bounded part of the cover, of integral in $2\pi\mathbb Z$. For the time increment estimate just periodize $a$. Integrating against $q$ on the cover adds to the periodic fluctuation pairing only the deterministic contribution $k\int x a(x)\,dx$. The same is true for the torus height after subtracting the linear drift as in [P, (1.16)]. A step at the coordinate seam adds the spatial period, which is taken into account on the cover. When $a$ is supported in a lift of an arc, the parity construction in Section 5.1 is now a **single** local lattice operator, valid on all sectors, since any initial height of the right parity gives the same exponential. In computations with test functions one may take products, which amounts to addition on the cover. They span a dense set on each limiting vacuum, as in Section 5.4. Indeed arbitrary smooth periodic tests are periodizations of smooth compactly supported tests, by a smooth partition of unity on the circle.

The resulting isometries of Section 5.4, one for each sector, embed the full lattice spaces into
\[
 \mathscr H=\bigoplus_{k\in\mathbb Z}\mathcal H^{(k)},\qquad
 \mathcal H^{(k)}=L^2(\mu_k),\qquad
 q(x)=kx+\beta+\sum_{p\ne0}q_p e^{2\pi i p x}.                     \tag{55}
\]
Here $\mu_k$ denotes the law in (55), with the variables of Section 5.3. The function $q$ is a random distribution with $q(x+1)=q(x)+k$, modulo one additive integer. Use $\mathcal H^{(0)}=\mathcal H$ of Sections 5–6 and the vacuum $\Omega$ there. Write $\mathscr K$ for the generator $K+\pi k^2$ in each copy. The isometries agree with (30) on sector zero and give (30) on the full space with the generator $\mathscr K$, the multiplier $V(a)$ now using (55). All spectral subspaces for fixed bounded windows with endpoints off the spectrum match eventually. For this assertion, (5) and the absence of escaping sectors are essential. Strong convergence follows first on vectors supported on finitely many sectors and then by boundedness. For the local translations $T(g)$ of (32), the slope scalar in $V$ and the constant in $\mathscr K$ cancel. Thus the same formula and phases work in all sectors. By diagonal choice one gets local strong convergence with adjoints on $\mathscr H$ for these operators too.

### 10.3. Duality in the fixed algebra — proved

For an open proper arc $I$ with nonempty complementary open arc $I'$ put
\[
 \mathcal B(I)=\{V(a),\,T(g)\}^{\prime\prime}\quad\text{on }\mathscr H .             \tag{56}
\]
The supports here are compact in $I$, on a lift of $I$ for $a$, with $\int a\in2\pi\mathbb Z$. For $g$ use a smooth real periodic function. A different integer lift of the support of $a$ gives the same operator, by integrality. The double prime means the generated von Neumann algebra. These local algebras commute at separation by the translation formula. They preserve $k$. Denote their restrictions to $\mathcal H^{(0)}$ by $\mathcal B_0(I)$.

We record three properties.

1. Restriction of $\mathcal B(I)$ to *any* $k$ gives a faithful normal copy of $\mathcal B_0(I)$. In the coordinates $\beta,(q_p)$ of (55) the only change of the generators is the scalar $e^{ik\int xa}$ on $V(a)$. Choose a smooth periodic function agreeing with $kx$ on the chosen lift of $\bar I$. Conjugation by a translation with this function implements that change, since translations commute. Thus a direct sum of fixed unitaries converts the generators into identical copies on all summands. The generated algebra consists of the identical copies in those coordinates. The same argument on $\mathcal H^{(0)}$ shows that the algebra generated by $V(-f')$ and $T(g)$ with $f,g$ supported in $I$ is a faithful repetition of $\mathcal J(I)$ of Section 6 on the different $j$ sectors. Indeed $T(g)$ differs there by the factor $e^{2\pi i j\int g}$. This can be implemented by a multiplier $V(a_0)$ or its adjoint with $\int a_0=0$ and $a_0=2\pi j$ on $I$, extending smoothly with compensating integral outside. This implementation concerns equivalence of representations and need not be localized.
2. On $\mathcal H^{(0)}$ the vacuum is cyclic for $\mathcal B_0(I)$ and
\[
 \mathcal B_0(I')'=\mathcal B_0(I).                                 \tag{57}
\]
In fact the two currents generate a dense subspace from $\Omega$ in the $j=0$ summand by Section 6.2. Applying $V(a)$ of integral $2\pi d$ gives the $j=d$ summand, proving cyclicity. For duality, rotations $e^{itj}$ normalize every interval algebra. An operator commuting with $\mathcal B_0(I')$ can be separated into its Fourier components under these rotations. A component $X_d$ maps each $j$ to $j+d$ and is still in the commutant. Multiplying on the left by $V(a)^*$ of charge $d$ from $I$ reduces to a $j$-preserving element of that commutant. Its restriction to $j=0$ belongs to $\mathcal J(I)$ by current duality. Lift this element to the repeated current algebra in part 1. The two operators agree on the vacuum and commute with $\mathcal B_0(I')$, so are equal by cyclicity. This gives $X_d\in\mathcal B_0(I)$. Fourier components suffice here and below. Their Fejér sums converge strongly by integrating the strongly continuous conjugations against the positive unit-mass kernels $m^{-1}|\sum_{l=0}^{m-1}e^{ilt}|^2$ with measure $dt/(2\pi)$, whose mass outside every neighborhood of zero tends to zero.
3. Each $\mathcal B_0(I)$ is a factor, i.e. has scalar center. Indeed $\mathcal B_0(I)$ and $\mathcal B_0(I')$ together act irreducibly. The cutoff argument of Section 6.3 works at both endpoints at once. For detail, take smooth functions $\chi$ supported in disjoint neighborhoods of the two endpoints and equal to one nearby. For each $\chi f$ use $\chi f-f(x_0)\chi u_m(\cdot-x_0)$ and cut near the point as there. Multiplication by a fixed smooth function is bounded for the mean plus $H^{1/2}$ norm, by convolution of Fourier coefficients and $\sqrt{1+|n+p|}\le\sqrt{1+|n|}\sqrt{1+|p|}$. Split the resulting smooth functions supported away from the endpoints into their two arc pieces. It follows that all $V(-f')$ and $T(g)$ belong to the joint algebra on $\mathcal H^{(0)}$. This uses (31) and strong continuity on each $j$, including continuity of the mean of $g$. The oscillator algebra acts irreducibly on each $j$ and the translations $T(\theta\mathbf 1)$, $\theta\in\mathbb R$, separate the $j$ sectors. A local $V$ of charge one joins them. This proves the assertion since the two interval algebras commute.


### 10.4. Recovering operators that change the magnetization — proved

Start on an arbitrary sequence of even sizes going to infinity, with the embeddings of (55). Pass to a subsequence on which the global spin rotations, conjugated by $G$ as for the Hamiltonian, converge strongly, also for adjoints. To justify this, each fixed low spectral cluster of $K_N$ is invariant and of bounded dimension. The total spins in it are integers, since the ring has an even number of spin-$1/2$ sites, and they are bounded by the largest absolute weight $|k|$ in the cluster. Every irreducible spin-$l$ multiplet has weights $-l,\ldots,l$, each occurring once. These elementary representation facts follow by applying the lowering operator to a highest weight $l$, with squared coefficients $(l+m)(l-m+1)$ at weight $m$, then repeating on the invariant orthogonal complement. The signs of $m$ and $k$ are opposite. Thus there are finitely many possible direct sums on a fixed cluster, and the basis-change unitaries are in a compact group. Extract on successive clusters and use density. This gives a unitary action on $\mathscr H$ fixing $\Omega$, with $z$ rotations given up to sign convention by $e^{itk}$. In particular the orbits of $\mathcal H^{(0)}$ span a dense subspace, since **every** occurring multiplet contains weight zero.

Let $\mathcal A(I)$ be generated by the strong limits, with convergence also of adjoints, of uniformly bounded sequences of operators localized on lattice sites in a fixed compact subarc of $I$. These sequences are on the extracted subsequence, and the compact subarc may vary among generators. The interval algebras are isotone and local, since disjoint supports commute at each sufficiently large size. By (55) they contain $\mathcal B(I)$. The limiting spin rotations normalize $\mathcal A(I)$ since they act by on-site conjugations on the lattice. By cyclicity in part 2 of Section 10.3 and the orbit statement, $\Omega$ is cyclic for every $\mathcal A(I)$ on $\mathscr H$.

Call an operator neutral here if it preserves $k$. The neutral parts of both $\mathcal A(I)$ and $\mathcal A(I')'$ equal $\mathcal B(I)$. For a neutral $X\in\mathcal A(I')'$ the restriction to $\mathcal H^{(0)}$ belongs to $\mathcal B_0(I)$ by (57). Lift by part 1 of Section 10.3. This gives an operator in $\mathcal B(I)$ agreeing with $X$ on $\Omega$ and commuting with $\mathcal A(I')$. Cyclicity gives equality. The reverse inclusions hold by locality and (56).

We give the rest of the identification explicitly. Let $h$ be a real smooth function on the cover with $h(x+1)=h(x)+1$, constant with integer values off a compact subarc of $I$ and its translates. More precisely it makes its transition by one inside a lift of that subarc and repeats with the stated period increment. Let $S_h$ carry the $k$ sector to $k+1$ by translating the configurations $q\mapsto q+h$. Throughout this section a nonsingular change of variables $\xi$ of the measure $\mu=\sum_k\mu_k$ is represented by
\[
 (U_\xi w)(q)=
 \sqrt{\frac{d(\xi_*\mu)}{d\mu}(q)}\, w(\xi^{-1}q).                 \tag{58}
\]
This convention gives $T(g)$ for translation by $-g$ and $S_h$ for translation by $h$. These transformations are nonsingular. After allowing for the change in slope only a smooth periodic translation remains, namely $h(x)-x$ in the second case. In real orthonormal Gaussian coordinates of variances $v_i$ a shift $a_i$ here has $\sum_i a_i^2/v_i<\infty$. The finite-coordinate densities are products of $\exp(a_i q_i/v_i-a_i^2/(2v_i))$. They are Cauchy in $L^2$ by independence and the summability, and their limit gives the shifted measure by integration on cylinders. The inverse shift works as well. Translation of the uniform mean costs no density. Thus (58) agrees with the finite-mode prescription and gives exact composition by the chain rule, without additional phase factors.

The operator $S_h$ normalizes $\mathcal B(I)$ and commutes with $\mathcal B(I')$. Indeed the translations commute, and $S_h^* V(a) S_h=e^{i\int ha} V(a)$, with the factor one on the complementary arc. We will show that $S_h$ is in $\mathcal A(I)$ up to phases depending only on $k$.

Let $\mathcal X(I)$ consist of the elements $X\in\mathcal A(I)$ which increase $k$ by one, allowing the zero action. The vectors $X\Omega$ are dense in $\mathcal H^{(1)}$, by cyclicity and taking Fourier components for $e^{itk}$. The operator $S_h^*X$ preserves $k$ and commutes with $\mathcal B(I')$. By the sector version of (57) proved in the next paragraph it is given on each $k$ by the restriction of a unique element $b_k(X)$ of $\mathcal B(I)$.

**Compatibility at the two ends.** Write $\rho_k$ for the restriction representation on the $k$ copy. Its current part has a scalar shift in $Q(f)$ by $k\int f$ and in $T(g)$ by $2\pi j\int g$ on a fixed $j$ copy. At $k,j$ fixed the current algebras in complementary arcs obey duality on the oscillator copy because their generating unitaries agree up to scalars with those of the two ordinary currents. For the full $\rho_k(\mathcal B(I'))'$ repeat the proof of (57) using $j$ rotations in this $k$ copy. The multiplier $V(a)$ of charge $d$ in $I$ still shifts $j$ by $d$ and commutes with $\rho_k(\mathcal B(I'))$. The current representation in $I$ is still a faithful repetition from $j=0$ by part 1, since the new $k$ factors are independent of $j$. The vector $1$ on this $k$ copy is cyclic for the complementary algebra by the same current and $V$ argument. This proves
$\rho_k(\mathcal B(I'))'=\rho_k(\mathcal B(I))$ without requiring a single smooth function to equal $kx$ on the entire circle.

For $X,Y\in\mathcal X(I)$, the operator $X^*Y$ belongs to the neutral part of $\mathcal A(I)$, so
\[
 b_k(X)^* b_k(Y)= b_0(X)^* b_0(Y)\quad\text{in }\mathcal B(I).      \tag{59}
\]
This follows by restricting to each $k$ and using faithfulness there. Identify $\mathcal B(I)$ with its copy on $\mathcal H^{(0)}$. By (59) the rule
$b_0(X)\xi\mapsto b_k(X)\xi$ extends linearly to an isometry $D_k$ on $\mathcal H^{(0)}$, since the $b_0(X)\Omega=S_h^*X\Omega$ are dense there. It commutes with $\mathcal B_0(I)'$ by moving an operator from this commutant through both $b$'s. It also commutes with $\mathcal B_0(I)$. Indeed for $b\in\mathcal B(I)$,
\[
 b_k((S_h b S_h^*)X)=b\,b_k(X)
\]
and $(S_h b S_h^*)X\in\mathcal X(I)$ since $S_h b S_h^*\in\mathcal B(I)$. This proves commutation on the spanning vectors. By the factor property, $D_k$ is a scalar $d_k$ of modulus one, with $d_0=1$.

Write $D$ for the scalar $d_k$ on each $k$ sector. We have proved $X=S_h D b_0(X)$. Moreover $S_h D$ itself belongs to $\mathcal A(I)$. To see this, the positive operators $b_0(X)b_0(X)^*$ have joint support one in $\mathcal B(I)$, by the spanning assertion at $k=0$ and the identical copies. For their finite sums $B$, $S_h D B$ is in $\mathcal A(I)$ by summing $X b_0(X)^*$. Multiply by $(B+\varepsilon)^{-1}$ and let $\varepsilon\downarrow0$ to obtain $S_h D$ times the support projection of $B$. Increasing over finite subsets gives the assertion. The same argument can use a countable subset with dense span.

It follows that
\[
 \mathcal A(I')'=\mathcal A(I)=\{\mathcal B(I),S_hD\}^{\prime\prime}. \tag{60}
\]
Indeed take Fourier components for $e^{itk}$ of any element in the left side. Multiplying each by an inverse power of $S_hD$ reduces it to a neutral element in the left side, already identified with $\mathcal B(I)$. Sum by the Fejér argument in Section 10.3.

These phases can be removed simultaneously for all $I$. For nested arcs the two choices of $h$ differ by a smooth periodic function constant at a single integer off a compact subset of the larger arc. Subtracting this integer has no effect on translations. The quotient of the two $S_h$'s is therefore in the larger fixed algebra. Thus the smaller arc's $S_hD$ also gives a unitary for the larger $h$ with the same $D$, by left multiplication. The quotient with the larger arc's own such unitary is a neutral diagonal phase in the larger algebra, equal to one on $k=0$. By faithfulness it is one everywhere. So the normalized phases agree. This works for two choices in one arc as well. Any two arcs can be connected by a finite chain of inclusions in either direction, using small overlapping arcs along a path in the circle. Hence one $D$ suffices. Conjugate the identifications by phases $c_k$ with $c_0=1$, $c_{k+1}d_k\bar c_k=1$ for all $k$. They commute with $\mathscr K$ and $\mathcal B(I)$, fix $\Omega$, and turn (60) into the canonical description
\[
 \mathcal A(I)=\{\mathcal B(I), S_h\}^{\prime\prime}.                \tag{61}
\]
In particular the description is independent of the extracted subsequence.


### 10.5. Möbius covariance and convergence of mutual information — proved

The algebra (61) has an elementary covariance under the orientation-preserving Möbius group of the spatial circle. Lift such a map $\gamma$ to the line with $\gamma(x+1)=\gamma(x)+1$ and transform configurations by $\xi_\gamma q=q\circ\gamma^{-1}$. The choice of lift is immaterial. On $k=0$ this preserves the law. In fact, by the Fourier series of $-\log|2\sin\pi x|$, the covariance kernel of the periodic centered field in (55) is
\[
 -\frac{1}{4\pi^2}\log |2\sin\pi(x-y)|.
\]
One may first put a factor $r^{|p|}$ in the series and take $r\uparrow1$ on smooth tests. The identity
\[
 s(\gamma(x)-\gamma(y))=\sqrt{\gamma'(x)\gamma'(y)}\,s(x-y)
\]
follows by subtracting two values of the fractional linear function on the unit circle. Thus the transformed kernel differs by single-variable terms, which vanish on mean-zero tests in both variables. The change of the mean is absorbed by the independent uniform $\beta$. On sector $k$ there is also the smooth periodic shift $k(\gamma^{-1}(x)-x)$. Formula (58) therefore implements the transformation. It fixes $\Omega$ and takes $\mathcal A(I)$ to $\mathcal A(\gamma I)$, since multipliers transform by pushforward of their tests and the translating functions transform by composition with $\gamma^{-1}$. This includes the unit-winding translations.

These unitaries converge strongly to the identity as the group elements tend to the identity. On sector zero this follows on the dense span of the height exponentials from smooth convergence of their test functions and the Gaussian covariance. On each fixed $k$ the extra translation tends to zero in the mean and the variance norm for momenta, so the same holds there by (58), or (31) and finite-mode approximation. Use density for the direct sum.

For two separated arcs let $\mathcal I(I,D)$ be the vacuum mutual information of (61), defined by the finite probes of Section 7.1. We claim that whenever the lattice arcs converge to $I,D$ after division by $N$,
\[
 I_N(B_N:D_N)\longrightarrow\mathcal I(I,D).                         \tag{62}
\]
Here $B_N,D_N$ denote the lattice arcs approaching $I,D$. We verify this claim along the extracted subsequences used above. The answer then holds on the full sequence by (61).

The continuum version of (16) is valid for $\mathcal A(I),\mathcal A(D)$ and $\mathscr K$. For generators given by strong lattice limits, commutation at sufficiently small relative times follows directly by (14) and strong convergence of the evolutions on $\mathscr H$. The allowed time depends only on the separation. Commutation extends to the generated algebras, and the spectral count follows from (5),(11). Hence (15) and (20) hold for all pairs of output matrices, giving finiteness. Also the maps (45) exist with $\mathcal A$ in place of $\mathcal J$ by the same proof, using cyclicity and (60).

The lower bound in (62) follows as in Section 8.1 by (38) applied to the strong-limit generators defining $\mathcal A(I),\mathcal A(D)$. For the upper bound use the maps of Section 8.2 for slightly enlarged, still separated, arcs $J,E$. This time use the full embedded spaces, just filling the orthogonal complement by scalar ground expectation before (45). Any weak subsequential limit of bounded operators on $B_N$ commutes with all the strong limits defining $\mathcal A(I')$, so belongs to $\mathcal A(I)$ by (60). The same holds for $D$. The two maps therefore preserve the weak limits as in (46). For arbitrary pairs of contractions, along a weakly converging subsequence equation (16) gives convergence of the lattice product expectation to the vacuum expectation of the limiting product. Indeed in bounded windows all cluster spaces now match, the multiplier tends to the scalar at each limiting energy, and the discarded terms vanish uniformly with the cutoff. Equation (16) in the continuum gives the same limit for the probe defined by the two maps. Section 4.3 upgrades this convergence, uniform on product tests by subsequences, to trace norm, and (20) gives
$\limsup I_N(B_N:D_N)\le\mathcal I(J,E)$. The further weak subsequences here do not affect any previously constructed strong limits.

Finally $\mathcal I(J,E)\to\mathcal I(I,D)$ as $J,E$ decrease to the indicated arcs in endpoint coordinates. To see this, use two separate Möbius transformations close to the identity, carrying $J$ onto $I$ and $E$ onto $D$. For instance in real coordinates avoiding all the endpoints use increasing affine transformations matching the respective pairs. The implementing unitaries tend strongly to one. Compare any probes for $J,E$ with their transports to $I,D$. Formula (16), used in slightly larger fixed separated arcs, shows that the output matrices differ in trace norm by $o(1)$ uniformly in the probes. In a fixed energy window each vector functional on an operator changes in norm by $o(1)$ upon conjugation, by strong convergence on its two vectors. The sum of trace norms of the discarded products tends uniformly to zero as the window grows. This proves the trace estimate after composing with the contractive probes. Continuity from (20) and taking suprema in both directions give the asserted convergence. This proves (62).

### 10.6. Extracting the chord and its derivative — proved

Let $a,b,c,d>0$ with sum one be the lengths of four consecutive arcs on the circle. By (62) and covariance, the limiting mutual information of arcs one and three is a function only of
\[
 t=\log \frac{s(a)s(c)}{s(b)s(d)} .
\]
Indeed this is the logarithm of the positive ratio of alternating endpoint distances. Equality of this ratio characterizes two cyclically ordered quadruples up to an orientation-preserving Möbius map, as one sees by sending the first three points on the real projective line to $0,1,\infty$. The complementary pair has parameter $-t$. Thus the limiting difference of the informations is a function $H(t)$, with $H(0)=0$.

Interpolate $S_N$ linearly on $[0,N]$ and subtract its value at the midpoint. As functions of $x=n/N$, these differences are uniformly bounded and Lipschitz on each compact subinterval of $(0,1)$ by (24), symmetry and concavity. Indeed at distance $n$ from zero up to the midpoint the left slope in site units is at most $C/n$ by comparing with a secant ending there from distance $\lfloor n/2\rfloor$. Take any locally uniform subsequential limit $f$ on $(0,1)$. Purity as in (1), with unequal arcs allowed, gives
\[
 f(a)+f(c)-f(b)-f(d)=H(t).                                          \tag{63}
\]
Rounding the arcs to integer lengths summing to $N$ changes their fractions by $O(1/N)$, harmless by the same bounds.

For $a=c=x$, $b=d=1/2-x$, the variable $t=2\log\tan(\pi x)$ covers all real values. This shows that $H$ is locally Lipschitz. Choose $x\in(0,1/2)$ at which $f$ is differentiable and fix $a=d=x$. With $b+c=1-2x$, $t$ still covers all real values as $b$ varies from zero to $1-2x$, by continuity and the end limits. At any value where $H$ is differentiable, hold $b,c$ fixed and vary $a,d$ with opposite velocities $1,-1$ at $x$. Differentiating (63) gives
\[
 2 f'(x)=2\pi\cot(\pi x)\,H'(t).
\]
Consequently $H'$ is constant almost everywhere. Absolute continuity on compact intervals gives $H(t)=C_*t$, and the same equation for almost every $x$, symmetry and $f(1/2)=0$ give $f(x)=C_*\log s(x)$.

The constant is $1/3$. For example in (52) take $n/N\to1/4$ and $r/N\to1/(4q)$ with $q\ge2$. The limit difference is $C_*\log(s(1/4)/s(1/(4q)))$. Divide (52) by $\log q$ and send $q\to\infty$. This fixes $C_*$ on every subsequence and proves (53) for positive limiting fractions.

For vanishing fractions consider any $m\to\infty$ with $m/N\to0$ and take locally uniform subsequential limits $f_*(x)$ of $S_N(mx)-S_N(m)$ on $(0,\infty)$, again possible by (24) and concavity. For any fixed $x\ge y>0$, take $n/m\to x$, $r/m\to y$. Apply (51) to the two mutual informations in (1), using both continuity conclusions of Section 4.2. On the comparison ring of size $N'$ the limiting fractions are $x/(A(x+2y))$ and $y/(A(x+2y))$ for fixed $A\ge4$. We have already proved (53) for positive limiting fractions. Taking $A\to\infty$ gives
\[
 f_*(x)+f_*(x+2y)-2f_*(y)=\tfrac13\log\frac{x(x+2y)}{y^2}.
\]
Subtract $(1/3)\log x$ from $f_*(x)$ to obtain a function $g$. Then $g(3x)=g(x)$ by setting $x=y$. For any $x>0$ take $y=3^{-l}\le x$ and send $l\to\infty$ in $g(x)+g(x+2y)=2g(y)=2g(1)$. Thus $g$ is constant, equal to zero at one. This proves (53) also for fractions tending to zero. Subsequence selection and swapping $n,r$ if needed give the stated uniformity.

For (54), fix $0<\delta<1/2$ and use secant slopes from $n-\delta n$ to $n$ and $n$ to $n+\delta n$ as upper and lower bounds on the first difference, for $\delta n\ge1$. Apply (53), using symmetry if the midpoint is crossed and linear interpolation as above. After multiplication by $n$ the two estimates differ from the right side of (54) by $O(\delta)+o_\delta(1)$. Indeed the second derivative in $u$ of $\log\sin(\pi u n/N)$ is uniformly bounded for $1/2\le u\le3/2$ and $0<n/N\le1/2$, with the removable limit at $n/N=0$ for the derivative. Let $\delta\downarrow0$. This finishes the proof of (54).



### 10.7. Uniform control relative to the variance — proved

We next show that the error caused by changing the circumference is small even for the **individual entropies**. This will give the finite-size correction relative to the infinite-chain answer.

For $L\ge1$ a length scale (in this paragraph only, not the circumference), write $\mathcal P_{N,R/L}$ for the spectral projection to physical excitation energies $\le R/L$. Fix $R>0$. For $N\ge L\to\infty$, if a selfadjoint $Y$ preserves total magnetization, is supported on $o(L)$ consecutive sites, and satisfies $\omega_N(Y)=0$, $\omega_N(Y^2)=1$, then
\[
 \|\mathcal P_{N,R/L}Y\Omega_N\|\to0.                               \tag{64}
\]
The operator norms of $Y$ can diverge. All operators are in the conjugated basis.

First suppose the operator norms are bounded. Choose $m$ the largest even integer at most $\delta L$, with $\delta>0$ fixed sufficiently small depending on $R$. In the proof of (37) we averaged in physical times $mt/v$ with $w(t)$ smooth, supported in a short interval and of integral one. The proof showed
\[
 \left\|\int w(t)\tau_{mt/v}^{(N)}(Y-\omega_m(Y))\,dt\,\Omega_N\right\|\to0
\]
by (36), cutting, (17) and restoring the evolution. The centering constant tends to zero by (37). The Fourier multiplier on $\mathcal P_{N,R/L}$ has modulus at least $1/2$ if $\delta$ is small, since its arguments have modulus $\le\delta R/v$. This proves (64) in the bounded case, even without normalizing the variance.

For the general case we need (17) for low-energy vectors. For large $L$, (7) implies that $D\le C R/L$ on this window, with $C$ absolute. Thus for any unit vector $\psi$ there, any effect $A$ on at most $m/2$ consecutive sites and each positive integer $s$,
\[
 \begin{split}
 \langle\psi,A\psi\rangle^2
 &\le e^{4sCR/L}\|U_N^s A U_N^s\|^2\\
 &\le e^{s(4CR/L+2\Delta_{m,N})}\big(\omega_m(A)+3 e^{-s d_m}\big).
 \end{split}
\]
In the first step use $U_N^{-s}$ on the window and in the second use (18). Choose the fixed $\delta$ still smaller so that $4CR/L+2\Delta_{m,N}\le 3d_m/4$, using $md_m\to\pi$ and Section 3.3. Optimizing as in (17) gives
\[
 \langle\psi,A\psi\rangle\le C'\,\omega_m(A)^{1/8}.                 \tag{65}
\]
For $M>1$ let $A=1_{\{|Y|>M\}}$. By the normalization and (37), $\omega_m(A)\le M^{-2}+o(1)$. Uniformly on the indicated unit vectors,
\[
 |\langle\psi,AY\Omega_N\rangle|\le\|A\psi\|\cdot\|Y\Omega_N\|
       \le C''(M^{-2}+o(1))^{1/16}.
\]
The same estimate applies to the mean. The centered part of $(1-A)Y$ is covered by the bounded case at fixed $M$. Now send $M\to\infty$. This proves (64).

### 10.8. A power bound for the change of circumference — proved

There are $C<\infty$ and $\gamma>0$ such that for all even $N\ge m$ and $1\le n\le m/2$,
\[
 \|\rho_{N,n}-\rho_{m,n}\|_1\le C(n/m)^\gamma .                    \tag{66}
\]
The following argument needs no rate in the torus limit. It uses (64) repeatedly on **one** ring.

For a selfadjoint operator write $\mathrm{sd}_m(Y)=\|(Y-\omega_m(Y))\Omega_m\|$. Choose a smooth probability density $w$ supported on a sufficiently small interval about zero. At scale $l$ average $Y$ in physical times $lt$ against $w(t)dt$. Suppose $Y$ preserves magnetization and has support in a centered arc of length $\le l/B$ with $B\ge4$, and $l\le m/2$. Take $R$ so $|\widehat w(u)|\le1/4$ for $|u|\ge R$. By (64) with $N=m,L=l$, there are a fixed integer $B\ge4$ and $l_0$ such that for all $l\ge l_0$, the norm of the low projection of $(Y-\omega_m(Y))\Omega_m$ is at most $\mathrm{sd}_m(Y)/4$. Otherwise take $B,l_0$ both tending to infinity to contradict (64) after normalization. This bound is automatic for zero variance. On the remaining energies the time average multiplies by a factor of modulus at most $1/4$. Thus the standard deviation of the full average is at most $\mathrm{sd}_m(Y)/2$.

Use instead the average with the Hamiltonian cut at the ends of a centered arc of $l$ sites. Its norm is at most $\|Y\|$, it preserves magnetization, and it is the same operator on the $N$ and $m$ rings. By (14) its difference from the corresponding full average is at most $C e^{-cl}\|Y\|$ on either ring, with $c>0$, since the support starts at distance $\ge l/4-O(1)$ from the cuts. This determines how small to choose the time support of $w$, independently of $B$. In particular both expectations change from their values on $Y$ by at most this error, by stationarity. The new standard deviation on $m$ is bounded by $\mathrm{sd}_m(Y)/2$ plus this error, since taking the part orthogonal to the vacuum is contractive.

To obtain (66) test a selfadjoint contraction on $n$ sites, averaged first over $z$ rotations as in (37). For $m/n$ sufficiently large start at $l_1=\lceil\sqrt{nm}\rceil$ and take $l_i=B^{i-1}l_1$ up to the last $i=j$ with $l_j\le m/2$. These scales satisfy all the conditions above. Use nested centered arcs with rounding by at most a site. The sum of all errors is $\le C'e^{-c'l_1}$ and $2^{-j}\le C(n/m)^{\log2/(2\log B)}$. The final contraction $Z$ has standard deviation on $m$ bounded by the sum of these two bounds. Its means on both rings differ from the respective initial means by at most the sum of errors. Apply (17) just once at the end, to $(Z-\omega_m(Z))^2/4$. It gives
$|\omega_N(Z)-\omega_m(Z)|\le C\,\mathrm{sd}_m(Z)^{1/4}$.
This proves (66), for example with $\gamma=\log 2/(8\log B)$, by trace duality. Bounded ratios $m/n$ are covered by increasing $C$. The large first scale ensures summably small errors in the means even for fixed $n$.

There are also $C_1<\infty$ and $\gamma_1>0$ with
\[
 |S_N(n)-S_m(n)|\le C_1(n/m)^{\gamma_1}\qquad(1\le n\le m/2,\quad N\ge m).      \tag{67}
\]
To see this, first note that (20) gives a power modulus of continuity, with exponent $\eta/(1+\eta)$ if $0<\eta\le1$. For trace error $0<\delta<1$, truncate (19) at $T=\delta^{-1/(1+\eta)}$. The integral up to $T$ changes by at most $C\delta T$ and the tails cost at most $C T^{-\eta}$. Enlarging constants covers larger errors.

For $n\ge3$ choose arcs $B,G_1,D,G_2$ in that order of lengths $b,b,N-n,l$, with $b=\lfloor n/3\rfloor$, $l=n-2b$. The unequal-gap version of (1) now reads exactly
\[
 S_N(n)-S_N(l)=I_N(B:D)-I_N(G_1:G_2). 
\]
Here $b\le l\le3b$. Both pairs satisfy (20) with absolute constants. Indeed each is obtained by discarding sites from the exterior of a $b$-site block with two buffers of length $b$, since $N\ge2n$. This holds on the $m$-ring as well. By (66) the states on $G_2 B G_1$ differ between the rings by $\delta\le C(n/m)^\gamma$. For the two gaps this also bounds the trace error. For $B,D$ use the common-space purifications of Section 4.2 with trace error $\le4\sqrt\delta$ after discarding the gaps. The power modulus shows that the changes of the two informations are at most $C(n/m)^{\gamma_1}$, for $\gamma_1=\gamma\eta/(2(1+\eta))$ with $\eta=1/18$. This proves the desired bound on the change of the left-hand **difference**. Now iterate $n\mapsto l$ until $n\le2$. The ratio is at most $3/5$ each time, so the bounds sum geometrically. For sizes at most two, ordinary entropy itself has a power modulus, for instance by (19) with uniform reference density of dimension at most four, since $E_t$ then vanishes for $t\ge4$ in the first term. Apply (66) again. The result is (67). In particular direct use of a dimension-dependent entropy continuity bound was avoided even here.

### 10.9. The uniform finite-size correction — proved

Write $S(n)=\lim_{m\to\infty,\ m\ {\rm even}}S_m(n)$, which exists by (37) or (67). We obtain
\[
 \lim_{\substack{N\to\infty\\ N\ {\rm even}}}\ \sup_{1\le n\le N/2}
 \left|S_N(n)-S(n)-\frac13\log\frac{\sin(\pi n/N)}{\pi n/N}\right|=0.              \tag{68}
\]
If $n/N\to0$, this follows from (67) by comparing $N$ with arbitrarily large rings. If $n/N\to x>0$, fix $0<u<1$ and $r=\lfloor un\rfloor$. Apply (53) to $S_N(n)-S_N(r)$ and to $S(n)-S(r)$. In the infinite-chain case the result is $(1/3)\log(n/r)+o(1)$ by taking arbitrarily large rings at each $n$. The remaining term $S_N(r)-S(r)$ is bounded by $C_1(r/N)^{\gamma_1}$. Hence the limsup error in (68) along the chosen sequence is at most
$C_1(ux)^{\gamma_1}+\tfrac13|\log(\sin(\pi ux)/(\pi ux))|$.
Send $u\downarrow0$. This proves the uniform statement by subsequences.

In particular milestone 2(a) is equivalent to the single bound $\sup_n|S(n)-\frac13\log n|<\infty$. The entire dependence on the fraction of the ring in the difference from the infinite-chain entropy has been determined in (68). Appendix L uses this formula after establishing convergence to an additive constant on the infinite chain.



## 11. The higher-spin extension has a sign problem — refuted as printed

**Refuted.** The literal extension in milestone 2(b) for *all* higher spins, using the polynomials in [K, (19)–(20)] as printed in the specified arXiv v4, is false. This does not affect (16)–(17) there, which are the spin-$1/2$ antiferromagnet treated above. It does matter which sign is used for $s>1$. For definiteness take $s=3/2$.

**Proved.** Let $X=\mathbf S_1\cdot\mathbf S_2$ for two spin-$s$ sites. At total bond spin $l=0,\ldots,2s$, $X$ has eigenvalue
$y_l=l(l+1)/2-s(s+1)$ by squaring the sum of the spins. Each $l$ occurs once. For example this follows by counting the weights of the two-site tensor product, where weight $m\ge0$ has multiplicity $2s+1-m$, and subtracting successive multiplicities. The Lagrange interpolation in [K, (20)] gives
\[
 F(y_l)=2\sum_{k=l+1}^{2s} \frac1k.
\]
The sign in front of the sum is positive. Thus $F(X)$ is positive semidefinite with kernel exactly the maximal spin $2s$. The product of highest-weight states belongs to that kernel on every bond, on every ring. It is a translation-invariant pure ground state of (19) and has **zero** block entropy. Already at $s=1$, extending (20) would give $F(X)=(X^2-X)/2$, whereas (18) is $X-X^2$. These differ by a *negative* factor.

**Proved, also with a zero-magnetization prescription.** Realize each site as the symmetric subspace of $2s$ spin-$1/2$ factors. A maximal-spin bond means complete symmetry on the $4s$ factors of that pair, since the symmetric power is the maximal-spin representation (apply the total lowering operator to the highest-weight vector). Membership in the kernel of the sum requires membership in every bond kernel by positivity. Such a vector is invariant under all transpositions inside adjacent groups, which generate every permutation because the chain is connected. Conversely all fully symmetric vectors are in the kernel. The ground space is exactly spin $sN$, with no singlet. At magnetization zero on even rings its vector is the uniform normalized sum of strings of $2sN$ bits with $sN$ down. Grouping by the number $j$ of down bits in the block gives a Schmidt decomposition with probabilities
\[
 \frac{\binom{2s\ell}{j}\binom{2s(N-\ell)}{sN-j}}{\binom{2sN}{sN}}
 \longrightarrow 2^{-2s\ell}\binom{2s\ell}{j}
\]
at fixed $\ell$, directly by cancelling factorials. The binomial entropy with $m=2s\ell$ trials is $\frac12\log m+O(1)$. For the lower bound use minus the log of the maximal mass, which is $O(m^{-1/2})$ in probability by the central binomial bound (for $2n$ trials, the mass is $\prod_{k=1}^n(1-1/(2k))\le(n+1)^{-1/2}$, and an extra trial cannot increase it). For the upper bound add independent uniform noise on $[-1/2,1/2]$. Its addition converts the discrete entropy exactly into differential entropy. Comparison with the Gaussian of equal variance by nonnegative relative entropy gives $\frac12\log(2\pi e(m/4+1/12))$ as upper bound. Thus even this choice gives coefficient $1/2$, different from $s/(s+1)$ for $s>1$.

**Proved for the antiferromagnetic sign.** In [FUSION.md](FUSION.md) I prove a uniform $C_s\log(1+n)$ upper bound for (18) and the chains with bond $-F(X)$. The proof uses a spectral count with polynomial prefactor and estimates mutual information for many blocks simultaneously. [HIERARCHY.md](HIERARCHY.md), Appendix T, gives the leading coefficient and first logarithmic correction to the ground energy, and thus an asymptotic entropy curvature lower bound (T2). It uses Appendix S and supplies an independent derivation and refinement of (E1) for the spin-$1/2$ vacuum. Its sources are specified in T.1. [STIFFNESS.md](STIFFNESS.md), Appendix X, uses the differentiated hierarchy at zero twist to obtain $N E_N''(0)\to m/2$ in the units of S.1. [SPIN_WINDOWS.md](SPIN_WINDOWS.md), Appendix Y, gives a lower bound $c'_m\log n-O_m(1)$ with the explicit positive constant in (Y16) even for the classical mutual information of the two strings of weight measurements. The key is conditioning on previous measurements as the distances from the cut increase. Thus (Y1) gives the logarithmic order for all of these antiferromagnetic chains.

**Proved with a computer-assisted (certified) estimate, spin one.** In (18) the liminf in block length of the inner liminf of the ratio is at least $1/2$. This is (AB1) in [TRIPLETS.md](TRIPLETS.md). For this extension start with S.1–S.5, T.2–T.5, X.1–X.3 and Y.1–Y.3. In [BOOST.md](BOOST.md) a double commutator of the energy density gives the boost identity (Z7) and the spectral transport equation (Z9). This gives (Z12) at enough scales for the argument, uniformly over thermodynamic limit points. In [LINE.md](LINE.md) I derive the current representation on the line, including a positivity test (AA13) and the finite certificate in AA.5. The even operations on three real fermions for each direction then supply finite channels with the coherent information in (AB6), which adds by (AB7). This lower estimate requires only local convergence on fixed windows before the scale selection.

**Heuristic target left open.** For an antiferromagnetic continuation one should reverse the sign of (20) so that the bond energies increase with total bond spin, up to an additive constant and positive rescaling, consistent with (18). The counterexample makes no assertion against that corrected interpretation. I have not proved the matching upper coefficient at spin one or equality for the other higher antiferromagnetic spins.


## 12. Checks, limitations and sources

### 12.1. Status of alternative approaches

* **Refuted** as a general implication. Measuring only total magnetization and knowing the coefficient of its logarithmic variance does not force the entropy coefficient in the question. A binomial variable on $O(\log\ell)$ fair trials already has logarithmic variance and entropy only $O(\log\log\ell)$, by Section 11. The proof uses whole algebras of spatially resolved observables.
* **Refuted** as a general implication. Bounded total trace norms of product summands without a stronger tail condition do not imply bounded information. The explicit diagonal example following (21) proves this. Also convergence of all fixed product correlations is not a continuity theorem for entropy in growing dimensions. A mixture of a pure product letter of weight $1-1/m$ and a uniformly shared label on $\lceil e^m\rceil$ other letters of weight $1/m$ tends in trace distance to the product but retains mutual information tending to one nat. These issues motivated (11), (15) and (19)–(23).
* **Proved** limitation of the comparison (7) alone. For $\epsilon\ge v$ that inequality holds for every $D\ge0$ including $\infty$. Substituting it into the row heat trace cannot control the high-energy count. The displacement in (13) was used for these levels.
* **Heuristic** routes via a local thermal ansatz, the replica method, or simply assigning the Hamiltonian central charge one were not used. They leave the comparison of the growing lattice algebras to the continuum open. This proof also makes no purity assumption on the thermodynamic state.
* **Proved** limitation of knowing only (53),(54),(68) and the leading term. Adding $\log\log(3+n)$ simultaneously to the ring and infinite-chain entropy functions preserves all four asymptotic statements by the mean value theorem. This addition is unbounded. The extra argument in G–L obtains a summable error in (L17).
* **Heuristic** attempts superseded in G–L. Using the curvature bound (G1) alone would give the same lower bound on curvature throughout a ring, whereas the expected curvature varies with position. Treating the local flux as having zero bulk value would miss the identity term of (H3). In the translation argument, an estimate of the phase on a fixed number of low levels leaves uncontrolled errors multiplied by the rank of the approximating tensor. We instead keep the small correction of (L2) until after the trace comparison.

### 12.2. Numerical checks

**Numerical.** See `tests/` and `output/`. Run `bash submission/run_tests.sh` from the task root. The files test the Hamiltonian, entropy identity, local transfer identities, norm bounds with twists, the row increment bound, complex spectral displacement, row reflection for non-diagonal complex effects, the frequency filter and locality bound, the normalization and characteristic functions of row probes, the dimension-free estimates, chiral finite-mode information and phase averaging, finite Cauchy resolvents, recovery with cut dynamics, nonzero magnetization, Möbius covariance identities, secant bounds, low-energy reflection and the unequal-gap identity, cluster and cut weights, a shifted frequency filter, Fourier and time estimates for tests on the line and the higher-spin polynomial. The ends of Appendices G–AB list further numerical checks for the additional arguments. The phase interpolation test uses mpmath at extra precision. For instance the $N=16$ half-ring calculation gives $1.27964945$ nats. The only computer-assisted step used in a proof is the separate integer certificate in AA.5, for the additional spin-one result. The proofs for the spin-$1/2$ Task and milestone 2(a) are analytic.

### 12.3. Sources and scope

**Proved inputs** below refer to the numbered results as given by their authors. I use unrefereed preprint theorems as mathematical inputs in the same way as other cited theorems. In particular the first proof depends on [P, Theorem 7(a),(b)]. Its Section 1.5 describes its own chain of preprint dependencies. The second spectral proof uses [DKLM, Theorems 2.2 and 2.8] instead. The third uses the lattice estimates of Appendix N in place of both preprint inputs. See Appendix U for a version that also proves the needed cylinder estimates directly. I do not claim to have independently proved all of them. The links are to the versions used. The following labels are local to these notes.

* [P] Y. R. Pei, [Spin correlations of the isotropic Heisenberg antiferromagnetic chain](https://peabrane.github.io/files/papers/25610928.pdf), Dec 24, 2026, [DOI](https://doi.org/10.5281/zenodo.25610928). We use Theorem 7(a),(b), with (1.16)–(1.18). See also part (c), Section 5.1 and Table 1. Nearby results include Theorem 5(b),(c) on block magnetization and smooth averages. The free energy and spectrum are for the positive-weight row at $c=2$, not for a free spin Hamiltonian.
* [T] Y. R. Pei, [Spin correlations of the critical XXZ chain in imaginary time](https://peabrane.github.io/files/papers/25620613.pdf), Dec 25, 2026, [DOI](https://doi.org/10.5281/zenodo.25620613). Theorem 3, Lemma 3.1 and (2.1)–(2.8),(3.3) used at $\lambda=0$. Section 2.2 above builds on Proposition 3.2, and Section 3.3 adapts the reflection in (4.5)–(4.7). Theorem 4 of [T] itself does not give (8).
* [B] Y. R. Pei, [The compact boson limit of the critical six-vertex model on the torus](https://peabrane.github.io/files/papers/25565886.pdf), Dec 23, 2026, [DOI](https://doi.org/10.5281/zenodo.25565886). Section 6, especially Lemma 6.4, motivates the cuts in Appendix C. See also Proposition 6.1 and Section 6.4 on switching, adapted in F.1. See Section 4 and Proposition 4.7, with the endpoint supplied by [P]. I consulted this for a second approach to Section 5.2. The present argument uses twists and does not require the local probability comparison. Compare also Sections 9.2–9.5 on cylinders. [B] by itself excludes the isotropic endpoint.
* [DKLM] H. Duminil-Copin, K. K. Kozlowski, P. Lammers and I. Manolescu, [Gaussian free field convergence of the six-vertex model with $-1\le\Delta\le-1/2$](https://arxiv.org/pdf/2603.06268v1), Mar 2026. Theorems 2.2 and 2.8, Definitions 2.5–2.7, (6),(7),(17) at $c=2$ give the plane measure and field limits in Appendix D and the alternative proof in CURRENTS.md. I also checked Theorem 4.5 at $k=2$ with the pairs and distances of (8),(28)–(30) for the earlier approach to Section 5.2.
* [DST] H. Duminil-Copin, V. Sidoravicius and V. Tassion, [Continuity of the phase transition for planar random-cluster and Potts models with $1\le q\le4$](https://arxiv.org/pdf/1505.04159), Comm. Math. Phys. **349** (2017), 47–107. Theorems 3, 4, Propositions 1, 2 (P5a), FKG, (2) and planar duality in Section 2. Used in Appendices C, F and N.
* [F] P. E. Frenkel, [Integral formula for quantum relative entropy implies data processing inequality](https://arxiv.org/pdf/2208.12194v4), Quantum **7** (2023), 1102. Theorem 6 for finite positive semidefinite matrices.
* [BT] M. Bischoff and Y. Tanimoto, [Construction of wedge-local nets of observables through Longo–Witten endomorphisms. II](https://arxiv.org/pdf/1111.1671v3), Comm. Math. Phys. **317** (2013). Sections 3.1–3.3, Lemmas 3.1–3.3, Theorem 3.4, Propositions 3.6 and 3.8.
* [LX] R. Longo and F. Xu, [Relative Entropy in CFT](https://arxiv.org/pdf/1712.07283v1), Adv. Math. **337** (2018), 139–170. Theorems 2.2, 2.3, 2.6, Lemma 3.1, Proposition 3.4, Definition 3.17 and Theorem 3.18. The cross ratio used here is calculated from Definition 3.17.
* [FPS] F. Ferro, P. Pfeiffer and W. Spitzer, [Entanglement entropy in the ground state of non-interacting massless Dirac fermions in dimension one](https://arxiv.org/pdf/2404.07068v1), Adv. Math. **482** (2025), 110562. Theorem 1.3, (1.20) and Corollary 1.6 for comparison to Appendix B.
* [K] V. E. Korepin, [Universality of Entropy Scaling in One Dimensional Gapless Models](https://arxiv.org/pdf/cond-mat/0311056v4), Phys. Rev. Lett. **92** (2004), 096402. Equations (5) and (16)–(21). The sign check refers specifically to the cited arXiv version.

**Context, not proof inputs.** The target is [Physics Commons PC-90705](https://openrsi.foundation/openrsi-physics/commons/p/PC-090705/), proposed as [OpenRSI issue 5703](https://github.com/OpenRSI-Foundation/physics-commons/issues/5703). I checked the issue and comments, the problem page, and searched arXiv, journal literature, GitHub, Zenodo and Hexagon by the problem number, model and entropy terms. I did not use any earlier Commons solution. Direct Zenodo requests were blocked from this node. I used the author-hosted versions and verified the three Pei PDFs byte for byte, also checking the two comparison sources in U.1, against the [Dec 25 repository snapshot](https://github.com/peabrane/peabrane.github.io/commit/91b59cb98ce9331b3e130fe4eb4ae861d0a716c9). The closest chain results I found were [P] and [T] on the spectrum and correlations, and [Ryan, Theorem 1.1(1)](https://arxiv.org/pdf/2608.21306v1) on convergence and correlation bounds, at $\Delta=-1$ after the even-sublattice rotation. For entropy the nearby lattice formula is [Jin and Korepin, (60)–(61)](https://arxiv.org/pdf/quant-ph/0304108v4) for XX, and [Calabrese and Cardy, (1)](https://arxiv.org/pdf/hep-th/0405152v3) is the conformal finite-size prediction. I make no priority claim.



## Appendix A. Elementary transfer estimates, including the row twists — proved

This appendix proves the analytic transfer statements used in Sections 2 and 5. The arguments for the untwisted case specialize [T, Sections 2 and 3.1] to rational weights. The extension to twists will be used to control a time slice. The massless torus limit [P, Theorem 7(a),(b)] is a separate input.

**Local matrices.** Label bits $0,1$ with $m(b)=b-1/2$. Write $L(u)$ for the local matrix in Section 2.1 on an auxiliary bit and a site. The monodromy matrix is $M=L_1\cdots L_N$, with $L_j$ acting on the auxiliary bit and site $j$, and $T=T_N$ is its auxiliary trace. In that product the horizontal indices are $x_j$ on the left of site $j$, $x_{j+1}$ on its right, $x_{N+1}=x_1$. For a vector $\alpha=(\alpha_1,\ldots,\alpha_N)$ of real angles define $T_\alpha(u)$ by multiplying each term by
\[
 \exp\!\left(i\sum_{j=1}^N\alpha_j m(x_j)\right).
\]
The output vertical bits are $\sigma'_j$ and the input bits are $\sigma_j$. The local rule is
$x_j-x_{j+1}=\sigma_j-\sigma'_j$. Thus it suffices for norms to treat a single phase $\theta=\sum_j\alpha_j$ at $x_1$. Indeed take $b_j-b_{j-1}=\alpha_j-\theta\,1_{\{j=1\}}$ periodically. The general matrix is the single-phase matrix conjugated by $\exp(-i\sum b_jS_j^z)$. Write $T_{[\theta]}$ for the single-phase matrix.

Let $P$ exchange two bits and put $\check R(u)=P L(u)=1+u B$. The operator $B$ exchanges unequal bits and is minus the identity on equal bits. It satisfies $B^2=1$ and $B_{12}B_{23}B_{12}=B_{23}B_{12}B_{23}$, since both sides reverse three bits with each pair crossing once. Expanding the factors using these identities gives
\[
 \check R_{12}(u-v)L_{13}(u)L_{23}(v)
     =L_{13}(v)L_{23}(u)\check R_{12}(u-v).                         \tag{A1}
\]
In particular this holds for a product over sites in place of the two $L$'s by moving the intervening matrix along, since factors with distinct auxiliary and site indices commute. Taking both auxiliary traces after conjugating, first at $u-v\ne\pm1$ and then by continuity, proves commutativity of $T(u)$ for all parameters. The same works with a fixed seam phase since $\check R$ preserves the sum of the two bits. A partial transpose of $L(u)$ in either factor gives $L(1-u)$ conjugated by a bit flip in either one factor, by direct inspection. Transpose at every site and flip the auxiliary bit. This gives
\[
 T_{[\theta]}(u)^*=T_{[\theta]}(1-\bar u)
\]
because complex conjugation and the bit flip together restore the phase. This relation holds also for $T_\alpha$. In particular the untwisted matrices are normal with a common orthonormal eigenbasis, which we choose also respecting total magnetization.

**The strip bound.** We show, including arbitrary real angles, that
\[
 \|T_\alpha(u)\|\le \|T(u)\|=|\Lambda_0(u)|>0
 \quad(0\le\Re u\le1).                                             \tag{A2}
\]
Take $0<\Re u<1$ and $v'=1-\bar u$. Split the ring into two halves and use matrices $\psi(l,r)$ for its vectors. The left-half configuration is $l$ and the right-half configuration is obtained from $r$ by reversal of order and bit flip. The vector norm is Hilbert–Schmidt norm. If $M^L$ is the monodromy of the left half, right-half entries $M^R_{yx}(u)$ in these coordinates are $\overline{M^L_{xy}(v')}$. This follows by reversing the order in the auxiliary transpose and using the partial transpose identity with the flip on each site. Put
\[
 X_{\gamma\delta}=M^L_{xy}(u)M^L_{x'y'}(v'),\quad
 \gamma=(x,x'),\quad\delta=(y,y'),\quad
 Q=\check R(u-v')^{1/2},\quad Y=QXQ^{-1}.
\]
The square root exists and is real symmetric positive definite because $u-v'\in(-1,1)$. By (A1), exchanging $u,v'$ in $X$ gives $Q^2 X Q^{-2}$. Hence in matrix coordinates
\[
 T_{[\theta]}(u)T_{[\theta]}(u)^* \colon
 \psi\longmapsto
 \sum_{\gamma,\delta}e^{i\theta(m(x)+m(x'))} Y_{\gamma\delta}\psi Y_{\gamma\delta}^* .       \tag{A3}
\]
In fact before cancellation the left factors are the entries of $Q^{-1}YQ$ and the factors before taking the adjoint on the right are the entries of $QYQ^{-1}$. The real symmetric $Q,Q^{-1}$ cancel after summation since they commute with the diagonal phase on $\gamma$.

At $\theta=0$ the map $\mathcal K$ in (A3) preserves the positive matrix cone. Phases cannot increase its Hilbert–Schmidt operator norm. For matrices $a,b$ of Hilbert–Schmidt norm one, polar decomposition gives
\[
 |\operatorname{Tr} a^* Y b Y^*|
 \le \sqrt{\operatorname{Tr} |a^*|Y|b^*|Y^*\,
           \operatorname{Tr} |a|Y|b|Y^*}.
\]
Indeed insert $a=|a^*|^{1/2}U |a|^{1/2}$ and similarly for $b$, then apply Hilbert–Schmidt Cauchy–Schwarz. Sum using Cauchy–Schwarz in $\gamma,\delta$ and bound the resulting two pairings by $\|\mathcal K\|$. This proves the inequality in (A2).

For the equality, $T(1/2)$ is entrywise nonnegative. Its restriction to magnetization zero is irreducible with positive diagonal. Exchanges of adjacent unequal vertical bits have strictly positive weight, since a horizontal bit can switch at the two sites and be constant elsewhere. Let $\Omega$ be its positive normalized Perron vector in that sector. It is a common eigenvector by simplicity there. Every $T(u)$ is nonzero, since alternating bits can all be switched with weight one. The projection to the top eigenspace of $\mathcal K$ preserves the matrix cone, by taking powers after normalization. Since the cone spans, there is a nonzero positive semidefinite top eigenmatrix. At $u=1/2$ keeping the part of that matrix of magnetization zero amounts to keeping its diagonal blocks for the magnetizations of the left half. This gives a nonzero positive semidefinite top eigenmatrix proportional to $\Omega$. Its scalar can be taken positive since the matrix of $\Omega$ has strictly positive trace. Thus $\Omega$ is positive semidefinite in these coordinates.

It is positive definite. Its range $W$ is invariant under every $Y_{\gamma\delta}$ in (A3) by the eigenvector equation at $\theta=0$ and positivity of the summands. Thus it is invariant under every $X_{\gamma\delta}$. The polynomial entries from $W$ to $W^\perp$ of $M^L_{xy}(u)M^L_{x'y'}(v')$ vanish identically in the two variables, since $u-v'$ and $u+v'-1$ range independently over a real interval and the imaginary line. In particular use $u=v'=0$. With $n=N/2$ and $U$ the cyclic shift moving site one to site $n$ on that half,
$M^L_{xy}(0)=e^{(n)}_{yx}U$ in matrix units, by $L(0)=P$. The products generate $U^2$, its inverse (finite order), and all site-$n$ matrix units by summing diagonal indices of the second factor. Summing those of the first gives also all their conjugates by $U$. Conjugating by powers of $U^2$ gives every site, so $W$ is the whole half-space. The matrix $\Omega$ has strictly positive inner product with every nonzero positive semidefinite top eigenmatrix. As $\mathcal K$ is selfadjoint, its eigenvalue on $\Omega$ is therefore the top one for every $u$. Continuity gives the two edges of (A2).

**Logarithmic derivative.** Let $P_{\rm sh}$ move site one to site $N$. Since $L(0)=P$,
\[
 T_\alpha(0)=P_{\rm sh}\exp(i\sum_j\alpha_j S_j^z).
\]
The operator $T_\alpha(0)^*T_\alpha'(0)$ is a sum of bond terms $B_j(\alpha)$ acting on $j,j+1$. On two equal bits each is minus the identity. On unequal bits it swaps them with phase
$e^{i\alpha_{j+1}(\sigma_{j+1}-\sigma_j)}$ on the input. Indeed the differentiated vertex leaves both inputs unchanged with sign $-$ for equal or $+$ for unequal. At all other vertices the auxiliary and site inputs swap. Relative to $T_\alpha(0)$ this means that the two bits are exchanged before the shift, with just the phase at $x_{j+1}$ left over after undoing $T_\alpha(0)$. In particular
\[
 -\tfrac12 T(0)^* T'(0)-N/4
   =\sum_j(-S_j^x S_{j+1}^x-S_j^y S_{j+1}^y+S_j^z S_{j+1}^z)
   =G H_N G^{-1}.                                                   \tag{A4}
\]
Also $T(0)\Omega=\Omega$ by positivity and simplicity. Thus (2) holds, and (A2) makes every $\epsilon$ nonnegative, identifying $\Omega$ as the ground vector. Uniqueness is as in the question.

**Inversion.** For (3) use the product $T(z)T(z+1)$ with two auxiliary bits. Put $a=1-z,\ c=1+z,\ r=1-z^2$. At one site the matrix $L_{13}(z)L_{23}(z+1)$ acts by $r$ on the auxiliary line $|01\rangle+|10\rangle$ tensored with the site. On the quotient use the orthonormal basis $e_+=[00], e_0=\sqrt2[01]=-\sqrt2[10], e_-=[11]$. Direct multiplication gives $zD$ with $D$ acting by $-a$ on $e_+|0\rangle,e_-|1\rangle$, and by the blocks
\[
 \begin{pmatrix} c&\pm\sqrt2\\ \mp\sqrt2&-z\end{pmatrix}
\]
on $(e_+|1\rangle,e_0|0\rangle)$ for the upper signs and $(e_-|0\rangle,e_0|1\rangle)$ for the lower ones. The auxiliary trace on the invariant line gives $r^N$. After division by $r^N$, the remaining term is the auxiliary trace of the product of the $zD/r$'s. On $\Re z=-1/2$ these are unitary, since $c=-\bar z$ and $|a|^2=|z|^2+2$. On $\Re z=1/2$ their auxiliary transposes are unitary. In fact the single entries become $c$, the blocks have diagonal $-a,-z$ and opposite off-diagonal entries $\pm\sqrt2$, and $a=\bar z,\ |c|^2=|z|^2+2$. One can transpose the auxiliary product by reversing the order of transposed factors since different sites commute. On both lines the trace over three auxiliary states has norm at most three. In the closed strip it is bounded for fixed $N$, including as $|\Im z|\to\infty$, and vanishes to order at least $N$ at zero. Divide by $\tan^N(\pi z/2)$ and apply the maximum principle to each matrix element between unit vectors. For example multiply by $e^{\delta(z^2-1/4)}$, take tall rectangles, then $\delta\downarrow0$. This proves (3) by $T(z+1)=T(-\bar z)^*$.


## Appendix B. Checking the finite-probe coefficient for the complex chiral fermion — proved

We give a direct check of the particular consequence of [LX, Theorem 3.18] used in (42). This avoids any ambiguity from signs in entropy conventions or graded tensor notation. The resolvent method is that of the free Dirac entropy calculation discussed in [LX, Sections 3.3–3.7]. See also [FPS, Theorem 1.3 and Corollary 1.6] for a different method of computing the trace. The passage here to increasing finite test spaces uses positive log determinant ratios.

By the Cayley change in [LX, Section 3.2] or [BT, end of Section 3.3] we can work with two bounded intervals $I=(a,b), D=(c,d)$ on the line, $a<b<c<d$. Write
\[
 E=I\cup D,\qquad R=\frac{(c-a)(d-b)}{(c-b)(d-a)}.
\]
Let $C$ be compression to $E$ of the positive-frequency projection of $L^2(\mathbb R)$, and $B=C_I\oplus C_D$ its block diagonal part. In finite test spaces on the two intervals take the corresponding compressions $C_m,B_m$. The mutual information is
$\operatorname{Tr}(h(B_m)-h(C_m))$, where $h(x)=-x\log x-(1-x)\log(1-x)$. Indeed the ordered-mode tensor description in Section 7.2 gives the ordinary entropy difference, and the charged fermion vacuum is gauge-invariant quasi-free with covariance $C$ or $1-C$. For detail, in the filled-sea Fock representation of [BT, Section 3.2] the creation and annihilation operators split into creators on one summand and annihilators on the other. Moving the annihilators to the vacuum by anticommutation gives the determinant of pairings for normal-ordered correlations, by expansion in the first row. In a basis diagonalizing the finite covariance these are precisely the correlations of independent occupations with the given eigenvalue probabilities. Such monomials span the finite algebra and the entropy is the sum of the binary entropies. The answer is unchanged by interchanging particles and holes.

For $0\le x\le1$,
\[
 h(x)=\int_0^\infty \log\frac{(t+x)(t+1-x)}{t(t+1)}\,dt ,
\]
by elementary integration. Thus the information is the integral of the sum of
\[
 m_m(t)=\log\frac{\det(t+B_m)}{\det(t+C_m)}
\]
and the same quantity with $B_m,C_m$ replaced by their complements. Each integrand is nonnegative and nondecreasing with enlarging test spaces. In fact for $t+C_m$ written with diagonal blocks $A,D_0$ and upper off-diagonal block $X$, the ratio gives $-\sum_j\log(1-\sigma_j^2)$ after taking the log, where $\sigma_j$ are the singular values of $A^{-1/2}X D_0^{-1/2}$. This is the Schur complement identity, and $\sigma_j<1$ by strict positivity. Passing to smaller spaces compresses this normalized off-diagonal operator by two isometries. On the first side the isometry for inclusion $V$ is $A^{1/2}V(V^*AV)^{-1/2}$, and likewise for the other side. Thus every singular value can only decrease, by the best rank approximation formula.

For fixed $t>0$ and increasing dense spaces, differentiation of finite determinants followed by integration from infinity gives
\[
 \lim_m m_m(t)=\int_t^\infty
       \operatorname{Tr}\big((u+C)^{-1}-(u+B)^{-1}\big)\,du .         \tag{B1}
\]
Indeed $C-B$ is trace class by the smooth off-diagonal kernel on separated closed intervals. A smooth kernel on such a rectangle extends smoothly with compact support on a larger rectangle. Its Fourier series there is absolutely summable, giving trace-norm convergence of the sum of rank-one operators on restriction. This also proves the diagonal trace formula for smooth kernels on a square. Extend the compressions by zero. Their differences converge in trace norm by approximating $C-B$ by finite rank, and the resolvents converge strongly by the resolvent identity. Hence the resolvent differences converge in trace norm, bounded by $\|C-B\|_1/u^2$. This proves (B1).

Here is the calculation of the trace, included to specify the branch and the factor of two. Put $\beta=\log(1+1/u)/(2\pi)$ and
\[
 G_E(z)=\exp\left(i\beta\int_E\frac{dy}{y-z}\right),\qquad
 V_E(x)=\exp\left(i\beta\int_E^{\rm pv}\frac{dy}{y-x}\right).
\]
The boundary values of $G_E$ on $E$ are $G_\pm=e^{\mp\pi\beta} V_E$, so $G_+/G_-=u/(1+u)$. We write $V_E$ also for multiplication by that phase. Then
\[
 (u+C)^{-1}=\frac1u-\frac1{u(1+u)} V_E C V_E^*.                    \tag{B2}
\]
To verify it let $\mathcal C f(z)=(2\pi i)^{-1}\int_E f(y)/(y-z)\,dy$. Its upper boundary on $E$ is
$C f=\tfrac12 f+(2\pi i)^{-1}\int_E^{\rm pv} f(y)/(y-x)\,dy$, and the lower one is $(C-1)f$. These follow on smooth compactly supported tests by separating the real and imaginary parts of the kernel, or by Fourier transformation which gives the positive-frequency projection from above. For such a test form $X=G_E\mathcal C(f/G_+)/(1+u)$. It decays at infinity, is bounded near the endpoints since $|G_E|\le e^{\pi\beta}$ off the line, and satisfies $(1+u)X_+-u X_-=f$ on $E$. By Cauchy's formula it is the Cauchy transform of $X_+-X_-$, shrinking a contour to both sides of the intervals, the endpoint circles giving zero. The jump is smooth in the interior and bounded, so taking its upper boundary is valid there. Thus $(u+C)(X_+-X_-)=f$. Substituting the boundary values gives (B2), first on the tests and then by boundedness.

Apply (B2) also separately on $I,D$. The diagonal block on $I$ of the difference in (B1) is $-V_I(V_D C_I V_D^*-C_I)V_I^*/(u(1+u))$. The kernel inside the parentheses is
\[
 \frac{V_D(x)\overline{V_D(y)}-1}{2\pi i (y-x)} .
\]
It is smooth, with diagonal $-\frac{\beta}{2\pi}\int_D dz/(z-x)^2$. The block $D$ gives the same integral with roles exchanged. Since $\int_I dx\int_D dz/(z-x)^2=\log R$, we get
\[
 \operatorname{Tr}\big((u+C)^{-1}-(u+B)^{-1}\big)
    =\frac{\log(1+1/u)}{2\pi^2 u(1+u)}\log R .
\]
Consequently (B1) gives $\log^2(1+1/t)\log R/(4\pi^2)$. The complementary projection has the same answer, by complex conjugation in position space and independence of the limiting expression from the finite test spaces. By monotone convergence in the entropy integral and
$\int_0^\infty\log^2(1+1/t)\,dt=2\sum_{j\ge1}1/j^2=\pi^2/3$
(substitute $t=(e^x-1)^{-1}$ and use Parseval for the sawtooth), the limiting information is $(1/6)\log R$. This proves (42) for finite tests exhausting the two arcs. The Cayley transformation replaces the four real differences by the four sines, since the single-endpoint factors cancel.


## Appendix C. An upper bound independent of the recent torus theorem — proved

Here we give a second derivation of the unconditional bound
\[
 S_N(n)\le C\log(1+n),\quad 1\le n\le N/2.                             \tag{C1}
\]
It uses **no preprint theorem on the six-vertex or quantum chain**. The probabilistic input is the published critical random-cluster crossing result [DST]. We use the elementary transfer proofs in Appendix A, the local and information estimates in Sections 2–4 with the modifications below, and no continuum input. This alternative also gives the uniform bounds of Section 4.2. We credit [B, Section 6] for the method of comparing two tori by exchanging the sheets between circuits, and [T] for the reflection and inversion ideas. At weight $2$ we can do the exchange directly with random-cluster configurations. A thermal purification avoids needing a sharp vacuum gap or Casimir coefficient.

### C.1. Comparing the partition functions — proved

We first prove that, on even tori, uniformly for $N/2\le M\le2N$,
\[
 Z_{N,M}^2\le C Z_{N,2M},\qquad
 \lambda_N^M\le Z_{N,M}\le C\lambda_N^M,\qquad
 \log\lambda_N=N f+O(1/N)                                         \tag{C2}
\]
for some $f$. The normalization here is the row with weights $1,1,2$. The second claim follows from the first since the transfer is selfadjoint, $M$ is even and $Z_{N,2M}\le\lambda_N^M Z_{N,M}$. For the last claim, rotation gives
$|N^{-1}\log\lambda_N-M^{-1}\log\lambda_M|\le(\log C)/(NM)$ in this range. Compare successively $N,2N,\ldots,2^l N$ and then a size between $2^l N$ and $2^{l+1}N$. The sum of errors is $O(1/N^2)$, so the limit $f$ exists with the asserted bound.

**Loop weights.** Color the faces black and white. The black centers and the diagonals joining black centers at each vertex form a square lattice on the torus, with dual the white one. Given a set $A$ of open black edges, draw the boundary curves of the thickening of all black vertices together with those edges. In the medial picture these pair the incident ice edges in turns at each vertex, around the white corners at open edges and around the black corners at closed edges. Orient every resulting loop independently. This counts the ice configurations with exactly the weights $1,1,2$, since at alternating in/out vertices both turns respect the arrows, and otherwise exactly one does. Alternation is the case of weight two. Equivalently, these are the switches of the auxiliary bit in $2L(1/2)$.

Let $V=NM/2$ be the number of black vertices, $k(A)$ the number of open components including isolated vertices, $b(A)$ the number of loops, and $g(A)$ the sum of the genera of the thickened components. The Euler characteristic is both $V-|A|$ and $2k(A)-2g(A)-b(A)$. On a torus $g(A)\le1$, since disjoint handles would require at least two independent intersecting homology pairs. Thus, for
\[
 F(N,M)=\sum_A 2^{|A|}4^{k(A)},\qquad
 \tfrac14\,2^{-V}F(N,M)\le Z_{N,M}=\sum_A 2^{b(A)}\le 2^{-V}F(N,M).
\]
The weights in $F$ are the random-cluster weights with $q=4$ and $p/(1-p)=2$, i.e. $p=p_c=2/3$. In comparing two sheets with their double the powers of $2^{-V}$ cancel. It suffices to prove $F(N,M)^2\le C F(N,2M)$.

**Cuts.** We work in a horizontal band wrapping around the torus. A cut is a simple dual circuit in the band winding once horizontally, regarded as unoriented. Write $[U]$ for the event that every primal edge crossed by $U$ is closed. At the weights of $F$ each such closed edge has factor one. Conditioning on two disjoint cuts separates the graph between them from the remaining graph. All vertex sets are disjoint across the two sides and component numbers add. Thus the conditional measures factor, with free boundaries at the cuts. Write $K(U,V)>0$ for the partition sum of the intervening primal graph above $U$ and below $V$, for two specified cuts in that order. It depends only on this part of the strip.

We will use a number $p_*>0$ such that in a band of height $N/100$ the probability of some cut being present is at least $p_*$, uniformly in the surrounding configuration outside the band, for $N$ large. The precise fraction is unimportant. Here are details of the application of [DST].
* At $q=4$, [DST, Theorems 3 and 4, Proposition 2, P5a] gives a positive lower bound on the probability of an open circuit surrounding the inner square of a square annulus of radii $r,2r$ in the free random-cluster measure. This also bounds the dual circuit probability inside a larger embedded box, for any exterior data. Indeed by [DST, Proposition 1 and (2)] the exterior induces a partition of boundary vertices dominated by wiring them all. For a decreasing event in primal edges the fully wired case gives the lower bound. By planar duality in [DST, Section 2, “Dual representation”] this inside dual law has free boundaries at the same $p_c$. Restricting the dual graph to the annulus with free boundaries can only lower the open circuit probability. It suffices to take the initial box large enough around the annulus that all its dual edges are interior. This use of duality is in an embedded planar box, irrespective of the topology of the exterior.
* The black and white square grids have axes at $45$ degrees to the ice grid. Take $r=\lfloor N/10000\rfloor$ in their lattice units and a chain of dual annuli along the middle of the band, with centers on the dual grid within two sites of the middle line and horizontal spacings at most $r/2$, going all around. Their concentric boxes of radius $4r+O(1)$ fit, and the number needed is bounded independently of $N$. By positive association for the decreasing circuit events ([DST, Section 2, FKG inequality before (2)]), all of them occur with probability bounded below. One can condition on each fixed exterior configuration prior to applying positive association. The enclosed discs cover the middle line. Their upper boundary contains a circuit in the union of the dual edges separating the middle line from the top of the band, hence a cut. For the last planar observation one can trace the boundary of the face incident to the top on the cylinder. Closed walks can be split at repeated vertices into simple circuits, and a separating boundary has nonzero winding.
* In a band with cuts present there is a lowest and a highest such cut. For example for two competing circuits take the lower envelope, tracing the boundary incident to the bottom of their union as graphs in the strip. Equivalently use the boundary of the component reachable from the bottom without crossing either circuit. It contains a simple essential circuit weakly below both, using only edges of the two circuits. Indeed every edge there borders the lower side, and deleting loops at repeated vertices leaves an essential simple circuit. Iterating over the finite list gives the lowest cut, unique as an unoriented circuit since two simple circuits weakly below one another coincide. In particular the event that $U$ is lowest is determined by $[U]$ and just the configuration weakly below it in the band. If there is any competitor with a portion strictly below $U$, the lower-envelope construction already gives a different competitor contained weakly below $U$. For detail, let $V$ have such a portion. Then $U$ has a portion strictly above $V$. Otherwise the open top component of the complement of $V$ would be disjoint from $U$ and therefore contained in the top component for $U$, which by taking closures rules out the assumed portion of $V$. The portion of $U$ above $V$ cannot occur on the boundary incident to the bottom of the union. Hence the lower circuit differs from $U$. In this test of extremality only edges weakly below $U$ are needed, even if the first competitor ranges on both sides. The corresponding assertions hold for the highest cut.

**Uniform comparison of intervening sums.** Fix bottom, middle and top bands of height $N/100$ centered respectively at heights $M/4,M/2,3M/4$. For cuts $U_i$ in the bottom and $V_i$ in the top, $i=0,1$, we claim
\[
 K(U_0,V_0)K(U_1,V_1)\le p_*^{-2}\,K(U_0,V_1)K(U_1,V_0).            \tag{C3}
\]
This is the closed-cut version of [B, Lemma 6.4]. Put fixed cuts $H_1,H_2$ below the bottom and above the top bands, and a fixed cut $S$ strictly between the middle and top bands. Zigzags near $M/8,7M/8,5M/8$ respectively work for large $N$. Condition on $[H_1],[H_2]$ and call the resulting law $\nu$. Conditioning on specified edges being closed deletes them, so all the resulting graph measures have positive association. With $U,V$ bottom and top we get
\[
 \nu([U])\le \nu([U]\mid[V])\le\nu([U]\mid[V],[S])=\nu([U]\mid[S]).
\]
In the middle band expose the highest cut $\gamma$ when it exists. Given this choice the lower side has the same law as given $[\gamma]$ alone, by factorization in the presence of $H_1,H_2$ and the highest-cut property. Thus
\[
 \nu([U]\mid\gamma\text{ highest})=\nu([U]\mid[\gamma])
 =\nu([U]\mid[\gamma],[S])\ge\nu([U]\mid[S]).
\]
Averaging yields $\nu([U])\ge p_*\nu([U]\mid[S])$. It follows that
$1\le\nu([U],[V])/(\nu([U])\nu([V]))\le1/p_*$.
By factorization this ratio is $K(U,V)$ times separate positive functions of $U$ and of $V$. Taking the quotient of the four ratios proves (C3).

**Two sheets.** On each of two independent $N$ by $M$ tori require a cut in both the bottom and top bands, an event of joint probability at least $p_*^4$ by positive association. Record the lowest in the bottom and highest in the top band on each torus, denoted by $U_i,V_i$. For fixed records the sum of weights is
\[
 K(U_0,V_0)K(U_1,V_1) E(V_0,U_0) E(V_1,U_1),
\]
where $E$ is the exterior sum from the upper cut through the seam to the lower cut, with the extremality requirements. There is no restriction on the two interior strips because the recorded extremes are determined from the outsides. Apply (C3). After exchanging the two upper cuts, the new interior sums times the same exterior sums count configurations on a single torus of height $2M$. Going upwards from $U_0$ one encounters $V_1,U_1,V_0$ and returns to $U_0$. The shifts of whole strips by $M$ preserve the grid since $M$ is even. These records are disjoint after the exchange, since the four cuts can still be read off as the extreme ones in their respective bands on the double. Summing proves
$p_*^4 F(N,M)^2\le p_*^{-2}F(N,2M)$. This proves (C2), increasing the constant for the finitely many small sizes.

### C.2. A thermal comparison with no spectral gap assumption — proved

By (C2), (12) holds with the unspecified $f$ in place of $f_0$, since only the bound $|\log\lambda_m-mf|\le C/m$ and $Z_{m,m}\le C\lambda_m^m$ are used there. Thus the counting bound (11) follows exactly as in Section 2.3 from Appendix A and the proof of (7),(9),(10), which do not require any torus limit. The product estimate (15) for comparable circumferences follows.

Take $s=A m$ for a sufficiently large fixed integer $A$ divisible by eight. On the $m$-ring use the mixed state
\[
 Q_m=U_m^{2s}/\operatorname{Tr}U_m^{2s}.
\]
For even $N\ge m$ and any effect $Y$ on at most $m/2$ sites in a common arc, the reflection proof in Section 3.3 up to the second inequality of (18) gives
\[
 \omega_N(Y)^2
  \le e^{2s\Delta_{m,N}}\operatorname{Tr}(U_m^{2s}Y)
  \le C_A\,\operatorname{Tr}(Q_mY).                               \tag{C4}
\]
Indeed replace the reflected effect by one and bound the positive sandwiched operator's norm by its trace. Now $\Delta_{m,N}=O(1/m)$ and $\operatorname{Tr}U_m^{2s}\le\operatorname{Tr}U_m^m\le C$ by (C2). This estimate does not require the constant in the pressure correction.

We verify (15) for a purification of $Q_m$ with one party $B$ on the physical ring, and the other party consisting of $D$ **and the purifying system**. Here the physical arcs are at distance at least $b m$ for fixed $b>0$. In a common eigenbasis $e_i$ use $u_i$ for the rescaled Hamiltonian energies and $D_i$ for the row logarithms, and take the vector proportional to $\sum_i e^{-sD_i} e_i\otimes\bar e_i$, omitting zero weights. Its squared norm before normalization is at least one. First observe that there are absolute $D_*>0$, $C$ such that
\[
 u_i\le C(1+mD_i)\quad\text{if }D_i\le D_* .                       \tag{C5}
\]
The two-point Schwarz lemma at $1/2$ and $1/4$ bounds $|r_m(1/4)|$ below by $(e^{-D_i}-a)/(1-ae^{-D_i})$ with $a=|\phi(1/4)|<1$. Choose $D_*$ small so this is positive and hence $g_m(1/4)\le C D_i$. The two-sided kernel comparison in (10) gives $\partial_xg_m(0)\le C g_m(1/4)+O(e^{-cm})$, by its lower estimate at $1/4$ and the differentiated upper estimate at zero. This proves (C5), allowing smaller sizes by increasing $C$.

For tests $Y,Z$ on the two parties let $Z_{ij}$ denote the matrix element between $\bar e_i,\bar e_j$ on the extra system, an operator on $D$. The terms before weighting in the joint expectation are $\langle e_i,Y Z_{ij} e_j\rangle$. Use the filter of Section 3.2 on these matrix elements. The two sums in (16) now have terms
\[
 \begin{split}
 &p(u_l-u_i)\langle e_i,Y e_l\rangle\langle e_l,Z_{ij}e_j\rangle,\\
 &p(u_l-u_j)\langle e_i,Z_{ij} e_l\rangle\langle e_l,Y e_j\rangle.
 \end{split}
\]
This follows by taking the same difference of commutators between $e_i,e_j$. The error on product tests is $\le C_b e^{-10m}$ by shortening the time support. The factors are again functionals of norm at most one. Since $p$ is bounded on the whole line and has the stated tail on the positive half,
\[
 \sum_l\sqrt{|p(u_l-u_i)|}
 \le C_b\exp\big(C\sqrt{(1+u_i)\log(2+u_i)}\big)\le C_b' e^{u_i}.
\]
Indeed count $u_l\le2u_i+1$ by (11) and sum the decaying tail beyond it. For $D_i>D_*$ use just $C_b2^m$ instead. Thus for sufficiently large fixed $A$,
\[
 \sum_i e^{-sD_i/2}\sum_l\sqrt{|p(u_l-u_i)|}
      \le C_b''\sum_i e^{-sD_i/4}\le C_b''' .
\]
For small $D_i$ use (C5), and for large $D_i$ choose $A D_*/4\ge\log 2$. The last sum is bounded by (C2) and evenness of $s/4\ge m$. The remaining index sum $\sum_j e^{-sD_j/2}$ is bounded the same way. The weighted error on product tests is still $\le C_b e^{-10m}$, and there are at most $4^{2m}$ matrix units for the physical and extra sites together. Thus even the sum of the square roots for this error is bounded. This proves (15) for the asserted purification.

Finally repeat Section 4.2 with $Q$ the restriction of $Q_m$ to the block with its buffers. Use (C4) in place of (17), giving even $\delta_K\le C/K$ in (23). The purification just proved to satisfy (15) has all the extra sites on the filtering side, as required in the proof. Thus (20) holds for the large-ring ground state with constants independent of the circumference at bounded block-to-buffer ratio. Section 4.4 now proves (C1). This second proof uses neither the precise gap, the height theorem nor a formula for $f$.


## Appendix D. The sharp lower bound using only plane convergence — proved

This is a second route to
\[
 \liminf_{n\to\infty}\liminf_{\substack{N\to\infty\\N\ {\rm even}}}
           \frac{S_N(n)}{\log n}\ \ge\ \frac13.                    \tag{D1}
\]
It uses Appendix C and the plane theorems of [DKLM], without the recent torus theorem [P]. In particular it needs neither the multiplicities of limiting energy levels nor the distribution of height windings on macroscopic tori. It is specific here to the iterated order of limits in the question.

### D.1. Neutral tests on the line — proved

Use a spatial scale $m\to\infty$ through even integers, **after** the limit in even $N$ for fixed $m$. For real smooth compactly supported $a$ on the line with integral zero set $a=-f'$ with $f$ smooth and compactly supported. Form
\[
 V_{m,N}(a)=\exp(-i\sum_x f(x/m)S_x^z)
\]
on a chart of the ring, which fits for all sufficiently large $N$ at fixed $m$. This is the multiplier by $\exp(i\int a\,q)$ for the lifted step height $q=h/2$ in coordinates rescaled by $m$ as in (25),(26). We will write $V_m$ when the ring size is understood. For each integer $p\ge0$ the double limit of
\[
 \langle V_m(a)\Omega_N, U_N^{mp} V_m(b)\Omega_N\rangle
\]
is the characteristic function of the plane free field paired with $-a$ on the line at time $p$ and $b$ on the line at zero, with covariance kernel between two lines at separation $t$
\[
 C_t(x-y)=-\frac1{4\pi^2}\log\sqrt{(x-y)^2+t^2}.                   \tag{D2}
\]
Indeed at fixed $N$ the stationary cylinder is obtained by taking the time circumference to infinity with spatial period zero, by the primitive Perron block. [DKLM, Theorem 2.2 and (6)] after interchanging axes gives the plane law when $N\to\infty$, since their balanced condition is exactly the zero-arrow-flux condition across a transverse slice. The weights here have $a=b=1,c=2$ in their notation. For fixed $m,p$ the tests involve only finitely many arrows. Now use [DKLM, Theorem 2.8, (17) and Definitions 2.5–2.7(ii)] at $\Delta=-1$, with mesh $1/m$. Their step convention (7) takes the faces just above an integer row, so the tests pick out the prescribed rows exactly. The signed measures on the two horizontal lines have mass zero and finite logarithmic energy, since their densities are smooth of compact support and the logarithm is locally integrable even in one dimension. The theorem includes these measures directly. It gives height covariance $(2/\pi)(-1/(2\pi))\log|\cdot|$, divided by four for $q$.

Use the Fourier convention $\widehat a(\xi)=\int a(x)e^{-2\pi i x\xi}\,dx$, and let
\[
 w(\xi)=2\pi|\xi|,\qquad u_a(\xi)=\widehat a(\xi)/\sqrt{8\pi^2|\xi|}.
\]
On zero-mass tests the covariance (D2) is
$\langle u_a,e^{-tw}u_b\rangle_{L^2(d\xi)}$. For instance differentiate the logarithm in $t>0$ and use the Fourier transform of the Poisson kernel $t/(\pi(x^2+t^2))$, which is $e^{-tw}$ by elementary integration. The constant is fixed by decay at $t\to\infty$ for these tests. Let $t\downarrow0$ by integrability.

Here is a convenient description of the limiting vectors. Use symmetric Fock space over $L^2(\mathbb R,d\xi)$, with vacuum $\Omega$ and Weyl operators $W(u)$ normalized by
\[
 W(u)W(v)=e^{-i\Im\langle u,v\rangle}W(u+v),\qquad
 W(u)\Omega=e^{-\|u\|^2/2}\bigoplus_{j\ge0}(iu)^{\otimes j}/\sqrt{j!}.
\]
These formulas define the unitaries on the span of the displayed vectors, by preservation of their inner products. Write $K_{\mathbb R}$ for the sum of the multipliers $w$ on the tensor factors, with value zero on the vacuum. The limiting matrix elements are exactly those of $e^{-pK_{\mathbb R}}$ between $W(u_a)\Omega,W(u_b)\Omega$, by summing the exponential series. These vectors are total. In fact the $u_a$ span densely the real subspace of functions having the Fourier reality condition $u(-\xi)=\overline{u(\xi)}$. To see this approximate first by smooth frequency functions away from zero, then write them as $u_{-f'}$ for Schwartz $f$, approximating $f$ by compactly supported smooth functions in $H^1$. This suffices since $\|u_{-f'}\|^2=\frac12\int|\xi||\widehat f(\xi)|^2d\xi$. The complex span of the reality subspace is the whole one-particle space. Totality of the exponential vectors follows by differentiating their power series in finitely many real parameters and polarizing.

### D.2. Passage to real time without completeness of the spectrum — proved

For clarity all the following uses of double limits can be implemented on a diagonal sequence as follows. If the proposed lower estimate on information in D.4 fails in the iterated liminf, take a violating sequence of block lengths and the corresponding even scales $m$. For each choose a violating $N$ arbitrarily large, in particular $N/m\to\infty$, matching the first $i$ cylinder expectations in a countable list to within $1/i$ of their plane values at this $m$, at the $i$-th step. Use all integer $p$, a countable total family of tests closed under addition and negation, and the further tests needed for fixed finite probes below. These additions are countable because the approximations, times tending to zero and remote supports tending to infinity can all be taken sequentially. Equivalently, to prove a lower bound at any given tolerance one first fixes a finite pair of probes within that tolerance, together with its countably many approximants. Subsequent convergence statements in this appendix are on such a sequence.

Match the row vectors to the Fock vectors by their Gram matrices, as in Section 5.4 but now without matching spectral subspaces. Explicitly, choose a maximal independent subsequence of the countable limiting vectors by accepting a vector each time it increases the span so far. Gram–Schmidt on any fixed initial independent set works for all large sizes. Match successively larger such sets and extend each embedding isometrically into the orthogonal complement. All the listed vectors converge in norm in the embedding, by convergence of their pairings and norms. Multiplication of row probes then gives strong convergence with adjoints for the listed $V_m(a)$ to $W(u_a)$, since pairings of the real $u_a$ are real.

The moments for integer $p$ imply convergence of matrix elements for continuous functions of $|U_N|^m$ to those of the same functions of $e^{-K_{\mathbb R}}$. In particular the spectral measures on any one of these vectors have asymptotically arbitrarily small mass near zero, since $e^{-K_{\mathbb R}}$ has zero kernel. On $mD$ bounded we have
\[
 m\epsilon/v-mD\to0 .
\]
The proof of (8) works word for word with multiplier $m$ in place of $N$ on $g_N$, since $m\to\infty$, $m\le N$, and the inversion error remains exponentially small in $N$. Hence for fixed real $s$ we get weak convergence of
$e^{is m(G H_N G^{-1}-E_0(N))/v}$ to $e^{isK_{\mathbb R}}$. To see it, apply the continuous multiplier $x^{-is}$ away from zero with a cutoff, then remove the cutoff using the small mass and Cauchy–Schwarz. Weak convergence on the total set suffices by boundedness. It is strong convergence with adjoints since the limits are unitary and the embeddings' range projections tend strongly to one. Thus real-time products of any fixed number of the listed zero-mass probes converge. No claim that this exhausts the low lattice spectrum is required.

### D.3. Obtaining both currents, including nonzero-mean momentum tests — proved

Write $\alpha_s$ for this rescaled lattice evolution. The operators $V_m(a)$ for $\int a\in2\pi\mathbb Z$ also make sense by the parity rule on a lifted arc in Section 5.1. The subtlety is that (D2) gives no single-test convergence for nonzero mass. Fix such an $a$ with compact support, and consider
\[
 Z_m(a)=\alpha_s(V_m(a)) V_m(a)^*.
\]
Let $a_R$ be a fixed smooth bump rescaled to $[R,2R]$ with the same integral as $a$. Thus $\int a_R^2=O_a(1/R)$. Up to irrelevant scalar phases the probe for $a-a_R$ is $V_m(a)V_m(a_R)^*$, using the same parity convention. On the vacuum,
\[
 \|(Z_m(-a_R)-1)\Omega_N\|^2
 \le \frac{2m|s|}{v}
       \langle V_m(a_R)\Omega_N,(G H_N G^{-1}-E_0(N))V_m(a_R)\Omega_N\rangle
 \le C_a |s|/R .                                                    \tag{D3}
\]
For the first inequality use $|e^{-iz}-1|^2\le2|z|$ on the spectral measure. The angles of the on-site rotations realizing $V_m(a_R)$ differ across consecutive sites by the cell integrals $\alpha_j$ of $a_R$, up to sign and multiples of $2\pi$. By reality of the vacuum the cost on a bond is at most $(1-\cos\alpha_j)/2\le\alpha_j^2/4$, using the same flip expectation as in Section 5.2. Finally $\sum\alpha_j^2\le m^{-1}\int a_R^2$. This proves (D3).

For $R$ sufficiently large, on any fixed listed row vector $V_m(b)\Omega_N$ the difference between $Z_m(a-a_R)$ and $Z_m(a)$ has norm at most $C_{a,s}/\sqrt R+o(1)$. Indeed (14) allows commuting the far factors past the near ones, including $V_m(b)$, with exponentially small errors in $m$, and then (D3) applies. The physical times are $ms/v$, whereas the separation is of order $Rm$. This works for each fixed $b$ as $R\to\infty$.

By D.2 the strong limit for $Z_m(a-a_R)$ is
\[
 e^{i\Im\langle e^{isw}u_{a-a_R},u_{a-a_R}\rangle}
       W\big((e^{isw}-1)u_{a-a_R}\big).
\]
As $R\to\infty$ this converges, with $a-a_R$ replaced by $a$ on the right. Here the phase with $a$ alone means the convergent integral of $-\sin(sw)|\widehat a|^2/(8\pi^2|\xi|)$, and only $(e^{isw}-1)u_a$ is needed as a vector. Both assertions follow by $|\sin(sw)|\le |sw|$, $|e^{isw}-1|^2\le2|sw|$ and $\|\widehat a_R\|_2\to0$. Thus $Z_m(a)$ converges strongly to this unitary, by the preceding comparison on a total set. Adjoint convergence follows as well.

As in (32) take $a=2\pi g/s$ with $g$ smooth of compact support and $s\downarrow0$ such that $\int g/s$ is an integer. Remove the scalar phase. The Weyl parameters converge to
$i2\pi\sqrt{|\xi|/2}\,\widehat g(\xi)$ in $L^2$, by dominated convergence. Therefore these Weyl unitaries are attainable locally on any prescribed slightly enlarged interval, by (14) and a diagonal choice of $s$ tending to zero. The other family of available parameters $u_{-f'}$ is $-i\,\mathrm{sgn}(\xi)\sqrt{|\xi|/2}\,\widehat f(\xi)$. Together these give the two currents of (33) in a real-line chart. For detail, the latter family represents $Q(f)$ and the former $\Pi(g)$. Their variances for $Q(f)$ and $\Pi(f)/(2\pi)$ are $\frac12\int|\xi||\widehat f|^2$, and the mixed commutator is $-i\int f'g$ with mixed symmetrized covariance zero. This is exactly (31) in the chart. For the variance use (D2) at $t=0$ on the derivative $-f'$, and the analogous circle kernel in Section 10.5. The Cayley change adds only single-variable terms to the logarithm, killed by the derivatives. The commutator is unchanged by orientation-preserving change of variable. Gaussian Weyl expectations and totality identify the representation with $\mathcal H_c$ as in Section 6.2. The point at infinity may be omitted from the supports, also in any open arc containing it, by the point cutoff proof in Section 6.3. For a test function vanishing near infinity its compact pieces on the two sides can be implemented separately.

### D.4. The lower bound — proved

Fix an integer $q\ge2$, take $r=\lfloor n/q\rfloor$ and use the even scale $m=2\lfloor r/2\rfloor$. In units of this scale the arcs in (1) approach the block $(0,q)$, the two unit gaps, and the exterior $(-\infty,-1)\cup(q+1,\infty)$, regarded as one arc through infinity. For each fixed finite pair of probes in the two current algebras use (38) and D.2–D.3 to approximate their output on the lattice as in Section 8.1. The compact supports fit in the respective lattice arcs for all sufficiently large sizes on the diagonal. Thus the iterated liminf of $I_N(B:D)$ is at least the information of these current algebras. This is a lower bound since probes are channels and their fixed-size outputs have continuous entropy. The diagonal in D.2 rules out any violation.

On the compactified line $2\mathcal L$ for this pair is $(2/3)\log(q+1)$ by (42), using endpoints $0,q,q+1,-1$ in cyclic order. A Cayley chart with line coordinate first centered at $q/2$ and scaled by $1/q$ gives both gaps comparable to $1/q$ and block length bounded above and below by positive constants. Hence (43) gives a lower bound $(2/3)\log q-C h(q)$. Appendix C bounds $I_N(G_1:G_2)$ by an absolute constant and gives (24). By (1) we have proved
\[
 \liminf_{n\to\infty}\liminf_{N\to\infty}
  \big(S_N(n)-S_N(\lfloor n/q\rfloor)\big)
    \ge \tfrac13\log q-C' h(q)
\]
along even $N$. Put $a(n)=\liminf_N S_N(n)$. Then for large $n$, $a(n)\ge a(\lfloor n/q\rfloor)+\frac13\log q-C'h(q)-1$, by superadditivity of the liminf of a sum. Iterate at fixed $q$ and then send $q\to\infty$ as in Section 9. The number of steps divided by $\log n$ tends to $1/\log q$, since repeated integer divisions give $\lfloor n/q^j\rfloor$. This proves (D1).


## Appendix G. A curvature bound from a circuit of rational weights — proved

Here is a further estimate in the direction of the additive remainder. Its finite-dimensional proof uses no height or spectral limit. Use $h_j$ for the individual bonds of $G H_N G^{-1}$ and put $e_\infty=1/4-\log2$ as in (E1). Write $e_N=\omega_N(h_j)$. Then, on **every** even ring in the question,
\[
 2S_N(j)-S_N(j-1)-S_N(j+1)\ \ge\ 4(e_\infty-e_N),\qquad 1\le j<N . \tag{G1}
\]
By (E1) the right side is $\pi^2/(3N^2)+O(N^{-2}(\log N)^{-3})$. In particular the minimum of the left side over $j$, multiplied by $N^2$, tends to $\pi^2/3$. Indeed for an upper bound on that minimum average over $N/2-\lfloor\delta N\rfloor\le j\le N/2+\lfloor\delta N\rfloor$, $0<\delta<1/2$. The average telescopes to the difference of two slopes divided by the number of terms. By symmetry and (54) the scaled average tends to $\pi\tan(\pi\delta)/(3\delta)$, and then $\delta\downarrow0$ gives the assertion. This determines the leading minimum even without a limit theorem for each individual curvature.

We prove a version for any normalized pure vector $\psi$ in the conjugated basis. Use consecutive arcs $C,M,D$ with lengths $c,a+b,d$, where $a,b\ge1$, $c,d\ge0$. In $M$ denote the first $a$ bits by $A$ and the remaining $b$ by $B$. Call the first $b$ bits of the **same** $M$ by $B'$ and the last $a$ by $A'$. Use $S$ for the entropy in $\psi$, and number the internal bonds of $M$ by $1,\ldots,a+b-1$ from its left end. With $w_i=\min(i,a,b,a+b-i)$, we claim
\[
 S(CA)+S(CB')-S(C)-S(D)
 \ \ge\ 4\sum_{i=1}^{a+b-1} w_i\big(e_\infty-\langle\psi,h_i\psi\rangle\big).       \tag{G2}
\]
Here $h_i$ uses the indicated local numbering. Indeed (G1) follows by $a=b=1,\ c=j-1$, purity and translation invariance. When the state is translation invariant, the left side of (G2) is the conditional mutual information with the two wings on opposite sides of $C$. For a general vector it is important that the two prefixes in (G2) use the same end of $M$.

**The circuit.** In $0\le\Re z\le1$ put
\[
 f(z)=\exp\left[\int_0^\infty \frac{e^{-t}}t
 \left(1-\frac{e^{-zt}+e^{(z-1)t}}{1+e^{-t}}\right)dt\right].
\]
This is analytic on an open strip containing the closed strip in question by convergence locally uniformly there. Its modulus is at least one in the closed strip by convexity of the two exponentials in $\Re z$. We have $f(0)=1$,
\[
 f'(0)=\int_0^\infty e^{-t}\frac{1-e^{-t}}{1+e^{-t}}dt=2\log 2-1,\qquad
 |f(iy)|^2=|f(1+iy)|^2=1+y^2 .
\]
The last formula follows by differentiating $\int_0^\infty e^{-t}(1-\cos yt)\,dt/t$ in $y$. Equivalently $f(z)=2r(z)r(1-z)$ with $r(z)=\Gamma(1+z/2)/\Gamma((1+z)/2)$, the expression used for floating point evaluation. For example, this identity follows by expanding the denominator in the integral in alternating pairs and integrating the differences of exponentials, or directly by multiplying the successive factors from the Euler product for the gamma function.

Use the gate $\check R(z)/f(z)=(1+z B)/f(z)$ of Appendix A. At $z=iy$ it is unitary since $B$ is a selfadjoint involution. At $z=1+iy$ it is unitary as a matrix with columns labelled by the input and output at the left site, and rows by the input and output at the right site. Indeed before normalization the block on the two repeated labels $00,11$ has diagonal $1-z$ and off-diagonal one, and on $01,10$ the matrix is $z$ times an exchange. Its squared singular values are $1+y^2$.

Route $a$ wires past $b$ wires, using the gate in place of every nearest-neighbor exchange. In detail, for $j=0,\ldots,b-1$ apply in time order the gates at bonds $a+j,a+j-1,\ldots,1+j$. Write $U(z)$ for this product acting on $M$. There are $w_i$ gates at bond $i$. We have
\[
 U(0)=1,\qquad U'(0)=2\sum_i w_i(e_\infty-h_i)
\]
because $B=-2h_i-1/2$. At $z=iy$ the matrix $U$ is unitary. At $z=1+iy$ the reshaped matrix from $(A,B')$ to $(B,A')$ is also unitary. To check the latter statement, label each gate by the pair of wires that meet. Each of the $a$ wires traverses the $b$ gates in order of increasing $j$, and each of the $b$ wires traverses the $a$ gates in decreasing order of their original positions. Keep the direction of the $a$ wires and reverse the direction of the $b$ wires. At each crossing this is exactly the left-label to right-label convention above. Now both indices increase along their corresponding directed wires. Thus the contractions can be done in order of increasing sum of indices, with unitary gates and permutations of tensor factors.

**Interpolation.** Write $\rho_X$ for the appropriate marginal of $\psi$. Powers are taken on the support and are zero elsewhere, also for exponent zero. On an empty interval use the scalar one. Consider
\[
 F(z)=\langle\psi,\rho_{CB'}^{z/2}
       \big(\rho_C^{-z/2}\otimes U(z)\otimes\rho_D^{-z/2}\big)
       \rho_{CA}^{z/2}\psi\rangle .
\]
It is analytic, of at most polynomial growth in the closed strip, and bounded by one on the line $\Re z=0$ by contraction. We verify the same bound on $\Re z=1$. Use the two Schmidt decompositions
\[
 \psi=\sum_i \sqrt{p_i}\,l_i\otimes r_i\quad(CA\mid BD),\qquad
 \psi=\sum_j \sqrt{q_j}\,l'_j\otimes r'_j\quad(CB'\mid A'D).
\]
After the outside powers, the absolute coefficients in the expansion of $F$ are $p_i q_j$. For each pair contract $l_i$ and $\bar l'_j$ over $C$ with $\rho_C^{-z/2}$ between them, giving an array $v_{ij}$ on $(A,B')$. Contract $r_i$ and $\bar r'_j$ over $D$ similarly, giving $w_{ij}'$ on $(B,A')$. By the second unitary property of $U$ each remaining contraction has modulus at most $\|v_{ij}\|\|w_{ij}'\|$. Now
\[
 \sum_{ij}p_i q_j\|v_{ij}\|^2
 =\operatorname{Tr}\big(\rho_C \rho_C^{-z/2}\rho_C\rho_C^{-\bar z/2}\big)=1 .
\]
Indeed the two weighted sums of left Schmidt projections both reduce to $\rho_C$ on tracing out the noncommon factors. The same argument with $D$ gives one for the other squared norms. Cauchy–Schwarz proves the bound.

The maximum principle gives $|F|\le1$ throughout, by first multiplying by $e^{\delta(z^2-1)}$ and then letting $\delta\downarrow0$. We have $F(0)=1$ and
\[
 F'(0)=-\tfrac12\big(S(CA)+S(CB')-S(C)-S(D)\big)
              +2\sum_i w_i(e_\infty-\langle\psi,h_i\psi\rangle).
\]
All undifferentiated support projections can be dropped in these matrix elements because they fix $\psi$. The derivative is real and nonpositive. This proves (G2).

**Numerical.** `tests/diamond.py` checks the two unitarity statements, the boundary estimates, the derivative and (G1)–(G2) for small ground states. The output is in `output/diamond.txt`.

**Limitation.** The bound (G1) is constant in $j$. Its contribution on summing twice up to the midpoint stays bounded. The conclusion about the minimum therefore does not suffice to bound the absolute error of the entropy itself.

