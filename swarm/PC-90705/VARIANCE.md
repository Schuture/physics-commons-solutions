**Summary — proved.** The variance of the block log density in the same ground state has leading term $\frac13\log n$ uniformly for even $N\ge 2n$. We also obtain the norm limit of the centered entropy gradients of a four-interval partition. It is a vector with two current excitations of equal chirality. The proof controls the high-energy part of these gradients by the loss of mutual information under restriction. This complements the low-energy estimate (J10).

# Appendix V. Fluctuations of the block log density

## V.1. Statement and inputs — proved

Write $p_j$ for the nonzero eigenvalues of $\rho_{N,n}$, with multiplicities, and consider the law
\[
       \Pr(X=-\log p_j)=p_j
\]
with equal locations combined. Its mean is the entropy in the question. Its variance, also called the capacity of entanglement, satisfies
\[
 \operatorname{Var}X=\sum_j p_j(\log p_j+S_N(n))^2
             =\left(\tfrac13+o(1)\right)\log n                    \tag{V1}
\]
as $n\to\infty$, uniformly over even $N\ge2n$. Compare the continuum prediction of J. de Boer, J. Järvelä and E. Keski-Vakkuri, [*Aspects of capacity of entanglement*, (5.118)–(5.119)](https://arxiv.org/pdf/1807.07357v2). We use no formula for Rényi entropies.

We use [NOTES.md](NOTES.md) through the spectral and operator identifications of §10, the current modes of [FIELDS.md](FIELDS.md) I.2–I.3, the estimates of [RESPONSES.md](RESPONSES.md) J.1–J.4 and the graph comparison of [MODULAR.md](MODULAR.md) R.3–R.4 with [DUALITY.md](DUALITY.md) O.1–O.2. In particular the proof uses the power estimates (66) and (J4). It does not need the additive constant in the entropy formula. Inner products are linear in the second argument. For a vector $v$ write $\widehat v=v-\langle\Omega_N,v\rangle\Omega_N$ when the vacuum is implicit. In the notation of J.1, $\operatorname{Var}X=\|\widehat z_I\|^2$ for an interval $I$ of length $n$.

## V.2. A quantitative estimate for the gradient under restriction — proved

Suppose two commuting finite matrix systems $A,C$ in a pure vector $\psi$ are each restricted to a matrix subalgebra, called $A_0,C_0$ respectively. Assume unital inclusions and full tensor product algebras for the two parties, allowing a third arbitrary purifying system. Put $I=I(A:C)$, $I_0=I(A_0:C_0)$, $L=L_{A,C}(\psi)$, $L_0=L_{A_0,C_0}(\psi)$ as in J.1. For the pair $A,C$ assume (20) with fixed constants. Then
\[
                      \|L-L_0\|\le C (I-I_0)^{1/4}.              \tag{V2}
\]
The constants depend only on those of (20). This estimate applies also after a change of basis on either party.

Here is a resolvent proof in finite dimensions. Write $\rho$ for the state on $A,C$, $\sigma$ for the product of its marginals and $\rho'$ for the complementary density. On the pair space tensored with the support of $\rho'$ put $\Delta=\sigma\otimes(\rho')^{-1}$. Its spectral law in $\psi$ is the law of $e^{-D}$ of (J1), by the Schmidt expansion. In particular the zero eigenspace has zero mass and $L=-(\log\Delta)\psi$, by purity. For $t>0$ let $r_t=(t+\Delta)^{-1}\psi$. We have
\[
 \langle\psi,r_t\rangle
 =\max_B\big(2\Re\langle\psi,B\psi\rangle-
                       t\|B\psi\|^2-\operatorname{Tr}\sigma BB^*\big),           \tag{V3}
\]
where $B$ acts on the pair. Indeed the minimum of the last penalty $\operatorname{Tr}\sigma BB^*$ at a given $B\psi=v$ is $\|\Delta^{1/2}v\|^2$. In the Schmidt bases, use the columns of $B$ on the support of $\rho$ determined by $v$ and set all other columns to zero. All $v$ in the displayed space occur. Completing squares proves (V3) and shows the loss at $B$ is at least $t\|B\psi-r_t\|^2$.

The same holds for the smaller pair. Both density matrices restrict compatibly, including the product of marginals. Hence by putting a maximizer from the smaller problem into the larger one, with obvious subscripts,
\[
             t\|r_t-r_{0,t}\|^2
                        \le \langle\psi,r_t-r_{0,t}\rangle.
\]
The integral of the right side over $t>0$ is $I-I_0$, by the integral representation of the logarithm. The corresponding vector integral of $r_t-r_{0,t}$ is $L-L_0$. Over $e^{-T}<t<e^T$ its norm is at most $\sqrt{2T(I-I_0)}$ by Cauchy–Schwarz. The omitted part has norm at most $C e^{-cT}$ for $T\ge1$. Indeed subtract $\psi/(1+t)$ from each resolvent vector separately. On a spectral value $e^{-D}$ the integrand then has constant sign and absolute integral $|D|$. For $|D|\le T/2$ the part omitted costs at most $C e^{-T/2}$ by direct integration. For $|D|>T/2$ use the exponential tails of (J1),(20) for both problems. The smaller problem inherits (20) by restriction. This proves the stated exponential bound on the norm. Choose $T$ a sufficiently large multiple of $1+|\log(I-I_0)|$ for $0<I-I_0\le1$. At equality take $T\to\infty$ and for larger differences use the uniform second moments. This proves (V2).

## V.3. Localization in energy at the scale of a partition — proved

Use four consecutive arcs $A,B,C,D$ of scale $s$ as in J.3, and let
\[
       q=z_A+z_C-z_B-z_D=L_{A,C}-L_{B,D}.                          \tag{V4}
\]
All log vectors in (V4) are evaluated in the ground state. We keep all comparability constants fixed. Moving any one endpoint by $l\le c_0s$ sites for $c_0$ sufficiently small changes each of the two mutual informations by at most $C l/s$. Indeed one increases while the other decreases, and their signed difference is the alternating sum of the four single-arc entropies. Each arc and its complement have length at least a fixed multiple of $s$. By (24), concavity and purity all the slopes here are bounded in modulus by $C/s$. This also proves the bound when moving all four endpoints by at most $l$, by doing so successively. All intermediate pairs satisfy (20) by §4.2 as in J.3. By (V2) such motions change the vector $q$ by at most $C(l/s)^{1/4}$, since each of the four separate moves is nested for both pairs.

We prove for some $\beta>0$, with $D_H=H_N-E_0(N)$,
\[
 \|1_{\{D_H> v/r\}} q\|\le C(r/s)^\beta\quad(1\le r\le s),\qquad
 \|1_{\{D_H\le v/r\}}\widehat q\|\le C(s/r)^\beta\quad(s\le r\le N).       \tag{V5}
\]
The second assertion is (J10). For the first, since the norm of the vector is bounded, we can take $s$ large and $r/s$ small. We show that both $L$ vectors are nearly invariant in norm for physical times $|\tau|\le c r$, for a fixed small $c$. For either pair, enlarge both arcs at both ends by $l=\lceil r+\sqrt{s}\rceil$, with $l\le c_0 s$ by these choices. Let $U$ be the evolution $e^{i\tau H_N}$ with the bonds leaving the two enlarged arcs deleted. The evolved subalgebras of the original pair under $U$ are now inside the enlarged parties. On every contraction $Y$ on the union of the **original** pair,
\[
       \|U Y U^* - e^{i\tau H_N}Y e^{-i\tau H_N}\|
                             \le C e^{-c' l}=:\eta .              \tag{V6}
\]
The bound follows by the Duhamel argument of (14). It is uniform even for a long arc. In the commutator with each removed bond, evolve the bond backwards instead, so the initial support factor in (14) is just two. Use the four bonds, adjusting the time constant $c$ to absorb growth in $|\tau|$.

Let $L_U$ be the log vector for these subalgebras in $\Omega_N$, so it is $U L_{A,C}(U^*\Omega_N)$ in the case of the first pair. By (V6) their density in the original coordinates, i.e. that of $U^*\Omega_N$ on the original pair, differs in trace norm by at most $\eta$ from that of $\Omega_N$. Both have (20), since the rotated system is a restriction of the enlarged pair. Consequently their informations differ by $O(\eta^\gamma)$ for some $\gamma>0$ by the power modulus after (66). Their two log vectors **on the large Hilbert space** obey
\[
            \|L_U-e^{i\tau D_H}L_{A,C}\|\le C\eta^{1/4}.           \tag{V7}
\]
For this comparison use the unitary $Y=\rho_A^{-iu}\rho_C^{-iu}\rho_{AC}^{iu}$ on the pair with kernel values one. On the vector defining its densities, its linear expansion is $\psi+i u L_{A,C}(\psi)+O(u^2)$ uniformly for $|u|\le1$, by moving the rightmost power to the complementary party and applying (J1) as in J.1. In the original coordinates changing all three densities from those of $U^*\Omega_N$ to those of $\Omega_N$ costs at most $C\sqrt\eta$ in norm on $U^*\Omega_N$. To see it, first change the two separate powers while the rightmost one is still the original complementary power on this vector. The latter commutes with the separate ones and can be removed from the norm. Use the power difference estimate in the proof of (J3), with each marginal trace change at most $\eta$. Then change the rightmost power by the same estimate on the pair. Thus $U Y U^*$ with the changed densities acts on $\Omega_N$ up to $C\sqrt\eta$ as the original expression for the subalgebras. Apply (V6) to this fixed $Y$ and use stationarity. Divide by $|u|=\eta^{1/4}$, taking $s$ large. This proves (V7).

By (V2) and the information bounds for motion of endpoints, both $L_U$ and $L_{A,C}$ differ from the vector for the enlarged pair by at most $C(l/s+\eta^\gamma)^{1/4}$. The same reasoning applies to $B,D$. Thus
\[
       \|(e^{i\tau D_H}-1)q\|\le C(r/s)^\beta\quad(|\tau|\le c r)
\]
for a fixed positive $\beta$, using $l/s\le C(r/s)^{1/2}$. Averaging the squared norm over this time interval bounds the squared weight on $D_H>v/r$, since $2-2\sin x/x$ has a positive infimum for $x\ge cv$. This proves (V5).

Two consequences will be used. The centered vectors have
\[
       |\langle\widehat q_s,\widehat q_{s'}\rangle|
           \le C\big(\min(s,s')/\max(s,s')\big)^{\beta/2}           \tag{V8}
\]
for any two such quartets, by splitting at $r=\sqrt{ss'}$ and using (V5). Also for quartets with all lengths of order $N$ the vectors are precompact in the matched Hilbert space of (55). Indeed take $r=N/R$ in the first estimate of (V5), first with fixed large $R$, and use (11) and finite-energy matching. Any limit has one-step sign $+1$, since translation by one moves the four endpoints by one, with vector error tending to zero. Here the translation is divided by the vacuum eigenvalue. Use I.2 to identify the sign as $(-1)^{k+j}$. All vectors are invariant under global spin rotations since the ground vector is a singlet.


## V.4. The interval logarithm on the current space — proved

We need the infinitesimal form of the current modular action. Here is a calculation to fix its sign and normalization. Use the subspace $\mathcal H_c$ with $k=j=0$ of R.4, the two Fock spaces of the $z$ currents. Use $\epsilon=\pm1$ for chirality and
\[
 J_{\epsilon,n}=J_{\epsilon}^z(e^{\epsilon2\pi i n x}),\qquad
 (u_\epsilon(f))_n=\sqrt{n/2}\, f_{-\epsilon n}\quad(n>0),\qquad
 f_l=\int_0^1e^{-2\pi ilx}f(x)\,dx .
\]
Thus $J_{\epsilon}^z(f)\Omega$ has creation vector $u_\epsilon(f)$ by (I7)–(I8). First take one chirality. For $I=(a,b)$ of length in $(0,1)$, in a lift, set
\[
 t(x)=\log\frac{\sin\pi(x-a)}{\sin\pi(b-x)},\qquad
 w_I^0(x)=\frac{\sin\pi(x-a)\sin\pi(b-x)}{\pi\sin\pi(b-a)},\qquad
 w_I=1_I w_I^0 .
\]
Here $w_I^0$ is smooth on the entire circle with modes $0,\pm1$, and $t'=1/w_I^0$ inside. For complex smooth tests compact in $I$ write $F(t)=f(x(t))$, with $x(t)$ the inverse map, and $\widetilde F(k)=\int e^{ikt}F(t)\,dt$. We have
\[
 \langle u_\epsilon(f),u_\epsilon(g)\rangle
   =\frac1{8\pi^2}\int_{\mathbb R}
     \frac{\epsilon k}{1-e^{-2\pi\epsilon k}}\,
                \overline{\widetilde F(k)}\widetilde G(k)\,dk .     \tag{V9}
\]

Indeed for the plus sign the kernel in $x,y$ is the boundary value of $-1/(8\sin^2\pi(x-y-i0))$ by summing the geometric derivative. It becomes
\[
                   -\frac{1}{32\pi^2\sinh^2((t-s-i0)/2)}
\]
under the coordinate change. The identity off the diagonal follows by subtracting the two sine ratios, or using
\[
 \frac{x'(t)x'(s)}{\sin^2\pi(x(t)-x(s))}
                      =\frac{1}{4\pi^2\sinh^2((t-s)/2)}.
\]
For the boundary value it is legitimate to shift $t$ down by $i\delta$ instead of $x$. To verify, write the kernels as a constant times the mixed derivative of the logarithm of the sine of the corresponding difference, including the Jacobian in the differentiated variables. On compact support $x(t)$ is real analytic and increasing. Both regularizations of the logarithm converge locally in $L^1$ to the same boundary value, since near $t=s$ their absolute values are bounded by $C+|\log|t-s||$ with bounded arguments chosen from below. Away from this diagonal use ordinary convergence. Differentiation as distributions then proves the assertion. For the transformed kernel with shift $-i\delta$ compute the Fourier transform by shifting the contour up by $2\pi i$, with vertical sides tending to zero by exponential decay. For $-1/\sinh^2((v-i\delta)/2)$ the enclosed double pole gives $8\pi k e^{-\delta k}$ after multiplication by $e^{ikv}$ and taking the residue times $2\pi i$. Divide by $1-e^{-2\pi k}$ and use Fourier inversion, then send $\delta\downarrow0$ against the rapidly decreasing transforms. This gives (V9), including $k=0$ by continuity. The minus case follows by conjugating the kernel.

Let $d$ be the one-particle operator from O.2, so $d=s^*s$ where $s$ fixes real tests and is extended antilinearly on the complex span, with graph closure understood. In the coordinates of (V9),
\[
          s h(k)=\overline{h(-k)},\qquad d h(k)=e^{-2\pi\epsilon k}h(k).
\]
In fact $s$ has this formula on the test core, and the sum of the weights at $k$ and $-k$ in (V9) is comparable to $1+|k|$. Fourier transforms of smooth compactly supported functions on the line are dense in the latter weighted space. First approximate by Schwartz functions in frequency, then cut off their inverse Fourier transforms with expanding smooth cutoffs in position, with convergence even in the first derivative norm. This proves the graph core assertion for the displayed $s$. It proves also density in the original weighted space, by first cutting frequencies to a bounded range. The test span is dense in the current Hilbert space by (O1), and a graph core there follows by approximating both real parts in the closed real space. Taking the graph norm, or the ratio of the reflected to the original weight, proves the formula for $d$. In particular
\[
         (\log d)u_\epsilon(f)
                            =u_\epsilon(-\epsilon 2\pi i w_I^0 f')   \tag{V10}
\]
for tests compactly inside $I$. On Fock space $\log\Delta_c$ for the two currents is the sum over particles of these one-particle logarithms by O.2 and R.4. Vacuum Weyl vectors with these tests belong to its domain, by the exponential series.

## V.5. The limiting four-interval vector — proved

For a smooth real periodic $g$ define the stress tensor smearing on $\mathcal H_c$ in current coordinates by
\[
 T_\epsilon(g)=\sum_{m,l\in\mathbb Z} g_{\epsilon(m+l)}
                           \,{:}J_{\epsilon,m}J_{\epsilon,l}{:},
     \qquad T(g)=4\pi^2\sum_{\epsilon=\pm1}T_\epsilon(g).
\]
Normal ordering puts annihilators on the right of creators. The zero charges are zero on this space. We record
\[
 \begin{split}
   \|T_\epsilon(g)\Omega\|^2
           &=\sum_{n\ge2}\frac{n(n^2-1)}{12}\,|g_{-\epsilon n}|^2,\\
   [T(g),J_\epsilon^z(f)]&=2\pi i\epsilon J_\epsilon^z(g f').
 \end{split}                                                       \tag{V11}
\]
Indeed for $n\ge2$ the vector
\[
 v_n^a=\sum_{r=1}^{n-1}J_{\epsilon,-r}^a J_{\epsilon,r-n}^a\Omega
\]
has squared norm $\sum_{r=1}^{n-1} r(n-r)/2$ by the same-axis brackets. Different energies are orthogonal. The commutator follows by pairing each of the two modes with the mode $p$ of $f$, giving together $-p$ times the shifted mode in the unscaled $T_\epsilon$.

The computations with smooth smearing functions hold also on Weyl translates of the vacuum. For details one may start with finite mode cutoffs. For mixed creation and annihilation terms applied to an exponential vector the annihilator acts by a rapidly decreasing scalar. Summing over the other index uses rapid decay in the sum of indices of the two fields, with at most polynomial costs from their norms. For two creators or two annihilators the sum of absolute indices is already controlled. In particular the series converge on these vectors, and commute past a fixed Weyl unitary using its scalar shifts of the modes. The shifts are rapidly decreasing by smoothness of the test. Equivalently, for $J$ the sum of the two chiral fields with given real tests, conjugation by $e^{iJ}$ is obtained by the first and second iterated commutators with $iJ$ since the second is scalar, with the same convergence by the shift formula. Thus equalities of the first commutators with $J$ suffice for equality of the commutators with the unitary on these vectors. Symmetry of the stress pairings for real $g$ follows by conjugating the coefficients.

The vectors $v_n^z$ are spin invariant in the full space. To check, take perpendicular axes $a,b$. For $p,q>0$, $p+q=n$, (I8) gives
\[
                    \langle\Omega,J_{\epsilon,q}^b
                             J_{\epsilon,p}^b v_n^a\rangle=pq/2.
\]
For the explicit contraction, commute the $p$ mode through $J_{-r}^a J_{r-n}^a$, omitting $\epsilon$. The bracket at the first factor contributes $q/2$ for $r\le p$ by commuting its resulting mode of index $p-r$ to the right. For $r>p$ commute the $q$ mode through this resulting mode to get $(n-r)/2$. The bracket at the second factor gives zero if $r\ge q$, and $-(q-r)/2$ otherwise by commuting the $q$ mode through $J_{-r}^a$. These signs follow from the two antisymmetric spin indices in (I8). The last two sums cancel. Thus the overlap of $v_n^a$ and $v_n^b$ equals their common squared norm. This proves equality, then for arbitrary axes by a common perpendicular. Global rotations transform the axes, proving the assertion.

Let the endpoints of the four lattice arcs in (V4) converge after scaling to the endpoints of arcs $A,B,C,D$ of strictly positive lengths on the unit circle. Set
\[
                    w=w_A+w_C-w_B-w_D.
\]
We claim norm convergence
\[
                         \widehat q\ \longrightarrow\ T(w)\Omega.   \tag{V12}
\]
The expression on the right is a vacuum vector defined by (V11). Although each term of $w$ separately has jumps of the derivative, its alternating sum is continuously differentiable. At a common endpoint the derivative from the left and that from the right both equal $1$ or both equal $-1$. The piecewise smooth second derivative has bounded variation. Thus $|w_j|\le C(1+|j|)^{-3}$ by integration by parts, and the vector exists.

By (V5) it suffices to identify any subsequential limiting vector $v$ of $\widehat q$. We first determine its projection into $\mathcal H_c$. For an individual arc $I$ among the four, let $b$ be a selfadjoint linear combination of Weyl operators with $z$-current tests compactly supported in $I$ and $a$ such a combination in the open complementary arc. Take bounded selfadjoint lattice approximants $a_N,b_N$ with those localizations and strong convergence, as in R.5, using (32), (I7) and taking real or imaginary parts. Then by (R5)–(R7)
\[
   \lim 2i\Im\langle a_N b_N\Omega_N,z_{I_N}\rangle
                       =\langle a\Omega,(\log\Delta_c)b\Omega\rangle.             \tag{V13}
\]
Indeed first use the continuous cutoffs (R6) with uniform exponential tail for bounded approximants. In the limiting expression remove them by (V10) and the domain statement following it. A product of Weyl operators in a given region is included, since it reduces to a single Weyl operator times a phase.

For any smooth real $g$ agreeing with $w_I^0$ on a neighborhood of the supports in $b$ and vanishing near those in $a$, the last expression in (V13) equals
\[
                    2i\Im\langle ab\Omega,T(g)\Omega\rangle .
\]
In fact $T(g)$ commutes with $a$ there in the sense of the pairings just verified and has the same commutator with $b$ as $T(w_I^0)$. The latter stress operator has no pair creation or pair annihilation terms since $w_I^0$ has only modes $0,\pm1$. It kills the vacuum and on each particle number it is a sum of one-particle operators, by its normally ordered creation-annihilation formula. The commutator (V11) on the vacuum shows its negative on one-particle test vectors is the right side of (V10). Thus
\[
      [b,T(g)]\Omega=-T(w_I^0)b\Omega=(\log\Delta_c)b\Omega.
\]
For the last equality the particlewise sums agree on each tensor power of a supported test vector and the exponential series converges with these sums applied. This proves the pairing identity. A choice $a$ or $b$ equal to the identity is allowed.

Take real chiral tests vanishing near all four endpoints. Split the corresponding Weyl unitary into factors for the four arcs, whose groups on disjoint arcs commute. Its real and imaginary parts are real linear combinations of products of selfadjoint real and imaginary parts of those factors. The same lattice approximants for those products can be used for each of the four terms in (V4), grouping them on the two sides as in (V13). For $g$ at each arc use the same compact smooth mollification of $w_I$ with support shrinking to zero, normalized to preserve the three Fourier modes $0,\pm1$ in the region of agreement. More explicitly one can use a real even kernel supported in $(-\delta,\delta)$ of mass one and Fourier coefficient one at $1$, with uniformly bounded $L^1$ norm. Combine dilates of a fixed smooth even probability density at scales $\delta/2,\delta$ by two coefficients summing to one. Their Fourier coefficients at $1$ differ by order $\delta^2$ by Taylor expansion for a density of positive second moment, so the solving coefficients stay bounded. Thus for sufficiently small $\delta$ this smearing equals the exact smooth weight on the prescribed inner supports and vanishes on the outer ones. Adding with signs in (V13) and sending $\delta$ to zero now uses (V11) for the combined $w$ by dominated convergence. Subtracting vacuum means makes no change in the imaginary pairings. We conclude
\[
           \Im\langle X\Omega,v-T(w)\Omega\rangle=0
\]
for the two selfadjoint parts $X$ of all these Weyl operators.

The same holds for arbitrary smooth real tests by the finite-point cutoff in §6.3, using strong continuity in the one-particle norm. The Weyl operators on $\mathcal H_c$ act irreducibly. For example all finite collections of oscillator coordinates and their momenta are included, with scalar commutant on those factors, and their finite occupation vectors are total. Thus the identity holds for all bounded selfadjoints there by bounded strong approximation as in §7.1. Applying it to the two selfadjoint combinations of a matrix unit between the vacuum and any orthogonal vector shows that the projection of $v$ onto $\mathcal H_c$ is $T(w)\Omega$, since both have zero vacuum component.

Finally there are no other components. The difference $v-T(w)\Omega$ is spin invariant and of one-step sign $+1$ by V.3 and the calculation for $v_n^a$. On each finite energy space of that sign, the two commuting zero-mode spin triples in (I8) have integral weights $-(k+j)/2,-(k-j)/2$ by I.3. In the decomposition into products of irreducible spins, a diagonal singlet occurs only for two equal spins. Indeed such invariants correspond to intertwiners from a dual spin to the other factor. In the equal-spin case the normalized singlet has weight-zero pair coefficient of modulus $1/\sqrt{2l+1}$ for the integer spin $l$, by the alternating sum $\sum_{r=-l}^l(-1)^{l-r}|r,-r\rangle$. This is nonzero. Equivalently, these facts follow by the usual raising and lowering matrices on each factor, decomposing one spin first and the commuting spin on each multiplicity space. The zero-weight-pair projection preserves the summands. It is therefore injective on the singlets and equals the projection onto $k=j=0$. This proves (V12).


## V.6. Uniform comparison of capacities — proved

Write $C_N(n)=\|\widehat z_{[1,n]}\|^2$ in this appendix. We will prove a little more than (V1). Uniformly for even $N\ge2n$ there are constants $C,\gamma>0$ such that
\[
 \begin{split}
     C_N(n)&\le C\log(2+n),\\
     |C_N(n)-C_m(n)|&\le C(n/m)^\gamma
                          \quad(N\ge m\ge2n,\ m\text{ even}).       \tag{V14}
 \end{split}
\]
Also, as $\min(n,l)\to\infty$, for $n,l\le N/2$ with $n/l$ bounded above and away from zero,
\[
 C_N(n)-C_N(l)=\tfrac13\log\frac{\sin(\pi n/N)}{\sin(\pi l/N)}+o(1).
                                                                    \tag{V15}
\]
Consequently, setting $C(n)=\lim_{N\to\infty}C_N(n)$, we get, as even $N\to\infty$,
\[
 \sup_{1\le n\le N/2}
  \left|C_N(n)-C(n)-\tfrac13\log\frac{\sin(\pi n/N)}{\pi n/N}\right|\to0 .        \tag{V16}
\]

We give details of the endpoint cancellation. Write $\widehat z_{a,b}$ using endpoints between sites as in J.4. At the left endpoint of an interval in coordinates $[0,n]$, with the label $0$ a bond, put
\[
           E_s=\tfrac12(\widehat z_{0,u}+
                         \widehat z_{0,s}-\widehat z_{u,s}),\qquad
                                  u=\lfloor s/2\rfloor .
\]
At the right endpoint use the same rule in the reflected coordinate. At the initial split of the block, if $n$ is odd take one of the two midpoints rounded up to use the very same splitting bond from the two ends. Then exactly $\widehat z_{0,n}=E_n^{\rm left}+E_n^{\rm right}$. For $s\ge8$, put $u'=\lfloor u/2\rfloor$. We have the particularly simple identity
\[
        E_s-E_u=-\tfrac12\widehat q(0,u',u,s).                    \tag{V17}
\]
The points indicated are in order starting at the corresponding end, with $q$ as in (V4). This follows by substituting the three terms twice and using purity. Iterate until $s<8$, keeping the bounded-size final $E_s$. This decomposes the full centered vector as two sums over geometrically decreasing lengths. All terms have bounded norm. For the terminal terms the low-energy estimate in (V5) holds by the last bounded-interval estimate of J.4, and the high-energy one holds by enlarging the constant. Thus (V8) holds also with these terms. Summing first over the smaller length for each larger one proves the first bound of (V14). The same estimates hold if the top at a given endpoint is any fixed linear combination, with bounded coefficients, of quartets on comparable scales.

Here are two further estimates on the inner products in the resulting sum of squares.

1. For two terms located at the same endpoint with maximum scale $s$, their inner product on the $N$ and $m$ rings differs by at most $C(s/m)^\kappa$ for $N\ge m\ge 2n$, for some $\kappa>0$. Indeed their joint support for computing this product requires only the marginal of the arc of size $s$. In (V4) replace $z_D$ by $z_{ABC}$ when $D$ is the long exterior. Use canonical purifications of that marginal, with vector distance at most $C(s/m)^{\gamma'/2}$ by (66) and §4.2. All the vector expressions just described are preserved under isometries of the purifying system. For each quartet the fourth moment bounds for its two $L$ vectors persist, since the purifying system is contained in the long party. In more detail, for the second pair the large party consists of the rest of the size-$s$ arc and the entire purifying system. Any two purifications give densities on that pair related by an isometry between the Schmidt supports in the ancillary space. Zero eigenvalues make no contribution to (J1). Thus (J3) and bounded norms give the claimed bound, also after centering. The terminal terms obey the same conclusion by J.4. For two terms at **opposite** endpoints the same reasoning gives $C(n/m)^\kappa$, using the full $n$-site arc.
2. For opposite endpoints and $s$ the larger of the two term sizes, the absolute inner product on either ring is at most $C(s/n)^\kappa$, decreasing $\kappa$ if needed. We need prove this only when $s\le n/4$. We include an argument that works regardless of the amount of exterior beyond the $n$-site block.

First, two contractions supported on the respective arcs at opposite ends of length at most $s\le n/4$ have covariance of modulus at most $C(s/n)^{\kappa_1}$. Use (16) with length scale $n$ in place of $N$ in the time multiplier, i.e. with energies $nD_H/v$. The commutator error is exponentially small in $n$ by (14), since both support sizes are at most $n$ and both separations at least $n/2$. The vacuum term gives the product of means. Below scaled energy $R=\sqrt{n/s}$, off the vacuum, each transition vector has norm at most $C(sR/n)^{\gamma'}$ by the first line of (J4) at $r=n/R$ (shrink $R$ by a constant if needed for rounding). Use Cauchy–Schwarz in (16) and boundedness of $p$. Above $R$ use the supremum of $|p|$ there, by the same inequality. This costs at most $C\exp(-c R^{2/3})$. This proves the claim without a rank factor.

Each centered term at scale $s$ can be approximated on the vacuum by a centered operator on the same arc of norm at most $C/u$ with vector error at most $Cu$ for $0<u\le1$. In fact in $L_{A,C}$ take the difference quotient in V.3 on $A,C$. In $L_{B,D}$ move the two exterior powers as follows, by the Schmidt identity on the vacuum,
\[
 \rho_B^{-iu}\rho_D^{-iu}\rho_{BD}^{iu}\Omega_N
    =\rho_B^{-iu}\rho_{AC}^{iu}\rho_{ABC}^{-iu}\Omega_N .
\]
First move the rightmost power to $AC$, commute it past the power on $D$, then move that power to $ABC$. Thus every factor on the right is on the short span. The error estimate follows from the fourth moments in J.3. For the terminal terms use the difference quotient of the single logarithm with bounded fourth moment. After centering, apply the covariance bound to these approximants and take $u=(s/n)^{\kappa_1/3}$, using the uniform vector norms. This proves item 2.

For any fixed pair of term sizes $s'\le s$, at the same endpoint, interpolate the estimate of item 1 with (V8), by taking the geometric mean of the two bounds. For opposite endpoints take instead the geometric mean of the bounds from items 1, 2 and (V8). In either case the difference of inner products is bounded by
\[
                    C(s/m)^{\kappa_2}(s'/s)^{\kappa_2}
\]
for some $\kappa_2>0$. Summing over $s'$ and $s$ on the two geometric scales proves the second assertion of (V14).

## V.7. Comparing two macroscopic intervals — proved

First assume $n/N\to x\in(0,1/2]$, $l/N\to y\in(0,1/2]$. For either block $I$ use the same integer $a\sim dN$ for a fixed small $d>0$ and put
\[
        Q_I(a)=\widehat z_I-E_a^{\rm left}-E_a^{\rm right}.
\]
We show, uniformly as $d$ decreases, that the difference of capacities for the two blocks is the difference of the two $\|Q_I(a)\|^2$ up to an error whose limsup is $O_{x,y}(d^\gamma)$ for some $\gamma>0$. It suffices to take $d$ on a geometric sequence tending to zero.

For detail, choose $b=\lfloor b_0 N\rfloor$ with $0<b_0<\min(x,y)/8$. The two vectors $Q_I(b)$ are fixed linear combinations of centered quartets with all arc lengths comparable with $N$, constants allowed to depend on $b_0,x,y$. In fact the coefficients in $\widehat z_I-E_b^{\rm left}-E_b^{\rm right}$ annihilate every assignment of an edge between two endpoints $i,j$ to $v_i+v_j$. Use the five-point argument of J.4 on these six points. To see the extension to six, the solutions on any five points are given by unique vertex labels, and on four common points the labels coincide by the three-edge reconstruction. Thus these are all the solutions. Linear algebra gives a fixed combination of the quartet relations. All the relevant points here have pairwise distances bounded below by a fixed multiple of $N$.

Decompose both $E_b$'s identically at each end of both blocks by (V17), and choose $a$ to be the size after $j$ steps, $d=b_0 2^{-j}$. At fixed $j$, $a/N\to d$. In comparing the full squared norms, terms within each single-endpoint sum starting at $b$ cancel exactly by translation and reflection invariance. The same is true for these sums stopped just before $a$ in the two squared norms of $Q_I(a)$. Cross terms of the two endpoint sums involving a scale at most $a$ are small. Indeed items 2 and (V8), taking a geometric mean, bound a pair of sizes $s'\le s$ by $C_{x,y}(s'/N)^\kappa$ for some $\kappa>0$. Summing first over $s\ge s'$ costs only $C\log(2N/s')$, and the sum over $s'\le a$ is $O_{x,y}(d^\gamma)$ for a smaller positive $\gamma$. The cross terms of $Q_I(b)$ with the omitted scales are likewise bounded by (V8) and the fixed-combination assertion. This proves the desired cancellation.

For fixed $d$ we can pass to the limit in $Q_I(a)$ by the same six-point expression and (V12). For the block $[0,x]$ in circle units the result is $T(g_{x,d})\Omega$, where
\[
 \begin{split}
 e_d(t)&=\tfrac12\big(w_{[0,d/2]}(t)+w_{[0,d]}(t)-w_{[d/2,d]}(t)\big),\\
 g_{x,d}(t)&=w_{[0,x]}(t)-e_d(t)-e_d(x-t).
 \end{split}                                                       \tag{V18}
\]
Here the symbol $e_d$ denotes an endpoint function only in V.7–V.8. The use of whichever complementary interval represents each edge makes no difference. Indeed $w_I-w_{I^c}=w_I^0$ has only modes $0,\pm1$ and makes no contribution on the vacuum. Thus a linear combination of alternating weights from (V12) gives (V18) in all contributing modes. These combined functions have continuous first derivative, so the squared norms are finite by (V11).

## V.8. Evaluation of the difference and conclusion — proved

We prove for fixed $0<x\le1/2$ that
\[
    \|T(g_{x,d})\Omega\|^2=\tfrac13\log\frac{\sin(\pi x)}{d}
                                        + c_0 +o(1)\quad(d\downarrow0)           \tag{V19}
\]
with the same finite $c_0$ for all $x$. Put $c=\cot(\pi x)$, $\chi=2\pi x$, $z_k=e^{-ik\chi}$. The Fourier coefficient of $(\partial_t^2+4\pi^2)w_{[0,x]}$ at $k\ge2$ is
\[
                   N_k=1+z_k+i c(1-z_k)/k .
\]
Indeed the two derivative jumps each give a delta mass of one, and the interior contribution is $-2\pi c$ on the interval. By (V11) a function with these numerators truncated to $2\le k\le R$ (and conjugate modes) contributes
$\frac16\sum_{k=2}^R k|N_k|^2/(k^2-1)$ to the squared norm. Put $f_k=(1-\cos(k\chi))/k$. Direct expansion gives
\[
       \frac{k |N_k|^2}{2(k^2-1)}
           =\tfrac12(1+c^2)(f_{k-1}+f_{k+1})-c^2 f_k.
\]
Here $(1+c^2)\cos\chi=c^2-1$ and $(1+c^2)\sin\chi=2c$. Thus
\[
 \frac16\sum_{k=2}^R \frac{k |N_k|^2}{k^2-1}
    =\tfrac13\left(\sum_{k=1}^R f_k-1\right)+O_x(R^{-1})
    =\tfrac13\big(\log R+\gamma_{\rm E}+\log(2\sin(\pi x))-1\big)+o(1).
                                                                    \tag{V20}
\]
The lower endpoint constant is $c^2 f_1-(1+c^2)(f_1+f_2)/2=-1$. In the last equality $\gamma_{\rm E}$ is Euler's constant, and the cosine sum is obtained by taking the radial limit of the power series for $-\log(1-z)$, with convergence on the circle away from one by partial summation.

We check explicitly that replacing the sharp cutoff $R=\lfloor 1/d\rfloor$ by (V18) changes (V20) by a number tending to a constant independent of $x$. We have
\[
  (\partial_t^2+4\pi^2)e_d(t)=\delta_0+d^{-1}r_d(t/d)
\]
where $r_d$ is zero off $[0,1]$ and equal on its two halves respectively to $b_d+a_d,b_d-a_d$, with $b_d=-\pi d\cot(\pi d)$ and $a_d=-\pi d\cot(\pi d/2)$. This follows by the same jump calculation. Thus $r_d$ differs by $O(d^2)$ on the two halves from the step function $r$ with values $-3,1$. Writing $h_d(v)=\int r_d(t)e^{-2\pi i vt}\,dt$ and likewise $h$ for $r$, the new numerator is
\[
            -h_d(kd)-z_k\overline{h_d(kd)}+i c(1-z_k)/k .
\]
Both transforms are $O((1+|v|)^{-1})$, and their difference has the additional factor $O(d^2)$. Hence in the difference of squared norms we can replace $h_d$ by $h$ at cost $O_x(d^2\log(2/d))$. Since $h(0)=-1$, all terms involving $i c(1-z_k)/k$ in this difference tend to zero by dominated convergence, with summable bound $C_x/k^2$. One may also replace $k/(k^2-1)$ by $1/k$ in the remaining difference by the same argument.

The nonoscillatory part of the difference therefore tends to
\[
                \frac13\int_0^\infty
                     (|h(v)|^2-1_{\{v\le1\}})\,\frac{dv}{v}.
\]
Indeed these are Riemann sums of mesh $d$, with uniformly negligible tails by $h(v)=O(1/v)$ at infinity and $h(v)=-1+O(v)$ at zero. The oscillatory part is the analogous sum with $h(v)^2$ in place of $|h(v)|^2$ and factor $\overline{z_k}$ before taking real parts. It tends to zero. On compact subintervals of $(0,\infty)$ split at one and use bounded variation of the integrand and bounded geometric partial sums for fixed $x$. The tails are controlled as before. This proves (V19).

In the difference of the regulated norms both $c_0$ and $\log d$ cancel. By V.7 this proves (V15) for macroscopic proportions. When $n/N\to0$ and $l/n$ stays bounded above and below, pass to a subsequence where $l/n$ has a limit. Compare first to an even ring of size $m\sim Bn$ with $B$ large and fixed. By (V14) the errors are $O(B^{-\gamma})$ with constants depending on the ratio bounds. The macroscopic result on that ring tends to $\tfrac13\log(n/l)$ up to $O(B^{-2})+o(1)$ by the sine expansion, which is also the desired expression up to these errors. Let $B\to\infty$. This proves all of (V15) by subsequences.

Take $l=\lfloor n/2\rfloor$ successively until a bounded length remains. The main terms in (V15) telescope, the error per step tends to zero uniformly with length, and there are $O(\log n)$ steps. For example, stop first at a large fixed length where every preceding error is at most an arbitrarily small $\varepsilon$, and use (V14) for the remaining length. Since $2n\le N$ implies $2n\le N\sin(\pi n/N)\le\pi n$, this proves (V1). To obtain (V16), the limit defining $C(n)$ exists by (V14). For $n/N\to0$ that bound gives the claim immediately. For positive limiting fractions, use (V15) at $l=\lfloor u n\rfloor$ with $u\in(0,1)$ fixed, and also on arbitrarily large comparison rings at the same lengths. The remaining error $|C_N(l)-C(l)|$ is $O(u^\gamma)$ by (V14), and $\sin(\pi l/N)/(\pi l/N)\to1$ uniformly as $u\downarrow0$. This proves (V16).

**Numerical.** `tests/variance.py` checks (V2)–(V3) at the resolvent level, (V7), and the decomposition of gradients. `tests/chart.py` checks (V9)–(V11), including the chiral signs, the perpendicular spin contractions, the first endpoint increment on expanding circles and a sum of the limiting covariances per doubling. `tests/capacity.py` checks the local realization of both logarithmic derivatives and the sharp and smooth cutoffs in (V18)–(V20). A trial threshold for the spread of renormalized values of $2d$ failed at $d=1/64$. The test uses a tolerance allowing the logarithmic factor from the weighted sum. No such numerical threshold is used in the proof. See the corresponding files in `output/`.

