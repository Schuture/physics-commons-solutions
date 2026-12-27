# Ordinary continuous disorder and an additional sequence of weak pulses

**Proved for the family below.** This appendix gives a finite-range periodically driven spin chain with independent longitudinal disorder of bounded density, iid bounded-density bonds separated from zero, and a uniform nonzero kick. It adds weak, independently disordered rotations to the two-layer period. At small enough couplings there is a complete family of exponentially quasi-local conserved spins, with no hypothesis on the level statistics. In fact we prove an interval gap and velocity bound. The extra drive has a specified time dependence at arbitrarily fine time scales, including inverse rotations. I do not derive this conclusion for the two-layer chain by dropping the extra pulses.

The argument uses the **geometric and counting lemmas** of De Roeck, Hannani and Huveneers (DHH), [arXiv:2612.37679v1](https://arxiv.org/pdf/2612.37679v1), detailed in [INTERVALS](INTERVALS.md), and the proofs in [LANDSCAPES](LANDSCAPES.md), [LONG_TIME](LONG_TIME.md) and [CURVATURE](CURVATURE.md). It does not invoke a conditional localization theorem with an unverified assumption. The small-gap estimate here uses two ways to see a pair of states with a local perturbation. Its diagonal expectations can differ, or it can have a transition matrix element between the two states. The second possibility is important even for two entangled qubits.

## 1. Statement and scales — **proved**

Use the convention of NOTES §1, with period one. Write \(T=\log(1/\gamma)\), \(0<\gamma<\gamma_0\). Take independent uniform \(h_x\) on \([-\pi,\pi]\), uniform \(g_x=g\) and independent iid \(J_e\) uniform on \([j_-,j_+]\), independent of the fields. For example take
\[
     \gamma/20<g<\gamma/10,\qquad
     \gamma^2/20<j_-<j_+<\gamma^2/10 .                           \tag{B1}
\]
The period is
\[
    U=P\,e^{-i g\sum_x X_x}
             e^{-i(\sum_x h_x Z_x+\sum_e J_e Z_e Z_{e+1})},
\]
where \(P\) is the extra pulse of §2. Its random parameters are sampled just once. The schedule can have translation invariant law. The static diagonal starting point has exact local integrals \(Z_x\). The assumptions specify an open family in the strength, distribution and pulse parameters displayed here and in §2. They do not give an open ball of arbitrary changes of the waveform. In particular the very small rotations at large interval sizes play a role in the proof.

**Theorem B.** For sufficiently small \(\gamma\), almost surely there is a trace-preserving automorphism \(\mathcal W\) of the completed local algebra. It and its inverse take local observables to observables with exponential tails in distance in operator norm, with a random onset. Its spins \(Q_x=\mathcal W(Z_x)\) are exactly stroboscopically conserved commuting involutions. Every nonempty product on distinct indices has trace zero. The time means converge in operator norm for every quasi-local observable \(O\), with
\[
        E(O)=\mathcal W\mathcal D\mathcal W^{-1}(O),\qquad
        \mathcal D=\text{projection onto the original diagonal algebra}.
                                                                    \tag{B2}
\]
In particular this gives the whole invariant algebra. Almost surely
\[
    \mathcal M_x=\tau(E(Z_x)^2)>0\quad\text{for every }x .
\]
For constants \(C,c>0\), outside a set of sites of upper density at most \(C\gamma^c\) along centered intervals,
\[
       \|Q_x-Z_x\|\le C\gamma^{\beta/2},\qquad
               \sup_{n\in\mathbb Z}(1-C_x(n))\le C\gamma^\beta,    \tag{B3}
\]
with \(\beta<1\) the fixed exponent of INTERVALS. The probability of violating the second estimate at any given site is at most \(C\gamma^c\), uniformly in finite volume and on the line.

Here is the auxiliary conclusion on which these results rest. On a free interval \(B\) use the **untransformed** period, with all complete pulse lists assigned to subintervals of \(B\) as specified below. Write \(n=|B|\). The tested real coordinates are the \(h_x\) and the scalar controls \(u\) of the loops in §2. For a coordinate \(y\) its support means the site or assigned interval, regardless of cancellations. For eigenvalues \(z_i=e^{-i\phi_i}\) define
\[
 m_B=\min_{i\ne j}\min\left\{
        |z_i-z_j|,\ \max_{y}\left|\partial_y(\phi_i-\phi_j)\right|
                                \right\}.                           \tag{B4}
\]
Use local lifts and set \(m_B=0\) at multiplicity. We prove, with fixed \(p,b>0\),
\[
                   \Pr(m_B<\gamma^{pn})
                              \le\gamma^{b(1+\log n)}              \tag{B5}
\]
for every interval. This test includes no information about the position of the coordinates attaining the maximum. We will derive local information on the coordinates in certain smaller boxes.

**Organization of the induction.** The following exponents in powers of \(n\) have separate uses.
* Above \(n^{.36}\), three disjoint smaller boxes failing (B5)'s test are already improbable enough, since \(3\cdot .36>1\). With at most two disjoint failures we can hit all failures by two sites.
* Away from those sites we can use interval diagonalization with metaspins of length at most \(\lceil n^{.38}\rceil\). We use the curvature estimate to carry the diagonal information from that exterior to the actual period. This leaves freedom in balls of radius \(H=\lceil n^{.40}\rceil\) about the two sites.
* The cost of testing a full matrix algebra on one such ball is at most \(\exp(C T H^2)\). It suffices to control all gaps. If the two sites are at least \(n^{.86}\) apart it also suffices to separate states by their expectations on individual balls.
* For the remaining derivative test, one random probe on each interval of a length of order \(n^{.92}\) is used. Its direction can be sampled independently after omitting one rotation much smaller than the gap just proved.

All unspecified positive constants in bounds below are uniform for sufficiently large \(T\), including the constants in the exponents. We may decrease positive exponent constants a fixed number of times. The cutoff \(n_*\) from which large-\(n\) arguments apply can be arbitrarily large but is fixed independently of \(T\). We first fix the dimensionless constants from the spatial construction and the powers \(p,b\). All uses of “sufficiently large” in the induction can then be met by \(n\ge n_*, T\ge T_0\). In particular factors polynomial in \(n\) can be absorbed in \(e^{cT n^\sigma}\) for fixed \(c,\sigma>0\), and even \(C^n\) can be absorbed in \(e^{cTn}\).

## 2. Two kinds of control — **proved**

Use time \(1/4\) each for the diagonal and transverse factors and the remaining \(1/2\) for \(P\). Use increasing lengths \(m\), and at each length the \(m\) rounds of LOOPS §2, with disjoint intervals assigned to a round. One can condition on any fixed choices of the cyclic offsets there. In particular all the probability arguments hold **uniformly** in those choices. Given the choices, all randomness assigned to distinct intervals is independent. We also use independent random coordinates within each interval, apart from the explicit re-use of angles to undo a rotation. Controls on disjoint intervals running simultaneously are ordered arbitrarily in taking products.

On \(I\) of length \(m\), start with the first kind of control below, followed by the list of the second kind. Each complete loop acts by
\[
                 C^* e^{-i w u Z_{\min I}} C,\qquad
                    u\sim{\rm Unif}[-1,1],                        \tag{B6}
\]
with a new independent \(u\) at every occurrence. Both kinds use just site and nearest-neighbor Hamiltonian terms in **physical** time. The variable \(u\), including its scale \(w\) in taking derivatives, is one of the coordinates of (B4).

1. **A random direction.** Use one such loop. Choose \(1/2<\lambda<2\) and
   \[
         w=\gamma^{40m+\lambda m^{25/23}} .
   \]
   In \(C\) run through the adjacent pairs from right to left. At each pair take two successive copies of a fixed list of all fifteen nonidentity two-site Pauli strings. For \(m=1\) take two copies of the three one-site strings. On each successive axis rotate by an independent angle uniform on
   \([-\omega_m,\omega_m]\), \(\omega_m=\gamma^8(1+m)^{-10}\).
   The directions' angles are additional disorder variables. We never test derivatives in those variables.
2. **A spanning list.** Use LOOPS §2, (V6)–(V8), with every edge mark equal to one and
   \[
              \epsilon_m=\zeta e^{-16m},\quad
              \gamma^8/2<\zeta<2\gamma^8,\qquad
              w=\epsilon_m^{16m}.
   \]
   In particular for each Pauli string other than the identity we use all sign choices for the angles \(\pm\epsilon_m\) along its path. There are at most \(16^m\) loops, each with at most \(4m+1\) elementary operations.

For clarity, the reduction giving the paths for both lists starts at the right end of a target string. On a nonidentity last pair send the pair to \(Z\otimes1\), up to sign, and move one step left. Skip an identity pair. A pair of anticommuting strings can be interchanged up to sign by a quarter turn about their product times \(i\). For distinct commuting nonidentity strings, a string anticommuting with both exists. In binary Pauli coordinates these are two independent linear equations for a nondegenerate symplectic form, or one can check the fifteen choices directly. Thus two turns suffice, also at \(m=1\) using one site. Reversing the reduction gives the desired Heisenberg direction. In particular the **fixed** list of kind 1 realizes every Pauli other than the identity up to sign by choosing the angles to be \(0,\pm\pi/4\), for evaluation of a polynomial only. Each turn is selected in its own copy of the list at its pair. Physical sample angles remain small.

For the first kind allot \(10^{-3}(1+m)^{-6}\) per elementary rotation and for the second \(e^{-8m}\). With the normalized \(2\sin^2\) profile of LOOPS, this takes total time at most
\[
    \sum_{m\ge1} m\left[61m\,10^{-3}(1+m)^{-6}
                       +(4m+1)16^m e^{-8m}\right]<1/2 .
\]
For example use \(\sum m^{-4}\le 1+1/3\) and \(16e^{-8}<1/100\). The per-site strength is bounded by \(C\gamma^8\) and tends to zero at accumulation. Fill unused time by zero. The same estimate holds if any entire loops are omitted. LOOPS §2.1, using PULSES (U9), proves that the finite-box convention converges in norm on local observables to the infinite-chain dynamics given by the physical terms. None of the auxiliary boxes require modifying the infinite drive.

**Effective profile for estimates.** A complete loop has exactly the same period action as the rotation of angle \(wu\) about \(C^* Z_{\min I} C\) in its central time slot, with idle time in place of the preparation and its inverse. We use this second description in the interval argument only. Assign the resulting operator to \(I\), also for angles zero. Its instantaneous norm and the norm of its \(u\)-derivative are at most \(\gamma^{20m}\) for small \(\gamma\). The integrated sum of all such norms at a fixed length through any given site, counting all slots and their own derivatives, is bounded by \(\gamma^{15m}\). Indeed the duration factors at the center cost at most \(2\cdot 10^3(1+m)^6\) or \(2e^{8m}\), and the number of slots through a site is at most \(m(1+16^m)\).

For \(u\), use the left generator \(A_y=i(\partial_y U)U^*\), the axis in (B6) times \(w\) conjugated by the later gates. For \(h_x\), use the right generator \(A_y=i U^*\partial_y U=Z_x\). The generator in each convention is independent of that coordinate, and
\[
    \partial_y\phi_i=\langle i|A_y|i\rangle,\qquad
    \|A_y\|\le1,\qquad A_y^2=w_y^2\,1,\quad 0<w_y\le1             \tag{B7}
\]
where \(w_y=1\) for fields. This holds in all the restrictions retaining the coordinate. A spectrum in a fixed box is simple almost surely, also after cuts giving a product of boxes. For instance by PULSES §2, (U5), the kick including the physical pulse has nonzero leading principal minors for small \(\gamma\), uniformly under these deletions. Thus the discriminant is a nonzero Laurent polynomial of the independent fields by (W10) in WEAK_LINKS, and (W11) gives simplicity. This argument applies to the full product on the box with the indicated terms deleted. All finite assertions below can ignore this common null set.

### 2.1. Two quantitative facts about the lists

For a contraction \(O\) on an assigned interval of length \(q\) in a volume of length \(n\), there is a linear combination of \(1\) and the \(A_y\)'s of its spanning list, with coefficient sum at most
\[
                e^{C T q^2},                                      \tag{B8}
\]
equal to \(S O S^*\) with \(S\) the common suffix of the list. Moreover
\(\|S-1\|\le C n\gamma^{15q}\), counting even gates disjoint from that interval. In fact up to the end of the list the representation is exactly (V11) of LOOPS, and expressing it in the scaled generators costs one extra \(1/w\). Later gates have length at least \(q\) and the estimate follows by summing their angles. The coefficients up to this common suffix are identical in any two periods retaining the whole list with the same parameters on it, since only the other slots within that list enter the calculation. The claim also holds with disjoint gates of a round placed after the list. In particular the approximation error for \(O\) is at most \(2 C n\gamma^{15q}\), with **no** amplification by the coefficient bound.

For kind 1 let \(D\) be a linear functional on matrices on its interval, fixed independently of the angles in \(C\), with \(|D(P_0)|\ge v>0\) on a nonidentity Pauli. Then
\[
     \mathbb E_C |D(C^*Z_{\min I}C)|^{-1/8}
                    \le v^{-1/8} e^{C_1 m(T+\log(m+1))}.           \tag{B9}
\]
Indeed each angle has trigonometric degree at most 2 in this expression before taking absolute values. With all angles at evaluation points giving the indicated Pauli, start with modulus at least \(v\). Reveal the true angles one at a time, leaving all future angles at their evaluation points. For a fixed preceding value of modulus \(b_0>0\), the conditional probability of a new modulus less than \(s b_0\), \(0<s<1\), is at most \(C\omega_m^{-1}s^{1/4}\). This follows by the single-variable interpolation in (W11) using the bound **on the whole circle**, since evaluation may lie outside the sampling interval. Indeed there are five interpolation nodes after multiplying by a monomial of degree two. Integrate the tail of the negative eighth power of the ratio to get an expectation at most \(1+C\omega_m^{-1}\). Iterate at most \(30m\) times. In particular no exposed intermediate value is zero on a set of positive measure.

## 3. What is needed from the interval construction — **proved using the same DHH lemmas as INTERVALS**

### 3.1. The input and tests

Keep the spatial notation of INTERVALS §§3–7. These sections give an algorithm with local treatment tests and an estimate (I31) **even in the absence of any probability bound on the treatment tests**. We detail all changes for (B4).

In the effective description gauge the strong fields to a constant as in (I4), with \(q=4\mathbf1_{[0,1/4)}\), \(b(s)=\int_0^s(q-1)\); now \(|b|\le 3/4\). The periodic generator has the form
\[
                   D_h+\sum_I V_I(s),\qquad
       \|V_I\|_\infty,\ \operatorname{Lip}_y V_I\le\gamma^{|I|}.  \tag{B10}
\]
Here \(D_h=\sum h_x Z_x\). Assign the bare bonds to their **two-site** intervals in \(V\), and the rotated transverse kicks to their **one-site** intervals. The bound follows from (B1), since a field derivative of the rotating frame on a term costs at most \(3/2\) times its norm, and (B6)'s effective slots obey the stronger bounds of §2. Terms on the same interval at different times form one profile, including the diagonal bond and any pulse assigned to that pair. These bounds are on individual coordinate variations and hold also for all h-varying frame terms. A term uses only parameters supported inside its assigned interval.

Expand each \(V_I\) using its \(4^{|I|}\) matrix units, as in DHH (7.6)–(7.9). This uses their full scale-zero diagram set. For the rest of INTERVALS use no surviving bare bonds, no padding, and no omission of endpoint kicks. Thus (I13) uses only partition energies and extracted diagonals. Before the first treatment the partition energies are just \(h_x Z_x\). In the proof of (I22) the scale-zero restriction is precisely the gauge of the effective period keeping **whole assignments** contained in the interval. All changes of frame and restrictions in (I5)–(I16), (I19)–(I23) apply. In particular the estimates on weighted coefficients do not differentiate the time profile of an initial term in time. In per-coordinate estimates a \(u\) with interval \(I\) can use any one fixed site of \(I\) as the location in bounds on sums, since every dependent diagram contains \(I\). Only one member of any family of disjoint treatments or partition energies can depend on that coordinate.

Take the constants \(K,\beta,\delta,a,s_*\) from INTERVALS §§3–4 with \(a=1/(10^4 K)\), and put
\[
           \varepsilon=\gamma^{s_*},\qquad p=\frac{s_*a}{2K}.
\]
For a proposed treatment at scale \(i\) use (I17) with \(m_B\) of (B4) on the two physical intervals \(B=J_2,J_3\), with their actual contained coordinates. Their lengths \(l\) satisfy \(2L_i\le l\le K L_i\), so
\[
                     \gamma^{p l}\ge 2\varepsilon^{aL_i}           \tag{B11}
\]
for small enough \(\gamma\). Thus failure implies a failure of the test in (B5) on at least one such \(B\). This implication will only be used on boxes already covered by induction, or in a region known to avoid failures.

The two-point estimate for a singleton in INTERVALS §5 still uses its field. For a metaspin it can use any \(y\) of (B4) with support contained in the chosen \(B=J_3\). The proof of (I24) uses only that support condition. Equation (B7) gives the same unit bound on physical period variation and the same projection estimate on velocity variation in (I25), as the generator is fixed on the line of that variation. In the integration over the block take **all** fields and scalar controls supported inside that block. Their number is at most \(C^{|B|}\). Thus (I25), (I28) hold with \(C^{|B|}\) in place of \(C|B|\). In each of the six ordered groups of DHH Proposition 4 (§12.2), the boxes are disjoint with total length at most \(2K|g_{\rm diag}|\), where \(g_{\rm diag}\) denotes the central diagram, and the earlier terms in the order are independent of the variables integrated. This added cost is at most \(C_K^{|g_{\rm diag}|}\), already allowed in (I29). It is harmless in the type I union bound (I27) as well, by decreasing \(\varepsilon\). The class counts and pruning in INTERVALS §6 have the same initial label set as in DHH. The number of angles does not enter these counts because there is a single initial matrix-unit profile per label on \(I\).

In particular (I31) holds, giving input 1 of LANDSCAPES, with fixed \(\gamma^{b_0 L_i}\) probability bound for some \(b_0>0\). Its event on an interval depends only on the disorder assigned to its subintervals. The proof can even condition on the directions of kind 1. We only need the unconditional bound with the schedule fixed. The hypothesis for a current triad estimate is the prior local good event in INTERVALS §4.1, including (B4)'s treatment conditions at **previous successful** treatments. Equations (I25)–(I31) estimate intersections with this prior event, with no division by its probability. They do not suppose that it is likely.

At nontermination use the exact diagonalizer \(W\) of INTERVALS §8 and (T7)–(T8) of LONG_TIME. The term \(D_{\rm nn}\) there is absent, every nearest-neighbor term now being treated in \(V\). We also need the following consequence.

### 3.2. Detecting a difference of labels locally

Suppose this construction on a fixed interval does not terminate and every metaspin has length at most \(r_0\ge1\). Almost surely, for **any** two labels in the resulting eigenbasis that differ at a site \(x\), there exists a coordinate \(y\) supported within distance \(C_K r_0\) of \(x\) such that
\[
                   |\partial_y(\phi_\sigma-\phi_\tau)|
                                      \ge \gamma^{C_K r_0}.       \tag{B12}
\]
Here and below a statement “almost surely” on an event discards a null subset, without an assertion of independence from that event.

To verify this, take the final energy partition of (T8). In a finite nonterminating construction all activity stops after finitely many scales. Starting at \(x\), walk to an admissible box as in INTERVALS §5.2. At a singleton stop. At a partition block \(J_2(m)\), stop at \(B=J_3(m)\) if the two labels agree everywhere on \(m\setminus J_2(m)\), and otherwise move to a disagreement there. The partition block at the new site is a singleton or comes from a strictly earlier creation scale, by the same nesting argument as DHH Lemma 14. The distances incurred, including reaching any coordinate in the final box, sum to at most \(C_K r_0\), since the metaspin lengths at the visited scales are at most \(K L_i\) and \(L_i\le r_0\) there.

Use now the difference \(\Delta\) of the two full limiting diagonal entries of (T8) for these configurations, instead of \(D_{uv}\) integrated in (I24). For a singleton it is \(\pm2h_y\) plus a term of two-point quotient at most \(C\delta\). For a metaspin (I24) still holds for this \(\Delta\) and \(G_B\) from (I16). Indeed the two configurations agree on both outer collars of \(m\). All active sites other than those in \(J_2(m)\) are outside \(m\). A later surviving partition energy depending on \(y\) is already included in the comparison on \(B\), since no treatment can have absorbed \(J_2(m)\). An additional extracted term dependent on \(y\) and contributing to \(\Delta\) either crosses one of the two outer layers or, if contained in \(B\), was modified after this treatment. These are exactly the two summed bounds in the proof of (I24). Unchanged diagonal terms with zero difference contribute nothing. The sum over all scales is legitimate by (I20). Each individual angle of the full list is continuous on the set with the same history in the two-point sense on the line, since the partition is eventually fixed, (I9) bounds its quotients at fixed scales, and the remaining extracted terms have summable quotients. Here the quotient of a lifted energy is bounded as in INTERVALS §4.4.

Consequently the last two-point inequality of INTERVALS §5.3 gives
\[
                   |\Delta'-\Delta|\ge\varepsilon^{a L_i}|y'-y|
\]
at sufficiently small displacement along at least one of the physical coordinates from (B4) on \(B\), provided the second sample has the same history. The proof uses the velocity at the first sample and the two tests on \(m\); the second sample need not choose the same maximizing coordinate. At a singleton the corresponding lower slope is at least one. To pass to derivatives without a differentiability assumption on decisions, on each coordinate line separate the samples by their nonterminating history. There are countably many such histories, since the finite chain has only finitely many steps with any spot and a countable set of possible finite records. Almost every point of each measurable set on a line is an accumulation point of that set. This follows, for instance, from countability of its isolated points. The assertion for almost every sample simultaneously on the finitely many coordinate lines through it follows by Fubini, or by applying the one-dimensional density theorem on the sections. For the latter statement the density condition is measurable by interval integration. Along a sequence in the same history approaching such a sample, the two eigenvalues agree with their respective physical branches near the starting point, by simplicity and the continuity just noted. Taking the difference quotient thus gives (B12). This argument never differentiates through a change of decisions.

## 4. Truncated spatial estimates and removal of at most two sites — **proved**

Let \(b>0\) in (B5) be fixed, \(b=\min(p/200,c_2/2)\), with \(c_2\) taken from CLUSTERS (C1) at this \(p\). Suppose (B5) holds for strictly shorter intervals, uniformly in the fixed schedule. Set
\[
   N_0=\lfloor n^{.36}\rfloor,\qquad
   r_0=\lceil n^{.38}\rceil,\qquad H=\lceil n^{.40}\rceil .
\]
A bad interval in this section is a **proper** subinterval of length greater than \(N_0\) failing (B5)'s test. By the induction hypothesis the probability of three pairwise disjoint bad intervals is at most
\[
         n^6\gamma^{3b(1+.36\log n)}
                             =o\big(\gamma^{b(1+\log n)}\big).       \tag{B13}
\]
Here and below the little-oh errors divided by the target probability tend to zero as \(n\to\infty\), uniformly for sufficiently large \(T\). The bound uses independence of the assignments contained in disjoint intervals. If there are no three such intervals, select at most two sites hitting every bad interval. In detail, take a right endpoint of a remaining interval with least right endpoint and remove all intervals containing that point, then repeat. The successive selected intervals are disjoint. If the list is empty to start with, choose one arbitrary site. We will use bounds simultaneous over every such choice, costing at most polynomial factors.

For the moment work on **any** subinterval of the original chain and estimate the intersection with the event that no bad interval lies within that subinterval. Only subintervals avoiding the selected sites will be needed, so all of them are proper. Use the witnesses in LANDSCAPES with the following change. A failed treatment is witnessed only by a failure of (B5)'s test on a \(J_2\) or \(J_3\) of size \(\le N_0\). This is valid on the indicated intersection by (B11). The probability calculation for these witnesses is made on the original space, without conditioning on that intersection or on a choice of hitting sites. The disjoint interval property is preserved. For a prescribed treatment of scale \(R=L_i\), the probability of its witness is at most \(2\gamma^{b(1+\log R)}\), and the witness is empty if \(R>N_0\). This and the following estimate are the reason for leaving a power gap between \(N_0\) and \(r_0\).

### 4.1. A strengthening of LANDSCAPES for truncated witnesses

Use instead of (L1) the cost
\[
              f(v)=1+\eta\log v+(v/N_0)^\eta,\qquad
              \eta=\frac1{2^{18}\log(2+200K)},\quad v\ge1 .        \tag{B14}
\]
Both inputs of LANDSCAPES hold for the modified witnesses with fixed positive probability exponents independent of \(N_0\). Input 1 is unchanged. For input 2 use \(f(R)\le2+\eta\log R\) when \(R\le N_0\). The conclusions through (L2) hold with (B14), for these witnesses, with constants uniform in \(N_0\). We spell out the changes to the proof.
* The cost is increasing and concave, \(f(v)/v\) decreases, and \(f(v)\ge1+\eta\log v\), so (L3), subadditivity and the Laplace estimates go through with the new \(f\). In particular \(t\min(u,N)\le (b_1/2)T f(u)\) in the proof of (L4). Also \(f(Cv)\le2 f(v)\) for \(1\le C\le2+200K\).
* For \(u\ge v\), \(1\le C\le1+200K\), concavity gives
  \[
        f(u+Cv)-f(u)\le f((1+C)v)-f(v)
                                  \le f(v)/4096 .
  \]
  This gives the small increments in (L7) and in the fusion estimate of LANDSCAPES §4, one floor-free bound per nonlargest predecessor. For a bad collar of added length \(N\le100K u\), when \(N\ge u\) use the last inequality with argument \(u\) and \(C=100K\), followed by \(f(u)\le f(N)\). When \(N<u\) use \(v=N,C=1\). Thus its increment is at most \(f(N)/4096\) in both cases, sufficient to retain the stated margin there.
* The margin for an unchanged event (L5) and the summability (L6) only need the lower bound on \(f\). In the half step \(\sup_{k,N_0} f(L_k)/(\tau_k L_k)<\infty\) since \(f(v)\le1+\eta\log v+v^\eta\). Thus the choice of the initial exponent \(d_*\) in (L7) is still uniform. The overlay count (L8) does not involve the cost. Termination sums over large scales are bounded by a geometric sum because \(f(L_{k+1})-f(L_k)\ge\eta\log(1+\beta)\). These checks cover the uses of the logarithm in the witness argument.

In particular we can discard, in each subinterval of length \(\ge r_0\) with no bad interval, termination, any metaspin of length \(>r_0\), or at least half coverage by the exceptional union on any segment of length \(\ge r_0\) in it. Summing the upper bounds just proved over the at most polynomially many subintervals, metaspin intervals and test segments, the total probability discarded is at most
\[
       C n^C \gamma^{c f(r_0)}
          \le C n^C\gamma^{c n^{.02\eta}}
                       =o\big(\gamma^{b(1+\log n)}\big).           \tag{B15}
\]
The use of witnesses here may be formalized by dropping the large failed-treatment alternatives from **all** recursive unions in LANDSCAPES and keeping every other alternative. Every actual history on the intersection is still covered by induction over its steps.

### 4.2. The exterior

Isolate each selected site by cutting both incident edges when present, deleting its crossing bond and every assigned loop crossing each cut. This leaves a product period \(U^0\) of the isolated sites and the remaining free segments. Write \(W\) for the product of their exact diagonalizers, using arbitrary ones in segments of length less than \(r_0\). Outside (B13), (B15), every longer segment and every one of its subintervals of length at least \(r_0\) satisfies §3.2 and (T7)–(T8), with strictly less than half coverage on every test segment of length \(\ge r_0\). The same properties apply to the background obtained by intersecting this cut system with **any** further interval. Short segments can be treated as entirely covered, with a single diagonal term in their diagonal basis. Their entire length is below \(r_0\).

For a subset \(S\) of the selected sites, restore just the sites in \(S\), meaning retain only cuts incident to still isolated sites. Denote the corresponding period by \(U^S\). Thus restoring all gives the original \(U\). A free restriction to a subinterval keeps exactly the gates assigned within that subinterval that obey the cuts of the chosen version. In particular all-or-nothing gate assignments agree in different restrictions wherever the boundaries and cuts agree.

## 5. Carrying diagonal expectations past the restored sites — **proved**

For a retained coordinate \(y\) let \(A_y^S\) use (B7) with the indicated period. Write \(\Pi^S\) for its infinite-time averaging map in finite dimension. We prove two comparisons in the original \(n\)-site interval, on the exterior event of §4.2 and except for a further event of probability at most \(e^{-c T H}\). All statements concern **all** indicated choices simultaneously.
1. For \(U^S\) and \(U^0\), any coordinate retained in the latter of support length at most \(r_0\) and distance at least \(H/2\) from \(S\) satisfies
   \[
        \|\Pi^S(A_y^S)-\Pi^0(A_y^0)\|\le e^{-c T H}.               \tag{B16}
   \]
2. For two selected sites \(a,b\) at distance \(d\ge n^{.86}\), take \(U^{\{a\}}\) and \(U\). For any interval of length \(q=8H\) containing \(a\), all coordinates of its spanning list satisfy
   \[
       \|\Pi(A_y)-\Pi^{\{a\}}(A_y^{\{a\}})\|\le e^{-c T d}.         \tag{B17}
   \]
   Both choices of which site to call \(a\) are allowed.

We give the details of the propagation and sampling estimates. The length \(n\) in the ambient problem may be much larger than the distance used in (B16) or (B17).

### 5.1. Locality of one period and of the background orbits

Throughout this section an approximation within distance \(l\) of a set is in operator norm by an operator supported in its \(l\)-neighborhood, clipped to the current interval. For a cut of a bounded number of adjacent edges at \(x\) (in particular the isolation of \(x\)), the left relative unitary of the two periods, with one multiplied by the adjoint of the other, can be approximated within distance \(l\) of \(x\) by a unitary with error \(C e^{-c T l}\) for \(l\ge10\). This holds with any further cuts kept fixed, also for a suffix of the ordered gates. A coordinate generator is within \(C e^{-c T l}\) of an operator supported within distance \(l\) of its assigned interval. For two periods differing only in cuts far away, the generators on the same assignment differ by at most \(C e^{-c T l}\) if all changed cuts are at distance \(\ge4l\) and there are at most a fixed number of them.

Here is a proof of these one-period facts. Use the effective product, regarding a rotation as evolution along a unit parameter interval with integrated norm its angle magnitude. Equivalently use the effective profile of §2. On-site and nearest-neighbor layers are products of commuting gates within each layer, so on an operator their action grows the interval by at most one per layer, independently of their angles. For the extra pulse the instantaneous per-site sum of the norms times \(e^{T |I|}\) is bounded by \(C\), uniformly over all deletions or reductions in the magnitudes. This follows from the \(\gamma^{20|I|}\) bound in §2 and disjoint scheduling. The endpoint argument in INTERVALS §8.1, applied to a time-dependent generator with no exceptional set, gives an interval decomposition of total cost at most \(C\|O\|\) with weight \(e^{T|J\setminus I|}\) for an initial operator on \(I\). For clarity the interior evolution on \(J\) preserves its support and norm. In the Duhamel remainder the weighted sum of exterior commutators meeting \(J\) is at most four times the per-site bound, as only intervals crossing one of its endpoints occur. Integrating the resulting scalar integral inequality over total time at most one gives the stated cost. This proves the generator localization by (B7), with the field generator exact.

To localize a cut, interpolate the angles of exactly the deleted gates by scaling them by \(v\) from zero to one. The generator \(i(\partial_v U_v)U_v^*\) is the sum of their angle-weighted axes conjugated by their later gates, by differentiating the product. The sum of the norms of terms from assigned intervals longer than \(l/3\) is bounded by \(C e^{-c T l}\) by the integrated estimates of §2. The shorter intervals start within \(l/3+2\) of the cut and their weighted axes have bounded total norm, including bare bonds. Localize the conjugations just proved to the remaining distance. This gives a Hermitian generator supported in the stated neighborhood with norm error \(C e^{-c T l}\), taking Hermitian parts if necessary. One can take the normalized partial trace onto that neighborhood for a measurable choice at a cost of at most a further factor two, by contractivity. Integrating in \(v\) gives the asserted localized relative unitary by the propagator identity. Passing to its adjoint allows either order of comparison. For two disjoint cuts telescope through the intermediate period, and apply this proof to each cut. For the generator agreement assertion apply these relative unitaries to the suffix of the common slot. Their local approximants commute with the localized generator when the neighborhoods are disjoint. This also compares a free restriction to a larger period by first taking the product with the outside period.

For the **background** on any subinterval, its Heisenberg orbit at integer time \(t\) of a contraction on an interval \(I\) has an approximation within distance \(l\) of \(I\), with error
\[
                  C n(1+|t|)e^{-c T l},\qquad l\ge100 r_0.         \tag{B18}
\]
To see this, (T7) holds on the product of the cut segments by the very same proof with their exponential rotations combined at each scale. The sum at a fixed site is unchanged. Arbitrary changes of basis on short components are supported in their exceptional regions. There are at most five components including the isolated sites. In any segment of length \(s\ge20r_0\) the number of uncovered sites is at least \((s-5r_0)/2\), by splitting at the component endpoints and using the half-coverage condition. Thus both conjugations by the product basis have a truncation error \(C e^{-c T s}\) at distance \(s\). In the diagonal step (T8), the partition supports have length at most \(r_0\), and other terms have exponentially weighted sum at most \(C\) per site. As in (T11), first conjugate to this basis, truncate at \(\lfloor l/3\rfloor\), evolve by the diagonal terms meeting the retained interval, and omit ones extending more than another \(\lfloor l/3\rfloor\). These cost at most \(C |t| n e^{-c T l}\) by summing their norms and using commutativity. Conjugate back and truncate a third time. This proves (B18) even when \(I\) meets several segments, without expanding an operator across the cuts in a tensor basis.

### 5.2. Enlarging boxes around a coordinate

Take \(x\) in the support of a coordinate in (B16), and \(x=a\) for (B17). Use clipped intervals centered at \(x\). Take \(L=\lfloor H/100\rfloor\) or \(L=\lfloor d/100\rfloor\) respectively. At stage \(j=0,1,\ldots\) choose an integer radius \(r\) between \(4^j L\) and \(2\cdot4^j L\), at distance at least \(r/20\) from each of the at most two numbers \(|x-a|,|x-b|\) for the selected sites. For large \(L\) this is possible by deleting two intervals of radius \(2\cdot4^j L/20\). Ratios of successive choices belong to \([2,8]\). Stop on filling the original box. At the initial stage the two restricted periods in each comparison are identical, since the differing cuts are outside the radius and the probe assignment is inside it. In (B16) this is true also for a single restored site when a common cut is near \(x\).

Consider one of the two versions, and let \(D,D'\) be consecutive boxes with smaller radius \(r\). Write \(V\) for its period in \(D\) and \(V_0\) for the fully cut background there, so \(V=F_1\cdots F_k V_0\), \(k\le2\), with the \(F_i\)'s left relative unitaries for restoring sites in sequence. Omissions at a physical endpoint cause no issue. Every inserted site lies at least \(r/20-2\) from any boundary of \(D\) through which \(D'\) extends. Outside sites have no effect on the restricted period. Put
\[
              U_{D'}=G(V\otimes V_{\rm out})
\]
by restoring the at most two boundary edges to the product with the outside restrictions. Here \(G\) is a product of left relative unitaries at those edges and \(V_{\rm out}\) uses the chosen version's cuts. Write \(A,A'\) for the corresponding generators. The assignment lies within \(r/10\) of the center for large \(n\), because \(r_0/H\to0\) and \(H/d\to0\) in the respective cases. Thus \(\|A'-A\|\le C e^{-c T r}\) by §5.1.

Let \(\alpha_0,\alpha_V\) act by \(V_0,V\). By (B18), for \(B=A,F_i\),
\[
            \|[G,\alpha_0^t(B)]\|\le C n(1+t)e^{-c T r},
                             \qquad t\ge0 .                        \tag{B19}
\]
Indeed first localize the factors of \(G\) and the starting operators to distance \(\lfloor r/1000\rfloor\), then the latter orbits by (B18) to a further \(\lfloor r/1000\rfloor\), which exceeds \(100r_0\) for sufficiently large \(n\). The approximants have disjoint supports across each commutator. If an orbit error bound exceeds one we may simply use the trivial commutator bound. The norm estimate is uniform in the fixed number of cuts.

Conjugation of \(\alpha_0^t(A)\) by the product of all \(\alpha_0^l(F_i)\), \(1\le l\le t\), in the order from the interaction picture (D6), gives \(\alpha_V^t(A)\). Hence
\[
     \|[G,\alpha_V^t(A)]\|
       \le \|[G,\alpha_0^t(A)]\|
           +2\sum_{l=1}^t\sum_i\|[G,\alpha_0^l(F_i)]\| .
\]
Compare the two full orbits by telescoping the boundary insertions. With embeddings understood, (B19) gives
\[
      \|\alpha_{U_{D'}}^t(A')-\alpha_V^t(A)\|
           \le \|A'-A\|+\sum_{j<t}\|[G,\alpha_V^j(A)]\|
           \le C n(1+t)^3 e^{-c T r}.                             \tag{B20}
\]
The same estimate holds when there are no inserted sites.

### 5.3. From these time scales to infinite means

Choose a small fixed \(\nu>0\) so that through \(N=\lceil e^{20\nu T r}\rceil\), (B20) is at most \(e^{-2\nu T r}\) for \(n\) sufficiently large. This is possible since \(r\ge c H\) in both comparisons. Each box has at most \(17r\) sites. By (P5) at the coordinate \(y\), in either box the probability that the mean at \(N\) of its generator differs from its infinite mean by more than \(e^{-\nu T r}\) is bounded by
\[
                    C\,4^{17r} e^{-(20-2)\nu T r}
                                      \le e^{-10\nu T r}.           \tag{B21}
\]
This uses unconditioned coordinate variation. For a left generator use the adjoint period with negative generator, since the norm of the difference of the backward mean from its infinite mean equals that for the forward mean by unitary conjugation. In (B21) the coordinate is scaled as in (B7), with order-one support and density for its law even for very weak pulses. No lower bound on the angle width \(w_y\) enters.

These probability bounds are taken before any restriction to successful exterior events. Sum over the polynomially many choices of sites, intervals and radii, and at most \(C^{8H}\) coordinates for each such choice, absorbing this last cost at \(r\ge cH\) by taking \(T\) sufficiently large. Sum the norm errors over successive enlargements starting from the identical small intervals. This proves (B16)–(B17). There is no use of (B5) for the physical boxes containing the restored sites in (B20)–(B21).

## 6. Two remaining regions and a bound on spacings — **proved**

Use the background basis \(W\) in (B16)–(B17). Define
\[
       R_a=[a-H,a+H]\cap B,\qquad R_b=[b-H,b+H]\cap B,\qquad
                            R=R_a\cup R_b ,
\]
omitting \(b\) when there is just one selected site. Lower-case \(b\) used as a site here and below is unrelated to the exponent in (B5).

### 6.1. Exterior labels of the full eigenstates

On the successful comparisons, every unit eigenvector \(\psi\) of \(U\) satisfies
\[
       \big\|W^*\psi-|s_\psi\rangle_{B\setminus R}\otimes v_\psi
       \big\|\le e^{-c T H} ,                                     \tag{B22}
\]
where \(s_\psi\) is a spin label and \(v_\psi\) is a unit vector on \(R\). For two states with different exterior labels some coordinate in (B4) distinguishes their angle derivatives by at least \(\gamma^{C r_0}/2\), allowing an increase in \(C\).

Indeed use the coordinates \(y\) of (B16) away from all the restored sites and the entries \(a_y(s)\) of \(\Pi^0(A_y^0)\) in basis \(W\). Two configurations differing at \(x\notin R\) differ in some such entry by at least \(\gamma^{C r_0}\), by (B12). The component of \(x\) is long enough because a short one lies within \(r_0\) of some selected site. In applying (B12) the coordinate's support length is at most \(r_0\), since it is a singleton or is contained in a metaspin, and its distance from the selected sites exceeds \(H/2\) for large \(n\). This local argument also works in product spectra since the expectation is unchanged by other tensor factors.

Set \(\mu_y(\psi)=\langle\psi|A_y|\psi\rangle\). By (B16) and simplicity,
\[
   \sum_s |\langle s|W^*\psi\rangle|^2
                   |a_y(s)-\mu_y(\psi)|^2\le e^{-2c T H}.
\]
Discard the weight where some difference exceeds \(\gamma^{C r_0}/4\). There are at most \(n^2 C_0^{r_0}\) coordinates and \(r_0=o(H)\), so the total discarded weight is bounded by \(e^{-c' T H}\). All remaining configurations have the same exterior label. Project to this label and normalize, at vector cost at most twice the square root of the discarded weight, to get (B22). Choosing a remaining configuration for each of two different exterior labels proves the derivative assertion by (B7).

For \(d\ge n^{.86}\) we will also need (B22) for \(U^{\{a\}}\) with **only \(R_a\)** in place of \(R\). In this case the still isolated site \(b\) and all components on its far side are exact tensor factors with their original basis \(W\), by simplicity. On the side containing \(a\), (B16) applies throughout at distance at least \(H/2\) from \(a\), even near the shared cut at \(b\). Any short component on this side before restoring \(a\) is next to \(a\). The intervening component has length \(d-1>r_0\). The same proof therefore gives the single-region assertion.

### 6.2. A two-region alternative

Partition \(R\) into two disjoint pieces contained in the respective balls, assigning an overlap arbitrarily. Allow an empty piece of dimension one. For **any** two unit vectors \(v,v'\) on their tensor product of dimensions \(D_1,D_2\), there is a contraction on just one piece for which either their expectations differ in modulus by at least \(1/(2D_1)\), or the matrix element between them has modulus at least \(1/\sqrt{2D_1}\). The first alternative refers to the modulus of the difference. To see this, let \(\rho,\rho'\) denote their reduced density matrices on the first piece. If \(\|\rho-\rho'\|_1>1/(2D_1)\), use the matrix sign of their difference. Otherwise
\[
   \|\operatorname{Tr}_1 |v'\rangle\langle v|\|_{\rm HS}^2
      =\operatorname{Tr}(\rho\rho')
      \ge \operatorname{Tr}\rho^2-\|\rho'-\rho\|_1
      \ge 1/(2D_1).
\]
The equality follows by multiplying the two coefficient matrices of the vectors. The trace norm dominates the Hilbert–Schmidt norm and its dual test is a contraction by singular value decomposition. This proves the alternative including for vectors with identical marginals.

For two distinct eigenstates with the same exterior label apply this to (B22). Since \(D_1\le2^{2H+1}\), in the physical basis there is an \(O=W O_1 W^*\), with \(O_1\) of norm at most one on one ball, giving a diagonal difference or transition of modulus at least \(e^{-C H}\). The errors in (B22) are negligible at large \(T\). Localize \(O\) to the ball enlarged by \(H\) by (T7) as in §5.1, with error \(e^{-c T H}\) and norm at most two. Pad the interval to length \(q=8H\) within \(B\). Use (B8) on it. Its approximation error \(C n\gamma^{15q}\) is again negligible. The identity contributes zero to either test of the pair. Thus some **actual** \(A_y\) has a diagonal difference or an off-diagonal matrix element of modulus at least \(e^{-C T H^2}\). Combining with the different-label case and using \(H^2=o(n)\), for every pair \(i\ne j\) we have
\[
       \max_y \max\Big\{|\partial_y(\phi_i-\phi_j)|,\
                         |\langle i|A_y|j\rangle|\Big\}
                                  \ge s=\gamma^{pn/100}.           \tag{B23}
\]

### 6.3. Small gaps detected by either test

Here are two estimates for a fixed coordinate in dimension \(D=2^n\). Condition on the rest of the sample, including the axis of the loop when appropriate. Simplicity holds on almost every line almost everywhere, so the real analytic discriminant has only finitely many zeros there, ignoring a null family of lines. At a gap \(|z_i-z_j|<\xi\), \(0<\xi<1\), the probability of a transition of modulus \(\ge s\) for some such pair is at most
\[
                              C D^2 \xi/s^2.                       \tag{B24}
\]
Indeed (P8) gives this by integrating the positive sum, with the adjoint period for a left generator. Its proof only needs simplicity apart from finitely many collisions. The coordinate has bounded density and range.

For a diagonal difference of modulus \(\ge s\) the probability is at most
\[
                              C D^4 \xi/s.                         \tag{B25}
\]
Here is an elementary counting argument. For a fixed point \(z\) of the unit circle the equation
\[
              \det\big(U(y)\otimes\overline{U(y)}-z\,1\big)=0
\]
is Laurent polynomial of degree at most \(2D^2\) in \(e^{i w_y y}\), by (B7), since the generator divided by its scale is an involution. It is not identically zero unless \(z\) is among the finitely many ratios at a fixed \(y\). Thus for almost every \(z\) at most \(C D^2\) parameter values give the ratio \(z\), each with at most \(D^2\) ordered pairs. The parameter interval spans at most one turn in \(w_y y\). On simple open intervals lift the angles locally. Subdivide the open sets with nonzero derivative of the ratio angle into monotone arcs shorter than a full turn and use change of variables on each, summing nonnegative integrals. Equivalently integrate the absolute angle derivative over the inverse image of the arc \(|1-z|<\xi\) and sum over ordered pairs. The integral is at most \(C D^4 \xi\) by the count and the arc length. A derivative of size at least \(s\) therefore gives (B25), also after multiplying by the density bound.

Take \(\xi=\gamma^{pn/6}\). Sum (B24) and (B25) over the at most \(C^n\) coordinates, with \(s\) of (B23). The probability cost is at most \(e^{-c p T n}\) for all large \(T\), since \(1/6-2/100>0\). In particular outside the previous and these additional exceptional events,
\[
                    \min_{i\ne j}|z_i-z_j|\ge \gamma^{pn/6}.       \tag{B26}
\]
There was no application of these one-coordinate probabilities to a conditional law given the successful comparisons. The choice in (B23) can be sample dependent.

## 7. Derivative test and end of the induction — **proved**

### 7.1. Distant regions

Suppose \(d\ge n^{.86}\). We show that in (B22) one can take \(v_\psi\) to be a product on \(R_a,R_b\) at cost \(e^{-c T H}\), with the exponent constant decreased. Start with any contraction \(O\) on \(R_a\) and set \(\widetilde O=W O W^*\). As in §6.2 it can be approximated to \(e^{-c T H}\) on a fixed interval of length \(q=8H\) about \(a\), clipped and padded, and this whole assignment is present in both versions of (B17). Apply the common coefficient representation (B8) to the approximant, and (B17) to each of its generators. The error after summing is at most
\[
    C e^{-c T H} + C n\gamma^{15q}
           +C e^{C T q^2-c' T d}\le e^{-c'' T H}.
\]
The suffix error was incurred separately in each version after forming the combination. This is why we require (B8) with common coefficients. Since \(d\ge n^{.86}\) and \(q^2=O(n^{.80})\), this proves, simultaneously on the comparison events,
\[
                   \|\Pi(\widetilde O)
                      -\Pi^{\{a\}}(\widetilde O)\|\le e^{-c T H}.  \tag{B27}
\]

For a full eigenvector \(\psi\), expand it in the eigenvectors \(\chi\) of \(U^{\{a\}}\). By simplicity, (B27) gives
\[
    \sum_\chi |\langle\chi|\psi\rangle|^2
       \left|\langle\chi|\widetilde O|\chi\rangle
                   -\langle\psi|\widetilde O|\psi\rangle\right|^2
                                    \le e^{-2c T H}.
\]
Sum over a Pauli basis on \(R_a\), at most \(4^{2H+1}\) choices. Hence some \(\chi\) has the sum of squared differences at most \(e^{-c' T H}\). In the \(W\) basis this implies trace norm closeness of the two reduced density matrices on \(R_a\) to \(e^{-c' T H/2}\), by Pauli orthogonality and \(\|M\|_1\le\sqrt{D_a}\|M\|_{\rm HS}\) in dimension \(D_a\). By the single-region assertion of §6.1 the reduced state of \(W^*\chi\) is within \(e^{-c T H}\) of a pure state on \(R_a\), using trace-norm contractivity of taking the marginal. Thus \(v_\psi\) in (B22) has expectation of a rank-one projection on \(R_a\) at least \(1-e^{-c T H}\). Project and normalize to get the claimed product approximation. This avoids requiring the singly restored basis to be independent of the values of the exterior labels.

### 7.2. Local distinction at an intermediate length

Take
\[
              m=\left\lfloor (pn/(2\lambda))^{23/25}\right\rfloor .
\]
For large \(n\), \(m\) dominates \(n^{.86}\) and \(H\), while \(m\log n=o(n)\). We claim that for any pair of distinct full eigenstates having the same exterior label there is an interval of length \(m\) on which some nonidentity Pauli expectation difference is at least \(e^{-C m}\).

With one selected site or two at distance less than \(n^{.86}\), use the two vectors \(v_\psi,v_{\psi'}\) on the whole of \(R\) in (B22). They have inner product of modulus at most \(2 e^{-c T H}\) by orthogonality of the full vectors. The projection on \(v_\psi\) on \(R\) therefore has expectation difference at least \(1/2\) for the two states in basis \(W\). In the distant case use the product version of (B22) just proved. At least one of the two factors has inner product of modulus at most \(1/2\) for sufficiently large \(T,n\), since the product of the two overlaps is small. A projection on that region gives a difference at least \(1/2\).

In each case conjugate the projection by \(W\) and approximate it on an interval containing the original hull and an \(H\) buffer on either side where available. By §5.1 and (T7) this costs \(e^{-c T H}\). Extend to exactly length \(m\) inside \(B\). The difference remains at least \(1/3\), and a Pauli expansion has coefficient sum at most \(2\cdot4^m\), proving the claim.

### 7.3. Omission of one probe and independence

For any such prescribed interval \(I\) of length \(m\), take its **first** loop. Set its scalar \(u\) to zero for the omitted version \(\widehat U\). Then
\[
         \|U-\widehat U\|\le w,\qquad
         \gamma^{.60pn}\le w=\gamma^{40m+\lambda m^{25/23}}
                                             \le\gamma^{.49pn}.    \tag{B28}
\]
By (B26), every full eigenstate projection differs in norm from a corresponding omitted projection by at most \(2w/\xi\), \(\xi=\gamma^{pn/6}\). Indeed the straight rotation path changes the period by at most \(w<\xi/4\), giving a bijection of the simple spectra in disjoint disks, and projecting an eigenvector onto the complement of its matched eigenspace costs at most \(w/(\xi-w)\). This is a deterministic implication on the gap event.

Let \(S\) be the suffix after the first loop. It obeys \(\|S-1\|\le C n\gamma^{15m}\) as in §2.1. Now \(\widehat U\) and \(S\) are independent of the angles in the first loop's \(C\). For any ordered pair of simple omitted eigenvectors define a functional on the interval by
\[
       D(O)=\langle\widehat i|S O S^*|\widehat i\rangle
                     -\langle\widehat j|S O S^*|\widehat j\rangle .
\]
If the corresponding full eigenstates have the Pauli distinction of §7.2 on \(I\), then \(|D(P_0)|\ge e^{-C' m}\) on some nonidentity Pauli. This follows by (B28) and the suffix bound, choosing \(T\) large relative to the fixed constant of §7.2. In particular \(n e^{-15 T m}\ll e^{-C m}\). This step uses closeness of the suffix **at the coarse Pauli test** only.

Condition on all variables except the random direction in this first loop. For the omitted pairs satisfying this lower bound, (B9) and Markov give
\[
    \Pr_C\{|D(C^* Z_{\min I} C)|<2\gamma^{pn/10}\}
           \ \le\ \exp\{-pT n/80 + C_2 m(T+\log(m+1))\}.           \tag{B29}
\]
It is enough to use any witnessing Pauli as a function of the conditioned data. If the omitted spectrum is multiple we do not test it; it cannot occur for this interval on the full gap event. The test in (B29) did not require conditioning on that gap event, on the location of the selected sites or on any decisions made using the probe.

Union over at most \(n\) intervals and \(4^n\) pairs. Since \(m\log(m+1)=o(n)\), the cost is at most \(e^{-c p T n}\) for all large \(n,T\). For the actual pair, the expectation difference on \(S C^* Z_{\min I} C S^*\) differs from \(D(C^*Z_{\min I}C)\) by at most \(8w/\xi\), less than \(\gamma^{pn/10}\). At this stage we retain the exact suffix, since replacing it by the identity need not be accurate on this finer scale. Multiplying the surviving lower bound by the width \(w\) proves
\[
                       |\partial_u(\phi_i-\phi_j)|\ge\gamma^{pn}.
\]
For different exterior labels we have already obtained this lower bound from §6.1. Together with (B26) this is precisely the desired test.

### 7.4. Probability accounting and start

For sufficiently large \(n,T\), the sum of (B13), (B15), the exceptional probability of (B16)–(B17), and the two \(e^{-cpTn}\) costs of §§6.3 and 7.3 is at most \(\gamma^{b(1+\log n)}\). Indeed the gain in (B13) in the coefficient of \(T\log n\) is \(.08b\), and \(n^{.02\eta}/\log n\to\infty\) in (B15). All estimates on deterministic supports and exponents used earlier are also uniform for \(n\ge n_*, T\ge T_0\). This proves the induction step with a fixed \(n_*\), even though its value from these bounds can be extremely large.

For the start use [CLUSTERS](CLUSTERS.md), (C1), at this \(p\). That proof works unchanged with our factor \(P e^{-ig\sum X}\) in place of the transverse kick. Conditional on all nonfield disorder it is a field-independent unitary at distance at most \(n\gamma\) from the identity, by (B1) and summing the loop angles in §2. The uses of the kick in CLUSTERS §§3–5 are precisely this norm bound, the bound \(2n\gamma\) after multiplication by the continued diagonal factor on its disks, and the exact derivative from \(U^*\partial_{h_x}U=-iZ_x\). The directional estimate there with only field velocities suffices, since (B4) tests at least those velocities. Hence (C1) implies (B5) for every \(n\le c_1 T\). Now increase \(T_0\) to ensure \(n_*\le c_1 T_0\). The constants determining \(n_*\) were independent of this last increase. This completes the proof of (B5).

## 8. Infinite line, the entire invariant algebra and memory — **proved**

Run all scales on each finite interval. By (B5), (B11) and the bound on the two lengths for a treatment, input 2 of LANDSCAPES holds with a fixed positive exponent, now at all sizes. Input 1 is §3.1. Thus (L2), the individual witness bounds there and their vanishing density version hold with the original \(f\) of (L1). In particular the nontermination, localization and coverage statements used in LONG_TIME apply except on the corresponding bad events at each length. We detail the passages to infinite volume, as convergence of finite diagonalizers by itself would not imply (B2).

### 8.1. Norm convergence of the time means

Use dyadic boxes \(B_r=[-r,r]\). By summability of the probabilities from (B5) and LANDSCAPES, almost surely for all sufficiently large dyadic \(r\),
* the spectrum on \(B_r\) has spacing at least \(\gamma^{p(2r+1)}\),
* the construction on \(B_r\) does not terminate and every segment of length at least \(\lfloor r/10\rfloor\) in \(B_r\) has less than half coverage.

Indeed each probability for a given segment is at most \(\gamma^{c f(\lfloor r/10\rfloor)}\), and \(T\) can be taken large enough to absorb even the sum over all \(O(r^2)\) segments and dyadic \(r\). Fix a contraction \(O\) on a finite interval eventually inside \([-r/10,r/10]\). The argument for (T11) with successive buffers of length \(l=\lfloor r/5\rfloor\) approximates its Heisenberg orbit at time \(t\) in \(B_r\) by an operator supported within \(3l\) of that interval with error at most
\[
            C e^{-T l/(16K)} + C r(1+t)e^{-T l/(8K)} .
\]
In particular a central partition support meeting the first retained interval cannot extend past the second buffer since that would cover an entire segment. This gives the estimate directly from (T7)–(T8) with \(\kappa=1/(8K)\). In forming \(B_{2r}\) from \(B_r\) and its outside, the two boundary unitaries are localized as in §5.1. At distance \(\lfloor r/10\rfloor\) their approximation error is at most \(C e^{-T r/100}\) for large \(r\), by the weighted cost there (intervals longer than a third of that distance have total angle at most \(C\gamma^{15\lfloor r/31\rfloor}\)). Telescope as in (B20) with no internal insertions. It follows that for \(0\le t\le N_r=\lceil\exp(T r/(10^4 K))\rceil\) the two orbits differ by at most \(e^{-T r/(1000 K)}\) for large \(r\).

For \(N\ge N_r\) each finite mean on these two boxes is within
\[
             2\cdot 2^{4r+1}\gamma^{-p(4r+1)} / N_r
                                      \le e^{-T r/(2\cdot10^4 K)}
\]
of its own infinite mean, by geometric summation in the eigenbasis and the crude dimension bound for the matrix norm. Here \(5p<1/(10^5K)\) by the choice of \(s_*\) in INTERVALS §4.4. Comparing at \(N_r\) proves
\[
      \sup_{1\le N\le\infty}
        \| S_{B_r,N}(O)-S_{B_{2r},N}(O)\|
                              \le e^{-T r/(4\cdot10^4 K)}           \tag{B30}
\]
eventually, with the notation of PROPAGATION. The event is common to all fixed local supports with a sufficiently large starting size, and the estimates are uniform on the unit balls. Summing over doublings gives norm convergence uniform in \(N\). At finite \(N\) the limit is the thermodynamic one by §2. By uniformity the infinite-chain Cesàro means converge in norm to \(E(O)=\lim_r\Pi_{B_r}(O)\). Density and contractivity extend this to every quasi-local \(O\).

In particular \(E(Z_x)\ne0\) almost surely for each \(x\). For large \(r\), (U8) of PULSES gives
\[
    \mathbb E|\tau_{B_r}(U_{B_r} Z_x)|^{-1/4}\le C_{\rm tr}^{2r+1}
\]
with \(C_{\rm tr}\) uniformly bounded at small \(\gamma\), since the physical added pulse has strength \(O(\gamma^8)\). The normalized trace on the left before taking powers has modulus at most \(\|\Pi_{B_r}(Z_x)\|_{2,\tau}\) by invariance of the pairing and Cauchy–Schwarz. Markov's inequality and summability show that it has modulus at least \(e^{-T r/(8\cdot10^4K)}\) eventually, after increasing \(T_0\). This is larger than the summed tail of (B30). Therefore \(\|E(Z_x)\|_{2,\tau}>0\) by comparing at any sufficiently large dyadic \(r\). Take the countable intersection over \(x\) and use the orthogonal projection identity of NOTES §1.

### 8.2. The conjugation and the invariant algebra

From the same boxes extract a subsequence with both basis conjugations converging as in INTERVALS §8.2. Namely replace (I35) there by the vanishing-density version of (L2), with \(\sigma=\gamma^{c/8}\) for the corresponding witness exponent \(c\). Its bound \(\gamma^{c\sigma f(N)/8}\) alone may have too small a power of \(N\) to sum at this \(\sigma\). We give the detail needed here. For spatial precompactness use the fixed half-coverage version, whose bound **is** summable even after multiplication by \(N^2\) at large \(T\). For density use the following sharpened version of that estimate on centered intervals.

For a fixed segment of \(N\) sites, let \(V\) be the maximum covered length by disjoint occurring proper interval witnesses including the whole-volume witness on termination, as at the end of LANDSCAPES. The union has intersection length at most \(2V\). Count the covered sites from all intervals of length \(q>\sqrt N\) by a union bound. This costs at most
\(\sum_{q>\sqrt N} N q\gamma^{c f(q)}\), summable in \(N\) after increasing \(T_0\). For the rest repeat the exponential-moment expansion of (L4) with \(t=1/\sqrt N\), \(tq\le1\). It gives
\[
     \mathbb E e^{t V_{\rm short}}
        \le \exp\left(2t N\sum_{q\le\sqrt N} q^2\gamma^{c f(q)}\right)
        \le e^{t N\sigma/4}.
\]
Here \(V_{\rm short}\) uses only such intervals, and the last inequality holds for sufficiently large \(T\). The probability of \(V_{\rm short}\ge N\sigma/2\) is at most \(e^{-\sigma\sqrt N/4}\), summable for fixed \(T\). All estimates are uniform in the ambient box containing the segment. They also apply to segments clipped to the finite box by just testing segments within it.

Consequently the extraction of INTERVALS §8.2 applies, requiring the large centered segments to have at most \(\sigma\) coverage fraction and all the other specified large segments to have at most half. The sums of the respective probability bounds tend to zero with the onset distance, uniformly in volume. Almost surely some finite onset works on infinitely many dyadic boxes. Diagonal extraction on all local Pauli strings for both conjugations and on the site indicators gives inverse automorphisms and the density bound (B3) by (I33)–(I34). At a prescribed site the probability of coverage in a finite box is \(O(\gamma^{c'})\) by the individual interval estimates. This proves the uniform correlation probability assertion, passing first each finite list of times and then all times to the line by the norm limit of the dynamics.

Write the limiting forward conjugation as \(\mathcal W\). In the simple finite spectra \(\Pi_{B_r}\) equals the basis conjugation of the ordinary diagonal projection, in both directions. Extend the conjugations by the identity outside each box, and take the diagonal projection on the entire line, a contraction by its finite local definition. On local operators eventually inside the box this expression is exactly \(\Pi_{B_r}\). Pointwise norm convergence along the extracted subsequence, contractivity and (B30) yield (B2). Every invariant observable equals its time mean, and every time mean is invariant by telescoping. This proves completeness along with the independence and commutation assertions by the trace-preserving automorphism.

## 9. Checks and limitations

**Numerical.** verify_encoder.py tests the reduced-state alternative, the concentration on a common label, comparison of projected observables, the degree count, angle variation and integrated gap estimates. verify_fresh.py checks the universal sequence through four sites, the angular degree and inverse-moment estimate, the projection estimates on omission, the modified costs in LANDSCAPES, interval selection, scheduling and the balances of exponents. Its example scales are illustrative only, with some ratios below floating-point range. verify_shield.py checks the cut derivative, weighted conjugation and interaction-picture estimates with several insertions, and radius selection. See also the numerical sections of the referenced appendices, especially verify_loops.py, verify_curvature.py, verify_periodic.py, verify_sensitivity.py, verify_clusters.py, verify_landscapes.py and verify_longtime.py. The proof makes no inference from a finite spectrum sample to asymptotic probabilities.

**Scope.** The pulse parameters in this result give effective rotation directions on arbitrarily long intervals with precise nonzero widths, while the physical interaction at each time has finite range. Implementing a large rotation on a long interval in one period is unnecessary. The small width in the spanning list costs an exponential in the square of its length. Using that list on the entire physical interval to prove (B5) would give an inadequate exponent. The reduction to at most two regions, the positions of the three powers \(.36,.40,.86\), and the gap estimate before omission in §7 avoid that cost. The proof uses this particular disorder and pulse structure. It gives no all-time conclusion for ordinary iid disorder with only the two original layers.
