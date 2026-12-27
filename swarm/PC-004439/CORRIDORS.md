# All-time memory with nonvanishing interaction across every bond

**Proved for inhomogeneous ensembles.** Here is a separate construction without the weak-bond or weak-kick tails. In the original chain all Ising bonds have an identical ordinary continuous distribution bounded away from zero, and the kick can be a single fixed strength everywhere. The longitudinal fields are independent with a deliberately **position-dependent** scale. There are arbitrarily long intervals where the longitudinal field is exponentially small. Disorder from the bonds remains strong there. I prove strictly positive spin memory at every site and an extensive family of quasi-local conserved involutions polarized on bonds. I also give a pair-kick version with uniform-scale continuous random fields at every site, where the independent integrals are polarized on the individual spins. The construction does not settle the spatially homogeneous ensemble of the numerical kicked-chain studies.

## 1. Two ensembles and the conclusion — **proved**

On the integer line put \(R=4^k,\ k=3,4,\ldots\), and mark the two intervals
\[
           [2R,3R],\quad[-3R,-2R]                                 \tag{F1}
\]
at each scale. Call them corridors. They are disjoint, including across scales. Let \(l_x=R\) in a corridor of scale \(R\) and \(l_x=0\) elsewhere. On an edge \(e=(x,x+1)\) put \(l_e=\max(l_x,l_{x+1})\). Write \(I=[\pi/8,3\pi/8]\). Use independent uniform draws on \(I\) for **all** the variables denoted by \(\xi\) below. Fix
\[
   1/2<\lambda<1,\qquad \sigma>60000,\qquad
               0<g<g_0,\quad g/2\le g_y\le g                       \tag{F2}
\]
with \(g_0>0\) sufficiently small and deterministic kicks (or condition on them independently of the \(\xi\)'s). The large constant in (F2) is a convenience for unoptimized probability estimates.

1. **Original chain.** Use exactly the unitary of NOTES §1, with \(J_e=\xi_e,\ h_x=\lambda e^{-\sigma l_x}\xi_x\) and transverse kick \(g_x\).
2. **Pair kicks.** Use
\[
 U=\exp(-i\textstyle\sum_e g_e X_xX_{x+1})\,
    \exp(-i\textstyle\sum_x h_x Z_x-i\sum_e J_e Z_x Z_{x+1}),
 \qquad h_x=\xi_x,\quad J_e=\lambda e^{-\sigma l_e}\xi_e .
                                                                    \tag{F3}
\]
The pair kick illustrates the same mechanism with the role of a site and a bond interchanged. All kicks commute within the layer. This still has the exactly localized diagonal reference at zero drive, two bounded finite-range layers at fixed period, and the observable \(Z_x\) specified in the question. It conserves total \(Z\)-parity on a finite chain. The infinite-temperature trace of \(Z_x\) in either parity sector of length at least two is zero. The full infinite-temperature local correlation used below also equals the thermodynamic-first sector correlation, since for every fixed time the observable product is local and multiplying it by the full parity has zero trace once there is an exterior site.

All angles on which we impose continuous distributions are a.s. nonzero. There are strong interactions on a positive lower density of sites or bonds outside the corridors, and there are entangling gates on every edge, including inside the corridors. Even if \(g_y=g\) everywhere, the three parameters \(g,\lambda,\sigma\) vary on an open set. The distribution pattern and its scale dependence are part of these ensembles. In particular the original-chain longitudinal densities do not have a common upper bound in \(x\).

**Theorem F.** In both ensembles, almost surely, every \(Z_j\) has an exponentially quasi-local norm time average \(T(Z_j)\) and strictly positive memory \(\mathcal M_j\) in the sense of NOTES §1. The same holds for \(Z_x Z_{x+1}\) in the original chain. These time averages commute with one another. The random onset distance for the tail estimate can depend on the site.

There is also a set \(G\) of labels of lower density at least \(1/100\) in centered intervals, almost surely, with exactly conserved, mutually commuting, exponentially quasi-local Hermitian involutions \(Q_j\), \(j\in G\), satisfying
\[
 \begin{split}
   &\tau\!\left(\prod_{j\in F}Q_j\right)=0\quad
                           (\varnothing\ne F\subset G\text{ finite}),\\
   &\|Q_j-A_j\|\le C g^\kappa,\quad \kappa>0,\qquad
   A_j= \begin{cases}
            Z_j Z_{j+1} & \text{original chain, label a bond},\\
            Z_j & \text{pair kicks, label a site}.
          \end{cases}                                               \tag{F4}
 \end{split}
\]
Here \(A_j\) is an operator, unrelated to the resonance weight in RESONANCE. For the original chain we additionally give a small-kick, near-one all-time bound for a **fixed** spin in §7. There is no uniform lower bound asserted for spin memory far out in the inhomogeneous interacting regions.

We will apply PROPAGATION (D1)–(D5). First we verify the necessary spectral and propagation inputs. All estimates below are for free boundary conditions on finite spin intervals before taking limits.

## 2. The trace test and finite-volume simplicity — **proved**

In \(B_R=[-3R,3R]\), every observable just tested for strict memory has an independent driving angle multiplying it in the diagonal layer. Its density bound is finite for that individual angle. For the original \(Z_j\) it can grow as \(e^{\sigma l_j}\), a fixed number as the volume grows. For the \(A_j\)'s of (F4) the bounds are uniform, and the same angles will be available in the isolated comparisons used below.

For \(n=|B_R|\), write \(U=K D\) for kick and diagonal layers. Every diagonal matrix element of \(K\) equals the product of the kick cosines. This is immediate for single-site kicks. For pair kicks expand in subsets of edges. Every nonempty subset on an open chain flips a spin at an extreme end of the subset. Therefore only the empty subset contributes. For a spin or a bond observable \(A\) in the statement, the inserted trace \(\tau_{B_R}(U A)\) has a coefficient of modulus at least \(4^{-n}\) in its Laurent polynomial in the following \(n\) angles, conditioning on any others.
* For the original chain use the independent bond angles and \(h_0\). The signs of the adjacent spin products and the sign at the origin determine the whole configuration uniquely.
* For pair kicks use all the longitudinal angles. Again the monomials are distinct.

The degree in each of these angles is at most one in absolute value. The densities of the selected variables are bounded by \(8/\pi\) on intervals of length at most \(\pi\). In the one-variable interpolation proof of (W11) the sublevel probability below \(v\) times the chosen coefficient modulus, \(0<v<1\), is at most \(48\sqrt{3v}\), using \(q=2\) there. Thus the negative fourth-root moment of the ratio is at most \(1+48\sqrt3\) as in (P10). Iteration gives
\[
                    \mathbb E|\tau_{B_R}(U A)|^{-1/4}\le256^n .     \tag{F5}
\]
In particular take \(d=50,\ b_0=3000,\ a_0=30000\) in (D1)–(D5), where \(a_0\ge2d+8b_0\) and \(b_0> 8d\log 256\).

Simplicity of the finite physical spectra holds almost surely. For the original chain apply (W10)–(W11) using all \(h\)'s, whose densities are bounded on each fixed finite interval. For pair kicks the leading-coefficient argument of WEAK_LINKS §2.1 only needs nonvanishing leading principal minors in that order. To check them for \(K\), remove the first edge and write \(K'\) for the remaining kick matrix on sites \(2,\ldots,n\). In the order \(+\) before \(-\) of the first spin, the blocks of \(K\) are
\[
    \begin{pmatrix}cK'&-i s X_2 K'\\ -i s X_2 K'& c K'\end{pmatrix},
              \quad c=\cos g_1,\quad s=\sin g_1.
\]
The Schur complement of the first block is \(K'/c\) since \(K'\) commutes with \(X_2\). Thus each leading minor within the first block is nonzero by induction. Any larger leading minor factors into its full first-block determinant and a leading minor of the Schur complement. Start at one site with the identity. This proves the assertion for every allowed choice of kicks.

## 3. An isolated free interval — **proved**

Temporarily set the exponentially small terms in one corridor to zero. Isolate the corridor by removing gates across its ends. For the original chain also remove the two kicks at its endpoints. The removed terms will be restored in §5.

Use axes \(X',Y',Z'\) equal to \(X,Y,Z\) in (F3) and \(Z,-Y,X\) in the original chain. Number an isolated interval of \(n\) spins in order starting at either end. The Majorana operators
\[
   p_x=\Big(\prod_{y<x} Z'_y\Big)X'_x,\qquad
   q_x=\Big(\prod_{y<x} Z'_y\Big)Y'_x
\]
anticommute for different labels and square to one by the Pauli relations. Also \(Z'_x=-i p_x q_x\) and \(X'_x X'_{x+1}=-i q_x p_{x+1}\). For two distinct such operators \(u,v\) the Heisenberg action of the gate generated by \(-i t\,u v\), that is, of \(e^{-t u v}\), is the rotation of the column \((u,v)^t\) by
\[
                   R(2t)=\begin{pmatrix}
                    \cos 2t&-\sin 2t\\ \sin 2t&\cos 2t
                    \end{pmatrix},
\]
as follows by differentiating at zero and using the group property. Other Majoranas are fixed by this gate.

In the pair version group \((p_x,q_x)\) into \(m=n\) blocks. In the original version group \((q_x,p_{x+1})\) into \(m=n-1\) blocks, leaving the two unpaired end operators \(p_1,q_n\) fixed by our endpoint convention. The ordered column \(\Gamma\) of the \(2m\) paired Majoranas transforms as \(M\Gamma\) with
\[
 M=K D,\qquad
 D=\bigoplus_{i=1}^m R(\theta_i),\qquad
 K=1\oplus R(2g_1')\oplus\cdots\oplus R(2g_{m-1}')\oplus1 .        \tag{F6}
\]
Here \(K,D\) refer to one-particle matrices for this section and the next. The \(\theta_i\) are twice the strong field or strong bond, independently uniform on \([\pi/4,3\pi/4]\). The \(g'_i\) are the interleaved weak kick angles, bounded between \(g/2\) and \(g\). In particular \(A_j\) of (F4) in the interior equals \(-i\Gamma_{2i-1}\Gamma_{2i}\) for its corresponding block \(i\).

We need finite-time propagation only, with an arbitrarily large fixed exponent in the logarithm of the time range. We prove it here because the two phases within each rotation in (F6) are linked. Treating them as independent scalar phases would change the model.

## 4. End-to-interior resolvent estimate — **proved**

Let \(G=(D-zK^*)^{-1}\) for \(|z|<1\). Put \(s=1/2\). With \(C\) independent of the number of blocks and the kick choices,
\[
                 \mathbb E\|G_{1j}\|^s\le C(Cg^s)^{j-1}.           \tag{F7}
\]
Indices on a block matrix denote two-dimensional blocks. The same estimate holds starting at \(m\) with exponent \(m-j\).

Here is the proof. All restrictions of \(D-zK^*\) to consecutive whole blocks are invertible, since the restricted \(D\) is unitary and the compression of \(K^*\) is a contraction. If \(|{\rm Im}\,z|<1/4\), the distance from \(z\) to the spectra of all individual rotations is at least \(1/\sqrt2-1/4\). Expand about \(D-z\) in a Neumann series. Each factor of \(z(K^*-1)\) costs at most \(2g\) and changes block by at most one. This proves (F7) in that region, uniformly for the restrictions too.

Otherwise take the restriction to blocks \(i,\ldots,m\) and its inverse \(G^{(i)}\). The Schur complement at its first block is
\[
                  S_i=R(\theta_i)-{\rm diag}(a,b)
\]
where \(a=z\) if \(i=1\) and \(a=z\cos(2g'_{i-1})\) otherwise. The second entry \(b\) can depend on everything to the right but is independent of \(\theta_i\). Indeed the restriction drops the off-block coupling on the left and only the second coordinate couples to the remaining blocks. Its determinant is
\[
                     1+ab-(a+b)\cos\theta_i .
\]
Uniformly \(|a|\le1,\ |1-a^2|\ge c_0>0\) for small \(g\), since \(|{\rm Im}\,a|\ge1/8\). Thus \(\max(|1+ab|,|a+b|)\ge c_1(1+|b|)\) for \(c_1>0\). For \(|b|\le2\) subtract \(a(a+b)\) from \(1+ab\), and for larger \(|b|\) use \(|a+b|\). The adjugate norm is at most \(C(1+|b|)\). As \(\cos\theta_i\) has bounded density on a bounded interval, these facts give
\[
          \mathbb E_{\theta_i}\|S_i^{-1}\|^s\le C.                 \tag{F8}
\]
Explicitly, if \(|a+b|\le |1+ab|/2\) the denominator is at least half its constant term. Otherwise divide by \(a+b\) and integrate \(|x-w|^{-s}\) over \([-1,1]\) with a bounded density, uniformly for complex \(w\), using its real part for an upper bound.

In \(G^{(i)}\) the first diagonal block is \(S_i^{-1}\), and for \(j>i\)
\[
        G^{(i)}_{ij}=S_i^{-1} z(K^*)_{i,i+1}G^{(i+1)}_{i+1,j}.
\]
The intervening block has norm at most \(2g\). Integrate successively from the left using (F8), conditioning on the remaining angles, to prove (F7). Starting at the right exchanges the role of the two coordinates, with the same determinant. Since \((M-z)^{-1}=G K^*\), the same estimates, with a larger constant, hold for this resolvent. A shift of one block toward the tested endpoint in multiplying by \(K^*\) comes with a factor at most \(2g\).

For an end block \(e=1,m\), any \(j\) and integer \(N\ge1\), this implies
\[
       \mathbb E \sup_{1\le n\le N}\|(M^n)_{je}\|
              \le C (N+1)^{1-s}(C g^s)^{|j-e|}.                   \tag{F9}
\]
Expand \((M-z)^{-1}=\sum_{n\ge1}z^{n-1}M^{-n}\) at radius \(\rho=1-1/(N+1)\). Extract any of the first \(N\) Fourier coefficients. The factor \(\rho^{1-n}\le e^{1}\) is uniform, so the supremum is bounded by \(e^{1}\) times the mean of the block resolvent norm on the circle. Its \((1-s)\)-th power is bounded by \((N+1)^{1-s}\). Apply (F7) to the remaining power and use \(M^{-n}=(M^n)^t\). This proves (F9) with finite-volume constants independent of the length.

## 5. Crossing the two corridors — **proved**

We record two consequences of (F9), keeping the direction of the matrix indices explicit.

* A norm-one operator on the first spin of an isolated interval, evolved for \(n\) periods, has a norm approximant disjoint from the last spin with error at most \(C\|(M^n)_{1m}\|\) for \(m\ge2\). Indeed that spin has Pauli basis given up to signs by \(1,p_1,q_1,-i p_1 q_1\). The free evolution of each paired linear factor uses its row of \(M^n\). Delete the last block of coefficients. For real coefficients the norm of a Majorana linear combination is its Euclidean coefficient norm, by squaring. Hence the truncated factors have norm at most one, and products obey the same estimate with an extra factor two. In the original-chain case \(p_1\) is fixed. The remaining strings avoid the last spin in either case. This assertion also gives a commutator estimate for a gate on the first spin and a spin in an independent inner region. Expand in the four Pauli matrices at the endpoint, with bounded operator coefficients on the other spin, which keep their norm under the independent dynamics.
* For \(A_j\) of (F4) in block \(i\) strictly between the endpoints, its free evolution has an approximant disjoint from **both** endpoints with error at most
\[
        C\left(\|(M^n)_{i1}\|+\|(M^n)_{im}\|\right).
\]
  Delete both end blocks from each of its two Majoranas after evolution. In a product of two interior Majorana strings their common initial part cancels, including the string on the first spin. Thus the product is supported away from both endpoints. This works also with unpaired fixed end Majoranas.

### 5.1. Physical boxes

Compare \(B_R\) and \(B_{4R}\) using the two scale-\(R\) corridors only. First delete the small terms in just these corridors from each period, including the bonds touching them in (F3). This costs \(C R e^{-\sigma R}\) per step in operator norm and at most \(C n R e^{-\sigma R}\) for the Heisenberg evolution of a contraction through \(n\) steps, by telescoping. All terms in the **inner** interval \([-2R+1,2R-1]\), including earlier corridors, are left intact.

In either volume the resulting period can be written as
\[
                          F_{\rm out} F_{\rm in} U_0 .             \tag{F10}
\]
Here \(U_0\) is the product of separate periods on the inner interval, the two isolated corridors as defined in §3, and any exterior pieces. The two inner interface gates \(F_{\rm in}\) are supported on the two innermost corridor spins and their adjoining inner spins. They are identical in the two volumes. The outer gates \(F_{\rm out}\) can differ but have support only at the outermost corridor spins and any adjoining exterior spins.

For the original chain, if \(K_0\) denotes the entire kick of \(U_0\), restore a missing crossing bond by multiplying on the left by \(K_0 e^{-i J_e Z_x Z_{x+1}}K_0^*\). This uses commutation in the diagonal layer. Then restore the removed endpoint kicks by left multiplication. This produces (F10) after combining the disjoint interfaces. Even for the smaller box the endpoint kick at \(3R\) or \(-3R\) must be restored. In (F3) simply restore the crossing \(XX\) gates on the left using commutation in the kick layer.

Let \(V=F_{\rm in}U_0\) and denote the Heisenberg step of \(U_0\) by \(\alpha_0\). For \(N\ge1\) let \(w_N\) be the sum over the two corridors of the maximum through \(N\) of \(\|(M^l)_{1m}\|\), numbering each from its inner end. For any norm-one observable \(A\) in the inner interval,
\[
         \|[F_{\rm out}, V^{-n}A V^n]\|\le C n w_N
                                 \qquad (0\le n\le N).
\]
In fact \(V^n=U_0^n\alpha_0^n(F_{\rm in})\cdots\alpha_0(F_{\rm in})\), and \(\alpha_0^n(A)\) still has inner support. For each conjugated gate use the first estimate of §5, and the commutator product rule with the original unitary factors. Telescoping the step with \(F_{\rm out}\) against the one without it now costs at most \(C n^2 w_N\) in the Heisenberg orbit norm. Without \(F_{\rm out}\) the dynamics on the inner observable is identical in the two volumes. Altogether the early error in (D1) is bounded by
\[
        C N^2 w_N + C N R e^{-\sigma R}
            \qquad\text{for }r=R,\quad N=\lceil e^{a_0 R}\rceil . \tag{F11}
\]
This bound is simultaneous over contractions in the inner region and permits arbitrary dynamics there.

By (F9), the expectation of the first term is bounded by \(C (N+1)^{5/2}(C\sqrt g)^{R-1}\), since each corridor has \(R+1\) spins. Choose \(g_0\) sufficiently small to make this at most \(e^{-3 b_0 R}\) for large \(R\). The second term is at most \(e^{-2b_0 R}\) for large \(R\) by (F2). Thus (D2) holds except with probability \(C e^{-b_0 R}\) by Markov's inequality. Only the disorder inside the two corridors was used for (F9). No restriction on mixing or level statistics in the intervening regions has been imposed.

For each fixed \(Z_j\), and for each fixed \(A_j\) of (F4), apply (D1)–(D5) with the constants after (F5), \(r_k=4^k\), and \(D_k=B_{r_k}\). The dimension condition holds since \(|B_{4R}|=24R+1\le50R\). Each tested operator is eventually in the inner region. The random density constant for a fixed spin in the original chain is finite, so all errors from (D1) are summable. We obtain (D5) with exponential tails for the norm-averaged observables. Simplicity, common boxes and countability prove the joint commutation statement. This proves the first part of Theorem F. In particular the tiny but nonzero corridor fields in the original chain are not discarded in computing the infinite-time answers.

### 5.2. A fresh set of labels in each shell

In each corridor consider labels \(j\) whose site, or both endpoints of whose bond, lie in its middle third. Denote by \(T^{\rm free}_{j,R}\) the exact mean of \(A_j\) on the isolated ideal corridor. Compare it to the physical mean on \(B_R\). Use (F10), this time comparing to \(U_0\) itself. By the second estimate of §5 the commutator of the free orbit with the restored gates is bounded by the two end amplitudes times a fixed constant. Summing to \(N=\lceil e^{a_0 R}\rceil\) and averaging over disorder therefore gives early error at most
\[
               C (N+1)^{3/2}(C\sqrt g)^{R/4}+C N R e^{-\sigma R}
\]
in expectation, since the distance in blocks to either end is at least \(R/4\). The varied strong angle is present in both periods. By (D1), after decreasing \(g_0\) if necessary, the probability of
\[
            \|T^{\rm free}_{j,R}-S_{B_R,\infty}(A_j)\|
                                         >3 e^{-b_0 R}             \tag{F12}
\]
is at most \(C e^{-b_0 R}\). The same bound holds for the comparison between the physical means on \(B_R,B_{4R}\) for every \(A_j\) supported in the inner region by §5.1. The constants here are uniform because the varied angles for (F4) all have uniform density bounds. There are \(O(R)\) tests at a scale, so almost surely **all** these comparisons succeed at every sufficiently large scale.

## 6. Polarization, independence and locality — **proved**

### 6.1. Polarization on the isolated corridors

Put \(a_* = 10^{-4}\log(1/g)\) and \(b_*=a_*/16\) in this paragraph. We use (D1) with \(d=50\) and these exponents, taking \(g_0\) small enough that \(b_*\ge1,\ a_*\ge100+8b_*\). Consider a middle-third label \(j\) and dyadic radii \(8\le r\le R/8\). Take ideal subintervals extending \(r\) sites beyond the site or bond in each direction. Compare the means on successive subintervals and then the last one with the entire ideal corridor. Each larger interval has at most \(50r\) sites. The free comparison cuts the smaller subinterval out of the larger by exactly the edge operations in (F10), including restoration of removed kicks where applicable. If an outer piece is present, keep in it the endpoint convention of the larger interval; its evolution outside the comparison region is immaterial. There are no small longitudinal or interaction terms to restore, as these intervals are ideal. The second commutator estimate of §5 and (F9) give
\[
       \mathbb E\sup_{0\le n< N}
           \|\alpha_{\rm small}^n(A_j)-\alpha_{\rm large}^n(A_j)\|
            \le C (N+1)^{3/2}(C\sqrt g)^{r/2},
                  \qquad N=\lceil e^{a_* r}\rceil .                \tag{F13}
\]
The bound follows by telescoping the crossing gates, using the free orbit in the smaller subinterval. Both ends are at block distance at least \(r/2\). Since \(a_*=10^{-4}\log(1/g)\), the right side is at most \(e^{-3b_* r}\) for small \(g\). At the first radius 8 also compare to that same box with kicks set to zero. The error through \(N\) is then at most \(CNg\le e^{-3 b_*\cdot8}\). Without kicks \(A_j\) is exactly invariant.

Use (D1) and Markov's inequality. At each radius the probability that either relevant comparison of infinite means exceeds \(3 e^{-b_* r}\) is at most \(C e^{-b_* r}\), uniform in the label. On success at all radii
\[
                \|T^{\rm free}_{j,R}-A_j\|\le C g^\kappa           \tag{F14}
\]
for some \(\kappa>0\), for instance \(10^{-5}\). The error in replacing \(T^{\rm free}_{j,R}\) by the mean on the subinterval of radius \(r\) is at most \(C e^{-b_* r}\) for the tested radii. The events defined by these comparisons involve only disorder within \(C r\) of \(j\), also for the last comparison since \(R=8r\).

For clarity, the upper density of labels discarded by the preceding local tests is almost surely at most \(C g^\kappa\). At each radius their indicators at distance greater than \(C' r\) are independent, and have means at most \(p_r=C e^{-b_* r}\), putting the indicator zero when the test is not called for. The variance argument in CURVATURE §5 gives this directly. In an interval of \(N'\) labels the sum of the failure counts over radii has mean at most \(N'\sum_r p_r\) and standard deviation at most \(C\sqrt{N'}\sum_r\sqrt{r p_r}\). Use the summable Chebyshev bounds at square radii and interpolate by monotonicity.

### 6.2. Signs of the ideal time means

In (F6) the paired matrix \(M\) has no eigenvalues at \(1,-1\) since \(\|M-D\|\le 2g\) and all angles of \(D\) are at least \(\pi/4\) from those points in angular distance. Its spectrum is simple. In fact, in \(Dv=zK^t v\), the first component fixes the second via \(\sin\theta_1\ne0\), the second equation fixes the third since \(z\sin(2g'_1)\ne0\), and so on to the end. Thus each eigenspace has dimension at most one and \(M\) is normal.

Decompose the real space into mutually orthogonal two-planes for the conjugate pairs of eigenvalues of \(M\), choosing orthonormal vectors \(u_a,v_a\) in each plane. Write \(\Gamma(u)=\sum_l u_l\Gamma_l\) and
\[
            B_a=-i\Gamma(u_a)\Gamma(v_a),\qquad
 d_{ia}=\det\begin{pmatrix}
        (u_a)_{2i-1}&(v_a)_{2i-1}\\ (u_a)_{2i}&(v_a)_{2i}
                       \end{pmatrix}.
\]
Then for the label \(j\) of block \(i\),
\[
                        T^{\rm free}_{j,R}=\sum_a d_{ia} B_a.       \tag{F15}
\]
Indeed the antisymmetric product of two Majoranas evolves by the exterior square of the orthogonal matrix. Equivalently expand both vectors in the plane bases in their antisymmetrized product. Products across different planes have rotation factors given by products of two eigenvalues from different conjugate pairs. None is one, so their Cesàro mean vanishes. Within each plane the area product is invariant, with the displayed determinant as coefficient. The two unpaired end operators of the original-chain convention never occur in this expansion.

The \(B_a\)'s are commuting Hermitian involutions. Conjugation by \(\Gamma(u_a)\) negates \(B_a\) and leaves the other \(B\)'s unchanged, so every nonempty distinct product has trace zero. Both \(\sum_i|d_{ia}|\) and \(\sum_a|d_{ia}|\) are at most one by the determinant bound by half the sum of squares of the four entries and orthonormality. If (F14) holds with error below \(1/4\), then
\[
                \sum_a d_{ia}^2=\|T^{\rm free}_{j,R}\|_{2,\tau}^2
                                    >(3/4)^2>1/2.
\]
It follows that one \(|d_{ia}|\) exceeds \(1/2\). This one term dominates the sum of the others, so the sign of (F15) is exactly \(B_a\) times the sign of \(d_{ia}\). Different successful labels give different planes by the column bound. Thus the signs for all such labels have the stated product-trace independence jointly in this corridor.

### 6.3. Passage of signs to the full chain

Work on the probability-one event of eventual simultaneous success after (F12). Discard all shells through a finite, possibly random index so that every later comparison succeeds and \(e^{-b_0 R}\le g^\kappa\) there. Within later shells retain the labels successful in §6.1. There are at least \(R/2\) candidates in the two middle thirds together at each sufficiently large \(R\). For \(3R\le n<12R\) all those candidates are inside \([-n,n]\). The lower density of the candidates is at least \(1/48\), and the discarded upper density from the local tests is at most \(C g^\kappa\), so the final set \(G\) has lower density at least \(1/100\) for small \(g\).

For \(j\in G\) let \(Q_j={\rm sgn}\,T(A_j)\). By (F12), (F14) and the later comparisons, all the means in this passage are within \(C g^\kappa<1/4\) of \(A_j\). The sign function has operator Lipschitz bound 16 here by the contour argument in CURVATURE §6. This proves the norm bound in (F4) and exponential locality. For example the infinite sign differs from the physical-box sign at any scale \(R'\ge R\) by at most \(C e^{-b_0 R'}\), on a support within distance \(6R'+1\) of the label. Between the tested smaller radii in its initial corridor one may also use §6.1 and (F12). Invariance and commutation follow from those of the time means and continuous functional calculus on the separated spectra.

Here is the joint trace argument. At a new scale \(R\), prior labels are in \(B_{R/4}\) and the newly introduced labels have their free signs on the two disjoint new corridors. These three sets of spins are disjoint. For a finite subset of the labels in question and a choice of signs form the product of their corresponding projections \((1\pm Q)/2\), using the old physical signs and new free signs on this tensor decomposition. Do the same using all their physical signs in \(B_R\). The factors commute within each product. The two projections differ by less than one in norm, by telescoping and the sign bound, since the number of factors is \(O(R)\) and each change is at most \(C e^{-b_0 R/4}\). Discarding finitely many initial scales made this true at every retained scale. Two projections at distance less than one have the same finite rank, by injectivity of each on the range of the other. The free signs have uniform joint weights by (F15), so induction from the first retained scale gives joint normalized projection trace \(2^{-|F|}\) for every subset \(F\) so far, with either outcome at each label. The norm limit preserves these weights. This proves (F4).


## 7. A quantitative bound near the center — **proved**

For sufficiently small \(g\), with probability at least \(1-C\log(1/g)g^{1/8}\), on the infinite line,
\[
              1-C_j(n)\le C g^{5/4}
        \quad\text{for every }n\in\mathbb Z,\quad
              |j|\le c_\sigma\,g^{-a}.                            \tag{F16}
\]
Use \(a=1/8\) for the original drive and \(a=1/16\) for pair kicks, with \(c_\sigma>0\) sufficiently small at fixed \(\sigma\). In particular this applies to every fixed site in the small-kick limit.

Let \(R_0\) be the largest power of four at most \(\lfloor g^{-a}\rfloor/4\). The physical chain \(B_{R_0}\) fits inside the box of NOTES §2. We use the exact short-chain result there with the following changes, detailing them since the small corridor fields have no uniform density bound.

* In the original chain condition on all the longitudinal terms except \(h_0\). Use the \(J_e\)'s and \(h_0\) as the variables for all derivative estimates. Every variation of one variable changes the bare flip argument with derivative of magnitude at most 2. For any nonempty proper flip set \(F\) there is an edge with just one endpoint in \(F\), so the derivative in that edge angle is twice a sign. In the one case \(F=B_{R_0}\) use \(h_0\) instead. The chosen edge is always in the spin neighborhood of the flip. Thus the proof of (11) in NOTES and the monotonicity calculation after (16) go through as written with these variables and their bounded density constants. The derivative of the bare gap is determined by the retained spin signs. Use \(b=3,\ d=1/4,\ c=.61\) with \(a=1/8\) in that proof.
* For pair kicks use all the \(h_x\)'s just as in NOTES. The initial kick terms are now on edges with both sites flipped, so their cost index in (6) there is two. Keep \(b=3,\ d=1/4\) and take \(a=1/16,\ c=.31\). In the bound for \(v_0\) replace \(c\) by \(2c\) in the exponent, since the initial cost is at most \(3g^{1-a-2c}\). The needed inequalities are
\[
             3a\log_2 3<c,\qquad u=1-a-2c-d>0 .
\]
  The weighted smallness \(x_0\le 3C_3g^u\), convergence estimates through the last finite scale and exact diagonalization in NOTES §2.5 therefore still hold. To bound the distance of the basis change from one note that **all flip sets have even cardinality**. This property holds initially, is preserved by the inverse and is preserved by products since the new flip set is the symmetric difference. Thus a nonzero generator term has \(m(I,F)=2|I|-|F|\ge 2\). The second estimate of NOTES (17) now reads
\[
       \sum_{k<K}\|A_k^{\rm gen}\|\le
            C e^{-2ct}\sum_{k<K}b^{6(k+1)}x_0^{2^k}
                         \le C g^{1-a-d},
\]
where \(A_k^{\rm gen}\) denotes a generator of the iteration, and \(b^6x_0<1/2\) eventually. This is the same power as in the single-kick case.

Thus, except with probability at most \(C t g^{d-a}\), that box has an exact diagonalizer within \(C g^{1-a-d}\) of one, and simultaneously every \(Z_j\) there has distance \(O(g^{1-a-d})\) to its own time mean. Select \(|j|\le c_\sigma g^{-a}\) so that \(|j|\le R_0\) and \(\sigma |j|\le b_0 R_0\). For such \(j\) the density constant of the varied field in the original chain is at most \(C e^{b_0 R_0}\). The probability in (D1) grows at most linearly with that constant by (P8) and Markov's inequality. Consequently the failure probability for the comparisons in §5.1 from \(R_0\) onward, summed even over this whole set of sites, is exponentially small in \(R_0\). By (D3) their limiting means differ from the short-box means by at most \(6e^{-b_0 R_0}\). The norm of a spin's change at any time is at most twice its distance to its invariant mean. Apply NOTES (1), using \(2(1-a-d)\ge5/4\) and \(d-a\ge1/8\), to get (F16).

## 8. Checks, context and limitation

**Numerical.** verify_free.py and verify_corridors.py test the two Jordan–Wigner reductions, the disjoint end Majoranas, the Schur complements, the one-sided fractional integrals and resolvent coefficient extraction, restoration of the omitted gates, comparison of the actual spin orbits, the mode signs, the bare-gap derivatives and scale inequalities. They use short intervals and much larger omitted terms than the proof. No numerical test verifies the asymptotic conclusion by extrapolation.

**Comparison.** Hamza, Joye and Stolz, [arXiv:0903.0028v1](https://arxiv.org/pdf/0903.0028v1), Theorem 3.2 Eqs. (3.7)–(3.8) and Theorem 3.4 Eq. (3.15), prove fractional-moment and dynamical bounds for unitary Anderson models with scalar random phases. Hamza, Sims and Stolz, [arXiv:1108.3811v2](https://arxiv.org/pdf/1108.3811v2), Theorem 3.2 Eq. (3.18), reduce spin propagation to one-particle dynamics in static disordered XY chains. Nachtergaele and Reschke, [arXiv:1906.10167v3](https://arxiv.org/pdf/1906.10167v3), Theorem 2.11 Eqs. (2.28)–(2.30), obtain slow transmission for a localized static system with Bernoulli-positioned perturbations. Those ideas motivate checking propagation across each unperturbed stretch. The present proof uses its own paired-rotation calculation at the ends of an interval. The deterministic length geometry, the norm time-average comparison (D1) and the joining of independent signs in §6 are important for the stronger infinite-time conclusion in these models.

**Unresolved.** There is no claim of stability under an arbitrary uniform addition to the small longitudinal terms on the original corridors or to the small \(ZZ\) terms on the pair-kick corridors. Such additions can invalidate the very first comparison in §5.1. The inhomogeneous laws do not decide a translation-stationary bounded-density ensemble.
