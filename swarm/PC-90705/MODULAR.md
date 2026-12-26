**Summary — proved.** We identify the scaling limit of the error $X$ in the wave equation for the energy density. It is the product of currents moving in opposite directions, summed over spin axes. Such products have vanishing pairing with the limiting entropy variation. To prove this last fact we compare the graphs of operators on a Schmidt vector and on the limiting current vacuum. The argument improves each of the errors in (Q2) to little-oh.

# The leading flux defect and the entropy variation

## R.1. Statements — proved

Use [NOTES.md](NOTES.md) and Appendices E, G–K, M and O–Q, in particular [DUALITY.md](DUALITY.md) through (O2). Any of the three proofs of the spectral and operator identification can be used. This refinement of [SCALES.md](SCALES.md) does use the two oscillator currents and their complementary spaces. It requires no formula for a modular group of a continuum interval.

Write $L_0(n)=\log(2+n)$, $\theta=\pi n/N$. We prove for some $\nu_1>0$, uniformly in even $N\ge2n$ as $n\to\infty$,
\[
 \begin{split}
 S_N(n)&=\tfrac13\log\!\left(\tfrac N\pi\sin\theta\right)+s_*+
                                           o(1/L_0(n)),\\
 S_N(n)-S(n)&=\tfrac13\log(\sin\theta/\theta)
                            +o\!\left((n/N)^{\nu_1}/L_0(n)^2\right),\\
 n(S_N(n)-S_N(n-1))&=\tfrac13\theta\cot\theta+o(1/L_0(n)).
 \end{split}                                                       \tag{R1}
\]
The corresponding improvement of (Q1) holds too. A separate consequence, with the physical normalization of [STRESS.md](STRESS.md), is the operator limit on each fixed energy window in the identifications of [FIELDS.md](FIELDS.md),
\[
             N^2 L_0(N)^2\,\widetilde X_0
                    \ \longrightarrow\ -\tfrac{\pi^4}{4} M,\qquad
                 M=\sum_{a=x,y,z}J_+^a(0)J_-^a(0) .               \tag{R2}
\]
Here the right side is the point form (I9). Window endpoints avoid the limiting levels. Convergence means convergence between the matched finite-energy spaces along any subsequence with the identifications and limiting rotations of I.2–I.3. As usual $\widetilde X$ is the centered average, and the subscript $0$ denotes the bond at the origin.

## R.2. The diagonal elements and the form — proved

We first refine (H3) for $k=0,1$. Keep the notation of H.5, with $L=(\log N)/\pi-C_0$ and $B(x)=\int_0^\infty R'(x+y)e(y)\,dy$ on $x\ge0$. We have, for $a=0,1$,
\[
 B^{(a)}(x)=-k R^{(a)}(x+L)
                    + O\big((x+L)^{-3-a}\log(x+L)\big).           \tag{R3}
\]
Indeed replace $e(y)$ by $k1_{\{y\ge L\}}$. On $[0,L]$ integrate by parts with (E9) as in E.5 to bound the error by $C(x+L)^{-3-a}$. On $[L,\infty)$ use (E14) or (E15). In the second case after translation by $L$ the bound follows by integrating $(1+y)^{-1}(x+L+y)^{-3-a}$, splitting at $x+L$. These estimates use (E7).

By (H9)–(H10), with $w=\rho'/(2\rho)$,
\[
 \dot{\mathcal J}
     =-2\int_0^\infty B\,\dot e
     =2\int_0^\infty B w\,de +O(L^{-5/2}).
\]
Indeed the $W$ and atomic terms in H.5 are bounded by $C L^{-3/2}$ times the sum of $\int |B|$ and $\|B\|_\infty\sum 1/F'(u_j)$, hence by $C L^{-5/2}$. The integral against $de$ includes the moving jumps as a distributional derivative in space. There is no endpoint term at zero because $w(0)=0$.

Replace $e$ again by $k1_{\{x\ge L\}}$ in this last derivative pairing, at cost $O(L^{-3}\log L)$. To see this integrate the derivative onto $B w$. Above $L$ use (E15) and $|(Bw)'|\le C(L+x)^{-3}$ there. For $k=0$ use (E14). Below $L$ integrate once more with (E9). The boundary term at $L$ is $O(L^{-3})$. On $[L/2,L]$ the second derivative of $Bw$ is $O(L^{-4})$ by the bounds on $B^{(a)}$ in H.5 and exponential decay of derivatives of $w$. On the other half the primitive is exponentially small. Thus
\[
   \dot{\mathcal J}
        =2kB(L)w(L)+O(L^{-5/2})
        =\pi k^2 R(2L)+O(L^{-5/2})
        =\frac{k^2}{16 L^2}+O(L^{-5/2}).
\]
In the last display of H.5 for the finite-size correction retain this term in differentiating $A(z)(k^2/4-\delta/8-\mathcal J(z)+J_\delta(0))$. The comparison of $N(\dot d_N-N\dot d_\infty)$ with $\frac{\pi^2}2 N(d_N(0)-Nd_\infty(0))$ now gives their difference as $4\pi^2\dot{\mathcal J}+O(N^{-1})$. By (H5) the same difference is $-4N^2\langle X\rangle_k$. This proves
\[
               N^2 L_0(N)^2\langle X\rangle_k
                     =-\tfrac{\pi^4}{16}k^2+O(L_0(N)^{-1/2}) .     \tag{R4}
\]

To deduce (R2), (I1) gives the polynomial bounds of (I4) up to a constant for the left side of (R2). In detail the bound at energy $r$ is $C(1+r)^2(1+\log(1+r))^2$, by applying (I1) at $N/r$ or the ordinary norm for $r>N/2$. The same holds in the $2N$-ring with this same normalization. Thus on further subsequences we have limiting forms as in I.2, with arbitrary $0<\eta<1$ in the power bound. The vacuum element vanishes by (R4), reflection makes the two chiral coefficients equal, and the averaging gives preservation of the one-step sign by I.2. In particular (I11) applies with this new normalization. The second-ring argument of I.6 applies without change, replacing $1/M_N$ there by $L_0(N)^2$. Its corner bounds have just been verified, and the expectation on the double ring of the normalized $\bar X$ tends to zero by (R4) at $2N$. Thus again $\alpha=0$. The remaining coefficient of $M$ is four times the limit at $k=1$, by I.5. This proves (R2) on every such subsequence. Using $\widetilde X_0$ in place of $\bar X_0$ just moves the operator two sites, which has no effect on a fixed energy window by I.2.


## R.3. A finite-dimensional graph — proved

Let $\psi$ be any unit vector on two finite systems $I,D$ with Schmidt expansion
$\sum_{i=1}^r\sqrt{p_i}\,|i\rangle_I |i\rangle_D$ in completed orthonormal bases, $p_i>0$. On the tensor product of the Schmidt supports define $\Delta$ by its eigenvalues $p_i/p_j$ on $|ij\rangle$. Extend $\log\Delta$ by zero on the orthogonal complement. For selfadjoint contractions $b$ on $I$ and $a$ on $D$, with the inner product linear in the second argument,
\[
         2i\Im\langle ab\psi,z_I(\psi)\rangle
                   =\langle a\psi,(\log\Delta)b\psi\rangle .       \tag{R5}
\]
Indeed $z_I=Z_I\psi=Z_D\psi$ in the notation of J.1. Subtracting the conjugate of the inner product on the left from the inner product gives the matrix element of $Z_D-Z_I$ on the right, where both sides of this pairing meet only on the product of the two Schmidt supports. In particular the sum on the right uses coefficients $\sqrt{p_i p_j}\,\bar a_{ji}b_{ij}$ multiplying $\log(p_i/p_j)$.

In this sum the absolute tail where $|\log(p_i/p_j)|>T$ is bounded by $3e^{-T/4}$. In fact, with $x=|\log(p_i/p_j)|$,
\[
 x\sqrt{p_i p_j}\le(4/e)e^{-x/4}(p_i+p_j),
 \qquad
 \sum_{i,j\le r}(p_i+p_j)|a_{ji} b_{ij}|\le2
\]
by scalar maximization and Cauchy–Schwarz on each row or column. This tail estimate is independent of the Schmidt rank.

On the full Hilbert space $\mathcal U$ of both systems and its conjugate space take the complex subspace
\[
        \mathcal G_I=\{(B\psi,\overline{B^*\psi})\colon B
                                  \text{ acts on } I\}
                           \subset \mathcal U\oplus\overline{\mathcal U}.
\]
It is orthogonal to all $(-C^*\psi,\overline{C\psi})$ with $C$ on $D$ by commutation. Let $D_I$ be the first diagonal block of the orthogonal projection onto $\mathcal G_I$. It is a positive contraction, equal to $(1+\Delta)^{-1}$ on the product of the Schmidt supports. Indeed the graph vectors of matrix units $B=e_{ij}$ with $i,j\le r$ are mutually orthogonal pairs
\[
             (\sqrt{p_j}|ij\rangle,\sqrt{p_i}\overline{|ji\rangle}).
\]
The remaining matrix units give orthogonal directions outside this product or zero. In particular on the other components of $b\psi$ the contraction equals one. There is no need for either marginal to be invertible.

Let $h_T(x)$ be a continuous function of $x\in[0,1]$ equal to $\log((1-x)/x)$ where this has modulus at most $T$, multiplied elsewhere by a continuous cutoff in that logarithm between zero and one, vanishing for modulus $\ge T+1$ and at the endpoints. We have proved
\[
     2i\Im\langle ab\psi,z_I(\psi)\rangle
          =\langle a\psi,h_T(D_I)b\psi\rangle+O(e^{-T/4}).          \tag{R6}
\]
We will use $h_T(1/2)=0$.

## R.4. Passing the graphs to the current space — proved

Fix lattice intervals $I_N$ whose endpoints, scaled by $N$, tend to those of an arc $I$ of positive length less than one. Work in the identifications of (55) with converging global rotations, and use the oscillator subspace $\mathcal H_c$ of $k=j=0$ on the $z$ axis. For $D_{I_N}$ use $\psi=\Omega_N$. For the two currents in (33) on $\mathcal H_c$, let $\Delta_c$ be the operator $\Delta$ of O.2 for the arc $I$, taking the direct sum of the two one-particle spaces before forming symmetric Fock space. It is the tensor product of the two separate operators $\Delta_+,\Delta_-$ on their Fock spaces. Indeed the closed real spaces in O.1 are direct sums, so the antilinear involutions and the positive operators $d$ there are direct sums too. Taking the tensor powers as in O.2 gives precisely the product on splitting symmetric tensors by the number of factors of each chirality. Equivalently the unitary identification is the one sending $\operatorname{Exp}(u_+\oplus u_-)$ to $\operatorname{Exp}(u_+)\otimes\operatorname{Exp}(u_-)$. Both $\Delta_\pm$ fix their respective vacuum.

For every continuous function $h$ on $[0,1]$ and $u\in\mathcal H_c$ we have norm convergence
\[
              h(D_{I_N})u\ \longrightarrow\
                       h\big((1+\Delta_c)^{-1}\big)u.             \tag{R7}
\]
As in (30), embed the lattice spaces and use their range projections in extending operators. We give the graph proof. In $\mathcal H_c\oplus\overline{\mathcal H_c}$ take the graph of $u\mapsto\overline{S u}$ with $S=J\Delta_c^{1/2}$ from O.2. By the core proof there the graph is the closed span of
$(B\Omega,\overline{B^*\Omega})$ for localized Weyl operators of the two currents with supports compact in $I$. The graph orthogonal complement is the closed span of
$(-C^*\Omega,\overline{C\Omega})$ with Weyl operators compactly localized in the open complementary arc. Indeed the entire orthogonal complement consists of $(-S^*v,\bar v)$ for $v$ in the domain of the antilinear adjoint. By (O1) and the polar formulas of O.2 that adjoint is the corresponding operator of the complementary arc, with the indicated Weyl core. The graph projection's first diagonal block is $(1+\Delta_c)^{-1}$, by projecting $(u,0)$, or minimizing $\|u-x\|^2+\|\Delta_c^{1/2}x\|^2$.

Each Weyl graph vector is a norm limit of the corresponding lattice graph vectors by (30),(32), using the full sector extension of §10.2. In fact the groups are products of the local position and momentum approximants, supported inside $I_N$ eventually since a positive margin was kept. The same applies to the complementary vectors, which are orthogonal to the lattice graphs by R.3. Thus the lattice graph projections converge strongly on this doubled current subspace to its graph projection. On the first dense family the error of projecting tends to zero by distance to the lattice graph. On the second the projection tends to zero by distance to its orthogonal complement. Use boundedness and the two closed spans. This argument requires no assertion of convergence on the orthogonal complement of the doubled current subspace in the larger space. It gives convergence on $\mathcal H_c$ of the first diagonal block into $\mathcal H_c$, hence of its powers by boundedness. Polynomial approximation proves (R7).


## R.5. Orthogonality of the four-interval vector — proved

Take four cyclic arcs covering the ring, with lengths divided by $N$ tending to strictly positive numbers and endpoints having limits. Use $q_N$ for the vector of (J5) in the vacuum, distinct from the height notation. It has bounded norm by J.3. On any weakly converging subsequence write its weak limit as $q$. Then for any $a\in\{x,y,z\}$ and positive integers $p,l$,
\[
                  \langle J_{+,-p}^a J_{-,-l}^a\Omega,q\rangle=0 . \tag{R8}
\]

To prove this, start with the $z$ axis. Take $f,g$ real smooth tests, each supported compactly in one of the four limiting open arcs. The two arcs used may be the same. Take
\[
             b=\sin(uJ_+^z(f)),\qquad a_0=\sin(v' J_-^z(g))
\]
for arbitrary real parameters $u,v'$. These are bounded selfadjoints preserving $\mathcal H_c$, the first acting there on just the plus Fock space, the second on just the minus one. They have selfadjoint contraction approximants $b_N,a_N$ on the prescribed lattice arcs converging strongly with adjoints by (30),(32),(I7), taking imaginary parts of the unitary approximants. Use the symmetrized product $Y_N=(a_N b_N+b_N a_N)/2$, so $Y_N\Omega_N\to a_0 b\Omega$ since the two limiting operators commute.

Consider each interval $I_N$ in the four-interval expression. If both supports are on the same side, $\Im\langle Y_N\Omega_N,z_{I_N}\rangle=0$ by the vanishing of a local unitary response. This holds also when the two supports overlap within that side. If they are on opposite sides, $a_N,b_N$ commute. Use (R6), interchanging roles when needed. For each fixed $T$ the pairing on its right tends to zero by (R7). Indeed in the limit the two vectors are a plus-sector vector times the minus vacuum, and the plus vacuum times a minus-sector vector. The spectral function of $\Delta_+\otimes\Delta_-$ preserves these two spaces and their decompositions into the vacuum and its orthogonal complement. The only common contribution could be the vacuum, on which $h_T((1+\Delta_c)^{-1})$ vanishes. The tail estimate in (R6) now gives the same zero limit on the left by letting $T\to\infty$.

Combining the four terms gives $\Im\langle a_0 b\Omega,q\rangle=0$, since the norms of $q_N$ are uniformly bounded. Divide by $uv'$ and send them to zero. The product on the vacuum is a tensor product, so norm differentiation of the two single sine factors is sufficient. We get
\[
                  \Im\langle J_+^z(f)J_-^z(g)\Omega,q\rangle=0 .
\]
This holds for arbitrary smooth tests vanishing near the four endpoints by splitting into arc pieces and adding. It holds for **all** smooth real tests by the point cutoff of §6.3 applied at the four endpoints as in §10.3. This uses the vacuum norm from (31) on each factor separately. In performing this step it is essential that the four-interval vector has bounded norm. A single $z_{I_N}$ need not have this property.

The positive modes and the zero modes kill $\Omega$. Using the sine and cosine at one frequency for each test, the resulting products are nonzero scalar multiples, both real and purely imaginary, of $J_{+,-p}^z J_{-,-l}^z\Omega$. This proves (R8) for $z$. The vacuum and all $q_N$ are spin invariant since the ground vector is a singlet and its marginal commutes with all rotations of the subsystem. Apply the converging global rotations to obtain (R8) for the other axes.

Return to a **single** interval $I_N$ with length and complement of order $N$. The finite-energy projections of $z_{I_N}$ orthogonal to the vacuum are uniformly bounded for each fixed window by (J11). Their subsequential limits have zero pairing with all the vectors in (R8) within that window. Indeed split $z_{I_N}$ by J.4. Choose $R\ge1$ fixed above the window, and project off the vacuum up to that cutoff. All terms at scales $s\le\epsilon N$ for $\epsilon<1/R$ cost at most $C_R\epsilon^{\gamma_0}$ in projected norm in total by (J10) at $r=N/R$ and the terminal-interval estimate of J.4. The other terms are bounded in number for fixed $\epsilon$, are of the form just treated with coefficients bounded by constants, and have all four fractions bounded below for that $\epsilon$. Extract limits of endpoints and weak limits on further subsequences. Then (R8) applies to every one. Send $\epsilon$ to zero, using purity to work with the shorter interval. This proves the asserted orthogonality for a single interval.


## R.6. Vanishing of the leading response error — proved

First consider $n/N$ in a compact subset of $(0,1/2]$. All statements can be checked subsequentially after matching the spectral windows, the spin rotations and the entries of (R2), and taking limits of endpoints. On scales $c N\le r\le N$ for any fixed $c>0$, (Q7) for (K5) with $U\le C r$ improves to
\[
                         R_I(Y)=o_c(L_0(N)^{-2}).                 \tag{R9}
\]
We use selfadjoint $Y$ as in K.2. To see this first take a fixed energy window. By (R2), the vectors
\[
     N^2 L_0(N)^2 \,\widetilde X_i(\tau)\Omega_N
\]
projected on that window approach the span of the products in (R8) there, uniformly in the bond and for $|\tau|\le C N$ with any fixed $C$. At the origin this follows because in $M\Omega$ only two creation modes can contribute. For the translations, the subspace spanned by those products in the window is invariant under limiting time and spatial translations by (I6)–(I8). On each smaller cluster of given limiting energy and momentum, the true time evolutions at $|\tau|\le C N$ converge to the corresponding scalar phases in the rescaled variable uniformly on that time range. The compact support in (K5) keeps all times in such a range. Spatial translations by all sites on each such cluster of given one-step sign have the corresponding limiting phases uniformly by the momentum identification in I.2. Explicitly the even-shift momenta are eventual exact integers in units $2\pi$ identified by the limiting projections, and the additional one-step signs on the mixed vectors are positive, relative to the vacuum. Thus projection onto the complement of the indicated span tends to zero. The vectors remain bounded in that window.

In $L_0(N)^2Y\Omega_N$ the sum of the absolute weights including the time integral, after removing $N^2$ as above, is $O(1)$, by the hypothesis on $U$. Hence the same assertion about approaching the span holds there. It pairs to zero in the limit with the orthogonal part of $z_I$ by R.5. The vacuum component contributes nothing to a response by selfadjointness. The tails of this pairing are uniformly negligible on increasing windows by (K5) and (J11), using $r\ge cN$. This proves (R9).

The same reasoning works for the term with $D_H^{-1}\phi(N D_H)X_{\rm tot}$ at the end of P.5. It also works for $A_N$ in (K7). For the first, the scaled gap bounds $D_H^{-1}/N$ on the orthogonal complement, with zero on the vacuum. For the second use the spectral formula in (K7), whose multiplier divided by $N$ is bounded on the singlet and first-momentum subspaces involved, with a uniform separation from resonance in scaled energy. Both scaled multipliers converge on fixed such clusters to scalars by continuity away from the excluded energies. Each spatial sum has weight $O(N)$, and the rapid bin bounds of (K7) and P.5 again handle tails. Thus these two response contributions are also $o(L_0(N)^{-2})$.

We detail the summation to this precision. In Q.3 take the threshold $c_0 n$ with $c_0$ arbitrarily small and fixed. The larger scales have bounded count for fixed $c_0$ and a fixed lower bound on $n/N$. Use the **whole** bond sum, without any locality cuts there, in (R9) with $U\le N$. The small-scale replacement by tent commutators has summed error bounded by
\[
              C c_0^\kappa L_0(n)^{-2}+o(L_0(n)^{-2}),
\]
by the same split at $\sqrt n$ in Q.3. The constant $C$ is independent of $c_0$ for all sufficiently small $c_0$. The (K11) tails above $n^\sigma$ are already $O(L_0(n)^{-3})$, with $\sigma>0$ fixed small and $n^\sigma<c_0 n$ eventually. Letting $c_0\downarrow0$ proves (Q6) with little-oh. For (Q9) also apply (R9) above the threshold, to both whole sums with the corresponding kernels. Below the threshold the dyadic sum in Q.4 now gives
\[
            C c_0(1+|\log c_0|)L_0(n)^{-2}+o(L_0(n)^{-2})
\]
by again splitting at $\sqrt n$. This proves (Q9) with little-oh for comparable lengths. Equations (P11), (K2) and the argument of Q.4, including the complement step for $n=N/2+1$, now give
\[
 S_{N+2}(n)-S_N(n)=\frac2{3N}(1-\theta\cot\theta)
                            +o\!\left(\frac1{N L_0(n)^2}\right)
\]
uniformly when $n/N$ is bounded below.

Choose any $0<\nu_1<\nu$ of (Q1). By (Q1) itself when $n/N\to0$ and the last display otherwise, the error is
$o((n/N)^{\nu_1}/(N L_0(n)^2))$ uniformly throughout $n\le N/2+1$ as $n\to\infty$. The Taylor error $O(N^{-2})$ for the chord fits this bound too. Sum as in Q.4. At the midpoint summing the little-oh errors to infinity gives $o(1/L_0(n))$. Over a fixed ratio of lengths the sum is $o(1/L_0(n)^2)$, and the parity change costs $O(1/n)$. At fixed $n$, summing from $N$ to infinity gives $o((n/N)^{\nu_1}/L_0(n)^2)$, by the convergent power sum in Q.4. This proves the first two lines of (R1). For the last line use the secants in P.6 of length $\lceil\epsilon n/L_0(n)\rceil$ with $\epsilon>0$ fixed. The scaled derivative error is bounded by $C\epsilon/L_0(n)+o_\epsilon(1/L_0(n))$. Let $\epsilon\downarrow0$. This proves (R1).

**Numerical.** `tests/modular.py` and `output/modular.txt` check the graph projection for rectangular and singular Schmidt matrices, (R5), the tail bound, opposite-factor cancellation, the scalar constant in (R4) and small finite-size values of the diagonal elements. The slow convergence suggested by the values does not enter the proof.

