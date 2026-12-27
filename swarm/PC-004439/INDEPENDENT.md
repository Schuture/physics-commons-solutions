# Independent one-site and Ising rotations

**Proved for the drive specified below.** All the conclusions of [BOOTSTRAP, Theorem B](BOOTSTRAP.md) hold with a pulse train using **only the original three types of interaction** \(X_x,Z_x,Z_x Z_{x+1}\), with mutually independent random angles in the train. The train requires no equality or reversal constraint on any angles. One can even take all its angles strictly positive. The static fields and bonds have the ordinary laws of (B1) and the main kick is spatially uniform. The drive has a countable, prescribed schedule within one finite period. It is a variant of the two-layer drive.

The result uses BOOTSTRAP, including the DHH geometric and counting lemmas identified in INTERVALS. The main issue in passing to independent rotations is the last velocity test. Without an inverse, omitting one rotation from a circuit does not free up the preceding and following angles for an independent test of its direction. We use two short random circuits at each end of an interval, and a sequence on the intervening interval whose relevant operator space has only polynomial dimension. A local change of coordinates preserves an omitted period exactly while changing the test.

## 1. Ensemble and theorem — **proved**

Retain (B1), including the first two stages of durations \(1/4\), and replace only \(P\) in BOOTSTRAP §1. The small parameter is \(\gamma\), \(T=\log(1/\gamma)\) as there. In the new pulse train each elementary gate has the form
\[
                \exp(-i w u Q),\qquad w\in [w_0/2,2w_0],
                   \qquad Q=X_x,\ Z_x,\ \text{or }Z_x Z_{x+1}.    \tag{J1}
\]
One may use either sign of the indicated \(Q\). The nominal widths \(w_0\) are given below. The \(w\)'s can vary arbitrarily in the stated intervals and are treated as deterministic. For example one can use a common multiplier in \((1/2,2)\) or a different multiplier for each class of gate. The \(u\)'s are mutually independent and independent of the fields and bonds. Use uniform laws on intervals of length in \([1,2]\) contained in \([-2,2]\). In particular \([1,2]\) is allowed. Signs and law parameters can be fixed in advance. For a stationary law use common parameters by gate type and condition on the round offsets as in BOOTSTRAP. Disjoint physical supports always have independent control parameters given those offsets. All bounds are uniform in these choices.

**Theorem J.** There is a \(\gamma_0>0\) such that for \(0<\gamma<\gamma_0\), with the train of §1.1, (B2)–(B3) and strict thermodynamic-first memory at every site hold, with exactly the spatial locality, independence, completeness and finite-volume bounds of Theorem B. In particular the probability that a given site fails the all-time polarization bound tends to zero at small \(\gamma\). Also (B5) holds on all open intervals with (B4) using the fields and the scaled parameters \(u\) in (J1). In this version a finite box is formed simply by **deleting elementary gates crossing its boundary or outside it**. A coordinate is assigned only to its actual physical support.

The assumptions include open intervals of strengths for the original disordered kicked chain and arbitrary relative changes of all pulse widths within the stated ranges, with no perfectly isolated spin or bond. The perturbations considered have bounded range and strength. The particular schedule and the upper and lower scales of the widths are hypotheses. In particular no assertion about a general open ball in the unweighted supremum norm of arbitrary drives follows.

### 1.1. The schedule

The following two lists of rotations will be used. The order given is chronological.

* \(F(q)\) on a \(q\)-site interval uses \(10^4\,16^q\) successive trials, all with \(w_0=\gamma^{100q}\). A trial starts with a \(Z\) rotation on the leftmost site. Then, from left to right on each successive pair, use sixteen copies of the ordered axes \(X_1,Z_1,X_2,Z_2,Z_1Z_2\) on that pair. For \(q=1\) simply use three copies of \(X,Z\) following the initial \(Z\).
* \(G(l,M)\) on \(l\ge2\) sites, for integer \(M\ge M_0\), \(l\le\lceil M^{.90}\rceil\), has two lists, separated by one \(Z_1\) rotation with \(w_0=\gamma^M\). Here and in the proof of this list, sites are numbered from 1 to \(l\). Each list has \(100(l+1)^6\) trials. A trial starts with a \(Z_2\) rotation, called its probe, of nominal width
  \(\rho=\gamma^{10^6 M}\).
  Next use three successive passes of
  \[
         X_1,\ Z_1 Z_2,\ X_2,\ Z_2 Z_3,\ X_3,\ \ldots,\
                             Z_{l-1}Z_l,\ X_l .
  \]
  In these passes the nominal width on any gate meeting either endpoint is \(\gamma^M\), and on every other gate it is \(\gamma^{100 M^{.03}}\). Use a fixed \(M_0\) large enough that \(100 M^{.03}<M\) throughout.

Repetition of an axis always means a **fresh** independent gate. Include the following operations in \(P\).
1. Include a separate copy of \(F(q)\) on every interval of length \(q\ge1\), with ordering index \(k=q\).
2. With index \(k=\lfloor M^{.03}\rfloor\), for every \(M\ge M_0\), \(\lceil M^{.30}\rceil\le q\le\lfloor M^{.45}\rfloor\), and every \(l\) as above, take two disjoint blocks of \(q\) sites with their facing endpoints at distance \(l-1\). Use the following sequence on every translate. First apply one \(F(q)\) on each block, denoted jointly by \(V^-\). Then apply \(G(l,M)\) from the inner endpoint of the left block to the inner endpoint of the right block **inclusive**. Finally apply one more \(F(q)\) on each block, denoted jointly by \(V^+\).

Order all operations by increasing \(k\), using a fixed order within ties, for instance item 1 first then lexicographic order of the remaining integers. As in BOOTSTRAP, for each shape use rounds with left endpoints in one residue class modulo its total length, to run disjoint copies in parallel. One can choose independent uniform cyclic offsets for the shapes, and condition on all of them. In a finite restriction even the shapes extending outside the box contribute every elementary rotation supported in it. There is no sharing of a random variable across different slots.

Allot time \(\sqrt{w_0}\) to an elementary rotation, with the normalized \(2\sin^2\) profile of BOOTSTRAP §2. This fits in time \(1/2\) for sufficiently small \(\gamma\). Indeed for a given \(k\), the number of \(M,q,l\), the numbers of residue classes, and the numbers of slots for the \(G\) lists are polynomially bounded in \(k+1\), since \(M<(k+1)^{1/.03}\). Every \(F(q)\) used has \(q\ge k\), and the total time for one such list is at most \(10^4\,16^q(1+80q)\gamma^{50q}\le\gamma^{40q}\). Every other individual duration is at most \(\gamma^{50k}\). Polynomial factors can be absorbed uniformly. Thus the duration of the part with index at least \(k\) is at most \(C\gamma^{30k}\), and the per-site sum of widths in that part is at most \(\gamma^{30k}\), after decreasing \(\gamma_0\). The strength at any site at any time there is at most \(8\gamma^{50k}\) because simultaneous gates are disjoint. Complete the period with zero strength. This gives bounded continuous profiles for the added pulse, including at accumulation. The countable products in any finite box converge absolutely in the sense of a summable series of distances of factors to the identity. Equations (U5), (U8) and (U9) of PULSES apply, giving also simplicity almost surely and the stated interpretation of the thermodynamic limit. For a common suffix \(S\) after any one of the complete operations of index \(k\), in a box of length \(n\) we have
\[
                             \|S-1\|\le C n\gamma^{30k}.           \tag{J2}
\]
Disjoint operations can be placed after the particular copy in applying this convention.

## 2. Controlling a full matrix algebra with independent angles — **proved**

Use the real Hilbert space of traceless Hermitian matrices with inner product \(\operatorname{Tr}(A B)/D\) in dimension \(D\); we denote its norm by \(|\cdot|_2\) in this appendix. The nonidentity Pauli strings are an orthonormal basis. The norm of a linear functional on this space below is for this inner product. The coordinate cube of a finite list has ordinary Euclidean metric. Its angles are \(w_j u_j\).

For \(V=F(q)\), take the real differential
\[
              \mathcal L_V(x)=\sum_j x_j i(\partial_{u_j}V)V^* .
\]
With probability at least \(1-e^{-c T q^2}\),
\[
                   \|\mathcal L_V^* B\|_2
                        \ge e^{-C T q^2}|B|_2                      \tag{J3}
\]
for every target in this matrix space, where the left side is Euclidean norm in the controls. Even the initial \(Z\) coordinates of the trials suffice. We prove this fact uniformly in position and all the widths allowed above.

First, for one trial the rotation following the initial \(Z\) can carry that axis to any nonidentity Pauli up to sign at choices of \(0,\pm\pi/4\) for the physical angles, for polynomial evaluation. On one site \(X,Z\) quarter turns take each nonidentity axis to any other up to sign. On a pair a single-site Pauli can be sent to \(X\) on that site, and a \(ZZ\) turn then produces a two-site string. By local turns this reaches any pair of nonidentity factors. To move a lone axis to the other site, in the two-factor string make the first factor \(Z\) and the second \(X\), and turn by \(ZZ\) once more, leaving only the second site active. Inverses are available at evaluation. Thus the graph of all fifteen strings under these moves is connected and has simple paths of length at most fourteen. One move per copy of the five axes suffices. Moving left to right from a nonidentity initial axis one can set each desired factor in turn, keeping a nonidentity input for the next pair unless the remaining target is the identity. This proves the claim also with identity sites in the middle. For a single site the indicated three copies suffice.

We recall the interpolation estimate used in (B9). If the angles in \(L\) rotations are independent as in (J1), a function \(f\) of trigonometric degree at most two in each physical angle with modulus at least \(v>0\) at any evaluation point satisfies
\[
                   \mathbb E |f|^{-1/8}
                          \le v^{-1/8}\prod_{j=1}^L(C/w_j).       \tag{J4}
\]
The proof only used the one-variable interpolation on the whole circle and the interval density bound \(1/w_j\). In particular sampling only positive angles has no effect on this estimate. The degree bound holds for a linear functional on the conjugated axis since each rotation has the form \(\cos(wu)-iQ\sin(wu)\).

For a fixed \(|B|_2=1\), reveal the trials in reverse time order. At each trial, the action of the revealed suffix replaces \(B\) by some other unit traceless Hermitian matrix. Some Pauli has inner product of modulus at least \(2^{-q}\) with it. Apply (J4) to the unscaled initial \(Z\) axis acted upon by the subsequent rotations of the trial and that suffix. There are at most \(80q\) angles. The inverse moment is bounded by \(\exp(9000 T q^2)\) at large \(T\). Thus the probability of a pairing smaller than \(\gamma^{10^6 q^2}\) in modulus is at most \(\exp(-10^5 T q^2)\), conditionally on all later trials. Failure of every trial costs this bound raised to \(10^4\,16^q\). To make it simultaneous, take a net of the unit sphere at radius \(\gamma^{10^6 q^2}/2\). Its cardinality is at most
\[
                        (1+4\gamma^{-10^6 q^2})^{4^q},
\]
by disjoint balls of half the radius at a maximal separated set. All tested unscaled axes have norm one. Subtract the net radius, then multiply by \(w_j\ge\gamma^{100q}/2\). This proves (J3).

On (J3) the left differential is onto and has a right inverse of norm at most \(e^{C T q^2}\), by singular values. In particular a contraction on the interval is a linear combination of the identity and the scaled left generators at the list end, with coefficient sum at most \(e^{C' T q^2}\). Indeed \(|O|_2\le1\) for a contraction, the identity is handled separately, and the \(\ell^1\) norm costs at most the square root of the number of coordinates. Decompose into real and imaginary Hermitian parts for complex operators. In the whole physical period this combination gives exactly \(S O S^*\) for the suffix \(S\) of the list, with the same coefficients for restrictions containing the list. Consequently, with the single-interval lists of §1.1, (B8) holds including its accuracy by (J2), on their respective good events.

## 3. Testing a product of separated spins — **proved**

Use \(G(l,M)\) in §1.1. We will approximate \(X_1 X_l\) by the left generators up to the end of \(G\). The calculation uses a small space of products of Majoranas. Define
\[
    c_{2j-1}=X_1\cdots X_{j-1}Z_j,\qquad
    c_{2j}=X_1\cdots X_{j-1}Y_j .
\]
The \(c\)'s are Hermitian anticommuting involutions (anticommuting for distinct indices), as follows directly from their strings. The \(i c_j c_{j+1}\) are the consecutive axes of a pass up to sign. A rotation about such an axis rotates just the two corresponding \(c\)'s by twice the angle, as one checks by multiplying the two factors of the conjugation. It preserves the real span \(\mathcal K\) of
\[
                 i c_j c_k c_s,\qquad 1\le j<k<s\le2l .
\]
Indeed when both rotated indices occur their product is unchanged, and when just one occurs the result is a linear combination of two triples. These Hermitian monomials are orthonormal for the normalized trace, since distinct Majorana products are different Pauli strings up to phase. To see the latter, the \(2l\) Majoranas generate all Paulis by the displayed formulas and the one-site \(X_j\)'s from neighboring Majoranas, and by anticommutation there are at most \(2^{2l}\) distinct ordered products modulo phase.

### 3.1. One list

Within either of the two lists omit all probes (the \(Z_2\) rotations) when computing the conjugations by later rotations. Call the resulting list unitary \(G_*\). For each probe position the **unscaled** axis \(Z_2=i c_1 c_2 c_3\), conjugated by the later remaining gates through the end of that list, lies in \(\mathcal K\). With probability at least \(1-e^{-c T M}\) these ideal axes can represent any unit vector in \(\mathcal K\) with coefficient sum at most
\[
                                  \gamma^{-2000 M}.                \tag{J5}
\]

To prove it, repeat the net argument of §2 in \(D_3=\binom{2l}{3}\) real dimensions. In three passes, at evaluation angles \(0,\pm\pi/4\) the three indices can be moved to any prescribed three positions. First move the third index to its desired position by successive swaps to the right, then the second, then the first. An earlier suffix in the reverse exposition is a known orthogonal action on \(\mathcal K\). Thus for each unit test vector there is an evaluation with pairing of modulus at least \(D_3^{-1/2}\). In (J4) there are at most \(6l\) rotations including at most twelve with nominal width \(\gamma^M\). The log inverse-moment bound is at most
\[
             12 T M + 600 T l M^{.03}+C l+C\log D_3
                          \le 20 T M                              \tag{J6}
\]
for large \(M,T\) because \(l\le\lceil M^{.90}\rceil\). At threshold \(\gamma^{1000 M}\) the failure probability per trial is at most \(e^{-100 T M}\). The net costs at most \((1+4\gamma^{-1000 M})^{D_3}\), absorbed by using \(100(l+1)^6\) trials. The same singular-value argument and conversion to coefficient sum gives (J5).

The use of the ideal conjugations here is legitimate because the physical probes have width at most \(2\rho\). Replacing the ideal axes by the true unscaled probe axes after conjugation through their respective lists costs at most \(C(l+1)^6\rho\) per axis. The unitary itself moves by at most \(C(l+1)^6\rho\) under the same change. These bounds follow by telescoping rotations.

### 3.2. Using both lists

Let \(G_{*,1},G_{*,2}\) be the two ideal list unitaries, \(R=e^{-i\theta Z_1}\) the intermediate rotation, and \(D=i c_2 c_{2l-1} c_{2l}\). Then
\[
           R D R^*=\cos(2\theta)D\ \pm\ \sin(2\theta)X_1 X_l.       \tag{J7}
\]
This follows by anticommutation with \(Z_1=c_1\) and \(i c_{2j-1}c_{2j}=X_j\). The event \(|\sin(2\theta)|<\gamma^{2M}\) has probability \(O(\gamma^M)\) by (J1), since \(w\ge\gamma^M/2\) and the angles are small.

Use (J5) on the first list to form \(D\), then transport to the end by \(G_{*,2} R\). Subtract \(\cos(2\theta)\) times the representation of \(G_{*,2}D G_{*,2}^*\) in the second list. This vector still belongs to \(\mathcal K\). Divide by the signed sine in (J7). In total the unscaled coefficient sum is at most \(2\gamma^{-2002 M}\), and the result with ideal axes is \(G_{*,2}(X_1 X_l)G_{*,2}^*\). This last operator differs in norm from \(X_1 X_l\) by at most \(C(l+1)^6\gamma^M\), since the rotations meeting an endpoint have that total angle bound and the others commute with the operator. The error from replacing all the ideal axes by the actual ones, including the suffix in the second list, is at most \(C(l+1)^6\rho\gamma^{-2002 M}\) in operator norm. The exact representation in \(\mathcal K\) was in a finite-dimensional matrix space, and each error here is bounded directly in operator norm on the corresponding conjugation.

Finally rescale the axes by their actual widths, losing at most \(2/\rho\) in coefficient sum. Thus, except with probability \(\le e^{-c T M}\), the actual scaled left generators of \(G\) up to its end suffice for an approximation to \(X_1 X_l\) with
\[
             \text{error }\le\gamma^{.9 M},\qquad
             \text{coefficient sum }\le\gamma^{-2\cdot10^6 M}.    \tag{J8}
\]
Deleting both sets of probes, the intermediate rotation and all the pass rotations meeting either endpoint gives an omitted unitary \(\widehat G\). It acts entirely between the endpoints and
\[
                      \|G-\widehat G\|\le\gamma^{.95 M}             \tag{J9}
\]
for sufficiently large \(M,T\), by summing the deleted angles. The omitted evolution need not be close to the identity on the intervening spins.

## 4. Varying the endpoint coordinates at a fixed omitted period — **proved**

Fix one of the two-block sequences in §1.1 contained in a finite box. Write \(A,B\) for its two blocks, \(X_A,X_B\) for \(X\) at the respective facing endpoints, and \(S\) for the common suffix after the entire sequence. In this section \(D(O)\) denotes a linear functional on the two-block algebra, of operator-norm dual norm at most two. We allow it to depend measurably on **all** other data, but its dependence on the four \(F\) lists in this sequence must be through \(V^+V^-\) only. For example it can be a difference of expectations of \(S O S^*\) between two simple eigenstates of the omitted period in which \(G\) is replaced by \(\widehat G\). Indeed \(\widehat G\) commutes with \(V^+,V^-\), so the omitted period is unchanged at fixed product. If the spectrum is multiple, define the functional to be zero for this example. A deterministic measurable ordering of the eigenvalues is understood.

For a sufficiently large fixed constant \(C_0\) let \(v=e^{-C_0 q}\). Consider the conditions
\[
 \begin{split}
    &|D(V^+ (P_A P_B) V^{+*})|\ge v ,\\
    &|D(V^+ (X_A X_B) V^{+*})|\le\gamma^{M/2},                    \tag{J10}
 \end{split}
\]
where \(P_A,P_B\) are any nonidentity Pauli strings on their blocks, interpreted as commuting operators on the tensor product. There is one exceptional event for the four lists of probability at most \(C e^{-c T q^2}\), **common to all functionals**. On its complement the probability of (J10), for a fixed permitted rule defining \(D\) and a fixed \(P_A,P_B\), is at most
\[
                              e^{C T q^2}\gamma^{M/16}.            \tag{J11}
\]
The probability here is the measure of the intersection with the complement. No conditional density given that event is being used.

### 4.1. Lifts of small rotations

Take the Euclidean parameter vector \(x\) of all the normalized controls \(u\) in the four lists. Its distribution is constant density on a rectangular box by independence. Its dimension is at most \(e^{C q}\). Require (J3) for each list and require distance at least \(e^{-C_1 T q^2}\) to every face. By (J3) and a union bound on the faces these requirements cost only the common exceptional event above, for fixed large \(C_1\). Use the name good for points passing them.

For one list \(V\), use the left differential in §2, and its right inverse
\[
               \mathcal H_V=\mathcal L_V^*
                       (\mathcal L_V\mathcal L_V^*)^{-1}.
\]
The matrix spaces here have a fixed orthonormal basis of traceless Pauli strings. On a ball of radius \(e^{-C_2 T q^2}\) about a good point, all the minimum singular bounds are at least half the threshold in (J3), and the ball is interior to the parameter box, for large fixed \(C_2\). Indeed each derivative of a product with respect to one of its coordinates has operator norm at most two, and each second derivative at most four. In particular the Euclidean operator norm of the matrix differential of \(\mathcal L_V\) is at most \(e^{Cq}\) by summing its columns and using \(|\cdot|_2\le\|\cdot\|\). A perturbation of a matrix by norm \(\epsilon\) changes the lower bound in (J3) by at most \(\epsilon\), by the triangle inequality. On the resulting neighborhoods, \(\mathcal H_V\) and its first derivatives are bounded by \(e^{C_3 T q^2}\). This follows from (J3) and \(\partial D^{-1}=-D^{-1}(\partial D)D^{-1}\), using fixed powers of the preceding bounds.

For a traceless Pauli axis \(Q\) on one endpoint block let \(R(t)=e^{-it Q}\). We can implement
\[
                    V^+\mapsto V^+ R(t),\qquad
                    V^-\mapsto R(t)^* V^-                          \tag{J12}
\]
by an ordinary smooth flow on the two corresponding parameter lists near any good point. The other block is unchanged. In fact the vector field on the positive list is \(\mathcal H_{V^+}(V^+ Q V^{+*})\) and on the negative list it is \(\mathcal H_{V^-}(-Q)\), using the factors on the specified block only. Multiplying by the differential proves the infinitesimal identities, which integrate to (J12). The target axes are in the traceless Hermitian space, so there is no omitted scalar direction in this argument.

The lengths and derivative norms of these vector fields are at most \(e^{C_4 T q^2}\) by the same estimates. We use at most four flows, each for a time of absolute value at most
\[
                                h=e^{-C_5 T q^2}
\]
with \(C_5\) sufficiently large. Starting at any good point we can follow them, or their inverses in reverse order, without leaving the neighborhood just constructed. For example take \(4 h e^{C_4 T q^2}<e^{-C_2 T q^2}/2\). The local solution exists and is unique by the integral equation with bounded Lipschitz vector field on these balls. Its derivative in initial data solves the linear variational equation, by differencing the integral equations. Integrating the norm bound for that linear equation and its inverse gives singular values of the composite derivative between \(\exp(\pm4 h e^{C_4 T q^2})\), in the sense of lower and upper bounds respectively. Thus its absolute Jacobian determinant is between \(1/2\) and 2, since the ambient dimension is at most \(e^{C q}\) and \(C_5\) can be increased. The flow is one-to-one on its domain by uniqueness, with inverse the reversed flow. The field formula on the open set of surjective differentials is common to all the neighborhoods. In particular these are genuine changes of variables on open domains containing the required good points.

### 4.2. A change of variables bound

Choose two Pauli rotations on each block whose product can send \(X_A\) or \(X_B\) to the corresponding test Pauli up to sign by quarter turns. They are arbitrary Pauli axes in (J12), with a zero turn allowed. Existence follows from the anticommuting intermediate in BOOTSTRAP §2, on any number of spins. Write \(R(t)\) for the resulting ordered product on both blocks with four variable angles \(t\in[-h,h]^4\), and \(\Phi_t\) for the lifted transformation. It gives (J12) with this entire product. Only the coordinate change uses these general axes, each physical gate is still (J1).

Fix all other randomness. Let \(E\) be the set of good targets satisfying (J10). For each \(t\), apply \(\Phi_t^{-1}\) starting at these **targets**. The ratio of their measure to that of the resulting preimage is at most two, by the Jacobian bound and the constant joint density. At any such preimage \(x\), \(D\) has exactly its target value since the product is fixed. Moreover
\[
  |D(V^+(x)(P_A P_B)V^+(x)^*)|\ge v/2
\]
by the first condition and \(\|R(t)-1\|\le4h\), taking \(C_5\) larger if needed. The second condition reads \(|f_x(t)|\le\gamma^{M/2}\), where
\[
       f_x(t)=D\!\left(V^+(x) R(t)(X_A X_B)R(t)^* V^+(x)^*\right).
\]
The value of \(D\) in this formula uses \(x\). Average the upper bound on the target measure over \(t\) uniformly. For each \(x\) we can discard any preimage-domain constraints, keeping just the lower bound at \(x\) and the smallness of \(f_x(t)\). This is an upper bound by Fubini on indicator functions. The polynomial \(f_x\) has degree at most two in each angle and modulus at least \(v/2\) at the prescribed quarter-turn evaluation. By (J4) and Markov, the angle average for this \(x\) is at most
\[
                         (2/v)^{1/8}(C/h)^4\gamma^{M/16}.
\]
The polynomial can be evaluated at the quarter turns without ever lifting the flows up to such angles. Integrating over \(x\) proves (J11). This direction of applying the change of variables avoids presupposing a particular distribution of the two lists conditional on their product.

## 5. Modification of the induction — **proved**

Use the induction for (B5), keeping the same \(K,\beta,\varepsilon,p,b,N_0,r_0,H\) as in BOOTSTRAP. In particular \(p=s_*a/(2K)\) there. The nominal widths and the pulse sequence of §1 do not depend on \(p\). We detail the changes, including the number of disorder variables.

### 5.1. Input estimates

The number of \(u\)'s in a fixed spatial box is now countably infinite. The sum of their widths is bounded by \(C n\) even after adding all field parameters with width one. Consequently there are at most \(C n/z\) coordinates of width \(\ge z>0\), and the maximum in (B4) exists, since each derivative difference is bounded by \(2w\). The functions of the parameters used here are measurable by finite truncation of the pulse train and the finite-dimensional constructions of the interval proof. Within a coordinate the period rotation is exact, also for the countable products, with left generator as in (B7). The h-derivatives use the same right generators as there.

Use (B10) with the actual elementary supports of (J1). Their profiles have norm and first coordinate quotients at most \(C\gamma^{50}\), including the gauge variation in the fields, with a bounded number at a site at any fixed time. The sum of all profiles for any given support is a single profile in (B10), as in §3.1 there. All input restrictions for the proof of (I22) are now restrictions to physical supports. In the integration giving (I25) only \(C |B|/\eta\) coordinates need to be tested, because of the threshold \(2\eta\) on the velocity, \(\eta=\varepsilon^{aL_i}\). The per-line estimate in INTERVALS §5.3 costs \(C\eta^{-5}\) (one power for slope and four for the mesh), so (I25) with exponent 6 still holds. The coordinates can be integrated by product measure since all parameters on different supports are independent, also on the same support. All orderings in the six groups remain unchanged. On lines used to prove (B12) take a countable intersection of full measure sets. The quotient proof is per coordinate. Thus the entire exterior construction, including (B13)–(B15), holds.

For (B16) we require the comparison only for coordinates with \(w\ge\gamma^{C_K r_0}/2\) and physical supports as there, using the \(C_K\) of (B12). This includes every possible witness in (B12). Their number at most \(C n e^{C_K T r_0}\) is harmless both in summing (B21) and in §6.1 of BOOTSTRAP, since \(r_0=o(H)\). In (B17) use the standalone \(F(8H)\) on the indicated interval. Its slots are on subsets of that interval and retained in both versions. The count is at most \(e^{C H}\). The localized relative unitaries and generator comparison used in (B19)–(B20) follow by exactly the same weighted estimate in BOOTSTRAP §5.1 for the new profiles, with no gates of support length greater than two. In detail the instantaneous per-site sum weighted by \(e^{T |I|}\) of the added gates is at most \(C\gamma^{48}\). The one-period estimates for these profiles, also when interpolating a bounded number of cuts, pass from finite truncations by convergence of products and of the sums of widths. Thus the proof of (B16), (B17) gives the same conclusion and probability cost. Equations (B22) and its single-restoration version follow.

Require (J3) for all standalone lists on \(8H\) and \(32H\) sites inside the original box. Their total failure probability is \(\le C n e^{-c T H^2}\). Using (J2) and §2 for \(8H\), the pair test of BOOTSTRAP §6.2 proves (B23) with a lower bound \(e^{-C T H^2}\), and §7.1 there gives the product conclusion for \(d\ge n^{.86}\). No test from the second, two-block operation is needed so far.

### 5.2. An adjusted spacing threshold

Choose
\[
             M=\lfloor pn/10^9\rfloor,\qquad
             s=\gamma^{M/100},\quad \xi=\gamma^{M/10}.             \tag{J13}
\]
For sufficiently large \(n\) this is an available index \(M\ge M_0\), and \(H^2=o(M)\). Thus (B23) holds with this \(s\). A witness for the alternative at threshold \(s\) must have width at least \(s/2\). The union of (B24)–(B25) therefore costs at most
\[
                  C n\, 2^{4n}\xi/s^3\le e^{-c T M}.
\]
Here \(M\) is asymptotically a fixed positive multiple of \(n\), so \(T\) can absorb the dimension cost. This proves a full spacing bound \(\xi\) on the complement, before the last derivative test.

### 5.3. Testing the remaining pairs

Pairs of eigenstates with different exterior labels in (B22) already have the required velocity difference by §6.1 there. For a pair sharing the label, take the distinguishing projection used in BOOTSTRAP §7.2. In the case of a single selected site, or two at distance at most \(16H\), conjugate by \(W\) and approximate on a single interval of length \(32H\), using at least \(H\) buffers where available. Its expectation difference stays at least \(1/3\). If \(d\ge n^{.86}\), use the product conclusion in basis \(W\) and the projection on a single block as in §7.2 there, enlarged to \(8H\) sites. For either test (J2) and the corresponding standalone list, with representation cost \(e^{C T H^2}\), give a derivative difference at least \(e^{-C' T H^2}>\gamma^{pn}\). In these estimates choose \(n\) so that all padded lengths are available.

It remains to treat
\[
                             16H<d<n^{.86}.                       \tag{J14}
\]
Take \(q=8H\) and blocks of length \(q\) containing the two balls in (B22), with \(H\) further buffer around each where available. Padded blocks can be chosen disjoint by (J14). Denote them by \(A,B\) in spatial order. Their facing endpoints have distance \(l-1\), with \(l\le n^{.86}+2q+1\), so §1.1 includes the specified sequence at \(M\) for all sufficiently large \(n\). In particular \(M^{.30}\le q\le M^{.45}\), \(l\le\lceil M^{.90}\rceil\).

The two vectors on the union of balls in (B22) are nearly orthogonal. As in BOOTSTRAP §7.2 take a projection on one of them and conjugate it by \(W\). There is an operator of norm at most two on \(A\cup B\) giving an expectation difference of at least \(1/3\). To justify the localization on this **disconnected** set, expand the projection on the original union in Pauli products. There are at most \(4^{4H+2}\) coefficients of modulus at most one. Each product has two factors localized after conjugation by (T7) to their respective blocks with errors at most \(e^{-c T H}\). Multiplying, summing and absorbing \(e^{C H}\) proves the approximation. If either single-block marginal has trace-norm difference at least \(1/100\), use a norm-one witness and the single \(F(q)\) list there as before. We can suppose both differences are smaller than \(1/100\).

Apply (J8) to the specified sequence. Also require the common good event in §4 for its four endpoint lists. We can impose these for every prescribed pair of blocks in the \(n\)-site box at this \(M,q\), at total cost \(\le C n^2(e^{-c T M}+e^{-c T q^2})\). Use the period with \(G\) replaced by \(\widehat G\) from (J9). The omitted period is within \(\gamma^{.95 M}\) of the full one, so by the spacing bound of §5.2 it has simple spectrum and its individual spectral projections match the full ones to operator-norm error at most \(\gamma^{.8 M}\), by the same projection argument as (B28). Use the functional \(D\) of §4 defined by the matched omitted eigenstates with the common suffix \(S\) after the whole sequence. Since \(\|S-1\|\le Cn\gamma^{30\lfloor M^{.03}\rfloor}=o(1)\), the omitted pair with this suffix still has a joint witness of norm at most two giving difference at least \(1/4\), and its single-block trace-norm differences are at most \(1/50\). This uses trace-norm distance at most twice the operator-norm distance for two rank-one projections, and the dual test by contractions for marginals.

Expand the witness in products of the Pauli bases rotated by \(V^+\) on the two blocks. The two terms obtained by projecting onto just one block, by normalized partial trace, have norms at most two. The identity contributes zero. Thus the sum of the terms with both factors nonidentity must contribute at least \(1/4-4/50\) in modulus. Its coefficient sum is at most \(2\cdot 4^{2q}\). Consequently some \(P_A,P_B\) give the first inequality in (J10), with a fixed \(C_0\). The rotation by \(V^+\) here need not be close to the identity.

For each choice of blocks, use (J11) for all ordered pairs of **omitted** eigenstates, and all Pauli products in that test. The cost is at most
\[
            C n^2\,4^n\, 4^{2q}\, e^{C T q^2}\gamma^{M/16}
                                      \le e^{-c T M}               \tag{J15}
\]
since \(q^2=o(M)\) and \(T\) can be chosen sufficiently large. This is a union bound on the original sample space. The common exceptional event for the coordinate changes was charged once per sequence. We did not condition on spacing, on the location of the two selected sites or on a distinguished pair in making the estimate. The witness obtained above therefore gives
\[
                     |D(V^+ X_A X_B V^{+*})|>\gamma^{M/2}.
\]
The full expectation difference with suffix \(S\) still exceeds \(\gamma^{M/2}/2\), by the \(\gamma^{.8M}\) projection estimate. Now conjugate (J8) by \(S V^+\). Its generators become exactly the physical scaled probe generators. The error \(\gamma^{.9M}\) is negligible on this scale. The coefficient sum bound shows that at least one coordinate distinguishes the full pair's velocities by
\[
               \tfrac14\gamma^{(2\cdot10^6+1/2)M}
                                                   > \gamma^{pn},
\]
using (J13). This proves the final derivative test.

### 5.4. Conclusion

All the new probability costs are \(o(\gamma^{b(1+\log n)})\) uniformly for sufficiently large \(T\), as in BOOTSTRAP §7.4. Constants can be fixed before the starting length is chosen. The start by CLUSTERS (C1) is unchanged because the added factor is field independent and its distance to the identity is bounded by the sum of its rotation angles, at most \(C n\gamma^{30}\). Hence (B5) follows by induction with the same form of \(p,b>0\). This also makes the use of small probability of treatment failures valid at all scales, unconditionally. Finally BOOTSTRAP §8 applies, using the one-period boundary estimate from §5.1 above, and the finite-range physical version of (U8). This proves Theorem J.

**Numerical.** verify_channels.py checks the Majorana and triple identities through five spins and tests the representations and the accumulated error, including the intermediate rotation and the small gates, on smaller systems. One example is quite ill-conditioned. The output reports the absolute residual as well as a residual normalized by coefficient size. The proof uses singular-value bounds independent of that computation. verify_charts.py tests the two-site axis list, the differential, the lifted equations and small-time product preservation, including a finite-difference Jacobian in one example. It also tests the two-block witness, the degree and elementary net bounds. The other numerical checks used in this argument are those of BOOTSTRAP and its dependencies. These are small numerical examples, without certification.

**Limitation.** The schedule gives opportunities for independent rotations at arbitrarily fine time scales with a large dynamic range. The width exponents in the proof are deliberately inefficient. The result does not take a cutoff of this sequence to be an infinite-time localized model, nor does it send its nonzero widths to zero at fixed main kick.
