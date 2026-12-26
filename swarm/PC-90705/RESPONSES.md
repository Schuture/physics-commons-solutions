**Summary — proved.** We give dimension-independent estimates on the derivatives of the entropy of a lattice interval. A bound on a log ratio controls the entropy gradients in a four-interval identity. A decomposition into such identities isolates the two endpoints of a single interval. Combining it with the diamond estimate (G2) gives a local formula for the response to a perturbation at one end. These statements use [NOTES.md](NOTES.md) and, for the last energy estimate, [FIELDS.md](FIELDS.md).

# Entropy derivatives at interval endpoints

## J.1. Finite-dimensional estimates — proved

For a unit vector $\xi$ write $Z_E=-\log\rho_E$ on the support of the density matrix on $E$, and zero on its kernel, with the identity on the remaining system implicit. On the whole system define
\[
 z_E(\xi)=Z_E\xi,\qquad
 L_{A,C}(\xi)=z_A(\xi)+z_C(\xi)-z_{AC}(\xi)
\]
for disjoint systems $A,C$. Schmidt decomposition gives $z_E=z_{E^c}$. For any differentiable curve of unit vectors the derivatives of $S(E)$ and $I(A:C)$ are $2\Re\langle\xi',z_E\rangle$ and $2\Re\langle\xi',L_{A,C}\rangle$, respectively. Indeed for the coefficient matrix of the pure state the entropy is the sum of $-s^2\log s^2$ on singular values $s$. This function is continuously differentiable even at zero. The trace derivative follows, for example, by applying the function to the selfadjoint block matrix with that coefficient matrix and its adjoint off diagonal, dividing the trace by two and approximating the function with its first derivative by polynomials. The additional multiple of $\Re\langle\xi',\xi\rangle$ vanishes.

Take $P=\rho_{AC},Q=\rho_A\otimes\rho_C$, and eigenvectors $u_i,v_j$ with eigenvalues $p_i,q_j$, respectively. Use a real random variable $D$ with law
\[
  D=\log(p_i/q_j)\quad\text{with mass }p_i|\langle u_i,v_j\rangle|^2 ,
\]
discarding zero masses. The support of $P$ is contained in that of $Q$ by positivity. Then
\[
 \mathbb E D=I(A:C),\quad \mathbb E D^2=\|L_{A,C}(\xi)\|^2,\quad
 \mathbb P(D<-x)\le e^{-x},\quad
 \mathbb P(D>2x)\le 2 E_{e^x}(P,Q)+2 e^{-x},\qquad x\ge0.            \tag{J1}
\]
The first two are matrix multiplication, and $\mathbb E e^{-D}\le1$. For the last estimate set $t=e^x$, $R=tQ+(P-tQ)_+$, $W=\sqrt P R^{-1/2}$ on the support. Then $\|W\|\le1$ and $\sqrt P=W\sqrt R$ differs in Hilbert–Schmidt norm from $W\sqrt{tQ}$ by at most $\sqrt{E_t(P,Q)}$, as in §4.1. The squared entries of the latter matrix in the indicated two bases, summed over $p_i>t^2q_j$, are bounded in sum by
$\sum_{ij} p_i |\langle u_i,W v_j\rangle|^2/t\le1/t$.
This proves (J1). Also
\[
              \|L_{A,C}(\xi)\|\le C(1+\mathbb E D^4)^{1/2} I(A:C)^{1/4}.            \tag{J2}
\]
Indeed $\mathbb E(e^{-D}-1+D)\le I$, and $x^2\le C(1+|x|)(e^{-x}-1+x)$ for real $x$. Apply Cauchy–Schwarz, using the elementary bound on $|x|>1$ with $\mathbb E(|D|^2 1_{|D|>1})\le(\mathbb E D^4)^{1/2}\mathbb P(|D|>1)^{1/2}$, and $x^2\le C(e^{-x}-1+x)$ on $|x|\le1$. For $I>1$ use the second moment directly.

A useful modulus for these gradient vectors is
\[
 \|L_{A,C}(\xi)-L_{A,C}(\xi')\|
       \le C(1+B) \|\xi-\xi'\|^{1/4}                               \tag{J3}
\]
if the two fourth moments are at most $B^2$. Indeed the derivative at zero of
\[
 \rho_A^{-it}\rho_C^{-it}\rho_{(AC)^c}^{it}\xi
\]
is $i L_{A,C}(\xi)$ and the norm error in the linear expansion is bounded by $t^2 B/2$. This follows by expanding in the two marginal eigenbases and the complementary Schmidt basis, in which the phases are $e^{itD}$. For this paragraph the powers on kernels are set to one, making them unitary. For $|t|\le1$ each of the three powers can be changed to that for $\xi'$ at cost $C\|\xi-\xi'\|^{1/2}$ in norm on $\xi$. In fact, for a marginal $P_1$ and its replacement $P_2$,
\[
 \|(P_1^{it}-P_2^{it})\sqrt{P_1}\|_2
     \le C\|\sqrt{P_1}-\sqrt{P_2}\|_2
\]
by expanding in their two eigenbases and using $|a^{it}-b^{it}|\sqrt a\le C|\sqrt a-\sqrt b|$. For comparable positive $a,b$ use the derivative in $\log a$, and elsewhere the bound two. Now use §4.2 and trace-norm contraction of partial trace. The powers are on disjoint subsystems. Comparing the two difference quotients at $|t|=\|\xi-\xi'\|^{1/4}$ proves (J3) for distance at most one, and the other case is immediate.

In particular the fourth moments are uniformly bounded under (20). If the constant there grows like $\exp((1+\log N)^C)$, with the exponent $\eta$ still fixed, they grow at most as a fixed power of $1+\log N$, by integration of (J1). We use the expression **a power of the logarithm** for bounds $C(1+\log N)^C$ with fixed finite constants, allowed to change at different occurrences.

## J.2. Power estimates for small arcs — proved

We use two consequences of §§10.7–10.8. With $P^{(N)}(r)$ from (I1), for $1\le s\le r\le N$, any contraction $A$ supported on an arc of $s$ sites satisfies
\[
 \begin{split}
 \|P^{(N)}(r)(A-\omega_N(A))P^{(N)}(r)\|&\le C(s/r)^\gamma,\\
 \|\rho_{N,B D}-\rho_{N,B}\otimes\rho_{N,D}\|_1+ I_N(B:D)
     &\le C_\delta(s/N)^{\gamma'}                                  \tag{J4}
 \end{split}
\]
with positive exponents. The second line is for $|B|,|D|\le s$ and separations $\ge\delta N$ in both directions with $\delta>0$ fixed, in the vacuum.

First, (64) holds without magnetization preservation once the full representation (61) has been proved. In the bounded case of its proof, in place of (36) on the zero sector take a weak limit on the full space of a contraction localized at a shrinking point. It commutes with the limiting algebras away from that point. The cutoff in §6.3 gives commutation with all $V(-f')$ and $T(g)$, including their constant modes as appropriate. In particular for $V(-f')$ one uses the spin smearing $k\int f-q_{\rm osc}(f')$ when there is winding, implementing it by partition of $f$ away from the point. Approximation of constants also gives the groups generated by $k$ and $j$. Thus the limit is a scalar on each $(k,j)$ oscillator space by irreducibility. A test $V$ of integral $2\pi$ and a unit-winding shift $S_h$, both supported off the point, equate those scalars across all sectors. This proves the required full version of (36). The rest of the argument of (64) is unchanged, including (65), valid for general effects.

For the first line of (J4) we give details of the change in §10.8 needed for nonstationary input vectors. It suffices to test selfadjoints and take diagonal expectations on the window. On the $N$-ring repeat the variance contraction proof there, with the same short time averages and cut dynamics, at successive geometric scales starting at $\lceil\sqrt{sr}\rceil$ and ending no later than $r^{3/4}s^{1/4}$. It applies when $s/r$ is sufficiently small, using (64) on this ring. The final contraction $A'$ has vacuum standard deviation at most $C(s/r)^\kappa$ for some $\kappa>0$ by the same iteration, since there are at least $c\log(r/s)-C$ scales. The mean in the vacuum changes by at most the sum of the exponentially small cutting errors. In a unit vector in the window the change of mean at scale $l$ costs in addition $C l/r$, since physical evolution changes that vector up to the vacuum phase by at most $v|\tau|/r$ at time $\tau$. These costs sum geometrically.

Apply (17) to transfer the final small deviation to a comparison ring of even size $m$ close to a sufficiently small fixed multiple of $r$ as follows. Direct transfer in (17) goes from a small expectation on $m$ to one on $N$. For the required direction instead use (66) on the support of $A'$, of length $\le r^{3/4}s^{1/4}$. It shows that
$\omega_m((A'-\omega_N(A'))^2/4)\le C(s/r)^{\kappa'}$
for some $\kappa'>0$. Now (65) with energy bound $v/r$ and this choice of $m$ gives a power bound on the window, and Cauchy–Schwarz gives the first assertion. Bounded $r/s$ require only an increase of the constant. This proof uses (66) only for vacuum restrictions, precisely as already established there.

For the second line use (16) with the indicated separation. The ground term is the product of the marginals. At each other energy $u_i$ in units of $K_N$, each of the two vacuum transition functionals has norm $\le C((1+u_i)s/N)^\gamma$ by the first line (and by one if this bound is large). Summation in trace norm using (11), (16) gives a power bound, also absorbing the exponentially small error of §3.2. Both states satisfy (20) uniformly. The power modulus after (66) proves the information estimate. In particular (J2) gives a power bound on the gradient norm for such a pair.

## J.3. Four separated endpoints — proved

Use four cyclically ordered boundary points on the lattice, identified with bonds. We say the quartet is at scale $s$ if three consecutive arcs have lengths between $c s$ and $C s$, and the fourth has length at least $c s$, for fixed positive $c,C$. Number the arcs $A,B,C_1,D$ in order, with $D$ the possibly long one. Define
\[
  q(\xi)=z_A+z_{C_1}-z_B-z_D=L_{A,C_1}-L_{B,D}.                   \tag{J5}
\]
The equality uses purity. Both pairs in the vacuum satisfy (20) uniformly by §4.2 and shrinking the exterior party as needed. In particular $\|q(\Omega_N)\|\le C$.

We record the bounds for perturbations of this vector. For fixed $C_1'>0$, if $s\le C_1'r$ and a unit vector $\xi$ belongs to $P^{(N)}(r)$, both pair informations satisfy (20) with uniform constants. More generally, if
\[
  \|(1-1_{[0,H]}(r(H_N-E_0(N))/v))\xi\|\le C_p(1+H)^{-p}
                   \quad(H\ge1,\ p=1,2,\dots),                    \tag{J6}
\]
then the fourth moments of (J1) are uniformly bounded for both pairs. The Hamiltonian in (J6) is in the chosen basis. We use constants uniform in the indicated families of vectors. We give the proof, so that no estimate on a smallest eigenvalue of a block density matrix is needed.

For an energy window $H$ in (J6) with $1\le H\le c_0 r$ and $c_0$ small, (7) gives $D_i\le C H/r$ on that window. Choose an even $m$ of order $s$ large enough to fit the three short arcs in half its size, with the intervals used separated by $\gtrsim m$ in the comparison, if this is possible with $m\le N$. In the other case take $m=N$, which is of order $s$. Use the thermal state $Q_m$ of Appendix C.2. For any effect $0\le A_0\le1$ on the span of the three short arcs, insertion of $U_N^{-A m}$ on the window, where $A$ here denotes the fixed integer of C.2, gives
\[
  \langle\xi,A_0\xi\rangle
   \le C e^{C H}\big(\operatorname{Tr} Q_m A_0\big)^{1/2}
                          + C_p'(1+H)^{-p}.                         \tag{J7}
\]
Indeed use (C4) with the middle operator norm of (18) retained, as in (65), and discard the part outside the window. At $m=N$ this holds even on the whole ring without the half-size condition, simply by bounding the sandwiched norm by the trace. For $\xi$ in $P^{(N)}(r)$ we can set $H=1$ and omit the error, with bounded $r$ covered by bounded sizes of the short arcs. Only the proof of C.2 using (4) is needed here.

As in (23), denoting the restrictions to the three arcs by $P',Q'$, (J7) gives
\[
 \operatorname{Tr}(P'-K Q')_+
       \le C e^{C H}K^{-1}+C_p'(1+H)^{-p}.
\]
Apply the purification construction of §4.2 with this error. For the pair $B,D$ we use (15) for the thermal purification with its purifying system on the exterior side, as proved in C.2. For $A,C_1$ one needs to handle a filter on the exterior of the three arcs. Use (15) for $A$ versus $C_1$ if the filter is absent, but with the filter present one should leave buffers at **both** ends of $A$. More precisely, when $N$ is large compared with $s$, enlarge the three-arc region on the outer sides by $c s/4$ before choosing $m$ and applying (J7). Then $C_1$ and the filtering system both belong to the exterior of $A$ with two buffers of size at least $c s/4$. When $N$ is comparable with $s$, apply (J7) directly on the whole ring with $m=N$, using the purifying system on the $C_1$ side for this pair and on the $D$ side for the other. All uses of (15) thus have fixed fractional separation. The filter has squared norm at most $K$. Formula (22) with $u=K$ gives for either pair
\[
 E_{C K^3}(P,Q)\le C e^{C H} K^{-1/2}+C_p'' (1+H)^{-p/2},            \tag{J8}
\]
where $P$ is the pair density and $Q$ the product of its marginals. For a sharp window we obtain (20) immediately. For (J6) choose $H$ proportional to $\log K$ with small constant, for $K$ sufficiently large and $\log K\le C_2 s$. One can make the proportionality constant small enough for any fixed $C_2$ since $s\lesssim r$. Beyond $C_2 s$ use the dimension bound on the smaller party, as in §4.2, which gives (21) with $M\le e^{C_3 s}$ and hence an exponential bound in $\log K$ by (22) for sufficiently large $C_2$. Thus (J1) gives the fourth moment bound in full.

When $s$ is larger than a sufficiently large multiple of $r$, we will instead use vectors
\[
             \xi=\frac{(1-iuY)\Omega_N}{\|(1-iuY)\Omega_N\|},
       \qquad |u|\le1,\quad Y=Y^*,                                 \tag{J9}
\]
where $Y$ is supported in an arc of length at most $C r$ and $\|Y\|\le C N^{C}$. For these larger $s$ the fourth moments for both pairs are bounded by a power of the logarithm. Indeed $1-iuY$ is a filter of norm at most $C' N^{C'}$, with normalization at least one. For either pair enlarge just one side to absorb the support, retaining separations $\gtrsim s$. This is possible since the filter length is much smaller than either gap. If it lies wholly inside a long gap, use instead the exterior of a short party that has no intersection with the filter and is at distance $\gtrsim s$ from it. In every case choose a short party of size $O(s)$ and the exterior with buffers $\gtrsim s$, placing the filter on one of these parties. The unfiltered vacuum on them satisfies (20) by §4.2. Thus for $L\ge1$ it is dominated by $L$ times a product density plus a positive error of trace $\le C L^{-\eta}$ by the positive-part formula. Apply the filter, discard extra sites, and get the same type of estimate with both coefficients multiplied by $C'N^{C'}$. The clipping proof of (22) works also with a positive majorant plus a positive error, because clipping cannot increase its trace. Taking $u$ in (22) equal to $L$ yields (20) with a polynomial prefactor, which suffices by (J1).

Finally, for $s\le r$,
\[
 \|(P^{(N)}(r)-|\Omega_N\rangle\langle\Omega_N|)\,q(\Omega_N)\|
                 \le C(s/r)^{\gamma_0}                             \tag{J10}
\]
for some $\gamma_0>0$. For a unit vector $\chi$ orthogonal to the vacuum in this window, take $\xi(u)=(\Omega_N+u\chi)/\sqrt{1+u^2}$. By (J4) the three-short-arc restrictions along this curve are within $C(s/r)^\gamma$ of the vacuum restriction. Hence both informations differ from their vacuum values by at most $C(s/r)^{\gamma_2}$ for some $\gamma_2>0$, using the sharp-window version of (20) just proved, the purification comparison of §4.2 and the power modulus after (66). The derivative of their difference has a uniform Hölder modulus of order $1/4$ by (J3) and the smooth curve. Its value at zero is $2\Re\langle\chi,q(\Omega_N)\rangle$. Taking a difference quotient with increment $(s/r)^{\gamma_2/2}$ proves a positive power bound. Replace $\chi$ by $i\chi$ as well and use duality. Bounded ratios $r/s$ are automatic. This proves (J10).


## J.4. A decomposition by endpoints — proved

For an interval with endpoints $a,b$ write $z_{ab}=z_{ba}$, using purity. We need the following consequences, with $I$ an interval of length $n\le N/2$:
\[
 \begin{split}
 \|z_I(\Omega_N)\|&\le C\log(2+n),\\
 \|(P^{(N)}(r)-|\Omega_N\rangle\langle\Omega_N|) z_I(\Omega_N)\|
        &\le C(1+\log_+(n/r)),\quad 1\le r\le N.                    \tag{J11}
 \end{split}
\]
For the second inequality one even has a power gain $(n/r)^{\gamma_0}$ when $n\le r$, after changing constants. We use $\log_+ x=\max(0,\log x)$.

Here is the algebraic decomposition. On five distinct cyclic points the equations
$z_{ab}+z_{cd}-z_{bc}-z_{ad}=0$ for all cyclically ordered four-subsets have precisely the solutions $z_{ab}=v_a+v_b$. Indeed number the points $1,\ldots,5$. The five equations have a nonsingular minor on the columns $12,13,14,23,24$ (absolute determinant one), and the displayed solutions have dimension five by adding and subtracting three edges. Thus on five points any linear combination of the edges vanishing on these solutions is a fixed linear combination of the five left sides of the equations. This applies with vector entries by the scalar linear identities.

Split the interval at an integer midpoint $m$. Write exactly
\[
 z_{ab}=\tfrac12(z_{am}+z_{ab}-z_{mb})
         +\tfrac12(z_{bm}+z_{ba}-z_{ma}).
\]
For the first endpoint, replace the auxiliary pair $m,b$ by the midpoint of $[a,m]$ and $m$. The change in the corresponding half-sum vanishes on all $z_{uv}=v_u+v_v$. The four points here can be augmented by the midpoint of $[m,b]$ to give five points with all consecutive spacings comparable to the working length, except for the exterior, which is at least as long. Hence the change is a linear combination of a bounded number of (J5) at this scale, with absolute coefficients bounded by a fixed constant. Do the same at $b$ and repeat separately at the two endpoints. Stop when the length is below eight and keep those bounded-length half-sums. Midpoints can be rounded in either direction, and the working lengths decrease geometrically with at most a constant number in any dyadic bin.

In the vacuum every (J5) has norm bounded by an absolute constant by J.3. For bounded-length $z$ this follows from bounded moments of $-\log p$ for a probability on a fixed number of letters. This proves the first bound in (J11). For the second apply (J10) at scales at most $r$ and use the ordinary bound above $r$. The last bounded intervals also have the power gain by (J4) and the same differentiation argument as for (J10). In fact their entropy is Hölder in trace distance by (19) against the uniform density, and their log vector is Hölder by the proof of (J3) with a single power and bounded fourth moment. This proves (J11).

We also need regularity along (J9) when $\|Y\Omega_N\|\le C$ and (J6) holds for that vector at scale $r$, with any fixed constants. Along the entire curve both $\|z_I(\xi(u))\|$ and its Hölder constant of exponent $1/4$ as a function of $u$ are bounded by a power of the logarithm, uniformly in $I$. To see this, the curve has uniformly bounded first and second norm derivatives. It satisfies (J6), since the normalization is at least one. In the decomposition just proved, use (J3) with J.3 for the appropriate scale in every term. Bounded-length final vectors are again covered by the single-power argument. Consequently
\[
 S_{\xi(u)}(I)=S_N(n)+u\,i\omega_N([Y,Z_I])+O\big((1+\log N)^C |u|^{5/4}\big).
                                                                    \tag{J12}
\]
The sign is for $-iuY\Omega_N$ in (J9), and $Z_I$ on the right is for the vacuum.

## J.5. The local response from the diamond estimate — proved

Use a cut between an interval $I$ of size $n\le N/2$ and its right exterior. Number the exterior sites $1,2,\ldots$ starting after that cut and use $h_i$ for the bond from $i$ to $i+1$. Choose $1\le r\le c n$ for sufficiently small fixed $c$. Suppose $Y$ in (J9) is supported within $C_0 r$ of the cut, has the stated polynomial operator norm, and satisfies (J6) on $Y\Omega_N$ with bounded vacuum norm. Choose $m=\lceil C_1 r\rceil$ for a fixed sufficiently large $C_1>C_0+2$, and $c$ small enough that $2m<n/2$ (we may take $n$ sufficiently large). Define
\[
 K_{\rm tent}=\sum_{i=1}^{2m-1}\min(i,2m-i)(h_i-e_\infty).
\]
Then, for some $\kappa>0$ and a fixed power of the logarithm,
\[
 \left|i\omega_N([Y,Z_I])-4i\omega_N([Y,K_{\rm tent}])\right|
             \le C(1+\log N)^C(r/n)^\kappa .                      \tag{J13}
\]
Only the linear part at the chosen cut of this weighted sum enters the commutator. Reflection gives the same result at a left cut with distances measured into the exterior.

Apply (G2) with $C=I,\ a=b=m$ to (J9), putting all terms on the left. The resulting nonnegative quantity is
\[
 2S_{\xi(u)}(I\cup[1,m])-S_{\xi(u)}(I)-S_{\xi(u)}(D)
                                  +4\langle\xi(u),K_{\rm tent}\xi(u)\rangle .
\]
At zero it is at most $C r/n$, since (24) and concavity give slopes of absolute value $O(1/n)$ on $[n,n+2m]$ also across the midpoint by purity. The energy term at zero costs $O(m^2/N^2)$ by (E1). The derivatives of the first and third entropies vanish because $Y$ is supported inside the first set and outside $D$. For a unitary acting within an interval this follows also from commutation of the interval density matrix with its logarithm.

The energy term admits an expansion through first order with bounded quadratic remainder. To check this, replace all the $h_i$ by the *centered* average $\tau^{-2}\bar h_i$. The operator norm cost is bounded since convolving the extended tent weights with a fixed symmetric probability preserves linear sequences and changes them by bounded amounts only near the three corners. By (I1) the remaining weighted observable has compressed norm at most $C(1+R)^2$ up to energy $vR/r$ for $R\ge1$. Indeed the sum of the weights is $m^2$ and for $R\ge r/2$ the trivial bound suffices. The matrix elements between $\Omega_N,Y\Omega_N$ are therefore bounded by summing unit energy bins in the variable $r(H_N-E_0(N))/v$, using (J6). This proves the assertion about the remainder, including normalization in (J9).

Use (J12) for the entropies and take $u=\pm(r/n)^{1/2}$. Dividing the two nonnegative estimates by $|u|$ gives (J13), for example with $\kappa=1/8$. This argument uses ordinary first variations at finite size and requires no modular Hamiltonian formula for an infinite half-chain.

**Numerical.** `tests/entropy_gradient.py` checks (J1), the fourth-moment expansion, purity on vectors, the rank calculation on five or more points, first variations and the perturbed diamond inequality. The output is in `output/entropy_gradient.txt`.


**Extension of (J13) — proved.** We can take the support radius to be $C_0 d$ and $m=\lceil C_1 d\rceil$ where $r\le d\le C_2(r+\log N)$, $d\le c n$, and assume (J6) still at scale $r$. The right side becomes $C(1+\log N)^C(d/n)^\kappa$. Indeed for scales $s$ above the range $s\le C'_1 r$ in J.3 but below a sufficiently large multiple of $d$, either the first argument still applies by increasing $C'_1$, or $s\le C_3\log N$. In the latter case the smaller-party dimension bound of J.3 gives fourth moments at most a power of the logarithm for every state. Above these scales the local filter argument applies unchanged. The bound on the compressed weighted energy acquires at most a factor $C(d/r)^2$, absorbed in the logarithmic power. Take $|u|=(d/n)^{1/2}$.

