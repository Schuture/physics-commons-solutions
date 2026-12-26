# XXX. A sign obstruction for an expansion by individual bonds

**Heuristic under test.** In XXIII, rotate the axis of the half-turn to \(z\), and then use the uniform twist angle \(\pi/n\) per bond of XXIV. On total magnetization zero the symmetry distinguishing the two displayed sector minima becomes the ordinary translation \(T\). A possible route to ordering these minima at all integer spins would be to prove
\[
             \operatorname{Tr}_{M=0} T e^{-tH_{\rm unif}}\ge0
\]
for arbitrarily large \(t\) at each fixed \(n\). Indeed if the minimum with translation \(-1\) were strictly lower, the trace divided by its largest heat weight would tend to \(-1\). Even ordering the minima would leave a separate quantitative question on their separation. For the use of twisted gaps in numerical extrapolation see Nakano, Todoroki and Sakai [NTS, Tables I–II and (7)–(9)].

**Refuted.** The sign assertion **term by term** in the expansion of the exponential into ordered shifted bond interactions is false even at \(S=1,n=4\). In the Marshall basis on total magnetization zero, translation has no extra sign in this example. Put \(P_i=1-h_i\), where \(h_i\) is the rotated interaction on sites \(i,i+1\) modulo four. Use down occupations \(r_i=0,1,2\). The matrix \(P_i\) has diagonal \(1-(1-r_i)(1-r_{i+1})\). A transfer of one occupation from \(i\) to \(i+1\) has coefficient \(e^{i\pi/4}\), its reverse the conjugate, up to reversing both conventions. This follows from the two ladder matrix elements \(\sqrt 2\). The time expansion, apart from the factor \(e^{-4t}\), uses ordered products of these \(P_i\)'s with positive coefficients. We claim
\[
              \operatorname{Tr}_{M=0} T P_2^5 P_0^4=-27.     \tag{XXX.1}
\]

For powers \(a,c\ge1\) on bonds 0 and 2, take the trace by summing matrix elements from \((u,v,w,z)\) to \((v,w,z,u)\). The opposite convention gives the conjugate trace since the two factors commute. Conservation gives \(u=w\) and \(2u+v+z=4\). In the two-site sum-two subspace in order \(02,11,20\), after removing the phases, the matrix is
\[
            \begin{pmatrix}2&1&0\\1&1&1\\0&1&2\end{pmatrix}
\]
with eigenvectors \((1,1,1),(1,0,-1),(1,-2,1)\) and eigenvalues \(3,2,0\). The middle diagonal in a power \(a\) is \(3^{a-1}\), and the reversed extreme entry is \(3^{a-1}-2^{a-1}\). In the sum-one and sum-three subspaces it is the two-by-two all-ones matrix before powering. The removed phases restore a total of \(e^{i\pi(2u-v-z)/4}\), negative for \(u=0,2\) and positive for \(u=1\). Therefore the trace is
\[
 3^{a+c-2}+2\cdot 2^{a+c-2}
                    -2(3^{a-1}-2^{a-1})(3^{c-1}-2^{c-1}),
\]
giving (XXX.1) at \(a=4,c=5\).

**Computer-assisted (certified) check of (XXX.1).** The independent integer enumeration in `diagnostics/helix_exact.py` groups paths by the net number of forward transfers divided by four. For the word in (XXX.1) the three totals at \(-1,0,1\) are \(1235,2443,1235\), confirming the result by subtraction. This check is redundant to the proof. **Numerical.** `diagnostics/helix_checks.py`, `diagnostics/flux_checks.py` and `diagnostics/fluxroot_checks.py` explore single words, the full exponential and truncated Fourier expansions. No conclusion about the sign of the full trace or the roots of the untruncated sums is drawn.


## XXX.2 The entire functions obtained by varying the spatial twist

**Refuted, computer-assisted (certified).** Another possible sufficient ingredient for controlling a half-turn would be a location theorem for the zeros of the heat trace with variable spatial twist, or for related matrix elements. In particular, one might try to use stability as in XIX to obtain negative real zeros in the variable \(z=e^{i\phi}\) of the total twist. For the functions below even the weaker requirement of *real* zeros in \(x=(z+z^{-1})/2\) fails. This is about **spatial flux**. It is compatible with the stability properties in the other variables used in XIX and XXV.

Set \(S=1,\ n=4\) and use twist \(\phi/4\) per bond. Write \(V=2\sum_i(1-h_i)\), in the Marshall basis, \(A=0202,\ B=2020\), with sites numbered from zero. In the neutral subspace the ordinary translation still has the same matrix after the Marshall change. Let \(E=\exp(t V/2)\), the twisted heat times \(e^{4t}\). We exhibit a zero in each of the following open disks in the \(x\)-plane. The table also gives rational bounds used below.

| function | \(t\) | center | radius | \(\rho\) | \(D\) | \(1000\) times bound on other terms |
|---|---:|---|---:|---:|---:|---:|
| \(E_{AA}\) | 1 | \(-34+14i\) | 1 | 3 | 1 | 421 |
| \(E_{BA}\) | 3 | \(-10+3.5i\) | 1 | 3 | 1 | 477 |
| \(\operatorname{Tr}_{M=0} E\) | 3 | \(-2.9+1.1i\) | 0.3 | 2 | 19 | 394 |
| \(\operatorname{Tr}_{M=0} T E\) | 4 | \(-4.8+1.3i\) | 0.3 | 2 | 19 | 348 |
| \(\operatorname{Tr} E\) | 3 | \(-2.9+0.9i\) | 0.3 | 2 | 81 | 378 |

Here are the full certificate rules. The same rules for a single power give nonreal zeros of \((V^{17})_{AA}\) and \((V^{32})_{BA}\).

1. Work in the basis scaled by the inverse square root of \(\prod_j\binom{2}{r_j}\), \(r_j\) the down occupations. This diagonal similarity leaves our quantities unchanged. For general \(b=2S\), the matrix \(2\sum_i(S^2-h_i)\) has diagonal contributions \(b(r_i+r_j)-2r_i r_j\) at bonds \(i,j\). A one-unit transfer \(u\to v\) on a bond contributes \(r_u(b-r_v)\) times \(z^{\pm1/n}\), by the ladder matrix elements and the basis scaling. The sign is positive in the exponent in the forward direction including the wrap. Thus powers can be summed with integer coefficients by adding each such weight times the current coefficient to its new destination. Keep a separate counter \(w\) for the net forward transfers from the last site to site zero. The total exponent at the end is \(w+\sum_j j(r'_j-r_j)/n\), hence \(w\) for diagonal entries and \(w+r_0-1\) at translated output \(r'_j=r_{j+1}\) for \(M=0\). This includes \(A\to B\). Symmetry of the positive and negative Laurent coefficients is checked explicitly at every order up to the truncation. It holds in general by reflection for the two Néel matrix elements and the two unshifted traces. For the shifted trace one can complement all occupations. The diagonal similarity cancels for translated outputs.
2. In `diagnostics/helix_powers.py`, `generate` does the path recurrence. In `helix_trace.py`, `traces` sums over starting states once per cyclic orbit with its size as multiplier, since the operators are translation invariant. There are \(19=1+12+6\) neutral states and \(81\) unrestricted states. With \(c_j\) the coefficient at positive exponent \(j\) and \(c_0\) at zero, convert to a polynomial \(c_0+\sum_{j>0}c_j P_j(x)\), where \(P_0=2,P_1=2x,P_{j+1}=2xP_j-P_{j-1}\). The subroutine `polynomial` in `helix_certificate.py` implements this. In that script the degree-four and degree-eight examples have **negative** discriminant. This is checked by the determinant of the Sylvester matrix of the degree-\(m\) polynomial and its derivative, multiplied by \((-1)^{m(m-1)/2}\) divided by the leading coefficient, using rational Gaussian elimination. Here \(m=4,8\). Equivalently the determinant before scaling is the leading coefficient to power \(m-1\) times the product of the derivative values at the roots, counted with multiplicity. This identity follows for a monic polynomial by eliminating the top degrees by division by it, leaving the multiplication by the derivative modulo the polynomial, diagonal in evaluation at distinct roots, then by continuity and scaling the first \(m-1\) rows. Thus negative sign excludes all roots being real.
3. For the heat computations `heat` in `helix_heat.py` sums the series to order \(k=336\) multiplied throughout by \(h=2^k k!\) for the integer times used. The multiplier of order \(j\) starts with \(t^k\) and updates by \(2j/t\) when going from \(j\) to \(j-1\). To bound the remaining series, either solution \(z\) of \(z+1/z=2x\) has both \(|z|\) and \(|1/z|\) at most \(2|x|+1\). Therefore on the disks \(|z^{\pm1/4}|\le\rho\), checked by squaring. For the matrix above at spin one, in each column the diagonal is at most 16 and the sum of the off-diagonal weights before inserting \(z\) equals the diagonal. Use \(M_*=8t(1+\rho)\) as a maximum absolute column-sum bound on \(t V/2\). The entire remainder before the multiplier is at most
\[
                   2D M_*^{k+1}/(k+1)! ,
\]
since successive terms have ratio at most \(1/2\) in this bound. The series converges locally uniformly by the same norm bound using any compact disk and increasing \(\rho\) as needed. Hence the functions are entire in \(x\).
4. `helix_exponential.py` uses the centers \((a+ib)/v\) and radii \(d/v\) with integer parameters. Substitute \(x=(a+ib+u)/v\) in the truncated polynomial of degree \(m\), multiplying by \(v^m\) as well. This gives integer complex coefficients \(L_j\) via Horner's rule. On \(|u|=d\) the linear term has magnitude at least \(J=d\max(|\Re L_1|,|\Im L_1|)>0\). The final column bounds \(1000\sum_{j\ne1}d^j(|\Re L_j|+|\Im L_j|)/J\) from above. Also \(1000\cdot 2D M_*^{k+1}hv^m/((k+1)!J)\le1\) in each case. In particular the straight-line homotopy on this circle from the linear term to the full scaled function avoids zero. Its winding about zero stays one, forcing a zero inside, since a zero-free extension over the disk would contract this loop. For example winding here can be defined by integrating the logarithmic derivative divided by \(2\pi i\), an integer by continuation of a local argument around the circle, continuous through either homotopy.

The two certificate scripts together use only integer and rational arithmetic in these checks. All bounds in the table are upper roundings by integer ceiling division. **Numerical** root probes in the supporting scripts use floating point separately and are unreliable for distant roots. The disk certificates avoid this problem. These counterexamples do not assert a failure of positivity on the physical interval \(-1\le x\le1\).

