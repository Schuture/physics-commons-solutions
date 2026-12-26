# XXIV. Comparison without a seed

**Proved.** We use a variational observation on boundary rotations, valid without the doubling test, including at a crossing of energy levels. Let \(K_\phi\) have \(R_y(\phi)\) on the closing bond as in XXIII, and write \(E_j(\phi)\) for the ordered levels with multiplicity, starting at zero. Define \(g(\phi)=E_1(\phi)-E_0(\phi)\). For all spins,
\[
  |g(\phi)-g(0)|\le\frac{4\pi^2 S(S+1)}{2n}.                  \tag{XXIV.1}
\]
Any proper rotation gives the same spectrum as one about \(y\) by a common change of spin basis.

Put \(U=\prod_x e^{-i x\phi S^y_x/n}\), so \(U^* K_\phi U\) has the same rotation \(R_y(\phi/n)\) on every bond. This follows by subtracting the frame angle at the first endpoint and adding the one at the second. Its second derivative in \(\phi\) has norm at most \(S(S+1)/n\). Indeed each bond gives \(1/n^2\) times the negative of the transverse part of the rotated inner product, of norm at most \(S(S+1)\) by Cauchy–Schwarz applied to the two transverse pairs acting on any unit vector. In this estimate each sum of two component squares is bounded by the full Casimir.

The mean \(M_k\) of the lowest \(k\) levels is the minimum, over orthonormal \(k\)-frames, of the mean expectation, by expanding in eigenvectors (each weight in the sum lies in \([0,1]\) and the weights total \(k\)). Choose a minimizing angle \(\phi_0\) on the \(2\pi\)-circle and a minimizing frame in the uniform description at that angle. This frame gives a smooth upper bound on \(M_k\) with the same global minimum, hence with derivative zero there. Every point has a lift at distance \(\le\pi\) from \(\phi_0\). Taylor's inequality shows that the oscillation of \(M_k\) is at most \(\pi^2 S(S+1)/(2n)\). Take \(2M_2-2M_1\) to obtain (XXIV.1).

**Proved.** At integer spin, \(p=S\bmod 2\), the signed splitting of XXIII satisfies the sharper comparison
\[
 \gamma_n-\tfrac53 B_n\le e_{1-p}-e_p\le\gamma_n+B_n,
 \qquad B_n=n S(S+1)(1-\cos(\pi/n)).                         \tag{XXIV.2}
\]
In particular a lower bound on \(e_{1-p}-e_p\) uniform at all sufficiently large \(n\) is an equivalent target for each integer spin.

At \(\phi=\pi\), \(U^*T'U=e^{i\pi Y/n}T\) in the integer representation since the two signs of the local half-turn agree. Thus \(U^* f_p,\ U^* f_{1-p}\) have translation signs \(+1,-1\) respectively. The untwisted singlet \(\Omega\) has translation sign \(+1\) by the Marshall sign. In the twisted state \(f_{1-p}\), all terms with one \(S^x\) and one \(S^z\) have zero expectation by parity. When using \(U^* f_{1-p}\) as an untwisted trial, the expectation therefore changes from \(e_{1-p}\) by at most \(B_n\). Indeed this changes the angle by \(-\pi/n\) on every bond relative to its original twist, and only the change of the cosine contributes because the original bond rotations are \(0,\pi\). By translation orthogonality this gives \(e_{1-p}\ge E_1(0)-B_n\).

Conversely \(\Omega\) is orthogonal to \(U^* f_{1-p}\). Its trial energy in the uniform twist is \(E_0(0)-\frac23 E_0(0)(1-\cos(\pi/n))\) by isotropy. Since \(e_p\) is the lowest energy after removing \(U^* f_{1-p}\) by XXIII, we have \(e_p\le E_0(0)+2B_n/3\). Also \(e_p\ge E_0(0)\). In fact put the rotation axis along \(z\), and apply the Marshall sign. The diagonal terms are unchanged by the twist, and each transfer has the original absolute value. Taking absolute values of trial amplitudes and dropping the twist can only reduce the expectation. These prove the lower bound on the signed splitting.

Finally take a unit member of the lowest triplet of XIII.1 at \(Y=0\). Its translation sign is \(-1\), first by the Marshall sign on the positive eigenvector of one extra down spin, then by commutation with the ladder and rotation operators. Its expectation of the sum of transverse antisymmetric terms \(S^x_i S^z_{i+1}-S^z_i S^x_{i+1}\) vanishes since it is an eigenvector of the common half-turn about \(z\). The trial energy in the uniform twist is at most \(E_1(0)+B_n\). By orthogonality to \(U^* f_p\) and the same ordering, this bounds \(e_{1-p}\) from above, finishing (XXIV.2). The small tests are in `diagnostics/rotation_checks.py`.
