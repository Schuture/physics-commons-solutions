# Bounds in a prescribed region and without periodicity

**Proved.** The main exponents hold even if periodicity is dropped. More precisely, a cube in an arbitrary measurable medium supports many independent vectors whose spectral mass lies mostly in the prescribed window, once its side is a sufficiently large constant times the reciprocal of the window width in normalized units. The magnetic vectors are divergence-free. The proof uses the exact local density of the first-order model even for a cutoff in physical space. This makes it possible to periodize a finite sample while controlling the contribution from its boundary.

All statements in §§1–5 are **proved**. They use [NOTES.md](NOTES.md) §§1–3 and [uniform.md](uniform.md) through the estimates of §11.

## 1. Statement

Choose **any** center \(\lambda_c>0\) and use exactly the normalization in (1), with \(e=\delta\) in the scalar problem and \(e=\delta/(2+\delta)\) in Maxwell. Thus \(M=1+eV\), \(|V|\le1\), and \(\lambda/\lambda_c\) is the normalized spectral parameter. There need be no gap. Set
\[
      \nu=5/3\ (d=3),\qquad \nu=4/3\ (d=2),\qquad
                   t=2^{400}e^\nu,\quad b=2^{33}t .
\]
For the local assertion suppose \(t<e\), so \(e<2^{-600}\) and \(b<1/2\). In any cube \(Y\) of normalized side \(L\ge 2^{32}/t\) there is a subspace of dimension at least
\[
                          t\,(L/(2\pi))^d                      \tag{Lc1}
\]
supported in the cube and satisfying, for every vector \(f_*\) in the subspace,
\[
 \|{\bf1}_{[1-b,1+b]}(\mathcal A) f_*\|^2
                        \ge \tfrac34\|f_*\|^2 .                 \tag{Lc2}
\]
Here \(\mathcal A=M^{-1/2}(-\Delta)M^{-1/2}\) for the scalar problem, using the unitary mass normalization of (1), and \(\mathcal A=\operatorname{curl} M^{-1}\operatorname{curl}\) on divergence-free fields for Maxwell. The side \(L\) corresponds to \(L/(2\pi\sqrt a)\) wavelengths at \(\lambda_c\) with \(a\) as in (1). The vectors may be chosen using just the restriction of the medium to \(Y\), with (Lc2) true for **every** admissible extension.

Consequently, in either dimension and for all \(0<\delta\le1/2\), any individual gap of any such medium, even nonperiodic, satisfies
\[
                        w\le2^{434}\delta^\nu .                \tag{Lc3}
\]
For \(t<e\) apply (Lc2) with the gap center, and otherwise use (1). This result does not require any notion of an integrated density of states for a nonperiodic operator. For the original periodic problem use the better constants of the main results.

## 2. An approximation estimate with a rank cost

Use the setting of (P17), writing \(L_0\) instead of \(L\) to avoid the cube side, \(\widetilde L=L_0+W,\ D=|L_0|+a_0\), \(K=D^{-1/2} W D^{-1/2}\). Suppose \(\|x\|\le1,\ \|L_0 x\|\le a_0\), and \(m\ge 4\). Write \(Q={\bf1}_{|\widetilde L|\ge m a_0}\) and \(y=\widetilde L^{-1}Q x\) using the inverse on that range. Impose the linear constraints that \(D^{1/2}y\) avoid the right singular space of \(K\) above \(\eta\le1/8\), paying at most its dimension. Then
\[
                   \|Qx\|^2\le m^{-1}+2\sqrt2\,\eta .           \tag{Lc4}
\]
Indeed \(\|y\|\le1/(m a_0)\) and the estimate of (P17) gives \(\|D^{1/2}y\|\le2/\sqrt{a_0}\) since \(\widetilde L y=Qx\) has norm at most one. By Cauchy–Schwarz, \(\|D^{1/2}x\|\le\sqrt{2a_0}\). Estimate \(\|Qx\|^2=\langle x,\widetilde L y\rangle\) by expanding into the free and perturbation parts. This proves (Lc4). The estimate scales linearly in norm when the input is itself the image of another vector under a contraction satisfying the given graph bound on unit vectors.

## 3. Spatial concentration of the cylindrical trial space

Repeat the restriction of \(V\) to \(Y\) periodically on this cube. Use the periodic Fourier decomposition and the individual-sector charts of the main proof. On a fibre at \(k_0\) we use the orthonormal basis on \(Y\) of plane waves of momenta \(k_0+n\) with \(n\) reciprocal, normalized to have unit \(L^2(Y)\) norm. Multipliers which are periodic in physical space act on these functions by the convolution matrices of NOTES.md §2. This also holds for a periodically repeated indicator of a subset of \(Y\). Use \(\mathcal T\) as there, with reciprocal cell volume \((2\pi/L)^d\).

The trial space \(\mathcal X\) on a fibre is the direct sum over \(i\) of the windows \(|L_i|<t\) on \(I_i\), in the notation of uniform.md. Let \(\mathcal G x=\sum_i M_i x_i\) be their synthesis into physical scalar or vector fields, before any annular projection. The integrated trial dimension \(N\) satisfies
\[
             8t\le N=2tk\sum_i |I_i|\le64t,                    \tag{Lc5}
\]
by (P5) and the area bounds of (S21), with \(k\) the number of polarizations. Take the boundary collar \(\Omega=\{x\in Y:\operatorname{dist}(x,\partial Y)\le 2^{-20}L\}\), of fractional volume at most \(6\cdot2^{-20}\). Then
\[
       \|{\bf1}_\Omega\mathcal G|_{\mathcal X}\|_{\mathcal T,2}^2
                          \le \frac{|\Omega|}{|Y|}\, N .         \tag{Lc6}
\]
Indeed the squared norm is the sum of those for the separate input spaces, even if their images overlap. On each, \(Z=M_i^*{\bf1}_\Omega M_i\) is independent of the common axial momentum in that chart, because the indicator is a periodic multiplication in space. Its zero-label diagonal is \((|\Omega|/|Y|)M_i^*M_i\) in multiplier notation. Thus (P5) gives (Lc6). This step uses the full cylindrical window.

Remove the right singular spaces above \(1/16\) for this restriction, costing integrated dimension at most \(256\cdot6\cdot 2^{-20}\cdot64t<t/8\). This leaves
\[
                  \|{\bf1}_\Omega\mathcal G x\|\le\|x\|/16 .      \tag{Lc7}
\]

## 4. Retaining the spatial estimate through the two projections

Apply (Lc4) first from \(L_i\) to \(C_i^\sharp\) in the individual charts with \(a_0=t,\ m=2^{14},\ \eta=\eta_1\) of (R25). On the remaining subspace of each trial summand the norm lost to the high projection is at most \(1/64\) times the input norm. Also remove the components of \(x_i\) lying on the free complement of \(J_i\) with \(|A_i|<2^{14}t\). Only \(p\in I_i\) matter there. As in the mismatch estimate at (S21), their integrated dimension per sector is at most \(2^{16}(2^{14}t)^2\), using transverse measure \(2^{14}(2^{14}t)\), axial length \(2\cdot2^{14}t\) and at most two polarizations. The total rank cost for these constraints and (R25) is at most
\[
       2^{27}\big(2^{16}(2^{14}t)^2+2^{150}\zeta/\ell\big)<t/8
\]
with \(\zeta=2^{-400}t\). Intersect these subspaces with the one in (Lc7).

Let \(y_i\) be the low projection \(|C_i^\sharp|<2^{14}t\) of \(x_i\), now supported on \(J_i\), and put \(Tx=\sum_i W_i y_i\). Its summands are orthogonal by the disjoint physical sectors. The following estimates hold:
\[
 \|T x\|\le\|x\|,\qquad \|C_{\rm diag}Tx\|\le 2^{15}t\|x\|,
       \qquad \|T x\|\ge (1/\sqrt2-1/32)\|x\|.                  \tag{Lc8}
\]
In fact \(\|W_i\|\le1\), and the middle estimate uses (S17) and \(\|Z_i\|\le2\). To see the last estimate, on \(I_i\cap J_i\) the multiplier difference is bounded by \(2^{12}|A_i|\) by §10 there. Since \(\|A_i x_i\|\le(e+t)\|x_i\|\) and \(y_i\) vanishes off \(J_i\), this gives
\[
              \|W_i y_i-M_i x_i\|\le
                    (1/64+2^{12}(e+t))\|x_i\|\le\|x_i\|/32 .
\]
Here on \(J_i\) we use \(W_i(y_i-x_i)+(W_i-M_i)x_i\), and off it the cost of \(M_i x_i\) is bounded by that of \(y_i-x_i\). Since \(M_i^*M_i\ge I/2\) on \(I_i\), the lower bound in (Lc8) follows.

There is a detail in passing from estimates on the separate summands to (Lc7). The unrestricted images \(M_i x_i\) need not be orthogonal. For the **difference** use another singular truncation on \(\mathcal X\). Here is a version with smaller cost than summing the individual norm errors. Write
\[
 U_i^0 x_i={\bf1}_{J_i}M_i x_i .
\]
On \(J_i\), \(\|W_i y_i-U_i^0 x_i\|\le\|x_i\|/32\), so these differences sum in squares. Off \(J_i\), for \(x_i\) in the original trial window we can impose
\[
                 \Big\|\sum_i{\bf1}_{J_i^c}M_i x_i\Big\|
                                      \le\|x\|/32               \tag{Lc9}
\]
at integrated cost below \(t/8\). To verify this, on \(|A_i|>\sqrt e\) the operator on the trial window has norm at most \(2\sqrt e\) since \(\|A_i x_i\|\le(e+t)\|x_i\|\). Summing these norms over at most \(2^{27}\) sectors costs less than \(1/64\). On \(|A_i|\le\sqrt e\), the mismatch requires membership in the transverse edge set of measure at most \(2^{14}\sqrt e\), as in §10 of uniform.md. By (P5) the integrated squared norm costs at most \(2tk\cdot2^{14}\sqrt e\) per sector, using the whole transverse edge projection and dropping the axial restriction. The rank cost for a singular truncation of the sum from the direct sum of the input spaces at \(1/64\) is at most \(2^{12}2^{27}2tk\cdot2^{14}\sqrt e<t/8\). This proves (Lc9). Consequently
\[
                    \|T x-\mathcal Gx\|\le\|x\|/16 .           \tag{Lc10}
\]

Next apply (Lc4) to the passage \(C_{\rm diag}\to C\) on input \(Tx\), with \(a_0=2^{15}t,\ m=2^8,\ \eta=2^{-8}\). The expected integrated cost of the right singular constraints is at most \(t/8\) by the last block estimate in §11 of uniform.md, since increasing the weight scale from \(t\) to \(a_0\) only multiplies by contractions. Thus for \(F={\bf1}_{|C|<2^{23}t}Tx\) we have
\[
                  \|F-Tx\|\le\|x\|/8,\qquad
                  \|CF\|\le2^{23}t\|x\|.                      \tag{Lc11}
\]
All constraints used above are linear on each fibre. The fields can be taken measurable by forming projections or null spaces by spectral calculus as in NOTES.md. The expected integrated dimension remaining exceeds \(t\), by (Lc5) and the four costs of at most \(t/8\) each. Thus we can choose the grids and a single quasi-momentum for which the fibre dimension is at least (Lc1).

## 5. Cutting off, including the longitudinal correction

Work on the chosen fibre. For unit \(x\) in the remaining space correct \(F\) by the complementary inverse as in (S3), writing \(v\) for the result. This is linear and gives
\[
     \|v-F\|\le512 e,\qquad
     \|(A-M)v\|\le 2^{23}t+512 e^2\le2^{24}t .
\]
Write \(\mathcal D=\nabla\) or \(\operatorname{curl}\), so \(A=\mathcal D^*\mathcal D\) with the quasi-periodic condition on this cell. By pairing the equation with \(v\), \(\|\mathcal D v\|\le4\) since \(\|v\|\le 2\). Let \(\chi\) be zero within \(2^{-21}L\) of the boundary, one off the collar, and linearly interpolated in the boundary distance. Then \(\|\nabla\chi\|_\infty\le2^{21}/L\le t\). By (Lc7), (Lc8), (Lc10) and (Lc11) the norm of \(u=\chi v\), extended by zero, is bounded below by
\[
      \|Tx\|-\|{\bf1}_\Omega Tx\|-\|v-Tx\|
             \ge 1/\sqrt2-1/32-1/8-1/8-512e\ge 1/4 .           \tag{Lc12}
\]

Use the given medium on the whole space from now on. The electric or scalar vector \(f=M^{1/2}u\) has norm at least \(1/8\). For \(z\) in the domain of the whole-space operator \(\mathcal B=M^{-1/2} A M^{-1/2}\), put \(w_0=M^{-1/2}z\). Then
\[
 \begin{split}
 |\langle f,(\mathcal B-1)z\rangle|
   &=|\langle\mathcal D u,\mathcal D w_0\rangle-\langle M u,w_0\rangle|\\
   &\le (2^{24}t+4t)\|w_0\|+2t\|\mathcal D w_0\|\\
   &\le 2^{29}t\|f\|\,\langle z,(\mathcal B+1)z\rangle^{1/2}.   \tag{Lc13}
 \end{split}
\]
Indeed test the fibre equation by \(\chi w_0\) on the cell. The two product rule errors are bounded by the gradient of \(\chi\) times \(\|\mathcal D v\|\|w_0\|\) and \(\|v\|\|\mathcal D w_0\|\). The cutoff is away from the boundary. The product rule holds for the weak derivatives here, including curl, by smooth approximation on the interior, or distributional testing with a smooth approximation of the Lipschitz cutoff. The test belongs to the quasi-periodic form domain by zero extension near the boundary and the Fourier characterization of that domain. In particular the longitudinal correction need not be in \(H^1\), and this argument differentiates no mass coefficient.

Let \(\mu_f\) be the spectral measure of \(f\) for \(\mathcal B\). In (Lc13) test with the bounded spectral cutoff of \((\mathcal B-1)(\mathcal B+1)^{-1} f\) to \([0,N']\), then let \(N'\to\infty\). It follows that
\[
           \int \frac{(\lambda-1)^2}{\lambda+1}\,d\mu_f
                           \le (2^{29}t)^2\|f\|^2 .             \tag{Lc14}
\]
On \(\lambda\ge0,\ |\lambda-1|\ge b\), one has \(b^2(1+\lambda)\le 3(\lambda-1)^2\) and \(b^2\lambda(1+\lambda)\le 6(\lambda-1)^2\), by evaluating at the nearer endpoints on each side or differentiating the ratios. Thus in the scalar case use \(f_*=f\), with discarded mass at most \(3\|f\|^2/256\).

In Maxwell's problem put \(T_0=M^{-1/2}\operatorname{curl}\) on the full space and \(f_*=T_0^* f=\operatorname{curl} u\). This vector is supported inside the cube and divergence-free. The spectral measure of \(f_*\) for the magnetic operator is \(\lambda\,d\mu_f\). Indeed apply spectral calculus to the self-adjoint off-diagonal block operator of NOTES.md §1. Acting on \((0,f)\) gives \((f_*,0)\), and applying any spectral projection of the square commutes with this action, giving the asserted factor by the squared norm. The divergence-free restriction leaves this measure unchanged. The mass in the window is at least \((1-b)(1-3/256)\|f\|^2\), and that outside is at most \(6\|f\|^2/256\). In both cases the map to \(f_*\) is linear and injective and satisfies (Lc2), completing the local proof.

## 6. Checks and scope

**Numerical.** The tests in check_local.py cover the local trace under scalar shifts, mismatched supports in synthesis, rank losses and graph estimates, projection errors, product rule, dual residual and the weighted spectral measures. The weak residual is tested on finite difference analogues using the exact difference commutator. The spatial proof uses the differential product rule.

**Limitation.** Bounds on a global spectral count alone do not control how many vectors of an auxiliary periodic sample are near its faces. The proof used (Lc6) and (Lc9) for the needed control. The local statement is about concentration in a spectral interval. It makes no assertion about individual localized eigenfunctions.
