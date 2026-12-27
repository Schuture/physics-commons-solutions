# 7G. Making both channels transmit coherently

**Proved.** We finish the transmission assertion of 7F. At every row use the two small variations $B_j=(s_{j,1}-s_1,s_{j,2}-s_2)$ as controls, with $A_j=s_{j,3}-s_3$ the free input. The two transfer families will have separate frequency variables in the analytic construction. The common output of the construction is just **two real numbers per row**, determining the same geometry at all frequencies for both systems.

## G1. A simultaneous version of Section 4G

Here is the exact finite-vector extension we need. For $r$ transfer families use $r$ real control components. Each may have its own common factor $\rho_\alpha(t)$, and $t$ parametrizes its own frequency band. Use the real symmetry for each family. In (4G.1) require the $r$ by $r$ matrix $b_*(t)$ of row symbols to be invertible, each row using its own transfer and the same $t$. Then (4G.2) holds simultaneously, with separate gauges for each family. On short arcs about zero it suffices that the matrix at zero be invertible: extend the symbol outside by interpolating to its real value at zero within a sufficiently small neighborhood of that matrix. In (4G.3) replace $b_{\rm e}(t) B_j$ by row times column for each transfer.

To verify the extension, use the direct sum of the scalar equations $\mathcal D_\alpha x_\alpha=f_\alpha-H_\alpha c$ with the direct sum of their obstruction maps in G2. At the unperturbed system the projected operator on $c$ has multiplier the indicated matrix, so its smooth pointwise matrix inverse gives a bounded convolution inverse, exactly as in G3. The perturbed projected operator remains invertible by the identical norm estimate, summing norms over the finite list. Thus a **single** $c$ removes all obstructions, then the $x_\alpha$ solve the separate scalar equations. The estimates and smoothing iteration in G3–G4 use only bounded products and the uniform inverse in this step and so hold with constants depending on the finite number of families. Section M1 works with precisely this same change: apply the secant identity in each family, then (4M.2) with the full matrix kernel on controls. Its inverse has rapid decay by the modulation argument there. Hence the resulting phase lifts obey (4N.1) and have the required uniform derivatives.

## G2. Computing the two rows at zero

In either system put the **base** transfer (5.6), at the same triple of radii $s$ in every row of (7F.2), into rotation form by a constant in space basis change depending smoothly on $k$. In real coordinates this basis is
$$
      S_\alpha(k)=\operatorname{diag}(m_\alpha^{-1/2},m_\alpha^{1/2})
                            (1+O(k)),\qquad
      m_{\rm e}^2=1+C(s),\quad m_{\rm s}^2=1+\lambda f_0 ,
$$
for electric vector and scalar respectively. Both squared indices are positive by (6.4) and positivity of the materials. Indeed the order-$k$ generators before this change are as in Sections 6.2 and 6.3 with bottom left entry $-m_\alpha^2$. After the fixed scaling the same column construction as in H2 gives the smooth rotation angle $\vartheta_\alpha=m_\alpha k+O(k^2)$ and conjugacy, extending to signed $k$ with the same reflection symmetry. In family $\alpha$ set $t=2\vartheta_\alpha(k)$, invertible near zero. Take the traveling basis in the new coordinates.

For the electric family the first variable term in the transfer is the order-$k$ contribution from $C_j$ as in 6.2. After conjugation, differentiation at base in any variation of the controls has upper entry
$$
          \frac{i k}{2m_{\rm e}}\dot C_j+O(k^2).
$$
This follows from the bottom left variation $-k\dot C_j$, traceless and unaffected by (5.6). For the scalar family with the same positions, the entire height profile of the occupied area is independent of both controls and input. Consequently, just as in the derivation of (6.6), only the $K_k$ term varies, and its first contribution at order $k^3$ gives
$$
          \frac{i\lambda^2 k^3}{2m_{\rm s}}\dot U_j+O(k^4)
$$
in the upper entry. Explicitly the coefficient of the unscaled real transfer at this variable order is $-\lambda^2 U_j$ times the matrix with only entry $21$ equal to one. It is traceless, again unaffected at this order by determinant normalization. Both formulas have summable derivative bounds by F1. Use the common factors $\rho_{\rm e}=i k_{\rm e}(t)$ and $\rho_{\rm s}=i k_{\rm s}(t)^3$ near zero, where $k_\alpha(t)$ inverts the respective frequency parametrization. The off-diagonal at base vanishes identically, so division in G1 extends smoothly even for nonconstant configurations by the same Taylor expansion.

At $t=0$ the sums of the derivatives over control sites are the derivatives for a **constant** displacement of the corresponding orbit at every row. Hence the matrix in the simultaneous (4G.1) is
$$
       \begin{pmatrix}
          (2m_{\rm e})^{-1}&0\\
          0&\lambda^2/(2m_{\rm s})
       \end{pmatrix}
               \frac{\partial(C,U)}{\partial(s_1,s_2)} .
$$
It is invertible by (7F.3). This verifies the hypotheses and gives exact bounded products of the normalized transfers for all sufficiently small positive $k$ in both systems. The zero at $t=0$ of the unnormalized response is not a degeneracy of the control equation.

## G3. Choosing the disorder and returning to a physical sample

Let $\theta_{\alpha,j}(k)$ be the lifted **rotation angles**, i.e. half of the arguments of the coefficients $a_j$ for the final diagonal gauges in M1, with real part of the gauge diagonal positive and its imaginary part zero. Include $k=0$ by smooth extension. Apply N1 of Section 4N simultaneously to these two functions on a common closed interval of sufficiently small frequencies. This gives a two-symbol input of positive entropy, ergodic under shift, with the discrepancy (4N.2) as small as desired. Translate the resulting stack by an independent uniform origin modulo the unit cube. The stationarity and ergodicity argument is as in Section 1. The binary input is visible in the third orbit, and no period can cross the rows almost surely. Indeed such a period must shift the equal-height planes by a nonzero integer. It must also send their clusters to translates of the same shape. For sufficiently small $\sigma$ with correspondingly small perturbations, the group of points near the transverse integer in each cell is identifiable by the short distances among its first two orbits, and its centroid is the transverse integer. The third orbit is separated from these groups by a fixed distance. Thus the transverse component of the proposed period is an integer vector, and the binary sequence would repeat. Positive entropy and ergodicity exclude this. Since there is no frequency re-selection of the law, this is a single disordered medium on the entire asserted band.

Consider now the infinite occupied transfers between cuts separated by $N$ rows, normalized as in (5.6). In the real coordinates of Section 5, for each channel their product satisfies
$$
     P_N=S_\alpha(0)
                 R\!\left(\sum_{j=0}^{N-1}\theta_{\alpha,j}\right)
                      S_\alpha(0)^{-1}+O(k),                  \tag{7G.1}
$$
uniformly. Here $R$ in a matrix expression means the rotation of Section 2. Indeed the normalized gauges of M1 have upper entry $O(k)$ or $O(k^3)$, positive diagonal and determinant one, so they are $1+O(k)$ in either family. All other endpoint changes are $S_\alpha(k)$. The same bound holds for all subproducts and inverses.

We need a small **difference** for vacuum leads in (7G.1). If $A_j$ now denotes an actual normalized step with vacuum tails and $A_j^\infty$ the occupied one, then
$$
               \|A_j-A_j^\infty\|
                 \le C k e^{-c\min(j,N-1-j)} .
$$
This follows from Section 5.3 because the zero-frequency steps agree with identity for arbitrary tails, and analyticity gives the additional factor $k$. Expand the product using at least one such difference and the uniform bound on every occupied subproduct. Its total norm cost is $O(k)$ by the bound $C(\exp(C\sum\|A_j-A_j^\infty\|)-1)$. The normalized product is exactly the physical lead transfer by Section 5.4.

By (4N.2) all samples in (7G.1) are within $C(k+\varepsilon)$ of the **same** bounded real matrix $S_\alpha(0)R(N\bar\theta_\alpha(k))S_\alpha(0)^{-1}$. Choose $\varepsilon$ and then $k_*$ small. The equal-lead transmission of this matrix has modulus bounded below by (3.2), and the argument of N2 using the reciprocal traveling entry proves (7F.1). Both the amplitude and the power bounds are at fixed real frequency without a frequency test. They use the physical lead problem including all evanescent orders.

In the infinite occupied problem these products of normalized matrices describe the physical growth as well. The product of the determinants of the unnormalized steps over any finite interval is $1+O(k)$ uniformly: compare to the vacuum-tail determinants of product one by summing the log determinant differences, using the same exponential locality and the factor $k$. Thus the physical products and their inverses are bounded, and (7G.1) holds with the same order of error. In the normal transverse sector the weighted solution of (5.4) for each initial propagating direction is uniformly bounded in cell norms by reanchoring and the transfer bound. Its propagating data, in the diagonal coordinates and after removing the bounded positive determinant factor, have the phase estimate (4N.2). Conversely any solution square integrable along the cylinder would belong to this weighted class with the indicated propagating data. For the scalar case its gradient is square integrable by the equation and integration by parts with cutoffs. For Maxwell the same holds for its curl; the derivative of the transverse mean tangential field is the corresponding mean curl component. The zero-mean formulas in Section 5 apply, and at normal incidence without first fixing polarization one uses the two tangential components together. Reflection and permutation symmetries make the two propagating systems independent copies in 3D. The closed inverse and anchored uniqueness exclude a solution with all these initial data zero. Otherwise the bounded inverse products force a nonzero lower bound on the norms of the data at every cut. This contradicts square integrability: in a fixed host neighborhood of each cut the propagating component satisfies the free equation, so its integrated square controls those data at fixed $k>0$. This proves the normal-sector assertion.

**Numerical.** The component tests used here are [the response test](../data/check_rows.txt), [the varying-phase inverse](../data/check_control.txt), [the block count](../data/check_balance.txt) and [the flux and endpoint checks](../data/check_stack.txt). We have no simulation of the whole infinite selection of words. It is a proof by counting followed by compactness.
