# VIII. Exact Gaussian coordinates with finite range reads

**Proved.** We describe a polynomial localization of the Gaussian integration. This avoids any locality assumption about exact inverses on a domain with holes. The reference frame is in the ambient three-dimensional space as in [C3, Lemma 5.2]. The normal variable is normalized out exactly.

## VIII.1 Charts and affine rows

For every nonfrozen spin take \(T_x=V_{[x]}\), where \([x]\) is the nearest block center coordinatewise. At ties use the normalized mean of the nearest centers. The tie prescription never enters \(Q\), since its support is strictly internal to the cell. In particular \(QT=V\). In all uses of these tie formulas the nearby output edges are good. A chart outside the required domain can be chosen arbitrarily, or protected by a smooth local cutoff. All geometric assignments such as an edge reference may use a normalized mean of its endpoints for covariance under reversal of edges.

Write
\[
 q_x=\operatorname{Exp}_{T_x}\eta_x,\qquad \eta_x\perp T_x .
\]
On the product of the original defaults we have \(|\eta_x|\le C_L t\), including for the frozen sites in the selected rows. In fact the edge defaults connect all the sites of the cell to its weighted mean within \(C_L t\), and the observation default connects the normalized mean to \(V\) within \(2Wt\). The tie centers are within a bounded number of good output chords. This proof is local within the margins of VII.3. A nonfrozen angular profile can therefore be inserted which is one through \(A_L t\), zero after \(2A_L t\), and smooth in the squared angle divided by \(t^2\). Take \(A_L\) sufficiently large also for the prediction bound below. Use the principal logarithm for the frozen \(\eta_x\) read by selected rows, extended with a smooth radial cutoff equal to one on a fixed small angle and zero outside a larger angle below \(\pi\). This is a smooth function of both spins. No change of variables is made on a frozen site.

Let \(D_0\) be the stacked scalar row operator \((X_s,-Q)\), so its fine edge part includes the gradient. Retain the selected rows and restrict its columns to nonfrozen spins, getting \(D\). Write \(A=D^*D\). Since all rows incident on a nonfrozen site are selected, \(A\) is the principal restriction of \(X_s^*X_s+Q^*Q\). In particular,
\[
                     c_L 1\le A\le C_L 1 .                    \tag{VIII.1}
\]
To see the lower bound extend by zero, use the direct \(c_0\) gradient and the block path estimate in VI.1. The upper bound follows by the uniform kernel sums. The statement holds even if the nonfrozen region is disconnected.

On selected rows let \(R_i\) denote the actual vectors \(X-\nu\) or \(Y-w\), so the energy is \(\tfrac12|R_i|^2\). For a reference \(T_i\) on that row choose the average direction of the corresponding edge endpoints or the observation center. Define the affine constant \(F_i\) by projecting the row at \(q=T\) to \(T_i^\perp\), then adding \(D_0\eta\) from the frozen columns. The affine row for a variable \(\xi\) is \(D_i\xi+F_i\). This definition uses \(\widehat m=V\) at \(q=T\). In the empty pattern it is the projection of \(X_s T-\nu\) or \(-w\). The choice of projection changes the constant only at second order. In particular \(F_i=O(C_L{\rm poly}(R)t)\).

Introduce a real scalar at every nonfrozen site with joint density
\[
 (2\pi g^2)^{-n_f/2}(\det A)^{1/2}
          \exp[-\|Dv\|^2/(2g^2)]\,dv ,
\]
where \(n_f\) is the number of nonfrozen sites. The density integrates to one. Put \(\xi_x=\eta_x+v_xT_x\), a Lebesgue isometry in each fiber. The area Jacobian is \(J(\eta_x)=\sin|\eta_x|/(4\pi|\eta_x|)\) relative to two-dimensional Lebesgue measure. This follows from polar coordinates.

Pair the physical and normal squares **before** comparing with the affine row. On the angular and default supports just specified,
\[
 \left||R_i|^2+|D_i v|^2-|D_i\xi+F_i|^2\right|
 \le C_L {\rm poly}(R)\big[t^3+t^2 v_i^*+t(v_i^*)^2\big],   \tag{VIII.2}
\]
where \(v_i^*\) denotes the maximum absolute normal variable in the row, or zero for an empty read. The estimate holds with normalized output derivatives on smooth supports as described below. To verify it, references within the reads differ by \(C_L{\rm poly}(R)t\). For unit vectors \(u,v\), \((u-v)\cdot v=-|u-v|^2/2\). Hence an output difference \(d'V\) has normal component of size \(C_L{\rm poly}(R)t^2\) relative to a nearby reference. In the selected region the outgoing statuses are good, and \(\nu,w\) are scalar sums of exactly these differences. Their normal components have that same bound. This observation is necessary. It would be false for arbitrary ambient shifts of size \(t\). The physical row equals \(D_i\eta+F_i+O(C_L{\rm poly}(R)t^2)\) by the exponential chart and (VI.2) in its small-chord form. Its leading part is tangent to the row reference up to \(O(C_L{\rm poly}(R)t^2)\). The normal contribution \(D_i(T v)\) differs from \(T_iD_i v\) by \(O(C_L{\rm poly}(R)t v_i^*)\). Expanding the two squares gives (VIII.2). For observation rows the normalized-mean branch is smooth on the stated support. Away from cores we may use its smooth extension which agrees on \(|m|\ge3/4\).

## VIII.2 Polynomial change and exact residuals

Choose \(\Lambda_L>0\) larger than the upper bound in (VIII.1), and put \(U=1-A/\Lambda_L\). It is positive and \(\|U\|\le\theta_L<1\). Introduce
\[
 J_s=\Lambda_L^{-1}\sum_{k=0}^r U^k,\qquad
 S=\Lambda_L^{-1/2}\sum_{k=0}^r 4^{-k}{2k\choose k}U^k,\qquad
 \mu=-J_s D^* F,\qquad R_{\rm st}=D\mu+F.
\]
These matrices have range \(O(R)\). Both \(S\) and its inverse have norms bounded by \(C_L\). The series for the inverse and inverse square root give
\[
 \|1-J_s A\|+\|1-SAS\|\le C_L e^{-c_L r}.
 \tag{VIII.3}
\]
All these estimates hold in row and column sums with constants \(C_L\) and, for differences, a factor \(\epsilon_h\). To see this, conjugate by a small exponential tilt about each site. The row moments of \(A\) give an operator perturbation \(O_L(\lambda)\) at tilt \(\lambda\). Thus the strict \(\theta_L\) can be replaced by a slightly larger number below one uniformly over all holes and truncations. Telescope a changed factor of \(U^k\) at cost \(C_L k\epsilon_h\) times a geometric power. Exponential off-diagonal bounds then imply the stated row estimates, reducing the exponent. The argument on a torus uses its distance. In particular
\(D^*R_{\rm st}=(1-AJ_s)D^* F\) has the small factor in (VIII.3), times \(C_L{\rm poly}(R)t\).

Substitute \(\xi=\mu+g S Z\) with \(Z_x\) independent standard real three-dimensional normals on nonfrozen sites. The change of variables is exact. Beyond the physical minus affine corrections (VIII.2), the factors from the affine Gaussian and the added normal are
\[
\begin{split}
 &(2\pi g^2 J(0))^{n_f}(\det A)^{1/2}(\det S)^3
       \prod_{x\ {\rm nonfrozen}} J(\eta_x)/J(0),\\
 &\exp\left[-\|R_{\rm st}\|^2/(2g^2)
 -\tfrac12 Z^*(SAS-1)Z-g^{-1}\langle S D^*R_{\rm st}, Z\rangle\right].
\end{split}                                                   \tag{VIII.4}
\]
Here and throughout the calculations on real fields \(Z^*\) denotes transpose. The small residuals have not been dropped. Decompose the last two terms by site, keeping both reads of each row. They are finite-range factors of size \(C_L{\rm poly}(R,p)e^{-c_L r}(1+\max|Z|^2)\) per row with the local maximum. The first exponential in the second line is a product of nonpositive real exponents. Only the factors in the cores need this last sign bound.

Here is the localization of the determinants. It uses only bounded matrix powers and also works when the holes are adjacent. The scalar function
\[
 \phi_r(u)=\tfrac12\log(\Lambda_L(1-u))+
       3\log\left(\Lambda_L^{-1/2}
               \sum_{k=0}^r 4^{-k}{2k\choose k}u^k\right)
\]
is uniformly analytic and bounded on a disk of radius \(\theta_2\) strictly between \(\theta_L\) and one, for large \(r\). The truncated series converges uniformly there to \((1-u)^{-1/2}\), nonvanishing, with the logarithm real at zero. The log determinant contribution is \(\operatorname{Tr}\phi_r(U)\). For powers of degree below \(r\) use the diagonal entry of their sum at each nonfrozen position. This depends only on a finite window of radius \(O(R)\), is \(O_L(1)\), and agrees with the empty-pattern bulk entry away from holes. Use the empty-pattern values, including the site residue in its block, in the volume scalar. The deviations and missing entries belong to the core, and the missing per-site constants from the first line of (VIII.4) cost \(C_L(1+\log H_j)\) each in logarithm. At most \(C_L R^2 n_c\) entries are involved in a core.

For powers of degree \(k\ge r\) write \(k=br+j\), \(0\le j<r\), with \(b\) in this sentence an integer. Expand each diagonal entry along the \(b\) hops of \(U^r\) followed by \(U^j\). Each hop has range \(O(R)\) and sum of absolute suprema over endpoints at most \(C_L R^2\theta_L^r\) for a full hop, \(C_L R^2\theta_L^j\) for the last one. The coefficients are bounded by \(C_L\theta_2^{-k}\). Thus even allowing any fixed exponential price per hop, a marked position on the path, and polynomial factors for endpoints and derivatives, these paths have hit sum at most \(C_L e^{-c_L r}\). For a history difference insert \(U_2-U_1\) once in a power, at cost a polynomial and the factor \(\epsilon_h\). Use each path exponent via its exponential minus one. The steps record all their windows and hole tests. A long path crossing a period gets the same estimate in its lifted record. On a single hop use the sum over sites in its window, which fits in the torus without a period ambiguity. This is why the polynomial range was chosen before taking long determinant chains.

## VIII.3 Prediction on the regular region

In the empty pattern, or with all reads sufficiently far from primaries, set
\[
 q_x^0=\operatorname{Exp}_{T_x}(\Pi_{T_x^\perp}\mu_x).
\]
Then on graph domains with outgoing chords \(<4t'\),
\[
 \begin{split}
 |\mu_x|&\le Ct+C_L{\rm poly}(R)t^2,\qquad
 |d q^0|\le Ct/L+C_L{\rm poly}(R)t^2,\\
 |R_{{\rm st},i}|&\le C_L{\rm poly}(R)(t^2+e^{-c_L r}).
 \end{split}                                                  \tag{VIII.5}
\]
An exponentially small truncation term can be included in the first two bounds. The same row estimates hold with the normalized derivatives at a nearby anchor, with the fixed order spatial moments in (VI.5) in the leading bounds. A free difference has a factor \(\epsilon_h\) with prefactors \(C_L\). Everywhere on the necessary supports \(|\mu|\le C_L{\rm poly}(R)t\).

To prove the prediction, linearize in tangent variables \(v_Z\) at a common pole. Write \(T^{(1)}\) for the linear reference (nearest center or average of tied centers). With full kernels the affine system has zero residual at the solution \(P v-T^{(1)}\). In fact \(X P v\) and \(v-QP v\) are exactly the two components of \(\mathcal M X'v\) by (VI.6). The added normal component at first order is zero. Since the matrix in (VIII.1) is invertible, this is the first-order solution. On a halo of radius \(O(R)\) all the needed spins are in a chart of size \(C_L{\rm poly}(R)t\). Expanding the chart formulas there gives a second-order error \(C_L{\rm poly}(R)t^2\) by the row bounds. The truncated kernels, finite inverse polynomials and restriction to this halo change the first-order formula by \(C_L{\rm poly}(R)e^{-c_L r}\). For example fill exterior tangent entries by zero after taking a margin larger than all truncated reads, and compare with the full \(P\) using its exponential tails. Centering at a nearest coarse site bounds \(|v_Z|\) by \(C t(1+|Z-\tilde x|)\) inside the halo. Applying (VI.5) with zero and one fine difference proves the first line and gives the leading bound for the observation displacement. Near holes use only the uniform row bounds on \(F\) and \(J_s\).

For derivatives, smooth operations on a fixed small chart have bounded derivatives to every fixed order used here. A normalized output direction based at the halo center costs \(t'{\rm poly}(R)\). Thus differentiating a Taylor remainder reduces its degree by at most one per direction, with that direction supplying one small factor. Keeping the spatial weights through the first derivative of the linear term uses exactly the exponential moments in (VI.5). Terms with further map derivatives have at least two powers of \(t\) for the absolute maps. The same reasoning proves the derivative assertion in (VIII.2), including the terms where \(v=T\cdot(\mu+g S Z)\) varies, using \(C_L {\rm poly}(R)(t+g\max|Z|)\) there in place of \(v_i^*\). For a normalized derivative based at an anchor of a joined graph the extra price is a fixed polynomial of \(R\) and of the total load. A change in the mean, rows or whitening map uses the telescoped bounds in (VIII.3) and the history estimates of VI. All these estimates are for the extended smooth formulas. Hard tests on the actual integrals are treated in IX.
