# The local complex field, including interference

**Status: proof.** This supplement concerns a different scale from [the main theorem](proof.md). Here the observation window can be *fixed in physical units*. We find the limit in law of the complex field itself. In particular, the launch does select a specific local stationary ensemble. The law gives a way of simulating that ensemble without preparing a long train. This is a property of the prescribed sampling protocol. No universality with respect to microscopic correlations is assumed.

## 1. Result and recipe

Use the hypotheses and launch of §1 of the main proof. Take any deterministic sequence \((X_N,T_N)\to (X,T)\). Write
\[
 f=f(X,T,\cdot),\qquad p=H_y(h-vT,\cdot)=\frac{f}{1-Kf}.
\]
Let \(\Pi\) be Poisson on \(S\times\{+1,-1\}\times[0,\infty)\times\mathbb T\), with marks \((z_i,s_i,d_i,\phi_i)\), intensity **for each sign**
\[
 \mu=\frac{p(z)}{2\eta}\,dA(z)\,dd\,\frac{d\phi}{2\pi}.                  \tag{L1}
\]
The sign here is a channel choice, independent of the notation for the effective speed. Condition on the following event \(\mathcal A\) of positive probability. For every finite nonempty subset \(E\),
\[
 C(E)=\sum_{i\in E}d_i+
      \sum_{i\ne j\in E}s_i s_j G(z_i,z_j)\ \ge 0 .                  \tag{L2}
\]
The second sum is over ordered pairs. There is no phase in this test. Even the two-body part matters. Opposite signs require \(d_i+d_j\ge 2G_{ij}\). Ignoring the conditioning could double count local configurations.

Define
\[
 \alpha_i=\Re z_i+i s_i\eta_i,\quad
 c_i(x,t)=-2i\eta_i\exp[-d_i-i\phi_i+2i(\alpha_i x+2\alpha_i^2t)],
 \qquad
 B_{ij}=\frac{\sqrt{c_i}\sqrt{\bar c_j}}{\alpha_i-\bar\alpha_j}.
\]
Use conjugate square roots and a continuous branch in space and time. With entrywise conjugation denoted by bars, solve for two lists of two-vectors in \(\ell^2\)
\[
 u=\sqrt c\,e_2-Bv',\qquad v'=\sqrt{\bar c}\,e_1+\bar B u,\qquad
 q_*(x,t)=-2i\sum_i\sqrt{\bar c_i}\,(v'_i)_1.                         \tag{L3}
\]
A branch change only changes the corresponding signs in the two lists. The system is invertible almost surely simultaneously at all real \((x,t)\).

**Theorem.** For this conditioned Poisson construction,
\[
 q_N(LX_N+x,LT_N+t)\ \Longrightarrow\ q_*(x,t)
      \quad\text{in } C^\infty_{\rm loc}(\mathbb R^2).
                                                                          \tag{L4}
\]
The limit is a smooth stationary solution of focusing NLS, invariant in distribution under translations in space and time and under a common phase. All finite joint polynomial moments of fields and their derivatives converge. The distribution depends only on \(f\) through (L1). In particular the limiting pointwise expectations, with \(v=-4\Re z\), effective speed \(s(z)\), and \(Q=\int\eta v s f\,dA\), are
\[
 \mathbb E|q_*|^2=4\int\eta f\,dA,\qquad
 \mathbb E|q_*|^4=2Q-\frac{32}{3}\int\Im(z^3)f\,dA .                \tag{L5}
\]
These are the familiar intensity and kurtosis relations, now consequences of a field limit for this preparation. In particular the two-moment degeneracy of some measurements need not extend to higher field statistics. See [the flux test](hidden.md).

## 2. Exact finite coordinates

At the point of observation use (2) of the main proof and write \(r_i=(v_i)_1/(v_i)_2\), \(\lambda_i=\log|r_i|\), \(\theta_i=\arg r_i\). The \((z_i,\lambda_i)\) are independent with common joint density
\[
 \rho_N(z,\lambda)=\frac1{2\eta N}\,\mathbb E_{|\zeta|}\!
    H_y\left(X_N-vT_N-\frac{\lambda+\log|\zeta|}{2\eta L},z\right)
       \le C/N .                                                       \tag{L6}
\]
The phases are independent uniform even conditional on these pairs. This follows by changing variables from the pushed-forward position, using \(LM=N\). Choose the **global** maximizer of (14) of the proof. Give a label sign \(+1\) if in the first channel and \(-1\) otherwise. Ties have probability zero by (L6) and a finite union of affine hyperplanes. Define
\[
 d_i=s_i\left(\lambda_i-\sum_{j\ne i}s_jG_{ij}\right),\qquad
 \phi_i=\theta_i+\sum_{j\ne i}s_j\arg\beta_j(z_i)\pmod{2\pi}.         \tag{L7}
\]
The log-weight loss on reversing exactly \(E\) is (L2), by expansion. Thus \(d_i\ge0\) and the global condition is precisely \(\mathcal A\). We denote the finite marked configuration by \(\omega_N\). The phase shifts preserve the independent uniform law. A useful feature is that for fixed signs (L7) is just a translation and reflection in the real coordinates, with absolute Jacobian one.

We verify (L3) at finite size. Let \(B_+,B_-\) here denote the products of the factors \(\beta_j\) for each sign and write
\[
 E(z)=D(z)\operatorname{diag}(1/B_+(z),1/B_-(z))=(F_1(z),F_2(z)).
\]
This matrix has determinant 1, is unitary on the real axis and has Schwarz symmetry \(F_2(z)=(-\overline{(F_1)_2(\bar z)},\overline{(F_1)_1(\bar z)})^t\). Its first column has poles only at \(\alpha_i\), with residues \(c_i F_2(\alpha_i)\). For a plus label this follows from the kernel equation, giving
\(-2i\eta_i B_-(z_i)/(r_i B_+^{(i)}(z_i))\) at the base point, where the superscript omits that label. For a minus label use the second-column residue at \(z_i\), equal to \(-2i\eta_i r_i B_+(z_i)/B_-^{(i)}(z_i)\) times the first column, then use symmetry. At an offset \((x,t)\) multiply \(r_i\) by \(e^{-2i(z_i x+2z_i^2t)}\), keeping the same signs. This gives exactly the two cases in (L3). Consequently
\[
 F_1(z)=e_1+\sum_i\frac{\sqrt{c_i}u_i}{z-\alpha_i},\qquad
 F_2(z)=e_2-\sum_i\frac{\sqrt{\bar c_i}v'_i}{z-\bar\alpha_i},       \tag{L8}
\]
where \(u_i=\sqrt{c_i}F_2(\alpha_i)\), \(v'_i=\sqrt{\bar c_i}F_1(\bar\alpha_i)\). This is (L3), with the last identity there obtained from the off-diagonal coefficient at infinity. The argument works for *any* signs, provided (L7) is used even when a resulting \(d_i\) is negative. Conversely any finite set of distinct poles with such marks is realized by reversing (L7) and setting the component ratios accordingly. Thus (L8) with a finite subset, retaining its marks, always corresponds to some ordinary finite soliton solution.

## 3. Configuration bounds and a finite interaction estimate

Write \(d\gamma=dA\,dd\,d\phi/(2\pi)\) with counting measure on signs. For nonnegative functions of \(k\) distinct marks,
\[
 \mathbb E\sum_{i_1,\ldots,i_k}^{\ne}
      U(\omega_{i_1},\ldots,\omega_{i_k})
      \le C^k\int U\,d\gamma^k.                                          \tag{L9}
\]
This factorial estimate is uniform in \(N\). Indeed fix the \(k\) indices, their spectral points and proposed signs. If these signs occur, the maximizing signs of the rest necessarily maximize the reduced problem with
\[
 \lambda_j^{\rm red}=\lambda_j-\sum_{i\text{ fixed}}s_i G(z_j,z_i).
\]
This follows by freezing the fixed signs in (14). The reduced optimizer is unique almost surely and independent of the \(k\) real coordinates being integrated. For given remaining data change those coordinates to \(d_i\) with Jacobian one and drop all further feasibility tests. Each density costs \(C/N\), the number of ordered choices is at most \(N^k\), and phases can be generated last. This proves (L9). The proof works with deterministic spectrum-dependent translations of the original real coordinates and with fewer independent labels at the same scale.

For *any* process with (L9), the expected number of subsets violating (L2) with at least one \(d_i>R\) is \(O(e^{-a R})\) for some \(a>0\). Here and below this bound can start at \(R=0\). To prove it, for a set of size \(k\) let \(r_i\) be the distance to the nearest other spectral point of that set capped at 1 (take 1 if alone). By the circle energy argument of §4 of the proof with radii \(c r_i\) for a sufficiently small constant \(c\),
\[
 -\sum_{i\ne j}s_i s_j G_{ij}\le\sum_i\log(C_1/r_i).
\]
Fix \(0<\delta<1/2\). The integral of \(\prod_i r_i^{-\delta}\) over \(S^k\) is at most \(C^k k^{2\delta k}\). For the detail, color the points red or blue by fair independent coins. Each directed edge from a point to its nearest neighbor is red to blue with probability \(1/4\). By Jensen, the integrand is bounded by the expectation of the product of \(r_i^{-4\delta}\) over those red-to-blue edges. Bound this product by using *every* red point, with distance to the nearest blue capped at 1. Conditional on blue locations, a red integral is at most \(C k^{2\delta}\), by the union-of-disks area bound \(\min(|S|,k\pi u^2)\) for distance less than \(u<1\). The red integrals separate. This gives the claimed estimate, including the empty-color cases.

On a violation with \(\max d_i>R\), the indicator is bounded by
\[
 e^{-\delta R/2}\,e^{-\delta\sum_i d_i/2}\prod_i(C_1/r_i)^\delta.
\]
Integrate, use (L9) and sum over \(k\) with the divisor \(k!\). The series converges since \(2\delta<1\). This proves the assertion. In particular \(\Pi(\mathcal A)>0\). With positive probability there are no Poisson points at \(d\le R\), and independently the chance of any violation confined to \(d>R\) is less than one for large \(R\). The same tail estimate works when an independent process with bounded Poisson intensity is superposed, by expanding factorial measures of the union. It also works for violations involving a distinguished point integrated against bounded intensity and a remaining process satisfying a uniform (L9) conditional on that point. In the sum this costs at most an additional factor \(k\).

## 4. Identification of the point process

The bound (L9) gives tightness for locally finite point measures in the vague topology. Indeed counts in each compact have bounded mean and we may use a compact exhaustion and diagonal extraction. Any limit inherits (L9) by convergence on continuous compact tests of factorial measures and uniform integrability of the counts to every fixed power. In particular there are no repeated spectral locations, no marks on a prescribed \(d\) boundary, and no equality in (L2) for a nonempty subset, almost surely. These are null sets for the dominating factorial measures. Consequently a limit \(\omega\) satisfies \(\mathcal A\), by first restricting to bounded \(d\).

Here is the one-point insertion identity satisfied by every limit. Write \(u=(z,s,d,\phi)\) and use \(+\) for adjoining a point. For every nonnegative measurable \(J\),
\[
 \mathbb E\sum_{u\in\omega}J(u,\omega- u)
  =\int\mu(du)\,\mathbb E\left[J(u,\omega)1_{\mathcal A(\omega+u)}\right].
                                                                          \tag{L10}
\]
We first prove it for bounded continuous local functions with bounded support in the distinguished mark. These determine both measures by restriction to exhaustion sets, so the nonnegative measurable version follows.

In finite volume distinguish one label, integrate it in (L7) and use the reduced maximization of §3. The marks of the remaining problem computed with the translated coordinates are exactly their full marks if the proposed distinguished sign is correct. The phases can always be drawn independently at the end. Thus the left side for \(\omega_N\) equals
\[
 \int d\gamma(u)\,\mathbb E_{\rm red}
 \left[N\rho_N\left(z,s d+\sum_j s_j G(z,z_j)\right)
 J(u,\omega_{\rm red})1_{\mathcal A(\omega_{\rm red}+u)}\right].        \tag{L11}
\]
The density factor comes from reversing (L7), and the test \(\mathcal A\) makes the sign choice necessary and sufficient. The reduced sample has \(N-1\) independent pairs, with real coordinate translated by \(-sG(\cdot,z)\) before maximizing.

We give the details allowing replacement by an unshifted sample. For fixed distinguished \(z\), the total variation distance between the two product input laws tends to zero. Put \(g(y,w)=H_y(y,w)\), a nonnegative uniformly Lipschitz function in \(y\) with bounded support. For displacement \(b(w)/L\), where \(b(w)=sG(w,z)/(2\Im w)\), the one-pair squared Hellinger distance is bounded up to a constant by
\[
 \int |\sqrt{g(y+b(w)/L,w)}-\sqrt{g(y,w)}|^2\,dy\,dA(w)=o(1/N).
\]
This follows by change of variables in (L6) before the radius averaging, which can only reduce Hellinger distance by Cauchy–Schwarz. For each fixed finite \(b\), the integrand times \(L\) tends to zero almost everywhere in \(y\). At a differentiable zero the derivative is zero, while at positive points use differentiability of the square root. The integral in \(y\) after multiplication by \(L\) is bounded by \(C|b|\), using the Lipschitz bound on the union of two bounded-length supports. This proves the estimate by dominated convergence, as the log is integrable. Squared Hellinger distances are subadditive on products by multiplication of affinities, and total variation is bounded by a constant times Hellinger distance by Cauchy–Schwarz. The replacement is therefore valid even for the maximizer and the full feasibility test in (L11).

An unshifted \(N-1\) sample at the original scale, after maximizing, has the same subsequential limit as \(\omega_N\). To see this, compare with the actual reduced process obtained by deleting the last label of \(\omega_N\). Its restriction to \(d\le R\) differs from that of \(\omega_N\) with probability at most \(CR/N\) by symmetry and (L9). By itself this observation does **not** justify dropping the sign-dependent translation, since the deleted sign was chosen by maximization. To justify it, condition on the last spectral point and first draw the two alternative reduced optimizers with translations of opposite sign from the same remaining data. For either proposed sign one has, at the last spectral point \(z\),
\[
 \frac1{2\eta L}\sum_j s_j^{\rm red} G(z,z_j)
      -K[F(X_N,T_N)-m/2](z)\ \longrightarrow\ 0                    \tag{L12}
\]
in probability. For unshifted data this follows from (15) in the main proof. The maximum differs from its reference assignment in at most \(C\sqrt N\log N\) signs with high probability and each probe cost is at most \(C\log N\). Concentration gives the reference sum. Omitting the last sample from the estimates costs only the same allowed errors. For the two translations use the product distance bound just proved.

For the actual maximizing sign the last label must pass the single-flip condition using the corresponding reduced sum. Hence, except with probability tending to zero, the sign is exactly the sign of
\[
 \lambda_N-2\eta L K[F(X_N,T_N)-m/2](z).
\]
Indeed both possible sums are within \(o_{\Pr}(L)\) of that threshold and the last coordinate has bounded density on scale \(L\) conditional on almost every \(z\) of positive marginal. This replacement sign is independent of the other inputs conditional on \(z\). The mixture of the two translated process laws is therefore within vanishing total variation of the unshifted law, for almost every such \(z\), and then after integration. This proves the subsequence assertion. Here and in (L12) the index \(N\) on \(\lambda_N\) denotes the distinguished last label.

Using (L12) for a fixed inserted point in (L11), boundedness and Lipschitz continuity of \(H_y\) show that the density factor tends to \(p(z)/(2\eta)\) in probability. It is uniformly bounded. Replace it, then restrict the feasibility test to \(d_i\le R\). The discarded integral is \(O(e^{-a R})\) by §3, since the reduced process itself is feasible. Pass to the limit on the bounded set by weak convergence, using that the discontinuity sets of the finite tests have measure zero under the product of the limit and the deterministic insertion measure. This step does not ask for spectral continuity of the original density. Taking \(R\to\infty\) proves (L10).

For uniqueness, condition on all points outside \(D_R=\{d\le R\}\). Equation (L10) implies the inside conditional law is Poisson of intensity \(\mu\) there, conditioned on feasibility together with the exterior. For detail, insert in (L10) arbitrary functions of the exterior and indicators of the remaining inside count. The symmetric density measure of an unordered inside set of size \(k\), conditional on the outside, is recursively the empty-set probability times
\[
 \frac1{k!}\prod_{j=1}^k \mu(du_j)\,
      1_{\mathcal A(\omega_{\rm out}+u_1+\cdots+u_k)} .
\]
Indeed each label can be chosen as distinguished and feasibility is hereditary under deletion. The recursion applies to all symmetric measurable tests by induction. The conditional empty-set probability must be positive by normalization and finite inside count. This proves the conditional law. Now adjoin to the actual exterior an independent Poisson interior. The probability of any violation involving exterior points tends to zero by §3. The chance of feasibility of the Poisson interior by itself is at least \(\Pi(\mathcal A)>0\). The expected total variation difference between the two inside conditionings is thus bounded by the exterior-violation probability divided by this positive constant, up to the convention for total variation. This follows by conditioning on the exterior first and using nesting of the two events. Finally the interior-only feasibility event decreases to \(\mathcal A\) in a full Poisson process. This identifies every finite restriction of the limit with the corresponding restriction of \(\Pi\) conditioned on \(\mathcal A\), proving convergence.

## 5. Inversion with infinitely many poles

The following argument deals with possible cancellation in (L3), including accumulation of spectral points in the *interior* of an area. Almost surely, on every compact in real space-time the sequences of square roots in (L3) are square summable and the matrix \(B\) is Hilbert–Schmidt, with the same facts for all fixed derivatives. In fact
\[
 \sum_i e^{-d_i}+\sum_{i,j}
  \frac{e^{-(d_i+d_j)/2}}{|\alpha_i-\bar\alpha_j|}<\infty             \tag{L13}
\]
almost surely by (L9), the positive lower height and local integrability of \(1/|z-w|\) in the plane. The same estimate has uniformly exponentially small expected tails when at least one \(d_i>R\), in both finite and limiting ensembles. The compact and derivative factors cost constants since the spectrum is bounded.

We need an elementary uniqueness property for the random locations. Almost surely, if \(a_i\) are complex coefficients with \(|a_i|\le C e^{-d_i/2}\) and
\(\sum_i a_i\alpha_i^k=0\) for every integer \(k\ge0\), then all coefficients vanish. The assertion holds for *all* such sequences on a single event. It suffices to work under the unconditioned Poisson law. The counts up to integer \(R\) are \(O(1+R)\) almost surely by the strong law in unit slabs. For every label \(j\) and every positive rational \(r\),
\[
 \limsup_{R\to\infty}\frac1R
 \sum_{i\ne j,\ d_i\le R}\log(1+r/|\alpha_i-\alpha_j|)\le C r.         \tag{L14}
\]
Indeed condition on the slab containing the label (including its points). Subsequent slabs are independent identically distributed and the mean bound uses \(\log(1+x)\le x\) and the uniform integral of the inverse distance over bounded planar area. Take the countable intersection over slabs, labels and rational radii. In particular the sum of \(e^{-d_i/2}\) over \(d_i>R\) is \(O((1+R)e^{-R/2})\).

Suppose some coefficients are nonzero and take the compact closure \(K_0\) of their locations. There is a real linear functional \(\ell(z)=\Re(\kappa z)\) having a unique maximizer \(w\) on it. For example choose a point of maximum modulus and use its radial projection, whose equality case on the closed disk is unique. Fix a small rational \(r>0\), and choose \(j\) with \(a_j\ne0\) sufficiently close to \(w\) as specified below. For integer \(R>d_j\), test the moments against the entire function
\[
 P_R(z)=\exp[m R\kappa(z-\alpha_j)]
      \prod_{i\ne j,\ d_i\le R}\frac{z-\alpha_i}{\alpha_j-\alpha_i}.
\]
Testing entire functions is allowed by uniform approximation by Taylor polynomials on a disk. The product alone has modulus at most \(e^{C' R}\) on \(K_0\) for all large \(R\) by (L14) with a rational bound on the diameter, with fixed \(C'\) independent of \(j\). On \(|z-w|<r/2\) it is at most \(e^{R/10}\) by (L14) if \(|\alpha_j-w|<r/2\) and \(r\) was small enough. On the remaining compact there is a strict gap below \(\ell(w)\), if that compact is nonempty. Choose \(m>0\) large enough to overwhelm \(C'\) with half the gap, then \(j\) so close that \(m(\ell(w)-\ell(\alpha_j))<1/10\) and less than half the gap times \(m\) when applicable. This gives \(|P_R|\le e^{R/5}\) on \(K_0\) for all sufficiently large \(R\). In the moment identity only \(a_j\) and the tail remain. The tail goes to zero, a contradiction. The proof also works for conjugate locations. This uniqueness argument uses the random spatial distribution of the poles in spectral area and exponential weights. Polynomial moments alone do not in general determine complex measures on an area.

Consider now a homogeneous solution of (L3), with the two forcing terms removed. Take a scalar component, and define \(F_1,F_2\) by (L8) with constant terms removed. Write \(F^\#(z)=\overline{F(\bar z)}\). For real spectral parameter \(z\),
\[
 F_1(z)F_1^\#(z)+F_2(z)F_2^\#(z)=0 .
\]
To verify this, expand in partial fractions, splitting every product of denominators at \(\alpha_i\) and \(\bar\alpha_j\). The resulting double sums are absolutely convergent by (L13), with the vectors bounded by their sequence norms. The coefficient at \(\alpha_i\) is
\(c_i F_2(\alpha_i)\overline{F_1(\bar\alpha_i)}-c_i F_2(\alpha_i)\overline{F_1(\bar\alpha_i)}\),
using the homogeneous equations. These evaluations denote convergent sums at the indicated points, without asserting meromorphic continuation through the support. The conjugate coefficients cancel as well. On the real axis this implies both functions vanish. Expansion at infinity gives zero polynomial moments for the two residue lists. The uniqueness just proved shows both lists are zero. Finite systems use the identical argument with ordinary polynomial interpolation. The Fredholm alternative for the identity plus a compact operator proves invertibility. The location and summability conditions used here hold simultaneously over real space-time.

For convergence, restrict first the lists and matrices in (L3) to \(d\le R\). They depend continuously on such a finite configuration away from coincidences and truncation boundaries, up to harmless permutations and choices of square roots. More explicitly one can order by increasing \(d\), use \(0\le\phi<2\pi\) and a fixed continuous exponential formula for the square root, and pad by zeros in \(\ell^2\). Ties and branch boundaries are null. The finite restrictions converge in law by §4. Estimate (L13) gives uniform convergence of the discarded tails in probability in every compact derivative seminorm of the vectors and operators. Consequently the full inputs converge in law there by truncation, or by testing bounded Lipschitz functions and then taking \(R\to\infty\). Inversion is continuous on the limit event, since the inverse norm is bounded on each compact by continuity and the inverse derivative formula. This proves (L4), and passage through the NLS equation gives a classical solution. Translation invariance follows by taking \((X_N+x_0/L,T_N+t_0/L)\) as observation centers for any fixed offsets. Common phase invariance follows from the uniform phases in the launch.

## 6. Rare peaks and mean observables

We first show uniform moment bounds in finite volume. In (L8) remove the labels with \(d_i\le R\), retaining unchanged \(c_i\) for the others. Call the resulting determinant-one matrix \(E_{\rm tail}\). On any given compact space-time set, except with probability \(C e^{-cR}\) uniformly in \(N\), the following two bounds hold.

* There are at most \(C(1+R)\) removed labels. This follows from (L9) by expanding the expectation of two to the power of the count, bounded by \(e^{C R}\).
* The tail matrix in (L3) has operator norm at most \(1/2\) on the compact, and its forcing vectors have norm at most 1, by (L13) and Markov. The tail solutions are bounded in sequence norm, so every fixed Laurent coefficient of \(E_{\rm tail}\) at infinity is bounded by a constant from (L8) and Cauchy–Schwarz.

The quotient \(W=E E_{\rm tail}^{-1}\) has no poles at the retained labels. Indeed at a common pole \(\alpha_i\) both matrices are an analytic determinant-one matrix times the same right triangular factor \(I+c_i e_2 e_1^t/(z-\alpha_i)\), by the residue identity. The conjugate poles work the same way. Thus \(W\) has at most simple poles at the removed locations and their conjugates. It is unitary on the real axis, tends to the identity, and has determinant 1. Multiply it by the scalar Blaschke product of the removed upper points. The resulting rational matrix is analytic in the upper half-plane with determinant that product squared. It factors into twice as many elementary factors as removed labels, of the form \(I+(\beta_j-1)P\) with an orthogonal rank-one projection. Indeed at each determinant zero take a unit null vector and right-divide by the factor projecting onto it. This is removable there, preserves real unitarity and decreases the zero multiplicity by one. When the determinant is 1 the inverse is analytic upstairs too, so the adjoint symmetry removes all lower poles and the remaining matrix is the identity. Each elementary factor and inverse scalar factor has uniformly bounded coefficients at infinity to every fixed order. Products of \(k\) such normalized factors have coefficient of order \(j\) bounded by \(C_j(1+k)^j\) by multiplying the series.

Consequently on the good event the order \(j\) coefficient \(E_j\) of \(E\) is bounded by \(C_j(1+R)^j\). In particular there is a uniform exponential upper tail for the field supremum on a compact. The spatial Lax equation gives
\[
 \partial_x E_j=R_q E_j-i[\sigma_3,E_{j+1}],\qquad
 R_q=i[\sigma_3,E_1],
\]
where \(R_q\) is the off-diagonal potential of §3 of the main proof. The right multiplication defining \(E\) is independent of the offsets and commutes with \(\sigma_3\). Hence every fixed spatial derivative of \(q\) is polynomially bounded in \(1+R\) on the same event. The NLS equation gives the mixed derivatives as well. These bounds imply uniform integrability to all fixed powers, and prove the moment convergence stated with (L4). The constants in these probability estimates require only the support bounds and the upper bound in (L6), with no dependence on derivatives of the prescribed profile.

For use in passing through full-line integrals, for bounded macroscopic times the ensemble averages of fixed positive powers of field and derivative magnitudes decay at least exponentially in \(|X|\) for \(|X|\) beyond a sufficiently large constant, uniformly for large \(N\). To see it, choose every sign equal to \(\operatorname{sgn}X\) in the finite representation, regardless of optimality. The unshifted log moduli then have this sign and magnitude at least \(c L|X|\) by compactness. The probability that any \(\sum_{j\ne i}G_{ij}>c L|X|/2\) is at most \(N C^N e^{-c' L|X|}\) by conditioning on \(z_i\) and using the exponential moment of §4 in the proof. Off this exceptional event all residues are exponentially small, and all denominators in (L3) are bounded away from zero by equal signs. The coefficient argument then gives exponential decay. On the bad event use the deterministic polynomial bounds in \(N\) obtained above by removing every label.

We now identify the second and fourth moments. Denote limiting local expectations of the respective fields at the observation center by
\[
 A=\langle |q|^2\rangle,\quad D=\langle |q_x|^2\rangle,\quad
 U=\langle |q|^4\rangle.
\]
They are continuous functions of \((X,T)\) by convergence along *every* convergent deterministic sequence (use a diagonal sequence of large \(N\) at the points of any proposed discontinuity). The main theorem for macroscopic cells gives \(A=4\int\eta f\,dA(z)\), by integration, the total intensity bound, and continuity. For the energy, the exact finite trace is
\[
 \int_{\mathbb R} (|q_x|^2-|q|^4)\,dx=\frac{16}3\sum_j\Im(z_j^3).    \tag{L15}
\]
For a direct proof, the integral is conserved by integration by parts in NLS. Almost surely all real parts are distinct. At fixed finite \(N\) send physical time to positive infinity. Choosing signs by \(\operatorname{sgn}(x-v_jt)\) in (L7) makes each residue bounded by a finite data-dependent constant times \(e^{-2\eta_j|x-v_jt|}\). On the region nearest to a given line \(x=v_jt\), this gives exponential domination in distance to the line at large distance, by (L3) and the Laurent bounds, and a finite uniform bound elsewhere by the all-label bound. At fixed offset all other residues vanish in the limit. Their signs stabilize, so the remaining one-soliton modulus has a fixed displacement and a phase rotation that drops out of both magnitudes in the integral. This reduction follows directly from the finite system with the one nonvanishing residue, uniformly over its compact phase circle by invertibility. Dominated convergence over these regions gives the sum of the single-soliton energies. For modulus \(2\eta\,\mathrm{sech}(2\eta(x-x_0))\) and spatial phase slope \(-2\xi\) the integral is \(16\eta\xi^2-16\eta^3/3\), proving (L15).

Take expectations, divide by \(L\), and pass to the limit at launch by the preceding tail and moment bounds. The integrated difference \(D-U\) is the integral over \(X\) of \((16/3)\int \Im(z^3) f_0\,dA\). This also gives the local identity. Indeed for any bounded subcritical spectral state \(f_*\) on the compact, take a launch flat at this state for unit length, tapering smoothly to zero in two intervals of width \(\epsilon\). All local expectations on the tapers are bounded uniformly in \(\epsilon\) by the uniform bound on \(H_y\). Outside, the local law is vacuum. Letting \(\epsilon\downarrow0\) proves the identity at \(f_*\) since the law on the plateau depends only on that state. This covers every propagated state by §2 of the main proof.

Finally the exact NLS identities, obtained by differentiation, are
\[
 (|q|^2)_t=-\partial_x(2\Im(\bar q q_x)),\qquad
 (|q|^2)_{tt}=\partial_{xx}(4|q_x|^2-2|q|^4-\partial_{xx}|q|^2).
\]
In the slow coordinates after averaging, the last term inside the parentheses tends to zero distributionally by its factor \(L^{-2}\). Thus \(A_{TT}=\partial_{XX}(4D-2U)\). From the kinetic equation \(A_{TT}=4Q_{XX}\), by the symmetric cancellation in [the flux calculation](hidden.md). The difference \(4D-2U-4Q\) is affine in space distributionally and vanishes off a bounded interval for bounded times, so it vanishes identically by continuity. Combining with the local energy identity proves (L5).

### Scope

This proof constructs a stationary **law** at each local state. It does not assert that any fixed short piece of one draw has deterministic spectrum, that the law attracts data from other preparation protocols, or that unconstrained Poisson truncation is an exact sampler. For a convergent numerical sampler draw (L1) only up to \(d\le R\), reject draws violating (L2) there and use (L3). As \(R\to\infty\) these distributions converge by the positive probability of \(\mathcal A\), the decreasing finite tests, (L13) and invertibility. The phase interference is retained.
