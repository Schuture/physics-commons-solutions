# Dephasing, entanglement and operator spreading for the principal example

**Proved.** This appendix gives dynamical conclusions for the same two-layer example as result.json, at each fixed kick. Although local memory survives, the spin oscillations about the plateau dephase in time mean square. There is unbounded entanglement growth at typical times even starting from an arbitrary pure product state. The residual spectrum in the trace representation is simple and purely singular continuous. The scale of all three effects below depends on the weak bonds. The derivative needed for the proof can be taken in a **joining angle**, even when changes of fields are invisible to first order in the disconnected system.

## 1. Results — **proved**

Use the iid model (A30), fields uniform on \([-\pi,\pi]\), and fix a uniform \(0<g<g_*\) as in MASS §§1–6, reducing \(g_*\) to at most \(1/2\). Fix \(k\in(1,1/\delta)\) as there. Use the physical infinite-volume conventions and notation of [MOTION §§1–2](MOTION.md), including \(E,\mathcal M_i,\beta,C_O(l),K_{ij}(l), S_q(l)\). Here \(l\) always counts periods. Put
\[
 a=1/\delta,\qquad s=(\log\log N)^\delta,\qquad
 \zeta_e=(\log(1+Y_e))^\delta,\qquad H_t=\exp(t^a)-1 .
\]
Thus the \(\zeta\)'s are independent rate-one exponentials. At real scale \(t>0\) cut where \(\zeta_e\ge t\), equivalently \(Y_e\ge H_t\). Denote the component containing 0 by \(B_t\). At the reference cut between 0 and 1 its site counts on the left (including 0) and right are \(L_t,R_t\). Use \(n_t=|B_t|,\ m_t=\min(L_t,R_t)\). One can center at any fixed site. Write \(\mathbb E_l,\Pr_l\) for the empirical average and proportion over \(0\le l<N\).

**Theorem PA.** The following hold almost surely.

1. Off the invariants the tracial period has simple purely singular continuous spectrum in the sense of measures, carried by a set of Hausdorff dimension zero. For every local \(O\ne EO\),
\[
 V_N(O)=\mathbb E_l |C_O(l)-\|EO\|_2^2|^2
                     = \exp[-\exp(s+o(s))].                        \tag{PA1}
\]
This includes each \(Z_i\). If a state's restriction to the conserved algebra has no atoms, \(\omega(\beta^l(O)-EO)\) goes to zero in time mean square for all quasi-local \(O\). For states of a fixed finite dependence range the mean square for contractions on a fixed support is at most \(\exp[-\exp((1-\epsilon)s)]\) eventually, for any \(0<\epsilon<1\).
2. For every pure product input across the chain and fixed cut, with the same choices of \(\epsilon\), eventually
\[
 \max_{l<N} S_1(l)\le e^{(1+\epsilon)s},\qquad
 \Pr_l\{S_\infty(l)<e^{(1-\epsilon)s}\}
                       \le \exp[-e^{(1-\epsilon)s}].                \tag{PA2}
\]
These bounds are uniform over the inputs. Thus for each such state, simultaneously for \(1\le q\le\infty\), \(\log S_q(l)\sim(\log\log l)^\delta\) in natural density, with zero entropy counted as a deviation.
3. For fixed \(i\) and \(r=|i-j|\to\infty\), uniformly in the respective ranges,
\[
 \begin{split}
 \max_{0\le l<N}\|[\beta^l Z_i,Z_j]\|&=o(1)
                       &&(s\le (1-\epsilon)\log r),\\
 \mathbb E_l K_{ij}(l)&=2(1-{\cal M}_i)(1-{\cal M}_j)+o(1)
                       &&(s\ge (1+\epsilon)\log r).
 \end{split}                                                        \tag{PA3}
\]
The right side in the second line is at least \(2\sin^4 g-o(1)\).

**Leading laws.** The following more precise limits hold **in disorder probability** for arbitrary \(N\to\infty\). They hold almost surely along \(N=\lceil\exp\exp(t_j^a)\rceil\), where \(t_j=\lceil j^b\rceil,\ b>1,\ b(a-1)>1\). Use the basis of §2 and write \(A=\mathcal W^{-1}O=\sum_F X_F a_F\) in tracial \(L^2\) with label law \(\nu\) as in (N6). Then for every fixed local \(O\),
\[
  2^{n_s} V_N(O)=\kappa_O+o(1),\qquad
            \kappa_O=\sum_{F\ne\varnothing}\int |a_F|^4\,d\nu .      \tag{PA4}
\]
This constant is positive if \(O\ne EO\). For each fixed \(0<\epsilon<1\),
\[
 \sup_{|j|\ge e^{\epsilon s}}
 \left|\frac{\mathbb E_l K_{0j}(l)}
 {2(1-\mathcal M_0)(1-\mathcal M_j)}
                       -{\bf1}_{\{j\in B_s\}}\right|\to0.           \tag{PA5}
\]
For every fixed spatially periodic pure product input, there are continuous deterministic rates \(0<h_q\le\log2\), given in §7, such that
\[
 \sup_{1\le q\le2}|S_q(l)/m_s-h_q|\longrightarrow0
                             \quad\text{in time probability}.       \tag{PA6}
\]
Here the fraction of violating times tends to zero in the mode specified above, ignoring \(m_s=0\) which has vanishing probability. Hence, e.g., \(e^{-s}(-\log V_N(Z_0),S_q(l))\) has joint limit in law
\[
       \big((\log 2)(X+Y),\,h_q\min(X,Y)\big),\qquad 1\le q\le2 ,
\]
under disorder and the empirical time law, with \(X,Y\) independent unit exponentials. Indeed \(L_s,R_s+1\) are independent geometric variables starting at one with success probability \(e^{-s}\). Rescale their tails and use (PA4), (PA6) and the tightness of the rescaled lengths.

The proof uses MASS up to (A38), (A42) and the gap argument of §6 there, as well as elementary arguments in [INPUTS](INPUTS.md). The transfers from the spacings to the observables reuse [MOTION](MOTION.md) and [PROFILES](PROFILES.md). Their assumptions on bond tails and their spacing lemmas will **not** be used. No simultaneity in \(g\) is asserted for Theorem PA.

## 2. Time scales and matching — **proved**

At integer \(t\), almost surely eventually on both sides of the cut,
\[
       L_t,\ R_t=\exp(t+o(t)).
\]
Here and below an estimate on two quantities applies separately to both. For a lower bound use the union bound \(\lceil e^{(1-\epsilon)t}\rceil e^{-t}\) for an early cut. For the upper bound use \((1-e^{-t})^{\lfloor e^{(1+\epsilon)t}\rfloor}\). Sum on the integers and interpolate by monotonicity. The upper tail also shows that for all large integers \(t\), all components at \(t\) meeting \([-e^{Ct},e^{Ct}]\) have at most \(e^{2t}\) sites, for any fixed \(C\). We may take a countable intersection over enlarged window constants. All applications below need only finitely many enlargements.

Here is a spectral bound in the same windows. Almost surely eventually **all** free intervals with endpoints in the window have level gaps at least \(\exp[-\exp(C' t^k)]\), with \(C'\) depending on \(C\). Apply MASS §6, paragraph before (A47), with \(R=\lceil 4e^{Ct}\rceil\) or the next dyadic. Its failure bound \(C_1\exp(-c_1 t^\chi)\), \(\chi>1\), pays for a union over sites as well. In particular at a join from \(t\) to \(t+1\) the period change, at most \(C_2 e^{2(t+1)}e^{-H_t}\), is much smaller than the new spacing. By INPUTS §3, even with the square root of the dimension in the eigenvector bound, the error of the matched basis is at most \(e^{-cH_t}\) on every such component. The same bound holds for each eigenvalue relative to its product value.

Use an integer hierarchy from 1 with translation-covariant finite rules, matching to the old product by proximity with aligned phases when the norm bound is below a quarter of the new spacing, and otherwise ordering measurably by the data in the component. Let \(\mathcal W_t\) denote conjugation by these product basis matrices, and \(\mathcal W\) its limit. In particular for operators supported on \(I\) in such a window,
\[
 \|(\mathcal W_t^{\pm1}-\mathcal W_D^{\pm1})O\|
             \le C_3|I|\,\|O\|\exp(-cH_t)\quad(D\ge t),             \tag{PA7}
\]
initially for integer endpoints, then also \(D=\infty\). The grouped comparison and inverse-limit proof are those in INPUTS §3. In the resulting coordinates each flip evolves by (N6). For \(F\subset B_t\) the error of its phase ratio at \(t\) relative to any later one is at most \(C_3e^{-cH_t}\) uniformly on the labels, by cancellation of the spectators. The same bound holds for (N7) at the fixed cut by the cancellation of every other old component there. This is a labeling adapted to time estimates. It gives the same physical projection \(E\) as MASS since for each fixed nonempty flip the ratio stays away from 1 by the level bound and the tail error. Its powers therefore average to zero uniformly. Finite sums with continuous coefficients are norm dense, so the norm averages identify \(E\). We use (A48) for existence of positive-overlap labels, without requiring that specific permutation in (PA7).

At a noninteger \(t\) insert the additional join from \(\lfloor t\rfloor\) to \(t\) inside the components at \(\lceil t\rceil\). The same gap estimates hold for all these intervals. Matching agrees in labels on subsequently joining to \(\lceil t\rceil\) because the accumulated eigenvalue error to the product at \(\lfloor t\rfloor\) is much smaller than that product's gap. The latter follows by comparison from the final gap. We use bases at the inserted level with aligned phases to the **earlier** level. Comparison with the final basis in norm through the earlier one costs \(O(e^{-cH_{\lfloor t\rfloor}})\) per group, allowing a smaller \(c\). For eigenvalues the remaining error from \(t\) onward is \(O(e^{-cH_t})\) since all links still absent at \(t\) satisfy that threshold. This distinction avoids any assumption on accumulated eigenvector phases.

Finally on a single side the expected sum of internal heights \(Y_e\) of \(B_t\) divided by \(H_t\) is
\[
      \frac{e^t}{H_t}\int_0^t (e^{v^a}-1)e^{-v}\,dv
                    \le C_a t^{1-a}.                               \tag{PA8}
\]
The equality sums the geometric probabilities of reaching each bond before a cut. On \(v\le t/2\) use \(e^{(t/2)^a}\), and on the rest use \(t^a-v^a\ge a(t/2)^{a-1}(t-v)\). It follows by Markov's inequality that \(\sum_{\rm int}Y_e=o(H_t)\) in probability, and almost surely along \(t_j\). This also applies to the deterministic observation scales \(s\) obtained by rounding \(N\) in the leading laws. We will use (PA8) only **after** proving a spacing bound with explicit dependence on the sum.

## 3. Propagation of a derivative through a chain of pieces — **proved**

For a free interval at simple spectrum, label its roots \(z_p=e^{-i\phi_p}\) locally, and consider the following real quantities or vectors, with derivatives in the physical angles:
\[
 \begin{gathered}
 D_L(p)=\partial_{h_{\rm left}}\phi_p,\quad D_R(p)=\partial_{h_{\rm right}}\phi_p,\quad
 B(p)=\partial_{h_{\rm left}}\partial_{h_{\rm right}}\phi_p,\\
 \nabla \Phi,\qquad
 \Phi=\phi_p+\phi_q-\phi_r-\phi_v,\qquad
                   \{p,q\}\ne\{r,v\}\quad\text{as multisets}.       \tag{PA9}
 \end{gathered}
\]
On a singleton use the second derivative in the one field. The gradient includes **all** fields and internal Ising angles, irrespective of which angles are being varied for interpolation. Say an interval passes at cost \(L\ge1\) if its levels are simple and all pair differences of \(D_L\), all pair differences of \(D_R\), every \(B(p)\), and every displayed gradient have absolute value or maximum norm at least \(e^{-L}\).

Consider a partition into consecutive children with a simple product spectrum at zero joining angles \(x_i\), numbered between children \(i,i+1\). Roots and local choices of phases are analytic nearby, by the simple-root formula. Use labels of the children continued from zero. On \(x_i=0\), also with the other joins varied,
\[
        \partial_{x_i}\phi
                  =D_R(\text{left piece}) D_L(\text{right piece}).  \tag{PA10}
\]
Indeed the right generator is the product of the adjoining \(Z\)'s and the eigenvector factors. Real-angle identities give all the needed Taylor coefficients. Differentiating once at each edge of the path from \(i\) to \(j>i\), and setting all joins to zero, gives
\[
              D_R(p_i)\prod_{i<d<j} B(p_d)\ D_L(p_j).              \tag{PA11}
\]
For instance split at the first edge by (PA10) and differentiate the resulting right factor, commuting its left field derivative through the remaining derivatives. This proves (PA11) by induction. A cut left at zero always makes the phase a sum of phases on its two sides up to a constant multiple of \(2\pi\). Thus any Taylor coefficient involving joining edges from two separated runs, missing an intervening edge, is zero. A coefficient supported on one nonempty run only uses the labels of that run and its endpoints.

On setting \(x_i=z w_i\) with nonzero real \(w_i\), the following first coefficients follow.

* For \(B(p)\) the term of lowest degree uses every edge once and has coefficient \(\prod_d B(p_d)\prod_i w_i\), by differentiating (PA11) at both ends. For \(D_L(p)-D_L(q)\), go from the left to the first differing child \(j\). The coefficient is the product of \(B\)'s strictly before \(j\), the difference of the two \(D_L\)'s on \(j\) and the product of the intervening \(w_i\)'s. Its degree is \(j-1\). Missing any such edge leaves equal labels on the part containing the left endpoint. The right assertion follows by reading the chain from the other end.
* For a quadruple in (PA9), if there is a child on which the two multisets differ, the constant coefficient of the gradient includes that child's gradient in its own coordinates. Otherwise on each child where \(p_d\ne q_d\), color the child by whether \(r_d=p_d\) or \(r_d=q_d\). Both colors occur since the full multisets differ. Write \(m\) for the least distance in child indices between opposite colors. Every term of positive degree in \(\Phi\) has to reach both colors to survive the subtraction, since otherwise the two multisets on its run agree. At degree \(m\) only shortest opposite-color paths occur. Their interiors have \(p_d=q_d\), and their edge sets are disjoint, since each connects consecutive differing children. By (PA11) each such term, up to sign, is
\[
       (D_R(p_i)-D_R(q_i))\prod_{i<d<j}B(p_d)
            (D_L(p_j)-D_L(q_j))\prod_{i\le d<j} x_d .              \tag{PA12}
\]
For the gradient take the partial derivative in **one joining angle of this path before** substituting \(x_i=z w_i\). Its coefficient of degree \(m-1\) is exactly this one product with that edge omitted and all remaining \(x\)'s replaced by \(w\)'s. There is no cancellation between tied paths. No gradient coordinate has any term of lower degree, including field and internal bond derivatives, since the preceding identities hold on a neighborhood of the child angles.

In particular, with child costs at most \(L\), \(n\) sites, and \(\min|w_i|\ge e^{-H-C}\), each indicated leading scalar or vector has magnitude or maximum norm at least \(e^{-C' n(1+H+L)}\). For the vector we can use the scalar \(\sum_\mu(\partial_\mu\Phi)^2\), **without conjugation** in analytic continuation. At real zero the leading coefficient is a sum of real squares. This observation will allow symmetric tests without choosing a common direction of differentiation.

## 4. Endpoint and transition tests below the observation scale — **proved**

Choose once and for all
\[
              1<r<r_2<r_3<r_4<r_5<a,\qquad k<r_2 .
\]
For **integer** \(t\) large put \(T=\lceil t^{r_2/a}\rceil,\ H=H_T\), so \(\log H=t^{r_2}(1+o(1))\). In any fixed window \([-e^{Ct},e^{Ct}]\), almost surely eventually,
\[
 \text{every interval with all internal }Y_e<H
                       \text{ passes at cost }\exp(t^{r_4}).        \tag{PA13}
\]
All intervals in this section are free. The window can be increased as in §2.

### 4.1. Cleared tests and a witness at short lengths

Write \(P\) for a monic polynomial with a simple root \(z_p\), depending analytically on angles. It will be either the whole characteristic polynomial or a monic factor for a cluster. Use \(b=P_z(z_p)\), and subscripts for partial derivatives at fixed spectral variable. For any angle indices \(\mu,\nu\),
\[
  z_\mu=-P_\mu/b,\quad
  z_{\mu\nu}=-(P_{\mu\nu}+P_{z\mu} z_\nu+P_{z\nu} z_\mu+
                      P_{zz}z_\mu z_\nu)/b,\quad
  \phi_{\mu\nu}=i(z_{\mu\nu}/z_p-z_\mu z_\nu/z_p^2).
\]
The root index is suppressed on the derivatives. Thus multiplying a first phase derivative by \(z_p b\), or a second by \(z_p^2 b^3\), gives a polynomial in the root, coefficients and their derivatives. In a difference or signed sum of first derivatives clear by the product of the first denominators over **all occurrences**, including repetitions. Squaring before summing over the coordinates clears the sum of squares, with denominator the square of that product.

On a collection of roots use the following symmetric products, with a common choice of factor polynomial for each root in a given cluster.

* For each endpoint multiply the squared cleared differences over distinct pairs.
* Multiply the cleared mixed derivative over all roots.
* Over all ordered quadruples in (PA9) multiply the sums of squares of the cleared gradient entries.

The resulting expressions are separately symmetric within each cluster. The products have at most \(C_1 q^4\) factors for \(q\) roots in total, including the individual squares in this count up to a constant. Their polynomial dependence on the roots therefore descends to the monic coefficients using the elementary symmetric reduction in INPUTS §1. For the full polynomial at length \(n\), every expression is Laurent in the field and bond phases, with maximum absolute powers \(\le e^{C_2 n}\). Indeed each coefficient of index \(l\) or its angle derivatives has absolute powers \(\le l\). Counting roots with weight one and coefficients with weight their index, each cleared factor has weight at most a constant times \(2^n\) by the displayed formulas. The bound follows even with \(q=2^n\). On physical angles the logarithmic upper bound on each product is \(e^{C_3 n}\) from \(|z_p|=1\) and the principal-minor sums and their first two derivatives. In detail there are at most \(2^{2^n}\) minors per coefficient, each of modulus at most one, and each angle derivative costs at most \(2^n\) since the entire column phase is on the right. If one test quantity is \(<e^{-S}\), its corresponding product has log modulus at most \(e^{C_3 n}-S\), by bounding that cleared factor by its denominators times the test (or its square). Constants absorb the coordinate count \(2n-1\).

For fixed \(g\) there is a real witness with all tests passed and level separation at least \(\eta_n=\exp[-\exp(C_g n)]\), meaning the cost may be taken \(\exp(C_g n)\). Here the witness concerns Laurent coefficients, so its angles need not be sampled. On one site use the positive lower bounds on \(w',w''\) of MOTION §3.1, with \(h\) in \([.3,.45]\). Any nontrivial signed multiset difference there has gradient of magnitude at least \(2w'\). Suppose an old witness has bound \(\eta\le1/2\), reduced by a constant if needed. Append another such site. At joining angle zero choose its field so that the product spacing exceeds \(\Delta=\min(\eta/2,c_g 16^{-n})\) for old length \(n\). Each new comparison with differing last sign excludes length at most \(C_g\Delta\) by the derivative of \(2w\) and its bounded range. There are at most \(4^{n+1}\) comparisons, and same-sign comparisons already have spacing at least \(\eta\).

At the product, every gradient test has constant coefficient of maximum norm at least \(c'_g\eta\), by the two-child version of §3, which includes the new bond derivative. The endpoint tests have degree zero or one at leading order, with coefficients at least \(c'_g\eta^2\) in modulus by the same formulas. To bound the remainders one may vary the joining angle and any two of the other angles in complex disks of radii \(c\Delta\). The operator perturbation is \(<\Delta/8\) by the exponential series and small absolute \(c\). The resolvent on circles of radius \(\Delta/3\) stays invertible by the normal product bound, leaving one simple root each. The phase changes using the local logarithm are bounded by \(C\Delta\). Cauchy's formula on smaller disks bounds first through fourth derivatives by \(C\Delta^{-3}\), also for repetitions. Taking a positive joining angle \(c''_g\Delta^6\) with sufficiently small constant preserves at least half of the lower bounds for the leading terms evaluated at this angle, including the chosen coordinate of each gradient. It preserves spacing at least \(\Delta/2\). A common new lower bound \(c'''_g\Delta^8\) thus suffices. The recurrence for its negative logarithm has a fixed multiplier and an \(O_g(n+1)\) additive term, bounded by \(\exp(C_g n)\) after increasing \(C_g\). This proves the witness claim.

At the witness all \(|b|\) are at least \(\eta_n^{2^n-1}\), so every symmetric product above has a coefficient of magnitude at least \(\exp[-\exp(C'_g n)]\). Use the value there and divide by the number of Laurent monomials, at most \(\exp(O(n^2))\). For \(n\le t^r\), condition on all heights, testing only intervals with \(Y_e<H\) internally. The independent angle densities are bounded by \(C_\lambda e^H\), since this holds for each conditional \(J\). The density constant enters (W11) **linearly** by its successive one-variable proof. Take \(S=\exp(t^{r_3})\). The preceding estimates and (W11) give failure probability at most
\[
        C_\lambda \exp\{H+C_g n - S\exp(-C_g' n)\}
\]
for large \(t\), increasing the constants as needed. The subtracted term dominates \(H\) and the log of the interval count, since \(r,r_2<r_3\). The sum over all windows and lengths at the stated fixed window constant and all large \(t\) converges. This proves (PA13) with \(r_3\) at these short lengths.

### 4.2. Intermediate partitions and the number of unresolved levels

For \(n>t^r\) choose
\[
             1/r<\alpha_0<\alpha<\alpha'<1,\qquad
                         (\alpha')^k<\gamma<1.
\]
Use the windows of MASS §3.1 with \(m=\lfloor n^\alpha\rfloor\) and \(y=\exp(\gamma F_n)\), \(F_n=10(\log(n+2))^k\), cutting at selected \(Y_e\ge y\). The bound (A39) uses only \(k\delta<1\) and these size choices. It costs at most \(e^{-2n^{\alpha_0}}\). Child lengths are in \([m/2,2m]\), with \(\log(m_i+2)\le\alpha'\log(n+2)\). The exceptions are summable after paying \(e^{O(t)}\) intervals. As in (A42), the product is simple and the velocity-to-spacing bound there fails with probability at most \(C_1^n e^{-n^2}\), another summable expense.

A separate estimate is needed because a demand that **all** short children pass (A32) at their own scale would not give a useful union bound. Instead use \(D_i=A_i+C_* K_i\) from (A36) of MASS with its original fixed parameters, independently of the new partition exponents. Almost surely eventually at every one of these partitions,
\[
                          \sum_i D_i\le t^k .                      \tag{PA14}
\]
Indeed if the sum exceeds \(t^k\), take the nonempty list of children with positive \(D_i\), recording \(s_i=\lfloor D_i\rfloor\ge1\). We may take \(C_*\log 2\ge2\) in MASS. Then \(\sum s_i\ge t^k/2\). Sum over **deterministic** disjoint intervals with the allowed lengths and all such integer labels, without any partition conditioning. For each list independence and (A38) cost at least
\[
     c j(\log n)^\chi+
        \sum_i s_i^\theta/(\log(n+2))^{B_0}
\]
in negative log probability, where \(j\) is the list size. Half the second term is at least \(c' t^{k\theta-B_0}=c't^\chi\) by concavity and \(\log(n+2)\le C't\). Summing the remainder over positive integers costs at most \((C''(1+\log(n+2))^{B_0/\theta})^j\) by integral comparison. There are at most \(n^{2j}\) interval choices. The first term pays for these and the sum over \(j\) since \(\chi>1\). This proves (PA14) with summable failures in the whole window.

On the successes, (A42) gives product level separation \(\ge e^{-L_0}\), \(L_0=\exp(C_4 t^k)\), because the minimum product field velocity difference is at least \(\exp[-\exp(\max_i F_{m_i}+\max_i A_i)]\). The cost \(2n^2\) in the log spacing and \(y\) are smaller than \(L_0\) for a sufficiently large constant \(C_4\). Group product eigenvalues by adjacency at distance \(e^{-y/2}\). Each cluster has field velocity diameter at most \(e^{n^2}\sqrt{2^n e^{-y/2}}\) by (A42), smaller than every child threshold \(\tau_{m_i}\) by the choice of \(\gamma\). Thus its size is at most \(\exp(\sum_i K_i)\le \exp(t^k)\). The spacing estimate alone does not imply a simple continuation on the whole radial disk.

### 4.3. Passing the endpoint and gradient tests through these clusters

Suppose all internal \(Y_e<H\). Keep the partition, product and child data fixed, integrating only over the selected multipliers as in MASS §4. In particular these data do not use any of the selected multipliers. Put \(u=(z,zv_2,\ldots,zv_d)\) on the \(d\) selected bonds with \(1/2\le v_i\le2,\ v_1=1,\ 1\le z\le2\). The cost of Jacobian and ratio integrations is \(\le C^n\). The joining angles are \(z w_i\) with \(w_i=\lambda v_i e^{-Y_i}\). For \(|z|\le 20\) and complex changes of at most two physical angles by amounts of modulus \(\le 2e^{-y}\) each, the matrix stays within \(C n e^{-y}\) of the product. This is also true for independent variations of the **joining** angles, added after the substitution. Thus the cluster polynomials are holomorphic by exactly the contours of MASS §4.1. Their coefficients and their physical angle derivatives through second order have magnitude at most \(C\,3^q e^{2y}\) for a collection of total size \(q\), by Cauchy's formula. The assertion allows coinciding indices.

For each union of at most four clusters, use the three types of symmetric products in §4.1 on these roots with each denominator from its own cluster. If there are no factors take the empty product as one. All are holomorphic even through collisions, by separate symmetry. Here \(q\le4\exp(t^k)\). Let \(L\ge1\) be the maximum child test cost, taking the smallest cost at least one for each. Except on the preceding failures we may restrict in the one-step estimate to
\[
                         L\le\exp(t^{r_4}).
\]
This restriction involves only the child data. Finiteness at every length also follows from the full witness, absolute continuity and (W11), before any quantitative estimates.

Write \(f\) for any one of the products. A common bound for its log modulus at \(|z|\le20\), and for the negative log modulus of its first nonzero Taylor coefficient at zero, is
\[
             A=C_5 n^2(q+1)^6(1+L_0+H+L).                          \tag{PA15}
\]
For the upper bound, roots have modulus \(\le2\), and the cleared formulas of §4.1 and the Cauchy bounds cost \(C(q+y+\log(n+1))\) in the logarithm of each factor. At a real simple point with any corresponding test \(<e^{-S}\), the upper bound becomes \(A-S\) by the clearing argument. For the lower bound at zero use simplicity there, \(|P_z(z_p)|\ge e^{-qL_0}\), and §3 with \(|w_i|\ge(\lambda/2)e^{-H}\). Each leading factor costs at most \(C_\lambda(qL_0+n(1+H+L))\) in negative log, with the bound on the sum of squares supplied at the end of §3. The product uses \(\le C(q+1)^4\) factors, which proves (PA15).

Divide \(f\) by \(z^j\), where \(j\) is the first nonvanishing order. This does not increase the disk supremum, by applying the maximum principle on the outer circle, or the value in modulus on \([1,2]\). The new value at zero has log modulus at least \(-A\). Using the disk estimate in INPUTS §3 with requested test cost \(S=t^{P} n^5 A\) for any fixed \(P>r_4+2\), the length of the failure set in \([1,2]\) is at most \(C A e^{-c t^P n^5}\). Indeed \(S-A\ge S/2\) eventually. Real multiple levels are null since the product at zero is simple. Choose \(q\)'s upper bound in \(A\) for all tests. Then \(\log A=O(t^{r_4})\). There are \(e^{O(n)}\) cluster choices and the same upper bound on the volume cost. The resulting failures are summable over all intervals and \(t\). This argument bounds the event that the actual parent fails the stated estimate **and** the child inputs hold. It never conditions on the simultaneous success of tests on other intervals.

Finally the one-step cost is at most
\[
              \exp(C_6 t^k)\big(1+H+\max_i L_i\big),
\]
where \(L_i\) are the actual child costs. By the contraction \(\log(m_i+2)\le\alpha'\log(n+2)\), the maximum number of steps to lengths at most \(t^r\) is \(O(\log t)\). Induction starting there gives log cost at most \(t^{r_3}+O(t^k\log t)+O(1)<t^{r_4}\) eventually. Here \(H=o(\exp(t^{r_3}))\). This verifies the input restriction at every step and proves (PA13).

## 5. Separating every ordered transition — **proved**

Use integer \(t\), \(T,H\) as in §4. In the same window, take every deterministic interval \(I\) of length \(n\) with all internal \(\zeta_e\le t+1\). Put
\[
             A_I=C_7\sum_{e\ {\rm internal}}Y_e+\exp(t^{r_5}).
\]
We claim that almost surely eventually, for every such interval, the entries in
\[
                  1,\qquad z_p/z_q\quad(p\ne q)
\]
are mutually separated by at least
\[
                              \rho_I=e^{-20A_I}.                    \tag{PA16}
\]
All entries use the actual free period on the interval. This estimate is stronger for the application here than a spacing bound with a large multiple of \(n\sum Y_e\) in the exponent. That multiple could be too large in (PA8).

### 5.1. A large complex disk

Split \(I\) at **all** internal \(Y_e\ge H\). The children pass (PA13). The product has spacing at least \(\exp[-\exp(C_8 t^k)]\) eventually. In fact its distance to the actual step is at most \(2 n e^{-H}\), negligible compared with the spacing in §2. Apply the two-sided normal spectrum comparison of INPUTS §3. Thus failure of this product gap test is summably rare. The test itself is independent of the selected multipliers conditional on all heights and the unselected data. Only this test and child tests are used as conditions for the radial argument.

If there are no joins, the gradient lower bound below follows directly from (PA13). Otherwise use the same radial coordinates as in §4.3, now with \(|z|\le R=\exp(H/4)\). The matrix stays within \(C n e^{-3H/4}\) of the product, and a complex variation by \(e^{-H/2}\) in one physical angle still keeps the perturbation far below the product gap. Circles of radius one third of this gap about the product levels give holomorphic **individual** roots. Their local phase variations have bounded modulus, so their physical first derivatives have modulus at most \(C e^{H/2}\) by Cauchy. These are derivatives in the full physical variables as in (PA9).

Fix a nontrivial quadruple of the product labels. Let \(f(z)=\sum_\mu(\partial_\mu\Phi)^2\). It is holomorphic with \(\log |f|\le 2H\) on this disk for all large \(t\). Its first nonvanishing coefficient has negative log modulus at most \(A_I\) for a large absolute \(C_7\), allowing the onset to depend on \(\lambda,g\). Indeed for nonzero child marginal use just that child's cost. Otherwise (PA12) after one derivative uses each edge at most once, so the negative logarithm for the selected coordinate is at most
\[
       \sum_{\rm internal}Y_e+C_\lambda n+
                                      2 n\exp(t^{r_4}).
\]
For the scalar sum of squares double this estimate. The last two terms even after doubling are \(o(\exp(t^{r_5}))\) since \(n\le e^{O(t)}\). There are no products over all the roots at this step.

Divide by \(z^j\) at the first nonzero order, and by \(e^{2H}\). The resulting function \(F\) has modulus at most one on the disk, and \(\log |F(0)|\ge-2A_I\) eventually. The following modification of the disk estimate is useful. If there are \(d\) zeros in \(|z|\le5\), counted with multiplicity, then
\[
            d\log(R/10)\le 2A_I.
\]
For example, divide out those zeros by the factors of INPUTS §3 with disk radius \(R/2\) in place of 7 and evaluate at zero. The quotient stays bounded by one. Now divide the original \(F\) by the corresponding factors at radius 7 instead. The quotient has log modulus at least \(-5A_I\) in radius 2, by the harmonic function bound there with central value at least \(-2A_I\) and multiplier \(7/3\). If \(|F(z)|<e^{-10A_I}\) for \(1\le z\le2\), there must be a zero within \(9\exp(-5A_I/d)\), and \(d>0\). Thus the exceptional length is at most \(C A_I e^{-cH}\). The gain comes from the radius in the **count of zeros**. In particular we can use \(10A_I\) without an extra volume factor.

If at the physical real point \(\|\nabla\Phi\|_\infty<e^{-10A_I}\) then \(|F(z)|<e^{-10A_I}\), by \(2n-1\) coordinates. The Jacobian, ratio volume and quadruple count cost \(e^{O(n)}\) jointly. Also \(\log A_I=O((t+1)^a+t)\), since all interior marks are bounded by \(t+1\) in \(\zeta\). As \(H=\exp(t^{r_2}(1+o(1)))-1\) dominates \(e^{Ct}\) for every fixed \(C\), the exceptions are summable even with the interval choices. This proves the simultaneous gradient bound.

### 5.2. From derivatives to angle differences

For a fixed interval condition only on its heights. Put \(D=2^n\) and use a single angle \(x\), either a field or a bond. Its density is bounded by \(C_\lambda\exp(\max_{\rm int} Y_e)\), with empty maximum taken as zero. For almost every section levels are simple outside finitely many points by INPUTS §1, absolute continuity and the Laurent discriminant. For a generic target \(v\) on the circle the polynomial in the phase of \(x\)
\[
              \prod_{p,q,r,d}(z_p z_q-v z_r z_d)
\]
is nonzero, as seen by taking one value of \(x\). It has absolute powers at most \(2D^4\) by symmetric reduction, since \(x\) multiplies columns by phases with powers \(\pm1\). Over a bounded angular interval there are therefore at most \(C D^8\) hits with all quadruple multiplicities. Apply the change of variables of INPUTS §2 with the indicator of \(|1-v|<\rho_I\). The expected number of factors testing in that arc and having \(|\partial_x\Phi|\ge e^{-10A_I}\) is at most
\[
              C_\lambda D^8 e^{\max_{\rm int} Y_e}
                              e^{10A_I}\rho_I .
\]
The arc length is at most an absolute constant times \(\rho_I\). All thresholds in this integration are fixed by the heights. Sum over angles and intervals. With \(C_7\) as above this is summable since \(A_I\ge\exp(t^{r_5})\). Distinct entries of the list in (PA16) differing by less than \(\rho_I\) would give precisely such a nontrivial quadruple unless the gradient bound failed. The comparison with 1 follows by padding both sides of a level comparison by the same root. This proves (PA16).

In particular, on the actual central \(B_u\) for **any real** \(u\in[t,t+1]\), this bound applies almost surely eventually, by the length bounds and simultaneous interval tests. On \(u=t_j\) we have
\[
            -\log\rho_{B_u}=o(H_u)                                 \tag{PA17}
\]
almost surely by (PA8). At general deterministic real \(u\to\infty\) this last little-oh holds in probability, also almost surely on the rounded observation subsequence of §1. The exponent \(r_5<a\) is essential here.

## 6. Spectral type, dephasing and propagation — **proved**

In the sign representation (N6) the limiting phase of every nonempty finite flip is a continuous injection of \(\Omega=\{\pm1\}^{\mathbb Z}\) into the circle. Images for different nonempty flips are disjoint and avoid 1. Indeed two different ordered transitions restrict to different ones on \(B_{t_j}\) eventually, and the phase errors in §2 are smaller than \(\rho_{B_{t_j}}/4\) by (PA17). This argument holds simultaneously for all labels. Each image has a cover by \(\le4^{n_{t_j}}\) arcs of length \(C e^{-cH_{t_j}}\). Their summed powers tend to zero at every positive exponent. The product sign measure has no atoms. As in MOTION §4, the trace Hilbert space splits orthogonally into \(X_F L^2(\Omega,\nu)\) over finite \(F\), by density of the finite matrix units. Each multiplication map on the nonempty summands transports by its continuous injection to a scalar \(L^2\) representation on the image. Positive summable weights on the disjoint images yield a single scalar representation. This proves the claimed spectral type and simplicity.

For arbitrary large \(N\), take \(t=t_j\) last at most \(s\), and \(D=t_{j+2}\). Then
\[
 t,D=(1+o(1))s,\quad
 \log N\ge H_t,\quad H_D/\log N\to\infty,\quad
                  N\rho_{B_t}\ge\exp((\log N)/2)                   \tag{PA18}
\]
eventually almost surely. The third assertion uses \(t_{j+2}-t_{j+1}\ge1\) eventually and \(a>1\). In particular the last quantity beats every fixed power of \(2^{n_D}\).

Normalize \(O\) to a contraction and let \(A_t=\mathcal W_t^{-1}O\). It is supported in \(B_t\) eventually and differs from \(A\) by \(O_O(e^{-cH_t})\) in norm. The centered correlation is that of \(A-\mathcal D A\) in label coordinates. Replacing \(A\) there by \(A_t\) costs \(O_O(e^{-cH_t})\) uniformly at every time. As in the argument of (N13), the new correlation is a moment of a positive measure with groups of masses \(|(A_t)_{pq}|^2/2^{n_t}\), \(p\ne q\), supported within \(C e^{-cH_t}\) of the corresponding ratios. The mass sum is at most one. Cross terms of distinct groups cost at most \(4/(N\rho_{B_t})\) in the squared mean by the geometric sum, while the sum of squared group masses is at most \(2^{-n_t}\). This gives the upper bound for (PA1). For the lower bound do this approximation at \(D\). Groups there have diameter \(o(1/N)\) and total mass bounded below for \(O\ne EO\). Expansion of the nonnegative triangular kernel in (N13) gives a one-sided mean square at least one quarter the sum of squared masses, eventually. This is \(\ge c_O 2^{-2 n_D}\) by Cauchy–Schwarz. The approximation errors are negligible. This proves (PA1).

For a state, the argument of (N15) applies on \(B_t\). Each matrix unit times a continuous exterior diagonal function of norm at most one has expectation of modulus at most \(\sqrt{P_pP_q}\) in label coordinates, by state Cauchy–Schwarz with the two label projections. Here \(P\) is the restriction to sign cylinders. The resulting moment measures have these bounds in total variation, by taking arbitrary phases on a finite partition into cylinders and using uniform approximation. Including the matrix coefficients of \(A_t\) bounds the sum of squared variations by \(\max P_p\) by column norms, and the sum of variations by \(2^{n_t}\). Thus the mean square costs at most
\[
       \max_{p}P_p+\frac{4\cdot 4^{n_t}}{N\rho_{B_t}}
                                      +O_O(e^{-cH_t}).             \tag{PA19}
\]
For nonatomic restriction the first term tends to zero by compactness and nesting, proving also the assertion for quasi-local operators by approximation. The uniform bound for finite dependence follows in §7.

For (PA3) center at \(i\). In the early range take the first \(t_j\ge(1-\epsilon/2)\log r\). Its component is shorter than \(r\) eventually, and deleting one intervening cut costs \(\le C N e^{-H_{t_j}}=o(1)\) in the commutator by telescoping. In the late range use the first \(u=t_j\ge(1+\epsilon/2)\log r\). Then \(B_u\) contains both sites with growing collars of radius \(r/4\), \(s>u\) eventually, and (PA17) applies. At a smaller integer scale \(v\sim c_0\log r\), \(0<c_0<1/3\), both components have length \(\le e^{2v}=o(r)\) by the enlarged-window bound of §2. They are disjoint. Replace the spins in label coordinates by \(A'=\mathcal W_v^{-1}Z_i,\ B'=\mathcal W_v^{-1}Z_j\) with \(o(1)\) error by (PA7). For flips \(F,G\) on the respective supports the commutator coefficient on \(F\cup G\) is the product of their input coefficients times \(D_F(x^G)^l-D_F(x)^l\), using (N6). The squared tracial norm sums the absolute squares, since every pair has a distinct union. If either flip is empty the term vanishes. Otherwise the two phases differ by at least \(\rho_{B_u}/2\), using (PA16) and §2, so the time average of the squared bracket is \(2+O(1/(N\rho_{B_u}))\). The weights factor on disjoint supports, giving \(2(1-\|\mathcal D A'\|_2^2)(1-\|\mathcal D B'\|_2^2)+o(1)\). Apply (PA7) and (N14) to obtain (PA3).

### 6.1. The observation component

For \(u=s\), (PA17) holds in the modes specified for the leading laws. Also with probability tending to one, the two exterior bonds satisfy \(Y_e\ge 4\log N\). Indeed the first \(\zeta\) at or above \(s\) has conditional excess with rate-one exponential law, by independence and summing over the location. The additional length \((\log(1+4\log N))^\delta-s\) is \(O(s^{1-a})\) by differentiation. The exceptions are summable along the specified subsequence. Deleting just those two bonds costs \(O(N^{-3})\) through \(N\) periods, uniformly in the external physical boundaries, in vector norm and on norm-one observables. Write \(d=2^{n_s}\). This and the basis error \(C n_s e^{-cH_{\lfloor s\rfloor}}\) are smaller than any fixed inverse power of \(d\). We use the first error on long evolution and the second on operators and projections, never multiplying the second by \(N\).

On the isolated component put \(A_s=\mathcal W_s^{-1}O\). Its centered correlation with its own diagonal projection subtracted has the finite expansion with frequencies \(z_q/z_p\) and weights \(|(A_s)_{pq}|^2/d\), \(p\ne q\). The projection term agrees with the infinite one to the required accuracy by §2. Distinct frequencies in the squared mean cost at most \(2/(N\rho_{B_s})\), negligible even after multiplication by \(d\). The remaining term after that multiplication is
\[
                d^{-1}\sum_{p\ne q}|(A_s)_{pq}|^4.
\]
In the flip expansion this is exactly the sum of the integrated fourth powers off the diagonal. This functional on contractions changes by at most four times the tracial Hilbert norm of the change, by factoring the difference, bounding each coefficient in modulus by one and applying Cauchy–Schwarz as in PROFILES §4.1. This proves (PA4). For (PA5) use deletion to control **all** exterior sites and the late-range coefficient calculation above for the interior ones, now with spacing on \(B_s\) and approximation scale \(v\sim\epsilon s/4\). The two components lie inside \(B_s\), are disjoint by the simultaneous length bound, and the errors are uniform by the enlarged window in (PA7). Use (N14) for the denominator. This proves (PA5).

## 7. Label probabilities and entanglement — **proved**

### 7.1. Entropy of initial label measurements

For a prefix of \(u\) sites starting at the cut in either direction, let \(P_u^{(v)}\) be the probabilities of those labels in the initial state using \(\mathcal W_v\), i.e. the measured state is \(\omega\circ\mathcal W_v\). Use integer \(v\), including the infinite limit. We first show for each fixed dependence range \(d_0\), uniformly in such initial states, that for almost every sample, all sufficiently large \(u\) and sufficiently large \(v\),
\[
                  \max_i P_u^{(v)}(i)\le e^{-c_{d_0} u}.            \tag{PA20}
\]
Use the variation estimate (O13) in PROFILES §5.1 for the classical Rényi entropies \(H_q\) of the measured labels, \(1/2\le q\le\infty\). In a join \(w\) to \(w+1\) call a site bad if its new component exceeds \(L=\lceil e^{2(w+1)}\rceil\) or has gap below the bound at size \(L\) in MASS §6. This indicator has probability at most \(C e^{-c w^\chi}\) and is determined within radius \(2L+2\) by a stopped component search, using the single-site length tail and the all-length spacing estimate. On the good components the basis correction has norm distance from identity \(\le e^{-c H_w}\). Applying (O13) to the adjoint of each new correction charges the following cost per measured site:
\[
              b_w(x)=(\log 2){\bf1}_{\rm bad}(x)
                                   +C 4^L e^{-c' H_w}.             \tag{PA21}
\]
On a bad component use only the coarse bound in (O13). The charge controls the absolute entropy difference for arbitrary states, even when only part of each component is measured.

For any fixed large integer \(v_0\), the spatial average over either prefix of \(\sum_{w\ge v_0}b_w(x)\) tends almost surely to
\[
                    e_{v_0}=\sum_{w\ge v_0}\mathbb E b_w(0)
                                    \le C e^{-c' v_0^\chi}.
\]
Here are details adapting the argument of (O15). Truncate the sum at \(\lfloor(\log u)/5\rfloor\). The mean of these averages tends to the stated value. The variance is \(O((1+\log u)^2 u^{2/5-1})\) by the bound on the range of dependence. For larger \(w\) the probability of a bad site anywhere in this prefix at any such scale is \(\le C u e^{-c''(\log u)^\chi}\), summable in \(u\). The deterministic tail tends to zero. Apply Chebyshev at \(u=j^4\), then interpolate the nonnegative untruncated prefix sums since consecutive lengths have ratio tending to one. This proves the assertion, and upper bounds the change per site through **any** later integer scale by \(e_{v_0}+o(1)\), since the charges are nonnegative. Continuity at finite prefix length and (PA7) include the infinite basis.

For (PA20), take separated intervals of length \(l=d_0+2\), after rounding \(d_0\) up, on the fixed grid of MOTION §5.2. At the fixed large scale \(v_0\) require isolation at the two exterior bonds and the interior event in (N16). Its existence proof §5.1 there applies unchanged because the present bond law has positive probability in every sufficiently small positive open bond interval, where one can restrict to bounded heights. The independent tests therefore have probability \(c_l' e^{-2v_0}\) with \(c_l'>0\) fixed. By the variance argument at \(u=j^4\) the successes have density bounded below by \(c_l'' e^{-2v_0}\) on both prefixes almost surely. Each success is a full component. Each of its eigenvectors has endpoint covariance bounded away from zero, while a state of this dependence range has zero covariance there. The overlap bound \(1-c_l^2/36\) of MOTION §5.1 and factorization on separated tests give a min-entropy per site \(\ge c_l'''e^{-2v_0}\) at that scale for all large \(u\). Choose \(v_0\) so large that \(e_{v_0}\) is smaller than half this bound, using \(\chi>1\). This proves (PA20). In particular (PA19) gives the finite-dependence assertion of §1.

For a fixed periodic pure product input of period \(f\), at fixed integer \(v\) use the rates (O16) with components at \(\zeta\)-scale \(v\). Explicitly, for \(P_B\) the probabilities of the product state in the component eigenbasis, put
\[
   h_{q,v}=\frac1f\sum_{x=1}^f
            \mathbb E\left[\frac{H_q(P_{B_v(x)})}{|B_v(x)|}\right],
       \qquad h_q=\lim_{v\to\infty}h_{q,v},                        \tag{PA22}
\]
where \(B_v(x)\) contains \(x\). At fixed \(v\) the prefix entropy per site tends to \(h_{q,v}\). Indeed these bounded scores add up to the measured entropy apart from the two end components, whose lengths are \(o(u)\) almost surely by the fixed-scale exponential length tail. Truncate the component tests to radius \(\sqrt u\) with error probability summable even after a union over sites. This gives mean variance \(O_v(1/\sqrt u)\) as in PROFILES §5.3, hence the prefix limit by the same subsequence argument. Expected scores are periodic. The convergence is uniform on \(1/2\le q\le\infty\) by monotonicity, a countable dense set, continuity of the expectation at fixed \(v\) and a finite mesh in \(1/q\). The charges prove uniform Cauchy convergence of these rates and the limit for every sequence of growing prefix lengths and growing integer scales. Positivity follows by (PA20), and continuity follows by the uniform limit. For a real observation scale \(s\), the extra matching gate on \(B_s\) at the end of §2 costs at most \(C4^{n_s}e^{-cH_{\lfloor s\rfloor}}\) for either half by (O13), negligible. Thus the left and right marginal entropies in the finite basis at \(s\) divided by \(L_s,R_s\) respectively converge uniformly to \(h_q\).

### 7.2. The almost sure entropy exponents

Use \(t,D\) of (PA18). The stabilized Schmidt probabilities and the bound on rank \(2^l\) at time \(l\) are justified directly by the gate argument of MOTION §6.1. Deleting the two exterior bonds of \(B_D\) costs at most \(C N e^{-H_D}\) in vector norm through the observation window, in arbitrarily large finite volumes. Therefore (N20) gives \(S_1(l)\le n_D\log2+o(1)\), uniformly. Indeed the squared vector error times \(N\) tends to zero.

In the isolated \(B_D\), write the initial vector in the eigenbasis as a coefficient matrix \(M_{\ell v}\) across the fixed cut. Its evolved label coefficients are \(M_{\ell v}z(\ell,v)^l\). Expand purity as in (N21). The absolute coefficients sum to at most one by Cauchy–Schwarz on rows. Where the two row indices agree on the left portion of \(B_t\), their sum is bounded by the sum of squares of the corresponding marginal masses there. This is at most \(e^{-c L_t}\) by (PA20) at scale \(D\). The same argument for agreement of the column indices on the right costs \(e^{-c R_t}\). In the rest the ratio (N7) differs from 1 by at least \(\rho_{B_t}/2\), by (PA16), (PA17) and cancellation at later joins. Thus the time average of label purity is at most
\[
                    2e^{-c m_t}+4/(N\rho_{B_t}).                   \tag{PA23}
\]
The inverse change to physical coordinates increases this by at most a finite sample factor. In fact in the product bound of MOTION §6.3 at most one correction crosses the split per join, of cost \(\le1+4^{\lceil e^{2(w+1)}\rceil}e^{-cH_w}\) eventually by §2. The product converges and the earlier corrections have finite cost. This works also for the adjoint. Inserting a real last scale costs a bounded factor by the same estimates. The full vector purity differs from the isolated physical purity by at most \(4 C N e^{-H_D}\), since the fourth Schatten norm changes by at most the vector error, and the exteriors evolve separately. A largest Schmidt probability above \(\exp[-e^{(1-\epsilon)s}]\) forces purity above its square. Apply Markov's inequality to (PA23) with \(m_t=e^{s+o(s)}\) to obtain (PA2). For natural density use \(\sqrt N\le l<N\), where \((\log\log l)^\delta/s\to1\) uniformly, and sandwich every \(S_q\) between the extreme orders.

### 7.3. The leading law through order two

Use the good events and the isolated \(B_s\) of §6.1. In the notation of PROFILES §6 apply its (O19) at **\(k=2\) only**. This use requires just (PA16), since the difference of two distinct degree-two products has the same modulus as the chord difference of distinct ordered transitions or of a transition and 1. For clarity, the time-mean fourth power of the Schatten norm of the evolved label coefficient matrix is at most the sum of the squared row masses and the squared column masses, plus \(2d^2/(N\rho_{B_s})\), by expanding rectangles. For a rectangular submatrix of pre-evolution squared mass \(w\) and maximum row or column mass \(u\) this is at most \(2wu+2d^2/(N\rho_{B_s})\). This is the only phase estimate required in the rest of the argument.

Here are the remaining transfer details, with \(P_L,P_R\) the marginal probabilities. For each fixed \(1<q<2\) use the grouping of (O20) by dyadic marginal sizes down to \(2^{-4n_s}\). For a piece with larger dyadic upper endpoint \(u\) and mass \(w\), interpolate powers one and two of the squared singular values by Hölder, then use concavity of power \(q-1\) in time. The expected sum of their \(q\)-th powers is at most \(2wu^{q-1}+(2d^2/(N\rho_{B_s}))^{q-1}\). At each retained entry the larger endpoint is at most twice the larger actual marginal. Summing the first terms thus costs at most a fixed multiple of
\[
                   H_q^*=\max(\sum P_L^q,\sum P_R^q).
\]
The discarded mass is at most \(2d\,2^{-4n_s}\), with its \(q\)-th power negligible compared with \(H_q^*\ge d^{1-q}\). The Schatten triangle inequality, proved in PROFILES §6.2, loses at most a fixed power of \(n_s\) when putting the pieces together. The other error beats any inverse power of \(d\) by (PA17). At \(q=2\) the rectangle estimate suffices directly. Conversely at each time the sum of \(q\)-th powers of squared singular values is at least \(H_q^*\), by convexity on the diagonal of either reduced density matrix. Markov's inequality gives entropy within \(O_q(\log(n_s+1))\) of the smaller marginal entropy in time probability. Undoing the basis costs \(O_q(1)\) by the two product bounds in §7.2 for Schatten norm \(2q\), and the \(O(N^{-3})\) exterior error is negligible relative to the norm of a unit vector of Schmidt rank at most \(2^{m_s}\). Pass from finite to stabilized values as before. Since \(m_s=e^{s+o(s)}\), (PA22) proves (PA6) at \(1<q\le2\).

At order one monotonicity and continuity of \(h_q\) give the lower bound. For the upper bound on the shorter half use \(q<1\) sufficiently close to 1 that \(h_q<h_1+\eta/2\), for fixed \(\eta>0\). The mass in words with probabilities below \(\exp[-(h_1+\eta)m_s]\) is at most \(\exp[-(1-q)((h_1+\eta)m_s-H_q(P_{\rm short}))]=o(1)\). Retain only the other words, with \(o(1)\) vector error at all times. For fixed \(v>0\) discard the crossing corrections in the basis after a sufficiently large fixed scale, at total operator error \(<v\) by §2. The retained basis has operator Schmidt rank at most a sample constant \(b_v\), since each retained crossing acts on finitely many sites and all other gates factor. Hence the full vector is within \(v+o(1)\) of rank \(b_v\exp[(h_1+\eta)m_s]\) and within \(O(N^{-3})\) of rank \(2^{m_s}\), including exterior evolution. Split the probabilities at these two ranks as in PROFILES §6.3, or just at the smaller rank if the former exceeds the latter. By the projection argument of (N20),
\[
 S_1(l)\le \log3+\log b_v+(h_1+\eta)m_s+
                    (v+o(1))^2 m_s\log2+O(N^{-5}).
\]
Let \(v,\eta\) go to zero after the limit. A finite mesh and monotonicity give (PA6) uniformly in \(q\in[1,2]\).

## 8. Checks and limitations

**Numerical.** [verify_paths.py](verify_paths.py) and [its output](verify_paths.out) test first coefficients by complex radial interpolation, mixed implicit derivatives, cluster clearing, the disk and height estimates, disjoint-interval budgets and all the balanced four-label combinations for chains of two through four spins, including ties. The script also checks grouped sums and a shift of the Schmidt cut from an earlier version of the argument. [verify_mass.py](verify_mass.py) tests the cluster count, membership and product spacing estimates. The transfer checks are in verify_motion.py, verify_entangle.py, verify_profiles.py and verify_density.py, with saved outputs. All are consistency checks at small sizes.

**Proved scope and failed approaches.** Using the discriminant of all ratios at the full observation length as in (N11) costs an exponential in that length in the log resolution. Here \(n_s\) is of order \(e^{s+o(s)}\) whereas \(\log H_s\sim s^a\), so this estimate does not give (PA17). A first attempt to split into children and treat all child levels as individually resolved also had a short-length union-bound gap. Equation (PA14) and cluster-polynomial continuation avoid this demand. Retaining only derivatives in local fields would miss (PA12) at first order for two neighboring children. The estimates here address degree two. [JETS](JETS.md) extends this to every fixed degree by a rank estimate, giving a Gaussian limit and the entropy law at every order from one to infinity. The common return times of the heavier-tail example are a separate matter. In particular (PA1) is a mean-square result about fluctuations **after** subtraction of a nonzero plateau for the spin. It is compatible with, and does not imply, pointwise relaxation to that plateau.
