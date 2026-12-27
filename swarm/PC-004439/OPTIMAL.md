# A three-spin approximation and optimal conserved spins

**Proved.** For uniform kick and uniform fields the *entire spin mean* is given to \(o(g)\) in expected operator norm by the answer with **only the tagged spin kicked**. This approximation holds uniformly over all averaging lengths in the localized examples, and through the stated finite windows with ordinary bond disorder. In the main example it also gives the leading error of the best possible approximation of a physical spin by a conserved operator or a conserved involution. The expected optimal errors are both asymptotic to \((8/\pi)g\log(1/g)\) there. Their difference at the next order has a finite nonzero ratio to \(g\), although for this bond distribution each separate subtraction of the leading term gives an unbounded ratio to \(g\).

## 1. The operator estimate — **proved**

Use the model, notation and all the averaging ranges in [SPECTRUM §1](SPECTRUM.md), in particular independent uniform fields on \([-\pi,\pi]\) and uniform small kick \(g>0\). With \(S_N=N^{-1}\sum_{n<N}\alpha^n Z_j\), take \(S_N^0\) for the two layers with just the kick at \(j\). This is an operator supported on \(\{j-1,j,j+1\}\), with missing neighbors omitted. Use the convention of SPECTRUM for including infinity. Then
\[
             \mathbb E\sup_N\|S_N-S_N^0\|\le Cg^{1.03}.             \tag{OP1}
\]
For general bounded bonds independent of the fields, the short range \(1\le N\le\exp(g^{-1/500})\), including arbitrary \(N\) for short boxes, uses no spatial diagram estimates. Nor does the all-time result for the bond version of (P1), hence for (A30). The extensions to (T2), its conditional strengthening and the smooth additional train of Theorem G use the same inputs from DHH as in SPECTRUM. In the last case \(S_N^0\) still uses the two layers alone.

We prove the short-box and short-time assertions first. Set \(a=.002,\ R=\lfloor g^{-a}\rfloor,\ t=\log(1/g)\). Take the box \(B\) of radius \(R\) about the tag \(j\), clipped to any physical endpoints. Write \(\alpha_D(A)=e^{iD}Ae^{-iD}\), \(S_N^D(A)=N^{-1}\sum_{n<N}\alpha_D^n(A)\) for diagonal \(D\). Use exactly the scalar iteration of [RESONANCE §C](RESONANCE.md) with \(d_0=.46,\ c=.48,\ b=e^{50}\). It suffices to improve the errors in (V25) on the scalar success and on the short triggers separately.

### 1.1. Scalar success

With the notation of NOTES §2 the following bounds hold on success:
\[
 \begin{split}
   \|A_0\|&=O(g^{.538}),\qquad
   \sum_{1\le k<K}\|A_k\|=O(g^{1.076}),\\
   \|W_K\|&=O(g^{1.536}),\qquad
   \|V_K\|\le e^{-c_1 t R}.                                      \tag{OP2}
 \end{split}
\]
Here \(W_K=D_K-D_0\). To check the improved second bound observe that the recursion does not use the decay weight \(\kappa\) in choosing coefficients. For steps through \(k=4\) use a second set of weights \(\bar\kappa_k=(18-3k)\log b\) in (15), independent of \(g\), starting with \(O(g^{1-a})\). All these weights, including the output weight at step 4, are at least \(\log b\). The same proof gives \(O(g^{2^k(1-a-d_0)})\) for \(A_k\) and \(O(g^{d_0+2^k(1-a-d_0)})\) for \(V_k\) in these weights. Only (7) and (14) are needed here. The probability proof still uses the original weights. From step 5 on the original (17) bounds the rotation sum by \(O(g^{.48+32(.058)})\) and (15) bounds the residual sum by \(O(g^{.46+32(.058)})\). Since \(PV_0=0\), summing the diagonal corrections proves (OP2).

Put \(Y=i[A_0,Z_j]\). Its only flip is at \(j\). In fact the only part of \(A_0\) contributing to \(Y\) has coefficient \(g/(1-e^{-i\Delta_j D_0(s)})\), depending just on the three spins. Its denominator has modulus \(\ge g^{d_0}/b\). We claim
\[
           S_N=Z_j+S_N^{D_0}(Y)-Y+O_{\|\cdot\|}(g^{1.076}).         \tag{OP3}
\]
First work inside \(B\). The frame \(P_B\) of NOTES differs from \(1+iA_0\) by \(O(g^{1.076})\). In the conjugated evolution, omit \(V_K\) to the required accuracy, for the indicated times by telescoping. For arbitrary averages in the short box use (19) to match eigenvectors and (V26) on the corresponding ratios. Even multiplying the latter bound by \(4^{|B|}\) costs less than every power, since the gap before matching is \(\ge g^{d_0} b^{-2|B|}\). Thus the evolved mean before returning to the old frame is \(Z_j+S_N^{D_K}(Y)+O_{\|\cdot\|}(g^{1.076})\). Returning costs the term \(-Y\) plus \(O_{\|\cdot\|}(g^{1.076})\) by expansion. In replacing \(D_K\) by \(D_0\) in this formula the ratio changes by \(O(g^{1.536})\) on each flip, and (V26) costs at most \(C g^{1.536-.46}\) times the entry modulus. There is one entry per row and column, so this also suffices in norm.

For the embedding in a larger chain at times \(\le\exp(g^{-a})\), work first in the conjugated frame. The only coupling left out after dropping \(V_K\) is the conjugated boundary \(E'=P_B E P_B^\dagger\). Replacing the initial spin by \(Z_j+Y\) incurs \(O(g^{1.076})\) once by isometry. For the ideal orbit of this new input, the term \(\alpha_{D_K}^n Y\) can be localized within radius \(R/3\) with error \(C n e^{-c_2 tR}\). In fact all diagonal terms in \(W_K\) missing \(j\) in their spin support cancel, and the retained terms with core length at least \(R/4\) have summed norm \(O(e^{-c_2 t R})\) by (6) and \(\kappa_K\ge c_3 t\). The rest use signs within the indicated radius. Each boundary factor of \(E'\) has a truncation within \(R/3\) of its edge costing \(O(e^{-c_4 tR})\) by the rooted commutator expansion (20) starting at that edge. A term extending this far needs summed core cost at least \(R/3-2\). Consequently the commutator of the ideal orbit with \(E'\) costs \(C(1+n)e^{-c_5tR}\). Telescoping to any time in the window is sufficient for (OP3).

The same right side of (OP3) holds for \(S_N^0\). In each neighbor sector conjugate by just the first rotation for the \(j\)-flip. Its norm cost for the generator is \(O(g^{1-d_0})\), and the residual from (12) is \(O(g^{2-d_0})\) by (14) or the word bound with one kick factor. The gap of the original two diagonal phases is at least \(g^{d_0}/b\). Matching the two lines and using (V26) therefore costs \(O(g^{2-2d_0})\) for the means at all lengths. Expanding both frame changes gives exactly the linear term of (OP3). This proves the required norm estimate on scalar success.

### 1.2. Adaptive cutoffs on one trigger

Use the trigger list (C2) of RESONANCE on intervals \(|S|\le L_*=\lfloor t/80\rfloor\), of total probability sum \(O(g^{p_0})\) with \(p_0=.46-a-(\log4)/80\). Keep the discard for longer failures (C1) and the discard for internal bare chords \(<g^{1.05}\) on any such short interval. These cost \(O(g^{1.06}+g^{1.05-a-(\log4)/80})\).

For each trigger try the three values
\[
                              d=.20,\ .40,\ .62
\]
in this order. Require the matrix procedure of RESONANCE §B with \(c=.2,\ b=8,\ \varepsilon=1/4\) and this \(d\). Require also the chord check in each different direction within the trigger interval and in the additional singleton direction at \(j\) if different, now at \(g^d\). As in (C4) and the two-field calculation following it, the probability sum of triggers together with failure at this value is at most
\[
                     C(1+t)g^{p_0+d-a-(\log4)/80}.                 \tag{OP4}
\]
Indeed (B2) holds at all three values. The matrix estimate conditions on the fields of \(S\) and uses \(D_S^2\le4^{L_*}\). The different-direction check uses only the nonzero two-column minor and at most \(C4^{L_*}\) further choices per trigger. In particular the first cutoff need not be smaller in chord units than the triggering chord. No estimate involves conditioning on failure of a previous attempt.

At the first success, (B4), (D1) and the operator argument of (V25) give
\[
                  \sup_N\|S_N-S_N^0\|\le Cg^{.940-d}.             \tag{OP5}
\]
For clarity, the reference groups of RESONANCE §D are separated by \(g^d-2g\) and intragroup gaps by at least \(g^{1.05}\). The exterior frame costs \(O(g^{1-a-d})\). The eigenvalue error is \(O(g^{2-2a-d})\), because the perturbation linear in the other internal kicks has zero intragroup block. The column error is \(O(g^{1-2a-d-.05})\), by division by the internal minimum and the \(O(|S|g/g^d)\) estimate outside the group. Passing to operator norm costs at most \(\sqrt{D_S}\le g^{-(\log2)/160}\) inside each exterior sector and no factor for taking their direct sum. For the singleton trigger at \(j\), the changed phases in the means cost \(O(g^{1-2a-d-.05})\) by (V26), and for other directions the frozen spin differs from \(Z_j\) by \(O(g^{1-d})\) by the singleton check. If the tag is exterior the unchanged reference is simply \(Z_j\). The discarded residual and boundaries cost less than every power by (B9)'s orbit proof and by the short-chain matching at the end of RESONANCE §D, as in (V25).

Multiply the cost (OP5) at the first \(d\) by \(C g^{p_0}\), and at each later \(d\) by (OP4) at its predecessor. Each resulting exponent exceeds \(1.14\). Total failure costs at most (OP4) with \(d=.62\), whose exponent exceeds \(1.041\). Including the other discards proves (OP1), since \(1.05-a-(\log4)/80>1.0306\).

All longer ranges follow by the same reduction to the short box as in SPECTRUM §1.2. There the errors in expected supremum of the operator norm are smaller than every power for (P1) and (T2) and its conditional strengthening, and \(o(g^{5/2})\) for the additional train. This use needs no square-root inequality for the modulus.

## 2. Optimality in the invariant algebra — **proved**

In the infinite bond model of (P1) write \(T=S_\infty,\ T^0=S_\infty^0,\ Z=Z_j\), and let \(\mathcal I\) be the quasi-local invariant algebra. Let \(\mathcal I_\pm\) consist of its Hermitian involutions. With the maximum over the neighbor signs, define
\[
   f=\max\frac{\sin g}
        {\sqrt{\sin^2g+\cos^2g\sin^2(h_j+J_{j-1}s_{j-1}+J_js_{j+1})}},
        \qquad r=\sqrt{2-2\sqrt{1-f^2}} .
\]
Then
\[
  \begin{split}
     \mathbb E\big|\,\|T-Z\|-f\,\big|&\le Cg^{1.03},\\
     |\operatorname{dist}(Z,\mathcal I)-f|
             +|\operatorname{dist}(Z,\mathcal I_\pm)-r|&\le B_j,
                                \qquad \mathbb E B_j\le Cg^{1.015}. \tag{OP6}
  \end{split}
\]
Distances are in operator norm. The random error \(B_j\) is measurable, so no measurability of the infima is required. In (A30) we can use just trace-zero involutions. There the infima are measurable, and for the **same complete family** chosen by (A48)–(A49),
\[
               \mathbb E\big|\,\|Q_j-Z\|-r\,\big|\le Cg^{1.015}.    \tag{OP7}
\]

To verify these claims consider the \(2\times2\) sectors of \(T^0\). It is the projection of the Pauli vector onto the rotation axis, so
\[
 \|T^0-Z\|=f,\qquad \operatorname{gap}_0(T^0)=\sqrt{1-f^2},\quad
       \|\operatorname{sgn}T^0-Z\|=r,
\]
where \(\operatorname{gap}_0\) means distance from zero to the spectrum. The sign is used only at a nonzero gap, which holds almost surely. The first part of (OP6) follows from (OP1).

Let \(\epsilon=\|T-T^0\|,\ u=g^{.015}\). Require \(\operatorname{gap}_0(T^0)\ge 2u\) and \(\epsilon\le u/10\). The gap failure implies \(|\sin\theta|\le Cg u\) in at least one neighbor sector by the displayed formula for \(f\). It costs \(O(g^{1.015})\) by the uniform field. The second failure costs \(O(g^{1.015})\) by (OP1). On success put \(S=\operatorname{sgn}T,\ S_0=\operatorname{sgn}T^0\). They differ by at most \(\epsilon/u\), by the separated sign bound of SPECTRUM §4.2. The polar unitary \(W\) of \((1+S S_0)/2\) conjugates \(S_0\) to \(S\) with \(\|W-1\|\le\epsilon/u\). Indeed the matrix intertwines the two and is within \(\epsilon/(2u)\) of the identity, so its absolute value has the same distance bound from the identity. The proof works in the norm closure as the inverse square root is given here by an absolutely converging series.

By [CENTER §3](CENTER.md), \(S\) commutes with all of \(\mathcal I\), also when only (P1) is assumed. Hence in the basis changed by \(W\), all competitors commute with \(S_0\), and the input \(Z\) has changed by at most \(2\epsilon/u\). For any operator \(C\) commuting with \(S_0\),
\[
                  \|Z-C\|\ge\tfrac12\|[Z,S_0]\|=f.
\]
For a Hermitian involution \(C\) commuting with \(S_0\), one also has \(\|Z-C\|\ge r\). Indeed choose a unit vector in a maximizing sector for \(f\) on the positive line of \(S_0\). In any finite enlargement take a product with an arbitrary unit exterior vector. The positive-space projection of \(Z\) on this vector has norm \(\sqrt{1-f^2}\), whereas \(C\) takes it to a unit vector in that space. The squared norm of the difference on the vector is at least \(2-2\sqrt{1-f^2}\). This argument holds in the tracial representation as well, using the normalized projection onto the chosen line in the specified sector as a unit vector in the tracial Hilbert space and left multiplication by the observables.

For upper bounds use \(T\) and \(S\), respectively. The sign is trace zero by the conjugation just given. Thus a constant times \(\epsilon/u\) bounds both errors on success. Use a fixed constant on failure, where the identity is available or, in (A30), any chosen trace-zero label. This gives \(B_j\) in (OP6). In (A30), (A49) costs a further \(O(g^{1.03})\) to use \(Q_j\) in place of \(S\), proving (OP7). To see measurability of the distances there, the images under the norm time limit \(E\) of countably many rational local matrices are dense in \(\mathcal I\), by contractivity and the projection property. The same holds in the Hermitian part by symmetrization. Taking signs of the gapped Hermitian images gives a countable dense subset of the involutions, since approximants to an involution eventually have gap at least \(1/2\) and the signs converge in norm. One can restrict to trace zero since nearby involutions with difference of norm less than one are unitarily conjugate by the same polar argument. Norms, gaps and signs on the gap event are measurable by approximation on the finite algebras. This proves the assertion.

## 3. The angular law — **proved**

Use the circle of circumference \(\pi\) and the distinct centers
\(-J_{j-1}s_{j-1}-J_j s_{j+1}\) modulo \(\pi\), again omitting missing neighbors. Let \(d_1,\ldots,d_m\) be their consecutive circular gaps, including the return to the first center. A single center gives \(d_1=\pi\). Define
\[
    b=\sin g,\quad t=\log(1/g),\quad
    U_l=\operatorname{arsinh}\!\left(\frac{2\tan(d_l/4)}b\right),
    \qquad H(u)=\int_0^u(\sqrt{1+e^{-2s}}-1)\,ds .
\]
Uniformly over bonds, even depending on \(g\), with expectation over just the field at \(j\),
\[
 \begin{split}
       \mathbb E_h f&=\frac{2b}\pi\sum_l U_l+O(g^3(1+t)),\\
       \mathbb E_h r&=\frac{2b}\pi\sum_l \big[U_l+H(U_l)\big]
                                                  +O(g^3(1+t)).    \tag{OP8}
 \end{split}
\]
Indeed in each gap take twice the integral out to its midpoint. At distance \(x\) from the nearest center the winning sector has
\(f=b/\sqrt{\sin^2x+b^2\cos^2x}\). Use \(v=2\tan(x/2)\), \(0\le v\le2\). Then
\[
 f\,dx=\frac{b\,dv}{\sqrt{v^2+b^2(1-v^2/4)^2}},\qquad
 \sqrt{1-f^2}=\frac{\cos g\,v}{\sqrt{v^2+b^2(1-v^2/4)^2}} .
\]
The squared denominator differs from \(v^2+b^2\) by at most \(b^2v^2/2\). Replacing it by \(v^2+b^2\) and \(\cos g\) by one thus costs relative error \(O(b^2)\) in the first formula and absolute error \(O(b^2)\) in the second. The quotient \(r/f=\sqrt{2/(1+\sqrt{1-f^2})}\) is Lipschitz in the second expression. Now \(v=b\sinh s\) leaves the first integrand \(b\,ds\) and the second expression \(\tanh s\), so the quotient becomes \(\sqrt{1+e^{-2s}}\). This proves (OP8) since \(U_l\le C+t\).

For a fixed law of bonds with four distinct centers almost surely, \(\sum_l U_l/t\to4\) with a uniform bound at small \(g\). This proves the leading \(8/\pi\) in the introduction by (OP6)–(OP7). The difference between the expected distances to trace-zero conserved involutions and to all conserved operators in (A30) is
\[
       \frac{8g}{\pi}\left(\sqrt 2-1-
                  \log\frac{1+\sqrt2}{2}\right)+o(g).               \tag{OP9}
\]
Indeed \(H(U_l)\to H(\infty)\) boundedly. Substituting \(x=e^{-s}\) and then \(y=\sqrt{1+x^2}\) in \(H(\infty)\) gives \(\int_1^{\sqrt 2}y/(1+y)\,dy\).

For the **specific iid law (A30)** there is a larger correction to each distance. With \(p(y)=\Pr(Y\ge y)\), one has
\[
    \mathbb E f=\frac{2g}{\pi}\left[4t-
               \int_0^t (4p(y)-p(y)^2)\,dy\right]+O_\lambda(g).     \tag{OP10}
\]
The same expansion holds for the expectations of \(r\), both distances in (OP6), and \(\|Q_j-Z\|\) in (OP7). Here is a proof including the possible wrapping of the angles. Uniformly for \(0<d\le\pi\), \(U(d)=(t+\log d)_++O(1)\) by the tangent formula. Write \(A=2J_{j-1}, B=2J_j\), independent, in \((0,4]\). The centers, translated, are \(0,A,B,A+B\) modulo \(\pi\). Fix \(0<\eta<\pi/16\). If both \(A,B<\eta\), the four gaps are \(m_0,M_0-m_0,m_0,\pi-A-B\), where \(m_0=\min(A,B), M_0=\max(A,B)\). In computing the sum of \((t+\log d)_+\), one can replace \(M_0-m_0\) by \(M_0\) with bounded expected error. Conditional on both heights, scale \(A,B\) by the larger of \(2\lambda e^{-Y_1},2\lambda e^{-Y_2}\). The larger-scale variable is uniform on \([1,2]\), and \(M_0\) in these units is at most two. Thus the probability that the difference has modulus less than \(v M_0\) is at most \(4v\) before restricting the event. Integrate the tail of the negative log ratio.

Suppose instead \(A\ge\eta,\ B<\eta\). On \(A\ge\eta\) the density of \(A\) is bounded by \(2/\eta\), by conditioning on its scale. Write \(a=A\bmod\pi\). The case \(B\le a\le\pi-B\) has two gaps \(B\) and two others \(a-B,\pi-a-B\). Replacing the last two by one each costs bounded expectation by integrability of the absolute log over \((0,\pi)\), uniformly in \(B\). On \(a<B\) or \(a>\pi-B\) the four gaps are two copies of \(v=\min(a,\pi-a)\), one \(B-v\) and one \(\pi-B-v\). Their absolute logs have bounded integrals over the exceptional arcs, and \(B|\log B|\) is bounded, so using two gaps \(B\) and two set to one still costs bounded expectation. The same proof works with the roles exchanged. When \(A,B\ge\eta\), all gap logs have bounded expected absolute values on this event. Indeed a gap below \(v\) requires one of \(A,B,A-B,A+B\) within \(v\) of a multiple of \(\pi\), with cost \(O_\eta(v)\) by the two restricted densities.

Consequently with expected error \(O(1)\) the sum uses two gaps \(m_0\), one \(M_0\) and one equal to one in **all** cases. Taking out the bounded factors \(2\lambda u\), the sum becomes
\[
           4t-2\min(t,\max(Y_1,Y_2))-\min(t,\min(Y_1,Y_2))
\]
up to \(O_\lambda(1)\), by Lipschitz continuity in the logarithm. Integrate the tails and apply (OP8). The integral in (OP10) diverges since \(p(y)\ge y^{-1/2}\) eventually. This proves the claim about subtracting the leading term. For comparison, on the deterministic ray \(J=g\), (OP8) gives
\(\mathbb E_h f=(2g/\pi)(\log(4/g)+2\operatorname{arsinh}(1))+o(g)\) by the gaps \(2g,2g,\pi-4g\). This last statement concerns the frozen answer. The finite-time comparison (OP1) makes no assertion about an unconditional infinite-time projection on that ray.

**Numerical.** verify_optimal.py checks the two-weight exponents, linear spin expansion and filter error, central-unitary alignment and optimality inequalities, angular integrals, and the iid log-gap calculation. The script uses small nonresonant matrices and separately evaluates the exponent margins. The matrix iteration tests in verify_block.py, verify_kam.py and verify_signs.py also apply. The large constants from the spatial weights are not estimated by these examples.
