# VI. Gaussian means and a local positive completion

**Proved.** This is a version of [C3, Propositions 4.3 and 4.4] with an anisotropic analytic initial symbol and a rectangular first observation. The two divisions are from [C4, Lemma A.2]. We include the arguments because the normalization at the first rectangular observation matters.

## VI.1 Observations and uniform symbols

The block widths are \(l_1=L,\ l_2=L\) or \(ML\). Put \(d_B=l_1l_2\). The scalar average \(Q\) uses the product of the normalized samples of a fixed nonnegative even smooth bump, positive on \((-0.1,0.1)\), supported in \([-0.14,0.14]\) after rescaling each coordinate by its block width. Use the same bump as in [C3, §3.1]. Its centered first moments vanish exactly. The ordinary partitions have centers at the geometric centers of their sites. For the first rectangular block place the center on a site, using translations by the widths. These conventions give weights at most \(C/L^2\). For spin variables let \(m_Y=(Qq)_Y\). Normalize it to a unit \(\widehat m_Y\) if \(|m_Y|\ge1/2\), and otherwise use one of the constituent spins chosen with the \(Q\) weights, independently for each block. Include the independent choices even when unused. The observation
\[
 {\cal P}_b(dV|q)=\mathbb E_{\rm tags}
 \prod_Y\frac{e^{-b|V_Y-\widehat m_Y|^2/2}\,d\omega(V_Y)}
                    {(1-e^{-2b})/(2b)}                         \tag{VI.1}
\]
preserves the partition function. The normalization follows by integration in the polar coordinate \(V_Y\cdot\widehat m_Y\). We use
\[
 |m_Y-\widehat m_Y|\le C L^{-1}\sum_{e\subset Y}r_e .
 \tag{VI.2}
\]
Indeed \(1-|m_Y|^2\) is half the weighted average squared chord of two constituent spins. It bounds \(1-|m_Y|\) and, multiplied by two, also bounds the fallback error for \(|m_Y|<1/2\). Use \(|q_x-q_y|^2\le2|q_x-q_y|\) and horizontal-then-vertical paths. Their weighted load on each edge is at most the weight on one row or column, at most \(C/L\). For chords bounded by \(u\) in the cell the original squared-chord formula gives \(C_L u^2\).

With \(K=K_{\tau_0}\) at the rectangular input and \(K=d^*d\) at the ordinary input, iterate
\[
 C=(K+Q^*Q)^{-1},\quad P=CQ^*,\quad K'=1-QP .
 \tag{VI.3}
\]
Here \(C,P\) are unrelated to the swap and phase operators of Sections I–III. The minimization over \(u\) of \(\langle u,Ku\rangle+\|V-Qu\|^2\) gives \(P V\) and minimum \(\langle V,K' V\rangle\). In particular \(KP=Q^*K'\). The input symbols are even in each momentum and have expansion \(\sum_\mu (l_\mu^2/d_B)k_\mu^2+O(|k|^4)\). The factor \(l_\mu^2/d_B\) is \(1/M,M\) in the rectangular case. All subsequent symbols are even in each variable with quadratic jet \(|p|^2\), analytic and uniformly bounded on a common strip, and comparable for real momenta to
\(D(p)=4\sum_\mu\sin^2(p_\mu/2)\).

For the last assertions take the fine aliases \(k_{\alpha,\mu}=(p_\mu+2\pi\alpha_\mu)/l_\mu\), using a centered set of representatives, and let \(Q_\alpha\) be the Fourier transform of the single block weight at that alias. In the one-cell norm the fine norm squared is \(d_B\sum_\alpha |u_\alpha|^2\), the coarse one \(|V|^2\). The adjoint of \(Q\) therefore has entries \(Q_\alpha^*/d_B\). A star on complex strips means analytic continuation of the adjoint on real arguments. Uniformly on a fixed slightly enlarged principal cube \(|\Re p_\mu|<\pi+\delta,\ |\Im p_\mu|<\delta\),
\[
 |\partial_p^\beta Q_\alpha|\le C_{\beta,J}(1+|\alpha|)^{-J}
\]
for each fixed order. This follows by summation by parts in a fine direction of large frequency. The \(\ell^1\) norm of \(J\)-th differences in that direction of the sampled bump, also with a fixed rescaled monomial and complex tilt, is \(O(l_\mu^{-J})\). Integer origins can be used in gluing aliases. A change to centered origins cancels in \(Q_\alpha Q_\alpha^*\). The centered principal symbol is nonzero on the enlarged cube for small \(\delta\), since for real momenta each one-dimensional average of cosines is bounded below by \(\cos(0.14\pi)>0\).

Separate the principal pole in (VI.3). With \(D_\alpha=d_B K(k_\alpha)\),
\[
 K'(p)=
 \frac{D_0}{Q_0 Q_0^*+D_0(1+\sum_{\alpha\ne0}Q_\alpha Q_\alpha^*/D_\alpha)} .
 \tag{VI.4}
\]
Here \(D_0\) in the quotient denotes \(D_{\alpha=0}\). For real \(p\ne0\) this follows by inverting the rank-one update in (VI.3), and the denominator near zero removes the apparent singularity. We give a one-step way to make the estimates uniform in the number of observations. As \(L\) grows, for any family with a fixed strip bound, fixed ellipticity lower bound and the above input jets, the right side converges uniformly on a sufficiently small fixed complex strip to
\[
 K_*(p)=
 \frac{p\cdot p}{
 \widehat\varphi(p)\widehat\varphi(p)^*
 +(p\cdot p)\left(1+\sum_{\alpha\in\mathbb Z^2\setminus\{0\}}
 \frac{\widehat\varphi(p+2\pi\alpha)\widehat\varphi(p+2\pi\alpha)^*}
 {(p+2\pi\alpha)\cdot(p+2\pi\alpha)}\right)} ,
\]
where \(\varphi\) is the normalized product bump in block coordinates. Indeed on each fixed alias \(D_\alpha=(p+2\pi\alpha)^2+O(L^{-2}(1+|\alpha|)^4)\), with a bilinear square. On nonprincipal aliases \(|D_\alpha|\ge c(1+|\alpha|)^2\). For this inequality use the real ellipticity bound and Taylor at the real part of \(k_\alpha\). The first variation is imaginary, and the loss of real part is \(O(\delta^2)\) after scaling. The principal denominator is bounded away from zero for the limiting real formula and hence on a small strip. Rapid alias decay and convergence of the centered Riemann sums now give the assertion. These formulas are periodic by gluing, including at the faces.

More explicitly, take the family consisting of both initial symbols and a fixed small closed sup-norm neighborhood of \(K_*\) on a preliminary strip, restricted to the stated real symmetries and jets. One may first choose numerical upper and ellipticity bounds with slack for the three individual symbols, and then choose a strip for the iteration as follows. For \(|k_\alpha|\) small, the Taylor error estimate with a uniform fourth derivative bound is needed only on a ball about the origin. For finitely many low aliases it becomes arbitrarily small as \(L\to\infty\). For high aliases with \(|\alpha|\) above a fixed cutoff, the real-part loss bound on the final strip follows from the input strip bound by Cauchy at distance \(O(\delta/L)\) from the real axis. With input strip width \(\delta\) that loss is \(O(1)\) uniformly in \(L\), so increasing the fixed alias cutoff suffices. Choose \(\delta\) small for the three individual symbols and the limiting denominator, then choose the neighborhood radius small enough for real ellipticity by Cauchy and the fixed jets. The preceding high/low argument proves that for large \(L\) the output is inside that neighborhood on the **same** strip. This avoids a loss of analyticity width at each step.

For two inputs to an ordinary step with the same jets and strip distance \(a\), Cauchy near zero and the uniform bound elsewhere imply
\[
 |D_\alpha^{(1)}-D_\alpha^{(2)}|\le C a L^{-2}(1+|\alpha|)^4.
\]
Thus each nonprincipal inverse difference is at most \(C a/L^2\), and (VI.4) gives output distance at most \(C a/L^2\). After \(h\ge1\) steps starting with the two inputs, the difference is at most \(C\rho_0^{h-1}\), \(\rho_0=C/L^2<1\), on the fixed strip. We can enlarge the prefactor to \(C_L\) to use \(\rho_0^h\). All fixed further differentiations for **one** step use nested smaller strips only after this estimate. Every subsequent difference below has this bound, with prefactor \(C_L\).

The Fourier components of the harmonic extension are \(P_\alpha=Q_\alpha^* K'/D_\alpha\). At the principal pole use (VI.4). Thus they have arbitrary fixed alias decay. Each fine difference costs \(C(1+|\alpha|)/L\). Fourier inversion in coarse momenta with the appropriate fine position phase, shifting the contour a fixed distance, yields
\[
 \sup_x\sum_Z e^{c |Z-\tilde x|}\,
        |\nabla_f^s P(x,Z)|\le C_s L^{-s}.                   \tag{VI.5}
\]
Here \(\tilde x\) is the fine position in block coordinates, measured from the block centers. For the Fourier inversion write \(x\) as a block translation plus a bounded position within the rescaled block. The remaining phase has bounded modulus on the strip, and aliases relabel under shifts of \(p\) by \(2\pi\). Affine coarse data pull back to the same affine field in block coordinates because its fine precision vanishes and the centered first moments are zero. Equivalently use the constant and first derivatives at zero in the alias formula. \(C\) has exponential moments with constants \(C_L\), since \(K+Q^*Q\ge c_L\,1\). For this last inequality bound \(\|u\|^2\le C_L(\|du\|^2+\|Qu\|^2)\) by paths within blocks and use ellipticity. A small exponential tilt changes the operator norm by at most \(C_L\) times the tilt, giving exponential decay of the inverse. These bounds hold on tori by periodization and for the differences by the inverse identity.

## VI.2 Local edge identities

We need a local completion of squares with norm one. Use a bold letter \(\mathcal M\) for the map, to distinguish it from the aspect \(M\). With \(X,X'\) from (IV.1), there are real operators \(\mathcal M,\mathcal N\) from the new doubled edge space such that
\[
 \mathcal M^*\mathcal M+\mathcal N^*\mathcal N=1,\quad
 \mathcal N X'=0,\quad
 \mathcal M^*(Xu,V-Qu)=X' V,\quad
 \mathcal M X'=(XP,1-QP).
 \tag{VI.6}
\]
The fine part of \(\mathcal M\) has exponentially weighted row sums at most \(C/L\) in block coordinates, column sums at most \(CL\). The other maps have bounded exponential row and column sums in their own coordinates. The lifts \(\ell_K\) have uniform exponential bounds in current lattice units. These constructions preserve coordinate reflections of the data and history comparison bounds.

Here are the details. Write \(d_i(k)=e^{ik_i}-1,\ c(k)=(-d_2(k),d_1(k))\). Use a uniformly positive Hermitian analytic lift \(B\) with \(d^*B d=K,\ B(0)=\operatorname{diag}(l_i^2/d_B)\). Since the symbols are separately even, take initially a real diagonal lift by splitting
\[
 K(k)=K(k_1,0)+K(0,k_2)+
           |d_1|^2|d_2|^2\,F(k)
\]
and dividing the first two terms by the corresponding squared differences, sharing the last term equally between the two entries after division. The divisions are analytic with uniform bounds by evenness and Taylor, taking \(|d_i|^2=2-2\cos k_i\) on the strip. The lift is positive near zero. Away from zero its longitudinal form is bounded below by ellipticity, so adding a sufficiently large common multiple of \(c^*c\) gives uniform positivity by the two-by-two Schur complement. The construction has the same symmetry and difference bounds. At the ordinary empty history one may keep \(B=1\).

First construct a map \(T\) from coarse to fine edges satisfying
\[
 T^*d=d'Q,\qquad T B' d'= B dP.                             \tag{VI.7}
\]
This \(T\) has no relation to the contour. Let \(\Omega\) be the diagonal matrix whose \(i\)-th diagonal entry is the sum of the \(l_i\) consecutive Fourier powers \(1,e^{ik_i},\ldots,e^{(l_i-1)ik_i}\). Thus \(\Omega d=d'\). Put
\(T_{0,\alpha}=d_B^{-1}\Omega(k_\alpha)^* Q_\alpha^*\).
The first identity holds for \(T_0\). In the second the difference \(R_\alpha=B_\alpha d_\alpha P_\alpha-T_{0,\alpha}B'd'\) satisfies \(d_\alpha^*R_\alpha=0\) by (VI.3). Its size is \(C_J L^{-1}(1+|\alpha|)^{-J}\) for every fixed required \(J\). At the principal origin it vanishes through first order, since the linear terms are both \(i(l_i/d_B)p_i\) in component \(i\). At every other alias over zero it vanishes by \(K'(0)=0\) and \(d'(0)=0\).

Write \(R_\alpha=c(k_\alpha)^*\eta_\alpha\). Away from the principal origin divide by a nonvanishing component of size at least \(c(1+|\alpha|)/L\) on nonprincipal aliases. Near zero the identity \(d^*R=0\) forces \(R_2\) to vanish on \(p_1=0\) and \(R_1\) on \(p_2=0\), so the two quotients agree by analytic continuation, at cost \(CL\) by Cauchy. This gives rapid alias decay for \(\eta\) and \(\eta_\alpha(0)=0\) on every alias. To solve \(H_\alpha d'=\eta_\alpha\) while preserving that decay, interpolate on the fine momentum torus. For an even integer \(J\) sufficiently large let
\[
 (\Pi\eta)(k)=\sum_{a\bmod l_1}
 \left(\frac{\sin(l_1(k_1-2\pi a/l_1)/2)}
 {l_1\sin((k_1-2\pi a/l_1)/2)}\right)^J
 \eta(2\pi a/l_1,k_2).
\]
This is the cardinal interpolant at those samples. On an alias the weight is bounded by \(C_J(1+\operatorname{dist}_{\rm cyc}(\alpha_1,a))^{-J}\) including the removable own value. The convolution of this bound with any desired inverse-power weight of exponent \(s<J-2\) preserves that weight by the triangle inequality. The first numerator in
\[
 H=\left((\eta-\Pi\eta)/d'_1,\quad \Pi\eta/d'_2\right)
\]
vanishes at \(p_1=0\), and the second at \(p_2=0\), as all samples there vanish. Division in \(p\) now costs a fixed constant on a smaller strip. This proves (VI.7) with
\(T_\alpha=T_{0,\alpha}+c(k_\alpha)^* H_\alpha (B')^{-1}\).
It has the same \(C_J L^{-1}\) alias bounds to every prescribed finite order by choosing the original exponent large. The row and column estimates follow as in (VI.5). The real and reflection covariant version is obtained by averaging these linear identities with their conjugate and reflected versions. Under reflection an oriented edge is sent to the oriented representative with its sign, including the one-site shift when reversed.

On real momenta set
\[
 U=(B')^{-1}-T^* B^{-1}T-d'd'^* .
\]
Then \(U B'd'=0\). The same coordinate-plane division on rows and columns of \(B' U B'\) factors it as \(c'^*\xi c'\) with uniformly bounded analytic \(\xi\). Likewise \(c B^{-1}T B'd'=0\), and the row before division is \(O(L^{-2}(1+|\alpha|)^{-J})\). The squared fine norm includes the factor \(d_B=O(L^2)\) on summing aliases. In particular
\[
 |z^*Uz|\le C |c'(B')^{-1}z|^2,\quad
 \|c B^{-1}Tz\|^2\le C L^{-2}|c'(B')^{-1}z|^2.
\]
Modify each lift by
\[
 \widetilde B^{-1}=B^{-1}+\lambda B^{-1}c^*c B^{-1}.
\]
Its value on gradients obeys \(\widetilde B d=B d\), so (VI.7) is unchanged. The modified defect is bounded below by
\((\lambda(1-C/L^2)-C)|c'(B')^{-1}z|^2\). Choose a fixed large \(\lambda\), then large \(L\). At the ordinary empty input the modification can be omitted, only improving this bound. The modified defect again factors through the new curl expression, with a uniformly positive analytic middle scalar \(D_2\). Indeed \(c'\widetilde B'^{-1}=(1+\lambda c'(B')^{-1}c'^*)c'(B')^{-1}\), uniformly comparable in magnitude. At zero use continuity of the divided coefficient.

Drop the tildes and choose a common \(c_0>0\) below the lower spectral bounds. Set \(A=(\sqrt{c_0}\,1,(B-c_0)^{1/2})^T\), a block column, \(X=A d\) and \(S'=A'(B')^{-1}(A')^*\). Then
\[
 \mathcal M z=(A B^{-1}T(A')^*z,\ d'^*(A')^*z),\qquad
 \mathcal N z=((1-S')z,\sqrt{D_2}\,c'(B')^{-1}(A')^*z).
\]
The projection identity for \(S'\), the defect factorization and (VI.7) give (VI.6) by multiplication. The analytic square roots exist on a smaller strip by uniform positivity at real arguments, for instance by a convergent binomial series after a scalar rescaling. Every division above uses a fixed finite number of strip reductions for the construction at one step, without feeding a reduced strip into the next scalar recurrence. The bounds on differences follow by subtraction in these same formulas, using the inverse identity and the convergent square-root series. The construction of \(B\) depends on the scalar precision alone, with fixed conventions for each history, and respects the gradient identity at both ends. This proves the required free estimates.
