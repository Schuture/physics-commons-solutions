**Proved (spin estimates and order of limits).** At every fixed spin polarization I obtain two-sided bounds for the physical energy through the logarithm at order \(r_s\). This part gives the trial and the coefficient computation. [POLARIZED.md](POLARIZED.md) proves the sharp lower bound using the localization of S4.1. The simpler lower comparison in S4 already gives matching logarithmic precision in the joint regime \(\zeta=o(\sqrt{r_s})\). For the comparison functional of [Sections 2, 7 and 8](NOTES.md) I obtain a formula uniform as the minority density vanishes. [UNIFORM.md](UNIFORM.md) extends that uniform formula to the Hamiltonian. The distinction between the fully polarized gas and an iterated limit of partial polarizations already changes the direct ring coefficient. This issue does not change any coefficient in the spin-balanced question.

# S1. Statements and coefficients

For \(-1\le\zeta\le1\) let \(a_\pm=(1\pm\zeta)^{1/3}\), counting each **positive** radius once with multiplicity. A sum over \(a\) below omits zero radii. Write \(g=\alpha r_s,\ \kappa=4g/\pi\), and use \(f,L,P,S\) of the notes. Set
\[
 \begin{array}{ll}
 L_*(q,u)=\frac12\sum_a a L(q/a,u/a),&
 F(u)=\frac12\sum_a a f(u/a),\\
 P_*(q,u)=\frac12\sum_a P(q/a,u/a),&
 S_*(u)=\frac12\sum_a S(u/a).
 \end{array}
\]
With \(0<q,u<\infty\) and all integrals in positive variables, define
\[
 \begin{split}
 A_* &=\frac3{\pi^3}\int F^2\,du,\\
 C_* &=X+A_*\big(\log(4\alpha/\pi)-\tfrac12\big)+
  \frac3{\pi^3}\int F^2\log F\,du\\
 &\hspace{15mm}-\frac6{\pi^3}\int\!\!\int
      [L_*^2-{\bf1}_{q\le1} F^2]\,du\,\frac{dq}{q},\\
 D_a&=\frac{\alpha}{\pi^4}\int F(at)^2\frac{dt}{(1+t^2)^2},\\
 J_*&=-\frac{6\alpha}{\pi^4}\int F S_*\,du,\qquad
 \Lambda_*=\sum_a D_a+J_* .
 \end{split} \tag{S1}
\]
The star here denotes dependence on \(\zeta\). In particular \(C_*\) here is a coefficient, not an unspecified constant. The reference energy is
\[
 e_{{\rm FS},*}=\frac3{20g^2}\sum_a a^5-\frac3{8\pi g}\sum_a a^4 .
\]

**Proved for the Hamiltonian.** Take any integer spin populations \(N_+,N_-\) with \(N=N_++N_-\to\infty,\ (N_+-N_-)/N\to\zeta\), with the same neutral cube at total density \(\rho\). In the notation of the question, allowing the indicated spin sector, I get
\[
 \limsup_{N\to\infty}\frac{E_{N,L}}{N}-e_{{\rm FS},*}
 \ \le\ A_*\log r_s+C_*+\Lambda_*r_s\log r_s+O_\zeta(r_s).
 \tag{S2}
\]
The corresponding liminf is bounded **below** by the same expression with \(-K_\zeta r_s\) as remainder, by (V1)–(V2) in [POLARIZED.md](POLARIZED.md). The independent existence proof [(Z1)–(Z2)](SECTORS.md) shows these two limits coincide. Section S3 below proves the variational comparison. The constants in both bounds are for each fixed polarization.

**Proved for the functionals, uniformly in \(\zeta\).** Define
\[
 R_*=\frac{12}{\pi^3\kappa^2}\int\!\!\int q^3
 \left(\log(1+\kappa L_*/q^2)-\kappa L_*/q^2\right)\,dq\,du,
 \quad I_*=\frac{12g}{\pi^4}\int\!\!\int
 \frac{L_*P_*}{1+\kappa L_*/q^2}\,du\,\frac{dq}{q}.
\]
The uniform formula, with \(\log_+ x=\max(0,\log x)\), is
\[
 \begin{split}
 R_*&=A_*\log r_s+C_*-X
       -2r_s\sum_a D_a\log_+(a/\sqrt{\kappa})+O(r_s),\\
 I_*&=J_* r_s\log r_s+O(r_s).
 \end{split} \tag{S3}
\]
In particular \(R_*+X+I_*\) at fixed \(\zeta\) gives the right side of (S2). For a minority radius \(a=g^\theta\) with \(\theta>0\), the minority \(D_a\) term in the coefficient after subtracting the instantaneous leading terms is multiplied by \((1-2\theta)_+\), up to an error \(O(1/|\log r_s|)\). The proof here of this last assertion concerns the functionals. Equation (W2) in [UNIFORM.md](UNIFORM.md) shows that it also holds for the box limsup and liminf.

# S2. Uniform proof and the fully polarized endpoint

**Proved.** The estimates of Section 2 for \(L\), in the full transfer convention used in (S1), imply
\[
 0\le L(q,u)\le2,\quad
 \sup_q\int L(q,u)\,du<\infty,\quad
 \int L(q,u)^2du\lesssim q^{-3}\quad(q\ge4).
\]
For the middle bound, integrate \(t/(t^2+u^2)\) first to get \(\pi/2\) in Section 2, and use the uniform bound on \(\int\ell_{q/2}\). At \(q/2=x\ge2\), \(\ell_x(t)\le1/(4x)\) on \([x-1,x+1]\), so \(R_x\lesssim1/(x^2+u^2)\), which gives the last assertion. In particular the large-\(q\) integrals defining \(C_*\) converge uniformly. For
\(\Delta_a=\tfrac a2(L(q/a,u/a)-f(u/a))\)
we have
\[
 \begin{split}
 \|\Delta_a\|_\infty&\lesssim \min(a,q^2/a),&
 \|\Delta_a\|_1&\lesssim\min(a^2,q^2),\\
 \left\|\Delta_a+\frac{q^2}{24a(1+(u/a)^2)^2}\right\|_1
 &\lesssim q^4/a^2\qquad (0<q\le a).
 \end{split} \tag{S4}
\]
Here \(\|\cdot\|_1\) is in \(du\). This follows by rescaling the even Taylor expansion in Section 2, with \(x=q/(2a)\). Thus \(\Delta=L_*-F\) is \(O(q)\) in supremum and \(O(q^2)\) in \(L^1\), uniformly. The integrals at zero in (S1) converge. Also \(F\lesssim(1+u^2)^{-1}\).

To see the leading constant directly, first integrate the ring with \({\bf1}_{q\le1}F\) in place of \(L_*\). The derivative in \(b\) of \(\int_0^1 q^3(\log(1+b/q^2)-b/q^2)dq\) is \(-\frac b2\log((1+b)/b)\). Integration from zero to \(b=\kappa F\) gives \((b^2/4)(\log b-1/2)+O(b^3)\). This proves the long-wavelength terms in (S1). Subtract the part quadratic in \(L_*\) relative to this cutoff, as in Section 2. For the remaining integrand, including its prefactor, the derivative in the response variable \(l\) is
\[
 \frac{12}{\pi^3}\frac{\kappa l^2}{q(q^2+\kappa l)} .
\]
For \(q>1\) the integral from zero to \(L_*\) is \(O(\kappa)\) after integration in \(q,u\). For \(0<q\le\sqrt\kappa\) use the bound \(C/q\) times \(\|\Delta\|_1\), also giving \(O(\kappa)\). For \(\sqrt\kappa<q\le1\) the integrated difference equals
\[
 \frac{12\kappa}{\pi^3}\int_{\sqrt\kappa}^1\int F^2\Delta\,du\,\frac{dq}{q^3}
   + O(\kappa).
\]
Indeed the two errors are bounded by the integrals of \(C\kappa^2 q^{-5}\|\Delta\|_1\) and \(C\kappa q^{-3}\|\Delta\|_\infty\|\Delta\|_1\). For each \(a\), use (S4) up to \(q=\min(1,a)\). The \(L^1\) Taylor error costs at most \(C\kappa\int_0^a q\,dq/a^2\), and the part with \(q>a\) costs \(C\kappa a^2\int_a^\infty q^{-3}dq\). We obtain the first assertion in (S3) after changing \(u=at\) and absorbing the bounded \(\log a\) for \(a>1\).

For \(I_*\), \(\|S_*\|_1+\sup_q\|P_*\|_1\lesssim1\) by Section 7. Above \(q=1\), the large-\(q\) bound of Section 7.3 gives \(O(g)\) for the integral. Below one we may replace each \(P(q/a,u/a)\) by \(S(u/a)\). Up to \(q=a/128\) the error in norm is \(O(a(q/a)^2(1+|\log(q/a)|))\), and above this value it is \(O(a)\), costing at most \(C g a(1+|\log a|)\) in all. By (S4) and the 1-Lipschitz bound in Section 8 we may also replace \(L_*\) by \(F\), at cost \(O(g)\). Integrating \(dq/q\) gives the second formula of (S3) since \(F(1+|\log F|)\) is uniformly bounded.

## S2.1 An order-of-limits test for the literature

**Proved for the direct ring.** At \(\zeta=1\), with \(a=2^{1/3}\), the substitution \(q=a q', u=a u'\) in the *unexpanded* integral is exact and gives, in terms of \(r_s\),
\[
 R_*(r_s,1)=\tfrac12 R_*(2^{-4/3}r_s,0).
 \tag{S5}
\]
Indeed \(\kappa L_*/q^2=(\kappa/(2a)) L(q',u')/(q')^2\), and \(a^5/(2a)^2=1/2\). Thus the coefficient for the direct ring with exactly one occupied spin species is \(2^{-7/3}\lambda_1^a(0)\). Similarly the insertion in (S3) has coefficient \(2^{-4/3}\lambda_1^b(0)\) by \(u=at\) in (S1).

**Refuted for the direct ring at fixed \(\zeta=1\).** In [Loos and Gill 2011, Eqs. (20), (22), (24)–(29)](https://arxiv.org/pdf/1104.0498) the authors reject (22) in favor of (24) for the ferromagnetic value of the ring contribution. Equation (22) follows from (S5), their (20), and (R), with no limiting interchange. Their (24) instead gives the **left limit of the coefficients** for \(\zeta<1\). Indeed (S1) and dominated convergence give
\[
 \lim_{\zeta\uparrow1}\sum_a D_a-\left.\sum_a D_a\right|_{\zeta=1}
   =\frac{\alpha}{\pi^4}\left(\frac{2^{1/3}}2\right)^2
       \int_0^\infty\frac{dt}{(1+t^2)^2}
   =\frac{\alpha 2^{-1/3}}{8\pi^3}.
 \tag{S6}
\]
For the minority term this uses \(F(a_{\rm min}t)\to2^{1/3}/2\). The majority term is continuous. \(J_*\) is continuous by changing \(u=at\) in each of its summands and using \(S\in L^1\). Thus the nonzero difference in their (29) is real. It belongs to the limit through gases with *positive* minority density. In particular, (S5) and their (24) cannot both describe the direct ring at exactly zero minority density. The comparison functional's logarithmic coefficient at the endpoint is
\[
 \left.\Lambda_*\right|_{\zeta=1}
 =\frac{2^{-4/3}\alpha}{4\pi^3}
       \left(\frac{13\pi^2}{12}-12\log 2-\tfrac12\right).
\]
The \(+\tfrac12\) in [Loos and Gill 2016, (33b)](https://arxiv.org/pdf/1601.03544) gives the iterated limit. **Numerical.** The two coefficients are approximately \(0.0031249753\) and \(0.0047922466\), respectively, as checked by [spins.py](audit/spins.py). 

**Refuted for the fixed endpoint of the many-body expansion by the two bounds.** The direct-integral test (S5) alone would not fix the many-body answer. By (S2) and (V1) the full ground-state coefficient at \(|\zeta|=1\) is exactly the first value above, with \(-\tfrac12\) inside the parentheses. The formula in (33b) holds for the limit of the full coefficients through \(|\zeta|<1\). The distinction persists for sequences with a subextensive count of the missing spin, since their box limits obey the same bounds.


**Computer-assisted (certified) for the comparison integrals and coefficient formulas.** In [OneSpin.lean](lean/OneSpin.lean) the variables of `ring1` are \(x=q/2,u\) as in the seed. The variables of `ins1` are \(q,u\), with `momentumP` of Section 6.3. The two unexpanded identities `ring_scale` and `ins_scale` give (S5) and \(I_*(r_s,1)=I_*(r_s/(2a),0)\). The latter uses \(a^2/4=1/(2a)\), including the Jacobian. The theorems `direct_limit` and `direct_exclusion` prove (22) and exclude (24) for \(R_*\). Here `enhancedDirect` is \(\alpha(\pi^2+6)/(96a\pi^3)\). The analogous results `endpoint_bound`, `endpoint_limit` and `excludes_enhanced` apply to \(R_*+X+I_*\).

[SpinJump.lean](lean/SpinJump.lean) starts from (S1) with \(u=at\) and \(u=bt\) in the two insertion terms. It takes any positive radii \(a_i,b_i\le2\) tending to \(c=2^{1/3},0\), respectively. These hypotheses include every sequence of partial polarizations tending to 1. For example, `dPart a b` is the integral in \(D_a\) without \(\alpha/\pi^4\). The theorem `minority_limit` proves convergence of `dPart` for the smaller ball to \(\pi/(8c)\). Then `direct_jump` and `coefficient_jump` prove convergence to the larger expressions for the direct and full coefficients in (S1), respectively. Finally `differs` gives the exact difference (S6) for the sum. The [replay](audit/spin_lean.out) does not use (S2) or (V1). The passage to (S1) from two occupied species and the estimates for the Hamiltonian are written proofs.

# S3. Variational proof of (S2)

**Proved.** We describe all changes to [U1–U10](UPPER.md). They also yield a different way to take the box limit for the upper estimate in the unpolarized problem. Constants here may depend on the fixed positive radii. Use the same mesh, energy units, particle cutoff \(R\) and floor \(\lambda\) as U1. The hole ball and outer shell for spin \(\sigma\) have radii \(a_\sigma\) and \(a_\sigma<|p|\le R\), respectively. A zero spin species is absent. Let \(n\) be the **total** number of electrons in this cell, so \(n/V=\rho_*+O_\zeta(h)\). Let \(\mathcal H\) be the direct sum over the present spins of the real rectangular matrix spaces of U1. Use \(X=\bigoplus X_\sigma\) and similarly for \(C,H,P\), with the same physical multiplier \(U\) in both sectors and different spatial compressions. Each trace of products of such matrices is a sum over the present spins. The operators that are functions of the squeeze matrix act on \(\mathcal H\) and may mix the spins.

## S3.1 Squeeze and trial

In a single transfer block take the **union with spin labels** of the lunes, with the corresponding gaps \(D_i\) as in U2. Replace the \(4v_k\) in the square root of \(S\) by \(2v_k\), and make the same substitution in \(\varepsilon_k-1\). All definitions (U3) stand. The right side of (U4) now has coefficient \(v_k\). In (U5) the first three prefactors are halved, and \(b_i\) has the same formula with the new \(W_k\). The unscreened bound in (U6) is now \(A^0_{ij}=v_k/(D_i+D_j)\). This follows by substituting \(v_k/2\) in U2, with \(\mathbf1\) on the union of the two lists. It matters that the screening denominator includes both spins before restriction of a quadratic term to a single spin.

Estimates (U7)–(U9) hold with constants depending on the radii. Indeed, in a ball of radius \(a\) use \(i=a i', k=a k'\), \(D=a^2(D'+\lambda/a^2)\) with \(D'\) the unfloored unit-radius gap. The volume factor is \(a^3\). The response lower bound for small transfers follows from the slice of the largest ball. The row and column variances of each rectangular component only use diagonal entries in its own labels. In the proof of (U9) the same change of scale applies to the gap integral. Fixed thresholds in large-momentum bounds can be increased to, for example, 10.

Use \(\gamma_T\) on \(\mathcal H\) and the cutoff of U4 for the operator norm of the block diagonal matrix, the maximum of the two component norms. Now take one exterior product of \(\binom{I_d}{iX_\sigma}\) in each sector and their tensor product. Thus the overlap and its derivative are
\[
 f=\prod_\sigma\det(I_d+Y_\sigma^*X_\sigma),\qquad
 K=(I_d+Y^*X)^{-1}Y^*.
\]
Although the factors may be different, each determinant is positive on the chosen balls, by continuity along radial scaling and invertibility. The log overlap has leading term \(\langle X,Y\rangle\). In (U13)–(U15) remove the factors \(1/2\) in the Hessian and throughout the resolvents. The joint covariance is unchanged in terms of (U3). The \(O(b^2)\) Hessian estimate still holds, with a possibly larger fixed constant. The Schatten estimates follow by adding the bounds on each block, and the proof for the boundary applies unchanged since the maximum is 1-Lipschitz and the dimension grows polynomially. This proves (U16)–(U19) for the new law.

## S3.2 Energy calculation and estimates

In (U2) take second quantization on the direct sum. The sea subtraction adds \(\operatorname{tr} H^2\) inside the braces. The differential in (U20) is now
\[
 i(x_C-\partial_C)+\partial_{M X}-i\partial_{F_C}.
\]
This follows by differentiating one top-block determinant per spin. The active square \(D_C^2-\|C\|_2^2\) in U5.1 gives \(-\langle C,TC\rangle f-\partial_{(I_d-T)C}^2 f\) after the two integrations. The Hessian cancellation uses the changed (U4). The result is \(-\tfrac12\sum v_k\langle\mathbf1,T_k\mathbf1\rangle\), equal to the integral in (U21) with the new \(\varepsilon_k\). The other terms, in units \(v_U/2\), are
\[
 \begin{split}
 &\langle C,F_C\rangle+2(x_C-\ell(C))\ell(F_C)-\ell(F_C)^2\\
 &\quad+2\ell(XH^2-CC^*X-PXH)-2\ell(XC^*XC^*X)\\
 &\quad+2\operatorname{tr}K C K F_C+\operatorname{tr}K F_C K F_C
       +\ell(MX)^2-\operatorname{tr}K M(X) K M(X)\\
 &\quad+{\bf1}_{\rm inactive}[-\ell(C)^2+\operatorname{tr}K C K C].
 \end{split} \tag{S7}
\]
Indeed, the mixed derivative in U5.2 is unchanged, the square of the derivative in \(F_C\) doubles, and the trace part of every Hessian now has coefficient \(-1\). The inactive square is \(-(\ell(C)+\ell(F_C))^2\) after combination.

The changes of fixed constants preserve all the estimates U6.1–U6.3. In (U26) let the first shell, \(s=1\), contain all particle momenta with modulus below 2 in the smaller-momentum variable, using (U16) on it. The other endpoint then lies in a ball of radius 2 about the shift. The term \(H\) in (U27) vanishes once \(|k|>2\max a\). More explicitly, (U28) uses the sum of the sizes of the two lunes. The matrix \(E=BC\) is spin diagonal in orbital space and its components are weighted shifts with row weights computed from the union. The directional derivative of \(XKX\) has last term \(-XKEKX\), and its three quadratic terms are exactly (U29). Formula (U30) is summed separately over spins since it is a single trace. Hence the **three surviving terms are exactly (U31)**, with the new definitions. For the mover estimate (U32), \(M_{lk}\) is the direct sum of the shifts in (U33). Positive comparison with \(A^0\) uses the entire union. The sum inside the absolute square in U7.1 is the sum of the scalar overlaps for each spin. For \(r\) small compared to the smallest positive radius, apply the ray proof to each after rescaling by \(a\), multiplying the integration time by \(a^2\). The overlap bound for each is \(O_\zeta(V r^2(1+T_*))\). The proof of U7.1 only needs \(|k||l|\ge r^{5/2}\), which is imposed in the unscaled variables. The remaining bounded shells away from zero require only (U34). This gives the same total error \(O_\zeta(Vg^3)\).

In (U37)–(U39) sum the displayed formulas over quadruples of a **single** spin, and use \(\sigma_F\) computed from the hole ball of that spin. This follows because each surviving trace has all its indices in one spin. In \(Q_3\) the \(BC\) entry uses \(b_i\) summed over both spin lists as above. The hole involution is within the same spin and the proof of (U38) works verbatim, since \(v_q A^0(k)=v_k A^0(q)\). The continuum exchange integral from \(X_h\) now has weight \(a^3/2\) on each copy of \(X\), by the halving of \(A^0\) and the homogeneity \(9-2-2-2=3\) in the three momenta. These weights add to one. The tails and positive remainders are estimated by (S) and (E) of the notes after the same change of scale.

For (U40) take one half the sum of that formula over the present spins. This gives (U41), since each entry integral in \(A,N\) has its prefactor halved and \(v_k\) is unchanged in the energy. The interior transfer range ends at \(R-\max a\). Substitution of the momenta scaled by \(a\) in each term gives
\[
 \varepsilon_k(ru)\ \longrightarrow\ 1+\kappa L_*(r,u)/r^2,
 \qquad
 \Pi_1^h(k,ru)\ \longrightarrow\ g P_*(r,u)/\pi^3
\]
under the continuum and floor replacements in U9. For the second formula there are six momentum dimensions, a potential of degree \(-2\) and two denominators of degree \(-2\) each. The frequency ratio is \(u/a\). The quadrature bounds of U9 hold term by term with the new fixed sphere radii, including in the estimate for the outer screening weight, as all the denominators still have the common floor. The small- and large-\(r\) integrals obey the same bounds by (S4) and Section 7 applied to each spin separately. Thus the periodic comparison per electron in scaled units gives an upper bound
\[
 g^2 e_{{\rm FS},*}+g^2(R_*+X+I_*)+O_\zeta(g^3).
 \tag{S8}
\]
Here the first two sea integrals in U10.4 acquire factors \(\sum a^5/2\) and \(\sum a^4/2\), respectively.

## S3.3 Arbitrary prescribed populations in neutral cubes

In the structure factor proof U10.1 use the direct sum of the transition projectors with \(iX\) in place of \(iX/\sqrt2\). The transition second moment is now
\((\operatorname{tr}U\Gamma)^2+\operatorname{tr}\Gamma U(I_d-\Gamma)U\)
with rank \(n\) in the full space. The same gradient and translation argument gives (U43). The warp of U10.2 therefore changes (S8) by \(o(g^3)\). We detail how to accommodate any required spin ratio without altering the orbitals in an incomplete Fermi shell.

At fixed \(g\) put \(m=\lfloor (N/n)^{1/3}\rfloor\), \(d=N-m^3n\). Divide the scaled physical cube into \(m^3\) cells of side \(\ell=(N/(\rho_*m^3))^{1/3}\). Then \(d=O(n m^2)\) and \(d<m^3\) for all sufficiently large \(N\) at fixed \(g\). Take \(d\) cells with \(n+1\) particles and the others with \(n\). In a face-adjacent path through the cells, assign the extra particle to step \(j\) when
\(\lfloor jd/m^3\rfloor-\lfloor(j-1)d/m^3\rfloor=1\). Such a path is obtained by alternating the direction of traversal in successive rows and reversing the entire planar path on successive layers.

For regular cells dilate the warped cell by \(\ell/L=1+O_\zeta(h)+o_{N\to\infty}(1)\). The error from this dilation is covered by U10.3, taking the limit at fixed \(g\). The same-spin counts of the regular cell differ from \(n(1\pm\zeta)/2\) by \(O_\zeta(nh)\). Initially put all \(n+1\) cells aside as fillers. In the remaining cells the total spin count can be corrected by changing at most \(O_\zeta(h)m^3+o_{N\to\infty}(m^3)+1\) further cells into fillers. Indeed to decrease the plus count replace complete cells by all minus, then replace one with the necessary partial count. To increase, interchange the two signs. For two present species the number available for conversion in either direction is at least a positive multiple of \(n\). With only one species present, start all cells with that sign and convert in the only required direction. This proves the count, with the initial \(d\) fillers also included in the little-oh term. In assigning the initial fillers one can first put in the prescribed proportion rounded to the nearest integer, or all available particles of a sign if a count is exhausted.

For each filler use plane-wave Slater determinants of the required counts, with all momenta bounded by a fixed constant, followed by the same warp and dilation. There are enough orbitals by the ball count. Their kinetic energy per particle is bounded, their one-body density has the same ramp profile times the cell density, and their connected Coulomb energy is nonpositive by the exchange formula \(-\sum_\sigma|\Gamma_\sigma(x,y)|^2\) for the connected density. The error of all replacements per particle is bounded above by \(O_\zeta(h)+o_{N\to\infty}(1)\), using (S8) as the common upper estimate for regular cells.

Finally the divergence field of U10.3 controls the difference from **each cell's own mean**. There is now another density difference, constant in each cell with integral \(\varepsilon_j=\lfloor jd/m^3\rfloor-\lfloor(j-1)d/m^3\rfloor-d/m^3\). For this use flux \(b_j=\lfloor jd/m^3\rfloor-jd/m^3\) across the face leading from cell \(j\) to cell \(j+1\), and zero flux on unused faces. Since \(b_0=b_{m^3}=0\), the outward fluxes sum to \(\varepsilon_j\). Give each used face the constant normal field corresponding to this flux, and interpolate each coordinate component affinely between the two faces perpendicular to its axis. This yields the desired constant divergence, matching normal components and a bound \(C/\ell^2\) on the field. Its squared norm per particle is \(O(\ell^{-4})\). The Fourier estimate in U10.3 for the sum of the fields controls all Hartree terms, including those between cells. The antisymmetrization and core approximation are as in U10.3. Taking \(N\to\infty\) first gives (S8) in the limsup for the scaled physical energy. Divide by \(g^2\) and apply (S3) at the fixed polarization to prove (S2).


# S4. A lower comparison and a joint limit near equal populations

**Proved (written proof).** Here we retain a shorter argument for a weaker lower comparison. The sharp proof uses S4.1 up to the pressure step and bypasses (S11). In this section let \(e^-_{c,*}\) and \(e^+_{c,*}\) be respectively the liminf and limsup in the box limit on the left of (S2), along any prescribed population sequence there. Let
\[
 T(r)=A\log r+C+\lambda_1 r\log r,\qquad
 \zeta=(\rho_+-\rho_-)/\rho .
\]
For each fixed \(\zeta\), including either endpoint, the lower comparison is
\[
 e^-_{c,*}(r_s)\ \ge\ \frac12\sum_{a>0} a^3 T(r_s/a)-O_\zeta(r_s).
 \tag{S9}
\]
Here and in (S2) the constants are uniform on any compact subinterval of \(-1<\zeta<1\). The sum weights in (S9) add up to one. In particular, uniformly for \(|\zeta|\le1/2\),
\[
 \begin{split}
 e^-_{c,*}(r_s)&\ge T(r_s)-K(r_s+\zeta^2),\\
 e^+_{c,*}(r_s)&\le T(r_s)+\frac{\zeta^2}{12\pi^2}|\log r_s|
      +K(r_s+\zeta^2+\zeta^4|\log r_s|).
 \end{split}\tag{S10}
\]
Thus **for \(\zeta=o(\sqrt{r_s})\) the two-sided limit in the question holds with the same \(A,C,\lambda_1\)** after subtracting the actual polarized \(e_{{\rm FS},*}\) at each density. Equivalently one can subtract the instantaneous \(A_*\log r_s+C_*\), with limiting coefficient \(\lambda_1\). Both assertions hold for either box limit above, with the volume limit first. For \(|\zeta|\le K_0\sqrt{r_s}\), the remainder after the leading two terms is \(O_{K_0}(r_s|\log r_s|)\). For fixed nonzero polarization (S9) need not match even the leading logarithm of (S2).

## S4.1 The pressure argument for (S9)

In L1–L3 take the two seas of radii \(a_\sigma\). If a radius is zero take that sea empty, even at zero momentum. Change the kinetic tangent to
\[
 K=T_{\rm kin}-\langle T_{\rm kin}\rangle_F-
      \sum_\sigma a_\sigma^2(\mathcal N_\sigma-N_{0,\sigma})/2 .
\]
For each positive radius take \(\mu_\sigma=(1-\lambda)a_\sigma^2/2+\sigma_{a_\sigma}(a_\sigma)\), where \(\sigma_a\) is (L2) integrated over the ball of radius \(a\). Take \(\mu_\sigma=-1\) if the sea is empty. The operator \({\cal H}\) has the new chemical potentials and the same distinct-particle \(W_v\) including both spins.

For clarity, (L4) retains its form with this \(K\), \(\rho_h\) the total sea density, and \(\mathcal N,N_0\) the totals. In (L5) the band count \(CVd\) uses the sphere about the corresponding Fermi surface, or the ball of radius \(\sqrt{2d}\) for an empty sea. In the first line of (L6) the internal occupation is of the same spin only. The field identities conserve spin, so a contraction between a particle and a hole of identical momentum and spin remains impossible. The dyadic bound (L7) also holds with different spheres in the two fields, using the band count on each. The large-\(r\) bound (L8) uses \(|p|\ge r-2^{1/3}\). All holes still lie below 2, and (L9) and the absorption inequalities use only these bounds. In (L11) replace the tangent term by the sum of the individual tangents, using
\[
 \mu_{*,\sigma}=\mu_\sigma+\lambda a_\sigma^2/2+J_0\rho_h
              -l_0/(2V)-\tfrac12\int_{q\ne0}l_q .
\]
In (L12) the kinetic and exchange moments change to \(\rho_*g^2 e_{{\rm FS},*}\), by scaling the individual balls. The nonzero small-mode sea density bound holds by the shell count in each ball. The large number and momentum sectors, particle-number tangent errors and the padding argument of L3 work unchanged, using that the sum of the particle numbers of each spin divided by \(N\) tends to \(a_\sigma^3/2\). At fixed \(g\), even if the number of particles in an asymptotically absent spin is unbounded, its fraction tends to zero, sufficient for the finite chemical-potential term.

It remains to check the replacement for (L3). Use the time discretization of (L14) with the two respective one-body operators. Let \(D_\sigma\) be the single-species determinant of the evolution, including its free determinant. Then the pressure is bounded above by
\[
 \frac{1}{\cal V}\log |\mathbb E_{\gamma_v} D_+D_-|+O(g^{10})
 \ \le\ \frac1{2{\cal V}}\sum_{\sigma}\log\mathbb E_{\gamma_v}|D_\sigma|^2+O(g^{10}).
 \tag{S11}
\]
The first bound follows from the same finite tensor expansion, with a positive trace before absolute values. The second is Cauchy–Schwarz. Each right-hand expectation is exactly the conjugate-pair trace of L4 for a **single** radius, doubled. This uses the change to the absolute square at the beginning of the pressure argument. A bound on just the physical balanced pressure would not suffice for this step.

For \(a>0\), set \(p'=p/a,\ L'=aL,\ g'=g/a,\ \beta'=a^2\beta,\ \Delta'=a^2\Delta\). The kinetic and Fock parts divided by \(a^2\) have precisely the unit-radius form, with \(\sigma_a(p)/a^2=\sigma_{g'}(p')\) where the right side denotes (L2) with coupling \(g'\). The field divided by \(a^2\) has at each time covariance with new multiplier \(v'_{q'}=a v_{a q'}\), since \(\Delta' V'=a^5\Delta V\). Thus the support begins at \(g'\), with \(m'=m/a,\ B'=B/a\). The pressure estimates of T1–T6, D1–D6 and P1–P8 apply in these variables, giving
\[
 {\cal V}^{-1}\log\mathbb E|D_\sigma|^2
 \le -\langle{\cal H}_{a,a}\rangle_{F_{a,a}}/V
       -a^3\rho_*g^2 T(r_s/a)+O_\zeta(g^3),
\]
where \({\cal H}_{a,a}\) denotes the same operator with the same spin \(\sigma\)'s chemical potential in both sectors, and \(F_{a,a}\) fills that same radius twice. Indeed \(\beta' V'/{\cal V}=a^5\) and \(a^5(g')^2=a^3g^2\). Here one uses the actual upper bound on the right side of (L15), obtained by (T2), (T16)–(T18) and (T22), before passing to the physical ground state. All powers in (L1) in primed variables have only bounded constant changes for \(a\) in a positive compact interval. The gap floor in T1–T3 can be taken equal to \(1/\beta'\), the two thresholds in (T11),(T15) equal to \((g')^{.51},\sqrt{g'}\) and the auxiliary high cutoff equal to \((g')^{-.69}\). The thermal error in (T16) uses \((\beta')^{-2}=O((g')^3)\). The shell bounds, operator comparisons, and strict exponent gains in D1–P8 are unchanged. The mesh with \(n_t\) common and even can be chosen polynomially large uniformly over these radii.

For an empty sea the conjugate-pair trace contributes \(O(g^{10})\) per space-time volume. Indeed its first-order transfer Hamiltonian has kinetic and number term \((1-\lambda)T_{\rm kin}+\mathcal N\) and interaction
\[
 \frac{1}{2V}\sum_q v_q
  [(\rho_{q,+}-\rho_{q,-})^*(\rho_{q,+}-\rho_{q,-})-\mathcal N]
\]
compressed after forming the distinct-particle operator. This follows by the opposite signs of the Gaussian insertions. The interaction is bounded below by \(-C g B\mathcal N\), so the Hamiltonian is at least \((T_{\rm kin}+\mathcal N)/2\). By eigenvalue comparison the log trace divided by \({\cal V}\) is at most \(2\beta^{-1}\int_p e^{-\beta(1+|p|^2/2)/2}\) plus the negligible time error from (L14), as asserted.

Finally the half-sum of the doubled sea values is precisely the sea value of \({\cal H}\), since \(v_0=0\) and the exchange is within a spin. This proves (L3) with \(\mathcal B\) replaced by the weighted sum in (S9) times \(\rho_* g^2\). The preceding localization gives (S9).


## S4.2 Expansion about equal populations

**Proved.** The uniformity of (S2) on a compact subinterval follows from S3. Indeed the radii then lie in \([a_0,2]\) for \(a_0>0\). The rescaled meshes and gap lower bounds in S3.1 change by bounded factors, the small-transfer split in S3.2 can be made at a fixed small multiple of \(a_0\), and the two counts available for conversion in S3.3 are at least \(c(a_0)n\). The errors in (S3) are already uniform, and the terms from \(\log a\) at positive radii are bounded there. We verify the coefficient estimates needed for (S10).

Put \(F_a(u)=a f(u/a)\), \(L_a(q,u)=aL(q/a,u/a)\). Then \(\partial_a F_a=a^2/(a^2+u^2)\), by differentiating \(f\). Scaling \(\int F_a^2\) and using \(\sum a^3=2\) gives
\[
 A-A_*=\frac3{4\pi^3}\int_0^\infty(F_{a_+}-F_{a_-})^2\,du
      =\frac{\zeta^2}{12\pi^2}+O(\zeta^4).
 \tag{S12}
\]
Indeed the difference is \(2\zeta/[3(1+u^2)]+O(|\zeta|^3/(1+u^2))\), by taking two more derivatives of the displayed derivative on compact radius intervals, and \(\int_0^\infty(1+u^2)^{-2}du=\pi/4\).

We show \(C_*=C+O(\zeta^2)\), including through the point \(q=2a\). In the definition of \(C_*\), substitute a single full \(L_a,F_a\), set the exchange term to \(a^3X\), and take the corresponding \(A_a=a^3 A\). The resulting expression equals \(a^3(C-A\log a)\). This follows by changing \(q,u\) to \(a q',a u'\). The log of \(F_a\) contributes \(+a^3 A\log a\) and the changed step at \(q'=1/a\) contributes \(-2a^3 A\log a\). The average of these expressions differs from \(C\) by \(O(\zeta^2)\). For the \(F^2\log F\) term the error in passing from the average to the expression with \(F\) is also \(O(\zeta^2)\), since \(F_a\asymp(1+u^2)^{-1}\), and the second derivative of \(x^2\log x\) between the two values is \(O(1+\log(1+u^2))\).

For the remaining integral we have to bound
\[
 \int_0^\infty\frac{dq}{q}\int_0^\infty
 \left|(L_{a_+}-L_{a_-})^2-
    {\bf1}_{q\le1}(F_{a_+}-F_{a_-})^2\right|du\ \lesssim\ \zeta^2 .
 \tag{S13}
\]
Indeed the difference between the average of squares and the square of the average is a quarter of the square of the difference. For \(u>0\), the slice formula of Section 2 gives
\[
 \partial_a L_a=\frac{a}{2q}
     \log\frac{(a+q/2)^2+u^2}{(a-q/2)^2+u^2}.
\]
To check this, integrate \(t/(t^2+u^2)\) against the difference of the two positive parts of \(a^2-(t\mp q/2)^2\) divided by \(2q\), changing the slice variable by the factor \(a\). The derivative of that difference is \(2a\) on the interval \((|a-q/2|,a+q/2)\) and zero elsewhere on the positive axis, up to endpoints. Differentiation is justified by the uniform bound on the difference quotients and compact support for fixed \(q\). For \(q\le1/2,\ |\zeta|\le1/2\), the same derivative formula is \(a\) times an average of \(t/(t^2+u^2)\) on a symmetric interval about \(a\), with \(t\) bounded away from zero. Its difference from \(\partial_a F_a\) is at most \(Cq^2/(1+u^2)\) by the second derivative in \(t\). For \(1/2\le q\le5\) the logarithmic formula is bounded by \(C(1+\log_+(1/u))/(1+u^2)\), using the difference of the log arguments for \(u>1\). For \(q\ge5\) the bound is \(C/(q^2+u^2)\) by \(\log(1+x)\le x\). Integrating the derivatives between the two radii proves (S13). In the small region factor the difference of squares, and in the last region use \(\int_0^\infty(q^2+u^2)^{-2}du=O(q^{-3})\). This proves the assertion for \(C_*\).

Similarly \(\Lambda_*=\lambda_1+O(\zeta^2)\). In \(J_*\) change \(u=at\) in each \(S\) term, leaving \(a F(at)S(t)\). Both this expression and those of the \(D_a\)'s can be differentiated twice in \(\zeta\) with integrable majorants. Indeed \(F_b(at)=a F_{b/a}(t)\) and all radius derivatives up to order two are bounded on these compact intervals by \(C/(1+t^2)\). Use \(S\in L^1\) and symmetry in the two spins.

Inserting these estimates in (S2) proves the upper part of (S10), since \(r_s|\log r_s|\) is bounded. In (S9) the constant change \(-A\sum a^3\log a/2\) is \(O(\zeta^2)\), and the change in the logarithmic term of order \(r_s\) is \(O(r_s\zeta^2(1+|\log r_s|))\) by the same symmetry. This proves the lower part, and division gives the stated joint limits.

**Proved with the full lower estimate.** Applying (V2) in place of (S9) gives, uniformly for \(|\zeta|\le1/2\),
\[
 e^\pm_{c,*}-T(r_s)=\frac{\zeta^2}{12\pi^2}|\log r_s|
          +O(r_s+\zeta^2+\zeta^4|\log r_s|).
\]
In particular if \(\zeta/\sqrt{r_s}\to t\) then
\[
 \lim_{r_s\downarrow0}\frac{e^\pm_{c,*}-A\log r_s-C}{r_s\log r_s}
      =\lambda_1-\frac{t^2}{12\pi^2}.
\]
Here one still takes the volume limit first at each prescribed polarization and uses its own sea. With the instantaneous polarized leading terms the coefficient tends to \(\lambda_1\) for any \(\zeta\to0\).

**Numerical.** [near_balance.py](audit/near_balance.py) tests (S11), (S12), the derivative through the two edges of the slice, and the radial majorants for (S13).

