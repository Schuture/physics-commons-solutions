# Additional control with the stationary variational principle

**Status.** Proved comparison of Euler theories. The requested benchmark is (22). There is a useful second question: would pairing still matter if one used the **same** macroscopic variational principle to compute the stationary current? The answer is yes. In fact the stationary variational value at HDR's reservoir bias agrees with (33) through sixth order and departs from the flowing-sign result (22). This distinction matters when attributing the difference entirely to initial-state memory.

## Homogeneous equilibrium fluctuations

Use the unpaired local equilibrium rate of [Doyon, Perfetto, Sasamoto & Yoshimura, SciPost Phys. 15, 136, §§3–4](https://scipost.org/10.21468/SciPostPhys.15.4.136/pdf). Their §4.2 discusses assumptions for identifying the homogeneous result with BFT and their §5 treats low cumulants. We evaluate the two mathematical prescriptions separately.

For the spatially homogeneous input \(m_0\) of (22) at bias \(\lambda\), take \(f_k\) independent across signs in (34), with cost
\(\langle\int{\cal D}(f_k\Vert m_0(k))du\rangle\)
on the full line of rapidities. That is the usual Yang–Yang relative free energy after the same change of coordinates as (6)–(9), since the homogeneous drive giving \(m_0=N(l_0)\) is \(Kp(l_0)-l_0\). Denote the supremum of the transfer objective at \(\beta=\lambda\) by \(U\). This concerns an Euler-scale signed current. No claim about equality to an ordered quantum transfer is needed.

For each measurable \(\sigma(k)=\pm1\), solve
\[
 a_\sigma=\lambda+K b_\sigma,\qquad
 b_\sigma=\sigma\Phi_0(\sigma a_\sigma),\qquad
 \Phi_0(u)=\log(1-m_0+m_0 e^u).
\]
For positive \(\lambda\), iterate on \(0\le a_\sigma\le B\), where \(B\) is the log-odds increase from the larger reservoir to that reservoir at density multiplied by \(e^{\lambda/2}\). This is invariant since \(B=\lambda+K\Phi_R(B)\) and \(0\le \sigma\Phi_0(\sigma z)\le\Phi_R(z)\) there. The map is a strict contraction by the common decaying envelope. Uniqueness among bounded solutions follows by the secant estimate. Negative \(\lambda\) follows by reflection and exchange of reservoirs as in [global-sign.md](global-sign.md). Then
\[
 U=\sup_\sigma \langle v b_\sigma\rangle.                               \tag{U1}
\]
Indeed at fixed \(k\) the source \(a_\sigma I_y\) has integrated pressure
\(\max\{ y\Phi_0(a_\sigma),-y\Phi_0(-a_\sigma)\}\). The choice \(\sigma=\operatorname{sgn} y\) realizes the maximum by convexity. For any trial profile, solve with that actual sign. By (12), cancellation against \(y=v+Kq\) gives objective at most \(\langle v b_\sigma\rangle\). Conversely for any chosen sign let \(f=N(l_0+a_\sigma I_y)\) and solve for \(y\). The equation is
\[
 y=v+K\big[N(l_0+a_\sigma)[y]_++N(l_0-a_\sigma)\min(y,0)\big],
\]
a contraction on bounded corrections to \(v\) by a common envelope. It attains at least the chosen value since its pressure takes the maximum. This proves (U1). It includes particles whose transfer direction changes when the state is tilted.

In fact only signs \(\sigma(k)=\operatorname{sgn}(k-q)\) need be considered. Indeed the displacement of every finite-cost trial is \(y=v+K(m y)\) for a filling \(m\) obtained by averaging it along the transfer segment. As in [cutoff.md](cutoff.md), this filling has finite first absolute moment. Hence the velocity has exactly one zero. The maximum is attained by compactifying \(q\) by the two endpoints, using the secant estimate and dominated convergence as in (D1). At any maximizer with \(\lambda\ne0\) the sign must agree almost everywhere with that of the constructed \(y\), by strict convexity of the pressure. Thus \(q\) is finite and equals the zero of \(w_{N(l_0+\sigma a_\sigma)}\).

## Strict comparisons at arbitrary fields

For every finite nonzero real field one has
\[
 U> f_{\rm dyn}>g,\qquad U>f_{\rm fixed}>g.                            \tag{U4}
\]
The lower comparisons were proved in [global-sign.md](global-sign.md). For the upper ones take \(\lambda>0\) by reflection. Suppose \(a=\lambda+K b\), with \(a>0\) bounded and \(-\Phi_0(-a)\le b\le\Phi_0(a)\). Use the same trial \(f=N(l_0+a I_y)\) as for (U1). Its objective exceeds \(\langle v b\rangle\) by
\[
 \big\langle \max\{y\Phi_0(a),-y\Phi_0(-a)\}-y b\big\rangle\ge0,
\]
by the same cancellation. In (G2) with \(t=\lambda\), \(b=C_\lambda(a)\) lies in this interval, strictly inside it on the strip swept by the moving zero. Indeed the log-odds path as a function of accumulated charge runs with slope \(-1\) then \(+1\) there, spending positive length on each slope. Since \(y\) has only one zero this gives strict improvement over \(f_{\rm dyn}\).

For the fixed rule use \(a=a_S\), \(b=S\Phi_0(S a_S)\). If \(y\) agreed in sign with \(S\) almost everywhere then \(y=w_{N(l_0+S a_S)}\). But this last numerator is strictly positive at zero. In fact by §3 of [global-sign.md](global-sign.md), \(a_S\) is at least the paired solution of (20). Thus the final filling exceeds or equals the even paired final filling on the positive axis and is at most that filling on the negative one, with strict inequality on the initial discrepancy strip. The dressing difference identity gives a strictly positive difference of the two numerators everywhere. This contradiction proves the other strict gain. For negative \(\lambda\), reflection takes a transfer to its negative, exchanges the reservoirs and preserves the initial entropy, proving the claim for both signs.

## The bias used for the interval comparison

Write \(S=\operatorname{sgn} k\). The term at \(\sigma=S\) in (U1) is \(f_{\rm fixed}\). We show
\[
 0\le U-f_{\rm fixed}=O(|\lambda|^{10}),\qquad
 U-g=\tfrac12{\cal C}\lambda^6+O(|\lambda|^7),\qquad
 U-f_{\rm dyn}=\tfrac1{12}{\cal C}\lambda^6+O(|\lambda|^7).             \tag{U2}
\]
For the first estimate subtract the equations for \(\sigma\) and \(S\), linearizing by the **secant of the fixed \(S\)** between \(a_S\) and \(a_\sigma\). Write \(m_{\rm sec}\) for this secant filling. The extra source in the \(b\) equation is
\[
 r_\sigma=-S\,{\bf1}_{\sigma\ne S}
             [\Phi_0(a_\sigma)+\Phi_0(-a_\sigma)] .
\]
The bracket is nonnegative and \(O(\lambda^2\chi)\). The same transposition as (28) gives
\[
 \langle v b_\sigma\rangle-f_{\rm fixed}
   =\langle w_{m_{\rm sec}} r_\sigma\rangle,\qquad
 \|a_\sigma-a_S\|_\infty=O(\lambda^2).
\]
In particular \(m_{\rm sec}=N(l_0+S a_S)+O(\lambda^2\chi)\). By (27)–(28) for the fixed path, \(a_S-a=O(|\lambda|^5)\), where \(a\) is the paired solution of (20). The difference \(l_0-l_S\) in the notation of (27) is supported in \(|k|\le C|\lambda|\), of size \(O(|\lambda|)\). Thus the velocity numerator dressed with \(N(l_0+S a_S)\) differs uniformly by \(O(|\lambda|^5)\) from the one dressed with the **even** \(N(l_S+S a)\). This follows by applying the difference identity of (26), using \(\chi=O(k^2)\) and the odd velocity numerator \(O(k)\) in the strip. Hence \(w_{m_{\rm sec}}\) is within \(O(\lambda^2)\) of an odd function of sign \(S\) and magnitude at least \(2|k|\). A positive gain is possible only for \(|k|\le C\lambda^2\), and is bounded by
\(C\lambda^4\int_0^{C\lambda^2} k^2\,dk\).
This is uniform in \(\sigma\), proving the first assertion. The others follow from (25).

## Control without any partitioning

There is a clean diagnostic of this second distinction in a smooth homogeneous gas. Keep the initial input even, independent of \(\lambda\), for example \(n\) of (1), and compare the same three **current** theories at field \(\lambda\) with no preparation bias. More generally suppose the even analytic logit-shift data satisfy the bounds of [thermodynamics.md](thermodynamics.md) with \(\chi(k)=A k^{p_*}+O(k^{p_*+2})\), \(p_*=0\) or \(2\), \(A>0\). This includes a smooth filling strictly between zero and one at the origin with rapidly decreasing tails. Define
\(C_* = A h(0)^2 M b_*^{p_*+2}/(2\pi)\)
with (23) evaluated in that gas. Let \(J_S,J_U,J_B\) be the fixed-sign, stationary variational and flowing-sign currents' log generators, respectively. Then
\[
 \begin{split}
 J_U-J_S
 &=C_*\lambda^{p_*+4}\int_0^1 x^{p_*}(1-x)\,dx+O(|\lambda|^{p_*+5}),\\
 J_B-J_S
 &=C_*\lambda^{p_*+4}\int_0^1 x^{p_*}(1-x)^3\,dx+O(|\lambda|^{p_*+5}).
 \end{split}                                                           \tag{U3}
\]
This illustrates how an identification based on low orders can fail. In particular even without pairs the two Euler rules differ already in the fourth-order coefficient for \(p_*=0\).

To prove (U3) take \(\lambda>0\), since reflection gives evenness. In (U1) the secant dressing now has
\(m_{\rm sec}=n+\lambda\chi S h+O(\lambda^2\chi)\) uniformly, because \(a_\sigma=\lambda h+O(\lambda^2)\) for every choice. The transposed velocity is \(Mk+\lambda\Gamma+O(\lambda^2)\) for \(|k|=O(\lambda)\) and has sign \(S\) outside this sector. The pressure bracket is \(\lambda^2\chi h^2+O(\lambda^3\chi)\). For an upper bound keep only the positive gain and for a lower bound switch precisely on \(-\lambda b_*<k<0\). Both give the first integral with \(k=-\lambda b_* x\) and the indicated remainder. For the BFT path the zero starts at 0 and moves to \(-\lambda t b_*+O(\lambda^2)\) by the derivative in §2 of [stationary.md](stationary.md). Its log-odds mismatch relative to the same integrated charge in the fixed-sign path is \(2\lambda h(0)(t-x)_++O(\lambda^2)\) on the strip. Hence the residual (27) is \(\lambda^2\chi h(0)^2(1-x)^2+O(\lambda^3\chi)\) there. The transposed weight has the same leading \(Mk+\lambda\Gamma\) since both integrated charges are \(\lambda h+O(\lambda^2)\). Integrating and bounding the \(O(\lambda^2)\) endpoint strips just as in (30) proves the second integral.

## Resolving a much smaller difference

**Proved.** There is an unusually close match between the unpaired maximum and the fixed bare sign under the bias used in this problem. It arises from the **final** zero moving only at fifth order away from the bare zero. Define the positive constant
\[
 A_F=\frac{2}{3}\frac{\alpha H_0^2 b_*^3}{2\pi},\qquad
 E_F=A_F\langle R(0,k)^2\chi(k)|w(k)|\rangle
       +\frac{\alpha H_0 M b_*^4}{4\pi}R(0,0).
\]
In the notation of (22)–(30) the zero of the final numerator is
\[
 \kappa_F=-\frac{E_F}{M}\lambda^5+O(\lambda^6)
 \quad\text{for the fixed rule},\qquad
 \kappa(1)=-\frac{4 E_F}{5M}\lambda^5+O(\lambda^6)
 \quad\text{for BFT}.                                                   \tag{U5}
\]
Consequently
\[
 \boxed{\quad U-f_{\rm fixed}
       =\frac{\alpha H_0^2 E_F^4}{24\pi M^3}\lambda^{22}
        +O(|\lambda|^{23}).\quad}                                      \tag{U6}
\]
In particular an agreement test against an unpaired stationary optimization at moderate cumulant order would have very little power to distinguish its sign rule from (33). The actual paired correction has a much lower order.

**Proof.** Take positive \(\lambda\). For the fixed path \(A_1=a_S\), (27)–(30) give
\[
 A_1-a=R_{\bar m} r=A_F \lambda^5 R(\cdot,0)+O(\lambda^6)
\]
uniformly. Indeed on the swept strip \(k=b_*\lambda x\) the leading residual is \(2\lambda^2 H_0^2\chi\), and \(\int_0^1 2x^2\,dx=2/3\). Endpoint regions of width \(O(\lambda^2)\) contribute \(O(\lambda^6)\) here. For the flowing path replace 2 by \(1+x^2\), giving \(8/15\) in place of \(2/3\), thus \(4A_F/5\). Freezing the kernel at the unbiased input and at second argument zero costs \(O(\lambda^6)\) by bounded derivatives and the resolvent identity.

Compare the final numerator to the odd one at the paired final filling \(N(l_S+S a)\). The log-odds difference is the sum of \(S(A_1-a)\) and (30) at \(t=1\). By the dressing difference identity the former gives
\(A_F\lambda^5\langle R(0,k)^2\chi|w|\rangle\)
at zero for the fixed case. For the latter the leading integral is
\[
 \lambda^5 R(0,0)\frac{2\alpha H_0 M b_*^4}{2\pi}
       \int_0^1 x^3\,dx.
\]
For the flowing case the integral uses \(x^4\), multiplying the answer again by \(4/5\). Errors are \(O(\lambda^6)\) for both terms. Indeed the paired numerator on the strip is \(Mk+O(\lambda^2)\), all logistic secants are \(\chi(1+O(\lambda))\), and replacing the final resolvent by \(R\) costs a uniform relative order in the estimate. The final slopes of the numerators are \(M+O(\lambda)\) near zero. This proves (U5).

Now consider a maximizer of (U1) with cutoff \(q\), the zero of its own final numerator. Initially \(q=O(\lambda)\) by dressing the \(O(\lambda)\) shifts. Changing the fixed sign only between \(0,q\) gives
\[
 \|a_\sigma-a_S\|_\infty=O(\lambda^2 |q|^3)
\]
by the residual in the proof of (U2). Hence the two final velocity numerators differ by \(O(\lambda^2 |q|^3+\lambda |q|^4)\) uniformly. For this estimate use the dressing identity, bounding the direct sign difference on the strip by \(C\lambda\chi\) times the fixed final numerator of size \(O(|k|+\lambda^5)\) there. Thus \(q=O(\lambda^5)\) on the first pass, and substituting this back gives \(q=-\lambda^5 E_F/M+O(\lambda^6)\).

The secant in (U2) differs in filling from \(N(l_0+S a_S)\) by at most \(C\chi\lambda^2 |q|^3\). Therefore on the switched interval the transposed weight is \(Mk+\lambda^5 E_F+O(\lambda^6)\), while the bracket is \(\lambda^2 H_0^2\alpha k^2(1+O(\lambda))\). Substitution in (U2) and \(\int_0^1 x^2(1-x)\,dx=1/12\) give (U6). Negative fields follow by exchange and smooth dependence of the equilibrium constants on the density.
