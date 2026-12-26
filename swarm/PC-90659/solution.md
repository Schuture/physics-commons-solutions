**Proved by a written argument, with milestone 1 also computer-assisted (certified).** For the balanced Dirichlet gas, taking the thermodynamic limit first, I obtain \(\big|e_c(r_s)-A\log r_s-C-\lambda_1 r_s\log r_s\big|\le K r_s\) for all sufficiently small \(r_s>0\), using the exact constants below and treating the posted decimals as rounded. This proves milestones 1–3. Sections 1–6 give a separate proof of milestone 1 using quantitative choices in the seed, with a Lean certificate for exponent \(1/6653\). The sharper proof compares the Hamiltonian from both sides with a common integral. Sections 2 and 7–8 evaluate it, Section 9 and [UPPER.md](UPPER.md) use a superposition of Slater determinants for the upper estimate, and Section 11 and its four linked parts use a finite thermal pressure for the lower estimate. Section 10 gives existence of the thermodynamic limit at any fixed spin fraction, both bounds at that fraction, and a formula uniform through the transition to full polarization. Section 12 lists limitations and tests.

# 1. Normalizations and inputs

**Proved, including inputs credited to CMZ.** Write
\[
 k=k_F,\quad g=1/k=\alpha r_s,\quad z=\log(1/g),\quad
 c=\frac{g}{(2\pi)^3},\quad \nu=\frac{8\pi}{3},\quad
 \alpha=(4/(9\pi))^{1/3}.
\]
A constant implicit in \(\lesssim\) is independent of the density, the volume and the translation of the upper trial grid. All statements with such constants concern sufficiently small \(g>0\). Use the \(N/2,N/2\) sector with \(N\) even, \(L^3=N/\rho\) and the neutral Dirichlet Hamiltonian of CMZ [(1)–(3)](https://arxiv.org/pdf/2612.34140), with the full interaction and no constraint on the electronic density. Their Theorem 1.1 gives finiteness and existence of \(e\) in these boxes. In the supplied source this is `Jellium.finite_thermodynamic_limit`, line 8843 of `files/gmb/Solution.lean` (called S below). The definitions in `challenge/Jellium.lean` implement unit-cube dilation with kinetic coefficient \(1/(2L^2)\), Coulomb coefficient \(1/L\), and background charges \(-N,N^2/2\). Spin permutations act isometrically in the full Sobolev norm by permuting the gradient components. Thus spin antisymmetrization preserves convergence of smooth core approximations. Pair forms are continuous under this convergence by the Hardy bound on p. 2 of CMZ. In particular the core formulation gives the stated energy. I subtract \(3k^2/10-3k/(4\pi)\).

Use the ring integral of CMZ (4)–(5) with both spin species counted in the polarization. Put \(f(u)=1-u\arctan(1/u)\) for \(u>0\). The constants in `challenge/JelliumGMB.lean` are
\[
\begin{split}
 A&=(1-\log 2)/\pi^2,\qquad X=(\log 2)/6-3\zeta(3)/(4\pi^2),\\
 B_{\rm lw}&=A\left(\log(4\alpha/\pi)-\tfrac12\right)
       +\frac{3}{\pi^3}\int_0^\infty f^2\log f\,du,\\
 B_{\rm fm}&=\tfrac14+
     \frac{-11/6-(8/3)\log 2+2(\log 2)^2}{\pi^2},\qquad
 C=B_{\rm lw}+B_{\rm fm}+X .
\end{split}
\]
See CMZ (7), (38), (68), (70) and the evaluation just after (70), or S `direct_ring_constant` and `continuumExchange_value`. I use these evaluations of absolutely convergent integrals. I do not infer a rate by choosing a density-dependent tolerance in Theorem 1.1.

**Proved, reduction.** The inputs used for the independent power rate in Sections 4–6 are the following two inequalities *before fixing the schedules*. The exact statements and their hypotheses are accessible as ordinary mathematical formulas in S. Line numbers refer to the unchanged file.

* S 45328–45341, `BandPartition.normalized_physical_lower`, gives (L) in Section 4 below. Its mesh hypothesis is `AdmitsMeshes` (S 44153) with `Admissible` (S 43860–43889). This is the combination of CMZ Proposition B.7, Proposition B.10, Lemmas B.11 and 3.5, and (29). It applies to every sufficiently fine mesh at **fixed** density and cutoffs, with an allowed window for each mesh. It includes the removal of the Gaussian split and the sea errors.
* S 57971–57987, `UpperGrid.SoftWindow.physical_comparison`, gives (U) in Section 5. Its hypotheses are `Admissible` (S 52195), `Regular` (S 55593), `Control` (S 56493) and `Comparison` (S 57329), and two uniform scalar bounds. This combines CMZ (37), Proposition C.9 and Lemmas C.10–C.11(i). The physical box limit here is at fixed local design. In particular the odd-square copy construction and the Dirichlet warp have already been taken to the thermodynamic limit. See also CMZ Section 4.3.

The proofs of those inputs, including their normalization, are reused. Below I verify the hypotheses and calculate the errors anew. Propositions B.12 and C.12 describe CMZ's particular choices. Applying their asymptotic conclusions directly to other choices would not suffice. Every new design is defined for **all** large real \(z\). No estimate below needs a density-uniform rate in the thermodynamic limit.

# 2. Direct ring through the logarithm at order \(r_s\)

**Proved.** With \(\kappa=4g/\pi\), \(x=|q|/(2k_F)\) and \(u=|\omega|/(k_F|q|)\), let
\[
 \ell_x(t)=\frac{(1-(t-x)^2)_+-(1-(t+x)^2)_+}{4x},\qquad
 R_x=\int_0^\infty \ell_x(t)\frac{t}{t^2+u^2}\,dt,\quad
 S_x={\bf1}_{x\le1/2}f .
\]
CMZ (67) is
\[
 e_{\rm ring}=\frac6{\pi^3}\int_0^\infty dx\int_0^\infty du\,G_\kappa(x,R_x),\qquad
 G_\kappa(x,v)=\frac{8x}{\kappa^2}
  [4x^2\log(1+\kappa v/(4x^2))-\kappa v].
\]
The term with \(S_x\) is \(A\log r_s+B_{\rm lw}+O(g)\) by (68) (the absolute error is at most \(2\kappa A/3\)). The integral of \(-(R_x^2-S_x^2)/x\) including \(6/\pi^3\) is \(B_{\rm fm}\) by (69)–(70). Thus the remaining integrand is \(P(x,R_x)-P(x,S_x)\), where \(P(x,v)=G_\kappa(x,v)+v^2/x\). We have
\[
 \partial_v P=\frac{2v}{x}\frac{\kappa v}{4x^2+\kappa v},\qquad
 0\le P(x,v)\le\frac{\kappa v^3}{6x^3}\quad(v\ge0).
\]
The support length of \(\ell_x\) in \(t>0\) is at most 2 and \(0\le\ell_x\le t\), so \(0\le R_x\le2\). The square moment in \(u\) is bounded uniformly by CMZ (69) and the bounds following it. Hence \(x>1/2\) costs only \(O(\kappa)\).

For \(0<x\le1/2\), the difference \(R_x-f\) is concentrated at the two sides of \(t=1\). For \(h(t)=t/(t^2+u^2)\), substitution of \(t=1+xy\) gives
\[
 R_x-f=x\int_{-1}^1 (L(y)+xM(y))h(1+xy)\,dy,\quad
 L(y)=(1-y)/2-{\bf1}_{y<0},\qquad M(y)=-(1-|y|)^2/4.
\]
Here \(L\) is odd a.e., \(M\) is even, \(\int yL=1/6\), and \(\int M=-1/6\). The first three derivatives and \(h\) are bounded by \(C_0/(1+u^2)\) on \([1/2,3/2]\), by differentiating the rational function. Taylor expansion to degree two with the odd terms integrated out gives
\[
 R_x-f=\tfrac{x^2}{6}(h'(1)-h(1))+O(x^4/(1+u^2))
      =-\frac{x^2}{3(1+u^2)^2}+O(x^4/(1+u^2)).
\]
For \(x<\sqrt\kappa\) the derivative bound \(4/x\) now makes the integrated difference \(O(\kappa)\). On \(\sqrt\kappa\le x\le1/2\), uniformly for \(0\le v\le2\),
\(\partial_v P=\kappa v^2/(2x^3)+O(\kappa^2/x^5)\).
Integrating in \(v\) from \(f\) to \(R_x\), the replacement of \(v^2\) by \(f^2\) costs \(O(\kappa |R_x-f|^2/x^3)\). Thus
\[
 P(x,R_x)-P(x,f)
   =-\frac{\kappa f^2}{6x(1+u^2)^2}
      +O\left(\frac{\kappa x+\kappa^2/x^3}{1+u^2}\right).
\]
The error integrates to \(O(\kappa)\), and \(\int_{\sqrt{\kappa}}^{1/2}dx/x=-\frac12\log\kappa-\log2\). Finally
\[
 I=\int_0^\infty\frac{f(u)^2}{(1+u^2)^2}du
 =\int_0^{\pi/2}(\sin t-t\cos t)^2dt=\frac{\pi(\pi^2-6)}{48}
\]
by \(u=\cot t\) and two integrations by parts. Consequently
\[
 \boxed{e_{\rm ring}=A\log r_s+B_{\rm lw}+B_{\rm fm}+
 \frac{\alpha(\pi^2-6)}{24\pi^3}\,r_s\log r_s+O(r_s).} \tag{R}
\]
Indeed the logarithmic contribution is \(\kappa\log\kappa\,I/(2\pi^3)\). This calculation concerns only the direct functional.


# 3. Two quantitative exchange estimates

**Proved.** All momenta in this section are in Fermi units. Use CMZ (38), S 29094–29161, 29451 and the variables
\[
 D=\{(q,p,w): |p|,|w|\le1,\ |p+q|,|w+q|>1\},\quad
 q'=q+p+w,\quad r=|q|,\quad t=|q'|,
\]
\[
 d_q(p)=(|p+q|^2-|p|^2)/2,\qquad
 H=d_q(p)+d_q(w)=q\cdot q',\qquad K=\frac{{\bf1}_D}{r^2t^2 H}.
\]
The kernel is defined to be zero off \(D\). On \(D\) both radii are positive and \(H>0\). Then \(X=(3/(32\pi^5))\int K\), with Lebesgue measure in nine variables. The linear involution \(J(q,p,w)=(q',-w,-p)\) has absolute determinant one, preserves \(D,H,K\), and interchanges \(r,t\). In particular an estimate in the direct coordinates can also be applied in the alternate coordinates. Write \(u=d_q(p)/r,\ v=d_q(w)/r\).

For \(0<r\le4\) the longitudinal coordinate \(u=p_\parallel+r/2\) lies in \((0,3]\) and the transverse area is at most \(2\pi r u\), by subtracting the two disks as in CMZ Lemma B.8(i). Cauchy–Schwarz gives \(K\le{\bf1}_D H^{-3}\). Thus for any nonnegative measurable \(F\),
\[
 \int K F(r,u,v)\,dp\,dw\le
 \frac{4\pi^2}{r}\int_0^3\!\int_0^3
     \frac{uv}{(u+v)^3}F(r,u,v)\,du\,dv. \tag{S}
\]
For every \(u>0\), \(\int_0^\infty uv/(u+v)^3\,dv=1/2\).
For \(r\ge4\), \(d_q(p)\ge r^2/2-r\ge r^2/4\) and similarly for \(w\). Hence \(K\le8{\bf1}_D r^{-6}\) there. We obtain, for \(0<b\le1,\ T\ge4\),
\[
 \int K<\infty,\quad
 \int_{r\le b}K\lesssim b^2,\qquad
 \int_{r>T}K\lesssim T^{-3},\qquad
 \int_{r\le4,\,\min(u,v)\le b}K\lesssim b . \tag{E}
\]
The same estimates hold with \(J\) applied. More generally, replacing \(b\) in the last inequality by \(b(r)\ge0\) costs at most a constant times \(\int_0^4 r b(r)\,dr\).

### 3.1 Lower cutoff

**Proved.** Write \(X_{\rm ann}\) for S `Exchange.annularExchange` or CMZ (29). Its integrand relative to \(K\) has the multiplier
\[
 F(r)F(t)\frac{H}{H+4g_h},\qquad
 F(r)={\bf1}_{Q<r\le R}
      \big(e^{-r^2/(4B^2)}-e^{-r^2/(4m^2)}\big).
\]
For \(0<m\le B,\ 0<Q\le1,\ R\ge4,\ 0<g_h\le1\), all three factors are between zero and one. By \(1-e^{-y}\le y\), (E) and symmetry, \(1-F(r)\) and \(1-F(t)\) together cost \(O(Q^2+R^{-3}+R^2/B^2+e^{-Q^2/(4m^2)})\). For the last factor one may discard \(r\le Q\) and \(r\le4,\min(u,v)\le Q\) at cost \(O(Q)\). Then \(H\ge Q^2\), including at \(r>4\), and the loss is at most \(4g_h/Q^2\). Hence
\[
 0\le X-X_{\rm ann}\lesssim
 Q+R^{-3}+R^2/B^2+e^{-Q^2/(4m^2)}+g_h/Q^2 . \tag{E-}
\]
A stronger estimate replaces \(Q+g_h/Q^2\) here by \(Q^2+g_h(1+|\log g_h|)\). Indeed use (S), integrate in \(v\) first, and bound \(4g_h/(H+4g_h)\le\min(1,4g_h/(ru))\). The remaining integral is bounded by \(C\int_0^4 r\,dr\int_0^3\min(1,4g_h/(ru))\,du\). Splitting at \(u=4g_h/r\) gives the stated bound (at \(r\ge4\) the loss is \(O(g_h)\)).

### 3.2 Upper envelope

**Proved.** The upper comparison uses the following particular integral \(X_z\) of CMZ Lemma C.11(i), S 56702–56713. Round \(q,p,w\) separately to a grid of spacing \(d\), obtaining \(\hat q,\hat p,\hat w\). Each error in norm is at most \(3d\), and \(\hat q'=\hat q+\hat p+\hat w\) has error at most \(9d\). Put \(\hat t=|\hat q'|\), \(D_0(y)=||y|^2-1|/2\), and
\[
 \hat h_1=D_0(\hat p+\hat q)+D_0(\hat w),\qquad
 \hat h_2=D_0(\hat w+\hat q)+D_0(\hat p).
\]
Use \(B_z=1+2\eta\) if
\[
 Q<\hat t\le R,\qquad
 \hat h_1,\hat h_2\ge \kappa_0\hat t, \tag{B}
\]
and \(B_z=2\beta_{\rm env}\) otherwise. Here \(\kappa_0\) denotes the upper grazing slope and \(0\le\beta_{\rm env}\le20,\ 0\le\eta\le1\). With \(\chi(a,b)=\min(4,|a|^2/|b|^2)\) (zero at \(b=0\) in S), the price is
\[
 X_z=\frac{3}{32\pi^5}\int K\,\chi(q,\hat q)\chi(q',\hat q')B_z.
\]
In particular the band test applies to the *alternate* transfer. Its exact gaps before rounding are \(d_{q'}(-w),d_{q'}(-p)\) on \(D\), since the four endpoints straddle the sphere.

Suppose \(0<Q\le 1/2,\ R\ge8,\ 9d<Q,\ 0<\kappa_0\le1/4\), with \(d\) sufficiently small. The radial failure of (B) is contained in \(t\le2Q\) or \(t>R/2\). Since \(|p|,|w|\le1,\ r\le t+2\), the elementary inequality
\[
 |D_0(y+e)-D_0(y)|\le |e|(|y|+|e|/2)
\]
gives errors at most \(100(1+t)d\) in each alternate gap. For \(t\ge4\) the exact gaps are at least \(t^2/4\), so the slope condition holds for small \(d\). For \(0<t<4\) its failure implies \(\min(u,v)\circ J\le\kappa_0+510d/t\). The variable-threshold version of (E) gives \(O(\kappa_0+d)\) for its integrated price. Finally \(|\chi(q,\hat q)-1|\lesssim\min(1,d/r)\) and the analogue for \(t\) hold by splitting at radius \(18d\) and using the bound 4 on the clip. Both cost \(O(d)\) by (S) and the large-radius bound. All multipliers are uniformly bounded, so
\[
 |X_z-X|\lesssim\eta+Q^2+R^{-3}+\kappa_0+d. \tag{E+}
\]
The bounds (E−) and (E+) provide the missing rates in the two dominated-convergence arguments. Even using \(T^{-1}\) for the outer tail and \(b^{1/2}\) for the last term of (E) would suffice for the choices below. The latter follows from \(uv/(u+v)^3\le(uv)^{-1/2}\).


# 4. Lower bound for the full energy

**Proved.** In fact the lower bound obtained here is
\[
 e_c\ge e_{\rm ring}+X-O(g^{19/1000}z).
\]
This section uses \(y=g^{1/2000}\) so every entry in the schedule is an integer power. The key is to pay for the large powers of the bin count in the *number* estimate as well as in the scalar remainder. Parameters have the meanings of CMZ Section 3.6, with \(g_h\) the hard floor (the field `LowerChoice.g` in S, distinct from \(g\)).
\[
\begin{array}{c|rrrrrrrrr}
 &m&b_{\rm low}&U_{\rm hi}&B&Q&R&W_{\rm box}&s_0&M\\ \hline
 \text{power of }y&1019&40&-22&-2000&825&-26&-90&1019&0\\
\end{array}
\]
\[
\begin{array}{c|rrrrrrrrrrr}
 &b_0=\delta&\gamma&g_h&a_0&\beta=\eta&\tau&\epsilon_{\rm ex}&u_{\rm reg}&\theta_{\rm reg}&v\\ \hline
 \text{power of }y&38&2100&2200&660&240&40&40&540&120&2000
\end{array}
\]
Take \(t_0=\delta/2\) (the field `t`), and put
\[
 c_H=\frac{(1+g_h/\gamma)e^{b_0}}{1-\delta},\quad
 \lambda_S=\frac{(1+2\gamma/s_0)e^{b_0}}{1-\delta},\quad
 c_S=[1+3(\eta+\beta c_H)]\lambda_S^2.
\]
If the mesh is admissible the lower input reads
\[
 e_c\ge(c_S+c_H-1)(e_{\rm ring}-M_Q)+X_{\rm ann}
    -\frac{E_{\rm bulk}}{\nu g^2}-\frac{k}{3\pi B^2}-\frac{3km^2}{2\pi},
 \qquad 0\le M_Q\lesssim g/Q^2. \tag{L}
\]
Here \(M_Q\) is S `matchingCost` from CMZ Lemma B.11(i). The lower and upper \(Q,R\) need not agree.

### 4.1 Mesh and smoothness conditions

**Proved.** The positive parameters satisfy \(m\le b_{\rm low}\le U_{\rm hi}\le B,\ Q\le b_{\rm low},\ Q\le R,\ 5Q\le1,\ 2Q\le M=1,\ g_h\le1/4,\ \delta<1,\ \gamma<s_0,\ u_{\rm reg},v\le1,\ R\ge4\) for small \(g\). The three lower constraints on \(\lambda_S\) follow from its displayed product, since both factors are at least one. For each fixed such \(g\) take every mesh \(h>0\) small enough that
\[
 h\le \min(W_{\rm box},m,Q),\qquad 100h\le \min(2Q,g_h,u_{\rm reg},v)
\]
and the one-sided `ExchangeMesh` condition at \(\epsilon_{\rm ex}>0\) holds. The latter is possible by S 34581 `band_exchange_threshold`, applied with the fixed endpoints \(b_{\rm low},U_{\rm hi}\), as at S 45245. Choose \(n_F=\lfloor W_{\rm box}/h\rfloor+1\) for the Fejér cutoff. Then \(W_{\rm box}\le hn_F\le2W_{\rm box}\). All remaining estimates are uniform under these restrictions.

### 4.2 The three nontrivial smallness hypotheses

**Proved.** In this section \(O(y^j z^l)\) for a strictly larger \(j\) beats any fixed log power at a smaller \(j\). We give all dominant terms. Constants from the fixed operator inequalities may be suppressed, including the fixed factor \(32\pi\) in `capCharge`. Let \(L_b=1+\lfloor b_0^{-1}\log(1/\gamma)\rfloor=O(y^{-38}z)\). The number of mode classes is \(4L_b\), of gap pairs \(L_b^2\), and the squared four-class count is \((4L_b)^8\). The *dyadic* hard-band count is \(O(z)\) by S 11726. The three soft prices (S 41713–41718, 42443–42444) satisfy
\[
 C_{\rm stat}\lesssim cQ/(m^2s_0)=O(y^{-232}),\quad
 \mu\lesssim c^2/(m s_0^2)=O(y^{943}),\quad
 p_*\lesssim c/(m^2s_0)=O(y^{-1057}).
\]
We used \(1-\delta\ge1/2\). Thus the **static** price \(3(\eta+\beta c_H)(1+2C_{\rm stat})=O(y^8)\) is below one.

For the **kinetic** price write \(S(b,A')\) and \(L(b,A')\) for `sourceError` and `linearFactor` with kernel cap \(A'\) and hard gap \(g_h\), using \(b\) as denominator scale. By the definitions (S 13547–13548 and 14208, or the full substituted expressions S 45028–45085),
\[
\begin{split}
 S(b,A')&\lesssim (A')^2(b^{-4}+z^2 b^{-3}+z+(b g_h)^{-1}),\\
 L(b,A')&\lesssim A'(b^{-2}+z^2 b^{-1}+z).
\end{split}
\]
With \(b=Q\) the four exponents in the first line for \(A'\asymp c\) are \(700,1525,4000,975\), respectively. Hence \(S(Q,O(c))=O(y^{700})\), \(L(Q,O(c))=O(y^{350})\), \(L(m,O(c))=O(y^{-38})\). For \(A'\asymp c/\tau\) and \(b=b_{\rm low},R\), the first line is \(O(y^{1680})\), \(O(y^{1746})\), respectively. Thus
\[
\begin{split}
 k_0&\lesssim (c_H+a_0^{-1}+\beta^{-1})S(Q,O(c))+
    (\eta+\beta c_H)L_b^4 L(m,O(c))=O(y^{40}+y^{50}z^4)=O(y^{40}),\\
 \kappa_{\rm kin}&=k_0+O\big(L(Q,O(c))+\tau[2+S(b_{\rm low},O(c/\tau))+S(R,O(c/\tau))]\big)
   =O(y^{40}).
\end{split}
\]
The regular radius \(R_{\rm reg}=3hn_F\asymp y^{-90}\). The zero modes \(w_{\rm reg}(0),w_{\rm hi}(0)\) are nonnegative and bounded by \(\pi c/b_{\rm low}^2=O(y^{1920})\), \(\pi c/U_{\rm hi}^2=O(y^{2044})\) respectively. The near and far shell costs of S 35125–35128 are bounded by constants times
\[
 u_{\rm reg}+\sqrt{u_{\rm reg} R_{\rm reg}^3}+\theta_{\rm reg}=O(y^{120}),\qquad
 \frac{R_{\rm reg}^3+R_{\rm reg}^6/\theta_{\rm reg}}{u_{\rm reg}}=O(y^{-1200}).
\]
Consequently \(d_0\), twice the regular zero mode times the far cost, is \(O(y^{720})\) and \(\kappa_{\rm kin}+d_0+t_0\le\delta\).

For the **number** price the soft mass \(Q^3 c/m^2\) is \(O(y^{2437})\). Using \(\gamma,g_h\le Q\) and \(R\ge4\), the joint portion of `pricedNumber` is bounded by
\[
 C L_b^8\mu\big((1+\eta^{-1}) Q^2+a_0 Q R^3\big)
     =O\big((y^{2049}+y^{2046})z^8\big)
\]
because the exponents are \(-304+943-240+1650\) and \(-304+943+660+825-78\). The additional `bandNumber` is bounded (S 43075–43078, 43231–43233) by a constant times
\[
 Q^3c/m^2+c b_{\rm low}+cU_{\rm hi}^2/(hn_F)+c\epsilon_{\rm ex}
             +w_{\rm reg}(0)O(y^{120})+w_{\rm hi}(0)
        =O(y^{2040}).
\]
Indeed the leakage exponent is \(2000-44+90=2046\). These are sums of nonnegative quantities. Including \((1-\delta)\gamma+\kappa_{\rm kin}g_h\) gives \(0\le q_*\lesssim y^{2040}\le t_0v\) for sufficiently small \(y\), since \(t_0v=y^{2038}/2\). This proves all the mesh hypotheses in (L).

### 4.3 Scalar costs

**Proved.** The expression S 45276–45281 for \(E_{\rm bulk}\), after division by \(\nu g^2\), gives the following bounds. The velocity cutoff is \(2e^{b_0}s_0\), and the census has just one mode-class count. The direct-tail estimates are CMZ Lemma B.11(ii).

| Term | Bound up to an absolute constant | Order |
|---|---|---|
| Grazing | \(g^{-2} c s_0^2\log(1+Q^2/m^2)\) | \(y^{38}z\) |
| Mixed | \(\beta^{-1}Q^2\) | \(y^{1410}\) |
| Census | \(g^{-2}(1+\eta^{-1})Q^8 L_b p_*^2\) | \(y^{208}z\) |
| Two remaining direct tails | \(\tau^{-1}[(Q/b_{\rm low})^4+R^{-3}]\) | \(y^{3100}+y^{38}\) |
| Thin shell | \(g^{-2}t_0v^2\) | \(y^{38}\) |

Also \(c_S,c_H\ge1,\ c_S+c_H-2=O(y^{38})\), \(M_Q=O(y^{350})\), \(k/B^2=y^{2000}\), \(km^2=y^{38}\). The exponential in (E−) decays faster than any power because \(Q/m=y^{-194}\). The other terms there are \(O(y^{825}+y^{78}+y^{3974}+y^{550})\). Since (R) implies \(e_{\rm ring}=O(z)\), (L) proves the claimed lower bound.

In CMZ Section 3.7 it was \(b_0=\delta=z^{-2}\) that left a \(z^{-1}\) loss against \(e_{\rm ring}\), with \(M_Q=O(z^{-512})\) also nonalgebraic in \(g\). Changing just the direct inflation would be insufficient. In particular the census and the charge bound above use the new cutoffs simultaneously.


# 5. Upper bound for the full energy

**Proved.** This is a different design. For the remainder of this section use \(Y=g^{1/200000}\). Write \([j,l]\) for an \(O(Y^j z^l)\) bound and \([j]\) for \([j,0]\). The exponents of different factors add in a product. In a sum retain the smallest \(j\) and, at that \(j\), the largest \(l\). We use positive comparable expressions (or explicitly given lower bounds) when taking reciprocals.

For physical comparison (S 57971) we need the normalization error \(\delta_H\) and local residual \(\mathcal R\) bounded uniformly over shifts. Put \(\Lambda=k^2d^3/\nu\) and let \(E_{\rm quad}\) be `continuumError` of S 57862–57868. The upper input, with any uniform upper bounds on \(\delta_H\) and \(\Lambda\mathcal R\) used on the right, reads
\[
 e_c-e_{\rm ring}\le (1+\delta_H) X_z+\Lambda\mathcal R+
 \frac{k^2}{\nu}E_{\rm quad}. \tag{U}
\]
Only the local residual has a \(d^3\) in its conversion factor. We use
\[
\begin{array}{c|rrrrrrrrr}
 &d&a&Q&\gamma=\mathrm{fee}&b=\kappa_0&U&\epsilon&\theta&R-8\\\hline
 \text{power of }Y&100284&100011&81600&100096&41&99900&100&948&-20
\end{array}
\]
and
\[
 N_c=\lceil Y^{-960}\rceil,\quad W_c=\lceil Y^{-124}\rceil,\quad
 M_c=2\lceil Y^{-166}\rceil+1,\qquad \nu_c=\lceil Y^{-200000}\rceil .
\]
These are local pair degree, DFT margin, DFT side and minimum bin count. They are fixed while taking the physical thermodynamic limit. Set
\[
 \Delta=dM_c,\quad r_o=R+2,\quad s_{\rm skin}=40(r_o+4)\Delta,\quad
 \zeta=200(r_o+4)\Delta+\gamma,\quad C_{\rm gap}=(r_o+5)^2 .
\]
As in CMZ Section 4.5, \(\gamma,b,\zeta,s_{\rm skin},C_{\rm gap}\) are the auxiliary floor, bin step, padding, skin and cap. These parameters and the following estimates are the same at every shift. We verify the full scaling calculation, since changing \(R\) alone in an already evaluated error bound need not be legitimate.

### 5.1 Geometry and quadrature

**Proved.** Each ceiling is between its argument and twice that argument. In particular \(\Delta\asymp Y^{100118}\).
The guard \(G_d=30(r_o+4)d\) is \([100264]\), the trim \(2s_{\rm skin}+G_d\) is \([100098]\), and \(\zeta+\gamma\) is \([100096]\).
The inequalities for `Admissible` follow from \(\Delta\le1,\ r_o\ge1\), the definitions of skin and padding and \((r_o^2+1)/2+\zeta\le C_{\rm gap}\). For `Regular` and `Comparison`,
\[
 d/a=[273],\quad \Delta/a=[107],\quad W_c/M_c=[42],\quad
 (\zeta+\gamma)/a=[85],\quad
 \frac{G_d+3\kappa_0d}{\kappa_0 a}=[212].
\]
Here and below equality with brackets means membership in the stated big-O class. Thus \(4W_c+2<M_c,\ 100d\le78\Delta,\ 6d\le1,\ 100d\le2a,\ 24\Delta\le a,\ \zeta+\gamma\le a,\ G_d+3\kappa_0d\le\kappa_0 a\), and the trim is at most \(1/2\). Also \(e^b\le2,\ a\le Q,\ 8d\le Q,\ 2(Q+12\Delta)\le1,\ a\le R/2,\ Q\le R\le2r_o,\ R/2+2\le r_o\). The box radius is \(r_o+8\), so the remaining support inequalities \(Q+12\Delta\le 2(r_o+8)\), \(1+R\le3(r_o+8)\) hold. Finally \(0<\mathrm{fee}\le1/4\).

The side and all ratios inside logarithms in CMZ C.3–C.12 grow at most as powers of \(1/g\) and are at least one where used. Thus the logarithms are \(O(z)\), including the cap logarithm \(\log(C_{\rm gap}/\gamma)\). Use
\[
 L_{\max}=1+b^{-1}\log(C_{\rm gap}/\gamma)=[-41,1],\qquad
 L_{\log}=d^{-3}(1+\log(Q/a))=[-300852,1].
\]
The number of bin pairs is at most \(L_{\max}^2\).
The DFT error \(P\lesssim(1+\log(M_c+1))^3 W_c^{-1/2}=[62,3]\) by CMZ Lemma C.7(i), and
\[
 \eta=144(\Delta/a)(1+P)^2+P(2+P)=[62,3],\qquad
 \beta_{\rm env}=5(1+P)^2\le20 .
\]
Consequently (E+) gives \(X_z=X+[41]\) (absorbing the faster powers). In particular \(X_z\) is bounded.

For clarity, S 52887, 56092, 57087, 57286–57287 and CMZ Lemma C.10 use
\[
 w_F=(1+3d/a)^2,\quad p_F=e^b\left(1+\frac{G_d+2(\zeta+\gamma)}{\kappa_0 a}\right).
\]
We have \(w_F-1=[273]\), the fraction in parentheses is \([44]\), and \(p_F-1=[41]\). Thus, with the shifts already averaged,
\[
\begin{split}
 L_{\rm sparse}&\lesssim d^3\nu_c L_{\max}^2=[100770,2],\\
 L_{\rm bulk}&\lesssim 2s_{\rm skin}+G_d+L_{\rm sparse}=[100098],\\
 L_{\rm slope}&\lesssim\kappa_0^2+W_c/M_c+(w_F^2p_F-1)+(w_Fp_F-1)=[41].
\end{split}
\]
The physical quadrature error is bounded by a constant times
\[
 \frac{a^2}{g}+
 (1+R)\left(\frac{L_{\rm bulk}}a+L_{\rm slope}\log(R/a)+\frac{d}{Q-4d}\right)
 +\frac1R .
\]
The five terms have orders \([22],[67],[21,1],[18664],[20]\), respectively. This accounts for the factor \(1+R\) also on the slope and seam. The upper quadrature cost is therefore \([20]\).

### 5.2 Occupation and truncation

**Proved.** Below \(N=N_c\) is a local cutoff only. Let \(D_m\) be the mode count, \(b_{\rm bin}=\nu_c^{-1/2}\asymp Y^{100000}\), \(B_C,B_D\) the soft and hard direct budgets, \(B_{\rm mean}\) the boson number budget, \(K_{\rm bos}\) the boson kinetic budget. Here are the needed bounds. The formulas, up to constant factors, are obtained by expanding S 57999–58098, using CMZ Lemmas C.2–C.5. They do not presuppose CMZ's old exponents.

| Quantity | Bound up to constants | Order |
|---|---|---|
| \(D_m\) | \(Q^3 L_{\log} L_{\max}^2\) | \([-56134,3]\) |
| \(B_{\rm mean}\) | \((c/\kappa_0)^2 L_{\log}/a\) | \([-945,1]\) |
| \(K_{\rm bos}\) | \((c/\kappa_0)^2 L_{\log}\) | \([99066,1]\) |
| \(B_C+B_D\) | \((c^2/\kappa_0)d^{-3}(2+\log(Q/a)+\log(R/Q))\) | \([99107,1]\) |
| \(u_P\) | \(N b_{\rm bin}^2 D_m\) | \([142906,3]\) |
| \(e_P\) | \(N u_P\) | \([141946,3]\) |
| \(\eta_{\rm pr}\) | \(\sqrt{N^3 b_{\rm bin}^2 D_m(1+u_P)^{2N}}\) | \([70493,2]\) |
| \(A_P+N_P\) | \((e_P+\eta_{\rm pr})(2N+1)^2\) | \([68573,2]\) |

Indeed the argument in \(e_P=(1+2Nu_P)(1+u_P)^{2N}-1\) obeys \(2Nu_P=o(1)\), so \((1+u_P)^{2N}\le e^{2Nu_P}\le 1+4Nu_P\) for all sufficiently small \(g\). Also \(\theta B_{\rm mean}=[3,1]\to0\) and \(\theta N\ge Y^{-12}\), so the tail \(T=\exp(1-\theta N/2)\) is smaller than every fixed power of \(g\). In particular \((D_m+1)T\le1/2\), and \(T_{\rm energy}\lesssim D_m(c/a)(N+1)(2+B_{\rm mean})T\) has the same rapid decay. These check the mean, mass and probe hypotheses of `Control`. Its positivity and size hypotheses hold since \(0<\epsilon,\ 0<2U\le1,\ 0<\theta\le1\).

### 5.3 Hard correction, normalization and local remainder

**Proved.** We include the contractions since their powers change substantially with this design. The following notation matches S 55340–55343, 55610–55625, 56242–56246, 56355–56358 and CMZ Lemmas C.4–C.6. Write \(\mathcal B=3(4N+5)^3=[-2880]\), \(c_y=c/(\kappa_0 Q)=[118359]\), \(c_v=5c(1+P)^2=[200000]\). Constants in the definition of `flatPrice` give a bound by a constant times \(F(C,H,L)=C(L+1/H)\) on the ranges used. Thus
\[
\begin{array}{c|l|r}
 &\text{upper bound up to constants}&\text{order}\\ \hline
 y_1&F(c_y,Q,R)&[36759]\\
 m_1,\ v_{1h}&F(c,Q,R)+F(c_v,Q,2r_o)&[118400]\\
 v_1&F(c_v,39\Delta,2r_o)&[99882]\\
 y_0&(c/\kappa_0)\sqrt{(1+\log(R/Q))/(Qd^3)} &[8733,1]\\
 v_0&c_v\sqrt{r_o/d^3}&[49564]\\
 v_{\rm low}&c_v\sqrt{(Q+24\Delta)/d^3}&[90374]
\end{array}
\]
The three probe bounds (S `probePrice`, 55272, expanded at 58301–58313) are given up to constants by
\[
 N\left(N C Q(1+\log(L/Q))+N^2 b_{\rm bin} F_1\right)
             \sqrt{D_m(1+u_P)^{2N}}
\]
with \((C,L,F_1)=(c_y,R,y_1),(c,R,m_1),(c_v,2r_o,v_{1h})\), respectively. Both terms must be included. This gives
\[
 y_a=[105812,2],\quad m_a,\ v_{\rm hi}=[187453,2],\qquad
 v_a=2\mathcal B v_{\rm low}+v_{\rm hi}=[87494].
\]
Thus \(\delta_H\lesssim e_P+(\mathcal B y_0)^2+y_a=[11706,2]\) tends to zero, completing `Control`. The soft kinetic quantities are bounded as follows.
\[
 \begin{split}
 E_{\rm kin}&\lesssim e_P D_m^2 L_{\max}^2 Q N=[110236,11],\\
 K_s&=K_{\rm bos}+E_{\rm kin}=[99066,1],\\
 k_s&\lesssim\sqrt{N e^b(\gamma+\zeta+2Q)K_s}=[89853,1].
 \end{split}
\]
For the form error \(\mathcal F\), the eleven monomials from S `fieldRemainder`, with fixed multiplicities suppressed, have these \(Y\) exponents in order.
\[
\begin{array}{lr@{\qquad}lr}
 \mathcal B^2 m_1 y_1&149399 &m_a y_a&293265\\
 \mathcal B^2 v_1 y_1&130881 &v_a y_a&193306\\
 (\mathcal B y_0)^2 k_s&101559 &k_s y_a&195665\\
 m_a&187453 &y_a\mathcal B v_0&152496\\
 \mathcal B^3 v_1 y_1 y_0&136734 &y_0 v_0 y_a&164109\\
 v_a(\mathcal B y_0)^2&99200 &&
\end{array}
\]
Only the last attains the minimum, and carries \(z^2\). Hence \(\mathcal F=[99200,2]\).

The surface price \(S_0(T')\lesssim T'(1+T'/d^3)\) is \([-137652]\) at \(Q+12\Delta\) and \([-101052]\) at \(U\). From S 56450–56459 we get
\[
 \begin{split}
 P_s&\lesssim E_{\rm kin}+(\eta+\epsilon)B_C+c A_P S_0(Q+12\Delta)+c N_P S_0(U)
       =[99169,4],\\
 P_r&\lesssim T_{\rm energy}+v_{\rm hi}+\mathcal F+
       (1+\epsilon^{-1})c S_0(U)(N^2\mathcal B y_0)^2=[99200,2].
 \end{split}
\]
The last term in the second line has order \([106714,2]\). The linear factor \(L_0\lesssim U^{-2}+z^2/U+z=[-199800]\), by S 14208 with floor `fee`. The movement bound \(M_0\lesssim (r_o+8)(N+1)^4=[-3860]\) follows from S 58398–58407. Finally CMZ (37), S 56547–56551, gives
\[
 \mathcal R=\delta_H(B_C+B_D)+4\eta B_D+2P_s+4P_r+
             4c L_0(K_s+4B_D+\mathcal F)+c M_0.
\]
The exponents are \(110813,99169,99169,99200,99266,196140\). This is \([99169,4]\) in total. Since \(\Lambda\asymp Y^{-99148}\), \(\Lambda\mathcal R=[21,4]\). All counts were bounded for every shift at the **same** \(g\). One may use their common upper bounds in (U) before taking the average, even though the number of shifts grows with density.

**Proved, conclusion of the estimate.** Substitution in (U) gives
\[
 e_c-e_{\rm ring}-X\le O(Y^{20}+Y^{21}z^4)=O(g^{1/10000}).
\]
Combining with Section 4 and (R) proves the two-sided power estimate. In particular one may choose a common constant for both signs, absorb \(\alpha\) using \(g=\alpha r_s\), and then take all sufficiently small \(r_s\). The stronger lower estimate also holds relative to \(A\log r_s+C\). No practical value for the threshold or for \(K\) is claimed.

The old \(R=z+8\) leaves the \(1/R\) term of `continuumError`, even when the profile and the other quadrature terms are algebraically small. In the present upper design the \(1/R\) term costs exactly the target power. The retained margin in both the slope error and the profile term is one unit in the \(Y\) exponent, essential to absorb the logarithms.


### 5.4 Improving and optimizing the upper design

**Proved.** To improve on \(1/10000\), allow the bin step \(b\) and grazing slope \(\kappa_0\) to vary independently. [PRICES.md](PRICES.md) gives matching upper and lower bounds for the best simultaneous cost of the two nonnegative errors \(\Lambda\mathcal R\) and \(k^2 E_{\rm quad}/\nu\) in this particular comparison. The infimum over designs, using the worst shift as in S 57971, is comparable to \((g z^{7302})^{1/6652}\), and to \((g z^{8378})^{1/8804}\) with the two parameters tied. The upper estimates also accommodate \(\delta_H\) and \(|X_z-X|\). Sections 2 and 4 therefore give a separate proof of milestone 1 with any exponent strictly less than \(1/6652\). This optimization describes the limitations of the estimates leading to (U).

**Computer-assisted (certified).** For a pure power near this threshold the formal proof below uses \(Y_*=g^{1/6653}\) and parameters in the following table. Every decimal in the table is exact.

|Parameter or ratio|Power of \(Y_*\)|Parameter or ratio|Power of \(Y_*\)|
|---|---:|---|---:|
|\(d/\sqrt g\)|10.5006|\(a/\sqrt g\)|0.5|
|\(Q/\sqrt g\)|−649.55|\(\gamma/\sqrt g=\mathrm{fee}/\sqrt g\)|3.5002|
|\(\kappa_0\)|1.0001|\(b\)|2.0001|
|\(U/\sqrt g\)|−4|\(\epsilon\)|4|
|\(\theta\)|34.0021|\(R-8\)|−1|
|\(N_c\)|−34.0022|\(W_c\)|−4.0003|
|\(\nu_c\)|−6677.75|\((M_c-1)/2\)|−6.0004|

Round up the last two rows and keep the geometry definitions of Section 5. The proof uses the same expressions as in Sections 5.1–5.3, including the extra logarithm in the bound for \(D_m\) there. It gives
\[
 P,\eta=O(Y_*^{40003/20000}z^3),\quad
 \delta_H=O(Y_*^{1030087/2500}z^2),\quad
 \Lambda\mathcal R=O(Y_*^{20001/20000}z^4),\quad
 k^2 E_{\rm quad}/\nu=O(Y_*).
\]
The [rate list](audit/rates.out) gives powers for each expression, with the middle numerical column in units of \(1/6653\). The [first design](audit/rates_first.out) instead gives units of \(1/10000\), so multiplying its middle column by 20 converts to the \(Y\)-exponents of Sections 5.1–5.3.


# 6. Formal statement and proof certificate

**Computer-assisted (certified).** The Lean theorem `physical_jellium_gmb_power` proves `Jellium.PhysicalGMBPower` in [PowerStatement.lean](lean/PowerStatement.lean). This statement imports only the supplied `JelliumGMB`, with the original `energyPerParticle` for the two spin sectors. It existentially quantifies the fixed-density limit and requires a single \(K>0,\ r_0>0\) working on \(0<r_s<r_0\) with exponent \(1/6653\). The stronger asymmetric estimates occur in `Jellium.two_rates` of [PowerGMB.lean](lean/PowerGMB.lean), with the factor \(g^{19/1000}z\) on the lower side. For the conversion of this factor use \(z=-\log(\alpha r_s)=-\log r_s-\log\alpha\). At fixed positive density this is the same energy as in S. The Lean checker lists only `propext`, `Classical.choice` and `Quot.sound` as axioms for both results.

The build command is `bash submission/lean/check_all.sh` from the task root, with Lean 4.35.0 and the mathlib build described in the report. The program SHA-checks the three input files, compiles them from source, generates the two changed schedule modules, compiles the new power proofs and checks the two axiom lists. The supplied `Challenge.lean` containing open goals is not imported. The generator uses the detailed theorem applications from S. Its choice of exponents affects elaboration and the ability to close the goals. No exponent calculation or output of Python enters the trusted base. In particular, all 140 regenerated rate expressions must actually type-check against the *original* expressions and definitions. `PhysicalRate.lean` uses `uniform` on the joint event consisting of regularity, trial control, the norm error and the scaled energy error. It applies `physical_comparison` with \(D=E=g^{1/6653}\) for all translations at the given density. It uses `density_transfer` and `transfer` to eliminate the mesh and design variables. The resulting one-sided statements compare with the continuum ring plus continuum exchange.

Two details of the formal proof differ in strength from the earlier written auxiliary estimates. They avoid needing a quantitative theorem about an abstract dominated-convergence argument.

* `ExchangeWeight.lean` through `EnvelopeRate.lean` use an integrable cost function \(W(z)\), writing \(z\) here only for a point of \(D\). On \(D\) it is \(H^{-3}(1+r^{-1}+r^2)(1+u^{-p}+v^{-p})\) with \(p=20000/20001\), and elsewhere it is zero. In (S) the integrand with the angular weight is at most \(5(uv)^{-(1+p)/2}\), by \(u,v\le u+v\), \(u\le 3u^{1-p}\) for \(u\le3\) and \((uv)^{(1+p)/2}\le(u+v)^{1+p}\). The two separated powers remain integrable. For \(r\ge4\) the cost is bounded by \(72r^{-4}\) times the hole-pair indicator. Given \(0<a\le1/16\), either \(K\le a(W+W\circ J)\) or both coordinate triples obey \(r>a,\ ar^2\le1,\ u,v\ge a^{1/p}\ge a^2\). In the second case \(H\ge a^3\) and \(ar\le1/4\). For \(a=g^{19/1000}\) the lower hypotheses give \(Q\le a,\ aR^2\ge1,\ m\le a^2,\ aB\ge1,\ g_h\le a^4\). The two Gaussian multipliers are at least \(1-5a\) each and the gap factor at least \(1-4a\). For \(a=g^{1/6653}\) the upper hypotheses give \(1000d\le a^4,\ Q\le a/2,\ aR\ge1,\ \kappa_0\le a^{1/p}/4,\ \eta\le a\). Each rounded squared-norm error in (B) is at most \(a^3/4\), the alternate test passes, and each clip is at most \(1+3a\). In either case the one-sided loss is bounded by a constant times \(a(W+W\circ J)\). Integrating proves the required rate.
* `RingBound.lean` uses the uniform row bound on \(x\le a\) from S 27787 and its limit, and the separate Taylor errors on \(x>a\) from S 32990–33045 and the same argument for \(S_x\). This gives \(O(a+\kappa/a^2)\) and one takes \(a=g^{1/3}\). The power statement only needs this coarser estimate. There is also an independent Lean proof of the full (R), described next.

## 6.1 Formal checks at logarithmic order

**Computer-assisted (certified).** [SharpStatement.lean](lean/SharpStatement.lean) imports the original challenge definitions and gives `Jellium.PhysicalGMBSharp`, with the two-sided error and the requested limit. The following new results can be checked by `bash submission/lean/sharp.sh` after the power build.

* `Jellium.RingSharp.direct_ring_sharp` proves **(R)** with an \(O(r_s)\) error for the supplied `continuumRingEnergy`. [RingEdge.lean](lean/RingEdge.lean) uses the same split as S 27493 up to \(1-x\). On the remaining strip it integrates the linear Taylor polynomial of \(t/(t^2+u^2)\) against the exact quadratic weight. The difference of the two weight integrals against \(a+bt\) is \(-a x^2/6\). Its explicit Taylor error bound for \(R_x-f\) after the second-order term is \(96 x^3/(1+u^2)\), which suffices. [RingPoint.lean](lean/RingPoint.lean) uses the mean value theorem and [RingSharp.lean](lean/RingSharp.lean) integrates in the regions separated by \(\sqrt\kappa,1/2\). In [RingMoment.lean](lean/RingMoment.lean) an antiderivative for the moment \(I\) has been expressed directly using \(t=\pi/2-\arctan u\).
* `Jellium.Insertion.insertion_estimate` and `Jellium.comparison_asymptotic` prove (I) through (I1) for every measurable \(P\) satisfying
\[
 \iint_{q,u>0} |P(q,u)-{\bf1}_{q\le 1}S(u)|\,\frac{dq\,du}{q}<\infty .
 \tag{IP}
\]
Here `comparison_asymptotic` includes (R), while `insertion_estimate` is for (I) itself. The hypotheses `Profile` in [Insertion.lean](lean/Insertion.lean) use the product measure on positive reals and the exact \(S\) from Section 7 written as \((1+f)/(1+u^2)-3f\). The radial weight in `full` is \(qL/(q^2+\kappa L)\), including \(1/q\). [RadialInsertion.lean](lean/RadialInsertion.lean) integrates the flat approximation. For the remaining moment, [InsertionMoment.lean](lean/InsertionMoment.lean) uses
\[
 \frac{d}{du}\left[-t+ut^2+\frac{t^3}{3}-\frac{uf^2}{2}\right]
     =fS+\frac32 f^2,\qquad t=\frac\pi2-\arctan u .
\]
This avoids needing to import a log-sine integral.
* [SharpTransfer.lean](lean/SharpTransfer.lean), `Jellium.sharp_of_comparison`, proves the implication from `Profile P` and `PhysicalComparison P` to `PhysicalGMBSharp`. The second hypothesis is the two-sided inequality \(|e_c-\mathcal E_1|\le K r_s\) at all sufficiently small positive \(r_s\). The formal proof uses the supplied `finite_thermodynamic_limit`.

**Proved on paper.** The two hypotheses of that last implication for (F) are supplied by the written argument. Extend \(P\) by zero off the positive quadrant. It is measurable by the parameter integral in (F), with values on singular sets chosen measurably. Absolute convergence at positive parameters is checked there. By Tonelli, (P) and the compact and tail bounds of Section 7 give (IP) since \(\int_0^1 q(1+|\log q|)\,dq<\infty\) and \(\int_1^\infty q^{-4}\,dq<\infty\). Sections 9 and 11 give the second hypothesis. Thus this check at sharp order is a reduction with inputs explicitly left to the written proof. Section 6.2 below also gives a formal discharge of the first input in angular variables. The unconditional certificate for the Hamiltonian in Section 6 is separate.




## 6.2 Certificate for the explicit comparison integral

**Computer-assisted (certified).** The profile hypothesis in Section 6.1 has also been discharged in Lean for the specific combined exchange insertion. Run `bash submission/lean/profile.sh` after `sharp.sh`. It checks the following statements with just the three axioms listed above.

* In [SliceProfile.lean](lean/SliceProfile.lean), `polarization` is the angularly reduced double integral (K) in Section 7.1. Its inner angular mean is `angAvg` from [SliceEdge.lean](lean/SliceEdge.lean). This mean includes the factor \(d^2\). The function `Fs` in [LongProfile.lean](lean/LongProfile.lean) is \(s/(iu-s)^2\). The measures are ordinary Lebesgue measure for the two longitudinal variables and independent uniform measures on \((-1,1]\) for \(v,w\). On the diagonal the mean uses value zero. The theorem `Jellium.Insertion.combined_profile` proves (IP) for this function, including measurability. Its values outside the positive \(q,u\) quadrant are immaterial.
* In [LogCoefficient.lean](lean/LogCoefficient.lean), `Jellium.combined_energy_bound` and `Jellium.combined_energy_limit` prove **(I1)** for `fullComparison`, the direct integral of the supplied challenge plus the second-order exchange constant and the integral (I) with the above \(P\). There is no asymptotic or convergence hypothesis in these two theorems.
* `Jellium.sharp_of_physical_bound` now has just **one** hypothesis, `PhysicalComparison polarization`. It concludes `PhysicalGMBSharp`. The momentum integration leading to (K) is separately checked in Section 6.3. The many-body comparisons are written proofs. The unconditional Lean bound for the Hamiltonian is in Section 6.

**Proved, alternative shorter estimate for (IP).** Here are the key inequalities of this certificate, using the notation of Section 7. They suffice for the log coefficient. The written proof there also resolves a smaller logarithmic term in \(P\) and estimates the uncanceled insertions separately.

For \(q\le1\) write \(\delta_s=||s|-1|\), \(J_s=1+\delta_s^{-1/2}\), taking \(s,t\ne\pm1\). In the square \(|s|,|t|\le2\) one has
\[
 \left|d^2 K_q(s,t)-\tfrac12 |d|{\bf1}_{|s|,|t|\le1}\right|
       \le 20\sqrt q\,J_sJ_t .
\]
Indeed the raw angular factor \(\chi_s\chi_t d^2/\sqrt D\) is in \([0,1]\). If either endpoint distance is at most \(4q\), the right side is at least 10. Otherwise the two indicators are unchanged from \(q=0\), because \(|y-(1-s^2)|\le3q\), and similarly for \(y'\). Where nonzero, \(y\ge\delta_s/4\). In the square \(|D-4d^2|\le300q\), by subtracting the two expressions for \(D\), bounding \(|d|\le4\) and the two changes of transverse squared radii by \(3q\). Hence \(|\sqrt D-2|d||\le18\sqrt q\), and \(2\sqrt D\ge|d|\sqrt{\delta_s}\). Multiply the first bound by \(|d|/(2\sqrt D)\), with \(d=0\) immediate separately, and average. Outside the square both kernels vanish.

To see absolute integrability after including the longitudinal factors, [SliceMajorant.lean](lean/SliceMajorant.lean) uses
\[
 B(u)=\begin{cases}u^{-1/4}&u\le1,\\u^{-3/4}&u>1,\end{cases}
 \qquad H_q(s)=\sum_{a=0,1,-1,q/2,-q/2}
 {\bf1}_{|s-a|\le2}(1+|s-a|^{-3/4}),
\]
summing with multiplicity and ignoring point values. The integral of \(H_q\) is constant. Use \(|F_s|\le1/\max(|s|,u)\) and interpolate between the two reciprocals. On \(|s|\le2\) this gives \(J_s|F_s|\le4 B(u) H_q(s)\) by distinguishing \(|s|\le1/2\) from its complement. On the support of the shifted balls \(||s|-q/2|\le1\) one has \(q^{1/4}|F_s|\le4B(u)H_q(s)\), using \(q\le4\max(1,|s|)\). Consequently the difference of the two complex integrands, before the factor \(1/4\) and real part, is bounded by
\[
 320\min(\sqrt q,1/\sqrt q)\, B(u)^2 H_q(s)H_q(t).
\]
This is integrable with \(dq\,du\,ds\,dt/q\). Finally `base_integral` in [LongProfile.lean](lean/LongProfile.lean) gives exactly \(4S(u)\) for the integral before the outer factor \(1/4\). It uses the primitives of Section 7.3 with \(\log(c-s)\) shifted by a constant, written as
\[
 \tfrac12\log\!\left(\frac{s^2+u^2}{1+u^2}\right)+i\arctan(s/u).
\]
The constant cancels. Splitting the inner integral at \(t=s\) and using the fundamental theorem twice gives the value directly, with the endpoints checked in `endpoint_eq`.

## 6.3 Certificate starting with the momentum integral (F)

**Computer-assisted (certified).** After the preceding builds, run `bash submission/lean/momentum.sh`. This certificate starts with the combined integrand in (F) **before** any angular or transverse integrations or cancellations in its numerator. In [MomentumPair.lean](lean/MomentumPair.lean) `momentumP (q,u)` uses the measure \(ds\,dt\,d^2z\,d^2x\) on \((\mathbb R^2)\times(\mathbb C^2)\), for \(p=(s,z),\ k=(t,x)\). The complex coordinates carry ordinary area measure. The numerator includes the two signed occupations and the full \(b_s^2+b_t^2-2b_s b_t\). The denominator is \((s-t)^2+\|z-x\|^2\). The file checks absolute integrability of this combined integrand for \(u>0\) and exact agreement with `polarization (q,u)` for \(q,u>0\). The division by zero convention affects a null set only.

These are details of the angular proof used in Lean. [Azimuth.lean](lean/Azimuth.lean) takes \(d=s-t,\ a=d^2+r^2+|z|^2,\ b=\sqrt{a^2-4r^2|z|^2}\). For \(r>0,\ d\ne0\), let \(l=2r^2/(a+b)\). Then \(r^2-l^2|z|^2=lb>0\) and \(r^2+l^2|z|^2=la\). On \(|x|=r\),
\[
 \frac{d^2}{d^2+|x-z|^2}=
  \frac{d^2}{b}\frac{r^2-|lz|^2}{|x-lz|^2}.
\]
The last fraction is the Poisson kernel, of circular average one by the Poisson formula on a constant. The \(d=0\) case has zero numerator. [PolarSlice.lean](lean/PolarSlice.lean) uses the planar change of variables and the substitution of the radius squared in the two disks. For bounded measurable \(h\) their signed difference integrated against \(h\) is
\(\pi q s\int_{-1}^1 {\bf1}_{y>0}\,{\rm Avg}_{|z|=\sqrt y}h\,dv\), with \(y\) from Section 7.1. This includes both signs of \(s\) and disks of zero area. Applying this identity twice in [SignedPair.lean](lean/SignedPair.lean) supplies \(4\pi^2 q^2 s t\,d^2 K_q(s,t)\) for the transverse integral including \(d^2\). The equality with (K) follows.

In [MomentumLimit.lean](lean/MomentumLimit.lean) theorems `Jellium.momentum_energy_bound` and `Jellium.momentum_energy_limit` now prove (I1) and the corresponding quotient limit for (F), (I) with no hypotheses. `Jellium.sharp_of_momentum_comparison` deduces the result for the Hamiltonian with the single remaining premise `PhysicalComparison momentumP`. That estimate is (U46) and (L13) below. The [build log](audit/momentum_lean.out) distinguishes this conditional result from the unconditional theorems on the integrals.

# 7. Exchange inside the ring series

**Proved for the specified integrals.** This section and Section 8 prove cancellation and the proposed sharp coefficient for a comparison functional. No identification of this functional with the energy of the Hamiltonian to the requisite precision is assumed. Here \(q=2x>0\) denotes the **full** momentum transfer in Fermi units, \(e\) a fixed unit vector and \(u>0\) the imaginary frequency divided by \(q\). Put \(L(q,u)=R_{q/2}(u)\). Use centered momenta \(p,k\) with components \(s=p\cdot e,\ t=k\cdot e\) and write
\[
 n(p)={\bf1}_{|p|\le1},\qquad
 D_q(p)=n(p-qe/2)-n(p+qe/2),\qquad b_s=(iu-s)^{-1}.
\]
Define two functions \(P_{\rm se},P_{\rm v}\) by
\[
 P_j(q,u)=\frac1{16\pi^2 q^2}
   \iint \frac{D_q(p)D_q(k)}{|p-k|^2}
    \operatorname{Re} W_j(s,t)\,dp\,dk,\qquad
 W_{\rm se}=b_s^2+b_t^2,\quad W_{\rm v}=-2b_s b_t .
 \tag{F}
\]
Write \(P=P_{\rm se}+P_{\rm v}\). At fixed \(q,u>0\) all integrals in (F) converge absolutely by compact support and local integrability of \(|p-k|^{-2}\).

To check conventions, \(2\int D_q(p)b_s\,dp/((2\pi)^3 q)=-L/\pi^2\) by slicing the two balls. In units with the free dispersion \(|p|^2/2\) the Fock shift is \(\Sigma(a)=-4\pi g\int n(b)|a-b|^{-2}db/(2\pi)^3\). Its increment from \(p-qe/2\) to \(p+qe/2\) is \(4\pi g\int D_q(k)|p-k|^{-2}dk/(2\pi)^3\). Insert this once in the free denominator, multiplying it by \(b_s^2/q^2\) in place of \(b_s/q\). Symmetrizing the resulting response in \(p,k\) gives \(gP_{\rm se}/\pi^3\). A single equal-spin exchange line between the two responses gives the kernel \(-2(4\pi g)/(2\pi)^6\) times \(D_q(p)D_q(k)b_s b_t/(q^2|p-k|^2)\), hence \(gP_{\rm v}/\pi^3\). Imaginary parts integrate to zero by simultaneous reflection. These are the normalizations of the first-order insertion, with the algebra of [Imoto, (33), (35), (58)–(59)](https://arxiv.org/pdf/2603.23283) and \(P=\pi^3\Pi^{(1)}/g\) as in [Marques, Pires and Pittalis (MPP), (11)–(13), (18), (20)](https://arxiv.org/pdf/2611.31426). In particular the cancellation identity
\[
 W_{\rm se}+W_{\rm v}=(b_s-b_t)^2=(s-t)^2 b_s^2 b_t^2
\]
is already in Imoto (58).

The question of rates in passing to \(q=0\) matters even here. Imoto explicitly qualifies the remainder of (36) by a power assumption just below that equation. MPP give a more detailed expansion at fixed frequency ratio. The following proof supplies an integrated estimate, retaining the next logarithm of the polarization. Let \(\|\cdot\|_1\) denote \(L^1(du)\) on \(0<u<\infty\). Define
\[
 \begin{split}
 S(u)&=\frac{1-(2+3u^2)f(u)}{1+u^2},\qquad a(u)=f(u)+u f'(u),\\
 T(u)&=-\frac1{48}\operatorname{Re}\int_{-1}^{1}
              \frac{s^4(3s^2-1)}{(s-iu)^4}\,ds .
 \end{split}
\]
We prove
\[
 \begin{split}
 \|P(q,\cdot)-S-q^2\log q\,T\|_1&\lesssim q^2,\\
 \|P_{\rm v}(q,\cdot)+a\log(1/q)\|_1+
 \|P_{\rm se}(q,\cdot)-a\log(1/q)\|_1&\lesssim 1
 \end{split} \qquad (0<q\le1/128).
 \tag{P}
\]
This establishes in particular the needed integrability across \(u=0\). Bounds for each fixed \(u>0\) also follow with a constant depending on \(u\).

## 7.1 Slicing and the thin diagonal

**Proved.** Use independent \(v,w\) uniform on \([-1,1]\), and write
\[
 y=1-s^2-q^2/4+qsv,\qquad y'=1-t^2-q^2/4+qtw,\quad
 \chi_s={\bf1}_{y>0},\quad \chi_t={\bf1}_{y'>0}.
\]
The transverse integral with the signed occupation difference, divided by \(q\), is \(2\pi s\,\mathbb E_v[\chi_s\,\cdot]\), followed by a normalized angular average at radius \(\sqrt y\). This follows from \(d^2p_\perp=dy\,d\phi/2\) and the two endpoints \(1-(s\pm q/2)^2\). With \(d=s-t,\ M=|s|+|t|\), set
\[
 D=d^4+2d^2(y+y')+(y-y')^2,\qquad
 K_q(s,t)=\mathbb E[\chi_s\chi_t D^{-1/2}].
\]
A product with either indicator zero is interpreted as zero before taking a square root. Throughout, values on the diagonal \(s=t\) are immaterial. For positive \(y,y'\), the angular average of \((d^2+y+y'-2\sqrt{yy'}\cos\phi)^{-1}\) is \(D^{-1/2}\), by the substitution \(\tan(\phi/2)\). Thus, putting \(F_s=s b_s^2,\ H_s=s b_s\), we have
\[
 P=\frac14\operatorname{Re}\iint F_s F_t\, d^2 K_q(s,t)\,ds\,dt,\qquad
 P_{\rm v}=-\frac12\operatorname{Re}\iint H_s H_t K_q(s,t)\,ds\,dt .
 \tag{K}
\]
Only \(|s|,|t|\le1+q/2\) occur. For nonzero \(s,t\),
\[
 \|F_s F_t\|_1=\frac{\pi}{2M},\qquad
 \|H_s H_t\|_1\le \frac{\pi}{2}\sqrt{|st|}.
 \tag{N}
\]
The first identity follows by partial fractions in \(u^2\), with equality cases by continuity, and the second by Cauchy–Schwarz. We also have \(\|F_s\|_1=\pi/2\) and \(\|H_s\|_2^2=\pi |s|/2\).

For the rest of the small-\(q\) proof define the thin diagonal by \(|d|\le16qM\). There \(|t|\asymp|s|\), \(|d|\le 37q|s|\), since \(M\le2|s|+|d|\). At fixed \(s,v\) with \(y>0\),
\[
 \mathbb E_w[\chi_t D^{-1/2}]
 \le \frac{1}{q|t|}\operatorname{arsinh}
       \frac{q|t|}{\sqrt{2y}\,|d|}.
\]
Indeed \(D\ge(y-y')^2+2d^2y\), and the integral over any interval of length \(2q|t|\) is bounded by that over the interval centered at \(y\). Integrating in \(t\) on the thin diagonal costs at most \(C(1+|\log y|)\) by \(d=q|s|b\), \(|b|\le37\), and \(\operatorname{arsinh}h\le\log(1+2h)\) for \(h\ge0\). The integral in \(s\) of \(\mathbb E_v[\chi_s(1+|\log y|)]\) is bounded uniformly. To see this, \(y=1-q^2(1-v^2)/4-(s-qv/2)^2\), so a translation and scaling reduce the log to an integrable endpoint logarithm on \([-1,1]\), with scale bounded away from zero. In particular
\[
 \iint_{\rm thin} K_q\,ds\,dt\lesssim1 .
\]
It follows from (N) that the thin part of \(P_{\rm v}\) is \(O(1)\) in norm and that of \(P\) is \(O(q^2)\), using \(d^2/M\le256q^2 M\). The thin portion of the proposed leading kernel \(d^2K_0={\bf1}_{|s|,|t|\le1}|d|/2\) costs \(O(q^2)\) by integrating \(|d|/M\) there.

## 7.2 Expansion away from the thin diagonal

**Proved.** For \(|d|>16qM\), put \(h=qM/|d|\). The exact identity
\[
 \frac{D}{4d^2}=1+L_1+L_2,\quad
 L_1=\frac{qst(w-v)}d,\quad L_2=-\frac{q^2}4+\frac{q^2(sv-tw)^2}{4d^2}
\]
gives \(|L_1|\le 2h,\ |L_2|\le h^2/2,\ h<1/16\) on the support. Here \(L_1,L_2\) are local variables unrelated to the Lindhard expansion. We have
\[
 (1+L_1+L_2)^{-1/2}=1-L_1/2-L_2/2+3L_1^2/8+O(h^3),
\]
with absolute error \(\le100 h^3\) by Taylor's theorem on \([3/4,5/4]\). For \(|s|,|t|\le1-q/2\) the indicators are one almost surely. The linear term averages to zero and \(\mathbb E v^2=\mathbb E w^2=1/3,\ \mathbb E vw=0\), giving
\[
 d^2 K_q=\frac{|d|}{2}\left[1+\frac{q^2}{8}+
                 \frac{q^2 B(s,t)}{d^2}+O(h^3)\right],\qquad
 B(s,t)=s^2t^2/4-(s^2+t^2)/24 .
 \tag{D}
\]
In the \(F_s F_t\) integral the \(q^2/8\) term costs \(O(q^2)\). The Taylor error costs at most
\(C q^3 \int_{|d|>16qM} M^2/d^2\,ds\,dt=O(q^2)\)
on the bounded support. Indeed \(M^2\le8s^2+2d^2\) and \(|d|>16q|s|\). The \(B\) term can be extended to the entire square \([-1,1]^2\) outside the thin diagonal at cost \(O(q^3(1+|\log q|))\), since \(M\) is then bounded below on the added strips of width \(q/2\), and the \(1/|d|\) integral is logarithmic.

To check the leading term on the two boundary strips set \(m_q(s)=\mathbb E\chi_s\). There \(M\gtrsim1\). Off the thin diagonal one has
\[
 \left|d^2K_q-m_q(s)m_q(t)|d|/2\right|\lesssim |d|h\lesssim q .
\]
The strips have area \(O(q)\). Reinstating the thin diagonal for \(m_q(s)m_q(t)|d|/2\) costs \(O(q^2)\) as above. To replace both \(m_q\)'s by sharp cutoffs observe that the change is supported on \(||s|-1|\le q/2\) in the respective coordinate, where
\[
 m_q(s)=\frac{1-(|s|-q/2)^2}{2q|s|}
       =\frac12-\frac{|s|-1}{q}+O(q).
\]
The integral of \(m_q-{\bf1}_{[-1,1]}\) on each end strip is \(O(q^2)\). The function \(F_s F_t |s-t|\) is bounded and Lipschitz in \(s\) there in \(L^1(du)\), uniformly in \(t\), since \(|\partial_s F_s|=1/(u^2+s^2)\) and \(\|F_t\|_1\le\pi/2\). Subtracting its value at the endpoint proves the required \(O(q^2)\) replacement, first in \(s\) and then in \(t\). The strip cancellation is important for this precision.

For the vertex integral we instead have, away from the thin diagonal,
\[
 K_q=\frac{m_q(s)m_q(t)}{2|d|}+O(q M/d^2).
\]
The error contributes \(O(1)\) by the same \(M^2/d^2\) estimate. The end strips cost \(O(q(1+|\log q|))\) so we can use sharp cutoffs in this leading term as well.


## 7.3 Diagonal coefficient and the finite limit

**Proved.** For either \(J(s,t)=B(s,t) F_s F_t\) or \(J(s,t)=H_s H_t\), we claim
\[
 \iint_{\substack{|s|,|t|\le1\\ |d|>16qM}}
    \frac{J(s,t)}{|d|}\,ds\,dt
  = 2\log(1/q)\int_{-1}^1 J(s,s)\,ds + O_{L^1}(1).
 \tag{A1}
\]
For \(|d|\ge |s|/2\), (N) gives \(\|J(s,t)-J(s,s)\|_1\lesssim M\lesssim |d|\). For \(|d|<|s|/2\), differentiate with respect to \(t\) between \(s\) and \(t\). On this segment \(|t|\asymp|s|\), \(|B|\lesssim s^2,\ |\partial_t B|\lesssim|s|\). The derivative of \(F_t\) has modulus \((u^2+t^2)^{-1}\), giving \(\|F_s\partial_t F_t\|_1\lesssim |s|^{-2}\) by (N). Also \(|\partial_t H_t|=u/(u^2+t^2)\), so \(\|\partial_t H_t\|_2\lesssim |s|^{-1/2}\) by scaling. Thus the \(L^1\) difference is \(O(|d|)\) also in this region. After substituting \(J(s,s)\) the two radial lower cutoffs in \(|d|\) are between \(16q|s|\) and \(37q|s|\) unless an endpoint is reached. The lengths on either side are \(1\pm s\), and hence the inner integral differs from \(2\log(1/q)\) by at most \(C(1+|\log|s||+|\log(1-s^2)|)\). This follows by integrating \(d|d|/|d|\) on each side, with a zero contribution if the interval is empty. This error is integrable against \(\|J(s,s)\|_1\lesssim|s|\), proving (A1).

Apply (A1) to (D) and then (K). The \(q^2\log(1/q)\) coefficient is
\(\tfrac14\operatorname{Re}\int B(s,s) F_s^2\,ds=-T(u)\).
For \(P_{\rm v}\) the coefficient of \(\log(1/q)\) is
\[
 -\tfrac12\operatorname{Re}\int_{-1}^1 H_s^2\,ds
 =-\int_0^1\frac{s^2(s^2-u^2)}{(s^2+u^2)^2}\,ds
 =-a(u)
\]
by \(f=\int_0^1 s^2/(s^2+u^2)\,ds\). Both coefficients are integrable by (N). For fixed \(u>0\) the above bounds hold with absolute values and constants depending on \(u\), using boundedness of the denominators and their derivatives at that \(u\).

It remains to identify
\[
 P_0(u)=\tfrac18\operatorname{Re}\int_{-1}^1\!\int_{-1}^1 F_s F_t |s-t|\,ds\,dt .
\]
Set \(c=iu,\ w=c-s,\ G(s)=c/w+\log w\), with the branch in the upper half plane. Then \(G'=F_s\). Writing \(|s-t|\) as the length between \(s,t\) and using Fubini, the double integral is
\(2\int_{-1}^1(G(s)-G(-1))(G(1)-G(s))\,ds\).
Primitives in \(w\) of \(G,G^2\), respectively, are
\[
 c\log w+w(\log w-1),\qquad
 -c^2/w+c(\log w)^2+w[(\log w)^2-2\log w+2].
\]
Evaluating at \(c+1,c-1\), the double integral divided by eight is
\[
 \frac{(3c^3-2c)(\log(c+1)-\log(c-1))+2-6c^2}{2(c^2-1)}.
\]
The log difference is \(-2i\arctan(1/u)\). This gives precisely \(S(u)\) and proves (P), including the self-energy assertion by subtraction.

**Proved, integrability at the other end.** For \(q\) in any compact subinterval of \((0,\infty)\), (F) is bounded in \(L^1(du)\), uniformly on that subinterval. Indeed the absolute frequency integrals of \(b_s^2,b_s b_t\) are at most \(\pi/(2|s|)\) and \(\pi(1/|s|+1/|t|)/4\), respectively. The Coulomb integral in the other momentum is bounded by enclosing its support in a fixed ball around the first. The integral of \(|D_q(p)|/|s|\) is bounded by slicing, since the transverse area is at most \(2\pi q|s|\) and the longitudinal support is bounded. For \(q\ge4\), \(|s|,|t|\ge q/4\) on the two shifted balls. The integral of \(|p-k|^{-2}\) in \(k\) is bounded uniformly there by splitting at \(|p-k|=1\) and using the fixed total volume. Thus \(\|P_{\rm se}\|_1+\|P_{\rm v}\|_1\lesssim q^{-3}\), more than sufficient at infinity.

# 8. Cancellation in the energy integrals

**Proved for the specified integrals.** In the variables \(q,u\) the ring functional of Section 2 has prefactor \(12/(\pi^3\kappa^2)\) multiplying the integral of \(q^3[\log(1+\kappa L/q^2)-\kappa L/q^2]\). Keep the linear term in the *integrand* for the change \(L\mapsto L-gP/\pi\). This defines, for a function \(V(q,u)\),
\[
 \mathcal I_g(V)=\frac{12g}{\pi^4}\int_0^\infty\!\!\frac{dq}{q}
        \int_0^\infty \frac{L(q,u)}{1+\kappa L(q,u)/q^2}V(q,u)\,du .
 \tag{I}
\]
It corresponds to a single first-order insertion at full coupling. The comparison functional is
\(\mathcal E_1=e_{\rm ring}+X+\mathcal I_g(P)\).
In particular \(X\) is counted exactly once. The high-density estimates (P) refer to the combined proper polarization before applying the ring weight. This choice of weight matters for a separated vertex or self-energy contribution.

The kernel \(B_q(l)=l/(1+\kappa l/q^2)\) is 1-Lipschitz on \(l\ge0\) and bounded by \(\min(l,q^2/\kappa)\). The integrals are absolutely convergent at each \(g>0\) by Section 7. Uniformly as \(g\downarrow0\), in \(\mathcal I_g(P)\) the part \(q>1\) costs \(O(g)\). On \(0<q<1\) replacing \(P\) by \(S\), and \(L\) by \(f\), costs \(O(g)\) by (P) and \(\sup_u |L-f|\lesssim q^2\) from Section 2. The radial integral is elementary,
\[
 \int_0^1 B_q(f)\,\frac{dq}{q}=\frac{f}{2}\log\frac{1+\kappa f}{\kappa f}.
\]
Since \(0<f\le1,\ f|\log f|\le1\) and \(S\in L^1\), it follows that
\[
 \mathcal I_g(P)=-\frac{6g\log g}{\pi^4}\int_0^\infty f(u)S(u)\,du+O(g).
\]
For completeness,
\[
 \int fS=\int\frac{f+f^2}{1+u^2}-3\int f^2,\quad
 \int\frac{f}{1+u^2}=\frac\pi2(1-\log2),\quad
 \int\frac{f^2}{1+u^2}=\frac\pi2-\frac{\pi^3}{24}.
\]
All integrals here are in \(u\) over \((0,\infty)\). For the last two equalities use \(u=\cot t\), so the integrals reduce to \(1-t\cot t\) and its square on \((0,\pi/2)\). Integrating \(t^2\csc^2 t\) by parts cancels the cross term in the square. Also \(\int_0^{\pi/2} t\cot t\,dt=(\pi/2)\log 2\) by integration by parts and the elementary log-sine integral obtained by doubling the angle. Finally \(\int f^2=\pi(1-\log2)/3\) as in CMZ (68), or by writing \(f\) as in Section 7.3, integrating in \(u\) by partial fractions and then integrating \((\pi/2)st/(s+t)\) on the unit square. Consequently \(\int f S=-\pi(\pi^2-12\log2)/24\).

The separate double logarithms can also be bounded on both sides. Replacing \(P_{\rm v}\) by \(-a\log(1/q)\) for \(0<q<1\) costs \(O(g(1+|\log g|))\) by integrating \(\min(2,q^2/\kappa)\,dq/q\) against the bounded \(L^1\) remainder. Changing \(L\) to \(f\) in this leading term costs \(O(g)\). For \(b=\kappa f<1\),
\[
 \int_0^1 \frac{q\log(1/q)}{q^2+b}\,dq=\tfrac18\log^2 b+O(1+|\log b|).
\]
To verify it, replace \(q^2/(q^2+b)\) by the step at \(q=\sqrt b\). In logarithmic distance from \(\sqrt b\) the pointwise error is at most \(\exp(-2|\log(q/\sqrt b)|)\). Now \(a\in L^1,\ f(1+|\log f|^2)\) is bounded, and \(\int f a=\tfrac12\int f^2\) by parts since \(u f(u)^2\) vanishes at both endpoints. This proves
\[
 \begin{split}
 \mathcal I_g(P_{\rm v})&=-\frac{1-\log 2}{4\pi^3}g\log^2 g +O(g|\log g|),\\
 \mathcal I_g(P_{\rm se})&=+\frac{1-\log 2}{4\pi^3}g\log^2 g +O(g|\log g|).
 \end{split}
\]
In their sum we have proved the single-log coefficient. Combining with (R),
\[
 \boxed{\mathcal E_1=
 A\log r_s+C+
 \frac{\alpha}{4\pi^3}\left(\frac{7\pi^2}6-12\log 2-1\right)r_s\log r_s
 +O(r_s).} \tag{I1}
\]
The calculation reproduces the value in [Loos and Gill, (29), (33a), Table I](https://arxiv.org/pdf/1601.03544) with \(\alpha=1/(k_F r_s)\).

# 9. Upper bound on the Hamiltonian

**Proved (written proof).** The proof continues in [UPPER.md](UPPER.md), Sections U1–U10, which form part of these notes. In the notation of (I) the conclusion (U46) is
\[
 e_c\le e_{\rm ring}+X+\mathcal I_g(P)+O(g).
\]
The general matrix moment bound (U12) used in both comparisons has an independent [Lean proof](lean/GaussianMoment.lean) from the Gaussian density, with the [rectangular case](lean/RectMoment.lean) in U3.3. The four main estimates to check are the exact differential identity (U22), the retention of the derivative term in U6.2, the overlap bound (U35) and the exchange identity (U38). In particular (U38) needs both (U37) contributions to produce the full coefficient of \(A-A^0\). Equation (U41) then gives the frequency integral of the combined insertion, and U10 treats the physical boundary conditions. Apply (I1) and use \(g=\alpha r_s\). Dividing by \(r_s\log r_s<0\) proves
\[
 \liminf_{r_s\downarrow0}
 \frac{e_c(r_s)-A\log r_s-C}{r_s\log r_s}\ \ge\
 \frac{\alpha}{4\pi^3}\left(\frac{7\pi^2}{6}-12\log 2-1\right).
\]
The comparison from the opposite side in Section 11 is needed here. The integral cancellation in Section 8 alone does not exclude further contributions to the ground-state energy.

# 10. Fixed polarization and the transition to one occupied species

**Proved by a written argument.** The upper bound (S2) in [SPIN.md](SPIN.md) uses a joint squeeze on a direct sum of spin-labelled matrix spaces. The lower bound (V1) in [POLARIZED.md](POLARIZED.md) imposes a cutoff on the field using the supremum of the Fourier transform of the complex Gaussian-weighted trace. On its support a version of the pressure estimate with the soft field held fixed allows one common screening factor for the two species. Together they give
\[
 e^\pm_{c,*}=A_*\log r_s+C_*+\Lambda_*r_s\log r_s+O_\zeta(r_s)
\]
with the coefficients in (S1) at each fixed \(-1\le\zeta\le1\). This holds for both the limsup and liminf over neutral Dirichlet cubes at fixed total density, along arbitrary sequences of the prescribed asymptotic spin ratio. The estimates for the two comparison integrals in (S3) are uniform even as one species vanishes. The box estimates are uniform on compact subintervals of \(-1<\zeta<1\). In particular S4.2 gives the coefficient \(\lambda_1-t^2/(12\pi^2)\) relative to the **balanced** leading correlation terms when \(\zeta/\sqrt{r_s}\to t\), after subtracting the actual polarized sea.

**Proved for the volume limit.** In [SECTORS.md](SECTORS.md) I prove that the two box limits used here agree for every spin ratio, even at the endpoints, by adapting CMZ's Proposition A.1. A finite-volume bound for changing \(k\) spin labels is \(C_\rho(k/N)^{1/27}\) per particle at fixed density. It uses the conditional wave function of the other particles and a change of coordinates that leaves empty balls for the \(k\) new orbitals. The estimate for that construction is independent of the pressure proof.

**Proved uniformly for the Hamiltonian.** The additional estimates [W1–W7](UNIFORM.md) give
\[
 e^\pm_{c,*} = A_*\log r_s+C_*
       -2r_s\sum_{a>0}D_a\log_+(a/\sqrt{\kappa}) +J_* r_s\log r_s+O(r_s),
\]
where \(\kappa=4g/\pi\) and \(a=(1\pm\zeta)^{1/3}\) as in (S1). The remainder constant is independent of the polarization, with the box limit still taken first. The trial uses different norm cutoffs on the two spins. In the pressure we change a spin's dispersion only in an energy layer of size \(D=g^{3/2}/\sqrt{\max(g^{3/5},\min(1,a))}\), paying \(O(g^3)\) per volume in scaled units by exclusion. Equation (W3) shows how the joint logarithmic coefficient depends on the rate at which the minority radius tends to zero.

**Refuted at exactly one occupied spin.** The enhanced ring value in Loos and Gill (2011), (24), describes the limit of the coefficients through partially polarized gases. With a single occupied spin species the unexpanded ring identity (S5) forces (22) there. The discrepancy (S6) is preserved by the full coefficient in (V2), since the insertion is continuous at full polarization. This issue has no effect at zero polarization. See S2.1 for the precise scope and [spins.out](audit/spins.out) for numerical checks. **Computer-assisted (certified).** The [spin replay](audit/spin_lean.out) covers both endpoint integrals, the exclusion of (24) for the direct ring and the distinct limit of (S1) through positive minority radii.

# 11. Lower bound and conclusion

**Proved (written proof).** For both comparisons the target per unit volume in scaled variables \(g=\alpha r_s,\ \rho_*=(3\pi^2)^{-1}\) is \(\mathcal B=\rho_*g^2\mathcal E_1\). In particular an error of order \(g^3\) there gives an error of order \(r_s\) in Hartree per particle. The four linked parts below are part of these notes. For ease of checking, here is the argument with the main estimates and dependencies indicated.

1. [LOWER.md](LOWER.md), L1–L3. Work with the repulsion in the original neutral cube, dilated to density \(\rho_*\). A positive-definite long tail can be removed with its background at cost \(o(g^3)\) per electron. For the remaining integrable kernel, a partition in squares gives a lower bound through periodic cells of side \(g^{-100}\) with padding of order \(g^{-20}\). The images can be charged against the retained repulsion, including for arbitrary local particle numbers. A short-range estimate relative to the sea, (L4), recovers the ultraviolet exchange while using only \(g^{1.01}\) of the excitation kinetic energy. This is why it suffices to estimate the finite grand pressure (L3), subtracting the sea value of the *same* cell Hamiltonian. The chemical potential, background and vacuum cells are accounted for in (L11)–(L13). The cell parameters can be kept fixed in the outer box limit.
2. L4. At inverse temperature \(\beta=g^{-3/2}\) use a discrete time evolution linear in a Gaussian field at each time, with Wick contractions only between distinct particles. The two identical spin determinants permit bounding the trace by the average of the absolute square. The resulting positive tilt \(\nu\) satisfies (L16), a dimension-independent subgaussian bound, by shifting the field and estimating a trace of a product. The implication from the one-step bounds to this estimate is checked in Lean in L4.2. This step uses equality of the spin populations in the reference dispersion.
3. [THERMAL.md](THERMAL.md), T1–T6. The determinant is taken relative to the dispersion with the sea Fock term included, so there is a compensating insertion \(c=-\sigma\). Completing the Gaussian quadratic gives (T2) with covariance \(w=v/(1+v\chi)\) and log remainder \(R\). Use the time contact in (T3) for the linear term. The scalar contribution plus \(2\operatorname{Tr}Gc\) gives minus the sea energy by (T16). The subtracted log integral gives the ring energy with the self-energy insertion by (T17). The crossing four-line trace with both multipliers screened and restricted to \(|q|\ge g^{.51}\) gives \(X+\mathcal I_g(P_{\rm v})\) in physical units by (T18). The sign in the pressure is negative for both these energy terms. These identities reduce the problem to the upper bound (T22) on \(\log\mathbb E_{\gamma_w} e^R\).
4. [LOOPS.md](LOOPS.md), D1–D6. For *finite* Taylor polynomials \(R_M\) of \(R\) estimate the mean, the second derivative averaged against the soft field, and two squared gradient norms in (D2). Group a consecutive Wick pair with \(c\) before taking absolute values, using the cancellation (T12). After extracting internally paired intervals, the estimates count independent momenta and frequencies through (D4)–(D6). In particular a primitive closed pairing has no cut of size two, which yields summable small scales. For the borderline large scales sum the base time of an entirely high loop first, as in T5.1. These refinements are needed to avoid losing a logarithm at order \(g^3\).
5. [PRESSURE.md](PRESSURE.md), P1–P8. Use the exact entropy identity (P1) and a conditional transport (P2). The field decomposes as \(\phi=\eta+\xi+\psi\). Here \(\eta\) is the soft part of the tilted field and \(\xi\) is an independent hard Gaussian. The entropy pays for a squared norm of the remaining hard displacement \(\psi\). The determinant comparison (P3) bounds the change from that displacement by a linear form plus a small multiple of the squared norm. The polynomial approximation (P4) at \(\xi+\eta\) permits use of (D2) for the scalar and the linear form. To prove these comparisons, eliminate the high spatial block, then multiply the low Schur complement by two determinant-one triangular matrices. The contractions in these products give precisely the cancellation with \(c\) used in (P13). The determinant estimate (P31) permits zeros at the displaced field. At the reference Gaussian the transformed matrix is close to identity even for a complex scaling of modulus \(g^{-.0001}\). Thus after (P32)–(P35) only a fixed finite Taylor order is needed, however large the polynomial dimensions. No estimate in D1–D6 needs to be uniform in that order. P9 gives explicit constants for the determinant comparison and Lean checks of the finite block and entropy inequalities with their hypotheses.

P8 gives (L3). By (L13), \(e_c\ge\mathcal E_1-O(g)\). Together with (U46) this proves
\[
 |e_c-\mathcal E_1|\le K_0 g,\qquad
 \left| e_c-A\log r_s-C-
 \frac{\alpha}{4\pi^3}\left(\frac{7\pi^2}6-12\log 2-1\right) r_s\log r_s\right|
 \le K r_s,
\]
where the second inequality follows from (I1). The inequalities hold for all sufficiently small \(r_s>0\). The first two physical bounds involve a thermodynamic limit for each such \(r_s\), so neither requires interchanging that limit with a high-density limit. Dividing the last absolute error by \(r_s|\log r_s|\) gives \(K/|\log r_s|\to0\). This proves the two-sided coefficient and in particular excludes a larger logarithm in the ground-state energy.

**Proved (finite boxes).** [BOXES.md](BOXES.md) gives a bound before the thermodynamic limit. At the actual spin ratio the absolute error in replacing \(E_N/N-e_{{\rm FS},*}\) by \(R_*+X+I_*\) is at most \(K(g+g^{-111}N^{-1/3})\) for all \(N\) and sufficiently small \(g\). It uses a second, coarser trial grid and an explicit construction for arbitrary total and spin counts. This gives an \(O(g)\) error already for \(N\ge g^{-336}\). The \(O(g)\) part persists at fixed \(g\), so this comparison by itself does not bound the exact finite-size correction by a function vanishing in \(N\).

**Proved (additional consequences).** [SCREENING.md](SCREENING.md) proves (Q1)–(Q3) on the accuracy of the pressure estimate itself and the relative entropy of its positive law. Equations (Q4)–(Q5) there concern the angularly averaged **physical** structure factor, after integrating in the rescaled radius. They use opposite small shell perturbations in the lower estimate and the unperturbed upper trial. In [DIRECTIONAL.md](DIRECTIONAL.md) I obtain (Y1)–(Y2), a version resolving all directions and uniform in the spin ratio. It allows tests on shrinking balls in momentum space. These corollaries are independent of the evaluation of the coefficient in (I1).

# 12. Limitations, failed approaches and checks

**Scope of proof.** The argument through Section 6 is independently checkable in Lean for the power statement specified there. The estimates for the Hamiltonian at the finer scale are written proofs. Sections 6.2–6.3 certify (IP) for (K) and the reduction from (F). The pressure comparison, particularly (P10), (P13), (P28) and the Taylor truncation used in (P4), is the part I would prioritize for independent scrutiny. Neither a numerically useful density threshold nor a coefficient of the linear term is claimed. The proof of (L16) for the positive tilt uses a pair of conjugate copies of the *same* determinant. For unequal spin radii, estimating the two absolute values separately by Cauchy–Schwarz already changes the quadratic log integrals. This explains the loss in (S9). The sharp lower estimate in Section 10 instead uses (V3) for the complex measure. The extra steps there most in need of scrutiny are (V16), (V18)–(V21) and (V25), which let one keep the soft field fixed. For the uniform extension W1–W7 the main points to check are (W10), (W15), the two ranges of (W18), and the gain in (W23) needed in (V25). For the additional spin sectors I first give bounds on both box limits. The separate existence result (Z1) permits replacing them by a single energy at fixed density. It supplies no rate in the volume.

**Failed approaches.** Using the final tolerance of CMZ as a function of density supplies no relation between that tolerance and its threshold. Sections 4–5 quantify their pre-limit estimates, but I could not bring the positive costs of transfer matching, shell exclusion and approximation of the quartic source down to the logarithmic scale. Trying to retain higher orders in the density squares also left uncontrolled products of blocked pair currents. In the determinant approach, expanding the full log by a direct small-operator-norm estimate loses the reciprocal thermal gap in mixed bands. The Schur complement and triangular operations address this. Taking absolute values before summing the consecutive pairs would leave a counterterm of size \(g\) against a gap of size \(g^{3/2}\). In the coefficient calculation, expansion through the angular diagonal without a separate thin region gives nonintegrable majorants. In the trial calculation, using a full set of ultraviolet transitions in the discrete insertion identity fails when a shifted endpoint has been cut off. U8.1 handles these omitted transitions. Simply taking the supremum of the fixed-radius bounds in V3–V5 would lose powers of the minority radius in the shell estimates. W2–W6 use both a change in dispersion and the smaller volume of the affected shells.

**Numerical.** The [audit](audit) scripts test small cases and the normalizations, separately from the Lean checks. For example, the finite two-spin calculation in [localization.py](audit/localization.py) detected a sign mistake in a draft of (L6). The mixed term is \(A_q^*M_{-q}\) since the net momentum must vanish. The corrected identity passes, and the estimates pair opposite shifts on symmetric bands. The orbit counts in [contractions.py](audit/contractions.py) test the coefficient of the consecutive contractions, including cyclic symmetries. The discrete response checks preserve the contact term of (T3). The warp tests in [sector.py](audit/sector.py) address the spin transfer used in (Z2). See [report.md](report.md) for sources, file guide and reproduction commands. These tests are diagnostics and play no role in the deductions.

