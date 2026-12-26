# PC-003683 — S-matrix bootstrap bounds with matter Chern–Simons crossing

**Verdict — partial.** In the strict large-$N$ limit the bounds are sharp for the regular singlet $T(s)$ with only the $s$-channel cut. **Allowing $t,u$ cuts, extremality is proved only at $\lambda=\pm 1/2$ for a parity-even regular singlet amplitude.** The pole tests at $\lambda=0.35$ and $0.75$ give finite-basis evidence only. At $\lambda=0.20$, $0.25$ and the tested points in $0\le\lambda\le 0.15$, the multi-channel runs have not converged and extremality is undecided. The general large-$N$ and finite-level problems remain open.

## 1. Executive Summary

We take the conjectured identity and crossing rules of [Mehta et al.](https://arxiv.org/abs/2210.07272) and the Aharonov–Bohm (AB) forward singularity as given. We ask whether the large-$N$ amplitudes of [Jain et al.](https://arxiv.org/abs/1404.6373) are extremal for two singlet observables. In units of external mass 1 these are the residue parameter $g_B^2=-\mathrm{Res}_{s=s_B}T_I^{\rm reg}$ for one scalar singlet pole $0<s_B=m_B^2<4$, and the regular amplitude at a subthreshold point in a pole-free spectrum. The results assume the analyticity, threshold regularity, growth $T=o(|s|)$ and partial-wave unitarity specified in §3. The strict 't Hooft limit keeps $\lambda=N/\kappa$ fixed as $N,|k|\to\infty$.

1. **Only the $s\ge 4$ cut, $T_I^{\rm reg}=T(s)$.**
   - **Theorem 1.** For $|\lambda|<1$, the exact fundamental-boson singlet amplitude uniquely attains the upper bound $g_{B,*}^2(s_B,\lambda)$ of §3. At $\lambda=\pm 1/2$ this is $16(4-s_B)(2+\sqrt{4-s_B})$, or $109.2548339959$ at $s_B=2$.
   - **Theorem 2.** For $0<\lambda<1$, real $s_*<4$ and no pole, the sharp interval is
     $$T_*^{(\infty)}(s_*;\lambda)\le T(s_*)\le -T_*^{(\infty)}(s_*;1-\lambda).$$
     The lower endpoint is the critical-boson (dual massive-fermion) limit. The upper endpoint is the threshold-pole limit. At $\lambda=0$ we give the lower bound $-1/H^M(s_*)$ and the upper bound $0$ under $T(4)=0$. Suite A tests this single-variable sector.

2. **Strict large $N$ with $s,t,u$ cuts allowed.**
   - **Theorem 3.** At $\lambda=\pm 1/2$ the opposite nonzero angular momenta have tangent unitarity disks. If the **regular** singlet is parity even, its two coefficients coincide and must vanish. The parity-odd AB term is retained. Analyticity then reduces the regular singlet to $T(s)$ and the preceding bounds apply. The proof does not constrain a general parity-odd regular part this way.
   - **Finite-basis evidence.** Suite B uses parity-even regular terms. At $s_B=2$, the ratios of sampled pole objectives to $g_{B,*}^2$ at $\lambda=0.35$ and $0.75$ are respectively $0.98944$ and $0.99529$ in Table 7. The value $1.00000$ at $\lambda=0.50$ checks the analytic result. Approximate agreement of one objective establishes neither the continuum optimum nor uniqueness.
   - **Undecided.** At $\lambda=0.20$ and $0.25$ the near agreement in Table 7 fails to persist in the larger bases at $m_{\max}=12$ (§5.3, Table 8a). Both of these runs return `optimal_inaccurate` and violate unitarity on the test grid. At $\lambda=0,0.05,0.10,0.12,0.15$ the runs are also unconverged. Large sampled objectives with residual violations do not furnish admissible competitors. No interval of couplings or critical coupling is inferred.

3. **Finite level.** Theorem 4 shows that all regular amplitudes vanish in a restricted parity-even Type I $U(N)_N$ model with $N\ge2$, in which the regular $O(1/\kappa)$ AB contribution is omitted. The threshold diagnostic in Table 2 tests the direct insertion of a leading large-$N$ amplitude. The finite-level optimizations in §5.4 are illustrative and do not establish physical finite-$N$ bounds.

---

## 2. Conventions and the comparison amplitude

### 2.1 Modified identity and crossing

We use the phase convention of [Mehta et al., Eqs. (1.9), (1.10), (1.12) and App. F](https://arxiv.org/pdf/2210.07272). The channel labels are singlet $I$, adjoint $\mathrm{Adj}$, symmetric $s$ and antisymmetric $a$. The letter $s$ also denotes the energy invariant when used as an argument. Write
$$
\mathcal S_c=\mathcal S_{\rm id}\cos(\pi\nu_c)+i\tau_c,\qquad
\kappa=\mathrm{sgn}(k)(|k|+N),\qquad \lambda=N/\kappa,\qquad
q=e^{2\pi i/\kappa},\qquad [n]_q=\frac{\sin(\pi n/\kappa)}{\sin(\pi/\kappa)} .
$$
The phases are set by $\nu_c=2h_F-h_c$. For all three groups $\nu_s=-1/\kappa$ and $\nu_a=1/\kappa$. In the other channels $\nu_I=\lambda+\nu_{\rm Adj}$, with
$$
\nu_{\rm Adj}=\begin{cases}
0 & \text{Type I } U(N)_k,\\
1/(|k|\kappa) & \text{Type II } U(N)_k,\\
-1/(N\kappa) & SU(N)_k.
\end{cases}
$$
Here and below we assume the channels and the indicated crossing matrix are defined. We take the phase-free convention in which a common framing phase multiplying the identity and scattering parts has been removed (see §4 and App. C of that reference). Put $\tau_{s,a}=\tau_d\pm\tau_e$, where $d,e$ denote direct and exchange. With analytic continuation of the arguments understood,
$$
\tau_I = \frac{[N+1]_q}{[2]_q}\tau_s+\frac{[N-1]_q}{[2]_q}\tau_a
=C_d\tau_d+C_e\tau_e,\qquad
\tau_{\rm Adj}=\frac{\tau_s-\tau_a}{[2]_q}=C_A\tau_e,
$$
$$
 C_d=\frac{\sin(\pi\lambda)}{\sin(\pi/\kappa)},\qquad
 C_e=\frac{\cos(\pi\lambda)}{\cos(\pi/\kappa)},\qquad C_A=\frac{1}{\cos(\pi/\kappa)}.
$$
Crossing the fundamental pair (FF) to fundamental–antifundamental (FA) with momenta $(p_1,-p_3;p_4,-p_2)$ sends $(s_{FF},t_{FF},u_{FF})$ to $(u_{FA},s_{FA},t_{FA})$. Indeed $p_4=p_1+p_2-p_3$ gives $\det(p_1,-p_3,p_4)=\det(p_1,p_2,p_3)$, so this continuation preserves the orientation factor. Exchanging the outgoing particles reverses it.

With $\tilde\tau_{s,a}=N\tau_{s,a}$ held finite, the leading large-$N$ relations are
$$
 \tau_I=\sigma_\lambda\,\frac{\tilde\tau_s+\tilde\tau_a}{2},\qquad
 N\tau_{\rm Adj}=\frac{\tilde\tau_s-\tilde\tau_a}{2},\qquad
 \sigma_\lambda=\frac{\sin(\pi\lambda)}{\pi\lambda},\qquad \sigma_0=1.
$$

### 2.2 AB term and partial waves

In the FA channel use $h_c=\mathcal S_c/(4\sqrt{s})$ in the center of mass. The prescribed singular part and the regular remainder give [Mehta et al., Eq. (A.18)](https://arxiv.org/pdf/2210.07272) in the normalization of [Jain et al., Eqs. (7.3)–(7.4)](https://arxiv.org/pdf/1404.6373),
$$
 h_c(\theta)=2\pi\delta(\theta)\cos(\pi\nu_c)
   -\sin(\pi\nu_c)\operatorname{Pv}\cot\frac{\theta}{2}
   +\frac{iT_c^{\rm reg}(s,\theta)}{4\sqrt{s}} .
$$
With Fourier convention $e^{-im\theta}$, the principal-value cotangent has coefficient $-i\,\mathrm{sgn}(m)$. Thus
$$
 f_c^{(m)}=\frac{1}{2\pi}\int_0^{2\pi}\frac{T_c^{\rm reg}(s,\theta)}{4\sqrt{s}} e^{-im\theta}\,d\theta,\qquad
 S_c^{(m)}=b_m(\nu_c)+if_c^{(m)},\qquad
 b_m(\nu)=\begin{cases}
 \cos(\pi\nu) & m=0,\\
 e^{i\,\mathrm{sgn}(m)\pi\nu} & m\ne0 .
 \end{cases}
$$
Only the nonzero modes have a pure phase as their fixed term. In the integer-mode FF prescription we use half this normalization on the allowed even ($s$) or odd ($a$) waves to account for identical particles. Appendix B.2 of Mehta et al. describes the extra exchange phases at finite level. Their treatment in Suite C is approximate.

For clarity about the finite-$N$ truncation, let $E$ be the orientation sign and use $E\sqrt{su/t}=\sqrt{s}\cot(\theta/2)$, $E\sqrt{st/u}=\sqrt{s}\tan(\theta/2)$ and $E\sqrt{tu/s}=(s-4)\sin\theta/(2\sqrt{s})$ on the physical region. In Type I, writing $c_{I,s/a}=[N\pm1]_q/[2]_q$ and $c_{A,s/a}=\pm1/[2]_q$, the factors for the forward and regular structures are
$$
 \sin(\pi/\kappa)
 \begin{pmatrix}
 c_{I,s}+c_{I,a} & c_{I,a}-c_{I,s}\\
 c_{A,s}+c_{A,a} & c_{A,a}-c_{A,s}
 \end{pmatrix}
 =
 \begin{pmatrix}
 \sin(\pi\lambda) & -\cos(\pi\lambda)\tan(\pi/\kappa)\\
 0 & -\tan(\pi/\kappa)
 \end{pmatrix}.
$$
In the chosen orientation the columns multiply $4iE\sqrt{su/t}$ and $4iE\sqrt{tu/s}$, respectively. The second column is regular and of order $1/\kappa$. In the adjoint channel taken alone it gives real nonzero Fourier coefficients at $m=\pm1$ for $s>4$, in conflict with $|1+if|\le1$ for real $f\ne0$. Theorem 4 and Suite C omit this regular column when imposing crossing on the regular amplitudes. They address a restricted model. The trigonometric identity itself is checked in §4.

### 2.3 Exact large-$N$ reference

We use the regular boson singlet in [Jain et al., §§4.4–4.5 and 7.2–7.3](https://arxiv.org/pdf/1404.6373), with branches fixed by continuation to $s+i0$. In mass-one units define
$$
 H^M(s)=\frac{\operatorname{arctanh}(\sqrt{s}/2)}{4\pi\sqrt{s}},\qquad
 a(s)=4\pi\lambda\sqrt{s},\qquad
 \alpha(s)=a(s)H^M(s),\qquad \tilde b_4=2\pi\lambda^2-b_4 .
$$
Here $H^M(0)=1/(8\pi)$ and on the upper lip $x>4$,
$$
 H^M(x+i0)=\frac{1}{8\pi\sqrt{x}}\left(\log\frac{\sqrt{x}+2}{\sqrt{x}-2}+i\pi\right).
$$
The regular amplitude and its denominator are
$$
 D(s)=\cosh\alpha-\tilde b_4\,\frac{\sinh\alpha}{a},\qquad
 T_*(s;\lambda,\tilde b_4)=
 \sigma_\lambda\,\frac{\tilde b_4\cosh\alpha-a\sinh\alpha}{D(s)} .
$$
At $\lambda=0$, $\sinh\alpha/a$ is interpreted as $H^M$, giving $T_*=\tilde b_4/(1-\tilde b_4 H^M)$. On the cut $\alpha-\overline\alpha=i\pi\lambda$, and substitution gives
$$
 S_*^{(0)}=\cos(\pi\lambda)+iT_* /(4\sqrt{x})=\overline D/D,\qquad |S_*^{(0)}|=1.
$$
For $\lambda=0$ the same identity follows from $\operatorname{Im}H^M(x+i0)=1/(8\sqrt{x})$.

**Pole location and admissibility.** It is important that tuning the pole introduces no other physical-sheet poles. Put
$$
 h_\lambda(s)=\frac{\tanh\alpha(s)}{a(s)},\qquad h_0=H^M,\qquad
 D=\cosh\alpha\,(1-\tilde b_4 h_\lambda).
$$
Off $[4,\infty)$, $|\operatorname{Im}\alpha|\le |\lambda|\pi/2<\pi/2$. Hence $\cosh\alpha$ has no zeros there. Both $h_\lambda$ and $\cosh\alpha$ are even in $\sqrt s$, with removable behavior at zero. The function $h_\lambda$ is $O(|s|^{-1/2})$ at infinity and at most logarithmic at threshold. Cauchy's formula on the cut gives
$$
 h_\lambda(s)=\frac1\pi\int_4^\infty \frac{\operatorname{Im}h_\lambda(x+i0)}{x-s}\,dx,\qquad
 \operatorname{Im}h_\lambda(x+i0)=
 \frac{\sin(\pi\lambda)}{4\pi\lambda\sqrt{x}\,[\cosh(2\operatorname{Re}\alpha)+\cos(\pi\lambda)]}>0
$$
with the continuous $\lambda=0$ limit. Thus $h_\lambda$ has the sign of $\operatorname{Im}s$ in its imaginary part away from the real axis and is positive and strictly increasing with $h_\lambda'(s)>0$ for real $s<4$. For $0<s_B<4$, choose $\tilde b_4^*=1/h_\lambda(s_B)=a(s_B)\coth\alpha(s_B)$ with its continuous limit at zero coupling. Then $D$ has exactly one zero on this sheet, simple at $s_B$. The numerator there is nonzero. In particular
$$
 g_{B,*}^2=-\operatorname{Res}_{s=s_B}T_*=
 \sigma_\lambda\,\frac{1-a(s_B)^2 h_\lambda(s_B)^2}{h_\lambda'(s_B)}>0.
$$
The amplitude is bounded at threshold and grows at most as $\sqrt{|s|}$ at infinity. At $\lambda=\pm1/2$ the formula reduces to
$$
 T_*=4(2+\sqrt{4-s})\frac{\sqrt{4-s}+\sqrt{4-s_B}}{\sqrt{4-s}-\sqrt{4-s_B}},
 \qquad g_{B,*}^2=16(4-s_B)(2+\sqrt{4-s_B}).
$$

**Pole-free endpoints.** As $b_4\to+\infty$ the critical-boson limit is
$$
 T_*^{(\infty)}(s;\lambda)=-\sigma_\lambda/h_\lambda(s)
 =-4\sqrt{s}\sin(\pi\lambda)\coth\alpha(s),\qquad
 T_*^{(\infty)}(s;0)=-1/H^M(s).
$$
For $0<\lambda<1$, taking $s_B\uparrow4$ gives $\tilde b_4\to8\pi\lambda$. The hyperbolic subtraction formula with $\tanh(\operatorname{arctanh}(\sqrt{s}/2))=\sqrt{s}/2$ gives
$$
 T_*^{\rm thresh}(s;\lambda)=T_*(s;\lambda,8\pi\lambda)
 =-T_*^{(\infty)}(s;1-\lambda).
$$
Both expressions are pole-free on the open cut plane by the properties of $h_\lambda$. They are bounded at threshold and $O(\sqrt{|s|})$ at infinity. The threshold limit has no pole at an interior $s_B$.

**Fermion convention.** We use [Jain et al., Eqs. (2.10)–(2.11) and (7.13)](https://arxiv.org/pdf/1404.6373), with $\lambda_B=\lambda_F-\mathrm{sgn}(\lambda_F)$ and $\lambda_F m_F>0$. The continuation $q_{\rm E}\to-i\sqrt{s+i0}$ gives the factor
$$
 Z_F=\exp\left[(\lambda_F-\mathrm{sgn}(m_F))\log\frac{1+iq_{\rm E}/2}{1-iq_{\rm E}/2}\right]
 =e^{2\alpha(s;\lambda_B)}.
$$
Thus $(1+Z_F)/(1-Z_F)=-\coth\alpha(s;\lambda_B)$. In this convention $S_F^{(0)}=\cos(\pi\lambda_F)+i\sin(\pi\lambda_F)(1+Z_F)/(1-Z_F)=-S_B^{(0)}$ for the critical boson, since both trigonometric functions change sign under the shift by one. The bounds use the bosonic normalization throughout.

---

## 3. Analytic bounds and their scope

Real analyticity here means holomorphy away from the stated cuts and poles, with Schwarz reflection. We assume continuous limiting values from each lip on compact subintervals of the open physical cut. The threshold and large-circle estimates are uniform in the slit plane. These regularity hypotheses justify taking the cut limits of the contour integrals. Unitarity on each partial wave is the inequality $|S_c^{(m)}|\le1$, which permits inelasticity.

### Theorem 1 (Single-channel pole bound and uniqueness)

**Statement.** Fix $\lambda\in(-1,1)$ and $s_B = m_B^2 \in (0,4)$. Let $T(s)$ be any real-analytic function on $\mathbb{C}\setminus[4,\infty)$ with at most a simple pole at $s=s_B$ of residue $-g_B^2$ ($g_B^2\ge 0$), growth $T(s) = o(|s|)$ as $|s|\to\infty$, bounded threshold behavior $T(s)=O(1)$ as $s\to 4$, and partial-wave unitarity $|S_0(s+i0)| = |\cos(\pi\lambda) + \frac{i}{4\sqrt{s}}T(s+i0)| \le 1$ for $s>4$. Then
$$g_B^2 \;\le\; g_{B,*}^2(s_B,\lambda) := -\operatorname*{Res}_{s=s_B} T_*(s;\lambda,\tilde b_4^*),$$
with equality **if and only if** $T(s) \equiv T_*(s;\lambda,\tilde b_4^*)$.

**Proof.** Define the kernel
$$K(s;s_B,\lambda) := \frac{\pi\lambda}{\sin(\pi\lambda)}\,D(s;\tilde b_4^*,\lambda)^2, \qquad D(s;\tilde b_4^*,\lambda) = \cosh\alpha(s) - \tilde b_4^*\frac{\sinh\alpha(s)}{4\pi\lambda\sqrt{s}}$$
with $K(s)=(1-H^M(s)/H^M(s_B))^2$ at $\lambda=0$.

1. *Analyticity.* The even functions of $\sqrt s$ in §2.3 make $K$ holomorphic off $[4,\infty)$, including at zero.
2. *Double zero at $s_B$.* By §2.3,
   $$D'(s_B)=-\tilde b_4^*\cosh\alpha(s_B)\,h_\lambda'(s_B)\ne0.$$
   Thus $K(s)=c(s-s_B)^2+O((s-s_B)^3)$, where $c=D'(s_B)^2/\sigma_\lambda>0$.

3. *Asymptotics.* Near threshold, $K(s)=O(|4-s|^{-|\lambda|})$ for $\lambda\ne0$ and $O(1+|\log(4-s)|^2)$ for $\lambda=0$. The circle of radius $\epsilon$ around $s=4$ in the contour below contributes $O(\epsilon^{1-|\lambda|})$ or $O(\epsilon\log^2\epsilon)$, respectively. Both vanish. At infinity $\alpha\to\pm i\pi\lambda/2$ on the two lips and $\sinh(\alpha)/\sqrt s\to0$, so $K\to(\pi\lambda/2)\cot(\pi\lambda/2)$, with limit 1 for $\lambda=0$.

4. *Phase alignment on the cut.* On $s+i0>4$, $S_*^{(0)}(s+i0) = \overline{D(s+i0)}/D(s+i0)$, so
   $$K(s+i0) = \rho_K(s)\,S_*^{(0)}(s+i0)^*, \qquad \rho_K(s) := \frac{\pi\lambda}{\sin(\pi\lambda)}|D(s+i0)|^2 > 0.$$
5. *Cauchy identity.* Apply Cauchy's theorem to $F(s) = \frac{K(s)[T(s)-T_*(s)]}{(s-s_B)^2}$ on $\mathbb{C}\setminus[4,\infty)$. The arc at $\infty$ vanishes since $F(s) = o(|s|^{-1})$, and the residue at $s_B$ is $c(g_{B,*}^2 - g_B^2)$. Real-analyticity gives
   $$c\,(g_{B,*}^2 - g_B^2) = \frac{1}{\pi}\int_4^\infty \frac{\operatorname{Im}\!\big[K(s+i0)(T(s+i0)-T_*(s+i0))\big]}{(s-s_B)^2}\,ds.$$
   Substituting $K(s+i0) = \rho_K S_*^*$ and $T - T_* = -4i\sqrt{s}(S_0 - S_*)$ with $|S_*|=1$ gives $\operatorname{Im}[K(T-T_*)] = 4\sqrt{s}\,\rho_K\,[1 - \operatorname{Re}(S_*^* S_0)] = 2\sqrt{s}\,\rho_K\,[1 - |S_0|^2 + |S_0 - S_*|^2]$, hence
   $$c\,(g_{B,*}^2 - g_B^2) = \frac{2}{\pi}\int_4^\infty \frac{\sqrt{s}\,\rho_K(s)}{(s-s_B)^2}\Big(1 - |S_0(s)|^2 + |S_0(s) - S_*(s)|^2\Big)\,ds \;\ge\; 0.$$
6. *Uniqueness.* The weight is strictly positive. Equality implies $S_0=S_*$ almost everywhere on the cut, hence everywhere on the open upper lip by continuity. The difference $T-T_*$ has zero boundary values there and extends by reflection across any open segment. The identity theorem then gives $T\equiv T_*$. Conversely §2.3 verifies admissibility and saturation by $T_*$. $\square$

### Theorem 2 (Single-channel pole-free amplitude bounds)

**Statement.** Fix $\lambda\in(0,1)$ and $s_*\in(-\infty,4)$. Let $T(s)$ be real-analytic and pole-free on $\mathbb{C}\setminus[4,\infty)$ with $T(s) = o(|s|)$ as $|s|\to\infty$, $T(s)=O(1)$ as $s\to 4$, and $|\cos(\pi\lambda) + \frac{i}{4\sqrt{s}}T(s+i0)|\le 1$ on $s>4$. Then
$$T_*^{(\infty)}(s_*;\lambda) \;\le\; T(s_*) \;\le\; -T_*^{(\infty)}(s_*;1-\lambda) = T_*^{\rm thresh}(s_*;\lambda),$$
with equality at either endpoint only for the corresponding function of §2.3. At $\lambda=0$ the same lower-bound argument gives $T(s_*)\ge-1/H^M(s_*)$. For the zero-coupling upper bound $T(s_*)\le0$ we impose $T(s)\to0$ as $s\to4$ in the slit plane.

**Proof.** Use the kernel
$$
 K_\infty(s;\lambda)=\frac{1}{\sigma_\lambda}
 \left(\frac{\sinh\alpha(s)}{4\pi\lambda\sqrt{s}}\right)^2,\qquad K_\infty(s;0)=H^M(s)^2 .
$$
It is positive at every real $s_*<4$ since $\sinh\alpha/a=h_\lambda\cosh\alpha$ there. It obeys the same integrable threshold estimate as $K$ and is $O(1/|s|)$ at infinity. Hence the small and large circles vanish for $K_\infty(s)[T(s)-T_*^{(\infty)}(s)]/(s-s_*)$. The critical zero-mode $S_\infty$ is the ratio of the conjugate of $\sinh\alpha/a$ to itself on the upper lip, by the limit of §2.3. With $\rho_\infty=|K_\infty|>0$ there, $K_\infty=\rho_\infty\overline{S_\infty}$. The calculation of Theorem 1 now gives
$$
 K_\infty(s_*;\lambda)[T(s_*)-T_*^{(\infty)}(s_*;\lambda)]
 =\frac{2}{\pi}\int_4^\infty
  \frac{\sqrt{s}\,\rho_\infty(s)}{s-s_*}
  \big(1-|S_0|^2+|S_0-S_\infty|^2\big)\,ds\ge0 .
$$
This proves the lower bound and the same reflection argument gives uniqueness. For $0<\lambda<1$, the transformation $(\lambda,T)\mapsto(1-\lambda,-T)$ sends $S_0\mapsto-S_0$. Applying the lower bound to the transformed problem yields the upper bound and its uniqueness.

At $\lambda=0$, unitarity gives $\operatorname{Im}T(s+i0)\ge |T(s+i0)|^2/(8\sqrt{s})$ for $s>4$. Apply Cauchy's theorem to $T(s)/[(4-s)(s-s_*)]$. The threshold circle vanishes under the additional limit assumption, so
$$
 \frac{T(s_*)}{4-s_*}
 =-\frac{1}{\pi}\int_4^\infty
  \frac{\operatorname{Im} T(s+i0)}{(s-4)(s-s_*)}\,ds\le0 .
$$
Equality forces $T=0$ on the cut and hence identically. $\square$

### Theorem 3 (Crossed cuts allowed, parity-even regular singlet at $\lambda=\pm1/2$)

**Statement.** In the strict large-$N$ limit impose $|b_m(\lambda)+if_I^{(m)}|\le1$ for all integers $m$ and $s>4$, with the AB term included as in §2.2. Suppose $T_I^{\rm reg}$ is even under $\theta\mapsto-\theta$ and regular in angle, with no remaining angular distributions. Assume joint analyticity on the connected physical sheet in $(s,t)$ with $u=4-s-t$, the usual channel cuts and the stipulated pole if present. We use analytic dependence on $t$ near physical interior angles up to the lips of the $s$ cut, and no other source of left-hand singularities. At $\lambda=\pm1/2$ the regular singlet then depends only on $s$. Under the other hypotheses of Theorems 1 and 2, their respective bounds and saturation statements apply.

**Proof.** For each $m>0$, parity of the regular part gives $f_I^{(m)}=f_I^{(-m)}=w$. The fixed terms $b_m,b_{-m}$ are $+i,-i$ in some order. Unitarity requires both
$$
 |1+w|\le1,\qquad |1-w|\le1.
$$
Adding the squared inequalities gives $2+2|w|^2\le2$. Thus all nonzero modes of the regular part vanish. The fixed term of the remaining wave is $b_0=\cos(\pi\lambda)$, precisely the zero-mode convention in Theorems 1 and 2.

Fourier uniqueness and angular regularity give a constant in angle on each physical lip. To continue this result, take two nearby fixed negative $t$ values in the physical range $4-s<t<0$ over a common open interval of $s>4$. The difference of the two amplitudes, with $u=4-s-t$ in each, has vanishing boundary values on that interval. Reflection in $s$ and the identity theorem make the difference zero in a neighborhood. Varying the two $t$ values and using holomorphy in $t$ makes the derivative at fixed $s$ vanish on an open set, hence on the connected sheet. One can see the resulting continuation in $s$ explicitly. For $|s|<R$, take $t=i(R+1)$ so that both $t$ and $u$ avoid their cuts. This defines a function of $s$ with only the stipulated $s$-channel singularities. For $R>4$ it agrees with the physical continuation just above the cut, since one may deform an interior negative $t$ into the upper half plane there. These continuations agree on overlapping slit disks by uniqueness. Thus crossed cuts introduce no left-hand cut in the resulting single-variable amplitude.

For saturation, let the scaled direct regular amplitude be $T_d(a,b,c)=T(b)/\sigma_\lambda$ with $T$ an extremizer of §2.3. Then crossing gives $T_I^{\rm reg}=T(s)$. The scaled nonsinglet regular amplitudes in §5.1 sample $T(t)$ and $T(u)$ at real nonpositive arguments in their physical regions. Their even-in-angle Fourier coefficients are real and obey the leading large-$N$ positivity conditions with equality. The singular part is fixed separately. This realizes the comparison amplitude at the order imposed here. $\square$

A parity-odd **regular** term can make the two coefficients different. The disk argument then has no common $w$, even at the half couplings. The parity-odd AB term was kept throughout.

### Theorem 4 (Restricted finite-level Type I $U(N)_N$ model, $N\ge2$)

**Statement.** Set $\kappa=2N$, $\lambda=\nu_I=1/2$, $\nu_{\rm Adj}=0$. Impose the phase-free crossing law on parity-even regular amplitudes after omitting the regular $O(1/\kappa)$ column of §2.2. Retain the prescribed forward terms, the analyticity used in Theorem 3 and partial-wave unitarity. Then the regular amplitudes vanish and $g_B^2=0$ in this model.

**Proof.** Now $C_e=0$, $C_d=1/\sin(\pi/\kappa)$ and $C_A=1/\cos(\pi/\kappa)$, both latter factors finite and nonzero. With $D_d$ the unscaled finite-$N$ direct regular amplitude,
$$
 T_I^{\rm reg}(s,t,u)=C_d D_d(u,s,t),\qquad
 T_{\rm Adj}^{\rm reg}(s,t,u)=C_A D_d(u,t,s).
$$
The singlet disk argument of Theorem 3 uses only $\nu_I$ and parity, so $T_I^{\rm reg}=g(s)$ and $D_d(a,b,c)=g(b)/C_d$. Thus $T_{\rm Adj}^{\rm reg}=(C_A/C_d)g(t)$ is real and even in angle on the physical $s$ cut, where $t\le0$. Its Fourier coefficients $f$ are real. Adjoint unitarity gives $|1+if|^2=1+f^2\le1$, forcing every coefficient to vanish. Hence $g$ vanishes at negative real arguments and therefore identically. Crossing then sets both FF regular amplitudes to zero. $\square$

This argument assumes the stated subtraction of the regular AB term and the Type I phases. The phase shifts in §2.1 change the hypotheses for $SU(N)_N$ and Type II $U(N)_N$. For $N=1$ at $\kappa=2$, $[2]_q=0$ and the adjoint argument does not apply.

---

## 4. Numerical checks of the reference amplitudes and kernels

[verify_exact_and_theorems.py](verify_exact_and_theorems.py) uses 50-decimal working precision for these checks. [exact_verification.json](exact_verification.json) contains the sample results and reference residues. At the tested points, the largest deviations in the zero-mode modulus, the critical Bose–Fermi relation and the threshold identity were $1.863\times10^{-42}$, $2.113\times10^{-50}$ and $1.069\times10^{-48}$, respectively. The maximum discrepancy in the Type I trigonometric crossing identity of §2.2 was $1.336\times10^{-51}$. These are numerical consistency tests of the formulas, separate from the proofs.

**Table 1. Kernel checks at $s_B=2$ and $s_*=4/3$.**

| $\lambda$ | $\lvert K(s_B)\rvert$ | $\lvert K'(s_B)\rvert$ | $c$ | Cauchy rel. err (Th. 1) | $\min\operatorname{Re}(K/\overline S_*)$ | max phase err | $K_\infty(4/3)$ | Cauchy rel. err (Th. 2) | Endpoint interval at $4/3$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.0e+00 | 3.2e-54 | 0.022843 | 0.00e+00 | 0.9995 | 1.90e-42 | 0.002059 | 5.07e-51 | $[-22.036232, 0.000000]$ |
| 0.10 | 0.0e+00 | 3.3e-52 | 0.022767 | 3.67e-51 | 0.9913 | 2.06e-42 | 0.002097 | 0.00e+00 | $[-21.706854, 2.683956]$ |
| 0.25 | 0.0e+00 | 4.6e-52 | 0.022339 | 1.87e-51 | 0.9478 | 2.83e-42 | 0.002308 | 0.00e+00 | $[-20.018472, 7.142295]$ |
| 0.50 | 0.0e+00 | 5.8e-53 | 0.020333 | 2.05e-51 | 0.7854 | 5.00e-42 | 0.003353 | 4.67e-51 | $[-14.531973, 14.531973]$ |
| 0.75 | 0.0e+00 | 1.3e-52 | 0.014829 | 1.41e-51 | 0.4880 | 7.49e-42 | 0.007438 | 4.21e-51 | $[-7.142295, 20.018472]$ |
| 0.90 | 0.0e+00 | 5.1e-52 | 0.007749 | 1.35e-51 | 0.2239 | 8.99e-42 | 0.021154 | 1.58e-50 | $[-2.683956, 21.706854]$ |
| -0.40 | 0.0e+00 | 1.2e-52 | 0.021395 | 1.95e-51 | 0.8648 | 4.05e-42 | — | — | — |

The phase check uses the ratio of imaginary to real parts of $K/\overline S_*$ in absolute value, with $s=x+i10^{-45}$. The Cauchy columns compare the derivative or value on the left with the cut integral on the right of
$$
 c=\frac1\pi\int_4^\infty\frac{\operatorname{Im}K(x+i0)}{(x-s_B)^3}\,dx,\qquad
 K_\infty(s_*)=\frac1\pi\int_4^\infty\frac{\operatorname{Im}K_\infty(x+i0)}{x-s_*}\,dx.
$$
We integrate on the lip using $\sqrt{x}=2\coth v$ with $0<v<\infty$, so $\alpha=\lambda(v+i\pi/2)$. This avoids displacing the integrable threshold singularity by a finite imaginary regulator. Zeros in these numerical columns mean no resolved difference at the working precision.

**Table 2. Adjoint diagnostic from inserting the leading large-$N$ amplitude at finite $N$ ($s_B=2$).**

| $\lambda$ | $j(0)$ | $N=10$ excess | $N=100$ excess | $N^2$ times excess ($N=100$) |
|---:|---:|---:|---:|---:|
| 0.00 | 101.9789 | 6.202e-01 | 8.092e-03 | 80.92 |
| 0.25 | 110.8818 | 7.091e-01 | 9.560e-03 | 95.60 |
| 0.50 | 146.4844 | 1.086e+00 | 1.663e-02 | 166.26 |
| 0.75 | 273.5849 | 2.563e+00 | 5.686e-02 | 568.59 |

The excess is $|S_{\rm Adj}^{(0)}(4^+)|-1=\sqrt{1+[j(0)/(8N)]^2}-1$ for the leading adjoint amplitude $j(0)/N$ alone. In [Jain et al., Eqs. (4.14)–(4.15)](https://arxiv.org/pdf/1404.6373), the exponential has phase $2\beta$ with $\beta=\lambda\arctan(q_{\rm E}/2)$. Writing $a_{\rm E}=4\pi\lambda q_{\rm E}$ and dividing numerator and denominator by $e^{i\beta}$ gives
$$
 j(q_{\rm E})=a_{\rm E}\,
 \frac{\tilde b_4^*\cos\beta+a_{\rm E}\sin\beta}
 {a_{\rm E}\cos\beta-\tilde b_4^*\sin\beta},
 \qquad
 j(0)=\frac{\tilde b_4^*}{1-\tilde b_4^*/(8\pi)}.
$$
Here $\lambda=0$ uses the continuous limit. The earlier trigonometric evaluation used $2\beta$ in place of $\beta$ at nonzero momentum. The corrected code checks $\sigma_\lambda j(q_{\rm E})=T_*(-q_{\rm E}^2)$ at $q_{\rm E}=0,10^{-12},0.1,1,10$ for all four rows, with maximum absolute difference below $2\times10^{-48}$. The diagnostic is $O(1/N^2)$ at fixed coupling. Corrections to the amplitude at that order can affect the comparison. For nonzero coupling and momentum we also check the trigonometric formula directly against the exponential in Eq. (4.15), using 20 guard digits for the subtraction near zero. This diagnostic is independent of Suites A–C.

---

## 5. Numerical 2+1D $\rho$-Disk S-Matrix Bootstrap

### 5.1 Setup and interpretation of residuals

Use the conformal map
$$
 \rho(z)=\frac{\sqrt{4-s_0}-\sqrt{4-z}}{\sqrt{4-s_0}+\sqrt{4-z}}
$$
with $s_0=2$ in Suite A and $s_0=4/3$ in B and C. On the upper lip $\sqrt{4-s}=-i\sqrt{s-4}$, so $\rho=e^{i\phi}$ gives $s=4+(4-s_0)\tan^2(\phi/2)$. The physical scattering angle $\theta$ fixes $t=-(s-4)\sin^2(\theta/2)$ and $u=-(s-4)\cos^2(\theta/2)$. The coefficients are real. We use CVXPY with CLARABEL and target absolute gap, relative gap and feasibility tolerances of $10^{-10}$ in A, $10^{-9}$ in B and $10^{-8}$ in C. A requested tolerance is not an achieved error bound. Solver status refers to the sampled problem. The basis restricts the class of amplitudes, while testing only finitely many waves and energies relaxes unitarity. Consequently a sampled objective can lie on either side of a continuum optimum.

**Suite A.** In the single-channel sector we use
$$
 T(s)=\frac{g_B^2}{s_B-s}+c_\infty\sqrt{4-s}+\sum_{n=0}^{N_{\max}}c_n\rho(s)^n .
$$
The pole is omitted in the pole-free test. We impose the zero-mode disk on $M_{\rm grid}$ points $\rho=e^{i\phi_j}$ with $\phi_j=\pi(j+1/2)/M_{\rm grid}$ and test on 2,000 points. The separate A4 benchmark adds terms $\mu_j/(s+x_j)$ with $\mu_j\ge0$, $x_j>0$. It does not impose multi-channel crossing.

**Suite B.** In the strict large-$N$ limit the scaled direct regular amplitude $T_d(a_1,a_2,a_3)$ uses a constant, $1/(s_B-a_2)$ if there is a pole, $\sqrt{4-a_i}$, $\rho(a_i)^n$ for $1\le n\le N_1$, and $\rho(a_i)^p\rho(a_j)^q$ for $i<j$, $p,q\ge1$, $p+q\le N_2$. This is a parity-even regular basis. The separate singular AB term remains in $b_m$. The regular crossing rules are
$$
 T_I=\sigma_\lambda T_d(u,s,t),\quad
 NT_{\rm Adj}=T_d(u,t,s),\quad
 NT_{s,a}=T_d(s,t,u)\pm T_d(s,u,t).
$$
In particular the pole objective is $\sigma_\lambda$ times the coefficient of $1/(s_B-a_2)$. The pole-free observable is the regular singlet at $s=t=u=4/3$.

For $|m|\le m_{\max}$ we impose $|b_m(\lambda)+if_I^{(m)}|\le1$. Write $\tilde f_c=N f_c$ for the nonsinglet coefficients. At leading order in $1/N$ their disk inequalities give
$$
 \operatorname{Im}\tilde f_{\rm Adj}^{(m)}\ge0,\qquad
 \operatorname{Im}\tilde f_s^{(2r)}\ge0,\qquad
 \operatorname{Im}\tilde f_a^{(2r+1)}\ge0 .
$$
Indeed the $O(1/N)$ shift of the fixed term from 1 is imaginary and does not contribute to the linear change in the squared modulus. The regular $O(1/\kappa)$ adjoint AB contribution in §2.2 has real Fourier coefficients and also drops out of these leading inequalities. The minima reported for these channels use the **scaled** coefficients. They should be compared directly with zero.

The fit uses $M_s$ evenly spaced $\phi$ values in $[10^{-4},\pi-10^{-4}]$ and 30 logarithmically spaced values of $s-4$ from $10^{-6}$ to $10^8$. The angular projection uses $\theta_j=2\pi j/K_\theta$ for $0\le j<K_\theta$. The out-of-sample (OOS) test uses $K_\theta=80$ and $|m|\le m_{\max}+8$. Its 148 distinct energies are the union of 40 logarithmic points in $s-4\in[10^{-7},10^{-1}]$, 60 linear points in $s\in[4.1,60]$ and 50 logarithmic points in $s\in[60,10^{10}]$. The reported singlet excess $v_I=\max_{s,m}(|S_I^{(m)}|-1)$ is measured on this test grid unless specified. A positive $v_I$ or negative scaled minimum signals a residual in that evaluation. Signs at the level of roundoff should be treated with caution. Neither quantity estimates the error in $g_B^2$.

**Suite C.** The finite-$N$ model uses the Type I coefficients $C_d,C_e,C_A$ and phases from §2.1. It drops the regular $O(1/\kappa)$ AB column of §2.2 and approximates the identical-particle prescription by integer even/odd modes. With $q_i=\sqrt{4-a_i}$ and $P=E\sqrt{stu}$, the seven additional odd structures are $iP/(2+q_i)^2$ times $1$ or $\rho(a_i)$ and $iP/[(2+q_1)(2+q_3)]$. They are omitted for the parity-even C3 and S3 tests. These finite-level computations are separate from the strict large-$N$ evidence.

### 5.2 Suite A results (`bootstrap_results.json` & `supplemental_results.json`)

**Table 3 (A1). Single-channel pole objectives at $s_B=2$.**

| $\lambda$ | $N_{\max}$ | $M_{\rm grid}$ | Sampled $g_B^2$ | $g_{B,*}^2$ | Ratio | OOS viol. | Status |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0.00 | 10 | 80 | 130.4987264 | 133.4098985 | 0.97817874 | +8.41e-02 | `optimal` |
| 0.00 | 20 | 120 | 132.3588343 | 133.4098985 | 0.99212154 | +7.61e-02 | `optimal` |
| 0.00 | 40 | 200 | 133.0617432 | 133.4098985 | 0.99739033 | +6.48e-02 | `optimal` |
| 0.00 | 80 | 400 | 133.2933956 | 133.4098985 | 0.99912673 | +4.68e-02 | `optimal` |
| 0.00 | 120 | 600 | 133.3505117 | 133.4098985 | 0.99955486 | +3.59e-02 | `optimal` |
| 0.00 | 160 | 800 | 133.3734984 | 133.4098985 | 0.99972716 | +2.85e-02 | `optimal` |
| 0.25 | 10 | 80 | 125.7059044 | 126.9756012 | 0.99000047 | +4.13e-02 | `optimal` |
| 0.25 | 20 | 120 | 126.5455363 | 126.9756012 | 0.99661301 | +3.35e-02 | `optimal` |
| 0.25 | 40 | 200 | 126.8433506 | 126.9756012 | 0.99895846 | +2.53e-02 | `optimal` |
| 0.25 | 80 | 400 | 126.9361487 | 126.9756012 | 0.99968929 | +1.51e-02 | `optimal` |
| 0.25 | 120 | 600 | 126.9565717 | 126.9756012 | 0.99985013 | +1.06e-02 | `optimal_inaccurate` |
| 0.25 | 160 | 800 | 126.9643371 | 126.9756012 | 0.99991129 | +7.73e-03 | `optimal_inaccurate` |
| 0.50 | 10 | 80 | 109.2548340 | 109.2548340 | 1.00000000 | -1.67e-11 | `optimal` |
| 0.50 | 20 | 120 | 109.2548340 | 109.2548340 | 1.00000000 | -1.05e-10 | `optimal` |
| 0.50 | 40 | 200 | 109.2548340 | 109.2548340 | 1.00000000 | -1.75e-10 | `optimal` |
| 0.50 | 80 | 400 | 109.2548340 | 109.2548340 | 1.00000000 | +3.30e-11 | `optimal_inaccurate` |
| 0.50 | 120 | 600 | 109.2548337 | 109.2548340 | 1.00000000 | -2.32e-09 | `optimal_inaccurate` |
| 0.50 | 160 | 800 | 109.2548340 | 109.2548340 | 1.00000000 | +1.91e-12 | `optimal` |
| 0.75 | 10 | 80 | 84.2172526 | 84.4233671 | 0.99755856 | +1.31e-04 | `optimal` |
| 0.75 | 20 | 120 | 84.3686216 | 84.4233671 | 0.99935154 | +8.59e-05 | `optimal` |
| 0.75 | 40 | 200 | 84.4088787 | 84.4233671 | 0.99982838 | +5.88e-05 | `optimal` |
| 0.75 | 80 | 400 | 84.4196760 | 84.4233671 | 0.99995628 | +2.03e-05 | `optimal_inaccurate` |
| 0.75 | 120 | 600 | 84.4217167 | 84.4233671 | 0.99998045 | +1.12e-05 | `optimal_inaccurate` |
| 0.75 | 160 | 800 | 84.4224364 | 84.4233671 | 0.99998898 | +6.39e-06 | `optimal_inaccurate` |

At $\lambda=0.50$ and $s_B=s_0=2$, the explicit reference has a simple representation in this basis. Subtracting the pole and a term proportional to $\sqrt{4-s}$ leaves a linear polynomial in $\rho$. Agreement to the displayed precision at small cutoff is therefore expected.

**Table 4 (A2). Single-channel $(\lambda, s_B)$ scan at $N_{\max}=80, M_{\rm grid}=400$.**

| $\lambda$ | $s_B=0.5$ (ratio) | $s_B=1.0$ (ratio) | $s_B=2.0$ (ratio) | $s_B=3.0$ (ratio) | $s_B=3.5$ (ratio) |
|---:|---:|---:|---:|---:|---:|
| 0.00 | 256.9442 (0.99941) | 214.0090 (0.99934) | 133.2934 (0.99913) | 60.7352 (0.99857) | 28.3887 (0.99765) |
| 0.25 | 246.4339 (0.99980) | 204.8592 (0.99977) | 126.9361 (0.99969) | 57.3265 (0.99947) | 26.5705 (0.99907) |
| 0.50 | 216.7664 (1.00000) | 179.1384 (1.00000) | 109.2548 (1.00000) | 48.0000 (1.00000) | 21.6569 (1.00000) |
| 0.75 | 173.7023 (0.99997) | 142.1417 (0.99997) | 84.4197 (0.99996) | 35.3982 (0.99992) | 15.2405 (0.99985) |

The exact references are in `exact_verification.json`. In Table 4, the $\lambda=0,0.25$ rows and $(\lambda,s_B)=(0.50,1.0)$ returned `optimal`. All other entries returned `optimal_inaccurate`. The largest OOS excess in each row, in order, was approximately $5.53\times10^{-2}$, $2.05\times10^{-2}$, $4.27\times10^{-11}$ and $4.52\times10^{-5}$. The proof of the bound uses the kernel, independently of these approximations.

**Table 5 (A3 & S1–S2). Single-channel pole-free $T(s_*)$ at $s_*=4/3$ and $s_*=2.0$ ($N_{\max}=80, M_{\rm grid}=400$).**

| $\lambda$ | $T_{\min}(4/3)$ (exact) | $T_{\max}(4/3)$ (exact) | $T_{\min}(2.0)$ (exact) | $T_{\max}(2.0)$ (exact) |
|---:|---:|---:|---:|---:|
| 0.00 | -22.02948 (-22.03623) | 0.58580 (0.00000) | -20.14427 (-20.16345) | 0.00159 (0.00000) |
| 0.10 | -21.70170 (-21.70685) | 2.68394 (2.68396) | — | — |
| 0.25 | -20.01667 (-20.01847) | 7.14223 (7.14230) | -18.44357 (-18.44633) | 6.90782 (6.90788) |
| 0.50 | -14.53197 (-14.53197) | 14.53197 (14.53197) | -13.65685 (-13.65685) | 13.65685 (13.65685) |
| 0.75 | -7.14223 (-7.14230) | 20.01667 (20.01847) | -6.90782 (-6.90788) | 18.44357 (18.44633) |
| 0.90 | -2.68394 (-2.68396) | 21.70170 (21.70685) | — | — |

**Threshold sampling at $\lambda=0$.** The upper reference $0$ in Tables 1, 5 and 9 uses $T(4)=0$ in the single-variable problem. The fits sample the open cut without imposing this endpoint equality. The uniform A3 fit gave $0.585799$ for the maximum at $4/3$, with an excess of $1.03\times10^{-2}$ on its 2,000-point test. S1 tested the same fit with extra points near both ends of the $\phi$ interval and found $1.28\times10^{-2}$. Adding 60 logarithmically spaced fit points from $10^{-10}$ to $10^{-2}$ at each end reduced the objective to $0.000701$ and the S1 excess to $6.29\times10^{-7}$. With 120 powers and 600 uniform points plus the same clustering, the objective was $0.000773$. Both clustered runs returned `optimal_inaccurate`. The $s_*=2$ column uses S2 with 40 extra points at each end starting at $10^{-8}$.

**Table 6 (A4). 1D + negative left-hand cut benchmark ($\sigma_-\le 0$ on $s\le 0$, 60 poles in $[10^{-4}, 10^4]$, $N_{\max}=30, M_{\rm grid}=200$).**

| $\lambda$ | 1D+LHC $g_B^2$ | No-LHC exact | Ratio | OOS viol. | Status |
|---:|---:|---:|---:|---:|---|
| 0.00 | 718.0671 | 133.4099 | 5.382 | +6.74e-02 | `optimal` |
| 0.25 | 698.2563 | 126.9756 | 5.499 | +2.94e-02 | `optimal` |
| 0.50 | 636.7613 | 109.2548 | 5.828 | -1.31e-09 | `optimal_inaccurate` |
| 0.75 | 542.7020 | 84.4234 | 6.428 | +8.59e-05 | `optimal` |

Here a set of left-hand poles is allowed independently of the crossed-channel unitarity conditions. The larger objectives illustrate the effect of this change in the sampled one-variable problem. They supply no test of feasibility in Suite B or evidence against multi-channel extremality.

### 5.3 Suite B results for parity-even regular amplitudes in the strict large-$N$ limit

**Table 7 (B1). Multi-channel $\lambda$ scan ($s_B=2.0$, $(N_1,N_2)=(8,4)$, $m_{\max}=10$, $M_s=100$, $K_\theta=48$).**

| $\lambda$ | Sampled $g_B^2$ | $g_{B,*}^2$ | Ratio | OOS `viol_I` (worst $m,s$) | OOS `min ImA` | `non2` coeff | Status |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0.00 | 937.2835 | 133.4099 | 7.02559 | +1.44e-03 (0, 129.9) | -7.0e-02 | 1.23e+04 | `optimal` |
| 0.05 | 885.1228 | 133.1472 | 6.64770 | +2.70e-03 (4, 1942) | -7.5e-02 | 1.11e+04 | `optimal` |
| 0.10 | 466.1820 | 132.3618 | 3.52203 | +4.40e-03 (2, 6190) | -7.5e-02 | 5.64e+03 | `optimal_inaccurate` |
| 0.12 | 455.5928 | 131.9029 | 3.45400 | +4.39e-03 (2, 6190) | -2.7e-03 | 5.25e+03 | `optimal_inaccurate` |
| 0.15 | 276.4229 | 131.0617 | 2.10910 | +3.87e-03 (-16, 896.8) | -8.3e-04 | 2.23e+03 | `optimal_inaccurate` |
| 0.20 | 125.5480 | 129.2603 | 0.97128 | +4.78e-05 (0, 17.36) | -9.1e-15 | 1.64e-03 | `optimal` |
| 0.25 | 124.2174 | 126.9756 | 0.97828 | +3.62e-05 (0, 17.36) | -9.6e-15 | 1.02e-04 | `optimal` |
| 0.35 | 119.7746 | 121.0532 | 0.98944 | +1.63e-05 (0, 17.36) | -1.1e-14 | 8.64e-04 | `optimal` |
| 0.50 | 109.2549 | 109.2548 | 1.00000 | +4.13e-09 (-4, 88.3) | -6.8e-14 | 3.45e-04 | `optimal` |
| 0.75 | 84.0254 | 84.4234 | 0.99529 | +8.23e-06 (0, 33.47) | -2.4e-11 | 4.76e-04 | `optimal` |

**What Table 7 tests.** The ratios $0.98944$ at $\lambda=0.35$ and $0.99529$ at $0.75$ give finite-basis evidence for the pole objective. The value at $\lambda=0.50$ is a check on Theorem 3. At $\lambda=0.20$ and $0.25$ the larger-basis tests in Tables 8a–8c leave extremality undecided.

The crossing construction at the end of Theorem 3 makes the exact $T_*(s)$ an admissible comparison in the strict large-$N$ problem for every coupling tested. Only the step forcing angular independence needs $\lambda=\pm1/2$. Thus a sampled ratio below one cannot be an upper bound on the continuum maximum. A ratio above one would require a feasible amplitude to establish non-extremality.

The `non2` column is the largest absolute coefficient of a basis function involving argument 1 or 3 of the direct amplitude. It is basis dependent and a small value does not establish the absence of crossed cuts.

**The tested points through $\lambda=0.15$ are undecided.** The singlet excesses in the first five rows are $1.44\times10^{-3}$ to $4.40\times10^{-3}$, and the crossed-channel positivity tests also fail. At $\lambda=0$, the objective changes from $646.53$ to $937.28$ to $1123.23$ as the truncation changes (Table 8), against $133.41$ in the single-channel sector. Raising $(m_{\max},K_\theta)$ from $(10,48)$ to $(14,96)$ at fixed $(8,4)$ and $M_s=100$ gives $938.21$, but the singlet excess is $2.16\times10^{-3}$ and the minimum adjoint imaginary part is $-0.102$ (`S5`). Stability in one comparison does not resolve the cutoff dependence or restore unitarity.

**Table 8 (B2 and added comparisons). Multi-channel dependence on $(N_1, N_2, m_{\max}, M_s, K_\theta)$.**

| $\lambda$ | $(N_1,N_2)$ | $m_{\max}$ | $M_s$ | $K_\theta$ | Sampled $g_B^2$ | Ratio | OOS `viol_I` | OOS `min ImA` | `non2` coeff | Status |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0.00 | (6,3) | 6 | 80 | 32 | 646.5297 | 4.84619 | +2.14e-03 | -1.6e-02 | 3.87e+03 | `optimal` |
| 0.00 | (8,4) | 10 | 100 | 48 | 937.2835 | 7.02559 | +1.44e-03 | -7.0e-02 | 1.23e+04 | `optimal` |
| 0.00 | (10,5) | 12 | 120 | 64 | 1123.2287 | 8.41938 | +8.55e-04 | -3.2e-02 | 1.85e+04 | `optimal` |
| 0.25 | (6,3) | 6 | 80 | 32 | 123.0505 | 0.96909 | +4.97e-05 | -1.2e-14 | 4.75e-04 | `optimal` |
| 0.25 | (8,4) | 10 | 100 | 48 | 124.2174 | 0.97828 | +3.62e-05 | -9.6e-15 | 1.02e-04 | `optimal` |
| 0.25 | (10,5) | 12 | 120 | 64 | 124.9156 | 0.98378 | +1.40e-05 | -9.7e-15 | 4.39e-04 | `optimal` |
| 0.35 | (8,4) | 10 | 100 | 48 | 119.7746 | 0.98944 | +1.63e-05 | -1.1e-14 | 8.64e-04 | `optimal` |
| 0.35 | (10,5) | 12 | 120 | 64 | 120.1120 | 0.99222 | +8.59e-06 | -1.1e-14 | 2.15e-04 | `optimal` |
| 0.35 | (12,6) | 12 | 100 | 56 | 120.3348 | 0.99407 | +1.34e-05 | -1.9e-09 | 1.04e-04 | `optimal` |
| 0.50 | (6,3) | 6 | 80 | 32 | 109.2549 | 1.00000 | +1.05e-08 | -1.5e-14 | 1.91e-04 | `optimal_inaccurate` |
| 0.50 | (8,4) | 10 | 100 | 48 | 109.2549 | 1.00000 | +4.13e-09 | -6.8e-14 | 3.45e-04 | `optimal` |
| 0.50 | (10,5) | 12 | 120 | 64 | 109.2549 | 1.00000 | +3.37e-09 | -1.3e-14 | 5.21e-04 | `optimal` |
| 0.75 | (6,3) | 6 | 80 | 32 | 83.7877 | 0.99247 | +1.31e-04 | -1.6e-11 | 5.92e-05 | `optimal` |
| 0.75 | (8,4) | 10 | 100 | 48 | 84.0254 | 0.99529 | +8.23e-06 | -2.4e-11 | 4.76e-04 | `optimal` |
| 0.75 | (10,5) | 12 | 120 | 64 | 84.1544 | 0.99681 | +1.91e-05 | -2.4e-14 | 2.48e-04 | `optimal` |
| 0.75 | (12,6) | 12 | 100 | 56 | 84.2297 | 0.99771 | +6.46e-05 | -5.5e-13 | 3.91e-03 | `optimal` |

**Checks at $\lambda=0.35$ and $0.75$.** For each coupling we tested the two larger configurations used below at $0.20$ and $0.25$. Table 8 combines B2, the $0.35$ baseline from Table 7 and the three additional fits labeled `comparison` in [review_results.json](review_results.json). B2 already includes $(10,5)$ at $0.75$. At $(12,6)$ the ratios are $0.99407$ and $0.99771$. Both solves returned `optimal`. The OOS singlet excesses, $1.34\times10^{-5}$ and $6.46\times10^{-5}$, are larger than those at $(10,5)$. The basis increases while $M_s$ and $K_\theta$ decrease between these runs. The objectives agree more closely with the exact values, but this comparison gives no convergence estimate.

**Table 8a. Larger bases and matched controls at $s_B=2$ ([review_results.json](review_results.json)).** At each coupling the smaller basis is a control on the same fit grid. Here $v_I$ is the largest sampled $\lvert S_I^{(m)}\rvert-1$ on the original out-of-sample grid with $K_\theta=80$ and $\lvert m\rvert\le20$.

| $\lambda$ | $(N_1,N_2)$ | $(m_{\max},M_s,K_\theta)$ fitted | $g_B^2$ returned | $g_{B,*}^2$ | Ratio | $v_I$ | Worst $(m,s)$ | Minimum $\mathrm{Im}\,\tilde f_{\rm Adj}$ | Status (iterations) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0.20 | (8,4) | (12,120,64) | 125.5460 | 129.2603 | 0.97127 | +1.50e-05 | (0,16.42) | -9.18e-15 | `optimal` (89) |
| 0.20 | (10,5) | (12,120,64) | 194.9963 | 129.2603 | 1.50856 | +1.02e-03 | (20,896.81) | -5.54e-05 | `optimal_inaccurate` (200) |
| 0.25 | (10,5) | (12,100,56) | 124.9134 | 126.9756 | 0.98376 | +3.63e-05 | (0,23.05) | -9.62e-15 | `optimal` (90) |
| 0.25 | (12,6) | (12,100,56) | 160.0572 | 126.9756 | 1.26054 | +7.69e-04 | (-18,414.11) | -1.27e-04 | `optimal_inaccurate` (200) |

**Both points are undecided.** The $(8,4)$ ratios in Table 7 were $0.97128$ and $0.97828$, respectively. Even the $(10,5)$ result of $0.98378$ at $\lambda=0.25$ in Table 8 misses the change seen in Table 8a. Between Table 7 and Table 8a both basis and sampling change. The worst waves of both larger fits in Table 8a are outside the fitted $\lvert m\rvert\le12$, and the negative adjoint minima violate a separate positivity condition. Neither the smaller near-agreement nor the larger overshoots determine the continuum optimum. In particular, these runs do not establish non-extremality.

**Fixed-grid controls.** Holding $m_{\max},M_s,K_\theta$ fixed at each coupling, the objective ratio rises from $0.97127$ to $1.50856$ at $\lambda=0.20$ and from $0.98376$ to $1.26054$ at $\lambda=0.25$. The controls returned `optimal` with smaller residuals. Both larger runs reached 200 iterations with `optimal_inaccurate`. Solver accuracy also changed, so the size of the jump cannot be assigned to basis truncation alone.

The saved coefficients permit a separate Fourier check without a new optimization. `python3 review_checks.py --verify` evaluates the named basis functions, projects with an FFT and checks the objective and exact reference independently. In Table 8b the first four excesses in each row change one input at a time. Starting on the fit grid, we first use 80 angles at the fit energies, then switch to the test energies, then extend the wave cutoff to 20. The last two columns repeat the cosine projection at the worst $(m,s)$ of each larger fit in Table 8a. These pairs and the coefficients stay fixed when increasing the number of angles.

**Table 8b. Singlet excesses for the two larger fits.** Both fit columns use $\lvert m\rvert\le12$. Both test maxima use 80 angles.

| $\lambda$ | Fit as solved | Fit, 80 angles | Test, $\lvert m\rvert\le12$ | Test, $\lvert m\rvert\le20$ | Fixed pair, 320 angles | Fixed pair, 1280 angles |
|---:|---:|---:|---:|---:|---:|---:|
| 0.20 | +3.82e-05 | +2.00e-04 | +2.62e-04 | +1.02e-03 | +1.01263e-03 | +1.01263e-03 |
| 0.25 | +1.57e-05 | +1.57e-05 | +1.25e-04 | +7.69e-04 | +7.68581e-04 | +7.68581e-04 |

**Table 8c. Raising the fitted wave cutoff to $m_{\max}=20$.** We refit the larger bases of Table 8a at $s_B=2$ with their original energy and angle grids, now including the $m=20$ and $m=-18$ waves among the constraints. The test energies are unchanged. The first test uses the same 80 angles, 148 energies and $\lvert m\rvert\le20$ as Table 8a. The second extends that test to $\lvert m\rvert\le28$. The adjoint minimum uses the extended test.

| $\lambda$ | Basis | $g_B^2$ (ratio) | Fit $v_I$ | Test $v_I$ to 20 | Test $v_I$ to 28 (worst $m,s$) | Min $\mathrm{Im}\,\tilde f_{\rm Adj}$ | Status (iterations) |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0.20 | (10,5) | 176.8856 (1.36845) | +2.84e-05 | +2.79e-05 | +2.23e-04 (28, 1942) | -4.00e-05 | `optimal_inaccurate` (200) |
| 0.25 | (12,6) | 137.8478 (1.08562) | +1.27e-05 | +4.67e-04 | +4.67e-04 (0, 129.9) | -4.41e-04 | `optimal_inaccurate` (200) |

With the higher cutoff, the objectives fall from $194.9963$ to $176.8856$ and from $160.0572$ to $137.8478$. Both refits still reach 200 iterations with `optimal_inaccurate`. At $\lambda=0.20$ the largest extended-test violation is now at $m=28$, again beyond the fitted cutoff. At $\lambda=0.25$ it is at $m=0$, already included in both fits. The negative adjoint minima also persist. Raising the wave cutoff alone does not settle either case.

**Check with bounded angular error.** [verify_waves.py](verify_waves.py) encloses the continuous angular projection for each of the four larger fits at its reported worst $(m,s)$, using the full-precision energy and saved coefficients in [review_results.json](review_results.json). The following intervals enclose $\lvert S_I^{(m)}(s)\rvert-1$ for $\lambda=0.20$ and $0.25$, respectively.

- At $m_{\max}=12$ (Table 8a) they are $[0.001012627460,0.001012627461]$ and $[0.000768581310,0.000768581311]$.
- At $m_{\max}=20$ (Table 8c) they are $[0.000177147895,0.000177147896]$ and $[0.000466949219,0.000466949220]$.

The script uses integer intervals for a 1,024-angle sum, including the angle-independent terms for $m=0$. For these energies the regular angular function is analytic on $\lvert\operatorname{Im}\theta\rvert\le1/20$, where $\operatorname{Re}t,\operatorname{Re}u<4$. Each basis factor is bounded by $2\sqrt s$ on this strip. With fewer than 100 coefficients of magnitude below 1,000, the normalized regular singlet is bounded by $M=50000$. Shifting the Fourier contour bounds the omitted aliases by $2M r^{1024-|m|}/(1-r^{1024})$ with $r=20/21>e^{-1/20}$. The intervals include that error. In particular, finer angular integration changes the excess at $m=28$ appreciably, but its sign remains positive. This excludes **these four fitted amplitudes** as counterexamples. It gives no bound on the multi-channel optimum.

**Table 9 (B3). Multi-channel pole-free $T_I(4/3)$ ($(N_1,N_2)=(8,4)$, $m_{\max}=10$, $M_s=100$, $K_\theta=48$).**

| $\lambda$ | Sampled min (exact) | `viol_I` / `non2` | Sampled max (exact) | `viol_I` / `non2` | Status (min/max) |
|---:|---:|---:|---:|---:|---|
| 0.00 | -193.6357 (-22.0362) | +1.55e-03 / 6.4e+03 | 65.3104 (0.0000) | +3.78e-03 / 3.7e+03 | `optimal`/`optimal` |
| 0.25 | -19.8487 (-20.0185) | +1.27e-05 / 7.7e-04 | 7.1358 (7.1423) | +8.12e-07 / 1.9e-03 | `optimal_inaccurate`/`optimal_inaccurate` |
| 0.50 | -14.5320 (-14.5320) | +1.24e-08 / 9.4e-04 | 14.5320 (14.5320) | +4.80e-09 / 3.7e-04 | `optimal_inaccurate`/`optimal_inaccurate` |
| 0.75 | -7.1357 (-7.1423) | +9.86e-07 / 2.5e-04 | 19.8486 (20.0185) | +1.33e-05 / 1.1e-03 | `optimal_inaccurate`/`optimal_inaccurate` |

Table 9 compares sampled extrema with the single-channel endpoints at the symmetric point. The $\lambda=0.25$ row is a single truncation with two `optimal_inaccurate` statuses. The $\lambda=0$ row violates unitarity off the fit grid. Neither row settles the pole-free multi-channel problem. Table 9 has no $\lambda=0.20$ or $0.35$ test.

### 5.4 Suite C results for finite-$N$ $q$-deformed crossing (`bootstrap_results.json` and `supplemental_results.json`)

**Table 10 (C1 & C2). Finite-$N$ `max g_B^2` ($s_B=2.0$) and pole-free $T_I(4/3)$ at $(N_1,N_2)=(8,3), m_{\max}=4, M_s=60, K_\theta=32$ (`add_odd=True`).**

| $\lambda$ | $N$ | $C_d$ | Sampled $g_B^2$ (ratio to $N\to\infty$) | Status (`C1`) | Pole-free $T_I(4/3)$ ($\lambda=0.50$, `C2`) | Status (`C2`) |
|---:|---:|---:|---:|---|---|---|
| 0.00 | 10 | 10.00 | 81.0433 (0.60748) | `optimal` | — | — |
| 0.00 | 20 | 20.00 | 80.9551 (0.60682) | `optimal` | — | — |
| 0.00 | 50 | 50.00 | 82.7790 (0.62049) | `optimal` | — | — |
| 0.00 | 100 | 100.00 | 87.3022 (0.65439) | `optimal` | — | — |
| 0.00 | 500 | 500.00 | 95.4429 (0.71541) | `optimal` | — | — |
| 0.50 | 10 | 6.39 | 0.6027 (0.00552) | `optimal_inaccurate` | $[-0.8177, 0.0784]$ | `optimal_inaccurate`/`optimal_inaccurate` |
| 0.50 | 20 | 12.75 | 1.1418 (0.01045) | `optimal_inaccurate` | $[-0.8133, 0.2186]$ | `optimal_inaccurate`/`optimal_inaccurate` |
| 0.50 | 50 | 31.84 | 1.4962 (0.01369) | `optimal_inaccurate` | $[-1.8034, 0.6683]$ | `optimal_inaccurate`/`optimal_inaccurate` |
| 0.50 | 100 | 63.66 | 2.1680 (0.01984) | `optimal_inaccurate` | $[-2.0937, 1.2507]$ | `optimal_inaccurate`/`optimal_inaccurate` |
| 0.50 | 500 | 318.31 | 24.8118 (0.22710) | `optimal_inaccurate` | $[-5.7792, 6.2186]$ | `optimal_inaccurate`/`optimal_inaccurate` |

*(Compare `C2` against the $N\to\infty$ exact interval $[-14.5320, 14.5320]$.)*

**Table 11 (S4). Finite-$N$ out-of-sample unitarity checks across $\lambda\in\{0, 0.25, 0.50, 0.75\}$ (`add_odd=True`, denser $s$-grid to $10^8$, $|m|\le 10$).**

| $\lambda$ | $N$ | $g_B^2$ (ratio) | `vI` | `vA` | `vs` | `va` | Status |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0.00 | 10 | 81.0433 (0.6075) | +1.2e-03 | +4.6e-05 | +2.6e-06 | +4.6e-05 | `optimal` |
| 0.00 | 50 | 82.7790 (0.6205) | +1.8e-03 | +1.2e-05 | +3.9e-05 | +1.3e-05 | `optimal` |
| 0.00 | 100 | 87.3022 (0.6544) | +5.7e-04 | +1.3e-05 | +1.8e-07 | +7.6e-06 | `optimal` |
| 0.25 | 10 | 0.5300 (0.0042) | +1.8e-06 | +2.3e-06 | +3.3e-06 | +4.2e-07 | `optimal_inaccurate` |
| 0.25 | 50 | 1.5929 (0.0125) | +2.3e-05 | +3.2e-06 | +2.1e-06 | +2.6e-07 | `optimal_inaccurate` |
| 0.25 | 100 | 3.3014 (0.0260) | +3.9e-04 | +3.1e-06 | +7.9e-07 | +6.9e-07 | `optimal_inaccurate` |
| 0.50 | 10 | 0.6027 (0.0055) | +1.2e-06 | +1.4e-06 | +8.6e-06 | +4.5e-07 | `optimal_inaccurate` |
| 0.50 | 50 | 1.4962 (0.0137) | +1.2e-04 | +4.9e-07 | +1.3e-06 | +1.3e-06 | `optimal_inaccurate` |
| 0.50 | 100 | 2.1680 (0.0198) | +1.0e-04 | +7.1e-07 | +1.1e-06 | +3.6e-07 | `optimal_inaccurate` |
| 0.75 | 10 | 0.0181 (0.0002) | +8.1e-07 | +1.8e-07 | +1.3e-06 | +1.1e-06 | `optimal_inaccurate` |
| 0.75 | 50 | 0.1138 (0.0013) | +1.1e-03 | +2.9e-07 | +1.4e-05 | +3.1e-07 | `optimal_inaccurate` |
| 0.75 | 100 | 0.1415 (0.0017) | +5.7e-04 | +2.8e-07 | +3.8e-06 | +5.0e-07 | `optimal_inaccurate` |

**Scope of the finite-level tests.** For $\lambda=0$, the rows are the $k\to\infty$ limit at fixed $N$. For positive $\lambda$, the code sets $\kappa=N/\lambda$. At $\lambda=0.75$ in Table 11 this gives $k=N/3$, which is nonintegral at the displayed ranks. These rows test the trigonometric formulas by interpolation only.

**Parity-even diagnostic (C3 and S3).** At $\lambda=0.50$ and $N=10$, S3 returns $0.17216,0.16826,0.14645,0.14734$ as $(m_{\max},M_s,K_\theta)$ passes through $(4,60,32)$, $(8,80,48)$, $(12,100,64)$ and $(16,120,80)$. All statuses are `optimal_inaccurate`. The first and last OOS adjoint excesses are $8.66\times10^{-8}$ and $1.52\times10^{-8}$. Small excesses can mask larger real coefficients since $|1+if|\le1+\varepsilon$ for real $f$ permits $|f|\le\sqrt{2\varepsilon+\varepsilon^2}$. Theorem 4 uses the exact disk and all waves. With the seven odd terms restored, S6 returns $0.5829$ at $(8,80,48)$ with singlet and adjoint excesses $2.57\times10^{-6}$ and $1.38\times10^{-6}$, again `optimal_inaccurate`. This leaves the parity-odd case open.

---

## 6. Scope, reproduction and open questions

**Assumptions.** We take the identity, crossing and AB rules in §2 as inputs. The analytic bounds use real analyticity with regular cut boundary values, external mass 1, either one specified singlet pole or no poles, bounded threshold behavior, sublinear growth at infinity and partial-wave unitarity. Theorem 3 requires a parity-even regular singlet and the crossed-variable analyticity specified there. The AB term stays in the unitarity condition. At $\lambda=-1/2$ the regular single-variable bounds are unchanged since the zero-mode disk and the boson amplitude are even in $\lambda$.

**Limitations of the multi-channel calculation.**

1. Theorem 3 at $\lambda=\pm1/2$ uses equality of the two regular Fourier coefficients. General parity-odd regular terms, and the case away from these half couplings with $t,u$ cuts, remain open. The comparisons at $\lambda=0.35$ and $0.75$ provide evidence only at finite truncation for the pole objective at $s_B=2$.
2. At $\lambda=0.20$ and $0.25$ the larger-basis runs at $m_{\max}=12$ in Table 8a have substantial out-of-sample violations and inaccurate solver statuses. Both problems persist after refitting at $m_{\max}=20$ (Table 8c). At the tested points in $0\le\lambda\le0.15$ even the baseline scan has singlet excesses of order $10^{-3}$ and crossed-channel violations. These unconverged results leave extremality undecided. The data establish neither the existence nor the location of a transition $\lambda_c$.
3. Theorem 4 concerns only the specified Type I model. Suite C omits the regular $O(1/\kappa)$ AB contribution, approximates the identical-particle braiding phases with integer even/odd modes and uses at most seven parity-odd functions. Its residuals and solver statuses do not establish sharp finite-$N$ bounds. Treating the regular AB term consistently with unitarity, and including the different $SU(N)$ and Type II phases, remain open.

**Reproduction.** The [numerical environment](requirements.txt) was Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, CVXPY 1.7.5, Clarabel 0.11.1 and mpmath 1.3.0. The saved-coefficient check requires only NumPy and mpmath. Run these commands from the directory containing this document. The first two checks use the saved results without running the optimizer. The interval check uses only the Python standard library. The remaining commands regenerate the results and compare the tables. To solve just the two disputed cases without overwriting the saved data, use `python3 review_checks.py --review-only`.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 review_checks.py --verify
python3 verify_waves.py
python3 review_checks.py
python3 verify_exact_and_theorems.py
python3 bootstrap_cs.py
python3 supplemental_checks.py
python3 make_summary_table.py --check
```

[review_checks.py](review_checks.py) runs the §5.3 review cases, controls and additional comparisons with the same solver as Suite B and writes [review_results.json](review_results.json). [verify_exact_and_theorems.py](verify_exact_and_theorems.py) writes [exact_verification.json](exact_verification.json). [bootstrap_cs.py](bootstrap_cs.py) produces Suites A–C in [bootstrap_results.json](bootstrap_results.json), and [supplemental_checks.py](supplemental_checks.py) produces S1–S6 in [supplemental_results.json](supplemental_results.json). [make_summary_table.py](make_summary_table.py) prints the results without arguments. Its `--check` option compares all numbered tables with the saved data and independently recomputes the reference residues. Solver status and last digits may vary across numerical environments, particularly for inaccurate solves. The tests do not certify continuum feasibility. The interval calculation refers only to one indicated wave of each of the four larger fits.

**Sources.** [Mehta et al.](https://arxiv.org/abs/2210.07272) give the conjectured finite-level and large-$N$ crossing rules. [Jain et al.](https://arxiv.org/abs/1404.6373) give the large-$N$ amplitudes used for comparison. The numerical expansion follows the higher-dimensional bootstrap of [Paulos et al.](https://arxiv.org/abs/1708.06765). [Copetti, Córdova and Komatsu](https://arxiv.org/abs/2408.13132) discuss the related modified-crossing problem in $1+1$ dimensions and identify the $2+1$-dimensional extension as an open direction.
