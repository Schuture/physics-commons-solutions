# A sign check on the classical-wave papers

**Refuted.** The deterministic implication in Figotin–Klein I, (221) to (222), fails with the displayed sign. II, §7.2, refers to precisely this proof. This is a defect in the argument at positive coupling. It does **not** give a counterexample to the positive-disorder localization conclusion. There is also a separate, simple endpoint qualification concerning $g=0$ below. None of the localization results in this submission uses these implications.

I checked the published text as accessible in the full-text copies of [I, CMP 180 (1996), 439–482](https://www.academia.edu/129900287/Localization_of_classical_waves_I_Acoustic_waves) and [II, CMP 184 (1997), 411–441](https://www.academia.edu/129900288/Localization_of_Classical_Waves_II_Electromagnetic_Waves). To avoid relying on the extraction of an inequality sign from a scanned page, I also opened the authors' LaTeX sources at mp_arc, [95-484](https://web.ma.utexas.edu/mp_arc/e/95-484.latex) and [96-347](https://web.ma.utexas.edu/mp_arc/e/96-347.latex). The relevant locators in I are §4.2, labels `ag` and `bg`, §6.4, label `el` and the immediately following display, and §6.5, label `ext1`. In II see Assumption 1, Theorem 6, Lemma 28, Corollary 29, and the last paragraph before the acknowledgments. Checks with elementary transfer matrices are in [sign.py](../code/sign.py) and [the output](../data/sign.log).

## 1. Which end matters?

**Proved.** In I, (13)–(15), and II, (23)–(25), the physical weight is multiplied by $1+g\sum_i\omega_i u_i$. In both cases its reciprocal occurs in the quadratic form of the positive operator. Ordered **squared** frequencies decrease as the marks increase. This is also the direction of II, Lemma 28, (126)–(127). For a profile with translated sum $U=1$, setting $g\omega_i=h$ throughout multiplies every squared frequency by $1/(1+h)$.

In this note let $a<b$ denote genuine gap endpoints in the energy parameter of the papers. For $0<g<(b-a)/(b+a)$ the remaining gap has endpoints
$$
                  a(g)=a/(1-g),\qquad b(g)=b/(1+g).
$$
To verify this, min–max on each compatible periodic torus compares to the two constant extreme choices on either side of the old gap. Pass the spectral exclusion to the infinite medium by a core argument, or equivalently by the form argument below for the acoustic example. Constant configurations in arbitrarily large patches give both endpoints for independent marks with full support. They also fill the intervals from the old endpoints to the shifted ones by varying the common value. For Maxwell see [the proof of Theorem E](../proof/edges.md), Sections 2 and 4. For the scalar form one can equally use the common-parameter spectral union in I, Corollary 21. In §4.2 of the source of I the authors themselves use the extreme $-g$ for the left endpoint and $+g$ for the right.

Thus for $0<g_1<g$ the condition $\omega_i\le g_1/g$ everywhere permits motions of the lower levels **past** $a_1=a(g_1)$. Nevertheless, the event in I, (221), requires just this upper bound on all labels of the periodic box and (222) immediately asserts exclusion of $(a_1,b(g))$. II, (33)–(34), also places the small tail at the upper end for the **left** edge of the gap. The proof of II, Theorems 6 and 7, is by reference to I, §§6.4 and 6.5, with §6.5 reusing the same event. For this comparison the event needed at the left edge is $\omega_i\ge -g_1/g$, which costs the **lower** tail. Indeed under that event the lower levels are $\le a/(1-g_1)$ while the upper ones remain $\ge b/(1+g)$. For nonconstant $U$ the two ordered comparisons to constant configurations have the same direction. Symmetric mark laws give equal costs for the corrected event.

## 2. A concrete failure of the displayed implication

**Proved.** In the acoustic form of I take dimension one, $q=3$, coefficient $\varrho_0=1$ on the first two units and $4$ on the last unit of each period. Take compact nonnegative $u$ with integer translates summing to one, for instance the indicator of $1/2<|x|\le 1$. Its choice of values on endpoints is irrelevant. This profile also vanishes near the origin in case the auxiliary support-radius inequality in Assumption 1(ii) is read literally. The weights are bounded above and below. One possible common law has density $2(1-|\omega|)^3$ on $[-1,1]$, bounded and positive a.e. with each end tail $\gamma^4/2$ for $0\le\gamma\le1$. The deterministic implication in question does not depend on the size of the probabilistic threshold in Theorem 7.

The state is $(w,\varrho_0^{-1}w')$. On a layer of density $r$ and length $l$, at energy $E>0$ set $p=\sqrt{rE}$. Solving the equation $-(\varrho_0^{-1}w')'=Ew$ gives the transfer
$$
 \begin{pmatrix}
 \cos(pl)&(r/p)\sin(pl)\\
 -(p/r)\sin(pl)&\cos(pl)
 \end{pmatrix}.
$$
The state is continuous through the interfaces by the weak equation. The determinant is one. For the product the half trace is
$1-\tfrac94\sin^2(2\sqrt E)$.
Unit modulus multipliers occur exactly when its modulus is at most one. These energies give the spectrum by the Bloch Fourier series, as in the vector case, or by the following direct argument. The unit-multiplier solution is a quasiperiodic eigenvector on a period, and the compact one-cell forms vary continuously in phase in the periodic gauge by comparison of shifted derivatives. The eigenvalues therefore contribute to the spectral union including the endpoints, and away from that union the uniform bound on the fiber inverses gives the resolvent. The one-cell forms have compact resolvent by the $H^1$ Fourier tail. In particular the first gap has two neighboring nontrivial spectral intervals as required by Assumption 2 and is given by
$$
    r_0=\arcsin(\sqrt8/3),\qquad a=r_0^2/4,\qquad b=(\pi-r_0)^2/4 .
$$
Both endpoints are antiperiodic. In particular $a$ is an eigenvalue on every torus of length in $2q\mathbb N$.

For clarity about the infinite-volume comparison in this scalar example, on any finite periodic torus with a fixed spectral separation from $E>0$, the form $A-E$ has an inverse from the form dual to the form domain bounded in the form norm by $\sup_{\lambda\in\operatorname{spec} A}(1+\lambda)/|\lambda-E|$, by expansion in eigenvectors. This norm is uniformly equivalent to $H^1$ with the coefficients here. The bound $\|w\|_{H^1}\le C\|(A-E)w\|_{H^{-1}}$ passes to compactly supported smooth $w$ on the line by taking a torus with the support far from its seam. Any periodic test in the dual norm can be cut off past this support with uniformly bounded $H^1$ cost. By density the estimate holds on the full form domain, then on the operator domain with an $L^2$ right side, yielding spectral exclusion by self-adjointness. For inclusion, multiply a constant-configuration Bloch solution by a smooth cutoff on a patch of length $L$. The relative form-dual residual costs $O(L^{-1}+\epsilon)$ for coefficient tolerance $\epsilon$, by expanding the two first derivatives in the weak identity. The solution and its derivative have periodic squared moduli. A bounded spectral inverse at $E$ would imply the same form estimate as above, a contradiction on increasingly accurate patches. This gives the claimed edges directly for the random acoustic model as well.

Take $g=1/20$, $g_1=1/40$, $a_1=a(g_1)$ and $a_2=(a_1+a(g))/2$. The gap stays open and $a(g)-a_1\le b(g)-a(g)$ since $r_0<5\pi/12$, giving $b/a>49/25$. On every label of the torus in (221) set $\omega_i=-4/5$. This satisfies $\omega_i\le1/2$. The construction of $\widehat L$ in I, Lemma 37, makes it an even multiple of $q$, so the periodic realization has the eigenvalue
$$
        a/(1-1/25)=25a/24\in(a_2,a(g))\subset(a_1,b(g)),
$$
contrary to (222). All these inclusions are strict by rational comparison. An open neighborhood of the finite configuration also works by form comparison, hence failure even has positive probability on each such finite torus. If an arbitrarily small positive upper-tail probability is desired, mix a uniform law on $[-1,0]$ with an arbitrarily small positive fraction of the above symmetric law. The density bound is at most two and the finite event still has positive probability.

**Proved, Maxwell counterpart.** Use either of the [certified smooth profiles](../cert/certificate.md) and the actual gap containing its certified interval. A translate of a unit cube as profile gives $U=1$. If desired take a cube centered at $(2,0,0)$, which also vanishes near zero. Assumption 2 holds with neighboring nontrivial intervals, since continuous bands attaining the two extrema cannot be constant by the smooth witness proof in [Theorem B, Section 2](../proof/bloch-tail.md). Choose $g>0$ small enough to have $a(g)-a<b(g)-a(g)$, $g_1=g/2$. In the constant configuration $-4/5$, a folded lower-band level tends to $a/(1-4g/5)$ along arbitrarily large compatible tori by the phase mesh and continuity. This is strictly inside the alleged exclusion interval. Thus the same deterministic implication cannot simply be transferred to II.

## 3. A literal endpoint qualification

**Refuted at zero coupling only.** Assumption 1(iv) in II includes $0$, and Theorem 6 as worded uses $g<g_0$. If this is taken to include $g=0$, the conclusion is false. Use the same smooth gapped example, $U=1$ and the symmetric density above. This meets (33), including its exponent condition, and $g_0$ is positive by (29). At zero coupling the medium is periodic. Its nonconstant adjacent band gives nonzero spectral projection immediately below $a$, while the analytic determinant and witness in Theorem B, Section 2, give a phase set of measure zero for **each fixed** positive frequency. An eigenvector at that frequency would have its Bloch transform supported on that null set. Thus the positive spectrum there cannot be pure point. The intended positive-disorder statement should require $0<g<g_0$. This observation has no bearing on localization at fixed positive coupling.

A second literal issue is the range of strict increase in II, Theorem 3. When the gap closes, $a(g)=b(g)$ throughout a nonempty interval by part (iii), so $a(g)$ and $-b(g)$ cannot both be strictly increasing there. This case occurs for the tiled example above. Strict motion should only be used before closure. The constructions here take actual extrema and compare the two ordered sides directly.

