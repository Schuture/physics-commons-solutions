# Local Large-Deviation Principle for Equilibrium States of Complex Hénon Maps (PC-010246)

## Summary of Results

The answer to PC-010246 in the stated generality is **no**. In Proposition C a quadratic complex Hénon map has a Lipschitz potential whose unique equilibrium state $\mu_\Gamma$ has zero entropy. We construct a centered Hölder observable $g$ that is not a measurable coboundary. For each fixed $\varepsilon>0$ the event $S_n(g)/n>\varepsilon$ has probability zero for all sufficiently large $n$. Thus the required finite rate near zero fails.

**Positive entropy.** Theorem B gives the local large-deviation limit under the additional hypothesis $h_{\mu_\phi}(f)>0$, including the maximal-entropy case $\phi=0$. For a centered Hölder observable $g$ that is not a $\mu_\phi$-a.e. measurable coboundary the rate $c$ is real-analytic and strictly convex near $0$, with $c(0)=c'(0)=0$ and $c''(0)=1/\sigma_g^2$. The proof uses the strong positive recurrence results of Buzzi–Crovisier–Sarig (BCS), including their extension to potentials for $\phi\ne0$. Part (3) gives the small-oscillation criterion via the entropy gap outside the maximal-entropy homoclinic class. No classification of the remaining zero-entropy cases or global large-deviation principle is claimed.

**How the argument works.** Theorem A controls the two complex Lyapunov directions when both a measure and its entropy converge and almost every limiting ergodic component has positive entropy. The record times and entropy comparison follow the strategy of [Burguet–Liao–Tong, §§3–5](https://arxiv.org/pdf/2611.34165v1#page=19). The obstacle is to control the number of small discs needed during long intervals with little expansion, without assuming an entropy gap over a real exterior growth rate.

For $g=f^{\pm p}$, Lemma 2 uses a fixed grid and a Taylor order growing linearly with $p$. The number of child discs with small central derivative grows at most polynomially in $p$ per step. For the other children, Lemma 4 uses the fact that the derivative on a complex line is a similarity. A lower bound on the final derivative and an upper bound on expansion force a lower bound on the area of the parameter disc. Summing these areas bounds the number of possible choices up to the last such child. The logarithmic cost per original iterate, apart from the chosen expansion threshold, tends to zero. In Section 5 the resulting entropy comparison forces the limit of the unstable lifts to give full mass to the unstable direction. Applying the argument in reverse time handles the stable direction.

Lemma 1 gives a smooth extension on a closed manifold. Section 6 then uses [Buzzi–Crovisier–Sarig, arXiv:2501.07455v1](https://arxiv.org/pdf/2501.07455v1) for the passage to strong positive recurrence (SPR), symbolic coding and equilibrium statistics. References to BCS below use the numbering in that version. For general potentials the extension of the entropy criterion is stated in Remark 3.5, the corresponding coding in Addendum 10.7, and the statistical results in Theorem G and §11.15. Section 7 is independent of this machinery.

---

## 1. Setup, Notation, and Main Theorems

Let $f:\mathbb{C}^2 \to \mathbb{C}^2$ be a complex Hénon map (a polynomial automorphism of dynamical degree $d \ge 2$). By Friedland–Milnor (1989), $f$ is polynomially conjugate to a finite composition
$$
f = h_k \circ \cdots \circ h_1, \qquad h_j(x,y) = (a_j y + P_j(x),\, x),
$$
where $a_j \in \mathbb{C}^*$, $P_j \in \mathbb{C}[x]$ is monic of degree $d_j \ge 2$, and $d = \prod_{j=1}^k d_j \ge 2$. Since a polynomial automorphism conjugacy is a biholomorphism and hence bi-Lipschitz on compact sets, it preserves Hölder regularity of potentials and observables on the relevant compact sets, the compact set $K = K^+ \cap K^-$ of points with bounded forward and backward orbits, all invariant probability measures and their entropies/equilibrium states, coboundaries, and all deviation probabilities. We therefore assume without loss of generality that $f$ is in this normal form. Its constant complex Jacobian determinant is $a := \det Df = \prod_{j=1}^k (-a_j) \in \mathbb{C}^*$.

Let $\mathcal{M}(f)$ and $\mathcal{M}_e(f)$ denote the sets of $f$-invariant and ergodic $f$-invariant Borel probability measures on $\mathbb{C}^2$. Every $\nu \in \mathcal{M}(f)$ is supported on the compact $f$-invariant set $K$. For $\nu \in \mathcal{M}(f)$, let $\tau_\nu$ denote its ergodic decomposition probability on $\mathcal{M}_e(f)$. For $\rho \in \mathcal{M}_e(f)$, let $\lambda^-(\rho) \le \lambda^+(\rho)$ denote its complex Lyapunov exponents (so its four real Lyapunov exponents are $\lambda^-(\rho), \lambda^-(\rho), \lambda^+(\rho), \lambda^+(\rho)$, satisfying $\lambda^-(\rho) + \lambda^+(\rho) = \log|a|$). Denote by $S^+(\rho, f)$ and $S^-(\rho, f)$ the sums of the positive and negative real Lyapunov exponents of $f$ with respect to $\rho$ (counted with real multiplicity).

For a continuous potential on $K$, write
$$
 P(f,\nu,\phi)=h_\nu(f)+\int_K\phi\,d\nu,\qquad
 P_f(\phi)=\sup_{\nu\in\mathcal M(f)}P(f,\nu,\phi).
$$
The functional $P(f,\nu,\phi)$ is the free energy. On an invariant Borel set $Y$, $P_{\mathrm{Bor}}(f|_Y,\phi)$ denotes the same supremum restricted to measures with $\nu(Y)=1$. By entropy affinity, almost every ergodic component of a maximizing measure also maximizes. Thus the problem's hypothesis of a unique **ergodic** equilibrium state implies uniqueness among all invariant probabilities. Conversely, a unique equilibrium state is ergodic. For a centered observable, a measurable coboundary always means equality $g=u\circ f-u$ almost everywhere for a finite measurable $u$ under the equilibrium measure in question.

**Reduction to $|a| \le 1$.** If $|a| > 1$, replace $f$ by $f_\# := f^{-1}$, which is a polynomial automorphism of $\mathbb{C}^2$ of the same dynamical degree $d$ and constant Jacobian determinant $\det Df^{-1} = a^{-1}$ satisfying $|a^{-1}| < 1$. By Friedland–Milnor (1989), $f^{-1}$ is polynomially conjugate to a composition of monic generalized Hénon maps of degree $d$ with the same Jacobian $|a^{-1}| < 1$ (preserving Hölder regularity on compact sets, $K$, invariant measures, metric entropies, coboundaries, and deviation probabilities). This leaves $K$, invariant measures, metric entropies, and equilibrium states unchanged (since $h_\nu(f^{-1}) = h_\nu(f)$), preserves measurable and continuous coboundaries ($g = u\circ f - u \iff g = v\circ f^{-1} - v$ with $v = -u\circ f$), and leaves every deviation probability identical because $S_n^{f^{-1}}(g)(f^{n-1}(x)) = S_n^f(g)(x)$ and $\mu_\phi$ is $f$-invariant. Thus we assume $|a| \le 1$ throughout.

**Consequence of $|a| \le 1$ (complex type $(1,1)$).** Let $\rho \in \mathcal{M}_e(f)$ with $|a| \le 1$. By Ruelle's entropy inequality, $h_\rho(f) \le S^+(\rho, f) \le 2\max(\lambda^+(\rho), 0)$. Hence whenever $h_\rho(f) > 0$, we have $\lambda^+(\rho) \ge \frac{1}{2} h_\rho(f) > 0$ and
$$
\lambda^-(\rho) = \log|a| - \lambda^+(\rho) \le -\lambda^+(\rho) \le -\tfrac{1}{2} h_\rho(f) < 0.
$$
Thus $\rho$ is hyperbolic of **complex type $(1,1)$** (real unstable index $2$ and real stable index $2$), with $S^+(\rho, f) = 2\lambda^+(\rho)$ and $S^-(\rho, f) = 2\lambda^-(\rho)$. The exact same property holds for $f^{-1}$, whose complex Lyapunov exponents with respect to $\rho$ are $-\lambda^+(\rho) < 0 < -\lambda^-(\rho)$, so $S^+(\rho, f^{-1}) = -2\lambda^-(\rho) = 2\lambda^+(\rho) - 2\log|a|$.

Let $\widehat K_{\mathbb{C}} := K \times \mathbb{P}^1(\mathbb{C})$ be the compact projectivized complex tangent bundle over $K$ (viewed as a closed subset of the real $2$-Grassmannian bundle $\mathfrak{G}(2, \mathbb{C}^2)$ of real $2$-planes in $T\mathbb{C}^2 \cong \mathbb{C}^2$ that are complex lines). For any biholomorphism $g = f^{\pm p}$, the induced bundle map $F_g(x, E) := (g(x), Dg_x(E))$ preserves $\widehat K_{\mathbb{C}}$ and acts continuously on it. For any invariant probability measure $\nu$ whose a.e. ergodic component has complex type $(1,1)$, let $\widehat\nu^u := \int_K \delta_{(x, E^u(x))}\,d\nu(x)$ and $\widehat\nu^s := \int_K \delta_{(x, E^s(x))}\,d\nu(x)$ denote its unstable and stable lifts to $\widehat K_{\mathbb{C}}$ (well-defined since $E^u(x), E^s(x)$ are complex lines $\nu$-a.e.). Note that the real $2$-Jacobian potential
$$
\Phi_g(x, E) := \log J_2(g, x, E) = 2\log\|Dg_x|_E\|
$$
is continuous on $\widehat K_{\mathbb{C}}$ (where $\|\cdot\|$ is the standard Hermitian/Euclidean norm on $\mathbb{C}^2$), because $Dg_x|_E$ is a complex-linear map between 1-complex-dimensional subspaces and hence a Euclidean similarity with real determinant $\|Dg_x|_E\|^2$. Moreover, $S^+(\nu,g)=\int\Phi_g\,d\widehat\nu^{u,g}$, where the lift uses the unstable line of $g$. It is the stable line of $f$ if $g=f^{-p}$. We omit the superscript $g$ when the map is clear.

---

### Theorem A (Holomorphic Entropic Continuity for Complex Hénon Maps)

Let $f:\mathbb{C}^2 \to \mathbb{C}^2$ be a complex Hénon map of dynamical degree $d \ge 2$ with $|\det Df| \le 1$. Let $(\nu_n)_{n\ge 1}$ be a sequence in $\mathcal{M}_e(f)$ and let $\mu \in \mathcal{M}(f)$ satisfy:
1. $\nu_n \rightharpoonup \mu$ weak-$*$ on $K$;
2. $\lim_{n\to\infty} h_{\nu_n}(f) = h_\mu(f)$;
3. $h_\rho(f) > 0$ for $\tau_\mu$-almost every ergodic component $\rho$ of $\mu$.

Then $\nu_n$ has complex type $(1,1)$ for all sufficiently large $n$, the unstable and stable lifts converge weak-$*$ on $\widehat K_{\mathbb{C}}$,
$$
\widehat\nu_n^u \rightharpoonup \widehat\mu^u, \qquad \widehat\nu_n^s \rightharpoonup \widehat\mu^s,
$$
and the Lyapunov exponent sums converge:
$$
\lim_{n\to\infty} S^+(\nu_n, f) = S^+(\mu, f), \qquad \lim_{n\to\infty} S^+(\nu_n, f^{-1}) = S^+(\mu, f^{-1}).
$$

---

### Theorem B (Local LDP, SPR, and Small-Oscillation Equilibrium States)

Let $f:\mathbb{C}^2 \to \mathbb{C}^2$ be a complex Hénon map of dynamical degree $d \ge 2$ (with arbitrary Jacobian $a \in \mathbb{C}^*$), and let $K$ be its compact invariant set of bounded orbits.

1. **(Measure of maximal entropy, $\phi = 0$).** Let $\mu$ be the unique Bedford–Lyubich–Smillie measure of maximal entropy $\log d$, and let $X \subset K$ be its Borel homoclinic class (for the smooth $S^4$ extension $\tilde f$ of Lemma 1). Then both $X$ and $K$ are strongly positively recurrent (SPR) for $\tilde f$, and $X$ has period $1$.

2. **(General positive-entropy unique equilibrium states).** Let $\phi:\mathbb{C}^2 \to \mathbb{R}$ be a real-valued Hölder continuous potential admitting a unique equilibrium state $\mu_\phi \in \mathcal{M}(f)$ (automatically ergodic) with $h_{\mu_\phi}(f) > 0$. (This positivity holds automatically whenever $\sup_K \phi < P_f(\phi)$, and in particular whenever $\max_K \phi - \min_K \phi < \log d$.) Let $X_\phi \subset K$ be the Borel homoclinic class of $\mu_\phi$ for $\tilde f$ (of some period $p_\phi \ge 1$). Then $X_\phi$ is SPR for the McShane–Whitney extension $\tilde\phi$ of $\phi|_K$, and $\mu_\phi$ is isomorphic to the product of a Bernoulli scheme with a cyclic permutation of $p_\phi$ points.

   For **every** real-valued Hölder continuous observable $g:\mathbb{C}^2 \to \mathbb{R}$ with $\int g\,d\mu_\phi = 0$ (including $\phi = 0$, $\mu_0 = \mu$), the asymptotic variance $\sigma_g^2 := \lim_{n\to\infty} \frac{1}{n}\mathrm{Var}_{\mu_\phi}(S_n(g))$ exists and satisfies $\sigma_g^2 = 0$ if and only if $g$ is a measurable coboundary $\mu_\phi$-a.e. (i.e., $g = u\circ f - u$ $\mu_\phi$-a.e. for some Borel $u:\mathbb{C}^2 \to \mathbb{R}$), equivalently $S_{\operatorname{per}(q)}(g)(q) = 0$ for every hyperbolic periodic point $q \in K$ homoclinically related to $\mu_\phi$.

   Whenever $g$ is not a $\mu_\phi$-a.e. measurable coboundary (so $\sigma_g^2 > 0$), define
   $$
   \Lambda_g(t) := \limsup_{n\to\infty} \frac{1}{n}\log \int e^{t S_n(g)}\,d\mu_\phi, \qquad c(s) := \sup_{t\in\mathbb{R}}\{st - \Lambda_g(t)\}.
   $$
   There are radii $\varepsilon_0,c_0>0$ with the following properties. Section 6 gives $c_0=c_1'\sigma_g^4/A^3$, where $A=\|\tilde g\|_\beta'$ is the BCS quasi-Hölder norm on $X_\phi$ for $\beta=\min(\beta_g,1)$. Here $\tilde g$ extends $g|_K$ to $S^4$ and $c_1'>0$ depends only on $\tilde f,X_\phi,\tilde\phi,\beta$.

   - $\Lambda_g$ is finite, convex and non-negative on $\mathbb R$. On $(-\varepsilon_0,\varepsilon_0)$, the limsup defining $\Lambda_g(t)$ is a limit, $\Lambda_g$ is $C^\infty$ (in fact real-analytic) and strictly convex, $\Lambda_g(0) = \Lambda_g'(0) = 0$, $\Lambda_g''(0) = \sigma_g^2$, and $\Lambda_g(t) = P_{\mathrm{Bor}}(\tilde f|_{X_\phi}, \tilde\phi + t\tilde g) - P_{\mathrm{Bor}}(\tilde f|_{X_\phi}, \tilde\phi)$;
   - $c$ is convex and non-negative on $\mathbb{R}$ in the extended sense, with $c(s)=+\infty$ for $|s|>M_g:=\sup_{X_\phi}|\tilde g|$ by boundedness of the averages. On $(-c_0, c_0)$, $c$ is finite, $C^\infty$ (in fact real-analytic), strictly convex, satisfies $\frac{1}{2}\sigma_g^{-2} \le c'' \le 2\sigma_g^{-2}$, $c(0) = c'(0) = 0$, $c''(0) = \sigma_g^{-2}$, $c(s) = 0 \iff s = 0$ (both on $(-c_0, c_0)$ and globally on $\mathbb{R}$), and $c(s) = \frac{s^2}{2\sigma_g^2}(1 + o(1))$ as $s \to 0$;
   - for all $\varepsilon \in (0, c_0)$,
     $$
     \lim_{n\to\infty}\frac{1}{n}\log \mu_\phi\big(\{x \in \mathbb{C}^2 : S_n(g)(x)/n > \varepsilon\}\big)
     = \lim_{n\to\infty}\frac{1}{n}\log \mu_\phi\big(\{x \in \mathbb{C}^2 : S_n(g)(x)/n \ge \varepsilon\}\big)
     = -c(\varepsilon),
     $$
     and symmetrically $\lim_{n\to\infty}\frac{1}{n}\log\mu_\phi(\{x \in \mathbb{C}^2 : S_n(g)(x)/n < -\varepsilon\}) = -c(-\varepsilon)$;
   - in addition, the full closed-set LDP upper bound holds on $\mathbb{R}$, the open-set LDP lower bound holds for every open set $G \subset \mathbb{R}$ intersecting $[-c_0, c_0]$, and $(S_n(g))_{n\ge 1}$ satisfies the CLT and the almost sure invariance principle (ASIP) with variance $\sigma_g^2$. For $\phi=0$ the ASIP error is $o(n^{1/4+\delta})$ for every $\delta>0$.

3. **Small-oscillation equilibrium states (Berger et al., §9, Problem 4).** There exists a constant $h_1 = h_1(f) \in [0, \log d)$ such that every ergodic measure $\nu \in \mathcal{M}_e(f)$ with $\nu(X) = 0$ satisfies $h_\nu(f) \le h_1(f)$. Consequently, for every real-valued Hölder continuous potential $\phi:\mathbb{C}^2 \to \mathbb{R}$ with
   $$
   \max_K \phi - \min_K \phi < \log d - h_1(f),
   $$
   there exists a **unique** equilibrium state $\mu_\phi \in \mathcal{M}(f)$ on all of $\mathbb{C}^2$; it satisfies $\mu_\phi(X) = 1$, $h_{\mu_\phi}(f) > h_1(f) \ge 0$, is Bernoulli, exponentially mixing for Hölder observables, and satisfies all conclusions of part (2) (with $X_\phi = X$ and $p_\phi = 1$).

*(Remark on the non-coboundary hypothesis.)* By BCS Theorem 11.13(5) and Theorem G(2), the condition used here for a strictly convex rate with a nondegenerate quadratic expansion at $0$ is $\sigma_g^2 > 0$, i.e. $g$ is not a $\mu_\phi$-a.e. measurable coboundary (not merely a non-continuous coboundary on $K$).

---

### Proposition C (Sharpness of $h_{\mu_\phi}(f) > 0$)

Let $0 < |a| < 1$, $\alpha := (\sqrt{5}-1)/2$, $\lambda_1 := e^{2\pi i\alpha}$, $\lambda_2 := a e^{-2\pi i\alpha}$, $c := \lambda_1 + \lambda_2$, and consider the quadratic complex Hénon map
$$
f(x,y) = (x^2 + cx - ay,\, x).
$$
Then there exist a globally Lipschitz potential $\phi:\mathbb{C}^2 \to \mathbb{R}$ admitting a unique equilibrium state $\mu_\Gamma \in \mathcal{M}(f)$ (supported on a Siegel-disc invariant circle $\Gamma \subset K$, with $h_{\mu_\Gamma}(f) = 0$) and, for every $\beta \in (0,1)$, a bounded $\beta$-Hölder observable $g:\mathbb{C}^2 \to \mathbb{R}$ with $\int g\,d\mu_\Gamma = 0$ that is **not** a $\mu_\Gamma$-a.e. measurable coboundary, such that
$$
\lim_{n\to\infty}\frac{1}{n}\log \mu_\Gamma\big(\{x \in \mathbb{C}^2 : S_n(g)(x)/n > \varepsilon\}\big) = -\infty \qquad \forall \varepsilon > 0.
$$
Thus the positive-entropy hypothesis $h_{\mu_\phi}(f) > 0$ in Theorem B(2) cannot be dropped.

---

## 2. Smooth $S^4$ Extension with Trapping Region

### Lemma 1 (Smooth Compactification and Trapping of Homoclinic Classes)

Let $f = h_k \circ \cdots \circ h_1$ be a complex Hénon map in Friedland–Milnor normal form with $d_j = \deg P_j \ge 2$, $d = \prod_{j=1}^k d_j \ge 2$. There exist $R \ge 4$, a closed polydisc $V := \{|x| \le R,\, |y| \le R\}$, a compact trapping region $T_+ \subset \mathbb{C}^2$, and a $C^\infty$ diffeomorphism $\tilde f \in \operatorname{Diff}^\infty(S^4)$ (viewing $\mathbb{C}^2 \subset S^4 = \mathbb{C}^2 \cup \{\infty\}$) such that:
1. $K \subset U_0 := \operatorname{int}(V)$ and $K = \bigcap_{n\in\mathbb{Z}} \tilde f^n(V)$;
2. $\tilde f|_V = f|_V$ and $\tilde f^{-1}|_{\tilde f(V)} = f^{-1}|_{\tilde f(V)}$ (in particular, $\tilde f = f$ on $U_0$ and $\tilde f^{-1} = f^{-1}$ on the open neighborhood $f(U_0)$ of $K$);
3. $\tilde f(V) \subset V \cup T_+$ and $\tilde f(T_+) \subset \operatorname{int}(T_+)$;
4. for **every** hyperbolic periodic point $p \in K$ and its Borel homoclinic class $X = \operatorname{HC}_{\tilde f}(p) \subset S^4$, every $\tilde f$-invariant Borel probability measure $\nu$ on $S^4$ with $\nu(X) = 1$ satisfies $\nu(K) = 1$.

Moreover, $S^4$ may be equipped with a smooth Riemannian metric agreeing identically with the standard Euclidean metric on $\overline{U_0} = V$.

**Proof.**
Define $V^+ := \{|x| \ge R,\, |x| \ge |y|\}$ and $V^- := \{|y| \ge R,\, |y| \ge |x|\}$. Since each $P_j$ is monic of degree $d_j \ge 2$ and $a_j \in \mathbb{C}^*$, choose $R \ge 4$ sufficiently large that for every $j \in \{1,\dots,k\}$ and every $t \in \mathbb{C}$ with $|t| \ge R$,
$$
|P_j(t)| - |a_j||t| \ge 2|t| \qquad\text{and}\qquad |a_j|^{-1}\bigl(|P_j(t)| - |t|\bigr) \ge 2|t|.
$$
Then for each $j$:
- if $(x,y) \in V^+$, then $|a_j y + P_j(x)| \ge |P_j(x)| - |a_j||x| \ge 2|x| \ge 2R$ and $|a_j y + P_j(x)| \ge 2|x|$, so $h_j(V^+) \subset \{|u| \ge 2R,\, |u| \ge 2|v|\} \subset \operatorname{int}(V^+)$;
- if $(x,y) \in V$, writing $(u,v) = h_j(x,y) = (a_j y + P_j(x), x)$, either $|u| \le R$ (hence $(u,v) \in V$ since $|v| = |x| \le R$) or $|u| > R$ (hence $|u| > R \ge |x| = |v|$, so $(u,v) \in \operatorname{int}(V^+)$), giving $h_j(V) \subset V \cup \operatorname{int}(V^+)$;
- symmetrically, for $h_j^{-1}(u,v) = (v,\, a_j^{-1}(u - P_j(v)))$, we have $h_j^{-1}(V^-) \subset \{|v| \ge 2R,\, |v| \ge 2|u|\} \subset \operatorname{int}(V^-)$ and $h_j^{-1}(V) \subset V \cup \operatorname{int}(V^-)$.

By induction over the $k$ factors (noting that on $\{|u| \ge 2^m R,\, |u| \ge 2|v|\}$, each step multiplies $|u|$ by at least $2$ and preserves $|u'| \ge 2|v'|$):
- $f(V^+) \subset \{|u| \ge 2^k R,\, |u| \ge 2|v|\} \subset \operatorname{int}(V^+)$ and $f^{-1}(V^-) \subset \{|v| \ge 2^k R,\, |v| \ge 2|u|\} \subset \operatorname{int}(V^-)$;
- $f(V) \subset V \cup \operatorname{int}(V^+)$ and $f^{-1}(V) \subset V \cup \operatorname{int}(V^-)$;
- consequently, $K \subset V$ (every $z \notin V$ belongs to $V^+ \cup V^-$, where either $\|f^n(z)\|_\infty \ge 2^{kn}R \to \infty$ or $\|f^{-n}(z)\|_\infty \ge 2^{kn}R \to \infty$), and since $K$ is $f$-invariant and $\partial V \subset V^+ \cup V^-$, we have $K \subset U_0 := \operatorname{int}(V)$ and $K = \bigcap_{n\in\mathbb{Z}} f^n(V)$.

Set $R_1 := 1 + \max(R, \max_{z\in V}\|f(z)\|_\infty)$. Pick a smooth cutoff $\chi \in C^\infty([0,\infty), [0,1])$ with $\chi \equiv 1$ on $[0, R_1]$ and $\chi \equiv 0$ on $[R_1 + 1, \infty)$, and define
$$
\psi(r) := \chi(r) + \frac{1 - \chi(r)}{(r - R_1)^2 + 1} \in (0, 1], \qquad
I := \int_{R_1}^\infty \psi(s)\,ds \in (0,\infty), \qquad
R_2 := R_1 + I, \qquad
\rho(r) := \int_0^r \psi(s)\,ds.
$$
Then $\rho:[0,\infty) \to [0, R_2)$ is a $C^\infty$ strictly increasing diffeomorphism with $\rho(r) = r$ for all $r \in [0, R_1]$ and $\lim_{r\to\infty} \rho(r) = R_2$. Define the $C^\infty$ diffeomorphism $\Psi:\mathbb{C}^2 \to \{|u| < R_2,\, |v| < R_2\}$ by
$$
\Psi(u,v) := \bigl(\rho(|u|)\, u/|u|,\; \rho(|v|)\, v/|v|\bigr)
$$
(smooth at $u=0$ and $v=0$ because $\rho(r) = r$ on $[0, R_1]$). Note $\Psi = \mathrm{Id}$ on $\{|u| \le R_1, |v| \le R_1\} \supset V \cup f(V)$. Define the compact set
$$
T_+ := \{R \le |x| \le R_2,\; |y| \le |x|\}, \qquad
B_0 := \{\|z\|_2 \le 2 R_2\} \supset V \cup T_+.
$$
Then:
- $(\Psi \circ f)(V) = f(V) \subset V \cup \operatorname{int}(V^+)$, and since $\max_{z\in V}\|f(z)\|_\infty < R_1 < R_2$, we have $(\Psi \circ f)(V) \subset V \cup T_+$.
- For any $(x,y) \in T_+$, we have $|x| \ge R$ and $|y| \le |x|$, so $(x,y) \in V^+$. Hence $(x', y') := f(x,y)$ satisfies $|x'| \ge 2^k R > R$ and $|x'| \ge 2|y'|$. Since $\rho$ is strictly increasing, $\rho(r) = r$ on $[0, R_1]$ (with $R < R_1$), and $\rho(r) < R_2$ for all $r \ge 0$, we obtain $R < \rho(|x'|) < R_2$ and $\rho(|y'|) < \rho(|x'|)$ (strict inequality since $|y'| < |x'|$). Hence $(\Psi \circ f)(T_+) \subset \{R < |u| < R_2,\, |v| < |u|\} = \operatorname{int}(T_+)$.

To extend $\Psi\circ f|_{B_0}$ to $\tilde f \in \operatorname{Diff}^\infty(S^4)$, define a smooth isotopy of embeddings $F_t := \Psi_t \circ f_t : B_0 \hookrightarrow \mathbb{C}^2 \subset S^4$ ($t \in [0,1]$) as follows:
- Set $\rho_t(r) := (1-t)r + t\rho(r)$ (smooth, strictly increasing, $\rho_t(r) = r$ near $0$, so $\Psi_t$ is a $C^\infty$ diffeomorphism onto its open image for every $t\in[0,1]$, with $\Psi_0 = \mathrm{Id}$ and $\Psi_1 = \Psi$).
- Write each factor $h_j = L_j \circ \sigma_j$ where $\sigma_j(x,y) = (x, y + a_j^{-1} P_j(x))$ is a polynomial shear and $L_j(x,y) = (a_j y, x) \in \mathrm{GL}(2,\mathbb{C})$. Set $\sigma_{j,t}(x,y) := (x, y + t a_j^{-1} P_j(x))$ and pick a smooth path $L_{j,t} \in \mathrm{GL}(2,\mathbb{C})$ from $I_2$ to $L_j$ (since $\mathrm{GL}(2,\mathbb{C})$ is path-connected). Put $f_t := L_{k,t}\circ \sigma_{k,t}\circ \cdots \circ L_{1,t}\circ \sigma_{1,t}$.

Then $F_0 = \mathrm{Id}_{B_0}$, $F_1 = \Psi\circ f|_{B_0}$, and each $F_t$ is a smooth embedding of the compact 4-ball $B_0$ into $\mathbb{C}^2 \subset S^4$. By Hirsch's isotopy extension theorem, there exists $\tilde f \in \operatorname{Diff}^\infty(S^4)$ with $\tilde f|_{B_0} = \Psi \circ f|_{B_0}$.

Properties (1)–(3) follow immediately: $\tilde f|_V = (\Psi\circ f)|_V = f|_V$, $\tilde f(V) \subset V \cup T_+$, and $\tilde f(T_+) \subset \operatorname{int}(T_+)$. If $z \in \bigcap_{n\in\mathbb{Z}} \tilde f^n(V)$, then $\tilde f^n(z) \in V$ for all $n\in\mathbb{Z}$, so $f^n(z) = \tilde f^n(z) \in V$ for all $n\in\mathbb{Z}$ (since $\tilde f|_V = f|_V$ and $f$ is bijective on $\mathbb{C}^2$), hence $z \in K$; conversely $K \subset V$ is $f$-invariant, so $K \subset \bigcap_{n\in\mathbb{Z}} \tilde f^n(V)$. Also $\tilde f = f$ on the open set $U_0 = \operatorname{int}(V)$ and $\tilde f^{-1} = f^{-1}$ on the open set $f(U_0)$ (which contains $K$).

For (4), use the BCS Borel homoclinic relation on $\operatorname{NUH}'(\tilde f)$ as defined in (2.3) and Definitions 2.5 and 2.7 of [BCS, pp. 13–14](https://arxiv.org/pdf/2501.07455v1#page=13). Membership in the class of $p$ entails transverse intersections in both directions with the orbit of $p$. Set $\Lambda_+ := \bigcap_{n\ge 0} \tilde f^n(T_+) \subset \operatorname{int}(T_+)$, a compact forward-invariant set disjoint from $V$. Let $p \in K \subset U_0$ be a hyperbolic periodic point, let $X = \operatorname{HC}_{\tilde f}(p)$, and let $\nu$ be an $\tilde f$-invariant Borel probability measure on $S^4$ with $\nu(X) = 1$.
- First, $X \cap \Lambda_+ = \varnothing$: suppose $x \in \Lambda_+ \cap \operatorname{NUH}'(\tilde f)$. Because $\tilde f(T_+) \subset \operatorname{int}(T_+) \subset T_+$, the nested intersection $\Lambda_+ = \bigcap_{n\ge 0} \tilde f^n(T_+)$ satisfies $\tilde f(\Lambda_+) = \Lambda_+$, so $\tilde f^{-n}(x) \in \Lambda_+ \subset \operatorname{int}(T_+)$ for all $n \ge 0$. Any $z \in W^u_{\tilde f}(x)$ satisfies $d(\tilde f^{-n}(z), \tilde f^{-n}(x)) \to 0$ as $n \to \infty$; since $\Lambda_+$ is compact inside the open set $\operatorname{int}(T_+)$, there exists $n_0 \ge 0$ with $\tilde f^{-n_0}(z) \in \operatorname{int}(T_+)$. By forward invariance $\tilde f(T_+) \subset \operatorname{int}(T_+)$, we get $\tilde f^m(z) \in \operatorname{int}(T_+)$ for all $m \ge -n_0$, so $z$ cannot approach $\mathcal{O}(p) \subset U_0$ as $m \to +\infty$. Thus $W^u_{\tilde f}(x) \cap W^s_{\tilde f}(\mathcal{O}(p)) = \varnothing$, hence $x \notin X$.
- Consequently, since $\tilde f^n(T_+) \downarrow \Lambda_+$ and $\nu$ is $\tilde f$-invariant,
  $$
  \nu(T_+) = \nu(\tilde f^n(T_+)) \xrightarrow[n\to\infty]{} \nu(\Lambda_+) = 0.
  $$
- Next, let $x \in X$. By definition of $X = \operatorname{HC}_{\tilde f}(p)$, there exists $z \in W^s_{\tilde f}(x) \cap W^u_{\tilde f}(\mathcal{O}(p))$. Since $d(\tilde f^{-m}(z), \mathcal{O}(p)) \to 0$ as $m\to\infty$ and $\mathcal{O}(p) \subset U_0 = \operatorname{int}(V)$, there exists $m_0 \ge 0$ with $\tilde f^{-m_0}(z) \in V$. Since $\tilde f(V \cup T_+) \subset V \cup T_+$, we have $\tilde f^n(z) \in V \cup T_+$ for all $n \ge -m_0$. Because $d(\tilde f^n(x), \tilde f^n(z)) \to 0$ as $n\to\infty$ and $V \cup T_+$ is closed, the $\omega$-limit set satisfies $\omega(x) \subset V \cup T_+$. By Poincaré recurrence, for $\nu$-a.e. $x \in X$, $x \in \omega(x) \subset V \cup T_+$. Hence $\nu(V \cup T_+) = 1$.
- Combining with $\nu(T_+) = 0$ gives $\nu(V) = 1$, and by $\tilde f$-invariance $\nu(K) = \nu\bigl(\bigcap_{n\in\mathbb{Z}} \tilde f^n(V)\bigr) = 1$.

In particular, **$X\subset K$ pointwise**. Each periodic orbit in $X$ is contained in $K$ by (4) applied to its orbit measure. These periodic points are dense in $X$ by BCS Proposition 2.8(2), and $K$ is closed.

Finally, pick a smooth bump function $\beta \in C^\infty(S^4, [0,1])$ equal to $1$ on $V$ and supported in a bounded neighborhood in $\mathbb{C}^2$, and set $g_{S^4} := \beta g_{\mathrm{Eucl}} + (1-\beta) g_0$ for any background Riemannian metric $g_0$ on $S^4$. $\square$

---

## 3. Holomorphic One-Step Reparametrization

Fix an integer $p \ge 1$. Let $g$ be either $f^p$ or $f^{-p}$ (both are polynomial automorphisms of $\mathbb{C}^2$). Define
$$
U_p := \bigcap_{j=-p}^p f^{-j}(U_0), \qquad
\mathfrak{M}_0 := \max\!\left(2,\, \sup_{z\in V}\|Df_z\|,\, \sup_{z\in V}\|Df^{-1}_z\|\right), \qquad
\mathfrak{M}(g) := \mathfrak{M}_0^p .
$$
The open set $U_p$ contains $K$. We have $\sup_{z\in \overline{U_p}}\max(\|Dg_z\|, \|Dg^{-1}_{g(z)}\|) \le \mathfrak{M}(g)$ (indeed, for every $z \in \overline{U_p}$ and every $-p \le m \le p$, $f^m(z) \in V$, so in the chain rule for $Dg_z$ and $Dg^{-1}_{g(z)}$—whether $g = f^p$ or $g = f^{-p}$—all $p$ derivative factors $Df_{f^m(z)}$ or $Df^{-1}_{f^m(z)}$ are evaluated at points of $V$), and $g = \tilde f^{\pm p}$ on all of $U_p$ (with the $S^4$ metric agreeing with the Euclidean metric on all of $U_0 \supset U_p \cup g(U_p)$). Choose $\varepsilon_* \in (0, 1]$ such that
$$
\varepsilon_* < \operatorname{dist}(K, \mathbb{C}^2 \setminus U_p).
$$
Here $\mathbb{D}(a, \rho) := \{z \in \mathbb{C} : |z - a| < \rho\}$, and $\|\cdot\|$ denotes the standard Euclidean/Hermitian norm on $\mathbb{C}^2$ (and induced operator norm on complex multilinear maps).

**Definition ($\varepsilon$-regular holomorphic discs and coloring).** Fix $\varepsilon \in (0, \varepsilon_*]$. A holomorphic map $\sigma:\mathbb{D}(0,2) \to \mathbb{C}^2$ is called **$\varepsilon$-regular** if, setting $s(\sigma) := \|\sigma'(0)\|$, we have
$$
s(\sigma) \in (0, 0.1\varepsilon] \qquad\text{and}\qquad \tfrac{1}{2} s(\sigma) \le \|\sigma'(z)\| \le 2 s(\sigma) \quad (\forall z \in \mathbb{D}(0,2)).
$$
We color $\sigma$ **red** if $s(\sigma) \in [0.02\varepsilon, 0.1\varepsilon]$, and **blue** if $s(\sigma) \in (0, 0.02\varepsilon)$.

Note that for every $\varepsilon$-regular $\sigma$:
- $\|\sigma'(z)\| \le 0.2\varepsilon$ on $\mathbb{D}(0,2)$, so $\operatorname{diam}(\sigma(\overline{\mathbb{D}(0,1)})) \le 0.4\varepsilon$ and $\operatorname{diam}(\sigma(\mathbb{D}(0,2))) \le 0.8\varepsilon$;
- if $\sigma(\overline{\mathbb{D}(0,1)}) \cap K \ne \varnothing$, then picking $z_0 \in \overline{\mathbb{D}(0,1)}$ with $\sigma(z_0) \in K$, every $z \in \mathbb{D}(0,2)$ satisfies $|z - z_0| < 3$, so $\|\sigma(z) - \sigma(z_0)\| < 0.6\varepsilon < \varepsilon_* < \operatorname{dist}(K, \mathbb{C}^2 \setminus U_p)$, hence $\sigma(\mathbb{D}(0,2)) \subset U_p$.

### Lemma 2 (Holomorphic One-Step Reparametrization)

Put $L_g=\lceil\log_2\mathfrak M(g)\rceil$ and $r=10+L_g$. We use the bound
$$
 B(g)=34^2\left[64+6\pi(r-2)(20r+3)^2(10+2L_g)\right].
$$
In particular $\log(16B(f^{\pm p}))/p\to0$ as $p\to\infty$ for fixed $f$, since $L_g=\lceil p\log_2\mathfrak M_0\rceil$ and $B(g)$ is polynomial in $L_g$. The key point is that holomorphy lets us fix the grid size and increase the Taylor order with $p$.

For every $\varepsilon \in (0, \varepsilon_*]$ and every $\varepsilon$-regular holomorphic map $\sigma:\mathbb{D}(0,2) \to \mathbb{C}^2$ with $\sigma(\overline{\mathbb{D}(0,1)}) \cap K \ne \varnothing$, there exists a finite family of complex-affine contractions $\gamma_w(u) = a_w + \tilde\rho_w u$ ($w \in \mathcal{W}$, with $\tilde\rho_w > 0$) such that the maps $\sigma_w := g \circ \sigma \circ \gamma_w : \mathbb{D}(0,2) \to \mathbb{C}^2$ satisfy:
- **(H1) Exact cover and nesting:** $\gamma_w(\mathbb{D}(0,2)) \subset \mathbb{D}(0, 1.13) \subset \mathbb{D}(0,2)$, $\tilde\rho_w \le 1/16$, and
  $$
  g\bigl(\sigma(\overline{\mathbb{D}(0,1)})\bigr) \subset \bigcup_{w\in\mathcal{W}} \sigma_w\bigl(\overline{\mathbb{D}(0,1)}\bigr).
  $$
- **(H2) $\varepsilon$-regularity:** Each $\sigma_w$ is an $\varepsilon$-regular holomorphic map (in particular $\|(g\circ\sigma\circ\gamma_w)'(u)\| \le 0.2\varepsilon < 1$ on $\mathbb{D}(0,2)$).
- **(H3) Blue child bound:** The number of blue children satisfies
  $$
  \#\{w \in \mathcal{W} : \sigma_w \text{ is blue}\} \le B(g).
  $$
- **(H4) Local multiplicity bound:** For every set $Q_0 \subset \mathbb{C}^2$ with $\operatorname{diam}(Q_0) < 0.01\varepsilon$,
  $$
  \#\{w \in \mathcal{W} : \sigma_w(\overline{\mathbb{D}(0,1)}) \cap Q_0 \ne \varnothing\} \le 16 B(g).
  $$
- **(H5) Exact area sum:**
  $$
  \sum_{w\in\mathcal{W}} \tilde\rho_w^2 < 5.
  $$

**Proof.**
Since $\sigma(\overline{\mathbb{D}(0,1)}) \cap K \ne \varnothing$, we have $\sigma(\mathbb{D}(0,2)) \subset U_p$, so $h := g \circ \sigma : \mathbb{D}(0,2) \to \mathbb{C}^2$ is holomorphic and well-defined. Put $s_0 := s(\sigma) \in (0, 0.1\varepsilon]$.

**Step 1. Cauchy estimate for the composed map.**
Throughout $\mathbb D(0,2)$, the bounds on $Dg$ and its inverse at the image give
$$
 \tfrac12\mathfrak M(g)^{-1}s_0\le\|h'(z)\|
 =\|Dg_{\sigma(z)}\sigma'(z)\|\le 2\mathfrak M(g)s_0.
$$
For $|z|<1.5$ the circle of radius $1/2$ about $z$ lies in $\mathbb D(0,2)$. Applying Cauchy's formula to $h'$ on this circle gives
$$
 \|h^{(r)}(z)\|\le (r-1)!\,2^{r-1}\sup_{|u-z|=1/2}\|h'(u)\|
 \le (r-1)!\,2^r\mathfrak M(g)s_0 .
$$
In particular the estimate requires only first derivative bounds on $g$ and $g^{-1}$.

**Step 2. A fixed grid and polynomial approximation.**
Set $\delta=1/16$. Let $\mathcal{G}$ be the collection of closed grid squares $S \in \{[m\delta, (m+1)\delta] \times [n\delta, (n+1)\delta] : m,n\in\mathbb{Z}\}$ that intersect $\overline{\mathbb{D}(0,1)}$. The squares in $\mathcal{G}$ have pairwise disjoint interiors, cover $\overline{\mathbb{D}(0,1)}$, and lie in $[-1-\delta, 1+\delta]^2$, so
$$
\sum_{S\in\mathcal{G}} \delta^2 \le (2 + 2\delta)^2 \le \bigl(2 + \tfrac{1}{8}\bigr)^2 = \tfrac{289}{64} < 5,
\qquad
\#\mathcal{G} \le (2/\delta+2)^2=34^2.
$$

Fix $S \in \mathcal{G}$ with center $c_S$ and put $\lambda_S := \frac{\sqrt{2}}{2}\delta$, so $S \subset c_S + \lambda_S[-1,1]^2$. For any $w \in \mathbb{D}(0,2)$, since $|c_S| \le 1 + \lambda_S$, we have
$$
|c_S + \lambda_S w| < 1 + 3\lambda_S = 1 + \tfrac{3\sqrt{2}}{2}\delta \le 1 + \tfrac{3\sqrt{2}}{32} < 1.14 < 1.5.
$$
Thus $\tau(w) := h(c_S + \lambda_S w)$ is holomorphic on $\mathbb{D}(0,2)$, satisfies $\|\tau^{(r)}(w)\| \le \lambda_S^r (r-1)! 2^r \mathfrak{M}(g) s_0$, and has $m_\tau := \inf_{\mathbb{D}(0,2)}\|\tau'\| \ge \frac{1}{2}\lambda_S \mathfrak{M}(g)^{-1} s_0$ and $\sup_{\mathbb{D}(0,2)}\|\tau'\| \le 4\mathfrak{M}(g)^2 m_\tau$.

Let $P(w)$ be the degree-$(r-1)$ complex Taylor polynomial of $\tau$ at $0$, so $P'$ is the degree-$(r-2)$ Taylor polynomial of $\tau'$ at $0$. By Taylor's integral remainder formula, for every $w \in \mathbb{D}(0,2)$,
$$
\|\tau'(w) - P'(w)\| \le \frac{|w|^{r-1}}{(r-1)!}\sup_{\mathbb{D}(0,2)}\|\tau^{(r)}\| \le 2^{2r-1} \lambda_S^r \mathfrak{M}(g) s_0.
$$
Dividing by $m_\tau \ge \frac{1}{2}\lambda_S \mathfrak{M}(g)^{-1} s_0$ and using $\lambda_S = \frac{\sqrt{2}}{2}\delta < \delta$ yields
$$
\frac{\|\tau'(w) - P'(w)\|}{m_\tau} \le 4^r \delta^{r-1}\mathfrak{M}(g)^2
\le 4^{2-r+L_g}=4^{-8}=\frac{1}{65536}<\frac{1}{20000}<10^{-3}=:\eta_0.
$$
Consequently, on $\mathbb{D}(0,2)$: $\inf \|P'\| \ge (1-1/20000)m_\tau > 0.999 m_\tau > 0$ (so $P'$ never vanishes on $\mathbb{D}(0,2)$), $\sup\|P'\| \le (4\mathfrak{M}(g)^2 + \eta_0)m_\tau < 4.001\mathfrak{M}(g)^2 m_\tau$, and $\sup\|P'\| / \inf\|P'\| < 5\mathfrak{M}(g)^2$. By Cauchy's estimate on radius $0.1$,
$$
\|P''(w)\| \le 50\,\mathfrak{M}(g)^2 \inf_{\mathbb{D}(0,2)}\|P'\| \qquad (w \in \mathbb{D}(0, 1.9)).
$$

**Step 3. Quadtree stopping on $[-1,1]^2$.**
Start with the partition of $[-1,1]^2$ into $64$ congruent dyadic closed squares of side $\ell = 2^{-2} = 1/4$. For any dyadic subsquare $Q$ of side $\ell$ centered at $c_Q$, let $3Q := c_Q + [-3\ell/2, 3\ell/2]^2$. At the initial scale $\ell = 1/4$, we have $3Q \subset [-1.25, 1.25]^2 \subset \mathbb{D}(0, 1.9)$ (since $1.25\sqrt{2} < 1.9$). Call $Q$ **good** if
$$
\|P'(w) - P'(c_Q)\| \le 0.13\,\|P'(c_Q)\| \qquad (\forall w \in 3Q),
$$
and **bad** otherwise. Recursively subdivide every bad square into $4$ congruent subsquares of side $\ell/2$ until all leaves are good. Denote by $\mathcal{B}_j$ the bad squares of side $\ell = 2^{-j}$ ($j \ge 2$) and by $\mathcal{L}(S)$ the set of good leaves.

- *Termination:* For any $w \in 3Q$, $|w - c_Q| \le \frac{3\sqrt{2}}{2}\ell < 2.13\ell$. By the mean value inequality along $[c_Q, w] \subset 3Q \subset \mathbb{D}(0, 1.9)$,
  $$
  \|P'(w) - P'(c_Q)\| \le 2.13\ell \cdot 50\mathfrak{M}(g)^2 \|P'(c_Q)\| = 106.5\,\ell\,\mathfrak{M}(g)^2\|P'(c_Q)\|.
  $$
  Whenever $\ell \le \frac{1}{1000}\mathfrak{M}(g)^{-2}$, we have $106.5\,\ell\,\mathfrak{M}(g)^2 \le 0.1065 < 0.13$, so $Q$ is good. Thus $\mathcal{B}_j = \varnothing$ for all $j \ge \lceil \log_2(1000\mathfrak{M}(g)^2)\rceil$, and the number of possibly non-empty bad scales $j \ge 2$ is at most $10 + 2\log_2\mathfrak{M}(g)$.
- *Count per scale:* Write $P' = (P_1', P_2')$ and let $Z \subset \mathbb{C}$ be the union of zero sets of the non-identically-zero components among $P_1', P_2'$. If $Z=\varnothing$ then $P'$ is constant and there are no bad squares. Otherwise, since $\deg P_i' \le r-2$, we have $|Z| \le 2(r-2)$. Factoring each nonzero $P_i'(w) = a_i \prod_{m=1}^{d_i}(w - \zeta_{i,m})$ gives $|P_i''(w)| \le |P_i'(w)| \sum_m |w - \zeta_{i,m}|^{-1} \le \frac{r-2}{\operatorname{dist}(w,Z)}|P_i'(w)|$ for all $w \in \mathbb{C}\setminus Z$ (and trivially for any identically zero component). Squaring, summing over $i=1,2$, and taking square roots yields
  $$
  \|P''(w)\| \le \frac{r-2}{\operatorname{dist}(w, Z)}\,\|P'(w)\| \qquad (w \in \mathbb{C}\setminus Z).
  $$
  If $\operatorname{dist}(3Q, Z) \ge 20 r \ell$, then for any $w \in 3Q$, putting $\gamma(t) := c_Q + t(w - c_Q)$ and $\varphi(t) := \|P'(\gamma(t)) - P'(c_Q)\|$ ($t \in [0,1]$), we have $\varphi(0) = 0$ and for a.e. $t \in [0,1]$,
  $$
  \varphi'(t) \le \|P''(\gamma(t))\|\,|w - c_Q| \le \frac{r-2}{20r\ell}\cdot 2.13\ell \cdot (\|P'(c_Q)\| + \varphi(t)) \le \kappa(\|P'(c_Q)\| + \varphi(t))
  $$
  with $\kappa := 2.13/20 = 0.1065$. Grönwall's inequality gives
  $$
  \varphi(1) \le (e^\kappa - 1)\|P'(c_Q)\| \le \kappa e^\kappa \|P'(c_Q)\| < 0.12\|P'(c_Q)\| < 0.13\|P'(c_Q)\|,
  $$
  so $Q$ is good. Therefore every bad square $Q \in \mathcal{B}_j$ has $\operatorname{dist}(3Q, Z) < 20r\ell$. Picking $w_0 \in 3Q$ and $\zeta \in Z$ with $|w_0 - \zeta| < 20r\ell$, every $w \in Q$ satisfies $|w - w_0| \le \sqrt{(2\ell)^2 + (2\ell)^2} = 2\sqrt{2}\ell < 3\ell$, hence $Q \subset \mathbb{D}(\zeta, (20r+3)\ell)$. Since the squares in $\mathcal{B}_j$ are pairwise interior-disjoint of area $\ell^2$, area comparison gives
  $$
  \#\mathcal{B}_j \le |Z|\cdot \pi(20r+3)^2 \le 2\pi(r-2)(20r+3)^2.
  $$
- *Total leaves:* Each subdivision replaces $1$ leaf by $4$ (net $+3$), so
  $$
  \#\mathcal{L}(S) = 64 + 3\sum_{j\ge 2} \#\mathcal{B}_j \le 64 + 6\pi(r-2)(20r+3)^2\bigl(10 + 2\log_2\mathfrak{M}(g)\bigr) \le \frac{B(g)}{34^2}.
  $$
  Notice also $\sum_{Q\in\mathcal{L}(S)} \ell_Q^2 = \operatorname{Area}([-1,1]^2) = 4$.

**Step 4. Distortion on good leaves and subdivision into $\varepsilon$-regular children.**
On each good leaf $Q \in \mathcal{L}(S)$ of side $\ell_Q$, for every $w \in 3Q \subset \mathbb{D}(0, 1.9)$, since $\|P'(c_Q)\| \le (1 + \eta_0)\|\tau'(c_Q)\|$ and $m_\tau \le \|\tau'(c_Q)\|$,
$$
\|\tau'(w) - \tau'(c_Q)\| \le 2\eta_0 m_\tau + 0.13\|P'(c_Q)\| \le (0.002 + 0.13\cdot 1.001)\|\tau'(c_Q)\| < 0.14\,\|\tau'(c_Q)\|.
$$
Hence on all of $3Q$:
$$
0.86\,\|\tau'(c_Q)\| \le \|\tau'(w)\| \le 1.14\,\|\tau'(c_Q)\|,
$$
and by the fundamental theorem of calculus on the convex square $3Q$,
$$
\|\tau(w_2) - \tau(w_1)\| \ge 0.86\,\|\tau'(c_Q)\|\,|w_2 - w_1| \qquad (w_1, w_2 \in 3Q).
$$
Set $\rho_Q := \frac{\sqrt{2}}{2}\ell_Q$ and $x_Q := \rho_Q\|\tau'(c_Q)\|/\varepsilon > 0$. Note $Q \subset \overline{\mathbb{D}(c_Q, \rho_Q)}$ and $\mathbb{D}(c_Q, 2\rho_Q) \subset 3Q$ (since $2\rho_Q = \sqrt{2}\ell_Q < 1.5\ell_Q$).

- **Small image ($x_Q \le 0.1$):** Produce a single child with affine map $\gamma_w(u) := c_S + \lambda_S(c_Q + \rho_Q u)$, so $\tilde\rho_w = \lambda_S \rho_Q = \frac{1}{2}\delta \ell_Q \le \frac{1}{128} < \frac{1}{16}$. Then $\sigma_w(u) = \tau(c_Q + \rho_Q u)$ satisfies $\|\sigma_w'(0)\| = x_Q \varepsilon \le 0.1\varepsilon$, and on $\mathbb{D}(0,2)$ (as $c_Q + \rho_Q\mathbb{D}(0,2) \subset 3Q$),
  $$
  \tfrac{1}{2} < 0.75 < \tfrac{0.86}{1.14} \le \frac{\|\sigma_w'(u)\|}{\|\sigma_w'(0)\|} \le \tfrac{1.14}{0.86} < 1.34 < 2.
  $$
  Thus $\sigma_w$ is $\varepsilon$-regular (red if $x_Q \ge 0.02$, blue if $x_Q < 0.02$). Its area contribution is $\tilde\rho_w^2 = \frac{1}{4}\delta^2 \ell_Q^2$.

- **Large image ($x_Q > 0.1$):** Set $m := \lceil 20 x_Q \rceil$. Since $20 x_Q > 2$, we have $m \ge 3$ and $m < 20 x_Q + 1 < 30 x_Q$. Partition $Q$ into $m^2$ congruent subsquares $Q_1, \dots, Q_{m^2}$ of side $\ell_q := \ell_Q / m$, center $c_{Q_q}$, and circumradius $\rho_q := \rho_Q / m = \frac{\sqrt{2}}{2}\ell_q$. For each $q$, produce a child with $\gamma_w(u) := c_S + \lambda_S(c_{Q_q} + \rho_q u)$ and $\tilde\rho_w = \lambda_S \rho_q$. For every $u \in \mathbb{D}(0,2)$,
  $$
  |(c_{Q_q} + \rho_q u) - c_Q|_\infty \le \frac{\ell_Q}{2} + \frac{\sqrt{2}\ell_Q}{m} \le \left(\frac{1}{2} + \frac{\sqrt{2}}{3}\right)\ell_Q < 1.5\ell_Q,
  $$
  so $c_{Q_q} + \rho_q\mathbb{D}(0,2) \subset 3Q$. Moreover:
  - $\|\sigma_w'(0)\| = \rho_q \|\tau'(c_{Q_q})\| \in [0.86 x_Q/m,\, 1.14 x_Q/m]\varepsilon \subset [\frac{0.86}{30}\varepsilon,\, \frac{1.14}{20}\varepsilon] \subset [0.02\varepsilon, 0.1\varepsilon]$;
  - distortion on $\mathbb{D}(0,2)$ lies in $[\frac{0.86}{1.14}, \frac{1.14}{0.86}] \subset [\frac{1}{2}, 2]$.
  Thus every child in the large-image case is $\varepsilon$-regular and **red**. Their combined area contribution is $m^2 (\lambda_S \rho_q)^2 = \lambda_S^2 \rho_Q^2 = \frac{1}{4}\delta^2 \ell_Q^2$.

**Step 5. Verification of (H1)–(H5).**
- **(H1):** For every $u \in \mathbb{D}(0,2)$, the inner point lies in $3Q \subset [-1.25, 1.25]^2 \subset \mathbb{D}(0, 1.9)$, so $|\gamma_w(u)| \le 1 + \lambda_S + 1.9\lambda_S = 1 + 2.9\frac{\sqrt{2}}{2}\delta \le 1 + 2.9\frac{\sqrt{2}}{32} < 1.13 < 2$. Clearly $\tilde\rho_w \le \frac{1}{2}\delta\ell_Q \le \frac{1}{128} < \frac{1}{16}$. The union of the closed discs $\overline{\mathbb{D}(c_{Q_q}, \rho_q)}$ (or $\overline{\mathbb{D}(c_Q, \rho_Q)}$) covers $Q$, hence their union over $Q\in\mathcal{L}(S)$ covers $[-1,1]^2$, hence applying $c_S + \lambda_S(\cdot)$ covers $S$, and taking the union over $S\in\mathcal{G}$ covers $\overline{\mathbb{D}(0,1)}$. Applying $h = g\circ\sigma$ yields (H1).
- **(H2):** Established in Step 4.
- **(H3):** Each leaf $Q\in\mathcal{L}(S)$ produces at most $1$ blue child, so the number of blue children is at most $\sum_{S\in\mathcal{G}} \#\mathcal{L}(S) \le 34^2\cdot B(g)/34^2=B(g)$.
- **(H4):** Let $Q_0 \subset \mathbb{C}^2$ satisfy $\operatorname{diam}(Q_0) < 0.01\varepsilon$. On each leaf $Q\in\mathcal{L}(S)$, in the small-image case there is at most $1$ child meeting $Q_0$. In the large-image case, suppose two subsquares $Q_{q_1}, Q_{q_2}$ both have $\sigma_{w_i}(\overline{\mathbb{D}(0,1)}) \cap Q_0 \ne \varnothing$. Pick $z_i \in \overline{\mathbb{D}(c_{Q_{q_i}}, \rho_q)} \subset 3Q$ with $\tau(z_i) \in Q_0$. Then
  $$
  0.86\|\tau'(c_Q)\|\,|z_1 - z_2| \le \|\tau(z_1) - \tau(z_2)\| < 0.01\varepsilon \implies |z_1 - z_2| < \frac{0.012\,\varepsilon}{\|\tau'(c_Q)\|}.
  $$
  Since $m < 30\rho_Q\|\tau'(c_Q)\|/\varepsilon$, we have $\ell_q = \frac{\sqrt{2}\rho_Q}{m} > \frac{\sqrt{2}}{30}\frac{\varepsilon}{\|\tau'(c_Q)\|} > 0.047\frac{\varepsilon}{\|\tau'(c_Q)\|}$, so
  $$
  |c_{Q_{q_1}} - c_{Q_{q_2}}| \le |z_1 - z_2| + 2\rho_q < \left(\frac{0.012}{0.047} + \sqrt{2}\right)\ell_q < 2\ell_q.
  $$
  Writing $c_{Q_{q_2}} - c_{Q_{q_1}} = (a + ib)\ell_q$ with $(a,b)\in\mathbb{Z}^2$, we get $a^2 + b^2 < 4$, which has exactly $9$ solutions. Thus each leaf contributes at most $9 \le 16$ children meeting $Q_0$, and summing over all leaves and grid squares gives at most $9 B(g) \le 16 B(g)$.
- **(H5):** Summing the area contributions gives
  $$
  \sum_{w\in\mathcal{W}} \tilde\rho_w^2 = \sum_{S\in\mathcal{G}} \sum_{Q\in\mathcal{L}(S)} \tfrac{1}{4}\delta^2 \ell_Q^2 = \sum_{S\in\mathcal{G}} \delta^2 < 5. \qquad \square
  $$

---

## 4. Record Times, Neutral Block Covering, and Auxiliary Lemmas

### Lemma 3 (Record Times, Selected Times, and Binary-Entropy Count)

Fix integers $N \ge 1$, $M \ge 8$, a biholomorphism $g = f^{\pm p}$, a threshold $\Theta > 0$, and an orbit segment $\widehat x, F_g\widehat x, \dots, F_g^N\widehat x$ in $\widehat K_{\mathbb{C}}$. Set $S_0(\widehat x) := 0$ and $S_n(\widehat x) := \sum_{j=0}^{n-1}(\Phi_g(F_g^j\widehat x) - \Theta)$ for $1 \le n \le N$. Starting at $t_0 := 0$, define the record times inductively by $t_{i+1} := \min\{t \in \{t_i+1, \dots, N\} : S_t(\widehat x) \ge S_{t_i}(\widehat x)\}$ while this set is nonempty, obtaining $0 = t_0 < t_1 < \cdots < t_s \le N$. Put $\mathcal{L}_M := \{0 \le i < s : t_{i+1} - t_i > M\}$, define $I_i := \{t_i+1, \dots, t_{i+1}-1\}$ ($\ell_i := |I_i| \ge M$) for $i \in \mathcal{L}_M$, define the final tail $I_* := \{t_s+1, \dots, N\}$ ($\ell_* := N - t_s$, empty if $t_s = N$), and define the selected times
$$
E_N^M(\widehat x) := \{t_i : 1 \le i \le s\} \cup \bigcup_{\substack{0\le i < s \\ t_{i+1}-t_i \le M}} \{t_i+1, \dots, t_{i+1}-1\} \subset \{1, \dots, N\}.
$$
Then:
1. $\{1, \dots, N\} = E_N^M(\widehat x) \sqcup \bigsqcup_{i\in\mathcal{L}_M} I_i \sqcup I_*$, with $\sum_{i\in\mathcal{L}_M}\ell_i + \ell_* = N - |E_N^M(\widehat x)|$, and the number of neutral blocks $r := \#\mathcal{L}_M + \mathbf{1}_{I_*\ne\varnothing}$ satisfies $r \le \lfloor N/M\rfloor + 1$; moreover, $E_N^M(\widehat x)$ is a union of at most $r + 1 \le N/M + 2$ integer intervals.
2. For each neutral block $I = \{u+1, \dots, u+\ell\}$ ($I_i$ or $I_*$), $\sum_{j=0}^{q-1} \Phi_g(F_g^{u+j}\widehat x) < q\Theta$ for all $1 \le q \le \ell$.
3. Every positive record time $b = t_i$ satisfies $\sum_{j=b-\ell}^{b-1}\Phi_g(F_g^j\widehat x) \ge \ell\Theta$ for all $1 \le \ell \le b$. Every $j \in E_N^M(\widehat x)$ admits a record time $b \in \{j, \dots, \min(N, j+M-1)\}$.
4. Let $\mathfrak{E}_N^M$ be the collection of all subsets of $\{1,\dots,N\}$ of the form $E_N^M(\widehat x)$. For all $M \ge 8$ and $N \ge 2M$,
   $$
   \log \#\mathfrak{E}_N^M \le N\kappa_M, \qquad \kappa_M := 2\,h_{\mathrm{bin}}\!\left(\frac{3}{2M}\right) \xrightarrow[M\to\infty]{} 0,
   $$
   where $h_{\mathrm{bin}}(t) := -t\log t - (1-t)\log(1-t)$.

**Proof.**
Items (1)–(3) use [Burguet–Liao–Tong, Lemmas 3.1–3.2](https://arxiv.org/pdf/2611.34165v1#page=19). Minimality of $t_{i+1}$ gives $S_{t_i+q} < S_{t_i}$ for $1 \le q < t_{i+1}-t_i$ (and through $N$ after $t_s$), giving (2); inductively $S_{t_i} = \max_{0\le q\le t_i} S_q$, giving $S_{t_i} - S_{t_i-\ell} \ge 0$, which is (3); the disjointness and block-count bounds are immediate from $\ell_i \ge M$ for $i\in\mathcal{L}_M$. For (4), the complement $\{1,\dots,N\}\setminus E_N^M(\widehat x)$ is a disjoint union of $r \le \lfloor N/M\rfloor + 1$ nonempty intervals $[a_1, b_1], \dots, [a_r, b_r]$, so $E_N^M(\widehat x)$ is uniquely determined by the pair of subsets $(A, B)$ with $A = \{a_1,\dots,a_r\}$, $B = \{b_1,\dots,b_r\} \subset \{1,\dots,N\}$. For $M \ge 8$ and $N \ge 2M$, we have $r \le N/M + 1 \le 3N/(2M) \le \frac{3}{16}N < N/2$. By the binomial bound (for $p_0 = k/N \le 1/2$, $1 = (p_0 + 1 - p_0)^N \ge p_0^k (1-p_0)^{N-k} \sum_{j=0}^k \binom{N}{j} = e^{-Nh_{\mathrm{bin}}(p_0)}\sum_{j=0}^k\binom{N}{j}$) and monotonicity of $h_{\mathrm{bin}}$ on $[0, 1/2]$, we get
$$
\#\mathfrak{E}_N^M \le \left(\sum_{j=0}^{\lfloor 3N/(2M)\rfloor}\binom{N}{j}\right)^2 \le \exp\!\bigl(2 N h_{\mathrm{bin}}(3/(2M))\bigr). \qquad \square
$$

---

### Lemma 4 (Holomorphic Neutral Block Count and Terminal Plaque Cover)

Fix $p \ge 1$, $g = f^{\pm p}$, $\Theta > 0$, $\varepsilon \in (0, \varepsilon_*]$, $N \ge 1$, and $M \ge 8$. Let $\sigma_0 : \mathbb{D}(0,2) \to U_p$ be an injective $\varepsilon$-regular holomorphic map, let $B \subset K \cap \sigma_0(\overline{\mathbb{D}(0,1)})$ be a nonempty set on which the selected-time set $E = E_N^M(x, T_x\sigma_0)$ is constant, and let $(Q_j)_{j\in E}$ be sets in $\mathbb{C}^2$ with $\operatorname{diam}(Q_j) < 0.01\varepsilon$ such that $g^j(B) \subset Q_j$ for all $j \in E$.

Then there exists a finite family $\Psi(B)$ of complex-affine contractions $\psi : \mathbb{D}(0,2) \to \mathbb{D}(0, 1.13) \subset \mathbb{D}(0,2)$ such that:
1. $B \subset \bigcup_{\psi\in\Psi(B)} \sigma_0(\psi(\overline{\mathbb{D}(0,1)}))$;
2. for every $\psi \in \Psi(B)$, every $0 \le j \le N$, and every $u \in \overline{\mathbb{D}(0,1)}$, we have $g^j(\sigma_0(\psi(u))) \in U_p$ and $\|(g^j \circ \sigma_0 \circ \psi)'(u)\| \le 0.2\varepsilon < 1$;
3. setting $D := 16 B(g)$ (with $B(g)$ from Lemma 2),
   $$
   \log \#\Psi(B) \le (N - |E|)\Theta + N\log D + \frac{\log 400}{M}N + \log 400.
   $$

**Proof.**
We first prove the single-block estimate. Suppose $\sigma_v:\mathbb{D}(0,2) \to U_p$ is an injective $\varepsilon$-regular holomorphic map, $\ell \ge 1$, and $\varnothing \ne A \subset K \cap \sigma_v(\overline{\mathbb{D}(0,1)})$ satisfies $\sum_{j=0}^{q-1}\Phi_g(F_g^j(x, T_x\sigma_v)) < q\Theta$ for all $x \in A$ and $1 \le q \le \ell$. Iterate Lemma 2 for $\ell$ steps starting from $\mathcal{T}_0 := \{(\mathrm{Id}, \sigma_v)\}$: given $\mathcal{T}_{s-1}$, apply Lemma 2 to each $(\alpha, \sigma_u) \in \mathcal{T}_{s-1}$, form $(\alpha \circ \gamma_w,\, g\circ\sigma_u\circ\gamma_w)$, and keep only those pairs whose closed unit-disc image intersects $g^s(A)$ (since $g^s(A) \subset K$, every kept map satisfies $\sigma_w(\mathbb{D}(0,2)) \subset U_p$, and the kept images cover $g^s(A)$). Also $\alpha\circ\gamma_w$ maps $\mathbb{D}(0,2)$ into $\mathbb{D}(0, 1.13)$ and has $|(\alpha\circ\gamma_w)'| = |\alpha'|\cdot\tilde\rho_w < 1$.

Every descendant is injective because $g$, $\sigma_v$ and the affine parameter maps are injective. Thus the tangent to the starting plaque at each point of $A$ is unambiguous even when a chart extends past the unit parameter disc.

Let $\mathcal{T}_m^{\mathrm{all}}$ be the set of all nodes at depth $m$ (before discarding $g^m(A)$-avoiding nodes) and $\mathcal{T}_m^{\mathrm{red}} \subset \mathcal{T}_m$ the kept nodes at depth $m$ that are colored red. By induction using Lemma 2(H5),
$$
\sum_{(\alpha,\sigma_u)\in\mathcal{T}_m^{\mathrm{all}}} |\alpha'|^2 \le 5^m \qquad (0 \le m \le \ell).
$$
For any $(\alpha, \sigma_{u_m}) \in \mathcal{T}_m^{\mathrm{red}}$ with $1 \le m \le \ell$, pick $z_0 \in \overline{\mathbb{D}(0,1)}$ such that $\sigma_{u_m}(z_0) = g^m(x)$ for some $x \in A$. Set $z_* := \alpha(z_0) \in \mathbb{D}(0, 1.13) \subset \mathbb{D}(0,2)$. Since $\sigma_{u_m} = g^m \circ \sigma_v \circ \alpha$, we have $g^m(\sigma_v(z_*)) = g^m(x)$, and by injectivity of the polynomial automorphism $g^m$, $\sigma_v(z_*) = x$. Using $\varepsilon$-regularity of $\sigma_{u_m}$ (red gives $s(\sigma_{u_m}) \ge 0.02\varepsilon$, hence $\|\sigma_{u_m}'(z_0)\| \ge 0.01\varepsilon$), holomorphy/conformality of $g^m$ along the complex curve $\sigma_v$, the neutral prefix inequality, and $\varepsilon$-regularity of $\sigma_v$ ($\|\sigma_v'(z_*)\| \le 2s(\sigma_v) \le 0.2\varepsilon$), we compute:
$$
(0.01\varepsilon)^2 \le \|\sigma_{u_m}'(z_0)\|^2 = \|(g^m\circ\sigma_v)'(z_*)\|^2\, |\alpha'|^2 = e^{\sum_{j=0}^{m-1}\Phi_g(F_g^j(x, T_x\sigma_v))}\,\|\sigma_v'(z_*)\|^2\,|\alpha'|^2 < e^{m\Theta}(0.2\varepsilon)^2 |\alpha'|^2.
$$
The factor $\varepsilon^2$ cancels, giving $|\alpha'|^2 > \frac{1}{400} e^{-m\Theta}$. Summing over $\mathcal{T}_m^{\mathrm{red}}$ yields
$$
\#\mathcal{T}_m^{\mathrm{red}} < 400\, e^{m\Theta} \sum_{(\alpha,\sigma_u)\in\mathcal{T}_m^{\mathrm{all}}} |\alpha'|^2 \le 400\cdot 5^m e^{m\Theta} \qquad (1 \le m \le \ell).
$$
Now partition $\mathcal{T}_\ell$ by the last depth $m \in \{0, 1, \dots, \ell\}$ at which the node's ancestor lies in $\mathcal{T}_m^{\mathrm{red}}$ (taking $m = 0$ if all ancestors at depths $1, \dots, \ell$ are blue). By Lemma 2(H3), each blue step multiplies the count by at most $B(g)$. Since $\Theta > 0$, $B(g) \ge 1$, and $\ell + 1 \le 2^\ell$ for all $\ell \ge 1$, we obtain
$$
\#\mathcal{T}_\ell \le B(g)^\ell + \sum_{m=1}^\ell 400\cdot 5^m e^{m\Theta} B(g)^{\ell - m} \le 400(\ell + 1)(5 B(g))^\ell e^{\ell\Theta} \le 400\,(10 B(g))^\ell e^{\ell\Theta} \le 400\, D^\ell e^{\ell\Theta}.
$$

Now advance from $t = 0$ to $t = N$ along the decomposition $\{1,\dots,N\} = E \sqcup \bigsqcup_{i=1}^q I_i$ of Lemma 3 ($q \le \lfloor N/M\rfloor + 1$), maintaining a collection $\mathcal{V}_t$ of pairs $(\psi_v, \sigma_v)$ where $\psi_v = \gamma_1\circ\cdots\circ\gamma_t$ is a composition of $t$ affine contractions from Lemma 2, $\sigma_v = g^t\circ\sigma_0\circ\psi_v : \mathbb{D}(0,2) \to U_p$ is $\varepsilon$-regular, and $g^t(B) \subset \bigcup_v \sigma_v(\overline{\mathbb{D}(0,1)})$ with every kept disc meeting $g^t(B)$:
- Start with $\mathcal{V}_0 := \{(\mathrm{Id}, \sigma_0)\}$.
- When $t+1 \in E$: apply Lemma 2 to each $(\psi_v, \sigma_v) \in \mathcal{V}_t$ and keep only children meeting $g^{t+1}(B) \subset Q_{t+1}$. By Lemma 2(H4), $\#\mathcal{V}_{t+1} \le 16 B(g)\,\#\mathcal{V}_t = D\,\#\mathcal{V}_t$.
- On a neutral block $I_i = \{u_i+1, \dots, u_i+\ell_i\}$: for each $(\psi_v, \sigma_v) \in \mathcal{V}_{u_i}$, put $A_v := g^{u_i}(B) \cap \sigma_v(\overline{\mathbb{D}(0,1)}) \ne \varnothing$. For any $x \in A_v$, letting $x_0 := g^{-u_i}(x) \in B$, we have $T_x\sigma_v = Dg^{u_i}_{x_0}(T_{x_0}\sigma_0)$ (since $\psi_v$ is a complex-affine biholomorphism of $\mathbb{C}$), so $F_g^j(x, T_x\sigma_v) = F_g^{u_i+j}(x_0, T_{x_0}\sigma_0)$, and Lemma 3(2) yields $\sum_{j=0}^{q'-1}\Phi_g(F_g^j(x, T_x\sigma_v)) < q'\Theta$ for $1 \le q' \le \ell_i$. Applying the single-block estimate gives at most $400 D^{\ell_i} e^{\ell_i\Theta}$ descendants from $(\psi_v, \sigma_v)$, so $\#\mathcal{V}_{u_i+\ell_i} \le 400 D^{\ell_i} e^{\ell_i\Theta}\,\#\mathcal{V}_{u_i}$.

Setting $\Psi(B) := \{\psi_v : (\psi_v, \sigma_v) \in \mathcal{V}_N\}$:
1. $g^N(B) \subset \bigcup_{\psi\in\Psi(B)} g^N(\sigma_0(\psi(\overline{\mathbb{D}(0,1)})))$, and injectivity of $g^N$ gives (1).
2. For any $\psi = \gamma_1\circ\cdots\circ\gamma_N \in \Psi(B)$, any $0 \le j \le N$, and any $u \in \overline{\mathbb{D}(0,1)}$, writing $\alpha_{j,N} := \gamma_{j+1}\circ\cdots\circ\gamma_N$ (with $\alpha_{N,N} = \mathrm{Id}$), we have $\alpha_{j,N}(u) \in \mathbb{D}(0,2)$, $|\alpha_{j,N}'| \le 1$, and $g^j\circ\sigma_0\circ\psi = \sigma_{v_j}\circ\alpha_{j,N}$ for the ancestor $\sigma_{v_j} \in \mathcal{V}_j$. Thus $g^j(\sigma_0(\psi(u))) \in \sigma_{v_j}(\mathbb{D}(0,2)) \subset U_p$ and $\|(g^j\circ\sigma_0\circ\psi)'(u)\| = \|\sigma_{v_j}'(\alpha_{j,N}(u))\|\cdot|\alpha_{j,N}'| \le 0.2\varepsilon < 1$.
3. Multiplying the bounds across all $|E|$ selected times and $q \le N/M + 1$ neutral blocks gives $\#\Psi(B) \le 400^q D^N e^{(N-|E|)\Theta}$, whose logarithm is (3). $\square$

---

### Lemma 5 (Interval Entropy and Regular Small Partitions on $K$)

1. **(Interval entropy.)** Let $g:K\to K$ be a homeomorphism, $\mathcal{Q}$ a finite Borel partition of $K$, $\zeta$ a Borel probability measure on $K$, $m \ge 1$, and $E \subset \mathbb{N}$ a nonempty finite set that is a union of at most $q_E$ integer intervals. Put $\mathcal{Q}_g^E := \bigvee_{j\in E} g^{-j}\mathcal{Q}$, $\mathcal{Q}_g^m := \bigvee_{i=0}^{m-1} g^{-i}\mathcal{Q}$, and $\zeta^E := \frac{1}{|E|}\sum_{j\in E} g_*^j \zeta$. Then
   $$
   \frac{1}{|E|} H_\zeta(\mathcal{Q}_g^E) \le \frac{1}{m} H_{\zeta^E}(\mathcal{Q}_g^m) + \frac{2 m q_E}{|E|}\log \#\mathcal{Q}.
   $$
2. **(Regular small partition.)** For any Borel probability measure $\lambda$ on $K$ and any $\eta > 0$, there exists a finite Borel partition $\mathcal{Q}$ of $K$ with $\operatorname{mesh}(\mathcal{Q}) < \eta$ and $\lambda(\partial_K\mathcal{Q}) = 0$ (where $\partial_K\mathcal{Q} := \bigcup_{Q\in\mathcal{Q}} \partial_K Q$).

**Proof.**
(1) Write $E = \bigsqcup_{s=1}^{r} [u_s, v_s]$ with $r \le q_E$. For each $0 \le \ell < m$, let $S_\ell := \{j \in E : j \equiv \ell \pmod m \text{ and } [j, j+m-1] \subset E\}$. The blocks $\{[j, j+m-1] : j \in S_\ell\}$ are pairwise disjoint subsets of $E$. Within each interval $[u_s, v_s]$, at most $m-1$ indices at the left end and at most $m-1$ indices at the right end (or all indices if $v_s - u_s + 1 < m$) are left uncovered by $\bigsqcup_{j\in S_\ell}[j, j+m-1]$, so at most $2(m-1)r \le 2m q_E$ indices of $E$ are uncovered. By subadditivity of partition entropy,
$$
H_\zeta(\mathcal{Q}_g^E) \le \sum_{j\in S_\ell} H_\zeta(g^{-j}\mathcal{Q}_g^m) + 2mq_E\log\#\mathcal{Q} = \sum_{j\in S_\ell} H_{g_*^j\zeta}(\mathcal{Q}_g^m) + 2mq_E\log\#\mathcal{Q}.
$$
Since the sets $S_0, \dots, S_{m-1}$ are pairwise disjoint subsets of $E$ and $H_{g_*^j\zeta}(\mathcal{Q}_g^m) \ge 0$, summing over $0 \le \ell < m$, dividing by $m|E|$, and applying concavity of $\rho \mapsto H_\rho(\mathcal{Q}_g^m)$ yields the bound.

(2) For each $x \in K$, the concentric spheres $\{y \in K : d(x,y) = \rho\}$ ($0 < \rho < \eta/2$) are pairwise disjoint, so some $\rho_x \in (0, \eta/2)$ has $\lambda(\{y\in K : d(x,y) = \rho_x\}) = 0$. By compactness of $K$, extract a finite subcover $B_K(x_1, \rho_{x_1}), \dots, B_K(x_L, \rho_{x_L})$ and set $Q_j := B_K(x_j, \rho_{x_j}) \setminus \bigcup_{i<j} B_K(x_i, \rho_{x_i})$ (dropping empty sets). Then $\operatorname{diam}(Q_j) \le 2\rho_{x_j} < \eta$ and $\partial_K Q_j \subset \bigcup_{i=1}^L \{y\in K : d(x_i, y) = \rho_{x_i}\}$ has $\lambda$-measure $0$. $\square$

---

### Lemma 6 (Holomorphic Plaque Preparation and Cover Entropy)

Let $g = f^{\pm p}$, let $\nu \in \mathcal{M}_e(g)$ be hyperbolic of complex type $(1,1)$ (with $h_\nu(g) > 0$), and fix $\varepsilon \in (0, \varepsilon_*]$, $\iota > 0$, and a finite family $\mathscr{F} \subset C(\widehat K_{\mathbb{C}})$. Then there exist an injective $\varepsilon$-regular holomorphic map $\sigma_0:\mathbb{D}(0,2) \to U_p$, a compact set $F \subset K \cap \sigma_0(\overline{\mathbb{D}(0,1)})$, a Borel probability measure $\zeta$ supported on $F$, and constants $\rho > 0$ and $N_0 \ge 1$ such that for all $x \in F$ and all $N \ge N_0$:
1. $\left|\frac{1}{N}\sum_{j=0}^{N-1}\varphi\bigl(F_g^j(x, T_x\sigma_0)\bigr) - \int \varphi\,d\widehat\nu^u\right| < \iota$ for every $\varphi \in \mathscr{F}$;
2. for any finite Borel partition $\mathcal{B}$ of $F$ such that each nonempty atom $B \in \mathcal{B}$ is covered by $\{\sigma_0(\psi(\overline{\mathbb{D}(0,1)})) : \psi \in \Psi(B)\}$ where the finite family $\Psi(B)$ consists of affine maps of the closed unit disc into $\mathbb D(0,2)$ satisfying, for $0\le j\le N$ and $|u|\le 1$,
   $$
   g^j(\sigma_0(\psi(u)))\in U_p,\qquad \|(g^j\circ\sigma_0\circ\psi)'(u)\|\le 1,
   $$
   there is a constant $C(\rho)$ (depending only on $\rho$) such that
   $$
   h_\nu(g) - \iota \le \frac{1}{N} H_\zeta(\mathcal{B}) + \frac{1}{N}\sum_{B\in\mathcal{B}} \zeta(B)\log\#\Psi(B) + \frac{\log C(\rho)}{N}.
   $$

**Proof.**
Write $\tilde g=\tilde f^{\pm p}$ for the corresponding smooth diffeomorphism of $S^4$. It agrees with $g$ on $U_p$, and $\nu$ is carried by $K$. Use a measurable partition $\xi$ subordinate to local unstable plaques, with conditional probabilities $\nu_x^\xi$. Let $d^u$ denote intrinsic path distance on the full unstable leaf of $\tilde g$, in the metric of Lemma 1. Define
$$
B_N^u(x,\rho)=\{y\in \xi(x):d^u(\tilde g^j x,\tilde g^j y)<\rho\ \text{for }0\le j<N\}.
$$
The Ledrappier–Young conditional entropy formula along the full unstable manifold gives
$$
\lim_{\rho\downarrow0}\liminf_{N\to\infty}-N^{-1}\log \nu_x^\xi(B_N^u(x,\rho))=h_\nu(g)
\qquad\text{for }\nu\text{-a.e. }x
$$
(see [Burguet–Liao–Tong, (4.1)–(4.2) and Lemmas 4.2–4.3](https://arxiv.org/pdf/2611.34165v1#page=25)). Intersecting the leaf ball with $\xi(x)$ leaves its conditional mass unchanged.

Pick $\rho > 0$ and $L \ge 1$ so that the set $E := \{x \in K : \nu_x^\xi(B_N^u(x,\rho)) \le e^{-N(h_\nu(g)-\iota/2)} \;\forall N \ge L\}$ has $\nu(E) > 0$. Intersect $E$ with the full-$\nu$-measure set of Lyapunov-regular points and Birkhoff-generic points for $\mathscr{F}$ (with respect to $\widehat\nu^u$), and select an atom $\xi(x_*)$ on which this intersection has positive conditional measure $\nu_{x_*}^\xi$. On this atom the conditional probabilities agree almost everywhere. Restrict to that full conditional measure set. By Egorov's theorem and inner regularity, find a compact subset $F_0 \subset K \cap \xi(x_*)$ with $\nu_{x_*}^\xi(F_0) > 0$ on which the Birkhoff averages of all $\varphi \in \mathscr{F}$ converge uniformly to $\int\varphi\,d\widehat\nu^u$, and every $x \in F_0$ satisfies $\nu_{x_*}^\xi(B_N^u(x,\rho)) \le e^{-N(h_\nu(g)-\iota/2)}$ for all $N \ge L$.

Use local unstable plaques sufficiently small that their negative iterates stay in the holomorphic neighborhood of $K$. Indeed, local unstable plaques contract in backward time, and $K$ has positive distance from the complement of $U_p$. The maps $\tilde g$ and $g$ and their inverses agree near $K$, so the local unstable germs are those of the holomorphic map. They are complex-analytic curves (see [Bedford–Lyubich–Smillie, §2.6](https://arxiv.org/pdf/math/9205210v1#page=11)). Choose $y_0 \in \operatorname{supp}(\nu_{x_*}^\xi|_{F_0})$, where the support is taken in the second-countable intrinsic manifold topology of $W^u_{\mathrm{loc}}(x_*)$ (hence is nonempty), and choose an injective holomorphic chart $u:\mathbb{D}(0, r_0) \to W^u_{\mathrm{loc}}(x_*)$ with $u(0) = y_0$ and $u'(0) \ne 0$. Choose $\tau \in (0, r_0/2)$ so small that $\frac{1}{2}\|u'(0)\| \le \|u'(z)\| \le 2\|u'(0)\|$ on $\mathbb{D}(0, 2\tau)$ and $\tau\|u'(0)\| \le 0.05\varepsilon$. Then $\sigma_0(z) := u(\tau z)$ is an injective $\varepsilon$-regular holomorphic map with $\sigma_0(0) = y_0 \in K$, hence $\sigma_0(\mathbb{D}(0,2)) \subset U_p$, and $T_x\sigma_0 = E^u(x)$ for all $x \in F_0 \cap \sigma_0(\mathbb{D}(0,2))$. Set $F := F_0 \cap \sigma_0(\overline{\mathbb{D}(0,1)})$ (compact, with $\nu_{x_*}^\xi(F) > 0$ since $\sigma_0(\mathbb{D}(0,1))$ is an open neighborhood of $y_0$ in the intrinsic topology of $W^u_{\mathrm{loc}}(x_*)$) and $\zeta := \nu_{x_*}^\xi|_F / \nu_{x_*}^\xi(F)$. Choose $N_0 \ge L$ so that $\nu_{x_*}^\xi(F)^{-1} \le e^{N_0 \iota/2}$ and the uniform Birkhoff error is $< \iota$ for all $N \ge N_0$. Then (1) holds and $\zeta(B_N^u(x,\rho)) \le e^{-N(h_\nu(g)-\iota)}$ for all $x \in F$ and $N \ge N_0$.

For (2), cover $\overline{\mathbb{D}(0,1)}$ by $C(\rho) := (\lceil 2\sqrt{2}/\rho\rceil + 1)^2$ closed squares $S_1, \dots, S_{C(\rho)}$ of diameter $< \rho$. For each $\psi \in \Psi(B)$, each $S_t$, and any $x, y \in B \cap \sigma_0(\psi(S_t \cap \overline{\mathbb{D}(0,1)}))$, write $x = \sigma_0(\psi(u_1))$, $y = \sigma_0(\psi(u_2))$; the segment $[u_1,u_2]$ stays in $S_t\cap\overline{\mathbb D(0,1)}$ by convexity. Its image under $\sigma_0\circ\psi$ is an arc in the unstable plaque. By the $U_p$ condition each iterate of this arc up to time $N$ agrees with the corresponding $\tilde g$-iterate and lies in the Euclidean part of the metric. The derivative bound controls the full length. For $0\le j<N$,
$$
d^u(\tilde g^j x,\tilde g^j y)
\le \operatorname{length}\big((g^j\circ\sigma_0\circ\psi)([u_1,u_2])\big)
\le |u_1-u_2|<\rho .
$$
Thus $y\in B_N^u(x,\rho)$ since both endpoints belong to $\xi(x_*)$. Hence $\zeta(B) \le C(\rho)\,\#\Psi(B)\,e^{-N(h_\nu(g)-\iota)}$. Taking logarithms on positive-mass atoms of $\mathcal{B}$, multiplying by $\zeta(B)$, and summing yields (2). $\square$

---

### Lemma 7 (Selected-Time Empirical Limit and Backward Hyperbolic Support)

Let $g = f^{\pm p}$, $G := F_g$, $\Theta > 0$, and $N_n \to \infty$. Let $\widehat\zeta_n$ be Borel probabilities on $\widehat K_{\mathbb{C}}$ such that
$$
\widehat e_n := \frac{1}{N_n}\int \sum_{j=1}^{N_n} \delta_{G^j\widehat x}\,d\widehat\zeta_n(\widehat x) \rightharpoonup \widehat\eta.
$$
For each $M \ge 8$, define the finite measure
$$
\widehat\xi_n^M := \frac{1}{N_n}\int \sum_{j\in E_{N_n}^M(\widehat x)} \delta_{G^j\widehat x}\,d\widehat\zeta_n(\widehat x)
$$
(using threshold $\Theta$ in Lemma 3). Passing to a single diagonal subsequence, there exist finite measures $\widehat\xi^M$ on $\widehat K_{\mathbb{C}}$ with $\widehat\xi_n^M \rightharpoonup \widehat\xi^M$ for all $M \ge 8$ and $0 \le \widehat\xi^M \le \widehat\xi^{M+1} \le \widehat\eta$. Putting $\widehat\xi^\infty := \lim_{M\to\infty}\widehat\xi^M$ and $\beta := \widehat\xi^\infty(\widehat K_{\mathbb{C}}) \in [0,1]$, the measure $\widehat\xi^\infty$ is $G$-invariant, and if $\beta > 0$, the probability $\widehat\mu_1 := \beta^{-1}\widehat\xi^\infty$ satisfies
$$
\widehat\mu_1\!\left(\bigcup_{s\ge 0} G^{-s} H_\Theta(g)\right) = 1,
\qquad\text{where}\qquad
H_\Theta(g) := \left\{\widehat y \in \widehat K_{\mathbb{C}} : \sum_{j=1}^\ell \Phi_g(G^{-j}\widehat y) \ge \ell\Theta \;\;\forall \ell \ge 1\right\}.
$$

**Proof.**
Since $E_{N_n}^M \subset E_{N_n}^{M+1} \subset \{1,\dots,N_n\}$, we have $0 \le \widehat\xi_n^M \le \widehat\xi_n^{M+1} \le \widehat e_n$. Compactness of $\widehat K_{\mathbb{C}}$ and diagonal extraction over $M \ge 8$ produce $\widehat\xi^M$ with $\widehat\xi_n^M \rightharpoonup \widehat\xi^M$ and $0 \le \widehat\xi^M \le \widehat\xi^{M+1} \le \widehat\eta$; hence $\widehat\xi^M \nearrow \widehat\xi^\infty \le \widehat\eta$ in total variation.

For $G$-invariance, take any $\varphi \in C(\widehat K_{\mathbb{C}})$ with $\|\varphi\|_\infty \le 1$. By Lemma 3(1), $E_{N_n}^M(\widehat x)$ is a union of at most $N_n/M + 2$ intervals; telescoping $\varphi(G^{j+1}\widehat x) - \varphi(G^j\widehat x)$ on each interval yields
$$
\left|\int (\varphi\circ G - \varphi)\,d\widehat\xi_n^M\right| \le \frac{2}{N_n}\left(\frac{N_n}{M} + 2\right) = \frac{2}{M} + \frac{4}{N_n}.
$$
Letting $n \to \infty$ gives $|\int(\varphi\circ G - \varphi)\,d\widehat\xi^M| \le 2/M$, and letting $M \to \infty$ gives $\int(\varphi\circ G - \varphi)\,d\widehat\xi^\infty = 0$.

For the support property, define the compact sets $H_{\Theta,R}(g) := \{\widehat y \in \widehat K_{\mathbb{C}} : \sum_{j=1}^\ell \Phi_g(G^{-j}\widehat y) \ge \ell\Theta \text{ for } 1 \le \ell \le R\}$, so $H_{\Theta,R}(g) \downarrow H_\Theta(g)$ as $R \to \infty$. Fix $M \ge 8$ and $R \ge 1$. For any $j \in E_{N_n}^M(\widehat x)$ with $j \ge R$, Lemma 3(3) gives a record time $b \in [j, j+M-1]$ with $b \ge R$ and $G^b\widehat x \in H_{\Theta,R}(g)$, so $G^j\widehat x \in F_{M,R} := \bigcup_{s=0}^{M-1} G^{-s} H_{\Theta,R}(g)$ (a compact set). Hence $\widehat\xi_n^M(\widehat K_{\mathbb{C}} \setminus F_{M,R}) \le R/N_n \to 0$. Since $F_{M,R}$ is closed, $\widehat\xi^M(F_{M,R}) \ge \limsup_n \widehat\xi_n^M(F_{M,R}) = \widehat\xi^M(\widehat K_{\mathbb{C}})$. Because the union over $0 \le s \le M-1$ is finite and $G^{-s} H_{\Theta,R}(g) \downarrow G^{-s} H_\Theta(g)$ as $R \to \infty$, we get $\widehat\xi^M(\bigcup_{s=0}^{M-1} G^{-s} H_\Theta(g)) = \widehat\xi^M(\widehat K_{\mathbb{C}})$. Letting $M \to \infty$ yields $\widehat\xi^\infty(\bigcup_{s\ge 0} G^{-s} H_\Theta(g)) = \widehat\xi^\infty(\widehat K_{\mathbb{C}})$. $\square$

---

## 5. Proof of Theorem A (Holomorphic Entropic Continuity)

Assume $|a| \le 1$, $\nu_n \in \mathcal{M}_e(f)$, $\nu_n \rightharpoonup \mu$ on $K$, $h_{\nu_n}(f) \to h_\mu(f)$, and $h_\rho(f) > 0$ for $\tau_\mu$-a.e. $\rho$. Then $h_\mu(f) = \int h_\rho(f)\,d\tau_\mu(\rho) > 0$, so $h_{\nu_n}(f) > 0$ for all large $n$; by Section 1, both $\nu_n$ (for large $n$) and $\tau_\mu$-a.e. $\rho$ are hyperbolic of complex type $(1,1)$. Discard finitely many $n$ so every $\nu_n$ has complex type $(1,1)$.

We prove $\widehat\nu_n^u \rightharpoonup \widehat\mu^u$; note that Lemmas 1–7 apply equally to $g = f^{-p}$ without requiring $|\det Df^{-1}| \le 1$ (the condition $|a| \le 1$ is used only to deduce complex type $(1,1)$ from $h_\rho(f) > 0$, which holds symmetrically for $f^{-1}$ since $h_{\nu_n}(f^{-1}) = h_{\nu_n}(f) \to h_\mu(f) = h_\mu(f^{-1})$ and the unstable lift of $f^{-1}$ is the stable lift $\widehat\nu^s$ of $f$). Thus the exact same argument applied to $f^{-1}$ yields $\widehat\nu_n^s \rightharpoonup \widehat\mu^s$. Convergence of $S^+(\nu_n, f) = \int \Phi_f\,d\widehat\nu_n^u \to \int \Phi_f\,d\widehat\mu^u = S^+(\mu, f)$ and $S^+(\nu_n, f^{-1}) = \int \Phi_{f^{-1}}\,d\widehat\nu_n^s \to \int \Phi_{f^{-1}}\,d\widehat\mu^s = S^+(\mu, f^{-1})$ then follows immediately from the continuity of $\Phi_f, \Phi_{f^{-1}}$ on $\widehat K_{\mathbb{C}}$.

Let $\widehat\eta$ be an arbitrary weak-$*$ subsequential limit of $(\widehat\nu_n^u)$ on $\widehat K_{\mathbb{C}}$, and pass to a subsequence along which $\widehat\nu_n^u \rightharpoonup \widehat\eta$. Then $\widehat\eta$ is $F_f$-invariant with $\pi_*\widehat\eta = \mu$. We prove $\widehat\eta = \widehat\mu^u$.

Fix an arbitrary $\delta \in (0, 1)$.
1. Since $h_\rho(f) > 0$ for $\tau_\mu$-a.e. $\rho$, choose $t > 0$ with $\tau_\mu(\{\rho \in \mathcal{M}_e(f) : h_\rho(f) \le t\}) < \delta/6$.
2. Choose $\vartheta \in (0, \min(h_\mu(f), t\delta/6))$.
3. By Lemma 2, choose an integer $p\ge1$ so large that, for $D=16B(f^p)$,
   $$
   \frac{\log D}{p}<\frac{t\delta}{6}.
   $$

Put $g := f^p$, $G := F_g = F_f^p$, and $\Theta := p\vartheta > 0$. For each $n$, pick an ergodic $g$-component $\nu_n^{(p)}$ of $\nu_n$. By cyclic decomposition (if $q \mid p$ is the minimal period with $f_*^q\nu_n^{(p)} = \nu_n^{(p)}$, each component repeats $p/q$ times),
$$
\nu_n = \frac{1}{p}\sum_{j=0}^{p-1} f_*^j \nu_n^{(p)}, \qquad
\widehat\nu_n^u = \frac{1}{p}\sum_{j=0}^{p-1} (F_f^j)_* \widehat\nu_n^{u,(p)}, \qquad
h_{\nu_n^{(p)}}(g) = p h_{\nu_n}(f) \longrightarrow p h_\mu(f),
$$
and $\nu_n^{(p)}$ has complex type $(1,1)$ (with the same Oseledets splitting as $\nu_n$). Passing to a further subsequence, $\nu_n^{(p)} \rightharpoonup \mu^{(p)}$ on $K$ and $\widehat\nu_n^{u,(p)} \rightharpoonup \widehat\eta^{(p)}$ on $\widehat K_{\mathbb{C}}$, where $\mu^{(p)}$ is $g$-invariant, $\widehat\eta^{(p)}$ is $G$-invariant, $\pi_*\widehat\eta^{(p)} = \mu^{(p)}$, and
$$
\mu = \frac{1}{p}\sum_{j=0}^{p-1} f_*^j \mu^{(p)}, \qquad
\widehat\eta = \frac{1}{p}\sum_{j=0}^{p-1} (F_f^j)_* \widehat\eta^{(p)}, \qquad
h_{\mu^{(p)}}(g) = p h_\mu(f).
$$
(For the last equality, note $h_{f_*^j\mu^{(p)}}(g) = h_{\mu^{(p)}}(g)$ by isomorphism, so entropy affinity gives $h_{\mu^{(p)}}(g) = h_\mu(g) = p h_\mu(f)$.)

Fix $\varepsilon \in (0, \varepsilon_*]$ for $(p,g)$. By Lemma 5(2), choose a finite Borel partition $\mathcal{Q}$ of $K$ with $\operatorname{mesh}(\mathcal{Q}) < 0.01\varepsilon$ and $\mu^{(p)}(\partial_K\mathcal{Q}) = 0$. Since $g|_K$ is a homeomorphism and $\mu^{(p)}$ is $g$-invariant, $\mu^{(p)}(\bigcup_{j\in\mathbb{Z}} g^{-j}\partial_K\mathcal{Q}) = 0$.

Let $(\varphi_j)_{j\ge 1}$ be a countable dense subset of the unit ball of $C(\widehat K_{\mathbb{C}})$, set $\mathscr{F}_n := \{\varphi_1, \dots, \varphi_n\}$, and pick $\iota_n \downarrow 0$. For each $n$, apply Lemma 6 to $(g, \nu_n^{(p)}, \varepsilon, \iota_n, \mathscr{F}_n)$ to obtain an injective $\varepsilon$-regular holomorphic map $\sigma_{0,n}:\mathbb{D}(0,2) \to U_p$, compact $F_n \subset K \cap \sigma_{0,n}(\overline{\mathbb{D}(0,1)})$, probability $\zeta_n$ on $F_n$, $\rho_n > 0$, and $N_{0,n} \ge 1$. Choose $N_n \ge \max(2n, N_{0,n})$ such that $\frac{\log C(\rho_n)}{N_n} < \iota_n$ (note $N_n$ is independent of $M$). Lift $\zeta_n$ to $\widehat\zeta_n$ on $\widehat K_{\mathbb{C}}$ via $x \mapsto (x, T_x\sigma_{0,n})$, and set $\widehat e_n := \frac{1}{N_n}\int\sum_{j=1}^{N_n}\delta_{G^j\widehat x}\,d\widehat\zeta_n(\widehat x)$. By Lemma 6(1), for every fixed $j$ and every $n \ge j$,
$$
\left|\int \varphi_j\,d\widehat e_n - \int \varphi_j\,d\widehat\nu_n^{u,(p)}\right| \le \iota_n + \frac{2}{N_n} \longrightarrow 0,
$$
so $\widehat e_n \rightharpoonup \widehat\eta^{(p)}$. Apply Lemma 7 (passing to a diagonal subsequence) to obtain $\widehat\xi_n^M \rightharpoonup \widehat\xi^M \nearrow \widehat\xi^\infty \le \widehat\eta^{(p)}$ for all $M \ge 8$. Put $\beta := \widehat\xi^\infty(\widehat K_{\mathbb{C}})$, $\beta_n^M := \widehat\xi_n^M(\widehat K_{\mathbb{C}})$, $\beta^M := \widehat\xi^M(\widehat K_{\mathbb{C}})$, $\xi_n^M := \pi_*\widehat\xi_n^M$, and $\xi^M := \pi_*\widehat\xi^M$.

Fix $M \ge 8$ and $m \ge 1$. For every $n \ge M$, we have $N_n \ge 2M$. Let $\mathcal{E}_n^M$ be the finite partition of $F_n$ according to the selected-time set $E = E_{N_n}^M(x, T_x\sigma_{0,n})$, and define
$$
\mathcal{A}_n^M := \bigl\{C \cap Q : C \in \mathcal{E}_n^M,\; Q \in \mathcal{Q}_g^{E(C)},\; C \cap Q \ne \varnothing\bigr\}.
$$
By Lemma 3(4), $H_{\zeta_n}(\mathcal{E}_n^M) \le \log\#\mathcal{E}_n^M \le N_n\kappa_M$. For each nonempty atom $B \in \mathcal{A}_n^M$, Lemma 4 (using $\operatorname{mesh}(\mathcal{Q}) < 0.01\varepsilon$) yields a cover $\Psi(B)$ satisfying the hypotheses of Lemma 6(2) with
$$
\log\#\Psi(B) \le (N_n - |E(B)|)\Theta + N_n\log D + \frac{\log 400}{M}N_n + \log 400.
$$
By the entropy chain rule $H_{\zeta_n}(\mathcal{A}_n^M) = H_{\zeta_n}(\mathcal{E}_n^M) + H_{\zeta_n}(\mathcal{A}_n^M \mid \mathcal{E}_n^M)$ and Lemma 6(2), averaging over $B \in \mathcal{A}_n^M$ gives
$$
p h_{\nu_n}(f) \le \frac{1}{N_n} H_{\zeta_n}(\mathcal{A}_n^M \mid \mathcal{E}_n^M) + (1 - \beta_n^M)\Theta + \log D + \kappa_M + \frac{\log 400}{M} + \frac{\log 400}{N_n} + 2\iota_n.
$$
For each $C \in \mathcal{E}_n^M$ with $p_C := \zeta_n(C) > 0$, put $\zeta_{n,C} := \zeta_n|_C / p_C$ and $E = E(C)$. When $E \ne \varnothing$, Lemma 3(1) gives $q_E \le N_n/M + 2$, so Lemma 5(1) gives
$$
H_{\zeta_{n,C}}(\mathcal{Q}_g^E) \le \frac{|E|}{m} H_{\zeta_{n,C}^E}(\mathcal{Q}_g^m) + 2m\!\left(\frac{N_n}{M} + 2\right)\log\#\mathcal{Q}
$$
(and trivially when $E = \varnothing$, since the left-hand side is $0$). Since $\sum_C p_C \frac{|E(C)|}{N_n} = \beta_n^M$ and $\sum_C p_C \frac{|E(C)|}{N_n}\zeta_{n,C}^{E(C)} = \xi_n^M$, concavity of $\rho \mapsto H_\rho(\mathcal{Q}_g^m)$ yields
$$
\frac{1}{N_n} H_{\zeta_n}(\mathcal{A}_n^M \mid \mathcal{E}_n^M) \le \frac{\beta_n^M}{m} H_{\xi_n^M/\beta_n^M}(\mathcal{Q}_g^m) + \frac{2m}{M}\log\#\mathcal{Q} + \frac{4m}{N_n}\log\#\mathcal{Q}
$$
(with the first term understood as $0$ when $\beta_n^M = 0$).

Take the limit as $n \to \infty$: if $\beta^M > 0$, then $\xi_n^M/\beta_n^M \rightharpoonup \xi^M/\beta^M$, and since $\xi^M \le \mu^{(p)}$ gives $(\xi^M/\beta^M)(\partial_K\mathcal{Q}_g^m) = 0$, the entropy converges to $H_{\xi^M/\beta^M}(\mathcal{Q}_g^m)$; if $\beta^M = 0$, then $\beta_n^M H_{\xi_n^M/\beta_n^M}(\mathcal{Q}_g^m) \le \beta_n^M m\log\#\mathcal{Q} \to 0$. Thus
$$
p h_\mu(f) \le \frac{\beta^M}{m} H_{\xi^M/\beta^M}(\mathcal{Q}_g^m) + (1 - \beta^M)\Theta + \log D + \kappa_M + \frac{2m\log\#\mathcal{Q} + \log 400}{M}.
$$
Let $M \to \infty$ (with fixed $m$): writing $\widehat\xi^\infty = \beta\widehat\mu_1^{(p)}$ and $\mu_1^{(p)} := \pi_*\widehat\mu_1^{(p)}$ when $\beta > 0$, we have $\xi^M/\beta^M \to \mu_1^{(p)}$ in total variation, so $H_{\xi^M/\beta^M}(\mathcal{Q}_g^m) \to H_{\mu_1^{(p)}}(\mathcal{Q}_g^m)$. Since $\kappa_M \to 0$,
$$
p h_\mu(f) \le \frac{\beta}{m} H_{\mu_1^{(p)}}(\mathcal{Q}_g^m) + (1 - \beta)\Theta + \log D.
$$
Letting $m \to \infty$ (using $G$-invariance of $\widehat\mu_1^{(p)}$, hence $g$-invariance of $\mu_1^{(p)}$, and $\frac{1}{m}H_{\mu_1^{(p)}}(\mathcal{Q}_g^m) \to h_{\mu_1^{(p)}}(g, \mathcal{Q}) \le h_{\mu_1^{(p)}}(g)$) gives
$$
p h_\mu(f) \le \beta h_{\mu_1^{(p)}}(g) + (1 - \beta)p\vartheta + \log D,
$$
with the $\beta$-term equal to $0$ when $\beta = 0$.

*Identification of $\widehat\mu_1^{(p)}$ as the unstable lift.* Suppose $\beta > 0$. Since $\beta\mu_1^{(p)} \le \mu^{(p)} \le p\mu$, $\mu_1^{(p)}$-a.e. $x \in K$ is Oseledets-regular for $g$ of complex type $(1,1)$ with $\lambda^-(x,g) < 0 < \lambda^+(x,g)$ and complex-line splitting $T_x\mathbb{C}^2 = E^s_x \oplus E^u_x$. By Lemma 7, for $\widehat\mu_1^{(p)}$-a.e. $\widehat x = (x, E)$, there exists $s \ge 0$ with $\widehat y := G^s\widehat x = (g^s x, Dg^s_x E) \in H_\Theta(g)$. Because $E_s := Dg^s_x E$ is a **complex line**, conformality yields for every $\ell \ge 1$:
$$
\|Dg^{-\ell}_{g^s x}|_{E_s}\| = \|Dg^\ell_{g^{s-\ell}x}|_{Dg^{-\ell}_{g^s x}E_s}\|^{-1} = \exp\!\left(-\tfrac{1}{2}\sum_{j=1}^\ell \Phi_g(G^{-j}\widehat y)\right) \le e^{-\ell\Theta/2}.
$$
Writing $E = \mathrm{span}_{\mathbb{C}}(v_s + v_u)$ with $v_s \in E^s_x$, $v_u \in E^u_x$, if $v_s \ne 0$ then $\limsup_{\ell\to\infty}\frac{1}{\ell}\log\|Dg^{-\ell}_{g^s x}|_{E_s}\| \ge -\lambda^-(x,g) > 0$, contradicting $\le -\Theta/2 < 0$. Hence $v_s = 0$ and $E = E^u_x$ $\widehat\mu_1^{(p)}$-a.e., so $\widehat\mu_1^{(p)} = (\mu_1^{(p)})^u$.

*Total variation bound.* Let $\tau^{(p)}$ be the $g$-ergodic decomposition probability of $\mu^{(p)}$, and let $\sigma_0^{(p)}$ be the $g$-ergodic decomposition finite measure (of total mass $1 - \beta$) of $\mu^{(p)} - \beta\mu_1^{(p)}$. Here and below a zero-weight term denotes the zero measure or zero entropy contribution, even when the normalized measure is undefined. Then $\sigma_0^{(p)} \le \tau^{(p)}$ and entropy affinity yields
$$
p h_\mu(f) = h_{\mu^{(p)}}(g) = \beta h_{\mu_1^{(p)}}(g) + \int h_\rho(g)\,d\sigma_0^{(p)}(\rho).
$$
Comparing with the upper bound above and recalling $\vartheta < t\delta/6$ and $(\log D)/p < t\delta/6$ gives
$$
\frac{1}{p}\int h_\rho(g)\,d\sigma_0^{(p)}(\rho) \le (1-\beta)\vartheta + \frac{\log D}{p} < \frac{t\delta}{3}.
$$
Splitting $\sigma_0^{(p)}$ at $h_\rho(g) = pt$ gives
$$
1 - \beta = \sigma_0^{(p)}(\mathcal{M}_e(g)) \le \tau^{(p)}(\{h_\rho(g) \le pt\}) + \frac{1}{pt}\int h_\rho(g)\,d\sigma_0^{(p)}(\rho) < \tau^{(p)}(\{h_\rho(g) \le pt\}) + \frac{\delta}{3}.
$$
Under the cyclic-averaging map $\mathscr{A}_p(\rho) := \frac{1}{p}\sum_{j=0}^{p-1} f_*^j\rho : \mathcal{M}_e(g) \to \mathcal{M}_e(f)$, we have $(\mathscr{A}_p)_*\tau^{(p)} = \tau_\mu$ (since $\mu = \frac{1}{p}\sum_{j=0}^{p-1}f_*^j\mu^{(p)}$ and each $\mathscr{A}_p(\rho)$ is $f$-ergodic) and $h_{\mathscr{A}_p(\rho)}(f) = \frac{1}{p}h_\rho(g)$. Hence
$$
\tau^{(p)}(\{h_\rho(g) \le pt\}) = \tau_\mu(\{h_\eta(f) \le t\}) < \frac{\delta}{6},
$$
so $1 - \beta < \delta/2$ (in particular $\beta > 1/2 > 0$).

Set $\mu_1 := \frac{1}{p}\sum_{j=0}^{p-1} f_*^j \mu_1^{(p)} \in \mathcal{M}(f)$. Then $\beta\mu_1 \le \mu$, and by $F_f$-equivariance of $E^u$, $\frac{1}{p}\sum_{j=0}^{p-1}(F_f^j)_*(\mu_1^{(p)})^u = \widehat\mu_1^u$. Averaging $\beta(\mu_1^{(p)})^u \le \widehat\eta^{(p)}$ gives $\beta\widehat\mu_1^u \le \widehat\eta$, while $\beta\mu_1 \le \mu$ implies $\beta\widehat\mu_1^u \le \widehat\mu^u$. Both $\widehat\eta - \beta\widehat\mu_1^u$ and $\widehat\mu^u - \beta\widehat\mu_1^u$ are non-negative measures of mass $1 - \beta$, so
$$
\|\widehat\eta - \widehat\mu^u\|_{\mathrm{TV}} \le 2(1 - \beta) < \delta.
$$
Since $\delta \in (0,1)$ was arbitrary, $\widehat\eta = \widehat\mu^u$. As $\widehat K_{\mathbb{C}}$ is compact, the entire sequence converges: $\widehat\nu_n^u \rightharpoonup \widehat\mu^u$. $\square$

---

## 6. Proof of Theorem B (SPR, Local LDP, and Entropy Gap)

Work in the normal form of Section 1 with $|a|\le 1$ and let $\tilde f\in\operatorname{Diff}^\infty(S^4)$ be the extension of Lemma 1 with its Euclidean metric near $K$. We identify $K$ with its image under the coordinate change. All statements about the extension and its classes use these coordinates. In the inverse reduction we take the inverse of the constructed extension to return to the original time direction. Time reversal interchanges stable and unstable spaces, preserves the homoclinic relation and periods, and interchanges the two Pesin block bounds. Hence it preserves SPR for the same potential. Section 1 gives equality in law for each individual sum in either direction. For process statements such as the ASIP, apply BCS in the original time direction once SPR has been obtained.

For any real-valued $\beta_0$-Hölder function $h:\mathbb{C}^2 \to \mathbb{R}$, setting $\beta := \min(\beta_0, 1) \in (0,1]$ makes $d_{S^4}^\beta$ a metric on $S^4$, and the truncated McShane–Whitney extension
$$
\tilde h(z) := \min\!\left(\max_K h,\; \inf_{w\in K}\bigl(h(w) + L_h\, d_{S^4}(z, w)^\beta\bigr)\right)
$$
(where $L_h$ is the $\beta$-Hölder seminorm of $h|_K$ with respect to $d_{S^4}$) is a bounded $\beta$-Hölder function on $S^4$ satisfying $\tilde h|_K = h|_K$. By BCS Example 11.3, $\tilde h$ is $\beta$-quasi-Hölder on any Borel homoclinic class with $\|\tilde h\|_\beta' \le \|\tilde h\|_\beta$.

### Proof of (1) and (2)

Let $\phi:\mathbb{C}^2 \to \mathbb{R}$ be a Hölder continuous potential admitting a unique equilibrium state $\mu_\phi \in \mathcal{M}(f)$ with $h_{\mu_\phi}(f) > 0$. (In part (1), $\phi = 0$, and by Bedford–Lyubich–Smillie (1993) $\mu_0 = \mu$ is unique, ergodic, Bernoulli, and has $h_\mu(f) = \log d > 0$. Note also that if $\sup_K \phi < P_f(\phi)$, then $h_{\mu_\phi}(f) = P_f(\phi) - \int\phi\,d\mu_\phi \ge P_f(\phi) - \sup_K\phi > 0$; in particular, since $P_f(\phi) \ge h_\mu(f) + \int\phi\,d\mu \ge \log d + \min_K\phi$, this holds whenever $\max_K\phi - \min_K\phi < \log d$.)

By Section 1, $\mu_\phi$ is ergodic and hyperbolic of complex type $(1,1)$, with $\lambda^+(\mu_\phi) \ge \frac{1}{2}h_{\mu_\phi}(f) > 0 > -\frac{1}{2}h_{\mu_\phi}(f) \ge \lambda^-(\mu_\phi)$. By BCS Proposition 2.8(3), $\mu_\phi$ is carried by a unique Borel homoclinic class $X_\phi = \operatorname{HC}_{\tilde f}(q_\phi)$ for some hyperbolic periodic point $q_\phi \in S^4$. Since $\mu_\phi(K) = 1$, Katok's closing lemma produces hyperbolic periodic points homoclinically related to $\mu_\phi$ arbitrarily close to $\operatorname{supp}(\mu_\phi) \subset K$ whose orbits remain in $V$ forever, hence lie in $\bigcap_{n\in\mathbb{Z}}\tilde f^n(V) = K$; thus we may take $q_\phi \in K$. Lemma 1 then gives $X_\phi\subset K$.

Let $\tilde\phi:S^4\to\mathbb{R}$ be the bounded Hölder McShane–Whitney extension of $\phi|_K$. By Lemma 1(4), every $\tilde f$-invariant probability measure $\nu$ supported on $X_\phi$ satisfies $\nu(K) = 1$, so $P(\tilde f, \nu, \tilde\phi) = P(f, \nu, \phi) \le P_f(\phi)$. Since $\mu_\phi(X_\phi) = 1$, we have $P_{\mathrm{Bor}}(\tilde f|_{X_\phi}, \tilde\phi) = P_f(\phi)$.

We verify generalized (EH) and generalized (EC) (BCS Remark 3.5) for $(\tilde f|_{X_\phi}, \tilde\phi)$ (and, when $\phi = 0$, also for $(\tilde f|_K, 0)$, where $h_{\mathrm{Bor}}(\tilde f|_K) = \log d$):
Let $\nu_n \in \mathcal{M}_e(\tilde f|_{X_\phi})$ (or $\mathcal{M}_e(\tilde f|_K)$ when $\phi = 0$) satisfy $\nu_n \rightharpoonup \nu$ weak-$*$ on $S^4$ and $P(\tilde f, \nu_n, \tilde\phi) \to P_f(\phi)$. By Lemma 1(4), $\nu_n(K) = 1$ for all $n$, hence $\nu(K) = 1$. Since $\tilde f \in \operatorname{Diff}^\infty(S^4)$, Newhouse's upper semicontinuity theorem (1989) gives $h_\nu(f) \ge \limsup_{n\to\infty} h_{\nu_n}(f)$, and continuity of $\tilde\phi$ gives $\int \tilde\phi\,d\nu_n \to \int \tilde\phi\,d\nu$. Hence
$$
P(f, \nu, \phi) = h_\nu(f) + \int \phi\,d\nu \ge \limsup_{n\to\infty} P(\tilde f, \nu_n, \tilde\phi) = P_f(\phi).
$$
By uniqueness of $\mu_\phi$, we obtain $\nu = \mu_\phi$ and equality throughout, so $\lim_{n\to\infty} h_{\nu_n}(f) = h_{\mu_\phi}(f) > 0$.
- **Generalized (EH):** Since $\lambda^+(\mu_\phi) \ge \frac{1}{2}h_{\mu_\phi}(f) > \chi_\phi := \frac{1}{4}h_{\mu_\phi}(f) > 0 > -\chi_\phi > -\frac{1}{2}h_{\mu_\phi}(f) \ge \lambda^-(\mu_\phi)$, the real Lyapunov exponents of $\mu_\phi$ satisfy $\lambda^2 > \chi_\phi > -\chi_\phi > \lambda^3$ $\mu_\phi$-a.e. (with constant index $i(\mu_\phi) = 2$).
- **Generalized (EC):** Since $\nu_n \rightharpoonup \mu_\phi$, $h_{\nu_n}(f) \to h_{\mu_\phi}(f)$, and $\tau_{\mu_\phi} = \delta_{\mu_\phi}$ has $h_{\mu_\phi}(f) > 0$, Theorem A applies and yields $\lim_{n\to\infty} S^+(\nu_n, \tilde f) = \lim_{n\to\infty} S^+(\nu_n, f) = S^+(\mu_\phi, f) = S^+(\mu_\phi, \tilde f)$ (and likewise for $\tilde f^{-1}$).

#### From convergence of the lifts to SPR

[BCS Theorem 3.1 and Remark 3.5](https://arxiv.org/pdf/2501.07455v1#page=21) give SPR from these conditions. For clarity we verify the pressure version here using both lift convergences in Theorem A. This also applies in part (3), where the limit need not be ergodic.

Let $Y$ be the class under consideration, or $K$ for $\phi=0$. Suppose every weak limit of pressure-maximizing sequences of ergodic probabilities on $Y$ has exponents $\lambda^-<-\chi<0<\chi<\lambda^+$ almost everywhere, and both lifts converge along every such convergent sequence. In both applications the measures sufficiently near the pressure supremum have positive entropy, hence have these two lifts. In parts (1)–(2) this follows from the preceding convergence by compactness, with $\chi=\chi_\phi$.

For $N\ge1$ use the continuous functions on $\widehat K_{\mathbb C}$
$$
u_N^\pm(x,E)=\left(\chi+N^{-1}\log\|Df^{\pm N}_x|_E\|\right)_+,
\qquad
J_N(\nu)=\int u_N^+\,d\widehat\nu^s+\int u_N^-\,d\widehat\nu^u ,
$$
where $v_+=\max(v,0)$. By submultiplicativity and convexity of the positive part, $u_{2N}^\pm\le (u_N^\pm+u_N^\pm\circ F_f^{\pm N})/2$. Invariance gives $J_{2N}(\nu)\le J_N(\nu)$. At every limiting measure $\nu$ as above, $J_N(\nu)\to0$ by Oseledets and bounded convergence. The functions are bounded uniformly in $N$ by the one-step derivative bounds on $K$.

Given $\delta>0$, there is a fixed dyadic $N$ such that $J_N<\delta$ for all ergodic measures on $Y$ sufficiently close in free energy to the supremum. Otherwise take a sequence $\nu_m$ with free energies approaching that supremum and $J_{2^m}(\nu_m)\ge\delta$. Pass to a weakly convergent subsequence. For each fixed $j$ the dyadic inequality gives $J_{2^j}(\nu_m)\ge\delta$ eventually. Convergence of both lifts transfers this inequality to the limit for every $j$, a contradiction.

Fix $0<\chi'<\chi$. Apply the maximal ergodic inequality to $u_N^+$ under $F_f^N$ on the stable lift and $u_N^-$ under $F_f^{-N}$ on the unstable lift. For a nonnegative function $u$ the probability that any forward average exceeds $a>0$ is at most $\int u/a$ (also [BCS Lemma 2.18](https://arxiv.org/pdf/2501.07455v1#page=17) applied to $-u$). Thus outside a set of $\nu$-mass at most $J_N(\nu)/(\chi-\chi')$, both families of averages are at most $\chi-\chi'$. Summing the logarithmic bounds over $k$ blocks gives, for every $k\ge1$,
$$
\max\left(\|D f^{kN}_x|_{E^s(x)}\|,\ \|D f^{-kN}_x|_{E^u(x)}\|\right)
\le e^{-\chi'kN}.
$$
These points belong to the Pliss set $P_N(\chi')$ of [BCS (2.6)](https://arxiv.org/pdf/2501.07455v1#page=19) for $\tilde f$. For each $\epsilon>0$, Proposition 2.21 there bounds the mass outside a single $(\chi',\epsilon)$-Pesin block by a constant depending only on $\tilde f,\chi',\epsilon$ times the mass outside $P_N(\chi')$. Choose $\delta$ first so this bound is less than $1/2$, then choose the common $N$ and pressure threshold above. This is SPR in BCS Definition 1.12. In particular $X_\phi$ is SPR for $\tilde\phi$, and both $X$ and $K$ are SPR at zero potential.

By [BCS Theorem G](https://arxiv.org/pdf/2501.07455v1#page=9) (via Addendum 10.7, choosing coding parameter $\chi_c < \chi'$), $\mu_\phi$ is the unique equilibrium state of $\tilde\phi$ on $X_\phi$ and is isomorphic to a Bernoulli scheme times a cyclic permutation of $p_\phi = \operatorname{per}(X_\phi)$ points. When $\phi = 0$, $\mu$ is Bernoulli (hence mixing), so $p_0 = 1$ (if $p_0 > 1$, $\mu$ would have a nontrivial cyclic factor and fail to be mixing).

#### The variance and the coding

Let $g$ be a centered real-valued Hölder observable, $\beta=\min(\beta_g,1)$ and $\tilde g$ its bounded extension as above. The processes defined by $(f,g)$ on $K$ and by $(\tilde f,\tilde g)$ have identical laws under $\mu_\phi$. Apply BCS Theorem G(2) and [§11.15](https://arxiv.org/pdf/2501.07455v1#page=65), with Theorem 11.13, Corollary 11.14 and Theorem 11.19. These give existence of the asymptotic variance, the CLT and the ASIP. When $\phi=0$, the coding is SPR for zero potential, so the error rate in [BCS Theorem B.18](https://arxiv.org/pdf/2501.07455v1#page=89) transfers by equality of laws as in [§12.7](https://arxiv.org/pdf/2501.07455v1#page=70). For general $\phi$ we use Theorem G(2) without specifying an ASIP rate. Theorem B.18 explicitly assumes an SPR shift, whereas the coding below is obtained for the lifted potential. For the local deviation estimate, §B.6 requires only an irreducible shift of finite Gurevich entropy and an SPR potential.

Theorem 11.13(5), applied via Theorem G(2), gives
$$
\sigma_g^2=0
\iff \tilde g=u-u\circ\tilde f\quad\mu_\phi\text{-a.e. for a Borel }u
\iff S_{\operatorname{per}(q)}(g)(q)=0\quad\text{for all hyperbolic periodic }q\in X_\phi.
$$
All such periodic points lie in $K$ by Lemma 1. Changing the sign of the transfer function and restricting to $K$ gives the convention of the question. Conversely, a measurable transfer on $K$ has a Borel version modulo $\mu_\phi$ which can be extended by zero.

Suppose now $g$ is not a measurable coboundary. Set
$$
A=\|\tilde g\|_\beta',\qquad M_g=\sup_{X_\phi}|\tilde g|,\qquad \psi=\tilde g/A .
$$
Here the primed norm is that of the restriction to $X_\phi$ (BCS Definition 11.2). Each lift agrees with the observable above that class, so $0<M_g\le A$. By Theorem 11.13(4) we may take $M_\beta>0$ independent of $g$ with $\sigma_\psi=\sigma_g/A\le M_\beta$.

Take the irreducible coding $\pi:\Sigma\to S^4$ from [BCS Theorem 10.5 and Addendum 10.7](https://arxiv.org/pdf/2501.07455v1#page=54). By property $(\Sigma 3)$, every ergodic probability on the shift projects with equal entropy to a measure carried by $X_\phi$. The variational principle therefore bounds the Gurevich entropy by $\log d$. Here is how the pressure conclusion of Addendum 10.7 applies. Use a coding parameter $0<\chi_c<\chi'<\chi_\phi$. Every ergodic measure on $X_\phi$ with free energy above some $P_0<P_f(\phi)$ has entropy $>h_{\mu_\phi}(f)/2$ by the convergence shown above. Hence it is $\chi_c$-hyperbolic by Section 1 and lifts by $(\Sigma 4)$. Together with $(\Sigma 3)$ this gives equality of the pressures for $\tilde\phi$ and $\widehat\phi=\tilde\phi\circ\pi$ and an ergodic equilibrium lift $\widehat\mu$ of $\mu_\phi$.

For the SPR assertion on the shift, use $(\Sigma 6)$ and [BCS Definition 8.5(a)](https://arxiv.org/pdf/2501.07455v1#page=43). For the prescribed tolerance, choose a $(\chi_c,\epsilon)$-Pesin block charged uniformly by ergodic measures of sufficiently high free energy on $X_\phi$. Its inverse image lies in a finite union of cylinders modulo every invariant shift measure. Thus every ergodic shift measure of sufficiently high free energy gives this finite union uniformly positive mass, by projection. Since $\widehat\phi$ is Hölder, [BCS Proposition 7.13](https://arxiv.org/pdf/2501.07455v1#page=41) gives SPR for $\widehat\phi$.

BCS Lemma 12.1 provides a Hölder $\widehat\psi$ agreeing with $\psi\circ\pi$ on $\pi^{-1}X_\phi$, with exponent and norm bound independent of the normalized observable. Put $\widehat g=A\widehat\psi$. For every $n$, the sums of $\widehat g$ under $\widehat\mu$ have the same distribution as $S_n(g)$ under $\mu_\phi$. In particular $\Lambda_g(t)=\Lambda_{\widehat\psi}(At)$ and $c(s)=I_{\widehat\psi}(s/A)$.

#### Local pressure and curvature

Use [BCS Lemma B.15, its proof and Remark B.16](https://arxiv.org/pdf/2501.07455v1#page=88) for the SPR Hölder potential $\widehat\phi$ on this irreducible shift. This result allows arbitrary period. After the above scaling there are constants $\varepsilon,c_1>0$ independent of $g$ for fixed system, potential and exponent, with the following properties.

- $\Lambda_g$ is finite, convex and non-negative on $\mathbb R$. On $|t|<\varepsilon/A$ the limsup is a limit and $\Lambda_g$ is real-analytic and strictly convex, with $\Lambda_g(0)=\Lambda_g'(0)=0$, $\Lambda_g''(0)=\sigma_g^2$. In this interval it equals the difference of the shift pressures for $\widehat\phi+t\widehat g$ and $\widehat\phi$.
- Its convex conjugate $c$ is non-negative, with $c(0)=c'(0)=0$ and $c''(0)=1/\sigma_g^2$. For $|s|<R:=c_1\sigma_g^4/A^3$ it is smooth and
  $$
  \frac{1}{2\sigma_g^2}\le c''(s)\le\frac{2}{\sigma_g^2}.
  $$
  Indeed, the radius for the normalized observable is $c_1\sigma_\psi^4$ and rescaling the argument multiplies this radius by $A$.

To justify the pressure formula on $X_\phi$ also for $\phi\ne0$, let $\delta_P=P_f(\phi)-P_0>0$. Write $P_X(t)=P_{\mathrm{Bor}}(\tilde f|_{X_\phi},\tilde\phi+t\tilde g)$, the supremum of free energy over invariant probabilities carried by the class. By entropy affinity one may use ergodic probabilities. For $|t|<\delta_P/(2M_g)$,
$$
P_0+|t|M_g<P_f(\phi)-|t|M_g\le P_X(t).
$$
Every ergodic measure with perturbed free energy above the left side has unperturbed free energy $>P_0$ and lifts, preserving entropy and both integrals. This gives $P_X(t)\le P_{\mathrm{Bor}}(\Sigma,\widehat\phi+t\widehat g)$. The reverse inequality follows by projection using $(\Sigma 3)$. Thus $\Lambda_g(t)=P_X(t)-P_X(0)$ for $|t|<\varepsilon_0$, where
$$
\varepsilon_0=\min\left(\frac{\varepsilon}{A},\frac{\delta_P}{2M_g}\right).
$$
For $\phi=0$ take $\varepsilon\le\delta_P/2$ by decreasing it if necessary, so that $|t|<\varepsilon/A$ suffices in that case as well.

Let $b=\min(\varepsilon,\delta_P/2)$, so $b/A\le\varepsilon_0$. Choose
$$
c_1'=\min\left(\frac{c_1}{3},\frac{b}{4M_\beta^2}\right),\qquad
c_0=c_1'\sigma_g^4/A^3 .
$$
For $|s|<2c_0$ the curvature bounds hold since $2c_0<R$, and
$$
|c'(s)|\le 2|s|/\sigma_g^2<4c_0/\sigma_g^2
=4c_1'\sigma_\psi^2/A\le b/A .
$$
By convex duality for the finite convex function $\Lambda_g$, $t=c'(s)$ satisfies $\Lambda_g'(t)=s$ and $c(s)=st-\Lambda_g(t)$. Differentiating gives $\Lambda_g''(t)c''(s)=1$. The analytic inverse function theorem applied to $\Lambda_g'$ now gives real analyticity of $t$ and $c$ in $s$. Taylor expansion at zero gives $c(s)=s^2/(2\sigma_g^2)+o(s^2)$. If $c$ vanished elsewhere, convexity and non-negativity would force an interval of zeros through zero, contrary to the curvature bound.

#### The strict tail

The local lower bound in [BCS Theorem 11.15](https://arxiv.org/pdf/2501.07455v1#page=59) uses an infimum over the local interval. Here is the precise argument using only the log-moment estimates just obtained. Put $Z_n=S_n(g)/n$ and $\Lambda_n(t)=n^{-1}\log\int e^{ntZ_n}\,d\mu_\phi$.

For a closed set $F$ and any $a<\inf_F c$, each $x\in F\cap[-M_g,M_g]$ admits a real $t$ with $tx-\Lambda_g(t)>a$. Choose a neighborhood $V_x$ of $x$ with $\inf_{y\in V_x}ty-\Lambda_g(t)>a$. Exponential Markov bounds and the definition by limsup give
$$
\limsup_n n^{-1}\log\mu_\phi(Z_n\in V_x)\le\Lambda_g(t)-\inf_{y\in V_x}ty<-a .
$$
A finite subcover suffices since $|Z_n|\le M_g$ almost surely. Letting $a$ approach $\inf_F c$ proves the closed-set upper bound, also when this infimum is infinite.

Fix $|s|<2c_0$, $t=c'(s)$ and $\rho>0$. Under the probability
$$
d\nu_{n,t}=\exp\{n(tZ_n-\Lambda_n(t))\}\,d\mu_\phi,
$$
the two events $\pm(Z_n-s)\ge\rho$ have exponentially small probabilities. Indeed for small enough $u>0$ we have $|t\pm u|<\varepsilon_0$ and the respective upper exponential bounds are
$$
\Lambda_g(t\pm u)-\Lambda_g(t)\mp us-u\rho<0,
$$
by differentiability and $\Lambda_g'(t)=s$. Undoing the tilt on $|Z_n-s|<\rho$ gives
$$
\liminf_n n^{-1}\log\mu_\phi(|Z_n-s|<\rho)\ge -c(s)-|t|\rho.
$$
Thus for an open set $G$ we have the lower bound with $-\inf_{G\cap(-2c_0,2c_0)}c$ by shrinking $\rho$ at each $s\in G\cap(-2c_0,2c_0)$. If $G$ meets $[-c_0,c_0]$, this is $-\inf_G c$. Indeed the curvature bounds give $c(s)\le c_0^2/\sigma_g^2$ on $[-c_0,c_0]$ and $c(\pm 2c_0)\ge c_0^2/\sigma_g^2$. Convexity gives the latter lower bound everywhere outside $(-2c_0,2c_0)$.

Finally, for $0<\epsilon<c_0$, $c$ is continuous at $\epsilon$ and increasing to its right. Apply the lower bound to $(\epsilon,c_0)$ and the upper bound to $[\epsilon,\infty)$. Both infima equal $c(\epsilon)$, so
$$
-c(\epsilon)\le\liminf_n n^{-1}\log\mu_\phi(Z_n>\epsilon)
\le\limsup_n n^{-1}\log\mu_\phi(Z_n\ge\epsilon)\le-c(\epsilon).
$$
Since $\{Z_n>\epsilon\}\subseteq\{Z_n\ge\epsilon\}$, both limits exist and equal $-c(\epsilon)$. Applying this to $-g$, whose rate at $s$ is $c(-s)$, gives the lower tail.

### Proof of (3) (Entropy Gap $h_1(f) < \log d$)

Define $h_1(f) := \sup\{h_\nu(f) : \nu \in \mathcal{M}_e(f),\; \nu(X) = 0\}$ (with $\sup\varnothing := 0$). We prove $h_1(f) < \log d$.

Suppose for contradiction that there exists a sequence $\nu_n \in \mathcal{M}_e(f)$ with $\nu_n(X) = 0$ and $h_{\nu_n}(f) \to \log d$. Since $K$ is compact, passing to a subsequence, $\nu_n \rightharpoonup \nu$ for some $\nu \in \mathcal{M}(f)$ on $K$. By Newhouse's upper semicontinuity theorem on $S^4$, $h_\nu(f) \ge \limsup_n h_{\nu_n}(f) = \log d$. By uniqueness of the MME $\mu$, we get $\nu = \mu$.

Since $K$ is SPR for $\tilde f$ (part (1)), BCS Definitions 1.4 and 1.12 give $\chi_0>0$. Choose $\varepsilon_1\in(0,\chi_0/100)$ sufficiently small for BCS Theorem 2.2 at this exponent. Then there are a Borel $(\chi_0, \varepsilon_1)$-Pesin block $\Lambda \subset S^4$ (with uniform constant $K_P > 0$ in BCS (1.4)), a threshold $h_0 < \log d$, and $\tau > 0$ such that every $\rho \in \mathcal{M}_e(\tilde f|_K)$ with $h_\rho(\tilde f) > h_0$ satisfies $\rho(\Lambda) > \tau$. Set $\Lambda^* := \overline{\Lambda \cap \{x \in K : \dim E^s(x) = \dim E^u(x) = 2\}} \subset K$. To see that $\Lambda^*$ is a compact $(\chi_0, \varepsilon_1)$-Pesin block with constant dimensions $(2,2)$, let $y_m \in \Lambda \cap \{x \in K : \dim E^s = \dim E^u = 2\}$ converge to $y \in \Lambda^*$. By compactness of $\mathfrak{G}(2, S^4)$ and diagonal extraction over $n \in \mathbb{Z}$, passing to a subsequence yields $D\tilde f$-invariant $2$-planes $F^s(\tilde f^n(y)), F^u(\tilde f^n(y)) \subset T_{\tilde f^n(y)}S^4$ satisfying BCS (1.4) with the same constant $K_P$ by continuity of $D\tilde f^{\pm k}$. If $v \in F^s(\tilde f^n(y)) \cap F^u(\tilde f^n(y))$, then for every $k \ge 0$,
$$
\|v\| = \|D\tilde f^{-k}(D\tilde f^k v)\| \le K_P e^{-\chi_0 k + \varepsilon_1|n+k|}\|D\tilde f^k v\| \le K_P^2 e^{-(2\chi_0 - \varepsilon_1)k + 2\varepsilon_1|n|}\|v\| \xrightarrow[k\to\infty]{} 0
$$
(since $\varepsilon_1 < \chi_0/100 < 2\chi_0$), so $v = 0$ and $T_{\tilde f^n(y)}S^4 = F^s(\tilde f^n(y)) \oplus F^u(\tilde f^n(y))$; moreover, since $\varepsilon_1 < \chi_0$, $F^s(\tilde f^n(y)) = \{v : \sup_{k\ge 0}\|D\tilde f^k v\| < \infty\}$ and $F^u(\tilde f^n(y)) = \{v : \sup_{k\ge 0}\|D\tilde f^{-k} v\| < \infty\}$ are uniquely determined (independent of the approximating sequence). Hence $\Lambda^*$ is a compact $(\chi_0, \varepsilon_1)$-Pesin block of constant dimensions $(2,2)$. For all large $n$, $h_{\nu_n}(f) > h_0$ and $\nu_n$ is hyperbolic of complex type $(1,1)$ on $K$, so $\nu_n(\Lambda^*) > \tau$ and $\nu_n(\operatorname{NUH}'(\tilde f)) = 1$. Passing to the weak-$*$ limit also gives $\mu(\Lambda^*) \ge \tau > 0$.

By uniform Pesin stable/unstable manifold theory on the compact $(\chi_0, \varepsilon_1)$-Pesin block $\Lambda^*$, there exists $\delta_0 > 0$ such that for any two points $x, y \in \Lambda^* \cap \operatorname{NUH}'(\tilde f)$ with $d_{S^4}(x, y) < \delta_0$, we have both $W^u_{\mathrm{loc}}(x) \pitchfork W^s_{\mathrm{loc}}(y) \ne \varnothing$ and $W^s_{\mathrm{loc}}(x) \pitchfork W^u_{\mathrm{loc}}(y) \ne \varnothing$, hence $x \sim y$. Let $S := \operatorname{supp}(\mu|_{\Lambda^*\cap X})$ (a nonempty compact subset of $\Lambda^*$, since $\mu(\Lambda^*\cap X) = \mu(\Lambda^*) \ge \tau > 0$). For every $z \in S$, we have $\mu(B(z, \delta_0/2) \cap \Lambda^* \cap X) > 0$, so we may pick a point $x_z \in B(z, \delta_0/2) \cap \Lambda^* \cap X$; note $B(z, \delta_0/2) \subset B(x_z, \delta_0)$. By compactness of $S$, choose finitely many points $x_1, \dots, x_L \in \Lambda^* \cap X$ such that $S \subset \bigcup_{j=1}^L B(x_j, \delta_0)$. Set $F := \Lambda^* \setminus \bigcup_{j=1}^L B(x_j, \delta_0)$. Then $F$ is closed, and since $\mu(X) = 1$ and $S^4$ is second-countable, $\mu(F) = \mu(\Lambda^* \cap X \setminus \bigcup_{j=1}^L B(x_j, \delta_0)) \le \mu(\Lambda^* \cap X \setminus S) = 0$.

By weak-$*$ convergence $\nu_n \rightharpoonup \mu$ and closedness of $F$, $\limsup_{n\to\infty} \nu_n(F) \le \mu(F) = 0$. Therefore, for all sufficiently large $n$,
$$
\nu_n\!\left(\Lambda^* \cap \bigcup_{j=1}^L B(x_j, \delta_0)\right) = \nu_n(\Lambda^*) - \nu_n(F) > \tau - \frac{\tau}{2} = \frac{\tau}{2} > 0.
$$
Fix such an $n$. There exists $j \in \{1, \dots, L\}$ with $\nu_n(\Lambda^* \cap B(x_j, \delta_0) \cap \operatorname{NUH}'(\tilde f)) = \nu_n(\Lambda^* \cap B(x_j, \delta_0)) > 0$. Every point $y \in \Lambda^* \cap B(x_j, \delta_0) \cap \operatorname{NUH}'(\tilde f)$ satisfies $d_{S^4}(x_j, y) < \delta_0$ and $x_j \in \Lambda^* \cap X \subset \Lambda^* \cap \operatorname{NUH}'(\tilde f)$, hence $y \sim x_j \sim q_0$, so $y \in X$. Thus $\nu_n(X) > 0$. By ergodicity of $\nu_n$ and $\tilde f$-invariance of $X$, $\nu_n(X) = 1$, contradicting $\nu_n(X) = 0$. Therefore $h_1(f) < \log d$.

Finally, let $\phi:\mathbb{C}^2 \to \mathbb{R}$ be any Hölder continuous potential with $\max_K \phi - \min_K \phi < \log d - h_1(f)$. Note
$$
P_f(\phi) \ge P(f, \mu, \phi) = \log d + \int \phi\,d\mu \ge \log d + \min_K \phi.
$$
For every $\nu \in \mathcal{M}_e(f)$ with $\nu(X) = 0$, we have
$$
P(f, \nu, \phi) \le h_1(f) + \max_K \phi < \log d + \min_K \phi \le P_f(\phi).
$$
Put $\gamma_\phi := \log d - (\max_K \phi - \min_K \phi) > h_1(f) \ge 0$. Since $K$ is compact and $\tilde f \in \operatorname{Diff}^\infty(S^4)$ has upper semicontinuous entropy, $P_f(\phi)$ is attained on $K$, and by ergodic decomposition every maximizing ergodic measure $\rho$ satisfies $\rho(X) = 1$ (so $P_{\mathrm{Bor}}(\tilde f|_X, \tilde\phi) = P_f(\phi)$). Moreover, if $\nu_n \in \mathcal{M}_e(\tilde f|_X)$ satisfies $P(\tilde f, \nu_n, \tilde\phi) \to P_f(\phi)$ and $\nu_n \rightharpoonup \nu$ on $S^4$, then $\nu(K) = 1$ (Lemma 1(4)) and Newhouse upper semicontinuity gives $P(f, \nu, \phi) = P_f(\phi)$ and $h_{\nu_n}(f) \to h_\nu(f)$. For $\tau_\nu$-almost every ergodic component $\rho$ of $\nu$ we have $P(f, \rho, \phi) = P_f(\phi)$, hence $h_\rho(f) = P_f(\phi) - \int\phi\,d\rho \ge (\log d + \min_K\phi) - \max_K\phi = \gamma_\phi > 0$. By Section 1, $\lambda^+(\rho) \ge \frac{1}{2}\gamma_\phi > \frac{1}{4}\gamma_\phi > 0 > -\frac{1}{4}\gamma_\phi > -\frac{1}{2}\gamma_\phi \ge \lambda^-(\rho)$ for $\tau_\nu$-a.e. $\rho$ (generalized (EH) with $\chi = \frac{1}{4}\gamma_\phi$ and $i(\nu) = 2$), and Theorem A gives $S^+(\nu_n, f) \to S^+(\nu, f)$ (generalized (EC)). The same sequence argument gives both lift convergences, and the free-energy bound gives positive entropy for all sufficiently near-maximizing measures on $X$. By the SPR argument above with $\chi=\gamma_\phi/4$ and BCS Theorem G (with $p = \operatorname{per}(X) = 1$), $\tilde\phi$ is SPR on $X$ and admits a unique equilibrium state $\mu_\phi$ on $X$. Since no ergodic measure with $\nu(X) = 0$ attains $P_f(\phi)$, $\mu_\phi$ is the unique equilibrium state of $(f, \phi)$ on all of $\mathbb{C}^2$, has $h_{\mu_\phi}(f) \ge \gamma_\phi > h_1(f) \ge 0$, is Bernoulli, exponentially mixing for Hölder observables, and satisfies all conclusions of part (2). $\square$

---

## 7. Proof of Proposition C (Sharpness Counterexample)

Fix $0 < |a| < 1$, let $\alpha := (\sqrt{5}-1)/2$, $\lambda_1 := e^{2\pi i\alpha}$, $\lambda_2 := a e^{-2\pi i\alpha}$, $c := \lambda_1 + \lambda_2$, and set $f(x,y) := (x^2 + cx - ay,\, x)$. Then $f$ is a quadratic complex Hénon map ($d = 2$) with constant Jacobian $\det Df = a$, fixed point $(0,0)$, and eigenvalues $\lambda_1, \lambda_2$ at $(0,0)$ (since $\lambda^2 - c\lambda + a = (\lambda - \lambda_1)(\lambda - \lambda_2)$).

**Step 1. Linearization and the invariant circle.** For an integer $q\ge 1$, let $p$ be a nearest integer to $q\alpha$. Write $\|q\alpha\|=|q\alpha-p|$. Since $\alpha^2+\alpha=1$ and $\alpha$ is irrational,
$$
1\le |p^2+pq-q^2|=|p-q\alpha|\,|p+q+q\alpha|.
$$
The second factor is at most $(2\alpha+1)q+1/2=\sqrt{5}\,q+1/2<3q$. Thus
$$
\|q\alpha\|\ge\frac{1}{\sqrt{5}\,q+1/2}\ge\frac{1}{3q},
\qquad |e^{2\pi i q\alpha}-1|=2\sin(\pi\|q\alpha\|)\ge 4\|q\alpha\|\ge \frac{4}{3q}.
$$
Checking all multi-indices $(m_1, m_2) \in \mathbb{Z}_{\ge 0}^2$ with $m_1 + m_2 \ge 2$:
- $|\lambda_1^{m_1}\lambda_2^{m_2} - \lambda_1| = |a^{m_2} e^{2\pi i(m_1-m_2-1)\alpha} - 1|$ is $\ge 1 - |a|$ if $m_2 \ge 1$, and $\ge \frac{4}{3(m_1-1)}$ if $m_2 = 0$;
- $|\lambda_1^{m_1}\lambda_2^{m_2} - \lambda_2| = |a|\cdot|a^{m_2-1} e^{2\pi i(m_1-m_2+1)\alpha} - 1|$ is $\ge 1 - |a|$ if $m_2 = 0$, $\ge |a|(1 - |a|)$ if $m_2 \ge 2$, and $\ge \frac{4|a|}{3m_1}$ if $m_2 = 1$.

In particular, all these divisors are at least $b/(m_1+m_2)$ for $b=|a|(1-|a|)>0$. The eigenvalues are distinct. The minimum divisor over degrees $2$ through $N$ is at least $b/N$, so the Brjuno sum with $p_j=2^j$ is bounded above by $\sum_{j\ge0}2^{-j}\log(2^{j+1}/b)<\infty$. Pöschel’s several-variable linearization theorem applies (see [Raissy, Definition 1.1, Remark 1.4 and Theorem 1.6 with $s=n=2$](https://arxiv.org/pdf/0710.3650v3#page=2)). The invariant manifold in that theorem has the full ambient dimension, hence contains a neighborhood of the fixed point. In linearizing coordinates, $L(z,w)=(\lambda_1 z,\lambda_2 w)$ preserves every sufficiently small bidisc in the forward direction. Shrinking the chart, we have a biholomorphism $H:U\to\mathbb D(0,r_0)^2$ with $H(0,0)=0$ and $f\circ H^{-1}=H^{-1}\circ L$ there.

Fix $0<r<r_0$. Keep the **closed bidisc of radius $r$** and choose the **circle of radius $r/2$** in the linearizing coordinates. Set
$$
\begin{aligned}
\Delta &:= H^{-1}\bigl(\overline{\mathbb D(0,r)}\times\overline{\mathbb D(0,r)}\bigr),\\
\Gamma &:= H^{-1}\bigl(\{(z,0):|z|=r/2\}\bigr),\\
\gamma(\theta)&:=H^{-1}\bigl((r/2)e^{2\pi i\theta},0\bigr),\qquad \theta\in\mathbb T=\mathbb R/\mathbb Z .
\end{aligned}
$$
Since $|\lambda_1|=1$ and $|\lambda_2|=|a|<1$, we have $f(\Delta)\subseteq\Delta$ and $f\circ\gamma=\gamma\circ R_\alpha$, where $R_\alpha(\theta)=\theta+\alpha\bmod 1$. Thus $f(\Gamma)=\Gamma$ and $\Gamma\subset K$, as both forward and backward orbits on the circle are bounded. The real-analytic embedding $\gamma$ conjugates $f|_\Gamma$ to an irrational rotation. Hence $\mu_\Gamma:=\gamma_*\mathrm{Leb}_{\mathbb T}$ is the unique invariant probability carried by $\Gamma$ and $h_{\mu_\Gamma}(f)=0$.

**Step 2. A globally Lipschitz potential.** Both coordinates on $H(\Gamma)$ have modulus strictly less than $r$. Since $H$ is a homeomorphism on a neighborhood of $\Delta$, this puts $\Gamma$ in $\operatorname{int}\Delta$. The disjoint compact sets $\Gamma$ and $\partial\Delta$ have positive Euclidean distance
$$
\eta:=\operatorname{dist}(\Gamma,\partial\Delta)>0.
$$
The gap $r/2$ is measured in the chart. To compare distances, put $L_H=\max_{y\in\Delta}\|DH_y\|$. For $z_0\in\Gamma$ and $x\notin\operatorname{int}\Delta$, let $y$ be the first point of $\partial\Delta$ on the segment from $z_0$ to $x$. The part up to $y$ lies in $\Delta$, even if $\Delta$ is nonconvex. Since at least one coordinate of $H(y)$ has modulus $r$, integration along this part gives
$$
 r/2\le \|H(y)-H(z_0)\|\le L_H\|y-z_0\|\le L_H\|x-z_0\|.
$$
Taking $x$ on the boundary gives $\eta\ge r/(2L_H)>0$. For $x\notin\Delta$, the same first intersection gives $\|x-z_0\|\ge\|y-z_0\|\ge\eta$, so $\operatorname{dist}(x,\Gamma)\ge\eta$.

Set $C=(\log 2+1)/\eta$ and $\phi(x)=-C\operatorname{dist}(x,\Gamma)$ on $\mathbb C^2$. This function is $C$-Lipschitz. The free energy $P(f,\nu,\phi):=h_\nu(f)+\int\phi\,d\nu$ equals $0$ at $\nu=\mu_\Gamma$. For any other ergodic invariant probability $\nu$, the inclusion $\Delta\subseteq f^{-1}\Delta$ and invariance imply equality modulo $\nu$, so $\nu(\Delta)\in\{0,1\}$.

- If $\nu(\Delta)=1$, invariance gives $\int |w|^2\,d(H_*\nu)=|a|^2\int |w|^2\,d(H_*\nu)$. Thus $w=0$ almost everywhere and the dynamics reduces to an isometry of the closed $z$-disc. Hence $h_\nu(f)=0$. Since $\nu\ne\mu_\Gamma$, uniqueness on $\Gamma$ gives $\nu(\Gamma)<1$. The integral of the distance to $\Gamma$ is strictly positive, so $P(f,\nu,\phi)<0$.
- If $\nu(\Delta)=0$, the exterior distance bound and $h_\nu(f)\le\log 2$ give
  $$
  P(f,\nu,\phi)\le\log 2-C\eta=-1.
  $$

Entropy is affine under ergodic decomposition and $\phi$ is bounded on $K$. It follows that $\mu_\Gamma$ is the unique equilibrium state.

**Step 3. A centered Hölder observable that is not a measurable coboundary.** The radius change leaves the map in angular coordinates equal to $R_\alpha$. We work there first and write $S_n^R$ for its Birkhoff sums.

Let $\varphi=(1+\sqrt5)/2$. Define the Fibonacci convergents by $p_1=p_2=1$, $q_1=1$, $q_2=2$ and the same two-term recurrence $a_{k+1}=a_k+a_{k-1}$ for both sequences. By induction and the Fibonacci formula,
$$
 q_k\alpha-p_k=(-1)^k\varphi^{-(k+1)},\qquad
 q_k=\frac{\varphi^{k+1}-(-\varphi)^{-(k+1)}}{\sqrt5}.
$$
In particular $p_k$ is a nearest integer and for $k\ge5$
$$
 q_k\|q_k\alpha\|=\frac{1-(-\varphi^{-2})^{k+1}}{\sqrt5}\in(0.445,0.450).
$$
Indeed $\varphi>8/5$ bounds the correction in the numerator by $(5/8)^{12}$, and $2.236<\sqrt5<2.237$. The geometric sum of the $q_k$-th Fourier mode has normalized amplitude
$$
 D_k:=\frac{1}{q_k}\left|\frac{\sin(\pi q_k^2\alpha)}{\sin(\pi q_k\alpha)}\right|
 =\frac{\sin(\pi q_k\|q_k\alpha\|)}{q_k\sin(\pi\|q_k\alpha\|)}
 \ge\frac{\sin(0.45\pi)}{0.45\pi}>0.69 .
$$
Here $\sin x\le x$ for $x\ge0$ and $\sin x/x$ decreases on $(0,\pi)$. The last inequality follows from $\sin(0.45\pi)=\cos(\pi/20)\ge 1-(\pi/20)^2/2$ and $\pi<22/7$. Also $D_k\to\sqrt5\sin(\pi/\sqrt5)/\pi\approx0.70200$.

Fix $0<\beta<1$. Choose $n_j=q_{k_j}$ with $k_1\ge 5$ and $n_{j+1}\ge(20n_j)^{1/\min(\beta,1-\beta)}$. For both $b=\beta$ and $b=1-\beta$ this gives $n_{j+1}^b\ge20n_j^b$. Define
$$
 g_0(\theta)=\sum_{j\ge1}n_j^{-\beta}\cos(2\pi n_j\theta).
$$
The series converges absolutely and uniformly, so $g_0$ is continuous and has integral zero. For $h=d_{\mathbb T}(\theta_1,\theta_2)>0$, geometric summation gives
$$
 |g_0(\theta_1)-g_0(\theta_2)|
 \le 2\pi h\sum_{n_j\le h^{-1}}n_j^{1-\beta}+2\sum_{n_j>h^{-1}}n_j^{-\beta}
 \le \frac{20}{19}(2\pi+2)h^\beta .
$$
The parametrization $\gamma$ is a smooth embedding of a compact circle with nonvanishing derivative. It is locally bi-Lipschitz, and compactness and injectivity give a positive lower distance bound for pairs separated by any fixed positive angular distance. Thus $g_0\circ\gamma^{-1}$ is $\beta$-Hölder on $\Gamma$. Extend it by McShane–Whitney for the metric $|x-y|^\beta$ and clip to $[\min g_0,\max g_0]$. The resulting bounded $\beta$-Hölder observable $g$ on $\mathbb C^2$ has $\int g\,d\mu_\Gamma=0$ and $S_n(g)\circ\gamma=S_n^R(g_0)$.

At time $n_j$, the $i=j$ summand in $S_{n_j}^R(g_0)$ is
$$
 n_j^{-\beta}\frac{\sin(\pi n_j^2\alpha)}{\sin(\pi n_j\alpha)}
 \cos\big(2\pi n_j\theta+\pi n_j(n_j-1)\alpha\big).
$$
The set $E_j$ where the absolute cosine is at least $1/2$ has Lebesgue measure $2/3$. On $E_j$ the displayed summand has magnitude at least $(69/200)n_j^{1-\beta}$ by the bound for $D_{k_j}$.

For $i<j$, the geometric sum of the unweighted $n_i$-th mode is bounded by $2/|e^{2\pi i n_i\alpha}-1|\le 3n_i/2$ by Step 1. For $i>j$ it is bounded by $n_j$. Thus the combined magnitudes of the other summands are at most
$$
 \frac32\sum_{i<j}n_i^{1-\beta}+n_j\sum_{i>j}n_i^{-\beta}
 \le\left(\frac{3}{38}+\frac{1}{19}\right)n_j^{1-\beta}.
$$
It follows that
$$
 \inf_{\theta\in E_j}|S_{n_j}^R(g_0)(\theta)|\ \ge\
 \left(\frac{69}{200}-\frac{3}{38}-\frac1{19}\right)n_j^{1-\beta}
 =\frac{811}{3800}n_j^{1-\beta}\ \longrightarrow\ \infty .
$$
A measurable coboundary $g=u\circ f-u$ would have uniformly tight sums. Indeed, for every $M>0$ and $n\ge1$, invariance gives
$$
 \mu_\Gamma(|S_n(g)|>2M)\le \mu_\Gamma(|u\circ f^n|>M)+\mu_\Gamma(|u|>M)=2\mu_\Gamma(|u|>M).
$$
For a finite a.e. transfer the right side tends to zero as $M\to\infty$. For each fixed $M$ the left side is at least $2/3$ along all sufficiently large $n_j$, a contradiction.

Finally, unique ergodicity of $R_\alpha$ gives $S_n^R(g_0)/n\to0$ **uniformly**. For each fixed $\varepsilon>0$ the event $S_n(g)/n>\varepsilon$ is empty on $\Gamma$ for all sufficiently large $n$. With $\log 0=-\infty$ this gives
$$
 \lim_{n\to\infty}\frac1n\log\mu_\Gamma\{S_n(g)/n>\varepsilon\}=-\infty .
$$
This rules out a finite strictly convex rate on a neighborhood of zero. $\square$

---

## 8. Reproducible checks and records

[verify_constants.py](verify_constants.py) checks selected constants in Lemmas 2 and 4 and a degree-six filtration example. It counts closed cells meeting the unit disc on the grid of side $1/16$. It checks the relative Taylor bound with exact fractions for $1\le L_g\le256$ and samples the area identity and the count by last red depth. Its quadtree test uses two fixed and ten seeded polynomial derivative pairs. It samples $3Q$ on a $5\times5$ grid, checks distances to the whole square for detected failures, and stops at side $1/32$. The terminal-square count includes squares stopped at that cutoff. It does not certify the full distortion inequality on each square.

For Proposition C, the script compares the two radii in the unit bidisc, tests the separation estimate in four diagonal linear charts, checks the golden-mean factorization in $\mathbb Z[\alpha]$ for $1\le q\le4999$, and uses rational bounds for the Binet correction, the amplitude lower bound and the coefficient $811/3800$. It also samples the Dirichlet amplitudes at 16 Fibonacci denominators. Section 7 proves the separation for the actual linearizing chart and the inequalities for arbitrary denominators.

Run from the directory containing this file with Python 3 and NumPy and with assertions enabled.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_constants.py
```

Output with Python 3.10.19 and NumPy 2.2.6

```text
[PASS] Chart gap / r: radius r -> 0, radius r/2 -> 1/2.
[PASS] Golden-mean factorization and bound for 1 <= q <= 4999; lacunary lower coefficient 811/3800 > 1/5.
[PASS] Lemmas 2 and 4: 864 grid cells; Taylor bound 1/65536 (L=1..256); sampled area and neutral-block bounds.
[PASS] All 12 adversarial quadtree cases passed (max_leaves=4096, max bad/bound=0.032120).
[PASS] Sample k=2 filtration; min n|e^(2pi i n alpha)-1| (1..4999)=1.86406, Dirichlet limit=0.70200 (last convergent=0.70200).
```

The [record index](SESSION.md) distinguishes the original published excerpts from the revision checks. These finite tests cannot certify the proof.

---

## 9. References

Items 1–9 are the sources listed in the original submission. The main external inputs to Sections 4–7 are identified with section or theorem numbers below.

1. P. Berger et al., [*Hénon maps: a list of open problems*](https://armj.math.stonybrook.edu/html-articles/Files-2015-2024/23-70/index.html), *Arnold Math. J.* **10** (2024), 585–620. See §9.2, Problem 6, for the local tail question.
2. F. Bianchi and T.-C. Dinh, [*Every complex Hénon map is exponentially mixing of all orders and satisfies the CLT*](https://arxiv.org/abs/2301.13535v2), *Forum Math. Sigma* **12** (2024), e4.
3. M. Vergamini and H. Wu, [*Mixing and CLT for Hénon–Sibony maps: plurisubharmonic observables*](https://arxiv.org/abs/2407.15418v3).
4. J. Buzzi, S. Crovisier and O. Sarig (BCS), [*Strong positive recurrence and exponential mixing for diffeomorphisms*](https://arxiv.org/pdf/2501.07455v1). See Theorem G, §2, Remark 3.5, Proposition 7.13, Definition 8.5, Theorem 10.5, Addendum 10.7, §§11.4–11.7, 11.15, 12.6–12.7 and Appendix B.6–B.7.
5. F. Bianchi and Y. M. He, [*A thermodynamic path metric for complex Hénon maps*](https://arxiv.org/abs/2606.29363v1).
6. J. Buzzi, [*Chaos on surfaces and beyond: a new notion of dynamical hyperbolicity*](https://arxiv.org/abs/2606.30939v1).
7. H. de Thélin, T.-C. Dinh and L. Kaufmann, [*Quantitative Dynamics of complex Hénon maps*](https://arxiv.org/abs/2609.36105v1).
8. C. Luo and D. Yang, [*Strong positive recurrence for potential and exponential mixing of equilibrium states of surface diffeomorphisms*](https://arxiv.org/abs/2602.04275v1).
9. D. Burguet, G. Liao and Y. Tong, [*Entropic continuity of Lyapunov exponents in arbitrary dimension*](https://arxiv.org/pdf/2611.34165v1). See §§3–5 for record times, the entropy comparison, and the averaging of lifts. Equations (4.1)–(4.2) specify the intrinsic unstable distance and conditional entropy formula.
10. J. Raissy, [*Linearization of holomorphic germs with quasi-Brjuno fixed points*](https://arxiv.org/pdf/0710.3650v3#page=2), Definition 1.1, Remark 1.4 and Theorem 1.6 with $s=n=2$.
11. E. Bedford, M. Lyubich and J. Smillie, [*Polynomial diffeomorphisms of $\mathbb C^2$, IV. The measure of maximal entropy and laminar currents*](https://arxiv.org/pdf/math/9205210v1), especially §2.6 on complex Pesin manifolds, [Theorem 3.1 on uniqueness](https://arxiv.org/pdf/math/9205210v1#page=13) and [Corollary 4.8 on the Bernoulli property](https://arxiv.org/pdf/math/9205210v1#page=22).

Other standard results used include Friedland–Milnor normal form, Ruelle's entropy inequality, Oseledets' theorem, Newhouse's upper semicontinuity theorem, Pesin theory and Katok closing, the Ledrappier–Young entropy formula, and Hirsch's isotopy extension theorem.
