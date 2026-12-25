# Local Large-Deviation Principle for Equilibrium States of Complex Hénon Maps (PC-010246)

## Summary of Results

This document solves Problem 6 of Section 9 of Berger et al., *Arnold Math. J.* **10** (2024), 585–620 (PC-010246), unconditionally for the Bedford–Lyubich–Smillie measure of maximal entropy $\mu$ ($\phi = 0$), and more generally for every Hölder continuous potential $\phi:\mathbb{C}^2 \to \mathbb{R}$ admitting a unique equilibrium state $\mu_\phi$ of positive metric entropy $h_{\mu_\phi}(f) > 0$. We also prove an unconditional entropy gap $h_1(f) < \log d$ outside the Borel homoclinic class of $\mu$, which yields existence, uniqueness, Bernoulli property, exponential mixing, ASIP, and local LDP for all Hölder potentials of oscillation $\max_K \phi - \min_K \phi < \log d - h_1(f)$ (partial progress on Problem 4 of the same list). Finally, we construct an explicit quadratic complex Hénon map with a Siegel-disc invariant circle showing that the positive-entropy condition $h_{\mu_\phi}(f) > 0$ is sharp and cannot be omitted.

**Proof architecture and dependencies.**
- The core new ingredient proved completely from scratch here is **Theorem A (Holomorphic Entropic Continuity for complex Hénon maps)**, which shows that for any complex Hénon map $f$ with $|\det Df| \le 1$, convergence $\nu_n \rightharpoonup \mu$ of ergodic measures with $h_{\nu_n}(f) \to h_\mu(f)$ and $h_\rho(f) > 0$ for a.e. ergodic component $\rho$ of $\mu$ implies convergence of the unstable (and stable) Grassmannian lifts $\widehat\nu_n^u \rightharpoonup \widehat\mu^u$, $\widehat\nu_n^s \rightharpoonup \widehat\mu^s$ and of the Lyapunov exponent sums $S^+(\nu_n, f) \to S^+(\mu, f)$ and $S^+(\nu_n, f^{-1}) \to S^+(\mu, f^{-1})$. Unlike the real-analytic/smooth theorem of Burguet–Liao–Tong (`arXiv:2611.34165`), whose threshold $\lambda_{\sec}(f) = \lambda_1(f) \ge \log d = h_{\mathrm{top}}(f)$ rules out direct application to complex Hénon maps in real dimension $4$, we exploit the **1-complex-dimensional conformality** of holomorphic unstable curves to prove a completely self-contained **Holomorphic One-Step Reparametrization Lemma** (Lemma 2) and **Neutral Block Covering Lemma** (Lemma 4) with effective threshold $\lambda_0^{\mathrm{hol}} = 0$.
- The smooth compactification $\tilde f \in \operatorname{Diff}^\infty(S^4)$ with trapping region $T_+$ (Lemma 1), the neutral block decomposition (Lemma 3), the interval-entropy and small-partition lemmas (Lemma 5), the holomorphic plaque preparation (Lemma 6), the empirical selected-time limit (Lemma 7), Theorem A, the entropy gap $h_1(f) < \log d$, and the sharpness counterexample (Proposition C) are proved in full below.
- To pass from entropy continuity (EC) and entropy hyperbolicity (EH) to strong positive recurrence (SPR), symbolic coding, equilibrium uniqueness, ASIP, and the local LDP (Theorem B), we invoke the general $C^{1+}$ diffeomorphism theory of Buzzi–Crovisier–Sarig (`arXiv:2501.07455`, Jan 2025): Theorem `thm-CE-SPR`, Remark `rem-CE-beyondentropy`, Addendum `a.SPR-coding`, Theorem `t.equilibrium`, Theorem `t.asymp-var-diffeos`, Theorem `t.LDP-diffeos`, Lemma `l.large-deviation-diffeo`, Theorem `t.ASIP-diffeo`, and Lemma `t.Free-Energy-CMS` (with the classical theorems it uses: Pesin/Katok theory, Ledrappier–Young entropy formula, and Newhouse upper semicontinuity of metric entropy for $C^\infty$ diffeomorphisms).

---

## 1. Setup, Notation, and Main Theorems

Let $f:\mathbb{C}^2 \to \mathbb{C}^2$ be a complex Hénon map (a polynomial automorphism of dynamical degree $d \ge 2$). By Friedland–Milnor (1989), $f$ is polynomially conjugate to a finite composition
$$
f = h_k \circ \cdots \circ h_1, \qquad h_j(x,y) = (a_j y + P_j(x),\, x),
$$
where $a_j \in \mathbb{C}^*$, $P_j \in \mathbb{C}[x]$ is monic of degree $d_j \ge 2$, and $d = \prod_{j=1}^k d_j \ge 2$. Since a polynomial automorphism conjugacy is a biholomorphism and hence bi-Lipschitz on compact sets, it preserves Hölder regularity of potentials and observables, the compact set $K = K^+ \cap K^-$ of points with bounded forward and backward orbits, all invariant probability measures and their entropies/equilibrium states, coboundaries, and all deviation probabilities. We therefore assume without loss of generality that $f$ is in this normal form. Its constant complex Jacobian determinant is $a := \det Df = \prod_{j=1}^k (-a_j) \in \mathbb{C}^*$.

Let $\mathcal{M}(f)$ and $\mathcal{M}_e(f)$ denote the sets of $f$-invariant and ergodic $f$-invariant Borel probability measures on $\mathbb{C}^2$. Every $\nu \in \mathcal{M}(f)$ is supported on the compact $f$-invariant set $K$. For $\nu \in \mathcal{M}(f)$, let $\tau_\nu$ denote its ergodic decomposition probability on $\mathcal{M}_e(f)$. For $\rho \in \mathcal{M}_e(f)$, let $\lambda^-(\rho) \le \lambda^+(\rho)$ denote its complex Lyapunov exponents (so its four real Lyapunov exponents are $\lambda^-(\rho), \lambda^-(\rho), \lambda^+(\rho), \lambda^+(\rho)$, satisfying $\lambda^-(\rho) + \lambda^+(\rho) = \log|a|$). Denote by $S^+(\rho, f)$ and $S^-(\rho, f)$ the sums of the positive and negative real Lyapunov exponents of $f$ with respect to $\rho$ (counted with real multiplicity).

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
is continuous on $\widehat K_{\mathbb{C}}$ (where $\|\cdot\|$ is the standard Hermitian/Euclidean norm on $\mathbb{C}^2$), because $Dg_x|_E$ is a complex-linear map between 1-complex-dimensional subspaces and hence a Euclidean similarity with real determinant $\|Dg_x|_E\|^2$. Moreover, $S^+(\nu, g) = \int \Phi_g\,d\widehat\nu^u$.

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

### Theorem B (Local LDP, SPR, and Small-Oscillation Equilibrium States — Solution to PC-010246)

Let $f:\mathbb{C}^2 \to \mathbb{C}^2$ be a complex Hénon map of dynamical degree $d \ge 2$ (with arbitrary Jacobian $a \in \mathbb{C}^*$), and let $K$ be its compact invariant set of bounded orbits.

1. **(Measure of maximal entropy, $\phi = 0$).** Let $\mu$ be the unique Bedford–Lyubich–Smillie measure of maximal entropy $\log d$, and let $X \subset K$ be its Borel homoclinic class (for the smooth $S^4$ extension $\tilde f$ of Lemma 1). Then both $X$ and $K$ are strongly positively recurrent (SPR) for $\tilde f$, and $X$ has period $1$.

2. **(General positive-entropy unique equilibrium states).** Let $\phi:\mathbb{C}^2 \to \mathbb{R}$ be a real-valued Hölder continuous potential admitting a unique equilibrium state $\mu_\phi \in \mathcal{M}(f)$ (automatically ergodic) with $h_{\mu_\phi}(f) > 0$. (This positivity holds automatically whenever $\sup_K \phi < P_f(\phi)$, and in particular whenever $\max_K \phi - \min_K \phi < \log d$.) Let $X_\phi \subset K$ be the Borel homoclinic class of $\mu_\phi$ for $\tilde f$ (of some period $p_\phi \ge 1$). Then $X_\phi$ is SPR for the McShane–Whitney extension $\tilde\phi$ of $\phi|_K$, and $\mu_\phi$ is isomorphic to the product of a Bernoulli scheme with a cyclic permutation of $p_\phi$ points.

   For **every** real-valued Hölder continuous observable $g:\mathbb{C}^2 \to \mathbb{R}$ with $\int g\,d\mu_\phi = 0$ (including $\phi = 0$, $\mu_0 = \mu$), the asymptotic variance $\sigma_g^2 := \lim_{n\to\infty} \frac{1}{n}\mathrm{Var}_{\mu_\phi}(S_n(g))$ exists and satisfies $\sigma_g^2 = 0$ if and only if $g$ is a measurable coboundary $\mu_\phi$-a.e. (i.e., $g = u\circ f - u$ $\mu_\phi$-a.e. for some Borel $u:\mathbb{C}^2 \to \mathbb{R}$), equivalently $S_{\operatorname{per}(q)}(g)(q) = 0$ for every hyperbolic periodic point $q \in K$ homoclinically related to $\mu_\phi$.

   Whenever $g$ is not a $\mu_\phi$-a.e. measurable coboundary (so $\sigma_g^2 > 0$), define
   $$
   \Lambda_g(t) := \limsup_{n\to\infty} \frac{1}{n}\log \int e^{t S_n(g)}\,d\mu_\phi, \qquad c(s) := \sup_{t\in\mathbb{R}}\{st - \Lambda_g(t)\}.
   $$
   Then there exist $\varepsilon_0, c_0 > 0$ (explicitly $\varepsilon_0 = \min(\varepsilon/\|\tilde g\|_\beta',\, \delta_P/(2\sup_{X_\phi}|\tilde g|))$ for $\phi \ne 0$ and $\varepsilon/\|\tilde g\|_\beta'$ for $\phi = 0$, and $c_0 = c_1' \sigma_g^4 / (\|\tilde g\|_\beta')^3$ for a McShane–Whitney extension $\tilde g$ of $g|_K$ with exponent $\beta = \min(\beta_g, 1)$, where $c_1' > 0$ depends only on $\tilde f, X_\phi, \tilde\phi, \beta$) such that:
   - $\Lambda_g$ is finite, convex, and non-negative on $\mathbb{R}$; on $(-\varepsilon_0, \varepsilon_0)$ (with $\varepsilon_0 = \min(\varepsilon/\|\tilde g\|_\beta',\, \delta_P/(2\sup_{X_\phi}|\tilde g|))$ for $\phi \ne 0$, and $\varepsilon/\|\tilde g\|_\beta'$ for $\phi = 0$), the limsup defining $\Lambda_g(t)$ is a limit, $\Lambda_g$ is $C^\infty$ (in fact real-analytic) and strictly convex, $\Lambda_g(0) = \Lambda_g'(0) = 0$, $\Lambda_g''(0) = \sigma_g^2$, and $\Lambda_g(t) = P_{\mathrm{Bor}}(\tilde f|_{X_\phi}, \tilde\phi + t\tilde g) - P_{\mathrm{Bor}}(\tilde f|_{X_\phi}, \tilde\phi)$;
   - $c$ is convex and non-negative on $\mathbb{R}$; on $(-c_0, c_0)$, $c$ is finite, $C^\infty$ (in fact real-analytic), strictly convex, satisfies $\frac{1}{2}\sigma_g^{-2} \le c'' \le 2\sigma_g^{-2}$, $c(0) = c'(0) = 0$, $c''(0) = \sigma_g^{-2}$, $c(s) = 0 \iff s = 0$ (both on $(-c_0, c_0)$ and globally on $\mathbb{R}$), and $c(s) = \frac{s^2}{2\sigma_g^2}(1 + o(1))$ as $s \to 0$;
   - for all $\varepsilon \in (0, c_0)$,
     $$
     \lim_{n\to\infty}\frac{1}{n}\log \mu_\phi\big(\{x \in \mathbb{C}^2 : S_n(g)(x)/n > \varepsilon\}\big)
     = \lim_{n\to\infty}\frac{1}{n}\log \mu_\phi\big(\{x \in \mathbb{C}^2 : S_n(g)(x)/n \ge \varepsilon\}\big)
     = -c(\varepsilon),
     $$
     and symmetrically $\lim_{n\to\infty}\frac{1}{n}\log\mu_\phi(\{x \in \mathbb{C}^2 : S_n(g)(x)/n < -\varepsilon\}) = -c(-\varepsilon)$;
   - in addition, the full closed-set LDP upper bound holds on $\mathbb{R}$, the open-set LDP lower bound holds for every open set $G \subset \mathbb{R}$ intersecting $[-c_0, c_0]$, and $(S_n(g))_{n\ge 1}$ satisfies the CLT and the almost sure invariance principle (ASIP) with variance $\sigma_g^2$ and error rate $o(n^{\frac{1}{4}+\delta})$ for every $\delta > 0$.

3. **(Unconditional small-oscillation equilibrium states — partial solution to Problem 4).** There exists a constant $h_1 = h_1(f) \in [0, \log d)$ such that every ergodic measure $\nu \in \mathcal{M}_e(f)$ with $\nu(X) = 0$ satisfies $h_\nu(f) \le h_1(f)$. Consequently, for every real-valued Hölder continuous potential $\phi:\mathbb{C}^2 \to \mathbb{R}$ with
   $$
   \max_K \phi - \min_K \phi < \log d - h_1(f),
   $$
   there exists a **unique** equilibrium state $\mu_\phi \in \mathcal{M}(f)$ on all of $\mathbb{C}^2$; it satisfies $\mu_\phi(X) = 1$, $h_{\mu_\phi}(f) > h_1(f) \ge 0$, is Bernoulli, exponentially mixing for Hölder observables, and satisfies all conclusions of part (2) (with $X_\phi = X$ and $p_\phi = 1$).

*(Remark on the non-coboundary hypothesis.)* By `t.asymp-var-diffeos(5)` in `arXiv:2501.07455`, the necessary and sufficient condition for a strictly convex quadratic rate function near $0$ is $\sigma_g^2 > 0$, i.e. $g$ is not a $\mu_\phi$-a.e. measurable coboundary (not merely a non-continuous coboundary on $K$).

---

### Proposition C (Sharpness of $h_{\mu_\phi}(f) > 0$)

Let $0 < |a| < 1$, $\alpha := (\sqrt{5}-1)/2$, $\lambda_1 := e^{2\pi i\alpha}$, $\lambda_2 := a e^{-2\pi i\alpha}$, $c := \lambda_1 + \lambda_2$, and consider the quadratic complex Hénon map
$$
f(x,y) = (x^2 + cx - ay,\, x).
$$
Then there exist a globally Lipschitz potential $\phi:\mathbb{C}^2 \to \mathbb{R}$ admitting a unique equilibrium state $\mu_0 \in \mathcal{M}(f)$ (supported on a Siegel-disc invariant circle $\Gamma \subset K$, with $h_{\mu_0}(f) = 0$) and, for every $\beta \in (0,1)$, a bounded $\beta$-Hölder observable $g:\mathbb{C}^2 \to \mathbb{R}$ with $\int g\,d\mu_0 = 0$ that is **not** a $\mu_0$-a.e. measurable coboundary, such that
$$
\lim_{n\to\infty}\frac{1}{n}\log \mu_0\big(\{x \in \mathbb{C}^2 : S_n(g)(x)/n > \varepsilon\}\big) = -\infty \qquad \forall \varepsilon > 0.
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
B_0 := \{\|z\|_2 \le 2 R_2\} \Supset V \cup T_+.
$$
Then:
- $(\Psi \circ f)(V) = f(V) \subset V \cup \operatorname{int}(V^+)$, and since $\max_{z\in V}\|f(z)\|_\infty < R_1 < R_2$, we have $(\Psi \circ f)(V) \subset V \cup T_+$.
- For any $(x,y) \in T_+$, we have $|x| \ge R$ and $|y| \le |x|$, so $(x,y) \in V^+$. Hence $(x', y') := f(x,y)$ satisfies $|x'| \ge 2^k R > R$ and $|x'| \ge 2|y'|$. Since $\rho$ is strictly increasing, $\rho(r) = r$ on $[0, R_1]$ (with $R < R_1$), and $\rho(r) < R_2$ for all $r \ge 0$, we obtain $R < \rho(|x'|) < R_2$ and $\rho(|y'|) < \rho(|x'|)$ (strict inequality since $|y'| < |x'|$). Hence $(\Psi \circ f)(T_+) \subset \{R < |u| < R_2,\, |v| < |u|\} = \operatorname{int}(T_+)$.

To extend $\Psi\circ f|_{B_0}$ to $\tilde f \in \operatorname{Diff}^\infty(S^4)$, define a smooth isotopy of embeddings $F_t := \Psi_t \circ f_t : B_0 \hookrightarrow \mathbb{C}^2 \subset S^4$ ($t \in [0,1]$) as follows:
- Set $\rho_t(r) := (1-t)r + t\rho(r)$ (smooth, strictly increasing, $\rho_t(r) = r$ near $0$, so $\Psi_t$ is a $C^\infty$ diffeomorphism onto its open image for every $t\in[0,1]$, with $\Psi_0 = \mathrm{Id}$ and $\Psi_1 = \Psi$).
- Write each factor $h_j = L_j \circ \sigma_j$ where $\sigma_j(x,y) = (x, y + a_j^{-1} P_j(x))$ is a polynomial shear and $L_j(x,y) = (a_j y, x) \in \mathrm{GL}(2,\mathbb{C})$. Set $\sigma_{j,t}(x,y) := (x, y + t a_j^{-1} P_j(x))$ and pick a smooth path $L_{j,t} \in \mathrm{GL}(2,\mathbb{C})$ from $I_2$ to $L_j$ (since $\mathrm{GL}(2,\mathbb{C})$ is path-connected). Put $f_t := L_{k,t}\circ \sigma_{k,t}\circ \cdots \circ L_{1,t}\circ \sigma_{1,t}$.

Then $F_0 = \mathrm{Id}_{B_0}$, $F_1 = \Psi\circ f|_{B_0}$, and each $F_t$ is a smooth embedding of the compact 4-ball $B_0$ into $\mathbb{C}^2 \subset S^4$. By Hirsch's isotopy extension theorem, there exists $\tilde f \in \operatorname{Diff}^\infty(S^4)$ with $\tilde f|_{B_0} = \Psi \circ f|_{B_0}$.

Properties (1)–(3) follow immediately: $\tilde f|_V = (\Psi\circ f)|_V = f|_V$, $\tilde f(V) \subset V \cup T_+$, and $\tilde f(T_+) \subset \operatorname{int}(T_+)$. If $z \in \bigcap_{n\in\mathbb{Z}} \tilde f^n(V)$, then $\tilde f^n(z) \in V$ for all $n\in\mathbb{Z}$, so $f^n(z) = \tilde f^n(z) \in V$ for all $n\in\mathbb{Z}$ (since $\tilde f|_V = f|_V$ and $f$ is bijective on $\mathbb{C}^2$), hence $z \in K$; conversely $K \subset V$ is $f$-invariant, so $K \subset \bigcap_{n\in\mathbb{Z}} \tilde f^n(V)$. Also $\tilde f = f$ on the open set $U_0 = \operatorname{int}(V)$ and $\tilde f^{-1} = f^{-1}$ on the open set $f(U_0)$ (which contains $K$).

For (4), set $\Lambda_+ := \bigcap_{n\ge 0} \tilde f^n(T_+) \subset \operatorname{int}(T_+)$, a compact forward-invariant set disjoint from $V$. Let $p \in K \subset U_0$ be a hyperbolic periodic point, let $X = \operatorname{HC}_{\tilde f}(p)$, and let $\nu$ be an $\tilde f$-invariant Borel probability measure on $S^4$ with $\nu(X) = 1$.
- First, $X \cap \Lambda_+ = \varnothing$: suppose $x \in \Lambda_+ \cap \NUH'(\tilde f)$. Because $\tilde f(T_+) \subset \operatorname{int}(T_+) \subset T_+$, the nested intersection $\Lambda_+ = \bigcap_{n\ge 0} \tilde f^n(T_+)$ satisfies $\tilde f(\Lambda_+) = \Lambda_+$, so $\tilde f^{-n}(x) \in \Lambda_+ \subset \operatorname{int}(T_+)$ for all $n \ge 0$. Any $z \in W^u_{\tilde f}(x)$ satisfies $d(\tilde f^{-n}(z), \tilde f^{-n}(x)) \to 0$ as $n \to \infty$; since $\Lambda_+$ is compact inside the open set $\operatorname{int}(T_+)$, there exists $n_0 \ge 0$ with $\tilde f^{-n_0}(z) \in \operatorname{int}(T_+)$. By forward invariance $\tilde f(T_+) \subset \operatorname{int}(T_+)$, we get $\tilde f^m(z) \in \operatorname{int}(T_+)$ for all $m \ge -n_0$, so $z$ cannot approach $\mathcal{O}(p) \subset U_0$ as $m \to +\infty$. Thus $W^u_{\tilde f}(x) \cap W^s_{\tilde f}(\mathcal{O}(p)) = \varnothing$, hence $x \notin X$.
- Consequently, since $\tilde f^n(T_+) \downarrow \Lambda_+$ and $\nu$ is $\tilde f$-invariant,
  $$
  \nu(T_+) = \nu(\tilde f^n(T_+)) \xrightarrow[n\to\infty]{} \nu(\Lambda_+) = 0.
  $$
- Next, let $x \in X$. By definition of $X = \operatorname{HC}_{\tilde f}(p)$, there exists $z \in W^s_{\tilde f}(x) \cap W^u_{\tilde f}(\mathcal{O}(p))$. Since $d(\tilde f^{-m}(z), \mathcal{O}(p)) \to 0$ as $m\to\infty$ and $\mathcal{O}(p) \subset U_0 = \operatorname{int}(V)$, there exists $m_0 \ge 0$ with $\tilde f^{-m_0}(z) \in V$. Since $\tilde f(V \cup T_+) \subset V \cup T_+$, we have $\tilde f^n(z) \in V \cup T_+$ for all $n \ge -m_0$. Because $d(\tilde f^n(x), \tilde f^n(z)) \to 0$ as $n\to\infty$ and $V \cup T_+$ is closed, the $\omega$-limit set satisfies $\omega(x) \subset V \cup T_+$. By Poincaré recurrence, for $\nu$-a.e. $x \in X$, $x \in \omega(x) \subset V \cup T_+$. Hence $\nu(V \cup T_+) = 1$.
- Combining with $\nu(T_+) = 0$ gives $\nu(V) = 1$, and by $\tilde f$-invariance $\nu(K) = \nu\bigl(\bigcap_{n\in\mathbb{Z}} \tilde f^n(V)\bigr) = 1$.

Finally, pick a smooth bump function $\beta \in C^\infty(S^4, [0,1])$ equal to $1$ on $V$ and supported in a bounded neighborhood in $\mathbb{C}^2$, and set $g_{S^4} := \beta g_{\mathrm{Eucl}} + (1-\beta) g_0$ for any background Riemannian metric $g_0$ on $S^4$. $\square$

---

## 3. Holomorphic One-Step Reparametrization

Fix an integer $r \ge 2$ and an integer $p \ge 1$. Let $g$ be either $f^p$ or $f^{-p}$ (both are polynomial automorphisms of $\mathbb{C}^2$). Define
$$
U_p := \bigcap_{j=-p}^p f^{-j}(U_0), \qquad
\mathfrak{M}_0 := \max\!\left(2,\, \sup_{z\in V}\|Df_z\|,\, \sup_{z\in V}\|Df^{-1}_z\|\right), \qquad
\mathfrak{M}(g) := \mathfrak{M}_0^p,
$$
and
$$
M_{r,g} := \max_{1\le j\le r} \sup_{z\in \overline{U_p}} \|D^j g_z\| < \infty.
$$
Note that $K \subset U_p$ is open, $\sup_{z\in \overline{U_p}}\max(\|Dg_z\|, \|Dg^{-1}_{g(z)}\|) \le \mathfrak{M}(g)$ (indeed, for every $z \in \overline{U_p}$ and every $-p \le m \le p$, $f^m(z) \in V$, so in the chain rule for $Dg_z$ and $Dg^{-1}_{g(z)}$—whether $g = f^p$ or $g = f^{-p}$—all $p$ derivative factors $Df_{f^m(z)}$ or $Df^{-1}_{f^m(z)}$ are evaluated at points of $V$), and $g = \tilde f^{\pm p}$ on all of $U_p$ (with the $S^4$ metric agreeing with the Euclidean metric on all of $U_0 \supset U_p \cup g(U_p)$). Choose $\varepsilon_* \in (0, 1]$ such that
$$
\varepsilon_* < \operatorname{dist}(K, \mathbb{C}^2 \setminus U_p)
\qquad\text{and}\qquad
r!\, 4^r M_{r,g}\, \varepsilon_* \le 1.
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

There exists a constant $C_r^{\mathrm{hol}} > 0$ depending only on $r$ (independent of $f$, $p$, $g$, $\varepsilon$, and $\sigma$) such that, setting
$$
B_r(g) := C_r^{\mathrm{hol}}\, \mathfrak{M}(g)^{\frac{4}{r-1}}\bigl(1 + \log_2 \mathfrak{M}(g)\bigr),
$$
for every $\varepsilon \in (0, \varepsilon_*]$ and every $\varepsilon$-regular holomorphic map $\sigma:\mathbb{D}(0,2) \to \mathbb{C}^2$ with $\sigma(\overline{\mathbb{D}(0,1)}) \cap K \ne \varnothing$, there exists a finite family of complex-affine contractions $\gamma_w(u) = a_w + \tilde\rho_w u$ ($w \in \mathcal{W}$, with $\tilde\rho_w > 0$) such that the maps $\sigma_w := g \circ \sigma \circ \gamma_w : \mathbb{D}(0,2) \to \mathbb{C}^2$ satisfy:
- **(H1) Exact cover and nesting:** $\gamma_w(\mathbb{D}(0,2)) \subset \mathbb{D}(0, 1.13) \subset \mathbb{D}(0,2)$, $\tilde\rho_w \le 1/16$, and
  $$
  g\bigl(\sigma(\overline{\mathbb{D}(0,1)})\bigr) \subset \bigcup_{w\in\mathcal{W}} \sigma_w\bigl(\overline{\mathbb{D}(0,1)}\bigr).
  $$
- **(H2) $\varepsilon$-regularity:** Each $\sigma_w$ is an $\varepsilon$-regular holomorphic map (in particular $\|(g\circ\sigma\circ\gamma_w)'(u)\| \le 0.2\varepsilon < 1$ on $\mathbb{D}(0,2)$).
- **(H3) Blue child bound:** The number of blue children satisfies
  $$
  \#\{w \in \mathcal{W} : \sigma_w \text{ is blue}\} \le B_r(g).
  $$
- **(H4) Local multiplicity bound:** For every set $Q_0 \subset \mathbb{C}^2$ with $\operatorname{diam}(Q_0) < 0.01\varepsilon$,
  $$
  \#\{w \in \mathcal{W} : \sigma_w(\overline{\mathbb{D}(0,1)}) \cap Q_0 \ne \varnothing\} \le 16 B_r(g).
  $$
- **(H5) Exact area sum:**
  $$
  \sum_{w\in\mathcal{W}} \tilde\rho_w^2 < 5.
  $$

**Proof.**
Since $\sigma(\overline{\mathbb{D}(0,1)}) \cap K \ne \varnothing$, we have $\sigma(\mathbb{D}(0,2)) \subset U_p$, so $h := g \circ \sigma : \mathbb{D}(0,2) \to \mathbb{C}^2$ is holomorphic and well-defined. Put $s_0 := s(\sigma) \in (0, 0.1\varepsilon]$.

*Step 1: Derivative and Faà di Bruno estimates on $\mathbb{D}(0, 1.5)$.*
For any $z \in \mathbb{D}(0, 1.5)$, the circle $\{u : |u - z| = 0.5\}$ lies in $\mathbb{D}(0,2)$, where $\|\sigma'(u)\| \le 2 s_0$. By Cauchy's integral formula applied to $\sigma'$,
$$
\|\sigma^{(j)}(z)\| = \left\|\frac{(j-1)!}{2\pi i}\int_{|u-z|=0.5}\frac{\sigma'(u)}{(u-z)^j}\,du\right\| \le (j-1)!\, 2^j s_0 \qquad (j \ge 1).
$$
Since $g$ is holomorphic, $h'(z) = Dg(\sigma(z))\sigma'(z)$, so on $\mathbb{D}(0, 1.5)$,
$$
\tfrac{1}{2}\mathfrak{M}(g)^{-1} s_0 \le \|h'(z)\| \le 2\mathfrak{M}(g) s_0.
$$
By the holomorphic Faà di Bruno formula, on $\mathbb{D}(0, 1.5)$,
$$
h^{(r)}(z) = Dg(\sigma(z))\sigma^{(r)}(z) + \sum_{k=2}^r D^k g(\sigma(z)) \sum_{\substack{j_1+\cdots+j_k = r \\ j_i \ge 1}} \frac{r!}{k!\, j_1!\cdots j_k!}\, \sigma^{(j_1)}(z) \otimes \cdots \otimes \sigma^{(j_k)}(z).
$$
The $k=1$ term has norm at most $\mathfrak{M}(g) (r-1)! 2^r s_0$. In each term with $k \ge 2$, we have $\|D^k g(\sigma(z))\| \le M_{r,g}$, $\|\sigma^{(j_i)}(z)\|/j_i! \le 2^{j_i} s_0$, and there are $\binom{r-1}{k-1}$ ordered compositions of $r$ into $k$ positive integers. Since $s_0 \le 0.1\varepsilon \le \varepsilon_* \le 1$, the $k \ge 2$ sum is bounded by
$$
r!\, 2^r M_{r,g} s_0^2 \sum_{k=2}^r \frac{1}{k!}\binom{r-1}{k-1}
\le r!\, 2^r M_{r,g} s_0^2 \cdot 2^{r-1}
\le \bigl(r!\, 4^r M_{r,g} \varepsilon_*\bigr) s_0 \le s_0.
$$
Since $\mathfrak{M}(g) \ge 2$ and $(r-1)! 2^r + 1 \le r! 2^r$ for all $r \ge 2$ (as $(r-1)!2^r(r-1) \ge 4$), we obtain
$$
\|h^{(r)}(z)\| \le r!\, 2^r \mathfrak{M}(g) s_0 \qquad (z \in \mathbb{D}(0, 1.5)).
$$

*Step 2: Square grid and polynomial approximation.*
Set $c_r := \min\bigl(\frac{1}{16},\, (20000 \cdot 4^r \cdot r)^{-1/(r-1)}\bigr)$, and let $\delta = 2^{-q}$ be the largest dyadic power of $2$ with $\delta \le c_r \mathfrak{M}(g)^{-2/(r-1)}$ (so $\frac{1}{2} c_r \mathfrak{M}(g)^{-2/(r-1)} < \delta \le c_r \mathfrak{M}(g)^{-2/(r-1)} \le \frac{1}{16}$). Let $\mathcal{G}$ be the collection of closed grid squares $S \in \{[m\delta, (m+1)\delta] \times [n\delta, (n+1)\delta] : m,n\in\mathbb{Z}\}$ that intersect $\overline{\mathbb{D}(0,1)}$. The squares in $\mathcal{G}$ have pairwise disjoint interiors, cover $\overline{\mathbb{D}(0,1)}$, and lie in $[-1-\delta, 1+\delta]^2$, so
$$
\sum_{S\in\mathcal{G}} \delta^2 \le (2 + 2\delta)^2 \le \bigl(2 + \tfrac{1}{8}\bigr)^2 = \tfrac{289}{64} < 5,
\qquad
\#\mathcal{G} < 20 c_r^{-2} \mathfrak{M}(g)^{\frac{4}{r-1}}.
$$

Fix $S \in \mathcal{G}$ with center $c_S$ and put $\lambda_S := \frac{\sqrt{2}}{2}\delta$, so $S \subset c_S + \lambda_S[-1,1]^2$. For any $w \in \mathbb{D}(0,2)$, since $|c_S| \le 1 + \lambda_S$, we have
$$
|c_S + \lambda_S w| < 1 + 3\lambda_S = 1 + \tfrac{3\sqrt{2}}{2}\delta \le 1 + \tfrac{3\sqrt{2}}{32} < 1.14 < 1.5.
$$
Thus $\tau(w) := h(c_S + \lambda_S w)$ is holomorphic on $\mathbb{D}(0,2)$, satisfies $\|\tau^{(r)}(w)\| \le \lambda_S^r r! 2^r \mathfrak{M}(g) s_0$, and has $m_\tau := \inf_{\mathbb{D}(0,2)}\|\tau'\| \ge \frac{1}{2}\lambda_S \mathfrak{M}(g)^{-1} s_0$ and $\sup_{\mathbb{D}(0,2)}\|\tau'\| \le 4\mathfrak{M}(g)^2 m_\tau$.

Let $P(w)$ be the degree-$(r-1)$ complex Taylor polynomial of $\tau$ at $0$, so $P'$ is the degree-$(r-2)$ Taylor polynomial of $\tau'$ at $0$. By Taylor's integral remainder formula, for every $w \in \mathbb{D}(0,2)$,
$$
\|\tau'(w) - P'(w)\| \le \frac{|w|^{r-1}}{(r-1)!}\sup_{\mathbb{D}(0,2)}\|\tau^{(r)}\| \le r\, 2^{2r-1} \lambda_S^r \mathfrak{M}(g) s_0.
$$
Dividing by $m_\tau \ge \frac{1}{2}\lambda_S \mathfrak{M}(g)^{-1} s_0$ and using $\lambda_S = \frac{\sqrt{2}}{2}\delta < \delta$ yields
$$
\frac{\|\tau'(w) - P'(w)\|}{m_\tau} \le r\, 4^r \lambda_S^{r-1} \mathfrak{M}(g)^2 \le r\, 4^r \delta^{r-1} \mathfrak{M}(g)^2 \le \frac{1}{20000} < 10^{-3} =: \eta_0.
$$
Consequently, on $\mathbb{D}(0,2)$: $\inf \|P'\| \ge (1-\eta_0)m_\tau > 0.999 m_\tau > 0$ (so $P'$ never vanishes on $\mathbb{D}(0,2)$), $\sup\|P'\| \le (4\mathfrak{M}(g)^2 + \eta_0)m_\tau < 4.001\mathfrak{M}(g)^2 m_\tau$, and $\sup\|P'\| / \inf\|P'\| < 5\mathfrak{M}(g)^2$. By Cauchy's estimate on radius $0.1$,
$$
\|P''(w)\| \le 50\,\mathfrak{M}(g)^2 \inf_{\mathbb{D}(0,2)}\|P'\| \qquad (w \in \mathbb{D}(0, 1.9)).
$$

*Step 3: Quadtree stopping on $[-1,1]^2$.*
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
- *Count per scale:* If $r = 2$, $P'$ is constant, so every initial square is good and $\#\mathcal{L}(S) = 64$. Assume $r \ge 3$. Write $P' = (P_1', P_2')$ and let $Z \subset \mathbb{C}$ be the union of zero sets of the non-identically-zero components among $P_1', P_2'$. Since $\deg P_i' \le r-2$, we have $|Z| \le 2(r-2)$. Factoring each nonzero $P_i'(w) = a_i \prod_{m=1}^{d_i}(w - \zeta_{i,m})$ gives $|P_i''(w)| \le |P_i'(w)| \sum_m |w - \zeta_{i,m}|^{-1} \le \frac{r-2}{\operatorname{dist}(w,Z)}|P_i'(w)|$ for all $w \in \mathbb{C}\setminus Z$ (and trivially for any identically zero component). Squaring, summing over $i=1,2$, and taking square roots yields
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
  \#\mathcal{L}(S) = 64 + 3\sum_{j\ge 2} \#\mathcal{B}_j \le 64 + 6\pi(r-2)(20r+3)^2\bigl(10 + 2\log_2\mathfrak{M}(g)\bigr) \le C_0 r^3\bigl(1 + \log_2\mathfrak{M}(g)\bigr)
  $$
  for an absolute constant $C_0 > 0$. Notice also $\sum_{Q\in\mathcal{L}(S)} \ell_Q^2 = \operatorname{Area}([-1,1]^2) = 4$.

*Step 4: Distortion on good leaves and subdivision into $\varepsilon$-regular children.*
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

- **Case 2 ($x_Q \le 0.1$):** Produce a single child with affine map $\gamma_w(u) := c_S + \lambda_S(c_Q + \rho_Q u)$, so $\tilde\rho_w = \lambda_S \rho_Q = \frac{1}{2}\delta \ell_Q \le \frac{1}{128} < \frac{1}{16}$. Then $\sigma_w(u) = \tau(c_Q + \rho_Q u)$ satisfies $\|\sigma_w'(0)\| = x_Q \varepsilon \le 0.1\varepsilon$, and on $\mathbb{D}(0,2)$ (as $c_Q + \rho_Q\mathbb{D}(0,2) \subset 3Q$),
  $$
  \tfrac{1}{2} < 0.75 < \tfrac{0.86}{1.14} \le \frac{\|\sigma_w'(u)\|}{\|\sigma_w'(0)\|} \le \tfrac{1.14}{0.86} < 1.34 < 2.
  $$
  Thus $\sigma_w$ is $\varepsilon$-regular (red if $x_Q \ge 0.02$, blue if $x_Q < 0.02$). Its area contribution is $\tilde\rho_w^2 = \frac{1}{4}\delta^2 \ell_Q^2$.

- **Case 1 ($x_Q > 0.1$):** Set $m := \lceil 20 x_Q \rceil$. Since $20 x_Q > 2$, we have $m \ge 3$ and $m < 20 x_Q + 1 < 30 x_Q$. Partition $Q$ into $m^2$ congruent subsquares $Q_1, \dots, Q_{m^2}$ of side $\ell_q := \ell_Q / m$, center $c_{Q_q}$, and circumradius $\rho_q := \rho_Q / m = \frac{\sqrt{2}}{2}\ell_q$. For each $q$, produce a child with $\gamma_w(u) := c_S + \lambda_S(c_{Q_q} + \rho_q u)$ and $\tilde\rho_w = \lambda_S \rho_q$. For every $u \in \mathbb{D}(0,2)$,
  $$
  |(c_{Q_q} + \rho_q u) - c_Q|_\infty \le \frac{\ell_Q}{2} + \frac{\sqrt{2}\ell_Q}{m} \le \left(\frac{1}{2} + \frac{\sqrt{2}}{3}\right)\ell_Q < 1.5\ell_Q,
  $$
  so $c_{Q_q} + \rho_q\mathbb{D}(0,2) \subset 3Q$. Moreover:
  - $\|\sigma_w'(0)\| = \rho_q \|\tau'(c_{Q_q})\| \in [0.86 x_Q/m,\, 1.14 x_Q/m]\varepsilon \subset [\frac{0.86}{30}\varepsilon,\, \frac{1.14}{20}\varepsilon] \subset [0.02\varepsilon, 0.1\varepsilon]$;
  - distortion on $\mathbb{D}(0,2)$ lies in $[\frac{0.86}{1.14}, \frac{1.14}{0.86}] \subset [\frac{1}{2}, 2]$.
  Thus every child in Case 1 is $\varepsilon$-regular and **red**! Their combined area contribution is $m^2 (\lambda_S \rho_q)^2 = \lambda_S^2 \rho_Q^2 = \frac{1}{4}\delta^2 \ell_Q^2$.

*Step 5: Verification of (H1)–(H5).*
- **(H1):** For every $u \in \mathbb{D}(0,2)$, the inner point lies in $3Q \subset [-1.25, 1.25]^2 \subset \mathbb{D}(0, 1.9)$, so $|\gamma_w(u)| \le 1 + \lambda_S + 1.9\lambda_S = 1 + 2.9\frac{\sqrt{2}}{2}\delta \le 1 + 2.9\frac{\sqrt{2}}{32} < 1.13 < 2$. Clearly $\tilde\rho_w \le \frac{1}{2}\delta\ell_Q \le \frac{1}{128} < \frac{1}{16}$. The union of the closed discs $\overline{\mathbb{D}(c_{Q_q}, \rho_q)}$ (or $\overline{\mathbb{D}(c_Q, \rho_Q)}$) covers $Q$, hence their union over $Q\in\mathcal{L}(S)$ covers $[-1,1]^2$, hence applying $c_S + \lambda_S(\cdot)$ covers $S$, and taking the union over $S\in\mathcal{G}$ covers $\overline{\mathbb{D}(0,1)}$. Applying $h = g\circ\sigma$ yields (H1).
- **(H2):** Established in Step 4.
- **(H3):** Each leaf $Q\in\mathcal{L}(S)$ produces at most $1$ blue child, so the number of blue children is at most $\sum_{S\in\mathcal{G}} \#\mathcal{L}(S) \le 20 c_r^{-2} C_0 r^3 \mathfrak{M}(g)^{4/(r-1)}(1 + \log_2\mathfrak{M}(g)) =: B_r(g)$.
- **(H4):** Let $Q_0 \subset \mathbb{C}^2$ satisfy $\operatorname{diam}(Q_0) < 0.01\varepsilon$. On each leaf $Q\in\mathcal{L}(S)$, in Case 2 there is at most $1$ child meeting $Q_0$. In Case 1, suppose two subsquares $Q_{q_1}, Q_{q_2}$ both have $\sigma_{w_i}(\overline{\mathbb{D}(0,1)}) \cap Q_0 \ne \varnothing$. Pick $z_i \in \overline{\mathbb{D}(c_{Q_{q_i}}, \rho_q)} \subset 3Q$ with $\tau(z_i) \in Q_0$. Then
  $$
  0.86\|\tau'(c_Q)\|\,|z_1 - z_2| \le \|\tau(z_1) - \tau(z_2)\| < 0.01\varepsilon \implies |z_1 - z_2| < \frac{0.012\,\varepsilon}{\|\tau'(c_Q)\|}.
  $$
  Since $m < 30\rho_Q\|\tau'(c_Q)\|/\varepsilon$, we have $\ell_q = \frac{\sqrt{2}\rho_Q}{m} > \frac{\sqrt{2}}{30}\frac{\varepsilon}{\|\tau'(c_Q)\|} > 0.047\frac{\varepsilon}{\|\tau'(c_Q)\|}$, so
  $$
  |c_{Q_{q_1}} - c_{Q_{q_2}}| \le |z_1 - z_2| + 2\rho_q < \left(\frac{0.012}{0.047} + \sqrt{2}\right)\ell_q < 2\ell_q.
  $$
  Writing $c_{Q_{q_2}} - c_{Q_{q_1}} = (a + ib)\ell_q$ with $(a,b)\in\mathbb{Z}^2$, we get $a^2 + b^2 < 4$, which has exactly $9$ solutions. Thus each leaf contributes at most $9 \le 16$ children meeting $Q_0$, and summing over all leaves and grid squares gives at most $9 B_r(g) \le 16 B_r(g)$.
- **(H5):** Summing the area contributions gives
  $$
  \sum_{w\in\mathcal{W}} \tilde\rho_w^2 = \sum_{S\in\mathcal{G}} \sum_{Q\in\mathcal{L}(S)} \tfrac{1}{4}\delta^2 \ell_Q^2 = \sum_{S\in\mathcal{G}} \delta^2 < 5. \qquad \square
  $$

---

## 4. Record Times, Neutral Block Covering, and Auxiliary Lemmas

### Lemma 3 (Record Times, Selected Times, and Binary-Entropy Count)

Fix $N \ge 1$, $M \ge 8$, a biholomorphism $g = f^{\pm p}$, a threshold $\Theta > 0$, and an orbit segment $\widehat x, F_g\widehat x, \dots, F_g^N\widehat x$ in $\widehat K_{\mathbb{C}}$. Set $S_0(\widehat x) := 0$ and $S_n(\widehat x) := \sum_{j=0}^{n-1}(\Phi_g(F_g^j\widehat x) - \Theta)$ for $1 \le n \le N$. Starting at $t_0 := 0$, define the record times inductively by $t_{i+1} := \min\{t \in \{t_i+1, \dots, N\} : S_t(\widehat x) \ge S_{t_i}(\widehat x)\}$ while this set is nonempty, obtaining $0 = t_0 < t_1 < \cdots < t_s \le N$. Put $\mathcal{L}_M := \{0 \le i < s : t_{i+1} - t_i > M\}$, define $I_i := \{t_i+1, \dots, t_{i+1}-1\}$ ($\ell_i := |I_i| \ge M$) for $i \in \mathcal{L}_M$, define the final tail $I_* := \{t_s+1, \dots, N\}$ ($\ell_* := N - t_s$, empty if $t_s = N$), and define the selected times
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
Items (1)–(3) are identical to Lemmas `lem:record-properties` and `lem:exact-time-decomposition` of `arXiv:2611.34165`: minimality of $t_{i+1}$ gives $S_{t_i+q} < S_{t_i}$ for $1 \le q < t_{i+1}-t_i$ (and through $N$ after $t_s$), giving (2); inductively $S_{t_i} = \max_{0\le q\le t_i} S_q$, giving $S_{t_i} - S_{t_i-\ell} \ge 0$, which is (3); the disjointness and block-count bounds are immediate from $\ell_i \ge M$ for $i\in\mathcal{L}_M$. For (4), the complement $\{1,\dots,N\}\setminus E_N^M(\widehat x)$ is a disjoint union of $r \le \lfloor N/M\rfloor + 1$ nonempty intervals $[a_1, b_1], \dots, [a_r, b_r]$, so $E_N^M(\widehat x)$ is uniquely determined by the pair of subsets $(A, B)$ with $A = \{a_1,\dots,a_r\}$, $B = \{b_1,\dots,b_r\} \subset \{1,\dots,N\}$. For $M \ge 8$ and $N \ge 2M$, we have $r \le N/M + 1 \le 3N/(2M) \le \frac{3}{16}N < N/2$. By the binomial bound (for $p_0 = k/N \le 1/2$, $1 = (p_0 + 1 - p_0)^N \ge p_0^k (1-p_0)^{N-k} \sum_{j=0}^k \binom{N}{j} = e^{-Nh_{\mathrm{bin}}(p_0)}\sum_{j=0}^k\binom{N}{j}$) and monotonicity of $h_{\mathrm{bin}}$ on $[0, 1/2]$, we get
$$
\#\mathfrak{E}_N^M \le \left(\sum_{j=0}^{\lfloor 3N/(2M)\rfloor}\binom{N}{j}\right)^2 \le \exp\!\bigl(2 N h_{\mathrm{bin}}(3/(2M))\bigr). \qquad \square
$$

---

### Lemma 4 (Holomorphic Neutral Block Count and Terminal Plaque Cover)

Fix $r \ge 2$, $p \ge 1$, $g = f^{\pm p}$, $\Theta > 0$, $\varepsilon \in (0, \varepsilon_*]$, $N \ge 1$, and $M \ge 8$. Let $\sigma_0 : \mathbb{D}(0,2) \to U_p$ be an injective $\varepsilon$-regular holomorphic map, let $B \subset K \cap \sigma_0(\overline{\mathbb{D}(0,1)})$ be a nonempty set on which the selected-time set $E = E_N^M(x, T_x\sigma_0)$ is constant, and let $(Q_j)_{j\in E}$ be sets in $\mathbb{C}^2$ with $\operatorname{diam}(Q_j) < 0.01\varepsilon$ such that $g^j(B) \subset Q_j$ for all $j \in E$.

Then there exists a finite family $\Psi(B)$ of complex-affine contractions $\psi : \mathbb{D}(0,2) \to \mathbb{D}(0, 1.13) \subset \mathbb{D}(0,2)$ such that:
1. $B \subset \bigcup_{\psi\in\Psi(B)} \sigma_0(\psi(\overline{\mathbb{D}(0,1)}))$;
2. for every $\psi \in \Psi(B)$, every $0 \le j \le N$, and every $u \in \overline{\mathbb{D}(0,1)}$, we have $g^j(\sigma_0(\psi(u))) \in U_p$ and $\|(g^j \circ \sigma_0 \circ \psi)'(u)\| \le 0.2\varepsilon < 1$;
3. setting $D := 16 B_r(g)$ (with $B_r(g)$ from Lemma 2),
   $$
   \log \#\Psi(B) \le (N - |E|)\Theta + N\log D + \frac{\log 400}{M}N + \log 400.
   $$

**Proof.**
We first prove the single-block estimate. Suppose $\sigma_v:\mathbb{D}(0,2) \to U_p$ is an $\varepsilon$-regular holomorphic map, $\ell \ge 1$, and $\varnothing \ne A \subset K \cap \sigma_v(\overline{\mathbb{D}(0,1)})$ satisfies $\sum_{j=0}^{q-1}\Phi_g(F_g^j(x, T_x\sigma_v)) < q\Theta$ for all $x \in A$ and $1 \le q \le \ell$. Iterate Lemma 2 for $\ell$ steps starting from $\mathcal{T}_0 := \{(\mathrm{Id}, \sigma_v)\}$: given $\mathcal{T}_{s-1}$, apply Lemma 2 to each $(\alpha, \sigma_u) \in \mathcal{T}_{s-1}$, form $(\alpha \circ \gamma_w,\, g\circ\sigma_u\circ\gamma_w)$, and keep only those pairs whose closed unit-disc image intersects $g^s(A)$ (since $g^s(A) \subset K$, every kept map satisfies $\sigma_w(\mathbb{D}(0,2)) \subset U_p$, and the kept images cover $g^s(A)$). Also $\alpha\circ\gamma_w$ maps $\mathbb{D}(0,2)$ into $\mathbb{D}(0, 1.13)$ and has $|(\alpha\circ\gamma_w)'| = |\alpha'|\cdot\tilde\rho_w < 1$.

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
Now partition $\mathcal{T}_\ell$ by the last depth $m \in \{0, 1, \dots, \ell\}$ at which the node's ancestor lies in $\mathcal{T}_m^{\mathrm{red}}$ (taking $m = 0$ if all ancestors at depths $1, \dots, \ell$ are blue). By Lemma 2(H3), each blue step multiplies the count by at most $B_r(g)$. Since $\Theta > 0$, $B_r(g) \ge 1$, and $\ell + 1 \le 2^\ell$ for all $\ell \ge 1$, we obtain
$$
\#\mathcal{T}_\ell \le B_r(g)^\ell + \sum_{m=1}^\ell 400\cdot 5^m e^{m\Theta} B_r(g)^{\ell - m} \le 400(\ell + 1)(5 B_r(g))^\ell e^{\ell\Theta} \le 400\,(10 B_r(g))^\ell e^{\ell\Theta} \le 400\, D^\ell e^{\ell\Theta}.
$$

Now advance from $t = 0$ to $t = N$ along the decomposition $\{1,\dots,N\} = E \sqcup \bigsqcup_{i=1}^q I_i$ of Lemma 3 ($q \le \lfloor N/M\rfloor + 1$), maintaining a collection $\mathcal{V}_t$ of pairs $(\psi_v, \sigma_v)$ where $\psi_v = \gamma_1\circ\cdots\circ\gamma_t$ is a composition of $t$ affine contractions from Lemma 2, $\sigma_v = g^t\circ\sigma_0\circ\psi_v : \mathbb{D}(0,2) \to U_p$ is $\varepsilon$-regular, and $g^t(B) \subset \bigcup_v \sigma_v(\overline{\mathbb{D}(0,1)})$ with every kept disc meeting $g^t(B)$:
- Start with $\mathcal{V}_0 := \{(\mathrm{Id}, \sigma_0)\}$.
- When $t+1 \in E$: apply Lemma 2 to each $(\psi_v, \sigma_v) \in \mathcal{V}_t$ and keep only children meeting $g^{t+1}(B) \subset Q_{t+1}$. By Lemma 2(H4), $\#\mathcal{V}_{t+1} \le 16 B_r(g)\,\#\mathcal{V}_t = D\,\#\mathcal{V}_t$.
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
2. for any finite Borel partition $\mathcal{B}$ of $F$ such that each nonempty atom $B \in \mathcal{B}$ is covered by $\{\sigma_0(\psi(\overline{\mathbb{D}(0,1)})) : \psi \in \Psi(B)\}$ with $\|(g^j\circ\sigma_0\circ\psi)'(u)\| \le 1$ for all $0 \le j \le N$ and $u \in \overline{\mathbb{D}(0,1)}$, there is a constant $C(\rho)$ (depending only on $\rho$) such that
   $$
   h_\nu(g) - \iota \le \frac{1}{N} H_\zeta(\mathcal{B}) + \frac{1}{N}\sum_{B\in\mathcal{B}} \zeta(B)\log\#\Psi(B) + \frac{\log C(\rho)}{N}.
   $$

**Proof.**
Take a measurable partition $\xi$ of $K$ subordinate to the unstable manifolds $W^u$ of $\nu$ with conditional measures $\nu_x^\xi$. By the Ledrappier–Young local entropy theorem along unstable manifolds (as used in `arXiv:2611.34165`, Lemma `lem:plaque-preparation`), $\lim_{\rho\to 0}\liminf_{N\to\infty}-\frac{1}{N}\log \nu_x^\xi(B_N^u(x,\rho)) = h_\nu(g)$ for $\nu$-a.e. $x$, where $B_N^u(x,\rho) := \{y \in \xi(x) : \|g^j(x) - g^j(y)\| < \rho \text{ for } 0\le j < N\}$. Pick $\rho > 0$ and $L \ge 1$ so that the set $E := \{x \in K : \nu_x^\xi(B_N^u(x,\rho)) \le e^{-N(h_\nu(g)-\iota/2)} \;\forall N \ge L\}$ has $\nu(E) > 0$. Intersect $E$ with the full-$\nu$-measure set of Lyapunov-regular points and Birkhoff-generic points for $\mathscr{F}$ (with respect to $\widehat\nu^u$), and select an atom $\xi(x_*)$ on which this intersection has positive conditional measure $\nu_{x_*}^\xi$. By Egorov's theorem and inner regularity, find a compact subset $F_0 \subset K \cap \xi(x_*)$ with $\nu_{x_*}^\xi(F_0) > 0$ on which the Birkhoff averages of all $\varphi \in \mathscr{F}$ converge uniformly to $\int\varphi\,d\widehat\nu^u$, and every $x \in F_0$ satisfies $\nu_{x_*}^\xi(B_N^u(x,\rho)) \le e^{-N(h_\nu(g)-\iota/2)}$ for all $N \ge L$.

Because $g$ is holomorphic, the local unstable manifold $W^u_{\mathrm{loc}}(x_*)$ is an injectively immersed holomorphic curve in $\mathbb{C}^2$ (by the holomorphic Pesin unstable manifold theorem, applied to $g^{-1}$ on $U_p$: the graph transform on holomorphic graphs preserves holomorphy under uniform convergence). Choose $y_0 \in \operatorname{supp}(\nu_{x_*}^\xi|_{F_0})$, where the support is taken in the second-countable intrinsic manifold topology of $W^u_{\mathrm{loc}}(x_*)$ (hence is nonempty), and choose an injective holomorphic chart $u:\mathbb{D}(0, r_0) \to W^u_{\mathrm{loc}}(x_*)$ with $u(0) = y_0$ and $u'(0) \ne 0$. Choose $\tau \in (0, r_0/2)$ so small that $\frac{1}{2}\|u'(0)\| \le \|u'(z)\| \le 2\|u'(0)\|$ on $\mathbb{D}(0, 2\tau)$ and $\tau\|u'(0)\| \le 0.05\varepsilon$. Then $\sigma_0(z) := u(\tau z)$ is an injective $\varepsilon$-regular holomorphic map with $\sigma_0(0) = y_0 \in K$, hence $\sigma_0(\mathbb{D}(0,2)) \subset U_p$, and $T_x\sigma_0 = E^u(x)$ for all $x \in F_0 \cap \sigma_0(\mathbb{D}(0,2))$. Set $F := F_0 \cap \sigma_0(\overline{\mathbb{D}(0,1)})$ (compact, with $\nu_{x_*}^\xi(F) > 0$ since $\sigma_0(\mathbb{D}(0,1))$ is an open neighborhood of $y_0$ in the intrinsic topology of $W^u_{\mathrm{loc}}(x_*)$) and $\zeta := \nu_{x_*}^\xi|_F / \nu_{x_*}^\xi(F)$. Choose $N_0 \ge L$ so that $\nu_{x_*}^\xi(F)^{-1} \le e^{N_0 \iota/2}$ and the uniform Birkhoff error is $< \iota$ for all $N \ge N_0$. Then (1) holds and $\zeta(B_N^u(x,\rho)) \le e^{-N(h_\nu(g)-\iota)}$ for all $x \in F$ and $N \ge N_0$.

For (2), cover $\overline{\mathbb{D}(0,1)}$ by $C(\rho) := (\lceil 2\sqrt{2}/\rho\rceil + 1)^2$ closed squares $S_1, \dots, S_{C(\rho)}$ of diameter $< \rho$. For each $\psi \in \Psi(B)$, each $S_t$, and any $x, y \in B \cap \sigma_0(\psi(S_t \cap \overline{\mathbb{D}(0,1)}))$, write $x = \sigma_0(\psi(u_1))$, $y = \sigma_0(\psi(u_2))$; since $S_t \cap \overline{\mathbb{D}(0,1)}$ is convex, the mean value inequality gives $\|g^j(x) - g^j(y)\| \le |u_1 - u_2| < \rho$ for all $0 \le j < N$, and $x, y \in F \subset \xi(x_*)$, so $y \in B_N^u(x,\rho)$. Hence $\zeta(B) \le C(\rho)\,\#\Psi(B)\,e^{-N(h_\nu(g)-\iota)}$. Taking logarithms on positive-mass atoms of $\mathcal{B}$, multiplying by $\zeta(B)$, and summing yields (2). $\square$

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

For the support property, define the compact sets $H_{\Theta,R}(g) := \{\widehat y \in \widehat K_{\mathbb{C}} : \sum_{j=1}^\ell \Phi_g(G^{-j}\widehat y) \ge \ell\Theta \text{ for } 1 \le \ell \le R\}$, so $H_{\Theta,R}(g) \downarrow H_\Theta(g)$ as $R \to \infty$. Fix $M \ge 8$ and $R \ge 1$. For any $j \in E_{N_n}^M(\widehat x)$ with $j \ge R$, Lemma 3(3) gives a record time $b \in [j, j+M-1]$ with $b \ge R$ and $G^b\widehat x \in H_{\Theta,R}(g)$, so $G^j\widehat x \in F_{M,R} := \bigcup_{s=0}^{M-1} G^{-s} H_{\Theta,R}(g)$ (compact!). Hence $\widehat\xi_n^M(\widehat K_{\mathbb{C}} \setminus F_{M,R}) \le R/N_n \to 0$. Since $F_{M,R}$ is closed, $\widehat\xi^M(F_{M,R}) \ge \limsup_n \widehat\xi_n^M(F_{M,R}) = \widehat\xi^M(\widehat K_{\mathbb{C}})$. Because the union over $0 \le s \le M-1$ is finite and $G^{-s} H_{\Theta,R}(g) \downarrow G^{-s} H_\Theta(g)$ as $R \to \infty$, we get $\widehat\xi^M(\bigcup_{s=0}^{M-1} G^{-s} H_\Theta(g)) = \widehat\xi^M(\widehat K_{\mathbb{C}})$. Letting $M \to \infty$ yields $\widehat\xi^\infty(\bigcup_{s\ge 0} G^{-s} H_\Theta(g)) = \widehat\xi^\infty(\widehat K_{\mathbb{C}})$. $\square$

---

## 5. Proof of Theorem A (Holomorphic Entropic Continuity)

Assume $|a| \le 1$, $\nu_n \in \mathcal{M}_e(f)$, $\nu_n \rightharpoonup \mu$ on $K$, $h_{\nu_n}(f) \to h_\mu(f)$, and $h_\rho(f) > 0$ for $\tau_\mu$-a.e. $\rho$. Then $h_\mu(f) = \int h_\rho(f)\,d\tau_\mu(\rho) > 0$, so $h_{\nu_n}(f) > 0$ for all large $n$; by Section 1, both $\nu_n$ (for large $n$) and $\tau_\mu$-a.e. $\rho$ are hyperbolic of complex type $(1,1)$. Discard finitely many $n$ so every $\nu_n$ has complex type $(1,1)$.

We prove $\widehat\nu_n^u \rightharpoonup \widehat\mu^u$; note that Lemmas 1–7 apply equally to $g = f^{-p}$ without requiring $|\det Df^{-1}| \le 1$ (the condition $|a| \le 1$ is used only to deduce complex type $(1,1)$ from $h_\rho(f) > 0$, which holds symmetrically for $f^{-1}$ since $h_{\nu_n}(f^{-1}) = h_{\nu_n}(f) \to h_\mu(f) = h_\mu(f^{-1})$ and the unstable lift of $f^{-1}$ is the stable lift $\widehat\nu^s$ of $f$). Thus the exact same argument applied to $f^{-1}$ yields $\widehat\nu_n^s \rightharpoonup \widehat\mu^s$. Convergence of $S^+(\nu_n, f) = \int \Phi_f\,d\widehat\nu_n^u \to \int \Phi_f\,d\widehat\mu^u = S^+(\mu, f)$ and $S^+(\nu_n, f^{-1}) = \int \Phi_{f^{-1}}\,d\widehat\nu_n^s \to \int \Phi_{f^{-1}}\,d\widehat\mu^s = S^+(\mu, f^{-1})$ then follows immediately from the continuity of $\Phi_f, \Phi_{f^{-1}}$ on $\widehat K_{\mathbb{C}}$.

Let $\widehat\eta$ be an arbitrary weak-$*$ subsequential limit of $(\widehat\nu_n^u)$ on $\widehat K_{\mathbb{C}}$, and pass to a subsequence along which $\widehat\nu_n^u \rightharpoonup \widehat\eta$. Then $\widehat\eta$ is $F_f$-invariant with $\pi_*\widehat\eta = \mu$. We prove $\widehat\eta = \widehat\mu^u$.

Fix an arbitrary $\delta \in (0, 1)$.
1. Since $h_\rho(f) > 0$ for $\tau_\mu$-a.e. $\rho$, choose $t > 0$ with $\tau_\mu(\{\rho \in \mathcal{M}_e(f) : h_\rho(f) \le t\}) < \delta/6$.
2. Choose $\vartheta \in (0, \min(h_\mu(f), t\delta/6))$.
3. Choose an integer $r \ge 2$ such that $\frac{4}{r-1}\log\mathfrak{M}_0 < \frac{t\delta}{12}$.
4. Recalling $D = 16 B_r(f^p) = 16 C_r^{\mathrm{hol}}\mathfrak{M}_0^{4p/(r-1)}(1 + p\log_2\mathfrak{M}_0)$, choose an integer $p \ge 1$ so large that
   $$
   \frac{\log(16 C_r^{\mathrm{hol}}) + \log(1 + p\log_2\mathfrak{M}_0)}{p} < \frac{t\delta}{12},
   \qquad\text{hence}\qquad
   \frac{\log D}{p} < \frac{t\delta}{6}.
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

Fix $\varepsilon \in (0, \varepsilon_*]$ for $(r, p, g)$. By Lemma 5(2), choose a finite Borel partition $\mathcal{Q}$ of $K$ with $\operatorname{mesh}(\mathcal{Q}) < 0.01\varepsilon$ and $\mu^{(p)}(\partial_K\mathcal{Q}) = 0$. Since $g|_K$ is a homeomorphism and $\mu^{(p)}$ is $g$-invariant, $\mu^{(p)}(\bigcup_{j\in\mathbb{Z}} g^{-j}\partial_K\mathcal{Q}) = 0$.

Let $(\varphi_j)_{j\ge 1}$ be a countable dense subset of the unit ball of $C(\widehat K_{\mathbb{C}})$, set $\mathscr{F}_n := \{\varphi_1, \dots, \varphi_n\}$, and pick $\iota_n \downarrow 0$. For each $n$, apply Lemma 6 to $(g, \nu_n^{(p)}, \varepsilon, \iota_n, \mathscr{F}_n)$ to obtain an $\varepsilon$-regular holomorphic map $\sigma_{0,n}:\mathbb{D}(0,2) \to U_p$, compact $F_n \subset K \cap \sigma_{0,n}(\overline{\mathbb{D}(0,1)})$, probability $\zeta_n$ on $F_n$, $\rho_n > 0$, and $N_{0,n} \ge 1$. Choose $N_n \ge \max(2n, N_{0,n})$ such that $\frac{\log C(\rho_n)}{N_n} < \iota_n$ (note $N_n$ is independent of $M$). Lift $\zeta_n$ to $\widehat\zeta_n$ on $\widehat K_{\mathbb{C}}$ via $x \mapsto (x, T_x\sigma_{0,n})$, and set $\widehat e_n := \frac{1}{N_n}\int\sum_{j=1}^{N_n}\delta_{G^j\widehat x}\,d\widehat\zeta_n(\widehat x)$. By Lemma 6(1), for every fixed $j$ and every $n \ge j$,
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
Writing $E = \mathrm{span}_{\mathbb{C}}(v_s + v_u)$ with $v_s \in E^s_x$, $v_u \in E^u_x$, if $v_s \ne 0$ then $\limsup_{\ell\to\infty}\frac{1}{\ell}\log\|Dg^{-\ell}_{g^s x}|_{E_s}\| \ge -\lambda^-(x,g) > 0$, contradicting $\le -\Theta/2 < 0$. Hence $v_s = 0$ and $E = E^u_x$ $\widehat\mu_1^{(p)}$-a.e., so $\widehat\mu_1^{(p)} = (\widehat\mu_1^{(p)})^u$.

*Total variation bound.* Let $\tau^{(p)}$ be the $g$-ergodic decomposition probability of $\mu^{(p)}$, and let $\sigma_0^{(p)}$ be the $g$-ergodic decomposition finite measure (of total mass $1 - \beta$) of $\mu^{(p)} - \beta\mu_1^{(p)}$. Then $\sigma_0^{(p)} \le \tau^{(p)}$ and entropy affinity yields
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

Set $\mu_1 := \frac{1}{p}\sum_{j=0}^{p-1} f_*^j \mu_1^{(p)} \in \mathcal{M}(f)$. Then $\beta\mu_1 \le \mu$, and by $F_f$-equivariance of $E^u$, $\frac{1}{p}\sum_{j=0}^{p-1}(F_f^j)_*(\widehat\mu_1^{(p)})^u = \widehat\mu_1^u$. Averaging $\beta(\widehat\mu_1^{(p)})^u \le \widehat\eta^{(p)}$ gives $\beta\widehat\mu_1^u \le \widehat\eta$, while $\beta\mu_1 \le \mu$ implies $\beta\widehat\mu_1^u \le \widehat\mu^u$. Both $\widehat\eta - \beta\widehat\mu_1^u$ and $\widehat\mu^u - \beta\widehat\mu_1^u$ are non-negative measures of mass $1 - \beta$, so
$$
\|\widehat\eta - \widehat\mu^u\|_{\mathrm{TV}} \le 2(1 - \beta) < \delta.
$$
Since $\delta \in (0,1)$ was arbitrary, $\widehat\eta = \widehat\mu^u$. As $\widehat K_{\mathbb{C}}$ is compact, the entire sequence converges: $\widehat\nu_n^u \rightharpoonup \widehat\mu^u$. $\square$

---

## 6. Proof of Theorem B (SPR, Local LDP, and Entropy Gap)

Assume $|a| \le 1$ by Section 1, and let $\tilde f \in \operatorname{Diff}^\infty(S^4)$ be the extension of Lemma 1. Note that for any real-valued $\beta_0$-Hölder function $h:\mathbb{C}^2 \to \mathbb{R}$, setting $\beta := \min(\beta_0, 1) \in (0,1]$ makes $d_{S^4}^\beta$ a metric on $S^4$, and the truncated McShane–Whitney extension
$$
\tilde h(z) := \min\!\left(\max_K h,\; \inf_{w\in K}\bigl(h(w) + L_h\, d_{S^4}(z, w)^\beta\bigr)\right)
$$
(where $L_h$ is the $\beta$-Hölder seminorm of $h|_K$ with respect to $d_{S^4}$) is a bounded $\beta$-Hölder function on $S^4$ satisfying $\tilde h|_K = h|_K$. By Example `e.Holder-is-Quasi-Holder` of `arXiv:2501.07455`, $\tilde h$ is $\beta$-quasi-Hölder on any Borel homoclinic class with $\|\tilde h\|_\beta' \le \|\tilde h\|_\beta$.

### Proof of (1) and (2)

Let $\phi:\mathbb{C}^2 \to \mathbb{R}$ be a Hölder continuous potential admitting a unique equilibrium state $\mu_\phi \in \mathcal{M}(f)$ with $h_{\mu_\phi}(f) > 0$. (In part (1), $\phi = 0$, and by Bedford–Lyubich–Smillie (1993) $\mu_0 = \mu$ is unique, ergodic, Bernoulli, and has $h_\mu(f) = \log d > 0$. Note also that if $\sup_K \phi < P_f(\phi)$, then $h_{\mu_\phi}(f) = P_f(\phi) - \int\phi\,d\mu_\phi \ge P_f(\phi) - \sup_K\phi > 0$; in particular, since $P_f(\phi) \ge h_\mu(f) + \int\phi\,d\mu \ge \log d + \min_K\phi$, this holds whenever $\max_K\phi - \min_K\phi < \log d$.)

By uniqueness of $\mu_\phi$, $\mu_\phi$ is ergodic (any ergodic decomposition $\mu_\phi = \int \rho\,d\tau$ gives $P_f(\phi) = \int P(f,\rho,\phi)\,d\tau$, so $P(f,\rho,\phi) = P_f(\phi)$ for $\tau$-a.e. $\rho$, forcing $\rho = \mu_\phi$). By Section 1, $\mu_\phi$ is hyperbolic of complex type $(1,1)$, with $\lambda^+(\mu_\phi) \ge \frac{1}{2}h_{\mu_\phi}(f) > 0 > -\frac{1}{2}h_{\mu_\phi}(f) \ge \lambda^-(\mu_\phi)$. By Proposition `p.homoclinic(3)` of `arXiv:2501.07455`, $\mu_\phi$ is carried by a unique Borel homoclinic class $X_\phi = \operatorname{HC}_{\tilde f}(p_\phi)$ for some hyperbolic periodic point $p_\phi \in S^4$. Since $\mu_\phi(K) = 1$, Katok's closing lemma produces hyperbolic periodic points homoclinically related to $\mu_\phi$ arbitrarily close to $\operatorname{supp}(\mu_\phi) \subset K$ whose orbits remain in $V$ forever, hence lie in $\bigcap_{n\in\mathbb{Z}}\tilde f^n(V) = K$; thus we may take $p_\phi \in K$.

Let $\tilde\phi:S^4\to\mathbb{R}$ be the bounded Hölder McShane–Whitney extension of $\phi|_K$. By Lemma 1(4), every $\tilde f$-invariant probability measure $\nu$ supported on $X_\phi$ satisfies $\nu(K) = 1$, so $P(\tilde f, \nu, \tilde\phi) = P(f, \nu, \phi) \le P_f(\phi)$. Since $\mu_\phi(X_\phi) = 1$, we have $P_{\mathrm{Bor}}(\tilde f|_{X_\phi}, \tilde\phi) = P_f(\phi)$.

We verify generalized (EH) and generalized (EC) (Remark `rem-CE-beyondentropy` of `arXiv:2501.07455`) for $(\tilde f|_{X_\phi}, \tilde\phi)$ (and, when $\phi = 0$, also for $(\tilde f|_K, 0)$, where $h_{\mathrm{Bor}}(\tilde f|_K) = \log d$):
Let $\nu_n \in \mathcal{M}_e(\tilde f|_{X_\phi})$ (or $\mathcal{M}_e(\tilde f|_K)$ when $\phi = 0$) satisfy $\nu_n \rightharpoonup \nu$ weak-$*$ on $S^4$ and $P(\tilde f, \nu_n, \tilde\phi) \to P_f(\phi)$. By Lemma 1(4), $\nu_n(K) = 1$ for all $n$, hence $\nu(K) = 1$. Since $\tilde f \in \operatorname{Diff}^\infty(S^4)$, Newhouse's upper semicontinuity theorem (1989) gives $h_\nu(f) \ge \limsup_{n\to\infty} h_{\nu_n}(f)$, and continuity of $\tilde\phi$ gives $\int \tilde\phi\,d\nu_n \to \int \tilde\phi\,d\nu$. Hence
$$
P(f, \nu, \phi) = h_\nu(f) + \int \phi\,d\nu \ge \limsup_{n\to\infty} P(\tilde f, \nu_n, \tilde\phi) = P_f(\phi).
$$
By uniqueness of $\mu_\phi$, we obtain $\nu = \mu_\phi$ and equality throughout, so $\lim_{n\to\infty} h_{\nu_n}(f) = h_{\mu_\phi}(f) > 0$.
- **Generalized (EH):** Since $\lambda^+(\mu_\phi) \ge \frac{1}{2}h_{\mu_\phi}(f) > \chi_\phi := \frac{1}{4}h_{\mu_\phi}(f) > 0 > -\chi_\phi > -\frac{1}{2}h_{\mu_\phi}(f) \ge \lambda^-(\mu_\phi)$, the real Lyapunov exponents of $\mu_\phi$ satisfy $\lambda^2 > \chi_\phi > -\chi_\phi > \lambda^3$ $\mu_\phi$-a.e. (with constant index $i(\mu_\phi) = 2$).
- **Generalized (EC):** Since $\nu_n \rightharpoonup \mu_\phi$, $h_{\nu_n}(f) \to h_{\mu_\phi}(f)$, and $\tau_{\mu_\phi} = \delta_{\mu_\phi}$ has $h_{\mu_\phi}(f) > 0$, Theorem A applies and yields $\lim_{n\to\infty} S^+(\nu_n, \tilde f) = \lim_{n\to\infty} S^+(\nu_n, f) = S^+(\mu_\phi, f) = S^+(\mu_\phi, \tilde f)$ (and likewise for $\tilde f^{-1}$).

By Theorem `thm-CE-SPR` and Remark `rem-CE-beyondentropy` of `arXiv:2501.07455`, $\tilde f|_{X_\phi}$ is generalized SPR for $\tilde\phi$ (with any parameter $\chi' \in (0, \chi_\phi)$); when $\phi = 0$, both $X = X_0$ and $K$ are SPR for $\tilde f$. By Theorem `t.equilibrium` of `arXiv:2501.07455` (via Addendum `a.SPR-coding`, choosing coding parameter $\chi_c < \chi'$), $\mu_\phi$ is the unique equilibrium state of $\tilde\phi$ on $X_\phi$ and is isomorphic to a Bernoulli scheme times a cyclic permutation of $p_\phi = \operatorname{per}(X_\phi)$ points. When $\phi = 0$, $\mu$ is Bernoulli (hence mixing), so $p_0 = 1$ (if $p_0 > 1$, $\mu$ would have a nontrivial cyclic factor and fail to be mixing).

Now let $g:\mathbb{C}^2 \to \mathbb{R}$ be any real-valued $\beta_g$-Hölder continuous observable with $\int g\,d\mu_\phi = 0$. Let $\beta := \min(\beta_g, 1) \in (0,1]$ and let $\tilde g:S^4\to\mathbb{R}$ be the bounded $\beta$-Hölder McShane–Whitney extension of $g|_K$. Since $\mu_\phi(K) = 1$, the process $(S_n(g))_{n\ge 1}$ under $\mu_\phi$ is identical to $(S_n(\tilde g))_{n\ge 1}$ under $\mu_\phi$ (with $\tilde f$). By Theorem `t.equilibrium(2)`, Section `ss-prop-equilibrium`, Theorem `t.asymp-var-diffeos`, Corollary `c.CLT-diffeos`, Theorem `t.ASIP-diffeo`, Theorem `t.LDP-diffeos`, and Lemma `l.large-deviation-diffeo` of `arXiv:2501.07455` (applied via the $\tilde\phi$-SPR Markov coding $\pi:\Sigma\to S^4$ of Addendum `a.SPR-coding` and the symbolic results Lemma `t.Free-Energy-CMS` and Theorem `t.LDP-CMS`):
- $\sigma_g^2 = \lim_{n\to\infty}\frac{1}{n}\mathrm{Var}_{\mu_\phi}(S_n(g))$ exists, and $\sigma_g^2 = 0 \iff \tilde g = u - u\circ\tilde f$ $\mu_\phi$-a.e. for some Borel $u:S^4\to\mathbb{R}$ (equivalently $g = u\circ f - u$ $\mu_\phi$-a.e. for some Borel $u:\mathbb{C}^2\to\mathbb{R}$, since $\mu_\phi(K)=1$) $\iff S_{\operatorname{per}(q)}(g)(q) = 0$ for every hyperbolic periodic point $q \in K$ homoclinically related to $\mu_\phi$ (note every such $q$ lies in $X_\phi$, hence in $K$ by Lemma 1(4) applied to $\frac{1}{\operatorname{per}(q)}\sum_{j=0}^{\operatorname{per}(q)-1}\delta_{\tilde f^j(q)}$).
- Suppose $g$ is not a $\mu_\phi$-a.e. measurable coboundary, so $\sigma_g^2 > 0$. Then $g|_K \not\equiv 0$, so $\|\tilde g\|_\beta' > 0$. Put $\psi := \tilde g / \|\tilde g\|_\beta'$, so $\|\psi\|_\beta' = 1$, $\int\psi\,d\mu_\phi = 0$, and $\sigma_\psi = \sigma_g / \|\tilde g\|_\beta' > 0$. Applying `t.LDP-diffeos` and `l.large-deviation-diffeo` (together with `t.Free-Energy-CMS` on $\Sigma$ for $\widehat\phi := \tilde\phi\circ\pi$ and $\widehat\psi$ from Lemma `l.psi-hat-Holder`, noting $\widehat\psi = \psi\circ\pi$ on $\pi^{-1}(X_\phi)$) yields constants $\varepsilon, c_1 > 0$ (depending only on $\tilde f, X_\phi, \tilde\phi, \beta$).
- For the $\tilde\phi \ne 0$ pressure identity (the analogue of `c.lift-pressure`): by Addendum `a.SPR-coding`, $(\Sigma, \pi)$ is pressure-full for $\tilde\phi$, so there exists $P_0 < P_{\mathrm{Bor}}(\tilde f|_{X_\phi}, \tilde\phi)$ such that every $\nu \in \mathcal{M}_e(\tilde f|_{X_\phi})$ with $P(\tilde f, \nu, \tilde\phi) > P_0$ lifts to an ergodic $\widehat\nu$ on $\Sigma$ with the same entropy and $\tilde\phi$-pressure (and the same $\tilde g$-integral since $\pi_*\widehat\nu = \nu$). Put $\delta_P := P_{\mathrm{Bor}}(\tilde f|_{X_\phi}, \tilde\phi) - P_0 > 0$ and $M_g := \sup_{X_\phi}|\tilde g|$; since $\sigma_g > 0$ and $\|\psi\|_\beta' = 1$ is an infimum over lifts of $\psi|_{X_\phi}$, we have $0 < M_g \le \|\tilde g\|_\beta'$ (and every $\nu \in \mathcal{M}_e(\tilde f|_{X_\phi})$ satisfies $|\int\tilde g\,d\nu| \le M_g$). For any $|t| < \delta_P / (2 M_g)$, we have $P_0 + |t|M_g < P_{\mathrm{Bor}}(\tilde f|_{X_\phi}, \tilde\phi) - |t|M_g \le P_{\mathrm{Bor}}(\tilde f|_{X_\phi}, \tilde\phi + t\tilde g)$, and every $\nu \in \mathcal{M}_e(\tilde f|_{X_\phi})$ with $P(\tilde f, \nu, \tilde\phi + t\tilde g) > P_0 + |t|M_g$ satisfies $P(\tilde f, \nu, \tilde\phi) > P_0$ and hence lifts to $\Sigma$, giving $P_{\mathrm{Bor}}(\tilde f|_{X_\phi}, \tilde\phi + t\tilde g) \le P_{\mathrm{Bor}}(\Sigma, \widehat\phi + t\widehat g)$ (with $\widehat g := \|\tilde g\|_\beta'\widehat\psi$). Property `($\Sigma$3)` of `t.SPR-coding` gives the reverse inequality, so $\Lambda_g(t) = P_{\mathrm{Bor}}(\Sigma, \widehat\phi + t\widehat g) - P_{\mathrm{Bor}}(\Sigma, \widehat\phi) = P_{\mathrm{Bor}}(\tilde f|_{X_\phi}, \tilde\phi + t\tilde g) - P_{\mathrm{Bor}}(\tilde f|_{X_\phi}, \tilde\phi)$ for all $|t| < \varepsilon_0 := \min(\varepsilon/\|\tilde g\|_\beta',\, \delta_P/(2M_g))$ (and for $\phi = 0$, `l.large-deviation-diffeo` already gives the pressure identity on $(-\varepsilon_0, \varepsilon_0)$ with $\varepsilon_0 := \varepsilon/\|\tilde g\|_\beta'$).
- Setting $c(s) := I_g(s) = I_\psi(s/\|\tilde g\|_\beta')$, and putting $c_1' := \min\bigl(c_1,\, \frac{1}{2M_\beta^2}\min(\varepsilon, \delta_P/2)\bigr)$ for $\phi \ne 0$ (and $c_1' := \min(c_1, \frac{\varepsilon}{2M_\beta^2})$ for $\phi = 0$), where $M_\beta$ is from `t.asymp-var-diffeos(4)` (so $\sigma_\psi \le M_\beta$ and $\sigma_g \le M_\beta\|\tilde g\|_\beta'$, and $c_1'$ depends only on $\tilde f, X_\phi, \tilde\phi, \beta$), and $c_0 := c_1' \sigma_g^4 / (\|\tilde g\|_\beta')^3 \le c_1 \sigma_\psi^4 \|\tilde g\|_\beta'$, we immediately obtain all stated $C^\infty$, derivative, curvature ($\frac{1}{2}\sigma_g^{-2} \le c'' \le 2\sigma_g^{-2}$), Legendre-duality, closed-set upper bound, open-set lower bound, CLT, and ASIP properties. Moreover, for every $s \in (-c_0, c_0)$, since $M_g \le \|\tilde g\|_\beta'$, we have $|c'(s)| = \bigl|\int_0^s c''(u)\,du\bigr| < 2 c_0 \sigma_g^{-2} = 2 c_1' \sigma_\psi^2 / \|\tilde g\|_\beta' \le \min(\varepsilon, \delta_P/2)/\|\tilde g\|_\beta' \le \varepsilon_0$ (for $\phi \ne 0$, and $\le \varepsilon/\|\tilde g\|_\beta' = \varepsilon_0$ for $\phi = 0$), so $t(s) := c'(s) \in (-\varepsilon_0, \varepsilon_0)$. By Fenchel–Moreau duality (since $\Lambda_g$ is finite and convex, hence continuous on $\mathbb{R}$), $t(s) \in \partial c(s)$ implies $s \in \partial\Lambda_g(t(s)) = \{\Lambda_g'(t(s))\}$, so $\Lambda_g'(t(s)) = s$ and $c(s) = s t(s) - \Lambda_g(t(s))$. Differentiating gives $\Lambda_g''(t(s)) = 1/c''(s) \ge \frac{1}{2}\sigma_g^2 > 0$. Since $\Lambda_g$ is real-analytic on $(-\varepsilon_0, \varepsilon_0)$ (by the proof of `t.Free-Energy-CMS` via `\cite[\S4]{Ruhr-Sarig}`), the real-analytic inverse function theorem implies that $t(s) = (\Lambda_g')^{-1}(s)$ and hence $c(s) = s t(s) - \Lambda_g(t(s))$ are real-analytic on $(-c_0, c_0)$.
- To verify $c(s) = 0 \iff s = 0$ globally on $\mathbb{R}$: $c$ is convex and non-negative with $c(0) = 0$; if $c(s_0) = 0$ for some $s_0 \ne 0$, convexity forces $c \equiv 0$ on the closed segment between $0$ and $s_0$, contradicting $c'' \ge \frac{1}{2}\sigma_g^{-2} > 0$ on $(-c_0, c_0)$.
- To verify the **strict** tail limit for every $\varepsilon \in (0, c_0)$: since $c$ is $C^\infty$ and strictly convex on $(-c_0, c_0)$ with $c'(0) = 0$, $c$ is continuous and strictly increasing on $[0, c_0)$, and since $c$ is convex on $\mathbb{R}$ with $c'(\varepsilon) > 0$, we have $\inf_{[\varepsilon, \infty)} c = c(\varepsilon) = \inf_{(\varepsilon, c_0)} c$. Applying `t.LDP-diffeos(1)` to the closed set $F = [\varepsilon, \infty)$ and `t.LDP-diffeos(2)` to the open set $G = (\varepsilon, c_0)$, and using $\{S_n(g)/n \in (\varepsilon, c_0)\} \subset \{S_n(g)/n > \varepsilon\} \subset \{S_n(g)/n \ge \varepsilon\} \subset \{S_n(g)/n \in [\varepsilon, \infty)\}$, gives
  $$
  -c(\varepsilon) = -\inf_{(\varepsilon, c_0)} c \le \liminf_{n\to\infty}\frac{1}{n}\log\mu_\phi(S_n(g)/n > \varepsilon) \le \limsup_{n\to\infty}\frac{1}{n}\log\mu_\phi(S_n(g)/n \ge \varepsilon) \le -\inf_{[\varepsilon,\infty)} c = -c(\varepsilon).
  $$
  Applying the same argument to $-g$ (with $I_{-g}(s) = I_g(-s)$ and $\sigma_{-g} = \sigma_g$) gives the symmetric lower-tail limit $\lim_{n\to\infty}\frac{1}{n}\log\mu_\phi(S_n(g)/n < -\varepsilon) = -c(-\varepsilon)$.

### Proof of (3) (Entropy Gap $h_1(f) < \log d$)

Define $h_1(f) := \sup\{h_\nu(f) : \nu \in \mathcal{M}_e(f),\; \nu(X) = 0\}$ (with $\sup\varnothing := 0$). We prove $h_1(f) < \log d$.

Suppose for contradiction that there exists a sequence $\nu_n \in \mathcal{M}_e(f)$ with $\nu_n(X) = 0$ and $h_{\nu_n}(f) \to \log d$. Since $K$ is compact, passing to a subsequence, $\nu_n \rightharpoonup \nu$ for some $\nu \in \mathcal{M}(f)$ on $K$. By Newhouse's upper semicontinuity theorem on $S^4$, $h_\nu(f) \ge \limsup_n h_{\nu_n}(f) = \log d$. By uniqueness of the MME $\mu$, we get $\nu = \mu$.

Since $K$ is SPR for $\tilde f$ (part (1)), by Definition `def-SPR-diffeo` (`d.SPR-potential`) of `arXiv:2501.07455` there exists $\chi_0 > 0$ such that, picking $\varepsilon_1 \in (0, \chi_0/100)$, there are a Borel $(\chi_0, \varepsilon_1)$-Pesin block $\Lambda \subset S^4$ (with uniform constant $K_P > 0$ in `e.def-pesin` of `arXiv:2501.07455`), a threshold $h_0 < \log d$, and $\tau > 0$ such that every $\rho \in \mathcal{M}_e(\tilde f|_K)$ with $h_\rho(\tilde f) > h_0$ satisfies $\rho(\Lambda) > \tau$. Set $\Lambda^* := \overline{\Lambda \cap \{x \in K : \dim E^s(x) = \dim E^u(x) = 2\}} \subset K$. To see that $\Lambda^*$ is a compact $(\chi_0, \varepsilon_1)$-Pesin block with constant dimensions $(2,2)$, let $y_m \in \Lambda \cap \{x \in K : \dim E^s = \dim E^u = 2\}$ converge to $y \in \Lambda^*$. By compactness of $\mathfrak{G}(2, S^4)$ and diagonal extraction over $n \in \mathbb{Z}$, passing to a subsequence yields $D\tilde f$-invariant $2$-planes $F^s(\tilde f^n(y)), F^u(\tilde f^n(y)) \subset T_{\tilde f^n(y)}S^4$ satisfying `e.def-pesin` with the same constant $K_P$ by continuity of $D\tilde f^{\pm k}$. If $v \in F^s(\tilde f^n(y)) \cap F^u(\tilde f^n(y))$, then for every $k \ge 0$,
$$
\|v\| = \|D\tilde f^{-k}(D\tilde f^k v)\| \le K_P e^{-\chi_0 k + \varepsilon_1|n+k|}\|D\tilde f^k v\| \le K_P^2 e^{-(2\chi_0 - \varepsilon_1)k + 2\varepsilon_1|n|}\|v\| \xrightarrow[k\to\infty]{} 0
$$
(since $\varepsilon_1 < \chi_0/100 < 2\chi_0$), so $v = 0$ and $T_{\tilde f^n(y)}S^4 = F^s(\tilde f^n(y)) \oplus F^u(\tilde f^n(y))$; moreover, since $\varepsilon_1 < \chi_0$, $F^s(\tilde f^n(y)) = \{v : \sup_{k\ge 0}\|D\tilde f^k v\| < \infty\}$ and $F^u(\tilde f^n(y)) = \{v : \sup_{k\ge 0}\|D\tilde f^{-k} v\| < \infty\}$ are uniquely determined (independent of the approximating sequence). Hence $\Lambda^*$ is a compact $(\chi_0, \varepsilon_1)$-Pesin block of constant dimensions $(2,2)$. For all large $n$, $h_{\nu_n}(f) > h_0$ and $\nu_n$ is hyperbolic of complex type $(1,1)$ on $K$, so $\nu_n(\Lambda^*) > \tau$ and $\nu_n(\NUH'(\tilde f)) = 1$. Passing to the weak-$*$ limit also gives $\mu(\Lambda^*) \ge \tau > 0$.

By uniform Pesin stable/unstable manifold theory on the compact $(\chi_0, \varepsilon_1)$-Pesin block $\Lambda^*$, there exists $\delta_0 > 0$ such that for any two points $x, y \in \Lambda^* \cap \NUH'(\tilde f)$ with $d_{S^4}(x, y) < \delta_0$, we have both $W^u_{\mathrm{loc}}(x) \pitchfork W^s_{\mathrm{loc}}(y) \ne \varnothing$ and $W^s_{\mathrm{loc}}(x) \pitchfork W^u_{\mathrm{loc}}(y) \ne \varnothing$, hence $x \sim y$. Let $S := \operatorname{supp}(\mu|_{\Lambda^*\cap X})$ (a nonempty compact subset of $\Lambda^*$, since $\mu(\Lambda^*\cap X) = \mu(\Lambda^*) \ge \tau > 0$). For every $z \in S$, we have $\mu(B(z, \delta_0/2) \cap \Lambda^* \cap X) > 0$, so we may pick a point $x_z \in B(z, \delta_0/2) \cap \Lambda^* \cap X$; note $B(z, \delta_0/2) \subset B(x_z, \delta_0)$. By compactness of $S$, choose finitely many points $x_1, \dots, x_L \in \Lambda^* \cap X$ such that $S \subset \bigcup_{j=1}^L B(x_j, \delta_0)$. Set $F := \Lambda^* \setminus \bigcup_{j=1}^L B(x_j, \delta_0)$. Then $F$ is closed, and since $\mu(X) = 1$ and $S^4$ is second-countable, $\mu(F) = \mu(\Lambda^* \cap X \setminus \bigcup_{j=1}^L B(x_j, \delta_0)) \le \mu(\Lambda^* \cap X \setminus S) = 0$.

By weak-$*$ convergence $\nu_n \rightharpoonup \mu$ and closedness of $F$, $\limsup_{n\to\infty} \nu_n(F) \le \mu(F) = 0$. Therefore, for all sufficiently large $n$,
$$
\nu_n\!\left(\Lambda^* \cap \bigcup_{j=1}^L B(x_j, \delta_0)\right) = \nu_n(\Lambda^*) - \nu_n(F) > \tau - \frac{\tau}{2} = \frac{\tau}{2} > 0.
$$
Fix such an $n$. There exists $j \in \{1, \dots, L\}$ with $\nu_n(\Lambda^* \cap B(x_j, \delta_0) \cap \NUH'(\tilde f)) = \nu_n(\Lambda^* \cap B(x_j, \delta_0)) > 0$. Every point $y \in \Lambda^* \cap B(x_j, \delta_0) \cap \NUH'(\tilde f)$ satisfies $d_{S^4}(x_j, y) < \delta_0$ and $x_j \in \Lambda^* \cap X \subset \Lambda^* \cap \NUH'(\tilde f)$, hence $y \sim x_j \sim p$, so $y \in X$. Thus $\nu_n(X) > 0$. By ergodicity of $\nu_n$ and $\tilde f$-invariance of $X$, $\nu_n(X) = 1$, contradicting $\nu_n(X) = 0$. Therefore $h_1(f) < \log d$.

Finally, let $\phi:\mathbb{C}^2 \to \mathbb{R}$ be any Hölder continuous potential with $\max_K \phi - \min_K \phi < \log d - h_1(f)$. Note
$$
P_f(\phi) \ge P(f, \mu, \phi) = \log d + \int \phi\,d\mu \ge \log d + \min_K \phi.
$$
For every $\nu \in \mathcal{M}_e(f)$ with $\nu(X) = 0$, we have
$$
P(f, \nu, \phi) \le h_1(f) + \max_K \phi < \log d + \min_K \phi \le P_f(\phi).
$$
Put $\gamma_\phi := \log d - (\max_K \phi - \min_K \phi) > h_1(f) \ge 0$. Since $K$ is compact and $\tilde f \in \operatorname{Diff}^\infty(S^4)$ has upper semicontinuous entropy, $P_f(\phi)$ is attained on $K$, and by ergodic decomposition every maximizing ergodic measure $\rho$ satisfies $\rho(X) = 1$ (so $P_{\mathrm{Bor}}(\tilde f|_X, \tilde\phi) = P_f(\phi)$). Moreover, if $\nu_n \in \mathcal{M}_e(\tilde f|_X)$ satisfies $P(\tilde f, \nu_n, \tilde\phi) \to P_f(\phi)$ and $\nu_n \rightharpoonup \nu$ on $S^4$, then $\nu(K) = 1$ (Lemma 1(4)) and Newhouse upper semicontinuity gives $P(f, \nu, \phi) = P_f(\phi)$ and $h_{\nu_n}(f) \to h_\nu(f)$. Every ergodic component $\rho$ of $\nu$ satisfies $P(f, \rho, \phi) = P_f(\phi)$, hence $h_\rho(f) = P_f(\phi) - \int\phi\,d\rho \ge (\log d + \min_K\phi) - \max_K\phi = \gamma_\phi > 0$. By Section 1, $\lambda^+(\rho) \ge \frac{1}{2}\gamma_\phi > \frac{1}{4}\gamma_\phi > 0 > -\frac{1}{4}\gamma_\phi > -\frac{1}{2}\gamma_\phi \ge \lambda^-(\rho)$ for $\tau_\nu$-a.e. $\rho$ (generalized (EH) with $\chi = \frac{1}{4}\gamma_\phi$ and $i(\nu) = 2$), and Theorem A gives $S^+(\nu_n, f) \to S^+(\nu, f)$ (generalized (EC)). By Remark `rem-CE-beyondentropy` and Theorem `t.equilibrium` of `arXiv:2501.07455` (with $p = \operatorname{per}(X) = 1$), $\tilde\phi$ is SPR on $X$ and admits a unique equilibrium state $\mu_\phi$ on $X$. Since no ergodic measure with $\nu(X) = 0$ attains $P_f(\phi)$, $\mu_\phi$ is the unique equilibrium state of $(f, \phi)$ on all of $\mathbb{C}^2$, has $h_{\mu_\phi}(f) \ge \gamma_\phi > h_1(f) \ge 0$, is Bernoulli, exponentially mixing for Hölder observables, and satisfies all conclusions of part (2). $\square$

---

## 7. Proof of Proposition C (Sharpness Counterexample)

Fix $0 < |a| < 1$, let $\alpha := (\sqrt{5}-1)/2$, $\lambda_1 := e^{2\pi i\alpha}$, $\lambda_2 := a e^{-2\pi i\alpha}$, $c := \lambda_1 + \lambda_2$, and set $f(x,y) := (x^2 + cx - ay,\, x)$. Then $f$ is a quadratic complex Hénon map ($d = 2$) with constant Jacobian $\det Df = a$, fixed point $(0,0)$, and eigenvalues $\lambda_1, \lambda_2$ at $(0,0)$ (since $\lambda^2 - c\lambda + a = (\lambda - \lambda_1)(\lambda - \lambda_2)$).

*Step 1: Siegel linearization and invariant circle $\Gamma$.* First, for all integers $q \ge 1$, letting $p \in \mathbb{Z}$ minimize $|q\alpha - p| \le 1/2$, since $\alpha^2 + \alpha - 1 = 0$ we have $|p^2 + pq - q^2| \ge 1$, hence
$$
\|q\alpha\| = |q\alpha - p| = \frac{|p^2 + pq - q^2|}{q\,|q\alpha + p + q|} \ge \frac{1}{q\bigl((2\alpha + 1)q + 1/2\bigr)} = \frac{1}{q(\sqrt{5}\,q + 1/2)} \ge \frac{1}{3q},
$$
so $|e^{2\pi i q\alpha} - 1| = 2\sin(\pi\|q\alpha\|) \ge 4\|q\alpha\| \ge \frac{4}{3q}$. Checking all multi-indices $(m_1, m_2) \in \mathbb{Z}_{\ge 0}^2$ with $m_1 + m_2 \ge 2$:
- $|\lambda_1^{m_1}\lambda_2^{m_2} - \lambda_1| = |a^{m_2} e^{2\pi i(m_1-m_2-1)\alpha} - 1|$ is $\ge 1 - |a|$ if $m_2 \ge 1$, and $\ge \frac{4}{3(m_1-1)}$ if $m_2 = 0$;
- $|\lambda_1^{m_1}\lambda_2^{m_2} - \lambda_2| = |a|\cdot|a^{m_2-1} e^{2\pi i(m_1-m_2+1)\alpha} - 1|$ is $\ge 1 - |a|$ if $m_2 = 0$, $\ge |a|(1 - |a|)$ if $m_2 \ge 2$, and $\ge \frac{4|a|}{3m_1}$ if $m_2 = 1$.

Thus $(\lambda_1, \lambda_2)$ satisfies the Siegel Diophantine condition in $\mathbb{C}^2$ of order $1$. By Siegel's linearization theorem (Siegel 1942 / Sternberg / Zehnder), there exists a biholomorphism $H: U \to \mathbb{D}(0, r_0)^2$ around $(0,0)$ with $H(0,0) = (0,0)$ conjugating $f$ to $L(z,w) = (\lambda_1 z, \lambda_2 w)$. Fix $r \in (0, r_0)$, set
$$
\Delta := H^{-1}\bigl(\overline{\mathbb{D}(0,r)} \times \overline{\mathbb{D}(0,r)}\bigr), \qquad
\Gamma := H^{-1}\bigl(\{|z| = r,\, w = 0\}\bigr).
$$
Then $f(\Delta) \subset \Delta$, $f(\Gamma) = \Gamma$ (hence $\Gamma \subset K$, as orbits in $\Gamma$ stay bounded for all $n\in\mathbb{Z}$), and the real-analytic embedding $\gamma:\mathbb{T} \to \Gamma$, $\gamma(\theta) := H^{-1}(r e^{2\pi i\theta}, 0)$, conjugates the irrational rotation $R_\alpha(\theta) = \theta + \alpha \pmod 1$ to $f|_\Gamma$. By unique ergodicity of $R_\alpha$, $\mu_0 := \gamma_*\mathrm{Leb}_{\mathbb{T}}$ is the unique $f$-invariant probability measure supported on $\Gamma$, and $h_{\mu_0}(f) = 0$.

*Step 2: Globally Lipschitz potential $\phi$ with unique equilibrium state $\mu_0$.* Since $\Gamma \subset \operatorname{int}(\Delta)$ is compact, $\eta := \operatorname{dist}(\Gamma, \partial\Delta) > 0$. Set $C := (\log 2 + 1)/\eta$ and define the globally $C$-Lipschitz potential $\phi(z) := -C\operatorname{dist}(z, \Gamma)$. Note $P(f, \mu_0, \phi) = 0$. Let $\nu \in \mathcal{M}_e(f)$ be any ergodic measure with $\nu \ne \mu_0$. Since $f(\Delta) \subset \Delta$, ergodicity forces $\nu(\Delta) \in \{0, 1\}$.
- If $\nu(\Delta) = 1$: since $L^n(z,w) = (\lambda_1^n z, \lambda_2^n w)$ with $|\lambda_2| = |a| < 1$, Poincaré recurrence forces $\operatorname{supp}(\nu) \subset H^{-1}(\overline{\mathbb{D}(0,r)}\times\{0\})$, where $f$ is conjugate to an isometric rotation, so $h_\nu(f) = 0$. By unique ergodicity on $\Gamma$, $\nu(\Gamma) < 1$, so $\int\operatorname{dist}(\cdot,\Gamma)\,d\nu > 0$ and $P(f,\nu,\phi) < 0$.
- If $\nu(\Delta) = 0$: then $\operatorname{dist}(z,\Gamma) \ge \eta$ $\nu$-a.e. and $h_\nu(f) \le h_{\mathrm{top}}(f) = \log 2$, so $P(f,\nu,\phi) \le \log 2 - C\eta = -1 < 0$.

By ergodic decomposition, $\mu_0$ is the unique equilibrium state of $(f, \phi)$ on $\mathbb{C}^2$.

*Step 3: Lacunary $\beta$-Hölder non-coboundary with limit $-\infty$.* Fix $\beta \in (0, 1)$. Let $(q_k)_{k\ge 1}$ be the Fibonacci denominators ($q_1 = 1, q_2 = 2, q_{k+1} = q_k + q_{k-1}$), satisfying $q_k\alpha - p_k = (-1)^k \varphi^{-(k+1)}$ where $\varphi = (1+\sqrt{5})/2$ and $q_k = (\varphi^{k+1} - (-\varphi)^{-(k+1)})/\sqrt{5}$. In particular, for all $k \ge 5$, $q_k\|q_k\alpha\| = (1 - (-\varphi^{-2})^{k+1})/\sqrt{5} \in (0.445, 0.450)$, so the Dirichlet amplitude satisfies
$$
\frac{1}{q_k}\left|\frac{\sin(\pi q_k^2\alpha)}{\sin(\pi q_k\alpha)}\right|
= \frac{\sin(\pi q_k\|q_k\alpha\|)}{q_k\sin(\pi\|q_k\alpha\|)}
\ge \frac{\sin(0.45\pi)}{0.45\pi} > 0.69
$$
(and converges to $\frac{\sqrt{5}\sin(\pi/\sqrt{5})}{\pi} \approx 0.70200$ as $k\to\infty$). Choose a subsequence $n_j = q_{k_j}$ with $k_1 \ge 5$ and $n_j \ge (20 n_{j-1})^{1/\min(\beta, 1-\beta)}$ for all $j \ge 2$, and define on $\mathbb{T} = \mathbb{R}/\mathbb{Z}$:
$$
g_0(\theta) := \sum_{j=1}^\infty n_j^{-\beta} \cos(2\pi n_j\theta).
$$
Then $\int_{\mathbb{T}} g_0\,d\mathrm{Leb} = 0$, and for $\theta_1, \theta_2 \in \mathbb{T}$ with $h := d_{\mathbb{T}}(\theta_1, \theta_2) \in (0, 1/2]$, splitting at $n_j \le h^{-1}$ vs $n_j > h^{-1}$ (using $\sum_{i < j} n_i^{1-\beta} \le \frac{1}{19} n_j^{1-\beta}$ and $\sum_{i > j} n_i^{-\beta} \le \frac{1}{19} n_j^{-\beta}$) yields
$$
|g_0(\theta_1) - g_0(\theta_2)| \le 2\pi h \sum_{n_j \le h^{-1}} n_j^{1-\beta} + 2\sum_{n_j > h^{-1}} n_j^{-\beta} \le \frac{20}{19}(2\pi + 2)\,h^\beta,
$$
so $g_0$ is $\beta$-Hölder. Since $\gamma:\mathbb{T}\to\Gamma$ is a real-analytic (hence bi-Lipschitz) diffeomorphism, extend $g_0\circ\gamma^{-1}$ via McShane–Whitney to a bounded $\beta$-Hölder observable $g:\mathbb{C}^2\to\mathbb{R}$. Then $\int g\,d\mu_0 = 0$.

For each $j \ge 2$, evaluate $S_{n_j}(g_0)(\theta)$:
- The $i = j$ term is $n_j^{-\beta}\frac{\sin(\pi n_j^2\alpha)}{\sin(\pi n_j\alpha)}\cos(2\pi n_j\theta + \pi n_j(n_j-1)\alpha)$, which has modulus $\ge 0.69 \cdot \frac{1}{2} n_j^{1-\beta} = 0.345\,n_j^{1-\beta}$ on the set $E_j \subset \mathbb{T}$ where $|\cos(2\pi n_j\theta + \pi n_j(n_j-1)\alpha)| \ge \frac{1}{2}$; note $\mathrm{Leb}(E_j) = \frac{2}{3}$.
- For $i < j$, $|S_{n_j}(\cos(2\pi n_i\cdot))(\theta)| \le \frac{2}{|e^{2\pi i n_i\alpha} - 1|} \le \frac{3}{2} n_i$, so $\sum_{i<j} n_i^{-\beta}|S_{n_j}(\cos(2\pi n_i\cdot))| \le \frac{3}{2}\cdot\frac{1}{19}n_j^{1-\beta} < 0.08\,n_j^{1-\beta}$.
- For $i > j$, $\sum_{i>j} n_i^{-\beta}|S_{n_j}(\cos(2\pi n_i\cdot))| \le n_j \sum_{i>j} n_i^{-\beta} \le \frac{1}{19} n_j^{1-\beta} < 0.06\,n_j^{1-\beta}$.

Thus $|S_{n_j}(g_0)(\theta)| \ge (0.345 - 0.08 - 0.06)n_j^{1-\beta} > 0.2\,n_j^{1-\beta} \to +\infty$ for all $\theta \in E_j$. If $g$ were a measurable coboundary $u\circ f - u$ $\mu_0$-a.e., then $S_{n_j}(g_0) = v\circ R_\alpha^{n_j} - v$ $\mathrm{Leb}$-a.e. for $v = u\circ\gamma$. By Lusin's theorem, choose compact $C \subset \mathbb{T}$ with $\mathrm{Leb}(C) > \frac{11}{12}$ on which $v$ is uniformly continuous; since $n_j\alpha \to 0 \pmod 1$, for all large $j$ we have $|v(R_\alpha^{n_j}\theta) - v(\theta)| < 1$ on $C \cap R_\alpha^{-n_j}(C)$, which has measure $> \frac{5}{6}$. This intersects $E_j$ (measure $\frac{2}{3}$), contradicting $|S_{n_j}(g_0)| > 0.2\,n_j^{1-\beta} > 1$ for large $j$. Hence $g$ is not a $\mu_0$-a.e. measurable coboundary.

Finally, because $R_\alpha$ is uniquely ergodic and $g_0 \in C(\mathbb{T})$ has mean $0$, $S_n(g_0)/n \to 0$ **uniformly** on $\mathbb{T}$. Therefore, for every $\varepsilon > 0$, $\mu_0(\{x \in \mathbb{C}^2 : S_n(g)(x)/n > \varepsilon\}) = 0$ for all sufficiently large $n$, giving $\lim_{n\to\infty}\frac{1}{n}\log\mu_0(\{S_n(g)/n > \varepsilon\}) = -\infty$. $\square$

---

## 8. Numerical Sanity Checks (Supporting Check Only, Not Part of Proof)

The accompanying script [verify_constants.py](file://verify_constants.py) independently checks (i) all numerical, combinatorial, and distortion inequalities in Lemmas 2 and 4, (ii) the quadtree distortion bound, bad-square distance bound $d_{\min} < 20r\ell$, and bad-square count bound $2\pi(r-2)(20r+3)^2$ across $12$ adversarial complex polynomial derivatives (including constant, triple/clustered roots), (iii) a sample degree-$6$ composition of two generalized Hénon maps on $V^+$, and (iv) the golden-mean Diophantine constant and Dirichlet limit in Proposition C.

Reproduction command:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-010246/verify_constants.py
```

Observed output:
```text
[PASS] All numerical, combinatorial, and distortion inequalities verified.
[PASS] All 12 adversarial quadtree cases passed (max_leaves=4096, max bad/bound=0.032120).
[PASS] Composition k=2 filtration verified; golden-mean min n|e^(2pi i n alpha)-1|=1.86406, Dirichlet limit=0.70200 (last convergent=0.70200).
```

---

## 9. Literature Consulted

Only papers opened and inspected directly during this work are listed below:
1. P. Berger et al., *Hénon maps: a list of open problems*, Arnold Math. J. **10** (2024), 585–620 (Section 9 by F. Bianchi and T.-C. Dinh, Problems 4–7 and Questions 35–37).
2. F. Bianchi and T.-C. Dinh, *Every complex Hénon map is exponentially mixing of all orders and satisfies the CLT*, Forum Math. Sigma **12** (2024), e4 (`arXiv:2301.13535`).
3. M. Vergamini and H. Wu, *Mixing and CLT for Hénon–Sibony maps: plurisubharmonic observables*, Comment. Math. Helv. (2026) (`arXiv:2407.15418`).
4. J. Buzzi, S. Crovisier, and O. Sarig, *Strong positive recurrence and exponential mixing for diffeomorphisms* (`arXiv:2501.07455`, Jan 2025; J. Amer. Math. Soc.).
5. F. Bianchi and W. He, *A thermodynamic path metric for complex Hénon maps* (`arXiv:2606.29363`, Jun 2026).
6. J. Buzzi, *Chaos on surfaces and beyond: a new notion of dynamical hyperbolicity* (`arXiv:2606.30939`, ICM 2026).
7. H. de Thélin, T.-C. Dinh, and L. Kaufmann, *Quantitative Dynamics of complex Hénon maps* (`arXiv:2609.36105`, Sep 2026).
8. S. Luo and D. Yang, *Strong positive recurrence for potential and exponential mixing of equilibrium states of surface diffeomorphisms* (`arXiv:2602.04275`, Feb 2026; abstract read).
9. D. Burguet, G. Liao, and R. Tong, *Entropic continuity of Lyapunov exponents in arbitrary dimension* (`arXiv:2611.34165`, Nov 2026).

Classical standard results cited via the above papers (not re-proved here): Friedland–Milnor (1989) normal form and filtration; Bedford–Lyubich–Smillie (1993) uniqueness/Bernoulli property of the MME $\mu$ of entropy $\log d$; Newhouse (1989) upper semicontinuity of metric entropy for $C^\infty$ diffeomorphisms; Pesin/Katok theory (including holomorphic unstable manifolds and Katok closing lemma); Ledrappier–Young (1985) local entropy formula along unstable manifolds; Ruelle's entropy inequality; Hirsch's isotopy extension theorem; Siegel's linearization theorem (1942) in $\mathbb{C}^2$.
