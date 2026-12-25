# Growth Thresholds for General Edge-Time Laws in Long-Range First-Passage Percolation (PC-012916)

## 1. Answer and Main Theorem

**Answer.** **No positive moment condition (and no upper-tail condition) on $\omega$ is required.** For every dimension $d \ge 1$ and every exponent $s > 0$, whenever the i.i.d. edge noises $(\omega_e)_{e \in E}$ take values in $(0, \infty]$ and satisfy the two-sided polynomial lower-tail bound $c_1 t^s \le \mathbb{P}(\omega \le t) \le c_2 t^s$ for all sufficiently small $t > 0$ (which automatically gives $\mathbb{P}(\omega = 0) = 0$ and $\mathbb{P}(\omega < \infty) \ge c_1 t_0^s > 0$, and holds in particular for every positive real-valued random variable satisfying the problem hypothesis regardless of how heavy its upper tail is—even when $\mathbb{E}[\omega^\zeta] = \infty$ for all $\zeta > 0$, even when $\mathbb{E}[\log(1+\omega)] = \infty$, and even when $\mathbb{P}(\omega = \infty) \in (0, 1 - c_1 t_0^s]$), the three transition values of $\alpha$ separating the four open growth regimes are precisely
$$\frac{d}{s}, \qquad \frac{2d}{s}, \qquad 1 + \frac{2d}{s}.$$
Furthermore, no positive moment condition is needed even for finiteness of all positive moments $\mathbb{E}[T(0, x)^p] < \infty$ ($p \in [1, \infty)$), for $L^p$ convergence in the linear regime, or for the almost-sure shape theorem in the linear regime.

### Comparison with Prior Literature

The problem originates in Chatterjee and Dey (arXiv:1309.5757, Sec. 1.8), who proved the four regimes for exponential edge noises and positive powers of exponentials (all moments finite) and asked for the transitions under $\mathbb{P}(\omega \le t) = \Theta(t^s)$ near $0$ "under appropriate moment conditions." Subsequent works established:

- **arXiv:2609.20422v1** (Chatterjee, Dey, and Kim, Sep 2026): proved upper bounds for inhomogeneous long-range FPP (including the homogeneous case $V \equiv 1$ via Remarks 3.2 and 3.4) in Regimes $\mathrm{I_E}$ (Thm. 3.1), $\mathrm{III}$ (Thm. 3.3), $\mathrm{IV_E}$ (Thm. 3.5), and $\mathrm{V}$ (Thm. 3.6), under global Assumption (A4), which includes $\mathbb{E}[\omega^\zeta] < \infty$ for some $\zeta > 0$. (In fact, their proof of Theorem 3.1 never uses $\mathbb{E}[\omega^\zeta] < \infty$, whereas Theorems 3.3, 3.5, and 3.6 use it via Proposition 3.7.)
- **arXiv:2610.37180v1** (Chatterjee and Dey, Oct 2026): in $d = 1$, assuming $\mathbb{P}(\omega \le t) = t^{\theta+o(1)}$ as $t \downarrow 0$ and $\mathbb{E}[\omega^\zeta] < \infty$ for some $\zeta > 0$, proved positive linear speed for $\alpha > 1 + 2/\theta$ (Prop. 3.8) and zero speed for $\alpha < 1 + 2/\theta$ (Prop. 3.9).
- **arXiv:2612.37068v1** (Chatterjee, Dey, and Kim, Dec 22, 2026): proved matching **lower bounds** in Regimes III (Thm. 1.2), IV (Thm. 1.4), and V (Thm. 1.6), and—via a thresholded chaining argument (Lemma 5.1, without a maximum edge-length cap $\varepsilon_1 m$)—proved the existence of a deterministic norm $\nu$, almost-sure uniform convergence $U_n \to 0$, and the almost-sure shape theorem in Regime V (Thm. 1.8, since $\mathbb{E}[V^{-d}] = 1 < \infty$ for $V \equiv 1$), as well as $\mathbb{E}[T(u, v)^p] < \infty$ for all $p > 0$ in Regime V (Remark 5.8), all **without any positive moment assumption on $\omega$** (under working assumptions (6)–(7), which hold for $V \equiv 1$ with any $\gamma > 0$ and $\theta = s$). However, their combined phase-diagram Theorem 1.1 and their diameter Corollaries 1.3 and 1.5 still assume $\mathbb{E}[\omega^\zeta] < \infty$ for some $\zeta > 0$ because they import the upper bounds of arXiv:2609.20422v1 for Regimes I, III, and IV. They do not remove $\mathbb{E}[\omega^\zeta] < \infty$ from the upper bounds in Regimes III or IV (nor explicitly state that arXiv:2609.20422v1 Thm. 3.1 never uses $\mathbb{E}[\omega^\zeta] < \infty$ internally in Regime I), do not remove the $+\varepsilon$ exponent loss in the Regime IV upper bound, do not state $L^p$ convergence ($p \ge 1$) of $T(0, \lceil ny \rceil)/n$ in Regime V or $\mathbb{E}[T(u, v)^p] < \infty$ for all $\alpha > 0$, and assume $\mathbb{P}(0 < V < \infty) = 1$, $\mathbb{P}(0 < \omega < \infty) = 1$, and exact logarithmic upper tail (4) for $V$ in Theorem 1.1.

**What is new here.** We give a **completely self-contained proof** of **both upper and lower bounds in all four open regimes** ($0 < \alpha < d/s$, $d/s < \alpha < 2d/s$, $2d/s < \alpha < 1+2d/s$, $\alpha > 1+2d/s$) for all $d \ge 1$ and $s > 0$, directly for the homogeneous model with $\ell_1$ costs $\|x-y\|_1^\alpha \omega_{xy}$ and **zero upper-tail or positive-moment assumptions on $\omega$** (allowing even $\mathbb{E}[\omega^\zeta] = \infty$ for all $\zeta > 0$ and $\mathbb{P}(\omega = \infty) \in [0, 1 - c_1 t_0^s]$). In particular, we:
1. add a short-edge length cap $\|e\|_1 \le \varepsilon_1 m$ to thresholded chaining (Lemma 2(a)) and combine it with the simplified $V \equiv 1$ binary edge-bridge ansatz (Proposition 4) to prove the Regime III and IV upper bounds with **no** positive moment assumption on $\omega$;
2. eliminate the $+\varepsilon$ loss in the Regime IV upper bound, obtaining $T(0, \lceil nx \rceil) = O_{\mathbb{P}}(n^{\alpha - 2d/s})$;
3. prove $\mathbb{E}[T(y, z)^p] < \infty$ for all $\alpha > 0$, $y, z \in \mathbb{Z}^d$, $p \in [1, \infty)$ (extending arXiv:2612.37068v1 Remark 5.8 beyond Regime V) and $L^p$ convergence ($p \in [1, \infty)$) of $T(0, \lceil ny \rceil)/n$ to $\nu(y)$ in Regime V with no positive moment assumption on $\omega$;
4. note the exact role of the lower tail and prove the behavior of the degenerate endpoints $\mathbb{P}(\omega = 0) > 0$ and $\omega \ge c > 0$ ($s = \infty$);
5. include an elementary, self-contained proof of the BK inequality for finite path sums on $(0, \infty]^M$ (valid even with atoms and an atom at $+\infty$), avoiding any external citation beyond Liggett's subadditive ergodic theorem.

---

## 2. Setup and Statement of Main Theorem

Fix an integer $d \ge 1$ and a parameter $\alpha > 0$. Let $E := \{\{x, y\} : x, y \in \mathbb{Z}^d,\, x \ne y\}$ be the edge set of the complete graph on $\mathbb{Z}^d$. Let $(\omega_e)_{e \in E}$ be i.i.d. random variables taking values in $(0, \infty]$ with distribution function $F(t) := \mathbb{P}(\omega \le t)$ for $t \ge 0$.

**Hypothesis (H).** There exist constants $s > 0$, $t_0 > 0$, and $0 < c_1 \le c_2 < \infty$ such that
$$c_1 t^s \le F(t) \le c_2 t^s \qquad \text{for all } t \in (0, t_0]. \tag{1}$$

Note immediately that (H) implies:
- $\mathbb{P}(\omega = 0) = \lim_{t \downarrow 0} F(t) = 0$;
- $p_0 := F(t_0) \ge c_1 t_0^s > 0$ (hence $\mathbb{P}(\omega < \infty) \ge p_0 > 0$);
- setting $C_\omega := \max\{1, c_2, t_0^{-s}\}$, we have
  $$F(t) \le C_\omega (1 \wedge t^s) \qquad \text{for all } t > 0. \tag{2}$$
  Indeed, if $t \in (0, t_0]$ then $F(t) \le c_2 t^s \le C_\omega t^s$ and $F(t) \le 1 \le C_\omega$; if $t > t_0$ then $F(t) \le 1 \le C_\omega$ and $C_\omega t^s > t_0^{-s} t_0^s = 1 \ge F(t)$.

Every positive real-valued random variable ($\mathbb{P}(0 < \omega < \infty) = 1$) whose CDF is bounded above and below by positive multiples of $t^s$ for all sufficiently small $t$ satisfies (H). No upper-tail assumption is imposed.

Define the $\ell_1$ edge weight $W_{xy} := \|x - y\|_1^\alpha \omega_{xy}$ for $\{x, y\} \in E$ (with $a \cdot \infty = \infty$ for $a > 0$), and the auxiliary $\ell_\infty$ edge weight $W_{xy}^{(\infty)} := \|x - y\|_\infty^\alpha \omega_{xy}$. For a finite path $\pi = (x_0, \dots, x_m)$ with distinct or repeated vertices, write $W_\pi := \sum_{j=1}^m W_{x_{j-1}, x_j}$ and $W_\pi^{(\infty)} := \sum_{j=1}^m W_{x_{j-1}, x_j}^{(\infty)}$ (empty sum $= 0$). Define
$$T(x, y) := \inf_{\pi : x \to y} W_\pi, \qquad T^{(\infty)}(x, y) := \inf_{\pi : x \to y} W_\pi^{(\infty)},$$
where the infimum runs over all finite paths from $x$ to $y$ (since all weights are nonnegative, loop-erasing shows the infimum equals the infimum over finite self-avoiding paths). For a subset $\Lambda \subseteq \mathbb{Z}^d$, $T_\Lambda(x, y)$ and $T_\Lambda^{(\infty)}(x, y)$ restrict the infimum to paths with all vertices in $\Lambda$. Define the $\ell_\infty$ ball $B_\infty(x, r) := \{y \in \mathbb{Z}^d : \|y - x\|_\infty \le r\}$, the growth balls
$$B_t(x) := \{y \in \mathbb{Z}^d : T(x, y) \le t\}, \qquad B_t := B_t(0), \qquad B_t^{(\infty)} := \{y \in \mathbb{Z}^d : T^{(\infty)}(0, y) \le t\},$$
their $\ell_1$ diameters $D_t(x) := \sup\{\|y - z\|_1 : y, z \in B_t(x)\}$ and $D_t := D_t(0)$, and the solid ball $\mathbf{B}_t := \bigcup_{x \in B_t} (x + [-1/2, 1/2]^d) \subseteq \mathbb{R}^d$. For $x \in \mathbb{R}^d$, $\lceil nx \rceil \in \mathbb{Z}^d$ denotes coordinatewise ceiling.

Since $\|z\|_\infty \le \|z\|_1 \le d\|z\|_\infty$ for all $z \in \mathbb{Z}^d$, we have the deterministic comparison
$$T^{(\infty)}(x, y) \le T(x, y) \le d^\alpha T^{(\infty)}(x, y) \qquad \text{for all } x, y \in \mathbb{Z}^d. \tag{3}$$

For $p \in (d, 2d)$, define
$$\Delta(p) := \frac{\log 2}{\log(2d/p)} \in (1, \infty). \tag{4}$$

**Main Theorem.** Assume Hypothesis (H) (with no upper-tail or positive-moment assumption on $\omega$). Fix $x \in \mathbb{R}^d \setminus \{0\}$ and write $T_n := T(0, \lceil nx \rceil)$.

1. **(Regime I — Instantaneous growth, $0 < \alpha < d/s$.)** Almost surely, $T(y, z) = 0$ for all $y, z \in \mathbb{Z}^d$. Consequently, almost surely, $|B_t(y)| = \infty$ and $D_t(y) = \infty$ for all $y \in \mathbb{Z}^d$ and all $t > 0$.

2. **(Regime III — Polylogarithmic growth, $d/s < \alpha < 2d/s$.)** Let $\Delta := \Delta(\alpha s) \in (1, \infty)$.
   - For every $\varepsilon > 0$, there exists $c_\varepsilon > 0$ such that, almost surely, $T(0, y) \ge c_\varepsilon (\log \|y\|_1)^{\Delta - \varepsilon}$ for all sufficiently distant $y \in \mathbb{Z}^d$. In particular, almost surely, $D_t \le \exp(t^{1/\Delta + \varepsilon})$ for all sufficiently large $t$.
   - For every $\varepsilon > 0$, there exists $C_\varepsilon < \infty$ such that $\mathbb{P}(T_n > C_\varepsilon (\log n)^{\Delta + \varepsilon}) \to 0$ as $n \to \infty$, and $\mathbb{P}(D_t < \exp(t^{1/\Delta - \varepsilon})) \to 0$ as $t \to \infty$ (for $0 < \varepsilon < 1/\Delta$).
   - Consequently,
     $$\frac{\log T_n}{\log \log n} \xrightarrow{\mathbb{P}} \Delta(\alpha s) \quad (n \to \infty), \qquad \frac{\log \log D_t}{\log t} \xrightarrow{\mathbb{P}} \frac{1}{\Delta(\alpha s)} \quad (t \to \infty).$$

3. **(Regime IV — Sublinear power-law growth, $2d/s < \alpha < 1 + 2d/s$.)** Let $\delta_* := \alpha - 2d/s \in (0, 1)$.
   - For every $\varepsilon \in (0, \delta_*)$, there exist $c, C > 0$ such that
     $$\mathbb{P}\big(\exists y \in \mathbb{Z}^d : \|y\|_\infty \ge n,\ T(0, y) \le c n^{\delta_* - \varepsilon}\big) \le C n^{-\varepsilon s} \qquad \text{for all integers } n \ge 1.$$
     Consequently, for every $\varepsilon > 0$, there exists $c_\varepsilon > 0$ such that almost surely $T(0, y) \ge c_\varepsilon \|y\|_1^{\delta_* - \varepsilon}$ for all sufficiently distant $y \in \mathbb{Z}^d$, and $D_t \le t^{1/\delta_* + \varepsilon}$ for all sufficiently large $t$.
   - For the upper bound (with no $+\varepsilon$ loss), $T_n = O_{\mathbb{P}}(n^{\delta_*})$: for every $\eta \in (0, 1)$ there exists $M(\eta) < \infty$ such that $\limsup_{n \to \infty} \mathbb{P}(T_n > M(\eta) n^{\delta_*}) < \eta$. Moreover, for every $\varepsilon \in (0, 1/\delta_*)$, $\mathbb{P}(D_t < t^{1/\delta_* - \varepsilon}) \to 0$ as $t \to \infty$.
   - Consequently,
     $$\frac{\log T_n}{\log n} \xrightarrow{\mathbb{P}} \delta_* = \alpha - \frac{2d}{s} \quad (n \to \infty), \qquad \frac{\log D_t}{\log t} \xrightarrow{\mathbb{P}} \frac{1}{\delta_*} \quad (t \to \infty).$$

4. **(Regime V — Linear growth, $\alpha > 1 + 2d/s$.)** There exist constants $0 < c_- \le c_+ < \infty$ and a deterministic norm $\nu$ on $\mathbb{R}^d$ satisfying $c_- \|y\|_1 \le \nu(y) \le c_+ \|y\|_1$ for all $y \in \mathbb{R}^d$ such that:
   - There exist $c, C > 0$ with $\mathbb{P}(\exists y \in \mathbb{Z}^d : \|y\|_\infty \ge n,\, T(0, y) \le c n) \le C n^{-((\alpha - 1)s - 2d)}$ for all integers $n \ge 1$, and almost surely $T(0, y) \ge c_- \|y\|_1$ for all sufficiently distant $y \in \mathbb{Z}^d$.
   - Uniformly on balls, $U_n := n^{-1} \max_{\|y\|_1 \le n} |T(0, y) - \nu(y)| \to 0$ almost surely as $n \to \infty$.
   - For every $y \in \mathbb{R}^d$, $T(0, \lceil ny \rceil)/n \to \nu(y)$ almost surely and in $L^p$ for every $p \in [1, \infty)$.
   - Almost surely, for every $\varepsilon \in (0, 1)$ there exists $t_1(\varepsilon) < \infty$ such that $(1 - \varepsilon) t B_\nu \subseteq \mathbf{B}_t \subseteq (1 + \varepsilon) t B_\nu$ for all $t \ge t_1(\varepsilon)$, where $B_\nu := \{y \in \mathbb{R}^d : \nu(y) \le 1\}$.

The boundary values $\alpha \in \{d/s, 2d/s, 1 + 2d/s\}$ are excluded, matching the problem statement.

*(Note: in Regime V, the norm $\nu$ is the exact limiting norm of the $\ell_1$ metric $T$, not merely of $T^{(\infty)}$. The paper treats only the open regimes; the transition points are sharply separated because the four growth rates—identically $0$, polylogarithmic with exponent $\Delta(\alpha s) \in (1, \infty)$, sublinear polynomial with exponent $\alpha - 2d/s \in (0, 1)$, and linear with positive norm $\nu$—are pairwise asymptotically incompatible.)*

---

## 3. Preliminary Lemmas

### Lemma 1 (Laplace transform and small-ball bounds)

Assume (H), and set $C_L := \max\{1, C_\omega \Gamma(s + 1)\}$.

(a) For every $u > 0$, $\mathbb{E}[e^{-u\omega}] \le C_L (1 \wedge u^{-s})$ (with the convention $e^{-\infty} = 0$).

(b) For every integer $k \ge 1$, every $t > 0$, every choice of positive numbers $\lambda_1, \dots, \lambda_k > 0$, and i.i.d. copies $\omega_1, \dots, \omega_k$ of $\omega$,
$$\mathbb{P}\!\left(\sum_{i=1}^k \frac{\omega_i}{\lambda_i} \le t\right) \le \left(C_L \left(\frac{e t}{k s}\right)^s\right)^k \prod_{i=1}^k \lambda_i^s. \tag{5}$$
If in addition $t \lambda_i / k \le t_0$ for all $1 \le i \le k$, then
$$\mathbb{P}\!\left(\sum_{i=1}^k \frac{\omega_i}{\lambda_i} \le t\right) \ge \left(c_1 \left(\frac{t}{k}\right)^s\right)^k \prod_{i=1}^k \lambda_i^s. \tag{6}$$

**Proof.**
(a) Clearly $\mathbb{E}[e^{-u\omega}] \le 1 \le C_L$. For every $\omega \in [0, \infty]$ and $u > 0$, $e^{-u\omega} = \int_0^\infty u e^{-uy} \mathbf{1}_{\{\omega \le y\}}\,dy$ (both sides equal $0$ when $\omega = \infty$ and $e^{-u\omega}$ when $\omega < \infty$). By Tonelli's theorem, the substitution $v = uy$, and (2),
$$\mathbb{E}[e^{-u\omega}] = \int_0^\infty e^{-v} F(v/u)\,dv \le C_\omega u^{-s} \int_0^\infty v^s e^{-v}\,dv = C_\omega \Gamma(s + 1) u^{-s} \le C_L u^{-s}.$$

(b) For any $u > 0$, Markov's inequality, independence, and part (a) yield
$$\mathbb{P}\!\left(\sum_{i=1}^k \frac{\omega_i}{\lambda_i} \le t\right) = \mathbb{P}\!\left(e^{-u \sum_{i=1}^k \omega_i/\lambda_i} \ge e^{-ut}\right) \le e^{ut} \prod_{i=1}^k \mathbb{E}[e^{-u \omega_i / \lambda_i}] \le e^{ut} \prod_{i=1}^k \big(C_L u^{-s} \lambda_i^s\big).$$
Choosing $u := ks/t > 0$ gives $e^{ut} = e^{ks}$ and $u^{-ks} = (t/(ks))^{ks}$, proving (5). For (6), the event $\bigcap_{i=1}^k \{\omega_i \le t\lambda_i / k\}$ is contained in $\{\sum_{i=1}^k \omega_i/\lambda_i \le t\}$; since $t\lambda_i/k \le t_0$, independence and (1) give $\prod_{i=1}^k F(t\lambda_i/k) \ge \prod_{i=1}^k c_1 (t\lambda_i/k)^s$. $\square$

---

### Lemma 2 (Thresholded short-edge linear upper bound and finite moments)

Let $\alpha > 0$ and suppose $(\omega_e)_{e \in E}$ are i.i.d. $(0, \infty]$-valued random variables such that there exists $b \in (0, \infty)$ with $p_b := F(b) > 0$ (in particular, under (H) we may take $b := t_0$, so $p_b \ge c_1 t_0^s > 0$). Let $Y_1 \sim \mathrm{Geom}(p_b)$ with $\mathbb{P}(Y_1 = r) = p_b (1 - p_b)^{r-1}$ for $r \ge 1$, and define
$$A := b\big(2\mathbb{E}[Y_1^\alpha] + 1\big), \qquad A_0 := b\big(4\mathbb{E}[Y_1^\alpha] + 1\big).$$
For $L > 0$, let $T^{\le L}(u, v)$ denote the infimum of $W_\pi$ over finite self-avoiding paths $\pi$ from $u$ to $v$ all of whose edges satisfy $\|e\|_1 \le L$.

(a) For every $\varepsilon_1 \in (0, 1]$ and every integer $q \ge 1$, there exists $C_{\varepsilon_1, q} < \infty$ (depending only on $\alpha, b, p_b, \varepsilon_1, q$) such that for all distinct $u, v \in \mathbb{Z}^d$ with $m := \|u - v\|_1 \ge 1/\varepsilon_1$,
$$\mathbb{P}\big(T^{\le \varepsilon_1 m}(u, v) > A m\big) \le C_{\varepsilon_1, q} m^{-q}. \tag{7}$$

(b) For every integer $q \ge 1$, there exists $C_q < \infty$ (depending only on $\alpha, b, p_b, q$) such that for all real $R \ge 1$ and all $u, v \in \mathbb{Z}^d$ with $\|u - v\|_1 \le R$,
$$\mathbb{P}\big(T(u, v) > A_0 R\big) \le C_q R^{-q}. \tag{8}$$

(c) For every $p \in [1, \infty)$, there exists $M_p < \infty$ (depending only on $\alpha, b, p_b, p$) such that for all real $R \ge 1$ and all $u, v \in \mathbb{Z}^d$ with $\|u - v\|_1 \le R$,
$$\mathbb{E}\!\left[\left(\frac{T(u, v)}{R}\right)^p\right] \le M_p. \tag{9}$$
In particular, $\mathbb{E}[T(u, v)^p] < \infty$ and $T(u, v) < \infty$ almost surely for all $u, v \in \mathbb{Z}^d$ and all $p \in [1, \infty)$.

**Proof.** Note that $\mathbb{E}[Y_1^r] < \infty$ for every $r > 0$ since $p_b > 0$. Fix distinct $u, v \in \mathbb{Z}^d$ with $m := \|u - v\|_1 \ge 1$. Construct a deterministic nearest-neighbor ray $(z_i)_{i \ge 0}$ in $\mathbb{Z}^d$ as follows: starting from $z_0 = u$, step monotonically to $v$ one coordinate at a time (changing coordinate $r$ by $\mathrm{sgn}(v_r - u_r)$ at each step for $|v_r - u_r|$ steps) so that $z_m = v$; then pick a coordinate $h \in \{1, \dots, d\}$ with $v_h \ne u_h$ and set $z_{m+k} := v + k\,\mathrm{sgn}(v_h - u_h) e_h$ for all $k \ge 1$. Because every coordinate varies weakly monotonically along the ray and each step has $\ell_1$ length $1$, we have $\|z_i - z_j\|_1 = |i - j|$ for all $i, j \ge 0$, so the ray is self-avoiding.

**Stage 1 (forward greedy selection).** Declare index $0$ selected. For $j = 1, \dots, m - 1$ sequentially, let $i < j$ be the largest index selected so far, set $I_j := \mathbf{1}_{\{\omega_{z_i, z_j} \le b\}}$, and select $j$ if and only if $I_j = 1$. (If $m = 1$, no indices are tested.) The edge tested at step $j$ has larger index $j$, so distinct steps examine distinct edges; conditionally on $(I_1, \dots, I_{j-1})$, the tested edge is fresh and satisfies $\omega_{z_i, z_j} \le b$ with probability $p_b$. Hence $I_1, \dots, I_{m-1}$ are i.i.d. $\mathrm{Bernoulli}(p_b)$.

Let $0 = i_0 < i_1 < \dots < i_r$ ($r \ge 0$) be all selected indices in $\{0, \dots, m-1\}$, set $i^* := i_r$, and set $B := m - i^* \in \{1, \dots, m\}$. For every integer $k \ge 1$: if $k > m$, $\mathbb{P}(B \ge k) = 0$; if $1 \le k \le m$, $\{B \ge k\} = \{I_{m-k+1} = \dots = I_{m-1} = 0\}$, which has probability $(1 - p_b)^{k-1}$. Hence $\mathbb{P}(B \ge k) \le (1 - p_b)^{k-1}$ for all $k \ge 1$.

**Stage 2 (two-hop attachment to $v$).** Define
$$H := \inf\{k \ge 1 : \omega_{z_{i^*}, z_{m+k}} \le b \text{ and } \omega_{z_{m+k}, z_m} \le b\}.$$
Since $i^* < m < m + k$, for each $k \ge 1$ the two edges $\{z_{i^*}, z_{m+k}\}$ and $\{z_{m+k}, z_m\}$ are distinct, both have an endpoint $z_{m+k}$ of index $> m$ (so none was tested in Stage 1, and pairs for distinct $k$ are disjoint). Conditionally on $(I_1, \dots, I_{m-1})$ (which fixes $i^*$), these pairs succeed independently with probability $p_b^2$, so $H \sim \mathrm{Geom}(p_b^2)$ independently of Stage 1; in particular $\mathbb{P}(H < \infty) = 1$.

On $\{H < \infty\}$, the path $\pi := (z_{i_0}, z_{i_1}, \dots, z_{i_r}, z_{m+H}, z_m)$ is self-avoiding (since $0 = i_0 < \dots < i_r < m < m + H$), every edge $e \in \pi$ satisfies $\omega_e \le b$, and the $\ell_1$ lengths of its edges are $i_t - i_{t-1}$ ($1 \le t \le r$), $B + H$, and $H$.

Extend $(I_1, \dots, I_{m-1})$ to an infinite i.i.d. $\mathrm{Bernoulli}(p_b)$ sequence $(I_j)_{j \ge 1}$, and let $Y_1, Y_2, \dots$ be the inter-arrival gaps between successive indices $j \ge 1$ with $I_j = 1$ (with $\tau_0 = 0$). Then $(Y_t)_{t \ge 1}$ are i.i.d. $\mathrm{Geom}(p_b)$, and since $r \le m - 1 < m$ and $i_t - i_{t-1} = Y_t$ for $1 \le t \le r$, we obtain
$$W_\pi \le b\left(\sum_{t=1}^m Y_t^\alpha + (B + H)^\alpha + H^\alpha\right) \le b\left(\sum_{t=1}^m Y_t^\alpha + 2(B + H)^\alpha\right), \tag{10}$$
and $\max_{e \in \pi} \|e\|_1 \le \max\{Y_1, \dots, Y_m, B + H\}$.

We record three elementary tail bounds valid for every integer $\ell \ge 1$ and every integer $q \ge 1$:
1. Set $X_t := Y_t^\alpha - \mathbb{E}[Y_1^\alpha]$. Expanding $(\sum_{t=1}^\ell X_t)^{2q} = \sum_{1 \le t_1, \dots, t_{2q} \le \ell} \prod_{j=1}^{2q} X_{t_j}$, any tuple containing an index of multiplicity $1$ has expectation $0$ by independence and centering. Every remaining tuple contains at most $q$ distinct indices; the number of such tuples is at most $\binom{\ell}{q} q^{2q} \le q^{2q} \ell^q$ if $\ell \ge q$, and at most $\ell^{2q} \le q^q \ell^q \le q^{2q} \ell^q$ if $\ell < q$. By generalized Hölder's inequality, $|\mathbb{E}[\prod_{j=1}^{2q} X_{t_j}]| \le \mathbb{E}[|X_1|^{2q}] < \infty$. Thus Markov's inequality yields
   $$\mathbb{P}\!\left(\sum_{t=1}^\ell Y_t^\alpha > 2\mathbb{E}[Y_1^\alpha]\ell\right) = \mathbb{P}\!\left(\sum_{t=1}^\ell X_t > \mathbb{E}[Y_1^\alpha]\ell\right) \le \frac{q^{2q} \mathbb{E}[|X_1|^{2q}]}{(\mathbb{E}[Y_1^\alpha])^{2q}}\,\ell^{-q}. \tag{11}$$
2. For every real $x > 0$, since $1 - p_b \le 1 - p_b^2$ and $\lfloor x/2 \rfloor \ge x/2 - 1$,
   $$\mathbb{P}(B + H > x) \le \mathbb{P}(B \ge \lfloor x/2 \rfloor + 1) + \mathbb{P}(H \ge \lfloor x/2 \rfloor + 1) \le 2(1 - p_b^2)^{x/2 - 1}. \tag{12}$$
   (This holds trivially when $x/2 < 1$ since the right-hand side exceeds $2$.)
3. For every $\varepsilon_1 \in (0, 1]$, $\mathbb{P}(\max_{1 \le t \le m} Y_t > \varepsilon_1 m) \le m(1 - p_b)^{\lfloor \varepsilon_1 m \rfloor} \le m(1 - p_b)^{\varepsilon_1 m - 1}$.

For (a), if $m \ge 1/\varepsilon_1$ and the events $\{\sum_{t=1}^m Y_t^\alpha \le 2\mathbb{E}[Y_1^\alpha]m\}$, $\{2(B+H)^\alpha \le m\}$, $\{\max_{1\le t\le m} Y_t \le \varepsilon_1 m\}$, and $\{B + H \le \varepsilon_1 m\}$ all occur, then (10) gives $T^{\le \varepsilon_1 m}(u, v) \le W_\pi \le A m$. By (11) (with $\ell = m$), (12) (with $x = (m/2)^{1/\alpha}$ and $x = \varepsilon_1 m$), and bound 3, the union of the four complements has probability at most
$$C^{(1)}_q m^{-q} + 2(1 - p_b^2)^{(m/2)^{1/\alpha}/2 - 1} + m(1 - p_b)^{\varepsilon_1 m - 1} + 2(1 - p_b^2)^{\varepsilon_1 m/2 - 1} \le C_{\varepsilon_1, q} m^{-q},$$
since $p_b \in (0, 1]$ (when $p_b = 1$, every edge satisfies $\omega_e \le b$ a.s., so the deterministic nearest-neighbor path $(z_0, z_1, \dots, z_m)$ has all edges of $\ell_1$ length $1 \le \varepsilon_1 m$ and total weight at most $bm \le Am$ a.s., making the failure probability identically $0$).

For (b), if $u = v$ then $T(u, v) = 0 \le A_0 R$. If $1 \le m = \|u - v\|_1 \le R$, set $\ell := \lceil R \rceil \in [R, 2R]$. By (10), $T(u, v) \le b(\sum_{t=1}^\ell Y_t^\alpha + 2(B+H)^\alpha)$, while $A_0 R = b(4\mathbb{E}[Y_1^\alpha] + 1)R \ge b(2\mathbb{E}[Y_1^\alpha]\ell + R)$. Applying (11) and (12) (with $x = (R/2)^{1/\alpha}$) gives $\mathbb{P}(T(u, v) > A_0 R) \le C^{(1)}_q \ell^{-q} + 2(1 - p_b^2)^{(R/2)^{1/\alpha}/2 - 1} \le C_q R^{-q}$ (with failure probability $0$ when $p_b = 1$).

For (c), take $q := \lceil p \rceil + 1 > p$ in (8). For any $x \ge A_0$, set $R' := xR / A_0 \ge R \ge 1$; since $\|u - v\|_1 \le R \le R'$, (8) gives $\mathbb{P}(T(u, v) > xR) = \mathbb{P}(T(u, v) > A_0 R') \le C_q (A_0/(xR))^q \le C_q (A_0/x)^q$. Therefore
$$\mathbb{E}\!\left[\left(\frac{T(u, v)}{R}\right)^p\right] = p \int_0^\infty x^{p-1} \mathbb{P}(T(u, v) > xR)\,dx \le A_0^p + p C_q A_0^q \int_{A_0}^\infty x^{p-1-q}\,dx = A_0^p\left(1 + \frac{p C_q}{q - p}\right) < \infty. \quad \square$$

---

### Lemma 3 (Path-tail bound, finite balls, and geodesic attainment for $\alpha > d/s$)

Assume (H) and $\alpha > d/s$. There exists a finite constant $u = u(d, \alpha, s, C_\omega) > 0$ such that for all $t \ge 0$ and all integers $k \ge 0$,
$$\sum_{y \in \mathbb{Z}^d \setminus \{0\}} \mathbb{P}\big(\exists \text{ self-avoiding } \pi : 0 \to y,\ |\pi| > k,\ W_\pi^{(\infty)} \le t\big) \le e^{ut} 2^{-k}. \tag{13}$$
Consequently:
(a) $G(t) := \sum_{y \in \mathbb{Z}^d \setminus \{0\}} \mathbb{P}(T^{(\infty)}(0, y) \le t) \le e^{ut} < \infty$ for all $t \ge 0$.
(b) Almost surely, simultaneously for all $x, y \in \mathbb{Z}^d$ and all $t \ge 0$, $B_t^{(\infty)}(x)$ and $B_t(x)$ are finite; for $x \ne y$, both $T^{(\infty)}(x, y)$ and $T(x, y)$ are finite, strictly positive, and attained by finite self-avoiding paths.

**Proof.** Since $\alpha s > d$, $\sum_{z \in \mathbb{Z}^d \setminus \{0\}} \|z\|_\infty^{-\alpha s} < \infty$. For $v \ge 1$ and $z \ne 0$, Lemma 1(a) gives $\mathbb{E}[e^{-v\|z\|_\infty^\alpha \omega}] \le C_L (1 \wedge v^{-s}\|z\|_\infty^{-\alpha s}) \le C_L \|z\|_\infty^{-\alpha s}$, which vanishes as $v \to \infty$. By dominated convergence, we can choose $u \ge 1$ such that $\sum_{z \ne 0} \mathbb{E}[e^{-u\|z\|_\infty^\alpha \omega}] \le 1/2$.

For any finite self-avoiding path $\pi = (x_0, \dots, x_\ell)$ of length $\ell \ge 1$ from $x_0 = 0$, its edges are distinct, so Markov's inequality and independence give $\mathbb{P}(W_\pi^{(\infty)} \le t) \le e^{ut} \prod_{j=1}^\ell \mathbb{E}[e^{-u\|x_j - x_{j-1}\|_\infty^\alpha \omega}]$. Letting $N_{t, >k}(0)$ denote the number of finite self-avoiding paths starting at $0$ with $|\pi| > k$ and $W_\pi^{(\infty)} \le t$, and relaxing self-avoidance to arbitrary sequences of nonzero increments in $\mathbb{Z}^d \setminus \{0\}$,
$$\mathbb{E}[N_{t, >k}(0)] \le e^{ut} \sum_{\ell = k+1}^\infty \left(\sum_{z \ne 0} \mathbb{E}[e^{-u\|z\|_\infty^\alpha \omega}]\right)^\ell \le e^{ut} \sum_{\ell = k+1}^\infty 2^{-\ell} = e^{ut} 2^{-k}.$$
Markov's inequality and a union bound over endpoints give (13).

For (a), if $T^{(\infty)}(0, y) \le t$ with $y \ne 0$, then for every $\delta > 0$ there is a finite self-avoiding path from $0$ to $y$ of weight $\le t + \delta$, so (13) with $k = 0$ gives $G(t) \le \lim_{\delta \downarrow 0} e^{u(t+\delta)} = e^{ut}$ (by Fatou's lemma: $\mathbf{1}_{\{T^{(\infty)}(0, y) \le t\}} \le \liminf_{m \to \infty} \mathbf{1}_{\{\exists \pi : 0 \to y, W_\pi^{(\infty)} \le t + 1/m\}}$!).

For (b), by translation invariance and countability, $\mathbb{P}(N_{m, >0}(x) < \infty\ \forall x \in \mathbb{Z}^d, \forall m \in \mathbb{N}) = 1$. For any $y \in B_t^{(\infty)}(x) \setminus \{x\}$, choosing $m = \lfloor t \rfloor + 1$ yields a self-avoiding path from $x$ to $y$ of weight $< m$, so $y$ is an endpoint of a path counted in $N_{m, >0}(x)$; hence $B_t^{(\infty)}(x)$ is finite, and $B_t(x) \subseteq B_t^{(\infty)}(x)$ is finite as well. By Lemma 2(c) and (3), $T^{(\infty)}(x, y) \le T(x, y) < \infty$ a.s. for all $x, y \in \mathbb{Z}^d$. For $x \ne y$, choosing $m \in \mathbb{N}$ with $m > T(x, y)$, the infimum defining $T(x, y)$ (resp. $T^{(\infty)}(x, y)$) runs over the finite nonempty set of self-avoiding paths from $x$ to $y$ of weight $\le m$, so it is attained by a path with at least one edge. Since $\mathbb{P}(\omega_e = 0) = 0$ for each of the countably many edges $e \in E$, both minima are strictly positive a.s. $\square$

---

## 4. Regime I: Instantaneous Growth ($0 < \alpha < d/s$)

**Proof of Main Theorem, Part 1.** By (3), translation invariance, and countability of $\mathbb{Z}^d \times \mathbb{Z}^d$, it suffices to fix $x \in \mathbb{Z}^d \setminus \{0\}$ and show $T^{(\infty)}(0, x) = 0$ almost surely.

Since $d - \alpha s > 0$, choose an integer $k \ge 2$ such that $k(d - \alpha s) > d$, i.e., $d(k - 1) - k\alpha s > 0$. Set $\ell_0 := \|x\|_\infty \ge 1$ and choose $z \in \mathbb{Z}^d$ with $z_r := \lfloor x_r / 2 \rfloor$, so $\|0 - z\|_\infty \vee \|x - z\|_\infty \le (\ell_0 + 1)/2 \le \ell_0$. Let $M := 4k + 4$ and $\ell_j := M^j \ell_0$ for integers $j \ge 1$. For $j \ge 1$ and $1 \le i \le k - 1$, define the $\ell_\infty$ annulus
$$A_i^{(j)} := \{y \in \mathbb{Z}^d : (4i - 1)\ell_j \le \|y - z\|_\infty < (4i + 1)\ell_j\}$$
and the path family
$$\mathcal{P}_j := \{(z_0, z_1, \dots, z_k) : z_0 = 0,\ z_k = x,\ z_i \in A_i^{(j)} \text{ for } 1 \le i \le k - 1\}.$$

**Geometry.**
1. For fixed $j$, the $k + 1$ sets $S_0 := \{0\}$, $S_i := A_i^{(j)}$ ($1 \le i \le k - 1$), $S_k := \{x\}$ are pairwise disjoint: for $1 \le i < i' \le k - 1$, $4i + 1 \le 4i' - 3 < 4i' - 1$, and $\|0 - z\|_\infty \vee \|x - z\|_\infty \le \ell_0 < 3\ell_j$. Thus every $\pi \in \mathcal{P}_j$ is self-avoiding.
2. $|A_i^{(j)}| = a^d - b^d$ with $a := 2(4i + 1)\ell_j - 1 \le 8k\ell_j$ and $b := 2(4i - 1)\ell_j - 1 \ge 5\ell_j$, and $a - b = 4\ell_j$. Using $a^d - b^d = (a - b)\sum_{r=0}^{d-1} a^r b^{d-1-r}$, we get
   $$4d \cdot 5^{d-1} \ell_j^d \le |A_i^{(j)}| \le 4d (8k)^{d-1} \ell_j^d, \qquad 1 \le i \le k - 1,$$
   and hence $|\mathcal{P}_j| = \prod_{i=1}^{k-1} |A_i^{(j)}|$ satisfies $c_{d,k} \ell_j^{d(k-1)} \le |\mathcal{P}_j| \le C_{d,k} \ell_j^{d(k-1)}$.
3. For every $\pi = (z_0, \dots, z_k) \in \mathcal{P}_j$ and every $1 \le i \le k$: $2\ell_j \le \|z_i - z_{i-1}\|_\infty \le 8k\ell_j$. (For $2 \le i \le k - 1$, $\|z_i - z\|_\infty \ge (4i-1)\ell_j$ and $\|z_{i-1} - z\|_\infty < (4i-3)\ell_j$, giving difference $\ge 2\ell_j$ and sum $\le (8i-2)\ell_j \le 8k\ell_j$. For $i = 1$, $\|z_1 - z\|_\infty \ge 3\ell_j$ and $\|z\|_\infty \le \ell_0 \le \ell_j$, giving $[2\ell_j, 6\ell_j] \subseteq [2\ell_j, 8k\ell_j]$. For $i = k$, $\|z_{k-1} - z\|_\infty \in [(4k-5)\ell_j, (4k-3)\ell_j]$ with $4k - 5 \ge 3$ and $\|x - z\|_\infty \le \ell_j$, giving $[2\ell_j, (4k-2)\ell_j] \subseteq [2\ell_j, 8k\ell_j]$.)
4. The edge sets used by $\mathcal{P}_j$ are pairwise disjoint across $j \ge 1$, because every edge in $\mathcal{P}_j$ has $\ell_\infty$ length at most $8k\ell_j < (8k + 8)\ell_j = 2M\ell_j = 2\ell_{j+1}$, while every edge in $\mathcal{P}_{j'}$ ($j' > j$) has $\ell_\infty$ length at least $2\ell_{j'} \ge 2\ell_{j+1}$.

**Overlap count.** For $\pi, \pi' \in \mathcal{P}_j$, let $m(\pi, \pi') := |E(\pi) \cap E(\pi')|$. Because the sets $S_0, \dots, S_k$ are pairwise disjoint, an unordered edge $\{z'_{r-1}, z'_r\}$ equals $\{z_{q-1}, z_q\}$ if and only if $r = q$ and $(z'_{r-1}, z'_r) = (z_{r-1}, z_r)$. Let $I \subseteq \{1, \dots, k\}$ be the set of shared positions, $|I| = m$, and let $P(I) := \bigcup_{r \in I} \{r - 1, r\}$. If $m = k$, then $I = \{1, \dots, k\}$ pins every vertex and $\pi' = \pi$. If $1 \le m \le k - 1$, decompose $I$ into $c \ge 1$ maximal contiguous integer intervals $I_1, \dots, I_c$; then $|P(I)| = \sum_{a=1}^c (|I_a| + 1) = m + c$. If $c = 1$, $I$ is a proper subinterval of $\{1, \dots, k\}$ so it cannot contain both $1$ and $k$, hence $|P(I) \cap \{0, k\}| \le 1$; if $c \ge 2$, $|P(I) \cap \{0, k\}| \le 2 \le c$. In either case, $|P(I) \cap \{1, \dots, k - 1\}| \ge m$. Thus at most $(k - 1) - m$ internal vertices of $\pi'$ are unpinned, so for each $\pi \in \mathcal{P}_j$ and $1 \le m \le k - 1$,
$$|\{\pi' \in \mathcal{P}_j : m(\pi, \pi') = m\}| \le \binom{k}{m} \max_{1 \le i \le k-1} |A_i^{(j)}|^{k-1-m} \le C'_{d,k} \ell_j^{d(k-1-m)}. \tag{14}$$

**Second-moment argument.** Fix $t > 0$ and define $N_j(t) := \sum_{\pi \in \mathcal{P}_j} \mathbf{1}_{\{W_\pi^{(\infty)} \le t\}}$. For each edge $e$ used in $\mathcal{P}_j$, $\lambda_e := \|e\|_\infty^{-\alpha} \in [(8k)^{-\alpha}\ell_j^{-\alpha},\, 2^{-\alpha}\ell_j^{-\alpha}]$. Choose $J_0(t)$ so large that $t 2^{-\alpha} \ell_j^{-\alpha} / k \le t_0$ for all $j \ge J_0(t)$. By (6) in Lemma 1(b), for all $j \ge J_0(t)$,
$$\mathbb{E}[N_j(t)] \ge |\mathcal{P}_j| \cdot c_1^k (t/k)^{ks} (8k)^{-k\alpha s} \ell_j^{-k\alpha s} \ge c_*(d, k, \alpha, s, c_1) t^{ks} \ell_j^{d(k-1) - k\alpha s}. \tag{15}$$
Since $d(k - 1) - k\alpha s > 0$, $\mathbb{E}[N_j(t)] \to \infty$ as $j \to \infty$.

Write $\mathbb{E}[N_j(t)^2] = \sum_{m=0}^k S_m$, where $S_m := \sum_{\pi, \pi' \in \mathcal{P}_j : m(\pi, \pi') = m} \mathbb{P}(W_\pi^{(\infty)} \le t, W_{\pi'}^{(\infty)} \le t)$.
- For $m = 0$, $E(\pi) \cap E(\pi') = \emptyset$, so independence gives $S_0 \le (\mathbb{E}[N_j(t)])^2$.
- For $m = k$, $\pi' = \pi$, so $S_k = \mathbb{E}[N_j(t)] = o((\mathbb{E}[N_j(t)])^2)$.
- For $1 \le m \le k - 1$, $E(\pi) \cup E(\pi')$ consists of $2k - m$ distinct edges and $\{W_\pi^{(\infty)} \le t, W_{\pi'}^{(\infty)} \le t\} \subseteq \{\sum_{e \in E(\pi) \cup E(\pi')} W_e^{(\infty)} \le 2t\}$. By (5) in Lemma 1(b) (with $2k - m$ edges and budget $2t$),
  $$\mathbb{P}(W_\pi^{(\infty)} \le t, W_{\pi'}^{(\infty)} \le t) \le \left(C_L \left(\frac{2et}{(2k-m)s}\right)^s\right)^{2k-m} 2^{-(2k-m)\alpha s} \ell_j^{-(2k-m)\alpha s}.$$
  Combining with $|\mathcal{P}_j| \le C_{d,k} \ell_j^{d(k-1)}$, (14), and (15) yields
  $$\frac{S_m}{(\mathbb{E}[N_j(t)])^2} \le C''(d, k, \alpha, s, c_1, C_L) t^{-ms} \ell_j^{2d(k-1) - dm - (2k-m)\alpha s - 2d(k-1) + 2k\alpha s} = C'' t^{-ms} \ell_j^{-m(d - \alpha s)}.$$
Since $d - \alpha s > 0$ and $m \ge 1$, $\sum_{m=1}^k S_m / (\mathbb{E}[N_j(t)])^2 \to 0$ as $j \to \infty$. Thus there exists $J_1(t) \ge J_0(t)$ such that $\mathbb{E}[N_j(t)^2] \le 2 (\mathbb{E}[N_j(t)])^2$ for all $j \ge J_1(t)$. By the Paley–Zygmund inequality, $\mathbb{P}(N_j(t) \ge 1) \ge (\mathbb{E}[N_j(t)])^2 / \mathbb{E}[N_j(t)^2] \ge 1/2$ for all $j \ge J_1(t)$.

Because the edge sets of $\mathcal{P}_j$ are pairwise disjoint, the events $\{N_j(t) \ge 1\}$ are mutually independent. For every integer $R \ge 1$,
$$\mathbb{P}(T^{(\infty)}(0, x) > t) \le \mathbb{P}\!\left(\bigcap_{j=J_1(t)}^{J_1(t)+R-1} \{N_j(t) = 0\}\right) = \prod_{j=J_1(t)}^{J_1(t)+R-1} \mathbb{P}(N_j(t) = 0) \le 2^{-R} \xrightarrow{R \to \infty} 0.$$
Intersecting over $t = 1/r$ ($r \in \mathbb{N}$) yields $T^{(\infty)}(0, x) = 0$ a.s., hence $T(0, x) = 0$ a.s. Finally, for any $y \in \mathbb{Z}^d$ and $t > 0$, $|B_t(y)| = |\{z \in \mathbb{Z}^d : T(y, z) \le t\}| = |\mathbb{Z}^d| = \infty$ a.s., so $D_t(y) = \infty$ a.s. $\square$

---

## 5. Binary Edge-Bridge Upper Bounds (Regimes III and IV)

We isolate the common multiscale construction for $V \equiv 1$, which requires no vertex percolation, no anchor vertices, and no positive moment on $\omega$.

### Proposition 4 (Binary edge-bridge master bound)

Assume (H) (with $b = t_0$ and $p_0 = F(t_0) \ge c_1 t_0^s > 0$, and let $A = t_0(2\mathbb{E}[Y_1^\alpha] + 1)$ and $C_{\varepsilon_1, q}$ be as in Lemma 2(a)). Let $c_{\mathrm{sh},1} := \frac{1}{2}(15/16)^{d-1}$, $c_{\mathrm{sh}} := c_{\mathrm{sh},1}^2$, $\varepsilon_1 := 1/(4d)$, and $n_{\min} := \max\{16, 8d, (2/c_{\mathrm{sh}})^{1/(2d)}\}$.

Let $m \in \mathbb{Z}^d \setminus \{0\}$ with $n_0 := \|m\|_\infty$. Let $k \ge 1$ be an integer and let $n_0 > n_1 > \dots > n_k$ be real numbers satisfying
$$n_{i+1} \le \frac{1}{16} n_i \quad (0 \le i \le k - 1), \qquad n_k \ge n_{\min}. \tag{16}$$
Set $N_i := \lfloor c_{\mathrm{sh}} n_{i+1}^{2d} \rfloor \ge \frac{1}{2} c_{\mathrm{sh}} n_{i+1}^{2d}$ ($0 \le i \le k - 1$). Then for any positive numbers $\tau_0, \dots, \tau_{k-1} \in (0, t_0]$ and any integer $q \ge 1$,
$$\mathbb{P}\!\left(T(0, m) > (2d)^\alpha \sum_{i=0}^{k-1} 2^i n_i^\alpha \tau_i + A d\, 2^k n_k\right) \le \sum_{i=0}^{k-1} 2^i \exp(-c_1 N_i \tau_i^s) + 2^q C_{\varepsilon_1, q}\, 2^k n_k^{-q}. \tag{17}$$

**Proof.** Let $\Sigma_0 := \{\emptyset\}$ and $\Sigma_i := \{0, 1\}^i$ ($1 \le i \le k$). Order $\mathcal{I}_k := \{(i, \sigma) : 0 \le i \le k - 1,\, \sigma \in \Sigma_i\}$ by level $i$ and then lexicographically on $\sigma$; write $\prec$ for this order.

Set $u_0 := 0$ and $u_1 := m$ (suppressing the empty word $\emptyset$ at the root). Recursively, for $(i, \sigma) \in \mathcal{I}_k$ in order $\prec$, given $u_{\sigma 0}, u_{\sigma 1} \in \mathbb{Z}^d$, define the $\ell_\infty$ shells
$$\widetilde{B}_{\sigma j} := \left\{y \in \mathbb{Z}^d : \tfrac{1}{2} n_{i+1} < \|y - u_{\sigma j}\|_\infty \le n_{i+1}\right\}, \qquad j \in \{0, 1\},$$
and the candidate edge set $E_{i,\sigma} := \{\{u, v\} : u \in \widetilde{B}_{\sigma 0},\, v \in \widetilde{B}_{\sigma 1}\}$. Select $\{u_{\sigma 01}, u_{\sigma 10}\} \in E_{i,\sigma}$ minimizing $\omega_{uv}$ (breaking ties deterministically by lexicographic order on $(u, v)$), set $u_{\sigma 00} := u_{\sigma 0}$ and $u_{\sigma 11} := u_{\sigma 1}$, and write $Y_{i,\sigma} := \min_{e \in E_{i,\sigma}} \omega_e$.

**Deterministic geometry.**
1. *Segment lengths.* By induction on $i$: at $i = 0$, $\|u_0 - u_1\|_\infty = n_0 \in [\frac{1}{2} n_0, n_0]$. Since $u_{\sigma 01} \in \widetilde{B}_{\sigma 0}$ and $u_{\sigma 10} \in \widetilde{B}_{\sigma 1}$, both child segments satisfy $\frac{1}{2} n_{i+1} < \|u_{\sigma 00} - u_{\sigma 01}\|_\infty \le n_{i+1}$ and $\frac{1}{2} n_{i+1} < \|u_{\sigma 10} - u_{\sigma 11}\|_\infty \le n_{i+1}$. Thus $\frac{1}{2} n_i \le \|u_{\sigma 0} - u_{\sigma 1}\|_\infty \le n_i$ for all $0 \le i \le k$ and $\sigma \in \Sigma_i$.
2. *Bridge edge lengths.* For any $(i, \sigma) \in \mathcal{I}_k$, $u \in \widetilde{B}_{\sigma 0}$, and $v \in \widetilde{B}_{\sigma 1}$, (16) gives
   $$\|u - v\|_\infty \ge \|u_{\sigma 0} - u_{\sigma 1}\|_\infty - 2n_{i+1} \ge \left(\tfrac{1}{2} - \tfrac{1}{8}\right)n_i = \tfrac{3}{8} n_i,$$
   $$\|u - v\|_\infty \le \|u_{\sigma 0} - u_{\sigma 1}\|_\infty + 2n_{i+1} \le \left(1 + \tfrac{1}{8}\right)n_i < 2n_i.$$
   In particular, $\widetilde{B}_{\sigma 0} \cap \widetilde{B}_{\sigma 1} = \emptyset$, and every edge in $E_{i,\sigma}$ has $\ell_1$ length at most $2d n_i$.
3. *Shell and candidate-set sizes.* With $r := \lfloor n_{i+1} \rfloor$ and $r' := \lfloor n_{i+1}/2 \rfloor$, since $n_{i+1} \ge n_k \ge 16$ we have $r - r' \ge n_{i+1}/2 - 1 \ge \frac{7}{16} n_{i+1}$ and $2r' + 1 \ge n_{i+1} - 1 \ge \frac{15}{16} n_{i+1}$, so
   $$|\widetilde{B}_{\sigma j}| = (2r + 1)^d - (2r' + 1)^d \ge 2(r - r')(2r' + 1)^{d-1} \ge \tfrac{7}{8}\left(\tfrac{15}{16}\right)^{d-1} n_{i+1}^d \ge c_{\mathrm{sh},1} n_{i+1}^d.$$
   Since $\widetilde{B}_{\sigma 0} \cap \widetilde{B}_{\sigma 1} = \emptyset$, $|E_{i,\sigma}| = |\widetilde{B}_{\sigma 0}||\widetilde{B}_{\sigma 1}| \ge c_{\mathrm{sh}} n_{i+1}^{2d} \ge N_i$. Also $c_{\mathrm{sh}} n_{i+1}^{2d} \ge 2$ by $n_k \ge n_{\min}$, so $N_i \ge c_{\mathrm{sh}} n_{i+1}^{2d} - 1 \ge \frac{1}{2} c_{\mathrm{sh}} n_{i+1}^{2d}$.
4. *Disjointness of bridge sets.* If $0 \le i < j \le k - 1$, every edge in $E_{j,\tau}$ has $\ell_\infty$ length $< 2n_j \le 2n_{i+1} \le \frac{1}{8} n_i < \frac{3}{8} n_i$, while every edge in $E_{i,\sigma}$ has $\ell_\infty$ length $\ge \frac{3}{8} n_i$; so $E_{i,\sigma} \cap E_{j,\tau} = \emptyset$. If $i = j \ge 1$ and $\sigma \ne \tau$, let $\rho \in \Sigma_{i'}$ ($0 \le i' \le i - 1$) be their longest common prefix, and assume WLOG that $\sigma$ has prefix $\rho 0$ and $\tau$ has prefix $\rho 1$. The four pairwise $\ell_\infty$ distances between $\{u_{\rho 00}, u_{\rho 01}\}$ and $\{u_{\rho 10}, u_{\rho 11}\}$ are all at least $\frac{3}{8} n_{i'}$ (the bridge distance is $\ge \frac{3}{8} n_{i'}$, $\|u_{\rho 00} - u_{\rho 11}\|_\infty \ge \frac{1}{2} n_{i'}$, and the two cross-distances are $\ge \frac{1}{2} n_{i'} - n_{i'+1} \ge \frac{7}{16} n_{i'} > \frac{3}{8} n_{i'}$). Each step from level $r - 1$ to level $r$ moves child endpoints by $\ell_\infty$ distance at most $n_r$. If $i = i' + 1$, the endpoints of $\sigma = \rho 0$ and $\tau = \rho 1$ are already at $\ell_\infty$ distance at least $\frac{3}{8} n_{i'} \ge 6 n_i > 4 n_i$. If $i \ge i' + 2$, every endpoint of $\sigma$ lies within $\sum_{r=i'+2}^i n_r \le \frac{16}{15} n_{i'+2}$ of $\{u_{\rho 00}, u_{\rho 01}\}$, and similarly for $\tau$; since $n_{i'+2} \le n_{i'}/256$, every endpoint of $\sigma$ is at $\ell_\infty$ distance at least
   $$\left(\tfrac{3}{8} - \tfrac{32}{15 \cdot 256}\right) n_{i'} = \tfrac{11}{30} n_{i'} > \tfrac{1}{4} n_{i'} \ge 4 n_{i'+1} \ge 4 n_i$$
   from every endpoint of $\tau$. Since the shells at level $i$ have radius $n_{i+1} \le n_i/16$, the shells of $\sigma$ and $\tau$ are disjoint, and hence $E_{i,\sigma} \cap E_{i,\tau} = \emptyset$.
5. *Disjointness from terminal short edges.* Every bridge edge in $\bigcup_{(i,\sigma) \in \mathcal{I}_k} E_{i,\sigma}$ has $\ell_\infty$ length (and hence $\ell_1$ length) at least $\frac{3}{8} n_{k-1} \ge 6 n_k$. Meanwhile, for every terminal word $\tau \in \Sigma_k$, $m_\tau := \|u_{\tau 0} - u_{\tau 1}\|_1$ satisfies
   $$\tfrac{1}{2} n_k \le \|u_{\tau 0} - u_{\tau 1}\|_\infty \le m_\tau \le d \|u_{\tau 0} - u_{\tau 1}\|_\infty \le d n_k.$$
   In particular, $m_\tau \ge \frac{1}{2} n_k \ge 4d = 1/\varepsilon_1$, and every edge of $\ell_1$ length at most $\varepsilon_1 m_\tau$ has $\ell_1$ length at most $\varepsilon_1 d n_k = \frac{1}{4} n_k < 6 n_k$. Thus all terminal short edges belong to the deterministic set $E_{\mathrm{loc}} := \{e \in E : \|e\|_1 \le \frac{1}{4} n_k\}$, which is disjoint from every bridge edge set $E_{i,\sigma}$.

**Probabilistic bounds.** Fix $(i, \sigma) \in \mathcal{I}_k$. Because every candidate shell is a deterministic finite set once its center is specified and $n_0, \dots, n_k$ are fixed, the edge sets $(E_{j,\tau})_{(j,\tau) \prec (i,\sigma)}$ and $E_{i,\sigma}$ range over only finitely many (in particular, countably many) attainable tuples of finite subsets of $E$. For each fixed attainable tuple $(S_{j,\tau})_{(j,\tau) \prec (i,\sigma)}$, the union $U := \bigcup_{(j,\tau) \prec (i,\sigma)} S_{j,\tau}$ is finite, the event $\mathcal{E}((S_{j,\tau})) := \{(E_{j,\tau})_{(j,\tau) \prec (i,\sigma)} = (S_{j,\tau})\}$ belongs to $\sigma(\omega_e : e \in U)$, and on $\mathcal{E}((S_{j,\tau}))$ the set $E_{i,\sigma}$ equals a deterministic finite set $S_{i,\sigma}$ disjoint from $U$ with $|S_{i,\sigma}| \ge N_i$. By independence and (1) (as $\tau_i \le t_0$),
$$\mathbb{P}\big(\{Y_{i,\sigma} > \tau_i\} \cap \mathcal{E}((S_{j,\tau}))\big) = (1 - F(\tau_i))^{|S_{i,\sigma}|} \mathbb{P}(\mathcal{E}((S_{j,\tau}))) \le \exp(-c_1 N_i \tau_i^s) \mathbb{P}(\mathcal{E}((S_{j,\tau}))).$$
Summing over all attainable tuples $(S_{j,\tau})$ gives $\mathbb{P}(Y_{i,\sigma} > \tau_i) \le \exp(-c_1 N_i \tau_i^s)$. A union bound over $(i, \sigma) \in \mathcal{I}_k$ yields the first term on the right-hand side of (17).

Similarly, the entire tuple of terminal endpoints $(u_{\tau 0}, u_{\tau 1})_{\tau \in \Sigma_k}$ is a measurable function of $(\omega_e)_{e \in E \setminus E_{\mathrm{loc}}}$, which is independent of $(\omega_e)_{e \in E_{\mathrm{loc}}}$. Conditioning on $(u_{\tau 0}, u_{\tau 1})_{\tau \in \Sigma_k}$ and applying Lemma 2(a) to each $\tau \in \Sigma_k$ (noting $A m_\tau \le A d n_k$ and $m_\tau \ge \frac{1}{2} n_k \ge 1/\varepsilon_1$), a union bound over the $2^k$ words $\tau \in \Sigma_k$ gives
$$\mathbb{P}\!\left(\exists \tau \in \Sigma_k : T^{\le \varepsilon_1 m_\tau}(u_{\tau 0}, u_{\tau 1}) > A d n_k\right) \le \sum_{\tau \in \Sigma_k} C_{\varepsilon_1, q} (n_k/2)^{-q} = 2^q C_{\varepsilon_1, q}\, 2^k n_k^{-q}.$$

Finally, work on the complement of the two bad events above (so $Y_{i,\sigma} \le \tau_i$ for all $(i,\sigma) \in \mathcal{I}_k$ and $T^{\le \varepsilon_1 m_\tau}(u_{\tau 0}, u_{\tau 1}) \le A d n_k$ for all $\tau \in \Sigma_k$). For any $\delta > 0$ and each $\tau \in \Sigma_k$, by definition of the infimum choose a finite self-avoiding path $\pi_\tau$ from $u_{\tau 0}$ to $u_{\tau 1}$ (using only edges of $\ell_1$ length $\le \varepsilon_1 m_\tau$) with $W_{\pi_\tau} \le A d n_k + \delta$. Concatenating the bridges recursively with these terminal paths (via $\pi_\sigma := \pi_{\sigma 0} \circ (u_{\sigma 01}, u_{\sigma 10}) \circ \pi_{\sigma 1}$ for $0 \le |\sigma| \le k - 1$) yields a finite walk $\pi_\emptyset$ from $u_0 = 0$ to $u_1 = m$ of total weight at most
$$\sum_{(i,\sigma) \in \mathcal{I}_k} (2d n_i)^\alpha Y_{i,\sigma} + \sum_{\tau \in \Sigma_k} W_{\pi_\tau} \le (2d)^\alpha \sum_{i=0}^{k-1} 2^i n_i^\alpha \tau_i + A d\, 2^k n_k + 2^k \delta.$$
Hence $T(0, m) \le (2d)^\alpha \sum_{i=0}^{k-1} 2^i n_i^\alpha \tau_i + A d\, 2^k n_k + 2^k \delta$ for every $\delta > 0$; letting $\delta \downarrow 0$ yields $T(0, m) \le (2d)^\alpha \sum_{i=0}^{k-1} 2^i n_i^\alpha \tau_i + A d\, 2^k n_k$, proving (17). $\square$

---

### Proof of Upper Bounds in Regime III ($d/s < \alpha < 2d/s$)

Fix $x \in \mathbb{R}^d \setminus \{0\}$ and $\varepsilon > 0$. Recall $\Delta := \Delta(\alpha s) = \log 2 / \log(2d/(\alpha s)) \in (1, \infty)$. Set $m := \lceil nx \rceil$ and $n_0 := \|m\|_\infty$, so $\frac{1}{2}\|x\|_\infty n \le n_0 \le 2\|x\|_\infty n$ for all sufficiently large $n$.

Because $\phi \mapsto \beta_\phi := \log 2 / \log(1/\phi)$ is continuous on $(0, 1)$ with $\beta_{\alpha s/(2d)} = \Delta$, choose $\phi \in (\alpha s / (2d), 1)$ such that $\beta_\phi < \Delta + \varepsilon/2$. Set $c_\varepsilon := \phi \varepsilon / 2 > 0$, and for large $n$ define
$$k := \left\lfloor \frac{\log\log n_0 - \log(c_\varepsilon \log\log n_0)}{\log(1/\phi)} \right\rfloor, \qquad n_i := n_0^{\phi^i} \quad (0 \le i \le k).$$
Then $c_\varepsilon \log\log n_0 \le \phi^k \log n_0 < (c_\varepsilon/\phi)\log\log n_0 = (\varepsilon/2)\log\log n_0$, so
$$(\log n_0)^{c_\varepsilon} \le n_k \le (\log n_0)^{\varepsilon/2}, \qquad 2^k \le (\log n_0)^{\beta_\phi}$$
(the second bound holds once $c_\varepsilon \log\log n_0 \ge 1$). For all large $n$, $k \ge 1$, $n_k \ge n_{\min}$, and $n_{i+1}/n_i = n_i^{\phi - 1} \le n_k^{\phi - 1} \le (\log n_0)^{-c_\varepsilon(1-\phi)} \le 1/16$, so (16) holds.

Put $K := \log\log n_0$ and $\tau_i := \big((K + 2i)/(c_1 N_i)\big)^{1/s}$ for $0 \le i \le k - 1$. Since $k = O(\log\log n_0)$ and $N_i \ge \frac{1}{2} c_{\mathrm{sh}} n_k^{2d} \ge \frac{1}{2} c_{\mathrm{sh}} (\log n_0)^{2d c_\varepsilon}$, we have $\max_{0 \le i < k} (K + 2i)/(c_1 N_i) \to 0$, so $\tau_i \le t_0$ for all $0 \le i < k$ and all large $n$. Moreover:
- $N_i \ge \frac{1}{2} c_{\mathrm{sh}} n_{i+1}^{2d} = \frac{1}{2} c_{\mathrm{sh}} n_i^{2d\phi}$, so $n_i^\alpha \tau_i \le (2(K + 2k)/(c_1 c_{\mathrm{sh}}))^{1/s} n_i^{\alpha - 2d\phi/s} \le C' (\log\log n_0)^{1/s}$ because $\alpha - 2d\phi/s < 0$ and $n_i \ge 1$. Thus
  $$(2d)^\alpha \sum_{i=0}^{k-1} 2^i n_i^\alpha \tau_i \le C'' (\log\log n_0)^{1/s} 2^k \le C'' (\log\log n_0)^{1/s} (\log n_0)^{\beta_\phi} = o\big((\log n_0)^{\Delta + \varepsilon}\big).$$
- $A d\, 2^k n_k \le A d (\log n_0)^{\beta_\phi + \varepsilon/2} \le A d (\log n_0)^{\Delta + \varepsilon}$.
- $\sum_{i=0}^{k-1} 2^i \exp(-c_1 N_i \tau_i^s) = e^{-K} \sum_{i=0}^{k-1} (2e^{-2})^i < 2 e^{-K} = 2/\log n_0 \to 0$. (Since $2e^{-2} < 1/2$, $\sum_{i=0}^\infty (2e^{-2})^i < 2$.)
- Choosing integer $q := \lceil \beta_\phi / c_\varepsilon \rceil + 1$, we have $2^k n_k^{-q} \le (\log n_0)^{\beta_\phi - q c_\varepsilon} \le (\log n_0)^{-c_\varepsilon} \to 0$.

By Proposition 4 and $(\log n_0)^{\Delta + \varepsilon} \le 2 (\log n)^{\Delta + \varepsilon}$ for large $n$, taking $C_\varepsilon := 4Ad$ yields $\mathbb{P}(T_n > C_\varepsilon (\log n)^{\Delta + \varepsilon}) \to 0$ as $n \to \infty$.

For the diameter lower bound, fix $0 < \varepsilon < 1/\Delta$, choose $\eta > 0$ so that $(1/\Delta - \varepsilon)(\Delta + \eta) < 1$, and set $n_t := \lceil \exp(t^{1/\Delta - \varepsilon}) \rceil$. Then $C_\eta (\log n_t)^{\Delta + \eta} = o(t)$, so for all large $t$, $C_\eta (\log n_t)^{\Delta + \eta} \le t$ and hence
$$\mathbb{P}\big(D_t < \exp(t^{1/\Delta - \varepsilon})\big) \le \mathbb{P}\big(T(0, n_t e_1) > t\big) \le \mathbb{P}\big(T(0, n_t e_1) > C_\eta (\log n_t)^{\Delta + \eta}\big) \to 0.$$
$\square$

---

### Proof of Upper Bounds in Regime IV ($2d/s < \alpha < 1 + 2d/s$)

Fix $x \in \mathbb{R}^d \setminus \{0\}$ and write $\delta_* := \alpha - 2d/s \in (0, 1)$, $m := \lceil nx \rceil$, and $n_0 := \|m\|_\infty$. Choose $\phi := \max\{17, 5^{1/\delta_*}\}$, so $\phi > 16$, $2\phi^{-\delta_*} \le 2/5 < 1/2$, and $\log_\phi 2 \le \delta_* (\log 2 / \log 5) < \delta_*/2$. Set $s_\star := \delta_*/4 \in (0, 1/4)$, so $s_\star + \log_\phi 2 < 3\delta_*/4 < \delta_*$. For large $n$, define
$$k := \lfloor (1 - s_\star) \log_\phi n_0 \rfloor, \qquad n_i := n_0 \phi^{-i} \quad (0 \le i \le k).$$
Then $k \ge 1$, $n_{i+1}/n_i = 1/\phi < 1/16$, $n_0^{s_\star} \le n_k < \phi n_0^{s_\star}$ (so $n_k \ge n_{\min}$ for large $n$), and $2^k \le n_0^{(1-s_\star)\log_\phi 2} \le n_0^{\log_\phi 2}$. Hence:
- $A d\, 2^k n_k \le A d \phi n_0^{s_\star + \log_\phi 2} \le A d \phi n_0^{3\delta_*/4} \le n_0^{\delta_*}$ for all large $n$;
- choosing integer $q := \lceil (\log_\phi 2)/s_\star \rceil + 1$, we have $2^k n_k^{-q} \le n_0^{\log_\phi 2 - q s_\star} \le n_0^{-s_\star} \to 0$.

Fix any real $K \ge 1$ and put $\tau_i := \big((K + 2i)/(c_1 N_i)\big)^{1/s}$ for $0 \le i \le k - 1$. Since $k \le \log_\phi n_0$ and $N_i \ge \frac{1}{2} c_{\mathrm{sh}} n_k^{2d} \ge \frac{1}{2} c_{\mathrm{sh}} n_0^{2d s_\star}$, we have $\tau_i \le t_0$ for all $0 \le i < k$ and all sufficiently large $n$ (depending on $K$). Using $N_i \ge \frac{1}{2} c_{\mathrm{sh}} \phi^{-2d} n_i^{2d}$ and $(K + 2i)^{1/s} \le K^{1/s}(1 + 2i)^{1/s}$,
$$(2d)^\alpha \sum_{i=0}^{k-1} 2^i n_i^\alpha \tau_i \le (2d)^\alpha \left(\frac{2\phi^{2d}}{c_1 c_{\mathrm{sh}}}\right)^{1/s} K^{1/s} n_0^{\delta_*} \sum_{i=0}^{\infty} (1 + 2i)^{1/s} (2\phi^{-\delta_*})^i =: C_{\mathrm{IV}} K^{1/s} n_0^{\delta_*},$$
where $C_{\mathrm{IV}} < \infty$ is independent of $K$ and $n$ because $2\phi^{-\delta_*} \le 2/5 < 1$. By Proposition 4, for every $K \ge 1$ and all sufficiently large $n$ (depending on $K$ and $x$),
$$\mathbb{P}\big(T_n > (C_{\mathrm{IV}} K^{1/s} + 1) n_0^{\delta_*}\big) \le e^{-K} \sum_{i=0}^{k-1} (2e^{-2})^i + 2^q C_{\varepsilon_1, q} n_0^{-s_\star} < 2 e^{-K} + 2^q C_{\varepsilon_1, q} n_0^{-s_\star}. \tag{18}$$

Since $n_0 \le 2\|x\|_\infty n$ for large $n$, given any $\eta \in (0, 1)$, choose $K \ge 1$ with $2e^{-K} < \eta/2$ and set $M(\eta) := (2\|x\|_\infty)^{\delta_*}(C_{\mathrm{IV}} K^{1/s} + 1)$; then (18) gives $\limsup_{n \to \infty} \mathbb{P}(T_n > M(\eta) n^{\delta_*}) \le 2e^{-K} < \eta$, proving $T_n = O_{\mathbb{P}}(n^{\delta_*})$.

For the diameter lower bound, fix $0 < \varepsilon < 1/\delta_*$ and set $n_t := \lceil t^{1/\delta_* - \varepsilon} \rceil$. Then $t / n_t^{\delta_*} \to \infty$ as $t \to \infty$, so for every fixed $K \ge 1$ we have $t > (C_{\mathrm{IV}} K^{1/s} + 1) (2n_t)^{\delta_*}$ for all sufficiently large $t$ (with $x = e_1$, $n_0 = n_t$). By (18), $\limsup_{t \to \infty} \mathbb{P}(D_t < t^{1/\delta_* - \varepsilon}) \le \limsup_{t \to \infty} \mathbb{P}(T(0, n_t e_1) > t) \le 2e^{-K}$. Letting $K \to \infty$ yields $\mathbb{P}(D_t < t^{1/\delta_* - \varepsilon}) \to 0$. $\square$

---

## 6. Regime III Lower Bound ($d/s < \alpha < 2d/s$)

We first prove the elementary BK inequality for finite path sums, so the entire argument is self-contained.

### Lemma 5 (BK inequality for finite path sums on $(0, \infty]^M$)

Let $\nu = \bigotimes_{r=1}^M \nu_r$ be a product probability measure on $(0, \infty]^M$. Let $\Gamma_1, \Gamma_2$ be finite collections of subsets of $\{1, \dots, M\}$, let $c_1, \dots, c_M > 0$, and let $i, j \in [0, \infty)$. Write $W_\gamma(w) := \sum_{r \in \gamma} c_r w_r$ (with $W_\emptyset(w) = 0$ and $c_r \cdot \infty = \infty$), and define
$$A := \bigcup_{\gamma \in \Gamma_1} \{W_\gamma(w) \le i\}, \qquad B := \bigcup_{\gamma' \in \Gamma_2} \{W_{\gamma'}(w) \le j\}, \qquad A \circ B := \bigcup_{\substack{\gamma \in \Gamma_1,\, \gamma' \in \Gamma_2 \\ \gamma \cap \gamma' = \emptyset}} \{W_\gamma(w) \le i,\ W_{\gamma'}(w) \le j\}.$$
Then $\nu(A \circ B) \le \nu(A)\,\nu(B)$.

**Proof.** For $m \in \{0, 1, \dots, M\}$, define $\Omega^{(m)} := (0, \infty]^m \times (0, \infty]^m \times (0, \infty]^{M-m}$ with coordinates $(w^A_1, \dots, w^A_m, w^B_1, \dots, w^B_m, w_{m+1}, \dots, w_M)$ and product law $\nu^{(m)} := (\bigotimes_{r=1}^m \nu_r)^{\otimes 2} \otimes (\bigotimes_{r=m+1}^M \nu_r)$. Let $W_\gamma^A$ denote $W_\gamma$ evaluated using $w^A_r$ for $r \le m$ and $w_r$ for $r > m$, and let $W_{\gamma'}^B$ use $w^B_r$ for $r \le m$ and $w_r$ for $r > m$. Define the Borel event
$$D_m := \bigcup_{\substack{\gamma \in \Gamma_1,\, \gamma' \in \Gamma_2 \\ \gamma \cap \gamma' \cap \{m+1, \dots, M\} = \emptyset}} \{W_\gamma^A \le i,\ W_{\gamma'}^B \le j\} \subseteq \Omega^{(m)}.$$
Notice that $\nu^{(0)}(D_0) = \nu(A \circ B)$ and $\nu^{(M)}(D_M) = \nu(A)\,\nu(B)$ (since $D_M = \{w^A \in A\} \cap \{w^B \in B\}$). It suffices to show $\nu^{(m-1)}(D_{m-1}) \le \nu^{(m)}(D_m)$ for each $1 \le m \le M$.

Fix $m$ and collect all coordinates other than the $m$-th into $z := (w^A_1, \dots, w^A_{m-1}, w^B_1, \dots, w^B_{m-1}, w_{m+1}, \dots, w_M)$. For fixed $z$:
- Let $E_0(z)$ hold if there exist $\gamma \in \Gamma_1, \gamma' \in \Gamma_2$ with $\gamma \cap \gamma' \cap \{m+1, \dots, M\} = \emptyset$, $m \notin \gamma$, $m \notin \gamma'$, $W_\gamma^A \le i$, and $W_{\gamma'}^B \le j$.
- Let $E_1(z) \subseteq (0, \infty]$ be the set of $t$ for which there exist $\gamma \in \Gamma_1, \gamma' \in \Gamma_2$ with $\gamma \cap \gamma' \cap \{m+1, \dots, M\} = \emptyset$, $m \in \gamma$, $m \notin \gamma'$, $W_{\gamma \setminus \{m\}}^A + c_m t \le i$, and $W_{\gamma'}^B \le j$.
- Let $E_2(z) \subseteq (0, \infty]$ be the set of $t$ for which there exist $\gamma \in \Gamma_1, \gamma' \in \Gamma_2$ with $\gamma \cap \gamma' \cap \{m+1, \dots, M\} = \emptyset$, $m \notin \gamma$, $m \in \gamma'$, $W_\gamma^A \le i$, and $W_{\gamma' \setminus \{m\}}^B + c_m t \le j$.

Because $\gamma \cap \gamma' \cap \{m, \dots, M\} = \emptyset$ holds if and only if $\gamma \cap \gamma' \cap \{m+1, \dots, M\} = \emptyset$ and not $(m \in \gamma \text{ and } m \in \gamma')$, the $z$-section of $D_{m-1}$ equals $(0, \infty]$ if $E_0(z)$ holds and equals $E_1(z) \cup E_2(z)$ if $E_0(z)$ fails. Meanwhile, the $z$-section of $D_m$ equals $(0, \infty]^2$ if $E_0(z)$ holds, and contains $(E_1(z) \times (0, \infty]) \cup ((0, \infty] \times E_2(z))$ if $E_0(z)$ fails (since in $E_1(z)$, $m \notin \gamma'$, so $W_{\gamma'}^B$ does not depend on $w^B_m$; symmetrically for $E_2(z)$).

Since $c_m > 0$ and $i, j < \infty$, each of $E_1(z)$ and $E_2(z)$ is a finite union of sets of the form $(0, a]$ ($a \in (0, \infty)$) or $\emptyset$, hence is itself either $\emptyset$ or $(0, a_*]$ for some $a_* \in (0, \infty)$. Consequently, one of $E_1(z), E_2(z)$ is contained in the other. Putting $a_1 := \nu_m(E_1(z))$ and $a_2 := \nu_m(E_2(z))$, we have
$$\nu_m(E_1(z) \cup E_2(z)) = \max\{a_1, a_2\} \le a_1 + a_2 - a_1 a_2 = (\nu_m \otimes \nu_m)\big((E_1(z) \times (0, \infty]) \cup ((0, \infty] \times E_2(z))\big),$$
as $a_1 + a_2 - a_1 a_2 - \max\{a_1, a_2\} = \min\{a_1, a_2\}(1 - \max\{a_1, a_2\}) \ge 0$. Integrating over $z$ by Tonelli's theorem (using the Borel measurability of $D_{m-1}$ and $D_m$) gives $\nu^{(m-1)}(D_{m-1}) \le \nu^{(m)}(D_m)$. $\square$

---

### Proposition 6 (Stretched-exponential bound for expected ball size in Regime III)

Assume (H) and $d/s < \alpha < 2d/s$. Fix any $p \in (d, \alpha s)$ and set $q_p := 1/\Delta(p) = \log(2d/p)/\log 2 \in (0, 1)$, so that $2^{1-q_p} = p/d$. Recall $G(t) = \sum_{y \ne 0} \mathbb{P}(T^{(\infty)}(0, y) \le t)$. There exists a constant $A_0 = A_0(d, \alpha, s, C_\omega, p) < \infty$ such that
$$G(n) \le \exp(A_0 n^{q_p}) \qquad \text{for all integers } n \ge 1. \tag{19}$$

**Proof.** For integers $n, k \ge 1$ and $y \in \mathbb{Z}^d \setminus \{0\}$, define
$$g_n^{(k)}(y) := \mathbb{P}\big(\exists \text{ self-avoiding } \pi : 0 \to y,\ |\pi| \le k,\ W_\pi^{(\infty)} \le n\big).$$
Let $u \ge 1$ be the constant from Lemma 3 and set $C_1 := (u + 1)/\log 2$. Then (13) gives, for all integers $n \ge 1$ and $k := \lceil C_1 n \rceil$,
$$\sum_{y \ne 0} \mathbb{P}\big(\exists \text{ self-avoiding } \pi : 0 \to y,\ |\pi| > k,\ W_\pi^{(\infty)} \le n\big) \le e^{un} 2^{-k} \le e^{-n}. \tag{20}$$

**Step 1 (Self-bounding inequality).** Suppose for some integers $n, k \ge 1$ and some real $A > 0$ that $G(i) \le e^{\varphi_A(i)}$ for all integers $1 \le i \le n$, where $\varphi_A(t) := A t^{q_p}$. Fix $y \in \mathbb{Z}^d \setminus \{0\}$ and any finite box $\Lambda := B_\infty(0, M)$ containing $\{0, y\}$. Let $g_{n, \Lambda}^{(k)}(y)$ be the probability that there exists a self-avoiding path $\pi \subset \Lambda$ from $0$ to $y$ with $|\pi| \le k$ and $W_\pi^{(\infty)} \le n$.

By the triangle inequality, every such path $\pi$ contains at least one edge $e^* = \{v_1, v_2\}$ (ordered so $\pi$ visits $v_1$ before $v_2$) with $\|v_2 - v_1\|_\infty \ge \|y\|_\infty / k$. Let $\pi_1$ be the subpath from $0$ to $v_1$ and $\pi_2$ the subpath from $v_2$ to $y$. Since $\pi$ is self-avoiding, $\pi_1$ and $\pi_2$ are edge-disjoint and neither contains $e^*$. Because $\mathbb{P}(\omega_e = 0) = 0$ for all $e$, we have $W_{e^*}^{(\infty)} > 0$ a.s., so $W_{\pi_1}^{(\infty)} < n$ a.s. Setting $i := \lfloor W_{\pi_1}^{(\infty)} \rfloor + 1 \in \{1, \dots, n\}$ and $j := n + 1 - i \in \{1, \dots, n\}$, we have $W_{\pi_1}^{(\infty)} \le i$, $W_{\pi_2}^{(\infty)} \le n - W_{\pi_1}^{(\infty)} \le j$, and $W_{e^*}^{(\infty)} \le n$.

For each fixed ordered pair $(v_1, v_2) \in \Lambda^2$ with $\|v_2 - v_1\|_\infty \ge \|y\|_\infty / k$ and each $i \in \{1, \dots, n\}$ (with $j = n + 1 - i$), let $\Gamma_1$ (resp. $\Gamma_2$) be the finite set of edge sets of self-avoiding paths in $\Lambda \setminus \{e^*\}$ from $0$ to $v_1$ (resp. from $v_2$ to $y$), where $\emptyset \in \Gamma_1$ if $v_1 = 0$ and $\emptyset \in \Gamma_2$ if $v_2 = y$. By independence of $\omega_{e^*}$ from the remaining edges of $\Lambda$, Lemma 5 (applied on the remaining edges of $\Lambda$ with $c_e = \|e\|_\infty^\alpha > 0$), and the inclusion $A \subseteq \{T_\Lambda^{(\infty)}(0, v_1) \le i\}$, $B \subseteq \{T_\Lambda^{(\infty)}(v_2, y) \le j\}$, the probability of this case is at most
$$\mathbb{P}(W_{e^*}^{(\infty)} \le n)\,\mathbb{P}(T_\Lambda^{(\infty)}(0, v_1) \le i)\,\mathbb{P}(T_\Lambda^{(\infty)}(v_2, y) \le j).$$
By (2), $\mathbb{P}(W_{e^*}^{(\infty)} \le n) \le C_\omega (1 \wedge n^s k^{\alpha s} \|y\|_\infty^{-\alpha s})$. Using $T_\Lambda^{(\infty)} \ge T^{(\infty)}$, summing over $i, v_1, v_2$, and applying translation invariance gives
$$g_{n, \Lambda}^{(k)}(y) \le C_\omega (1 \wedge n^s k^{\alpha s} \|y\|_\infty^{-\alpha s}) \sum_{i=1}^n (1 + G(i))(1 + G(n + 1 - i)).$$
Letting $M \to \infty$ (continuity of probability from below) yields the same bound for $g_n^{(k)}(y)$. Since $1 + G(r) \le 2 e^{\varphi_A(r)}$ for $1 \le r \le n$, and concavity of $t \mapsto t^{q_p}$ gives $\varphi_A(i) + \varphi_A(n + 1 - i) \le 2\varphi_A((n + 1)/2) = 2^{1-q_p} \varphi_A(n + 1) = (p/d)\varphi_A(n + 1)$, we obtain the pointwise bound
$$g_n^{(k)}(y) \le 4 C_\omega n \big(1 \wedge n^s k^{\alpha s} \|y\|_\infty^{-\alpha s}\big) e^{(p/d)\varphi_A(n+1)}, \qquad y \in \mathbb{Z}^d \setminus \{0\}. \tag{21}$$

Define $\widetilde{R}_* := k\big(4 C_\omega n^{s+1} e^{(p/d)\varphi_A(n+1)}\big)^{1/(\alpha s)} \ge 1$. For $1 \le \|y\|_\infty \le \widetilde{R}_*$, bound $g_n^{(k)}(y) \le 1$ (at most $(3\widetilde{R}_*)^d$ lattice points). For $\|y\|_\infty > \widetilde{R}_*$, (21) gives $g_n^{(k)}(y) \le (\widetilde{R}_*/\|y\|_\infty)^{\alpha s}$. Putting $r_0 := \lfloor \widetilde{R}_* \rfloor + 1 > \widetilde{R}_*$, each shell $\{y : \|y\|_\infty = r\}$ has $(2r+1)^d - (2r-1)^d \le 2d(3r)^{d-1}$ points, so since $\alpha s > d$,
$$\sum_{\|y\|_\infty > \widetilde{R}_*} \left(\frac{\widetilde{R}_*}{\|y\|_\infty}\right)^{\alpha s} \le 2d \cdot 3^{d-1} \widetilde{R}_*^{\alpha s} \left(r_0^{d-1-\alpha s} + \int_{r_0}^\infty t^{d-1-\alpha s}\,dt\right) \le 2d \cdot 3^{d-1}\left(1 + \frac{1}{\alpha s - d}\right)\widetilde{R}_*^d. \tag{22}$$
Therefore, with $C'' := \big(3^d + 2d \cdot 3^{d-1}(1 + (\alpha s - d)^{-1})\big)(4C_\omega)^{d/(\alpha s)}$,
$$\sum_{y \ne 0} g_n^{(k)}(y) \le C'' k^d n^{d(s+1)/(\alpha s)} \exp\!\left(\frac{p}{\alpha s} \varphi_A(n + 1)\right). \tag{23}$$

**Step 2 (Bootstrap).** Since $p < \alpha s$, we may fix $\rho \in (p/(\alpha s), 1)$, choose an integer $n_0 \ge 1$ such that $(p/(\alpha s))(1 + 1/n_0)^{q_p} < \rho$, and put $\eta := \rho - (p/(\alpha s))(1 + 1/n_0)^{q_p} > 0$. Set $C_2 := C''(C_1 + 1)^d$ and $q_2 := d + d(s + 1)/(\alpha s)$. Define the finite constant (independent of $N$)
$$A_0 := \max\!\left\{1,\ \frac{\log 2}{\rho},\ \frac{u n_0^{1 - q_p}}{\rho},\ \frac{1}{\eta} \sup_{n \ge 1} \frac{\log(2C_2) + q_2 \log n}{n^{q_p}}\right\}.$$

Fix an arbitrary integer $N \ge 1$. Suppose $A \ge A_0$ satisfies $G(n) \le e^{\varphi_A(n)}$ for all $1 \le n \le N$. For each $1 \le n \le N$:
- If $1 \le n < n_0$, Lemma 3(a) gives $G(n) \le e^{un} = e^{u n^{1-q_p} n^{q_p}} \le e^{u n_0^{1-q_p} n^{q_p}} \le e^{\rho A_0 n^{q_p}} \le e^{\varphi_{\rho A}(n)}$.
- If $n_0 \le n \le N$, combining Lemma 3(b) (attainment of $T^{(\infty)}(0, y)$), (20), and (23) with $k = \lceil C_1 n \rceil \le (C_1 + 1)n$ gives
  $$G(n) \le e^{-n} + C_2 n^{q_2} \exp\!\big((\rho - \eta) A n^{q_p}\big) \le \tfrac{1}{2} e^{\rho A n^{q_p}} + \tfrac{1}{2} e^{\eta A_0 n^{q_p}} e^{(\rho - \eta) A n^{q_p}} \le e^{\varphi_{\rho A}(n)},$$
  using $e^{-n} < 1 \le \frac{1}{2} e^{\rho A_0} \le \frac{1}{2} e^{\rho A n^{q_p}}$ and $C_2 n^{q_2} \le \frac{1}{2} e^{\eta A_0 n^{q_p}}$.

Thus, whenever $A \ge A_0$ works on $\{1, \dots, N\}$, so does $\rho A$. By Lemma 3(a), $A_{\mathrm{init}} := \max\{A_0, u N^{1 - q_p}\}$ works on $\{1, \dots, N\}$. Letting $r \ge 1$ be the first integer with $\rho^r A_{\mathrm{init}} < A_0$, induction yields $G(n) \le e^{\varphi_{\rho^r A_{\mathrm{init}}}(n)} \le e^{\varphi_{A_0}(n)}$ for all $1 \le n \le N$. Since $N \ge 1$ is arbitrary and $A_0$ is independent of $N$, (19) follows. $\square$

---

### Proof of Lower Bounds in Regime III ($d/s < \alpha < 2d/s$)

Let $\Delta := \Delta(\alpha s) > 1$. It suffices to prove the lower bound for $\varepsilon \in (0, \Delta - 1)$ (since for $\|y\|_1 \ge 3$, $\log \|y\|_1 > 1$). Choose $p \in (d, \alpha s)$ so close to $\alpha s$ that $\Delta(p) > \Delta - \varepsilon/2$, i.e., $(\Delta - \varepsilon/2) q_p < 1$. Let $A_0$ be given by Proposition 6 for this $p$.

For any integers $n \ge 1$ and $R \ge 2$, taking $k = \lceil C_1 n \rceil$ and combining Lemma 3(b) (attainment), (20), and (21) summed over $\|y\|_\infty \ge R$ (just as in (22), since $\alpha s > d$) yields
$$\mathbb{P}\big(\exists y \in \mathbb{Z}^d : \|y\|_\infty \ge R,\ T^{(\infty)}(0, y) \le n\big) \le e^{-n} + C_3 n^{s+1+\alpha s} e^{(p/d) A_0 (n+1)^{q_p}} R^{-(\alpha s - d)}. \tag{24}$$
For integers $j \ge 1$, set $R_j := 2^j$ and $n_j := \max\{1, \lfloor (\log R_j)^{\Delta - \varepsilon/2} \rfloor\}$. Since $\Delta - \varepsilon/2 > 1$, $e^{-n_j}$ is summable in $j$. Since $(\Delta - \varepsilon/2) q_p < 1$, we have $(p/d) A_0 (n_j + 1)^{q_p} = o(j)$ and $n_j^{s+1+\alpha s} = j^{O(1)}$, while $R_j^{-(\alpha s - d)} = e^{-(\alpha s - d)(\log 2) j}$; hence the second term in (24) is also summable in $j$.

By the Borel–Cantelli lemma, almost surely there is a finite $J$ such that for all $j \ge J$ and all $y \in \mathbb{Z}^d$ with $2^j \le \|y\|_\infty < 2^{j+1}$, we have $T(0, y) \ge T^{(\infty)}(0, y) > n_j$. For $j$ large enough that $(\log 2^j)^{\Delta - \varepsilon/2} \ge 2$ and $j \ge 1 + \log_2 d$, we have $n_j \ge \frac{1}{2}(j \log 2)^{\Delta - \varepsilon/2}$ and $\log \|y\|_1 \le \log(d 2^{j+1}) \le 2j \log 2$, so
$$T(0, y) > 2^{-1 - (\Delta - \varepsilon/2)} (\log \|y\|_1)^{\Delta - \varepsilon/2} \ge c_\varepsilon (\log \|y\|_1)^{\Delta - \varepsilon}.$$

For the diameter upper bound, fix any $\varepsilon > 0$ and pick $\eta \in (0, \Delta - 1)$ with $(\Delta - \eta)^{-1} < \Delta^{-1} + \varepsilon$. Almost surely there is a finite random radius $r_\eta$ such that $T(0, y) \ge c_\eta (\log \|y\|_1)^{\Delta - \eta}$ for all $\|y\|_1 \ge r_\eta$. Then every $y \in B_t$ satisfies $\|y\|_1 \le \max\{r_\eta, \exp((t/c_\eta)^{1/(\Delta - \eta)})\}$, so $D_t \le 2 \max\{r_\eta, \exp((t/c_\eta)^{1/(\Delta - \eta)})\} \le \exp(t^{1/\Delta + \varepsilon})$ for all sufficiently large $t$.

Finally, combining the upper and lower bounds (taking $\varepsilon = \delta/2$ for any fixed $\delta > 0$) yields $(\log T_n)/(\log\log n) \xrightarrow{\mathbb{P}} \Delta(\alpha s)$ and $(\log\log D_t)/(\log t) \xrightarrow{\mathbb{P}} 1/\Delta(\alpha s)$. $\square$

---

## 7. Lower Bounds in Regimes IV and V (Multiscale Box-Crossing Renormalization)

Fix $\delta \in (0, 1]$ such that
$$\kappa := (\alpha - \delta) s - 2d > 0. \tag{25}$$
- In Regime IV ($2d/s < \alpha < 1 + 2d/s$), for any $\varepsilon \in (0, \delta_*)$ we take $\delta := \delta_* - \varepsilon \in (0, 1)$, giving $\kappa = \varepsilon s > 0$.
- In Regime V ($\alpha > 1 + 2d/s$), we take $\delta := 1$, giving $\kappa = (\alpha - 1)s - 2d > 0$.

By (2) and $\alpha s > 2d > d$, for every finite $\Lambda \subset \mathbb{Z}^d$, every $r \ge 1$, and every $t > 0$,
$$\mathbb{P}\big(\exists u \in \Lambda, v \in \mathbb{Z}^d : \|u - v\|_\infty \ge r,\ W_{uv}^{(\infty)} \le t\big) \le |\Lambda| \sum_{\|z\|_\infty \ge r} C_\omega t^s \|z\|_\infty^{-\alpha s} \le C_1 |\Lambda| t^s r^{d - \alpha s}, \tag{26}$$
where $C_1$ depends only on $d, \alpha, s, C_\omega$ (by the same shell integral as (22)).

For integer $R \ge 1$, $z \in \mathbb{Z}^d$, and $c > 0$, define the bad box event
$$\operatorname{Bad}_R(z; c) := \big\{\exists u, v \in B_\infty(z, 3R) : \|u - v\|_\infty \ge R,\ T_{B_\infty(z, 3R)}^{(\infty)}(u, v) \le c\|u - v\|_\infty\big\},$$
and set $b(R, c) := \mathbb{P}(\operatorname{Bad}_R(0; c))$. By translation invariance, $\mathbb{P}(\operatorname{Bad}_R(z; c)) = b(R, c)$, and $b(R, c)$ is nondecreasing in $c$.

### Lemma 7 (Dichotomy)

For all integers $r \ge 1$, $R \ge 20r$, and all $c > 0$,
$$b\big(R, c(1 - 10r/R)\big) \le C_2 R^{d+s} c^s r^{d - \alpha s} + C_2 (R/r)^{2d} b(r, c)^2, \tag{27}$$
where $C_2$ depends only on $d, \alpha, s, C_\omega$.

**Proof.** Suppose $\operatorname{Bad}_R(0; c(1 - 10r/R))$ occurs. Because $B_\infty(0, 3R)$ is finite, there exists a finite path $\pi = (x_0, \dots, x_N)$ in $B_\infty(0, 3R)$ with $R \le D := \|x_N - x_0\|_\infty \le 6R$ and $W_\pi^{(\infty)} \le c(1 - 10r/R)D \le 6cR$.

- **Case (i):** some edge $\{x_{t-1}, x_t\}$ of $\pi$ has $\|x_t - x_{t-1}\|_\infty \ge r$. Since $x_{t-1} \in B_\infty(0, 3R)$ (at most $(7R)^d$ vertices) and $W_{x_{t-1}, x_t}^{(\infty)} \le 6cR$, (26) bounds the probability of Case (i) by $C_1 (7R)^d (6cR)^s r^{d-\alpha s} = C'_1 R^{d+s} c^s r^{d-\alpha s}$.

- **Case (ii):** every edge of $\pi$ has $\ell_\infty$ length $< r$. Set $y_0 := x_0$; inductively, let $y_{i+1}$ be the first vertex along $\pi$ after $y_i$ with $\|y_{i+1} - y_i\|_\infty \ge r$, stopping at $y_m$ when no such vertex remains. For $0 \le i < m$, let $\pi_i$ be the subpath from $y_i$ to $y_{i+1}$, and set $s_i := \|y_{i+1} - y_i\|_\infty$. Before its final step, $\pi_i$ stays strictly within $\ell_\infty$ distance $r$ of $y_i$, and the final step has length $< r$; hence $r \le s_i < 2r$, $\max_{x \in \pi_i} \|x - y_i\|_\infty < 2r$, and $\|x_N - y_m\|_\infty < r$.

  Set $w_i := r \lfloor y_i / r \rfloor$ coordinatewise, so $y_i - w_i \in [0, r)^d$. Then every $x \in \pi_i$ satisfies $\|x - w_i\|_\infty < 2r + r = 3r$, i.e., $\pi_i \subset B_\infty(w_i, 3r)$, and $\|w_i\|_\infty \le 3R + r \le 4R$. Call $\pi_i$ *fast* if $W_{\pi_i}^{(\infty)} \le c s_i$; in that case $\operatorname{Bad}_r(w_i; c)$ occurs.

  Claim: there exist fast indices $i, j$ such that $B_\infty(w_i, 3r) \cap B_\infty(w_j, 3r) = \emptyset$. Suppose not. If there are fast indices, let $p \le q$ be the smallest and largest; then $B_\infty(w_p, 3r) \cap B_\infty(w_q, 3r) \ne \emptyset$ gives $\|w_p - w_q\|_\infty \le 6r$, hence $\|y_p - y_q\|_\infty \le \|w_p - w_q\|_\infty + \|(y_p - w_p) - (y_q - w_q)\|_\infty < 6r + r = 7r$ and $\|y_{q+1} - y_p\|_\infty < 7r + 2r = 9r$. Setting $I := \{0, \dots, m - 1\} \setminus \{p, \dots, q\}$ (or $I := \{0, \dots, m - 1\}$ if no segment is fast), the triangle inequality yields $D < \sum_{i \in I} s_i + 9r + r = \sum_{i \in I} s_i + 10r$. Since $D \ge R \ge 20r$, $I$ is nonempty and $\sum_{i \in I} s_i > D - 10r \ge (1 - 10r/R)D$. Because the segments $\pi_i$ are edge-disjoint and non-fast for $i \in I$, we get $W_\pi^{(\infty)} \ge \sum_{i \in I} W_{\pi_i}^{(\infty)} > c \sum_{i \in I} s_i > c(1 - 10r/R)D$, a contradiction.

  For each deterministic pair $w, w' \in r\mathbb{Z}^d \cap B_\infty(0, 4R)$ with disjoint boxes $B_\infty(w, 3r)$ and $B_\infty(w', 3r)$, the internal edge sets of the two boxes are disjoint, so $\mathbb{P}(\operatorname{Bad}_r(w; c) \cap \operatorname{Bad}_r(w'; c)) = b(r, c)^2$. There are at most $(2\lfloor 4R/r \rfloor + 1)^d \le (9R/r)^d$ such centers, so a union bound bounds Case (ii) by $(9R/r)^{2d} b(r, c)^2$.

Adding Cases (i) and (ii) yields (27) with $C_2 := \max\{C'_1, 9^{2d}\}$. $\square$

---

### Proposition 8 (Exit-probability bound for Regimes IV and V)

Assume (H), $\delta \in (0, 1]$, and $\kappa = (\alpha - \delta)s - 2d > 0$. There exist constants $c_0, C > 0$ such that
$$\mathbb{P}\big(\exists y \in \mathbb{Z}^d : \|y\|_\infty \ge n,\ T^{(\infty)}(0, y) \le c_0 n^\delta\big) \le C n^{-\kappa} \qquad \text{for all integers } n \ge 1. \tag{28}$$
Consequently, almost surely, $T(0, y) \ge (2d)^{-\delta} c_0 \|y\|_1^\delta$ for all sufficiently distant $y \in \mathbb{Z}^d$.

**Proof.** For real $t \ge 3$ and $a \in (0, 1/2]$, define $c_t := a t^{\delta - 1}(1 + 1/\log t)$. Note $c_t \le 2a t^{\delta - 1} \le t^{\delta - 1}$ since $\log 3 > 1$.

Choose an integer $R_1$ so large that for every integer $R \ge R_1$, setting $r := \lfloor R/(\log R)^3 \rfloor$, we have $\log R \ge 10$, $3 \le r \le R/20$, $R/r \le 2(\log R)^3$, and $\log(R/r) \ge 2$. Since $\delta \le 1$, $r < R$ implies $r^{\delta - 1} \ge R^{\delta - 1}$, and using $\log r \le \log R$ and $1/\log r \le 1$,
$$\frac{c_r - c_R}{c_r} \ge \frac{1/\log r - 1/\log R}{1 + 1/\log r} = \frac{\log(R/r)}{(\log r + 1)\log R} \ge \frac{2}{2(\log R)^2} = \frac{1}{(\log R)^2} \ge \frac{10}{(\log R)^3} \ge \frac{10r}{R}.$$
Hence $c_R \le c_r(1 - 10r/R)$.

If $b(r, c_r) \le r^{-\kappa/2}$, then monotonicity, Lemma 7, $c_r \le r^{\delta - 1}$, and $(\delta - 1)s + d - \alpha s = -d - s - \kappa$ give
$$b(R, c_R) \le C_2 R^{d+s} r^{-d-s-\kappa} + C_2 (R/r)^{2d} r^{-\kappa} = C_2 R^{-\kappa}\big((R/r)^{d+s+\kappa} + (R/r)^{2d+\kappa}\big) \le 2 C_2 \big(2(\log R)^3\big)^{2d+s+\kappa} R^{-\kappa}.$$
Choose $R_0 \ge R_1$ (independent of $a \in (0, 1/2]$) so large that $2 C_2 (2(\log R)^3)^{2d+s+\kappa} \le R^{\kappa/2}$ for all $R \ge R_0$. Then $b(R, c_R) \le R^{-\kappa/2}$ holds whenever $R \ge R_0$ and $b(r, c_r) \le r^{-\kappa/2}$.

For $3 \le R < R_0$, the event $\operatorname{Bad}_R(0; c_R)$ implies the existence of an edge with one endpoint in $B_\infty(0, 3R)$ of length $\ge 1$ and weight $\le 6Rc_R \le 12a R^\delta$. By (26) (with $r = 1$), $b(R, c_R) \le C_1 (7R)^d (12a R^\delta)^s \le C_3 a^s R_0^{d + \delta s}$. Fix $a \in (0, 1/2]$ so small that $C_3 a^s R_0^{d + \delta s} \le R_0^{-\kappa/2}$. Then $b(R, c_R) \le R^{-\kappa/2}$ for all $3 \le R < R_0$, and since $3 \le r < R$ for all $R \ge R_0$, strong induction on $R$ yields $b(R, c_R) \le R^{-\kappa/2}$ for all integers $R \ge 3$.

Next, for any integer $R \ge 60$, set $r := \lfloor R/20 \rfloor$. Then $r \ge 3$, $20 \le R/r \le 40$, and $c_r(1 - 10r/R) \ge a r^{\delta - 1} \cdot \frac{1}{2} \ge \frac{a}{2} R^{\delta - 1}$. Applying Lemma 7 with $b(r, c_r) \le r^{-\kappa/2}$ gives
$$b\big(R, \tfrac{a}{2} R^{\delta - 1}\big) \le C_2 R^{-\kappa}\big((R/r)^{d+s+\kappa} + (R/r)^{2d+\kappa}\big) \le C_4 R^{-\kappa}$$
for all $R \ge 60$, and for all $R \ge 1$ after enlarging $C_4$.

Finally, set $c_0 := a/4$. For any integer $n \ge 1$, if there exists $y \in \mathbb{Z}^d$ with $\|y\|_\infty \ge n$ and $T^{(\infty)}(0, y) \le c_0 n^\delta$, then there exists a finite path $\pi = (x_0, \dots, x_N)$ from $x_0 = 0$ to $x_N = y$ with $W_\pi^{(\infty)} < \frac{a}{2} n^\delta$. Let $\tau := \min\{j \ge 1 : \|x_j\|_\infty \ge n\}$.
- If $\|x_\tau - x_{\tau-1}\|_\infty \ge n$, there is an edge with one endpoint in $B_\infty(0, n - 1)$ of length $\ge n$ and weight $< \frac{a}{2} n^\delta$; by (26), this has probability at most $C_1 (2n+1)^d (\frac{a}{2} n^\delta)^s n^{d - \alpha s} \le C_5 n^{-\kappa}$.
- If $\|x_\tau - x_{\tau-1}\|_\infty < n$, then $n \le \|x_\tau\|_\infty < 2n$, every vertex $x_0, \dots, x_\tau$ lies in $B_\infty(0, 2n) \subseteq B_\infty(0, 3n)$, and $W_{\pi[0,\tau]}^{(\infty)} < \frac{a}{2} n^\delta \le \frac{a}{2} n^{\delta - 1} \|x_\tau\|_\infty$, so $\operatorname{Bad}_n(0; \frac{a}{2} n^{\delta - 1})$ occurs; this has probability at most $C_4 n^{-\kappa}$.

Summing yields (28) with $C := C_4 + C_5$. Since $\kappa > 0$, (28) is summable along $n = 2^j$; by Borel–Cantelli, a.s. for all large $j$ and all $y$ with $2^j \le \|y\|_\infty < 2^{j+1}$, $T(0, y) \ge T^{(\infty)}(0, y) > c_0 2^{j\delta} \ge 2^{-\delta} c_0 \|y\|_\infty^\delta \ge (2d)^{-\delta} c_0 \|y\|_1^\delta$. $\square$

---

### Completion of Proofs for Regime IV Lower Bounds

In Regime IV ($2d/s < \alpha < 1 + 2d/s$), for any $\varepsilon \in (0, \delta_*)$, Proposition 8 with $\delta = \delta_* - \varepsilon$ and $\kappa = \varepsilon s$ together with (3) gives $\mathbb{P}(\exists y : \|y\|_\infty \ge n,\, T(0, y) \le c_0 n^{\delta_* - \varepsilon}) \le C n^{-\varepsilon s}$ and a.s. $T(0, y) \ge c_\varepsilon \|y\|_1^{\delta_* - \varepsilon}$ for all sufficiently distant $y$. For the diameter upper bound, given any $\varepsilon > 0$, choose $\eta \in (0, \delta_*)$ with $(\delta_* - \eta)^{-1} < \delta_*^{-1} + \varepsilon$; then a.s. there is a finite random $r_\eta$ such that every $y \in B_t$ satisfies $\|y\|_1 \le \max\{r_\eta, (t/c_\eta)^{1/(\delta_* - \eta)}\}$, giving $D_t \le 2\max\{r_\eta, (t/c_\eta)^{1/(\delta_* - \eta)}\} \le t^{1/\delta_* + \varepsilon}$ eventually a.s.

Combining with the upper bounds of Section 5 (noting that for $T_n = O_{\mathbb{P}}(n^{\delta_*})$, given any $\delta, \eta > 0$, $\mathbb{P}((\log T_n)/(\log n) \le \delta_* + \delta) \ge \mathbb{P}(T_n \le M(\eta) n^{\delta_*}) \ge 1 - \eta$ for all large $n$, and $\eta$ is arbitrary) yields $(\log T_n)/(\log n) \xrightarrow{\mathbb{P}} \delta_*$ and $(\log D_t)/(\log t) \xrightarrow{\mathbb{P}} 1/\delta_*$. $\square$

---

## 8. Regime V: Deterministic Norm, $L^p$ Convergence, and Shape Theorem ($\alpha > 1 + 2d/s$)

**Proof of Main Theorem, Part 4.** Applying Proposition 8 with $\delta = 1$ and $\kappa = (\alpha - 1)s - 2d > 0$ (together with (3)) immediately yields constants $c_0, C > 0$ such that
$$\mathbb{P}\big(\exists y \in \mathbb{Z}^d : \|y\|_\infty \ge n,\ T(0, y) \le c_0 n\big) \le C n^{-((\alpha - 1)s - 2d)} \qquad \text{for all integers } n \ge 1,$$
and almost surely $T(0, y) \ge c_- \|y\|_1$ for all sufficiently distant $y \in \mathbb{Z}^d$, where $c_- := c_0 / (2d) > 0$.

**Directional limits and $L^p$ convergence.** Fix $u \in \mathbb{Z}^d \setminus \{0\}$ and set $X_{m,n} := T(mu, nu)$ for integers $0 \le m < n$. The array $(X_{m,n})$ is nonnegative, subadditive ($T(mu, nu) \le T(mu, ru) + T(ru, nu)$), and stationary under translation by $u$, with $\mathbb{E}[X_{0,1}] \le M_1 \|u\|_1 < \infty$ by Lemma 2(c). Translation by $u \ne 0$ on the product space $((0, \infty]^E, \mathbb{P})$ is strongly mixing (hence ergodic): any two cylinder events depend on finite subsets of $E$, which become disjoint—and hence independent—under sufficiently large shifts by $u$, and general events can be approximated in $L^1$ by cylinder events. By Liggett's subadditive ergodic theorem (1985), there exists a deterministic constant $\nu(u) \in [0, \infty)$ such that
$$\frac{T(0, nu)}{n} \xrightarrow{n \to \infty} \nu(u) \qquad \text{a.s. and in } L^1, \qquad \nu(u) = \lim_{n \to \infty} \frac{\mathbb{E}[T(0, nu)]}{n}.$$
Set $\nu(0) := 0$. Taking a countable intersection gives simultaneous almost-sure convergence for all $u \in \mathbb{Z}^d$.

**Norm extension.** Symmetry and stationarity give $T(0, -nu) \stackrel{d}{=} T(nu, 0) = T(0, nu)$, so $\nu(-u) = \nu(u)$. Passing along the subsequence $nl$ yields $\nu(lu) = l \nu(u)$ for every integer $l \ge 1$. Taking expectations in the triangle inequality $T(0, n(u+v)) \le T(0, nu) + T(nu, n(u+v))$, using stationarity $\mathbb{E}[T(nu, n(u+v))] = \mathbb{E}[T(0, nv)]$, dividing by $n$, and sending $n \to \infty$ gives $\nu(u + v) \le \nu(u) + \nu(v)$. Setting $c_+ := \max_{1 \le r \le d} \nu(e_r) \le M_1 < \infty$, we obtain $|\nu(u) - \nu(v)| \le \nu(u - v) \le c_+ \|u - v\|_1$ for all $u, v \in \mathbb{Z}^d$. For every $u \in \mathbb{Z}^d \setminus \{0\}$, the almost-sure lower bound $T(0, nu) \ge c_- n\|u\|_1$ (eventually) yields $\nu(u) \ge c_- \|u\|_1$ (in particular $c_+ \ge c_- > 0$). Extending $\nu$ to $\mathbb{Q}^d$ via $\nu(u/l) := \nu(u)/l$ ($u \in \mathbb{Z}^d, l \in \mathbb{N}$) is well-defined by integer homogeneity, preserves symmetry, subadditivity, rational homogeneity, and the two-sided bound $c_- \|y\|_1 \le \nu(y) \le c_+ \|y\|_1$, and therefore extends uniquely by continuity to a norm $\nu$ on $\mathbb{R}^d$ satisfying $c_- \|y\|_1 \le \nu(y) \le c_+ \|y\|_1$ and $|\nu(y) - \nu(z)| \le c_+ \|y - z\|_1$ for all $y, z \in \mathbb{R}^d$.

**Uniform almost-sure convergence.** Fix a dyadic rational $\eta \in (0, 1)$ and a finite $\eta$-net $\{q_1, \dots, q_J\}$ of $[-2, 2]^d$ (in $\ell_\infty$) consisting of dyadic rational vectors; choose $m_0 \in \mathbb{N}$ so that $2^{m_0} q_i \in \mathbb{Z}^d$ for all $1 \le i \le J$. For all integers $j \ge m_0$ sufficiently large that $d \eta 2^j \ge 1$, every $y \in B_\infty(2^j q_i, \eta 2^j)$ satisfies $\|y - 2^j q_i\|_1 \le d \eta 2^j$. Applying Lemma 2(b) with $q = d + 1$ and $R = d \eta 2^j$ and taking a union bound gives
$$\mathbb{P}\!\left(\exists i \le J,\ y \in B_\infty(2^j q_i, \eta 2^j) : T(2^j q_i, y) > A_0 d \eta 2^j\right) \le J (2\eta 2^j + 1)^d C_{d+1} (d\eta 2^j)^{-(d+1)} \le C'_\eta 2^{-j},$$
which is summable in $j$. By Borel–Cantelli, a.s. all such local passage times are eventually at most $A_0 d \eta 2^j$. Moreover, since $2^{m_0} q_i \in \mathbb{Z}^d$, the directional almost-sure limits give $\max_{1 \le i \le J} |T(0, 2^j q_i) - \nu(2^j q_i)| = o(2^j)$ a.s. For any $y \in \mathbb{Z}^d$ with $2^j \le \|y\|_\infty < 2^{j+1}$, choose $q_i$ with $\|y/2^j - q_i\|_\infty \le \eta$; then $\|y - 2^j q_i\|_1 \le d\eta 2^j$, and by the triangle inequality and Lipschitzness of $\nu$,
$$|T(0, y) - \nu(y)| \le |T(0, 2^j q_i) - \nu(2^j q_i)| + T(2^j q_i, y) + c_+ \|y - 2^j q_i\|_1 \le o(2^j) + (A_0 + c_+) d \eta 2^j.$$
Dividing by $\|y\|_\infty \ge 2^j$ yields $\limsup_{\|y\|_\infty \to \infty} |T(0, y) - \nu(y)| / \|y\|_\infty \le (A_0 + c_+) d \eta$ a.s. Intersecting over $\eta = 2^{-r}$ ($r \in \mathbb{N}$) gives $\lim_{\|y\|_1 \to \infty} |T(0, y) - \nu(y)| / \|y\|_1 = 0$ a.s. Splitting $\|y\|_1 \le R$ (a finite maximum, a.s. finite by Lemma 2(c)) from $R < \|y\|_1 \le n$ gives $U_n = n^{-1} \max_{\|y\|_1 \le n} |T(0, y) - \nu(y)| \to 0$ almost surely.

**Arbitrary directions and $L^p$ convergence.** For $y = 0$ the claim is trivial. For $y \in \mathbb{R}^d \setminus \{0\}$, set $y_n := \lceil ny \rceil$. Then $\|y_n - ny\|_1 \le d$ and $\|y_n\|_1 \le (\|y\|_1 + d)n$, so
$$|n^{-1} T(0, y_n) - \nu(y)| \le (\|y\|_1 + d + 1) U_{\lceil (\|y\|_1 + d)n \rceil} + c_+ d / n \xrightarrow{n \to \infty} 0 \quad \text{a.s.}$$
For every $p \in [1, \infty)$, Lemma 2(c) with $R = (\|y\|_1 + d)n \ge 1$ yields $\sup_{n \ge 1} \mathbb{E}[(T(0, y_n)/n)^{p+1}] \le M_{p+1}(\|y\|_1 + d)^{p+1} < \infty$, so $(|T(0, y_n)/n - \nu(y)|^p)_{n \ge 1}$ is uniformly integrable, and hence $T(0, \lceil ny \rceil)/n \to \nu(y)$ in $L^p$.

**Almost-sure shape theorem.** Fix $\varepsilon \in (0, 1)$, choose $L > 1 + 1/c_-$, and set $n_t := \lceil Lt \rceil$. On the probability-$1$ event where $T(0, y) \ge c_- \|y\|_1$ eventually and $U_n \to 0$, for all sufficiently large $t$ we have $B_t \subseteq \{y : \|y\|_1 \le n_t\}$, $t/c_- + d/2 \le n_t$, $n_t U_{n_t} \le \varepsilon t / 2$, and $c_+ d / 2 \le \varepsilon t / 2$. Then:
- For any $z \in \mathbf{B}_t$, there exists $y \in B_t$ with $\|z - y\|_\infty \le 1/2$ (so $\|z - y\|_1 \le d/2$). Since $\|y\|_1 \le n_t$, $\nu(z) \le \nu(y) + c_+ d/2 \le T(0, y) + n_t U_{n_t} + c_+ d/2 \le (1 + \varepsilon)t$, so $\mathbf{B}_t \subseteq (1 + \varepsilon)t B_\nu$.
- For any $z \in (1 - \varepsilon)t B_\nu$, choose $y \in \mathbb{Z}^d$ with $\|z - y\|_\infty \le 1/2$ (so $\|z - y\|_1 \le d/2$). Then $\|y\|_1 \le \|z\|_1 + d/2 \le \nu(z)/c_- + d/2 \le t/c_- + d/2 \le n_t$, so $T(0, y) \le \nu(y) + n_t U_{n_t} \le \nu(z) + c_+ d/2 + \varepsilon t/2 \le (1 - \varepsilon)t + \varepsilon t = t$. Hence $y \in B_t$ and $z \in \mathbf{B}_t$, giving $(1 - \varepsilon)t B_\nu \subseteq \mathbf{B}_t$.

Intersecting over $\varepsilon = 1/r$ ($r \ge 2$) and using monotonicity in $\varepsilon$ completes the proof. $\square$

---

## 9. Role of Negative Moments and Degenerate Cases

For completeness, we record why the lower-tail exponent $s$ at $0$—and not any upper-tail moment—governs all three transitions:

1. **Negative moments under (H).** By Tonelli's theorem, for every $r > 0$, $\mathbb{E}[\omega^{-r}] = r \int_0^\infty t^{-r-1} F(t)\,dt$ (with $\infty^{-r} = 0$). The tail integral over $(t_0, \infty)$ is at most $t_0^{-r} < \infty$, while on $(0, t_0]$ the bound (1) sandwiches $\int_0^{t_0} t^{-r-1} F(t)\,dt$ between $c_1$ and $c_2$ times $\int_0^{t_0} t^{s-r-1}\,dt$. Hence (H) implies $\mathbb{E}[\omega^{-r}] < \infty$ for all $0 < r < s$ and $\mathbb{E}[\omega^{-s}] = \infty$.

2. **Extreme heavy upper tails.** As an explicit example covered by the Main Theorem, take $F(t) = \frac{1}{2} t^s$ for $t \in [0, 1]$ and $\mathbb{P}(\omega > t) = \frac{1}{2(1 + \log t)}$ for $t \ge 1$. Then $\mathbb{E}[\omega^\zeta] = \infty$ for every $\zeta > 0$ (and even $\mathbb{E}[\log(1 + \omega)] = \infty$), yet all four parts of the Main Theorem hold unchanged. Even allowing an atom $\mathbb{P}(\omega = \infty) \in (0, 1 - c_1 t_0^s]$ leaves all four parts unchanged. (In contrast, on finite-degree nearest-neighbor $\mathbb{Z}^d$, the almost-sure shape theorem requires $\mathbb{E}[\min(\omega_1, \dots, \omega_{2d})^d] < \infty$; on the complete graph, infinite degree removes all upper-tail moment requirements.)

3. **Atom at zero ($\mathbb{P}(\omega = 0) = p_0 > 0$).** For any $x \ne 0$, the 2-hop events $\{\omega_{0z} = 0,\, \omega_{zx} = 0\}$ are mutually independent across $z \in \mathbb{Z}^d \setminus \{0, x\}$, each with probability $p_0^2 > 0$. By Borel–Cantelli, infinitely many occur a.s., so $T(x, y) = 0$ a.s. for all $x, y \in \mathbb{Z}^d$ and all $\alpha > 0$ (all regimes collapse to instantaneous growth).

4. **Bounded away from zero ($\mathbb{P}(\omega \ge c) = 1$ for some $c > 0$, $\mathbb{P}(\omega < \infty) > 0$; formally $s = \infty$).** Pick $b \in [c, \infty)$ with $p_b := F(b) > 0$.
   - If $0 < \alpha < 1$: for any path $\pi$ from $0$ to $x$, $\sum_{e \in \pi} \|e\|_1^\alpha \ge (\sum_{e \in \pi} \|e\|_1)^\alpha \ge \|x\|_1^\alpha$, so $T(0, x) \ge c\|x\|_1^\alpha$ deterministically. Conversely, considering the 2-hop paths $0 \to z \to x$ with $z \in B_\infty(0, \|x\|_1) \setminus \{0, x\}$ (each satisfying $\omega_{0z}, \omega_{zx} \le b$ with probability $p_b^2 > 0$, giving cost $\le b(d^\alpha + (d+1)^\alpha)\|x\|_1^\alpha$), we get $\mathbb{P}(T(0, x) > b(d^\alpha + (d+1)^\alpha)\|x\|_1^\alpha) \le (1 - p_b^2)^{|B_\infty(0, \|x\|_1)| - 2} \to 0$ as $\|x\|_1 \to \infty$. Thus $T(0, \lceil nx \rceil) = \Theta_{\mathbb{P}}(n^\alpha)$.
   - If $\alpha \ge 1$: since $\|e\|_1^\alpha \ge \|e\|_1$, $T(0, x) \ge c\|x\|_1$ deterministically; Lemma 2(b)–(c) (which require only $p_b > 0$) and the exact argument of Section 8 yield a deterministic norm $\nu$ with $c\|y\|_1 \le \nu(y) \le c_+\|y\|_1$, a.s. and $L^p$ convergence ($p \ge 1$), and the a.s. shape theorem.
   Hence the thresholds formally collapse to $0, 0, 1$.

---

## 10. Computational Sanity Checks

The proof above is completely analytical and does not rely on numerical simulation. As an independent sanity check on the inequalities (BK inequality on $K_4$ with an atom at $+\infty$ of mass $0.2$, exhaustive check of the overlap lemma for $2 \le k \le 9$, shell and annulus cardinality bounds, binary-bridge disjointness margin, renormalization step inequalities for $R \ge \lceil e^{10} \rceil$, Lemma 1 bounds for $s = 0.7$ with $\mathbb{E}[\omega^\zeta] = \infty$) and to confirm finite-size behavior across all four regimes under the extreme heavy-tailed law $F(t) = \frac{1}{2}t$ on $[0, 1]$, $\mathbb{P}(\omega > t) = \frac{1}{2(1 + \log t)}$ on $[1, \infty)$ ($d = 1, s = 1$, thresholds $1, 2, 3$), run:

```bash
TMPDIR=.tmp/PC-012916 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-012916/sanity_checks.py
```

Observed output:
- BK check on $K_4$ (atom at $+\infty$ of mass $0.2$, $\mathbb{E}[\omega^\zeta] = \infty$): $\mathbb{P}(A \circ B) = 0.44355 \le \mathbb{P}(A)\mathbb{P}(B) = 0.50985$ (margin $0.06630$).
- Overlap lemma verified exhaustively for $2 \le k \le 9$.
- Shell cardinalities, annulus bounds, binary-bridge margin ($0.366667 > 0.25$), and renormalization step inequalities verified.
- Lemma 1 check ($s = 0.7$, $\mathbb{E}[\omega^\zeta] = \infty$, $k = 3$): $\mathrm{lb} = 0.001041 \le \mathrm{emp} = 0.003440 \le \mathrm{ub} = 0.143788$.
- Illustrative $d = 1, s = 1$ finite-box ($[-16, N+16]$, 25 trials) median passage times for $N = 32, 64, 128, 256$:
  - $\alpha = 0.6$ (Regime I): `[0.5986, 0.6458, 0.4704, 0.453]`, slopes `[0.109, -0.457, -0.054]`.
  - $\alpha = 1.5$ (Regime III): `[3.4562, 3.7413, 3.7472, 4.9167]`, slopes `[0.114, 0.002, 0.392]`.
  - $\alpha = 2.5$ (Regime IV, $\delta_* = 0.5$): `[14.2647, 20.8762, 35.3075, 56.1496]`, slopes `[0.549, 0.758, 0.669]`.
  - $\alpha = 3.8$ (Regime V, $\delta = 1$): `[44.0189, 108.7217, 209.7413, 387.4808]`, slopes `[1.304, 0.948, 0.886]`.

*(These finite-box simulations are purely illustrative sanity checks; the Main Theorem rests entirely on the rigorous proof in Sections 3–8.)*

---

## 11. Open Related Questions (Outside the Target Scope)

- Behavior on the three phase boundaries $\alpha \in \{d/s, 2d/s, 1 + 2d/s\}$ (note $\alpha = 1 + 2d/s$ is untreated in arXiv:2612.37068v1 for general $d$; $\alpha = 2d/s$ is treated there under $\mathbb{E}[\omega^\zeta] < \infty$ with slowly varying conditions).
- Sharp polylogarithmic factor (removing $\pm \varepsilon$) in Regime III and removing $-\varepsilon$ in the Regime IV lower bound; tightness and oscillations of $(\log n)^{-\Delta(\alpha s)} T_n$ in Regime III and distributional convergence of $n^{-(\alpha - 2d/s)} T_n$ in Regime IV.
- Fluctuation exponents and scaling limits in Regime V for $d \ge 2$ (and in $d = 1$ without $\mathbb{E}[\omega^\zeta] < \infty$).
- Exact necessary and sufficient condition on $F$ near $0$ when $F$ is not bounded above and below by multiples of a single power $t^s$ (e.g., regularly varying or sub-polynomial lower tails).

---

## 12. References (All Opened and Read Directly)

1. S. Chatterjee and P. S. Dey, *Multiple phase transitions in long-range first-passage percolation on square lattices*, arXiv:1309.5757v2 (2015; published in *Comm. Pure Appl. Math.* 69(2), 203–256, 2016), Sec. 1.8.
2. S. Chatterjee, P. S. Dey, and D. Kim, *Inhomogeneous long-range first-passage percolation in a random vertex environment*, arXiv:2609.20422v1 (17 Sep 2026), Assumption (A4), Theorems 3.1, 3.3, 3.5, 3.6, Remarks 3.2 and 3.4, Proposition 3.7, Sections 4–6, 9–10, and 12.
3. S. Chatterjee and P. S. Dey, *Scaling limit and universality for one-dimensional long-range first-passage metric in the linear-growth regime*, arXiv:2610.37180v1 (27 Oct 2026), Assumption 1.1, Propositions 3.8 and 3.9.
4. S. Chatterjee, P. S. Dey, and D. Kim, *Phase transitions for inhomogeneous long-range first-passage percolation in a random vertex environment*, arXiv:2612.37068v1 (22 Dec 2026), Theorems 1.1, 1.2, 1.4, 1.6, 1.8, Corollaries 1.3 and 1.5, Proposition 2.4, and Sections 3–5 (including Lemma 5.1 and Proposition 5.3, which cites Liggett [Lig85] for the subadditive ergodic theorem).
