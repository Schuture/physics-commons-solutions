# Solution: PC-006932 — Quartic-Order $\mathrm{BV}_\infty^\square$ Superform Quotient for Full Yang–Mills Theory

**Date:** 2026-12-25  
**Scope / Verdict:** **Partial result (quartic order / arity $\le 3$ construction and proof; all-orders arity $\ge 4$ coherence remains open).**  
We explicitly construct a degree-$-3$, totally graded-symmetric, purely algebraic (0-derivative) arity-3 shift $\sigma_3$ on $\Omega^\bullet(\mathbb{R}^{D|1})$ that, combined with the $C_\infty$ shift $f_2$ of Bonezzi–Chiaffrino–Hohm–Kallimani ([arXiv:2601.02478](https://arxiv.org/abs/2601.02478), Eq. (21)), puts **all** $\mathrm{BV}_\infty^\square$ operations through quartic (3-input / 4-point) order—namely $Q$, $b$, $\square$, $m_2$, $b_2$, $m_3$, $m_{3h}$, $\theta_3^{\mathrm{new}}$, $\theta_{3s}^{\mathrm{new}}$, $\theta_{3h}^{\mathrm{new}}$, and $b_3^{\mathrm{new}}$—into a form that **descends to the quotient** $\mathcal{K} = \Omega^\bullet(\mathbb{R}^{D|1})/\mathcal{I} \simeq \Omega^0 \oplus \Omega^1$ (output $\in \mathcal{I} = \bigoplus_{N\ge 2}\Omega^n$ whenever at least one input lies in $\mathcal{I}$), for **arbitrary spacetime dimension $D$**, **arbitrary ghost numbers**, and **all superform degrees $N_a \ge 0$ (including arbitrary powers of the bosonic coordinate $\mathcal{M}$ and odd coordinate $c$)**. We prove the ideal property by combining an exact analytic degree-counting proof for all $N_{\mathrm{sum}} \ge 7$ (and $N_1+N_2 \ge 5$ for $m_2, b_2$) with exhaustive symbolic verification of all 1,340 distinct unordered triples with $N_{\mathrm{sum}} \le 6$, $\max N_a \ge 2$ (and all 125 unordered pairs with $N_1+N_2 \le 4$, $\max N_a \ge 2$) in the universal Lorentz-invariant tensor algebra.

---

## 1. Exact Definitions and Conventions

We follow [arXiv:2601.02478](https://arxiv.org/abs/2601.02478) Eqs. (3)–(27). The de Rham complex $\Omega^\bullet \equiv \Omega^\bullet(\mathbb{R}^{D|1})$ consists of superfields $F(x^\mu, c; C^\mu, \mathcal{M})$ polynomial in $(c, C^\mu, \mathcal{M})$, with $c^2 = 0$, $C^\mu C^\nu = -C^\nu C^\mu$, and $\mathcal{M}$ bosonic (so powers $\mathcal{M}^m$ with $m \ge 0$ are unbounded). The bidegrees are:

| Coordinate | Parity | Ghost degree $G$ | Superform degree $N$ |
|---|---|---:|---:|
| $x^\mu$ | even | $0$ | $0$ |
| $c$ | odd | $1$ | $0$ |
| $C^\mu \equiv dx^\mu$ | odd | $1$ | $1$ |
| $\mathcal{M} \equiv dc$ | even | $2$ | $1$ |

For a homogeneous monomial $c^p \mathcal{M}^m C^{\mu_1}\cdots C^{\mu_r} f(x)$, we have $p \in \{0,1\}$, $r,m \ge 0$, superform degree $N = r + m$, and ghost degree $G = p + r + 2m$. The decomposition is $\Omega^\bullet = \Omega^0 \oplus \Omega^1 \oplus \mathcal{I}$ with $\mathcal{I} = \bigoplus_{N\ge 2}\Omega^n$, and the kinematic space is $\mathcal{K} = \Omega^\bullet/\mathcal{I} \simeq \Omega^0 \oplus \Omega^1$, spanned by:
- $G=0, N=0$: $\lambda(x)$ (gauge parameter),
- $G=1, N=1$: $C^\mu A_\mu(x)$ (gluon field $A$),
- $G=1, N=0$: $c\,\varphi(x)$ (auxiliary scalar $\varphi$),
- $G=2, N=1$: $c\,C^\mu E^*_\mu(x)$ (vector equation $E^*$, labeled `Ev` in code) and $\mathcal{M}\,E(x)$ (scalar equation $E$),
- $G=3, N=1$: $c\,\mathcal{M}\,N(x)$ (Noether identity $N$).

### 1.1 Strict $\mathrm{BV}^\square$ structure on $\Omega^\bullet(\mathbb{R}^{D|1})$
With left derivatives $\partial_c$, $\partial_{C^\mu}$, $d^\dagger = \partial_{x_\mu}\partial_{C^\mu}$, $h = c\,d^\dagger$ ($h^2 = 0$), and $\square = \partial^\mu \partial_\mu$:
$$d = C^\mu \partial_\mu + \mathcal{M}\,\partial_c, \qquad \Delta = c\,\square - \mathcal{M}\,d^\dagger, \qquad Q = e^h d e^{-h} = d + \Delta, \qquad b = \partial_c,$$
satisfying $Q^2 = b^2 = 0$ and $[Q, b] = Qb + bQ = \square$. The transported product and strict bracket are
$$\mu = e^h \circ \wedge \circ (e^{-h}\otimes e^{-h}) = (1+h)\circ\wedge\circ\bigl((1-h)\otimes(1-h)\bigr), \qquad \beta_2 = [b, \mu].$$
In our left-derivative convention (with $\partial(f) := [Q, f] = Q\circ f - (-1)^{|f|} f\circ (Q\otimes 1 + \dots)$ and $[b, f] = b\circ f - (-1)^{|f|} f\circ (b\otimes 1 + \dots)$):
- $\mu$ is graded-commutative ($|\mu|=0$), associative, $[Q,\mu]=0$;
- $\beta_2$ has degree $-1$, is graded-symmetric ($\beta_2(1,2) = (-1)^{g_1 g_2}\beta_2(2,1)$), satisfies $[b,\beta_2]=0$, $[Q,\beta_2]=[\square,\mu]$, and the strict Poisson identity
  $$\beta_2(f_1, \mu(f_2, f_3)) = \mu(\beta_2(f_1, f_2), f_3) + (-1)^{g_2(g_1+1)}\mu(f_2, \beta_2(f_1, f_3)).$$

### 1.2 $C_\infty$ shift and induced weight-2 $\mathrm{BV}_\infty^\square$ maps
Following [arXiv:2601.02478](https://arxiv.org/abs/2601.02478) Eqs. (19)–(24), let $f_2 = c\,\theta_2$ ($|f_2|=-1$, $|\theta_2|=-2$, both graded-symmetric) where for $F \in \Omega^0\oplus\Omega^1$ and $\chi, \chi_1, \chi_2 \in \mathcal{I}$:
$$\theta_2(F, \chi) = (-1)^{|F|}\,\bigl(\partial_{C^\mu} F\bigr)\bigl(\partial_{C_\mu}\chi\bigr), \qquad \theta_2(\chi, F) = (-1)^{|F||\chi|}\theta_2(F, \chi),$$
$$\theta_2(\chi_1, \chi_2) = -\tfrac{1}{2}\,\mathcal{M}\,\bigl(\partial_{C^\mu}\partial_{C^\nu}\chi_1\bigr)\bigl(\partial_{C_\mu}\partial_{C_\nu}\chi_2\bigr), \qquad \theta_2(F_1, F_2) = 0.$$
This yields the $C_\infty$ operations on $\Omega^\bullet(\mathbb{R}^{D|1})$:
$$m_2 = \mu + \partial f_2, \qquad b_2 = [b, m_2] = \beta_2 - \partial\theta_2 + [\square, f_2],$$
$$\mathcal{M}_3 = m_2 \circ_1 f_2 + f_2 \circ_1 \mu, \qquad m_{3h} = \mathcal{M}_3(1 - \pi), \qquad m_3(1,2,3) = m_{3h}(1,2|3) - (-1)^{g_1(g_2+g_3)} m_{3h}(2,3|1),$$
where $\pi$ is the graded cyclic symmetrizer for maps graded-symmetric in the first two slots,
$$(\pi T)(1,2,3) := \tfrac{1}{3}\bigl(T(1,2,3) + (-1)^{g_1(g_2+g_3)} T(2,3,1) + (-1)^{g_3(g_1+g_2)} T(3,1,2)\bigr),$$
and $m_3$ agrees identically with Eq. (24) of [arXiv:2601.02478](https://arxiv.org/abs/2601.02478) (with $[Q, m_3] = +m_2(m_2\otimes 1 - 1\otimes m_2)$ and the $C_\infty$ shuffle relations $m_3 \circ (\mathrm{id} - (12) + (132)) = m_3 \circ (\mathrm{id} - (23) + (123)) = 0$).

Defining the failure of Poisson compatibility $k_3(1,2,3) = b_2(m_2(1,2),3) - (-1)^{g_1(g_2+g_3)}m_2(b_2(2,3),1) - (-1)^{g_3(g_1+g_2)}m_2(b_2(3,1),2)$ and the Jacobiator $\mathrm{Jac}_{b_2}(1,2,3) = b_2(b_2(1,2),3) + (-1)^{g_1(g_2+g_3)}b_2(b_2(2,3),1) + (-1)^{g_3(g_1+g_2)}b_2(b_2(3,1),2)$, the **induced weight-2 $\mathrm{BV}_\infty^\square$ maps** on $\Omega^\bullet(\mathbb{R}^{D|1})$ are:
$$\theta_3^{\mathrm{ind}} = -[b, \mathcal{M}_3] - 3\pi\bigl(f_2 \circ_1 \beta_2 - m_2 \circ_1 \theta_2\bigr), \qquad b_3^{\mathrm{ind}} = -[b, \theta_{3s}^{\mathrm{ind}}] = +3\pi\bigl(\theta_2 \circ_1 \beta_2 - b_2 \circ_1 \theta_2\bigr),$$
with $\theta_{3s}^{\mathrm{ind}} := \pi\theta_3^{\mathrm{ind}}$ and $\theta_{3h}^{\mathrm{ind}} := (1-\pi)\theta_3^{\mathrm{ind}} = -[b, m_{3h}]$.

**Why an additional $\mathrm{BV}_\infty^\square$ shift is required:** Because $b$ and $m_{3h}$ already preserve $\mathcal{I}$, $\theta_{3h}^{\mathrm{ind}} = -[b, m_{3h}]$ automatically preserves $\mathcal{I}$ (as do $k_3$ and $\mathrm{Jac}_{b_2}$). However, $\theta_{3s}^{\mathrm{ind}}$ and $b_3^{\mathrm{ind}}$ **fail** to preserve $\mathcal{I}$: across all $p_{\mathrm{sum}}=0$, $N_{\mathrm{sum}}\le 6$ unordered triples with $\max N_a \ge 2$, both $\theta_{3s}^{\mathrm{ind}}$ and $b_3^{\mathrm{ind}}$ leave $\mathcal{I}$ on the exact same **10 sectors** $((r_a, m_a))$:
$$\bigl\{((0,0),(1,0),(2,0)),\,((0,0),(1,0),(3,0)),\,((0,0),(1,0),(2,1)),\,((0,0),(2,0),(2,0)),\,((0,0),(2,0),(1,1)),$$
$$((0,0),(2,0),(3,0)),\,((1,0),(1,0),(2,0)),\,((1,0),(1,0),(1,1)),\,((1,0),(0,1),(2,0)),\,((1,0),(2,0),(2,0))\bigr\}.$$
(See [`extras_results.json`](file://extras_results.json).)

---

## 2. Explicit Quartic-Order $\mathrm{BV}_\infty^\square$ Shift $\sigma_3$ and Transformed Maps

### 2.1 Graph-contraction operators
For non-negative integers $(e_{12}, e_{23}, e_{13})$ and $m_{\mathrm{extra}} \ge 0$, define the raw contraction operator $C_{e_{12},e_{23},e_{13}}^{(m_{\mathrm{extra}})}$ acting on homogeneous superforms $(F_1, F_2, F_3)$ by pulling out $e_{12}+e_{13}$ left $\partial_C$-derivatives from $F_1$, $e_{12}+e_{23}$ from $F_2$, and $e_{13}+e_{23}$ from $F_3$ in canonical order, contracting pairwise via $\eta^{\mu\nu}$, multiplying by the Koszul factor $(-1)^{(e_{12}+e_{23})g_1 + (e_{13}+e_{23})(g_1+g_2)}$, and multiplying on the left by $\mathcal{M}^{m_{\mathrm{extra}}}$ (implemented verbatim in `contract_graph` and `make_graph_op` in [`bv_quartic.py`](file://bv_quartic.py#L70-L158)). Define its unnormalized graded $S_3$-symmetrization:
$$G_{e_{12},e_{23},e_{13}}^{(m_{\mathrm{extra}})}(F_1, F_2, F_3) := \sum_{\sigma \in S_3} \epsilon(\sigma; g_1, g_2, g_3)\,C_{e_{12},e_{23},e_{13}}^{(m_{\mathrm{extra}})}(F_{\sigma(1)}, F_{\sigma(2)}, F_{\sigma(3)}),$$
where $\epsilon(\sigma; g_1, g_2, g_3)$ is the Koszul sign of permuting $(F_1, F_2, F_3)$ by $\sigma$. The two operators appearing in our solution are:
$$G_{\mathrm{tri}} := G_{1,0,1}^{(0)} \quad (\text{degree }-4,\;\Delta r=-4,\;\Delta m=0), \qquad G_{M_2} := G_{2,0,1}^{(1)} \quad (\text{degree }-4,\;\Delta r=-6,\;\Delta m=+1).$$
Note that for $G_{\mathrm{tri}}$ and $G_{M_2}$, the two-contraction $\mathcal{M}^0$ graph $G_{\mathrm{dbl}} := G_{2,0,0}^{(0)}$ is nonzero and symmetric, whereas the two remaining three-contraction $\mathcal{M}^1$ graphs $G_{1,1,1}^{(1)}$ (`M1`) and $G_{3,0,0}^{(1)}$ (`M3`) vanish identically under graded $S_3$-symmetrization (checked in [`solve_full_sigma3.py`](file://solve_full_sigma3.py)).

### 2.2 Exact shift $\sigma_3$ and uniqueness
Writing $\mathrm{srm}(F_1,F_2,F_3) := \mathrm{sorted}\bigl(((r_1,m_1),(r_2,m_2),(r_3,m_3))\bigr)$ (independent of $c$-powers $p_a \in \{0,1\}$, which pass through with $c^2 = 0$), define the degree-$-3$, totally graded-symmetric, purely algebraic (0-derivative) map $\sigma_3 = c\,\tau_3$ on $\Omega^\bullet(\mathbb{R}^{D|1})$:
$$\sigma_3 := c\Bigl(
+\tfrac{1}{2}\,G_{\mathrm{tri}}\big|_{\mathrm{srm}\in\{((1,0),(1,0),(2,0)),\,((1,0),(1,1),(2,0)),\,((1,0),(2,0),(2,0))\}}
-\tfrac{1}{2}\,G_{\mathrm{tri}}\big|_{\mathrm{srm}\in\{((1,0),(1,0),(2,1)),\,((1,0),(1,0),(3,0))\}}
-\,G_{M_2}\big|_{\mathrm{srm}=((1,0),(2,0),(3,0))}
\Bigr),$$
and set $\tau_3 := [b, \sigma_3]$ (degree $-4$, totally graded-symmetric, algebraic). Note $\sigma_3$ vanishes identically whenever $N_{\mathrm{sum}} \ge 7$, whenever $N_{\mathrm{sum}} \le 3$, whenever $\max N_a \le 1$, or whenever $p_1+p_2+p_3 \ge 1$ (and $\tau_3$ vanishes whenever $p_1+p_2+p_3 \ge 2$).

**Uniqueness in the 0-derivative graph-contraction basis:** In [`solve_full_sigma3.py`](file://solve_full_sigma3.py), we parametrize the full 13-element sector-masked basis of $\mathcal{M}^0$ (`tri`, `dbl` with $r_{\mathrm{sum}}\ge 4$, $m_{\mathrm{sum}}\le 1$, $N_{\mathrm{sum}}\in\{4,5\}$) and $\mathcal{M}^1$ (`M1`, `M2`, `M3` with $r_{\mathrm{sum}}=6$, $m_{\mathrm{sum}}=0$) graph contractions (11 linearly independent nonzero elements after dropping the antisymmetric `M1` and `M3`). Imposing $\theta_{3s}^{\mathrm{new}} \equiv 0 \pmod{\mathcal{I}}$ on the 25 $p_{\mathrm{sum}}=0$ triples with $N_a \le 3$, $N_{\mathrm{sum}}\in[4,6]$, $m_{\mathrm{sum}}\le 1$, $\max N_a \ge 2$ generates **148** linear equations (`eqs_t=148`), which already determine a **unique** solution with **all five `dbl` coefficients equal to $0$** and the exact coefficients above (including `M2_123 = -1`). Adding the **144** equations from $b_3^{\mathrm{new}} \equiv 0 \pmod{\mathcal{I}}$ (`eqs_b=144`, 292 equations total) yields the exact same unique solution. In particular, the $\mathcal{M}^1$ three-contraction term $G_{M_2}$ on $((1,0),(2,0),(3,0))$ is strictly required (no pure-$\mathcal{M}^0$ solution exists), because on $((0,0),(2,0),(3,0))$ the $C^\mu\partial_\mu$ leg of $Q$ hits $(0,0)$ and produces $((1,0),(2,0),(3,0))$, where $G_{M_2}$ cancels the induced $\mathcal{M}$-valued obstruction.

### 2.3 Transformed $\mathrm{BV}_\infty^\square$ maps and arity-3 isomorphism interpretation
Applying the arity-3 shift determined by $(\sigma_3, \tau_3 = [b, \sigma_3])$ leaves $Q, b, \square, m_2, b_2, m_3, m_{3h}, \theta_{3h}$ unchanged and transforms $(\theta_3, \theta_{3s}, b_3)$ as:
$$\theta_3^{\mathrm{new}} = \theta_3^{\mathrm{ind}} + \partial\sigma_3, \qquad \theta_{3s}^{\mathrm{new}} = \theta_{3s}^{\mathrm{ind}} + \partial\sigma_3, \qquad \theta_{3h}^{\mathrm{new}} = \theta_{3h}^{\mathrm{ind}} = -[b, m_{3h}],$$
$$b_3^{\mathrm{new}} = -[b, \theta_{3s}^{\mathrm{new}}] = b_3^{\mathrm{ind}} - [\square, \sigma_3] + \partial\tau_3.$$
The equality $b_3^{\mathrm{new}} = b_3^{\mathrm{ind}} - [\square, \sigma_3] + \partial\tau_3$ follows from the graded Jacobi identity $[b, [Q, \sigma_3]] = [[b,Q],\sigma_3] - [Q, [b,\sigma_3]] = [\square, \sigma_3] - \partial\tau_3$ (directly verified on `((0,1,0),(0,2,0),(0,3,0))` in [`verify_extras.py`](file://verify_extras.py)).

In the curved coderivation formalism of Bonezzi–Chiaffrino–Hohm–Kallimani ([arXiv:2612.06426](https://arxiv.org/abs/2612.06426), Sec. 4.2, Eqs. (4.30), (4.51)), let $\bm{\sigma}_3$ be the totally graded-symmetric depth-$-1$, arity-3 algebraic coderivation lifting $\sigma_3$. Since $\sigma_3$ is totally graded-symmetric, $d_\alpha \bm{\sigma}_3 = 0$, so $\bm{\sigma}_3 = d_\alpha h(\bm{\sigma}_3)$ and $\bm{\tau}_3 := [\mathbf{b}, h(\bm{\sigma}_3)]$ is a depth-$0$, arity-3 coderivation lifting $\tau_3 = [b, \sigma_3]$. Setting $\bm{\Lambda}_3 := \bm{\sigma}_3 + \bm{\tau}_3$, the arity-3 shift above is precisely the **linearized gauge transformation** $\delta\mathbf{M} = (D + \mathrm{ad}_{\mathbf{M}})\bm{\Lambda}_3$ of the *curved Maurer–Cartan equation* $(u\,d_\alpha - h_\square)\mathbf{M}(u) + \frac{1}{2}[\mathbf{M}(u),\mathbf{M}(u)] = u\bm{\square}$:
$$(u\,d_\alpha - h_\square)\bm{\Lambda}_3 + [\mathbf{d} + u\,\mathbf{b}, \bm{\Lambda}_3] = \underbrace{\bm{\partial}\bm{\sigma}_3}_{\text{depth }-1,\;u^0} + \underbrace{\bm{\partial}\bm{\tau}_3 - h_\square(\bm{\sigma}_3)}_{\text{depth }0,\;u^0} + \underbrace{u\bigl(d_\alpha\bm{\tau}_3 + [\mathbf{b}, \bm{\sigma}_3]\bigr)}_{=\,0} + \underbrace{u\,[\mathbf{b}, \bm{\tau}_3]}_{=\,0}.$$
We emphasize that this linearized curved-MC gauge transformation is **not** nonlinear coalgebra conjugation $e^{\bm{\Lambda}_3}\circ Q(u)\circ e^{-\bm{\Lambda}_3}$: the coderivation $Q(u)$ itself contains no $h_\square$ term (so $e^{\bm{\Lambda}_3} Q(u) e^{-\bm{\Lambda}_3} = Q(u) - u\,d_\alpha\bm{\Lambda}_3 - [\mathbf{d}+u\mathbf{b},\bm{\Lambda}_3] + O(\text{arity }4)$ lacks $-h_\square(\bm{\sigma}_3)$ and carries the opposite sign), and unlike the depth-preserving isomorphisms of [arXiv:2612.06426](https://arxiv.org/abs/2612.06426) §4.1 (which keep $\bm{\Theta}_3(0)$ fixed), $\bm{\sigma}_3$ has depth $-1$ at $u^0$ and satisfies $[\bm{\sigma}_3, \mathbf{M}_2] \neq 0$ at arity 4 (depth $-2$; e.g. nonzero on $(A,A,F_2,\lambda)$, $(A,A,A,F_2)$, and $(A,A,F_2,F_2)$). Equivalently, in the operadic $\mathrm{cBV}_\infty$ framework of Medina-Mardones–Vallette ([arXiv:2512.12948](https://arxiv.org/abs/2512.12948), Theorem 33 proof and Definition 43), the combined transformation is a valid **weight-$\le 2$ $\mathrm{cBV}_\infty$ $\infty$-isotopy** generated by $(f_2^0, f_{1,1}^0, g_{1,1}^0) = (f_2, -\theta_2, +[\square, f_2])$ at weight 1 (noting that $f_2$ already fails to commute with $\square$, producing $g_{1,1}^0$) and $(f_{1,2}^0, f_{1,1,1}^0, g_{1,1,1}^0) = (\sigma_3, \tau_3, -[\square, \sigma_3])$ at weight 2, with all other weight-$\le 2$ components zero. This shifts $(\theta_{3s}, b_3)$ by $(\partial\sigma_3, \partial\tau_3 - [\square, \sigma_3])$ while preserving all arity $\le 2$ operations, the hook sector $(m_3, m_{3h}, \theta_{3h})$, the obstructions $n_1^1 = \square$, $n_{1,1}^0 = [\square, m_2]$, $n_{1,2}^0 = m_{3h}(d_\square - 3\,d_s\pi)$, $n_{1,1,1}^0 = -3\,\theta_3\,d_s\pi$ (with $n_2^1 = n_1^2 = n_{1,1}^1 = n_3^1 = n_{1,2}^1 = n_{1,1,1}^1 = n_{1,1}^2 = n_2^2 = n_1^3 = 0$), and all quartic $\mathrm{BV}_\infty^\square$ identities on $\Omega^\bullet(\mathbb{R}^{D|1})$:
- **(I1)** $k_3 = [Q, \theta_3^{\mathrm{new}}] + m_{3h}(d_\square - 3\,d_s\pi)$,
- **(I2)** $\theta_{3h}^{\mathrm{new}} + [b, m_{3h}] = 0$,
- **(I3)** $\mathrm{Jac}_{b_2} + [Q, b_3^{\mathrm{new}}] + 3\,\theta_3^{\mathrm{new}}\,d_s\pi = 0$ (matching [arXiv:2601.02478](https://arxiv.org/abs/2601.02478) Eq. (27), since $3\,d_s = 6(\partial^\mu\otimes\partial_\mu\otimes 1)$),
- **(I4)** $b_3^{\mathrm{new}} = -[b, \theta_{3s}^{\mathrm{new}}]$ and $[b, b_3^{\mathrm{new}}] = 0$,
- **(I5)** $[b, m_3(1,2,3)] + \theta_{3h}^{\mathrm{new}}(1,2|3) - (-1)^{g_1(g_2+g_3)}\theta_{3h}^{\mathrm{new}}(2,3|1) = 0$.

---

## 3. Proof of Ideal Preservation for All $N_a \ge 0$, All $\mathcal{M}^m$, All $c^p$, and All $D$

### 3.1 Analytic degree-counting proof for $N_1+N_2 \ge 5$ (bilinear) and $N_{\mathrm{sum}} \ge 7$ (trilinear)

Recall $N = r + m$ ($r = \#C^\mu \ge 0$, $m = \#\mathcal{M} \ge 0$). For every elementary operator:
- $d = C^\mu\partial_\mu + \mathcal{M}\partial_c$: $(\Delta r, \Delta m) \in \{(+1,0),(0,+1)\}$, $\Delta N = +1$.
- $\Delta = c\,\square - \mathcal{M}\,d^\dagger$: $(\Delta r, \Delta m) \in \{(0,0),(-1,+1)\}$, $\Delta N = 0$, $\Delta r \le 0$.
- Hence $Q = d + \Delta$ satisfies $\Delta N(Q) \ge 0$; $b = \partial_c$ and $\square$ satisfy $(\Delta r, \Delta m) = (0,0)$, $\Delta N = 0$.
- $\mu(F_1,F_2) = F_1 F_2 + c[\partial_{C^\mu}F_1\,\partial^\mu F_2 \pm (1\leftrightarrow 2)]$ satisfies $\Delta N(\mu) \in \{0, -1\}$ ($\Delta m = 0$).
- $\beta_2 = [b,\mu]$ satisfies $\Delta N(\beta_2) = -1$ ($\Delta m = 0$, $\Delta r = -1$).
- $\theta_2$ and $f_2 = c\,\theta_2$ satisfy:
  - on $(\mathcal{K},\mathcal{K})$: identically $0$;
  - on $(\mathcal{K},\mathcal{I})$ or $(\mathcal{I},\mathcal{K})$: $(\Delta r, \Delta m) = (-2, 0)$, $\Delta N = -2$;
  - on $(\mathcal{I},\mathcal{I})$: $(\Delta r, \Delta m) = (-4, +1)$, $\Delta N = -3$, and **vanishes unless both inputs have $r \ge 2$**.

**Bilinear maps ($m_2, b_2$):** For any pair with $N_1 + N_2 \ge 5$, every term in $m_2 = \mu + \partial f_2$ and $b_2 = \beta_2 - \partial\theta_2 + [\square, f_2]$ satisfies $\Delta N \ge -3$, so $N_{\mathrm{out}} \ge N_1 + N_2 - 3 \ge 2$, hence lies in $\mathcal{I}$. (Moreover, for $N_1 + N_2 = 4$ with $(N_1,N_2)=(2,2)$, $\Delta N(\theta_2)=-3$ produces $c^p \mathcal{M}^{m_1+m_2+1}$, on which $d^\dagger=0$ and $c\square$ annihilates $f_2=c\theta_2$, leaving only $d$ with $\Delta N=+1$, so $N_{\mathrm{out}}\ge 2$.)

**Trilinear maps ($m_3, m_{3h}, \theta_{3s}^{\mathrm{new}}, \theta_{3h}^{\mathrm{new}}, b_3^{\mathrm{new}}$) for $N_{\mathrm{sum}} = N_1+N_2+N_3 \ge 7$:**
1. **Shift terms:** $\sigma_3$ is explicitly supported only on $N_{\mathrm{sum}} \in \{4,5,6\}$. Hence $\sigma_3 = \tau_3 = \partial\sigma_3 = [\square,\sigma_3] = \partial\tau_3 = 0$ identically for all $N_{\mathrm{sum}} \ge 7$.
2. **Terms involving $\mu$ or $\beta_2$:** In $f_2\circ_1\mu$, $f_2\circ_1\beta_2$, and $\theta_2\circ_1\beta_2$, the inner map has $\Delta N \ge -1$ and the outer map has $\Delta N \ge -3$, so $N_{\mathrm{out}} \ge N_{\mathrm{sum}} - 4 \ge 3 \ge 2$. In $\mu\circ_1 f_2$ and $\beta_2\circ_1\theta_2$, the bound is likewise $N_{\mathrm{out}} \ge N_{\mathrm{sum}} - 4 \ge 3 \ge 2$.
3. **Nested $f_2/f_2$ and $\theta_2/\theta_2$ terms** in $m_2\circ_1 f_2$ (specifically $(\partial f_2)\circ_1 f_2$) and $b_2\circ_1\theta_2$ (specifically $(-\partial\theta_2)\circ_1\theta_2$ and $[\square, f_2]\circ_1\theta_2$):
   - If at least one of the two maps ($f_2$ or $\theta_2$) acts on $(\mathcal{K},\mathcal{K})$, the term is $0$.
   - If at least one acts on $(\mathcal{K},\mathcal{I})$ ($\Delta N = -2$), then the combined $\Delta N \ge -2 + (-3) = -5$, so $N_{\mathrm{out}} \ge N_{\mathrm{sum}} - 5 \ge 7 - 5 = 2$.
   - If **both** act on $(\mathcal{I},\mathcal{I})$ ($\Delta N = -3$ each) with no $d$ acting in between (either $[\square, f_2]\circ_1\theta_2$, or $Q$ acting on the outer output, or $Q$ acting via $\Delta$ which has $\Delta r \le 0$): let $(r_1, r_2, r_3)$ be the input $C$-degrees. The inner map requires $r_1 \ge 2$, $r_2 \ge 2$ and outputs $r_{12} = r_1 + r_2 - 4$. Since $\Delta r(\Delta) \le 0$, the outer map receives first input of $C$-degree $\le r_{12}$ and second input of $C$-degree $\le r_3$. For the outer map to be nonzero in its $(\mathcal{I},\mathcal{I})$ branch, both arguments must have $C$-degree $\ge 2$, forcing $r_1 + r_2 - 4 \ge 2$ and $r_3 \ge 2$, hence $N_{\mathrm{sum}} \ge r_1 + r_2 + r_3 \ge 8$, and therefore $N_{\mathrm{out}} \ge N_{\mathrm{sum}} - 6 \ge 2$.
   - If **both** act on $(\mathcal{I},\mathcal{I})$ and $Q$ acts via $d$ ($\Delta N = +1$) between them or on $F_3$: then total $\Delta N \ge -3 + 1 - 3 = -5$, so $N_{\mathrm{out}} \ge N_{\mathrm{sum}} - 5 \ge 7 - 5 = 2$.
4. Since $\Delta N(b) = 0$ and $\Delta N(Q) \ge 0$, every term of $[b, \mathcal{M}_3]$ inherits the exact same lower bound $N_{\mathrm{out}} \ge 2$. Since $m_3(1,2,3) = m_{3h}(1,2|3) - (-1)^{g_1(g_2+g_3)} m_{3h}(2,3|1)$, $\pi$, and $1-\pi$ all permute inputs without changing $N_{\mathrm{sum}}$, all of $m_3$, $m_{3h}$, $\theta_{3s}^{\mathrm{new}}$, $\theta_{3h}^{\mathrm{new}}$, and $b_3^{\mathrm{new}}$ map into $\mathcal{I}$ for **every** triple with $N_{\mathrm{sum}} \ge 7$. $\square$

### 3.2 Exhaustive symbolic verification of the remaining finite sectors ($N_1+N_2\le 4$ and $N_{\mathrm{sum}}\le 6$)
Because [`superform_engine.py`](file://superform_engine.py) represents each homogeneous superform monomial by generic commuting vectors $u_{a,j}^\mu$ (decomposable wedge products span all alternating $r_a$-tensors linearly), Fourier momenta $k_a^\mu$ (spanning arbitrary derivative monomials), and treats all Lorentz scalar contractions and spacetime dimension $D$ as algebraically independent polynomial variables (universal Lorentz-invariant tensor algebra, valid in every $D \ge 1$), vanishing on every basis sector proves exact vanishing on all smooth superforms in every dimension $D$.

| Check | Script | Coverage | Result |
|---|---|---|---|
| Linear & strict $\mathrm{BV}^\square$ ($\mu, \beta_2$) | `verify_2601.py` | $N \le 3$ linear; $N \le 2$ bilinear; assoc & Poisson | PASS (0 fails) |
| $m_2, b_2$ ideal check (closes $N_1+N_2\ge 5$ proof) | `verify_extras.py` | **ALL 125** unordered pairs, $N_1+N_2\le 4$, $\max N\ge 2$, all $p,r,m$ | PASS (0 fails) |
| $m_2, b_2$ ideal check (extra) & $C_\infty$ $m_3$ | `verify_2601.py` | All $N_a\le 3$ pairs; all $N_a\le 2$, $\max N\ge 2$ triples | PASS (0 fails) |
| Uniqueness of $\sigma_3$ (13-dim graph basis) | `solve_full_sigma3.py` | 25 triples; 148 ($\theta_{3s}$) + 144 ($b_3$) = 292 linear eqs | **Unique** solution |
| Quartic ideal check: $p_{\mathrm{sum}}=0$ | `full_verification.py` | **ALL 186** unordered triples, $N_{\mathrm{sum}}\le 6$, $\max N\ge 2$, all $r,m$ | PASS (0 fails) |
| Quartic ideal check: $p_{\mathrm{sum}}=1$ | `full_verification.py` | **ALL 484** unordered triples, $N_{\mathrm{sum}}\le 6$, $\max N\ge 2$, all $r,m$ | PASS (0 fails) |
| Quartic ideal check: $p_{\mathrm{sum}}\in\{2,3\}$, $N_{\mathrm{sum}}\le 5$ | `full_verification.py` | **ALL 331** unordered triples (+ 8 $N_{\mathrm{sum}}=6$ samples = 339) | PASS (0 fails) |
| Quartic ideal check: $p_{\mathrm{sum}}\in\{2,3\}$, $N_{\mathrm{sum}}=6$ | `verify_extras.py` | **ALL 339** unordered triples, $N_{\mathrm{sum}}=6$, $\max N\ge 2$, all $r,m$ | PASS (0 fails) |
| High-$N$ boundary witnesses | `full_verification.py`, `verify_extras.py` | 17 at $N_{\mathrm{sum}}=7$ + $N_{\mathrm{sum}}=8, 9, 15$ (`(0,5)^3`) | PASS (0 fails) |
| Graded symmetry + identities (I1)–(I5) | `full_verification.py` | 22 triples $\times$ (3 symmetries + 6 identities) | PASS (0 fails) |
| Arity-4 $C_\infty$ obstruction $m_4=0$ | `verify_extras.py` | 9 4-tuples (`AAAA`..`F2F2F2F2`) | PASS (0 fails) |
| 4-gluon Ward identity & $d(b_3)\cdot u_4=0$ | `verify_extras.py` | Symbolic $k_i^2=0$, $k_i\cdot u_i=0$, $s_{123}=0$ | PASS (`0`) |

Total exhaustive quartic ideal coverage: $186 + 484 + 331 + 339 = \mathbf{1{,}340}$ distinct unordered triples (100% of $N_{\mathrm{sum}}\le 6$, $\max N_a \ge 2$, all $p_a\in\{0,1\}$, all $r_a,m_a\ge 0$). Note that `full_verification.py` and `verify_extras.py` iterate over sorted (unordered) triples, which is fully exhaustive for the totally graded-symmetric maps $\theta_{3s}^{\mathrm{new}}$ and $b_3^{\mathrm{new}}$; for the non-totally-symmetric maps $m_3$, $m_{3h}$, and $\theta_{3h}^{\mathrm{new}}$, the independent verification (`.tmp/verify_PC-006932.md`) additionally checked all 7,176 distinct ordered triples for $m_3$ and all 3,730 hook-ordered triples for $(m_{3h}, \theta_{3h}^{\mathrm{new}})$ across the same 1,340 sectors, with 0 failures. Outputs are recorded in [`verification_results.json`](file://verification_results.json) and [`extras_results.json`](file://extras_results.json).

---

## 4. Induced Quotient Maps on $\mathcal{K}^3$ and Comparison with Prior Literature

The complete list of nonzero weight-2 quotient maps on $\mathcal{K}^3 = (\Omega^0\oplus\Omega^1)^3$ (from `verification_results.json`, with $A_i = u_i\cdot C$, $E^*_i = c\,u_i\cdot C$, $E_i = \mathcal{M} E_i$, $N_i = c\mathcal{M} N_i$, $\partial_i \leftrightarrow k_i$) is remarkably sparse—substantially simpler than [arXiv:2212.04513](https://arxiv.org/abs/2212.04513) Eqs. (A.9)–(A.11), where 6 extra $\theta_{3s}$ components involving $\lambda, \varphi, E, E^*, N$ appear:

1. **Symmetric Poisson homotopy $\theta_{3s}^{\mathrm{new}}|_{\mathcal{K}^3}$ — only 1 nonzero component:**
   $$\theta_{3s}^{\mathrm{new}}(A_1, A_2, A_3) = c\Bigl[-(k_1\!\cdot u_2)(u_1\!\cdot u_3)+(k_1\!\cdot u_3)(u_1\!\cdot u_2)+(k_2\!\cdot u_1)(u_2\!\cdot u_3)-(k_2\!\cdot u_3)(u_1\!\cdot u_2)-(k_3\!\cdot u_1)(u_2\!\cdot u_3)+(k_3\!\cdot u_2)(u_1\!\cdot u_3)\Bigr]$$
   $$= 6c\,A_{[1}^\mu (\partial_\mu A_2^\nu) A_{3]\nu} \in c\,\Omega^0,$$
   matching [arXiv:2212.04513](https://arxiv.org/abs/2212.04513) Eq. (A.10) (with standard normalized antisymmetrization $[123] = \frac{1}{6}\sum_{\sigma\in S_3}\mathrm{sgn}(\sigma)\,\sigma$, and similarly $-2\,A_{[1}^\mu A_{2]}\cdot A_3$ with $[12] = \frac{1}{2}((12)-(21))$ for $\theta_{3h}^{\mathrm{new}}(A_1,A_2|A_3)$ below). All components involving $\lambda, \varphi, E, E^*, N$ vanish.

2. **3-bracket $b_3^{\mathrm{new}}|_{\mathcal{K}^3}$ — only 2 nonzero components (up to permutation):**
   $$b_3^{\mathrm{new}}(A_1, A_2, A_3) = -6\,A_{[1}^\mu(\partial_\mu A_2^\nu)A_{3]\nu} \in \Omega^0, \qquad b_3^{\mathrm{new}}(A_1, A_2, E^*_3) = +6c\,A_{[1}^\mu(\partial_\mu A_2^\nu)E^*_{3]\nu} \in c\,\Omega^0.$$

3. **Hook Poisson homotopy $\theta_{3h}^{\mathrm{new}}|_{\mathcal{K}^3}$ — 7 nonzero components (up to symmetry in first two slots):**
   - $\theta_{3h}^{\mathrm{new}}(A_1, A_2 | A_3) = -(u_2\cdot u_3)(u_1\cdot C) + (u_1\cdot u_3)(u_2\cdot C)$ (matches [arXiv:2212.04513](https://arxiv.org/abs/2212.04513) Eq. (A.10)),
   - $\theta_{3h}^{\mathrm{new}}(A_1, A_2 | E^*_3) = -c\bigl((u_2\cdot u_3)(u_1\cdot C) - (u_1\cdot u_3)(u_2\cdot C)\bigr)$,
   - $\theta_{3h}^{\mathrm{new}}(A_1, E^*_2 | A_3) = +c\bigl((u_2\cdot u_3)(u_1\cdot C) - (u_1\cdot u_3)(u_2\cdot C)\bigr)$,
   - $\theta_{3h}^{\mathrm{new}}(A_1, E_2 | A_3) = -(u_1\cdot u_3)\,\mathcal{M}$,
   - $\theta_{3h}^{\mathrm{new}}(A_1, E_2 | E^*_3) = +(u_1\cdot u_3)\,c\,\mathcal{M}$,
   - $\theta_{3h}^{\mathrm{new}}(A_1, N_2 | A_3) = +(u_1\cdot u_3)\,c\,\mathcal{M}$,
   - $\theta_{3h}^{\mathrm{new}}(E_1, E^*_2 | A_3) = -(u_2\cdot u_3)\,c\,\mathcal{M}$.

4. **4-gluon numerators, Jacobi identity, and Ward identity ([arXiv:2601.02478](https://arxiv.org/abs/2601.02478) Eqs. (28)–(33)):**
   With our sign conventions ($[Q,m_3] = +m_2(m_2\otimes 1 - 1\otimes m_2)$, $b_2(A_1,A_2) = V_3^\mu C_\mu$, $b(m_3(A_1,A_2,A_3)) = -V_4^\mu C_\mu$), the three-particle Berends–Giele current is
   $$\mathcal{A}_{123} = \frac{b}{s_{123}}\!\left(\frac{m_2(b m_2(A_1,A_2), A_3)}{s_{12}} + \frac{m_2(A_1, b m_2(A_2,A_3))}{s_{23}} - m_3(A_1,A_2,A_3)\right) = \frac{1}{s_{123}}\!\left(\frac{N_{123}}{s_{12}} - \frac{N_{231}}{s_{23}}\right),$$
   with $N_{ijk} := b_2(b_2(A_i,A_j),A_k) + s_{ij}\,\theta_{3h}^{\mathrm{new}}(A_i,A_j|A_k)$ (opposite relative signs on $m_3$ and $s_{ij}\theta_{3h}$ compared with Eqs. (28), (31) of [arXiv:2601.02478](https://arxiv.org/abs/2601.02478)). For massless $k_1^2=k_2^2=k_3^2=0$, $N_{123}+N_{213}=0$ and
   $$N_{123} + N_{231} + N_{312} = -d\bigl(b_3^{\mathrm{new}}(A_1,A_2,A_3)\bigr) = -\partial b_3^{\mathrm{new}}(A_1,A_2,A_3) + c\,s_{123}\,b_3^{\mathrm{new}}(A_1,A_2,A_3),$$
   which reduces to $-\partial b_3^{\mathrm{new}}$ on-shell ($s_{123}=0$) and in the vector $C^\mu$-slot even off-shell. Shifting $\hat{N}_{123} = N_{123} + \frac{1}{3} d(b_3^{\mathrm{new}}(A_1,A_2,A_3))$ gives exact $\hat{N}_{123}+\hat{N}_{231}+\hat{N}_{312}=0$ even with leg 4 off-shell, changing $\mathcal{A}_{123}$ only by the pure-gauge term $\frac{s_{23}-s_{12}}{3 s_{12}s_{23}} d(b_3^{\mathrm{new}})$ (verified $d(b_3^{\mathrm{new}})\cdot u_4 = 0$ for transverse $u_4\cdot k_4=0$). The on-shell 4-gluon Ward identity ($u_1 \to k_1$) vanishes identically (`0`).

5. **Minor discrepancies noticed in cited papers (documented for reproducibility):**
   - **[arXiv:2601.02478](https://arxiv.org/abs/2601.02478) Eq. (23) sign convention note:** Our engine produces $m_2(A, E^*) = +(u_1\cdot u_2)\,c\mathcal{M}$ (self-consistent throughout our identities), whereas Eq. (23) prints $-A^\mu E_\mu$, reflecting a sign convention difference between $E^*_\mu$ in $c C^\mu E^*_\mu$ and $E_\mu$.
   - **[arXiv:2601.02478](https://arxiv.org/abs/2601.02478) prose after Eq. (25):** Eqs. (21) and (24) actually yield a nonzero component $m_3(A_1,A_2,E) = (u_1\cdot u_2)\,c\mathcal{M}$ (plus $m_3(A_1,E,A_2)=2(u_1\cdot u_2)\,c\mathcal{M}$, $m_3(E,A_1,A_2)=(u_1\cdot u_2)\,c\mathcal{M}$) in the Noether slot $c\mathcal{M}$ ($G=3, N=1$), passing the $C_\infty$ identity $[Q,m_3] = \mathrm{assoc}(m_2)$ and producing $\theta_{3h}^{\mathrm{new}}(A_1,E_2|A_3) = -(u_1\cdot u_3)\mathcal{M}$. This does not enter the Yang–Mills action on $(A,\varphi)$ or the 4-gluon amplitude.
   - **[arXiv:2512.12948](https://arxiv.org/abs/2512.12948) §§2.5.2 and 2.6 ($n_3^1$ sign):** Eq. (7) of [arXiv:2512.12948](https://arxiv.org/abs/2512.12948) evaluates at $(t,k,p_1)=(1,1,3)$ to $-\sum_{j=1}^2 (-1)^{j-1} m^0_{j,3-j} = -m^0_{1,2} + m^0_{2,1}$, which matches our verified identity (I5) ($[b, m_3] + \theta_{3h}(1,2|3) - (-1)^{g_1(g_2+g_3)}\theta_{3h}(2,3|1) = 0$ with $m^0_{2,1} = \theta_{3h}(1,2|3)$ and $m^0_{1,2} = \theta_{3h}(2,3|1)$). The expanded displays in §§2.5.2 and 2.6 print $-m^0_{1,2} - m^0_{2,1}$ instead.

---

## 5. Reproduction Command and Files

Single-core reproduction (<1 GB RAM, ~5.5–6.5 min total):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006932/verify_2601.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006932/solve_full_sigma3.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006932/full_verification.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006932/verify_extras.py
```

Directory contents of `submission/PC-006932/`:
- [`superform_engine.py`](file://superform_engine.py) — Exact symbolic graded algebra engine for $\Omega^\bullet(\mathbb{R}^{D|1})$.
- [`bv_quartic.py`](file://bv_quartic.py) — Clean side-effect-free definitions of $\sigma_3$, $\tau_3$, $\theta_3^{\mathrm{new}}$, $\theta_{3s}^{\mathrm{new}}$, $\theta_{3h}^{\mathrm{new}}$, $b_3^{\mathrm{new}}$, $k_3$, $\mathrm{Jac}_{b_2}$.
- [`verify_2601.py`](file://verify_2601.py) — Verification of [arXiv:2601.02478](https://arxiv.org/abs/2601.02478) linear, strict $\mathrm{BV}^\square$, $m_2$, $b_2$, and $m_3$ layers.
- [`solve_full_sigma3.py`](file://solve_full_sigma3.py) — Derivation and uniqueness proof of $\sigma_3$ in the 13-element graph-contraction basis.
- [`full_verification.py`](file://full_verification.py) — Exhaustive quartic ideal verification ($p_{\mathrm{sum}}=0,1$ all $N_{\mathrm{sum}}\le 6$; $p_{\mathrm{sum}}\ge 2$, $N_{\mathrm{sum}}\le 5$), $N_{\mathrm{sum}}=7$ boundary checks, symmetries, identities (I1)–(I5), quotient tables, and Eq. (33) numerators.
- [`verify_extras.py`](file://verify_extras.py) — Unshifted failure list, $m_2/b_2$ all $N_1+N_2\le 4$, $p_{\mathrm{sum}}\ge 2$ all $N_{\mathrm{sum}}=6$, $m_4=0$ checks, 4-gluon Ward identity, $C_\infty$ shuffles, graded Jacobi for $\sigma_3$, and high-$N$ witnesses.
- [`verification_results.json`](file://verification_results.json), [`extras_results.json`](file://extras_results.json) — Machine-readable outputs of both verification suites.

---

## 6. Closest Prior Results, Searches Performed, Weakest Step, and Still Open

- **Closest prior results (all opened and read directly):**
  - R. Bonezzi, C. Chiaffrino, O. Hohm, M. F. Kallimani, *Color-kinematics duality from an algebra of superforms*, [arXiv:2601.02478](https://arxiv.org/abs/2601.02478) (2026; *Phys. Rev. D* **114**, L021902): poses the problem and constructs the $C_\infty$ layer ($f_2, m_2, b_2, m_3$).
  - R. Bonezzi, C. Chiaffrino, O. Hohm, M. F. Kallimani, *Off-shell color-kinematics duality for self-dual Yang-Mills theory*, [arXiv:2612.06426](https://arxiv.org/abs/2612.06426) (Dec 3, 2026): solves the all-orders $\mathrm{BV}_\infty^\square$ superform/form quotient for **self-dual** YM on $M_4$ (where $m_3 = 0$) and introduces the curved coderivation formalism (§4.2); explicitly leaves full YM open (§5).
  - A. M. Medina-Mardones, B. Vallette, *Operadic Calculus for Higher Colour-Kinematics Duality*, [arXiv:2512.12948](https://arxiv.org/abs/2512.12948) (Dec 15, 2025): operadic $\mathrm{cBV}_\infty$ generators and weight-filtered obstructions (§2.3–2.6).
  - R. Bonezzi, C. Chiaffrino, F. Díaz-Jaramillo, O. Hohm, *Gauge invariant double copy of Yang-Mills theory: the quartic theory*, [arXiv:2212.04513](https://arxiv.org/abs/2212.04513) (v2, Jul 2023): constructs a quartic $\mathrm{BV}_\infty^\square$ algebra directly on $\mathcal{K}$ (App. A Eqs. (A.9)–(A.11)), **not** as a quotient of $\Omega^\bullet(\mathbb{R}^{D|1})$.
  - Also inspected in triage: [arXiv:2608.15393](https://arxiv.org/abs/2608.15393) (different subquotient, first-order YM; noted in `problems.json`), [arXiv:2612.22944](https://arxiv.org/abs/2612.22944) (cubic Lagrangians for BCJ numerators, different construction), and [arXiv:2612.28449](https://arxiv.org/abs/2612.28449) (Casale dissertation, restates full YM $\mathrm{BV}_\infty^\square$ quotient as open).
- **Searches performed:** arXiv API queries (`all:superform AND all:"Yang-Mills"`, `au:Bonezzi AND (all:BV OR all:superform OR all:kinematic)`, `all:"BV" AND all:"color-kinematics"`) and web searches for Bonezzi/Chiaffrino/Hohm/BV/superforms through 2026-12-25.
- **Weakest step:** The shift $(\sigma_3, \tau_3)$ is proven to satisfy all quartic (arity-3) $\mathrm{BV}_\infty^\square$ identities, the linearized curved-MC gauge transformation $\delta\mathbf{M} = (u\,d_\alpha - h_\square + \mathrm{ad}_{\mathbf{d}+u\mathbf{b}})\bm{\Lambda}_3$, and the weight-$\le 2$ $\mathrm{cBV}_\infty$ $\infty$-isotopy conditions of [arXiv:2512.12948](https://arxiv.org/abs/2512.12948), **without** lifting to a full nonlinear coalgebra conjugation at arity $\ge 4$: $\bm{\sigma}_3$ has depth $-1$ at $u^0$ and satisfies $[\bm{\sigma}_3, \mathbf{M}_2] \neq 0$ at arity 4 (depth $-2$), and $m_3 \neq 0$ prevents directly importing the associative curvature proof of [arXiv:2612.06426](https://arxiv.org/abs/2612.06426) Eqs. (4.30)–(4.51). We likewise have not computed the weight-3 $\mathrm{cBV}_\infty$ obstruction maps $n^0_{2,2}, n^0_{1,3}, n^0_{1,1,2}, n^0_{1,1,1,1}$ of [arXiv:2512.12948](https://arxiv.org/abs/2512.12948) §2.5.2.
- **Still open:**
  1. Constructing the arity-4 (quintic / 5-point) and higher-arity $\mathrm{BV}_\infty^\square$ isomorphism $\bm{\Phi}_{\mathrm{tot}}(u)$ on $\Omega^\bullet(\mathbb{R}^{D|1})$—including computing the induced weight-3 maps ($\theta_4, b_4, \theta_{3,2}, \dots$), checking whether $\sigma_3$ induces new arity-4 failures of $\mathcal{I}$ to be an ideal, and establishing a general inductive mechanism (analogous to [arXiv:2612.06426](https://arxiv.org/abs/2612.06426) §4.3) for non-associative $m_3 \neq 0$ algebras.
  2. Proving all-orders vanishing of depth-$\le -1$ curvature $Q^2(u)\rvert_{t\le -1} = 0$ (and verifying the exact all-arity $\mathrm{cBV}_\infty$ obstruction tower $n^t_{p_1,\dots,p_k}=0$) when $f_2$ and $\sigma_3$ act together on $\Omega^\bullet(\mathbb{R}^{D|1})$.
  3. Computing the explicit quartic-order double-copy check / $\mathrm{DFT}$ comparison using the simpler quotient map $\theta_{3s}^{\mathrm{new}}$ (only 1 nonzero component on $\mathcal{K}^3$) and checking whether `sigma_3` can be derived systematically from an operadic transfer / minimal-model formula in [arXiv:2512.12948](https://arxiv.org/abs/2512.12948).
