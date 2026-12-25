# Finiteness of Drilled (Pseudo-)Anosov Flows on Finite-Volume Cusped Hyperbolic 3-Manifolds (PC-013033)

## Summary of Results

Let $N$ be a finite-volume complete hyperbolic 3-manifold whose ends are finitely many torus cusps (i.e., $N \cong \operatorname{int}(M^\circ)$ for a compact connected 3-manifold $M^\circ$ with boundary $\partial M^\circ = T_1 \sqcup \dots \sqcup T_k$, a disjoint union of $k \ge 0$ tori; $N$ may be orientable or non-orientable). We work under the drilled-orbit / Fried-surgery convention: a *(pseudo-)Anosov flow on $N$* is the restriction to $N \cong M^\circ(r) \setminus C_r$ of a (topological or smooth) pseudo-Anosov flow $\psi$ on a closed Dehn filling $M^\circ(r)$ of $M^\circ$ for which the cores $C_r = c_1 \sqcup \dots \sqcup c_k$ of the filling solid tori are closed orbits (regular or singular, i.e., $p_i \ge 2$ prongs), identified up to Fried surgery on $C_r$. (Arbitrary perfect fits relative to the cusps are allowed.) Two such flows on $N$ are *orbit equivalent* (resp. *isotopically orbit equivalent*) if there is a homeomorphism of $N$ (resp. isotopic to $\operatorname{id}_N$) sending oriented orbits of one onto oriented orbits of the other.

Our main result reduces the cusped problem completely to the closed hyperbolic theorem of Gabai–Li (arXiv:2610.24190v1, Theorem 1.1) via simultaneous Dehn–Fried surgery (Iakovoglou, arXiv:2410.21470v2, Theorem 1.1) and a hyperbolic slope-avoidance lemma extending Lemma 5.3 of Barthelmé–Tsang–Zung (arXiv:2607.10398v2).

**Theorem 1 (Main Theorem).** *Assuming Theorem 1.1 of Gabai–Li (arXiv:2610.24190v1), every finite-volume cusped hyperbolic 3-manifold $N$ with torus cusps (orientable or non-orientable) carries only finitely many pseudo-Anosov flows in the drilled-orbit sense, up to oriented orbit equivalence — and in fact up to isotopy orbit equivalence (automatically orientation-preserving when $N$ is orientable).*

*(Note: When $k = 0$, $N$ is closed hyperbolic and Theorem 1 is Gabai–Li's Theorem 1.1 directly, plus finiteness of $\operatorname{Mod}(N) \cong \operatorname{Isom}(N)$ for isotopy orbit equivalence. Below we treat $k \ge 1$.)*

The exact same reduction yields two companion results that do **not** require Gabai–Li's theorem:

**Corollary 2 (Independent proof for Anosov flows and atoroidal singular-orbit complements).** *Assuming Theorem 1.4 of Bowden–Colin (arXiv:2609.03700v2), any orientable finite-volume cusped hyperbolic 3-manifold $N$ with torus cusps carries only finitely many drilled pseudo-Anosov flows $\phi$ such that $N \setminus \operatorname{sing}(\phi)$ is atoroidal — in particular, only finitely many drilled Anosov flows (allowing arbitrary perfect fits relative to the cusps) — up to oriented (isotopy) orbit equivalence. (Here $\operatorname{sing}(\phi) \subset N$ denotes the union of singular orbits of $\phi$ in the interior $N$.)*

**Corollary 3 (Finiteness of cusp degeneracy multicurves and prong bounds).** *Assuming only Theorems A and B of Li (arXiv:2608.11377v1), as $\phi$ ranges over all drilled pseudo-Anosov flows on a finite-volume cusped hyperbolic 3-manifold $N$ with torus cusps (orientable or non-orientable), only finitely many isotopy classes of degeneracy multicurves $d_i$ (recording both slope and multiplicity $g_i$) occur on each boundary torus $T_i$, and the prong counts of all interior singular orbits of $\phi$ are uniformly bounded. In particular, there exists a single tuple of slopes $s = (s_1, \dots, s_k)$ such that $M^\circ(s)$ is closed hyperbolic and every drilled pseudo-Anosov flow on $N$ simultaneously extends via Dehn–Fried surgery to a pseudo-Anosov flow on $M^\circ(s)$ with the cores of the filling solid tori as singular orbits.*

*(Remark on the proof strategy: The entry point suggests adapting Gabai–Li's branched-surface / normal-surface argument to cusped manifolds. We found a strictly stronger and much simpler route: instead of modifying Gabai–Li's internal branched-surface machinery, we apply Dehn–Fried surgery to fill all sequences of drilled flows into a **single** closed hyperbolic Dehn filling $M^\circ(s)$ with all filled cores becoming singular orbits of $\ge 3$ prongs, and then apply Gabai–Li Theorem 1.1 directly on $M^\circ(s)$.)*

---

## 1. Preliminaries and Exact Conventions

Fix a compact connected 3-manifold $M^\circ$ with torus boundary components $\partial M^\circ = T_1 \sqcup \dots \sqcup T_k$ ($k \ge 1$) and a fixed homeomorphism $f_0 : N \xrightarrow{\sim} \operatorname{int}(M^\circ)$. For each $i \in \{1, \dots, k\}$, fix a basis $(\mu_i, \lambda_i)$ of $H_1(T_i; \mathbb{Z}) \cong \mathbb{Z}^2$. For any two vectors $u = (u_1, u_2)$ and $v = (v_1, v_2)$ in $H_1(T_i; \mathbb{Z}) \cong \mathbb{Z}^2$, write
$$
\Delta(u, v) := |u_1 v_2 - u_2 v_1|,
$$
which equals the geometric intersection number between the corresponding simple closed curves when $u, v$ are primitive, and equals $g \cdot \Delta(u, v_0)$ when $v = g v_0$ is a multicurve of $g \ge 1$ parallel copies of a primitive curve $v_0$. A *slope* on $T_i$ is an unoriented isotopy class of essential simple closed curves on $T_i$, i.e., a primitive element of $H_1(T_i; \mathbb{Z})$ up to sign.

For a tuple of slopes $r = (r_1, \dots, r_k)$, let $M^\circ(r) = M^\circ \cup_{\varphi_r} (V_1 \sqcup \dots \sqcup V_k)$ denote the closed 3-manifold obtained by gluing solid tori $V_i \cong D^2 \times S^1$ so that the meridian $\partial D^2 \times \{*\}$ maps to slope $r_i$ on $T_i$ (using orientation-reversing gluing maps when $M^\circ$ is orientable, so $M^\circ(r)$ is orientable). Up to homeomorphism preserving $M^\circ$ (outside a collar of $\partial M^\circ$) and carrying cores to cores, $M^\circ(r)$ depends only on the unoriented slopes $r_1, \dots, r_k$: any self-homeomorphism of $\partial(D^2 \times S^1)$ preserving the unoriented meridian slope extends across $D^2 \times S^1$ preserving the core $\{0\} \times S^1$ setwise (explicitly, $(z, e^{i\theta}) \mapsto (z e^{im\theta}, e^{i\theta})$ or $(\bar{z} e^{im\theta}, e^{-i\theta})$ up to isotopy).

Write $C_r = c_1 \sqcup \dots \sqcup c_k$ for the cores of $V_1, \dots, V_k$. Note that $M^\circ(r) \setminus C_r$ is canonically homeomorphic to $\operatorname{int}(M^\circ)$ (agreeing with the identity on $M^\circ$ outside a collar of $\partial M^\circ$).

If a drilled pseudo-Anosov flow $\phi$ on $N$ is realized as $f^*(\psi|_{M^\circ(r) \setminus C_r})$ for some homeomorphism $f : N \xrightarrow{\sim} M^\circ(r) \setminus C_r$, then $f^{-1} \circ f_0$ (using the canonical identification $M^\circ(r) \setminus C_r \cong \operatorname{int}(M^\circ)$) is a self-homeomorphism of $N$ carrying oriented orbits of $f_0^*(\psi|_{M^\circ(r) \setminus C_r})$ to oriented orbits of $\phi$. Thus, replacing each flow by an orbit-equivalent representative on $N$, we may assume every representative $\phi_n$ equals $f_0^*(\psi_n|_{M_n \setminus C_n})$ for a tuple of slopes $r_n = (r_{n,1}, \dots, r_{n,k})$, the closed manifold $M_n := M^\circ(r_n)$, and a topological (in particular, any smooth) pseudo-Anosov flow $\psi_n$ on $M_n$ having $C_n = c_{n,1} \sqcup \dots \sqcup c_{n,k}$ as closed orbits (regular or singular).

Recall from Iakovoglou (arXiv:2410.21470v2, Theorems 2.5 and 2.6, citing Inaba–Matsumoto–Oka) that on a closed 3-manifold (orientable or non-orientable), a continuous nonsingular flow is a *topological pseudo-Anosov flow* (Definition 2.4 of arXiv:2410.21470v2) if and only if it is *expansive*. Every smooth pseudo-Anosov flow is a topological pseudo-Anosov flow (hence expansive).

---

## 2. Quantitative Hyperbolic Slope-Avoidance Lemma

**Lemma 1.** *Let $M^\circ$ be a compact connected 3-manifold with torus boundary components $T_1, \dots, T_k$ ($k \ge 1$) such that $\operatorname{int}(M^\circ)$ admits a finite-volume complete hyperbolic metric. For each $i \in \{1, \dots, k\}$, let $E_i$ be any finite set of slopes on $T_i$, and pick integers $m_i, q_i$ with $3 \nmid q_i$ such that the three primitive slopes*
$$
S_i := \{(1, m_i),\; (1, m_i + 5),\; (3, q_i)\}
$$
*are disjoint from $E_i$ (such $m_i, q_i$ exist because $E_i$ is finite and the slopes $(1, m)$ and $(3, q)$ with $3 \nmid q$ are pairwise distinct). Set $M_i := |m_i| + 6$. Then for every nonzero vector $v = (a, b) \in \mathbb{Z}^2$,*
$$
\max_{s \in S_i} \Delta(s, v) \;\ge\; \max\!\left(3,\; \frac{5}{2 M_i}\,\|v\|_\infty\right),
$$
*where $\|v\|_\infty = \max(|a|, |b|)$. Consequently, given any infinite sequence of tuples of nonzero vectors $d_n = (d_{n,1}, \dots, d_{n,k})$ with $d_{n,i} \in H_1(T_i; \mathbb{Z}) \setminus \{0\}$, there exist a tuple $s = (s_1, \dots, s_k) \in S_1 \times \dots \times S_k$ (so $s_i \notin E_i$ for all $i$) and an infinite subsequence $\{n_j\}_{j=1}^\infty$ such that for all $j \ge 1$ and all $i \in \{1, \dots, k\}$,*
$$
\Delta(s_i, d_{n_j, i}) = \max_{t \in S_i} \Delta(t, d_{n_j, i}) \;\ge\; \max\!\left(3,\; \frac{5}{2 M_i}\,\|d_{n_j, i}\|_\infty\right).
$$
*In particular, if $d_{n,i} = g_{n,i} \delta_{n,i}$ with $g_{n,i} \ge 1$ and $\delta_{n,i}$ primitive, then also $\Delta(s_i, \delta_{n_j, i}) \ge 3$ for all $j$ and $i$.*

**Proof.** Fix $i$ and write $m = m_i$, $q = q_i$, $M = M_i = |m| + 6 \ge 6$. Each element of $S_i$ is primitive since $\gcd(1, m) = \gcd(1, m+5) = \gcd(3, q) = 1$. Let $v = (a, b) \in \mathbb{Z}^2 \setminus \{(0,0)\}$ and let $D := \max_{s \in S_i} \Delta(s, v) \in \mathbb{Z}_{\ge 0}$.
- *Case 1: $a = 0$.* Then $|b| = \|v\|_\infty \ge 1$, so $D \ge \Delta((3, q), (0, b)) = 3|b| \ge 3$, and $3|b| \ge \frac{5}{2M}|b|$ since $M \ge 6$.
- *Case 2: $|a| \ge 1$ and $|b| \le M|a|$.* Then $\|v\|_\infty \le M|a|$. By the triangle inequality,
  $$
  \Delta((1, m), v) + \Delta((1, m+5), v) = |b - ma| + |b - (m+5)a| \ge |(b - ma) - (b - (m+5)a)| = 5|a|.
  $$
  Hence $D \ge \frac{5}{2}|a| \ge \frac{5}{2M}\|v\|_\infty$. Since $|a| \ge 1$ and $D \in \mathbb{Z}$, we also have $D \ge \lceil 5/2 \rceil = 3$.
- *Case 3: $|a| \ge 1$ and $|b| > M|a| = (|m| + 6)|a|$.* Then $\|v\|_\infty = |b|$ and
  $$
  D \ge \Delta((1, m), v) = |b - ma| \ge |b| - |m||a| > 6|a| \ge 6 > 3.
  $$
  Moreover, $|a| < |b|/M$, so $|b| - |m||a| > (1 - |m|/M)|b| = \frac{6}{M}|b| > \frac{5}{2M}\|v\|_\infty$.

For the sequence statement, for each $n$ choose $s^{(n)} \in S_1 \times \dots \times S_k$ maximizing $\Delta(\cdot, d_{n,i})$ in each coordinate $i$. Since $S_1 \times \dots \times S_k$ is finite (cardinality $3^k$), the pigeonhole principle yields a single tuple $s$ occurring for infinitely many indices $n_j$. Finally, if $d_{n_j, i} = g_{n_j, i} \delta_{n_j, i}$ with $g_{n_j, i} \ge 1$, then $\Delta(t, d_{n_j, i}) = g_{n_j, i} \Delta(t, \delta_{n_j, i})$, so $s_i$ also maximizes $\Delta(\cdot, \delta_{n_j, i})$ over $S_i$, giving $\Delta(s_i, \delta_{n_j, i}) \ge 3$ by applying the inequality to the primitive vector $\delta_{n_j, i}$. $\square$

*(This strengthens Lemma 5.3 of Barthelmé–Tsang–Zung, arXiv:2607.10398v2, by simultaneously avoiding the finite exceptional sets $E_i$ and giving linear growth in $\|d_{n,i}\|_\infty$.)*

**Hyperbolic choice of $E_i$.**
- If $N$ is *orientable*, Thurston's hyperbolic Dehn surgery theorem (Thurston, *Geometry and Topology of Three-Manifolds*, Ch. 5) gives finite sets $E_i$ of slopes on $T_i$ such that whenever $s_i \notin E_i$ for all $i = 1, \dots, k$, the filled manifold $M^\circ(s)$ is a closed orientable hyperbolic 3-manifold. (Equivalently, using only the single-cusp theorem inductively, at step $i$ choose $S_i$ disjoint from the finite union of exceptional sets on $T_i$ over all $3^{i-1}$ partially filled $(k-i+1)$-cusped hyperbolic manifolds $M^\circ(s_1, \dots, s_{i-1})$ with $(s_1, \dots, s_{i-1}) \in S_1 \times \dots \times S_{i-1}$; then every tuple in $S_1 \times \dots \times S_k$ yields a closed orientable hyperbolic manifold.)
- If $N$ is *non-orientable* (with all cusps being tori), let $p : \widehat{M^\circ} \to M^\circ$ be the orientation double cover with free orientation-reversing deck involution $\tau$. Since each $T_i$ is orientable, the orientation character $w_1(M^\circ)$ vanishes on $\pi_1(T_i)$, so $p^{-1}(T_i)$ is a trivial double cover $T_i^+ \sqcup T_i^-$ consisting of two disjoint tori each mapped homeomorphically onto $T_i$ by $p$ and exchanged by $\tau$. Applying Thurston's theorem to the orientable $2k$-cusped hyperbolic manifold $\operatorname{int}(\widehat{M^\circ})$ yields finite excluded sets $E_i^\pm$ on $T_i^\pm$. Setting $E_i := p(E_i^+) \cup p(E_i^-)$ (finite on $T_i$), any tuple $s = (s_1, \dots, s_k)$ with $s_i \notin E_i$ lifts to $\widehat{s}$ avoiding all $E_i^\pm$, so $\widehat{M} := \widehat{M^\circ}(\widehat{s})$ is a closed orientable hyperbolic 3-manifold. Explicitly, fix a model oriented solid torus $W = D^2 \times S^1$ with orientation-reversing involution $\rho(z, e^{i\theta}) = (\bar{z}, e^{i\theta})$. For each $i$, pick an orientation-reversing gluing map $\varphi_i^+ : \partial W_i^+ \to T_i^+$ sending $\partial D^2 \times \{1\}$ to the lifted slope $s_i^+$, and set $\varphi_i^- := \tau \circ \varphi_i^+ \circ \rho|_{\partial W_i^+} : \partial W_i^- \to T_i^-$ (identifying $W_i^- = W_i^+ = W$). Then $\varphi_i^-$ is orientation-reversing (composition of three orientation-reversing maps) and sends the meridian slope to $s_i^-$, and $\tau$ extends across $W_i^+ \sqcup W_i^-$ as the fixed-point-free orientation-reversing involution exchanging $W_i^+$ and $W_i^-$ via $\rho$. The quotient $\widehat{M}/\langle \tau \rangle$ is homeomorphic to $M := M^\circ(s)$ (gluing a single solid torus along $p \circ \varphi_i^+$ with meridian slope $s_i$), which is therefore a closed non-orientable hyperbolic 3-manifold (its fundamental group is torsion-free and contains $\pi_1(\widehat{M})$ with index $2$, so $\tau$ is homotopic to an orientation-reversing isometry by Mostow rigidity and the quotient is hyperbolic).

---

## 3. Simultaneous Dehn–Fried Surgery into $M^\circ(s)$

**Lemma 2.** *Let $r = (r_1, \dots, r_k)$ be a tuple of slopes on $\partial M^\circ$, let $\psi$ be a topological pseudo-Anosov flow on $M_r := M^\circ(r)$ such that each core $c_i \subset V_i$ of the filling solid torus is a closed orbit of $\psi$ (regular or singular, with $p_i \ge 2$ prongs and rotation $k_i \in \{0, \dots, p_i - 1\}$). Let $g_i := \gcd(p_i, k_i) \ge 1$ and let $d_i = g_i \delta_i \in H_1(T_i; \mathbb{Z})$ (defined up to sign, with $\delta_i$ primitive) be the degeneracy multicurve of $\psi$ at $c_i$ transported to $T_i$ via the canonical isomorphism $H_1(\partial \nu(c_i); \mathbb{Z}) \xrightarrow{\sim} H_1(T_i; \mathbb{Z})$.*

*Suppose $s = (s_1, \dots, s_k)$ is a tuple of slopes satisfying $\Delta(s_i, \delta_i) \ge 3$ for every $i = 1, \dots, k$. Then there exists a topological pseudo-Anosov flow $\Psi$ on the closed manifold $M := M^\circ(s)$ such that:*
1. *Every core $\gamma_i$ ($i = 1, \dots, k$) of the filling solid torus $W_i \subset M^\circ(s)$ is a singular orbit of $\Psi$ with exactly $p'_i := g_i \Delta(s_i, \delta_i) = \Delta(s_i, d_i) \ge 3$ prongs.*
2. *Every other orbit of $\Psi$ keeps the same local model (in particular, the same prong count) as the corresponding orbit of $\psi$ in $M_r \setminus C_r$.*
3. *Under the canonical identifications $M_r \setminus C_r \cong \operatorname{int}(M^\circ) \cong M \setminus L_s$ (where $L_s := \gamma_1 \sqcup \dots \sqcup \gamma_k$), there is a homeomorphism $M_r \setminus C_r \to M \setminus L_s$ (isotopic to the identity on $\operatorname{int}(M^\circ)$) sending oriented orbits of $\psi|_{M_r \setminus C_r}$ onto oriented orbits of $\Psi|_{M \setminus L_s}$.*

**Proof.** Note first that since each $T_i$ is a torus, $V_i$ is a solid torus even when $M_r$ is non-orientable. Therefore, each $c_i$ has solid-torus tubular neighborhoods, matching the hypothesis of Iakovoglou (arXiv:2410.21470v2, Section 3.2 and Remark 3.9).

By Proposition 2.9 of arXiv:2410.21470v2, each $c_i$ admits a solid-torus neighborhood $U_i$ with a foliation-preserving orbit equivalence $H_i : U_i \to V_{p_i, k_i}$ to a neighborhood of the core $\gamma_{p_i, k_i}$ in the local model $(N_{p_i, k_i}, \Phi_{p_i, k_i})$ with $p_i \ge 2$ and $k_i \in \{0, \dots, p_i - 1\}$. Shrinking $U_i$ (by replacing $V_{p_i, k_i}$ with a smaller concentric closed solid torus inside $\operatorname{int}(V_{p_i, k_i})$ whose preimage lies in $\operatorname{int}(V_i)$), we obtain pairwise disjoint closed solid tori $U_i \subset \operatorname{int}(V_i)$ with locally flat (bicollared) boundary tori $\partial U_i$.

*Product collar check:* In $V_i \setminus c_i \cong T_i \times (0, 1]$, the torus $\partial U_i$ separates $c_i$ from $\partial V_i = T_i$, so $[\partial U_i] = \pm [T_i] \neq 0$ in $H_2(V_i \setminus c_i; \mathbb{Z}) \cong \mathbb{Z}$. Since $V_i \setminus c_i$ is irreducible, $\partial U_i$ cannot compress in $V_i \setminus c_i$ (compressing would yield a 2-sphere homologous to $\pm [T_i]$, contradicting irreducibility). By Moise's theorem (unique PL structure and PL-isotopy of locally flat surfaces in dimension 3) and Waldhausen's theorem on incompressible surfaces in $T^2 \times I$, $\partial U_i$ is parallel to $T_i$, so $V_i \setminus \operatorname{int}(U_i) \cong T_i \times [0, 1]$. The inclusion maps yield canonical isomorphisms
$$
H_1(T_i; \mathbb{Z}) \xrightarrow{\;\sim\;} H_1(V_i \setminus c_i; \mathbb{Z}) \xleftarrow{\;\sim\;} H_1(U_i \setminus c_i; \mathbb{Z}) \xleftarrow{\;\sim\;} H_1(\partial U_i^*; \mathbb{Z}),
$$
where $\partial U_i^*$ is the boundary torus created by blowing up $c_i$ inside $U_i$ (as in Section 3.1–3.2 of arXiv:2410.21470v2, the blow-down map $\Pi_i^*$ restricts to a homeomorphism from a collar $\partial U_i^* \times (0, 1]$ onto $U_i \setminus c_i$).

By Remark 3.3(2) of arXiv:2410.21470v2, on $\partial U_i^*$ the blown-up stable foliation $(\mathcal{F}^s)^*$ meets $\partial U_i^*$ in exactly $g_i = \gcd(p_i, k_i)$ parallel closed orbits of the blown-up flow, all of the same primitive slope $\sigma_{0,i} = \pm \delta_i$ (transported via the canonical isomorphism above), alternating with $g_i$ unstable closed orbits of the same slope $\delta_i$. (When $p_i = 2$ and $k_i = 0$ — an orientable regular orbit — $g_i = \gcd(2, 0) = 2$; when $p_i = 2$ and $k_i = 1$ — a Möbius regular orbit — $g_i = \gcd(2, 1) = 1$. In all cases $g_i \ge 1$.)

We now perform Dehn–Fried surgery inductively for $i = 1, \dots, k$. Set $(M^{(0)}, \Psi^{(0)}) := (M_r, \psi)$. At step $i$:
- Because steps $1, \dots, i-1$ were supported strictly inside $U_1, \dots, U_{i-1}$ (which are pairwise disjoint from $U_i$), the flow $\Psi^{(i-1)}$ and its stable/unstable foliations coincide identically with $\psi$ on $U_i$.
- By assumption $\Delta(s_i, \delta_i) \ge 3 > 0$, so the primitive class $\sigma_i$ on $\partial U_i^*$ corresponding to $s_i$ satisfies $\sigma_i \neq \pm \sigma_{0,i}$.
- By Lemma 3.6 and Definition 3.8 of arXiv:2410.21470v2, after reparametrizing the blown-up flow near $\partial U_i^*$, there exists a good foliation $\mathcal{F}_{\sigma_i}$ on $\partial U_i^*$ whose leaves are parallel simple closed curves of slope $\sigma_i$. Collapsing each leaf of $\mathcal{F}_{\sigma_i}$ to a point yields a closed manifold $M^{(i)}$ and a flow $\Psi^{(i)}$ with a new closed orbit $\gamma'_i = \Pi_{F,i}(\partial U_i^*)$.
- By Proposition-Definition 3.11 and Remark 3.12 of arXiv:2410.21470v2, the geometric intersection number between a leaf of $\mathcal{F}_{\sigma_i}$ and a periodic orbit on $\partial U_i^*$ is $K_i = \Delta(s_i, \delta_i)$, so $\gamma'_i$ is a circle $p'_i$-prong singularity with
  $$
  p'_i = K_i \cdot g_i = \Delta(s_i, \delta_i) \cdot g_i = \Delta(s_i, d_i) \ge 3 \cdot 1 = 3.
  $$
  In particular, $\gamma'_i$ is not a 1-prong singularity (and is a genuine singular orbit, since $p'_i \ge 3$).
- All other orbits of $\Psi^{(i)}$ lie in $M^{(i)} \setminus \gamma'_i$, which is mapped to $M^{(i-1)} \setminus c_i$ by an oriented orbit equivalence preserving stable and unstable foliations (Remarks 3.4(2) and 3.10 of arXiv:2410.21470v2). Hence no 1-prong singularities exist anywhere in $M^{(i)}$, and the remaining orbits retain their exact local models.
- Since $\Psi^{(i-1)}$ is expansive (Theorem 2.6 of arXiv:2410.21470v2), Theorem 1.1 of arXiv:2410.21470v2 implies $\Psi^{(i)}$ is expansive, and hence a topological pseudo-Anosov flow by Theorem 2.5 of arXiv:2410.21470v2.

After step $k$, each $V_i \setminus \operatorname{int}(U_i)$ together with the collapsed collar $\Pi_{F,i}(\partial U_i^* \times [0, 1])$ forms a solid torus $W'_i$ attached to $M^\circ$ along $T_i$ with meridian slope $s_i$ and core $\gamma'_i$. Thus there is a homeomorphism $\beta : M^\circ(s) \xrightarrow{\sim} M^{(k)}$ that agrees with the identity on $M^\circ$ outside a collar of $\partial M^\circ$ and sends each filling solid torus $W_i$ onto $W'_i$ and its core $\gamma_i$ onto $\gamma'_i$. Pulling back $\Psi^{(k)}$ via $\beta$ defines $\Psi := \beta^*\Psi^{(k)}$ on $M = M^\circ(s)$ satisfying (1)–(3). (The composite orbit equivalence $M_r \setminus C_r \to M^{(k)} \setminus \{\gamma'_i\} \xrightarrow{\beta^{-1}} M \setminus L_s$ is the identity outside a collar of $\partial M^\circ$ and maps each punctured solid torus $V_i \setminus c_i$ homeomorphically onto the corresponding punctured collar, hence is isotopic to the identity on $\operatorname{int}(M^\circ)$.) $\square$

---

## 4. Invariance of Singular Orbits and Prong Counts Under Orbit Equivalence

**Lemma 3.** *Let $h : M \to M$ be an oriented orbit equivalence between two topological pseudo-Anosov flows $\Psi_1, \Psi_2$ on a closed 3-manifold $M$. Then $h$ maps $\operatorname{sing}(\Psi_1)$ bijectively onto $\operatorname{sing}(\Psi_2)$, preserving the prong count $p \ge 3$ of every singular orbit.*

**Proof.** This follows from two standard facts:
1. $h$ maps leaves of $\mathcal{F}^s_1$ onto leaves of $\mathcal{F}^s_2$ (and leaves of $\mathcal{F}^u_1$ onto leaves of $\mathcal{F}^u_2$). Indeed, for any topological pseudo-Anosov flow $\Psi$ on a compact metric space $(M, d)$, two points $x, y \in M$ lie in the same weak stable leaf $\mathcal{F}^s(x)$ if and only if there exists an increasing homeomorphism $\alpha : \mathbb{R} \to \mathbb{R}$ with $d(\Psi^t(x), \Psi^{\alpha(t)}(y)) \to 0$ as $t \to +\infty$ (see Barthelmé–Mann, arXiv:2509.15375, §1.1, where this characterization is noted to yield invariance of weak stable and unstable leaves under direction-preserving orbit equivalence). Since $h$ is uniformly continuous on the compact manifold $M$ and maps each oriented orbit onto an oriented orbit via an increasing time reparametrization $\tau_x : \mathbb{R} \to \mathbb{R}$ (with $\tau_x(t) \to +\infty$ as $t \to +\infty$ because $\Psi_1, \Psi_2$ are nonsingular on compact $M$), $h(\mathcal{F}^s_1(x)) = \mathcal{F}^s_2(h(x))$ for every $x \in M$.
2. For any point $x \in M$ on an orbit of prong count $p \ge 2$ ($p = 2$ for a regular point, $p \ge 3$ for a singular point), take a local product chart $U \cong D_p \times (-1, 1)$ around $x$ (from Definition 2.3 of arXiv:2410.21470v2). The local leaf space $D_p / \mathcal{F}^s_p$ has the property that every non-singleton connected subset contains an interval of cardinality $\mathfrak{c}$. Since a global leaf $L = \mathcal{F}^s_1(x)$ meets $U$ in at most countably many plaques (as $L$ is second-countable in its leaf topology), any continuous path in $L \cap U$ (even in the subspace topology of $M$) must remain in a single plaque. Hence the path-component $P_x^U$ of $x$ in $L \cap U$ is precisely the local plaque $(\mathcal{F}^s_p(0) \cap D_p) \times (-1, 1) \cong S_p \times (-1, 1)$, where $S_p$ is the cone on $p$ points. Since $P_x^U$ is contractible and $P_x^U \setminus \{x\}$ deformation retracts onto the suspension of $p$ points (a wedge of $p - 1$ circles), the local homology is
   $$
   H_2(P_x^U, P_x^U \setminus \{x\}; \mathbb{Z}) \cong \widetilde{H}_1(P_x^U \setminus \{x\}; \mathbb{Z}) \cong \mathbb{Z}^{p-1}.
   $$
   Since $h$ is a homeomorphism taking $\mathcal{F}^s_1(x)$ onto $\mathcal{F}^s_2(h(x))$, choose nested product charts $U' \subset h^{-1}(V)$ around $x$ and $V' \subset h(U')$ around $h(x)$, and then a smaller product chart $U'' \subset h^{-1}(V')$ around $x$. This gives inclusions
   $$
   P_x^{U''} \;\subset\; h^{-1}(P_{h(x)}^{V'}) \;\subset\; P_x^{U'} \;\subset\; h^{-1}(P_{h(x)}^V),
   $$
   where each inclusion $P_x^{U''} \hookrightarrow P_x^{U'}$ and $P_{h(x)}^{V'} \hookrightarrow P_{h(x)}^V$ is an inclusion of smaller cone-product neighborhoods $S_p \times (-\epsilon', \epsilon') \hookrightarrow S_p \times (-\epsilon, \epsilon)$ (inducing an isomorphism on $H_2(-, - \setminus \{x\})$ by excision, since the complements are open in the locally path-connected plaque topology). Therefore, the composition $\mathbb{Z}^{p-1} \to \mathbb{Z}^{q-1} \to \mathbb{Z}^{p-1}$ is an isomorphism, so $\mathbb{Z}^{p-1}$ is a direct summand of $\mathbb{Z}^{q-1}$ and hence $p \le q$; symmetrically, applying the same argument to $h^{-1}$ gives $q \le p$, so $p = q$. Thus $x \in \operatorname{sing}(\Psi_1)$ iff $h(x) \in \operatorname{sing}(\Psi_2)$, and prong counts are preserved. $\square$

---

## 5. Proof of Theorem 1 (Main Theorem)

Suppose for contradiction that $N$ carries an infinite sequence $\{\phi_n\}_{n=1}^\infty$ of pairwise non-orbit-equivalent drilled pseudo-Anosov flows (with respect to oriented orbit equivalence on $N$). As explained in Section 1, after replacing each $\phi_n$ by an orbit-equivalent flow on $N$, we have for each $n$:
- a tuple of slopes $r_n = (r_{n,1}, \dots, r_{n,k})$ on $\partial M^\circ = T_1 \sqcup \dots \sqcup T_k$,
- a topological (or smooth) pseudo-Anosov flow $\psi_n$ on $M_n := M^\circ(r_n)$ having the cores $C_n = c_{n,1} \sqcup \dots \sqcup c_{n,k}$ as closed orbits (with $p_{n,i} \ge 2$ prongs, rotation $k_{n,i}$, multiplicity $g_{n,i} = \gcd(p_{n,i}, k_{n,i}) \ge 1$, and degeneracy multicurve $d_{n,i} = g_{n,i} \delta_{n,i} \in H_1(T_i; \mathbb{Z}) \setminus \{0\}$),
- $\phi_n = f_0^*(\psi_n|_{M_n \setminus C_n})$ under the canonical identification $M_n \setminus C_n \cong \operatorname{int}(M^\circ)$.

**Step 1: Select a single closed hyperbolic filling $M = M^\circ(s)$.**
Let $E_1, \dots, E_k$ be the finite excluded slope sets from Section 2 (from Thurston's hyperbolic Dehn surgery theorem on $M^\circ$ if $N$ is orientable, or on the orientation double cover $\widehat{M^\circ}$ if $N$ is non-orientable). Apply Lemma 1 to the sequence $d_n = (d_{n,1}, \dots, d_{n,k})$ to obtain a tuple $s = (s_1, \dots, s_k)$ with $s_i \notin E_i$ and an infinite subsequence $\{n_j\}_{j=1}^\infty$ such that $\Delta(s_i, \delta_{n_j, i}) \ge 3$ for all $j \ge 1$ and all $i = 1, \dots, k$. Set $M := M^\circ(s)$ and let $L_s = \gamma_1 \sqcup \dots \sqcup \gamma_k \subset M$ be the cores of the filling solid tori. Then $M$ is a closed hyperbolic 3-manifold (and if $N$ is non-orientable, its orientation double cover $\widehat{M} = \widehat{M^\circ}(\widehat{s})$ is a closed orientable hyperbolic 3-manifold).

**Step 2: Fill every $\psi_{n_j}$ into $M$ via Dehn–Fried surgery.**
By Lemma 2, for each $j \ge 1$ we obtain a topological pseudo-Anosov flow $\Psi_j$ on $M$ such that:
- every component $\gamma_i$ of $L_s$ is a singular orbit of $\Psi_j$ (with $p'_{n_j, i} = g_{n_j, i} \Delta(s_i, \delta_{n_j, i}) \ge 3$ prongs), and
- there is an oriented orbit equivalence $\alpha_j : (N, \phi_{n_j}) \xrightarrow{\sim} (M \setminus L_s, \Psi_j|_{M \setminus L_s})$.

**Step 3: Finiteness of $\{\Psi_j\}$ on $M$ up to isotopy orbit equivalence.**

*Case 3a: $N$ (hence $M$) is orientable.*
Since $M$ is closed orientable hyperbolic, $\pi_1(M)$ contains no $\mathbb{Z}^2$ subgroup (i.e., $M$ is algebraically atoroidal). By Barthelmé–Bonatti–Mann (arXiv:2411.03586, Corollary 1.4), every topological pseudo-Anosov flow $\Psi_j$ on $M$ is *transitive*. By Shannon [Sha21] and Agol–Tsang (arXiv:2201.02706, Theorem 5.11), each $\Psi_j$ is oriented-orbit-equivalent via a homeomorphism $F_j : M \to M$ to a smooth pseudo-Anosov flow $\widetilde{\Psi}_j$ on $M$ (with respect to the unique smooth structure on $M$ up to diffeomorphism).

By Theorem 1.1 of Gabai–Li (arXiv:2610.24190v1), there are only finitely many pseudo-Anosov flows on $M$ up to orbit equivalence. Passing to a subsequence, there exist a fixed flow $\widetilde{\Psi}$ on $M$ and homeomorphisms $H_j : M \to M$ carrying the orbits of $\widetilde{\Psi}_j$ onto those of $\widetilde{\Psi}$. (Even if some $H_j$ reversed orbit orientation, passing to a further subsequence ensures all $H_j$ either preserve or all reverse orbit orientation; replacing $\widetilde{\Psi}$ by its time-reversal if needed, every $H_j$ preserves orbit orientation.) Set $K_j := H_j \circ F_j : M \to M$, which is an oriented orbit equivalence from $\Psi_j$ to $\widetilde{\Psi}$.

*Case 3b: $N$ (hence $M$) is non-orientable.*
Let $p : \widehat{M} \to M$ be the orientation double cover with deck involution $\tau$ (so $\pi_1(\widehat{M}) \trianglelefteq \pi_1(M)$ has index $2$). Each topological pseudo-Anosov flow $\Psi_j$ lifts uniquely to a topological pseudo-Anosov flow $\widehat{\Psi}_j$ on the closed orientable hyperbolic 3-manifold $\widehat{M}$ (with singular orbits including $\widehat{L}_s = p^{-1}(L_s)$, which has $2k \ge 2$ components). As in Case 3a, each $\widehat{\Psi}_j$ is transitive (hence $\Psi_j$ is also transitive on $M$, since the image of a dense orbit under $p$ is dense) and oriented-orbit-equivalent to a smooth pseudo-Anosov flow on $\widehat{M}$. Applying Gabai–Li's Theorem 1.1 to $\widehat{M}$ and passing to a subsequence, all $\widehat{\Psi}_j$ are oriented-orbit-equivalent to a fixed flow $\widehat{\Psi}$ on $\widehat{M}$ via homeomorphisms $\widehat{K}_j : \widehat{M} \to \widehat{M}$.

By Mostow rigidity and Gabai–Meyerhoff–Thurston (2003), $\operatorname{Mod}(\widehat{M}) = \pi_0(\operatorname{Homeo}(\widehat{M})) \cong \operatorname{Out}(\pi_1(\widehat{M})) \cong \operatorname{Isom}(\widehat{M})$ is finite. Passing to a further subsequence, all $\widehat{K}_j$ lie in the same isotopy class; hence for any $j_1, j_2$ in this subsequence, $\widehat{K}_{j_2}^{-1} \circ \widehat{K}_{j_1}$ is an oriented orbit equivalence from $\widehat{\Psi}_{j_1}$ to $\widehat{\Psi}_{j_2}$ that is *isotopic to $\operatorname{id}_{\widehat{M}}$*.

We now descend this isotopy orbit equivalence from $\widehat{M}$ to $M$ (following Proposition 2.6 of Barthelmé–Tsang–Zung, arXiv:2607.10398v2, with an explicit proof using non-corner fixed leaves so that it matches Corollary 6.11 of arXiv:2411.03586 directly):
- Lifting the isotopy starting at $\operatorname{id}_{\widetilde{M}}$ yields a $\pi_1(\widehat{M})$-equivariant homeomorphism $\bar{f} : \mathcal{O}_{\Psi_{j_1}} \to \mathcal{O}_{\Psi_{j_2}}$ of the orbit spaces (note $\widetilde{\widehat{M}} = \widetilde{M}$, so $\mathcal{O}_{\widehat{\Psi}_j} = \mathcal{O}_{\Psi_j}$) carrying $\bar{\mathcal{F}}^s_{j_1}$ to $\bar{\mathcal{F}}^s_{j_2}$ and $\bar{\mathcal{F}}^u_{j_1}$ to $\bar{\mathcal{F}}^u_{j_2}$.
- Since $\widehat{\Psi}_{j_1}$ is transitive, the action of $\pi_1(\widehat{M})$ on $\mathcal{O}_{\Psi_{j_1}}$ has a single Smale class (arXiv:2411.03586, Theorem 1.7) and is therefore Smale-bounded (Proposition 6.3). Because $\widehat{\Psi}_{j_1}$ has singular orbits $\widehat{L}_s$, it is not $\mathbb{R}$-covered, so non-corner fixed leaves of $\pi_1(\widehat{M})$ in both $\bar{\mathcal{F}}^s_{j_1}$ and $\bar{\mathcal{F}}^u_{j_1}$ are dense in $\mathcal{O}_{\Psi_{j_1}}$ (Corollary 6.11 of arXiv:2411.03586).
- Let $l^+ \in \bar{\mathcal{F}}^s_{j_1}$ be a non-corner leaf fixed by some nontrivial $f \in \pi_1(\widehat{M})$. By Lemma 2.19(2) of arXiv:2411.03586 (citing [BFM25b] and [Fen95]) and Axiom (A1), $f$ has a unique fixed point $x \in \mathcal{O}_{\Psi_{j_1}}$, and hence $l^+$ is the *unique* $\bar{\mathcal{F}}^s$-leaf fixed by $f$ in $\mathcal{O}_{\Psi_{j_1}}$. By $\pi_1(\widehat{M})$-equivariance of $\bar{f}$, $\bar{f}(l^+)$ is the unique $\bar{\mathcal{F}}^s$-leaf fixed by $f$ in $\mathcal{O}_{\Psi_{j_2}}$.
- For any $g \in \pi_1(M)$, since $\pi_1(\widehat{M}) \trianglelefteq \pi_1(M)$, we have $gfg^{-1} \in \pi_1(\widehat{M})$. Note that $g$ preserves $\bar{\mathcal{F}}^s$ and $\bar{\mathcal{F}}^u$ individually (deck transformations preserve the flow direction, hence forward vs. backward convergence, even when orientation-reversing on $M$). Since $g$ is a bifoliation-preserving homeomorphism of $\mathcal{O}_{\Psi_{j_1}}$, the image $g \cdot l^+$ is again a non-corner leaf (if its unique fixed point $g \cdot x$ under $gfg^{-1}$ were a corner of a lozenge, $g^{-1}$ would map that lozenge to a lozenge with corner $x$), so Lemma 2.19(2) applies to $gfg^{-1}$ at $g \cdot l^+$: thus $g \cdot l^+$ is the unique $\bar{\mathcal{F}}^s$-leaf fixed by $gfg^{-1}$ in $\mathcal{O}_{\Psi_{j_1}}$, and $\bar{f}(g \cdot l^+)$ is the unique $\bar{\mathcal{F}}^s$-leaf fixed by $gfg^{-1}$ in $\mathcal{O}_{\Psi_{j_2}}$. Since $g \cdot \bar{f}(l^+)$ is also fixed by $gfg^{-1}$, we get $\bar{f}(g \cdot l^+) = g \cdot \bar{f}(l^+)$. The exact same argument gives $\bar{f}(g \cdot l^-) = g \cdot \bar{f}(l^-)$ for every non-corner fixed leaf $l^- \in \bar{\mathcal{F}}^u_{j_1}$.
- Any leaf $l^+$ of $\bar{\mathcal{F}}^s$ and leaf $l^-$ of $\bar{\mathcal{F}}^u$ in a bifoliated plane intersect in at most one point. *(Proof: if they met in two distinct points, choose minimal leaf segments $\alpha \subset l^+$ and $\beta \subset l^-$ forming a simple closed curve bounding a disk $D$ by the Jordan curve theorem. For the foliation $\bar{\mathcal{F}}^s$ on $D$, each interior $p$-prong ($p \ge 3$) contributes index $1 - p/2 \le -1/2$, and each boundary point $v \in \partial D$ with $m_v \ge 1$ quadrants inside $D$ contributes $(2 - m_v)/4$ — which is verified by doubling $D$ along $\partial D$ into a 2-sphere, turning $v$ into an interior $m_v$-prong of index $1 - m_v/2 = 2(2 - m_v)/4$. In particular, every point on $\alpha^\circ$ or $\beta^\circ$ has $m_v \ge 2$ even and contributes $(2 - m_v)/4 \le 0$, while each of the two corners has $m_v = 2r + 1 \ge 1$ odd and contributes $(2 - m_v)/4 = (1 - 2r)/4 \le 1/4$. Thus the total Poincaré–Hopf index is at most $1/4 + 1/4 = 1/2 < 1 = \chi(D)$, a contradiction.)*
- Therefore, for every intersection point $\{q\} = l^+ \cap l^-$ of non-corner fixed leaves, $\bar{f}(g \cdot q) = g \cdot \bar{f}(q)$. By density of non-corner fixed leaves in both foliations (in any regular local product chart around any regular point, such intersections are dense, and regular points are dense in $\mathcal{O}_{\Psi_{j_1}}$) and continuity of $\bar{f}$, we have $\bar{f}(g \cdot o) = g \cdot \bar{f}(o)$ for all $o \in \mathcal{O}_{\Psi_{j_1}}$ and all $g \in \pi_1(M)$.
- By Barbot's theorem ([Bar95, Théorème 3.4]; see Theorem 1.3.17 of Barthelmé–Mann, arXiv:2509.15375, and Proposition 2.6 of arXiv:2607.10398v2), since $\bar{f}$ is $\pi_1(M)$-equivariant and sends $\bar{\mathcal{F}}^s_{j_1}$ to $\bar{\mathcal{F}}^s_{j_2}$, there is an oriented orbit equivalence $K_{j_1, j_2} : M \to M$ from $\Psi_{j_1}$ to $\Psi_{j_2}$ (inducing $\operatorname{id}_{\pi_1(M)}$). Fixing one index $j_0$ in the subsequence, set $\widetilde{\Psi} := \Psi_{j_0}$ and $K_j := K_{j_0, j}^{-1} : (M, \Psi_j) \to (M, \widetilde{\Psi})$ (with $K_{j_0} = \operatorname{id}_M$).

**Step 4: Pigeonhole on the singular orbits and restriction to $N$.**
In both Case 3a and Case 3b, we have obtained an infinite sequence of indices $j$, a fixed topological/smooth pseudo-Anosov flow $\widetilde{\Psi}$ on $M$, and oriented orbit equivalences $K_j : (M, \Psi_j) \to (M, \widetilde{\Psi})$.

By Lemma 3, each $K_j$ sends $\operatorname{sing}(\Psi_j)$ bijectively onto $\operatorname{sing}(\widetilde{\Psi})$. Since $\gamma_1, \dots, \gamma_k$ are $k$ distinct singular orbits of $\Psi_j$ for every $j$, the ordered $k$-tuple
$$
\bigl(K_j(\gamma_1), \dots, K_j(\gamma_k)\bigr)
$$
consists of $k$ distinct elements of the *finite* set $\operatorname{sing}(\widetilde{\Psi})$. By the pigeonhole principle, there exists an infinite subsequence (still indexed by $j$) on which the ordered $k$-tuple $(K_j(\gamma_1), \dots, K_j(\gamma_k))$ is constant.

For any two distinct indices $j_1 \neq j_2$ in this subsequence, $K_{j_1}(\gamma_i) = K_{j_2}(\gamma_i)$ for every $i = 1, \dots, k$, so the composite homeomorphism
$$
\Theta_{j_1, j_2} := K_{j_2}^{-1} \circ K_{j_1} : M \to M
$$
satisfies $\Theta_{j_1, j_2}(L_s) = L_s$ (preserving each component) and carries oriented orbits of $\Psi_{j_1}$ onto oriented orbits of $\Psi_{j_2}$. Restricting $\Theta_{j_1, j_2}$ to $M \setminus L_s$ and conjugating by the oriented orbit equivalences $\alpha_j : (N, \phi_{n_j}) \xrightarrow{\sim} (M \setminus L_s, \Psi_j|_{M \setminus L_s})$ yields a homeomorphism
$$
\Omega_{j_1, j_2} := \alpha_{j_2}^{-1} \circ \Theta_{j_1, j_2}\big|_{M \setminus L_s} \circ \alpha_{j_1} : N \to N
$$
carrying oriented orbits of $\phi_{n_{j_1}}$ onto oriented orbits of $\phi_{n_{j_2}}$. This contradicts the assumption that $\{\phi_n\}$ are pairwise non-orbit-equivalent!

**Upgrade to isotopy orbit equivalence.**
Fix one index $j_0$ in the final subsequence and consider the self-homeomorphisms $\Omega_{j_0, j} : N \to N$. For a finite-volume cusped hyperbolic 3-manifold $N$ (with compact core $M^\circ$ and torus boundary), any homeomorphism $f : N \to N$ can be isotoped to preserve $M^\circ$ (choose $s > 0$ so that $M^\circ \subset \operatorname{int}(f(M^\circ \cup (\partial M^\circ \times [0, s])))$; each boundary torus $f(T_i \times \{s\})$ is an incompressible locally flat torus in a cusp end $T_j \times (0, \infty)$ separating $T_j \times \{0\}$ from $\infty$, hence parallel to $T_j \times \{0\}$ by Waldhausen [Wal68]). Moreover, by applying Waldhausen's product theorem slab-by-slab on each cusp end $T_i \times [n-1, n]$ (on time interval $[1 - 2^{-(n-1)}, 1 - 2^{-n}]$, extending each boundary isotopy as a product on $T_i \times [n, \infty)$), $f$ is further isotoped to equal $f|_{T_i} \times \operatorname{id}_{[0, \infty)}$ on each cusp end (the isotopy is constant in $t$ near $t = 1$ on every compact set $T_i \times [0, R]$, so both the isotopy and its inverse are continuous on all of $N$). If $f$ induces an inner automorphism of $\pi_1(N)$, then $f|_{M^\circ}$ is homotopic to $\operatorname{id}_{M^\circ}$, hence isotopic to $\operatorname{id}_{M^\circ}$ by Waldhausen [Wal68] (orientable case) and Heil (1969) (non-orientable $\mathbb{P}^2$-irreducible Haken case; note $N$ is $\mathbb{P}^2$-irreducible because its universal cover is $\mathbb{H}^3$ and $\pi_1(N)$ is torsion-free, $M^\circ$ is Haken because $\chi(M^\circ) = 0$ forces $b_1(M^\circ) \ge 1$ giving a nontrivial class in $H^1(M^\circ; \mathbb{Z})$ represented by a two-sided incompressible surface after compression, and $M^\circ$ is not an $I$-bundle because $\operatorname{int}(M^\circ)$ is finite-volume hyperbolic with non-elementary $\pi_1$). Extending that isotopy on $\partial M^\circ$ as a product along each cusp end $T_i \times [0, \infty)$ shows $f$ is isotopic to $\operatorname{id}_N$. Thus $\operatorname{Mod}(N) = \pi_0(\operatorname{Homeo}(N))$ embeds in $\operatorname{Out}(\pi_1(N))$, which is isomorphic to the finite group $\operatorname{Isom}(N)$ by Mostow–Prasad rigidity. (When $N$ is orientable, $\operatorname{Mod}^+(N)$ has index at most $2$ in $\operatorname{Mod}(N)$, so the resulting isotopy orbit equivalence is automatically orientation-preserving.) Passing to a further subsequence where all $\Omega_{j_0, j}$ lie in the same isotopy class gives $\Omega_{j_1, j_2} = \Omega_{j_0, j_2}^{-1} \circ \Omega_{j_0, j_1}$ isotopic to $\operatorname{id}_N$. $\square$

---

## 6. Proofs of Corollaries 2 and 3

### Proof of Corollary 2 (Bowden–Colin Route for Anosov Flows and Atoroidal Singular-Orbit Complements)

Let $N$ be orientable with $k \ge 1$ torus cusps, and let $\{\phi_n\}$ be pairwise non-orbit-equivalent drilled pseudo-Anosov flows on $N$ such that $N \setminus \operatorname{sing}(\phi_n)$ is atoroidal for every $n$ (this holds automatically if every $\phi_n$ is Anosov on $N$, since then $\operatorname{sing}(\phi_n) = \emptyset$ and $N$ is hyperbolic, hence atoroidal). Perform Steps 1–2 and the smoothing step in Case 3a identically, producing smooth pseudo-Anosov flows $\widetilde{\Psi}_j = F_j \circ \Psi_j \circ F_j^{-1}$ on the closed orientable hyperbolic 3-manifold $M = M^\circ(s)$.

By Lemma 2(1)–(2), $\operatorname{sing}(\Psi_j) = L_s \cup \alpha_j(\operatorname{sing}(\phi_{n_j}))$. By Lemma 3, $F_j$ carries $\operatorname{sing}(\Psi_j)$ onto $\operatorname{sing}(\widetilde{\Psi}_j)$, so
$$
M \setminus \operatorname{sing}(\widetilde{\Psi}_j) \;\cong\; M \setminus \operatorname{sing}(\Psi_j) \;\cong\; N \setminus \operatorname{sing}(\phi_{n_j}),
$$
which is atoroidal by hypothesis! (Note that if $\phi_{n_j}$ is Anosov on $N$, then $M \setminus \operatorname{sing}(\widetilde{\Psi}_j) \cong N$ is literally hyperbolic.)

Now apply Theorem 1.4 of Bowden–Colin (arXiv:2609.03700v2) in place of Gabai–Li Theorem 1.1: on the closed hyperbolic 3-manifold $M$, there are only finitely many smooth pseudo-Anosov flows whose singular-orbit complement is atoroidal, up to isotopy orbit equivalence. (In fact, Theorem 1.4 states unoriented/isotopy orbit equivalence, and passing to a subsequence ensures all $H_j$ agree on whether they preserve or reverse orbit orientation, so $H_{j_2}^{-1} \circ H_{j_1}$ preserves orbit orientation.) Then Step 4 and the $\operatorname{Mod}(N)$ upgrade apply verbatim, yielding a contradiction. $\square$

### Proof of Corollary 3 (Finiteness of Degeneracy Multicurves via Li Theorems A & B)

First note that if $M$ is a closed orientable atoroidal 3-manifold, Theorems A and B of Li (arXiv:2608.11377v1) imply a uniform upper bound $B(M) < \infty$ on the prong count $p(\gamma)$ of every singular orbit $\gamma$ of every pseudo-Anosov flow $\widetilde{\Psi}$ on $M$: putting the Denjoy-split stable lamination $\Lambda^s$ in normal form with respect to the fixed triangulation $\tau$ of Theorem B, the solid-torus gut region $G$ of $\gamma$ belongs to a finite collection of triangulated solid tori (Theorem B), while the minimal-position interstitial annuli $A_{ij} \subset \partial G$ (note they are annuli rather than Möbius bands because $\partial G \cong T^2$ contains no Möbius band) consist of quadrilateral patches on the 2-skeleton $\tau^{(2)}$ with at most $2$ patches per 2-simplex (Lemma 3.7 of arXiv:2608.11377v1). Thus only finitely many pairs $(G, \bigcup \operatorname{core}(A_{ij}))$ occur up to combinatorial isomorphism. Since the meridian slope $\mu_G$ is determined by the solid torus $G$ and $p(\gamma)$ equals the geometric intersection number $\Delta(\mu_G, \bigcup \operatorname{core}(A_{ij}))$ (the total multiplicity of the degeneracy multicurve meeting a meridian disk of $G$), $p(\gamma) \le B(M) < \infty$ uniformly. (The same bound holds for any topological pseudo-Anosov flow on a closed orientable hyperbolic 3-manifold $M$, by transitivity and smoothing via arXiv:2411.03586 Corollary 1.4 and arXiv:2201.02706 Theorem 5.11, together with Lemma 3.)

Now suppose for contradiction that for some cusp $i \in \{1, \dots, k\}$ of $N$, there is a sequence of drilled pseudo-Anosov flows $\phi_n$ on $N$ whose degeneracy multicurves $d_{n,i} = g_{n,i} \delta_{n,i} \in H_1(T_i; \mathbb{Z}) \setminus \{0\}$ satisfy $\|d_{n,i}\|_\infty \to \infty$. Apply Lemma 1 (with $E_j$ from Section 2) to obtain $s = (s_1, \dots, s_k)$ and a subsequence $\{n_r\}$ such that:
1. $M = M^\circ(s)$ is closed hyperbolic (and $\widehat{M}$ is closed orientable hyperbolic if $N$ is non-orientable);
2. $\Delta(s_j, \delta_{n_r, j}) \ge 3$ for all $j$ and $r$;
3. at cusp $i$, $p'_{n_r, i} = \Delta(s_i, d_{n_r, i}) \ge \frac{5}{2M_i} \|d_{n_r, i}\|_\infty \to \infty$ as $r \to \infty$.

By Lemma 2, we obtain topological pseudo-Anosov flows $\Psi_r$ on $M$ whose singular orbit $\gamma_i$ has prong count $p'_{n_r, i} \to \infty$. Lifting to $\widehat{M}$ if $N$ is non-orientable (since $\widehat{M} \to M$ is a covering map, lifting a local product chart $D_p \times (-1, 1)$ around any point of $\gamma_i$ gives a chart of the same prong count $p'_{n_r, i}$ around each lift of $\gamma_i$), and smoothing via arXiv:2411.03586 + arXiv:2201.02706 (which preserves prong counts by Lemma 3), we obtain smooth pseudo-Anosov flows on a fixed closed orientable hyperbolic 3-manifold with singular orbits of unbounded prong counts, contradicting $p(\gamma) \le B < \infty$.

Hence for each cusp $i$, $\|d_i\|_\infty$ is uniformly bounded, so only finitely many degeneracy multicurves $d_i$ — and in particular a finite set $F_i$ of primitive degeneracy slopes $\delta_i$ — occur on $T_i$. For each $j \in \{1, \dots, k\}$, choose an integer $q_j$ with $3 \nmid q_j$ and $|q_j| > \max(\{0\} \cup \{3|v| + 3 : (u, v) \in F_j\})$ such that $s_j := (3, q_j) \notin E_j$ (possible because $E_j$ is finite). Then for every primitive $(u, v) \in F_j$: if $u = 0$ then $|v| = 1$ and $\Delta(s_j, (0, v)) = 3$, while if $|u| \ge 1$ then $\Delta(s_j, (u, v)) = |3v - q_j u| \ge |q_j| - 3|v| > 3$. Thus filling along the single fixed tuple $s = (s_1, \dots, s_k)$ yields a closed hyperbolic manifold $M^\circ(s)$ into which every drilled pseudo-Anosov flow $\phi$ on $N$ simultaneously extends via Lemma 2 with every interior singular orbit $\alpha \subset N$ becoming a singular orbit of the filled flow of the same prong count $p(\alpha)$ (Lemma 2(2)). Lifting to $\widehat{M^\circ}(\widehat{s})$ when $N$ is non-orientable (preserving $p(\alpha)$ via lifted local product charts) and smoothing (Lemma 3) yields $p(\alpha) \le B(M^\circ(s))$ (or $B(\widehat{M^\circ}(\widehat{s}))$) uniformly. $\square$

---

## 7. Explicit Sanity Check: The Figure-Eight Knot Complement ($4_1$)

Consider the hyperbolic once-punctured torus bundle $N = S^3 \setminus 4_1$ (the figure-eight knot complement), with standard meridian–longitude basis $(\mu, \lambda)$ of $H_1(T; \mathbb{Z}) \cong \mathbb{Z}^2$ (where $\lambda = \partial F$ bounds the once-punctured torus fiber $F$, and $\mu$ is the suspension curve of the puncture). Its monodromy $A = \begin{pmatrix} 2 & 1 \\ 1 & 1 \end{pmatrix}$ has positive eigenvalues $\frac{3 \pm \sqrt{5}}{2} \approx 2.6180, 0.3820$, preserving all $4$ separatrices at the fixed point of $A$ on $T^2$. Hence the suspension flow (corresponding to the unique veering triangulation $T_8$, Schleimer–Segerman arXiv:2610.32771v2) has $p = 2, k = 0, g = 2$, and degeneracy multicurve $d_{\text{susp}} = 2\mu = 2(1, 0)$ (consistent with Baldwin–Sivek–Zung arXiv:2505.21113 Eq. (2.1), where $q_1 = 2, c_{B_1}(h) = 0$: $0$-surgery $S^3_0(4_1) = T^2 \times_A S^1$ has $\Delta((0,1), (1,0)) = 1 \implies p' = 2$, integral $n$-surgeries have $\Delta((n,1),(1,0)) = 1 \implies p' = 2$ Anosov flows for $|n| \ge 5$, and $1/n$-surgeries have $\Delta((1,n),(1,0)) = |n| \implies p' = 2|n|$ singular pA flows for $|n| \ge 2$).

By Thurston (Ch. 4), the 10 non-hyperbolic Dehn filling slopes on $4_1$ are
$$
E = \{1/0,\; 0/1,\; \pm 1/1,\; \pm 2/1,\; \pm 3/1,\; \pm 4/1\}.
$$
Choosing $(m, q) = (5, 2)$ in Lemma 1 gives
$$
S = \{(1, 5),\; (1, 10),\; (3, 2)\} \quad \text{(slopes } 1/5,\; 1/10,\; 3/2\text{)},
$$
which is disjoint from $E$ and gives three closed hyperbolic fillings $S^3_{1/5}(4_1)$, $S^3_{1/10}(4_1)$, $S^3_{3/2}(4_1)$. For the suspension flow ($d_{\text{susp}} = 2(1,0)$), these give prong counts $10, 20, 4$, respectively. For *any* hypothetical sequence of drilled pseudo-Anosov flows on $4_1$ with arbitrary degeneracy curves $d_n = g_n \delta_n$ (even allowing arbitrary perfect fits relative to the cusp, e.g. $\delta_n = (1, n)$), at least one of the three slopes in $S$ satisfies $\Delta(s, \delta_n) \ge 3$ and $\Delta(s, d_n) \ge \frac{5}{22}\|d_n\|_\infty$ (for $M = |5| + 6 = 11$). Hence infinitely many fill to singular pseudo-Anosov flows on one of the three fixed closed hyperbolic manifolds $S^3_{1/5}(4_1), S^3_{1/10}(4_1), S^3_{3/2}(4_1)$, forcing finiteness by Theorem 1 (and for Anosov flows on $4_1$ by Corollary 2, and finiteness of degeneracy curves by Corollary 3).

Numerical verification script: [verify_combinatorics.py](file://verify_combinatorics.py). Running
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-013033/verify_combinatorics.py
```
checks:
1. Lemma 1 exhaustively across 7 choices of $(m, q)$ and all nonzero $(a, b)$ with $|a|, |b| \le 300$ (1,534,288 primitive vectors; all satisfy $\max_{s \in S} \Delta(s, v) \ge 3$ and minimum ratio $d_{\max} / (\frac{5}{2M}\|v\|_\infty) = 5.600000 \ge 1$).
2. The prong-count formula $p' = \gcd(p, k)\Delta(s, \delta) \ge 3$ across 1,495 triples $(p, k, \delta)$ with $2 \le p \le 24$.
3. The figure-eight knot example $S = \{(1,5), (1,10), (3,2)\}$ avoiding all 10 exceptional slopes, monodromy eigenvalues, suspension intersections, and all primitive $\delta$ with $|a|, |b| \le 200$.
4. The Poincaré–Hopf bigon index upper bound ($1/2 < 1 = \chi(D^2)$), calibrated against a standard rectangle ($4 \cdot 1/4 = 1$), a hexagon around an interior 3-prong ($6 \cdot 1/4 - 1/2 = 1$), a 4-quadrant boundary slice ($m = 4$, 6 corners: $6 \cdot 1/4 + (2-4)/4 = 1$), and a 3-quadrant boundary corner ($m = 3$, 5 corners: $5 \cdot 1/4 + (2-3)/4 = 1$).

---

## 8. Potential Weaknesses and Open Caveats

1. **Dependence on recent unrefereed 2026 preprints:** Theorem 1 assumes Theorem 1.1 of Gabai–Li (arXiv:2610.24190v1, Oct 2026, 27 pp., unrefereed v1 preprint). Corollary 2 independently assumes Theorem 1.4 of Bowden–Colin (arXiv:2609.03700v2, Oct 2026, v2 after removing a mistaken Section 7 in v1), and Corollary 3 assumes Theorems A–B of Li (arXiv:2608.11377v1, Aug 2026, unrefereed v1 preprint). While our reduction itself is completely rigorous given these theorems, the final theorem inherits any unverified details inside those preprints (for example, in Gabai–Li arXiv:2610.24190v1, Lemma 8.5 is stated without proof, and several arguments in Sections 6–7 are concisely sketched).
2. **Non-orientable case:** Case 3b invokes Shannon/Agol–Tsang (arXiv:2201.02706, Theorem 5.11) on $\widehat{M}$ (orientable) and Barbot's theorem ([Bar95, Théorème 3.4]; Barthelmé–Mann arXiv:2509.15375, Theorem 1.3.17) on the non-orientable closed manifold $M$ to descend isotopy orbit equivalence from $\widehat{M}$ to $M$ (matching Barthelmé–Tsang–Zung arXiv:2607.10398v2, Proposition 2.6). In [BM25]'s proof sketch of Barbot's theorem, the averaging step uses $C^1$ orbit lines (present in topological pA flows per [BSZ25] Definition / Whitney reparametrization), and we did not independently re-verify every step of [Bar95, Théorème 3.4] without orientability. Also, Klein-bottle cusps (which cannot be filled by solid tori and do not admit Dehn–Fried surgery per Remark 3.9 of arXiv:2410.21470v2) are outside the torus-cusp setting of the problem statement.
3. **Prong bound in Corollary 3:** Deriving $p(\gamma) \le B(M)$ from Li (arXiv:2608.11377v1) uses that each minimal-position interstitial annulus lies on $\tau^{(2)}$ with at most 2 patches per 2-simplex (Lemma 3.7) and bounds a solid-torus gut belonging to a finite family (Theorem B); note that in the proof of Theorem B of arXiv:2608.11377v1, an essential branched surface in closed orientable hyperbolic $M$ cannot carry a Klein bottle $K$ either, because $\partial\nu(K)$ would be a carried torus (with weight $2r_j$).
4. **Effective bounds & exact classification:** Our proof is non-constructive (via Gabai–Li and the pigeonhole principle) and gives no explicit upper bound on the number of drilled pA flows on $N$ in terms of an ideal triangulation of $M^\circ$, nor does it classify drilled pA flows with perfect fits on specific families such as hyperbolic once-punctured torus bundles.

---

## 9. References (All Opened and Read Directly)

1. D. Gabai and L. Q. Li, *Finiteness of Anosov and pseudo-Anosov flows on hyperbolic 3-manifolds*, arXiv:2610.24190v1 (16 Oct 2026). [Full text read.]
2. T. Barthelmé, C. C. Tsang, and J. Zung, *Finiteness of veering triangulations*, arXiv:2607.10398v2 (12 Aug 2026). [Full text read.]
3. S. Schleimer and H. Segerman, *Veering triangulations of once-punctured torus bundles are unique*, arXiv:2610.32771v2 (16 Dec 2026). [Introduction and preliminaries read.]
4. L. Q. Li, *Finiteness of singular orbits of pseudo-Anosov flows*, arXiv:2608.11377v1 (11 Aug 2026). [Full text read.]
5. J. Bowden and V. Colin, *On the finiteness of Anosov flows on 3-manifolds via contact geometry*, arXiv:2609.03700v2 (9 Oct 2026). [Introduction, Section 2, Sections 5.9–7 read.]
6. M. P. Landry and S. J. Taylor, *The transverse finiteness conjecture for pseudo-Anosov flows via universal circles*, arXiv:2611.33320v1 (24 Nov 2026). [Introduction read.]
7. I. Iakovoglou, *Dehn–Fried surgeries on non-transitive expansive flows*, arXiv:2410.21470v2 (24 Jul 2025). [Sections 1–3, Section 4.1, and Section 4.4 read.]
8. T. Barthelmé, C. Bonatti, and K. Mann, *Nontransitive pseudo-Anosov flows*, arXiv:2411.03586 (Nov 2024). [Section 1, Lemma 2.19, Corollary 6.11, Proposition 7.1, and Section 8 read.]
9. T. Barthelmé and K. Mann, *Pseudo-Anosov flows: A plane approach*, arXiv:2509.15375 (Sep 2025). [Sections 1.1, 1.2.5, 1.3.17–1.3.19, and Section 2.4/2.8 excerpts read.]
10. I. Agol and C. C. Tsang, *Dynamics of veering triangulations: infinitesimal components of their flow graphs and applications*, arXiv:2201.02706 (AGT 24, 2024). [Sections 1, 5.1, 5.4, and 5.5 excerpts read.]
11. J. A. Baldwin, S. Sivek, and J. Zung, *Pseudo-Anosov flows on hyperbolic L-spaces*, arXiv:2505.21113 (May 2025). [Sections 2.1–2.3 read.]

Classical background results cited via the above papers: Thurston's hyperbolic Dehn surgery theorem (Notes Ch. 4–5); Mostow–Prasad rigidity and Gabai–Meyerhoff–Thurston (2003); Waldhausen (1968) and Heil (1969) on Haken / $\mathbb{P}^2$-irreducible 3-manifolds; Moise's theorem on PL/smooth structures in dimension 3; Barbot [Bar95, Théorème 3.4]; Shannon [Sha21]; Inaba–Matsumoto–Oka.
