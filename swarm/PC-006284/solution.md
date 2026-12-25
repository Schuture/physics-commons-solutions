# Solution — PC-006284: Complexity of Normalized Plat Invariants from Finite-Group Quantum Doubles

**Verdict recommendation:** `partial` (resolves a major class of quantum double families unconditionally in $\mathsf{BPP}$: all polynomial-dimension centralizer irreps, all pure charges, all component-deficient braids, the entire symmetric-group quantum double family $D(S_N)$ for arbitrary growing $N$ and exponentially large non-abelian centralizer irreps, the entire metacyclic family $D(\mathbb{Z}_p \rtimes_\alpha \mathbb{Z}_q)$ for all primes $p$ and all $q \mid (p-1)$, wreath-product families $D(S_c \wr \mathbb{Z}_k)$, extraspecial/Heisenberg families $D(H_{2k+1}(\mathbb{F}_p))$, and all non-splitting sectors of $D(A_N)$; proves an exact holonomy–character theorem reducing the general problem to normalized centralizer character estimation. The general existential question over *all* succinctly described growing finite group families with uniform efficient $D(G)$-QFT, as well as the splitting sectors of $D(A_N)$, remains open.)

---

## 1. Exact Setup and Conventions

We follow Krovi and Russell (`arXiv:1210.1550v2`, published *Commun. Math. Phys.* 334, 743–777, 2015), henceforth [KR15]:

- **Quantum double $D(G)$.** For a finite group $G$, $D(G) = \mathbb{C}[G] \otimes \mathbb{C}^G$ has basis $\{g h^* : g, h \in G\}$ with multiplication, comultiplication, counit, and antipode ([KR15], Eq. (2.3)):
  $$(g_1 h_1^*)(g_2 h_2^*) = \delta_{h_1^{g_2},\, h_2}\, g_1 g_2 h_2^*, \qquad \Delta(gh^*) = \sum_{h_1 h_2 = h} gh_2^* \otimes gh_1^*, \qquad \varepsilon(gh^*) = \delta_{h, e}, \qquad S(gh^*) = g^{-1}(gh^{-1}g^{-1})^*,$$
  where $x^y := y^{-1}xy$. (Note: $g_2 h_2^* = (g_2 h_2 g_2^{-1})^* g_2$.)
- **Universal $R$-matrix and braid action.** ([KR15], Sec. 2.2 & Sec. 4.2):
  $$R = \sum_{y \in G} y \otimes y^*, \qquad R^{-1} = \sum_{y \in G} y^{-1} \otimes y^*, \qquad \sigma_i = T R_{i,i+1}, \qquad \sigma_i^{-1} = R_{i,i+1}^{-1} T,$$
  where $T(a \otimes b) = b \otimes a$.
- **Irreducible representation $\Lambda = ([h], \rho)$.** Fix $h \in G$, let $C = [h] = \{ghg^{-1} : g \in G\}$, let $Z(h) = \{z \in G : zh = hz\}$, and let $\rho : Z(h) \to U(d_\rho)$ be a unitary irreducible representation of $Z(h)$. Fix a left transversal $T_h = \{t_c : c \in C\}$ with $t_c h t_c^{-1} = c$. The induced module $V_\Lambda = \mathbb{C}[C] \otimes \mathbb{C}^{d_\rho}$ (dimension $d_\Lambda = |C| d_\rho$) carries the $D(G)$-action ([KR15], Sec. 3.2, Eqs. (3.6)–(3.9)):
  $$g\, |c, v\rangle = |gcg^{-1},\, \rho(z(g,c))\, v\rangle, \qquad x^*\, |c, v\rangle = \delta_{x,c}\, |c, v\rangle,$$
  where $z(g, c) := t_{gcg^{-1}}^{-1} g t_c \in Z(h)$. (This matches the regular-representation action Eq. (3.6) on $V_h = \mathrm{span}\{|t_c z, h^*\rangle\}$: $(h')^{t_c z} = h \iff h' = t_c h t_c^{-1} = c$, and $g t_c z = t_{gcg^{-1}} (z(g,c) z)$. It also corrects the minor notation slip on the dual index in [KR15] Eq. (3.9).)
  The cocycle identity holds: $z(g_1, g_2 c g_2^{-1}) z(g_2, c) = z(g_1 g_2, c)$.
- **Induced braid generators.** On $V_\Lambda \otimes V_\Lambda$, since $y^*|c_2, v_2\rangle = \delta_{y, c_2}|c_2, v_2\rangle$:
  $$\sigma(|c_1, v_1\rangle \otimes |c_2, v_2\rangle) = |c_2, v_2\rangle \otimes |c_2 c_1 c_2^{-1},\, \rho(z(c_2, c_1))\, v_1\rangle, \tag{1}$$
  $$\sigma^{-1}(|c_1, v_1\rangle \otimes |c_2, v_2\rangle) = |c_1^{-1} c_2 c_1,\, \rho(z(c_1^{-1}, c_2))\, v_2\rangle \otimes |c_1, v_1\rangle. \tag{2}$$
  **Crucial structural observation:** Neither generator couples the internal $V_\rho$ spaces of different strands. The flux tuple evolves purely deterministically by conjugation and swap, and each strand $p$ accumulates a single unitary matrix $\rho(g_p(\vec{c}))$ acting on its own $V_\rho$ register.
- **Self-conjugacy and vacuum fusion state $|\Phi\rangle$.** Assume $\Lambda^* \cong \Lambda$. Since $\Lambda^* \cong \mathrm{Ind}_{Z(h^{-1})}^G(\rho^*)$ with $\rho^*(z) = \overline{\rho(z)}$ (by unitarity of $\rho$), we have $h^{-1} \in C$. Choose $s \in G$ with $shs^{-1} = h^{-1}$; if $h = h^{-1}$ we choose $s = e$, and otherwise we choose the transversal so that $t_h = e$ and $t_{h^{-1}} = s$ (thus $t_{h^{-1}} = s$ always). Note that $s$ normalizes $Z(h)$. Self-conjugacy holds iff there exists a unitary intertwiner $U_0 \in U(d_\rho)$ such that
  $$U_0\, \overline{\rho(z)}\, U_0^{-1} = \rho(s^{-1} z s) \qquad \forall z \in Z(h). \tag{3}$$
  By Schur's lemma, $U_0$ is unique up to a global phase.

  **Lemma 1 (Frobenius–Schur indicator and vacuum state).**
  1. Since $s^2 \in Z(h)$, Schur's lemma gives a unique scalar $\nu_\Lambda \in \{+1, -1\}$ such that
     $$U_0^T = \nu_\Lambda\, \rho(s^2)\, U_0, \qquad \text{equivalently} \qquad \nu_\Lambda = \frac{1}{|Z(h)|} \sum_{z \in Z(h)} \chi_\rho\big((sz)^2\big). \tag{4}$$
  2. Define $W_c := \rho(t_{c^{-1}}^{-1} t_c s)\, U_0 \in U(d_\rho)$ for each $c \in C$. Then $t_{c^{-1}}^{-1} t_c s \in Z(h)$, $W_c^T = \nu_\Lambda W_{c^{-1}}$, and the unique (up to global phase) unit $D(G)$-invariant state in $V_\Lambda \otimes V_\Lambda$ is
     $$|\Phi\rangle = \frac{1}{\sqrt{|C|\, d_\rho}} \sum_{c \in C} \sum_{a=1}^{d_\rho} |c, e_a\rangle \otimes |c^{-1}, W_c e_a\rangle. \tag{5}$$

  *Proof.*
  1. Taking the transpose of (3) and using unitarity ($\overline{\rho(z)}^T = \rho(z^{-1})$, $\rho(x)^T = \overline{\rho(x^{-1})}$) gives $U_0^{-T} \rho(z^{-1}) U_0^T = \overline{\rho(s^{-1} z^{-1} s)}$. Replacing $z^{-1}$ by $s z s^{-1} \in Z(h)$ and rearranging yields $U_0^T \overline{\rho(z)} U_0^{-T} = \rho(s z s^{-1}) = \rho(s^2)\rho(s^{-1}zs)\rho(s^{-2})$, so $(\rho(s^{-2})U_0^T)\overline{\rho(z)}(\rho(s^{-2})U_0^T)^{-1} = \rho(s^{-1}zs)$. By Schur's lemma, $U_0^T = \nu_\Lambda \rho(s^2) U_0$ for a unit scalar $\nu_\Lambda$. Transposing again gives
     $$U_0 = \nu_\Lambda U_0^T \rho(s^2)^T = \nu_\Lambda^2 \rho(s^2) U_0 \overline{\rho(s^{-2})} = \nu_\Lambda^2 \rho(s^2)\rho(s^{-1}s^{-2}s)U_0 = \nu_\Lambda^2 U_0,$$
     hence $\nu_\Lambda \in \{+1, -1\}$. For the character formula, (3) and $U_0^T = \nu_\Lambda \rho(s^2) U_0$ give
     $$\frac{1}{|Z(h)|}\sum_{z\in Z(h)} \chi_\rho(szsz) = \frac{1}{|Z(h)|}\sum_{z\in Z(h)} \mathrm{Tr}\big(\rho(s^2)\rho(s^{-1}zs)\rho(z)\big) = \frac{\nu_\Lambda}{|Z(h)|}\sum_{z\in Z(h)} \mathrm{Tr}\big(U_0^T \overline{\rho(z)} U_0^{-1} \rho(z)\big) = \frac{\nu_\Lambda}{d_\rho}\mathrm{Tr}(U_0^T U_0^{-T}) = \nu_\Lambda,$$
     using Schur orthogonality $\frac{1}{|Z(h)|}\sum_z \overline{\rho(z)_{bc}}\rho(z)_{da} = d_\rho^{-1}\delta_{bd}\delta_{ac}$.
  2. First, $t_{c^{-1}}^{-1} t_c s h s^{-1} t_c^{-1} t_{c^{-1}} = t_{c^{-1}}^{-1} t_c h^{-1} t_c^{-1} t_{c^{-1}} = t_{c^{-1}}^{-1} c^{-1} t_{c^{-1}} = h$, so $t_{c^{-1}}^{-1} t_c s \in Z(h)$. Next,
     $$W_c^T = U_0^T \overline{\rho(s^{-1} t_c^{-1} t_{c^{-1}})} = \nu_\Lambda \rho(s^2)\rho(s^{-1}(s^{-1}t_c^{-1}t_{c^{-1}})s)U_0 = \nu_\Lambda \rho(t_c^{-1}t_{c^{-1}}s)U_0 = \nu_\Lambda W_{c^{-1}}.$$
     For $D(G)$-invariance: $\Delta(x^*)|\Phi\rangle = \sum_{x_1 x_2 = x} \delta_{x_2, c}\delta_{x_1, c^{-1}}|\Phi\rangle = \delta_{x,e}|\Phi\rangle = \varepsilon(x^*)|\Phi\rangle$. For $g \in G$, put $c' = gcg^{-1}$; using $t_{h^{-1}} = s$ we verify the group identity
     $$z(g, c^{-1})(t_{c^{-1}}^{-1} t_c s) = t_{(c')^{-1}}^{-1} g t_c s = t_{(c')^{-1}}^{-1} t_{c'} z(g,c) s = (t_{(c')^{-1}}^{-1} t_{c'} s)(s^{-1} z(g,c) s).$$
     Hence $\rho(z(g, c^{-1})) W_c = W_{c'} \overline{\rho(z(g,c))}$ by (3). Since $\sum_a \rho(z)e_a \otimes \overline{\rho(z)}e_a = \sum_b e_b \otimes e_b$ for every unitary $\rho(z)$, we get $\Delta(g)|\Phi\rangle = |\Phi\rangle = \varepsilon(g)|\Phi\rangle$. Uniqueness follows from $\dim \mathrm{Hom}_{D(G)}(\mathbf{1}, V_\Lambda \otimes V_\Lambda) = \dim \mathrm{Hom}_{D(G)}(V_\Lambda^*, V_\Lambda) = 1$ by Schur's lemma. $\square$

  *(Sanity check: $\sigma|\Phi\rangle = \nu_\Lambda \theta_\Lambda^{-1}|\Phi\rangle$, where $\theta_\Lambda = \chi_\rho(h)/d_\rho$ is the scalar ribbon twist since $h \in Z(Z(h))$.)*

- **Normalized plat invariant.** For $b \in B_{2n}$ written as a word of length $m$ in $\{\sigma_1^{\pm 1}, \dots, \sigma_{2n-1}^{\pm 1}\}$, set $|\alpha\rangle = |\Phi\rangle^{\otimes n}$ and $\mathrm{Pl}_\Lambda(b) = \langle \alpha | U_b | \alpha \rangle$, where $U_b = \tau_\Lambda(b)$ ([KR15], Eq. (4.5); catalogued as open in [QAZ]). This quantity is invariant under both the global phase of $|\Phi\rangle$ and any unitary basis change on $V_\Lambda$.

---

## 2. Theorem 1: Exact Holonomy–Character Formula (All Finite Groups $G$)

Fix a braid word $b \in B_{2n}$ of length $m$. Let $\pi \in S_{2n}$ be the strand permutation induced by $b$: the strand entering at bottom position $p \in \{1, \dots, 2n\}$ exits at top position $\pi(p)$. Form the 2-regular bipartite graph on bottom strand labels $\{1, \dots, 2n\}$ with:
- bottom edges $\{2j-1, 2j\}$ ($j = 1, \dots, n$), and
- top edges $\{\pi^{-1}(2k-1), \pi^{-1}(2k)\}$ ($k = 1, \dots, n$).

Its connected components are in bijection with the link components $\gamma \in \mathrm{comp}(\mathrm{plat}(b))$; write $c_{\mathrm{link}}(b) := |\mathrm{comp}(\mathrm{plat}(b))| \le n$. Each component $\gamma$ has even graph length $2L_\gamma$ ($L_\gamma \ge 1$, $\sum_\gamma L_\gamma = n$). Orient each cycle $\gamma$ as
$$p_1 \xrightarrow{\mathrm{bot}} p_1' \xrightarrow{\mathrm{top}} p_2 \xrightarrow{\mathrm{bot}} p_2' \xrightarrow{\mathrm{top}} \cdots \xrightarrow{\mathrm{bot}} p_{L_\gamma}' \xrightarrow{\mathrm{top}} p_{L_\gamma+1} := p_1.$$
Define the global sign exponent (depending only on $b$):
$$\sigma(b) := \sum_{\gamma} \sum_{\ell=1}^{L_\gamma} \big(\mathbf{1}[p_\ell \text{ odd}] + \mathbf{1}[\pi(p_\ell') \text{ even}]\big) \pmod 2.$$
(Reversing a cycle's orientation replaces the summand by $\mathbf{1}[p_\ell' \text{ odd}] + \mathbf{1}[\pi(p_\ell) \text{ even}]$, whose sum with the original summand is $2 \equiv 0 \pmod 2$, so $\sigma(b)$ is orientation-independent.)

For any initial paired flux tuple $\vec{c}_{\mathrm{init}} = (c_1, c_1^{-1}, \dots, c_n, c_n^{-1})$ with $(c_1, \dots, c_n) \in C^n$, evolve fluxes and strand conjugators $A_p(\vec{c}) \in G$ (initially $A_p = e$) along $b$ from bottom to top:
- at $\sigma_i$: if strands $s_1, s_2$ occupy positions $i, i+1$ with fluxes $f_1, f_2$, replace $(f_1, f_2) \mapsto (f_2, f_2 f_1 f_2^{-1})$, swap $(s_1, s_2) \mapsto (s_2, s_1)$, and left-multiply $A_{s_1} \leftarrow f_2 A_{s_1}$;
- at $\sigma_i^{-1}$: replace $(f_1, f_2) \mapsto (f_1^{-1} f_2 f_1, f_1)$, swap $(s_1, s_2) \mapsto (s_2, s_1)$, and left-multiply $A_{s_2} \leftarrow f_1^{-1} A_{s_2}$.

Let $\vec{c}' = (c_1', \dots, c_{2n}')$ be the final flux tuple at the top. Call $\vec{c}$ *top-paired* if $c'_{2k} = (c'_{2k-1})^{-1}$ for all $k = 1, \dots, n$. For each top-paired $\vec{c}$ and each component $\gamma$, define
$$W_\gamma(\vec{c}) := \prod_{\ell=1}^{L_\gamma} A_{p_\ell}(\vec{c})\, A_{p_\ell'}(\vec{c})^{-1} \in G$$
(multiplied left-to-right from $\ell = 1$ to $L_\gamma$).

**Theorem 1 (Exact Holonomy–Character Formula).**
1. For every top-paired $\vec{c}$ and every component $\gamma$, $W_\gamma(\vec{c})$ commutes with $c'_{\pi(p_1)}$. Hence for **any** element $u_\gamma \in G$ satisfying $u_\gamma h u_\gamma^{-1} = c'_{\pi(p_1)}$, we have $w_\gamma(\vec{c}) := u_\gamma^{-1} W_\gamma(\vec{c}) u_\gamma \in Z(h)$, and $\chi_\rho(w_\gamma(\vec{c}))$ is independent of the choice of $u_\gamma$.
2. In particular, if $c_j = g_j h g_j^{-1}$ for arbitrary $g_j \in G$ and we set $B_{2j-1} := g_j$, $B_{2j} := g_j s$, then $u_\gamma := A_{p_1}(\vec{c}) B_{p_1}$ satisfies $u_\gamma h u_\gamma^{-1} = c'_{\pi(p_1)}$ (**no transversal computation $T_h$ is needed**).
3. The normalized plat invariant equals
   $$\mathrm{Pl}_\Lambda(b) = \nu_\Lambda^{\sigma(b)}\, d_\rho^{c_{\mathrm{link}}(b) - n}\, \frac{1}{|C|^n} \sum_{\substack{(c_1, \dots, c_n) \in C^n \\ \vec{c}' \text{ top-paired}}} \prod_{\gamma \in \mathrm{comp}(\mathrm{plat}(b))} \frac{\chi_\rho\big(w_\gamma(\vec{c})\big)}{d_\rho}. \tag{6}$$

*Proof.*
By induction on the braid crossings using (1)–(2), the flux of strand $p$ satisfies $c'_{\pi(p)} = A_p(\vec{c})\, c_p\, A_p(\vec{c})^{-1}$, and the cocycle factors telescope to a single centralizer element $g_p(\vec{c}) = t_{c'_{\pi(p)}}^{-1} A_p(\vec{c})\, t_{c_p} \in Z(h)$, so strand $p$'s internal register is multiplied by $M_p := \rho(g_p(\vec{c}))$.

Contracting $U_b|\alpha\rangle$ with $\langle\alpha|$ enforces top pairing $c'_{2k} = (c'_{2k-1})^{-1}$ and factorizes the internal $V_\rho$ index contractions into one trace per cycle $\gamma$. Along bottom edge $p \to p'$ with partner fluxes $c_p, c_{p'} = c_p^{-1}$:
- if $p$ is even and $p'$ odd, ket $|\Phi\rangle$ inserts $\sum_{a,b} (W_{c_{p'}})_{a,b}|e_b\rangle_{p'}|e_a\rangle_p$, giving matrix $M_p W_{c_{p'}} M_{p'}^T$ from the top index of $p$ to the top index of $p'$;
- if $p$ is odd and $p'$ even, we get the transpose $M_p W_{c_p}^T M_{p'}^T = \nu_\Lambda M_p W_{c_{p'}} M_{p'}^T$ by Lemma 1(2).

Along top edge $q \to q'$ (with $\pi(q), \pi(q')$ a top pair), bra $\langle\Phi|$ contracts $\sum_{a',b'} (\overline{W_{d}})_{b',a'}\langle e_{a'}|_{q_L}\langle e_{b'}|_{q_R}$ where $d = c'_{2k-1}$:
- if $\pi(q)$ is odd, this inserts $W_{c'_{\pi(q)}}^\dagger$;
- if $\pi(q)$ is even, this inserts $\overline{W_{c'_{\pi(q')}}} = (W_{c'_{\pi(q')}}^T)^\dagger = \nu_\Lambda W_{c'_{\pi(q)}}^\dagger$ by Lemma 1(2).

Collecting all factors of $\nu_\Lambda$ yields $\nu_\Lambda^{\sigma(b)}$. For each component $\gamma$, the remaining trace is
$$\mathrm{Tr}\!\left(\prod_{\ell=1}^{L_\gamma} M_{p_\ell}\, W_{c_{p_\ell'}}\, M_{p_\ell'}^T\, W_{c'_{\pi(p_\ell')}}^\dagger\right).$$
Write $c := c_{p_\ell'}$ (so $c^{-1} = c_{p_\ell}$) and $c' := c'_{\pi(p_\ell')}$ (so $(c')^{-1} = c'_{\pi(p_{\ell+1})}$). Since $M_{p_\ell'}^T = \overline{\rho(g_{p_\ell'}^{-1})}$, Eq. (3) cancels $U_0$ and $U_0^{-1}$ identically:
$$W_c\, M_{p_\ell'}^T\, W_{c'}^\dagger = \rho\!\left(t_{c^{-1}}^{-1} t_c s \cdot s^{-1} g_{p_\ell'}^{-1} s \cdot s^{-1} t_{c'}^{-1} t_{(c')^{-1}}\right) = \rho\!\left(t_{c^{-1}}^{-1} t_c (t_c^{-1} A_{p_\ell'}^{-1} t_{c'}) t_{c'}^{-1} t_{(c')^{-1}}\right) = \rho\!\left(t_{c_{p_\ell}}^{-1} A_{p_\ell'}^{-1} t_{c'_{\pi(p_{\ell+1})}}\right).$$
Left-multiplying by $M_{p_\ell} = \rho(t_{c'_{\pi(p_\ell)}}^{-1} A_{p_\ell} t_{c_{p_\ell}})$ cancels $t_{c_{p_\ell}}$ and gives
$$M_{p_\ell}\, W_{c_{p_\ell'}}\, M_{p_\ell'}^T\, W_{c'_{\pi(p_\ell')}}^\dagger = \rho\!\left(t_{c'_{\pi(p_\ell)}}^{-1}\, A_{p_\ell} A_{p_\ell'}^{-1}\, t_{c'_{\pi(p_{\ell+1})}}\right).$$
Multiplying around $\ell = 1, \dots, L_\gamma$ cancels every intermediate transversal element $t_{c'_{\pi(p_\ell)}}$, yielding $\chi_\rho(t_{c'_{\pi(p_1)}}^{-1} W_\gamma(\vec{c}) t_{c'_{\pi(p_1)}})$.

To verify (1): for each $\ell$, using $c'_{2k} = (c'_{2k-1})^{-1}$ and $c_{p_\ell'} = c_{p_\ell}^{-1}$,
$$(A_{p_\ell} A_{p_\ell'}^{-1})\, c'_{\pi(p_{\ell+1})}\, (A_{p_\ell} A_{p_\ell'}^{-1})^{-1} = A_{p_\ell} \big(A_{p_\ell'}^{-1} (c'_{\pi(p_\ell')})^{-1} A_{p_\ell'}\big) A_{p_\ell}^{-1} = A_{p_\ell} c_{p_\ell} A_{p_\ell}^{-1} = c'_{\pi(p_\ell)}.$$
Composing from $\ell = L_\gamma$ down to $1$ shows $W_\gamma(\vec{c}) c'_{\pi(p_1)} W_\gamma(\vec{c})^{-1} = c'_{\pi(p_1)}$. If $u_\gamma h u_\gamma^{-1} = c'_{\pi(p_1)}$, then $u_\gamma^{-1} W_\gamma(\vec{c}) u_\gamma \in Z(h)$ and $t_{c'_{\pi(p_1)}}^{-1} u_\gamma \in Z(h)$, so $t_{c'_{\pi(p_1)}}^{-1} W_\gamma(\vec{c}) t_{c'_{\pi(p_1)}}$ and $u_\gamma^{-1} W_\gamma(\vec{c}) u_\gamma$ are conjugate in $Z(h)$ and have identical $\chi_\rho$. Part (2) follows because $B_{2j-1} h B_{2j-1}^{-1} = c_j$ and $B_{2j} h B_{2j}^{-1} = g_j h^{-1} g_j^{-1} = c_j^{-1}$, so $(A_{p_1} B_{p_1}) h (A_{p_1} B_{p_1})^{-1} = c'_{\pi(p_1)}$. Finally, dividing by the normalization $|C|^n d_\rho^n$ and rewriting $d_\rho^{-n} = d_\rho^{c_{\mathrm{link}}(b) - n} d_\rho^{-c_{\mathrm{link}}(b)}$ yields (6). $\square$

---

## 3. Theorem 2: Component-Count Bound & Black-Box $\mathsf{BPP}$ Reduction

**Theorem 2.** Let $\Lambda = ([h], \rho)$ be any self-conjugate irreducible representation of $D(G)$, $b \in B_{2n}$ of length $m$, and $\epsilon \in (0, 1)$.
1. **Universal component-count bound.** Since $|\chi_\rho(w)| \le d_\rho$ for every $w \in Z(h)$ and $c_{\mathrm{link}}(b) \le n$,
   $$|\mathrm{Pl}_\Lambda(b)| \le d_\rho^{c_{\mathrm{link}}(b) - n}. \tag{7}$$
   In particular, whenever $n - c_{\mathrm{link}}(b) \ge \log(1/\epsilon)/\log d_\rho$ (and for **every** non-pair-preserving braid, i.e., $c_{\mathrm{link}}(b) < n$, whenever $d_\rho > 1/\epsilon$), outputting $0$ deterministically is an exact $\epsilon$-additive approximation.
2. **Pure charges ($h = e$).** For every finite group $G$ and every self-conjugate irrep $\rho$ of $G$,
   $$\mathrm{Pl}_{([e], \rho)}(b) = \nu_\Lambda^{\sigma(b)}\, d_\rho^{c_{\mathrm{link}}(b) - n}, \tag{8}$$
   computable in deterministic polynomial time (given $d_\rho$ and $\nu_\Lambda$).
3. **Black-box $\mathsf{BPP}$ reduction to normalized centralizer characters.** Suppose we can: (i) multiply, invert, and compare elements of $G$ in $\mathrm{poly}(\log|G|)$ time; (ii) sample uniformly from $G$ (up to TV error $\le \frac{1}{32 K n}$) in $\mathrm{poly}(\log|G|, \log(n/\epsilon))$ time; (iii) obtain $s \in G$ with $shs^{-1} = h^{-1}$ and $\nu_\Lambda \in \{+1, -1\}$; and (iv) for any $w \in Z(h)$, $\epsilon' > 0$, $\delta' > 0$, compute a randomized estimate $\widehat{\chi}(w)$ (clamped to the unit disk) satisfying $\Pr[|\widehat{\chi}(w) - \chi_\rho(w)/d_\rho| > \epsilon'] \le \delta'$ in time $\mathrm{poly}(|[\mathrm{label}]|, \log|G|, 1/\epsilon', \log(1/\delta'))$. Then $\mathrm{Pl}_\Lambda(b)$ can be estimated to additive error $\epsilon$ with failure probability $< 1/4$ in time $\mathrm{poly}(m, n, |[\mathrm{label}]|, \log|G|, 1/\epsilon)$.

   *Stronger unbiased variant:* If for each $w \in Z(h)$ one can efficiently sample a complex random variable $Y(w)$ with $|Y(w)| \le 1$ and $\mathbb{E}[Y(w)] = \chi_\rho(w)/d_\rho$ (up to numerical precision $\epsilon/(8n)$), then taking $K = \lceil 8 \epsilon^{-2} \ln 32 \rceil$ independent flux samples $\vec{c}^{(r)}$ and setting
   $$Z_r = \nu_\Lambda^{\sigma(b)}\, d_\rho^{c_{\mathrm{link}}(b) - n}\, \mathbf{1}[(\vec{c}^{(r)})' \text{ top-paired}] \prod_{\gamma=1}^{c_{\mathrm{link}}(b)} Y_\gamma(w_\gamma(\vec{c}^{(r)}))$$
   yields $|Z_r| \le 1$ and $|\mathbb{E}[Z_r] - \mathrm{Pl}_\Lambda(b)| \le \epsilon/8$; averaging $K$ samples achieves additive error $\epsilon$ with failure probability $< 1/4$ by Hoeffding's inequality.

*Proof.*
(1) Immediate from (6) since every term has modulus $\le d_\rho^{c_{\mathrm{link}}(b)-n}$ and the number of top-paired tuples is $\le |C|^n$.
(2) When $h = e$, $C = \{e\}$, every $A_p = e$, every $W_\gamma = e$, $\vec{c}' = (e,\dots,e)$ is always top-paired, and $\chi_\rho(e)/d_\rho = 1$.
(3) Sampling $g_j \sim \mathrm{Unif}(G)$ and setting $c_j = g_j h g_j^{-1}$ yields an exact uniform sample from $C$ (every $c \in C$ has exactly $|Z(h)|$ preimages). Choose $K = \lceil 16\epsilon^{-2}\ln 32 \rceil$, set $\epsilon' = \epsilon/(4n)$ and $\delta' = 1/(32Kn)$. By telescoping on unit-disk complex numbers, $|\prod_{\gamma=1}^{c_{\mathrm{link}}} \widehat{\chi}(w_\gamma) - \prod_{\gamma=1}^{c_{\mathrm{link}}} \chi_\rho(w_\gamma)/d_\rho| \le c_{\mathrm{link}}\epsilon' \le \epsilon/4$ whenever all $c_{\mathrm{link}}$ estimates succeed. Multiplying by $d_\rho^{c_{\mathrm{link}}-n} \le 1$ preserves the error bound. By union bound, the probability that any character estimate or any uniform $G$-sample fails is at most $K n \delta' + K n \cdot \frac{1}{32Kn} = 1/16$. For the exact expectation $\mu_r$ of the true integrand $Z_r^* \in \mathbb{D}$, Hoeffding's inequality applied separately to $\mathrm{Re}$ and $\mathrm{Im}$ (each in $[-1,1]$) at threshold $\frac{3\epsilon}{4\sqrt{2}}$ gives $\Pr[|\frac{1}{K}\sum Z_r^* - \mathrm{Pl}_\Lambda(b)| > 3\epsilon/4] \le 4\exp(-K (3\epsilon/4)^2 / 4) = 4\cdot 32^{-9/4} < 1/16$. Total failure probability $\le 1/16 + 1/16 = 1/8 < 1/4$ and total error $\le 3\epsilon/4 + \epsilon/4 = \epsilon$. The unbiased variant follows similarly (cf. the probabilistic simulation framework of [VdN11]) since the product of conditionally independent random variables in $\mathbb{D}$ has $|Z_r| \le 1$ and expectation equal to the product of expectations, and rounding each factor to additive error $\epsilon/(8n)$ shifts the product by at most $\epsilon/8$; for $K = \lceil 8\epsilon^{-2}\ln 32\rceil$, Hoeffding at threshold $\frac{7\epsilon}{8\sqrt{2}}$ gives $4\exp(-K (7\epsilon/8)^2 / 4) = 4\cdot 32^{-49/32} \approx 0.0198 < 1/16$, so adding the $1/16$ abort bound yields failure probability $< 1/8 < 1/4$. $\square$

*(Remark: For any group family with super-polynomial $d_\rho$, part (1) implies that non-trivial additive estimation occurs **only** on pair-preserving braids with $c_{\mathrm{link}}(b) = n$, where $\mathrm{plat}(b)$ is an $n$-component link of 1-bridge unknots and $\mathrm{Pl}_\Lambda(b)$ is a global sign $\nu_\Lambda^{\sigma(b)}$ times the flux-averaged product of $n$ normalized centralizer characters $\chi_\rho(w_\gamma(\vec{c}))/d_\rho$.)*

---

## 4. Theorem 3: Unconditional $\mathsf{BPP}$ Containment for Polynomial-Dimension Centralizer Irreps

**Theorem 3.** Suppose a family of finite groups $G$ has efficient group operations, efficient uniform sampling, and a self-conjugate irrep $\Lambda = ([h], \rho)$ (with $s \in G$ satisfying $shs^{-1}=h^{-1}$) such that $d_\rho = \mathrm{poly}(m, n, \log|G|, 1/\epsilon)$ and matrix entries of $\rho(z)$ are computable in time $\mathrm{poly}(|[\mathrm{label}]|, \log|G|, 1/\epsilon)$. If $Z(h)$ is also uniformly samplable (or $\nu_\Lambda$ is supplied in the label), then additive $\epsilon$-estimation of $\mathrm{Pl}_\Lambda(b)$ is in $\mathsf{BPP}$.

*Proof.*
For any $w \in Z(h)$, $\chi_\rho(w)/d_\rho = d_\rho^{-1}\sum_{a=1}^{d_\rho} \rho(w)_{aa}$ is computable in deterministic time $\mathrm{poly}(d_\rho, |[\mathrm{label}]|, \log|G|, 1/\epsilon)$. If $\nu_\Lambda$ is not supplied, note that in Eq. (4) we know $\nu_\Lambda \in \{+1, -1\}$ is real, and each sample $\mathrm{Re}\,\chi_\rho((sz)^2)$ lies in $[-d_\rho, d_\rho]$ (range $2d_\rho$). Drawing $K_{\mathrm{FS}} = \lceil 8 d_\rho^2 \ln 32 \rceil$ samples from $Z(h)$ (each up to TV error $\le \frac{1}{32 K_{\mathrm{FS}}}$) estimates $\nu_\Lambda$ to error $< 1/2$ with Hoeffding failure probability $\le 2\exp(-2 K_{\mathrm{FS}}(1/2)^2/(2d_\rho)^2) \le 1/16$, plus union-bound TV error $\le 1/32$, recovering $\nu_\Lambda$ exactly in $\mathrm{poly}(d_\rho, \log|G|)$ time. Combining with Theorem 2(3) (failure probability $\le 1/8$) gives total failure probability $\le 1/16 + 1/32 + 1/8 = 7/32 < 1/4$. $\square$

**Immediate corollaries (all in $\mathsf{BPP}$, resolving the $\mathrm{poly}$-dim regime unconditionally):**
1. **All 1D centralizer irreps and all groups with abelian centralizers**, including all abelian groups, all dihedral groups $D_N$, all generalized quaternion/dicyclic groups $\mathrm{Dic}_N$, and **the entire metacyclic family $G = \mathbb{Z}_p \rtimes_\alpha \mathbb{Z}_q$** from [KR15] Sec. 7.2 for **all** primes $p$, **all** divisors $q \mid (p-1)$ (prime or composite, even exponentially large!), and **all** faithful homomorphisms $\alpha$ ($\alpha^q \equiv 1 \pmod p$):
   - For $(a, b) = (0, 0)$: pure charge, Theorem 2(2) gives exact $\mathsf{P}$.
   - For $b \neq 0$: $(a,b)(x,y) = (x,y)(a,b) \iff x(\alpha^b - 1) \equiv a(\alpha^y - 1) \pmod p$. Since $\alpha$ is faithful, $\alpha^b \not\equiv 1 \pmod p$, so $x$ is uniquely determined by $y$, and $(x,y) \mapsto y$ is an isomorphism $Z(a,b) \cong \mathbb{Z}_q$ (abelian, $d_\rho = 1$).
   - For $b = 0, a \neq 0$: $Z(a,0) = \mathbb{Z}_p$ (abelian, $d_\rho = 1$).
   - Uniform sampling of $G$ and $Z(h)$ is elementary via rejection sampling on $\mathbb{Z}_p \times \mathbb{Z}_q$ (or $\mathbb{Z}_p, \mathbb{Z}_q$). (Also note: for odd prime $q$, no non-identity element of $\mathbb{Z}_p \rtimes_\alpha \mathbb{Z}_q$ is conjugate to its inverse, so only $([e], \mathbf{1})$ is self-conjugate; for even $q$, e.g. $q=2$ giving $D_p$, all non-identity self-conjugate irreps have $d_\rho = 1$.)
2. **All semidirect products $A \rtimes B$ with $A$ abelian and $|B| = \mathrm{poly}(\log|G|)$** (by Clifford theory, every irrep of any subgroup of $A \rtimes B$ has $d_\rho \le |B| = \mathrm{poly}$), and **all fixed finite groups $G$** for arbitrary irreps $\rho$ (extending [KR15] Theorem 3 from fluxons to all irreps).

---

## 5. Theorem 4: Unconditional $\mathsf{BPP}$ Simulation for All of $D(S_N)$

Recall [KR15] Sec. 3.3.1 gives an efficient uniform QFT over $D(S_N)$, making $S_N$ the paper's flagship growing non-abelian family with exponentially large non-abelian centralizer irreps ($\log|S_N| = \Theta(N \log N)$).

**Theorem 4.** For all $N \ge 1$, all irreducible representations $\Lambda = ([h], \rho)$ of $D(S_N)$ (represented by $h \in S_N$ and the Clifford-theory label of $\rho$ described below), all braids $b \in B_{2n}$ of length $m$, and all $\epsilon \in (0,1)$:
1. Every irreducible representation $\Lambda$ of $D(S_N)$ is **self-conjugate with Frobenius–Schur indicator $\nu_\Lambda = +1$**.
2. Estimating $\mathrm{Pl}_\Lambda(b)$ to additive error $\epsilon$ with failure probability $< 1/4$ is in **$\mathsf{BPP}$**, in worst-case time $\mathrm{poly}(m, n, N, 1/\epsilon)$.

*Proof.*
Let $h \in S_N$ have $c_k$ cycles of length $k$ ($\sum_k k c_k = N$). Order the cycles of $h$ canonically as $W_{k,r} = (r_1, r_2, \dots, r_k)$ with $h(r_t) = r_{t+1 \bmod k}$ ($r = 1, \dots, c_k$). As shown in [KR15] Sec. 3.3.1,
$$Z_{S_N}(h) \cong \prod_{k : c_k \ge 1} Z_k, \qquad Z_k := S_{c_k} \wr \mathbb{Z}_k = S_{c_k} \ltimes \mathbb{Z}_k^{c_k},$$
where $w \in Z_k$ is uniquely specified by $(z, \pi) \in \mathbb{Z}_k^{c_k} \times S_{c_k}$ acting as $w(r_t) = (\pi(r))_{t + z_r \bmod k}$, readable from $w$ in $O(N)$ time. The multiplication rule is $(z^{(1)}, \pi^{(1)})(z^{(2)}, \pi^{(2)}) = (z', \pi^{(1)}\pi^{(2)})$ with $z'_r = z^{(2)}_r + z^{(1)}_{\pi^{(2)}(r)} \bmod k$.

By Clifford theory ([KR15] Sec. 3.3.1), every irrep $\rho$ of $Z_{S_N}(h)$ is a tensor product $\rho = \bigotimes_{k : c_k \ge 1} \rho_k$, where each $\rho_k$ is determined by multiplicities $(m_0, \dots, m_{k-1})$ summing to $c_k$ (fixing the canonical character $\omega$ with $m_a$ coordinates equal to $a \in \mathbb{Z}_k$, inertia group $W_\omega = S_\omega \ltimes \mathbb{Z}_k^{c_k}$, $S_\omega \cong \prod_{a=0}^{k-1} S_{m_a}$) and partitions $\lambda = (\lambda^{(0)}, \dots, \lambda^{(k-1)})$ with $\lambda^{(a)} \vdash m_a$:
$$\rho_k = \mathrm{Ind}_{W_\omega}^{Z_k}(\omega \otimes \lambda), \qquad d_{\rho_k} = |T_k| \prod_{a=0}^{k-1} d_{\lambda^{(a)}}, \qquad |T_k| = \frac{c_k!}{\prod_{a=0}^{k-1} m_a!}.$$
Here $T_k$ is identified with the set of colorings $f : \{1, \dots, c_k\} \to \{0, \dots, k-1\}$ having $|f^{-1}(a)| = m_a$. Choosing a canonical permutation $\tau_f \in S_{c_k}$ mapping the base coloring $f_0$ to $f$ (so $f(\tau_f(j)) = f_0(j)$), we have $(z, \pi)(0, \tau_f) = (0, \tau_{\pi f})(z', \pi')$ where $(\pi f)(\pi(r)) = f(r)$, $\pi' = \tau_{\pi f}^{-1}\pi\tau_f \in S_\omega$, and $z'_j = z_{\tau_f(j)}$. Thus in the orthonormal basis $|f, v\rangle$ (with each $\lambda^{(a)}$ realized in Young's real orthogonal form):
$$\rho_k(z, \pi)\, |f, v\rangle = \left(\prod_{r=1}^{c_k} e^{2\pi i f(r) z_r / k}\right) |\pi f,\, \lambda(\tau_{\pi f}^{-1} \pi \tau_f)\, v\rangle. \tag{9}$$

**Proof of (1) ($\Lambda$ self-conjugate and $\nu_\Lambda = +1$).**
Define $s = \prod_k s_k \in S_N$ where $s_k(r_t) = r_{k+1-t}$ reverses every $k$-cycle in place. Then $s^2 = e$, $s h s^{-1} = h^{-1}$, and for every $(z, \pi) \in Z_k$ we check directly: $(s_k (z,\pi) s_k^{-1})(r_t) = s_k((\pi(r))_{k+1-t+z_r}) = (\pi(r))_{t-z_r}$, so $s_k^{-1}(z,\pi)s_k = (-z, \pi)$. Since Young's orthogonal representation $\lambda$ is **real**, taking the complex conjugate of (9) gives
$$\overline{\rho_k(z, \pi)} = \rho_k(-z, \pi) = \rho_k\big(s_k^{-1}(z,\pi)s_k\big) \qquad \forall (z,\pi) \in Z_k.$$
Hence on $\rho = \bigotimes_k \rho_k$, Eq. (3) holds with $U_0 = I_{d_\rho}$! Therefore every $\Lambda$ is self-conjugate, and since $s^2 = e$, Eq. (4) gives $I_{d_\rho}^T = (+1)\rho(e) I_{d_\rho}$, i.e., **$\nu_\Lambda = +1$**.

**Proof of (2) ($\mathsf{BPP}$ algorithm).**
Taking the trace of (9) over $|f, v\rangle$ yields the exact induced normalized character formula:
$$\frac{\chi_{\rho_k}(z, \pi)}{d_{\rho_k}} = \frac{1}{|T_k|} \sum_{f \in T_k} \mathbf{1}[\pi f = f] \left(\prod_{r=1}^{c_k} e^{2\pi i f(r) z_r / k}\right) \prod_{a : m_a > 0} \frac{\chi_{\lambda^{(a)}}(\pi|_{f^{-1}(a)})}{d_{\lambda^{(a)}}}, \tag{10}$$
since when $\pi f = f$, $\tau_{\pi f}^{-1}\pi\tau_f = \tau_f^{-1}\pi\tau_f$ restricts on $f_0^{-1}(a)$ to a permutation conjugate in $S_{m_a}$ to $\pi|_{f^{-1}(a)}$.

For each symmetric group factor $\chi_\lambda(\mu)/d_\lambda$ ($\lambda, \mu \vdash m$), Roichman's rule (quoted as Theorem 1 in Jordan, `arXiv:0811.0562`; note the minor upper-limit typo `$1 \le i \le k$` there for `$1 \le i \le m-1$`) writes
$$\frac{\chi^\lambda_\mu}{d_\lambda} = \frac{1}{|\mathrm{SYT}(\lambda)|} \sum_{Q \in \mathrm{SYT}(\lambda)} W_\mu(Q), \qquad W_\mu(Q) = \prod_{\substack{1 \le i \le m-1 \\ i \notin B(\mu)}} f_\mu(i, Q) \in \{-1, 0, +1\}, \tag{11}$$
where $B(\mu) = \{\mu_1 + \cdots + \mu_t : 1 \le t \le \ell(\mu)\}$ and
$$f_\mu(i, Q) = \begin{cases} -1 & \text{if } i+1 \text{ lies strictly below (southwest of) } i \text{ in } Q, \\ 0 & \text{if } i+1 \text{ is not strictly below } i,\; i+1 \notin B(\mu),\text{ and } i+2 \text{ is strictly below } i+1, \\ 1 & \text{otherwise.} \end{cases}$$
(In a standard Young tableau, consecutive entries satisfy $r_{i+1} > r_i \iff (r_{i+1} > r_i \text{ and } c_{i+1} \le c_i)$.)

Thus for any $w \in Z_{S_N}(h)$, we draw a single unbiased estimator $Y(w)$ with $|Y(w)| \le 1$ as follows: for each $k$ with $c_k \ge 1$, draw a uniform coloring $f_k \in T_k$ (Fisher–Yates shuffle of the array of $c_k$ colors with multiplicities $m_a$); if $\pi^{(k)} f_k \neq f_k$, output $Y(w) = 0$; otherwise, compute the phase $\prod_r e^{2\pi i f_k(r) z_r^{(k)} / k}$ to $O(\log(n N / \epsilon))$ bits, and for each $a$ with $m_a > 0$, sample one uniform $Q_a \in \mathrm{SYT}(\lambda^{(a)})$ using the Greene–Nijenhuis–Wilf (GNW) hook walk (at most $\sum_{t=1}^{m_a}(t-1) = O(m_a^2)$ hook jumps, since every jump strictly increases $r + c$) and compute $W_{\mu^{(a)}}(Q_a) \in \{-1, 0, +1\}$ in $O(m_a)$ time. Multiply the phases and weights across all $(k, a)$.

By (10) and (11), conditioned on $\vec{c}$, $\mathbb{E}[Y(w)] = \prod_k \chi_{\rho_k}(w_k)/d_{\rho_k} = \chi_\rho(w)/d_\rho$ (up to phase-rounding error $\le \epsilon/(8n)$) and $|Y(w)| \le 1$. Exact uniform sampling of $g_j \in S_N$ uses Fisher–Yates ($O(N)$ integer draws). Computing $d_\rho$ takes exact integer arithmetic of $O(N\log N)$ bits (using the hook-length formula for each $d_{\lambda^{(a)}}$), and we can output $0$ immediately if $c_{\mathrm{link}}(b) < n$ and $d_\rho > 1/\epsilon$. Bounding each uniform integer draw $\mathrm{Unif}([t])$ ($t \le N$) by rejection sampling over $O(\log(nN/\epsilon))$ retries uses $b_0 = O(\log N \cdot \log(nN/\epsilon))$ random bits and gives total worst-case failure probability $\le 1/16$ for any draw to abort. Maintaining the conjugate partition `cur'` alongside `cur` (giving $O(1)$ arm/leg lookup per hook jump) and a swap-delete array of active boxes yields $O(m_a^2)$ hook-walk time (vs. $O(m_a^3)$ if scanning cells naively). By the unbiased variant of Theorem 2(3) with $K = \lceil 8\epsilon^{-2}\ln 32\rceil$, the total worst-case runtime is $O(\epsilon^{-2}(mN + nN^2)\,\mathrm{polylog}(n, N, 1/\epsilon))$ and failure probability is $< 1/4$. $\square$

---

## 6. Theorem 5: Additional Growing Families in $\mathsf{BPP}$

1. **Wreath products $S_c \wr \mathbb{Z}_k$ for arbitrary $k$ (including exponentially large $k$, $\log k = \mathrm{poly}$):** Let $h = (z, \pi) \in G = S_c \wr \mathbb{Z}_k = S_c \ltimes \mathbb{Z}_k^c$. Decomposing $\pi$ into disjoint cycles $\gamma$, each cycle of length $l$ carries a conjugacy-invariant holonomy $a(\gamma) := \sum_{r \in \gamma} z_r \in \mathbb{Z}_k$. Conjugating inside $\mathbb{Z}_k^c$ puts each cycle of type $(l, a)$ into canonical form $h_0$ with $z_{r_0} = \cdots = z_{r_{l-2}} = 0$ and $z_{r_{l-1}} = a$, so $h_0^l = g_1^a$ where $g_1 = ((1,\dots,1), \mathrm{id})$ has order $k$ and commutes with $h_0$. A direct check shows that the single-cycle centralizer is the finite abelian group
   $$E_{l,a} = \langle g_1, h_0 \rangle \cong (\mathbb{Z}_k \times \mathbb{Z}_{kl}) / \langle (a, -l) \rangle$$
   of order $kl \le ck$ (at most 2 cyclic factors; e.g., in $S_2 \wr \mathbb{Z}_4$, $E_{2,1} \cong \mathbb{Z}_8$ while $E_{2,0} \cong \mathbb{Z}_2 \times \mathbb{Z}_4$, and in $S_4 \wr \mathbb{Z}_4$, $Z((1,0,1,0),(01)(23)) \cong S_2 \wr \mathbb{Z}_8$). Letting $r_{l,a}$ be the number of cycles of type $(l, a)$ ($\sum_{l,a} l r_{l,a} = c$), the full centralizer is
   $$Z_{S_c \wr \mathbb{Z}_k}(h) \cong \prod_{l, a : r_{l,a} \ge 1} \big(S_{r_{l,a}} \wr E_{l,a}\big).$$
   For any finite abelian group $A$ of order $\le ck$ (with efficiently computable characters $\chi_\alpha$ for $\alpha \in \widehat{A}$), Clifford theory on $S_r \wr A = S_r \ltimes A^r$ yields the exact analogue of Eq. (10): irreps are labeled by sparse multiplicities $\{(\alpha, m_\alpha) : \alpha \in \widehat{A}, m_\alpha > 0\}$ ($\sum_\alpha m_\alpha = r$, at most $r$ nonzero entries) and partitions $\lambda^{(\alpha)} \vdash m_\alpha$, and
   $$\frac{\chi_\rho(x, \pi)}{d_\rho} = \frac{1}{|T|} \sum_{f \in T} \mathbf{1}[\pi f = f] \left(\prod_{j=1}^r \chi_{f(j)}(x_j)\right) \prod_{\alpha : m_\alpha > 0} \frac{\chi_{\lambda^{(\alpha)}}(\pi|_{f^{-1}(\alpha)})}{d_{\lambda^{(\alpha)}}}. \tag{10'}$$
   For $A = E_{l,a} \cong (\mathbb{Z}_k \times \mathbb{Z}_{kl})/\langle(a, -l)\rangle$, $\widehat{E_{l,a}}$ consists of pairs $(u, v) \in \mathbb{Z}_k \times \mathbb{Z}_{kl}$ with $v \equiv u a \pmod k$ and $\chi_{u,v}(g_1^b h_0^d) = e^{2\pi i (ub/k + vd/(kl))}$, computable in $O(\mathrm{polylog}(ck))$ time. Note that converting any $w \in Z(h)$ to canonical coordinates $(x, \pi)$ requires only $O(c\,\mathrm{polylog}(k))$ arithmetic mod $k$. Hence by the same Fisher–Yates + GNW hook-walk + Roichman estimator and Theorem 2(3), $\mathrm{Pl}_\Lambda(b) \in \mathsf{BPP}$ in time $\mathrm{poly}(m, n, c, \log k, 1/\epsilon)$ for any self-conjugate $\Lambda$ given $s$ and $\nu_\Lambda \in \{\pm 1\}$ (or unconditionally for $|\mathrm{Pl}_\Lambda(b)|$).
   *(Remark on iterated non-abelian wreath products:* Centralizers of $S_c \wr H$ for non-abelian $H$ do **not** stay inside the class generated by abelian groups, symmetric groups, and wreath products: for example, in $S_2 \wr S_4$, the element $h = (((01)(23), e), (01))$ has non-abelian centralizer of order $16$ with $|Z(Z(h))| = 4$ — the Pauli central product $D_4 *_{\mathbb{Z}_2} \mathbb{Z}_4$. Extending Eq. (10') to iterated non-abelian wreath products would require closing the class under central products $E_{k,a} = (Z_H(a) \times \mathbb{Z}_{k\cdot\mathrm{ord}(a)})/\langle(a, -k)\rangle$, which we do not pursue here.)
2. **Extraspecial / Heisenberg groups $H_{2k+1}(\mathbb{F}_p)$ (any prime $p$, any $k \ge 1$; for $p = 2$, the $+$-type extraspecial group):** Elements are $(x, y, z) \in \mathbb{F}_p^k \times \mathbb{F}_p^k \times \mathbb{F}_p$ with $(x,y,z)(x',y',z') = (x+x', y+y', z+z' + x\cdot y')$. For every $h \in H_{2k+1}(\mathbb{F}_p)$, the centralizer $Z(h)$ satisfies $[Z(h), Z(h)] \subseteq Z(G) = \{(0,0,z)\} \cong \mathbb{Z}_p \subseteq Z(Z(h))$ (since $|Z(G)| = p$). For any irreducible representation $\rho$ of $Z(h)$:
   - if $\rho|_{Z(G)}$ is trivial, then $\rho$ factors through the abelian group $Z(h)/Z(G)$, so $d_\rho = 1$ and $\chi_\rho(w)$ is a single root of unity computable in $\mathsf{P}$;
   - if $\rho|_{Z(G)}$ is nontrivial, then by Schur's lemma $\rho(c) = \zeta(c) I_{d_\rho}$ with $\zeta(c) \neq 1$ for every $c \in Z(G)\setminus\{e\}$. For any $w \in Z(h)\setminus Z(Z(h))$, pick $g \in Z(h)$ not commuting with $w$; then $gwg^{-1} = cw$ for some $c \in Z(G)\setminus\{e\}$, so $\chi_\rho(w) = \chi_\rho(gwg^{-1}) = \zeta(c)\chi_\rho(w) \implies \chi_\rho(w) = 0$. For $w \in Z(Z(h))$, Schur's lemma gives $\chi_\rho(w)/d_\rho = \psi(w)$, a single $p$-th (or $p^2$-th, for $p=2$) root of unity computable in $\mathsf{P}$ (even though $d_\rho = p^{k-1}$ or $p^k$ is exponentially large).
   - Moreover, $Z(Z(h)) = \langle h \rangle Z(G)$ (for non-central $h$) or $Z(G)$ (for central $h$), so membership $w \in Z(Z(h))$ is decidable in $O(k \log p)$ time. By Theorem 2(3), $\mathrm{Pl}_\Lambda(b) \in \mathsf{BPP}$ (given $s, \nu_\Lambda$; note that for $p = 2$ and real Pauli representation, $\nu_\Lambda = +1$, and for odd $p$ only $h = 0$ with $d_\rho = 1$ is self-conjugate!).
3. **Non-splitting sectors of $D(A_N)$ (alternating groups, arbitrary growing $N$):** Let $h \in A_N$, $H = Z_{S_N}(h)$, $K = Z_{A_N}(h) = H \cap A_N$ (index 1 or 2).
   - If $h$ has all distinct odd cycles, then $K = H = \prod_k \mathbb{Z}_k$ is abelian ($d_\rho = 1$), so Theorem 3 applies (given $\nu_\Lambda$, or estimating $|\mathrm{Pl}_\Lambda(b)|$).
   - If $h$ has at least one even cycle length $k$ with **odd multiplicity $c_k$**, then $\sigma_k$ (the product of all $c_k$ disjoint $k$-cycles of $h$, equal to $((1,\dots,1), \mathrm{id}) \in Z_k$ in the coordinates of Theorem 4) has $\mathrm{sgn}(\sigma_k) = (-1)^{(k-1)c_k} = -1$ and lies in the **center** $Z(H)$ (every element of $H$ permutes the $c_k$ $k$-cycles and shifts each by a power of itself, preserving $\sigma_k$). Hence $\sigma_k \in Z(H) \setminus K$, so no $H$-conjugacy class in $K$ splits in $K$: for any irrep $\rho_K$ of $K$ contained in $\rho|_K$ ($\rho$ an irrep of $H$), either $\rho|_K = \rho_K$, or $\rho|_K = \rho_+ \oplus \rho_-$ with $d_{\rho_\pm} = d_\rho/2$ and $\chi_{\rho_-}(w) = \chi_{\rho_+}(\sigma_k w \sigma_k^{-1}) = \chi_{\rho_+}(w) = \frac{1}{2}\chi_\rho(w)$. In both cases $\chi_{\rho_K}(w)/d_{\rho_K} = \chi_\rho(w)/d_\rho$ identically for all $w \in K$, so Theorem 4's estimator applies verbatim!
   - *(Why odd $c_k$ is necessary:* When an even cycle length $k$ has **even** multiplicity $c_k$, individual $k$-cycles need not commute with $K$. For example, in $A_5$ with $h = (01)(23)$ ($c_2 = 2$), $H = D_4$, $K = V_4$, and $\rho = 2_{D_4}$ splits as $\rho_+ \oplus \rho_-$ with $\chi_{\rho_\pm}((02)(13))/d = \pm 1 \neq 0 = \chi_\rho((02)(13))/d$; even the plat invariants differ on the Hopf link: $\mathrm{Pl}_{D(S_5)}(\Lambda) = +1/15$ vs. $\mathrm{Pl}_{D(A_5)}(\Lambda_\pm) = -1/15$.)
   - If every even cycle length $k$ has even multiplicity $c_k$ (including all-odd cycle types) and $\rho_K$ lies in a non-self-associate irrep $\rho$ of $H$ ($\rho \not\cong \rho \otimes \mathrm{sgn}$), then $\rho_K = \rho|_K$ and again $\chi_{\rho_K}(w)/d_{\rho_K} = \chi_\rho(w)/d_\rho$.
   - *Remaining $D(A_N)$ case:* Every even cycle length $k$ has even multiplicity $c_k$ and $\rho_K = \rho_\pm$ comes from a self-associate $\rho \cong \rho \otimes \mathrm{sgn}$ (noting that on $Z_k$, $\mathrm{sgn}(z, \pi) = \mathrm{sgn}(\pi)$ for odd $k$ so $\lambda^{(a)} = (\lambda^{(a)})'$ for all $a$, while $\mathrm{sgn}(z, \pi) = (-1)^{\sum_r z_r}$ for even $k$ so $m_{a+k/2} = m_a$ and $\lambda^{(a+k/2)} = \lambda^{(a)}$). This reduces via Theorem 2(3) to the character difference $\Delta_\rho(w) = \chi_{\rho_+}(w) - \chi_{\rho_-}(w)$ on splitting elements $w \in K$, which we leave open (together with computing $\nu_\Lambda$ for $D(A_N)$ in general).

---

## 7. Numerical Verification

Command to reproduce (single CPU core, ~15 s):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-006284/verify_plat_holonomy.py
```

```
=== [1] Direct matrix vs Holonomy-Character Formula (Theorem 1) ===
  S3    : |G|=  6, self-conj= 8 (nu=-1:  0), tests= 96, max_err=6.441e-15
  D4    : |G|=  8, self-conj=22 (nu=-1:  0), tests=264, max_err=1.488e-14
  D5    : |G|= 10, self-conj=16 (nu=-1:  0), tests=190, max_err=8.438e-15
  Q8    : |G|=  8, self-conj=22 (nu=-1:  8), tests=264, max_err=2.376e-14
  S4    : |G|= 24, self-conj=21 (nu=-1:  0), tests=240, max_err=1.977e-14
  A5    : |G|= 60, self-conj=22 (nu=-1:  0), tests=196, max_err=1.242e-14
  Z13:Z6: |G|= 78, self-conj=32 (nu=-1:  0), tests=340, max_err=1.532e-14

=== [2] Extraspecial 2-group H_5(F_2) character & FS check ===
  H_5(F_2): |G|=32, #classes=17, self-conj=184 (nu=-1: 0), all chi supported on Z(Z(h)) with |chi|=d, max_plat_err=4.885e-15

=== [3] Metacyclic Z_13 : Z_6 (order 78, composite q=6, alpha=4) ===
  Verified: ALL non-identity centralizers of Z_13 : Z_6 are abelian (d_rho = 1).

=== [4] Roichman Rule vs Murnaghan-Nakayama (S_1..S_7) ===
  S_1..S_7: 1, 4, 9, 25, 49, 121, 225 (total 434) (lam, mu) pairs exact match.

=== [5] GNW Hook-Walk Uniformity Test & Nonzero Normalized Character ===
  SYT(3, 2) (d=5, samples=10000): chi2=7.74, df=4, chi2/df=1.936
  SYT(3, 2, 1) (d=16, samples=32000): chi2=15.87, df=15, chi2/df=1.058
  SYT(4, 2, 1) (d=35, samples=70000): chi2=36.20, df=34, chi2/df=1.065
  S_15 lam=(8, 5, 2) mu=(2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1): exact=0.076923, est=0.063800, |err|=0.013123 (~1.32 sigma)
  S_15 lam=(6, 4, 3, 2) mu=(3, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1): exact=-0.000120, est=0.003500, |err|=0.003620 (~0.36 sigma)

=== [6] Wreath product S_c wr Z_k exact characters & nu_k = +1 ===
  S_2 wr Z_2: |W|= 8, #irreps= 5, max_char_err=8.882e-16, max_|nu-1|=6.123e-17
  S_2 wr Z_3: |W|=18, #irreps= 9, max_char_err=2.442e-15, max_|nu-1|=2.669e-16
  S_3 wr Z_2: |W|=48, #irreps=10, max_char_err=1.119e-15, max_|nu-1|=1.225e-16
  S_2 wr Z_4: |W|=32, #irreps=14, max_char_err=2.724e-15, max_|nu-1|=6.835e-16

=== [7] End-to-end Transversal-Free BPP Estimator for D(S_N) ===
  D(S_6) c_link=2 (8-cross): c_link=2, d_rho=3, exact=+0.111111-0.000000i, est=+0.108450-0.000000i, |err|=0.00266
  D(S_6) c_link=1 (3-cross): c_link=1, d_rho=3, exact=-0.022222+0.000000i, est=-0.022633+0.000000i, |err|=0.00041
  D(S_6) c_link=2 (Hopf): c_link=2, d_rho=3, exact=+0.111111-0.000000i, est=+0.108400-0.000000i, |err|=0.00271
  D(S_20) benchmark (|G|~2.4e18, d_rho=7,560, c_link=3, 4000 samples): est=+0.00000+0.00000i in 0.43s
  D(S_20) Hopf (d_rho=6,300, c_link=2, 4000 samples): est=+0.00000+0.00000i in 0.16s
  D(S_20) Hopf NONZERO h=(01) (d_rho=2,244, c_link=2, 10000 samples): exact=+0.302786, est=+0.295200-0.000000i, |err|=0.00759 in 2.41s

=== [6b] Ambient S_c wr Z_k centralizers & S_2 wr S_4 counterexample ===
  S_2 wr Z_4, h=((1,0),(01)): |Z|=8, abelian=True, element orders=[1, 2, 4, 4, 8, 8, 8, 8]
  S_2 wr Z_4, h=((0,0),(01)): |Z|=8, abelian=True, element orders=[1, 2, 2, 2, 4, 4, 4, 4]
  S_4 wr Z_4, h=((1,0,1,0),(01)(23)): |Z|=128, verified Z = <e1>x<e2> rtimes <tau> ~= S_2 wr Z_8
  S_2 wr S_4, h=(((01)(23),e),(01)): |Z|=16, abelian=False, |Z(Z)|=4 (central product D_4 *_Z2 Z_4)

=== [8] Alternating group D(A_N) splitting counterexample & non-splitting check ===
  COUNTEREXAMPLE A_5 h=(01)(23) (c_2=2 even): |H|=8, |K|=4, Pl_DS5(Hopf)=+0.066667 vs Pl_DA5(Hopf)=[-0.066667, -0.066667]
  POSITIVE A_6 h=(01)(2345) (c_2=1, c_4=1 odd): |H|=8, |K|=4, sigma_2=(01) in Z(H)\K verified.
  A_5 class {1: 5}: |C|= 1, |Z_A5|=60, odd_mult_even=False, distinct_odd=False
  A_5 class {1: 2, 3: 1}: |C|=20, |Z_A5|= 3, odd_mult_even=False, distinct_odd=False
  A_5 class {1: 1, 2: 2}: |C|=15, |Z_A5|= 4, odd_mult_even=False, distinct_odd=False
  A_5 class {5: 1}: |C|=12, |Z_A5|= 5, odd_mult_even=False, distinct_odd=True
  A_5 class {5: 1}: |C|=12, |Z_A5|= 5, odd_mult_even=False, distinct_odd=True

ALL CHECKS PASSED.
```
Full stdout saved in `submission/PC-006284/verify_output.txt`. *(Note: the first two $D(S_{20})$ runs benchmark runtime scaling for 10-transposition involutions, where random pairs rarely commute so the estimate is $0$; the third $D(S_{20})$ run tests a nonzero large-$N$ invariant with $h=(01)$, $\rho=\mathrm{sgn}\otimes(14,4)$, $d_\rho=2{,}244$, matching the exact analytic value $+0.302786$ to $0.00759$ in $2.41\,\mathrm{s}$.)*

*(Note on independent check of regular-representation embedding:* During derivation, we also verified directly for $Q_8$ ($h \in \{1,-1,i,j\}$) and $S_4$ ($h$ in all 5 conjugacy classes) that our induced action matches [KR15] Eq. (3.6) and $R = \sum_x x\otimes x^*$, and verified Yang–Baxter and Hilden-group invariance $\sigma_1|\Phi\rangle = \nu_\Lambda\theta_\Lambda^{-1}|\Phi\rangle$, $\sigma_2\sigma_1^2\sigma_2|\alpha\rangle = |\alpha\rangle$, $\sigma_2\sigma_1\sigma_3\sigma_2|\alpha\rangle = |\alpha\rangle$ to $< 10^{-12}$ on $Q_8$ for both $[-1]$ (2D quaternionic, $\nu=-1, \theta=-1$) and $[i]$ (1D complex, $\nu=-1, \theta=i$).)

---

## 8. What Remains Open and Complexity Obstruction

1. **Exact remaining open question for PC-006284.** Theorems 1–2 sharpen the open conjecture over *all* succinctly described growing finite group families with efficient group operations and uniform efficient $D(G)$-QFT to a single question:
   > Does there exist such a family $G$ and a self-conjugate irrep $\Lambda = ([h], \rho)$ with super-polynomial $d_\rho$ such that estimating the flux-averaged product of $n$ normalized centralizer characters $\chi_\rho(w_\gamma(\vec{c}))/d_\rho$ on pair-preserving braids ($c_{\mathrm{link}}(b) = n$) to $1/\mathrm{poly}$ additive error is $\mathsf{BQP}$-hard?
2. **Why $F_{D(G)}$ does not obviously give a $\mathsf{DQC1}$ upper bound (clean-ancilla catch).** Although Eq. (6) expresses $\mathrm{Pl}_\Lambda(b)$ as an average of products of normalized traces $\mathrm{Tr}(\rho(w_\gamma))/d_\rho$, implementing controlled-$\rho(w)$ via $F_{Z(h)} L_w F_{Z(h)}^{-1}$ on $|\rho\rangle \otimes |j_{\mathrm{mix}}\rangle \otimes |i_{\mathrm{mix}}\rangle$ requires fixing the label register $|\rho\rangle$ to a pure state of $\log|\widehat{Z(h)}| = \mathrm{poly}(\log|G|)$ qubits (and in $F_{D(G)}$ also $|h^*, t=e\rangle$). Uncomputed $\mathrm{poly}(n)$ clean ancillas are *not* permitted in $\mathsf{DQC1}$ (they elevate $\mathsf{DQC1}$ to $\mathsf{BQP}$). Thus our formula alone does **not** prove $\mathrm{Pl}_\Lambda(b) \in \mathsf{DQC1}$ for arbitrary abstract $D(G)$-QFT families.
3. **Why standard families escape $\mathsf{BQP}$-hardness.** Every standard growing family with a known efficient $D(G)$-QFT (abelian, dihedral, dicyclic, $\mathbb{Z}_p \rtimes_\alpha \mathbb{Z}_q$, $S_N$, wreath products $S_c \wr \mathbb{Z}_k$, extraspecial/Heisenberg $H_{2k+1}(\mathbb{F}_p)$) falls unconditionally into $\mathsf{BPP}$ by Theorems 3–5, as do all non-splitting sectors of $D(A_N)$. In particular, the universality results for $D(\mathbb{Z}_p \rtimes \mathbb{Z}_q)$ cited in [KR15] Sec. 7.2 require *fusion and measurement* (post-selection), not pure braiding and a single plat closure.
4. **Weakest steps / caveats.**
   - In Theorem 4, we rely on Roichman's character formula as stated in Jordan (`arXiv:0811.0562`, Theorem 1, fixing its minor typo `$1\le i\le k$` to `$1\le i\le m-1$`, and verified exhaustively for all 434 $(\lambda,\mu)$ pairs in $S_1,\dots,S_7$), and on the standard Greene–Nijenhuis–Wilf (1979) hook-walk uniformity theorem (verified by $\chi^2$ test on $(3,2), (3,2,1), (4,2,1)$).
   - Theorem 4 assumes the label of $\rho$ is given in the canonical Clifford-theory form $((m_a, \lambda^{(a)}))_{k,a}$ (matching the QFT output basis of [KR15] Sec. 3.3.1), and assumes uniform sampling over $G$ (exact Fisher–Yates for $S_N$).
   - Theorem 5(1) and 5(3) assume $s$ and $\nu_\Lambda$ are provided (or only estimate $|\mathrm{Pl}_\Lambda(b)|$ unconditionally). Theorem 5(2) computes $\nu_\Lambda = +1$ for $p=2$ real Pauli representation; for general $h \neq 0$ in $H_{2k+1}(\mathbb{F}_2)$ we assume $s, \nu_\Lambda$ given (note all 184 self-conjugate irreps of $D(H_5(\mathbb{F}_2))$ had $\nu_\Lambda = +1$ numerically).
   - We did not settle the splitting-character sector of $D(A_N)$ (every even cycle length $k$ has even multiplicity $c_k$, and $\rho \cong \rho \otimes \mathrm{sgn}$), nor the general existential question for arbitrary finite group families with uniform efficient $D(G)$-QFT (e.g. groups of Lie type if efficient QFTs were found). Note also that classical $\mathsf{BPP}$ estimation of normalized $S_N$ characters was already established in [Jor08] (and studied via MPS/quantum sampling in [BGHS25]), and permutational quantum computing [Jor10] uses a related $S_N$ representation setting; our contribution lifts this to all of $D(S_N)$ and clarifies the exact holonomy–character boundary for general $D(G)$.

---

## 9. References (Opened Only)

- [KR15] H. Krovi and A. Russell, *"Quantum Fourier Transforms and the Complexity of Link Invariants for Quantum Doubles of Finite Groups"*, `arXiv:1210.1550v2` (24 Jul 2013), *Commun. Math. Phys.* 334, 743–777 (2015).
- [VdN11] M. Van den Nest, *"Simulating quantum computers with probabilistic methods"*, `arXiv:0911.1624v3`, *Quant. Inf. Comp.* 11, 784–812 (2011).
- [Jor08] S. P. Jordan, *"Fast quantum algorithms for approximating some irreducible representations of groups"*, `arXiv:0811.0562` (2008). (Theorem 1 cites Roichman `[32]`.)
- [Jor10] S. P. Jordan, *"Permutational Quantum Computing"*, `arXiv:0906.2508` (2009), *Quant. Inf. Comp.* 10, 470–497 (2010).
- [BGHS25] S. Bravyi, D. Gosset, V. Havlíček, and L. Schatzki, *"Classical and quantum algorithms for characters of the symmetric group"*, `arXiv:2501.12579` (2025).
- [QAZ] Quantum Algorithm Zoo, `https://quantumalgorithmzoo.org/` (entry #174 citing `Krovi_Russell12`, accessed 2026-12-25).
