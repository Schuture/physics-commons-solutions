# PC-015082: Survival of a Finite Wilson-Line TMD Operator Basis at NLO for Forward Proton–Nucleus Dihadrons

**Recommended verdict:** `partial` (rigorous, exact results for the complete LO finite-$N_c$ basis, the complete finite-$N_c$ sea-quark TMD sector, and the quark-initiated semi-hard/soft real + crossing-virtual ($V_2$) + collinear NLO $q+A\to q+g(+g_3)$ sector at both large $N_c$ and finite $N_c$; hard non-soft virtual graphs in $qA\to qg$, full finite-$N_c$ $gA\to gg(+g)$ and $gA\to q\bar q(+g)$, and JIMWLK-evolved/all-order single-log Sudakov exponentiation remain open).

---

## 1. Executive Summary and Main Theorems

We investigate the survival of a finite target Wilson-line TMD operator basis in hybrid dilute–dense CGC factorization for nearly back-to-back forward dijets/dihadrons ($K_\perp \sim Q_s \ll P_\perp$) in $pA$ collisions, addressing the open question posed in `arXiv:2610.26004` (Sec. 7) and building on `2009.11930`, `2503.16162`, `2510.08454`, and `2604.07509`.

**Key precision distinction.** One must distinguish two separate notions of "basis survival":
1. **Hard-factor / $\vartheta$-channel universality:** whether the cross section still factorizes into the *same finite number* of hard-process-independent, $\vartheta$-independent, $P_\perp$-independent (up to jet-cone cutoff $\xi_0$) target correlators as at LO (the exact paradigm established for DIS in `2510.08454`, where 1 WW correlator $\mathcal{W}^{mn}$ is replaced by $\mathcal{W}^{mn} + \Delta\mathcal{W}_{\mathcal{R}}^{mn}$).
2. **Closure onto a finite basis of bare fixed-argument (2-point) Wilson-line TMD operators:** whether, after combining real and one-loop virtual graphs and subtracting JIMWLK rapidity and collinear DGLAP divergences, the remaining leading-power finite terms reduce to a finite linear combination of the LO 2-point Wilson-line correlators of a single separation $\bm{r} = \bm{u}-\bar{\bm{u}}$.

Our exact analytical, symbolic ($SU(N_c)$ Fierz), 4D light-cone-gauge QCD, and 2D-lattice $SU(N_c)$ McLerran–Venugopalan (MV) numerical results establish the following four results:

- **Result A (Exact LO finite-$N_c$ basis & $SU(3)$ reduction):** We obtain exact closed-form finite-$N_c$ expressions for all three LO channels ($qA\to qg$, $gA\to q\bar q$, $gA\to gg$, verified to $\le 8.05\times 10^{-16}$ on Haar $SU(N_c)$ for $N_c=2,3,4,5$). The 10-operator `gA->gg` span has exact algebraic rank **4** ($N_c=2$), **9** ($N_c=3$, via an explicit Cayley–Hamilton identity verified to $2.87\times 10^{-16}$ on Haar and $1.73\times 10^{-16}$ on the MV lattice), and **10** ($N_c=4,5$).
- **Result B (Part A — Complete finite-$N_c$ sea-quark TMD sector):** Using exact Fierz algebra cross-checked against `2604.07509` App. E ($S^{(1)}\text{–}S^{(5)}$) and `2503.16162`, **all hexapoles and octupoles cancel identically** in the correlation limit ($z\to x$, $z'\to x'$, $y'\to y$). For $g+A\to q+g+(\bar q)$, combining our exact Haar-verified color traces (`AA`, `BB`, `AB`) with Ward-verified 4D QCD $gq\to gq$ color-ordered amplitudes yields the exact finite-$N_c$ generalization of `2503.16162` Eq. (`eq:pA-qg-final`):
  $$\frac{d\sigma^{gA\to gq+X}}{d^2\bm{P}_\perp d^2\bm{K}_\perp dz_q dz_g} = \delta(1-z_q-z_g)\frac{\alpha_s^2(1+z_g^2)}{2z_q P_\perp^4}\!\left[\frac{N_c^2}{N_c^2-1}\,xq^{(3)}_{\mathrm{exact}} + \frac{N_c^2 z_g^2 - (1-z_g)^2}{N_c^2-1}\,xq^{(2)}_{\mathrm{exact}} - \frac{N_c^2(1+z_g^2)-(1-z_g)^2}{N_c^2(N_c^2-1)}\,xq^{(1)}\right].$$
  At finite $N_c$, a finite **3-operator** basis $\{xq^{(1)}, xq^{(2)}_{\mathrm{exact}}, xq^{(3)}_{\mathrm{exact}}\}$ survives, but closure onto the large-$N_c$ factorized basis of `2503.16162` fails via: (i) $xq^{(1)}$ at $O(1/N_c^2)$, (ii) connected non-factorization $\langle DQ_A\rangle \neq \langle D\rangle\langle Q_A\rangle$ and $\langle |D|^2 Q_B\rangle \neq \langle |D|^2\rangle\langle Q_B\rangle$ scaling as $O(1/N_c^2)$ (measured at $56\text{–}97\sigma$ in our MV lattice suite), (iii) $|D_{xx'}|^2$ replacing $(D_{xx'})^2$ (sensitive to event-by-event $\mathrm{Im}\,D$ fluctuations and any odderon), and (iv) a **sign change** of the $xq^{(2)}_{\mathrm{exact}}$ coefficient for $z_g < 1/(N_c+1)$ (i.e. $z_g < 1/4$ at $N_c=3$). We also identify and verify a prefactor/sign mismatch in `2604.07509` App. E lines 2296–2298 for $S_{q\bar q g}^{q\bar q g,(5)}$ (verified to $\le 1.67\times 10^{-16}$ at general coordinates).
- **Result C (Theorem 1 — Exact finite-$N_c$ hard-factor factorization for semi-hard/soft $q+A\to q+g+(g_3)$):** In the leading-power back-to-back semi-hard regime $K_\perp \sim k_{3\perp} \sim Q_s \ll P_\perp$, $z_3 \sim k_{3\perp}^2/P_\perp^2 \ll 1$, $\xi = M_{qg}^2/(M_{qg}^2 + k_{3\perp}^2/z_3)\in(0,1)$:
  1. The LO hard tensor $H^{np}(\bm{P}) = \frac{1}{P_\perp^2}(\delta^{np} - 2P^n P^p/P_\perp^2)$ factorizes identically out of all three amplitude pieces ($\mathcal{T}_1, \mathcal{T}_2, \mathcal{T}_3$) — crucially including the instantaneous-propagator term $-\frac{\mathcal{M}_g^2}{2(q^2+\mathcal{M}_g^2)}\delta^{mp}$ in $\Gamma^{mp}(\bm{q};\mathcal{M}_g^2)$, verified against exact 4D light-cone-gauge QCD (all 6 permutations, 3g+4g vertices, Ward err $1.05\times 10^{-10}$) and matching `2510.08454` Eq. (`eq:DF1R-full-dilute`) to $1.1\text{–}2.2\times 10^{-16}$.
  2. **All 10 real color pairings** in $|\mathcal{M}_{\mathcal{R}}|^2$ **and both combined crossing-virtual ($V_2$) sums** ($V_{2,1}^q + V_{2,1}^g \equiv (1,2)$ and $V_{2,3}^q + V_{2,3}^g \equiv (2,3)_a$) lie **identically in $\mathrm{span}\{1, \Phi(\vartheta; N_c)\}$** at *every* finite $N_c \ge 2$, where $\Phi(\vartheta; N_c) \equiv (1-\vartheta)^2 - \vartheta^2/N_c^2$. In particular, the $(1,3)_a=(2,3)_c$ polynomial satisfies the exact identity
     $$\left(1 - \vartheta + \frac{\vartheta}{N_c^2}\right)^2 = \frac{1}{N_c^2}\cdot 1 + \frac{N_c^2 - 1}{N_c^2}\,\Phi(\vartheta; N_c),$$
     and the $O(1/N_c^2)$ commutator term $\frac{2N_c}{(N_c^2-1)^2}\mathrm{Tr}(A[A',VV'^\dagger])$ in $(2,2)$ multiplies $P_1 = 1$. Hence, in the sense of hard-factor universality, **the 2 $\vartheta$-channels $\{1, \Phi(\vartheta; N_c)\}$ survive identically even at finite $N_c$** (the $pA$ analog of `2510.08454` for DIS, with 1 WW TMD $\to$ 2 $qg$ TMDs $\Delta\mathcal{F}_{qg}^{(1,2)}(x,\bm{K}_\perp; P_\perp^2)$).
- **Result D (Theorem 2 — Obstruction to closure onto the 2 LO bare 2-point operators $\{\mathcal{F}_{qg}^{(1)}, \mathcal{F}_{qg}^{(2)}\}$):** After combining the real semi-hard emission with one-loop virtual graphs ($V_1$ non-crossing and $V_2$ crossing) and subtracting JIMWLK ($\xi\to 0$) and initial-state DGLAP ($z_3\sim 1, k_{3\perp}\sim Q_s$) divergences, the finite $\xi\in(0,1)$ remainder **does not close** onto the LO 2-point basis $\{\mathcal{F}_{qg}^{(1)}, \mathcal{F}_{qg}^{(2)}\}$, at **either** large $N_c$ **or** finite $N_c$. It requires **irreducible 3-coordinate $(\bm{u},\bar{\bm{u}},\bm{z}')$ bare Wilson-line correlators** (explicitly tabulated in Sec. 4.3):
  - **At large $N_c$:** 6 new leading-$N_c$ structures (plus the 2-pt $\mathrm{Tr}(A'VV'^\dagger)$), notably the **pure-Wilson-line $O(A^0 A'^0)$ 3-point operators $\mathcal{O}_{33}^{(1,2)}$** from `(3,3)`, which **cannot be cancelled by any one-loop virtual diagram** $\mathcal{M}_{\rm LO}^\dagger \mathcal{M}_{\mathcal{V}}$ because $\mathcal{M}_{\rm LO}^\dagger(\bar{\bm{u}})$ is strictly $O(A'^1)$.
  - **At finite $N_c$:** 5 additional $O(1/N_c^2)$ color structures beyond large $N_c$ (4 genuinely 3-point: $\mathcal{Q}_{3,A}, \mathcal{Q}_{3,B}$ in `(1,2)`, $\mathcal{Z}_{qA}^{(1,\mathrm{fin})}$ in `(1,3)_c`, $\mathcal{Z}_{qA}^{(3)}$ in `(2,3)_a`; plus 2-point $\mathrm{Tr}(A[A',VV'^\dagger])$ in `(2,2)`, which vanishes identically for $SU(2)$ by $\mathrm{Tr}(AA'M)+\mathrm{Tr}(AMA')=2D\mathrm{Tr}(AA')$; plus the $O(1/N_c^2)$ dipole piece of `(3,3)` and $\frac{1}{N_c^2}\mathrm{Tr}(A'VV'^\dagger)$).
  - **$\xi\to 0$, $\xi\to 1$, and collinear checks:** Real+virtual combine cleanly into the exact finite-$N_c$ color factor $C_A = N_c$ at $z'=u, u'$ (`((1,1)+(2,2)-V_2(u)-V_2(u'))*CF/LO == Nc`, verified to $\le 1.1\times 10^{-14}$ for $N_c=2..5$!). At $\xi\to 1$ and $k_3 \sim Q_s$, `M_3` vanishes as $(1-\xi)$, but `(1,2)` and $V_{2,1}$ carry a $\frac{1}{1-\xi}$ pole with **distinct Fourier phases** ($e^{+i(\bm{K}+\bm{k}_3)\cdot\bar{\bm{u}}}$ vs $e^{+i\bm{K}\cdot\bar{\bm{u}}}$), leaving a 3-point operator multiplying the $\ln(1/\xi_0) = \ln(P_\perp/k_3)$ single logarithm — consistent with the open non-exponentiation question noted in `2610.26004` Sec. 7.

---

## 2. Exact LO Finite-$N_c$ Wilson-Line Operator Basis

Let $M \equiv V_{\bm{u}} V_{\bar{\bm{u}}}^\dagger$, $D_{ab} \equiv \frac{1}{N_c}\mathrm{Tr}(V_{\bm{a}} V_{\bm{b}}^\dagger)$ (so $D \equiv D_{u\bar u}$), $A^p(\bm{u}) \equiv -\frac{i}{g}(\partial^p V_{\bm{u}})V_{\bm{u}}^\dagger$, $A' \equiv A^{p'}(\bar{\bm{u}})$, $N_a \equiv N_c^2 - 1$, $C_F \equiv \frac{N_c^2-1}{2N_c}$, and define the universal $\vartheta$-polynomial:
$$\Phi(\vartheta; N_c) \equiv (1-\vartheta)^2 - \frac{\vartheta^2}{N_c^2} = \frac{(N_c\vartheta - N_c - \vartheta)(N_c\vartheta - N_c + \vartheta)}{N_c^2}.$$
Here $\vartheta = k_g^+/q^+$ is the longitudinal momentum fraction of the outgoing gluon (in $qA\to qg$) or quark (in $gA\to q\bar q, gA\to gg$). Expanding the LO color operators to $O(r^p \bar r^{p'})$ and contracting with exact $SU(N_c)$ Fierz identities (`color_algebra_lo_seaquark.py`, 50 Haar samples per $N_c$):

1. **$q+A\to q+g$** (norm $N_c C_F$, max Haar err $1.94\times 10^{-16}$ to $7.25\times 10^{-16}$):
   $$\frac{\mathrm{Tr}(\delta C_{\mathrm{LO}}^{\prime\dagger}\,\delta C_{\mathrm{LO}})}{N_c C_F} = \frac{1}{N_a}\Big[\mathrm{Tr}(A'A)\mathrm{Tr}(VV'^\dagger) + N_c\,\Phi(\vartheta; N_c)\,\mathrm{Tr}(AM A')\Big].$$
   Closes onto the **same 2 operators** $\{\widetilde{\mathcal{F}}_{qg}^{(1)}, \widetilde{\mathcal{F}}_{qg}^{(2)}\}$ at all finite $N_c$.
2. **$g+A\to q+\bar q$** (norm $N_c C_F$, max Haar err $9.74\times 10^{-17}$ to $2.78\times 10^{-16}$):
   $$\frac{1}{2N_c C_F}\Big[\vartheta^2\mathrm{Tr}(M^\dagger)\mathrm{Tr}(A'AM) + (1-\vartheta)^2\mathrm{Tr}(M)\mathrm{Tr}(AA'M^\dagger) + \vartheta(1-\vartheta)\big(\mathrm{Tr}(A'M)\mathrm{Tr}(AM^\dagger)+\mathrm{Tr}(AM)\mathrm{Tr}(A'M^\dagger)\big) - \frac{1}{N_c}\mathrm{Tr}(A'A)\Big].$$
3. **$g+A\to g+g$** (norm $N_c N_a$, max Haar err $1.18\times 10^{-16}$ to $8.05\times 10^{-16}$):
   With common piece $\mathcal{C}_{gg} \equiv N_c\mathrm{Tr}(A'A)|D|^2 + \frac{1}{N_c}\big(\mathrm{Tr}(A'MAM^\dagger)+\mathrm{Tr}(A'M^\dagger AM)\big) - \frac{2}{N_c}\mathrm{Tr}(A'A)$:
   - $\vartheta^2$ and $(1-\vartheta)^2$ channels (`tt`, `uu`): $\frac{1}{N_a}\big[\mathcal{C}_{gg} + \frac{N_c}{2}(\mathrm{Tr}(AA'M)D^* + \mathrm{Tr}(A'AM^\dagger)D)\big]$.
   - $\vartheta(1-\vartheta)$ channel (`tu`, `ut`): $\frac{1}{N_a}\big[\mathcal{C}_{gg} + \frac{1}{2}(\mathrm{Tr}(A'M)\mathrm{Tr}(AM^\dagger) + \mathrm{Tr}(A'M^\dagger)\mathrm{Tr}(AM))\big]$.
   - The 10-operator span $\{\mathrm{Tr}(A'A)|D|^2,\; \mathrm{Tr}(A'AM)D^*,\; \mathrm{Tr}(AA'M)D^*,\; \mathrm{Tr}(A'AM^\dagger)D,\; \mathrm{Tr}(AA'M^\dagger)D,\; \frac{1}{N_c}\mathrm{Tr}(A'M)\mathrm{Tr}(AM^\dagger),\; \frac{1}{N_c}\mathrm{Tr}(A'M^\dagger)\mathrm{Tr}(AM),\; \frac{1}{N_c}\mathrm{Tr}(A'MAM^\dagger),\; \frac{1}{N_c}\mathrm{Tr}(A'M^\dagger AM),\; \mathrm{Tr}(A'A)\}$ has exact algebraic rank **4** ($N_c=2$), **9** ($N_c=3$), and **10** ($N_c=4,5$), with exact $SU(3)$ Cayley–Hamilton null identity:
     $$\mathrm{Tr}(A'A)|D|^2 - \frac{1}{3}\Big[\mathrm{Tr}(\{A',A\}M)D^* + \mathrm{Tr}(\{A',A\}M^\dagger)D + \frac{1}{N_c}\big(\mathrm{Tr}(A'M)\mathrm{Tr}(AM^\dagger)+\mathrm{Tr}(A'M^\dagger)\mathrm{Tr}(AM)\big)\Big] + \frac{1}{3N_c}\big(\mathrm{Tr}(A'MAM^\dagger)+\mathrm{Tr}(A'M^\dagger AM)\big) + \frac{1}{9}\mathrm{Tr}(A'A) = 0$$
     (verified to $2.87\times 10^{-16}$ on Haar $SU(3)$ and $1.73\times 10^{-16}$ on the MV lattice ensemble).

---

## 3. Part A — Sea-Quark TMD Sector at Finite $N_c$

Define $Q_A \equiv 1 - D_{yx} - D_{x'y} + D_{x'x}$ and $Q_B \equiv 1 - D_{xy} - D_{yx'} + D_{xx'} = Q_A^*$. Using exact finite-$N_c$ Fierz contractions (verified in `color_algebra_lo_seaquark.py` to $\le 6.93\times 10^{-16}$ for $N_c=2,3,4,5$):

### 3.1 Exact collapse of `2604.07509` App. E and finite-$N_c$ traces
In the correlation limit $z\to x$, $z'\to x'$, $y'\to y$ (where the hard pair at $x$ in DA and $x'$ in CCA shrinks to zero size while the soft spectator quark stays at $y$):
- **`q+A -> gamma + g + (q)`** (norm $N_c$, `2503.16162` Eq. (`eq:gamma-g-final`)):
  $$\frac{1}{N_c}\mathrm{Tr}(\mathcal{C}_2^{\prime\dagger}\mathcal{C}_2) = \frac{N_c}{2}\,D_{xx'} Q_A - \frac{1}{2N_c}\,Q_B.$$
  (Max Haar error: $2.84\times 10^{-16}$ to $6.93\times 10^{-16}$.)
- **`g+A -> q + g + (qbar)`** (norm $N_c N_a$, 4 shockwave placements with $y'=y$ in $(1,1)$):
  $$\mathcal{T}_{AA} = \frac{1}{4}\!\left(D_{xx'} Q_A - \frac{1}{N_c^2} Q_B\right),\quad \mathcal{T}_{BB} = \frac{1}{4}\!\left(\frac{N_c^2}{N_a}\,|D_{xx'}|^2 Q_B - \frac{1}{N_a}\,D_{xx'} Q_A - \frac{1}{N_c^2} Q_B\right),\quad \mathcal{T}_{AB} = \frac{1}{4N_a}\!\left(-D_{xx'} Q_A + \frac{1}{N_c^2} Q_B\right).$$
  (Max Haar errors: $\mathcal{T}_{AA}\le 3.76\times 10^{-16}$, $\mathcal{T}_{BB}\le 3.12\times 10^{-16}$, $\mathcal{T}_{AB}\le 4.88\times 10^{-17}$.)
- **All five `2604.07509` App. E $S$-matrices ($S_{q\bar q g}^{q\bar q g,(1\text{–}5)}$)** collapse to products of dipoles and quadrupoles $Q_{y'x'xy}$ (at $y'=y$, to $Q_A, Q_B, D_{xx'} Q_A, |D_{xx'}|^2 Q_B$); no irreducible hexapole or octupole survives in the correlation limit (max Haar error $\le 4.51\times 10^{-16}$).
- **Published mismatch caught in `2604.07509` App. E lines 2296–2298:** Using the exact definitions $C_{R1}^{ab}(x,y,z)=V_x t^c t^b V_y^\dagger U_{ac}(z)$, $C_{\overline{R1}}^{ab}(x',y',z')=V_{x'} t^b t^c V_{y'}^\dagger U_{ac}(z')$, and $S^{(5)}=\frac{2}{N_c^2 C_F}\mathrm{Tr}(C_{\overline{R1}}^{\prime\dagger} C_{R1})$, the exact result at *general* $(x,y,z,x',y',z')$ is
  $$S_{q\bar q g}^{q\bar q g,(5)} = -\frac{1}{2N_c C_F}\!\left\langle D_{xx'}D_{y'y} - O_{y'z'zx'xzz'y} + Q_{z'x'xz}Q_{y'z'zy} - \frac{1}{N_c^2}Q_{y'x'xy}\right\rangle_Y$$
  (verified to $\le 1.67\times 10^{-16}$ for $N_c=2,3,4,5$), whereas `2604.07509` App. E lines 2297–2298 print prefactor $-\frac{N_c}{2C_F}$ and opposite signs on the last three terms (line 2296 defines $S_{q\bar q g}^{q\bar q g,(5)}$; lines 2301–2302 are $S_{q\bar q g}^{g,(5)}$). (In the correlation limit $z\to x, z'\to x'$, $O - QQ \to 0$ identically, leaving $-\frac{1}{2N_c C_F}(D_{xx'}D_{y'y} - \frac{1}{N_c^2}Q_{y'x'xy})$.)
- **`q+A -> q' + qbar' + (q)`** (`2009.11930` `wils1`, `wils2` at $z=z'=x, \bar z=\bar z'=x', y=\bar y$): collapses to $\frac{N_c^2|D_{xx'}|^2 - 1}{2N_c C_F}$ and $\frac{N_c^2 D_{xx'}D_{yx} - Q_{yxx'x} - Q_{xxyx'} + D_{yx'}}{2N_c C_F}$ (max Haar err $\le 3.33\times 10^{-16}$).

### 3.2 Exact finite-$N_c$ generalization of `2503.16162` Eq. (`eq:pA-qg-final`)
In the target picture, $C_A^{ab}\to -ig(t^b t^a)A_y$ and $C_B^{ab}\to -ig(t^a t^b)A_y$ match onto the color-ordered $g(k_1,a)+q_{\mathrm{sea}}(k_2)\to g(k_3,b)+q(k_4)$ amplitudes $A_A(t^b t^a)$ and $A_B(t^a t^b)$ with $\hat s = P_\perp^2/(z_g z_q)$, $\hat t = -P_\perp^2/z_g$, $\hat u = -P_\perp^2/z_q$. Direct evaluation in `qgg_4d_qcd_check.py` on nonzero spinors verifies $|A_A|^2 : |A_B|^2 : \mathrm{Re}(A_A^* A_B) = z_g^2 : 1 : -z_g$ to $3.3\times 10^{-16}$ and reproduces the textbook unpolarized $gq\to gq$ cross section $\frac{\hat s^2+\hat u^2}{\hat t^2}-\frac{4}{9}\frac{\hat s^2+\hat u^2}{\hat s\hat u}$ to $1.000000000000000$ at $z_g=0.15,0.25,0.4,0.5,0.7,0.85$. Contracting $4(\mathcal{T}_{BB} + z_g^2\mathcal{T}_{AA} - 2z_g\mathcal{T}_{AB})$ gives the exact finite-$N_c$ result:
$$\frac{d\sigma^{gA\to gq+X}}{d^2\bm{P}_\perp d^2\bm{K}_\perp dz_q dz_g} = \delta(1-z_q-z_g)\frac{\alpha_s^2(1+z_g^2)}{2z_q P_\perp^4}\!\left[\frac{N_c^2}{N_c^2-1}\,xq^{(3)}_{\mathrm{exact}}(x,\bm{K}_\perp) + \frac{N_c^2 z_g^2 - (1-z_g)^2}{N_c^2-1}\,xq^{(2)}_{\mathrm{exact}}(x,\bm{K}_\perp) - \frac{N_c^2(1+z_g^2)-(1-z_g)^2}{N_c^2(N_c^2-1)}\,xq^{(1)}(x,\bm{K}_\perp)\right],$$
where $xq^{(2)}_{\mathrm{exact}}$ replaces $\langle D_{xx'}\rangle\langle Q_A\rangle$ by the unfactorized $\langle D_{xx'} Q_A\rangle$, and $xq^{(3)}_{\mathrm{exact}}$ replaces $\langle D_{xx'}\rangle^2\langle Q_B\rangle$ by the unfactorized $\langle |D_{xx'}|^2 Q_B\rangle$ (with the $2\,\mathrm{Re}$ cross-term yielding the real part for general targets).
- **Exact dilute check:** Setting $xq^{(3)}_{\mathrm{exact}} = xq^{(2)}_{\mathrm{exact}} = xq^{(1)}$ yields $2z_g\left[1 + \frac{C_F}{C_A}\frac{(1-z_g)^2}{z_g}\right] = 2z_g\left[1 + \frac{C_F}{C_A}\frac{\hat t^2}{-\hat s\hat u}\right]$ identically for all $N_c$ and $z_g$ (verified symbolically to `1`). *(Here $\hat s=P_\perp^2/(z_g z_q)$, $\hat t=(k_1-k_3)^2=-P_\perp^2/z_g$, $\hat u=(k_1-k_4)^2=-P_\perp^2/z_q$, so $\hat t^2/(-\hat s\hat u) = z_q^2/z_g$ and $\hat u^2/\hat s^2 = z_g^2$.)*
- **Large-$N_c$ limit:** Recovers `2503.16162` Eq. (`eq:pA-qg-final`), $xq^{(3)} + z_g^2 xq^{(2)}$, identically.
- **Concrete finite-$N_c$ prediction:** The weight $\frac{N_c^2 z_g^2 - (1-z_g)^2}{N_c^2-1}$ on $xq^{(2)}_{\mathrm{exact}}$ **changes sign** at $z_g < \frac{1}{N_c+1}$ ($z_g < 1/4$ for $N_c=3$, $z_g < 1/3$ for $N_c=2$); the total cross section stays positive because $xq^{(3)}_{\mathrm{exact}}$ and $-xq^{(1)}$ dominate.
- **Note on `2503.16162` App. B:** Direct symbolic contraction of $\Gamma_A+\Gamma_C$ and $\Gamma_B-\Gamma_C$ as printed in `2503.16162` App. B (lines 636–645) did not reproduce $z_g^2 : 1$ in the large-$N_c$ limit (giving $T_{AA}=2(z_g^4+13z_g^2-20z_g+8)/(z_g-1)^2$, $T_{BB}=2(9z_g^2-12z_g+5)/(z_g-1)^2$), indicating a likely transcription typo in App. B's $\Gamma_C$; we therefore used the Ward-verified 4D QCD color-ordered amplitudes above, which reproduce `eq:pA-qg-final` and the textbook $gq\to gq$ limit exactly.

---

## 4. Part B — Quark-Initiated NLO Channel $q+A\to q+g+(g_3)$

### 4.1 Exact leading-power real-emission master amplitude (verified vs 4D QCD)
In the back-to-back semi-hard/soft regime $K_\perp \sim k_{3\perp} \sim Q_s \ll P_\perp$, $z_3 \sim k_{3\perp}^2/P_\perp^2 \ll 1$, with target momentum fraction $\xi = M_{qg}^2/(M_{qg}^2 + k_{3\perp}^2/z_3) \in (0,1)$ and $\mathcal{M}_g^2 \equiv z_3 M_{qg}^2 = \frac{\xi}{1-\xi} k_{3\perp}^2$, summing all 9 regular LCPT diagrams (`I_a,I_c,I_b`, `Q_a,Q_c,Q_b`, `G_a,G_c,G_b` from `2009.11930` Eqs. (`qgg1_tot`) and (`qgg2_tot`)) **plus** the $O(1)$ instantaneous quark/gluon diagrams (from `2009.11930` Eqs. (`qgg1_inst`), (`vertexXi`), (`vertexPi`)) yields the exact factorized amplitude:
$$\mathcal{M}_{\mathcal{R}}^{cd,mn}(\bm{P},\bm{K},\bm{k}_3;\xi) = H^{np}(\bm{P})\Big[\mathcal{T}_1^{cd,mp} + \mathcal{T}_2^{cd,mp} + \mathcal{T}_3^{cd,mp}\Big],$$
where $H^{np}(\bm{P}) = \frac{1}{P_\perp^2}\left(\delta^{np} - \frac{2P^n P^p}{P_\perp^2}\right)$ satisfies $\sum_n H^{np}H^{np'} = \frac{1}{P_\perp^4}\delta^{pp'}$, $\Gamma^{mp}(\bm{q};\mathcal{M}_g^2) = \frac{q^m q^p + \frac{1}{2}\mathcal{M}_g^2\delta^{mp}}{q^2 + \mathcal{M}_g^2}$ is identical to the `2510.08454` Eq. (`eq:splitting-before-SW`) kernel, and:
- $\mathcal{T}_1^{cd,mp}$ ($\xi$-independent, 3-pt color): $\int_{\bm{u},\bm{z}'} e^{-i\bm{K}\cdot\bm{u}-i\bm{k}_3\cdot\bm{z}'}\int_{\bm{l}_3} e^{-i\bm{l}_3\cdot(\bm{u}-\bm{z}')}\frac{l_3^m}{l_3^2}\,C_1^{cd,p}(\bm{u},\bm{z}')$, with $C_1^{cd,p} = D^{d,p} t^a U^{ca}_{\bm{z}'}$ and $D^{d,p} = [A^p t^d - (1-\vartheta)t^d A^p]V_{\bm{u}}$.
- $\mathcal{T}_2^{cd,mp}$ ($\xi$-independent, 2-pt color): $-\int_{\bm{u}} e^{-i(\bm{K}+\bm{k}_3)\cdot\bm{u}}\frac{k_3^m}{k_3^2}\,C_2^{cd,p}(\bm{u})$, with $C_2^{cd,p} = t^c D^{d,p} + i f^{dce} D^{e,p}$.
- $\mathcal{T}_3^{cd,mp}$ ($\xi$-dependent, pure $V,V^\dagger$, vanishes as $(1-\xi)$ for $\xi\to 1$): $\int_{\bm{u},\bm{z}'} e^{-i\bm{K}\cdot\bm{u}-i\bm{k}_3\cdot\bm{z}'}\int_{\bm{l}_3} e^{-i\bm{l}_3\cdot(\bm{u}-\bm{z}')}\Gamma^{mp}(\bm{l}_3;\mathcal{M}_g^2)\,C_3^{cd}(\bm{u},\bm{z}') - \Gamma^{mp}(\bm{k}_3;\mathcal{M}_g^2)\int_{\bm{u}} e^{-i(\bm{K}+\bm{k}_3)\cdot\bm{u}}\,C_3^{cd}(\bm{u},\bm{u})$, with $C_3^{cd}(\bm{u},\bm{z}') = [t^e t^d - (1-\vartheta)t^d t^e](U_{\bm{u}} U_{\bm{z}'}^\dagger)^{ec} V_{\bm{u}}$.

*(Critical check: omitting the instantaneous $-\frac{\mathcal{M}_g^2}{2(q^2+\mathcal{M}_g^2)}\delta^{mp}$ piece changes the dilute ratio from $0.88693$ to $3.087$ at $\xi=0.1$!)*

**Verification against exact 4D light-cone-gauge ($A^+=0$) tree-level QCD (`qgg_4d_qcd_check.py`):**
Summing all 6 permutations of $(g^*, g, g_3)$ with color-ordered 3g and 4g vertices (all 5 Ward identities satisfied to $1.05\times 10^{-10}$, $\lambda = 10^{-4}$):
- **Regime A (DGLAP, $|\bm{K}|=1, |\bm{\ell}|=0.01$):** ratio $|\mathcal{M}|^2/|\mathcal{M}_{\mathrm{LO}}|^2$ normalized by $4N_c/(\lambda^2 k_3^2)$ matches $[1-\xi(1-\xi)]^2$ (the numerator of $P_{gg}(\xi)=2N_c[1-\xi(1-\xi)]^2/(\xi(1-\xi))$):

| $\xi$ | 0.01 | 0.10 | 0.30 | 0.50 | 0.70 | 0.90 |
|---|---|---|---|---|---|---|
| 4D QCD | 0.98046 | 0.82925 | 0.62795 | 0.56745 | 0.62741 | 0.82838 |
| $[1-\xi(1-\xi)]^2$ | 0.98030 | 0.82810 | 0.62410 | 0.56250 | 0.62410 | 0.82810 |
| Ratio | 1.00016 | 1.00138 | 1.00617 | 1.00879 | 1.00530 | 1.00034 |

- **Regime B (generic dilute, $|\bm{K}|=1, |\bm{\ell}|=1.3, \phi=0.9$, $\theta=0.3$):**

| $\xi$ | 4D ($\phi_P=0$) | 4D ($\phi_P=0.7$) | $H\Gamma$ formula | `2510.08454` `eq:DF1R-full-dilute` | $|H\Gamma - 2510|$ | No-inst avg |
|---|---|---|---|---|---|---|
| 0.1 | 0.88694 | 0.88688 | 0.88693 | 0.88693 | $1.1\times 10^{-16}$ | 3.087 |
| 0.3 | 0.74002 | 0.73997 | 0.74003 | 0.74003 | $1.1\times 10^{-16}$ | 2.437 |
| 0.5 | 0.69491 | 0.69487 | 0.69493 | 0.69493 | $2.2\times 10^{-16}$ | 1.897 |
| 0.8 | 0.80877 | 0.80880 | 0.80882 | 0.80882 | $1.1\times 10^{-16}$ | 1.284 |

The exact agreement across $\phi_P=0$ and $\phi_P=0.7$ confirms complete factorization of $H^{np}(\bm{P})$. (Note: in `2510.08454` Eq. (`eq:DF1R-full-dilute`), $\bm{k}_g = \bm{\ell}-\bm{K} = +\bm{k}_3$ matches $|H\Gamma|^2$ term-by-term to $1.1\text{–}2.2\times 10^{-16}$.)

### 4.2 Theorem 1 — Exact finite-$N_c$ $(P_1=1,\; P_2=\Phi(\vartheta;N_c))$ decomposition
Using the exact symbolic $SU(N_c)$ Fierz engine (`qgg_semihard_fierz_virtual.py`, independently verified on Haar-random $SU(N_c)$ to max error $2.79\times 10^{-16}$ ($N_c=2$), $2.00\times 10^{-16}$ ($N_c=3$), $3.39\times 10^{-16}$ ($N_c=4$), $9.46\times 10^{-16}$ ($N_c=5$)), **every** pairing in $|\mathcal{M}_{\mathcal{R}}|^2$ (normalized by $N_c C_F^2$; LO by $N_c C_F$) lies strictly in $\mathrm{span}\{P_1=1,\; P_2=\Phi(\vartheta;N_c)\}$:

| Pairing ($\langle\mathrm{bra}'|\mathrm{ket}\rangle$) | $P_1 = 1$ coefficient (norm $N_c C_F^2$, $N_a = N_c^2-1$) | $P_2 = \Phi(\vartheta; N_c)$ coefficient |
|---|---|---|
| LO $\langle D'|D\rangle$ (norm $N_c C_F$) | $\frac{1}{N_a}\mathrm{Tr}(AA')\mathrm{Tr}(VV'^\dagger)$ | $\frac{N_c}{N_a}\mathrm{Tr}(AVV'^\dagger A')$ |
| `(1,1)` $\langle C_1'|C_1\rangle$ ($z'$ cancels) | $\frac{1}{N_a}\mathrm{Tr}(AA')\mathrm{Tr}(VV'^\dagger)$ | $\frac{N_c}{N_a}\mathrm{Tr}(AVV'^\dagger A')$ |
| `(2,2)` $\langle C_2'|C_2\rangle$ (no $z'$) | $\frac{3N_c^2-1}{N_a^2}\mathrm{Tr}(AA')\mathrm{Tr}(VV'^\dagger) + \frac{2N_c}{N_a^2}\mathrm{Tr}(A[A',VV'^\dagger])$ | $\frac{N_c}{N_a}\mathrm{Tr}(AVV'^\dagger A')$ |
| `(1,2)` $\langle C_1'|C_2\rangle =V_{2,1}^{\mathrm{sum}}$ | $\frac{N_c}{N_a^2}\mathrm{Tr}(AA')\mathrm{Tr}(VV_z^\dagger)\mathrm{Tr}(V'^\dagger V_z) - \frac{1}{N_a^2}\mathrm{Tr}(AA')\mathrm{Tr}(VV'^\dagger) + \frac{N_c}{N_a^2}\big[\mathrm{Tr}(AA'V_z V'^\dagger VV_z^\dagger)-\mathrm{Tr}(AV_z V'^\dagger VV_z^\dagger A')\big]$ | $\frac{N_c^2}{N_a^2}\mathrm{Tr}(AVV_z^\dagger)\mathrm{Tr}(A'V_z V'^\dagger) - \frac{N_c}{N_a^2}\mathrm{Tr}(AVV'^\dagger A')$ |
| `(3,3)_aa` $\langle C_{3a}'|C_{3a}\rangle$ (pure $V$) | $\frac{N_c}{N_a^2}\big[\mathrm{Tr}(VV'^\dagger)^2\mathrm{Tr}(V^\dagger V') - \mathrm{Tr}(VV'^\dagger)\big]$ | $\frac{N_c}{N_a}\mathrm{Tr}(VV'^\dagger)$ |
| `(3,3)_ac` $\langle C_{3a}'|C_{3c}\rangle$ (pure $V$) | $\frac{N_c}{N_a^2}\big[\mathrm{Tr}(VV'^\dagger)\mathrm{Tr}(V'V_z^\dagger)\mathrm{Tr}(V'^\dagger V_z) - \mathrm{Tr}(VV'^\dagger)\big]$ | $\frac{N_c^2}{N_a^2}\mathrm{Tr}(VV_z^\dagger)\mathrm{Tr}(V'^\dagger V_z) - \frac{N_c}{N_a^2}\mathrm{Tr}(VV'^\dagger)$ |
| `(3,3)_ca` $\langle C_{3c}'|C_{3a}\rangle$ (pure $V$) | $\frac{N_c}{N_a^2}\big[\mathrm{Tr}(VV'^\dagger)\mathrm{Tr}(VV_z^\dagger)\mathrm{Tr}(V^\dagger V_z) - \mathrm{Tr}(VV'^\dagger)\big]$ | $\frac{N_c^2}{N_a^2}\mathrm{Tr}(VV_z^\dagger)\mathrm{Tr}(V'^\dagger V_z) - \frac{N_c}{N_a^2}\mathrm{Tr}(VV'^\dagger)$ |
| `(3,3)_cc` $\langle C_{3c}'|C_{3c}\rangle$ (pure $V$) | $\frac{N_c}{N_a}\mathrm{Tr}(VV'^\dagger)$ | $\frac{N_c}{N_a}\mathrm{Tr}(VV'^\dagger)$ |
| `(1,3)_a` $\langle C_1'|C_{3a}\rangle =$ `(2,3)_c` $\langle C_2'|C_{3c}\rangle$ | $\frac{N_c}{N_a^2}\mathrm{Tr}(A'VV'^\dagger)$ | $\frac{N_c}{N_a}\mathrm{Tr}(A'VV'^\dagger)$ |
| `(1,3)_c` $\langle C_1'|C_{3c}\rangle$ (lin. $A'$) | $\frac{N_c}{N_a^2}\mathrm{Tr}(A'V_z V'^\dagger VV_z^\dagger)$ | $\frac{N_c^2}{N_a^2}\mathrm{Tr}(A'V_z V'^\dagger)\mathrm{Tr}(VV_z^\dagger) - \frac{N_c}{N_a^2}\mathrm{Tr}(A'VV'^\dagger)$ |
| `(2,3)_a` $\langle C_2'|C_{3a}\rangle =V_{2,3}^{\mathrm{sum}}$ | $\frac{N_c}{N_a^2}\big[\mathrm{Tr}(A'V_z V^\dagger)\mathrm{Tr}(VV'^\dagger)\mathrm{Tr}(VV_z^\dagger)-\mathrm{Tr}(A'VV_z^\dagger)\mathrm{Tr}(VV'^\dagger)\mathrm{Tr}(V^\dagger V_z)+\mathrm{Tr}(A'VV_z^\dagger VV'^\dagger V_z V^\dagger)\big]$ | $\frac{N_c^2}{N_a^2}\mathrm{Tr}(A'V_z V'^\dagger)\mathrm{Tr}(VV_z^\dagger) - \frac{N_c}{N_a^2}\mathrm{Tr}(A'VV'^\dagger)$ |

Exact identities verified symbolically in `qgg_semihard_fierz_virtual.py`:
- In `(1,3)_a = (2,3)_c`, the combined coefficient is $\frac{N_c}{N_a^2}\left(N_a\Phi + 1\right) = \frac{N_c^3}{N_a^2}\left(1 - \vartheta + \frac{\vartheta}{N_c^2}\right)^2 = \frac{N_c^3}{N_a^2}\left(\frac{1}{N_c^2}P_1 + \frac{N_a}{N_c^2}P_2\right)$.
- In `(3,3)`, expanding $\langle\bar\Gamma C_{3a}' - \Gamma' C_{3c}'\,|\,\Gamma C_{3a} - \Gamma' C_{3c}\rangle = \Gamma\bar\Gamma^*\langle C_{3a}'|C_{3a}\rangle - \Gamma'\bar\Gamma^*\langle C_{3a}'|C_{3c}\rangle - \Gamma\Gamma'^*\langle C_{3c}'|C_{3a}\rangle + |\Gamma'|^2\langle C_{3c}'|C_{3c}\rangle$ (where $C_{3a}$ is the $\bm{z}'$-dependent piece and $C_{3c}$ is the $\bm{z}'=\bm{u}$ contact piece) gives:
  $$\frac{N_c^4}{N_a^2}\!\left\{P_1\,D_{uu'}\big(|D_{uu'}|^2\Gamma\bar\Gamma^* - |D_{u'z'}|^2\Gamma'\bar\Gamma^* - |D_{uz'}|^2\Gamma\Gamma'^* + |\Gamma'|^2\big) + P_2\big(D_{uu'}\Gamma\bar\Gamma^* - D_{uz'}D_{z'u'}\Gamma'\bar\Gamma^* - D_{uz'}D_{z'u'}\Gamma\Gamma'^* + D_{uu'}|\Gamma'|^2\big)\right\} - \frac{N_c^2}{N_a^2}(P_1+P_2)D_{uu'}(\Gamma - \Gamma')(\bar\Gamma^* - \Gamma'^*),$$
  which vanishes identically at $z'=u$ (where $\Gamma=\Gamma'$, $|D_{uz'}|=1$, $|D_{u'z'}|=|D_{uu'}|$, $D_{uz'}D_{z'u'}=D_{uu'}$) and at $z'=u'$ (where $\bar\Gamma=\Gamma'$, $|D_{u'z'}|=1$, $|D_{uz'}|=|D_{uu'}|$, $D_{uz'}D_{z'u'}=D_{uu'}$). Note the sole $O(1/N_c^2)$ correction in `(3,3)` is the pure dipole piece $-\frac{N_c^2}{N_a^2}(P_1+P_2)D_{uu'}(\Gamma - \Gamma')(\bar\Gamma^* - \Gamma'^*)$.
- For `SU(2)`, $\mathrm{Tr}(AA'M)+\mathrm{Tr}(AMA')=2D\mathrm{Tr}(AA')$ identically (verified to $1.68\times 10^{-16}$), so the `(2,2)` commutator term $\mathrm{Tr}(A[A',VV'^\dagger])$ reduces to $\mathrm{span}\{\mathcal{F}_{qg}^{(1)},\mathcal{F}_{qg}^{(2)}\}$; for $N_c\ge 3$ it is linearly independent.

### 4.3 One-loop virtual diagrams ($V_1$, $V_2$), collinear limit, and non-cancellation proof (Theorem 2)
Let $\mathcal{M}_{\rm LO}^\dagger(\bar{\bm{u}})$ be the LO conjugate amplitude. Since $\mathcal{C}_{\rm LO}^d(\bar{\bm{x}},\bar{\bm{z}}) = V_{\bar{\bm{x}}} t^a U^{da}_{\bar{\bm{z}}} - t^d V_{\bar{\bm{w}}}$ vanishes identically at $\bar{\bm{x}}=\bar{\bm{z}}=\bar{\bm{w}}=\bar{\bm{u}}$, **$\mathcal{M}_{\rm LO}^\dagger(\bar{\bm{u}})$ is strictly $O(A'^1)$** (zero $O(A'^0)$ piece).

1. **Non-crossing virtual ($V_1$):** $g_3$ never crosses the shockwave, so $V_1$ is strictly 2-point (independent of $\bm{z}'$), diagonal in $\bm{K}$ (no $\bm{k}_3$ recoil), and at least $O(A^1 A'^1)$ (cannot cancel `(3,3)`, `(1,3)`, `(2,3)`, or 3-pt `(1,2)`). Specifically, $V_{1,\mathrm{before}}$ reproduces `(1,1)` ($C_F\cdot\mathrm{LO}$) and $V_{1,\mathrm{after}}$ reproduces `(2,2)` (with the same color operator $(T_q+T_g)^2$ on $D^d$).
2. **Crossing virtual ($V_2$):** $g_3$ crosses the shockwave at $\bm{z}'$ in DA and is re-absorbed after the shockwave by $q_{\mathrm{out}}$ ($t^c$ on the left) or $g_{\mathrm{out}}$ ($if^{dce}$ on the left). Crucially:
   - Individual $q_{\mathrm{out}}$ and $g_{\mathrm{out}}$ pieces (`V2_1q, V2_1g, V2_3q, V2_3g`) contain $\vartheta^2$ terms *outside* $\mathrm{span}\{1,\Phi(\vartheta;N_c)\}$, yet because both final-state absorbers share the soft eikonal kernel $k_3^m/k_3^2$ (for $z_3\ll\vartheta, 1-\vartheta$), their sums satisfy the exact symbolic finite-$N_c$ identities:
     $$V_{2,1}^q + V_{2,1}^g \equiv (1,2), \qquad V_{2,3}^q + V_{2,3}^g \equiv (2,3)_a,$$
     both lying identically in $\mathrm{span}\{1,\Phi(\vartheta;N_c)\}$!
   - **Exact finite-$N_c$ JIMWLK / Sudakov color check:** At $z'=u$ (DA) and $z'=u'$ (CCA),
     $$\frac{\big[(1,1)+(2,2)-V_{2,1}(u)-V_{2,1}(u')\big] C_F}{\mathrm{LO}} = N_c = C_A$$
     exactly for all $\vartheta, V, V', A, A'$, verified numerically to `2.000000000000 (2.7e-15)`, `3.000000000000 (4.6e-15)`, `4.000000000000 (3.2e-15)`, `5.000000000000 (1.1e-14)` for $N_c=2,3,4,5$ (all $1/N_c^2$ commutator terms cancel completely!).
   - **Why $V_2$ cannot cancel real `(3,3)`, `(1,3)`, `(2,3)`, or `(1,2)` at finite $\xi\in(0,1)$:**
     1. **`(3,3)` is $O(A^0 A'^0)$:** No one-loop virtual diagram $\mathcal{M}_{\rm LO}^\dagger\mathcal{M}_{\mathcal{V}}$ has an $O(A^0 A'^0)$ component (since $\mathcal{M}_{\rm LO}^\dagger$ is strictly $O(A'^1)$). Thus $\mathcal{O}_{33}^{(1,2)}$ are **algebraically un-cancellable**. In the soft limit $\xi\to 0$, $\mathcal{O}_{33}^{(1)} = 2(D_{uu'}-D_{uz'}D_{z'u'})$ reproduces the $\partial_u\partial_{u'}$-acting-on-kernel piece of JIMWLK/DMMX (`2510.08454`), while at finite $\xi\in(0,1)$ it survives as an irreducible $O(A^0 A'^0)$ 3-point operator un-cancellable by $\mathcal{M}_{\rm LO}^\dagger\mathcal{M}_{\mathcal{V}}$.
     2. **Distinct Fourier recoil phases:** In real `(1,2)`, `(1,3)_c`, and `(2,3)_a`, the unmeasured gluon $g_3$ crosses the cut with momentum $\bm{k}_3$, giving CCA phase $e^{+i(\bm{K}+\bm{k}_3)\cdot\bar{\bm{u}}}$ (kernel $\frac{(\bm{u}-\bm{z}')\cdot(\bar{\bm{u}}-\bm{z}')}{(\bm{u}-\bm{z}')^2(\bar{\bm{u}}-\bm{z}')^2}$ as $\xi\to 0$). In virtual $V_2$, $g_3$ is re-absorbed at $\bm{u}$ (not $\bar{\bm{u}}$), giving CCA phase $e^{+i\bm{K}\cdot\bar{\bm{u}}}$ (kernel $\frac{1}{(\bm{u}-\bm{z}')^2}$ as $\xi\to 0$). At $\xi\to 0$ they combine into the JIMWLK dipole kernel $-\frac{1}{2}\frac{(\bm{u}-\bar{\bm{u}})^2}{(\bm{u}-\bm{z}')^2(\bar{\bm{u}}-\bm{z}')^2}$; at finite $\xi\in(0,1)$, their different phases and $\mathcal{M}_g^2$-dependent kernel $\Gamma^{mp}(\bm{l}_3;\mathcal{M}_g^2)$ prevent cancellation.
     3. **Sudakov endpoint $\xi\to 1$:** $\mathcal{T}_3$, `(3,3)`, `(1,3)`, `(2,3)`, and $V_{2,3}$ all vanish as $(1-\xi)$ since $\Gamma^{mp}(\bm{l}_3)\to\frac{1}{2}\delta^{mp}$ enforces $\bm{z}'=\bm{u}$ where $C_3(\bm{u},\bm{u})-C_3(\bm{u},\bm{u})=0$. By contrast, `(1,2)` and $V_{2,1}$ carry a $\frac{1}{1-\xi}$ pole independent of $\mathcal{M}_g^2$; at $k_3\gg Q_s$ ($\bm{z}'\to\bm{u},\bar{\bm{u}}$) they collapse to the standard $C_A$ Sudakov factor, whereas at $k_3\sim Q_s$ their distinct phases leave a 3-point operator multiplying $\ln(1/\xi_0) = \ln(P_\perp/k_3)$ (single-log non-exponentiation, matching the concern raised in `2610.26004` Sec. 7).
3. **Initial-state collinear regime ($z_3\sim 1, k_{3\perp}\sim Q_s$):** From `2009.11930` Eqs. (`K1coll1`) and (`qgg1-coll1`), the 12 graphs with initial-state interactions drop out in the collinear limit ($|\bm{Y}|\gg|\bm{X}'|$), and the collinear gluon Wilson lines cancel identically by exact finite-$N_c$ unitarity $V(\bm{z})V^\dagger(\bm{z})=1$, leaving only the LO color operators $\{\mathcal{F}_{qg}^{(1)},\mathcal{F}_{qg}^{(2)}\}$ times $P_{q\to g}(\xi)$. The `qgg2` topology has no $q_{\mathrm{in}}\to qg_3$ collinear pole and is power-suppressed by $Q_s^2/P_\perp^2$ in that regime.

**Complete finite list of independent bare color structures in semi-hard $q+A\to q+g+(g_3)$ (beyond LO $\{\mathcal{F}_{qg}^{(1)}, \mathcal{F}_{qg}^{(2)}\}$):**
- **Leading-$N_c$ (all survive at $N_c\to\infty$):**
  1. $\mathcal{G}_3^{(1)} = \mathrm{Tr}(AA')D_{uz'}D_{z'u'}$ (`(1,2)`, $P_1$)
  2. $\mathcal{G}_3^{(2)} = \frac{1}{N_c}\mathrm{Tr}(AVV_z^\dagger)\mathrm{Tr}(A'V_z V'^\dagger)$ (`(1,2)`, $P_2$)
  3. $\mathcal{O}_{33}^{(2)} = D_{uu'}|D_{uu'}|^2 - D_{uu'}|D_{u'z'}|^2 - D_{uu'}|D_{uz'}|^2 + D_{uu'}$ (`(3,3)`, $P_1$, pure $V$)
  4. $\mathcal{O}_{33}^{(1)} = 2D_{uu'} - 2D_{uz'}D_{z'u'} = 2(D_{uu'} - D_{uz'}D_{z'u'})$ (`(3,3)`, $P_2$, pure $V$; note `mv_lattice_gram.py` line 213 evaluates `2*Duup - Duz*Dzup - Dupz*Dzu`, which agrees identically in the real C-even MV ensemble and differs only on C-odd/odderon targets)
  5. $\mathcal{Z}_{qA}^{(1)} = \mathrm{Tr}(A'V_z V'^\dagger)D_{uz'}$ (`(1,3)_c`, `(2,3)_a`, $P_2$)
  6. $\mathcal{Z}_{qA}^{(2)} = \mathrm{Tr}(A'V_z V^\dagger)D_{uu'}D_{uz'} - \mathrm{Tr}(A'VV_z^\dagger)D_{uu'}D_{z'u}$ (`(2,3)_a`, $P_1$)
  7. $\mathrm{Tr}(A'VV'^\dagger)$ (2-pt, `(1,3)_a+(2,3)_c`, $P_2$, and $O(1/N_c^2)$ in $P_1$)
- **Subleading-$N_c$ ($O(1/N_c^2)$, absent at large $N_c$):**
  8. $\mathrm{Tr}(A[A',VV'^\dagger])$ (2-pt, `(2,2)`, $P_1$; vanishes for $SU(2)$)
  9. $\mathcal{Q}_{3,A} = \mathrm{Tr}(AA'V_z V'^\dagger VV_z^\dagger)$ (3-pt, `(1,2)`, $P_1$)
  10. $\mathcal{Q}_{3,B} = \mathrm{Tr}(AV_z V'^\dagger VV_z^\dagger A')$ (3-pt, `(1,2)`, $P_1$)
  11. $\mathcal{Z}_{qA}^{(1,\mathrm{fin})} = \mathrm{Tr}(A'V_z V'^\dagger VV_z^\dagger)$ (3-pt, `(1,3)_c`, $P_1$)
  12. $\mathcal{Z}_{qA}^{(3)} = \mathrm{Tr}(A'VV_z^\dagger VV'^\dagger V_z V^\dagger)$ (3-pt, `(2,3)_a`, $P_1$)
  13. Dipole remainder $-\frac{N_c^2}{N_a^2}(P_1+P_2)D_{uu'}(\Gamma-\Gamma')(\bar\Gamma^*-\Gamma'^*)$ in `(3,3)`.

*(Note: structures 1–6 and 9–12 are genuinely 3-coordinate correlators of $(\bm{u},\bar{\bm{u}},\bm{z}')$ integrated against $\xi$-dependent kernels, NOT fixed-argument functions of $\bm{u}-\bar{\bm{u}}$ alone.)*

---

## 5. Numerical 2D-Lattice $SU(N_c)$ MV-Model & Gram-Matrix Verification

All simulations use `mv_lattice_gram.py` (periodic 2D lattice, $N_{\mathrm{rap}}$ path-ordered Gaussian color-charge slices, lattice Fourier Poisson solver, exact Hermitian matrix exponential via `eigh`, centered lattice $A^p = -i(\partial^p V)V^\dagger$ projected to traceless Hermitian, `g2mu = 1.4*sqrt((4/3)/C_F)` to hold $S_F(2)\approx 0.55$ constant across $N_c=2,3,4,5$, `m_ir = 0.25`, `stride = 2` on $G=16$ giving $64\times 160 = 10{,}240$ samples per kinematic point). Unitarity, determinant, and exact adjoint Casimir scaling $S_A^{(2)}(r)/[S_F^{(2)}(r)]^{N_c/C_F}$ are verified throughout.

### 5.1 Lattice convergence table ($N_c=3$, `g2mu=1.4`, `m_ir=0.25`)

| $N_{\mathrm{grid}}$ | $N_{\mathrm{cfg}}$ | $N_{\mathrm{rap}}$ | $S_F(2)$ | $S_F(4)$ | Casimir$(2)$ | Casimir$(4)$ | $\max\|VV^\dagger-I\|$ | $\max|\det V - 1|$ |
|---|---|---|---|---|---|---|---|---|
| 16 | 40 | 4 | $0.5827\pm 0.0035$ | $0.3123\pm 0.0068$ | 1.0018 | 0.9934 | $5.2\times 10^{-15}$ | $6.7\times 10^{-15}$ |
| 16 | 80 | 16 | $0.5536\pm 0.0024$ | $0.2915\pm 0.0043$ | 1.0019 | 1.0044 | $1.1\times 10^{-14}$ | $1.4\times 10^{-14}$ |
| 24 | 60 | 16 | $0.5303\pm 0.0019$ | $0.2481\pm 0.0033$ | 1.0009 | 1.0003 | $1.1\times 10^{-14}$ | $1.4\times 10^{-14}$ |
| 32 | 60 | 16 | $0.5290\pm 0.0014$ | $0.2462\pm 0.0027$ | 1.0008 | 1.0225 | $1.3\times 10^{-14}$ | $1.8\times 10^{-14}$ |
| 24 | 120 | 32 | $0.5275\pm 0.0012$ | $0.2485\pm 0.0021$ | 0.9993 | 0.9809 | $1.7\times 10^{-14}$ | $1.9\times 10^{-14}$ |

(Convergence includes one refinement beyond $G=16$ and $N_{\mathrm{rap}}=16$ used in the main $N_c$ scan: $S_F(2)$ shifts by $4\%$ from $G=16\to 24$ and $0.2\%$ from $G=24\to 32$, and by $0.5\%$ from $N_{\mathrm{rap}}=16\to 32$; Casimir scaling holds to $\le 0.2\%$ at $r=2$.)

### 5.2 Part A — Sea-quark TMD non-factorization, Gram rank, and odderon sensitivity

| $N_c$ | $S_F(2)$ | $\{Q_B, DQ_A, |D|^2Q_B\}$ $s/s_0$ | Noise floor | $L_2$ non-fact $\langle DQ_A\rangle$ | $N_c^2\times$ | $L_2$ non-fact $\langle |D|^2 Q_B\rangle$ | $N_c^2\times$ |
|---|---|---|---|---|---|---|---|
| 2 | 0.5514 | `[1.0000, 0.0766, 0.0148]` | 0.0263 | $0.3440\pm 0.0061$ | 1.376 | $0.2283\pm 0.0027$ | 0.913 |
| 3 | 0.5502 | `[1.0000, 0.1421, 0.0193]` | 0.0211 | $0.1835\pm 0.0023$ | 1.651 | $0.1376\pm 0.0016$ | 1.238 |
| 4 | 0.5482 | `[1.0000, 0.1837, 0.0218]` | 0.0074 | $0.1091\pm 0.0016$ | 1.745 | $0.0868\pm 0.0014$ | 1.389 |
| 5 | 0.5485 | `[1.0000, 0.2048, 0.0226]` | 0.0101 | $0.0725\pm 0.0007$ | 1.812 | $0.0603\pm 0.0008$ | 1.508 |

- Connected non-factorization is **56–97$\sigma$ nonzero** (from unrounded JSON: `DQ` gives $56.2\sigma, 79.6\sigma, 69.4\sigma, 96.7\sigma$ and `D2Q` gives $84.8\sigma, 84.5\sigma, 64.2\sigma, 80.0\sigma$ for $N_c=2,3,4,5$) and scales cleanly as $O(1/N_c^2)$ ($N_c^2\times$ plateaus at $\sim 1.7\text{–}1.8$ and $\sim 1.3\text{–}1.5$).
- In the C-even real MV ensemble, the 3rd singular value of $\{Q_B, DQ_A, |D|^2 Q_B\}$ is clearly above the split-half noise floor at $N_c=4$ (`2.9x`) and $N_c=5$ (`2.2x`), marginal at $N_c=3$ (`0.0193` vs `0.0211`), and below noise at $N_c=2$ (`0.0148` vs `0.0263`, reflecting $SU(2)$ reality $Q_A = Q_B$).
- **Odderon / event-by-event $\mathrm{Im}\,D$ check ($N_c=3$, $G=16, N_{\mathrm{rap}}=8, N_{\mathrm{cfg}}=120, r=2$):** Standard MV gives $\langle\mathrm{Im}\,D\rangle = -0.00155\pm 0.00101$ and pointwise $\langle|D|^2-\mathrm{Re}(D^2)\rangle = 2\langle(\mathrm{Im}\,D)^2\rangle = +0.00198\pm 0.00013$ (nonzero even in a C-even ensemble from event-by-event phase fluctuations!); adding a C-odd cubic fluctuation (`odd_coeff=0.8`) with an impact-parameter gradient (`asym_amp=0.5`) boosts this **7.5$\times$** to $+0.01477\pm 0.00093$ ($\langle\mathrm{Im}\,D\rangle = +0.00502\pm 0.00283$).

### 5.3 LO 2-pt and Part B NLO $qA\to qg(+g_3)$ Gram-matrix ranks & projection residuals

Normalized SVD spectra $s/s_0$ (split-half noise floor in parentheses) across 20 non-degenerate triangles $(\bm{u},\bar{\bm{u}},\bm{z}')$ and 12 pairs:

| $N_c$ | LO `qA->qg` (2) | LO `gA->gg` (10) | NLO +large-$N_c$ 3-pt (8) | NLO all 14 (incl. $1/N_c^2$) |
|---|---|---|---|---|
| 2 | `[1, 0.0610]` (0.0235) | `[1, 0.2007, 0.0512, 0.0035, 0..0]` (0.0539) | `[1, 0.597, 0.397, 0.162, 0.065, 0.033, 0.017, 0.008]` (0.0842) | 12 nonzero (2 exact zeros) (0.0907) |
| 3 | `[1, 0.0937]` (0.0221) | `[1, 0.2349, 0.0502, 0.0062, ..., 0.0006, 0]` (0.0297) | `[1, 0.522, 0.374, 0.190, 0.074, 0.033, 0.017, 0.008]` (0.0539) | `[1, 0.498, 0.320, 0.184, 0.066, 0.063, 0.032, 0.020, 0.012, 0.009, 0.005, 0.003, 0.002, 0.002]` (0.0573) |
| 4 | `[1, 0.1045]` (0.0149) | `[1, 0.2438, 0.0544, 0.0064, ..., 0.0005, 0.0002]` (0.0258) | `[1, 0.511, 0.381, 0.194, 0.080, 0.033, 0.017, 0.010]` (0.0304) | `[1, 0.491, 0.320, 0.183, 0.069, 0.066, 0.031, 0.019, 0.013, 0.008, 0.004, 0.003, 0.002, 0.001]` (0.0368) |
| 5 | `[1, 0.1091]` (0.0110) | `[1, 0.2505, 0.0548, 0.0075, ..., 0.0004, 0.0002]` (0.0175) | `[1, 0.513, 0.383, 0.197, 0.083, 0.034, 0.016, 0.010]` (0.0225) | `[1, 0.494, 0.320, 0.183, 0.070, 0.066, 0.031, 0.020, 0.013, 0.009, 0.003, 0.002, 0.002, 0.001]` (0.0299) |

Relative $L_2$ residuals when projecting each unintegrated NLO operator onto $\mathrm{span}\{\mathcal{F}_{qg}^{(1)},\mathcal{F}_{qg}^{(2)}\}$:

| $N_c$ | $\mathcal{G}_3^{(1)}$ | $\mathcal{G}_3^{(2)}$ | $\mathcal{O}_{33}^{(1)}$ | $\mathcal{O}_{33}^{(2)}$ | $\mathcal{Z}_{qA}^{(1)}$ | $\mathcal{Z}_{qA}^{(2)}$ | $\mathrm{Tr}(AA'M)$ | $\mathrm{Tr}(A'M)$ | $\mathcal{Q}_{3,A}$ | $\mathcal{Q}_{3,B}$ | $\mathcal{Z}_{qA}^{(1,\mathrm{fin})}$ | $\mathcal{Z}_{qA}^{(3)}$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | 0.107 | 0.498 | 0.600 | 0.489 | 0.455 | 0.767 | **0.000** | 0.467 | 0.181 | 0.190 | 0.455 | 0.629 |
| 3 | 0.103 | 0.614 | 0.465 | 0.295 | 0.464 | 0.639 | 0.124 | 0.231 | 0.180 | 0.135 | 0.310 | 0.521 |
| 4 | 0.105 | 0.666 | 0.455 | 0.283 | 0.495 | 0.576 | 0.127 | 0.191 | 0.184 | 0.123 | 0.284 | 0.493 |
| 5 | 0.102 | 0.679 | 0.448 | 0.276 | 0.508 | 0.558 | 0.124 | 0.188 | 0.183 | 0.117 | 0.285 | 0.489 |

At $N_c=5$, **6 of 8** leading-$N_c$ singular values and **7 of 14** full singular values lie cleanly above the noise floor (`0.0225` and `0.0299`), and every leading-$N_c$ 3-point operator exhibits $10\%\text{–}68\%$ irreducible component orthogonal to $\mathrm{span}\{\mathcal{F}_{qg}^{(1)},\mathcal{F}_{qg}^{(2)}\}$. (As an honest caveat, the $\bm{z}'$-integrated test `{D, F1, F2, int O33_2}` at $\xi=0.35$ yields residual `0.0579` ($N_c=3$), `0.0510` ($N_c=4$), `0.0482` ($N_c=5$), with 4th singular value `0.0060`–`0.0065` lying *below* the split-half noise floor `0.0098`–`0.0180`; thus our proof that $\mathcal{O}_{33}^{(1,2)}$ survives virtual cancellation is the exact algebraic $O(A^0 A'^0)$ theorem of Sec. 4.3, not this integrated 4th singular value.)

---

## 6. Weakest Steps and Explicitly Open Parts

1. **Non-soft / hard virtual corrections in $qA\to qg$ ($k_{3\perp}\sim P_\perp$, $z_3\sim 1$):** Not explicitly computed here in LCPT. While they are not expected to cancel the semi-hard $k_{3\perp}\sim Q_s$, $\xi\in(0,1)$ 3-point operators (by both $O(A^0 A'^0)$ order counting and momentum scaling), their finite coefficient functions and exact color structures remain to be computed.
2. **Gluon-initiated real+virtual channels ($gA\to gg(+g)$ and $gA\to q\bar q(+g)$):** Not yet decomposed at finite $N_c$ (beyond the LO basis and the sea-quark $gA\to qg(\bar q)$ channel).
3. **MV initial condition vs JIMWLK-evolved correlators & statistical floor of `int O33_2`:** Our numerical Gram-matrix checks use the Gaussian MV initial condition (no JIMWLK evolution of the 3-point correlators), and the smaller $O(1/N_c^2)$ 3-point singular values and the $\bm{z}'$-integrated 4th singular value of $\mathcal{O}_{33}^{(2)}$ lie below the split-half noise floor at $N_{\mathrm{cfg}}=160$ (though the exact algebraic identities and Haar $SU(N_c)$ tests hold to $\le 10^{-15}$).
4. **All-order single-log Sudakov behavior:** We identify the distinct recoil phases between `(1,2)` and $V_{2,1}$ at $\xi\to 1, k_3\sim Q_s$, but do not perform a two-loop / all-order resummation check.
5. **Published source mismatches noted transparently:** `2604.07509` App. E lines 2296–2298 ($S_{q\bar q g}^{q\bar q g,(5)}$ prefactor/signs) and `2503.16162` App. B ($\Gamma_C$ polarization sum).

---

## 7. Files and Reproduction Command

All deliverables reside in `submission/PC-015082/`:
- `color_algebra_lo_seaquark.py` $\to$ `data/color_algebra_lo_seaquark.json`
- `qgg_4d_qcd_check.py` $\to$ `data/qgg_4d_qcd_check.json`
- `qgg_semihard_fierz_virtual.py` $\to$ `data/qgg_semihard_fierz_virtual.json`
- `mv_lattice_gram.py` $\to$ `data/mv_lattice_gram.json`
- `reproduce.sh` (runs all 4 scripts single-threaded; total runtime ~3.5 min).

**Exact reproduction command:**
```bash
bash submission/PC-015082/reproduce.sh
```

**References opened and cited:**
- `arXiv:2009.11930` (Iancu & Mulian, forward trijet production in $pA$ collisions, real corrections)
- `arXiv:2503.16162` (Caucal, Guerrero Morales, Iancu, Salazar, Yuan, *Phys. Lett. B*, sea-quark TMDs at small $x$)
- `arXiv:2510.08454` (Caucal, Iancu, Salazar, Yuan, *JHEP* 03 (2026) 198, gluon splitting at small $x$)
- `arXiv:2512.21466` (Caucal, Kang, Korcyl, Salazar, Schenke, Stebel, Venugopalan, Zhao, forward di-hadron notation)
- `arXiv:2604.07509` (Caucal, Guerrero Morales, Salazar, forward trijet production in $pA$ collisions: gluon-initiated channel, App. E)
- `arXiv:2610.26004` (Caucal & Salazar, Oct 2026 review, Sec. 7 open problem)
