# PC-015082: Survival of a Finite Wilson-Line TMD Operator Basis at NLO for Forward Proton–Nucleus Dihadrons

**Recommended verdict:** `partial` (rigorous, exact results for the complete LO finite-$N_c$ basis, the complete finite-$N_c$ sea-quark TMD sector, and the quark-initiated semi-hard/soft real + virtual ($V_1 + V_2$) + collinear NLO $q+A\to q+g(+g_3)$ sector at both large $N_c$ and finite $N_c$, including a rigorous proof of non-closure onto the two LO $qg$ TMD operators $\{\mathcal{F}_{qg}^{(1)},\mathcal{F}_{qg}^{(2)}\}$; hard non-soft virtual coefficient functions in $qA\to qg$, full finite-$N_c$ $gA\to gg(+g)$ and $gA\to q\bar q(+g)$, and all-order single-log resummation remain open).

---

## 1. Executive Summary and Main Theorems

We investigate the survival of a finite target Wilson-line TMD operator basis in hybrid dilute–dense CGC factorization for nearly back-to-back forward dijets/dihadrons ($K_\perp \sim Q_s \ll P_\perp$) in $pA$ collisions, addressing the open question posed in `arXiv:2610.26004` (Sec. 7) and building on `2009.11930`, `2503.16162`, `2510.08454`, `2208.13872`, and `2604.07509`.

**Key precision distinction.** One must distinguish two separate notions of "basis survival":
1. **Hard-factor / $\vartheta$-channel universality:** whether the cross section still factorizes into the *same finite number* of hard-process-independent, $\vartheta$-independent, $P_\perp$-independent (up to jet-cone cutoff $\xi_0$) target correlators as at LO (the paradigm established for DIS in `2510.08454`, where 1 WW correlator $\mathcal{W}^{mn}$ is replaced by $\mathcal{W}^{mn} + \Delta\mathcal{W}_{\mathcal{R}}^{mn}$).
2. **Closure onto the finite basis of LO 2-point Wilson-line TMD operators $\{\mathcal{F}_{qg}^{(1)}, \mathcal{F}_{qg}^{(2)}\}$:** whether, after combining real and one-loop virtual graphs ($V_1 + V_2$) and subtracting JIMWLK rapidity, CSS Sudakov, and collinear DGLAP contributions, the remaining leading-power $\bm{K}_\perp$-dependent cross section can be expressed purely in terms of $\{\mathcal{F}_{qg}^{(1)}, \mathcal{F}_{qg}^{(2)}\}$ — under constant coefficients (**Closure 1**), target-independent $K_\perp$-dependent coefficients (**Closure 2**), or target-independent linear integral operators / convolutions (**Closure 3**), defined precisely in Sec. 4.3.2.

Our exact analytical, symbolic ($SU(N_c)$ Fierz), 4D light-cone-gauge QCD, and 2D-lattice $SU(N_c)$ McLerran–Venugopalan (MV) numerical results establish the following four results:

- **Result A (Exact LO finite-$N_c$ basis & $SU(3)$ reduction):** We obtain exact closed-form finite-$N_c$ expressions for all three LO channels ($qA\to qg$, $gA\to q\bar q$, $gA\to gg$, verified to $\le 8.05\times 10^{-16}$ on Haar $SU(N_c)$ for $N_c=2,3,4,5$). The 10-operator `gA->gg` span has exact algebraic rank **4** ($N_c=2$), **9** ($N_c=3$, via an explicit Cayley–Hamilton identity verified to $2.87\times 10^{-16}$ on Haar and $1.73\times 10^{-16}$ on the MV lattice), and **10** ($N_c=4,5$).
- **Result B (Part A — Complete finite-$N_c$ sea-quark TMD sector):** Using exact Fierz algebra cross-checked against `2604.07509` App. E ($S^{(1)}\text{–}S^{(5)}$) and `2503.16162`, **all hexapoles and octupoles cancel identically** in the correlation limit ($z\to x$, $z'\to x'$, $y'\to y$). For $g+A\to q+g+(\bar q)$, combining our exact Haar-verified color traces (`AA`, `BB`, `AB`) with Ward-verified 4D QCD $gq\to gq$ color-ordered amplitudes yields the exact finite-$N_c$ generalization of `2503.16162` Eq. (`eq:pA-qg-final`):
  $$\frac{d\sigma^{gA\to gq+X}}{d^2\bm{P}_\perp d^2\bm{K}_\perp dz_q dz_g} = \delta(1-z_q-z_g)\frac{\alpha_s^2(1+z_g^2)}{2z_q P_\perp^4}\!\left[\frac{N_c^2}{N_c^2-1}\,xq^{(3)}_{\mathrm{exact}} + \frac{N_c^2 z_g^2 - (1-z_g)^2}{N_c^2-1}\,xq^{(2)}_{\mathrm{exact}} - \frac{N_c^2(1+z_g^2)-(1-z_g)^2}{N_c^2(N_c^2-1)}\,xq^{(1)}\right].$$
  At finite $N_c$, a finite **3-operator** basis $\{xq^{(1)}, xq^{(2)}_{\mathrm{exact}}, xq^{(3)}_{\mathrm{exact}}\}$ survives, but closure onto the large-$N_c$ factorized basis of `2503.16162` fails via: (i) $xq^{(1)}$ at $O(1/N_c^2)$, (ii) connected non-factorization $\langle DQ_A\rangle \neq \langle D\rangle\langle Q_A\rangle$ and $\langle |D|^2 Q_B\rangle \neq \langle |D|^2\rangle\langle Q_B\rangle$ scaling as $O(1/N_c^2)$ (measured at $56\text{–}97\sigma$ in our MV lattice suite), (iii) $|D_{xx'}|^2$ replacing $(D_{xx'})^2$ (sensitive to event-by-event $\mathrm{Im}\,D$ fluctuations and any odderon), and (iv) a **sign change** of the $xq^{(2)}_{\mathrm{exact}}$ coefficient for $z_g < 1/(N_c+1)$ (i.e. $z_g < 1/4$ at $N_c=3$). We also identify and verify a prefactor/sign mismatch in `2604.07509` App. E lines 2296–2298 for $S_{q\bar q g}^{q\bar q g,(5)}$ (verified to $\le 1.67\times 10^{-16}$ at general coordinates).
- **Result C (Theorem 1 — Exact finite-$N_c$ hard-factor factorization for semi-hard/soft $q+A\to q+g+(g_3)$):** In the leading-power back-to-back semi-hard regime $K_\perp \sim k_{3\perp} \sim Q_s \ll P_\perp$, $z_3 \sim k_{3\perp}^2/P_\perp^2 \ll 1$, $\xi = M_{qg}^2/(M_{qg}^2 + k_{3\perp}^2/z_3)\in(0,1)$:
  1. The LO hard tensor $H^{np}(\bm{P}) = \frac{1}{P_\perp^2}(\delta^{np} - 2P^n P^p/P_\perp^2)$ factorizes identically out of all real amplitude pieces ($\mathcal{T}_3 - (\mathcal{T}_1 + \mathcal{T}_2)$) — crucially including the instantaneous-propagator term $\frac{\mathcal{M}_g^2}{2(q^2+\mathcal{M}_g^2)}\delta^{mp}$ in $\Gamma^{mp}(\bm{q};\mathcal{M}_g^2)$, verified against exact 4D light-cone-gauge QCD (all 6 permutations, 3g+4g vertices, Ward err $1.05\times 10^{-10}$) and matching `2510.08454` Eq. (`eq:DF1R-full-dilute`) to $1.1\text{–}2.2\times 10^{-16}$.
  2. **All 10 real color pairings** in $|\mathcal{M}_{\mathcal{R}}|^2$ **and all three crossing-virtual ($V_2$) sums** — $V_{2,1}^q + V_{2,1}^g \equiv (1,2)$, $V_{2,3}^q + V_{2,3}^g \equiv (2,3)_a$, and the after-shockwave hard-splitting topology $V_{2,\mathrm{after}} \equiv (1,3)_c$ (verified in 4D LC-gauge QCD to have color ratio $-(1-\vartheta)$ and tensor numerator $k_3^m k_3^p - \frac{1}{2}\mathcal{M}_g^2 \delta^{mp}$) — lie **identically in $\mathrm{span}\{1, \Phi(\vartheta; N_c)\}$** at *every* finite $N_c \ge 2$, where $\Phi(\vartheta; N_c) \equiv (1-\vartheta)^2 - \vartheta^2/N_c^2$. In particular, the $(1,3)_a=(2,3)_c$ polynomial satisfies
     $$\left(1 - \vartheta + \frac{\vartheta}{N_c^2}\right)^2 = \frac{1}{N_c^2}\cdot 1 + \frac{N_c^2 - 1}{N_c^2}\,\Phi(\vartheta; N_c),$$
     and the $O(1/N_c^2)$ commutator term $\frac{2N_c}{(N_c^2-1)^2}\mathrm{Tr}(A[A',VV'^\dagger])$ in $(2,2)$ multiplies $P_1 = 1$. Hence, in the sense of hard-factor universality, **the 2 $\vartheta$-channels $\{1, \Phi(\vartheta; N_c)\}$ survive identically even at finite $N_c$** (the $pA$ analog of `2510.08454` for DIS, with 1 WW TMD $\to$ 2 $qg$ TMDs $\Delta\mathcal{F}_{qg}^{(1,2)}(x,\bm{K}_\perp; P_\perp^2)$).
- **Result D (Theorem 2 — Rigorous obstruction to closure onto the 2 LO operators $\{\mathcal{F}_{qg}^{(1)}, \mathcal{F}_{qg}^{(2)}\}$):** Because $\mathrm{Tr}(\tilde{A}^p V_{\bm{u}} V_{\bar{\bm{u}}}^\dagger \tilde{A}'^{p'}) = N_c \partial_u^p \partial_{\bar u}^{p'} D_{u\bar u}$ (with $\tilde{A}^p \equiv g A^p = -i(\partial^p V)V^\dagger$), naive counting of explicit $A$ factors does *not* establish non-closure. Instead, integration by parts in the $P_2 = \Phi(\vartheta; N_c)$ channel **collapses all 10 real pairings and all virtual $V_1 + V_2$ graphs ($V_1 + V_{2,1} + V_{2,3} + V_{2,\mathrm{after}}$) exactly at finite $N_c$** onto just two target momentum-space correlators — the single dipole $S(\bm{q})$ and the double dipole $S_2(\bm{q}_1,\bm{q}_2)$ — with **exact cancellation of all explicit $O(1/N_c^2)$ color factors** (verified on strong non-perturbative $SU(2)$ and $SU(3)$ fields to relative error $1.33\times 10^{-6}$ and $4.39\times 10^{-7}$). Evaluating the virtual loop integral analytically gives $J_{V_2}(r = \mathcal{M}_g^2/\Delta^2) = \frac{1}{8\pi}\ln|1 - r^2|$ (checked to $1.18\times 10^{-14}$), and integrating $\mathcal{M}_g^2 = z_3 M_{qg}^2 \in [0, \Lambda_M^2]$ after exact JIMWLK ($\mathcal{M}_g^2 = 0$) subtraction yields the explicit $\bm{K}_\perp$-dependent Real + $V_1$ + $V_2$ sum:
  $$\Delta\mathcal{F}_{qg,\mathrm{R+V}}^{(2)}(\bm{K}; \Lambda_M^2) = 4\alpha_s\frac{N_c^3}{N_c^2-1}\left[C_{\rm DL}(\bm{K})\ln^2\!\left(\frac{\Lambda_M^2}{K_\perp^2}\right) + C_{\rm SL}(\bm{K})\ln\!\left(\frac{\Lambda_M^2}{K_\perp^2}\right) + C_{\rm fin}(\bm{K})\right],$$
  which reproduces exact UV/IR finiteness for all $\mathcal{M}_g^2 \ge 0$, exact real + virtual BK/JIMWLK evolution as $\mathcal{M}_g^2\to 0$, exact CSS double log $C_{\rm DL}(\bm{K}) = -\frac{1}{8\pi} K_\perp^2 S(\bm{K})$, exact dilute $P_{g^*\to g^*g}$ kernel (`2510.08454` Eq. (`eq:TMD-Pgg-unpol`), with $C_{\rm SL}^{\rm dil}\equiv 0$), and exact collinear DGLAP constant $-\frac{11}{6}\frac{M_2}{K_\perp^2}$. Subtracting JIMWLK, CSS double log, collinear DGLAP, and even the entire exact dilute linear operator $\mathcal{L}_{\rm dil}[\mathcal{F}_{qg}^{(2)}]$ leaves the irreducible double-dipole obstruction (at large $K_\perp \gg Q_s$):
  $$\Delta\mathcal{F}_{qg,\mathrm{R+V}}^{(2)}(\bm{K}) - \mathcal{L}_{\rm dil}\big[\mathcal{F}_{qg}^{(2)}\big](\bm{K}) = 4\alpha_s\frac{N_c^3}{N_c^2-1}\frac{M_{22}}{K_\perp^4}\left[-\frac{1}{2}\ln\!\left(\frac{\Lambda_M^2}{K_\perp^2}\right) + \frac{19}{60}\right] + O\!\left(\frac{Q_s^6}{K_\perp^6}\right)$$
  (with $\frac{19}{60}\to\frac{17}{30}$ under the $k_3$-dependent jet-cone cutoff $\Lambda_M^2(k_3) = k_3 P_\perp/R$, and $M_{22} \equiv \int_{\bm{q}_1,\bm{q}_2} q_1^2 q_2^2 S_2(\bm{q}_1,\bm{q}_2) = \langle[\frac{1}{N_c}\mathrm{Tr}(\tilde{A}^p\tilde{A}^p)]^2\rangle \ge M_2^2 > 0$). Using this exact $\bm{K}_\perp$-dependent formula, we **prove rigorously** that neither $C_{\rm SL}(\bm{K})$ nor the purely finite remainder $C_{\rm fin}^{\rm sub}(\bm{K})$ closes onto $\{\mathcal{F}_{qg}^{(1)}, \mathcal{F}_{qg}^{(2)}\}$ under **Closure 1** (constant coefficients), **Closure 2** ($K_\perp$-dependent coefficients), or **Closure 3** (arbitrary target-independent linear integral operators / convolutions) — at **both large $N_c$ and every finite $N_c \ge 2$**:
  - **Analytically in GBW & Gaussian MV models:** In GBW, $\mathcal{F}_{qg}^{(1)}$, $\mathcal{F}_{qg}^{(2)}$, and *all* virtual graphs (soft, semi-hard, or hard) decay exponentially ($O(e^{-K_\perp^2/(3Q_s^2)})$ and $O(e^{-K_\perp^2/Q_s^2})$), whereas $C_{\rm SL}(\bm{K}) \sim -\frac{Q_s^4}{2 K_\perp^4}$ and $C_{\rm fin}^{\rm sub}(\bm{K}) \sim -\frac{77 Q_s^4}{60 K_\perp^4}$ decay as exact power laws (refuting Closures 1 & 2, and showing hard virtual graphs cannot cancel the obstruction). For Closure 3, the dilute limit forces $\mathcal{L}_1 + \mathcal{L}_2 = \mathcal{L}_{\rm dil}$, leaving $\mathcal{L}_1(\mathcal{F}_{qg}^{(1)} - \mathcal{F}_{qg}^{(2)})$; in the large-$N_c$ Gaussian MV model, $\int (\mathcal{F}_{qg}^{(1)} - \mathcal{F}_{qg}^{(2)}) = \int \ell^2 (\mathcal{F}_{qg}^{(1)} - \mathcal{F}_{qg}^{(2)}) = 0$ identically (killing all twist-expandable kernels at $O(K_\perp^{-4})$), and even the unique logarithmic Mellin kernel gives target-dependent $I_{\rm log}/M_2^2 = +0.47188$ (GBW) vs $+0.38629$ (1-scale MV) vs $R_{12}(r)\to 0$ (2-scale MV as $r=\Lambda_2^2/\Lambda_1^2\to\infty$).
  - **Zero-regularity-assumption algebraic disproof of Closure 3 for all $N_c \ge 2$:** On smooth compactly supported Cartan plane-wave $SU(N_c)$ ensembles $V(\bm{x}) = \exp(i(\bm{p}\cdot\bm{x})H)$, $C_{\rm SL}^{\rm Real}\equiv 0$ pointwise (exact identity, checked to $1.33\times 10^{-15}$), leaving closed-form $C_{\rm SL}^{\rm Virt}$, while for $|\bm{K}| > 2 p_{\max}$ the virtual term vanishes and $(C_{\rm fin} - C_{\rm fin}^{\rm dil})$ has an exact analytic large-$K_\perp$ expansion. For every even $N_c \ge 2$, a single ensemble $(H_0,\rho)$ has $\mathcal{F}_{qg}^{(1)} - \mathcal{F}_{qg}^{(2)} \equiv 0$ yet $C_{\rm SL} = 2\pi\ln(2)\, K_\perp^2\rho(\bm{K}) > 0$ and $C_{\rm fin} - C_{\rm fin}^{\rm dil} = +\frac{43}{30}\frac{M_{p^4}}{K_\perp^4} + O(K_\perp^{-6}) > 0$; for every $N_c \ge 3$ (including $N_c = 3$), an explicit 3-ensemble combination $W_1 + c_2 W_2 + c_3 W_3$ satisfies $\sum a_\alpha (\mathcal{F}_{qg}^{(1)} - \mathcal{F}_{qg}^{(2)})[W_\alpha] \equiv 0$ identically for all $\bm{K}\in\mathbb{R}^2$ yet both $\sum a_\alpha C_{\rm SL}[W_\alpha](\bm{K}) \not\equiv 0$ and $\sum a_\alpha (C_{\rm fin} - C_{\rm fin}^{\rm dil})[W_\alpha](\bm{K}) = \frac{529 N_c - 816}{560 N_c^2(N_c - 2)}\frac{M_{p^6}}{K_\perp^6} + O(K_\perp^{-8}) > 0$!
  - **Numerically above noise on the 2D-lattice $SU(N_c)$ MV model ($N_c=2,3,4,5$):** With consistent spectral (and centered-difference) derivatives, the exact finite-$N_c$ $K$-dependent $C_{\rm SL}$ and nonlinear finite obstruction $C_{\rm fin} - C_{\rm dil}$ exhibit projection residuals onto $\mathrm{span}\{\mathcal{F}_{qg}^{(1)}, \mathcal{F}_{qg}^{(2)}\}$ of $0.199\text{–}0.444$ ($18.1\text{–}26.0\sigma$; $54.3\text{–}97.5\sigma$ centered-diff) and $0.332\text{–}0.465$ ($11.1\text{–}14.0\sigma$; $31.9\text{–}54.4\sigma$ centered-diff), with all 3 singular values above the split-half noise floor for $C_{\rm SL}$ at $N_c=2\text{–}5$ and for $C_{\rm fin}-C_{\rm dil}$ at $N_c=4,5$; and a 6-ensemble $SU(3)$ multi-target Closure 2 test at fixed $|K|=0.393$ rejects Closure 2 at $19.8\sigma$ ($C_{\rm SL}$) and $25.2\sigma$ ($C_{\rm fin} - C_{\rm dil}$).

---

## 2. Exact LO Finite-$N_c$ Wilson-Line Operator Basis

Let $M \equiv V_{\bm{u}} V_{\bar{\bm{u}}}^\dagger$, $D_{ab} \equiv \frac{1}{N_c}\mathrm{Tr}(V_{\bm{a}} V_{\bm{b}}^\dagger)$ (so $D \equiv D_{u\bar u}$), $A^p(\bm{u}) \equiv -\frac{i}{g}(\partial^p V_{\bm{u}})V_{\bm{u}}^\dagger$, $\tilde{A}^p(\bm{u}) \equiv g A^p(\bm{u}) = -i(\partial^p V_{\bm{u}})V_{\bm{u}}^\dagger$, $A' \equiv A^{p'}(\bar{\bm{u}})$, $N_a \equiv N_c^2 - 1$, $C_F \equiv \frac{N_c^2-1}{2N_c}$, and define the universal $\vartheta$-polynomial:
$$\Phi(\vartheta; N_c) \equiv (1-\vartheta)^2 - \frac{\vartheta^2}{N_c^2} = \frac{(N_c\vartheta - N_c - \vartheta)(N_c\vartheta - N_c + \vartheta)}{N_c^2}.$$
Here $\vartheta = k_g^+/q^+$ is the longitudinal momentum fraction of the outgoing gluon (in $qA\to qg$) or quark (in $gA\to q\bar q, gA\to gg$). Expanding the LO color operators to $O(r^p \bar r^{p'})$ and contracting with exact $SU(N_c)$ Fierz identities (`color_algebra_lo_seaquark.py`, 50 Haar samples per $N_c$):

1. **$q+A\to q+g$** (norm $N_c C_F$, max Haar err $1.94\times 10^{-16}$ to $7.25\times 10^{-16}$):
   $$\frac{\mathrm{Tr}(\delta C_{\mathrm{LO}}^{\prime\dagger}\,\delta C_{\mathrm{LO}})}{N_c C_F} = \frac{1}{N_a}\Big[\mathrm{Tr}(A'A)\mathrm{Tr}(VV'^\dagger) + N_c\,\Phi(\vartheta; N_c)\,\mathrm{Tr}(AM A')\Big].$$
   Closes onto the **same 2 operators** $\{\widetilde{\mathcal{F}}_{qg}^{(1)}, \widetilde{\mathcal{F}}_{qg}^{(2)}\}$ at all finite $N_c$. Notice that in momentum space (putting $\tilde{A}^p = g A^p$ and contracting $p=p'$):
   $$\mathcal{F}_{qg}^{(1)}(\bm{K}) \equiv \frac{N_c}{N_a}\int d^2\bm{r}\,e^{-i\bm{K}\cdot\bm{r}}\left\langle\mathrm{Tr}\big(\tilde{A}^p(\bm{r})\tilde{A}^p(\bm{0})\big)\,D(\bm{r})\right\rangle,$$
   $$\mathcal{F}_{qg}^{(2)}(\bm{K}) \equiv \frac{N_c}{N_a}\int d^2\bm{r}\,e^{-i\bm{K}\cdot\bm{r}}\left\langle\mathrm{Tr}\big(\tilde{A}^p(\bm{r}) V_{\bm{r}} V_{\bm{0}}^\dagger \tilde{A}^p(\bm{0})\big)\right\rangle = \frac{N_c^2}{N_a}\,K_\perp^2 S(\bm{K}),$$
   where $S(\bm{K}) \equiv \int d^2\bm{r}\, e^{-i\bm{K}\cdot\bm{r}}\langle D(\bm{r})\rangle$ (normalized so $\int \frac{d^2\bm{q}}{(2\pi)^2} S(\bm{q}) = 1$).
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
- **Exact dilute check:** Setting $xq^{(3)}_{\mathrm{exact}} = xq^{(2)}_{\mathrm{exact}} = xq^{(1)}$ yields $2z_g\left[1 + \frac{C_F}{C_A}\frac{(1-z_g)^2}{z_g}\right] = 2z_g\left[1 + \frac{C_F}{C_A}\frac{\hat t^2}{-\hat s\hat u}\right]$ identically for all $N_c$ and $z_g$ (verified symbolically to `1`).
- **Large-$N_c$ limit:** Recovers `2503.16162` Eq. (`eq:pA-qg-final`), $xq^{(3)} + z_g^2 xq^{(2)}$, identically.
- **Concrete finite-$N_c$ prediction:** The weight $\frac{N_c^2 z_g^2 - (1-z_g)^2}{N_c^2-1}$ on $xq^{(2)}_{\mathrm{exact}}$ **changes sign** at $z_g < \frac{1}{N_c+1}$ ($z_g < 1/4$ for $N_c=3$, $z_g < 1/3$ for $N_c=2$); the total cross section stays positive because $xq^{(3)}_{\mathrm{exact}}$ and $-xq^{(1)}$ dominate.
- **Note on `2503.16162` App. B:** Direct symbolic contraction of $\Gamma_A+\Gamma_C$ and $\Gamma_B-\Gamma_C$ as printed in `2503.16162` App. B (lines 636–645) did not reproduce $z_g^2 : 1$ in the large-$N_c$ limit (giving $T_{AA}=2(z_g^4+13z_g^2-20z_g+8)/(z_g-1)^2$, $T_{BB}=2(9z_g^2-12z_g+5)/(z_g-1)^2$), indicating a likely transcription typo in App. B's $\Gamma_C$; we therefore used the Ward-verified 4D QCD color-ordered amplitudes above, which reproduce `eq:pA-qg-final` and the textbook $gq\to gq$ limit exactly.

---

## 4. Part B — Quark-Initiated NLO Channel $q+A\to q+g+(g_3)$

### 4.1 Exact leading-power real-emission master amplitude (verified vs 4D QCD)
In the back-to-back semi-hard/soft regime $K_\perp \sim k_{3\perp} \sim Q_s \ll P_\perp$, $z_3 \sim k_{3\perp}^2/P_\perp^2 \ll 1$, with $\mathcal{M}_g^2 \equiv z_3 M_{qg}^2$ (and target momentum fraction $\xi = M_{qg}^2/(M_{qg}^2 + k_{3\perp}^2/z_3) \in (0,1)$, so $\mathcal{M}_g^2 = \frac{\xi}{1-\xi} k_{3\perp}^2$), summing all 9 regular LCPT diagrams (`I_a,I_c,I_b`, `Q_a,Q_c,Q_b`, `G_a,G_c,G_b` from `2009.11930` Eqs. (`qgg1_tot`) and (`qgg2_tot`)) **plus** the $O(1)$ instantaneous quark/gluon diagrams (from `2009.11930` Eqs. (`qgg1_inst`), (`vertexXi`), (`vertexPi`)) yields the exact factorized amplitude (in terms of $\tilde{A}^p \equiv g A^p = -i(\partial^p V)V^\dagger$):
$$\mathcal{M}_{\mathcal{R}}^{cd,mn}(\bm{P},\bm{K},\bm{k}_3;\mathcal{M}_g^2) = H^{np}(\bm{P})\Big[\mathcal{T}_3^{cd,mp} - \big(\mathcal{T}_1^{cd,mp} + \mathcal{T}_2^{cd,mp}\big)\Big],$$
where $H^{np}(\bm{P}) = \frac{1}{P_\perp^2}\left(\delta^{np} - \frac{2P^n P^p}{P_\perp^2}\right)$ satisfies $\sum_n H^{np}H^{np'} = \frac{1}{P_\perp^4}\delta^{pp'}$, $\Gamma^{mp}(\bm{q};\mathcal{M}_g^2) = \frac{q^m q^p + \frac{1}{2}\mathcal{M}_g^2\delta^{mp}}{q^2 + \mathcal{M}_g^2}$ is identical to the `2510.08454` Eq. (`eq:splitting-before-SW`) kernel, and:
- $\mathcal{T}_1^{cd,mp}$ ($\mathcal{M}_g^2$-independent, 3-pt color): $\int_{\bm{u},\bm{z}'} e^{-i\bm{K}\cdot\bm{u}-i\bm{k}_3\cdot\bm{z}'}\int_{\bm{l}_3} e^{-i\bm{l}_3\cdot(\bm{u}-\bm{z}')}\frac{l_3^m}{l_3^2}\,\tilde{C}_1^{cd,p}(\bm{u},\bm{z}')$, with $\tilde{C}_1^{cd,p} = \tilde{D}^{d,p} t^a U^{ca}_{\bm{z}'}$ and $\tilde{D}^{d,p} = [\tilde{A}^p t^d - (1-\vartheta)t^d \tilde{A}^p]V_{\bm{u}}$.
- $\mathcal{T}_2^{cd,mp}$ ($\mathcal{M}_g^2$-independent, 2-pt color): $-\frac{k_3^m}{k_3^2}\int_{\bm{u}} e^{-i(\bm{K}+\bm{k}_3)\cdot\bm{u}}\,\tilde{C}_2^{cd,p}(\bm{u})$, with $\tilde{C}_2^{cd,p} = t^c \tilde{D}^{d,p} + i f^{dce} \tilde{D}^{e,p}$.
- $\mathcal{T}_3^{cd,mp}$ ($\mathcal{M}_g^2$-dependent, pure $V,V^\dagger$, vanishes as $(1-\xi)$ for $\xi\to 1$): $\int_{\bm{u},\bm{z}'} e^{-i\bm{K}\cdot\bm{u}-i\bm{k}_3\cdot\bm{z}'}\int_{\bm{l}_3} e^{-i\bm{l}_3\cdot(\bm{u}-\bm{z}')}\Gamma^{mp}(\bm{l}_3;\mathcal{M}_g^2)\,C_3^{cd}(\bm{u},\bm{z}') - \Gamma^{mp}(\bm{k}_3;\mathcal{M}_g^2)\int_{\bm{u}} e^{-i(\bm{K}+\bm{k}_3)\cdot\bm{u}}\,C_3^{cd}(\bm{u},\bm{u})$, with $C_3^{cd}(\bm{u},\bm{z}') = [t^e t^d - (1-\vartheta)t^d t^e](U_{\bm{u}} U_{\bm{z}'}^\dagger)^{ec} V_{\bm{u}}$.

*(Critical sign & instantaneous checks: expanding $V = 1 + ig\alpha$ gives $(\mathcal{T}_1 + \mathcal{T}_2)|_{O(g\alpha)} = +\frac{k_3^m \ell^p}{k_3^2} g f^{aec}\tilde\alpha^a(\bm{\ell})[t^e,t^d]_\vartheta$, so the relative minus sign in $\mathcal{T}_3 - (\mathcal{T}_1 + \mathcal{T}_2)$ is uniquely fixed by matching $\Gamma^{mp}(\bm{k}_3) - \Gamma^{mp}(-\bm{K}) - \frac{k_3^m \ell^p}{k_3^2}$, and is verified non-perturbatively in Sec. 4.3.1; omitting the instantaneous $\frac{\mathcal{M}_g^2}{2(q^2+\mathcal{M}_g^2)}\delta^{mp}$ piece changes the dilute ratio from $0.88693$ to $3.087$ at $\xi=0.1$.)*

**Verification against exact 4D light-cone-gauge ($A^+=0$) tree-level QCD (`qgg_4d_qcd_check.py`):**
Summing all 6 permutations of $(g^*, g, g_3)$ with color-ordered 3g and 4g vertices (all 5 Ward identities satisfied to $1.05\times 10^{-10}$, $\lambda = 10^{-4}$):
- **Regime A (DGLAP, $|\bm{K}|=1, |\bm{\ell}|=0.01$):** ratio $|\mathcal{M}|^2/|\mathcal{M}_{\mathrm{LO}}|^2$ normalized by $4N_c/(\lambda^2 k_3^2)$ matches $[1-\xi(1-\xi)]^2$:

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

The agreement across $\phi_P=0$ and $\phi_P=0.7$ confirms complete factorization of $H^{np}(\bm{P})$ (with $\bm{k}_g = \bm{\ell}-\bm{K} = +\bm{k}_3$ in `2510.08454` Eq. (`eq:DF1R-full-dilute`) matching $|H\Gamma|^2$ to $1.1\text{–}2.2\times 10^{-16}$).

### 4.2 Theorem 1 — Exact finite-$N_c$ $(P_1=1,\; P_2=\Phi(\vartheta;N_c))$ decomposition
Using the exact symbolic $SU(N_c)$ Fierz engine (`qgg_semihard_fierz_virtual.py`, independently verified on Haar-random $SU(N_c)$ to max error $2.79\times 10^{-16}$ ($N_c=2$), $2.00\times 10^{-16}$ ($N_c=3$), $3.39\times 10^{-16}$ ($N_c=4$), $9.46\times 10^{-16}$ ($N_c=5$)), **every** real pairing in $|\mathcal{M}_{\mathcal{R}}|^2$ and **all three** crossing-virtual $V_2$ topologies (normalized by $N_c C_F^2$; LO by $N_c C_F$) lie strictly in $\mathrm{span}\{P_1=1,\; P_2=\Phi(\vartheta;N_c)\}$:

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
| `(1,3)_c` $\langle C_1'|C_{3c}\rangle = V_{2,\mathrm{after}}$ | $\frac{N_c}{N_a^2}\mathrm{Tr}(A'V_z V'^\dagger VV_z^\dagger)$ | $\frac{N_c^2}{N_a^2}\mathrm{Tr}(A'V_z V'^\dagger)\mathrm{Tr}(VV_z^\dagger) - \frac{N_c}{N_a^2}\mathrm{Tr}(A'VV'^\dagger)$ |
| `(2,3)_a` $\langle C_2'|C_{3a}\rangle =V_{2,3}^{\mathrm{sum}}$ | $\frac{N_c}{N_a^2}\big[\mathrm{Tr}(A'V_z V^\dagger)\mathrm{Tr}(VV'^\dagger)\mathrm{Tr}(VV_z^\dagger)-\mathrm{Tr}(A'VV_z^\dagger)\mathrm{Tr}(VV'^\dagger)\mathrm{Tr}(V^\dagger V_z)+\mathrm{Tr}(A'VV_z^\dagger VV'^\dagger V_z V^\dagger)\big]$ | $\frac{N_c^2}{N_a^2}\mathrm{Tr}(A'V_z V'^\dagger)\mathrm{Tr}(VV_z^\dagger) - \frac{N_c}{N_a^2}\mathrm{Tr}(A'VV'^\dagger)$ |

Exact identities verified symbolically in `qgg_semihard_fierz_virtual.py`:
- $V_{2,1}^q + V_{2,1}^g \equiv (1,2)$, $V_{2,3}^q + V_{2,3}^g \equiv (2,3)_a$, and $V_{2,\mathrm{after}} \equiv \langle D' | [t^c t^d - (1-\vartheta)t^d t^c] V_{\bm{u}} V_{\bm{z}'}^\dagger t^c V_{\bm{z}'} \rangle \equiv (1,3)_c$.
- Exact finite-$N_c$ JIMWLK/Sudakov color check at $z'=u, u'$: $\big[(1,1)+(2,2)-V_{2,1}(u)-V_{2,1}(u')\big] C_F / \mathrm{LO} = N_c = C_A$, verified to $\le 1.1\times 10^{-14}$ for $N_c=2,3,4,5$.
- In `(1,3)_a = (2,3)_c`, $\frac{N_c}{N_a^2}(N_a\Phi + 1) = \frac{N_c^3}{N_a^2}(1 - \vartheta + \frac{\vartheta}{N_c^2})^2 = \frac{N_c^3}{N_a^2}(\frac{1}{N_c^2}P_1 + \frac{N_a}{N_c^2}P_2)$.
- For $SU(2)$, $\mathrm{Tr}(AA'M)+\mathrm{Tr}(AMA')=2D\mathrm{Tr}(AA')$ identically (err $1.68\times 10^{-16}$), so $\mathrm{Tr}(A[A',VV'^\dagger])$ reduces to $\mathrm{span}\{\mathcal{F}_{qg}^{(1)},\mathcal{F}_{qg}^{(2)}\}$; for $N_c\ge 3$ it is linearly independent.

---

### 4.3 Explicit $\bm{K}_\perp$-Dependent Real + $V_1$ + $V_2$ Sum and Proof of Theorem 2

#### 4.3.1 Exact finite-$N_c$ IBP collapse of the $P_2 = \Phi(\vartheta; N_c)$ channel

Because $\tilde{A}^p(\bm{u}) V_{\bm{u}} = -i\partial_u^p V_{\bm{u}}$ and $V_{\bar{\bm{u}}}^\dagger \tilde{A}'^{p'}(\bar{\bm{u}}) = +i\partial_{\bar u}^{p'} V_{\bar{\bm{u}}}^\dagger$, **every** trace in the $P_2 = \Phi(\vartheta; N_c)$ column of Sec. 4.2 is a coordinate derivative of either the single dipole $D_{u\bar u}$ or the double dipole $D_{uz'}D_{z'\bar u}$:
$$\mathrm{Tr}(\tilde{A}^p V V'^\dagger \tilde{A}'^{p'}) = N_c\,\partial_u^p \partial_{\bar u}^{p'} D_{u\bar u}, \qquad \mathrm{Tr}(\tilde{A}^p V V_z^\dagger)\mathrm{Tr}(\tilde{A}'^{p'} V_z V'^\dagger) = N_c^2\,\partial_u^p \partial_{\bar u}^{p'}(D_{uz'}D_{z'\bar u}),$$
$$\mathrm{Tr}(\tilde{A}'^{p'} V V'^\dagger) = i N_c\,\partial_{\bar u}^{p'} D_{u\bar u}, \qquad \mathrm{Tr}(\tilde{A}'^{p'} V_z V'^\dagger)\mathrm{Tr}(V V_z^\dagger) = i N_c^2\,\partial_{\bar u}^{p'}(D_{uz'}D_{z'\bar u}).$$
Thus naive counting of explicit $A$ factors does *not* establish independence of $\mathcal{O}_{33}^{(1)}$ from $\mathcal{F}_{qg}^{(2)}$: integration by parts turns $O(A^0 A'^0)$ dipoles directly into $\mathcal{F}_{qg}^{(2)}$. Conversely, carrying out this integration by parts explicitly yields a remarkable simplification of the entire $P_2$ channel at **exact finite $N_c$**.

Define the translation-invariant momentum-space single- and double-dipole distributions:
$$\langle D(\bm{u}-\bar{\bm{u}})\rangle = \int\frac{d^2\bm{q}}{(2\pi)^2}\,e^{+i\bm{q}\cdot(\bm{u}-\bar{\bm{u}})} S(\bm{q}), \qquad \langle D(\bm{u}-\bm{z}') D(\bm{z}'-\bar{\bm{u}})\rangle = \int\frac{d^2\bm{q}_1}{(2\pi)^2}\frac{d^2\bm{q}_2}{(2\pi)^2}\,e^{+i\bm{q}_1\cdot(\bm{u}-\bm{z}') + i\bm{q}_2\cdot(\bm{z}'-\bar{\bm{u}})} S_2(\bm{q}_1,\bm{q}_2),$$
which obey the exact unitarity sum rules $\int\frac{d^2\bm{q}_2}{(2\pi)^2} S_2(\bm{q}_1,\bm{q}_2) = S(\bm{q}_1)$ and $\int\frac{d^2\bm{q}}{(2\pi)^2} S(\bm{q}) = 1$ (and at large $N_c$, $S_2(\bm{q}_1,\bm{q}_2) = S(\bm{q}_1) S(\bm{q}_2)$).

1. **Exact finite-$N_c$ Real contribution $\mathcal{I}_{\mathcal{R}}^{(P_2)}(\bm{K};\mathcal{M}_g^2)$:**
   Multiplying every pairing in Sec. 4.2 by $C_F = \frac{N_c}{2} - \frac{1}{2N_c}$ to match the LO normalization $\mathcal{F}_{qg}^{(2)}(\bm{K}) = \frac{N_c^2}{N_a} K_\perp^2 S(\bm{K})$, every diagonal pairing $\{1,3a\}\times\{1,3a\}$ and $\{2,3c\}\times\{2,3c\}$ carries weight $C_F$ on $S(\bm{q})$, while every cross pairing $\{1,3a\}\times\{2,3c\} + \mathrm{c.c.}$ carries weight $-\frac{N_c}{2}$ on $S_2(\bm{q}_1,\bm{q}_2)$ and $+\frac{1}{2N_c}$ on $S(\bm{q})$ (with the relative minus sign from $\mathcal{T}_3 - (\mathcal{T}_1+\mathcal{T}_2)$ and $\mathcal{T}_2,\mathcal{T}_{3c}$). Integrating over $\frac{d^2\bm{k}_3}{(2\pi)^2}$ at fixed $z_3$ (fixed $\mathcal{M}_g^2 = z_3 M_{qg}^2$), the $2 C_F + \frac{1}{N_c} = N_c$ cancellation **eliminates all explicit $O(1/N_c)$ terms identically**, yielding:
   $$\mathcal{I}_{\mathcal{R}}^{(P_2)}(\bm{K};\mathcal{M}_g^2) = \frac{N_c^3}{N_a}\left[\int\frac{d^2\bm{q}}{(2\pi)^2}\big|\mathcal{V}^{mp}(\bm{q};\bm{K},\mathcal{M}_g^2)\big|^2 S(\bm{q}) - \int\frac{d^2\bm{q}_1}{(2\pi)^2}\frac{d^2\bm{q}_2}{(2\pi)^2}\,\mathcal{V}^{mp}(\bm{q}_1;\bm{K},\mathcal{M}_g^2)\,\mathcal{V}^{mp}(\bm{q}_2;\bm{K},\mathcal{M}_g^2)\,S_2(\bm{q}_1,\bm{q}_2)\right],$$
   where, with $\bm{k} \equiv \bm{q}-\bm{K}$ and $T^{mp}(\bm{k}) \equiv \frac{1}{2}\delta^{mp} - \frac{k^m k^p}{k^2}$,
   $$\mathcal{V}^{mp}(\bm{q};\bm{K},\mathcal{M}_g^2) \equiv \Gamma^{mp}(\bm{k};\mathcal{M}_g^2) - \frac{k^m q^p}{k^2} = \underbrace{-\frac{k^m K^p}{k^2}}_{\mathcal{V}_0^{mp}(\bm{q};\bm{K})} \;+\; \underbrace{\frac{\mathcal{M}_g^2}{k^2 + \mathcal{M}_g^2}\,T^{mp}(\bm{k})}_{\delta\mathcal{V}^{mp}(\bm{q};\bm{K},\mathcal{M}_g^2)}.$$
   *Independent non-perturbative check (`qgg_p2_closure_proof.py`, Part 1):* Evaluating the direct momentum-space sum of all 10 real pairings on smooth strong-field $SU(2)$ and $SU(3)$ lattice configurations ($G=10$, $\mathcal{M}_g^2=1.7$) reproduces this formula to relative error $1.33\times 10^{-6}$ ($SU(2)$) and $4.39\times 10^{-7}$ ($SU(3)$) (solely limited by $O(10^{-4})$ finite-grid spectral aliasing).

2. **Exact finite-$N_c$ Virtual contribution $\mathcal{I}_{\mathcal{V}}^{(P_2)}(\bm{K};\mathcal{M}_g^2)$ ($V_1 + V_2$):**
   The non-crossing virtual diagrams $V_1$ ($V_{1,\mathrm{before}} + V_{1,\mathrm{after}}$) carry $-2 C_F K_\perp^2 S(\bm{K}) \int \frac{d^2\bm{k}_3}{(2\pi)^2 k_3^2}$. The crossing-shockwave virtual diagrams $V_2$ consist of **three** topologies (each interfering with $\mathcal{M}_{\rm LO}^\dagger(\bar{\bm{u}})$, which pins $\bm{q}_2 = \bm{K}$):
   - $V_{2,1} \equiv (1,2)$ ($g_3$ emitted by $q_{\rm in}$ before SW, $q\to qg$ before SW, $g_3$ absorbed after SW): kernel $\frac{k_3^m}{k_3^2}\frac{l_3^m q_1^p}{l_3^2}$ with $\bm{l}_3 = \bm{k}_3 + \bm{q}_1 - \bm{K}$;
   - $V_{2,3} \equiv (2,3)_a$ ($q\to qg$ before SW, $g_3$ emitted by $qg$ before SW, absorbed after SW): kernel $-\frac{k_3^m}{k_3^2}\Gamma^{mp}(\bm{l}_3;+\mathcal{M}_g^2)$;
   - $V_{2,\mathrm{after}} \equiv (1,3)_c$ ($g_3$ emitted by $q_{\rm in}$ before SW, crosses SW at $\bm{z}'$, hard $q_{\rm in}+g_3\to q+g$ after SW): color $[t^c t^d - (1-\vartheta)t^d t^c] V_{\bm{u}} V_{\bm{z}'}^\dagger t^c V_{\bm{z}'}$ and kernel $+\frac{l_3^m}{l_3^2}\Gamma^{mp}(\bm{k}_3;-\mathcal{M}_g^2 - i\epsilon)$ (verified directly in 4D light-cone-gauge QCD in `qgg_p2_closure_proof.py` Part 1: color ratio $-0.650005$ vs $-(1-\vartheta) = -0.65$, tensor error $\le 1.52\times 10^{-4}$ at $\lambda=10^{-4}$).

   Again all explicit $O(1/N_c)$ terms cancel identically ($-2C_F - \frac{1}{N_c} = -N_c$). Let $\bm{\Delta} \equiv \bm{q}_1 - \bm{K}$. Using exact contour/Poisson angular averages over $\phi_{k_3}$ followed by Euler substitution $t = u + \sqrt{(u+1+r)^2 - 4u}$ (with $u = k_3^2/\Delta^2$, $r = \mathcal{M}_g^2/\Delta^2$), the UV-divergent $\frac{K_\perp^2}{k_3^2}$ cancels identically between $V_1$ and $V_2$ for **all** $\mathcal{M}_g^2 \ge 0$, and the remaining loop integral evaluates in exact closed form (`qgg_p2_closure_proof.py` Part 2, verified numerically to $1.18\times 10^{-14}$):
   $$J_{V_2}\!\left(r = \frac{\mathcal{M}_g^2}{\Delta^2}\right) \equiv \int_0^\infty\frac{k_3\,dk_3}{2\pi}\left[I_A - \frac{I_{Bx}}{\Delta} + \mathrm{PV}\frac{I_{Cx}}{\Delta}\right] = \frac{1}{8\pi}\ln\!\left|1 - \frac{\mathcal{M}_g^4}{\Delta^4}\right|.$$
   Thus the **complete** $V_1 + V_2$ virtual integrand in $P_2$ is:
   $$\mathcal{I}_{\mathcal{V}}^{(P_2)}(\bm{K};\mathcal{M}_g^2) = \frac{N_c^3}{N_a}\int\frac{d^2\bm{q}_1}{(2\pi)^2}\left\{-K_\perp^2\int_{|\bm{k}_3|<|\bm{q}_1-\bm{K}|}\frac{d^2\bm{k}_3}{(2\pi)^2 k_3^2} + \frac{\bm{K}\cdot(\bm{q}_1-\bm{K})}{8\pi}\ln\!\left|1 - \frac{\mathcal{M}_g^4}{(\bm{q}_1-\bm{K})^4}\right|\right\}\mathrm{Re}\,S_2(\bm{q}_1,\bm{K}).$$

3. **Exact JIMWLK subtraction and analytic $\mathcal{M}_g^2$-integration:**
   At $\mathcal{M}_g^2 = 0$, $\mathcal{I}_{\rm R+V}^{(P_2)}(\bm{K};0) \equiv \mathcal{I}_{\mathcal{R}}^{(P_2)}(\bm{K};0) + \mathcal{I}_{\mathcal{V}}^{(P_2)}(\bm{K};0)$ reproduces the **exact** real + virtual Balitsky–Kovchegov / JIMWLK evolution kernel of $\mathcal{F}_{qg}^{(2)}(\bm{K}) = \frac{N_c^2}{N_a} K_\perp^2 S(\bm{K})$, with exact IR cancellation at $k_3\to 0$. Subtracting $\mathcal{I}_{\rm R+V}^{(P_2)}(\bm{K};0)$ eliminates every $1/k_3^2$ pole identically, leaving a 100% UV- and IR-finite integrand $\Delta\mathcal{I}_{\rm R+V}^{(P_2)}(\bm{K};\mathcal{M}_g^2) \equiv \mathcal{I}_{\rm R+V}^{(P_2)}(\bm{K};\mathcal{M}_g^2) - \mathcal{I}_{\rm R+V}^{(P_2)}(\bm{K};0)$. Integrating over $\int_0^{\Lambda_M^2}\frac{d\mathcal{M}_g^2}{\mathcal{M}_g^2}$ (with upper jet-cone scale $\Lambda_M^2 = z_{3,\max} M_{qg}^2 \gg K_\perp^2, Q_s^2$ and overall cross-section prefactor $4\alpha_s$, matching `2510.08454` Eq. (`eq:DF1R-full`) via $4\alpha_s N_c \frac{d^2q}{(2\pi)^2} = \frac{\alpha_s N_c}{\pi^2} d^2q$) yields in exact closed form:
   $$\Delta\mathcal{F}_{qg,\mathrm{R+V}}^{(2)}(\bm{K};\Lambda_M^2) = 4\alpha_s\frac{N_c^3}{N_a}\left[C_{\rm DL}(\bm{K})\ln^2\!\left(\frac{\Lambda_M^2}{K_\perp^2}\right) + C_{\rm SL}(\bm{K})\ln\!\left(\frac{\Lambda_M^2}{K_\perp^2}\right) + C_{\rm fin}(\bm{K}) + O\!\left(\frac{K_\perp^2, Q_s^2}{\Lambda_M^2}\right)\right],$$
   where (with $\bm{k}_i \equiv \bm{q}_i - \bm{K}$, $T(\bm{k}) = \frac{1}{2}\delta^{mp} - \frac{k^m k^p}{k^2}$, and $\mathcal{V}_0(\bm{q}) = -\frac{k^m K^p}{k^2}$):
   - **Double-log (CSS Sudakov) coefficient:** For any parity-even target ($\int_{\bm{q}_1}(\bm{K}\cdot\bm{q}_1)\mathrm{Re}\,S_2(\bm{q}_1,\bm{K})=0$),
     $$C_{\rm DL}(\bm{K}) = \int\frac{d^2\bm{q}_1}{(2\pi)^2}\frac{\bm{K}\cdot(\bm{q}_1-\bm{K})}{8\pi}\mathrm{Re}\,S_2(\bm{q}_1,\bm{K}) = -\frac{K_\perp^2}{8\pi} S(\bm{K}) = -\frac{N_a}{8\pi N_c^2}\mathcal{F}_{qg}^{(2)}(\bm{K}),$$
     giving $-\frac{\alpha_s N_c}{2\pi}\ln^2(\Lambda_M^2/K_\perp^2)\mathcal{F}_{qg}^{(2)}(\bm{K})$ (exact CSS double log for the out-of-cone phase space $z_3 < K_\perp/(R P_\perp)$).
   - **Single-log coefficient:**
     $$C_{\rm SL}(\bm{K}) = \int_{\bm{q}}\left(\frac{\bm{k}\cdot\bm{K}}{k^2} + \frac{1}{2}\right) S(\bm{q}) - \int_{\bm{q}_1,\bm{q}_2}\Big[\mathcal{V}_0(\bm{q}_1)\cdot T(\bm{k}_2) + T(\bm{k}_1)\cdot\mathcal{V}_0(\bm{q}_2) + T(\bm{k}_1)\cdot T(\bm{k}_2)\Big] S_2(\bm{q}_1,\bm{q}_2) + \int_{\bm{q}_1}\frac{\bm{K}\cdot\bm{k}_1}{4\pi}\ln\!\left(\frac{K_\perp^2}{k_1^2}\right)\mathrm{Re}\,S_2(\bm{q}_1,\bm{K}).$$
   - **Finite $\Lambda_M$-independent remainder:**
     $$C_{\rm fin}(\bm{K}) = \int_{\bm{q}}\!\left[\frac{\bm{k}\cdot\bm{K}}{k^2}\ln\frac{K_\perp^2}{k^2} + \frac{1}{2}\!\left(\ln\frac{K_\perp^2}{k^2} - 1\right)\right] S(\bm{q}) - \int_{\bm{q}_1,\bm{q}_2}\!\left[\mathcal{V}_0(\bm{q}_1)\cdot T(\bm{k}_2)\ln\frac{K_\perp^2}{k_2^2} + T(\bm{k}_1)\cdot\mathcal{V}_0(\bm{q}_2)\ln\frac{K_\perp^2}{k_1^2} + T(\bm{k}_1)\cdot T(\bm{k}_2)\!\left(\ln K_\perp^2 - \frac{k_1^2\ln k_1^2 - k_2^2\ln k_2^2}{k_1^2 - k_2^2}\right)\right] S_2(\bm{q}_1,\bm{q}_2) + \int_{\bm{q}_1}\frac{\bm{K}\cdot\bm{k}_1}{8\pi}\!\left(\ln^2\frac{K_\perp^2}{k_1^2} - \frac{\pi^2}{6}\right)\mathrm{Re}\,S_2(\bm{q}_1,\bm{K}).$$

4. **Exact dilute limit $\mathcal{L}_{\rm dil}$, collinear DGLAP subtraction, and twist-4 expansion:**
   In the dilute limit $S(\bm{q}) = (2\pi)^2\delta(\bm{q}) + \delta S(\bm{q})$, $F(\bm{q}) = q^2\delta S(\bm{q})$:
   - $C_{\rm DL}^{\rm dil}[F](\bm{K}) = -\frac{1}{8\pi} F(\bm{K})$;
   - **$C_{\rm SL}^{\rm dil}[F](\bm{K}) \equiv 0$ identically** (since $|\mathcal{V}(\bm{q};\bm{K},\infty)-\mathcal{V}(\bm{0};\bm{K},\infty)|^2 = |\mathcal{V}(\bm{q};\bm{K},0)-\mathcal{V}(\bm{0};\bm{K},0)|^2 = q^2/k^2$, and the virtual $\ln(\Lambda_M^2/K^2)$ term vanishes at $\bm{q}_1=\bm{0}$);
   - $C_{\rm fin}^{\rm dil}[F](\bm{K}) = \int\frac{d^2\bm{q}}{(2\pi)^2} K_{\rm dil,fin}(\bm{K},\bm{q}) F(\bm{q}) + \frac{\pi}{48} F(\bm{K})$, where the exact integrated dilute kernel is
     $$K_{\rm dil,fin}(\bm{K},\bm{q}) = \frac{1}{k^2 q^2}\left[-k^2 + \frac{K_\perp^2 k^2 + k^4 - (K_\perp^2 + 3 k^2) q^2 + q^4}{2(K_\perp^2 - k^2)}\ln\!\left(\frac{K_\perp^2}{k^2}\right)\right],$$
     whose azimuthal average for $q \ll K_\perp$ expands as $\overline{K_{\rm dil,fin}} = -\frac{11}{6 K_\perp^2} - \frac{4}{5}\frac{q^2}{K_\perp^4} - \frac{10}{21}\frac{q^4}{K_\perp^6} + \dots$ (recovering the exact collinear DGLAP integral $\int_0^1 d\xi \frac{[1-\xi(1-\xi)]^2-1}{\xi(1-\xi)} = -\frac{11}{6}$ at $O(1/K_\perp^2)$!).

   For **any** short-range isotropic target with moments $M_2 = \int_{\bm{q}} q^2 S(\bm{q})$, $M_4 = \int_{\bm{q}} q^4 S(\bm{q})$, and double-dipole moment $M_{22} \equiv \int_{\bm{q}_1,\bm{q}_2} q_1^2 q_2^2 S_2(\bm{q}_1,\bm{q}_2) = \langle[\frac{1}{N_c}\mathrm{Tr}(\tilde{A}^p\tilde{A}^p)]^2\rangle$ ($M_{22} = M_2^2$ at large $N_c$), exact symbolic expansion (`qgg_p2_closure_proof.py` Part 2) gives at large $K_\perp \gg Q_s$:
   $$C_{\rm SL}(\bm{K}) = -\frac{1}{2}\frac{M_{22}}{K_\perp^4} + O(K_\perp^{-6}), \qquad C_{\rm fin}(\bm{K}) = \underbrace{-\frac{11}{6}\frac{M_2}{K_\perp^2}}_{\text{collinear DGLAP}} + \frac{1}{K_\perp^4}\!\left(-\frac{4}{5} M_4 + \frac{19}{60} M_{22}\right) + O(K_\perp^{-6}).$$
   Subtracting even the **entire** exact dilute linear operator $C_{\rm fin}^{\rm dil}[F_2]$ cancels both $-\frac{11}{6}\frac{M_2}{K_\perp^2}$ and $-\frac{4}{5}\frac{M_4}{K_\perp^4}$ identically, isolating the pure nonlinear double-dipole obstruction:
   $$C_{\rm fin}(\bm{K}) - C_{\rm fin}^{\rm dil}[F_2](\bm{K}) = +\frac{19}{60}\frac{M_{22}}{K_\perp^4} + O(K_\perp^{-6}),$$
   while using the $k_3$-dependent jet-cone cutoff $\Lambda_M^2(k_3) = \frac{k_3 P_\perp}{R}$ leaves $C_{\rm SL}(\bm{K}) = -\frac{M_{22}}{2 K_\perp^4}$ unchanged and shifts $+\frac{19}{60} \to +\frac{19}{60} + \frac{1}{4} = +\frac{17}{30}$ (still strictly nonzero). At fixed $\xi_K = \mathcal{M}_g^2/(\mathcal{M}_g^2+K_\perp^2)\in(0,1)$ (independent of any $\Lambda_M^2$ cutoff), the obstruction is $-\frac{\xi_K^4(3-2\xi_K)^2}{2 K_\perp^4} M_{22}$.

#### 4.3.2 Definitions of closure and rigorous proof of Theorem 2

Let $W$ denote a physical $SU(N_c)$ CGC target ensemble, with LO $qg$ TMD functions $F_1[W](\bm{K}) \equiv \mathcal{F}_{qg}^{(1)}[W](\bm{K})$ and $F_2[W](\bm{K}) \equiv \mathcal{F}_{qg}^{(2)}[W](\bm{K})$. Let $\Delta\mathcal{F}_{\rm sub}^{(2)}[W](\bm{K})$ denote either $C_{\rm SL}[W](\bm{K})$ or the DGLAP-subtracted finite remainder $C_{\rm fin}^{\rm sub}[W](\bm{K}) \equiv C_{\rm fin}[W](\bm{K}) + \frac{11}{6}\frac{M_2[W]}{K_\perp^2}$ (in units of $4\alpha_s N_c^3/N_a$). We consider three progressively stronger notions of linear closure onto $\{F_1, F_2\}$:
- **Closure 1 (Constant coefficients):** $\Delta\mathcal{F}_{\rm sub}^{(2)}[W](\bm{K}) = c_1 F_1[W](\bm{K}) + c_2 F_2[W](\bm{K})$ for target-independent constants $c_1, c_2$.
- **Closure 2 ($K_\perp$-dependent coefficients):** $\Delta\mathcal{F}_{\rm sub}^{(2)}[W](\bm{K}) = c_1(\bm{K}) F_1[W](\bm{K}) + c_2(\bm{K}) F_2[W](\bm{K})$ for target-independent functions $c_1(\bm{K}), c_2(\bm{K})$.
- **Closure 3 (Linear integral operators / convolutions):** $\Delta\mathcal{F}_{\rm sub}^{(2)}[W](\bm{K}) = \int\frac{d^2\bm{\ell}}{(2\pi)^2}\big[\mathcal{K}_1(\bm{K},\bm{\ell}) F_1[W](\bm{\ell}) + \mathcal{K}_2(\bm{K},\bm{\ell}) F_2[W](\bm{\ell})\big]$ for target-independent linear kernels (or distributions) $\mathcal{K}_1, \mathcal{K}_2$. *(Closure 3 strictly includes Closures 1 & 2, ordinary convolutions $\mathcal{K}_i(\bm{K}-\bm{\ell})$, and $k_T$-factorization kernels.)*

**Theorem 2 (Non-closure at both large $N_c$ and finite $N_c \ge 2$).** *After combining Real + $V_1$ + $V_2$ and subtracting JIMWLK, CSS double-log, and collinear DGLAP contributions, neither $C_{\rm SL}(\bm{K})$ nor $C_{\rm fin}^{\rm sub}(\bm{K})$ closes onto $\{\mathcal{F}_{qg}^{(1)}, \mathcal{F}_{qg}^{(2)}\}$ under Closure 1, Closure 2, or Closure 3 (at large $N_c$ or any finite $N_c \ge 2$). Since $P_1 = 1$ and $P_2 = \Phi(\vartheta; N_c)$ are linearly independent functions of $\vartheta$, the full leading-power semi-hard/soft $q+A\to q+g(+g_3)$ NLO cross section does not close onto $\{\mathcal{F}_{qg}^{(1)}, \mathcal{F}_{qg}^{(2)}\}$.*

**Proof (three independent parts, all verified in `qgg_p2_closure_proof.py`):**

1. **Analytic refutation of Closures 1 & 2 in the GBW model (and immunity to hard virtual cancellation):**
   In the large-$N_c$ GBW model ($D(r) = e^{-Q_s^2 r^2/4}$, $S(q) = \frac{4\pi}{Q_s^2} e^{-q^2/Q_s^2}$, $S_2 = S\cdot S$, $M_2 = Q_s^2$, $M_4 = 2 Q_s^4$, $M_{22} = Q_s^4$), in units of $N_c^2/N_a$:
   $$F_2(\bm{K}) = \frac{4\pi K_\perp^2}{Q_s^2} e^{-K_\perp^2/Q_s^2}, \qquad F_1(\bm{K}) = 2\pi\left[E_1\!\left(\frac{K_\perp^2}{3 Q_s^2}\right) - E_1\!\left(\frac{K_\perp^2}{Q_s^2}\right)\right] \sim \frac{6\pi Q_s^2}{K_\perp^2} e^{-K_\perp^2/(3 Q_s^2)}.$$
   Both $F_1(\bm{K})$ and $F_2(\bm{K})$ decay **exponentially** as $K_\perp / Q_s \to \infty$, whereas the exact JIMWLK+CSS+DGLAP-subtracted Real + $V_1$ + $V_2$ remainder decays as an exact nonzero **power law**:
   $$C_{\rm SL}(\bm{K}) = -\frac{Q_s^4}{2 K_\perp^4} + O(K_\perp^{-6}), \qquad C_{\rm fin}^{\rm sub}(\bm{K}) = -\frac{77 Q_s^4}{60 K_\perp^4} + O(K_\perp^{-6})$$
   (verified numerically across $K_\perp/Q_s \in [0.3, 20.0]$ in Table 5.4.1 below: at $K_\perp/Q_s = 8$, $|C_{\rm fin}^{\rm sub}| = 3.26\times 10^{-4}$ exceeds $F_1 = 1.53\times 10^{-10}$ by $2.1\times 10^6$ and $F_2 = 1.29\times 10^{-25}$ by $2.5\times 10^{21}$). Hence Closure 1 is impossible, and fixing $K_\perp > 0$ while varying $Q_s \to 0$ gives $\Delta\mathcal{F}_{\rm sub}^{(2)} / F_{1,2} \sim e^{+K_\perp^2/(3Q_s^2)} \to \infty$, refuting Closure 2. Moreover, in the large-$N_c$ GBW model, **every** one-loop virtual graph interfering with $\mathcal{M}_{\rm LO}^\dagger(\bar{\bm{u}})$ — soft, semi-hard, collinear, **or hard non-soft** — carries an overall factor $S(\bm{K}) \propto e^{-K_\perp^2/Q_s^2}$ and therefore **cannot cancel** the power-law $O(Q_s^4 / K_\perp^4)$ real-recoil tail.

2. **Analytic refutation of Closure 3 in the large-$N_c$ Gaussian / MV model:**
   Suppose $\Delta\mathcal{F}_{\rm sub}^{(2)}[W] = \mathcal{L}_1(F_1[W]) + \mathcal{L}_2(F_2[W])$. Taking the dilute limit ($O(\lambda^1)$ single-gluon exchange), where $F_1[W] = F_2[W] = f \ge 0$ is an arbitrary non-negative function, uniquely fixes $\mathcal{L}_1 + \mathcal{L}_2 = \mathcal{L}_{\rm dil}$ ($0$ for $C_{\rm SL}$; $C_{\rm fin}^{\rm dil,sub}$ for $C_{\rm fin}^{\rm sub}$). Thus Closure 3 reduces strictly to
   $$\mathcal{L}_1\big(F_1[W] - F_2[W]\big)(\bm{K}) = \Delta_{\rm nonlin}^{(2)}[W](\bm{K}) \equiv \Delta\mathcal{F}_{\rm sub}^{(2)}[W](\bm{K}) - \mathcal{L}_{\rm dil}[F_2[W]](\bm{K}) = \frac{c\, M_2[W]^2}{K_\perp^4} + O(K_\perp^{-6}),$$
   with $c = -\frac{1}{2}$ (for $C_{\rm SL}$) and $c = +\frac{19}{60}$ (for $C_{\rm fin}^{\rm sub}$, or $+\frac{17}{30}$ with $k_3$-dependent jet cone). In any isotropic large-$N_c$ Gaussian MV model ($\Gamma(r) = \frac{c_2}{4} r^2 + \frac{c_4}{64} r^4 + \dots$, $D(r) = e^{-\Gamma}$, $F_1(r) = \nabla^2\Gamma\frac{1-e^{-2\Gamma}}{2\Gamma} e^{-\Gamma}$), both the zeroth and second moments of $F_1 - F_2$ **vanish identically**:
   $$\int\frac{d^2\bm{\ell}}{(2\pi)^2}(F_1 - F_2) = 0, \qquad \int\frac{d^2\bm{\ell}}{(2\pi)^2}\ell^2(F_1 - F_2) = (2c_2^2 - c_4) - (2c_2^2 - c_4) = 0.$$
   Hence every twist-expandable kernel $\mathcal{K}_1(\bm{K},\bm{\ell}) = \frac{a_0}{K^2} + \frac{a_1\ell^2}{K^4} + \dots$ yields $O(K_\perp^{-6})$, contradicting $\frac{c\, M_2^2}{K_\perp^4} \neq 0$. Furthermore, even the unique non-analytic logarithmic Mellin kernel $\mathcal{K}_1(\bm{K},\bm{\ell}) \sim \frac{\ell^2}{K^4}\ln(\ell^2/K^2)$ (which exploits the $s=2$ zero of $\widehat{F_1 - F_2}(s)$ to generate a $1/K_\perp^4$ tail via $I_{\rm log}[W] \equiv \int\frac{d^2\bm{\ell}}{(2\pi)^2}\ell^2\ln(\ell^2)(F_1-F_2)$) fails because the ratio $I_{\rm log}[W] / M_2[W]^2$ is **target-dependent**:
   - GBW: $\frac{9}{4}\ln 3 - 2 = +0.471878$;
   - 1-scale smooth Gaussian MV ($\Gamma(r) = \lambda(1-e^{-\Lambda^2 r^2/4})$ at $O(\lambda^2)$): $2\ln 2 - 1 = +0.386294$;
   - 2-scale smooth Gaussian MV ($\gamma = \sum_{i=1,2} w_i(1-e^{-\Lambda_i^2 r^2/4})$, cross-term ratio $r = \Lambda_2^2/\Lambda_1^2$): $R_{12}(r) = \frac{(r^2+1)\ln(r+1) - r^2\ln r - r}{r} \to 0$ as $r\to\infty$ ($0.2700$ at $r=5$, $0.1929$ at $r=10$, $0.0688$ at $r=50$).
   An overdetermined 25-target Gaussian/GBW least-squares test (`qgg_p2_closure_proof.py` Part 3D) confirms irreducible Closure-3 residuals $0.272, 0.245, 0.066, 0.042$ on $n_{\rm nodes}=4,6,8,12$ momentum nodes.

3. **Exact zero-regularity-assumption algebraic disproof of Closure 3 for BOTH $C_{\rm SL}$ and $C_{\rm fin}^{\rm sub}$ at EVERY $N_c \ge 2$:**
   Consider smooth translation-invariant Cartan plane-wave $SU(N_c)$ ensembles $V_{\bm{p}}(\bm{x}) = \exp(i(\bm{p}\cdot\bm{x}) H)$ with diagonal $H = \mathrm{diag}(\lambda_1,\dots,\lambda_{N_c}) \in \mathfrak{su}(N_c)$ and an arbitrary smooth isotropic compactly supported density $\rho(\bm{p}) \in C_c^\infty(\mathbb{R}^2)$ supported in $|\bm{p}| < p_{\max}$ (with moments $M_{p^n} \equiv \int d^2\bm{p}\, p^n \rho(\bm{p}) > 0$). Note that $C_{\rm fin}^{\rm sub} - \mathcal{L}_{\rm dil}^{\rm sub}(F_2) \equiv C_{\rm fin} - C_{\rm fin}^{\rm dil}$ (the DGLAP term $+\frac{11}{6}\frac{M_2}{K_\perp^2}$ cancels identically). Writing $z_a = \lambda_a p e^{i\phi} - K$, the identity $\frac{\lambda_a\lambda_b p^2 - K^2}{z_a \bar z_b} = 1 + \frac{K}{z_a} + \frac{K}{\bar z_b}$ implies **$C_{\rm SL}^{\rm Real}[H,\rho](\bm{K}) \equiv 0$ pointwise** for all $\phi, p, K, H$ (checked numerically to $1.33\times 10^{-15}$), leaving the exact elementary closed form:
   $$C_{\rm SL}[H,\rho](\bm{K}) = C_{\rm SL}^{\rm Virt}[H,\rho](\bm{K}) = \frac{\pi K_\perp^2}{N_c^2}\sum_{\substack{a\neq b \\ \lambda_b \neq 0}} \frac{1}{\lambda_b^2}\!\left(1 - \frac{\lambda_a}{\lambda_b}\right)\ln\!\left[\left(1 - \frac{\lambda_a}{\lambda_b}\right)^2\right]\rho\!\left(\frac{\bm{K}}{\lambda_b}\right).$$
   Meanwhile, for $|\bm{K}| > 2 p_{\max}$, $\rho(\bm{K}/\lambda_b) \equiv 0$ kills the virtual term identically, and exact azimuthal averaging of the real $C_{\rm fin} - C_{\rm fin}^{\rm dil}$ integrand (with $\sum_a \lambda_a = 0$) gives the exact large-$K_\perp$ series:
   $$(C_{\rm fin} - C_{\rm fin}^{\rm dil})[H,\rho](\bm{K}) = \frac{43}{30}\!\left(\frac{1}{N_c}\sum_a \lambda_a^2\right)^{\!2}\frac{M_{p^4}}{K_\perp^4} + \left[-\frac{121}{210}\!\left(\frac{1}{N_c}\sum_a \lambda_a^4\right)\!\left(\frac{1}{N_c}\sum_b \lambda_b^2\right) + \frac{136}{105}\!\left(\frac{1}{N_c}\sum_a \lambda_a^3\right)^{\!2}\right]\frac{M_{p^6}}{K_\perp^6} + O(K_\perp^{-8}).$$
   - **All even $N_c \ge 2$:** Take $H_0 = \mathrm{diag}(+1,-1,+1,-1,\dots)$. Then $(F_1 - F_2)[H_0,\rho](\bm{K}) \equiv 0$ identically for all $\bm{K}\in\mathbb{R}^2$, forcing $\mathcal{L}_1(F_1 - F_2) \equiv 0$ for **any** linear functional $\mathcal{L}_1$ (even arbitrary distributions), whereas **both** $C_{\rm SL}[H_0,\rho](\bm{K}) = 2\pi\ln(2)\, K_\perp^2 \rho(\bm{K}) > 0$ (on $\mathrm{supp}\,\rho$) **and** $(C_{\rm fin} - C_{\rm fin}^{\rm dil})[H_0,\rho](\bm{K}) = +\frac{43}{30}\frac{M_{p^4}}{K_\perp^4} + O(K_\perp^{-6}) > 0$ (verified directly on a $p_0=1$ ring at $K=20$: $K^4\cdot\mathrm{val} = +1.43190$ vs $\frac{43}{30} = +1.43333$).
   - **Every $N_c \ge 3$ (including physical QCD $N_c = 3$ and $N_c\to\infty$):** Take the three ensembles $W_1 = (H_2, \rho)$ with $H_2 = \mathrm{diag}(\frac{1}{2},\frac{1}{2},-1,0,\dots,0)$, $W_2 = (H_1,\rho)$ with $H_1 = \mathrm{diag}(1,-1,0,\dots,0)$, and $W_3 = (H_1, \rho_{\rm half})$ with $\rho_{\rm half}(\bm{p}) = 4\rho(2\bm{p})$. Setting $c_2 = -\frac{2N_c-3}{4(N_c-2)}$ and $c_3 = -\frac{N_c-6}{N_c-2}$ (for $N_c=3$: $c_2=-\frac{3}{4}$, $c_3=+3$), exact algebra gives
     $$(F_1 - F_2)[W_1](\bm{K}) + c_2(F_1 - F_2)[W_2](\bm{K}) + c_3(F_1 - F_2)[W_3](\bm{K}) \equiv 0 \qquad \forall\,\bm{K}\in\mathbb{R}^2$$
     (including exact cancellation of the $\delta^{(2)}(\bm{K})$ coefficient at $\bm{K}=\bm{0}$!), so every linear operator $\mathcal{L}_1(F_1 - F_2)$ yields $0$. Yet **both** $C_{\rm SL}$ and $C_{\rm fin} - C_{\rm fin}^{\rm dil}$ are strictly nonzero:
     $$C_{\rm SL}[W_1] + c_2 C_{\rm SL}[W_2] + c_3 C_{\rm SL}[W_3] = \frac{\pi K_\perp^2}{N_c^2}\left\{\frac{2[(3-2N_c)\ln 2 + (N_c-2)\ln\frac{27}{8}]}{N_c-2}\,\rho(\bm{K}) + \frac{4[-2(N_c-6)\ln 2 + 3(N_c-2)\ln 3]}{N_c-2}\,\rho_{\rm half}(\bm{K})\right\} \not\equiv 0$$
     (for $N_c=3$: $\frac{\pi K_\perp^2}{9}[6\ln(\frac{3}{4})\rho(\bm{K}) + 12\ln(12)\rho_{\rm half}(\bm{K})]$), and for $|\bm{K}| > 2 p_{\max}$,
     $$(C_{\rm fin} - C_{\rm fin}^{\rm dil})[W_1 + c_2 W_2 + c_3 W_3](\bm{K}) = \frac{529 N_c - 816}{560 N_c^2 (N_c - 2)}\frac{M_{p^6}}{K_\perp^6} + O(K_\perp^{-8}) > 0$$
     for **every** $N_c \ge 3$ (e.g., $+\frac{257}{1680} = +0.15298$ at $N_c=3$, $+\frac{65}{896} = +0.07254$ at $N_c=4$, $+\frac{1829}{42000} = +0.04355$ at $N_c=5$, verified directly on a $p_0=1$ ring at $K=20$ to $0.15238, 0.07228, 0.04340$). $\square$

#### 4.3.3 Structure of the $P_1 = 1$ channel and initial-state collinear regime
- **$P_1 = 1$ channel (WW $\times$ dipole):** In the large-$N_c$ limit, the pairings of Sec. 4.2 organize cleanly into the exact DIS WW structure of `2510.08454` ($\mathcal{W}^{mn}$, adjoint dipole $\tilde{\mathcal{D}}\simeq |D|^2$, and 3-point correlator $\mathcal{Z}^n$) dressed by the spectator fundamental dipole $D_{u\bar u}$, plus the BK double-dipole $D_{uz'}D_{z'\bar u}$ dressing of $\mathcal{W}(\bm{u}-\bar{\bm{u}})$ from `(1,2)` and $V_{2,1}$. At finite $N_c$, $P_1$ receives 5 additional $O(1/N_c^2)$ color structures beyond large $N_c$: 2-pt $\mathrm{Tr}(A[A',VV'^\dagger])$ in `(2,2)` (vanishes for $SU(2)$) and 4 genuine 3-pt traces ($\mathcal{Q}_{3,A} = \mathrm{Tr}(AA'V_z V'^\dagger VV_z^\dagger)$, $\mathcal{Q}_{3,B} = \mathrm{Tr}(AV_z V'^\dagger VV_z^\dagger A')$, $\mathcal{Z}_{qA}^{(1,\mathrm{fin})} = \mathrm{Tr}(A'V_z V'^\dagger VV_z^\dagger)$, $\mathcal{Z}_{qA}^{(3)} = \mathrm{Tr}(A'VV_z^\dagger VV'^\dagger V_z V^\dagger)$), plus the $O(1/N_c^2)$ dipole piece of `(3,3)` and $\frac{1}{N_c^2}\mathrm{Tr}(A'VV'^\dagger)$.
- **Initial-state collinear regime ($z_3\sim 1, k_{3\perp}\sim Q_s$):** From `2009.11930` Eqs. (`K1coll1`) and (`qgg1-coll1`), the 12 graphs with initial-state interactions drop out in the collinear limit ($|\bm{Y}|\gg|\bm{X}'|$), and the collinear gluon Wilson lines cancel identically by exact finite-$N_c$ unitarity $V(\bm{z})V^\dagger(\bm{z})=1$, leaving only the LO color operators $\{\mathcal{F}_{qg}^{(1)},\mathcal{F}_{qg}^{(2)}\}$ times $P_{q\to g}(\xi)$. The `qgg2` topology has no $q_{\mathrm{in}}\to qg_3$ collinear pole and is power-suppressed by $Q_s^2/P_\perp^2$ in that regime.
- **Single-log non-exponentiation ($\xi\to 1$):** The exact coefficient $C_{\rm SL}(\bm{K})$ above explicitly exhibits the 3-point double-dipole single-log term $-\frac{M_{22}}{2 K_\perp^4}\ln(\Lambda_M^2/K_\perp^2)$ (consistent with the open single-log non-exponentiation question noted in `2610.26004` Sec. 7).

---

## 5. Numerical 2D-Lattice $SU(N_c)$ MV-Model & Closure Verification

All lattice simulations use `mv_lattice_gram.py` and `qgg_p2_closure_proof.py` (periodic 2D lattice, $N_{\mathrm{rap}}$ path-ordered Gaussian color-charge slices, lattice Fourier Poisson solver, exact Hermitian matrix exponential via `eigh`, `g2mu = 1.4*sqrt((4/3)/C_F)` to hold $S_F(2)\approx 0.55$ constant across $N_c=2,3,4,5$, `m_ir = 0.25`). Unitarity, determinant, and exact adjoint Casimir scaling $S_A^{(2)}(r)/[S_F^{(2)}(r)]^{N_c/C_F}$ are verified throughout.

### 5.1 Lattice convergence table ($N_c=3$, `g2mu=1.4`, `m_ir=0.25`)

| $N_{\mathrm{grid}}$ | $N_{\mathrm{cfg}}$ | $N_{\mathrm{rap}}$ | $S_F(2)$ | $S_F(4)$ | Casimir$(2)$ | Casimir$(4)$ | $\max\|VV^\dagger-I\|$ | $\max|\det V - 1|$ |
|---|---|---|---|---|---|---|---|---|
| 16 | 40 | 4 | $0.5827\pm 0.0035$ | $0.3123\pm 0.0068$ | 1.0018 | 0.9934 | $5.2\times 10^{-15}$ | $6.7\times 10^{-15}$ |
| 16 | 80 | 16 | $0.5536\pm 0.0024$ | $0.2915\pm 0.0043$ | 1.0019 | 1.0044 | $1.1\times 10^{-14}$ | $1.4\times 10^{-14}$ |
| 24 | 60 | 16 | $0.5303\pm 0.0019$ | $0.2481\pm 0.0033$ | 1.0009 | 1.0003 | $1.1\times 10^{-14}$ | $1.4\times 10^{-14}$ |
| 32 | 60 | 16 | $0.5290\pm 0.0014$ | $0.2462\pm 0.0027$ | 1.0008 | 1.0225 | $1.3\times 10^{-14}$ | $1.8\times 10^{-14}$ |
| 24 | 120 | 32 | $0.5275\pm 0.0012$ | $0.2485\pm 0.0021$ | 0.9993 | 0.9809 | $1.7\times 10^{-14}$ | $1.9\times 10^{-14}$ |

### 5.2 Part A — Sea-quark TMD non-factorization, Gram rank, and odderon sensitivity

| $N_c$ | $S_F(2)$ | $\{Q_B, DQ_A, |D|^2Q_B\}$ $s/s_0$ | Noise floor | $L_2$ non-fact $\langle DQ_A\rangle$ | $N_c^2\times$ | $L_2$ non-fact $\langle |D|^2 Q_B\rangle$ | $N_c^2\times$ |
|---|---|---|---|---|---|---|---|
| 2 | 0.5514 | `[1.0000, 0.0766, 0.0148]` | 0.0263 | $0.3440\pm 0.0061$ | 1.376 | $0.2283\pm 0.0027$ | 0.913 |
| 3 | 0.5502 | `[1.0000, 0.1421, 0.0193]` | 0.0211 | $0.1835\pm 0.0023$ | 1.651 | $0.1376\pm 0.0016$ | 1.238 |
| 4 | 0.5482 | `[1.0000, 0.1837, 0.0218]` | 0.0074 | $0.1091\pm 0.0016$ | 1.745 | $0.0868\pm 0.0014$ | 1.389 |
| 5 | 0.5485 | `[1.0000, 0.2048, 0.0226]` | 0.0101 | $0.0725\pm 0.0007$ | 1.812 | $0.0603\pm 0.0008$ | 1.508 |

- Connected non-factorization is **56–97$\sigma$ nonzero** (`DQ`: $56.2\sigma, 79.6\sigma, 69.4\sigma, 96.7\sigma$; `D2Q`: $84.8\sigma, 84.5\sigma, 64.2\sigma, 80.0\sigma$ for $N_c=2,3,4,5$) and scales cleanly as $O(1/N_c^2)$.
- **Odderon / event-by-event $\mathrm{Im}\,D$ check ($N_c=3$, $G=16, N_{\mathrm{rap}}=8, N_{\mathrm{cfg}}=120, r=2$):** Standard MV gives $\langle\mathrm{Im}\,D\rangle = -0.00155\pm 0.00101$ and pointwise $\langle|D|^2-\mathrm{Re}(D^2)\rangle = 2\langle(\mathrm{Im}\,D)^2\rangle = +0.00198\pm 0.00013$; adding a C-odd cubic fluctuation (`odd_coeff=0.8`) with an impact-parameter gradient (`asym_amp=0.5`) boosts this **7.5$\times$** to $+0.01477\pm 0.00093$ ($\langle\mathrm{Im}\,D\rangle = +0.00502\pm 0.00283$).

### 5.3 Unintegrated coordinate-space Gram-matrix ranks (`mv_lattice_gram.py`)

Normalized SVD spectra $s/s_0$ (split-half noise floor in parentheses) across 20 non-degenerate triangles $(\bm{u},\bar{\bm{u}},\bm{z}')$ and 12 pairs:

| $N_c$ | LO `qA->qg` (2) | LO `gA->gg` (10) | NLO +large-$N_c$ 3-pt (8) | NLO all 14 (incl. $1/N_c^2$) |
|---|---|---|---|---|
| 2 | `[1, 0.0610]` (0.0235) | `[1, 0.2007, 0.0512, 0.0035, 0..0]` (0.0539) | `[1, 0.597, 0.397, 0.162, 0.065, 0.033, 0.017, 0.008]` (0.0842) | 12 nonzero (2 exact zeros) (0.0907) |
| 3 | `[1, 0.0937]` (0.0221) | `[1, 0.2349, 0.0502, 0.0062, ..., 0.0006, 0]` (0.0297) | `[1, 0.522, 0.374, 0.190, 0.074, 0.033, 0.017, 0.008]` (0.0539) | `[1, 0.498, 0.320, 0.184, 0.066, 0.063, 0.032, 0.020, 0.012, 0.009, 0.005, 0.003, 0.002, 0.002]` (0.0573) |
| 4 | `[1, 0.1045]` (0.0149) | `[1, 0.2438, 0.0544, 0.0064, ..., 0.0005, 0.0002]` (0.0258) | `[1, 0.511, 0.381, 0.194, 0.080, 0.033, 0.017, 0.010]` (0.0304) | `[1, 0.491, 0.320, 0.183, 0.069, 0.066, 0.031, 0.019, 0.013, 0.008, 0.004, 0.003, 0.002, 0.001]` (0.0368) |
| 5 | `[1, 0.1091]` (0.0110) | `[1, 0.2505, 0.0548, 0.0075, ..., 0.0004, 0.0002]` (0.0175) | `[1, 0.513, 0.383, 0.197, 0.083, 0.034, 0.016, 0.010]` (0.0225) | `[1, 0.494, 0.320, 0.183, 0.070, 0.066, 0.031, 0.020, 0.013, 0.009, 0.003, 0.002, 0.002, 0.001]` (0.0299) |

*(Note: `mv_lattice_gram.py` tests the unintegrated 3-point operators as functions of $(\bm{u},\bar{\bm{u}},\bm{z}')$, whereas its ad-hoc $\bm{z}'$-integrated proxy `int O33_2` fell below noise at 5 radii. Below in Sec. 5.4 we evaluate the **exact** $\bm{K}_\perp$-dependent Real + $V_1$ + $V_2$ sum — both analytically in GBW/Gaussian MV and numerically on the 2D-lattice $SU(N_c)$ MV model far above noise.)*

### 5.4 Exact $\bm{K}_\perp$-Dependent Real + $V_1$ + $V_2$ Closure Tests (`qgg_p2_closure_proof.py`)

#### 5.4.1 Exact GBW curve ($Q_s = 1$, $P_2$ channel, JIMWLK + CSS + DGLAP subtracted)

| $K_\perp / Q_s$ | $F_1(\bm{K})$ | $F_2(\bm{K})$ | $C_{\rm DL}(\bm{K})$ | $C_{\rm SL}(\bm{K})$ | $K_\perp^4 C_{\rm SL}$ | $C_{\rm fin}^{\rm sub}(\bm{K})$ | $K_\perp^4 C_{\rm fin}^{\rm sub}$ |
|---|---|---|---|---|---|---|---|
| 0.30 | $6.537\times 10^0$ | $1.034\times 10^0$ | $-4.113\times 10^{-2}$ | $+6.532\times 10^{-1}$ | $+0.00529$ | $+1.877\times 10^{+1}$ | $+0.15201$ |
| 1.00 | $3.830\times 10^0$ | $4.623\times 10^0$ | $-1.839\times 10^{-1}$ | $+3.460\times 10^{-1}$ | $+0.34601$ | $+1.183\times 10^{0}$ | $+1.18282$ |
| 2.00 | $7.847\times 10^{-1}$ | $9.206\times 10^{-1}$ | $-3.663\times 10^{-2}$ | $-7.364\times 10^{-3}$ | $-0.11782$ | $-2.367\times 10^{-2}$ | $-0.37876$ |
| 5.00 | $1.634\times 10^{-4}$ | $4.363\times 10^{-9}$ | $-1.736\times 10^{-10}$ | $-8.000\times 10^{-4}$ | $-0.50000$ | $-2.285\times 10^{-3}$ | $-1.42784$ |
| 8.00 | $1.531\times 10^{-10}$ | $1.290\times 10^{-25}$ | $-5.132\times 10^{-27}$ | $-1.221\times 10^{-4}$ | $-0.50000$ | $-3.261\times 10^{-4}$ | $-1.33588$ |
| 20.00 | $5.809\times 10^{-60}$ | $9.627\times 10^{-171}$ | $-3.830\times 10^{-172}$ | $-3.125\times 10^{-6}$ | $-0.50000$ | $-8.072\times 10^{-6}$ | $-1.29146$ |

At $K_\perp / Q_s = 20$, $K_\perp^4 C_{\rm SL} = -0.5000000$ matches the exact $-\frac{1}{2}$ asymptotic to 7 digits, and $K_\perp^4 C_{\rm fin}^{\rm sub} = -1.29146$ converges cleanly to $-\frac{77}{60} = -1.28333\dots$ as $O(Q_s^2 / K_\perp^2)$.

#### 5.4.2 High-SNR 2D-lattice $SU(N_c)$ MV-model verification ($G=16, N_{\mathrm{rap}}=12, N_{\mathrm{cfg}}=200$, $D_4$-symmetrized, 12 $|K|$-shells in $[0.39, 2.36]$)

Using consistent spectral derivatives for $\{F_1, F_2\}$ (and cross-checked with consistent centered-difference derivatives `lat`), at the same deep-saturation point `g2mu = 1.4*sqrt((4/3)/CF)`, `m_ir = 0.25`:

| $N_c$ | LO2 $\{F_1,F_2\}$ $s_1/s_0$ | $\{F_1,F_2,C_{\rm SL}\}$ $s/s_0$ (noise) | $C_{\rm SL}$ resid ($\sigma$) [`lat`] | $\{F_1,F_2,C_{\rm fin}-C_{\rm dil}\}$ $s/s_0$ (noise) | $C_{\rm fin}-C_{\rm dil}$ resid ($\sigma$) [`lat`] |
|---|---|---|---|---|---|
| 2 | 0.0306 | `[1, 0.2898, 0.0204]` (0.0197, $s_2/n=1.03\times$) | $0.4442\pm 0.0224$ (**19.8$\sigma$**) [91.5$\sigma$] | `[1, 0.3087, 0.0202]` (0.0341, $s_1/n=9.1\times$) | $0.4618\pm 0.0413$ (**11.2$\sigma$**) [31.9$\sigma$] |
| 3 | 0.0517 | `[1, 0.2899, 0.0205]` (0.0142, $s_2/n=1.45\times$) | $0.2648\pm 0.0147$ (**18.1$\sigma$**) [54.3$\sigma$] | `[1, 0.6821, 0.0240]` (0.0444, $s_1/n=15.4\times$) | $0.4650\pm 0.0420$ (**11.1$\sigma$**) [48.5$\sigma$] |
| 4 | 0.0592 | `[1, 0.2907, 0.0184]` (0.0109, $s_2/n=1.69\times$) | $0.2080\pm 0.0081$ (**25.6$\sigma$**) [68.4$\sigma$] | `[1, 0.6908, 0.0207]` (0.0133, $s_2/n=1.55\times$) | $0.3496\pm 0.0250$ (**14.0$\sigma$**) [49.7$\sigma$] |
| 5 | 0.0605 | `[1, 0.2916, 0.0179]` (0.0062, $s_2/n=2.87\times$) | $0.1988\pm 0.0076$ (**26.0$\sigma$**) [97.5$\sigma$] | `[1, 0.6407, 0.0201]` (0.0130, $s_2/n=1.55\times$) | $0.3320\pm 0.0279$ (**11.9$\sigma$**) [54.4$\sigma$] |

*(In addition, `C_fin` itself vs $\mathrm{span}\{F_1, F_2\}$ yields $11.0\sigma, 6.4\sigma, 6.8\sigma, 8.7\sigma$ for $N_c=2,3,4,5$.)*

**Multi-target Closure 2 lattice test (6 distinct $SU(3)$ MV ensembles at fixed $|K|$, $(g^2\mu, m_{\rm ir})\in\{(0.50,0.25),(0.85,0.25),(1.20,0.25),(1.60,0.25),(1.10,0.15),(1.10,0.45)\}$, $N_{\rm cfg}=140$ each):**
- At $|K| = 0.393$: $C_{\rm SL}$ resid $= 0.1430\pm 0.0072$ (**19.8$\sigma$**, $s_1/n = 8.6\times$); $C_{\rm fin}-C_{\rm dil}$ resid $= 0.2399\pm 0.0095$ (**25.2$\sigma$**, $s_1/n = 2.2\times$).
- At $|K| = 0.785$: $C_{\rm SL}$ resid $= 0.2669\pm 0.0263$ (**10.1$\sigma$**, $s_1/n = 5.3\times$); $C_{\rm fin}-C_{\rm dil}$ resid $= 0.1767\pm 0.0297$ (**5.9$\sigma$**).

---

## 6. Weakest Steps and Explicitly Open Parts

1. **Hard non-soft virtual coefficient functions in $qA\to qg$ ($k_{3\perp}\sim P_\perp$, $z_3\sim 1$):** The finite $O(\alpha_s)$ hard virtual impact-factor coefficient $\mathcal{H}_{\rm NLO}(\bm{P},\vartheta)$ multiplying $\mathcal{F}_{qg}^{(1,2)}(\bm{K})$ is not computed here. However, as proved in Sec. 4.3.2, every virtual graph interfering with $\mathcal{M}_{\rm LO}^\dagger(\bar{\bm{u}})$ carries $S(\bm{K}) \propto e^{-K_\perp^2/Q_s^2}$ in the large-$N_c$ GBW model and therefore cannot cancel the power-law $O(M_{22}/K_\perp^4)$ obstruction to closure.
2. **Gluon-initiated real+virtual channels ($gA\to gg(+g)$ and $gA\to q\bar q(+g)$):** Not yet decomposed at finite $N_c$ beyond the LO basis and the sea-quark $gA\to qg(\bar q)$ channel.
3. **MV initial condition vs JIMWLK-evolved correlators:** Our numerical lattice verification uses the Gaussian MV initial condition (no JIMWLK evolution of the 3-point double-dipole correlator $S_2$).
4. **All-order single-log Sudakov resummation:** We derive the exact one-loop single-log coefficient $C_{\rm SL}(\bm{K})$ and prove its non-closure onto $\{\mathcal{F}_{qg}^{(1)},\mathcal{F}_{qg}^{(2)}\}$, leaving two-loop / all-order resummation open.
5. **Published source mismatches noted transparently:** `2604.07509` App. E lines 2296–2298 ($S_{q\bar q g}^{q\bar q g,(5)}$ prefactor/signs) and `2503.16162` App. B ($\Gamma_C$ polarization sum).

---

## 7. Files and Reproduction Command

All deliverables reside in this directory:
- `color_algebra_lo_seaquark.py` $\to$ `data/color_algebra_lo_seaquark.json`
- `qgg_4d_qcd_check.py` $\to$ `data/qgg_4d_qcd_check.json`
- `qgg_semihard_fierz_virtual.py` $\to$ `data/qgg_semihard_fierz_virtual.json`
- `mv_lattice_gram.py` $\to$ `data/mv_lattice_gram.json`
- `qgg_p2_closure_proof.py` $\to$ `data/qgg_p2_closure_proof.json`
- `reproduce.sh` (runs all 5 scripts single-threaded; total runtime ~2.8 min).

**Exact reproduction command:**
```bash
bash reproduce.sh
```

**References cited:**
- `arXiv:2009.11930` (Iancu & Mulian, forward trijet production in $pA$ collisions, real corrections)
- `arXiv:2208.13872` (Caucal, Salazar, Schenke, Venugopalan, back-to-back inclusive dijets in DIS at NLO)
- `arXiv:2503.16162` (Caucal, Guerrero Morales, Iancu, Salazar, Yuan, *Phys. Lett. B*, sea-quark TMDs at small $x$)
- `arXiv:2510.08454` (Caucal, Iancu, Salazar, Yuan, *JHEP* 03 (2026) 198, gluon splitting at small $x$)
- `arXiv:2512.21466` (Caucal, Kang, Korcyl, Salazar, Schenke, Stebel, Venugopalan, Zhao, forward di-hadron notation)
- `arXiv:2604.07509` (Caucal, Guerrero Morales, Salazar, forward trijet production in $pA$ collisions: gluon-initiated channel, App. E)
- `arXiv:2610.26004` (Caucal & Salazar, *Encyclopedia of Nuclear Physics* review, Sec. 7 open problem)
