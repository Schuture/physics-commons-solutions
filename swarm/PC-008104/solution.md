# Solution: PC-008104 — Analytic $\rho^2$ Weight-Four Symbols and Leading-Singularity Classification for Planar Two-Loop Six-Gluon NMHV QCD Hard Functions

**Date:** 2026-12-25  
**Scope / Verdict:** **Partial result** (we do **not** construct the full $\rho^0$ or $\rho^1$ weight-four NMHV symbols or bootstrap inside the full $\mathcal{A}_{148}$ alphabet). Specifically, we establish two sharp, exact, reproducible results covering all three inequivalent planar six-gluon NMHV helicity orderings (`---+++`, `--+-++`, `-+-+-+`) alongside the three MHV orderings (`--++++`, `-+-+++`, `-++-++`) and the tree-zero sectors (`++++++`, `-+++++`):
1. **Target A — Exact analytic $\rho^2 = (N_f/N_c)^2$ weight-four hard-function symbols for ALL 8 independent planar two-loop six-gluon QCD helicities:** We prove via loop counting and an assumption-free raw 4D Dirac-trace quadruple-cut evaluation that only the $4\times 4$ single-gluon-bridge kissing-box diagram can reach weight 4 at order $\rho^2$, that 6 of the 8 external box helicity patterns vanish identically, and that at weight 4 the $\rho^2$ symbol vanishes identically for `++++++`, `-+++++`, `--++++`, `-+-+++`, `---+++`, and `--+-++`. For the sole surviving helicities `-++-++` (1 channel) and `-+-+-+` (all 3 cyclic channels), we derive exact closed-form 4-term spinor-helicity prefactors, independently confirm the `-++-++` kissing-box prefactor replacement of [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Eq. (61) (superseding [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Eq. (60), which quotes [arXiv:2602.02783v2](https://arxiv.org/abs/2602.02783) Eq. (104) / `anc/ggggggmppmppNf2.m` `Rf2[12]`), match `ref_data/ggggggmppmppNf2.m` word-for-word on all 352/352 words, and obtain the exact 1,056-word, 21-letter pure-shuffle weight-4 symbol for `-+-+-+` — matching every single $\rho^2$, $w=4$ entry of [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Table 5.
2. **Target B — Complete 4D leading-singularity (LS) classification for all 3 NMHV orderings and mapping to the 11 extra NMHV letters:** We classify all 15 planar 1-loop boxes (`6` `1m`, `6` `2mh`, `3` `2me`) and both planar 3-mass triangles (`r_1`, `r_2`) across all 3 NMHV and 3 MHV orderings for gluon, fundamental Dirac-quark ($N_f^1$), complex-scalar, and $\mathcal{N}=4$ loops (calibrated against `ref_data/ggggggoneloop.m` and exact $\mathcal{N}=4$ supersymmetric cancellation). We prove all `2me` boxes vanish identically for NMHV, prove `---+++` has zero quark/scalar boxes and zero 3-mass triangles, prove via 160-digit Forde triple cuts and PSLQ that all 9/9 nonzero 3-mass triangle cases satisfy $c_3 \in \lambda^{-3}\mathbb{Q} = r_i^{-6}\mathbb{Q}$ (multiplying pure $\Phi^{(1)} = r_i I_3^{3m}$ with algebraic prefactor $\propto 1/r_i^7$) and $(b_1-b_2)r_i \in \mathbb{Q}$, verify the 2-term BCFW tree amplitude $A_6^{(0)}(---+++)$, compute the 2-loop double-triangle composite-cut helicity/quark-loop selection rules (`DP 197` [$r_3$], `DP 187` [$r_4$], `DP 197'` [$r_5$]), prove $N_f^2$ cannot enter double triangles, prove exact algebraic factorization identities for `r_3`, `W_167`, `W_170`, `W_173`, and map all 11 extra NMHV letters (`W_118, W_119, W_167..W_175`) of [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Eq. (42) and Table 6.

---

## 1. Conventions, IR-Subtraction Scheme, and Normalization

We follow [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Secs. 2.1 and 3.3 (Eqs. (1)–(6), (20), and Catani HV subtraction Eqs. (24)–(34)):
- **Kinematics:** All six gluon momenta outgoing, $p_i^2 = 0$, $\sum_{i=1}^6 p_i = 0$, mostly-minus metric $\eta_{\mu\nu} = \mathrm{diag}(1,-1,-1,-1)$, $p_{i,\alpha\dot\alpha} = \lambda_{i,\alpha}\widetilde\lambda_{i,\dot\alpha}$, $s_{ij} = \langle ij\rangle[ji]$. Nine basic channel letters: $\{W_1,\ldots,W_9\} = \{s_{12}, s_{23}, s_{34}, s_{45}, s_{56}, s_{61}, s_{123}, s_{234}, s_{345}\}$, and one-mass-box difference letters $\{W_{16},\ldots,W_{27}\}$ ($W_{15+i} = s_{i,i+1} - s_{i,i+1,i+2}$, $W_{21+i} = s_{i,i+1} - s_{i-1,i,i+1}$; e.g. $W_{18}=s_{34}-s_{345}$, $W_{21}=s_{61}-s_{345}$, $W_{22}=s_{12}-s_{345}$, $W_{25}=s_{45}-s_{345}$, verified in `anc/definitions.m`), with cyclic shift $\mathcal{T}: i \mapsto i+1 \pmod 6$.
- **Five Källén square roots** ([arXiv:2612.28225](https://arxiv.org/abs/2612.28225) `eq:families-kallen-roots`):
  $$r_1 = \sqrt{\lambda(s_{12}, s_{34}, s_{56})}, \quad r_2 = \mathcal{T}(r_1), \quad r_3 = \sqrt{\lambda(s_{12}, s_{36}, s_{45})}, \quad r_4 = \mathcal{T}(r_3), \quad r_5 = \mathcal{T}^2(r_3),$$
  with $\lambda(a,b,c) = a^2 + b^2 + c^2 - 2ab - 2ac - 2bc$.
- **Regularization and Catani IR scheme (HV, $D_s = D = 4-2\epsilon$, $\mu^2=1$):** With $\rho = N_f/N_c$ ($N_f$ massless fundamental Dirac quarks), $\beta_0 = \frac{11}{3} - \frac{2}{3}\rho$, $\beta_1 = \frac{34}{3} - \frac{13}{3}\rho$, and $\overline{\mathrm{MS}}$ renormalized planar amplitudes $\mathcal{A}^{(L)}$:
  $$\mathcal{H}^{(1)} = \mathcal{A}^{(1)} - \mathbf{I}^{(1)}(\epsilon)\mathcal{A}^{(0)}, \qquad \mathcal{H}^{(2)} = \mathcal{A}^{(2)} - \mathbf{I}^{(1)}(\epsilon)\mathcal{A}^{(1)} - \mathbf{I}^{(2)}(\epsilon)\mathcal{A}^{(0)},$$
  $$\mathbf{I}^{(1)}(\epsilon) = -N(\epsilon)\!\left(\frac{1}{\epsilon^2}+\frac{\beta_0}{2\epsilon}\right)\sum_{i=1}^6 e^{\epsilon L_i}, \quad \mathbf{I}^{(2)}(\epsilon) = -\tfrac{1}{2}(\mathbf{I}^{(1)}(\epsilon))^2 - \frac{\beta_0}{\epsilon}\mathbf{I}^{(1)}(\epsilon) + \frac{N(\epsilon)}{N(2\epsilon)}\!\left(\frac{\beta_0}{\epsilon}+K\right)\mathbf{I}^{(1)}(2\epsilon) + \frac{6 H_g N(\epsilon)}{\epsilon},$$
  where $N(\epsilon) = e^{\gamma_E\epsilon}/\Gamma(1-\epsilon)$, $L_i = \log\!\bigl(\frac{\mu^2}{-s_{i,i+1}-i0}\bigr)$ ([arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Eq. (34), equal to $-\log(-s_{i,i+1}-i0)$ at $\mu^2=1$), $K = \frac{67}{9}-\frac{\pi^2}{3}-\frac{10}{9}\rho$, and $H_g = \frac{\zeta_3}{2}+\frac{5}{12}+\frac{11\pi^2}{144} - (\frac{\pi^2}{72}+\frac{89}{108})\rho + \frac{5}{27}\rho^2$. Importantly, the **weight-4 symbol** of $\mathcal{H}^{(2,2)}$ (the coefficient of $\rho^2$) is **completely scheme-independent** between Catani and minimal subtraction: all IR/UV subtractions proportional to $\rho^2$ carry at most weight 3 ($\mathbf{I}^{(2)}|_{\rho^2} = -\frac{1}{2}(\mathbf{I}^{(1)})^2|_{\rho^2} - \frac{\beta_0}{\epsilon}\mathbf{I}^{(1)}|_{\rho^2} \sim \epsilon^{-2}\log^2 s$ gives at most weight 2, the UV counterterm $3\beta_0^2/\epsilon^2\,\mathcal{A}^{(0)}$ gives weight 0, and $\mathbf{I}^{(1)}|_{\rho}\mathcal{A}^{(1)}|_{\rho}$ has $\epsilon^{-1}\times \mathcal{O}(\epsilon^1 w_3)$ giving at most weight 3).
- **Polarization phase convention:** In `rho2_weight4_symbols.py`, we use $\varepsilon_i^+ = |r\rangle[i|/\langle ri\rangle$ and $\varepsilon_i^- = |i\rangle[r|/[ir]$ (uniform sign without the extra minus in Dixon's $\varepsilon_i^- = -\sqrt{2}|i\rangle[r|/[ir]$). Changing from an even number of negative helicities (`-++-++`) to an odd number (`-+-+-+`) introduces at most a global phase $(-1)$ relative to Dixon's convention, while **all three relative channel signs within `-+-+-+` are exact (`+1, +1, +1`)** and the amplitude normalization matches `-++-++` in [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Eq. (61) identically.

---

## 2. Target A: Exact Analytic $\rho^2$ Weight-Four Symbols for All 8 Helicities

### 2.1 Why only the kissing-box topology can contribute at weight 4
In planar leading-color two-loop six-gluon QCD, the $\rho^2 = (N_f/N_c)^2$ coefficient receives contributions solely from diagrams containing **two closed fundamental quark loops**. Because QCD has no four-quark vertex and connecting two quark loops by two or more gluons creates at least a third loop, the two quark loops can be joined by **only a single gluon propagator** (or appear as two independent 1-loop quark bubbles on a tree diagram). Consequently:
- Factorized bubble $\times$ 1-loop-quark topologies (e.g., a $1/\epsilon$ quark bubble multiplying a 1-loop quark-loop box/triangle/bubble) reach at most transcendental weight $3$ ($\frac{1}{\epsilon}\times \mathcal{O}(\epsilon^1 w_3)$ from the 1-loop box's $\epsilon^1$ tail, matching [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Eq. (49); note a massless quark loop itself has no soft/collinear $1/\epsilon^2$ IR poles, only UV $1/\epsilon$ bubble poles).
- For a $(2,4)$ partition (a 3-point quark triangle with two external massless gluons $p_1, p_2$ and off-shell bridge $P = p_1+p_2$ glued to a 5-point quark subdiagram), the triple cut $\ell_1^2=\ell_2^2=\ell_3^2=0$ ($\ell_2 = c|1\rangle[2|$ or $c|2\rangle[1|$) has strictly **vanishing $c^0$ coefficient** across all four helicity pairs `(++, +-, -+, --)` (for generic reference spinors, leaving only $c^1, c^2, c^3$ terms for `+-`/`-+` and zero for `++`/`--`; verified symbolically in `rho2_weight4_symbols.py`, reflecting the absence of $1/\epsilon^2$ IR poles in a quark loop). Thus the 3-point quark triangle reduces purely to bubbles $\mathrm{Bub}(s_{12})$ and rational terms (finite part weight $\le 1$, UV pole $\propto 1/\epsilon$ times $\mathcal{O}(\epsilon^1 w_3)$ from the 5-point quark box), reaching at most weight $3$ rather than weight $4$. (Note: we treat a possible $(1,5)$ partition symmetrically — a 2-point gluon self-energy bubble on an external massless leg vanishes in dimensional regularization.)
- Thus **weight 4 at $\mathcal{O}(\rho^2)$ comes exclusively from the three planar cyclic channels of the $4\times 4$ kissing-box diagram** $I_{6}^{\mathrm{kb}}$:
  $$612|345 \;\; (P^2 = s_{345} = W_9), \qquad 456|123 \;\; (P^2 = s_{123} = W_7), \qquad 234|561 \;\; (P^2 = s_{234} = W_8),$$
  each carrying the product of two 1-mass box functions $F^{1m}(s,t;P^2) = -\mathrm{Li}_2(1-s/P^2) - \mathrm{Li}_2(1-t/P^2) + \log(s/P^2)\log(t/P^2)$.

### 2.2 Quadruple-cut Dirac-trace theorem (6/8 patterns vanish)
For a 1-mass quark box with three adjacent outgoing gluons $(a^{h_a}, b^{h_b}, c^{h_c})$ and one off-shell bridge gluon $P = p_a + p_b + p_c$, we evaluate the assumption-free raw 4D Dirac trace current $C_{\mathrm{box}}^\mu(a^{h_a}, b^{h_b}, c^{h_c}; P)$ summed over both quadruple-cut solutions ($\ell^{(1)}$: white-black-white; $\ell^{(2)}$: black-white-black) and both chiralities ($L, R$) in [`rho2_weight4_symbols.py`](file://rho2_weight4_symbols.py):
- **6 of 8 helicity patterns** (`+++`, `++-`, `+--`, `-++`, `--+`, `---`) **vanish identically** on both quadruple-cut solutions and both chiralities.
- Only **`+-+`** (supported purely on `sol1`, both $L$ and $R$ nonzero) and **`-+-`** (supported purely on `sol2`, both $L$ and $R$ nonzero) survive.
- Both surviving currents satisfy exact transversality $P_\mu C_{\mathrm{box}}^\mu = 0$ and complete independence of reference spinors (verified on two independent reference-spinor pairs).

Contracting $2\,C_L^\mu C_{R,\mu}/P^2$ across all 3 channels for all 8 independent six-gluon helicity configurations immediately determines which weight-4 $\rho^2$ symbols vanish (matching [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Table 5 identically):

| Helicity | `612\|345` ($W_9$) | `456\|123` ($W_7$) | `234\|561` ($W_8$) | Our $w=4$ letters | `2612.28225` Table 5 |
|---|:-:|:-:|:-:|---:|---:|
| `++++++` | `0` | `0` | `0` | `0` | `0` |
| `-+++++` | `0` | `0` | `0` | `0` | `0` |
| `--++++` | `0` | `0` | `0` | `0` | `0` |
| `-+-+++` | `0` | `0` | `0` | `0` | `0` |
| `-++-++` | **nonzero** | `0` | `0` | **9** (352 words) | **9** (352 words) |
| `---+++` | `0` | `0` | `0` | `0` | `0` |
| `--+-++` | `0` | `0` | `0` | `0` | `0` |
| `-+-+-+` | **nonzero** | **nonzero** | **nonzero** | **21** (1,056 words) | **21** (1,056 words) |

### 2.3 Exact closed-form 4-term spinor-helicity prefactors and Eq. (61) verification
From the quadruple-cut Dirac traces we obtain the exact, manifestly local-pole-free, 4-term spinor-helicity kissing-box prefactors (up to the overall common coupling/loop normalization fixed by matching `ggggggmppmppNf2.m` to unity):
- **Same-alternation channel `(a^+, b^-, c^+) | (d^+, e^-, f^+)` (`-++-++`, `612|345`):**
  $$K^{\mathrm{kb}}(a^+, b^-, c^+ \mid d^+, e^-, f^+) = -\frac{\langle ab\rangle^2\langle ef\rangle^2\langle cd\rangle^2 + \langle ab\rangle^2\langle de\rangle^2\langle cf\rangle^2 + \langle bc\rangle^2\langle ef\rangle^2\langle ad\rangle^2 + \langle bc\rangle^2\langle de\rangle^2\langle af\rangle^2}{\langle ac\rangle^4\langle df\rangle^4}.$$
  By direct symbolic simplification (`sp.simplify == 0` in `rho2_weight4_symbols.py`), this equals $\mathrm{PT}_{14}\,T_{14,2356}^{(2),\mathrm{kb,corr}}$ of [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Eq. (61) identically, where $\mathrm{PT}_{14} = \langle 14\rangle^4/(\langle 12\rangle\langle 23\rangle\langle 34\rangle\langle 45\rangle\langle 56\rangle\langle 61\rangle)$ and $T_{14,2356}^{(2),\mathrm{kb,corr}} = \frac{\langle 23\rangle\langle 56\rangle}{\langle 25\rangle\langle 36\rangle}(T_1+T_2) + T_3 + T_4$ (superseding [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Eq. (60), which quotes [arXiv:2602.02783v2](https://arxiv.org/abs/2602.02783) Eq. (104) / `anc/ggggggmppmppNf2.m` `Rf2[12]`; that expression omits $\frac{\langle 23\rangle\langle 56\rangle}{\langle 25\rangle\langle 36\rangle}$ and gives ratio `0.848551` on seeds `(1,3,7,13,23,37)`). Independently sewing the six 3-point $q\bar q g$ amplitudes and the 4-quark MHV tree $\mathcal{A}_4(q_L^+,\bar q_L^-,q_R^+,\bar q_R^-) = \langle\bar q_L\bar q_R\rangle[q_L q_R]/s_{345}$ yields exact ratio `-1` on **all four** fermion-loop orientations `(+1,+1), (+1,-1), (-1,+1), (-1,-1)` relative to `PT_14 * (T_1', T_3, T_4, T_2')`!
- **Opposite-alternation channel `(a^+, b^-, c^+) | (d^-, e^+, f^-)` (`-+-+-+`, all 3 cyclic channels):**
  $$K^{\mathrm{kb}}(a^+, b^-, c^+ \mid d^-, e^+, f^-) = \frac{\langle ab\rangle^2[ef]^2\langle c|P|d]^2 + \langle ab\rangle^2[de]^2\langle c|P|f]^2 + \langle bc\rangle^2[ef]^2\langle a|P|d]^2 + \langle bc\rangle^2[de]^2\langle a|P|f]^2}{P^2\,\langle ac\rangle^4\,[df]^4},$$
  where $P = p_a + p_b + p_c$ and $\langle u|P|v] = \sum_{k\in\{a,b,c\}} \langle uk\rangle[kv]$. Notice the exact mirror relation to the same-alternation formula: $[xy] \leftrightarrow \langle xy\rangle$ and $\langle u|P|v]^2/P^2 \leftrightarrow \langle uv\rangle^2$.

Hence the **complete analytic weight-4 $\rho^2$ hard-function symbols** (up to overall rational loop normalization matching `ref_data/ggggggmppmppNf2.m`) are:
$$\mathcal{S}_4\!\left(\mathcal{H}_6^{(2,2)}\right) = \begin{cases}
K^{\mathrm{kb}}(6^+,1^-,2^+ \mid 3^+,4^-,5^+)\,\mathcal{S}\bigl(F^{1m}(s_{61},s_{12};s_{345})\,F^{1m}(s_{34},s_{45};s_{345})\bigr), & (-++-++),\\[4pt]
\displaystyle\sum_{j\in\{0,2,4\}} \mathcal{T}^j\Bigl[K^{\mathrm{kb}}(6^+,1^-,2^+ \mid 3^-,4^+,5^-)\,\mathcal{S}\bigl(F^{1m}(s_{61},s_{12};s_{345})\,F^{1m}(s_{34},s_{45};s_{345})\bigr)\Bigr], & (-+-+-+),\\[8pt]
0, & \text{all other 6 helicities.}
\end{cases}$$

### 2.4 Verification of prefactors, symbols, symmetries, and limits
Verified in [`rho2_weight4_symbols.py`](file://rho2_weight4_symbols.py) (output [`rho2_results.json`](file://rho2_results.json)):
- **Exact match to raw 4D Dirac traces across 6 seeds** `(1, 3, 7, 13, 23, 37)`: `2*Dirac / K == 1` on `-++-++` and on **all 3 channels** of `-+-+-+` (and `K / (PT_14 * Eq61) == 1` on all 6 seeds; `K / (PT_14 * Eq60) = 0.848551` confirms the error in [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Eq. (60), quoting [arXiv:2602.02783v2](https://arxiv.org/abs/2602.02783) Eq. (104) / `anc/ggggggmppmppNf2.m` `Rf2[12]`).
- **Exact 352/352 word-for-word symbol match:** `ref_data/ggggggmppmppNf2.m` equals $\mathcal{S}\bigl(F^{1m}(6,1;9)\,F^{1m}(3,4;9)\bigr)$ identically (352 words, 9 letters `{1,3,4,6,9,18,21,22,25}`).
- **`-+-+-+` symbol anatomy:** The three cyclic channels `612|345` ($W_9$), `456|123` ($W_7$), `234|561` ($W_8$) each have 352 words with **pairwise overlaps `(0, 0, 0)`**, yielding **1,056 words** and **21 letters** `{W_1..W_9, W_16..W_27}` (matching [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Table 5 and Sec. 3.5 verbatim!). First entries = `{W_1..W_9}` (9 letters); second entries = all 21 letters $\subseteq \mathcal{A}_2$ of [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Eq. (48).
- **Integrability and pure-shuffle property:** Analytic check $d^2 F^{1m}(s,t;P) = 0$ passes identically in $(s,t,P)$, implying exact integrability of every shuffle product; $\Pi_4(\mathcal{S}_4(\mathcal{H}_6^{(2,2)})) = 0$ ([arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Eq. (49)) holds identically by construction. (Independent verification in `.tmp/verify_PC-008104.md` also confirmed full adjacent-pair integrability across all 1,056 words in all 3 slots, the exact Eulerian idempotent $e_1^{(4)} = 0$, $D=4-2\epsilon$ Feynman-parameter IR-finiteness of the 3-pt quark triangle, and 4-quark MHV sewing on all 3 channels of `-+-+-+` with identical ratio `-1`.)
- **Symmetries:** Exact little-group weights $t_j^{-2h_j}$ on all 6 legs, exact parity + cyclic-shift invariance on all 3 channels, and exact box-reflection symmetry $(a,b,c)\leftrightarrow(c,b,a)$, $(d,e,f)\leftrightarrow(f,e,d)$.
- **Soft and collinear limits of `-+-+-+`:** Under symmetric soft scaling $p_6 \to t\,p_6$ ($\lambda_6\to\sqrt{t}\lambda_6$, $\widetilde\lambda_6\to\sqrt{t}\widetilde\lambda_6$), the three channels scale as $t^{-1}$ (`612|345`), $t^{-1}$ (`456|123`), and $t^{+1}$ (`234|561`). In the first two channels $F^{1m}(s_{61},s_{12};s_{612})\to -\pi^2/6$ and $F^{1m}(s_{45},s_{56};s_{456})\to -\pi^2/6$, annihilating the weight-4 **symbol** (leaving a $\pi^2 \times w_2$ function term); in the third channel the double-zero $t^{+1}$ prefactor kills the $\log^2 t$ divergence. In the collinear limit $p_1 \parallel p_2$ ($\varepsilon \in \{10^{-2},10^{-4},10^{-6}\}$), all three prefactors stay finite (no $1/\langle 12\rangle$ or $1/[12]$ poles: $|K|\to 0.00121, 0.815, 0.000530$).

---

## 3. Target B: Complete 4D Leading-Singularity Classification for NMHV and the 11 Extra Letters

Implemented and verified in [`nmhv_ls_classification.py`](file://nmhv_ls_classification.py) (output [`nmhv_ls_results.json`](file://nmhv_ls_results.json)).

### 3.1 Calibration and complete 15-box classification (1 loop)
On the `-+-+++` 2-mass-easy box `(2,(3,4),5,(6,1))`, our quadruple-cut engine reproduces `ref_data/ggggggoneloop.m` identically: `r1g/(PT*R_25*norm) = -1`, `r1q/(PT*S_25*norm) = +1`, `(r1g - 4*r1q + 6*r1s)/(PT*norm) = -1` (exact $\mathcal{N}=4$ supersymmetric sum), and `1m` box `r1g/(PT*norm) = -1`. Running across all 15 planar boxes (`6` `1m`, `6` `2mh`, `3` `2me`):

| Helicity | Gluon `(1m, 2mh, 2me)` | Quark $N_f^1$ `(1m, 2mh, 2me)` | Scalar `(1m, 2mh, 2me)` | $\mathcal{N}=4$ `(1m, 2mh, 2me)` |
|---|:-:|:-:|:-:|:-:|
| `---+++` | `(6, 6, 0)` | **`(0, 0, 0)`** | **`(0, 0, 0)`** | `(6, 6, 0)` |
| `--+-++` | `(6, 6, 0)` | `(2, 3, 0)` | `(2, 3, 0)` | `(6, 6, 0)` |
| `-+-+-+` | `(6, 6, 0)` | `(6, 6, 0)` | `(6, 6, 0)` | `(6, 6, 0)` |
| `--++++` | `(6, 0, 3)` | `(0, 0, 0)` | `(0, 0, 0)` | `(6, 0, 3)` |
| `-+-+++` | `(6, 0, 3)` | `(2, 0, 1)` | `(2, 0, 1)` | `(6, 0, 3)` |
| `-++-++` | `(6, 0, 3)` | `(2, 0, 2)` | `(2, 0, 2)` | `(6, 0, 3)` |

Two structural consequences are immediate:
- **All `2me` boxes vanish identically for all three NMHV orderings** across every loop species (matching the classical 6-point NMHV $\mathcal{N}=4$ decomposition into `1m` and `2mh` boxes only: e.g., on `((1^-),(2^+,3^-),(4^+),(5^-,6^+))`, fixing corner `1^-` to MHV and corner `4^+` to $\overline{\mathrm{MHV}}$ forces one of the two 4-point corners to be a vanishing one-minus/one-plus amplitude for every internal helicity choice).
- **`---+++` has zero quark and scalar boxes** (and zero 3-mass triangles below), so its 1-loop $N_f^1$ amplitude has zero weight-2 polylogarithms, explaining why $\mathcal{H}_6^{(2,2)}(---+++)$ vanishes at $w=3,4$ in [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Table 5 (`w=1: 8, w=2: 8, w=3: 0, w=4: 0`).

### 3.2 Exact Forde 3-mass triangle classification and algebraicity (`r_1, r_2`)
Using Forde's exact triple-cut $t\to\infty$ expansion at 160-digit `mpmath` precision ($R=10^6$, $N=48$ Cauchy nodes) on both planar 3-mass triangles `(12|34|56)` ($\lambda=r_1^2=73744$) and `(23|45|61)` ($\lambda=r_2^2=29169$) at seed `3`:

| Helicity | Triangle | $|c_3^g|$ | $|c_3^q|$ | $|c_3^s|$ | $|c_3^g - 4c_3^q + 6c_3^s|$ | $v_{p_{\max}}(\mathrm{den}\,c_3)$ | $v_{p_{\max}}(\mathrm{den}[(b_1-b_2)r_i])$ |
|---|---|---:|---:|---:|---:|:-:|:-:|
| `---+++` | `r_1`, `r_2` | $\le 2\times 10^{-162}$ | `0` | `0` | $\le 2\times 10^{-162}$ | — | — |
| `--+-++` | `r_1` | $1.3\times 10^{-163}$ | `0` | `0` | $1.3\times 10^{-163}$ | — | — |
| `--+-++` | **`r_2`** | `94.69` | `81.55` | `38.59` | $1.6\times 10^{-144}$ | **3, 3, 3** | **0, 0, 0** |
| `-+-+-+` | **`r_1`** | `0.5244` | `0.1861` | `0.03664` | $2.8\times 10^{-142}$ | **3, 3, 3** | **0, 0, 0** |
| `-+-+-+` | **`r_2`** | `2.194` | `1.224` | `0.4507` | $5.2\times 10^{-145}$ | **3, 3, 3** | **0, 0, 0** |
| All 3 MHV | `r_1`, `r_2` | `0` | `0` | `0` | `0` | — | — |

Exact PSLQ (`tol=1e-65, maxcoeff=10^45`) confirms on **all 9/9** nonzero `(helicity, triangle, species)` tuples that:
- $c_3 = -\frac{1}{2}(b_1+b_2) \in \lambda^{-3}\mathbb{Q} = r_i^{-6}\mathbb{Q}$ (exact valuation $v_{p_{\max}} = 3$ for the largest prime factor of $\lambda$: $p_{\max}=419$ for $\lambda_1=2^4\cdot 11\cdot 419$ and $p_{\max}=463$ for $\lambda_2=3^2\cdot 7\cdot 463$), so multiplying the scalar 3-mass triangle $I_3^{3m} = \Phi^{(1)}/r_i$ produces an **algebraic prefactor $\propto 1/r_i^7$** multiplying pure $\Phi^{(1)}$ (with $N=4$ cancelling to $<10^{-141}$!).
- The branch difference satisfies $(b_1 - b_2) r_i \in \mathbb{Q}$ with $v_{p_{\max}} = 0$ (strictly $\propto 1/r_i$).

We also verify the exact 2-term BCFW tree amplitude $A_6^{(0)}(---+++)$ (`[1,6>` vs `[3,4>` ratio `= 1`, matching the 2-term Mangano-Parke formula `t_a + t_b` to `1` identically; note the $s_{123}$ pole vanishes since $(1^-,2^-,3^-,P^+)$ and $(-P^-,4^+,5^+,6^+)$ are one-plus/one-minus 4-point trees).

### 3.3 Two-loop double-triangle selection rules (`r_3, r_4, r_5`) and the 11 extra NMHV letters
For the five-propagator 2-mass-easy double-triangle topologies (`DP 197`: $(12|45|3,6)$ [$r_3$]; `DP 187`: $(23|56|4,1)$ [$r_4$]; `DP 197'`: $(34|61|5,2)$ [$r_5$]), counting valid internal helicity assignments such that all four 4-point tree vertices have helicity sum `0` gives:

| Helicity | `r_3` (`g, qL, qR, qB`) | `r_4` (`g, qL, qR, qB`) | `r_5` (`g, qL, qR, qB`) |
|---|:-:|:-:|:-:|
| `---+++` | `(1, 0, 0, 0)` | `(1, 0, 0, 0)` | `(3, 2, 2, 0)` |
| `--+-++` | `(2, 0, 2, 0)` | `(2, 2, 0, 1)` | `(3, 2, 2, 0)` |
| `-+-+-+` | `(3, 2, 2, 0)` | `(3, 2, 2, 0)` | `(3, 2, 2, 0)` |
| All 3 MHV | `(0, 0, 0, 0)` | `(0, 0, 0, 0)` | `(0, 0, 0, 0)` |

where `qL`, `qR`, `qB` denote a single fundamental quark loop on the left triangle, right triangle, or outer 4-edge perimeter. **At order $N_f^2$, double triangles are strictly forbidden** because the central rung $D_5$ is shared by both triangles (no two disjoint quark loops exist in the graph).

Exact symbolic factorization identities for $r_3$ and the double-triangle letters `W_167, W_170, W_173` ([arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Eq. (43)):
$$r_3^2 = \lambda(s_{12}, s_{36}, s_{45}) = (s_{123}+s_{345})^2 - 4 s_{12} s_{45},$$
with `num × den` equal to: $W_{167}\mapsto 4 s_{12} s_{45}$, $W_{170}\mapsto 4(s_{12}s_{45} - s_{123}s_{345}) = -4 W_{49}$, and $W_{173}\mapsto 4 s_{12}(s_{12} - s_{123} - s_{345} + s_{45}) = 4 s_{12} s_{36}$.

Combined with [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Eq. (42) and Table 6, the **11 extra NMHV letters** $\mathcal{A}_{\mathrm{finite}} \setminus \mathcal{A}_{137}$ map as follows:

| Letters | Root | DP Pure Integral ([arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Table 6) | Our 4D LS / Helicity Evidence |
|---|---|---|---|
| $W_{118}$ | $r_1 = \sqrt{\lambda(s_{12},s_{34},s_{56})}$ | `257` ($D_1 D_3 D_5^2 D_8$, $r_1/\epsilon$, enters at $w=3$) | 1-loop 3m triangle nonzero only in `-+-+-+` ($c_3\propto r_1^{-6}$) |
| $W_{119}$ | $r_2 = \sqrt{\lambda(s_{23},s_{45},s_{61})}$ | `249` ($D_2 D_4 D_5^2 D_7$, $r_2/\epsilon$, enters at $w=3$) | 1-loop 3m triangle nonzero in `--+-++`, `-+-+-+` ($c_3\propto r_2^{-6}$) |
| $W_{167}, W_{170}, W_{173}$ | $r_3 = \sqrt{\lambda(s_{12},s_{36},s_{45})}$ | `197` ($D_1 D_3 D_5 D_7 D_9$, perm `123456`, $w=4$) | Allowed by helicity for all 3 NMHV; forbidden for all 3 MHV & $N_f^2$ |
| $W_{168}, W_{171}, W_{174}$ | $r_4 = \mathcal{T}(r_3)$ | `187` ($D_2 D_4 D_5 D_6 D_8$, perm `123456`, $w=4$) | Allowed by helicity for all 3 NMHV; forbidden for all 3 MHV & $N_f^2$ |
| $W_{169}, W_{172}, W_{175}$ | $r_5 = \mathcal{T}^2(r_3)$ | `197'` ($D_1 D_3 D_5 D_7 D_9$, perm `165432`, $w=4$) | Allowed by helicity for all 3 NMHV; forbidden for all 3 MHV & $N_f^2$ |

*(Note: helicity counting is a necessary condition, not sufficient — e.g. [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Table 5 shows `---+++` uses 95 letters at $\rho^0,\rho^1$ vs 136 for `--+-++` and 142 for `-+-+-+`; determining which exact subset of `W_167..W_175` has nonzero numeric coefficient in `---+++` and `--+-++` requires the full 2-loop IBP/cut evaluation.)*

---

## 4. Reproduction Command and Files

Single-core reproduction (<1 GB RAM, ~18 s total):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-008104/rho2_weight4_symbols.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-008104/nmhv_ls_classification.py
```

Directory contents of `submission/PC-008104/`:
- [`rho2_weight4_symbols.py`](file://rho2_weight4_symbols.py) — Raw 4D Dirac-trace theorem, closed-form 4-term kissing-box prefactors, 6-seed & 4-quark sewing checks, Eq. (61) symbolic identity, symmetry/soft/collinear checks, exact 352/352 match and 1,056-word / 21-letter `-+-+-+` symbol.
- [`nmhv_ls_classification.py`](file://nmhv_ls_classification.py) — Calibrated 15-box classifier, 160-digit Forde 3-mass triangle classifier with PSLQ algebraicity tests, 2-term BCFW `---+++` tree check, double-triangle selection rules, and `r_3`/`W_167..W_173` factorization identities.
- [`rho2_results.json`](file://rho2_results.json), [`nmhv_ls_results.json`](file://nmhv_ls_results.json) — Machine-readable outputs (8.2 KB and 11.8 KB).
- [`ref_data/ggggggmppmppNf2.m`](file://ref_data/ggggggmppmppNf2.m), [`ref_data/ggggggoneloop.m`](file://ref_data/ggggggoneloop.m) — Verbatim ancillary files from [arXiv:2602.02783v2](https://arxiv.org/abs/2602.02783) `anc/`.

---

## 5. Closest Prior Results, Searches Performed, Weakest Step, and Still Open

- **Closest prior results (all opened and read directly):**
  - Y. Liu, Y. Wu, Z. Yang, Y. Zhang, *Numerical two-loop six-gluon QCD amplitudes*, [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) (Dec 17, 2026): computes all 8 planar leading-color 2-loop 6-gluon QCD amplitudes numerically at P1 and P2, extracts numeric-point finite-remainder symbols, establishes the 148-letter NMHV alphabet $\mathcal{A}_{148}$ (Eq. (42), Table 6), Table 5 letter counts, Eq. (49) pure-shuffle property, and the `-++-++` kissing-box replacement Eq. (61) (citing private communication that an erratum to `2602.02783` is in preparation). Does **not** give analytic closed-form kissing-box prefactors for `-+-+-+` or analytic NMHV symbols.
  - S. Carrôlo, D. Chicherin, J. Henn, Q. Yang, Y. Zhang, *QCD scattering amplitudes and prescriptive unitarity*, [arXiv:2602.02783v2](https://arxiv.org/abs/2602.02783) (*JHEP* **08** (2026) 100): bootstraps all 3 planar 2-loop MHV maximal-weight symbols inside $\mathcal{A}_{137}$ (the `-++-++` kissing-box prefactor in Eq. (104) / `anc/ggggggmppmppNf2.m` `Rf2[12]`, quoted in `2612.28225` Eq. (60), is corrected in `2612.28225` Eq. (61)); leaves NMHV and 3-mass-triangle prefactors open (Sec. 8).
  - S. Carrôlo, D. Chicherin, J. Henn, Q. Yang, Y. Zhang, *Bootstrapping Six-Gluon QCD Amplitudes*, [arXiv:2510.20565v2](https://arxiv.org/abs/2510.20565) (*Phys. Rev. Lett.* **136** (2026) 181602) and [arXiv:2606.27801](https://arxiv.org/abs/2606.27801) (Jun 26, 2026): `--++++` bootstrap and MHV summary (NMHV open).
  - Integral/alphabet references cited in `2612.28225`: S. Abreu et al. [arXiv:2412.19884](https://arxiv.org/abs/2412.19884), J. Henn et al. [arXiv:2501.01847](https://arxiv.org/abs/2501.01847), Y. Liu et al. [arXiv:2603.16831](https://arxiv.org/abs/2603.16831) (`DP`/`HB` pure integral families and basis numbering).
- **Searches performed:** Direct reading of LaTeX source (`main.tex`, `integral-families-review.tex`, `main.bbl`) of `arXiv:2612.28225`, ancillary Mathematica files (`README.txt`, `definitions.m`, `ggggggmppmppNf2.m`, `ggggggoneloop.m`) of `arXiv:2602.02783v2`, and web/arXiv triage through Dec 25, 2026. No analytic weight-4 symbol for planar 2-loop 6-gluon NMHV QCD (even at $\rho^2$ with closed-form `-+-+-+` prefactor) was found in the literature.
- **Weakest step:**
  1. Our `rho2_weight4_symbols.py` verifies `K_kb_pmp_mpm` against raw 4D Dirac traces and verifies exact word/letter counts (`1,056` words, `21` letters) and symmetry/limit properties, **not** the exact numeric value of $\mathcal{H}_6^{(2,2)}|_{w=4}$ at `2612.28225`'s physical points `P1`/`P2` (which would additionally require matching the exact overall loop/coupling normalization and momentum-twistor sign chart `x_i -> Z_i` of `2612.28225`, and note Dixon's global `-1` phase between even and odd numbers of negative helicities).
  2. The PSLQ proof that $c_3 \in \lambda^{-3}\mathbb{Q}$ and $(b_1-b_2)r_i\in\mathbb{Q}$ is established at a single generic rational 4D point (`seed=3`, 160 digits, `tol=1e-65`) rather than by closed-form symbolic tensor reduction of the 3-mass triangle.
  3. The double-triangle analysis (`DP 197/187/197'`) is helicity/quark-loop selection counting only — we did not compute the actual 5-propagator 2-loop composite-cut residues or analytic prefactors of `DP 257/249/197/187`.
- **Still open:**
  1. Complete analytic **$\rho^0$ and $\rho^1$ weight-four symbols** for all three planar 2-loop six-gluon NMHV hard functions (`---+++`, `--+-++`, `-+-+-+`) inside the 148-letter alphabet $\mathcal{A}_{148}$ of [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Eq. (42) (requiring the full 2-loop NMHV leading-singularity prefactors including `DP 257/249/197/187`, explicit weight-4 $\mathcal{A}_{148}$ integrable function-space construction, and bootstrap/analytic reconstruction).
  2. Analytic weight-$\le 3$ symbols at order $\rho^2$ (note `---+++` vanishes at $w=3$, `--+-++` has 19 letters at $w=3$, `-+-+-+` has 25 letters at $w=3$, all pure shuffle products per [arXiv:2612.28225](https://arxiv.org/abs/2612.28225) Eq. (49)) and exact matching to the numeric `P1`/`P2` symbol tables and period terms of [arXiv:2612.28225](https://arxiv.org/abs/2612.28225).
  3. Exact symbolic closed-form expressions for the 1-loop NMHV 3-mass triangle coefficients $c_3(r_1), c_3(r_2)$ (confirming $\lambda^{-3}$ algebraically over generic spinors) and the 2-loop `DP 257/249/197/187` algebraic leading singularities.
