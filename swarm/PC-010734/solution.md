# PC-010734: Correlator-Level Double Copy for Finite-Momentum de Sitter Graviton Correlators

**Verdict:** `partial`

**Scope statement (strict):** We do **not** construct an auxiliary-term-free correlator-level double copy expressing the full tree-level $\mathrm{dS}_4$ 4-graviton wavefunction coefficient $\psi_4^{\mathrm{grav}}$ purely from $\psi_4^{\mathrm{YM}}$ (nor do we prove a no-go against unrestricted rational, non-local, or integro-differential functionals, $n \ge 5$, or loops). Instead, we deliver three rigorously verified, reproducible partial results:
1. A complete from-scratch symbolic audit of `arXiv:2609.28639v2` (Bala–Jain–Singh, Eqs. (29)–(49) and Sec. 4.2 Eqs. (60)–(62), (66)) together with the exact 60-digit orthogonal-Grassmannian $\tau$-contour map back to $\mathrm{dS}_4$ momentum space (including $A^{\mathrm{diff}}$ and verified literature errata across `2609.28639v2`, `2304.07206v3`, `2212.07370`, and `2602.07117v2`).
2. A self-contained 60-digit encoding of exact tree-level $\mathrm{dS}_4$ wavefunction coefficients ($\psi_{\phi,A}$, $\psi_{\phi,\gamma}$, color-ordered $\psi_4^{\mathrm{YM}}$, $\psi_4^{\mathrm{grav}}$) and in-in trispectra ($\langle\phi^4\rangle'$, $\langle\gamma^4\rangle'$) across all independent helicity sectors (`++++`, `+++-`, `--++`, `-+-+`, plus `-++-` for WFC checks), verified against `2212.07370` `anc/graviton-quartic-WFC.txt`, KK, COT, trimmed MLT, and $E \to 0$ flat-space limits.
3. Exact analytic obstructions, $\mathbb{F}_p$-certified ($p = 2^{61}-1$) rank/inconsistency no-go results for explicitly stated classes of algebraic KLT bilinears and low-order boundary-energy differential operators acting on $\psi_4^{\mathrm{YM}}$ (and $\psi_{\phi,A}$), an exact dissection of `2304.07206v3` Eq. (4.4), and—as a constructive contrast—two exact, integral-free differential operators $\mathcal{L}_s^{(1)}, \mathcal{L}_s^{(2)}$ lifting the stripped exchange seeds $1/(E^2 E_L^2 E_R^2)$ and $1/(E E_L E_R)$ directly to the full graviton-exchange conformal-time integral $f_{2,2}^{(s)}$.

---

## Exact Reproduction Command

Self-contained (includes `submission/PC-010734/ref_data/graviton-quartic-WFC.txt` from `arXiv:2212.07370`; zero `.tmp/` dependencies; capped to 1 CPU core, `<1 GB` RAM):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-010734/run_all.py
```

Verified wall time: **153.5 s** total, exit code `0`, running sequentially:
- `ds4_wfcs.py` (0.5 s) $\to$ `wfcs_verification.json`
- `audit_2609_28639.py` $\to$ `audit_2609_28639_results.json`
- `test_nogo_and_diffops.py` $\to$ `nogo_scalar_results.json`
- `test_scalar_diffops_full.py` (15.0 s) $\to$ `nogo_scalar_diffops_full.json`
- `test_graviton_nogo.py` (41.3 s) $\to$ `nogo_graviton_results.json`

---

## Conventions and Definitions

Throughout `submission/PC-010734/` (unless explicitly flagging `2212.07370`!):
- External 3-momenta $\vec{k}_a \in \mathbb{R}^3$, $\sum_{a=1}^4 \vec{k}_a = 0$, norms $k_a = |\vec{k}_a|$, $k_{ab} = k_a + k_b$, $\alpha = k_1 - k_2$, $\beta = k_3 - k_4$.
- Mandelstam energies: $k_s = |\vec{k}_1 + \vec{k}_2|$, $k_t = |\vec{k}_1 + \vec{k}_4|$, $k_u = |\vec{k}_1 + \vec{k}_3|$, satisfying $k_s^2 + k_t^2 + k_u^2 = \sum_{a=1}^4 k_a^2$. (When calling `2212.07370` `anc/graviton-quartic-WFC.txt`, which defines $t = |\vec{k}_1+\vec{k}_3|, u = |\vec{k}_1+\vec{k}_4|$, we pass `s=k_s, t=k_u, u=k_t`.)
- Total and partial energies: $E = k_1 + k_2 + k_3 + k_4$, $E_L = k_{12} + k_s$, $E_R = k_{34} + k_s$ (and channel permutations $E_{L,R}^{(t,u)}$).
- Spinor-helicity map (3D Euclidean): $M_{\alpha\beta} = \lambda_\alpha \bar\lambda_\beta$ with $\langle \lambda \bar\lambda\rangle = 2|\vec{k}|$; polarization vectors satisfy $\epsilon_a \cdot \epsilon_a = \epsilon_a \cdot \vec{k}_a = 0$, $\epsilon_a^+ \cdot \epsilon_a^- = 1$, $(\epsilon_a^+)^* = \epsilon_a^-$, so $\sum_{h=\pm} \epsilon_a^{h,i}\epsilon_a^{-h,j} = \delta^{ij} - k_a^i k_a^j / k_a^2$. Note `2212.07370` Eq. (2.3d) normalizes spin-2 tensors so $\epsilon_{ij}^h \epsilon_{ij}^{h'*} = 2\delta_{hh'}$ and $\sum_h \epsilon_{ij}^h \epsilon_{kl}^{-h} = 2\Pi_{ijkl}$.
- **Wavefunction vs in-in correlator:** we keep $\psi_4$ strictly separate from the tree-level in-in trispectrum:
  $$\frac{\langle \prod_{a=1}^4 \phi_{\vec{k}_a}\rangle'}{4\prod_{a=1}^4 P_\phi(k_a)} = -\frac{1}{2}\operatorname{Re}\psi_{\phi^4} + \sum_{3\text{ perms}}\sum_h P_\gamma(s)\operatorname{Re}\psi_{\phi\phi\gamma^h}(\vec{k}_1,\vec{k}_2,-\vec{s})\operatorname{Re}\psi_{\phi\phi\gamma^h}(\vec{k}_3,\vec{k}_4,\vec{s}),$$
  $$\langle \gamma^{h_1}_{\vec{k}_1}\gamma^{h_2}_{\vec{k}_2}\gamma^{h_3}_{\vec{k}_3}\gamma^{h_4}_{\vec{k}_4}\rangle' = \left[4\sum_{3\text{ perms}}\sum_h P_\gamma(s)\operatorname{Re}\psi_{\gamma^{h_1}\gamma^{h_2}\gamma^h}\operatorname{Re}\psi_{\gamma^{h_3}\gamma^{h_4}\gamma^h} - 2\operatorname{Re}\psi_{\gamma^4}\right]\prod_{a=1}^4 P_\gamma(k_a),$$
  with $P_\phi(k) = H^2/(2k^3)$, $P_\gamma(k) = H^2/(M_{\mathrm{Pl}}^2 k^3)$, setting $H = M_{\mathrm{Pl}} = 1$ (and $g = \sqrt{2}$ in YM).
- **Grassmannian variables** (`2602.07117v2`, `2609.28639v2`): $C = (\mathbb{I}_{4\times 4}, -c_{4\times 4})$, $c_{ij}=-c_{ji}$, $S = c_{13}c_{24}-c_{14}c_{23}$, $T = c_{13}c_{24}-c_{12}c_{34}$, $U = -c_{14}c_{23}-c_{12}c_{34}$, $\Sigma = S+T+U$, $\Delta_S = -S+T+U$, $\Delta_T = S-T+U$, $\Delta_U = S+T-U$, $q_X = 1/\Delta_X$, $H = (12\bar 3\bar 4)^2 = c_{12}^4$ (in the gauge $(\bar 1\bar 2\bar 3\bar 4)=1$).
- **Grassmannian vs momentum space:** The $\tau$-integral over $c_{ij}(\tau) = \langle ij\rangle/E + \tau\,\epsilon_{ijkl}[\bar k\bar l]/2$ (with $\Sigma(\tau) = -2\tau E$) computes **discontinuities** ($\operatorname{Disc}_{k_1^2,k_3^2}$ or $\operatorname{Disc}_{k_1^2,k_2^2,k_3^2}$), **not** full momentum-space $\psi_4$.

---

## Pillar 1: Exact Audit of `arXiv:2609.28639v2` and $\tau$-Contour Map

### 1A. Exact SymPy Audit (`audit_2609_28639.py` $\to$ `audit_2609_28639_results.json`)

| Statement in `2609.28639v2` | Audit Result | Exact Expression / Finding |
|---|---|---|
| Eq. (29) reduced KK violation | **EXACT** | $\hat A_{ST}+\hat A_{TU}+\hat A_{US} = \frac{8H}{\Delta_S\Delta_T\Delta_U}$ |
| Eq. (30) complete KK relation | **EXACT** | $A_{ST}+A_{TU}+A_{US} = 0$ |
| Eqs. (31)–(34) numerators & Jacobi | **EXACT** | $A_{ST}=n_s/S-n_t/T$, $n_s=\frac{2H}{\Sigma}(q_U-q_T)$, $n_s+n_t+n_u=0$ |
| Generalized gauge uniqueness | **EXACT** | $n_s \to n_s+S\chi$ preserves Jacobi iff $\Sigma\chi=0 \implies \chi=0$ (for $\Sigma\neq 0$) |
| Eq. (40) $A_4^{\mathrm{grav}} = \sum n_i^2/S_i$ | **EXACT** | Matches $4H^2\Sigma^{-2}\sum_{\mathrm{cyc}}(q_U-q_T)^2/S$ identically |
| Eq. (42) $A_4^{\mathrm{grav,BCFW}}$ | **EXACT** | Identical to `2602.07117v2` Eq. (B.6): $-\frac{2H^2}{STU}(3\Sigma^{-2}-\Delta_S^{-2}-\Delta_T^{-2}-\Delta_U^{-2})$ |
| **Eq. (43) $A_4^{\mathrm{grav}} - A_4^{\mathrm{grav,BCFW}} = A^{\mathrm{diff}}$** | **SIGN ERROR** | Exact identity is $A_4^{\mathrm{grav}} - A_4^{\mathrm{grav,BCFW}} = \mathbf{-}\,A^{\mathrm{diff}}$, where $A^{\mathrm{diff}}=\frac{16H^2}{\Sigma^2}\sum_{\mathrm{cyc}}\frac{S}{\Delta_T^2\Delta_U^2}$ |
| Exchange residues at $S=0$ | **EXACT** | $\operatorname{Res}_{S=0} A_4^{\mathrm{grav}} = \operatorname{Res}_{S=0} A_4^{\mathrm{grav,BCFW}} = \frac{16H^2}{(T-U)^2(T+U)^2}$, $\operatorname{Res}_{S=0} A^{\mathrm{diff}} = 0$ |
| Shifted-energy poles $\Delta_S = e \to 0$ | **Differ** | $A_4^{\mathrm{grav}}$: $\frac{H^2}{TU(T+U)}e^{-2}-\frac{H^2(T^2-TU+U^2)}{T^2U^2(T+U)^2}e^{-1}$; $A_4^{\mathrm{grav,BCFW}}$: $\frac{2H^2}{TU(T+U)}e^{-2}+\frac{2H^2}{TU(T+U)^2}e^{-1}$; $A^{\mathrm{diff}}$: $\frac{H^2}{TU(T+U)}e^{-2}+\frac{H^2(T^2+TU+U^2)}{T^2U^2(T+U)^2}e^{-1}$ |
| **Eq. (44) flat-space limit ($\Sigma = \epsilon \to 0$)** | **REFUTED** | With $U = -S-T+\epsilon$: $A_{ST}\sim \frac{3H}{ST}\epsilon^{-1}$; $A_4^{\mathrm{grav}}\sim \frac{9H^2}{ST(S+T)}\epsilon^{-2}$; $A_4^{\mathrm{grav,BCFW}}\sim \frac{6H^2}{ST(S+T)}\epsilon^{-2}$; $A^{\mathrm{diff}}\sim \frac{-3H^2}{ST(S+T)}\epsilon^{-2}$. **Ratio is $9:6:-3 = 3:2:-1$, NOT $1:1:1$!** |
| Eqs. (45)–(49) $s$-copy ($s=2,\dots,6$) | **PARTIAL / TYPO** | Odd $s=3,5$: $N_S^{(s)}+N_T^{(s)}+N_U^{(s)}=0$; even $s=2,4,6$: nonzero. **Eq. (49) [`eq:diffscopy`] misses one factor of $S$**: $(N_S^{(s)}-n_s^s)/\mathrm{Eq.(49)} = S$ for all $s=2,\dots,6$. Flat-space BCFW:$s$-copy ratios are $6:9$ ($s=2$), $4:1$ ($s=3$), $8:9$ ($s=4$). |
| Sec. 4.2 Diff. BCJ (Eqs. (60)–(62), (66)) | **Verified at rational pt; caveat** | At $(c_{12},c_{13},c_{14},c_{23},c_{24},c_{34})=(2,3,5,7,11,13)$ with $H=c_{12}^4$: $(\mathcal{C}_s^{[1]}+\mathcal{C}_t^{[1]}+\mathcal{C}_u^{[1]})(A_{ST})=0$ and $\mathcal{C}_s^{[1]}(A_{ST})=\mathcal{C}_u^{[1]}(A_{TU})=\frac{728835319}{3156303150}$. **Caveat:** Eq. (60) [`eq:diff-Jacobi`] $\mathcal{C}_s^{[1]}+\mathcal{C}_t^{[1]}+\mathcal{C}_u^{[1]}=0$ is **false as an operator identity** (evaluates to $+12\,H/S$, $+5\,H/(ST)$, and $-3$ on $H/S$, $H/(ST)$, and $1$). |

Subleading $\epsilon^{-1}$ flat-space Laurent coefficients (with $U=-S-T+\epsilon$):
- $A_4^{\mathrm{grav}}$: $\frac{H^2(2S^2+11ST+2T^2)}{S^2T^2(S+T)^2}$,
- $A_4^{\mathrm{grav,BCFW}}$: $\frac{6H^2}{ST(S+T)^2}$,
- $A^{\mathrm{diff}}$: $-\frac{H^2(S+2T)(2S+T)}{S^2T^2(S+T)^2}$.

Because $\Delta_{S,T,U} \to -2(S,T,U)$ as $\Sigma \to 0$, $A^{\mathrm{diff}}$ contains a genuine flat-space graviton-exchange pole $+3H^2/(STU)\,\Sigma^{-2}$: no constant rescaling simultaneously matches both $S=0$ factorization and $\Sigma \to 0$. (The origin is that $A_{ST}$ has $3/\Sigma$ rather than $2/\Sigma$, so squaring $n_s$ gives $(3/2)^2\cdot 4 = 9$ while $A_4^{\mathrm{grav,BCFW}}$ gives $(3/2)\cdot 4 = 6$, and the difference is $-3$.)

### 1B. Exact 60-Digit Grassmannian $\tau$-Contour Map to $\mathrm{dS}_4$

Across **12 random physical 3D momenta** in the chamber $k_{12} > k_{34}$, $k_{13} < k_{24}$, $k_{14} < k_{23}$, ordering the finite poles as $(0, \bar\tau_s, \bar\tau_t, \bar\tau_u, \tau_s, \tau_t, \tau_u, \tau_{34}, \tau_{14}, \tau_{23}, \tau_{13}, \tau_{24})$ (with $\operatorname{Res}_{\tau_{12}} / \operatorname{Disc}_{123} \le 1.48\times 10^{-124}$ for $H=c_{12}^4$), define the symmetric residue functional incorporating the omitted $+\frac{1}{24}\operatorname{Res}_{\tau=\infty}$ term:
$$C_{\mathrm{sym}}[A] \equiv -\frac{1}{8}\!\left[\frac{2}{3}\operatorname{Res}_0 + \operatorname{Res}_{\bar\tau_s}+\operatorname{Res}_{\bar\tau_t}+\operatorname{Res}_{\bar\tau_u}+\operatorname{Res}_{\tau_{23}}+\operatorname{Res}_{\tau_{13}}\right]A + \frac{1}{24}\operatorname{Res}_{\infty} A = x_{\mathrm{sym}}\cdot \operatorname{Res}[A],$$
with $x_{\mathrm{sym}} = \frac{1}{48}(-2,-4,-4,-4,2,2,2,2,2,-4,-4,2)$.

- **Reduced YM (`2602.07117v2` Eq. (5.5)):** $(\operatorname{Res}_0 + \operatorname{Res}_{\bar\tau_s}+\operatorname{Res}_{\bar\tau_t}+\operatorname{Res}_{\tau_{13}})\hat A / \operatorname{Disc}_{k_1^2,k_3^2}[\psi_4^{\mathrm{YM}}(--++)] = 0.5 + 1.44\times 10^{-51}i$, max rel. err. **$1.47\times 10^{-50}$**.
- **Complete YM:** $C_{\mathrm{sym}}[A_{ST}] / \operatorname{Disc}_{k_1^2,k_2^2,k_3^2}[\psi_4^{\mathrm{YM}}(--++)] = -1/32$ (`-0.03125 + 4.38e-54j`), max rel. err. **$5.16\times 10^{-52}$**. Without $\operatorname{Res}_\infty$ (printed `2602.07117v2` Eq. (B.8)), the ratio drifts by **$4.98\times 10^{-2}$** (on YM $A_{ST}$, $U=0$ is not a pole, so $\operatorname{Res}_{\bar\tau_u}=0$ masks the $\tau_{12}\to\bar\tau_u$ defect below).
- **Gravity (separating both defects of `2602.07117v2` Eq. (B.8)):** Literal `2602.07117v2` Eq. (B.8) specifies $\tau_{12}$ (**not** $\bar\tau_u$) and omits $+\frac{1}{24}\operatorname{Res}_\infty$. Across all 12 chamber points:
  - $C_{\mathrm{sym}}[A_4^{\mathrm{grav,BCFW}}]$ (with $\bar\tau_u$ and $+\frac{1}{24}\operatorname{Res}_\infty$): max rel. err. **$9.62\times 10^{-42}$** vs $\operatorname{Disc}_{k_1^2,k_2^2,k_3^2}[\psi_4^{\mathrm{grav,B}}(--++)/(k_1k_2k_3k_4)]$;
  - `x_clean` (replacing $\tau_{12}\to\bar\tau_u$, omitting $+\frac{1}{24}\operatorname{Res}_\infty$): max rel. err. **$4.81\times 10^{-3}$**;
  - Literal Eq. (B.8) (with $\tau_{12}$, no $\bar\tau_u$, no $\operatorname{Res}_\infty$): max rel. err. **$9.61\times 10^{-1}$** (**96.1%**, and still **$9.61\times 10^{-1}$** even after adding $+\frac{1}{24}\operatorname{Res}_\infty$, because $\max|\operatorname{Res}_{\bar\tau_u}/d_{\mathrm{gr}}| = 7.6914$ whereas $\max|\operatorname{Res}_{\tau_{12}}/d_{\mathrm{gr}}| = 1.48\times 10^{-124}$).
- **Momentum-space image of $A^{\mathrm{diff}}$:** On sample point `seed=101`, $d_{\mathrm{gr}} = -0.02997 - 0.02913i$, $C_{\mathrm{sym}}[A^{\mathrm{diff}}] = +0.03104 + 0.01171i$ ($C_{\mathrm{sym}}[A^{\mathrm{diff}}]/d_{\mathrm{gr}} = -0.7278 + 0.3168i$), whereas $\operatorname{Disc}_{123}[\psi_{\mathrm{sp}}+\psi_{\mathrm{MLT}}]/(64 k_1k_2k_3k_4) = +0.000708 + 0.000449i$ (ratio $-0.01963 + 0.00411i$). At $E = 10^{-6}$ (complex near-flat 4D kinematics),
  $$\frac{C_{\mathrm{sym}}[A_4^{\mathrm{grav}}]}{C_{\mathrm{sym}}[A_4^{\mathrm{grav,BCFW}}]} = 1.5 + 5.60\times 10^{-61}i, \qquad \frac{C_{\mathrm{sym}}[A^{\mathrm{diff}}]}{C_{\mathrm{sym}}[A_4^{\mathrm{grav,BCFW}}]} = -0.5 - 8.87\times 10^{-62}i,$$
  confirming the $3:2:-1$ mismatch persists in momentum space. Under true 3D momentum deformations ($d = 10^{-3}\to 10^{-4}$), log-log pole exponents of $C_{\mathrm{sym}}[A^{\mathrm{diff}}]$ vs $C_{\mathrm{sym}}[A_4^{\mathrm{grav,BCFW}}]$ are:
  - $\bar E_L^{(t)} = k_4 + k_t - k_1 \to 0$: $A^{\mathrm{diff}}$ gives **$+0.0002$** (consistent with regular, reflecting $\operatorname{Res}_{T=0} A^{\mathrm{diff}}=0$), vs BCFW **$-0.9998$**;
  - $k_s \to 0$: $A^{\mathrm{diff}}$ gives **$-5.0055$** vs BCFW **$-5.0006$**;
  - $k_1 \to 0$: $A^{\mathrm{diff}}$ gives **$-2.0017$** vs BCFW **$-2.0008$**.
  Note also `sum_stu_res_D_rel` $= 4.12\times 10^{-69}$ (vs $36.34$ for BCFW), confirming zero $S,T,U$ exchange residues in $A^{\mathrm{diff}}$. Thus $A^{\mathrm{diff}}$ is **neither** a pure contact term **nor** the momentum-space counterterm $\psi_{\mathrm{sp}}+\psi_{\mathrm{MLT}}$ of `2304.07206v3`. (Caveat: $C_{\mathrm{sym}}[A^{\mathrm{diff}}]$ depends on contour choice because `c_clean_diff` $= 0.0310377 + 0.0117057i \neq C_{\mathrm{sym}}[A^{\mathrm{diff}}]$.)

### 1C. Verified Literature Errata

| Paper | Equation | Issue Found & Verified |
|---|---|---|
| `2609.28639v2` | Eq. (43) | $A_4^{\mathrm{grav}}-A_4^{\mathrm{grav,BCFW}} = -A^{\mathrm{diff}}$, not $+A^{\mathrm{diff}}$ |
| `2609.28639v2` | Eq. (44) | Flat-space leading ratio is $9:6:-3 = 3:2:-1$, not $1:1:1$ |
| `2609.28639v2` | Eq. (49) [`eq:diffscopy`] | Missing one factor of $S$: $(N_S^{(s)}-n_s^s)/\mathrm{Eq.(49)} = S$ ($s=2,\dots,6$) |
| `2609.28639v2` | Eq. (60) [`eq:diff-Jacobi`] | $\mathcal{C}_s^{[1]}+\mathcal{C}_t^{[1]}+\mathcal{C}_u^{[1]}$ (with Eq. (66) [`eq:Casimir12`]) is not identically $0$ as an operator ($+12, +5, -3$ on $H/S, H/(ST), 1$) |
| `2304.07206v3` | Eq. (B.4) $f_{2,0}$ | Sign before $(k_s^2/E)(\cdots)$ must be **`+`**, not `-` |
| `2304.07206v3` | Eq. (A.7) & (3.8) | $\Pi_{2,2}=2\Pi_{2,2}^{\mathrm{B}}$; tensor $\Pi_{2,1}=-2\Pi_{2,1}^{\mathrm{B}}$ (since $(\vec{k}_3-\vec{k}_4)\cdot\vec{k}_s = -k_{34}\beta$); Eq. (3.8)'s $-\frac{1}{3}k_s^2 k_{12}k_{34}f_{2,1}\Pi_{2,1}$ requires $+2\Pi_{2,1}^{\mathrm{B}} = -\Pi_{2,1}^{\mathrm{tensor}}$. With this fix, Eq. (3.8) $=$ Eq. (3.9) $= 4\psi_{\phi^4,\mathrm{B}}^{(s)} + \frac{1}{2}f_a - \frac{5}{2}\sum k_a^3$ (to $2.5\times 10^{-59}$ / $4.0\times 10^{-59}$) |
| `2304.07206v3` | Eq. (4.6) | Integrated form vs Eq. (4.4): (a) $\psi_{\mathrm{DC}}^{(s)} \to \psi_{\phi,\gamma}^{(s)}$ (incl. $\psi_{\mathrm{sp}}+\psi_{\mathrm{MLT}}$); (b) $\alpha\beta V_c^s \to 2\alpha\beta V_c^s$; (c) missing factor of `2` on $((\epsilon_1\!\cdot\!\epsilon_2)(\epsilon_3\!\cdot\!\epsilon_4)(\vec{k}_1-\vec{k}_2)\!\cdot\!(\vec{k}_3-\vec{k}_4)+4W_s)V_c^s f_b$. Fixed Eq. (4.6) agrees with Eq. (4.4) to $6.96\times 10^{-61}$–$1.20\times 10^{-58}$ across all 5 helicities on `kin1`, `kin2`. |
| `2304.07206v3` | Eq. (4.7) $W_s$ | Third line $(k_2\!\cdot\!\epsilon_1)\epsilon_1-(k_1\!\cdot\!\epsilon_2)\epsilon_2 \to (k_2\!\cdot\!\epsilon_1)\epsilon_2-(k_1\!\cdot\!\epsilon_2)\epsilon_1$ |
| `2212.07370` | `anc/` & text | Swaps $t \leftrightarrow u$ relative to `2304.07206` & `2602.07117` |
| `2602.07117v2` | Eq. (4.35) | $\Pi_{2,2}$ typo: $(k_s^2-\beta)\to(k_s^2-\beta^2)$ |
| `2602.07117v2` | Eqs. (5.7)–(5.9) | `T2, F2, T3, F3` equal $2\times$ the exact Witten $s$-channel diagram (`2304.07206` Eqs. (4.1)–(4.2)), while `T1` already includes both $s$ and $t$ channels so adding $+(t\text{-channel})$ double-counts `T1` (`F3` itself is exact) |
| `2602.07117v2` | Eq. (B.8) | Two distinct defects: (i) specifies $\tau_{12}$ instead of $\bar\tau_u$ (max rel. err. $9.61\times 10^{-1}$ on GR; masked on YM since $\operatorname{Res}_{\bar\tau_u}=0$); (ii) omits $+\frac{1}{24}\operatorname{Res}_{\tau=\infty}$ (max rel. err. $4.81\times 10^{-3}$ on GR, $4.98\times 10^{-2}$ on YM) |

---

## Pillar 2: Exact $\mathrm{dS}_4$ Wavefunction Coefficients and In-In Trispectra (`ds4_wfcs.py`)

Verified in 60-digit `mpmath` (`wfcs_verification.json`):
- **Polarization sums:** $|\Pi_{2,2}^{\mathrm{ten}} - 2\Pi_{2,2}^{\mathrm{B}}| = 0$, $|\Pi_{2,1}^{\mathrm{ten}} + 2\Pi_{2,1}^{\mathrm{B}}| = 4.07\times 10^{-62}$.
- **Scalar:** $|\psi_{\phi,\gamma}^{(s),\mathrm{AGLM}} - (4\psi_{\phi^4,\mathrm{B}}^{(s)} + \frac{1}{2}f_a - \frac{5}{2}\sum k_a^3)| = 2.49\times 10^{-59}$ (`kin1`), $3.98\times 10^{-59}$ (`kin2`).
- **Graviton (all 5 helicities `++++, +++-, --++, -+-+, -++-` on `kin1, kin2`):**
  - `2212.07370` Eq. (2.21) vs `anc/graviton-quartic-WFC.txt`: $5.50\times 10^{-62}$ to $1.46\times 10^{-60}$.
  - `2304.07206` Eq. (4.4) vs fixed Eq. (4.6): $6.96\times 10^{-61}$ to $1.20\times 10^{-58}$.
  - `2304.07206` Eq. (4.4) vs $64\,\psi_{\gamma^4,\mathrm{B}} - \frac{7}{6}(\sum k_a^3)[(\epsilon_1\!\cdot\!\epsilon_2)^2(\epsilon_3\!\cdot\!\epsilon_4)^2 + \text{2 perms}]$: $8.64\times 10^{-61}$ to $8.91\times 10^{-59}$ (a pure local graviton field redefinition $\gamma_{ij}\mapsto \gamma_{ij} + c\,\gamma_{kl}^2\gamma_{ij}$).
- **Exact YM (Witten diagram `2304.07206` Eqs. (4.1)–(4.2)):**
  - Finite-momentum non-vanishing of `++++` ($|\mathcal{A}(1234)| = 0.019575$) and `+++-` ($0.074662$), alongside `--++` ($0.013350$), `-+-+` ($0.105217$), `-++-` ($0.120020$).
  - KK relation $|A(1234)+A(1342)+A(1423)| \le 1.00\times 10^{-62}$ across all 5 helicities.
  - $s$-channel COT (`--++`): $|\mathrm{LHS}-\mathrm{RHS}| = 3.66\times 10^{-61}$.
  - YM violates MLT: $|\partial_{k_1}\psi_A^{(s)}|_{k_1=0}| = 0.006415$.
- **Graviton COT & trimmed MLT:**
  - $s$-channel COT (`--++`, using $\sum_h e^h_{ij}e^{-h}_{kl}=2\Pi_{ijkl}$): $\mathrm{LHS}/\mathrm{RHS} = 1.0 - 5.35\times 10^{-61}i$, $|\mathrm{LHS}-\mathrm{RHS}| = 1.55\times 10^{-61}$.
  - Trimmed MLT $|\partial_{k_1}\tilde\psi|_{k_1=0}$ (with $h = 10^{-18}$): $\psi_{\phi^4,\mathrm{B}}^{(s)}$: $4.39\times 10^{-37}$; $f_{2,2}$: $1.46\times 10^{-38}$; $(k_1-k_2)f_{2,0}^{\mathrm{B}}$: $4.13\times 10^{-37}$; $f_{\mathrm{cont}}$: $1.03\times 10^{-37}$; $g_{\mathrm{cont}}$: $4.52\times 10^{-37}$.
- **Flat-space limits ($E = 10^{-18}$, spinor norm $\langle 12\rangle[21]/s_4 = -1$):**
  - `++++`: $|E\psi_4^{\mathrm{YM}}| = 5.36\times 10^{-18}$, $|E^3\psi_4^{\mathrm{grav}}| = 1.76\times 10^{-18}$ (both vanish).
  - `+++-`: $|E\psi_4^{\mathrm{YM}}| = 1.32\times 10^{-17}$, $|E^3\psi_4^{\mathrm{grav}}| = 1.59\times 10^{-19}$ (both vanish).
  - `--++` and `-+-+`: $(E\psi_4^{\mathrm{YM}})/\mathrm{PT} = -2.0$, $(E^3\psi_4^{\mathrm{grav}})/(k_1k_2k_3k_4\,\mathrm{MHV}) = 0.125$.
- **In-in trispectra (`kin1`, $H=M_{\mathrm{Pl}}=1$):**
  - Scalar $\langle\phi^4\rangle'/(4\prod P_\phi)$: exc $= -6.5791$, $-\psi_4/2 = -1.3134$, total $= -7.8925$ (reproduced $E_L=E_R\to 0$ pole cancellation in `wfcs_verification.json`: `con` $= -1/24$, `exc` $= +1/24$, $|\text{sum}| = 4.06\times 10^{-38}$).
  - Graviton $|\langle\gamma^4\rangle'|$: `exc/con` ratio is $1.262$ (`++++`), $0.714$ (`+++-`), $1.361$ (`--++`), $1.100$ (`-+-+`); reproduced $E_L=E_R\to 0$ pole cancellation in `wfcs_verification.json`: `con` $= -1/96$, `exc` $= +1/96$, $|\text{sum}| = 1.02\times 10^{-38}$ on the $(\epsilon_1\!\cdot\!\epsilon_2)^2(\epsilon_3\!\cdot\!\epsilon_4)^2$ piece, and `pol_g/rhs_pol` $= 0.25 + 1.52\times 10^{-61}i$.

---

## Pillar 3: No-Go Theorems, Certified $\mathbb{F}_p$ Proofs, and Dissection

### 3A. Exact Analytic Obstructions

1. **Little-group helicity decoupling (spin-2):** For pure gravitons with $h_a \in \{\pm 2\}$, any little-group-covariant bilinear of spin-1 states $h_a^{(1)} + h_a^{(2)} = h_a$ with $h_a^{(r)}\in\{\pm 1\}$ forces $h_a^{(1)} = h_a^{(2)} = h_a/2$. Thus `++++`, `+++-`, `--++`, and `-+-+` are strictly decoupled; no mixed-helicity YM pairing can contribute.
2. **Total-energy $E \to 0$ pole-order mismatch (`nogo_graviton_results.json`):** Measured between $E=10^{-10}$ and $10^{-12}$ (and matching exact analytic pole counts):
   - `++++`, `+++-`: $\psi_4^{\mathrm{grav}} \sim E^{-2.000}$ whereas $(\psi_4^{\mathrm{YM}})^2 \sim E^{0.000}$ $\implies$ **no** algebraic KLT kernel $K_{ij}$ with pole order $E^{-p}$ ($p \le 1$) can reproduce $\psi_4^{\mathrm{grav}}$ (`++++`, `+++-`).
   - `--++`, `-+-+`: $\psi_4^{\mathrm{grav}} \sim E^{-3.000}$ whereas $(\psi_4^{\mathrm{YM}})^2 \sim E^{-2.000}$ $\implies$ **no** algebraic KLT kernel regular at $E=0$ ($p = 0$) can reproduce $\psi_4^{\mathrm{grav}}$ (`--++`, `-+-+`).
3. **Scalar $E_L \to 0$ residue ratio (exact SymPy, `nogo_scalar_diffops_full.json`):**
   $$\frac{\lim_{E_L\to 0} E_L^2\,\psi_{\phi^4,\mathrm{B}}^{(s)}}{\big(\lim_{E_L\to 0} E_L\,\psi_{\phi,A}^{(s)}\big)^2} = \left. k_1 k_2 k_{12}(k_{12}^2 - k_3^2 - 4k_3 k_4 - k_4^2)\right|_{k_s=-k_{12}} = \left.+k_1 k_2 k_s(2k_3 k_4 + E E_R)\right|_{k_s=-k_{12}},$$
   which depends non-trivially on $k_1 k_2$ and $k_3 k_4$, unlike the flat-space KLT kernel $S_4 = k_{12}^2 - k_s^2$.
4. **Collapsed-limit $k_s \to 0$ obstruction for the in-in trispectrum (`nogo_graviton_results.json`):** For $k_s \to 0$ ($\vec{k}_2 = -\vec{k}_1 + \delta\vec{v}$, $\delta = 10^{-6}\to 10^{-7}$), both `++++` and `--++` satisfy:
   $$\langle\gamma^4\rangle'_{\mathrm{exc}} \sim k_s^{-3.000}, \qquad -2\psi_4^{\mathrm{grav}} \sim k_s^{0.000}, \qquad (\psi_4^{\mathrm{YM}})^2 \sim k_s^{0.000}.$$
   The disconnected-exchange term $4 P_\gamma(k_s)\psi_3\psi_3$ introduces a physical $k_s^{-3}$ singularity absent from both $\psi_4^{\mathrm{grav}}$ and $(\psi_4^{\mathrm{YM}})^2$, so any algebraic KLT kernel regular at $k_s = 0$ fails for $\langle\gamma^4\rangle'$.

### 3B. Certified $\mathbb{F}_p$ ($p = 2^{61}-1$) No-Go Proofs

For every `NO-GO (CERTIFIED)` entry below, exact Gaussian elimination mod $p$ on $[M\mid y]$ produced a left-null vector $v$ and independently verified $v^T M \equiv 0 \pmod p$ and $v^T y \not\equiv 0 \pmod p$ on the original unreduced matrix. Stabilizer-orbit averaging ($S_4$ for scalars/`++++`, $S_3$ for `+++-`, order-4 stabilizer for `--++`/`-+-+`, $D_4^{(s)}$ for $s$-channel) compresses the linear system with **zero loss of generality** (and exact split-signature $(2,1)$ rational spinors over $\mathbb{F}_p$ satisfy `psi_grav_B == 2212.07370 anc` and `YM KK == 0` identically mod $p$ on all 4 helicities). Note: `even` means even in $k_s, k_t$ modulo $k_u^2 = \sum k_a^2 - k_s^2 - k_t^2$.

**Scalar warm-up (`nogo_scalar_results.json`, `nogo_scalar_diffops_full.json`):**

| Target & Map Class | $m$ | $n$ | $\mathrm{rank}_p$ | Verdict |
|---|---:|---:|---:|---|
| Full $\psi_{\phi,\gamma} \leftarrow \sum_{i\le j} (P_{ij}/E^p)A_i A_j$ ($p=0,1,2$, even, $\deg P = 5+p$) | 56 / 110 / 134 | 44 / 98 / 122 | 17 / 36 / 45 | **NO-GO (CERT)** |
| $s$-ch $\psi_{\phi^4,\mathrm{B}}^{(s)} \leftarrow (P/E^p k_s^{2q})(\psi_{\phi,A}^{(s)})^2$, $(p,q)\in\{(0,0),(1,0),(2,0),(0,1),(1,1)\}$ | 39 / 74 / 89 / 89 / 159 | 27 / 62 / 77 / 77 / 147 | 17 / 36 / 45 / 45 / 83 | **NO-GO (CERT)** |
| $s$-ch $\psi_{\mathrm{sp}}^{(s)}+\psi_{\mathrm{MLT}}^{(s)} \leftarrow$ same 5 $(p,q)$ classes | same | same | same | **NO-GO (CERT)** |
| $s$-ch $\psi_{\phi^4,\mathrm{B}}^{(s)} \leftarrow (P/E^{0,1})(1, \sum k_a\partial_{k_a}, k_s\partial_{k_s}, k_t\partial_{k_t})(\psi_{\phi,A}^{(s)})^2$ | 120 / 260 | 108 / 248 | 60 / 128 | **NO-GO (CERT)** |
| $s$-ch $\psi_{\phi^4,\mathrm{B}}^{(s)} \leftarrow P\,(1, \sum_{a=1}^4\partial_{k_a}, \partial_{k_s})(\psi_{\phi,A}^{(s)})^2$ ($r_E=0$) | 163 | 151 | 130 | **NO-GO (CERT)** |
| Scalar in-in $\langle\phi^4\rangle' \leftarrow (P/E^{0,1}) A_i A_j$ ($\deg P = 5,6$, even) | 56 / 110 | 44 / 98 | 17 / 36 | **NO-GO (CERT)** |
| Scalar in-in $\langle\phi^4\rangle' \leftarrow (P/E^{0,1}) I_i^{\phi,A} I_j^{\phi,A}$ ($\deg P = 5,6$, even) | 56 / 110 | 44 / 98 | 17 / 36 | **NO-GO (CERT)** |

**4-graviton (`nogo_graviton_results.json`, $A_i = \psi_4^{\mathrm{YM}}(\text{order}_i)$, boundary-energy derivatives hold $\vec{k}_a,\epsilon_a,k_s,k_t,k_u$ fixed):**

| Target & Map Class | $m$ | $n$ | $\mathrm{rank}_p$ | Verdict |
|---|---:|---:|---:|---|
| `++++` $\psi_4^{\mathrm{grav}} \leftarrow (P_{ij}/E^p)A_i A_j$ ($p=0,1,2$, even, $\deg P = 5+p$) | 56 / 110 / 134 | 44 / 98 / 122 | 17 / 36 / 45 | **NO-GO (CERT)** |
| `+++-` $\psi_4^{\mathrm{grav}} \leftarrow (P_{ij}/E^0)A_i A_j$ (even, $\deg P = 5$) | 181 | 169 | 61 | **NO-GO (CERT)** |
| `--++` $\psi_4^{\mathrm{grav}} \leftarrow (P_{ij}/E^p)A_i A_j$ ($p=0,1$, even, $\deg P = 5+p$) | 120 / 220 | 108 / 208 | 88 / 166 | **NO-GO (CERT)** |
| `-+-+` $\psi_4^{\mathrm{grav}} \leftarrow (P_{ij}/E^0)A_i A_j$ (even, $\deg P = 5$) | 154 | 142 | 88 | **NO-GO (CERT)** |
| `++++` $\psi_4^{\mathrm{grav}} \leftarrow d^0(\text{even})+d^1(k_a\text{-only poly})$ on $A_i A_j$ ($p=0$) | 190 | 178 | 53 | **NO-GO (CERT)** |
| `++++` $\psi_4^{\mathrm{grav}} \leftarrow d^0(\text{even})+d^1(\text{even on }A_0^2)$ on $A_i A_j$ ($p=0$) | 160 | 148 | 95 | **NO-GO (CERT)** |
| `++++`, `--++` $\psi_4^{\mathrm{grav}} \leftarrow P_{ij}(1, \sum_a k_a\partial_{k_a})A_i A_j$ ($p=0$, even) | 100 / 228 | 88 / 216 | 34 / 176 | **NO-GO (CERT)** |
| In-in $\langle\gamma^4\rangle'$ `++++` $\leftarrow (P_{ij}/E^{0,1})A_i A_j$ (even) | 56 / 110 | 44 / 98 | 17 / 36 | **NO-GO (CERT)** |
| In-in $\langle\gamma^4\rangle'$ `+++-`, `--++`, `-+-+` $\leftarrow (P_{ij}/E^0)A_i A_j$ (even) | 181 / 120 / 154 | 169 / 108 / 142 | 61 / 88 / 88 | **NO-GO (CERT)** |

*(Note: `+++-` $p=1$ is additionally ruled out analytically by the $E^{-2}$ vs $E^0$ pole-order mismatch above; larger systems skipped for the 1-core runtime cap were `+++-` $p=1,2$ [$n=292,475$], `--++` $p=2$ [$n=308$], `-+-+` $p=1,2$ [$n=270,398$], and `+++-`/`-+-+` Euler-$d^1$ [$n=338,284$].)*

### 3C. Dissection of `2304.07206v3` Eq. (4.4) (`nogo_graviton_results.json`)

Splitting the 3-channel sum of `2304.07206v3` Eq. (4.4) into (i) naive integrand square $N_s^2$, (ii) trace subtraction $-\frac{1}{2}\tilde V_{12}^{ij}H_{ij}\tilde V_{34}^{kl}H_{kl}$, (iii) contact restoration $+\frac{1}{2}(\epsilon_1\!\cdot\!\epsilon_2)^2(\epsilon_3\!\cdot\!\epsilon_4)^2(\omega^2+k_s^2)^2$, and (iv) $(\epsilon_1\!\cdot\!\epsilon_2)^2(\epsilon_3\!\cdot\!\epsilon_4)^2(\psi_{\mathrm{sp}}^{(s)}+\psi_{\mathrm{MLT}}^{(s)})$ gives $|{\rm part}/{\rm total}|$ on `kin1`:

| Helicity | $N_s^2$ | Trace | Contact | $\psi_{\mathrm{sp}}+\psi_{\mathrm{MLT}}$ |
|---|---:|---:|---:|---:|
| `++++` | 1.0524 | 0.0221 | 0.0287 | 0.0755 |
| `+++-` | 1.0387 | 0.0165 | 0.0242 | 0.0622 |
| `--++` | 0.2082 | 0.1036 | 0.1360 | **1.1578** |
| `-+-+` | 0.2324 | 0.1220 | 0.1734 | **0.9844** |

In the MHV helicity sectors (`--++`, `-+-+`), the auxiliary counterterms $\psi_{\mathrm{sp}}+\psi_{\mathrm{MLT}}$ are $O(1)$—exceeding the naive $N_s^2$ term by a factor of $\sim 4$–$5$.

### 3D. Constructive Contrast: Integral-Free Differential Operators for $f_{2,2}^{(s)}$

Whereas `2212.07370` Eq. (2.19) lifts $F_{\mathrm{lin}} = 1/(E E_L E_R)$ to $f_{2,2}^{(s)}$ using four energy integrals $(\int dk_{12}\,dk_{34})^2$, defining the three directional derivatives in $(x=k_{12}, y=k_{34}, z=k_s)$:
$$\mathcal{D}_E = -\tfrac{1}{2}(\partial_x+\partial_y-\partial_z), \qquad \mathcal{D}_L = -\tfrac{1}{2}(\partial_x-\partial_y+\partial_z), \qquad \mathcal{D}_R = -\tfrac{1}{2}(-\partial_x+\partial_y+\partial_z),$$
we prove **identically in SymPy** (`test_scalar_diffops_full.py`, zero residual) that the **full** $f_{2,2}^{(s)}(k_1,k_2,k_3,k_4,k_s)$ is produced with **no integrals at all** by a pure 2nd-order operator on $F_{\mathrm{lin}}$ and by a pure 1st-order operator on $F_{\mathrm{sq}} = 1/(E^2 E_L^2 E_R^2)$:
$$f_{2,2}^{(s)} = \Big[(E_L E_R - k_s^2) + k_1 k_2 (E_L k_{34}+E k_s)\mathcal{D}_E\mathcal{D}_L + k_3 k_4 (E_R k_{12}+E k_s)\mathcal{D}_E\mathcal{D}_R + k_1 k_2 k_3 k_4(\mathcal{D}_E^2 - \mathcal{D}_L\mathcal{D}_R + \mathcal{D}_E\mathcal{D}_L + \mathcal{D}_E\mathcal{D}_R)\Big] F_{\mathrm{lin}},$$
$$f_{2,2}^{(s)} = \Big[(E_L E_R - k_s^2)E E_L E_R + k_1 k_2(E_L k_{34}+E k_s)E_R + k_3 k_4(E_R k_{12}+E k_s)E_L + k_1 k_2 k_3 k_4(E_L E_R + E k_s)\mathcal{D}_E\Big] F_{\mathrm{sq}}.$$
The $\mathbb{F}_p$ scan confirms strict minimality of these orders for polynomial coefficients in $(k_{12}, k_1k_2, k_{34}, k_3k_4, k_s^2)/E^r$: $d^0[F_{\mathrm{sq}}]$ ($r=0,1$) and $d^0,d^1[F_{\mathrm{lin}}]$ ($r=0$) are **NO-GO (CERT)**, while $d^1[F_{\mathrm{sq}}]$ and $d^2[F_{\mathrm{lin}}]$ succeed. Crucially, these operators act on the **stripped** YM exchange seed $1/(E E_L E_R)$ (and its square)—**not** on the full polarized WFC $\psi_4^{\mathrm{YM}}$ or $(\psi_{\phi,A}^{(s)})^2$, where Section 3B certifies the $d^0, d^1$ obstructions.

---

## Closest Prior Result

- **Armstrong, Goodhew, Lipstein, Mei**, `arXiv:2304.07206v3` (*Graviton Trispectrum from Gluons*): conformal-time integrand double copy requiring a trace subtraction, a contact restoration term, and $\psi_{\mathrm{sp}}+\psi_{\mathrm{MLT}}$ counterterms (not a map from boundary $\psi_4^{\mathrm{YM}}$ alone).
- **Jiajie Mei**, `arXiv:2305.13894` (*Amplitude Bootstrap in (A)dS and the 4-pt Graviton from Double Copy*): Mellin-momentum double copy $\mathcal{M}_4^{EG} = \sum n_i^2/\mathcal{D}_{k_i}^d - \tilde{\mathcal{M}}_{\mathrm{AdS}}$ (Eqs. (4.10)–(4.11)), which operates in Mellin-momentum space (not boundary $\psi_4^{\mathrm{YM}}$) and still requires subtracting the dilaton/trace contribution $\tilde{\mathcal{M}}_{\mathrm{AdS}}$.
- **Bala, Jain, Singh**, `arXiv:2609.28639v2` (*Exact Color–Kinematics Duality in the Cosmological Correlators*): exact algebraic Jacobi identity in the orthogonal Grassmannian $\mathrm{OGr}(4,8)$, yielding $A_4^{\mathrm{grav}}$ differing from $A_4^{\mathrm{grav,BCFW}}$ (`2602.07117v2` Eq. (B.6)) by $-A^{\mathrm{diff}}$.
- **Carrillo González**, `arXiv:2608.23686v3` (*Phys. Rept.* review, *Color-Kinematics Duality and the Double Copy in Curved Spacetimes*, Sec. 3.2.2–3.2.3): confirms no auxiliary-term-free correlator-level finite-momentum $\mathrm{dS}_4$ graviton double copy is established.
- **He, Mei, Mo**, `arXiv:2610.34261` (25 Oct 2026, *All-plus Yang–Mills and gravity wavefunctions in de Sitter space*): sewing-tree representations for tree-level all-plus $\mathrm{dS}_4$ YM and Einstein gravity (the latter still requires a local gravitational Chern–Simons boundary term from the self-dual Einstein action).
- **Chowdhury, Nagy**, `arXiv:2610.32956v2` (23 Oct / v2 21 Dec 2026, *All Order Self-Dual Correlators From Symmetries*): resummed infinite symmetry tower and determinant perturbiner formula for scalar self-dual YM and self-dual gravity wavefunctions. Neither paper solves the full finite-momentum $\mathrm{dS}_4$ 4-graviton double copy from $\psi_4^{\mathrm{YM}}$ alone.

## Literature Searches Performed

Primary LaTeX sources read/verified locally (cached in `.tmp/arxiv_src/`): `arXiv:2304.07206v3`, `arXiv:2609.28639v2`, `arXiv:2212.07370` (incl. `anc/graviton-quartic-WFC.txt`, copied into `submission/PC-010734/ref_data/`), `arXiv:2602.07117v2`, `arXiv:2305.13894`, `arXiv:2606.25032`. Abstracts/reviews checked: `arXiv:2608.23686v3`, `arXiv:2604.08512`, `arXiv:2608.27594`, `arXiv:2610.34261`, `arXiv:2610.32956v2`. Additional web/arXiv searches through Dec 25, 2026 for `"de Sitter" "graviton" "double copy"` and 2026 papers by Armstrong/Lipstein/Mei/Jain confirmed PC-010734 remains open.

## Weakest Step

1. **Mod-$p$ rank-drop and number-field specialization caveat:** Every `NO-GO (CERT)` certificate proves rigorously that $v^T M \equiv 0 \pmod p$ and $v^T y \not\equiv 0 \pmod p$ ($p = 2^{61}-1 \approx 2.31\times 10^{18}$), where the split-signature $(2,1)$ kinematics bank takes square roots `m4, ks, kt, ku` mod $p$ (specializing a number-field extension over $\mathbb{Q}$, rather than $\mathbb{Q}$ directly). When $M$ has full column rank over $\mathbb{F}_p$ (e.g. $d^0[F_{\mathrm{sq}}]$ and $d^0[F_{\mathrm{lin}}]$), inconsistency holds unconditionally over $\mathbb{Q}$ and $\mathbb{C}$ (barring denominators divisible by $p$); when $\mathrm{rank}_p(M) < n$, inconsistency rules out all solutions with denominators coprime to $p$, and a hypothetical solution over $\mathbb{Q}$ with denominator divisible by $p$ would require an accidental mod-$p$ minor drop (probability $\sim 1/p \approx 4\times 10^{-19}$ per minor).
2. **Differential BCJ (`2609.28639v2` Sec. 4.2):** Verified at a single exact rational point $(2,3,5,7,11,13)$, not reduced symbolically over all six variables $c_{ij}$.
3. **Contour dependence of $A^{\mathrm{diff}}$ and finite-order pole-scaling slopes:** $C_{\mathrm{sym}}[A^{\mathrm{diff}}]$ depends on the choice of contour among null-equivalent residues; the $\bar E_L^{(t)}\to 0$ regularity exponent ($+0.0002$) is measured numerically at $d=10^{-3}\to 10^{-4}$ rather than proved symbolically from the $\tau$-integral.
4. **Denominator/order truncation:** In `test_graviton_nogo.py`, `p=1,2` for `+++-`, `-+-+` and `p=2` for `--++`, as well as odd powers of $k_s, k_t$ and $d \ge 2$ differential operators on full polarized $\psi_4^{\mathrm{YM}}$, were not run.

## Still Open

- Whether **any** auxiliary-term-free finite-momentum $\mathrm{dS}_4$ map from full $\psi_4^{\mathrm{YM}}$ (alone) to $\psi_4^{\mathrm{grav}}$ exists in broader classes: higher-order differential operators ($d \ge 2$ on polarized $A_i A_j$, or operators differentiating $\vec{k}_a,\epsilon_a$), higher-degree rational KLT kernels with arbitrary $1/(E^p k_s^{2q} k_t^{2r} k_u^{2w})$ or $1/E_{L,R}$ denominators, non-local/integro-differential functionals, or dispersive reconstructions from Grassmannian double-copy objects (including clarifying how to resolve the $3:2:-1$ flat-space mismatch and $A^{\mathrm{diff}}$ in `2609.28639v2`).
- Higher multiplicity ($n \ge 5$), loop-level $\mathrm{dS}_4$ correlators, and massive/boost-breaking inflationary backgrounds.
