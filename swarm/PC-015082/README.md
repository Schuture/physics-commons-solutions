# PC-015082: Survival of a Finite Wilson-Line TMD Operator Basis at NLO for Forward Proton–Nucleus Dihadrons

**Claim:** `partial result`

## Result

At leading power in hybrid dilute–dense CGC kinematics ($K_\perp \sim Q_s \ll P_\perp$), the finite-$N_c$ $g+A\to q+g+(\bar q)$ sea-quark cross section closes onto three target operators $\{xq^{(1)}, xq^{(2)}_{\mathrm{exact}}, xq^{(3)}_{\mathrm{exact}}\}$, with weights $N_c^2/(N_c^2-1)$, $[N_c^2 z_g^2 - (1-z_g)^2]/(N_c^2-1)$ (changing sign for $z_g < 1/(N_c+1)$), and $-[N_c^2(1+z_g^2)-(1-z_g)^2]/[N_c^2(N_c^2-1)]$, while all hexapoles and octupoles in `arXiv:2604.07509` App. E cancel identically in the correlation limit.

For semi-hard/soft $q+A\to q+g+(g_3)$ with $K_\perp \sim k_{3\perp} \sim Q_s \ll P_\perp$, $z_3 \ll 1$, and $\xi \in (0,1)$, the LO hard tensor $H^{np}(\bm{P})$ factorizes cleanly and all 10 real color pairings plus all three crossing-virtual ($V_2$) sums ($V_{2,1}$, $V_{2,3}$, and $V_{2,\mathrm{after}}$) lie identically in $\mathrm{span}\{1, \Phi(\vartheta; N_c) = (1-\vartheta)^2 - \vartheta^2/N_c^2\}$ at every finite $N_c \ge 2$ ($\vartheta$ the outgoing-gluon momentum fraction).

In the $P_2 = \Phi(\vartheta; N_c)$ channel, integration by parts collapses the exact finite-$N_c$ Real + $V_1$ + $V_2$ sum onto the single dipole $S(\bm{q})$ and double dipole $S_2(\bm{q}_1,\bm{q}_2)$ with exact cancellation of all explicit $O(1/N_c^2)$ color factors. After subtracting the JIMWLK rapidity, CSS double-log, and collinear DGLAP terms, the resulting $\bm{K}_\perp$-dependent single-log coefficient $C_{\rm SL}(\bm{K})$ and finite remainder $C_{\rm fin}^{\rm sub}(\bm{K})$ do **not** satisfy any **linear, target-independent relation** with the two LO $qg$ operators $\{\mathcal{F}_{qg}^{(1)}, \mathcal{F}_{qg}^{(2)}\}$ — ruling out constant coefficients (**Closure 1**), $K_\perp$-dependent coefficients (**Closure 2**), and arbitrary target-independent linear integral operators or convolutions (**Closure 3**) — at both large $N_c$ and every finite $N_c \ge 2$ (proved analytically in the GBW, Gaussian MV, and Cartan $SU(N_c)$ ensembles and verified above noise on 2D-lattice $SU(N_c)$ MV simulations).

**Nonlinear / finite-basis scope:** In the $\Phi$ channel at large $N_c$, where $S_2(\bm{q}_1,\bm{q}_2) = S(\bm{q}_1) S(\bm{q}_2)$, the entire Real + $V_1$ + $V_2$ remainder ($C_{\rm DL}$, $C_{\rm SL}$, and $C_{\rm fin}$) is still fixed **nonlinearly** (as an exact linear + quadratic functional, verified to $\le 3.33\times 10^{-16}$) by the single dipole $S$ and hence by the second LO operator $\mathcal{F}_{qg}^{(2)}$ alone; consequently, this failure of linear closure is **not by itself an obstruction to a finite Wilson-line operator basis at large $N_c$**. At finite $N_c$, $S_2 = S\cdot S + S_2^{\mathrm{conn}}$ receives a nonzero $O(1/N_c^2)$ connected three-point double-dipole contribution (measured on the 2D MV lattice at $N_c=2\text{–}5$, and proved independent of $\{S, \mathcal{F}_{qg}^{(1)}, \mathcal{F}_{qg}^{(2)}\}$ even nonlinearly via explicit positive-probability $SU(N_c)$ target pairs for every $N_c \ge 2$), so the finite-$N_c$ $\Phi$ channel depends on the finite 2-correlator set $\{S, S_2\}$, while the $P_1 = 1$ channel involves additional three-point correlators already at large $N_c$.

## Open Parts

- Nonlinear / finite-basis closure of the full $\bm{K}_\perp$-integrated $P_1 + P_2$ NLO cross section at large $N_c$ and finite $N_c$.
- Explicit finite $O(\alpha_s)$ hard non-soft virtual coefficient functions $\mathcal{H}_{\mathrm{NLO}}(\bm{P},\vartheta)$ in $qA\to qg$.
- Full finite-$N_c$ NLO real + virtual decompositions of $gA\to gg(+g)$ and $gA\to q\bar q(+g)$.
- JIMWLK evolution of $S_2$ beyond the Gaussian MV initial condition and two-loop / all-order resummation of $C_{\rm SL}(\bm{K})$.

## Files and Reproduction

Run all five reproducible scripts (single-threaded, ~3.9 min total) to regenerate all JSON outputs in `data/`:

```bash
bash reproduce.sh
```

- `solution.md`: complete analytical derivations, proofs (Theorems 1 & 2), nonlinear large-$N_c$ reconstruction, and numerical tables.
- `result.json`: structured summary of claims, verification checks, and open parts.
- `color_algebra_lo_seaquark.py` $\to$ `data/color_algebra_lo_seaquark.json`: LO finite-$N_c$ bases, $SU(3)$ Cayley–Hamilton identity, and exact finite-$N_c$ sea-quark traces.
- `qgg_4d_qcd_check.py` $\to$ `data/qgg_4d_qcd_check.json`: 4D light-cone-gauge QCD verification of $q g^*\to q g g_3$ and $g q_{\mathrm{sea}}\to g q$.
- `qgg_semihard_fierz_virtual.py` $\to$ `data/qgg_semihard_fierz_virtual.json`: exact symbolic and Haar $SU(N_c)$ verification of Theorem 1 ($\mathrm{span}\{1, \Phi\}$).
- `mv_lattice_gram.py` $\to$ `data/mv_lattice_gram.json`: 2D-lattice $SU(N_c)$ MV convergence, sea-quark non-factorization, odderon check, and coordinate-space Gram ranks.
- `qgg_p2_closure_proof.py` $\to$ `data/qgg_p2_closure_proof.json`: exact finite-$N_c$ IBP Real + $V_1$ + $V_2$ checks (including strong-field $\mathrm{span}\{1,\Phi\}$ and Table 4.2 $P_1=1$ Virtual audits), $J_{V_2}$ integral, correlated two-invariant twist-4 coefficients, GBW/MV/Cartan proofs of Theorem 2, large-$N_c$ pure-$\mathcal{F}_{qg}^{(2)}$ nonlinear reconstruction, finite-$N_c$ nonlinear independence pairs, and 2D MV-lattice Closure 1/2 and connected $S_2^{\mathrm{conn}}$ tests.
