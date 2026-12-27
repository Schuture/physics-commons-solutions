# PC-003605: When do global power constraints alone give near-tight bounds for large photonic structures?

**Status:** Partial result (see [solution.md](solution.md) and [result.json](result.json)).

## Summary of result

For one passive isotropic material at a single frequency and a quadratic maximization $f(p) = c_0 + \operatorname{Re}(o^\dagger p) - p^\dagger O p$ with $O \succeq 0$, let $p_0$ attain the real-power inequality envelope $B_{\rm rp} = \max \{ f(p) : \operatorname{Im}(s^\dagger p) \ge p^\dagger A p \}$, where $A = b I + W$, $b = \operatorname{Im}(\chi)/|\chi|^2 > 0$, $W = \operatorname{Asym}(G_0)$, $H = \operatorname{Sym}(U) = \operatorname{Re}(\chi^{-1}) I - \operatorname{Sym}(G_0)$, $P_0 = \operatorname{Im}(s^\dagger p_0)$, $S = (P_0 - p_0^\dagger A p_0)/b \ge 0$, $H_0 = p_0^\dagger H p_0$, and $\Delta = \operatorname{Re}(s^\dagger p_0) - H_0$. The exact reactive-cancellation construction (Theorem 1(b) of `solution.md`) uses the reduced subspace $\mathcal V = \ker W \cap \ker O \cap \operatorname{span}\{s, o, p_0\}^\perp$ (specifically inside $\ker W$ and $\ker O$, not merely a weakly radiating subspace). If the compression of $H$ to $\mathcal V$ has eigenvalues of both signs, $\nu_+ > 0$ and $-\nu_- < 0$, then:

1. **With real-power slack ($S \ge 0$):** if $-\nu_- S \le \Delta \le \nu_+ S$, global reactive balance drops out and $B_{\rm glob} = B_{\rm rp}$ exactly.
2. **Without slack ($S = 0$):** if $\Delta = 0$ then $B_{\rm glob} = B_{\rm rp}$; otherwise, with $\sigma = \operatorname{sgn}(\Delta)$ and compression eigenvalue $\sigma\nu$ ($\nu > 0$; in particular $\nu = \nu_+$ for $\Delta > 0$ and $\nu = \nu_-$ for $\Delta < 0$), when $P_0 > 0$ and $\nu P_0/b - \sigma H_0 > |\Delta|$, concavity gives $B_{\rm glob} \ge \eta B_{\rm rp} + (1 - \eta) c_0$ with $1 - \eta = |\Delta|/(\nu P_0/b - \sigma H_0)$. Hence $B_{\rm glob}$ approaches $B_{\rm rp}$ (relative to $B_{\rm rp} - c_0$) under the additional condition $|\Delta|/(\nu P_0/b - \sigma H_0) \to 0$, not merely as $|\chi|^2/\operatorname{Im}(\chi) = 1/b$ grows. For example, $W = 0$, $H = \operatorname{diag}(1, -1, 1)$, $s = e_1$, $o = i e_1$, $O = 0$, $c_0 = 0$ satisfies the sign and orthogonality hypotheses on $\mathcal V = \operatorname{span}\{e_2, e_3\}$, yet has $|\Delta|/(\nu P_0/b - \sigma H_0) = 1/2$ and exact $B_{\rm glob}/B_{\rm rp} = (1 + \sqrt{1+b^2})/4$ for $0 < b \le \sqrt{3}$, tending to $1/2$ as $b \downarrow 0$.

Key numerical results in `solution.md`:

- **1D slab plane-wave absorption ($\chi = \chi' + 10^{-4}i$, 24 cells):** at $1.04$ times the 64-cell crossing $L_{\rm dark}$, matched primal–dual lifted relaxations give $B_{\rm glob}/B_{\rm pix} = 768.76, 1,642.73, 3,986.35$ for $\chi' = 2, 4, 9$ (versus earlier dual estimates $765.6, 1,639.9, 3,976.8$). At $0.96 L_{\rm dark}$ the matched ratios are $27.59, 26.74, 161.44$, remaining finite as $\chi'' \downarrow 0$ at fixed size and discretization (Theorem 1(c)).
- **Fixed-loss 1D catch-up design ($\chi = 4 + 10^{-4}i$):** a continuous-layer Bragg stack within $8\lambda$ absorbs $0.9754$, giving $B_{\rm glob}/P < 1.026$ for every allowed length $L \ge 8\lambda$ via vacuum padding (Theorem 2).
- **Broadside TM strip ($t = 0.08\lambda$, $\chi = 4 + 10^{-4}i$):** extending lengths to $10\lambda$ gives $B_{\rm glob}$ rising from $0.000136$ at $1.5\lambda$ to $0.540$ at $6\lambda$, with the filtered reactive diagnostic $\mu_-$ changing sign by $7$–$9\lambda$ depending on grid and cutoff.
- **Dielectric vector dipoles:** the $(\chi'')^{-2}$ gap holds in a decoupled two-sector spectral model (Theorem 3; $B_{\rm glob}/B_{\rm sep} = 5.48\times 10^9$ at $\chi = 5 + 10^{-4}i$, where $B_{\rm glob}/B_{\rm rp} \to 0.2228$). Extension to real-space 2D TE and 3D near fields and persistence at large $L$ remain conjectural; for the fixed-size total Purcell factor, vacuum power limits the ratio to $O(1/\chi'')$, and matched $6\times 6$ TE square ratios are $26.71, 211.28, 1,741.27$ at $\chi'' = 10^{-2}, 10^{-3}, 10^{-4}$. No 3D near-field local bound was computed.
- **2D TM disk splitter ($R = 0.25\lambda$, $\chi = 11 + 10^{-3}i$, $N_{\rm rad} = \lfloor k_0 R\rfloor = 1$):** 12-shell squared-error ratios $E_{\rm sh}/E_g$ are $1.012, 1.102, 481.58$ for $M_t = 2, 3, 4$; exceeding $N_{\rm rad}$ alone does not imply a general local error floor (Theorem 4).

## Files and reproduction

- `solution.md`: full proofs, tables, limitations, and reproduction details.
- `result.json`: structured summary of the claim and verified scope.
- `verify_revision.py`: fast independent numerical replay of all stored witnesses, lifted primal–dual pairs, and Theorem 1(b) with-slack and zero-slack checks (NumPy + SciPy only).
- `review_checks.py`, `slab_duals.py`, `absorption_lifts.py`, `te_checks.py`, `make_figures.py`: regenerate the review data under `data/` and both figures (`fig1_dark_mode_and_asymptotics.png`, `fig2_te_splitter_and_3d.png`).

Quick verification:

```bash
python3 verify_revision.py
```

Full regeneration of the review calculations and figures (with package versions in `requirements.txt`):

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 review_checks.py
python3 slab_duals.py
python3 absorption_lifts.py
python3 te_checks.py
python3 verify_revision.py
python3 make_figures.py
```
