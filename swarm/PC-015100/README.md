# PC-015100 — Quantum Reed–Solomon Subsystem Product Codes: Distance Collapse, Supercode Barriers, Delimited $u=2$ Quantum Decoders, and Classical $u=3$ Sum-Code Decoding

**Claim:** Partial result (explicitly delimiting the $u=2$ quantum decoder regimes and clarifying that Theorem 4 is a bounded-distance decoder for the classical sum code $C_1 \boxplus C_2 \boxplus C_3$ only—not a $u=3$ quantum decoder).

## Summary of Results

1. **Theorem 1 (All-characteristic $u=3$ distance collapse of plain RS subsystem products):** For every prime $p \ge 2$ and every $m \ge 4$ ($p=2$) or $m \ge 2$ ($p \ge 3$), explicit constant-rate, [GG25] Thm. 4.3-admissible 3-factor plain quantum RS subsystem products over $\mathbb{F}_{p^m}$ satisfy $d_X, d_Z \le q^2 = N^{2/3} = o(N)$ via $x_{\mathrm{add}} = \mathrm{ev}(1 - (X_1+X_2+X_3)^{q-1})$, ruling out any constant-$\delta$ decoder.
2. **Theorem 2 (Classical product-expansion and $u=3$ [BGV26] supercode barriers):** Extends [DH26] Prop. 4.18 to char 2 for all $u \ge 3$ (rate-sum $u/2^{u-1} \to 0$) and all primes $p \equiv 2 \pmod 3$ at $u=3$ ($M_q^* = ((2p-1)p^{m-1}-3)/6$, rate-sum $\to 1 - 1/(2p) < 1$), and exhibits an explicit weight-$q_0^2$ barrier $w \in (Q_{1X}^\perp \boxplus Q_{2X}^\perp \boxplus Q_{3Z}) \setminus (Q_Z + Q_X^\perp)$ for [BGV26] Def. 4.1 at $u=3$ in characteristic 2.
3. **Theorems 3A–3B ($\mathrm{poly}(n, \log q)$-time $u=2$ decoders for [BGV26] in explicitly delimited parameter regimes — does *not* settle all of $u=2$):**
   - **Theorem 3A (Asymmetric regime for arbitrary [BGV26] Def. 4.1 codes):** Decodes $Q_Z'/Q_X^\perp$ when $(\ell_1-k_1)+\ell_2 \le (1-\epsilon)n$ and $\ell_1 \le (1-\epsilon)n$ (or $1 \leftrightarrow 2$), and dually $Q_X'/Q_Z^\perp$ via explicit [BGV26] Lemma 4.3 twists when $\ell_1+\ell_2-k_2 \ge (1+\epsilon)n$ and $\ell_1-k_1 \ge \epsilon n$ (or $1 \leftrightarrow 2$). Simultaneous X- and Z-decoding strictly requires asymmetric factor dimensions $|k_1 - k_2| \ge 2\epsilon n$ (e.g. $k=(0.6n,0.3n), \ell=(0.8n,0.65n)$: rate $0.18$, $d_X, d_Z \ge 0.07 N$), excluding all symmetric $k_1 = k_2$ codes; Remark 4.1 proves an explicit weight-$n = \sqrt{N}$ diagonal supercode barrier $\tilde{w}_{\mathrm{diag}} \in (Q_{1X}^\perp \boxplus Q_{2Z}) \setminus (Q_Z + Q_X^\perp)$ whenever $(\ell_1-k_1)+\ell_2 \ge n$ and $d_Z > n$.
   - **Theorem 3B (Direct-$\widetilde{Q}_Z'$ decoder for [BGV26] Thm. 4.2 tower-field codes):** Bypasses the $Q_{1X}^\perp \boxplus Q_{2Z}$ relaxation using $d_Z(\widetilde{Q}) \ge (n-\ell_1-s+1)(n-\ell_2-s+1)$ directly inside $\widetilde{Q}_Z' = \widetilde{Q}_Z + \widetilde{Q}_X^\perp$, decoding simultaneously in X and Z on the central gauge-rate band $(1+\epsilon)n \le \ell_1 + \ell_2 \le (1-\epsilon)n + k_1 + k_2$, $k_i + \gamma n \le \ell_i \le (1-\gamma)n$. This covers symmetric $k_1 = k_2 = n/2, \ell_1 = \ell_2 = 3n/4$ (rate $0.25$, $d_X, d_Z > 0.0625 N$) while still excluding arbitrary Def. 4.1 symmetric codes and the outer/CCX parts of [BGV26] Lemma 6.7's $\ell$-range $[n/4, 3n/4+k]$ ($k \le n/8$).
4. **Theorem 4 (Classical sum-code $C_1 \boxplus C_2 \boxplus C_3$ bounded-distance $\alpha$-decoder only — *not* a $u=3$ quantum decoder):** Unconditional $\mathrm{poly}(n, \log q)$-time $\alpha$-decoder for the **classical sum code $C_1 \boxplus C_2 \boxplus C_3$ only** up to $\Omega_\epsilon(N^{2/3})$ errors without 3-fold product expansion, returning a codeword $c_{\mathrm{out}} \in C_1 \boxplus C_2 \boxplus C_3$ within $O_\epsilon(d(c, C_1 \boxplus C_2 \boxplus C_3))$ of the received word. It does **not** recover the error or the logical coset of any $u=3$ quantum subsystem code (as illustrated in `verify_output.txt`, where single-line errors give $|c_{\mathrm{out}} - a| = 10$ and on a $u=3$ quantum subsystem code over $\mathbb{F}_{11}$ an 8-point $z$-line error yields $c_{\mathrm{out}} \notin Q_Z'$ violating $80/809$ Z-stabilizers), so it is **not** a quantum decoder for $u=3$ and should not be counted as partial progress on the $u=3$ quantum decoding question.
5. **Theorem 5 (Vector-Valued Base-Locus Lemma & conditional $u=3$ reduction):** Unconditional Lemma 5.1 removing algebraic-closure base-locus blowups plus conditional Theorem 5.2 reducing constant-fraction $u=3$ decoding (assuming 3-fold $\rho$-product expansion) to `DecInit`.

## Still Open

- **Symmetric $u=2$ [BGV26] decoding for arbitrary Def. 4.1 codes** (without the Thm. 4.2 distance bound on $\widetilde{Q}$) and **simultaneous X- and Z-decoding across the full [BGV26] Lemma 6.7 $\ell$-range** ($k_1 = k_2 = k \le n/8$, $\ell_i \in [n/4, 3n/4+k]$, specifically the CCX codes $\ell = \lceil n/4 \rceil, \lceil n/2 \rceil$ on the X-side and their duals $\ell = 3n/4+k$ on the Z-side), as well as single-shot noisy-syndrome decoding at $u=2$.
- **Any unconditional $\mathrm{poly}(N, \log q)$-time quantum decoder at $u=3$** (including [BGV26]'s symmetric $k=n/2, \ell=3n/4$ regime; Theorem 4 decodes only the classical sum code $C_1 \boxplus C_2 \boxplus C_3$ and is not a $u=3$ quantum decoder) and a $\mathrm{poly}(N, \log q)$-time decoder (noiseless and single-shot noisy-syndrome) for [BGV26]'s $u = \log n$ tower-field codes up to $N^{1-o(1)}$ errors.
- Whether prime-field ($m=1$) $u=3$ plain RS subsystem products over $\mathbb{F}_p$ have linear distance and efficient decoders.
- Completing 3-fold `DecInit` at weight $\Omega_{\rho,\epsilon}(n^3)$ (heavy planes at low dyadic threshold rounds).

## Files & Reproduction

- `solution.md`: full proofs and verification summary.
- `result.json`: structured summary of claims, open problems, and verification.
- `verify_pc015100.py`: self-contained Python 3 verification suite (no external dependencies).
- `verify_output.txt`: recorded output of `verify_pc015100.py` (330.16 s on 1 CPU core, exit 0).

Reproduce all numerical checks on one CPU core:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -u verify_pc015100.py
```
