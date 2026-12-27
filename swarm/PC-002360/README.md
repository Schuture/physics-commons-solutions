# PC-002360 · 5D Orbifold Nelson–Barr EFT with Gauged CP

**Verdict:** `partial` (conditional bare-angle result; **generic stability of $|\bar\theta| < 10^{-10}$ is not shown**).

## Summary

This folder contains the analysis, reproducible scripts, numerical outputs, and independent audit for a 5D orbifold effective field theory on $M_4 \times S^1/\mathbb{Z}_2$ with bulk gauge group
$$
G_5 = \left(\frac{SU(6) \times USp(4)_L \times USp(4)_R}{\langle(-I_6, -I_4, -I_4)\rangle} \times U(1)_X\right) \rtimes \mathbb{Z}_2^J.
$$
CP arises as a proper 5D rotation composed with the disconnected gauge transformation $J$. Conditional on that gauge symmetry, the path-integral measure, and summing over all allowed spin bundles, the $SU(6)$ center quotient constrains the sum of bare boundary QCD angles to $\theta_{\rm QCD}^{\rm bare} = 0 \pmod{2\pi}$. On the **chosen determinant-sign branch** ($\mathrm{sgn}\det(m_u m_d) = +1$, giving a positive tree-level colored determinant across all 20 colored Dirac species, $|\arg\det_{\rm colored}| < 10^{-14}$ rad numerically), a tuned singlet potential and quark fit reproduce the six quark masses and CKM observables ($J = 3.0800\times 10^{-5}$, $\gamma_{\rm CKM} = 1.12347$ rad, max relative residual $3.55\times 10^{-6}$).

**Generic low-energy stability of $|\bar\theta| < 10^{-10}$ is not shown.** The earlier generic stability claim, safe parameter window, and all-coupling perturbativity claim are withdrawn.

## Revised $\bar\theta$ Diagnostic and Conditions

Once the six split $(3,4)$-block color triplets and their inverse-Yukawa-enhanced dimension-6 phase are included, the working-point diagnostic in Section 6 of [solution.md](solution.md) gives:

| Quantity | Revised Value | Notes / Verification |
|---|---:|---|
| Median $\lvert\bar\theta\rvert$ | $1.18\times 10^{-9}$ rad ($1.177\times 10^{-9}$) | 100,000 draws (`verify_nb_uv.py`) |
| 95th percentile $\lvert\bar\theta\rvert$ | $3.14\times 10^{-9}$ rad ($3.144\times 10^{-9}$) | 100,000 draws (`verify_nb_uv.py`) |
| Pass fraction $P(\lvert\bar\theta\rvert < 10^{-10})$ | $0.046$ ($0.04617 \pm 0.00066$ binomial SE) | 4,617 / 100,000 draws |
| Independent Fourier inversion | $0.04666$ | `audit.py` (within $1\sigma$ of MC) |
| Conditional rational upper bound | $< 0.0511$ | Single pair $(c^{11}_{12}, c^{11}_{21})$, `determinant_bound.py` |
| Single unit dim-6 Yukawa coeff. ($c^{11}_{12} = 1$) | $3.481\times 10^{-10}$ rad | $(3,4)$ block alone (first order): $2.701\times 10^{-10}$ rad |
| Min linear box max on 30-point scan | $7.46\times 10^{-10}$ rad | All 30 $(v_0, M_D)$ cells admit violations |

**Conditions for the working-point figures above:**
1. **Imposed conservative Wilson cutoff:** $\Lambda = 8.77\times 10^{16}$ GeV ($8.773\times 10^{16}$ GeV), with high-scale bidoublet VEV $M_G = 10^{16}$ GeV, compactification scale $M_c = 1/R = 3\times 10^{16}$ GeV, benchmark singlet scale $v_0 = 3.0\times 10^9$ GeV, and vector-like mass $M_D = 1.964\times 10^4$ GeV.
2. **Dimension-6 coefficient range:** uniform on $[-5.6, 5.6]$ (covering the largest fitted dimension-5 coefficient $4.124$ at up–down splitting VEV $v_T = 1.5\times 10^{16}$ GeV; setting the half-width to $4.124$ gives pass fraction $0.06330$).
3. **Portal coupling range:** uniform on $[-1, 1]$ (setting portals to zero gives $0.04612$; widening portals to $[-5.6, 5.6]$ gives $0.04606$; using the original reference loop prescription gives $0.04571$).
4. **Retuned scalar masses:** every draw holds the matched singlet potential fixed by canceling the real bidoublet portal shift $S_\Phi = \mathrm{Tr}(\Phi_R^\dagger\Phi_R) \simeq 2.00\times 10^{32}\text{ GeV}^2$ per unit portal ($2.22\times 10^{13}\,v_0^2$), retaining fractions $6.48\times 10^{-14}$ ($11$), $4.50\times 10^{-14}$ ($22$), $6.75\times 10^{-15}$ ($12$), and $4.68\times 10^{-16}$ ($\rho$).
5. **Chosen determinant-sign branch:** $\mathrm{sgn}\det(m_u m_d) = +1$, giving a positive colored determinant at tree level before dimension-6 perturbations.

All five scale pairs formerly selected as safe fail the working-cutoff pair check ($\ge 1.24\times 10^{-10}$ rad), and independent one-parameter witnesses in [CERTIFICATE.md](CERTIFICATE.md) certify violations across all 30 cells of the $(v_0, M_D)$ grid (smallest half-separations $2.166\times 10^{-10}$ rad for $v_0 \ge 10^9$ GeV and $7.428\times 10^{-10}$ rad for $v_0 \le 3\times 10^8$ GeV).

## Colored Spectrum, Running, and Cutoff Scale

The $(3,4)$-block triplets in $\psi_L, \psi_R^c$ have masses $M_G s_i(Y) = (1.496\times 10^{11},\ 4.612\times 10^{13},\ 6.891\times 10^{15})$ GeV (two Dirac triplets per singular value $s_i(Y)$ of $Y = (m_u + m_d)/(2v_\phi)$), shifting $1/\alpha_6(M_c)$ by $-3.57814$ (from $5.440$ down to $1.862$ on the old doubled-${\cal D},{\cal E}$ baseline). Correcting each vector-like pair (${\cal D}, {\cal D}^c$ and ${\cal E}, {\cal E}^c$) from eight to **four** Dirac color triplets and resolving physical thresholds gives $1/\alpha_6(M_c) = 21.226$ ($20.834$ with common ${\cal D},{\cal E}$ thresholds). At $M_c = 1/R = 3\times 10^{16}$ GeV, with 5D gravity scales $M_{\rm grav}(2\pi R) = 3.048\times 10^{17}$ GeV and $M_{\rm grav}(\pi R) = 3.840\times 10^{17}$ GeV:

| Running prescription | $1/\alpha_6(M_G)$ | $1/\alpha_6(M_c)$ | NDA $\epsilon_6$ ($2\pi R$) | NDA $\epsilon_6$ ($\pi R$) | Crossing $E_1(2\pi R)$ | Crossing $E_1(\pi R)$ |
|---|---:|---:|---:|---:|---:|---:|
| Old doubled ${\cal D},{\cal E}$, no split triplets | $6.5472$ | $5.4398$ | $1.189$ | $0.749$ | $2.563\times 10^{17}$ GeV | $5.127\times 10^{17}$ GeV |
| Old doubled ${\cal D},{\cal E}$ + split triplets | $2.9690$ | $1.8617$ | $3.474$ | $2.189$ | $8.773\times 10^{16}$ GeV | $1.755\times 10^{17}$ GeV |
| Corrected 4 per pair, common ${\cal D},{\cal E}$ thresholds | $21.9411$ | $20.8337$ | $0.310$ | $0.196$ | $9.818\times 10^{17}$ GeV | $1.964\times 10^{18}$ GeV |
| Corrected 4 per pair, physical thresholds | $22.3334$ | $21.2260$ | $0.305$ | $0.192$ | $1.000\times 10^{18}$ GeV | $2.001\times 10^{18}$ GeV |

We impose the conservative lower scale $\Lambda = 8.773\times 10^{16}$ GeV (where the physical-spectrum circle NDA loop factor is $0.0877$) as the common Wilson cutoff. The physical UV cutoff remains uncertain, and no all-coupling perturbativity claim is made.

## Reproduction

Tested with Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, and mpmath 1.3.0 (only `audit.py` requires mpmath; `determinant_bound.py` uses only the Python standard library):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify_nb_uv.py
python3 audit.py
python3 determinant_bound.py
```

Running these scripts verifies all algebraic, anomaly, selection-rule, vacuum, spectrum, RG, loop, Monte Carlo, Fourier-inversion, grid-witness, and exact rational determinant checks, and regenerates [results_data.json](results_data.json) and [audit_data.json](audit_data.json).

## Files

- [solution.md](solution.md) — full technical derivation, tables, and limitations.
- [result.json](result.json) — structured summary of the narrowed partial claim and open problems.
- [CERTIFICATE.md](CERTIFICATE.md) — independent high-precision, analytic-quantile, Fourier-inversion, rational-bound, and grid-witness checks.
- [report.md](report.md) — revision summary, JSON key map, and consulted sources.
- [verify_nb_uv.py](verify_nb_uv.py), [benchmark.py](benchmark.py), [thresholds.py](thresholds.py), [quality.py](quality.py) — production verification suite generating [results_data.json](results_data.json).
- [audit.py](audit.py), [determinant_bound.py](determinant_bound.py) — independent audit (no imports from production code) generating [audit_data.json](audit_data.json).
- [fit_input.json](fit_input.json) — frozen real pre-mixing quark fit matrices and $f_{1,2}$ vectors.

## What Remains Open

A microscopic quantum-gravity/string origin and global consistency of the disconnected CP symmetry (including twisted-bordism anomalies), dynamical selection of the positive determinant-sign branch, stabilization of the compactification radius and high-scale vacuum, a robust low-energy $|\bar\theta| < 10^{-10}$ bound stable against generic UV corrections, scalar portal mass tuning, cosmology, and the electroweak and flavor hierarchies remain open.
