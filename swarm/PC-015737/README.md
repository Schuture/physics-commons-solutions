# PC-015737: Weighted-Difference Scheme for Spin-Averaged $\mathrm{H}_2^+$ and $\mathrm{HD}^+$ Transitions Using H and D $1S\text{--}2S$

## Summary of Main Result

Using nonadiabatic contact-density weights $w_p = \Delta\rho_{ep}/\Delta\rho_{\mathrm{H}}$, $w_d = \Delta\rho_{ed}/\Delta\rho_{\mathrm{D}}$ ($\mathrm{HD}^+$) and $w_{\mathrm{H}_2^+} = 2\Delta\rho_{ep}/\Delta\rho_{\mathrm{H}}$ ($\mathrm{H}_2^+$), the weighted differences $\Delta\nu_{\mathrm{wd}}^{\mathrm{HD}^+} = \nu_{if} - w_p\nu_{\mathrm{H}} - w_d\nu_{\mathrm{D}}$ and $\Delta\nu_{\mathrm{wd}}^{\mathrm{H}_2^+} = \nu_{if} - w_{\mathrm{H}_2^+}\nu_{\mathrm{H}}$ cancel every pure $1S$ contact term identically (reducing $r_p, r_d$ errors on $\mathrm{HD}^+(0,3)\!\to\!(9,3)$ from $0.172, 0.182\ \mathrm{kHz}$ to $0.076, 0.073\ \mathrm{Hz}$ with $2.83\ \mathrm{Hz}$ propagated atomic experimental error), while leaving state-dependent $2S\text{--}1S$ remainders, recoil-log mismatches, residual $R_\infty$ sensitivity, and all molecular non-contact, recoil, and nonadiabatic QED terms.

Crucially, **the weighted-difference scheme itself gives no significant precision gain in $m_p/m_e$, $m_d/m_e$, or $m_d/m_p$ with current data**:

1. **Term-by-term audit of `arXiv:2107.14497` theory errors:** The $0.019, 0.49, 3.2\ \mathrm{kHz}$ uncertainties of Korobov and Karr (2021) represent 100% of the nonlogarithmic LCAO-estimated 1-loop and 2-loop $m\alpha^8$ remainders—i.e., the unknown molecular departure from the $1S$ contact form, which atomic H/D $1S\text{--}2S$ data cannot remove. The actual $1S$ contact uncertainties cancelled by the scheme contribute only $0.136\ \mathrm{kHz}$ (using `2107.14497` inputs, including $0.135\ \mathrm{kHz}$ from $u(G^{\mathrm{2loop}}(1S))=6.6$ and $0.18\ \mathrm{Hz}$ from $u(G_{\mathrm{SE}}(1S))$) or at most $0.312\ \mathrm{kHz}$ (full CODATA 2022 `B1/B17` bound) out of $3.2\ \mathrm{kHz}$ ($<1\%$ of variance; $<0.5\%$ reduction in $u_{\mathrm{th}}$).
2. **Matched standard controls:** With current data (`B0` vs `A`), $u_r(m_p/m_e) = 1.78\times 10^{-11}$ in both ($1.001\times$). Under purely hypothetical reduced molecular theory errors (**B1**: $25\%$, **B2**: $5\% + 35\ \mathrm{Hz}$, **B3**: $35\ \mathrm{Hz}$), the $1.75\times, 1.91\times, 1.92\times$ gains over baseline **A** follow from the assumed smaller theory error, not from the weighted difference: matched standard adjustments (`use_wd=False`) with the same reduced theory errors (**A1–A3**) give $1.74\times, 1.90\times, 1.91\times$ (direct WD/Std ratio $1.002\text{--}1.003\times$ with muonic priors, $1.05\text{--}1.06\times$ without muonic priors).
3. **Future regime & comparison with `arXiv:2505.05615`:** Genuine WD-over-Std gains arise only once both experimental and non-contact molecular theory errors drop below the $\sim 0.17\text{--}0.25\ \mathrm{kHz}$ nuclear-radius and $1S$-contact floor ($1.22\times / 1.49\times$ on $m_p/m_e, m_d/m_e$ at $0.1\ \mathrm{ppt}+1\ \mathrm{Hz}$ with muonic priors, $2.96\times / 3.24\times$ without muonic priors). Relative to the joint MHI + H/D $1S\text{--}2S$ LSA of Karr, Schiller, Korobov, and Alighanbari (2025, `arXiv:2505.05615`), the weighted difference is statistically equivalent under the full covariance matrix; it adds (i) explicit cancellation of the omitted MHI–atomic $1S$ contact cross-covariance ($2.66\times / 2.55\times$ once non-contact molecular errors reach $1\text{--}5\ \mathrm{Hz}$ at $0.1\ \mathrm{ppt}$; $1.00\times$ under `2107` errors with $r_{\mathrm{nc}}\le 0.99$), and (ii) a single-transition, $r_p,r_d$-free algebraic observable independent of inter-transition correlation models.

## Reproduction

See [solution.md](solution.md) for the full analysis and tables. To regenerate all computed JSON outputs in `data/`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 compute_bo_and_weights.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 cancellation_audit.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 gls_mass_ratios.py
```

For the independent 3-body nonadiabatic contact-density cross-check:

```bash
g++ -O3 -std=c++17 -fext-numeric-literals verify_3body_contact.cpp -lquadmath -o verify_3body_contact
OMP_NUM_THREADS=1 ./verify_3body_contact
```
