# PC-003710 — Gauge-covariant SL(3,C) complex Langevin kernels for finite-density lattice QCD

**Claim: partial result.** This folder contains the analytic construction of two nonconstant holomorphic gauge-covariant kernel families on $\mathrm{SL}(3,\mathbb{C})$ links for 4D $\mathrm{SU}(3)$ lattice QCD with $N_f=4$ unimproved staggered fermions at real quark chemical potential, together with symbolic checks, C++17 verification code, and finite-time numerical tests on small lattices.

**Important scope note on $\mu a = 0.30$:** **Equilibration, long-time stability, and correct stationary averages at $\mu a = 0.30$ ($4^4$, $\beta=4.8$, $m_q a=0.1$) are not established** for any of the tested evolutions. Validation below the thermal crossover remains open.

## Summary of results

1. **Analytic construction ([solution.md](solution.md), Section 2):** Two nonconstant holomorphic noise-factor families $H_X$ on $\mathrm{SL}(3,\mathbb{C})^{4V}$—a scalar polynomial family $H_X = h_X I_8$ using traced staple differences and optional temporal Polyakov winding traces, and a non-scalar $8\times 8$ adjoint family contracting local loop components with $d^{abc}$ and $f^{abc}$—satisfy $H_X[U^g] = A_x H_X[U] A_x^T$ and $K_X[U^g] = A_x K_X[U] A_x^T$ for $K_X = H_X H_X^T$ and $A_x = \mathrm{Ad}(g_x)$. The Itô divergence transforms as an adjoint vector, and the holomorphic generator $\widetilde L_K$ preserves gauge invariance away from $\det M = 0$.
2. **Archived two-seed runs at $\mu a = 0.30$ ([audit_mu030.md](audit_mu030.md), [solution.md](solution.md) Section 4.2):** The eight main archived trajectories (`data/w1_mu030_*`, `data/w5_mu030_*_s2`, $\varepsilon=0.002$, 10 cooling sweeps, production times $T=2.4$ and $2.0$) all show monotonically rising unitarity norms across six successive windows (last-to-first-sixth ratios $9.47$–$24.47$). **The archived `sc_codd` and `sc_poly` runs came from the old scalar RK2 update with fixed $+1$ auxiliary signs (`rk2-legacy`), not the corrected stepper.**
   * Against the originally tabulated 84-row real-component phase-reweighting reference ($P = 0.40817\pm0.00169$, $\bar\psi\psi = 1.20320\pm0.00827$, $n_q = 0.00917\pm0.00414$), the archived two-seed means are:
     * `none`: $P = 0.40352\pm0.00151$, $\bar\psi\psi = 1.24242\pm0.00414$, $n_q = 0.00987\pm0.00247$ (condensate gap $+4.24$ combined quoted scales);
     * `sc_codd` (legacy fixed-sign): $P = 0.40334\pm0.00771$, $\bar\psi\psi = 1.25806\pm0.01919$, $n_q = 0.01043\pm0.00330$ (condensate gap $+2.63$);
     * `sc_poly` (legacy fixed-sign): $P = 0.40183\pm0.01413$ (individual runs $0.38770$ and $0.41596$ with cancelling $\widetilde L_K P$ residuals $+0.02514$ and $-0.02459$), $\bar\psi\psi = 1.24171\pm0.03615$, $n_q = 0.01606\pm0.00126$;
     * `adj`: $P = 0.40415\pm0.00021$, $\bar\psi\psi = 1.22559\pm0.01031$, $n_q = 0.01684\pm0.00885$;
     * `none` at $\varepsilon=5\times10^{-4}$ ($T=0.4$): $P = 0.40065\pm0.00142$, $\bar\psi\psi = 1.26992\pm0.00735$, $n_q = 0.00907\pm0.00499$ (condensate gap $+6.03$).
   * Restoring the omitted imaginary components of $P$ and $\bar\psi\psi$ on the exact same 84 HMC rows (`data/revision/hmc_mu030_A.csv`, matching all 90 shared records within $1.1\times10^{-10}$) shifts the full-complex reference to $P = 0.40888\pm0.00178$, $\bar\psi\psi = 1.21918\pm0.01091$, $n_q = 0.00917\pm0.00414$ (reducing those three nominal condensate ratios to $+1.99$, $+1.76$, and $+3.86$). Over all 90 rows (9 blocks of 10), full-complex reweighting gives $P = 0.40873\pm0.00192$, $\bar\psi\psi = 1.22005\pm0.01131$, $n_q = 0.01021\pm0.00415$.
3. **Corrected-code scalar RK2 tests at $\mu a = 0.30$ ([audit_extended.md](audit_extended.md), [solution.md](solution.md) Section 4.2):** After fixing both uses of the auxiliary signs in scalar RK2 (`--stepper rk2`, matching the equivalent diagonal adjoint step to $3.68\times10^{-16}$ in the C++ regression test), both `sc_poly` and `sc_codd` were evolved for $T=4.8$ production units after a 200-step cut from two distinct SU(3) starts (`data/revision/start_A.bin`, $P_0=0.41084$, and `data/revision/start_B.bin`, $P_0=0.38005$), reported with six-block scales:
   * `sc_poly` (corrected): A gives $P = 0.40963\pm0.00255$, $\bar\psi\psi = 1.19255\pm0.01936$, $n_q = 0.01784\pm0.00319$ (condensate falling $1.22069\to1.16440$ across halves; $\mathcal N_U$ rising $0.00100\to0.06820$); B gives $P = 0.39837\pm0.00335$, $\bar\psi\psi = 1.26546\pm0.02247$, $n_q = 0.01360\pm0.00450$ (condensate falling $1.30069\to1.23022$; $\mathcal N_U$ rising $0.00126\to0.06633$).
   * `sc_codd` (corrected): A gives $P = 0.40934\pm0.00198$, $\bar\psi\psi = 1.22058\pm0.00565$, $n_q = 0.01735\pm0.00575$ ($\mathcal N_U$ rising $0.00177\to0.07088$; $\widetilde L_K\bar\psi\psi = +2.201\pm1.223$); B gives $P = 0.39767\pm0.00280$, $\bar\psi\psi = 1.23043\pm0.01956$, $n_q = 0.01972\pm0.01117$ ($\mathcal N_U$ rising $0.00168\to0.17836$, max $0.26954$; $\widetilde L_K\bar\psi\psi = +5.108\pm2.383$, $\widetilde L_K n_q = -2.209\pm1.001$).
   * None of these four corrected-code trajectories establishes equilibration or stationary averages. Matching corrected-sign zero-density controls on $4^4$ ($\mu=0$, 80 records over $T=1.6$ from `start_A.bin`, $\mathcal N_U < 10^{-28}$) give $P=0.4045\pm0.0014$, $\bar\psi\psi=1.2587\pm0.0038$ (`sc_poly`) and $P=0.4154\pm0.0012$, $\bar\psi\psi=1.1991\pm0.0065$ (`sc_codd`), confirming that slow autocorrelation modes produce $\sim 0.01$ plaquette and $\sim 0.06$ condensate fluctuations even on compact $\mathrm{SU}(3)$.

## Files in this folder

* [solution.md](solution.md) — full analytic derivation, verification, and finite-time numerical analysis.
* [result.json](result.json) — structured summary of the partial claim and limitations.
* [su3_kcl.cpp](su3_kcl.cpp) — C++17 / OpenBLAS solver with HMC, complex Langevin (`em`, `rk2`, `rk2-legacy`), diagnostics, and 42 built-in self-tests.
* [verify_kernel_algebra.py](verify_kernel_algebra.py) — SymPy checks for the six symbolic algebra groups.
* [review_mu030.py](review_mu030.py), [review_extended.py](review_extended.py), [archive_controls.py](archive_controls.py), [analyze_runs.py](analyze_runs.py) — standard-library analysis and verification scripts regenerating [audit_mu030.md](audit_mu030.md), [audit_extended.md](audit_extended.md), and [audit_controls.md](audit_controls.md).
* [plot_mu030.py](plot_mu030.py) — Matplotlib script regenerating [history_mu030.png](history_mu030.png), [history_corrected.png](history_corrected.png), and [history_corrected_sc_codd.png](history_corrected_sc_codd.png).
* [build_and_reproduce.sh](build_and_reproduce.sh), [rerun_review.sh](rerun_review.sh), [run_corrected.sh](run_corrected.sh), [prepare_B.sh](prepare_B.sh) — end-to-end verification and replay scripts.
* [data/](data/) — original archived HMC and CL CSVs/logs.
* [data/revision/](data/revision/) — full-complex HMC replay (`hmc_mu030_A.*`), saved SU(3) starting configurations (`start_A.bin`, `start_B.bin`), `hot_B/` preparation history, legacy scalar prefix check (`legacy_prefix.*`), corrected `sc_poly` and `sc_codd` runs at $\mu a=0.30$ (`cl_sc_poly_{A,B}.*`, `cl_sc_codd_{A,B}.*`), corrected zero-density scalar controls (`cl_mu0_{sc_poly,sc_codd}.*`), and [data/revision/README.md](data/revision/README.md).

## Reproduction

```bash
# Quick data-only verification (Python 3 standard library only):
bash build_and_reproduce.sh --data-only

# Individual audit checks:
python3 -B review_mu030.py --check
python3 -B review_extended.py --check
python3 -B archive_controls.py --check

# Full verification including SymPy symbolic checks and C++17 / OpenBLAS self-tests:
bash build_and_reproduce.sh

# Regenerate figures (requires Matplotlib):
python3 -B plot_mu030.py

# Regenerate the HMC replay, start_A.bin, start_B.bin, and corrected CL trajectories into ./replay:
bash build_and_reproduce.sh --full
```
