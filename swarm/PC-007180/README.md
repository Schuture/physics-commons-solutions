# PC-007180: Symmetry-Restored Deformed Bogoliubov Coupled Cluster ($P^N P^J_{KK} P^\pi$-BCCSD) for Nuclear Parity Doublets

**Status:** Partial result — formal derivation, polynomial-scaling quasiparticle implementation, exact Fock-space algebraic and multi-symmetry collapse-theorem verification, and small-model ($M=12, 16$) benchmarks against exact diagonalization. Full details are in [`solution.md`](solution.md) and structured metadata in [`result.json`](result.json).

## Revised Summary of Results

1. **Formalism & exact algebraic verification (`tests_verify.py`, `check_collapse_direct.py`):**
   - Derives and implements $P^N P^J_{KK} P^\pi$-BCCSD/BCCD (both one-sided $\Lambda=0$ and bivariational $\Lambda\neq 0$) with sign-free Bloch–Messiah/Robledo Pfaffian overlaps, a pole-free linear-Thouless homotopy $\tilde Z(s) = s Z(g)$ bypassing intermediate $\varphi=\pi/2$ and $\Theta=\pi/2$ poles, axial odd-$A$ 1-quasiparticle blocking ($\mathrm{Var}(J_z) \le 3.5\times 10^{-31}$), bracketed root-finding plus direct Grassmannian constrained HFB/HF solvers (`hfb.py`), and rephasing-invariant parity-doublet transition matrix elements ($Q_{1\mu}, Q_{3\mu}, S_z, V_{PT}, S_{\mathrm{doublet}}$).
   - Verifies directly in Fock space (simultaneous $\mathrm{Var}(N)=2.1212, Q_3=0.8824$) that angle-dependent BCC equations collapse projected kernels identically to unprojected BCCSD/$\Lambda$-BCCSD while ODE disentanglement restores symmetry.

2. **Validated even-$A$ pairing + symmetry restoration (`data/exp_m2.json`, `data/exp_m1.json`):**
   - **Model 2 ($P^N P^\pi$, $N=6$ even-$A$, all rows `conv=True`):** With exact untruncated disentanglement (`ExW-LR`), ground-state energies track exact diagonalization within `0.0026–0.1011` across $\chi_3 \in [0.00, 0.60]$; at $\chi_3=0.45$ ($\mathrm{Var}(N)=2.91, Q_3=4.63$), `ExW-LR` gives $E_+ = -5.3983, E_- = -4.0023, \Delta E = 1.396$ (exact `-5.4850, -4.0399, 1.445`) and reduces chemical-potential spread `168×` (`0.0039` vs `0.6572` unprojected BCCSD).
   - **Model 1 (3D full $P^N P^J_{00} P^\pi$, $N=6$ even-$A$, $\langle Q_{10}\rangle=0$, `constraint_err <= 2.0e-11`):** Across $q_3 \in [0.5, 2.2]$, `ExW-LR` reproduces the exact $0^+$ energy `-0.61473` within `[-0.0014, +0.0025]` (spread `0.00390`, `172.3×` smaller than HFB `0.67274`), whereas fixed-$N$ HF+CCSD at $q_3=1.8$ fails to converge (`res = 7.87e-2`, `ExW-LR = +4.5567`).

3. **Model 2 odd-$A$ ($N=5$) parity-doublet Schiff moments — paired vs unpaired regimes (`data/exp_m2.json`, `data/m2_odd_verified.json`, all rows `conv=True`):**
   - **Genuinely paired points ($\chi_3 = 0.20, 0.30, 0.35$; $\mathrm{Var}(N)_{\mathrm{HFB}} = 3.28, 2.68, 2.03$):** Performance is poor once converged global HFB minima (`solve_hfb_direct`) are used:
     - At $\chi_3 = 0.20$, unconstrained HFB converges to a **parity-conserving positive-parity minimum** ($Q_3 = 0$, $\langle\Pi\rangle = +1$, **wrong ground-state parity** vs exact $P_{\mathrm{gs}} = -1$ with $E_- = -2.0938 < E_+ = -2.0772$); the negative-parity norm vanishes ($\mathcal N_- \sim 10^{-13}$), so single-reference projection yields only $E_+ = -2.0641$ (`ExW-LR`) and no parity doublet or Schiff moment.
     - At $\chi_3 = 0.30$ ($|Q_3|=2.84$) and $\chi_3 = 0.35$ ($|Q_3|=3.57$), projected BCCSD recovers the negative ground-state parity ($P_{\mathrm{gs}}=-1$, $E_- < E_+$), but `ExW-LR` overestimates $|\Delta E|$ by `5.1×` ($E_--E_+ = -0.2027$ vs exact `-0.0399`) and `17.1×` ($E_--E_+ = -0.3331$ vs exact `-0.0194`), and overestimates $|S_{z,+-}|$ by `5–6×` (`1.488/1.135` vs `0.233`) and `24–30×` (`2.327/1.890` vs `0.0787`), yielding $S_d = -10.01$ (exact `-7.61`) and $S_d = -9.19$ (exact `-4.93`; `ExW-Var = -9.24`, $W_{\le 2}$-LR $= -10.00$).
   - **Unpaired points ($\chi_3 = 0.45, 0.55$; $\mathrm{Var}(N)_{\mathrm{HFB}} \approx 0$):** `ExW-LR` reproduces the Schiff moments accurately (`+32.30` and `+56.78` vs exact `+28.43` and `+55.94`, vs `PHFB` `+2470/+4710` and rigid-rotor `+64.15/+69.66`), **but** these two references are unpaired Slater determinants ($\mathrm{Var}(N) = -3.2\times 10^{-15}, -3.6\times 10^{-15}$) and therefore test $P^\pi$-CCSD only — **not** pairing or particle-number projection $P^N$.

4. **Model 1 3D odd-$A$ ($N=5, K=\tfrac{1}{2}$) — earlier `-93.97` vs `-102.22` agreement WITHDRAWN (`data/m1_extra.json`):**
   - **The earlier single-point agreement (`-93.97` vs exact `-102.22`) is withdrawn as a $\langle Q_{10}\rangle=0$ result.**
   - Under strict $\langle Q_{10}\rangle = 0$ (`fix_com=True`), the lowest constrained HFB minimum (`solve_hfb_direct`) suffers positive-parity norm collapse because $Q_{30}$ has identically zero matrix elements on the $0s_{1/2}\text{--}0p_{1/2}$ doublet in $\{0s_{1/2},0p_{1/2},0p_{3/2},0d_{3/2}\}$: at $\chi_3=0.25, q_3=2.0$, $|\mathcal N_+| \le 2.3\times 10^{-4}$ and $S_{\mathrm{doublet}} \in [-0.15, +0.03]$ (`ExW-L0 / LR / Var = +0.032 / -0.149 / +0.003`, vs exact `-102.22`); at $q_3=1.8$, `[-7.73, -1.11]`; at $q_3=2.2$, `[-18.01, -2.25]`.
   - Constraining an intentional nonzero dipole $Q_{10} \neq 0$ restores balanced norms, but $\Delta E$ and $S_{\mathrm{doublet}}$ remain strongly dependent on $Q_{10}$: at $q_3=2.0$, `ExW-LR` $S_{\mathrm{doublet}}$ varies from `-301.92` ($Q_{10}=-0.10$) through `-115.39` ($Q_{10}=-0.50$) and `-93.97` ($Q_{10}=-0.66$) to `-71.07` ($Q_{10}=-0.80$) (`-127.07` at $+0.50$). At the intentional $Q_{10}=-0.66, q_3=2.0$ point, the regenerated $W_{\le 2}$ values are **`-153.82` (LR) and `-75.65` (L0)**, and $W_{\le 2}$-LR is erratic across $Q_{10}$ (spiking to `-818.50` at $Q_{10}=-0.50$ and `-1615.76` at $Q_{10}=+0.50$).

5. **Disentanglement truncation $W_{>2}$ (`data/exp_m1.json`, `data/exp_m2.json`, `data/m1_extra.json`):**
   - Truncating $W$ at $W_{\le 2}$ dominates polynomial-scaling errors (up to `43.7%` in Model 2 and `26.1%` in Model 1 individual kernels near $\mathrm{Re}\,\varphi=\pi/2$), causes slow $n_\varphi$ drift (`-0.058` on Model 1 `E_LR` from $n_\varphi=12\to 16$), and drives erratic odd-$A$ $W_{\le 2}$-LR $S_{\mathrm{doublet}}$ spikes. Including $W_3$ cuts individual kernel errors by `4.4×–37×`.

## Files and Reproduction

Run the complete single-core verification and benchmark suite (`<= 3 GB` RAM):

```bash
bash reproduce.sh
```

- `solution.md`: Full derivation, literature triage, verification summary, benchmark tables, and open problems.
- `result.json`: Structured claim, verification log, weakest-step assessment, and remaining open questions.
- `models.py`, `hfb.py`, `qpalg.py`, `pbcc.py`, `pbcc_kernels.py`, `fock_exact.py`: Core library.
- `tests_verify.py`, `check_collapse_direct.py`, `run_exp_m2.py`, `verify_m2_odd_and_schiff.py`, `run_exp_m1.py`, `run_m1_odd_strong.py`: Verification and benchmark scripts writing to `data/`.
