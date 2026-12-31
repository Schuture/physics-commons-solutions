# PC-000545: Bulk, Slit-Confinement, and Relaxation Contributions to Long Screening Lengths

This folder contains the revised solution write-up, structured summary, simulation/analysis scripts, and numerical data for **PC-000545** (*Origin of anomalously long screening lengths in concentrated electrolytes*).

## Summary of Main Results (Within Stated Model Scope)

1. **Bulk equilibrium Primitive-Model pole census (`code/part1_bulk_oz_poles.py`, `data/part1_bulk_oz_poles.json`):**
   - Across all **80** studied state points (1:1 symmetric RPM, 1:1 size-asymmetric PM up to $a_+/a_- = 2$, and 3:1 multivalent PM; $a/\lambda_D \in [0.3, 7.0]$, $\eta \le 0.43$), numerical Cauchy Argument-Principle contour integration gives $|W_{\text{below}}| < 3 \times 10^{-16}$ in $[-20, 20] \times [10^{-4}, 0.92\,\kappa_{\Re,1}]$, finding no MSA or HNC bulk pole decaying more slowly than the leading pole in the searched region.
   - At dilute/moderate concentrations ($a/\lambda_D \le 1.0$, where $\lambda_D \ge a$), leading bulk decay lengths reach $3.53\,a$ in HNC ($3.27\,a$ in MSA) at $a/\lambda_D = 0.3$, $1.12\,a$ (HNC) at $\Gamma = 8, a/\lambda_D = 1.0$, and $1.73\,a$ (HNC) for 3:1 at $\Gamma = 1.8, a/\lambda_D = 0.5$.
   - Restricted to the **concentrated oscillatory regime ($a/\lambda_D \ge 2.5$, up to $a/\lambda_D = 7.0$, $\eta \le 0.43$; 45/80 points; the same bounds also hold for $a/\lambda_D \ge 1.3$, 67/80 points)**, HNC decay lengths are bounded by $\le 1.03\,a$ (max $1.0275\,a$ charge, $1.0260\,a$ density) and symmetric 1:1 MSA values by $\le 1.08\,a$ (max $1.0760\,a$). Converged 3D Ewald MC ($N = 512$–$2048$ at $\Gamma = 4.0, a/\lambda_D = 3.5$) gives $\lambda_{\text{bulk}}^{\text{MC}}/a = 0.722$–$0.756$.
2. **Prony-BIC audit of `arXiv:2408.15685` (`code/part1_prony_audit.py`, `data/part1_prony_audit.json`):**
   - Infers an omitted $1/\Delta r$ factor ($\Delta r = 0.10\,\text{\AA}$) in SI Eqs. (S6)–(S9) that inflates extracted lengths $10\times$, alongside canonical $NVT$ $-2r/N_{\text{pair}}$ spurious Yukawa modes and high-order ($p/M \ge 0.31$) noise-pole blowup.
3. **Slit confinement and trapped salt (`code/part2_slit_confinement.py`, `data/part2_slit_confinement.json`, `code/mc_rpm_ewald.cpp`):**
   - Grand-canonical White-Bear FMT + MSAc cDFT slits yield $\lambda_{\text{slit}}^{\text{GC}}/\lambda_{\text{bulk}} = 0.9992$–$0.9999$ (cross-checked by 3D EW3DC slab-Ewald GCMC).
   - Retaining $5\%$, $15\%$, or $30\%$ of the salt expelled from a stated reference separation $D_0 = 14a$ ($\Gamma = 4.0, a/\lambda_D = 3.5, \sigma = -0.15\,e/a^2$) replaces tiny oscillatory GC pressures ($\beta\Pi_{\text{GC}} = +1.30\times 10^{-3}$ at $5a$, $+4.23\times 10^{-5}$ at $8a$, $+1.06\times 10^{-7}$ at $12a$) with monotonic, short-time retraction-repulsive osmotic disjoining pressures $\beta\Pi_{\text{trap}} = +0.0763, +0.2470, +0.5638$ at $D = 5a$, $+0.0280, +0.0869, +0.1839$ at $8a$, and $+0.00590, +0.0179, +0.0362$ at $12a$ (cross-checked by 3D EW3DC canonical MC at matched trapped densities relative to $D_0 = 14a$). We withdraw our earlier trapped-salt decay length and assign no intrinsic length scale to $\Pi_{\text{trap}}(D)$: the pressure follows the electrostatics-free geometric compression law $\propto (D_0 - D)/(D - 1)$, so log-linear fits vary strongly with $D_0$ ($2.85a, 4.24a, 5.50a$ for $D_0 = 14a, 20a, 60a$ at $5\%$ over $[5a, 12a]$) and fit window ($2.03a$ over $[9a, 13a]$ at $D_0 = 14a$) and match $(D_0 - D)/(D - 1)$ alone ($2.88a$) or neutral hard-sphere cDFT ($2.93a$); static trapped-salt calculations therefore do not account for the $6$–$11\text{ nm}$ SFA/SFB tails.
   - Fumagalli interfacial dielectric suppression $\varepsilon_\perp(D)$ gives $0\%$ asymptotic shift in a 3-layer slab and at most $+4\%$ (neat IL) to $+17\%$–$19\%$ (2–5 M NaCl) under a uniform-$\varepsilon_\perp$ upper bound.
4. **SFA/dSFA/CP-AFM force-dynamics models (`code/part3_noneq_sfa_afm.py`, `data/part3_noneq_sfa_afm.json`):**
   - In continuous dSFA (`[C4mim][PF6]`, Cross et al. Fig. 2B; reported $4.0 \pm 0.5\text{ nm}$ at $3.0\text{ nm/s}$ and $2.5 \pm 0.5\text{ nm}$ at $0.6\text{ nm/s}$), our confinement-viscosity model gives only **$0.90$ and $0.75\text{ nm}$**, while a Reynolds-subtraction residual model depends strongly on an assumed no-slip shift $\delta b$: $\delta b = 0.5\text{ nm}$ gives **$4.65$ and $2.07\text{ nm}$** ($4.65\text{ nm}$ outside $4.0\pm 0.5\text{ nm}$), varying $\delta b \in [0.25, 1.0]\text{ nm}$ spans **$3.25$–$6.69\text{ nm}$** ($3.0\text{ nm/s}$) and **$1.54$–$2.85\text{ nm}$** ($0.6\text{ nm/s}$), with a steeper velocity ratio ($2.1$–$2.4$ vs. $1.6$ experimentally) and strong sensitivity to the detection floor $F_{\min}$ ($3.75$–$7.37\text{ nm}$ at $3.0\text{ nm/s}$ for $F_{\min} = 0.05$–$0.01\text{ mN/m}$ at $\delta b = 0.5\text{ nm}$).
   - In stepwise SFA (`[C2mim][NTf2]`, $K = 200\text{ N/m}, b = 5\text{ nm}$), $\tau_{\text{cant}} = 52$–$157\text{ s}$ at $D = 20$–$10\text{ nm}$ drives strong dwell-time dependence, while pure Newtonian drag reverses sign on retraction. Our dimensionless timescale map separates viscous-IL SFA/SFB from aqueous $\text{LaCl}_3$ CP-AFM ($\tau_{\text{cant}} = 2.7 \times 10^{-4}\text{ s}$).

## Files

- `solution.md` — Full technical write-up, tables, scope, limitations, and open questions.
- `result.json` — Structured claim, open questions, verification record, and weakest steps.
- `ISSUE.md` — Platform issue title and body.
- `RESPONSE.md` — Point-by-point response to reviewer requests.
- `code/` — Reproducible Python and C++17 source files (`reproduce.sh` runs the full pipeline).
- `data/` — JSON/CSV/NPZ numerical outputs generated by `code/`.

## Reproduction

Fast verification of Parts 1B, 2 (cDFT + $\varepsilon_\perp$), and 3 using saved reference and MC outputs (< 60 s on 1 core):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/part1_prony_audit.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/part2_slit_confinement.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/part3_noneq_sfa_afm.py
```
Full from-scratch reproduction (including the 80-point HNC pole census and all 11 3D C++ Ewald MC runs):
```bash
bash code/reproduce.sh
```
