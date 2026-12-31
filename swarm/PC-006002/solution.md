# PC-006002: Does Rapid Compression of a Dilute Hard-Sphere Fluid Produce Gardner Marginality?

## Executive Summary & Main Claim

**Answer (within the tested 3D model, sizes $N \in [128, 1024]$ with per-sample replicates plus a 2-sample $N=2048$ check, waiting times $c_w \le 512$, and three crunching protocols):** **Partial positive evidence for a collective, waiting-time-growing, drift-filtered Gardner-like dynamical crossover over $N = 128\text{–}512$ in ballistic `LS` ($Z \approx 305\text{–}807$) and athermal `CM` ($Z \approx 1535$), whereas growth beyond $N = 512$ in `LS` ($N = 1024$ with $N_s = 20$ across 10 replicates, and $N = 2048$ with $N_s = 2$) is inconclusive at fixed $c_w = 512$, and uniform monotonic $N$-growth across all three schemes at a single fixed pressure, a strict $N \to \infty$ phase transition, and multi-level ultrametric tree hierarchy remain unestablished.**

Starting from an equilibrated three-dimensional 50:50 binary mixture of frictionless hard spheres (diameter ratio $\sigma_L/\sigma_S = 1.4$) at dilute volume fraction $\phi_{\mathrm{eq}} = 0.30$ — verified to lie strictly below the protocol onset density $\phi_{\mathrm{on}} \approx 0.50$ — we perform rapid isotropic compressions toward jamming using **three physically distinct, strict-no-overlap crunching schemes**:
1. **LS (Lubachevsky–Stillinger event-driven molecular dynamics):** deterministic ballistic Newtonian collisions with uniform diameter growth rate $\gamma = \dot{\sigma}/\sigma \in \{0.03, 0.10, 0.30\}$;
2. **MC (Stochastic hard-sphere Monte Carlo crunching):** purely overdamped single-particle local Metropolis rearrangements coupled to strict-no-overlap uniform gap inflation ($\alpha_{\mathrm{MC}} = 0.50$, $n_{\mathrm{MC}} = 6$ sweeps/step);
3. **CM (Charbonneau–Morse athermal inflation + FIRE minimization):** deterministic gradient-based repulsion on the effective hard-sphere logarithmic potential $U_{ij}(h_{ij}) = -\ln h_{ij} + (1+h_{ij})/c$ capped at $n_{\mathrm{FIRE}} = 3\tau N$ steps ($\alpha \in \{0.85, 0.90, 0.95\}$, $\tau \in \{1, 2, 4\}$), directly reproducing Charbonneau & Morse, *Phys. Rev. Lett.* **126**, 088001 (2021) [`arXiv:2009.00492`].

All per-sample clone pair files (`data/*_pairs.csv`), decompression files (`data/*_decomp.csv`), and replicate summaries (`summary_replicates.csv`, `summary_matched_pressure.csv`) are included directly in this package. Our main verified findings and explicit boundaries are:

1. **Replicate-controlled finite-size growth in `LS` established for $N = 128\text{–}512$, with $N = 1024$ ($N_s = 20$, 10 replicates) inconclusive beyond $N = 512$ at $c_w = 512$:**
   - Using **independent-seed replicates** (`LS`: 3 seeds $\times$ 16 samples = 48 at $N=128$; 3 $\times$ 5 = 15 at $N=256$; 3 $\times$ 3 = 9 at $N=512$; 10 $\times$ 2 = 20 at $N=1024$), both lab-frame bounded overlap $\chi_{AB}^{(q),\mathrm{in}}$ and **drift-filtered (cage-relative) bounded overlap** $\chi_{AB}^{(q_{\mathrm{CR}}),\mathrm{in}}$ are **flat in $N$** at the normal-fluid/glass baseline $Z \approx 40\text{–}43$ (`z=0`: $\chi_q = 13.7 \pm 1.0, 11.5 \pm 1.0, 12.4 \pm 1.7, 16.6 \pm 2.0$; $\chi_{q_{\mathrm{CR}}} = 11.7 \pm 0.8, 10.4 \pm 1.1, 9.8 \pm 1.4, 12.3 \pm 1.6$; all $p_{\mathrm{MWU}} \ge 0.17$, $p_{\mathrm{rep}} \ge 0.080$).
   - Over **$N = 128 \to 256 \to 512$**, both $\chi_{AB}^{(q),\mathrm{in}}$ and drift-filtered $\chi_{AB}^{(q_{\mathrm{CR}}),\mathrm{in}}$ grow robustly above independent-seed run-to-run spread at matched crossover pressures $Z \approx 305\text{–}344$ (`z=2`) and $Z \approx 744\text{–}807$ (`z=3`):
     - `LS` at `z=3` ($Z \approx 744\text{–}807$, $c_w = 512$, $N = 128 \to 256 \to 512$):
       - $\chi_{AB}^{(q),\mathrm{in}}$: $35.7 \pm 3.4$ (rep SD $2.1$) $\to 50.4 \pm 3.9$ (rep SD $6.3$) $\to 97.5 \pm 8.9$ (rep SD $17.5$; $256>128$ Welch $p_{\mathrm{rep}} = 0.024$, $p_{\mathrm{MWU}} = 0.0028$; $512>256$ $p_{\mathrm{rep}} = 0.015$, $p_{\mathrm{MWU}} = 0.00052$; $512>128$ $p_{\mathrm{rep}} = 0.012$, $p_{\mathrm{MWU}} = 4.7 \times 10^{-6}$);
       - $\chi_{AB}^{(q_{\mathrm{CR}}),\mathrm{in}}$: $32.3 \pm 3.3$ (rep SD $1.8$) $\to 44.0 \pm 4.0$ (rep SD $4.7$) $\to 81.5 \pm 7.1$ (rep SD $13.8$; $256>128$ $p_{\mathrm{rep}} = 0.018$, $p_{\mathrm{MWU}} = 0.0050$; $512>256$ $p_{\mathrm{rep}} = 0.016$, $p_{\mathrm{MWU}} = 0.00034$; $512>128$ $p_{\mathrm{rep}} = 0.012$, $p_{\mathrm{MWU}} = 5.7 \times 10^{-6}$).
     - `LS` at `z=2` ($Z \approx 305\text{–}344$, $c_w = 512$, $N = 128 \to 256 \to 512$): $\chi_q = 32.0 \pm 2.5 \to 44.9 \pm 4.4 \to 60.7 \pm 7.9$ and $\chi_{q_{\mathrm{CR}}} = 29.0 \pm 2.4 \to 37.7 \pm 3.5 \to 49.6 \pm 6.4$ ($512>128$: $p_{\mathrm{rep}} = 0.00038/0.00080$, $p_{\mathrm{MWU}} = 0.00062/0.0017$).
   - **Expanded `LS` $N = 1024$ audit ($N_s = 20$ across 10 independent replicates, `r1`–`r10`) — inconclusive for further growth beyond $N = 512$ at fixed $c_w = 512$:** Expanding $N=1024$ fivefold from the initial 4 samples eliminates single-sample dominance (maximum sample share of `q_ab_var_in` drops from $57.3\%$ to $16.9\%$ at `z=3` and $15.7\%$ at `z=2`). While $N=1024$ remains strongly elevated above $N=128$ across `z=2..4` ($p_{\mathrm{MWU}} \le 0.0008$, $p_{\mathrm{rep}} \le 0.020$), it does **not** establish continued growth beyond $N = 512$ at fixed $c_w = 512$:
     - At `z=3` ($Z \approx 701$): $\chi_q = 96.5 \pm 16.5$ (rep SD $45.9$, LOO $85.8$, median $55.2$) and $\chi_{q_{\mathrm{CR}}} = 75.1 \pm 12.6$ (rep SD $35.8$, LOO $68.0$, median $47.4$), sitting at or below $N = 512$ ($1024>512$: $p_{\mathrm{MWU}} = 0.89/0.93$, $p_{\mathrm{rep}} = 0.56/0.69$) with strong right-skewed intermittency (4/20 samples reaching $\chi_q \approx 162\text{–}249$ while 16/20 lie below 131);
     - At `z=2` ($Z \approx 300$): $\chi_q = 81.4 \pm 9.9$ (rep SD $30.5$, LOO $72.7$, median $72.6$) and $\chi_{q_{\mathrm{CR}}} = 67.1 \pm 8.0$ (rep SD $23.0$, LOO $60.5$, median $61.4$) exceed $N=512$ in replicate means (Welch $p_{\mathrm{rep}} = 0.035/0.022$), but per-sample rank separation above $N=512$ is not statistically significant ($p_{\mathrm{MWU}} = 0.115/0.115$).
     - Fitting the established $N = 128\text{–}512$ range at `z=3` ($\chi_q \propto N^{0.73}$, $\chi_{q_{\mathrm{CR}}} \propto N^{0.67}$) predicts $\chi_q \approx 153$ ($\chi_{q_{\mathrm{CR}}} \approx 123$) at $N = 1024$ and $\chi_q \approx 253$ at $N = 2048$ (fitting $N = 128\text{–}1024$ gives $\chi_q \propto N^{0.53}$, predicting $160$ at $N = 2048$), both overpredicting observed $N = 1024$ ($96.5 \pm 16.5$) and the 2-sample $N = 2048$ summary ($129.7 \pm 11.3$). Thus we limit the established `LS` growth claim to $N = 128\text{–}512$ and report $N \ge 1024$ as inconclusive / sub-power-law bending at fixed $c_w = 512$.
   - **Resolution of why unbounded $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$ flattened:** Unbounded cage-relative $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$ stays flat ($11.9, 5.5, 12.6, 12.0$ at `z=3`) because rare high-displacement tail particles inflate $\mathrm{Var}_i(\Delta_{ab,i}^{\mathrm{CR}})$, whereas bounding via $q_{ab,i}^{\mathrm{CR}} = \exp(-|\mathbf{u}_i^{ab,\mathrm{CR}}|^2 / 2 a_{\mathrm{CR}}^2)$ suppresses heavy tails while removing affine drift and retains 78–90% of $\chi_q$ and its full $N = 128\text{–}512$ growth.
   - **NVE hydrodynamic $S_{AB}(k)$ confound excluded:** At $Z \approx 40\text{–}43$, both lab-frame $S_{AB}^{(q)}(k_{\min})$ ($3.22 \to 5.32 \to 6.44 \to 10.31 \to 17.64$) and cage-relative $S_{AB}^{(q_{\mathrm{CR}})}(k_{\min})$ ($3.56 \to 5.66 \to 6.53 \to 9.71$) already grow steeply with $N$ in momentum-conserving NVE dynamics (reflecting long-wavelength shear/hydrodynamic modes and supercooled heterogeneity), matching or exceeding their $Z \approx 750$ values. We therefore do **not** claim a Gardner-diverging correlation length $\xi_{AB}$ from NVE $S_{AB}(k)$.
2. **Matched-pressure cross-protocol test across `LS`, `MC`, and `CM` (adequate samples, no peak cherry-picking):**
   - **Athermal `CM`** ($N_s = 8, 6, 6$ for $N = 128, 256, 512$): flat at $Z \approx 41$ ($\chi_{q_{\mathrm{CR}}} = 4.4, 3.3, 3.3$). At matched $Z \approx 620$ (`z=3`, where strong irreversible aging causes $>50\%$ pressure relaxation), $N$-growth is **not** statistically resolved ($\chi_q: 41.5 \pm 9.0, 43.9 \pm 9.5, 54.7 \pm 11.9$; $\chi_{q_{\mathrm{CR}}}: 36.7 \pm 8.3, 36.5 \pm 8.4, 46.1 \pm 11.2$, $p_{\mathrm{MWU}} = 0.17$). At matched $Z \approx 1535$ (`z=4`, where `CM` crosses into its decompression-reversible regime across $\phi_G^{\mathrm{CM}}$), both $\chi_q$ ($16.3 \pm 2.7 \to 36.0 \pm 4.3 \to 74.8 \pm 10.3$, LOO $14.1 \to 34.0 \to 63.9$, $p_{\mathrm{MWU}} = 0.00033$; consecutive $512>256$ $p_{\mathrm{MWU}} = 0.0076$) and drift-filtered $\chi_{q_{\mathrm{CR}}}$ ($15.9 \pm 2.8 \to 30.8 \pm 3.7 \to 66.6 \pm 9.3$, LOO $13.2 \to 29.8 \to 56.8$, $p_{\mathrm{MWU}} = 0.00033$; consecutive $512>256$ $p_{\mathrm{MWU}} = 0.013$) grow monotonically more than $4\times$ across all three sizes (confirmed across two independent `CM N=512` seeds: `r1` $\chi_{q_{\mathrm{CR}}} = 79.3$, `r2` $50.7$).
   - **Stochastic `MC`** ($N_s = 6, 5, 3$ for $N = 128, 256, 512$): at matched $Z \approx 610$ (`z=3`), growth is **not** statistically resolved ($\chi_q: 53.0 \pm 11.3, 46.3 \pm 7.6, 90.9 \pm 24.3$; $\chi_{q_{\mathrm{CR}}}: 47.5 \pm 10.1, 40.3 \pm 6.7, 73.0 \pm 18.3$, $p_{\mathrm{MWU}} = 0.13$). At matched $Z \approx 1530$ (`z=4`), $N=512$ ($N_s=3$) significantly exceeds $N=128$ ($\chi_q: 33.9 \pm 13.3, 36.6 \pm 7.0, 109.0 \pm 23.1$; $\chi_{q_{\mathrm{CR}}}: 30.7 \pm 11.8, 29.7 \pm 3.8, 97.8 \pm 23.6$, $p_{\mathrm{MWU}} = 0.024$), but $N=128 \to 256$ is flat and $N_s=3$ at $N=512$ remains modest.
   - **Narrowed cross-protocol conclusion:** Collective monotonic $N$-growth in drift-filtered $\chi_{AB}^{(q_{\mathrm{CR}}),\mathrm{in}}$ is robustly established over $N = 128\text{–}512$ in `LS` ($Z \approx 305\text{–}807$) and `CM` ($Z \approx 1535$), whereas continued `LS` growth beyond $N = 512$ at $c_w = 512$ and uniform monotonic growth across all three schemes at a single common pressure are **not** established.
3. **Waiting-time aging growth ($c_w = 16 \to 512$) rules out stationary harmonic phonons:** At $Z \approx 610\text{–}807$ (and $Z \approx 1535$ for `CM` $N=512$), $\chi_{AB}^{(q),\mathrm{in}}(c_w)$ grows $12\times\text{–}50\times$ (`LS` $N=512$: $2.1 \to 97.5$; `LS` $N=1024$: $1.9 \to 96.5$; `CM` $N=512$ at $Z \approx 1535$: $2.6 \to 74.8$) and drift-filtered $\chi_{AB}^{(q_{\mathrm{CR}}),\mathrm{in}}(c_w)$ grows $11\times\text{–}51\times$ (`LS` $N=512$: $1.6 \to 81.5$; `LS` $N=1024$: $1.7 \to 75.1$; `CM` $N=512$ at $Z \approx 1535$: $2.2 \to 66.6$).
4. **Decompression reversibility (full data ranges reported):** Decompressing aged clones ($c_w=512$) from $Z \ge 600$ back to $Z_{\mathrm{ref}} \approx 54\text{–}82$ yields $\langle\Delta_{ab}^{\mathrm{dec}}\rangle / \langle\Delta_{ab}^{\mathrm{ref}}\rangle \in [0.95, 1.32]$ ($q_{\mathrm{dec}}/q_{\mathrm{ref}} \in [0.94, 1.03]$) across all `LS` sizes $N=128\dots 2048$, $[0.77, 1.16]$ ($q_{\mathrm{dec}}/q_{\mathrm{ref}} \in [0.95, 1.06]$) across `MC` $N=128\dots 512$ (including `MC N=256`, $N_s=5$), and $[0.88, 1.26]$ ($q_{\mathrm{dec}}/q_{\mathrm{ref}} \in [0.81, 1.05]$) across `CM` $N=128\dots 512$, where `CM` transitions from partial irreversible aging at $Z \approx 260\text{–}625$ ($\mathrm{dec}/\mathrm{ref} = 1.23\text{–}1.55$, $q_{\mathrm{dec}}/q_{\mathrm{ref}} = 0.63\text{–}0.85$) to near-complete reversibility at $Z \ge 1520$ ($\mathrm{dec}/\mathrm{ref} = 0.88\text{–}1.20$, $q_{\mathrm{dec}}/q_{\mathrm{ref}} = 0.86\text{–}1.05$).
5. **Ultrametricity audit ($N_c = 24$, star-topology null) & structural/in-flight precursors:** Against an exact finite-$N_c$ Euclidean star-topology null ($d_{ab}^{\mathrm{star}} = \sqrt{r_a^2 + r_b^2}$), the apparent shuffled-null ultrametricity excess disappears in `LS` at $N=128$ ($\Delta K_{\mathrm{star}} = -0.006$ to $-0.041$ for $Z \ge 360$) and appears only intermittently in `MC` ($\Delta K_{\mathrm{star}} = +0.100 \pm 0.070$ at $Z=261$, $+0.075 \pm 0.092$ at $Z=1599$), leaving multi-level tree hierarchy unestablished. Meanwhile, in-flight perturbed `LS` compression shows smooth, non-sharpening contact-network Jaccard distance $D_c(Z_{\mathrm{split}})$ ($0.49\text{–}0.55 \to 0.06\text{–}0.07$), and static gap distributions exhibit the Wang–Pan–Jin incompressible non-contact gap plateau $F_{>0.1} \approx 0.392\text{–}0.406$ across $N=128\dots 1024$ for $Z \ge 103$ (vs. $0.420\text{–}0.425$ at $Z \approx 40\text{–}43$).

---

## 1. Literature Context & What Was Still Open

We inspected the listed primary sources directly plus follow-up literature through December 2026:
- **Charbonneau & Morse, *Phys. Rev. Lett.* 126, 088001 (2021) [`arXiv:2009.00492`]:** Introduced the strict-no-overlap gap-inflation + FIRE logarithmic-potential crunching scheme (`CM`, $\alpha=0.9, \tau=2$) for 3D 50:50 binary ($1:1.4$) and 4D–6D monodisperse hard spheres. Established $\phi_{J0}(\infty)=0.6487(7)$, $\phi_{\mathrm{on}}=0.5101(10)$, and an algorithmic slowdown $\phi_{G0}(\infty)=0.6468(9)$ marked by $\min(\langle h\rangle/h_{\min})$, FIRE step explosion, and a drop in contact-network distance $D_c$. Did not test alternative compression schemes, clone susceptibilities $\chi_{AB}(N)$, drift-filtered overlaps, ultrametricity, or decompression memory.
- **Liao, Berthier, Zhou & Xu, *PNAS* 120, e2218218120 (2023) [`arXiv:2209.10917`]:** Studied **2D** polydisperse hard disks at a **single size** $N=1024$ using **NPT Monte Carlo**, defining a dynamic Gardner crossover via $F(t_w)$, $\chi_{AB}(t_w)$, partial decompression memory, and $N_c=100$ heatmaps for aging preparations from $\phi_g = 0.600$. Left 3D hard spheres, finite-size scaling in $N$, and multi-protocol crunching open.
- **Royall et al., *Rev. Mod. Phys.* 96, 045003 (2024) [`arXiv:2305.02452`, Sec. XII.H, p. 56]:** Explicitly states that whether Gardner-like behavior emerges from crunching low-density configurations remains an open question.
- **Folena, Charbonneau, Morse, Díaz Hernández Rojas & Ricci-Tersenghi, *PNAS* 122, e2422096122 (2025) [`arXiv:2410.05784`]:** Solved volume-ascent jamming in the single-tracer random Lorentz gas, identifying a dynamical Gardner analogue persisting to $\hat{\phi}_{\mathrm{in}} = 0$ and flagging the multiparticle test as future work.
- **Wang, Pan & Jin [`arXiv:2410.23797`, Oct 2024]:** Found a static gap-distribution precursor of the Gardner transition (locking of incompressible non-contact gaps $F^>$) in swap-equilibrated ultrastable glasses ($p_{\mathrm{eq}} > p_{\mathrm{MCT}}$), not rapidly compressed dilute fluids.
- **Suryadevara, Casiulis & Martiniani, *PNAS* (2026) [`arXiv:2409.12113`]:** Showed that claimed fractality of soft-sphere basins of attraction was an optimizer artifact, motivating our strict zero-overlap verification, multi-protocol comparison, and step-size/rate convergence tests.

---

## 2. Model, Three Strict-No-Overlap Crunching Schemes, and Observables

### 2.1 System & Dilute Fluid Preparation
We simulate $N$ frictionless hard spheres ($N/2$ small of diameter $\sigma_S$, $N/2$ large of diameter $\sigma_L = 1.4\,\sigma_S$) in a periodic cubic box of side $L=1$, with $\phi = \frac{\pi}{12} N \sigma_S^3 (1 + 1.4^3)$ and mean diameter $\bar{\sigma} = 1.2\,\sigma_S$ obeying $\bar{\sigma}/L = \left(\frac{72\phi}{13\pi N}\right)^{1/3}$. Displacements are reported in units of $\bar{\sigma}$. Strict non-overlap requires $h_{ij} \equiv d_{ij}/(r_i + r_j) - 1 > 0$ for all pairs $i < j$. Initial fluid states at $\phi_{\mathrm{eq}} = 0.30$ are equilibrated by EDMD for $\ge 300$ collisions/particle followed by 25 NVT hard-sphere Metropolis MC sweeps.

### 2.2 Three Physically Distinct Crunching Protocols
1. **Scheme 1 (`LS`):** Exact Lubachevsky–Stillinger single-event-per-particle cell-list EDMD with uniform diameter growth rate $\gamma = \dot{\sigma}/\sigma$ (primary $\gamma = 0.10$; rate checks at $\gamma = 0.03, 0.30$), with periodic velocity rescaling to $k_B T = 1$ ($m=1$) and zero COM momentum.
2. **Scheme 2 (`MC`):** Iterative strict-no-overlap uniform inflation $\lambda = (1+h_{\min})/(1+\alpha_{\mathrm{MC}} h_{\min})$ ($\alpha_{\mathrm{MC}} = 0.50$) alternating with $n_{\mathrm{MC}} = 6$ sweeps of local random single-particle Metropolis displacements (step size auto-tuned to $30\text{–}48\%$ acceptance).
3. **Scheme 3 (`CM`):** Uniform inflation to $h_n' = \alpha h_n$ ($\alpha = 0.90$) followed by FIRE minimization of $U = \sum_{h_{ij}<c} [-\ln h_{ij} + (1+h_{ij})/c]$ (cutoff $c$: $3N$-th smallest gap) with strict overlap-rejection backtracking until $h_{\min} \ge h_{\mathrm{ref}}$ or $n_{\mathrm{FIRE}} = 3\tau N$ ($\tau=2$), with dilute-fluid regularization floor $h_{\mathrm{ref}} \ge 3\times 10^{-3}$ for $\phi < 0.55$.

Snapshots are captured when the instantaneous zero-growth EDMD virial reduced pressure $Z = P/(\rho k_B T)$ crosses $Z_{\mathrm{target}} \in \{40, 100, 250, 600, 1500, 4000\}$.

### 2.3 Clone Probing, Drift-Filtered Overlap, and Reproducibility Protocol
- **Thermal clone probing:** At each snapshot $(\phi, Z)$, $N_c$ clones ($N_c = 6\text{–}8$ for FSS/cross-protocol ensembles; $N_c = 24$ for ultrametricity) are spawned from identical coordinates with independent Maxwell–Boltzmann velocities ($k_B T = 1$) and evolved at constant volume ($\gamma=0$) via exact EDMD on the doubling schedule $c_w \in \{16, 32, 64, 128, 256, 512\}$ collisions/particle.
- **Lab-frame vs. drift-filtered (cage-relative) observables:** With COM-subtracted unwrapped separation $\mathbf{u}_i^{ab} = [(\mathbf{r}_i^a - \mathbf{r}_i^b) - \overline{(\mathbf{r}^a - \mathbf{r}^b)}]/\bar{\sigma}$ and first-shell cage-relative separation $\mathbf{u}_i^{ab,\mathrm{CR}} = \mathbf{u}_i^{ab} - \frac{1}{|\partial i|}\sum_{j\in\partial i}\mathbf{u}_j^{ab}$ ($\partial i$: initial neighbors within $1.45(r_i+r_j)$), we compute both unbounded squared distances ($\Delta_{ab,i} = |\mathbf{u}_i^{ab}|^2$, $\Delta_{ab,i}^{\mathrm{CR}} = |\mathbf{u}_i^{ab,\mathrm{CR}}|^2$) and **adaptive bounded Gaussian overlaps** in both frames:
  $$q_{ab,i} = \exp\!\left(-\frac{|\mathbf{u}_i^{ab}|^2}{2 a^2}\right),\; a = \sqrt{\Delta(c_w/2, c_w/2)}, \qquad q_{ab,i}^{\mathrm{CR}} = \exp\!\left(-\frac{|\mathbf{u}_i^{ab,\mathrm{CR}}|^2}{2 a_{\mathrm{CR}}^2}\right),\; a_{\mathrm{CR}} = \sqrt{\Delta_{\mathrm{CR}}(c_w/2, c_w/2)}.$$
  Cage-relative subtraction acts as a high-pass spatial filter ($\propto k^2$ as $k\to 0$), eliminating affine box-scale elastic/phonon shifts, while the bounded exponential suppresses single-particle rattler and localized-hop variance tails.
- **Within-sample clone susceptibility & uncertainty quantification:**
  $$\chi_{AB}^{(X),\mathrm{in}} = N_{\mathrm{eff}} \frac{\mathbb{E}_\alpha\left[\mathrm{Var}_{(a,b)|\alpha}(X_{ab})\right]}{\mathbb{E}_{\alpha,(a,b),i}\left[\mathrm{Var}(x_{ab,i})\right]}, \qquad X \in \{q_{ab}, q_{ab}^{\mathrm{CR}}, \Delta_{ab}^{\mathrm{CR}}, \Delta_{ab}^{\mathrm{bb}}, \Delta_{ab}\}.$$
  Bootstrap standard errors use 1,000 disorder-level resamples (`make_figures.py`). Because per-sample $\chi_q$ can be right-skewed at high $Z$, we additionally report **independent-seed replicate standard deviations** (`rep SD`), **leave-one-out** means excluding the largest sample (`LOO`), **per-sample medians**, maximum single-sample variance share, one-sided **Welch $t$-tests** across independent-seed replicates ($p_{\mathrm{rep}}$), and one-sided **Mann–Whitney $U$ tests** across pooled per-sample susceptibilities ($p_{\mathrm{MWU}}$), both against $N=128$ and across consecutive sizes (`summary_matched_pressure.csv`).
- **Spatial structure factor $S_{AB}^{(X)}(k)$**, **decompression reversibility** ($\Delta\phi = 0.020$, $200$ collisions/particle), **ultrametricity with exact finite-$N_c$ Euclidean star-topology null** ($d_{ab}^{\mathrm{star}} = \sqrt{r_a^2 + r_b^2}$), and **in-flight perturbed compression branching** follow the exact definitions implemented in `hs_gardner.cpp`.
- **Compiler, hardware, and chaotic EDMD reproducibility audit:** All reference simulations in `data/` were compiled with `g++ 11.4.0 -O3 -march=native -std=c++17` on x86_64 AMD EPYC 7302 (AVX2+FMA) and verified clean under `-fsanitize=address,undefined`. Because hard-sphere EDMD is exponentially chaotic, any 1-ULP floating-point difference (such as compiling without `-march=native` / FMA, changing CPU ISA, or using a different `libstdc++` version) causes trajectories from the same seed to diverge exponentially into an independent statistical realization. Compiling the identical source with `g++ 11.4.0 -O3 -std=c++17` (no `-march=native`, saved in `data/CTRL_LS_N128_O3_noNative_pairs.csv`, 16 samples, seed `1001`) confirms this directly: it agrees closely at $c_w=16$ (`3.36, 2.68, 2.25, 1.89, 1.67, 1.66` vs. native `3.09, 2.88, 2.18, 1.93, 1.87, 2.02`), and at $c_w=512$ yields an independent realization (`12.2, 33.0, 35.9, 36.8, 27.0, 23.6` vs. native `13.1, 39.2, 33.9, 33.6, 34.8, 26.7`) fully consistent with the independent-seed replicate spread below (Section 4.1).

---

## 3. Benchmarks & Validation Against Known Results

### 3.1 Equilibrium Fluid Equation of State (BMCSL)
EDMD virial reduced pressure $Z_{\mathrm{EDMD}}$ at $N=256$ (`./hs_gardner bench_eos 256 42`, `g++ 11.4.0 -O3 -march=native -std=c++17` on AMD EPYC 7302) matches the exact BMCSL equation of state to $0.51\%\text{–}1.21\%$ with strictly positive gaps (and within $0.02\%\text{–}0.78\%$ without `-march=native`):

| $\phi_{\mathrm{eq}}$ | $Z_{\mathrm{EDMD}}$ | $Z_{\mathrm{BMCSL}}$ | Relative error | $h_{\min}$ |
|---:|---:|---:|---:|---:|
| 0.20 | 2.3561 | 2.3418 | $+0.61\%$ | $2.40\times 10^{-4}$ |
| 0.30 | 3.8462 | 3.8265 | $+0.51\%$ | $3.14\times 10^{-4}$ |
| 0.40 | 6.6616 | 6.6107 | $+0.77\%$ | $3.94\times 10^{-4}$ |
| 0.48 | 10.9254 | 10.7953 | $+1.21\%$ | $3.50\times 10^{-5}$ |

### 3.2 Reproduction of Charbonneau & Morse (`2009.00492`) Onset & Algorithmic Slowdown
At $N=128$ (`CM`, $\alpha=0.90, \tau=2.0$, $N_s=4$ per $\phi_{\mathrm{eq}}$; `bench_cm_onset_N128.csv`, reproduced bit-for-bit), $\phi_J(\phi_{\mathrm{eq}})$ is flat below $\phi_{\mathrm{on}} \approx 0.50$ and rises above it, while $\phi_G^{\mathrm{rat}} = \arg\min(\langle h\rangle_{3N}/h_{\min})$ and $\phi_G^{\mathrm{cap}}$ coincide to $\sim 10^{-3}$:

| $\phi_{\mathrm{eq}}$ | $\phi_J$ (`CM`, $N=128$) | $\phi_G^{\mathrm{rat}}$ | $\phi_G^{\mathrm{cap}}$ | $z_{\mathrm{eff}}$ (non-rattler) |
|---:|---:|---:|---:|---:|
| 0.15 | $0.6385 \pm 0.0012$ | 0.6256 | 0.6253 | 5.61 |
| **0.30** | **$0.6345 \pm 0.0033$** | **0.6217** | **0.6232** | **5.57** |
| 0.45 | $0.6343 \pm 0.0019$ | 0.6238 | 0.6226 | 5.56 |
| 0.50 | $0.6389 \pm 0.0017$ | 0.6282 | 0.6284 | 5.60 |
| 0.54 | $0.6435 \pm 0.0020$ | 0.6337 | 0.6333 | 5.59 |
| 0.56 | $0.6493 \pm 0.0021$ | 0.6358 | 0.6360 | 5.33 |

Optimizer invariance at $N=128, \phi_{\mathrm{eq}}=0.30$ (`bench_cm_*.csv`): varying $\alpha \in \{0.85, 0.90, 0.95\}$ gives $\phi_J = 0.6318 \pm 0.0038$, $0.6345 \pm 0.0033$, $0.6372 \pm 0.0017$ with $\phi_G^{\mathrm{rat}} \approx \phi_G^{\mathrm{cap}} \in [0.620, 0.625]$ and $z_{\mathrm{eff}} = 5.57\text{–}5.74$; varying $\tau \in \{1.0, 2.0, 4.0\}$ shifts $\phi_J$ smoothly $0.6363 \to 0.6345 \to 0.6428$ with strict non-overlap ($h_{\min} \sim 1\text{–}7\times 10^{-10} > 0$).

---

## 4. Main Results

### 4.1 Independent-Seed Replicate Audit & Finite-Size Scaling in `LS` ($N = 128\text{–}512$ Established; $N = 1024$ & $2048$ Inconclusive Beyond $N = 512$)

To test whether finite-size growth in `LS` ($\gamma=0.10, \phi_{\mathrm{eq}}=0.30, c_w=512$) exceeds run-to-run statistical fluctuations, we ran **independent-seed replicate ensembles** across $N \in \{128, 256, 512, 1024\}$ (`summary_replicates.csv`, per-sample files `data/LS_N*_r*_pairs.csv`), including **10 independent replicates ($N_s = 20$ samples)** at $N = 1024$ (`r1`–`r10`, seeds `4001`–`4901`). Note that `LS_N128_r1` (16 samples, seed `1001`, `Nc=8`) reproduces the original `table_LS_N128.csv` bit-for-bit on all existing columns while adding drift-filtered $\chi_{AB}^{(q_{\mathrm{CR}}),\mathrm{in}}$ and $S_{AB}^{(q_{\mathrm{CR}})}(k)$.

**Independent-seed replicate breakdown at $Z \approx 40\text{–}43$ (`z=0`), $Z \approx 300\text{–}344$ (`z=2`), $Z \approx 701\text{–}807$ (`z=3`), and $Z \approx 2017\text{–}2691$ (`z=4`):**

| Size ($N_s$/rep) | Replicate (seed) | `z=0` ($Z\approx 41$): $\chi_q$ / $\chi_{q_{\mathrm{CR}}}$ | `z=2` ($Z\approx 320$): $\chi_q$ / $\chi_{q_{\mathrm{CR}}}$ | `z=3` ($Z\approx 750$): $\chi_q$ / $\chi_{q_{\mathrm{CR}}}$ | `z=4` ($Z\approx 2200$): $\chi_q$ / $\chi_{q_{\mathrm{CR}}}$ |
|---|---|---:|---:|---:|---:|
| $N=128$ (`16`) | `r1` (`1001`, exact orig.) | 13.1 / 11.1 | 33.9 / 30.9 | 33.6 / 30.6 | 34.8 / 31.2 |
| $N=128$ (`16`) | `r2` (`1101`) | 13.2 / 11.2 | 28.6 / 25.0 | 35.4 / 31.8 | 19.7 / 16.8 |
| $N=128$ (`16`) | `r3` (`1201`) | 14.8 / 12.8 | 33.5 / 31.0 | 37.8 / 34.2 | 30.9 / 28.7 |
| $N=128$ (`16`) | `CTRL -O3` (no `-march=native`) | 12.2 / — | 35.9 / — | 36.8 / — | 27.0 / — |
| $N=256$ (`5`) | `r1` (`2001`) | 10.5 / 10.7 | 36.4 / 33.2 | 42.7 / 38.8 | 41.1 / 35.2 |
| $N=256$ (`5`) | `r2` (`2101`) | 13.4 / 12.0 | 56.6 / 45.0 | 54.2 / 44.8 | 41.9 / 37.2 |
| $N=256$ (`5`) | `r3` (`2201`) | 10.8 / 8.5 | 40.2 / 33.9 | 53.1 / 48.0 | 33.6 / 25.5 |
| $N=512$ (`3`) | `r1` (`3001`) | 13.2 / 9.7 | 65.1 / 53.2 | 118.0 / 97.7 | 57.8 / 46.4 |
| $N=512$ (`3`) | `r2` (`3101`) | 15.2 / 11.8 | 58.9 / 47.3 | 89.8 / 75.7 | 41.7 / 32.9 |
| $N=512$ (`3`) | `r3` (`3201`) | 8.9 / 7.8 | 57.9 / 48.4 | 85.9 / 72.1 | 28.0 / 22.3 |
| $N=1024$ (`2`) | `r1` (`4001`) | 8.5 / 7.8 | 48.6 / 45.4 | 148.9 / 111.0 | 94.0 / 76.6 |
| $N=1024$ (`2`) | `r2` (`4101`) | 21.5 / 14.2 | 73.3 / 61.9 | 79.3 / 62.5 | 12.3 / 9.1 |
| $N=1024$ (`2`) | `r3` (`4201`) | 28.6 / 21.5 | 101.8 / 85.5 | 26.5 / 19.8 | 50.3 / 38.1 |
| $N=1024$ (`2`) | `r4` (`4301`) | 15.7 / 8.5 | 99.8 / 86.6 | 161.0 / 120.1 | 66.1 / 49.4 |
| $N=1024$ (`2`) | `r5` (`4401`) | 16.1 / 13.0 | 71.3 / 62.3 | 46.0 / 36.3 | 66.7 / 52.8 |
| $N=1024$ (`2`) | `r6` (`4501`) | 12.6 / 7.1 | 146.0 / 113.3 | 77.2 / 57.2 | 38.1 / 31.2 |
| $N=1024$ (`2`) | `r7` (`4601`) | 14.0 / 10.1 | 35.0 / 31.6 | 53.5 / 40.3 | 61.0 / 53.7 |
| $N=1024$ (`2`) | `r8` (`4701`) | 16.9 / 15.2 | 79.8 / 61.3 | 138.4 / 109.5 | 34.6 / 27.9 |
| $N=1024$ (`2`) | `r9` (`4801`) | 19.3 / 15.4 | 73.9 / 61.7 | 109.9 / 88.8 | 57.5 / 37.6 |
| $N=1024$ (`2`) | `r10` (`4901`) | 12.2 / 10.5 | 77.6 / 59.0 | 110.2 / 100.3 | 71.2 / 56.6 |

**Pooled `LS` finite-size summary (`table_LS_N*.csv`, `summary_matched_pressure.csv`; `fig1_fss_collective.png`):**

| $N$ ($N_s$, reps, $L/\bar{\sigma}$) | `z=0` ($Z\approx 40\text{–}43$): $\chi_q$ / $\chi_{q_{\mathrm{CR}}}$ / $\chi_{\mathrm{CR}}$ | `z=2` ($Z\approx 300\text{–}344$): $\chi_q$ / $\chi_{q_{\mathrm{CR}}}$ | `z=3` ($Z\approx 701\text{–}807$): $\chi_q$ / $\chi_{q_{\mathrm{CR}}}$ / $\chi_{\mathrm{CR}}$ | `z=0` NVE control: $S_{AB}^{(q)}(k_{\min})$ / $S_{AB}^{(q_{\mathrm{CR}})}(k_{\min})$ |
|---|---:|---:|---:|---:|
| 128 (`48`, 3 reps, $4.83$) | $13.7 \pm 1.0$ / $11.7 \pm 0.8$ / $4.1 \pm 0.3$ | $32.0 \pm 2.5$ / $29.0 \pm 2.4$ | $35.7 \pm 3.4$ / $32.3 \pm 3.3$ / $11.9 \pm 1.3$ | $3.22$ / $3.56$ |
| 256 (`15`, 3 reps, $6.08$) | $11.5 \pm 1.0$ / $10.4 \pm 1.1$ / $4.3 \pm 0.6$ | $44.9 \pm 4.4$ / $37.7 \pm 3.5$ | $50.4 \pm 3.9$ / $44.0 \pm 4.0$ / $5.5 \pm 1.4$ | $5.32$ / $5.66$ |
| 512 (`9`, 3 reps, $7.65$) | $12.4 \pm 1.7$ / $9.8 \pm 1.4$ / $4.7 \pm 0.6$ | $60.7 \pm 7.9$ / $49.6 \pm 6.4$ | $97.5 \pm 8.9$ / $81.5 \pm 7.1$ / $12.6 \pm 3.6$ | $6.44$ / $6.53$ |
| 1024 (`20`, 10 reps, $9.64$) | $16.6 \pm 2.0$ / $12.3 \pm 1.6$ / $5.4 \pm 0.6$ | $81.4 \pm 9.9$ / $67.1 \pm 8.0$ | $96.5 \pm 16.5$ / $75.1 \pm 12.6$ / $12.0 \pm 2.3$ | $10.31$ / $9.71$ |
| 2048 (`2`, orig. summary, $12.13$) | $16.8 \pm 3.6$ / — / $6.0 \pm 0.3$ | $55.1 \pm 3.5$ / — | $129.7 \pm 11.3$ / — / $14.3 \pm 1.7$ | $17.64$ / — |

**Key quantitative findings from Section 4.1:**
- **Established monotonic growth over $N = 128 \to 256 \to 512$:** At `z=3` ($Z \approx 744\text{–}807$), every independent replicate at $N=512$ ($\chi_q \in [85.9, 118.0]$, $\chi_{q_{\mathrm{CR}}} \in [72.1, 97.7]$; LOO $93.4 / 77.6$, median $106.4 / 86.3$, max single-sample share $16.5\%$) exceeds every replicate at $N=256$ ($\chi_q \in [42.7, 54.2]$, $\chi_{q_{\mathrm{CR}}} \in [38.8, 48.0]$; LOO $48.4 / 41.4$, median $46.4 / 41.3$), which in turn exceeds every replicate at $N=128$ ($\chi_q \in [33.6, 37.8]$, $\chi_{q_{\mathrm{CR}}} \in [30.6, 34.2]$; LOO $33.4 / 30.0$, median $30.1 / 28.5$). Both consecutive steps are statistically significant in both per-sample Mann–Whitney $U$ and replicate Welch $t$-tests ($256>128$: $p_{\mathrm{MWU}} = 0.0028/0.0050$, $p_{\mathrm{rep}} = 0.024/0.018$; $512>256$: $p_{\mathrm{MWU}} = 0.00052/0.00034$, $p_{\mathrm{rep}} = 0.015/0.016$; $512>128$: $p_{\mathrm{MWU}} = 4.7\times 10^{-6} / 5.7\times 10^{-6}$, $p_{\mathrm{rep}} = 0.012/0.012$). At `z=2` ($Z \approx 305\text{–}344$), $N=512$ also strongly exceeds $N=128$ ($p_{\mathrm{MWU}} = 0.00062/0.0017$, $p_{\mathrm{rep}} = 0.00038/0.00080$), whereas `z=0` ($Z \approx 40\text{–}43$) is flat ($p_{\mathrm{MWU}} \ge 0.17$, $p_{\mathrm{rep}} \ge 0.080$).
- **$N = 1024$ ($N_s = 20$, 10 replicates) is inconclusive for further growth beyond $N = 512$ at fixed $c_w = 512$:** In the earlier 4-sample ensemble (`r1`–`r2`), one sample (`r1` sample 0, $\chi_q = 221.8$) carried $57.3\%$ of `q_ab_var_in` at `z=3`, leaving a leave-one-out mean ($68.5$) below $N=512$. Adding 16 new independent samples across 8 new replicates (`r3`–`r10`, total $N_s=20$, 10 replicates) reduces the maximum single-sample share to $16.9\%$ (`z=3`) and $15.7\%$ (`z=2`) and confirms that growth beyond $N = 512$ does **not** resolve at $c_w = 512$:
  - At `z=3` ($Z \approx 701$), pooled $\chi_q = 96.5 \pm 16.5$ (rep SD $45.9$, LOO $85.8$, median $55.2$) and $\chi_{q_{\mathrm{CR}}} = 75.1 \pm 12.6$ (rep SD $35.8$, LOO $68.0$, median $47.4$) remain strongly elevated above $N=128$ ($p_{\mathrm{MWU}} = 1.0\times 10^{-5} / 0.00025$, $p_{\mathrm{rep}} = 0.0013/0.0023$) but sit at or below $N=512$ ($1024>512$: $p_{\mathrm{MWU}} = 0.89/0.93$, $p_{\mathrm{rep}} = 0.56/0.69$). Rather than uniform growth, the 20-sample distribution at $N=1024, Z \approx 701, c_w=512$ is strongly intermittent/right-skewed (4/20 samples reaching $\chi_q \approx 162\text{–}249$, while the median stays at $55.2$).
  - At `z=2` ($Z \approx 300$), pooled $\chi_q = 81.4 \pm 9.9$ (LOO $72.7$, median $72.6$) and $\chi_{q_{\mathrm{CR}}} = 67.1 \pm 8.0$ (LOO $60.5$, median $61.4$) are strongly above $N=128$ ($p_{\mathrm{MWU}} \le 1.1\times 10^{-7}$, $p_{\mathrm{rep}} \le 0.00033$) and exceed $N=512$ in replicate means (Welch $p_{\mathrm{rep}} = 0.035/0.022$), but per-sample rank separation above $N=512$ does not reach significance ($p_{\mathrm{MWU}} = 0.115/0.115$).
  - At `z=4` ($Z \approx 2045$), the expanded $N=1024$ ensemble ($\chi_q = 57.0 \pm 6.4$, $\chi_{q_{\mathrm{CR}}} = 44.7 \pm 5.2$) separates above $N=128$ ($p_{\mathrm{MWU}} = 1.0\times 10^{-4}/0.00076$, $p_{\mathrm{rep}} = 0.0050/0.020$) but does not separate from $N=512$ ($p_{\mathrm{MWU}} = 0.26/0.22$, $p_{\mathrm{rep}} = 0.15/0.17$).
- **Sub-power-law bending beyond $N=512$ & confound checks:** Fitting the established $N=128\text{–}512$ range at `z=3` yields $\chi_q \propto N^{0.73}$ ($\chi_{q_{\mathrm{CR}}} \propto N^{0.67}$), which extrapolates to $\chi_q \approx 153$ ($\chi_{q_{\mathrm{CR}}} \approx 123$) at $N=1024$ and $\chi_q \approx 253$ at $N=2048$ (fitting $N=128\text{–}1024$ gives $\chi_q \propto N^{0.53}$, predicting $160$ at $N=2048$), both overpredicting observed $N=1024$ ($96.5 \pm 16.5$) and the 2-sample $N=2048$ summary ($129.7 \pm 11.3$). Pure power-law scaling is therefore **not** established beyond $N=512$. Two additional checks confirm that the `N=1024` plateau at `z=3` is not an artifact of pair sharing or snapshot-pressure variation: (i) strictly independent disjoint-pair susceptibilities reproduce the identical $N=128 \to 256 \to 512$ growth and $N=1024$ plateau ($\chi_{q_{\mathrm{CR}}}^{\mathrm{disj}} = 33.5 \pm 5.1 \to 51.7 \pm 7.7 \to 76.0 \pm 18.8$ vs. $77.7 \pm 18.3$ at $N=1024$), and (ii) within `LS N=1024` at `z=3` ($N_s=20$), per-sample $\chi_q$ is uncorrelated with $Z_{\mathrm{snap}}$ (Spearman $\rho = -0.059$, $p = 0.81$; the $Z_{\mathrm{snap}} \ge 700$ half at mean $Z=736$ gives $\chi_q = 94.8$ vs. $98.2$ for $Z_{\mathrm{snap}} < 700$).
- **Why unbounded $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$ flattened while bounded $\chi_{AB}^{(q_{\mathrm{CR}}),\mathrm{in}}$ grows:** Unbounded $\Delta_{ab,i}^{\mathrm{CR}}$ is dominated by rare high-displacement tail particles (inflating $\mathrm{Var}_i$), pinning $\chi_{\mathrm{CR}}$ around $5.5\text{–}14.3$ across $N$ at `z=3`, whereas bounded drift-filtered $q_{ab,i}^{\mathrm{CR}}$ removes affine drift *and* tames heavy tails, retaining $78\text{–}90\%$ of $\chi_q$ and its full $N=128\text{–}512$ growth (`fig1_fss_collective.png`, Panel b).
- **NVE hydrodynamic confound persists in $S_{AB}^{(q_{\mathrm{CR}})}(k_{\min})$ at $Z \approx 40\text{–}43$:** Both $S_{AB}^{(q)}(k_{\min})$ ($3.22 \to 10.31$) and $S_{AB}^{(q_{\mathrm{CR}})}(k_{\min})$ ($3.56 \to 9.71$) grow with $N$ already at $Z \approx 40\text{–}43$ (due to NVE shear-strain heterogeneity and supercooled dynamical heterogeneity at $\phi \approx 0.606 > \phi_{\mathrm{MCT}}$), matching or exceeding their $Z \approx 750$ values. We therefore exclude NVE $S_{AB}(k)$ as a standalone Gardner correlation-length estimator.

![Figure 1: LS finite-size scaling of lab-frame chi_q, drift-filtered bounded chi_qCR vs unbounded chi_CR, and independent-seed replicate spread](fig1_fss_collective.png)

### 4.2 Waiting-Time Aging Growth $\chi_{AB}(c_w)$ Rules Out Stationary Phonons

Stationary harmonic phonons equilibrate within $O(L/c_s) \sim 10$ collisions/particle. Across all sizes and schemes, both $\chi_{AB}^{(q),\mathrm{in}}(c_w)$ and drift-filtered $\chi_{AB}^{(q_{\mathrm{CR}}),\mathrm{in}}(c_w)$ grow steeply by **$11\times\text{–}51\times$** between $c_w = 16$ and $c_w = 512$ (`fig4_gaps_convergence.png`, Panel b):

| Ensemble ($Z$, $N_s$) | $c_w=16$: $\chi_q$ / $\chi_{q_{\mathrm{CR}}}$ | $c_w=64$ | $c_w=128$ | $c_w=256$ | $c_w=512$ | Growth ($16\to 512$) |
|---|---:|---:|---:|---:|---:|---:|
| `LS` $N=128$ ($Z=807$, `48`) | 1.9 / 1.6 | 7.6 / 6.5 | 12.9 / 11.3 | 26.9 / 23.9 | **35.7 / 32.3** | **$19\times$ / $20\times$** |
| `LS` $N=256$ ($Z=751$, `15`) | 1.8 / 1.5 | 6.7 / 5.8 | 13.3 / 11.5 | 28.1 / 23.8 | **50.4 / 44.0** | **$28\times$ / $29\times$** |
| `LS` $N=512$ ($Z=744$, `9`) | 2.1 / 1.6 | 7.8 / 6.1 | 18.1 / 14.3 | 59.2 / 48.4 | **97.5 / 81.5** | **$46\times$ / $51\times$** |
| `LS` $N=1024$ ($Z=701$, `20`) | 1.9 / 1.7 | 7.0 / 5.4 | 17.4 / 13.0 | 47.4 / 36.6 | **96.5 / 75.1** | **$50\times$ / $44\times$** |
| `MC` $N=256$ ($Z=611$, `5`) | 2.0 / 1.4 | 7.6 / 6.5 | 15.4 / 13.0 | 40.2 / 31.0 | **46.3 / 40.3** | **$23\times$ / $29\times$** |
| `CM` $N=256$ ($Z=614$, `6`) | 3.6 / 3.3 | 5.1 / 5.0 | 14.2 / 12.4 | 32.8 / 27.5 | **43.9 / 36.5** | **$12\times$ / $11\times$** |
| `CM` $N=512$ ($Z=1535$, `6`) | 2.6 / 2.2 | 8.6 / 5.7 | 18.5 / 13.9 | 53.3 / 39.0 | **74.8 / 66.6** | **$29\times$ / $30\times$** |

### 4.3 Matched-Pressure Cross-Protocol Comparison Across `LS`, `MC`, and `CM`

Figure 2 (`fig2_cross_protocol.png`, Panels a–b) and the table below compare sizes strictly at **matched pressure bins** (`summary_matched_pressure.csv`), reporting both $\chi_{AB}^{(q),\mathrm{in}}$ and drift-filtered $\chi_{AB}^{(q_{\mathrm{CR}}),\mathrm{in}}$ without cherry-picking peaks across different pressures:

| Scheme ($N$, $N_s$) | `z=0` ($Z\approx 40\text{–}43$): $\chi_q$ / $\chi_{q_{\mathrm{CR}}}$ | `z=3` ($Z\approx 605\text{–}807$): $\chi_q$ / $\chi_{q_{\mathrm{CR}}}$ ($p_{\mathrm{MWU}}^{q_{\mathrm{CR}}}$ vs 128) | `z=4` ($Z\approx 1525\text{–}2691$): $\chi_q$ / $\chi_{q_{\mathrm{CR}}}$ ($p_{\mathrm{MWU}}^{q_{\mathrm{CR}}}$ vs 128) | $Z_{\mathrm{end}}/Z_{\mathrm{snap}}$ (`z=4`) | $\phi_J$ |
|---|---:|---:|---:|---:|---:|
| `LS` ($128$, `48`) | $13.7 \pm 1.0$ / $11.7 \pm 0.8$ | $35.7 \pm 3.4$ / $32.3 \pm 3.3$ (ref) | $29.1 \pm 3.5$ / $26.2 \pm 3.0$ (ref) | 0.67 | 0.6468 |
| `LS` ($256$, `15`) | $11.5 \pm 1.0$ / $10.4 \pm 1.1$ | $50.4 \pm 3.9$ / $44.0 \pm 4.0$ ($0.0050$) | $39.2 \pm 8.2$ / $33.2 \pm 7.3$ ($0.246$) | 0.76 | 0.6483 |
| `LS` ($512$, `9`) | $12.4 \pm 1.7$ / $9.8 \pm 1.4$ | **$97.5 \pm 8.9$ / $81.5 \pm 7.1$ ($<10^{-5}$)** | $43.5 \pm 5.7$ / $34.5 \pm 5.4$ ($0.031$) | 0.76 | 0.6503 |
| `LS` ($1024$, `20`) | $16.6 \pm 2.0$ / $12.3 \pm 1.6$ | $96.5 \pm 16.5$ / $75.1 \pm 12.6$ ($0.00025$; vs 512: $0.93$) | $57.0 \pm 6.4$ / $44.7 \pm 5.2$ ($0.00076$; vs 512: $0.22$) | 0.84 | 0.6512 |
| `MC` ($128$, `6`) | $18.5 \pm 3.0$ / $17.4 \pm 3.0$ | $53.0 \pm 11.3$ / $47.5 \pm 10.1$ (ref) | $33.9 \pm 13.3$ / $30.7 \pm 11.8$ (ref) | 0.39 | 0.6427 |
| `MC` ($256$, `5`) | $32.2 \pm 13.6$ / $22.8 \pm 9.4$ | $46.3 \pm 7.6$ / $40.3 \pm 6.7$ ($0.669$) | $36.6 \pm 7.0$ / $29.7 \pm 3.8$ ($0.089$) | 0.58 | 0.6485 |
| `MC` ($512$, `3`) | $13.5 \pm 2.1$ / $11.3 \pm 1.8$ | $90.9 \pm 24.3$ / $73.0 \pm 18.3$ ($0.131$) | $109.0 \pm 23.1$ / $97.8 \pm 23.6$ ($0.024$) | 0.68 | 0.6516 |
| `CM` ($128$, `8`) | $4.6 \pm 1.0$ / $4.4 \pm 0.8$ | $41.5 \pm 9.0$ / $36.7 \pm 8.3$ (ref) | $16.3 \pm 2.7$ / $15.9 \pm 2.8$ (ref) | 0.41 | 0.6356 |
| `CM` ($256$, `6`) | $3.5 \pm 0.6$ / $3.3 \pm 0.7$ | $43.9 \pm 9.5$ / $36.5 \pm 8.4$ ($0.377$) | **$36.0 \pm 4.3$ / $30.8 \pm 3.7$ ($0.0023$)** | 0.52 | 0.6370 |
| `CM` ($512$, `6`, 2 reps) | $4.5 \pm 1.0$ / $3.3 \pm 0.6$ | $54.7 \pm 11.9$ / $46.1 \pm 11.2$ ($0.173$) | **$74.8 \pm 10.3$ / $66.6 \pm 9.3$ ($0.00033$)** | 0.55 | 0.6396 |

**Honest cross-protocol assessment:**
1. **`LS` and `CM` both exhibit statistically significant monotonic $N$-growth over $N = 128\text{–}512$ in drift-filtered $\chi_{AB}^{(q_{\mathrm{CR}}),\mathrm{in}}$, at protocol-specific matched pressures:** `LS` grows cleanly over $N = 128 \to 256 \to 512$ at $Z \approx 305\text{–}807$ (`z=2, 3`, $p_{\mathrm{MWU}} < 10^{-5}$ at `z=3`, with $N=1024$ inconclusive for further growth beyond $N=512$ at $c_w=512$), whereas lower-jamming athermal `CM` ($\phi_J \approx 0.636\text{–}0.640$) undergoes strong irreversible aging at $Z \approx 620$ (`z=3`, where growth is not resolved, $p=0.17$) and instead exhibits clean $>4\times$ monotonic growth over $N = 128 \to 256 \to 512$ at matched $Z \approx 1535$ (`z=4`, $15.9 \to 30.8 \to 66.6$, $p_{\mathrm{MWU}} = 0.00033$, consecutive $512>256$ $p_{\mathrm{MWU}} = 0.013$, confirmed in both independent `CM N=512` replicates: `r1` $79.3 \pm 11.2$, `r2` $50.7 \pm 8.9$), coinciding with `CM`'s transition to decompression reversibility across $\phi_G^{\mathrm{CM}}$.
2. **`MC` growth is only partially resolved:** At matched $Z \approx 610$ (`z=3`), $N$-growth is not statistically established ($p_{\mathrm{MWU}} = 0.13$); at matched $Z \approx 1530$ (`z=4`), $N=512$ ($N_s=3$) significantly exceeds $N=128$ ($p_{\mathrm{MWU}} = 0.024$), but $N=128 \to 256$ is flat ($30.7 \to 29.7$) and larger $N_s$ at $N=512$ is needed. We therefore narrow our claim: **drift-filtered collective monotonic $N$-growth is established over $N = 128\text{–}512$ in `LS` ($Z \approx 305\text{–}807$) and `CM` ($Z \approx 1535$), whereas growth beyond $N=512$ in `LS` at $c_w=512$ and uniform monotonic growth across all three schemes at a single common pressure are not established.**

![Figure 2: Matched-pressure cross-protocol drift-filtered susceptibility across LS, MC, CM and decompression reversibility](fig2_cross_protocol.png)

### 4.4 Decompression Reversibility: Separating Reversible Gardner Sub-Caging from Irreversible Aging

Decompressing aged clones ($c_w = 512$) by $\Delta\phi = 0.020$ back to $Z_{\mathrm{ref}} \approx 47\text{–}82$ (`fig2_cross_protocol.png`, Panel c; `summary_decomp.csv`, reporting **all** system sizes including `MC N=256` with $N_s=5$):

| Scheme ($N$, $N_s$) | `z=2` ($Z\approx 253\text{–}354$): $\Delta^{\mathrm{dec}}/\Delta^{\mathrm{ref}}$ | `z=3` ($Z\approx 605\text{–}795$): $\Delta^{\mathrm{dec}}/\Delta^{\mathrm{ref}}$ | `z=4` ($Z\approx 1521\text{–}2845$): $\Delta^{\mathrm{dec}}/\Delta^{\mathrm{ref}}$ | `z=5` ($Z\approx 4058\text{–}6900$): $\Delta^{\mathrm{dec}}/\Delta^{\mathrm{ref}}$ | $q_{\mathrm{dec}}/q_{\mathrm{ref}}$ (`z=3..5` range) |
|---|---:|---:|---:|---:|---:|
| `LS` ($128$, `16`) | $1.13 \pm 0.11$ | $1.03 \pm 0.11$ | $1.02 \pm 0.04$ | $1.12 \pm 0.09$ | $0.98\text{–}1.03$ |
| `LS` ($256$, `5`) | $0.89 \pm 0.09$ | $1.18 \pm 0.21$ | $1.17 \pm 0.14$ | $1.32 \pm 0.29$ | $0.95\text{–}0.98$ |
| `LS` ($512$, `3`) | $1.11 \pm 0.07$ | $0.95 \pm 0.12$ | $1.05 \pm 0.03$ | $0.98 \pm 0.11$ | $0.94\text{–}1.03$ |
| `LS` ($1024$, `2`) | $1.25 \pm 0.29$ | $1.03 \pm 0.03$ | $1.20 \pm 0.03$ | $1.05 \pm 0.20$ | $0.98\text{–}1.02$ |
| `LS` ($2048$, `2`, orig.) | $0.99 \pm 0.01$ | $0.97 \pm 0.06$ | $1.04 \pm 0.08$ | $1.07 \pm 0.04$ | $0.98\text{–}1.00$ |
| `MC` ($128$, `6`) | $1.30 \pm 0.20$ | $1.06 \pm 0.20$ | $0.88 \pm 0.11$ | $1.16 \pm 0.12$ | $0.99\text{–}1.06$ |
| `MC` ($256$, `5`) | $0.91 \pm 0.06$ | $0.77 \pm 0.13$ | $0.97 \pm 0.16$ | $1.07 \pm 0.12$ | $0.95\text{–}1.03$ |
| `MC` ($512$, `3`) | $1.10 \pm 0.15$ | $1.07 \pm 0.08$ | $1.11 \pm 0.03$ | $1.02 \pm 0.02$ | $0.99\text{–}1.06$ |
| `CM` ($128$, `8`) | $1.45 \pm 0.11$ | $1.23 \pm 0.09$ | $1.13 \pm 0.14$ | $1.20 \pm 0.13$ | $0.82\text{–}0.94$ |
| `CM` ($256$, `6`) | $1.30 \pm 0.10$ | $1.26 \pm 0.08$ | $1.17 \pm 0.06$ | $0.88 \pm 0.04$ | $0.81\text{–}1.01$ |
| `CM` ($512$, `3`) | $1.55 \pm 0.03$ | $1.24 \pm 0.10$ | $0.96 \pm 0.04$ | $1.05 \pm 0.02$ | $0.85\text{–}1.05$ |

Across all rows at $Z \ge 600$ (`z=3..5`), `LS` spans $\Delta^{\mathrm{dec}}/\Delta^{\mathrm{ref}} \in [0.95, 1.32]$ ($q_{\mathrm{dec}}/q_{\mathrm{ref}} \in [0.94, 1.03]$) and `MC` spans $[0.77, 1.16]$ ($q_{\mathrm{dec}}/q_{\mathrm{ref}} \in [0.95, 1.06]$), showing largely reversible sub-caging within finite-sample uncertainty. In `CM`, irreversible aging is substantial at $Z \approx 260\text{–}625$ ($\Delta^{\mathrm{dec}}/\Delta^{\mathrm{ref}} = 1.23\text{–}1.55$, $q_{\mathrm{dec}}/q_{\mathrm{ref}} = 0.63\text{–}0.85$) before crossing over to reversible memory at $Z \ge 1520$ ($\Delta^{\mathrm{dec}}/\Delta^{\mathrm{ref}} = 0.88\text{–}1.20$, $q_{\mathrm{dec}}/q_{\mathrm{ref}} = 0.86\text{–}1.05$), directly mirroring the pressure where `CM` develops strong collective $N$-growth.

### 4.5 Ultrametricity Audit ($N_c = 24$ Clones): Shuffled Null vs. Exact Euclidean Star-Topology Null

Measuring $K_{\mathrm{norm}} = \langle (d_{\max}-d_{\mathrm{med}})/(d_{\max}-d_{\min})\rangle$ over all $\binom{24}{3} = 2024$ clone triples per sample (`summary_um.csv`) shows a pronounced drop in $K_{\mathrm{norm}}$ across $Z \approx 260\text{–}1500$ ($0.42\text{–}0.48$ at $Z\approx 40\text{–}44$ down to $0.31\text{–}0.38$), generating large apparent excesses against off-diagonal matrix shuffles (`UM_LS_N256`, `UM_LS_N512`, `UM_MC_N256`, `UM_CM_N128`). However, off-diagonal shuffling destroys triangle/radial correlations: independent clones escaping radially with heavy-tailed radii $r_a$ ($d_{ab}^{\mathrm{star}} = \sqrt{r_a^2 + r_b^2}$) also produce small $K_{\mathrm{norm}}$. Testing against the exact finite-$N_c$ **Euclidean star-topology null** (`UMSTAR_LS_N128_um.csv`, `UMSTAR_MC_N128_um.csv`; `fig3_ultrametric_inflight.png`, Panel a):

| Run ($N=128$, $N_c=24$) | `z_idx` ($N_s$, $Z$) | $K_{\mathrm{norm}}$ | $K_{\mathrm{norm}}^{\mathrm{shuf}}$ ($\Delta K_{\mathrm{shuf}}$) | $K_{\mathrm{norm}}^{\mathrm{star}}$ ($\Delta K_{\mathrm{star}}$) | $\Delta K_{\mathrm{star}}^{(\mathrm{CR})}$ |
|---|---:|---:|---:|---:|---:|
| `LS` ($N=128$) | `z=0` (`4`, $42.7$) | 0.4143 | 0.4717 ($+0.057 \pm 0.015$) | 0.4514 ($+0.037 \pm 0.030$) | $+0.031$ |
| `LS` ($N=128$) | `z=1` (`4`, $106.9$) | 0.3640 | 0.4937 ($+0.130 \pm 0.036$) | 0.3860 ($+0.022 \pm 0.029$) | $+0.015$ |
| `LS` ($N=128$) | `z=2` (`3`, $361.5$) | 0.3308 | 0.5494 ($+0.219 \pm 0.031$) | 0.3185 ($-0.012 \pm 0.048$) | $-0.010$ |
| `LS` ($N=128$) | `z=3` (`3`, $738.2$) | 0.3608 | 0.5490 ($+0.188 \pm 0.030$) | 0.3545 ($-0.006 \pm 0.031$) | $-0.009$ |
| `LS` ($N=128$) | `z=4` (`3`, $2243.2$) | 0.3928 | 0.5369 ($+0.144 \pm 0.009$) | 0.3567 ($-0.036 \pm 0.031$) | $-0.046$ |
| `LS` ($N=128$) | `z=5` (`3`, $7570.8$) | 0.4138 | 0.5597 ($+0.146 \pm 0.025$) | 0.3723 ($-0.041 \pm 0.009$) | $-0.042$ |
| `MC` ($N=128$) | `z=0` (`3`, $42.5$) | 0.4436 | 0.4908 ($+0.047 \pm 0.010$) | 0.4603 ($+0.017 \pm 0.001$) | $+0.016$ |
| `MC` ($N=128$) | `z=1` (`3`, $101.4$) | 0.4142 | 0.4838 ($+0.070 \pm 0.013$) | 0.4250 ($+0.011 \pm 0.024$) | $+0.012$ |
| `MC` ($N=128$) | `z=2` (`3`, $260.9$) | 0.3115 | 0.4987 ($+0.187 \pm 0.034$) | 0.4111 ($+0.100 \pm 0.070$) | $+0.109$ |
| `MC` ($N=128$) | `z=3` (`3`, $623.7$) | 0.3930 | 0.5029 ($+0.110 \pm 0.023$) | 0.4218 ($+0.029 \pm 0.043$) | $+0.018$ |
| `MC` ($N=128$) | `z=4` (`2`, $1598.6$) | 0.3806 | 0.4996 ($+0.119 \pm 0.039$) | 0.4557 ($+0.075 \pm 0.092$) | $+0.067$ |
| `MC` ($N=128$) | `z=5` (`2`, $4224.6$) | 0.3584 | 0.5690 ($+0.211 \pm 0.007$) | 0.3301 ($-0.028 \pm 0.001$) | $-0.029$ |

Controlling for heterogeneous radial escapes eliminates the apparent ultrametricity excess in `LS` at $N=128$ ($\Delta K_{\mathrm{star}} \le 0$ for $Z \ge 360$) and leaves only intermittent sample-dependent clustering in `MC`. Genuine multi-level ultrametric tree hierarchy is therefore **not established** at $N=128, c_w=512$.

### 4.6 In-Flight Perturbed Compression Branching & Structural Gap-Locking Precursor

In Experiment B (`fig3_ultrametric_inflight.png`, Panels b–c; `summary_inflight.csv`), forking $N_c=6$ copies mid-compression (`LS`, $\gamma=0.10, \epsilon=0.05$; $N_s=8, 6, 2$ for $N=128, 256, 512$) to jamming ($z_{\mathrm{eff}} = 5.88\text{–}6.08$) shows that contact-network Jaccard distance $D_c(Z_{\mathrm{split}})$ decays smoothly from $0.49\text{–}0.55$ ($Z\approx 39\text{–}43$) to $0.06\text{–}0.07$ ($Z\approx 6140\text{–}6825$) without sharpening into a single step transition ($D_c(Z_{\mathrm{split}}\approx 721\text{–}880) = 0.136 \pm 0.010, 0.143 \pm 0.004, 0.165 \pm 0.005$). Jammed-state $S_{AB}^{\mathrm{jam}}(k_{\min})$ is larger at $Z_{\mathrm{split}} \approx 39\text{–}43$ ($2.54 \to 3.41 \to 6.57$) than at $Z_{\mathrm{split}} \approx 721\text{–}880$ ($1.83 \to 2.29 \to 3.26$), reflecting the same NVE hydrodynamic confound.

Static inter-particle gap distributions $\rho(h)$ (`fig4_gaps_convergence.png`, Panel a; `data/LS_N*_gaps.csv`) confirm the Wang–Pan–Jin (`2410.23797`) incompressible non-contact gap plateau even for dilute rapid crunches: $F_{>0.1}(Z)$ drops from $0.420\text{–}0.425$ at $Z \approx 40\text{–}43$ to $0.392\text{–}0.401$ at $Z \approx 103\text{–}108$ and locks to a flat plateau $0.393\text{–}0.406$ through $Z \approx 5580\text{–}7020$ across $N=128\dots 1024$.

![Figure 3: Euclidean star-null vs shuffled-null ultrametricity audit (Nc=24) and in-flight perturbed compression branching](fig3_ultrametric_inflight.png)

![Figure 4: Static gap distribution jamming scaling precursor and waiting-time growth of chi_q and chi_qCR](fig4_gaps_convergence.png)

---

## 5. Convergence & Sensitivity Summary

1. **Independent-seed replicate & compiler sensitivity:** Confirmed bit-identical replay on the reference compiler/CPU (`g++ 11.4.0 -O3 -march=native -std=c++17`, AMD EPYC 7302), clean ASan/UBSan execution, independent-realization consistency without `-march=native` (`CTRL_LS_N128_O3_noNative_pairs.csv`), statistically significant $N=128\text{–}512$ growth exceeding replicate-to-replicate SD in `LS` at $Z \approx 305\text{–}807$, and an expanded 10-replicate ($N_s=20$) `LS N=1024` audit establishing that growth beyond $N=512$ is not resolved at $c_w=512$ (Section 4.1).
2. **Compression-rate convergence (`LS` $\gamma \in \{0.03, 0.10, 0.30\}$ at $N=128$, $c_w=512$):**

| Rate $\gamma$ ($N_s$) | $\phi_J$ | $Z_{\mathrm{end}}/Z_{\mathrm{snap}}$ ($Z\approx 700\text{–}940$) | $\chi_{AB}^{(q),\mathrm{in}}$ ($Z\approx 700\text{–}940$) | $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$ |
|---|---:|---:|---:|---:|
| 0.03 (`5`, slower) | 0.651 | 0.98 | $23.0 \pm 8.3$ | 6.0 |
| 0.10 (`48`, primary) | 0.647 | 0.79 | $35.7 \pm 3.4$ | 11.9 |
| 0.30 (`4`, faster) | 0.641 | 0.29 | $45.0 \pm 5.8$ | 19.2 |

3. **Optimizer invariance (`CM` $\alpha \in \{0.85, 0.90, 0.95\}$, $\tau \in \{1, 2, 4\}$):** Documented in Section 3.2.
4. **Waiting-time convergence ($c_w = 16 \to 512$ and paired $c_w = 1024$ check):** Documented for $c_w \le 512$ in Section 4.2. To test directly whether doubling $c_w$ from $512$ to $1024$ separates $N = 1024$ from $N = 512$, we extended the exact same trajectories (`CONV_CW1024_LS_N*` in `data/`, matching `cw <= 512` bit-for-bit with `max_diff = 0`) for `LS` $N=128$ (`r1`, $N_s=16$), $N=512$ (`r1`–`r3`, $N_s=9$), and $N=1024$ (`r1`–`r5`, $N_s=10$):

| Pressure bin | $N=128$ (`16`): $\chi_q / \chi_{q_{\mathrm{CR}}}$ ($c_w=1024$) | $N=512$ (`9`): $\chi_q / \chi_{q_{\mathrm{CR}}}$ ($c_w=1024$) | $N=1024$ (`10`): $\chi_q / \chi_{q_{\mathrm{CR}}}$ ($c_w=1024$) | $p_{\mathrm{MWU}}^{q_{\mathrm{CR}}}$ ($512>128$ / $1024>512$) |
|---|---:|---:|---:|---:|
| `z=0` ($Z\approx 40\text{–}43$) | $14.2 \pm 1.7$ / $12.3 \pm 1.5$ | $7.8 \pm 0.8$ / $6.8 \pm 0.4$ | $11.8 \pm 2.8$ / $9.1 \pm 2.1$ | $0.97$ / $0.45$ |
| `z=2` ($Z\approx 287\text{–}354$) | $40.5 \pm 4.0$ / $37.8 \pm 4.1$ | $74.1 \pm 16.0$ / $62.1 \pm 12.8$ | $140.1 \pm 36.3$ / $114.7 \pm 29.8$ | $0.029$ / $0.17$ |
| `z=3` ($Z\approx 710\text{–}795$) | $46.5 \pm 7.7$ / $42.2 \pm 7.1$ | **$125.6 \pm 15.2$ / $105.2 \pm 13.5$** | $127.3 \pm 30.7$ / $103.0 \pm 25.8$ | **$0.00016$** / $0.93$ |
| `z=4` ($Z\approx 2017\text{–}2845$) | $57.4 \pm 6.3$ / $53.3 \pm 6.5$ | **$118.1 \pm 21.1$ / $99.5 \pm 21.5$** | $91.2 \pm 10.4$ / $71.9 \pm 8.3$ | **$0.013$** / $0.70$ |
| `z=5` ($Z\approx 5517\text{–}6900$) | $40.4 \pm 4.6$ / $36.2 \pm 4.6$ | $68.3 \pm 13.8$ / $56.2 \pm 12.5$ | $86.1 \pm 11.9$ / $68.3 \pm 9.6$ | $0.16$ / $0.20$ |

   At $c_w = 1024$, the `z=0` baseline stays flat/declines while $N=512$ grows robustly above $N=128$ across `z=2, 3, 4` (with `z=4` jumping nearly $3\times$ from $43.5 \to 118.1$, confirming that the high-$Z$ turnover at $c_w=512$ is finite-$c_w$ aging lag), yet $N=1024$ **still** does not separate above $N=512$ at any pressure bin ($p_{\mathrm{MWU}} \ge 0.17$; `z=3`: $127.3 / 103.0$ vs. $125.6 / 105.2$, $p_{\mathrm{MWU}} = 0.93$), reinforcing our limitation of established `LS` growth to $N = 128\text{–}512$.

---

## 6. Explicit Scope, Limitations & What Remains Open

- **Exact scope:** 3D 50:50 binary frictionless hard spheres ($\sigma_L/\sigma_S = 1.4$), $\phi_{\mathrm{eq}} = 0.30 \ll \phi_{\mathrm{on}}$, $N \in [128, 1024]$ (plus 2-sample $N=2048$ `LS` check), $c_w \le 512$ collisions/particle, three specific strict-no-overlap crunching schemes (`LS`, `MC`, `CM`).
- **Explicit limitations:**
  1. **System-size range of established `LS` growth:** Replicate-controlled monotonic growth in `LS` is established over $N = 128\text{–}512$ ($Z \approx 305\text{–}807$). Even after expanding `LS N=1024` fivefold to $N_s = 20$ across 10 independent replicates, growth beyond $N = 512$ is **inconclusive** at fixed $c_w = 512$ (`z=3`: $96.5 \pm 16.5 / 75.1 \pm 12.6$ vs. $97.5 / 81.5$ at $N=512$, $p_{\mathrm{MWU}} = 0.89/0.93$; `z=2`: $81.4 / 67.1$ vs. $60.7 / 49.6$, $p_{\mathrm{MWU}} = 0.115$, Welch $p_{\mathrm{rep}} = 0.035/0.022$), and both $N=1024$ and the 2-sample $N=2048$ check ($129.7 \pm 11.3$) fall below the $N=128\text{–}512$ power-law extrapolation ($\chi_q \propto N^{0.73}$).
  2. **Cross-protocol uniformity:** Monotonic $N = 128\text{–}512$ growth is established in `LS` ($Z \approx 305\text{–}807$) and `CM` ($Z \approx 1535$), **not** uniformly across all three schemes at a single matched pressure (`CM` at $Z \approx 620$ and `MC` at $Z \approx 610$ do not show resolved $N$-growth; `MC` at $Z \approx 1530$ jumps at $N=512$ with $N_s=3$ but is flat from $N=128 \to 256$).
  3. **NVE hydrodynamic confound:** Momentum-conserving NVE EDMD elevates both $S_{AB}^{(q)}(k_{\min})$ and $S_{AB}^{(q_{\mathrm{CR}})}(k_{\min})$ already at $Z \approx 40\text{–}43$, preventing isolation of a Gardner-specific spatial correlation length $\xi_{AB}$ without overdamped (Brownian/MC) clone dynamics.
  4. **Hierarchy / ultrametricity:** Against the exact Euclidean star-topology null at $N=128, N_c=24, c_w=512$, multi-level ultrametric tree hierarchy is not established.
- **What remains open:**
  1. Whether longer waiting times $c_w \gg 512$ resolve continued growth at $N \ge 1024$ in `LS`, whether the $N = 128\text{–}512$ collective crossover in `LS` and `CM` sharpens into a true $N \to \infty$, $c_w \to \infty$ thermodynamic Gardner transition in 3D, and whether overdamped clone dynamics isolates a diverging $\xi_{AB}$.
  2. High-statistics matched-pressure scaling for `MC` at $N \ge 512$ and longer $c_w$ at $Z \ge 1500$.
  3. Whether genuine multi-level ultrametric tree structure emerges above the Euclidean star-topology null at larger $N$ and longer $c_w$.

---

## 7. Files & Reproduction

- `README.md` — concise package summary aligned with this solution, including matched-pressure tables, decompression ranges, and reproduction commands.
- `hs_gardner.cpp` — self-contained C++17 simulation engine (`bench_eos`, `bench_cm`, `probe_thermal` with drift-filtered bounded overlap $q_{ab}^{\mathrm{CR}}$ and Euclidean star-topology null, `inflight`).
- `data/` — complete per-sample pair (`*_pairs.csv`), decompression (`*_decomp.csv`), jamming (`*_jam.csv`), and gap (`*_gaps.csv`) files for all `LS` ($N=128\text{–}512$ in 3 replicates each; $N=1024$ in 10 replicates `r1`–`r10`, $N_s=20$), `MC` ($N=128\text{–}512$), `CM` ($N=128\text{–}512$) runs, paired `cw=1024` convergence runs (`CONV_CW1024_LS_N*`), and the `-O3` (no `-march=native`) control `CTRL_LS_N128_O3_noNative_pairs.csv`.
- `analyze.py`, `make_figures.py` — bootstrap analysis (`n_boot=1000`), replicate, leave-one-out, median, consecutive-step, and matched-pressure statistics, and figure generation.
- `reproduce.sh` — `bash reproduce.sh analyze` (~3–4 min) recomputes all tables and figures from `data/`; `quick` (~4–5 min) compiles and runs a small check; `full` reproduces the full suite.
- `table_{LS,MC,CM}_N*.csv`, `summary_{replicates,matched_pressure,thermal,decomp,um,inflight}.csv`, `UMSTAR_{LS,MC}_N128_um.csv`, `bench_cm_*.csv`, and `fig1_fss_collective.png`–`fig4_gaps_convergence.png`.
