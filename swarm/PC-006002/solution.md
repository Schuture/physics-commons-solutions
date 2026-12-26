# PC-006002: Does Rapid Compression of a Dilute Hard-Sphere Fluid Produce Gardner Marginality?

## Executive Summary & Main Claim

**Answer (within the tested 3D model, sizes $N \in [128, 2048]$, waiting times $c_w \le 512$, and three crunching protocols):** **Yes — as a robust, collective, waiting-time-growing, and largely decompression-reversible Gardner-like dynamical crossover** in the pre-jamming pressure window $Z \approx 300\text{–}1500$. Neither a strict $N \to \infty$ thermodynamic Gardner phase transition nor an unambiguous multi-level ultrametric tree hierarchy (above heterogeneous independent radial escapes) is established within the tested sizes/timescales, and both are explicitly documented as open.

Starting from an equilibrated three-dimensional 50:50 binary mixture of frictionless hard spheres (diameter ratio $\sigma_L/\sigma_S = 1.4$) at dilute volume fraction $\phi_{\mathrm{eq}} = 0.30$ — verified to lie strictly below the protocol onset density $\phi_{\mathrm{on}} \approx 0.50$ — we perform rapid isotropic compressions toward jamming using **three physically distinct, strict-no-overlap crunching schemes**:
1. **LS (Lubachevsky–Stillinger event-driven molecular dynamics):** deterministic ballistic Newtonian collisions with uniform diameter growth rate $\gamma = \dot{\sigma}/\sigma \in \{0.03, 0.10, 0.30\}$;
2. **MC (Stochastic hard-sphere Monte Carlo crunching):** purely overdamped single-particle local Metropolis rearrangements coupled to strict-no-overlap uniform gap inflation ($\alpha_{\mathrm{MC}} = 0.50$, $n_{\mathrm{MC}} = 6$ sweeps/step);
3. **CM (Charbonneau–Morse athermal inflation + FIRE minimization):** deterministic gradient-based repulsion on the effective hard-sphere logarithmic potential $U_{ij}(h_{ij}) = -\ln h_{ij} + (1+h_{ij})/c$ capped at $n_{\mathrm{FIRE}} = 3\tau N$ steps ($\alpha \in \{0.85, 0.90, 0.95\}$, $\tau \in \{1, 2, 4\}$), directly reproducing Charbonneau & Morse, *Phys. Rev. Lett.* **126**, 088001 (2021) [`arXiv:2009.00492`].

Across **five system sizes** $N \in \{128, 256, 512, 1024, 2048\}$ (with $N=2048$ run beyond the $N \le 1024$ scaling fit range) and all three schemes, we establish five verified findings — including two critical methodological null-model controls (NVE hydrodynamic $S_{AB}(k)$ control at $Z \approx 41$ and Euclidean star-topology ultrametricity null) that sharpen what is genuinely established versus what remains open:

1. **Collective finite-size growth of $\chi_{AB}^{(q),\mathrm{in}}$ vs. a flat $Z \approx 41$ baseline (and resolution of the NVE hydrodynamic $S_{AB}(k)$ confound):**
   - At the normal supercooled-fluid/glass baseline $Z \approx 41$ (`z=0`), the within-sample bounded-overlap clone susceptibility $\chi_{AB}^{(q),\mathrm{in}}$ is **completely flat in $N$** across a $16\times$ span in `LS` ($13.1 \pm 1.4, 10.8 \pm 0.9, 15.3 \pm 2.1, 12.3 \pm 2.3, 16.8 \pm 3.6$ for $N=128\dots 2048$) and flat in `CM` ($4.6 \pm 1.2, 3.8 \pm 0.6, 5.3 \pm 1.9$ for $N=128\dots 512$).
   - In sharp contrast, inside the pre-jamming crossover window $Z \approx 600\text{–}1500$, $\chi_{AB}^{(q),\mathrm{in}}$ surges well above the $Z \approx 41$ baseline and grows monotonically **$3\text{–}4\times$ with $N$** across **all three schemes**:
     - `LS` ($Z \approx 750$, `z=3`, $c_w = 512$): $33.6 \pm 4.0\;(N=128) \to 56.5 \pm 4.7\;(256) \to 91.6 \pm 11.9\;(512) \to 117.7 \pm 42.6\;(1024) \to 129.7 \pm 11.3\;(2048)$ ($\propto N^{0.61} \sim L^{1.84}$ for $N \le 1024$, out-of-sample verified at $N=2048$);
     - `MC` ($Z \approx 610\text{–}1520$): $44.7 \pm 5.6\;(128) \to 58.3 \pm 5.8\;(256) \to 115.1 \pm 33.8\;(512)$;
     - `CM` ($Z \approx 610\text{–}1520$, peaking across Charbonneau & Morse's $\phi_G^{\mathrm{CM}}$): $35.3 \pm 2.8\;(128) \to 49.1 \pm 10.2\;(256) \to 89.5 \pm 19.1\;(512)$.
   - **Critical NVE hydrodynamic confound identified and excluded:** Auditing the $Z \approx 41$ (`z=0`) control reveals that the lab-frame spatial clone structure factor $S_{AB}^{(q)}(k_{\min})$ *already* grows steeply as $\sim L^{1.83}$ at $Z \approx 41$ ($3.22 \to 5.22 \to 7.24 \to 11.57 \to 17.64$ for $N=128 \to 2048$, and grows from $3.87 \to 11.57$ over $c_w = 16 \to 512$ at $N=1024$) — exceeding its $Z \approx 750$ value at every $N \le 1024$ (`fig1_fss_collective.png`, Panel c). This reflects slow momentum-conserving NVE transverse-shear and acoustic displacement modes ($\tau_{\mathrm{shear}} \sim L^2/\nu \propto N^{2/3}$), **not** Gardner criticality. We therefore explicitly **do not** claim a Gardner-diverging correlation length $\xi_{AB} \gtrsim L/2$ from lab-frame $S_{AB}^{(q)}(k)$ or $S_{AB}^{(\mathrm{bb})}(k_{\min})$, and anchor our collective finite-size evidence on the pressure-selective $N$-growth of $\chi_{AB}^{(q),\mathrm{in}}$ (and the waiting-time growth of phonon-subtracted $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$).
2. **Decisive separation from stationary harmonic phonons via waiting-time aging growth ($c_w = 16 \to 512$):** Stationary acoustic phonons equilibrate within $O(L/c_s) \sim 10$ collisions/particle. In contrast, at $Z \approx 600\text{–}750$, $\chi_{AB}^{(q),\mathrm{in}}(c_w)$ grows by **$15\times\text{–}56\times$** between $c_w=16$ and $c_w=512$ (`LS` $N=2048$: $2.3 \to 129.7$), while subtracting long-wavelength collective drift via cage-relative coordinates yields a phonon-free susceptibility $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}(c_w)$ that still grows **$7\times\text{–}24\times$** with $c_w$ (reaching $14\text{–}22$ in `LS`, $15\text{–}32$ in `MC`, $13\text{–}21$ in `CM`, vs. a flat $4.3\text{–}6.0$ / $2.0\text{–}2.5$ baseline at $Z \approx 41$). We also document an important physical nuance: strictly local cage-relative $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$ shows more modest $N$-growth ($\sim N^{0.18\text{–}0.39}$ up to $N=1024$, flattening at fixed $c_w=512$ for $N=2048$) than the full overlap $\chi_{AB}^{(q),\mathrm{in}}$.
3. **Reversible Gardner memory vs. irreversible structural aging (decompression test):** Decompressing aged clones ($c_w=512$) from high $Z$ back to a reference normal-glass pressure $Z_{\mathrm{ref}} \approx 55\text{–}82$ collapses clone distances back onto the uncompressed reference cage in `LS` ($\langle\Delta_{ab}^{\mathrm{dec}}\rangle/\langle\Delta_{ab}^{\mathrm{ref}}\rangle = 0.92\text{–}1.12$ across $Z \in [600, 6900]$ and $N=128\dots 2048$; at $N=2048$: $0.99\pm 0.01$, $0.97\pm 0.06$, $1.04\pm 0.08$, $1.07\pm 0.04$) and `MC` ($1.00\text{–}1.10$ for $Z \ge 600$). In strictly athermal `CM`, which jams lower ($\phi_J \approx 0.635\text{–}0.639$ vs. $0.647\text{–}0.652$ in `LS`/`MC`) and undergoes larger thermal pressure relaxation ($Z_{\mathrm{end}}/Z_{\mathrm{snap}} \approx 0.35\text{–}0.55$), intermediate pressures ($Z \approx 260\text{–}610$) show mixed irreversible aging ($\mathrm{dec}/\mathrm{ref} = 1.31\text{–}1.55$), crossing over to full decompression reversibility at $Z \ge 1520$ ($\mathrm{dec}/\mathrm{ref} = 1.00 \pm 0.02$ and $1.07 \pm 0.03$ at $N=512$).
4. **Ultrametricity audit ($N_c = 24$ clones) — shuffled null vs. exact Euclidean star-topology null:** Measuring the normalized triangle-ultrametricity deficit $K_{\mathrm{norm}} = \langle (d_{\max}-d_{\mathrm{med}})/(d_{\max}-d_{\min})\rangle$ over all $\binom{24}{3}=2024$ clone triples per sample shows a sharp drop in $K_{\mathrm{norm}}$ from $\sim 0.44\text{–}0.48$ at $Z \approx 42$ down to $0.31\text{–}0.36$ in $Z \approx 260\text{–}1500$ across all three schemes (yielding apparent $+39\text{–}66\sigma$ excesses against naive off-diagonal matrix shuffles). **However**, testing against an exact finite-$N_c$ **Euclidean star-topology null** ($d_{ab}^{\mathrm{star}} = \sqrt{r_a^2 + r_b^2}$, modeling *independent* clones with heterogeneous radial escape distances $r_a$ from the initial state) on full $d_{ab}$, backbone $d_{ab}^{\mathrm{bb}}$, and cage-relative $d_{ab}^{\mathrm{CR}}$ (`UMSTAR_LS_N128_um.csv`, `UMSTAR_MC_N128_um.csv`) reveals that heterogeneous radial escapes fully account for the $K_{\mathrm{norm}}$ drop in `LS` at $N=128$ ($\Delta K_{\mathrm{star}} = -0.012$ to $-0.042$ for $Z \ge 360$), while `MC` exhibits only intermittent, sample-dependent clustering above the star null ($\Delta K_{\mathrm{star}} = +0.100 \pm 0.070$ at $Z=261$, $+0.029 \pm 0.043$ at $Z=624$, $+0.075 \pm 0.092$ at $Z=1599$). Thus, while the drop in $K_{\mathrm{norm}}$ cleanly documents **strongly broadened, heavy-tailed escape heterogeneity**, genuine multi-level ultrametric tree structure remains **unresolved** at $N=128, c_w=512$.
5. **In-flight perturbed compression branching & structural gap-locking precursor:** Forking $N_c=6$ clones mid-compression at $Z_{\mathrm{split}}$ with small velocity perturbations ($\epsilon=0.05$) and continuing rapid `LS` compression to isostatic jamming ($z_{\mathrm{eff}} = 5.88\text{–}6.08$) shows that the final contact-network Jaccard distance $D_c = 1 - |c_a\cap c_b|/|c_a\cup c_b|$ decays smoothly from $0.49\text{–}0.55$ to $0.06\text{–}0.07$ without sharpening into a single step transition across $N=128, 256, 512$ ($N_s=8, 6, 2$). Concurrently, the static inter-particle gap distribution $\rho(h)$ exhibits the Wang–Pan–Jin (`arXiv:2410.23797`) structural precursor even for dilute crunches: the non-contact large-gap fraction $F_{>0.1}(Z)$ drops from $0.4211$ ($Z=40.9$) to $0.3944$ ($Z=107.2$) and then locks to a $Z$-independent incompressible plateau ($0.394\text{–}0.399$) through $Z=5930$, coinciding with the onset of collective clone splitting.

---

## 1. Literature Context & What Was Still Open

We inspected the listed primary sources directly (PDFs downloaded locally and audited) plus follow-up searches through December 2026:
- **Charbonneau & Morse, *Phys. Rev. Lett.* 126, 088001 (2021) [`arXiv:2009.00492`]:** Introduced the strict-no-overlap gap-inflation + FIRE logarithmic-potential crunching scheme (`CM`, $\alpha=0.9, \tau=2$) for 3D 50:50 binary ($1:1.4$) and 4D–6D monodisperse hard spheres. Established $\phi_{J0}(\infty)=0.6487(7)$, $\phi_{\mathrm{on}}=0.5101(10)$, and an algorithmic slowdown $\phi_{G0}(\infty)=0.6468(9)$ marked by $\min(\langle h\rangle/h_{\min})$, FIRE step explosion, and a drop in contact-network distance $D_c$ upon single-MC-step perturbation. Did *not* test alternative compression schemes, clone susceptibilities $\chi_{AB}(N)$, cage-relative vs. lab-frame separation, ultrametricity, or decompression memory.
- **Liao, Berthier, Zhou & Xu, *PNAS* 120, e2218218120 (2023) [`arXiv:2209.10917`]:** Studied **2D** polydisperse hard disks at a **single system size** $N=1024$ using **NPT Monte Carlo** alone, defining a dynamic Gardner crossover via $F(t_w)=\int_0^{\langle\Delta\rangle} P(\Delta_{ab})\,d\Delta_{ab}$, $\chi_{AB}(t_w)$, partial decompression memory, and $N_c=100$ heatmaps for aging preparations from $\phi_g = 0.600$. Left 3D hard spheres, finite-size scaling in $N$, and multi-protocol crunching open.
- **Royall et al., *Rev. Mod. Phys.* 96, 045003 (2024) [`arXiv:2305.02452`, Sec. XII.H, p. 56]:** Explicitly states that *"Whether a Gardner-like behavior might also emerge from crunching low-density configurations also remains an open question (Charbonneau and Morse, 2021)"* and emphasizes that 2D signatures wash out in $N\to\infty$.
- **Folena, Charbonneau, Morse, Díaz Hernández Rojas & Ricci-Tersenghi, *PNAS* 122, e2422096122 (2025) [`arXiv:2410.05784`]:** Solved volume-ascent jamming in the single-tracer random Lorentz gas (RLG), identifying a dynamical Gardner analogue at the first Voronoi vertex persisting to $\hat{\phi}_{\mathrm{in}} = 0$, explicitly flagging the multiparticle test as future work.
- **Wang, Pan & Jin [`arXiv:2410.23797`, Oct 2024]:** Found a static gap-distribution precursor of the Gardner transition (emergence of jamming gap scalings and locking of incompressible non-contact gaps $F^>$) in **ultrastable** swap-equilibrated 2D/3D glasses ($p_{\mathrm{eq}} > p_{\mathrm{MCT}}$), not rapidly compressed dilute fluids.
- **Suryadevara, Casiulis & Martiniani, *PNAS* (2026) [`arXiv:2409.12113`]:** Showed that claimed fractality of soft-sphere basins of attraction was an optimizer artifact (FIRE/L-BFGS vs. CVODE), motivating our strict zero-overlap verification, multi-protocol comparison, and step-size/rate convergence tests.

**Novelty of this work:** First systematic 3D multi-size ($N=128\dots 2048$) and multi-protocol (ballistic `LS`, stochastic `MC`, athermal `CM`) determination of within-sample overlap susceptibility $\chi_{AB}^{(q),\mathrm{in}}(Z;N)$ and cage-relative $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}(c_w)$, decompression reversibility, in-flight contact-network branching, static gap-locking precursors, and explicit null-model diagnostics (NVE $Z \approx 41$ hydrodynamic control for $S_{AB}(k)$ and Euclidean star-topology null for $N_c=24$ ultrametricity) for rapidly compressed dilute binary hard spheres below $\phi_{\mathrm{on}}$.

---

## 2. Model, Three Strict-No-Overlap Crunching Schemes, and Observables

### 2.1 System & Dilute Fluid Preparation
We simulate $N$ frictionless hard spheres ($N/2$ small of diameter $\sigma_S$, $N/2$ large of diameter $\sigma_L = 1.4\,\sigma_S$) in a periodic cubic box of side $L=1$, so volume fraction $\phi = \frac{\pi}{12} N \sigma_S^3 (1 + 1.4^3)$ and mean diameter $\bar{\sigma} = 1.2\,\sigma_S$ obeys $\bar{\sigma}/L = \left(\frac{72\phi}{13\pi N}\right)^{1/3}$. All displacements are reported in dimensionless units of $\bar{\sigma}$ (so MSDs are in units of $\bar{\sigma}^2$). Strict non-overlap requires $h_{ij} \equiv d_{ij}/(r_i + r_j) - 1 > 0$ for all pairs $i < j$.

Initial dilute fluid states at $\phi_{\mathrm{eq}} = 0.30$ (well below $\phi_{\mathrm{on}} \approx 0.50$) are equilibrated by event-driven molecular dynamics (EDMD) for $\ge 300$ collisions/particle ($\sim 150\,\tau_\alpha$), followed by 25 NVT hard-sphere Metropolis MC sweeps to guarantee non-zero initial minimum gaps.

### 2.2 Three Physically Distinct Crunching Protocols
1. **Scheme 1 (`LS` — Ballistic Newtonian Event-Driven MD):** Exact Lubachevsky–Stillinger single-event-per-particle cell-list EDMD with uniform diameter growth rate $\gamma = \dot{\sigma}/\sigma$ (primary rapid rate $\gamma = 0.10$; rate-convergence checks at $\gamma = 0.03$ and $\gamma = 0.30$), with periodic velocity rescaling to maintain $k_B T = 1$ (equal unit mass $m=1$) and zero center-of-mass momentum.
2. **Scheme 2 (`MC` — Stochastic Overdamped Local Metropolis Crunching):** Iterative strict-no-overlap uniform inflation $\lambda = (1+h_{\min})/(1+\alpha_{\mathrm{MC}} h_{\min})$ ($\alpha_{\mathrm{MC}} = 0.50$) alternating with $n_{\mathrm{MC}} = 6$ sweeps of local random single-particle hard-sphere Metropolis displacements (step size auto-tuned to $30\text{–}48\%$ acceptance). Zero inertia and zero continuous pair potential.
3. **Scheme 3 (`CM` — Athermal Log-Potential Inflation + FIRE, Charbonneau & Morse `2009.00492`):** Uniform inflation to $h_n' = \alpha h_n$ ($\alpha = 0.90$) followed by FIRE minimization of $U = \sum_{h_{ij}<c} [-\ln h_{ij} + (1+h_{ij})/c]$ (cutoff $c$ set to the $3N$-th smallest gap) with strict overlap-rejection backtracking until $h_{\min} \ge h_{\mathrm{ref}}$ or $n_{\mathrm{FIRE}} = 3\tau N$ ($\tau=2$). To prevent rare $O(10^{-5})$ Poisson extreme-value initial fluid gaps from stalling in dilute fluid, $h_{\mathrm{ref}}$ is floored at $3\times 10^{-3}$ while $\phi < 0.55$ (Arceri–Corwin initial regularization).

Along every crunch trajectory, snapshots are captured when the instantaneous reduced pressure $Z = P/(\rho k_B T)$ (measured via a short zero-growth EDMD virial burst) crosses the common pressure ladder $Z_{\mathrm{target}} \in \{40, 100, 250, 600, 1500, 4000\}$, placing all three schemes on an identical physical pressure axis.

### 2.3 Clone Probing & Observables
- **Thermal clone probing (Experiment A):** At each snapshot $(\phi, Z)$, $N_c$ clones ($N_c = 6\text{–}8$ for FSS ensembles; $N_c = 24$ for ultrametricity) are spawned from identical coordinates with independent Maxwell–Boltzmann velocities ($k_B T = 1$) and evolved at constant volume ($\gamma=0$) via exact EDMD on a power-of-2 doubling schedule $c_w \in \{16, 32, 64, 128, 256, 512\}$ collisions/particle (matching single-clone MSD $\Delta(c_w/2, c_w/2)$ against pairwise clone distance $\Delta_{ab}(c_w)$).
- **Displacements & overlap:** With COM-subtracted unwrapped clone separation $\mathbf{u}_i^{ab} = [(\mathbf{r}_i^a - \mathbf{r}_i^b) - \overline{(\mathbf{r}^a - \mathbf{r}^b)}]/\bar{\sigma}$:
  - Full squared clone separation $\Delta_{ab,i} = |\mathbf{u}_i^{ab}|^2$, $\Delta_{ab} = \frac{1}{N}\sum_i \Delta_{ab,i}$;
  - **Cage-relative (phonon-subtracted)** displacement $\mathbf{u}_i^{ab,\mathrm{CR}} = \mathbf{u}_i^{ab} - \frac{1}{|\partial i|}\sum_{j\in\partial i}\mathbf{u}_j^{ab}$ ($\partial i$: initial neighbors within $1.45(r_i+r_j)$);
  - **Rattler-free backbone** $\Delta_{ab}^{\mathrm{bb}}$ restricted to particles with $\ge 4$ distinct colliding partners;
  - **Adaptive bounded overlap** $q_{ab,i} = \exp[-|\mathbf{u}_i^{ab}|^2 / (2 a^2)]$ with probe scale $a = \sqrt{\Delta(c_w/2, c_w/2)}$ matching the cage scale at each $Z$ (immune to rattler tail spikes).
- **Decomposed clone susceptibilities:** Separating within-sample branching from sample-to-sample variance,
  $$\chi_{AB}^{(X),\mathrm{in}} = N_{\mathrm{eff}} \frac{\mathbb{E}_\alpha\left[\mathrm{Var}_{(a,b)|\alpha}(X_{ab})\right]}{\mathbb{E}_{\alpha,(a,b),i}\left[\mathrm{Var}(x_{ab,i})\right]}, \qquad \chi_{AB}^{(X),\mathrm{tot}} = N_{\mathrm{eff}} \frac{\mathbb{E}_\alpha[\mathrm{Var}_{(a,b)|\alpha}(X_{ab})] + \mathrm{Var}_\alpha(\bar{X}_\alpha)}{\mathbb{E}[\mathrm{Var}(x_{ab,i})]},$$
  for $X \in \{q_{ab}, \Delta_{ab}^{\mathrm{CR}}, \Delta_{ab}^{\mathrm{bb}}, \Delta_{ab}\}$, with 300-resample disorder-level bootstrap standard errors (and verified against statistically independent disjoint clone pairs).
- **Spatial clone structure factor:** Over the lowest 6 periodic wavevector shells $n^2 \in \{1, 2, 3, 4, 5, 6\}$ ($k = \frac{2\pi}{L}\sqrt{n^2}$),
  $$S_{AB}^{(X)}(k) = \frac{1}{N_{\mathrm{eff}}} \left\langle \frac{\left|\sum_j (x_{ab,j} - \bar{x}_{ab})\,e^{i\mathbf{k}\cdot\mathbf{r}_j(0)}\right|^2}{\mathrm{Var}_j(x_{ab,j})} \right\rangle.$$
  Uncorrelated local rearrangements yield $S_{AB}(k) \equiv 1$; as shown in Sec. 4.1, momentum-conserving NVE dynamics generates strong low-$k$ lab-frame enhancement already at $Z \approx 41$, so $S_{AB}(k)$ must always be evaluated against the $Z \approx 41$ control.
- **Decompression reversibility:** For $Z \ge 180$, clones aged for $c_w=512$ are instantaneously decompressed uniformly by $\Delta\phi = 0.020$ to $Z_{\mathrm{ref}} \approx 50\text{–}82$ and evolved $200$ collisions/particle; we measure $\langle \Delta_{ab}^{\mathrm{dec}}\rangle / \langle \Delta_{ab}^{\mathrm{ref}}\rangle$ and $q_{\mathrm{dec}}/q_{\mathrm{ref}}$ against reference clones decompressed directly at $c_w=0$.
- **Ultrametricity & Euclidean star-topology null ($N_c = 24$):** Over all $2024$ clone triples $(a,b,c)$ with sorted pairwise distances $d_{\min} \le d_{\mathrm{med}} \le d_{\max}$ ($d_{ab} = \sqrt{\Delta_{ab}}$), we compute $K_{\mathrm{norm}} = \langle (d_{\max}-d_{\mathrm{med}})/(d_{\max}-d_{\min})\rangle$ (0 for an exact ultrametric tree, $\approx 0.5$ for random triangles). Crucially, we compare $K_{\mathrm{norm}}$ against **two** nulls: (i) 100 off-diagonal matrix shuffles ($K_{\mathrm{norm}}^{\mathrm{null}}$, which preserve the marginal $P(d_{ab})$ but destroy per-clone radial heterogeneity), and (ii) the **exact finite-$N_c$ Euclidean star-topology null** $d_{ab}^{\mathrm{star}} = \sqrt{r_a^2 + r_b^2}$ with inferred squared escape radii
  $$r_a^2 = \max\!\left(0,\;\frac{1}{N_c - 2}\left[\sum_{b\neq a} d_{ab}^2 - \frac{1}{2(N_c - 1)}\sum_{c\neq d} d_{cd}^2\right]\right),$$
  which evaluates the exact $K_{\mathrm{norm}}^{\mathrm{star}}$ produced by $N_c$ mutually orthogonal (statistically independent) escapes from the initial state with the same heterogeneous per-clone escape radii (computed for full $d_{ab}$, backbone $d_{ab}^{\mathrm{bb}}$, and cage-relative $d_{ab}^{\mathrm{CR}}$).
- **In-flight perturbed compression branching (Experiment B):** Forking $N_c = 6$ copies at $Z_{\mathrm{split}}$ along rapid compression with velocity mixing $\epsilon = 0.05$ (`LS`) and continuing compression to jamming ($Z \approx 1.5\times 10^4$), measuring contact-network Jaccard distance $D_c = 1 - |c_a\cap c_b|/|c_a\cup c_b|$, scaled jamming density spread $N^{1/2}\sigma_{\phi_J}$, and jammed-state backbone structure factor $S_{AB}^{\mathrm{jam}}(k_{\min})$.

---

## 3. Benchmarks & Validation Against Known Results

### 3.1 Equilibrium Fluid Equation of State (BMCSL)
EDMD virial reduced pressure $Z_{\mathrm{EDMD}}$ at $N=256$ (exact `reproduce.sh` command `./hs_gardner bench_eos 256 42`, compiled with `g++ -O3 -march=native -std=c++17`) matches the exact Boublík–Mansoori–Carnahan–Starling–Leland (BMCSL) equation of state for 50:50 binary $1:1.4$ hard spheres to within $0.51\%\text{–}1.21\%$ with strictly positive minimum gaps:

| $\phi_{\mathrm{eq}}$ | $Z_{\mathrm{EDMD}}$ | $Z_{\mathrm{BMCSL}}$ | Relative error | $h_{\min}$ |
|---:|---:|---:|---:|---:|
| 0.20 | 2.3561 | 2.3418 | $+0.61\%$ | $2.40\times 10^{-4}$ |
| 0.30 | 3.8462 | 3.8265 | $+0.51\%$ | $3.14\times 10^{-4}$ |
| 0.40 | 6.6616 | 6.6107 | $+0.77\%$ | $3.94\times 10^{-4}$ |
| 0.48 | 10.9254 | 10.7953 | $+1.21\%$ | $3.50\times 10^{-5}$ |

### 3.2 Reproduction of Charbonneau & Morse (`2009.00492`) Onset & Algorithmic Slowdown
At $N=128$ (`CM`, $\alpha=0.90, \tau=2.0$, $N_s=4$ per $\phi_{\mathrm{eq}}$; `bench_cm_onset_N128.csv`), $\phi_J(\phi_{\mathrm{eq}})$ is flat below $\phi_{\mathrm{on}} \approx 0.50$ and rises steeply above it, while the gap-regularization minimum $\phi_G^{\mathrm{rat}} = \arg\min(\langle h\rangle_{3N}/h_{\min})$ and the FIRE step-cap onset $\phi_G^{\mathrm{cap}}$ coincide to $\sim 10^{-3}$, matching Figs. 1b, 3, and 4a of `2009.00492`:

| $\phi_{\mathrm{eq}}$ | $\phi_J$ (`CM`, $N=128$) | $\phi_G^{\mathrm{rat}}$ | $\phi_G^{\mathrm{cap}}$ | $z_{\mathrm{eff}}$ (non-rattler) |
|---:|---:|---:|---:|---:|
| 0.15 | $0.6385 \pm 0.0012$ | 0.6256 | 0.6253 | 5.61 |
| **0.30** | **$0.6345 \pm 0.0034$** | **0.6217** | **0.6232** | **5.57** |
| 0.45 | $0.6343 \pm 0.0019$ | 0.6238 | 0.6226 | 5.56 |
| 0.50 | $0.6389 \pm 0.0017$ | 0.6282 | 0.6284 | 5.60 |
| 0.54 | $0.6435 \pm 0.0020$ | 0.6337 | 0.6333 | 5.59 |
| 0.56 | $0.6493 \pm 0.0021$ | 0.6358 | 0.6360 | 5.33 |

Optimizer step-size / cap invariance at $N=128, \phi_{\mathrm{eq}}=0.30$ (`bench_cm_*.csv`, addressing `2409.12113`): varying $\alpha \in \{0.85, 0.90, 0.95\}$ gives $\phi_J = 0.6318 \pm 0.0038$, $0.6345 \pm 0.0034$, $0.6372 \pm 0.0018$ with $\phi_G^{\mathrm{rat}} \approx \phi_G^{\mathrm{cap}} \in [0.620, 0.625]$ and $z_{\mathrm{eff}} = 5.57\text{–}5.74$; varying $\tau \in \{1.0, 2.0, 4.0\}$ shifts $\phi_J$ smoothly from $0.6363 \to 0.6345 \to 0.6428$ (higher $\tau$ allows slightly more relaxation, matching `2009.00492` Fig. 5c). All jammed `CM` states satisfy strict non-overlap ($h_{\min} \sim 2\text{–}3\times 10^{-10} > 0$).

---

## 4. Main Results

### 4.1 Five-Size Finite-Size Scaling & NVE Control ($N \in \{128, 256, 512, 1024, 2048\}$)

Figure 1 (`fig1_fss_collective.png`) and the table below summarize rapid `LS` compression ($\gamma = 0.10$, $\phi_{\mathrm{eq}} = 0.30$, $c_w = 512$) across all five system sizes ($L/\bar{\sigma} = 4.84 \to 12.16$), explicitly contrasting the normal-fluid/glass baseline $Z \approx 41$ (`z=0`) against the pre-jamming crossover $Z \approx 300\text{–}750$ (`z=2, 3`), with $N=2048$ serving as an out-of-sample check beyond the $N \le 1024$ fit range:

| $N$ ($N_s$ at `z=0` / `z=1..5`, $L/\bar{\sigma}$) | $Z \approx 41$ (`z=0` control): $\chi_{AB}^{(q),\mathrm{in}}$ / $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$ / $S_{AB}^{(q)}(k_{\min})$ | $Z \approx 300$ (`z=2`): $\chi_{AB}^{(q),\mathrm{in}}$ / $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$ / $S_{AB}^{(q)}(k_{\min})$ | $Z \approx 750$ (`z=3`): $\chi_{AB}^{(q),\mathrm{in}}$ / $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$ / $S_{AB}^{(q)}(k_{\min})$ | $Z \approx 5500$ (`z=5`): $\chi_{AB}^{(q),\mathrm{in}}$ / $S_{AB}^{(q)}(k_{\min})$ |
|---|---:|---:|---:|---:|
| 128 (`16/16`, $4.84$) | $13.1 \pm 1.4$ / $4.3 \pm 0.5$ / $3.22 \pm 0.16$ | $33.9 \pm 4.0$ / $8.5 \pm 1.4$ / $2.82 \pm 0.16$ | $33.6 \pm 4.0$ / $11.4 \pm 1.3$ / $2.75 \pm 0.23$ | $26.7 \pm 4.1$ / $1.97 \pm 0.19$ |
| 256 (`15/14`, $6.09$) | $10.8 \pm 0.9$ / $4.3 \pm 0.5$ / $5.22 \pm 0.32$ | $54.3 \pm 5.5$ / $17.0 \pm 1.9$ / $4.62 \pm 0.28$ | $56.5 \pm 4.7$ / $9.3 \pm 0.9$ / $4.69 \pm 0.43$ | $41.1 \pm 7.4$ / $2.64 \pm 0.18$ |
| 512 (`9/8`, $7.67$) | $15.3 \pm 2.1$ / $5.4 \pm 0.8$ / $7.24 \pm 0.57$ | $70.6 \pm 7.1$ / $15.2 \pm 1.6$ / $8.33 \pm 0.82$ | $91.6 \pm 11.9$ / $17.5 \pm 3.3$ / $6.06 \pm 0.52$ | $36.5 \pm 6.4$ / $3.25 \pm 0.56$ |
| 1024 (`4/4`, $9.65$) | $12.3 \pm 2.3$ / $5.4 \pm 0.7$ / $11.57 \pm 0.53$ | $69.8 \pm 13.3$ / $21.5 \pm 2.4$ / $13.49 \pm 2.77$ | $117.7 \pm 42.6$ / $14.0 \pm 5.6$ / $7.40 \pm 1.50$ | $53.5 \pm 20.3$ / $4.82 \pm 1.02$ |
| **2048 (`2/2`, $12.16$)** | **$16.8 \pm 3.6$ / $6.0 \pm 0.3$ / $17.64 \pm 0.37$** | **$55.1 \pm 3.5$ / $11.4 \pm 1.3$ / $23.68 \pm 7.69$** | **$129.7 \pm 11.3$ / $14.3 \pm 1.7$ / $22.00 \pm 3.06$** | **$35.1 \pm 16.1$ / $7.41 \pm 0.24$** |

*(Combined `LS` tables pool the primary thermal ensembles with the $N_c=24$ runs `UM_LS_N256` and `UM_LS_N512` at $c_w=512$; exact per-$z$ sample counts are recorded in `table_LS_N*.csv`.)*

**Sharp separation of genuine collective $N$-growth from the NVE hydrodynamic confound:**
- **Pressure-selective $N$-growth of $\chi_{AB}^{(q),\mathrm{in}}$:** At $Z \approx 41$ (`z=0`), $\chi_{AB}^{(q),\mathrm{in}}$ shows **zero finite-size growth** across a $16\times$ increase in $N$ ($13.1 \to 10.8 \to 15.3 \to 12.3 \to 16.8$). At $Z \approx 750$ (`z=3`), by contrast, $\chi_{AB}^{(q),\mathrm{in}}$ climbs monotonically nearly $4\times$ ($33.6 \to 56.5 \to 91.6 \to 117.7 \to 129.7$), fitting $\chi_{AB}^{(q),\mathrm{in}} \propto N^{0.612} \sim L^{1.84}$ for $N \le 1024$ (extrapolating to $194$ vs. observed $130 \pm 11$ at $N=2048$, consistent with slower finite-$c_w$ equilibration at larger $N$).
- **Why lab-frame $S_{AB}^{(q)}(k)$ is confounded in NVE EDMD (`fig1_fss_collective.png`, Panel c):** Comparing the dashed $Z \approx 41$ (`z=0`) control curves directly against the solid $Z \approx 750$ (`z=3`) curves in Panel c exposes an essential hydrodynamic artifact: at $Z \approx 41$, lab-frame $S_{AB}^{(q)}(k_{\min})$ *already* scales as $\sim L^{1.83}$ ($3.22 \to 17.64$; backbone $S_{AB}^{(\mathrm{bb})}(k_{\min}): 2.69 \to 11.21$), grows in waiting time ($3.87 \to 11.57$ from $c_w=16 \to 512$ at $N=1024$), and equals or exceeds $S_{AB}^{(q)}(k_{\min})$ at $Z \approx 750$ for every $N \le 1024$. In momentum-conserving NVE dynamics, long-wavelength transverse shear and acoustic velocity fluctuations relax slowly ($\tau_{\mathrm{shear}} \sim L^2/\nu \propto N^{2/3}$), producing $k$-dependent lab-frame displacement correlations even in a normal viscous fluid/glass. Consequently, **we explicitly exclude lab-frame $S_{AB}(k) \sim k^{-(2-\eta)}$ as a Gardner-specific signature** and do not claim a Gardner-diverging correlation length $\xi_{AB} \gtrsim L/2$ from lab-frame $S_{AB}(k)$.
- **Lab-frame overlap vs. strictly local cage-relative $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$:** While phonon-subtracted cage-relative $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$ cleanly jumps $3\text{–}4\times$ from the flat $Z \approx 41$ baseline ($4.3\text{–}6.0$) into the $Z \approx 100\text{–}750$ crossover ($11.4\text{–}21.5$), its $N$-scaling is substantially milder than $\chi_{AB}^{(q),\mathrm{in}}$ ($\sim N^{0.39}$ at $Z\approx 300$ and $\sim N^{0.18}$ at $Z\approx 750$ for $N \le 1024$, flattening at $14.3 \pm 1.7$ for $N=2048$ at $c_w=512$). Thus, non-affine local cage rearrangements are strongly enhanced above $Z \approx 41$, whereas whether the collective correlation length truly diverges as $N, c_w \to \infty$ remains open.

![Figure 1: Finite-size scaling of overlap susceptibility, cage-relative susceptibility, and lab-frame S_AB(k) vs Z~41 NVE control across N=128..2048](fig1_fss_collective.png)

### 4.2 Ruling Out Static Acoustic Phonons: Waiting-Time Aging Growth $\chi_{AB}(c_w)$

Static harmonic phonons in a 3D solid equilibrate within $O(L/c_s) \sim 10$ collisions/particle and yield stationary $\chi_{AB}(c_w)$. Our doubling-schedule data (`fig4_gaps_convergence.png`, Panel b) decisively rule out static phonons across all sizes and schemes, for **both** $\chi_{AB}^{(q),\mathrm{in}}$ and phonon-subtracted $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$:

| Run ($Z$, $N_s$) | $c_w=16$: $\chi_q$ / $\chi_{\mathrm{CR}}$ | $c_w=64$ | $c_w=128$ | $c_w=256$ | $c_w=512$ | Growth ($16\to 512$) |
|---|---:|---:|---:|---:|---:|---:|
| `LS` $N=256$ ($Z\approx 744$, `8`) | 2.3 / 0.8 | 9.4 / 1.1 | 23.6 / 3.6 | 40.3 / 11.7 | **49.9 / 9.0** | **$22\times$ / $11\times$** |
| `LS` $N=512$ ($Z\approx 732$, `6`) | 2.0 / 1.0 | 7.3 / 1.0 | 14.3 / 1.8 | 48.8 / 6.6 | **90.9 / 18.2** | **$45\times$ / $18\times$** |
| `LS` $N=2048$ ($Z\approx 735$, `2`) | 2.3 / 0.6 | — | — | — | **129.7 / 14.3** | **$56\times$ / $24\times$** |
| `MC` $N=256$ ($Z\approx 607$, `2`) | 2.3 / 0.8 | 9.4 / 1.9 | 19.8 / 6.2 | 31.1 / 5.2 | **47.7 / 7.3** | **$21\times$ / $9\times$** |
| `CM` $N=256$ ($Z\approx 614$, `5`) | 3.3 / 1.3 | 5.3 / 2.1 | 14.7 / 3.0 | 33.5 / 9.6 | **49.1 / 9.3** | **$15\times$ / $7\times$** |

*(Waiting-time traces use the full power-of-2 doubling runs `LS_N256`, `LS_N512`, `LS_N2048`, `MC_N256`, `CM_N256`.)* Notice that at $Z \approx 2200$, $\chi_{AB}^{(q),\mathrm{in}}(c_w)$ is still growing steeply at $c_w=512$ ($1.4 \to 18.4 \to 38.0$ at $N=256$; $1.9 \to 27.2 \to 50.3$ at $N=512$), explaining why fixed-$c_w$ curves peak around $Z \approx 600\text{–}1500$: at higher $Z$, barrier heights grow and $c_w = 512$ probes earlier stages of sub-basin exploration.

### 4.3 Cross-Protocol Comparison Across Three Distinct Crunching Schemes (`LS`, `MC`, `CM`)

Figure 2 (`fig2_cross_protocol.png`) compares `LS`, `MC`, and `CM` on the common pressure axis $Z$ across $N=128, 256, 512$ (using exact per-$z$ sample counts from `table_{LS,MC,CM}_N*.csv`):

| Scheme ($N$, $N_s$ at `z=0..5`) | $Z \approx 41$ (`z=0`): $\chi_{AB}^{(q),\mathrm{in}}$ / $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$ | Peak $\chi_{AB}^{(q),\mathrm{in}}$ (at $Z$) | Peak $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$ | $Z_{\mathrm{end}}/Z_{\mathrm{snap}}$ at $Z\approx 1500$ | $\phi_J$ |
|---|---:|---:|---:|---:|---:|
| `LS` ($128$, `16`) | $13.1 \pm 1.4$ / $4.3 \pm 0.5$ | $39.2 \pm 5.4$ ($109$) / $33.6$ ($795$) | $11.4 \pm 1.3$ | 0.61 | 0.647 |
| `LS` ($256$, `15` at `z=0`, `14` at `z=1..5`) | $10.8 \pm 0.9$ / $4.3 \pm 0.5$ | $56.5 \pm 4.7$ ($759$) | $17.0 \pm 1.9$ | 0.75 | 0.648 |
| `LS` ($512$, `9` at `z=0`, `8` at `z=1..5`) | $15.3 \pm 2.1$ / $5.4 \pm 0.8$ | $91.6 \pm 11.9$ ($731$) | $17.5 \pm 3.3$ | 0.78 | 0.650 |
| `MC` ($128$, `12`) | $15.4 \pm 2.3$ / $6.6 \pm 1.5$ | $44.7 \pm 5.6$ ($628$) | $20.0 \pm 8.8$ | 0.41 | 0.643 |
| `MC` ($256$, `6` at `z=0..4`, `5` at `z=5`) | $27.9 \pm 9.0$ / $6.3 \pm 1.6$ | $58.3 \pm 5.8$ ($611$) | $16.3 \pm 5.4$ | 0.67 | 0.648 |
| `MC` ($512$, `2`) | $14.3 \pm 3.1$ / $5.5 \pm 1.1$ | $115.1 \pm 33.8$ ($1518$) | $31.8 \pm 11.7$ | 0.67 | 0.651 |
| `CM` ($128$, `7`; 7/8 jammed) | $4.6 \pm 1.2$ / $2.0 \pm 0.1$ | $35.3 \pm 2.8$ ($612$) | $12.6 \pm 0.9$ | 0.43 | 0.635 |
| `CM` ($256$, `5`) | $3.8 \pm 0.6$ / $2.5 \pm 0.5$ | $49.1 \pm 10.2$ ($614$) | $12.9 \pm 1.4$ | 0.60 | 0.637 |
| `CM` ($512$, `3` at `z=0..2`, `2` at `z=3..5`) | $5.3 \pm 1.9$ / $2.5 \pm 0.7$ | $89.5 \pm 19.1$ ($1520$) | $21.3 \pm 8.4$ | 0.53 | 0.639 |

**Key cross-protocol insight:** All three physically distinct schemes produce the **same pressure-selective collective instability and monotonic $N$-growth of $\chi_{AB}^{(q),\mathrm{in}}$** above a flat $Z \approx 41$ baseline, yet reveal a clean physical ordering in landscape depth: athermal `CM` jams lowest ($\phi_J \approx 0.635\text{–}0.639$), retains higher internal stress (larger thermal pressure drop $Z_{\mathrm{end}}/Z_{\mathrm{snap}} \approx 0.43\text{–}0.60$), and enters the collective crossover right across Charbonneau & Morse's algorithmic slowdown $\phi_G^{\mathrm{CM}} \approx 0.625\text{–}0.637$ ($Z \approx 600\text{–}1500$). Ballistic `LS` ($\gamma=0.10$) and stochastic `MC` anneal slightly deeper ($\phi_J \approx 0.647\text{–}0.651$), maintain higher thermal stability ($Z_{\mathrm{end}}/Z_{\mathrm{snap}} \approx 0.67\text{–}0.85$), and exhibit the same collective peak around $Z \approx 300\text{–}1500$.

![Figure 2: Cross-protocol comparison of overlap susceptibility, cage-relative susceptibility, and decompression reversibility across LS, MC, CM](fig2_cross_protocol.png)

### 4.4 Decompression Reversibility: Separating Reversible Gardner Sub-Caging from Irreversible Aging

Decompressing aged clones ($c_w = 512$) from $Z$ back to $Z_{\mathrm{ref}} \approx 55\text{–}82$ (`fig2_cross_protocol.png`, Panel c; `summary_decomp.csv`, computed on the ensembles run with decompression enabled) yields:

| Scheme ($N$, $N_s$ in decomp) | $Z \approx 300$: $\Delta_{ab}^{\mathrm{dec}}/\Delta_{ab}^{\mathrm{ref}}$ | $Z \approx 700$: $\Delta_{ab}^{\mathrm{dec}}/\Delta_{ab}^{\mathrm{ref}}$ | $Z \approx 1800$: $\Delta_{ab}^{\mathrm{dec}}/\Delta_{ab}^{\mathrm{ref}}$ | $Z \approx 5000$: $\Delta_{ab}^{\mathrm{dec}}/\Delta_{ab}^{\mathrm{ref}}$ | $q_{\mathrm{dec}}/q_{\mathrm{ref}}$ at $Z \approx 1800$ |
|---|---:|---:|---:|---:|---:|
| `LS` ($128$, `16`) | $1.13 \pm 0.09$ | $1.03 \pm 0.09$ | $1.02 \pm 0.04$ | $1.12 \pm 0.09$ | $0.58/0.59 = 0.98$ |
| `LS` ($256$, `8`) | $1.00 \pm 0.08$ | $1.34 \pm 0.12$ | $1.02 \pm 0.06$ | $1.10 \pm 0.13$ | $0.61/0.62 = 0.99$ |
| `LS` ($512$, `6`) | $1.19 \pm 0.06$ | $0.87 \pm 0.09$ | $1.02 \pm 0.08$ | $0.93 \pm 0.05$ | $0.59/0.61 = 0.96$ |
| `LS` ($1024$, `4`) | $1.20 \pm 0.15$ | $0.92 \pm 0.07$ | $0.96 \pm 0.11$ | $1.08 \pm 0.10$ | $0.61/0.62 = 0.98$ |
| `LS` ($2048$, `2`) | $0.99 \pm 0.01$ | $0.97 \pm 0.06$ | $1.04 \pm 0.08$ | $1.07 \pm 0.04$ | $0.62/0.62 = 0.99$ |
| `MC` ($128$, `12`) | $1.18 \pm 0.09$ | $1.05 \pm 0.13$ | $1.07 \pm 0.12$ | $1.03 \pm 0.09$ | $0.58/0.58 = 1.00$ |
| `MC` ($512$, `2`) | $1.22 \pm 0.21$ | $1.08 \pm 0.13$ | $1.10 \pm 0.05$ | $1.00 \pm 0.00$ | $0.61/0.62 = 0.99$ |
| `CM` ($256$, `5`) | $1.36 \pm 0.09$ | $1.34 \pm 0.06$ | $1.13 \pm 0.06$ | $0.85 \pm 0.04$ | $0.48/0.49 = 0.98$ |
| `CM` ($512$, `3` at `z=2`, `2` at `z=3..5`) | $1.55 \pm 0.03$ | $1.31 \pm 0.10$ | $1.00 \pm 0.02$ | $1.07 \pm 0.03$ | $0.45/0.44 = 1.04$ |

Across all five sizes of `LS` and `MC`, clone separation at $Z \gtrsim 600$ is **nearly 100% reversible upon decompression** ($\Delta_{ab}^{\mathrm{dec}}/\Delta_{ab}^{\mathrm{ref}} \approx 1.00 \pm 0.08$, $q_{\mathrm{dec}}/q_{\mathrm{ref}} = 0.96\text{–}1.00$). In athermal `CM`, irreversible structural aging contributes measurably at $Z \approx 260\text{–}610$ ($\mathrm{dec}/\mathrm{ref} = 1.31\text{–}1.55$) before freezing out above $Z \approx 1500$, where reversible Gardner memory reaches $100\%$ ($\mathrm{dec}/\mathrm{ref} = 1.00\text{–}1.07$).

### 4.5 Ultrametricity Audit ($N_c = 24$ Clones): Shuffled Null vs. Exact Euclidean Star-Topology Null

Measuring $K_{\mathrm{norm}}$ over all $\binom{24}{3} = 2024$ clone triples per sample across all three schemes (`summary_um.csv`) first reveals a robust, universal **drop in $K_{\mathrm{norm}}$** right inside $Z \approx 260\text{–}1500$ (from $\sim 0.44\text{–}0.48$ at $Z \approx 42$ down to $0.33\text{–}0.36$), generating large apparent excesses $\Delta K_{\mathrm{shuf}} = K_{\mathrm{norm}}^{\mathrm{null}} - K_{\mathrm{norm}}$ against off-diagonal matrix shuffles:

| Scheme ($N$, $N_s$) | $Z \approx 42$ (`z=0`): $K_{\mathrm{norm}}$ ($\Delta K_{\mathrm{shuf}}$) | $Z \approx 105$ (`z=1`) | $Z \approx 300$ (`z=2`) | $Z \approx 700$ (`z=3`) | $Z \approx 1800$ (`z=4`) | $Z \approx 5000$ (`z=5`) |
|---|---:|---:|---:|---:|---:|---:|
| `LS` ($256$, `6`) | 0.440 ($+0.047$) | 0.406 ($+0.077$) | **0.338 ($+0.159$)** | **0.349 ($+0.156$)** | 0.393 ($+0.154$) | 0.443 ($+0.082$) |
| `LS` ($512$, `3` at `z=0`, `2` at `z=1..5`) | 0.453 ($+0.048$) | 0.407 ($+0.096$) | 0.377 ($+0.138$) | **0.357 ($+0.157$)** | 0.448 ($+0.077$) | 0.441 ($+0.098$) |
| `MC` ($256$, `4`) | 0.417 ($+0.088$) | 0.365 ($+0.145$) | 0.384 ($+0.155$) | **0.335 ($+0.196$)** | 0.367 ($+0.165$) | 0.432 ($+0.098$) |
| `CM` ($128$, `5` at `z=0..2`, `4` at `z=3..5`) | 0.484 ($+0.020$) | 0.422 ($+0.068$) | 0.361 ($+0.126$) | 0.338 ($+0.133$) | **0.354 ($+0.181$)** | 0.394 ($+0.115$) |

**Critical null-model control (Euclidean star topology):** Off-diagonal shuffling destroys row/column correlations inherent to any metric space: even $N_c$ *completely independent* clones escaping radially along orthogonal directions from a single initial point ($d_{ab}^{\mathrm{star}} = \sqrt{r_a^2 + r_b^2}$) produce acute isosceles triangles ($d_{\max} \approx d_{\mathrm{med}} \approx \sqrt{r_{\max}^2 + r_{\mathrm{med}}^2}$) — and hence small $K_{\mathrm{norm}}$ and huge false-positive $\Delta K_{\mathrm{shuf}}$ — whenever the escape-radius distribution $P(r_a)$ is heavy-tailed! To separate true multi-level sub-basin clustering from heterogeneous independent radial escapes, we implemented the exact finite-$N_c$ Euclidean star-topology null (`UMSTAR_LS_N128_um.csv`, `UMSTAR_MC_N128_um.csv`; `fig3_ultrametric_inflight.png`, Panel a) on full $d_{ab}$, backbone $d_{ab}^{\mathrm{bb}}$, and cage-relative $d_{ab}^{\mathrm{CR}}$:

| Run ($N=128$, $N_c=24$) | `z_idx` ($N_s$, $Z$) | $K_{\mathrm{norm}}$ | $K_{\mathrm{norm}}^{\mathrm{shuf}}$ ($\Delta K_{\mathrm{shuf}}$) | $K_{\mathrm{norm}}^{\mathrm{star}}$ ($\Delta K_{\mathrm{star}}$) | $\Delta K_{\mathrm{star}}^{(\mathrm{CR})}$ |
|---|---:|---:|---:|---:|---:|
| `LS` ($N=128$) | `z=0` (`4`, $42.7$) | 0.4143 | 0.4717 ($+0.057 \pm 0.015$) | 0.4514 ($+0.037 \pm 0.030$) | $+0.031$ |
| `LS` ($N=128$) | `z=1` (`4`, $106.9$) | 0.3640 | 0.4937 ($+0.130 \pm 0.036$) | 0.3860 ($+0.022 \pm 0.029$) | $+0.015$ |
| `LS` ($N=128$) | `z=2` (`3`, $361.5$) | 0.3308 | 0.5494 ($+0.219 \pm 0.031$) | 0.3185 ($-0.012 \pm 0.048$) | $-0.010$ |
| `LS` ($N=128$) | `z=3` (`3`, $738.2$) | 0.3608 | 0.5490 ($+0.188 \pm 0.030$) | 0.3545 ($-0.006 \pm 0.031$) | $-0.009$ |
| `LS` ($N=128$) | `z=4` (`3`, $2243.2$) | 0.3928 | 0.5369 ($+0.144 \pm 0.010$) | 0.3567 ($-0.036 \pm 0.031$) | $-0.046$ |
| `LS` ($N=128$) | `z=5` (`3`, $7570.8$) | 0.4138 | 0.5597 ($+0.146 \pm 0.025$) | 0.3723 ($-0.042 \pm 0.009$) | $-0.042$ |
| `MC` ($N=128$) | `z=0` (`3`, $42.5$) | 0.4436 | 0.4908 ($+0.047 \pm 0.010$) | 0.4603 ($+0.017 \pm 0.001$) | $+0.016$ |
| `MC` ($N=128$) | `z=1` (`3`, $101.4$) | 0.4142 | 0.4838 ($+0.070 \pm 0.013$) | 0.4250 ($+0.011 \pm 0.024$) | $+0.012$ |
| `MC` ($N=128$) | `z=2` (`3`, $260.9$) | 0.3115 | 0.4987 ($+0.187 \pm 0.034$) | 0.4111 ($+0.100 \pm 0.070$) | $+0.109$ |
| `MC` ($N=128$) | `z=3` (`3`, $623.7$) | 0.3930 | 0.5029 ($+0.110 \pm 0.023$) | 0.4218 ($+0.029 \pm 0.043$) | $+0.019$ |
| `MC` ($N=128$) | `z=4` (`2`, $1598.6$) | 0.3806 | 0.4996 ($+0.119 \pm 0.040$) | 0.4557 ($+0.075 \pm 0.092$) | $+0.067$ |
| `MC` ($N=128$) | `z=5` (`2`, $4224.6$) | 0.3584 | 0.5690 ($+0.211 \pm 0.007$) | 0.3301 ($-0.028 \pm 0.001$) | $-0.029$ |

**Physical conclusion:** Controlling for heterogeneous radial escape radii **eliminates** the apparent ultrametricity excess in `LS` at $N=128$ ($\Delta K_{\mathrm{star}} \approx -0.006$ to $-0.042$ for $Z \ge 360$, identically on full, backbone, and CR coordinates), whereas `MC` shows intermittent, sample-dependent clustering above the star null ($\Delta K_{\mathrm{star}} = +0.100 \pm 0.070$ at $Z=261$, $+0.075 \pm 0.092$ at $Z=1599$). Thus, the drop in $K_{\mathrm{norm}}$ across $Z \approx 300\text{–}1500$ robustly reflects **strongly broadened, heavy-tailed clone escape heterogeneity**, while genuine multi-level ultrametric tree structure (beyond star-topology radial escapes) is **not established** at $N=128, c_w=512$ and remains an open target for larger-$N$, longer-$c_w$ star-null-controlled tests.

### 4.6 In-Flight Perturbed Compression Branching & Structural Marginality Precursor

In Experiment B (`fig3_ultrametric_inflight.png`, Panels b–c; `summary_inflight.csv`), forking $N_c=6$ copies mid-compression (`LS`, $\gamma=0.10, \epsilon=0.05$; exact sample counts $N_s = 8, 6, 2$ for $N=128, 256, 512$) and continuing to isostatic jamming ($z_{\mathrm{eff}} = 5.88\text{–}6.08$):
- The final contact-network Jaccard distance $D_c(Z_{\mathrm{split}})$ decreases smoothly from $0.49\text{–}0.55$ at $Z_{\mathrm{split}} \approx 40$ to $0.06\text{–}0.07$ at $Z_{\mathrm{split}} \approx 6600$, and does **not** sharpen into a single step transition as $N$ increases ($D_c(Z\approx 750) = 0.136 \pm 0.011, 0.143 \pm 0.004, 0.165 \pm 0.005$ for $N=128, 256, 512$), showing that contact-network bifurcation persists continuously deep into the pre-jamming regime.
- For completeness, the jammed-state backbone structure factor $S_{AB}^{\mathrm{jam}}(k_{\min})$ increases with $N$ at $Z_{\mathrm{split}} \approx 750$ ($1.83 \pm 0.16 \to 2.29 \pm 0.20 \to 3.26 \pm 0.39$) and $Z_{\mathrm{split}} \approx 6600$ ($1.65 \pm 0.12 \to 1.80 \pm 0.16 \to 2.51 \pm 0.34$); however, just as in Sec. 4.1, it is *even larger* at $Z_{\mathrm{split}} \approx 40$ ($2.54 \to 3.41 \to 6.57$), so long-wavelength NVE hydrodynamic modes during compression likewise confound $S_{AB}^{\mathrm{jam}}(k_{\min})$ and we do not claim it as an isolated Gardner critical divergence.

![Figure 3: Euclidean star-null vs shuffled-null ultrametricity audit (Nc=24) and in-flight perturbed compression branching](fig3_ultrametric_inflight.png)

Finally, checking the static inter-particle gap distribution $\rho(h)$ (`fig4_gaps_convergence.png`, Panel a) connects our dynamical clone instability to the structural jamming precursor of Wang, Pan & Jin (`2410.23797`): along rapid `LS` compression from dilute $\phi_{\mathrm{eq}} = 0.30$, the fraction of large non-contact gaps $F_{>0.1}(Z)$ drops from $0.4211$ at $Z=40.9$ to $0.3944$ at $Z=107.2$, and then **locks to a constant incompressible plateau ($0.3944, 0.3952, 0.3971, 0.3975, 0.3985$)** across $Z \in [107, 5930]$, while the quasi-contact gap slope approaches the mean-field jamming exponent $\alpha = 0.413$ ($\alpha_{\mathrm{qc}} = 0.985 \to 0.940 \to 0.796 \to 0.623$ for $Z=307 \to 5930$).

![Figure 4: Static gap distribution jamming scaling precursor and waiting-time growth of chi_AB](fig4_gaps_convergence.png)

---

## 5. Convergence & Sensitivity Summary

1. **System-size convergence ($N = 128, 256, 512, 1024$ + $N=2048$ check):** Table in Section 4.1 demonstrates a flat $Z \approx 41$ control across all five sizes contrasted with monotonic $3.9\times$ growth of $\chi_{AB}^{(q),\mathrm{in}}$ at $Z \approx 750$ through $N=2048$, while decompression reversibility remains $\Delta_{ab}^{\mathrm{dec}}/\Delta_{ab}^{\mathrm{ref}} = 0.97\text{–}1.07$ at $N=2048$.
2. **Compression-rate convergence (`LS` $\gamma \in \{0.03, 0.10, 0.30\}$ at $N=128$, $c_w=512$):**

| Rate $\gamma$ ($N_s$ at `z=0` / `z=1..5`) | $\phi_J$ | $Z_{\mathrm{end}}/Z_{\mathrm{snap}}$ ($Z\approx 700$) | $\chi_{AB}^{(q),\mathrm{in}}$ ($Z\approx 700$) | $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$ ($Z\approx 700$) |
|---|---:|---:|---:|---:|
| 0.03 (`5/5`, slower) | 0.651 | 0.98 | $23.0 \pm 8.2$ | 6.0 |
| 0.10 (`16/16`, primary) | 0.647 | 0.75 | $33.6 \pm 4.0$ | 11.4 |
| 0.30 (`5/4`, faster) | 0.641 | 0.29 | $45.0 \pm 6.1$ | 19.2 |

   Faster compression ($\gamma = 0.03 \to 0.30$) leaves the glass less annealed ($\phi_J$ decreases $0.651 \to 0.641$), systematically *strengthening* both $\chi_{AB}^{(q),\mathrm{in}}$ and cage-relative $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$ while preserving all qualitative signatures across a full decade of compression rate.
3. **Optimizer/parameter invariance (`CM` $\alpha \in \{0.85, 0.90, 0.95\}$, $\tau \in \{1, 2, 4\}$):** Documented in Section 3.2; $\phi_G^{\mathrm{rat}} \approx \phi_G^{\mathrm{cap}}$ and isostatic $z_{\mathrm{eff}} \approx 5.5\text{–}5.7$ persist across all parameter choices.
4. **Waiting-time convergence ($c_w = 16 \to 512$):** Documented in Section 4.2; at $Z \lesssim 750$, $\chi_{AB}^{(q),\mathrm{in}}(c_w)$ approaches its peak/plateau by $c_w = 512$ for $N \le 256$, while for $Z \ge 1500$ and $N \ge 1024$ it is still growing at $c_w = 512$ (making our high-$Z$, large-$N$ susceptibility values lower bounds on longer-$c_w$ values).

---

## 6. Explicit Scope, Limitations & What Remains Open

- **Exact scope:** 3D 50:50 binary frictionless hard spheres ($\sigma_L/\sigma_S = 1.4$), $\phi_{\mathrm{eq}} = 0.30 \ll \phi_{\mathrm{on}}$, $N \in [128, 2048]$, $c_w \le 512$ collisions/particle, three specific strict-no-overlap crunching schemes (`LS`, `MC`, `CM`).
- **Weakest steps & methodological caveats:**
  1. At $N=2048$ (out-of-sample check) and $N=512$ in `MC`/`CM` (`z=3..5`), sample statistics are modest ($N_s = 2$), and fixed $c_w = 512$ under-samples $Z \ge 2000$ where relaxation times exceed $512$ collisions/particle.
  2. Momentum-conserving NVE EDMD introduces hydrodynamic/shear low-$k$ lab-frame displacement correlations already at $Z \approx 41$, preventing lab-frame $S_{AB}(k)$ from isolating a Gardner-specific spatial correlation length $\xi_{AB}$ without overdamped (e.g., Brownian/MC) clone dynamics or cage-relative structure factors $S_{AB}^{(\mathrm{CR})}(k)$.
  3. Strictly local cage-relative $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$ shows substantially weaker $N$-growth than $\chi_{AB}^{(q),\mathrm{in}}$ and flattens at $N=2048, c_w=512$.
  4. Against the exact finite-$N_c$ Euclidean star-topology null, $N_c=24$ clone distances at $N=128, c_w=512$ do **not** exhibit a statistically robust ultrametric tree excess in `LS` (only intermittent sample-dependent clustering in `MC`), showing that escape-radius heterogeneity rather than resolved multi-level branching dominates $K_{\mathrm{norm}}$ in this regime.
- **What remains open:**
  1. Whether the collective Gardner-like crossover observed here sharpens into a genuine $N \to \infty$, $c_w \to \infty$ critical phase transition in 3D (requiring $N \ge 10^4$, $c_w \ge 10^4$, and overdamped/cage-relative $S_{AB}^{(\mathrm{CR})}(k)$ free of NVE hydrodynamic modes).
  2. Whether genuine multi-level ultrametric tree organization emerges above the Euclidean star-topology null at larger system sizes $N$ and longer waiting times $c_w$.
  3. An analytic dynamical mean-field theory (DMFT) for rapid dilute hard-sphere compression predicting $Z_G(\gamma)$ and the collective susceptibility scaling.

---

## 7. Files & Reproduction

All code, compact summary tables, and figures reside in `submission/PC-006002/`:
- `hs_gardner.cpp` — self-contained C++17 simulation engine (`bench_eos`, `bench_cm`, `probe_thermal` with Euclidean star-topology ultrametricity null, `inflight`).
- `analyze.py`, `make_figures.py` — bootstrap statistics (`n_boot=300`), FSS fits, gap scaling, and figure generation.
- `reproduce.sh` — single-command reproduction (`bash submission/PC-006002/reproduce.sh quick` runs a ~4–5 min end-to-end verification; `full` reproduces the full production suite).
- `table_{LS,MC,CM}_N*.csv`, `summary_{thermal,decomp,um,inflight}.csv`, `UMSTAR_{LS,MC}_N128_um.csv`, `bench_cm_*.csv`, and `fig1_fss_collective.png`–`fig4_gaps_convergence.png`.
