# Arrangement and Orientation of Dislocation Scars in Large Spherical Crystals (`PC-015712`)

## Executive Summary

We combine (i) exact zero-free-parameter spherical continuum and discrete-dislocation (BNT) elasticity with full **$12m$-angle global optimization of all individual radial arm angles** (superseding the restricted 12-orientation equal-angle $2\pi/m$ family, which we retain for comparison), (ii) exact flat-space 2D triangular-lattice elastic constants, dislocation core energies, and converged symmetric-tilt grain-boundary (GB) energies, (iii) empirical geometric analysis of all 53 public Cambridge Cluster Database (CCD) Riesz $s=1$ minima ($N=512\text{--}9913$), and (iv) controlled pure-CPU spherical energy minimizations across **10 isotropic repulsive potentials** — Riesz $V(r)=r^{-s}$ for $s\in\{0\,(\text{log}), 0.5, 1, 2, 3, 6, 12\}$ and Yukawa $V(r)=e^{-\kappa r}/r$ for $\kappa a\in\{2, 4, 6\}$ — spanning three system-size panels ($N\approx 2800$, $N\approx 5800$, and $N\approx 9600\text{--}9972$).

**Key quantitative answers to `PC-015712`:**

1. **Arm-number selection $m^*(R/a)$ (continuum + Read–Shockley balance, zero free parameters):**
   Around each of the 12 icosahedral $+1$ disclinations, dividing the exact radial screening charge density $\rho(r)=\frac{2\pi}{ma}(\cos(r/R)-5/6)$ into $m$ equal-charge ($1/m$), full-length ($\theta_c=\cos^{-1}(5/6)=33.56^\circ$) radial tilt walls trades inter-arm multipole excess $E_{\text{mp}}(m)$ (single-cell log-log decay $\propto m^{-3.655}$ for $m=3\text{--}16$, approaching $m^{-4}$) against Read–Shockley finite-spacing self-energy $E_{\text{RS}}(m)/(YR^2) = 12\,\frac{N_d^{\text{coef}}}{8\pi}\frac{a}{R}\ln m = 0.194099\,(a/R)\ln m$ (where $N_d^{\text{coef}} = \frac{\pi}{3}(\sqrt{11}-5\cos^{-1}(5/6)) = 0.40651902$). Unconstrained, this balances as **$m^*(R/a) \propto (R/a)^{1/4} \propto N^{1/8}$**. Whereas in a flat crystal (Travesset 2003) perfect screening cancels the $O(YR^2)$ energy for every $m$ so Read–Shockley favors small $m$ (ideally $m=2$), and in the thermodynamic-limit curved-crystal continuum model (Travesset 2016, near Eq. 21) $m$ and orientation remain degenerate at leading order, on $S^2$ the positive $O(YR^2)$ inter-arm multipole energy competes with Read–Shockley to lift the degeneracy quantitatively. Because equal-angle ($2\pi/m$) stars are **not stationary** under individual arm-angle variations for $m\notin\{1,5\}$, we globally optimize **all $12m$ individual arm angles** with exact analytical gradients ($|g|_\infty \le 3.7\times 10^{-11}$ at $n_q=24$, verified at $n_q=16, 32, 48\to\infty$, via strictly positive-definite $12m\times 12m$ Hessians for all $m=1\text{--}10$, and via independent $I_h$-aligned spatial hemisphere-crossover genetic algorithm + simulated annealing runs). Every optimum keeps arms well separated ($\min\Delta\phi \ge 43.5^\circ$ for $m\le 7$, $\ge 31.9^\circ$ for $m\le 10$), yielding the strictly ordered lower-envelope preferred sequence **$m = 1 \to 2 \to 3 \to 4 \to 5 \to 7 \to 8 \to 10$** (at $n_q=24$):
   - $m=1\to 2$: $R_c/a = \mathbf{10.47}$ ($N_c = \mathbf{1{,}592}$) — above the empirical CCD $s=1$ onset where $m=1$ dominates $N=512\text{--}900, 920$ ($R/a \le 7.96$) and compact core-sharing $m=2$ enters at $N=912\text{--}972$ ($R/a = 7.93\text{--}8.18$), while consistent with radial-dipole discrete BNT ($m=1\to 2$ between $N=1382$ and $N=2502$);
   - $m=2\to 3$: $R_c/a = \mathbf{38.55}$ ($N_c = \mathbf{21{,}558}$) — above the empirical CCD $s=1$ $m=2,3$ regime at $N=2192\text{--}5872$ ($R/a = 12.3\text{--}20.1$), and consistent with discrete BNT including bent $T_h$ $m=2$ scars;
   - $m=3\to 4$: $R_c/a = \mathbf{93.69}$ ($N_c = \mathbf{127{,}362}$), followed by $m=4\to 5$: $R_c/a = \mathbf{160.22}$ ($N_c = \mathbf{372{,}510}$) — releasing individual arm angles lowers $m=4$ by $-23.7\%$ (`0.00048319` vs `0.00063344`), substantially widening the $m=4$ window ($1.27\times 10^5\text{--}3.73\times 10^5$) while preserving the strict $3\to 4\to 5$ ordering (no direct $3\to 5$ jump);
   - Above $m=5$: because commensurate chiral-$I$ $m=5$ sits anomalously low, the lower envelope still narrowly bypasses $m=6$ via $m=5\to 7$ at $R_c/a = \mathbf{508.07}$ ($N_c = \mathbf{3.75\times 10^6}$; pairwise $5\to 6$ lies at $R_c/a = 517.93$, $6\to 7$ at $496.89$), followed by $7\to 8$ at $895.99$ ($1.16\times 10^7$) and $8\to 10$ at $1445.71$ ($3.03\times 10^7$, bypassing $m=9$ next to commensurate chiral-$I$ $m=10$). *(Within the restricted equal-angle $2\pi/m$ family retained for comparison only, the non-stationary equal-angle energies would instead place $1\to 2\to 3\to 4\to 5$ at $R_c/a = 10.98, 31.90, 90.94, 102.97$ and $5\to 7$ at $584.4$.)*

2. **Scar shapes, relative orientations, and chiral $I$-symmetry bifurcation:**
   - For **$m=1$**, the converged global minimum ($E^* = 0.01596703\,YR^2$ at $n_q=24$) has exact pyritohedral **$T_h$ symmetry** (order 24): all 12 arms point directly along dodecahedral face-center directions ($|\alpha_{\text{arm}}| = 36.00^\circ \pm 0.00^\circ$, hitting 12 distinct icosahedral faces), every nearest-neighbor arm pair has the identical $\mathbb{R}^3$ angle $116.57^\circ$, antipodal arms are strictly anti-parallel ($180^\circ$), and the total dipole sum vanishes.
   - For **$m=2$**, full 24-angle global optimization at full screening length ($\theta_c=33.56^\circ$) confirms that **$T_h$-symmetric bent scars** with opening angle **$\delta^* = 129.90^\circ$** ($E^* = 0.00312097\,YR^2$ at $n_q=24$, **$-15.98\%$** below straight $180^\circ$ `0.00371451`, min inter-vertex tip separation $27.66^\circ$ vs $21.92^\circ$) are the uncontested global minimum (no symmetry-broken 24-angle state goes lower). Sweeping arm length $\theta_{\text{end}}$ with all 24 angles unlocked shows smooth bending away from $180^\circ$ that is negligible at finite scar lengths ($\le 0.012\%$ below straight $180^\circ$ for $\theta_{\text{end}}\le 20^\circ$, $-0.30\%$ at $25^\circ$, $-1.60\%$ at $28^\circ$) before accelerating near the Voronoi boundary ($\beta_{\text{NN}}/2=31.72^\circ$) and locking to $T_h$ bent scars for $\theta_{\text{end}}\ge 31^\circ\text{--}32^\circ$.
   - For **incommensurate $m=3, 4, 6, 7, 8, 9$** and **$m=10$**, relaxing all $12m$ individual arm angles lowers the full-length elastic energy by **$13.5\%\text{--}27.3\%$** relative to equal-angle $2\pi/m$ stars while preserving well-separated arms and clean point-group symmetries: **$m=3$** relaxes to **$S_6$** (`0.00107920`, $-13.48\%$, gaps `95.4°–141.1°`, beating fixed $120^\circ$ `0.00124737` and crystallographic $72^\circ/144^\circ/144^\circ$ `0.00180777`); **$m=4$** relaxes to **$D_3$** (`0.00048319`, $-23.72\%$, gaps `69.6°–103.3°`); **$m=6$** to **$D_3$** (`0.00014454`, $-17.54\%$, gaps `51.1°–66.5°`); **$m=7$** to **$S_6$** (`0.00008433`, $-16.66\%$, gaps `43.5°–58.3°`); **$m=8$** to **$S_6$** (`0.00005540`, $-19.28\%$); **$m=9$** to **$C_2$** (`0.00004007`); and commensurate **$m=10$** locks into exact **chiral $I$** symmetry (order 60, `0.00002544`, $-27.34\%$, alternating intra-vertex gaps `31.89° / 40.11°`). As with $m=2$, arm-length sweeps for $m=3, 4$ show deviations from equal $2\pi/m$ spacing are tiny at finite lengths ($\le 0.014\%$ for $\theta_{\text{end}}\le 20^\circ$, $\le 0.23\%$ at $25^\circ$) and grow sharply only above $\theta_{\text{end}}\approx 28^\circ\text{--}30^\circ$.
   - For **$m=5$** (the smallest $m>1$ commensurate with icosahedral symmetry), **fully unlocked 60-angle optimization** confirms that exact equal-angle ($72.00^\circ$) spacing remains the uncontested global minimum at every arm length: exact achiral $I_h$ face-directed orientation **$\alpha^* = 36.00^\circ = \pi/5$** (matching Travesset 2003's flat-crystal $\pi/5$ direction, here selected by continuum inter-vertex coupling) for all $\theta_{\text{end}} \le 29^\circ$, followed by a **sharp chiral bifurcation at $\theta_{\text{end}} \approx 29^\circ\text{--}30^\circ$** into uniform chiral **$I$ symmetry** (order 60, all 60 arms sharing the same handedness): at full screening length $\theta_{\text{end}} = \theta_c = 33.56^\circ$, **$\alpha^* = 19.57^\circ$** ($E^* = 0.00021287\,YR^2$ at $n_q=24$, `0.00021313` at $n_q=16$, beating the next-lowest 60-angle basin by $+12.2\%$), lowering elastic energy by **$3.80\times$** vs vertex-directed $I_h$ ($\alpha=0^\circ$) and **$2.18\times$** vs face-directed $I_h$ ($\alpha=36^\circ=\pi/5$). For shorter arms ($\theta_{\text{end}} \le 20^\circ$), the $m=5$ twist profile is flat within $\le 0.27\%$.
   - **Empirical clarification at $N=9912$:** CCD $N=9912$ is exact Caspar–Klug `CK(23,13) - 60` ($T=997$, $\alpha_{\text{CK}}=20.89^\circ$), with 12 identical $I$-symmetric double-ring $m=5$ stars ($N_7=120$, arm angle $\alpha_{\text{arm}}=+7.51^\circ\pm 0.00^\circ$ from nearest-neighbor vertex directions, outer radius $12.1^\circ$). Because $12.1^\circ \ll 29^\circ$, its uniform chirality is locked by the **host Caspar–Klug lattice** (and at $m=0$, $\alpha_{\text{CK}}=0^\circ$ already suffers a $+0.057\text{ to }+0.252\,Ya^2/\text{vtx}$ penalty relative to $\alpha_{\text{CK}}=21^\circ\text{--}30^\circ$ across all 10 potentials and all sizes $N=2772\text{--}9972$), while the $\alpha^*=19.57^\circ$ elastic bifurcation operates asymptotically once $\theta_{\text{end}}\gtrsim 29^\circ$. Its staggered 5-fold inner ring saves $-0.182\,Ya^2/\text{vtx}$ in BNT elastic energy relative to collinear radial dipoles at the same shell radii.

3. **Microscopic interaction dependence (Riesz $s=0\to 12$ and Yukawa $\kappa a=2\to 6$):**
   - Exact 2D triangular-lattice Poisson ratio is **$\nu(s)=1$ for $0\le s\le 2$** and **$\nu(s)=\frac{s+6}{3s+2}$ for $s>2$** ($0.8182$ at $s=3$, $0.6000$ at $s=6$, $0.4737$ at $s=12$, $1/3$ as $s\to\infty$); for Yukawa, $\nu(\kappa a)$ drops smoothly from $0.9608$ ($\kappa a=0.5$) to $0.5354$ ($\kappa a=8$).
   - Flat-space symmetric-tilt GB energies (box- and cutoff-converged at $L_x=30.7\text{--}46.3a$) show a **nearly universal** low/high-angle ratio $E_d(7.34^\circ)/E_d(27.80^\circ) \in [2.69, 2.85]$ across Riesz $s=3,6,12$ and Yukawa $\kappa a=2,4$ — so **continuum Read–Shockley slope changes do not drive the strong potential dependence**.
   - Instead, **zero-free-parameter discrete BNT** evaluated on real optimized defect coordinates collapses all 6 Panel A motifs onto a single effective core-energy shift per potential ($E_d^{\text{BNT}}/(Ya^2)\approx +0.001\text{ to }+0.009$ at $s=0\text{--}2$, dropping monotonically to $-0.027\text{ to }-0.036$ at $s=12$), accompanied by strengthening **5/7 steric asymmetry** ($r_5/a$ in bare `CK(12,7)` compresses from $0.9411\to 0.8926$, while $r_7/a$ in `CCD2832` dilates from $1.0619\to 1.0950$, and $d_{57}/a$ in `m2_CCD3182` stretches from $0.9030\to 0.9383$).
   - **Consequence — universal drop of $m^*$ and rosette instability at short range / low $\nu$:**
     - **Direct CCD cross-relaxation ($N=1382\text{--}4352$):** Every tight 11-site $m=5$ rosette in $N=1382, 2000, 2502, 2832$ (and all **12/12** rosettes in $N=9912$ in Panel B9900!) **spontaneously collapses** at $s=12$ ($\nu=0.474$), shedding dislocations ($N_7$: $45\to 31$, $48\to 36$, $42\to 38$, $72\to 48$, $120\to 96$). At fixed $N_7$, mean $m$ drops monotonically with $s$ and $\kappa a$: $N=2192$ ($N_7=36$) drops $2.83\to 2.25$; $N=4352$ ($N_7=60$) drops $3.83\to 3.17$ (Riesz $0\to 12$) and $3.83\to 3.58$ (Yukawa $2\to 6$).
     - **Panel A exact ($N\approx 2800$, normalized screening efficiency $\eta = -e_{\text{def}}/(c_0 (R/a)^2/12)$):** `m23_rosV2_10_10_a30` ($N=2882$, $m=\{3:12\}$) crosses above `m5ros_CCD2832_a18` ($N=2832$, $m=\{5:12\}$) **monotonically** between `coulomb 1.0` ($\Delta\eta = -0.0024$) and `riesz 2.0` ($+0.0009$), widening through `riesz 3.0` ($+0.0037$), `riesz 6.0` ($+0.0061$), and `riesz 12.0` ($+0.0196$), and in Yukawa from `ka=2.0` ($-0.0003$) to `ka=4.0` ($+0.0035$) and `ka=6.0` ($+0.0062$).
     - **Panels B5800 ($N\approx 5800$) and B9900 ($N\approx 9600\text{--}9972$):** At $N\approx 5800$, `m=3` (`N7=48`) beats intact 1-ring `m=5` buttons (`N7=60`) on **4/6 potentials** (`log 0.0`, `coulomb 1.0`, `riesz 3.0`, `riesz 6.0`, by `+0.022..+0.033` in $\eta$), while at `yukawa 4.0` both relaxed into `m={5:12}, N7=60` and at `riesz 12.0` `rosV2_18_9` collapsed to `m={2:12}, N7=48` (both `N7=48`). At $N\approx 9700$, `m=3` (`N7=48`) beats 1-ring `m=5` buttons (`N7=60`) at `coulomb 1.0` and `riesz 3.0`, while the staggered 2-ring `m=5` rosette `CCD9912` (`N7=120`) leads at $s=1,3$ and $\kappa a=4$ ($\eta=0.661\text{--}0.695$, matching BNT `0.641` at $s=1$) before all 12/12 rosettes collapse at $s=12$ (`N7: 120->96`). See §7.2–7.3.

*(Note on prior work and access disclosures: We opened and checked `arXiv:cond-mat/9911379`, `cond-mat/0206144`, `cond-mat/0310122`, `cond-mat/0509777`, `1312.4621`, `1408.3473`, `2002.02446`, `2610.08122`, and `2611.17776`, plus all 53 CCD `s=1` files. APS links for `PhysRevE.94.063001` (Travesset 2016) and `PhysRevResearch.6.043098` (Davidyan et al. 2024) returned HTTP 403 and were **not** bypassed; we compare with Travesset 2016 using its published abstract, the problem summary, and the reviewer's note on Eq. 21.)*

---

## 1. Literature Triage, Comparison with Travesset (2003, 2016), and What Our Results Add

Exact search queries and access status are recorded in [searches.txt](file://searches.txt). Papers downloaded and verified directly:

- **Bowick, Nelson, Travesset (BNT), *PRB* 62, 8738 (2000)** (`arXiv:cond-mat/9911379`): derives the covariant elastic Hamiltonian on $S^2$ with biharmonic Green's function $\chi(\beta)$ (Eqs. 28–29).
- **Bowick, Cacciuto, Nelson, Travesset (BCNT), *PRL* 89, 185502 (2002)** (`arXiv:cond-mat/0206144`): gives icosahedral bare energy $a_1(1)=1.10494$ and explicitly defers *"a reliable determination of the optimal number of arms within a grain boundary"* to future work.
- **Travesset, *PRB* 68, 115421 (2003)** (`arXiv:cond-mat/0310122`): studies $m$-arm radial grain boundaries screening an isolated disclination in a **flat** 2D triangular crystal (free boundary conditions, $R \le 200$) via continuum linear elasticity and a discrete harmonic bond-and-angle elastic model (Eq. 15) with tunable Lamé constants $(\mu,\lambda)$. Key findings:
  1. *Choice of $m$ in flat space (Secs. II, V.E, VII.C):* At perfect screening ($s_{\text{eff}} = s - mb/D = 0$, or $2\sin(\pi/(6m)) = b/D$), the quadratic $O(YR^2)$ disclination energy cancels identically for *every* $m$, leaving only the linear-in-$R$ Read–Shockley + core energy (Eqs. 11–13), which grows logarithmically with $m$ ($\propto \ln m$) at large $m$. Thus in flat space Read–Shockley favors smaller $m$ (analytically $m=2$ is lowest), while numerically for $R \le 200$ he finds $m = 2\text{--}5$ nearly degenerate within core-energy/numerical precision and $m = 7, 10$ higher in energy.
  2. *Angle $\Psi = \pi/5$ for $m=5$ (Secs. IV, V.D):* For a single flat disclination, continuum elasticity is rotationally invariant in the grain orientation $\Psi \in [0,\pi/m)$. Numerically on the discrete triangular lattice, Travesset compares $\Psi = 0, \pi/10, \pi/5$ for $m=5$ and finds that **discrete lattice constraints on the Burgers vectors** select **$\Psi = \pi/5$ ($36^\circ$)**, producing straight, regular arms (Fig. 10) vs jagged arms at $\Psi = 0$ (Fig. 11) with higher energy (Fig. 8).
  3. *Universality across elastic constants (Sec. VI):* After subtracting the non-universal core energy $E_{\text{core}} = c(\mu,\lambda) Y a^2$ (Table I), the scaling energy $\mathcal{Q}$ collapses across Poisson ratios $\nu$ to $<0.1\%$.
- **BCNT, *PRB* 73, 024115 (2006)** (`arXiv:cond-mat/0509777`): tabulates $\eta(s), \theta(s)$ (Table I) for $1/r^s$ ($0<s<2$), illustrates $m=2$ scars and $m=5$ pentagonal buttons, and explicitly leaves *"the number of arms within the grain boundary, the actual variable spacing between dislocations within the grain and the length of the grains as a function of the number of particles"* open.
- **Azadi & Grason, *PRL* 112, 225502 (2014)** (`arXiv:1312.4621`): neutral boundary-to-bulk forked scars on a spherical cap (no $+1$ disclinations).
- **Roshal, Myasnikova, Rochal, *Phys. Lett. A* 379, 372 (2015)** (`arXiv:1408.3473`): slightly broken icosahedral CK structures for $600\le N\le 1000$, $s=1$.
- **Travesset, *PRE* 94, 063001 (2016)** (accepted manuscript at `https://link.aps.org/accepted/10.1103/PhysRevE.94.063001`, HTTP 403 — not accessed directly; summarized from published abstract, problem record, and reviewer note): derives the thermodynamic-limit ($a/R \to 0$) perfectly screened continuum solution on curved manifolds via a geometric parallel-transport connection, showing that the spherical ground state consists of 12 dressed disclinations on an icosahedron (interacting via $1/\sin(\text{geodesic distance})$) and noting near Eq. (21) that **both the arm number $m$ and the scar orientation belong to a degenerate continuum family at leading order**, with **finite-spacing terms lifting the degeneracy**.
- **García-Aguilar, Fonda, Giomi, *PRE* 101, 063005 (2020)** (`arXiv:2002.02446`): continuum dislocation-flux model fixing $m=5$ dodecahedral sinks; no comparison of $m$ or microscopic interaction potentials. *(Normalization note: Table I prints $c_0=0.1031$ for $L\to\infty$, whereas our verified BNT normalization gives $E_{\text{bare}}/(YR^2)=0.02636671$, i.e., $E_{\text{bare}}/(YR^2/2)=0.05273342$, approximately half of $0.1031$.)*
- **Davidyan et al., *Phys. Rev. Research* 6, 043098 (2024)** (`https://journals.aps.org/prresearch/pdf/10.1103/PhysRevResearch.6.043098`, HTTP 403 — not accessed directly): shows a cloud-to-scar transition with ion concentration and models relative orientations for preassigned geodesic scars with two endpoints.
- **Amore & Wales, *J. Chem. Phys.* 165, 164104 (Oct 2026)** (`arXiv:2610.08122`): OSHBH Thomson ($s=1$) configurations up to $N=9913$ (Figs. 7–8 show $m=2,3$ at $N=4352,5792,5872$ and $m=5$ double-ring stars at $N=9911\text{--}9913$). Fig. 11 empirically finds chiral point groups $I, O, T$ belong to a lower energy branch than achiral $I_h, O_h, T_h$ for $N\le 2000$. No arm-number/orientation theory or potential scan.
- **Shao, Wang, Liu, Peng (Nov 2026)** (`arXiv:2611.17776`): certified improvements at $N=912, 1382, 2502$ keeping the same defect inventories; note their certified $N=2502$ energy `3060842.1789773580` is already above the live CCD file `points_2502_1.dat` (`3060842.156291906`).

### What Our Results Add Beyond Travesset (2003) and Travesset (2016)
1. **Quantitative lifting of the $m$- and orientation degeneracy on $S^2$:** In Travesset (2016), the perfectly screened thermodynamic-limit continuum density leaves $m$ and scar orientation degenerate at leading order (near Eq. 21), deferring degeneracy lifting to finite-spacing corrections; in Travesset (2003) in flat space, perfect screening cancels $O(YR^2)$ for every $m$, so the $\ln m$ Read–Shockley term favors small $m$ (ideally $m=2$). On $S^2$, localizing the radial screening charge onto $m$ finite-length grain boundaries leaves a strictly positive, $m$- and arm-angle-dependent $O(YR^2)$ inter-arm multipole excess $E_{12v}^*(m)$ that competes against the $O(YaR)\ln m$ Read–Shockley self-energy. Globally optimizing all $12m$ individual arm angles lifts both degeneracies with zero free parameters, yielding an increasing scaling $m^*(R/a)\propto (R/a)^{1/4}\propto N^{1/8}$ and concrete crossovers $m=1\to 2\to 3\to 4\to 5\to 7\to 8\to 10$.
2. **Inter-vertex continuum orientation selection, non-uniform arm shapes, and chiral $I$ bifurcation away from $\pi/5$:** Whereas an isolated flat disclination (Travesset 2003) is rotationally invariant in continuum elasticity and selects $\Psi=\pi/5$ for $m=5$ only via discrete lattice Burgers-vector constraints, on $S^2$ inter-vertex elastic coupling selects specific global symmetries already in isotropic continuum elasticity: $T_h$ face-directed arms ($\alpha=36^\circ$) for $m=1$; non-uniform well-separated arm geometries ($T_h$ bent $129.90^\circ$ for $m=2$, $S_6$/$D_3$ for $m=3,4,6,7,8$, alternating chiral $I$ for $m=10$) once arms approach the Voronoi boundary ($\theta_{\text{end}}\gtrsim 28^\circ\text{--}31^\circ$); and for $m=5$ exact equal-angle ($72^\circ$) achiral $I_h$ $\alpha=36^\circ=\pi/5$ for $\theta_{\text{end}}\le 29^\circ$ followed by a sharp **chiral $I$ bifurcation** above $\theta_{\text{end}}\approx 29^\circ\text{--}30^\circ$ to $\alpha^*=19.57^\circ$ (verified with all 60 arm angles free, beating $\alpha=\pi/5$ by $2.18\times$). At finite $N=9912$ ($r_{\max}=12.1^\circ\ll 29^\circ$), chirality is instead locked by the host Caspar–Klug lattice.
3. **Microscopic pair-potential dependence beyond harmonic continuum universality:** Extending Travesset (2003)'s core-subtracted universality across Lamé constants in a harmonic lattice model, we evaluate exact elastic moduli, converged flat tilt-GB ratios ($2.69\text{--}2.85$, confirming near-universal continuum slopes), and local spherical relaxations across 10 pair potentials (Riesz $s=0\text{--}12$, Yukawa $\kappa a=2\text{--}6$). We show that nonlinear 5/7 steric asymmetry and a monotone BNT core-energy shift with decreasing $\nu$ drive universal collapse of tight 11-site $m=5$ rosettes at $s=12$ and monotonic suppression of $m^*$ at shorter interaction range.

---

## 2. Exact Continuum and Read–Shockley Theory

### 2.1 Conventions and Verification
With lattice spacing $a$ and sphere radius $R$, the particle count satisfies $N = \frac{8\pi}{\sqrt{3}}(R/a)^2$, so $R/a = \sqrt{\sqrt{3}N/(8\pi)}$. In BNT covariant elasticity on $S^2$, a set of topological charges $\{q_i\}$ ($q_i = 6-z_i$, $\sum_i q_i = +12$) has stretching energy:
$$E_{\text{stretch}} = \frac{\pi Y R^2}{72}\sum_{i,j} q_i q_j \chi(\beta_{ij}), \qquad \chi(\beta) = 1 + \int_0^{(1-\cos\beta)/2} \frac{\ln z}{1-z}\,dz.$$
This exact prefactor is independently verified three ways ([continuum_arms.py](file://continuum_arms.py), [discrete_bnt_arms.py](file://discrete_bnt_arms.py)):
1. Bare 12 icosahedral $+1$ disclinations: $c_0 = E_{\text{bare}}/(YR^2) = \mathbf{0.0263667109}$, reproducing BCNT (2002) Table I $a_1(1) = 1.104942$ (vs published `1.10494`, $\Delta a_1 = 0.001160$).
2. Antipodal dislocation dipoles of separation $d=(3/\pi)/Ra$ (exact Burgers vector $b=a$): $E/(2Ya^2) - \frac{1}{8\pi}\ln(R/a)$ is constant (`0.069203`), and two parallel like dislocations give $E_y - E_x = 0.079336$ vs $\frac{1}{4\pi}=0.079577$ and slope $dE/d\ln\text{sep} = -0.079647$ vs $-\frac{1}{4\pi}$.
3. Exact infinite tilt-wall Read–Shockley energy per dislocation (matching Hirth & Lothe Eq. 19-49; finite-sum stress check at $u=0.3$ over $n\in[-5000,5000]\setminus\{0\}$ gives $|\text{num}-\text{ana}| = 1.20\times 10^{-4}$):
$$E_{\text{RS}}^{\text{disl}}(l) = \frac{Y a^2}{8\pi}\left[\ln\frac{l}{2\pi r_0} + 1\right].$$

Correcting a missing square root in the printed BCNT Eq. (49) (verified by quadrature to `4.51e-15`), each icosahedral cap extends to $\theta_c = \cos^{-1}(5/6) = 33.55731^\circ$ and holds dislocation count
$$\frac{N_d^{\text{vtx}}}{R/a} = \int_0^{\theta_c} 2\pi\left(\cos\theta - \frac{5}{6}\right)d\theta = \frac{\pi}{3}\left(\sqrt{11} - 5\cos^{-1}\frac{5}{6}\right) = \mathbf{0.40651902}.$$

### 2.2 Single-Cell Scaling Law: $m^* \propto (R/a)^{1/4} \propto N^{1/8}$
Distributing the cap's screening charge onto $m$ radial tilt walls gives local spacing $l(r) = ma / [2\pi(\cos(r/R)-5/6)]$. Computing the inter-arm multipole excess $E_{\text{mp}}(m)/(YR^2/2)$ via orthonormal associated Legendre recurrence up to $L_{\max}=320$ (`continuum_arms.log`):

| $m$ | $E_{\text{mp}}(L=300)/(YR^2/2)$ | $L=[40,80,160,320]$ convergence | $m^4 E_{\text{mp}}$ |
|---:|---:|---|---:|
| 1 | $1.938682\times 10^{-2}$ | `1.9383e-2, 1.9386e-2, 1.9387e-2, 1.9387e-2` | $1.939\times 10^{-2}$ |
| 2 | $1.718602\times 10^{-3}$ | `1.7167e-3, 1.7184e-3, 1.7186e-3, 1.7186e-3` | $2.750\times 10^{-2}$ |
| 3 | $4.134552\times 10^{-4}$ | `4.1219e-4, 4.1329e-4, 4.1344e-4, 4.1346e-4` | $3.349\times 10^{-2}$ |
| 4 | $1.494605\times 10^{-4}$ | — | $3.826\times 10^{-2}$ |
| 5 | $6.736050\times 10^{-5}$ | `6.6614e-5, 6.7263e-5, 6.7350e-5, 6.7361e-5` | $4.210\times 10^{-2}$ |
| 6 | $3.489837\times 10^{-5}$ | — | $4.523\times 10^{-2}$ |
| 8 | $1.220273\times 10^{-5}$ | — | $4.998\times 10^{-2}$ |
| 10 | $5.340289\times 10^{-6}$ | `4.9203e-6, 5.2912e-6, 5.3351e-6, 5.3405e-6` | $5.340\times 10^{-2}$ |
| 16 | $9.087092\times 10^{-7}$ | — | $5.955\times 10^{-2}$ |

The log-log slope over $m=3\text{--}16$ is **$-3.655$** (slowly approaching $-4$, since $m^4 E_{\text{mp}}$ grows weakly). Adding the exact Read–Shockley $\ln m$ term (in units of $YR^2/2$, $c_{\text{RS}}^{(1)} = N_d^{\text{coef}}/(4\pi) = 0.03234976$; summed over 12 vertices in units of $YR^2$, $c_{\text{RS}}^{(12)} = 12 N_d^{\text{coef}}/(8\pi) = 0.19409855$):
$$\frac{E_{\text{12v}}(m)}{YR^2} = E_{\text{12v}}^{\text{line}}(m) + 0.19409855\frac{a}{R}\ln m + \text{const}(a/R, E_d).$$
Minimizing $A m^{-4} + B(a/R)\ln m$ yields the asymptotic scaling **$m^* \propto (R/a)^{1/4} \propto N^{1/8}$** (if unconstrained by 5-fold lattice symmetry or branching). Note the sharp contrast with an isolated disclination in a flat crystal (Travesset 2003, Eqs. 11–13), where perfect screening cancels the $O(YR^2)$ energy for *all* $m$, leaving only the $\ln m$ Read–Shockley growth that favors small $m$ ($m=2$); on $S^2$, uniform Gaussian curvature prevents a discrete set of $m$ rays from canceling the $O(YR^2)$ multipole excess, creating a true finite-$m^*$ minimum that grows with $R/a$.

---

## 3. Global $12m$-Angle Individual-Arm Optimization, Crossovers, and Chiral/Bent Bifurcations

Single-cell calculations ignore inter-vertex arm coupling, and restricting each vertex to a rigid equal-angle ($2\pi/m$) star imposes an artificial constraint whenever $m\notin\{1,5\}$: direct evaluation of the full $12m$-component analytical gradient at the equal-angle 12-orientation optima confirms they are **not stationary** for $m=2, 3, 4, 6, 7$ ($|g_{12m}|_\infty = 1.65\times 10^{-4}, 1.06\times 10^{-4}, 1.25\times 10^{-4}, 2.72\times 10^{-5}, 1.58\times 10^{-5}$ at $n_q=24$), whereas $m=1$ ($3.9\times 10^{-17}$) and commensurate $m=5$ ($1.9\times 10^{-10}$) are stationary by symmetry.

In the standalone [bnt_free_arms_opt.py](file://bnt_free_arms_opt.py) + [free_arms_engine.c](file://free_arms_engine.c) ([bnt_free_arms_opt.json](file://bnt_free_arms_opt.json)), we globally optimize **all $12m$ individual arm angles $(\phi_{i,0},\dots,\phi_{i,m-1})\in[0,2\pi)^{12m}$** ($m=1\text{--}10$, equal charge $1/m$ per arm, full screening length $\theta_c=33.55731^\circ$) using exact analytical gradients ($\chi'(u)=\ln u/(1-u)$), a $10^{-10}$-accurate 3-class ($256\times 256$ NN, $128\times 128$ NNN, 256 antipodal, 512 intra-vertex) bicubic-Hermite pairwise surrogate for exhaustive multi-start ($2{,}440\text{--}3{,}316$ random, equal-angle-perturbed, and all-$I_h$-subgroup-seeded starts per $m$ covering $T, T_h, D_{3d}, D_3, S_6, D_{2h}, D_2, D_{5d}, D_5, C_i$) plus multi-scale basin-hopping ($1{,}200\text{--}1{,}800$ L-BFGS kicks per $m$), followed by exact full-quadrature ($n_q=24$) L-BFGS polishing of the top distinct basins (`|g|_inf <= 3.7e-11`, independently verified in pure NumPy by `reproduce_verify.py` and checked at $n_q=16, 24, 32, 48$; uniform disk limit $m=30$: $1.341\times 10^{-5}\,YR^2$). Because intra-vertex repulsion has a logarithmic gradient singularity ($\chi'(u)\sim\ln u\to-\infty$ as $u\to 0^+$), every minimum keeps all arms well separated, leaving the $O(a/R)$ Read–Shockley self-energy term $c_{\text{RS}}^{(12)}(a/R)\ln m$ unchanged for equal-charge ($1/m$) arms. The restricted equal-angle ($2\pi/m$) 12-orientation results ([bnt_12angle_opt.py](file://bnt_12angle_opt.py), [bnt_12angle_opt.json](file://bnt_12angle_opt.json)) are retained below strictly as a restricted-family comparison.

### 3.1 Converged Unconstrained $12m$-Angle Ground States ($m=1\text{--}10$, `bnt_free_arms_opt.json`)

| $m$ | Dim ($12m$) | **Free-arm $E^*(n_q=24)/(YR^2)$** | Equal-angle $E_{\text{eq}}^*(n_q=24)$ | Drop vs equal | Point group ($\|G\|$) | Intra-vertex gaps (deg) | Min tip sep (deg) | Hessian $\lambda_{\min}$ ($n_q=24$) |
|---:|---:|---:|---:|---:|---|---|---:|---:|
| 1 | 12 | **`0.01596703`** | `0.01596703` | `0.00%` | **$T_h$ (24)** | `360.00` (all face-directed $36.00^\circ$) | `49.45` | `+1.97e-3` |
| 2 | 24 | **`0.00312097`** | `0.00371451` | **`-15.98%`** | **$T_h$ (24)** | `[129.90, 230.10]` (uniform bent) | `27.66` | `+6.47e-5` |
| 3 | 36 | **`0.00107920`** | `0.00124737` | **`-13.48%`** | **$S_6$ (6)** | `[95.41, 141.10]` (2 orbits of 6) | `23.23` | `+1.52e-4` |
| 4 | 48 | **`0.00048319`** | `0.00063344` | **`-23.72%`** | **$D_3$ (6)** | `[69.55, 103.26]` (2 orbits of 6) | `13.60` | `+1.28e-5` |
| **5** | 60 | **`0.00021287`** | `0.00021287` | **`0.00%`** | **Chiral $I$ (60)** | **`[72.00, 72.00]`** (exact equal, $\alpha^*=19.57^\circ$) | `17.71` | `+5.56e-5` |
| 6 | 72 | **`0.00014454`** | `0.00017528` | **`-17.54%`** | **$D_3$ (6)** | `[51.06, 66.52]` (2 orbits of 6) | `5.82` | `+9.34e-6` |
| 7 | 84 | **`0.00008433`** | `0.00010118` | **`-16.66%`** | **$S_6$ (6)** | `[43.53, 58.29]` (2 orbits of 6) | `7.84` | `+1.32e-5` |
| 8 | 96 | **`0.00005540`** | `0.00006863` | **`-19.28%`** | **$S_6$ (6)** | `[37.93, 51.77]` (2 orbits of 6) | `6.06` | `+9.07e-6` |
| 9 | 108 | **`0.00004007`** | `0.00005226`* | **`-23.3%`** | $C_2$ (2) | `[32.49, 46.02]` (6 orbits of 2) | `5.38` | `+5.70e-6` |
| **10** | 120 | **`0.00002544`** | `0.00003501` | **`-27.34%`** | **Chiral $I$ (60)** | **`[31.89, 40.11]`** (alternating $C_5$ pairs) | `9.12` | `+6.11e-6` |

*\*Equal-angle $m=9$ evaluated at $n_q=16$ (`0.00005237`) and $n_q=24$ (`0.00005226`).*

*Key structural and convergence checks (`bnt_free_arms_opt.json`):*
- **Stationarity, positive definiteness, and independent convergence:** Every $m=1\text{--}10$ global minimum satisfies $|g_{12m}|_\infty \le 3.7\times 10^{-11}$ at $n_q=24$, and exact $12m\times 12m$ numerical Hessians are strictly positive definite for all $m=1\text{--}10$ ($\lambda_{\min} \ge 5.7\times 10^{-6}$). Independent extra 3,000-start symmetry-targeted runs ($m=6, 7, 9$) and an independent $I_h$-aligned spatial hemisphere-crossover genetic algorithm + simulated annealing search ($m=3, 4, 6, 7, 8, 9$) reproduce the identical minima to $\le 2\times 10^{-15}$. Notably, for $m=4$ our $D_3$ minimum (`0.00048319`) sits strictly below a nearby $C_1$ basin at `0.00048722` ($+4.03\times 10^{-6}$) and a $T$ basin at `0.00048930`; for $m=5$ the equal-angle chiral $I$ minimum (`0.00021287`) beats the next-lowest 60-angle basin (`0.00023887`, $C_2$) by $+2.60\times 10^{-5}$ ($+12.2\%$); and for $m=10$ the alternating chiral $I$ state (arm azimuths mod $72^\circ$: `29.74°` and `61.63°`, alternating gaps `31.89° / 40.11°`) beats basin #2 (`0.00002823`, $C_1$) by $+11.0\%$.
- **Well-separated per-vertex gap patterns (2 orbits of 6 vertices for $S_6$/$D_3$):**
  - $m=1$ ($T_h$): `[36, 108, 324, 252, 252, 324, 108, 36, 324, 36, 108, 180]` deg in `ico_frames()` (uniform NN $\mathbb{R}^3$ angle $116.57^\circ$, antipodal $180^\circ$, zero net dipole).
  - $m=2$ ($T_h$): all 12 vertices identical, opening `[129.90°, 230.10°]`.
  - $m=3$ ($S_6$): `[95.41°, 123.49°, 141.10°]` and `[114.31°, 117.36°, 128.33°]`.
  - $m=4$ ($D_3$): `[69.55°, 95.01°, 96.95°, 98.49°]` and `[81.83°, 85.55°, 89.36°, 103.26°]`.
  - $m=5$ ($I$): all 12 vertices exact `[72.00°, 72.00°, 72.00°, 72.00°, 72.00°]`.
  - $m=6$ ($D_3$): `[51.06°, 55.19°, 60.21°, 61.68°, 65.35°, 66.52°]` and `[55.15°, 55.81°, 58.43°, 62.53°, 63.10°, 64.99°]`.
  - $m=7$ ($S_6$): `[43.53°, 43.93°, 52.09°, 52.80°, 53.37°, 55.98°, 58.29°]` and `[46.82°, 49.29°, 49.43°, 49.51°, 51.55°, 56.43°, 56.97°]`.
- **Quadrature convergence ($n_q = 16, 24, 32, 48 \to \infty$):** Richardson $O(n_q^{-2})$ extrapolation from $n_q=32, 48$ gives continuum-limit energies `0.01596589` ($m=1$), `0.00312061` ($m=2$), `0.00107899` ($m=3$), `0.00048303` ($m=4$), `0.00021274` ($m=5$), `0.00014444` ($m=6$), `0.00008424` ($m=7$), `0.00005532` ($m=8$), `0.00004000` ($m=9$), `0.00002538` ($m=10$), shifting all $m=1\text{--}5$ crossovers by $\le 0.02$ in $R_c/a$ (`10.47, 38.55, 93.70, 160.24`) and $5\to 7$ by `0.14` (`508.21`, still strictly below pairwise $5\to 6$ `518.08`).

### 3.2 Arm-Shape Selection and Arm-Length ($\theta_{\text{end}}$) Dependence ($m=2, 3, 4, 5$)
Releasing all $12m$ individual arm angles across $\theta_{\text{end}} \in [10^\circ, \theta_c]$ (C L-BFGS at $n_q=12$) reveals a **universal geometric length scale** set by the Voronoi edge midpoint $\beta_{\text{NN}}/2 = 31.72^\circ$:

| $\theta_{\text{end}}$ (deg) | $m=2$: $\Delta E_{\text{free vs eq}}$ (PG, min gap) | $m=3$: $\Delta E_{\text{free vs eq}}$ (PG, gaps) | $m=4$: $\Delta E_{\text{free vs eq}}$ (PG, gaps) | $m=5$: $\Delta E_{\text{free vs eq}}$ (PG, gaps) |
|---:|---|---|---|---|
| 10.00 | `-0.000%` ($S_6$, `179.45°`) | `-0.000%` ($S_6$, `119.3°–120.9°`) | `-0.000%` ($D_3$, `89.0°–91.4°`) | `0.000%` ($I_h$, `72.00°`) |
| 15.00 | `-0.000%` ($S_6$, `179.18°`) | `-0.000%` ($S_6$, `118.6°–121.7°`) | `-0.001%` ($T_h$, `88.2°–93.2°`) | `0.000%` ($I_h$, `72.00°`) |
| 20.00 | `-0.012%` ($C_1$, `162.65°`) | `-0.002%` ($C_2$, `113.9°–126.1°`) | `-0.014%` ($T_h$, `86.5°–96.6°`) | `0.000%` ($I_h$, `72.00°`) |
| 25.00 | `-0.303%` ($C_2$, `146.91°`) | `-0.056%` ($C_2$, `105.4°–135.5°`) | `-0.225%` ($T_h$, `84.2°–100.5°`) | `0.000%` ($I_h$, `72.00°`) |
| 28.00 | `-1.598%` ($C_2$, `141.94°`) | `-0.371%` ($C_2$, `103.0°–136.2°`) | `-1.127%` ($T_h$, `83.0°–101.5°`) | `0.000%` ($I_h$, `72.00°`) |
| 29.00 | `-2.590%` ($C_2$, `140.54°`) | `-0.720%` ($C_2$, `101.8°–135.8°`) | `-1.976%` ($T_h$, `82.6°–101.4°`) | `0.000%` ($I_h$, `72.00°`) |
| 30.00 | `-4.023%` ($C_2$, `139.22°`) | `-1.440%` ($C_2$, `101.0°–136.1°`) | `-3.003%` ($D_3$, `79.3°–100.4°`) | `0.000%` ($I$, `72.00°`) |
| 31.00 | `-5.898%` ($C_2$/$T_h$, `138°/131°`) | `-2.956%` ($S_6$, `99.2°–136.9°`) | `-5.655%` ($D_3$, `78.7°–99.9°`) | `0.000%` ($I$, `72.00°`) |
| 32.00 | `-9.599%` ($T_h$, `130.66°`) | `-6.184%` ($S_6$, `97.7°–138.4°`) | `-11.143%` ($D_3$, `72.2°–103.4°`) | `0.000%` ($I$, `72.00°`) |
| 33.56 ($\theta_c$) | **`-15.965%`** ($T_h$, **`129.90°`**) | **`-13.467%`** ($S_6$, `95.4°–141.1°`) | **`-23.684%`** ($D_3$, `69.6°–103.3°`) | **`0.000%`** ($I$, `72.00°`) |

Thus:
- **Short finite-size scars ($\theta_{\text{end}} \le 20^\circ$):** Individual-arm distortion from equal $2\pi/m$ spacing lowers elastic energy by **$\le 0.014\%$** across $m=2, 3, 4$, so nearly symmetric straight $m=2$ and $120^\circ$ $m=3$ shapes remain essentially optimal in the finite-$N$ regime probed by CCD.
- **Near-full screening length ($\theta_{\text{end}} \gtrsim 28^\circ\text{--}31^\circ \to \theta_c$):** Because $2\theta_c = 67.11^\circ > \beta_{\text{NN}} = 63.43^\circ$, arms from neighboring disclinations approach and would overlap unless their tips steer into inter-vertex voids. This drives large non-uniform angle relaxations for all incommensurate $m$ ($-13.5\%$ to $-23.7\%$, and $-27.3\%$ for $m=10$), while locking $m=2$ into exact $T_h$ ($\delta^*=129.90^\circ$; within fixed uniform shapes at $\theta_c$, $129.90^\circ$ `0.00312097` < $120^\circ$ `0.00361174` < straight $180^\circ$ `0.00371451` < $144^\circ$ `0.00398643`, and fixed $\delta=129.9^\circ$ beats $180^\circ$ above $\theta_{\text{end}}\approx 29^\circ$) and driving the $I_h\to I$ chiral bifurcation for $m=5$ without breaking equal $72^\circ$ spacing. For $m=3$, free-arm $S_6$ (`0.00107920`) beats both equal-angle $120^\circ/120^\circ/120^\circ$ (`0.00124737`, $+15.6\%$) and crystallographic $72^\circ/144^\circ/144^\circ$ (`0.00180777`, $+67.5\%$).

### 3.3 Exact Lower-Envelope Preferred-$m$ Crossovers and Comparison with CCD $s=1$

Minimizing $E_{\text{free}}^*(m)/(YR^2) + c_{\text{RS}}^{(12)}(a/R)\ln m$ over all unconstrained $12m$-angle ground states ($m=1\text{--}10$, $n_q=24$) yields the strictly ordered preferred arm-number sequence **$m = 1 \to 2 \to 3 \to 4 \to 5 \to 7 \to 8 \to 10$** (every integer up to $m=5$ appears on the lower envelope; $m=4$ is strictly lowest across $R/a \in (93.69, 160.22)$, so there is **no** direct $3\to 5$ transition, while both $m=6$ and $m=9$ are bypassed next to commensurate chiral-$I$ $m=5$ and $m=10$):

| Transition | $\Delta E_{\text{free}}^*/(YR^2)$ ($n_q=24$) | $\Delta c_{\text{RS}}^{(12)}$ | **$R_c/a$ ($n_q=24$ / $n_q\to\infty$)** | **$N_c$ ($n_q=24$)** | Restricted equal-angle $R_c/a$ ($N_c$)* | Comparison to CCD $s=1$ & discrete BNT |
|---|---:|---:|---:|---:|---:|---|
| **$1\to 2$** | `1.2846e-2` | `0.134539` | **10.47** / 10.47 | **1,592** | 10.98 (1,750) | Above CCD $s=1$ onset ($N=912\text{--}972$, $R/a=7.93\text{--}8.18$); matches discrete BNT ($m=1$ at $N\le 1382 \to m=2$ by $2502$) |
| **$2\to 3$** | `2.0418e-3` | `0.078700` | **38.55** / 38.55 | **21,558** | 31.90 (14,765) | Above CCD $s=1$ $m=2,3$ regime ($N=2192\text{--}5872$); discrete BNT with bent $T_h$ $m=2$ also retains $m=2$ through $N=5792$ |
| **$3\to 4$** | `5.9601e-4` | `0.055839` | **93.69** / 93.70 | **127,362** | 90.95 (120,034) | Beyond current global-opt data; $m=4$ strictly lowest on $(93.69, 160.22)$ |
| **$4\to 5$** | `2.7032e-4` | `0.043312` | **160.22** / 160.24 | **372,510** | 102.98 (153,891) | Widened $m=4$ window ($1.27\times 10^5\text{--}3.73\times 10^5$) from $D_3$ free-arm $m=4$; $m=5$ stabilized by chiral $I$ |
| **$5\to 7$** | `1.2854e-4` | `0.065309` | **508.07** / 508.21 | **$3.75\times 10^6$** | 584.42 ($4.96\times 10^6$) | Narrowly bypasses $m=6$ (pairwise $5\to 6$: $R_c/a=517.93$, $N_c=3.89\times 10^6$; $6\to 7$: $496.89$) |
| **$7\to 8$** | `2.8927e-5` | `0.025918` | **895.99** / 896.34 | **$1.16\times 10^7$** | — | $S_6 \to S_6$ high-$m$ transition |
| **$8\to 10$** | `2.9959e-5` | `0.043312` | **1445.71** / 1446.6 | **$3.03\times 10^7$** | — | Bypasses $m=9$ (pairwise $8\to 9$: $R_c/a=1491.40$); commensurate alternating chiral-$I$ $m=10$ |

*\*Restricted equal-angle ($2\pi/m$) column shown strictly for comparison within that constrained family (`bnt_12angle_opt.json`, $n_q=24$); those states are not stationary in individual arm angles for $m\notin\{1,5\}$.*

*Why CCD $s=1$ enters $m=2$ earlier than $R_c/a = 10.47$ ($N_c = 1{,}592$):* In CCD $s=1$, $m=1$ (`chain_len3`, $N_d/\text{vtx}=1$) persists through $N=512\text{--}900, 920$ ($R/a \le 7.96$), while $m=2$ (`cyclic_q1_n5_c1`, $N_d/\text{vtx}=2$) appears at $N=912\text{--}972$ ($R/a = 7.93\text{--}8.18$), a factor of $\sim 1.3\times$ below the full-length continuum $1\to 2$ crossover $R_c/a = 10.47$ (and earlier than radial-dipole discrete BNT at $E_d = +0.005\text{--}+0.008\,Ya^2$, where $m=1$ remains lowest through $N=1382$ before switching to $m=2$ by $N=2502$). This offset reflects finite-size discreteness: at $N=912\text{--}972$, `cyclic_q1_n5_c1` is a compact 5-site core-sharing scar ($r\approx 10.3^\circ$, far shorter than $\theta_c=33.56^\circ$), where $T_h$ inter-vertex dipole cancellation of $m=1$ is weaker and shared 5/7 cores reduce the effective dislocation core cost relative to continuum tilt walls. At $N=4352\text{--}9912$, using the full-length bent $T_h$ $m=2$ angles in discrete BNT (`bnt_free_arms_opt.json`) lowers `m=2` relative to straight $180^\circ$ (`-0.5295` vs `-0.5193` at $N=5792, E_d=0.005$; `-0.9958` vs `-0.9775` at $N=9912, E_d=0.005$, i.e. `-0.9750 Ya^2/vtx` at Panel A's `+0.0076` offset), keeping discrete BNT $m=2$ competitive longer (matching the upward shift of $2\to 3$ to $R_c/a=38.55$) while still trailing `CCD9912` (`-0.99149`).

### 3.4 Chiral $I$-Symmetry Profile and Length Bifurcation ($m=5$)
For full-length arms ($\theta_{\text{end}}=\theta_c=33.56^\circ$, $n_q=24$), $E_{12v}(m=5,\alpha)/(YR^2)$ is `0.00080800` at $0^\circ$ ($I_h$ vertex-directed), `0.00063559` at $6^\circ$, `0.00036375` at $12^\circ$, `0.00026840` at $15^\circ$, `0.00021926` at $18^\circ$, **`0.00021287` at the continuous minimum $\alpha^* = 19.5678^\circ \approx 19.57^\circ$ ($3.796\times$ below $0^\circ$, $2.185\times$ below $36^\circ$; at $n_q=16$: `0.00021313`, $3.792\times$ / $2.183\times$; at $n_q=32$: `0.00021280`, $3.797\times$ / $2.185\times$)**, `0.00021791` at $21^\circ$, `0.00025690` at $24^\circ$, `0.00039112` at $30^\circ$, and `0.00046502` at $36^\circ$ ($I_h$ face-directed, $\pi/5$).

Scanning $\theta_{\text{end}}$ with **all 60 individual arm angles completely unlocked** (as well as with 12 rigid star rotations, `bnt_12angle_opt.json`, $n_q=12$) confirms that $m=5$ preserves exact $72.00^\circ$ equal spacing at every length, stays strictly uniform $I_h$ at $\alpha^* = 36.00^\circ = \pi/5$ (matching Travesset 2003's flat-crystal angle, here driven by inter-vertex repulsion) through $\theta_{\text{end}} = 29^\circ$, and bifurcates sharply into uniform chiral $I$ symmetry between $29^\circ$ and $30^\circ$:

| $\theta_{\text{end}}$ (deg) | $\alpha^*$ (deg, unlocked = locked) | $E^*/(YR^2)$ | $E(0^\circ)/E^*$ | $E(36^\circ)/E^*$ |
|---:|---:|---:|---:|---:|
| 10.00 | 36.00 | 0.025144 | 1.0000 | 1.0000 |
| 15.00 | 36.00 | 0.021806 | 1.0003 | 1.0000 |
| 20.00 | 36.00 | 0.015814 | 1.0027 | 1.0000 |
| 25.00 | 36.00 | 0.008231 | 1.0205 | 1.0000 |
| 28.00 | 36.00 | 0.004022 | 1.0747 | 1.0000 |
| 29.00 | 36.00 | 0.002861 | 1.1212 | 1.0000 |
| 30.00 | **30.62** | 0.001880 | 1.2066 | 1.0006 |
| 31.00 | **25.64** | 0.001102 | 1.3954 | 1.0185 |
| 32.00 | **22.71** | 0.000552 | 1.8921 | 1.1309 |
| 33.56 ($\theta_c$) | **19.57** | 0.000214 | **3.7860** | **2.1804** |

*(Note: an intermediate arbitrary-frame calculation yielded `24.0°` for `m=3`; removing frame bias shows `m=3` has $S_6$ symmetry with $|\alpha|=17.65\pm 9.87^\circ$, so we do not claim a locked `24°` angle for `m=3`.)*

---

## 4. Exact Flat-Space Microscopic Constants and Tilt GBs

From [flat_constants.py](file://flat_constants.py) (`flat_constants.log`; Ewald $\alpha$-invariance verified to 12 digits at $s=1$: `Z_tri = -4.213422636137`, matching 2D Wigner crystal $e_0\sqrt{A_C}=-1.9605157893$ and BCNT 2006 Table I $\eta(s)$ to 6 digits). For Riesz $V(r)=r^{-s}$ on the 2D triangular lattice, the exact closed-form Poisson ratio is $\nu(s)=1$ for $0\le s\le 2$ and $\nu(s)=\frac{s+6}{3s+2}$ for $s>2$ (from $K_B/\mu = 2(s+2)/(s-2)$).

| Potential | $e_0$ ($a=1$) | $\mu$ | $K_B$ | $Y$ | $\nu$ | $\eta_{\text{BCNT}}$ | $E_d^{\text{dip}}/Ya^2$ ($M=48$)* | $r_0/a$* |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Riesz $s=0$ (log) | — | 0.144338 | $\infty$ | 0.577350 | 1.0000 | 0.125000 | — | — |
| Riesz $s=0.5$ | -0.999997 | 0.108253 | $\infty$ | 0.433011 | 1.0000 | 0.090438 | — | — |
| Riesz $s=1.0$ | -2.106711 | 0.304078 | $\infty$ | 1.216310 | 1.0000 | 0.245064 | — | — |
| Riesz $s=1.5$ | -5.635152 | 0.610023 | $\infty$ | 2.440092 | 1.0000 | 0.474269 | — | — |
| Riesz $s=2.0$ | — | 1.047198 | $\infty$ | 4.188790 | 1.0000 | 0.785398 | — | — |
| Riesz $s=3.0$ | 5.517085 | 2.388968 | 23.8897 | 8.687156 | 0.8182 | 1.667389 | 0.05819 | 0.2317 |
| Riesz $s=4.0$ | 3.855573 | 4.452032 | 26.7122 | 15.264110 | 0.7143 | 2.891680 | 0.06299 | 0.2053 |
| Riesz $s=6.0$ | 3.187941 | 11.043351 | 44.1734 | 35.338723 | 0.6000 | 6.211885 | 0.05889 | 0.2276 |
| Riesz $s=12.0$ | 3.004907 | 52.046515 | 145.7302 | 153.400256 | 0.4737 | 19.015427 | 0.05170 | 0.2727 |
| Yukawa $\kappa a=1$ | 1.968932 | 0.282343 | 6.56861 | 1.082829 | 0.9176 | — | 0.06027 | 0.2199 |
| Yukawa $\kappa a=2$ | 0.504386 | 0.227240 | 2.42959 | 0.831215 | 0.8289 | — | 0.06112 | 0.2152 |
| Yukawa $\kappa a=4$ | 0.057213 | 0.102051 | 0.54300 | 0.343622 | 0.6836 | — | 0.06154 | 0.2130 |
| Yukawa $\kappa a=6$ | 0.007499 | 0.032052 | 0.12505 | 0.102052 | 0.5920 | — | 0.06034 | 0.2195 |

*\*Periodic 2-dislocation dipole supercell (`flat_core_energy.log`, `M=32,40,48`, `(n5,n7)=(2,2,0)`), before adding the periodic dipole constant shift $-C_p(\text{aspect}=1.0)/2 = +0.02344$.*

**Bug fix disclosed:** Prior to running `rebuild_exact_tables.py`, `riesz_ewald_moduli(s, a=a_sph)` held `alpha=2.5` fixed in `a=1` units instead of `alpha/a`, which inflated `Y*a^2` for $s=0.5, 1.0$ at large $N$ (`1.0055x` at $N=2800$, `1.1192x` at $N=5800$, `1.5272x` at $N=9912$; zero effect on `s=0, 2, 3, 6, 12`, Yukawa, or raw energies `E`). Both `flat_constants.py` and `chirality_showdown.py` are fixed, and all reported TSV tables (`panelA_phase_exact.tsv`, `panelB5800_exact.tsv`, `panelB9900_exact.tsv`) are rebuilt directly from raw `E` using exact `Y(s, a=1.0) * a_sph^{-s}` (cross-check: Coulomb $c_{\text{eff}}=(E-E_{\text{Saff}})/(YR^2)$ on defect-free `CK` drops smoothly from `0.03109` at $N=1922$ to `0.02953` at $N=3632$, `0.029445` at $N=8672$, `0.029393` at $N=9722$, and `0.029349` at $N=10832$, smoothly approaching BNT `0.026367`).

**Converged symmetric-tilt GB energies** ([gb_conv.log](file://gb_conv.log), [flat_gb.log](file://flat_gb.log)): After catching and eliminating a finite-$L_x$ box artifact at $L_x=15.0a$ in `flat_gb.log` (where `riesz 12` and `yukawa 4` had inflated $E_d(7.34^\circ)$ to `0.09932` and `0.10612`), the box- and cutoff-converged energies ($L_x=30.7\text{--}46.3a$) collapse to a nearly universal Read–Shockley ratio:

| Potential | $E_d(7.34^\circ)/Ya^2$ ($L_x$) | $E_d(27.80^\circ)/Ya^2$ ($L_x$) | Ratio |
|---|---:|---:|---:|
| Riesz $s=3$ | 0.09262 (30.7) | 0.03339 (36.7) | **2.77** |
| Riesz $s=6$ | 0.09501 (30.7) | 0.03399 (24.3) | **2.80** |
| Riesz $s=12$ | 0.08800 (46.3) | 0.03085 (24.3) | **2.85** |
| Yukawa $\kappa a=2$ | 0.09623 (30.7) | 0.03526 (24.3) | **2.73** |
| Yukawa $\kappa a=4$ | 0.09475 (46.3) | 0.03525 (24.3) | **2.69** |

---

## 5. CCD $s=1$ Empirical Analysis ($N=512\text{--}9913$)

From [ccd_s1_motifs.txt](file://ccd_s1_motifs.txt) and `analyze_arms.py` (grouping detached 5–7 dislocations around each $q=+1$ core with a $35^\circ$ angular-gap threshold):

- **$N=512\text{--}900, 920$ ($R/a=5.94\text{--}7.96$):** Exclusively $m=1$ (`chain_len3`, $N_d/\text{vtx}=1$, occasional single `iso5` at $722,759,842$).
- **$N=912, 932, 960, 972$ ($R/a=7.93\text{--}8.18$):** Transition to $m=2$ (`cyclic_q1_n5_c1`, $N_d/\text{vtx}=2$ at $960,972$; $S_2=0.97$ at $972$).
- **$N=1382, 2000, 2832$:** 11-site $m=5$ rosettes appear (`cyclic_q1_n11_c10`: $7, 6, 12$ rosettes, $N_d/\text{vtx}=3.75, 4.00, 6.00$; at $N=2832$, $S_5=1.00$).
- **$N=2192\text{--}5872$ ($R/a=12.29\text{--}20.12$):** Detached 5–7 dislocations populate $m=2,3,4$ (and sparse $5$): `2192` $m=\{2:2,3:10\}$; `2502` $m=\{3:10,5:2\}$; `3182` $m=\{2:10,4:2\}$ ($S_2=0.93$); `4352` $m=\{3:4,4:6,5:2\}$ ($S_3=0.61$); `5792` $m=\{2:8,3:4\}$ ($S_2=0.87$); `5872` $m=\{2:3,3:3,4:5,5:1\}$.
- **$N=9911\text{--}9913$ ($R/a=26.14$):** 12 identical $I$-symmetric double-ring $m=5$ stars (`cyclic_q1_n11_c10:12`, $N_7=120$, $N_d/\text{vtx}=10.00$, $S_5=1.00$). At $N=9912$, the 5 inner 7-folds sit at $r=2.14^\circ$, $\alpha_{\text{arm}}=+7.51^\circ\pm 0.00^\circ$ from NN vertices; inner 5-folds at $r=3.30^\circ$, $-28.49^\circ$ ($=7.51^\circ-36^\circ$); outer 7-folds at $r=10.09^\circ$, $+7.52^\circ$; outer 5-folds at $r=12.07^\circ$, $+7.57^\circ$. Comparing particle counts shows `CK(23,13)` has $T=997$, $N_{\text{CK}}=9972$, $\alpha_{\text{CK}}=20.89^\circ$ ($9972 - 60 = 9912$, mid-edge angle $3.55^\circ$ vs `CCD9912` $4.07^\circ$), confirming it is a host-lattice-locked chiral $I$ double-ring star whose arm length ($12.1^\circ$) sits well below the $\theta_{\text{end}}\approx 29^\circ$ elastic bifurcation.
- **Exact BNT rosette binding check at $N=9912$:** Real `CCD9912` defect coordinates ($d_{57}/a = 0.9107\in[0.9048,0.9167]$) yield $E_{\text{BNT}} = 0.53835\,Ya^2/\text{vtx}$, which is **$-0.18207\,Ya^2/\text{vtx}$ lower** than 10 collinear radial dipoles placed at the same mean shell radii ($[2.72^\circ, 11.08^\circ]$, $E_{\text{BNT}}=0.72042$) and `-0.0818 Ya^2/vtx` below optimized `m=5, k=2` collinear arms ($r=[5.18^\circ, 16.13^\circ]$, $E=0.62012$).

---

## 6. Cross-Relaxation Across 10 Potentials and Local-Strain Mechanism

Relaxing 8 CCD $s=1$ configurations ($N=972\text{--}4352$) across all 10 potentials via `sphere_opt` ([cross_relax_summary.tsv](file://cross_relax_summary.tsv); `642` also verified all-`{1:12}`):

| $N$ | $N_7$ ($s=0\text{--}6$ / $s=12$) | Rosettes ($s=0\text{--}6$ / $s=12$) | Mean $m$: Riesz $s=0, 0.5, 1, 2, 3, 6, 12$ | Mean $m$: Yukawa $\kappa a=2, 4, 6$ |
|---:|---|---|---|
| 972 | 24 / 24 | 0 / 0 | `2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00` | `2.00, 2.00, 2.00` |
| 1382 | 45 / **31** | 7 / **0** | `3.75, 3.75, 3.75, 3.75, 3.75, 3.75, 2.58` | `3.75, 3.75, 3.75` |
| 2000 | 48 / **36** | 6 / **0** | `3.75, 3.75, 3.75, 3.75, 3.75, 3.75, 2.67` | `3.75, 3.75, 3.75` |
| 2192 | 36 / 36 | 0 / 0 | `2.83, 2.83, 2.83, 2.75, 2.67, 2.67, 2.25` | `2.75, 2.67, 2.67` |
| 2502 | 42 / **38** | 2 / **0** | `3.33, 3.33, 3.33, 3.33, 3.33, 3.25, 3.08` | `3.33, 3.33, 3.25` |
| 2832 | 72 / **48** | 12 / **0** | `5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 4.00` | `5.00, 5.00, 5.00` |
| 3182 | 48 / 48 | 0 / 0 | `2.33, 2.33, 2.33, 2.17, 2.00, 2.00, 2.33*` | `2.33, 2.00, 2.00` |
| 4352 | 60 / 60 | 0 / 0 | `3.83, 3.83, 3.83, 3.83, 3.75, 3.33, 3.17` | `3.83, 3.67, 3.58` |

*\*At `N=3182, s=12`, 4 detached outer dislocations merge onto linear scars (`free: 24 -> 20`), forming `{2:8, 3:4}`.*

**Physical mechanism (local steric asymmetry + universal BNT core shift):**
- Bare 5-fold bonds in `m0_CK12_7_a21` compress monotonically as $\nu$ falls: $r_5/a = 0.9411$ (`log`) $\to 0.9338$ (`coulomb`) $\to 0.9113$ ($s=3$) $\to 0.8926$ ($s=6$) $\to 0.8927$ ($s=12$); Yukawa $0.9173$ ($\kappa a=2$) $\to 0.8904$ ($\kappa a=6$).
- In `m5ros_CCD2832_a18`, 7-fold bonds dilate from $r_7/a = 1.0619$ (`log`) $\to 1.0635$ (`coulomb`) $\to 1.0665$ ($s=3$) $\to 1.0736$ ($s=6$) $\to 1.0950$ ($s=12$); Yukawa $1.0640 \to 1.0717$. Meanwhile `d57/a` in `m2_CCD3182_a19` stretches from $0.9030\to 0.9383$.
- Evaluating **zero-free-parameter BNT** directly on the relaxed Panel A defect coordinates (`(d_obs - d_BNT)/N_d` from `panelA_phase_exact.tsv`, in units of $Ya^2/\text{disl}$, order: `m2_3182, m5ros_2832, m23_30, btn11, btn21, m3_2502`):
  - `log 0.0` ($\nu=1.000$): `+0.0094, +0.0020, +0.0086, +0.0054, +0.0055, +0.0076`.
  - `riesz 0.5` ($\nu=1.000$): `+0.0083, +0.0014, +0.0074, +0.0046, +0.0046, +0.0065`.
  - `coulomb 1.0` ($\nu=1.000$): `+0.0076, +0.0011, +0.0069, +0.0041, +0.0041, +0.0058`.
  - `riesz 2.0` ($\nu=1.000$): `+0.0077, +0.0014, +0.0071, +0.0043, +0.0042, +0.0058`.
  - `riesz 3.0` ($\nu=0.818$): `+0.0037, -0.0007, +0.0032, +0.0019, +0.0020, +0.0023`.
  - `riesz 6.0` ($\nu=0.600$): `-0.0050, -0.0053, -0.0032, -0.0029, -0.0027, -0.0075`.
  - `riesz 12.0` ($\nu=0.474$): `-0.0303, -0.0304, -0.0329, -0.0289, -0.0269, -0.0355`.
  - `yukawa_a 2.0` ($\nu=0.829$): `+0.0061, +0.0005, +0.0056, +0.0036, +0.0037, +0.0046`.
  - `yukawa_a 4.0` ($\nu=0.684$): `+0.0025, -0.0012, +0.0027, +0.0016, +0.0018, +0.0013`.
  - `yukawa_a 6.0` ($\nu=0.592$): `-0.0030, -0.0038, -0.0014, -0.0015, -0.0013, -0.0047`.
- At soft/long-range interactions ($\nu=1$), tight 11-site `m=5` rosettes gain $-0.006\text{ to }-0.007\,Ya^2/\text{disl}$ relative to `m=2,3` via shared 5/7 cores. As repulsion hardens ($\nu\downarrow$), crowding five dilated 7-folds around a central 5-fold destabilizes the rosette, triggering spontaneous collapse at $s=12$, while the effective bare-5-fold relief drives $\eta$ up from $0.443\to 0.687$ (`m2_CCD3182`).
- Consistent minimal-defect extraction on `CCD 642` and `972` ([ed_all_s.tsv](file://ed_all_s.tsv)) confirms the same monotone drop in $E_d^{\text{BNT}}$ from `+0.0065/+0.0077` (`log`) and `+0.0057/+0.0055` (`coulomb`) to `-0.0044/-0.0026` (`riesz 6`) and `-0.0214/-0.0162` (`riesz 12`).

---

## 7. Controlled Multi-Potential Motif Showdowns

To compare motifs at slightly different $N$ without size bias, every energy is measured relative to a smooth quadratic baseline fitted across defect-free `CK(n,n)` spheres ($n=8,9,10,11$ for Panel A; $13,14,15$ for B5800; $17,18,19$ for B9900; for Coulomb $s=1$, we fit `[sqrt(N), 1, 1/sqrt(N)]`, cutting baseline residual from `4.46e-4` to `2.53e-6 Ya^2/vtx`), and reported as both $e_{\text{def}} = (E - E_{\text{CK}})/(12Ya^2)$ and normalized screening efficiency $\eta = -e_{\text{def}} / (c_0 (R/a)^2 / 12)$.

### 7.1 Panel A Exact ($N\approx 2502\text{--}3182$, 110 polished rows, [panelA_phase_exact.tsv](file://panelA_phase_exact.tsv))

All 110 rows are converged to $g_{\text{rel}}\le 2.2\times 10^{-5}$ (except `m5btn_rosV2_12_7_a21` at `riesz 6.0`, $g_{\text{rel}}=1.2\times 10^{-4}$, $\Delta E=-10^{-6}$).

| Potential | $\nu$ | `m2_CCD3182` ($3182$) $e_{\text{def}}$ ($\eta$) | `m5ros_CCD2832` ($2832$) $e_{\text{def}}$ ($\eta$) | `m23_rosV2_10_10` ($2882$) $e_{\text{def}}$ ($\eta$, $m$) | $\eta_{m23}-\eta_{m5ros}$ | Winner ($2832$ vs $2882$) | `m0_CK17_0` ($0^\circ$) $e_{\text{def}}$ |
|---|---:|---:|---:|---|---:|---|---:|
| `log 0.0` | 1.0000 | `-0.21360` (0.443) | `-0.18236` (0.425) | `-0.18271` (0.419, `{3:12}`) | `-0.0066` | `m5ros` | `+0.07707` |
| `riesz 0.5` | 1.0000 | `-0.21839` (0.453) | `-0.18585` (0.433) | `-0.18693` (0.428, `{3:11,4:1}`) | `-0.0051` | `m5ros` | `+0.07555` |
| `coulomb 1.0` | 1.0000 | `-0.22116` (0.459) | `-0.18756` (0.437) | `-0.18985` (0.435, `{3:12}`) | `-0.0024` | `m5ros` | `+0.07331` |
| `riesz 2.0` | 1.0000 | `-0.21994` (0.456) | `-0.18531` (0.432) | `-0.18898` (0.433, `{3:12}`) | **`+0.0009`** | **`m23`** | `+0.06601` |
| `riesz 3.0` | 0.8182 | `-0.23563` (0.489) | `-0.19743` (0.460) | `-0.20252` (0.464, `{3:11,4:1}`) | **`+0.0037`** | **`m23`** | `+0.06363` |
| `riesz 6.0` | 0.6000 | `-0.26402` (0.548) | `-0.21916` (0.511) | `-0.22567` (0.517, `{3:12}`) | **`+0.0061`** | **`m23`** | `+0.06056` |
| `riesz 12.0` | 0.4737 | `-0.33122` (0.687) | `-0.27592` (0.643) | `-0.28934` (0.663, `{2:3,3:7,4:2}`) | **`+0.0196`** | **`m23`** | `+0.08119` |
| `yukawa 2.0` | 0.8289 | `-0.22711` (0.471) | `-0.19140` (0.446) | `-0.19467` (0.446, `{3:12}`) | `-0.0003` | `m5ros` (tie) | `+0.06501` |
| `yukawa 4.0` | 0.6836 | `-0.24016` (0.498) | `-0.20043` (0.467) | `-0.20551` (0.471, `{3:12}`) | **`+0.0035`** | **`m23`** | `+0.05789` |
| `yukawa 6.0` | 0.5920 | `-0.25764` (0.535) | `-0.21355` (0.498) | `-0.22000` (0.504, `{3:12}`) | **`+0.0062`** | **`m23`** | `+0.05655` |

*Confounder control on 1-ring `m=5` buttons (`m5btn_rosV2`):* Although `15_4` ($N=2892, \alpha_{\text{CK}}=11.5^\circ$) yields higher $\eta$ than `13_6` ($2712, 18.0^\circ$) and `12_7` ($2652, 21.4^\circ$), isolating $N$ from $\alpha$ in BNT shows this ordering is dominated by the $N$-dependence of $\eta(N)$ (`0.2888` at $2892$ vs `0.2315` at $2652$, while varying $\alpha$ at fixed $N=2800$ shifts $\eta$ by only `0.0013` in the opposite direction). In contrast, `m23_rosV2_10_10_a30` (`30°`) beats `m23_rosV2_17_0_a0` (`0°`) by `+0.025 to +0.032` in $\eta$ across all 10 potentials, mirroring the `m=0` penalty at $0^\circ$ (`+0.057 to +0.081 Ya^2/vtx`).

### 7.2 Panel B5800 Exact ($N\approx 5552\text{--}5882$, $R/a\approx 20$, [panelB5800_exact.tsv](file://panelB5800_exact.tsv))

All 48 rows are polished to $g_{\text{rel}} \le 8.76\times 10^{-5}$ (most $\le 10^{-7}$; `log 0.0`, `coulomb 1.0`, `riesz 3.0, 6.0, 12.0` all $\le 1.2\times 10^{-6}$).

| Potential ($\nu$) | `CCD5792` ($5792$, $N_7=72$) $e_{\text{def}}$ ($\eta$, $m$) | `CCD5872` ($5872$, $N_7=78$) $e_{\text{def}}$ ($\eta$, $m$) | `rosV2_14_14` ($5762$, $30^\circ$) $e_{\text{def}}$ ($\eta$, $m$) | `rosV2_18_9` ($5552$, $19^\circ$) $e_{\text{def}}$ ($\eta$, $m$) | `rosV2_24_0` ($5642$, $0^\circ$) $e_{\text{def}}$ ($\eta$, $m$) | `m0_CK24_0` ($0^\circ$) $e_{\text{def}}$ |
|---|---|---|---|---|---|---:|
| `log 0.0` (1.000) | `-0.49186` (0.561, `{2:8,3:4}`) | `-0.49661` (0.559, `{2:3,3:3,4:5,5:1}`) | **`-0.40191`** (0.461, `{3:12}`) | `-0.36887` (0.439, `{5:12}`) | `-0.33782` (0.395, `{3:12}`) | `+0.14400` |
| `coulomb 1.0` (1.000) | `-0.50343` (0.574, `{2:8,3:4}`) | `-0.50902` (0.573, `{2:3,3:3,4:5,5:1}`) | **`-0.40679`** (0.466, `{3:12}`) | `-0.37308` (0.444, `{5:12}`) | `-0.34392` (0.403, `{3:12}`) | `+0.13897` |
| `riesz 3.0` (0.818) | `-0.52849` (0.603, `{2:7,3:5}`) | `-0.53443` (0.601, `{2:4,3:2,4:4,5:2}`) | **`-0.42257`** (0.484, `{3:12}`) | `-0.38537` (0.458, `{5:12}`) | `-0.36649` (0.429, `{3:12}`) | `+0.12082` |
| `riesz 6.0` (0.600) | `-0.57945` (0.661, `{2:1,3:11}`) | `-0.58550` (0.659, `{2:5,3:1,4:5,5:1}`) | **`-0.46110`** (0.529, `{3:12}`) | `-0.41700` (0.496, `{5:12}`) | `-0.40506` (0.474, `{3:12}`) | `+0.11456` |
| `riesz 12.0` (0.474) | `-0.69113` (0.788, `{2:1,3:11}`) | `-0.69885` (0.786, `{2:4,3:3,4:4,5:1}`) | **`-0.54262`** (0.622, `{2:2,3:10}`) | `-0.52177` (0.621, `{2:12}`*) | `-0.48089` (0.563, `{2:2,3:10}`) | `+0.15441` |
| `yukawa 4.0` (0.684) | `-0.53844` (0.614, `{2:6,3:6}`) | `-0.54411` (0.612, `{2:4,3:2,4:4,5:2}`) | **`-0.41008`** (0.470, `{5:12}`) | `-0.39123` (0.465, `{5:12}`) | `-0.37958` (0.444, `{3:12}`) | `+0.10884` |

*\*At `riesz 12.0`, `rosV2_18_9_a19` spontaneously sheds 12 dislocations (`N7: 60 -> 48`), collapsing from `m={5:12}` 1-ring buttons to `m={2:12}` linear scars.*

Three sharp findings emerge at $R/a\approx 20$:
1. **Low-$m$ scars decisively win:** `CCD5792` (`m=2,3`) and `CCD5872` (`m=2,3,4,5`) achieve $\eta=0.56\text{--}0.79$, far ahead of both `m=3` (`rosV2_14_14`, $N_7=48$) and `m=5` 1-ring detached buttons (`rosV2_18_9`, $N_7=60$).
2. **`m=3` beats intact 1-ring `m=5` buttons on 4/6 potentials (even `log 0.0` and `coulomb 1.0`)**: After polishing, `rosV2_14_14` ($N_7=48$, $m=\{3:12\}$) outperforms `rosV2_18_9` ($N_7=60$, $m=\{5:12\}$) on `log 0.0` (`+0.022` in $\eta$), `coulomb 1.0` (`+0.022`), `riesz 3.0` (`+0.026`), and `riesz 6.0` (`+0.033`), with 12 fewer dislocations. On the remaining 2/6 potentials, both motifs changed to matched topologies: at `yukawa 4.0`, `rosV2_14_14` relaxed into `m={5:12}, N7=60` (both are 1-ring `m=5` buttons: `0.470` vs `0.465`), and at `riesz 12.0`, `rosV2_18_9` collapsed into `m={2:12}, N7=48` (both have `N7=48`: `{2:2,3:10}` `0.622` vs `{2:12}` `0.621`).
3. **Orientation penalty at $\alpha_{\text{CK}}=0^\circ$:** `rosV2_24_0` ($0^\circ$) trails `rosV2_14_14` ($30^\circ$) by `0.026–0.065` in $\eta$ across all 6 potentials, and `m0_CK24_0` trails `m0_CK14_14` by `+0.109 to +0.154 Ya^2/vtx` and `m0_CK18_9` by `+0.106 to +0.155 Ya^2/vtx`. Also, `CCD5792` spontaneously shifts from `{2:8, 3:4}` (`s=0,1`) $\to$ `{2:7, 3:5}` (`s=3`) $\to$ `{2:1, 3:11}` (`s=6,12`) — showing local arm-count rearrangement along a flat $m=2/3$ manifold as $s$ increases.

### 7.3 Panel B9900 Exact ($N\approx 9602\text{--}9972$, $R/a\approx 26$, [panelB9900_exact.tsv](file://panelB9900_exact.tsv))

All 24 rows are computed relative to smooth `CK(17,17)=8672, CK(18,18)=9722, CK(19,19)=10832` baselines (`[sqrt(N),1,1/sqrt(N)]` for Coulomb; quadratic in $N^{-1/2}$ otherwise); max $g_{\text{rel}} = 8.5\times 10^{-5}$ on all defect rows (`m0_CK23_13_a21` at `riesz 12.0` has $g_{\text{rel}}=1.13\times 10^{-3}$).

| Potential ($\nu$) | `CCD9912_m5_2ring` ($9912$) $e_{\text{def}}$ ($\eta$, $N_7$, `ros`) | `rosV2_18_18` ($9602$, $30^\circ$) $e_{\text{def}}$ ($\eta$, $N_7$, $m$) | `rosV2_23_13` ($9852$, $20.9^\circ$) $e_{\text{def}}$ ($\eta$, $N_7$, $m$) | `m0_CK23_13` ($20.9^\circ$) $e_{\text{def}}$ | `m0_CK31_0` ($0^\circ$) $e_{\text{def}}$ |
|---|---|---|---|---:|---:|
| `coulomb 1.0` (1.000) | **`-0.99149`** (0.6606, `120`, `12`) | `-0.57565` (0.3959, `48`, `{3:12}`) | `-0.56583` (0.3793, `60`, `{5:12}`) | `-0.01005` | `+0.22745` |
| `riesz 3.0` (0.818) | **`-1.02460`** (0.6826, `120`, `12`) | `-0.59652` (0.4103, `48`, `{3:12}`) | `-0.58110` (0.3895, `60`, `{5:12}`) | `-0.00299` | `+0.19781` |
| `yukawa 4.0` (0.684) | **`-1.04272`** (0.6947, `120`, `12`) | `-0.58866` (0.4049, `60`, `{5:12}`) | `-0.59108` (0.3962, `60`, `{5:12}`) | `+0.00124` | `+0.17714` |
| `riesz 12.0` (0.474) | **`-1.26110`** (0.8402, **`96`, `0`**) | `-0.75928` (0.5222, **`48`**, `{3:12}`) | `-0.76506` (0.5128, **`48`**, `{2:10,3:2}`) | `-0.00503` | `+0.25246` |

Key findings at $R/a\approx 26$:
1. **Staggered 2-ring rosette advantage at soft/intermediate interactions:** `CCD9912_m5_2ring` ($N_7=120$, 12 rosettes) achieves **`-0.99149 Ya^2/vtx` ($\eta=0.6606$)** at `coulomb 1.0` — matching our zero-free-parameter BNT prediction ($-0.96257$, $\eta=0.6413$) to **`-0.0029 Ya^2/disl`** across 120 dislocations, and outperforming our discrete BNT radial-dipole estimates including bent $T_h$ `m=2, k=4` (`-0.9750` at Panel A offset `+0.0076`), `m=3, k=3` (`-0.9714` at `+0.0069`), and straight `m=2, k=4` (`-0.9567`).
2. **1-ring `m=5` buttons lose to `m=3` scars:** `rosV2_18_18` (`m={3:12}`, `N7=48`) beats `rosV2_23_13` (`m={5:12}`, `N7=60`) by `+0.017` (`coulomb 1.0`) and `+0.021` (`riesz 3.0`) in $\eta$, with 12 fewer dislocations.
3. **Universal rosette/button collapse at `riesz 12.0` ($\nu=0.474$):** All **12/12** inner rosettes of `CCD9912` spontaneously collapse (`ros: 12 -> 0`, `N7: 120 -> 96`, shedding 2 dislocations per vertex), and both 1-ring `m=5` buttons shed 12 dislocations (`N7: 60 -> 48`) into `{3:12}` and `{2:10, 3:2}`.
4. **Large $m=0$ orientation penalty at $\alpha_{\text{CK}}=0^\circ$:** `m0_CK31_0` trails `m0_CK18_18`/`m0_CK23_13` by **`+0.177 to +0.252 Ya^2/vtx`** across all 4 potentials.

---

## 8. Reproducibility, Scope, and Caveats

### Standalone Verification
All analytic derivations, Ewald constants, converged unconstrained $12m$-angle ground-state energies and pure-NumPy full $12m$-gradient stationarity checks (`bnt_free_arms_opt.json`, $m=1\text{--}10$, $n_q=24$), exact lower-envelope crossovers, restricted equal-angle comparison (`bnt_12angle_opt.json`), chiral $m=5$ profile, exact Panel A crossover, Coulomb `[sqrt(N), 1, 1/sqrt(N)]` baseline, converged GB ratios, and Panel B tables verify standalone (without a C compiler) via:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_verify.py
```
The complete $12m$-angle global search can be reproduced standalone via `python3 bnt_free_arms_opt.py` (which compiles `free_arms_engine.c` on the fly via `gcc`), and the restricted equal-angle comparison via `python3 bnt_12angle_opt.py`.
Compiled C optimizers/engines included in the submission folder:
- `free_arms_engine.c` (exact full-quadrature $12m$-angle BNT energy/gradient, bicubic-Hermite pairwise surrogate, and L-BFGS optimizer).
- `sphere_opt.c` (`gcc -O3 -march=native -o sphere_opt sphere_opt.c -lm`, no `-ffast-math` to preserve Neumaier summation; Riemannian L-BFGS + gradient-only Barzilai–Borwein polish).
- `flat_disl.c` (`gcc -O3 -march=native -o flat_disl flat_disl.c -lm`).
*(Note: raw optimization scripts `cross_relax_ccd.py`, `phase_compare.py`, `panelB_n9912.py`, `run_panelB9900_fast.py`, `repolish_*.py`, and `rebuild_exact_tables.py` expect external `.dat` coordinate caches, while `reproduce_verify.py`, `flat_constants.py`, `continuum_arms.py`, `discrete_bnt_arms.py`, `bnt_12vertex_arms.py`, `bnt_12angle_opt.py`, and `bnt_free_arms_opt.py` run completely standalone from the files in this folder.)*

### Limitations & What Remains Open
1. **Local-minimum relaxation, not global optimization:** Spherical relaxations (`sphere_opt`) preserve or shed defect motifs along local steepest-descent pathways; they establish strict variational upper bounds and local instabilities (such as $s=12$ rosette collapse), not proven global minima over all topologies at a given $(N, V)$.
2. **Magic-number commensurability & finite $N$:** Panels A/B compare motifs whose particle counts differ by $\sim 1\text{--}10\%$; normalizing by $\eta$ removes leading $E_{\text{bare}}\propto N$ scaling, but discrete subleading $\eta(N)$ shifts remain (explicitly checked above for `m5btn`). Whether a non-$I$-symmetric $m=2$ or $m=3$ configuration beats `CCD9912` (`CK(23,13)-60`) at exact $N=9912$ for $s=1$ remains untested globally (though using Panel A's core offsets, `CCD9912` at `-0.9915 Ya^2/vtx` beats our discrete BNT bent $T_h$ `m=2, k=4` estimate `-0.9750`, `m=3, k=3` `-0.9714`, and straight `m=2, k=4` `-0.9567`).
3. **Asymptotic regime $N \gtrsim 10^5$ and continuum-model idealizations:** The continuum $m=3\to 4\to 5$ crossovers ($N_c \approx 1.27\times 10^5$ and $3.73\times 10^5$), the near-full-length non-uniform arm geometries ($T_h$ bent $m=2$ at $\delta^*=129.90^\circ$, $S_6$ $m=3$, $D_3$ $m=4$), and the $\theta_{\text{end}}\gtrsim 29^\circ$ chiral $I$-symmetry bifurcation ($\alpha^*=19.57^\circ$) lie beyond direct $O(N^2)$ atomistic minimization; they are derived within isotropic linear continuum elasticity for straight, equal-length ($\theta_c$), equal-charge ($1/m$) radial arms, omitting curved arms, unequal arm charges/lengths, nonlinear 5/7 core asymmetry, GB branching/Y-junction cascades, and finite-temperature entropy.
4. **Inaccessible APS full texts:** `PhysRevE.94.063001` (Travesset 2016) and `PhysRevResearch.6.043098` (Davidyan et al. 2024) returned HTTP 403 and were not accessed directly; line-by-line comparison of our Read–Shockley + 12-angle crossover formulas against Travesset (2016) Sec. IV and Davidyan et al. (2024) Appendix B.1 remains open.
5. **Short-range/Yukawa $s\to\infty$ hard-sphere limit and $N$-dependent `m=0` chirality:** We did not simulate Morse, Lennard-Jones, or hard-disk packings, nor did we map exact `m=0` Caspar–Klug energy versus $\alpha_{\text{CK}}\in[0^\circ,30^\circ]$ asymptotically.
6. **Residual gradients on select large-$N$ `riesz 12` / `rosV2` runs:** Disclosed per-row via exact `g_rel` in `panelA_phase_exact.tsv`, `panelB5800_exact.tsv`, and `panelB9900_exact.tsv`.
