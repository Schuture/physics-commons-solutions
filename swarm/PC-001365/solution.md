# PC-001365: Kabsch Near-Symmetry Flip Monte Carlo (`KNSF-MC`) for Rigid Attractive-LJ and Dipolar Molecular Glass Formers

## 1. Summary and Verdict (`partial`)

We construct, prove detailed balance for, implement in exact-quaternion C, and benchmark **Kabsch Near-Symmetry Flip Monte Carlo (`KNSF-MC`)**, a strictly Hamiltonian-preserving, composition-preserving, monodisperse enhanced-sampling algorithm for fixed rigid molecular glass formers with attractive Lennard-Jones and electrostatic (dipolar) interactions.

Applied without modifying the force field or adding size polydispersity to the canonical **Lewis–Wahnström 3-site rigid *ortho*-terphenyl (LW-OTP)** model (1994; fixed 75° isosceles triangle, exact Pedersen–Hudson–Harrowell 2011 $C^2$ smooth-shifted LJ at $r_c=2.5\sigma$, $\rho_{\mathrm{mol}}=0.3212\,\sigma^{-3} \approx 1.09\text{ g/mL}$) and to **dipolar rigid LW-OTP** (fixed site charges $(+2q,-q,-q)$ with shifted-force Coulomb/Wolf $\alpha=0$ at $\mu^* \in [0, 2.0]$, i.e., $0$–$6.11\text{ D}$):

- **Exact molecular $C_2$ symmetry and single physical move family (`gerr ≤ 2.8×10⁻¹⁵`):** Because the two base sites (sites 1 and 2) are physically identical (same mass, LJ parameters, and partial charge $-q$), the $180^\circ$ proper rotation $\mathbf{R}_x(\pi) = \mathrm{diag}(1,-1,-1)$ about the apex symmetry axis $\hat{u}$ is an **exact $C_2$ molecular symmetry** leaving all physical site positions and potential energy identically invariant ($\max|\Delta U| \le 1.4\times 10^{-13}$ in bulk for $\mu^*=0$ and $1.0$) while inverting $\hat{n}\to -\hat{n}$ and $\hat{b}\to -\hat{b}$. Consequently, the sign of $\hat{n}$ is unphysical ($P_1(\hat{n})$ and $P_{1nx}$ are not physical observables), and the $180^\circ$ body-frame involutions $Q_{K180}^{\pm}$ satisfy $\mathbf{R}_{K180}^{\pm} = \mathbf{R}_{121}^{\pm}\mathbf{R}_x(\pi)$ ($\|\mathbf{R}_{K180}^{\pm} - \mathbf{R}_{121}^{\pm}\mathbf{R}_x(\pi)\|_F = 2.07\times 10^{-16}$, $\max|\Delta U(K_{180}) - \Delta U(Q_{121})| \le 8.3\times 10^{-13}$), so they are physically identical to $Q_{121}^{\pm}$. Modulo $C_2$, `KNSF-MC` consists of a **single** reversible near-symmetry flip move family: in-plane rotations $Q_{\pm\alpha^*}$ about $\hat{n}$ by $\alpha^* = 121.000299^\circ$ ($\mathrm{RMSD} = 0.150338\,\sigma$; individual physical site shifts $(0.1556, 0.1392, 0.1556)\,\sigma$).
- **Exact equilibrium preservation:** Proven rigorously via Haar-measure invariance of right-multiplication on $\mathrm{SO}(3)$, verified on a 2-molecule exact Boltzmann benchmark ($\mu^*=0$ and $\mu^*=1.0$, matching local MC to $\le 0.0064$ in $\langle U\rangle$ [`0.0064` at $\mu^*=0$, `0.0059` at $\mu^*=1.0$] and $\le 0.0036$ in $\langle P_2(\hat{u}_1\cdot\hat{u}_2)\rangle$ and $\langle P_2(\hat{n}_1\cdot\hat{n}_2)\rangle$), and verified in bulk ($N=216, T=0.70, \mu^*=0$, 80k sweeps: $U_{\mathrm{local}}=-14.784\pm 0.010$ vs $U_{\mathrm{knsf}}=-14.761\pm 0.007$, $P_{\mathrm{local}}=2.299\pm 0.032$ vs $P_{\mathrm{knsf}}=2.366\pm 0.014$; 30k-sweep `eq_*_216_T070.gr` pair correlations: $g_{\mathrm{site}}$ RMSE $=0.0076$, $g_{\mathrm{cm}}$ RMSE $=0.0357$, $g_{1,u}(r\ge 1.4)$ RMSE $=0.0130$, $g_{2,u}(r\ge 1.4)$ RMSE $=0.0113$; $N=108, \mu^*=1.0$: $U$ within $1.7\sigma$, $P$ within $0.36\sigma$, $g_{\mathrm{site}}$ RMSE $=0.0053$; brute-vs-neighbor-list diff $\le 6.4\times 10^{-14}$; cubatic order $|Q| \le 0.0063$ in `eqcheck` and $\le 0.0183$ in equilibrium `dyn` runs, confirming no BCC crystallization).
- **Sustained Arrhenius flip acceptance down to $T = 0.32$ ($192\text{ K}$, $51\text{ K}$ below experimental OTP $T_g = 243\text{ K}$):** Over $T \in [0.32, 1.20]$ ($N=108, \mu^*=0$, single move family $Q_{\pm\alpha^*}$, $p_{\mathrm{flip}}=0.50$), acceptance obeys $\mathrm{acc}(T) = 0.1242\exp(-1.2244/T)$ ($R^2 = 0.9996$). Over $T \in [0.42, 1.20]$ where direct $1/e$ crossings occur, physical in-plane relaxation times obey $\tau_{P_{1u}}(T) = 62.98\exp(2.3984/T)$ sweeps ($R^2=0.9973$), $\tau_{P_{2u}}(T) = 140.64\exp(2.2400/T)$ sweeps ($R^2=0.9923$), and relabeling-free physical site scattering obeys $\tau_{F_s^{\mathrm{site,phys}}}(T) = 203.20\exp(2.0725/T)$ sweeps ($R^2=0.9925$). At $T=0.36$ and $0.32$, $F_s^{\mathrm{site,phys}}(q=7.0)$ no longer crosses $1/e$ within 48k sweeps (ending at $0.496$ and $0.529$, vs $0.717$ and $0.746$ for local MC).
- **Same-hardware CPU-second comparison against symplectic rigid-body MD (relabeling-free):** Removing identical-site relabeling via nearest-previous-position site reassignment after each accepted flip increases $\tau_{F_s^{\mathrm{site}}}(q=7.0)$ at $T=0.42$ ($N=108$) by $2.6\text{–}3.7\times$ relative to the uncorrected labeled calculation (`31,100 ± 3,472 sw` across 3 seeds, `74.2 ± 8.1 s` CPU; curve-averaged `30,119 sw` = `71.9 s`, vs `10,166 sw` previously). Consequently, relative to symplectic-quaternion rigid-body MD ($\delta t=0.004$, $N=108$, same-hardware `CPU/u = 0.219 s`), genuine CPU-time speedups occur **only for physical in-plane apex/dipole reorientation**:
  - At $T=0.55$ (**direct $1/e$ crossings, no extrapolation**): **11.1×** for $P_1(\hat{u})$ (`12.4 s` vs `137.0 s`) and **2.9×** for $P_2(\hat{u})$ (`18.4 s` vs `53.1 s`), while $F_s^{\mathrm{site,phys}}(q=7.0)$ (`19.2 s` vs `13.2 s`, `0.68×`) and collective $F_{\mathrm{coh}}^{\mathrm{site}}(q\approx 7.0)$ (`37.7 s` vs `28.3 s`, `0.75×`) are slightly slower than MD.
  - At $T=0.48$ (`2 vs 2` seeds): **4.3×** direct for $P_2(\hat{u})$ (`29.0 s` vs `124.6 s`) and **~14.9×** for $P_1(\hat{u})$ (`19.7 s` vs `~293 s` single-exp MD lower bound), while $F_s^{\mathrm{site,phys}}(q=7.0)$ (`29.6 s` vs `39.7 s`, `1.34×`), collective $F_{\mathrm{coh}}^{\mathrm{site}}(q\approx 7.0)$ (`53.2 s` vs `71.2 s`, `1.34×`), and centroid `MSDcm` rate (`1.56e-3/s` vs `1.49e-3/s`) remain near parity with MD.
  - At $T=0.42$ (balanced `3 vs 3` seeds `KNSF` vs `MD`, `CPU/sw = 2.39 ms` vs `0.219 s/u`): using conservative single-exponential lower bounds on partially decayed MD curves, `KNSF-MC` reduces CPU time by **~13.9×** for $P_1(\hat{u})$ (`48.5 s` vs `~672 s`; `~10–21×` across individual MD seeds) and **~4.2×** for $P_2(\hat{u})$ (`73.5 s` vs `~305 s`; `~3.2–7.4×` across individual MD seeds). By contrast, physical site scattering $F_s^{\mathrm{site,phys}}(q=7.0)$ (`71.9 s` curve-mean; `61.7–89.4 s` across seeds) and collective $F_{\mathrm{coh}}^{\mathrm{site}}(q\approx 7.0)$ (`~127 s*`) show rough parity to ~2× over MD within ~2.4× single-seed $N=108$ MD variance (`1.3–1.5×` vs the two directly crossing MD seeds `323`/`324` at `98.5 s`/`107.5 s`; `2.1×` vs the 3-seed MD curve average `153.2 s`; `1.0–1.2×` vs the earlier `76.5 s`/`87.0 s` MD benchmark), and centroid `MSDcm` rate matches MD (`7.85e-4/s` vs `6.99e-4/s` per run-second; `9.58e-4/s` vs `8.31e-4/s` per lag-second).
  - Relative to **local MC** (`p=0`, same code and step sizes), `KNSF-MC` strongly accelerates $P_1(\hat{u})$, $P_2(\hat{u})$, and $F_s^{\mathrm{site,phys}}(q=7.0)$, increases the COM-subtracted late-time centroid diffusive slope $\mathrm{dMSD}_{\mathrm{cm}}/\mathrm{d}(\mathrm{sweep})$ by **3.8–10.1×** across $T=0.55\text{–}0.32$ (**7.6–20× per local move**), and accelerates $1 - P_2(\hat{n})$ decay by **1.8–2.9×**.
- **Exact scope limitations (why `verdict = "partial"` rather than `"result"`):**
  1. **Invariant director line $\pm\hat{n}$:** $Q_{\pm\alpha^*}$ leaves the molecular plane normal $\hat{n}$ invariant; hence the physical nematic order parameter $P_2(\hat{n})$ relaxes only through local diffusive tumbling (assisted 1.8–2.9× by flip-induced cage unlocking). In our dual-start equilibration test (`isotropic quench` vs `polarized P1uz=P2uz=P2nx=+1`), `KNSF-MC` collapses `P1uz` ($1.00 \to +0.216$ at $T=0.36$), `P2uz` ($1.00 \to +0.370$, approaching the 2D-in-plane random floor $+0.16\text{–}0.25$), and $U$ ($-16.079$ vs iso $-15.962$), while `P2nx` remains at $+0.638$ over 60k sweeps (local MC stays frozen at `P1uz=+0.864, P2uz=+0.706, P2nx=+0.644`).
  2. **No robust structural/translational speedup over MD & model $T_g$ not reached:** Because an accepted $Q_{\pm\alpha^*}$ flip moves physical steric sites by only $0.150\,\sigma$ (and leaves the centroid fixed), structural density relaxation ($F_s^{\mathrm{site,phys}}$, $F_{\mathrm{coh}}^{\mathrm{site}}$) and centroid diffusion (`MSDcm`, $F_s^{\mathrm{cm}}$) remain cage-limited and only roughly match rigid-body MD in CPU time. Moreover, while $T=0.32$ ($192\text{ K}$) is $51\text{ K}$ below *experimental* OTP $T_g=243\text{ K}$, MD at $T=0.42$ ($\rho_{\mathrm{mol}}=0.3212$) still yields $\tau_{F_s^{\mathrm{site}}} \sim 457\text{–}778$ MD units ($0.9\text{–}1.5\text{ ns}$), so full equilibration at the *model's own* laboratory $T_g$ ($\tau_\alpha/\tau_0 = 10^{12}$) is not demonstrated.
  3. **Modest translational gain vs SBB 2026:** Unlike Simon–Barrat–Berthier (2026) (`arXiv:2506.21290`, flexible WCA+FENE asymmetric trimer, $\sim 10^9$–$10^{10}$ translational speedup), `KNSF-MC` on rigid attractive-LJ LW-OTP delivers clear Arrhenius-assisted gains only on in-plane apex/dipole orientation ($P_1(\hat{u})$, $P_2(\hat{u})$) and modest cage-unlocking gains over local MC on translation.
  4. **Strong asymmetry negative control:** On monodisperse rigid asymmetric dumbbell (`ASD`) toluene ($\sigma_A=1,\sigma_B=0.788,\epsilon_A=1,\epsilon_B=0.117,l=0.584,\rho=0.932$), all four Hamiltonian-preserving moves tested—raw $180^\circ$ flip, alchemical $A\leftrightarrow B$ swap NCMC ($M=8$), MTM-$180^\circ$ ($K=16$), and anchor-preserving `pivA_OBMC` ($K=16, >60^\circ$)—collapse to $0$ accepted trials in equilibrated samples at $T \le 0.60$ (`raw180`: $0/5000$, $<2\times 10^{-4}$; `mtm180`, `pivA_OBMC`: $0/2000$, $<5\times 10^{-4}$; `alch_NCMC(M8)`: $0/300$, $<3.3\times 10^{-3}$).

---

## 2. Prior Literature and Remaining Gap

- **Leoni, Ozawa, Russo, Yanagishima, Ninarello (2026)**, *Computational Methods toward Ultrastable Glasses*, `arXiv:2605.02679v2` (Sec. XIII, Perspectives): explicitly flags the extension of ultrastable-glass sampling algorithms from simplified spheres to realistic glass formers with rotational degrees of freedom and more complex interaction potentials as a pressing open challenge.
- **Simon, Barrat, Berthier (2026)**, *Molecular motion at the experimental glass transition*, *Phys. Rev. X* **16**, 011035, `arXiv:2506.21290v2`: introduced "flip" MC (intramolecular bead-diameter swap) for a coarse-grained *non-rigid* WCA+FENE triangular molecule with engineered site diameters $(\sigma_A,\sigma_B,\sigma_C)=(0.9,1.0,1.1)$ (purely repulsive, no attractions, no electrostatics, flexible bonds), achieving $\sim 10^9$–$10^{10}$ speedup near $T_g$.
- **Böhmer, Dyre, Costigliola (2025)**, *Swap Monte Carlo for diatomic molecules*, *Phys. Rev. E* **112**, 035402, `arXiv:2504.15238v2`: achieved $10^3$–$10^6$ speedup on asymmetric dumbbells (ASD toluene, harmonic bond $k=3000$, shifted-force LJ) by introducing 5–10% *size polydispersity* (500 distinct molecular species). Sec. III confirms swap provides zero speedup for $\delta=0\%$ and removing polydispersity drives configurations out of equilibrium.
- **Pedersen, Hudson, Harrowell (2011)**, *Crystallization of the Lewis–Wahnström ortho-terphenyl model*, *J. Chem. Phys.* **134**, 114501, `arXiv:1011.1702`: exact $C^2$ smooth-shifted LJ potential, BCC plastic-crystal discovery, and cubatic orientational order parameter $Q$ (Eq. 2).

---

## 3. Model Force Fields and Exact Units

### 3.1 Canonical and Dipolar Rigid LW-OTP (`lwotp_knsf.c`)
Three identical mass-$m=1$ Lennard-Jones sites ($\sigma=1, \epsilon=1$) fixed at the vertices of an isosceles triangle with $l_{01}=l_{02}=1.0$, apex angle $75^\circ$, and $l_{12}=2\sin 37.5^\circ = 1.2175228580$. Physical OTP mapping: $\sigma=0.483\text{ nm}$, $\epsilon/k_B=600\text{ K}$ ($4.988\text{ kJ/mol}$), $m_{\mathrm{site}}=76.768\text{ u}$, MD time unit $\sqrt{m\sigma^2/\epsilon}=1.895\text{ ps}$, reduced dipole unit $\sqrt{4\pi\epsilon_0\epsilon\sigma^3}=3.055\text{ D}$. Density $\rho_{\mathrm{mol}}=0.3212\,\sigma^{-3}$ corresponds to $1.09\text{ g/mL}$ (site density $0.9635\,\sigma^{-3}$).

Intermolecular site-site potential uses the exact Pedersen–Hudson–Harrowell (2011) $C^2$ smooth-shifted LJ potential cut at $r_c=2.5\sigma$ ($r_s=2.3\sigma$):
$$u_{\mathrm{LJ}}(r) = 4\epsilon\left[\left(\frac{\sigma}{r}\right)^{12} - \left(\frac{\sigma}{r}\right)^6 - S(r)\right],$$
with $S(r)=\gamma$ for $r \le 2.3$ and $S(r)=\alpha(r-2.3)^3+\beta(r-2.3)^4+\gamma$ for $2.3 < r \le 2.5$. Solving $S(r_c)=f(r_c)$, $S'(r_c)=f'(r_c)$, $S''(r_c)=f''(r_c)$ gives $\alpha=0.288924$, $\beta=-0.778782$, $\gamma=-0.005145$ (matching Pedersen et al.'s rounded `0.2889, -0.7789, -0.005145`).

For the dipolar extension, fixed point charges $(q_0, q_1, q_2) = (+2q, -q, -q)$ are placed on the apex and base sites, giving zero net charge and permanent dipole $\mu^* = q \cdot 2\cos 37.5^\circ = 1.586707\,q$ along body axis $\hat{u}$. Electrostatic interactions use shifted-force Coulomb (Wolf $\alpha=0$) at $r_c=2.5\sigma$:
$$u_C(r) = q_a q_b \left(\frac{1}{r} - \frac{1}{r_c} + \frac{r-r_c}{r_c^2}\right).$$
Values $\mu^* = 0.5, 1.0, 1.5, 2.0$ correspond to $1.53, 3.06, 4.58, 6.11\text{ D}$ (spanning *m*-toluidine $\sim 1.45\text{ D}$, glycerol/salol $\sim 2.5\text{–}2.7\text{ D}$, and propylene carbonate $\sim 4.9\text{ D}$).

### 3.2 Monodisperse Rigid ASD Toluene Control (`asd_toluene_control.c`)
Sites $A$ ($\sigma_A=1.0, \epsilon_A=1.0$) and $B$ ($\sigma_B=0.788, \epsilon_B=0.117$), fixed rigid bond $l=0.584$, $\rho_{\mathrm{mol}}=0.932$, Lorentz–Berthelot mixing, shifted-force LJ at $r_c = 2.5\sigma_{ab}$ ($N=128$, $L=5.1594$).

---

## 4. `KNSF-MC` Algorithm, Exact $C_2$ Symmetry, and Detailed-Balance Proof

Each rigid molecule $i$ is stored as $(\mathbf{c}_i, \mathbf{q}_i) \in \mathbb{T}^3 \times S^3$ (centroid and unit quaternion; body frame $\mathbf{e}_x=\hat{u}$ toward apex site 0, $\mathbf{e}_y=\hat{b}$ along $\mathbf{r}_1-\mathbf{r}_2$, $\mathbf{e}_z=\hat{n}=\hat{u}\times\hat{b}$). Site positions are regenerated directly from $(\mathbf{c}_i, \mathbf{q}_i)$ with quaternion renormalization, eliminating bond/angle drift identically (`gerr ≤ 2.8×10⁻¹⁵`).

### 4.1 Exact $C_2$ Symmetry and Single Physical Move Family
Because base sites 1 and 2 have identical mass, LJ parameters, and partial charge ($-q$ even when $\mu^*>0$), the $180^\circ$ proper rotation about the apex axis $\mathbf{e}_x$,
$$\mathbf{R}_x(\pi) = \mathrm{diag}(1, -1, -1) \in \mathrm{SO}(3),$$
is an **exact $C_2$ molecular symmetry**: it leaves site 0 fixed, exchanges sites $1 \leftrightarrow 2$, and preserves the physical site configuration and total potential energy identically ($\Delta U \equiv 0$), while reversing $\hat{b}\mapsto -\hat{b}$ and $\hat{n}\mapsto -\hat{n}$. Two immediate consequences follow:
1. **Physical observables must be $C_2$-invariant:** The sign of $\hat{n}$ (and $\hat{b}$) merely records an arbitrary labeling of the two identical base sites, so $P_1(\hat{n})$ and $P_{1nx}$ are unphysical label correlations and are excluded. All reported orientational observables—$P_1(\hat{u}), P_2(\hat{u}), P_2(\hat{b}), P_2(\hat{n})$, cubatic order $Q$, and $g_1(r), g_2(r)$ of $\hat{u}$—are strictly $C_2$-invariant.
2. **Single near-symmetry flip family modulo $C_2$:** For a cyclic permutation $\pi \in S_3$ of the site coordinates $\{\mathbf{b}_a\}$, the optimal in-plane Kabsch rotation $\mathbf{R}(\alpha^*)$ minimizing $\sum_a \|\mathbf{R}\mathbf{b}_a - \mathbf{b}_{\pi(a)}\|^2$ satisfies $\tan\alpha^* = \sum_a (b_{a,x}b_{\pi(a),y} - b_{a,y}b_{\pi(a),x}) / \sum_a (b_{a,x}b_{\pi(a),x} + b_{a,y}b_{\pi(a),y})$. For the $75^\circ$ isosceles triangle, this yields the reversible pair
   $$\mathbf{q}_{121}^{\pm} = \exp\!\big(\pm \tfrac{\alpha^*}{2}\mathbf{e}_z\big), \qquad \alpha^* = 121.000299^\circ,$$
   with physical site displacements $(0.1556, 0.1392, 0.1556)\,\sigma$ and $\mathrm{RMSD}=0.150338\,\sigma$. The $180^\circ$ rotations $Q_{K180}^{\pm}$ about body-plane axes $\cos(\alpha^*/2)\mathbf{e}_x \pm \sin(\alpha^*/2)\mathbf{e}_y$ satisfy the exact identity
   $$\mathbf{R}_{K180}^{\pm} = \mathbf{R}_{121}^{\pm}\mathbf{R}_x(\pi),$$
   so each $Q_{K180}^{\pm}$ produces the exact same physical site positions and energy change as $Q_{121}^{\pm}$ (differing only by the unphysical swap of base sites $1 \leftrightarrow 2$). Moreover, on the quotient space $\mathrm{SO}(3)/C_2$, the symmetric mixture $\frac{1}{2}(Q_{121}^+ + Q_{121}^-)$ generates the identical Markov transition kernel as any mixture of $Q_{121}^{\pm}$ and $Q_{K180}^{\pm}$ with the same total flip probability $p_{\mathrm{flip}}$ (since $\mathbf{R}_x(\pi)\mathbf{R}_{121}^{\pm}\mathbf{R}_x(\pi) = \mathbf{R}_{121}^{\mp}$ and world-frame local moves commute with right-multiplication by $\mathbf{R}_x(\pi)$). Production `KNSF-MC` therefore uses solely the single reversible family $Q_{\pm\alpha^*}$ with total proposal probability $p_{\mathrm{flip}}$ (default $0.50$, choosing $+\alpha^*$ or $-\alpha^*$ with probability $1/2$ each).

(By comparison, a $180^\circ$ rotation about a base-vertex median fixes one base vertex at $0$ shift but moves the other two by $0.2423\,\sigma$, giving a worse $\mathrm{RMSD}=0.1978\,\sigma$ and lower acceptance.)

### 4.2 Exact Detailed Balance
**Theorem (Exact Detailed Balance).** *Let $\mu_{\mathbb{T}^3}\otimes\mu_{\mathrm{Haar}}$ be the invariant configuration measure on $(\mathbb{T}^3 \times \mathrm{SO}(3))^N$, and let $Q \in \{Q_{121}^+, Q_{121}^-\}$ be chosen with equal probability $p(Q)=p(Q^{-1})=p_{\mathrm{flip}}/2$.*
1. **Right-multiplication symmetry & unit Jacobian:** The map $\Phi_Q: (\mathbf{c}_i, \mathbf{R}_i) \mapsto (\mathbf{c}_i, \mathbf{R}_i \mathbf{R}_Q)$ is a diffeomorphism of $\mathbb{T}^3 \times \mathrm{SO}(3)$ whose inverse is $\Phi_{Q^{-1}}$, because $(\mathbf{R}_i \mathbf{R}_Q)\mathbf{R}_{Q^{-1}} = \mathbf{R}_i$. By right-invariance of the Haar measure on the compact Lie group $\mathrm{SO}(3)$, $\det D\Phi_Q = 1$ everywhere.
2. **Hamiltonian & constraint preservation:** Because $\mathbf{R}_i \mathbf{R}_Q \in \mathrm{SO}(3)$, all intramolecular distances and angles are preserved identically, site charges and species remain attached to the exact same rigid body sites, and the target Hamiltonian $H$ and composition are unchanged.
3. **Metropolis acceptance:** With proposal probability $T_{\mathrm{prop}}(x \to x') = \frac{1}{N} p(Q) = \frac{1}{N} p(Q^{-1}) = T_{\mathrm{prop}}(x' \to x)$, accepting with $A(x \to x') = \min\!\big(1, e^{-\beta[U(x')-U(x)]}\big)$ yields
   $$\pi(x)\,T_{\mathrm{prop}}(x\to x')\,A(x\to x') = \pi(x')\,T_{\mathrm{prop}}(x'\to x)\,A(x'\to x).$$
   Combining with standard local translation/rotation moves (which are irreducible on $\mathbb{T}^3 \times \mathrm{SO}(3)$) ensures ergodicity and exact Boltzmann stationarity. $\square$

*Note on group invariant:* $\mathbf{R}_{121}^{\pm}$ fixes $\mathbf{e}_z=\hat{n}$, so the flip move alone leaves the director line $\pm\hat{n}$ and nematic tensor $\hat{n}\hat{n}^T$ invariant; $P_2(\hat{n})$ therefore relaxes only when local rotational moves couple to cage rearrangements.

### 4.3 Relabeling-Free Scattering Observables
In pure LW-OTP ($\mu^*=0$), all three sites are physically identical Lennard-Jones spheres. During an accepted $Q_{\pm\alpha^*}$ flip, the physical site positions shift by only $(0.1556, 0.1392, 0.1556)\,\sigma$, whereas fixed body-frame site indices jump by $(0.9207, 1.1553, 1.1553)\,\sigma$ across the molecule. Computing site $F_s(q=7.0, t)$ from raw body indices therefore counts pure relabeling of identical sites as $\sim 1\,\sigma$ displacement (collapsing $\sin(qd)/(qd)$ from $1$ to $\sim 0.1$ on a single flip). To eliminate this artifact cleanly, we compute two relabeling-free observables in `lwotp_knsf.c`:
1. **Nearest-previous-position reassigned site self-scattering $F_s^{\mathrm{site,phys}}(q=7.0, t)$:** Each molecule tracks a bijection `sperm[0..2]` from physical site IDs to body-frame indices; whenever a flip is accepted, `reassign_sites_nearest` updates `sperm` to the exact minimum-displacement bijection over all $3!=6$ permutations between pre-flip and post-flip site positions (leaving local moves and MD untouched). Thus each flip contributes only its true $(0.1556, 0.1392, 0.1556)\,\sigma$ physical site displacement, and round-trip flips return displacement identically to zero.
2. **Collective (coherent) intermediate scattering functions $F_{\mathrm{coh}}^{\mathrm{site}}(q\approx 7.0, t)$ and $F_{\mathrm{coh}}^{\mathrm{cm}}(q\approx 4.6, t)$:** Computed from COM-subtracted density modes $\rho(\mathbf{q}, t) = \sum_{i,a} e^{-i\mathbf{q}\cdot(\mathbf{s}_{i,a}(t)-\mathbf{R}_{\mathrm{CM}}(t))}$ averaged over up to 160 isotropic half-shell lattice wavevectors ($|q-7.0|\le 0.16$ for sites, $|q-4.6|\le 0.22$ for centroids) and all time origins. Because $\rho(\mathbf{q},t)$ sums symmetrically over all sites, $F_{\mathrm{coh}}^{\mathrm{site}}$ is strictly permutation-invariant with zero tracking assumptions.

---

## 5. Verification of Symmetry, Detailed Balance, and Equilibrium Distribution

### 5.1 Unit Tests and 2-Molecule Exact Boltzmann Check (`lwotp_knsf selftest`, `data/selftest.log`)
- Reversibility & $C_2$ equivalence: `‖Q_121[0]*Q_121[1] - (±1)‖ = 2.56×10⁻¹⁸`, `‖R_K180[w] - R_121[w]*Rx(pi)‖_F = 2.07×10⁻¹⁶` ($w=0,1$).
- Nearest-site reassignment: physical shifts `(0.1556, 0.1392, 0.1556)` vs raw labeled `(0.9207, 1.1553, 1.1553)`; round-trip error `2.70×10⁻¹⁸`.
- Bulk $N=108$ exact energy invariance & neighbor list:
  - $\mu^*=0.0$: `brute = -8.7841866172`, `nlist = -8.7841866172`, `diff = 1.42×10⁻¹⁴`, `gerr = 1.55×10⁻¹⁵`, `max|ΔU(C2)| = 1.40×10⁻¹³`, `max|ΔU(K180)-ΔU(Q121)| = 8.31×10⁻¹³`.
  - $\mu^*=1.0$: `brute = -8.3362385481`, `nlist = -8.3362385481`, `diff = 3.55×10⁻¹⁴`, `gerr = 1.55×10⁻¹⁵`, `max|ΔU(C2)| = 1.42×10⁻¹³`, `max|ΔU(K180)-ΔU(Q121)| = 7.25×10⁻¹³`.
- Rigid-body NVE MD (`N=108, μ*=1.0, dt=0.004, 250 steps`): `max|ΔE/E| = 1.710×10⁻³`, `gerr = 1.55×10⁻¹⁵`.

| Model ($T=0.80$, $r_{12}<2.3$) | Sampler | $\langle U\rangle$ | $\langle U^2\rangle$ | $\langle \hat{u}_1\cdot\hat{u}_2\rangle$ | $\langle P_2(\hat{u}_1\cdot\hat{u}_2)\rangle$ | $\langle P_2(\hat{n}_1\cdot\hat{n}_2)\rangle$ |
|---|---|---:|---:|---:|---:|---:|
| $\mu^*=0.0$ | IID importance (200k) | $-2.2461$ | $6.555$ | $+0.0065$ | $+0.0094$ | $+0.0800$ |
| $\mu^*=0.0$ | `LOCAL` (400k sw) | $-2.2546$ | $6.580$ | $-0.0025$ | $+0.0147$ | $+0.0766$ |
| $\mu^*=0.0$ | `KNSF` (400k sw) | $-2.2482$ | $6.542$ | $-0.0003$ | $+0.0155$ | $+0.0785$ |
| $\mu^*=1.0$ | IID importance (200k) | $-2.2588$ | $6.612$ | $-0.0203$ | $+0.0151$ | $+0.0750$ |
| $\mu^*=1.0$ | `LOCAL` (400k sw) | $-2.2766$ | $6.718$ | $-0.0185$ | $+0.0142$ | $+0.0781$ |
| $\mu^*=1.0$ | `KNSF` (400k sw) | $-2.2825$ | $6.747$ | $-0.0225$ | $+0.0171$ | $+0.0817$ |

### 5.2 Bulk Equilibrium Validation ($T=0.70, \rho_{\mathrm{mol}}=0.3212$, 10-block SE, `lane1.log`, `lane1b.log`, `rev_w3_c1/c2.log`)

| System | prod sw | Method | $\langle U/N\rangle$ | $P$ | $Q$ | `accFlip` | `eb_diff` |
|---|---:|---|---:|---:|---:|---:|---:|
| $N=216, \mu^*=0$ | 30k | `LOCAL` | $-14.7118\pm 0.0189$ | $2.4648\pm 0.0460$ | $-0.0018\pm 0.0005$ | — | $5.5\times 10^{-14}$ |
| $N=216, \mu^*=0$ | 30k | `KNSF` | $-14.7610\pm 0.0149$ | $2.3007\pm 0.0427$ | $-0.0009\pm 0.0009$ | $0.0204$ | $2.5\times 10^{-14}$ |
| $N=216, \mu^*=0$ | 80k | `LOCAL` | $-14.7843\pm 0.0100$ | $2.2994\pm 0.0317$ | $+0.0023\pm 0.0007$ | — | $5.3\times 10^{-14}$ |
| $N=216, \mu^*=0$ | 80k | `KNSF` | $-14.7610\pm 0.0067$ | $2.3658\pm 0.0136$ | $-0.0010\pm 0.0004$ | $0.0214$ | $4.3\times 10^{-14}$ |
| $N=108, \mu^*=1$ | 30k | `LOCAL` | $-14.8385\pm 0.0228$ | $2.3514\pm 0.0566$ | $-0.0063\pm 0.0011$ | — | $5.7\times 10^{-14}$ |
| $N=108, \mu^*=1$ | 30k | `KNSF` | $-14.8797\pm 0.0078$ | $2.3296\pm 0.0219$ | $-0.0002\pm 0.0013$ | $0.0185$ | $6.4\times 10^{-14}$ |
| $N=108, \mu^*=0$ (`rev`, $Q_{\pm\alpha^*}$) | 30k | `LOCAL` | $-14.7258\pm 0.0141$ | $2.3988\pm 0.0415$ | $-0.0051\pm 0.0020$ | — | $3.0\times 10^{-14}$ |
| $N=108, \mu^*=0$ (`rev`, $Q_{\pm\alpha^*}$) | 30k | `KNSF` | $-14.7660\pm 0.0175$ | $2.3286\pm 0.0409$ | $+0.0013\pm 0.0011$ | $0.0203$ | $1.6\times 10^{-14}$ |
| $N=108, \mu^*=1$ (`rev`, $Q_{\pm\alpha^*}$) | 30k | `LOCAL` | $-14.8468\pm 0.0129$ | $2.3420\pm 0.0390$ | $+0.0033\pm 0.0023$ | — | $5.3\times 10^{-14}$ |
| $N=108, \mu^*=1$ (`rev`, $Q_{\pm\alpha^*}$) | 30k | `KNSF` | $-14.8880\pm 0.0146$ | $2.3078\pm 0.0287$ | $+0.0024\pm 0.0012$ | $0.0183$ | $5.3\times 10^{-14}$ |

Combined across the 30k+80k $N=216$ runs, `LOCAL` vs `KNSF` agree within $1\sigma$ on $U$ ($-14.748$ vs $-14.761$) and $1.4\sigma$ on $P$ ($2.382$ vs $2.333$), while `KNSF` cuts the standard error of $P$ by **2.3×** at 80k sweeps and **2.6×** at $\mu^*=1.0$. The fresh single-move-family ($Q_{\pm\alpha^*}$) `eqcheck` runs (`rev_w3_c1/c2.log`) likewise match `LOCAL` within $1.8\sigma$ ($U$) / $1.2\sigma$ ($P$) at $\mu^*=0$ and $2.1\sigma$ ($U$) / $0.7\sigma$ ($P$) at $\mu^*=1.0$. Pair correlation differences (`analyze_knsf.py`):
- $N=216, \mu^*=0$ (30k): `g_site` RMSE $=0.0076$ (max $0.0318$), `g_cm` RMSE $=0.0357$ (max $0.1189$), `g1_u` ($r\ge 1.4$) RMSE $=0.0130$, `g2_u` ($r\ge 1.4$) RMSE $=0.0113$.
- $N=108, \mu^*=1$ (30k): `g_site` RMSE $=0.0053$ (max $0.0188$), `g_cm` RMSE $=0.0221$ (max $0.0821$), `g1_u` ($r\ge 1.4$) RMSE $=0.0162$, `g2_u` ($r\ge 1.4$) RMSE $=0.0128$.
- $N=108, \mu^*=0 / 1$ (`rev`, 30k, $Q_{\pm\alpha^*}$): `g_site` RMSE $=0.0074 / 0.0069$, `g2_u` ($r\ge 1.4$) RMSE $=0.0123 / 0.0111$.

---

## 6. Dual-Independent-Start Equilibration (`N=108`, $C_2$-Invariant Observables Only)

Start A (`isotropic`): random liquid from $T=3.0$. Start B (`polarized`): independent liquid centroid positions from $T=3.0$ with all molecules locked to $\hat{u}_i = +\hat{z}$ and plane-normal director $\pm\hat{n}_i = \pm\hat{x}$ ($P_{1uz}=P_{2uz}=P_{2nx}=+1.000$). Unphysical $P_{1nx}$ is omitted; `KNSF` uses the single move family $Q_{\pm\alpha^*}$ (`rev_w2_c1.log`, `rev_w2_c2.log`; `LOCAL` controls from `lane1.log`).

| Case (sweeps) | Method | Start | $U_{\mathrm{end}}$ | $Q_{\mathrm{end}}$ | $P_{1uz}$ | $P_{2uz}$ | $P_{2nx}$ |
|---|---|---|---:|---:|---:|---:|---:|
| $T=0.42, \mu^*=0$ (60k) | `LOCAL` | iso | $-15.624$ | $-0.014$ | $-0.023$ | $-0.002$ | $+0.036$ |
| $T=0.42, \mu^*=0$ (60k) | `LOCAL` | pol | $-15.663$ | $+0.036$ | **$+0.811$** | $+0.601$ | $+0.574$ |
| $T=0.42, \mu^*=0$ (60k) | `KNSF` | iso | $-15.731$ | $-0.003$ | $+0.042$ | $+0.061$ | $+0.022$ |
| $T=0.42, \mu^*=0$ (60k) | `KNSF` | pol | $-15.873$ | $-0.017$ | **$+0.239$** | $+0.342$ | $+0.579$ |
| $T=0.36, \mu^*=0$ (60k) | `LOCAL` | iso | $-15.721$ | $+0.002$ | $+0.009$ | $-0.029$ | $+0.015$ |
| $T=0.36, \mu^*=0$ (60k) | `LOCAL` | pol | $-15.940$ | $+0.103$ | **$+0.864$** | $+0.706$ | $+0.644$ |
| $T=0.36, \mu^*=0$ (60k) | `KNSF` | iso | $-15.962$ | $-0.001$ | $-0.003$ | $-0.035$ | $+0.008$ |
| $T=0.36, \mu^*=0$ (60k) | `KNSF` | pol | $-16.079$ | $-0.010$ | **$+0.216$** | $+0.370$ | $+0.638$ |
| $T=0.48, \mu^*=1$ (40k) | `LOCAL` | iso | $-15.458$ | $-0.013$ | $+0.045$ | $+0.024$ | $+0.058$ |
| $T=0.48, \mu^*=1$ (40k) | `LOCAL` | pol | $-15.814$ | $-0.026$ | **$+0.821$** | $+0.656$ | $+0.587$ |
| $T=0.48, \mu^*=1$ (40k) | `KNSF` | iso | $-15.816$ | $+0.000$ | $-0.022$ | $+0.025$ | $-0.023$ |
| $T=0.48, \mu^*=1$ (40k) | `KNSF` | pol | $-15.758$ | $+0.012$ | **$+0.341$** | $+0.382$ | $+0.628$ |

Note why $P_{2uz}$ plateaus near $+0.34\text{–}0.38$ while $P_{2nx} \approx +0.58\text{–}0.64$: for molecules whose plane normal lies near $\pm\hat{x}$ ($\langle n_x^2\rangle = (2 P_{2nx}+1)/3 \approx 0.75$), randomizing $\hat{u}$ within the plane perpendicular to $\hat{n}$ leaves a geometric residual $\langle P_2(u_z)\rangle = \frac{1}{4}P_2(n_x) \approx +0.16$ (and $+0.25$ at $\hat{n}=\pm\hat{x}$). Thus `KNSF` rapidly relaxes in-plane $\hat{u}$ order and potential energy while leaving the $\pm\hat{n}$ director line to decay slowly via local tumbling.

---

## 7. Temperature Sweep, Rigid-Body MD Baseline, and Cost per Independent Sample

All translational and scattering observables ($\mathrm{MSD}_{\mathrm{cm}}$, $F_s^{\mathrm{cm}}(q=4.6)$, $F_s^{\mathrm{site,phys}}(q=7.0)$, $F_{\mathrm{coh}}^{\mathrm{site}}(q\approx 7.0)$, $F_{\mathrm{coh}}^{\mathrm{cm}}(q\approx 4.6)$) subtract the instantaneous system center-of-mass displacement $\mathbf{R}_{\mathrm{CM}}(t)$. Every run starts from a `KNSF`-equilibrated configuration at the target $T$.

### 7.1 Pure LW-OTP Multi-Seed Averages (`N=108`, `KNSF p=0.50` vs `LOCAL`, `rev_w1_c1/c2.log`, `rev_w2_c1/c2.log`)

*(2 seeds `301`/`402` at $T=0.90, 0.70, 0.55, 0.48, 0.36, 0.32$; 3 seeds `301`/`402`/`503` for `KNSF` at $T=0.42$ with `run=64k`, 2 matched seeds `301`/`402` for `LOCAL` at $T=0.42$ with `run=48k`; 1 seed `301` at $T=1.20$.)*

| $T$ ($T_{\mathrm{OTP}}$) | `accFlip` | `LOCAL` late $\mathrm{dMSD}_{\mathrm{cm}}/\mathrm{dsw}$ | `KNSF` late $\mathrm{dMSD}_{\mathrm{cm}}/\mathrm{dsw}$ | Slope ratio (per loc move) | `KNSF` $\tau_{F_s^{\mathrm{site,phys}}}$ (sw) | `KNSF` $\tau_{F_{\mathrm{coh}}^{\mathrm{site}}}$ (sw) | `KNSF` $\tau_{P_{1u}}$ (sw) | `KNSF` $\tau_{P_{2u}}$ (sw) | Matched-lag $P_{2n}$ (`L`/`K`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1.20$ (720 K) | 0.0460 | $2.94\times 10^{-5}$ | $2.97\times 10^{-5}$ | 1.01× (2.0×) | 1065 | 2112 | 445 | 794 | 0.216 / 0.276 |
| $0.90$ (540 K) | 0.0319 | $2.09\times 10^{-5}$ | $1.62\times 10^{-5}$ | 0.78× (1.6×) | 2178 | 4598 | 983 | 1950 | 0.318 / 0.393 |
| $0.70$ (420 K) | 0.0215 | $8.80\times 10^{-6}$ | $1.03\times 10^{-5}$ | 1.18× (2.4×) | 4423 | 8475 | 1901 | 3853 | 0.499 / 0.468 |
| $0.55$ (330 K) | 0.0130 | $7.71\times 10^{-7}$ | $5.01\times 10^{-6}$ | **6.50×** (13.0×) | 7902 | 15930 | 5066 | 7590 | 0.819 / 0.501 |
| $0.48$ (288 K) | 0.0095 | $1.01\times 10^{-6}$ | $3.82\times 10^{-6}$ | **3.80×** (7.6×) | 13695 | ~22416 | 8308 | 13715 | 0.788 / 0.542 |
| $0.42$ (252 K) | 0.0067 | $1.89\times 10^{-7}$ | $1.90\times 10^{-6}$ | **10.09×** (20.2×) | 31100 | ~53214* | 20354 | 30802 | 0.896 / 0.695 |
| $0.36$ (216 K) | 0.0042 | $2.18\times 10^{-7}$ | $9.00\times 10^{-7}$ | **4.13×** (8.3×) | — ($0.496$ end) | — ($0.638$ end) | 34279 (`s2`; `s1` $0.470$) | — ($0.497$ end) | 0.899 / 0.824 |
| $0.32$ (192 K) | 0.0027 | $2.00\times 10^{-7}$ | $9.72\times 10^{-7}$ | **4.85×** (9.7×) | — ($0.529$ end) | — ($0.690$ end) | — ($0.445$ end) | — ($0.516$ end) | 0.913 / 0.833 |

Arrhenius fits (`analyze_knsf.py`):
- Flip acceptance ($T=0.32\text{–}1.20$): $\mathrm{acc}(T) = 0.1242\exp(-1.2244/T)$, $R^2 = 0.9996$.
- $\tau_{P_{1u}}(T)$ ($T=0.42\text{–}1.20$): $62.98\exp(+2.3984/T)$ sweeps, $R^2 = 0.9973$.
- $\tau_{P_{2u}}(T)$ ($T=0.42\text{–}1.20$): $140.64\exp(+2.2400/T)$ sweeps, $R^2 = 0.9923$.
- $\tau_{F_s^{\mathrm{site,phys}}}(T)$ ($T=0.42\text{–}1.20$): $203.20\exp(+2.0725/T)$ sweeps, $R^2 = 0.9925$.

**Relabeling-bias check at $T=0.42$:** Across our 3 `KNSF` seeds (`301`/`402`/`503`), nearest-site reassigned $\tau_{F_s^{\mathrm{site,phys}}} = 25,937 / 37,703 / 29,661$ sw (mean `31,100 ± 3,472 sw`, `74.2 ± 8.1 s` CPU) is **1.68×–1.98×** longer than the pure-$Q_{\pm\alpha^*}$ raw-labeled diagnostic (`diag_Fss_lbl = 15,421 / 19,023 / 15,711 sw`) and **2.55×–3.71×** longer (mean `3.06×`) than the earlier mixed-move raw-labeled value (`10,166 sw`, which additionally suffered round-trip $Q_{121}+K_{180}$ base-site swaps).

### 7.2 Wall-Clock CPU Cost per $1/e$ Relaxation: `KNSF-MC` vs Symplectic Rigid-Body MD (`N=108`, same hardware)

*(MD uses symplectic NO_SQUISH quaternion Velocity-Verlet, $\delta t=0.004$, with Andersen thermostat collision probability $p=0.005/\text{step}$, rate $\nu=1.25/\text{time unit}$. All values in this table are curve-averaged over available seeds on identical 2-core concurrent load; solo 1-core calibration at $T=0.42$ confirms the same relative cost ratio: `MD = 0.1774 s/u` vs `KNSF = 1.826 ms/sw` = `97.2 sw/u`, vs `91.6 sw/u` under 2-core load.)*

| $T$ | `MD` CPU/u | `KNSF` CPU/sw | $F_s^{\mathrm{site,phys}}$ (`MD`/`KNSF`) | $F_{\mathrm{coh}}^{\mathrm{site}}$ (`MD`/`KNSF`) | $P_1(\hat{u})$ (`MD`/`KNSF`) | $P_2(\hat{u})$ (`MD`/`KNSF`) |
|---:|---:|---:|---:|---:|---:|---:|
| $1.20$ | 0.2218 s | 2.41 ms | 0.28 s / 2.57 s (0.11×) | 0.49 s / 5.09 s (0.10×) | 4.80 s / 1.07 s (**4.5×**) | 1.60 s / 1.91 s (0.83×) |
| $0.90$ | 0.2202 s | 2.39 ms | 0.73 s / 5.19 s (0.14×) | 1.38 s / 10.85 s (0.13×) | 13.18 s / 2.30 s (**5.7×**) | 4.47 s / 4.69 s (0.95×) |
| $0.70$ | 0.2205 s | 2.38 ms | 2.01 s / 10.47 s (0.19×) | 3.69 s / 19.73 s (0.19×) | 25.29 s / 4.53 s (**5.6×**) | 8.73 s / 9.17 s (0.95×) |
| $0.55$ | 0.2200 s | 2.43 ms | 13.17 s / 19.24 s (0.68×) | 28.33 s / 37.72 s (0.75×) | 136.96 s / 12.38 s (**11.1×**) | 53.14 s / 18.42 s (**2.9×**) |
| $0.48$ | 0.2186 s | 2.38 ms | 39.71 s / 29.59 s (1.34×) | 71.23 s / 53.24 s (1.34×) | ~293.2 s* / 19.70 s (**~14.9×**) | 124.60 s / 28.99 s (**4.3×**) |
| $0.42$ | 0.2188 s | 2.39 ms | 153.2 s / 71.9 s (2.13×†) | ~259.5 s* / ~127.0 s* (2.04×†) | ~671.9 s* / 48.48 s (**~13.9×**) | ~304.6 s* / 73.45 s (**~4.2×**) |

*\*Single-exponential estimates $-t_{\max}/(\ln C_{\mathrm{end}})$ from partially decayed curves (`T=0.48` 2-seed MD: $t_{\max}=838.4$, `P1u=0.535`; `T=0.42` 3-seed MD: $t_{\max}=838.4$, `Fcoh_s=0.493`, `P1u=0.761`, `P2u=0.548`; `T=0.42` 3-seed KNSF: $t_{\max}=52400$, `Fcoh_s=0.374`). Because stretched-exponential glassy decays bend slower than single exponentials, MD `*` figures are conservative lower bounds.*

*†Seed-to-seed variance at $T=0.42$ ($N=108$, 3 MD seeds vs 3 KNSF seeds):* Two of our three MD seeds cross $1/e$ directly on $F_s^{\mathrm{site}}$ (`seed 323`: `457.1 u = 98.5 s`, `P1u~509 s*`, `P2u~234 s*`; `seed 324`: `490.3 u = 107.5 s`, `P1u~630 s*`, `P2u~246 s*`) while `seed 322` is ~2.4× slower (`Fss~244 s*`, `P1u~1030 s*`, `P2u~540 s*`); the earlier MD benchmark gave `401.6 u = 76.5 s` (`87.0 s` on this CPU). Against individual MD runs, `KNSF` (`74.2 ± 8.1 s` for `Fss_phys`, `~129 s` for `Fcoh_s`) ranges from **~1.0× to ~2.1×** (roughly parity to ~2× — **no robust CPU speedup over MD** on site-density or centroid relaxation), whereas $P_1(\hat{u})$ (`48.6 ± 0.6 s`) and $P_2(\hat{u})$ (`73.5 ± 2.6 s`) show tight 3-seed precision and clear **~10–21×** ($P_1(\hat{u})$) and **~3.2–7.4×** ($P_2(\hat{u})$) CPU speedups over every MD seed.

On centroid translation `MSDcm` alone (rate per run-second and per lag-second), `MD` vs `KNSF` gives `1.49e-3` vs `1.56e-3/s` run (`1.78e-3` vs `1.90e-3/s` lag) at $T=0.48$, and `6.99e-4` vs `7.85e-4/s` run (`8.31e-4` vs `9.58e-4/s` lag) at $T=0.42$ (with individual MD seeds spanning `4.35e-4` to `9.54e-4/s`), confirming rough parity with MD.

---

## 8. Ablations, Dipolar Robustness, Finite-Size Convergence, and Negative Controls

### 8.1 Flip-Probability Ablation (`N=108, T=0.48, 30k sw, seed=311`, `rev_w2_c1.log`)
*(Because $Q_{K180}^{\pm} = Q_{121}^{\pm}\mathbf{R}_x(\pi)$ is physically identical to $Q_{121}^{\pm}$, only the total flip probability $p_{\mathrm{flip}}$ of $Q_{\pm\alpha^*}$ is a physical parameter.)*

| $p_{\mathrm{flip}}$ | `CPU/sw` | `accFlip` | $\tau_{F_s^{\mathrm{site,phys}}}$ | $\tau_{P_{1u}}$ | $\tau_{P_{2u}}$ | End $\mathrm{MSD}_{\mathrm{cm}}$ | End $F_s^{\mathrm{site,phys}}$ | End $P_{2n}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.25$ | 2.31 ms | 0.0105 | 15116 | 7919 | 14945 | 0.0946 | 0.268 | 0.654 |
| $0.50$ (`s311`, 30k) | 2.39 ms | 0.0102 | — ($0.431$ end) | 17136 | — ($0.406$ end) | 0.0684 | 0.431 | 0.762 |
| $0.50$ (`s1,s2` mean, 40k) | 2.38 ms | 0.0095 | 13695 | 8308 | 13715 | 0.1478 | 0.183 | 0.542 |
| $0.75$ | 2.44 ms | 0.0103 | — ($0.504$ end) | 16587 | — ($0.459$ end) | 0.0521 | 0.504 | 0.819 |

Increasing $p_{\mathrm{flip}}$ to $0.75$ starves local moves (reducing `MSDcm` and slowing cage relaxation); $p_{\mathrm{flip}} \in [0.25, 0.50]$ balances in-plane flips against local cage rearrangements.

### 8.2 Dipolar LW-OTP Sweep (`+2q,-q,-q`, shifted-force Coulomb, `N=108, T=0.48, 25k sw, seed=501`, `rev_w2_c1.log`)
| $\mu^*$ (Debye) | `accFlip` | $U_{\mathrm{mid}}$ (`L`/`K`) | End $\mathrm{MSD}_{\mathrm{cm}}$ (`L`/`K`) | End $F_s^{\mathrm{site,phys}}$ (`L`/`K`) | End $P_{1u}$ (`L`/`K`) | $\tau_{P_{1u}}$ (`K`, sw) | End $P_{2n}$ (`L`/`K`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.0$ (0.00 D) | 0.0098 | $-15.47 / -15.42$ | 0.0210 / 0.0881 | 0.749 / 0.314 | 0.974 / 0.204 | 10754 | 0.924 / 0.694 |
| $0.5$ (1.53 D) | 0.0090 | $-15.37 / -15.65$ | 0.0374 / 0.0700 | 0.605 / 0.367 | 0.946 / 0.150 | 9765 | 0.854 / 0.757 |
| $1.0$ (3.06 D) | 0.0076 | $-15.74 / -15.77$ | 0.0418 / 0.0597 | 0.623 / 0.451 | 0.944 / 0.326 | 17358 | 0.847 / 0.802 |
| $1.5$ (4.58 D) | 0.0035 | $-16.01 / -15.94$ | 0.0423 / 0.0564 | 0.592 / 0.482 | 0.938 / 0.534 | — | 0.832 / 0.806 |
| $2.0$ (6.11 D) | 0.0015 | $-16.47 / -16.68$ | 0.0406 / 0.0695 | 0.599 / 0.433 | 0.956 / 0.638 | — | 0.864 / 0.773 |

`KNSF` retains substantial acceptance and dipole-reorientation ($P_1(\hat{u})$) speedup across typical organic molecular dipole moments ($\mu^* \le 1.5$, $\sim 4.6\text{ D}$), degrading by only $1.3\times$ at $3.06\text{ D}$ and $2.8\times$ at $4.58\text{ D}$.

### 8.3 Finite-Size Convergence (`rho=0.3212, mu*=0`, `KNSF p=0.50`, `rev_w1` & `rev_w2_c2.log`)
| $T$ | $N$ | Run (sw) | `CPU/sw` | `accFlip` | $U_{\mathrm{mid}}$ | $Q_{\mathrm{end}}$ | $\tau_{F_s^{\mathrm{site,phys}}}$ | $\tau_{F_{\mathrm{coh}}^{\mathrm{site}}}$ | $\tau_{P_{1u}}$ | $\tau_{P_{2u}}$ | `gerr` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.70$ | 108 (2-seed) | 20k | 2.38 ms | 0.0215 | $-14.54$ | $-0.010$ | 4423 | 8475 | 1901 | 3853 | $1.6\times 10^{-15}$ |
| $0.70$ | 216 (`s601`) | 15k | 5.42 ms | 0.0203 | $-14.81$ | $+0.001$ | 3890 | 8070 | 2020 | 3648 | $2.2\times 10^{-15}$ |
| $0.70$ | 324 (`s601`) | 10k | 7.10 ms | 0.0208 | $-14.68$ | $+0.002$ | 3778 | 8073 | 2225 | 3499 | $2.2\times 10^{-15}$ |
| $0.48$ | 108 (2-seed) | 40k | 2.38 ms | 0.0095 | $-15.38$ | $+0.003$ | 13695 | ~22416 | 8308 | 13715 | $1.6\times 10^{-15}$ |
| $0.48$ | 216 (`s601`) | 24k | 5.35 ms | 0.0093 | $-15.48$ | $+0.009$ | 17334 | — ($0.495$ end) | 11990 | 18220 | $2.1\times 10^{-15}$ |
| $0.48$ | 324 (`s601`) | 16k | 7.09 ms | 0.0093 | $-15.48$ | $-0.004$ | 13332 | — ($0.449$ end) | 6672 | 12331 | $2.7\times 10^{-15}$ |

(`N=108` rows average seeds `301` and `402`; `N=216` and `N=324` use single seed `601`. At $T=0.70$, `accFlip` agrees within $\pm 0.0006$ and $\tau_{F_s^{\mathrm{site,phys}}}, \tau_{F_{\mathrm{coh}}^{\mathrm{site}}}, \tau_{P_{1u}}, \tau_{P_{2u}}$ stay within $\pm 9.8\%, \pm 3.3\%, \pm 8.6\%, \pm 5.1\%$ of the 3-size mean. At $T=0.48$, `accFlip` agrees within $\pm 0.0001$, and single-seed $N=216, 324$ relaxation times scatter symmetrically around $N=108$ with no systematic drift vs $N$.)

### 8.4 Straight-Line-Morph NCMC Comparison (`slncmc_compare.c`, `N=108`, `lane2b.log`)
| $T$ | `M=1` raw `KNSF` | `M=4, nsw=1` | `M=8, nsw=1` | `M=16, nsw=1` |
|---:|---:|---:|---:|---:|
| $0.70$ | 0.0283 (480 acc/s) | 0.0325 (52.7 acc/s) | 0.0400 (29.3 acc/s) | 0.0400 (11.6 acc/s) |
| $0.50$ | 0.0145 (246 acc/s) | 0.0300 (48.0 acc/s) | 0.0120 (8.7 acc/s) | 0.0333 (9.9 acc/s) |
| $0.42$ | 0.0077 (132 acc/s) | 0.0175 (28.3 acc/s) | 0.0120 (8.7 acc/s) | 0.0267 (8.1 acc/s) |

Fixed-shell force-biased MALA NCMC along the $0.15\,\sigma$ straight-line morph raises per-trial acceptance $3.5\times$ at $T=0.42$, but costs $56\times$ more CPU per trial, leaving raw `M=1` `KNSF-MC` **16×** more efficient in accepted flips per CPU second.

### 8.5 Monodisperse Rigid ASD Toluene Negative Control (`asd_toluene_control.c`, `N=128, rho=0.932`, `lane1b.log`)
| $T$ | $U/N$ | `raw180` | `mtm180(K16)` | `pivA_OBMC(>60°,K16)` | `alch_NCMC(M8)` |
|---:|---:|---:|---:|---:|---:|
| $0.90$ | $-3.948$ | $0.0000$ | $0.0005$ | $0.0055$ | $0.0000$ |
| $0.60$ | $-4.861$ | $0.0000$ | $0.0000$ | $0.0000$ | $0.0000$ |
| $0.45$ | $-5.088$ | $0.0000$ | $0.0000$ | $0.0000$ | $0.0000$ |
| $0.35$ | $-5.466$ | $0.0000$ | $0.0000$ | $0.0000$ | $0.0000$ |

The combined $8.5\times$ LJ well-depth asymmetry ($\epsilon_A=1, \epsilon_B=0.117$) and $21\%$ size asymmetry ($\sigma_A=1, \sigma_B=0.788$) kill all four Hamiltonian-preserving moves in deeply equilibrated samples for $T \le 0.60$ (`raw180`: `0/5000`, $<2\times 10^{-4}$; `mtm180`, `pivA_OBMC`: `0/2000`, $<5\times 10^{-4}$; `alch_NCMC(M8)`: `0/300`, $<3.3\times 10^{-3}$).

---

## 9. Reproducibility

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
gcc -O3 -march=native -Wall -Wextra lwotp_knsf.c -lm -o lwotp_knsf
gcc -O3 -march=native asd_toluene_control.c -lm -o asd_toluene_control
gcc -O3 -march=native slncmc_compare.c -lm -o slncmc_compare
./lwotp_knsf selftest
python3 analyze_knsf.py
```

All raw logs and data files live in `data/` (`selftest.log`, `rev_w1_c1.log`, `rev_w1_c2.log`, `rev_w2_c1.log`, `rev_w2_c2.log`, `rev_w3_c1.log`, `rev_w3_c2.log`, `lane1.log`, `lane1b.log`, `lane2.log`, `lane2b.log`, `lane3.log`, `eq_*.gr`, `dual_*.csv`, `dyn_*.dat`).

## 10. Weakest Step and Open Questions

- **Weakest step:** At $T=0.42$, the rigid-body MD relaxation times marked `*` for $P_1(\hat{u})$, $P_2(\hat{u})$, and $F_{\mathrm{coh}}^{\mathrm{site}}$ are single-exponential estimates $-t_{\max}/\ln(C_{\mathrm{end}})$ from partially decayed curves (conservative lower bounds under stretched-exponential slowing), and $N=108$ single-seed MD structural relaxation shows ~2.4× seed-to-seed variance (e.g., $\tau_{F_s^{\mathrm{site}}}=457\text{ u}$ vs $\sim 1103\text{ u}^*$ across our two MD seeds). In addition, while $T=0.32$ is $51\text{ K}$ below *experimental* OTP $T_g$, the model's own calorimetric $T_g$ ($\tau_\alpha/\tau_0=10^{12}$) at $\rho_{\mathrm{mol}}=0.3212$ was not directly reached.
- **Open:** Breaking the $\pm\hat{n}$ nematic-director invariance and achieving large ($10^6\text{–}10^{10}$) *structural and centroid-translational* speedups over MD on rigid attractive-LJ / dipolar molecules (and on strongly asymmetric molecules like monodisperse ASD toluene) without introducing polydispersity or modifying the force field remains open.
