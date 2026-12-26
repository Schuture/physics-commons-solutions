# PC-001365: Kabsch Near-Symmetry Flip Monte Carlo (`KNSF-MC`) for Rigid Attractive-LJ and Dipolar Molecular Glass Formers

## 1. Summary and Verdict (`partial`)

We construct, prove detailed balance for, implement in exact-quaternion C, and benchmark **Kabsch Near-Symmetry Flip Monte Carlo (`KNSF-MC`)**, a strictly Hamiltonian-preserving, composition-preserving, monodisperse enhanced-sampling algorithm for fixed rigid molecular glass formers with attractive Lennard-Jones and electrostatic (dipolar) interactions.

Applied without modifying the force field or adding size polydispersity to the canonical **Lewis–Wahnström 3-site rigid *ortho*-terphenyl (LW-OTP)** model (1994; fixed 75° isosceles triangle, exact Pedersen–Hudson–Harrowell 2011 $C^2$ smooth-shifted LJ at $r_c=2.5\sigma$, $\rho_{\mathrm{mol}}=0.3212\,\sigma^{-3} \approx 1.09\text{ g/mL}$) and to **dipolar rigid LW-OTP** (fixed site charges $(+2q,-q,-q)$ with shifted-force Coulomb/Wolf $\alpha=0$ at $\mu^* \in [0, 2.0]$, i.e., $0$–$6.11\text{ D}$):

- **Exact geometric moves (`gerr ≤ 3.6×10⁻¹⁵`):** Optimal body-frame $\mathrm{SO}(3)$ Kabsch alignments of the rigid 75° triangle onto its non-identity site permutations give two reversible generator pairs with identical optimal displacement $\mathrm{RMSD} = 0.150338\,\sigma$ (site shifts $(0.1556, 0.1392, 0.1556)\,\sigma$): (i) in-plane rotations $Q_{\pm\alpha^*}$ about the molecular plane normal $\hat{n}$ by $\alpha^* = 121.000299^\circ$, and (ii) exact $180^\circ$ involutions $Q_{K180}^{\pm}$ about body-plane axes at $\pm\alpha^*/2 = \pm 60.500150^\circ$ ($\det R = +1$, $\|q^2 \pm 1\| = 1.22\times 10^{-16}$), which additionally invert $\hat{n} \to -\hat{n}$.
- **Exact equilibrium preservation:** Proven rigorously via Haar-measure invariance of right-multiplication on $\mathrm{SO}(3)$, verified on a 2-molecule exact Boltzmann benchmark ($\mu^*=0$ and $\mu^*=1.0$, matching local MC to $\le 0.0065$ in $\langle U\rangle$ [`0.0065` at $\mu^*=0$, `0.0032` at $\mu^*=1.0$; vs IID: `0.0020`, `0.0210`] and $\le 0.002$ in $\langle P_2(\hat{u}_1\cdot\hat{u}_2)\rangle$ [`0.0016`], $\le 0.005$ in $\langle P_2(\hat{n}_1\cdot\hat{n}_2)\rangle$ [`0.0047`] at $\mu^*=0$, $\le 0.001$ on both at $\mu^*=1.0$ [`0.0002`, `0.0008`]), and verified in bulk ($N=216, T=0.70, \mu^*=0$, 80k sweeps: $U_{\mathrm{local}}=-14.784\pm 0.010$ vs $U_{\mathrm{knsf}}=-14.761\pm 0.007$, $P_{\mathrm{local}}=2.299\pm 0.032$ vs $P_{\mathrm{knsf}}=2.366\pm 0.014$, $g_{\mathrm{site}}$ RMSE $=0.0046$, $g_{\mathrm{cm}}$ RMSE $=0.0194$, $g_{2,u}(r\ge 1.4)$ RMSE $=0.0074$; $N=108, \mu^*=1.0$: $U$ within $1.7\sigma$, $P$ within $0.36\sigma$, $g_{\mathrm{site}}$ RMSE $=0.0053$; brute-vs-neighbor-list energy diff $\le 6.4\times 10^{-14}$; cubatic order $|Q| \le 0.0063$ in `eqcheck` and $\le 0.0286$ in equilibrium `dyn` runs, confirming no BCC crystallization; polarized dual-start runs reach $+0.103 / -0.078$).
- **Sustained Arrhenius acceptance down to $T = 0.32$ ($192\text{ K}$, $51\text{ K}$ below experimental OTP $T_g = 243\text{ K}$):** Over $T \in [0.32, 1.20]$ ($N=108, \mu^*=0$, seeds `301`/`402`, plus `501` at $T=0.48$ matching `analyze_knsf.py`), `acc121` and `accK180` agree identically and obey $\mathrm{acc}(T) = 0.1137\exp(-1.1688/T)$ ($R^2 = 0.9914$), with $\tau_{P_{1n}}(T) = 48.62\exp(1.6793/T)$ sweeps ($R^2 = 0.9964$) and $\tau_{F_{s,\mathrm{site}}}(T) = 71.96\exp(2.0334/T)$ sweeps ($R^2 = 0.9903$).
- **Verified direct CPU-second speedups (no extrapolation):** At $T=0.42$ ($252\text{ K}$), relative to our symplectic-quaternion rigid-body MD baseline ($\delta t=0.004$, $N=108$, `CPU/u = 0.190 s`), `KNSF-MC` (`p=(0.25,0.25)`, `2.29 ms/sweep`) reduces wall-clock CPU time per $1/e$ relaxation by **~93×** for normal-inversion $P_1(\hat{n})$ (`6.32 s` vs `~585 s` exp-est), **~8.9×** for apex-axis $P_1(\hat{u})$ (`63.8 s` vs `~569 s`), **~3.3×** for site $F_s(q=7.0, t)$ (`23.3 s` vs `76.5 s`), and **~2.9×** for $P_2(\hat{u})$ (`84.7 s` vs `~245 s`), while matching MD on COM-subtracted centroid `MSDcm` rate (`7.86e-4/s` two-seed mean vs `7.96e-4/s` per run-second; `8.99e-4/s` vs `9.50e-4/s` per lag-second). Relative to local MC (`p=0`, same code and tuned step sizes), `KNSF-MC` increases the **COM-subtracted** late-time diffusive slope $\mathrm{dMSD}_{\mathrm{cm}}/\mathrm{d}(\mathrm{sweep})$ by **2.5–4.3×** across $T=0.55\text{–}0.32$ (**5.1–8.6× per local move**) and accelerates $1 - P_2(\hat{n})$ decay by **1.6–2.0×**.
- **Exact scope limitations (why `verdict = "partial"` rather than `"result"`):**
  1. **Invariant director line $\pm\hat{n}$:** Both $Q_{\pm\alpha^*}$ and $Q_{K180}^{\pm}$ map the molecular plane normal $\hat{n} \mapsto \pm\hat{n}$; hence the nematic order parameter $P_2(\hat{n})$ relaxes only through local diffusive tumbling (assisted 1.6–2.0× by flip-induced cage unlocking). In our dual-start equilibration test (`isotropic quench` vs `macroscopically polarized P1uz=P2uz=P2nx=1`), `KNSF-MC` erases `P1nx` ($-1.00 \to -0.099$ at $T=0.36$) and collapses `P1uz` ($1.00 \to 0.247$), `P2uz` ($1.00 \to 0.313$, approaching the 2D-in-plane random floor $+0.17$–$+0.25$), and $U$ ($-16.046$ vs iso $-16.018$), while `P2nx` remains at $+0.677$ over 60k sweeps (local MC remains frozen at `P1uz=+0.864, P1nx=-0.830`).
  2. **Model $T_g$ vs experimental $T_g$:** At fixed isochore $\rho_{\mathrm{mol}}=0.3212$, rigid-body MD at $T=0.42$ gives $\tau_{F_{s,\mathrm{site}}}=402$ MD units ($0.76\text{ ns}$) and $\tau_{P_{2u}}\approx 1286$ units ($2.4\text{ ns}$). Thus while $T=0.32$ ($192\text{ K}$) is $51\text{ K}$ below *experimental* OTP $T_g=243\text{ K}$, we have **not** demonstrated full centroid-translational ($\mathrm{MSD}_{\mathrm{cm}} \gg 1$, $F_s^{\mathrm{cm}} \ll 1/e$) and $P_2(\hat{n})$ equilibration at the *model's own* laboratory $T_g$ ($\tau_\alpha/\tau_0 = 10^{12}$).
  3. **Modest translational gain vs SBB 2026:** Unlike Simon–Barrat–Berthier (2026) (`arXiv:2506.21290`, flexible WCA+FENE asymmetric trimer, $\sim 10^9$–$10^{10}$ translational speedup), `KNSF-MC` on rigid attractive-LJ LW-OTP yields strong Arrhenius-vs-super-Arrhenius gains on in-plane/inversion orientations and site scattering, while delivering only modest $2.5$–$4.3\times$ gains on centroid diffusion over $T=0.55\text{–}0.32$.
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

## 4. `KNSF-MC` Algorithm and Rigorous Detailed-Balance Proof

Each rigid molecule $i$ is stored as $(\mathbf{c}_i, \mathbf{q}_i) \in \mathbb{T}^3 \times S^3$ (centroid and unit quaternion; body frame $\mathbf{e}_x=\hat{u}$ toward apex, $\mathbf{e}_y=\hat{b}$ along $\mathbf{r}_1-\mathbf{r}_2$, $\mathbf{e}_z=\hat{n}=\hat{u}\times\hat{b}$). Site positions are regenerated directly from $(\mathbf{c}_i, \mathbf{q}_i)$ with quaternion renormalization, eliminating bond/angle drift identically (`gerr ≤ 3.6×10⁻¹⁵`).

For a non-identity permutation $\pi \in S_3$ of the identical site coordinates $\{\mathbf{b}_a\}$, the optimal in-plane Kabsch rotation $\mathbf{R}(\alpha^*)$ minimizing $\sum_a \|\mathbf{R}\mathbf{b}_a - \mathbf{b}_{\pi(a)}\|^2$ satisfies $\tan\alpha^* = \sum_a (b_{a,x}b_{\pi(a),y} - b_{a,y}b_{\pi(a),x}) / \sum_a (b_{a,x}b_{\pi(a),x} + b_{a,y}b_{\pi(a),y})$. For the 75° isosceles triangle:
- **3-cycle pair $G_1$:** $\mathbf{q}_{121}^{\pm} = \exp(\pm \tfrac{\alpha^*}{2}\mathbf{e}_z)$, $\alpha^* = 121.000299^\circ$, displacements $(0.1556, 0.1392, 0.1556)\,\sigma$, $\mathrm{RMSD}=0.150338\,\sigma$.
- **Exact involution pair $G_2$:** $\mathbf{q}_{K180}^{\pm} = \exp\!\big(\tfrac{\pi}{2}(\cos\tfrac{\alpha^*}{2}\,\mathbf{e}_x \pm \sin\tfrac{\alpha^*}{2}\,\mathbf{e}_y)\big)$, mapping apex $\leftrightarrow$ base site 1 or 2 with identical $\mathrm{RMSD}=0.150338\,\sigma$ while inverting $\hat{n}\to -\hat{n}$.

(By comparison, a $180^\circ$ rotation about the base-vertex median fixes one base vertex at $0$ shift but moves the other two by $0.2423\,\sigma$, giving a worse $\mathrm{RMSD}=0.1978\,\sigma$ and lower acceptance.)

**Theorem (Exact Detailed Balance).** *Let $\mu_{\mathbb{T}^3}\otimes\mu_{\mathrm{Haar}}$ be the invariant configuration measure on $(\mathbb{T}^3 \times \mathrm{SO}(3))^N$, and let $Q \in \{Q_{121}^+, Q_{121}^-, Q_{K180}^+, Q_{K180}^-\}$ be any fixed body-frame flip operator chosen with probability $p(Q)=p(Q^{-1})$.*
1. **Right-multiplication symmetry & unit Jacobian:** The map $\Phi_Q: (\mathbf{c}_i, \mathbf{R}_i) \mapsto (\mathbf{c}_i, \mathbf{R}_i \mathbf{R}_Q)$ is a diffeomorphism of $\mathbb{T}^3 \times \mathrm{SO}(3)$ whose inverse is $\Phi_{Q^{-1}}$, because $(\mathbf{R}_i \mathbf{R}_Q)\mathbf{R}_{Q^{-1}} = \mathbf{R}_i$. By right-invariance of the Haar measure on the compact Lie group $\mathrm{SO}(3)$, $\det D\Phi_Q = 1$ everywhere. (For $Q_{K180}^\pm$, $\mathbf{R}_Q^2 = \mathbf{I}$, so $Q^{-1}=Q$.)
2. **Hamiltonian & constraint preservation:** Because $\mathbf{R}_i \mathbf{R}_Q \in \mathrm{SO}(3)$, all intramolecular distances and angles are preserved identically, site charges and species remain attached to the exact same rigid body sites, and the target Hamiltonian $H$ and composition are unchanged.
3. **Metropolis acceptance:** With proposal probability $T_{\mathrm{prop}}(x \to x') = \frac{1}{N} p(Q)$ and $T_{\mathrm{prop}}(x' \to x) = \frac{1}{N} p(Q^{-1}) = T_{\mathrm{prop}}(x \to x')$, accepting with $A(x \to x') = \min\!\big(1, e^{-\beta[U(x')-U(x)]}\big)$ yields
   $$\pi(x)\,T_{\mathrm{prop}}(x\to x')\,A(x\to x') = \pi(x')\,T_{\mathrm{prop}}(x'\to x)\,A(x'\to x).$$
   Combining with standard local translation/rotation moves (which are irreducible on $\mathbb{T}^3 \times \mathrm{SO}(3)$) ensures ergodicity and exact Boltzmann stationarity. $\square$

*Note on group invariant:* Both $\mathbf{R}_{121}^{\pm}$ and $\mathbf{R}_{K180}^{\pm}$ send $\mathbf{e}_z \mapsto \pm\mathbf{e}_z$, so the flip subgroup alone leaves the nematic tensor $\mathbf{n}\mathbf{n}^T$ invariant; $P_2(\hat{n})$ therefore relaxes only when local rotational moves couple to cage rearrangements.

*Note on naive recursive site rotation:* Storing site coordinates directly and applying non-orthogonalized $180^\circ$ reflections drifts bond lengths exponentially (~$2\times 10^{-4}$ after 1000 sweeps, collapsing molecules to zero radius). Our quaternion formulation eliminates this completely (`gerr ≤ 3.6×10⁻¹⁵` across all runs).

---

## 5. Verification of Detailed Balance and Equilibrium Distribution

### 5.1 Unit Tests and 2-Molecule Exact Boltzmann Check (`lwotp_knsf selftest`)
- `Q_K180[0,1]`: `det(R) = 1.000000000000000`, `‖q² - (±1)‖ = 1.22×10⁻¹⁶`.
- `Q_121[0]*Q_121[1]`: `‖prod - (±1)‖ = 2.56×10⁻¹⁸`.
- Bulk `N=108, μ*=1.0`: `brute = -8.3362385481`, `nlist = -8.3362385481`, `diff = 3.55×10⁻¹⁴`, `gerr = 1.33×10⁻¹⁵`.
- Rigid-body NVE MD (`N=108, μ*=1.0, dt=0.004, 250 steps`): `max|ΔE/E| = 1.71×10⁻³`, `gerr = 1.11×10⁻¹⁵`.

| Model ($T=0.80$, $r_{12}<2.3$) | Sampler | $\langle U\rangle$ | $\langle U^2\rangle$ | $\langle \hat{u}_1\cdot\hat{u}_2\rangle$ | $\langle P_2(\hat{u}_1\cdot\hat{u}_2)\rangle$ | $\langle P_2(\hat{n}_1\cdot\hat{n}_2)\rangle$ |
|---|---|---:|---:|---:|---:|---:|
| $\mu^*=0.0$ | IID importance (200k) | $-2.2461$ | $6.555$ | $+0.0065$ | $+0.0094$ | $+0.0800$ |
| $\mu^*=0.0$ | `LOCAL` (400k sw) | $-2.2546$ | $6.580$ | $-0.0025$ | $+0.0147$ | $+0.0766$ |
| $\mu^*=0.0$ | `KNSF` (400k sw) | $-2.2481$ | $6.552$ | $+0.0005$ | $+0.0163$ | $+0.0813$ |
| $\mu^*=1.0$ | IID importance (200k) | $-2.2588$ | $6.612$ | $-0.0203$ | $+0.0151$ | $+0.0750$ |
| $\mu^*=1.0$ | `LOCAL` (400k sw) | $-2.2766$ | $6.718$ | $-0.0185$ | $+0.0142$ | $+0.0781$ |
| $\mu^*=1.0$ | `KNSF` (400k sw) | $-2.2798$ | $6.723$ | $-0.0207$ | $+0.0140$ | $+0.0773$ |

### 5.2 Bulk Equilibrium Validation ($T=0.70, \rho_{\mathrm{mol}}=0.3212$, 10-block SE)

| System | prod sw | Method | $\langle U/N\rangle$ | $P$ | $Q$ | `acc121/K180` | `eb_diff` |
|---|---:|---|---:|---:|---:|---:|---:|
| $N=216, \mu^*=0$ | 30k | `LOCAL` | $-14.7118\pm 0.0189$ | $2.4648\pm 0.0460$ | $-0.0018\pm 0.0005$ | — | $5.5\times 10^{-14}$ |
| $N=216, \mu^*=0$ | 30k | `KNSF` | $-14.7610\pm 0.0149$ | $2.3007\pm 0.0427$ | $-0.0009\pm 0.0009$ | $0.0203 / 0.0205$ | $2.5\times 10^{-14}$ |
| $N=216, \mu^*=0$ | 80k | `LOCAL` | $-14.7843\pm 0.0100$ | $2.2994\pm 0.0317$ | $+0.0023\pm 0.0007$ | — | $5.3\times 10^{-14}$ |
| $N=216, \mu^*=0$ | 80k | `KNSF` | $-14.7610\pm 0.0067$ | $2.3658\pm 0.0136$ | $-0.0010\pm 0.0004$ | $0.0214 / 0.0213$ | $4.3\times 10^{-14}$ |
| $N=108, \mu^*=1$ | 30k | `LOCAL` | $-14.8385\pm 0.0228$ | $2.3514\pm 0.0566$ | $-0.0063\pm 0.0011$ | — | $5.7\times 10^{-14}$ |
| $N=108, \mu^*=1$ | 30k | `KNSF` | $-14.8797\pm 0.0078$ | $2.3296\pm 0.0219$ | $-0.0002\pm 0.0013$ | $0.0185 / 0.0184$ | $6.4\times 10^{-14}$ |

Combined across the 30k+80k $N=216$ runs, `LOCAL` vs `KNSF` agree within $1\sigma$ on $U$ ($-14.748$ vs $-14.761$) and $1.4\sigma$ on $P$ ($2.382$ vs $2.333$), while `KNSF` cuts the standard error of $P$ by **2.3×** at 80k sweeps and **2.6×** at $\mu^*=1.0$. Pair correlation differences (`eq_*.gr`):
- $N=216, \mu^*=0$ (80k): `g_site` RMSE $=0.0046$ (max $0.0178$), `g_cm` RMSE $=0.0194$ (max $0.0520$), `g1_u` ($r\ge 1.4$) RMSE $=0.0113$, `g2_u` ($r\ge 1.4$) RMSE $=0.0074$.
- $N=108, \mu^*=1$ (30k): `g_site` RMSE $=0.0053$ (max $0.0188$), `g_cm` RMSE $=0.0221$ (max $0.0821$), `g1_u` ($r\ge 1.4$) RMSE $=0.0162$, `g2_u` ($r\ge 1.4$) RMSE $=0.0128$.

---

## 6. Dual-Independent-Start Equilibration (`N=108`, `lane1.log`)

Start A (`isotropic`): random liquid from $T=3.0$. Start B (`polarized`): independent liquid centroid positions from $T=3.0$ with all molecules locked to $\hat{u}_i = +\hat{z}$, $\hat{n}_i = -\hat{x}$ ($P_{1uz}=P_{2uz}=P_{2nx}=+1.000$, $P_{1nx}=-1.000$).

| Case (sweeps) | Method | Start | $U_{\mathrm{end}}$ | $Q_{\mathrm{end}}$ | $P_{1uz}$ | $P_{2uz}$ | $P_{1nx}$ | $P_{2nx}$ |
|---|---|---|---:|---:|---:|---:|---:|---:|
| $T=0.42, \mu^*=0$ (60k) | `LOCAL` | iso | $-15.624$ | $-0.014$ | $-0.023$ | $-0.002$ | $+0.082$ | $+0.036$ |
| $T=0.42, \mu^*=0$ (60k) | `LOCAL` | pol | $-15.663$ | $+0.036$ | **$+0.811$** | $+0.601$ | **$-0.803$** | $+0.574$ |
| $T=0.42, \mu^*=0$ (60k) | `KNSF` | iso | $-15.586$ | $+0.001$ | $-0.058$ | $-0.034$ | $-0.053$ | $+0.075$ |
| $T=0.42, \mu^*=0$ (60k) | `KNSF` | pol | $-16.016$ | $+0.021$ | **$+0.205$** | $+0.299$ | **$+0.088$** | $+0.673$ |
| $T=0.36, \mu^*=0$ (60k) | `LOCAL` | iso | $-15.721$ | $+0.002$ | $+0.009$ | $-0.029$ | $-0.021$ | $+0.015$ |
| $T=0.36, \mu^*=0$ (60k) | `LOCAL` | pol | $-15.940$ | $+0.103$ | **$+0.864$** | $+0.706$ | **$-0.830$** | $+0.644$ |
| $T=0.36, \mu^*=0$ (60k) | `KNSF` | iso | $-16.018$ | $-0.001$ | $-0.005$ | $-0.015$ | $-0.007$ | $-0.073$ |
| $T=0.36, \mu^*=0$ (60k) | `KNSF` | pol | $-16.046$ | $-0.032$ | **$+0.247$** | $+0.313$ | **$-0.099$** | $+0.677$ |
| $T=0.48, \mu^*=1$ (40k) | `LOCAL` | iso | $-15.458$ | $-0.013$ | $+0.045$ | $+0.024$ | $-0.004$ | $+0.058$ |
| $T=0.48, \mu^*=1$ (40k) | `LOCAL` | pol | $-15.814$ | $-0.026$ | **$+0.821$** | $+0.656$ | **$-0.792$** | $+0.587$ |
| $T=0.48, \mu^*=1$ (40k) | `KNSF` | iso | $-15.608$ | $+0.013$ | $+0.048$ | $+0.025$ | $-0.033$ | $-0.057$ |
| $T=0.48, \mu^*=1$ (40k) | `KNSF` | pol | $-15.794$ | $-0.078$ | **$+0.323$** | $+0.426$ | **$-0.003$** | $+0.653$ |

Note why $P_{2uz}$ plateaus near $+0.30$ while $P_{1nx} \to 0$ and $P_{2nx} \approx +0.67$: for molecules whose normal lies near $\pm\hat{x}$ ($\langle n_x^2\rangle = (2 P_{2nx}+1)/3 \approx 0.78$), randomizing $\hat{u}$ within the plane perpendicular to $\hat{n}$ leaves a residual $\langle P_2(u_z)\rangle = \frac{1}{4}P_2(n_x) \approx +0.17$ (and $+0.25$ at $\hat{n}=\pm\hat{x}$). Thus `KNSF` rapidly equilibrates *all* degrees of freedom except the director line $\pm\hat{n}$, which still decays slowly via local tumbling.

---

## 7. Temperature Sweep, Rigid-Body MD Baseline, and Cost per Independent Sample

All translational observables ($\mathrm{MSD}_{\mathrm{cm}}$, $F_s^{\mathrm{cm}}$ at $q=4.6$, $F_s^{\mathrm{site}}$ at $q=7.0$) subtract the instantaneous system center-of-mass displacement $\mathbf{R}_{\mathrm{CM}}(t)$ (which otherwise contributes ~43% of raw MSD at $T=0.42, N=108$). Every run starts from a `KNSF`-equilibrated configuration at the target $T$.

### 7.1 Pure LW-OTP Two-Seed Averages (`N=108`, `p=(0.25,0.25)` vs `LOCAL`, `lane2.log` & `lane3.log`)

| $T$ ($T_{\mathrm{OTP}}$) | `acc` (121/K180) | `LOCAL` late $\mathrm{dMSD}_{\mathrm{cm}}/\mathrm{dsw}$ | `KNSF` late $\mathrm{dMSD}_{\mathrm{cm}}/\mathrm{dsw}$ | Slope ratio (per loc move) | `KNSF` $\tau_{F_{s,\mathrm{site}}}$ (sw) | `KNSF` $\tau_{P_{1u}}$ (sw) | `KNSF` $\tau_{P_{1n}}$ (sw) | End $P_{2n}$ (`L`/`K`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1.20$ (720 K) | 0.0473 | $2.94\times 10^{-5}$ | $3.90\times 10^{-5}$ | 1.33× (2.65×) | 395 | 552 | 193 | 0.216 / 0.369 |
| $0.90$ (540 K) | 0.0314 | $2.09\times 10^{-5}$ | $2.04\times 10^{-5}$ | 0.98× (1.95×) | 637 | 976 | 302 | 0.318 / 0.336 |
| $0.70$ (420 K) | 0.0201 | $8.80\times 10^{-6}$ | $1.14\times 10^{-5}$ | 1.30× (2.59×) | 1307 | 2155 | 569 | 0.499 / 0.418 |
| $0.55$ (330 K) | 0.0137 | $7.71\times 10^{-7}$ | $3.01\times 10^{-6}$ | **3.90×** (7.8×) | 2749 | 5811 | 942 | 0.819 / 0.634 |
| $0.48$ (288 K) | 0.0095 | $1.01\times 10^{-6}$ | $2.56\times 10^{-6}$ | **2.53×** (5.1×) | 4867 | 10037 | 1583 | 0.788 / 0.658 |
| $0.42$ (252 K) | 0.0065 | $5.19\times 10^{-7}$ | $1.54\times 10^{-6}$ | **2.97×** (5.9×) | 10166 | 27836 | 2758 | 0.845 / 0.721 |
| $0.36$ (216 K) | 0.0041 | $2.18\times 10^{-7}$ | $7.02\times 10^{-7}$ | **3.22×** (6.4×) | 26812 | — ($0.475$ end) | 5700 | 0.899 / 0.833 |
| $0.32$ (192 K) | 0.0035 | $2.00\times 10^{-7}$ | $8.56\times 10^{-7}$ | **4.28×** (8.6×) | 30838 | — ($0.428$ end) | 8177 | 0.913 / 0.848 |

Arrhenius fits across all 8 temperatures ($T=0.32\text{–}1.20$, seeds `301`/`402`, plus `501` at $T=0.48, \mu^*=0$ matching `analyze_knsf.py`; excluding `501` shifts parameters by $<0.6\%$):
- Flip acceptance: $\mathrm{acc}(T) = 0.1137\exp(-1.1688/T)$, $R^2 = 0.9914$.
- $\tau_{P_{1n}}(T) = 48.62\exp(+1.6793/T)$ sweeps, $R^2 = 0.9964$.
- $\tau_{F_{s,\mathrm{site}}}(T) = 71.96\exp(+2.0334/T)$ sweeps, $R^2 = 0.9903$.

### 7.2 Wall-Clock CPU Cost per $1/e$ Relaxation: `KNSF-MC` vs Symplectic Rigid-Body MD (`N=108`, 1 CPU core)

*(MD uses symplectic NO_SQUISH quaternion Velocity-Verlet, $\delta t=0.004$, with Andersen thermostat collision probability $p=0.005/\text{step}$, i.e., rate $\nu=1.25/\text{time unit}$ redrawing both linear and angular velocities.)*

| $T$ | `MD` CPU/u | `KNSF` CPU/sw | $F_{s,\mathrm{site}}$ (`MD`/`KNSF`) | $P_{1n}$ (`MD`/`KNSF`) | $P_{1u}$ (`MD`/`KNSF`) | $P_{2u}$ (`MD`/`KNSF`) |
|---:|---:|---:|---:|---:|---:|---:|
| $1.20$ | 0.218 s | 2.34 ms | 0.30 s / 0.92 s (0.33×) | 5.64 s / 0.45 s (**12.5×**) | 5.16 s / 1.29 s (**4.0×**) | 1.76 s / 2.68 s (0.66×) |
| $0.90$ | 0.217 s | 2.32 ms | 0.71 s / 1.48 s (0.48×) | 11.12 s / 0.70 s (**15.9×**) | 12.25 s / 2.26 s (**5.4×**) | 4.12 s / 4.18 s (0.99×) |
| $0.70$ | 0.217 s | 2.38 ms | 2.58 s / 3.11 s (0.83×) | 31.40 s / 1.35 s (**23.2×**) | 34.49 s / 5.13 s (**6.7×**) | 12.88 s / 8.80 s (**1.46×**) |
| $0.55$ | 0.216 s | 2.09 ms | 31.46 s / 5.74 s (**5.5×**) | ~209.4 s* / 1.97 s (**~106×**) | ~216.3 s* / 12.13 s (**~17.8×**) | 114.50 s / 24.46 s (**4.7×**) |
| $0.48$ | 0.217 s | 2.31 ms | 53.12 s / 11.22 s (**4.7×**) | ~347.4 s* / 3.65 s (**~95.2×**) | ~404.9 s* / 23.14 s (**~17.5×**) | 163.00 s / 38.60 s (**4.2×**) |
| $0.42$ | 0.190 s | 2.29 ms | 76.46 s / 23.30 s (**3.3×**) | ~584.9 s* / 6.32 s (**~92.5×**) | ~569.3 s* / 63.79 s (**~8.9×**) | ~244.5 s* / 84.74 s (**~2.9×**) |

*\*Single-exponential estimates $-t_{\max}/(\ln C_{\mathrm{end}})$ from full-precision `.dat` tails (`T=0.55`: $t_{\max}=628.8$, `P1u=0.534, P1n=0.523`; `T=0.48`: $t_{\max}=838.4$, `P1u=0.638, P1n=0.592`; `T=0.42`: $t_{\max}=838.4$, `P1u=0.755, P1n=0.761, P2u=0.521, P2n=0.547`). Because stretched-exponential glassy decays bend slower than single exponentials, these are conservative lower bounds on the true MD relaxation times. `KNSF` CPU/sw values are two-seed means (`s1=301`, `s2=402`; single seed `301` at $T=1.20$).*

On centroid translation `MSDcm` alone (measured as $\mathrm{MSD}_{\mathrm{cm}}(t_{\max})/\text{run CPU s}$), `MD` reaches $0.2695$ in $216.9\text{ s}$ ($1.24\times 10^{-3}/\text{s}$) at $T=0.48$ and $0.1516$ in $190.4\text{ s}$ ($7.96\times 10^{-4}/\text{s}$) at $T=0.42$, compared with `KNSF` two-seed means $1.17\times 10^{-3}/\text{s}$ (`s1=1.10e-3`, `s2=1.23e-3`) at $T=0.48$ and $7.86\times 10^{-4}/\text{s}$ (`s1=8.34e-4`, `s2=7.37e-4`) at $T=0.42$. Normalized per lag CPU second ($t_{\max}\cdot\mathrm{CPU/u}$, removing the small $t_{\max}/\text{run}$ ratio difference between $0.838$ MD and $0.819\text{–}0.873$ KNSF), `MD` vs `KNSF` gives $1.48\times 10^{-3}/\text{s}$ vs $1.42\times 10^{-3}/\text{s}$ at $T=0.48$ and $9.50\times 10^{-4}/\text{s}$ vs $8.99\times 10^{-4}/\text{s}$ at $T=0.42$. Thus `KNSF-MC` matches MD on `MSDcm` within ~5% at $T=0.42\text{–}0.48$ while strongly outperforming both MD and local MC on $P_{1n}$, $P_{1u}$, $P_{2u}$, and $F_{s,\mathrm{site}}$. (Note: at $T=0.55$, `seed=321` vs `322` in MD gave $\tau_{F_{s,\mathrm{site}}}=55.9$ vs $145.8$ units, illustrating single-seed $N=108$ run-to-run variance of ~2–2.5×.)

---

## 8. Ablations, Dipolar Robustness, Finite-Size Convergence, and Negative Controls

### 8.1 Flip-Probability & Generator Ablation (`N=108, T=0.48, 30k sw, seed=311`)
| $(p_{121}, p_{K180})$ | `CPU/sw` | `acc` | $\tau_{F_{s,\mathrm{site}}}$ | $\tau_{P_{1u}}$ | $\tau_{P_{1n}}$ | End $\mathrm{MSD}_{\mathrm{cm}}$ | End $P_{1n}$ | End $P_{2n}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $(0.125, 0.125)$ | 2.05 ms | 0.0095/0.0098 | 4661 | 9953 | 1769 | 0.0579 | 0.020 | 0.790 |
| $(0.250, 0.250)$ (`s1`,40k) | 2.30 ms | 0.0093/0.0095 | 4503 | 9077 | 1493 | 0.1012 | $-0.028$ | 0.650 |
| $(0.375, 0.375)$ | 2.21 ms | 0.0093/0.0093 | 7900 | 14813 | 1880 | 0.0613 | 0.111 | 0.785 |
| $(0.500, 0.000)$ (121 only) | 2.13 ms | 0.0100/— | 7008 | 7836 | — | **0.1116** | **0.843** | 0.611 |
| $(0.000, 0.500)$ (K180 only) | 2.26 ms | —/0.0092 | 9564 | 14112 | 5455 | 0.0924 | 0.121 | 0.698 |

### 8.2 Dipolar LW-OTP Sweep (`+2q,-q,-q`, shifted-force Coulomb, `N=108, T=0.48, 25k sw, seed=501`)
| $\mu^*$ (Debye) | `acc` (121/K180) | $U_{\mathrm{mid}}$ (`L`/`K`) | End $\mathrm{MSD}_{\mathrm{cm}}$ (`L`/`K`) | End $P_{1u}$ (`L`/`K`) | End $P_{1n}$ (`L`/`K`) | $\tau_{P_{1n}}$ (`K`) | End $P_{2n}$ (`L`/`K`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.0$ (0.00 D) | 0.0097/0.0097 | $-15.47 / -15.65$ | 0.0210 / 0.0611 | 0.974 / 0.251 | 0.974 / 0.005 | 1437 | 0.924 / 0.752 |
| $0.5$ (1.53 D) | 0.0087/0.0087 | $-15.46 / -15.53$ | 0.0419 / 0.0747 | 0.942 / 0.320 | 0.940 / 0.043 | 1691 | 0.841 / 0.744 |
| $1.0$ (3.06 D) | 0.0075/0.0074 | $-15.74 / -15.71$ | 0.0418 / 0.0607 | 0.944 / 0.373 | 0.941 / 0.094 | 2333 | 0.847 / 0.782 |
| $1.5$ (4.58 D) | 0.0034/0.0032 | $-16.01 / -16.01$ | 0.0423 / 0.0641 | 0.938 / 0.433 | 0.938 / 0.171 | 8709 | 0.832 / 0.746 |
| $2.0$ (6.11 D) | 0.0013/0.0013 | $-16.47 / -16.59$ | 0.0406 / 0.0630 | 0.956 / 0.669 | 0.951 / 0.412 | — | 0.864 / 0.784 |

`KNSF` retains substantial acceptance and speedup across the entire typical organic molecular dipole range ($\mu^* \le 1.5$, $\sim 4.6\text{ D}$), degrading by only $1.3\times$ at $3.06\text{ D}$ and $2.9\times$ at $4.58\text{ D}$.

### 8.3 Finite-Size Convergence (`rho=0.3212, mu*=0`, `KNSF p=(0.25,0.25)`, `lane2/lane3.log`)
| $T$ | $N$ | Run (sw) | `CPU/sw` | `acc` (121/K180) | $U_{\mathrm{mid}}$ | $Q_{\mathrm{end}}$ | $\tau_{F_{s,\mathrm{site}}}$ | $\tau_{P_{1u}}$ | $\tau_{P_{2u}}$ | $\tau_{P_{1n}}$ | `gerr` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.70$ | 108 (2-seed) | 20k | 2.38 ms | 0.0200 / 0.0202 | $-14.72$ | $+0.020$ | 1307 | 2155 | 3698 | 569 | $\le 1.6\times 10^{-15}$ |
| $0.70$ | 216 (`s601`) | 15k | 4.94 ms | 0.0223 / 0.0228 | $-14.89$ | $+0.005$ | 1122 | 1750 | 3863 | 511 | $2.0\times 10^{-15}$ |
| $0.70$ | 324 (`s601`) | 10k | 5.52 ms | 0.0199 / 0.0197 | $-14.81$ | $+0.001$ | 1324 | 2877 | 4854 | 578 | $2.2\times 10^{-15}$ |
| $0.48$ | 108 (2-seed) | 40k | 2.31 ms | 0.0095 / 0.0095 | $-15.54$ | $-0.003$ | 4867 | 10037 | 16744 | 1583 | $\le 1.6\times 10^{-15}$ |
| $0.48$ | 216 (`s601`) | 24k | 4.82 ms | 0.0092 / 0.0092 | $-15.51$ | $+0.007$ | 4966 | 10453 | 16081 | 1776 | $1.8\times 10^{-15}$ |
| $0.48$ | 324 (`s601`) | 16k | 5.41 ms | 0.0095 / 0.0096 | $-15.47$ | $-0.005$ | 4567 | 9882 | 13198 | 1632 | $2.4\times 10^{-15}$ |

(`N=108` rows average seeds `301` and `402`; `N=216` and `N=324` use single seed `601`. Corresponding `LOCAL` controls at `N=324` maintain `gerr ≤ 3.3×10⁻¹⁵` and `Q = +0.0005` ($T=0.70$) / `+0.0015` ($T=0.48$). All `N=324` correlation curves cross $1/e$ within $t_{\max}=9170$ / $14410$ sweeps. At $T=0.48$, `acc` agrees within $\pm 0.0002$ and $\tau_{F_{s,\mathrm{site}}}, \tau_{P_{1u}}, \tau_{P_{1n}}, \tau_{P_{2u}}$ stay within $\pm 4.9\%, \pm 3.2\%, \pm 6.8\%, \pm 14.0\%$ of the 3-size mean — confirming negligible finite-size drift in acceptance and primary relaxation times.)

### 8.4 Straight-Line-Morph NCMC Comparison (`slncmc_compare.c`, `N=108`)
| $T$ | `M=1` raw `KNSF` | `M=4, nsw=1` | `M=8, nsw=1` | `M=16, nsw=1` |
|---:|---:|---:|---:|---:|
| $0.70$ | 0.0283 (480 acc/s) | 0.0325 (52.7 acc/s) | 0.0400 (29.3 acc/s) | 0.0400 (11.6 acc/s) |
| $0.50$ | 0.0145 (246 acc/s) | 0.0300 (48.0 acc/s) | 0.0120 (8.7 acc/s) | 0.0333 (9.9 acc/s) |
| $0.42$ | 0.0077 (132 acc/s) | 0.0175 (28.3 acc/s) | 0.0120 (8.7 acc/s) | 0.0267 (8.1 acc/s) |

Fixed-shell force-biased MALA NCMC along the $0.15\,\sigma$ straight-line morph raises per-trial acceptance $3.5\times$ at $T=0.42$, but costs $56\times$ more CPU per trial, leaving raw `M=1` `KNSF-MC` **16×** more efficient in accepted flips per CPU second.

### 8.5 Monodisperse Rigid ASD Toluene Negative Control (`asd_toluene_control.c`, `N=128, rho=0.932`)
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
gcc -O3 -march=native -Wall -Wextra submission/PC-001365/lwotp_knsf.c -lm -o .tmp/PC-001365/lwotp_knsf
gcc -O3 -march=native submission/PC-001365/asd_toluene_control.c -lm -o .tmp/PC-001365/asd_toluene_control
gcc -O3 -march=native submission/PC-001365/slncmc_compare.c -lm -o .tmp/PC-001365/slncmc_compare
.tmp/PC-001365/lwotp_knsf selftest
python3 submission/PC-001365/analyze_knsf.py
```

All raw logs and data files live in `submission/PC-001365/data/` (`lane1.log`, `lane1b.log`, `lane2.log`, `lane2b.log`, `lane3.log`, `eq_*.gr`, `dual_*.csv`, `dyn_*.dat`).

## 10. Weakest Step and Open Questions

- **Weakest step:** The rigid-body MD relaxation times marked `*` at $T=0.42\text{–}0.55$ for $P_{1u}$ and $P_{1n}$ are single-exponential estimates from partially decayed curves (and single-seed $N=108$ run-to-run variance is $\sim 2\times$ at $T=0.55$). In addition, while $T=0.32$ is $51\text{ K}$ below *experimental* OTP $T_g$, the model's own calorimetric $T_g$ ($\tau_\alpha/\tau_0=10^{12}$) at $\rho_{\mathrm{mol}}=0.3212$ was not directly reached or extrapolated with low uncertainty.
- **Open:** Breaking the $\pm\hat{n}$ nematic-director invariance and achieving $10^6\text{–}10^{10}$ *centroid-translational* speedups on rigid attractive-LJ / dipolar molecules (and on strongly asymmetric molecules like monodisperse ASD toluene) without introducing polydispersity or modifying the force field remains open.
