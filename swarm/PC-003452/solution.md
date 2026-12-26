# When does intermediate hydrogen binding reduce local damage in a ferritic slab? (PC-003452)

**Partial answer.** In the one-dimensional slab below, the best binding energy found for benign traps is about 43 kJ/mol at an exposure of $20.5 L^2/D_L$. At $10 L^2/D_L$ an intermediate energy is favored for a limited range of direct damage from trapped hydrogen. During degassing, intermediate binding can instead leave the most lattice hydrogen. The measure is modeled local fracture-energy loss. An optimum for measured fracture resistance or ductility in a specific steel remains to be established.

## 1. What was known and what is compared here

### 1.1 Diffusivity and crack growth in the prior work

[Díaz, Alegre, Cuesta and Martínez-Pañeda, *A COMSOL framework for predicting hydrogen embrittlement — Part II*, arXiv:2503.01765, §4.2.3](https://arxiv.org/html/2503.01765v1#S4.SS2.SSS3) already show both an **intermediate minimum in effective diffusivity** and a **binding-energy comparison for coupled crack growth**.

* In Eq. (49) and Fig. 19, stronger binding initially increases the diffusion delay. Beyond the minimum of $D_{\rm eff}$, the traps approach saturation. They then take up less extra hydrogen for a small increase in lattice concentration, so the delay decreases. Lower lattice occupancy moves the minimum to higher binding energy.
* In Fig. 21 they simulate crack-growth resistance curves with plasticity, hydrogen transport and phase-field fracture. Among **30, 35 and 40 kJ/mol**, **35 kJ/mol** gives the best resistance with pre-charging ($C_L^0=C_{\rm env}=0.1$ wt ppm), while **40 kJ/mol** does so without pre-charging ($C_L^0=0$, same environment). The second choice is the highest energy tested. Neither ranking locates a continuous fracture optimum. The paper also considers strain-dependent dislocation trap densities (Eqs. 30–32 and §4.2.3).

### 1.2 The same equilibrium optimum

Use attractive $E_b\geq0$, $K=K_T=\exp(E_b/RT)$, $r=N_T/N_L>0$ and fixed lattice occupancy $\theta=C_L/N_L$. Part II uses $C_L^0$ for this reference concentration. At equilibrium $\theta_T=K\theta/[1+(K-1)\theta]$, so Eq. (49) and its derivative are

$$
B(K)\equiv\frac{D_L}{D_{\rm eff}}=1+\frac{dC_T^{\rm eq}}{dC_L}
=1+\frac{rK}{(1-\theta+K\theta)^2},\qquad
B'(K)=r\frac{1-\theta-K\theta}{(1-\theta+K\theta)^3}.
$$

For $0<\theta<1/2$ the derivative changes from positive to negative once on $K\geq1$. Thus $D_{\rm eff}$ is smallest when $K=(1-\theta)/\theta$, equivalently $\theta_T=1/2$. This is **exactly** the energy called $E_b^{\rm buf}$ here,

$$
E_b^{\rm buf}=RT\ln\!\frac{1-\theta}{\theta}
=RT\ln\!\frac{N_L-C_L}{C_L},\qquad
B_{\max}=1+\frac{r}{4\theta(1-\theta)}.
$$

This formula is a consequence of Díaz et al.'s Eq. (49). Density scales the peak height at fixed occupancy. The location depends on occupancy and temperature. At exactly $\theta=0$, $B=1+rK$ for finite $K$. The initially empty specimen subsequently develops a range of nonzero occupancies, so substituting zero in a fixed-concentration formula cannot determine its crack-growth ranking.

At **our temperature of 300 K**, the following comparison uses the paper's stated pre-charge occupancy and our slab's steady occupancy. The last three columns give $(B-1)/(B_{\max}-1)=4\theta_T(1-\theta_T)$, the fraction of the maximum **excess** diffusion delay. The normalization cancels $N_T/N_L$. This matters for comparison because the [text accompanying Fig. 21 and the figure itself](https://mechmat.web.ox.ac.uk/sites/default/files/mechmat/documents/media/2025_diaz_efmv2.pdf#page=24) give different ratios ($10^{-3}$ in the text and $10^{-2}$ in the figure and caption). We need neither value to locate the minimum of Eq. (49).

| Reference | $\theta$ | $E_b^{\rm buf}$ (kJ/mol) | 30 kJ/mol | 35 kJ/mol | 40 kJ/mol |
|---|---:|---:|---:|---:|---:|
| Part II, 0.1 wt ppm | $9.22\times10^{-7}$ | 34.6631 | 0.4630 | 0.9955 | 0.3769 |
| Slab, $C_L=C_{\rm env}$ | $3.14421\times10^{-7}$ | 37.3466 | 0.1899 | 0.8077 | 0.7630 |

At the first occupancy the fraction of traps occupied at equilibrium rises from 0.534 at 35 to 0.895 at 40 kJ/mol, even as the extra delay falls. The value **34.7 kJ/mol** is consistent with the pre-charged ranking. The shift by **2.68 kJ/mol** in our equilibrium reference comes from the different occupancy. [The comparison script](compare_eq49.py) also numerically maximizes the excess term in Eq. (49) independently of the stationary-point formula. The energies agree within $10^{-5}$ kJ/mol ([data](data/eq49_comparison.json)). The table evaluates Eq. (49) alone. The crack-growth rankings come from Fig. 21.

### 1.3 Scope of the contribution

The additional question is **when the local damage measure in a finite slab favors intermediate binding**. We track the onset relative to arrival of a deep-trap front at the sealed wall, vary the direct contribution $w_T C_T$ of trapped hydrogen, and compare charging of an empty slab with release from an equilibrated slab. These are conditional numerical comparisons. Part II already models moving cracks and uses $C_L$ to set interfacial coverage for degradation (§2.3). In this slab we resolve finite exchange rates and give $C_T$ a separate, adjustable weight in a prescribed geometry. We do not claim priority for a diffusivity minimum, a pre-charge effect, or coupling trapping to crack propagation.

## 2. Model and damage measure

### 2.1 Transport and protocols

Let $C_L$ and $C_{T,j}=N_{T,j}(x)\theta_{T,j}$ be concentrations of lattice and trapped H atoms. The site densities are static. With $\theta_L=C_L/N_L$ and prescribed hydrostatic potential $\phi=\bar V_H\sigma_h/(RT)$, the McNabb–Foster model is

$$
\partial_t\left(C_L+\sum_j C_{T,j}\right)
=\partial_x\!\left[D_L(\partial_x C_L-C_L\partial_x\phi)\right],
$$

$$
\partial_t\theta_{T,j}=\kappa_j\theta_L(1-\theta_{T,j})
-\lambda_j(1-\theta_L)\theta_{T,j},\quad
\kappa_j=\kappa_{0,j}e^{-(E_{t,0}+\alpha_t E_{b,j})/(RT)},\quad
\lambda_j=\kappa_j e^{-E_{b,j}/(RT)}.
$$

The flux uses the dilute lattice approximation. The exchange law retains the lattice vacancy factor. With $R=8.314462618$ J/(mol K), energies in exponents are in J/mol. The release time at low $\theta_L$ is $1/\lambda_j$. At fixed lattice occupancy the time constant of the occupancy equation is $[\kappa_j\theta_L+\lambda_j(1-\theta_L)]^{-1}$.

The principal calculations use one uniform family, zero stress, $T=300$ K, a thickness $L=1$ mm and $D_L=1.27\times10^{-8}$ m²/s, giving $\tau_D=L^2/D_L=78.74$ s. Take $N_L=8.46\times10^{28}$, $C_{\rm env}=2.66\times10^{22}$ and $N_T=10^{24}$ in m$^{-3}$, so $N_T/C_{\rm env}=37.59$. The temperature, lattice parameters and charging concentration follow the Dadfarnia benchmark in [Díaz et al., Part I, Table 3](https://arxiv.org/html/2503.01736v1#S4.SS2). The chosen single-family trap density, geometry and rate law are model choices. We keep the sites even at zero binding, where $\theta_T^{\rm eq}=\theta_L$. In the baseline $\kappa_0=10^{12}$ s$^{-1}$, $E_{t,0}=4.5$ kJ/mol and $\alpha_t=0$, so changing binding changes release at fixed capture rate.

| Protocol | Initial state | Entry at $x=0$ | Observation |
|---|---|---|---|
| Open charging | Lattice and traps empty | Maintain $C_L=C_{\rm env}e^{\phi(0)}$ | $x_p=L/2$ unless specified |
| Degassing | Equilibrium at uniform $C_L=C_{\rm env}$ for each $E_b$ | Switch to $C_L=0$ | Last cell next to $x=L$ in Experiment 3, midpoint in the matched check |
| Closed equilibrium | Fix total inventory, uniform stress and trap densities | Zero flux | Uniform equilibrium |

The back face $x=L$ is sealed throughout. The degassing runs fix initial **lattice** concentration, so initial **total** hydrogen varies with binding. A sealed specimen at fixed inventory differs both from these runs and from Part II's pre-charged specimen exposed to the environment.

### 2.2 What is minimized

At the prescribed observation time and point define $C_{\rm dmg}=C_L+w_TC_T$, with dimensionless $w_T\geq0$. For benign traps ($w_T=0$) use the Langmuir–McLean form of fractional fracture-energy loss in [Part II, Eqs. (34)–(36)](https://arxiv.org/html/2503.01765v1#S2.SS3),

$$
\mathcal L=1-G_c/G_c^0
=\chi\frac{c}{c+e^{-\Delta g_b^0/(RT)}},\quad
c=\beta C_L/N_L,\quad \chi=0.89,\quad
\Delta g_b^0=30\ \mathrm{kJ/mol}.
$$

We use $\beta=6$ as an illustrative conversion from lattice occupancy to impurity fraction. Treat the loss magnitudes as model values sensitive to the site convention. For $w_T>0$, replacing $C_L$ by $C_{\rm dmg}$ is our phenomenological extension. The map is strictly increasing for positive $\chi,\beta$, so minimizing $C_{\rm dmg}$ gives the same energy at fixed time. We report $C_{\rm dmg}/C_{\rm env}$ directly. A separate metric is the first time $t_f$ at which this ratio reaches a specified threshold $f_{\rm th}$. Prescribing an exposure time or threshold does not specify a mechanical crack-growth history.

## 3. Analytical limits and what they imply

### 3.1 Open equilibrium and relaxation

At steady state the flux is spatially constant and vanishes at the sealed face. Integrating $\partial_x(C_L e^{-\phi})=0$ gives $C_L^{\rm ss}=C_{\rm env}e^{\phi(x)}$. This is independent of binding. Where $N_T(x_p)>0$ and $0<C_L^{\rm ss}<N_L$, the equilibrium trap concentration strictly increases with $E_b$ for finite positive exchange rates. Hence the steady damage measure is flat for $w_T=0$ and minimized at zero binding for $w_T>0$. Where there are no traps at the observation point the local trap term vanishes. A uniform, already equilibrated stress-free slab held at the same surface concentration would simply stay uniform. Part II's loaded crack tip creates a redistribution problem absent from that limit.

For spatially uniform conditions and local equilibrium (Oriani), linearizing conservation about $C_L^{\rm ss}$ gives $B\,\partial_t\delta C_L=D_L\partial_{xx}\delta C_L$, with **the same $B$ as in §1** evaluated at $C_L^{\rm ss}$. The perturbation vanishes at $0$ and has zero derivative at $L$. The slowest mode is proportional to $\sin(\pi x/(2L))$, so

$$
\tau_{\rm tail}=\frac{4L^2}{\pi^2 D_{\rm eff}}=\frac{4\tau_D}{\pi^2}B.
$$

Its maximum for our slab is 331.84 s ($10.3985$ times the bare value) at 37.3466 kJ/mol. This identifies a small-perturbation decay time. The amplitude of a transient, the filling of initially empty traps and finite exchange rates also affect the concentration at a specified time. This calculation does not establish an onset time or monotone convergence of finite-time minimizers.

### 3.2 A time scale for comparison with the deep-trap limit

For instantaneous irreversible capture with initially empty traps, the semi-infinite sharp-front (Stefan) solution until first contact with the back wall is
$$
\frac{C_L}{C_{\rm env}}=1-\frac{\operatorname{erf}(x/(2\sqrt{D_L t}))}{\operatorname{erf}\xi}
\quad (x<x_f),\qquad x_f=2\xi\sqrt{D_Lt},
$$
with $C_L=0$ ahead of the front. Balancing the incoming lattice flux at $x_f$ with $N_T\dot x_f$ gives $\sqrt\pi\,\xi e^{\xi^2}\operatorname{erf}\xi=C_{\rm env}/N_T$. For this capacity ratio $\xi=0.1148195$. The front passes the midpoint at $4.74\tau_D$ and reaches the wall at $\tau_D/(4\xi^2)=18.96\tau_D$. The large-capacity approximation gives $N_T\tau_D/(2C_{\rm env})=18.80\tau_D$.

After wall arrival in that idealization, the filled traps cannot take up more hydrogen. The remaining lattice deficit then relaxes by ordinary diffusion. Reversible traps can still have appreciable incremental capacity. This suggests comparing the two responses near and after wall arrival. We use the Stefan time as a reference. The finite-rate damage curves must be compared separately.

### 3.3 Closed equilibrium at fixed inventory

For one uniform trap family with $0<C_{\rm tot}<N_L$, $N_T>0$, let $u=C_L$ and $q(u,K)=N_TKu/[N_L+(K-1)u]$. Conservation gives $u+q=C_{\rm tot}$. Both partial derivatives of $q$ are positive on the physical interior. Hence $du/dK=-q_K/(1+q_u)<0$. In particular,

$$
C_{\rm dmg}=w_TC_{\rm tot}+(1-w_T)u.
$$

For $w_T<1$ it decreases toward the deep-binding limit, for $w_T=1$ all energies tie, and for $w_T>1$ the best choice is $E_b=0$. **There is no strict interior minimum under these hypotheses.** This fixed-inventory result does not constrain the pre-charged, mechanically loaded R-curves of Part II. [The proof and extensions](proof.md) give the endpoint conditions and the two-trap and competing-threshold variants used in Experiment 5.

### 3.4 Release and capture scales

The comparison $\lambda t=1$ at fixed capture rate gives $E_{b,\rm kin}=RT\ln(\kappa t)$. For $\alpha_t>0$, equating $\kappa\theta_{\rm env}t$ to one gives $E_{b,\rm cap}=(RT/\alpha_t)\ln[\kappa_0 e^{-E_{t,0}/(RT)}\theta_{\rm env}t]$, where $\theta_{\rm env}=C_{\rm env}/N_L$. These are rate estimates. Local occupancy and its history enter the actual exchange law in §2. We use both estimates only as guides to the scales of release and capture.

## 4. Computation and checks

### 4.1 Numerical method

[The solver](mf_solver.py) uses cell-centered finite volumes with Scharfetter–Gummel fluxes for drift. Each implicit stage eliminates the trap occupancies locally at a trial $C_L$ and solves the remaining tridiagonal Newton system. Time integration uses TR-BDF2, with backward Euler substeps on stage failure or a bounds violation. Time meshes combine geometric early steps and a uniform portion. We interpolate between the two central cells at $L/2$ and approximate the back face with the last cell. Reported energies are the best of the stated samples. A value at the high end of a sweep does not establish a minimum at infinite binding.

### 4.2 Numerical checks

[Verification output](data/verification_tables.json) distinguishes limiting-solution tests from comparisons at fixed spatial discretization. Concentration differences below are scaled by $C_{\rm env}$ unless indicated otherwise.

| Check in `run_verification.py` | Result |
|---|---|
| 1. Trap-free slab against a Fourier series, 200 cells | Maximum error $6.83\times10^{-6}$ |
| 2. Nearly dilute trapping at 20 kJ/mol against a constant-$D_{\rm eff}$ approximation | Maximum difference $1.83\times10^{-5}$ |
| 3. Deep trapping at 100 kJ/mol against the Stefan profile before wall arrival | For a 2 mm domain at $2\tau_D$ (using the 1 mm time unit), front at 0.3225 versus 0.3248 mm, about 0.70% difference. Mean absolute profile difference $3.92\times10^{-4}$ |
| 4. Six fitted late decay times against §3.1 for fast exchange | Largest relative difference $1.66\times10^{-3}$, with 332.39 versus 331.84 s at 37.35 kJ/mol |
| 5. Sealed slab with prescribed stress | Two-family relative mass drift below $3\times10^{-13}$. Separate one-family steady test gives relative spread in $C_Le^{-\phi}$ below $10^{-12}$ |
| 6. Open slab with stress | Maximum pointwise relative error below $10^{-12}$ against §3.1 |
| 7. Coupled $2N$-variable SciPy Radau integration, same spatial operator and $N=80$ | Largest lattice difference $8.30\times10^{-5}$ over three energy/time pairs |
| 8. Closed competing thresholds | Formula and independent bounded scalar minimization give 25.9331 kJ/mol |

[Mesh, time and tolerance tables](data/convergence_tables.json) include the following mid-plane ratios at 400 nominal time steps.

| Cells | 46 kJ/mol, $20\tau_D$ | 100 kJ/mol, $20\tau_D$ | 100 kJ/mol, $5\tau_D$ |
|---:|---:|---:|---:|
| 60 | 0.876395 | 0.955503 | 0.016397 |
| 120 | 0.876506 | 0.955536 | 0.024375 |
| 240 | 0.876534 | 0.955548 | 0.028035 |
| 480 | 0.876541 | 0.955551 | 0.026208 |
| 960 | 0.876543 | 0.955552 | 0.025390 |

At 240 cells and $20\tau_D$, raising the step count from 400 to 1600 changes the 46 kJ/mol result from 0.87653403 to 0.87653437 and the 100 kJ/mol result from 0.95554804 to 0.95553622. The 46 kJ/mol case has small, regular spatial errors. At $5\tau_D$ the front is near mid-depth and the 100 kJ/mol value varies nonmonotonically. We therefore distinguish well-separated examples from estimates of a transition near a flat or steep part of the solution.

### 4.3 Focused comparison with the equilibrium reference

[Additional checks](data/slab_checks.json) use the same transport parameters as the benign case in §2. We augment the Experiment 2 grid with the equilibrium reference, half-integer energies from 37.5 to 51.5 and the values 42.25 and 42.75 kJ/mol, for a total of 86 energies. We compare 200 and 400 cells, with late time steps $0.05\tau_D$ and $0.025\tau_D$, respectively. At six control energies we also halve the time step alone on 200 cells. These checks use the same midpoint and capture rate for charging and degassing. A separate [sharp-front calculation](proof.md) continues the limiting solution after wall arrival by expanding its remaining deficit in the slab's sine modes.

## 5. Finite-time results

Energies in this section are in kJ/mol, $s=t/\tau_D$, and concentrations are normalized by $C_{\rm env}$. Experiments 1–7 are in [the sweep data](data/phase_diagrams.json).

### 5.1 Charging with benign traps

In Experiment 1 the grid runs from 0 to 100, with steps of 1 from 30 to 60 and 2 outside that range. At $s=18.5$ the deep end still performs best, long after the midpoint front time of 4.74. By $s=19.5$ an intermediate energy clearly improves on the deep end, after the sharp-front wall time of 18.96. These samples locate a change in ranking near wall arrival. They do not establish an exact transition at $s=18.96$.

| $s$ | Best sampled $E_b$ | $C_L(L/2)/C_{\rm env}$ there | At 100 | Improvement over 100 |
|---:|---:|---:|---:|---:|
| 18.5 | 100 | 0.49215 | 0.49215 | 0 |
| 19.5 | 46 | 0.80508 | 0.84623 | 0.04115 |
| 20.5 | 43 | 0.88672 | 0.98703 | 0.10032 |
| 22 | 41 | 0.93590 | 0.99968 | 0.06378 |
| 25 | 40 | 0.97505 | 1.00000 | 0.02495 |
| 30 | 39 | 0.99385 | 1.00000 | 0.00615 |
| 40 | 39 | 0.99955 | 1.00000 | 0.00045 |

At $s=20.5$ the illustrative loss $\mathcal L$ falls from 0.2135 at zero binding and 0.2114 at 100 to 0.1946 at 43. The shift toward 37.35 at later times is consistent with relaxation about a filled slab, but the difference between energies also vanishes in steady state. At $s=10$ the raw grid minimum at 72 beats 100 by just $2.42\times10^{-5}$ on the Experiment 1 time grid. We treat such small differences as unresolved.

**Comparison with Eq. (49).** At $s=20.5$, the 400-cell calculation gives $C_L/C_{\rm env}=0.96663$ at the diffusivity minimum of 37.3466. The lowest sample is **0.88621 at 42.75**, with 0.88624 at 42.50. The 200-cell check also picks 42.75. Because the two lowest values are so close, we quote the transient optimum as **about 43**. The transport reference and the finite-time objective give visibly different rankings. Within the three energies of Fig. 21, our initially empty slab gives 1.0000, 0.9952 and 0.9130 at 30, 35 and 40, respectively. The ranking favors 40 among those three, as in the initially uncharged case in Part II. Here the observable is local hydrogen and the boundary conditions differ.

**Timing check.** For 100 kJ/mol on 400 cells, the last cell ($x/L=0.99875$) reaches half trap occupancy between $s=18.900$ and $18.925$. The limiting front reaches that cell center at $s=18.916$ and the wall at 18.963. On the finer grid at $s=19.3$, 100 is still best, but at 19.4 the minimum is 0.78662 at 47 versus 0.80450 at 100. At 19.0 there is an isolated small dip near 70. Its advantage of 0.00144 over 100 is smaller than the 0.00176 difference between the 100 result and the limiting Stefan calculation at that instant. This difference includes finite kinetics and discretization. At 19.1, 19.2 and 19.3 the best sample moves back to 100. We therefore emphasize the sustained intermediate minimum observed from 19.4 on the sampled times, without dating a unique onset.

For the threshold metric we linearly interpolate the first crossing in time. At $f_{\rm th}=0.95$ the longest sampled time is $22.75\tau_D$ at 41, compared with $19.96\tau_D$ at 100. At $f_{\rm th}=0.995$ the corresponding values are $30.80\tau_D$ at 39 and $20.89\tau_D$ at 100. These are times to a concentration threshold, without a failure-time calibration.

![Equilibrium reference and finite-time slab comparison](figs/fig1_benign_buffering.png)

*Figure 1. Open markers evaluate Eq. (49) at the three trial energies, normalized as in §1.2. Solid markers show the Experiment 1 grid minima. The dotted vertical line is the slab's equilibrium reference.*

### 5.2 Direct damage from retained hydrogen

At fixed $s$, every sampled energy gives a line $d(E_b,w_T)=C_L/C_{\rm env}+w_T(N_T/C_{\rm env})\theta_T$. The lowest line sets the preferred energy. Increasing $w_T$ penalizes high occupancy and can offset the reduction in lattice hydrogen from deep traps. Once lattice concentrations are nearly equal, even a small direct penalty can favor weak binding.

In Experiment 2 the energy step is 1 from 30 to 64 and 2 elsewhere on $[0,100]$. A resolved interior choice must improve on **both** endpoints by more than $10^{-4}$ in $d$. This operational margin is not an error bound. The table gives the first and last passing samples of $w_T=0$ and 400 logarithmically spaced weights from $10^{-5}$ to 0.5. The energies refer to those two weights.

| $s$ | First weight | Last weight | $E_b$ at first and last |
|---:|---:|---:|---:|
| 5 | 0.00221 | 0.04855 | 57, 37 |
| 10 | 0.00727 | 0.02334 | 48, 40 |
| 16 | 0.00747 | 0.01472 | 47, 45 |
| 18.5 | 0.00833 | 0.01321 | 52, 52 |
| 20.5 | 0 | 0.00350 | 43, 42 |
| 25 | 0 | 0.000877 | 40, 40 |
| 30 | 0 | 0.000239 | 39, 39 |
| 40 | 0 | 0.0000159 | 39, 38 |

For example, at $s=10$ and $w_T=0.020$, the best sampled energy is 40 with $d=0.9256$, versus 1.0000 at zero and 1.0617 at 100. At the same weight and $f_{\rm th}=0.95$ the longest threshold time is $10.55\tau_D$ at 41, versus $1.17\tau_D$ at zero and $7.42\tau_D$ at 100. The weight window depends on sampling and resolution, particularly close to the moving front.

**Sensitivity at $s=10$.** On the 86-energy grids the first and last passing weights are 0.00671 and 0.02334 (200 cells) and 0.00708 and 0.02334 (400 cells). Requiring an improvement above $10^{-3}$ selects the same 41 samples from 0.00768 to 0.02272 in all three sweeps, including Experiment 2. At $w_T=0.020$ the finer energy grid gives 40.5 and $d=0.92290$ on both meshes.

As a check on weight spacing, [solving the two linear inequalities](proof.md) for each of the 86 energies on 400 cells gives a single interval of passing weights, approximately $(0.00694,0.02338)$ at the $10^{-4}$ margin. Its first and last sampled weights reproduce 0.00708 and 0.02334. This removes the spacing of the weight grid from the calculation of those interval edges, while retaining the transport and energy discretizations. The existence of a window is better supported than its precise edges.

![Weight comparisons, degassing and capture rates](figs/fig2_phase_and_capture.png)

*Figure 2. A shows discrete samples at equally spaced display positions. If the improvement is below the margin, the color indicates the better endpoint. B marks resolved interior minima at two example weights. C marks peaks of residual lattice hydrogen at the back of the slab. D shows an entry-barrier example with the capture time estimate outside the sampled energy range.*

### 5.3 Degassing and rates

Experiment 3 starts with both populations equilibrated at $C_{\rm env}$ and switches the surface concentration to zero. The following values are for the last cell of a 120-cell slab, $\kappa=1.68\times10^8$ s$^{-1}$ ([Part I, §4.4](https://arxiv.org/html/2503.01736v1#S4.SS4)), and energies from 0 to 100 in steps of 2.

| $s$ after release starts | Energy retaining **most** lattice H | Peak $C_L/C_{\rm env}$ | At 0 | At 100 |
|---:|---:|---:|---:|---:|
| 1 | 38 | 0.9664 | 0.1080 | 0.1080 |
| 10 | 40 | 0.3453 | $<10^{-9}$ | $9.45\times10^{-7}$ |
| 100 | 44 | 0.0408 | $<10^{-9}$ | $7.52\times10^{-7}$ |

Weak traps provide little storage. Very deep traps can retain hydrogen that is unavailable to the lattice on the observation timescale. Intermediate traps can release enough to maintain appreciable $C_L$ as hydrogen escapes. Thus the ranking of **lattice** retention can reverse. Deep traps can still hold a large total inventory. A step to zero is a large perturbation, and the energy of the peak moves with time. The small-signal optimum in §1 does not give an exact charging–degassing symmetry.

**Matched reversal check.** The back-face scan above and the charging scan differ in location and rate. For a direct comparison we hold $x=L/2$, $s=20.5$, $\kappa=1.64625\times10^{11}$ s$^{-1}$ and $w_T=0$ fixed, changing only the initial and surface conditions as in §2. The columns compare the same two energies in each direction.

| Cells | Late $\Delta s$ | Charging, 43 | Charging, 100 | Degassing, 43 | Degassing, 100 |
|---:|---:|---:|---:|---:|---:|
| 200 | 0.050 | 0.886715 | 0.987063 | 0.123907 | $2.468\times10^{-6}$ |
| 200 | 0.025 | 0.886715 | 0.987049 | 0.123908 | $2.468\times10^{-6}$ |
| 400 | 0.025 | 0.886719 | 0.987051 | 0.123908 | $2.468\times10^{-6}$ |

The 43 kJ/mol trap gives less lattice hydrogen than 100 during ingress and more during degassing. At this capture rate the low-occupancy release time $1/\lambda$ is $1.86\times10^{-4}$ s at 43 and $1.57\times10^6$ s at 100, compared with an observation time of 1614 s. The deeper trap can thus keep hydrogen out of the lattice during release. This is a pairwise reversal. The optimal energies for the two protocols need not coincide.

Exchange rates matter even in charging. On Experiment 3's coarser grid at $s=20.5$, the best sampled energy is 100 for $\kappa=10^4$ s$^{-1}$ and 42 for the sampled rates from $10^6$ to $10^{13}$ s$^{-1}$ and the Oriani calculation. The grid omits 43. In Experiment 4 increasing the entry barrier with depth ($\alpha_t=0.4$) produces a sampled minimum at 58 at $s=5$, with $C_L/C_{\rm env}=0.0274$ versus 0.8102 at 120. These are sensitivity tests of kinetic assumptions.

### 5.4 Inventory, placement and other parameter choices

* In Experiment 5 take $C_{\rm tot}=4.96\times10^{24}$ and $N_T=10^{25}$ m$^{-3}$ at 300 K. Adding a fixed family with $N_V=5\times10^{24}$ m$^{-3}$, $E_V=30$ and weights $(w_V,w_T)=(0,0.5)$ gives a minimum of $C_L+w_V C_V+w_TC_T$ at 20.5675 by the [equilibrium calculation](proof.md), or 20.5 on the 0.5 grid. For one family with competing thresholds $(C_{L,c},C_{T,c})=(2,5)\times10^{24}$ m$^{-3}$ the minimum of $\max(C_L/C_{L,c},C_T/C_{T,c})$ is at 25.9331. These variants change the single-family additive problem.
* In Experiment 6 the getter has $N_T=10^{24}$ m$^{-3}$ only in $x<0.3L$ and the observation point is $0.7L$. The local trap contribution vanishes there. At $s=3$, $C_L/C_{\rm env}=0.9431$ at 42 versus 0.9550 at 90 on a grid of 10 to 90 in steps of 2. The geometry also reduces total trap inventory relative to the uniform slab.
* Experiment 6 includes prescribed notch stress and a separate three-family example using inputs from [Kristensen, Niordson and Martínez-Pañeda, Table 1](https://arxiv.org/pdf/2008.05452#page=14). The latter uses an imposed lattice concentration of $4.96\times10^{24}$ m$^{-3}$ and varies carbide density as well as binding across sweeps. It is a transport sensitivity test inspired by 42CrMo4. Experiment 7 extrapolates two [iron diffusivity fits](https://github.com/IAEA-NDS/h-transport-materials/blob/c426b21d6eeb0060c33bd16cb6f916c2f461ee78/h_transport_materials/property_database/iron.py) to 250–400 K, below their tabulated ranges. Neither exercise validates an alloy-specific damage law.

## 6. Reproduction

Use Python 3.10 or later with NumPy, SciPy and Matplotlib. The commands below run from the directory containing this file. All calculations are local and the numerical inputs are included.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 compare_eq49.py
python3 run_verification.py
python3 run_slab_checks.py
python3 run_phase_diagrams.py
python3 audit_results.py
python3 make_figures.py
```

* The first command alone checks the literature comparison and writes `data/eq49_comparison.json`.
* `run_verification.py` regenerates `data/verification_tables.json` and `data/convergence_tables.json`. The [equilibrium arguments](proof.md) can also be checked without software.
* `run_slab_checks.py` generates `data/slab_checks.json` for the focused mesh, energy and protocol comparisons. Its arrays follow `times_over_tauD` and use $C_L/C_{\rm env}$ and fractional trap occupancies.
* `run_phase_diagrams.py` runs the longer set of seven parameter sweeps and writes `data/phase_diagrams.json`. With an existing table, `python3 run_phase_diagrams.py --only 1 2 degas` updates only the central sweeps in §§5.1–5.3.
* `audit_results.py` needs only the Python standard library. It recomputes the reference values, the sharp-front comparison, the sampled minima, endpoint tests, weight windows and release maxima from the saved data. `make_figures.py` rebuilds the figures.

## 7. Limits and the remaining steel question

[Martin et al.](https://doi.org/10.1063/5.0012851) discuss the competition between slower diffusion and local accumulation. Here each sweep holds the trap population and its position fixed while changing binding. The [TiC/VC tensile comparison](https://doi.org/10.1038/s41529-024-00546-7) and the [Cu series](https://doi.org/10.1038/s41529-026-00883-9) in the problem record rank microstructures that also differ in precipitate type, size or coherency. [Mo addition to Ti carbides](https://doi.org/10.1038/s41467-024-45017-4) changes access to vacancy traps and hence capacity. We also distinguish the desorption activation energy reported for [fine NbC](https://doi.org/10.1016/j.jmrt.2026.02.110) from the binding preference being varied here. In the rate law of §2, the release barrier includes the entry barrier as well as $E_b$.

**What remains to be established for a specified steel** is whether the finite-slab timing, the sensitivity to direct damage at occupied traps and the reversal during release survive when judged by a chosen fracture or ductility measurement under its actual loading history. This requires a justified description of the trap population, capture and release rates, and how hydrogen at those interfaces affects failure. The present one-dimensional calculations prescribe stress and trap locations and contain no crack evolution. Díaz et al. already couple trapping, transport and crack propagation. An extension specific to this question would test these finite-rate and direct-damage effects within a coupled calculation for the same material and protocol, with comparison to data. Application to design would require calibrating the weight for the actual failure sites.
