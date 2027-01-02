# PC-014724 — Contribution of Magnetic Trapping to Turbulent Electron Energization

**Recommended verdict:** `partial`  
*(Quantitative, converged, multi-criterion solution for full-orbit relativistic test electrons in 2.5D and 3D incompressible resistive Hall-MHD turbulence; self-consistent electron kinetic feedback—e.g. trapped-electron whistler generation, KAW Landau damping, and $d_e$-scale reconnection microphysics—compressible/driven steady-state turbulence, and the specific physical causes of trapping entry and escape remain open.)*

---

## 1. Executive Summary & Headline Quantitative Results

We compute the exact trajectory-resolved partition of net kinetic-energy gain between **trapped** and **open (untrapped)** intervals for full-orbit relativistic test electrons evolving in self-consistent, time-dependent **2.5D** ($N=128^2$, verified at $N=64^2, 256^2$) and **3D** ($N=64^3$, verified at $N=32^3$) incompressible resistive Hall-MHD turbulence ($\mathbf{B}_0 = B_0\hat{\mathbf{z}}$, $\mathbf{E} = -\mathbf{u}\times\mathbf{B} + d_i \mathbf{J}\times\mathbf{B} + \eta\mathbf{J}$). We evaluate **three independent trapping criteria** (C1: mirror-bounce reversals; C2: closed $A_z$ islands in 2.5D / local magnetic-dip or elliptic flux-rope core in 3D; C3: gyro-averaged guiding-center straightness ratio $C < 0.25$), cross-check full-orbit Boris integration against an independent relativistic guiding-center (GCA) RK4 integrator, and evaluate time-controlled entry/escape diagnostics with Mann–Whitney rank-biserial effect sizes, time-stratified van Elteren tests, and paired-episode Wilcoxon tests.

**Core quantitative findings (scope strictly restricted to our scanned parameters, §4–§5):**

1. **Net energization is a tiny residual of bidirectional exchange, echoing MMS observations.** Across baseline $\delta B_0 = 0.30, \alpha_e = 400$ ($\rho_{e0}/\ell_J = 0.125$ in 2.5D, $0.091$ in 3D), the net-to-gross energy-exchange ratio $W_{\rm net}/(W_+ + |W_-|)$ is **$8.6\times 10^{-4}$** (2.5D, $N=16{,}384$: $9.1\times 10^{-4}$) and **$1.2\times 10^{-3}$** (3D, $N=4{,}096$: $1.3\times 10^{-3}$), qualitatively consistent with the bidirectional $\mathbf{J}\cdot\mathbf{E}$ exchange reported in MMS magnetotail data (`arXiv:2605.29244`). Our Boris work decomposition closes the exact kinetic-energy change to `max_work_err` $\le 6.84\times 10^{-13}$ across all Boris runs (`1.06e-13` in 2.5D baseline, `1.04e-13` in 3D baseline).

2. **Trapping yields a disproportionate net energization rate, yet carries a minority (10–46%) of total net gain at moderate-to-strong amplitude:**
   - **2.5D baseline** ($\delta B_0=0.30, \alpha_e=400, \rho_{e0}/\ell_J=0.125, \nu=\eta=8\times 10^{-4}, d_i=0.06, t\in[1.5,4.5]$; $N_e=16{,}384$):
     - **C1 (mirror bounce):** $f_{\rm time} = 0.030$, $f_{\rm trap}^{\rm net} = 0.158$ (95% CI $[0.130, 0.192]$), rate enhancement $\eta_{\rm eff} = f_{\rm trap}^{\rm net}/f_{\rm time} = \mathbf{5.3\times}$.
     - **C2 (closed $A_z$ islands):** $f_{\rm time} = 0.099$, $f_{\rm trap}^{\rm net} = 0.176$ ($[0.133, 0.220]$), $\eta_{\rm eff} = \mathbf{1.8\times}$.
     - **C3 (spatial confinement):** $f_{\rm time} = 0.027$, $f_{\rm trap}^{\rm net} = 0.102$ ($[0.063, 0.145]$), $\eta_{\rm eff} = \mathbf{3.8\times}$.
     - Seed-to-seed spread across 3 realizations (42, 101, 202; $N_e=4{,}096$): C1 $f_{\rm trap}^{\rm net} = 0.155, 0.045, 0.170$ (mean $0.123\pm 0.068$, $f_{\rm time}=0.033\text{--}0.038$).
   - **3D baseline** ($\delta B_0=0.30, \alpha_e=400, \rho_{e0}/\ell_J=0.091, \nu=\eta=2\times 10^{-3}, d_i=0.10, t\in[1.5,4.0]$; $N_e=4{,}096$):
     - **C1 (mirror bounce):** $f_{\rm time} = \mathbf{0.132}$ (**4.0× higher than 2.5D**), $f_{\rm trap}^{\rm net} = \mathbf{0.213}$ ($[0.14, 0.29]$; $N_e=2{,}048$: $0.265\,[0.15, 0.40]$; seed 101: $0.300\,[0.20, 0.41]$; seed 202: $0.228\,[0.13, 0.33]$; 3-seed mean $\pm$ SD: $f_{\rm time}=0.133\pm 0.002, f_{\rm trap}^{\rm net}=0.264\pm 0.036$), $\eta_{\rm eff} = \mathbf{1.6\text{--}2.3\times}$.
     - **C2 (3D local dip / elliptic core):** $f_{\rm time} = 0.358$, $f_{\rm trap}^{\rm net} = -0.076$ (seed 42; $+0.186$ seed 101 — unreliable/leaky local proxy compared to exact closed $A_z$ islands in 2.5D).
     - **C3 (spatial confinement):** $f_{\rm time} = 0.040$, $f_{\rm trap}^{\rm net} = 0.141$ ($N_e=2{,}048$: $0.157\,[0.056, 0.279]$), $\eta_{\rm eff} = \mathbf{3.5\times}$.

3. **2.5D vs 3D topology reversal (mirror bottles vs closed islands).** In continuum 2.5D ($\partial_z \equiv 0$) fields represented by $z$-independent potentials $(\phi(x,y,t),\mathbf{A}(x,y,t))$, the full resistive Hall-MHD electric field obeys $E_z = -\partial_z\phi - \partial_t A_z = -\partial_t A_z$—including the resistive term $\eta J_z = -\eta\nabla_\perp^2 A_z$ (on our periodic incompressible 2.5D domain with zero mean in-plane $\mathbf{u}_\perp, \mathbf{B}_\perp$, $\langle E_z\rangle_{\rm box} \equiv 0$ identically, so the periodic zero-mean $A_z$ itself satisfies $\partial_t A_z = -E_z$). From $dp_z/dt = -\alpha_e(E_z + v_x B_y - v_y B_x) = \alpha_e(\partial_t A_z + \mathbf{v}_\perp\cdot\nabla A_z) = \alpha_e\,dA_z/dt$, the out-of-plane canonical momentum $P_z = p_z - \alpha_e A_z$ is conserved even at finite resistivity $\eta > 0$ (resistivity breaks frozen-in advection of $A_z$ rather than $P_z$ conservation). Conservation of $P_z$ does **not** enforce strict confinement to a single flux surface $A_z=\mathrm{const}$: because $\Delta A_z = \Delta p_z/\alpha_e$, any variation in $p_z$ (from gyromotion, mirroring, or electric acceleration) allows motion across flux surfaces, restricting the flux-surface excursion along an orbit with $p \le p_{\max}$ to $|\Delta A_z| = |\Delta p_z|/\alpha_e \le 2 p_{\max}/\alpha_e$ (e.g. $2 p_0/\alpha_e = 0.0503$ at initial momentum $p_0$ and baseline $\alpha_e=400$, compared with the global box $A_z$ span $\approx 0.56\text{--}0.57$ at $\delta B_0=0.30$). Despite this 2.5D canonical-momentum constraint, **mirror-bounce trapping (C1) is 2–4× *more* frequent in 3D than in 2.5D at moderate-to-strong $\delta B_0$ (and $\sim 50\times$ higher at $\delta B_0=0.15$)** ($0.044$ vs $0.0009$ at $\delta B_0=0.15$; $0.132$ vs $0.033$ at $\delta B_0=0.30$; $0.276$ vs $0.144$ at $\delta B_0=0.60$). Physically, 3D modes carry $k_z \neq 0$, producing genuine field-aligned magnetic bottles along the dominant guide field $\mathbf{B}_0 = B_0\hat{\mathbf{z}}$, whereas 2.5D has $k_z \equiv 0$.

4. **Dependence on turbulence amplitude $\delta B/B_0$, gyroradius $\rho_{e0}/\ell_J$, resistivity $\eta$, and window/realization variability:**
   - **Amplitude:** In 3D ($\alpha_e=400$), C1 $f_{\rm time}$ grows from $0.0013$ ($\delta B_0=0.06$) $\to 0.044$ ($0.15$) $\to 0.132$ ($0.30$) $\to 0.276$ ($0.60$; power-law slope $2.34$ across finite-time $N_b\ge 2$ threshold), while C1 $f_{\rm trap}^{\rm net}$ grows from $0.012 \to 0.192 \to 0.265 \to \mathbf{0.459\,[0.39, 0.53]}$. In 2.5D, C1 $f_{\rm time}$ rises from $0.000$ ($0.06$) $\to 0.0009$ ($0.15$) $\to 0.033$ ($0.30$) $\to 0.144$ ($0.60$; slope $3.72$).
   - **Gyroradius $\rho_{e0}/\ell_J$:** C1 $f_{\rm time}$ exhibits an adiabatic plateau for $\rho_{e0}/\ell_J \lesssim 0.4$ and rolls off above $\rho_{e0}/\ell_J \gtrsim 0.6\text{--}1.0$ (where the effective Büchner–Zelenyi parameter $\kappa_{\rm ad,eff} = [\ell_J/(\rho_{e0}\delta B_{\rm rms}/B_0)]^{1/2} \lesssim 2\text{--}3$). At fixed $\eta$, **C1 $f_{\rm trap}^{\rm net}$ is non-monotonic in $\rho_{e0}/\ell_J$** (peaking at $0.417\,[0.26, 0.78]$ in 2.5D $\delta B_0=0.30, \rho_{e0}/\ell_J=0.835$ and $0.361\,[0.23, 0.55]$ in 3D $\delta B_0=0.30, \rho_{e0}/\ell_J=0.606$): at very small $\rho_{e0}/\ell_J$ (large $\alpha_e$), resistive parallel acceleration $\propto \alpha_e E_\parallel$ swamps motional trapping heating (dropping 2.5D C1 $f_{\rm trap}^{\rm net}$ to $0.025$ at $\alpha_e=1000$); at $\rho_{e0}/\ell_J \gtrsim 1.5\text{--}3$, non-adiabatic scattering de-traps electrons. Matched-$\rho_{e0}/\ell_J = 0.125$ tests confirm that the finite-time bounce-transit ratio $v_0 T/\ell_B$ also raises C1 $f_{\rm time}$ ($0.006 \to 0.033 \to 0.069$ as $(v_0,\alpha_e)$ doubles from $(5,200)\to(10,400)\to(20,800)$).
   - **Resistivity $\eta$ & ablation:** Lowering $\eta$ in 2.5D ($\delta B_0=0.30, \alpha_e=400$) sharply *raises* C1 $f_{\rm trap}^{\rm net}$: $0.017\,[0.00, 0.03]$ ($\eta=2.5\times 10^{-3}$, $dK/K_0=0.0546$) $\to 0.155\,[0.09, 0.23]$ ($\eta=8\times 10^{-4}$, $0.0137$) $\to 0.300\,[0.19, 0.49]$ ($\eta=3\times 10^{-4}$, $0.0078$), reaching **$0.345\,[0.20, 0.66]$** with `--no_res` ($E_\parallel \equiv 0$, $\eta_{\rm eff}=10.3\times$) and **$0.305\,[0.16, 0.65]$** with pure ideal MHD (`--no_hall --no_res`). In 3D, `--no_hall --no_res` gives C1 $f_{\rm trap}^{\rm net} = 0.323\,[0.21, 0.46]$ (vs $0.130\,[-0.04, 0.26]$ for `--no_res` with Hall); varying 3D $\eta$ confirms high-$\eta$ suppression ($0.099\,[0.02, 0.18]$ at $\eta=5\times 10^{-3}$ vs $0.265$ at $2\times 10^{-3}$ and $0.223\,[0.08, 0.37]$ at $6\times 10^{-4}$), weaker at low $\eta$ because 3D Hall+ideal already carry $\sim 85\%$ of $dK/K_0$ at $\eta=2\times 10^{-3}$ (vs $\sim 41\%$ in 2.5D).
   - **Energetics mechanism, window/seed variability, and magnetic-energy evolution comparisons (Table 3.5 & Fig. 8b–c):** In the 2.5D baseline run (`seed 42`, $t\in[1.5, 4.5]$), open orbits suffer net curvature cooling ($W_{\rm curv}=-976.7$) canceling betatron heating ($W_{\nabla B}=+942.4$), whereas near-$\xi=0$ mirror-trapped orbits avoid curvature cooling ($W_{\rm curv}=+4.2$) and retain betatron heating ($W_{\nabla B}=+448.0$). However, **we withdraw our earlier claim that the trapped share depends strongly on whether global magnetic energy $E_b(t)$ is growing or decaying**:
     1. In the 2.5D baseline (`seed 42`), $E_b(t)$ actually peaks at **$t = 2.152$** (`0.04998`) and **decreases over 77% of $[1.5, 4.5]$** ($\Delta E_b = -0.00261$), and inside $[2.15, 4.5]$ alone C1 carries $f_{\rm trap}^{\rm net} = 0.164$ (90% of the total trapped gain). Likewise, in 2.5D $\delta B_0=0.60$, $E_b$ peaks at $t=1.30$ and decreases monotonically over 100% of $[1.5, 4.5]$ yet gives $f_{\rm trap}^{\rm net} = 0.208\,[0.165, 0.249]$, and in 3D $\delta B_0=0.30$ ($E_b$ slowly decaying from $0.0420\to 0.0386$) C1 gives $0.213\text{--}0.265$.
     2. Moving immediately post-peak to the **strictly decaying** 2.5D window $t\in[2.2, 5.2]$ ($\Delta E_b = -0.00446$, $E_b$ decreasing over 100% of the window in `seed 42`) retains **$f_{\rm trap}^{\rm net} = 0.139\,[0.090, 0.203]$** (resistive) and **$0.269\,[0.124, 0.575]$** (`--no_res`), with 3-seed mean $0.136\pm 0.050$ (`0.139, 0.084, 0.184` for seeds 42, 101, 202) matching $[1.5, 4.5]$ ($0.123\pm 0.068$).
     3. Even in the late window $t\in[4.5, 7.5]$ ($E_b$ monotonically decaying in all 3 seeds), the collapse seen in `seed 42` (`+0.010` resistive, `-0.010` `--no_res`) and `seed 202` (`+0.028`, `+0.013`) is **not universal across seeds**: `seed 101` yields **$+0.122\,[0.069, 0.190]$** (resistive) and **$+0.128\,[0.035, 0.229]$** (`--no_res`)—higher than its $[1.5, 4.5]$ value (`0.045`)—with $f_{\rm time}=0.030$ vs $0.018\text{--}0.020$ in seeds 42/202.
     4. **Initial-Alfvén-ratio and spectral-band comparisons** over the same window $t\in[1.5, 4.5]$ at similar $\langle b_{\rm rms}\rangle \approx 0.31$ (`seed 42`) likewise yield larger trapped shares in the decaying-$E_b$ runs than in the growing-$E_b$ runs: kinetic-dominated strictly **growing-$E_b$** turbulence (`db=0.18, du=0.60`, $E_b: 0.0335\to 0.0548$, $\langle u_{\rm rms}\rangle=0.503$, $\langle J_{\rm rms}\rangle=2.95$, $\max|\Delta\mu_E/\mu_{E0}|=0.319$) yields **$f_{\rm trap}^{\rm net} = +0.009\,[-0.035, 0.050]$** (resistive) and **$+0.025\,[-0.115, 0.143]$** (`--no_res`), whereas magnetic-dominated strictly **decaying-$E_b$** turbulence (`db=0.38, du=0.10`, $E_b: 0.0594\to 0.0471$, $\langle u_{\rm rms}\rangle=0.212$, $\langle J_{\rm rms}\rangle=1.26$, $\max|\Delta\mu_E/\mu_{E0}|=0.068$) yields **$+0.231\,[0.167, 0.316]$** (resistive) and **$+0.393\,[0.288, 0.586]$** (`--no_res`). In a second pair with similar $\langle b_{\rm rms}\rangle \approx 0.31$, $\langle J_{\rm rms}\rangle \approx 2.1$, and resistive $\langle\Delta K\rangle/K_0 = 0.0210$ (`d2_grow_Jmatch`: `db=0.24, du=0.42, k=[2,4]`, $\Delta E_b=+0.0090$, $\langle u_{\rm rms}\rangle=0.343$, $\langle J_{\rm rms}\rangle=2.13$, C1 $f_{\rm time}=0.032$ vs `d2_decay_Jmatch`: `db=0.37, du=0.12, k=[4,5]`, $\Delta E_b=-0.0101$, $\langle u_{\rm rms}\rangle=0.167$, $\langle J_{\rm rms}\rangle=2.07$, C1 $f_{\rm time}=0.056$), the decaying-$E_b$ run again gives a larger share—**$+0.117\,[0.068, 0.174]$** (resistive) / **$+0.303\,[0.204, 0.436]$** (`--no_res`) versus **$+0.039\,[0.002, 0.079]$** / **$+0.196\,[0.065, 0.426]$** (with overlapping `--no_res` CIs, where decaying vs. growing gives $\langle\Delta K\rangle/K_0 = 0.0093$ vs $0.0060$, C1 $f_{\rm time} = 0.058$ vs $0.034$, and `--no_res` per-trapped-time $\eta_{\rm eff} = 5.19\times$ vs $5.83\times$). **What these comparisons establish (and do not establish):** together with items 1–3, these runs show that global magnetic-energy decay can accompany either large or small trapped shares (and likewise net-growing $E_b$ can accompany either large or small shares), so $\dot{E}_b < 0$ does not by itself cause $f_{\rm trap}^{\rm net}$ to collapse. However, because these pairs simultaneously change the initial velocity amplitude (`du`), initial magnetic field (`db`), Alfvén ratio, and (in the $J_{\rm rms}$-matched pair) the initial wavenumber band (`k=[2,4]` vs `[4,5]`)—altering $\langle u_{\rm rms}\rangle$, correlation scale, and C1 $f_{\rm time}$ alongside $\langle J_{\rm rms}\rangle$ and $\dot{E}_b$—they do **not** isolate current-sheet / non-adiabatic scattering as the driver of the window-to-window or seed-to-seed variability, nor do they rule out a contribution from magnetic-energy evolution.

5. **GCA breakdown threshold:** Comparing identical initial electrons in Boris vs RK4 GCA ($\delta B_0=0.30$) shows quantitative agreement at $\rho_{e0}/\ell_J \le 0.1$ ($|\langle\Delta K\rangle/K_0|$ within 2–3% at $\alpha_e=1000$ in 2.5D and $\alpha_e=400$ in 3D), crossing $\max|\Delta\mu_E/\mu_{E0}| \approx 10\%$ at $\rho_{e0}/\ell_J \approx 0.10\text{--}0.13$, and severe failure above $\rho_{e0}/\ell_J \gtrsim 0.3\text{--}0.6$: GCA *underpredicts* 2.5D $dK/K_0$ by 46% at $\rho_{e0}/\ell_J=0.334$ and *overpredicts* by 87% in both 2.5D ($\rho_{e0}/\ell_J=2.00$: `0.00745` vs `0.00399`) and 3D ($\rho_{e0}/\ell_J=1.46$: `0.04344` vs `0.02321`), while missing C3 spatial confinement by an order of magnitude in 2.5D.

6. **Time-controlled entry and escape diagnostics (Table 3.4 & Figs. 5, 8a):**
   - **Withdrawal of the escape-vs-entry current-density claim:** Our earlier unnormalized comparison of $|\mathbf{J}|$ between C1 `escape` and `entry` was **confounded by temporal growth of $J_{\rm rms}(t)$**: because escapes necessarily occur later than entries (median $t_{\rm ev} = 3.77$ vs $2.01$ in 2.5D baseline; $3.48$ vs $2.05$ in 3D baseline) while background $J_{\rm rms}(t)$ increases during cascade development, raw $|\mathbf{J}|$ mechanically appeared larger at escape (`r = +0.292, p = 8.4e-9` in 2.5D baseline; `+0.091, p = 8.7e-3` in 3D baseline). After normalizing local current density by instantaneous box $J_{\rm rms}(t)$ (`J_rel = max(|J|/J_rms(t))` over the event window and instantaneous `J_loc_rel = |J(t_ev)|/J_rms(t_ev)`), and additionally controlling directly for event time via $0.5\,\tau_A$-binned stratified Mann–Whitney (van Elteren) tests, **the escape-vs-entry current-density excess vanishes across all baseline, ideal-ablation, and $\delta B_0=0.60$ regimes** (Table 3.4):
     - 2.5D $\delta B_0=0.30$ (`seed 42`): `J_rel` $r = -0.016$ ($p=0.75$), `J_loc_rel` $r = -0.089$ ($p=0.079$), time-stratified $r = -0.013$ ($p=0.90$); seeds 101/202: `J_rel` $r = +0.059/+0.075$ ($p=0.23/0.11$), `J_loc_rel` $r = -0.004/-0.033$ ($p=0.94/0.49$); `d2_abl_ideal`: `J_rel` $r = +0.005$ ($p=0.92$); 2.5D $\delta B_0=0.60$: `J_rel` $r = +0.031$ ($p=0.15$), time-stratified $r = -0.078$ ($p=6.7\times 10^{-3}$).
     - 2.5D late window $[4.5, 7.5]$: `seed 42` retains only a weak residual (`J_rel` $r = +0.136, p=0.045$; `J_loc_rel` $r = +0.086, p=0.21$), which **does not reproduce** in `seed 101` (`J_rel` $r = -0.045, p=0.40$) or `seed 202` (`J_rel` $r = +0.011, p=0.86$), where raw $|\mathbf{J}|$ even turns slightly negative (`-0.096, -0.030`) as $J_{\rm rms}(t)$ declines.
     - 3D $\delta B_0=0.30$ (`seed 42`): `J_rel` $r = -0.028$ ($p=0.42$), `J_loc_rel` $r = -0.046$ ($p=0.19$); `seed 101`: `J_rel` $r = +0.014$ ($p=0.69$), time-stratified $r = +0.032$ ($p=0.57$); `d3_abl_ideal`: `J_rel` $r = -0.029$ ($p=0.39$); `d3_abl_nores`: `J_rel` $r = +0.008$ ($p=0.82$); 3D $\delta B_0=0.60$: window-max `J_rel` retains a small intermittency-growth drift (`r = +0.093, p = 8.6e-5`), which vanishes under time stratification ($r_{\rm strat} = +0.017, p=0.62$, using all $1{,}183$ entries and $1{,}183$ escapes). *(3D `seed 202` was not re-run with time-normalized events; its unnormalized raw value is withdrawn.)*
     - **Consequently, we withdraw the conclusion that scattering at current sheets preferentially triggers escape over entry; the specific interactions causing trapping and escape remain open.**
   - **Time-controlled diagnostics vs. open controls that survive:** Relative to `open_ctrl`, both entry and escape show large pitch-angle variation $|\Delta\theta|$ (2.5D baseline: raw $r=+0.78/+0.71$, time-stratified $r=+0.77/+0.72$; 3D baseline: raw $+0.65/+0.66$, time-stratified $+0.67/+0.65$; subject to the turning-point selection caveat that C1 entry/escape are $\xi=0$ crossings, which mechanically elevates $|\Delta\theta|$—`mid_trap` vs `open_ctrl` gives $r=+0.40$ in 2.5D, $+0.11$ in 3D—and suppresses $|v_\parallel E_\parallel|$ `epar_frac`). The **2.5D-vs-3D dimensional contrast** relative to `open_ctrl` also survives time stratification cleanly: in 2.5D ($k_z=0$), entry, mid-trap, and escape all occur *equally* in higher-current, higher-curvature regions (`J_rel` vs `open_ctrl`: $r=+0.254$ entry, $+0.245$ escape, time-stratified $+0.280/+0.224$; $\kappa_{\rm ad}$: $-0.56/-0.55$; $|\Delta\ln\mu|$: $+0.22/+0.19$, time-stratified $+0.28/+0.14$), whereas in 3D ($k_z\neq 0$), mirror entry and escape occur at background `J_rel` ($r=-0.005/-0.032$ vs `open_ctrl`) and *lower* $|\Delta\ln\mu|$ ($-0.17/-0.12$, time-stratified $-0.15/-0.14$) and *lower* $|\Delta\ln B|$ ($-0.54/-0.49$, time-stratified $-0.53/-0.50$) than open transits, consistent with adiabatic streaming into and out of $k_z$-bottles.

---

## 2. Numerical Formulation & Verification

### 2.1 Governing Equations
**Stage 1 — Incompressible resistive Hall-MHD (`hall_mhd.cpp`, includes `fft.hpp`)** on periodic $[0, 2\pi]^d$ ($d\in\{2,3\}$) with $L_0=1$, $\rho_0=1$, $\mathbf{B}_0 = B_0\hat{\mathbf{z}}$ ($B_0=1$), $v_A=1$, $\tau_A=1$:
$$\partial_t \mathbf{u} = \mathcal{P}\!\left[\mathbf{u}\times\boldsymbol{\omega} + \mathbf{J}\times\mathbf{b}\right] + B_0\partial_z\mathbf{b} + \nu\nabla^2\mathbf{u},$$
$$\partial_t \mathbf{b} = \nabla\times\!\left[(\mathbf{u}-d_i\mathbf{J})\times\mathbf{b}\right] + B_0\partial_z\mathbf{u} - d_i B_0\partial_z\mathbf{J} + \eta\nabla^2\mathbf{b},$$
with $\mathbf{b}=\mathbf{B}-\mathbf{B}_0$, $\boldsymbol{\omega}=\nabla\times\mathbf{u}$, $\mathbf{J}=\nabla\times\mathbf{b}$, exact Leray projection $\mathcal{P}$, $2/3$ dealiasing, and integrating-factor RK4 (IF-RK4) using the exact $2\times 2$ helical-basis matrix exponential for the linear Alfvén, Hall-whistler/ICW, viscous, and resistive terms. Self-contained radix-2 Cooley–Tukey 2D/3D FFT (`fft.hpp`, included in this submission folder) with cache-blocked transposes. Initial conditions: equipartitioned random-phase incompressible fluctuations in shell $k\in[2,4]$ with initial rms amplitude $\delta B_0$ (optional `--du` allows setting $u_{\rm rms}(0) \neq b_{\rm rms}(0)$ for initial-Alfvén-ratio comparisons).

**Stage 2 — Full-orbit relativistic Boris & GCA test electrons (`test_electrons.cpp`, includes `fft.hpp`):**
$$\frac{d\mathbf{x}}{dt} = \frac{\mathbf{p}}{\gamma}, \qquad \frac{d\mathbf{p}}{dt} = -\alpha_e\!\left(\mathbf{E} + \mathbf{v}\times\mathbf{B}\right), \qquad \gamma = \sqrt{1 + p^2/\tilde{c}^2},$$
with $\alpha_e \equiv \Omega_{ce0}\tau_A = (m_i/m_e)(L_0/d_i)$, $\tilde{c}=c/v_A$ (baseline $\tilde{c}=100$, tested at $40, 300$), $v_0=10\,v_A$ (tested $3\text{--}40\,v_A$), initial gyroradius $\rho_{e0}=\gamma_0 v_0/\alpha_e$, and $\ell_J \equiv \langle b_{\rm rms}/J_{\rm rms}\rangle_t$ over the tracking window. Saved snapshots of $(\mathbf{u}, \mathbf{B}, \mathbf{J})$ (plus exact spectral $A_z$ in 2.5D) are spectrally prefiltered into $C^2$ uniform cubic B-spline coefficients; $\mathbf{u}_p, \mathbf{B}_p, \mathbf{J}_p$ are interpolated *separately* in space and linearly in time (preserving $\nabla\cdot\mathbf{B}=0$ identically at intermediate times), and
$$\mathbf{E}_{\rm ideal} = -\mathbf{u}_p\times\mathbf{B}_p, \qquad \mathbf{E}_{\rm Hall} = +d_i(\mathbf{J}_p\times\mathbf{B}_p), \qquad \mathbf{E}_{\rm res} = \eta\mathbf{J}_p$$
are formed *at the particle position*, ensuring $\mathbf{E}_{\rm ideal}\cdot\mathbf{B}_p = \mathbf{E}_{\rm Hall}\cdot\mathbf{B}_p \equiv 0$ to machine precision. Exact additive Boris work decomposition uses $\mathbf{v}_{\rm eff}$ over both half-electric kicks so $\sum W_c = \Delta K$ to $\sim 10^{-13}$. The adiabatic magnetic moment is evaluated in the $\mathbf{E}\times\mathbf{B}$ drift frame: $\mu_E = |\mathbf{p}_\perp - \gamma\mathbf{u}_E|^2/(2B)$. For event diagnostics (`events.csv`), `test_electrons.cpp` records exact event times `t_ev`, episode IDs `ep_id`, instantaneous box $J_{\rm rms}(t_{\rm ev})$, unnormalized `J_norm` ($\max|\mathbf{J}|$) and `J_loc` ($|\mathbf{J}(t_{\rm ev})|$), and time-normalized `J_rel` ($\max[|\mathbf{J}(t)|/J_{\rm rms}(t)]$) and `J_loc_rel` ($|\mathbf{J}(t_{\rm ev})|/J_{\rm rms}(t_{\rm ev})$), plus optional `--t_start` sub-window selection and `--save_ts` time-resolved work output.

### 2.2 Verification & Limiting-Case Unit Tests

| Test | Key Metric | Measured Result |
|---|---|---|
| 3D linear oblique whistler (`k=(1,1,2), pol=+1, d_i=0.25`) | $\|b(T)\|/\|b(0)\|$; phase error vs exact $\omega=2.70402250203$ | `1.000000000000`; `2.13e-14 rad`; `divB=1.69e-21` |
| 3D linear oblique ICW (`k=(1,1,2), pol=-1, d_i=0.25`) | $\|b(T)\|/\|b(0)\|$; phase error vs exact $\omega=1.47927763064$ | `1.000000000000`; `-3.24e-14 rad`; `divB=6.78e-21` |
| 3D ideal Hall-MHD (`test_ideal3d_b0`, `N=32^3, B0=0, nu=eta=0, t=1.0`; fluctuating $H_m$ conserved when $B_0=0$, whereas `test_ideal3d` at $B_0=1$ conserves $E$ [`1.45e-13`] & $H_g$ [10 digits] while $H_m$ shifts `-0.0133 -> -0.0096`) | `E_bal_err`; $H_m$; $H_g$; `divB_max` | `1.10e-13`; `-0.01327970911` (10 digits); `0.006439523913` (10 digits); `2.45e-18` |
| 2.5D ideal Hall-MHD (`N=64^2, nu=eta=0, t=1.0`) | `E_bal_err`; $H_m$; $H_g$; `divB_max` | `1.10e-13`; `-0.004362684366` (10 digits); `-0.02114969695` (10 digits); `8.82e-19` |
| Uniform $\mathbf{B}$, $\mathbf{E}=0$ (Boris) | $\Delta K/K_0$; `work_err`; $\max\|\Delta\mu/\mu\|$; C1/C2/C3 `tf` | `-3.3e-8` (float32 sample store); `0.00e+00`; `1.00e-14`; `0.000/0.000/0.012` |
| Parabolic mirror ($\nabla\cdot\mathbf{B}=0$, Boris vs GCA) | $\Delta K/K_0$; `work_err`; $\max\|\Delta\mu/\mu\|$; C1 `tf` | Boris: `4.41e-14`, `6.08e-4`, `0.638`; GCA: `4.40e-14`, `0.00`, `0.638` (loss cone `pid 0..2`: `0.000`) |
| Traveling Alfvén wave ($\epsilon=0.05$, Boris vs GCA) | `work_err`; $\max\|\Delta\mu_E/\mu_E\|$; C1/C2 `tf` | Boris: `9.86e-14`, `3.31e-3`, `0.000/0.000`; GCA: `0.000/0.000` |
| Frozen 2.5D turbulence, $\mathbf{E}=0$ (`t_zeroE_d2`) | $\Delta K/K_0$; `work_err` | `-3.28e-8` (float32 sample roundoff); `4.41e-14` |
| Independent `np.fft.fft2` check on `d2_n128_db030` | Isotropic $\langle \mathbf{u}_E\cdot\boldsymbol{\kappa}\rangle$ & $\langle D_E\ln B\rangle$ implied $W$ | `-823.6 / +1230.1` vs Boris `-972.5 / +1390.4` (exact signs & scale) |

*Note on diagnostic `E_bal_err` in `hall_mhd`:* When `t_save_dt / dt` is not an exact integer (e.g. `0.05/0.004=12.5` on `d2_n128_db030` or `0.05/0.012=4.17` on `d3_n64_db030`), the trapezoidal `cum_diss` accumulator skips the fractional remainder, printing `E_bal_err ~ 1e-3` without affecting the IF-RK4 evolution. Exact-divisor verification runs confirm $10^{-6}\text{--}10^{-5}$ energy balance and identical physics: 2.5D `d2_n128_dt25_check` (`dt=0.0025`, `E_bal_err(t_end)=9.61e-7`, `max=2.74e-6`, `J_rms(4.5)=1.90455` matching `dt=0.004` to 6 digits) and 3D `d3_n64_dt10_check` (`dt=0.010`, `E_bal_err(t_end)=1.40e-6`, `max=1.84e-6`, `J_rms(4.0)=1.14222`, `ell_J=0.24351` vs `dt=0.012`'s `1.14188, 0.24357` — **0.03% match**). Exact-divisor production runs `d2_n256_db030` (`2.78e-6`), `d2_n128_db060` (`7.30e-6`), `d2_n128_db030_full` (`2.74e-6`), `d3_n64_db060` (`2.78e-5`), `d3_n64_eta6e4` (`1.35e-6`), `d3_n64_eta5e3` (`5.00e-6`), `d3_n64_di000` (`2.00e-6`), and `d3_n64_db030_s202` (`1.72e-6`) all confirm $10^{-6}\text{--}10^{-5}$ conservation.

### 2.3 Trapping Criteria Definitions
1. **C1 (`mirror_bounce`):** Gyro-averaged $\bar{\xi}(t) = \langle v_\parallel/v\rangle_{\tau_g}$ sign flips with hysteresis $\xi_{\min}=0.03$, requiring $\ge N_b=2$ turning points forming consecutive mirror segments with $\min(B_{\rm turn})/B_{\min} \ge R_{\rm thr}=1.02$ and unwrapped displacement $<2\pi$.
2. **C2 (`struct`):** In 2.5D, exact closed-contour magnetic island basins around local extrema of $A_z$ (prominence $\ge 0.03(A_{z,\max}-A_{z,\min})$, non-percolating via periodic flood-fill) with continuous residence $\ge \tau_{\min}=0.20\,\tau_A$ in the same island ID. In 3D (where no global $A_z$ exists), local magnetic-dip ($B < \langle B\rangle - 0.5\sigma_B$) or elliptic perpendicular field-swirling core ($\mathrm{disc}(\nabla_\perp\mathbf{B}_\perp)<0$ with $|J_\parallel|>0.5 J_{\rm rms}$) with residence $\ge 0.20\,\tau_A$. *(Caution: the 3D C2 proxy is local and non-topological, so 3D C2 `f_trap` is noisy/leaky; C1 and C3 are the primary apples-to-apples 2.5D-vs-3D criteria.)*
3. **C3 (`spatial`):** Gyro-averaged guiding-center straightness ratio $\mathcal{C}(t) = |\mathbf{x}_{\rm gc}(t+W/2)-\mathbf{x}_{\rm gc}(t-W/2)| / L_{\rm gc}([t-W/2, t+W/2]) < 0.25$ over window $W=0.50\,\tau_A$ (equals $1.0$ identically for ballistic motion in uniform $\mathbf{B}$).

---

## 3. Main Results Tables

### 3.1 Amplitude × Gyroradius Scan (Full-Orbit Boris, $v_0=10\,v_A, \tilde{c}=100$)

Full 36-run grid is saved in [sweep_table.csv](data/sweep_table.csv). Selected representative rows (2.5D: $N=128^2, \nu=\eta=8\times 10^{-4}, d_i=0.06, t\in[1.5,4.5]$; 3D: $N=64^3, \nu=\eta=2\times 10^{-3}, d_i=0.10, t\in[1.5,4.0]$):

| Run | $\langle\delta B\rangle$ | $\rho_{e0}/\ell_J$ | $\kappa_{\rm ad,eff}$ | $\langle\Delta K\rangle/K_0$ | $\max\|\Delta\mu_E/\mu_E\|$ | C1 `tf` / $f_{\rm trap}^{\rm net}$ [95% CI] | C1 $\eta_{\rm eff}$ | C2 `tf` / $f_{\rm trap}^{\rm net}$ | C3 `tf` / $f_{\rm trap}^{\rm net}$ |
|---|---:|---:|---:|---:|---:|---|---:|---|---|
| `d2_amp006_a400` | 0.060 | 0.072 | — | +0.0002 | 0.005 | 0.000 / 0.000 | — | 0.373 / +1.472 | 0.044 / +0.561 |
| `d2_amp015_a400` | 0.155 | 0.089 | — | +0.0022 | 0.020 | 0.001 / +0.009 [-0.01, 0.04] | — | 0.119 / +0.501 | 0.036 / +0.146 |
| `d2_amp030_a1000` | 0.313 | 0.050 | 7.99 | +0.0478 | 0.045 | 0.030 / +0.025 [0.00, 0.05] | 0.83 | 0.112 / +0.200 | 0.016 / +0.017 |
| `d2_amp030_a400` | 0.313 | 0.125 | 5.05 | +0.0137 | 0.097 | 0.033 / +0.155 [0.09, 0.23] | 4.64 | 0.106 / +0.146 | 0.028 / +0.093 |
| `d2_amp030_a150` | 0.313 | 0.334 | 3.09 | +0.0079 | 0.250 | 0.033 / +0.252 [0.16, 0.40] | 7.54 | 0.102 / +0.018 | 0.022 / +0.075 |
| `d2_amp030_a60` | 0.313 | 0.835 | 1.96 | +0.0049 | 0.646 | 0.033 / +0.417 [0.26, 0.78] | 12.44 | 0.077 / -0.040 | 0.011 / +0.022 |
| `d2_amp030_a25` | 0.313 | 2.003 | 1.26 | +0.0040 | 1.438 | 0.029 / +0.164 [0.05, 0.39] | 5.55 | 0.054 / +0.062 | 0.003 / -0.049 |
| `d2_amp060_a400` | 0.617 | 0.189 | 2.93 | +0.1009 | 4.028 | 0.144 / +0.208 [0.17, 0.25] | 1.44 | 0.145 / +0.095 | 0.031 / +0.044 |
| `d2_amp060_a60` | 0.617 | 1.258 | 1.14 | +0.0357 | 10.64 | 0.127 / +0.286 [0.22, 0.36] | 2.26 | 0.111 / +0.043 | 0.015 / -0.014 |
| `d2_amp060_a25` | 0.617 | 3.018 | 0.73 | +0.0176 | 8.504 | 0.101 / +0.063 [-0.04, 0.16] | 0.62 | 0.074 / -0.061 | 0.004 / +0.008 |
| `d3_amp006_a400` | 0.056 | 0.071 | — | +0.0011 | 0.011 | 0.001 / +0.012 [-0.08, 0.13] | — | 0.410 / -1.088 | 0.037 / -0.044 |
| `d3_amp015_a400` | 0.141 | 0.075 | — | +0.0036 | 0.032 | 0.044 / +0.192 [0.01, 0.68] | 4.35 | 0.395 / -0.800 | 0.037 / +0.134 |
| `d3_amp030_a400` | 0.284 | 0.091 | 6.23 | +0.0213 | 0.129 | 0.132 / +0.265 [0.15, 0.40] | 2.01 | 0.364 / -0.197 | 0.041 / +0.157 |
| `d3_amp030_a150` | 0.284 | 0.243 | 3.81 | +0.0161 | 0.721 | 0.136 / +0.193 [0.04, 0.34] | 1.42 | 0.318 / -0.112 | 0.033 / +0.108 |
| `d3_amp030_a60` | 0.284 | 0.606 | 2.41 | +0.0159 | 2.681 | 0.130 / +0.361 [0.23, 0.55] | 2.78 | 0.230 / -0.155 | 0.022 / -0.004 |
| `d3_amp030_a25` | 0.284 | 1.456 | 1.56 | +0.0232 | 5.287 | 0.085 / +0.194 [0.10, 0.29] | 2.28 | 0.152 / -0.050 | 0.007 / -0.003 |
| `d3_amp060_a400` | 0.543 | 0.155 | 3.45 | +0.1502 | 3.905 | 0.276 / +0.459 [0.39, 0.53] | 1.66 | 0.257 / +0.194 | 0.068 / +0.175 |
| `d3_amp060_a150` | 0.543 | 0.413 | 2.11 | +0.1200 | 7.057 | 0.270 / +0.411 [0.35, 0.48] | 1.52 | 0.173 / +0.049 | 0.069 / +0.185 |
| `d3_amp060_a60` | 0.543 | 1.033 | 1.33 | +0.0903 | 10.66 | 0.237 / +0.374 [0.30, 0.45] | 1.58 | 0.083 / -0.122 | 0.038 / +0.016 |
| `d3_amp060_a25` | 0.543 | 2.479 | 0.86 | +0.0507 | 12.94 | 0.164 / +0.231 [0.13, 0.33] | 1.41 | 0.053 / -0.127 | 0.011 / -0.017 |

*(Figures: [fig1_mhd_spectra.png](figures/fig1_mhd_spectra.png), [fig2_trapped_time_fraction.png](figures/fig2_trapped_time_fraction.png), [fig3_ftrap_net_sweep.png](figures/fig3_ftrap_net_sweep.png), [fig4_boris_vs_gca.png](figures/fig4_boris_vs_gca.png), [fig5_entry_escape_causes.png](figures/fig5_entry_escape_causes.png), [fig6_sample_trajectory.png](figures/fig6_sample_trajectory.png), [fig7_efield_channels.png](figures/fig7_efield_channels.png), [fig8_revision_checks.png](figures/fig8_revision_checks.png).)*

### 3.2 Electric-Field Ablations, Resistivity ($\eta$), Hall ($d_i$), & Velocity Scans

| Run | $\langle\Delta K\rangle/K_0$ | C1 `tf` / $f_{\rm trap}^{\rm net}$ [95% CI] | C2 `tf` / $f_{\rm trap}^{\rm net}$ | C3 `tf` / $f_{\rm trap}^{\rm net}$ |
|---|---:|---|---|---|
| `d2_abl_ideal` ($E_{\rm ideal}$ only) | 0.0045 | 0.032 / +0.305 [0.16, 0.65] | 0.105 / +0.227 | 0.028 / +0.339 |
| `d2_abl_nores` ($E_{\rm ideal}+E_{\rm Hall}$) | 0.0056 | 0.033 / +0.345 [0.20, 0.66] | 0.105 / +0.172 | 0.028 / +0.293 |
| `d2_abl_nohall` ($E_{\rm ideal}+E_{\rm res}$) | 0.0132 | 0.033 / +0.097 [0.05, 0.16] | 0.105 / +0.175 | 0.027 / +0.111 |
| `d2_param_eta3e4_a400` ($\eta=3\times 10^{-4}$) | 0.0078 | 0.035 / +0.300 [0.19, 0.49] | 0.127 / +0.169 | 0.029 / +0.171 |
| `d2_param_eta25e4_a400` ($\eta=2.5\times 10^{-3}$) | 0.0546 | 0.025 / +0.017 [0.00, 0.03] | 0.091 / +0.207 | 0.028 / +0.026 |
| `d2_param_di000_a400` ($d_i=0$) | 0.0129 | 0.034 / +0.146 [0.09, 0.22] | 0.168 / +0.315 | 0.028 / +0.133 |
| `d2_param_di012_a400` ($d_i=0.12$) | 0.0184 | 0.033 / +0.098 [0.05, 0.15] | 0.104 / +0.161 | 0.028 / +0.068 |
| `d2_match_v5_a200` ($\rho_{e0}/\ell_J=0.125$) | 0.0284 | 0.006 / +0.011 [-0.02, 0.04] | 0.116 / +0.138 | 0.022 / -0.013 |
| `d2_match_v20_a800` ($\rho_{e0}/\ell_J=0.127$) | 0.0113 | 0.069 / +0.287 [0.18, 0.48] | 0.114 / +0.255 | 0.033 / +0.054 |
| `d3_abl_ideal` ($E_{\rm ideal}$ only) | 0.0189 | 0.132 / +0.323 [0.21, 0.46] | 0.367 / +0.257 | 0.041 / +0.205 |
| `d3_abl_nores` ($E_{\rm ideal}+E_{\rm Hall}$) | 0.0181 | 0.131 / +0.130 [-0.04, 0.26] | 0.365 / -0.285 | 0.040 / +0.206 |
| `d3_param_eta6e4_a400` ($\eta=6\times 10^{-4}$) | 0.0193 | 0.138 / +0.223 [0.08, 0.37] | 0.360 / -0.328 | 0.042 / +0.121 |
| `d3_param_eta5e3_a400` ($\eta=5\times 10^{-3}$) | 0.0314 | 0.125 / +0.099 [0.02, 0.18] | 0.370 / +0.175 | 0.040 / +0.030 |
| `d3_param_di000_a400` ($d_i=0$) | 0.0203 | 0.144 / +0.185 [0.07, 0.31] | 0.366 / +0.425 | 0.042 / +0.055 |

### 3.3 Convergence & Threshold-Sensitivity Tables

| Axis | Run | $\langle\Delta K\rangle/K_0$ | C1 `tf` / $f_{\rm trap}^{\rm net}$ [95% CI] | C2 `tf` / $f_{\rm trap}^{\rm net}$ | C3 `tf` / $f_{\rm trap}^{\rm net}$ |
|---|---|---:|---|---|---|
| 2.5D grid (`Jrms=1.564,1.599,1.607`) | `d2_gconv_n64` | 0.0148 | 0.036 / 0.153 [0.09, 0.22] | 0.161 / 0.258 | 0.028 / 0.077 |
| 2.5D grid (headline) | `d2_gconv_n128` | 0.0137 | 0.033 / 0.155 [0.09, 0.23] | 0.106 / 0.146 | 0.028 / 0.093 |
| 2.5D grid (+1 finer) | `d2_gconv_n256` | 0.0138 | 0.032 / 0.140 [0.08, 0.21] | 0.089 / 0.120 | 0.028 / 0.099 |
| 2.5D `d_theta` | `0.2 / 0.1 / 0.05 / 0.025` | `0.0138/0.0137/0.0134/0.0135` | `0.145 / 0.155 / 0.159 / 0.148` | `0.127 / 0.146 / 0.140 / 0.143` | `0.043 / 0.093 / 0.096 / 0.049` |
| 2.5D `dt_frame` | `0.10 / 0.05 / 0.025` | `0.0136/0.0137/0.0137` | `0.164 / 0.155 / 0.142` | `0.179 / 0.146 / 0.168` | `0.078 / 0.093 / 0.068` |
| 2.5D `n_part` | `1024 / 4096 / 8192 / 16384` | `0.0175/0.0137/0.0133/0.0146` | `0.045 / 0.155 / 0.167 / 0.158` | `0.218 / 0.146 / 0.167 / 0.176` | `0.010 / 0.093 / 0.092 / 0.102` |
| 2.5D `c/v_A` (`n_part=2048`) | `40 / 100 / 300` | `0.0130/0.0137/0.0136` | `0.095 / 0.063 / 0.086` | `0.142 / 0.182 / 0.215` | `-0.126 / 0.070 / 0.109` |
| 2.5D seeds (`n_part=4096`) | `42 / 101 / 202` | `0.0137/0.0139/0.0111` | `0.155 / 0.045 / 0.170` | `0.146 / 0.114 / 0.215` | `0.093 / 0.168 / 0.082` |
| 3D grid (`Jrms=1.020,1.031`) | `d3_gconv_n32` | 0.0215 | 0.127 / 0.193 [0.08, 0.31] | 0.367 / -0.006 | 0.042 / 0.129 |
| 3D grid (headline) | `d3_amp030_a400` | 0.0213 | 0.132 / 0.265 [0.15, 0.40] | 0.364 / -0.197 | 0.041 / 0.157 |
| 3D `d_theta` | `d3_conv_dth0.05` | 0.0218 | 0.133 / 0.201 [0.09, 0.33] | 0.365 / -0.160 | 0.041 / 0.125 |
| 3D `n_part` (+1 larger) | `d3_conv_np4096` | 0.0225 | 0.132 / 0.213 [0.14, 0.29] | 0.358 / -0.076 | 0.040 / 0.141 |
| 3D seeds (`42 / 101 / 202`) | `42 / 101 / 202` | `0.0213 / 0.0244 / 0.0248` | `0.265 / 0.300 / 0.228` | `-0.197 / 0.186 / -0.046` | `0.157 / 0.062 / 0.096` |

*Threshold sensitivity (`d2_n128_db030, N_e=2048` baseline `C1 tf=0.032, f=0.063`):* varying `R_thr` across `1.00..1.10` at `nb=2` gives `tf=0.035..0.021, f=0.078..0.052`; raising `nb=4` cuts `tf=0.002, f=0.006` (requiring 4 full reversals inside $3\,\tau_A$); varying `C2 tau_min` `0.05..0.50` shifts `tf=0.217..0.082, f=0.440..0.142`; varying `C3 (W, C_thr)` shifts `tf=0.012..0.053, f=-0.220..0.157`. On 3D (`d3_n64_db030`): `nb=4, R=1.02` gives `tf=0.032, f=0.097 [0.035, 0.175]` ($3.0\times$ enhancement), `nb=2, R=1.10` gives `tf=0.098, f=0.150 [0.065, 0.256]`, and `C3 C_thr=0.40` gives `tf=0.073, f=0.226 [0.096, 0.371]`.

*(Note on 3D grid resolution: `d3_n64_db030` matches `d3_n32_db030` to $1.1\%$ in `J_rms`, $1.0\%$ in `ell_J`, $0.04\%$ in `b_rms`, and drops $2{,}200\times$ by $k=20$ and $2.5\times 10^5\times$ by $k=30$. An attempted `N=128^3` run at `dt=0.015` blew up at $t=0.54$ due to nonlinear Hall-whistler CFL scaling $\propto k_{\max}^2 d_i b_{\max}$; this is reported transparently as a scope limitation. Meanwhile, `d3_n64_db060` has spectral dynamic range $60\times$ at $k=20$ (`slope_4_12=-2.15, slope_8_20=-2.46`), mildly dissipation-limited.)*

### 3.4 Time-Controlled Entry vs. Escape Current-Density Audit

Full 42-run table in [entry_escape_time_controlled.csv](data/entry_escape_time_controlled.csv) (visualized in [fig8_revision_checks.png](figures/fig8_revision_checks.png)a). Positive rank-biserial $r$ denotes `escape > entry`. `J_rel` is the event-window maximum of $|\mathbf{J}(t)|/J_{\rm rms}(t)$; `J_loc_rel` is the instantaneous value $|\mathbf{J}(t_{\rm ev})|/J_{\rm rms}(t_{\rm ev})$; $r_{\rm strat}, p_{\rm strat}$ are from $0.5\,\tau_A$-binned time-stratified Mann–Whitney (van Elteren) tests on `J_rel`; $p_{\rm Wilc}$ is the paired-episode Wilcoxon signed-rank test on `J_rel`.

| Run | $n_{\rm ep}$ | Med $t_{\rm en} / t_{\rm es}$ | Raw $|\mathbf{J}|$ $r$ ($p$) | `J_rel` $r$ ($p$) | `J_loc_rel` $r$ ($p$) | Time-strat $r_{\rm strat}$ ($p$) | Paired $p_{\rm Wilc}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `d2_amp030_a400` (s42) | 260 | 2.01 / 3.77 | +0.292 (8.4e-9) | -0.016 (0.75) | -0.089 (0.079) | -0.013 (0.90) | 0.28 |
| `d2_seed101_a400` (s101) | 278 | 2.13 / 3.84 | +0.307 (3.9e-10) | +0.059 (0.23) | -0.004 (0.94) | -0.142 (0.12) | 0.10 |
| `d2_seed202_a400` (s202) | 297 | 2.12 / 3.81 | +0.341 (6.9e-13) | +0.075 (0.11) | -0.033 (0.49) | +0.300 (0.012) | 0.20 |
| `d2_abl_ideal` ($E_\parallel=0$) | 253 | 2.04 / 3.77 | +0.322 (3.9e-10) | +0.005 (0.92) | -0.044 (0.39) | +0.081 (0.43) | 0.69 |
| `d2_abl_nores` ($E_\parallel=0$) | 255 | 2.02 / 3.81 | +0.302 (3.5e-9) | -0.027 (0.60) | -0.066 (0.20) | +0.086 (0.42) | 0.15 |
| `d2_amp060_a400` ($\delta B_0=0.6$) | 1412 | 2.16 / 3.82 | +0.173 (1.8e-15) | +0.031 (0.15) | +0.013 (0.54) | -0.078 (6.7e-3) | 0.037 |
| `d2_late_a400` (s42 `[4.5,7.5]`) | 145 | 5.01 / 6.73 | +0.156 (0.022) | +0.136 (0.045) | +0.086 (0.21) | +0.316 (0.036) | 0.021 |
| `d2_late_nores` (s42 `[4.5,7.5]`) | 148 | 5.08 / 6.79 | +0.159 (0.018) | +0.142 (0.035) | +0.120 (0.075) | +0.417 (7.4e-3) | 6.3e-3 |
| `d2_late_s101_a400` (`[4.5,7.5]`) | 235 | 5.12 / 6.84 | -0.096 (0.073) | -0.045 (0.40) | -0.056 (0.30) | +0.089 (0.43) | 0.13 |
| `d2_late_s202_a400` (`[4.5,7.5]`) | 166 | 5.16 / 6.80 | -0.030 (0.63) | +0.011 (0.86) | -0.058 (0.36) | -0.071 (0.56) | 0.72 |
| `d3_amp030_a400` (s42) | 559 | 2.05 / 3.48 | +0.091 (8.7e-3) | -0.028 (0.42) | -0.046 (0.19) | -0.153 (6.4e-3) | 0.40 |
| `d3_seed101_a400` (s101) | 553 | 1.99 / 3.42 | +0.170 (1.1e-6) | +0.014 (0.69) | +0.004 (0.91) | +0.032 (0.57) | 0.41 |
| `d3_abl_ideal` ($E_\parallel=0$) | 560 | 2.04 / 3.41 | +0.086 (0.012) | -0.029 (0.39) | -0.058 (0.093) | -0.138 (0.015) | 0.55 |
| `d3_abl_nores` ($E_\parallel=0$) | 553 | 2.05 / 3.44 | +0.125 (3.2e-4) | +0.008 (0.82) | -0.018 (0.61) | -0.146 (0.012) | 0.62 |
| `d3_amp060_a400` ($\delta B_0=0.6$) | 1183 | 1.95 / 3.52 | +0.144 (1.3e-9) | +0.093 (8.6e-5) | +0.051 (0.031) | +0.017 (0.62) | 4.0e-4 |

### 3.5 Magnetic-Energy Evolution, Multi-Window / Multi-Seed Checks, and Initial-Alfvén-Ratio Comparisons

Full 32-run table in [eb_evolution_windows.csv](data/eb_evolution_windows.csv) (visualized in [fig8_revision_checks.png](figures/fig8_revision_checks.png)b–c). All runs use $\alpha_e=400, v_0=10\,v_A, \tilde{c}=100$. `f_dec` is the fraction of diagnostic steps inside $[t_0, t_1]$ with $\dot{E}_b < 0$; $\langle\mathcal{S}_B\rangle = \langle \dot{E}_b + \eta J_{\rm rms}^2\rangle = \langle \mathbf{B}\mathbf{B}:\nabla\mathbf{u}\rangle$.

| Run / Test | Window $[t_0, t_1]$ | $t_{\rm peak}$ | $\Delta E_b$ (`f_dec`) | $\langle\mathcal{S}_B\rangle$ | $\langle b_{\rm rms}\rangle / \langle J_{\rm rms}\rangle$ | $\max\|\Delta\mu_E/\mu_E\|$ | C1 `tf` / $f_{\rm trap}^{\rm net}$ [95% CI] |
|---|---|---:|---:|---:|---:|---:|---|
| `d2_win_00_215` (s42 grow) | `[0.0, 2.15]` | 2.15 | +0.00498 (0.00) | +0.00317 | 0.310 / 1.034 | 0.053 | 0.024 / +0.201 [0.129, 0.322] |
| `d2_win_00_215_nores` | `[0.0, 2.15]` | 2.15 | +0.00498 (0.00) | +0.00317 | 0.310 / 1.034 | 0.053 | 0.025 / +0.261 [0.157, 0.453] |
| `d2_win_00_30` (s42 early $T=3$) | `[0.0, 3.00]` | 2.15 | +0.00436 (0.28) | +0.00260 | 0.312 / 1.171 | 0.072 | 0.039 / +0.178 [0.122, 0.254] |
| `d2_amp030_a400` (s42 base) | `[1.5, 4.50]` | 2.15 | -0.00261 (0.77) | +0.00125 | 0.313 / 1.599 | 0.097 | 0.033 / +0.155 [0.091, 0.229] |
| `d2_abl_nores` (s42 base, $E_\parallel=0$) | `[1.5, 4.50]` | 2.15 | -0.00261 (0.77) | +0.00125 | 0.313 / 1.599 | 0.098 | 0.033 / +0.345 [0.197, 0.664] |
| `d2_win_22_52` (s42 post-peak) | `[2.2, 5.20]` | 2.15 | -0.00446 (1.00) | +0.00101 | 0.310 / 1.757 | 0.107 | 0.030 / +0.139 [0.090, 0.203] |
| `d2_win_22_52_nores` | `[2.2, 5.20]` | 2.15 | -0.00446 (1.00) | +0.00101 | 0.310 / 1.757 | 0.111 | 0.028 / +0.269 [0.124, 0.575] |
| `d2_late_a400` (s42 late) | `[4.5, 7.50]` | 2.15 | -0.00710 (1.00) | +0.00069 | 0.295 / 1.954 | 0.109 | 0.018 / +0.010 [-0.025, 0.048] |
| `d2_late_nores` (s42 late, $E_\parallel=0$) | `[4.5, 7.50]` | 2.15 | -0.00710 (1.00) | +0.00069 | 0.295 / 1.954 | 0.114 | 0.019 / -0.010 [-0.115, 0.075] |
| `d2_seed101_a400` (s101 base) | `[1.5, 4.50]` | 2.55 | -0.00352 (0.63) | +0.00140 | 0.324 / 1.752 | 0.107 | 0.033 / +0.045 [-0.006, 0.103] |
| `d2_win22_s101_a400` (s101 post-peak) | `[2.2, 5.20]` | 2.55 | -0.00893 (0.88) | -0.00013 | 0.319 / 1.887 | 0.117 | 0.035 / +0.084 [0.041, 0.137] |
| `d2_late_s101_a400` (s101 late) | `[4.5, 7.50]` | 2.55 | -0.01063 (1.00) | -0.00073 | 0.291 / 1.874 | 0.114 | 0.030 / +0.122 [0.069, 0.190] |
| `d2_late_s101_nores` (s101 late, $E_\parallel=0$) | `[4.5, 7.50]` | 2.55 | -0.01063 (1.00) | -0.00073 | 0.291 / 1.874 | 0.119 | 0.028 / +0.128 [0.035, 0.229] |
| `d2_seed202_a400` (s202 base) | `[1.5, 4.50]` | 2.95 | +0.00102 (0.52) | +0.00234 | 0.320 / 1.545 | 0.091 | 0.038 / +0.170 [0.103, 0.265] |
| `d2_win22_s202_a400` (s202 post-peak) | `[2.2, 5.20]` | 2.95 | -0.00312 (0.76) | +0.00131 | 0.319 / 1.711 | 0.098 | 0.037 / +0.184 [0.130, 0.264] |
| `d2_late_s202_a400` (s202 late) | `[4.5, 7.50]` | 2.95 | -0.00758 (1.00) | +0.00023 | 0.304 / 1.855 | 0.107 | 0.020 / +0.028 [-0.002, 0.060] |
| `d2_late_s202_nores` (s202 late, $E_\parallel=0$) | `[4.5, 7.50]` | 2.95 | -0.00758 (1.00) | +0.00023 | 0.304 / 1.855 | 0.112 | 0.021 / +0.013 [-0.045, 0.069] |
| `d2_grow_Eb_a400` (`db=0.18, du=0.60`) | `[1.5, 4.50]` | 4.50 | +0.02133 (0.00) | +0.01423 | 0.310 / 2.955 | 0.319 | 0.038 / +0.009 [-0.035, 0.050] |
| `d2_grow_Eb_nores` (`E_par=0`) | `[1.5, 4.50]` | 4.50 | +0.02133 (0.00) | +0.01423 | 0.310 / 2.955 | 0.296 | 0.038 / +0.025 [-0.115, 0.143] |
| `d2_decay_Eb_a400` (`db=0.38, du=0.10`) | `[1.5, 4.50]` | 0.05 | -0.01230 (1.00) | -0.00289 | 0.318 / 1.261 | 0.068 | 0.028 / +0.231 [0.167, 0.316] |
| `d2_decay_Eb_nores` (`E_par=0`) | `[1.5, 4.50]` | 0.05 | -0.01230 (1.00) | -0.00289 | 0.318 / 1.261 | 0.069 | 0.030 / +0.393 [0.288, 0.586] |
| `d2_grow_Jmatch_a400` (`db=0.24, du=0.42, k=[2,4]`) | `[1.5, 4.50]` | 3.65 | +0.00899 (0.27) | +0.00685 | 0.311 / 2.135 | 0.147 | 0.032 / +0.039 [0.002, 0.079] |
| `d2_grow_Jmatch_nores` (`E_par=0`) | `[1.5, 4.50]` | 3.65 | +0.00899 (0.27) | +0.00685 | 0.311 / 2.135 | 0.149 | 0.034 / +0.196 [0.065, 0.426] |
| `d2_decay_Jmatch_a400` (`db=0.37, du=0.12, k=[4,5]`) | `[1.5, 4.50]` | 0.00 | -0.01008 (1.00) | +0.00004 | 0.316 / 2.069 | 0.122 | 0.056 / +0.117 [0.068, 0.174] |
| `d2_decay_Jmatch_nores` (`E_par=0`) | `[1.5, 4.50]` | 0.00 | -0.01008 (1.00) | +0.00004 | 0.316 / 2.069 | 0.127 | 0.058 / +0.303 [0.204, 0.436] |
| `d2_amp060_a400` (2.5D $\delta B_0=0.60$) | `[1.5, 4.50]` | 1.30 | -0.03860 (1.00) | +0.00494 | 0.617 / 4.694 | 4.028 | 0.144 / +0.208 [0.165, 0.249] |
| `d3_amp030_a400` (3D s42 base) | `[1.5, 3.96]` | 1.10 | -0.00341 (0.61) | +0.00088 | 0.284 / 1.031 | 0.129 | 0.132 / +0.265 [0.147, 0.399] |

---

## 4. Literature Comparison & Open Items

Only papers directly fetched and opened are cited:
- **Trotta, Franci, Burgess & Hellinger (2020)**, *ApJ* 894, 136 (`arXiv:1910.11935`): 2D hybrid-PIC + test electrons at $B_{\rm rms}/B_0 = 0.06, 0.24$; qualitatively separates fast curvature-drift trapped acceleration from slower stochastic open-orbit heating, flagging 2D confinement as a key caveat. **New here:** exact $f_{\rm trap}^{\rm net}$ & gross $W_\pm$, full $(\delta B/B_0, \rho_{e0}/\ell_J)$ map, 2.5D **and 3D**, multi-criterion sensitivity, GCA breakdown, and time-controlled entry/escape diagnostics.
- **Mora, Bacchini & Keppens (2026)**, *A&A* 706, A32 (`arXiv:2510.18742`): 2.5D ideal-MHD KHI looptop + energy-conserving GCA electrons; reports dominant $W_{\nabla B}^\perp$ for large-pitch-angle bouncing electrons, flagging 2D confinement as a major artifact. **New here:** quantifies exact trapped-vs-open fraction, compares $W_{\nabla B}^\perp$ vs $W_{\rm curv}$ for trapped vs open orbits, drops GCA in favor of full-orbit Boris to resolve $\rho_{e0}/\ell_J \gtrsim 0.1$ scattering/escape, and compares 2.5D vs 3D.
- **Wang et al. (2026)**, *JGR Space Physics* (`arXiv:2605.29244`, preprint for `doi:10.1029/2026JA035124`; Wiley DOI 403): MMS magnetotail statistical study finding bidirectional $\mathbf{J}\cdot\mathbf{E}$ exchange with small net positive bias, Fermi $>$ betatron $> J_\parallel E_\parallel$, without Lagrangian confinement histories. **New here:** Lagrangian trajectory-resolved version showing net/gross $\sim 10^{-3}$ and exact trapped/open partitions.
- **Svenningsson, Pusztai, Steinvall & Fülöp (2026)** (`arXiv:2611.32922`): Full-PIC ion-cyclotron magnetic dips trapping electrons, driving butterfly eVDFs and whistlers that scatter and heat electrons. **Still open:** our test-electron Hall-MHD model omits this self-consistent electron-kinetic feedback loop.
- **Verscharen et al. (2026)**, *Space Sci. Rev.* 222:51 (`doi:10.1007/s11214-026-01303-9`): Review framing the open question of trapping, de-trapping, and energization fractions in tangled fields.

**Explicitly still open:**
1. The physical interactions causing electrons to become trapped and to escape (our time-controlled current-density audit finds no robust escape-vs-entry excess across baseline regimes).
2. Self-consistent kinetic feedback (whistler generation by trapped butterfly eVDFs as in `arXiv:2611.32922`, KAW Landau damping, and $d_e$-scale reconnection microphysics).
3. Compressible Hall-MHD / hybrid-PIC turbulence with electron-pressure-gradient $E_\parallel = -\nabla_\parallel p_e/(ne)$ and self-consistent mirror modes.
4. High-$\mathrm{Re}/\mathrm{Rm}$ 3D turbulence ($N\ge 128^3\text{--}512^3$) in driven steady state over $t \gg 10\,\tau_A$ (especially to resolve $\delta B_0=0.60$ inertial range and $f_{\rm trap}$ convergence across extended time windows).

---

## 5. Reproduction Commands

All source files—including `fft.hpp`, `hall_mhd.cpp`, `test_electrons.cpp`, `run_sweep.py`, `run_revision_checks.py`, `make_report_assets.py`, and `analyze.py`—are contained in this folder. Both C++ binaries compile cleanly with zero warnings directly from this folder:

```bash
g++ -O3 -march=native -std=c++17 -fopenmp -Wall -Wextra hall_mhd.cpp -o hall_mhd
g++ -O3 -march=native -std=c++17 -fopenmp -Wall -Wextra test_electrons.cpp -o test_electrons
```

To reproduce the time-controlled entry/escape audit (Table 3.4), the magnetic-energy evolution / multi-window / multi-seed / initial-Alfvén-ratio comparisons (Table 3.5), and Figures 5 and 8:

```bash
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 run_revision_checks.py all   # runs 2.5D & 3D checks and updates data/ and figures/fig5,fig8
```

To reproduce the full amplitude × gyroradius sweep, GCA comparison, convergence, and sensitivity tables (Tables 3.1–3.3):

```bash
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 run_sweep.py d2
python3 run_sweep.py d3
python3 make_report_assets.py
```
