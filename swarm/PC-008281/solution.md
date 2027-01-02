# Energy Supply to Slow Modes in Rotating Turbulence Without a Condensate (PC-008281)

## 1. Executive Summary

We investigate what nonlinear triadic interactions supply horizontal kinetic energy $E_{2D,h}(k_\perp)$ to the vertically invariant ($k_z = 0$) slow manifold in strictly 3D-forced ($k_z \neq 0$ only), triply periodic incompressible rotating turbulence when a box-scale 2D condensate ($k_\perp = 1$) is absent—either suppressed by large-scale damping (uniform linear Ekman drag, low-$k_\perp$ Ekman drag, or $k_\perp^{-4}$ hypoviscosity) or during undamped pre-condensate transient growth from pure 3D wave turbulence—across forcing Rossby numbers $Ro_\epsilon = (\epsilon k_f^2)^{1/3}/(2\Omega) \in [0.0182, 0.2904]$ ($\Omega \in \{5, 10, 20, 40, 80\}$), a non-rotating DNS baseline ($\Omega = 10^{-5}$, $Ro_\epsilon = 1.45\times 10^5$), and resolutions $64^3 \to 96^3 \to 128^3$.

Combining **25 direct numerical simulations** (the 23 runs from the prior dataset plus 2 extended stationary-window integrations at $\Omega = 40$ and $80$; compiled C + FFTW3 + OpenMP pseudospectral solver with exact Coriolis/dissipation integrating-factor RK3 and exact helical triadic diagnostics verified to $\le 1.0\times 10^{-14}$) with an **exact analytical broadened wave-kinetic (EDQNM) closure** and **detuning-independent (no-resonance) closure baselines** evaluated on the exact DNS spectra, we establish four quantitative findings—while **explicitly restricting our detuning conclusion** to what the data and baseline comparisons actually demonstrate:

1. **Two-stage helical channel mechanism (spontaneous 3D–3D wave beating $\to$ induced homochiral negative eddy viscosity + opposing heterochiral extraction):**
   - Exact helical projection of the triadic transfer $T_{3D\to 2D,h}(\mathbf{k}_\perp)$ into a distributed slow spectrum yields a closed-form broadened wave-kinetic equation (Section 2) with exact Gibbs detailed balance ($<3\times 10^{-16}$) and exact Greenspan/Waleffe vanishing at $\Delta\omega = 0$ ($0.000$ to machine precision).
   - It separates into two competing processes:
     - **Spontaneous 3D–3D wave beating** ($\propto E_{3D}(\mathbf{p}) E_{3D}(\mathbf{q})$, strictly positive for *both* homochiral and heterochiral triads), which requires no pre-existing 2D flow; and
     - **Induced 2D–3D wave scattering** ($\propto E_h(\mathbf{k}_\perp) E_{3D}$), which acts as a **helicity-conserving negative eddy viscosity** ($>0$, proportional to $-\partial_p [p E_{3D}(p)]$) in the **homochiral** channel ($s_p = s_q$) and as a **positive eddy drag** ($<0$) in the **heterochiral** channel ($s_p = -s_q$).
   - **Aggregate heterochiral sign reversal in undamped pre-condensate transients:** In our 4-run undamped pre-condensate transient ensemble (`trans_om10_s1/s2`, `trans_om20_s1/s2`, $E_{k1}/E_{2D,h} \le 0.020$), early growth (aggregate $E_{2D,h} = 0.005\text{–}0.011 \ll E_{3D}$) exhibits **positive aggregate transfer in both channels** ($f_{\text{hom}} = +0.724\pm 0.112$, $f_{\text{het}} = +0.276$ at $\Omega=10$; $f_{\text{hom}} = +0.771\pm 0.073$, $f_{\text{het}} = +0.229$ at $\Omega=20$), showing that spontaneous 3D–3D beating initiates the slow spectrum. As aggregate $E_{2D,h}$ grows to $0.028\text{–}0.125$ (mid-to-late transient, still pre-condensate with $E_{k1}/E_{2D,h} = 0.007\text{–}0.019$), aggregate heterochiral transfer **reverses sign to negative** ($f_{\text{het}} = -0.250 \to -0.325$ at $\Omega=10$; $-0.157 \to -0.259$ at $\Omega=20$) while induced homochiral transfer carries $>100\%$ of the net supply ($f_{\text{hom}} = 1.250 \to 1.325$ and $1.157 \to 1.259$). This observed sign reversal is an aggregate channel result qualitatively consistent with the spontaneous-vs.-induced competition in Section 2.2; the simplified single-triad sign criterion $E_h(\mathbf{k}_\perp) \gtrless E_{3D}(\mathbf{p})$ of Section 2.3 holds only in the scale-separated ($k_\perp \ll p \approx q$), equal-wave-energy ($E_{3D}(\mathbf{p}) \approx E_{3D}(\mathbf{q})$) approximation and is not tested as a quantitative modal threshold here.
   - In all 18 damped rotating condensate-free runs with established slow modes ($E_{2D,h} \ge 0.045$: uniform Ekman drag, low-$k$ Ekman drag, $k_\perp^{-4}$ hypoviscosity, pure Laplacian viscosity at $\Omega=10$, $k_f = 9$), **homochiral 3D–3D–2D triads of all detunings supply $101.4\%\text{–}196.6\%$ of the net $3D\to 2D$ horizontal input** ($103.2\%\text{–}196.6\%$ across the 16 earlier runs; $104.2\%\text{–}196.6\%$ across the original $\Omega=5\text{–}40$ dataset), partially offset by heterochiral forward extraction ($-1.4\%\text{ to }-96.6\%$), which is progressively quenched by rotation ($|f_{\text{het}}|$ drops from $0.287 \to 0.198 \to 0.146 \to 0.074$ [stationary `om40_ekman_N64_stat`; $0.098$ ramping, $0.032$ growth-inclusive `om40_ekman_N64_ss`] $\to 0.014$ [post-growth `om80_ekman_N64_stat`; $0.077$ growth-inclusive `om80_ekman_N64_ss`] under Ekman drag across $\Omega = 5\text{–}80$ and $0.966 \to 0.520 \to 0.195 \to 0.042$ under hypoviscosity across $\Omega = 5\text{–}40$). In the weak-slow-mode pure-Laplacian $\Omega = 40$ control (`om40_lapl_N64`, aggregate $E_{2D,h} = 0.0075 \ll E_{3D} = 0.823$), spontaneous 3D–3D beating dominates in the closure (`f_spont = 0.726`), keeping aggregate transfer positive in both channels over the averaging window ($f_{\text{hom}} = +91.2\%$, $f_{\text{het}} = +8.8\%$), an aggregate result qualitatively consistent with the low-slow-energy regime of Section 2.2 (rather than a modal test of the scale-separated, equal-wave-energy sign criterion of Section 2.3). By contrast, in our non-rotating DNS baseline (`om0_ekman_N64`, $\Omega = 10^{-5}$), $E_{2D,h} = 0.0143 \approx E_{2D,v} = 0.0146$, $T_{3D\to 2D,h}/\epsilon = 2.5\%$, and heterochiral transfer is net *positive* ($f_{\text{het}} = +0.425$, carrying forward-cascade transfer into $k_\perp \ge k_f$).

2. **Detuning distribution vs. no-resonance baselines (why a high share in $|\Delta\omega| \le 0.1(2\Omega)$ does not by itself show dynamical resonance, and where detuning suppression actually operates):**
   - **Empirical detuning shares:** Using the discrete logarithmic detuning bins of `rot_dns.c`, the nominal $|\Delta\omega| \le 0.10(2\Omega)$ cutoff sums bins up to exact upper edge $|\Delta\omega| \le 0.0949(2\Omega) \approx 0.095(2\Omega)$ (and the nominal $\le 0.05(2\Omega)$ cutoff sums up to $0.0458(2\Omega)$). Over the $\Omega = 5\text{–}40$ ($Ro_\epsilon \in [0.0363, 0.2904]$) dataset, triads in $|\Delta\omega| \le 0.095(2\Omega)$ carry **$81.6\%\text{–}101.1\%$ of net $T_{3D\to 2D,h}$ across all uniform-Ekman runs** (**$83.4\%\text{–}101.1\%$** across hyperviscous uniform-Ekman runs, including **$86.7\%$** in both growth-inclusive `om40_ekman_N64_ss` and stationary `om40_ekman_N64_stat`; **$81.6\%$** in `om10_lapl_N64` and **$84.3\%$** in `om40_lapl_N64`), **$75.1\%\text{–}155.0\%$ under hypoviscosity**, and **$92.8\%\text{–}102.5\%$ in mid/late undamped transients** (and **$87.2\%$** in post-growth `om80_ekman_N64_stat` vs. **$102.7\%$** in growth-inclusive `om80_ekman_N64_ss`, giving $81.6\%\text{–}102.7\%$ across all rotating uniform-Ekman runs; values $>100\%$ occur because heterochiral triads at larger detuning are net negative).
   - **Why this does NOT by itself establish dynamical near-resonance inside the homochiral channel:**
     - Because $|\Delta\omega|/(2\Omega) = |p_z||s_p/p - s_q/q|$ depends only on triad geometry, applying our closure kernel to the exact DNS spectra with a **detuning-independent constant weight** (`NoRes_const`, Section 4.2) already puts **$65.5\%$** ($\Omega=5$) and **$82.9\%\text{–}86.5\%$** ($\Omega=10\text{–}40$, $64^3$ hyperviscous $k_f=7$ uniform-Ekman sweep, including **$83.2\%$** in `om40_ekman_N64_ss` and **$83.5\%$** in stationary `om40_ekman_N64_stat`; $81.9\%\text{–}86.5\%$ including $96^3/128^3$, $67.7\%$ vs. DNS $72.4\%$ for `om10_lapl_N64`, and $69.6\%$ vs. DNS $71.3\%$ for $k_f=9$) of homochiral transfer within $|\Delta\omega| \le 0.095(2\Omega)$, close to the DNS homochiral shares (**$64.8\%$** and **$77.1\%\text{–}88.0\%$**, **$84.0\%$** in `om40_ekman_N64_ss`, **$80.7\%$** in `om40_ekman_N64_stat`); under hypoviscosity, `NoRes_const` puts **$82.1\%\text{–}95.2\%$** inside the band, *exceeding* DNS (**$72.1\%\text{–}79.6\%$**). Likewise, the non-rotating DNS baseline (`om0_ekman_N64`) already places **$62.2\%$** of homochiral transfer inside geometric $|p_z||1/p - 1/q| \le 0.095$ (vs. **$63.9\%$** for `NoRes_const`).
     - Tighter and rotation-tightening cutoffs do **not** capture the supply: across the original $\Omega=5\text{–}40$ uniform-Ekman runs, only **$38.1\%\text{–}55.3\%$** of net transfer lies in the $|\Delta\omega| \le 0.05(2\Omega)$ bin ($0.0458(2\Omega)$; **$55.8\%$** in `om40_ekman_N64_ss`, **$54.0\%$** in stationary `om40_ekman_N64_stat`, **$65.7\%$** in `om40_lapl_N64`, **$70.4\%$** in `om80_ekman_N64_ss`, **$58.9\%$** in `om80_ekman_N64_stat`), and against the measured wave decorrelation rate $\Gamma_{\text{DNS}}$ the captured fraction **drops with rotation**—at $Ro_\epsilon = 0.0363$, only **$3.8\%$ / $11.6\%$ / $31.1\%$** lies within $1 / 2 / 3\,\Gamma_{\text{DNS}}$ in `om40_ekman_N64` (**$12.0\%$ / $37.4\%$ / $55.8\%$** in `om40_ekman_N64_ss`, **$16.1\%$ / $44.9\%$ / $61.5\%$** in stationary `om40_ekman_N64_stat` where higher $E_{2D,h}=0.60$ increases sweeping $\Gamma_{\text{DNS}}$, and **$6.5\%$ / $20.2\%$ / $33.2\%$** in pure-Laplacian `om40_lapl_N64`), dropping further at $Ro_\epsilon = 0.0182$ to **$0.4\%$ / $4.0\%$ / $9.0\%$** (`om80_ekman_N64_ss`) and **$0.5\%$ / $3.6\%$ / $8.6\%$** (`om80_ekman_N64_stat`).
     - Consequently, we **do not** claim that dynamically near-resonant triads ($|\Delta\omega| \lesssim \Gamma_{\text{DNS}}$) account for the slow-mode energy supply over the Rossby range studied; rather, the data show that the net supply is carried by homochiral triads sitting mostly at $|\Delta\omega| \le 0.1(2\Omega)$ (with geometric scale separation $k_\perp < p, q$ placing most homochiral transfer there whenever $E_{2D,h}$ is established).
   - **Two genuine dynamical detuning effects isolated against the no-resonance baselines (Section 4.2):**
     - **Inter-channel heterochiral quenching (decisive at all $\Omega \ge 5$):** Removing frequency detuning from the closure weight (`NoRes_const` or `NoRes_invG` with $\Delta\omega = 0$ in the Lorentzian denominator) leaves large-detuning heterochiral extraction ($x_{50,\text{het}} = 1.12\text{–}1.46$) unsuppressed, yielding $T_{\text{het}}/T_{\text{hom}} = -1.12\text{ to }-8.08$ (`NoRes_const`) and $-1.95\text{ to }-14.65$ (`NoRes_invG`) and reversing the net $3D\to 2D$ transfer to **negative** on all 18 established-slow-mode damped rotating runs (and inflating positive spontaneous heterochiral beating by $65\times$ in weak-$E_{2D,h}$ `om40_lapl_N64`, from $+0.096$ to $+6.24/+6.45$). In DNS and resonant EDQNM, detuning suppression cuts off high-detuning heterochiral triads by $>50\times$ above $0.5(2\Omega)$, quenching $|T_{\text{het}}/T_{\text{hom}}|$ ($0.223 \to 0.031\text{–}0.090 \to 0.014\text{–}0.071$ Ekman across $\Omega=5\text{–}80$; $0.491 \to 0.040$ hypo across $\Omega=5\text{–}40$) and compressing surviving heterochiral extraction toward smaller $|\Delta\omega|/(2\Omega)$—thereby enabling positive net $3D\to 2D$ supply.
     - **Onset of intra-homochiral detuning narrowing at small $Ro_\epsilon$:** Normalizing DNS homochiral transfer bin-by-bin by `NoRes_const` measures the effective detuning filter $R_{\text{hom}}(x)$: flat ($\approx 0.94\text{–}1.04$) across $x \le 0.20$ at $\Omega=5\text{–}10$, mildly rolling off at $\Omega=20$ ($0.82$ in $[0.10, 0.20]$), clearly rolling off at $\Omega=40$ ($1.00 \to 0.74 \to 0.59 \to 0.37$ in `om40_ekman`, $1.00 \to 0.77 \to 0.51 \to 0.33$ in `om40_ekman_N64_ss`, $1.00 \to 0.78 \to 0.56 \to 0.39$ in stationary `om40_ekman_N64_stat`), strongly narrowing at $\Omega=80$ ($1.00 \to 0.69 \to 0.36 \to 0.12$ in `om80_ekman_N64_ss`, lifting `HOM <= 0.046` to **$65.4\%$** vs. **$44.0\%$** `NoRes_const`; and $1.00 \to 0.53 \to 0.25 \to 0.14$ in post-growth `om80_ekman_N64_stat`, lifting `HOM <= 0.046` to **$58.1\%$** vs. **$35.3\%$** `NoRes_const`, $x_{50,\text{hom}} = 0.039$ vs. $0.061$), and narrowing **$6\times$** in weak-$E_{2D,h}$ pure-Laplacian `om40_lapl_N64` where spontaneous beating lacks scale-separation masking (`HOM <= 0.046` = **$72.1\%$** vs. **$18.0\%$** `NoRes_const`, $x_{50,\text{hom}} = 0.029$ vs. $0.172$, $R_{\text{hom}} = 1.00 \to 0.34 \to 0.11 \to 0.053$). Even at $\Omega = 80$ and in `om40_lapl_N64`, however, the Greenspan–Waleffe coupling zero $(p-q)^2 \propto \Delta\omega_{\text{hom}}^2$ suppresses $|\Delta\omega_{\text{hom}}| \ll \Gamma$, keeping $\Delta\omega_{50} = 4.0\text{–}7.8\,\Gamma_{\text{DNS}}$ far above $\Gamma_{\text{DNS}}$.

3. **Nonlocal injection directly into inverse-cascade scales coexisting with 2D–2D inverse transfer:**
   - Rather than injecting exclusively locally at $k_\perp \approx k_f$, **$73.5\%\text{–}96.9\%$** of $T_{3D\to 2D,h}$ at $Ro_\epsilon \le 0.145$ (hyperviscous) enters directly at $k_\perp < k_f$ (including $91.1\%$ in `om40_ekman_N64_stat` and $84.4\%$ in `om80_ekman_N64_stat`, with **$50\%\text{–}87\%$** from strictly scale-nonlocal triads $k_\perp < \frac{1}{2}\min(p,q)$ across established-slow-mode hyperviscous $k_f=7$ damped $\Omega = 10, 20, 80$ runs and `om40_ekman_N64_ss/stat`), while 2D–2D horizontal interactions simultaneously carry a negative inverse-cascade flux $\Pi_{2D\to 2D,h}(k_\perp)$ peaking at $10\%\text{–}34\%$ of $T_{3D\to 2D,h}$ in $\Omega = 10, 20$ Ekman and hypoviscosity/low-$k$ runs (and $2\%\text{–}19\%$ at $\Omega = 40, 80$ Ekman) and supplying $53.7\%\text{–}77.7\%$ of $k_\perp = 1$ energy in $\Omega = 10, 20, 80$ Ekman runs ($65.9\%$ $64^3$, $58.2\%$ $96^3$, $71.8\%$ $128^3$, $69.8\%$ `om20_ekman`, $77.7\%$ `om80_ekman_N64_ss`, $53.7\%$ `om80_ekman_N64_stat`; $30.9\%$ `om40_ekman`, $36.8\%$ `om40_ekman_N64_ss`, $17.6\%$ `om40_ekman_N64_stat`; $-2.4\%$ `om5_ekman`) and $86.0\%\text{–}98.7\%$ under hypoviscosity/low-$k$ Ekman ($86.0\%$ `om5_hypo`, $96.0\%\text{–}98.7\%$ `om10..40_hypo`, $95.1\%$ `om10_eklow`).

4. **Zero-free-parameter analytical closure comparison (full-window growth-inclusive vs. recomputed stationary intervals):**
   - Evaluating the broadened wave-kinetic (EDQNM) formula with the standard textbook Galilean-invariant eddy-damping constant $\lambda = 0.36$ on the exact DNS discrete lattice and time-averaged spectra predicts $T_{3D\to 2D,h}^{\text{th}}/T_{3D\to 2D,h}^{\text{DNS}} = 0.61\text{–}0.71$ across hyperviscous $k_f=7$ uniform-Ekman runs at $Ro_\epsilon = 0.073\text{–}0.290$ ($0.518$ Laplacian, $0.579$ $k_f=9$).
   - At $Ro_\epsilon = 0.0363$ ($\Omega = 40$), the original extended window `om40_ekman_N64_ss` ($t \in [13.50, 24.00]$, where quarter-mean $E_{2D,h}$ rises from $0.422$ in Q1 to $0.584$ in Q4, `ss_res = 13.1%`) yields a **full-window estimate including growth of `0.760`** (homochiral `0.804`, `GDNS_ratio = 0.873`; vs. `0.916` in shorter ramping `om40_ekman_N64`, `1.082` [homochiral `0.961`] in pure-Laplacian `om40_lapl_N64`, and `0.928` under hypoviscosity). Continuing the same seed to a **demonstrably stationary 22.5-time-unit interval** (`om40_ekman_N64_stat`, $t \in [22.50, 45.00]$, 101 snapshots, quarter-mean $E_{2D,h} = 0.587, 0.601, 0.600, 0.600$, `ss_res = 2.4%`) yields **`0.741`** (homochiral **`0.758`**, `GDNS_ratio = 0.807`).
   - At $Ro_\epsilon = 0.0182$ ($\Omega = 80$), the original window `om80_ekman_N64_ss` ($t \in [11.25, 18.00]$, which includes Q1 rapid growth from $E_{2D,h}=0.342$ to $0.515$ in Q2 and Q1 $T_{3D\to 2D} = 0.262$ vs. $0.145\text{–}0.155$ in Q2–Q4, `ss_res = 11.5%`) yields a **full-window estimate including growth of `0.973`** (homochiral `0.949`, `GDNS_ratio = 0.979`). Continuing the same seed over the **post-growth 21.0-time-unit interval** (`om80_ekman_N64_stat`, $t \in [13.50, 34.50]$, 113 snapshots, Q1 growth removed, `ss_res = 4.7%` within $0.75\sigma$ of zero, oscillatory quarter-mean $E_{2D,h} = 0.496, 0.493, 0.538, 0.556$ with $T_{3D\to 2D} = 0.148, 0.188, 0.201, 0.148$) removes the growth-burst upward bias and yields **`0.854`** (homochiral **`0.887`**, `GDNS_ratio = 0.825`). In the condensate control (`om10_cond_N64`), EDQNM gives `0.985`. For comparison, using the raw Eulerian autocorrelation rate $\Gamma_{\text{DNS}}$ directly (`GDNS_ratio`) yields $0.981$ at $\Omega \approx 0$, $0.807$ (`om40_ekman_N64_stat`) / $0.873$ (`om40_ekman_N64_ss`, $1.071$ pure Laplacian), $0.825$ (`om80_ekman_N64_stat`) / $0.979$ (`om80_ekman_N64_ss`), $0.92\text{–}1.02$ in weak-$E_{2D,h}$ undamped transients, and $0.40\text{–}1.18$ across original $\Omega=5\text{–}40$ Ekman runs, but degrades to $-0.07/-0.36$ in high-$E_{2D,h}$ `om5/10_hypo` runs due to Eulerian sweeping (§4.1).

---

## 2. Analytical Derivation: Broadened Wave-Kinetic Theory for a Distributed 2D Slow Spectrum

### 2.1 Exact Helical Basis and Triadic Transfer into $E_{2D,h}(\mathbf{k}_\perp)$

Consider incompressible Navier–Stokes in a triply periodic cube $[0, 2\pi]^3$ rotating at $\mathbf{\Omega} = \Omega\hat{\mathbf{e}}_z$:
$$
\partial_t \mathbf{u} + \boldsymbol{\omega} \times \mathbf{u} + 2\mathbf{\Omega} \times \mathbf{u} = -\nabla P + \mathbf{f}_{3D} + \mathbf{D}[\mathbf{u}], \qquad \nabla\cdot\mathbf{u} = 0,
$$
where $\boldsymbol{\omega} = \nabla\times\mathbf{u}$ and $\hat{\mathbf{f}}_{3D}(\mathbf{k}) \equiv 0$ whenever $k_z = 0$. For each nonzero wavevector $\mathbf{k} = (k_x, k_y, k_z)$ with $k = |\mathbf{k}|$ and $k_\perp = \sqrt{k_x^2 + k_y^2}$, define the right-handed Craya–Herring frame:
$$
\mathbf{e}_1(\mathbf{k}) = \frac{(-k_y, k_x, 0)}{k_\perp}, \qquad \mathbf{e}_2(\mathbf{k}) = \frac{(-k_x k_z, -k_y k_z, k_\perp^2)}{k k_\perp} \quad (k_\perp > 0),
$$
with $\mathbf{e}_1(0,0,k_z) = \mathrm{sgn}(k_z)\hat{\mathbf{e}}_x$, $\mathbf{e}_2(0,0,k_z) = \hat{\mathbf{e}}_y$. Defining the helical basis ($s \in \{+1, -1\}$)
$$
\mathbf{h}^s(\mathbf{k}) = \frac{\mathbf{e}_2(\mathbf{k}) - i s\,\mathbf{e}_1(\mathbf{k})}{\sqrt{2}},
$$
gives exact curl eigenvalues $i\mathbf{k}\times\mathbf{h}^s(\mathbf{k}) = s k\,\mathbf{h}^s(\mathbf{k})$, parity $\mathbf{h}^s(-\mathbf{k}) = \mathbf{h}^{s*}(\mathbf{k}) = \mathbf{h}^{-s}(\mathbf{k})$, reality $a_{-\mathbf{k}}^s = (a_{\mathbf{k}}^s)^*$ for $\hat{\mathbf{u}}(\mathbf{k}) = \sum_{s=\pm} a_{\mathbf{k}}^s \mathbf{h}^s(\mathbf{k})$, and exact Coriolis eigenfrequencies
$$
\mathcal{P}_{\mathbf{k}}\!\left(2\mathbf{\Omega}\times\mathbf{h}^s(\mathbf{k})\right) = -i\omega_{\mathbf{k}}^s\,\mathbf{h}^s(\mathbf{k}), \qquad \omega_{\mathbf{k}}^s = 2 s \Omega \frac{k_z}{k}.
$$

On the $k_z = 0$ slow manifold ($\omega_{\mathbf{k}}^s = 0$), $\mathbf{e}_1(\mathbf{k}_\perp,0)$ is purely horizontal and solenoidal while $\mathbf{e}_2(\mathbf{k}_\perp,0) = \hat{\mathbf{e}}_z$ is purely vertical:
$$
\hat{\mathbf{u}}(\mathbf{k}_\perp, 0) = u_h(\mathbf{k}_\perp)\mathbf{e}_1(\mathbf{k}_\perp,0) + u_z(\mathbf{k}_\perp)\hat{\mathbf{e}}_z, \qquad E_{2D,h} = \frac{1}{2}\sum_{\mathbf{k}_\perp \neq 0} |u_h(\mathbf{k}_\perp)|^2.
$$
Because 2D–2D coupling involving $u_z$ cannot force $u_h$ (for $k_z = p_z = q_z = 0$, $u_z \partial_z \mathbf{u} = 0$ and $(\mathbf{u}_{2D,h}\cdot\nabla)(u_z\hat{\mathbf{e}}_z) \parallel \hat{\mathbf{e}}_z \perp \mathbf{e}_1$), the exact nonlinear energy transfer into $E_{2D,h}(\mathbf{k}_\perp)$ splits cleanly into $T_{\text{tot},2D,h}(\mathbf{k}_\perp) = T_{2D\to 2D,h}(\mathbf{k}_\perp) + T_{3D\to 2D,h}(\mathbf{k}_\perp)$. Using the symmetrized Lamb vector, the exact 3D–3D–2D triadic transfer into $u_h(\mathbf{k}_\perp)$ is:
$$
T_{3D\to 2D,h}(\mathbf{k}_\perp) = \sum_{\substack{\mathbf{p}+\mathbf{q}=\mathbf{k}\\ p_z = -q_z \neq 0}} \sum_{s_p, s_q} \mathcal{T}_h(\mathbf{k}; \mathbf{p}, s_p; \mathbf{q}, s_q),
$$
$$
\mathcal{T}_h(\mathbf{k}; \mathbf{p}, s_p; \mathbf{q}, s_q) = -\frac{1}{2}(s_p p - s_q q)\,\mathrm{Re}\!\left[ u_h^*(\mathbf{k}_\perp)\,a_{\mathbf{p}}^{s_p} a_{\mathbf{q}}^{s_q}\, C_h(\mathbf{k}; \mathbf{p}, s_p; \mathbf{q}, s_q) \right],
$$
where $C_h \equiv \mathbf{e}_1(\mathbf{k})\cdot(\mathbf{h}^{s_p}(\mathbf{p})\times\mathbf{h}^{s_q}(\mathbf{q}))$ and $C_z \equiv \hat{\mathbf{e}}_z\cdot(\mathbf{h}^{s_p}(\mathbf{p})\times\mathbf{h}^{s_q}(\mathbf{q}))$.

**Exact resonant vanishing (Greenspan/Waleffe theorem):** The triad frequency detuning is
$$
\Delta\omega(\mathbf{p}, s_p; \mathbf{q}, s_q) = |\omega_{\mathbf{p}}^{s_p} + \omega_{\mathbf{q}}^{s_q}| = 2\Omega |p_z| \left|\frac{s_p}{p} - \frac{s_q}{q}\right|.
$$
Note that the dimensionless detuning ratio $x \equiv \Delta\omega / (2\Omega) = |p_z| |s_p/p - s_q/q|$ depends **only on triad geometry and chiralities**, independent of $\Omega$. Since $p_z \neq 0$, exact resonance $\Delta\omega = 0$ occurs if and only if $s_p = s_q$ and $p = q$, on which $(s_p p - s_q q) = s_p(p-q) \equiv 0$, so $\mathcal{T}_h \equiv 0$ identically for every exactly resonant triad.

### 2.2 Exact Triad Vertices and Broadened Wave-Kinetic (EDQNM) Closure

For an isolated unordered triad $\{\mathbf{k}=(\mathbf{k}_\perp,0), \mathbf{p}, \mathbf{q}=\mathbf{k}-\mathbf{p}\}$ with $u_z(\mathbf{k})=0$, the exact Navier–Stokes amplitude equations are:
$$
\partial_t u_h(\mathbf{k}) = A\,a_{\mathbf{p}}^{s_p} a_{\mathbf{q}}^{s_q} - \gamma_{\mathbf{k}} u_h(\mathbf{k}), \qquad
\partial_t a_{\mathbf{p}}^{s_p} = (i\omega_{\mathbf{p}}^{s_p} - \gamma_{\mathbf{p}}) a_{\mathbf{p}}^{s_p} + B\,u_h(\mathbf{k}) a_{\mathbf{q}}^{s_q*}, \qquad
\partial_t a_{\mathbf{q}}^{s_q} = (i\omega_{\mathbf{q}}^{s_q} - \gamma_{\mathbf{q}}) a_{\mathbf{q}}^{s_q} + C\,u_h(\mathbf{k}) a_{\mathbf{p}}^{s_p*},
$$
with exact vertices
$$
A = -(s_p p - s_q q) C_h, \qquad B = i k_\perp C_z^* - s_q q C_h^*, \qquad C = -i k_\perp C_z^* + s_p p C_h^*,
$$
satisfying exact detailed energy conservation $A + B^* + C^* \equiv 0$. Using $g_\pm \equiv \mathbf{h}^{\pm*}(\mathbf{k})\cdot(\mathbf{h}^{s_p}(\mathbf{p})\times\mathbf{h}^{s_q}(\mathbf{q})) = (C_z \pm i C_h)/\sqrt{2}$ and the triangle identity $|g_{s_k}|^2 = \frac{Q^2}{8 k_\perp^2 p^2 q^2}(s_k k_\perp + s_p p + s_q q)^2$ (with $Q = |\mathbf{p}\times\mathbf{q}| = |\mathbf{k}\times\mathbf{p}|$), we obtain the exact geometric identity:
$$
\mathrm{Re}\!\left(i k_\perp C_z^* C_h\right) = \frac{1}{2}k_\perp\!\left(|g_+|^2 - |g_-|^2\right) = \frac{Q^2}{4 p^2 q^2}(s_p p + s_q q) \equiv R_{\mathbf{k}\mathbf{p}\mathbf{q}}^{s_p s_q}.
$$
Meanwhile, $\mathrm{Im}(i k_\perp C_z^* C_h) = k_\perp \mathrm{Re}(C_z^* C_h)$ is strictly **odd** under horizontal reflection of $\mathbf{p}_\perp$ across $\mathbf{k}_\perp$ (which leaves $p_\perp, |p_z|, q_\perp, |q_z|, \Delta\omega, |C_h|^2$, and $R$ invariant). Hence in any statistically axisymmetric, reflection-symmetric rotating turbulent flow ($E_{3D}^+(\mathbf{p}) = E_{3D}^-(\mathbf{p}) = E_{3D}(p_\perp, |p_z|)$, $\langle u_h^* u_z \rangle = 0$), the dispersive $\frac{\Delta\omega}{\Gamma^2 + \Delta\omega^2}$ term **cancels identically**, leaving a purely Lorentzian broadened wave-kinetic equation for the modal energy $E_h(\mathbf{k}_\perp) = \frac{1}{2}\langle |u_h(\mathbf{k}_\perp)|^2\rangle$:
$$
T_{3D\to 2D,h}^{\text{kin}}(\mathbf{k}_\perp) = \sum_{\substack{\mathbf{p}+\mathbf{q}=\mathbf{k}\\ p_z = -q_z \neq 0}} \sum_{s_p, s_q} \theta_{\mathbf{k}\mathbf{p}\mathbf{q}} \Big[
\underbrace{(s_p p - s_q q)^2 |C_h|^2 E_{3D}(\mathbf{p}) E_{3D}(\mathbf{q})}_{\text{Spontaneous 3D--3D beating } (\ge 0)}
+ \underbrace{E_h(\mathbf{k})(s_p p - s_q q)\Big\{ (s_q q |C_h|^2 - R) E_{3D}(\mathbf{q}) - (s_p p |C_h|^2 - R) E_{3D}(\mathbf{p}) \Big\}}_{\text{Induced 2D--3D scattering}} \Big],
$$
with the Lorentzian triad interaction time
$$
\theta_{\mathbf{k}\mathbf{p}\mathbf{q}} = \frac{2\Gamma_{\mathbf{k}\mathbf{p}\mathbf{q}}}{\Gamma_{\mathbf{k}\mathbf{p}\mathbf{q}}^2 + \Delta\omega^2}, \qquad \Gamma_{\mathbf{k}\mathbf{p}\mathbf{q}} = \eta_{\mathbf{k}} + \eta_{\mathbf{p}} + \eta_{\mathbf{q}}.
$$
To separate purely geometric/spectral localization in $x = \Delta\omega/(2\Omega)$ from dynamical frequency-detuning suppression, we compare $\theta_{\mathbf{k}\mathbf{p}\mathbf{q}}$ directly against two **detuning-independent (no-resonance) closure baselines** evaluated on the exact same DNS spectra while still binning by $x = |p_z||s_p/p - s_q/q|$:
- **`NoRes_const`:** $\theta_{\mathbf{k}\mathbf{p}\mathbf{q}} \to \text{const}$ (pure geometric + spectral kernel weight, independent of both $\Gamma$ and $\Delta\omega$);
- **`NoRes_invG`:** $\theta_{\mathbf{k}\mathbf{p}\mathbf{q}} \to 2/\Gamma_{\mathbf{k}\mathbf{p}\mathbf{q}}$ (setting $\Delta\omega = 0$ in the Lorentzian denominator while preserving the exact eddy-damping timescale).

All three kernels satisfy exact Gibbs detailed balance ($E_h = E_{3D} = T = \text{const} \implies T^{\text{kin}} \equiv 0$ to $\le 3.1\times 10^{-16}$) and exact $\Delta\omega = 0$ vanishing ($0.000$) in `edqnm_theory.py`.

### 2.3 Three Analytical Predictions Tested Against DNS

In the scale-separated regime $k_\perp \ll p \approx q$:
1. **Homochiral channel ($s_p = s_q = s$):** $|C_h|^2 \to (\mathbf{e}_1(\mathbf{k})\cdot\hat{\mathbf{p}})^2 = O(1)$ while $R = O(k_\perp^2/p) \ll p|C_h|^2$, giving:
   $$
   T_{\text{hom}}^{\text{kin}}(\mathbf{k}; \mathbf{p}, \mathbf{q}) \approx \frac{2\Gamma}{\Gamma^2 + \Delta\omega_{\text{hom}}^2} (p - q)^2 (\mathbf{e}_1(\mathbf{k})\cdot\hat{\mathbf{p}})^2 \left[ E_{3D}(\mathbf{p})^2 + E_h(\mathbf{k}) \left(-\frac{\partial}{\partial p}\big[p E_{3D}(\mathbf{p})\big]\right) \right].
   $$
   Both spontaneous beating ($E_{3D}^2 > 0$) and induced scattering ($-\partial_p[p E_{3D}] > 0$ for any 3D spectrum steeper than $E_{3D}(p) \propto p^{-1}$) **reinforce positively**, generalizing Gomé & Frishman's (`arXiv:2509.18323`, `arXiv:2512.05253`) single-sign-helicity inverse mechanism from a monochromatic condensate to every wavenumber $\mathbf{k}_\perp$ of a broadband slow spectrum.
2. **Heterochiral channel ($s_p = -s_q = s$):** Setting $s_p = -s_q = s$ and $\tilde{R} \equiv s R = \frac{Q^2}{4 p^2 q^2}(p - q)$ in the exact Section 2.2 kernel yields the full two-wave single-triad heterochiral transfer:
   $$
   T_{\text{het}}^{\text{kin}}(\mathbf{k}; \mathbf{p}, \mathbf{q}) = \theta_{\mathbf{k}\mathbf{p}\mathbf{q}}\,(p+q)\Big\{ (p+q)|C_h|^2 E_{3D}(\mathbf{p}) E_{3D}(\mathbf{q}) - E_h(\mathbf{k})\Big[(p|C_h|^2 - \tilde{R}) E_{3D}(\mathbf{p}) + (q|C_h|^2 + \tilde{R}) E_{3D}(\mathbf{q})\Big] \Big\}.
   $$
   In the **scale-separated** ($k_\perp \ll p \approx q$, so $(s_p p - s_q q) = s(p+q) \approx 2sp$, $\Delta\omega_{\text{het}} \approx 2|\omega_{\mathbf{p}}| = 4\Omega|p_z|/p$, $|C_h|^2 = O(k_\perp^2/p^2)$, and $|\tilde{R}| = O(k_\perp^3/p^2) \ll p|C_h|^2$), **equal-wave-energy** ($E_{3D}(\mathbf{q}) \approx E_{3D}(\mathbf{p})$) approximation, this simplifies to:
   $$
   T_{\text{het}}^{\text{kin}}(\mathbf{k}; \mathbf{p}, \mathbf{q}) \approx \frac{2\Gamma}{\Gamma^2 + (2\omega_{\mathbf{p}})^2} \, 4 p^2 |C_h|^2 E_{3D}(\mathbf{p}) \Big[ E_{3D}(\mathbf{p}) - E_h(\mathbf{k}) \Big].
   $$
   This predicts: (i) **within the scale-separated, equal-wave-energy approximation**, a single-triad sign criterion in which $T_{\text{het}}^{\text{kin}} > 0$ when $E_h(\mathbf{k}_\perp) < E_{3D}(\mathbf{p})$ and $T_{\text{het}}^{\text{kin}} < 0$ when $E_h(\mathbf{k}_\perp) > E_{3D}(\mathbf{p})$—whereas outside that approximation (whenever $E_{3D}(\mathbf{p}) \neq E_{3D}(\mathbf{q})$, $k_\perp \not\ll p$, or summed over all coupled wave pairs $(\mathbf{p}, \mathbf{q})$), the sign depends on the full two-wave balance above (controlled by the $(p,q)$-weighted harmonic mean $(p+q)E_{3D}(\mathbf{p})E_{3D}(\mathbf{q})/[p E_{3D}(\mathbf{p}) + q E_{3D}(\mathbf{q})]$ plus the $\tilde{R}$ asymmetry) rather than a single $E_h = E_{3D}$ threshold (while qualitatively preserving positive spontaneous beating at sufficiently weak slow-mode energy and negative induced extraction once slow-mode energy grows); and (ii) **strong rotational quenching of heterochiral extraction**, because $(p+q)^2 \neq 0$ has no exact-resonance zero, so $\Gamma/(\Gamma^2 + \Delta\omega_{\text{het}}^2)$ immediately suppresses large-detuning heterochiral triads as soon as $4\Omega|p_z|/p \gtrsim \Gamma$, compressing the surviving extraction into the quasi-2D slow-wave layer $|p_z|/p \lesssim \Gamma/(4\Omega)$.
3. **Homochiral detuning regimes and Greenspan–Waleffe–Lorentzian cancellation:** Because $\Delta\omega_{\text{hom}} = 2\Omega |p_z| |p-q|/(pq) \le 2\Omega(|p_z|/p)(k_\perp/q) \equiv \Delta\omega_{\text{geom}}$, scale-separated homochiral triads already sit kinematically at $x = \Delta\omega_{\text{hom}}/(2\Omega) \lesssim 0.1$ even without resonance. Substituting $(p-q)^2 \propto \Delta\omega_{\text{hom}}^2$ gives:
   $$
   (p - q)^2 \frac{\Gamma}{\Gamma^2 + \Delta\omega_{\text{hom}}^2} = \left(\frac{p q}{2\Omega |p_z|}\right)^2 \frac{\Gamma\,\Delta\omega_{\text{hom}}^2}{\Gamma^2 + \Delta\omega_{\text{hom}}^2}.
   $$
   This yields two distinct predictions:
   - **Moderate rotation ($\Gamma \gtrsim \Delta\omega_{\text{geom}}$, e.g. $\Omega = 5\text{–}20$):** The Lorentzian denominator is near unity across the homochiral band, so $T_{\text{hom}}(x)$ tracks the **detuning-independent baseline** (`NoRes_const`); a high share in $x \le 0.1$ reflects triad geometry rather than dynamical resonance.
   - **Stronger rotation ($\Gamma < \Delta\omega_{\text{geom}}$, onset at $\Omega = 40$, clear at $\Omega = 80$):** The Lorentzian begins rolling off the upper homochiral tail relative to `NoRes_const` (narrowing $x_{50,\text{hom}}$ below the geometric baseline), **yet** the exact-resonance zero $(p-q)^2 \propto \Delta\omega_{\text{hom}}^2$ suppresses $|\Delta\omega_{\text{hom}}| \ll \Gamma$, preventing transfer from collapsing into $|\Delta\omega| \lesssim \Gamma_{\text{DNS}}$.

---

## 3. Numerical Method, Validation, and Convergence

### 3.1 Pseudospectral Solver and Exact Triadic Diagnostics (`rot_dns.c`)

We implemented a self-contained C + FFTW3 + OpenMP 3D rotating incompressible Navier–Stokes solver (`rot_dns.c`) in $[0, 2\pi]^3$ with:
- Strict spherical 2/3-dealiasing ($k \le k_{\max} = \lfloor (N-1)/3 \rfloor$: $k_{\max} = 21, 31, 42$ for $N = 64, 96, 128$).
- Exact linear propagator $E(\tau)\hat{\mathbf{u}}(\mathbf{k}) = e^{-d_{\mathbf{k}}\tau}[\cos(\omega_k\tau)\hat{\mathbf{u}}(\mathbf{k}) - \sin(\omega_k\tau)(\hat{\mathbf{k}}\times\hat{\mathbf{u}}(\mathbf{k}))]$ ($\omega_k = 2\Omega k_z/k$) combined with 3rd-order Kutta integrating-factor RK3 (IF-RK3), maintaining $4\Omega\Delta t \le 0.24\text{ rad}$ across all $\Omega \in [5, 80]$ to prevent wave phase aliasing.
- Strictly 3D stochastic white-in-time zero-helicity Gaussian forcing on $k_z \neq 0$, $|k - k_f| \le 0.5$ ($\epsilon = 0.5$, $k_f = 7.0$ [562 modes] and $k_f = 9.0$ [1074 modes]; zero forcing on $k_z = 0$).
- Baseline hyperviscosity $\nu_4 = 1.5\times 10^{-9}$ ($\nu_4 k^8 \le 2.5\times 10^{-3}$ for $k \le 6$, leaving the 2D inverse-cascade range nearly inviscid while decaying $E_{3D}(k_{\max})/E_{3D,\max}$ to $\sim 10^{-4}$ [$64^3$], $2.6\times 10^{-9}$ [$96^3$], and $2.1\times 10^{-13}$ [$128^3$]), plus a pure Laplacian viscosity control ($\nu = 5\times 10^{-3}, \nu_4 = 0$).
- Four large-scale damping configurations acting strictly on $k_z = 0$: uniform linear Ekman drag $d_{\text{LS}} = \gamma = 0.15$; hypoviscosity $d_{\text{LS}} = 4.0 k_\perp^{-4}$; low-$k$ Ekman drag $d_{\text{LS}} = 2.0$ for $k_\perp \le 2.5$; and zero large-scale damping (`none`) for both the 4-seed undamped pre-condensate transient ensemble and the condensate control.
- Exact snapshot-by-snapshot helical triadic transfer decomposition binning $\mathcal{T}_h(\mathbf{k}; \mathbf{p}, s_p; \mathbf{q}, s_q)$ across 64 detuning bins (bin 0: exact $\Delta\omega = 0$; bins 1–63: logarithmic in $x = \Delta\omega/(2\Omega) \in [10^{-4.5}, 10^{0.4}]$), chirality ($s_p = s_q$ vs $s_p = -s_q$), and scale locality ($k_\perp < 0.5\min(p,q)$ nonlocal, $0.5 \le k_\perp/\min(p,q) < 1$ mid, $k_\perp \ge \min(p,q)$ local), alongside exact 2D–2D horizontal flux $\Pi_{2D\to 2D,h}(k_\perp)$, box-scale energy fraction $E_{k1}/E_{2D,h}$ (unit-width $k_\perp = 1$ shell $|\mathbf{k}_\perp| < 1.5$, comprising $|\mathbf{k}_\perp| \in \{1, \sqrt{2}\}$), and interaction-picture 3D wave autocorrelation measuring $\Gamma_{\text{DNS}}$.
- **Exact discrete bin edges for cumulative detuning diagnostics:** In `rot_dns.c` and `analyze_runs.py`, cumulative fractions labeled `<= 0.05(2Ω)`, `<= 0.10(2Ω)`, `<= 0.20(2Ω)`, and `<= 0.25(2Ω)` sum all logarithmic bins whose upper edge satisfies the threshold—specifically bins $0\text{–}40$ ($x \le 0.04584$), bins $0\text{–}44$ ($x \le 0.09493 \approx 0.095$), bins $0\text{–}48$ ($x \le 0.19658$), and bins $0\text{–}49$ ($x \le 0.23582$). The non-rotating DNS baseline (`om0_ekman_N64`) sets $\Omega = 10^{-5}$ ($Ro_\epsilon = 1.45\times 10^5$, total Coriolis phase $< 5\times 10^{-4}\text{ rad}$), so the dynamics are physically non-rotating while `rot_dns.c` bins triads by the exact geometric ratio $x = |p_z||s_p/p - s_q/q|$.

### 3.2 Built-in Exact Verification Tests (`./rot_dns --selftest` and `edqnm_theory.py`)

| Test | Quantity Checked | Measured Error | Pass Criterion |
|---|---|---:|---|
| 1. Linear inertial-wave dispersion | Exact Beltrami wave ($s=+1$, $\Omega=17.3$, 100 steps) | $6.058 \times 10^{-15}$ | $< 10^{-12}$ PASS |
| 2. Inviscid conservation ($\nu=\alpha=\epsilon=0$) | $\Delta E/E_0$ ($\Delta t=2\times 10^{-4} \to 10^{-4}$), $\Delta H/H_0$ | $1.441 \times 10^{-12}$ (order $2.94$); $3.579 \times 10^{-13}$ | $< 10^{-11}$ PASS |
| 3a. Greenspan/Waleffe exact resonance | $\sum_{\Delta\omega = 0} |\mathcal{T}_h|$ (all 25 DNS runs + selftest) | $0.000 \times 10^{0}$ | $< 10^{-14}$ PASS |
| 3b. Triad sum vs pseudospectral transfer | $\max_{k_\perp} |T_{\text{hom}} + T_{\text{het}} - T_{3D\to 2D,\text{dir}}|$ | $2.22 \times 10^{-18}$ (selftest); $\le 1.01 \times 10^{-14}$ (all 25 runs) | $< 10^{-12}$ PASS |
| 4. Exact 2D–2D invariants | $|\sum T_{2D\to 2D,h}|$, $|\sum k_\perp^2 T_{2D\to 2D,h}|$ | $8.30 \times 10^{-20}$, $8.88 \times 10^{-19}$ | $< 10^{-12}$ PASS |
| 5. EDQNM & NoRes Gibbs detailed balance | $\max |T_{\text{spont}} + T_{\text{ind}}|/\max|T_{\text{spont}}|$ (EDQNM / `NoRes_const` / `NoRes_invG`) | $\le 2.84 \times 10^{-16}$ / $\le 2.03 \times 10^{-16}$ / $\le 3.12 \times 10^{-16}$ | $< 10^{-13}$ PASS |
| 6. Fused vs. separate kernel evaluator | Max abs diff between `eval_kinetic_and_baselines` and separate passes | $1.28 \times 10^{-15}$ | $< 10^{-14}$ PASS |

### 3.3 Resolution ($64^3 \to 96^3 \to 128^3$) and Timestep ($\Delta t \to \Delta t/2$) Convergence Table

Reference steady-state condensate-free case: $\Omega = 10$ ($Ro_\epsilon = 0.1452$), $k_f = 7$, $\epsilon = 0.5$, $\nu_4 = 1.5\times 10^{-9}$, uniform Ekman drag $\gamma = 0.15$. Higher resolutions ($96^3$, $128^3$) are initialized by exact spectral zero-padding of the converged steady-state velocity field and equilibrated before averaging. Uncertainties are 5-block / jackknife standard errors.

| Run | $N^3$ ($k_{\max}$) | $\Delta t$ | $E_{3D}(k_{\max})/E_{3D,\max}$ | $E_{3D}$ | $E_{2D,h}$ | $T_{3D\to 2D,h}$ | $D_{2D,h}$ | Steady Res. | $f_{\text{hom}}$ | $f_{\text{nonloc}}$ | $f(\le 0.046\cdot 2\Omega)$ | $f(\le 0.095\cdot 2\Omega)$ | $f_{\text{hom}}(\le 0.095)$ DNS / `NRc` | EDQNM $T^{\text{th}}/T^{\text{DNS}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `om10_ekman_N64_ss` | $64^3$ (21) | 0.004 | $1.78\times 10^{-4}$ | 0.7399 | 0.2932 | $0.1000 \pm 0.0019$ | 0.0967 | 3.4% | $1.198 \pm 0.005$ | $0.646 \pm 0.015$ | 0.516 | $0.924 \pm 0.006$ | 0.771 / 0.829 | 0.616 |
| `om10_ekman_N64_dt2` | $64^3$ (21) | 0.002 | $1.73\times 10^{-4}$ | 0.7439 | 0.2839 | $0.0932 \pm 0.0034$ | 0.0939 | 0.8% | $1.218 \pm 0.030$ | $0.676 \pm 0.021$ | 0.524 | $0.949 \pm 0.027$ | 0.779 / 0.827 | 0.652 |
| `om10_ekman_N96` | $96^3$ (31) | 0.004 | $2.60\times 10^{-9}$ | 0.7424 | 0.2842 | $0.0972 \pm 0.0026$ | 0.0941 | 3.3% | $1.185 \pm 0.028$ | $0.653 \pm 0.028$ | 0.518 | $0.914 \pm 0.032$ | 0.772 / 0.829 | 0.610 |
| `om10_ekman_N128` | $128^3$ (42) | 0.004 | $2.10\times 10^{-13}$ | 0.7438 | 0.2832 | $0.0872 \pm 0.0063$ | 0.0936 | 6.8% | $1.283 \pm 0.080$ | $0.682 \pm 0.045$ | 0.553 | $1.011 \pm 0.068$ | 0.788 / 0.819 | 0.659 |

All primary observables ($E_{3D}, E_{2D,h}, f_{\text{hom}}, f_{\text{nonloc}}, f(\le 0.046\cdot 2\Omega), f(\le 0.095\cdot 2\Omega)$, homochiral DNS vs. `NoRes_const` shares, and EDQNM ratios) agree within $1\text{–}1.5\sigma$ across $64^3 \to 96^3 \to 128^3$ and $\Delta t = 0.004 \to 0.002$, with the high-$k$ spectrum dropping by 13 decades at $128^3$ and steady-state 2D horizontal energy balance closing to $0.8\%\text{–}3.4\%$ ($6.8\%$ on the shorter 21-snapshot $128^3$ window, within $1.0\sigma$ of zero).

---

## 4. Main Quantitative Results Across Rossby Number, Baselines, Damping Laws, and Transients

### 4.1 Rossby-Number Sweep ($Ro_\epsilon = \infty \to 0.290 \to 0.0182$) Under Ekman Drag and Hypoviscosity

| Run | $\Omega$ | $Ro_\epsilon$ | $E_{2D,h}$ | $E_{k1}/E_{2D,h}$ | $T_{3D\to 2D}/\epsilon$ | Win. Res. | $-\Pi_{2D\to 2D}^{\text{peak}}/T$ | $T(k_\perp<k_f)/T$ | $f_{\text{hom}}$ | $f_{\text{het}}$ | $f_{\text{nonloc}}$ | $\Gamma_{\text{DNS}}$ | $\frac{\Delta\omega_{50}}{2\Omega}$ | $f(\le 0.046\cdot 2\Omega)$ | $f(\le 0.095\cdot 2\Omega)$ | $f(\le 1/2/3\,\Gamma_{\text{DNS}})$ | EDQNM $T^{\text{th}}/T^{\text{DNS}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `om0_ekman_N64` | $10^{-5}$ | $1.45\times 10^5$ | 0.014 | 0.017 | 2.5% | 0.2% | 1.2% | 14.7% | $0.575\pm 0.026$ | $+0.425$ | $0.042\pm 0.016$ | 2.635 | 0.1389 | 0.136 | $0.357\pm 0.006$ | — | 1.836 |
| `om5_ekman_N64` | 5 | 0.2904 | 0.045 | 0.012 | 5.0% | 1.2% | 4.4% | 45.1% | $1.287\pm 0.028$ | $-0.287$ | $0.263\pm 0.012$ | 2.251 | 0.0556 | 0.381 | $0.834\pm 0.032$ | 1.235 / 1.078 / 0.968 | 0.697 |
| `om10_ekman_N64_ss` | 10 | 0.1452 | 0.293 | 0.065 | 19.8% | 1.8% | 10.1% | 85.6% | $1.198\pm 0.005$ | $-0.198$ | $0.646\pm 0.015$ | 2.605 | 0.0445 | 0.516 | $0.924\pm 0.006$ | 1.021 / 1.132 / 1.072 | 0.616 |
| `om20_ekman_N64` | 20 | 0.0726 | 0.321 | 0.045 | 26.9% | 2.5% | 15.3% | 86.4% | $1.146\pm 0.021$ | $-0.146$ | $0.571\pm 0.059$ | 1.887 | 0.0466 | 0.492 | $0.905\pm 0.020$ | 0.492 / 0.807 / 1.054 | 0.708 |
| `om40_ekman_N64` | 40 | 0.0363 | 0.199 | 0.008 | 24.9% | 0.9% | 14.9% | 73.5% | $1.098\pm 0.017$ | $-0.098$ | $0.361\pm 0.072$ | 0.870 | 0.0434 | 0.541 | $0.966\pm 0.022$ | **0.038 / 0.116 / 0.311** | **0.916** |
| `om40_ekman_N64_ss` | 40 | 0.0363 | 0.510 | 0.073 | 35.6% | 2.1% | 7.3% | 89.3% | $1.032\pm 0.022$ | $-0.032$ | $0.644\pm 0.028$ | 1.392 | 0.0414 | 0.558 | $0.867\pm 0.019$ | **0.120 / 0.374 / 0.558** | **0.760**† |
| `om40_ekman_N64_stat` | 40 | 0.0363 | 0.597 | 0.012 | 35.7% | 2.6% | 1.9% | 91.1% | $1.074\pm 0.022$ | $-0.074$ | $0.684\pm 0.010$ | 1.628 | 0.0425 | 0.540 | $0.867\pm 0.014$ | **0.161 / 0.449 / 0.615** | **0.741** |
| `om80_ekman_N64_ss` | 80 | 0.0182 | 0.485 | 0.066 | 34.3% | 1.5% | 19.0% | 82.8% | $1.077\pm 0.036$ | $-0.077$ | $0.513\pm 0.038$ | 0.803 | 0.0332 | 0.704 | $1.027\pm 0.036$ | **0.004 / 0.040 / 0.090** | **0.973**† |
| `om80_ekman_N64_stat` | 80 | 0.0182 | 0.520 | 0.043 | 33.6% | 3.5% | 5.8% | 84.4% | $1.014\pm 0.053$ | $-0.014$ | $0.498\pm 0.035$ | 0.784 | 0.0383 | 0.589 | $0.872\pm 0.047$ | **0.005 / 0.036 / 0.086** | **0.854** |
| `om5_hypo_N64_ss` | 5 | 0.2904 | 0.201 | 0.003 | 7.4% | 0.4% | 19.6% | 70.1% | $1.966\pm 0.036$ | $-0.966$ | $0.833\pm 0.016$ | 3.035 | 0.0312 | 0.836 | $1.550\pm 0.019$ | 1.824 / 1.357 / 1.232 | 0.620 |
| `om10_hypo_N64_ss` | 10 | 0.1452 | 1.443 | 0.002 | 26.7% | 3.0% | 14.5% | 93.6% | $1.520\pm 0.017$ | $-0.520$ | $0.762\pm 0.020$ | 4.621 | 0.0351 | 0.678 | $1.210\pm 0.011$ | 1.466 / 1.280 / 1.211 | 0.804 |
| `om20_hypo_N64_ss` | 20 | 0.0726 | 1.684 | 0.002 | 37.8% | 3.1% | 18.4% | 96.9% | $1.195\pm 0.025$ | $-0.195$ | $0.739\pm 0.018$ | 4.105 | 0.0441 | 0.521 | $0.934\pm 0.022$ | 0.934 / 1.169 / 1.137 | **1.060** |
| `om40_hypo_N64_ss` | 40 | 0.0363 | 1.966 | 0.001 | 46.8% | 4.9% | 8.1% | 89.5% | $1.042\pm 0.026$ | $-0.042$ | $0.532\pm 0.014$ | 3.593 | 0.0563 | 0.423 | $0.751\pm 0.020$ | **0.348 / 0.659 / 0.833** | **0.928** |

*†Note on stationarity, growth within averaging windows, and recomputed stationary intervals:* Exact finite-window 2D horizontal energy balance $|dE_{2D,h}/dt - (\overline{T}_{3D\to 2D,h} - \overline{D}_{2D,h})|/\overline{T}_{3D\to 2D,h}$ closes to $0.2\%\text{–}4.9\%$ across all 13 runs above. Flat statistical steady state over the full averaging window is demonstrated in `om0_ekman_N64` (`ss_res = 0.07%`, $E_{2D,h}$ Q1–Q4: $0.0148, 0.0139, 0.0144, 0.0142$), the $\Omega = 10$ uniform-Ekman convergence runs (`ss_res = 0.8%–6.8%` across $64^3, \Delta t/2, 96^3, 128^3$, $E_{2D,h}$ Q1–Q4 within $\pm 5\%$), and the newly extended `om40_ekman_N64_stat` run below, with mild residual drift in `om5_ekman_N64` (`ss_res = 8.0%`, $E_{2D,h}$ Q1–Q4: $0.0362 \to 0.0447 \to 0.0477 \to 0.0509$). **By contrast, both prior extended high-$\Omega$ runs (`om40_ekman_N64_ss` and `om80_ekman_N64_ss`, despite the `_ss` run-name suffix) include slow-mode growth within their averaging windows, so their `0.760`† and `0.973`† EDQNM ratios are full-window estimates that include growth:**
- In `om40_ekman_N64_ss` ($t \in [13.50, 24.00]$, `ss_res = 13.1%`), quarter-mean $E_{2D,h}$ rises monotonically from **$0.422$ (Q1) $\to 0.476$ (Q2) $\to 0.552$ (Q3) $\to 0.584$ (Q4)** (full-window mean $0.510$, $E_{3D}$ falling $1.141 \to 0.931$, $D_{2D,h}$ rising $0.134 \to 0.181$; only Q4 approaches a plateau with $D_{2D,h} = 0.181$ vs. $T = 0.184$). Continuing the same seed (`seed=310`) to **`om40_ekman_N64_stat`** ($t \in [22.50, 45.00]$, 101 snapshots, 6.75 Ekman damping times) achieves flat stationarity: quarter-mean $E_{2D,h} = \mathbf{0.587, 0.601, 0.600, 0.600}$ (H1/H2 $= 0.594 / 0.600$), $E_{3D} = 0.929, 0.946, 0.911, 0.924$, $T_{3D\to 2D} = 0.1805 \pm 0.0039$ vs. $D_{2D,h} = 0.1849$ (**`ss_res = 2.4%`**, $1.1\sigma$ from zero; $E_{k1}/E_{2D,h} = 0.012$), shifting the EDQNM ratio modestly from `0.760`† to **`0.741`** (homochiral `0.758`, `GDNS_ratio = 0.807`) while leaving `NoRes_const` matching (`80.7%` vs. `83.5%`), narrow-linewidth failure (`16.1%` within $\Gamma_{\text{DNS}}$), and intra-homochiral rolloff (`1.000 -> 0.776 -> 0.562 -> 0.394`) intact.
- In `om80_ekman_N64_ss` ($t \in [11.25, 18.00]$, `ss_res = 11.5%`), Q1 captures the end of rapid slow-mode growth ($E_{2D,h}$ rises from $0.342$ at $t=11.25$, Q1 mean **$0.438$**, to **$0.515$** in Q2 before drifting to **$0.503$** and **$0.483$**, while $T_{3D\to 2D}$ starts elevated at **$0.262$** in Q1 vs. Q1 $D_{2D,h} = 0.153$ and drops to **$0.155, 0.145, 0.145$** in Q2–Q4; H1/H2 $T_{3D\to 2D} = 0.208/0.145$). Continuing the same seed (`seed=308`) over the post-growth interval **`om80_ekman_N64_stat`** ($t \in [13.50, 34.50]$, 113 snapshots, 6.3 Ekman damping times) eliminates the Q1 growth burst and reduces `ss_res` to **`4.7%`** ($T_{3D\to 2D} = 0.1710 \pm 0.0102$ vs. $D_{2D,h} = 0.1634$, $0.75\sigma$ from zero; H1/H2 $T_{3D\to 2D} = 0.168/0.174$, $f(\le 0.095) = 0.873/0.871$; $E_{3D}$ Q1–Q4 $= 1.504, 1.587, 1.510, 1.519$; $E_{k1}/E_{2D,h} = 0.043$), while exhibiting modest low-frequency slow-mode fluctuation (quarter-mean $E_{2D,h} = 0.496, 0.493, 0.538, 0.556$, dipping to $0.466$ near $t=19.4$ and peaking at $0.569$ near $t=31.1$ before averaging $0.553$ over $t \in [27.0, 34.5]$ as Q4 $T = 0.148 < D = 0.173$). Removing the Q1 growth burst removes the ~14% upward bias in the closure ratio, bringing EDQNM from `0.973`† to **`0.854`** (homochiral `0.887`, `GDNS_ratio = 0.825`).
- Likewise, `om10_lapl_N64` (`ss_res = 11.2%`), `om40_lapl_N64` (`ss_res = 17.9%`), `om20_ekman_N64` (`ss_res = 24.3%`), original `om40_ekman_N64` (`ss_res = 68.0%`, $E_{2D,h}: 0.0075 \to 0.3722$), `om10..40_hypo_N64_ss` (`ss_res = 28.0%–105.9%`), `om10_eklow_N64` (`ss_res = 133.9%`), and `om10_kf9_N64` (`ss_res = 42.2%`) include mid-scale growth over their averaging windows while keeping $k_\perp = 1$ suppressed ($E_{k1}/E_{2D,h} \le 0.084$).

*Galilean-invariant EDQNM ($\lambda = 0.36$) vs. raw Eulerian $\Gamma_{\text{DNS}}$ (`GDNS_ratio` in `summary_table.csv`):* Using the directly measured Eulerian decorrelation rate $\Gamma_{\text{DNS}}$ (`theory_GammaDNS`) yields $0.981$ at $\Omega \approx 0$, $0.807$ in stationary `om40_ekman_N64_stat` ($0.873$ in growth-inclusive `om40_ekman_N64_ss`, $1.071$ pure Laplacian), $0.825$ in post-growth `om80_ekman_N64_stat` ($0.979$ in growth-inclusive `om80_ekman_N64_ss`), $0.918\text{–}1.017$ across the 4 undamped transients, $0.707$ for pure Laplacian $\Omega = 10$, $0.667$ for $k_f=9$, and $0.40\text{–}1.18$ across original $\Omega = 5\text{–}40$ Ekman runs ($0.573, 0.403, 0.729, 1.185$), but turns negative ($-0.072, -0.359$) in high-$E_{2D,h}$ `om5/10_hypo` runs because Eulerian sweeping $\mathbf{u}_{2D}\cdot\nabla\mathbf{u}_{3D}$ inflates $\Gamma_{\text{DNS}}$ ($\sim p u_{2D,\text{rms}} = 3.0\text{–}4.6$) and over-broadens heterochiral extraction. The Galilean-invariant strain-based EDQNM rate ($\lambda = 0.36$) avoids this sweeping artifact across all 25 runs.

**Quantitative scaling laws extracted from the Rossby sweeps:**
- **Median detuning bandwidth:** Across $\Omega = 5\text{–}40$ Ekman, $\Delta\omega_{50} \propto \Omega^{0.90}$ ($\Delta\omega_{80} \propto \Omega^{0.86}$, $\Delta\omega_{50}/(2\Omega) = 0.0475 \pm 0.0056$); extending to $\Omega = 5\text{–}80$ Ekman gives $\Delta\omega_{50} \propto \Omega^{0.85}$ (with `om80_ekman_N64_ss`, $\Delta\omega_{50}/(2\Omega) = 0.0332 = 6.6\,\Gamma_{\text{DNS}}$) or $\Delta\omega_{50} \propto \Omega^{0.89}$ (with `om40/80_ekman_N64_stat`, $\Delta\omega_{50}/(2\Omega) = 0.0383 = 7.8\,\Gamma_{\text{DNS}}$ at $\Omega = 80$). Under hypoviscosity ($\Omega = 5\text{–}40$), $\Delta\omega_{50} \propto \Omega^{1.29}$.
- **Rotational quenching of heterochiral extraction:** $|f_{\text{het}}| \propto Ro_\epsilon^{0.51}$ ($\Omega=5\text{–}40$ Ekman; $0.48$ across $\Omega=5\text{–}80$ with `om40_ekman_N64` + `om80_ekman_N64_ss`; $0.64$ with `om40/80_ekman_N64_ss`; $1.01$ with `om40/80_ekman_N64_stat`) and $|f_{\text{het}}| \propto Ro_\epsilon^{1.50}$ (hypoviscosity), shrinking to $-1.4\%$ (`om80_ekman_N64_stat`) / $-7.7\%$ (`om80_ekman_N64_ss`) at $Ro_\epsilon = 0.0182$ and $-4.2\%$ at $Ro_\epsilon = 0.0363$ (hypo).
- **Rapid-rotation EDQNM decomposition:** In post-growth `om80_ekman_N64_stat` ($\Omega = 80$, $Ro_\epsilon = 0.0182$, $t \in [13.5, 34.5]$), EDQNM ($\lambda = 0.36$) predicts $T^{\text{th}} = 0.1461$ vs. DNS $0.1710$ (ratio **$0.854$**), decomposing into spontaneous homochiral $+0.0069$, induced homochiral $+0.1468$ (total homochiral $+0.1538$ vs. DNS $+0.1734$, ratio **$0.887$**), spontaneous heterochiral $+0.0021$, and induced heterochiral $-0.0098$ (total heterochiral $-0.0076$ vs. DNS $-0.0024$). Over the earlier growth-inclusive window `om80_ekman_N64_ss` ($t \in [11.25, 18.0]$), $T^{\text{th}} = 0.1714$ vs. DNS $0.1761$ (full-window ratio **$0.973$**†; homochiral **$0.949$**); in stationary `om40_ekman_N64_stat`, $T^{\text{th}} = 0.1337$ vs. DNS $0.1805$ (ratio **$0.741$**; homochiral **$0.758$**; vs. growth-inclusive `om40_ekman_N64_ss` $0.760$† and ramping `om40_ekman_N64` $0.916$).

### 4.2 No-Resonance Baseline Comparison and Empirical Detuning Filter

To test rigorously whether concentration in $|\Delta\omega| \le 0.1(2\Omega)$ reflects dynamical resonance rather than triad geometry, Table 4.2a compares DNS and resonant EDQNM ($\lambda = 0.36$) directly against both detuning-independent closure baselines (`NoRes_const`, constant weight; `NoRes_invG`, weight $2/\Gamma$ with $\Delta\omega = 0$ in the denominator) evaluated on the exact same DNS spectra, together with the non-rotating DNS baseline (`om0_ekman_N64`).

| Run | $\Omega$ | `HOM <= 0.095` DNS / EDQ / `NRc` | `HOM <= 0.046` DNS / EDQ / `NRc` | $x_{50,\text{hom}}$ DNS / `NRc` | $T_{\text{het}}/T_{\text{hom}}$ DNS / EDQ / `NRc` / `NR1` | `NR1` $T_{\text{tot}}$ | `HET <= 0.25` DNS / `NRc` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `om0_ekman_N64` | $10^{-5}$ | **0.622** / 0.510 / **0.639** | **0.237** / 0.179 / **0.235** | 0.076 / 0.076 | $+0.739$ / $+1.731$ / $+0.15$ / $+1.73$ | $+0.023$ | — |
| `om5_ekman_N64` | 5 | **0.648** / 0.638 / **0.655** | **0.296** / 0.269 / **0.283** | 0.071 / 0.072 | $-0.223$ / $-0.335$ / $-1.12$ / $-1.95$ | **$-0.025$** | 0.419 / 0.131 |
| `om10_ekman_N64_ss` | 10 | **0.771** / 0.823 / **0.829** | **0.431** / 0.451 / **0.457** | 0.054 / 0.050 | $-0.165$ / $-0.314$ / $-2.55$ / $-5.67$ | **$-0.354$** | 0.372 / 0.040 |
| `om20_ekman_N64` | 20 | **0.790** / 0.826 / **0.844** | **0.429** / 0.453 / **0.449** | 0.054 / 0.051 | $-0.128$ / $-0.179$ / $-2.99$ / $-6.47$ | **$-0.515$** | 0.454 / 0.045 |
| `om40_ekman_N64` | 40 | **0.880** / 0.882 / **0.865** | **0.493** / 0.493 / **0.423** | 0.046 / 0.051 | $-0.090$ / $-0.108$ / $-2.16$ / $-4.87$ | **$-0.394$** | 0.837 / 0.114 |
| `om40_ekman_N64_ss` | 40 | **0.840** / 0.862 / **0.832** | **0.541** / 0.515 / **0.438** | 0.043 / 0.052 | $-0.031$ / $-0.084$ / $-3.47$ / $-7.26$ | **$-0.961$** | 0.796 / 0.035 |
| `om40_ekman_N64_stat` | 40 | **0.807** / 0.852 / **0.835** | **0.503** / 0.505 / **0.440** | 0.046 / 0.052 | $-0.069$ / $-0.089$ / $-4.44$ / $-9.17$ | **$-1.229$** | 0.294 / 0.028 |
| `om80_ekman_N64_ss` | 80 | **0.954** / 0.922 / **0.871** | **0.654** / 0.605 / **0.440** | **0.035 / 0.051** | $-0.071$ / $-0.047$ / $-2.55$ / $-5.69$ | **$-1.031$** | 0.598 / 0.064 |
| `om80_ekman_N64_stat` | 80 | **0.860** / 0.879 / **0.769** | **0.581** / 0.542 / **0.353** | **0.039 / 0.061** | $-0.014$ / $-0.050$ / $-3.49$ / $-7.18$ | **$-1.429$** | 1.934 / 0.036 |
| `om10_lapl_N64` | 10 | 0.724 / 0.699 / 0.677 | 0.351 / 0.321 / 0.296 | 0.061 / 0.069 | $-0.112$ / $-0.199$ / $-1.32$ / $-2.57$ | **$-0.031$** | 0.839 / 0.107 |
| `om40_lapl_N64` | 40 | **0.925** / 0.789 / **0.384** | **0.721** / 0.445 / **0.180** | **0.029 / 0.172** | $+0.096$ / $+0.235$ / $+6.24$ / $+6.45$ | $+0.092$ | — |
| `om10_kf9_N64` | 10 | 0.713 / 0.719 / 0.696 | 0.359 / 0.362 / 0.338 | 0.063 / 0.066 | $-0.172$ / $-0.255$ / $-1.32$ / $-3.54$ | **$-0.053$** | 0.593 / 0.113 |
| `om5_hypo_N64_ss` | 5 | 0.788 / 0.826 / 0.821 | 0.425 / 0.428 / 0.439 | 0.055 / 0.052 | $-0.491$ / $-0.649$ / $-2.52$ / $-5.83$ | **$-0.268$** | 0.146 / 0.039 |
| `om10_hypo_N64_ss` | 10 | 0.796 / 0.840 / 0.884 | 0.446 / 0.423 / 0.472 | 0.053 / 0.048 | $-0.342$ / $-0.627$ / $-4.10$ / $-7.21$ | **$-1.545$** | 0.181 / 0.023 |
| `om20_hypo_N64_ss` | 20 | 0.782 / 0.839 / 0.909 | 0.436 / 0.452 / 0.498 | 0.054 / 0.046 | $-0.163$ / $-0.266$ / $-4.82$ / $-8.48$ | **$-1.785$** | 0.250 / 0.022 |
| `om40_hypo_N64_ss` | 40 | 0.721 / 0.832 / 0.952 | 0.406 / 0.459 / 0.494 | 0.059 / 0.046 | $-0.040$ / $-0.161$ / $-8.08$ / $-14.65$ | **$-3.067$** | 0.666 / 0.019 |

Three sharp physical conclusions follow directly from Table 4.2a:
1. **Homochiral concentration within $|\Delta\omega| \le 0.095(2\Omega)$ is predominantly geometric over $\Omega = 0\text{–}40$:** Even with zero rotation (`om0_ekman_N64`), $62.2\%$ of homochiral transfer already lies inside geometric $|p_z||1/p - 1/q| \le 0.095$ (`NoRes_const`: $63.9\%$). As rotation builds up $E_{2D,h}$ at $k_\perp < k_f$, `NoRes_const` rises purely from spectral scale separation to $65.5\%$ ($\Omega=5$) and $82.9\%\text{–}86.5\%$ ($\Omega=10\text{–}40$, $64^3$ hyperviscous $k_f=7$ uniform-Ekman sweep; $81.9\%\text{–}86.5\%$ including $96^3/128^3$, $67.7\%$ vs. DNS $72.4\%$ for pure Laplacian, $69.6\%$ vs. DNS $71.3\%$ for $k_f=9$), tracking DNS ($64.8\%$ and $77.1\%\text{–}88.0\%$); under hypoviscosity, `NoRes_const` ($82.1\%\text{–}95.2\%$) actually exceeds DNS ($72.1\%\text{–}79.6\%$) because high-$k_\perp$ negative homochiral contributions at $x > 0.095$ inflate the detuning-independent ratio.
2. **Frequency detuning acts decisively between channels across all $\Omega \ge 5$:** Across all 18 established-slow-mode damped rotating runs ($E_{2D,h} \ge 0.045$), removing $\Delta\omega$ from the closure denominator (`NoRes_invG`) or using constant weight (`NoRes_const`) yields massive heterochiral extraction ($T_{\text{het}}/T_{\text{hom}} = -1.12\text{ to }-14.65$) sitting at $x_{50,\text{het}} \approx 1.12\text{–}1.46$ (only $1.9\%\text{–}13.1\%$ below $0.25(2\Omega)$), making the net transfer `NR1` $T_{\text{tot}}$ **strongly negative** (while in low-$E_{2D,h}$ `om40_lapl_N64`, removing detuning inflates positive spontaneous heterochiral beating $65\times$, from $+0.096$ to $+6.24/+6.45$). Rotational detuning suppression quenches off-resonant heterochiral transfer by $5\times\text{–}350\times$, flipping net $T_{3D\to 2D,h}$ positive in established-slow-mode runs and compressing surviving heterochiral extraction toward smaller $x$ (in `om80_ekman_N64_stat`, net $T_{\text{het}} = -0.0024$ is nearly zero and slightly positive above $0.25(2\Omega)$, making `HET <= 0.25` $= 1.934$).
3. **Direct measurement of the empirical detuning filter reveals when intra-homochiral rolloff turns on:** Normalizing DNS transfer bin-by-bin by `NoRes_const` (set to $1.000$ in the lowest band $x \in (0, 0.02]$) yields the empirical detuning suppression curve $R(x)$ across the Ekman sweep:

| Run | $\Omega$ | `HOM` $(0, 0.02]$ | `HOM` $(0.02, 0.05]$ | `HOM` $(0.05, 0.10]$ | `HOM` $(0.10, 0.20]$ | `HET` $(0.20, 0.50]$ | `HET` $(0.50, 2.50]$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `om5_ekman_N64` | 5 | 1.000 | 1.042 | 0.936 | 0.952 | 0.797 | $-0.020$ |
| `om10_ekman_N64_ss` | 10 | 1.000 | 0.960 | 0.937 | 0.978 | 0.335 | 0.011 |
| `om20_ekman_N64` | 20 | 1.000 | 1.012 | 0.962 | 0.824 | 0.158 | 0.015 |
| `om40_ekman_N64` | 40 | 1.000 | **0.741** | **0.590** | **0.373** | **0.072** | $-0.001$ |
| `om40_ekman_N64_ss` | 40 | 1.000 | **0.772** | **0.510** | **0.334** | **0.032** | $-0.001$ |
| `om40_ekman_N64_stat` | 40 | 1.000 | **0.776** | **0.562** | **0.394** | **0.048** | $0.006$ |
| `om80_ekman_N64_ss` | 80 | 1.000 | **0.693** | **0.356** | **0.116** | **0.048** | $-0.000$ |
| `om80_ekman_N64_stat` | 80 | 1.000 | **0.528** | **0.253** | **0.138** | **0.023** | $-0.004$ |
| `om40_lapl_N64` | 40 | 1.000 | **0.340** | **0.115** | **0.053** | **$-0.004$** | $0.002$ |

Thus intra-homochiral detuning suppression is flat across $x \le 0.20$ at $\Omega = 5, 10$ (where representative triad linewidth $\Gamma_{\text{EDQNM}}(k=3,p=7,q=7)/(2\Omega) = 0.34, 0.19 \gg x_{50,\text{hom}}$), begins rolling off at $\Omega = 20\text{–}40$ ($\Gamma_{\text{EDQNM}}/(2\Omega) = 0.104, 0.064$), and becomes pronounced at $\Omega = 80$ ($Ro_\epsilon = 0.0182$, $\Gamma_{\text{EDQNM}}/(2\Omega) = 0.037 < x_{50,\text{hom}}^{\text{NRc}} = 0.051\text{–}0.061$, giving $9\times$ [$7\times$ in `om80_ekman_N64_stat`] suppression in $[0.10, 0.20]$, lifting `HOM <= 0.046` to $65.4\%$ vs. $44.0\%$ [`58.1%` vs. `35.3%` in `om80_ekman_N64_stat`] for `NoRes_const`, and narrowing $x_{50,\text{hom}}$ from $0.051$ to $0.035$ [`0.061` to `0.039` in `om80_ekman_N64_stat`])—while still failing narrow-linewidth capture ($f(\le 1/2/3\,\Gamma_{\text{DNS}}) = 0.4\% / 4.0\% / 9.0\%$ in `om80_ekman_N64_ss` and $0.5\% / 3.6\% / 8.6\%$ in `om80_ekman_N64_stat`) because of the $(p-q)^2$ exact-resonance zero.

*Comparison against `NoRes_invG` ($\Delta\omega = 0$ in the Lorentzian denominator):* In `summary_table.csv`, cumulative homochiral ratios for `NoRes_invG` exceed unity at $x \le 0.095$ (`NR1_hom_010` $= 1.199, 1.059, 1.054$ at $\Omega = 40$ and $1.231, 1.033$ at $\Omega = 80$) because removing $\Delta\omega$ leaves a large negative homochiral tail at $x > 0.20$ (`T_hom_gt020` $= -0.0695$ vs. total $+0.2197$ in `om80_ekman_N64_ss`, whereas resonant DNS/EDQNM suppress that negative tail by $>80\times$ to $-8.5\times 10^{-4}$ / $-2.6\times 10^{-4}$), artificially inflating cumulative fractions normalized by net $T_{\text{hom}}$. Comparing band-by-band within the positive homochiral supply region $x \le 0.10$ removes that sign-cancellation artifact and confirms the same narrowing at $\Omega = 80$: `R_hom_DNS_vs_NR1` rolls off $1.000 \to 0.603 \to 0.350$ (`om80_ekman_N64_ss`) and $1.000 \to 0.448 \to 0.227$ (`om80_ekman_N64_stat`) across $(0, 0.02] \to (0.02, 0.05] \to (0.05, 0.10]$ (matching `R_hom_EDQNM_vs_NR1`: $1.000 \to 0.767 \to 0.477$ and $1.000 \to 0.755 \to 0.434$, vs. flat $1.000 \to 0.988 \to 0.966$ at $\Omega = 10$).

### 4.3 Controls: Low-$k$ Ekman Drag, Pure Laplacian Viscosity, $k_f = 9$, and Condensate Control

| Control Run | Configuration ($\Omega=10$) | $E_{2D,h}$ | $E_{k1}/E_{2D,h}$ | $-\Pi_{2D\to 2D}^{\text{peak}}/T$ | $f_{\text{hom}}$ | $f_{\text{nonloc}}$ | $\Delta\omega_{50}/(2\Omega)$ | $f(\le 0.046\cdot 2\Omega)$ | $f(\le 0.095\cdot 2\Omega)$ | EDQNM $T^{\text{th}}/T^{\text{DNS}}$ | EDQNM $f_{\text{spont}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `om10_eklow_N64` | Low-$k$ Ekman ($\gamma=2.0, k_\perp\le 2.5$) | 0.870 | 0.003 | **34.0%** | $1.459\pm 0.071$ | $0.872\pm 0.045$ | 0.0361 | 0.663 | $1.181\pm 0.071$ | 0.973 | 0.182 |
| `om10_lapl_N64` | Pure Laplacian ($\nu=0.005, \nu_4=0$) + Ekman ($\Omega=10$) | 0.049 | 0.036 | 5.4% | $1.126\pm 0.017$ | $0.344\pm 0.047$ | 0.0549 | 0.396 | $0.816\pm 0.014$ | 0.518 | 1.146 |
| `om40_lapl_N64` | Pure Laplacian ($\nu=0.005, \nu_4=0$) + Ekman ($\Omega=40$) | 0.008 | 0.084 | 0.7% | $0.912\pm 0.024$ | $0.414\pm 0.037$ | 0.0313 | 0.657 | $0.843\pm 0.030$ | **1.082** | 0.726 |
| `om10_kf9_N64` | Higher forcing scale ($k_f=9$, $Ro_\epsilon=0.172$) | 0.047 | 0.010 | 8.0% | $1.207\pm 0.027$ | $0.343\pm 0.042$ | 0.0524 | 0.434 | $0.861\pm 0.020$ | 0.579 | 1.129 |
| `om10_cond_N64` | Undamped condensate control (`damp=none`) | 1.223 | **0.230** | 30.1% | $1.334\pm 0.058$ | $0.884\pm 0.027$ | 0.0286 | 0.776 | $1.187\pm 0.047$ | **0.985** | 0.193 |

All five controls confirm the same homochiral supply mechanism sitting predominantly within $|\Delta\omega| \le 0.1(2\Omega)$: pure Laplacian viscosity ($\nu=5\times 10^{-3}$, uniform Ekman drag $\gamma = 0.15$) at $\Omega = 10$ and $40$ and $k_f=9$ yield $f(\le 0.095\cdot 2\Omega) = 0.816, 0.843, 0.861$ (accounting for the lower end of the full uniform-Ekman range $81.6\%\text{–}101.1\%$ across $\Omega=5\text{–}40$, or $81.6\%\text{–}102.7\%$ including $\Omega=80$). Notably, at $\Omega = 40$ pure Laplacian viscosity (`om40_lapl_N64`, $E_{2D,h}=0.0075 \ll E_{3D}=0.823$, `Gamma_DNS = 0.626`) suppresses induced slow modes enough that spontaneous beating dominates ($f_{\text{het}}=+8.8\% > 0$), removing the geometric scale-separation mask (`NoRes_const` puts only $38.4\%$ in $\le 0.095$ and $18.0\%$ in $\le 0.046$) and exposing a clean **$6.0\times$ dynamical detuning narrowing** ($x_{50,\text{hom}} = 0.0288$ vs. $0.1723$, `HOM <= 0.046` = $72.1\%$ vs. $18.0\%$, EDQNM $1.082$ [homochiral $0.961$], `GDNS_ratio = 1.071`), while $f(\le 1/2/3\,\Gamma_{\text{DNS}})$ still remains only $6.5\% / 20.2\% / 33.2\%$ due to the $(p-q)^2$ exact-resonance zero. Low-$k$ Ekman drag exhibits a strong 2D–2D inverse cascade ($-\Pi_{2D\to 2D}^{\text{peak}}/T = 34.0\%$) with $E_{k1}/E_{2D,h} = 0.003$; and removing large-scale damping (`om10_cond_N64`) concentrates energy into $k_\perp = 1, 2$ ($E_{k\le 2}/E_{2D,h} = 72\%$), tightening $\Delta\omega_{50}/(2\Omega)$ to $0.0286$ and recovering the condensate regime of Gomé & Frishman (`arXiv:2509.18323`, `arXiv:2512.05253`) with EDQNM $T^{\text{th}}/T^{\text{DNS}} = 0.985$.

### 4.4 Undamped Pre-Condensate Transient Ensemble (4 Independent Runs, Zero Large-Scale Damping)

Initialized from statistically steady pure-3D wave turbulence ($u(k_z=0)\equiv 0$ during spin-up), then releasing $k_z = 0$ with zero large-scale damping (`damp=none`), pooled across 2 independent seeds each at $\Omega=10$ (`trans_om10_s1/s2`) and $\Omega=20$ (`trans_om20_s1/s2`):

| Ensemble & Stage | Snapshots | $E_{2D,h}$ | $E_{k1}/E_{2D,h}$ | $T_{3D\to 2D,h}$ | $f_{\text{hom}}$ | $f_{\text{het}}$ | $f_{\text{nonloc}}$ | $f(\le 0.046\cdot 2\Omega)$ | $f(\le 0.095\cdot 2\Omega)$ | $f(\le 0.197\cdot 2\Omega)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\Omega=10$ Early | 22 | 0.0106 | 0.0050 | $0.0292\pm 0.0021$ | $0.724\pm 0.112$ | **$+0.276$** | 0.075 | 0.179 | $0.475\pm 0.101$ | 0.693 |
| $\Omega=10$ Mid | 24 | 0.0281 | 0.0080 | $0.0350\pm 0.0029$ | $1.250\pm 0.074$ | **$-0.250$** | 0.173 | 0.432 | $0.928\pm 0.066$ | 1.187 |
| $\Omega=10$ Late | 24 | 0.0578 | 0.0078 | $0.0486\pm 0.0028$ | $1.325\pm 0.066$ | **$-0.325$** | 0.258 | 0.492 | $0.978\pm 0.044$ | 1.235 |
| $\Omega=20$ Early | 26 | 0.0050 | 0.0196 | $0.0180\pm 0.0029$ | $0.771\pm 0.073$ | **$+0.229$** | 0.085 | 0.281 | $0.592\pm 0.065$ | 0.735 |
| $\Omega=20$ Mid | 26 | 0.0337 | 0.0185 | $0.0677\pm 0.0087$ | $1.157\pm 0.011$ | **$-0.157$** | 0.116 | 0.465 | $0.958\pm 0.019$ | 1.108 |
| $\Omega=20$ Late | 28 | 0.1245 | 0.0066 | $0.1251\pm 0.0041$ | $1.259\pm 0.026$ | **$-0.259$** | 0.184 | 0.494 | $1.025\pm 0.022$ | 1.181 |

As an aggregate channel result without any large-scale damping artifact, this documents the qualitative spontaneous-to-induced reversal: (i) during early seeding (aggregate $E_{2D,h} \lesssim 0.01$), spontaneous 3D–3D beating supplies positive aggregate energy in both the homochiral ($+72\%\text{–}77\%$) and heterochiral ($+23\%\text{–}28\%$) channels, with broader detuning ($48\%\text{–}59\%$ inside $0.095\cdot 2\Omega$); (ii) as aggregate $E_{2D,h}$ grows above $0.03$—long before any box-scale condensate forms ($E_{k1}/E_{2D,h} < 0.02$)—aggregate heterochiral transfer reverses to negative ($-16\%\text{ to }-33\%$) while homochiral transfer within $|\Delta\omega| \le 0.095(2\Omega)$ carries $93\%\text{–}102\%$ of the net energy supply. Because these stage-binned transient diagnostics track aggregate energies and channel totals rather than stage-resolved modal spectra, the observed reversal is reported as an aggregate result qualitatively consistent with Section 2.2 rather than a quantitative test of a modal threshold (and the simplified $E_h(\mathbf{k}_\perp) \gtrless E_{3D}(\mathbf{p})$ sign criterion of Section 2.3 is restricted to the scale-separated, equal-wave-energy approximation).

### 4.5 Shell-by-Shell 2D Horizontal Budget and Inverse Cascade (`om10_ekman_N128`)

At $128^3$ (`om10_ekman_N128`, $k_f = 7$, uniform Ekman $\gamma=0.15$, $E_{k1}/E_{2D,h} = 0.153$):
- $k_\perp = 1$: $T_{3D\to 2D} = +4.86\times 10^{-3}$, **$T_{2D\to 2D} = +1.24\times 10^{-2}$** ($72\%$ of $k_\perp=1$ supply comes via the 2D–2D inverse cascade), balanced by $D_{\text{LS}} = 1.30\times 10^{-2}$.
- $k_\perp = 2\text{–}4$ (peak distributed slow band): $T_{3D\to 2D} = +2.15, +1.80, +1.77 \times 10^{-2}$ (predominantly homochiral $+2.49, +2.45, +2.31 \times 10^{-2}$ minus heterochiral $-0.34, -0.65, -0.54 \times 10^{-2}$), driving negative 2D–2D flux $\Pi_{2D\to 2D,h}(k_\perp) = -1.24, -1.15, -0.55, -0.60 \times 10^{-2}$ for $k_\perp = 1..4$.
- $k_\perp = 7$ ($= k_f$): $T_{3D\to 2D} = +1.79\times 10^{-3}$ (only $2.0\%$ of total $T_{3D\to 2D}$), while shell-summed $T_{\text{het}}(k_\perp)$ reverses sign from negative ($k_\perp \le 10$) to **positive** ($k_\perp \ge 11$) at high wavenumbers where $E_{2D,h}(k_\perp)$ is small. Because $k_\perp \ge 11$ lies above $k_f = 7$—outside the scale-separated, equal-wave-energy regime ($k_\perp \ll p \approx q$, $E_{3D}(\mathbf{p}) \approx E_{3D}(\mathbf{q})$) of Section 2.3—this sign change is reported as a shell-aggregate reversal qualitatively consistent with spontaneous beating dominating at weak slow-mode energy, rather than a quantitative test of the simplified $E_h(\mathbf{k}_\perp) \gtrless E_{3D}(\mathbf{p})$ criterion.

---

## 5. Scope, Limitations, and What Remains Open

- **Exact scope:** Triply periodic cube $[0, 2\pi]^3$, $N \in \{64, 96, 128\}$, $k_f \in \{7, 9\}$, $\epsilon = 0.5$, $Ro_\epsilon \in [0.0182, 0.2904]$ plus non-rotating baseline ($\Omega = 10^{-5}$, $Ro_\epsilon = 1.45\times 10^5$), baseline hyperviscosity $\nu_4 = 1.5\times 10^{-9}$ plus pure-Laplacian viscosity controls $\nu = 5\times 10^{-3}$ at $\Omega = 10$ and $40$, and strictly 3D white-in-time non-helical forcing.
- **Limitations & what remains open:**
  1. **Dynamical near-resonance in the homochiral channel at ultra-low $Ro$:** Over $Ro_\epsilon \in [0.036, 0.290]$ in established-slow-mode runs, homochiral localization within $|\Delta\omega| \le 0.1(2\Omega)$ is mostly geometric (matching the detuning-independent baseline), and even at $Ro_\epsilon = 0.0182$ (`om80_ekman_N64_ss` and post-growth `om80_ekman_N64_stat`) and in low-$E_{2D,h}$ pure-Laplacian `om40_lapl_N64`—where clear intra-homochiral narrowing relative to `NoRes_const` and `NoRes_invG` emerges—only $0.4\%\text{–}0.5\% / 3.6\%\text{–}4.0\% / 8.6\%\text{–}9.0\%$ ($\Omega = 80$) and $6.5\% / 20.2\% / 33.2\%$ (`om40_lapl`) lies within $1 / 2 / 3\,\Gamma_{\text{DNS}}$. Whether asymptotically narrow near-resonant triads account for the homochiral slow-mode supply at $Ro_\epsilon < 10^{-2}$ (below the finite-box discrete-resonance/decoupling threshold $Ro_\epsilon \lesssim (l_f/L)^2(l_f/L_z)^{1/2} \approx 5\times 10^{-3}$ of Gomé & Frishman `arXiv:2509.18323`), and whether resonant quartets compete or overtake triads there, remains open.
  2. **Stationarity and snapshot sampling:** The $128^3$ convergence run uses $21$ snapshots over $4.0$ time units (giving larger statistical SE $\pm 6.3\times 10^{-3}$ on $T_{3D\to 2D}$ than $96^3$'s 41 snapshots $\pm 2.6\times 10^{-3}$). Flat statistical steady state over the full averaging window is demonstrated in `om0_ekman_N64` (`ss_res = 0.07%`), the $\Omega = 10$ uniform-Ekman convergence runs (`ss_res = 0.8%–6.8%`, with mild early drift in `om5_ekman_N64`, `ss_res = 8.0%`), and the newly extended **`om40_ekman_N64_stat`** ($t \in [22.50, 45.00]$, quarter-mean $E_{2D,h} = 0.587, 0.601, 0.600, 0.600$, `ss_res = 2.4%`, EDQNM `0.741`). At $\Omega = 80$, the post-growth interval **`om80_ekman_N64_stat`** ($t \in [13.50, 34.50]$, `ss_res = 4.7%` within $0.75\sigma$ of zero, EDQNM `0.854`) removes the Q1 rapid growth burst of `om80_ekman_N64_ss` while still exhibiting modest low-frequency slow-mode variation (quarter-mean $E_{2D,h} = 0.496, 0.493, 0.538, 0.556$ with oscillatory $T = 0.148, 0.188, 0.201, 0.148$). By contrast, the earlier extended runs `om40_ekman_N64_ss` (`ss_res = 13.1%`, quarter-mean $E_{2D,h}$ rising from $0.422$ in Q1 to $0.584$ in Q4, EDQNM `0.760`†) and `om80_ekman_N64_ss` (`ss_res = 11.5%`, Q1 growth from $E_{2D,h}=0.342$ at $t=11.25$ to Q2 mean $0.515$ with Q1 $T_{3D\to 2D}=0.262$ vs. $0.145\text{–}0.155$ in Q2–Q4, EDQNM `0.973`†)—as well as `om10_lapl_N64` (`ss_res = 11.2%`), `om40_lapl_N64` (`ss_res = 17.9%`), `om20_ekman_N64` (`ss_res = 24.3%`), original `om40_ekman_N64` (`ss_res = 68.0%`, 50-fold $E_{2D,h}$ ramp), `om10..40_hypo_N64_ss` (`ss_res = 28.0%–105.9%`), `om10_eklow_N64` (`ss_res = 133.9%`), and `om10_kf9_N64` (`ss_res = 42.2%`)—include slow-mode growth over their averaging windows (exact finite-window balance holds to $\le 4.9\%$, though time-averaged EDQNM on non-stationary windows approximates $\langle E_h E_{3D}\rangle$ by $\langle E_h\rangle\langle E_{3D}\rangle$).
  3. **Closure approximations:** The isotropic Galilean-invariant EDQNM rate ($\lambda = 0.36$) does not include rotation-induced reduction of eddy damping or non-Markovian phase coherence, consistent with the $15\%\text{–}39\%$ amplitude underprediction across hyperviscous $k_f=7$ uniform-Ekman runs ($0.61\text{–}0.71$ at $\Omega=5\text{–}20$; stationary `om40_ekman_N64_stat` `0.741` vs. growth-inclusive `om40_ekman_N64_ss` `0.760`†; post-growth `om80_ekman_N64_stat` `0.854` vs. growth-inclusive `om80_ekman_N64_ss` `0.973`†) and the slightly sharper empirical homochiral rolloff in DNS vs. EDQNM at $\Omega = 40\text{–}80$. A rigorous derivation of the closure directly from rotating Navier–Stokes remains open.
  4. **High-$Re$ pure-Laplacian inertial range:** Achieving a multi-decade 2D $k_\perp^{-5/3}$ inertial range with pure Laplacian viscosity ($N \ge 512^3$) remains open.

---

## 6. Exact Build and Reproduction Commands

All code and compact datasets (25 runs in `data/`) are self-contained in this submission directory.

```bash
# 1. Compile C + FFTW3 + OpenMP solver and run all built-in exact self-tests
gcc -O3 -march=native -Wall -Wextra -fopenmp -o rot_dns rot_dns.c \
    /usr/lib/x86_64-linux-gnu/libfftw3_omp.so.3 \
    /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm
OMP_NUM_THREADS=2 ./rot_dns --selftest --threads 2

# 2. Verify EDQNM, no-resonance baseline detailed-balance, and fused-evaluator self-tests
OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 edqnm_theory.py

# 3. Reproduce summary_table.csv and results_summary.json offline from packaged data/ (~2 min on 2 cores)
OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 build_results.py

# 4. Example DNS reproductions (reference Omega=10 Ekman, non-rotating baseline, and Omega=80 Ekman)
OMP_NUM_THREADS=1 ./rot_dns --N 64 --Omega 10.0 --nu 0.0 --nu4 1.5e-9 \
    --damp ekman --alpha 0.15 --eps 0.5 --kf 7.0 --dkf 0.5 --dt 0.004 \
    --nsteps 5500 --stat_step 1500 --snap_every 50 --ts_every 50 \
    --threads 1 --seed 301 --outdir test_repro_om10

OMP_NUM_THREADS=1 ./rot_dns --N 64 --Omega 1e-5 --nu 0.0 --nu4 1.5e-9 \
    --damp ekman --alpha 0.15 --eps 0.5 --kf 7.0 --dkf 0.5 --dt 0.004 \
    --nsteps 5500 --stat_step 1500 --snap_every 50 --ts_every 50 \
    --threads 1 --seed 305 --outdir test_repro_om0

OMP_NUM_THREADS=1 ./rot_dns --N 64 --Omega 40.0 --nu 0.0 --nu4 1.5e-9 \
    --damp ekman --alpha 0.15 --eps 0.5 --kf 7.0 --dkf 0.5 --dt 0.0015 \
    --nsteps 16000 --stat_step 9000 --snap_every 100 --ts_every 100 \
    --threads 1 --seed 310 --outdir test_repro_om40_ss

OMP_NUM_THREADS=1 ./rot_dns --N 64 --Omega 40.0 --nu 0.0 --nu4 1.5e-9 \
    --damp ekman --alpha 0.15 --eps 0.5 --kf 7.0 --dkf 0.5 --dt 0.0015 \
    --nsteps 30000 --stat_step 15000 --snap_every 150 --ts_every 100 \
    --threads 1 --seed 310 --outdir test_repro_om40_stat

OMP_NUM_THREADS=1 ./rot_dns --N 64 --Omega 40.0 --nu 0.005 --nu4 0.0 \
    --damp ekman --alpha 0.15 --eps 0.5 --kf 7.0 --dkf 0.5 --dt 0.0015 \
    --nsteps 12000 --stat_step 5000 --snap_every 100 --ts_every 100 \
    --threads 1 --seed 311 --outdir test_repro_om40_lapl

OMP_NUM_THREADS=2 ./rot_dns --N 64 --Omega 80.0 --nu 0.0 --nu4 1.5e-9 \
    --damp ekman --alpha 0.15 --eps 0.5 --kf 7.0 --dkf 0.5 --dt 0.00075 \
    --nsteps 24000 --stat_step 15000 --snap_every 125 --ts_every 150 \
    --threads 2 --seed 308 --outdir test_repro_om80

OMP_NUM_THREADS=1 ./rot_dns --N 64 --Omega 80.0 --nu 0.0 --nu4 1.5e-9 \
    --damp ekman --alpha 0.15 --eps 0.5 --kf 7.0 --dkf 0.5 --dt 0.00075 \
    --nsteps 46000 --stat_step 18000 --snap_every 250 --ts_every 150 \
    --threads 1 --seed 308 --outdir test_repro_om80_stat
```

---

## 7. References

### Directly Opened Full Papers (HTML Read)
1. **M. Buzzicotti, P. Clark Di Leoni, and L. Biferale** (2018), *"On the inverse energy transfer in rotating turbulence"*, *Eur. Phys. J. E* **41**:131, [arXiv:1804.07687v2](https://arxiv.org/abs/1804.07687).
2. **S. Gomé and A. Frishman** (2026), *"Waves maintain large-scale 2D flows in rotating turbulence and cause their demise"*, [arXiv:2509.18323v3](https://arxiv.org/abs/2509.18323) (Sec. VI, App. A).
3. **S. Gomé and A. Frishman** (2026), *"Helicity controls the direction of fluxes in rotating turbulence"*, [arXiv:2512.05253v4](https://arxiv.org/abs/2512.05253) (Sec. II Eqs. 4–6, Conclusion).

### Directly Opened Abstracts Only (arXiv Abstract Pages Read)
4. **M. Buzzicotti, H. Aluie, L. Biferale, and M. Linkmann** (2018), *"Energy transfer in turbulence under rotation"*, [arXiv:1711.07054](https://arxiv.org/abs/1711.07054).
5. **T. Le Reun, B. Gallet, B. Favier, and M. Le Bars** (2020), *"Near-resonant instability of geostrophic modes: beyond Greenspan's theorem"*, [arXiv:2002.12425](https://arxiv.org/abs/2002.12425).
6. **M. Brunet, B. Gallet, and P.-P. Cortet** (2020), *"Shortcut to geostrophy in wave-driven rotating turbulence: the quartetic instability"*, [arXiv:2003.01177](https://arxiv.org/abs/2003.01177).

### Classical Theorem & Method Attribution (Not Directly Opened; Referenced via Opened Papers Above)
- Exact resonant decoupling of $k_z = 0$ geostrophic modes from 3D inertial waves (Greenspan 1969), helical triadic decomposition (Waleffe 1993), and the Eddy-Damped Quasi-Normal Markovian (EDQNM) closure framework (Orszag 1970, standard isotropic constant $\lambda = 0.36$) are classical results cited for attribution via the directly opened papers above (`arXiv:1804.07687v2`, `arXiv:2509.18323v3`, `arXiv:2002.12425`); those original pre-2000 articles were not directly opened.
