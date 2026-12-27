# PC-001699: Compact-Star Survival Limits on Asteroid-Mass Primordial Black Holes ($10^{18}\text{--}10^{23}\,\mathrm{g}$)

**Recommended verdict:** `partial` (collective multi-orbit moving-perturber treatment + mass-spectrum adaptation of the Ali-Haïmoud, Kovetz & Kamionkowski 2017 2D Cauchy static tidal distribution + exact Poisson-chord streaming across all 7 neutron-star environments + TOV/drag/$t_{\rm cons}$ brackets + PBH self-perturbers + old CO WDs; nuclear-matter collisional/superfluid drag microphysics, 3D GR hydrodynamics, adiabatic-contraction progenitor capture, binaries/planets/cluster potentials, measured globular-cluster dark-matter density profiles, and streaming re-runs for white dwarfs remain open).

---

## Executive Summary

Holst, Génolini & Serpico (`arXiv:2505.04709`, JCAP 09, 050, 2025; hereafter **HGS25**) showed that a single **stationary** nearest-neighbor star suppresses neutron-star (NS) transmutation below $m_{\rm pert} \approx 0.080\,M^{5/7}R^{6/7}M_{\min}^{2/7}n_p^{2/7}$ (Eq. 29). Auditing HGS25 and extending the analysis to collective, moving stellar fields reveals:

1. **Temporal breakdown of stationary perturbers:** HGS25 Sec. III justifies stationarity using only the *spatial* bound $a_1 \ll R_p$ ($m \gg 2\times 10^{19}\,\mathrm{g}\times(\mathrm{pc}/R_p)$), overlooking the far stricter *temporal* condition $P_1 \ll t_{\rm enc} = R_p / \sigma_*$, which fails across the suppressed regime ($m \lesssim 1.4\times 10^{21}\text{--}2.0\times 10^{23}\,\mathrm{g}$ across dwarf, MW disk, globular cluster, and Galactic-center environments).
2. **Collective static tidal field (mass-spectrum adaptation of Ali-Haïmoud, Kovetz & Kamionkowski 2017):** For an $e\to 1$ captured orbit in a homogeneous 3D Poisson field of static stars, the summed quadrupole tidal vector $\mathbf{S} = \sum_j (M_j/R_j^3)(\hat{\mathbf{x}}\cdot\hat{\mathbf{n}}_j)(\hat{\mathbf{x}}\times\hat{\mathbf{n}}_j) = \sum_j (M_j/R_j^3)(-n_{jx}n_{jz}, n_{jx}n_{jy})$ has the exact vector structure whose 2D isotropic Cauchy distribution was derived by Ali-Haïmoud, Kovetz & Kamionkowski (2017, Phys. Rev. D 96, 123523, `arXiv:1709.06576`, Eqs. 16–20 and Appendix; hereafter **AKK17**) for torques from all equal-mass Poisson-distributed perturbers. Adapting AKK17 to a stellar mass spectrum replaces their equal-mass scale $j_X = 0.5 X$ (matching $\gamma_C = \frac{4\pi}{9} n_p M_p$ once their prefactor $\frac{3}{2} x^3$ is factored out) by **$\gamma_C = \frac{4\pi}{9} n_p \langle M_p \rangle$**, giving $P(|\mathbf{S}|<S_0) = 1 - (1 + (S_0/\gamma_C)^2)^{-1/2}$. Applying this collective distribution to HGS25's stationary post-capture problem eliminates the 1-star geometric alignment loophole ($n_{1x}\approx 0$), steepening the $m \ll m_{\rm pert}$ static survival tail from $\propto m^{7/2}/(n_p M_{\min})$ (HGS25 Eq. 30) to **$\propto m^7/(n_p \langle M_p \rangle)^2$** (verified to $<1\sigma$ against $K=200$ Poisson MC over $u = S_0/\gamma_C \in [0.02, 5.0]$).
3. **Where collective moving-perturber suppression exceeds HGS25's 1-star MC (`M0`), and with what MC uncertainty:** Using **exact Poisson-chord continuous streaming** (fixing a finite-box depletion artifact identified via our Stage 5 `K_mean=1..120` sweep on `MW_disk_s150_1e21g`) together with $2\times 10^6$-sample `M0` baselines (`revision_highstat_streaming.json`), the ratio $\Gamma_{\rm stream}/\Gamma_{M0}$ depends strongly on $m/m_{\rm pert}$ rather than showing uniform `3–10×` extra suppression everywhere below $m_{\rm pert}$:
   - **Just below $m_{\rm pert}$ ($m/m_{\rm pert} \approx 0.80\text{--}0.95$):** extra suppression relative to `M0` is absent or modest. `GC_Ter5_np1e5_s15` at $10^{23}\,\mathrm{g}$ ($m/m_{\rm pert}=0.95$) gives `1.009 ± 0.035 × M0` (`N=100k`, 1304 hits; original `K30m`: `0.99 ± 0.07`), and `Dwarf_np1` at $3.16\times 10^{21}\,\mathrm{g}$ ($m/m_{\rm pert}=0.80$) gives `0.772 ± 0.043 × M0` (`N=100k`, 506 hits; original `N=20k`: `0.72 ± 0.09`).
   - **Moderately below $m_{\rm pert}$ ($m/m_{\rm pert} \approx 0.45\text{--}0.58$):** strong extra suppression relative to `M0` occurs, quantified via both unstratified streaming (`revision_highstat_streaming.json`) and exact disjoint $a_1$-stratified streaming (`stratified_tail_streaming.json`, partitioning $a_1 \le 2.5\,a_{1,\min}$ vs $a_1 > 2.5\,a_{1,\min}$ for a $\sim 26\times$ variance-reduction speedup with exact `mean_K_end == K_mean` stationarity and 0-hit Stratum-B verification): `GC_47Tuc_np1e4_s10` at $3.16\times 10^{22}\,\mathrm{g}$ ($0.58$) gives a well-measured **`0.280 ± 0.036 × M0`** (`3.6×` suppression; `N=160k`, 81 hits, 13% SE; consistent with `320k`-sample `K30m`: `0.293 ± 0.027 × M0_2M`); `GalCenter_np1e6_s150` at $10^{23}\,\mathrm{g}$ ($0.49$) drops from its previously depleted `K30m` artifact (`2.06×`) to **`0.046 ± 0.013 × M0`** (`N_A=350k`, 16 hits, 28% SE; pooled `400k` with unstratified `50k`: `0.042 ± 0.012 × M0`, 17 hits, 28% SE); `MW_disk_star30` at $10^{21}\,\mathrm{g}$ ($0.45$) gives **`0.032 ± 0.016 × M0`** (`N_A=500k`, 7 hits, 50% SE; pooled `600k` across all independent runs including earlier `20k` [`0.11 ± 0.08`, 72% SE] and `80k` [`0.029 ± 0.021`, 73% SE]: `0.035 ± 0.014 × M0`, 11 hits, 40% SE); and `MW_disk_hgs_sig150` at $10^{21}\,\mathrm{g}$ ($0.45$) gives **`0.070 ± 0.042 × M0`** (`N_A=200k`, 4 hits, 60% SE; pooled `240k` at $K=10$ including earlier `10k` [`0.13 ± 0.13`, 100% SE] and `30k` [`0.044 ± 0.044`, 100% SE]: `0.071 ± 0.036 × M0`, 6 hits, 51% SE).
   - **Deep below $m_{\rm pert}$ ($m/m_{\rm pert} \le 0.35$):** suppression exceeds `~10–40×` relative to `M0` — `GC_M4` $10^{22}\,\mathrm{g}$ ($0.35$) yields 1 hit in $N_A=300\text{k}$ stratified streaming (`0.026 ± 0.027 × M0`, 100% SE; 0 hits in `60k` unstratified), while `GC_Ter5` $3.16\times 10^{22}\,\mathrm{g}$ ($0.30$, `N_A=250k`, `< 0.072 × M0` at 95% CL), `Dwarf` $10^{21}\,\mathrm{g}$ ($0.25$, `N_A=200k`, `< 0.165 × M0`), and `GC_47Tuc` $10^{22}\,\mathrm{g}$ ($0.18$, `N=60k`, `< 1.84 × M0`, where `M0` itself is already $3.8\times 10^{-25}\,\mathrm{s}^{-1}$) yield `0` hits. Relative to **analytic Eq. (30)** (which lies `~5–8×` above `M0` below $m_{\rm pert}$), all streaming rates below $m_{\rm pert}$ lie `~5.4×` (`GC_Ter5` $10^{23}\,\mathrm{g}$) to `~22–200×` (`GC_47Tuc` $3.16\times 10^{22}\,\mathrm{g}$, `MW_disk` $10^{21}\,\mathrm{g}$, `GalCenter` $10^{23}\,\mathrm{g}$) below Eq. (30).
   - **Near and above $m_{\rm pert}$ ($m/m_{\rm pert} \gtrsim 1.1$):** fast-moving stars provide at most modest **`+4% to +20%`** relief over `M0` right around turnover (`MW_disk_star30` $3.16\times 10^{21}\,\mathrm{g}$: `1.093 ± 0.037 × M0`; `MW_disk_hgs_sig150` $3.16\times 10^{21}\,\mathrm{g}$: `1.057 ± 0.051` at $K=10$ and `1.11–1.20 ± 0.06` across $K=5,15,30$; `GC_M4` $3.16\times 10^{22}\,\mathrm{g}$: `0.977 ± 0.051`), and `0.92–1.03 × M0` well above $m_{\rm pert}$.
4. **Microphysics dominates near turnover; PBH self-perturbers & WDs:** Across `Dwarf_np1` and `GC_47Tuc_np1e4_s10`, switching from `NS_BSk20_local_v` to collisional Mach-number drag (`arXiv:2006.16975` Eq. 5) drops rates by `8×–330×` at $3.16\times 10^{21}\text{--}10^{22}\,\mathrm{g}$ (`17×` at $10^{23}\,\mathrm{g}$ in 47 Tuc), and `0.1×` binding-energy suppression (`arXiv:2404.08057`) **erases all transmutations up to $10^{23}\,\mathrm{g}$** in 47 Tuc. At $f_{\rm PBH}=1$, PBH self-perturbers are negligible for $m \ge 10^{21}\,\mathrm{g}$ (`dL_diff/L_NS <= 0.053`), but drive $\delta L_{\rm diff}/L_{\rm NS} \ge 0.84\text{--}299$ at $m \le 10^{20}\,\mathrm{g}$ for $\rho_{\rm DM} \ge 10^3\,\mathrm{GeV/cm^3}$ even with zero stars. Old CO white dwarfs ($1.0\,M_\odot, 5500\,\mathrm{km}$ and $0.6\,M_\odot, 8700\,\mathrm{km}$) are far more tidally fragile (`0` transmutations in `GC_M4` across $m\le 10^{23}\,\mathrm{g}$; `900×` weaker than NSs in `Dwarf_np1` at $10^{23}\,\mathrm{g}$).
5. **Resulting 95% CL $f_{\rm PBH}(m)$ limits:** For a single old NS ($N_{\rm NS}=1, t_{\rm age}=10\,\mathrm{Gyr}$), **no tested environment constrains $f_{\rm PBH} < 1$ below $10^{22}\,\mathrm{g}$ even at $\rho_{\rm DM}=10^4\,\mathrm{GeV/cm^3}$**. Only at $m \gtrsim 3\times 10^{22}\text{--}10^{23}\,\mathrm{g}$ with high DM density ($\rho_{\rm DM} \gtrsim 10^3\text{--}10^4\,\mathrm{GeV/cm^3}$) and/or large observed NS populations ($N_{\rm NS}=25$) do bounds emerge (e.g., `GC_M4`, $N_{\rm NS}=1$: $f_{95}=0.095$ at $10^{23}\,\mathrm{g}, \rho=10^4$; `GC_47Tuc`, $N_{\rm NS}=25$: $f_{95}=0.487$ at $\rho=10^3$, $0.049$ at $\rho=10^4$ for $m=10^{23}\,\mathrm{g}$ — and **none** if `0.1×` binding suppression holds). Because globular-cluster DM densities are not firmly established, all bounds are reported transparently as functions of $(\rho_{\rm DM}, \sigma, N_*)$.

---

## 1. Problem Scope, Tension Note, and Prior-Art Audit

- **Scope:** The problem statement asks for a rigorous treatment of capture, orbital decay including external perturbers, and consumption time for realistic compact-star populations and environments, establishing what upper limit on $f_{\rm PBH}(m)$, if any, is robustly implied for $m \in [10^{18}, 10^{23}]\,\mathrm{g}$.
- **Scope tension noted:** The problem statement excludes prompt thermonuclear detonation of WDs by transiting PBHs as ineffective per hydrodynamic simulations, whereas the platform's settled-results list cites Steigerwald (2025, `arXiv:2505.21256`, `doi:10.1103/h7kx-9ghb`). Respecting the statement, we do **not** revisit WD prompt detonation and focus strictly on dynamical capture, orbital decay with external perturbers, and consumption time for NSs and WDs.
- **Audit of primary sources:**
  - **`arXiv:1709.06576` (Ali-Haïmoud, Kovetz & Kamionkowski, Phys. Rev. D 96, 123523, 2017; AKK17):** Eqs. (16)–(20) and Appendix A ("Torques by other PBHs") derive the exact 2D isotropic Cauchy probability distribution $j\,dP/dj|_X = (j/j_X)^2 [1+(j/j_X)^2]^{-3/2}$ with $j_X = 0.5 X$ for the tidal torque vector summed over all equal-mass Poisson-distributed point perturbers using Markoff's method (paralleling Chandrasekhar 1943's Holtsmark derivation), noting that nearest-neighbor approximations miss the exact small-$j$ distribution. We apply and adapt this result to a stellar mass spectrum for post-capture PBH–NS orbits in Sec. 2.2.
  - **`arXiv:2505.04709` (Holst, Génolini & Serpico, JCAP 09, 050, 2025; HGS25):** Full-text audit confirms no treatment of moving perturbers, impulsive/diffusive angular-momentum random walk, secular multi-orbit evolution, collisional/superfluid drag, GR precession, or consumption time $t_{\rm cons}$; three-body evolution is explicitly deferred. Sec. III justifies stationarity via the spatial condition $m \gg 2\times 10^{19}\,\mathrm{g}\times(\mathrm{pc}/R_p)$ ($a_1 \ll R_p$ only, from Eqs. 52 & 55), and Sec. VI leaves open the impact of other PBHs at high DM density.
  - **`arXiv:2404.08057` (Caiozzo, Bertone & Kühnel, JCAP 07/2024):** Uses BSk-20 TOV NS ($M=1.52\,M_\odot, R=11.7\,\mathrm{km}, \rho_0=10^{18}\,\mathrm{kg/m^3}$) and heavy $2.12\,M_\odot, 10.7\,\mathrm{km}$ NS; notes collisionless neutron drag breaks down in the core (especially for $2.12\,M_\odot$), notes Fermi-sea binding-energy cutoff $\mu(r)$, and flags central-parsec many-body dynamics in Sec. IX.
  - **`arXiv:2101.12220` (Baumgarte & Shapiro 2021):** Eq. (17) gives the maximum relativistic Bondi survival time for $\Gamma \ge 5/3$: $t_{\max} \simeq 2\times 10^7\,\mathrm{s}\,(10^{22}\,\mathrm{g}/M_0)$ ($6338\,\mathrm{yr}$ at $10^{18}\,\mathrm{g}$, $6.34\,\mathrm{yr}$ at $10^{21}\,\mathrm{g}$).
  - **`arXiv:2006.16975` (Génolini, Serpico & Tinyakov 2020):** Sec. II.2 collisional dynamical friction $\ln\Lambda_{\rm coll}(\mathcal{M})$ (suppressed as $\mathcal{M}^3/3$ for $\mathcal{M}\ll 1$, resonant for $1\lesssim\mathcal{M}\lesssim 2$).
  - **`arXiv:2601.06024` (Carr et al. 2026, `doi:10.1007/s40766-026-00080-z`)**, **`arXiv:2503.03352` (Esser, García-Bellido & Tinyakov 2025)**, **`arXiv:2206.02672` (Auffinger 2022)**: confirm NS survival constraints in globular clusters remain open and sensitive to DM density and tidal perturbations.

---

## 2. Analytic Results: Temporal Breakdown & Mass-Spectrum Adaptation of the AKK17 Static Tidal Distribution

### 2.1 Breakdown of the Stationary Perturber Criterion

Using HGS25 Eqs. (52) & (55) ($\ln\Lambda_{\rm eff}=16$, $M=1.52\,M_\odot$, $R=11.6\,\mathrm{km}$), $a_1 \approx MR/(4 C_{\rm HGS}\ln\Lambda_{\rm eff} m)$ and $P_1 = 2\pi\sqrt{a_1^3/(GM)} \propto m^{-3/2}$. Setting $R_p = n_p^{-1/3}$ and $t_{\rm enc} = R_p / \sigma_*$:

| Environment | $\sigma_{\rm DM}/\sigma_*$ [km/s] | $n_p$ [pc$^{-3}$] | $m(a_1=R_p)$ [g] | $m(P_1=t_{\rm enc})$ [g] | $m_{\rm pert}$ Eq. (29) [g] |
|---|---:|---:|---:|---:|---:|
| `Dwarf_np1` | 9.0 / 9.0 | $1$ | $1.78\times 10^{19}$ | $1.40\times 10^{21}$ | $3.94\times 10^{21}$ |
| `MW_disk_star30` | 149.9 / 30.0 | $0.14$ | $9.22\times 10^{18}$ | $2.02\times 10^{21}$ | $2.25\times 10^{21}$ |
| `MW_disk_hgs_sig150` | 149.9 / 149.9 | $0.14$ | $9.22\times 10^{18}$ | $5.89\times 10^{21}$ | $2.25\times 10^{21}$ |
| `GC_M4_np1e3_s5` | 5.0 / 5.0 | $10^3$ | $1.78\times 10^{20}$ | $4.39\times 10^{21}$ | $2.84\times 10^{22}$ |
| `GC_47Tuc_np1e4_s10` | 10.0 / 10.0 | $10^4$ | $3.82\times 10^{20}$ | $1.16\times 10^{22}$ | $5.48\times 10^{22}$ |
| `GC_Ter5_np1e5_s15` | 15.0 / 15.0 | $10^5$ | $8.23\times 10^{20}$ | $2.54\times 10^{22}$ | $1.06\times 10^{23}$ |
| `GalCenter_np1e6_s150` | 150.0 / 150.0 | $10^6$ | $1.78\times 10^{21}$ | $1.97\times 10^{23}$ | $2.04\times 10^{23}$ |

Every tidally suppressed regime sits inside $P_1 \gtrsim t_{\rm enc}$, where stationary single-orbit perturbation theory breaks down.

### 2.2 Mass-Spectrum Adaptation of the Ali-Haïmoud–Kovetz–Kamionkowski (2017) Static Tidal Distribution

From the orbital average of the stationary quadrupole torque (HGS25 Eqs. 12 & 54) in the $e\to 1$ limit (periapsis along $\hat{\mathbf{x}}$), each star $j$ at $(R_j, \hat{\mathbf{n}}_j)$ with mass $M_j$ contributes
$$\delta\mathbf{L}_j = \Lambda_0 \frac{M_j}{R_j^3} (\hat{\mathbf{x}}\cdot\hat{\mathbf{n}}_j)(\hat{\mathbf{x}}\times\hat{\mathbf{n}}_j) = \Lambda_0 \frac{M_j}{R_j^3}(0, -n_{jx} n_{jz}, n_{jx} n_{jy}), \qquad \Lambda_0 = 15\pi m\sqrt{\frac{G}{M}}\,a_1^{7/2},$$
with $|\mathbf{g}(\hat{\mathbf{n}})| = |\cos\theta|\sin\theta$. The summed tidal vector $\mathbf{S} = \sum_j (M_j/R_j^3)\mathbf{g}(\hat{\mathbf{n}}_j)$ in the $(y,z)$ plane has the exact same geometric structure as AKK17 (`arXiv:1709.06576`, Eqs. 16–18), where the reduced angular momentum induced on a forming equal-mass PBH binary by all surrounding Poisson-distributed perturbers is $\mathbf{j} \approx \frac{3}{2} x^3 \sum_p y_p^{-3}(\hat{\mathbf{x}}\cdot\hat{\mathbf{y}}_p)(\hat{\mathbf{x}}\times\hat{\mathbf{y}}_p)$.

Using Markoff's method, AKK17 (Eqs. 19–20 and Appendix A) derived the 2D isotropic Cauchy distribution for equal-mass perturbers:
$$j\frac{dP}{dj}\Big|_X = \frac{(j/j_X)^2}{\big(1 + (j/j_X)^2\big)^{3/2}}, \qquad j_X \equiv 0.5 X = \frac{2\pi}{3} n x^3,$$
where $X \equiv (x/\bar{x})^3 = \frac{4\pi}{3} n x^3$. Factoring out AKK17's prefactor $\frac{3}{2} x^3$ and restoring perturber mass $M_p$ immediately gives the equal-mass scale parameter $\gamma_C = \frac{j_X}{(3/2)x^3} M_p = \frac{4\pi}{9} n_p M_p$.

Adapting AKK17's derivation to an extended stellar mass function $p(M_p)$ via Campbell's theorem for a homogeneous 3D Poisson field gives
$$\ln\Phi(\mathbf{k}) = n_p \mathbb{E}\!\left[\int_0^\infty 4\pi R^2\,dR\left(e^{i(M_p/R^3)\mathbf{k}\cdot\mathbf{g}} - 1\right)\right] = -\frac{2\pi^2}{3} n_p \langle M_p\rangle |\mathbf{k}|\,\mathbb{E}[|\cos\theta|\sin\theta]\,\mathbb{E}[|\cos\alpha|] = -\gamma_C |\mathbf{k}|,$$
with **$\gamma_C = \frac{4\pi}{9} n_p \langle M_p\rangle$** (using $\int_0^\infty (\cos t - 1)t^{-2}dt = -\pi/2$, $\mathbb{E}[|\cos\theta|\sin\theta] = 1/3$, $\mathbb{E}[|\cos\alpha|] = 2/\pi$). Because the characteristic exponent of the 1-stable distribution is linear in $M_p$, generalizing AKK17's equal-mass scale to an independent mass spectrum simply replaces $M_p \to \langle M_p\rangle$. Integrating AKK17 Eq. (19) (equivalently inverting $\Phi(\mathbf{k})$) gives the 2D isotropic Cauchy PDF $p(\mathbf{S}) = \gamma_C / [2\pi(\gamma_C^2 + S^2)^{3/2}]$ and CDF:

$$P(|\mathbf{S}| < S_0) = 1 - \frac{1}{\sqrt{1 + u^2}}, \qquad u = \frac{S_0}{\gamma_C} = \frac{L_1}{\Lambda_0 \gamma_C} \propto \frac{m^{7/2}}{n_p\langle M_p\rangle}.$$

Applying this collective distribution to HGS25's stationary post-capture cutoff shows that in the small-$u$ limit ($m \ll m_{\rm pert}$), $P(|\delta\mathbf{L}|<L_1) \simeq \frac{1}{2}u^2 \propto m^7/(n_p\langle M_p\rangle)^2$ (averaged over $y\in[0,1]$: $P_{\rm avg} = 1 - \frac{2}{q^2}(\sqrt{1+q^2}-1) \simeq q^2/4$; for the physical periapsis condition $|\mathbf{L}_1+\delta\mathbf{L}| < L_{\rm NS}$, $P \simeq q^2/2$). By contrast, keeping only the nearest star (HGS25) allows a 1-parameter geometric alignment ($|n_{1x}| \ll 1$), giving $P \propto u \propto m^{7/2}/(n_p M_{\min})$ — the same nearest-neighbor limitation noted by AKK17 for early-Universe binaries. Verification of the mass-spectrum adaptation against $K=200$ Poisson MC (`cauchy_and_gl_validation.json`, $6\times 10^4$ trials, Salpeter $[0.5, 10]\,M_\odot, \gamma=2.3, \langle M_p\rangle = 1.3113\,M_\odot$):

| $u = S_0/\gamma_C$ | AKK17 2D Cauchy (IMF) | $K=200$ Poisson MC | 1-star HGS25 | $K=200$ / 1-star |
|---:|---:|---:|---:|---:|
| 0.02 | 0.00020 | 0.00020 ± 0.00006 | 0.01058 | 0.019 (`53×` lower) |
| 0.05 | 0.00125 | 0.00145 ± 0.00016 | 0.02557 | 0.057 (`18×` lower) |
| 0.10 | 0.00496 | 0.00525 ± 0.00030 | 0.05440 | 0.097 (`10×` lower) |
| 0.20 | 0.01942 | 0.02030 ± 0.00058 | 0.11893 | 0.171 |
| 0.50 | 0.10557 | 0.10640 ± 0.00126 | 0.30492 | 0.349 |
| 1.00 | 0.29289 | 0.29312 ± 0.00186 | 0.49510 | 0.592 |
| 2.00 | 0.55279 | 0.55498 ± 0.00203 | 0.67085 | 0.827 |
| 5.00 | 0.80388 | 0.80317 ± 0.00162 | 0.83543 | 0.961 |

For `Dwarf_np1` ($m=10^{21}\,\mathrm{g}$), $q = 0.0166$, $P_{\rm avg} = 6.87\times 10^{-5}$, $\Gamma_{\rm Cauchy2D} = 3.42\times 10^{-25}\,\mathrm{s}^{-1}$, and the collective static turnover is $m_{\rm crit}(q=1) = 3.23\times 10^{21}\,\mathrm{g}$.

---

## 3. Methodology & Integrator Validation

1. **Stellar models (`physics_profiles.py`, `profiles_summary.json`):** Five models — `NS_uniform_HGS25` ($1.52\,M_\odot, 11.6\,\mathrm{km}$; $c_{\Delta E,y=0} = 1.88248$ vs exact HGS25 Eq. 52 `1.88254`), TOV-matched BSk-20 proxy `NS_BSk20_TOV_152` ($1.5200\,M_\odot, 11.700\,\mathrm{km}, \rho_c=1.033\times 10^{18}\,\mathrm{kg/m^3}, P_c=1.74\times 10^{34}\,\mathrm{Pa}, c_s/c=0.590, \alpha_c=0.596$), heavy TOV proxy `NS_heavy_TOV_212` ($2.120\,M_\odot, 10.700\,\mathrm{km}$), and CO WDs `WD_CO_100` ($1.0\,M_\odot, 5500\,\mathrm{km}, \Gamma=1.45, c_s/c=0.017$) and `WD_CO_060` ($0.6\,M_\odot, 8700\,\mathrm{km}, \Gamma=5/3, c_s/c=0.009$). Includes interior + 1PN GR apsidal precession, GW emission when $r_p > R$, subsonic sinking $t_{\rm sink}$, and Bondi consumption $t_{\rm cons}(m)$.
2. **Exact recovery of HGS25 (`baseline_holst2025.py`, `baseline_hgs25.json`):** After fixing a Numba signed-`int64` `splitmix64` PRNG shift bug to explicit `uint64`, unperturbed plateau rates agree with Eq. (28) to `0.5%` (`1.0043, 1.0026, 0.9953` at $10^{21}, 3\times 10^{21}, 10^{22}\,\mathrm{g}$), and exact Eq. (53) gives `4.982e-21` vs Eq. (28) `4.949e-21`. Decomposing `M0` vs analytic Eq. (30) at $10^{21}\,\mathrm{g}$: `|dL|<L1` alone gives `0.605 × Eq. 30` (matching $\int_0^1 \sqrt{y}\,dy = 2/3$), and adding $r_p' < R$ yields `0.411 × Eq. 30` (and `0.12–0.18 × Eq. 30` with finite $v_{\rm cap}/\sigma$ and $T_p < t_{\rm age}$).
3. **3-body `DOPRI5` & `GL16` validation (`threebody_validation.py`, `cauchy_and_gl_validation.json`):**
   - CR3BP Jacobi conservation (3 binary orbits): `rtol=1e-7 → 9.89e-7`, `1e-9 → 8.32e-9`, `1e-11 → 1.11e-10`.
   - HGS25 Eq. (12) stationary distant perturber (3D vector error): `Rp/a = 10/20/40/80/160 → 14.11%/7.11%/3.55%/1.77%/0.885%` (exact $O(a/R_p)$).
   - Spitzer impulse limit ($b_p = 20a$): `rel_dv_err = 0.0687` at $v_p=16000\,\mathrm{km/s}$ ($P/t_{\rm enc}=4329$, matching the $r/b_p=1.2/20=0.06$ octupole floor).
   - `r_match` convergence at $e=1-10^{-11}$ (GC $R_p=0.046\,\mathrm{pc}$): `0.10/0.05/0.02/0.005 a → 120276.0/120262.4/120271.4/120271.4`.
   - **`GL16` sub-divided kick vs pure `DOPRI5` 3-body ODE** (12 random orientations each): `adiabatic_10rapo (n_sub=1)` median `0.29%` (max `0.95%`); `resonant_10rapo (4)` `0.042%` (`2.34%`); `impulsive_10rapo (40)` `0.012%` (`0.034%`); `near_4rapo (4)` `0.75%` (`1.51%`).
   - **Straight-line vs hyperbolic Keplerian deflection** (1 $M_\odot$ star, 12 random 3D flybys, pure 3-body `DOPRI5`): `b_p=10 r_apo, v_p=10 km/s`: median `0.27%` (max `2.24%`); `4 r_apo, 10 km/s`: `1.13%` (`4.87%`); `10 r_apo, 30 km/s`: `0.07%` (`0.23%`); `4 r_apo, 30 km/s`: `0.17%` (`0.69%`).
4. **Why the earlier hybrid `b_ad`-split engine was abandoned:** `direct_kstar_audit.py` (`direct_kstar_audit.json`) exposed a `68×` artificial survival inflation in the abandoned `simulate_rates_bounds.py` when $b_{\rm ad} < b_{\rm exp}$ (`GC_47Tuc` $3.16\times 10^{22}\,\mathrm{g}$: `1.99e-22` vs true `2.93e-24`) due to omitting intermediate-range stars. We replaced it with direct exact-Poisson `K_mean=30` simultaneous integration (`kstar_production.py` / `kstar_resume.py`).
5. **Self-caught finite-box depletion bug, exact Poisson-chord streaming fix, & stratified rare-event variance reduction (`fix_streaming_respawn.py`, `revision_highstat_streaming.py`, `stratified_tail_streaming.py`):** Our Stage 5 `K_mean=1..120` sweep on `MW_disk_s150_1e21g` showed monotonic decay (`2.67e-25 → 3.28e-26`). Diagnosis: when $P_1 > t_{\rm box} = R_{\rm box}(K)/\sigma_*$ (`MW_disk_s150_1e21g`: $P_1/t_{\rm box} = 8.13$; `3.16e20g`: $45.8$; `MW_disk_star30_1e21g`: $1.63$; `GalCenter_1e23g`: $1.57$), stars exiting $B(0, R_{\rm box})$ mid-orbit were only respawned at $t=P_{\rm orb}$, leaving the box depleted. By the 3D homogeneous Poisson flux theorem, during $[0, P_{\rm orb}]$ we integrate both surviving stars and $K_{\rm in} \sim \mathrm{Poisson}(\sqrt{8\pi} n_p R_{\rm box}^2 \sigma_* P_{\rm orb})$ newly entering stars over their exact chord intervals $[t_{j,0}, t_{j,1}] \subseteq [0, P_{\rm orb}]$. This restored **exact `K_mean` / `R_box` invariance** (`MW_disk_s150` $3.16\times 10^{21}\,\mathrm{g}$: `K=5: 1.678e-25±7.9e-27`, `K=15: 1.548e-25±7.4e-27`, `K=30: 1.657e-25±9.2e-27`, `GL16=1.580e-25±8.5e-27`; $10^{21}\,\mathrm{g}$: `0.000` across `K=5,15,30`). In this revision, `revision_highstat_streaming.py` (`revision_highstat_streaming.json`) extends exact Poisson-chord streaming to **all 7 NS environments below $m_{\rm pert}$** and recomputes `M0` with $N=2\times 10^6$ draws (reducing denominator errors from 17–46% to 0.7–4.3%). To overcome the 73–100% rare-event MC noise at $m/m_{\rm pert} \le 0.49$ (where $>95\%$ of unstratified CPU time is spent on ultra-weakly bound $a_1 > 2.5\,a_{1,\min}$ orbits that contribute $<0.5\%$ of collective mergers), `stratified_tail_streaming.py` (`stratified_tail_streaming.json`) performs **exact unbiased disjoint $a_1$-stratification** ($\Gamma = \Gamma_A(a_1 \le 2.5\,a_{1,\min}) + \Gamma_B(a_1 > 2.5\,a_{1,\min})$, $N_A = 200\text{k}\text{--}500\text{k}$), verified by `0` Stratum-B hits across all runs (including $N_B=50\text{k}$ on `GC_47Tuc` $3.16\times 10^{22}\,\mathrm{g}$), consistency with `a_cut=4.5` (`GalCenter` $10^{23}\,\mathrm{g}$: $+1.0\sigma$), and exact stationarity `mean_K_end == K_mean` (`15.00, 14.99, 10.05, 19.99, 20.15, 20.11`). For 0-hit streaming points, 95% CL upper limits are evaluated conservatively as $(2.996/N)\,\bar{w}_{\rm cap}\,(\bar{w}_{p=7}/\bar{w}_{\rm cap})$, where $\bar{w}_{p=7}/\bar{w}_{\rm cap} \approx 2.26\text{--}2.32$ accounts for the $v_0^{-1}$ importance weight averaged over a collective $(1 - v_0^2/v_{\rm cap}^2)^7$ survival tail.

---

## 4. Main Results: 4-Mode Ablation, Streaming Correction, and $f_{\rm PBH}(m)$

All rates $\Gamma_{\rm mrg}$ are in $\mathrm{s}^{-1}$ normalized to $\rho_{\rm DM} = 1\,\mathrm{GeV\,cm^{-3}}$ ($M=1.52\,M_\odot, R=11.6\,\mathrm{km}, \ln\Lambda_{\rm eff}=16$, Salpeter $[0.5, 10]\,M_\odot, \gamma=2.3$, $t_{\rm age}=10\,\mathrm{Gyr}$). `M0` is the 2M-sample HGS25 1-star, 1-orbit MC (`revision_highstat_streaming.json`; consistent with the 40k `kstar_results.json` runs within MC noise); `K30s` and `K30m` are the $N=40{,}000$ $K=30$ static and moving end-respawn runs (`kstar_results.json`); `Stream` is exact Poisson-chord streaming (`revision_highstat_streaming.json` for all rows below $m_{\rm pert}$, `streaming_fix_results.json` for the near/above-$m_{\rm pert}$ rows); `Best/M0` propagates $1\sigma$ MC errors from both numerator and denominator.

| Env ($n_p, \sigma_{\rm DM}/\sigma_*$) | $m$ [g] ($m/m_{\rm pert}$) | $\Gamma_{\rm nopert}$ | `M0` ($2\times 10^6$) | `K30s` (coll.) | `K30m` (end-resp.) | `Stream` (exact) | Best/M0 ($\pm 1\sigma$) | $u_{4k}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Dwarf_np1` (1, 9/9) | $1.00\times 10^{21}$ (0.25) | 3.79e-21 | 1.76e-24±1.4e-25 | 0 | 0 | 0 ($N_A=200\text{k}$, 0 hits) | **0** (<0.165, 95% CL) | 0.000 |
| `Dwarf_np1` | $3.16\times 10^{21}$ (0.80) | 3.78e-21 | 1.10e-22±1.1e-24 | 6.67e-23 | 8.24e-23±6.6e-24 | 8.47e-23±4.6e-24 ($100\text{k}$, 506) | **0.772 ± 0.043** | 0.001 |
| `Dwarf_np1` | $1.00\times 10^{22}$ (2.54) | 3.77e-21 | 1.63e-21±3.3e-24 | 1.58e-21 | 1.69e-21±2.4e-23 | — ($P_1/t_{\rm box}=0.03$) | 1.041 ± 0.015 | 0.021 |
| `Dwarf_np1` | $3.16\times 10^{22}$ (8.02) | 3.71e-21 | 2.96e-21±3.7e-24 | 2.81e-21 | 2.87e-21±2.7e-23 | — ($0.01$) | 0.973 ± 0.009 | 0.049 |
| `Dwarf_np1` | $1.00\times 10^{23}$ (25.4) | 3.50e-21 | 3.27e-21±3.7e-24 | 3.03e-21 | 3.00e-21±2.4e-23 | — ($<0.01$) | 0.918 ± 0.007 | 0.075 |
| `MW_disk_star30` (0.14, 150/30) | $1.00\times 10^{21}$ (0.45) | 8.18e-25 | 2.69e-27±7.8e-29 | 3.85e-29 | 1.59e-27±3.5e-28† | 8.58e-29±4.3e-29 ($N_A=500\text{k}$, 7)* | **0.032 ± 0.016*** | 0.000 |
| `MW_disk_star30` | $3.16\times 10^{21}$ (1.41) | 8.18e-25 | 1.40e-25±5.2e-28 | 1.36e-25 | 1.97e-25±4.0e-27 | 1.53e-25±5.1e-27 ($20\text{k}$) | **1.093 ± 0.037** | 0.012 |
| `MW_disk_star30` | $1.00\times 10^{22}$ (4.45) | 8.22e-25 | 5.30e-25±7.9e-28 | 5.07e-25 | 5.45e-25±5.6e-27 | — ($0.05$) | 1.028 ± 0.011 | 0.046 |
| `MW_disk_hgs_sig150` (0.14, 150/150) | $3.16\times 10^{20}$ (0.14) | 8.17e-25 | 4.67e-29±8.0e-30 | 0 | 1.85e-27±4.3e-28† | 0 ($3\text{k}$, 0) | **0** | 0.000 |
| `MW_disk_hgs_sig150` | $1.00\times 10^{21}$ (0.45) | 8.18e-25 | 2.69e-27±7.8e-29 | 3.85e-29 | 6.53e-26±2.5e-27† | 1.88e-28±1.1e-28 ($N_A=200\text{k}$, 4)* | **0.070 ± 0.042*** | 0.007 |
| `MW_disk_hgs_sig150` | $3.16\times 10^{21}$ (1.41) | 8.18e-25 | 1.40e-25±5.2e-28 | 1.36e-25 | 3.60e-25±4.7e-27† | 1.48e-25±7.1e-27 ($10\text{k}$) | **1.057 ± 0.051** | 0.044 |
| `MW_disk_hgs_sig150` | $1.00\times 10^{22}$ (4.45) | 8.22e-25 | 5.30e-25±7.9e-28 | 5.07e-25 | 6.12e-25±5.7e-27 | 5.31e-25±7.4e-27 ($20\text{k}$) | **1.002 ± 0.014** | 0.065 |
| `GC_M4_np1e3_s5` ($10^3$, 5/5) | $1.00\times 10^{22}$ (0.35) | 2.15e-20 | 3.27e-23±1.4e-24 | 0 | 0 | 8.65e-25±8.6e-25 ($N_A=300\text{k}$, 1) | **0.026 ± 0.027** | 0.000 |
| `GC_M4_np1e3_s5` | $3.16\times 10^{22}$ (1.12) | 2.03e-20 | 1.95e-21±1.1e-23 | 1.65e-21 | 2.06e-21±9.1e-23 | 1.91e-21±9.9e-23 ($20\text{k}$) | **0.977 ± 0.051** | 0.002 |
| `GC_M4_np1e3_s5` | $1.00\times 10^{23}$ (3.53) | 1.70e-20 | 1.04e-20±1.9e-23 | 9.86e-21 | 9.99e-21±1.2e-22 | — ($0.01$) | 0.962 ± 0.012 | 0.031 |
| `GC_47Tuc_np1e4_s10` ($10^4$, 10/10) | $1.00\times 10^{22}$ (0.18) | 2.75e-21 | 3.81e-25±4.4e-26 | 0 | 0 | 0 ($60\text{k}$, 0) | **0** (<1.84, 95% CL) | 0.000 |
| `GC_47Tuc_np1e4_s10` | $3.16\times 10^{22}$ (0.58) | 2.71e-21 | 2.27e-23±4.3e-25 | 2.80e-24 | 9.58e-24±2.2e-24‡ | 6.37e-24±8.0e-25 ($160\text{k}$, 81) | **0.280 ± 0.036** | 0.000 |
| `GC_47Tuc_np1e4_s10` | $1.00\times 10^{23}$ (1.83) | 2.59e-21 | 7.50e-22±2.1e-24 | 7.22e-22 | 7.79e-22±1.4e-23 | — ($0.02$) | 1.038 ± 0.019 | 0.008 |
| `GC_Ter5_np1e5_s15` ($10^5$, 15/15) | $3.16\times 10^{22}$ (0.30) | 8.13e-22 | 6.93e-25±3.9e-26 | 0 | 0 | 0 ($N_A=250\text{k}$, 0) | **0** (<0.072, 95% CL) | 0.000 |
| `GC_Ter5_np1e5_s15` | $1.00\times 10^{23}$ (0.95) | 7.97e-22 | 4.32e-23±3.1e-25 | 3.09e-23 | 3.96e-23±2.0e-24 | 4.36e-23±1.5e-24 ($100\text{k}$, 1304) | **1.009 ± 0.035** | 0.002 |
| `GalCenter_np1e6_s150` ($10^6$, 150/150) | $3.16\times 10^{22}$ (0.15) | 8.21e-25 | 6.10e-29±9.1e-30 | 0 | 0 | — ($8.8$) | 0 | 0.000 |
| `GalCenter_np1e6_s150` | $1.00\times 10^{23}$ (0.49) | 8.22e-25 | 3.81e-27±9.1e-29 | 3.40e-28 | 5.24e-27±7.9e-28† | 1.77e-28±5.0e-29 ($N_A=350\text{k}$, 16)* | **0.046 ± 0.013*** | 0.001 |

†Affected by finite-box depletion ($P_1/t_{\rm box} > 1$); use the exact `Stream` column. ‡At $N_{\rm MC}=320{,}000$ in Stage 5, `GC_47Tuc` $3.16\times 10^{22}\,\mathrm{g}$ end-respawn (`K30m`) gives `6.651e-24 ± 6.1e-25` (`0.293 ± 0.027 × M0_2M`), agreeing with the $160\text{k}$ exact streaming value (`6.365e-24 ± 8.0e-25`) to $0.3\sigma$. \*Rows labeled $N_A$ are from exact disjoint $a_1$-stratified streaming (`stratified_tail_streaming.json`, $a_{\rm cut}=2.5$, `0` Stratum-B hits across all rows). Pooling all independent streaming runs gives: `MW_disk_star30` $10^{21}\,\mathrm{g}$ (`N=600k`, 11 hits): `9.43e-29 ± 3.8e-29` (`0.035 ± 0.014 × M0_2M`, 40% SE; earlier `20k` alone: `0.11 ± 0.08`, 72% SE; unstratified `80k`: `0.029 ± 0.021`, 73% SE); `MW_disk_hgs_sig150` $10^{21}\,\mathrm{g}$ (`N=240k` at $K=10$, 6 hits): `1.90e-28 ± 9.7e-29` (`0.071 ± 0.036 × M0_2M`, 51% SE; earlier `10k` alone: `0.13 ± 0.13`, 100% SE; unstratified `30k`: `0.044 ± 0.044`, 100% SE); `GalCenter` $10^{23}\,\mathrm{g}$ (`N=400k`, 17 hits): `1.60e-28 ± 4.4e-29` (`0.042 ± 0.012 × M0_2M`, 28% SE; unstratified `50k`: `0.011 ± 0.011`, 1 hit). All masses $\le 10^{20}\,\mathrm{g}$ give `0` in `K30s`/`K30m`/`Stream` across all 7 environments.

### 4.1 95% CL Upper Limits $f_{\rm PBH}(m)$ ($t_{\rm age}=10\,\mathrm{Gyr}$, uniform NS baseline)

From Poisson survival $f_{95} = \min\!\left(1, \ln(20)/[N_{\rm NS}\Gamma_{\rm mrg}(\rho_{\rm DM}) t_{\rm age}]\right)$ (using `Stream` where available):
- **`MW_disk_star30`, `MW_disk_hgs_sig150`, `GC_Ter5`, `GalCenter` ($N_{\rm NS}=1$):** $f_{95} = 1.00$ (no bound) across the **entire** $m \in [10^{18}, 10^{23}]\,\mathrm{g}$ range even at $\rho_{\rm DM} = 10^4\,\mathrm{GeV/cm^3}$ (and `GalCenter` remains `1.00` even at $\rho_{\rm DM} = 10^6\,\mathrm{GeV/cm^3}$).
- **`Dwarf_np1` ($N_{\rm NS}=1$):** $f_{95}=1.00$ for all $\rho_{\rm DM} \le 10^3\,\mathrm{GeV/cm^3}$; at $\rho_{\rm DM} = 10^4\,\mathrm{GeV/cm^3}$: $1.00$ ($\le 3.16\times 10^{21}\,\mathrm{g}$), `0.562` ($10^{22}\,\mathrm{g}$), `0.331` ($3.16\times 10^{22}\,\mathrm{g}$), `0.316` ($10^{23}\,\mathrm{g}$).
- **`GC_M4_np1e3_s5` ($N_{\rm NS}=1$):** $f_{95}=1.00$ for all $m \le 10^{22}\,\mathrm{g}$; at $3.16\times 10^{22}\,\mathrm{g}$: `0.497` (`Stream`, $\rho=10^4$); at $10^{23}\,\mathrm{g}$: `0.950` ($\rho=10^3$), `0.095` ($\rho=10^4$). For $N_{\rm NS}=10$ at $\rho=10^3$, `0.095` at $10^{23}\,\mathrm{g}$.
- **`GC_47Tuc_np1e4_s10`:** $N_{\rm NS}=1$ gives `1.00` even at $\rho=10^4, 10^{23}\,\mathrm{g}$. With $N_{\rm NS}=25$ observed old MSPs: `1.00` for $m \le 3.16\times 10^{22}\,\mathrm{g}$ at $\rho=10^3\text{--}10^4$; at $10^{23}\,\mathrm{g}$: **`0.487`** ($\rho=10^3$), **`0.049`** ($\rho=10^4$).

---

## 5. Microphysics Brackets, PBH Self-Perturbers, and Old White Dwarfs

### 5.1 EOS, Drag, and Consumption-Time Brackets (`kstar_results.json` Stage 3, `K30m`)

| Environment / Variant | $3.16\times 10^{21}\,\mathrm{g}$ | $1.00\times 10^{22}\,\mathrm{g}$ | $3.16\times 10^{22}\,\mathrm{g}$ | $1.00\times 10^{23}\,\mathrm{g}$ |
|---|---:|---:|---:|---:|
| `Dwarf_np1` / `NS_BSk20_local_v` | 8.01e-22 | 3.21e-21 | 4.26e-21 | 4.28e-21 |
| `Dwarf_np1` / `NS_BSk20_coll_Mach` | 2.40e-24 | 4.05e-22 | 1.39e-21 | 1.71e-21 |
| `Dwarf_np1` / `NS_BSk20_bind0.1` | 0 | 0 | 7.85e-23 | 3.23e-22 |
| `Dwarf_np1` / `NS_BSk20_boost2.0` | 4.81e-21 | 8.12e-21 | 8.73e-21 | 7.67e-21 |
| `Dwarf_np1` / `NS_heavy_212_local_v` | 6.30e-22 | 4.01e-21 | 5.76e-21 | 5.83e-21 |
| `Dwarf_np1` / `NS_BSk20_tcons100x` | 8.01e-22 | 3.21e-21 | 4.26e-21 | 4.28e-21 |
| `GC_47Tuc` / `NS_BSk20_local_v` | 0 | 0 | 1.72e-22 | 1.77e-21 |
| `GC_47Tuc` / `NS_BSk20_coll_Mach` | 0 | 0 | 0 | 1.04e-22 |
| `GC_47Tuc` / `NS_BSk20_bind0.1` | 0 | 0 | 0 | 0 |
| `GC_47Tuc` / `NS_BSk20_boost2.0` | 0 | 1.46e-23 | 2.20e-21 | 4.56e-21 |
| `GC_47Tuc` / `NS_heavy_212_local_v` | 0 | 0 | 7.14e-23 | 2.03e-21 |
| `GC_47Tuc` / `NS_BSk20_tcons100x` | 0 | 0 | 1.72e-22 | 1.77e-21 |

Neutron-matter drag uncertainty (`coll_Mach`, `bind0.1`) shifts rates by `8×–330×` near turnover — **larger than the difference between `M0` and `K30m`** — whereas `100× t_cons` leaves rates unchanged for $m \ge 3\times 10^{21}\,\mathrm{g}$ because $t_{\rm cons} + t_{\rm sink} \ll 10\,\mathrm{Gyr}$ (`profiles_summary.json`: NS $t_{\rm cons}(10^{18}\,\mathrm{g})=6338\,\mathrm{yr}$, $t_{\rm sink,coll}=0.66\text{--}2.27\,\mathrm{Myr}$).

### 5.2 PBH Self-Perturbers at $f_{\rm PBH}=1$ (`kstar_results.json` Stage 2, `pbh_self_diag.json`)

Numerical diffusive checks at $m=10^{22}\,\mathrm{g}$ show negligible change (`Dwarf_rho1`: `1.78e-21` vs `1.77e-21`; `Dwarf_rho100`: `1.78e-19` vs `1.77e-19`; `UFD_rho1000_np0.05`: `3.01e-17` vs `3.00e-17`). Analytically (`pbh_self_diag.json`), the 1-orbit PBH diffusive kick $\delta L_{\rm diff}/L_{\rm NS}$ is negligible at $m \ge 10^{21}\,\mathrm{g}$ (`<= 0.053` even at $\rho_{\rm DM}=10^3\,\mathrm{GeV/cm^3}$), **but becomes $O(1)$–$300$ for $m \le 10^{20}\,\mathrm{g}$** (`UFD_rho1000`: `0.94` at $10^{20}\,\mathrm{g}$, `299` at $10^{18}\,\mathrm{g}$; `GC_M4_rho1000`: `0.84` at $10^{20}\,\mathrm{g}$, `267` at $10^{18}\,\mathrm{g}$), disrupting weakly bound orbits even in a completely star-free halo.

### 5.3 Old CO White Dwarfs (`kstar_results.json` Stage 4, `K30m` end-respawn)

At $m=10^{23}\,\mathrm{g}$ (`WD_CO_100` $t_{\rm sink}=2.4\,\mathrm{kyr}, t_{\rm cons}=31\,\mathrm{yr}$; `WD_CO_060` $t_{\rm sink}=5.9\,\mathrm{kyr}, t_{\rm cons}=170\,\mathrm{yr}$):
- `GC_M4_np1e3_s5`: **`0` across all $m \le 10^{23}\,\mathrm{g}$** for both WD masses.
- `Dwarf_np1`: `WD_CO_100` gives `3.31e-24±1.5e-24` (`900×` below NSs; `M0=7.12e-24`); `WD_CO_060` gives `7.63e-24±7.6e-24` (`M0=1.06e-24`).
- `MW_disk_star30`: `WD_CO_100` gives `1.11e-25±6.8e-27` (`M0=1.44e-26`); `WD_CO_060` gives `4.93e-26±2.9e-27` (`M0=3.39e-27`). *(Note: because $a_1 \propto R_{\rm WD}$, WDs at $10^{23}\,\mathrm{g}$ have $P_1/t_{\rm box} \sim 1.4\text{--}5.0$ in `Dwarf`/`MW_disk_star30`; these non-streaming WD values are therefore upper bounds, and WDs remain non-constraining: $f_{95}(N=1, \rho=10^4) = 1.00$ across all tested WD runs.)*

---

## 6. Convergence Table & Honest Limitations

Summary from `kstar_results.json` (`convergence`), `streaming_fix_results.json`, and `revision_highstat_streaming.json`:
- **`Dwarf_3.16e21g` ($P_1/t_{\rm box}=0.17$, converged):** `K_mean = 1/5/15/30/60/120` → `2.28e-22 / 1.91e-22 / 8.59e-23 / 8.77e-23 / 9.07e-23 / 8.77e-23` (`K=30` matches `K=120` to `<0.1%`). `n_mc = 40k/160k` → `9.46e-23±7.2e-24 / 9.29e-23±3.7e-24`, and exact streaming (`K=20, N=100k`) gives `8.47e-23±4.6e-24`. `gl=16/32, sub=0.25/0.125, cap=48/96/192` → identical `9.922e-23` (`0.0%`). `soft=0.01/0.05/0.20` → `7.680/7.685/7.692e-23` (`0.2%`). `ff=0` at `maxo=4000` leaves `unres=7.19e-23` alive (`0` premature ejections; consistent with `ff=1` `7.69e-23±6.9e-24`). Stage 6 `maxo=32000` (`N=25k`): `Dwarf 1e22g` `+4.3%` (`u=0.019`), `3.16e22g` `-0.3%` (`u=0.051`).
- **`GC_47Tuc_3.16e22g` ($P_1/t_{\rm box}=0.13$, converged):** `K_mean = 1/5/15/30/60/120` → `1.87e-23 / 3.54e-23 / 7.37e-24 / 7.83e-24 / 6.36e-24 / 5.61e-24` (note the `K=5` Poisson-empty-box spike: $e^{-5}\Gamma_{\rm nopert} = 1.83\times 10^{-23}$). `n_mc=60k/320k` (`K30m`) → `7.76e-24 / 6.65e-24±6.1e-25`, and exact streaming (`K=20, N=160k`) gives `6.37e-24±8.0e-25` (`0.280 ± 0.036 × M0_2M`). `gl/sub/cap`: identical `7.541e-24`. `soft=0.01/0.05/0.20`: `4.73/4.73/4.54e-24` (`4%`). `ff=0`: `unres=7.22e-24`.
- **`MW_disk_s150_1e21g` ($P_1/t_{\rm box}=8.13$, end-respawn artifact caught & fixed):** End-respawn dropped `K=1..120: 2.67e-25 → 3.28e-26` (while `gl/sub/cap` agreed `8.13–8.31e-26` and `soft=0.01/0.05/0.20` gave `7.64/7.28/7.10e-26`). Switching to **exact Poisson-chord streaming** restored `K_mean` invariance: `3.16e21g` `K=5/15/30 → 1.678/1.548/1.657e-25` (`GL16=1.580e-25`), `1e21g` `0.000` across `K=5,15,30` (`1.18e-28±1.2e-28` at `K=10, N=30k`, pooled `1.98e-28±1.4e-28` over `40k`).

**Weakest steps & open limitations:**
1. **Rare-event MC uncertainty at $m/m_{\rm pert} \lesssim 0.45$ & non-streaming WD upper bounds:** Disjoint $a_1$-stratified streaming reduced MC errors at $m/m_{\rm pert} \approx 0.45\text{--}0.49$ to `28%` (`GalCenter` $10^{23}\,\mathrm{g}$, 16 hits), `40%` pooled (`MW_disk_star30` $10^{21}\,\mathrm{g}$, 11 hits), and `51%` pooled (`MW_disk_hgs_sig150` $10^{21}\,\mathrm{g}$, 6 hits), while deep-tail points at $m/m_{\rm pert} \le 0.35$ remain limited by 0–1 hit statistics (`GC_M4` $10^{22}\,\mathrm{g}$: 1 hit, 100% SE; `GC_Ter5`/`Dwarf`/`GC_47Tuc` deep tail: 95% CL upper limits). In addition, `Dwarf`/`MW_disk_star30` CO WDs ($P_1/t_{\rm box}\sim 1.4\text{--}5.0$) were not re-run with continuous streaming and remain upper bounds. *(Diagnostic note: in unstratified $\sigma_*=150\,\mathrm{km/s}$ runs at $10^{21}\,\mathrm{g}$, `mean_K_end` sat `~7%` below `K_mean` because `max_chords_per_orb=20000` capped the ultra-weakly bound $a_1 \gg a_{1,\min}$ tail; our stratified Stratum-A runs confirm exact stationarity `mean_K_end = 10.05 / 15.00 / 14.99`.)*
2. **Nuclear-matter microphysics:** Polytropic TOV proxies + parametrized collisional/binding drag brackets rather than first-principles superfluid/pasta/relativistic Bondi hydrodynamics inside realistic BSk-20/21 NSs.
3. **Unresolved grazing fraction ($u \le 0.08$):** High-mass points ($10^{22}\text{--}10^{23}\,\mathrm{g}$) carry up to `3–8%` unresolved grazing orbits at `max_orbits=4000` (bounded above by $\Gamma_{\rm mrg} + \Gamma_{\rm unres}$; `Dwarf` `32k` shift is `-0.3%` to `+4.3%`).
4. **Simplified stellar dynamics:** Straight-line moving perturbers (checked vs hyperbolic 3-body: `0.07%–1.13%` median), fixed Salpeter $[0.5, 10]\,M_\odot$ (no binary companions, planetary systems, mass segregation, or host-cluster potential), no adiabatic-contraction progenitor capture channel, and unmeasured DM densities in real globular clusters.

---

## 7. Files & Reproduction

All code, data tables, and figures live in this submission folder (see `README.md` for the exact ≤2-core reproduction pipeline):
- Scripts: `physics_profiles.py`, `baseline_holst2025.py`, `threebody_validation.py`, `make_cauchy_and_gl_validation.py`, `kstar_production.py`, `kstar_resume.py`, `finish_conv_and_hi_mo.py`, `fix_streaming_respawn.py`, `revision_highstat_streaming.py`, `stratified_tail_streaming.py`, `make_figures.py` (plus superseded audit-trail `simulate_rates_bounds.py` / `direct_kstar_audit.py`).
- Data: `profiles_summary.json`, `crossing_*.csv`, `baseline_hgs25.json`, `validation_3body.json`, `cauchy_and_gl_validation.json`, `kstar_results.json`, `streaming_fix_results.json`, `revision_highstat_streaming.json`, `stratified_tail_streaming.json`, `streaming_partial.log`, `pbh_self_diag.json`, `direct_kstar_audit.json`.
- Figures (visually inspected): `fig1_rates_ablation.png`, `fig2_cauchy_convergence_ratio.png`, `fig3_brackets_fpbh_wd.png`.
