# Exact Flux-Conserving Attribution of the 2014 EUV Coronal-Hole vs. PFSS Open-Flux Discrepancy (PC-005939)

## 1. Executive Summary & Exact Claim

Using matched real solar observations and global 3D magnetohydrodynamic (MHD) coronal models across the eight Carrington Rotations **CR 2151–2158 (2014 May 31 – 2015 Jan 4)** spanning the September–October 2014 heliospheric open magnetic flux (OMF) surge (Heinemann et al. 2024, `arXiv:2402.12805`), we construct an **exact, flux-conserving, pixel-resolved decomposition** of the estimator discrepancy between EUV coronal-hole open flux $\Phi_{\mathrm{EUV}} = \sum_i |\int_{\mathrm{CH}_i} B_r\,dA|$ and Potential-Field Source-Surface (PFSS) open flux $\Phi_{\mathrm{PFSS}}(R_{\mathrm{ss}}) = \oint_{R_{\mathrm{ss}}} |B_r|\,dA = \int_{\mathcal{O}_P}|B_r(R_\odot)|\,dA$.

We anchor the PFSS open-versus-closed mapping directly against **Predictive Science Inc. (PSI) 3D thermodynamic MHD coronal solutions (MAS-T, `hmi_mast_mas_std_0201`/`0101`)** driven by the exact same pole-filled SDO/HMI boundary magnetograms (`br_r0.hdf`), cross-checked against **polytropic 3D MHD (MAS-P)**, **GONG-driven MAS-T**, **PSI official CHD CHMAP masks**, **four matched 2014 magnetogram products** (MAS-HMI pole-filled, JSOC `hmi.Synoptic_Mr_720s`, JSOC vector `hmi.B_synoptic_Br_small`, and 12-realization ADAPT-GONG both raw and unscaled), and **NASA OMNI2 1 AU in-situ OMF**.

### Main Quantitative Findings (Scoped to CR 2151–2158, Jun–Dec 2014)

1. **Exact reproduction of the 2014 discrepancy & 1 AU surge**: Across CR 2151–2158, 20-hour-averaged OMNI2 1 AU OMF rises from $4.15\times 10^{14}\ \mathrm{Wb}$ (CR 2152) to $10.18\times 10^{14}\ \mathrm{Wb}$ (CR 2157). Matched 3D MAS-T ($r=20\,R_\odot$, $r_{\mathrm{Pearson}}=0.949$ with OMNI2), PFSS ($R_{\mathrm{ss}}=2.5\,R_\odot$, $r=0.932$; 6-height mean $R_{\mathrm{ss}}\in[1.6,3.1]\,R_\odot$, $r=0.934$), and our calibrated limb-brightening-corrected AIA 193 Å dual-threshold EZSEG EUV-CH estimator ($r=0.925$) reproduce the Heinemann et al. (2024) ratio:
   - $\Phi_{\mathrm{EUV}} / \Phi_{\mathrm{PFSS}}(2.5\,R_\odot) = 33.5\text{–}41.2\%$ (8-CR mean $37.5\%$; $41.6\%$ using PSI's official CHD 5950 mask on CR 2153).
   - $\Phi_{\mathrm{EUV}} / \Phi_{\mathrm{PFSS,avg6}} = 26.6\text{–}34.1\%$ (8-CR mean $30.0\%$, squarely inside Heinemann et al.'s reported $26\text{–}55\%$).
   - $\Phi_{\mathrm{EUV}} / \Phi_{\mathrm{MAS\text{-}T}} = 21.7\text{–}36.6\%$ (8-CR mean $29.4\%$).

2. **Dominant origin of the discrepancy — genuinely open EUV-bright / active-region-adjacent footpoints (confirmed open by 3D thermodynamic MHD)**:
   At standard $R_{\mathrm{ss}}=2.5\,R_\odot$, the exact identity
   $$\Phi_{\mathrm{PFSS,foot}} - \Phi_{\mathrm{EUV}} = \Delta\Phi_{\mathrm{est}} + \Delta\Phi_{\mathrm{missed,polar}} + \Delta\Phi_{\mathrm{missed,AR/bright}} + \Delta\Phi_{\mathrm{missed,edge}} + \Delta\Phi_{\mathrm{PFSS\text{-}false\text{-}open}}$$
   (closed to machine precision $3.6\times 10^{-15}$ on footpoints, with Gauss-law residual median $0.58\%$ [max $1.13\%$ at $R_{\mathrm{ss}}=2.5$, max $1.48\%$ across all 48 runs] for PFSS and median $0.37\%$ [max $2.25\%$ on CR 2157] for MAS-T) gives the following **8-rotation mean [min, max]** partition of the net gap $\Phi_{\mathrm{PFSS}}(2.5) - \Phi_{\mathrm{EUV}} \in [1.01, 2.76]\times 10^{14}\ \mathrm{Wb}$:
   - **Missed EUV-bright / active-region-adjacent open footpoints** ($|\lambda|\le 60^\circ$, $I_{193}^{\mathrm{corr}}>I_{\mathrm{QS}}$ or $|B_r|>25\ \mathrm{G}$, **confirmed open in 3D MAS-T**): **$+84.4\%$ [$+70.8\%$, $+93.2\%$]** ($+0.71$ to $+2.58\times 10^{14}\ \mathrm{Wb}$; strictly EUV-bright $I_{193}^{\mathrm{corr}}>I_{\mathrm{QS}}$ alone accounts for $97.6\%$ [$94.6\%$, $100.0\%$] of this term across CRs, $97.8\%$ in total flux). In the **NOAA AR 12192** sector ($\lambda\in[-35^\circ,+5^\circ], \phi\in[210^\circ,290^\circ]$), 3D MAS-T open flux surges from $0.67\times 10^{14}\ \mathrm{Wb}$ (CR 2152) to **$2.02\times 10^{14}\ \mathrm{Wb}$** (CR 2156, $44\%$ of all global MHD open flux, accounting for **$84.0\%$ of the total CR 2152$\to$2156 MAS-T surge** and **$72.8\%$ of the PFSS(2.5) surge**), and **$100.0\%$ of it is missed by EUV coronal-hole masks**.
   - **Missed intermediate/quiet CH-boundary halos ($\le 5^\circ$) & detached small corridors** (confirmed open in 3D MAS-T): **$+27.5\%$ [$+19.1\%$, $+38.5\%$]** ($+0.28$ to $+0.87\times 10^{14}\ \mathrm{Wb}$).
   - **Missed high-latitude / polar footpoints** ($|\lambda|>60^\circ$, confirmed open in 3D MAS-T): only **$+3.6\%$ [$0.0\%$, $+12.9\%$]** ($0.00$ to $+0.13\times 10^{14}\ \mathrm{Wb}$; still only $0.02\text{–}0.25\times 10^{14}\ \mathrm{Wb}$ even with zero limb-brightening correction) because 2014 is solar-maximum pole reversal (north polar open flux $\le 0.08\times 10^{14}\ \mathrm{Wb}$, while $92\%$ of the southern $\lambda\le -45^\circ$ near-polar open flux is already captured by EUV masks).
   - **Within-mask non-local closed-loop masking bias ($\Delta\Phi_{\mathrm{est}}$)**: **$-21.5\%$ [$-26.3\%$, $-15.8\%$]** ($-0.27$ to $-0.69\times 10^{14}\ \mathrm{Wb}$). Opposite-polarity open-field cancellation inside EUV holes is essentially zero ($<0.01\times 10^{14}\ \mathrm{Wb}$). Instead, $\Delta\Phi_{\mathrm{est}}$ is **systematically negative** because EUV holes enclose unbalanced same-polarity flux on PFSS-closed high loops ($0.27\text{–}0.72\times 10^{14}\ \mathrm{Wb}$, half with apex $H>1.3\,R_\odot$, directly confirming Heinemann et al. 2026 `arXiv:2601.11080`). Because these non-local closed loops connect outside the hole, $\Phi_{\mathrm{EUV}}$ **overcounts** the true PFSS-open flux inside EUV masks by $32.2\text{–}84.6\%$ (mean $57.2\%$), partially masking an even larger outside-CH open-flux deficit (total confirmed missed open flux is $115.5\%$ [$105.4\%$, $123.1\%$] of the net gap!).
   - **Percolation-collapse barrier for EUV thresholding**: Raising a single brightness threshold $I_{193}^{\mathrm{corr}}/I_{\mathrm{QS}}$ from $0.55$ to $1.00$ captures only $43.7\%$ of MAS-T open flux in CR 2156; above $I/I_{\mathrm{QS}}\approx 1.0$, opposite-polarity quiet-Sun regions percolate into a giant connected component and $\Phi_{\mathrm{EUV}}=\sum_i|\int_{\mathrm{CH}_i}B_r\,dA|$ **collapses** from $3.49$ to $0.88\to 0.22\times 10^{14}\ \mathrm{Wb}$ while $40\%$ of genuine 3D MHD open flux sits at $I>1.5\,I_{\mathrm{QS}}$.

3. **Role of PFSS open-versus-closed mapping errors (strongly $R_{\mathrm{ss}}$-dependent and sign-reversing)**:
   - **At $R_{\mathrm{ss}}=2.5\,R_\odot$**: PFSS **false-open** error outside EUV masks (PFSS open, MAS-T closed) is minor: **$+5.9\%$ [$+2.4\%$, $+11.9\%$]** ($+0.04$ to $+0.33\times 10^{14}\ \mathrm{Wb}$). In fact, PFSS(2.5) exhibits a much larger **false-closed** error ($0.61\text{–}1.38\times 10^{14}\ \mathrm{Wb}$, mean $0.90\times 10^{14}\ \mathrm{Wb}$): solar-wind thermal pressure in 3D MAS-T opens additional loops so $\Phi_{\mathrm{MAS\text{-}T}} > \Phi_{\mathrm{PFSS}}(2.5)$ on **all 8 rotations** ($2.66\text{–}4.69$ vs $1.58\text{–}4.45\times 10^{14}\ \mathrm{Wb}$). Replacing PFSS(2.5) with 3D thermodynamic MHD therefore **widens** the EUV-CH discrepancy (reducing $\Phi_{\mathrm{EUV}}/\Phi_{\mathrm{model}}$ from $37.5\%$ to $29.4\%$).
   - **Optimal PFSS-vs-MAS-T match**: Flux-weighted open-footpoint IoU between PFSS and MAS-T peaks at **$R_{\mathrm{ss}} \approx 2.2\,R_\odot$** ($\mathrm{IoU}=0.797\text{–}0.806$ in CR 2155–2156).
   - **At low source surfaces ($R_{\mathrm{ss}}=1.6\text{–}1.9\,R_\odot$)**: PFSS false-open mapping error grows rapidly (reaching $2.44\text{–}3.64\times 10^{14}\ \mathrm{Wb}$, or **$45\text{–}51\%$ of the $R_{\mathrm{ss}}=1.6$ gap** in CR 2155–2156). Consequently, in Heinemann et al.'s **6-height average** ($R_{\mathrm{ss}}\in\{1.6,1.9,2.2,2.5,2.8,3.1\}\,R_\odot$), PFSS false-open mapping accounts for **$+24.3\%$ [$+14.8\%$, $+34.3\%$]** of the averaged gap, while confirmed missed open footpoints remain dominant at **$+89.0\%$ [$+75.2\%$, $+102.2\%$]** (EUV-bright/AR $+65.8\%$, edge/corridors $+20.6\%$, polar $+2.5\%$, within-mask bias $-13.2\%$).
   - **MHD thermodynamics sensitivity**: Polytropic MAS-P vs thermodynamic MAS-T agree within $4.3\%$ in total open flux (CR 2155: $4.05$ vs $3.88$; CR 2156: $4.38$ vs $4.58\times 10^{14}\ \mathrm{Wb}$; flux-weighted IoU $0.76\text{–}0.79$).

4. **Role of magnetogram calibration (exact scalar invariance vs. non-uniform systematics)**:
   - **Exact theorem**: Because PFSS is linear in $B_r$, any uniform multiplicative calibration factor $B_r\mapsto\kappa B_r$ leaves $\mathcal{O}_P$ invariant and contributes **identically $0.0\%$** to the matched-map ratio $\Phi_{\mathrm{EUV}}/\Phi_{\mathrm{PFSS}}$ (verified to machine precision by ADAPT-GONG raw `FLUXSCAL=1.8` vs unscaled `/1.8`: both yield $36.6\%$ despite a $1.8\times$ absolute shift against OMNI2!).
   - **Non-uniform systematics** across matched products shift the 8-CR mean $\Phi_{\mathrm{EUV}}/\Phi_{\mathrm{PFSS}}(2.5)$ by only **$\pm 1\text{–}2$ percentage points** for standard LOS/assimilative maps: `MAS-HMI polfil` $37.5\%$, `HMI LOS Mr` $38.9\%$ ($+1.4\ \mathrm{pp}$), `ADAPT-GONG` $36.6\%$ ($-0.9\ \mathrm{pp}$, 12-member ensemble spread $\pm 0.6\ \mathrm{pp}$), and `CR 2154 HMI vs GONG MAS-T` $41.2\%$ vs $41.3\%$. Only `HMI Vector Br` shifts upward to $44.7\%$ ($+7.2\ \mathrm{pp}$, driven by $3.30\%$ monopole imbalance and inflated $g_{10}=+1.78\ \mathrm{G}$ from transverse-field weak-pixel disambiguation noise). Magnetogram calibration therefore cannot explain the bulk $59\text{–}73\%$ EUV-CH vs PFSS deficit (though scalar calibration remains crucial for the separate PFSS/MAS-T vs 1 AU OMNI2 open-flux deficit, where MAS-T recovers $57.3\%$ of OMNI2 20h OMF!).

---

## 2. Datasets, Coordinate Alignment & Methodology

### 2.1 Matched 2014 Observational & 3D MHD Data (CR 2151–2158)
All raw data are publicly downloadable via `submission/PC-005939/download_data.py` (stored in `./.tmp/PC-005939/data/`):
- **PSI 3D Thermodynamic MHD (`MAS-T`)**: `https://www.predsci.com/data/runs/cr{2151..2158}-medium/hmi_mast_mas_std_{0201|0101}/corona/{br_r0,br002,bt002,bp002}.hdf` (`0101` for CR 2154, `0201` for all other CRs). Staggered spherical Yee mesh ($181\times 100\times 151$ for $B_r$, $r\in[1.0, 30.5]\,R_\odot$, code unit $B_0 = 2.2068908\ \mathrm{G}$ verified via linear regression against `br_r0.hdf` with $r=0.99992$ and dipole match to $0.000\ \mathrm{G}$). Discrete Yee-mesh divergence satisfies median $|\nabla\cdot\mathbf{B}| / (|\partial_r| + |\partial_\theta| + |\partial_\phi|) = 3.4\text{–}3.6\times 10^{-6}$ across all 8 CRs, and $|\Phi_{\mathrm{net}}|/\Phi_{\mathrm{uns}} \approx 3\times 10^{-5}$ at $r=20\,R_\odot$.
- **PSI 3D Polytropic MHD (`MAS-P`)** (`hmi_masp_mas_std_0201`, CR 2155–2156) and **GONG-driven `MAS-T`** (`gong_mast_mas_std_0101`, CR 2154).
- **SDO/HMI Synoptic Magnetograms**: JSOC `hmi.Synoptic_Mr_720s` ($3600\times 1440$ CEA $\sin\lambda$, radial LOS) and `hmi.B_synoptic_Br_small` ($720\times 360$ CEA $\sin\lambda$, vector $B_r$) for CR 2151–2158.
- **ADAPT-GONG 2014 Synchronic Maps**: 12-realization ensemble (`adapt40311`, $360\times 180\times 12$, `FLUXSCAL=1.8`) matched to each CR midpoint `T_OBS` (`https://gong.nso.edu/adapt/maps/gong/2014/`).
- **SDO/AIA 193 Å Synoptic Maps**: `https://sdo.gsfc.nasa.gov/assets/img/synoptic/AIA0193/CR{2151..2158}.fits` ($3600\times 1080$, uniform latitude $\lambda\in[-90^\circ,+90^\circ]$), calibrated against **PSI official Coronal Hole Database (CHD) CHMAP** maps (`maps_r101_{chm,euv}_5950.hdf`, Aug 5, 2014 = CR 2153 midpoint).
- **NASA OMNI2 1 AU Hourly IMF**: `omni2_2014.dat` and `omni2_2015.dat`, converted to Carrington-rotation OMF via 20-hour signed block averaging of $B_{x,\mathrm{GSE}}$ with a 4-day Sun-to-1 AU transit lag following Owens et al. (2017) and Heinemann et al. (2024): $\Phi_{\mathrm{OMF}} = 4\pi (1\ \mathrm{AU})^2 \langle |\langle B_r\rangle_{20\mathrm{h}}|\rangle_{\mathrm{CR}}$.

All maps are flux-conservingly remapped to a common cell-centered spherical grid $(\theta_j, \phi_k)$ ($\theta\in[0,\pi]$ N$\to$S, $\phi\in[0,2\pi)$ Carrington longitude) with exact solid-angle cell weights $w_{jk} = \Delta\phi(\cos\theta_{j-1/2} - \cos\theta_{j+1/2})$ ($\sum w_{jk} = 4\pi$). Coordinate orientation was verified via dipole harmonic matching and cross-correlation ($r > 0.90$ across magnetograms; $r=0.55$ between AIA 193 Å and MAS-T coronal base $\log_{10}\rho^2(1.05\,R_\odot)$ at zero flip/shift). Exact monopole balance ($\int B_r\,d\Omega = 0$) is enforced prior to PFSS extrapolation, with raw monopole residuals recorded for every product.

### 2.2 Spectral PFSS Solver & Cartesian-Stepping RK4 Field-Line Tracer
In `pfss_solver.py`, the exact current-free potential $\nabla^2\Psi=0$ with $-\partial_r\Psi|_{R_\odot}=B_r(R_\odot)$ and $\Psi|_{R_{\mathrm{ss}}}=0$ is solved spectrally using stable 3-term orthonormal associated Legendre recurrences (no overflow up to $\ell_{\max}\ge 200$) and exact log-space radial factors:
$$\alpha_\ell(r) = \frac{\ell r^{\ell-1} R_{\mathrm{ss}}^{-(2\ell+1)} + (\ell+1)r^{-(\ell+2)}}{\ell R_{\mathrm{ss}}^{-(2\ell+1)} + (\ell+1)}, \qquad \beta_\ell(r) = \frac{r^{-(\ell+2)} - r^{\ell-1} R_{\mathrm{ss}}^{-(2\ell+1)}}{\ell R_{\mathrm{ss}}^{-(2\ell+1)} + (\ell+1)}.$$
Field lines are traced in Numba using 4th-order Runge-Kutta in **Cartesian unit vectors** $\hat{\mathbf{b}} = \mathbf{B}/|\mathbf{B}|$ (eliminating the $\theta\to 0,\pi$ spherical pole singularity) on a stretched 96-level radial grid for PFSS and directly on the staggered Yee mesh (`br002`, `bt002`, `bp002`) for MAS-T/MAS-P (open criterion $r\ge 20\,R_\odot$; closed $r\le 1.0005\,R_\odot$; zero unresolved pixels across all CRs).

### 2.3 EUV Coronal-Hole Masks & Exact 6-Term Flux Identity
Empirical regression of `CR2153 AIA 193` against PSI's official limb-brightening-corrected `CHD 5950` EUV map directly yields the optically-thin line-of-sight column brightening law $\mathrm{LB}(\mu_v) = \mathrm{clip}(\cos(\lambda - B_0), 0.22, 1.0)^{-0.85}$. Dual-threshold seeded region growing (EZSEG/CHMAP algorithm) with **exact longitude-periodic 8-connected components** is calibrated directly on `CHD 5950` (CR 2153), matching both area fraction ($11.7\text{–}15.2\%$ vs CHD $12.1\%$) and $\Phi_{\mathrm{EUV}}$ ($0.76\text{–}0.99$ vs CHD $0.943\times 10^{14}\ \mathrm{Wb}$). We test four mask variants (`strict 0.28/0.48`, `nominal 0.32/0.52`, `relaxed 0.36/0.58`, `noLB 0.35/0.55`), PSI's official `CHD 5950` mask on CR 2153, and a 10-point continuous brightness sweep.

Let $\mathcal{M} = \bigsqcup_i \mathrm{CH}_i$ be the EUV mask, $\mathcal{O}_P$ the PFSS open footpoints, and $\mathcal{O}_M$ the 3D MAS-T open footpoints. Because $\mathcal{O}_P$ partitions disjointly into $(\mathcal{M}\cap\mathcal{O}_P) \sqcup (\mathcal{M}^c\cap\mathcal{O}_P\cap\mathcal{O}_M) \sqcup (\mathcal{M}^c\cap\mathcal{O}_P\cap\mathcal{O}_M^c)$, we obtain the **exact additive identity**:
$$\Phi_{\mathrm{PFSS,foot}} - \Phi_{\mathrm{EUV}} = \underbrace{\left(\int_{\mathcal{M}\cap\mathcal{O}_P}|B_r|\,dA - \sum_i\left|\int_{\mathrm{CH}_i}B_r\,dA\right|\right)}_{\Delta\Phi_{\mathrm{est}}} + \underbrace{\int_{\mathcal{M}^c\cap\mathcal{O}_P\cap\mathcal{O}_M}|B_r|\,dA}_{\Delta\Phi_{\mathrm{missed,polar}} + \Delta\Phi_{\mathrm{missed,AR/bright}} + \Delta\Phi_{\mathrm{missed,edge}}} + \underbrace{\int_{\mathcal{M}^c\cap\mathcal{O}_P\cap\mathcal{O}_M^c}|B_r|\,dA}_{\Delta\Phi_{\mathrm{PFSS\text{-}false\text{-}open}}}.$$
Across all $8\times 6 = 48$ (CR, $R_{\mathrm{ss}}$) runs, this identity closes to $\le 3.55\times 10^{-15}\times 10^{14}\ \mathrm{Wb}$.

---

## 3. Limiting-Case Validation & Convergence Tables

### 3.1 Analytic Dipole ($\ell=1,m=0$) and Tilted Quadrupole ($\ell=2,m=1$) PFSS Verification ($R_{\mathrm{ss}}=2.5\,R_\odot$)
Exact analytic dipole open flux is $\Phi_{\mathrm{dip}}(R_{\mathrm{ss}}) = 2\pi R_\odot^2 B_0 \cdot 3 R_{\mathrm{ss}}^2 / (1 + 2 R_{\mathrm{ss}}^3) = 17.680536\times 10^{14}\ \mathrm{Wb}$ (for $B_0 = 10\ \mathrm{G}$) with exact open-closed colatitude $\theta_c = \arcsin\sqrt{3 R_{\mathrm{ss}}^2/(1+2 R_{\mathrm{ss}}^3)} = 49.6845^\circ$.

| Grid ($N_\theta\times N_\phi$) | Dipole GL Max Err | Uniform $B_r$ Err | Quadrupole $\ell=2,m=1$ Err | $\Phi_{\mathrm{SS}}$ Rel. Err | $\Phi_{\mathrm{foot}}$ Rel. Err | $\theta_c^{\mathrm{num}}$ (Exact $49.68^\circ$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $90\times 180$ ($2^\circ$) | $9.33\times 10^{-16}$ | $1.08\times 10^{-4}$ | $4.22\times 10^{-6}$ | $2.39\times 10^{-4}$ | $0.949\%$ | $50.00^\circ$ |
| $180\times 360$ ($1^\circ$, **relied**) | $5.46\times 10^{-15}$ | $2.70\times 10^{-5}$ | $1.05\times 10^{-6}$ | $5.97\times 10^{-5}$ | $0.938\%$ | $50.00^\circ$ |
| $360\times 720$ ($0.5^\circ$, **+1 beyond**) | $3.54\times 10^{-14}$ | $6.76\times 10^{-6}$ | $2.63\times 10^{-7}$ | $1.49\times 10^{-5}$ | $0.546\%$ | $49.50^\circ$ |

Exact 2nd-order ($4\times$) grid convergence on uniform quadrature and machine-precision ($<4\times 10^{-14}$) accuracy on Gauss-Legendre nodes are confirmed.

### 3.2 Real-Data Numerical Convergence Study (CR 2155, $R_{\mathrm{ss}}=2.5\,R_\odot$, MAS-HMI)
We rely on $\ell_{\max}=90$, $180\times 360$ grid, RK4 step $ds=0.01\,R_\odot$, and MAS-T outer radius $R_{\mathrm{open}}=20\,R_\odot$, and run **beyond** every single cutoff ($\ell_{\max}=120, 150$; grid $360\times 720$; $ds=0.005\,R_\odot$; $R_{\mathrm{open}}=25\,R_\odot$). All fluxes in $10^{14}\ \mathrm{Wb}$.

#### (a) Spherical Harmonic Cutoff $\ell_{\max}$ ($180\times 360$, $ds=0.01$)
| $\ell_{\max}$ | $\Phi_{\mathrm{PFSS,SS}}$ | $\Phi_{\mathrm{PFSS,foot}}$ | Gauss Err | $\Phi_{\mathrm{EUV}}/\Phi_{\mathrm{PFSS}}$ | $\Delta\Phi_{\mathrm{missed,AR}}$ | $\Delta\Phi_{\mathrm{false\text{-}open}}$ | PFSS-MAS IoU |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 30 | 3.0999 | 3.1057 | 0.19% | 0.3589 | 1.542 | 0.112 | 0.733 |
| 45 | 3.0999 | 3.1101 | 0.33% | 0.3589 | 1.556 | 0.101 | 0.740 |
| 60 | 3.0999 | 3.1050 | 0.16% | 0.3589 | 1.551 | 0.101 | 0.739 |
| **90 (relied)** | **3.0999** | **3.1050** | **0.17%** | **0.3589** | **1.551** | **0.101** | **0.739** |
| 120 (+1 beyond) | 3.0999 | 3.1050 | 0.17% | 0.3589 | 1.551 | 0.101 | 0.739 |
| 150 (+2 beyond) | 3.0999 | 3.1050 | 0.16% | 0.3589 | 1.551 | 0.101 | 0.739 |

#### (b) Photospheric Grid Resolution ($\ell_{\max}=90$, $ds=0.01$)
| Grid | $\Phi_{\mathrm{EUV}}$ | $\Phi_{\mathrm{PFSS,SS}}$ | $\Phi_{\mathrm{PFSS,foot}}$ (Gauss Err) | $\Phi_{\mathrm{MAS,foot}}$ (Gauss Err) | $\Delta\Phi_{\mathrm{missed,AR}}$ | $\Delta\Phi_{\mathrm{false\text{-}open}}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $90\times 180$ | 1.0837 | 3.0991 | 3.0711 (0.90%) | 3.9239 (1.07%) | 1.529 | 0.088 |
| **$180\times 360$ (relied)** | **1.1127** | **3.0999** | **3.1050 (0.17%)** | **3.8972 (0.39%)** | **1.551** | **0.101** |
| $360\times 720$ (+1 beyond) | 1.1263 | 3.0997 | 3.1108 (0.36%) | 3.9011 (0.49%) | 1.541 | 0.097 |

#### (c) RK4 Step Size $ds$ and MAS-T Outer Radius $R_{\mathrm{open}}$ ($180\times 360$)
- **RK4 $ds$**: $ds=0.020\to 0.010\to 0.005\,R_\odot$ gives $\Phi_{\mathrm{PFSS,foot}} = 3.1050 \to 3.1050 \to 3.1050$ ($0.17\%$ err) and $\Phi_{\mathrm{MAS,foot}} = 3.8995 \to 3.8972 \to 3.8972$ ($0.39\%$ err) — converged to 5 significant digits!
- **MAS-T $R_{\mathrm{open}}$**: $10\,R_\odot$ ($\Phi_{\mathrm{out}}=3.9569, \Phi_{\mathrm{ft}}=3.9808$, err $0.60\%$) $\to 15\,R_\odot$ ($3.9166 / 3.9369$, $0.52\%$) $\to$ **$20\,R_\odot$ ($3.8822 / 3.8972$, $0.39\%$)** $\to 25\,R_\odot$ ($3.8424 / 3.8385$, $0.10\%$).

---

## 4. Main Quantitative Results (CR 2151–2158)

![2014 Open-Flux Surge and Exact Flux-Conserving Attribution](fig1_2014_flux_budget.png)

### 4.1 Exact 6-Term Flux Budget Across CR 2151–2158 ($R_{\mathrm{ss}}=2.5\,R_\odot$, Nominal EZSEG Mask, MAS-HMI; all fluxes in $10^{14}\ \mathrm{Wb}$)

| CR | OMNI2 20h | MAS-T ($20R_\odot$) | PFSS (2.5) | EUV CH | EUV/PFSS | Gap $\Delta\Phi$ | $\Delta\Phi_{\mathrm{est}}$ (Inside CH) | Missed Polar ($|\lambda|>60^\circ$) | Missed AR/Bright | Missed Edge/Corr. | PFSS False-Open | PFSS False-Closed (all) | PFSS-MAS IoU |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2151 | 4.89 | 2.66 | 1.58 | 0.58 | 36.5% | 1.01 | $-0.26$ | 0.13 | **0.71** | 0.39 | 0.04 | 1.09 | 0.575 |
| 2152 | 4.15 | 2.97 | 2.15 | 0.86 | 40.0% | 1.31 | $-0.34$ | 0.12 | **1.19** | 0.28 | 0.07 | 0.86 | 0.689 |
| 2153 | 4.59 | 3.18 | 2.26 | 0.76 | 33.5% | 1.49 | $-0.27$ | 0.09 | **1.31** | 0.33 | 0.04 | 0.99 | 0.683 |
| 2154 | 7.37 | 4.17 | 2.83 | 1.17 | 41.2% | 1.67 | $-0.43$ | 0.00 | **1.53** | 0.52 | 0.04 | 1.38 | 0.662 |
| 2155 | 6.46 | 3.88 | 3.10 | 1.11 | 35.9% | 1.99 | $-0.34$ | 0.00 | **1.55** | 0.67 | 0.10 | 0.92 | 0.739 |
| 2156 | 9.71 | 4.58 | 4.08 | 1.43 | 35.0% | 2.69 | $-0.49$ | 0.00 | **2.14** | 0.87 | 0.16 | 0.70 | 0.802 |
| 2157 | 10.18 | 4.68 | 4.30 | 1.70 | 39.4% | 2.63 | $-0.41$ | 0.00 | **2.20** | 0.56 | 0.27 | 0.62 | 0.800 |
| 2158 | 8.87 | 4.69 | 4.45 | 1.72 | 38.6% | 2.76 | $-0.69$ | 0.02 | **2.58** | 0.53 | 0.33 | 0.61 | 0.802 |
| **Mean** | **7.03** | **3.85** | **3.10** | **1.16** | **37.5%** | **1.94** | **$-0.40$ ($-21.5\%$)** | **0.05 ($+3.6\%$)** | **1.65 ($+84.4\%$)** | **0.52 ($+27.5\%$)** | **0.13 ($+5.9\%$)** | **0.90** | **0.719** |

**Heinemann et al. (2024) 6-height PFSS average ($R_{\mathrm{ss}}\in\{1.6,1.9,2.2,2.5,2.8,3.1\}\,R_\odot$) 8-CR mean**: $\Phi_{\mathrm{PFSS,avg6}} = 3.85$, $\Phi_{\mathrm{EUV}}/\Phi_{\mathrm{PFSS,avg6}} = 30.0\%$ ($26.6\text{–}34.1\%$), gap $= 2.69\times 10^{14}\ \mathrm{Wb}$, partitioned into: **missed EUV-bright/AR $+65.8\%$ ($1.77$)**, **missed edge/corridors $+20.6\%$ ($0.54$)**, **missed polar $+2.5\%$ ($0.05$)**, **PFSS false-open $+24.3\%$ ($0.70$)**, and **within-mask bias $-13.2\%$ ($-0.35$)**.

**Pure 3D Thermodynamic MHD (MAS-T) vs. EUV-CH 8-CR mean** (independent of PFSS): $\Phi_{\mathrm{EUV}}/\Phi_{\mathrm{MAS\text{-}T}} = 29.4\%$ ($21.7\text{–}36.6\%$), gap $= 2.67\times 10^{14}\ \mathrm{Wb}$, partitioned into: **missed EUV-bright/AR $+87.2\%$ ($2.34$)**, **missed CH-boundary halo $+10.9\%$ ($0.30$)**, **missed detached corridors $+13.2\%$ ($0.35$)**, **missed polar $+2.3\%$ ($0.05$)**, and **within-mask closed-loop bias $-13.6\%$ ($-0.37$)**.

### 4.2 Source-Surface Dependence, Percolation Collapse & EUV-Mask Robustness

![Source-Surface Partition, Percolation Collapse, and Calibration Sensitivity](fig2_rss_percolation_calibration.png)

- **Source-surface height $R_{\mathrm{ss}}$ (CR 2156)**: As $R_{\mathrm{ss}}$ decreases from $3.1\to 2.5\to 2.2\to 1.6\,R_\odot$, PFSS false-open flux rises sharply ($0.04\to 0.16\to 0.55\to 3.64\times 10^{14}\ \mathrm{Wb}$) while PFSS false-closed flux drops ($1.60\to 0.70\to 0.32\to 0.07\times 10^{14}\ \mathrm{Wb}$). Topological agreement with 3D MAS-T peaks at **$R_{\mathrm{ss}}=2.2\,R_\odot$** ($\mathrm{IoU}=0.806$ in CR 2156, $0.797$ in CR 2155).
- **Robustness across all 5 EUV masks (CR 2153, $R_{\mathrm{ss}}=2.5$)**:
  - `strict (0.28/0.48)` ($11.7\%$ area): $\Phi_{\mathrm{EUV}}=0.535$ ($23.6\%$), missed AR/bright $=1.31$, edge $=0.40$, polar $=0.10$, false-open $=0.04$, $\Delta\Phi_{\mathrm{est}}=-0.14$.
  - `nominal (0.32/0.52)` ($15.2\%$ area): $\Phi_{\mathrm{EUV}}=0.759$ ($33.5\%$), missed AR/bright $=1.31$, edge $=0.33$, polar $=0.09$, false-open $=0.04$, $\Delta\Phi_{\mathrm{est}}=-0.27$.
  - `relaxed (0.36/0.58)` ($20.0\%$ area): $\Phi_{\mathrm{EUV}}=0.994$ ($43.9\%$), missed AR/bright $=1.31$, edge $=0.26$, polar $=0.07$, false-open $=0.04$, $\Delta\Phi_{\mathrm{est}}=-0.42$.
  - `noLB (0.35/0.55)` ($5.3\%$ area): $\Phi_{\mathrm{EUV}}=0.742$ ($32.8\%$), missed AR/bright $=1.30$, edge $=0.35$, polar $=0.25$, false-open $=0.04$, $\Delta\Phi_{\mathrm{est}}=-0.43$.
  - **`PSI official CHD 5950`** ($12.1\%$ area): $\Phi_{\mathrm{EUV}}=0.943$ ($41.6\%$), **missed AR/bright $=1.24$**, edge $=0.38$, polar $=0.04$, false-open $=0.04$, $\Delta\Phi_{\mathrm{est}}=-0.40$.
  Across all five masks — including PSI's own official 3-spacecraft CHMAP product — **missed EUV-bright/AR open footpoints remain virtually invariant ($1.24\text{–}1.31\times 10^{14}\ \mathrm{Wb}$)**!
- **NOAA AR 12192 Surge Dissection (CR 2152 $\to$ CR 2156)**: Inside the AR 12192 box ($\lambda\in[-35^\circ,+5^\circ], \phi\in[210^\circ,290^\circ]$), 3D MAS-T open flux jumps from $0.67$ (CR 2152) $\to 1.29$ (CR 2155) $\to 2.02\times 10^{14}\ \mathrm{Wb}$ (CR 2156, $100\%$ missed by EUV masks), supplying **$84\%$ of the global MAS-T surge ($+1.35/+1.61$)** and **$73\%$ of the PFSS(2.5) surge ($+1.41/+1.93$)**, whereas the southern $\lambda\le -45^\circ$ polar belt contributes only $+0.08\times 10^{14}\ \mathrm{Wb}$ ($92\%$ already captured inside EUV masks).

### 4.3 Cross-Magnetogram Calibration Audit (CR 2151–2158 Means, $R_{\mathrm{ss}}=2.5\,R_\odot$)

| Magnetogram Product | Raw Monopole | $g_{10}$ (CR 2156) | Mean $\Phi_{\mathrm{PFSS}}(2.5)$ | Mean $\Phi_{\mathrm{EUV}}$ | Mean $\Phi_{\mathrm{EUV}}/\Phi_{\mathrm{PFSS}}(2.5)$ [Range] | Mean $\Phi_{\mathrm{EUV}}/\Phi_{\mathrm{PFSS,avg6}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `MAS_HMI_polfil` | 0.01% | $+0.91\ \mathrm{G}$ | 3.10 | 1.16 | **37.5%** [33.5–41.2%] | 30.0% |
| `HMI_LOS_Mr_720s` | 0.95% | $+0.97\ \mathrm{G}$ | 3.21 | 1.24 | **38.9%** [35.1–43.8%] | 31.0% |
| `HMI_Vector_Br` | 3.30% | $+1.78\ \mathrm{G}$ | 4.00 | 1.83 | **44.7%** [38.5–51.1%] | 36.8% |
| `ADAPT_GONG_raw` (`FLUXSCAL=1.8`) | 0.07% | $-0.36\ \mathrm{G}$ | 5.80 | 2.06 | **36.6%** [28.9–56.5%] | 28.6% |
| `ADAPT_GONG_unscaled` (`/1.8`) | 0.07% | $-0.20\ \mathrm{G}$ | 3.22 | 1.14 | **36.6%** [28.9–56.5%] | 28.6% |

The 12-realization ADAPT-GONG ensemble spread on $\Phi_{\mathrm{EUV}}/\Phi_{\mathrm{PFSS}}(2.5)$ is only $\pm 0.64\ \mathrm{pp}$ (CR 2155: $29.9\pm 0.6\%$) and $\pm 0.54\ \mathrm{pp}$ (CR 2156: $31.2\pm 0.5\%$). On CR 2154, GONG-driven MAS-T ($4.24\times 10^{14}\ \mathrm{Wb}$) and HMI-driven MAS-T ($4.17\times 10^{14}\ \mathrm{Wb}$) agree to $1.8\%$, with nearly identical $\Phi_{\mathrm{EUV}}/\Phi_{\mathrm{PFSS}}(2.5)$ ($41.3\%$ vs $41.2\%$).

---

## 5. Scope, Limitations & What Remains Open

- **Exact scope**: Quantitative percentages apply to the solar-maximum pole-reversal enhancement **CR 2151–2158 (Jun–Dec 2014)** using Carrington synoptic maps; during solar minimum (when dipolar polar coronal holes dominate and ARs are scarce), the polar-vs-AR split will shift substantially toward polar/boundary footpoints.
- **Weakest step / key caveat**: Our connectivity "ground truth" is PSI's steady-state 3D thermodynamic MHD (`MAS-T`, cross-checked against polytropic `MAS-P` to $4.3\%$), which still predicts only $57.3\%$ of 1 AU OMNI2 20-hour OMF ($3.85$ vs $7.03\times 10^{14}\ \mathrm{Wb}$). Time-dependent interchange reconnection, CME-opened transient flux, or unobserved small-scale/weak-field magnetogram underestimation (the broader *Open Flux Problem* between 3D coronal models and 1 AU spacecraft) remain open and could further alter the absolute open-flux connectivity around active regions and coronal-hole boundaries. Additionally, synoptic maps average 27 days of solar evolution (introducing modest temporal smearing compared to daily synchronic frames, especially during rapid AR 12192 growth).

---

## 6. Exact Reproduction Command

```bash
# 1. Download matched CR 2151-2158 public datasets (~650 MB into ./.tmp/PC-005939/data/)
python3 submission/PC-005939/download_data.py

# 2. Run analytic validation, 4-axis convergence study, and full 8-rotation analysis (~9 min on 2 cores)
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-005939/run_analysis.py

# 3. Regenerate figures from saved JSON outputs
python3 submission/PC-005939/make_figures.py
```

All compact numerical tables are saved in `submission/PC-005939/`: `analytic_validation.json`, `convergence.json`, `flux_budget_2014.json`, `calibration_2014.json`, `mhd_sensitivity.json`, `euv_threshold_sweep.json`, `regional_surge_2014.json`, plus `fig1_2014_flux_budget.png` and `fig2_rss_percolation_calibration.png`.
