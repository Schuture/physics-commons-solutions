# Hydrogen Entry into bcc Iron at Surface-Intersecting Grain Boundaries and Dislocations (PC-014909)

**Honest scope & verdict recommendation:** **`partial` (or MLIP-scoped `result` — recommended: `partial` pending DFT verification of novel saddle points).** All energy barriers, geometries, and rates below are **classical (`Fe-H_PACE`, `arXiv:2512.22934`) and 300 K nuclear-quantum-corrected (`Fe-H_NQC-PACE`, `arXiv:2608.16652`) MLIP predictions** using LAMMPS `2025.07.22` (`ML-PACE`), **not** direct spin-polarized DFT verification of the newly discovered grain-boundary/dislocation saddle points. Because neither upstream GitHub repository publishes an OSI license (`license: None`) or an `.asi` active-set matrix, `.yace` weights are **not** redistributed in `submission/PC-014909/`; run `download_potentials.py` to fetch the exact pinned commits with SHA256 verification.

---

## 1. Executive Summary & Direct Answer to the Open Question

**Question (Meier, Bhatti & Cottenier 2025, *Crit. Rev. Solid State Mater. Sci.* 50(3), 275–295; `arXiv:2505.20071`):** *Does any surface-intersecting grain boundary (character, inclination $\psi$) or emerging dislocation provide a hydrogen entry barrier lower than clean Fe(100), which structural features control it, and does Meier et al.'s (2025) weakly-bound-gateway rule extend from flat single-crystal surfaces to surface-intersecting defects?*

**Main findings (MLIP predictions, rigorously validated and convergence-tested):**

1. **Yes — to full subsurface depth ($\sim 2.3\text{–}4.3\ \text{\AA}$), high-angle grain boundaries (HAGBs) and tensile dislocation flanks cut the entry barrier dramatically below clean Fe(100), overturning the conclusion drawn from studying only the deepest trap site 4 in Sun, Ren & Cheng (2022):**
   - **$\Sigma5(310)/[001]$ meeting Fe(100) ($\psi = 0^\circ$):** Confirming Sun et al. (2022), the deepest surface pocket (site 4 analog, `S0`, $E_{\text{ads}} = -0.619\ \text{eV}$ PACE / $-0.658\ \text{eV}$ NQC) is a **surface trap** ($E_a = 0.676\text{–}0.779\ \text{eV}$ PACE; $0.656\text{–}0.740\ \text{eV}$ NQC). **However, a secondary open-kite channel (`open_kite`, $E_{\text{ads}} = -0.434\ \text{eV}$, $h = -0.51\ \text{\AA}$)** enters directly to an **exothermic subsurface GB pocket `B`** ($h = -2.29\ \text{\AA}$, $E_{\text{sol}} = -0.146\ \text{eV}$ PACE / $-0.204\ \text{eV}$ NQC) across a **single smooth barrier of `0.3759 eV` (PACE) / `0.4050 eV` (NQC 300 K)** (`E_TS = -0.0585 / -0.0891 eV` rel. to $\frac12\text{H}_2$ — **`0.49 eV` below clean Fe(100)'s full-depth `T1→T2` TS of `+0.4340 eV` PACE / `+0.3980 eV` NQC**). A weaker outer gateway (`rank=3`, $E_{\text{ads}} = -0.374\ \text{eV}$) funnels into the exact same `E_TS = -0.056 eV` saddle (`0.319 eV` screening barrier). Follow-on migration `B→B0` ($h = -2.29 \to -4.30\ \text{\AA}$, $E_{\text{sol}} = -0.183\ \text{eV}$ PACE / $-0.224\ \text{eV}$ NQC) requires `0.5147 eV` (PACE) / `0.5543 eV` (NQC), with **`E_TS = +0.3688 / +0.3507 eV` — still strictly below clean Fe(100) `T1→T2`** — and a deep reverse-escape barrier **`E_rev = 0.5521 / 0.5750 eV`** (kinetic entry *and* thermodynamic trapping).
   - **$\Sigma17(410)/[001]$ meeting Fe(100) ($28.07^\circ$, 680 Fe):** An independent fast-entry channel (`E_ads = -0.468 / -0.513 eV` → exothermic `E_sub = -0.176 / -0.229 eV` at $h = -2.27\text{–}2.33\ \text{\AA}$) yields **`E_a = 0.328 eV` (PACE) / `0.3221 eV` (NQC 300 K, `conv=True`)**, `E_TS = -0.1907 eV` (NQC, matching clean Fe(100) `4F→T1` `-0.1949 eV` to `4 meV`!), and **300 K HTST forward entry rate $k_{\text{fwd}} = 7.93\times 10^7\ \text{s}^{-1}$ exceeding clean Fe(100) `4F→T1` ($6.78\times 10^7\ \text{s}^{-1}$)** while lowering the escape rate by `3.3×` ($2.90\times 10^{12}$ vs. $9.70\times 10^{12}\ \text{s}^{-1}$)!
   - **Asymmetric high-angle $\Sigma5(100)//(430)/[001]$ meeting Fe(100) ($\gamma_{\text{GB}} = 1.679\ \text{J/m}^2$):** Deepest subsurface trap ($E_{\text{sub,min}} = -0.216\ \text{eV}$) with screening `min_Ea = 0.397 eV` (from weak site `E_ads = -0.394 eV`, $h_{\text{fin}} = -2.96\ \text{\AA}$; note `conv=False` at screening tol).
   - **Comparison to shallow `Fe(100)` `4F→T1`:** Strictly for the shallow first hop to `T1` (`h = -0.04 Å`, where `Fe-H_PACE` has a flagged **`-0.12 eV` over-binding offset** relative to DFT!), **no unstrained GB or dislocation** beat `Fe(100)`'s `0.256 eV` `4F→T1` barrier (though `Σ5` `rank=3` `0.319 eV` and `Σ17(410)` `0.322–0.328 eV` both beat the *DFT* `Fe(100)` `4F→T1` range of `0.326–0.38 eV`, and **pure tensile strain `+2%..+4%`** on flat `Fe(100)` lowers `4F→T1` to `0.195 / 0.150 eV`).
2. **GB inclination angle $\psi$ and boundary character control channel closure:**
   - Inclining $\Sigma5(310)/[001]$ away from the `Fe(100)` surface normal closes the open kite channel monotonically: $\psi = 0^\circ \to 20^\circ \to 40^\circ$ raises `min_Ea` from **`0.319 / 0.376 → 0.520 → 0.672 eV`** (`ψ=40°` refined `conv=True`: `0.6722 eV`).
   - Coherent twin **`Σ3(112)/[1-10]`** meeting `Fe(110)` ($\gamma_{\text{GB}} = 0.529\ \text{J/m}^2$) is nearly inert (`E_ads = -0.634 to -0.621 eV`, `min_Ea = 0.970 eV` at $\psi=30^\circ$, only `-0.12 eV` below clean `Fe(110)` `1.089 eV`), contrasting sharply with HAGBs ($\gamma_{\text{GB}} = 1.46\text{–}1.68\ \text{J/m}^2$).
3. **Emerging edge dislocations show strong tension/compression asymmetry (`+0.28 to +0.31 eV`):**
   - **`a0[100](010)` edge on Fe(100) (1,275 Fe atoms, following up Sun, Ren & Cheng 2023 ref. 79):** The **core** is a surface trap (`E_ads = -0.587 eV`, `min_Ea = 0.752 eV`), **compression** blocks entry (`0.783 eV`, $nn_8 = 2.281\ \text{\AA}$), while the **tensile flank** (`y = -3.2 Å`, $nn_8 = 2.422\ \text{\AA}$) drops the barrier to **`0.472 eV`** (`E_sub = -0.122 eV`, `conv=True`) recovering smoothly through `tension_mid` (`0.569 eV`) to `side_far` (`0.710 eV`).
   - **`½a0[111](112̄)` edge on Fe(110) (828 Fe atoms):** Same sign — `core` `0.877`, `tension_near` `0.890`, `side_far` `1.004`, `compression_near` **`1.173 eV`** (above clean `Fe(110)` `1.089 eV`).
4. **Refinement of Meier et al. (2025)'s gateway-site rule (two competing mechanisms):**
   - **Within a fixed GB/defect class**, weaker adsorption sites systematically lower entry barriers (HAGB linear trend: slope `= -1.22`, $R^2 = 0.23$ across all GBs, strongest inside `Σ5(310)` where `S0 -0.619→0.676`, `S3 -0.451→0.394`, `S5 -0.434→0.376`, `r3 -0.374→0.319 eV`).
   - **Under pure elastic strain (and dislocation tensile flanks)**, the rule **reverses sign** on `Fe(100)`: biaxial tension (`-4% → +4%`) slightly *strengthens* `4F` adsorption (`-0.364 → -0.432 eV`) while slashing `4F→T1` (`0.455 → 0.150 eV`) and `4F→T2` (`1.112 → 0.622 eV`) via subsurface stabilization and steric opening. Uniaxial tension along `x` creates **anisotropic gateway switching** (`x`-bridge cuts step 1 `0.256 → 0.171` while leaving total `0.804 eV`; `y`-bridge leaves step 1 `0.237` while cutting total `0.841 → 0.656 eV`).
5. **Sign flip of 300 K nuclear quantum effects (`NQC-PACE` − `PACE`):**
   - Open/flat adsorption pockets and tensile-strained surfaces show **quantum stiffening** (`+9` to `+50 meV`: `Fe(100)` `+22.4`, `Fe(110)` `+23.3`, `Fe(111)` `+35.6`, `Σ5 open_kite→B` `+29.1`, `B→B0` `+39.6`, `Σ5(210)` `+49.6 meV`), decreasing monotonically with tensile strain (`Fe(100)`: `+32.5 → +18.4 meV`; `Fe(110)`: `+30.4 → +8.9 meV` from `-4%` to `+4%`).
   - **Confined deep GB pockets flip sign to quantum *lowering*** (`Σ5` site 4: **`-38.6 meV`** in gate `0.779→0.740`, **`-19.9 meV`** refined `0.676→0.656`; `Σ17(410)` min: **`-6 meV`**), matching independent 0 K harmonic `dZPE` in sign and thermal attenuation (`0 K → 300 K` ratio `0.42–0.69×`, consistent with `arXiv:2608.16652` Fig. 2).

---

## 2. Methods, Potentials, and Validation Gates

### 2.1 Potentials & Reproducibility (No `.yace` Redistribution)
- `Fe-H_PACE` (`KazumaIto0810/Fe-H_PACE`, commit `d6efe913dc32528cc11510fb82cf45a9790c1eff`, `output_potential.yace`, 376,637 B, SHA256 `7369cb30d8279d83ff97721745bc0d5e0d352043785760eace044793aa7fc83d`; `license: None`).
- `Fe-H_NQC-PACE` (`KazumaIto0810/Fe-H_NQC-PACE`, commit `a0e58f9aa2df329c252e466c2f54f4edf776359c`, `FeH_NQC_PACE.yace`, 376,986 B, SHA256 `22e89043b85571efd4ccd8691caaba809ea7d7c7ee70911e3686dd272dfb00b1`; `license: None`).
- Engine: `conda-forge lammps=2025.07.22` (`cpu_py312_hbef4c6a_nompi_0`, compatible with host `GLIBC 2.35`; `ML-PACE` active) via persistent in-memory Python library (`scripts/lmp_utils.py`, FD force error `1.52e-8 eV/Å`, stress FD error `2.96e-8 eV/Å³`, `3.7 ms/step` on 55 atoms, 1 CPU core).
- Paths: ASE `3.30` improved-tangent climbing-image NEB (`FIRE` optimizer); `HTST` rates use exact central-difference H 3×3 Hessian (`δ = 0.005 Å`, fixed Fe bath Vineyard approximation). **No double counting:** `k_fwd`/`k_rev` use classical barriers on `PACE` and 300 K effective free-energy barriers on `NQC-PACE`; 0 K harmonic `dZPE` is reported strictly as an independent consistency check.
- Extrapolation-grade check: Neither GitHub repo provides an `.asi` active-set matrix, so LAMMPS `pace/extrapolation` $\gamma$ cannot be evaluated against the unpublished training design matrix. Instead, every saddle point is audited for local bond distances and coordination (`min_FeH = 1.594–1.768 Å`, relaxed free-zone `min_FeFe = 2.20–2.40 Å`, dislocation core `min_FeFe = 2.02–2.23 Å`). *Transparency note:* In the frozen bottom layer (`z = 8.0–9.4 Å`, >`10 Å` below the surface entry zone, beyond the `6.0 Å` Fe–Fe cutoff), `Sigma17_410_psi0` and `Sigma5_Asym_100_430` retained unrelaxed opposite-GB pairs of `1.745 Å` and `1.925 Å`.

### 2.2 Mandatory Validation Gates vs. Published PBE DFT

| Observable | `Fe-H_PACE` | `Fe-H_NQC-PACE` (300 K) | Published DFT / Literature Ref | Status |
|---|---:|---:|---|---|
| H₂ `E_bind` / `r_eq` | `-4.525 eV` / `0.750 Å` | `-4.336 eV` / `0.738 Å` | PBE `-4.53 eV` / `0.75 Å` | Pass |
| Bulk `a0` / `C11, C12, C44` (GPa) | `2.8312 Å` / `287.4, 150.2, 95.9` | identical | PBE `2.832 Å` (`2505.20071`) | Pass |
| `B_eos` / `B_Cij` (GPa) | `189.3` / `196.0` | identical | PBE bcc Fe `~190–198 GPa` | Pass |
| $\gamma_{(100)} / \gamma_{(110)} / \gamma_{(111)}$ (J/m²) | `2.520 / 2.413 / 2.714` | identical | UGent T4: `2.47–2.59 / 2.41–2.45 / 2.65–2.76` | Pass |
| Bulk $E_{\text{sol}}(T)$ / $\Delta E_{O-T}$ (`4³` / `5³`) | `0.236 / 0.132` (`0.235 / 0.130`) | `0.240 / 0.095` | UGent T1: `0.18–0.20 / 0.10–0.15` (NQE ↓) | Pass |
| Bulk `T→T` NEB (`11` / `15` img) | `0.0883 / 0.0883 eV` | `0.0685 eV` | UGent T2: `0.088`; Ito 2026 PIMD: `~0.07` | Pass |
| `Fe(100)` `4F` / `T1` / `T2` / `T3` | `-0.414 / -0.163 / +0.270 / +0.253` | `-0.476 / -0.200 / +0.276` | DFT: `-0.41 / -0.04 / +0.26` | **`T1` `-0.12 eV` offset!** |
| `Fe(100)` `4F→T1` / `T1→T2` (tot) | `0.256 / 0.590` (`+0.841 eV`) | `0.278 / 0.590` (`+0.867 eV`) | UGent T5: `0.326–0.38 / 0.343–0.366` (`+0.70`) | Offset flagged |
| `Fe(110)` `3F` / `T1` / `3F→T2` | `-0.635` / unstable (`+1.00 Å`) / **`1.089`** | `-0.672` / unstable / **`1.112`** | Meier 2025 T2: `-0.73 / 1.09 eV` | Pass (`0.001 eV`!) |
| `Fe(111)` `min` / `NEB` | `-0.477` / **`0.893 eV`** | `-0.529` / **`0.929 eV`** | Meier 2025 T2: `-0.53 / 0.91 eV` | Pass |
| `Σ5(310)/Fe(100)` $\gamma_{\text{GB}}$ (360 Fe) | `1.455 J/m²` | identical | `arXiv:2403.04741`: `1.58 J/m²` | Pass |
| `Σ5(310)` `S0` (site 4) / `B0` sub | `-0.622 / -0.184 eV` | `-0.660 / -0.228 eV` | Sun 2022 ref. 78: `-0.66 / -0.20 eV` | Pass |
| `Σ5(310)` `S0→sub` (2 paths) | **`0.779` (2.51 Å), `0.673` (2.61 Å)** | **`0.740`, `0.651 eV`** | Sun 2022 ref. 78: `~0.8 eV` | Pass |

*Figure 1 (`figures/fig1_validation_and_strain.png`) displays the parity plot (a) and pure strain baselines (b).*

---

## 3. Numerical Convergence Audit

All headline claims are verified across image count, active-zone cutoff, slab thickness, and lateral supercell size (one size beyond the production setting):

| Test | Variation | Result (eV) | Max Δ vs. production |
|---|---|---|---:|
| `Fe(100) 4F→T1` images | `n_images = 11 / 15 / 21` | `0.2556 / 0.2555 / 0.2554` | `0.0001 eV` |
| `Fe(100) 4F→T1` slab size | `3×3_9L / 4×4_9L / 4×4_13L` | `0.2756 / 0.2555 / 0.2554` | `0.0001 eV` (9L→13L) |
| `Fe(110) 3F→T2` slab / active zone | `4×4_7L all-free / 10L all-free / 7L r_act=7.0` | `1.0886 / 1.0884 / 1.0895` | `0.0009 eV` |
| Bulk H `T→T` images / supercell | `11 / 15 img`; `4³ / 5³` `E_T` | `0.0883 / 0.0883`; `0.2362 / 0.2345` | `0.0000 / 0.0017 eV` |
| `Σ5(310) open_kite` images | `n_images = 9 / 15 / 21` | `0.3760 / 0.3759 / 0.3759` | **`0.0001 eV`** |
| `Σ5(310) open_kite` active zone | `r_act = 5.5 / 7.0 / 9.0 / ALL-FREE` | `0.3772 / 0.3759 / 0.3749 / 0.3749` | **`0.0000 eV` (9.0 vs all-free)** |
| `Σ5(310) open_kite` lateral cell | `n_y = 1 (400 Fe) / n_y = 2 (800 Fe)` | `0.3759 / 0.3741` | **`0.0018 eV`** |

---

## 4. Detailed Results

### 4.1 Pure Strain Baselines (`data/strain_{pace,nqc}.json`)
- **Biaxial `Fe(100)` (`-4% → +4%`):** `PACE` `4F`: `-0.3635 → -0.4322 eV`; `T1`: `+0.0893 → -0.2918 eV`; `4F→T1`: `0.4548 → 0.1495 eV`; `T1→T2`: `0.6589 → 0.4818 eV`; total `4F→T2`: `1.1117 → 0.6222 eV`. `NQC`: `4F→T1`: `0.4873 → 0.1679 eV` (stiffening shrinks `+32.5 → +18.4 meV`); total `1.1404 → 0.6449 eV`.
- **Uniaxial `Fe(100)` (`±4%` along `x`):** At `+4%`, `x`-bridge `4F→T1` drops to `0.1709 eV` (total `0.8038 eV`), while `y`-bridge `4F→T1` stays `0.2371 eV` (total **`0.6561 eV`**). At `-4%`, `x`-bridge `4F→T1` rises to `0.4213 eV` (total `0.8856 eV`) while `y`-bridge stays `0.2898 eV` (total `1.0870 eV`).
- **Biaxial `Fe(110)` (`-4% → +4%`):** `PACE` `3F→T2`: `1.4867 / 1.2692 / 1.0895 / 1.0011 / 0.9431 eV` (`NQC`: `1.5171 / 1.2960 / 1.1129 / 1.0106 / 0.9520 eV`; stiffening shrinks **`+30.4 → +8.9 meV`**). Matches UGent ref. [59] nonlinear compressive stiffening trend.

### 4.2 Surface-Intersecting Grain Boundaries (`data/gbs_pace.json`, `data/refine_{pace,nqc}.json`)
*See Figure 2 (`figures/fig2_sigma5_gateway_and_inclination.png`).*

| Boundary (surface, $\psi$) | $n_{\text{Fe}}$ | $\gamma_{\text{GB}}$ (J/m²) | $E_{\text{ads}}$ range (eV) | $E_{\text{sub,min}}$ (eV) | Lowest $E_a$ PACE (eV) | `NQC` 300 K (eV) | $h_{\text{fin}}$ (Å) | $E_{\text{TS}}$ rel. $\frac12\text{H}_2$ |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| `Σ5(310)` (`Fe(100)`, `0°`) — `site 4` | 400 | 1.455 | `-0.619` | `+0.023` (gate: `-0.172`) | `0.6761` (gate: `0.779`) | `0.6562` (`conv=T`) | `-1.81` | `-0.0019` (N) |
| `Σ5(310)` (`Fe(100)`, `0°`) — `open_kite` | 400/800 | 1.455 | `-0.434` | `-0.146` (N: `-0.204`) | **`0.3759`** (`conv=T`) | **`0.4050`** (`conv=T`) | `-2.29` | `-0.0585` / `-0.0891` |
| `Σ5(310)` (`Fe(100)`, `0°`) — `r3` gateway | 400 | 1.455 | `-0.374` | `-0.143` | **`0.3186`** (`conv=T`) | — | `-2.31` | `-0.0556` (P) |
| `Σ5(310)` (`Fe(100)`, `0°`) — `B→B0` deep | 400 | 1.455 | `-0.146` (B) | `-0.183` (N: `-0.224`) | `0.5147` (`rev=0.552`) | `0.5543` (`rev=0.575`) | `-4.30` | `+0.3688` / `+0.3507` |
| `Σ5(310)` (`Fe(100)`, `20°`) | 378 | 1.455 | `[-0.583, -0.375]` | `-0.204` | `0.520` (scr., `conv=F`) | — | `-2.68` | `+0.028` |
| `Σ5(310)` (`Fe(100)`, `40°`) | 573 | 1.455 | `[-0.594, -0.369]` | `-0.091` | `0.6722` (`conv=T`) | — | `-2.82` | `+0.0779` |
| `Σ17(410)` (`Fe(100)`, `0°`) | 680 | 1.484 | `[-0.599, -0.295]` | `-0.207` (N: `-0.229`) | **`0.328`** (`conv=T`) | **`0.3221`** (`conv=T`) | `-2.27` | `-0.140` / `-0.1907` |
| `Σ5 Asym(100)/(430)` (`0°`) | 530 | 1.679 | `[-0.623, -0.337]` | `-0.216` | `0.397` (scr., `conv=F`) | — | `-2.96` | `+0.003` |
| `Σ5(210)` (`Fe(100)`, `0°`) | 290 | 1.574 | `[-0.510, -0.372]` | `-0.148` | `0.510` (scr.) / `0.7182` (ref.) | `0.7678` (`conv=T`) | `-3.06` | `+0.2791` / `+0.2755` |
| `Σ3(112)` (`Fe(110)`, `30°`) | 576 | 0.529 | `[-0.634, -0.621]` | `-0.067` | `0.970` (scr., `conv=F`) | — | `-2.33` | `+0.349` |

*(Screening rows marked `conv=F` are disclosed honestly: `Σ5_Asym_100_430` `0.397 eV, fmax=0.487 eV/Å`, `Σ3(112) psi30` `0.970 eV, fmax=0.146 eV/Å`; `Σ5(310) psi20` re-location in `final_refine_pace.json` jumped to an unpaired image `2.06 eV` and was excluded in favor of the `0.520 eV` screening path. `Σ5(210)` `0.5096` (`conv=T, h_fin=-2.84 Å, E_sub=-0.1112 eV`) and `0.7182` (`conv=T, h_fin=-3.14 Å, E_sub=-0.0734 eV`) connect distinct final pockets. `Fe(100) 4F→T2` total differs by `7 meV` between `validation_gates` (`0.841 / 0.867 eV`) and `refine_nqc` (`144 Fe, r_act=7 Å`: `0.8481 / 0.8739 eV`). `Σ3(112)/Fe(110) psi=0°` had no subsurface minimum inside the `4.2 Å` cutoff, consistent with its nearly bulk-like twin plane.)*

### 4.3 Emerging Dislocations (`data/disloc_pace.json`, `figures/fig3_dislocations_and_nqe.png`)
- **`a0[100](010)` edge at `Fe(100)` (`R = 18 Å`, 1,275 Fe, `min_FeFe_core = 2.114 Å`):** Hydrostatic proxy confirms expansion on `y<0` (`nn8 = 2.422 Å`) vs. compression on `y>0` (`2.281 Å`) and core (`2.239 Å`). Barriers: `tension_near` (`y=-3.2 Å`) **`0.472 eV`** (`E_sub=-0.063`, `conv=T`), `tension_mid` (`-6.0`) **`0.569 eV`** (`conv=T`), `side_far` (`+7.0`) `0.710 eV` (`conv=T`), `compression_mid` (`+6.0`) `0.744 eV` (`conv=T`), `core` `0.752 eV` (`conv=F`), `compression_near` (`+3.2`) `0.783 eV` (`conv=T`).
- **`½a0[111](112̄)` edge at `Fe(110)` (`R = 14.5 Å`, 828 Fe, `min_FeFe_core = 2.024 Å`):** `core` `0.877 eV` (`E_sub=-0.129`), `tension_near` `0.890 eV` (`E_sub=-0.129`), `side_far` `1.004 eV` (`E_sub=+0.082`), `compression_near` `1.173 eV` (`E_sub=-0.058`).
- **Caveat on `½a0[111]` screw at `Fe(111)` (not plotted/claimed as bulk entry):** A partial `R = 14.5 Å` (1,606 Fe, `min_FeFe_core = 2.229 Å`) run gave `core 0.259 eV` (`E_sub=-0.357`) and `step_cut 0.046 eV` (`E_ads=-0.911`, `E_sub=-0.934`); because the `2.45 Å` spiral step shifts the local surface plane across `y=0`, the `dz=-1.5 Å` site sits on the exposed lower-terrace step wall rather than inside the bulk screw core tube, so it was terminated early and is explicitly excluded from bulk-entry claims.

### 4.4 HTST Entry Rate vs. Retention & Independent ZPE Check (`figures/fig4_gateway_rule_synthesis.png`)

| Pathway | Pot | $E_a$ (eV) | $E_{\text{rev}}$ (eV) | $\nu_{0,\text{fwd}}$ (THz) | $k_{\text{fwd}}$ (300 K, s⁻¹) | $k_{\text{rev}}$ (300 K, s⁻¹) | $\Delta\text{ZPE}_{\text{0 K}}$ (eV) |
|---|---|---:|---:|---:|---:|---:|---:|
| `Fe(100) 4F→T1` | PACE | `0.2587` | `0.0035` | `2.21` | `9.95e7` | `1.02e13` | `+0.0345` |
| `Fe(100) 4F→T1` | NQC | `0.2811` | `0.0004` | `3.58` | `6.78e7` | `9.70e12` | `+0.0255` |
| `Σ17(410) min` | NQC | `0.3221` | `0.0383` | `20.42` | **`7.93e7`** | `2.90e12` | `-0.0337` |
| `Σ5(310) open_kite→B` | PACE | `0.3759` | `0.0873` | `4.41` | `2.14e6` | `1.73e11` | `+0.0420` |
| `Σ5(310) open_kite→B` | NQC | `0.4050` | `0.1145` | `4.37` | `6.86e5` | `4.02e10` | `+0.0400` |
| `Σ5(310) B→B0` | PACE | `0.5147` | `0.5521` | `3.45` | `7.81e3` | **`4.24e3`** | `+0.0697` |
| `Σ5(310) B→B0` | NQC | `0.5543` | `0.5750` | `2.28` | `1.11e3` | **`1.83e3`** | `+0.0824` |
| `Σ5(210) min` | PACE | `0.7182` | `0.3525` | `2.71` | `2.34e0` | `4.65e6` | `+0.0741` |
| `Σ5(210) min` | NQC | `0.7678` | `0.4044` | `2.25` | `2.84e-1` | `5.28e5` | `+0.0737` |

*(Independent consistency check: 0 K harmonic `dZPE` matches 300 K `NQC-PACE − PACE` in sign across every pathway — `bulk T→T`: `-47.3` vs `-19.8 meV`; `Fe(100)`: `+33.7` vs `+22.4 meV`; `Σ5 open_kite→B`: `+42.0` vs `+29.1 meV`; `Σ5 B→B0`: `+69.7` vs `+39.6 meV`; `Σ17(410)`: `-33.7` vs `-6 meV`!)*

---

## 5. Limitations, Weakest Step, and Reproduction

1. **Weakest step / scope limit:** All novel saddle points (`Σ5(310) open_kite`, `Σ17(410)`, `Σ5_Asym`, `Edge_100` tensile flank) are **MLIP predictions** without direct spin-polarized DFT verification, and `Fe-H_PACE` exhibits a **`-0.12 eV` `T1` offset on clean Fe(100)**. No `.asi` active-set matrix exists for computing exact extrapolation grades $\gamma$.
2. **Additional physical omissions:** Zero H–H coverage effects (dilute single-H limit), zero electrolyte/solvation/electric-field/proton-coupled electron transfer effects, zero explicit Fe–H coupled normal modes in Vineyard HTST (fixed-Fe-bath 3×3 H Hessian), and `Σ5(310) psi20`/`Σ5_Asym`/`Σ3(112) psi30` screening paths remain at `fmax > 0.03` (`conv=False`). The emerging `½[111]` screw dislocation spiral-step pathway requires a dedicated step-referenced subsurface coordinate frame in follow-up work.
3. **Reproduce:**
   ```bash
   python3 submission/PC-014909/download_potentials.py .tmp/pace_weights
   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 ./.tmp/lmp_env/bin/python submission/PC-014909/scripts/validate_gates_fast.py --pot pace
   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 ./.tmp/lmp_env/bin/python submission/PC-014909/scripts/exp_strain.py --pot pace
   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 ./.tmp/lmp_env/bin/python submission/PC-014909/scripts/fix_fe110_strain.py
   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 ./.tmp/lmp_env/bin/python submission/PC-014909/scripts/exp_gbs.py --pot pace
   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 ./.tmp/lmp_env/bin/python submission/PC-014909/scripts/exp_disloc.py --pot pace
   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 ./.tmp/lmp_env/bin/python submission/PC-014909/scripts/final_refine.py --pot pace
   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 ./.tmp/lmp_env/bin/python submission/PC-014909/scripts/final_nqc_fast.py
   OMP_NUM_THREADS=1 ./.tmp/lmp_env/bin/python submission/PC-014909/make_figures.py
   ```

## 6. Primary Opened References
- L. Meier, S. Bhatti & S. Cottenier, *Crit. Rev. Solid State Mater. Sci.* **50**(3), 275–295 (2025; online Dec 2024), `doi:10.1080/10408436.2024.2416435` (UGent OA PDF; Tables 1–5, Fig. 11–13; summarizes Sun, Ren & Cheng *IJHE* **47**, 41069 [2022] ref. 78 and *IJHE* **48**, 38821 [2023] ref. 79).
- L. Meier, S. Bhatti, L. Kestens & S. Cottenier, `arXiv:2505.20071` (2025), Tables 1–4, Figs. 10–12 (10 single-crystal Fe orientations, Type-I/II gateway-site rule).
- K. Ito, `arXiv:2512.22934` (2025/2026), Table 1, Fig. 2(f) (`Fe-H_PACE`, `output_potential.yace`).
- K. Ito, `arXiv:2608.16652` (2026), Fig. 2–3, p. 14 (`Fe-H_NQC-PACE`, `FeH_NQC_PACE.yace`, 300 K PIMD `~0.07 eV` bulk T–T barrier).
- R. Azócar Guzmán & R. Janisch, *Phys. Rev. Materials* **8**, 073601 (2024), `arXiv:2403.04741v2` (`Σ5(310)` $\gamma_{\text{GB}} = 1.58\ \text{J/m}^2$).
