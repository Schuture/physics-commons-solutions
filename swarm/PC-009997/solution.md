# PC-009997 Partial Result: Audit, Exact Pole-Cancellation Reanalysis, and Continuum $\pi\pi$-Pole Update for `arXiv:2501.00903` ($B \to \rho \ell \bar{\nu}$)

## Scope & Verdict Summary

**Verdict: `partial`** — The full problem (physical-mass, continuum-extrapolated lattice QCD $B \to \rho \ell \bar{\nu}$ form factors with controlled uncertainties for $|V_{ub}|$) remains **open** as of December 25, 2026 (confirmed by opened primary sources: `2501.00903`, `2611.21112`, `2605.26213`, `rpp2026-rev-lattice-qcd.pdf`, `PoS(LHCP2026)085`, and the active FMF Ljubljana project `J1-70036`, Mar 2026–Feb 2029; plus INSPIRE `refersto:recid:2864308` covering all 24 citations of `2501.00903`). Completing it requires GPU-scale $B \to \pi\pi$ three-point correlation functions on lighter-pion, finer-spacing ensembles.

What **is** accomplished here — strictly non-GPU, reproducible in ~40 s on 1 CPU core using only public machine-readable ancillary files (`2501.00903`, `2611.21112`, `1807.08357`, `1503.05534`) — consists of four exact, checkable results:

1. **Discovery and exact symbolic/numerical proof of a three-fold kinematic-constraint bug in `arXiv:2501.00903` (PRL 134, 161901 (2025), no erratum).**
2. **Moving-frame Lellouch–Lüscher reanalysis of all 64 vector (`me_V.dat`) and 183 axial (`me_A.dat`) matrix elements**, comparing five scattering-amplitude choices (`2501.00903` `BWI`, `2611.21112` Nov 2026 4-ensemble continuum `C13` `BWI`, `1807.08357` `BWII`, and joint `C13` spectrum + $V$ + $A$ `BWI`/`BWII` fits), checking $z$-expansion convergence ($N=1,2,3$) and $s$-dependence, and introducing an exact all-$s$ pole-cancellation ansatz with no extra parameters.
3. **Full 84-model AIC-weighted $\pi\pi$ pole-residue evolution from `arXiv:2611.21112` (Nov 2026)** between `C13` ($m_\pi = 316.6\text{ MeV}$, $m_{\eta_s} = 671.8\text{ MeV}$) and the physical point ($m_\pi = 139.57\text{ MeV}$, $m_{\eta_s} = 688.5\text{ MeV}$), validated directly against the published physical pole.
4. **Resonance form-factor tables $f^R(q^2)$ (real, imaginary, and modulus) compared to `arXiv:1503.05534` BSZ LCSR (`Brho_LCSR.json`, exact rank-11 constrained covariance) and exploratory combined BSZ + BGL unitarity-bound diagnostics** using `arXiv:2605.26213` $b \to u$ susceptibilities.

**Explicit non-claims:** All weak-current lattice matrix elements come from the single `C13` ensemble ($32^3\times 96$, $a = 0.11403(77)\text{ fm}$, $a^{-1} = 1.73048\text{ GeV}$, $m_\pi = 316.6\text{ MeV}$). We do **not** claim physical-mass lattice $B \to \rho$ form factors, a $|V_{ub}|$ extraction, or that `2501.00903` secretly used `BWII` (its $a_1$ slopes match `BWI`).

---

## Reproducibility & Input Checksums

Command (1 CPU core, ~40 s):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  <path> submission/PC-009997/analyze_pc009997.py \
  --data-dir .tmp/lat-excl/papers --out-dir submission/PC-009997/data
```

Outputs generated in `submission/PC-009997/data/`:
- `summary_results.json` (all checks, fits, covariances, SHA256 hashes of every input file)
- `fres_table.csv` ($f^R(q^2)$ across $q^2 \in [0, 20]\text{ GeV}^2$)
- `models_2611_84.csv` (all 84 models from `2611.21112` with AIC weights, poles, and $|c_\rho/k_\rho|$)

Input files (full SHA256 recorded in `summary_results.json`):
- `2501.00903/anc/params.dat` (`3a9a505c...`), `me_V.dat` (`b41811a2...`), `me_A.dat` (`2ebe1b56...`)
- `2611.21112/anc/qcfit_ensemble_data.h5` (`3898344f...`), `fit_results.h5` (`1b3ad2d2...`)
- `1503.05534/anc/Brho_LCSR.json` (`4064712a...`)
- `1807.08357/anc/BWII.dat` (`59dae9d6...`)

---

## 1. Exact Audit of `arXiv:2501.00903` (`params.dat` & Supplemental Material)

### 1.1 Three-Fold Bug in the $A_0(0) = A_3(0)$ Kinematic Constraint

From Eq. (4) of `2501.00903` (verified symbolically in `sympy` inside `analyze_pc009997.py`), eliminating $A_2$ via the exact relation between $A_{12}$ and $(A_1, A_2)$,
$$A_{12}(q^2,s) = \frac{(m_B+\sqrt{s})^2 (m_B^2-s-q^2) A_1 - \lambda(m_B^2,s,q^2) A_2}{16 m_B s (m_B+\sqrt{s})},$$
and substituting into $A_3 = \frac{m_B+\sqrt{s}}{2\sqrt{s}} A_1 - \frac{m_B-\sqrt{s}}{2\sqrt{s}} A_2$ cancels $A_1$ identically at $q^2 = 0$, giving the true $1/q^2$ pole-cancellation condition:
$$A_0(0,s) - \frac{8 m_B \sqrt{s}}{m_B^2 - s} A_{12}(0,s) = 0 \qquad \Longleftrightarrow \qquad A_0(0,s) = c_{12}(s)\, A_{12}(0,s).$$
(For contrast, `1503.05534/anc/Brho_LCSR.json` obeys this exact condition: its 12×12 covariance has one null eigenvalue $-9.89\times 10^{-10}$ whose eigenvector satisfies $a_0^{A_0} - 1.200107\,a_0^{A_{12}} = 0$, matching $8 m_B m_\rho / (m_B^2 - m_\rho^2) = 1.2006$ at $m_B = 5.2795, m_\rho = 0.77526\text{ GeV}$.)

In `2501.00903/anc/params.dat`, the 6×6 axial covariance matrix on $[a_0^{A_0}, a_1^{A_0}, a_0^{A_1}, a_1^{A_1}, a_0^{A_{12}}, a_1^{A_{12}}]$ has eigenvalues
$$[-1.995\times 10^{-16},\; 1.367\times 10^{-8},\; 1.650\times 10^{-7},\; 3.747\times 10^{-6},\; 1.038\times 10^{-4},\; 5.817\times 10^{-3}].$$
The normalized null eigenvector is
$$v_0 = [-2.15\times 10^{-10},\; +0.1053564,\; +1.79\times 10^{-9},\; -0.9891980,\; -1.05\times 10^{-9},\; +0.1019183].$$
This matches to $\|v_0 - \hat{w}_{\rm bug}\|_2 = 2.81\times 10^{-6}$ (with $w_{\rm bug}\cdot a = 2.08\times 10^{-6}$ and $\sqrt{w_{\rm bug}^T C w_{\rm bug}} = 1.15\times 10^{-6}$, consistent with rounding precision in `params.dat`) the linear constraint:
$$a_1^{A_0} - \frac{m_B + 2m_\pi}{2m_\pi} a_1^{A_1} + \frac{8 m_B (2m_\pi)}{m_B^2 - 4m_\pi^2} a_1^{A_{12}} = 0,$$
with $am_B = 3.0696$, $am_\pi = 0.18295$ ($c_1 = 9.389177$, $c_{12} = 0.967355$). Three simultaneous errors appear:
1. **Sign flip in $A_3$**: using $A_3 = \frac{m_B+\sqrt{s}}{2\sqrt{s}} A_1 + \frac{m_B-\sqrt{s}}{2\sqrt{s}} A_2$ fails to cancel $A_1$, producing the exact spurious term $-\frac{m_B+\sqrt{s}}{\sqrt{s}} A_1$ (verified in `sympy`).
2. **Applied to the $z$-slope coefficients $a_1^{(f)}$ only**, not to $f(0) = a_0^{(f)} + a_1^{(f)} z^{(f)}(0)$ (all three $a_0$ components of $v_0$ are $<2\times 10^{-9}$).
3. **Evaluated at threshold $\sqrt{s} = 2m_\pi = 0.3659$**, rather than at the $\rho$ mass $am_\rho = 0.4616$ ($c_{12} = 1.2309$) or complex pole $a\sqrt{s_\rho} = 0.4598 - 0.0112i$ ($c_{12} = 1.2258 - 0.0311i$).

**Quantitative violation in `params.dat`:** Using $z^{(A)}(0) = 0.227960$, the published unscaled values at $q^2 = 0$ are $A_0(0) = 0.0443(169)$, $A_1(0) = 0.01692(211)$, $A_{12}(0) = 0.00787(327)$. Thus:
- At $s = m_\rho^2$: $A_0(0) - c_{12}(m_\rho) A_{12}(0) = +0.0346(143)$ (**$2.43\sigma$** violation; required $A_{12}(0) = 0.0360$, a factor of **$4.57\times$** larger than published).
- At $s = 4m_\pi^2$: $A_0(0) - c_{12}(2m_\pi) A_{12}(0) = +0.0367(148)$ (**$2.48\sigma$** violation; factor **$5.82\times$**).

**No-go for $s$-independent $A_0(q^2), A_{12}(q^2)$:** Across the lattice kinematic range $a\sqrt{s} \in [0.40, 0.59]$, $c_{12}^{-1}(s)$ drops from $0.9430$ to $0.6263$ (**33.6% variation**). Hence $s$-independent $A_0(q^2)$ and $A_{12}(q^2)$ cannot cancel the $1/q^2$ kinematic singularity simultaneously across all $\sqrt{s}$.

### 1.2 Renormalization Status of `me_V.dat` and `me_A.dat`

*(Note: visual inspection confirms `supplemental_material.pdf` p. 1 Eq. (3) prints the exact simple pole $f(q^2,s) = (a_0^{(f)} + a_1^{(f)} z^{(f)}(q^2)) / (1 - q^2/[m_P^{(f)}]^2)$, matching `main.tex` line 153, Fig. 2, and `params.dat`.)*

Using the published `params.dat` pole check reproduces $ak_\rho = 0.13942 - 0.00920i$ (paper: $0.1394(14) - i\,0.00920(30)$) and $ac_\rho = 1.2849 - 0.1973i$ (paper: $1.290(39) - i\,0.198(17)$), with $|c_\rho/k_\rho| = 9.3040$. Comparing our exact moving-frame Lellouch–Lüscher predictions (from `params.dat`) directly against `me_V.dat` and `me_A.dat` (without multiplying by $Z_V = \sqrt{0.7903 \times 9.500} = 2.74005$) yields:
- Vector (`64` points): mean $y_V / \text{pred} = 1.0151$ (weighted mean $1.0114$), diagonal $\chi^2_V(64) = 114.3$.
- Axial (`183` points): mean $y_A / \text{pred} = 1.0631$ (weighted mean $1.0507$), diagonal $\chi^2_A(183) = 399.8$.

Therefore `me_V.dat` and `me_A.dat` are **already renormalized** (multiplying by $Z_V = 2.74005$ would double-count renormalization). The residual ~1–5% offset relative to `params.dat` (yielding diagonal $\chi^2_V = 114.3$ and $\chi^2_A = 399.8$, largest for $A_0, A_{12}$ at ~1.6–2.3$\sigma$ relative to `params.dat` errors) reflects the unpublished inter-matrix-element covariance and $(m_R, g)$ correlations (plus possible $d_1^{(b)} = 0.07498$ / $\rho_\Gamma = 1$ conventions not separately itemized in the ancillary files).

---

## 2. Numerical Validation & Moving-Frame Lellouch–Lüscher Reanalysis

### 2.1 Numerical Checks (Convergence & Limiting Cases)
- **Ewald-split Lüscher zeta invariance** (`Z_00`, `Z_20` at $\vec{d}=(0,1,1), \gamma=1.09, q^2=0.43$; `Z_22` at $\vec{d}=(1,1,1), \gamma=1.13, q^2=0.65$):
  - `nmax = 5` vs `nmax = 6` at $\Lambda = 1.0$: max difference $9.95\times 10^{-14}$ (`Z_00`), $1.50\times 10^{-12}$ (`Z_20`), $3.87\times 10^{-13}$ (`Z_22`).
  - $\Lambda \in \{0.5, 1.0, 2.0\}$ at `nmax = 5`: max difference $1.59\times 10^{-7}$ (`Z_00`), $2.27\times 10^{-6}$ (`Z_20`), $5.55\times 10^{-7}$ (`Z_22`), limited only by the $\Lambda=0.5$ Gaussian tail at `nmax=5`.
- **Irrep $\cot\phi$**: matches `1807.08357` Table I for `(000)`, `(001)`, `(011)` (`B1`, `B2`, `B3`), and `(111)`.
- **Spline-vs-direct check** (smooth unwrapped $\phi(E)$ spline used solely inside the fast joint least-squares optimizer; all final reported table entries are recomputed with direct `cot_phi_irrep`): max $|\Delta E| = 5.66\times 10^{-8}$, max rel $|\Delta \phi'/\phi'| = 8.67\times 10^{-5}$.
- **Free-particle limit check** ($g \to 0$): checked across all four frames `(000), (001), (011), (111)` in `summary_results.json` (`module2_ll_checks.free_checks`).

### 2.2 Five-Model Scattering Comparison (`me_V.dat` 64 + `me_A.dat` 183 + `C13` 15-level full covariance)

*Note: `me_V` and `me_A` fits use diagonal weights combining statistical error with `2501.00903` supp. Eq. (37) systematic $\Delta\sigma = \max(|R-C_3|, \sqrt{|\sigma_R^2-\sigma_{C_3}^2|})$ in quadrature, because off-diagonal inter-ME covariances are unpublished. Spectrum $\chi^2$ uses the full 15×15 `C13` covariance from `2611.21112/anc/qcfit_ensemble_data.h5`.*

| Scattering Model | $am_R$ | $g_{\rm BW}$ | $r_0^2$ | $\|c_\rho/k_\rho\|$ | $\chi^2_{\rm spec}/13$ | $\chi^2_V/62$ ($+s$) | $\chi^2_A(N\!=\!1,\text{free})/177$ ($+s$) | $b_s^V$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `2501_BWI` (pub) | 0.46162 | 5.7555 | 0 | 9.304 | 7.75 | 109.8 (81.0) | 190.8 (46.9) | $-0.104(19)$ |
| `2611_C13_BWI` (Nov 2026) | 0.45722 | 5.4788 | 0 | 8.873 | 7.33 | 74.4 (68.4) | 106.3 (48.2) | $-0.051(21)$ |
| `1807_BWII` (`BWII.dat`) | 0.46027 | 5.7711 | 9.61 | 9.387 | 5.05 | 72.1 (72.0) | 108.9 (42.7) | $+0.006(21)$ |
| `joint_BWI` (spec+$V$+$A$) | 0.45551(56) | 5.6317(805) | 0 | 9.113 | 8.63 | 65.9 (63.6) | 102.7 (63.4) | $-0.031(20)$ |
| `joint_BWII` (spec+$V$+$A$) | 0.45746(101) | 5.7656(992) | 3.38(151) | 9.344 | 6.44 | 68.0 (67.2) | 96.6 (52.3) | $-0.018(20)$ |

**Key findings from this table:**
1. Replacing `2501.00903`'s single-ensemble `BWI(0.46162, 5.7555)` with the **independently determined** Nov 2026 4-ensemble continuum `C13` amplitude `2611_C13_BWI(0.45722, 5.4788)` (from `2611.21112`, without fitting `me_V`/`me_A`) improves $\chi^2_{\rm spec}$ ($7.75 \to 7.33$) and slashes diagonal $\chi^2_V + \chi^2_A$ by **$\Delta\chi^2 = -119.9$** ($300.6 \to 180.7$)!
2. The joint `BWI` fit to `C13` spectrum + $V$ + $A$ independently pulls $am_R$ down to $0.45551(56)$ ($\sim 3.2\sigma$ below `2501.00903`'s $0.46162(186)$, and directly consistent with `2611.21112`'s $0.45722(318)$).
3. In `joint_BWII`, the Blatt–Weisskopf radius $r_0^2 = 3.38(1.51)$ is only $2.2\sigma$ from zero once $am_R$ floats to $0.4575$. Thus, while fixed `1807_BWII` gives $\chi^2_V = 72.1$ and eliminates $b_s^V$ ($+0.006(21)$), a shift in `BWI` $am_R$ explains nearly the entire reduction in $\chi^2$.

### 2.3 $z$-Expansion Convergence ($N = 1, 2, 3$) & Exact All-$s$ Pole Cancellation

We compare four axial parameterizations on `me_A.dat` (183 points): unconstrained, the buggy `2501.00903` constraint, the true constraint at $s = m_R^2$ ($A_0(0) = c_{12}(m_R) A_{12}(0)$), and the **exact all-$s$ pole-cancellation ansatz**
$$A_0(q^2,s) = c_{12}(s) A_{12}(q^2,s) + \frac{q^2}{m_B^2} \frac{\sum_{j=0}^N d_j z^j}{1 - q^2/m_B^2},$$
which cancels the $1/q^2$ kinematic pole **identically for all $s$** with the exact same parameter count ($3(N+1)$) as an unconstrained fit.

| Model | $N$ | $\chi^2_{\rm free}/\text{dof}$ | $\chi^2_{\rm true}/\text{dof}$ | $\chi^2_{\rm all\text{-}s}/\text{dof}$ | $A_0(0)$ [true, unscaled] | $A_1(0)$ [true] | $A_{12}(0)$ [true] |
|---|---:|---:|---:|---:|---:|---:|---:|
| `2501_BWI` | 1 | 190.8/177 | 199.5/178 | 190.2/177 | $+0.0053(31)$ | $+0.0164(17)$ | $+0.0043(25)$ |
| `2501_BWI` | 2 | 181.7/174 | 182.0/175 | 181.2/174 | $+0.1407(466)$ | $+0.0193(313)$ | $+0.1143(378)$ |
| `2501_BWI` | 3 | 171.0/171 | 171.2/172 | 170.4/171 | $+2.575(769)$ | $-0.369(584)$ | $+2.092(625)$ |
| `2611_C13_BWI` | 1 | 106.3/177 | 115.1/178 | 103.6/177 | $+0.0117(32)$ | $+0.0276(19)$ | $+0.0096(26)$ |
| `2611_C13_BWI` | 2 | 96.1/174 | 96.6/175 | 93.7/174 | $+0.1347(491)$ | $+0.0841(329)$ | $+0.1105(403)$ |
| `2611_C13_BWI` | 3 | 92.7/171 | 92.7/172 | 90.3/171 | $+1.086(789)$ | $-0.765(598)$ | $+0.892(647)$ |
| `1807_BWII` | 1 | 108.9/177 | 148.3/178 | 101.6/177 | $+0.0231(30)$ | $+0.0310(18)$ | $+0.0188(24)$ |
| `1807_BWII` | 2 | 101.9/174 | 104.6/175 | 96.5/174 | $+0.0577(448)$ | $+0.0797(333)$ | $+0.0470(365)$ |
| `1807_BWII` | 3 | 94.4/171 | 94.5/172 | 88.9/171 | $+1.970(769)$ | $-0.629(601)$ | $+1.605(627)$ |

(Note: for `2501_BWI`, the buggy constraint accidentally gives $\chi^2 = 190.8$, identical to unconstrained; on `2611_C13_BWI`, `1807_BWII`, and `joint_BWI`, it worsens $\chi^2$ by $+14.4$, $+9.5$, and $+10.2$ respectively.)

**Two crucial lessons:**
1. Enforcing the true $N=1$ constraint collapses $A_0(0)$ to near zero ($0.005$–$0.023$ unscaled, i.e., $A_0^R(0) \approx 0.05$–$0.22$ vs LCSR $0.356$), showing $N=1$ is too rigid when constrained properly; adding $N=2$ restores consistency inside the data window and drops $\chi^2$ by $-17.5$ to $-43.7$ ($\sim 3.5$–$6\sigma$!). However, pure high-$q^2$ polynomial extrapolation to $q^2 = 0$ is unstable at $N=2$ ($\pm 35$–$80\%$ errors) and diverges at $N=3$, proving LCSR/dispersive constraints are essential at low $q^2$.
2. The exact all-$s$ ansatz improves $\chi^2$ over the fixed-$m_R$ true constraint at **every** order and **every** scattering model — dramatically at $N=1$ ($\Delta\chi^2 = -9.3$ for `2501_BWI`, $-11.5$ for `2611_C13_BWI`, $-46.7$ for `1807_BWII`, $-22.2$ for `joint_BWI`, $-33.2$ for `joint_BWII`) — because $c_{12}(s)$ naturally absorbs part of the observed $s$-variation without adding extra parameters.

---

## 3. Full 84-Model AIC $\pi\pi$ Pole-Residue Evolution (`arXiv:2611.21112`)

Using all 84 continuum-extrapolated $K$-matrix models (`da1_p1`–`dm6_p7`) in `2611.21112/anc/fit_results.h5` (note: $c_{g,x}$ parameterizes $g_K^2$, with $g_{\rm BW} = \sqrt{3/8}\, g_K$; all 84 models satisfy $g^2 > 0$ at both `C13` and physical point):

- **Exact validation against `2611.21112` Eq. (557):**
  - Our code (AIC weights $w_i \propto \exp[-\frac{1}{2}(\chi_i^2 - 2\,\text{dof}_i)]$, 76.0% weight in $p_1$–$p_4$):
    $$\sqrt{s_\rho}\big|_{\rm phys} = 744.16(11.06)(6.92) - i\,68.82(6.78)(2.94)\text{ MeV}.$$
  - Published `2611.21112`: $744(11)(7) - i\,69(7)(3)\text{ MeV}$ (**exact match**).
  - At `C13` pion mass and physical strange mass: $794.63(4.86)(2.12) - i\,16.92(1.34)(0.36)\text{ MeV}$ (matches `2611.21112` Sec. IV text: *"about $790 - i\,17$ MeV"*).

- **Pole & residue shift (`C13` $\to$ physical point):**

| Point | $m_\pi$ [MeV] | $m_{\eta_s}$ [MeV] | $\sqrt{s_\rho}$ [MeV] | $g_{\rm BW}$ | $\|c_\rho/k_\rho\|$ | $c_\rho/k_\rho$ (AIC mean) |
|---|---:|---:|---:|---:|---:|---:|
| `C13` (2611, 84 models) | 316.6 | 671.8 | $788.78(5.10)(1.93) - i\,16.58(1.32)(0.37)$ | $5.479(205)(79)$ | $8.873(321)(125)$ | $8.847 - 0.689i$ |
| Physical (2611, 84 models) | 139.57 | 688.5 | $744.16(11.06)(6.92) - i\,68.82(6.78)(2.94)$ | $5.949(290)(104)$ | $9.583(443)(158)$ | $9.521 - 1.095i$ |
| `C13` (`2501.00903` pub) | 316.6 | — | $795.69 - i\,19.32$ | $5.756(158)$ | $9.304$ | $9.269 - 0.803i$ |

Model-by-model AIC-weighted elastic pole-factor ratio:
$$\frac{|c_\rho/k_\rho|_{\rm phys}}{|c_\rho/k_\rho|_{\rm C13}} = 1.0802 \pm 0.0241\;(\text{model spread}), \qquad \text{range } [1.0317,\, 1.1767].$$
(Relative to `2501.00903`'s published $|c_\rho/k_\rho| = 9.304$, the ratio is $1.0300$.)

---

## 4. Resonance Form Factors vs BSZ LCSR (`1503.05534`) & Exploratory BGL Check (`2605.26213`)

Selected points from `submission/PC-009997/data/fres_table.csv` ($|f^R(q^2)|$, lattice data window is $q^2 \in [17.58, 20.69]\text{ GeV}^2$; `refit` columns use $N=2$ true constraint at $s=m_R^2$):

| $q^2$ [GeV$^2$] | FF | `2501` pub Re | `2501` pub Im | `2501` pub $\|f^R\|$ | `refit 2501` $N=2$ | `refit 2611 C13` $N=2$ | LCSR `1503.05534` |
|---:|---|---:|---:|---:|---:|---:|---:|
| 0.00 | $V$ | 0.059(100) | -0.005(9) | 0.094(69) | -0.008(67) | 0.095(66) | 0.327(31) |
| 0.00 | $A_0$ | 0.406(152) | -0.035(13) | 0.408(152) | 1.309(433) | 1.195(435) | 0.356(42) |
| 0.00 | $A_1$ | 0.156(18) | -0.014(2) | 0.157(18) | 0.180(292) | 0.746(292) | 0.262(26) |
| 0.00 | $A_{12}$ | 0.073(30) | -0.006(3) | 0.073(30) | 1.064(352) | 0.981(357) | 0.297(35) |
| **17.58** | $V$ | 1.409(41) | -0.122(7) | 1.414(41) | 1.401(31) | **1.416(31)** | **1.356(108)** |
| **17.58** | $A_0$ | 1.523(56) | -0.132(8) | 1.529(57) | 1.661(50) | **1.648(52)** | **1.428(136)** |
| **17.58** | $A_1$ | 0.387(5) | -0.034(2) | 0.388(5) | 0.404(7) | **0.438(8)** | **0.436(53)** |
| **17.58** | $A_{12}$ | 0.309(8) | -0.027(2) | 0.311(8) | 0.362(17) | **0.368(18)** | **0.400(60)** |
| **20.00** | $V$ | 2.180(48) | -0.189(13) | 2.188(48) | 2.220(15) | 2.163(14) | 1.921(180) |
| **20.00** | $A_0$ | 2.107(62) | -0.183(13) | 2.115(63) | 2.239(29) | 2.186(28) | 2.024(218) |
| **20.00** | $A_1$ | 0.473(7) | -0.041(2) | 0.475(7) | 0.499(6) | 0.486(6) | 0.490(65) |
| **20.00** | $A_{12}$ | 0.409(8) | -0.036(2) | 0.411(8) | 0.444(5) | 0.432(5) | 0.425(74) |

Inside the lattice data region ($q^2 = 17.58\text{ GeV}^2$), enforcing the true constraint + $N=2$ + `2611.21112` `C13` amplitude shifts $A_{12}^R$ up by **$+18.6\%$** ($0.3105 \to 0.3684$) and $A_1^R$ up by **$+12.7\%$** ($0.3881 \to 0.4375$), bringing both directly into agreement with `1503.05534` LCSR ($0.400(60)$ and $0.436(53)$).

### Exploratory Combined BSZ ($N=2$, rank-11 exact $A_0(0)=c_{12} A_{12}(0)$) + BGL Unitarity Check

Using the exact 11-dimensional constrained Gaussian prior from `Brho_LCSR.json` plus two lattice anchor points inside the data window ($q^2 = 17.58, 20.0\text{ GeV}^2$ for each FF), and checking the order-2 BGL norm $\sum_{n=0}^2 |\alpha_n^{\rm BGL}|^2 \le 1$ from `2605.26213` Eq. (`eq:outerBGL`), Table `tab:X` ($\Chi_A^0 = 1.603\times 10^{-2}$, $\Chi_V^1 = 5.827\times 10^{-4}\text{ GeV}^{-2}$, $\Chi_A^1 = 2.345\times 10^{-4}\text{ GeV}^{-2}$, $\kappa_I = 3/2$), and Table `tab:outer`:

| Diagnostic Fit (Exploratory — $m_\pi = 316.6\text{ MeV}$ lattice!) | $\chi^2_{\rm LCSR}$ | $\chi^2_{\rm lat}$ | $\chi^2_{\rm tot}/8$ | BGL2 Norms ($V, A_0, A_1, A_{12}$) |
|---|---:|---:|---:|---|
| LCSR only (`1503.05534`) | — | — | — | 0.0111, 0.0134, 0.3190, 0.0110 |
| `pub 2501` + LCSR (no chiral sys) | 22.44 | 29.56 | **52.00** | 0.0868, 0.1221, 0.7862, 0.1026 |
| `pub 2501` + LCSR (10% chiral sys) | 1.53 | 4.63 | 6.16 | 0.0215, 0.0271, 0.2834, 0.0063 |
| `refit 2501 N=2` + LCSR (10% sys) | 1.03 | 3.21 | **4.23** | 0.0212, 0.0283, 0.3285, 0.0091 |
| `refit 2611 C13 N=2` ($\times 1.0802$) + LCSR (10% sys) | 1.99 | 2.70 | **4.69** | 0.0246, 0.0347, 0.4676, 0.0117 |

*(Without a chiral/discretization systematic, the single-ensemble `C13` result exhibits a $\chi^2_{\rm tot} = 52.0/8$ tension with physical-mass LCSR. Adding an illustrative 10% systematic gives good compatibility and satisfies all order-2 BGL unitarity bounds with wide margin. Here `pole=None` is used for $A_1, A_{12}$ following `2605.26213` line 884, since $B_1(5726)$ lies above the $B^*\pi$ threshold $s_\Gamma$; the resulting $0.28$–$0.47$ norm on $A_1$ reflects the unremoved BSZ pole at $m_{B_1}=5.724\text{ GeV}$ — including $\text{Blaschke}(5.724)$ as a sensitivity check drops the 10%-systematic norms to $A_1 = 0.0083$–$0.0088$ and $A_{12} = 0.0057$–$0.0068$, recorded in `summary_results.json` under `bgl_unitarity_order2_with_B1_blaschke`.)*

---

## 5. Limitations, Weakest Steps & What Remains Open

1. **Unpublished inter-matrix-element covariance & jackknife samples** in `2501.00903/anc/me_{V,A}.dat` (weakest step): our refits use diagonal weights with Eq. (37) systematics in quadrature, so $\chi^2$ differences are diagnostic rather than exact correlated likelihood ratios (note PRL's own correlated axial fit reports $105.1/178 = 0.59$).
2. **Renormalization details**: `me_V.dat`/`me_A.dat` lack separate documentation of whether $d_1^{(b)} = 0.07498$ is folded into the listed values; $\rho_\Gamma = 1$ (no one-loop calculation, `<5%` estimate in `2501.00903`).
3. **Single unphysical ensemble**: `C13` has $m_\pi = 316.6\text{ MeV}$ and $a = 0.11403\text{ fm}$. Chiral, continuum, and electromagnetic/isospin-breaking ($\rho$–$\omega$ mixing) extrapolations of the $B \to \pi\pi$ three-point matrix elements — and hence a physical-mass lattice $|V_{ub}|$ extraction — remain open and require ongoing HPC programs such as `J1-70036` (2026–2029).
