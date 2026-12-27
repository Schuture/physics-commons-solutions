# PC-002772: Odd Point-Parity Preference in Low-Multipole CMB Temperature Anisotropies

## Executive Summary

We perform an analytical and converged Monte Carlo investigation of the low-multipole odd point-parity preference in Cosmic Microwave Background (CMB) temperature anisotropies using nine real Planck PR3 and PR4 (NPIPE) maps, seven Galactic masks, and the official Planck 2018 low-$\ell$ Blackwell-Rao/QML spectrum, compared against isotropic Gaussian $\Lambda$CDM simulations ($N_{\rm sim}=2\times 10^6$ full-sky, $2\times 10^5$ zero-aliasing ridge-regularized cut-sky Quadratic Maximum Likelihood [QML] correlated across six masks, and $2\times 10^4$ padded $N_{\rm side}=64$ cut-sky MASTER/pseudo-$C_\ell$). Four definite results address every component of the open problem:

1. **Look-elsewhere significance across $\ell_{\max}$ and Galactic masks:** Once the a posteriori choice of cutoff $\ell_{\max}$ and mask is penalized, the odd point-parity preference is statistically consistent with a mild ($1.4\text{--}2.0\sigma$ one-sided) chance fluctuation of isotropic Gaussian $\Lambda$CDM. On the Planck 2018 common mask ($f_{\rm sky}=0.7158$ at $N_{\rm side}=16$), zero-aliasing ridge-only cut-sky QML ($\mathrm{FWHM}=360'$, $\ell_{\rm cov}=63$) yields $R^{TT}(27) \in [0.7726, 0.7850]$ across all seven PR3+PR4 component-separated maps with local $p_{27} \in [2.84\%, 3.68\%]$, 1D look-elsewhere corrected $p_{\rm LEE}(\ell_{\max}\in[3,30]) \in [7.71\%, 9.14\%]$, and 2D joint look-elsewhere corrected $p_{\rm LEE}(\ell_{\max}\in[3,30],\ \text{5 cut-sky masks}) \in [6.35\%, 7.16\%]$ ($[6.54\%, 7.37\%]$ across all 6 masks). Padded $N_{\rm side}=64$ cut-sky MASTER/PCL ($\ell_{\rm inv}=80 \to \ell\in[2,60]$) on the common mask ($f_{\rm sky}=0.7515$) gives $R^{TT}(27)\in[0.8038, 0.8088]$, $p_{\rm LEE}[3,30] \in [10.66\%, 11.42\%]$, and $p_{\rm LEE}[3,60] \in [12.96\%, 13.93\%]$. On the official Planck 2018 low-$\ell$ QML spectrum (`COM_PowerSpect_CMB-TT-full_R3.01.txt`, $f_{\rm sky}=0.86$), the deepest local dip $R^{TT}(22)=0.6820$ ($p_{\rm loc}=0.44\%$) weakens to $p_{\rm LEE}[3,30]=2.24\%$ ($N_{\rm eff}=5.06$) and $p_{\rm LEE}[3,60]=2.83\%$ ($N_{\rm eff}=6.38$), and further to $p_{\rm LEE}[4,30]=6.02\%$ upon excluding the quadrupole ($\ell_{\min}=3$; $17.0\text{--}19.2\%$ on cut-sky QML common mask).
2. **Exact analytical covariance and nonlinear lower-tail sign flip with $S_{1/2}$:** We derive the closed-form exact covariance $\mathrm{Cov}(\hat{C}_k, S_{1/2})$ and fourth-cumulant $\mathrm{Var}(S_{1/2})$ for full-sky isotropic Gaussian skies, matching $2\times 10^6$ MC to $2.2\times 10^{-4}$ (mean) and $1.8\times 10^{-3}$ (std). We resolve the apparent contradiction between Kim & Naselsky (2011, claiming positive association) and Jones et al. (2023/2026, reporting tail anti-correlation $\times 0.4\text{--}0.8$): globally, $R^{TT}(27)$ and $S_{1/2}$ have a **strongly positive** Pearson correlation ($+0.3691$ full-sky, $+0.3466$ cut-sky QML vs $+0.3312$ exact sandwich linear prediction, $+0.3129$ cut-sky MASTER), driven overwhelmingly by the right-skewed upper tail of $\ell=2$ alone ($\ell=2$ accounts for $108.0\%$ of net $\mathrm{Cov}(D^{TT}(27), S_{1/2})$ with $\ell=3$ at $-6.9\%$, $101.6\%$ of $\mathrm{Cov}(D_+(27), S_{1/2})$, $94.0\%$ of $|\ell=2|/(|\ell=2|+|\ell=3|)$, and $90.8\%$ of $\sum_{\ell=2}^{15}|\mathrm{Cov}(\mathcal{D}_\ell, S_{1/2})|$). However, exact angular parity decomposition $S_{1/2}=S_{1/2}^{++}+S_{1/2}^{--}+2S_{1/2}^{+-}$ proves that the even–odd cross term vanishes identically on $[60^\circ,120^\circ]$ and is strictly negative on $[120^\circ,180^\circ]$ ($\mathcal{I}_{23}=-39/512$). Once $S_{1/2}$ is pinned in the extreme lower tail ($C_2\ge 0$ near zero), further reducing $R^{TT}$ requires elevating odd multipoles ($C_3,C_5,\dots$), which breaks even–odd cancellation on $[120^\circ,180^\circ]$ and increases $S_{1/2}$. Consequently, the lower-tail dependence ratio $\tau(p)=P(R^{TT}(27)\le q_p, S_{1/2}\le q_p)/p^2$ crosses continuously from $\tau(0.20)=1.288$ to $\tau(0.01)=0.500$ ($\tau(0.005)=0.360$ full-sky; $\tau(0.01)=0.550$ cut-sky QML), and asymmetric $\tau(p_R=0.03, p_S=0.001)=0.550\pm 0.096$, directly reproducing Jones et al. (2023/2026). Excluding $\ell=2$ immediately flips both bulk correlation ($\rho=-0.0320$, Spearman $-0.0803$; cut-sky QML $-0.0271$) and tail dependence ($\tau(0.05)=0.315$, $\tau(0.01)=0.090$) negative.
3. **Foreground, PR4/NPIPE, and instrumental noise audit:** Across PR3 (`SMICA`, `SMICA-noSZ`, `Commander`, `NILC`, `SEVEM`, `SEVEM-70GHz`) and PR4 (`NPIPE SEVEM`), cut-sky QML on the common mask agrees within $\Delta R^{TT}(27)=\pm 0.006$ ($0.7726\text{--}0.7850$, with `PR3 SEVEM` $0.7817$ vs `PR4 SEVEM` $0.7816$) and MASTER within $\pm 0.0025$ ($0.8038\text{--}0.8088$). Half-mission noise `(HM1-HM2)/2` has $\max \mathcal{D}_\ell^{\rm noise}(2\le\ell\le 30)=0.340\,\mu\mathrm{K}^2$ ($N/S=1.40\times 10^{-4}$), and apples-to-apples ridge-only `HM1×HM2` cross-QML gives $R^{TT}(27)=0.77551$ vs full-mission $0.77516$ ($\Delta R = -3.5\times 10^{-4}$). Unmasked Galactic foregrounds in `Commander` and `SEVEM` (`PR3`/`PR4`) push full-sky $R^{TT}(27)$ *upward* to $0.8167\text{--}0.9042$, confirming that symmetric Galactic residuals carry even parity and suppress rather than create odd-parity preference.
4. **Directional parity estimators and kinematic/dipole contamination:** We prove exact analytical identities (verified to $<2\times 10^{-15}$ against Wigner rotations) reducing Zhao (2014)'s $D_\ell(\hat{q})$ to pointwise multipole squares $T_\ell(\hat{q})^2$ and $\tilde{D}_\ell(\hat{q})$ to the angular-momentum quadratic form $\hat{q}^T \mathbf{L}^{(\ell)}\hat{q}/(2\ell+1)$ (making $g_4$ minimization an exact $3\times 3$ generalized eigenvalue problem). At $\ell_{\max}=27$, $g_4$ points $59^\circ\text{--}76^\circ$ from the CMB dipole across all maps; $g_1/g_2$ dipole alignment on `SMICA` ($14.6^\circ/8.7^\circ$) fails to hold on un-inpainted `Commander` ($60.6^\circ/60.1^\circ$) and `SEVEM` ($43^\circ\text{--}45^\circ$), and upon removing $\ell=2,3$, $g_2(27)$ exhibits a shallow bimodal landscape with two nearly degenerate minima ($8^\circ\text{--}12^\circ$ vs $52^\circ\text{--}54^\circ$, $|\Delta g_2|=0.002\text{--}0.010$ on `SMICA`/`NILC`/`Commander`) in which `SMICA` shifts to $52.6^\circ$ ($p=0.39$) and `SEVEM` stays at $44^\circ\text{--}45^\circ$. Only $\ell=4,5$ shows a localized $4.2^\circ\text{--}5.9^\circ$ axis proximity ($p_{\rm LEE}=0.65\text{--}1.25\%$ over $\ell_{\max}\in[5,29]$). In the dipole frame, axisymmetric $m=0$ modes are completely normal ($R_{m=0}(27)=0.719, p=0.275$). Direct forward tests using exact blackbody frequency factors ($Q_{143}=1.480, b_{143}=1.960$; $Q_{217}=1.996, b_{217}=2.992$) rule out physical dipole mechanisms by $>2$ orders of magnitude: relativistic Lorentz boost ($\beta_{\rm CMB}=1.23357\times 10^{-3}$) yields $|\Delta R^{TT}(27)|=(2.3\text{--}2.7)\times 10^{-4}$ (MC RMS $2.27\times 10^{-3}$), the kinematic quadrupole yields $+3.8\times 10^{-4}$ (bolometric) to $+1.39\times 10^{-3}$ (`217 GHz`, wrong sign), and residual masked dipole leakage at Planck's $\le 1\,\mu\mathrm{K}$ dipole uncertainty is $|\Delta R|\le 5.8\times 10^{-5}$ raw PCL / $\le 8.7\times 10^{-5}$ MASTER-deconvolved, vanishing to $<2\times 10^{-16}$ after dipole removal and $\le 1.0\times 10^{-8}$ after QML $\ell=0,1$ marginalization.

---

## 1. Datasets, Provenance, and Exact Reproduction Command

All real data were fetched directly from NASA/IPAC IRSA (Planck PR3 & PR2 masks) and ESA PLA (Planck PR4 NPIPE SEVEM) and packaged into compact offline-reproducible files in `submission/PC-002772/data/` (`planck_lowl_bundle.npz`, 2.40 MB; `planck_theory_cl.txt`; `planck_tt_full.txt`; `metadata.json`):
- **Planck PR3 component-separated CMB maps** (IRSA `release_3/all-sky-maps/maps/component-maps/cmb/`, converted from $\mathrm{K}_{\rm CMB}$ to $\mu\mathrm{K}_{\rm CMB}$): `SMICA`, `SMICA-noSZ`, `Commander`, `NILC`, `SEVEM`, `SMICA HM1`, `SMICA HM2`, `SEVEM 70 GHz`.
- **Planck PR4 (NPIPE) CMB map** (ESA PLA `COM_CMB_IQU-sevem_2048_R4.00.fits`): `PR4 SEVEM`.
- **Masks**: Planck PR3 common temperature mask (`COM_Mask_CMB-common-Mask-Int_2048_R3.00.fits`), PR3 inpainting mask, and Planck PR2 Galactic-plane masks (`HFI_Mask_GalPlane-apo0_2048_R2.00.fits`: `GAL097`, `GAL090`, `GAL080`, `GAL070`, `GAL060`).
- **Fiducial theory & official low-$\ell$ spectrum** (IRSA `release_3/ancillary-data/cosmoparams/`): `COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt` and `COM_PowerSpect_CMB-TT-full_R3.01.txt`.

**Exact reproduction command** (deterministic seeds, ~15 min on 2 threads, reads exclusively from `submission/PC-002772/data/` and writes `submission/PC-002772/results_summary.json` with zero warnings):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
PYTHONUSERBASE=$PWD/.local python3 submission/PC-002772/run_analysis.py
```

---

## 2. Exact Analytical Derivations and Limiting-Case Verification

### 2.1 Parity Statistics and Large-Angle Correlation Statistic $S_{1/2}$
Under spatial inversion $\hat{n}\to -\hat{n}$, $Y_{\ell m}(-\hat{n})=(-1)^\ell Y_{\ell m}(\hat{n})$. Following Kim & Naselsky (2010), Planck 2018 VII (Eqs. 44–46), and Herold et al. (2025/2026), we analyze both the parity ratio and linear difference over $\ell\in[\ell_{\min},\ell_{\max}]$:
$$D_\pm(\ell_{\max}) = \frac{1}{N_\pm} \sum_{\substack{\ell_{\min}\le \ell\le \ell_{\max} \\ (-1)^\ell = \pm 1}} \frac{\ell(\ell+1)}{2\pi} \hat{C}_\ell, \qquad R^{TT}(\ell_{\max}) = \frac{D_+(\ell_{\max})}{D_-(\ell_{\max})}, \qquad D^{TT}(\ell_{\max}) = D_+(\ell_{\max}) - D_-(\ell_{\max}).$$
The large-angle correlation statistic is the quadratic form in $\hat{\mathbf{C}} = (\hat{C}_2, \dots, \hat{C}_L)^T$:
$$S_{1/2} = \int_{-1}^{1/2} [C(\theta)]^2\,d(\cos\theta) = \sum_{\ell,\ell'=2}^{L} \hat{C}_\ell M_{\ell\ell'} \hat{C}_{\ell'}, \qquad M_{\ell\ell'} = \frac{(2\ell+1)(2\ell'+1)}{16\pi^2} \mathcal{I}_{\ell\ell'}, \qquad \mathcal{I}_{\ell\ell'} = \int_{-1}^{1/2} P_\ell(x) P_{\ell'}(x)\,dx.$$

### 2.2 Exact Closed-Form Covariance $\mathrm{Cov}(\hat{C}_k, S_{1/2})$ and Fourth-Cumulant $\mathrm{Var}(S_{1/2})$
On a full isotropic Gaussian sky, $\hat{C}_\ell = C_\ell + \delta_\ell$ are independent with $(2\ell+1)\hat{C}_\ell/C_\ell \sim \chi^2_{2\ell+1}$, giving exact central moments $V_\ell = \mathbb{E}[\delta_\ell^2] = \frac{2}{2\ell+1}C_\ell^2$, $\kappa_{3,\ell} = \mathbb{E}[\delta_\ell^3] = \frac{8}{(2\ell+1)^2}C_\ell^3$, and $\kappa_{4,\ell} = \frac{48}{(2\ell+1)^3}C_\ell^4$ ($\mathbb{E}[\delta_\ell^4] = \kappa_{4,\ell} + 3 V_\ell^2$). Expanding $S_{1/2} = \mathbf{C}^T\mathbf{M}\mathbf{C} + \mathbf{g}^T\boldsymbol{\delta} + \boldsymbol{\delta}^T\mathbf{M}\boldsymbol{\delta}$ with $g_\ell = 2\sum_{\ell'} M_{\ell\ell'} C_{\ell'}$, independence of $\delta_\ell$ yields **exact closed-form identities** (no Gaussian approximation on $\hat{C}_\ell$):
$$\mathbb{E}[S_{1/2}] = \mathbf{C}^T\mathbf{M}\mathbf{C} + \sum_{\ell=2}^L M_{\ell\ell} V_\ell,$$
$$\mathrm{Cov}(\hat{C}_k, S_{1/2}) = V_k g_k + M_{kk} \kappa_{3,k} = \frac{4}{2k+1} C_k^2 \sum_{\ell'=2}^L M_{k\ell'} C_{\ell'} + \frac{8}{(2k+1)^2} M_{kk} C_k^3,$$
$$\mathrm{Var}(S_{1/2}) = \sum_\ell g_\ell^2 V_\ell + 2\sum_\ell g_\ell M_{\ell\ell}\kappa_{3,\ell} + \sum_\ell M_{\ell\ell}^2(\kappa_{4,\ell}+2V_\ell^2) + 2\sum_{\ell\ne \ell'} M_{\ell\ell'}^2 V_\ell V_{\ell'}.$$
Therefore, for any linear combination $D^{TT}(\ell_{\max}) = \sum_k w_k \hat{C}_k$ (where $w_k = +\frac{k(k+1)}{2\pi N_+}$ for even $k$ and $-\frac{k(k+1)}{2\pi N_-}$ for odd $k$), $\mathrm{Cov}(D^{TT}(\ell_{\max}), S_{1/2}) = \sum_k w_k \mathrm{Cov}(\hat{C}_k, S_{1/2})$ and $\mathrm{Corr}(D^{TT}(\ell_{\max}), S_{1/2})$ are **100% analytically exact**.

For Planck 2018 best-fit $\Lambda$CDM ($L=64$):
- $\mathbf{C}^T\mathbf{M}\mathbf{C} = 34{,}519.75\,\mu\mathrm{K}^4$, exact $\mathbb{E}[S_{1/2}] = 61{,}430.13\,\mu\mathrm{K}^4$ vs $2\times 10^6$ MC $61{,}416.71\,\mu\mathrm{K}^4$ (rel. diff $2.2\times 10^{-4}$); exact $\mathrm{Std}[S_{1/2}] = 81{,}392.85\,\mu\mathrm{K}^4$ vs MC $81{,}536.45\,\mu\mathrm{K}^4$ (rel. diff $1.8\times 10^{-3}$).
- Exact multipole covariances $\mathrm{Cov}(\mathcal{D}_\ell, S_{1/2})$ (in $\mu\mathrm{K}^6$): $\ell=2\text{ (even)}: +4.716\times 10^7$; $\ell=3\text{ (odd)}: +3.000\times 10^6$; $\ell=4\text{ (even)}: -8.871\times 10^5$; $\ell=5\text{ (odd)}: -4.355\times 10^5$; $\ell=6: +4.74\times 10^4$; $\ell=7: +1.855\times 10^5$. Because $w_3 < 0$ in $D^{TT}(27) = D_+ - D_-$, the exact $\ell=2$ covariance budget is:
  - $w_2 \mathrm{Cov}(\hat{C}_2, S_{1/2}) / \mathrm{Cov}(D^{TT}(27), S_{1/2}) = \mathbf{108.0\%}$ (while $\ell=3$ contributes $-6.9\%$);
  - $\mathrm{Cov}(\mathcal{D}_2, S_{1/2}) / [N_+ \mathrm{Cov}(D_+(27), S_{1/2})] = \mathbf{101.6\%}$ (since $\ell=4$ is slightly negative);
  - $|\mathrm{Cov}(\mathcal{D}_2, S_{1/2})| / (|\mathrm{Cov}(\mathcal{D}_2, S_{1/2})| + |\mathrm{Cov}(\mathcal{D}_3, S_{1/2})|) = \mathbf{94.0\%}$;
  - $|\mathrm{Cov}(\mathcal{D}_2, S_{1/2})| / \sum_{\ell=2}^{15} |\mathrm{Cov}(\mathcal{D}_\ell, S_{1/2})| = \mathbf{90.8\%}$.

### 2.3 Exact Angular Parity Decomposition of $S_{1/2}$
Splitting $[-1,1/2] = [-1,-1/2] \cup [-1/2,1/2]$ (angles $[120^\circ,180^\circ]$ and $[60^\circ,120^\circ]$) and decomposing $C(\theta) = C_+(\theta) + C_-(\theta)$ into even and odd multipoles gives $S_{1/2} = S_{1/2}^{++} + S_{1/2}^{--} + 2S_{1/2}^{+-}$. On $[-1/2,1/2]$, $P_{\rm even}(x)P_{\rm odd}(x)$ is an odd function of $x$, so **$S_{1/2}^{+-}([60^\circ,120^\circ]) \equiv 0$ identically**. On $[-1,-1/2]$, $P_{\rm even}(-1)=+1$ and $P_{\rm odd}(-1)=-1$ give $\mathcal{I}_{23} = -39/512 < 0$, making $2S_{1/2}^{+-}$ strongly negative:

| Spectrum & Angular Range | $S^{++}\ (\mu\mathrm{K}^4)$ | $S^{--}\ (\mu\mathrm{K}^4)$ | $2S^{+-}\ (\mu\mathrm{K}^4)$ | $S_{\rm tot}\ (\mu\mathrm{K}^4)$ |
|---|---:|---:|---:|---:|
| $\Lambda$CDM mean $[60^\circ, 180^\circ]$ | 52,969.9 | 17,806.6 | $-36{,}256.8$ | 34,519.7 |
| $\Lambda$CDM mean $[60^\circ, 120^\circ]$ | 18,885.1 | 4,125.4 | $0.0$ | 23,010.5 |
| $\Lambda$CDM mean $[120^\circ, 180^\circ]$ | 34,084.8 | 13,681.2 | $-36{,}256.8$ | 11,509.3 |
| Planck QML $[60^\circ, 180^\circ]$ | 6,507.8 | 21,049.3 | $-20{,}789.6$ | 6,767.5 |
| Planck QML $[60^\circ, 120^\circ]$ | 434.3 | 1,452.2 | $0.0$ | 1,886.5 |
| Planck QML $[120^\circ, 180^\circ]$ | 6,073.5 | 19,597.1 | $-20{,}789.6$ | 4,881.0 |

### 2.4 Exact Analytical Reduction of Zhao (2014)'s Directional Parity Estimators
Rotating the $z$-axis to $\hat{q}=(\theta_q,\phi_q)$, the spherical-harmonic addition theorem gives $a_{\ell 0}(\hat{q}) = \sqrt{\frac{4\pi}{2\ell+1}} T_\ell(\hat{q})$, while $\sum_m m^2 |a_{\ell m}(\hat{q})|^2 = \langle a_\ell | (\hat{q}\cdot\mathbf{L})^2 | a_\ell\rangle$. Hence Zhao (2014)'s rotationally variant power estimators simplify **identically** to:
$$D_\ell(\hat{q}) \equiv \frac{1}{2\ell}\sum_{m\ne 0} |a_{\ell m}(\hat{q})|^2 = \frac{2\ell+1}{2\ell} C_\ell - \frac{2\pi}{\ell(2\ell+1)} T_\ell(\hat{q})^2, \qquad \tilde{D}_\ell(\hat{q}) \equiv \frac{1}{2\ell+1}\sum_{m=-\ell}^{\ell} m^2 |a_{\ell m}(\hat{q})|^2 = \frac{1}{2\ell+1} \hat{q}^T \mathbf{L}^{(\ell)} \hat{q},$$
where $L^{(\ell)}_{ij} = \frac{1}{2}\mathrm{Re}\langle a_\ell | L_i L_j + L_j L_i | a_\ell\rangle$. Consequently, minimizing $g_4(\ell_{\max},\hat{q}) = \frac{\hat{q}^T \mathbf{A}_+ \hat{q}}{\hat{q}^T \mathbf{A}_- \hat{q}}$ over $\hat{q}\in S^2$ is an exact $3\times 3$ generalized eigenvalue problem $\mathbf{A}_+\hat{q} = \lambda_{\min}\mathbf{A}_-\hat{q}$.

### 2.5 Limiting-Case Verification Table
All limiting cases are asserted programmatically in `run_analysis.py`:

| Limiting Case Check | Analytical / Exact Benchmark | Measured Error |
|---|---|---|
| Legendre integral $\mathcal{I}_{22} = 177/640$ | $0.2765625$ | $3.33 \times 10^{-15}$ |
| Legendre integral $\mathcal{I}_{23} = -39/512$ | $-0.076171875$ | $4.32 \times 10^{-15}$ |
| Parity orthogonality $\max|\mathcal{I}_{\rm even,odd}([60^\circ,120^\circ])|$ | $0$ | $5.41 \times 10^{-18}$ |
| Full-sky QML Fisher diagonal vs $(2\ell+1)/(2C_\ell^2)$ ($\sigma_{\rm reg}=0.05\,\mu\mathrm{K}$) | Exact diagonal | $5.10 \times 10^{-7}$ (off-diag $6.37\times 10^{-17}$) |
| Cut-sky ridge-QML unbiasedness & exact sandwich std ($N_{\rm sim}=2\times 10^5$, common) | $0$ bias, $\mathrm{Cov}=\Sigma_{\rm exact}$ | $\max|\text{rel bias}|=0.0017$, $\max|\text{rel std}|=0.0048$ |
| QML aliasing suppression at $\mathrm{FWHM}=360',\ \ell_{\rm cov}=63$ | $\mathrm{Var}(\ell=64\text{--}96)\approx 0$ | $0.0301\,\mu\mathrm{K}^2$ ($262\times$ below $300'/\ell=47$); $|\Delta R_{27}^{\rm untrunc}|\le 5\times 10^{-4}$ |
| Padded $N_{\rm side}=64$ MASTER ($\ell_{\rm inv}=80$) edge unbiasedness ($\ell=10\text{--}60$) | $0$ bias | $\ell=60: +0.0061$, $\max|\ell=10\text{--}60|=0.0152$ |
| Zhao identities $D_\ell(\hat{q})$ & $\tilde{D}_\ell(\hat{q})$ vs `healpy.Rotator` | Exact identity | $1.89\times 10^{-15}$ / $1.45\times 10^{-15}$ |
| Zero Lorentz boost ($\beta=0$) shift $\Delta R^{TT}(27)$ | $0$ | $1.11\times 10^{-16}$ (MC RMS $4.50\times 10^{-16}$) |

---

## 3. Look-Elsewhere Corrected Significance Across $\ell_{\max}$ and Galactic Masks

### 3.1 Zero-Aliasing Ridge-Only Cut-Sky QML Across Six Masks and Nine Maps ($N_{\rm sim}=200{,}000$)
We implement exact pixel-space ridge-regularized QML at $N_{\rm side}=16$ ($\ell_{\max}=30$, full signal covariance through $\ell_{\rm cov}=63$, Gaussian beam $\mathrm{FWHM}=360'$ with point-sampled `pixwin=False` matching `Y_full @ a` identically). At $\mathrm{FWHM}=360'$, the residual band-limited signal variance above $\ell_{\rm cov}=63$ ($\ell=64\text{--}96$) is only $0.0301\,\mu\mathrm{K}^2$ (a $262\times$ reduction relative to $\mathrm{FWHM}=300',\ \ell_{\rm cov}=47$); real maps and simulations are both truncated identically at $\ell_{\rm cov}=63$, and checking untruncated ($\ell\le 96$) real maps shifts $R^{TT}(27)$ by only $|\Delta R|\le 5\times 10^{-4}$ (`SMICA`: $0.7752$ vs $0.7756$). The covariance matrix $C_{\rm reg} = C_{\rm sig}(\ell=2\text{--}63) + 10^6 P_{0,1} + \sigma_{\rm reg}^2 I$ ($\sigma_{\rm reg}=2\,\mu\mathrm{K}$) is used purely as an inverse-covariance weighting ridge with **zero synthetic regularization noise added to real maps or simulations**, exact high-$\ell$ bias subtraction $b_{{\rm hi},\ell} = \frac{1}{2}\mathrm{Tr}[E_\ell C_{\rm sig}(\ell=31\text{--}63)]$, and exact sandwich covariance $\Sigma_{\rm exact} = F^{-1} \mathrm{Cov}(\hat{y}) F^{-1}$ (where $\mathrm{Cov}(\hat{y})_{\ell\ell'}=\frac{1}{2}\mathrm{Tr}[E_\ell C_{\rm true} E_{\ell'} C_{\rm true}]$). Using **one shared correlated ensemble** of $N_{\rm sim}=200{,}000$ realizations across all six masks (`fullsky`, `gal090`, `gal080`, `common`, `gal070`, `gal060`) captures exact cross-mask and cross-$\ell_{\max}$ correlations for 2D joint look-elsewhere correction:

| Map (Ridge-QML, $N_{\rm sim}=200{,}000$) | Common $R^{TT}(27)$ | Common $p_{27}$ | Common 1D $p_{\rm LEE}[3,30]$ | `GAL070` $R^{TT}(22)$ ($p_{\rm loc}$) | `GAL070` 1D $p_{\rm LEE}$ | **2D Joint $p_{\rm LEE}$ (5 cut masks $\times\ [3,30]$)** | Common $\ell_{\min}=3$ $p_{\rm LEE}[4,30]$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| PR3 SMICA | 0.7752 | 0.0300 | **0.0772** | 0.6627 (0.0062) | 0.0335 | **0.0638** | 0.1709 |
| PR3 SMICA-noSZ | 0.7817 | 0.0344 | **0.0888** | 0.6729 (0.0080) | 0.0415 | **0.0715** | 0.1891 |
| PR3 Commander | 0.7726 | 0.0284 | **0.0771** | 0.6661 (0.0068) | 0.0363 | **0.0684** | 0.1697 |
| PR3 NILC | 0.7761 | 0.0307 | **0.0790** | 0.6626 (0.0062) | 0.0333 | **0.0635** | 0.1754 |
| PR3 SEVEM | 0.7817 | 0.0344 | **0.0877** | 0.6638 (0.0064) | 0.0343 | **0.0651** | 0.1915 |
| PR3 SEVEM 70 GHz | 0.7850 | 0.0368 | **0.0914** | 0.6686 (0.0072) | 0.0382 | **0.0716** | 0.1748 |
| **PR4 NPIPE SEVEM** | **0.7816** | **0.0343** | **0.0880** | **0.6645 (0.0065)** | **0.0350** | **0.0663** | **0.1888** |
| PR3 SMICA HM1$\times$HM2 | 0.7755 | 0.0303 | **0.0773** | 0.6628 (0.0062) | 0.0337 | **0.0640** | 0.1712 |

Mask progression for `PR3 SMICA` / `PR4 SEVEM` in zero-aliasing ridge-QML (`1D p_LEE[3,30]`):
- `fullsky` ($f_{\rm sky}=1.0000$): $R^{TT}(27)=0.7973$ ($p_{\rm LEE}=0.0670$) / `PR4 SEVEM` $0.8728$ ($p_{\rm LEE}=0.0880$, foreground-elevated)
- `GAL090` ($f_{\rm sky}=0.8825$): $R^{TT}(27)=0.7502$ ($p_{\rm LEE}=0.0367$) / `PR4 SEVEM` $0.7738$ ($p_{\rm LEE}=0.0585$)
- `GAL080` ($f_{\rm sky}=0.7754$): $R^{TT}(27)=0.7584$ ($p_{\rm LEE}=0.0455$) / `PR4 SEVEM` $0.7691$ ($p_{\rm LEE}=0.0558$)
- `common` ($f_{\rm sky}=0.7158$): $R^{TT}(27)=0.7752$ ($p_{\rm LEE}=0.0772$) / `PR4 SEVEM` $0.7816$ ($p_{\rm LEE}=0.0880$)
- `GAL070` ($f_{\rm sky}=0.6758$): $R^{TT}(27)=0.7148$ ($p_{\rm LEE}=0.0335$) / `PR4 SEVEM` $0.7179$ ($p_{\rm LEE}=0.0350$)
- `GAL060` ($f_{\rm sky}=0.5736$): $R^{TT}(27)=0.7226$ ($p_{\rm LEE}=0.0508$) / `PR4 SEVEM` $0.7281$ ($p_{\rm LEE}=0.0562$)

*Beam-smearing diagnostic on `GAL090` vs `common`:* Because full-sky smoothing at $\mathrm{FWHM}=360'$ ($6^\circ$) precedes applying the mask, residual Galactic-plane differences can leak across narrow mask edges. Direct measurement of `Commander - SMICA` on unmasked pixels confirms this effect is significant on `GAL090` (`RMS = 3.50 uK`, `max = 62.59 uK`), whereas on the `common` mask (`f_sky=0.7158`) it drops to `RMS = 1.74 uK`, `max = 5.29 uK`, confirming the `common` mask as our clean primary benchmark.

### 3.2 Padded $N_{\rm side}=64$ Cut-Sky MASTER/PCL ($N_{\rm sim}=20{,}000$, $\ell_{\max}\le 60$) & Official Planck Low-$\ell$ QML ($N_{\rm sim}=2\times 10^6$)
- **Padded cut-sky MASTER/PCL** on the common mask at $N_{\rm side}=64$ ($f_{\rm sky}=0.7515$), inverting the exact Hivon et al. (2002) Wigner-$3j$ mode-coupling matrix up to padded $\ell_{\rm inv}=80$ ($\ell_{\rm mask}=160 < 3N_{\rm side}-1=191$, zero aliasing warnings) and slicing $\ell\in[2,60]$: edge bias at $\ell=60$ is reduced to $+0.0061$ ($\max|\text{rel bias}|_{\ell=10\text{--}60} = 0.0152$), leaving only minor cut-sky monopole/dipole projection bias at $\ell=2$ ($-0.0360$) and $\ell=3$ ($-0.0653$) matched identically between real maps and simulations. Across all seven PR3/PR4 component-separated maps (`SMICA`, `SMICA-noSZ`, `Commander`, `NILC`, `SEVEM`, `SEVEM-70GHz`, `PR4 SEVEM`), results agree tightly: $R^{TT}(27)\in[0.8038, 0.8088]$ ($p_{27}\in[6.02\%, 6.59\%]$), **$p_{\rm LEE}[3,30]\in[10.66\%, 11.42\%]$**, **$p_{\rm LEE}[3,60]\in[12.96\%, 13.93\%]$**, and cut-sky $S_{1/2}\in[1219, 1415]\,\mu\mathrm{K}^4$ ($p\in[0.14\%, 0.26\%]$; `PR3 SMICA`: $1245.2\,\mu\mathrm{K}^4, p=0.16\%$; `PR4 SEVEM`: $1245.8\,\mu\mathrm{K}^4, p=0.16\%$).
- **Official Planck 2018 low-$\ell$ QML/Blackwell-Rao $C_\ell$** (`COM_PowerSpect_CMB-TT-full_R3.01.txt`, Commander on its 86% likelihood mask, evaluated against $2\times 10^6$ full-sky $\Lambda$CDM draws as an upper-bound reference ignoring cut-sky cosmic variance inflation): $R^{TT}(22)=0.6820$ ($p_{\rm loc}=0.444\%$), $R^{TT}(27)=0.7292$ ($p_{\rm loc}=0.579\%$), giving **$p_{\rm LEE}[3,30]=2.244\%$ ($N_{\rm eff}=5.06$)** and **$p_{\rm LEE}[3,60]=2.830\%$ ($N_{\rm eff}=6.38$)**. Removing $\ell=2$ ($\ell_{\min}=3$) raises $R^{TT}(27)$ to $0.7694$ ($p_{27}=1.74\%$, $p_{\rm LEE}[4,30]=6.02\%$). Note that $N_{\rm eff} \approx 5.1\text{--}6.4$ is $9\times$ smaller than naive Bonferroni ($58$) because $R^{TT}(\ell_{\max})$ is a strongly autocorrelated cumulative ratio process.

---

## 4. Covariance and Nonlinear Lower-Tail Sign Flip with $S_{1/2}$

### 4.1 Exact Analytical vs MC Correlation Table ($N_{\rm sim}=2\times 10^6$)
| $\ell_{\min}$ | $\ell_{\max}$ | $\mathrm{Corr}(D^{TT}, S_{1/2})$ Exact | $\mathrm{Corr}(D^{TT}, S_{1/2})$ MC | $\mathrm{Corr}(R^{TT}, S_{1/2})$ Delta | $\mathrm{Corr}(R^{TT}, S_{1/2})$ MC | Spearman $\rho(R^{TT}, S_{1/2})$ | $\tau(0.05)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 7 | $+0.48740$ | $+0.48784$ | $+0.47814$ | $+0.47952$ | $+0.41086$ | 0.925 |
| 2 | 17 | $+0.40374$ | $+0.40338$ | $+0.40128$ | $+0.40687$ | $+0.33792$ | 1.020 |
| 2 | 24 | $+0.35879$ | $+0.35835$ | $+0.35635$ | $+0.36110$ | $+0.29346$ | 0.936 |
| **2** | **27** | **$+0.36558$** | **$+0.36498$** | **$+0.36537$** | **$+0.36909$** | **$+0.30488$** | **1.043** |
| 2 | 45 | $+0.31945$ | $+0.31891$ | $+0.32055$ | $+0.32230$ | $+0.26411$ | 1.078 |
| 2 | 60 | $+0.28413$ | $+0.28364$ | $+0.28314$ | $+0.28416$ | $+0.23065$ | 1.093 |
| 3 | 7 | $-0.04570$ | $-0.04545$ | $-0.04557$ | $-0.02773$ | $-0.10837$ | **0.092** |
| **3** | **27** | **$-0.03196$** | **$-0.03261$** | **$-0.03187$** | **$-0.02904$** | **$-0.08026$** | **0.315** |
| 3 | 60 | $-0.02473$ | $-0.02527$ | $-0.02479$ | $-0.02426$ | $-0.06589$ | **0.480** |

### 4.2 Bulk-Positive to Lower-Tail Anti-Correlation Transition (Reconciling Kim & Naselsky 2011 vs Jones et al. 2023/2026)
Defining the lower-tail dependence ratio $\tau(p) = P(R^{TT}(27) \le q_p,\ S_{1/2} \le q_p) / p^2$ and asymmetric ratio $\tau_{\rm asym}(p_S) = P(R^{TT}(27) \le q_{0.03},\ S_{1/2} \le q_{p_S}) / (0.03\,p_S)$:

| Tail Quantile $p$ | Full-Sky $\ell_{\min}=2$ $\tau(p)$ | Full-Sky $\tau_{\rm asym}(p_R=0.03, p)$ | Full-Sky $\ell_{\min}=3$ $\tau(p)$ | Cut-Sky QML ($\ell_{\min}=2$) $\tau(p)$ | Cut-Sky QML ($\ell_{\min}=3$) $\tau(p)$ |
|---:|---:|---:|---:|---:|---:|
| 0.20 | $1.288 \pm 0.004$ | $1.087 \pm 0.010$ | $0.688 \pm 0.003$ | 1.270 | 0.712 |
| 0.10 | $1.216 \pm 0.008$ | $1.006 \pm 0.013$ | $0.486 \pm 0.005$ | 1.236 | 0.524 |
| 0.05 | $1.043 \pm 0.014$ | $0.928 \pm 0.018$ | $0.315 \pm 0.008$ | 1.082 | 0.388 |
| 0.02 | $0.751 \pm 0.031$ | $0.868 \pm 0.027$ | $0.160 \pm 0.014$ | 0.788 | 0.238 |
| 0.01 | $0.500 \pm 0.050$ | $0.763 \pm 0.036$ | $0.090 \pm 0.021$ | 0.550 | 0.050 |
| 0.005 | $0.360 \pm 0.085$ | $0.680 \pm 0.048$ | $0.060 \pm 0.035$ | 0.600 | 0.200 |
| 0.001 | — | **$0.550 \pm 0.096$** | — | — | — |

On the cut-sky common mask, the exact sandwich linear-covariance prediction gives $\mathrm{Corr}_{\rm sandwich}(R^{TT}(27), S_{1/2}) = +0.3312$ vs ridge-QML MC $+0.3466$ (Spearman $+0.2817$; $\ell_{\min}=3$ flips to $-0.0271$ Pearson / $-0.0777$ Spearman), and padded MASTER MC gives $+0.3129$ (Spearman $+0.2714$, $\tau(0.05)=0.820, \tau(0.02)=0.500$). This proves from first principles why Kim & Naselsky (2011) saw a positive relation (shared sensitivity to low $C_2$ in the bulk) while Jones et al. (2023/2026) found tail anti-correlation ($\times 0.4\text{--}0.8$): once $C_2\ge 0$ saturates near zero in the low-$S_{1/2}$ tail, low $R^{TT}$ demands elevated odd multipoles ($C_3, C_5, \dots$) that spoil the $2S_{1/2}^{+-}<0$ cancellation on $[120^\circ, 180^\circ]$.

---

## 5. Foregrounds, PR4/NPIPE, and Instrumental Noise Audit

1. **Cross-method and PR3 vs PR4 consistency:** On the common mask, all PR3 methods (`SMICA`, `SMICA-noSZ`, `Commander`, `NILC`, `SEVEM`, `SEVEM-70GHz`) and `PR4 NPIPE SEVEM` agree within $\Delta R^{TT}(27) = \pm 0.006$ in zero-aliasing ridge-QML ($0.7726\text{--}0.7850$) and $\pm 0.0025$ in padded MASTER ($0.8038\text{--}0.8088$). `PR3 SEVEM` ($0.7817$) and `PR4 NPIPE SEVEM` ($0.7816$) agree to $1\times 10^{-4}$ in QML ($0.8059$ vs $0.8062$ in MASTER).
2. **Instrumental noise:** Half-mission difference `(HM1-HM2)/2` on `PR3 SMICA` yields $\max \mathcal{D}_\ell^{\rm noise}(2\le\ell\le 30) = 0.340\,\mu\mathrm{K}^2$ and mean $N/S = 1.40\times 10^{-4}$. Apples-to-apples noiseless ridge-QML gives `full = 0.77516`, `HM1 = 0.77709`, `HM2 = 0.77405`, and `HM1×HM2` cross-QML $= 0.77551$ ($\Delta R_{\rm full - cross} = -3.5\times 10^{-4}$).
3. **Galactic foreground parity sign:** On the unmasked full sky, un-inpainted `Commander` ($0.8167$), `PR3 SEVEM` ($0.8672$), `SEVEM-70GHz` ($0.9042$), and `PR4 SEVEM` ($0.8728$) sit systematically *above* inpainted `SMICA`/`NILC` ($0.7865\text{--}0.7973$), and drop sharply once `GAL090`/`GAL080` masks the Galactic plane (`PR4 SEVEM`: $0.8728 \to 0.7738 \to 0.7691$). This directly confirms on PR3 & PR4 that residual Galactic foregrounds carry predominantly *even* parity and oppose—rather than produce—the odd-parity preference.

---

## 6. Directional Parity Estimators and Kinematic/Dipole Contamination

### 6.1 Directional Parity Axis Alignment, $\ell=2,3$ Ablation, and Bimodality of $g_2(27)$
Evaluating Zhao (2014)'s $g_1, g_2, g_4$ via our exact identities on `PR3 SMICA`, `SMICA-noSZ`, `Commander`, `NILC`, `SEVEM`, and `PR4 SEVEM` (with $N_{\rm sim}=2{,}000$ isotropic skies for look-elsewhere over $\ell_{\max}\in\{5,7,9,11,15,19,21,23,27,29\}$):

| Map | $\theta(Q_2,\hat{d})$ | $\theta(Q_3,\hat{d})$ | Dipole-frame $R_{m=0}(27)$ | $\ell_{\min}=2$: $g_1(5)$ | $\ell_{\min}=2$: $g_1(27)$ | $\ell_{\min}=2$: $g_2(27)$ | $\ell_{\min}=2$: $g_4(27)$ | **$\ell_{\min}=4$: $g_2(27)$** | **$\ell_{\min}=4$: $g_4(27)$** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PR3 SMICA | $16.0^\circ$ | $20.6^\circ$ | 0.719 ($p=0.275$) | $4.2^\circ$ | $14.6^\circ$ | $8.7^\circ$ | $73.4^\circ$ | **$52.6^\circ$** | **$73.6^\circ$** |
| PR3 SMICA-noSZ | $15.2^\circ$ | $22.2^\circ$ | 0.775 | $4.8^\circ$ | $54.5^\circ$ | $8.7^\circ$ | $71.8^\circ$ | **$53.5^\circ$** | **$72.1^\circ$** |
| PR3 Commander | $16.7^\circ$ | $20.5^\circ$ | 0.760 | $4.2^\circ$ | $60.6^\circ$ | $60.1^\circ$ | $71.1^\circ$ | **$51.7^\circ$** | **$71.4^\circ$** |
| PR3 NILC | $17.0^\circ$ | $20.8^\circ$ | 0.718 | $4.2^\circ$ | $14.6^\circ$ | $8.3^\circ$ | $75.6^\circ$ | $8.3^\circ$* | **$75.8^\circ$** |
| PR3 SEVEM | $33.9^\circ$ | $20.6^\circ$ | 0.593 | $5.9^\circ$ | $43.9^\circ$ | $44.7^\circ$ | $60.5^\circ$ | **$44.7^\circ$** | **$60.7^\circ$** |
| PR4 SEVEM | $31.1^\circ$ | $20.6^\circ$ | 0.569 | $5.9^\circ$ | $43.2^\circ$ | $43.9^\circ$ | $59.2^\circ$ | **$43.9^\circ$** | **$59.4^\circ$** |

*\*Bimodality of $g_2(27)$ at $\ell_{\min}=4$:* Measuring both local minima of $g_2(27,\hat{q})$ ($\theta<25^\circ$ near the dipole vs $\theta\ge 25^\circ$ far from it) reveals a shallow bimodal landscape on the four inpainted/central maps: `PR3 SMICA` (`far 52.6°: 0.7036` vs `near 8.3°: 0.7056`, $\Delta g_2=-0.0020$), `SMICA-noSZ` (`53.5°: 0.7094` vs `8.7°: 0.7146`, $\Delta=-0.0052$), `Commander` (`51.7°: 0.7353` vs `12.4°: 0.7451`, $\Delta=-0.0098$), and `NILC` (`8.3°: 0.6951` vs `52.6°: 0.6987`, $\Delta=+0.0036$), whereas `PR3/PR4 SEVEM` strongly prefer the non-dipole minimum at $44^\circ\text{--}45^\circ$ ($\Delta=-0.060$ / $-0.088$). Thus `NILC`'s $8.3^\circ$ global minimum reflects a $0.5\%$ tie-breaker between two nearly equal basins rather than a distinct dipole-locked minimum.

Key directional conclusions: (i) At $\ell_{\max}=27$, $g_4$ is nearly orthogonal ($59^\circ\text{--}76^\circ$) to the dipole across all maps; (ii) $g_1(27)/g_2(27)$ alignment on `SMICA` ($14.6^\circ/8.7^\circ$) fails on un-inpainted `Commander` ($60.6^\circ/60.1^\circ$) and `SEVEM` ($43^\circ\text{--}45^\circ$), and on `SMICA` $g_1(27)$ jumps to $54.5^\circ$ ($p=0.42$) while $g_2(27)$ shifts to the $52.6^\circ$ basin ($p=0.39$) upon removing $\ell=2,3$; (iii) the only cross-map dipole proximity occurs at $\ell_{\max}=5$ ($4.2^\circ\text{--}5.9^\circ$, persisting at $\ell_{\min}=4$ from $\ell=4,5$), with look-elsewhere corrected $p_{\rm LEE}=0.65\text{--}1.25\%$ over $\ell_{\max}\in[5,29]$; (iv) in the dipole-aligned frame on `SMICA`, axisymmetric $m=0$ modes are completely normal ($R_{m=0}(27)=0.719, p=0.275$), while $m\ne 0$ modes carry the odd preference ($R_{m\ne 0}(27)=0.770, p=0.0195$).

### 6.2 Forward Tests of Relativistic Boost, Kinematic Quadrupole, and Masked Dipole Leakage
Using exact blackbody frequency factors $x=h\nu/(k_B T_0)$ ($T_0=2.72548\,\mathrm{K}$), $Q_\nu = \frac{x}{2}\coth(x/2)$ (kinematic quadrupole) and $b_\nu = 2Q_\nu - 1$ (Lorentz modulation; Planck 2013 XXVII): `143 GHz` has $x=2.5181,\ Q_{143}=1.480,\ b_{143}=1.960$; `217 GHz` has $x=3.8211,\ Q_{217}=1.996,\ b_{217}=2.992$:

| Physical / Systematic Mechanism | Amplitude / Scaling | Real SMICA $\Delta R^{TT}(27)$ | MC RMS / Bound | vs Observed Deficit ($\approx -0.22$) |
|---|---|---:|---:|---|
| Relativistic Lorentz boost ($\beta_{\rm CMB}=1.23357\times 10^{-3}$, bolometric $b=1$) | $\mathcal{O}(\beta)$ aberration + modulation | $+2.71\times 10^{-4}$ | $2.27\times 10^{-3}$ (mean $+3.2\times 10^{-4}$) | $>100\times$ too small |
| Lorentz boost (`143 GHz` $b=1.960$ / `217 GHz` $b=2.992$) | Exact HFI frequency modulation | $+2.50\times 10^{-4}$ / $+2.27\times 10^{-4}$ | $2.27\times 10^{-3}$ / $2.27\times 10^{-3}$ | $>100\times$ too small |
| Lorentz boost scaling check ($10\times,\ 50\times\beta_{\rm CMB}$, bolometric) | Linear $\mathcal{O}(\beta)$ RMS | $+5.05\times 10^{-3},\ +3.43\times 10^{-2}$ | $2.31\times 10^{-2},\ 8.88\times 10^{-2}$ | Confirms $\mathcal{O}(\beta)$ scaling |
| Kinematic quadrupole (bolometric $Q=1$) | $\mathcal{D}_2^{\rm kin}=3.67\,\mu\mathrm{K}^2$ | $+3.80\times 10^{-4}$ | — | Wrong sign & $>500\times$ too small |
| Kinematic quadrupole (`143 GHz`, $Q_{143}=+1.480 / -1.480$) | $\mathcal{D}_2^{\rm kin}=8.04\,\mu\mathrm{K}^2$ | $+7.88\times 10^{-4}$ / $+6.07\times 10^{-4}$ | — | Wrong sign & $>280\times$ too small |
| Kinematic quadrupole (`217 GHz`, $Q_{217}=+1.996 / -1.996$) | $\mathcal{D}_2^{\rm kin}=14.62\,\mu\mathrm{K}^2$ | $+1.39\times 10^{-3}$ / $+1.15\times 10^{-3}$ | — | Wrong sign & $>150\times$ too small |
| Masked dipole leakage ($A_{\rm dip}=0.5 / 1.0\,\mu\mathrm{K}$, raw PCL) | Planck error $\lesssim 0.5\,\mu\mathrm{K}$ | $-2.60\times 10^{-5}$ / $-5.84\times 10^{-5}$ | — | $>3500\times$ too small |
| Masked dipole leakage ($A_{\rm dip}=0.5 / 1.0\,\mu\mathrm{K}$, MASTER $M^{-1}$) | Padded MASTER deconvolved | $-4.03\times 10^{-5}$ / $-8.68\times 10^{-5}$ | — | $>2400\times$ too small |
| Masked dipole leakage ($A_{\rm dip}=100\,\mu\mathrm{K}$, raw PCL / MASTER) | $200\times$ Planck error | $-0.1091$ / $-0.1060$ | — | Eliminated to $<2\times 10^{-16}$ by dipole removal |
| Masked dipole leakage ($A_{\rm dip}=1 / 100\,\mu\mathrm{K}$, QML $\ell=0,1$ marg.) | Exact QML marginalization | $-1.00\times 10^{-8}$ / $-1.00\times 10^{-6}$ | — | Completely eliminated |

---

## 7. Convergence Tables (Operating Point + One Step Beyond)

### 7.1 Full-Sky MC Convergence (Operating Point $N_{\rm sim}=10^6$, Verified at $2\times 10^6$)
| $N_{\rm sim}$ | $\mathbb{E}[S_{1/2}]$ ($\mu\mathrm{K}^4$) | $\mathrm{Std}[S_{1/2}]$ ($\mu\mathrm{K}^4$) | $\mathrm{Corr}(R^{TT}(27), S_{1/2})$ | Planck QML $p_{27}$ | $p_{\rm LEE}[3,30]$ | $p_{\rm LEE}[3,60]$ |
|---:|---:|---:|---:|---:|---:|---:|
| 10,000 | 61,179 | 83,267 | $+0.34971$ | 0.00440 | 0.02140 | 0.02720 |
| 100,000 | 61,093 | 81,135 | $+0.36670$ | 0.00574 | 0.02191 | 0.02768 |
| 500,000 | 61,411 | 81,475 | $+0.36880$ | 0.00583 | 0.02225 | 0.02809 |
| **1,000,000 (Op)** | **61,426** | **81,507** | **$+0.36956$** | **0.00581** | **0.02251** | **0.02832** |
| **2,000,000 (+1)** | **61,417** | **81,536** | **$+0.36909$** | **0.00579** | **0.02244** | **0.02830** |
| Exact Analytical | 61,430.1 | 81,392.9 | $+0.36537$ (delta) | — | — | — |

### 7.2 Cut-Sky Ridge-QML MC Convergence (PR3 SMICA, Common Mask; Operating Point $10^5$, Verified at $2\times 10^5$)
| $N_{\rm sim}$ | $p_{27}$ | $p_{\rm loc, min}[3,30]$ | 1D $p_{\rm LEE}[3,30]$ | $\mathrm{Corr}(R^{TT}(27), S_{1/2})$ |
|---:|---:|---:|---:|---:|
| 5,000 | 0.03120 | 0.01740 | 0.08140 | $+0.34543$ |
| 20,000 | 0.03000 | 0.01735 | 0.07675 | $+0.35749$ |
| 50,000 | 0.02992 | 0.01788 | 0.07778 | $+0.34595$ |
| **100,000 (Op)** | **0.03048** | **0.01788** | **0.07812** | **$+0.34984$** |
| **200,000 (+1)** | **0.03003** | **0.01754** | **0.07721** | **$+0.34659$** |

### 7.3 Padded $N_{\rm side}=64$ MASTER MC Convergence (PR3 SMICA, Common Mask; Operating Point $10^4$, Verified at $2\times 10^4$)
| $N_{\rm sim}$ | $p_{27}$ | $p_{\rm LEE}[3,30]$ | $p_{\rm LEE}[3,60]$ | $\mathrm{Corr}(R^{TT}(27), S_{1/2})$ |
|---:|---:|---:|---:|---:|
| 2,000 | 0.07100 | 0.10900 | 0.12750 | $+0.32377$ |
| 5,000 | 0.06780 | 0.11780 | 0.13940 | $+0.31593$ |
| **10,000 (Op)** | **0.06310** | **0.11250** | **0.13620** | **$+0.32146$** |
| **20,000 (+1)** | **0.06210** | **0.10860** | **0.13245** | **$+0.31287$** |

### 7.4 QML Parameter Stability & MASTER Resolution Convergence (PR3 SMICA, Common Mask)
- **Zero-aliasing ridge-QML smoothing / ridge stability** (all truncated at $\ell_{\rm cov}=63$):
  - $\mathrm{FWHM}=300',\ \sigma_{\rm reg}=2\,\mu\mathrm{K}$: $R_{22}=0.7251,\ R_{24}=0.7625,\ R_{27}=0.7814,\ R_{30}=0.8557$
  - $\mathrm{FWHM}=360',\ \sigma_{\rm reg}=1 / 2 / 5\,\mu\mathrm{K}$: $R_{27} = 0.7774 / 0.7752 / 0.7690$
  - $\mathrm{FWHM}=420',\ \sigma_{\rm reg}=2\,\mu\mathrm{K}$: $R_{22}=0.7116,\ R_{24}=0.7463,\ R_{27}=0.7659,\ R_{30}=0.8426$
- **MASTER/PCL resolution convergence** ($N_{\rm side}=32 \to 64$, common mask):
  - $N_{\rm side}=32$ ($f_{\rm sky}=0.7374,\ \ell_{\rm inv}=60$): $R_{22}=0.7341,\ R_{24}=0.7632,\ R_{27}=0.8036,\ R_{30}=0.8641,\ R_{60}=1.0072$
  - $N_{\rm side}=64$ ($f_{\rm sky}=0.7515,\ \ell_{\rm inv}=80$): $R_{22}=0.7286,\ R_{24}=0.7663,\ R_{27}=0.8056,\ R_{30}=0.8653,\ R_{60}=1.0100$

---

## 8. Scope, Caveats, and What Remains Open

- **Scope:** Our conclusions apply strictly to large-scale CMB **temperature ($TT$)** anisotropies ($\ell \le 30$ in zero-aliasing ridge-QML, $\ell \le 60$ in padded MASTER and full-sky) across Planck PR3 (`SMICA`, `SMICA-noSZ`, `Commander`, `NILC`, `SEVEM`, `SEVEM-70GHz`) and PR4 (`NPIPE SEVEM`) maps compared against isotropic Gaussian Planck 2018 best-fit flat $\Lambda$CDM.
- **Caveats / Weakest step:** Our cut-sky ensembles model pure isotropic Gaussian $\Lambda$CDM CMB signal (with ridge-only inverse-covariance regularization and zero synthetic noise) rather than full end-to-end FFP10/NPIPE time-ordered noise+foreground Monte Carlo realizations. However, the half-mission noise check directly bounds true low-$\ell$ noise at $N/S=1.40\times 10^{-4}$ ($\Delta R^{TT}_{\rm full-cross}=-3.5\times 10^{-4}$) and cross-method PR3/PR4 spread is $\pm 0.006$ in QML ($\pm 0.0025$ in MASTER), demonstrating that cosmic variance dominates completely at $\ell\le 30$. In QML, full-sky $360'$ smoothing prior to masking leaves localized Galactic-plane leakage on `GAL090` (`Commander-SMICA` max $62.6\,\mu\mathrm{K}$, vs $5.29\,\mu\mathrm{K}$ on the `common` mask); our primary conclusions therefore rest on the `common` mask and stricter cuts. Finally, directional parity axes are evaluated from full-sky spherical harmonics (inpainted for `SMICA`/`NILC`, raw for `Commander`/`SEVEM`) rather than cut-sky reconstructed $a_{\ell m}$.
- **What remains open:** Because temperature alone is cosmic-variance-limited ($p_{\rm LEE} \approx 2.2\text{--}11\%$), temperature data cannot distinguish a mild ($\sim 1.4\text{--}2.0\sigma$) $\Lambda$CDM statistical fluke from a subtle primordial parity-breaking mechanism of comparable amplitude. Definitive discrimination requires cosmic-variance-limited large-scale CMB $E$-mode polarization ($EE$ and $TE$) measurements from future missions (e.g., LiteBIRD; Banday et al. 2025/2026, arXiv:2508.16451) and testing whether the mild $\ell=4,5$ dipole-axis proximity ($p_{\rm LEE}\approx 0.7\text{--}1.3\%$) has a polarization counterpart.
