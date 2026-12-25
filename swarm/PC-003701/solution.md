# PC-003701: Existence and Threshold Position of the Isoscalar Scalar Bottom–Charm Tetraquark ($T_{bc}$, $I(J^P)=0(0^+)$)

**Verdict:** `partial`

**Executive summary.** The first-principles isospin-symmetric QCD pole position of $S$-wave $B\bar{D}$ ($I(J^P)=0(0^+)$) scattering at the physical pion mass—with controlled continuum, infinite-volume, and chiral extrapolations—remains unresolved: settling it requires new multi-spacing, lighter-pion lattice QCD ensembles analyzed with a common symmetric operator basis, which cannot be generated on 1 CPU core. Within that boundary, we present a reproducible, independently cross-checked quantitative reanalysis that (i) reconciles the three conflicting lattice-based frameworks (`arXiv:2312.02925`, `arXiv:2404.08109`, and `arXiv:2501.16188`, plus 2026 EFT reanalyses `arXiv:2602.02176` and `arXiv:2610.38750`) using direct vector-PDF data extraction, Ewald-sum $Z_{00}$ verification, conformal left-hand-cut (LHC) fitting, relativistic $2\pi$ LHC placement, and a model-independent physical-residue bound; (ii) recalibrates the coupled-channel Born–Oppenheimer (BO) model of `arXiv:2501.16188` to two heavy-quark anchors ($T_{bb}$ and $T_{cc}$) across Gaussian and Yukawa shapes, reduced-mass prescriptions, and spin-triplet parameters; and (iii) evaluates physical $\bar{B}^0 D^0$–$B^- D^+$ isospin breaking ($\Delta_{\rm IB}=4.51\text{ MeV}$) using both an analytic two-channel effective-range $T$-matrix and an independent finite-range coupled-channel Schrödinger solver.

Three principal quantitative conclusions follow from our evidence:
1. **Tension against a $-39\text{ MeV}$ physical bound state.** In `arXiv:2404.08109`, the physical-point pole at $-39\text{ MeV}$ lies $5.52\times$–$5.90\times$ below the physical $2\pi$ LHC ($-6.61$ to $-7.07\text{ MeV}$). Under any effective-range expansion (ERE) with a physical (positive) pole residue ($1-\kappa r_0 > 0$), a $-39\text{ MeV}$ bound state requires $1/a_0 < -\kappa/2 = -0.831\text{ fm}^{-1}$, which is $4.28\sigma$ below `arXiv:2312.02925`'s $1/a_0=-0.185(151)\text{ fm}^{-1}$ (and $9.78\sigma$ in the zero-range limit). Even *before* continuum, chiral, or ERE modeling, raw finite-volume energy shifts on the same $a\approx 0.12\text{ fm}$ MILC HISQ ensemble family differ by $2.40\sigma$ ($24^3$) and $3.07\sigma$ (large volume, same $m_\pi^{\rm sea}\approx 217\text{ MeV}$) using $E_{D\bar B}\approx 7.37\text{ GeV}$ at $M_{ps}=0.5\text{ GeV}$ (or $2.35\sigma$ and $3.06\sigma$ using the lighter physical threshold $7.147\text{ GeV}$).
2. **Two-anchor BO calibration moves $T_{bc}(0^+)$ to threshold.** While the baseline `arXiv:2501.16188` parameterization underbinds $T_{bb}$ ($-52.13\text{ MeV}$) and gives a deep $T_{bc}(0^+)$ virtual state ($-106.12\text{ MeV}$), all 15 two-anchor $(T_{bb}, T_{cc})$ recalibrations tested ($T_{bb}\in[-112,-76]\text{ MeV}$, $T_{cc}^{\rm iso}\in[-0.90,-0.36]\text{ MeV}$) place $T_{bc}(0^+)$ within $0.12\text{ MeV}$ of threshold ($1/a_0\in[-0.0277,+0.0903]\text{ fm}^{-1}$), far too shallow to survive physical isospin breaking. Conversely, forcing $T_{bc}(0^+)=-39\text{ MeV}$ within this BO ansatz requires $T_{bb}\in[-508.9,-315.4]\text{ MeV}$ and $T_{cc}\in[-32.2,-4.6]\text{ MeV}$, strongly overshooting modern lattice/experimental determinations (with the important caveat that matching $T_{cc}$ deepens the mid/long-range $V_5(r)$ tail relative to `arXiv:1510.03441`).
3. **Isospin breaking destabilizes shallow $0^+$ predictions.** With $\Delta_{\rm IB}=4.51\text{ MeV}$ and zero $I=1$ interaction ($V_1=0$), maintaining a physical $\bar{B}^0 D^0$ bound state requires an isospin-limit binding $|B_0|\ge 1.13\text{ MeV}$ ($r_0=0$) or $0.97\text{ MeV}$ ($r_0=0.46\text{ fm}$), rising to $1.20$–$1.43\text{ MeV}$ for repulsive $I=1$ ($a_s^{I=1}=0.30$–$0.40\text{ fm}$). Consequently, `arXiv:2312.02925`'s $J=0$ ground-state bound-state (GBS) probability collapses from $88.7\%$ (isospin-symmetric MC, no finite-volume root filter) to $34.9\%$ ($V_1=0$) and $27.2\%$–$29.1\%$ (repulsive $I=1$), making a physical near-threshold virtual state on the $(-,+)$ sheet the most probable outcome under `arXiv:2312.02925`'s central parameters and under all 15 two-anchor BO calibrations.

All scripts are self-contained (zero dependency on `./.tmp/` or network) and run on 1 CPU core in ~400 s total.

---

## 1. Literature Status Through December 2026

Only papers whose arXiv abstracts or full LaTeX/PDF sources were opened during this session are cited below. We distinguish full-source readings from abstract-only readings.

### Full sources opened (LaTeX and/or PDF)
- **Alexandrou et al., *Phys. Rev. Lett.* 132, 151902 (2024) (`arXiv:2312.02925` v3):** Lüscher $S$-wave $B\bar{D}$ ($J=0$) and $B^*\bar{D}$ ($J=1$) scattering on two $a\approx 0.12\text{ fm}$ MILC HISQ ensembles (`a12m220S`, $24^3\times 64$, $a=0.1202(12)\text{ fm}$, $m_\pi^{\rm sea}=218.1(4)\text{ MeV}$, $m_\pi^{\rm val}=225.0(2.3)\text{ MeV}$; `a12m220`, $32^3\times 64$, $a=0.1184(10)\text{ fm}$, $m_\pi^{\rm sea}=216.9(2)\text{ MeV}$, $m_\pi^{\rm val}=227.9(1.9)\text{ MeV}$) using symmetric correlation matrices of local and bilocal operators. Published $J=0$ ERE parameters: $a/a_0$ (written $a k\cot\delta_0$ at $k=0$) $= -0.022(18)$, $r_0/(2a) = 1.92(69)$, $b_0/a^3$ (quadratic coefficient) $= -18.4(5.0)$, giving $1/a_0 = -0.19(16)\text{ fm}^{-1}$, $r_0=0.46(16)\text{ fm}$, pole $\Delta m_{\rm GBS} = -0.5^{+0.4}_{-1.5}\text{ MeV}$ ($88.5\%$ GBS, $11.5\%$ VBS, $0.0\%$ NBS), and resonance hint $\Delta m_R = 138(13)\text{ MeV}$, $\Gamma_R = 229(35)\text{ MeV}$.
- **Radhakrishnan, Padmanath & Mathur, *Phys. Rev. D* 110, 034506 (2024) (`arXiv:2404.08109` v1):** Four ensembles ($S_1$: $a=0.1207(11)\text{ fm}$, $24^3\times 64$, $m_\pi^{\rm sea}=305\text{ MeV}$; $S_2$: $a=0.0888\text{ fm}$; $S_3$: $a=0.0582(4)\text{ fm}$, $48^3\times 144$, $m_\pi^{\rm sea}=319\text{ MeV}$; $L_1$: $a=0.1189(9)\text{ fm}$, $40^3\times 64$, $m_\pi^{\rm sea}=217\text{ MeV}$) with asymmetric wall-source, point-sink correlators across five valence light pseudoscalar masses $M_{ps}\in\{0.5,0.6,0.7,1.0,3.0\}\text{ GeV}$. Linear-in-$a$ continuum extrapolations of $k\cot\delta_0/E_{D\bar B}$ followed by chiral extrapolation yield a physical-point binding estimate $E_{T_{bc}}-E_{D\bar B}=-39(^{+4}_{-6})(^{+8}_{-18})\text{ MeV}$. Vector PDFs `gsspectrum_sc.pdf`, `kcotd_fit.pdf`, `continuum.pdf`, `pcotd_boot.pdf`, `ratio.pdf`, and `corrs.pdf` were inspected directly.
- **Hoffmann, Müller & Wagner, *PoS LATTICE2024* (`arXiv:2501.16188` v1):** Coupled-channel Born–Oppenheimer study using lattice antistatic–antistatic potentials parameterized as $V_X(r) = -(\alpha_X/r)e^{-(r/d_X)^2}$ with $\alpha_5=0.34\pm 0.03$, $d_5=0.45^{+0.12}_{-0.10}\text{ fm}$ (from `arXiv:1510.03441`), and $\alpha_j=-0.10\pm 0.07$, $d_j=0.28\pm 0.017\text{ fm}$. Reports virtual poles $\mathrm{Re}(E)-(m_B+m_D)=-106^{+65}_{-148}\text{ MeV}$ ($0^+$) and $\mathrm{Re}(E)-(m_{B^*}+m_D)=-100^{+49}_{-212}\text{ MeV}$ ($1^+$).
- **Abolnikov et al. (`arXiv:2602.02176` v1, Feb 2026):** Coupled-channel EFT reanalysis of `arXiv:2312.02925` finite-volume levels. For $B\bar{D}$ ($0^+$): EFT1 (`CT2+0+0`) `fit^(4+0)` gives pole $-1.1^{+0.9}_{-1.6}\text{ MeV}$ ($1/a=-0.27(14)\text{ fm}^{-1}$, $r=0.41(15)\text{ fm}$); EFT1 `fit^(4+4)` gives $-1.8^{+1.0+1.6}_{-1.3-4.0}\text{ MeV}$ ($1/a=-0.33^{+0.10+0.24}_{-0.10-0.25}\text{ fm}^{-1}$, $r=0.39^{+0.11+0.02}_{-0.11-0.02}\text{ fm}$); EFT2 (`CT3+0+0`) `fit^(9+5)` gives $-0.8^{+0.6+0.4}_{-1.1-0.6}\text{ MeV}$ ($1/a=-0.23^{+0.12+0.07}_{-0.12-0.07}\text{ fm}^{-1}$, $r=0.37^{+0.11+0.02}_{-0.11-0.02}\text{ fm}$, $v_2=-0.025^{+0.007+0.001}_{-0.007-0.001}\text{ fm}^3$).
- **Shi et al. (`arXiv:2610.38750` v1, Oct 2026):** Reanalysis of `arXiv:2312.02925` incorporating heavy-quark spin symmetry and chiral symmetry (contact-only Models IA/IB vs OPE Models IIA/IIB). For $B\bar{D}$ ($0^+$), relative to isospin-averaged threshold $7147\text{ MeV}$: Model IA $7144^{+1}_{-1}\text{ MeV}$ ($\sim -3\text{ MeV}$, RS $(+)$), Model IB $7146^{+0}_{-1}\text{ MeV}$ ($\sim -1\text{ MeV}$), Model IIA $7144^{+1}_{-1}\text{ MeV}$, Model IIB $7146^{+0}_{-0}\text{ MeV}$.
- **Mutuk, *Chin. Phys. C* 51, 023102 (2027) (`arXiv:2605.05150`, revised; doi:`10.1088/1674-1137/aeb2b3`):** Reviews the $T_{bc}$ near-threshold landscape (quoting the experimental $T_{cc}^+$ binding of about $360\text{ keV}$ below $D^0 D^{*+}$).
- **Bicudo, Cichy, Peters & Wagner, *Phys. Rev. D* 93, 034501 (2016) (`arXiv:1510.03441`):** Static potential $V_5(r)$ Table `tab:fitting` at $m_\pi\approx 650, 480, 340\text{ MeV}$ and extrapolated to $140\text{ MeV}$ ($\alpha_5=0.34^{+0.03}_{-0.03}$, $d_5=0.45^{+0.12}_{-0.10}\text{ fm}$).
- **Meinel, Pflaumer & Wagner, *Phys. Rev. D* 106, 034507 (2022) (`arXiv:2205.13982`):** Physical-pion domain-wall + NRQCD ensemble `C00078` ($48^3\times 96$, $a=0.1141(3)\text{ fm}$, $L=5.48\text{ fm}$, $m_\pi=139(1)\text{ MeV}$), giving $T_{bc}(0^+)$ ground-state energy shift $-39(43)\text{ MeV}$.
- **Padmanath, Radhakrishnan & Mathur, *Phys. Rev. Lett.* 132, 201902 (2024) (`arXiv:2307.14128` v2):** Companion axial-vector $T_{bc}(1^+)$ study; **Hudspith et al., *Phys. Rev. D* 102, 114506 (2020) (`arXiv:2006.14294`):** Symmetric vs asymmetric correlator systematics context.

### Abstracts opened (only abstract-level facts cited)
- **$T_{bb}$ ($I(J^P)=0(1^+)$) lattice anchors:** Leskovec et al. (`arXiv:1904.04197`): $-128\pm 24\pm 10\text{ MeV}$; Hudspith & Mohler (`arXiv:2303.17295`): $-112.0(13.2)\text{ MeV}$; Aoki, Aoki & Inoue (`arXiv:2306.03565`, HAL QCD): $-155(17)\text{ MeV}$ single-channel and $-83(10)\pm 20\text{ MeV}$ coupled-channel; Alexandrou et al. (`arXiv:2404.03588`): $-100\pm 10^{+36}_{-51}\text{ MeV}$; Hoffmann & Meinel (`arXiv:2603.12418`): $(-76\pm 23)\text{ MeV}$ (RHQ, 7 ensembles) and $(-74\pm 17\pm 10)\text{ MeV}$ (NRQCD, 5 ensembles).
- **$T_{cc}^+$ ($I(J^P)=0(1^+)$) and $I=1$ $DD^*$:** Lyu et al. (`arXiv:2302.04505`, HAL QCD, $m_\pi=146\text{ MeV}$): virtual pole $-59^{+53+2}_{-99-67}\text{ keV}$, $1/a_0=0.05(5)(^{+2}_{-2})\text{ fm}^{-1}$; Abolnikov et al. (`arXiv:2407.04649`, $T_{cc}$ $m_\pi$-dependence with OPE LHC); Meng et al. (`arXiv:2411.06266`, $I=1$ $DD^*$ repulsive at $m_\pi\simeq 280\text{ MeV}$, no near-threshold pole). Also LHCb discovery/study abstracts `arXiv:2109.01038`, `arXiv:2109.01056`.
- **Related BO/review/phenomenology abstracts:** Bicudo, Scheunert & Wagner (`arXiv:1612.02758`); Bicudo et al. (`arXiv:2409.10786`); Hoffmann & Wagner (`arXiv:2412.06607`, $T_{bb}(1^-)$ resonance at $2m_B+94.0^{+1.3}_{-5.4}\text{ MeV}$); Francis (`arXiv:2502.04701`); Feng, Li & Shao (`arXiv:2601.11986`); Lodha & Rai (`arXiv:2610.31144`).

No opened publication through December 2026 resolves the tension between `arXiv:2312.02925` and `arXiv:2404.08109` with new multi-spacing, lighter-pion scattering ensembles, nor combines two-anchor BO calibration with physical coupled-channel isospin-breaking phase boundaries across all three lattice frameworks.

---

## 2. Reanalysis and Reconciliation of Lattice Scattering Analyses

**Script & data:** `analyze_lattice_reconciliation.py` $\to$ `data/lattice_reconciliation.json`, using `data/radhakrishnan_2024_extracted.json` (extracted from vector PDFs of `arXiv:2404.08109`). Isospin-averaged PDG masses used: $m_B = 5279.565\text{ MeV}$, $m_D = 1867.25\text{ MeV}$, $E_{\rm avg}=7146.815\text{ MeV}$, $\mu_{\rm avg}=1379.39\text{ MeV}$, $\hbar c = 197.3269804\text{ MeV}\cdot\text{fm}$.

### 2.1 Ewald Lüscher Zeta Function Convergence and Reproduction of `arXiv:2312.02925`

Our Ewald-sum evaluation of $\mathcal{Z}_{00}(1;q^2)$ converges to 12 digits by $n_{\max}=5$ and is independent of the Ewald splitting parameter $\eta\in[0.4,2.5]$ to $10^{-9}$:

| $n_{\max}$ | $\mathcal{Z}_{00}(1; 0.55)$ | $\mathcal{Z}_{00}(1; -0.15)$ |
|---:|---:|---:|
| 3 | $0.939693620926$ | $-1.285892392530$ |
| 4 | $0.939693684213$ | $-1.285892362394$ |
| 5 | $0.939693684218$ | $-1.285892362391$ |
| 6 | $0.939693684218$ | $-1.285892362391$ |
| 7 | $0.939693684218$ | $-1.285892362391$ |

For $\eta = 0.4, 0.8, 1.0, 1.5, 2.5$ at $q^2=0.55$, $\mathcal{Z}_{00}$ yields $0.939693683213$, $0.939693684217$, $0.939693684218$, $0.939693684217$, and $0.939693684217$. (A naive sharp-sphere direct sum at $q^2=-0.15$ gives $-1.3364, -1.3293, -1.3310$ at $n_{\rm cut}=20,40,60$, illustrating the $\sim -0.045$ spherical-boundary offset from subtracting $4\pi n_{\rm cut}$ without Gaussian smoothing.)

Applying $\mathcal{Z}_{00}$ to all 9 $J=0$ $(ak)^2$ points in Table IV of `arXiv:2312.02925` reproduces every published $ak\cot\delta_0$ within $|\Delta|\le 0.00291$ (typically $0.00014$–$0.00138$; largest offset $-0.12709$ vs $-0.13(11)$ at $N_s=32, (ak)^2=0.1307$). Using the published Table I parameters and correlations ($a=0.11887\text{ fm}$), we obtain:
- Best-fit bound-state pole $\Delta m_{\rm GBS} = -0.516\text{ MeV}$ (published: $-0.5^{+0.4}_{-1.5}\text{ MeV}$).
- $10^4$-sample Monte Carlo with finite-volume subthreshold root filtering retains $9745/10000$ samples and gives **GBS $=88.1\%$, VBS $=11.8\%$, NBS $=0.1\%$** with 16/50/84 percentiles $[-1.947, -0.627, -0.103]\text{ MeV}$ (published: $88.5\%$ GBS, $11.5\%$ VBS, $0.0\%$ NBS).

### 2.2 Diagonal-Error ERE vs Conformal LHC-Aware Refit of `arXiv:2312.02925`

Because the published correlation matrix among the 9 $ak\cot\delta_0$ points is not given, we compare a diagonal-error polynomial ERE against a conformal expansion mapping the $2\pi$ LHC at $x_{\rm lhc}=-(a m_\pi^{\rm val})^2 = -(226.5\,a/\hbar c)^2$ via $w(x)=(\sqrt{x-x_{\rm lhc}}-\sqrt{-x_{\rm lhc}})/(\sqrt{x-x_{\rm lhc}}+\sqrt{-x_{\rm lhc}})$:

| Fit (9 pts, diag. err.) | $1/a_0\ [\text{fm}^{-1}]$ | $\chi^2/\text{dof}$ | $p$-value | Nearest pole |
|---|---:|---:|---:|---|
| ERE ($k^4$, 3 params) | $-0.211$ | $2.89/6$ | $0.8227$ | GBS $-0.680\text{ MeV}$ |
| Conformal $w^2$ (3 params) | $-0.040$ | $6.37/6$ | $0.3826$ | GBS $-0.023\text{ MeV}$ |
| Conformal $w^1$ (2 params) | $-0.039$ | $12.11/7$ | $0.0969$ | GBS $-0.021\text{ MeV}$ |

The conformal $w^2$ fit remains statistically acceptable ($p=0.38$) while shifting $1/a_0$ fivefold closer to zero and moving the central pole from $-0.680\text{ MeV}$ to $-0.023\text{ MeV}$, demonstrating that LHC-aware analyticity weakens evidence for binding on the `arXiv:2312.02925` points alone (with the caveat that off-diagonal data covariances are omitted here).

### 2.3 Cross-Check and Chiral Refits of `arXiv:2404.08109`

Vector-PDF extraction of `kcotd_fit.pdf` reproduces Table I linear-in-$a$ continuum extrapolations $k\cot\delta_0/E_{D\bar B} = A_0 + A_1 a$ closely across all four light masses:

| $M_{ps}\ [\text{GeV}]$ | Extracted $A_0$ | Pub. Table I $A_0$ | Extracted $A_1$ | Pub. Table I $A_1$ | $\chi^2/\text{dof}$ (ext. / pub.) |
|---:|---:|---:|---:|---:|---:|
| 0.5 | $-0.0374(127)$ | $-0.038^{+15}_{-11}$ | $+0.004(121)$ | $+0.004^{+122}_{-134}$ | $0.04/2$ / $0.04/2$ |
| 0.6 | $-0.0438(71)$ | $-0.044^{+8}_{-7}$ | $+0.061(70)$ | $+0.06(7)$ | $0.43/2$ / $0.43/2$ |
| 0.7 | $-0.0414(46)$ | $-0.042^{+5}_{-4}$ | $+0.051(47)$ | $+0.05^{+5}_{-4}$ | $3.76/2$ / $3.76/2$ |
| 1.0 | $-0.0429(34)$ | $-0.043(4)$ | $+0.120(38)$ | $+0.12(4)$ | $0.67/2$ / $0.67/2$ |
| 3.0 | $+0.0016(30)$ | $+0.002(3)$ | $-0.172(26)$ | $-0.17^{+2}_{-3}$ | $28.35/2$ / $5.32/2$ |

At $M_{ps}=3.0\text{ GeV}$, the uncorrelated `S1` ($-0.01335(143)$) and `L1` ($-0.02010(62)$) extractions differ by $+4.33\sigma$, explaining why our diagonal-error $\chi^2=28.35/2$ exceeds the published $5.32/2$ (which incorporates full $k^2$ covariance).

Refitting the extracted `continuum.pdf` points ($x = M_{ps}^2/E_{D\bar B}^2$; note the extracted $M_{ps}=3\text{ GeV}$ point lies at $x=0.174216$, matching $2.984^2/7.149^2=0.1742$) with constant ($f_0$), linear in $M_{ps}$ ($f_l$), linear in $M_{ps}^2$ ($f_s$), and quadratic ($f_q$) forms at $m_\pi=135\text{ MeV}$ gives:

| Subset | Form | $1/a_0\ [\text{fm}^{-1}]$ | $E_{\rm zr}\ [\text{MeV}]$ | $\chi^2/\text{dof}$ |
|---|---|---:|---:|---:|
| 5 pts (incl. 3 GeV) | $f_l$ | $-1.984(126)$ | $-55.6$ | $1.79/3$ |
| 5 pts (incl. 3 GeV) | $f_s$ | $-1.648(102)$ | $-38.3$ | $0.60/3$ |
| 5 pts (incl. 3 GeV) | $f_q$ | $-1.298(559)$ | $-23.8$ | $0.20/2$ |
| 5 pts (incl. 3 GeV) | $f_0$ | $-0.842(71)$ | $-10.0$ | $123.05/4$ |
| 4 pts (excl. 3 GeV) | $f_l$ | $-1.438(451)$ | $-29.2$ | $0.20/2$ |
| 4 pts (excl. 3 GeV) | $f_s$ | $-1.473(291)$ | $-30.6$ | $0.20/2$ |
| 4 pts (excl. 3 GeV) | $f_q$ | $-1.467(2.964)$ | $-30.4$ | $0.20/1$ |
| 4 pts (excl. 3 GeV) | $f_0$ | $-1.533(95)$ | $-33.2$ | $0.24/3$ |

Excluding the $M_{ps}=3.0\text{ GeV}$ anchor makes the four lighter points completely flat ($\chi^2/3=0.24$ for a constant!) and shifts $E_{\rm zr}$ modestly from $-38.3\text{ MeV}$ to $-29.2$ to $-33.2\text{ MeV}$—still far from `arXiv:2312.02925`. Thus, the discrepancy does *not* originate solely from the charm-mass point at $3\text{ GeV}$.

### 2.4 Left-Hand Branch Points, Physical-Residue Bound, and Raw Finite-Volume Comparison

For $t$-channel two-pion exchange between $B$ and $\bar{D}$, the relativistic left-hand branch point sits at $k_{\rm lhc}^2=-m_\pi^2$, i.e. $\Delta E_{\rm lhc}=\sqrt{m_B^2-m_\pi^2}+\sqrt{m_D^2-m_\pi^2}-(m_B+m_D)$:

| System | $m_\pi\ [\text{MeV}]$ | $\Delta E_{\rm lhc}\ [\text{MeV}]$ | $k_{\rm lhc}^2\ [\text{fm}^{-2}]$ | $39\text{ MeV}/|\Delta E_{\rm lhc}|$ |
|---|---:|---:|---:|---:|
| $\pi^0\pi^0$ | 134.98 | $-6.61$ | $-0.468$ | $5.90$ |
| $\pi^+\pi^-$ | 139.57 | $-7.07$ | $-0.500$ | $5.52$ |
| `a12m220` sea | 217.50 | $-17.19$ | $-1.215$ | $2.27$ |
| `a12m220` val | 226.50 | $-18.65$ | $-1.318$ | $2.09$ |
| `S1` sea | 305.00 | $-33.90$ | $-2.389$ | $1.15$ |
| $M_{ps}=0.5\text{ GeV}$ | 500.00 | $-91.92$ | $-6.420$ | $0.42$ |
| $M_{ps}=0.6\text{ GeV}$ | 600.00 | $-133.23$ | $-9.245$ | $0.29$ |
| $M_{ps}=0.7\text{ GeV}$ | 700.00 | $-182.79$ | $-12.584$ | $0.21$ |
| $M_{ps}=1.0\text{ GeV}$ | 1000.00 | $-385.92$ | $-25.682$ | $0.10$ |

The `arXiv:2404.08109` lattice points sit above their own heavy-pion LHCs, but their extrapolated $-39\text{ MeV}$ pole sits **$5.52\times$–$5.90\times$ below the physical $2\pi$ LHC**, invalidating a zero-range ERE connection from threshold to $-39\text{ MeV}$ at physical $m_\pi$.

Independently of chiral extrapolation, for $k\cot\delta_0 = 1/a_0 + \tfrac{1}{2}r_0 k^2$ to yield a bound pole at $B_0=39\text{ MeV}$ ($\kappa=\sqrt{2\mu_{\rm avg}B_0}/\hbar c = 1.6623\text{ fm}^{-1}$) with positive residue factor $1-\kappa r_0 > 0$, one must have $r_0 < 1/\kappa = 0.602\text{ fm}$ and therefore
$$
\frac{1}{a_0} = -\kappa + \frac{1}{2} r_0 \kappa^2 < -\frac{\kappa}{2} = -0.831\text{ fm}^{-1}.
$$
Comparing against `arXiv:2312.02925`'s $1/a_0 = -0.185(151)\text{ fm}^{-1}$:

| Assumed $r_0$ | Required $1/a_0\ [\text{fm}^{-1}]$ | Residue $1-\kappa r_0$ | Pull vs `2312.02925` |
|---|---:|---:|---:|
| $0.00\text{ fm}$ (zero-range, `2404.08109`) | $-1.662$ | $+1.000$ | $-9.78\sigma$ |
| $0.37\text{ fm}$ (`2602.02176` EFT2) | $-1.151$ | $+0.385$ | $-6.40\sigma$ |
| $0.39\text{ fm}$ (`2602.02176` EFT1) | $-1.123$ | $+0.352$ | $-6.21\sigma$ |
| $0.46\text{ fm}$ (`2312.02925` ERE) | $-1.027$ | $+0.235$ | $-5.57\sigma$ |
| $0.602\text{ fm}$ (residue limit $1/\kappa$) | $-0.831$ | $0.000$ | $-4.28\sigma$ |
| $0.88\text{ fm}$ (BO `2501.16188`) | $-0.446$ | $-0.463$ (unphysical) | $-1.73\sigma$ |

**Direct finite-volume energy comparison ($a\approx 0.12\text{ fm}$ MILC HISQ).** Even before continuum, chiral, or ERE modeling, `arXiv:2312.02925` gives raw shifts $a\Delta E=-0.0065(23)$ on `a12m220S` ($24^3$, $-10.8(3.8)\text{ MeV}$ at $a=0.11887\text{ fm}$; $-10.7(3.8)\text{ MeV}$ at $a=0.1202\text{ fm}$) and $-0.0014(17)$ on `a12m220` ($32^3$, $L=3.80\text{ fm}$, $-2.3(2.8)\text{ MeV}$). In `arXiv:2404.08109` at $M_{ps}=0.5\text{ GeV}$, extracted $E/E_{D\bar B}$ is $0.995416(1192)$ on `S1` ($24^3$) and $0.996120(1094)$ on `L1` ($40^3, L=4.76\text{ fm}, m_\pi^{\rm sea}=217\text{ MeV}$). Multiplying by an approximate heavy-valence threshold estimate $E_{D\bar B}\approx 7.37\text{ GeV}$ gives $-33.8(8.8)\text{ MeV}$ (`S1`) and $-28.6(8.1)\text{ MeV}$ (`L1`), differing from `arXiv:2312.02925` by $+23.0\text{ MeV}$ ($2.40\sigma$) and $+26.3\text{ MeV}$ ($3.07\sigma$); using the lighter physical threshold $7.147\text{ GeV}$ instead yields $-32.8(8.5)$ and $-27.7(7.8)\text{ MeV}$ ($2.35\sigma$ and $3.06\sigma$). If a true $-39\text{ MeV}$ bound state existed, its shift in `arXiv:2312.02925`'s $32^3$ box ($\kappa L = 6.32$, negligible finite-volume shift) would sit $13.1\sigma$ from the observed $-2.3(2.8)\text{ MeV}$. By contrast, the physical-pion NRQCD ensemble `C00078` ($m_\pi=139\text{ MeV}, L=5.48\text{ fm}$) of `arXiv:2205.13982` gives $-39(43)\text{ MeV}$, compatible with both $-0.5\text{ MeV}$ ($0.90\sigma$) and $-39\text{ MeV}$ ($0.0\sigma$).

At matched negative momentum $k^2=-2.0\text{ fm}^{-2}$, `arXiv:2312.02925`'s ERE evaluates to $k\cot\delta_0=-0.765(320)\text{ fm}^{-1}$, only $1.48\sigma$ from `arXiv:2404.08109`'s `L1(0.5)` value $-1.313(184)\text{ fm}^{-1}$ (scaled by $7147\text{ MeV}$; $k^2=0$ differs by $4.73\sigma$ vs `L1(0.5)` and $3.04\sigma$ vs the extracted total-error physical band $-1.648(456)\text{ fm}^{-1}$). As a qualitative *hypothesis* (not a proven defect), we note that `arXiv:2404.08109`'s asymmetric wall-source/point-sink effective-mass ratios (`corrs.pdf`, `ratio.pdf`) approach plateaus from below, a pattern known to risk negative ground-state bias in heavy-light four-quark correlators (see e.g. `arXiv:2006.14294`).

---

## 3. Coupled-Channel Born–Oppenheimer Reanalysis and Two-Anchor Calibration

**Script & data:** `analyze_bo_model.py` $\to$ `data/bo_analysis.json`. We solve the coupled-channel radial Schrödinger equation with heavy-quark spin-coupling matrices from `arXiv:2501.16188` ($2\times 2$ for $T_{bc}(0^+)$, $T_{bb}(1^+)$, $T_{cc}(1^+)$; $3\times 3$ for $T_{bc}(1^+)$), Godfrey–Isgur quark masses $m_b=4977\text{ MeV}$, $m_c=1628\text{ MeV}$, hyperfine splittings $\Delta_B=45\text{ MeV}$, $\Delta_D=138\text{ MeV}$, and potentials $V_X(r)=-(\alpha_X \hbar c/r)e^{-(r/d_X)^p}$ ($p=2$ Gaussian baseline; $p=1$ Yukawa alternative).

### 3.1 Baseline Convergence, Independent Solver Cross-Check, and MC Propagation

Baseline parameters (`arXiv:2501.16188`): $\alpha_5=0.34$, $d_5=0.45\text{ fm}$, $\alpha_j=-0.10$, $d_j=0.28\text{ fm}$, $p=2$. Fixed-step RK4 with periodic column stabilization:

| $r_{\min}\ [\text{fm}]$ | $r_{\max}\ [\text{fm}]$ | $N$ | $T_{bc}(0^+)$ VBS [MeV] | $T_{bb}(1^+)$ GBS [MeV] | $1/a_0\ [\text{fm}^{-1}]$ | $r_0\ [\text{fm}]$ | $b_0\ [\text{fm}^3]$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^{-3}$ | 3.0 | 300 | $-106.11884$ | $-52.11470$ | $+6.044361$ | $0.88049$ | $-0.01999$ |
| $10^{-4}$ | 3.5 | 500 | $-106.11698$ | $-52.12741$ | $+6.044122$ | $0.88044$ | $-0.01999$ |
| $10^{-4}$ | 4.0 | 800 | $-106.11698$ | $-52.12754$ | $+6.044121$ | $0.88044$ | $-0.01999$ |
| $10^{-5}$ | 5.0 | 1600 | $-106.11866$ | $-52.12771$ | $+6.044119$ | $0.88043$ | $-0.01999$ |

An independent adaptive 8th-order solver (`scipy.integrate.solve_ivp`, `DOP853`, $r_{\max}=4.0\text{ fm}$) gives $T_{bc}(0^+)=-106.11697\text{ MeV}$ ($\Delta=5\times 10^{-6}\text{ MeV}$) and $T_{bb}(1^+)=-52.12760\text{ MeV}$ ($\Delta=5\times 10^{-5}\text{ MeV}$). Additional checks: $T_{bc}(1^+)=-100.242\text{ MeV}$ (pub.: $-100\text{ MeV}$), $T_{cc}(1^+)=-103.805\text{ MeV}$ (deep virtual), $3\times 3$ $m_c\to m_b$ limit $=-52.128\text{ MeV}$, and $T_{bb}(\mu=m_B/2)=-62.168\text{ MeV}$ (cf. `arXiv:1612.02758`).

Propagating the published parameter uncertainties over $N_{\rm MC}=1000$ samples reproduces `arXiv:2501.16188`'s virtual-pole band ($972/1000$ VBS roots found): $E_V = -107.5^{+66.8}_{-152.0}\text{ MeV}$ (pub.: $-106^{+65}_{-148}\text{ MeV}$), $1/a_0 = +5.932^{+9.188}_{-3.384}\text{ fm}^{-1}$, and $r_0 = 0.800^{+0.284}_{-0.255}\text{ fm}$.

### 3.2 Pion-Mass Trajectory and QR-Stabilized Long-Range Convergence

Evaluating the `arXiv:1510.03441` Table `tab:fitting` parameters (with $V_j$ fixed) yields:

| $m_\pi\ [\text{MeV}]$ | $\alpha_5$ | $d_5\ [\text{fm}]$ | $T_{bc}(0^+)$ VBS [MeV] | $1/a_0\ [\text{fm}^{-1}]$ | $r_0\ [\text{fm}]$ | $T_{bb}(1^+)$ GBS [MeV] |
|---:|---:|---:|---:|---:|---:|---:|
| 650 | 0.31 | 0.34 | $-338.36$ | $+20.462$ | $0.843$ | $-9.78$ |
| 480 | 0.28 | 0.37 | $-294.98$ | $+19.344$ | $1.382$ | $-5.26$ |
| 340 | 0.35 | 0.42 | $-131.74$ | $+7.009$ | $0.793$ | $-52.13$ |
| 140 | 0.34 | 0.45 | $-106.12$ | $+6.044$ | $0.880$ | $-52.13$ |

For near-threshold recalibrated potentials, naive column normalization suffers column collapse at large $r_{\max}$ in the Yukawa ($p=1$) tail. Applying sign-preserving QR stabilization (`qr_stabilize(U, V)`) every 40 RK4 steps stabilizes all observables through $r_{\max}=16.0\text{ fm}$:

| Potential | $r_{\max}\ [\text{fm}]$ | $N$ | $1/a_0\ [\text{fm}^{-1}]$ | $r_0\ [\text{fm}]$ | $T_{bb}\ [\text{MeV}]$ | $T_{cc}\ 1/a_0\ [\text{fm}^{-1}]$ |
|---|---:|---:|---:|---:|---:|---:|
| Gauss $(0.3293, 1.194)$ | 6.0 | 600 | $+0.03770$ | $1.1117$ | $-99.9717$ | $-0.14574$ |
| Gauss $(0.3293, 1.194)$ | 8.0 | 800 | $+0.03770$ | $1.1117$ | $-99.9717$ | $-0.14574$ |
| Gauss $(0.3293, 1.194)$ | 10.0 | 1000 | $+0.03770$ | $1.1117$ | $-99.9717$ | $-0.14574$ |
| Gauss $(0.3293, 1.194)$ | 12.0 | 1200 | $+0.03770$ | $1.1117$ | $-99.9717$ | $-0.14574$ |
| Gauss $(0.3293, 1.194)$ | 16.0 | 1600 | $+0.03770$ | $1.1117$ | $-99.9717$ | $-0.14574$ |
| Yukawa $(0.3789, 1.122)$ | 6.0 | 600 | $+0.02241$ | $2.1106$ | $-99.9975$ | $-0.13820$ |
| Yukawa $(0.3789, 1.122)$ | 8.0 | 800 | $+0.02138$ | $2.1703$ | $-99.9975$ | $-0.13821$ |
| Yukawa $(0.3789, 1.122)$ | 10.0 | 1000 | $+0.02123$ | $2.1858$ | $-99.9975$ | $-0.13822$ |
| Yukawa $(0.3789, 1.122)$ | 12.0 | 1200 | $+0.02121$ | $2.1897$ | $-99.9975$ | $-0.13822$ |
| Yukawa $(0.3789, 1.122)$ | 16.0 | 1600 | $+0.02120$ | $2.1909$ | $-99.9975$ | $-0.13823$ |

### 3.3 Two-Anchor $(T_{bb}, T_{cc})$ Calibration and Inverse Check of $-39\text{ MeV}$

Because the baseline parameters yield $T_{bb}=-52.13\text{ MeV}$ (shallower than modern lattice values $-76$ to $-112\text{ MeV}$) and a deep virtual $T_{cc}(1^+)$ ($-103.81\text{ MeV}$, contradicting the observed $T_{cc}^+$ near threshold), we fit $(\alpha_5, d_5)$ simultaneously to $(T_{bb}, T_{cc}^{\rm iso})$ across 15 combinations ($p=1,2$; quark $\mu_{QQ'}$ vs meson $\mu_{HH'}$; $\alpha_j\in\{-0.17,-0.10,-0.03\}$):

| $p$ | $\mu$ | $\alpha_j$ | $T_{bb}\ [\text{MeV}]$ | $T_{cc}^{\rm iso}\ [\text{MeV}]$ | $\alpha_5$ | $d_5\ [\text{fm}]$ | $T_{bc}(0^+)\ 1/a_0\ [\text{fm}^{-1}]$ | $r_0\ [\text{fm}]$ | $T_{bc}(0^+)$ pole [MeV] | $T_{bc}(1^+)$ GBS [MeV] |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 2 | $QQ$ | $-0.10$ | $-76$ | $-0.36$ | $0.2932$ | $1.3663$ | $+0.0903$ | $1.399$ | V $-0.1153$ | $-0.0805$ |
| 2 | $QQ$ | $-0.10$ | $-76$ | $-0.90$ | $0.2907$ | $1.4989$ | $+0.0076$ | $1.441$ | V $-0.0009$ | $-0.3330$ |
| 2 | $QQ$ | $-0.10$ | $-83$ | $-0.60$ | $0.3033$ | $1.3495$ | $+0.0472$ | $1.318$ | V $-0.0334$ | $-0.2678$ |
| 2 | $QQ$ | $-0.10$ | $-100$ | $-0.36$ | $0.3306$ | $1.1503$ | $+0.0785$ | $1.097$ | V $-0.0901$ | $-0.3873$ |
| 2 | $QQ$ | $-0.10$ | $-100$ | $-0.60$ | $0.3293$ | $1.1936$ | $+0.0379$ | $1.111$ | V $-0.0218$ | $-0.5888$ |
| 2 | $QQ$ | $-0.10$ | $-100$ | $-0.90$ | $0.3281$ | $1.2409$ | $-0.0011$ | $1.126$ | B $-0.00002$ | $-0.8299$ |
| 2 | $QQ$ | $-0.10$ | $-112$ | $-0.90$ | $0.3454$ | $1.1468$ | $-0.0133$ | $1.004$ | B $-0.0028$ | $-1.2433$ |
| 1 | $QQ$ | $-0.10$ | $-76$ | $-0.36$ | $0.3376$ | $1.2681$ | $+0.0521$ | $2.750$ | V $-0.0378$ | $-0.0196$ |
| 1 | $QQ$ | $-0.10$ | $-76$ | $-0.90$ | $0.3293$ | $1.4753$ | $-0.0233$ | $2.675$ | B $-0.0092$ | $-0.1953$ |
| 1 | $QQ$ | $-0.10$ | $-100$ | $-0.36$ | $0.3830$ | $1.0563$ | $+0.0613$ | $2.204$ | V $-0.0527$ | $-0.0915$ |
| 1 | $QQ$ | $-0.10$ | $-100$ | $-0.90$ | $0.3748$ | $1.1955$ | $-0.0157$ | $2.158$ | B $-0.0040$ | $-0.3760$ |
| 1 | $QQ$ | $-0.10$ | $-112$ | $-0.90$ | $0.3959$ | $1.0957$ | $-0.0162$ | $1.942$ | B $-0.0043$ | $-0.5360$ |
| 2 | $HH$ | $-0.10$ | $-100$ | $-0.90$ | $0.3224$ | $1.0748$ | $+0.0300$ | $0.977$ | V $-0.0124$ | $-0.8587$ |
| 2 | $QQ$ | $-0.17$ | $-100$ | $-0.90$ | $0.3279$ | $1.2547$ | $+0.0219$ | $1.177$ | V $-0.0074$ | $-0.7156$ |
| 2 | $QQ$ | $-0.03$ | $-100$ | $-0.90$ | $0.3283$ | $1.2257$ | $-0.0277$ | $1.071$ | B $-0.0126$ | $-0.9759$ |

Across all 15 calibrations, $T_{bc}(0^+)$ sits directly at threshold ($1/a_0\in[-0.0277, +0.0903]\text{ fm}^{-1}$, from V $-0.1153\text{ MeV}$ to B $-0.0126\text{ MeV}$) and $T_{bc}(1^+)$ is strictly more bound ($-0.0196$ to $-1.2433\text{ MeV}$).

**Important model caveat.** The two-anchor potentials agree closely with `arXiv:1510.03441` at short distance ($r=0.16\text{ fm}$: $-398.0\text{ MeV}$ Gauss / $-404.4\text{ MeV}$ Yukawa vs $-369.5\text{ MeV}$, band $[-310.2,-421.7]$), but are substantially deeper at medium and long range ($r=0.48\text{ fm}$: $-116.1/-103.1$ vs $-44.8\ [-19.4,-74.8]\text{ MeV}$; $r=0.80\text{ fm}$: $-53.4/-47.4$ vs $-3.6\ [-0.4,-12.7]\text{ MeV}$). Their effective ranges ($0.98$–$1.44\text{ fm}$ for $p=2$; $1.94$–$2.75\text{ fm}$ for $p=1$) also exceed `arXiv:2312.02925`'s $0.46(16)\text{ fm}$. Physically, this reflects either a missing attractive long-range tail in the static potential extraction or sizable $\mathcal{O}(\Lambda_{\rm QCD}/m_c)$ heavy-quark flavor-symmetry (HQFS) breaking in $T_{cc}$ that breaks a flavor-blind $V_5(r)$ ansatz. (Note that exploratory runs adding a central static OPE tail to $V_5, V_j$ *weakened* $T_{bb}$ and pushed $1/a_0$ more positive at converged $r_{\max}=6,8\text{ fm}$; those runs are excluded from `analyze_bo_model.py` because virtual-pole searches past the Yukawa cut $E=-m_\pi^2/(8\mu)=-1.98\text{ MeV}$ are numerically unreliable.)

**Inverse check of `arXiv:2404.08109` ($T_{bc}(0^+)=-39\text{ MeV}$).** Fixing $d_5\in\{0.45,0.70,1.10\}\text{ fm}$ and $p\in\{1,2\}$ and tuning $\alpha_5$ to force $T_{bc}(0^+)=-39\text{ MeV}$ requires:

| $p$ | $d_5\ [\text{fm}]$ | $\alpha_5$ | Implied $T_{bb}$ GBS [MeV] | Implied $T_{cc}$ GBS [MeV] |
|---:|---:|---:|---:|---:|
| 2 | 0.45 | $0.6962$ | $-483.0$ | $-4.6$ |
| 2 | 0.70 | $0.5951$ | $-375.7$ | $-19.5$ |
| 2 | 1.10 | $0.5345$ | $-315.4$ | $-32.2$ |
| 1 | 0.45 | $0.8215$ | $-508.9$ | $-10.7$ |
| 1 | 0.70 | $0.7034$ | $-417.2$ | $-21.3$ |
| 1 | 1.10 | $0.6233$ | $-358.8$ | $-29.9$ |

Within this flavor-blind BO framework, a $-39\text{ MeV}$ $T_{bc}(0^+)$ forces $T_{bb}$ to be $3$–$7\times$ deeper than modern lattice determinations ($-76$ to $-112\text{ MeV}$) and $T_{cc}$ to be $13$–$90\times$ deeper than the observed $T_{cc}^+$ ($\sim -0.36\text{ MeV}$).

---

## 4. Coupled-Channel Isospin Breaking ($\bar{B}^0 D^0$–$B^- D^+$)

**Script & data:** `analyze_isospin_breaking.py` $\to$ `data/isospin_breaking.json`. PDG thresholds: $E_n = m_{\bar{B}^0}+m_{D^0} = 5279.72+1864.84 = 7144.56\text{ MeV}$, $E_c = m_{B^-}+m_{D^+} = 5279.41+1869.66 = 7149.07\text{ MeV}$, $\Delta_{\rm IB}=4.51\text{ MeV}$, $E_{\rm avg}=7146.815\text{ MeV}$, $\kappa_c(E_n)=0.5655\text{ fm}^{-1}$.

### 4.1 Analytic $T$-Matrix, Sign Convention, and Finite-Range Verification

We use the convention where single-channel poles satisfy $1/a + \tfrac{1}{2}rk^2 + s\kappa = 0$ ($s=+1$ bound, $-1$ virtual). Thus an isospin-limit $I=0$ bound state has $1/a_0 < 0$, and a repulsive $I=1$ potential ($V_1>0$, no $I=1$ bound state) has $a_s^{I=1}>0$, i.e. $1/a_1 = -1/a_s^{I=1} < 0$. In the coupled $(\bar{B}^0 D^0, B^- D^+)$ basis with $A_I(E)=1/a_I + \tfrac{1}{2}r_I k_{\rm avg}^2$, the secular equation is
$$
F(E) = A_0 + \tfrac{1}{2}\!\left(1 + \frac{A_0}{A_1}\right)\!(s_n\kappa_n + s_c\kappa_c) + \frac{s_n s_c \kappa_n\kappa_c}{A_1} = 0,
$$
reducing at threshold $E=E_n$ ($\kappa_n=0$) to $A_0^* = -A_1\kappa_c/(2A_1+\kappa_c)$ (and $A_0^*=-\kappa_c/2$ for $V_1=0$, $1/a_1\to\infty$). Physical-residue filters ($s(s-r_0\kappa)>0$ for isospin-limit and $s_n\,\mathrm{d}F/\mathrm{d}E < 0$ for coupled-channel roots) exclude spurious ERE ghost poles when $r_0 \gtrsim 1\text{ fm}$.

To verify this formula free of zero-range Landau-pole artifacts, we solve the coupled-channel radial Schrödinger equation with a finite-range Gaussian potential $V(r)=O\,\mathrm{diag}(V_0,V_1)\,O^T e^{-(r/R)^2}$ ($R=0.5\text{ fm}$):

| $V_1$ [MeV] | $V_0^*$ [MeV] | $1/a_1\ [\text{fm}^{-1}]$ | Exact $1/a_0^*\ [\text{fm}^{-1}]$ | ERE $1/a_0^*\ [\text{fm}^{-1}]$ | $r_0\ [\text{fm}]$ | $B_0^*\ [\text{MeV}]$ |
|---:|---:|---:|---:|---:|---:|---:|
| $0$ | $-174.16$ | $\infty$ | $-0.2345$ | $-0.2303$ | $0.657$ | $-0.925$ |
| $+100$ (mod. rep.) | $-175.67$ | $-4.101$ | $-0.2481$ | $-0.2515$ | $0.653$ | $-1.047$ |
| $+500$ (strong rep.) | $-177.48$ | $-1.950$ | $-0.2642$ | $-0.2789$ | $0.649$ | $-1.202$ |
| $-100$ (weak attr.) | $-169.09$ | $+0.899$ | $-0.1870$ | $-0.1616$ | $0.669$ | $-0.567$ |

The $V_1=0$ threshold agrees to 8 digits across $r_{\max}=6, 8, 12\text{ fm}$ ($N=300, 400, 600$: $V_0^*=-174.163870\text{ MeV}$, $1/a_0^*=-0.234506\text{ fm}^{-1}$), and confirms that repulsive $I=1$ shifts $1/a_0^*$ *more negative* (harder to bind physically).

### 4.2 Critical Phase Boundary, Mapped Predictions, and MC Probability Collapse

Analytic critical thresholds at $E=E_n$:

| $I=1$ sector | $1/a_1\ [\text{fm}^{-1}]$ | $r_0=0$: $1/a_0^*$ ($B_0^*$ [MeV]) | $r_0=0.46\text{ fm}$: $1/a_0^*$ ($B_0^*$ [MeV]) |
|---|---:|---:|---:|
| $V_1=0$ | $\infty$ | $-0.283$ ($-1.13$) | $-0.246$ ($-0.97$) |
| $V_1>0$ rep, $a_s=0.15\text{ fm}$ | $-6.67$ | $-0.295$ ($-1.23$) | $-0.259$ ($-1.08$) |
| $V_1>0$ rep, $a_s=0.30\text{ fm}$ | $-3.33$ | $-0.309$ ($-1.35$) | $-0.272$ ($-1.20$) |
| $V_1>0$ rep, $a_s=0.40\text{ fm}$ | $-2.50$ | $-0.319$ ($-1.43$) | $-0.282$ ($-1.30$) |
| $V_1<0$ attr, $a_s=-0.30\text{ fm}$ | $+3.33$ | $-0.261$ ($-0.96$) | $-0.224$ ($-0.79$) |
| $V_1<0$ attr, $a_s=-0.50\text{ fm}$ | $+2.00$ | $-0.248$ ($-0.87$) | $-0.211$ ($-0.70$) |

Mapping representative central predictions from the literature and our two-anchor BO model under $\Delta_{\rm IB}=4.51\text{ MeV}$ ($V_1=0$):

| Source / model | $1/a_0\ [\text{fm}^{-1}]$ | $r_0\ [\text{fm}]$ | Isospin-limit pole [MeV] | Physical IB pole vs $\bar{B}^0 D^0$ [MeV] |
|---|---:|---:|---|---|
| `2312.02925` ERE $k^4$ | $-0.185$ | $0.46$ | GBS $-0.53$ | **VBS $-0.23$** |
| `2312.02925` 3-pt $k^0$ | $-0.07$ | $0.00$ | GBS $-0.07$ | VBS $-16.48$ (past $2\pi$ LHC) |
| `2312.02925` 3-pt $k^2$ | $-0.28$ | $0.37$ | GBS $-1.24$ | GBS $-0.04$ |
| `2602.02176` EFT1 (4+0) | $-0.27$ | $0.41$ | GBS $-1.16$ | GBS $-0.02$ |
| `2602.02176` EFT1 (4+4) | $-0.33$ | $0.39$ | GBS $-1.77$ | GBS $-0.30$ |
| `2602.02176` EFT2 (9+5) | $-0.23$ | $0.37$ | GBS $-0.82$ | **VBS $-0.03$** |
| `2610.38750` IA/IIA | $-0.45$ | $0.39$ | GBS $-3.51$ | GBS $-1.69$ |
| `2610.38750` IB/IIB | $-0.26$ | $0.39$ | GBS $-1.07$ | GBS $-0.004$ |
| `2404.08109` (zr) | $-1.64$ | $0.00$ | GBS $-37.96$ | GBS $-35.74$ |
| `2501.16188` BO | $+6.04$ | $0.88$ | deep VBS | deep VBS |
| BO 2-anchor Gauss ($-100, -0.9$) | $-0.001$ | $1.13$ | GBS $-1.4\times 10^{-5}$ | **VBS $-1.68$** |
| BO 2-anchor Yukawa ($-100, -0.9$) | $-0.016$ | $2.14$ | GBS $-0.004$ | **VBS $-0.36$** |
| BO 2-anchor Gauss ($-76, -0.36$) | $+0.090$ | $1.40$ | VBS $-0.10$ | **VBS $-2.44$** |

(For `2312.02925` 3-pt $k^0$, the mapped virtual pole at $-16.48\text{ MeV}$ lies beyond the physical $2\pi$ LHC at $-7.07\text{ MeV}$, reflecting the breakdown of zero-range ERE far from threshold. For `2610.38750`, the entries $1/a_0=-0.45\text{ fm}^{-1}$ [$-3.51\text{ MeV}$ vs $\sim -3.0\text{ MeV}$ in Models IA/IIA; $-0.42\text{ fm}^{-1}$ matches $-3.01\text{ MeV}$] and $-0.26\text{ fm}^{-1}$ [$-1.07\text{ MeV}$ for Models IB/IIB] are approximate ERE matches at $r_0=0.39\text{ fm}$ rather than values printed directly in `arXiv:2610.38750`.)

**Monte Carlo GBS$\to$VBS probability collapse ($N=20,000$, seed `12345`).** Note that this IB MC uses Table I correlations for `2312.02925` without the FV subthreshold root filter (shifting iso GBS from $88.1\%$ to $88.7\%$), and treats `2602.02176` $(1/a_0, r_0)$ uncertainties as independent Gaussians with symmetrized systematic errors ($\sigma_{\rm sys}=0.245\text{ fm}^{-1}$ for EFT1, $0.07\text{ fm}^{-1}$ for EFT2):

| Source | $I=1$ setting | Isospin-limit GBS | Physical IB GBS | Physical IB VBS |
|---|---|---:|---:|---:|
| `2312.02925` | $V_1=0$ | $88.7\%$ | $34.9\%$ | $65.1\%$ |
| `2312.02925` | $V_1>0$ rep ($a_s=0.30\text{ fm}$) | $88.7\%$ | $29.1\%$ | $70.9\%$ |
| `2312.02925` | $V_1>0$ rep ($a_s=0.40\text{ fm}$) | $88.7\%$ | $27.2\%$ | $72.8\%$ |
| `2312.02925` | $V_1<0$ attr ($a_s=-0.30\text{ fm}$) | $88.7\%$ | $40.0\%$ | $60.0\%$ |
| `2602.02176` EFT1(4+4) stat | $V_1=0$ | $100.0\%$ | $78.1\%$ | $21.9\%$ |
| `2602.02176` EFT1(4+4) tot | $V_1=0$ | $89.3\%$ | $61.2\%$ | $38.8\%$ |
| `2602.02176` EFT2(9+5) stat | $V_1=0$ | $97.4\%$ | $42.0\%$ | $58.0\%$ |
| `2602.02176` EFT2(9+5) tot | $V_1=0$ | $95.1\%$ | $43.5\%$ | $56.5\%$ |

Finally, the electromagnetic Coulomb scale for $B^- D^+$ is $a_{\rm Bohr}=19.58\text{ fm}$ and $E_{\rm Bohr}=36.76\text{ keV}$ ($0.82\%$ of $\Delta_{\rm IB}=4.51\text{ MeV}$), confirming that strong-isospin threshold splitting dominates over Coulomb attraction at this level.

---

## 5. Weakest Steps, Open Questions, and Reproduction

### Weakest steps and limitations
1. **No new lattice ensembles.** The core first-principles QCD pole position at physical $m_\pi$, continuum $a\to 0$, and $L\to\infty$ remains open; resolving `arXiv:2312.02925` vs `arXiv:2404.08109` decisively requires multi-spacing, lighter-pion Lüscher (or HAL QCD) simulations with a common symmetric operator basis.
2. **Missing off-diagonal covariance in `arXiv:2312.02925` conformal fits and `arXiv:2404.08109` $M_{ps}=3\text{ GeV}$ check.** Because full data covariances are unpublished, our conformal $w^2$ fit and Table I check at $M_{ps}=3\text{ GeV}$ use diagonal errors only; similarly, `2602.02176` MC uses independent symmetrized Gaussians.
3. **BO tail mismatch and HQFS breaking.** Matching both $T_{bb}$ and $T_{cc}$ with a flavor-blind two-parameter $V_5(r)$ deepens the medium/long-range tail relative to `arXiv:1510.03441` and inflates $r_0$ above `arXiv:2312.02925`'s $0.46(16)\text{ fm}$. If $\mathcal{O}(\Lambda_{\rm QCD}/m_c)$ HQFS breaking significantly alters $T_{cc}$ relative to $T_{bb}$, the two-anchor BO calibration becomes a qualitative benchmark rather than a rigid bound.
4. **Qualitative systematic-bias hypothesis.** Observing that `arXiv:2404.08109`'s asymmetric correlators approach from below suggests a plausible negative-shift risk, but does not by itself prove the magnitude of bias without re-analyzing the original gauge configurations with symmetric matrices.
5. **Unmeasured $I=1$ $B\bar{D}$ interaction.** Our phase boundary parameterizes $a_s^{I=1}$ across plausible repulsive and weakly attractive values (motivated by repulsive $I=1$ $DD^*$ in `arXiv:2411.06266`); a direct lattice determination of $I=1$ $B\bar{D}$ scattering would remove this residual parameter.

### Reproduction command
All three scripts depend only on `numpy` and `scipy` plus the committed `data/radhakrishnan_2024_extracted.json`, require 1 CPU core and $<4\text{ GB}$ RAM, and reproduce all JSON outputs in `submission/PC-003701/data/` in $\sim 400\text{ s}$ total:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=./.tmp/PC-003701 bash -c \
  'python3 submission/PC-003701/analyze_lattice_reconciliation.py && \
   python3 submission/PC-003701/analyze_isospin_breaking.py && \
   python3 submission/PC-003701/analyze_bo_model.py'
```
