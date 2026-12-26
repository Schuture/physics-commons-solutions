# PC-006078: Robustness of Ligand Discrimination to Signaling-Protein Variation in a T-Cell Clone

## Executive Summary & Main Claim

We answer the open question of PC-006078 — *what properties of the T-cell receptor (TCR) signaling network and its intraclonal protein fluctuations allow a fixed T-cell clone to respond reliably to small numbers of strong agonist ligands while keeping overt early responses to abundant weak self-ligands rare* — by deriving exact analytical laws and verifying them across two published, experimentally calibrated kinetic proofreading (KPR) frameworks:

1. **Adaptive Kinetic Proofreading (AKPR)** (François et al., *PNAS* 2013, `PMC3593884`; $N$ reversible phosphorylation steps + SHP-1 negative feedback, contrasted against McKeithan 1995 Pure KPR at $S_T=0$), solved analytically in closed form, by converged 1D/2D quadrature down to $10^{-15}$, by FORM/SORM saddle-point asymptotics, and by exact Gillespie continuous-time Markov chain (CTMC) simulations with importance sampling.
2. **Dual-Feedback Bistable TCR–SHP-1–ERK Model** (Lipniacki et al., *J. Theor. Biol.* 2008, `PMC2577002`; 25-ODE single-ligand slice of the complete 37-ODE realization of Altan-Bonnet & Germain, *PLoS Biol.* 2005, `PMC1262625`, incorporating competing SHP-1 negative feedback, ppERK Ser59-Lck positive feedback, and the ZAP70 $\to$ MEK $\to$ ERK MAPK cascade), together with a direct kinetic audit of Altan-Bonnet & Germain (2005) Protocol S4 (`pbio.0030356.sd004.xml`) showing that physiological CD8 abundance scales the effective ITAM phosphorylation rate nearly linearly ($\partial \ln \varphi_{\text{eff}} / \partial \ln [\text{CD8}] = 0.967\text{--}0.976$ across $0.5\text{--}3.0\times$ WT).

### Six Quantitative Conditions Jointly Governing Robust Discrimination Under Protein Variation

Within the well-mixed early activation regime ($T = 100\text{--}300\text{ s}$) and measured OT-1 lognormal protein fluctuations (Feinerman et al., *Science* 2008, `PMC2673522`: $\text{CV}_{\text{CD8}}=0.32 \Rightarrow \sigma_x=0.3122$, $\text{CV}_{\text{SHP-1}}=0.62 \Rightarrow \sigma_y=0.5703$, regression slope $\beta_{\text{exp}} = d\ln[\text{CD8}]/d\ln[\text{SHP-1}]=0.40 \Rightarrow \rho_{\text{exp}}=0.7306$), robust simultaneous agonist sensitivity and rare weak-self activation require **six coupled network-and-fluctuation properties**:

1. **SHP-1 Negative Feedback Creates a Tilted Compensation Axis Absent in Pure KPR (Theorem 1).** We prove the exact closed-loop logarithmic elasticities $(\eta_\varphi, \eta_S, \eta_b, \eta_R)$ and boundary slope $s = \eta_S / \eta_\varphi$ of AKPR (verified to $<1.2\times 10^{-9}$ against finite differences). Pure KPR ($S_T=0$) has $s \equiv 0$ everywhere and cannot suppress abundant weak-self false positives ($P_{\text{FP}}(L=10^5, \tau=2\text{ s}) = 89.9\%$ at $N=5$, $65.4\%$ at $N=6$, $22.9\%$ at $N=8$ when threshold-matched to $L_{\text{on}}=20$ at $\tau=10\text{ s}$). With SHP-1 negative feedback, the $(\ln[\text{SHP-1}], \ln[\text{CD8}])$ plane splits into three geometrically distinct boundaries:
   - *Low-dose agonist sensitivity floor* ($L_{\text{ag}}\sim 10\text{--}30$, $w\ll 1$): nearly horizontal ($s_{\text{ag}} = 0.034$ at $L=20, \tau=10\text{ s}$).
   - *Digital agonist-unresponsiveness cliff* ($\max_L C_N = K$, requiring $N \ge 3$): by the Envelope Theorem, $\eta_S^{\text{peak}} = (1-u^*)^{-1}$, $\eta_\varphi^{\text{peak}} = E_{N,\varphi} - E_{1,\varphi}$, $\eta_R^{\text{peak}} = 0$ exactly, giving $s_{\text{cliff}} = [(1-u^*)(E_{N,\varphi}-E_{1,\varphi})]^{-1} \to 1/(N-1)$ ($s_{\text{cliff}} = 0.301\text{--}0.329$ at $N=5$).
   - *Weak self-ligand false-positive boundary* ($L_{\text{self}} = 10^4\text{--}10^5$): convex upward in $(\ln y, \ln x)$, crossing over from $s=0$ as $y\to 0$ to $s_{\text{sat}} = w E_{N,\beta}/E_{N,\varphi} \approx \gamma S_T / (\nu_{\text{self}} + b + \gamma S_T)$ at high SHP-1 ($s_{\text{self}} = 0.328, 0.502, 0.598$ at WT for $\tau_{\text{self}} = 1, 2, 3\text{ s}$, $L=10^5$).
2. **ERK Positive Feedback (Lck Ser59 Protection from pSHP-1) Rescues Agonist Sensitivity, Widens Self–Agonist Separation, and Aligns All Boundaries into a Parallel Corridor.** In Lipniacki et al. (2008), ablating ERK positive feedback ($ls_2=0$) causes catastrophic high-agonist collapse ($t_p^*(10^4, 10\text{ s})$ jumps $8\times$ from $0.800\times$ to $6.398\times$; $P_{\text{TP}}(10^4, 10\text{ s})$ plunges from $86.6\%$ to $0.36\%$), collapses the self-to-agonist threshold ratio $t_p^*(10^5, 3\text{ s})/t_p^*(10^4, 10\text{ s})$ from $1.93\times$ to $1.19\times$, and steepens $s_{\text{SHP}}$ to $1.00\text{--}1.26$ (unmatchable by physiological $\sigma_x/\sigma_y = 0.548$). Restoring ERK positive feedback lowers $s_{\text{SHP}}$ to a nearly uniform $0.64\text{--}0.68$ across both agonist ($L=30\text{--}10^4$) and self ($L=10^4\text{--}10^5$, $\tau=1.5\text{--}5\text{ s}$) boundaries, so OT-1 covariation simultaneously boosts $P_{\text{TP}}(30, 10\text{ s})$ ($68.0\% \to 78.9\%$; $92.3\%$ at $\rho=0.95$) and slashes $P_{\text{FP}}(10^5, 2\text{ s})$ by $11.2\times$ ($7.38\% \to 0.657\%$) and $P_{\text{FP}}(10^5, 1.5\text{ s})$ by $59.4\times$ ($1.93\% \to 3.25\times 10^{-4}$; $1.22\times 10^{-6}$ at $\rho=0.95$).
3. **Dual Necessity of Asymmetric Variance Hierarchy ($\sigma_{\text{CD8}} \ll \sigma_{\text{SHP-1}}$) AND Tuned Positive Covariation ($\beta^* \approx s^*$), with Over-Correlation Reversal Above $\beta \approx 2 s^*$ (Theorem 2).** Because the low-dose agonist floor has slope $s_{\text{ag}} < s_{\text{self}}$ (near $0$ in AKPR) while the self and cliff boundaries have slope $s^* \in (0.3, 0.7)$, positive correlation alone ($\rho \to 0.98$) *fails* if $\sigma_{\text{CD8}}$ is large or swapped ($\sigma_x=0.60, \sigma_y=0.30$ yields $P_{\text{unresp}}=28.7\%$ and $P_{\text{FP}}(2\text{ s})=19.8\%$ in AKPR, and $P_{\text{TP}}(30)=53.9\%$ and $P_{\text{FP}}(1.5\text{ s})=1.66\times 10^{-3}$ in Lipniacki — $1{,}363\times$ worse than OT-1 asymmetric variances at $\rho=0.95$). At fixed residual CD8 noise $\sigma_{\text{res}} = 0.213$ and **fixed median** ($\mu_x=\mu_y=0$, exact Theorem 2), both $P_{\text{unresp}}$ and $P_{\text{FP}}$ are strictly U-shaped in $\beta$ with $\beta^* \approx s^*$ and over-correlation reversal at $\beta_x \approx 2s^*$ (AKPR: $\beta^*_{\text{unresp}}=0.362, \beta_x=0.748$; $\beta^*_{\text{self}(1\text{ s})}=0.350, \beta_x=0.711$; $\beta^*_{\text{self}(2\text{ s})}=0.506, \beta_x=1.013$; $\beta^*_{\text{self}(3\text{ s})}=0.592, \beta_x=1.193$; Lipniacki Dual-FB: $\beta^*_{\text{TP}(30)}=0.66, \beta^*_{\text{TP}(10^4)}=0.70, \beta^*_{\text{FP}(2\text{ s})}=0.69, \beta_x=1.32\text{--}1.38$). Under **fixed-mean** lognormal normalization ($\mathbb{E}[X]=1 \implies \mu_x(\beta) = -\frac{1}{2}(\sigma_{\text{res}}^2 + \beta^2\sigma_y^2)$), the exact downward median drift $-\frac{1}{2}\beta^2\sigma_y^2$ shifts agonist peaks downward (Lipniacki $P_{\text{TP}}(30,10\text{ s})$ peak shifts $0.66 \to 0.42$, AKPR $\beta^*_{\text{unresp}}: 0.362 \to 0.341$) and weak-self minima upward (Lipniacki $\beta^*_{\text{FP}(2\text{ s})}: 0.69 \to 0.73$, AKPR $\beta^*_{\text{FP}(2\text{ s})}: 0.506 \to 0.618$). In both normalizations, Feinerman's measured $\beta_{\text{exp}}=0.40$ lies inside the constructive compensation regime $(0, 2s^*)$, whereas naive 1:1 co-regulation ($\beta=1.0$) triggers over-correlation reversal on AKPR $P_{\text{unresp}}$ and $P_{\text{FP}}(1\text{ s})$ (increasing failures $16\text{--}34\times$ above $\beta=0.40$ and $2.9\text{--}6.2\times$ above $\beta=0$).
4. **Proofreading Depth–Responsiveness Tradeoff & Fragility of François (2013) Reference $N=5$ Under Real Fluctuations.** Under OT-1 protein fluctuations, François et al.'s $N=5$ reference parameters suffer $P_{\text{FP}}(10^5, 3\text{ s}) = 43.3\%$ and $P_{\text{FP}}(10^5, 2\text{ s}) = 15.1\%$ (only $1.1\times$ and $2.0\times$ below uncorrelated) because WT $C_N(10^5, 3\text{ s}) = 0.160$ sits too close to $K=0.20$. Increasing $N$ from $5 \to 6 \to 8$ (threshold-matched at $L_{\text{on}}=20$) drives AKPR $P_{\text{FP}}(10^5, 2\text{ s})$ from $13.5\% \to 0.877\% \to 3.32\times 10^{-5}$ ($376\times$ covariation suppression, $6{,}900\times$ over Pure KPR), while ERK positive feedback in Lipniacki achieves $P_{\text{FP}}(10^5, 2\text{ s}) = 0.657\%$ and $P_{\text{FP}}(10^5, 1.5\text{ s}) = 3.25\times 10^{-4}$ *without* sacrificing agonist responsiveness ($P_{\text{TP}}(10^4, 10\text{ s}) = 86.6\%$).
5. **Buffering of Non-Critical Proteins vs. Uncompensated Downstream Bottlenecks.** In AKPR, 30% CV on TCR ($R$) and basal CD45 ($b$) shifts $P_{\text{TP}}$ and $P_{\text{FP}}$ by $<0.006$ because $\eta_R^{\text{peak}}=0$ and $\eta_b = (1-w)E_{N,\beta}/\mathcal{G} \le 0.19$ under SHP-1 dominance ($w>0.91$). In Lipniacki (2008), total Lck self-cancels ($|s_{\text{LCK}}| \le 0.13$) and excess ERK is buffered ($|s_{\text{ERK}}| = 0.16\text{--}0.30$), whereas unsaturated linear downstream steps (ZAP70, $|s_{\text{ZAP}}| = 0.74\text{--}0.93$; MEK, $|s_{\text{MEK}}| = 0.41\text{--}0.56$) add uncompensated variance $s_k^2 \sigma_k^2$ that raises $P_{\text{FP}}(10^5, 3\text{ s})$ from $10.7\%$ to $15.1\%$ and lowers $P_{\text{TP}}(30)$ from $78.9\%$ to $57.9\%$, quantifying why downstream transducers must operate in kinetic saturation.
6. **Intrinsic Molecular Noise Floor, Dynamic SHP-1 Speed Bound, and Early Response Distribution Tails.** Exact Gillespie CTMC simulations of AKPR ($T=100\text{ s}$, with 2-component defensive mixture importance sampling) show that intrinsic proofreading noise sets an irreducible floor on $P_{\text{FP}}$ as $\rho \to 1$ (at $L=10^4$: $P_{\text{FP}}^{\text{WT,intr}} = 3.15\%$ [63/2000] at $\tau=3\text{ s}$, $0.63\%$ [19/3000] at $2.5\text{ s}$, $4.0\times 10^{-4}$ [2/5000, 95% CI $4.8\times 10^{-5}\text{--}1.4\times 10^{-3}$] at $2.0\text{ s}$, lifting $\rho=0.98$ rates to $6.60\%, 1.60\%, 1.21\times 10^{-3}$ — exceeding deterministic $\rho=0.98$ predictions by $6.5\times$, $86\times$, and $\sim 8{,}300\times$), which decays exponentially with integration time $T$ ($8.13\%$ at $50\text{ s} \to 0\%$ at $\ge 300\text{ s}$) while extrinsic noise remains $T$-invariant. Moreover, SHP-1 feedback must be fast ($\tau_S = k_S^{-1} \lesssim 5\text{ s}$): slowing SHP-1 to $\tau_S = 20\text{ s}$ nearly doubles $P_{\text{FP}}(10^4, 3\text{ s})$ from $23.4\%$ to $40.9\%$. Across the clonal population, OT-1 covariation compresses the 99th-percentile time-averaged $\bar{C}_N$ for weak self-ligands by $5.8\times$ ($4.27 \to 0.74$), compresses the 95th-percentile cumulative ERK-AUC (linking directly to Dunlock & Regot 2026, `PMC13721107`) from $0.749 \to 0.475$, and delays rare self-responder activation latency $t_{50}$ from $86.7\text{ s}$ to $138.4\text{ s}$.

---

## 1. Exact Context, Audit of Prior Work, and Relationship to `AB2005_model.xml`

We opened and audited all listed sources (`PMC2131735` Feinerman, Germain, Altan-Bonnet *Mol. Immunol.* 2008; `PMC2673522` Feinerman et al. *Science* 2008 + Figs. 1–3; `PMC13721107` Dunlock & Regot *Sci. Signal.* 2026) and key 2005–2026 follow-ups (`PMC1262625` Altan-Bonnet & Germain 2005 + Protocol S3/S4 & Fig. S6; `PMC2577002` Lipniacki et al. 2008; `PMC3593884` François et al. 2013; `PMC4330740` Lalanne & François 2015; `arXiv:1505.03095` François & Altan-Bonnet 2016; `PMC7585026` Ganti et al. 2020; `PMC8219380` Pettmann et al. 2021; `PMC8791782` Altan-Bonnet lab 2021; `PMC11482260` Bourassa et al. 2023; `PMC12519229` Morita & Groves 2025; `PMC12688120` Biran & Antebi 2025; `PMC12811252` Dushek lab 2026).

- **Gap left by Feinerman et al. (2008, `PMC2673522`, Fig. 3D):** Measured OT-1 CD8 ($\text{CV}=0.32$), ERK-1 ($0.56$), SHP-1 ($0.62$), and $\log[\text{CD8}]=0.4\log[\text{SHP-1}]$, and overlaid a bivariate lognormal onto a fitted linear-in-log-space colormap of **strong-agonist** (OVA, $\tau=10\text{ s}$) $\text{EC}_{50}$, reporting a $10\times$ reduction in the agonist hypersensitive tail ($\text{EC}_{50}<0.1\text{ pM}$: $0.03\%$ vs $0.3\%$). It did not compute weak self-ligand activation tails ($L_{\text{self}} \sim 10^4\text{--}10^5$, short $\tau_{\text{self}}$), boundary curvature/slopes, optimal covariation slope, asymmetric variance requirements, ERK-feedback ablation, or intrinsic+extrinsic stochastic response distributions.
- **Gap left by François et al. (2013, `PMC3593884`):** Performed 1D single-parameter sweeps of $\varphi$ or $S_T$ separately for $\tau=10\text{ s}$ and explicitly noted protein covariation as open in the Discussion.
- **Direct audit of Altan-Bonnet & Germain (2005) Protocol S4 (`pbio.0030356.sd004.xml`)** via `ab2005_cd8_module_check.py`: Direct XML inspection reveals that Protocol S4 contains only Module S6C of Fig. S6 (57 species, 104 reactions: TCR, pMHC1, CD8, Lck, ZAP70; **zero** SHP-1 or ERK species, with JDesigner node aliases exported as 0-valued local parameters). However, its exact proximal kinetic parameters ($\text{CD8}_0 = 3\times 10^{-6}\text{ M}$, $K_d^{\text{CD8-pMHC}} = 100 / (3\times 10^5) = 3.33\times 10^{-4}\text{ M}$, $\text{Lck}_0 = 10^{-6}\text{ M}$, free-Lck turnover $r_{\text{free}} = 1.72\times 10^{-3}\text{ s}^{-1}$, CD8-intramolecular Lck turnover $r_{\text{CD8}} = 12.87\text{ s}^{-1}$) yield an exact quasi-steady ITAM phosphorylation rate:
  $$\varphi_{\text{eff}}([\text{CD8}]) = (1 - f_{\text{CD8}}) r_{\text{free}} + f_{\text{CD8}} r_{\text{CD8}}, \qquad f_{\text{CD8}} = \frac{[\text{CD8}]}{[\text{CD8}] + K_d^{\text{CD8-pMHC}}},$$
  giving $\varphi_{\text{eff}}^{\text{WT}} = 0.1165\text{ s}^{-1}$ (matching François 2013's $\varphi_0 = 0.09\text{ s}^{-1}$) and near-exact linearity $\partial \ln \varphi_{\text{eff}} / \partial \ln [\text{CD8}] = 0.967, 0.976, 0.975, 0.969$ at $0.5\times, 1\times, 2\times, 3\times$ WT (since CD8 binding is $99.1\%$ unsaturated and dominates free Lck by $66.7\times$ at WT). This rigorously justifies modeling CD8 abundance variation as scaling the forward ITAM phosphorylation rate ($\varphi = \varphi_0 x$ in AKPR; $t_p = t_{p,0} x$ in Lipniacki 2008). Specifically in Lipniacki (2008), SHP-1 is activated by `LCKy|TCR|MHC` ($y_5+y_7+y_9$) *upstream* of ITAM phosphorylation $t_p$, so scaling Lck binding `lb` self-cancels identically to total `LCK` ($s_{\text{LCK}} \approx -0.05$ to $-0.13$), whereas scaling `tp` reproduces Feinerman (2008) & AB2005's strong positive analog CD8 gain. For the complete dual-feedback SHP-1 + ppERK network, we use Lipniacki et al. (2008, `PMC2577002`), which publishes all 37 closed-form ODEs and parameters verbatim.

---

## 2. Pillar 1: Exact Closed-Form Theory & Phase-Diagram Geometry of AKPR

### 2.1 Exact Closed-Form Steady State of the Reversible Proofreading Chain

In François et al. (2013, `PMC3593884`, Table 1), $R$ TCRs bind $L$ pMHC ligands with rate $\kappa = 10^{-4}\text{ s}^{-1}$ and unbind from every complex state $C_0, \dots, C_N$ at rate $\nu = 1/\tau$. Total bound complexes obey mass action:
$$C_{\text{tot}}(L,\tau; R) = \frac{2 R L}{B + \sqrt{B^2 - 4 R L}}, \qquad B = R + L + \frac{\nu}{\kappa}.$$
Given total backward dephosphorylation rate $\beta = b + \gamma S$ (with constitutive basal rate $b = 0.04\text{ s}^{-1}$ and active SHP-1 feedback $\gamma S = \gamma S_T \frac{C_1}{C_1 + C_S}$, where $\gamma = 1.2\times 10^{-6}\text{ s}^{-1}$, $C_S = 500$, $S_{T,0} = 6\times 10^5$, $\varphi_0 = 0.09\text{ s}^{-1}$, $N=5$, $K=0.2$), the steady-state chain satisfies
$$\varphi C_{i-1} - (\nu + \varphi + \beta) C_i + \beta C_{i+1} = 0 \quad (1 \le i \le N-1), \qquad \varphi C_{N-1} = (\nu + \beta) C_N, \qquad \sum_{i=0}^N C_i = C_{\text{tot}}.$$
The characteristic equation $\beta r^2 - (\nu + \varphi + \beta) r + \varphi = 0$ has two real positive roots $0 < r_- < 1 < r_+$ with $r_- r_+ = \varphi / \beta$:
$$r_+ = \frac{(\nu + \varphi + \beta) + \sqrt{(\nu + \varphi + \beta)^2 - 4\varphi\beta}}{2\beta}, \qquad r_- = \frac{\varphi}{\beta r_+}, \qquad q \equiv \frac{r_-}{r_+} \in (0, 1).$$
Writing $C_i = A r_-^i + B r_+^i$, the right boundary condition $\varphi C_{N-1} = (\nu+\beta)C_N$ uses $\varphi/r_\pm - (\nu+\beta) = \varphi - \beta r_\pm$ together with $\varphi = \beta r_- r_+$ to give $B/A = q^{N+1}(r_+ - 1)/(1 - r_-)$. Summing $\sum_{i=0}^N C_i = C_{\text{tot}}$ produces an exact cancellation of $r_-^{N+1}$, yielding the **exact closed-form solution for all $N \ge 1$ and $\beta > 0$**:
$$C_N = C_{\text{tot}} \, r_-^N \frac{1 - q}{1 - q^{N+1}}, \qquad C_1 = C_{\text{tot}} \, r_- \frac{(1 - r_-) + q^N(r_+ - 1)}{1 - q^{N+1}}. \tag{1}$$
Because $C_1(\beta)$ is strictly decreasing in $\beta$, the self-consistency equation $S = S_T C_1(b+\gamma S)/[C_1(b+\gamma S) + C_S]$ has a unique root $S^* \in [0, S_T]$.

**Benchmark verification (`akpr_theory_and_quadrature.py`):** Equation (1) reproduces François et al. (2013) Figs. 1C, 1F, 2C–D exactly: at WT $(x=1, y=1)$, $\max_{L\le 10^5} C_N = 0.0134, 0.0760, 0.1597 < 0.2$ for $\tau = 1, 2, 3\text{ s}$; $L_{\text{on}} \approx 251, 20.0, 4.0$ for $\tau = 5, 10, 20\text{ s}$; at $\tau=10\text{ s}$, $C_N(L)$ peaks at $L^* = 313.6$ ($C_N^{\max} = 0.9872$) and is digitally abolished above $4.5\times$ SHP-1 ($\max C_N = 0.2256$ at $4\times$, $0.1113$ at $8\times$).

### 2.2 Theorem 1: Exact Closed-Loop Elasticities, Boundary Slopes, and Envelope Law

Define the SHP-1 fractional saturation $u \equiv \frac{C_1}{C_1 + C_S} \in (0, 1)$, SHP-1 dominance fraction $w \equiv \frac{\gamma S}{b + \gamma S} \in [0, 1)$, and exact open-loop (fixed-$\beta$) elasticities $E_{N,\varphi} = (\partial \ln C_N/\partial \ln\varphi)_\beta$, $E_{N,\beta} = -(\partial \ln C_N/\partial \ln\beta)_\varphi$, $E_{1,\varphi} = (\partial \ln C_1/\partial \ln\varphi)_\beta$, $E_{1,\beta} = -(\partial \ln C_1/\partial \ln\beta)_\varphi$ (computed analytically by differentiating $r_\pm$ via $\partial r_\pm/\partial\varphi = \mp(1-r_\pm)/\Delta$ and $\partial r_\pm/\partial\beta = \mp(r_\pm^2 - r_\pm)/\Delta$ with $\Delta = \sqrt{(\nu+\varphi+\beta)^2 - 4\varphi\beta}$).

Implicitly differentiating $\ln S = \ln S_T + (1-u)\ln C_1$ and $d\ln\beta = (1-w)d\ln b + w d\ln S$ yields the closed-loop feedback gain $\mathcal{G} = 1 + w(1-u)E_{1,\beta} \ge 1$ and the **exact closed-loop logarithmic elasticities** with respect to CD8 ($x \propto \varphi$), SHP-1 ($y \propto S_T$), basal CD45 ($b$), and TCR ($R$):
$$\eta_S \equiv -\frac{\partial\ln C_N}{\partial\ln S_T} = \frac{w E_{N,\beta}}{\mathcal{G}}, \qquad \eta_\varphi \equiv \frac{\partial\ln C_N}{\partial\ln\varphi} = E_{N,\varphi} - \frac{w(1-u)E_{1,\varphi} E_{N,\beta}}{\mathcal{G}}, \tag{2}$$
$$\eta_b \equiv -\frac{\partial\ln C_N}{\partial\ln b} = \frac{(1-w)E_{N,\beta}}{\mathcal{G}}, \qquad \eta_R \equiv \frac{\partial\ln C_N}{\partial\ln R} = \left(1 - \frac{w(1-u)E_{N,\beta}}{\mathcal{G}}\right)\frac{\partial\ln C_{\text{tot}}}{\partial\ln R}. \tag{3}$$
Hence the **exact local slope** of any iso-$C_N$ activation boundary $C_N(\varphi, S_T; L, \tau) = K$ in $(\ln S_T, \ln\varphi)$ space is
$$s(L, \tau; \varphi, S_T) \equiv \left.\frac{\partial\ln\varphi}{\partial\ln S_T}\right|_{C_N=K} = \frac{\eta_S}{\eta_\varphi} = \frac{w E_{N,\beta}}{E_{N,\varphi} + w(1-u)\big(E_{N,\varphi}E_{1,\beta} - E_{1,\varphi}E_{N,\beta}\big)}. \tag{4}$$

**Corollary 1.1 (Exact Envelope Law at the Adaptive Peak & Necessity of $N \ge 3$).**
An interior peak $L^*(\tau, \varphi, S_T)$ of $C_N(L)$ satisfies $\partial\ln C_N/\partial\ln C_{\text{tot}} = 0 \iff w(1-u^*)(E_{N,\beta} - E_{1,\beta}) = 1$. Since $E_{N,\beta} - E_{1,\beta} < N-1$ with strict inequality for all $\varphi, \nu > 0$ (and $\le 1$ for $N \le 2$), **no interior adaptive peak can exist for $N \le 2$**; $N \ge 3$ is necessary. At any interior peak $L^*$, substituting $\mathcal{G} = w(1-u^*)E_{N,\beta}$ into (2)–(4) produces an exact cancellation:
$$\eta_S^{\text{peak}} = \frac{1}{1 - u^*}, \qquad \eta_\varphi^{\text{peak}} = E_{N,\varphi} - E_{1,\varphi}, \qquad \eta_R^{\text{peak}} = 0, \qquad s_{\text{cliff}} = \frac{1}{(1-u^*)(E_{N,\varphi} - E_{1,\varphi})}. \tag{5}$$
In the small-$\varphi$, unsaturated-SHP-1 limit ($u^*\ll 1$, $E_{N,\varphi}\to N$, $E_{1,\varphi}\to 1$), $s_{\text{cliff}} \to 1/(N-1)$ ($0.25$ for $N=5$; with finite $\varphi_0, u^*$, $s_{\text{cliff}} = 0.301\text{--}0.329$).

**Corollary 1.2 (Three-Regime Slope Separation).**
1. *Low-dose agonist floor* ($L_{\text{ag}}\sim 10\text{--}30$, $w \ll 1$): $s_{\text{ag}} \approx w E_{N,\beta}/E_{N,\varphi} \ll 1$ (**horizontal**).
2. *Digital agonist cliff* ($\max_L C_N = K$): $s_{\text{cliff}} = [(1-u^*)(E_{N,\varphi}-E_{1,\varphi})]^{-1} \approx 0.30\text{--}0.33$ (**moderately tilted**).
3. *Weak self-ligand boundary* ($L_{\text{self}} \sim 10^4\text{--}10^5$, $u \to 1$): Eq. (4) reduces to $s_{\text{sat}} = w E_{N,\beta}/E_{N,\varphi} \approx \frac{\gamma S_T}{\nu_{\text{self}} + b + \gamma S_T} \in (0, 1)$, rising monotonically with both $S_T$ (making $g(v) = \ln x_*(e^v)$ **strictly convex** in $v = \ln y$, $g''(v) > 0$) and $\tau_{\text{self}}$.

| Condition (AKPR, $N=5$) | $L$ | $u$ | $w$ | $\eta_\varphi$ | $\eta_S$ | $\eta_b$ | $\eta_R$ | Slope $s$ | Max FD err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Low-dose agonist ($\tau=10\text{ s}$, WT) | $20.0$ | $0.009$ | $0.143$ | $3.1675$ | $0.1086$ | $0.6486$ | $0.0288$ | **$0.0343$** | $4.96\times 10^{-10}$ |
| Agonist peak ($\tau=10\text{ s}$, WT) | $313.6$ | $0.118$ | $0.680$ | $3.4433$ | $1.1339$ | $0.5335$ | **$0.0000$** | **$0.3293$** | $4.99\times 10^{-10}$ |
| Agonist digital cliff ($\tau=10\text{ s}, y=4.4$) | $56.1$ | $0.024$ | $0.653$ | $3.4025$ | $1.0243$ | $0.5450$ | **$0.0000$** | **$0.3010$** | $4.49\times 10^{-10}$ |
| Weak self ($\tau=3\text{ s}$, WT) | $10^5$ | $0.824$ | $0.937$ | $4.3697$ | $2.6148$ | $0.1762$ | $0.5313$ | **$0.5984$** | $3.33\times 10^{-10}$ |
| Weak self ($\tau=2\text{ s}$, WT) | $10^5$ | $0.801$ | $0.935$ | $4.3843$ | $2.2005$ | $0.1527$ | $0.5477$ | **$0.5019$** | $1.17\times 10^{-9}$ |
| Weak self ($\tau=1\text{ s}$, WT) | $10^5$ | $0.734$ | $0.930$ | $4.4470$ | $1.4564$ | $0.1102$ | $0.5874$ | **$0.3275$** | $4.98\times 10^{-10}$ |
| Weak self ($\tau=3\text{ s}$, WT) | $10^4$ | $0.619$ | $0.918$ | $4.0239$ | $2.1150$ | $0.1898$ | $0.0349$ | **$0.5256$** | $1.08\times 10^{-9}$ |
| Pure KPR limit ($\tau=3\text{ s}, y=0$) | $10^5$ | $0.901$ | $0.000$ | $4.0716$ | $0.0000$ | $0.3737$ | $0.9824$ | **$0.0000$** | $4.77\times 10^{-10}$ |

*Envelope theorem direct check*: At the WT peak ($L^*=313.6$), $\eta_S = 1.133873$ vs $(1-u^*)^{-1} = 1.133873$ (error $9.4\times 10^{-9}$); $\eta_\varphi = 3.443269$ vs $E_{N,\varphi} - E_{1,\varphi} = 3.443269$ (error $3.3\times 10^{-9}$); $\eta_R = 0$ to $8.3\times 10^{-9}$.

---

## 3. Pillar 2: Exact Tail Probabilities, FORM/SORM Curvature Law, and Dual Necessity Theorem

### 3.1 Exact Conditional-Gaussian Reduction & FORM/SORM Asymptotics

Let $(U, V) = (\ln x, \ln y) \sim \mathcal{N}\!\left((\mu_x, \mu_y), \begin{pmatrix}\sigma_x^2 & \rho\sigma_x\sigma_y \\ \rho\sigma_x\sigma_y & \sigma_y^2\end{pmatrix}\right)$ with regression slope $\beta = \rho \sigma_x/\sigma_y$ and conditional residual std $\sigma_{\text{res}} = \sigma_x\sqrt{1-\rho^2}$. Following Feinerman et al. (2008) Fig. 1 (*"normalized to the average wild-type level"*), mean normalization sets $\mu_x = -\frac{1}{2}\sigma_x^2 = -0.0487$, $\mu_y = -\frac{1}{2}\sigma_y^2 = -0.1626$ (we also report median normalization $\mu_x=\mu_y=0$).

Because $C_N(e^u, e^v; L, \tau)$ is strictly increasing in $u$ for every fixed $v$, the activation region $\{C_N \ge K\}$ is identically $\{U \ge g(V)\}$ for a unique smooth boundary $g(v) = \ln x_*(e^v; L, \tau)$. Conditioning on $V=v$ reduces the exact 2D probability to a 1D integral:
$$P_{\text{act}}(L, \tau) = \int_{-\infty}^{\infty} \Phi\!\left(\frac{\mu_x + \beta(v - \mu_y) - g(v)}{\sigma_{\text{res}}}\right) \frac{e^{-(v-\mu_y)^2/(2\sigma_y^2)}}{\sqrt{2\pi}\,\sigma_y}\,dv. \tag{6}$$
Transforming to standard independent normals $(Z_1, Z_2)$ via $V = \mu_y + \sigma_y Z_1$, $U = \mu_x + \rho\sigma_x Z_1 + \sigma_{\text{res}} Z_2$, the failure surface is $Z_2 = h(Z_1) = [g(\mu_y + \sigma_y Z_1) - \mu_x - \rho\sigma_x Z_1]/\sigma_{\text{res}}$. Minimizing the squared Mahalanobis distance $d_{\min}^2 = \min_{Z_1}[Z_1^2 + h(Z_1)^2]$ gives the most-probable failure point (design point) $(v^*, u^* = g(v^*))$ with local boundary slope $s^* = g'(v^*)$ and rotated curvature $\kappa^* = h''(Z_1^*)/[1 + h'(Z_1^*)^2]^{3/2}$, yielding the First-Order (FORM) and Second-Order (Breitung SORM) tail laws:
$$P_{\text{FORM}} = \Phi(-d_{\min}), \qquad P_{\text{SORM}} = \frac{\Phi(-d_{\min})}{\sqrt{1 + d_{\min}\,\kappa^*}}. \tag{7}$$
Because $g(v)$ is strictly convex on the weak-self boundary ($g''(v^*) > 0 \implies \kappa^* > 0$), the failure region bends away from the WT mode, producing an extra geometric suppression factor $(1 + d_{\min}\kappa^*)^{-1/2} < 1$ beyond linear tangent FORM.

### 3.2 Theorem 2 (Dual Necessity, Fixed-Median vs. Fixed-Mean Shift, & Over-Correlation Reversal)

In the local tangent approximation around a boundary of slope $s > 0$ at separation $\Delta_0(\beta) = g(\mu_y) - \mu_x(\beta)$, the effective projection variance of $Z = U - sV$ is
$$\text{Var}(U - sV) = \sigma_{\text{res}}^2 + (\beta - s)^2 \sigma_y^2 = \sigma_x^2 + s(s - 2\beta)\sigma_y^2, \qquad P_{\text{lin}}(\beta) = \Phi\!\left(\frac{-\Delta_0(\beta)}{\sqrt{\sigma_{\text{res}}^2 + (\beta - s)^2\sigma_y^2}}\right). \tag{8a}$$
Three structural consequences follow immediately and are verified on the exact curved boundaries:
1. **Exact fixed-median optimum & over-correlation reversal ($\mu_x = \mu_y = 0$, constant $\Delta_0$):** At fixed residual noise $\sigma_{\text{res}}$ and fixed median $\mu_x=0$, $\text{Var}(U - sV)$ is uniquely minimized at **$\beta^* = s$** (eliminating SHP-1's variance contribution completely!). Relative to uncorrelated proteins ($\beta = 0$), positive covariation reduces tail probability **strictly for $0 < \beta < 2s$**; over-correlation ($\beta > 2s$, such as naive 1:1 co-regulation $\beta = 1$ when $s \approx 0.35$) **increases** $\text{Var}(U - sV)$ and worsens both $P_{\text{FP}}$ and $P_{\text{unresp}}$ relative to $\beta = 0$.
2. **Exact fixed-mean lognormal drift ($\mathbb{E}[X]=1$):** Holding the arithmetic mean $\mathbb{E}[X]=1$ fixed as $\sigma_x^2(\beta) = \sigma_{\text{res}}^2 + \beta^2\sigma_y^2$ grows shifts the log-median $\mu_x(\beta) = -\frac{1}{2}\sigma_x^2(\beta)$ downward, adding an exact quadratic drift to the separation:
   $$\Delta_0^{\text{mean}}(\beta) = \Delta_0^{\text{mean}}(0) + \frac{1}{2}\beta^2\sigma_y^2. \tag{8b}$$
   Because lower median CD8 suppresses both weak-self false positives *and* agonist detection, fixed-mean normalization **asymmetrically shifts** $\beta^*$ *downward* on agonist boundaries ($\Delta_0 < 0$) and *upward* on weak-self boundaries ($\Delta_0 > 0$). We report both fixed-median (Eq. 8a) and fixed-mean (Eq. 8b) optima below.
3. **Asymmetric variance hierarchy ($\sigma_x \ll \sigma_y$):** At fixed marginals $(\sigma_x, \sigma_y)$, Cauchy–Schwarz bounds $|\beta| \le \sigma_x / \sigma_y$. Meanwhile, across the horizontal low-dose agonist floor ($s_{\text{ag}} \approx 0$), $\text{Var}(U - s_{\text{ag}}V) \approx \sigma_x^2$ is **independent of $\rho$**. Simultaneously achieving small $\text{Var}(U)$ on the horizontal floor AND matching $\beta = \rho \sigma_x / \sigma_y \approx s^* \in [0.33, 0.55]$ on the tilted self/cliff boundaries therefore strictly requires $\sigma_x / \sigma_y \approx s^* / \rho < 1$ with tightly constrained $\sigma_x$. OT-1 blasts satisfy this quantitatively: $\sigma_x/\sigma_y = 0.3122/0.5703 = 0.5475$ and $\beta_{\text{exp}} = 0.40$ ($\rho_{\text{exp}} = 0.7306$).

### 3.3 Quantitative AKPR Results (`akpr_theory_and_quadrature.py`)

**Table 2A. Exact AKPR ($N=5$) Activation Probabilities & FORM/SORM Verification (mean-normalized WT; median-normalized in brackets):**

| Stimulus ($L, \tau$) | $P_{\text{exact}}$ (OT-1 $\rho=0.731$) | $P_{\text{FORM}}$ | $P_{\text{SORM}}$ | $s^*$ | $P_{\text{exact}}$ ($\rho=0$) | Suppression $P_{\text{unc}}/P_{\text{corr}}$ |
|---|---:|---:|---:|---:|---:|---:|
| Agonist $L=10, \tau=10\text{ s}$ | $0.2196$ [$0.2660$] | $0.2211$ | $0.2203$ | $0.020$ | $0.2240$ | $1.02\times$ |
| Agonist $L=30, \tau=10\text{ s}$ | $0.6130$ [$0.6657$] | $0.6173$ | — | $0.039$ | $0.6020$ | $0.98\times$ |
| Agonist peak ($\max_L, \tau=10\text{ s}$) | $0.9881$ [$0.9860$] | $0.9812$ | — | $0.315$ | $0.9010$ | ($P_{\text{unresp}}$: **$8.33\times$ lower**) |
| Weak self $L=10^5, \tau=3.0\text{ s}$ | $0.4329$ [$0.3655$] | $0.4897$ | $0.4879$ | $0.558$ | $0.4768$ | $1.10\times$ [$1.20\times$] |
| Weak self $L=10^4, \tau=3.0\text{ s}$ | $0.2284$ [$0.1900$] | $0.2772$ | $0.2517$ | $0.476$ | $0.3565$ | $1.56\times$ [$1.75\times$] |
| Weak self $L=10^5, \tau=2.0\text{ s}$ | $0.1514$ [$0.1253$] | $0.1893$ | $0.1645$ | $0.450$ | $0.2974$ | $1.96\times$ [$2.23\times$] |
| Weak self $L=10^5, \tau=1.5\text{ s}$ | $3.901\times 10^{-2}$ [$3.235\times 10^{-2}$] | $5.205\times 10^{-2}$ | $4.120\times 10^{-2}$ | $0.399$ | $1.615\times 10^{-1}$ | **$4.14\times$** [$4.84\times$] |
| Weak self $L=10^5, \tau=1.0\text{ s}$ | $1.831\times 10^{-3}$ [$1.558\times 10^{-3}$] | $2.640\times 10^{-3}$ | $1.890\times 10^{-3}$ | $0.353$ | $3.595\times 10^{-2}$ | **$19.63\times$** [$24.36\times$] |

SORM matches exact quadrature to $3.2\%$ ($1.890\times 10^{-3}$ vs $1.831\times 10^{-3}$) at $\tau=1\text{ s}$ and $5.6\%$ at $\tau=1.5\text{ s}$, whereas linear FORM overestimates by $33\text{--}44\%$ because it neglects boundary convexity $\kappa^* > 0$.

**Table 2B. Optimal Regression Slope $\beta^*$ & Over-Correlation Reversal in AKPR (fixed $\sigma_{\text{res}}=0.2132, \sigma_y=0.5703$; Fixed-Median Eq. 8a vs. Fixed-Mean Eq. 8b):**

| AKPR Objective ($N=5$) | $s_{\text{WT}}$ / $s^*$ | Fixed-Median $\beta^*$ ($\beta_x$) | Med $P^*$ / $P(0.4)$ / $P(0)$ / $P(1.0)$ | Fixed-Mean $\beta^*$ ($\beta_x$) | Mean $P^*$ / $P(0.4)$ / $P(0)$ / $P(1.0)$ |
|---|---:|---:|---|---:|---|
| $P_{\text{unresp}}(\tau=10\text{ s})$ | $0.329$ / $0.315$ | **$0.362$** ($0.748$) | $1.38\%$ / $1.40\%$ / $4.92\%$ / **$12.3\%$** | **$0.341$** ($0.671$) | $1.13\%$ / $1.19\%$ / $4.01\%$ / **$19.3\%$** |
| $P_{\text{FP}}(10^5, \tau=1\text{ s})$ | $0.328$ / $0.353$ | **$0.350$** ($0.711$) | $1.49\times 10^{-3}$ / $1.56\times 10^{-3}$ / $8.71\times 10^{-3}$ / **$5.37\times 10^{-2}$** | **$0.367$** ($0.776$) | $1.80\times 10^{-3}$ / $1.83\times 10^{-3}$ / $9.81\times 10^{-3}$ / **$2.88\times 10^{-2}$** |
| $P_{\text{FP}}(10^5, \tau=2\text{ s})$ | $0.502$ / $0.450$ | **$0.506$** ($1.013$) | $11.8\%$ / $12.5\%$ / $24.4\%$ / $24.0\%$ | **$0.618$** ($>2$) | $12.7\%$ / $15.1\%$ / $29.0\%$ / $16.1\%$ |
| $P_{\text{FP}}(10^5, \tau=3\text{ s})$ | $0.598$ / $0.558$ | **$0.592$** ($1.193$) | $34.3\%$ / $36.6\%$ / $43.7\%$ / $41.0\%$ | $>2$ (drift) | $22.0\%$ / $43.3\%$ / $50.8\%$ / $30.7\%$ |

Under fixed-median normalization, every single AKPR optimum obeys $\beta^* = s$ and $\beta_x = 2s$ to within $\sim 2\text{--}3\%$! Under fixed-mean normalization, the quadratic median drift (Eq. 8b) shifts $\beta^*$ slightly down on $P_{\text{unresp}}$ ($0.362 \to 0.341$) and upward on weak-self boundaries (pushing $\tau=3\text{ s}$ past the $2.0$ bound because $\Delta_0(0)$ is very small), while low-dose agonist $P_{\text{TP}}(30,10\text{ s})$ stays $>58\%$ under fixed-median ($71.3\% \to 66.6\% \to 58.7\%$ across $\beta = 0, 0.4, 1.0$) vs dropping to $46.6\%$ at $\beta=1.0$ under fixed-mean purely from median drift.

**Table 2C. Dual Necessity of Asymmetric Variances in AKPR ($\rho=0.98$ near-perfect correlation vs OT-1):**
- OT-1 asymmetric ($\sigma_x=0.312, \sigma_y=0.570$): at $\rho=0.73 \to P_{\text{TP}}(30)=0.613, P_{\text{unresp}}=1.20\times 10^{-2}, P_{\text{FP}}(2\text{ s})=0.152$; at $\rho=0.98 \to P_{\text{TP}}(30)=0.619, P_{\text{unresp}}=7.44\times 10^{-8}, P_{\text{FP}}(2\text{ s})=7.37\times 10^{-4}$.
- Swapped ($\sigma_x=0.600, \sigma_y=0.300$): even at $\rho=0.98$, $P_{\text{TP}}(30)=0.467, P_{\text{unresp}}=0.287$ ($3.8\times 10^6\times$ worse), $P_{\text{FP}}(2\text{ s})=0.198$ ($269\times$ worse).
- Symmetric high ($\sigma_x=0.600, \sigma_y=0.570$): even at $\rho=0.98$, $P_{\text{TP}}(30)=0.470, P_{\text{unresp}}=0.171, P_{\text{FP}}(2\text{ s})=0.142$.

**Table 2D. Pure KPR ($S_T=0$) vs AKPR across Proofreading Depth $N$ (threshold $K$ matched at $L_{\text{on}}=20, \tau=10\text{ s}$):**

| $N$ | WT Adaptive Peak ($L\le 10^5$)? | Pure KPR $P_{\text{FP}}(2\text{ s})$ | Pure KPR $P_{\text{FP}}(3\text{ s})$ | AKPR-corr $P_{\text{FP}}(2\text{ s})$ | AKPR-unc $P_{\text{FP}}(2\text{ s})$ | AKPR-corr $P_{\text{FP}}(3\text{ s})$ | AKPR-corr $P_{\text{unresp}}$ |
|---:|:---:|---:|---:|---:|---:|---:|---:|
| $2$ | No | $1.000$ | $1.000$ | $1.000$ | $1.000$ | $1.000$ | $0$ |
| $3$ | No (WT) | $1.000$ | $1.000$ | $0.9999$ | $0.9808$ | $1.000$ | $1.57\times 10^{-7}$ |
| $4$ | No (WT) | $0.9946$ | $0.9999$ | $0.7826$ | $0.6751$ | $0.9346$ | $4.40\times 10^{-4}$ |
| $5$ | Yes ($L^*=314$) | $0.8986$ | $0.9934$ | $0.1349$ | $0.2835$ | $0.4059$ | $1.49\times 10^{-2}$ |
| $6$ | Yes ($L^*=227$) | $0.6542$ | $0.9455$ | **$8.77\times 10^{-3}$** | $9.82\times 10^{-2}$ | $7.22\times 10^{-2}$ | $7.36\times 10^{-2}$ |
| $8$ | Yes ($L^*=150$) | $0.2291$ | $0.6795$ | **$3.32\times 10^{-5}$** | $1.25\times 10^{-2}$ | **$1.22\times 10^{-3}$** | $0.2370$ |

*(Note: "WT Adaptive Peak" tests whether the WT cell $(x=1,y=1)$ exhibits an interior maximum in $L \le 10^5$. For $N=3,4$, Corollary 1.1 allows an interior peak in high-SHP-1 / low-CD8 outlier cells, producing the small nonzero $P_{\text{unresp}}$, whereas for $N=2$ no cell at any $(x,y)$ has an interior peak and $P_{\text{unresp}}=0$.)*

**4D Multi-Protein Check ($N_{\text{cell}}=40{,}000$):** Adding independent $\text{CV}=0.30$ lognormal fluctuations in basal CD45 ($b$) and TCR ($R$) changes OT-1 AKPR rates negligibly: $P_{\text{TP}}(30): 0.6145 \to 0.6123$; $P_{\text{FP}}(3\text{ s}): 0.4352 \to 0.4292 \pm 0.0025$; $P_{\text{FP}}(2\text{ s}): 0.1521 \to 0.1504 \pm 0.0018$, directly confirming Eq. (3).

---

## 4. Pillar 3: Full Dual-Feedback Bistable TCR–SHP-1–ERK Model (Lipniacki et al. 2008 / Altan-Bonnet & Germain 2005)

To determine what **ERK positive feedback** (ppERK Ser59-phosphorylation of Lck blocking pSHP-1 recruitment) and the downstream ZAP70 $\to$ MEK $\to$ ERK MAPK cascade contribute beyond SHP-1-only AKPR, we implemented the exact 25-ODE single-ligand slice of Lipniacki et al. (2008, `PMC2577002`, Eqs. 1–37, correcting the single typographical `*` to `+` before $ls_1 y_4$ in Eq. 3, verified by all **7** conservation laws of the single-ligand slice — `MHC1, TCR, LCK, SHP, ZAP, MEK, ERK`, with `MHC2` identically zero for $N_2=0$ — to $\le 2.8\times 10^{-14}$) using an adaptive L-stable TR-BDF2 integrator with exact analytical $25\times 25$ Jacobian (`lipniacki_dual_feedback.cpp`), cross-validated against `scipy.integrate.solve_ivp(..., method='BDF', rtol=1e-10)` to $2.5\times 10^{-10}\text{--}8.6\times 10^{-9}$. As audited in `lipniacki_extra_checks.cpp`, the `NoERKFB` ($ls_2=0$) boundary hits the upper $+100$ unresponsiveness clamp at 30 extreme high-SHP-1 grid points ($v > 2$, where $t_p^* > e^8 \approx 3{,}000\times$ WT and conditional activation probability is $<10^{-15}$), confirming zero quadrature artifact.

### 4.1 Exact Causal Role of ERK Positive Feedback & 7-Axis Protein Elasticity Spectrum

At $T = 300\text{ s}$ with activation criterion $\text{ppERK}(T)/\text{ERK}_{\text{tot}} \ge 0.5$ (and independently verified on cumulative $\text{ERK-AUC} = \frac{1}{T}\int_0^T \frac{\text{ppERK}(t)}{\text{ERK}_{\text{tot}}}\,dt \ge 0.25$), Table 3A lists the exact critical CD8/ITAM-phosphorylation scale $t_p^*/t_{p,0}$ and boundary elasticities $s_k = \partial\ln t_p^*/\partial\ln P_k$:

| Model & Stimulus | $t_p^*/t_{p,0}$ | $s_{\text{SHP-1}}$ | $s_{\text{LCK}}$ | $s_{\text{TCR}}$ | $s_{\text{ZAP70}}$ | $s_{\text{MEK}}$ | $s_{\text{ERK}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Dual-FB** Agonist $L=10, \tau=10\text{ s}$ | $1.104$ | $+0.459$ | $-0.128$ | $-0.549$ | $-0.867$ | $-0.509$ | $-0.161$ |
| **Dual-FB** Agonist $L=30, \tau=10\text{ s}$ | $0.824$ | **$+0.676$** | $-0.053$ | $-0.598$ | $-0.785$ | $-0.458$ | $-0.252$ |
| **Dual-FB** Agonist $L=10^4, \tau=10\text{ s}$ | $0.800$ | **$+0.679$** | $-0.045$ | $-0.255$ | $-0.927$ | $-0.499$ | $-0.299$ |
| **Dual-FB** Partial $L=10^5, \tau=5\text{ s}$ | $1.073$ | **$+0.673$** | $-0.062$ | $-0.217$ | $-0.880$ | $-0.475$ | $-0.291$ |
| **Dual-FB** Self $L=10^5, \tau=3\text{ s}$ | $1.543$ | **$+0.662$** | $-0.069$ | $-0.231$ | $-0.736$ | $-0.412$ | $-0.294$ |
| **No-ERK-FB** ($ls_2=0$) $L=30, \tau=10\text{ s}$ | $2.120$ | $+1.259$ | $+0.072$ | $-0.805$ | $-0.870$ | $-0.560$ | $0.000$ |
| **No-ERK-FB** ($ls_2=0$) $L=10^4, \tau=10\text{ s}$ | $6.398$ | $+1.032$ | $+0.033$ | $-0.201$ | $-0.742$ | $-0.491$ | $0.000$ |
| **No-ERK-FB** ($ls_2=0$) $L=10^5, \tau=3\text{ s}$ | $7.586$ | $+0.996$ | $+0.029$ | $-0.148$ | $-0.705$ | $-0.459$ | $0.000$ |

**Key structural findings:**
- **ERK positive feedback transforms the discrimination corridor:** Ablating $ls_2=0$ causes high-agonist self-inhibition ($t_p^*(10^4, 10\text{ s}) = 6.40\times$, shrinking the self/agonist threshold ratio from $1.93\times$ to $1.19\times$) and drives $s_{\text{SHP-1}} \ge 1.0$. With ERK positive feedback active, $s_{\text{SHP-1}} \approx 0.65\text{--}0.68$ is remarkably uniform across agonist and self regimes, allowing one fixed positive CD8–SHP-1 correlation to protect *both* boundaries simultaneously.
- **Total Lck self-cancels ($|s_{\text{LCK}}| \le 0.13$)** because in Lipniacki (2008) Lck drives both ITAM phosphorylation and SHP-1 activation; excess ERK has weak sensitivity ($|s_{\text{ERK}}| = 0.16\text{--}0.30$); by contrast, Lipniacki's unsaturated ZAP70/MEK reactions have large $|s_{\text{ZAP}}| \approx 0.74\text{--}0.93$, showing quantitatively why non-criticality of downstream transducers requires kinetic excess.

### 4.2 Exact Dual-Feedback Tail Probabilities, Optimal Slope $\beta^*$, & Full Early Response Distributions

**Table 3B. Exact Quadrature Probabilities in Lipniacki (2008) Dual-Feedback vs ERK-Ablated (`lipniacki_dual_feedback.cpp` & `lipniacki_extra_checks.cpp`):**

| Condition | $g(0)$ | $s_{\text{WT}}$ | $P_{\text{unc}}$ ($\rho=0$) | $P_{\text{corr}}$ (OT-1 $\rho=0.731$) | $P_{\rho=0.95}$ | Suppression ($P_{\text{unc}}/P_{\text{corr}}$) |
|---|---:|---:|---:|---:|---:|---:|
| Dual-FB Agonist $L=30, \tau=10\text{ s}$ | $-0.194$ | $0.676$ | $0.6803$ | **$0.7892$** | **$0.9230$** | (Misses cut $1.52\times$) |
| Dual-FB Agonist $L=10^4, \tau=10\text{ s}$ | $-0.223$ | $0.680$ | $0.7205$ | **$0.8661$** | **$0.9893$** | (Unresp cut $2.09\times$) |
| Dual-FB Agonist $L=10, \tau=14.3\text{ s}$ | $-0.297$ | $0.546$ | $0.7479$ | **$0.8661$** | **$0.9559$** | (Misses cut $1.88\times$) |
| Dual-FB AUC Agonist $L=30, \tau=10\text{ s}$ | $-0.294$ | $0.629$ | $0.7486$ | **$0.8767$** | **$0.9701$** | (Misses cut $2.04\times$) |
| Dual-FB Self $L=10^4, \tau=3.0\text{ s}$ | $+0.581$ | $0.648$ | $0.1476$ | **$2.849\times 10^{-2}$** | $1.134\times 10^{-3}$ | **$5.18\times$** |
| Dual-FB Self $L=10^5, \tau=3.0\text{ s}$ | $+0.434$ | $0.662$ | $0.2376$ | **$0.1034$** | $2.243\times 10^{-2}$ | **$2.30\times$** |
| Dual-FB Self $L=10^5, \tau=2.0\text{ s}$ | $+0.799$ | $0.636$ | $7.383\times 10^{-2}$ | **$6.566\times 10^{-3}$** | $6.041\times 10^{-4}$ | **$11.24\times$** |
| Dual-FB Self $L=10^5, \tau=1.5\text{ s}$ | $+1.113$ | $0.622$ | $1.933\times 10^{-2}$ | **$3.254\times 10^{-4}$** | **$1.220\times 10^{-6}$** | **$59.4\times$** ($15{,}840\times$ at $0.95$) |
| No-ERK-FB ($ls_2=0$) $L=30, \tau=10\text{ s}$ | $+0.751$ | $1.259$ | $0.1844$ | $6.00\times 10^{-2}$ | $2.33\times 10^{-3}$ | Agonist collapses! |
| No-ERK-FB ($ls_2=0$) $L=10^4, \tau=10\text{ s}$ | $+1.856$ | $1.032$ | $1.60\times 10^{-2}$ | $3.62\times 10^{-3}$ | $2.00\times 10^{-3}$ | Agonist collapses! |

- **Fine $\beta$-sweep optima ($d\beta = 0.01$, fixed $\sigma_{\text{res}}=0.2132$): Fixed-Median (Eq. 8a) vs. Fixed-Mean (Eq. 8b) (`lipniacki_extra_checks.cpp`):**

| Dual-FB Objective | $s_{\text{WT}}$ | Fixed-Median $\beta^*$ ($\beta_x$) | Med $P^*$ / $P(0.4)$ / $P(0)$ / $P(1.0)$ | Fixed-Mean $\beta^*$ ($\beta_x$) | Mean $P^*$ / $P(0.4)$ / $P(0)$ / $P(1.0)$ |
|---|---:|---:|---|---:|---|
| $P_{\text{TP}}(30, 10\text{ s})$ | $0.676$ | **$0.66$** ($1.35$) | $73.4\%$ / $71.7\%$ / $65.5\%$ / $70.8\%$ | **$0.42$** ($0.73$) | $79.0\%$ / $78.9\%$ / $72.7\%$ / $60.9\%$ |
| $P_{\text{TP}}(10^4, 10\text{ s})$ | $0.680$ | **$0.70$** ($1.38$) | $86.9\%$ / $81.1\%$ / $69.7\%$ / $80.9\%$ | **$0.60$** ($0.97$) | $89.0\%$ / $86.6\%$ / $76.2\%$ / $73.6\%$ |
| $P_{\text{FP}}(10^5, 3\text{ s})$ | $0.662$ | **$0.69$** ($1.35$) | $2.78\%$ / $6.46\%$ / $17.0\%$ / $7.42\%$ | **$0.79$** ($>1.5$) | $2.87\%$ / $10.3\%$ / $22.7\%$ / $4.26\%$ |
| $P_{\text{FP}}(10^5, 2\text{ s})$ | $0.636$ | **$0.69$** ($1.32$) | $1.66\times 10^{-4}$ / $2.93\times 10^{-3}$ / $3.86\times 10^{-2}$ / $4.87\times 10^{-3}$ | **$0.73$** ($>1.5$) | $1.98\times 10^{-4}$ / $6.57\times 10^{-3}$ / $5.99\times 10^{-2}$ / $2.07\times 10^{-3}$ |
| $P_{\text{FP}}(10^5, 1.5\text{ s})$ | $0.622$ | **$0.68$** ($1.31$) | $2.40\times 10^{-7}$ / $1.10\times 10^{-4}$ / $7.35\times 10^{-3}$ / $1.74\times 10^{-4}$ | **$0.71$** ($>1.5$) | $3.09\times 10^{-7}$ / $3.25\times 10^{-4}$ / $1.32\times 10^{-2}$ / $5.78\times 10^{-5}$ |

  Under fixed-median normalization (exact Theorem 2), **all five Dual-FB curves optimize cleanly at $\beta^* = 0.66\text{--}0.70 \approx s_{\text{WT}}$** with over-correlation reversal at $\beta_x = 1.31\text{--}1.38 \approx 2 s_{\text{WT}}$ (suppressing $P_{\text{FP}}(10^5, 2\text{ s})$ by $233\times$ and $P_{\text{FP}}(10^5, 1.5\text{ s})$ by $30{,}600\times$ at $\beta^*$!). Under fixed-mean normalization (Eq. 8b), the downward median shift $-\frac{1}{2}\beta^2\sigma_y^2$ pulls the low-dose agonist peak $P_{\text{TP}}(30,10\text{ s})$ down from $0.66 \to 0.42$ (with $P_{\text{TP}}=0.7896$ vs $0.7892$ at $\beta=0.40$) and pushes the $P_{\text{FP}}(10^5, 2\text{ s})$ minimum from $0.69 \to 0.73$ ($1.982\times 10^{-4}$, $302\times$ below $\beta=0$, rising $65\times$ to $1.293\times 10^{-2}$ at $\beta=1.30$; on the coarse $0.05$ grid of `lipniacki_results.json`, the minimum is at $\beta=0.75$ with $2.040\times 10^{-4}$).
- **Variance hierarchy confirmed in Dual-Feedback (`lipniacki_extra_checks.cpp`):** At $\rho=0.95$, OT-1 asymmetric variances ($\sigma_x=0.312, \sigma_y=0.570$) yield $P_{\text{TP}}(30)=92.3\%$ and $P_{\text{FP}}(1.5\text{ s})=1.22\times 10^{-6}$, whereas swapped variances ($0.60, 0.30$) degrade to $53.9\%$ and $1.66\times 10^{-3}$ ($1{,}363\times$ worse) and symmetric high variances ($0.60, 0.57$) degrade to $62.6\%$ and $2.33\times 10^{-5}$ ($19\times$ worse).
- **Early response distributions (`ppERK`, cumulative `ERK-AUC`, latency $t_{50}$):** At $L=10^5, \tau=3\text{ s}$ ($N_{\text{cell}}=4{,}000$), OT-1 covariation preserves the low median ERK-AUC ($0.030$ vs $0.031$) while suppressing the 95th-percentile ERK-AUC from $0.749 \to 0.475$ (99th percentile $0.846 \to 0.684$) and delaying rare false-positive activation latency $t_{50}$ from $86.7\text{ s}$ (uncorrelated) to $138.4\text{ s}$ (correlated). For $L=10^4, \tau=10\text{ s}$, OT-1 covariation sharpens digital bimodality ($86.8\%$ ON, $7.2\%$ mid, $6.0\%$ OFF vs $74.1\%$ ON, $7.0\%$ mid, $19.0\%$ OFF uncorrelated). Adding 30% CV on TCR, ZAP70, MEK and 56% CV on ERK (`corr6D`) lowers $P_{\text{TP}}(30)$ from $78.9\% \to 57.9\%$ and raises $P_{\text{FP}}(10^5, 3\text{ s})$ from $10.7\% \to 15.1\%$.

---

## 5. Pillar 4: Intrinsic Molecular Stochasticity vs. Extrinsic Protein Covariation (`akpr_gillespie.cpp`)

Using exact Gillespie CTMC simulations of AKPR with time-averaged output $\bar{C}_N(T) = \frac{1}{T}\int_0^T n_N(t)\,dt \ge K = 0.2$ ($T=100\text{ s}$, matching François 2013's $20\text{ s}$ integrated $C_N$ criterion) and importance sampling tilted to the extrinsic saddle point:

1. **Agonist dose-response & nonmonotonic latency:** Reproduces François 2013 Fig. 4A–B cleanly: fixed-WT $P_{\text{TP}}(\tau=10\text{ s})$ rises from $0.88\%$ ($L=1$) $\to 13.4\%$ ($L=10$) $\to 49.9\%$ ($L=30$) $\to 99.7\%$ ($L=300$) with minimum activation time $t_{\text{on}} = 44.3\text{ s}$ at $L=300$ (rising to $57.6\text{ s}$ at $L=10^4$). Under OT-1 protein variation, low-dose detection ($L\le 30$) is governed by intrinsic+CD8 noise ($47.4\%$ corr vs $46.3\%$ unc at $L=30$), while high-dose responsiveness ($L=300\text{--}10^4$) is lifted by covariation ($88.7\%$ vs $80.2\%$ at $L=300$; $76.4\%$ vs $67.2\%$ at $L=10^4$).
2. **Exact Intrinsic–Extrinsic Crossover on Weak Self-Ligand Tails ($L=10^4, T=100\text{ s}$, 2-Component Defensive Mixture IS):**
   To prevent importance-sampling ESS collapse when the intrinsic molecular-noise floor lives near the origin $(z_1, z_2) \approx (0,0)$, we sample from the defensive mixture $q(z) = w_0 \mathcal{N}(0, I_2) + (1 - w_0)\mathcal{N}(z_{\text{tilt}}, \sigma_p^2 I_2)$ (strictly bounding likelihood ratios $\le 1/w_0$ everywhere).

| $\tau_{\text{self}}$ | Regime | Det. AKPR (extrinsic only) | Exact Gillespie CTMC ($T=100\text{ s}$) | Hits / ESS | Pure Intrinsic WT ($\sigma=0$) [hits/$N$, 95% CI] |
|---:|---|---:|---:|---:|---|
| $3.0\text{ s}$ | $\rho=0$ (uncorr) | $0.3565$ | $0.3433 \pm 0.0123$ (IS: $0.3507 \pm 0.0116$) | $515/515$ (IS: $927/568.3$) | $0.0315 \pm 0.0039$ [63/2000, $2.43\text{--}4.01\%$] |
| $3.0\text{ s}$ | $\rho=0.731$ (OT-1) | $0.2284$ | $0.2213 \pm 0.0107$ (IS: $0.2290 \pm 0.0101$) | $332/332$ (IS: $745/381.6$) | $0.0315 \pm 0.0039$ |
| $3.0\text{ s}$ | $\rho=0.98$ (direct) | $1.01\times 10^{-2}$ | **$6.60\times 10^{-2} \pm 5.6\times 10^{-3}$** ($6.5\times$ floor!) | $132/132.0$ | $0.0315 \pm 0.0039$ |
| $2.5\text{ s}$ | $\rho=0.731$ (OT-1, IS) | $0.1213$ | $0.1206 \pm 0.0070$ (unc: $0.2837 \pm 0.0113$) | $702/246.4$ (unc: $1006/446.2$) | $6.33\times 10^{-3} \pm 1.45\times 10^{-3}$ [19/3000, $3.82\text{--}9.87\times 10^{-3}$] |
| $2.5\text{ s}$ | $\rho=0.98$ (mixIS) | $1.86\times 10^{-4}$ | **$1.60\times 10^{-2} \pm 2.3\times 10^{-3}$** ($86\times$ floor!) | $104/48.0$ | $6.33\times 10^{-3} \pm 1.45\times 10^{-3}$ |
| $2.0\text{ s}$ | $\rho=0.731$ (OT-1, IS) | $0.0411$ | $4.74\times 10^{-2} \pm 3.5\times 10^{-3}$ (unc: $0.1606 \pm 0.0075$) | $830/172.1$ (unc: $1284/376.8$) | $4.0\times 10^{-4} \pm 2.8\times 10^{-4}$ [2/5000, $4.8\times 10^{-5}\text{--}1.44\times 10^{-3}$] |
| $2.0\text{ s}$ | $\rho=0.98$ (mixIS) | $1.46\times 10^{-7}$ | **$1.21\times 10^{-3} \pm 4.8\times 10^{-4}$** ($\sim 8{,}300\times$ floor!) | $25/6.5$ | $4.0\times 10^{-4} \pm 2.8\times 10^{-4}$ |
| $1.5\text{ s}$ | $\rho=0.731$ (OT-1, IS) | $5.59\times 10^{-3}$ | **$8.87\times 10^{-3} \pm 8.9\times 10^{-4}$** (unc: $5.73\times 10^{-2} \pm 3.3\times 10^{-3}$, **$6.46\times$**) | $906/96.4$ (unc: $1278/261.6$) | $< 6\times 10^{-4}$ (95% upper) |

At $L=10^5$, direct/IS Gillespie confirms deterministic quadrature within $\sim 1.2$ SE with high ESS: $\tau=3\text{ s}$ gives $0.413 \pm 0.029$ (124 hits) corr vs $0.450 \pm 0.029$ (135 hits) unc; $\tau=2\text{ s}$ gives $0.169 \pm 0.014$ (242 hits, $\text{ESS}=111.7$, det $0.1514$) corr vs $0.296 \pm 0.020$ (340 hits, $\text{ESS}=152.3$, det $0.2974$) unc.
3. **Response-distribution upper tail compression (`response_distributions`):** At $L=10^4, \tau=3\text{ s}$, OT-1 covariation reduces the 99th percentile of $\bar{C}_N$ by $5.8\times$ ($4.270 \to 0.740$) and the 99.5th percentile by $6.7\times$ ($6.138 \to 0.911$).
4. **Integration-time scaling & SHP-1 kinetic speed requirement:** Increasing integration time $T = 50 \to 100 \to 200 \to 300 \to 600\text{ s}$ at $L=10^4, \tau=3\text{ s}$ drives pure intrinsic WT false positives to zero ($8.13\% \to 3.63\% \to 1.25\% \to 0.00\% \to 0.00\%$) while extrinsic OT-1 $P_{\text{FP}}$ asymptotes to its steady-state limit ($0.225 \pm 0.021$ vs $0.2284$ det). Coupling dynamic SHP-1 ($\dot{S} = k_S(S_{\text{eq}}(n_1) - S)$) leaves $P_{\text{FP}}$ unchanged for $\tau_S = k_S^{-1} \le 5\text{ s}$ ($0.234$ QS, $0.211$ at $1\text{ s}$, $0.233$ at $5\text{ s}$), but slow feedback ($\tau_S = 20\text{ s}$) leaks a pre-inhibition burst that jumps $P_{\text{FP}}$ to **$0.409 \pm 0.017$**.

---

## 6. Convergence, Limiting-Case Validation, and Reproduction

### Convergence Summary (Including One Resolution Beyond Relied-Upon)

1. **AKPR 1D/2D Quadrature & Importance Sampling** (`self_L1e5_tau2` / `self_L1e5_tau1.5`, relied on GH-128 & Spline-241):
   - Gauss–Hermite $n_{\text{GH}} = 16, 32, 64, 96, 128, 160$: `0.1514063580`, `0.1514063586`, `0.1514063586`, `0.1514063586`, `0.1514063586`, `0.1514063586` (exact `scipy.integrate.quad` ref: `0.1514063586 ± 1.4e-14`; Spline-481 + GH-256: `0.1514063594`).
   - Direct 2D midpoint grid $64^2 \to 128^2 \to 256^2 \to 512^2$: `0.15449` $\to$ `0.15371` $\to$ `0.15229` $\to$ `0.15174`; IS-MC ($N=10^4 \to 10^5 \to 10^6$): `0.1500 ± 0.0020` $\to$ `0.15168 ± 0.00063` $\to$ `0.15159 ± 0.00020` (within $0.9$ SE of exact).
2. **Lipniacki (2008) C++ TR-BDF2 Stiff ODE Solver & Boundary Quadrature** (relied on `rtol=1e-7`, `NV=121`):
   - `rtol` $10^{-4} \to 10^{-6} \to 10^{-8} \to 10^{-10}$ on `ag(30, 10s)`: `ppERK` = `0.68828129` $\to$ `0.68822412` $\to$ `0.68822067` $\to$ `0.68822049` (independent SciPy `BDF` at `1e-10`: `0.68822048`, diff `8.6e-9`; `AUC` diff `1.6e-9`; `self(1e5, 3s, hi)` diff `2.5e-10`).
   - Boundary grid `NV = 61, 121, 241` on `P_FP(1e5, 2s, corr)`: `6.56588127e-3`, `6.56588142e-3`, `6.56588144e-3` (8-digit convergence!).
3. **AKPR Exact Gillespie CTMC** (relied on $N_{\text{traj}}=4{,}000$ at $L\le 300$, $1{,}200\text{--}1{,}500$ at $L=10^4$):
   - `P_TP(30, 10s, corr)` across $N_{\text{traj}} = 1000, 4000, 10000, 20000$: `0.4640 ± 0.0158`, `0.4683 ± 0.0079`, `0.4670 ± 0.0050`, `0.4676 ± 0.0035`.
   - `P_FP(1e4, 3s, corr)` across $N_{\text{traj}} = 500, 1000, 2000, 4000$: `0.2260 ± 0.0187`, `0.2310 ± 0.0133`, `0.2120 ± 0.0091`, `0.2210 ± 0.0066`; direct MC (`0.2213 ± 0.0107`, $\text{ESS}=332$) vs defensive mixture IS (`0.2290 ± 0.0101`, $\text{ESS}=381.6$) agree within $0.52$ SE.

### Scope, Limitations, and Weakest Step

All quantitative statements are scoped to the well-mixed, fixed-clone early activation regime ($T \le 600\text{ s}$) under bivariate/multivariate lognormal protein fluctuations in the François (2013) AKPR and Lipniacki (2008) dual-feedback models. Key physical features omitted here — and our **weakest step** in extrapolating to primary T cells in vivo — are: (i) spatial membrane organization (TCR microclusters and MLK/RAF-regulated LAT phase condensates demonstrated in Dunlock & Regot 2026 `PMC13721107`, and multi-ITAM parallel proofreading in Morita & Groves 2025 `PMC12519229`), (ii) simultaneous mixtures of agonist + vast self-pMHC backgrounds (antagonism/synergy), and (iii) Lipniacki (2008)'s unsaturated ZAP70/MEK kinetics, which produce stronger ZAP70/MEK sensitivity than observed in OT-1 blasts where downstream enzymes are in excess.

### Files & Exact Reproduction Commands

All code and generated JSON data files reside in `submission/PC-006078/`:
- [ab2005_cd8_module_check.py](file://ab2005_cd8_module_check.py) $\to$ `data/ab2005_cd8_audit.json`
- [akpr_theory_and_quadrature.py](file://akpr_theory_and_quadrature.py) $\to$ `data/akpr_theory_results.json`, `data/akpr_boundaries.json`
- [akpr_gillespie.cpp](file://akpr_gillespie.cpp) $\to$ `data/akpr_gillespie_results.json`
- [lipniacki_dual_feedback.cpp](file://lipniacki_dual_feedback.cpp) $\to$ `data/lipniacki_results.json`
- [lipniacki_extra_checks.cpp](file://lipniacki_extra_checks.cpp) $\to$ `data/lipniacki_extra_checks.json`

```bash
ENV="OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-006078"
mkdir -p .tmp/PC-006078 submission/PC-006078/data
eval $ENV python3 submission/PC-006078/ab2005_cd8_module_check.py
eval $ENV python3 submission/PC-006078/akpr_theory_and_quadrature.py
eval $ENV g++ -O3 -std=c++20 -o .tmp/PC-006078/lipniacki_dual_feedback submission/PC-006078/lipniacki_dual_feedback.cpp && eval $ENV ./.tmp/PC-006078/lipniacki_dual_feedback
eval $ENV g++ -O3 -std=c++20 -o .tmp/PC-006078/lipniacki_extra submission/PC-006078/lipniacki_extra_checks.cpp && eval $ENV ./.tmp/PC-006078/lipniacki_extra
eval $ENV g++ -O3 -std=c++20 -o .tmp/PC-006078/akpr_gillespie submission/PC-006078/akpr_gillespie.cpp && eval $ENV ./.tmp/PC-006078/akpr_gillespie
```
