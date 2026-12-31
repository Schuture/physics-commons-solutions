# PC-006078: Robustness of Ligand Discrimination to Signaling-Protein Variation in a T-Cell Clone

Model study of how signaling-network architecture (SHP-1 negative feedback, ERK positive feedback, kinetic proofreading depth) and intraclonal protein fluctuations (CD8–SHP-1 covariation, variance asymmetry, downstream protein variation, and intrinsic molecular noise) govern the tradeoff between small-count strong-agonist activation and abundant weak self-ligand activation in two published, well-mixed, single-ligand T-cell signaling models evaluated at their reference parameters:

1. **Lipniacki et al. (2008)** 25-species, 51-reaction dual-feedback TCR–SHP-1–ERK model (`PMC2577002`), evaluated with **full 51-reaction exact Gillespie CTMC simulations** alongside lognormal protein variation calibrated to OT-1 T-cell blasts (Feinerman et al. 2008, `PMC2673522`: $\text{CV}_{\text{CD8}}=0.32$, $\text{CV}_{\text{SHP-1}}=0.62$, $d\ln[\text{CD8}]/d\ln[\text{SHP-1}]=0.40 \Rightarrow \rho=0.7306$), together with complex-only hybrid stochastic simulations and deterministic ODE quadrature comparisons.
2. **François et al. (2013)** Adaptive Kinetic Proofreading (AKPR) model (`PMC3593884`), analyzed via exact closed-form steady-state and closed-loop elasticity expressions, 1D/2D boundary quadrature, FORM/SORM asymptotics, and exact Gillespie CTMC simulations with defensive mixture importance sampling.

CD8 variation is modeled as scaling the forward ITAM phosphorylation rate ($\varphi$ in AKPR, $t_p$ in Lipniacki 2008), supported by an audit of Altan-Bonnet & Germain (2005) Protocol S4 (`ab2005_cd8_module_check.py`, giving $\partial\ln\varphi_{\text{eff}}/\partial\ln[\text{CD8}] = 0.967\text{--}0.976$ across $0.5\text{--}3.0\times$ WT).

---

## Summary of Main Results (Revised Stochastic Conclusions)

### 1. Lipniacki et al. (2008) Dual-Feedback Model: Full 51-Reaction Gillespie Simulations with Protein Variation

Full single-cell stochastic simulations ($N = 4{,}000$ cells per headline case; scored by both 300 s endpoint $\text{ppERK}(300\text{ s})/\text{ERK}_{\text{tot}} \ge 0.5$ and Lipniacki's peak criterion $\text{ppERK}_{\max}/\text{ERK}_{\text{tot}} \ge 0.5$ over 300 s and 360 s) show that intrinsic molecular noise substantially reduces the 30-ligand agonist gain relative to deterministic quadrature, whereas weak-ligand suppression at $10^5$ ligands largely persists:

| Condition (Lipniacki 2008, $T_{\text{rec}}=300\text{ s}$) | Full Gillespie `end (300 s)` | Full Gillespie `peak (300 s)` | Full Gillespie `peak (360 s)` | Complex Hybrid (`end / peak300`) | Deterministic ODE Comparison |
|---|---:|---:|---:|---:|---:|
| **Agonist $L=30, \tau=10\text{ s}$, unc ($\rho=0$)** | $59.3\% \pm 0.8\%$ | $67.9\% \pm 0.7\%$ | $69.1\% \pm 0.7\%$ | $60.2\% / 68.7\%$ | $68.0\%$ |
| **Agonist $L=30, \tau=10\text{ s}$, OT-1 corr** | **$62.8\% \pm 0.8\%$** ($+3.5\text{ pp}$) | **$73.6\% \pm 0.7\%$** ($+5.7\text{ pp}$) | **$75.4\% \pm 0.7\%$** ($+6.35\text{ pp}$) | $64.1\% / 74.7\%$ | $78.9\%$ ($+10.9\text{ pp}$) |
| Agonist $L=30, \tau=10\text{ s}$, $\rho=0.95$ | $64.4\% \pm 1.7\%$ | $77.9\% \pm 1.5\%$ | $80.1\% \pm 1.4\%$ | $65.2\% / 77.6\%$ | $92.3\%$ |
| Agonist $L=30, \tau=10\text{ s}$, fixed WT ref. ($N=800$) | $67.4\% \pm 1.7\%$ | $79.4\% \pm 1.4\%$ | $82.1\% \pm 1.4\%$ | $66.8\% / 80.3\%$ | $100.0\%$ |
| Agonist $L=10^4, \tau=10\text{ s}$, unc $\to$ OT-1 corr | $67.2\% \to 76.4\%$ | $67.2\% \to 76.6\%$ | — | — | $72.1\% \to 86.6\%$ |
| No-ERK-FB ($ls_2=0$) $L=10^4, \tau=10\text{ s}$, corr | $0.67\% \pm 0.33\%$ | $13.7\% \pm 1.4\%$ | — | — | $0.36\%$ |
| **Weak self $L=10^5, \tau=2\text{ s}$, unc (direct)** | $6.73\% \pm 0.40\%$ | $9.00\% \pm 0.45\%$ | $8.90\% \pm 0.90\%$* | — | $7.38\%$ |
| **Weak self $L=10^5, \tau=2\text{ s}$, OT-1 corr (direct)** | **$0.725\% \pm 0.134\%$** ($9.3\times\downarrow$) | **$1.43\% \pm 0.19\%$** ($6.3\times\downarrow$) | — | — | $0.657\%$ ($11.2\times\downarrow$) |
| Weak self $L=10^5, \tau=2\text{ s}$, OT-1 corr (IS) | $0.685\% \pm 0.058\%$ ($9.8\times\downarrow$) | $1.36\% \pm 0.19\%$ ($6.6\times\downarrow$) | $1.50\% \pm 0.13\%$* | — | $0.657\%$ |
| Weak self $L=10^5, \tau=3\text{ s}$, unc $\to$ OT-1 corr | $24.0\% \to 11.0\%$ | $24.9\% \to 12.9\%$ | — | — | $23.8\% \to 10.3\%$ |
| Weak self $L=10^5, \tau=1.5\text{ s}$, unc $\to$ corr (IS) | $1.88\% \to 4.76\times 10^{-4}$ ($39.5\times\downarrow$) | $3.67\% \to 1.17\times 10^{-3}$ ($31.3\times\downarrow$) | — | — | $1.93\% \to 3.25\times 10^{-4}$ |

*\*360 s weak-self entries are from supplementary $N=1{,}000$ full-Gillespie runs in `lipniacki_stochastic_extra.cpp` (direct MC for unc; 3-component defensive mixture IS for corr, which gives $1.47\% \pm 0.13\%$ at 300 s and $1.50\% \pm 0.13\%$ at 360 s).*

Key Lipniacki (2008) stochastic takeaways:
- **Wild-type reference values vs. smooth stochastic transition at $L=30, \tau=10\text{ s}$:** The fixed wild-type probabilities ($67.4\% \pm 1.7\%$ endpoint, $79.4\% \pm 1.4\%$ 300 s peak) are wild-type reference values rather than upper bounds. In full Gillespie protein-response sweeps ($N=400$ per point; `lipniacki_stochastic_wt_check.cpp`), activation varies smoothly across protein levels — from $1.75\%$ endpoint / $8.0\%$ peak at $t_p = 0.5\times$ WT and $36.3\% / 56.3\%$ at the deterministic threshold ($t_p^* = 0.824\times$ WT), through the WT reference values ($67.4\% / 79.4\%$) and the fixed mean-normalized median ($77.5\% / 88.3\%$), to $93.8\% / 97.0\%$ at $1.25\times$ WT $t_p$, $100.0\% / 100.0\%$ at $1.5\times$ and $2.0\times$ WT $t_p$, and $99.75\% / 100.0\%$ at $0.5\times$ WT SHP-1 (shifted-mean OT-1 correlated populations similarly reach $98.5\% / 99.0\%$ at $\bar{t}_p = 2\times$ WT and $90.3\% / 96.5\%$ at $\overline{\text{SHP-1}} = 0.5\times$ WT). Because intrinsic ligand–TCR complex noise broadens the single-cell activation threshold into a gradual transition, reducing extrinsic variation around WT mean expression via OT-1 covariation yields a smaller gain ($+3.5\text{ pp}$ endpoint, $+5.7\text{ pp}$ peak) than deterministic quadrature ($+10.9\text{ pp}$).
- **Weak-ligand suppression and tail compression:** At $L=10^5, \tau=2\text{ s}$, fixed-WT pure intrinsic activation is $0/600$, and OT-1 covariation suppresses weak-ligand activation $9.3\times$ at endpoint ($9.8\times$ via IS) and $6.3\times$ by peak ($6.6\times$ via IS) while compressing 95th-percentile cumulative ERK-AUC from $0.514$ to $0.159$.
- **ERK positive feedback & multi-protein variation:** ERK positive feedback ($ls_2 > 0$) aligns deterministic agonist and weak-self boundary slopes ($s_{\text{SHP-1}} \approx 0.64\text{--}0.68$ vs $1.00\text{--}1.26$ at $ls_2=0$) and prevents sustained high-agonist collapse ($76.4\% \to 0.67\%$ endpoint when $ls_2 = 0$). Adding uncompensated variation in Lipniacki's unsaturated downstream ZAP70/MEK pools (`corr6D`) lowers 30-ligand full-Gillespie activation ($62.8\% \to 51.9\%$ endpoint, $73.6\% \to 65.1\%$ peak) and raises $\tau=3\text{ s}$ weak-self activation ($11.0\% \to 14.5\%$ endpoint, $12.9\% \to 15.8\%$ peak).

### 2. François et al. (2013) AKPR Model

- **Closed-form steady state, elasticities, and Envelope Law:** Exact analytical steady-state and closed-loop elasticity expressions (verified to $<1.2\times 10^{-9}$) show that SHP-1 negative feedback generates a tilted compensation axis absent in Pure KPR ($S_T=0$, slope $s \equiv 0$, threshold-matched $P_{\text{FP}}(10^5, 2\text{ s}) = 89.9\%$ at $N=5$), separating a nearly horizontal low-dose agonist floor ($s_{\text{ag}}=0.034$), a digital unresponsiveness cliff for $N \ge 3$ ($s_{\text{cliff}} = 0.301\text{--}0.329$ at $N=5$), and a convex weak-self boundary ($s_{\text{self}} = 0.328, 0.502, 0.598$ at WT for $\tau = 1, 2, 3\text{ s}$, where Breitung SORM matches exact quadrature within $3.2\text{--}5.6\%$ vs $33\text{--}44\%$ linear FORM error).
- **Proofreading depth tradeoff:** At François et al.'s reference $N = 5$, weak-self activation remains $43.3\%$ at $\tau = 3\text{ s}$ ($15.1\%$ at $\tau = 2\text{ s}$) despite OT-1 covariation. Increasing $N$ to $6\text{--}8$ reduces $P_{\text{FP}}(10^5, 2\text{ s})$ to $8.77\times 10^{-3}$ and $3.32\times 10^{-5}$, at the cost of rising agonist unresponsiveness ($23.7\%$ at $N=8$).
- **Variance asymmetry, optimal slope, and finite-window intrinsic noise:** In both models, variance asymmetry ($\sigma_{\text{CD8}} < \sigma_{\text{SHP-1}}$) and tuned positive covariation ($0 < \beta < 2s^*$, optimizing near $\beta^* \approx s^*$ under fixed median with over-correlation reversal above $\beta_x \approx 2s^*$) act jointly. Exact AKPR Gillespie simulations ($L=10^4, T=100\text{ s}$) show that intrinsic proofreading noise keeps weak-self activation above deterministic tails as $\rho \to 1$ at fixed wild-type mean expression and finite window $T$ ($\rho = 0.98$, decaying as $T \to 300\text{--}600\text{ s}$), and that slowing SHP-1 relaxation beyond $\tau_S \approx 5\text{ s}$ degrades suppression.

### Scope and Limitations

All quantitative findings are restricted to well-mixed, single-ligand early activation ($T \le 600\text{ s}$) in the Lipniacki et al. (2008) and François et al. (2013) models evaluated at their published reference parameters. Spatial membrane organization (TCR microclusters, LAT condensates, pulsatile ERK dynamics), mixtures of rare agonists with abundant self ligands, broader parameter exploration, multi-protein covariance measurements, and validation in primary T cells remain open.

---

## Files in This Folder

- `solution.md`: Complete derivation, tables, convergence checks, and discussion.
- `result.json`: Structured summary of the revised model-scoped claim, verification, and limitations.
- `ab2005_cd8_module_check.py` $\to$ `data/ab2005_cd8_audit.json`: Kinetic audit of CD8 scaling in Altan-Bonnet & Germain (2005) Protocol S4.
- `akpr_theory_and_quadrature.py` $\to$ `data/akpr_theory_results.json`, `data/akpr_boundaries.json`: AKPR closed-form elasticities, boundary quadrature, FORM/SORM, $\beta$-sweeps, variance hierarchy, Pure KPR comparison, and 4D check.
- `akpr_gillespie.cpp` $\to$ `data/akpr_gillespie_results.json`: Exact AKPR Gillespie CTMC + defensive mixture importance sampling, window-length scaling, and dynamic SHP-1 checks.
- `lipniacki_dual_feedback.cpp` $\to$ `data/lipniacki_results.json`: 25-ODE TR-BDF2 solver, 7-axis protein elasticities, deterministic boundary quadrature, and ODE response distributions.
- `lipniacki_extra_checks.cpp` $\to$ `data/lipniacki_extra_checks.json`: Grid convergence (`NV = 61, 121, 241`), deep tail ($\tau=1.5\text{ s}$), `NoERKFB` clamp audit, fine $\beta$-sweeps, and deterministic variance hierarchy.
- `lipniacki_stochastic.cpp` $\to$ `data/lipniacki_stochastic_results.json`: Full 51-reaction exact Gillespie CTMC and complex-only hybrid simulations (including Sec. 3.2 Fig. 5 validation, pre-equilibration, convergence, IS cross-checks, stochastic $\beta$-sweeps, and variance hierarchy).
- `lipniacki_stochastic_extra.cpp` $\to$ `data/lipniacki_stochastic_extra.json`: 3-component defensive mixture IS on $\rho = 0.95$ and 360 s window checks at $L=10^5, \tau=2\text{ s}$.
- `lipniacki_stochastic_wt_check.cpp` $\to$ `data/lipniacki_stochastic_wt_check.json`: Full Gillespie and hybrid protein-response sweep across fixed $t_p$, fixed SHP-1, mean-normalized median, and shifted-mean OT-1 populations at $L=30, \tau=10\text{ s}$.

## Reproduction

Run from inside this folder:

```bash
mkdir -p data
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 akpr_theory_and_quadrature.py
g++ -O3 -std=c++20 -o lipniacki_dual_feedback lipniacki_dual_feedback.cpp && ./lipniacki_dual_feedback
g++ -O3 -std=c++20 -o lipniacki_extra lipniacki_extra_checks.cpp && ./lipniacki_extra
g++ -O3 -std=c++20 -pthread -o lipniacki_stochastic lipniacki_stochastic.cpp && ./lipniacki_stochastic
g++ -O3 -std=c++20 -pthread -o lipniacki_stochastic_extra lipniacki_stochastic_extra.cpp && ./lipniacki_stochastic_extra
g++ -O3 -std=c++20 -pthread -o lipniacki_stochastic_wt_check lipniacki_stochastic_wt_check.cpp && ./lipniacki_stochastic_wt_check
g++ -O3 -std=c++20 -o akpr_gillespie akpr_gillespie.cpp && ./akpr_gillespie
```
