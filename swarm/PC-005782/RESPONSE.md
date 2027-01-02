The revised claim restricts the blazar energetic findings to exclusions of the specified stationary, zero-inner-edge-torque Kerr pure-disk model on Theorem 1's rest-mass-subtracted energy basis (reporting the pair cap and survival cut separately), and states the 4U 1543−47 mass-loading, lever-arm, and magnetic-nozzle bounds conditionally with exact median ratios.

Thank you for the review. All three open points have been addressed across `solution.md`, `ISSUE.md`, `result.json`, `kerr_jet_analysis.py`, `verify_all.py`, `results_summary.json`, and Figures 1–2:

1. **Theorem 1 net energy basis for §4.1 blazar powers (`solution.md` §§1, 2.2, 4.1, 5, 6.2; `ISSUE.md`; `result.json`; `kerr_jet_analysis.py`; Figs. 1–2):**
   - Section 4.1 now puts all four Ghisellini et al. (2014) components on Theorem 1's rest-mass-subtracted basis ($P_{\rm jet}^{\rm net}=\dot{E}_{\rm jet}^{\rm tot}-\dot{M}_{\rm jet}c^2$): $P_{\rm rad}$ has zero rest mass; removing the advected rest energy of disk-supplied protons and neutralizing electrons gives $P_p^{\rm net}=[1-(1+m_e/m_p)/\Gamma]P_p$ (newly created $e^\pm$ pairs retain full energy inside $P_e$); and $P_e, P_B$ remain at catalog values as strictly conservative lower bounds on relativistic enthalpy/Poynting flux (omitting $+p'$ factors of $4/3$–$2$).
   - Recomputed results: median $P_{\rm jet}^{\rm net}(f_p=1)/L_{\rm disk} = 9.57$; sub-Eddington $e^-p$ violations shift from $122/191$ ($63.9\%$) to **$119/191$ ($62.3\%$; $58.5\%$ MC)**; $e^-p$ exceedance is **$94.0\%$** ($f_{\rm rad}\sim U[0.3,0.9]$), **$73.7\%$** (deterministic $f_{\rm rad}=0.20$), and **$32.2\%$** ($U[0.01,0.1]$). Section 4.1 also reports explicit $\beta$ ($119/191$) and ideal-RMHD tangled ($4/3$, $119/191$) / toroidal ($2P_B$, $120/191$) checks.

2. **Separated pair cap and survival cut, flagged infeasible sources, and narrowed claims (`solution.md` §§1, 4.1, 5, 6.2; `ISSUE.md`; `result.json`; `kerr_jet_analysis.py`; Fig. 2):**
   - Tables 4.1a–4.1c, 5.3, and the sub-Eddington audit now separate the **pair cap alone** ($n_\pm/n_p \le 20$, $N=217$/$191$) from the **survival cut** ($P_e+P_B+f_p P_p^{\rm net} \ge P_{\rm rad}$) and their combination.
   - Without clipping $f_{p,\rm surv}$ to $1$, **`1344−1723`** ($f_{p,\rm surv}=1.273$, in $N=191$) and **`1221+3010`** ($f_{p,\rm surv}=1.921$) are flagged as **infeasible** ($2/217$) under the survival cut, and survival-cut rates are evaluated on $N=215$ feasible sources ($N=190$ with $M_{\rm BH}$): for $U[0.3,0.9]$, **$70.5\%$** (pair cap alone), **$69.4\%$** (survival alone), **$72.1\%$** (combined); at $f_{\rm rad}=0.20$, **$15.2\%$**, **$16.7\%$**, **$18.6\%$**; for $U[0.01,0.1]$, **$4.6\%$**, **$5.4\%$**, **$5.9\%$**; sub-Eddington, **$13.6\%$** ($26/191$; $23.4\%$ MC), **$15.8\%$** ($30/190$; $24.8\%$ MC), **$16.3\%$** ($31/190$; $25.9\%$ MC).
   - Sections 1, 4.1, 6.2, `ISSUE.md`, and `result.json` restrict blazar energetic claims strictly to exclusions of the specified stationary zero-torque disk model, noting inner-edge work and transient energy release are not ruled out.

3. **Conditional 4U 1543−47 bounds, exact median ratios, and §2.3 nozzle threshold (`solution.md` §§1, 2.3, 4.3, 6.2; `ISSUE.md`; `result.json`; `kerr_jet_analysis.py`):**
   - Revised §§1, 4.3, and 6.2 to state that 4U 1543−47's $f_{m,\max}=0.0184$ and $\lambda_{\rm GR}(\sigma_\infty=0)=17.9$ are conditional on the specified steady zero-torque cold pure-disk model ($f_{\rm rad}=0, \sigma_\infty=0$), with exact median factors of **$6.6\times$** in $f_m$ ($0.121/0.0184$) and **$8.3\times$** in $\lambda_{\rm GR}$ ($17.9/2.15$; $6.3\times$ vs. YSOs at $R_{\rm in}=5\,R_*$; $41.8\times$ in $\mathcal{K}$).
   - Corrected the §2.3 nozzle wording in §§1, 2.3, 4.3, and 6.2: reaching $\Gamma=8$ requires $\sigma_M>5.20$ for finite $f_{\rm col}$ ($3\sqrt{3}$ as $f_{\rm col}\to\infty$) and **$f_{\rm col}\approx 1.87$** at $\sigma_M=10$ ($1.13$ at $\sigma_M=30$), replacing $f_{\rm col}\gtrsim 5$.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
