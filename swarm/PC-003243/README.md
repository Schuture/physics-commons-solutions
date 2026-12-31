# PC-003243: Shear-Induced Gardner Criticality vs Spanning Avalanches in 2D Hard-Disk Glasses

This folder contains the simulation code, raw simulation outputs, analysis scripts, figures, and full report (`solution.md`) for problem **PC-003243** in 2D swap-equilibrated continuously polydisperse hard-disk glasses ($P(\sigma)\propto\sigma^{-3}$, $\sigma_{\min}/\sigma_{\max}=0.45$, $\bar\sigma=1$) under constant-volume overlap-free quasistatic simple shear (NVT-LEBC MC).

## Main Findings (synchronized with `solution.md` and `analysis/`)

1. **No Gardner susceptibility divergence detected ($N=64\text{–}2048$ at $t_w=2500$ sweeps/step, $\Delta\gamma=0.008$, $t_{\mathrm{samp}}=1000$ sweeps; $N=2048$ held out from fits):**
   - **Campaign A ($\phi_g=0.820 \to \phi=0.820$):** peak total susceptibility $\chi_{AB}^{\max}$ power-law exponent on $N=64\text{–}1024$ is $\alpha = -0.004 \pm 0.086$ (constant $y_0=13.86$, best AIC $3.53$, holdout $N=2048$ $z=+1.07$); within-sample $\tilde\chi_{AB}^{\max}$ has $\alpha = +0.084 \pm 0.098$ (power-law holdout $z=+0.28$, constant AIC $2.98$, $z=+0.68$).
   - **Campaign B ($\phi_g=0.820 \to \phi=0.835$):** $\chi_{AB}^{\max}$ power-law exponent on $N=64\text{–}1024$ is $\alpha = -0.093 \pm 0.086$ (constant AIC $4.97$), while held-out $N=2048$ fluctuates to $41.45 \pm 12.18$ ($z=+2.23$ vs power-law, $+2.05$ vs constant) driven by sample-to-sample yield-timing variance across $N_s=4$ parents ($\overline\chi_{AB}^{\max}=29.80\pm 9.95$); within-sample $\tilde\chi_{AB}^{\max}$ remains flat across all six sizes ($\alpha = -0.030 \pm 0.115$, power-law $z=+0.38$, constant AIC $2.72$, $z=+0.30$).
   - **Campaign C ($\phi_g=0.805 \to \phi=0.818$, $N=64\text{–}512$):** $\chi_{AB}^{\max}$ has $\alpha = +0.257 \pm 0.241$ (constant AIC $3.67$) and $\tilde\chi_{AB}^{\max}$ has $\alpha = +0.500 \pm 0.260$ (wider SEs because $N \le 512$).
   - **Peak skewness $\Gamma_{AB}^{\max}(N)$:** monotonically decreasing in Campaign B ($3.97 \to 3.74 \to 3.21 \to 2.65 \to 2.16 \to 1.16$; WLS slope $-0.331 \pm 0.083$); non-monotonic across intermediate sizes in Campaign A ($3.01, 4.43, 1.54, 2.49, 2.36, 1.43$ from $N=64$ to $2048$; overall WLS slope $-0.199 \pm 0.076$); slightly higher at $N=128$ than $N=64$ in Campaign C before falling ($3.78, 4.28, 3.02, 2.19$; slope $-0.251 \pm 0.107$).
   - **Real-space correlation lengths ($C>0.015$, $\gamma \ge 0.064$):** finite at $N=1024, 2048$ ($\xi_{AB} \approx 1.35\text{–}2.09\,\bar\sigma$, $\xi_{\mathrm{na}} \approx 1.08\text{–}1.74\,\bar\sigma$, plus one post-yield point $\xi_{\mathrm{na}}=2.62\,\bar\sigma$ at $N=2048$ Campaign B $\gamma=0.096$ that drops to $1.60\,\bar\sigma$ at $C>0.03$), and similarly finite at $N=512, 1024$ for $t_w=7500\text{–}15000$ ($\xi_{AB}=0.96\text{–}2.19\,\bar\sigma$, $\xi_{\mathrm{na}}=1.13\text{–}1.97\,\bar\sigma$), all $\ll L$.

2. **Clone-splitting onset vs yielding and spanning single-step avalanches (strong waiting-time dependence):**
   - **At $t_w=2500$ sweeps/step ($\Delta\gamma=0.008$, $t_{\mathrm{samp}}=1000$):**
     - **Campaign A ($\phi=0.820$):** $\gamma_G^{\mathrm{split}} = 0.050\text{–}0.055$ ($N \ge 128$; $0.066$ at $N=64$) lies below $\gamma_Y = 0.066\text{–}0.087$, with $P_{\mathrm{span}}(0.10)=0.0000$ at $\gamma=0.056$ for $N \ge 256$ ($\le 0.023$ for $N \le 128$) and $P_{\mathrm{span}}(0.10)=0.0000$ at all strains up to $\gamma=0.144$ for $N=1024, 2048$.
     - **Campaign B ($\phi=0.835$):** $\gamma_G^{\mathrm{split}} = 0.035\text{–}0.049$ ($N=64\text{–}2048$) lies below yielding ($\gamma_Y = 0.102 \to 0.092 \to 0.076$ for $N=512\text{–}2048$, yielding-only WLS slope $-0.255 \pm 0.071$; monotonic stress rise at $N \le 256$), with $P_{\mathrm{span}}(0.10)=0.0000$ at $\gamma=0.056$ for all $N$, $P_{\mathrm{span}}(0.10)=0.0000$ across all strains $\gamma \in [0, 0.16]$ at $N=512$ and $N=2048$, a single post-yield spanning event at $N=1024$ ($P_{\mathrm{span}}(0.10)=0.0278$, i.e., 1 of 36 clones at $\gamma=0.144$), and $P_{\mathrm{span}}(0.15)=0.0000$ at every strain and every size $N=64\text{–}2048$.
   - **Waiting-time dependence ($t_w = 1250\text{–}15000$ sweeps/step, $N=128\text{–}1024$):** Pre-yield separation and vanishing post-yield spanning do **not** persist unchanged at longer $t_w$. Raising $t_w$ from $2500$ to $7500\text{–}15000$ lowers $\gamma_Y$ (converting $N=128, 256$ in Campaign B from monotonic stress growth to yielding at $\gamma_Y \approx 0.059\text{–}0.072$) and closes $\gamma_Y - \gamma_G^{\mathrm{split}}$ to $\lesssim 0.002\text{–}0.007$ (within $\sim 1\,\mathrm{SE}$) at $N=256, 512$ by $t_w=15000$ in both Campaign A ($N=256$: $0.0568(31)$ vs $0.0587(35)$; $N=512$: $0.0442(46)$ vs $0.0485(84)$; and already $0.0645(35)$ vs $0.0639(13)$ at $N=1024, t_w=7500$) and Campaign B ($N=256$: $0.0562(118)$ vs $0.0635(89)$; $N=512$: $0.0598(46)$ vs $0.0665(53)$; at $t_w=7500, N=1024$: $0.0477(3)$ vs $0.0646(18)$). Post-yield single-step spanning probability increases at $N=512$ to $P_{\mathrm{span},0.10}^{\max} = 0.240\text{–}0.250$ ($P_{\mathrm{span},0.15}^{\max}=0.120\text{–}0.188$) in A and $0.080\text{–}0.188$ ($P_{\mathrm{span},0.15}^{\max}=0.040\text{–}0.062$) in B, then drops back at $N=1024, t_w=7500$ to $P_{\mathrm{span},0.10}^{\max}=0.083$ (1/12 clones) and $P_{\mathrm{span},0.15}^{\max}=0.000$ in both A and B.

## Contents and Reproduction

- `hd_shear.c`: C hard-disk swap-MC and overlap-free LEBC shear simulator (strict IEEE-754 build `gcc -O3 -ffp-contract=off -Wall -Wextra -o hd_shear hd_shear.c -lm`).
- `run_campA.sh`, `run_campB.sh`, `run_campC_conv.sh`: simulation scripts with exact parameters and seeds for all 41 shear runs and 2 reversibility runs.
- `runs/`: all 207 raw simulation output files (4.6 MB total).
- `analyze.py`, `null_percolation.py`, `extra_checks.py`, `make_figs.py`: analysis, bootstrap FSS fits, percolation null control, auxiliary checks, and plotting.
- `analysis/`, `figs/`: generated tables, JSON summary, check log, and figures (`fig1`–`fig5`).
- `solution.md`, `result.json`: full scientific write-up and structured summary.

To compile `hd_shear.c`, run all unit tests (0 failures), and rebuild all tables, fits, auxiliary checks, and figures from `runs/` (~2.5 min on 1 core; add `--all` to regenerate all raw runs from scratch):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 bash reproduce.sh
```
