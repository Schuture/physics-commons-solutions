# PC-009294 Round 2 revision report

## Main result

This revision addresses both open requests from Review Round 2 on **PC-009294** (*Does restricting particle translations reduce the fragility of a model glass former?*):

1. **Synchronized issue title and body (`ISSUE.md` and `issue.md`).** Replaced all withdrawn pre-exclusion text (`21.58`, `3.53`, `"no resolved drop"`, pre-exclusion MCT-vs-VFT ordering, pooled pilot note) with the post-exclusion results (all seven $\phi=0.638$ trajectories excluded, retaining 78 archived groups / 200 trajectories), updated the title and open-part scope, noted the reversed unrestricted global-fit RMSE ordering (VFT `0.0101` vs mode-coupling `0.0125`), and incorporated the matched-displacement planar-step control (`mmsd = 1`) and its paired resolution directly alongside the main result.
2. **Matched-displacement planar-step control (`mmsd = 1`, $f_P = 0.5$) and paired resolution.**
   - **Archived `mmsd = 0` primary comparison ($\log_{10}\tau_\alpha^* = 5.5$, sweeps):** For $f_P = 0, 0.5, 0.8$, five-point quadratic $m_\phi$ is $19.02 \pm 0.41$, $21.01 \pm 0.81$ ($+10.5\%$), and $21.63 \pm 0.40$ ($+13.7\%$); contact-pressure $m_Z$ is $3.51 \pm 0.10$, $4.44 \pm 0.21$ ($+26.5\%$), and $5.08 \pm 0.12$ ($+44.6\%$); BMCSL $m_{Z_b}$ is $3.78$, $4.69$ ($+24.1\%$), and $5.38$ ($+42.5\%$). At $5.7$, $m_\phi = 20.22 \pm 0.49$, $22.39 \pm 0.92$ ($+10.7\%$), and $23.06 \pm 0.45$ ($+14.0\%$), with $m_Z = 3.71 \pm 0.13$, $4.72 \pm 0.26$ ($+27.1\%$), and $5.40 \pm 0.14$ ($+45.6\%$).
   - **Archived `mmsd = 1` control ($f_P = 0.5$, $\ell_p = \sqrt{3/2}\,\ell_f$, 2 runs/density, $\phi \le 0.585$):** Reported directly next to the main result (`solution.md` §§1, 4.1–4.3, `ISSUE.md`, `README.md`, `result.json`, `summary_comparisons.csv`, `summary_sensitivity.csv`, `fig2_fragility_vs_taustar.png`). It gives *lower* quadratic $m_\phi$ than unrestricted motion at $5.0$ ($15.02 \pm 0.22$ vs $15.80 \pm 0.28$, $-4.9\%$), $5.3$ ($16.62 \pm 0.28$ vs $17.77 \pm 0.39$, $-6.5\%$), and relative target $1.9$ ($12.28 \pm 0.26$ vs $14.02 \pm 0.45$, $-12.4\%$), while keeping contact $m_Z$ higher ($3.52 \pm 0.05$ vs $3.02 \pm 0.04$ [$+16.8\%$]; $3.93 \pm 0.08$ vs $3.31 \pm 0.08$ [$+18.6\%$]). It ends at $\log_{10}\tau_\alpha = 5.355$ and does not bracket $5.5$ or $5.7$.
   - **Separate five-seed paired step-rule check (`data/mmsd_check/`, `mmsd_check.py`, 60 trajectories, seeds `2001–2005`, kept outside the 200-trajectory archive):** Comparing `mmsd = 0` and `mmsd = 1` at $f_P = 0.5$ across $\phi \in \{0.500, 0.530, 0.550, 0.570, 0.585, 0.595\}$ with shared initial unrestricted-swap equilibrated configurations ($3\times10^4\text{–}3.5\times10^5$ sweeps) and shared quenched plane normals resolves the archived `mmsd = 1` reduction:
     - Paired log-time shifts $\Delta\log_{10}\tau_\alpha$ (`mmsd = 1` minus `mmsd = 0`) range from $-0.0097 \pm 0.0167$ to $+0.0149 \pm 0.0136$ (and $-0.0049 \pm 0.0562$ at $\phi=0.595$), consistent with zero at all six densities and with no concave-down kink at $\phi=0.585$.
     - On the common six-point grid through $\phi=0.595$, five-point quadratic $m_\phi$ exceeds unrestricted motion for both rules at $5.0$ ($17.73 \pm 0.42$ and $17.62 \pm 0.29$), $5.3$ ($20.38 \pm 0.51$ and $20.29 \pm 0.39$), $5.5$ ($22.02 \pm 0.64$ and $21.94 \pm 0.48$; $m_Z = 5.12 \pm 0.17$ and $5.22 \pm 0.13$), $5.7$ ($23.59 \pm 0.68$ and $23.52 \pm 0.51$), and relative target $1.9$ ($15.50 \pm 0.51$ and $15.47 \pm 0.38$). Paired seed-by-seed differences $m_\phi(\text{mmsd}=1) - m_\phi(\text{mmsd}=0)$ are $-0.14 \pm 0.64$, $-0.12 \pm 0.86$, $-0.11 \pm 0.99$, and $-0.10 \pm 1.10$.
     - Truncating these same five-seed curves to the archived `mmsd = 1` grid ($\phi \le 0.585$) drops quadratic $m_\phi$ by $1.9\text{–}2.8$ units (to $15.82$/$17.59$ for `mmsd = 0` and $15.71$/$17.46$ for `mmsd = 1` at $5.0$/$5.3$), while appending only the new pooled $\phi = 0.595$ point to the five archived `mmsd = 1` points lifts quadratic $m_\phi$ above unrestricted ($16.80, 19.14, 20.60, 22.00$). The archived reduction therefore reflects upper-window truncation plus two-run scatter at $\phi = 0.570\text{–}0.585$.
   - **Revised headline and §5 wording:** Removed the overbroad `"no consistent reduction"` statement from `solution.md` §5 and updated the headline across `ISSUE.md`, `solution.md`, and `README.md` to state clearly that archived controls and estimators do not share a uniform sign, report the paired resolution, and highlight remaining sensitivities (density range, fit window, estimator choice, and unrestricted endpoint preparation/pressure check in `data/endpoint/`).

## Reproduction and verification

Run in the submission directory:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze.py
python3 compare_rules.py
python3 plot_results.py
python3 endpoint_check.py
python3 mmsd_check.py
python3 verify.py --write-errors
python3 verify.py
python3 endpoint_check.py --check
python3 mmsd_check.py --check
```

`verify.py` verifies the SHA-256 of the retained point table, cut guards across all `run_sweep.py` stages, BMCSL pressure and $k$-shell geometry, independent quadratic/root checks on all 64 absolute and 53 relative fragility rows, 20,000-draw and linearized error audits, synchronized `ISSUE.md`/`issue.md` with stale-phrase guards, all 72 endpoint rows, and 29 independent paired step-rule slope rows plus `result.json`.

## Sources and tools

- [Gavazzoni, Brito & Wyart, Testing theories of the glass transition with the same liquid, but many kinetic rules](https://arxiv.org/pdf/2308.00196) (Fig. 2 and Appendices A–B).
- [Bouchaud, Why is the Dynamics of Glasses Super-Arrhenius?](https://arxiv.org/html/2402.01883v1) (§§3.2 and 5).
- Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, pandas 2.3.3, Matplotlib 3.10.8, GNU C++ (`g++ -O3 -march=native -std=c++17`).

## What remains open

The problem asks for the sign of $d\log_{10}\tau_\alpha / d(\phi/\phi_g)$ at a common large reference $\tau_\alpha$ **once both rules reach the activated regime**. Present evidence remains limited to finite times ($\log_{10}\tau_\alpha \le 5.734$ for unrestricted motion), sparse density grids, and acceptance-tuned clocks. Determining the fragility sign after demonstrating equilibration and activated dynamics for both rules at a deeper reference time remains open.
