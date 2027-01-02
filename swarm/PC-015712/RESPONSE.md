Revised claim: In isotropic linear continuum elasticity with Read–Shockley finite-spacing energy and equal-charge ($1/m$), full-length ($\theta_c=33.56^\circ$) radial arms at 12 icosahedral disclinations, converged global optimization of all $12m$ individual arm angles yields the strictly ordered preferred arm-number sequence $m=1\to 2\to 3\to 4\to 5\to 7\to 8\to 10$ at $R/a = 10.47, 38.55, 93.69, 160.22, 508.07, 895.99$, and $1445.71$ ($N \approx 1{,}592$, $2.16\times 10^4$, $1.27\times 10^5$, $3.73\times 10^5$, $3.75\times 10^6$, $1.16\times 10^7$, $3.03\times 10^7$), with well-separated non-uniform arm shapes for $m\notin\{1,5\}$ and exact equal-angle chiral $I$ symmetry preserved for $m=5$.

Thank you for catching both points. We have addressed them completely:

1. **Global $12m$-angle individual-arm optimization and updated preferred-$m$ results** (`bnt_free_arms_opt.py`, `free_arms_engine.c`, `bnt_free_arms_opt.json`, `reproduce_verify.py`, `solution.md` Executive Summary, §1, §3, §7.3, §8, `result.json`, `ISSUE.md`):
   Direct gradient checks at $n_q=24$ confirm your finding that the equal-angle ($2\pi/m$) states are not stationary for $m=2,3,4,6,7$ ($|g_{12m}|_\infty = 1.6\times 10^{-5}\text{--}1.7\times 10^{-4}$). We therefore ran converged global searches over all $12m$ individual arm angles for $m=1\text{--}10$ (2,440–3,316 random, perturbed, and all-$I_h$-subgroup-seeded starts plus 1,200–1,800 basin-hopping kicks on a $10^{-10}$-accurate bicubic-Hermite pairwise surrogate, followed by exact $n_q=24$ L-BFGS polishing to $|g|_\infty \le 3.7\times 10^{-11}$, independently verified in pure NumPy by `reproduce_verify.py`, with strictly positive-definite $12m\times 12m$ Hessians for all $m=1\text{--}10$ and $n_q=16, 24, 32, 48\to\infty$ extrapolation). All optima have well-separated arms; $E^*/(YR^2)$ at $n_q=24$ (point group, intra-vertex gap range):
   - $m=1$: `0.01596703` ($T_h$, `360°`)
   - $m=2$: `0.00312097` (bent $T_h$, `129.90°/230.10°`, confirmed global in 24 angles)
   - $m=3$: `0.00107920` ($S_6$, `95.41°–141.10°`, $-13.48\%$ vs equal-angle)
   - $m=4$: `0.00048319` ($D_3$, `69.55°–103.26°`, $-23.72\%$; below a $C_1$ basin at `0.00048722`)
   - $m=5$: `0.00021287` (chiral $I$, exact `72.00°`, $\alpha^*=19.57^\circ$; confirmed uncontested global minimum in all 60 angles across $\theta_{\text{end}}$)
   - $m=6$: `0.00014454` ($D_3$, `51.06°–66.52°`, $-17.54\%$)
   - $m=7$: `0.00008433` ($S_6$, `43.53°–58.29°`, $-16.66\%$)
   - $m=8$: `0.00005540` ($S_6$, `37.93°–51.77°`), $m=9$: `0.00004007` ($C_2$, `32.49°–46.02°`), $m=10$: `0.00002544` (alternating chiral $I$, `31.89°/40.11°`, $-27.34\%$).
   Extra 3,000-start symmetry-targeted runs ($m=6,7,9$) and an independent hemisphere-crossover genetic algorithm + simulated annealing search ($m=3,4,6,7,8,9$) match to $\le 2\times 10^{-15}$. The updated lower-envelope crossovers ($n_q=24$) are $1\to 2$ at $R_c/a=10.47$ ($N_c=1{,}592$), $2\to 3$ at $38.55$ ($21{,}558$), $3\to 4$ at $93.69$ ($127{,}362$), $4\to 5$ at $160.22$ ($372{,}510$), $5\to 7$ at $508.07$ ($3.75\times 10^6$, narrowly bypassing $m=6$, pairwise $5\to 6$ at $517.93$), $7\to 8$ at $895.99$, and $8\to 10$ at $1445.71$ (bypassing $m=9$). Equal-angle ($2\pi/m$) numbers are now presented solely as a restricted-family comparison; $\theta_{\text{end}}$ sweeps (§3.2) show free-arm gains stay $\le 0.014\%$ for $\theta_{\text{end}}\le 20^\circ$ before growing near $\beta_{\text{NN}}/2=31.72^\circ$.

2. **Updated `README.md`** (`README.md`):
   Replaced `README.md` in the submission folder so all crossovers, energies, preferred-$m$ transitions ($1\to 2\to 3\to 4\to 5\to 7\to 8\to 10$, no direct $3\to 5$), file listings, and verification commands agree completely with `solution.md`, `result.json`, and `ISSUE.md`, removing all outdated values (`9.57, 30.88, 91.65, 101.76, 95.81, 1329`).

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
