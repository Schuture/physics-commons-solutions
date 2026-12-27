This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

At $p=8,T=0.455$ the barriers suggest weak first-order behavior without establishing linear growth, and we withdraw $0.459(4)$ as an estimate of the thermodynamic XY endpoint.

1. We revised the title, issue summary, `result.json` and `solution.md` (Sections 2.1–2.2). For $L_{\min}=16,24,32,48$ through $96$, the weighted slopes of $A+sL$ are $0.0257(54)$, $0.0240(68)$, $0.0207(92)$ and $0.0049(129)$. On the same subsets the coefficients of $\ln L$ with a free intercept are $0.927(191)$, $1.118(296)$, $1.275(487)$ and $0.422(867)$. The two fits to all six sizes give raw $\chi^2=4.975$ and $3.633$ respectively, each with four degrees of freedom. For $L\ge48$ even a constant gives $1.58$ for two degrees of freedom. We no longer identify the fitted slope with a nonzero interface tension. The nominal ranges of our $0.460(4)$ and [Rogé et al.’s $0.4545(30)$](https://arxiv.org/pdf/2609.13110v1#page=8) overlap from $0.456$ to $0.4575$. We retain $0.460$ as a finite-size reference only. `refit.py` reproduces the fits from the archived summaries and checks `finite_size_fits.csv`.

2. Section 5 compares our XY data with [Dillon, Chiesa and Scalettar (2010)](https://doi.org/10.1103/PhysRevB.82.184421). Their Eq. (2) has $+D\sum_i t_i^2=+Dn$. With $d\theta/(2\pi)$ an inert vacancy angle integrates to one, so $D=-\mu$. Both Monte Carlo codes agree with the exact $2\times2$ mean density at $T=0.420,D=1.15$ (Section 5.1). Dillon et al. report $T_t=0.40(2)$ and $D_t=1.15(5)$. The temperature differs from our earlier value by $0.059$, and the nominal temperature ranges are disjoint.

   Their Fig. 6 shows vacancy hysteresis on $L=16$ at $0.41$ and none resolved at $0.42$. Our two new $L=16$ umbrella runs at $0.420$ give barriers of $7.58(15)$ and $7.48(13)$. At $L=32$ they rise to $12.31(24)$ and $12.78(18)$, although three sizes leave the asymptotic growth unresolved. At $L=16$ the high-density weight falls from 90% to 10% over just $0.0089$ in $D$, well inside the $0.10$ gap between the plotted points bracketing the jump. A scan can miss this region.

   In our local Metropolis test at $D=1.20$, the mean vacancy difference between decreasing and increasing scans dropped from $0.764(59)$ at $T=0.410$ to $0.0088(61)$ at $0.420$. At $0.420$ moving that visit to $D=1.18$ on both legs with the same sweep count gave $0.633(70)$ (eight cycles per protocol, Section 5.4). The data and analysis are in `xy_data/`, `xy_barriers.py` and `analyze_ramps.py`. The field grid can change whether hysteresis is visible. Equilibrium barriers on small lattices can also survive a crossover.

   The original XY barrier slopes at $0.455,0.460,0.465$ are $+0.0274(96),+0.0050(100),-0.0161(85)$ on just three or four sizes. We report $0.455$–$0.465$ only as the sampled crossover region. The full temperature discrepancy remains unresolved.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
