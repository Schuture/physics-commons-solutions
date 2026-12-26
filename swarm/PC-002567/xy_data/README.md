# XY comparison with Dillon, Chiesa and Scalettar

These runs test how much one can infer from the visibility of a hysteresis loop at $L=16$. They are separate from the 94 archived run summaries in `summary_results.json`. We do not fit a new endpoint from them.

## Equilibrium density histograms

The input lines in [replay_xy.sh](../replay_xy.sh) specify the complete schedule for [mc_umbrella.cpp](../mc_umbrella.cpp). The `.umb` header records the window limits in particle number and the chemical potentials actually used. Each `.ublk` stores the ten contiguous time blocks of counts by window and particle number. The windows share a time index, so a jackknife deletion removes a block in **all** windows together. In production, two sweeps separate measurements. Each sweep has $L^2$ local trial moves per window, two Wolff updates per window and one alternating set of attempted adjacent-window exchanges. At most one exchange per window is attempted, only when the occupations permit it.

Use `python3 xy_barriers.py` in the parent directory. It checks the block counts against the full histograms, repeats WHAM for the ten leave-one-block-out samples and two halves, checks a second jackknife grouping with five blocks formed by pairing neighbors in time, and compares against [xy_barriers.csv](../xy_barriers.csv). For block estimates $x_{(-j)}$ it uses the standard error $\sqrt{(B-1)\sum_j(x_{(-j)}-\bar x)^2/B}$, $B=10$. Independent seeds use the same initialization rule. The lower bounds in particle number are 0, 23, 51 for $L=16,24,32$ respectively. A close match of halves or seeds cannot exclude common initialization or sampling bias.

The tilted, truncated distribution in window $i$ is proportional to $z_n e^{b_i(n)}$, where $z_n$ is the target weight at $\mu_{\rm ref}$ and $b_i(n)=\beta(\mu_i-\mu_{\rm ref})n$ inside that window, $-\infty$ elsewhere. With total count $M_i$ in each window and pooled histogram $H_n$, the WHAM equations are

$$
z_n=\frac{H_n}{\sum_i M_i e^{f_i+b_i(n)}},\qquad
e^{-f_i}=\sum_n z_n e^{b_i(n)}.
$$

There are no triple overlaps in these runs, as checked by `chain_wham`. For an overlap of windows $i,i+1$, the WHAM prediction of counts assigned to the right window is the sum over the overlap of

$$
H_n\frac{M_{i+1}e^{f_{i+1}+b_{i+1}(n)}}
{M_i e^{f_i+b_i(n)}+M_{i+1}e^{f_{i+1}+b_{i+1}(n)}}.
$$

This prediction must equal the observed count in that overlap from window $i+1$. This follows by summing the fitted-count equations for all windows on the right of the overlap. All other bins contribute either all their counts or none. Each scalar equation fixes $f_{i+1}-f_i$. The implementation checks the full normalization equations in log space for every sample. The optional `--audit` compares each full solution to the iterative WHAM code in [analyze_umbrella_ext.py](../analyze_umbrella_ext.py).

### Column definitions

- `D_eq` is $-\mu_{\rm eq}$. `dF` is the equal-height barrier from the original estimator. `dF_ew` changes to equal integrated weights, using the valley at equal height as the split. `dF_s004` and `dF_s012` vary the Gaussian width to $\max(1,0.004N)$ and $\max(1,0.012N)$ at the nominal equal-height field. The main width is $\max(1,0.008N)$.
- `rho_lo`, `rho_min` and `rho_hi` are the peak, valley and peak locations in increasing order of density. `chi_max` is the peak density susceptibility.
- `D90` and `D10` solve $P_D(n\ge n_{\min}^{\rm valley})=0.90,0.10$, using the unsmoothed probabilities $P_D(n)\propto z_n e^{-\beta(D+\mu_{\rm ref})n}$. The cut stays fixed at the smoothed equal-height valley for that sample. `width` is `D10` minus `D90`. This is an equilibrium probability width, distinct from a loop width. `V110`, `V118` and `V120` are the mean vacancy fractions at $D=1.10,1.18,1.20$.
- `low_tail` is the mass in the lowest 2% of the covered bins at maximum susceptibility. The upper limit of every window set is $n=N$. A nonzero lower limit is a sampling restriction. Small edge mass is a diagnostic, without a bound on omitted tails.
- `gaps` counts breaks between the first and last nonzero bins (`n_first`, `n_last`). `missing_between` counts empty bins between the two peaks in the pooled histogram. `ov_min` is the smaller count on either side of an adjacent overlap, minimized over overlaps. `_se` columns use a ten-block jackknife and `_se5` columns use five blocks. `dF_half1` and `dF_half2` are separate fits to the two halves. `max_WHAM_residual` measures numerical solution accuracy only.

## Local Metropolis ramps

The comparison is motivated by [Dillon et al., Secs. II–IV and Fig. 6](https://scalettar.physics.ucdavis.edu/publications/PhysRevB.82.184421.pdf#page=4). The full protocol, including the choice of grid, angle proposal, scan order and initial condition, is defined here. It illustrates a possible mechanism for the discrepancy. It does not purport to reproduce the authors' individual runs.

[xy_ramp.cpp](../xy_ramp.cpp) uses an independent generator and local dynamics without windows, swaps or clusters. Each cycle starts fully occupied and aligned with periodic boundaries. Each sweep proposes one independent angle uniformly on $[0,2\pi)$ at every site in row order, then proposes a toggle of each occupation in row order. Both moves use Metropolis acceptance. The angle at a vacancy is uniform. At each $D$, discard 10,000 sweeps and average over 100,000, as for $L=16$ in their Sec. II. Pass the final state to the next point.

The coarse scan uses $D=1.00,1.10,1.20,1.30,1.20,1.10,1.00$. It is run at $T=0.410,0.420$. Two variants at $0.420$ use $D=1.18$ on **both** legs, chosen from the umbrella estimate. The added grid inserts this point between $1.10$ and $1.20$. The additional point changes both resolution and time spent in the transition region. The shifted grid replaces $1.20$ with $1.18$ to hold total sweep count fixed. Each protocol has eight independent cycles with the seeds in `xy_ramps.csv`. Individual sweeps within a cycle can be highly correlated.

Run `python3 analyze_ramps.py --individual`. The code checks the scan order and computes the mean vacancy fraction from `total_vacancies` divided by the number of measurement sweeps times $L^2$. For each shared $D$, it calculates $V_{\downarrow}-V_{\uparrow}$ within each cycle, then reports the mean, sample standard deviation divided by $\sqrt{8}$, minimum and maximum. This error measures variation between cycles for a specified protocol. It is not an error on an equilibrium transition temperature.

[The figure readout](../dcs_fig6.py) uses the coordinates of the two displayed markers bracketing the jump in each direction. The optional PDF check needs PyMuPDF and the linked author copy. No digitized curve is used to fit the simulations.

## Small-system check and replay

With Python, NumPy, SciPy and a C++17 compiler, run `python3 verify_pc002567.py --samplers` from the parent directory. The optional test compares both samplers with the occupation weights derived in Section 5.1 of the solution. It uses $L=2,T=0.420,D=1.15$, with 16 seeds for each implementation, 10,000 warm-up and 100,000 measurement sweeps per seed. In the unrestricted single-window run, reweight each histogram from the actual production tilt back to $-D$. For the local sweeps, compile with `-DXY_TINY_TORUS` to run at the same fixed $D$. The error for each mean density uses the sample variation across independent seeds.

Use `bash replay_xy.sh` from the parent directory for the full reproduction, or pass `hist` or `ramps` to run only that part. The second argument can specify a new output directory. The script checks the regenerated results against the supplied files. A fixed seed is reproducible in the same build environment. Trajectories can diverge across platforms because a small change in floating-point arithmetic can change an acceptance decision. The first two optional arguments of the local scan executable set the last and first replicate, inclusive. For example, `./xy_ramp 8 5` regenerates replicates 5 through 8. A third argument `base` selects both coarse grids and the added grid, and `shifted` selects the equal-time control alone. The default is `all`.
