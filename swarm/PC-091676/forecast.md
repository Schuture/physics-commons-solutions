# Predicting transport from a single scan of the launch waveform

**Status.** The continuum result with a single anchor is [proved here](prefix.md). This supplement gives a consistent discretization with a proof in ordered limits, then a **numerical**, finite-resolution experiment. The only field data needed by the [forecaster](code/scan.py) are the sampled complex input waveform and its spacing. One also specifies the slow scale \(L\), distance \(T\), spatial and spectral regions and desired observables. There is no target density, spectral shape, normalization to known counts, paired information, regression or trained parameter in the prediction.

## 1. Spatial scan and spectral bins

Use (Y1) with anchors \(a,b\). We use a mesh of right ends \(s_j\), including both ends, from the allowed dense set, with \(a=s_0\). At each spectral probe only **one** forward solution with initial column \(e_1\) is required. At each \(s_j\) record the normalized scalar transmission \(a_j\) of \([La,Ls_j]\). Set \(P_j=-L^{-1}\log|a_j|\).

Fix a rectangle strictly in the open upper half-plane with the occupied spectrum in its interior, and a fine square mesh of step \(d\). Use the Cartesian product of the two one-dimensional linear hat functions at every node \(z_k=\xi_k+i\eta_k\). Write \(\psi(t)=(1-|t|)_+\) and
\[
                  b_k(z)=\psi((\xi-\xi_k)/d)\psi((\eta-\eta_k)/d).
\]
Keep nodes in the rectangle, using one extra row and column of probes on every side. The hats sum to one on a neighborhood of the target support when the mesh is sufficiently fine. The measured mass at a node is
\[
 y_{jk}=\frac1L\sum_{a_j(w)=0} b_k(w)
               =-\frac1{2\pi}\int P_j\,\Delta b_k.                    \tag{F1}
\]
The Laplacian consists of oriented line *weights*, without any normal derivatives of data. For example the \(\xi\) contribution uses the vertical triangular averages of \(P_j\) at \(\xi_k-d,\xi_k,\xi_k+d\) with multipliers \((-1,2,-1)/(2\pi)\) in the final answer. Each average integrates against \(\psi((\eta-\eta_k)/d)d\eta/d\). The horizontal contribution is analogous. To justify (F1) use smooth mollifications of \(b_k\) in the distributional formula. Locally \(P_j\) is smooth plus a finite sum of logarithms, each continuous under translations in \(L^1\) on fixed segments. This last assertion follows by splitting off a short neighborhood of the projected singularity, on which the log has uniformly small integral. Thus the formula holds even for a zero on an edge. In a numerical scan the integrations have to resolve the logs.

True prefix counts at finite \(L\) need not increase with the right endpoint. For each node take the Euclidean projection of the list \(y_{\cdot k}\) onto nondecreasing lists, clip between zero and \(M_k=\max(y_{\mathrm{last},k},0)\), and set the endpoint values to \(0,M_k\). Denote the result by \(m_{jk}\). This is one choice of regularization. Its continuity and its agreement with the identity on exact cumulative data will suffice.

## 2. A finite convex transport law

Write \(G\) here for the symmetric matrix of interactions of the uniform probability measures on the circles of radius \(d/2\) about the nodes. The circle mean of the logarithm gives
\[
      G_{kl}=\log\left|\frac{z_k-\bar z_l}{z_k-z_l}\right|
               \ (k\ne l),\qquad
      G_{kk}=\log(4\eta_k/d).                                          \tag{F2}
\]
The formula holds also at tangency by continuity of the circle potentials. The matrix is positive definite. In fact the quadratic form equals the Dirichlet energy divided by \(2\pi\) of the Green potential of the signed sum of the circles. The integration by parts follows by smoothing or by taking the jump in the radial derivative across each circle. There are no point masses at tangencies. If the energy vanishes, the potential is zero by zero boundary values, hence so is its distributional source, and the distinct circle measures are linearly independent.

Compute
\[
       h_{jk}=s_j-(Gm_j)_k/\eta_k .
\]
The common translation \(Gm_{\rm last}/(2\eta)\) cancels out of the transport equation and is omitted. Fix a small slope floor \(\beta>0\). Project each column \(h_{\cdot k}-\beta s\) onto nondecreasing lists, then add back \(\beta s\), obtaining \(w_{jk}\). Let \(H_k\) be the continuous linear interpolant of the points \((w_{jk},m_{jk})\), continued by constants at both ends. The forecast at \(X,T\) is a vector of cumulative masses \(u\) satisfying
\[
                 u_k=H_k(X+4\xi_k T-(Gu)_k/\eta_k).                   \tag{F3}
\]
For the free forecast interpolate at \(s_j\) instead of \(w_{jk}\), with \(G=0\) throughout. Cell counts are differences of the forecast vectors, mean intensities their \(4\eta_k\)-weighted sums divided by cell width. A compact spectral test uses its values at the nodes.

**Proof of existence and uniqueness.** Let \(A_k\) be the convex primitive on \([0,M_k]\) of the monotone inverse graph \(H_k^{-1}\), extended by \(+\infty\) outside. For a zero terminal mass use the indicator of the singleton \(\{0\}\) in convex analysis. At a plateau the subdifferential contains the entire interval of inverse values. At endpoints include the corresponding unbounded ray. By the one-dimensional integration rule \(\partial A_k=H_k^{-1}\). Equation (F3) is precisely optimality for
\[
             \tfrac12 u^\top G u+
                  \sum_k\eta_k\{A_k(u_k)-(X+4\xi_kT)u_k\}.
\]
The lower semicontinuous objective on a compact box has a unique minimizer by strict convexity.

Cyclic minimization of one coordinate at a time reduces to interpolating \(m_{jk}\) on the strictly increasing abscissas \(\eta_k w_{jk}+G_{kk}m_{jk}\). The query abscissa is \(\eta_k(X+4\xi_kT)-\sum_{l\ne k} G_{kl}u_l\). Each update decreases the objective by at least \(G_{kk}\) times half the squared update. The squared updates are summable, so any subsequential limit of sweep ends also holds just after each coordinate update on that subsequence. By continuity of the interpolations this limit is fixed under every coordinate update. It therefore satisfies (F3) and is unique, proving convergence. One subgradient at the end of a sweep has component \(k\) equal to the change in row \(k\) of \(Gu\) after the update of \(k\). Thus the Euclidean error is at most the norm of this vector divided by the smallest eigenvalue of \(G\), by strong convexity. We compute this diagnostic numerically.

## 3. Consistency in ordered limits

**Theorem.** Under (Y1) with its bounded subcritical target, use exact measurements (F1), then let \(L\to\infty\) at fixed finite meshes. Next let the spectral and spatial mesh widths tend to zero and \(\beta\downarrow0\). For any fixed \(X,T\), the forecast cumulative measure \(\sum_k u_k\delta_{z_k}\) converges weakly to \(F(X,T,z)dA(z)\). Thus this algorithm predicts the actual macroscopic wave observations from the input scan. This is a statement in ordered limits. In particular it requires no assumed smoothness of \(f_0\) in \(z\).

**Proof.** At fixed meshes the limiting \(m_{jk}\) are
\[
                 m_k(s_j)=\int b_k(z) F_0(s_j,z)\,dA(z).
\]
This follows from vague convergence, since the functions are compact and continuous and the limiting lists already satisfy the order and endpoint constraints. The projections are continuous at fixed mesh. In (F3) the interpolation abscissas remain separated by the positive floor times the mesh spacings. Any limit of solutions therefore solves the limiting finite problem, and uniqueness gives convergence.

For the mesh limit we use a simple uniform quadrature bound. For any density \(g\) bounded by a common constant on \(S\) and supported there, let \(g_k=\int b_k g\). Then
\[
    \max_i\left|\sum_k G_{ik}g_k-
                 \int G(z_i,z)g(z)\,dA(z)\right|=o(1),                 \tag{F4}
\]
where \(G(z,w)\) denotes the continuous Green kernel. In a disk of radius \(4d\) around \(z_i\), both the integral and the absolute weighted sum there cost \(O(d^2(1+|\log d|))\) by the area bound, bounded overlap and (F2). Outside, the node substitution costs \(O(d/|z-z_i|+d)\) pointwise by the mean-value inequality. Its integral is \(O(d)\). Also \(\sup_i\sum_k d^2 G_{ik}=O(1)\), by summing the same integrable bound on successive lattice annuli.

Apply this estimate to \(F_0(s,\cdot)\) and its derivative. In the mesh limit \(h_{jk}\) approximates \(h(s_j,z_k)=s_j-\Phi_{s_j}(z_k)/\eta_k\) uniformly, and the unprojected function of \(s\) before sampling has derivative at least \(c/2\). Thus the floor eventually does nothing. The node functions \(m_k(s)\) are \(C d^2\)-Lipschitz in \(s\), so \(H_k\) has Lipschitz constant at most \(C' d^2\), uniformly. It follows by monotonicity and linear interpolation, including the constant tails, that
\[
           H_k(y)=m_k(h^{-1}(y,z_k))+o(d^2)
\]
uniformly on bounded query intervals. Here \(h^{-1}\) inverts the spatial variable of the uncentered coordinate. For example the inverse of the piecewise linear \(h\) table differs from that of the true \(h\) by at most the uniform interpolation error divided by \(c\), with arguments clamped to the endpoint interval.

Write \(P=G[F(X,T)]\) for the true potential and form the comparison vector
\[
               a_k=H_k(X+4\xi_kT-P(z_k)/\eta_k).
\]
The true initial position \(h^{-1}(X+4\xi T-P(z)/\eta,z)\) is continuous on the rectangle by continuity of Green potentials, uniform spatial bounds and strict monotonicity. Thus \(a_k=\int b_k(z) F(X,T,z)dA(z)+o(d^2)\) uniformly, using boundedness of \(f_0\) to change the spatial argument throughout the hat. Equation (F4) and the row sum bound imply \(\max_k|(Ga)_k-P(z_k)|=o(1)\). This is precisely a bound on a subgradient of the objective at \(a\). Because each \(H_k\) is \(C'd^2\)-Lipschitz and nondecreasing, the inverse graph obeys
\[
      (s-t)(x-y)\ge (C'd^2)^{-1}|x-y|^2,
          \quad s\in H_k^{-1}(x),\ t\in H_k^{-1}(y).
\]
Thus the objective is strongly convex with constant at least \(c_1/d^2\), for fixed \(c_1>0\). There are \(O(d^{-2})\) nodes. Cauchy–Schwarz gives \(\|u-a\|_1\le O(d^{-1})\|u-a\|_2=o(1)\). Finally the hat measures converge weakly by the partition of unity and continuity of test functions. This proves the assertion. The free forecast follows directly by uniform continuity of the query position and the same hat argument.

This proof uses the stipulated spectral tests at each fixed launch cut. It does not replace the hypothesis by agreement at just the three coarse bands. Noisy finite quadrature is tested separately.


## 4. Predicting individual trials with 512 poles

**Exploratory numerical test.** The observations at both planes use actual complex fields. The first 64 pairs of the existing 512-pole ensemble are used, in order, with two single-parameter checks on the first 12. A joint refinement initially used the same 12 and was subsequently extended to all 64. This experiment was designed after the target-only tests. It is not an independent prospective study. No coefficient is estimated from the downstream data.

The [driver](code/forecast.py) first generates both sampled launches on \([-3L,3L]\) with 16 points per \(1/1.003\) physical length, including endpoints. Call [scan.py](code/scan.py) on each trace with spacing, \(L\), requested \(T=1/2\) and grid choices. The forecasting module works from this input alone. The [streaming transfer](code/scan.cpp) uses the same fourth-order composition as the scalar meter, saving \(-\log|a|\) at successive cuts of stride \(1/16\) in slow units. On the first trial at each resolution, at three ends we cross-check a subset of probes against standalone direct scattering of the corresponding prefixes, requiring maximum difference below \(10^{-6}\) in **unscaled** log modulus.

Use \(d=1/16\), \(|\xi|\le13/16,\ |\eta-1|\le5/16\), with one more grid spacing of probe halo. For each edge in (F1) use six Gauss–Legendre nodes per mesh step. Use a slope floor .05 and end a solve at maximum coordinate change below \(2\,10^{-13}\), with an additional subgradient check from §2. At \(-1,0,1\) return cumulative values, then take the same two unit-cell differences as in the main test. Use \(4\eta\) for intensity and the **same** Jensen weights as on the actual downstream data, applied here to the forecast masses at the nodes. Those readout bands, \(L\), distance, computational domain and resolution are supplied. No radial profile, species population or assumed initial density is provided. The free control streams the same measured launch histogram at the bare velocities.

Only the final comparison stage reads the previously saved observations of [numerics.md](numerics.md). This stage also compares to the [certified observables](large-pairs.md) of the ideal output waves. The forecasts themselves are numerical in both comparisons. For the first pair alone,

~~~sh
make -C submission/code
python3 submission/code/scan.py submission/results/scan_input.npz .tmp/scan.npz
~~~

The [input](results/scan_input.npz) contains only `q,dx,L`. The [output](results/scan_output.npz) contains the two grids, the unprojected cumulative masses, diagnostics, arm readings in the order launch, free, kinetic, and the contrasts. This first pair gives the following results.

| 512 poles, trial 0 | \(\mathcal C\) | \(\mathcal S\) |
|---|---:|---:|
| Launch by prefix scan | −.11189 | −.06546 |
| Launch by standalone windows | −.11396 | −.06659 |
| Free forecast from measured launch | −.00136 | .00737 |
| Kinetic forecast from measured launch | .35356 | .07783 |
| Downstream by standalone windows | .36467 | .08032 |

### All 64 pairs

The continuum reference here is the fixed numerical target prediction of [numerics.md](numerics.md). The comparison in this section asks whether one can also predict fluctuations across individual draws. Sampling errors after \(\pm\) refer to one standard error across pairs.

| Statistic | \(\mathcal C\) | \(\mathcal S\) |
|---|---:|---:|
| Observed downstream, mean | .43393 ± .00773 | .08118 ± .00122 |
| Launch-only kinetic forecast, mean | .42328 ± .00681 | .07968 ± .00117 |
| Forecast minus observed, mean | −.01064 ± .00300 | −.001508 ± .000538 |
| RMS error of kinetic forecast | .02609 | .004530 |
| RMS error vs certified output midpoints | .02609 | .004531 |
| RMS error of fixed continuum value | .06205 | .009931 |
| RMS error of free forecast | .44796 | .08317 |
| Ratio of kinetic RMS to fixed continuum RMS | .420 ± .044 | .456 ± .067 |
| Correlation of forecast with observation | .9224 | .8993 |
| Closer than fixed continuum value | 49/64 | 50/64 |

The forecast tracks much of the variation across draws. **Both biases are resolved**, and the forecast misses some individual contrasts by more than .06 and .014 respectively. The paired ratio errors use the linearization of \(\sqrt{\bar a/\bar b}\) for squared errors \(a_i,b_i\), taking the standard error of \((a_i/\bar a-b_i/\bar b)\sqrt{\bar a/\bar b}/2\). No claim of unbiasedness or optimal resolution is made. The [plot](paper/comparison.pdf) shows all 64 pairs.

The RMS differences between the scan and the standalone measurements **at launch** were .01330 and .001567. Agreement is not automatic. The scan differences two nested scalar measurements with order regularization and finite spectral bins. At fixed finite length the zeros of prefixes need not be the disjoint union of those of the subwindows. Among all 128 arms the maximum change of an individual mass in the ordering step was .001993 or less and the maximum adjustment of the spatial coordinate was below .00328. The total intensity inferred from the raw grid of poles at the last cut minus the integral of the sampled intensity divided by \(L\) had RMS .003254, with intensity about 4. The maximum Euclidean error diagnostic from the subgradient calculation was under \(1.5\,10^{-10}\), requiring 13 to 25 sweeps. This checks the algebraic solution of the discretization in double precision. It does not bound the measurement or continuum approximation error.


### Resolution tests

The launch is sampled with density parameter \(D\), so \(\Delta x=1/(1.003D)\). The edge rule order is the number of Gauss–Legendre points per spectral mesh step in (F1). The following table gives RMS and largest absolute **changes of forecast on the same pair** relative to the main setting. Each ordered pair is \((\mathcal C,\mathcal S)\).

| Change | Pairs | RMS change | Max absolute change | RMS error vs actual output |
|---|---:|---:|---:|---:|
| Edge order 6 to 12 | 12 | (.000511, .0000683) | (.000970, .000175) | (.02422, .003419) |
| \(D=16\) to 24 | 12 | (.000673, .000159) | (.001163, .000267) | (.02402, .003366) |
| Joint refinement | 64 | (.01926, .002496) | (.04969, .007480) | (.02277, .003701) |

The joint refinement uses \(D=24\), spatial stride \(1/32\), spectral step \(1/24\), \(|\xi|\le20/24,\ |\eta-1|\le8/24\), and edge order 8. Its errors have means \(−.003915\pm.002825,\ −.000501\pm.000462\). Correlations with the measured outputs are .9309 and .9259, and its RMS errors are respectively \(.367\pm.040\) and \(.373\pm.046\) times those of the fixed continuum value. It is closer to the observation on 46 and 51 of the 64 pairs, respectively. [forecast.json](results/forecast.json) contains the complete statistics.

The finer joint setting was extended to 64 pairs after the initial comparisons. Both resolutions track the individual draws better in RMS than the fixed continuum prediction on this sample. The differences on changing the two coarse meshes together are substantial compared with the errors themselves. There is no demonstrated convergence in that joint refinement at fixed \(N\), and it would be inappropriate to attribute the remaining error entirely to finite-gas effects. Neither of the two single-parameter checks measures this change in the transport discretization.

