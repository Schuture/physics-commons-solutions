# How to prescribe another pattern

The formulas in the [paper](paper/main.pdf) take a density as input. [prescribe.py](code/prescribe.py) is an additional utility for a family of tables, including **overlapping** spectral disks with different centers, radii and heights. It can write the actual complex samples for a single target, or for any number of targets with one common list of poles. The example here is separate from the two main experiments. It is meant for trying out the rule. A single realization illustrates fluctuations and cannot check an ensemble mean.

## A complete small example

Run in the run root with the [software prerequisites](README.md).

~~~sh
mkdir -p .tmp
make -C submission/code
python3 submission/code/prescribe.py submission/example.json --out .tmp/demo.npz
python3 submission/code/prescribe_test.py > .tmp/recheck.json
~~~

The first program verifies admissibility, generates the poles and normings, synthesizes the fields, measures the fields, and computes predictions from the table on the same cells. The predictions use no information from a waveform. To verify the bound alone, no compiled library is needed.

~~~sh
python3 submission/code/prescribe.py submission/example.json --check-only
~~~

To inspect the first profile and compare the measured and predicted densities, use

~~~python
import numpy as np

with np.load('.tmp/demo.npz') as f:
    q = f['q'][0, 0]            # complex launch, samples include both ends
    x = f['x']                  # physical x, slow position x/L
    print(f['names'], f['edges'])
    print(f['readout'][0, 1])     # cells at the downstream plane
    print(f['prediction'][0, 1])  # predicted by kinetics
    print(f['prediction'][0, 2])  # free prediction
    np.savez('.tmp/just_field.npz', q=q, dx=f['dx'])
~~~

To check a custom grid or seed, for example,

~~~sh
python3 submission/code/prescribe.py submission/example.json --n 256 \
    --time 0.2 --edges -1 -0.25 0.25 1 --seed 6725 --density 40 \
    --angles 96 --cutoff 50 --order 8 28 --out .tmp/demo2.npz
~~~

## Table format and sampling law

Use [example.json](example.json) as a template. All numerical entries of the input for the bound are treated as exact decimal rationals.

* `knots` is an increasing list \(X_0,\ldots,X_d\) of slow positions.
* Each row of `disks` gives \((\Re c_j,\Im c_j,a_j)\), with \(0<a_j<\Im c_j\). The unit-mass spectral law on the disk is
\[
        g_j(w)={3\over \pi a_j^2}
            \left(1-{|w-c_j|^2\over a_j^2}\right)_+^2 .
\]
* Each entry of `profiles` gives one nonnegative table. Its row \(j\) lists \(\rho_j(X_i)\) in order, with first and last values zero. These are **populations per unit physical length**, integrated over the component. For \(X=X_i+t(X_{i+1}-X_i),\ 0\le t\le1\), set
\[
       \rho_j(X)=(1-P(t))\rho_j(X_i)+P(t)\rho_j(X_{i+1}),\qquad
       P(t)=10t^3-15t^4+6t^5 .
\]
Use zero outside. This defines the requested \(f_0(X,w)=\sum g_j(w)\rho_j(X)\), spatially \(C^2\). The integral \(m_j=\int\rho_j\) is exactly the trapezoidal sum since \(\int_0^1P=1/2\). The lists \(m_j\) must match between profiles for coupling by component. The program checks equality with rational arithmetic.
* Optional `bins` lists \((\Re c,\Im c,r,R)\), \(0<r<R<\Im c\), for Jensen readout. It can be absent if only intensity is wanted. These need not coincide with any component. Each spectral test measures **all** the density inside \(r\), a weight \(\log(R/|w-c|)/\log(R/r)\) on the annulus, and zero outside \(R\). Components that overlap need not be individually identifiable. In the example the first bin covers the first two components together, and the second covers the third.

**Proved.** The generator samples \(j\) with probability \(m_j/M\), where \(M=\sum_j m_j\). Conditional on \(j\), it chooses \(z\) from \(g_j\) using a uniform angle and squared radius fraction \(1-U^{1/3}\) with \(U\) uniform. Independently it takes a uniform rank in \(R_j/m_j\), where \(R_j(X)=\int_{-\infty}^X\rho_j\). Thus after forgetting \(j\) the joint distribution is \(f_0/M\). The same component, pole and rank are used in each table. Even when the disks overlap this gives the prescribed one-profile marginal law and exact shared poles. With overlap the coupling can differ from using a common rank conditional only on \(z\), so a *joint* fluctuation prediction must use the actual sampling map. The launch rule is unchanged. It uses the analytic \(K g_j\) in [numerics.md](numerics.md), §1 with \(a_j,c_j\), and
\[
              h_0(X,z)=X-\sum_j(Kg_j)(z)(R_j(X)-m_j/2).
\]
The spatial primitive on a subinterval uses \(\int_0^t P(v)dv=t^4(5/2-3t+t^2)\). Bisection takes 56 steps. The random factors \(\zeta_i\) are independent uniform in area in \(1/2<|\zeta_i|<2\).

**Proved approximation property.** The table family is not tied to a few streams. For example it approximates any continuous compactly supported target away from the real line, uniformly, with positive slack in \(1-Kf_0\) preserved for sufficiently accurate tables. For a finite family with equal spectral marginal the approximation can preserve common component integrals. To see this, first convolve spectrally with the displayed \(g\) at small common radius, using zero extension. This is an approximate identity. Replace the convolution by a finite sum, assigning the exact spectral integral over each small spectral cell to the disk centered at a representative. At fixed radius, uniform continuity of the kernel controls the error uniformly in \(X,z\), and the spatial integrals per component already match. Approximate each coefficient function at a common sufficiently fine knot grid by the convex interpolation above, which converges uniformly by the modulus of continuity. Omit zero-mass components. Rescale rows at fixed finite component count to restore the exact common integral, changing them uniformly by arbitrarily little as the knot mesh shrinks. To use decimal tables one can take a uniform decimal grid, choose a common small decimal unit for the row values and round the interior entries up or down to have the same nearest integer row sum in those units. Such rounding is possible by first taking floors and increasing as many fractional entries as required. This costs at most one unit per entry. The disk constants can likewise be approximated by decimals. Keep all spectral supports in one fixed compact inside the upper half-plane. The area integral of \(G(z,w)/\eta\) over this compact is bounded uniformly on it, so the filling error tends to zero. Off the compact use the maximum principle. This argument takes the table refinement and subsequent launch limits in order. It gives no finite numerical performance guarantee for an ill-scaled grid.

## Admissibility check

**Proved algorithm, computer-assisted example.** The maximum over \(X\) of \(K f_0\) at a fixed pole is at a knot, by convex interpolation with common \(P\). For a receiving rectangle let \(s_j\) be the minimum distance to \(c_j\), \(t_j\) the maximum distance to \(\bar c_j\) and \(y\) the minimum height. The integrated direct log of the unit-mass source disk increases with radius by the circular mean formula. The image log is simply that of the image center. Thus
\[
        K g_j\le y^{-1}\big[\log t_j-\ell_j(s_j)\big],
\]
where for \(u=\min(1,s^2/a_j^2)\),
\[
        \ell_j(s)=\log\max(a_j,s)+\tfrac32(u-1)
                         -\tfrac34(u^2-1)+\tfrac16(u^3-1).
\]
The rational squared-distance extrema are exact. The checker sums upper bounds with nonnegative coefficients at every knot using Arb balls, recursively quarters undecided receiving squares and discards parts strictly outside the covered disk. It starts with one enclosing square per disk. This covers their union. Each final bound must be strictly below 1, and the printed rational upper endpoint has a separate checked outward rounding. A depth-limit report is inconclusive. Try greater `--depth` or `--bits` if needed. The optional `--skip-bound` runs only the numerical work, without an admissibility assertion.

For the supplied example the upper bound is \(9284631867/10^{10}\) at 144 bits. This is conservative. The test at this density did not require subdivision. The bound applies to the exact table, not to subsequent floating point outputs.

## Reading the numerical output

* `z`, `zeta`, `L`, `names`, `stream` and `rank` describe the coupled sample. For profile \(j\), `positions[j]` contains physical reference positions \(L U_i\) and `log_coordinates[j]` contains \(L h_0(U_i,z_i)\). Multiply the latter by \(2\Im z_i\) and add \(\log|\zeta_i|\) for the log magnitude of the norming constant. Its phase is the argument of \(\zeta_i\). Keep the logarithmic representation to avoid overflow.
* `q[profile,plane,sample]` uses plane 0 for launch and 1 for downstream. The grid is in physical \(x\) with `density` samples per unit. The two entries of `times` are in slow \(T\), so the actual propagation uses \(t=L T\). The file includes `x,dx` and the actual edges of the cells in slow coordinates after snapping to pairs of mesh spacings. The field grid has guards. Check `relative_mass`, its integrated mass relative to \(4\sum\Im z_i\) minus one. Increase `--guard` for tails and `--density` for fine features. Agreement in mass alone cannot certify pointwise accuracy.
* `readout[profile,plane,cell,observable]` uses only the complex samples and probe definitions. The last entry on the observable axis is mean intensity, following the Jensen bins in order. `prediction` has the same format with planes launch, kinetic and free. It is computed independently by integrating against the component laws. A radial Gauss–Legendre and periodic angular quadrature with weights \(w_i\) on the disk laws uses the fixed point
\[
 u_i=X-v_iT+\sum_j w_j K(z_i,z_j)
                  \big(R_{s_j}(u_i)-R_{s_j}(u_j)\big),
\]
where \(s_j\) labels the disk of node \(j\). The bracket cancels at a coincident node, where its product with the kernel is set to zero. At distinct nearby points the continuum integrand has a removable singularity by the Lipschitz regularity of \(u\) on the compact, from the log potential equation and strict filling gap. Iteration uses damping and stops on the maximum undamped residual. Convergence of this iteration for all tables is not assumed. Compare `coarse` with `prediction`, which doubles both quadrature orders. Their difference is a numerical check, not an enclosure. The direct solver stores \(O(N^2)\) dressing data, and the kinetic solver uses a dense square matrix in the total number of quadrature nodes. Choose orders accordingly. For strong refinement the near-linear cost result in [fast.md](fast.md) is of separate theoretical interest.

**Numerical checks.** [prescribe_test.py](code/prescribe_test.py) doubles the field sampling rate to 48, changes cutoff from 43 to 52 and angular sampling from 64 to 192. In the example with 128 poles, the maximum change over both arms, both planes and all cells is \(1.57\,10^{-5}\) or less for intensity and \(3.89\,10^{-7}\) or less for the two band readings. The largest change in predictions between orders \((6,20)\) and \((12,40)\) is below \(1.89\,10^{-6}\). A separate check replaces the table primitive with that of the main paper, holding the sampling and kinetic code fixed. At 512 poles the physical logarithmic positions agree with [targets.py](code/targets.py) to within \(3.5\,10^{-13}\) at the test seed. The two kinetic implementations agree on quarter cells across \([-2,2]\) to within \(3.5\,10^{-7}\) in all four observables, including intensity. See [prescribe_test.json](results/prescribe_test.json). These are reproducibility and refinement diagnostics, without a claim of universal error bounds or of a new ensemble experiment on the table example.

