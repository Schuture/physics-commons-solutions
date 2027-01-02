# Reproducing W5

All paths in commands are relative to the run root containing `files/python`, `files/paper` and `submission`. Runs are local. No optical simulator, downloaded data, GPU or arbitrary external service is required. The supplied Python has NumPy, SciPy, mpmath and SymPy. The shared libraries use GNU C++17, quadmath and the Boost multiprecision headers. Use ordinary Python with assertions enabled.

## Quick read and replay

The committed `*.jsonl` files are the full per-configuration summaries. Each line gives the design index, parameter tuple, sample count, clock seconds, workers, seed, reason counts and the summary of each statistic, including the number available. `../numerics.md` is generated from these logs. Regenerate tables without running simulations with

```sh
python3 -B submission/code/tables.py
python3 -B submission/code/tables.py --check
./files/python -B submission/code/verify_results.py
```

The second command checks the existing file byte for byte. The third checks all designs, seed metadata, statistical identities, local links and selected numerical tolerances in less than two seconds. See [results_checks.txt](results_checks.txt). These tolerances check consistency of the numerical outputs. They are independent of the constants used to prove convergence.

For a sample replication from scratch, run `./files/python -B submission/code/replay.py`. This copies only the Python and C++ sources to `.tmp/independent-replay`, builds all five libraries there and repeats the first full configuration of each of the 18 driver groups with two workers. It compares the summaries including exclusions exactly, ignoring only time and worker count. [The recorded run](replay.txt) matched all 22,112 attempts in 147 seconds on this installation.

The inventory in `../numerics.md` gives worker counts, actual wall seconds and attempts. SE is the sample SD with divisor n, divided by √n. These are descriptive summaries, with no confidence interpretation in a very heavy tail. No simulated inequality is used as a proof.

Set up the paths and compile in the scratch directory. Shell variables below are shared across the command blocks.

```sh
mkdir -p .tmp
export TMPDIR="$PWD/.tmp" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
D=submission/code
P=./files/python
g++ -std=c++17 -O3 -fPIC -shared "$D/subsets.cpp" -o .tmp/subsets.so -lquadmath
g++ -std=c++17 -O3 -fPIC -shared "$D/subsets_hi.cpp" -o .tmp/subsets_hi.so
g++ -std=c++17 -O3 -fPIC -shared "$D/deletion.cpp" -o .tmp/deletion.so
g++ -std=c++17 -O3 -fPIC -shared "$D/character.cpp" -o .tmp/character.so -lquadmath
g++ -std=c++17 -O3 -fPIC -shared "$D/sector.cpp" -o .tmp/sector.so
```

The next commands are independent checks. The identities take about 20 seconds and the added critical expansion tests take about 39 seconds. The packet tests take 7 seconds and the two-direction rejection checks take 8 seconds. The optical spot checks take seconds on this node. Text results accompany the scripts.

```sh
"$P" -B "$D/identities.py"
"$P" -B "$D/counterexamples.py"
"$P" -B "$D/optics.py"
"$P" -B "$D/fourier.py"
"$P" -B "$D/photon.py"
"$P" -B "$D/sector.py"
"$P" -B "$D/theory.py"
"$P" -B "$D/critical.py"
"$P" -B "$D/constants.py"
"$P" -B "$D/packets.py"
"$P" -B "$D/prefix.py"
```

Run the diagnostic groups in the following order or individually. Each command overwrites its like-named summary unless `--suffix` or `--start` is supplied. For a very small smoke test use `-j 1 -n 2 --stop 1 --suffix _smoke` in place of the worker options. The group templates in `run.py` and the modules define the exact sizes. To avoid oversubscription run these sequentially.

```sh
"$P" -B "$D/run.py" truth -j 4
"$P" -B "$D/run.py" high -j 3
"$P" -B "$D/run.py" conditional -j 4
"$P" -B "$D/run.py" edge -j 4
"$P" -B "$D/run.py" haar -j 5
"$P" -B "$D/run.py" photon -j 6
"$P" -B "$D/run.py" large -j 6
"$P" -B "$D/run.py" fourier -j 1
"$P" -B "$D/run.py" quenched -j 1
"$P" -B "$D/run.py" sector -j 1
"$P" -B "$D/run.py" regression -j 4
"$P" -B "$D/run.py" geometry -j 4
"$P" -B "$D/run.py" prefix -j 4
"$P" -B "$D/run.py" deep -j 5
"$P" -B "$D/run.py" sharp -j 5
"$P" -B "$D/run.py" bridge -j 5 --stop 3
"$P" -B "$D/run.py" bridge -j 8 --start 3
"$P" -B "$D/run.py" gradients -j 1
"$P" -B "$D/run.py" linear -j 2
python3 -B "$D/tables.py"
```

The [diagnostic plots](../diagnostics.pdf) use the completed prefix and large logs. To reproduce the PNG and PDF in approximately three seconds with Matplotlib, run

```sh
MPLCONFIGDIR="$PWD/.tmp/mpl" HOME="$PWD/.tmp" "$P" -B "$D/figures.py"
```

The indexed NumPy seeds are [31122026, group code, design index, trial index]. The group code is the position-weighted sum of character codes starting at one. The `high` module deliberately remaps to the same seeds as `truth` settings 2 and 3. The first two `bridge` rows remap to `sector` indices 3 and 8. The other two rows use fresh seeds. The results are independent of task ordering. Floating point rounding near singularities or a solver cutoff may differ on another BLAS. CPU uses one BLAS thread per worker. The largest direct sector allocations have a guard at 24 million amplitudes per state. There is no GPU path.

## Mathematical and numerical checks

* `identities.py` constructs the rational functions and independently expands both F1 sign polynomials, both F9 determinant identities, the H factorization with noncommuting symbols and the central count algebra including F14. The printed coefficient array is in increasing powers. Each comparison clears rational denominators symbolically. Strict sign arguments are in the write-up, as are the denominator domains. `counterexamples.py` checks identities for J.1, trace obstruction, beta-interval arithmetic, singular coefficient log and the binomial bound. The universal arguments are in the TeX, including the dimension and beta-density proof of G.2.
* `theory.py` computes predictions by bracketing the scalar equations, using the positive crossing where required and integrating against the exponential density. Its example output gives some constants. Floating point values here are auxiliary. The exact coefficient verifier is separate.
* `critical.py` first verifies the Taylor and stationary-point coefficients symbolically. In a distinct numerical pass at 55 decimal digits it solves for the crossing via the Lerch series, integrates the original binary divergence, evaluates K via the entropy expression, and finds the spectral minimum by the log derivative. The targets are the leading terms of the limiting expansions in E.1 and H. Varying the distance to the curve here involves no finite circuit.
* `constants.py` takes about one second. It evaluates the explicit constants of G for the F9 complement on four examples, with an admissible norm margin, χ halfway between the limiting product and one, B and b₀ at a quarter and three quarters of the interval in G, and b halfway to B. Outputs use log base ten only in this file. This illustrates size, independently of the qualitative onset in the proof.
* `packets.py` probes W1 on 192 independent frames per size and setting with a two-click mask. The trial fields have circular SD 0.35 on these sites and vanish elsewhere. The last test has the identity circuit and a nonzero degenerate root in both active real directions. The direct normalized answer divides out the common squeezing prefactor and uses inclusion and exclusion on two one-mode and one two-mode generating determinants. The other calculation uses finite Fock cutoffs on the two click sites. Multiplying the pair coefficients by v to half the total degree cancels the v denominators in the creation exponential. Divide the packet entries by the corresponding left and right powers. In exponential generating coordinates before the rescaling, displaced thermal entries divided by the square roots of both factorials have generating function t exp(−t|μ|² + tμx + t conjugate(μ)y + vxy), by the Gaussian coherent integral. Differentiating these exponentials gives the coefficient recurrences in the script. Undo the weighting for the single-packet eigenvalue, trace and moment checks. Relative errors include cancellation in the direct determinants.
* Every Haar frame uses QR of an independent complex Gaussian matrix with the diagonal signs fixed. A partial frame suffices whenever the other input modes all carry the same scalar multiplier. Coordinates of the optical Gaussian source are unscaled real quadratures in the √2 convention. Field vectors in the inverse tests use ordinary complex coordinates, realified by interleaving the real and imaginary parts. In the formulas below `A` sometimes denotes a row submatrix in the code, independently of the fitted field.

### Likelihood, posterior and mixed trajectories

The true mixed experiment in `optics.py` draws the final j heterodyne values by a covariance square root. For a prefix of s threshold rows, first impose vacuum on the whole prefix. In the unscaled coordinates let F be the realified active columns and D the diagonal active correction to identity in the Husimi covariance. The block consisting of the prefix and the continuous data has covariance I+FDFᵀ with F restricted to those rows. Its determinant and inverse follow from B=(D⁻¹+FᵀF)⁻¹. If the continuous readings are y, put b=F_hetᵀ y. The Gaussian likelihood on this block at zero on the prefix contributes the factor called `base`, relative to the continuous reference, before any bit factors.

Restore each clicked coordinate by integrating the continuous coordinate minus its zero atom. For the clicked rows A the remaining signed integral uses K=I−ABAᵀ and linear source l=ABb. It is the sum over subsets J of clicked sites of
\[
 (-1)^{h-|J|}\det(K_J)^{-1/2}
         \exp(l_J^T K_J^{-1} l_J/2).
\]
The signs and the absence of extra π factors follow from unit vacuum density relative to the standard complex measure at zero. The binary128 recursion in `subsets.cpp` integrates one two-dimensional block at a time. Its first and second source derivatives give the conditional moments of unread sites. Position of the next click is drawn by a binary search on probabilities of successively longer all-dark extensions. There is no draw of a hidden Husimi amplitude at a clicked site. `optics.py` checks every mask in small examples directly against full covariance inclusion and exclusion, including first and second moments.

`gradients.py` evaluates all 64 outcomes of a prescribed six-site marginal. A determinant computes vacuum probability on every subset and subset inversion gives exact mask probabilities in floating point. For site-neighbor masks s and t, the undirected edge weight in the variance comparison is π(s)+π(t). Conjugate the Laplacian by diag(π)⁻¹ᐟ². The reciprocal of the first positive eigenvalue is the optimal variance constant on this marginal. Score comparisons use centered differences of angles 0.0001 and 0.0002 rotating one measured and one unmeasured row, divided by √2 for unit tangent norm. TV uses angle 0.01 and the exact chord. The scaled columns are exploratory since the number measured is fixed.

`truth.py` also computes F2 log ratios, the exact posterior single-site dark probability and its comparison, covariance and projection diagnostics, and a mixed trajectory with two prefixes. For the full-mask Haar marginal the number series ends before 4000 photons. The omitted probability is bounded by the number transform with any positive tilt below −log λ. On the full-mask settings, taking tilt 0.2 bounds it by exp(−700), far below the retained probability for each tested mask. The pilot is run without any auxiliary observations. `high.py` raises the click cap from 15 to 18 and uses `subsets_hi.cpp` for ill-conditioned all-bit sums. That recursion uses 192 binary digits after construction of the small matrix from double-precision inputs. The estimates of roundoff from absolute sum divided by signed sum, reverse-order tests and monotonicity guards are diagnostics. They are not certified relative error bounds. Exclusions are recorded without replacement or silent retries. In particular, high-click exclusions can bias mean likelihood estimates.

For `fourier.py` let G be the first unread site's two rows. Its conditional Gaussian parameters given the signed click integration variables x are mean GBb+GBAᵀx and covariance Ω=I+GBGᵀ. At real frequency z in the unscaled quadratures evaluate the preceding signed sum with source l+iABGᵀz. Divide by the zero-frequency sum and multiply by exp(i zᵀ(GBb−posterior mean)−zᵀΩz/2). The two real components of the source are integrated in binary128 by `character.cpp`. A direct full-covariance check is in the module. The test uses frequencies of lengths 1, 2 and 4 after the physical scaling.

`regression.py` evaluates the actual signed endpoint using physical data. Its first query uses the continuous class, the next two use different linear prefix slopes on that common first field, and the last uses a centered cubic of the second field. The limiting target for a linear cross term with a factor |Z|² gives zero to the dark atom. The unweighted moment integrates the shared bit once. The final centered field polynomial (|A|²−2V)A/√(2V³) has variance one and zero mean derivative for a circular normal of variance V. `haar.py` separately tests the positive regularized channel, including the two cross Gram blocks. The regression estimates use finite depths only. `deep.py` repeats the same four queries with smaller fixed threshold fractions so that exact click draws are economical at larger sizes. The depth and the fractions within each sequence stay fixed.

### Haar, matched data and the inverse

`haar.py` tests the initial curve and covariance moments, GOE and half-angle quantiles, and F7 with smooth profiles and a pair of real rank-one perturbations. The output chosen after seeing V has diagonal proportional to the centered signs of the diagonal of H. It is used only for the simultaneous clipped-log test. The disk tests use three points and powers 6 and 12 on the first 16 draws per setting. The radius 1.08 and clip level 0.02 are numerical probes. Neither is asserted to satisfy the very conservative sufficient values of F7.

`conditional.py` uses a deterministic approximation to the target law. Choose conditional midpoints of |w|²/q separately by label, setting the first dark coordinate to zero. The dark law is exponential of mean 1−q and the click survival function at x is (exp(−x)−d exp(−x/(1−q)))/p. **Phase convention.** The simulated records can be given uniform phases within each group, or deterministic equidistributed phases from a rectangular grid of radii and angles. More explicitly, order the h midpoints within a group, assign angles 2π times the index divided by ⌈√h⌉ modulo 2π, and fix the first zero. Each complete angular cycle covers a radial quantile interval shrinking to zero, giving the product limit by truncation. The code rotates all rows back to positive real axes. If P is that diagonal unitary, w,B and the clicked response rotate by P, U becomes PU, the paired real D and H are conjugated by P, and the new conditional Haar completion is the pushforward of the old one. Norms, site compressions, real radial/phase pairings and scalar derivatives in the tables are unchanged. The zero dark site's real unit vector is fixed. The ellipsoid perturbations have rotationally invariant law.

Solve the three finite length equations exactly up to floating-point error and take perpendicular active lists of these lengths. Conditional on the two pairs, draw a uniform complementary isometry. The computation measures the inverse, all singleton compressions, a subset selected by large singleton blocks, a deterministic subset, the matched and complementary Schur terms and the scalar count derivative. It evaluates directional remainders on eight clipped-ellipsoid perturbations and changes about 1% of the sites to dark. On trial indices below 25 or divisible by 10 it attempts finite differences of actual local solutions using a step at most 10⁻⁵ in log tilt, decreased for large inverse norms. The stable subsample has inverse norm at most 50 and successful centered solves. Bracketing in ±5% of the central tilt is attempted only on this subsample with mismatch slope above 0.04. The threshold is a diagnostic choice. The dark compression spectrum gives 600 independent real-sphere trials conditional on each completion at the counterexample parameters.

`large.py` samples only the remaining active columns and one third image by projected Gaussian QR. Write H⁻¹−D=A+V diag(δ)Vᵀ with diagonal A=L_inactive⁻¹ I−D and δ equal to the two active inverse-eigenvalue differences. In these site phases A is diagonal. Woodbury computes R=(H⁻¹−D)⁻¹, including every two-by-two block needed for the singleton maximum, and J⁻¹=I+RD. The largest inverse norm is estimated **from below** by 16 steps on (J⁻¹)ᵀJ⁻¹, recording relative progress from step 8. In the first ten 400-mode trials per setting compare the full dense inverse, singleton blocks and exact least singular value. This test and the smaller dense experiment use different seeds.

`sharp.py` takes the first real column of R by the same Woodbury method in the dark example of G.2. Project into the dark space perpendicular to the dark component of the field, then remove the distinguished site. Choose one perpendicular axis on each of the disjoint pairs of remaining sites. For the ratios compare the sum of the largest r squared coordinates, divided by the squared norm on the entire subspace, to the exact harmonic-number expectation in G.2. The chosen site set has 1+2r elements. The combined norm on these axes and the first site gives a lower bound for the maximum compression. This is a direct completion test. There is no supplementary Haar rotation in these draws.

`geometry.py` samples independent target fields and independent unconditional Haar images, testing the Dirichlet and spherical factors of F10. At feasible matched lengths it computes the density exponent and the exact factor from projecting off one complex line, with σ=0.01. The neighborhood supremum in the actual volume proof is essential. This diagnostic deliberately avoids estimating tiny ball probabilities by counting rare hits.

### Edge, true optical masks and fixed sectors

`edge.py` distinguishes independent Haar classes, the coherent coefficient tilt and the true full-readout identity of H.1. For a tilted prefix, conditional on l in the weighted dimension sum of F4, the coherent direction has unread mass Beta(b₀+l,h+n−l) before row weighting. This follows by expanding the nth power of its weighted norm squared against the unweighted beta density. The circuit direction then has the two tilted beta variables. The real hyperplane calculation uses the first 80 trials of each non-full setting and restricts its scalar inverse comparisons to positive forms.

`prefix.py` uses the separate two-direction construction proved in H.1. It samples true partial-prefix spectra after averaging over U. Given n, the unread number l uses the beta-binomial distribution and the click count on the prefix uses the conditional hypergeometric. A one-direction tilt proposes a weighted combination of two rows. The unknown split is enforced by the squared Fourier coefficient divided by the mean squared polynomial modulus, computed on a grid of length larger than n. The extra phase can be fixed because all events measured are phase invariant. The probability averaged over proposals is exactly the binomial point mass at l of mean l. The script verifies the discrete ratios against polynomial multiplication and compares the independent-Haar importance calculation with the rejection output at n=2. It uses a 100,000-trial guard and would raise an exception at that guard. Rejected proposals are counted. It applies to block-rotation invariant statistics after averaging over circuits.

`linear.py` uses that law to test the three class energies of the initial field and the linear fixed-point residual. It reconstructs the top real eigenline in the range of the weighted active frame, checks simplicity within numerical tolerance and uses the prescribed normalization of F5. It also computes the vector difference between the two sides of the exact linear residual identity in I.3. The invariant tests use full conditional rows. Applying the sitewise nonlinear updates to these rotated rows would not produce a true pilot, so the nonlinear tests in this work use separate optical simulators.

`deletion.cpp` implements a separate exponential reference sampler. At fixed even number n, store the input in the occupation basis of Symⁿ(ℂᵏ). The coefficients at even occupations are proportional to the products of √((2j−1)!!/(2j)!!), with odd occupations zero. At q remaining photons the probability of the next position l is the squared norm of ∑ U_li a_i on that state divided by q, because the sum of those norms squared is q. Normalize the annihilated vector. Iterating gives ordered output positions, since for multiplicities b the product has squared norm b! times the Fock probability and there are q!/b! orders at the initial q. `photon.py` samples n by the negative-binomial law, records the mask, runs the pilot, and changes one bit. On the first 48 trials per setting it uses literal 1/m Newton damping with a 24m step cap and normalized residual tolerance 10⁻⁷. It checks the first structured solve against the real equation. The built-in small test compares the exact two-photon probability and checks normalization at higher even totals.

`sector.cpp` sums squared pairing coefficients for all strictly positive occupations on a fixed support. Removing the first slot pairs it with each remaining slot with its multiplicity. This recurrence with memoization gives the repeated-row Gaussian pairing moment. Divide its squared modulus by the product of occupation factorials, then by (k/2)_N/N!. `sector.py` checks the full family of containment probabilities against the independent generating determinant on small instances. Its two estimators use the true conditioned number-sector sample and the independent Haar/mask reference weighted by the exact likelihood ratio. For the latter, a canonical first h rows and an h-column Haar frame of the adjoint suffice by permutation symmetry. No small-active-rank condition is used by the reference estimator.

`bridge.py` diagnoses high variance in independent-reference estimation at the two largest small-rank settings. Let P denote the true joint law at fixed n, Q the product of Haar and Haar-mean mask law, and $w=\mathrm dP/\mathrm dQ$. For every fixed cutoff M and test function u with finite true mean,
\[
 \mathbb E_Q[w u(w)\mathbf 1_{w\le M}]+\mathbb E_P[u(w)\mathbf 1_{w>M}]=\mathbb E_P[u(w)] .
\]
Use $u=1$ and $u=\log(w)/m$. The reference portion is then bounded, while the direct draw from the high-weight region has no likelihood multiplier. The identity is exact for each cutoff. The replay is for diagnosis after seeing the original samples. Separate fresh cohorts check the effect of the fixed cutoffs.

`quenched.py` repeats physical samples at one Haar circuit to expose the two probability scales. It uses a separate exploratory Newton search with backtracking, at most 42 iterations, normalized residual below 10⁻¹⁰, and a nontriviality cutoff q/10 on the squared norm per mode. With derivative above 0.01 and absolute mismatch below 0.8 times that derivative, it tries a local bracket of log-radius 0.25, staying within normalized distance √q of the center root, rounds in v to mesh m⁻² and tests m times the mismatch against one. This extra search is not the manuscript algorithm. It measures finite-size difficulties. Some accepted numerical solutions need not be typical. None of these diagnostics changes a threshold in the proof.

## TeX and files

The standalone build needs LaTeX with the AMS packages and hyperref. The integrated one uses the manuscript's RevTeX setup. Here Tectonic used only local cached resources. If starting with the node's installed cache, work in a private local copy of it. No source files need leave the run directory.

```sh
mkdir -p .tmp/cache .tmp/tex
if test ! -d .tmp/cache/Tectonic; then cp -a "$HOME/.cache/Tectonic" .tmp/cache/; fi
export HOME="$PWD/.tmp" XDG_CACHE_HOME="$PWD/.tmp/cache" TMPDIR="$PWD/.tmp"
cp submission/writeup.tex .tmp/tex/
tectonic -C --keep-logs --keep-intermediates .tmp/tex/writeup.tex
cp .tmp/tex/writeup.pdf submission/
python3 -B submission/code/export.py --check --integrate
python3 -B submission/code/editorial.py
(cd .tmp/proof-paper && tectonic -C --keep-logs --keep-intermediates main.tex)
./files/python -B submission/code/verify_build.py
python3 check.py submission
```

The build helpers leave the original paper unchanged. `verify_build.py` uses GNU patch and pdftotext and takes about 15 seconds. It applies the patch at zero fuzz to copies, checks label uniqueness and detects unresolved references or overfull boxes. It takes a copy of each built target for two further cached TeX passes and a fresh PDF rendering. It compares auxiliary files and extracted text. Tectonic may hit its repeat limit on the RevTeX bibliography, which is why this stability check is separate. `python3 -B submission/code/check_audit.py` checks source labels, extra labels, snippet identity, edit numbers, metadata, and the run-root report if available. With `--sync` it refreshes that report with adjusted local links. It takes less than a second. `export.py` without `--check` refreshes the five snippets from the standalone source. The checker tests format only.

## Supplementary numerical audits

### Censoring the full mask

Run `python3 -B submission/code/tail.py` to regenerate [tail.txt](tail.txt) using both `high` rows in about 33 seconds. These two rows had only click-cap exclusions. Let $B$ be the event that the number of clicks exceeds 18. Each fixed mask contributes a nonnegative amount to the unconditional mutual information because $\mathbb E_U L=1$ for its own normalized likelihood and $x\log x$ is convex. Revealing the photon count separately at each such mask gives an upper bound by the log-sum inequality. Conditional on a particular photon count $n$, for any one specified mask of size $h$ of positive probability, Jensen's inequality under the circuit law of density $L_{n,h}$ gives
\[
  0\le \mathbb E_U[L_{n,h}\log L_{n,h}]
     \le \log \mathbb E_U L_{n,h}^2.
\]
Multiply the latter bound by $\Pr(n,h)$ from C1, sum over $h>18$ and $n\le92$ and divide by m. Each omitted n contributes at most $\Pr(n)\log 2$ per mode by the entropy bound on the entire mask. The script adds this remainder. It bounds the population contribution of the excluded masks, independently of estimation of the other masks. The probability used to weight their retained complement is calculated up to the displayed number tail. The estimates of the retained part still have Monte Carlo and floating point error. Adding the population upper bound to an estimate does not produce a confidence limit.

Only this supplementary diagnostic uses the C2 two-copy formula and C3 spin probabilities in addition to C1. Here is the exact finite calculation of the test spin probabilities needed in C2. In a color rotation with cosine $\sqrt{x}$ and sine $\sqrt{1-x}$, the diagonal entry on a two-color occupation $(a,b)$ is
\[
 \sum_j (-1)^j \binom aj\binom bj x^{(a+b)/2-j}(1-x)^j.
\]
Indeed the two creation polynomials must exchange the same number of factors in either direction. In the product over h occupied sites the total exchange is t. Average independently over positive compositions of n in both colors. For $t>0$ there are $\binom hr\binom{t-1}{r-1}$ choices of the exchange list with r positive parts. For one color the generating function of its occupation weights is $y^{t+h-r}(1-y)^{-t-h}$, by summing $\binom aj y^a$ over $a\ge1$ at each site. The coefficient at n is $\binom{n+r-1}{t+h-1}$. Hence the resulting diagonal trace polynomial is
\[
 G(x)=\frac{1}{\binom{n-1}{h-1}^2}
 \sum_{t=0}^n (-1)^t v_t x^{n-t}(1-x)^t,
 \quad v_0=\binom{n-1}{h-1}^2,\qquad
 v_t=\sum_{r=1}^{\min(t,h)}
   \binom hr\binom{t-1}{r-1}\binom{n+r-1}{t+h-1}^2\quad(t>0).
\]
On the zero-weight color line of spin J the diagonal is the same single-site polynomial with $a=b=J$, namely $P_J(2x-1)$ by Leibniz's rule in the Legendre Rodrigues formula. Thus C2 gives $G(x)=\sum_J p_M(J)P_J(2x-1)$ and orthogonality gives $p_M(J)=(2J+1)\int_0^1 G(x)P_J(2x-1)\,dx$. The script integrates each term as a beta integral in integers over $(n+J+1)!$. It checks the signs and sums and the special cases of one site and one photon per site. For $k=4,8$ and $\nu=4/5$ the probabilities are rational. To round the log upward, divide a rational argument by a power of two into $[1,2)$, round up on a $10^{-16}$ grid, and bound $2\operatorname{atanh} y$ at $y=(x-1)/(x+1)$ by its first 18 terms plus $2y^{37}/(37(1-y^2))$. The displayed decimal results are numerical. The coarse inequalities in the script use exact comparisons.

### Independent paired spectral check

After building `deletion.so`, run `./files/python -B submission/code/pairaudit.py` with six cores to regenerate [pairaudit.txt](pairaudit.txt) in about 202 seconds. Each row block specifies m, k, even total n, prefix fraction and sample size. For each trial draw the circuit from Haar, delete n photons sequentially from the sector state and count the resulting multiplicities. Keep the number of unread photons and the number of distinct prefix clicks. Draw a separate frame by H.1 at these same counts and permute its rows into prefix order. Compare the top two squared Takagi values, the clicked and unread fractions of the normalized initialization energy and the relative linear residual at $\nu=n/k$ using identical deterministic evaluations. All five quantities are invariant under rotations within the dark, click and unread groups. For a negative control the last row uses $m\sum_{i\text{ clicked}} (|w_i|^2/\|w\|^2)^2$. The latter need not survive these rotations. In particular one cannot feed the rotated data to sitewise nonlinear pilot updates as though they were optical records. The difference is direct minus rotated. Its SE uses the paired differences and the last column divides by this SE, without multiple-comparison correction. Seeds are [7010112, configuration index, trial index] with zero-based indices.

### Stratified full-mask likelihood

Run `./files/python -B submission/code/directmask.py` with six cores after building `deletion.so` and `subsets_hi.so`. The recorded run took 183 seconds. The [observations](directmask.txt) use $m=400,k=8,\nu=4/5$. The original `high` sample had 35 cap hits, unusually many under the C1 law. Thus this independent calculation draws a fresh circuit and a true mask at each prescribed even total $n=2,4,\ldots,24$ using sequential deletion. It evaluates the *unconditional* probability of each retained mask only once. Specifically, in the full-bit formula above $b=0$ in the Gaussian integral, the all-vacuum factor is $(1+\nu)^{-k/2}$ and $B=\operatorname{diag}(\lambda,-\lambda,\ldots)$ by orthonormality of the active columns. Build K directly from the clicked rows and use 192 binary digits in every alternating sum after forming this matrix. The guards on this computation are numerical. The seeds are [71112027, n, trial index]. At each n use the larger of 32 and the nearest integer to $8000\Pr(n)$. A trial with $h>18$ contributes zero. The column mean_ll averages these observed contributions in nats per mode, including the zeros. Average over the strata with exact number weights and combine their estimated variances with squared weights. Here SD uses the divisor one less than the number of trials per stratum. The vacuum log ratio is zero.

For the missing part of the retained expectation put $p=\Pr(n>24,h\le18)$. The C1 calculation through 120 plus the entire remaining number mass gives $p<5\times10^{-8}$. Let $Q$ be Haar times the unconditional mean mask law, L the unconditional mask likelihood ratio and R the density relative to Q of the subprobability with these counts. Thus $R\le L$, $\int R\,dQ=p$. Jensen gives $\int R\log L\,dQ\ge p\log p$. Every mask of size 1 through 18 has mean probability at least $\Pr(n=18)/\binom{417}{18}$ by just this term of C1. This bounds the positive contribution by p times the negative log of that quantity. Divide both bounds by m. These count-tail estimates are separate from the larger omitted contribution from $h>18$ in `tail.py`. The latter includes all photon sectors.

The strata at 22 and 24 photons had zero retained observations. Their printed empirical errors therefore omit all uncertainty in these two strata. Run `./files/python -B submission/code/zero_strata.py` (about one second) to apply the same population bounds with all strata above 20 treated as omitted. The [result](zero_strata.txt) bounds this extra retained contribution between −0.00000208 and 0.0000169 per mode, independently of the reported simulation error for the smaller totals.

### Location of the click-cap excess

Run `./files/python -B submission/code/prefixcap.py` on two cores with the subset libraries, about 164 seconds here. [Results](prefixcap.txt) retain the `high` seeds for the first 1,200 trials and change the first seed component to 916021 for a fresh cohort. Stop each trial at the t-th click or report that it did not occur. The latter case has zero chance of passing 18 clicks for the tested $t\le14$. For a t-th click in position s counted from one, the first s bits are known and the probability of this specific prefix given h total clicks after Haar averaging is
\[
 \binom{400-s}{h-t}/\binom{400}{h}.
\]
Weight these probabilities by the C1 law of h through 400 photons and normalize. Sum over $h>18$ to get the conditional risk. At $t=0$ use no data. The omitted number probability is bounded by a geometric sum starting with the first dropped term since consecutive ratios decrease. It is below $10^{-62}$, while any feasible prefix here has probability above $10^{-31}$ by the $h=t$ term alone. The predicted count sums the individual conditional risks. Independent circuits and draws make the conditional count distribution a convolution of Bernoulli laws with these probabilities, used for the last column of the original cohort. This is a post-hoc diagnostic, with nested tests on the same draws. The calculation conditions only on partial masks and averages the circuits. It cannot be used as a posterior at a fixed U.

For a fresh full replicate of the 400-mode high-precision run, start with no `high_extra.jsonl` in the code directory and use the following command. As for all driver runs with a nonzero `--start`, this appends the indicated configuration. For repeat checks choose a fresh suffix to leave the archived summary intact.

```sh
./files/python -B submission/code/run.py high --start 1 --suffix _extra --seed 916021 -j 6
```

This experiment uses the first 1,200 of the fresh partial-mask seeds and extends to full masks with click cap 18. Its result is [high_extra.jsonl](high_extra.jsonl), with a recorded duration of about 404 seconds. The 18 primary driver groups exclude this supplemental run.
