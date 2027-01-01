# Finite isospectral fields with certified local measurements

**Status: computer-assisted for the specified exact inputs.** The first paired draw at 128 poles and the first at 512 each admit an independent all-pole check of the finite cut spectra, at launch and downstream. This is a cross-check of the measurement on the complex field. It uses access to the exact input data. The instrument being cross-checked receives only samples of the field. The two draws are individual fluctuating samples, with no expectation of exact equality of their *empirical* initial intensities.

## What is certified

Use the two adjacent spatial intervals \([-L,0]\), \([0,L]\), at times \(0,L/2\). For each, measure the intensity integral divided by \(L\), and the number of zeros of the cut coefficient in each disk about \(c\in\{-1/2+i,i,1/2+i\}\), hard radius \(49/200\). Also measure a weighted version with weight 1 inside \(r_0=1/5\), 0 outside \(r_1=29/100\), and \(\log(r_1/r)/\log(r_1/r_0)\) between at radius \(r\). The latter equals the difference of the angular means of \(\log|a|\) at the two radii divided by \(\log(r_1/r_0)\), by Jensen's formula, even when the center is a zero. Divide by \(L\) for densities.

Write \(C\) for left minus right intensity, differenced between A and B. Use \(S\) for the same difference with left population at \(1/2+i\) and right population at \(-1/2+i\), weighted version. The hard counterpart has integer numerator \(LS_{\rm hard}\). Rounded display below, with absolute error \(<0.000001\) in the decimal columns.

| poles | \(T\) | \(C\) | \(S\) | \(LS_{\rm hard}\) |
|---:|---:|---:|---:|---:|
|128|0|0.200263|−0.078359|−10|
|128|1/2|0.608939|0.086195|11|
|512|0|−0.113962|−0.066605|−34|
|512|1/2|0.364670|0.080318|41|

The [128](results/pair_proof_128_0.json) and [512](results/pair_proof_512_0.json) outputs give all the cells, hard counts and weighted values. The integer counts are exact. The real entries in the contrast and cell measurements have absolute tolerance \(10^{-10}\). Array order in both files is profile (A,B), time (0,1/2), cell (left,right), spectral center (increasing real part), followed for the weighted values by intensity.

**Exact specification.** Use the stored binary64 arrays as dyadic rationals, component by component, in [the 128 input](results/pair_instance_128_0.npz) and [the 512 input](results/pair_instance_512_0.npz). There is one common array of distinct upper poles per pair. In (2) of [the main proof](proof.md) take \(\zeta\) from the common array named zet and \(L Y\) from yA or yB. The exact normings use exponentials of those numbers. The length is the stored length, and the exact propagation time is half of it. These define analytic soliton fields on the line. This certifies a finite field with specified rounded inputs. The random generator and the correspondence of those inputs to an ideal distribution are outside the certificate.

## Verification

From the run directory, after building the local libraries as in the README, run

~~~sh
python3 submission/code/paircheck.py --n 128 --replay
python3 submission/code/paircheck.py --n 512 --replay
~~~

The [verifier](code/paircheck.py) uses python-flint (Arb and Acb). Omit the replay flag to skip regenerating the floating samples. The proof always reads the dyadic inputs. The creation flag overwrites the corresponding input and summary and is only for rebuilding the demonstration. The 512 verification takes about twelve single-core minutes on the test machine. Add the details flag for all margin checks. Proof decisions use strict ball comparisons. Floating guesses of a good index or polynomial length are rechecked by ball inequalities.

1. At each of the three spatial boundaries, [direct](code/ballcheck.py) applies (10) of the proof in original order with **all** poles, at \(8N+512\) bits. It divides the kernel columns by their first vacuum component, updates the rest by each elementary dressing, and requires strictly positive denominators. Denote the projectors by \(P_j\) in application order. Then
\[
 M(z)=\prod_{j=N}^{1}\big[(z-\bar z_j)I-2i\eta_j P_j\big],\qquad
 D(z)=M(z)/\prod_j(z-\bar z_j).
\]
The cumulative intensity is \(4\sum_j\eta_j (P_j)_{11}\) by (11). The balanced product and subsequent polynomial tests use \(3N+384\) bits with propagated radii. For two boundaries \(A,B\) the cut coefficient is
\[
  a(z)=\frac{M_{B,11}(z)M_{A,22}(z)-
            e^{2izL}M_{B,12}(z)M_{A,21}(z)}
                 {\prod_j(z-z_j)(z-\bar z_j)} .
\]
It is entire by the original spatial initial value problem, including at the removable singularities.

2. Put \(z=c+rw\) on each circle, \(|w|=1\). For each diagonal polynomial \(q(w)\) in the numerator use root squaring
\[
      q_0=q,\qquad q_{j+1}(w^2)=q_j(w)q_j(-w).
\]
The implementation uses even and odd coefficient arrays. Each step squares the roots with multiplicity, so preserves the number inside the unit disk. If \(A_j\) is the coefficient \(\ell^1\) norm and \(D_j=2|[w^k]q_j|-A_j>0\), Rouché gives exactly \(k\) roots inside and none on the circle. The mean log of the original polynomial belongs to
\[
            2^{-j}[\log D_j,\log A_j]
\]
because angle averaging the recursion doubles the mean at each step. The verifier continues until the radius of this enclosure is below \(10^{-13}\). The two diagonal factors are treated separately. The denominator contributes its exactly checked interior roots and a log mean \(\sum_j\{\log\max(r,|c-z_j|)+\log|c-\bar z_j|\}\).

3. It remains to control the subtracted term **on the entire circle**. For each diagonal polynomial let \(p\) be the off-diagonal in its row. Multiply \(p\) by a Taylor polynomial \(e(w)\) for \(\exp(i Lr w)\). After degree \(m\) the tail is bounded by
\[
      \frac{(Lr)^{m+1}}{(m+1)!}\frac1{1-Lr/(m+2)} .
\]
The program takes \(m+2>Lr\) and requires the bound to be less than \(e^{-Lr}/2\), hence \(|\exp(i Lr w)|\le 2|e(w)|\). To upper bound \(|p e/q|\), multiply numerator and denominator at step \(j\) by \(q_j(-w^{2^j})\). The denominator becomes \(q_{j+1}(w^{2^{j+1}})\). For the first few steps form the numerator explicitly and take its coefficient norm. Thereafter update its bound \(U_j\) by multiplication by \(A_j\). Whenever dominance holds, \(\log D_j-\log U_j\) bounds \(-\log|pe/q|\) from below. Take the best such bound for each factor, say \(a_*,b_*\). Thus
\[
           \gamma=2L\Im c + a_* + b_* - \log 4
\]
is a lower bound on minus the log of the modulus ratio of the subtracted term to the first. The checks require \(\gamma>0\) for the hard count and \(>30\) for the two weighted circles. Rouché on the numerator proves the stated counts after subtracting the denominator roots. For the log means it suffices to add radius \(2e^{-\gamma}\), by \(-\log(1-u)\le2u\) for \(0\le u\le1/2\). This permits the Jensen subtraction. No angular discretization enters this calculation.

4. The verifier checks the stored integer outputs directly. It encloses the real observations to within \(5\cdot10^{-11}\) of newly computed binary64 values and checks the stored values differ by less than \(4\cdot10^{-11}\). Decimal serialization is by round trip.

## Independent sampled-field comparison

**Status: numerical.** The replay synthesizes the field separately by the residue code with cutoff 50, then passes only its samples, spacing, intervals and probe grid to the direct-scattering routine. Use \(d\) samples per \(L/N\) and \(a\) angles per probe circle. The table gives maxima over the two targets, two times, two cells and, for spectra, all three centers. Values rounded up, including the certificate tolerance. These are errors for these specific trials.

| \(N\) | \(d,a\) | weighted density | mean intensity |
|---:|---:|---:|---:|
|128|24,48|\(4.69\,10^{-5}\)|\(1.81\,10^{-5}\)|
|128|48,192|\(3.25\,10^{-8}\)|\(4.51\,10^{-6}\)|
|128|96,384|\(1.1\,10^{-10}\)|\(1.13\,10^{-6}\)|
|512|24,48|\(1.71\,10^{-5}\)|\(1.90\,10^{-6}\)|
|512|48,192|\(7.30\,10^{-8}\)|\(4.75\,10^{-7}\)|
|512|96,384|\(1.4\,10^{-10}\)|\(1.19\,10^{-7}\)|

The JSON diagnostic named numerical_max_delta treats the midpoint outputs as references, without rounding up. It is organized as resolution by observable. The much larger statistical differences from the mean in individual trials are physical sample variation for this protocol. Population statements use the kinetic proof and separate ensemble measurements.

