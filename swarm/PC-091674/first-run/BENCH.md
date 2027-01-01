# A three-mode optical recipe for order four

**Computer-assisted, certified upper bound.** For the model in [NOTES.md](NOTES.md), take $\Delta=1/4$ and $\tau=1/10$. One fixed optical network with three selected modes and a complement is sufficient at **119,944,545 entering photons**. The camera lower bound of **16,799,157,733** at the same parameters gives a factor of at least **140**. This is a second construction sharing output channels, distinct from the general recipe in [CERTIFICATES.md](CERTIFICATES.md). The latter uses a separate setting for each product. The count here is a uniform guarantee for an ideal experiment.

### 1. Pupil optics and counting

Use a PAD sorter for the normalized modes $e_j=(-i)^j\sqrt{2j+1}P_j$ for $j=0,1,2$ in the normalized pupil coordinate, including the indicated phases. Keep track of all remaining photons as well. Rotate the two even modes and keep the odd mode unchanged. The resulting orthonormal modes are
$$
 L=\frac{96\sqrt5\,e_0+e_2}{\sqrt{46081}},\qquad
 O=e_1,\qquad
 D=\frac{-e_0+96\sqrt5\,e_2}{\sqrt{46081}} .
$$
The intensity fraction from $e_0$ into $D$ is $1/46081$. Use the same three-way split for each mode, preserving relative phases within each arm.

- **Arm A, 1%.** Count $(L+O)/\sqrt2$ and $(L-O)/\sqrt2$ separately and pass $D$ through.
- **Arm B, 33%.** Count $(O+D)/\sqrt2$ and $(O-D)/\sqrt2$ separately and pass $L$ through.
- **Arm C, 66%.** Count the three rotated modes separately.

All fractions specify probabilities for an entering photon before conditioning on any detection. Let $n$ be the total photon number. Write $d_A,d_B$ for the plus counts minus the minus counts in the first two arms. Let $c_O$ be the count on $O$ in arm C. Let $c_D$ be the combined direct counts on $D$ in arms A and C. Unused detections are included in $n$. No setting depends on the unknown image.

### 2. Data reduction

Define the calibration factors
$$
 l_0=\frac{129}{128}\sqrt{\frac{46081}{46080}},\qquad
 l_1=\frac{193}{16\sqrt3},\qquad
 l_2=\sqrt{46081}.
$$
Form
$$
 z_1=\frac{l_0 l_1 d_A}{2(0.01)n},\qquad
 z_2=\frac{2l_1^2 c_O}{0.66 n},\qquad
 z_3=\frac{l_1 l_2 d_B}{0.33 n},\qquad
 z_4=\frac{2l_2^2 c_D}{0.67 n}.
$$
Then output
$$
 \begin{aligned}
 \widehat\beta_1 &= \sqrt3\,z_1,\\
 \widehat\beta_2 &= \sqrt5\,(-1/2+3z_2/4),\\
 \widehat\beta_3 &= \sqrt7\,(-z_1/4+5z_3/8),\\
 \widehat\beta_4 &= 3\,(-23/32+5z_2/16+35z_4/64).
 \end{aligned}
$$
The sign convention is fixed by the pupil phases above. For instance the amplitude of $e_1$ for a small positive displacement is positive to leading order with the negative sign in the pupil exponential.

### 3. Verification and sensitivity to a mode error

**Proof of the certificate.** In the orthogonal coordinates $\chi_j=(-i)^j P_j$ from CERTIFICATES §1, the three scaled modes $l_0 L,l_1 O,l_2 D$ have rational coefficient rows
$$
 V=\begin{pmatrix}
 129/128&0&129/(128\cdot96)\\
 0&193/16&0\\
 -1&0&480
 \end{pmatrix}.
$$
For a point at $u$, let $f_j$ be their responses. The four expectations are, in order, the real part of $\bar f_0 f_1$, $2|f_1|^2$, twice the real part of $\bar f_1 f_2$, and $2|f_2|^2$. This follows by subtraction of the two interferometer powers and the specified arm probabilities. The responses are real in the ideal model. These products approximate $u,2u^2,2u(2u^2-1),2(2u^2-1)^2$. Substituting those polynomials into the displayed reconstruction gives the targets exactly.

Use the degree-12 Taylor polynomials of the mode responses. For any point $u$ the mode errors from Taylor truncation are at most $l_j\Delta^{13}/13!$. The bias calculation in CERTIFICATES §1 uses the resulting uniform bounds together with the exact sum of absolute Chebyshev coefficients of the polynomial residuals. The second-moment calculation there applies with live fractions $(0.01,0.66,0.33,0.67)$ instead of the four exclusive setting probabilities. Indeed an entering photon contributes a nonzero random output to at most one of $z_1,\ldots,z_4$. The measurements using arm C share its light but use disjoint detectors. A direct detector gives the even-order second moment in that proof divided by its live fraction, and either sign in an interferometer gives the same squared weight.

There is also a sufficient allowance for imperfect calibration. Suppose the realized $L,O,D$ are still orthonormal, with their phases included, and each is within Hilbert distance $\epsilon$ of its nominal value. All downstream optics and detectors are as specified. Then the absolute response errors increase by at most $l_j\epsilon$ by Cauchy–Schwarz, and the product and second-moment bounds are unchanged in form, allowing complex responses. This is a deterministic sufficient condition. It does not model background, loss, or detector noise.

Run `python3 -B submission/bench.py` from the run root. Two polynomial calculations using rational arithmetic and certified square-root upper bounds give the following inequalities.

- At $\epsilon=0$, squared bias is at most $0.0005354145$ and variance times $n$ is at most $1{,}135{,}225.4075$. Using the unrounded bounds in the script gives the count above.
- At $\epsilon=10^{-5}$, squared bias is at most $0.0014048666$ and variance times $n$ is at most $1{,}138{,}475.0688$. The certified sufficient count is **132,455,777**. The ideal camera lower bound is still more than 126 times this count.

These numbers are for a single exposure. The width and tolerance in this example are fixed. For other widths and orders use the general receiver generator.

### 4. Offline worksheet

Open [workbench.html](workbench.html) locally to use this fixed receiver and explore the bounds at the two certified widths. Select **Three arms** for this recipe. The default **Five outputs** recipe is in [Appendix I §6](PORTS.md). The chart uses the full-precision networks in Appendix I §5 for quantum sufficiency and the tables in [CERTIFICATES.md](CERTIFICATES.md) for its other bounds. The five fields for the three-arm design are integers in the order $n,d_A,d_B,c_O,c_D$. The starting values are illustrative counts without a claim of experimental origin or a specified underlying image. The setting for a possible mode error changes the guarantee only.

From the run root one can also use

```sh
python3 -B submission/worksheet.py --check
python3 -B submission/worksheet.py 120000000 4400 -265 546000 819
```

**Computer-assisted arithmetic bounds.** The input to the linear map is $(n,d_A,c_O,d_B,c_D)/n$. The program encloses all coefficients of that map. The two middle count positions have been reordered here to correspond to the columns $z_2,z_3$. Each coefficient is a signed square root of a rational. Integer square roots and squaring comparisons enclose them on the grid $10^{-24}\mathbb Z$. Multiply the lower and upper endpoints by each signed count, sort each pair before summing, divide by $n$ and round outwards to eight decimal places. The displayed brackets enclose the computed estimates. They are unrelated to confidence intervals. Rounding both risk coefficients upwards on the same fine grid gives an upper bound on expected risk. The script verifies both sufficient counts and compares every embedded coefficient and chart endpoint to its generated value. The browser applies these calculations with integer arithmetic.

