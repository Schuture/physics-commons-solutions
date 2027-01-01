# Paid calibration without losing a factor in the count

**Theorem 27. Proved.** In experiment 2 of [REFERENCES](REFERENCES.md), a known power bound $\mathbb E\|U-I\|^2\le z\le1/64$ and known efficiencies suffice for a single procedure using at most
$$
      C_\tau T_m(z)^2\quad\text{detected resources in each arm}     \tag{J6}
$$
(scene and references). The rotation law is unknown. The procedure uses individual measurements, classical control and pure point probes, with no noiseless observations. The result includes every $0<\Delta\le1/4$. In particular **the constant-factor law (F1) holds for total cost with unknown rotations** at equal efficiency, even under the almost-sure cap by the B2 lower bound. In the range $z\ge e^{-\gamma L}$, fixed $\gamma<1$, (J1) shows that each budget individually must be of this order. In that range, with unequal efficiencies the optimal total incident budget is comparable to $(1/\eta+1/\eta_0)z/(m S^2)$.

[SPLIT](SPLIT.md) proves a sharp two-budget theorem and [POINTS](POINTS.md) removes the extra command options. For the construction in this chapter the reference commands include the object support, and for $z>e^{-L/2}$ may also use tilt commands $e_x$ on $|x|\le C m^2(1+L)^2$, with the *same* random rotation law and known photon budget. Alternatively one may use calibrated pure superpositions of pupil modes through degree $6m$ instead of these wider tilt commands. Only in-support point references are used for smaller $z$. See A5 for a leading-exponent guarantee using in-support commands throughout. Construction cost, detector dead time and stability over the calibration range are separate physical questions.

### Why an initial fit is followed by a new reference

The initial data will locate an approximate image and provide control of its optical error up to a polynomial factor in the count. Using this fit directly would lose precision. Instead, prepare a new random point reference *drawn from the fitted image*. Use the same observable on it and the scene. Their difference removes the unknown offset on that image. Remaining errors involve the action of the channel error only on a **difference of nearby optical states**, allowing much weaker process calibration.

Use $T=T_m(z)$, $\Pi$ as in B2 and $N=C_\tau' T^2$ in each of a fixed number of independent batches, with integer rounding of incident counts when appropriate. Write $w(K)=r(K)+\sqrt z\|K\|$. The B2 construction gives a list of compressed ideal observables $K_i$ with vector multipliers $v_i$ and a known offset as in (J3) with $y=z$. The ideal vector bias is $o(1)$. The list can be fixed independently of the unknown channel. Use $\mathcal E$ for the actual channel on trace class. Then
$$
 \|\mathcal E-I\|_{1\to1}\le2\sqrt z,\qquad
 \operatorname{tr} \mathcal E(\rho_\mu) K^2\le w(K)^2             \tag{J7}
$$
by expanding one unitary difference at a time in the first estimate, and by the triangle inequality in root mean square for the second. These inequalities hold without knowing a mean unitary.

In the proof $\mathcal P$ in a bound denotes an unspecified polynomial in $m,1+L$, possibly different at different occurrences. It satisfies $\mathcal P=e^{o(L)}$ uniformly in width. We have
$$
         e^{L/2-o(L)}\le T\le e^{L+o(L)}
$$
by (F1), with an additional lower bound $T\gtrsim\sqrt{z/m}/S$ when useful. All statistical claims about preliminary fits below hold simultaneously outside an event of probability at most $e^{-m}$ for sufficiently large $m$.

## 1. Locating an approximate image

From separate scene and in-support probe data choose a probability $\widehat\mu$ such that, with $D=\rho_\mu-\rho_{\widehat\mu}$ and $i,j$ in the phased Legendre basis,
$$
 \begin{split}
 \|D\|_1&\le \mathcal P/\sqrt N,\\
 |D_{ij}|&\le \frac{\mathcal P}{\sqrt N}
       \left(\frac{\Delta^q}{q!}+\sqrt z\right),
       \quad q=\min(i,j),\quad 0\le i,j\le6m.                     \tag{J8}
 \end{split}
$$
Only polynomially many response settings are needed. Here are details including how the high-index precision is obtained.

Test the rank-one effects on each index and on the two-phase normalized superpositions of each pair, with their opposite signs, as in A5. For a pair with smaller index $q$ (or the single index) each probability is at most $C(\Delta^q/q!+\sqrt z)^2$ by Taylor orthogonality and (J7). Use these tests both on the scene and at the $8m+1$ Chebyshev root inputs on the support. Use known efficiencies, dividing the success count by expected detected exposure in its setting. On splitting budgets equally, the simultaneous statistical errors per integral or point are bounded by
$$
       \mathcal P\left((\Delta^q/q!+\sqrt z)/\sqrt N+1/N\right)
$$
by (K7), with a sufficiently large multiple of $m+\log(1+L)$ in the exponent. Interpolate each response on the interval. Interpolation at the roots has operator bound at most $2(8m+1)$ in supremum norm by the finite cosine coefficient formula (orthogonality follows by the geometric series). The point-projector Taylor remainder $(2\Delta)^{8m+1}/(8m+1)!$ in trace norm is $o(1/N)$, also through the channel. Thus these bounds with polynomial factors apply to every integrated response.

Choose $\widehat\mu$ by minimizing the largest standardized residual between interpolated integrals and observed scene settings, using the displayed errors without the common polynomial multiplier. The true image witnesses feasibility. The approximate measurable choice of A5 is available and the pilot can be sampled from a finite support. Thus the same error bounds up to polynomial factors apply to each entry of $\Pi\mathcal E(D)\Pi$ by pairwise polarization. Their absolute sum bounds its trace norm. On the input side $\|D-\Pi D\Pi\|_1\lesssim\Delta^{6m+1}/(6m+1)!=o(1/N)$ by Taylor projection. Now (J7) gives
$$
     \|D\|_1\le\|\Pi\mathcal E(D)\Pi\|_1+2\sqrt z\|D\|_1+o(1/N),
$$
proving the first line. To get the second line, insert this into the perturbation bound entrywise. In the very small $z$ case the additive $1/N$ in the statistical error might exceed $(\Delta^q/q!+\sqrt z)/\sqrt N$. If that happens use $|D_{ij}|\le2(\Delta^q/q!)^2$ directly. This proves (J8).

## 2. The corrected functionals

For each $K$ used by B2 we construct $\widetilde K$ supported on $\Pi$, from independent preliminary information, with
$$
 \begin{aligned}
       w(\widetilde K)&\le C w(K),\\
 \big|\operatorname{tr}\widetilde K\,\mathcal E(D)
            -\operatorname{tr} K D\big|&\le o(1)\, w(K)/\sqrt N .  \tag{J9}
 \end{aligned}
$$
The little-oh is uniform on the good event, including in the list of observables.

### 2.1. Very weak random rotations

Suppose $z\le e^{-L/2}$ and take $\widetilde K=K$. At zero the conclusion holds. For positive $z$, expansion gives
$$
 |\operatorname{tr} K(\mathcal E(D)-D)|
        \le 2\sqrt z\,\|K D\|_1 + z\|K\|\|D\|_1 .
$$
The last term is negligible by (J8). For the first term use $J=\lfloor m/40\rfloor$. We claim for some absolute $c>0$ that
$$
 \|P_{\ge J}D\|_1\le e^{-cL}/\sqrt N,\qquad
 \sqrt z\,\|K P_{<J}\|\le e^{-cL} w(K).                            \tag{J10}
$$
For the first, inside the compressed square apply the recurrence (F6) to the signed image $D$. The balanced entries used have smaller index at least $\lfloor J/2\rfloor$. Up to index $6m$ use (J8), and for entries beyond the square use point Taylor tails. Thus the bound $3^{6m}$ in this application, and even the sum over all compressed entries, are absorbed by $\Delta^{\lfloor J/2\rfloor}/\lfloor J/2\rfloor!=\exp(-L/80+o(L))$ and the small power tolerance. The rest has trace norm bounded by the projection remainder. The recurrence holds for all signed images by its proof.

For the second, express $P_{<J}$ in the synthesis basis $w_i$ of B1 §4. Its inverse is the lower matrix $R$ of B5 up to bounded diagonal factors and phases. Through index $H=\lfloor m/10\rfloor$, the contribution after $K$ has norm $\lesssim r(K)/s_H$ by $\sum s_i^2\|Kw_i\|^2\lesssim r(K)^2$ and bounded inversion. Higher rows of the inverse restricted to columns below $J$ have Hilbert–Schmidt norm $\le e^{-cL}$ by $C\sqrt{s_i/s_j}$ for row $i>H$, column $j<J$. Thus the result follows from $\sqrt z/s_H\le\exp(-L/4+L/10+o(L))$ and $\sqrt z\|K\|\le w(K)$. This proves (J10) and hence (J9). In particular a first-order coherent error of size $\sqrt z$ is accounted for even without learning its direction.


### 2.2. Larger random rotations

Suppose $z>e^{-L/2}$. In particular
$$
      \sqrt{N z}\gtrsim z/(\sqrt m S)\ge e^{L/2-o(L)}.              \tag{J11}
$$
Use extra reference data to estimate the matrices
$$
           B_j=\Pi\mathcal E(b_j)\Pi,\qquad 1\le j\le6m ,
$$
where $b_j$ is the polynomial kernel of B1 §5. We require only
$$
               \max_j\|\widehat B_j-B_j\|_1\le\mathcal P/\sqrt N . \tag{J12}
$$
Here and below the polynomial in a statistical constraint can be fixed in advance, or enlarged to $\exp(L/10)$ in this step to avoid estimating constants. We give two implementations.

**Mode inputs.** Each $b_j$ is supported on $\Pi$, of bounded Hilbert–Schmidt norm. Expand it in the rank-one states on indices and normalized two-index superpositions by polarization with polynomial coefficient sum. Test the same set of effects at the output for matrix tomography. All probabilities are bounded by one. There are polynomially many settings, so splitting a batch equally, applying (K7) and summing absolute errors gives (J12).

**Point inputs.** In the variable $x'=(s-t)/2$, write $b_j(x')$ on $[-1,1]$ as a Fourier sum of plane waves $e^{i_{\rm imag}\pi k x'/2}$ with $|k|\le C m^2(1+L)^2$ up to uniform error $o(1/N)$. Each is the point projector kernel at tilt $\pi k/4$. The coefficient sum is polynomial in $m,1+L$. Then the same tomography and error bound work since on input the omitted periodic series even has small trace norm by its absolute tail and unit trace norm of every point projector.

Here are details of the truncation. Set $a=m^{-2}$, $h=\lceil 10(1+L)\rceil$. Multiply the polynomial on $[-2,2]$ by the convolution of the indicator of $[-1-a/2,1+a/2]$ with $h+1$ uniform probability boxes of length $a/(h+1)$. This equals the original polynomial on $[-1,1]$ and vanishes outside $[-1-a,1+a]$. On that enlarged interval its polynomial factor is bounded by a constant by $|T_j(\cosh u)|=\cosh(ju)$ and $j\le6m$. The order-$r$ derivatives of that factor are bounded by $C(C m^2)^r$ by (R2) iterated. For the cutoff they are bounded by $(2(h+1)/a)^r$ through $r=h$ by differentiating a distinct box each time as a signed measure. Thus the periodic Fourier coefficients in absolute value are bounded by
$$
             C\min(1,(C' m^2 h/|k|)^h)
$$
by integration by parts. Summing beyond $C''m^2 h^2$ proves the stated remainder by the choice of $h$ and the upper bound on $T$. The even or odd phase convention makes the coefficients real by conjugate symmetry. This proves (J12) with only the stated extra point inputs.

**Solving the finite calibration problem.** The true compression of the channel on $\Pi$ is within $2\sqrt z$ of the identity in trace-norm operator distance by (J7). Its adjoint on observables is within the same distance in operator norm. Hence there exists $K'$ on $\Pi$ with
$$
 \|K'-K\|\le3\sqrt z\,\|K\|,\qquad
                 \operatorname{tr}K' B_j=\operatorname{tr}K b_j
                       \quad(1\le j\le6m).
$$
Use the adjoint inverse by the Neumann series and $2\sqrt z\le1/4$. Find a Hermitian $\widetilde K$ in the displayed norm ball minimizing the maximal absolute residual with $\widehat B_j$ in place of $B_j$. This is a finite compact problem and approximation within $\|K\|/\sqrt N$ is sufficient. A countable dense sequence and first near-minimizer give a measurable choice. Then $w(\widetilde K)\lesssim w(K)$ and
$$
 \max_j |\operatorname{tr}\widetilde K B_j-\operatorname{tr}K b_j|
                     \le\mathcal P\|K\|/\sqrt N
$$
by (J12) and feasibility of $K'$.

Finally the input contrast $D$ is within trace norm $O((2\Delta)^{6m+1}/(6m+1)!)$ of its projector Taylor polynomial through order $6m$. This polynomial kernel in $x'$ vanishes at zero and has Hilbert–Schmidt norm at most $\mathcal P/\sqrt N$ by (J8). Its supremum is at most a polynomial in $m$ times this norm. Indeed the density of $x'$ for independent uniform pupil coordinates is $1-|x'|$ and the derivative bound (R2) gives an interval of length $c/m^2$ with at least half the maximum, of mass $\gtrsim m^{-4}$. Thus its coefficients on $b_j$ have absolute sum at most $\mathcal P/\sqrt N$ by Chebyshev orthogonality. The total difference in (J9) is at most $\mathcal P\|K\|/N$ including the Taylor error. This proves (J9) by (J11).

## 3. Final measurement and loss

Conditional on the preliminary records, measure each $\widetilde K_i$ by its spectral resolution. Use fresh scene data and fresh pilots, the latter drawn independently from $\widehat\mu$ by sending point probes. For the ideal scalar $\operatorname{tr}K_i\rho_\mu$ use the known $\operatorname{tr}K_i\rho_{\widehat\mu}$ plus the difference of the two new measured means. Its error in conditional expectation is bounded by (J9). Combine with the multipliers and offset of (J3). Allocate each new batch randomly with probabilities proportional to $\|v_i\|w(K_i)$, omitting zero terms and using inverse probability weights on the counted observations. Erasures are zeros and the normalization is known detected resources. By (J7), (J9) and (J3) the conditional root variance is at most $C T/\sqrt N$. The conditional bias on the good event is at most $o(1)+o(1)T/\sqrt N$.

Project the final vector to the ball about zero of radius $2(m+1)$, containing every true vector by the Legendre bound. This can only reduce the loss. The exceptional probability $e^{-m}$ now makes a vanishing contribution to risk. Taking $C_\tau'$ sufficiently large proves (J6). The use of fresh pilots at the end is essential to the stated proof of the variance bound. No spectral information about the individual rotations or hidden flags was used.

