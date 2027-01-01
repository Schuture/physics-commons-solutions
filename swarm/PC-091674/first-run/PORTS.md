# An optimal network with the minimum number of count categories

**Proved.** In the model of [NOTES.md](NOTES.md), one fixed optical network with just $m+1$ outcome labels per photon attains the quantum threshold to constant factors at fixed tolerance as $m\to\infty$, uniformly on $0<\Delta\le1/4$. It uses a common rotation of the first $k+1$ phased Legendre pupil modes within each parity, $k=\lceil m/2\rceil$, then interferes adjacent rotated modes. No other setting is needed. In contrast, any one fixed single-photon measurement with at most $m$ labels, repeated independently, has worst-case risk at least 1 for every photon budget.

This counts distinguishable outcomes. A label may pool multiple optical channels, and all photons including those outside the selected span produce labels. The lower bound concerns a fixed measurement. It would be inappropriate to count only two labels in a series of different binary tests while letting the estimator use the setting identities for free.

## 1. Why at least $m+1$ labels are necessary

Let $p_i(u)$ be the probabilities of the labels given a point $u$, with $\sum_i p_i=1$. There is a real polynomial $P$ of degree at most $m$, unit norm in $L^2(\lambda)$, orthogonal to all $p_i$ if there are at most $m$ labels. In particular it is orthogonal to 1. Its positive and negative parts each have integral $a=\|P\|_{L^1(\lambda)}/2\le1/2$. Normalize each part by $a$ and use it as a density relative to $\lambda$. These two objects give identical label probabilities but their target vectors differ by $1/a\ge2$ in Euclidean norm, by Parseval on polynomials. The average of the two risks is at least a quarter the squared separation, by expanding about the midpoint.

## 2. The optical design

Use the matrix $B$ from (5) with $c=\Delta$, negative sign and uniform pupil, using the phased modes $(-i)^j a_j$ as the pupil basis to make the matrix real. Retain rows $0,\ldots,k$. Orthogonalize its columns $0,\ldots,k$ in increasing order by ordinary Gram–Schmidt. The columns are independent by (5). Use the resulting orthonormal modes $q_j$ with signs chosen for positive diagonal. Put
$$
 h_j(u)=\langle q_j,\psi_u\rangle,\qquad F_j=\ell_j h_j,
$$
where $\ell_j>0$ is chosen so the coefficient of $T_j$ in $F_j$ is 1. All lower Chebyshev coefficients of $F_j$ vanish by the construction. The functions are real.

Send fractions $a_j^-,a_j^+$ of mode $q_j$ downwards and upwards respectively (the superscripts here denote split fractions). Choose
$$
 a_0^-=0,\quad a_0^+=1,\qquad
 a_j^-=a_j^+=1/2\quad(1\le j\le k),
$$
except at **odd** $m$, where $a_k^-=1,\ a_k^+=0$. For $1\le j\le k$ interfere the upward beam from $j-1$ with the downward beam from $j$ at a balanced splitter. Use two labels $(j,+),(j,-)$ with conditional probabilities
$$
 p_{j,\pm}(u)=\tfrac12\left|\sqrt{a_{j-1}^+}\,h_{j-1}(u)
 \pm\sqrt{a_j^-}\,h_j(u)\right|^2+
 \tfrac12{\bf1}_{j=1}\left(1-\sum_{r=0}^k h_r(u)^2\right).
$$
In other words, split the entire orthogonal complement equally between the first two labels, adding intensities incoherently. At even $m$ use one more label for the remaining direct beam from $k$, of probability $a_k^+ h_k^2$. These probabilities sum to 1. There are $2k+1$ labels for $m=2k$ and $2k$ for $m=2k-1$.

## 3. Control of the rotated responses

Use the notation of [PRECISION §1](PRECISION.md), including $K$ there, with the same harmless row phases as $B$. Write $s_j=s_j(\Delta)$ and $d_j=\sqrt{s_j}$. We prove
$$
 \ell_j\asymp s_j^{-1},\qquad
 F_j=T_j+\sum_{r\ge1} e_{jr}\frac{d_{j+2r}}{d_j}T_{j+2r},\qquad
 \sum_{r\ge1}\frac{|e_{jr}|}{1+{\bf1}_{j=0}}<0.1,\quad
 \sum_{r\ge1}r\frac{|e_{jr}|}{1+{\bf1}_{j=0}}<0.112 . \tag{N1}
$$
Thus the inversion bounds in that appendix will apply unchanged. We give the details of the estimate since changing from a separate cutoff for each mode to one orthogonal basis has to preserve the shot noise.

Fix $j$ and use indices of its parity throughout. Let $I$ be the indices through $j$, $H$ the higher ones through $k$. By construction $v=\ell_j q_j$ is the minimum-norm solution of
$$
 v^* B_{I\cup H,I}=\alpha_j e_j^\mathsf{T},\qquad \alpha_j=1\ (j=0),\quad
 \alpha_j=1/\sqrt2\ (j>0),
$$
since it lies in the span of these columns. Here $e_j$ denotes a coordinate vector. With $c_j=\alpha_j/(d_j\Lambda^\nu_j)$, set $b^*=v^* D\Lambda^\lambda/c_j$, so that $b^* K_{I\cup H,I}=e_j^\mathsf T$. The estimates before (P3) in PRECISION give maximum absolute row and column sums $<0.18$ for $K$ minus its diagonal phase matrix, also when restricted to any block. Hence $\|K_{II}^{-1}\|\le 1/0.82$ in Euclidean operator norm and in maximum absolute row sum. Using the solution supported on $I$ alone gives $\|v\|\le c_j/(0.82d_j)$, since $1\le\Lambda^\lambda_i<1.26$.

The column span defining $v$ is the graph of
$$
 B_{HI} B_{II}^{-1}= D_H\Lambda^\lambda_H K_{HI}K_{II}^{-1}
  (\Lambda^\lambda_I)^{-1}D_I^{-1}.
$$
Its operator norm is at most $1.26(0.18/0.82)d_{j+2}/d_j<0.013$ by (6). Thus $\|v_H\|\le0.013\|v\|$. Cauchy–Schwarz gives
$$
 \sum_{s\ge1}(1+s)|b_{j+2s}|
 \le \frac{1.26\cdot0.013}{0.82}
 \left(\sum_{s\ge1}(1+s)^2 (d_{j+2s}/d_j)^2\right)^{1/2}<0.0021 ,
$$
where $b$ is zero beyond $k$. Use $d_{j+2s}/d_j\le (1/22)(1/16)^{s-1}$. Solving for $b_I$ gives $\|b_I\|_1\le(1+0.18\cdot0.0021)/0.82<1.221$. In particular $|b_j|\ge1-0.18\|b\|_1>0.77$, giving the other bound on $\ell_j$.

For $r\ge1$, $e_{jr}/(1+{\bf1}_{j=0})=b^* K_{I\cup H,j+2r}$, including the leading-coefficient and $T$ normalization ratios as in (P3). From $I$ the contribution has magnitude at most $1.221\cdot1.097 u_r<1.34u_r$ by that proof. The weighted row sum of $K$ with weight $1+|p-q|/2$ at $(p,q)$ is at most $[(1+t)e^t]^2<1.64$, $t=\Delta/2$. This follows from the triangular factors bounded entrywise at distance $2r$ by $t^r/r!$ and submultiplicativity of the weight. Thus the contribution from $H$, summed in absolute value with weights $1+r$, is at most $1.64\cdot0.0021$. Combining with $\sum_{r\ge1} u_r<0.071$ and $\sum_{r\ge1} r u_r=t e^t-t/2<0.080$ proves (N1). In particular $|h_j|\lesssim s_j$ uniformly.

## 4. Count reduction

All formulas can be applied directly to the fractions of counts in the $m+1$ categories. For the proof use indicators $I_{j,\pm}$ of one photon's labels, and $I_*$ for the direct beam if present. For the odd products take
$$
 D_j=\frac{I_{j,+}-I_{j,-}}{2\sqrt{a_{j-1}^+ a_j^-}}.
$$
For the squares set $S_k=2I_*$ at even $m$ and $S_k=0$ at odd $m$. For $j=k-1,\ldots,1$ use
$$
 S_j=\frac{I_{j+1,+}+I_{j+1,-}-a_{j+1}^- S_{j+1}}{a_j^+}.
$$
Conditional on $u$, $D_j$ has mean $h_{j-1}h_j$ and root second moment $O(s_{j-1})$ by (N1), also for $j=1$ since $s_0=1$. The mean of $S_j$ is $h_j^2$ at even $m$. At odd $m$ the error is at most $2^{k-j}h_k^2$. Each $S_j$ has root second moment at most $C\sum_{r\ge j}2^{r-j}s_r\lesssim s_j$ by the recursion. The sum in the first pair containing the complement is never needed.

Use all positive indices $l\le m$, with $a=\lfloor l/2\rfloor$, $b=\lceil l/2\rceil$, $w_l=s_b$ and $\gamma_1=1$, $\gamma_l=2$ otherwise. Form
$$
 Y_l=w_l\gamma_l\ell_a\ell_b
 \begin{cases}D_b & l\ \mathrm{odd},\\ S_b & l\ \mathrm{even}.\end{cases}
$$
These have bounded second moments independent of $m,\Delta$. Their desired expectations are the averages over $\mu$ of $w_l\gamma_l F_a F_b$. For odd $m$ the missing top square affects only even rows $l=2j$ and produces errors at most $C2^{k-j}s_k^2/s_j\lesssim s_k^2/s_{k-1}$ there.

Compute a constant vector and a matrix $G$ by expanding $w_l\gamma_l F_a F_b$ in $T_i$ for each row. Keep the $i=0$ terms as the constant, and divide the coefficient at each $i\ge1$ by $w_i$ for $G_{li}$. Thus the unknowns operated on are $\xi_i=w_i\int T_i\,d\mu$. By (N1) the proof after (P3) in PRECISION gives maximum absolute row sum of $G-I$ less than $0.71$. Indeed its product estimate uses only the bounds $0.1,0.112$ on the sums and first moments of the absolute correction coefficients of each factor separately, with the same exception at index zero. All terms preserve parity.

Subtract the constant from the sample mean of $Y$, invert the section of $G$ on $1,\ldots,m$, divide coordinate $j$ by $w_j$, and convert the Chebyshev moments to Legendre by (8). The inverse row sums are bounded by $1/(1-0.71)$. Each scaled coordinate before division thus has standard deviation $O(n^{-1/2})$. For the parity ending at degree $d$ (omit an empty parity), its bias is $O(w_{d+2})$ because the omitted $\xi_i$ of that parity are bounded by $w_{d+2}$. This also covers the error $O(s_k^2/s_{k-1})$ in the even rows at odd $m$, since then $w_{d+2}=s_k$ for those rows.

For each parity the sum of $\sqrt{m-j+1}/w_j$ over its positive degrees through $d$ is $O(1/w_d)$ by (6). Applying (8) and the triangle inequality thus gives total variance $O(1/(n s_k^2))$ and bias norm $O(\Delta/k)$ as $w_{d+2}/w_d=O(\Delta/k)$. This proves the asserted achievability at fixed tolerance. The bound uses all incident photons. The necessary count follows from the unrestricted converse in [NOTES §3](NOTES.md).

## 5. Finite designs with exact certificates

**Computer-assisted, certified.** A finite version uses the same counting network with tunable downward fractions and a calibration based on polynomials. With $m=4$, $\Delta=1/4$, $\tau=0.1$, the five-category network needs at most **94,524,357** incident photons, yielding at least a factor **177** over any camera estimator. With $m=6$ at the same width and tolerance it suffices to use seven categories and **207,695,752,805** photons, a factor of at least **349,971**. These use the camera lower bounds in [CERTIFICATES.md](CERTIFICATES.md). Section 6 gives a simple order-four setting with a slightly more conservative guarantee and a six-decimal readout.

From the run root use

```sh
python3 -B submission/ports.py 4 1/4 --full
python3 -B submission/ports.py 10 1/4 --through
python3 -B submission/ports.py 10 1/10 --through
python3 -B submission/verify_ports.py
python3 -B submission/five.py
```

The two tables are [ports_quarter.csv](ports_quarter.csv) and [ports_tenth.csv](ports_tenth.csv). The full option gives rational rows in the same pupil convention as CERTIFICATES §1. The following algorithm proves the inequalities for every design that passes its bias check.

**Preparation.** In the orthogonal pupil basis $\chi_j=(-i)^jP_j$ use the same inverse of the low Taylor coefficient matrix as CERTIFICATES §1, now with last pupil index $k$ and default Taylor degree $2k+10$. At even $m$, $k\ge2$, subtract $\alpha$ times row $k-2$ from row $k$. Default $\alpha=3/16$. At remaining orders use zero tilt. Orthogonalize the rows from the highest index downwards using the pupil inner product. The resulting rational rows $v_j$ have squared norms $N_j=\sum_i v_{ji}^2/(2i+1)$, the field norm_squared. Use the unit modes $q_j=v_j/\sqrt{N_j}$. At zero tilt the descending orthogonalization of the inverse rows gives the same signed directions as ascending orthogonalization of the original calibration columns in orthonormal coordinates, since each inverse row is dual to the corresponding column. The finite proof needs only orthogonality and the checked responses.

Set $d_j=a_j^-$ from the field down, $u_j=1-d_j$. The default is the split in §2 except $d_k=1/4$ for even $m$. The choice of tilt $(1-d_k)/(16d_k)$ at even order uses (C3) to reduce the largest joint second moment. Let $D_j$ now denote the fraction of photons in the plus output minus the fraction in the minus output of pair $j$, and $S_j$ the sum of the two fractions. Let $S_*$ be the direct top fraction if present. Define the vector
$$
 Z_0=1,\quad Z_{2j-1}=\sqrt{\frac{N_{j-1}N_j}{4u_{j-1}d_j}}D_j,\qquad
 Z_{2j}=\frac{N_j}{u_j}
 \begin{cases}
 S_{j+1} & j<k,\\
 S_* & j=k,\ m=2k .
 \end{cases}
$$
Use only indices through $m$. The positive multipliers of the count fractions have squares given by gains_squared. With $W$ from P_weights the estimator is $\sqrt{2i+1}\sum_{l=0}^m W_{il}Z_l$ at degree $i$.

**Bias check.** For ideal unnormalized mode responses $f_j=\langle v_j,\psi_u\rangle$ the pointwise means of these statistics are
$$
 1,\qquad \Re(\bar f_{j-1} f_j),\qquad
 |f_j|^2+\mathbf1_{j<k}\frac{N_j d_{j+1}}{u_j N_{j+1}}|f_{j+1}|^2
$$
at zero, odd and even indices respectively. Replace the amplitudes by their Taylor polynomials for the design. The coefficient matrix of the resulting means through degree $m$ in the $T$ basis is inverted to express $P_i$, defining $W$. The exact bound on each bias is the sum of absolute Chebyshev coefficients of the polynomial discrepancy from $P_i$, plus the product error bounds of CERTIFICATES §1 multiplied by the absolute weights in this linear reconstruction. As there, for polynomial $F_j$ the uniform amplitude error is bounded by
$$
 E_j=\overline{\sqrt{N_j}}\left(\Delta^{L+1}/(L+1)!+\epsilon\right)
$$
at truncation degree $L$, with $\epsilon=0$ or a specified Hilbert mode error as in [BENCH §3](BENCH.md). Thus $A_j=\|[T]F_j\|_1+E_j$ gives the individual product bound $A_i E_j+A_j E_i$. Multiply the squared bias bounds by $2i+1$ and sum.

**Noise check.** Remove the constant output column. Each label in pair $j$ then activates one odd and at most one even column, indices $2j-1$ and $2j-2$ when positive. They have disjoint output coordinates by parity. The squared Euclidean length of the per-photon output is therefore the same for both signs. Denote it by $C_j$, the sum over active indices $l$ of the squared count multiplier times $\sum_i(2i+1)W_{il}^2$. Define $C_*$ similarly at the unpaired output if present using column $m$. These are the event_cost entries. A photon gives exactly one label. Hence its expected squared length at a point equals
$$
 C_1+\sum_{j=2}^k(C_j-C_1)
 \left(\frac{u_{j-1}}{N_{j-1}}|f_{j-1}|^2+\frac{d_j}{N_j}|f_j|^2\right)
 +\mathbf1_{m=2k}(C_*-C_1)\frac{u_k}{N_k}|f_k|^2 .
$$
Using total probability one incorporates the complement correctly. Apply the same polynomial substitution and add the absolute error bound $2A_i E_i$ times the absolute combined multiplier of each $|f_i|^2$. Before summing absolute Chebyshev coefficients of the polynomial part one may add
$$
 C\big(\sin(k\theta)+\alpha\sin((k-2)\theta)\big)^2,\qquad u=\cos\theta,
$$
where $C\ge0$ is the reported sine_slack. This nonnegative polynomial can remove large oscillating terms by (C3), while preserving an upper bound. Its Chebyshev coefficients are computed by the sine product identity. Call the final upper bound $V$. With squared bias bound $B^2$, use $n=\lceil V/(\tau^2-B^2)\rceil$. As usual this charges every photon.

The independent verifier computes the amplitudes by integrating pupil polynomials in monomial coordinates. It checks all orthogonalities, reconstructs the gain and error terms directly from each pair probability, and verifies the additional nonnegative polynomial via the Chebyshev recurrence of the second kind. The tables are checked by rational arithmetic.

## 6. Five detectors and a six-decimal readout

**Computer-assisted, certified.** At $m=4$, $\Delta=1/4$, $\tau=1/10$ take the phased PAD modes $e_j=(-i)^j a_j$ and set
$$
 L=(81\sqrt5\,e_0+e_2)/\sqrt{32806},\qquad O=e_1,\qquad
 D=(-e_0+81\sqrt5\,e_2)/\sqrt{32806}.
$$
Send all $L$ and half of $O$ in power to a balanced interferometer A. Send the remaining half of $O$ and one quarter of $D$ in power to a balanced interferometer B. Count the remaining three quarters of $D$ directly. Split the complement equally between the two A labels as in §2. The five count categories are $A_+,A_-,B_+,B_-,D_{\rm dir}$. Let $D_A=A_+-A_-$, $D_B=B_+-B_-$, $S_B=B_++B_-$. With $n$ the sum of all five counts output
$$
 \widehat\beta=\frac{1}{10^6 n}
 \begin{pmatrix}
 0&8569200&0&30416593&0\\
 -1132790&0&326797723&0&536729552\\
 0&-283552&0&6979628104&0\\
 -3479841&0&416028907&0&201443724915
 \end{pmatrix}
 \begin{pmatrix}n\\D_A\\S_B\\D_B\\D_{\rm dir}\end{pmatrix}.
$$
Use these integers as printed. The sufficient entering count is **95,110,783**, at least a factor **176** below the camera lower bound. With the same type of mode uncertainty as BENCH §3, namely Hilbert distance at most $10^{-5}$ for each of the three orthonormal realized modes including phase, the count **101,004,814** suffices, a factor at least **166**. The fractions, count definitions and rotation here belong together. The separate three-arm design in Appendix G uses different settings.

**Proof of rounding guarantee.** The fixed-rotation option in ports.py uses the rational $\chi$-basis rows $(1,0,1/81),(0,1,0),(-1,0,405)$ giving these normalized vectors. The script five.py runs the direct verifier on the ideal linear reconstruction of §5 for these modes and the reduced tolerance $0.099998$. Each actual count multiplier including the factor $\sqrt{2i+1}$ and reconstruction coefficient is a signed square root of a rational in absolute value. By integer squaring five.py checks that the entries displayed after division by $10^6$ are within $0.5\times10^{-6}$ of the ideal entries. For each individual photon at most two nonzero terms occur per row including the constant. The Euclidean change for that photon, and hence for the average, is at most $2\times10^{-6}$. The $L^2$ triangle inequality proves the claim. For an upper bound linear in $1/n$ after rounding, use
$$
 (\sqrt{B^2+V/n}+\eta)^2\le
 \frac{B^2+V/n}{1-\eta/\tau}+\frac{\eta^2}{\eta/\tau},
 \qquad\eta=2\times10^{-6}.
$$
This is Cauchy–Schwarz and has the same sufficient threshold. The [offline worksheet](workbench.html) uses this bound.


To apply the printed matrix to five raw counts from the run root, use

```sh
python3 -B submission/worksheet.py --five 49829170 49824849 172351 172615 1015
```

The arguments follow the detector order $A_+,A_-,B_+,B_-,D_{\rm dir}$. These illustrative integers sum to 100 million. With nominal calibration the resulting bound on expected total squared error is 0.009512710725 rounded upwards. The four brackets enclose the arithmetic results to eight decimal places. They do not measure statistical uncertainty. The worksheet handles the two possible calibration assumptions separately.
