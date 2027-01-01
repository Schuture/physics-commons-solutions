# All fourteen disk coefficients with six sorted modes

**Computer-assisted theorem and bench proposal.** On the circular pupil at $\Delta=1/4$ one six-mode sorter followed by three small interferometers suffices for all 14 nonconstant normalized real Zernike coefficients through degree four. With the response tolerances below the total MSE is below **0.00923** for every incoherent density. Use 17 billion scene photons and 19 billion calibration photons, giving **36 billion** mean incident photons in all. The necessary number for total MSE 0.01 for a perfect continuous camera is at least **110,498,154,573** by [AIRY](AIRY.md). Thus the ratio exceeds **3.06** even charging the new calibration to each image. The experiment uses controlled image rotations. It is separate from the one-detector ordering test of [SQUARE](SQUARE.md).

## 1. Sorter and acquisition

Write $u=r(\cos\psi,\sin\psi)$ in the unit object disk. Use the complex representation of the real targets. For $h>0$ pack the cosine and sine coefficients into one complex number. The point target is
$$
        T_{jh}=\sqrt{(j+1)(1+\mathbf1_{h>0})}\,R_j^h(r)e^{i_{\rm imag}h\psi}.
$$
Use the following order throughout, with the ordinary radial polynomials shown.

| Index | Polynomial | Group | Normalization $G_i$ in units $10^{-7}$ |
|---|---|---|---:|
| $(2,0)$ | $2r^2-1$ | A | 71000 |
| $(1,1)$ | $r$ | A | 41800 |
| $(2,2)$ | $r^2$ | A | 35600 |
| $(3,1)$ | $3r^3-2r$ | B | 850 |
| $(3,3)$ | $r^3$ | B | 425 |
| $(4,0)$ | $6r^4-6r^2+1$ | C | 258 |
| $(4,2)$ | $4r^4-3r^2$ | C | 172 |
| $(4,4)$ | $r^4$ | C | 86 |

The targets are orthonormal in real components by angular integration and $\int_0^1 r^{2k}2r\,dr=1/(k+1)$. The sum of squared moduli is precisely the specified loss for an error vector. Each listed polynomial has modulus at most one on the unit interval by elementary differentiation. Thus returning zero costs at most $\sum_{j=1}^4 (j+1)^2=54$.

**Optical prescription.** Sort the six orthonormal pupil modes with $j=0,1,2$ and signed azimuthal orders $p=-j,-j+2,\ldots,j$. The complex mode in pupil coordinates $s,\phi$ is $\sqrt{j+1} R_j^{|p|}(s)e^{i_{\rm imag}p\phi}$, with $R_0^0=1$. Use the sign of azimuth so a positive rotation contributes the positive phase in the following formula, reversing the signed labels if necessary. Compensate the degree phase $(-i_{\rm imag})^j$. The six ideal output amplitudes on a normalized incident point are
$$
  b_j(r)e^{i_{\rm imag}p\psi},\qquad
  b_j(r)=\sqrt{j+1}\sum_{a\ge0}
                  \frac{(-1)^a(r/8)^{j+2a}}{a!(a+j+1)!}.
$$
Indeed expand the two exponentials with arguments $-i_{\rm imag}(r/8)s e^{\pm i_{\rm imag}(\phi-\psi)}$. Angular integration selects their index difference. For $|p|=j$ radial integration contributes $1/(a+j+1)$. For $(2,0)$ use $2/(a+2)-1/(a+1)=a/((a+1)(a+2))$ and reindex. Reject the remaining modes with all their photon costs.

After the sorter use the following **amplitude** taps, preserving phases.
* A receives $1/20$ of degree zero and $24/25$ of both first-degree modes.
* B receives $7/25$ of both first-degree modes and $5/13$ of all three second-degree modes.
* C receives $12/13$ of the three second-degree modes.

These are ordinary lossless splits apart from unused degree-zero light. Give the groups $n_A=3,n_B=6,n_C=3$ outputs. In each group put signed input $p$ into position $p\bmod n_g$, with the unused position in B dark. Apply the unitary discrete Fourier transform with kernel $\exp(-2\pi i_{\rm imag}kp/n_g)/\sqrt{n_g}$, $k=0,\ldots,n_g-1$. The occupied positions are distinct within each group. The interferometers can therefore be implemented by two-mode rotations and phase plates, e.g. successively zero entries below the diagonal of each prescribed unitary by row rotations, then reverse that decomposition. The sorting of six specified pupil fields into coherent paths is a separate optical operation. A calibrated spatial mode converter followed by path relays is one implementation goal. Its selectivity, loss and stability are physical requirements.

On **every** input rotate the image before analysis through the 12 angles $\varphi_l=2\pi l/12$, $l=0,\ldots,11$, with equal mean exposure. An emulated source may rotate the whole private command list. Alternatively apply azimuthal phase shifts to the six sorted modes if they realize the specified rotation at the entrance to the unknown analyzer. An actual image rotator also requires stable throughput and pointing. At output $k$ of group $g$ write $\theta_{gk}=2\pi k/n_g$. The ideal intensities before detector loss are the squares of the real sums below divided by $n_g$, at $a=\psi+\varphi_l-\theta_{gk}$,
$$
 \begin{aligned}
 A:\ &b_0/20+2(24/25)b_1\cos a,\\
 B:\ &2(7/25)b_1\cos a+(5/13)b_2(1+2\cos 2a),\\
 C:\ &(12/13)b_2(1+2\cos 2a).
 \end{aligned}
$$
Use independent Poisson photons of known mean and independent Poisson additive counts. Each incident photon contributes at most one detected event. Responses are stationary and common across input commands, including the references. A run with mean incident count $N$ produces 12 records of 12 counts $C_{gkl}$ with mean exposure $N/12$ at each rotation. For each index in the table form
$$
       X_i=\frac{1}{G_i N}
              \sum_{l,k} e^{i_{\rm imag} h(\theta_{gk}-\varphi_l)} C_{gkl}.
                                                                    \tag{Z1}
$$
At harmonics through four, the sum over rotations separates every signed harmonic of the ideal **intensity**, since the largest possible difference in frequency is eight. This works even when individual group transforms are smaller than the number of harmonics.

| Input label | Meaning | Mean incident photons in all rotations |
|---|---|---:|
| scene | Unknown disk image | 17 billion |
| 0 | Point at the center | 2 billion |
| 0.7 | Point on positive first axis, normalized radius 0.7 | 5 billion |
| 1 | Point on positive first axis, normalized radius 1 | 12 billion |

The ledger permits noisy references. At $10^7$ incident photons per second this is an hour of live time. Check detector count linearity up to the maximum rate in that group and allow shuttered switching gaps. Time sharing of unresolved points in a linear Poisson exposure is permissible if rates are integrated exactly and no private labels enter inference.

## 2. Calibration and scope of the guarantee

Use the eight entries as five blocks indexed by $h=0,\ldots,4$, retaining table order within a block. Let $z_j$ be the polynomial obtained by keeping $a=0,\ldots,6$ in $b_j/\sqrt{j+1}$. For the four products
$$
  z_0z_1,\quad z_1^2,\quad z_1 z_2,\quad z_2^2
$$
divide each by its value at radius 1. Call these polynomials $F_1,\ldots,F_4$. For a block put $F(r)=(F_j(r))_{(j,h)}$ as a column. It has length two except at $h=3,4$ where it has length one. Use the two positive reference radii $t=0.7,1$ for length two and only 1 for length one. Let $U$ be the inverse of the matrix with columns $F(t)$ at these radii. Define $l_t(r)=(U F(r))_t$.

**Fit.** For $h=0$ subtract the center observation from the scene and both nonzero references. For positive $h$ subtract nothing. Write $x$ for the resulting scene column and $\widehat M$ for the matrix of the resulting reference columns times $U$. Use $\widehat M^{-1}x$ as an estimate of
$$
                \xi=\int F(r)e^{i_{\rm imag}h\psi}\,d\mu .
$$
If a matrix is singular or its inverse exceeds the entrywise absolute guard of §4, return zero for **all** targets. Otherwise map the eight fitted entries by the fixed matrix $W$ and offset $o$ in [disk_modes.py](disk_modes.py), in table order. Its two-by-two blocks for $h=0,1,2$ respectively are $10^{-6}$ times
$$
 \begin{pmatrix}3428128&35963\\-13324529&13315050\end{pmatrix},
 \qquad
 \begin{pmatrix}1974078&25910\\-5601812&8420459\end{pmatrix},
 \qquad
 \begin{pmatrix}2424061&25422\\-9423137&12577478\end{pmatrix}.
$$
The scalars for 3 and 4 are $2.822708$ and $3.157800$. The only nonzero offset entries are $-1.732048,2.238336$ on block zero. The script bounds the norm of the point-target approximation error of this map by 0.017, using Bernstein coefficients of its squared norm on radial subintervals, including rounding allowances. Integration gives the same bias bound for any image.

**Conditions on the underlying response.** Put $M=\mathbb E\widehat M$. All the following are simultaneous sufficient conditions.
* For a point $(r,\psi)$ the expectation of $x$ differs from $M F(r)e^{i_{\rm imag}h\psi}$ by at most $b=0.00005$ in modulus **per entry**. The response on mixtures is affine.
* In every block the diagonal entries of $M$ have moduli at least $0.94$. The two off-diagonal entries in row order have moduli at most $0.015,0.75$ respectively. In particular there can be an appreciable lower-order response in the coefficient carrying high-order information.
* The summed rates per incident photon, averaged over rotations and including all noise and losses, are bounded on point inputs by the following three functions,
$$
 \begin{aligned}
       V_A(r)&=0.0023+0.008r^2,\\
       V_B(r)&=0.00012+0.0007r^2,\\
       V_C(r)&=0.000005+0.000003r^2+0.000028r^4 .
 \end{aligned}                                                     \tag{Z2}
$$
These are assumptions about the apparatus. The decision guard is part of estimation and does not validate them. In particular a large direct leak from the input bright wave into group C, coherent aberrations before sorting or gain changes during rotation can matter. Statistical validation of these conditions from the four records alone is not claimed.


## 3. Physical examples and automatic residual control

For the stated taps and transforms the script certifies the conditions for any common throughput from 0.49 to 0.51 with additive signal-independent Poisson offsets totaling at most $0.0008,0.00010,0.000004$ per incident photon in A,B,C respectively. At the example flux the last number permits a **total** additive rate of 40 Hz for C. The offsets can differ across ports, but not across rotations or inputs. A signal-independent stray photon process or a fixed background replacement with attenuation included in the effective throughput is covered. These are conditional design specifications.

The residual condition is particularly simple for an arbitrary stationary analyzer on just the six input modes, including crosstalk and any common channel with loss. Assume the incoming rotation is exact on that space and that photons in the orthogonal complement are discarded, apart from an optional constant contribution independent of the image. For one group the mean at positive frequency is the trace against a phase-weighted sum of effects, followed by the rotation average. Entries linking modes with azimuthal difference other than $h$ vanish by the 12-step sum. For $h=0$ the center is subtracted. Thus the only radial shapes, before normalization, are
$$
 \begin{array}{c|l}
 0&b_0^2-1,\ b_1^2,\ b_2^2,\ b_0 b_2\\
 1&b_0b_1,\ b_1b_2\\
 2&b_1^2,\ b_2^2,\ b_0 b_2\\
 3&b_1 b_2\\
 4&b_2^2 .
 \end{array}
$$
A constant additive process vanishes from the positive harmonics and from the subtracted zero harmonic. Any entry of the phase-weighted effect sum has modulus at most the geometric mean of the two corresponding diagonal entries of the unweighted group sum. Apply positivity per port then Cauchy–Schwarz. Both diagonals are at most one. The bright diagonal is at most $V_g(0)$ by (Z2). In particular the coefficients on $b_0^2-1$ and $b_0 b_2$ are bounded in modulus by $V_g(0)$ and $4\sqrt{V_g(0)}$ respectively, allowing both orders of the factors.

To check the residual, the alternating series gives a uniform truncation error below $10^{-20}$ in each $z_j$ with the chosen normalization. All products including the degree normalizations miss by less than $10^{-18}$. The two extra shapes $z_0^2-1$ and $z_0 z_2$ have small interpolation remainders under the map
$$
                  P\longmapsto P-\sum_t P(t)l_t .
$$
Bound each by Bernstein coefficients after subtracting the center when appropriate. In the script a further factor 2 bounds $\sqrt3$ on the second shape. The other truncated products lie exactly in the span used for that block. There are at most 36 ordered matrix terms, $\sup|l_t|\le2$, and the added allowance $10^{-15}$ before division by $G_i$ covers the combined truncation error. The resulting bounds are below $10^{-7}$ in normalized response. Thus for the exact six-mode input model the residual condition follows already from (Z2). The separate gain conditions are still needed.

For the nominal tap example the summed pre-detection powers are $(b_0/20)^2+2(24b_1/25)^2$, $2(7b_1/25)^2+3(5b_2/13)^2$ and $3(12b_2/13)^2$. The corresponding harmonic gains follow by multiplying the amplitudes of every signed pair of the requested difference. The script checks (Z2) at maximum throughput and offset by polynomial bounds. It evaluates the gain matrix at the prescribed nodes, with throughput at both limits. The $10^{-18}$ product errors and $10^{-36}$ normalization root errors cannot affect these inequalities. Indeed the raw rate margin is more than $10^{-12}$, the inverse interpolation row sums are less than 20, and the diagonal gain margin before allowing errors is more than $0.001$ after normalization. These checks prove inclusion of a nominal family. In the general theorem all crosstalk restrictions are placed on the resulting transfer and rates, with no independent bound on a fabrication parameter.

## 4. Statistical certificate including failed calibration

Within a block put $E=\widehat M-M$, $R=x-\widehat M\xi$, with $\xi$ the true block of radial integrals. The mean of $R$ has modulus at most $b$ in each entry. Write $N_s,N_t,N_0$ for the scene, positive references and center exposures. Define $l_0=1-\sum_t l_t$ only for $h=0$, and include the center in sums over $t$ below only in that case. For index $i$ in group $g$ use
$$
 \begin{aligned}
 v_i(r)&=G_i^{-2}\left(V_g(r)/N_s+
                  \sum_t V_g(t)l_t(r)^2/N_t\right),\\
 j_i&=G_i^{-1}\max(1/N_s,\ \max_t\sup_r |l_t(r)|/N_t).
 \end{aligned}
$$
Then $\mathbb E|R_i-\mathbb E R_i|^2\le\int v_i(r)\,d\mu$, and the largest single-event jump has modulus at most $j_i$. Indeed the reference weights are the integrals of the cardinal functions times the angular phase, and Jensen's inequality and the independent Poisson variance give the result. The centered $R_i$ within any one block are independent because they use disjoint groups of Poisson counts. Rows in different blocks can be dependent. Their squared loss adds.

For each normalized raw reference coefficient $(i,t)$, the variance and jump bounds before center subtraction are
$$
                 v=V_g(t)/(G_i^2N_t),\qquad j=1/(G_iN_t).
$$
The following instructions give the exact guard and explain its choice.
1. For the deviation in a raw reference entry use $10\sqrt v$ for a simultaneous good-event bound, and $m_4(v,j)=(3v^2+vj^2)^{1/4}$ for its centered fourth root moment. The latter is the vector moment argument of D1 applied to real and imaginary parts.
2. For each type add the center bounds to each positive reference entry when $h=0$, then multiply the resulting nonnegative matrix on the right by entrywise $|U|$. Call the two results $E_*$ and $E_4$. These bound the entrywise deviations $|E|$ on the good event and the unconditional $L^4$ norms by the triangle inequality.
3. For the two-by-two blocks put
$$
     D=\begin{pmatrix}.94&-.015\\-.75&.94\end{pmatrix},
       \qquad R_0=D^{-1},\qquad R_1=(D-E_*)^{-1}.
$$
For the one-by-one blocks start with $D=(.94)$. The script verifies positive diagonal and nonnegative comparison inverses. All bounding roots are rounded up as in [disk_modes.py](disk_modes.py). Use this same exact $R_1$ for the guard. The deterministic bound $|M^{-1}|\le R_0$ holds, and on the good event $|\widehat M^{-1}|\le R_1$. For example $Mx=y$ implies $D|x|\le|y|$ entrywise, giving invertibility and the stated bound. The same argument applies to $\widehat M$ on that event.

To bound the failure probability, for each real or imaginary component of a centered weighted Poisson count, the two-sided Bernstein bound at threshold $t$ is $2\exp[-t^2/(2v+2jt/3)]$. Indeed in the log moment generating function sum the absolute terms starting at degree two, using $k!\ge2\cdot3^{k-2}$, and take exponential parameter $t/(v+jt/3)$ in each sign. Use $t=10\sqrt{v/2}$ and $j^2/v\le1/500$ as checked in the script. The exponent exceeds 22. There are 16 complex or scalar entries to check, including the two center entries. The failure probability is at most $64e^{-22}<64/(3\cdot10^9)$ by the exponential series.

For the final risk let $f$ be the row of Euclidean column norms of $W$ on the current block. Put $w=f R_0$, and let $u_i=m_4(\sup v_i,j_i)+b$. Define for each harmonic block
$$
 V_h=\sup_{0\le r\le1}\sum_i w_i^2 v_i(r),\qquad
 B_h=b\sum_i w_i,\qquad
 J_h=f R_1 E_4 R_0 u ,
$$
taking $u$ as a column. On success the contribution from the inverse acting on $R$ is
$$
          W M^{-1} R-W\widehat M^{-1} E M^{-1} R .
$$
The first term, evaluated over all records, has variance at most $V_h$ by within-block independence and mean norm at most $B_h$. The second term restricted to success has root second moment at most $J_h$, by entrywise comparison, the triangle inequality and Cauchy–Schwarz for the product of a calibration error and a residual, each in $L^4$. No independence between that matrix error and the residual is assumed. Adding the polynomial approximation bias to the first part and bounding fallback separately, the total MSE is at most
$$
 \left[\sqrt{\sum_h V_h+
          (0.017+\sqrt{\sum_h B_h^2})^2}
                 +\sqrt{\sum_h J_h^2}\right]^2
          +54\cdot64/(3\cdot10^9)<0.00923 .
$$
Rational Bernstein range bounds use (D1) polynomial routines with uniform rounding errors bounded by the absolute coefficient sum. The script gives upper bounds $0.007873$ for the summed variance, $0.002932$ for the extra bias norm and $0.005086$ for the root correction.

**Readout.** See [LAB.md](LAB.md). [disk_readout.py](disk_readout.py) works over the field generated by a 12th root of unity. In the basis $1,z,z^2,z^3$, $z=\exp(i_{\rm imag}\pi/6)$, use $z^4=z^2-1$ and $\bar z=z-z^3$. Modulus squares lie in $\mathbb Q(\sqrt3)$, so all decisions including singularity and guard tests use rational comparisons. Only displayed coefficients are rounded. Constructed near-mean counts in the self-test check file ordering, signs and fallback. They are not part of the proof or experimental results.

