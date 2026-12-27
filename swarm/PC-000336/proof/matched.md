# A matched continuum test on every frequency interval of positive width

**Theorem G′ (proved).** In a smooth version of [S′](flat.md) both the independent and the common-amplitude ensemble have the full leading count in the localized window. At every frequency resolution their **expected** phase sensitivities have opposite size dependence, with explicit upper and lower bounds. No assertion of simple or uniformly spaced levels is required. The estimate is for arbitrarily weak total dielectric contrast. It is a mathematical size test, separate from the simulations at higher contrast.

Use exactly (SC1) with the following modifications to the periodic example. Smooth the voxel host $\sigma_v$ by the product kernel of [G, Section 1](weak-cycle.md) at length $\lambda=U^{-32}/M_c$, with $U$ as in S′. Denote the result by $\sigma$. On site $i$ use
$$
           \varepsilon(x)=\sigma(x)+
                   \chi(x-Ai)(c-\sigma(x)+r t_i).
$$
The cutoff $\chi(y)$ is the product over coordinates of $h^3(10-15h+6h^2)$ with $h$ the clipping of $F(w/2-|y_l|)$ to $[0,1]$. Thus the outer side is $w$, the constant core side is $w'=w-2/F$, and the resulting scalars are $C^2$. Keep the permittivity range, full range of $r$ and powers in S′. Let $P=AN$, and use the statistic in (G3), now denoted by $\mathcal C(P,I)$ for **any** open interval $I\subset J^\circ$ of positive length. This sums total absolute movement in the three phase directions divided by $|I|$, integrating over twists in cycles.

With independent $t_i\sim{\rm Unif}[0,1]$ the conclusions of S′ hold with $\gamma=\pi d_0$, $\alpha=s\gamma/(128K)$, and $w'$ in place of $w$ in (SC2) and (SC6). With one common draw the **same density and count conclusions** (SC2), (SC3), (SC6) hold. In both laws the permittivity at each point has exactly the same distribution. But
$$
 \begin{split}
  \mathbb E_{\rm ind}\mathcal C(AN,I)&\le 2^{-nN}
                                        && (N\ge8192),\\
  \mathbb E_{\rm common}\mathcal C(AN,I)&=
      N^2\mathbb E_{\rm common}\mathcal C(A,I)
                            \ge N^2\,2^{-U^{800}}
                                        && (N\ge1).
 \end{split}                                                        \tag{GA1}
$$
In particular $N\ge U^{800}$ suffices to separate the two means. For any fixed interval, the probability that the independent value exceeds $2^{-U^{800}}$ is at most $2^{U^{800}-nN}$ in that range. No useful laboratory size is inferred from this deliberately very large crossover bound. The absolute derivatives measure phase sensitivity, with no material decay, phase cancellations in the sum or terminating boundaries.

## 1. Gap, estimates and counting

The strip estimate of G, Section 2, with $U$ of S′ gives a pencil residual at most $4000 F^2 U^{-8}<d_0/2$ against $\sigma_v$ from a trial eigenfield at distance $\le 9d_0/2$ from the center. This uses $D_0\le2^{-500}$ and the same $\lambda$ relative to a voxel. The unsmoothed clearance $5d_0$ excludes this possibility. In particular the new host has clearance $>3d_0$ on $J$ and $>2d_0$ on $J_{d_0}$. In Section 1 of S′ use $U_i\Psi=\sqrt{\chi(\cdot-Ai)}E$ on the support box, and keep $V_i=c-\sigma+rt_i$. The bounds in (SC4) hold, since the factor 3 in the preceding clean-residual argument can drop to 2. Use $v_*\ge U^{-6}$ by (SC1), $F\ge300$, $r\ge d/F\ge U^{-2}$, $d_0/F\ge U^{-2}$. We also have $0<v_*\le1$ by the displayed formula (SC4). The new $s,\gamma,\alpha$ are those used for [the mixing variant](blocks.md), with the same upper bounds on the prefactors and more spatial clearance. Thus through (F13) the estimates there apply, here with identity metric. In particular
$$
  \sup_i \sum_j e^{\alpha A\rho(i,j)}
          \sup_{\|u\|=\|v\|=1}\mathbb E|\langle u,Z_{ij}v\rangle|^s
                       \le 2000/r\le U^3,                            \tag{GA2}
$$
where $\rho(i,j)$ is the cyclic maximum distance of block indices. This proves localization and the other dynamical estimates by the S′ argument.

In (SC5) use the smaller cube where $\chi=1$. The trial source vanishes outside this part. The spectral crossing is for variation of the scalar $rt_i$ times $\chi$ above its zero-mark profile. The same argument applies with $U_i$ as just given, by zero extension of the source to the outer box. For the **common** law do this at side $A$, where there is exactly one random variable. At arbitrary side, simultaneous diagonalization of the commuting translations by $A$ partitions the levels into the $N^3$ phase sectors of the side-$A$ problem as in G, Section 6. The uniform density bounds at side $A$ therefore give the same bounds per unit volume at all sides for the common law, also in the limit. The continuous-filter limit of S uses only local agreement and trace approximation. It works also for this translation-invariant law on the block lattice.

For (SC6), on all samples cut to the interiors of side $w'$ and to the exterior of the cubes of side $w$, using ramps of width $1/F$ as in S′. The region omitted including the ramps lies in the original $\mathcal S_0$ of (CB5) at the outer faces, since the distance is at most $2/F$. Thus the rank and mass bounds are unchanged. The direct lower count uses the inner cubes. This proves (SC6) with $w'$ as stated, and (SC3) follows for both laws.

## 2. Upper estimate uniform in width

For explicit constants in (GA1) we give a variant of (F15). On a tested torus of side $P_0\le P$ tiled by whole blocks use ordinary unweighted pencil resolvent $G$ at any fixed $f\in J$. The total number of ranks below $F$ is at most $U^5 P_0^3$ by (9), and the marks number at most $P_0^3$. By (SC4) and (D6) the expected count on a subinterval of $J_{d_0}$ is at most $U^{11} P_0^6$ times its length. Using the distance to the spectrum as in (F5), this gives
$$
         \mathbb E\|G\|^s\le U^{13} P_0^6.
$$
Indeed $\|G\|$ is bounded above by the inverse distance. For the tail of $\|G\|$ beyond $1/d_0$ use probability $\le2 U^{11}P_0^6/t$ at threshold $t$ and integrate against $s t^{s-1}dt$.

Let $i,j$ be two block labels at distance $R>3$ and put $Z_*=\alpha A R$. For deterministic unit vectors $u,v$ supported in the one-block neighborhoods $B_1(i),B_1(j)$, respectively, we have
$$
 \mathbb E|\langle u,Gv\rangle|^s\le U^{12} e^{4\alpha A-Z_*}.
$$
To see the constants, the clean inverse between these supports has norm $\le U e^{-\gamma A(R-3)}$. A clean endpoint from $B_1(i)$ to site $l$ costs at most $U\exp(-\gamma A(\rho(i,l)-2)_+)$. After the $s$ power and weighting by $\exp(\alpha A\rho(i,l))$ its sum over $l$ is at most $1000 U e^{2\alpha A}$ by the shell counts in (F11) and $(s\gamma-\alpha)A>10$. Combine the two endpoint bounds in (F6) with (GA2), triangle inequality for the exponent and $f\le F\le U$. This gives the stated bound.

Use the block upgrade immediately before (F15) with cutoff $10^5 F\exp(Z_*/12)$ instead of a fixed cutoff. On either side there are at most
$6(1+6 A\,10^5 F\exp(Z_*/12))^3\le U^8\exp(Z_*/4)$
scalar tests. Their adjoints send unit basis vectors to deterministic vectors of norm at most one. Sum the scalar estimates over pairs of tests. The discarded term in the operator norm bound there has coefficient $5\epsilon\le e^{-Z_*/12}$, multiplied by at most $\|G\|$. Thus in the block notation of that proof
$$
    \mathbb E\|P_i G P_j\|^s\le
                U^{32}P_0^6\exp(4\alpha A-Z_*/16).                 \tag{GA3}
$$
No eigenfrequency is substituted for the deterministic test frequency in this estimate.

For site $i$ on the large torus use the opposite-plane tests of [(D9)](spectral-average.md) with box radius $R=\lfloor N/8\rfloor\ge N/16$ and threshold $\exp(-Z_*/64)$ for the weighted center-to-shell resolvent. The probability of a bad cut at fixed $f$ is at most
$$
       U^{34}P^{11}e^{4\alpha A-Z_*/20}
                        \le U^{34}P^{11}e^{-\alpha P/512}.
$$
Indeed there are at most $3N^2$ centers, at most $P^3$ shell terms per center, conversion to weighted norm costs at most two, and $1/16-s/64>1/20$. Use $4/N\le4/8192$. A good cut gives the bound $\nu(f)\le\sqrt3 P^2 e^{-2 Z_*/64}\le\sqrt3 P^2 e^{-\alpha P/512}$ by the same gauge proof as (D9). These upper tests are independent of the selected mark. On a bad cut use $\sqrt3/P$. As in the proof of (D8), (D6) with the two upper tests, (SC4) and the deterministic rank bound then give
$$
 \begin{split}
 v_* \mathbb E\sum_{f_j\in I}\nu(f_j)
   &\le N^3 U^5P^3 |I|\sqrt3
                (P^2+U^{34}P^{10})e^{-\alpha P/512},\\
 \mathbb E_{\rm ind}\mathcal C(P,I)&\le U^{60}P^{18} e^{-\alpha P/512}.
 \end{split}
$$
The last bound uses the sum of absolute phase derivatives at most $\sqrt3\,\nu(f_j)$ a.e. before integration. The bound is at most $2^{-nN}$ since $P\le U^2N$ and $\alpha A\ge(3\pi/512)2^{100} n^{10}$. This proves the first line of (GA1).

## 3. Lower estimate uniform in width

Put $B=U^{100}$ and $h_*=2^{-B^7}$. For any fixed common amplitude, take any $f\in J$ which is an untwisted frequency at side $A$. At some first-coordinate phase in $[0,1]$ there is no frequency within $h_*$ of $f$. This is exactly the determinant argument [(G7)](weak-cycle.md) through its interpolation estimate, applied with $f$ itself as the central value. To check the parameters, on rescaling to unit side, $A/\lambda\le U^{41}$ and $AF\le U^2$. The new cutoff has first and second derivatives bounded by $10^4 AF$ and $10^4(AF)^2$ there, respectively. The product rule with the kernel estimates of G still gives bounds $U^{42},U^{84}$ for the two derivative orders of the dielectric, and $2\pi A, 2\pi A(f+h_*)\le U^3$. Thus the bound $B$ on the matrix potential and its frequency derivative in (G7) holds. The other estimates of that proof use only $B$ and the rescaled unit side.

At side $A$, for a.e. $f\in I$ there is a rank $j$ with $f_j(0,t_0)=f$ for some $1/4<t_0<3/4$. Indeed use the trial proof of (SC5) with base $c+r/4$, increment range $r/2$, using $\chi$ as above. The right side of (SC5) is positive even with this smaller range since $rfw'\ge d w'/300$. The exception from endpoints is finite. At the phase $z$ just obtained, $f_j((z,0,0),t_0)$ differs from $f$ by at least $h_*$. If that difference is positive, increase $t$ from $t_0$ by any amount in $[h_* /(10F),h_* /(8F)]$. If it is negative decrease it by that amount. At either phase a frequency near $f$ changes by at most $h_*/4$ by (2) or its tested derivative bound $2F$ on this small range. A rank starting farther away on the phase line cannot reach within $h_*/2$ either, by applying the same local derivative bound over the last part of the approach. At phase zero the change has magnitude at least $v_* h_* /(10F)$ and the opposite sign to the initial difference at phase $z$ by (SC4). Thus $f$ is strictly between the two new frequencies. This persists for second and third phases anywhere in $[0,v_*h_* /(100F)]$ by the phase Lipschitz bound $1/A$.

For each mark and transverse phases, the integral along the first phase of the absolute derivative of a clipped rank dominates the length of the intersection of $I$ with that rank's range. This follows by absolute continuity between the maximum and minimum. Sum the ranks and apply Tonelli in frequency, mark and transverse phases. For a.e. frequency we just found a set of marks of length $h_* /(40F)$ and a square of transverse phases giving at least one such contribution. There is no need to select them measurably since membership in the ranges is measurable by continuity. We obtain
$$
   \mathbb E_{\rm common}\mathcal C(A,I)
       \ge \frac{h_*}{40F}\left(\frac{v_* h_*}{100F}\right)^2
       \ge 2^{-B^8}.
$$
This proof does not divide by a fluctuating spectral count in an almost empty window. As in G, Section 6 the factor on going from $A$ to $AN$ is exactly $N^2$ even before averaging the common mark. This proves (GA1).

**Numerical.** [Tests](../code/matched.py) and [output](../data/matched.log) include constants, a matched variation check in a soluble ordered-rank model and the derivative with a smoothed additive mark. They do not resolve the extremely small lower bound in a Maxwell calculation.


## 4. Two spectra per trial with an explicit resolution and sample bound

**Corollary (proved).** The comparison can be made with a finite phase step, without measuring derivatives, resolving avoided crossings along a path, or identifying a mode in the second spectrum with a mode in the first. The only data needed per trial are two unordered lists of frequencies with multiplicity in and near the chosen passband. The tolerances below are sufficient and very small. This gives a mathematical separation in the conservative model. It does not establish instrumental feasibility.

First, if one measures the arithmetic statistic of [(D7)](spectral-average.md) averaged over uniform twists, the result lies between
$\mathbb E\mathcal C(P,I)/(6\pi)$ and $\mathbb E\mathcal C(P,I)/(2\pi\sqrt3)$.
Indeed, a.e. in phase all ordered ranks are differentiable along each axis. On a multiple cluster all derivatives in a given direction agree, since the differences of adjacent ranks have a minimum there. Testing the perturbed equations against the original eigenvectors as in (D13) gives a scalar compression with that derivative for each direction. Thus $\nu$ is the Euclidean norm of the gradient there. Compare the one- and two-norms, observing that on either endpoint level set the derivatives vanish a.e. The comparison is valid for either mark law.

Here is a version requiring **only spectra**. Take $N\ge U^{800}$, fix $[f_0-h,f_0+h]\subset J^\circ$, $h>0$, and define
$$
 \begin{gathered}
 b(v)=(1-v^2)_+^5,\quad b_h(f)=b((f-f_0)/h),\qquad
 R=\lceil 2(1+16PF)^3\rceil,\quad L=N^2 2^{-U^{800}},\\
 D_2=10^6/(Ph)^2,\qquad Q_*=15R/(Ph),\qquad
 0<\tau\le\min(1/2,L/(12 R^2 D_2)).
 \end{gathered}
$$
At each phase $\theta$ sort the values of $b_h(f)$ in decreasing order to get $y_1,\ldots,y_R$, padding with zeros. The count before (9), or just counting the shifted vacuum lattice and using (2), allows this $R$. Draw the dielectric from one of the two laws, the phase uniformly and the axis $l$ uniformly, all independently. Use
$$
 X=\frac{3}{2\tau}\sum_{k=1}^R
       |y_k(\theta+\tau e_l)-y_k(\theta)| .
                                                                    \tag{GA4}
$$
Then $0\le X\le Q_*$ and
$$
           \mathbb E_{\rm ind}X\le L/8,\qquad
           \mathbb E_{\rm common}X\ge 7L/8 .                         \tag{GA5}
$$
Use at least $32(Q_*/L)\log(1/\epsilon)$ independent trials, with new dielectric and phases each time, for $0<\epsilon<1$. Call the law common if the measured sample mean exceeds $L/2$. The probability of error is at most $\epsilon$ under either hypothesis even with frequency calibration errors bounded by
$$
                         \eta=L h\tau/(240 R).                       \tag{GA6}
$$
Here all lines must be accounted for with multiplicity. Precisely, each true and measured list must admit a pairing within $\eta$ for the frequencies that can affect either filtered spectrum, allowing unpaired entries only when their filtered values vanish. No assumption of independent calibration errors is needed.

**Proof.** Write $X_0=(3/2)\sum_k|\partial_l y_k|$ at a.e. phase. Sorting preserves the sum of absolute derivatives as in Section 3. By the chain rule, the expectation of $X_0$ is the integral of $|b_h'|/2$ against the expected phase movement measure with mass $|I|\mathbb E\mathcal C(P,I)$ on $I$. This follows also by applying the chain rule to the clips in (G3). That measure has the bounds (GA1) times Lebesgue measure on all subintervals, hence the same bounds against the continuous weight of integral one. Consequently $\mathbb E_{\rm common}X_0\ge L$ and $\mathbb E_{\rm ind}X_0\le2^{-nN}\le L/8$. Each frequency is $1/P$-Lipschitz along a phase axis with the two zero conventions of G, Section 1. Since $|b'|\le10$ and sorting contracts maximum error, $X\le Q_*$. Absolute continuity and phase averaging give $\mathbb E X\le\mathbb E X_0$.

For a lower error estimate consider the entire bounded operator $B(\theta)=b_h(T(\theta))$ on the fixed weighted space of (1). It is positive of rank at most $R$. Along one axis,
$$
                    \|\partial_l^2 B\|\le D_2 .
$$
Indeed in the periodic gauge $T$ changes by a bounded linear perturbation of slope at most $1/P$ even though the kernel moves. With Fourier transform $\widehat b(u)=\int e^{-iuv} b(v)\,dv$, the bound
$|\widehat b(u)|\le\min(2,34560/|u|^4)$ follows from four integrations by parts. The fourth derivative has integral of absolute value bounded by twice the sum of the absolute coefficients of the differentiated polynomial. In particular $\int u^2|\widehat b(u)|du/(2\pi)<10^6$. For the exponential of $i u (T-f_0)/h$, each insertion of the phase slope in the iterated variation formula contributes a factor $|u|/(Ph)$. To see this, subtract the two unitary evolutions at a phase increment, writing the difference as the integral of their product with the perturbation between them by differentiating on the common domain. Iterate twice, then bound the third remainder by the cube of the increment times $(|u|/(Ph))^3/6$ using the ordered integration simplex. The second derivative thus has norm at most $(|u|/(Ph))^2$. The moment bound permits differentiating the Fourier integral twice, for example using the analogous first and second remainder bounds and dominated convergence in matrix elements. These estimates give the asserted uniform bound on the second derivative of every unit-vector expectation.

On the real line in this phase coordinate let $S_k=\sum_{i=1}^k y_i$, $S_0=0$. By maximizing the trace on $k$ orthonormal vectors,
$S_k(x)+kD_2 x^2/2$ is convex as a supremum of convex functions. The trace maximum follows by expanding in an eigenbasis, with weights between zero and one of sum $k$. The distributional derivative of $S_k'$ is therefore bounded below by $-kD_2\,dx$. It is a signed measure of total mass zero on a unit circle by periodicity. Thus the total variation of $S_k'$ there is at most $2kD_2$, including jumps. Subtraction gives variation at most $2(2k-1)D_2$ for $y_k'$. Translation by $a>0$ changes a function of bounded variation in circle $L^1$ by at most $a$ times its variation, by integrating the variation measure of the traversed arcs. Averaging this from $0$ to $\tau$, the forward quotient of $y_k$ differs from $y_k'$ in that norm by at most $\tau(2k-1)D_2$. Therefore
$$
          0\le\mathbb E X_0-\mathbb E X
                       \le 3\tau R^2D_2/2\le L/8 .
$$
This proves (GA5).

Calibration changes each ordered filtered value by at most $10\eta/h$, hence changes (GA4) by at most $30R\eta/(h\tau)=L/8$. Extra zero padding causes no change, and truncation to the first $R$ measured entries is allowed. An error therefore requires an exact mean at least $3L/8$ for independent marks or at most $5L/8$ for common ones. For $0\le z\le1$, $e^{\pm z/4}\le1+z(e^{\pm1/4}-1)$ by convexity. Apply this to $z=X/Q_*$ and multiply expectations on independent trials. Exponential Markov bounds the two probabilities for $T_*$ trials by $\exp(-a T_* L/Q_*)$ with
$$
        a=3/32-(e^{1/4}-1)/8
       \quad\text{or}\quad a=7(1-e^{-1/4})/8-5/32
$$
respectively. Both exceed $1/32$ by $e^{1/4}\le4/3$ and $e^{-1/4}\le1-1/4+1/32$. This proves (GA6) with the stated sample size.

**Numerical.** The second part of [matched.py](../code/matched.py) checks the Fourier bound, an operator curvature with a moving eigenspace, the variation and calibration estimates on periodic crossing levels and the concentration constants. See [output](../data/matched.log). The two-spectrum protocol is a corollary for the smooth weak crystal. The finite-contrast simulations use velocity data as described in [NUMERICS](../NUMERICS.md).


## 5. Material tolerance for this finite test

**Proved.** For (GA4)–(GA6) one can spend half of the error budget on the dielectric. Couple each trial to its prescribed ideal draw. Allow an arbitrary scalar permittivity error of sup norm $\kappa\le\eta/(4F)$, keeping a real positive dielectric, and allow a frequency readout error at most $\eta/2$ per line. This gives the same decision guarantee. Indeed $L\le N^2\le R$, hence $\eta\le h/480$ and $\kappa<1/4$. By the magnetic variational formula (2), each ordered frequency at either twist changes by a factor between $(1+\kappa)^{-1/2}$ and $(1-\kappa)^{-1/2}$, since the original dielectric is at least one. These factors lie in $[1-\kappa,1+\kappa]$ by squaring. For every rank whose true or reported value has nonzero filtered weight, the ideal frequency is below $2F$, using $h<F$ and the readout bound. Its total error is therefore at most $2F\kappa+\eta/2\le\eta$. Ordering gives the required pairing even if several lines interchange.

For example choose $\kappa=\eta/(4F)$. Divide each unit of length into $\lceil 6U^{42}/\kappa\rceil$ equal parts. Use the ideal value at each resulting voxel center rounded down to a multiple of $\kappa/2$ above one. The first derivative bound in Section 3, valid also in original units as $A\ge1$, gives a sampling error at most $\kappa/4$. This is a finite list of permittivity values with total error below $\kappa$. The tolerance depends on size, bandwidth and step. It does not imply stability of infinite-volume spectral type under arbitrary errors of fixed magnitude.

**Numerical.** The last check in [matched.py](../code/matched.py) tests the rank comparison on a small magnetic form with spatially varying scalar coefficients. See [output](../data/matched.log).
