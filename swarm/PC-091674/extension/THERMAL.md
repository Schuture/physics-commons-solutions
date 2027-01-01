# When thermal bunching helps the camera

**Theorem 21. Proved.** With independent temporal coherence cells of Gaussian thermal light the clean $(1,2)$ exponents hold at bounded brightness. A camera resolving the cell of every detection can exploit increasing brightness. Its count exponent falls continuously to the quantum one. At the crossover one coherence cell itself costs as many photons, in leading log, as the entire clean optical budget. The mechanism is a measured correlation of two high-order coefficients of the **instantaneous** focal-plane intensity. The result covers both the slit and the circular pupil. [BRIGHT](BRIGHT.md) gives the simultaneous law with covariance displacement. [BINNING](BINNING.md) considers incomplete temporal resolution.

## 1. Source, time resolution and theorem

Use A1's pupil, object, target and risk. Write $\mu$ for the object law and $b>0$ for the known **mean incident photons in one temporal cell**, i.e. one orthogonal temporal mode of the field. There are $N$ independent cells, of the same brightness and spatial covariance. They are orthogonal and identified without error. Their mean incident cost is $n=Nb$ in either arm. The optical arm may use any joint measurement. The direct arm observes all focal-plane photon positions and counts **within each cell**, including coincidences of arbitrary order. The camera has ideal number resolution and there is no dead time or saturation. The only downstream noise in this theorem is known uniform loss. At arm efficiency $\eta$, write $B_0=\eta b$ for detected brightness.

Let $R$ denote the one-photon density operator, initially the clean mixture of $|e_{\Delta u}\rangle\langle e_{\Delta u}|$. A circular complex zero-mean Gaussian random field $F$ on the pupil has covariance $R$, so $\mathbb E\|F\|^2=1$ and $\mathbb E FF^{\mathsf T}=0$. A cell has the mixture of coherent states of amplitudes $\sqrt{B_0}F$. Equivalently in any chosen orthonormal mode basis the counts, given $F$, are independent Poisson with means $B_0$ times the squared moduli of the coordinates. For the direct camera this is a conditional Poisson process on the image plane with density $B_0|\mathcal F F(y)|^2$ for the isometric Fourier transform $\mathcal F$ of A2. These facts also follow by expanding the coherent vector of amplitude $f$ as
$$
       e^{-\|f\|^2/2}\bigoplus_{q\ge0} f^{\otimes q}/\sqrt{q!}
$$
and using the multinomial formula. This is the unsqueezed thermal Gaussian model, with the object in its mutual coherence. A latent field common to many unresolvable temporal modes is a different experiment.

Write $a=\Delta/m$, $k=\lceil m/2\rceil$, $l=m-k$, $L_0=\log(1/a)$ and $L=m L_0$. For the respective arm efficiencies $\eta_X$ put $B_X=\eta_X b$. Then uniformly for all brightnesses, in both geometries,
$$
 \boxed{\displaystyle
 \begin{split}
 \log(\eta_Q n_Q)&=\max\{L,\log B_Q\}+O(m+L_0),\\
 \log(\eta_D n_D)&=\max\{2L-\log(1+B_D),\log B_D\}+O(m+L_0).
 \end{split}}                                                    \tag{R1}
$$
At fixed positive efficiencies and $\log(1+b)/L\to\alpha\ge0$ the exponent pair is
$$
                \big(\max(1,\alpha),\ \max(2-\alpha,\alpha)\big).
$$
Below the brightness crossover, as $\alpha$ increases from 0 to 1 the gap decreases from one to zero. At larger $\alpha$ both costs have the exponent of one cell. This last statement concerns leading logs. The construction may still use exponentially many cells in $m$. The high brightness needed to change a leading exponent is very large for increasing degree.

### What persists in noisy illumination

For any **bounded** $B_X$ the optical log law A1 or A8, including its optical backgrounds, and the camera exponent 2 still hold with those covariance models. In particular the moment-radius phase diagram for independent displacements and replacement light is valid when they enter the *covariance*. More generally if $\log(1+B_X)=o(L)$ the same leading log coefficients hold. If a whole cell undergoes an unreported unitary transformation, its unconditional field need not be Gaussian with that averaged covariance. We make no such substitution for that model.

The proof below derives the global optical and camera lower bounds first. It then constructs the new camera statistics and the inversion, including all unmeasured higher coefficients. The brightness improvement in (R1) does not follow from the intensity of an average image alone.

## 2. Optical counts and a coupling of Gaussian fields

Use A1's alternatives and (8) there, with
$$
 R_-=VV^*,\quad R_+-R_-=VY^*+YV^*,\quad
 z=\|Y\|_{\rm HS}^2\le e^{Cm}a^{2m}/F_{\rm opt}
$$
for $F_{\rm opt}=a^{2l}$ in the clean case and the corresponding scale for the covariance models of A1 or A8. Couple Gaussian fields of covariances $R_-$ and $R_++YY^*$ by using $Vg$ and $(V+Y)g$ for the same vector of independent standard circular Gaussians. These series converge in mean square by the Hilbert–Schmidt condition. Couple $R_+$ to $R_++YY^*$ by adding independent $Yg$. Each coupling has $\mathbb E\|F_1-F_2\|^2=z$. The squared modulus of the coherent-state overlap at amplitudes $f_1,f_2$ is $e^{-\|f_1-f_2\|^2}$ by the displayed series. Use product fields in $N$ cells and the pure-state trace distance, average and apply Cauchy–Schwarz. The resulting bound for arbitrary measurements between the two alternatives is $2\sqrt{NB_0 z}$ by the triangle inequality. Testing proves
$$
                  \eta n_Q\ge e^{-Cm}a^{-2m}F_{\rm opt}.
$$
One cell is also necessary. If randomization includes the possibility of using no cell at all under a budget fixed in advance, it cannot improve the fixed maximum budget.

For the upper bound use the A1 or A8 calibrated optical tests with the given covariance. For a single normalized mode with probability $p$ in $R$, its count divided by $B_0$ has mean $p$ and variance $p/B_0+p^2$, since the squared amplitude is exponential with mean $p$. This gives the single-photon variance bound up to $1+B_0$ at the same detected budget, by separate exposures for each projector. One can also measure a Hermitian finite-rank $K$ in its eigenmodes. Its normalized weighted count has variance
$$
        B_0^{-1}\operatorname{tr}(R K^2)+
                  \operatorname{tr}(R K R K).                    \tag{R2}
$$
To see this, condition on $F$ and use the circular Gaussian fourth moment in the conditional mean. Pairing one unconjugated factor with each conjugated factor gives the two terms in that fourth moment, by expansion into independent complex normals and $\mathbb E|g|^4=2$. The second variance term is at most $\operatorname{tr}(R K^2)$ by $R\le I$. This proves the noisy upper statement at subleading brightness, with integer cell allocation included.

For the clean arbitrary-brightness upper bound, each monomial of degree $j\le m$ in A1 uses a Hermitian dyad with scale $\le e^{Cm}a^{-j}$. Both vectors, of bounded norm up to $e^{Cm}$, are orthogonal to pupil degrees below $\lfloor j/2\rfloor$. Hence their individual mean squared amplitudes are bounded by $e^{Cm}a^{2\lfloor j/2\rfloor}$, by the Taylor tail estimate (7) or the clean projection used there. Thus $\|R^{1/2}K R^{1/2}\|_{\rm HS}^2\le e^{Cm}a^{-2}$ for each such dyad. By (R2), A1's bias bound and polynomial conversion, a detected budget
$$
                    e^{Cm}\{a^{-2k}+B_0 a^{-2}\}
$$
suffices, including rounding. This proves the first line of (R1).

## 3. Camera information from all orders of coincidence

Here we give a bound which applies to arbitrary thermal covariance paths of trace one with spatial detection. The proof separates the shot contribution from a second-order Poisson term. Treat a finite list of detector modes first. Let $R=R_t$ be a differentiable positive covariance of trace at most one on a fixed support, $H=\dot R_t$, $r_i=R_{ii}$. Ignore coordinates with $r_i=0$. Let $P_t$ be the full law of the count vector. Its classical Fisher information satisfies, for an absolute constant $C$,
$$
 I(t)\le C B_0\big(1+\log(1+B_0)\big)\sum_i |H_{ii}|^2/r_i
                    + C B_0^2\|H\|_{\rm HS}^2 .                   \tag{R3}
$$
There is no dependence on the number of modes. For example, the off-diagonal derivative can produce information even if the time-averaged intensity is locally unchanged.

### The score as a conditional expectation

Let $F$ be the complex Gaussian vector with covariance $R$. Conditional counts $N_i$ have means $\lambda_i=B_0 |F_i|^2$, and $X_i=N_i-\lambda_i$. The score of a count vector is the conditional expectation, given that vector, of
$$
 \begin{split}
 U&=\sum_{ij} H_{ij}\frac{X_i X_j-{\bf1}_{i=j}N_i}{F_i\overline{F_j}},\\
 V&=\sum_i H_{ii}\frac{X_i}{|F_i|^2}
 \end{split}                                                       \tag{R4}
$$
added together. To verify this, the covariance derivative of $\mathbb E f(F)$ is $\sum H_{ij}\mathbb E\partial_{F_i}\partial_{\overline F_j}f(F)$ for a smooth polynomial times a Gaussian envelope. With a nonsingular covariance this follows by differentiating the normal density $\det(\pi R)^{-1}e^{-F^* R^{-1}F}$ and integrating twice by parts in the complex derivatives, each treating $F_i,\overline F_i$ as independent variables. Indeed the sum of the indicated mixed derivatives of the density with the two indices on $F_i,\overline F_j$ gives the factor $F^*R^{-1}H R^{-1}F-\operatorname{tr}R^{-1}H$ after contraction. On a fixed support apply this calculation in an orthonormal basis there and use the chain rule. The conditional mass of each count vector is such a test function. Its logarithmic derivative in $F_i$ is $X_i/F_i$ and its mixed log derivative is $-B_0{\bf1}_{i=j}$. This gives (R4) by the product rule, ignoring Gaussian null sets. It is the mixed derivative of the **mass** that is integrated, so the divisions in (R4) do not assume regularity of a log at a field zero.

Given $F$, independence and the centered Poisson moments give
$$
                         \mathbb E |U|^2\le2 B_0^2\|H\|_{\rm HS}^2.
$$
Indeed $X_i^2-N_i$ has conditional mean zero and variance $2\lambda_i^2$ by Poisson factorial moments. Off-diagonal products are orthogonal except for identical or reversed index pairs. The same upper bound holds after conditioning on the record.

### Rare clicks on a dark speckle

Directly averaging the conditional variance of $V$ would involve the divergent inverse moment of an exponential variable. We bound the variance **after** conditioning on the record.

If $N_i>0$, then
$$
      \mathbb E[|F_i|^{-2}\mid (N_j)_j]\le (1+B_0)/r_i .           \tag{R5}
$$
The conditional density tilts the Gaussian first by $e^{-B_0\|F\|^2}$ and then by $\prod |F_j|^{2N_j}$. The first tilt is a Gaussian of covariance $K=R(I+B_0R)^{-1}$ by diagonalization. Given $F_i$ in this Gaussian, every other coordinate is a linear function of $F_i$ plus a residual Gaussian vector independent of $F_i$, by subtracting its orthogonal projection. Thus the second weight, for fixed residuals, is $|F_i|^{2N_i}$ times the squared modulus of an ordinary polynomial in $F_i$. Averaging in the circular phase leaves a sum of powers of $|F_i|^2$ with nonnegative coefficients. The inverse moment is a mixture of $1/[(N_i+j)K_{ii}]$ for $j\ge0$ by the gamma integral. Now $K\ge R/(1+B_0)$ since $\|R\|\le1$, proving (R5).

Put $Y_i=|F_i|^2$, $E_i=\{Y_i<r_i/(1+B_0)^2\}$ and $J_0=\sum_i |H_{ii}|^2/r_i$. The part of $V$ on $E_i^c$ has second moment at most $C B_0(1+\log(1+B_0))J_0$ before or after record conditioning. Indeed the conditional means at fixed field are zero, and the exponential inverse integral truncated below $(1+B_0)^{-2}$ is bounded by $1+2\log(1+B_0)$. On $E_i$ the compensator $-B_0\sum H_{ii}{\bf1}_{E_i}$ has second moment at most $B_0^2 J_0/(1+B_0)^2$ by Cauchy–Schwarz with the $r_i$ and the small-field probability.

For the remaining count part, let $N_*=\sum_i N_i$. The squared modulus of its conditional expectation given the record is bounded by
$$
    N_*\sum_i N_i |H_{ii}|^2
             \frac{1+B_0}{r_i}\mathbb E[Y_i^{-1}{\bf1}_{E_i}\mid N]
$$
by Cauchy–Schwarz over clicks and (R5), with zero terms at unoccupied coordinates. Its expectation is at most $C B_0 J_0$, since
$$
 \mathbb E[N_*N_i Y_i^{-1}{\bf1}_{E_i}]
    =B_0\mathbb E[(1+B_0\|F\|^2){\bf1}_{E_i}]
    \le C B_0/(1+B_0).
$$
For this last bound, regress $F$ on $F_i$ in the original Gaussian. The residual has mean squared norm at most one and the fitted part has squared norm $(R^2)_{ii}Y_i/r_i^2\le Y_i/r_i$, at most one on the event. Combining the bounds proves (R3).



### Continuous focal plane and hard alternatives

Take the linear segment of object laws between the two hard images of A1 §3. Denote the field covariance in image coordinates by $R=R_t$, $0\le t\le1$, and the constant difference by $H$. This includes A1 and A8 covariance contamination and independent source blur. The two endpoint covariances dominate each other up to factor 3, so on any finite compression the support is fixed and $-C R\le H\le C R$.

For clarity use Hellinger distance in the norm $\|\sqrt p-\sqrt q\|_2$ on densities or masses. On the finite detector approximation its endpoint value is at most $\int_0^1 \sqrt{I(t)}\,dt/2$, by differentiation and the triangle inequality, first on each finite set of counts and then by monotone convergence. In the continuum the same bound holds using (R3) with $J_0$ replaced by
$$
                  J(t)=\int_{\mathbb R^d}|H(y,y)|^2/R_t(y,y)\,dy .
$$
Here the distribution retains every photon location. To prove this, compress to orthogonal normalized indicators on successively finer boxes in expanding cubes. Give photons in each box independent uniform positions within it. This is the Poisson process mixture for the projected field. The field projections converge in mean square in $L^2$ to the original field. Thus the mean integrated difference of the conditional intensities tends to zero by Cauchy–Schwarz, and coupling the common part of two Poisson processes gives convergence in total variation and Hellinger distance for fixed $B_0$. The compressed Hilbert–Schmidt norms converge. The diagonal densities of the projected covariances converge in $L^1$ by the same argument on the mean intensities, also for the endpoint difference by linearity. The map $(s,h)\mapsto h^2/s$ is Lipschitz for $s\ge0, |h|\le Cs$ with value zero at zero, by bounded derivatives inside the cone. Hence the integrals converge, and dominated convergence in $t$ follows from the trace bound. The projection argument has no dimension factor.

By the moment cancellation in (D2), $\|H\|_{\rm HS}\le\|H\|_1\le e^{Cm}a^m$. A2 §3 gives $J(t)\le e^{Cm}a^{2m}/\Delta$ using the lower density of the negative hard object. Independent blur and common optical replacement can only decrease this last bound by Cauchy–Schwarz under the classical intensity convolution and mixing. In $N$ cells, squared Hellinger distance grows at most by the factor $N$ by multiplication of affinities. Total variation distance is bounded by the Hellinger distance by Cauchy–Schwarz. Since $1+\log(1+B_0)\le1+B_0$, testing and the one-cell charge give
$$
       \eta n_D\ge
       \max\{B_0,\ e^{-Cm}\Delta a^{-2m}/(1+B_0)\}.              \tag{R6}
$$
This converse does not discard information in the random photon number or any spatial correlations.

At $B_0\le1$ the upper bound follows by applying the bounded statistics of A2 to every detection. For a test function bounded by $K_0$, the variance of the normalized cell sum is at most $K_0^2(1/B_0+2)$ by conditioning on the field and using $\mathbb E\|F\|^4\le2$. This also proves the noisy upper statement at subleading log brightness in §1, with the known illumination correction of A2 or A8. The remaining task is the *clean* upper bound at $B_0\ge1$.

## 4. A way to read out the intensity of one random field

For each cell the clean Gaussian pupil wave can be written
$$
               F(t)=\int e^{-i\Delta u\cdot t}\,dW(u)
$$
with circular complex Gaussian white noise of control measure $\mu$. One construction sends an orthonormal basis of $L^2(\mu)$ to independent standard complex normals by a linear isometry into random variables. Products of such integrals satisfy the usual two pairings in fourth degree by the same identity as in (R2). In expressions below a quadratic kernel $K(u,v)$ is integrated against $dW(u)d\overline W(v)$ **without subtracting its mean**. All kernels used here have expansions into separable terms with summable products of $L^2(\mu)$ norms. Thus the notation means the limit of finite sums of products, converging in every fixed finite $L^p$ of the Gaussian variables by Hölder. For example, exponentials with arguments in fixed compact sets have such series by their factorials. Expectations are $\int K(u,u)d\mu$ by this construction. The covariance of two such expressions, with the second not conjugated, is $\iint K(u,v)K'(v,u)d\mu(u)d\mu(v)$ by pairing.

Take a unit direction $\theta$. The Fourier statistic on the instantaneous normalized intensity is
$$
 I_\theta(s)=\int e^{-is\theta\cdot y}|\mathcal F F(y)|^2\,dy
       =\int_{B\cap(B+s\theta)}F(t)\overline{F(t-s\theta)}\,d\lambda(t).
                                                                    \tag{R7}
$$
We use bounded functions $f_j(y)$, linear combinations of these Fourier weights, that can extract from one cell certain random variables $A_j$. Uniformly over any fixed multiple of $m$ in the Taylor truncations specified below, for the required $j\le2m$ they satisfy
$$
 \begin{split}
  \|f_j\|_\infty &\le e^{Cm}a^{-j},\\
  \left\|\int f_j|\mathcal F F|^2-A_j\right\|_{L^4(\Pr)}
                                    &\le e^{Cm}a^{5m},\qquad
          \|A_j\|_{L^4(\Pr)}\le e^{Cm}.                           \tag{R8}
 \end{split}
$$
The last two estimates concern field fluctuations, **before** Poisson detection. We will give the actual extraction for each geometry. First note their consequence.

For one cell of observed positions $y_i$, take
$$
     \widehat A_j=B_0^{-1}\sum_i f_j(y_i),\qquad
     \widehat C_{jh}=B_0^{-2}\sum_{i\ne i'} f_j(y_i) f_h(y_{i'}).
                                                                    \tag{R9}
$$
The second sum is ordered, with no complex conjugation. Conditional on the field their expectations are the integral in (R8) and the product of two such integrals, by Poisson factorial moments. Thus averaging over fields, they give $\mathbb E A_j,\mathbb E(A_j A_h)$ up to bias $e^{Cm}a^{5m}$. Their variances are bounded respectively by
$$
 \begin{split}
 &e^{Cm}(1+a^{-2j}/B_0),\\
 &e^{Cm}\{1+(a^{-2j}+a^{-2h})/B_0+a^{-2(j+h)}/B_0^2\}.           \tag{R10}
 \end{split}
$$
For the product, the no-shared-index term in the squared modulus cancels the conditional mean squared. With one shared index, two single integrals remain, bounded in fourth moment by (R8). The shared integral costs at most the corresponding product of sup norms times $\|F\|^2$. Bound the cross choice by the sum of squares and use Hölder. With two indices shared the cost uses both squared sup norms times $\|F\|^4$. The Poisson factorial moments give the displayed powers of $B_0$. Conditional mean fluctuations obey (R8). The single estimate follows by the same calculation with at most one shared index.

We can therefore estimate these means and products to root mean square error at most $e^{-C_*m}$ for any prescribed fixed $C_*$, using the same records for a polynomial number of directions and orders, at a detected budget
$$
             N B_0\le e^{C'm}\{B_0+a^{-2k}+a^{-2m}/B_0\}.          \tag{R11}
$$
Here the orders needed for a single statistic are at most $k+O(m/L_0)$, and each product uses orders at most that large with sum at most $m+O(m/L_0)$. This follows by increasing the constant in (R11) and rounding up the number of cells. Maxima over polynomially many errors cost at most a polynomial in root mean square. The ability to keep only $k$ derivatives on each side of a **camera correlation** is what gives the new exponent.


## 5. The slit. A beta integral at the band edge

Take $\theta=1$, $s=2-x$, $0\le x\le1$. Then
$$
 I(2-x)=\frac x2\int_0^1 F(1-x t)\overline{F(-1+x(1-t))}\,dt .
$$
Hence its Taylor coefficient at $x^{j+1}$ equals $(i\Delta)^j A_j/[2(j+1)!]$ with
$$
        A_j=\iint e^{-i\Delta(u+v)}\sum_{h=0}^j u^h v^{j-h}
                                       \,dW(u)d\overline W(v).
$$
In fact $\int_0^1 t^h(1-t)^{j-h}dt=h!(j-h)!/(j+1)!$, so **all splits have the same coefficient**. These variables have fourth norms bounded by $C(j+1)$ by the product construction in §4.

Extract the coefficient of $x^{j+1}$ by ordinary equispaced interpolation of degree $10m+1$ on $[0,1]$ followed by multiplication by $2(j+1)!/(i\Delta)^j$. The coefficient sum of the interpolation rule before the last factor is at most $e^{Cm}$ from the Lagrange denominator $k!(D-k)!/D^D$ at degree $D$. Each input value is an integral of a function of modulus one. The omitted Taylor tail on this interval has fourth norm at most $e^{Cm}a^{10m}$ by the displayed coefficients and the factorial bound. This proves (R8).

Write $M_j=\int u^j e^{-2i\Delta u}d\mu(u)$, with $|M_j|\le1$, $\operatorname{Re}M_0\ge\cos(1/2)$. Gaussian pairing gives
$$
 \begin{split}
 \mathbb E A_i &=(i+1)M_i,\\
 \mathbb E A_i A_h &=(i+1)(h+1)M_iM_h+
              \sum_{p=0}^i\sum_{q=0}^h M_{p+q} M_{i+h-p-q}.
 \end{split}                                                       \tag{R12}
$$
The second sum follows by reversing the order of one of the splits. Set
$$
       H_0=\lfloor B_*m/L_0\rfloor,\qquad M=m+H_0
$$
with a fixed large $B_*$. Estimate the first moments for $i=0,1$ and, for $2\le j\le M$, the second moments at $i=\lfloor j/2\rfloor,\ h=j-i$. These are within the limits of (R11). The second equation at $j$ has two extreme terms giving $2M_0M_j$. Thus no division by a transform at an uncontrolled zero is required.

For detail, fit an image probability law to the listed data in maximum absolute discrepancy, within $e^{-C_*m}$ of the infimum. As in C1 §3 a countable dense family of finitely supported laws suffices by continuity, giving a measurable estimator using the first adequate law. If $\epsilon$ bounds the discrepancy of the listed means and products **between two candidate laws**, let $e_j$ denote the absolute difference of their $M_j$. Then $e_0+e_1\le2\epsilon$ and
$$
                 e_j\le C\epsilon+
                        C\sum_{t=1}^{j-1}(t+2)^2 e_{j-t}.
$$
Indeed the multiplicity at index $t$ in the sum is at most $1+\min(t,j-t)$ and the separate product has weight at most $(\min(i,h)+2)^2$ for the balanced split. Bound one factor in each product by one and use the lower bound on $|M_0|$. Induction gives $e_j\le C' A^j\epsilon$ with a fixed large $A$ such that $C\sum_{t\ge1}(t+2)^2 A^{-t}<1/2$.

For $j\le m$ recover the untwisted moment by expanding $e^{2i\Delta u}$ through $H_0$. The error on either law is at most $e^{1/2}(2\Delta)^{H_0+1}/(H_0+1)!\le e^{-B_*m/2}$ eventually. Indeed
$$
        \log\frac{H_0+1}{2e\Delta}
             \ge L_0-\log L_0+\log(B_*/(2e))\ge L_0/2
$$
uniformly for large $m$. Coefficient conversion costs at most $e^{Cm}$ by A1. Choose $B_*$ large and then $C_*$ large. The fitted and true law have comparison error $\epsilon$ of root mean square at most $3e^{-C_*m}$ by the triangle inequality and (R11). This proves the slit upper bound.

## 6. The disk. Extracting a polynomial from a shrinking lens

We need a different statistic in two dimensions. In coordinates with first axis $\theta$, split the intersection in (R7) at the line $t_1=s/2$ for $0<s<2$. One cap uses $t_1\ge s/2$, $t\in B$, and integrand $F(t)\overline{F(t-s\theta)}$. The other, translated by $-s\theta$, uses $t_1\le-s/2$, $t\in B$, and integrand $F(t+s\theta)\overline{F(t)}$.

Replace the integrands by their plane-wave series through **total order $10m$ in the phases**, as polynomials in $s,t_1,t_2$. The $L^4$ norm of the discarded part, integrated on either cap or on the **whole** disk, is bounded by $e^{Cm}a^{10m}$ uniformly on $|s|\le2$. Indeed expanding each factor and grouping at order $i$ gives total fourth norm at most $C(C'\Delta)^i/i!$ by the multinomial bound, $|u|\le1$, and the Gaussian product rule. The bound holds for the sums of absolute monomial contributions with $|s|$ replaced by 2. For this truncated integrand the sum of the two cap integrals has the form
$$
           \frac{2}{\pi}\arccos(s/2)\,P(s)
                        +\sqrt{1-s^2/4}\,Q(s),                   \tag{R13}
$$
with $\deg P\le10m,\ \deg Q\le10m+1$. Moreover $P(s)$ is **half the sum of the two whole-disk integrals** of the corresponding polynomials.

To prove this, reflect the second cap in the first coordinate. An odd power of the transverse coordinate integrates to zero. For degree $2q$ there, each monomial apart from its $s$ factor requires
$$
                 \int_{s/2}^1 t^j (1-t^2)^{q+1/2}\,dt .
$$
Putting $t=\cos u$ gives $\cos^j u\sin^{2q+2}u$, a finite cosine series of degree at most $j+2q+2$. Its constant term is the full angular integral divided by $\pi$, which is the corresponding whole-disk contribution after the same transverse integration. All other integrated terms are $\sin(k\arccos(s/2))/k$, a square root times a polynomial of degree $k-1$. The identity follows, including the normalization of $P$.

### The two parts can be separated at exponential cost

Write $s=2\cos t$ and restrict $t$ to a fixed subinterval of $(0,\pi/2)$. The right side of (R13) is
$$
              \sum_{p=-D}^D (U_p+t V_p)e^{ipt},
                      \qquad D=10m+2 .
$$
At $M_0=2(2D+1)$ equispaced points $t_j=t_0+j h$, $h=c/D$ with a fixed small $c>0$, these are sums of $(a_p+j b_p)\xi_p^j$ where $\xi_p=e^{iph}$ and $b_p=h V_p e^{ipt_0}$. For the ordinary Lagrange polynomial $L_p$ of the nodes $\xi_q$, use the test polynomial
$$
             H_p(z)=(z-\xi_p)L_p(z)^2/\xi_p .
$$
It has degree $<M_0$, all values zero on the nodes, and $\xi_q H_p'(\xi_q)={\bf1}_{p=q}$. Pairing its coefficients with the samples extracts $b_p$. The absolute coefficient sum is at most $e^{Cm}$ because $|\xi_p-\xi_q|\ge c'|p-q|/D$ and the denominator in $L_p$ has the factorial lower bound $(c'/D)^{2D}(D+p)!(D-p)!$. It follows that all $V_p$ can be extracted at cost $e^{Cm}$, and hence the polynomial $P$ in (R13) as well. Indeed $\sum V_p e^{ipt}=2P(2\cos t)/\pi$. Its monomial coefficients can be read by real polynomial interpolation on a fixed interval, again with cost $e^{Cm}$. The finite separation uses no extrapolation from noisy data without an error bound.

### The recovered field statistics

On the full disk define $K(u,v)=\int_B e^{-i\Delta (u-v)\cdot t}\,d\lambda(t)$, real and symmetric. Use $u_\theta=\theta\cdot u$ and similarly for $v$. For the two true integrands on the full disk the half sum in (R13) would be
$$
   \frac12 \iint K(u,v)\left(e^{-i\Delta s u_\theta}
                    +e^{-i\Delta s v_\theta}\right)dW(u)d\overline W(v).
$$
Thus extracting $[s^j]P$ as above and multiplying by $j!/(-i\Delta)^j$ estimates
$$
        A_j=\frac12\iint K(u,v)(u_\theta^j+v_\theta^j)
                              \,dW(u)d\overline W(v).             \tag{R14}
$$
The omitted whole-disk series has coefficient errors at most $e^{Cm}a^{10m}$ before this multiplication, by the absolute expansion bound. The actual cap measurements have errors of the same order up to the $e^{Cm}$ extraction factor, so (R8) follows. The fourth norm in (R14) is bounded by a constant by integrating a product of two Gaussian linear functionals over $t$, each of bounded eighth norm.



## 7. Removing the disk weight without a tail assumption

Let $\mu_j(\theta)=\int u_\theta^j\,d\mu$. The mean of (R14) is $\mu_j(\theta)$. Put $c_\mu(u)=\int K(u,v)^2d\mu(v)$ and $d\nu_\mu=c_\mu d\mu$. By Gaussian pairing,
$$
 2\big(\mathbb E A_i A_h-\mu_i(\theta)\mu_h(\theta)\big)
 =\int u_\theta^{i+h}\,d\nu_\mu(u)
           +\iint K(u,v)^2 u_\theta^i v_\theta^h\,d\mu(u)d\mu(v).
                                                                    \tag{R15}
$$
This separates a high moment of a positively weighted measure from a term involving powers split between two *independent* image variables.

Choose $H_0,M$ as in §5. Use the products at $i=\lfloor j/2\rfloor,\ h=j-i$ for all $0\le j\le M$ and the single statistics through $k+2H_0$. These orders satisfy (R11), including when $H_0=0$. Recover mixed moments from directional ones using $\theta=(1,t)/\sqrt{1+t^2}$ with an equispaced grid of $2m+1$ points on $[-1,1]$. Multiply by $(1+t^2)^{j/2}$, interpolate, and divide the coefficients by the binomials. This costs at most $e^{Cm}$ by the same Lagrange bound.

Fit a probability law as in §5. Suppose two laws $\mu,\mu'$ agree within $\epsilon$ in all the listed expectations. Then the single statistics bound the differences of their ordinary mixed moments through degree $k+2H_0$ by $e^{Cm}\epsilon$. The kernel $K^2$ has a polynomial approximation through degree $H_0$ in $(u,v)$ with absolute coefficient sum bounded by a constant, and uniform error $e^{-B_*m/2}$ for large $m$. Indeed average the plane wave at $(u-v)\cdot(t+t')$ over two independent pupil variables. Truncate the exponential series, using $4\Delta$ for its argument bound and the estimate after (R12) with $4e$ in place of $2e$. The same tail can be bounded by $(4\Delta)^{H_0+1}/(H_0+1)!$ from the real line remainder. In the last term in (R15) one now needs mixed moments through $\max(i,h)+H_0\le k+2H_0$. Expanding these directional powers costs at most $e^{Cm}$. Hence (R15) and directional interpolation show
$$
 \begin{split}
 \left|\int u^\gamma (d\nu_\mu-d\nu_{\mu'})\right|
            &\le e^{Cm}(\epsilon+e^{-B_*m/2}),\qquad |\gamma|\le M,\\
       \sup_{u\in B}|c_\mu(u)-c_{\mu'}(u)|
            &\le e^{Cm}(\epsilon+e^{-B_*m/2}) .                   \tag{R16}
 \end{split}
$$
The second line uses the same kernel approximation and low moments alone. The constants in $e^{Cm}$ can be chosen independently of $B_*$ since $M,k+2H_0\le2m$ eventually.

The last division by $c_\mu$ takes a different form. On the ball $c_\mu\ge\cos^2(1/2)$. There exists a polynomial $P_\mu$ of degree at most $H_0$ with
$$
     \|P_\mu-1/c_\mu\|_\infty\le C(5\Delta/2)^{H_0+1},
                       \qquad \|P_\mu\|_{\rm coeff,1}\le e^{Cm}.   \tag{R17}
$$
Indeed at any real $u\in B$, continue $c_\mu(z u)$ in a complex scalar $z$ using the two-pupil representation. On $|z|\le(2/5)/\Delta$ every integrand has real part at least $e^{-4/5}\cos(13/10)>0$, by the bounds on the real and imaginary parts of the phase. Cauchy's formula for its reciprocal gives the uniform series tail at 1. The degree-$j$ coefficient is homogeneous of degree $j$ in $u$ by the series and the nonzero constant term. The coefficient bound of A1 applied to the uniformly bounded truncated polynomial proves the second estimate.

For a target normalized polynomial $\phi$ of degree at most $m$, compare its integrals against the two laws by writing them as integrals of $\phi/c_\mu$ and $\phi/c_{\mu'}$ against their respective weighted measures. The difference with common denominator $c_\mu$ is controlled by using $\phi P_\mu$ in the first line of (R16). The other difference is controlled by its second line and the positive lower bound. The approximation errors from (R17) are at most $C\|\phi\|_\infty (5\Delta/2)^{H_0+1}$. Crucially $\|\phi\|_\infty$ grows at most polynomially. To see this for any such polynomial with $L^2$ norm one, restrict it to a segment from a maximizer of its absolute value on the ball to any point of the ball. The derivative in the segment parameter is at most $C m^3\|\phi\|_\infty$ by expanding in Chebyshev polynomials on that segment, bounding each coefficient by twice the supremum and each derivative by twice the squared degree from the cosine formula. So on a homothetic ball of radius $c m^{-3}$ the absolute value is at least half the maximum. Integrate its square. This proves the needed polynomial bound.

Consequently the full vector difference has norm at most
$$
 e^{Cm}(\epsilon+e^{-B_*m/2})+
           {\rm poly}(m)(5\Delta/2)^{H_0+1}.
$$
The last term vanishes uniformly because $\log(2/(5\Delta))/L_0\ge c/\log m$ for $0<\Delta\le1/4$ and $H_0+1>B_*m/L_0$. As before take $B_*$ and $C_*$ sufficiently large. The fit with (R11) has the required risk, and since $2k=m+O(1)$ its budget proves (R1) for $B_0\ge1$. This completes the theorem.

**Physical qualification.** The time-cell index and dynamic range are essential to this comparison. An array returning one long-exposure intensity per pixel need not support (R9). The model does not include temporal mode estimation, gain compression or costs for isolating temporal modes. In particular the finite Poisson experiment D1 is distinct. The thermal proof shows what is retained at bounded brightness and what changes when true coincidence information at high brightness is counted in the camera benchmark.

