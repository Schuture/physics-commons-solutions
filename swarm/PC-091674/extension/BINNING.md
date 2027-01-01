# Losing the time labels of thermal photons

**Theorem 23. Proved in the cases specified below.** In a camera resolving one time bin at a time, merging $M$ independent thermal modes multiplies the mean detected photons by $M$ but **divides** the useful brightness in a coincidence term by $M$. Thus higher flux by widening a time bin has a different effect from increasing the occupancy of each mode.

## 1. Model and laws

Use [THERMAL](THERMAL.md) and [BRIGHT](BRIGHT.md). Let $B>0$ denote the detected brightness **per temporal mode** as in A14. A single bin contains a known number $M\ge1$ of independent such modes. The camera sums their counts, recording all positions in a bin but with no remaining temporal labels inside it. The minimum fixed budget in detected units is the number of bins times $MB$. Optical lower bounds allow arbitrary access to all modes. Optical upper bounds use spatial processing identically in each and only the summed counts. Observers cannot choose smaller bins. Assume $\log(1+B)+\log M\le C_0 L$ for fixed $C_0$, or use the clean law below with no upper bound on $B,M$.

* **Clean incident light, either geometry.** With the efficiency of the arm in each equation,
$$
 \boxed{\displaystyle
 \begin{split}
   \log(\eta n_Q)&=\log\big(MB+e^L\big)+o(L),\\
   \log(\eta n_D)&=\log\left(MB+\frac{e^{2L}}{1+B/M}\right)+o(L).
 \end{split}}                                                       \tag{T1}
$$
For example, with $B=e^{\alpha L+o(L)}$, $M=e^{\gamma L+o(L)}$, $\alpha,\gamma\ge0$, the coefficients are $\max(\alpha+\gamma,1)$ and $\max(\alpha+\gamma,2-(\alpha-\gamma)_+)$. If the per-bin flux $MB$ is fixed, the useful brightness for coincidences is $(MB)/M^2$.
* **Covariance displacement of A14, with the stated bound on growth.** Use the same $a,w,F=w^{2l}$ as there. In either geometry
$$
        \log(\eta n_Q)
          =\log\left(MB+a^{-2m}(F+B F^2)\right)+o(L) .            \tag{T2}
$$
For the slit,
$$
 \boxed{\displaystyle
 \log(\eta n_D)
   =\log\left\{ MB+a^{-2m}
          \left[\frac{1}{1+B/M}+B F^2+\min(1,M B F^2)\right]\right\}
                                                      +o(L).}     \tag{T3}
$$
For the disk, the right side of (T3) is a lower bound with $o(L)$ slack. The proof also gives a mean-only upper bound with the brackets replaced by $1+B F^2$, so the two match, for example, if $B\le M$ or $M B F^2\ge1$. The matching upper bound in the remaining cases is proved separately in [ANGULAR](ANGULAR.md).

The extra term $\min(1,M B F^2)$ has a statistical origin. Even an effectively noiseless integrated intensity can provide only one sample of the fluctuations of its spatial shape per bin. Its mean, on the other hand, can benefit from many independent modes inside the bin.

## 2. Lower bounds for all orders of the spatial data

The one-bin bound is immediate. All A13–A14 optical lower bounds remain valid with all time labels revealed. We prove two further estimates for the camera.

### Covariance differentiation in a bin

Repeat (R3) of A13 with $M$ iid Gaussian fields $F_{ir}$ in finite spatial modes $i$, $1\le r\le M$. Now put $Y_i=\sum_r|F_{ir}|^2$ and $\lambda_i=B Y_i$. With $X_i=N_i-\lambda_i$ for the aggregated counts, the two conditional score terms in (R4) become
$$
 \begin{split}
 U&=\sum_{ij} H_{ij}
       \frac{\sum_r \overline{F_{ir}}F_{jr}}{Y_i Y_j}
                     (X_i X_j-{\bf1}_{i=j}N_i),\\
 V&=M\sum_i H_{ii} X_i/Y_i .
 \end{split}                                                       \tag{T4}
$$
Indeed the derivative of the conditional log mass in $F_{ir}$ is $\overline{F_{ir}} X_i/Y_i$. Its mixed derivative at the same index gives $X_i/Y_i-N_i |F_{ir}|^2/Y_i^2$. Contract over $r$ and add the product of log derivatives, as in A13. Cauchy–Schwarz gives $\mathbb E|U|^2\le2B^2\|H\|_{\rm HS}^2$. For $M\ge2$, $Y_i$ is gamma of shape $M$ and scale $R_{ii}$, so
$$
             \mathbb E|V|^2\le 2MB\sum_i |H_{ii}|^2/R_{ii}.
$$
For $M=1$ use (R3), where the log factor is absorbed by $1+B$. The continuous approximation and testing in A13 §3 now give
$$
              \eta n_D\ge e^{-o(L)}a^{-2m}/(1+B/M).              \tag{T5}
$$
The one-bin and optical bounds finish the clean lower proof, also without any growth restriction.

### Separating a change of mean from a change of fluctuations

For noisy covariance we need one more bound. With $F=w^{2l}$ we prove
$$
              \eta n_D\ge e^{-o(L)}a^{-2m}\min(1,M B F^2).         \tag{T6}
$$
If $M$ is at most a fixed polynomial in $L$, this follows from (B3) up to $e^{o(L)}$. For large $M$ the camera does not see the separate fields, and we must control how much distinguishability survives summing intensities.

We first prove a finite-rank information bound. On a covariance path of rank $d'$ on a fixed support, let $R$ be the covariance and $H$ its derivative. Their image-plane diagonals are $r(y),h(y)$. For $M\ge 2d'+8$ the information per bin satisfies
$$
 I\le C MB\int h(y)^2/r(y)\,dy
                  +C(1+d')^{C}\|R^{-1/2}H R^{-1/2}\|_{\rm HS}^2. \tag{T7}
$$
All inverses are on the support. The bound applies to an arbitrary finite partition of the full continuous record.

To prove it, at the given parameter write the empirical field covariance as $R^{1/2} W R^{1/2}$ with $W=G G^*/M$, $G$ a $d'\times M$ matrix of independent standard circular complex normals. Set $A=R^{-1/2} H R^{-1/2}$. The mixture likelihood of the aggregate depends on the fields only through that covariance. The derivative of the field law gives the score
$$
                S_{\rm cov}=M\operatorname{tr} A(W-I)
$$
before taking conditional expectations. This follows from the Gaussian density derivative on the support.

We also need a **translation** of $W$ by $A$. For a bounded record event let $f(W)$ be its conditional Poisson probability with intensity the diagonal of $MB R^{1/2}WR^{1/2}$. Then
$$
     \mathbb E D_A f(W)=\mathbb E f(W) S_{\rm tr},\qquad
         S_{\rm tr}=\operatorname{tr} A[M I-(M-d')W^{-1}].         \tag{T8}
$$
Indeed the vector field $\dot G=\tfrac12 A W^{-1}G$ gives $\dot W=A$. The real divergence of this vector field is $(M-d')\operatorname{tr} A W^{-1}$ by differentiating its entries, using twice the real part of the summed complex derivatives in $G_{ij}$. For each column $j$ the derivative of the inverse contributes the factor $-(G^*W^{-1}G)_{jj}/M$ times the direct trace, and these factors sum to $-d'$. The Gaussian density contributes $-M\operatorname{tr}A$. Integration by parts gives (T8).

For justification one can first use $(W+\epsilon I)^{-1}$, $\epsilon>0$, and truncate at a large Gaussian radius. The induced matrix derivative has norm at most $\|A\|$ and converges to $A$ almost surely. The conditional event probability has bounded directional derivative by the Poisson intensity coupling, at most $MB\|R^{1/2}\dot W R^{1/2}\|_1$. Differentiability in the positive cone also follows from the Poisson series with finite total intensity, differentiating its multilinear products of the intensity measure. The trace terms in the divergence are dominated by constants times $1+\|W^{-1}\|$. The required moments follow just below, so the cutoffs can be removed by dominated convergence.

The remaining score difference is
$$
           S_{\rm cov}-S_{\rm tr}
          =\operatorname{tr} A\big[M(W-I)^2W^{-1}-d'W^{-1}\big].
$$
Its second moment is bounded by $(1+d')^C\|A\|_{\rm HS}^2$ up to an absolute constant. For each entry of $W-I$ the eighth moment is $O(M^{-4})$ since every index in a centered sum must occur at least twice, and the Gaussian moments are finite constants. Hence $\mathbb E\|W-I\|_{\rm HS}^8\le C(d')^8/M^4$. The inverse diagonal entry $(W^{-1})_{ii}$ equals $M$ divided by the squared distance of the $i$-th row of $G$ to the span of the others, by Schur complementation. Conditional on the other rows this squared distance is gamma of shape $M-d'+1$ and scale one by unitary invariance. Thus the fourth moments of the inverse diagonal entries are uniformly bounded by the gamma integral. Bound operator norm by trace and apply Cauchy–Schwarz in the last score display.

By (T8) the conditional score from $S_{\rm tr}$ can be represented by a shift of the Poisson intensity by $MB h(y)$ at each fixed $W$. The information of this term is at most the average of
$$
          MB \int \frac{h(y)^2}{[R^{1/2} W R^{1/2}](y,y)}\,dy .
$$
For fixed positive $W$ the ratio of perturbation to intensity is bounded by $\|A\|\|W^{-1}\|$ wherever the intensity is positive, so the Poisson score formula follows by differentiating the likelihood. At each $y$ with $r(y)>0$, the random denominator divided by $r(y)$ is gamma of shape $M$ and scale $1/M$. Its expected reciprocal is $\le2$. Taking conditional expectations of the remaining score difference can only decrease its squared norm. The square of the sum costs at most twice the sum of squares. This proves (T7).


### Applying (T7) to the source

Use the projection $\mathcal P$, relative perturbation $H$ and remainder $E$ from (B4) of A14 with an arbitrarily large fixed $C_1$. For $R=\Delta$ in A14 notation, the clean lower bound already suffices for (T6) through the one-bin condition. Otherwise compress the two covariances and add the negative part of $\mathcal P E\mathcal P$ to the positive alternative and its positive part to the negative alternative. This gives two finite covariances with difference $\mathcal P H\mathcal P$. As in A14 the trace-distance cost in the optical experiment is negligible, also after time aggregation, since we need only consider total detected budgets $\le e^{2L}$ in (T6). Indeed the per-mode projection tail and added covariance traces are $\le e^{-C_1 L}$ and the squared coupling cost is bounded by the total budget times those tails.

On the linear segment of these modified covariances the compressed negative original is dominated by three times the current covariance, by the factor-three domination of the original states. Thus the relative derivative norm is at most $3\lambda$ with $\lambda=e^{o(L)}(\Delta/R)^m$ in A14 notation. The support is common, since the derivative vanishes on its kernel at either end by the same bound in operator order. The rank $d'$ is polynomial in $L$. Hence the second term of (T7) is bounded by $e^{o(L)}a^{2m}/F^2$. Use the finite-rank bound if $M\ge2d'+8$ and the earlier polynomial argument otherwise.

The image-plane integral in (T7) is at most $e^{o(L)}a^{2m}$. To see this, the original integral has this bound by A13 §3. The modified covariance differs in trace norm by at most $C e^{-C_1L/2}$ from the original along the path, since the discarded diagonal trace controls the cross block by Hilbert–Schmidt Cauchy–Schwarz on square roots. The same holds for the derivative. Image diagonal $L^1$ differences are bounded by trace norm, by the spectral theorem. The function $(s,h)\mapsto h^2/s$ is Lipschitz on $|h|\le C(1+\lambda)s$ with constant at most $C'(1+\lambda)^2=e^{o(L)}$. This proves the assertion by choosing $C_1$ large.

The resulting per-bin information is at most $e^{o(L)}a^{2m}(MB+F^{-2})$. For any fixed binary decision use the Hellinger path bound as in A13, or sum conditional score variances for independent bins before coarsening to that decision. Testing gives (T6). This proves all stated lower bounds, since sums and maxima of finitely many positive terms are within constant factors.

## 3. Upper bounds with a binned camera

For optical measurements use the A13 or A14 projectors, assigning a single setting to all modes within a bin. The same estimators of linear means are obtained by summing counts. Integer allocation of bins increases the total budget by at most a polynomial number of bins, allowed by (T1)–(T2). In the remaining proof we focus on the camera.

### Means alone

At $B\le1$ the linear camera estimate in A13 §3 suffices up to rounding. For the clean model at arbitrary $B$ one can use **all** the single estimates of $A_j$ through degree $m$ on the disk or $m+H_0$ on the slit, where $H_0$ is as in A13 §5. In the slit use the first identity in (R12) and remove the twist by the same Taylor series there. On the disk $\mathbb E A_j$ is the directional moment. These are additive statistics across temporal modes irrespective of access to the labels. By (R10), (R8), direction interpolation and coefficient conversion, the cost in detected photons is at most $e^{Cm}(MB+a^{-2m})$.

For noisy covariance with $B\ge1$ repeat A14 §§3–5. If $s<\varepsilon L_0$ the simple linear estimates already suffice within $e^{O(\varepsilon L)+O(m)}$ and rounding. Else use single estimates through $J$ in (B6), with the twisted moments on the slit and ordinary moments on the disk. Equations (R8)–(R10) with $t$ in place of $a$, as justified in A14 §5, bound variance per mode by $e^{CS}(1+t^{-2m}/B)$. The $M$ modes give a sum of independent contributions, so for either geometry the detected upper budget can be taken as
$$
            e^{o(L)}\big\{ MB+a^{-2m}(1+B F^2)\big\}.             \tag{T9}
$$
Here as in A14 we let $\varepsilon$ decrease after the large-order limit.

### Estimating a single-mode covariance without time labels

In a single mode denote the first and second ordered distinct-click statistics in (R9) by $Y_i,C_{ih}$, using brightness $B$ in the denominators. Write $m_i=\mathbb E Y_i$. In a bin one can compute
$$
        T_i=\sum_{r=1}^M Y_{ir},\qquad
        P_{ih}=\sum_{r=1}^M C_{ih,r}
                         +\sum_{r\ne s}Y_{ir}Y_{hs} ,
$$
by summing over all detections and over distinct ordered detections, respectively. The $r,s$ indices are latent. With two independent bins 1 and 2, the statistic
$$
            Z_{ih}=\frac{P_{ih,1}+P_{ih,2}
                         -T_{i,1}T_{h,2}-T_{i,2}T_{h,1}}{2M}
$$
has expectation $\mathbb E C_{ih}-m_i m_h$. Add $T_{i,1}T_{h,2}/M^2$ to estimate $\mathbb E C_{ih}$ itself. Thus this procedure preserves exactly the small approximation biases already handled in A13–A14.

For the balanced pairs used there the variance of either of these two estimates of covariance or product is bounded by
$$
                 e^{CS}(1+t^{-m}/B+t^{-2m}/B^2),                 \tag{T10}
$$
using $t=a$ in the clean case. In the clean case $S=m+L_0$ and use the degrees of A13. In the noisy slit case use A14's $t,S$ and degrees. To check, center each $Y_i$ by $m_i$ and replace each $C_{ih}$ by $C_{ih}-m_iY_h-m_hY_i+m_im_h$. This leaves the numerator of $Z_{ih}$ unchanged upon expanding. The within-mode terms have the variance in (T10) before summing by (R10) and $|m_i|\le e^{Cm}$. Their centered fluctuations are independent across modes, so the denominator $2M$ suffices. For products on two different modes of centered $Y$ variables, a covariance term vanishes unless both indices are reused, in the same or reverse order, by independence and zero means. There are at most $C M^2$ such pairs and the product of the two variance bounds for $Y_i,Y_h$ fits in (T10). Cauchy–Schwarz or the triangle inequality combines the terms. The independent-bin product of averages $T_i/M$ uses the same bound even with its means included.

### Optimizing the two estimators

For the clean model both geometries use only singles and products in A13 §§5–7. Thus with independent pairs of bins and $B\ge1$ their budget bound is
$$
                  e^{O(S)} M (B+a^{-m}+a^{-2m}/B).
$$
The middle term is bounded by the sum of the other two. Taking the cheaper of this and the means proves (T1) for arbitrary $B,M$. For the noisy slit, the tilted-moment argument of A14 needs only singles and products as well. With $B\ge1$, (T10) gives the camera side of (B7) multiplied by $M$, that is at most
$$
          e^{o(L)}\{MB+M a^{-2m}(1/B+B F^2)\}
$$
after balancing and passing to the leading precision. Compare with (T9). For nonnegative $x,y$, $\min(1,x+y)$ is within a factor two of $\min(1,x)+\min(1,y)$. Applying this with $x=M/B,y=M B F^2$ proves (T3) after retaining the common terms $MB$ and $a^{-2m}B F^2$, and including the $B\le1$ case.

**Scope.** These are bounds for the specified detector time window. At zero displacement they give a matched answer in both geometries. The displaced disk receiver of A14 uses a third-order cumulant. The centered-pair variance argument above does not automatically give (T10) for that statistic. Formula (T9) and the lower bound still apply there. A16 closes this gap by extracting high angular harmonics at the second order.

