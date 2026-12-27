# 4K. Uniform estimates for the deformation of Section 4J

**Proved.** For the data of Section 4J, for all sufficiently small fixed $K>0$ there is a shift-equivariant rule with
$$
   \|B\|_\infty\le C K,\qquad
   Q_{j+1}^{-1}M_j(B)Q_j\ \text{diagonal on the whole auxiliary circle}.
                                                               \tag{4K.1}
$$
The rule is continuous on the indicated cubes of admissible geometric data with indices included as discrete data. In any smooth local chart of **one** $w_l$ the sequences $B$ have derivatives through order eight bounded by $C K$, with the same type of continuity for these derivatives. A fixed finite choice of sphere charts on relatively compact subcharts suffices. The $Q_j$ are transfers uniformly close to identity. We prove the estimates including the parameter derivatives needed for the intensity correction. Smallness at fixed $t$ alone would not justify the use of G1 as the interval shrinks.

## K1. Norms and linear bounds

Use $K\partial_t$ in place of $\partial_t$ in the norms of 4G. For readability $|\,\cdot\,|_s$ in this subsection denotes these scaled norms, without parameter derivatives. For a quantity depending also on $z$, the local chart coordinate of any one $w_l$, set
$$
 \|f\|_{s,h}=\max_{|\alpha|\le h} |\partial_z^\alpha f|_s,\qquad
 \|f\|_s=\|f\|_{s,8}.
$$
Include the supremum over chart choices, cells and all allowed inputs. For sequences independent of $t$ use $\|\cdot\|$ to include these eight derivatives (at a fixed chart without this supremum when considering an equation there). Products have the bound
$$
       \|f g\|_s\le C_s(\|f\|_s\|g\|_0+\|g\|_s\|f\|_0)
$$
by expanding the parameter derivatives and interpolating in $t$ as in 4G. That interpolation works with the same constants on the enlarged circle in variable $t/K$. In particular smooth functions of entries bounded in $\|\cdot\|_0$ on a fixed compact range have a bound linear in $1+\sum\|f\|_s$, by the same differentiation and interpolation; uniform bounds on the required ordinary derivatives of the smooth functions are understood. These observations apply also to scaled operator coefficients.

At a current step use
$$
 U_s=1+\|B\|/K+
             \|(Q_{11}-1)/K^4\|_s+\|K Q_{12}/\rho\|_s .
$$
As in 4G all divisions are by smooth extension from nonzero $\rho$. Assume $U_{100}$ is bounded by a fixed constant, possibly large, and all fixed-order norms are finite. In $R,\alpha,a,r,H$ of G3 use the completed $M$ from J3, at the given geometry. The residual $r$ is unrelated to the vectors $r_i$ in 4J. Write $a=e^{i(t+\phi)}$. For $s\ge100$,
$$
 \begin{split}
  \|\phi\|_s &\le C_s K^4 U_s,\qquad
              \|r\|_s\le C_s K^{-1} U_s,\\
      Hc&=c+H_1c+H_2c,\qquad
     \|H_1\|_s\le C_s K U_s,\qquad
     \|H_2\|_s\le C_s K^2 U_s .                              \tag{4K.2}
 \end{split}
$$
Here $H_1$ is supported in $|t|\le K/3$, and norms of operator coefficients mean derivatives on unit constant-in-parameter directions. For orders below 100 replace $U_s$ by $U_{100}$ in these estimates. In fact the diagonal of $M$ differs from $e^{it/2}$ by $O(K^4)$, and its upper entry divided by $\rho$ is $O(K)$ by (4J.6). Conjugation at the two ends costs $O(K^4)$ in the diagonal because $Q_{12}=O(K^2)$, and at most $O(K^{-1})$ after division in the upper entry. In the $B$ derivative, the untransformed normalized upper term is $c$ up to a localized $O(K)$ and a global $O(K^6)$ error by (4J.6). To make the split, subtract the result for $D(t)\exp X(\rho e^{-it}B)$ from the original derivative before conjugating. Terms from a diagonal derivative cost $O(K^3)O(K^{-1})$, and the diagonal changes in the multiplier or denominator cost $O(K^4)$. This proves (4K.2) in low order. The same products give the high estimates by the linear-in-high-norm rule above. Also the **second** $B$ derivative of the normalized upper entry of $M$ is $O(K)$ by (4J.6).

Here is the scaled version of G2 at fixed $z$. Let $P=\mathcal P_\phi$, $P^0=\mathcal P_0$, and denote the right-hand construction of $x$ in (4G.6) by $X_\phi f$. Then
$$
 \begin{split}
 \|P f\|_\infty&\le C K^{-1}|f|_3,\qquad
 \|(P-P^0) f\|_\infty\le C K^{-2}|\phi|_5 |f|_4 ,\\
 |X_\phi f|_s&\le C_s K^{-2}
              (|f|_{s+3}+K^{-1}|\phi|_{s+4}|f|_0).
 \end{split}                                                  \tag{4K.3}
$$
The first bound on $P^0 f$ improves to $C|f|_3$ when $f$ is supported in $|t|\le K/3$. To verify these bounds, in the nonstationary estimate (4G.7) replace the frequency factor by $C_r(1+K(L+|n|))^{-r}$ and the high phase norm by $K^{-1}|\phi|_{r+1}$. Indeed $|\partial_t\phi|_0\ll1$ by (4K.2), and the normalized phase derivative has scaled $r$-norm bounded by $C(1+K^{-1}|\phi|_{r+1})$. Use integration by parts when $K(L+|n|)\ge1$, and otherwise the direct bound. Summing over $L$ costs $K^{-1}$, and over both $L,n$ with weight $(1+K|n|)^s$ costs $O_s(K^{-2})$ at $r=s+3$ on the selected signs. The difference estimate costs one more factor of $K^{-1}$ from the multiplier with $L$ angles. For $P^0$ in the localized case the integrals have support of length $O(K)$, giving the saving asserted.

For sufficiency of $P f=0$ repeat the distribution argument in G2 with
$$
        R_*=\sup_{j,n}|(Z_j)_n|/(1+K|n|).
$$
It is finite, at most $C K^{-1}|f|_3$, by the scaled nonstationary estimate and the trivial bound for $L\le3|n|$. The commutator for $(Z_j)_{-1}=0$ has scaled order-four norm at most $C K^{-2}|\phi|_9 R_*$ by summing the scaled coefficient estimate on opposite signs, now with two index sums on scale $K^{-1}$. Propagating its contributions to the two projections as in G2 gives $R_*\le C K^{-3}|\phi|_9 R_*$. The initial term tends to zero at fixed $K$ by the same summable Fourier tail. Since $|\phi|_9=O(K^4)$ this again implies $Z=0$. Conversely for any bounded smooth solution the obstruction vanishes: telescoping in both formulas (4G.4) leaves the solution and a remote boundary term tending to zero in distributions by (4G.7) at fixed $K$. This proves uniqueness among smooth solutions as well.

In particular $PH$ is within $O(K)$ of identity on real bounded sequences at each fixed geometry. Indeed $P^0 c=c$, and (4K.3) applies with the localized gain on $H_1$ and the crude bound on $H_2$. Thus for
$$
              \mathcal D x+Hc=f
$$
use $c=(PH)^{-1}P f,\ x=X_\phi(f-Hc)$. At fixed parameter this gives
$$
 \begin{split}
  \|c\|_\infty &\le C K^{-1}|f|_4,\qquad
  |x|_s\le C_s K^{-2} \big(|f|_{s+4}+U_{\max(s+4,100)}|f|_4\big).
 \end{split}                                                  \tag{4K.4}
$$
For the $x$ estimate the term $c$ in $Hc$ needs separate care because $\|c\|_\infty$ can cost $K^{-1}$. For constant-in-frequency input, $X_0 c=0$: the terms at zero phase perturbation have strictly negative modes for $X^+$ and nonnegative modes for $X^-$. We have
$$
              |X_\phi c|_s\le C_s K^{-3}|\phi|_{s+4}\|c\|_\infty .
$$
Indeed the empty product contributes zero to the selected projection. When $K(L+|n|)<1$ subtract the zero integral at zero phase perturbation for the selected mode, costing $L|\phi|_0$. For the large frequencies integrate by parts $s+3$ times as in (4K.3). Since the amplitude is constant, in every term the differentiated normalized phase derivatives use a **positive** number of derivatives, totaling $s+3$. Applying interpolation to the perturbation of the normalized derivative gives the factor $C_s K^{-1}|\phi|_{s+4}$, since its scaled order-zero norm is bounded. Summing proves the estimate. This bounds the constant contribution in (4K.4), and (4K.2)–(4K.3) bound the other terms.

We record explicitly how parameter derivatives enter. The smooth solutions at fixed $K$ are differentiable through all eight orders in $z$ when the data have these derivatives and arbitrary fixed $t$ regularity. Indeed in the series for the obstruction and the projected solution each differentiated product of length $L$ costs at most a polynomial in $L$ times fixed smooth bounds, hence is summable at any fixed output order by additional integrations by parts on the same signs as before. This gives derivatives of the operator $PH$ in the operator norm on sequences. Differentiate its bounded inverse by the usual product rule. These arguments can be made on slightly enlarged charts before restricting to compact subcharts; the inputs of J1–J3 permit this. For estimates uniform in $K$, use **the equation** after differentiating and smooth uniqueness, thus paying only four additional scaled orders per parameter derivative. Specifically,
$$
 \begin{split}
 \|c\|&\le C K^{-1}\|f\|_{100},\\
 \|x\|_s&\le C_s K^{-2}
       \big(\|f\|_{s+36}+U_{s+36}\|f\|_{100}\big),
                                    \qquad s\ge100 .           \tag{4K.5}
 \end{split}
$$
Here is a verification of the derivative count. Apply (4K.4) at $z$ to each derivative of order $h\le8$. Its new forcing consists of the differentiated $f$ and sums
$(\partial_z^\beta a)\partial_z^{\alpha-\beta} x$ and
$(\partial_z^\beta H)\partial_z^{\alpha-\beta}c$
with $0<|\beta|\le h=|\alpha|$. For orders $s$ with $s+4(h+1)\le100$ the bound on the new forcing at scaled order $s+4$ is $C\|f\|_{100}$ by induction: the coefficients cost respectively $O(K^4)$ and $O(K)$ by (4K.2), absorbing $K^{-2}$ and $K^{-1}$ from lower derivatives. Thus the low estimates include the indicated control bound. At larger $s$ use the product estimate at the start of K1 to put the high cost either on the coefficient or on the lower derivative. This gives the same induction with bound $C_s K^{-2}(\|f\|_{s+4(h+1)}+U_{\max(100,s+4(h+1))}\|f\|_{100})$ on the order-$h$ derivative of $x$ at order $s$. The control always uses only low orders. This proves (4K.5). The continuity assertion of G3 holds with these parameter derivatives at any finite stage: truncate the convergent series including differentiated versions, and for $(PH)^{-1}$ use the uniform Neumann series and the inverse derivative formula.

## K2. An initial improvement

Use the Newton step of G3 on the completed transfers with $Q=1,B=0$. Here $f=-r$ is supported on the small arc and $\|f\|_s=O_s(K)$ at every fixed order by (4J.6). Take the entire first step **without smoothing**. Then
$$
                \|c\|\le C K,\qquad \|x\|_s\le C_s K^{-1}.
$$
For the first assertion use the improved estimate for $P^0 f$ on the arc. For parameter derivatives, in $\mathcal P_\phi f$ the zero-phase part still has this improvement. The remaining terms are $O(K^2)\|f\|_s$ for some fixed $s$, also with parameter derivatives. Indeed a differentiated exponential of $L$ phases contributes sums with $b\ge1$ differentiated phase factors of scaled size $O_s((L K^4)^b)$ for $b\le8$. Use $b+4$ integrations as in (4K.3), summing at cost $O(K^{-1-b}K^{4b})$. Undifferentiated differences use (4K.3). The same estimates on $PH-1$ use the localized $P^0 H_1$ and global $P^0 H_2$, and give $O(K)$ with derivatives. Thus the better bound on $c$ persists. The bound on $x$ follows already by (4K.5).

For clarity the nonlinear estimates used both here and later are as follows. At low order 100 under the stated bounds on $U_{100}$, change $B$ by $c$ and $Q$ by right multiplication by $\exp X(\rho y)$, with
$$
                   \|c\|\le K d,\qquad
                   \|y\|_{100}\le K^{-1}d,\qquad d\le C_* .
$$
Here $C_*$ can be any fixed constant. After removing the first-order terms, the upper entry of $R$ divided by $\rho$ changes by at most $C K^3 d^2$ in that norm. In fact in the $M$ update alone the second derivative bound is $O(K)$ after division in the upper entry, giving $O(K^3 d^2)$ there. The diagonal derivative in $B$ costs $O(K^3)$ before multiplying by $c$, and its second derivative is also $O(K^3)$. Under the old $Q$ factors these bounds give a first-order diagonal change $O(K^4d)$ and at most $O(K^3 d^2)$ for the normalized upper remainder, since $Q_{12}/\rho=O(K^{-1})$. Each added gauge has off-diagonal $O(K^2d)$, diagonal change $O(K^4 d^2)$ and upper remainder after division $O(K^3 d^3)$ by the exponential series. Products of two new off-diagonals in an upper entry must multiply an old off-diagonal, of normalized size at most $O(K^{-1})$. One new off-diagonal multiplying a changed diagonal costs $O(K^{-1}d)O(K^4d)$. These estimates give the claimed remainder, using exactly the conjugated upper entry before the new division by $\bar\alpha$ as in G3.

For the initial step the same argument is valid at **every fixed order**, using the bounds there with no cutoff. Thus after this first step
$$
                    U_s=O_s(1),\qquad \|r\|_s=O_s(K^3)
                                                               \tag{4K.6}
$$
for every fixed $s$. In the following steps use a fixed bound on $U_{100}$ exceeding this initial one by at least one. Thus all inverse estimates hold by choosing $K$ sufficiently small, with no circularity in the constants of the first step.

## K3. Smoothed iteration

Use a smooth Fourier cutoff $S_N$ in $t$, equal to one up to $|n|\le N/K$, zero above $2N/K$, using a fixed even smooth profile. For $s\ge r$,
$$
 \|S_N f\|_s\le C_s N^{s-r}\|f\|_r,\qquad
 \|f-S_N f\|_r\le C_s N^{r-s}\|f\|_s\quad(s>r).
$$
For verification the circle multiplier $\psi(n/L)$ for a smooth compact profile and $L\ge1$ has bounded kernel $L^1$ norm, by summing the absolute coefficients for distance from zero $\le1/L$ and otherwise using two summations by parts (sum of second differences $O(1/L)$). Apply the same proof with extra powers on the profile and $L=N/K$ for the first bound. For the second decompose the tail into dyadic differences of cutoffs, using the $s$th derivative on each piece and dividing by the corresponding scaled powers off zero. Sum the geometric bounds. Parameter derivatives commute throughout.

Take $N_0=K^{-1/20}$ and increase by $N\mapsto N^{3/2}$. Set $H_*=8100$. Maintain
$$
       \|r\|_{100}/K^2\le N^{-10},\qquad U_{H_*}\le N^{300}.
                                                               \tag{4K.7}
$$
These hold initially by (4K.6). The high-order bound for $r/K^2$ is $C K^{-3} N^{300}\le C N^{360}$ by (4K.2). Solve (4G.8), then use the update $y=S_N x$. By (4K.5) and interpolation between the two orders (gap 8000),
$$
 \begin{split}
 \|c\|/K &\le C N^{-10},\\
 \|x\|_{100} &\le C N^{-10+36\cdot370/8000}\le C N^{-8},\\
 \|x\|_{H_*-36}&\le C N^{360},\qquad
 \|x-y\|_{100}\le C N^{360+36-8000},\qquad
 \|y\|_{H_*}\le C N^{396}.
 \end{split}                                                  \tag{4K.8}
$$
In particular the increments in the quantities defining $U_{100}$ sum to a quantity tending to zero with $K$, by multiplying the gauge entries as in K2. Indeed the scaled diagonal change costs $O(\|y\|_{100}+\|y\|_{100}^2)$, and the scaled upper change $O(\|y\|_{100})$. Use the Taylor remainder of K2 with $d=C N^{-8}$ and add the linear tail. Then
$$
 \|r'\|_{100}/K^2\le C\big(K^{-2}\|x-y\|_{100}+K N^{-16}\big)
                                  \le N^{-15}
$$
for small enough $K$, including the new division by $\bar\alpha$ with bounded inverse. The new $U_{H_*}$ is bounded by $C(U_{H_*}+\|y\|_{H_*}+\|c\|/K)\le N^{450}$ by multiplying the normalized entries with the product estimate in K1. To see there is no negative power of $K$ in that multiplication, write the old upper entry as $(\rho/K)v$ and the new gauge upper entry as $(\rho/K)(K y)\sinh|\rho y|/|\rho y|$. Then their product in the diagonal divided by $K^4$ has the bounded factor $|\rho|^2/K^6$, and the new diagonal minus one divided by $K^4$ has a bounded smooth factor times $K^2 |y|^2$. This proves (4K.7) at the next step.

Uniform convergence in the low norms now proves (4K.1), including the eight parameter derivatives and continuity as in G4. In particular the moved positions from (4J.2)–(4J.3) differ from (4J.1) by $O(K)$, with this derivative bound in **any one** local $w$ chart. The physical result about all products follows as in H4, since the chosen widths and strict host gaps persist and all changes are bounded in the mean derivative scaling.

**Numerical.** In addition to the tests of G2–G4, [check_freeband.py](../scripts/check_freeband.py) checks the Fourier support gain and the powers in (4K.7)–(4K.8). The high derivatives here are only used for an existence proof. The [finite checks](../data/check_freeband.txt) do not give an admissible numerical value of $K$ for the theorem.
