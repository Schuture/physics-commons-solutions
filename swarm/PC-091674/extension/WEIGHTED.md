# Suppressing the low output rows at sharp photon cost

**Proved.** This chapter proves (J14) of [B9](SPLIT.md). We work in B1–B6 notation. The cost for a linear measurement $K$ normally includes the largest rms $r(K)$ on the allowed point inputs. Now we can impose a substantially higher penalty on a small initial set of **output** rows of $K e_x$. The image recurrence is needed for this gain at constant precision in the count. Set
$$
  J=\lfloor m/20\rfloor,\qquad F=P_{<J},\qquad
  t=4\Delta,\qquad \beta=0.99 t^{1/8},\qquad 0<t\le1 .
$$
In this chapter all order projections refer to the phased pupil Legendre basis. Use $S_j,s_j,a_j,b_j$ for the B1 scales and indices. In a pairing the symbol $b_j$ will be written as $b_j(x)$ for the B1 §5 polynomial kernel, to distinguish it from the index $\lceil j/2\rceil$. Define
$$
 \begin{aligned}
  \mathcal W(K)&=\max\big\{r(K),\ \gamma r_0(K),\ \sqrt y\|K\|\big\},&
 r_0(K)&=\sup_{|x|\le\Delta}\|F K e_x\|,\\
 h&=\min\{i\ge0:s_i\le\sqrt y\},&
 d_j'&=(a_j-h)_+,\quad A_j=1/s_{b_j}.
 \end{aligned}
$$
We prove for $y>0$, $\gamma\ge0$, $\gamma\le e^{0.1L}$ that there is a linear estimate of the whole coefficient vector, of $o(1)$ uniform ideal bias, with
$$
          \sum_i\|a_i^{\rm vec}\|\mathcal W(K_i)
       \lesssim (1+\gamma\beta^{m/20}) A_m
                         +\frac{\sqrt{my}}{(1+d_m')S}.            \tag{W1}
$$
Here $a_i^{\rm vec}$ are the vector multipliers. To apply this in B9 take $\gamma=\alpha/u,\ y=(v/u)^2$ and multiply by $u$. The bound on $\gamma$ holds by $u\ge e^{-0.502L}$, $\alpha\le\sqrt z\le e^{-0.4995L}$ there. Also $\beta^{m/20}\le e^{-c m}(4\Delta)^{c m}$ for $c=1/2500$.

## 1. A weighted trace estimate

Suppose $D$ is a real linear combination of any finite list of the signed images $D_j$, $j\ge1$, and
$$
                 |\operatorname{tr} KD|\le\mathcal W(K)           \tag{W2}
$$
for all bounded Hermitian $K$. Define
$$
     w_i=(1+\gamma\beta^{(i-J)_+})s_i+\sqrt y .
$$
Then, uniformly in every integer $H\ge0$,
$$
                   \|P_{\ge H}D P_{\ge H}\|_1\lesssim w_H.         \tag{W3}
$$

Here are the changes to the proof of (F3) in [B5](CUTOFF.md), with details of the weighted constants. Keep $R$ and $r_{ip}$ from (F4). We have the strengthened bounds
$$
 \begin{aligned}
  |r_{ip}|&\le C(t/7)^p,\\
  \limsup_{i\to\infty}\sum_{p\ge1}(3/\beta)^p |r_{ip}|
             &\le0.32,\qquad
  \sup_i\sum_{p\ge1}(6/\beta)^p |r_{ip}| =o(1)
                                  \quad(\Delta\downarrow0)
 \end{aligned}                                                    \tag{W4}
$$
where the limsup is uniform. In (F4) use the row weight $b=7/t$ on the core matrix. At a distance $2p$ the upper factor gains $(t/7)^p$ and the lower $(7/t)^p$. Since each unweighted majorant has a factor $t^p$ relative to its value at $\Delta=1/4$, the $0.97$ row bound is unchanged. This proves the first inequality by the same leading inverse estimate and bounded diagonal ratios. In particular the third bound follows, since $6t/(7\beta)\le6/(7\cdot0.99)<1$ and tends to zero. For the second bound take $b=3.1/t\ge3/\beta$. For the large-row limsup of the weighted core minus identity use
$$
          \exp\left((3.1+1/3.1)/16\right)-1<0.24.
$$
Indeed the fixed-distance limits in B5 §2.1 now have parameters $3.1/16$ and $t^2/(3.1\cdot16)$ in the lower and upper factors, respectively, with the same factorial majorants after scaling. The strict numerical inequality follows by summing the exponential through order five and bounding the remaining ratios by $0.22/7$. The part of the elimination row at indices below $i/2$ vanishes uniformly in this weighting by the first estimate and $3.1/7<1$. The limsup after inversion is therefore at most $0.24/0.76<0.32$, and the fixed-distance diagonal ratios tend to one with uniformly summable tails. This proves (W4).

It follows that
$$
       \|P_{\ge H}R F\|\lesssim \beta^{(H-J)_+}.                   \tag{W5}
$$
For $H>J$ sum the diagonals crossing the cut using $\sqrt{s_i/s_{i-2p}}\le1$ and $(t/7)^p\le\beta^{2p}(1/(7\cdot0.99^2))^p$. Otherwise use boundedness. To bound $X=R D R^*$ test (W2) with $R^*P_{\ge H} K P_{\ge H}R$ for Hermitian contractions $K$. Its point norm is $O(s_H)$ by B5 §2.1. Its low output norm has the extra factor (W5). Thus $\|P_{\ge H}X P_{\ge H}\|_1\lesssim w_H$.

We next recover $D$ in the original basis. For $e=0,1$ put $M=\sup_{i,e}|D_{i,i+e}|/w_i$. It is finite since $D$ is trace class and $y>0$. The argument (F5)–(F7) applies with the only change
$$
               w_{i-p-q}/w_i\le \beta^{-p-q}s_{i-p-q}/s_i
$$
for admissible indices. Thus the other terms in the expansion of $X_{i,i+e}$, divided by $w_i$, cost at most $M$ times the sum (F7) with $3$ replaced by $3/\beta$. Its summands have majorant $C(6/(7\cdot0.99))^{p+q}$, and its limsup at large $i$ is at most $1.32^2-1<1$ by (W4) and the falling-factorial limits in B5. For small enough $\Delta$ use the third bound of (W4) at all indices. For bounded indices and width bounded below use $\|D\|_1\le 1+\gamma+\sqrt y$ by (W2) and $w_i\gtrsim 1+\gamma+\sqrt y$ there. This gives $M\lesssim1$.

Finally repeat the trace block estimate (F8). For clarity the part with $i<H$, $j\ge2H-i$ is unchanged, since the row norm estimate there uses only the three-term image recurrence and the unknown high-block trace norm. It costs $O(\Delta/H)\|P_{\ge H} D P_{\ge H}\|_1$. In every other term use $a,b\ge H$, $i=a-2p,\ j=b-2q$, $N'=p+q$ and $v'=\lfloor(a+b-2H)/2\rfloor<N'$. The smaller balanced index is $r'=H-N'+v'$. The balanced-entry estimate just proved bounds $|D_{ij}|$ by $C3^{N'+v'}w_{r'}$ from (F6). In the part of $w_{r'}$ other than $\sqrt y$, the multiplier of $s_{r'}$ is at most $\beta^{-N'}$ times the multiplier of $s_H$. Each pair of elimination entries supplies $(t/7)^{N'}$ times the factorial square root of B5. By the last estimate in B5 §2.3 the corresponding contribution is bounded by
$$
 C w_H\left(\frac{6t}{7\beta}\right)^{N'}
                              \left(\frac{3\Delta}{2H}\right)^{v'}.
$$
The $\sqrt y$ part is bounded directly by the same summable series as in B5 with $(t/7)^{N'}$ in place of $7^{-N'}$. The number of terms per $N'$ is polynomial. Absorption as in B5 proves (W3) for small $\Delta/H$. For the remaining bounded indices with width bounded below, and for $H=0$, the elementary trace bound suffices.

## 2. Scalar estimates

For each $m/2\le n\le m$ we construct a parity-$n$ Hermitian observable supported through degree $6m$ with
$$
 \begin{aligned}
    \operatorname{tr}K_n D_j &=\delta_{nj}\quad(1\le j\le n),\\
     \mathcal W(K_n)&\lesssim
             (1+\gamma\beta^{m/20}) A_n
                   +\frac{\sqrt{ny}}{(1+d_n')S_n},\qquad
         \|K_n\|\lesssim \sqrt n/S_n.                             \tag{W6}
 \end{aligned}
$$
To obtain the last bound as well, in the proof for this $n$ raise $\sqrt y$ if necessary to $(1+\gamma\beta^{m/20})s_{a_n}$. This only increases $d_j'$, and the extra second term in (W6) is covered by the first by $s_{a_n}s_{b_n}\asymp S_n/\sqrt n$. Below, $y,h,d_j'$ are taken after this change until the end of the scalar proof.

For a contrast $D=\sum_{j=1}^n u_j D_j$ satisfying (W2) choose the [B6](BAND.md) observables $M_j=M_{j,H_j}$ with $H_j=a_j-D_j'$ given by
$$
  D_j'=
  \begin{cases}
     0,& j<m/3,\\
     \lfloor 10^{-5} d_j'\rfloor,
           & j\ge m/3,\quad d_j'\log(2m/\Delta)\le 10m,\\
     \lfloor d_j'/4\rfloor,&\text{otherwise}.
  \end{cases}
$$
In particular $H_j\ge j/3-1$.
By (W3) and (F11) the pairings $y_j=\operatorname{tr}M_j D$ satisfy
$$
 |y_j|\lesssim \frac{\sqrt j\, w_{H_j}}{1+a_j-H_j}.
$$
The strengthened inverse estimate corresponding to (F9) is
$$
  |u_n|\lesssim \frac1{S_n}
         \sum_{\substack{1\le j\le n\\ j\equiv n\ (2)}}
                     \beta^{n-j}\sqrt{S_n/S_j}\, |y_j| .          \tag{W7}
$$
To see this, conjugate the scaled matrix in B5 §3 by $\operatorname{diag}(\beta^{-j})$ on the left and its inverse on the right. In $D_0^{-1}Q D_0$ the strictly upper estimates only decrease since the extra factor is $\beta^{2p}$. For the input-output core $E$ at parameter $2\Delta$ both the full matrix and all the leading inverses retain uniform bounds. In B1 §2 the row and column estimates for the middle product minus its phase diagonal become
$$
    \exp[\Delta(\beta^2+\beta^{-2})]-1
       \le \exp[(0.99^2+0.99^{-2})/4]-1<1 .
$$
Thus the leading-block product and the cross error still give uniformly bounded leading inverses for large $n$. This uses only entries and absolutely summable matrix products, so the growing diagonal need not be a bounded operator. Undoing the weight gives (W7).

### Why the cutoff changes

In the third case of the definition of $D_j'$ use a second bound. Here $H_j\ge J$ and $H_j-h\ge 3d_j'/4$. Testing (W2) directly with contractions supported above the cut **annihilates the low penalty exactly**, by $F P_{\ge H_j}=0$. Thus
$$
      \|P_{\ge H_j}D P_{\ge H_j}\|_1
                      \lesssim \Delta^{H_j}/H_j!+\sqrt y
                      \lesssim \sqrt y .
$$
Indeed $H_j\ge m/10$ and $H_j!/h!\ge(H_j/e)^{H_j-h}$ by the geometric mean of the largest factors. Consequently
$$
    \Delta^{H_j}/H_j!
       \le 4^{H_j}s_h (10 e\Delta/(4m))^{H_j-h}\le \sqrt y
$$
for large $m$ using $d_j'\log(2m/\Delta)>10m$ and $\log(4m/(10e\Delta))\ge\tfrac12\log(2m/\Delta)$. The price in available pairs is only a fixed factor.

In the first two cases retain (W3). We have
$$
   s_{H_j}\le s_{a_j}+\sqrt y,\qquad
   s_{H_j}\le e^{0.0001 m}s_{a_j}.
$$
The first follows from $H_j=a_j$ or $H_j\ge h$. The second follows from $s_{H_j}/s_{a_j}\le (2m/\Delta)^{D_j'}$ and the chosen cutoff. Moreover, for large $m$,
$$
   \beta^{n-j+(H_j-J)_+} e^{0.0001m}
                    \le \beta^{(n-j)/2+m/20}
$$
since $(n-j)/2+j/3-1-J\ge 0.11 m$ and $\beta\le0.99$. This is the reason to keep the narrower band of pairs in this case. It puts the low-output penalty on the **clean** term of the estimate.

For all $j\le n$, $(1+d_n')/(1+D_j')\lesssim 1+n-j$ by the definition, using $n-j\ge m/6$ if $j<m/3$. Thus the terms with $\sqrt y$ cost at most $C\sqrt{ny}/((1+d_n')S_n)$ in (W7). The remaining terms cost at most
$$
  \frac{C(1+\gamma\beta^{m/20})}{\sqrt{S_n}}
       \sum_{\substack{j\le n\\ j\equiv n\ (2)}}
         \beta^{(n-j)/2}\frac{\sqrt j\,s_{a_j}}{\sqrt{S_j}}
       \lesssim (1+\gamma\beta^{m/20}) A_n .
$$
For the last inequality the fraction is comparable to $j^{1/4}$ for even $j$ and $j^{1/4}\sqrt{j/\Delta}$ for odd $j$ by B5 §3. Sum the geometric series and use $s_{a_n}s_{b_n}\asymp S_n/\sqrt n$. This proves the dual bound.

Finite-dimensional separation and correction exactly as in the last paragraph of B5 give an observable satisfying (W6). For specificity, the closure of the responses of the $\mathcal W$ unit ball has polar (W2). The estimate on $|u_n|$ includes the desired multiple of the $n$th coordinate unit vector in this closed response set by separation. Approximate, then correct the arbitrarily small finite errors with the B1 observables. All three costs are finite for fixed parameters. The raised $\sqrt y$ gives $\|K_n\|\lesssim\sqrt n/S_n$ by (W6) before compression. Parity projection remains contractive. Compression at $6m$ costs at most $C\|K_n\|\Delta^{6m+1}/(6m+1)!$ in each response or point norm, with $\gamma$ added as a multiplier for the weighted row term. Use (L5) again to correct the finite constraints, parity by parity. The summed corrections to point norms and the operator norm are bounded by a polynomial times $S_n^{-2}\Delta^{6m+1}/(6m+1)!$ before the multipliers. This is negligible even after the $\gamma$ factor, and the correction times $\sqrt y$ is negligible relative to the second term of (W6). This proves (W6), reverting also to the original $y$.

## 3. Simultaneous inversion with unknown higher orders

For $n\ge m/2$ subtract the known constant response of $K_n$. Its row on the object coordinates $\int C_j\,d\mu$ is zero below $n$, one at $n$, and above $n$ has the bound
$$
      |E_{nj}|\lesssim\sqrt{S_j/S_n}\quad
          (j>n,\ j\equiv n\ (2)),                                 \tag{W8}
$$
with the other parity zero. In fact in the proof of (L10) use the single column $j$. The coefficient on the fitted $n$th column costs $C\sqrt{S_j/S_n}$, and the residual kernel on indices above $n$ has trace norm at most $C\sqrt n\sqrt{S_j S_{n+2}}$ by summing its terms with the polynomial ranks. Multiply by the norm bound of (W6) and use $n\sqrt{S_{n+2}/S_n}=O(1)$. The expansion holds uniformly for all points by absolute convergence.

Invert the upper triangular system on $\lceil m/2\rceil,\ldots,m$. The inverse entries above the diagonal are bounded by $C_1^{j-n}\sqrt{S_j/S_n}$ with matching parity, since the square roots telescope on every increasing path and there are at most $2^{j-n}$ such paths. The same bound holds with a larger constant for the resulting coefficients on $j>m$. On this index range it is at most $(C_2\sqrt{\Delta/m})^{j-n}$. Thus the sum of row tail errors weighted by $\sqrt{m-n+1}$ is $O(\Delta/m)$, using $j-n\ge2$ and $j-n\ge m+1-n$. The same weights bound the Legendre conversion up to constants, since its entries are uniformly bounded by B1. After inversion and conversion each observable has vector multiplier of norm at most $C\sqrt{m-n+1}$, by the geometric bound down its inverse column. Summing the costs in (W6) gives (W1) for these observables. Indeed $A_n/A_m$ decreases at least geometrically every two steps down, and $(1+d_m')/(1+d_n')\le 1+m-n$ before the individual raisings, with $S_m/S_n$ geometrically summable.

Use B1 §3 through $n_0=\lceil m/2\rceil-1$ separately for the remaining **input** coordinates. Their total contribution after conversion through $m$ costs at most
$$
 C\sqrt m\left((1+\gamma)A_{n_0}
                         +\sqrt{y n_0}/S_{n_0}\right)
$$
by (L5) and $r_0\le r$. Their bias after conversion is $O(\sqrt m\,\Delta/n_0)=o(1)$. The displayed costs are covered by (W1) since $\gamma\le e^{0.1 L}$, $A_{n_0}/A_m=e^{-L/4+o(L)}$ and $S_m/S_{n_0}=e^{-L/2+o(L)}$. This finishes the weighted estimate and hence the sufficiency proof in B9.

