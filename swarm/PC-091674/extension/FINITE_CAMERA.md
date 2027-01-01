# A certified obstruction for the perfect continuous camera

**Computer-assisted proof, rational arithmetic.** At $m=4$, $\Delta=1/4$, $\tau=0.1$, any direct-imaging estimator in the one-dimensional model requires **at least 33,555,147,448** incident photons. This holds for a fixed count, or as a lower bound on expected photon number for an independent Poisson exposure of known mean. The detector is given the full real position of every incident photon with no dark counts or jitter. The result also bounds any camera obtained from it by independent shifts, thinning, background replacement, pixelization, or independent extra counts. This sharpens the finite comparator of the supplied run by changing the hard family and treating the nonderivative part of the weighted integral more closely. The magnitude is a lower bound, not the exact threshold.

## 1. A hard family

Use the probability $P$ and signed measure $H$ symmetric about zero with **combined** masses at absolute locations $1,1/\sqrt2,0$ respectively
$$
 P=(1-3\alpha/4,\alpha/2,\alpha/4),\qquad
 H=((1+b)/4,-1/2,(1-b)/4),\qquad
 \alpha=5/8,\quad b=1/225.
$$
They have mass one and zero. For $B=\max |H_i|/P_i=8/5$ the laws $P+vH$ are nonnegative on $|v|\le1/B$. The fourth rescaled Legendre coefficient has slope
$$
 L=\tfrac38\int(35u^4-30u^2)\,dH(u)=1577/960 .
$$
One can use atoms here even in a density problem. At any fixed finite budget, replacing each atom by a uniform interval shrinking to it within the support makes target values converge uniformly in $v$. Camera laws converge in $L^1$ by continuity of translations of the integrable intensity, and TV convergence of the full records follows by telescoping with the fixed or expected photon count. Clip the fourth estimate to $[-3,3]$ without increasing risk. Its loss is then bounded and this transfers any uniform risk bound for densities to the atomic family. This argument precedes the use of Fisher information and requires no continuity of Fisher information under smoothing.

Denote camera images of $P,H$ by $p,g$ and let $r_*=\sup |g|/p$. With prior density $w(v)=(15B/16)(1-B^2v^2)^2$ on this interval, the Fisher integral of the prior is $10B^2$. By symmetry the per-photon information averaged under the prior is at most
$$
 I=\left(1+\frac{(r_*/B)^2}{7[1-(r_*/B)^2]}\right)\int g^2/p .
$$
Indeed average the reciprocals of $p\pm v g$. For $y=v^2(g/p)^2$ use $1/(1-y)=1+y/(1-y)\le 1+y/[1-(r_*/B)^2]$. Integrating the polynomial prior gives $\mathbb E_w v^2=1/(7B^2)$. Integrate by parts in $v$ in the joint prior and data law. The expectation of the estimation error times the joint score is $L$, since the boundary terms vanish. The data score has conditional mean zero and second moment $n\int g^2/(p+vg)$, by independence or by conditioning on the observed Poisson count. The ratio bound below makes the individual scores bounded on the full interval, justifying differentiating under the integral including the Poisson sum. Cauchy–Schwarz gives the Bayes and hence minimax lower bound $L^2/(10B^2+n I)$. No unbiasedness assumption enters.

## 2. An integral certificate

Let $s=107/500$, $\delta=3/50$, $X=\Delta u$ and $A=\mathbb E_P\sin^2 X$. The alternating series of $(1-\cos(2X))/2$ through degrees 8 and 10 bounds $A$ between $A_-$ and $A_+$. Put $B_0=1-2A_+$. The code checks $A_-\ge B_0 s^2$. Thus
$$
 p(x)\ge\frac{(1-2A)\sin^2 x+A}{\pi(|x|+\Delta)^2}
 \ge\frac{B_0(\sin^2 x+s^2)}{\pi(|x|+\Delta)^2}.                \tag{W1}
$$
In frequency coordinates write
$$
 G(z)=(1-|z|)\int e^{2i\Delta z u}dH(u)\quad(|z|\le1),\qquad
 g(x)=\pi^{-1}\int_{-1}^1 e^{-2ixz}G(z)\,dz ,
$$
using the triangular transfer, and zero for $G$ outside. This is a real even transform. On $[0,1]$, $G=(1-z)\sum_j d_j z^j$ with $d_j=(-1)^{j/2}(2\Delta)^j\int u^j\,dH/j!$ for even $j$, zero otherwise. Only $j\ge2$ enter. Consequently
$$
 \pi\sup |g|\le\sum_j 2|d_j|/((j+1)(j+2))=U_0,\qquad
 \pi\sup x^2 |g(x)|\le\sum_j(j+1/2)|d_j|=U_2.
$$
The second bound follows by two integrations by parts in the cosine integral. $G'(0)=0$, the endpoint derivative of $(1-z)z^j$ at 1 has modulus 1, and the integral of its absolute second derivative is at most $2j$ by the triangle inequality. With $(|x|+\Delta)^2\le(1+\delta)x^2+(1+1/\delta)\Delta^2$, (W1) gives
$$
 r_*\le ((1+\delta)U_2+(1+1/\delta)\Delta^2 U_0)/(B_0 s^2)<0.049 .
$$

Set $C=1/(s\sqrt{1+s^2})$, $r=(\sqrt{1+s^2}-s)^2$. For a real function $F$ on $[0,1]$ put
$$
 M_\pm(F)=2C\int_0^1[F(z)^2\pm r F(z)F(1-z)]\,dz .
$$
Then
$$
 \pi\int \frac{g^2}{\sin^2 x+s^2}=M_+(G),\qquad
 \pi\int \frac{x^2g^2}{\sin^2 x+s^2}=\tfrac14 M_-(G').
$$
To verify, sum the two geometric series to obtain $(\sin^2 x+s^2)^{-1}=C\sum_{j\in\mathbb Z}r^{|j|}e^{2ijx}$. Apply Plancherel. Only $j=0,\pm1$ overlap on the transform support in measure, giving exactly the shifted cross product. The weak derivative $G'$ is odd and has no boundary delta because $G$ vanishes at $\pm1$. The transform of $xg$ has the additional modulus factor $1/2$. Thus
$$
 \int g^2/p\le
 \{(1+\delta)M_-(G')/4+(1+1/\delta)\Delta^2 M_+(G)\}/B_0 .
$$

## 3. Arithmetic and reproduction

Run `python3 -B submission/camera_witness.py`. All inequalities in [camera_witness.py](camera_witness.py) use fractions and integer square roots. Keep terms through degree 16 before the triangular factor. With $e=\|H\|_{\rm TV}(2\Delta)^{17}/17!$ (total absolute mass) and $q=2\Delta/18$, the sums of $|d_j|,j|d_j|$ omitted are at most $E_0=e/(1-q)$ and $E_1=e[17/(1-q)+q/(1-q)^2]$ by geometric summation. Add the corresponding bounds to $U_0,U_2$. The norm $\sqrt{M_\pm}$ of a function of supremum at most $M$ is at most $\sqrt{4C}M$. Apply this with $E_0$ and $E_0+E_1$ to control the two norm errors. Polynomial integrals, including the reflected products, are exact. Upper and lower enclosures of the square root defining $r,C$ have width $10^{-36}$. The code uses the upper cross-term product for either sign. Finally it checks strictly that at the displayed integer itself the Bayes bound exceeds $0.01$. The lower bound is rounded down, so it also applies to non-integer Poisson means. Decimal printing of auxiliary quantities is informational.
