# XLII. Controlling both trace defects and the ground energy

**Proved.** At all spins, using \(B=(2S+1)^2,\ b=2S\) and absolute positive constants \(c,C\), we have
\[
 \begin{split}
 p(n,T)&\le C(1+\log(nB(1+T)))^2
              \min\{n/T,(1+n/T)e^{-c T/n}\}+C n^{-9},\\
 q(n,T)&\le C(1+\log(nB(1+T)))^2
              \min\{BT/n,(1+BT/n)e^{-c n/(1+BT)}\}+C n^{-9}
                                 \qquad (T>0).                \tag{XLII.1}
 \end{split}
\]
For example this proves concentration in either direction once the aspect (adjusted for \(B\) as displayed) is a sufficiently large multiple of the **double logarithm** of the size at a fixed spin. These are bounds on the full traces. In particular if \(e_\infty\) is the limiting ground energy per site, then for all even \(n\ge4\)
\[
    0\ \le\ e_\infty-\frac{E_0(n)}n
       \ \le\ C B\,\frac{(1+\log(nB))^2}{n^2}.                \tag{XLII.2}
\]

## XLII.1 The time estimate

Use XXXIX, keeping just the doubled system with paired ends. At \(t=T/2\), \(V=4\mathbb E Q^2\), where \(Q\) is the integer total magnetization inside the two copies. The field bound there gives \(\Pr(Q=\pm j)\le 2e^{-t j^2/n}\) for \(j\ge1\) by optimizing the field separately for the two tails. In particular \(V\le C e^{-t/n}\) if \(t\ge n\), in addition to \(V\le2n/t\). Repeat the integration in XXXIX.3 with lower cutoff \(u=(10^5 nB(1+T))^{-30}\). This gives the first estimate since \(p(n,T)\le2\log R(T)\) and \(2lu=O(n^{-9})\). We next give the different field estimate needed in space.

## XLII.2 Two spatial cuts

First take \(4\mid n\). In XXVI set
\[
 M=10^5 n B(1+T),\quad J=\lceil M^{12}\rceil,\quad
                \tau=T/J,\quad c_0=b\tau/2.
\]
Write \(P=K^{n/4}\) with \(m=2Jb\) bits. Apply XXXIX.1 (the general contraction) with
\[
             D=P\otimes P,\qquad
             g=\sum_z|z,z^c\rangle,\qquad l=2m .
\]
The requirements of that section hold by XXVI and simultaneous complement symmetry of all its unrotated factors. Positivity at \(h=k=0\) holds because \(P\) is a nonzero real symmetric matrix, and persists by entrywise nonnegativity. Let \(Q\) be the sum of the two interior occupation numbers minus \(m\). Then \(V=4\mathbb E Q^2\).

Here are the generating function and its estimate, uniform for \(h,k\ge0\) and real \(|\theta|\le n/4\). On one copy put \(N=\text{occupation}-m/2\), a diagonal matrix, and write \(A_m(h)=(e^{h X})^{\otimes m}\) with the bit flip \(X\) of XXXIX. Then
\[
 \begin{split}
 Z_\theta&=\operatorname{tr}\big(
    A_m(2h)P e^{\theta N} A_m(2k)P e^{-\theta N}\big),\\
 \mathbb E e^{\theta Q}&=Z_\theta/Z_0
                    \le \exp(5000 BT \theta^2/n).              \tag{XLII.3}
 \end{split}
\]
Indeed in the doubled contraction complementing all bits in the second copy negates \(N\) there. This leaves the other factors unchanged and makes the paired ends equal-bit contractions. Take the transpose of the second string to close it with the first, use \(PN=NP\) and combine the commuting end matrices. This proves the expression.

To prove the bound, unturn the network as in XXVI. In a product of \(K=E^T F F^T E\), two of the even spatial bonds have \(E E^T\) replaced by \(E A_m(2h)E^T\) and \(E A_m(2k) E^T\). They are separated by \(n/2\) bonds. Each of the two open stretches of \(n/4\) two-site transfers has \(n/4\) complete odd bonds. The weight \(e^{\pm\theta N}\) may be split equally among those odd bonds on that stretch by occupation conservation. Thus the odd gates in the temporal representation are those of XXVI.1 with imaginary rotation angles \(\pm 4i\theta/n\), one sign per stretch by (XXVI.3). All other gates except the two modified even bonds are unchanged. This statement also follows by simply multiplying each odd realigned gate by the exponential of its column occupation minus the centre, with the indicated coefficient.

We give the local check at the modified gates, since a norm estimate using a seam operator of size exponential in \(J\) would not suffice. Work in the Marshall basis. For a single paired strand use
\[
 D_0=\psi\psi^T,\quad R=D_0+c_0 1,\quad
             R_h=R^{1/2}
       \frac{e^{2h X}\otimes e^{2h X}}{\cosh(4h)}R^{1/2}.
\]
By the definition of \(E\) the gate is realigned from this \(R_h\) instead of \(R\), taking products on strands and compressing onto the symmetric spaces as in XXVI. We have divided out the same positive scalar at \(\theta\) and 0. This includes the whole \(h\)-dependent normalization, and we do the same at \(k\). At \(c_0=0\) one has \(R_h=D_0\), by \(D_0^2=2D_0\) and \(\langle\psi,e^{2hX}\otimes e^{2hX}\psi\rangle=2\cosh(4h)\). The middle factor has norm at most 2. The difference of the square roots at \(c_0\) and 0 has norm \(\le\sqrt{c_0}\), by the two eigenspaces. Thus \(\|R_h-D_0\|\le 2(\sqrt{2+c_0}+\sqrt2)\sqrt{c_0}\). Realignment back to time takes \(D_0\) to identity. It preserves the Hilbert–Schmidt norm, which here is at most twice the operator norm. The resulting single-pair gate differs from identity by at most \(12\sqrt{c_0}\) with the displayed parameters (use \(c_0<1/10\)). It is symmetric. In \((a',1-d'),(1-b',e')\) notation of XXVI, transposition in time acts on both row and column pairs by swapping the two entries and complementing them both. This simultaneous symmetry holds in \(R_h\).

## XLII.3 Bounding the real tilt after turning back

The entire time period now uses the same two layers at each of the \(J\) steps. Ignore the common scalar. Write \(U\) for the modified even layer and \(W(z)\) for the odd layer with \(z=4\theta/n\), so \(W(z)^T=W(-z)\). Set \(\epsilon=nB\tau\). We have
\[
 \begin{split}
   &\|U-1\|,\ \|W(0)-1\|\le 1/10,\qquad U=U^*>0,\\
   &\|W(z)-W(0)\|\le 4\epsilon |z|,\qquad
   \|[W(z)+W(-z)]/2-W(0)\|\le4\epsilon z^2 .
 \end{split}
\]
Indeed the total of the bounds \(12\sqrt{c_0}\) on the at most \(nb\) constituent deviations in either unrotated layer is \(<1/100\), by the choice of \(J\). Product deviations are bounded by the exponential of their summed norms minus one, and compression does not increase the bound. In the odd layer a factor at zero is \(1+c_0D_0\). The change of each factor is in the two off-diagonal moves by \(c_0(e^{\pm z}-1)\), of norm \(\le2c_0|z|\), and the symmetric change has norm \(\le c_0 z^2\). Expand in the changes. With \(r=nb/2\) factors the summed norm of terms of order at least two is bounded by \((2rc_0)^2 z^2 e^{4rc_0}\), and the linear bound is the sum of factor changes times \(e^{2rc_0}\). Use \(rc_0\le\epsilon/4\).

Put \(L(z)=U^{1/2}W(z)U^{1/2}\) and \(L_0=L(0)\ge1/2\). In an orthonormal triangularizing basis of \(L(z)\), write \(l_i\) for the diagonal of \(L_0\). Then each eigenvalue on the diagonal has real part within \(8\epsilon z^2\) of \(l_i\) and imaginary part of modulus at most \(8\epsilon |z|\) by the two estimates. Its modulus is at most \(l_i(1+100\epsilon z^2)\) by squaring, using \(\epsilon<1/100\). Thus
\[
       |\operatorname{tr} L(z)^J|
             \le e^{100J\epsilon z^2}\sum_i l_i^J
             \le e^{100J\epsilon z^2}\operatorname{tr}L_0^J ,
\]
where the last step is convexity on the positive spectrum. These are the two traces in (XLII.3) after the common scalar cancellation, proving even the exponent \(1600 BT\theta^2/n\).

It follows that \(V\le40000 BT/n\) by differentiation twice at zero, using symmetry. Also take \(\theta=n/(10^4(1+BT))\). For \(j\ge1\) the sum of the probabilities at \(\pm j\) is bounded by \(2 e^{-\theta j/2}\). If \(\theta\ge2\), summing with \(4j^2\) gives \(V\le C e^{-\theta/2}\). For \(\theta<2\) use the first estimate, giving \(V\le C(1+BT/n)e^{-\theta/2}\) as well.

## XLII.4 Integration and the energy

In XXXIX.3 use lower cutoff \(M^{-30}\), so \(2lu\le 8Jb M^{-30}=O(n^{-9})\). The mixed log ratio in the limit \(H\to\infty\) is now, with \(a_1\) the all-ones word vector,
\[
   \log\frac{(a_1^T P a_1)^2\operatorname{tr} P^2}
                         {(a_1^T P^2 a_1)^2}
       \ \ge\ \log\frac{\operatorname{tr} P^2}{\|P\|^2}
       \ \ge\ \tfrac12\left[2\log\operatorname{tr}P^2
                                      -\log\operatorname{tr}P^4\right] .
\]
Here \(0\le P^2\le\|P\|P\) as quadratic forms. The bracket is \(q^J(n,T)\) of the checkerboard. Thus XXXIX.1–3 with the estimate for \(V\) just proved gives the second line of (XLII.1) at the checkerboard level. In referring to XXXIX only the general contraction and its integration are used in space, with XLII.2–3 supplying the variance.

At both \(n,2n\) the error in the log trace on returning to exact time is at most \(2\cdot10^6(nB)^2 T\tau\) up to an absolute constant. Indeed the degree-one estimate from the common-variable logarithm in XXVII.1 gives \(2T(2000nB)^2\tau\), which is \(O(n^{-9})\) here. This proves (XLII.1) if \(4\mid n\). Otherwise apply \(q(n,T)\le 2q(n-2,T)\) from XX.1, changing absolute constants.

The spatial even power representation gives \(F(n,T)/n\) nonincreasing on even \(n\), and hence \(E_0(n)/n\) nondecreasing by \(T\to\infty\). The limit is finite by the bond norm bound. At \(T=n/(b+1)\),
\[
 \begin{split}
 0\le T(E_0(2n)-2E_0(n))
    &=q(n,T)-2\log R_n(T)+\log R_{2n}(T)\\
    &\le q(n,T)+p(2n,T)\\
    &\le C (b+1)(1+\log(nB))^2 .
 \end{split}
\]
Divide by \(2nT\) and telescope over successive doublings of \(n\). This proves (XLII.2).

**Numerical.** `diagnostics/gluing_checks.py` verifies the paired ratio, the temporal realignment including both field signs at two different cuts, the normalized seam norms and the small parameter bounds. The nonconstant signs at eight sites are important for testing the turn. The first implementation placed one of the two groups of signs one odd bond too early by using a cyclic shift instead of its inverse. The submitted test uses the corrected order.

