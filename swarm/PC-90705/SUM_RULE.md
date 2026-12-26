**Summary — proved.** We evaluate the coefficient of the entropy directly from a local commutator sum rule. This is an additional derivation. Given the lattice low-energy identification and the estimates used for (L17), it dispenses with the entropy calculation by chiral fermions in §§7–9. It identifies $a_*=-v^2/3$ without a continuum entropy formula. The main proof of the two limits in §9 is independent of this supplement.

# A lattice calculation of the coefficient

## M.1. A local moment — proved

We use the notation of [NOTES.md](NOTES.md), [BETHE.md](BETHE.md), [STRESS.md](STRESS.md) and [DILATION.md](DILATION.md). Work on sufficiently large even rings and put
\[
 d_N(q)=i\omega_N([j_0,h_q]),\qquad D_j(N)=\sum_q(q+1/2)^j d_N(q).
\]
Here use representatives $-2,-1,0,1$ on the support of $d_N$, since outside this set the two observables are disjoint. By (H1) and the commutators checked below (H5), using $b,c,w_b$ there for the vacuum,
\[
 (d_N(-2),d_N(-1),d_N(0),d_N(1))
              =\tfrac18(-c,-2(b-w_b),2(b-w_b),c).
\]
Consequently, with $C_N=2b-w_b+c$,
\[
              D_1(N)=C_N/4+\omega_N(t_0).                        \tag{M1}
\]
In this section $t_0$ with a site subscript denotes the flux at zero, and $2/v^2$ is written explicitly for the evolution time in Appendix L.

We need the precise correction
\[
            D_1(N)=-\frac{\pi^4}{24N^2}+O(N^{-2}\log^{-2}N).        \tag{M2}
\]
For this, (H4) with all displacements equal gives
\[
       C_N=\frac1{2N}(\log\Lambda_0)'''(0)
                    =-1-\frac\pi N\sum_j s''(u_j),
\]
where $\Lambda_0(u)$ is the homogeneous ground row eigenvalue in §2.1 and $s=C_{1/2}$ in E.4. For the last equality use the rational polynomial equation of E.3 at $x=1-2u$. Up to terms of order at least $u^3$, the logarithmic derivative is
$-N/(1-u)+2\pi\sum_j s(u_j-iu)$, since the other vacuum term is of order $u^N$ in the row eigenvalue. Here $i$ multiplying $u$ denotes the imaginary unit. From (E8) and $s-R*s=\rho$ we get
\[
 C_N=-1-\pi\int s''\rho-\frac\pi N\int \rho''' e,\qquad
 e_N=e_\infty-\frac\pi N\int\rho' e ,
\]
where $e$ is the counting error and $e_N$ the energy per bond. By Fourier transformation as at the end of H.5, $-1-\pi\int s''\rho=-1+3\zeta(3)/2=-4t_\infty$. The test $\rho'''-\pi^2\rho'$ and its first two derivatives are $O(\rho^3)$, by the hyperbolic secant formula, and the test vanishes at zero. By (E10) and oddness of $e$,
\[
                 C_N+4t_\infty=\pi^2(e_N-e_\infty)+O(N^{-3}).
\]
Use (H3) in (M1) and (E1) for $k=0$. This gives
$D_1(N)=2v^2(e_N-e_\infty)+O(N^{-2}\log^{-2}N)$ and proves (M2).

By (66) all four entries of $d_N$ have limits, giving in particular $D_3(\infty)$. The boundary moment of K.1 satisfies
\[
                        b_*=-\tfrac23 D_3(\infty).               \tag{M3}
\]
Indeed use the raw $j$ as allowed there, with the right cut at bond zero. Only $i=0,1$ cross it. Formula (J13) at fixed radius gives in the limit
\[
   b_*=\lim_N 4\sum_{i=0,1}(i-1/2)\sum_{k\ge1}k\,d_N(k-i)
       =\lim_N 2(d_N(0)+d_N(1)).
\]
The sum means the finite one on the indicated four representatives. The last finite-size expression is $13D_1(N)/6-2D_3(N)/3$ by the displayed four entries. Now use (M2).

## M.2. Spectral sum at one wavelength — proved

Take $p=2\pi/N,\ \sigma=2\sin(p/2)$ and put $H(p)=\sum_q e^{ipq} h_q$ with site numbering modulo $N$. Denote by $P_\epsilon$ projection onto excitation energy $\epsilon$ in physical units and define
\[
 u_N(\epsilon)=\frac{2\epsilon}{N\sigma^4}
                         \|P_\epsilon H(p)\Omega_N\|^2,\qquad
 U_N^{\rm sum}=\sum_{\epsilon>0}u_N(\epsilon).
\]
This notation is separate from the normalized row $U_N$. The commutator identity
\[
 U_N^{\rm sum}
    =\frac{1}{\sigma^4}\sum_q d_N(q)(\cos(pq)-\cos(p(q+1)))
    =\frac{D_1(N)}{\sigma^2}-\tfrac16 D_3(N)+o(1)                 \tag{M4}
\]
holds. In fact the derivative at zero time of
$i\omega_N([h_0(\tau),h_q])$ is $d_N(q)-d_N(q-1)$ by (H2). Its cosine transform is $\frac2N\sum_\epsilon\epsilon\|P_\epsilon H(p)\Omega_N\|^2$ by stationarity, translation and reflection. For the expansion use $\cos(pq)-\cos(p(q+1))=\sigma\sin(p(q+1/2))$, the fixed support and (M2). In particular $U_N^{\rm sum}$ is bounded.

For any fixed $R$,
\[
            \sum_{0<N\epsilon/v\le R} u_N(\epsilon)
                                  =O_R(\log^{-4}N).               \tag{M5}
\]
Indeed $h_q''=t_{q-1}-2t_q+t_{q+1}$ gives
\[
  P_\epsilon X(p)\Omega_N
       =(\epsilon^2/\sigma^2-v^2) P_\epsilon H(p)\Omega_N ,
\]
where the same Fourier convention defines $X(p)$. As in (K7), all singlet vectors with this momentum are separated in scaled energy from $2\pi$. Thus the absolute value of the scalar factor is bounded below by a positive constant for large $N$ on the vectors in question. On the window the left vector, summed over its orthogonal energy components, has norm $O_R(N^{-1}\log^{-2}N)$ by (K4). The centering average only adds a factor $\cos^4(p/2)$ to $X(p)$, bounded away from zero. This proves (M5).

## M.3. Identifying the time integral — proved

Recall $M_N(\tau),m_\infty(r),M_*$ of K.3–K.5. We show
\[
                          M_*=\lim_N U_N^{\rm sum}.              \tag{M6}
\]
Introduce the periodic substitute for the second moment
\[
           M_N^p(\tau)=-\frac{1}{\sigma^2}
                 \sum_q \cos(pq)\,i\omega_N([\widetilde X_0(\tau),h_q]).
\]
For each bounded time interval $M_N^p-M_N\to0$ uniformly. Indeed the zero moment vanishes in both definitions, so the new weight can be written $(1-\cos(pq))/\sigma^2$. It converges at fixed $q$ to $q^2/2$, is bounded by $C d(q,0)^2$, and the commutator has exponentially small spatial tails there by (14). This gives the same fixed-scale limits $m_\infty(r)$ after integration against the kernels with frequency zero in K.3.

These integrals for $M_N^p$ have a summable bound on powers of two $1\le r\le c_2N$, including $r$ near the upper cutoff. In fact
\[
 (M_N^p)''(\tau)=
     \frac1{\cos^4(p/2)}
      \sum_q\cos(pq)\,i\omega_N([\widetilde X_0(\tau),\widetilde t_q]).
\]
This follows by stationarity, (H2) and the discrete second difference of the cosine. The same two integrations by parts against $p_r$ as in K.5 give $C L_0(r)^{-2}$ for the integral against $k_{0,r}$. The flux contributes the bound of (I1) without the inverse square logarithm and $\widetilde X$ contributes (K4). The scalar $t_\infty$ can first be subtracted. Spatial truncation and the energy bin summation are exactly as in (K11), with the cosine bounded by one. The single initial term is bounded by the fixed-time estimate above.

Take $r_N'$ to be a power of two comparable to $c_2N$ from below. Sum the initial integral and the differences at $1,2,\ldots,r_N'/2$ in the doubling sequence. By the summable bound the result tends to $M_*$. On the other hand, using the spectral identity above (M5), reflection and translation give
\[
 M_N^p(\tau)=-\cos^4(p/2)
        \sum_{\epsilon>0} u_N(\epsilon)
        (1-v^2\sigma^2/\epsilon^2)\epsilon\sin(\epsilon\tau).
\]
For example the commutator before division by $-\sigma^2$ gives $2\sin(\epsilon\tau)/N$ times the real spectral pairing between $\widetilde X(p)\Omega_N$ and $H(p)\Omega_N$. The relation of these vectors follows from (H2) and is real on each component. The sum of the kernels used above has derivative $r_N'^{-1}w(\tau/r_N')-\delta_0$ since the frequency in this calculation is zero. Thus the integrated expression is
\[
 \cos^4(p/2)\sum_{\epsilon>0}u_N(\epsilon)
       (1-v^2\sigma^2/\epsilon^2)\big(1-\phi(r_N'\epsilon)\big)
\]
with $\phi$ of K.2. The factors are uniformly bounded by the scaled gap, and for $N\epsilon/v>R$ the last two factors differ from one by at most $C/R^2$ for large $R$ by rapid Fourier decay. Use (M4)–(M5), then send $R$ to infinity. This proves (M6).

Now (M2)–(M4),(M6) and K.5 yield
\[
 a_*=8M_*-2b_*=8\lim_N \frac{D_1(N)}{4\sin^2(\pi/N)}
                         =-\frac{\pi^2}{12}=-\frac{v^2}{3}.
\]
Consequently $c_*=-a_*/v^2=1/3$ in (L17). This identifies the coefficient by a finite-volume energy correction and a spectral sum, independently of using §9 at the end of L.7. Even without (68), combining the infinite-chain result thus obtained with the power bound (67) gives the uniform bounded remainder in milestone 2(a), since the chord and $n$ differ by a factor in $[2/\pi,1]$.

**Numerical.** `tests/sum_rule.py` and `output/sum_rule.txt` check the commutator signs, the local boundary moment, both forms of the homogeneous charge, the spectral identity and the scale of the corrections. The first draft of the boundary calculation missed the $i=0$ contribution $-2d_N(1)$. The test exposed this at $N=6$. Formula (M3) includes both crossing sites.

