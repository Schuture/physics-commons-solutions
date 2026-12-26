# L. Linear trace bound and explicit single-observable criteria

**Proved.** Here is a shorter, stronger replacement for XXV. Under exactly its hypotheses,
\[
     t_j-\lambda_j\le m\sqrt{t_{j-1}t_{j+1}}.                 \tag{L.1}
\]
Together with XLVII and XLIX this gives an explicit variant of the one-distance criterion. At either spin parity take any even \(n\) satisfying
\[
        n\ge 10^{12},\qquad b+1=2S+1\le n^{1/10}.
\]
With the notation of XLIX, each of
\[
   Y_n<n^{-11},\qquad C_n<n^{-17},\qquad
                   \gamma_n\ge 10^5 (2S+1)^2(\log n)/n        \tag{L.2}
\]
is sufficient by itself for
\[
           \inf_{l\ge n,\ l\ \mathrm{even}}\gamma_l
                         \ge (\log 2)/(100n\log n).            \tag{L.3}
\]
There is no asymptotic premise on the chain in these implications.

## L.1 Two eigenvalues suffice

Denote the second eigenvalue of the \(j\)-slice of \(D\) by \(\nu_j\), using zero if needed. Then
\[
                   \nu_j\le\sqrt{\lambda_{j-1}\lambda_{j+1}} .
\]
Use positive tilting by pair averages as in XXV.1 and pass to the limit to assume strict entrywise positivity on a nonzero slice. If \(\nu_j>0\), apply the principal-minor estimate of XIII.1 to \(D^p\), along one exchange where the first and second eigenvectors have different ratios. Its symbol is stable by composition. The lower bound is \(\eta(\lambda_j\nu_j)^p\) with \(\eta>0\) independent of positive integer \(p\), and the upper bound is \(2(\lambda_{j-1}\lambda_{j+1})^{p/2}\lambda_j^p\). Taking roots gives the inequality.

Now fix the first bit to 0 and to 1 on both sides. The sum of the two resulting norms in this slice is at most \(\lambda_j+\nu_j\), since their expectations are taken on two orthogonal vectors, by the same eigenbasis argument as XXIV. Empty blocks have norm zero. The sum of the two norms is at least \(\lambda_j\) by positive semidefiniteness, or by writing \(D_j=W^T W\) and applying the triangle inequality to the two terms of \(W W^T\). Thus the increase in the sum of norms upon splitting off one bit is at most \(\sqrt{t_{j-1}t_{j+1}}\). Apply this to every prefix, using coefficient extraction to retain stability. At each depth the total of these geometric means is at most the original geometric mean by Cauchy–Schwarz, since the traces for each of the two neighboring occupations add up to their original values. At the last depth the sum of norms is \(t_j\). This proves (L.1), also proving (XXV.1) by the trivial trace bound if \(t_{j-1}+t_{j+1}>t_j\).

## L.2 An explicit winding alternative

Set \(B=(b+1)^2,\ t=100 n\log n,\ T=2t,\ J=n^8\). We have \(T\le n^{1.4},\ B\le n^{.2}\). By (XXVIII.5) and (XIII.1), \(R_n(t)-1\le n^{-100},\ R_n(T)-1\le n^{-300}\), using \(50n\log n\) to give \(R_n\le2\) there and the gap for the remaining interval. Suppose \(D(n,t)>1/200\). Then \(q(n,T)>1/400\).

We record the explicit constants needed from XLVII. For any Fourier subset \(I\), on either \(N=n,2n\),
\[
              |Z^J_I-Z_I|\le 10^{-6} Z_I+e^{-n^2} Z .
\]
In (XLVII.3) truncate at \(h=n^3\). The upper coefficient ratio through the truncation is at most \(\exp(n^{.45-2})\) since \(C_b\le n^{.45}\), and the lower ratio is at least \(1-n^{-2}\). For the tails, \(\|P_e\|\le B/2\), so after the dimension factor \((b+1)^N\) the bound per degree, before removing the common scalar, can use
\[
        [\,3n^{2.6}(n^{-3}+n^{.45-8})\,]^h\le 64^{-h}.
\]
Indeed \(eNT\|P_e\|\le 3n^{2.6}\) and the continuous trace with the scalar stripped is at least one. Summing both tails proves the claim.

Consequently \(q^J(n,T)>1/500\). Now (L.1) on the central slice of \(K^{n/2}\), with \(m=2bJ\le 2n^{8.1}\), gives
\[
       1-e^{-1/1000}
         \le 1-\frac{\|K^{n/2}\|}{\operatorname{tr}K^{n/2}}
         \le (1+m)\Pr_J(w=1)+\Pr_J(|w|\ge2)+\Pr_J(w=-1)
         \le 2m\Pr_J(w=1).
\]
In the last inequality at most \(m\) noncentral charges each have mass at most the mass at 1. In particular \(\Pr_J(w=1)\ge n^{-8.5}\) by \((1-e^{-1/1000})n^{.4}>4\). The relative estimate then gives \(\mathbb E w^2\ge n^{-8.5}\) in the exact law. The error in \(Y_n\) from the thermal formula of XLIX.2 is at most \(10 B^2(T+n)n^{-300}\), by the derivative norms \(\le B\), summation of the two ordered ground pairs and the excited pairs there. Hence \(Y_n\ge n^{-10}\).

In (XLVII.5) the ratio cost can be taken as \(4nB\le n^{1.3}\) since
\(U_j\le 2(P_e U_{j+1}+U_{j+1}P_e)\)
entrywise by the moves there, with each nonzero squared ladder entry at least 1. The two-current estimate of XLIX.3 integrated only up to \(t\) gives
\[
   |Y_n|\le 32 B\,t\,n^{2.6} C_n + n B^2 e^{-2t/n}
                         \le n^5 C_n+n^{-190}.
\]
Here at most eight pairs of ladder entries contribute, each with coefficient at most \(S^2\) before the factor 2 in the current integral and the factor 2 in the reflection bound. This proves the first two tests in (L.2) by contradiction.

## L.3 The spacing alone

To use the third test it suffices to bound \(Y_n\) at zero flux. Put \(\delta=\gamma_n\). Use the sine filter in XXVII.2 directly with the true Hamiltonian, the two single-bond currents, and \(g=\delta,\ t_*=n/(200B)\). For clarity the commutator bound (XXVII.6) now reads
\[
        \|[J_0,\alpha_u(J_{n/2})]\|
                  \le 2 B^2 \exp(24 B |u|-n/3).
\]
Indeed each bond meets at most four interaction bonds including itself and the chain must cover distance \(n/2-1\) with intervals of diameter one. Thus the coefficient per step including the exponential weight can use \(2\cdot4e B\). The same integral as in XXVII.2 gives
\[
             |Y_n|\le 2 B^2(t_*e^{-n/6}
                          +3\delta^{-1}e^{-\delta t_*/2}).
\]
Under the third test \(\delta t_*/2\ge250\log n\), so this is \(< n^{-11}\). All three tests imply \(D(n,t)\le1/200\), proving (L.3) by (XII.4).

**Numerical.** `diagnostics/pinching.py` tests all prefix splits on tilted signed heats and the scalar margins. The filter and current tests are in `local_flux_checks.py` and `current_rate.py`.

