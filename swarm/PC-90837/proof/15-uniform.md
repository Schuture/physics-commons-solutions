# XV. A common quantitative bound for all even circumferences

**Proved.** Under the same choices as XI–XII there are \(c>0\) and \(S_0<\infty\) such that
\[
       \inf_{n\ \mathrm{even},\ n\ge4}\gamma_n(S)
                 \ \ge\ c S^2 e^{-\pi S}
        \qquad (S\in\mathbb Z,\ S\ge S_0).                    \tag{XV.1}
\]
We keep the fixed \(H,L,M,m\) of XI and XII. Constants below may depend on all of them. The only variables in this proof are the spin, circumference and the scales and parameters selected from them. Recall \(L^N\asymp e^{\pi S}/S\) by XII.3. It suffices to prove a lower bound \(c S L^{-N}\).

For \(n\ge mL^N\) use (XII.5) in its form for every such length. For \(n\le L^N/S\) use (XIII.1). We treat the intermediate interval, taking the parameters \(N,s,z,\tau\) already found in XI. First find a coarse scale at which to **bound the total excited weight** with a possibly large loss. Later we go back to a finer scale for a much more accurate estimate on a twisted trace, paying for that loss. The calculation does not require that \(n\) be divisible by a power of \(L\).

Choose the smallest nonnegative \(j\) for which
\[
        a=n/L^{N-j}\ge H_j^2.
\]
For all sufficiently large \(S\), such \(j\) exists and is \(O(1+\log S)\), since \(a>L^j/S\) and \(H_j=H+j\gamma\). For instance \(j=\lceil 2\log_L S\rceil\) works eventually and is less than \(N\). Minimality gives \(a\le L H_j^2\) if \(j>0\) and \(a\le m\) otherwise. Thus \(H_j^2\le a\le C_H H_j^2\). In particular these sizes exceed the period requirements \(C_L R_j\) for \(H\) sufficiently large. Define
\[
       r=\lfloor 7a/10\rfloor L^{N-j},\qquad
       t_0=\lceil a\rceil L^{N-j} M\tau/S .
\]
Then \(r\) is even, \(r<n<2r\), and both differences \(n-r,2r-n\) are at least a fixed positive fraction of \(n\).

At this coarser scale we have
\[
                D(r,t_0)\le P_j=C_H H_j^8,\qquad P_j\ge1 .      \tag{XV.2}
\]
Indeed compare the terminal integrals on the rectangle \(\lfloor 7a/10\rfloor,\lceil a\rceil\) and on its double after \(N-j\) steps. They have volumes \(V\le C_H H_j^4\). For either rectangle, in modulus the ordinary integrands with scalar removed are bounded by \(e^{C_L(1+H_j)V}\) by (IV.2)–(IV.9). The positive integral is at least \(e^{-C_L V(1+\log H_j)}\) on using the cap in D.1, which does not need tile divisibility. By (XIV.5) the quantum exponent and covering differences have the indicated per-site bounds. Telescoping the covering products as in XI.4 and using \(|e^x-1|\le |x|e^{|x|}\) bounds the absolute difference of the integrals by
\[
                  e^{C_L(1+H_j)V}C_L V(1+H_j)^C \rho^{N-j}
\]
after increasing constants. This is negligible even relative to the stated lower bound, uniformly in this range of \(j\). Indeed \(H_j=O_H(1+\log S)\) and \(N\asymp S\). The log moduli of the terminal integrals are thus bounded in absolute value by \(C_L(1+H_j)V\). The removed constants cancel in the doubling expression as in (XI.10), giving (XV.2). Increase its fixed coefficient if necessary.

Choose a large fixed \(C_*\) and take
\[
       k=\lceil C_*(1+P_j)^2\rceil,\qquad d=j+k,\qquad t=k^3 t_0 .
\]
Then \(N-d\ge4k\) uniformly for sufficiently large \(S\), since \(k\) grows at most as a fixed power of \(1+\log S\). Let \(B_T\) be the dyadic tile side of XIV.2 at \(H_d\). We have \(H_d\le C_L k\) and \(2B_T\le C_L(1+\log k)^C\), so \(2B_T\) divides \(L^k\) for large \(k\). Let \(u\) be the smallest multiple of \(2B_T L^{N-d}\) at least \(n\). Then
\[
         0\le (u-n)/n \le 2B_T/(aL^k).
\]
In particular \(u\le 2r\), and the second error term on the right of (XIII.2) is at most \(C B_T k^3 P_j L^{-k}\). We choose \(C_*\) so this is \(\le e^{-10P_j}\).

Use at layer \(d\) the two periods
\[
          l=u/L^{N-d},\qquad w=k^3 \lceil a\rceil L^k .
\]
They are multiples of \(2B_T\), satisfy all the lower bounds of XIV, and \(l\asymp aL^k,\ w\asymp a k^3 L^k\). Their volume is \(\le C_H k^C L^{2k}\). The quantum preimage is exactly the trace at \(u,t\), with or without the half-turn. Apply (XIV.3) twice with the long ordinary run as base and (XIV.5)–(XIV.6) for the two descriptions being compared to it. The normalized ratios for the quantum chain and the matched **short** ordinary chain differ by at most
\[
       C_H k^C L^{2k}
               \left(\rho^{N-d}+L^{-4(2-\upsilon)k}\right).     \tag{XV.3}
\]
The first term is \(\le e^{-c S}\) for sufficiently large \(S\) since \(k\) is only polylogarithmic in \(S\). The second is \(\le C_H e^{-c_L k}\) since \(\upsilon<1\). These also verify the smallness premise of (XIV.3).

The short ordinary run is exactly the classical integral at width \(lL^{4k}\), height \(wL^{4k}\), bare coupling at most \(C_L k\). Apply (XIII.3). Its \(B\) is at most \(C_L k a L^{5k}\), and \((wL^{4k}-2)/B\ge c_L k^2\). Thus the difference of its ratio from one is bounded by \(C_H \exp(C_L k-c_L k^2)\), absorbing powers of \(k\) since \(a\le C_H k^C\). Increase \(C_*\) first, then the onset spin, so this bound together with (XV.3) is \(\le e^{-10P_j}\). All the smallness requirements on \(k\) use only fixed constants and \(P_j\), and increasing \(C_*\) preserves \(k=O_H((1+\log S)^{16})\).

It follows that the right side of (XIII.2) is at most \(5e^{-10P_j}\). The lower bound there implies \(t\gamma_n\ge1\). Finally
\[
       \frac1t=\frac{S}{M\tau L^N}
                  \frac{L^j}{\lceil a\rceil k^3}
                 \ \ge\ c_H S L^{-N}.
\]
Indeed \(M\tau\to1/2\), and the last ratio is bounded below uniformly in \(j\ge0\) since its denominator is bounded by a fixed polynomial in \(H+j\gamma\) while the numerator grows exponentially. This proves (XV.1). The classical row estimate in XIII.3 was used only **after** the depth reduction in XIV.3. Using it directly at the original bare precision would leave a large factor depending on the spin.
