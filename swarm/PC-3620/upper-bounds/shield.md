# A direction with only very short resonant transfers

**Proved.** Suppose in one direction the only Fourier transfers that can reach the free shell are slow, in the quantitative sense below. Then in either scalar dimension and for Maxwell one gets a square bound up to a fixed power of a logarithm. This allows modes at all the critical slow scales and arbitrary backscattering elsewhere. The main point is to treat a whole column of changes in transverse momentum over a tree of time intervals. A product estimate for such columns controls the exceptional dimension even at very small leakage thresholds.

## 1. Statement and parameters [proved]

In the units of (1) of [NOTES.md](NOTES.md) use \(e\) as there, \(n=d-1\) and
\[
 \ell=\log_2(2/e),\qquad
 \mathcal A=2^{600}\ell^{20} .
\]
Let \(m\) be a unit vector and \(0<H\le1/4\). Suppose
\[
 V_q=0\qquad\text{if}\qquad
     |q|>Q=H/(2^{13}\ell),\qquad
              \big||m+q|-1\big|<H .                               \tag{J1}
\]
Both inequalities are required for the exclusion. Then the relative width of the given gap satisfies
\[
                      w\le 2^{24}\mathcal A e^2/H^{n+1}.          \tag{J2}
\]
For fixed \(H>0\) the loss over the square law is at most logarithmic to power 20. The bound is \(e^{2-o(1)}\) for \(H=e^{o(1)}\). A family supported on \(|q|\le e^\alpha\) and on \(\big||q|-2\big|\le e^\alpha\), with a fixed open neighborhood of \(-2m\) removed, satisfies (J1) for small \(e\), for any fixed \(\alpha>0\). Indeed any limiting length-two transfer reaching the shell must equal \(-2m\), so the remaining compact subset has a positive minimum detuning. The condition differs from merely excluding one ball at backscattering, treated in [the directional test](directional.md).

Use
\[
                 T=H^{n+1}/(\mathcal A e^2).
\]
If \(T\le1/e\), (1) proves (J2). Thus \(e<2^{-600}\) and \(1/e<T\le2^{-112}e^{-2}\). We will use the single-sign estimate (T1) in [the transport proof](transport.md) and the trace conventions of [the main proof](uniform.md). All assertions in §§2–5 are **proved**.

## 2. Slow one-sign evolution

Use \(m\) as the positive axis and write \(\xi=(p,z)\), \(\omega(p)=(p,d(p))\), \(d(p)=\sqrt{1-|p|^2}\). Write \(V=V_s+V_f\) for the parts below and above the cutoff \(Q\) (include equality in \(V_s\)). By (J1) all transfers in \(V_f\) have length at least \(H\). We can use
\[
                       \|V_s\|_\infty,\|V_f\|_\infty\le 64.
\]
For example apply in every coordinate the frequency multiplier \(2(1-|q_i|/(2Q))_+-(1-|q_i|/Q)_+\). It is one through \(Q\), zero from \(2Q\), and each triangle is convolution in one real variable with a positive kernel of mass one. Indeed the triangle is the normalized autocorrelation of an interval, so its inverse transform is a constant times a squared sinc function, normalized by its value at frequency zero. Hence the product costs at most \(3^d\) in sup norm and selects exactly \(V_s\), since \(2\sqrt d Q<H\).

Use the disk \(D\) of radius .81 and random center in (T1). On that disk, without axial restriction, let
\[
 M=G R_+,\qquad G=(2d)^{-1/2},\qquad
 L_f=z-d,\qquad L=L_f-e M^* V_s M .
\]
Here \(M\) is extended by zero, \(R_+\) is the frame in §1 of the main proof, and \(L_f\) is free. Set \(U(s)=\exp(is L_f)\exp(-is L)\), with increments \(U_I=U(v+S)U(v)^*\) on \(I=[v,v+S]\). Use the transverse trace \(\tau\) of (P4), on matrices independent of common axial momentum. Its mass on the disk is at most 8. For transverse subsets \(A,B\) of distance at least \(b\), \(0<b\le1\), write the same letters for their projections. For \(0<S\le T\),
\[
         \mathbb E\|B U_I A\|_2^2\le 2^{516}\ell^{16}e^2 S/b .      \tag{J3}
\]
Indeed take side \(b/2\) in (T1) with normalized medium \(V_s/64\) and coupling \(64e\). Its time range contains \((0,T]\), and its log parameter is no larger than \(\ell\). The block diagonal evolution has zero restriction from \(A\) to \(B\). Increments at \(v\) are free conjugates of the same increment starting at zero. Take the expectation in the auxiliary grid in (T1), which is independent of the two sets used here. Only the disk center need remain random.

## 3. A column of commutators

We now prove a small-leakage estimate on a large subspace. We give the details since a direct singular cutoff in (J3) would lose inverse powers of the desired leakage.

Let
\[
 J=\lceil4\ell\rceil,\quad L_*=\lceil8\ell\rceil,\qquad
                    b=H/(256(J+2)).
\]
Use **all** dyadic subintervals of \([0,T]\) through depth \(L_*\), with root at depth zero. Write \(I=[v_I,t_I]\), \(I_1,I_2\) for the two halves of a non-leaf, \(U(t,s)=U(t)U(s)^*\), so \(U_I=U(t_I,v_I)\). For \(0\le j\le J\) define transverse multipliers on the disk
\[
    E_j=\max(0,\min(1,(|p|-H/64-2jb)/b)).
\]
Then \(E_{j+1}E_j=E_{j+1}\). The supports of \(E_{j+1},1-E_j\) have separation at least \(b>Q\). Also \(E_J=1\) outside \(|p|\le H/32\).

Put
\[
 A_j=\sum_I \|[E_j,U_I]\|_2^2,\qquad
 \mathbb E A_j\le (L_*+1)2^{520}\ell^{16}e^2T/b .                \tag{J4}
\]
Indeed for two points \(p,p'\), the squared difference of the multiplier values is bounded by \(\min(1,|p-p'|^2/b^2)\). This is at most twice the probability that the points are in different cubes of a uniformly translated grid of side \(b\), by using the largest coordinate of the displacement. Sum the resulting squared entries of \(U_I\), as for (J3), using (T1) with that grid. At each depth the durations sum to \(T\). This proves (J4).

Regard the operators
\[
      W_{j,I}=[E_j,U_I]U(v_I)
       =E_j U(t_I)-U_I E_j U(v_I)
\]
as the entries of a **column operator** \(\mathcal W_j\), from the single input space to one copy for each \(I\). In particular \(\|\mathcal W_j\|_2^2=A_j\). The norm without a subscript below denotes operator norm. All estimates use the trace (P4), with the sum over copies on the column side. There are finitely many intervals even when there are many more intervals than spatial cutoffs.

Here is the key identity:
\[
\begin{split}
 W_{j+1,I}={}&[E_{j+1},U_I]E_j U(v_I)\\
    &+\sum_{\substack{K\subseteq I\\K\ {\rm nonleaf}}}
       U(t_I,t_K)[E_{j+1},U_{K_2}] W_{j,K_1}\\
    &+\sum_{\substack{K\subseteq I\\K\ {\rm leaf}}}
       U(t_I,t_K) E_{j+1} W_{j,K}. 
\end{split}                                                       \tag{J5}
\]
In fact the difference of the left side and the first term is \(E_{j+1}W_{j,I}\) by the nesting. We have \(W_{j,K}=U_{K_2} W_{j,K_1}+W_{j,K_2}\). Commuting \(E_{j+1}\) through \(U_{K_2}\) and continuing with both children proves the identity because propagators on successive intervals multiply to the propagator on their union.

For any leaf with length \(s=T2^{-L_*}\), the norm of
\(E_{j+1}W_{j,K}=E_{j+1}U_K(1-E_j)U(v_K)\)
is at most \((64e s)^2\). The constant and linear terms in the interaction expansion are zero on this displacement, since free conjugation preserves transfer supports. Two integrations with the remaining unitary unexpanded give the bound. The leaf sum for row \(I\) therefore has norm at most \((64 e)^2 |I|s\). Since \(\sum_I |I|^2\le2T^2\), the whole last column in (J5) has norm at most
\[
               \sqrt2(64e)^2 T^2 2^{-L_*}\le 2^{-J-3}
\]
using \(T\le e^{-2}\), \(e<2^{-600}\).

## 4. Inputs that remain in the cone

Take \(P_{\rm in}\) to restrict to \(|p|\le H/64\). We will obtain a disk center and a nonzero covariant projection \(P_*\le P_{\rm in}\) independent of the common axial momentum with
\[
  \tau(P_*)>0,\qquad
  \sup_{0\le s\le T}\|{\bf1}_{|p|>H/32}\exp(-isL)P_*\|
                              \le e^2 .                          \tag{J6}
\]
Start by deleting from \(P_{\rm in}\) the right singular space of \(\mathcal W_0 P_{\rm in}\) above one. This costs trace at most \(A_0\) by the square sum. The trace of the column's square is a trace on the input. The projection and all the subsequent deletions are measurable and covariant by spectral calculus on that space.

Suppose a remaining input projection \(P\) has
\(\|\mathcal W_j P\|\le a_j=2^{-j}\).
At every dyadic grid time \(v\) through depth \(L_*\),
\[
                \|E_j U(v)P\|\le\sqrt{L_*+1}\,a_j .
\]
Indeed decompose \([0,v]\) into at most one interval at each depth. Telescope the defining formula for \(W_{j,I}\), using \(E_j P=0\). Each term is transported by a unitary, so Cauchy–Schwarz on the resulting vectors and the **column norm** give the bound.

Compose (J5) with \(P\). The first column on the right has squared \(2\)-norm at most \((L_*+1) a_j^2 A_{j+1}\) by this grid-time estimate. The second column has the same bound. To check this for a given \(I\), its sum is a row of the operators
\(U(t_I,t_K)[E_{j+1},U_{K_2}]\)
times the subcolumn of \(W_{j,K_1}P\). The row's squared \(2\)-norm is the sum of the squares, and the subcolumn's operator norm is at most \(a_j\), since its indices are distinct. Sum the estimate over \(I\). A given \(K\) occurs in at most \(L_*+1\) ancestors including itself. This is the reason for controlling whole columns instead of individual propagators.

Delete the right singular space above \(a_j/4\) for the sum of these first two columns composed with \(P\). The cost is at most \(64(L_*+1)A_{j+1}\). The remaining projection \(P'\le P\) satisfies \(\|\mathcal W_{j+1}P'\|\le a_j/4+2^{-J-3}\le a_{j+1}\). This proves the induction. By (J4), the expected total cost is at most
\[
 (1+64J(L_*+1))(L_*+1)2^{520}\ell^{16} e^2 T/b
        \le 2^{560}\ell^{20} e^2 T/H
        \le 2^{-13} H^n<\tau(P_{\rm in}).
\]
Here \(J+2\le5\ell,\ L_*+1\le9\ell\), and the \(n\)-dimensional ball of radius \(H/64\) has volume at least \(2^{-12}H^n\). Thus some disk center gives a final projection \(P_*\) of positive trace. Use the grid-time bound with \(j=J\). Between those times \(U\) changes in operator norm by at most \(64 e T2^{-L_*}\). Adding this to \(\sqrt{L_*+1}\,2^{-J}\) gives at most \(e^2\), and restoring the diagonal free group preserves all radii. This proves (J6).

Define an operator family from the cylinder to itself by
\[
        A=\int_0^T f(s)\exp(-isL)P_*\,ds,\qquad
              f(s)=\sin(\pi s/T).
\]
With the full trace its norm \(N_0=\|A\|_{\mathcal T,2}\) satisfies
\[
 \begin{split}
 N_0^2&=\pi T\tau(P_*),\\
 \|L A\|_{\mathcal T,2}&=(\pi/T)N_0,\qquad
 \|{\bf1}_{|p|>H/32} A\|_{\mathcal T,2}\le e^2N_0,\qquad
 \|L_f A\|_{\mathcal T,2}\le68e N_0 .
 \end{split}                                                      \tag{J7}
\]
Indeed unfold the diagonal of \(A^* A\), leaving integration over \(p,z\). At fixed \(p\), \(L(p,z)=L(p,0)+zI\) and \(P_*\) does not depend on \(z\). Plancherel in \(z\) gives \(2\pi\int_0^T |f|^2 ds\) times the transverse trace of \(P_*\), by the norms of the columns. With the extra output projection use (J6) in this same calculation. Applying \(L\) replaces \(f\) by \(-i f'\) by integration by parts, valid by scalar spectral calculus since \(f\) vanishes at the endpoints. The last assertion follows by bounded perturbation. No discreteness of the transverse momentum projection was used.

## 5. A physical trial

For Maxwell use \(\Pi(\xi)\) as in (1) and for the scalar problem take \(\Pi=1\). Write \(A_0=z-d(p)\) on the disk, \(C\) for the indicator of
\[
                       |p|\le H/16,\qquad |A_0|\le1/8,
\]
and \(J_0=C\Pi(\xi) M(p)\), zero outside the disk. In this section denote the physical operator of (1) by \(H_{\rm phys}\), and use its free filter \(B_0\) of (3). The vector or scalar multiplier \(M\) has norm at most one, and its least singular value on the disk is at least \(1/\sqrt2\). On \(C\),
\(\|J_0-M\|\le4|A_0|\) pointwise by comparing the directions of \(\xi\) and \(\omega(p)\) as in the main proof. Hence (J7) gives
\[
    \|(J_0-M)A\|_{\mathcal T,2}\le 2^{10}e N_0,\qquad
    \|J_0 A\|_{\mathcal T,2}\ge N_0/2 .                            \tag{J8}
\]
For the first estimate the part where \(C=0\) is bounded using the exterior norm of (J7) and the norm of \(8L_f A\).

Use
\[
 H_{\rm phys} J_0 A=(z+d)J_0 L A+
      e\big((z+d)J_0 M^*-1\big)V_s M A+
      eV_s(M-J_0) A-eV_f J_0 A .                                 \tag{J9}
\]
Indeed the free energy there is \((z+d)(z-d)\) on transverse fields. The first filtered term has norm at most \(3\pi N_0/T\) and the third has norm at most \(2^{16}e^2 N_0\) by (J8).

For the second, on \(C\) the multiplier preceding \(V_s M A\), after filtering and before the factor \(e\), has norm at most \(32 e\). To see this, \(M M^*=G^2\Pi(\omega(p))\) and \((z+d)G^2=1+A_0 G^2\). The transverse filter is at most \(\min(1,2e/|(z+d)A_0|)\), and the longitudinal filter at most \(2e\). Use \(z+d\ge1\) and the above projection comparison. Outside \(C\), the slow transfers have length at most \(Q\), so inputs in \(\{|p|\le H/32\}\) with \(|A_0|\le1/16\) cannot contribute. Indeed the change in \(A_0\) costs at most \(3Q\). For all other inputs use (J7), with bound \((e^2+16\cdot68e)N_0\) before multiplication by \(V_s\). The total filtered second term has norm at most \(2^{17}e^2 N_0\).

For the last term, on the input of \(V_f\) further restrict to \(|A_0|\le H/4\). Then \(|\xi-m|\le H/8+H/4\), so (J1) puts the output at \(\big||\xi'|-1\big|\ge H/2\). The filter there has norm at most \(4e/H\). For input outside this restriction use \(4\|L_f A\|_{\mathcal T,2}/H\). Thus the last filtered term has norm at most \(2^{15}e^2 N_0/H\). The support arguments follow directly from the Fourier entries, including for nonpolynomial \(V\).

By (3), (J8), (J9) and \(e^2/H\le1/T\), we have \(g\le2^{21}/T\) in the notation of (1). This proves (J2).

## 6. Checks and limitations

**Numerical.** The file check_layers.py tests the spatial and time partitions, (J5), the short-time remainder, row times column products, passage to a subspace and the parameter bounds. The file check_crossing.py tests Plancherel with a projection on one side and the Maxwell multipliers. Its other tests are retained from an earlier proof that used iterative square roots of the truncation threshold and incurred a larger loss. See the stored output and the tests of (T1).

**Heuristic / limitation.** A direct use of (J3) at singular threshold \(e^3\) would lose six powers of \(e\). If an individual transfer can jump the angular distance even on the shortest interval, the leaf estimate breaks down. This is the reason for (J1) in this argument. The proof does not give a new universal power above \(5/3\).

**Sources.** The only external prerequisites are those listed in NOTES.md. The column identity, long-displacement recursion and projection argument are proved here.
