# Dependence on the Fourier scales of the medium

**Proved.** The estimates also give a frequency-dependent upper bound. For instance a component supported at frequencies of size at most \(e^2\) can coexist with a component at frequencies bounded away from zero, with a square-law bound up to logarithms even if the cell is arbitrarily large. In contrast, the weighted count in [the obstruction](obstruction.md) uses a family of intermediate frequencies. This section identifies a range of scales necessary for gaps near the \(5/3\) bound.

The assertions of §§1–8 are **proved**. We use the notation of [the main proof](uniform.md). The result is additional to (R1), whose proof is independent of this section.

## 1. Bound and consequences

Work in the three-dimensional normalized variables of Part I. Thus \(e=\delta\) for the scalar problem and \(e=\delta/(2+\delta)\) for Maxwell, and the coefficients \(V_q\) are in those variables. For \(0<r\le1\) set
\[
 M= M(r)=1+\sum_{q\ne0}|V_q|^2
                    \min\{|q|/r^2,1/|q|\},\qquad
 \ell=\log_2(2/e).
\]
For the relative width of any gap,
\[
      w\le 2^{960}\ell^{32}
                    \left(e r+e^2\sqrt{M(r)}\right)
                \qquad(e\le r\le1).                              \tag{F1}
\]
The coefficient at zero is unrestricted. In particular for any \(H>0\) if the nonzero frequencies are all at most \(e^2\) or at least \(H\), taking \(r=e\) gives
\(w\le2^{960}\ell^{32}e^2(1+\sqrt{2+1/H})\).
An arbitrarily slow tail with bounded contribution to \(M(e)\) is also allowed. The square root of this weighted sum will result from comparing the *unitaries* with and without fast transfers before treating large changes of direction.

Another consequence is that for \(0<\zeta<1/3\), if there are no transfers with
\[
         e^{2/3+4\zeta}<|q|< e^{2/3-2\zeta},
\]
then \(w\le 2^{962}\ell^{32}e^{5/3+\zeta}\). Indeed take \(r=e^{2/3+\zeta}\) in (F1). On either allowed range the weight is at most \(e^{-2/3+2\zeta}\). Even without excluding all such transfers, it suffices that the sum of \(|V_q|^2\) in the intervening range be at most \(e^{3\zeta}\), since the weight is bounded by \(1/r\). Thus for a sequence of widths bounded below by \(e^{5/3+o(1)}\) as \(e\to0\), every fixed such intervening range must eventually have squared mass greater than \(e^{3\zeta}\).

For the proof we can assume \(r\ge2^{40}e\). Otherwise increase \(r\) to \(2^{40}e\), using monotonicity of \(M\). If that exceeds one, (1) suffices. Put
\[
             t=2^{900}\ell^{32}\big(e r+e^2\sqrt M\big)
\]
with this possibly increased \(r\). It suffices to prove \(w\le2^{10}t\). We may assume \(t<e\), so \(r<2^{-900}\), \(\ell>900\), \(e/\sqrt t\le 2^{-450}\ell^{-16}\).

## 2. Splitting the potential and the time estimates to be proved

Make an auxiliary split \(V=V_s+V_f\), with \(|(V_s)_q|,|(V_f)_q|\le|V_q|\),
\[
       (V_s)_q=0\quad(|q|>r),\qquad
       (V_f)_q=0\quad(|q|<r/4),\qquad \|V_s\|_\infty\le27 .
\]
For this use the product in three coordinates of \(2F_{r/2}-F_{r/4}\), \(F_a(x)=(1-|x|/a)_+\), as Fourier multiplier defining \(V_s\). Each \(F_a\) is obtained by averaging translations with a nonnegative probability kernel, since it is the normalized autocorrelation of an interval indicator (apply the one-dimensional Fourier transform and Parseval). Thus the sup bound is valid even on an oblique cell. Each factor is between zero and one. All potentials appearing in generators are bounded. We will only use frequency groups separately as signals, so their sup norms need no uniform bounds. A bounded group of reciprocal vectors is finite for every fixed lattice, and the unbounded last group may be taken by subtraction.

Take the coarse sectors of the main proof. On one sign let \(H_s\) denote its generator with just \(V_s\), with the same coarse partition as the actual generator \(H\) on that sign. In this section \(H\) denotes the signed one-way generator when compared with \(H_s\). Use \(U,U^s\) for the two interaction representations, \(H_{f,\sigma}=z-\sigma d\) for their common **free** generator. Work on the random outer disk as in §4 of the main proof. The two estimates are asserted after restriction to the actual sector or pair in question. In using whole-plane extensions for the slow generator, only the actual sectors within \(|p|\le.76\) require such extensions.

We prove the following for \(0<S\le r^{-2}\), where \(\mathbb E\) includes all auxiliary translations used in each estimate:
\[
       \mathbb E\|U_I-U_I^s\|_2^2
            \le 2^{260}\ell^{12} e^2 S M,\qquad |I|=S,            \tag{F2}
\]
and for \(i\ne j\), with the actual signed generators \(H_i,H_j\) of (R2),
\[
 \begin{split}
 Y(S)&=\int_0^S \exp(iu' H_i) M_i^* V M_j\exp(-iu'H_j)\,du'
                         =Y_2+Y_1,\\
 \mathbb E\|Y_2\|_2^2&\le 2^{180}\ell^6 S,\qquad
 \mathbb E\|Y_1\|_1\le 2^{300}\ell^{12} e S\sqrt M.               \tag{F3}
 \end{split}
\]
As in (S14), integrated signals on later intervals in the interaction representation are free conjugates of the ones beginning at zero, and all the bounds apply on them. We can include extra random variables in splittings, always keeping the same coarse grid. In particular (F2) will bound an actual squared norm independent of those extra variables.

## 3. Free estimates with separate frequency weights

Here \(q=(u,v)\) denotes a full transfer. Group \(V_s\) by \(|q|\), starting with \(|q|\le r^2\) assigned scale \(Q=r^2\), doubling until \(r\) is reached or passed. Group \(V_f\) starting with \([r/4,r/2]\) assigned \(R=r/2\), doubling and ending with a single group \(R=1\) containing the remaining \(|q|\) above a threshold between \(1/2\) and 1. Endpoint conventions can be chosen to give a partition. All noninitial bounded groups have actual sizes between half and all of their group length. The slow list has \(Q\le2r\), the fast one \(R\ge r/2\), and both have at most \(4\ell\) terms. Use masses \(\nu_Q,\nu_R\) given by the square sum of the respective coefficients to the power \(1/2\). Then
\[
 \nu_Q\le1,\quad \nu_R\le1,\qquad
        (\sqrt Q/r)\nu_Q\le2\sqrt M,\quad
        \nu_R/\sqrt R\le4\sqrt M.                               \tag{F4}
\]
In the first slow group the bound uses the 1 in \(M\), which also covers the mean coefficient.

We detail the free integral estimates as the weighting matters. Let \(I,K\) be inside an interval of length \(1\le S\le r^{-2}\). For slow integrals use either the outer disk with the coarse partition, or the extensions (R9) of side parameter \(h\ge 2^{-34}r\), \(h\le 2^{-20}\), with both translations of that proof. For the extensions include the expectation in the summed trace per period. Write
\[
          \widetilde Q=\max(Q,1/S),
          \quad\widetilde R=\max(R,1/S).
\]
For the free conjugates integrated over \(I\), the second norm of the \(Q\) group is bounded by
\[
                    2^{14}\sqrt{S/\widetilde Q}\,\nu_Q,          \tag{F5}
\]
and similarly for the \(R\) group on the actual disk, including the slightly larger disk of (S8). For \(Q<1/S\) use the length bound. For \(Q\ge1/S\) and \(|u|\ge Q/16\) use the free slope argument of (S8) or (R12). If \(|u|<Q/16,\ |q|\ge Q/2\), the same-sign detuning satisfies \(|\Delta|\ge Q/4\) since \(|v|\ge .49 Q\) and the dispersion has gradient of norm at most three. On extensions the latter bound follows from (R9), \(\|b'\|\le7\) and the bound \(192h\) on the change of gradient from the center. Thus \(\min(S,2/|\Delta|)\le8\sqrt{S/Q}\) in this case. The first slow group is always covered by the length bound. For \(R=1\) the two alternatives still apply since the transverse arguments in the actual disk are bounded and only a lower bound on \(|q|\) is needed. The same-sign off-diagonal signal across coarse edges in a group of scale \(R\) has expected squared norm at most \(2^{50}S\nu_R^2\) by the edge probability \(2^{16}R\). This applies also to a slow group.

For two free integrated groups, one slow of scale \(Q\) and the other of scale \(R\), allow the second also to be slow, using the \(Q\)-type convention for its list and weights in that case. For the full commutator, before cutting into coarse pieces, the first norm is at most
\[
       2^{145}\frac{S\,\nu_Q\nu_R}{\sqrt{\widetilde Q\widetilde R}}
                   \min(1,Q+R+SQR).                             \tag{F6}
\]
In the extended version only two slow groups are needed. Here are details adapting (R6) and its proof in §§4–5 of the main proof.

* On the actual larger disk use the complex Taylor coefficients of (S8) with radius \(2^{-12}/(1+SQ)\). The detuning changes by at most \(1/(16S)\). In (F5) use the corresponding complex bounds \(2S,3/|\Delta|\) for the integral. Thus the Taylor coefficient of order \(j\) has second norm at most \(2^{20}(2^{12}(1+SQ))^j\sqrt{S/\widetilde Q}\nu_Q\). If \(Q+R+SQR<2^{-16}\), the product difference proof of (S8) gives the factors \(R(1+SQ),Q(1+SR)\) by the same geometric sums. All intermediate momenta stay in the larger disk. The frame errors add \(O(Q+R)\) with the bounds in §4 of the main proof. Otherwise use (F5) directly. This last case includes the unbounded fast group.
* On extensions use the derivative bounds of (R12) with \(SQ\) replaced by \(1+SQ\) and the last square root by \(\sqrt{S/\widetilde Q}\). Indeed the frame and detuning derivatives (R10) are unchanged and the time integrals are bounded as for (F5) with extra factors \(S,S^2\). The constants \(2^{36},2^{64}\) suffice for the two derivative bounds. In (R13) the difference now costs at most \(2^{88} R(1+SQ)\sqrt{S/\widetilde Q}\nu_Q\) when \(Q+R+SQR<2^{-16}\), since \(H=\min(h,R)\le h\) and \(H(1+SQ)\le1\). Use (F5) on the other factor. The frame error estimate is again proportional to \(Q+R\), as in (R11).
* For actual diagonal blocks the extra expected cost from the partition is at most \(2^{65}S\nu_Q\nu_R\), by the intermediate-point projection of §4 of the main proof with factor \(2^{16}\min(Q,R)\) in each squared norm in expectation. For a diagonal against an off-diagonal group the same extra bound applies. If \(Q\ge R\) this bound alone suffices for the latter commutator. For \(Q<R\) in that case (F6) gets the additional factor \(2^{19}R\) on its right, by the same intermediate projection on the expanded products as for (R5). These estimates also apply with transfer masks on one group.

For two slow groups, the numerical ratio in (F6) after extracting \(S\nu_Q\nu_R\) and its power-of-two constant is at most
\[
       \frac{\sqrt Q+\sqrt R}{r}+\frac{\sqrt{QR}}{r^2}.
\]
Indeed \(Q/\sqrt{\widetilde Q\widetilde R}\le\sqrt{S Q}\) and \(S\le r^{-2}\). The coefficient in the commutator therefore costs at most \(2^{154}SM\) per pair. For an off-diagonal second slow group \(R\), the additional \(R\) gives a bound with \(\sqrt M\) in place of \(M\), since \(R\sqrt R/r\le 4\). For a fast group \(R\) assume \(S\le 1/R^2\). The corresponding ratio is bounded by
\[
             8(1+\sqrt Q/r)/\sqrt R .
\]
In fact \(R/\sqrt{\widetilde Q\widetilde R}\le \sqrt{S R}\), the \(Q\) term is at most \(\sqrt Q/\sqrt R\), and \(S\sqrt{QR}\le (\sqrt Q/\sqrt R)/R\). Hence (F4) gives the \(M\) bound again, or \(\sqrt M\) for a second group crossing coarse edges, using the factor \(R\) and \(\nu_R\le1\). The partition costs are smaller. All these product arguments pass from finite Fourier series to the stated \(V\) by bounded Fejér approximation and convergence in square sums as in Part II.

## 4. Slow dynamics and comparison on a short interval

We record three consequences. Write \(Z_I^s\) for the exponential of \(i\sigma e\) times the integrated free slow interaction, either extended or diagonal in the coarse partition. The first recursion of §4 of the main proof using the preceding commutator estimates gives, for \(S\le r^{-2}\),
\[
           \mathbb E\|U_I^s-Z_I^s\|_1
                      \le 2^{180}\ell^3 e^2 S M.                \tag{F7}
\]
The expectation here and below is taken only once if it is included in a trace. Indeed sum at most \((4\ell)^2\) pairs of groups at each split, over at most \(4\ell\) levels down to short intervals. The leaves of length at most one cost at most \(2^{21}e^2 S^2\) each at their own length, since \(\|V_s\|_\infty\le27\). The squared norm costs at most twice the displayed bound.

The second consequence concerns the extensions compared with the slow dynamics on an actual sector. For the isometries \(J_i\) of (R9) and the per-period comparison of §5 in that proof,
\[
   \mathbb E\|\mathcal U_I^s J_i-J_i U_I^s\|_2^2
                  \le 2^{195}\ell^3 e^2 S M.                    \tag{F8}
\]
Indeed, in (R17) the slow transfers with \(|u|>h\) now give at most \(2^{100}SM\) in expected square sum. For \(S\ge1\) apply the slope or axial bound (F5) directly at the individual transfer size \(q_0=|q|\), since \(1/q_0\le 2^{68} q_0/r^2\) here. For \(|u|\le h\), the squared window difference costs \(2^8|u|^2/h^2\). With the free squared integral bound \(2^6 S/|u|\) for nonzero \(u\), this is bounded by \(2^{82} S q_0/r^2\). The coarse edge error costs at most \(2^{22}S\) in total, and for \(S\le1\) the whole bound follows from the length estimate. The trace per period and the window restriction in (R16) work without any change. Apply (F7) on both sides and use the exponential difference estimate to obtain (F8).

For the third consequence, let \(F\) be a group of the same-sign interaction conjugated by the slow dynamics on the coarse partition. We will always use the signal at time zero in defining \(F\). Use \(F^o\) for its off-diagonal part and \(F^d\) for its diagonal part. Write \(Y^s(S)[F]\) for the integrated slow conjugate and \(Y^0(S)[F]\) for the free one. For a fast group \(R\), impose \(S\le R^{-2}\) in addition to \(S\le r^{-2}\). For a slow group there is no further restriction. Then
\[
 \begin{split}
   \mathbb E\|Y^s(S)[F^d]-Y^0(S)[F^d]\|_1
                                  &\le 2^{180}\ell^4 e S M,\\
   \mathbb E\|Y^s(S)[F^o]-Y^0(S)[F^o]\|_1
                                  &\le 2^{180}\ell^4 e S\sqrt M
 \end{split}                                                     \tag{F9}
\]
where the diagonal assertion is needed only for fast groups. For the first bound the free squared norm is at most \(2^{32} S M\) by (F4)–(F5), for the second at most \(2^{50}S\) by the crossing probability. The second recursion of §4 of the main proof bounds the first-norm error at a split by the sum of the child errors, \(e\) times the relevant free commutator and a product of twice the second norm in (F7) with the free signal's second norm. Use Cauchy–Schwarz and the just proved estimates in §3. The product costs at most \(2^{120}\ell^2 e S M\) or \(2^{120}\ell^2 e S\sqrt M\), respectively, at the current length \(S\). For lengths below one use the direct \(2^{14}e S^2\) bound from the interaction representation, using the bounded slow potential and the signal's instantaneous squared norm at most 8 by the entry sum. This proves (F9), also for the parts of a fast group selected by a transfer mask.

## 5. Longer integrals of fast signals on the slow background

We need both the signal within a sector and that from one actual sector to a distinct one in the same sign. Fix either choice in the coarse partition for this sign, writing \(i,j\) for the corresponding indices. Restrict \(F\) to the chosen block. For the rest of the section \(F\) is a fast group of scale \(R\). Write
\[
                       D=M\quad(i=j),\qquad D=1\quad(i\ne j).
\]
We claim for all \(0<S\le r^{-2}\) a splitting
\[
     Y^s(S)[F]=Z_2+Z_1,\quad
       \mathbb E\|Z_2\|_2^2\le 2^{155} S D,\quad
       \mathbb E\|Z_1\|_1\le 2^{220}\ell^6 e S \sqrt{MD}.         \tag{F10}
\]
For \(S\le R^{-2}\) use (F9) and the free integral estimates there. For \(S\ge L=R^{-2}\), we will first average the fast signal over a short interval of length \(L\).

**Averaging the signal.** Denote conjugation by the two slow sector evolutions at time \(v'\) by \(\mathcal G(v')\), acting on matrices between their sectors. Thus \(Y^s(S)=\int_0^S\mathcal G(v')\,dv'\) as a linear map. By the group law
\[
  Y^s(S)[F]-Y^s(S)[Y^s(L)[F]/L]
       =\frac1L\int_0^L(1-\mathcal G(S))Y^s(v')[F]\,dv' .       \tag{F11}
\]
Indeed translating the time integral by \(v'\) removes its initial piece and adds a terminal piece of length \(v'\). By the short case the right side splits with squared cost at most \(2^{54} L D\) and first cost at most \(2^{182}\ell^4 e L\sqrt{MD}\), by using the free term and (F9). Replacing \(Y^s(L)[F]/L\) on the left by \(Y^0(L)[F]/L\) costs at most \(2^{180}\ell^4 e S\sqrt{MD}\) in expected first norm. This leaves the *free* averaged signal
\[
     F'(p,q)=m_L(\Delta)F(p,q),\qquad
     m_L(y)=\frac1L\int_0^L\exp(iu' y)\,du',
       \qquad \Delta=v-\sigma d(p')+\sigma d(p).
\]
On \(|u|<R/16\) one has \(|\Delta|\ge R/4\), so \(|m_L(\Delta)|\le 8R\). Dividing these entries of \(F'\) by \(\Delta\) therefore gives a kernel of second norm at most \(2^8\nu_R\). The kernel integration-by-parts bound of §7.2 of the main proof gives cost at most \(2^8(2+54 e S)\nu_R\) in second norm for the integrated slow conjugate on this mask, since the slow potential on either side has norm at most 27. Its square is bounded by \(2^{30} S\), using \(S\ge1,\ e^2 S\le1\).

**Estimating the rest by extensions.** For the remaining part \(|u|\ge R/16\), use the extensions and (R19) with
\(h=2^{-32}R\), and with \(V_q\chi_\phi\) there replaced by the masked fast group coefficient times \(m_L(\Delta)\). These are extensions of the *slow* dynamics. As in (R19), include all copies which could meet the two sectors under the common second shift, and place the indicators of the sectors only at the endpoints after taking the integral. Compression by \(J_i^*,J_j\) recovers the averaged signal on this mask. The signal is bounded for trigonometric polynomials by direct summation. For the last group one can first use such polynomials. More generally all estimates of integrated signals here can be performed in the kernel second norm of (P7), in which arbitrary transfer masks are contractions. On the actual finite-trace sectors the first norm of differences also converges by Cauchy–Schwarz. Thus a uniform operator bound for partially masked signals is unnecessary.

For each relevant copy pair the velocity difference at the centers is at least \(R/32\). Indeed the windows require the centers to differ by at least \(R/16-4h\) and the derivative of \(p/d(p)\) is bounded below by the identity. Under the contour shift of §7 of the main proof it varies by at most \(32\cdot16h\) for the free part, and the derivative of the perturbation costs at most \(27\cdot 2^{13}e\). The case \(S\ge L\) requires \(R\ge r\ge2^{40}e\), so the real part of the directional derivative of the kernel generator is bounded below by \(R/64\). Let \(\Delta_0\) denote the free detuning on the untranslated windows, and use the weight
\[
                        m_0=\min(1,R^2/|\Delta_0|)
\]
with value 1 at zero. For real translations in the contour estimate the change of detuning on the windows is at most \(32|u|\cdot 2h\le 2^{-24}R^2\), using \(|u|\le R\) except in the last group where \(|u|\le2\). By integration by parts
\[
 |m_L(y)|\le\min(1,2/(L|y|)),\quad
 |m_L'(y)|\le L\min(1,2/(L|y|)).
\]
Thus the source and its derivative with respect to the shift are bounded entrywise by \(2^5 m_0\) and \(2^{15}m_0/R\) times the absolute group coefficient, using also the frame estimates. The windows themselves are fixed during the shift.

In (R21) we can consequently use
\[
       2^{68}\frac{s'}{h R}\,\mu_{\alpha\gamma}
               \qquad(0<s'\le S)                               \tag{F12}
\]
for the expected squared norm of the extended integral on a copy pair at duration \(s'\), taking the integral of squared group coefficients **with factor \(m_0^2\)** in \(\mu_{\alpha\gamma}\). Indeed the half-disk argument for a fixed vector now has lower derivative \(R/64\), and the fundamental theorem estimate for the source uses precisely these real derivative bounds. There is no restriction on \(s'\) from below in (F12). The summed mass is at most \(2^{16}R\nu_R^2\) before angular averaging. To see this, slice along \(u\) and use that the slope of \(\Delta_0\) is at least \(|u|\ge R/16\), \(\int_{\mathbb R}\min(1,R^4/y^2)\,dy=4R^2\), the perpendicular length is at most two, and the windows have multiplicity at most 16 for pairs. If \(i\ne j\), a contributing pair forces the input within \(4R\) of a coarse edge, with probability at most \(2^{18}R\). The axes are fixed before this partition. Hence by (F4), for either type of signal the total expected squared cost of the extended integral is at most
\[
                             2^{140} s' D .                      \tag{F13}
\]
Here \(h=2^{-32}R\) and the multiplicity has already been included.

Finally compare this integral with the actual slow conjugations of the averaged signal by the two-sided recursion in (R22). At a half-length \(s'\ge1\), the extra expected first norm of the two endpoint errors times the extended middle integral is at most
\[
      2^{170}\ell^2 e s'\sqrt{MD},
\]
by (F8) and (F13). At lengths at most one the direct bound \(2^{16}e (s')^2\) for the comparison suffices by the integral equation and the instantaneous square bound on the signal. There are at most \(4\ell\) levels down to these lengths. This comparison, the small-\(|u|\) estimate and (F11) prove (F10). In taking sums of the second-norm terms one may use the triangle inequality for the root mean square.

## 6. Comparing the full and slow propagators

Work within any one actual sector. Put
\[
   V(s)=\exp(is H_s)\exp(-isH),\qquad
   F_f(s)=\exp(is H_s)M_i^* V_f M_i\exp(-is H_s)
\]
in this paragraph, where \(V(s)\) denotes a relative unitary, distinct from the multiplication by the medium. It obeys \(V'=i\sigma e F_f V\). For \(I=[l,l+S]\) write \(V_I=V(l+S)V(l)^*\),
\[
       B_I=\int_I F_f(s)\,ds,\qquad
       D_I=V_I-1-i\sigma e B_I .
\]
The norm of \(V_I-1\) in the second ideal is that of the difference of the corresponding free-interaction increments for this length, by unitary invariance. All these increments are independent of common axial momentum. The bound (F10) on the diagonal signals, summed over at most \(4\ell\) groups, gives
\[
  B_I=B_{I,2}+B_{I,1},\quad
   \mathbb E\|B_{I,2}\|_2^2\le2^{160}\ell^2 S M,\qquad
   \mathbb E\|B_{I,1}\|_1\le2^{224}\ell^7 e S M.                  \tag{F14}
\]
The same estimates apply if the initial time is positive by conjugating the integral from zero by the slow evolution at that time.

Since \(B_I\) is self-adjoint,
\(\|V_I-1\|_2^2=-2\operatorname{Re}\tau(D_I)\).
Splitting \(I\) in halves gives the identity
\[
          D_I=D_2 V_1+D_1+i\sigma e B_2(V_1-1),                 \tag{F15}
\]
where subscripts 1 and 2 on increments refer to the earlier and later halves. Use (F14) in the last term, with the operator bound 2 on \(V_1-1\) for the first-norm piece and Cauchy–Schwarz for the squared-norm piece.

Here are details of the scalar iteration. For intervals of length at most one we have \(\mathbb E\|D_I\|_1\le 2^{14} e^2 S^2\) directly, since \(\|V_f\|_\infty\le28\). If the bound through the preceding level is \(z e^2 S M\) at length \(S\), then at twice that length (F15) gives the same form with
\[
        z'=z+2^{81}\ell\sqrt z+2^{225}\ell^7 .
\]
The estimate on \(V_1-1\) uses \(\mathbb E\|V_1-1\|_2^2\le2 z e^2 S M\). Since \(\sqrt{z'}\le\sqrt z+2^{114}\ell^4\), at most \(4\ell\) levels give \(2z\le2^{260}\ell^{12}\). This proves (F2). No assumption that \(e S\) is small has been made.

## 7. Signals between distinct sectors

For **equal signs**, first use the slow evolution. The fast groups are controlled by (F10) with \(D=1\). The off-diagonal slow groups use (F9) at all \(S\le r^{-2}\) with their free squared-norm estimates. Summing at most \(8\ell\) groups, the slow integral on the chosen actual pair has bounds
\[
           2^{164}\ell^2 S,\qquad 2^{224}\ell^7 e S\sqrt M       \tag{F16}
\]
for its expected squared and first costs. To replace the two evolutions by their actual ones use the endpoint recursion in (S15). At each half-length \(s'\ge1\), for the second-norm part of the slow integral use Cauchy–Schwarz between (F2) and (F16). For the first-norm part of the slow integral, the difference of the two products with that middle factor costs at most twice its first norm by unitarity. Thus the extra cost in first norm is at most \(2^{228}\ell^7 e s'\sqrt M\) per split. At lengths at most one direct comparison as in §5 costs at most \(2^{16}e(s')^2\). This gives (F3) for equal signs.

For **opposite signs**, use the bottom at \(\phi=r\) and the nonbottom signals of (R19), with angular widths doubled through the first \(\phi\ge2\), all at the same time \(S\). Use the whole potential in the signal, and only \(V_s\) for the generator in the extensions. The bottom has squared cost at most \(2\pi S^2r^2\le2\pi S\) directly. For the others the opposite-sign bound of (R20) holds with prefactor \(2^{130}\) because the derivative of the perturbation in the contour has norm at most \(27\cdot 2^{13} e\), still admissible since \(\phi\ge r\ge2^{40}e\). By the triangle inequality, the estimate for squared endpoint errors between the actual evolution and the extended slow one is \(2^{262}\ell^{12}e^2 s' M\) from (F2) and (F8), at each half-length \(s'\). The same two-sided comparison therefore costs at most \(2^{198}\ell^6 e s'\sqrt M\) in first norm at a split of half-length \(s'\ge1\). Sum the levels and the at most \(4\ell\) angular bands, using the direct short-interval bound at the leaves as before. This proves (F3).

## 8. Conclusion

Use the dyadic windows of the main proof, and for each pair with larger width \(\lambda_0\) take \(S=\min(r^{-2},1/(4\lambda_0))\). By (R4), (F3) the weighted block has squared and first costs bounded respectively by
\[
     2^{188}\ell^6 e^2(1+r^2/t),\qquad
     2^{304}\ell^{12} e^2\sqrt M .
\]
Since \(t\ge e r,\ r\ge e\), the first is at most \(2^{189}\ell^6 e r\). Sum the squared norms by orthogonality and first norms by the triangle inequality over at most \(4\ell^2\) window pairs. Thus (R2) holds with both costs replaced by \(2^{310}\ell^{15}(e r+e^2\sqrt M)\) and its operator tail unchanged.

For completeness, the transfer of §11 of the main proof applies with the following budgets. The diagonal rank cost before summing windows is at most \(2^{264}\ell^{14}e^2\) by (S18) and \(\eta_1=2^{-80}\ell^{-2}\). With \(\eta_2=2^{-100}\) the cross truncation costs at most \(2^{525}\ell^{15}(e r+e^2\sqrt M)\), using \(64\eta_2^{-2}\) for squared norms and \(8\eta_2^{-1}\) for first norms. The same bounds on the small terms hold by \(e/\sqrt t\le2^{-450}\ell^{-16}\). After changing weights and summing over the at most \(2^{54}\) ordered pairs the norm is at most \(2^{-26}\), the expected integrated rank at most \(t/8\). The losses in the diagonal trial count total at most \(2^{27}(2^{22}t^2+2^{264}\ell^{14}e^2)<t\). The proof using (P17) and (S3) gives \(w\le2^{10}t\) as claimed. This proves (F1).

## 9. Checks and limits

**Numerical.** See check_frequency.py and the associated output, in addition to the tests for the main proof. These check the short averaging identity, the relative propagator recursion, derivative and frequency weights, integrated mass of the averaged signal and two-sided comparison.

**Heuristic / failed comparison.** Directly bounding a commutator of a free fast group against a very slow group all the way to time \(r^{-2}\) would lose the separate weights in (F4) when \(QR\) is of order \(r^2\). In §5 the fast group is first averaged for time \(R^{-2}\), and then compared on the longer interval with its free detuning already restricted in mean square. The result is an upper bound only. A coefficient distribution passing the necessary test in §1 need not make any complete gap.

**Sources.** Only the operator and Fourier facts cited and checked in Part I and the arguments proved in the other parts are used.
