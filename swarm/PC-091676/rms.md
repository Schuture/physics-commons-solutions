# Coherent transmission errors with only an RMS budget

**Status. Proof.** For the independent launch rule it suffices that the relative RMS error be at most
\[
                         \exp[-(\log\log L)^3].                          \tag{S1}
\]
In particular **any inverse power** of \(L\) suffices. The error may be concentrated, chosen coherently after seeing the waveform, or produced by a deterministic device. This improves [coherent.md](coherent.md) in both the exponent and the spatial norm for the single-budget case. A different option with **no rate** in this norm, requiring an independent component or a spectral check, is in §7 of [transfer.md](transfer.md). The estimate here is sufficient and asymptotic. No nonvanishing tolerance or sharp threshold is claimed.

We give the proof with the constants needed to control the number of iteration steps. Two facts will be useful. First, a small fraction of the elementary blocks can be very inaccurate on the entire spectral region. We never take the maximum over those blocks in the propagation estimate. Second, at a given spatial scale, the mean loss across a join alone need not be small compared with that at the preceding scale. We track such losses on small squares of spectral probes. We give each square a neighbor from which to obtain one small value, starting high in the half-plane. With that value, a large failure in the square can use only a very small fraction of the integrated error there. An exponentially decreasing weight as one moves away from the first square controls the total cost when the neighbor also fails.

## 1. Statement and scales

Use an independent draw as in §1 of [proof.md](proof.md) for a bounded, compact, spatially smooth subcritical areal target. On a record \([-CL,CL]\) strictly enclosing the requested spatial support, transmit the exact launch plus a complex error \(e\), with the command zero outside. Require only
\[
              L^{-1/2}\|e\|_2\le C_0 \exp[-J^3],\qquad
                   H=\log L,\qquad J=\log H .                           \tag{S2}
\]
The ideal norm divided by \(\sqrt L\) tends in probability to a finite positive number, so a relative bound gives this condition with high probability. Then (R3),(R4) of [transfer.md](transfer.md) hold in probability for the actual focusing NLS wave. The assertion is simultaneous over errors satisfying (S2), and uniform on compact sets of Euler parameters with macroscopic cell length bounded below. In particular it covers actual scalar cut spectra and mean intensities. The theorem concerns leading measurements, without estimating how far individual new zeros or peaks move.

As in (C2) of [coherent.md](coherent.md), choose a fixed compact rectangle \(D\Subset\mathbb H\) containing the spectral support \(S\) in its interior. It is enough to prove, for a fixed sufficiently large \(C'>C\) and \(I_*=[-C'L,C'L]\), that
\[
    {H_{I_*}\over L}\ \longrightarrow\ 2C'\eta-Gm
                            \quad\text{in }L^1(D).                      \tag{S3}
\]
Here \(S_I\) is the **unnormalized** spatial transfer on interval \(I\) of the actual transmitted wave and \(H_I=\log\|S_I\|\). In particular \(0\le H_I\le\eta |I|\) and \(H_I\) is subharmonic. The normalized norm gives \(W_I=\eta |I|-H_I\ge0\). The padding argument immediately after (C2) recovers the full-line scalar spectrum from (S3), and §7 of the transfer theorem then applies without any added noise. These implications use the global intensity budget, which follows from (S2) and the ideal launch law. As explained there the reductions are uniform by taking any sequence of candidate violating errors.

Work on a larger interval \(I^+=[-4C'L,4C'L]\). The deviation from the ideal wave there still satisfies (S2) with a change of constant, with high probability independent of \(e\), by the exponential estimate on the padding in §1 of the coherent proof. Partition \(I^+\) into \(P=2^k\) equal blocks with common length \(b\) satisfying
\[
                \exp(\alpha J^3)\le b<2\exp(\alpha J^3),                \tag{S4}
\]
where \(\alpha>0\) is a sufficiently small fixed constant specified below. We have \(k=O(H)\), \(b/H^p\to\infty\) for every fixed \(p>0\), and \(b=o(L^\delta)\) for every \(\delta>0\). In particular all endpoints of \(I_*\) are block boundaries. A level \(j\) interval consists of \(2^j\) consecutive blocks, starting at **any** block boundary where it fits. We use all such starts to include the middle pair in a four-interval estimate.

## 2. An additive reference and the elementary estimates

Write \(z=\xi+i\eta\). Fix \(a>0\) smaller than half the minimum height in \(D\). We use a rectangle in \(\eta\ge a\) with fixed bounded horizontal range containing \(D\) and 0 in its horizontal projection, going up to height \(4J^2\), and also its enlargement \(\Omega\) out to \(|\xi|\le C_D(1+J^2),\ a/2\le\eta\le 10J^2\). Constants can depend on the fixed target and \(D,a\). Choose \(C_D\) sufficiently large for the unit margins and disks used below. Denote normalized area averages by \(\fint\).

For any union \(I\) of consecutive blocks with endpoints \(x,y\), put
\[
 r_I(z)=1-\frac{1}{|I|\eta}
             \sum_i \big(1_{s_i(y)=+1}-1_{s_i(x)=+1}\big)
                                 G(\text{circle}_i)(z).                \tag{S5}
\]
The signs maximize the **ideal** weight at each boundary. The circular averages are on radius \(b^{-1/4}\) around each ideal pole. Thus \(|I|r_I\) is exactly additive. On events of probability tending to one, independently of the error, we have throughout \(\Omega\) for all these intervals
\[
      c\le r_I\le C_1,\qquad
            |\nabla r_I|\le C_1/\eta \quad\text{a.e.}                   \tag{S6}
\]
for fixed \(c>0,C_1\). The functions are locally Lipschitz.

To verify this, use §§2–3 of the coherent proof with \(b\) as in (S4). Only the estimates (C3)–(C5),(C7)–(C8) on single blocks are needed. The list size and disk and logarithm bounds there hold with this larger \(b\), since \(b/H\to\infty\), \(b\le L\), and the number of boundary, label and spectral tests is still polynomial in \(L\). More explicitly, pole separation by \(L^{-5}\) and the maximum principle applied on radius \(L^{-10}\) give (C3) with \(O(H)\) error. Thus all changed labels have initial margins at most \(C b\), and negative changes at most \(C H\). Factorial domination at the initial cut gives \(C b t^2+C H\) for their counts in disks of radius \(t\) and for the sum of \(\log^+(t/\max(L^{-10},|z-z_i|))\) as in (C7)–(C8), on a fixed compact containing \(S\) in its interior. The total changed count is \(O(b)\). The Lipschitz sum at the new smearing radius \(\rho=b^{-1/4}\) costs \(O(1+H/(b\rho))\) after division by \(b\). The difference from smearing at \(L^{-10}\) costs \(O(\rho^2+H/b)=o(1)\). The compactness and minimum-principle proof of (C10) therefore applies unchanged on each fixed compact. In particular every subsequential change density \(\mu\) obeys \(0\le\mu\le C(\eta-G\mu)\), which forces a strictly positive gap. Dividing by \(\eta\) gives (S6) on the fixed compact. Far from \(S\), \(G(z,w)/\eta=O(|z|^{-2})\) and its gradient is \(O(|z|^{-3})\) uniformly for \(w\in S\), by the log formula. The smearing does not change it there. This proves (S6) also on the growing rectangle. Additivity gives the assertion on unions.

Let \(u_I=H_I/(|I|\eta)\). We claim that for some \(\gamma>0\), for \(j=0,1\),
\[
         \frac1P\sum_{I\ {\rm level}\ j}\int_\Omega |u_I-r_I|\,dA
                                 \le e^{-\gamma J^3}                   \tag{S7}
\]
with probability tending to one, simultaneously for all allowed errors. Also, with this probability, every ideal single-block energy is at most \(C b\), by (N4) of [noise.md](noise.md) and \(b/H\to\infty\).

For (S7), first consider the supremum over perturbations restricted to have \(L^1(I)\) norm at most \(b^{-D_0}\), for a sufficiently large fixed \(D_0\). Apply (N5) there. Its proof applies on \(\Omega\) with the same fixed exponent and an extra polynomial in \(J\) on the right. Here are details of this uniformity.

* Only the upper matrix part of (P1) in [readout.md](readout.md) is needed. The probe integrals of \(\exp(G(z,w))-1\) and the inverse distances to a pole or its conjugate, integrated in \(w\) over the fixed support, are bounded uniformly for all the probes. Thus the high-probability polynomial matrix bounds have fixed exponents. In (P4) the logarithmic constants use evaluations at occupied centers and the maximum principle in the whole half-plane. Separation from an individual prescribed probe is uniform by the area bound.
* Excluding probability \(O(b^{-10})\) per fixed probe after the mesh union, these give the two-sided polynomial transfer comparison on all mesh intervals of this block used in (N5). In the ordered perturbation series one insertion costs a fixed power of \(b\), including the missing gaps of total length at most twice the number of pieces. The additional factor \(\exp(O(\sup_\Omega\eta))=\exp(O(J^2))\) per piece is at most \(b\) eventually, for **any** fixed \(\alpha>0\). Thus \(D_0\) may be fixed before choosing \(\alpha\). The excluded-set integration in (N5) uses \(W_I\le\eta |I|\) and the \(L^2(\Omega)\) log-kernel bound, now with at most polynomial factors in \(J\). This proves the required variation of (N5).

The expected error integrated on \(\Omega\) for the normalized quantity in (S7) in this small-perturbation case is at most \(C(1+J)^C\log b/b+C b^{-1/2}\). The last term is the cost of smearing. Indeed the area integral of one replaced logarithm is \(O(\rho^2)\) and the expected number of changes is \(O(b)\) by (N4). Use \(\eta\ge a/2\). The actual perturbation over \(I^+\) has total \(L^1\) norm at most \(C L e^{-J^3}\). At either starting level the fraction of intervals violating the local smallness test, counted in units of \(P\), is at most \(C b^{D_0+1}e^{-J^3}\), by overlap at most two. On these intervals use \(0\le u_I\le1\) and (S6). Choose \(0<\alpha<1/(2D_0+4)\). Markov on the sum of the small-perturbation suprema, with the violating fraction just bounded, proves (S7) for some \(\gamma>0\).

We next arrange an **upper** reference so that all deficits are nonnegative. For a single block \(B\) put
\[
 \sigma_B=\sup (u_B-r_B)_+,\qquad
 \sigma_I=|I|^{-1}\sum_{B\subset I}|B|\sigma_B,\qquad
             y_I=r_I+\sigma_I-u_I .                                    \tag{S8}
\]
Use the supremum on the intervening rectangle \(\Omega'\) with heights \(3a/4\) to \(8J^2\) and horizontal extent half that of \(\Omega\), which will contain all disks of the proof. All these quantities may depend on the error. The submean property for \(H_B/b=\eta u_B\) and (S6) on any small disk of radius \(d\) give
\[
   \sigma_B\le C d+C d^{-2}\int_\Omega |u_B-r_B|\,dA .
\]
Indeed average \(\eta r_B\) on such a disk centered at the probe, then divide by its central height. The constants are uniform since the heights are bounded below. Optimizing, with the bound \(\sigma_B\le1\) for large errors, and using (S7) and concavity, shows
\[
                         P^{-1}\sum_B\sigma_B\le e^{-\gamma'J^3}
                                                                         \tag{S9}
\]
for some \(\gamma'>0\). By submultiplicativity \(0\le y_I\le C_2\) on \(\Omega'\), for every union \(I\), and the corrected reference still satisfies (S6) with changed upper constant. Moreover \(y_I\) satisfies (S7) for \(j=0,1\) on \(\Omega'\) with a possibly smaller exponent. All later estimates are deterministic on these events.


## 3. Controlling a large deficit by a small one

Fix a tolerance \(\tau>0\) sufficiently small compared with the lower bound \(c\) in (S6), for example \(c/100\) after taking \(c\le1\). We will construct a measure \(\nu\), depending on \(L\) and \(D\), for testing the spectral defects. It is a weighted area measure on squares in \(\Omega'\) and satisfies
\[
 \nu(\Omega')\le C,\qquad
      dA|_D\le \exp(O(J^2\log J))\,d\nu,\qquad
      d\nu\le C(1+J)^C\,dA .                                          \tag{S10}
\]
For each \(I\), let \(Z_I=1\) if either \(\sigma_I>t/4\) or the actual energy of that interval divided by its length exceeds a fixed large constant. Otherwise \(Z_I=0\). Here \(t=\epsilon/J\) and \(\epsilon>0\) will be chosen sufficiently small and fixed. We claim
\[
       \nu\{y_I>\tau\}\le H^{-8}\int y_I\,d\nu+C Z_I,
       \qquad
         {1\over P}\sum_{I\ {\rm level}\ j} Z_I\le e^{-\gamma''J^3}
                              \quad(0\le j\le k) .                     \tag{S11}
\]
The second inequality holds by (S9), the simultaneous ideal energy bounds, and (S2). Indeed all intervals at one level have the same length and each basic block is covered by at most that length divided by \(b\) of them. An energy violation above twice the ideal bound plus two requires at least one unit of perturbation energy per unit length on the interval, by the elementary squared triangle inequality. Sum the averages and apply Markov for counts, also to \(\sigma_I\). Polynomial factors are absorbed by decreasing \(\gamma''>0\).

### A small disk

Here are details for the first inequality. Write \(y=y_I,\ u=u_I,\ r=r_I+\sigma_I\). Suppose \(y(z_0)\le t\). On any disk of radius \(R\) centered there, \(R\le C_3 t\eta_0,\ \eta_0=\Im z_0\), whose fourfold enlargement lies within \(\Omega'\), we have
\[
       |\{y>\tau\}\cap D(z_0,R)|\le C \exp(-c_3/t)R^2 .                 \tag{S12}
\]
Here \(C_3\) can be any fixed numerical constant, and \(c_3>0\) is uniform for that choice. Indeed \(\eta r\) has uniformly bounded gradient by (S6), and \(\eta u\) is subharmonic. On the fourfold disk the average of \(\eta y/\eta_0\) is at most \(t+O(R/\eta_0)\) by the submean inequality at \(z_0\). Since \(y\ge0\), rescaling to radius 4 gives the subharmonic function
\[
       v(w)=(\eta u)(z_0+Rw)/\eta_0-r(z_0)
\]
with \(L^1\) norm \(O(t)\). On the bad set in radius one \(v<-\tau/2\) for small \(t\). As in (C15), the positive measure \(\Delta v/(2\pi)\) has mass \(m_0=O(t)\) in radius 3 by a smooth cutoff. Subtract its log potential with kernel \(\log(|w-w'|/8)\). This has integrated absolute value \(O(t)\), so the harmonic remainder is \(O(t)\) uniformly in radius one. If \(m_0>0\), the exponential of the negative potential divided by \(m_0\) has bounded integral there by Jensen applied to the probability measure and the integrability of \(8/|w-w'|\). For zero mass the potential vanishes. Markov proves (S12).

### Squares and neighbors

For each integer \(l\ge0\) through the first \(l_*\) with \(Y=2^{l_*}a\ge J^2\), use the layer
\[
           v_l\le\eta\le 2 v_l,\qquad v_l=2^l a.
\]
Tile it by axis-parallel squares of side \(s_l=v_l/\lceil1/t\rceil\) aligned at \(\xi=0\). Keep a column just to the right of zero throughout all layers. In those finitely many lower layers meeting \(D\), also include whole rows of adjacent squares from this column extending far enough in either direction to cover \(D\) in projection. Whole rows here stop at the chosen bounded horizontal extent, with at most one extra square per end. The top square of the column is the root \(Q_0\). Each square has as predecessor the next one up the column, or the next one toward the column when off it. There are \(O(J\log J)\) squares and at most three immediate successors per square. Each square and its predecessor have comparable sides, in ratio at most two. Disks of radius ten times a side from either of these squares satisfy the geometric requirements in (S12) for a sufficiently large fixed \(C_3\), for large \(L\). In particular the fourfold disks fit comfortably in \(\Omega'\). All estimates are insensitive to the boundaries of the squares.

For one square \(Q\) write \(p_Q\) for its bad area fraction at \(y>\tau\) and \(e_Q=\fint_Q y\). We first show that when \(Q\) or its predecessor has **one** point of value \(y\le t\),
\[
                       p_Q\le H^{-10} e_Q .                            \tag{S13}
\]
By (S12), \(p_Q\le C\exp(-c_3/t)\). The same bound holds on any dyadic subsquare containing a point of \(y\le t\), using (S12) at that smaller scale. With \(\delta\) twice the latter uniform bound, take the maximal dyadic descendants in \(Q\) with bad fraction greater than \(\delta\). Their parents have bad fraction at most \(\delta\), so the descendants have fraction at most \(4\delta\). None contains a point of \(y\le t\). They cover almost all the bad points by differentiation. Consequently \(p_Q\le 4\delta e_Q/t\). Choose \(\epsilon\) small enough that this factor is at most \(H^{-10}\) for large \(L\), since \(H=e^J\). This proves (S13).

For a nonroot square we can therefore always use
\[
                      p_Q\le H^{-10}e_Q+t^{-1} e_{\rm pred(Q)} .         \tag{S14}
\]
For the root, if \(Z_I=0\) its own mean is at most \(t\). To verify, \(r_I=1+O(Y^{-2})\) there from (S5) and the uniform changed count per unit length, including unions by averaging. Moreover on each line of height \(v>0\)
\[
          \int_\mathbb R (1-u_I)(\xi+iv)\,d\xi
                       \le {\pi\over 2v|I|}\int_I |q_{\rm sent}|^2 .
\]
This is (R5) since the normalized norm dominates the scalar entry. Thus at the root \(e_{Q_0}\le t/4+O(Y^{-2})+O(1/(Y s_{l_*}))\le t\), since \(s_{l_*}\asymp tY\) and \(Y\ge J^2\). This gives a point for (S13), or one can use the strict inequality for large \(L\). If \(Z_I=1\) simply bound \(p_{Q_0}\) by one.

Give each square at graph distance \(d_Q\) from the root the measure \(H^{-12d_Q}\) times its normalized area measure, and sum to define \(\nu\). This satisfies (S10) by the path length bound, area of each square, and bounded branching. Multiplying (S14) by these weights and summing, the predecessor term costs at most \(3H^{-12}/t\) times the total integrated deficit. This proves (S11).

## 4. Losses at joins

For a pair \(A,B\) of consecutive level-\(j\) intervals of length \(n=2^j b\), write
\[
   d(A,B)={H_A+H_B-H_{AB}\over\eta n}\in[0,2],\qquad
   y_{AB}=\tfrac12(y_A+y_B+d(A,B)).
\]
Concatenation uses the matrix product \(S_B S_A\). Define
\[
  E_j=P^{-1}\sum_{I\ {\rm level}\ j}\int y_I\,d\nu,\qquad
  D_j=P^{-1}\sum_{A,B\ {\rm level}\ j}\int d(A,B)\,d\nu ,
\]
where the second sum is over all consecutive pairs, indexed by their initial basic boundary. Consequently
\[
               E_{j+1}\le E_j+\tfrac12 D_j,\qquad D_0\le 2 E_1 .       \tag{S15}
\]
The common divisor \(P\) even for the longer intervals is important. All summands are nonnegative, and each permissible start index occurs at most once in each role in an inequality. In particular the second sum includes overlapping pairs with starts only one basic block apart.

For four consecutive intervals \(A,B,C_4,D_4\) at level \(j\) use (C16) of [coherent.md](coherent.md). If all four single and all three adjacent double deficits are at most \(\tau\), the two middle logs are at least \((c-\tau)\eta n\) and each pair loss in absolute log units is at most \(2\tau\eta n\). The elementary rank-one proof of (C16) thus gives
\[
        d(AB,C_4D_4)\le \tfrac12 d(B,C_4)+C e^{-c' b}.
\]
In fact the relative errors of the two rank-one approximations are bounded by \(e^{-2(c-\tau)\eta n}\), whereas the product of the three normalized pair norms is at least \(e^{-6\tau\eta n}\). The logarithmic approximation is uniform even at the top layer since \(\eta\ge a\). Elsewhere use \(d\le2\). Integrate on the squares, use (S11) on the seven terms, sum over all permissible starts and divide by \(P\). This gives, for some \(\gamma_1>0\),
\[
          D_{j+1}\le \tfrac12 D_j+
                 C H^{-8}(E_j+E_{j+1})+e^{-\gamma_1 J^3}
                       \quad (0\le j\le k-2).                         \tag{S16}
\]
Notice that the coefficient \(1/2\) survives the summation because the central pair is counted only once per start. Estimates (S7)–(S10) give \(E_0+E_1\le e^{-\gamma_2 J^3}\) for some \(\gamma_2>0\). Adding (S15),(S16) shows \(E_{j+1}+D_{j+1}\le(1+C'H^{-8})(E_j+D_j)+e^{-\gamma_1 J^3}\). Since \(k=O(H)\), the multiplicative factor accumulated over the proof is bounded, and the additive cost is at most \(O(H)e^{-\gamma_1J^3}\). Using (S15) also at the last step proves
\[
                        \max_{j\le k} E_j\le e^{-\gamma_3 J^3}         \tag{S17}
\]
for some fixed \(\gamma_3>0\).

The interval \(I_*\) has length \(|I^+|/4\). At least \(P/4\) level-\((k-1)\) intervals contain it. Since \(|I| y_I\) is superadditive, each of these has \(y_I\ge y_{I_*}/2\). Thus (S17) implies \(\int y_{I_*}\,d\nu\le 8e^{-\gamma_3 J^3}\). By (S10) this also tends to zero on \(D\) in area. The conversion cost \(\exp(O(J^2\log J))\) is dominated by the power three in the exponent. Equation (S9) removes the correction in (S8).

Finally the extreme maximizing signs for \(I_*\) are all negative on the left and all positive on the right with probability tending to one, as at the end of §7 of the coherent proof. Therefore \(\eta |I_*|r_{I_*}\) is \(\eta |I_*|\) minus the entire empirical potential regularized at \(b^{-1/4}\). After division by \(L\) the smearing costs \(O(b^{-1/2})\) in area. The unregularized empirical potential divided by \(L\) tends to \(Gm\) there by the uniform square-integrability of the kernel and the law of large numbers. This proves (S3) and the theorem.

**Interpretation.** A fixed positive power is unnecessary in the coherent preparation accuracy. For example clipping, a few defective samples, phase errors and additive errors can be budgeted together in (S2). Even a fixed amount of integrated squared error is covered. Relative RMS of order \(1/\log L\) is **larger** asymptotically than (S1). For such rates the transmitter result of [transfer.md](transfer.md) still applies with its independent component or full-record spectral check. None of these estimates is a finite propagation bound on waveform fidelity.

