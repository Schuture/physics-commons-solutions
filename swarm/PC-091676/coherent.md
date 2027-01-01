# Worst-case coherent errors through an Euler propagation distance

**Status. Proof.** We give a second sufficient transmitter tolerance. There is no added randomness at the source beyond drawing the original gas. In particular the error may be chosen coherently after seeing all poles and phases. The allowed local error decays more slowly than *any* inverse power of the train length. The result concerns measured spectra and intensities. It has no requirement that individual eigenvalues stay distinguishable or that two solutions remain close as complex fields.

We use an elementary four-matrix case of the avalanche principle for transfer matrices. The principle and multiscale induction using subharmonic estimates are classical, see [Duarte and Klein](https://arxiv.org/pdf/1507.02967) and [Goldstein, Schlag and Voda, §§2.1–2.5](https://arxiv.org/pdf/1610.00380#page=8). The issues here are to start the induction on **every** short block of a highly nonuniform random sample with an arbitrary field error, and to prevent a small exceptional set of spectral probes from growing in the induction. The full estimates used are proved below.

## 1. Theorem

Use the independent prescription for the compact smooth subcritical class in [proof.md](proof.md). Let \(C\) strictly enclose the spatial support, so all requested launch positions lie in \((-C,C)\) in slow coordinates. On \([-CL,CL]\) transmit the ideal complex field at \(t=0\) plus any additive error \(e\), and transmit zero outside. Suppose
\[
 \|e\|_2=o(\sqrt L),\qquad
 \sup_x\int_{[x,x+1]\cap[-CL,CL]} |e|
           \le \exp\left[-{\log L\over\sqrt{\log\log L}}\right].       \tag{C1}
\]
Then the **actual** downstream NLS field has (R3) and (R4) of [transfer.md](transfer.md), including launch, in probability. This holds uniformly over errors satisfying (C1), with any prescribed vanishing relative \(L^2\) budget, and over bounded Euler parameters with the macroscopic cell length bounded below. Thus any fixed positive inverse power in **local** \(L^2\) or uniform absolute amplitude suffices. We make no claim of necessity of this rate. No gain from cancelling errors or averaging independent signs of errors is assumed. No calibration by the measured spectrum is needed.

The theorem in §7 of [transfer.md](transfer.md) takes a different tradeoff, allowing any rate in the **global** relative error if there is independent bin noise or if the full-record spectrum is confirmed. The stronger closeness to the original wave in [propagation.md](propagation.md) requires much smaller errors.

**Reduction.** It suffices by (R13) and its second option to show convergence of the full scalar spectrum to \(m\,dA\) after division by \(L\). We will prove this by first measuring the largest singular value through the record with vacuum on both ends. For a segment \(I\) denote the *unnormalized* transfer by \(S_I\), solving \(\partial_x S=(-iz\sigma_3+R)S\) from the identity at the left end, and set
\[
             H_I=\log\|S_I\|,\qquad 0\le H_I\le \eta |I|.
\]
Indeed \(\det S_I=1\) and the potential part of the generator is anti-Hermitian. \(H_I\) is subharmonic in the probe. We prove, on any fixed compact rectangle \(D\Subset\mathbb H\) whose interior includes the spectral support, that for fixed sufficiently large \(C'>C\) and the whole padded record \(I_*=[-C'L,C'L]\),
\[
        L^{-1}H_{I_*}\longrightarrow 2C'\eta-Gm
                  \quad\text{in }L^1(D).                              \tag{C2}
\]
The mass of the unpadded record meets the budget by the ideal mass theorem and the global part of (C1). Choose \(C'\) so large that \(2(C'-C)\eta>Gm\) on \(D\). Each vacuum end factor after normalization is \(\operatorname{diag}(1,\exp(2iz(C'-C)L))\). The normalized interior transfer has norm at most one. Thus its 11 entry \(a_{\rm rec}\) satisfies
\[
 |a_{\rm rec}|\le\exp(H_{I_*}-\eta |I_*|)
                     \le |a_{\rm rec}|+3e^{-2\eta(C'-C)L}.
\]
By (C2) the negative scalar log divided by \(L\) tends to \(Gm\) in measure. Compactness by (R5) and §3 of the transfer proof gives the same convergence locally in \(L^1\) in the interior, sufficient by Laplacian testing. Estimates will hold on events of probability tending to one independently of the error selected. The compactness deductions are also uniform by the subsequence criterion, choosing any violating errors on such events.

We establish (C2) next. We may treat the padded record as a perturbed ideal wave throughout \(I_*\). On the two padding pieces the ideal wave is uniformly exponentially small with probability tending to one. Indeed at the spatial extremes \(X\le-C\) or \(X\ge C\) every reference sign is the same, and all reference margins are \(\ge cL\) by the positive gap between the requested support and those ends and by the concentration estimate in the [paper](paper/main.pdf), §3. The bound also follows at the two endpoints by conditioning on each label and applying exponential Markov to the other Green terms. Farther out the margin only increases. The residue equations now give the exponential estimate (the denominators are separated since the signs agree). Thus the local error bound on the padded record can use twice the right side of (C1).

## 2. Short blocks and common probability estimates

For large \(L\) put
\[
          H=\log L,\quad J=\log H,\quad s=H/\sqrt J,\quad
          b=H J^{80}.
\]
Letters \(H,J,s,b\) without indices are scales in this proof. Partition \(I_*\) into a power of two equal blocks, with common length \(n_0\in[b,2b)\). Use all single blocks and adjacent double blocks. In each block take a mesh of spacing at most 1 with \(O(b)\) points including both ends, shared in double blocks. Constants may depend on the fixed target and rectangle, but not on \(L\).

At each mesh point \(x\) use the maximizing signs \(s_i(x)\) and margins
\[
 d_i(x)=s_i(x)\left(\log|r_i(x)|-\sum_{j\ne i}s_j(x)G_{ij}\right)
        \ge0,\qquad g_x=\sum_{i:s_i(x)=+1}G(\cdot,z_i)
\]
of [local-law.md](local-law.md), §2. Here \(r_i\) is the ratio of the two input vector entries, so \(\partial_x\log|r_i|=2\eta_i\). Ties have probability zero on this deterministic finite mesh. At each mesh point the factorial moment bound (L9) says that the intensity for ordered distinct \(k\)-tuples of \((z_i,d_i)\) is dominated by \(C_0^k\prod dA(z_i)\,dd_i\). We only use this estimate at one mesh point at a time. There is no spatial independence assumption.

The following estimates hold simultaneously with probability tending to one.

**(i) Relevant labels in a block.** All pole separations exceed \(L^{-5}\) by the bounded area density. For any two mesh points \(x\le y\) in the same single or double block put \(\delta_i=1_{\{s_i(y)=+1\}}-1_{\{s_i(x)=+1\}}\). Then
\[
       -C_1 H\ \le\ \sum_{j\ne i}\delta_j G_{ij}\
             \le\eta_i(y-x)+C_1 H\qquad\text{for all }i.             \tag{C3}
\]
Indeed smear changed labels on circles of radius \(L^{-10}\). At positive centers the potential excluding self is at most \(\eta_i(y-x)\) by the two sign inequalities. At negative centers it is at least this value. The change between a center and its small circle for the other terms is \(O(L\cdot L^{-5})\). Self costs \(O(H)\). The maximum principle on the complement of the positive disks applied to the potential minus \(\eta(y-x)\) gives the upper bound. On negative circles use the negative potential with the zero barrier. The same bounds hold inside the small disks by harmonicity and on returning to the centers modulo self. This is the finite argument of (P4).

Thus on an interval of length at most \(4b\) the bracket in the definition of \(d_i\) changes by at most \(C b\). All changed labels, and all labels with \(d_i\le D_0 H\) at any mesh point there, are contained in one list
\[
                  {\cal A}=\{i:d_i(x_0)\le C_2 b\}                   \tag{C4}
\]
at the left endpoint \(x_0\) of the single or double block. Here \(D_0\) is a sufficiently large fixed constant, say \(400\), and \(C_2\) is fixed large enough. This list has at most \(C_3 b\) members simultaneously on all blocks. In fact by (L9) at each point
\[
  \mathbb E \prod_i(1+w(z_i,d_i))\le \exp(C_0\int w\,dA\,dd)
                        \qquad(w\ge0) .                              \tag{C5}
\]
Use \(w\) the indicator of the mark set, Markov and the union bound, since \(b/H\to\infty\).

**(ii) A bound on self energies.** For each \(i\) in (C4) let \(r_i^*\) be its nearest distance within that list capped at 1 (equal to 1 for a singleton). Then simultaneously on the blocks,
\[
                   \sum_{{\cal A}}\log(1/r_i^*)\le C b\log b .         \tag{C6}
\]
Indeed for \(k\le C_3 b\) use the factorial bound on subsets of size \(k\) with these marks, and exponential Markov with exponent \(\delta=1/4\). By the red-blue argument of [local-law.md](local-law.md), §3, the integral of \(\prod_i (r_i^*)^{-\delta}\) on \(S^k\) is at most \(C^k k^{2\delta k}\) for the subset's own radii. Thus the failure probability per block is bounded, apart from the count event, by
\(\sum_{k\le C_3b}(Cb)^k k^{2\delta k}e^{-\delta C' b\log b}/k!\), sufficient for large \(C'\).

**(iii) Spatially uniform spectral regularity.** At every mesh point, for all disks in a fixed bounded region of radii \(r\in[L^{-10},1]\) and every \(0\le h\le C_2 b\),
\[
                \#\{i:z_i\text{ in disk},\ d_i\le h\}
                                      \le C h r^2+C H .                \tag{C7}
\]
Take dyadic squares of comparable side, round \(h\) up to an integer, and apply (C5) with an indicator. There are polynomially many tests. Cover any disk by a fixed number of squares. Also for charges with \(d_i\le C_2 b\), on fixed compacts and for \(0<r\le1\) simultaneously, writing \(r_*=L^{-10}\),
\[
       \sum_{i:d_i\le C_2b}\log^+\frac{r}{\max(r_*,|z-z_i|)}
                                        \le C b r^2+C H .              \tag{C8}
\]
Indeed the exponential of each summand minus one has area integral at most \(C r^2\). Apply (C5) and exponential Markov on a grid of probes of spacing \(L^{-14}\) and powers of two for \(r\) down to \(r_*\), adding a fixed constant if necessary. The logarithm capped at \(r_*\) is Lipschitz with constant \(1/r_*\). The extension to all \(r\) follows by monotonicity. These bounds use only the factorial estimate, even at very small distances.


## 3. A positive additive reference with uniformly controlled variation

For a single or double block with endpoints \(x,y\) and length \(n\), use the signed changes \(\delta_i\) above, replacing each delta at \(z_i\) by unit probability on a circle of radius \(\rho=J^{-40}\) centered there. Define
\[
          h_I(z)=\eta -{1\over n}\sum_i\delta_i\,G(\text{circle}_i)(z).
                                                                         \tag{C9}
\]
The same definition applies to every union of consecutive blocks. Crucially \(n h_I\) adds exactly over adjacent intervals with mesh endpoints. The following estimates hold for *every* single and double block on the preceding events for large \(L\), and hence for all these unions by averaging,
\[
            h_I\ge c_D>0,\qquad \|h_I\|_{\mathrm{Lip}(D)}\le C_D.       \tag{C10}
\]

Here are the details. The circular mean replaces \(\log|z-z_i|\) by \(\log\max(\rho,|z-z_i|)\) and leaves the reflected term unchanged. For the Lipschitz bound on a block, use a dyadic sum of (C7) for the derivative \(1/r\) from fixed radii down to \(\rho\). After division by \(n\) it costs \(O(1+H/(b\rho))=O(1)\). Values are bounded similarly. To prove the positive gap, first use the much smaller radius \(r_*=L^{-10}\). The potential divided by \(n\) changes from the latter regularization to (C9) by at most \(C(\rho^2+H/b)\) uniformly, by (C8). Thus (C3) also bounds the unsimplified small-circle version of \(h_I\) between \(-C H/n\) and \(\eta+C H/n\). This last statement on the whole compact uses the maximum-principle proof of (C3).

Argue by subsequences of single or double blocks. Their signed change measures divided by \(n\) are bounded, and negative changes have \(d_i(x)\le C H\) by the lower bound in (C3) and the two sign inequalities. Thus the negative part has \(O(H)\) labels by (C7), negligible after division. Any weak limit \(\mu\) of the centered measures is nonnegative with bounded density by (C7). On each compact in \(\mathbb H\) the two regularized versions of \(h_I\) converge to \(U=\eta-G\mu\ge0\). For any fixed truncation of the singular logarithm this follows by weak convergence, then (C8) controls the removed part. One can use the events on a fixed larger compact containing \(D\) and \(S\), since outside it the kernel is regular. At a positive change we have
\[
        d_i(x)\le 2n\,h_I(z_i)+o(n).
\]
In fact the two margins sum to \(2\eta_i n-2\sum_{j\ne i}\delta_jG_{ij}\), self costs \(O(H)\) in the small-circle version and the change of radius is \(o(1)\) after normalization. For an open disk, apply (C7) with the threshold \(2n\sup h_I+o(n)\) there, taking the smaller of this and the available \(C_2 b\) bound on the marks. Pass to the limit, divide by disk area and shrink the disk to conclude \(0\le d\mu/dA\le C U\) a.e. Thus \(0\le\Delta U\le C' U\). The strong minimum principle yields \(U>0\) in \(\mathbb H\), since \(U/\eta\to1\) at infinity. For instance \(U\) has bounded Laplacian locally and the weak strong minimum principle applies, or use the mean inequality for \(U\) with \(\Delta U\le C' U\) starting at any putative zero. A failure of a uniform gap on \(D\) would give a subsequence and limiting point contradicting this strict positivity. This proves (C10).

## 4. Bounds needed inside one block

We now establish the following estimates in each single or double block. One exceptional area \(O(J^{-90})\) in \(D\) is allowed per block, contained in a fixed smaller rectangle \(D'\) with \(S\) in its interior and \(D'\Subset D\). These sets can depend on the data but are common to all perturbations. At all remaining probes, **simultaneously** for all mesh points \(x\le y\) in that block, we have
\[
 \begin{split}
    \log\|E_x(z)\| &=o(s),\\
    g_y(z)-g_x(z)-\eta(y-x)&\le o(s),\\
    g_x(z)-g_y(z)&\le o(s).
 \end{split}                                                           \tag{C11}
\]
Here \(E_x\) is the normalized determinant-one dressing at the mesh point, after dividing each column by its channel Blaschke product, as in the paper's residue identity. The little-oh bounds are deterministic and uniform on the probability events. A bound of size \(O(H)\) would be insufficient for the claimed tolerance.

### 4.1. The two potential inequalities

Smear changed labels for the pair \(x,y\) onto disjoint circles, now taking radii \(b^{-3}r_i^*\) with the nearest distances in the whole list (C4). Write \(U_c\) for their signed Green potential. The variation of the other terms across any one of these circles is \(O(b^{-2})\), by summing \(O(b^{-3})\) per other charge. On each positive circle \(U_c-\eta(y-x)\) is therefore at most \(C(1+\log b+\log(1/r_i^*))\) by the sign inequality at its center, with this bound including self. Likewise on a negative circle for \(-U_c\). Test the Poisson equations with the positive parts
\[
               (U_c-\eta(y-x))_+,\qquad (-U_c)_+ .
\]
Each tested Dirichlet integral is at most \(C b\log b\) by (C6), since only the indicated charges make positive contributions. More explicitly \(-\Delta(U_c-\eta(y-x))\) is \(2\pi\) times the signed circle measure. Integration against the positive part gives its squared gradient integral, and the same proof with opposite signs applies to the other part. The functions vanish on the line and are bounded at infinity by \(O(b/|z|)\) after taking positive parts. Cutoffs at infinity give the identity by passage to the limit, or use compact support of the first positive part when \(y>x\) since \(U_c/\eta\to0\). The functions are continuous, with finite energy at each circle. Poincaré using the zero bottom edge on a rectangle extending down to the real line, and the two-dimensional Sobolev inequality on this fixed rectangle, give \(L^{12}(D)\) norms at most \(C\sqrt{b\log b}\).

Exclude the disks of radius \(b^{-3}\) about the whole list. They have total area \(O(b^{-5})\), and outside them the smearing changes no value. Markov in area and a union bound over \(O(b^2)\) mesh pairs, at threshold \(H/J\), cost at most
\[
           C b^2\left({J\sqrt{b\log b}\over H}\right)^{12}
                              =o(J^{-90}).
\]
On \(D\setminus D'\) there is no exception needed. The positive parts are subharmonic in a fixed neighborhood there, so their pointwise bounds are \(O(\sqrt{b\log b})=o(H/J)\) by the same integral bound. This proves the two potential inequalities.

### 4.2. The matrix and close pole pairs

We detail the tail control since an anomalously close pair at one cut can spoil a naive small-residue argument over all cuts. Put \(R=200J\). With probability tending to one the following hold simultaneously over all mesh points.

1. There are at most \(C H/J\) labels with \(d_i\le R\), and at most \(C H\) with \(d_i\le D_0 H\). Indeed the first factorial estimate gives \((C R)^k/k!\) for at least \(k\) small marks. At \(k=\lceil A H/J\rceil\) its log is \(-(A+o(1))H\). The second bound follows directly from (C5).
2. Among the latter labels at most \(C H/J\) are incident to a pair closer than \(H^{-20}\). To verify, consider the graph of such pairs. If \(k\) vertices are incident, a spanning forest on exactly those \(k\) vertices has at least \(k/2\) edges and no isolated vertices. A union bound over labeled forests and (L9) gives an upper bound
\[
            {(C H)^k\over k!}(k+1)^k (C H^{-40})^{k/2}.
\]
Indeed orient each tree to a root, so each vertex chooses a parent or none. For each tree integrate one free spectral position and then restrict each child to a disk. This also bounds the event for a specified \(k\) without requiring isolation from the other labels. Summing from \(A H/J\) and taking \(A\) large controls all the mesh points.

Remove the labels in items 1 (only those with \(d_i\le R\)) and 2, keeping the remaining residue coefficients unchanged. The retained normalized matrix \(E^0_x\) is close to identity off the excluded disks of §4.1 and away from disks of radius \(L^{-5}\) about **all** \(N\) poles. The latter union costs \(O(L^{-9})\). To check this, use the symmetric residue equations obtained by dividing the unknown residues by a complex square root of their coefficient. The coupling entries then have moduli
\[
         {\sqrt{|c_i c_j|}\over|\alpha_i-\bar\alpha_j|},\qquad
                        |c_i|=2\eta_i e^{-d_i}.
\]
The inhomogeneous vector has entries of modulus \(\sqrt{|c_i|}\); the factors for evaluation at a probe have moduli \(\sqrt{|c_i|}/|z-\alpha_i|\) and their conjugate-point versions. These are also the equations in (L3),(L8) of [local-law.md](local-law.md). Between retained labels with \(d_i,d_j\le D_0 H\) denominators are at least \(H^{-20}\) up to a fixed factor, including self, and the numerator is \(O(e^{-R})\). At the probe the denominators for these labels are at least \(b^{-3}\) up to a fixed factor. The counts are \(O(H)\). For any term involving a larger mark use \(O(L^{-D_0/2})\) for its square root, separation \(L^{-5}\) and the bound \(N=O(L)\) on counts. Thus the coupling Hilbert–Schmidt norm, the data norm and the evaluation row norms are all \(o(1)\). A Neumann series proves the assertion.

By the finite quotient bound proved in the paper, \(\log\|E_x\|\le o(1)+\sum_{\rm removed}G(z,z_i)\). At any one mesh point only \(O(H/J)\) labels are removed. All are in the list (C4). Truncate the direct logarithms at radius \(a=J^{-100}\). The truncated sum costs at most \(C H(1+\log J)/J=o(s)\). The discarded logs for *all* mesh points are bounded by
\[
                  \sum_{i\in{\cal A}}\log^+(a/|z-z_i|).
\]
This has area integral \(O(b a^2)=O(HJ^{-120})\) and is zero outside \(D'\). Excluding its values above \(H/J\) costs \(O(J^{-119})\). This proves the matrix estimate of (C11), including its uniformity on the block.


## 5. Starting the transfer estimate

For a mesh interval \([x,y]\) in the block set \(D_{xy}=\eta(y-x)-g_y+g_x\). For the ideal potential the unnormalized transfer between those points is \(E_y\) times a diagonal matrix times \(E_x^{-1}\). The diagonal entries have moduli \(\exp(\pm D_{xy})\). Thus on the common good spectral set of (C11)
\[
                    \log\|S^{\rm ideal}_{[x,y]}\|=D_{xy}+o(s) .         \tag{C12}
\]
Indeed \(|D_{xy}|=D_{xy}+o(s)\) by (C11), and each normalized matrix and its inverse have the same norm by determinant one. This estimate works also for very short subintervals, and \(D_{xy}\) telescopes. For a single or double block \(I\) the ordered Duhamel expansion of the transfer after perturbation has term with \(j\ge1\) insertions bounded relative to \(\|S^{\rm ideal}_I\|\) by
\[
             \exp((j+1)o(s))\,{(\int_I |e|)^j\over j!}.                \tag{C13}
\]
For detail, in the \(j+1\) intervening transfers retain the maximal mesh intervals and bound the leftover pieces of length at most two per transfer by the exponential of \(\eta\) times length. Where a gap consists entirely of short pieces retain no mesh interval. The missing \(D\) sum between retained intervals is bounded below by \(-(j+1)o(s)\) because each missing part has mesh endpoints and \(D\ge-o(s)\). This and (C12) prove (C13), with constants uniform even for many insertions. The integral is \(O(b e^{-s})\) by (C1). Summing gives \(o(1)\) relative error. The perturbed log obeys (C12) on the block.

For the single and double blocks it follows that
\[
      \left\|{|I|}^{-1}H_I-h_I\right\|_{L^1(D)}
       +\sup_{D\setminus D'}\left|{|I|}^{-1}H_I-h_I\right|
                          \le C J^{-80}.                              \tag{C14}
\]
Use \(s/b=J^{-80-1/2}\). The replacement of point charges by circles in (C9) changes the normalized potentials by \(O(\rho^2)=O(J^{-80})\) in area norm, since the integral of \(\log^+(\rho/|z-z_i|)\) is \(O(\rho^2)\) and there are \(O(b)\) charges. It costs nothing off \(D'\). On the excluded area simply use \(0\le H_I/|I|\le\eta\) and (C10). This proves (C14). The events establishing it have probability tending to one even for the entire set of basic blocks and double blocks, and no property of the chosen perturbation was used beyond the local budget.

## 6. A small exceptional area under doubling

The rest is deterministic. We give the analytic estimate and the matrix estimate explicitly.

**Subharmonic estimate.** Let \(u\) be subharmonic and \(0\le u\le \sup_D\eta\) on \(D\), and \(h\) have a fixed Lipschitz bound there. If
\(\|u-h\|_{L^1(D)}\le J^{-32}\), then for any fixed \(\tau>0\)
\[
             |\{z\in D': |u-h|>\tau\}|
                              \le C_\tau \exp(-c_\tau J^4).            \tag{C15}
\]
Indeed cover \(D'\) by \(O(r^{-2})\) disks of radius \(r=J^{-4}\) whose quadruples lie in \(D\). On a quadrupled disk the area **average** of \(|u-h(z_{\rm center})|\) is \(O(r+J^{-32}/r^2)=O(r)\). Rescale to a disk of radius 4 and subtract that constant. The subharmonic function \(v\) now has \(L^1\) norm \(O(r)\). The positive measure \(\Delta v/(2\pi)\) has mass \(m_0=O(r)\) in radius 3 by a smooth cutoff. Subtract its log potential with kernel \(\log(|z-w|/8)\) on that disk. The potential has \(O(r)\) integrated absolute value, so the harmonic remainder is \(O(r)\) uniformly on the unit disk. For \(m_0>0\) the exponential of the negative potential divided by \(m_0\) has bounded integral on the unit disk, by Jensen for the normalized measure and integrability of \(8/|z-w|\). When \(m_0=0\) there is no such potential. The bound on the negative tail and the harmonic upper bound give (C15) after covering, since \(h\) varies only \(O(r)\). This argument is used for each interval separately. A union bound over all spatial blocks at the large scales is neither taken nor needed.

**Four matrices.** For neighboring intervals \(A,B\) in spatial order let
\[
             d(A,B)=H_A+H_B-H_{AB}\ge0 .
\]
Here \(AB\) denotes their concatenation with transfer \(S_B S_A\). Take four consecutive intervals \(A,B,C_4,D_4\), each of length \(n\), writing \(C_4,D_4\) to avoid conflict with the rectangle or constants. Suppose \(H_B,H_{C_4}\ge c n\) and \(d(A,B),d(B,C_4),d(C_4,D_4)\le\tau_0 n\) with \(0<\tau_0<c/4\). Then
\[
       |d(AB,C_4 D_4)-d(B,C_4)|\le C e^{-c n}                        \tag{C16}
\]
for sufficiently large \(n\). For proof replace each of the middle matrices by its leading singular rank-one part. The relative error in each single matrix is at most \(e^{-2c n}\) by determinant one. Each of the three pair norms relative to the product of its factors has an additive error \(O(e^{-2c n})\), and so does the analogously normalized fourfold product norm. With the rank-one replacements the fourfold normalized norm is the product of the three normalized pair norms, by multiplying the rank-one factors. That product before replacement is at least \(e^{-3\tau_0 n}\). Passing to logarithms proves (C16).

## 7. Induction to the whole train

For \(n=2^j n_0\) let \(E_j\) be the maximum over intervals of length \(n\) starting at *any* basic block edge and fitting in the record, of
\[
          \|H_I/n-h_I\|_{L^1(D)}
                   +\sup_{D\setminus D'}|H_I/n-h_I|.
\]
Let \(D_j\) be the analogous maximum of the area norm plus exterior supremum of \(d(A,B)/n\) over consecutive pairs of length \(n\) each. By exact additivity of the references, \(E_0,E_1,D_0^{\rm join}=O(J^{-80})\), where \(D_0^{\rm join}\) denotes \(D_j\) at \(j=0\) (distinct from the fixed cutoff constant in §2). Moreover
\[
              E_{j+1}\le E_j+\tfrac12 D_j.                             \tag{C17}
\]
Suppose \(E_j,E_{j+1}\le J^{-32}\). In any four-block comparison at scale \(j\), use (C15) for the four single and three overlapping double intervals at those scales. Outside the resulting exceptional area the hypotheses of (C16) hold, choosing \(c=c_D/2\) and the tolerance in (C15) sufficiently small compared with \(c_D\). Indeed single growth is within this tolerance of a reference at least \(c_D\), and the double-block normalized errors and additivity give the small pair losses. Off \(D'\) these estimates hold everywhere. On the exceptional set use the deterministic \(O_D(n)\) bound for both losses from \(0\le H_I\le\eta |I|\). Consequently
\[
          D_{j+1}\le \tfrac12 D_j+
                 C\left(\exp(-c' J^4)+\exp(-c n_0)\right)               \tag{C18}
\]
whenever the larger pair exists. The supremum over intervals is taken **after** the integral bound on each comparison.

There are \(O(H)=O(e^J)\) scales, so the sum of the additive errors in (C18) is \(o(J^{-80})\). Iterating (C18) and summing the geometric bound in (C17) keep every \(E_j=O(J^{-80})\), closing the induction for large \(L\). In particular the last interval is the entire record. Its reference equals \(\eta\) minus the difference of the regularized \(g\)'s at the extreme ends divided by \(|I_*|\).

At those ends the actual maximizing signs are all minus and all plus respectively with probability tending to one. One direct verification uses the positive reference margins \(cL\) proved in §1. Reversing any subset loses at least their sum, since the pair term in the flip cost (L7)–(L9) is nonnegative when the reference signs agree. Thus the difference is the entire empirical potential regularized at \(\rho\). Its difference from the unsmoothed one after division by \(L\) is \(O(\rho^2)\) in area, and the latter converges to \(Gm\) by the law of large numbers (or integrate the pointwise variance bound). This proves (C2) and hence the theorem.

**Why the iteration is needed.** Local growth estimates by themselves only bound the largest singular value from above on a longer record. Near-cancellation at a single join could lose the entire exponential gain. The subharmonic estimate controls such joins in area when the shorter records are already close to a uniformly regular, strictly positive reference. The four-matrix relation makes the loss per unit length decrease under doubling except on this small area. This is a sufficient tolerance for measured leading behavior, with no exponent claim for the most damaging possible perturbation.

