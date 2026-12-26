# A bound on angular transport and the role of backscattering

**Proved.** In dimensions two and three the time evolution on a single sign admits a uniform bound on motion between transverse momentum cells, (T1) below. The cost is proportional to \(e^2 S/h\) up to logarithms, where \(S\) is the time and \(h\) the cell size. This gives the following additional result in 3D, both for the scalar operator and for Maxwell. Use
\[
 D(q)=\min(1,\max(e,\,||q|-2|)),\quad
 k(D)=D^{-1/4}+e^{2/3}/D,\quad
 N=\left(1+\sum_q |V_q|^2 k(D(q))^2\right)^{1/2}.
\]
Then
\[
         w\le 2^{1000}\ell^{36} e^2 N,\qquad
                     \ell=\log_2(2/e).                          \tag{T0}
\]
In particular, if the normalized Fourier coefficients vanish whenever \(||q|-2|<\sigma_0\), \(0<\sigma_0\le1\), one can use \(N\le 1+\sigma_0^{-1/4}+e^{2/3}/\sigma_0\). There is **no restriction on slow frequencies** here. As usual \(w\) is the relative width of the particular gap, \(e\) is the normalized contrast and the frequencies are in the coordinates of (1). This complements the [estimate depending on slow frequencies](frequency.md). The proof uses short time averaging from that argument, and closes a simultaneous estimate over all grid sizes by unitarity.

All statements in §§1–8 are **proved**. We use the traces, time recursion, contour and graph estimates in [the main proof](uniform.md). This argument does not require the comparison on extended periodic copies in that proof.

## 1. One sign and the unknown bound

Assume \(e<2^{-400}\). Take transverse dimension \(n=1\) or 2, with the scalar frame for \(n=1\). The variables \(p,z,q=(u,v),p'=p+u,d,G,M_\sigma\) have the meanings of the main proof. Work on the disk \(D\) of radius .81 centered at \(b\), with \(b\) uniform on \([-.005,.005]^n\), taking a disk to mean an interval in dimension one. Take no restriction on \(z\). Set
\[
 B=P_D M_\sigma^* V M_\sigma P_D,\quad H_f=z-\sigma d,\quad
 H=H_f-\sigma e B,\qquad U(s)=\exp(is H_f)\exp(-is H).
\]
Here and in §§1–6 we fix one sign \(\sigma\) and \(\|V\|_\infty\le1\). For an independent uniform translation of a transverse cube grid of side \(0<h\le1\), let \(B^d\) be the block diagonal in the grid, \(B^o=B-B^d\), and use \(H_h,U_h\) defined with \(B^d\). We claim
\[
   \mathbb E\|U_h(S)-U(S)\|_2^2
        \le 2^{500}\ell^{16} e^2 S/h,\qquad 0<S\le T_0=2^{-100}e^{-2}.
                                                                    \tag{T1}
\]
The norms in the time estimates use the transverse trace \(\tau\), including sums over polarizations, as in (P4). The corresponding claim holds with \(h=1\) for the coarse partition separating one or two actual sectors of a given sign from the rest of the disk, with the independent angular grid of §1 of the main proof. We use this partition in 3D. It is enough to describe its pieces by \(I_i,I_j\) and their complement, also for transverse points outside the disk. Within D the prescription is unchanged.

Let \(\mathfrak A\) be the supremum over the cube grids, meaning the supremum over their side lengths, and \(S\le T_0\), of
\[
          \left(\frac{h}{e^2 S}\mathbb E\|U_h(S)-U(S)\|_2^2\right)^{1/2}.
\]
The sup is finite a priori by the direct bound \(2e S\) in operator norm and \(\tau(P_D)\le6\). In particular it is legitimate to use \(\mathfrak A\) to estimate a quantity needed to bound it. The coarse partitions are not in this supremum.

Call the chosen partition, of either type, the target partition. Its labels at points of \(|p|\le.86\) can change under displacement \(\le Q\) only on a random set of probability at most \(2^{18} Q/h\) at each point, including the union of the two relevant sectors. This follows from §1 of the main proof or the two coordinate shifts in the cube grid. We use the target boundaries independently of the outer disk. For the outer disk alone the probability of being within \(Q\) of the boundary is at most \(2^{16}Q\). For \(Q<2^{-16}\) at least one coordinate of \(p-b\) has magnitude above .5 on the boundary neighborhood. Slice the center box in such a coordinate on its two signs. The radius varies with derivative of magnitude at least .5 there. For larger \(Q\) use probability one.

For a signal \(F\) let \(Y(S)[F]=\int_0^S \exp(isH) F\exp(-isH)\,ds\), and \(Y^0\) the corresponding integral for \(H_f\). The main step will be a splitting for \(Y(S)[B^o]\) with
\[
 \mathbb E\|Y_2\|_2^2\le 2^{160}\ell^6 S/h,\qquad
 \mathbb E\|Y_1\|_1\le 2^{210}\ell^6(1+\mathfrak A)e S/h .         \tag{T2}
\]
The linear dependence on \(\mathfrak A\) is important.

## 2. A short-time comparison for the crossing signal

Use transverse transfer groups starting with \(|u|\le e\), then doubling, stopping at the first width at least 1 and including the rest in this last group. We use \(R=1\) for this last width and include all remaining transfers of length above the preceding width (at least \(1/2\)). Thus there are at most \(2\ell\) groups, and except for the bottom, \(R/2\le|u|\le 2R\) on the support in the disk. Put \(F\) equal to the target crossing part of one such group of \(B\). We can first work with finite Fourier polynomials. For general \(V\) all statements about these grouped signals hold in the square-sum kernel space by (P7), or by passage using the bounded Fejér approximation. In particular a transfer mask only deletes entries in the instantaneous squared norm. No uniform operator bound for a sharp group is needed.

For \(0<S\le\min(R^{-2},T_0)\) we have
\[
 \mathbb E\|Y^0(S)[F]\|_2^2\le 2^{56} S/h,\qquad
 \mathbb E\|Y(S)[F]-Y^0(S)[F]\|_1\le 2^{110}\ell^3 e S/h .        \tag{T3}
\]
The estimates include the entire bottom group through \(T_0\). In the first, for each transfer the averaged crossing factor is at most \(2^{18}|u|/h\), cancelling the \(1/|u|\) from the integral along the detuning slope, as in (S8). The term \(u=0\) cannot cross. At lengths \(S\le1\) also use the direct integral equation for the second bound.

We detail the commutators for the longer lengths in (T3). Take free integrals \(B_I,F_K\) on two subintervals inside an interval of length \(1\le s\le S\). These are the integrated free conjugates, with \(B\) the full potential compression on \(D\). The argument of (R5) gives
\[
       \mathbb E\|[B_I,B_K]\|_1\le2^{90}\ell s^{3/2},\qquad
       \mathbb E\|[B_I,F_K]\|_1\le2^{96}\ell s/h .                \tag{T4}
\]
For the first, the only edge to insert is the outer disk, with the probability just proved. The Taylor argument of (S8) uses its containment in \(|p|<.82\). The same estimates in one dimension follow either by restriction or the one-coordinate expansion. For clarity in the second estimate, split both free integrals in groups doubling from \(1/s\) through the first width above 1.8, assigning smaller lengths to the first group and keeping the original transfer mask in the second signal. Call the group lengths \(Q,R'\), respectively. The restricted signal has \(R'\le4/\sqrt s\), since \(s\le R^{-2}\). For a pair \(Q\ge R'\) take both products directly. A target crossing at the signal puts the intermediate momentum within \(R'\) of a target boundary. Inserting this projection in both products gives expected cost at most \(2^{65}(s/h)\sqrt{R'/Q}\) times the two group masses by (S8). For \(Q<R'\), use first the diagonal part of the \(Q\) group in the target partition. Its commutator with the crossing signal is the crossing part of the commutator against the whole masked second group. The corrections when replacing this diagonal first factor by the unrestricted group on the larger disk cost at most \(2^{67}(s/h)\sqrt{Q/R'}\) times the masses. Indeed the intermediate point is within \(Q\) of the outer boundary or a target edge, as in Part II §4.3. The full commutator costs at most \(2^{60}s^{3/2}\) times the masses by (R6), with extra factor \(2^{21}R'/h\) on taking the crossing part. This last factor follows by projecting the intermediate point of every product of the expansion onto the \(2R'\)-neighborhood of the target boundaries. The unrestricted factors in (S8) are independent of them. Finally the product of two crossing parts costs at most \(2^{60}s/h\) times the masses directly in mean square on the two factors. Sum over at most \(4\ell\) groups on each side by Cauchy–Schwarz on their masses to prove (T4).

Write \(Z_I=\exp(i\sigma e B_I)\). By the first recursion in §4 of the main proof the expected squared error of \(U_I\) from \(Z_I\) at length \(s\) is at most \(2^{96}\ell e^2 s^{3/2}\). Both of these matrices are independent of the target partition. In the second recursion of that section the products of \(U_I-Z_I\) or its adjoint with an integrated crossing signal have an intermediate projection within \(2R\) of a target boundary. Thus the expected square for the first factor gains \(2^{19}R/h\), on either side. With the free squared bound of (T3) for the other factor, the resulting first-norm cost is at most
\[
              2^{90}\ell\, e\,s^{5/4}\sqrt R/h
                     \le2^{90}\ell\, e\,s/h .
\]
Here one uses the original mask's support even if it is within the bottom group of the shorter time. Together with the second commutator of (T4) this is sufficient for the second recursion. The direct bound at lengths at most one costs at most \(2^{10}e s^2\) there. Summing the at most \(4\ell\) levels proves (T3).

## 3. A second, independent grid

It remains to handle \(R^{-2}<S\le T_0\), so \(R>2^{50}e\). Put \(L=R^{-2}\). By (F11) on the full sign with conjugation by \(H\), we can replace \(Y(S)[F]\) by
\[
        Y(S)[F'],\qquad F'=Y^0(L)[F]/L=m_L(\Delta) F
\]
at squared cost at most \(2^{58} S/h\) and first cost at most \(2^{113}\ell^3 e S/h\), using (T3) on the short intervals. The detuning is \(\Delta=v-\sigma d(p')+\sigma d(p)\).

Use now a **second** transverse cube grid of side \(a=2^{-24}R\) with an independent uniform translation. Denote by \(Y^a\) the conjugation integral with generator \(H_a\) from this grid. We show
\[
        \mathbb E\|Y^a(s)[F']\|_2^2
                           \le 2^{150}\ell^2 s/h,\qquad 0<s\le S.
                                                                    \tag{T5}
\]
Moreover every row and column of this integral lies within \(4R\) of a target boundary. Indeed these support constraints hold with \(2R\) before integration and \(H_a\) preserves each cube.

Here are details of the averaging, including the moving sharp indicators. Write the shift of the second grid as \(y\in[-a/2,a/2]^n\), and translate the base variable of the kernel by \(y\). In the integral over disk centers make the change \(b=b_0+y\). The new center \(b_0\) can be integrated over \([-.006,.006]^n\) to obtain an upper bound on nonnegative integrals, with normalized measure and factor at most two. The kernel domain in the new variables is independent of \(y\), including for cubes cut by the outer disk. The target boundaries are drawn independently in the original coordinates.

On each pair of the second grid's cubes which can meet the transfer mask, use the direction of the detuning derivative at the two centers for the coordinate \(x\) of \(y\), keeping any remaining coordinate within \([-a,a]\). Its magnitude at the centers is at least \(R/3\), since \(|u|\ge R/2\) and \(p/d(p)\) has derivative bounded below by the identity. This remains a fixed direction for the pair. As in §7.1 of the main proof, on the complex disk \(|x|\le2a\) the real part of the derivative of the kernel generator is at least \(R/8\). The change of the free derivative is bounded by \(32\cdot10a\) and the perturbation costs at most \(2^{13}e\). All shifted arguments have norm less than .84. For \(n=1\) there is no remaining coordinate. By the fixed-vector contour argument there, for the time-integral operator \(P_s(x)\) on this kernel pair and any fixed \(Z\),
\[
                 \int_{-a}^a\|P_s(x)Z\|_2^2\,dx
                        \le2^{12}(s/R)\|Z\|_2^2.                \tag{T6}
\]
The pair includes all transfer labels on its domain. The masks and cutoffs under consideration belong to the source.

Write \(\Delta_0\) for the free detuning at \(y=0\) in the translated coordinates,
\(m_0=\min(1,R^2/|\Delta_0|)\). Let \(\mu\) be the integral over untranslated inputs for the cube pair of the sum of \(|V_q|^2 m_0^2\) for transfers in the mask into the other cube. By slicing along \(u\), since \(\int\min(1,R^4/y'^2)\,dy'=4R^2\),
\[
                              \sum_{\rm pairs}\mu\le2^6 R .       \tag{T7}
\]
Indeed the slope is at least \(R/2\) and perpendicular measure at most two. These cube-pair domains do not overlap for a fixed transfer. On the real shift rectangle the change in detuning is at most \(32\cdot2R\cdot2a\le R^2/16\). As in (F12), the source before the target mask has entries of norm at most \(2^5 |V_q| m_0\), with shift derivative at most \(2^{15}|V_q| m_0/R\). Here the derivative of \(m_L\) is bounded using \(L\min(1,2/(L|\Delta|))\).

For \(Z(x)\) the actual shifted source, with the mask, expectation in the target partition alone gives
\[
 \mathbb E_{\rm target}\|Z(x)\|_2^2 \le 2^{40}(R/h)\mu,\qquad
 \mathbb E_{\rm target}\|Z(x)-Z(x')\|_2^2
                      \le2^{56}(|x-x'|/h)\mu .                 \tag{T8}
\]
In the first estimate a crossing requires an edge within \(2R\). A change of the zero-one mask in the second requires a target edge within \(|x-x'|\) of one of the two points. The derivative term squared uses the first crossing probability and \(|x-x'|\le R\).

Approximate \(Z(x)\) by its values at left endpoints on \(2^j\) equal intervals of \([-a,a]\), \(j=0,\ldots,J_0\) where \(J_0=\lceil 8\ell\rceil\). Apply (T6) on each subinterval to the constant initial step and to the successive differences of steps. For a difference at level \(j\ge1\), sum the bounds in (T8) over its steps using total displacement at most \(4a\). This gives an expected integral of the square after applying \(P_s(x)\) of at most \(2^{70}(s/R)(R/h)\mu\) per level, including level zero. For the residual use \(\|P_s(x)\|\le s\) and (T8), giving at most \(2^{58}s^2 a^2 2^{-J_0}\mu/h\), covered by the same bound since \(s\le e^{-2}\). Cauchy–Schwarz on the levels, integration in the remaining coordinate if present, division by \(a^n\) and the center enlargement bound the expected squared cost for this pair by \(2^{84}\ell^2 s\mu/(a h)\). Sum (T7) to obtain (T5). The proof does not require differentiating a translated sharp indicator.

## 4. Closing the simultaneous estimate

Compare \(Y(S)[F']\) and \(Y^a(S)[F']\) by the two-unitary splitting of (S14)–(S15), using the full unitaries on one side of the comparison and the unitaries of the second grid on the other. At a half-length \(s\), the comparison error in an endpoint multiplier has expected square at most \(\mathfrak A^2 e^2 s/a\). In its product with the integrated second-grid signal, insert the projection onto the \(4R\)-neighborhood of the target boundaries using the support after (T5). This error is independent of the target. Hence the expected square at that endpoint is at most
\[
           2^{20}(R/h)\mathfrak A^2 e^2 s/a.
\]
Use (T5) on the other factor, including the target in the expectation and applying Cauchy–Schwarz. The extra first-norm cost per split from both endpoints is at most \(2^{100}\ell\mathfrak A e s/h\). At lengths below one the direct comparison costs at most \(2^{10}e s^2\) by the instantaneous second norm, which is at most 4 by the entry bounds. Sum at most \(4\ell\) levels. Together with (T3) and §3 this gives (T2) after summing the at most \(2\ell\) masks. Here the second-norm terms are added by the root mean square triangle inequality. Independence of the two grids is essential. The angular restriction of the endpoint error uses the first grid, and the estimate defining \(\mathfrak A\) uses the second.

We spell out the closure. Use the relative unitary
\[
        W(s)=\exp(is H)\exp(-is H_h).
\]
Its potential in the interaction representation is \(-\sigma e\) times the conjugates of \(B^o\) by \(\exp(isH)\). For an increment \(W_I\) let \(B_I^o\) now denote the integral of those conjugates on \(I\), so \(D_I=W_I-1+i\sigma e B_I^o\) satisfies the recursion (F15) with a minus sign in the last term. Since \(B_I^o\) is self-adjoint, \(\|W_I-1\|_2^2=-2\operatorname{Re}\tau(D_I)\). Also \(\|W_I-1\|_2=\|U_h(s)-U(s)\|_2\) for \(s=|I|\) by unitary invariance. For a cube target this last difference has expected square at most \(\mathfrak A^2 e^2 s/h\) by definition. At a split with half-length \(s\), (T2) and Cauchy–Schwarz thus bound the additional first-norm cost by
\[
  2^{80}\ell^3\mathfrak A e^2s/h+
          2^{211}\ell^6(1+\mathfrak A)e^2s/h .
\]
For the leaves of length at most one the direct bound on \(\|D_I\|_1\) is \(2^{10}e^2 s^2\). Sum over the levels, multiply by two and take the supremum to get
\[
                    \mathfrak A^2\le 2^{218}\ell^7(1+\mathfrak A).
\]
This gives \(\mathfrak A\le2^{220}\ell^7\). For a coarse target the estimate (T2) has already been proved with this same cube-grid \(\mathfrak A\), since the second grid was always a cube grid. Use the same recursion with \(\mathfrak A\) replaced **only in the first term of the split cost** by the a priori finite supremum for the coarse target. This gives, denoting the latter by \(A_c\),
\[
                A_c^2\le2^{218}\ell^7(1+\mathfrak A+A_c)
                 \quad\Longrightarrow\quad A_c\le2^{223}\ell^7 .
\]
This proves (T1) for both targets. There is no ordering of the physical periods or grid sizes in the argument.

## 5. Same-sign sector interactions

We switch to the three-dimensional problem with the sector notation of (S4). Write
\[
                 t=2^{980}\ell^{36}e^2 N.
\]
If \(t\ge e\), (T0) follows from (1), so \(t<e\) and \(e<2^{-980}\). As in (R4) use absolute spectral windows of widths \(a,b\) for \(L_i,L_j\), with \(\lambda_0=\max(a,b)\ge t\), and take \(T=1/(4\lambda_0)\le T_0\). The weighted costs of integral pieces \(Y_2,Y_1\) are bounded by \(32e^2\mathbb E\|Y_2\|_2^2/(\lambda_0 T^2)\) and \(8e\mathbb E\|Y_1\|_1/T\), respectively.

For a pair \(i\ne j\) with the same sign, use the coarse target in §1. Put \(F=B^o\), using the entire potential, and let \(Y^c\) use \(H_h\) for that target. Then
\[
  Y^c(S)[F]=Y_2+Y_1,\quad
  \mathbb E\|Y_2\|_2^2\le2^{170}\ell^6 S,\qquad
  \mathbb E\|Y_1\|_1\le2^{450}\ell^{16} eS,\qquad S\le T_0 .      \tag{T9}
\]
Indeed use the full integral in (T2), and compare the two evolutions by (S14)–(S15) on the entire disk. At each split of half-length \(s\), for the second-norm piece of the middle integral of the full evolution the endpoint changes cost at most \(2^{331}\ell^{11} e s\) in expected first norm by (T1), (T2) and Cauchy–Schwarz. For the first-norm piece take the difference of the entire left-and-right unitary conjugations, at cost at most twice the first norm. This costs at most \(2^{211}\ell^6(1+\mathfrak A)e s\) by unitarity. Lengths below one use the direct \(2^{10}e s^2\) bound. Sum over the at most \(4\ell\) levels and use \(\mathfrak A\le2^{220}\ell^7\) to obtain (T9). Compression at the endpoints now gives the desired sector integral since the coarse model restricted to these pieces is the actual one in each sector. In particular all the weighted blocks for equal signs cost at most \(2^{455}\ell^{16} e^2\) each, even with no information on \(N\).

## 6. Opposite signs

Use the two signed models \(H_i,H_j\) in (R3)–(R4). Set \(r=e^{2/3}\). In the signal \(M_i^* V M_j\) group the transfers by \(D(q)\) in the same way as §2, with first group \(D(q)=e\), next through \(2e\), then \(4e\), and so on, again assigning width 1 to the last. Call the width \(D\) and put \(\nu^2=\sum_{\rm group}|V_q|^2\). Then \(k(D)\nu\le N\) and there are at most \(2\ell\) groups. Only the signal is grouped, and all evolutions still use the full potential. Within a group use the bottom and nonbottom angular cutoffs of §3 of the main proof with bottom \(\phi_0=r\), in \(|p'+p|\).

### 6.1. A nonbottom band

For each \(\phi=2^j r,\ j\ge1\), through the first \(\phi\ge2\), use square side \(a'=2^{-24}\phi\) with an independent uniform translation, on the disk of §1. Use the same grid for the two signs. Take \(X\) to be the band signal on the disk **without** the sector restrictions and with the chosen transfer group. Let \(Q_i,Q_j\) restrict to the unions of the fine squares meeting \(I_i,I_j\). Write \(Y^{a'}(S)[X]\) for the integral of \(\exp(isH_{a',\sigma})X\exp(-isH_{a',\rho})\) for the two fine generators. Then
\[
       \left(\mathbb E\|Q_i Y^{a'}(S)[X] Q_j\|_2^2\right)^{1/2}
                     \le 2^{65}\nu\min(\sqrt S,S\phi).          \tag{T10}
\]
The second bound uses \(|2p+u|\le2\phi\) and unitarity. For the first, here is the direct counterpart of (R21) for sharp squares. Take all square pairs that could meet the sector and band conditions for some translation in the shift square. Their centers before translation are within \(2a'\) of the sector sets, and their sums have length in \([\phi/3,3\phi]\). All these squares lie strictly inside the disk. Denote by \(M\) the integral over untranslated input points and transfers carrying them to the other square, of \(|V_q|^2\) in the selected transfer group. An additional fixed zero-one mask is allowed. The squared cost averaged in the common shift, for this pair alone, is at most
\[
                            2^{50} S M/(a'\phi).                  \tag{S12}
\]
Indeed translate the momentum coordinates with the squares, making all restrictions fixed in the kernel Hilbert space, just as for (T5). In the direction of the center velocity difference, of length at least \(\phi/3\), the derivative of the kernel generator has real part at least \(\phi/8\) on the complex disk of radius \(2a'\), since its change from the free center value costs at most \(32\cdot10a'+2^{13}e\). Apply the fixed-vector calculation in §7.1 of the main proof with \(h=a'\) and the same moving-vector argument. The two source bounds are \(2^5\sqrt M,\ 2^{12}\sqrt M/\phi\). The result is at most \(2^{11}S/(a'\phi)\) times \(2(2\cdot 2^{10}+4(a')^2 2^{24}/\phi^2)M\), giving (S12). For each transfer all eligible untranslated pairs have \(|2p+u|\le4\phi\), and \(\sum M\le4\pi\phi^2\nu^2\), proving the first bound. The disk center does not enter.

For \(D>e\) and \(\phi\le2^{-8}\sqrt D\), there is a further bound
\[
       \left(\mathbb E\|Q_i Y^{a'}(S)[X] Q_j\|_2^2\right)^{1/2}
                     \le 2^{86}\nu\,(\phi+e\sqrt S)/D .          \tag{T11}
\]
To see this, consider any contributing square pair in the contour calculation for (S12), under any real translation in its enclosing rectangle. Its arguments satisfy \(|p+p'|\le4\phi\). The sum of the unit directions \(\omega_\sigma(p'),\omega_\rho(p)\) has length at most \(2|p+p'|\) by oddness between the signs and the Lipschitz bound on the graph there. Thus their chord length \(l\) satisfies
\[
                   0\le 2-l\le 2|p+p'|^2\le32\phi^2 .
\]
Indeed \(4-l^2\) is the squared length of the sum. The vector \(q=(u,v)\) differs from this chord vector by \((0,\Delta)\) with \(\Delta\) as in (S4). Each transfer in this group has \(||q|-2|\ge D/2\), so \(|\Delta|\ge D/4\).

On the square pair let \(Z=X/\Delta\) on the signal support and zero elsewhere. In the kernel space (P7), write the generator \(\mathcal D=\Delta+ e K\), where the bounded operator \(K\) is the sum of the signed left and right potential actions, \(\|K\|\le2\). The integral equals
\[
       \frac{\exp(iS\mathcal D)-1}{i}\, Z
             -e\int_0^S\exp(is\mathcal D)KZ\,ds.                 \tag{T12}
\]
There is no domain issue since \(\Delta Z=X\) is square summable. Under the real shifts of (S12) the derivative of \(\Delta\) along the diameter has magnitude at most \(32|p+p'|\le128\phi\). Thus the two source bounds for \(Z\) are \(2^7\sqrt M/D\) and \(2^{17}\sqrt M/(\phi D)\), by the shift derivative bound on \(X\) in (S12) and \(\phi^2\le2^{-16}D\). These estimates hold on the whole pair with fixed transfer mask. For \(KZ\) one can take \(2^8\sqrt M/D\) and \(2^{22}\sqrt M/(\phi D)\), since \(\|K'\|\le2^{13}\). The support of \(KZ\) in the reciprocal labels may have changed, but it remains in that square pair. The fixed-vector contour estimate and its moving-source version in (S12) need only these two norm bounds, giving a squared estimate of at most \(2^{80}S M/(a'\phi D^2)\) for the integral in the last term before multiplication by \(e\). Sum the masses as for (T10). The first term has second norm at most \(2\|Z\|_2\), so the two terms give (T11).

Compare this fine integral to the coarse one at its endpoints on \(I_i,I_j\), exactly as in (S15). The expected square of an endpoint error of half-length \(s\) is at most \(2^{530}\ell^{16}e^2 s/\phi\), by the triangle inequality with (T1) for the two different grids. Use the compressed fine integral at time \(T\) in the second-norm term. Its weighted squared cost is at most \(2^{140}e^2\nu^2\) by (T10) and (R4). For the comparison in the first norm, a split with half-length \(s\) costs in expectation at most
\[
                 2^{354}\ell^8 e s\nu \, k(D).                  \tag{T13}
\]
Indeed in the range of (T11) the two estimates give the factor
\[
      \frac1{\sqrt\phi}
         \min\left(\phi\sqrt s,\frac{\phi/\sqrt s+e}{D}\right)
       \le \frac{\sqrt\phi}{\sqrt D}+\frac{e}{D\sqrt\phi}
       \le D^{-1/4}+r/D .
\]
For the first inequality use the geometric mean on the two terms not involving \(e\). Outside this range, (T10) gives \(1/\sqrt\phi\le16 D^{-1/4}\) for \(\phi>2^{-8}\sqrt D\). If \(D=e\), simply use \(1/\sqrt\phi\le1/\sqrt r=r/e\). The displayed prefactor includes the two endpoints. On intervals of length at most one use direct comparison with cost at most \(2^{10}e s^2\nu\). Sum over the at most \(4\ell\) levels and multiply by \(8e/T\) as in (R4). The resulting first-norm cost is at most \(2^{362}\ell^9 e^2 N\) per band and window pair.

### 6.2. The bottom

For the bottom angular cutoff the instantaneous signal restricted to the two sectors has second norm at most \(4r\nu\) by its area. When \(D=e\) use the whole integral in the second norm at time \(T\). Its weighted squared cost is at most
\[
       2^9 e^2 r^2\nu^2/t \le 2^9 e^2 N ,
\]
because \(t\ge e^2 N,\ N\ge(r/e)\nu\). This is the only group in which the trivial bound at small spectral widths is used.

For \(D>e\), apply the chord argument of §6.1, since \(r\le 2^{-8}\sqrt e\), this time to the true sector signal and generators. Use (T12) directly, so \(\|Z\|_2\le16 r\nu/D\). For \(\lambda_0\ge D\), just keep the trivial time integral in the second norm, costing at most \(2^9 e^2 r^2\nu^2/D\le 2^9 e^2\) in weighted square. For \(\lambda_0<D\), use the first term of (T12) in the second norm, costing at most \(2^{20} e^2 r^2\nu^2\lambda_0/D^2\le2^{20} e^2\). Use the last term in the first norm, without any further contour estimate. Its first norm costs at most \(2^8 e T r\nu/D\) by Cauchy–Schwarz on the finite trace of the sectors. After multiplication by \(8e/T\) this is at most \(2^{11} e^2 N\). This completes the opposite-sign estimates.

## 7. Counts and the gap

Summing the estimates, the cylindrical interaction in (R2) has the same tail bound \(4e/\sqrt t\), with expected squared and first costs each at most \(2^{480}\ell^{24}e^2N\). Indeed there are at most \((4\ell)^4\) terms from transfer groups, angular bands and the two window indices. Sum the roots of the squared costs and the first costs. The equal-sign bound in §5 already fits in this budget.

Apply (S18) with this \(t\), and use the graph comparison in §11 of the main proof. For detail, since \(e/\sqrt t\le2^{-490}\ell^{-18}\), truncation of the diagonal comparison at \(\eta_1=2^{-80}\ell^{-2}\) costs integrated rank at most \(2^{264}\ell^{14}e^2\). The cross interaction, including (S18) and singular truncation at \(\eta_2=2^{-100}\), costs expected rank at most \(2^{694}\ell^{24} e^2N\) using \(64\eta_2^{-2}\) for the squared terms and \(8\eta_2^{-1}\) for first terms. The graph maps have norm at most \(2^{10}\) modulo rank costing \(2\ell\) times the diagonal bound each. Summed over at most \(2^{54}\) ordered pairs, the norm of the small parts is at most \(2^{-26}\) and the expected rank at most \(t/8\). The diagonal trial count loses at most \(2^{27}(2^{22}t^2+2^{264}\ell^{14}e^2)<t\), just as in (S21). Hence (P17), (S3) and (1) give \(w\le2^{10}t\), proving (T0).

## 8. Checks, implications and limits

**Proved.** Since \(k(D)\le 2D^{-1/3}\) for \(D\ge e\), one can also bound \(N\) by \(\big(1+4\sum_q |V_q|^2 D(q)^{-2/3}\big)^{1/2}\). Thus a uniform bound on this weighted mass gives a square estimate up to logarithms, even without a fixed excluded annulus. In combination with (F1) this imposes two separate requirements on examples seeking a larger gap.

**Numerical.** The script check_transport.py with stored output tests support near the first grid, the independent projection gain, a moving discontinuous vector in the contour bound, the recursion and closure, the chord and integration-by-parts formulas, and the frequency budgets. An early test incorrectly applied the last, \(D=e\), small-window estimate to arbitrary \(D\) and failed. It now checks that estimate for \(D=e\) and the separate endpoint bounds for \(D>e\). See also the checks for the referenced results.

**Heuristic / failed approaches.** Using just the time \(S\) in a direct perturbative comparison brings in \(eS\). Estimating a change to grid size \(R\) before using the support of the second-grid integral loses the factor \(R/h\) in §4. The argument still allows large contributions from transfers at distance at most \(e\) from the sphere of radius two. In particular the result does not settle the square law.

**Sources.** As before only the operator prerequisites cited in Part I are used from outside, in addition to the proofs in the linked parts.
