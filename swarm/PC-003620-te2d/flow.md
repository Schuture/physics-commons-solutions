# Deterministic spectral flow through a TE gap

**Proved, computer assisted via Lemma A.** A fixed finite number of extra Fourier modes can select the polarization. Starting with a common gap, vary the amplitude of just one fixed perturbation. Every energy in the specified interval is hit by TM at some amplitude, at zero quasi-momentum. TE stays gapped for the whole path. Slow modulation then gives one periodic dielectric with arbitrarily fine TM coverage there. In the sharper version the TE spectrum near the gap moves by at most \(O(\delta^{8/3})\), the square of the gap scale. This uses a cancellation for two nearly tangent circle interactions proved in [tangent.md](tangent.md). The count along the path itself is deterministic for every phase list passing the weighted test below. Sections 1–6 are **proved**.

## 1. The statement

Use \(L=\log N\ge10^8,\ N\equiv1\bmod4,\ h=\pi/N,\ s=h^2\), and
\[
  10^8 N^{-3/2}\le\delta\le2\cdot10^8 N^{-3/2},\qquad
  a=1+\delta/2,\qquad \epsilon=\delta/(2+\delta).
\]
For example one may use the least \(N\equiv1\bmod4\) above or equal to \((10^8/\delta)^{2/3}\) for \(0<\delta\le\exp(-3\cdot10^8)\). Write \(E=a\lambda\) and set
\[
         I_c=1+s[-10^{-7},10^{-7}],\qquad
                  \gamma=10^{-12}s,\qquad \Gamma=\gamma\mathbb Z^2 .
\]
Use the polygon in §2 with the same \(\kappa=.259,\ r=\sqrt{1+\kappa s},\ K=(N-1)/2\) and corrected TM list as in [angles.md](angles.md). The angles are adjusted near the vertical axis to make one set of transfers exactly right-angle before rounding. Use any unit phases \(\eta_j\) with conjugacy at antipodes. Let \(P\) be (2) of [lower.md](lower.md) with these phases and the new vertices. Write \(W=J^{-1/2}\) as before. Assume a real periodic \(Q\) on this lattice with
\[
     \|Q\|_\infty\le 2\cdot10^6\sqrt N,\qquad
              \sup_{k_0}\|W\mathcal T_{Q-P} W\|\le10^{-8}.         \tag{L1}
\]
Here and below \(\mathcal T\) denotes Fourier convolution, and the supremum is over all reciprocal translates. The assumptions are attainable by §2.

Fix \(n=10^{20}\), and put
\[
   q_j=v_j+v_{j+K},\qquad
   R_*(X)=.3\sum_{j=0}^{n-1}
     \left(\eta_j\eta_{j+K}e^{i q_j\cdot X}
                       +\overline{\eta_j\eta_{j+K}}e^{-i q_j\cdot X}\right).
                                                                    \tag{L2}
\]
We use the dielectrics
\[
            \varepsilon_b=a(1-s(Q+b R_*)),\qquad
   b=t\in[0,1]\ \text{or}\ b=b_m(X)=(1+\cos(\gamma X_1/m))/2,
                        \quad m\in\mathbb N .
\]
They all satisfy \(1\le\varepsilon_b\le1+\delta\), since \(s(2\cdot10^6\sqrt N+.6n)\le.21\delta\le\epsilon\). The original square period has side \(\sqrt{\lambda_{\rm mid}}/\gamma\) in midgap wavelengths. For \(b_m\) increase just the first side by \(m\), or use a square supercell with both sides enlarged by that factor.

**Theorem L (spectral flow).** Under (L1) the following hold in \(E=a\lambda\).

* For \(b=0\), both spectra miss \(I_c\). The TE spectrum misses \(I_c\) for every \(b\) above.
* For each \(E\in I_c\) some **constant** \(b=t\) in \([0,1]\) gives \(E\) as a TM eigenvalue at zero quasi-momentum.
* For every \(m\ge100\), every point of \(I_c\) has distance at most \(10^{25}s/\sqrt m\) from the TM spectrum for the **one** choice \(b=b_m\).
* All changes from \(b=0\) have supremum norm at most \(10^{21}s\). They have at most \(6n\) nonzero Fourier frequencies. All these frequencies satisfy
\[
          \min_\pm |q\pm(1,1)|\le10 n h,\qquad
                                \big||q|^2-2\big|\le 2s .         \tag{L3}
\]
* There are choices satisfying (L1), with \(Q\) trigonometric, such that for any two \(b,b'\) above, each TE spectral point for \(b\) with \(|E-1|\le 10^{100}s\) is within \(10^{500}s^2\) of the TE spectrum for \(b'\).

The last assertion is Theorem Y in tangent.md. Without any of its additional estimates, (S10) of [switch.md](switch.md) and (L3) already give a TE change at most \(10^{28} s\epsilon\) at \(|E-1|\le\epsilon\) under (L1). In fact (L2) gives Fourier coefficient sum at most \(.6n\), still valid after multiplying by \(b\) as the absolute coefficient sum of the modulator is at most one. For an arbitrary pair \(b,b'\) take twice this bound. Apply (S10) on a common period, with the derivative costs bounded by \(3\) and \(2s\) per frequency for \(\nabla\) and \(2+\Delta\), respectively. This is \(o(s)\). The stronger assertion gives \(O(s^2)\) on the indicated smaller energy range. In particular, for fixed small enough contrast, by increasing \(m\) the TM distance on \(I_c\) can be made arbitrarily small with the TE exclusion unchanged. There is no claim of a single finite \(m\) giving an exact interval in the TM spectrum.

## 2. The slight deformation of the polygon

Write \(\mathrm e(\theta)=(\cos\theta,\sin\theta)\), \(d_0=h^{.1}\), and let \(\chi(x)\) on \(x\ge0\) equal one up to \(1/2\), zero from 1 on, and \(1-3z^2+2z^3\) for \(z=2x-1\) between. Set
\[
    f(\theta)=\theta+\frac h2\chi\big(\operatorname{dist}
                        (\theta,\pi/2+\pi\mathbb Z)/d_0\big).
\]
This commutes with the half turn and
\[
          |f'-1|\le 2h^{.9},\qquad \operatorname{Lip}(f')\le 20h^{.8}
                                                                    \tag{L4}
\]
by the polynomial derivatives. As usual, round \(r\mathrm e(f(jh))\) to a nearest \(v_j\) in \(\Gamma\) on the first semicircle, extending by \(v_{j+N}=-v_j\). Errors are at most \(\gamma\). The supposed right angle in (L2) is exact before rounding, since \(f(jh)=jh\), \(f((K+j)h)=jh+\pi/2\) for \(0\le j<n\). The ideal sums have squared length \(2+.518s\). Rounding and the modulation shift together cost \(\le3\gamma\) in length, proving (L3).

### 2.1. The polygon estimates used below

Set \(R=N^{1/20}\) and \(Z=10^4R\). The following consequences of the proof of lower.md hold on this grid.

1. For any \(T\ge1\), the sum of absolute coefficients of \(P\) sending any momentum to \(|d|\le T\) is \(\le 10^{14}L^2\sqrt{T}\), retaining all multiplicities. Hence the absolute weighted interaction restricted on either side to \(J\ge T\) has norm \(\le 2\cdot10^{14} L^2 T^{-1/4}\).
2. Call momenta with \(|d|\le R\) low. As in Lemma L of lower.md, the two weighted matrices \(W(d+U(P))W\) are bounded below in norm by \(10^{-5}\). The same holds for their low compressions. It still holds on multiplying any selection of **nonshared** low-to-low terms by factors of modulus \(\le1\), with conjugate factors on reverse terms, provided a term changed on a physical row is nonshared at all its labels and similarly in reverse. The full and compressed bounds in this paragraph also hold for the unchanged \(P\) in either polarization on any translate.
3. At a low label \(p=v_j+\xi\) use \(x=|\xi|/h\) as in lower.md. In the ideal energy take a rotated offset \(\xi_0\) with the same length. The precise definition at \(\xi\ne0\) is
\[
             t_*=f^{-1}(\arg\xi-\pi/2),\qquad
       \xi_0=|\xi|\mathrm e(t_*+\pi/2),\qquad
       D_j=\kappa+x^2+(2rx/h)\sin(jh-t_*).                        \tag{L5}
\]
At zero use \(D_j=\kappa\). Thus \(D\) is the usual regular-polygon diagonal with the perpendicular angle pulled back by \(f\). On every label with \(x\le.500001\), including those above the low range, \(|d(p)-D_j|\le 10^{-10}(1+|D_j|)\). For two low labels connected by a nonshared edge with both indices \(\le Z\) in modulus as in lower.md §3, the relation (5) of angles.md holds with (L5). For the angular interaction we still use \(G(t^{\rm M})\) in TM and \(G(t^{\rm E})\) in TE, up to \(10h\) in TE.
4. In a low row, the only nonshared contributions to low columns to be retained are the ones with \(|i|,|l|\le Z\) and \(i-l\) odd. The remaining contributions are negligible in the weighted norm, \(<N^{-.2}\) on rows with a chosen label. On edges retained in the lift the offset displacement satisfies \(|\xi'-\xi|\le 4|il|h^2\).

Here and below the selection of nonshared terms will only be used for scalar matrices. We give the verification to make clear why the angle change costs no margin.

For item 1 use the dyadic count in [warped.md](warped.md) §4 through the paragraph preceding the last comparison with (W2). Its geometric proof uses only consecutive angle spacings between \(.9h\) and \(2H\), radial errors from 1 of at most \(H^2\), coefficients of modulus \(\le2B^4/m\) in a shorter-separation group \([m,2m)\) and bounded repeated terms. Here we can take \(B=1,\ H=h,\ T'=T+1\) in those counts, by (L4) and the present rounding. This gives \(10^{10} L\sqrt{T+1}\) per dyadic group, at most \(3L\) groups, and a constant at most three for lag zero and the antipodal term. Integrate and use the weighted row argument for (6) of lower.md.

At a low momentum the label coverage and multiplicity hold with the same cutoffs \(.5000005,.500001\) because the angle spacings are \(h(1+e)\), \(|e|\le3h^{.9}\). In (L5) compare the sine with \(\sin(f(jh)-f(t_*))\) using the nearest translate modulo \(\pi\). If that argument before applying \(f\) has reduced modulus \(v\le\pi/2\), (L4) gives a sine error \(\le 2h^{.9}v\le4 h^{.9}\sin v\). The error on \(D_j\) is thus \(\le4h^{.9}(|D_j|+1)\) plus \(4\gamma/s\) for rounding. The shared interaction is unchanged in TM. For TE the two orientations at the vertices are perturbed by at most \(3h\) each. Use the isometric compression of lower.md (8).

In the proof of (9) there, replace \(ih,lh\) in the trigonometry by \(f((j+i)h)-f(jh)\) and the analogous difference for \(l\). Their circular absolute values are \(\ge(1-2h^{.9})h|i|,\ (1-2h^{.9})h|l|\), respectively, for the specified representatives. Thus after subtracting the angle of the input relative to its vertex the two half-angle sines have modulus \(\ge .48h|i|/\pi,\ .48h|l|/\pi\). Also the absolute half-difference cosine is at least \(.9(N-m)/N\), with \(m\) the shorter separation, by (L4) applied at the antipode. The same calculation gives \(|\cos\beta|\,|il|\le300R\) for the new half-difference \(\beta\). Either both indices have modulus \(\le Z\) or \(N-m\) and the smaller index modulus are at most \(2000R\). Indeed if \(|\cos\beta|<1/4\), then \(m>2N/3\) and the larger index has modulus at least \(N/3\). Consequently the omitted absolute row sum in item 4 is \(\le10^4 Z^2/N\) by the even-lag bound \(.6/N\) and the \(2/N\) bound near the antipode as in lower.md §5. Interpolating with the absolute column sum \(\le 2\cdot10^{14} L^2\sqrt R\) proves item 4's norm estimate.

For the offset in (10) of lower.md, the mixed difference before rounding equals the double integral of \((r\mathrm e\circ f)''\) over increments from 0 to \(ih,lh\) in the two variables, evaluating at \(jh\) plus their sum. This is valid with the bounded piecewise second derivative by absolute continuity. Thus in the frame of \(f(jh)\),
\[
       |(\xi'-\xi)+r i l h^2(1,0)|
          \le 100 |il| h^2(h^{.8}+Zh)+4\gamma
                       \quad(|i|,|l|\le Z).
\]
Use (L4) and angular variation at most \(3Zh\). This proves the displacement bound. In the sum of the two ideal energies as in lower.md §3.2, use first the unrounded deformed directions. The direction at \(j+i+l\) in this frame differs from \(\mathrm e((i+l)h)\) by at most \(4Zh^{1.9}\). In the expansion there this and the new displacement error, after division by \(h^2\) in the energies, cost at most \(10^4 Z^2(h^{.8}+Zh)+10^{-10}\). Replacing the unrounded deformed diagonals by (L5) at the two low sites costs at most \(20 h^{.9}(R+1)\). These errors plus \(500Z^3h+20ZRh\) are below \(10^{-5}\). The reflection when the transverse coordinate is negative is the same in the whole row. This proves the energy relation in item 3.

Finally the proof in lower.md §§4–5 applies. The lifted comparison (6) of angles.md is at the ideal offsets (L5), with the exact \(x\)'s. Use the relative diagonal bounds just proved to compare \(d,J\) with these diagonals and weights. For the two cutoff commutators (12),(15) of lower.md use \(4 Z^2 h\) for the possible change in \(x\), and \(10^{14} L^2\sqrt R\) for the row and column bounds before repetitions. All errors there, including the omitted terms and high parts, are \(<10^{-7}\) each. One sufficient size check for the errors is \(10^{90} L^{12}<N^{.0002}\) by logs at \(L=10^8\) and monotonicity. The selection in item 2 only changes numeric factors on the corresponding lifted nonshared terms and their physical counterparts, so all the bounds and the conjugate reversals apply. This proves item 2.


### 2.2. Existence of a bounded product

We will also arrange for \(q\in\{0,\pm q_j:0\le j<n\}\)
\[
          \sup_{k_0}\|W\mathcal T_{e^{iq\cdot X}(Q-P)} W\|
                                                      \le10^{-8}. \tag{L6}
\]
The product construction of [product.md](product.md) applies with independent signs. Leave all terms touching the deformed arcs, those with \(\operatorname{dist}(jh,\pi/2+\pi\mathbb Z)\le d_0\) at either endpoint, in \(P_{\rm out}\). As in warped.md §6 the total cost of this removal in the trace estimate (4) of product.md is at most \(10^4 N d_0\) since there are at most \(10N d_0\) such vertices and the sum of incident coefficient squares is at most ten each. In particular the bound \(N/L^{3/2}\) there still holds by the preceding \(10N(1+\log B)/B\) bound with \(B=\lceil L^2\rceil\). The amplitude proof is otherwise unchanged. In the three-shift count all remaining individual shifts are from the undeformed vertices. The same estimates hold by domination of the positive sums in that count.

For the shifted error with cutoff \(|p|\le N\), in every factorization (13) of product.md just put a unitary translation by \(q\) between the two factors. Thus all block norm estimates apply. The intermediate momentum has length \(\le N+3N+3\), still giving rank \(\le N^8\). Nothing else in (10)–(16) changes. On the first event of (3) in product.md, conditional on the sign-independent block functions in its proof, Markov at \(10^{-9}\) gives failure probability at most \(10^9 N^{-1/4000}\) for each shift. Here the conditioning means keeping the functions after factoring out the independent block signs. The union bound over \(2n+1\) choices and the two amplitude bounds gives a positive probability of success. Removing the cutoff and passing to translates cost the same as in the last paragraph of that proof, as the extra exponential has modulus one. This proves (L6) and existence under (L1).

From now through §6 only (L1) is needed. Before any further change there is a common exclusion at least \(1+s[-4\cdot10^{-7},4\cdot10^{-7}]\) by §2.1 and the argument in NOTES.md §3. Thus the comparison (S10) discussed after Theorem L proves its TE assertion. The next sections concern TM only.

## 3. A count for a whole disk of offsets

Work at zero quasi-momentum and use the low sites of §2.1. For \(M=N^{.01}\), let \(\mathcal D\) consist of \(\xi\in\Gamma\) with \(|\xi|\le Ms\), and let \(\mathcal U\) be the set of their \(2N\) physical momenta per offset \(v_j+\xi\). They are low and have unique labels, by \(Ms\ll h\), with \(x\le Mh<10^{-5}\). In the phase gauge as in [raw.md](raw.md) §4, the extra interaction \(R_*\) on these sites is precisely the direct sum of matrices \(H\) with entries
\[
      H_{j,j+K+N}=H_{j+N,j+K}=.3\quad(0\le j<n)
                                                                    \tag{L7}
\]
and their transposes, zero elsewhere. As in (J8) of packet.md there are no nonshared low-to-low contributions for a separation \(K\), by §2.1. In particular these entries stay on one offset.

On this same space write \(G=G(t)\) for the original angular matrix of angles.md and \(G_1=G(t^{\rm M})\) for the corrected one. Here \(t\) in \(G(t)\) denotes the original list. In direct sums these matrices and \(H\) always act on each offset. Ignoring only the negligible omitted terms of §2.1 item 4, the two endpoints on \(\mathcal U\) have the following matrices, with energy \(E=1+s\omega\), \(|\omega|\le10^{-7}\), and with \(B\) the retained nonshared interactions of \(P\) between these sites:
\[
             W(d-\omega+G_1+B+t H)W,\qquad t=0,1 .               \tag{L8}
\]
The weights and energies are actual, and \(B\) uses the actual corrected coefficients. We take no factor \(E\) yet on the terms in the perturbation of the free diagonal. That factor is restored together with (L1) below.

Put \(d_+=(N+1)\#\mathcal D\). At \(t=0\) there are exactly \(d_+\) positive eigenvalues and all eigenvalues have modulus \(>5\cdot10^{-5}\), by the origin comparison of angles.md §§2,6 and the relative error in §2.1. At \(t=1\) we claim there are at least \(d_++1\) eigenvalues above \(5\cdot10^{-5}\). We have to control **every** offset in the disk. A loss of a positive level on any one of them could invalidate a comparison based on the central gain alone.

### 3.1. A diagonal cost fixed by the energy

Write \(D\) for the ideal diagonal (L5), \(J_*=1+|D|\), and \(m_+(y)\) for (11) of angles.md with the M origin plus parameters \(A_0=.45,\ c=.15,\ u=.23,\ \tau=.35\). Use
\[
         \nu=N^{-.13},\qquad C(y)=(m_+(y)+\nu)^{-1},\qquad
                            \eta=10^{-6}.
\]
We have the two form bounds
\[
   C(D)\ge \pm B+.0002 J_*,\qquad
      D+G_1-C(D)\ \text{has }N+1\text{ positive levels per offset}. \tag{L9}
\]
Indeed let \(K'=|B|_{\rm ent}+.0002 J_*\), taking entrywise absolute values. Then \(K'\) has norm at most \(10^{15} L^2\sqrt R\) by §2.1 since \(|D|\le10M\) here. By (13) of angles.md and the positive-vector bound there,
\(\|m_+(D)^{1/2}K'm_+(D)^{1/2}\|\le .9999\). We have \(0\le m_+\le100,\ \operatorname{Lip}(m_+)\le1000\). For instance writing \(v=y-.15\), the unclipped expression has numerator \(v+b\) with \(3<b<4\) and denominator \((v-.115)^2+c'\) with \(.5<c'<.7\). The quotient and its derivative satisfy the bounds by using \(|v-.115|\le1\) or \(|v-.115|\ge1\). Increasing \(m_+\) by \(\nu\) thus costs at most \(21\sqrt{\nu}\|K'\|<10^{-5}\) in the symmetric norm above. Conjugate back by \(C(D)^{1/2}\) to obtain the cost, since the form of either sign of \(B\) is bounded by the entrywise majorant tested on absolute values, and \(C(D)\) is diagonal. The positive dimension follows by \(C m_+<1\) and the diagonal criterion of angles.md §4. The other \(N-1\) levels remain below \(-.0409\) by ordering from the negative subspace of the unperturbed origin comparison.

We prove that
\[
              L_*+H,\qquad L_*=D+G_1-C(D)+\eta I
\]
has at least \(N+1\) positive dimensions at every offset and \(N+2\) at the central one. This gives the claim at \(t=1\). In fact (L9) leaves \( .0002 J_*-\eta I\) in form when adding \(B\) and restoring the cost. The energy shift, actual diagonal and weight change cost less than \(10^{-6}\) in the weighted comparison by §2.1. Taking images of the positive spaces by \(W^{-1}\) gives the asserted margins and dimensions.

### 3.2. The central gain

Let \(\mathcal P\) denote the coordinate projection on the \(4n\) indices in (L7) and \(\Pi\) the positive projection of \(G\). Use the four normalized arc indicators and \(w\) of packet.md §4 with this \(n\). They satisfy (J9) and \(H w=.3w\), because (L7) interchanges paired vertices in exactly the same arcs. With \(P_{\mathcal M}\) the Fourier projection on the four changes, we have
\[
                 \|\mathcal P P_{\mathcal M}\|\le\sqrt{8n/N}
                                      \le 8/\sqrt n
\]
by the sum of squared entries. Thus (J10) holds again, replacing \(VV^*\) in its proof by \(\mathcal P\), since \(H\ge-.3\mathcal P\) and \(\|\mathcal P z\|\le\|(1-P_{\mathcal M})z\|+8n^{-1/2}\|z\|\). At the central offset \(D=\kappa I\) and \(C(\kappa)<.18\) by (11) of angles.md. Therefore \(\operatorname{Ran}\Pi+\mathbb C w\) supplies the claimed \(N+2\) positive dimensions.

### 3.3. Preserving the other positive dimensions

At every offset,
\[
                  \mathcal P L_*^{-1}\mathcal P\le 3.2 I .        \tag{L10}
\]
Given this, the determinant criterion as in angles.md §4 applies to subtraction of \(.3\mathcal P\) since \(.3\cdot3.2<1\). Now \(H\ge-.3\mathcal P\) and \(L_*\) has \(N+1\) positive dimensions by (L9), so (L10) suffices.

To prove it, first use a two-by-two computation. For real \(z\), put
\[
     b(y)=y-C(y)+\eta,\qquad a_\pm=b(\kappa\pm z),\qquad
               T_z=\begin{pmatrix}a_+&.3\\ .3&a_-\end{pmatrix}.
\]
Its lower eigenvalue is \(<-.04\), by testing the antisymmetric vector. Its upper eigenvalue is \(>.32\). Indeed if \(|z|\le.25\), test the symmetric vector and use \(1/m_+(y)<.211\) on \([.009,.509]\). This inequality follows at the two endpoints by substitution and then throughout because the denominator of \(m_+\) minus \(.211\) times its positive numerator is convex. For \(y\ge.509\) use \(y-1/m_+(y)>.32\), since \((y-.32)\) times the numerator minus the denominator is linear with positive slope and positive at .509. This proves the other case using the high diagonal alone. Thus
\[
    \Delta_z=a_+a_--.09<-.012,\qquad
       T_z^{-1}\le3.125 I,\qquad \|T_z^{-1}\|\le25 .              \tag{L11}
\]
The last bound controls the two ratios \(a_\pm/\Delta_z\).

We construct an approximate inverse only on \(\operatorname{Ran}\mathcal P\). Write the four arc projections as \(\mathcal P_i\), \(i=1,\ldots,4\), ordered as \(A,A+N,B,B+N\) of packet.md, with first index \(j_i\) on each arc. For each use \(z_i=(2rx/h)\sin(j_i h-t_*)\) from (L5), zero when \(\xi=0\). Then \(z_{\bar i}=-z_i\) for the antipodal arc \(\bar i\). For \(w_i=\mathcal P_i w_i\) set
\[
       T w_i=\frac{b(\kappa-z_i)w_i-G w_i}{\Delta_{z_i}} .
\]
Extend by addition to the four arcs. We show
\[
       \|(L_*T-I)\mathcal P\|\le10^{-12},\qquad
       \Re\langle w,T w\rangle\le3.13\|w\|^2
                         \quad(w=\mathcal P w).                   \tag{L12}
\]
Use \(G^2=.09 I,\ G_1=G-.3P_{\mathcal M}\). On each arc the residual for \(b(D)+G\), before division by \(\Delta_{z_i}\), is
\[
   b(\kappa-z_i)(b(D)-b(\kappa+z_i))w_i
                 -(b(D)-b(\kappa-z_i))G w_i .
\]
Here \(b\) has Lipschitz constant \(\le 2000 N^{.26}\), and \(\|b(D)\|, |b(\kappa\pm z_i)|\le 2N^{.13}\), since \(M=N^{.01}\). On indices within \(U=N^{.36}\) of \(j_i\), (L5) gives \(|D_j-(\kappa+z_i)|\le10 M U h\), including \(x^2\). The analogous estimate near \(j_i+N\) uses \(-z_i\). Outside this last neighborhood,
\[
      \|{\bf1}_{\{\operatorname{dist}_{2N}(j,j_i+N)>U\}}
                              G\mathcal P_i\|\le2\sqrt{n/U}
\]
by (2) of angles.md, since \(U>2n\) and the squared kernel tail per column costs \(\le4/U\). Also \(P_{\mathcal M}\) commutes with \(G\), so its contribution to the residual **after** division costs at most \(20\sqrt{8n/N}\) by (L11). Consequently the first norm of (L12) is at most
\[
     10^9 N^{.26} M U h+10^5 N^{.13}\sqrt{n/U}
                                  +100\sqrt{8n/N}<10^{-12}.
\]
For the second bound, among the four arcs the entries of \(G\) except those joining antipodal arcs have modulus \(\le 2/N\) by (2) of angles.md. After division, their total cost in norm is \(\le 10^4 n/N\). For each antipodal pair the denominator is common. Its remaining form is bounded by the form of \(T_{z_i}^{-1}\) on the two arc norms, since \(\Delta_{z_i}<0\) and the norm between the two arcs is \(\le.3\) before division. This and (L11) prove (L12). Now \(\|L_*^{-1}\|\le10^6\) by (L9) and the shift by \(\eta\). The inverse and \(T\) on the indicated inputs differ by at most \(10^{-6}\), proving (L10) and the count for (L8).


## 4. From the disk to a crossing in the physical fiber

Let \(A(\theta)\), \(0\le\theta\le1\), act on **all low physical sites**. Take the compression of \(W(d-\omega+\mathcal T_P)W\), multiplying both off-diagonal blocks across the cut between \(\mathcal U\) and its complement by \(\theta\). Every term across this cut is nonshared at every low label. Indeed a shared term preserves the offset, and all its labels at the endpoint in \(\mathcal U\) must use the unique offset there. Thus §2.1 gives
\[
     \|A(\theta)f\|\ge 9\cdot10^{-6}\|f\|,\qquad
                       \|A'(\theta)\|\le 10^{15} L^2 .            \tag{L13}
\]
The derivative estimate uses the absolute weighted bound there at 1. The count \(d_A\) of positive eigenvalues of \(A(\theta)\) is constant by continuity.

Keep the new perturbation only on \(\mathcal U\) for now. Denote by \(H_c\) the direct sum on \(\mathcal D\) of \(W H W\) in the indicated gauge, extended by zero to the other sites. Then \(A(0)+H_c\) has at least \(d_A+1\) eigenvalues \(> 8\cdot10^{-6}\). Indeed outside \(\mathcal U\) the matrix is unchanged. On \(\mathcal U\) use the counts of §3 at both endpoints, since its actual compression differs from (L8) by \(<N^{-.2}\) by §2.1. In this comparison the assigned nonshared terms between physical sites in \(\mathcal U\) really have their destination labels inside the disk. The assigned destination has offset of norm \(\le Ms+4Z^2s\ll h\) by §2.1 and thus must be the unique label of such a destination.

### 4.1. Reattaching the exterior

We claim that at least \(d_A+1\) eigenvalues of \(A(1)+H_c\) exceed \(2\cdot10^{-6}\). On \(\mathcal U\) define a diagonal cutoff \(F\) equal to zero on \(|\xi|\le Ms/3\), one on \(|\xi|\ge Ms/2\), linear between, and use one off \(\mathcal U\). The following norm estimates hold for all \(\theta\):
\[
 \begin{split}
  \|F H_c\|+\|[F,A(\theta)]\|&\le10^{-30} L^{-5},\\
             \|(I-F) A'(\theta)\|&\le10^{-30} L^{-5}.            \tag{L14}
 \end{split}
\]
For the first term, on a pair of (L7) at least one of the two \(J\)'s is \(\ge M/10\) when \(|\xi|\ge Ms/3\). The directions of the pair are orthogonal before rounding, so the larger absolute projection of \(\xi\) is at least \(|\xi|/\sqrt2\), and in \(d\) the corresponding linear term is divided by \(s\), while \(\kappa+x^2\) and rounding contribute at most one. Each index has one partner at most, so this costs \(\le2/\sqrt M\).

For the other bounds restrict first to \(J\le T=N^{.001}\) on both sides, with outside costs totaling at most \(10^{16} L^2 T^{-1/4}\) by §2.1. For a term relevant to either bound, one endpoint is in \(\mathcal U\) with \(|\xi|\le Ms/2\), and only nonshared terms matter. From that endpoint discard the negligible omitted terms of §2.1, at cost at most \(4N^{-.2}\) together by symmetry. Every other nonshared term here has \(|i|,|l|\le Z\), and the assigned offset \(\xi'\) satisfies \(|\xi'|\le Ms+4Z^2s\ll h\). Thus the energy relation of §2.1 applies. By \(|x-i|\ge.49|i|\), and similarly for \(l\), we have \(|il|\le100T\), so \(|\xi'-\xi|\le400Ts\). This is too short to cross the boundary of \(\mathcal U\) from \(|\xi|\le Ms/2\). In the commutator use cutoff difference \(\le2400T/M\) times the absolute weighted norm \(\le10^{15}L^2\). Adding the estimates gives (L14) by the log check in §2.1.

If \(v\) is any unit eigenvector of \(A(\theta)+H_c\) at \(|\lambda'|\le 5\cdot10^{-6}\), then
\[
      (A(\theta)-\lambda')F v
                =[A(\theta),F]v-F H_c v .
\]
It follows from (L13)–(L14) that
\[
   \|Fv\|\le 10^{-24}L^{-5},\qquad
           |\langle v,A'(\theta)v\rangle|\le10^{-8} .
\]
For the second inequality split the vector on the left of the inner product with \(F,I-F\). Each ordered eigenvalue is Lipschitz in \(\theta\), by comparing Rayleigh quotients. At every point where it has a derivative in the indicated range, that derivative is bounded in modulus by \(10^{-8}\), also at coincidences. In fact take unit eigenvectors along a converging sequence of increments, passing to a subsequence with unit limit \(v\). Test the eigenvalue equations against \(v\) and subtract the one at the limit, using that \(v\) is a limiting eigenvector. The limiting difference quotient equals the displayed form. Equivalently the same argument bounds the limsup of absolute difference quotients, so the local bound integrates on intervals by elementary real calculus. Therefore no such ordered value can traverse the interval \([2\cdot10^{-6},5\cdot10^{-6}]\) in this interpolation. This proves the claim.

### 4.2. Restoring everything

On the full fiber put
\[
   T(t)=W(d-\omega+E\mathcal T_{Q+tR_*})W,\qquad E=1+s\omega .
\]
Uniformly in \(0\le t\le1\) it differs in operator norm by less than \(10^{-7}\) from
\[
    (A(1)+t H_c)\ \oplus\
                      \left.\frac{d-\omega}{J}\right|_{\{|d|>R\}} . \tag{L15}
\]
Here are the costs. Use (L1) and \(|E-1|(\|Q\|_\infty+.6n)\le10^{-9}\), then discard the high parts of \(P\) by §2.1 and those of \(R_*\) at cost \(\le1.2 n/\sqrt R\). All low entries from \(R_*\) are shared. On those outside \(\mathcal U\), any contributing label has \(Ms<|\xi|\le .500001h\). As for (L14), at least one of its two \(J\)'s is \(\ge M/10\), since \(\kappa+x^2<1\). In any row there are at most two labels, each with at most one partner. Thus the remaining cost is \(\le 4/\sqrt M\) by the absolute row and column sums. This proves the comparison.

The second summand of (L15) has modulus \(>1/2\) and finitely many negative entries. Suppose its negative count is \(d_h\), and the low space has dimension \(D_R\). Then \(T(0)\) has \(D_R-d_A+d_h\) negative dimensions by (L13),(L15). At \(T(1)\) the count is at most \(D_R-d_A-1+d_h\), since on a subspace of that codimension (L15) is \(>2\cdot10^{-6}\) by §4.1. It follows that some \(T(t)\) has a kernel. Indeed the high compression stays invertible by (L15), so invertibility is equivalent by block elimination to absence of a kernel on a finite Schur complement. The negative dimension of an invertible self-adjoint operator of finite negative dimension is locally constant under norm perturbations, by using both spectral subspaces with the spectral gap as margin. Here finiteness follows throughout by positivity on a common subspace of finite codimension from (L15).

For a nonzero kernel vector \(v\), \(Wv\) satisfies the actual TM pencil at \(E\) by the definition of \(d\). It is in the diagonal domain since the other terms are bounded at each fixed \(N\), as in NOTES.md §3. This proves the claimed exact crossing.

## 5. One periodic modulation

For each \(E\in I_c\), fix the amplitude \(t\) and periodic TM eigenfunction \(v\) just obtained. Use the normalization with mean \(|v|^2\) equal to one on the square of side \(P_0=2\pi/\gamma\). The mean of \(|\nabla v|^2\) is \(\le 2\) by the energy identity. Choose a center \(x_0\) with \(b_m(x_0)=t\) and a cutoff on the square of half side \(U=P_0\sqrt m\) about \(x_0\),
\[
          Z(X)=\prod_{i=1}^2
                \cos^2\!\left(\frac{\pi(X_i-x_{0,i})}{2U}\right)
\]
on that square and zero outside. This has bounded weak derivatives through order two because both the value and first derivatives vanish at the boundary. On the inner square of half that size \(Z\ge1/4\), hence \(\|Zv\|_2\ge U/5\) by fitting whole period cells, since \(m\ge100\). For instance, one can start the tiling at an inner corner and use \(\lfloor\sqrt m\rfloor\) periods in each direction. On the full square both \(\|v\|_2,\|\nabla v\|_2\) are at most \(5U\) by covering with periods.

The commutator of the Laplacian with \(Z\) on \(v\) therefore costs at most \(10^4/U\) relative to \(\|Zv\|_2\), using \(|\nabla Z|\le3/U,\ |\Delta Z|\le10/U^2\). On the same square \(|b_m-t|\le\gamma U/(2m)\le4/\sqrt m\), so the change in the TM pencil costs at most \(5ns/\sqrt m\) in that ratio. The whole-space spectral residual comparison in NOTES.md §2 costs at most two and gives the third assertion of Theorem L. The point and its cutoff can depend on \(E\), with no change to \(b_m\).

## 6. Scope and tests

**Numerical.** [flow.py](scripts/flow.py) tests the angular deformation, pairing, the scalar bounds for the diagonal cost, local inverse, spectral counts, homotopy and slow modulation ([output](output/flow.txt)). The small matrices use the single-lag couplings, rounding and a finite choice of nonshared terms. For \(N=89,129\) in the tests the negative dimension drops by seven and nine respectively and the amplitude crossing has residual below \(10^{-10}\).

**Refuted in small sizes.** A first test applied (L10) directly to polygons far below the proof range. Five sampled inverse maxima out of 28 exceeded 3.2, including one over 16. The tests now keep these observations and check the error from the inverse residual and spreading into other directions, as in (L12). The proof uses that \(n\) is fixed, and \(N\) is sufficiently large compared to it and the inverse margin. A proof dropping that error would fail.

**Dependence on the construction.** Theorem L works with any successful (L1) on the indicated slightly deformed polygon. It uses no averaging over the phases in the passage to spectrum. For the quantitative TE comparison in the last assertion we impose (L6), achieved by the same product. At the original period the theorem gives a path of media, one of them for each chosen hit. For a simultaneous distance bound on the entire window it uses the longer period. Theorem J gives a different result at the original period.

