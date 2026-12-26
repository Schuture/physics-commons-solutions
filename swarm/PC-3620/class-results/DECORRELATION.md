# A translation average for diffuse gratings

**Theorem 16 (proved).** Use the 3D mid-gap variables of [NOTES.md](NOTES.md), either equation, \(0<\delta\le1/2,\ K\ge1,\ 0<h\le1/4,\ A=10^5K/h,\ Y=\log(2/\delta)\). Decompose the real profile as \(V=U+W\), where both parts are real and periodic for \(\Gamma\). Suppose \(\|U\|_\infty\le K\) and \(U\) is periodic also for a lattice \(\Lambda\supset\Gamma\). Only **one annulus** of \(U\) is restricted. For simplicity one can take \(\widehat U=0\) at \(||q|-2|<h\). More generally, allow any
\[
        \sum_{||q|-2|<h}|\widehat U(q)|^2\le K\delta .
\]
Suppose that for a.e. \(x,y\) with \(|x-y|\le\delta^{-3}\),
\[
 c(x,y)=\frac{1}{|\Lambda/\Gamma|}\sum_{\gamma\in\Lambda/\Gamma}
                  W(x+\gamma) W(y+\gamma)
                              \le \frac{K}{1+|x-y|}.                 \tag{D1}
\]
Then
\[
                        w\le A^{1000}Y^{120}\delta^2 .              \tag{D2}
\]
This is a deterministic hypothesis. It allows **order-one power distributed all over the sphere of radius 2**, together with unrestricted slow profiles, without the separation or scale assumptions of Theorems 13–14. An example is given below. The average over the extra periods of \(U\) in (D1) is important. Using ordinary autocorrelation of \(W\) over its whole cell in the same condition would be a different hypothesis.

**Idea.** Replace two spectral weights for the background by weights from **independently** displaced angular partitions. They are used at exactly the same physical quasi-momentum. The cost of this replacement in the eigenvalue count is controlled by Theorem 11's proof. The resulting positive averaged weight has a kernel whose squared integral out to distance \(L\) grows at most like \(L\) up to logs. This follows from a one-dimensional spectral average on a ball of radius \(1/L\) in momentum space. It cancels (D1)'s inverse distance on each dyadic spatial annulus. We also control the tail beyond \(\delta^{-3}\), since decay cannot be expected uniformly over all distances in a periodic medium. The statements in D.1–D.5 are **proved**.

## D.1. Two independent reference matrices

Suppose (D2) fails. Set
\[
 \epsilon=K\delta,\quad A_0=10^5/h,\quad b=h^2/1000,\quad
 l=A_0^{-12},\quad r=10\epsilon,\qquad t=w/256.
\]
Since \(w\le4\delta\) by (4), we have \(\delta<4A^{-1000}\),
\(A^{998}Y^{120}\delta^2<t\le\epsilon/64\) and \(\log(2/\epsilon)>100\).
Use \(\tau=(2\pi)^{-3}\int_{\mathcal B}\operatorname{tr}\,dk\) and (R3) from R.1 of [RAYS.md](RAYS.md), writing \(\tau_0\) for just the same integral without tracing. Thus \(k\) is a physical quasi-momentum, and the Fourier labels are \(P\in k+\Gamma^*\). First keep the **large shell** \(||P|^2-1|\le1/2\). Write \(J\) for the isometric embedding of these coordinates, transverse for Maxwell, into the physical one- or three-component fibre, and put
\[
     H_U=\operatorname{diag}(|P|^2-1)-\delta J^* U J,\qquad
                            H=H_U-\delta J^* W J .
\]
The full \(H\) has no eigenvalues in \((-4t,4t)\). Indeed if \(v\) were a unit eigenvector, add to \(Jv\) the correction \(\delta (L-1)_{\rm out}^{-1}(I-JJ^*)VJv\), where \(L\) is the free operator of (4). The inverse on the complement has norm at most 2, including the longitudinal modes. The unweighted residual is at most \(4t+2\delta^2\) on a wave of norm at least 1, contradicting (4). The correction can first be truncated in Fourier space, then convergence in graph norm on the cell gives the same test. Thus only the cutoff argument of §2 is required.

Choose independent parameters \(\omega\) consisting of a rotation of the partition as in C.6 of [CURVED.md](CURVED.md), and uniform displacements \(s\in B_l(0)\), \(y\in B_r(0)\). Define \(p=P-s-y\). Retain as the **inner shell** those labels with \(||p|^2-1|\le b\), all in the large shell. Define a block diagonal reference \(D_\omega\) as follows.

* On the inner shell use exactly \(D\) of C.1 for contrast \(\epsilon\) and profile \(U/K\). This uses angular cells in \(\hat p\), kinetic entries \(F_p=|p+s|^2-1+2(p+s)\cdot y\), and multiplication by \(-\delta U\) within each cell, in frames at \(p+s\) for Maxwell. Identify those frames with the physical transverse spaces by the shortest rotation from \(p+s\) to \(P\) (rotation of the unit directions). Equivalently the embedding is the frame at \(p\) rotated first to \(p+s\) and then to \(P\).
* On the rest of the large shell take the diagonal \(|P|^2-1\), of modulus at least \(b/2\).

Write \(R_\omega=(|D_\omega|+t)^{-1/2}\). The following estimates hold, with \(N_T(I)\) the eigenvalue count of a matrix \(T\) and \(n(X)=\sum_i\min(1,\sigma_i(X)^2)\)
\[
 \begin{split}
 \tau_0\mathbb E N_{D_\omega}((-t/3,t/3))&\ge10^{-6}t,\\
 \tau\mathbb E R_\omega^2&\le A^{20}Y,\\
 \tau_0\mathbb E n(R_\omega(H_U-D_\omega)R_\omega)&\le A^{90}Y^{80}\delta^2.
 \end{split}                                                       \tag{D3}
\]
Here for fixed \(s,y\) translate \(k\) to \(k-s-y\) modulo \(\Gamma^*\), relabelling the reciprocal vectors. This makes \(p\) the original variable of C.1. The integrals there differ by the factor \((2\pi)^3 4\pi/3\) for probability averaging and \(\tau_0\). Use the first inequality of (C2) for the crossing lower bound. The other half of (C2), which uses an actual gap for the matrix with profile \(U/K\), is **not used**. For the second line use (C4) after this change of variables, sum the rank of the inner shell by unfolding in \(k\), and on the exterior use \(R_\omega^2\le2/b\). The total integrated rank of the large shell is below 1 with our normalization.

For the third line first consider the inner shell and use the C.7 estimate on the slow cross-cell interaction, then (C3) for the rest with \(B_0=0,\ Z_0^2\le\delta/K\). These estimates need only \(\epsilon^2<t\le\epsilon/16\) and the bounds on the parameters. In particular \(\epsilon^3 Z_0^2/t\le\epsilon^2\). This handles all the cross-cell terms in the frames of C.1. On the entire inner shell the remaining change, from \(F_p\) to the exact detuning and from the frames at \(p+s\) to those at \(P\), has norm \(\le 10^4\epsilon^2\) by \(|y|\le10\epsilon\) and the rotation formula in M.2 of [MULTISCALE.md](MULTISCALE.md). Its weighted trace norm is at most \(10^4\epsilon^2\operatorname{tr}R_\omega^2\). Each remaining group with an outside row or column has weighted squared Hilbert–Schmidt norm at most \((2/b)\epsilon^2\operatorname{tr}R_\omega^2\), by the operator norm of the perturbation. Use \(n\le\min(\|\cdot\|_1,\|\cdot\|_{\rm HS}^2)\) and (M8) to combine. This gives the last line of (D3).

Apply S.6's inertia comparison in [SECTORS.md](SECTORS.md) first from \(D_\omega\) to \(H_U\), then from \(H_U\) to \(H\), with thresholds \(t,3t\) respectively. At either step removing the singular values of the weighted perturbation above \(1/2\) costs at most 8 times its \(n\) in the two counts. At the second step using \(R_U=(|H_U|+t)^{-1/2}\) in the cost only increases it, since the weight at \(3t\) is a contraction times this weight. Hence
\[
 10^{-6}t\le 8 A^{90}Y^{80}\delta^2+
                   8\tau_0 n(\delta R_U J^*WJ R_U).
\]
Now apply (M9) with actual matrix \(H_U\) on each side, the nested projections all identity, and \(D_\omega,D_{\omega'}\) the respective reference matrices. Their norms and that of \(H_U\) are below 1. Take **independent** averages in \(\omega,\omega'\), and use (D3). For the last term of (M9) use the squared Hilbert–Schmidt bound. Terms with exterior rows or columns cost at most \(8\epsilon^2\tau\mathbb E R_\omega^2/b\) each, since \(\|W\|_\infty\le2K\). For the inner-inner term define
\[
        G=\mathbb E_\omega J R_{\omega,{\rm in}}^2 J^*,\qquad
        0\le G\le 1/t,\quad \tau G\le A^{20}Y,\quad
                                      \tau G^2\le A^{20}Y/t .
\]
Here the inner weight is extended by zero. Independence and cyclicity of trace give
\[
           10^{-6} t\le A^{100}Y^{82}\delta^2+
                             10^7 Y^2\delta^2\,\tau(G W G W).       \tag{D4}
\]
The averaging of the weights has not averaged any translates of \(W\). This is done only at the final step.

## D.2. Local integral of the squared kernel

The operator \(G\) commutes with translations by \(\Lambda\). Indeed \(U\) has Fourier coefficients only at differences in \(\Lambda^*\), while the masks, rotations and embeddings act separately on each mode. In particular, by (R3) it has a kernel \(G(x,y)\) invariant under those joint translations, with matrix Hilbert–Schmidt norm denoted by \(|G(x,y)|\). The kernel can also be obtained by Fourier inversion in lattice translates of the finite-rank fibre kernels, which are square integrable with the normalization of (R3).

For \(G^z=e^{-iz\cdot x}G e^{iz\cdot x}\) the fibre label \(P\) is replaced by \(P+z\), in the ambient physical component basis. We claim
\[
       \left\|\fint_{|z|\le a}G^z\,dz\right\|
                         \le A^{10}Y/a,\qquad 0<a\le l/10 .         \tag{D5}
\]
Make the change \(s_0=s-z\). Then \(p=P-s_0-y\) is fixed as \(z\) varies, including the shell, angular cells and frames at \(p\). The \(s_0\) integration is contained in \(|s_0|\le2l\). By positivity drop the additional restriction \(|s_0+z|\le l\), keeping the same formula for the enlarged set. For each \(s_0,y\) and partition the integrand is now block diagonal in fixed spaces with a fixed embedding domain.

Use the one-variable spectral average in M.2 on each block, along the radius in the direction of any one of its base momenta, with transverse \(z\) fixed. The parameter in (M2) is now \(s_0+z\). The secant in that direction still differs from the positive diagonal \(2p\cdot n\ge1\) by a term of separated bound below \(1/2\), since \(|s_0+z|\le3l\). Consequently the integral along this line of \((|D|+t)^{-1}\) in the fixed coordinates of the block has norm \(\le 12Y\). The argument uses the weight supported in \([-1,1]\) of integral at most \(6Y\). For the embedding into the ambient components one may first use only the frame at \(p+s_0+z\). Its expansion of M.2 is a sum of constant matrices times scalar contractions with sum of norms \(\le100\), since \(3l<10^{-3}\). Applying the triangle inequality to the square root of the integrated quadratic form costs a factor \(100^2\) in that bound. For the last rotation, moving by \(y\), its difference from identity has norm \(\le 10r\). The squared sum inequality thus costs at most an extra factor 2 and an additive \(200r^2/t\) in the normalized average. This is below \(10^5\). Integrating the perpendicular coordinates over area \(\le\pi a^2\), dividing by the ball volume and allowing for the factor 8 enlargement of the \(s_0\) domain gives (D5) by taking the supremum over the blocks.

Put \(L_0=10/l\) and write \(\int_* f=|\Omega|^{-1}\int_\Omega dx\int_{\mathbb R^3} f(x,y)dy\). For \(L\ge L_0\) take \(z\) to be the difference of two independent uniform points in the ball of radius \(1/(2L)\). Its density is bounded by 8 times the uniform density on the ball of radius \(1/L\). Thus by (D5) and positivity
\[
 \mathbb E_z\tau(G G^z)\le 8 A^{30}Y^2 L.
\]
On the other hand this trace average is \(\int_* |G(x,y)|^2\) weighted by the squared modulus of the average of \(e^{iz_1\cdot(x-y)}\) for just one of the points, by (R3). This factor is nonnegative everywhere and at least \(1/2\) on \(|x-y|\le L\) by the cosine bound. Enlarging a small radius to \(L_0\) if needed gives
\[
   \int_* {\bf1}_{|x-y|\le L}|G(x,y)|^2
                   \le 16 A^{30}Y^2\max(L,L_0),\qquad L>0 .         \tag{D6}
\]

## D.3. Tail of the kernel

For \(|z|\le10\delta^3\) we have
\[
        \tau |G^z-G|^2\le
       A^{40}Y |z|^2\left(t^{-3}+l^{-2}t^{-2}\right),               \tag{D7}
\]
where \(|X|^2=X^*X\). Use \(s_0=s-z\) on the shifted average, as above, and compare on the overlap of the balls for \(s_0\) before averaging. On this overlap the inner matrices \(D_1,D_0\) in fixed base coordinates are evaluated at \(s_0+z,s_0\). Thus \(\|D_1-D_0\|\le10|z|\), by M.2 or directly by the rotations. Their embeddings differ by at most \(10^4|z|\), by differentiating the two rotations whose arguments have lengths between .9 and 1.1 and mutual dot products of unit directions at least .9. For \(g(d)=(|d|+t)^{-1}\),
\[
    \|g(D_1)-g(D_0)\|_{\rm HS}
         \le t^{-1}\|D_1-D_0\|\,\|g(D_0)\|_{\rm HS}.
\]
To see it take entries between the two orthonormal eigenbases and use \(|g(d)-g(e)|\le |d-e|g(d)g(e)\). This estimate also bounds the embedded difference, with an added \(2\cdot 10^4 |z|\|g(D_0)\|_{\rm HS}\) by changing embeddings on \(g(D_0)\). Square and average by Cauchy–Schwarz. We have \(\tau\mathbb E R_{\omega,{\rm in}}^4\le A^{20}Y/t\), giving the term with \(t^{-3}\). The symmetric difference of the \(s_0\) balls has relative measure \(\le10|z|/l\), by the volume of a spherical layer. On it use the triangle inequality **before** squaring in the Hilbert–Schmidt norm per volume. The norm there is at most \(1/t\) by unfolding the shell rank. This proves the other term of (D7).

Average (D7) over a ball of radius \(10\delta^3\). In (R3) the corresponding factor is the average of \(|1-e^{iz\cdot(x-y)}|^2\). On \(|x-y|\ge\delta^{-3}\) this is at least 1. Indeed the average of the exponential is \(3(\sin u-u\cos u)/u^3\) for \(u=10\delta^3|x-y|\), by integrating over slices. As \(t>\delta^2,\ \delta<l\), this yields
\[
            \int_* {\bf1}_{|x-y|\ge\delta^{-3}}|G(x,y)|^2
                                                    \le A^{42}Y .   \tag{D8}
\]

## D.4. Completing the comparison

By (R3), periodicity in the joint variables and the invariance of \(G\) under \(\Lambda\),
\[
   \tau(G W G W)=\int_* |G(x,y)|^2 W(x)W(y)
                                 =\int_* |G(x,y)|^2 c(x,y).
\]
The integral is absolutely convergent since \(W\) is bounded and \(\tau G^2<\infty\). On the ball of radius \(L_0\) use (D6) and \(c\le4K^2\). On dyadic annuli of radii \(L\ge L_0\) up to \(\delta^{-3}\) use (D6) with \(2L\) and \(c\le K/L\). There are at most \(6Y\) relevant annuli. On the far tail use (D8) and \(c\le4K^2\). Thus
\[
                   \tau(G W G W)\le A^{50}Y^3 .
\]
This contradicts (D4) and the lower bound on \(t\), proving (D2).

## D.5. Many rational carriers on the exact sphere

Here is an explicit class satisfying (D1). This is an example of the **hypotheses** of the upper bound at the prescribed energy, without an assertion of an actual gap there. Use \(\Lambda=2\pi L\mathbb Z^3\) for any positive integer \(L\). Take any \(\Lambda\)-periodic profile in \([-1/4,1/4]\) with Fourier support at \(|q|<1\), for instance with slow modes on as many different scales as desired. Let \(U\) equal this profile for the scalar case, and add \(1/2\) for Maxwell.

Take \(n=\lceil10^6\delta^{-12}\rceil,\ m=n^2\). On the sphere of radius 2 divide the height of the **unit** direction and azimuth into \(n\) equal intervals in each variable, and choose the parameter midpoints of all resulting rectangles. Choose rational vectors \(Q_j\) of length 2 within \(\delta^6\) of the corresponding points, with the orders \(d_j\) of \(L Q_j\) modulo \(\mathbb Z^3\) pairwise coprime and \(\ge7\). This is possible inductively. Use
\[
       Q=\frac{2(2rs,\,2rt,\,\pm(r^2-s^2-t^2))}{r^2+s^2+t^2}.
\]
Choose the hemisphere sign to obtain desired ratios \(s/r,t/r\) of modulus \(\le1\) by dividing the first two unit coordinates by 1 plus the absolute third. Write \(D=30L\prod_{j\ {\rm earlier}}d_j\). Use arbitrarily large \(r\equiv1\bmod D\), and multiples \(s,t\) of \(D\) approximating the prescribed ratios after division by \(r\). The denominator is coprime to \(D\), hence the reduced vector denominator is too and equals the order of \(LQ\). Avoid the six axes, the only integer points on this sphere. One can also avoid coincidences of directions up to sign. These restrictions exclude only finitely many ratio pairs. The order is now \(>1\) and thus \(\ge7\).

With \(\Gamma=2\pi L(\prod_j d_j)\mathbb Z^3\), so the cell side in wavelengths is \(L\prod_j d_j\), put
\[
  a=m^{-1/2},\qquad W(x)=\frac14\sin\left(a\sum_{j=1}^m\cos(Q_j\cdot x)\right).
\]
Both choices give admissible bounds for \(V\). The phase factors \(e^{i Q_j\cdot\gamma}\) are independent uniform \(d_j\)-th roots of unity for uniform \(\gamma\in\Lambda/\Gamma\). Indeed the single-coordinate character has image of order \(d_j\), and the residue triples modulo the different \(d_j\)'s are independent by coprimality (combine residues with integer inverses modulo each \(d_j\)).

Write \(X_j=\cos(Q_j\cdot(x+\gamma))\) and similarly \(Y_j\) with \(y\). For \(Z_j=X_j\pm Y_j\) the first and third moments vanish, the second equals \(1\pm\cos(Q_j\cdot(x-y))\), and \(|Z_j|\le2\), by root-of-unity summation. Thus
\[
  |\mathbb E e^{ia Z_j}-e^{-a^2\mathbb E Z_j^2/2}|\le 2a^4
\]
by Taylor's formula. Multiplying the factors of modulus \(\le1\) and taking the difference of cosines gives
\[
 \left|16 c(x,y)-e^{-1/2}\sinh\left(\frac1{2m}
                     \sum_j\cos(Q_j\cdot(x-y))\right)\right|\le 2/m .
\]
For \(r'=|x-y|\le\delta^{-3}\) the absolute value of the mean of the cosines is at most
\[
    |\sin(2r')/(2r')|+(30/\sqrt n+\delta^6) r'
                                    \le 5/(1+r').
\]
Indeed each height-azimuth rectangle has normalized area \(1/m\) and diameter at most \(30/\sqrt n\) on the radius-2 sphere, using \(|\sqrt u-\sqrt v|\le\sqrt{|u-v|}\). The uniform surface integral is the displayed sinc by using the direction of \(x-y\) as polar axis. The last inequality follows by multiplying through by \(1+r'\). This proves (D1), for example with \(K=10\).

Finally the coefficients at the \(Q_j\)'s do carry substantial power. The conditional average of \(4W(x+\gamma)e^{-iQ_j\cdot(x+\gamma)}\) has real part at least \(a/8\), uniformly in \(x\). In fact expand the sine to first order in \(a X_j\) with error at most \(a^2/2\). The constant term drops out, the linear term is \(a/2\) times the expected cosine of the other phases' sum with the factor \(a\). This last expectation is at least \(1-a^2(m-1)/4\) by \(\cos v\ge1-v^2/2\) and independence. Integrate in \(x\) to see that \(|\widehat W(Q_j)|\ge a/32\). Thus the power at the \(2m\) signed vectors alone is at least \(1/512\). In a fixed number of angular caps shrinking in radius to zero the fraction of these vectors goes to zero by the rectangle diameter and area bounds. Consequently the power remaining outside such caps is bounded below as \(\delta\to0\), even on the exact sphere. This example can have \(L\) tending to infinity and any use of the available Fourier modes of \(U\) below length 1.

## D.6. Tests

**Numerical.** decorrelation_phase.py tests rational character choices, a small exact phase average, product estimates, the first Fourier coefficients and sphere quadrature. At \(m=128\) the minimum measured real coefficient times \(4\sqrt m\) was above .38. decorrelation_weight.py tests shifted scalar and transverse blocks, the two independent references and the Hilbert–Schmidt difference inequality. It checks the spatial trace and local and far bounds in a finite cyclic example and the Fourier transform bounds for the 3D ball. These tests use enlarged parameters and small matrices. They do not test the constants in the asymptotic claim, or claim a gap for D.5.
