# A multiscale lower bound for complete Maxwell gaps

**Proved.** For \(0<\delta\le 1/2\) put \(h=\lceil100+\log(2/\delta)\rceil\). I obtain \(W_{\rm M}(\delta)\ge 10^{-254}\delta^{12}h^{-35}\), in particular a pure power with **any exponent strictly above 12**, with a cubic period cell of side at most \(10^{161}\delta^{-8}h^{19}\) in the requested wavelengths. I use the diagonal-tensor separation and scalar realization of the supplied attempt B. The improvement is to build a hierarchy of one-dimensional blocks and reuse only a short list of blocks at each length. The transfer matrices act on the hyperbolic plane. A capped variance estimate and a sampling argument make the hierarchy work simultaneously for all needed couplings and energies. At coupling \(\mu\), the block length used to count levels is proportional, up to logarithms, to \(\mu^{-1/2}\), which cancels the factor \(\sqrt\mu\) in the eigenvalue count. Thus even the small couplings created by polarization cost only logarithms in the count. The quadratic loss in converting scalar contrast into usable anisotropy remains.

## 1. Statement, units and inputs

**Theorem [proved].** With \(h\) as above, there is a measurable, real scalar dielectric on \(\mathbb R^3\) with
\(1\le\varepsilon\le 1+\delta\) and a period lattice \(L\mathbb Z^3\) for which a bounded component of the complement of the solenoidal magnetic spectrum has positive endpoints and
\[
 \frac{2(\lambda_+-\lambda_-)}{\lambda_++\lambda_-}
 \ \ge\ 10^{-254}\delta^{12}h^{-35},\qquad
 \frac{L\sqrt{\lambda_{\rm mid}}}{2\pi}\ \le\
 10^{161}\delta^{-8}h^{19}.
 \tag{1}
\]
No primitivity of this cell is required. All logarithms without a subscript are natural. In particular, for any \(\xi>0\),
\[
 W_{\rm M}(\delta)\ \ge\
 10^{-254}\max(102,35/\xi)^{-35}\,\delta^{12+\xi}.
 \tag{2}
\]
Indeed \(h\le 102+\log(1/\delta)\) and the maximum of
\(e^{-\xi x}(102+x)^{35}\) for \(x\ge0\) is attained at \(0\) or \(35/\xi-102\). For instance one can take \(p=12.01,\ c=10^{-379}\). There is no change to the definitions in the question.

**Provenance.** I use the following parts of the supplied `files/seed/attempt-B/NOTES.md` after rederiving them. These are its Lemma 1 (scalar realization), Proposition 2 (separation), the one-dimensional min–max observations in §3.3 and the monotonicity argument of Lemma 3 in §3.9. Proofs including the needed variants are below. The idea of using site randomness and a finite net stopped at first large transfer is also from that file. I do not invoke its quantitative theorem, its unitary representation estimates, the finite-gap prescription or any of the estimates from the other attempts. The separation is present already in [user8485720, *Maxwell Bethe–Sommerfeld*, paper/seed.tex](https://github.com/user8485720/maxwell-bethe-sommerfeld/blob/main/paper/seed.tex), subsection “Separation at physical squared frequency”, an unnumbered argument opened for this study. Its axially dependent terms can have different signs. I give the calculation here.

**Background theorems used.** Apart from elementary analysis, Fourier series and Hilbert space facts I use the following spectral theory, with numbering from K. Pankrashkin, [*Spectral theory of differential operators*, 2022 course](https://uol.de/f/5/inst/mathe/personen/konstantin.pankrashkin/spec22/spectral-2022-lectures.pdf), opened at the statements. Theorem 1.61 gives the self-adjoint operator of a densely defined closed lower semibounded symmetric form. Theorems 2.33 and 2.32 give compact resolvent from compact form embedding and the discrete eigenbasis in this setting. Theorems 5.1 and 5.2 give the eigenvalue min–max principle, including its form version. Details of the Bloch and weak-limit arguments used here are included. No homogenization, hyperbolic random walk, statistical learning or random operator theorem is required.

**Status convention.** In sections marked **proved** all mathematical statements and intermediate claims have that status unless locally marked otherwise. The computations in §10 are **numerical** and are not used to deduce (1).

## 2. Maxwell reductions [proved]

### 2.1 Fibers and actual gaps

For a uniformly positive bounded periodic dielectric tensor \(B\) we use the form
\(\int \overline{\operatorname{curl}H}\cdot B^{-1}\operatorname{curl}H\) on divergence-free \(H^1\) fields. Curl and gradient have equal squared \(L^2\) norms on such fields by Fourier transformation. The same holds in a quasi-periodic cell, with multipliers \(e^{iLk_j}\) across its faces. The forms are densely defined on the corresponding solenoidal \(L^2\) spaces and closed, with compact form embedding on a cell by Fourier tails. A positive cell eigenvalue satisfies the magnetic equation distributionally for unrestricted test fields, since the omitted gradient part pairs to zero on both sides. We include all three constant fields at \(k=0\), which only affects zero.

Here are details justifying the use of all fibers. Split Fourier space into \(k+2\pi m/L,\ m\in\mathbb Z^3\), with \(k\) in a reciprocal cube. This is a unitary reindexing with counting measure in \(m\) and Lebesgue measure in \(k\). The solenoidal constraint is pointwise orthogonality to the frequency. A periodic multiplier acts fiberwise, first for trigonometric polynomials and then by bounded a.e. approximation (one may convolve with product Fejér kernels). Thus the forms split. The resolvent at \(-1\) acts by the cell resolvents, as follows by solving the form equation on each cell and integrating. Measurability follows also by finite Fourier truncations with the transverse projections, converging by density in form norm and orthogonal projection in the shifted form inner product. Uniform separation from all fiber spectra on an open interval gives a resolvent there. In detail, for a real interior point \(z\) use the fiber inverses of \(I-(z+1)(M_B+1)^{-1}\), uniformly bounded by the cell eigenbasis expansion, and integrate. These inverses are measurable, e.g. by polynomial approximation to the inverse on their common compact spectral enclosure away from zero.

When \(k\ne 0\) modulo the reciprocal lattice, eigenvalues depend continuously on \(k\). Near any such \(k_0\), rotate each frequency's transverse plane from its direction at \(k_0\) to its direction at \(k\) by the smaller rotation. These unitaries differ from the identity by \(O_{k_0,L}(|k-k_0|)\) uniformly in \(m\), and the transported curls differ by \(O_{k_0,L}(|k-k_0|)\) as maps from the fixed form domain to \(L^2\). Min–max gives continuity. Hence each such eigenvalue belongs to the full spectrum. For example, an interval about it has a nonzero fiber spectral projection on a set of positive measure, as one sees also by applying a continuous cutoff to the bounded resolvents, using polynomials. Conversely, an open interval missed even by all the fibers with \(k\ne0\) is missed by the full spectrum since the remaining fiber has measure zero.

For a scalar medium in the required range, each ordered positive eigenvalue at \(k\ne0\) lies between the corresponding free eigenvalue divided by \(1+\delta\) and that free eigenvalue. Free positive values from these fibers are dense in \((0,\infty)\), by taking frequencies in \(\mathbb R^3\). This gives positive spectrum below and spectrum above any open spectral exclusion interval about a positive number. Moreover every actual gap satisfies
\(\lambda_+/\lambda_-\le 1+\delta\), since otherwise a free value strictly between \((1+\delta)\lambda_-\) and \(\lambda_+\) gives a contradiction. Relative width is increasing in the endpoint ratio. In particular any exclusion subinterval meeting \((0,2]\) used below gives a genuine gap of at least its relative width, with \(\lambda_{\rm mid}\le 3\), so the cell side in wavelengths is at most \(L\).

### 2.2 Diagonal medium and scalar realization

Write
\[
 a=\delta^2/512\le1/2048,\qquad
 g=\operatorname{diag}(-1,0,1),\qquad
 \beta_i=\beta(x_i),\qquad |\beta|\le a .
\]
Here \(\beta\) will be smooth real and \(L\)-periodic. Set
\[
 \widehat\varepsilon=\operatorname{diag}
 (1-\beta_2+2\beta_3,\ 1+\beta_1+\beta_3,\ 1+2\beta_1+\beta_2).
 \tag{3}
\]
In particular its \(j\)-th entry is independent of \(x_j\). Put
\[
 F=(1-\delta/8)^{-3},\qquad m=F(1-\delta^2/1000)/(1+3a),
 \qquad B=m\widehat\varepsilon .
\]
Then \(1<m<1.22\) and \(F(1-\delta^2/64)\le B_j<F\), since \(6/512+1/1000<1/64\). For the lower bound on \(m\), \(F\ge1+3\delta/8\) suffices. Set \(\rho_j=(1-B_j/F)^{1/2}\le\delta/8\). With \(S\) equal to \(+1,-1\) on successive half intervals of a unit period, let
\[
 \varepsilon_n(x)=F\prod_{i=1}^3(1+\rho_i(x)S(nx_i/L)),\qquad n\in\mathbb N .
 \tag{4}
\]
These are \(L\)-periodic in each coordinate and lie in \([1,1+\delta]\), since
\(6\operatorname{artanh}(\delta/8)\le 0.754\delta\le\log(1+\delta)\) by bounding the derivative of the first function and using concavity of the last.

Any compact positive interval missed by all the \(B\) fibers is missed by all fibers of \(\varepsilon_n\) for sufficiently large \(n\). To see this, suppose otherwise and take a sequence of cell eigenfields of norm one, \(n\to\infty,\ k_n\to k,\ z_n\to z\) in the indicated compact sets. Use periodic gauge, writing \(C_k=(\nabla+ik)\times\), and likewise for divergence. The \(H_n\) are bounded in \(H^1\) by the form bound and solenoidality. Pass to a strongly \(L^2\) convergent subsequence \(H_n\to H\), with
\[
 D_n=C_{k_n} H_n\rightharpoonup D=C_k H,\quad
 E_n=\varepsilon_n^{-1}D_n\rightharpoonup E,\quad
 C_{k_n} E_n=z_n H_n\to z H.
\]
The usual divergences of \(D_n\) and curls of \(E_n\) are bounded in \(L^2\). Use
\[
 w_n=\frac{1-\rho_j^2}{1+\rho_j S(nx_j/L)}\,{\bf e}_j .
\]
Then \(w_n\rightharpoonup{\bf e}_j,\ \varepsilon_n w_n\rightharpoonup B_j{\bf e}_j\), by expanding the finite products of square waves and averaging (every nonconstant product has a mean-zero oscillation in some coordinate). Here the fraction equals \(1-\rho_j S(nx_j/L)\). The usual curl of \(w_n\) and divergence of \(\varepsilon_n w_n\) are bounded, since none of these derivatives differentiates an oscillatory factor.

For weakly convergent \(L^2\) sequences on the torus with bounded divergence of the first and curl of the second, their dot products converge distributionally to the dot product of their limits. Indeed first multiply the first sequence by a smooth test function. Its longitudinal Fourier projection is precompact by the divergence bound and Fourier tails, as is the transverse projection of the second by its curl bound. The zero modes are finite dimensional. Orthogonality and strong-weak pairing then give the assertion, also for bilinear products by conjugation. Applied to
\(D_n\cdot w_n=(\varepsilon_n w_n)\cdot E_n\)
this gives \(D_j=B_j E_j\). Consequently \(\|H\|=1\) and \(H\) is a \(B\) eigenfield, a contradiction. The period in (4) is unchanged no matter how fine the oscillations must be. Scaling (3) by \(m\) divides squared frequencies by \(m\) and preserves relative width.

### 2.3 Exhausting the polarizations

Suppose a fiber for (3) has positive eigenvalue \(\lambda\). The nonzero electric field \(E=\widehat\varepsilon^{-1}\operatorname{curl}H\) solves
\(\operatorname{curl}\operatorname{curl}E=\lambda\widehat\varepsilon E\) and \(\operatorname{div}(\widehat\varepsilon E)=0\), in physical quasi-periodic gauge. Its solution space is finite dimensional, by the injection \(E\mapsto\operatorname{curl}E\) into the magnetic eigenspace. All solutions are smooth. Here are details to avoid a regularity assumption. On the nonzero frequencies let \(P\) be longitudinal projection, and put it zero on any zero frequency. Then \((I-P)E\in H^1\) by the curl bound, and
\[
 [I+P(\widehat\varepsilon-I)]E=(I-P)E .
\]
The left operator has inverse on \(L^2\) by \(3a<1\) and preserves regularity of the right side under inversion. Indeed first differences divided by the step give the same equation for the difference quotient, with an additional bounded term from the differentiated smooth multiplier times a translate of \(E\). Uniform \(L^2\) bounds imply \(H^1\) by Fourier series. Applying this to derivatives in succession proves the higher orders. Iterate with the curl equation, which gives two more derivatives on the transverse part whenever its right side is in the current Sobolev space.

Write \((\alpha_1,\alpha_2,\alpha_3)=(-\beta_1,-\beta_2,\beta_3)\), \(S_0=\sum g_i\alpha_i,\ T_0=\sum\alpha_i\), with \(g_i\) the entries of \(g\). Thus \(\widehat\varepsilon_j=1+S_0-g_j T_0\). As \(\partial_j S_0=g_j\partial_j T_0\), on the electric solution space we have, with \(\Psi=-\operatorname{div}(gE)/(\lambda(1+S_0))\),
\[
 \operatorname{div}(gE)=-\lambda(1+S_0)\Psi,\qquad
 \operatorname{div}E=-\lambda T_0\Psi .
\]
It follows that \(E\mapsto gE-\nabla\Psi\) preserves the space. Indeed the \(j\)-th component of \(\operatorname{curl}\operatorname{curl}(gE)\) is
\[
 \partial_j\big(\operatorname{div}(gE)-g_j\operatorname{div}E\big)
       +\lambda \widehat\varepsilon_j g_j E_j
 =\lambda \widehat\varepsilon_j(g_j E_j-\partial_j\Psi),
\]
since \(\partial_j\widehat\varepsilon_j=0\). In the \(\widehat\varepsilon\)-weighted inner product the gradient term pairs to zero with every solution. This map is therefore a self-adjoint compression of \(g\). Take a nonzero eigenvector and write
\[
 (g_j-\nu) E_j=\partial_j\Psi,\qquad -1\le\nu\le1.
\]

* If \(\nu=g_j\), then \(\partial_j\Psi=0\) and \(-\Delta\Psi=\lambda\widehat\varepsilon_j\Psi\). If \(\Psi=0\), only \(E_j\) can be nonzero, \(\partial_j E_j=0\) and \(-\Delta E_j=\lambda\widehat\varepsilon_j E_j\). Either way this gives a nonzero two-dimensional quasi-periodic solution. Call this case **E**.
* Otherwise \(\Psi\ne0\). For \(D_i=-(g_i-\nu)^{-1}\partial_i^2-\lambda\alpha_i\), the two divergences give \(\sum D_i\Psi=0,\ \sum g_iD_i\Psi=\lambda\Psi\). Expand in the product eigenbasis of the three one-dimensional operators on their quasi-periodic intervals. Each is a nonzero real multiple of a lower semibounded Schrödinger operator with compact resolvent. Testing against a basis element of nonzero coefficient yields eigenvalues \(c_i\) with \(\sum c_i=0,\ \sum g_i c_i=\lambda\). With \(u=-c_1/\lambda\) this yields case **S**, three nonzero one-dimensional quasi-periodic solutions of
\[
 -\psi_1''=\lambda(1+\nu)(u+\beta)\psi_1,\quad
 -\psi_2''=\lambda\nu(1-2u+\beta)\psi_2,\quad
 -\psi_3''=\lambda(1-\nu)(1-u+\beta)\psi_3 .
 \tag{5}
\]
These are necessary alternatives for every fiber, with no choice of polarization discarded.

## 3. The one-dimensional goal [proved in §§4–7]

For \(s=\mu^{-1/2}>0,\ \sigma=\pm1\), consider
\[
 -\psi''=\mu(e+\sigma Q)\psi,\qquad
 \Phi=(\psi,s\psi'),\quad
 \Phi'=s^{-1}
 \begin{pmatrix}0&1\\-e-\sigma Q&0\end{pmatrix}\Phi .
 \tag{6}
\]
Transfer matrices \(G\) on \(\Phi\) have determinant one. Norms of matrices are Euclidean operator norms. For a fixed interval and \(|Q|\le a\) on it, let \(f(\mu)\) denote any one ordered Dirichlet eigenvalue of \(-\mu^{-1}\partial^2-\sigma Q\). Min–max gives, for all \(\mu,\mu'>0\),
\[
 f\text{ is nonincreasing},\quad
 |\mu'f(\mu')-\mu f(\mu)|\le a|\mu'-\mu|.
 \tag{7}
\]
The second assertion compares the bounded potentials in \(-\partial^2-\sigma\mu Q\). This works equally well for fixed quasi-periodic conditions. In particular
\[
 \mu' |f(\mu')-f(\mu)|\ge (f(\mu)-a)|\mu'-\mu|,
 \quad
 \mu' |f(\mu')-f(\mu)|\le (|f(\mu)|+a)|\mu'-\mu|.
 \tag{8}
\]

Write \(\lceil x\rceil_2\) for the least power of two at least \(x\), and set
\[
\begin{split}
 B_0&=\lceil 10^{60}a^{-2}h^5\rceil_2,\qquad
 r=\lceil 10^{11}h^4\rceil_2,\qquad L_j=B_0r^j,\\
 K&=10^{12}h^5,\qquad M=10^8h,\qquad N=\exp(100h),\\
 s_*&=10^6 K B_0,\qquad \mu_*=s_*^{-2},\qquad
 J=\min\{j\ge0:2r^j\ge s_*\},\qquad L=L_J,\\
 A_0&=200K B_0,\qquad D_0=200K B_0 r h,\qquad \tau=10^4/N .
\end{split}
\tag{9}
\]
Here and below powers of two for lengths just simplify alignment.

**One-dimensional lemma.** There is a real smooth \(L\)-periodic \(\beta\) with \(|\beta|\le a\), and for each sign there is a list of at most \(D_0\) functions \(f\) satisfying (7), of which at most \(A_0\) are designated the short list. If (6) with \(Q=\beta\) has a nonzero quasi-periodic solution with
\[
 \mu_*\le\mu\le5,\qquad -a\le e\le1+2a ,
\]
then \(|e-f(\mu)|\le\tau\) for one of the functions. When \(\mu\ge1/2\) one can use the short list.

The main point is that both counts scale as \(a^{-2}\) up to logarithms. We first show how to reuse a finite collection of random blocks without losing much of their transfer growth. We then make one periodic potential, with a common initial segment in every block of a given length. Finally we cut at large transfers in those segments.

## 4. Hyperbolic dispersion [proved]

### 4.1 Geometry

Use the space \(\mathcal H\) of real symmetric positive \(2\times2\) matrices of determinant one. Identify \((x_0,x_1,x_2)\) with
\(\left(\begin{smallmatrix}x_0+x_1&x_2\\x_2&x_0-x_1\end{smallmatrix}\right)\), and put
\([x,y]=x_0y_0-x_1y_1-x_2y_2\). Then \(\mathcal H\) is the upper sheet \([x,x]=1,\ x_0>0\). Write
\[
 d(x,y)=\operatorname{arcosh}[x,y],\qquad Gx=GxG^{\mathsf T}
 \quad(G\in{\rm SL}_2(\mathbb R))
\]
where on the right the action is by congruence on matrices. The action preserves the form by polarization of the determinant and is transitive by positive square roots. Write \(o\) for the identity. We have
\[
 d(o,Go)=2\log\|G\| ,
 \tag{10}
\]
by the reciprocal singular values. The triangle inequality follows by moving the intermediate point to \(o\) and using \([x,y]\le\cosh(d(o,x)+d(o,y))\).

For every finitely supported positive measure \(m\) of mass \(m_0>0\), let \(V(m)\) be the minimum over \(z\) of \(\int d^2(x,z)\,dm(x)\), and \(b(m)\) its minimizer. Closed balls are compact. We will use
\[
 \int d^2(x,z)\,dm(x)\ \ge\ V(m)+m_0 d^2(b(m),z).
 \tag{11}
\]
Indeed join the minimizer to \(z\) by \(y(t)=b\cosh t+v\sinh t\), where \([b,v]=0,\ [v,v]=-1\), choosing \(v=(z-b\cosh D)/\sinh D,\ D=d(b,z)>0\). Then \(d(y(t),y(t'))=|t-t'|\). For \(u(t)=d(x,y(t))\), \((\cosh u)''=\cosh u,\ |u'|\le1\) wherever \(u>0\), and
\((u^2/2)''=(u')^2+u\coth u\,(1-(u')^2)\ge1\). If the line passes through \(x\), \(u^2\) is simply a squared linear function. Integrate twice from the minimum to get (11), also showing uniqueness.

### 4.2 Product estimate

For an isometry-valued random variable \(G\) of finite support, let \(\mathcal D(v,p)\) mean
\[
 \inf_{x,z\in\mathcal H}\mathbb E\min\{d^2(Gx,z),v/p\}\ge v.
 \tag{12}
\]
It implies \(\mathcal D(v',p)\) for \(0<v'\le v\) by dividing by \(v\). Multiplication on either side by fixed isometries preserves the estimate. The cap is useful because we need a bound which survives replacing a law by a short sample from that law.

**Product lemma.** Let \(0<p\le q\le10^{-4}\), \(n\ge128 q/p\). Suppose \(G_1,\ldots,G_n\) are independent, each satisfying \(\mathcal D(v,p)\). Then, with \(T=nv,\ R^2=T/(2q)\), for every \(x,z\),
\[
 \mathbb E\min\{d^2(G_n\cdots G_1x,z),R^2\}\ge (1-50\sqrt q)T.
 \tag{13}
\]
The laws can differ.

*Proof.* Put \(Y_i=G_i\cdots G_1x,\ Y_0=x\) and \(C(w,y)=\min\{d(w,y),R\}\), also a distance. Suppose the left side is less than \(T\). There are deterministic centers \(x_i\) with
\(\mathbb E C^2(Y_i,x_i)\le T,\ x_0=x,\ x_n=z\). For \(0<i<n\), take \(x_i=Z_i^{-1}z\) for a suitable fixed realization of the independent suffix \(Z_i=G_n\cdots G_{i+1}\), by averaging. With \(Z_i\) random again, for any fixed \(w\),
\[
 \mathbb E_{Z_i} C(Z_iw,z)\ \ge\ C(w,x_i)-2\sqrt T .
 \tag{14}
\]
Indeed use the triangle inequality through an independent prefix \(Y_i\) and \(Z_i^{-1}z\), and the two second moment bounds.

Set \(b=R/4,\ t=2\sqrt T/b=2\sqrt{32q}\). Stop a path at the first \(i\) with \(d(Y_i,x_i)>b\). Let \(E_i\) be the integral of \(C^2(Y_i,x_i)\) on paths **first** stopped at \(i\). By (14), conditional on such a prefix the expected final cost is at least \((1-t)^2 C^2(Y_i,x_i)\), by squaring the positive lower bound. Thus the total stopped probability is at most
\[
 T/((1-t)^2 b^2)=32q/(1-t)^2\le42q .
\]
Write \(m_i\) for the unnormalized law of the survivors at \(i\), \(M_i\) for its mass, \(W_i=V(m_i),\ c_i=b(m_i)\). Then \(M_i\ge1-42q,\ W_i\le T\), and \(d(c_i,x_i)\le 2\sqrt T\) by (11), since the surviving costs about \(x_i\) are uncapped.

We claim
\[
 W_i+(1+t)^2 E_i\ \ge\ W_{i-1}+M_{i-1}v.
 \tag{15}
\]
Fix an outcome \(G\) of step \(i\). If \(d(Gx_{i-1},x_i)\le2b\), all incoming survivors map within \(3b<R\) of \(x_i\). Integrate \(d^2(Gw,c_i)\) over them. By (11) this is at least
\[
 W_{i-1}+M_{i-1}\min\{d^2(Gc_{i-1},c_i),v/p\}.
\]
For a newly stopped path its cost in this integral is at most \((1+t)^2 C^2(Gw,x_i)\). If instead \(d(Gx_{i-1},x_i)>2b\), all incoming paths stop. Integrate \(C^2(Gw,x_i)\) this time. The same lower bound holds, because
\[
 M_{i-1} b^2\ge T+M_{i-1} v/p
\]
by \(T/b^2=32q,\ (v/p)/b^2=32q/(np)\le1/4\). Averaging, using independence from the incoming law and (12) at \(c_{i-1},c_i\), proves (15).

The final cost is at least \(W_n+(1-t)^2\sum E_i\). Summing (15), it is therefore at least
\[
 (1-42q)\frac{(1-t)^2}{(1+t)^2} T\ \ge\ (1-50\sqrt q) T.
\]
Here \((1-t)^2/(1+t)^2\ge1-4t\). This proves (13). In particular at \(q=10^{-4}\) the probability of squared displacement at least \(T/4\) is at least \(q/2\), by the cap \(T/(2q)\). \(\square\)

### 4.3 Sampling a list

Put
\[
 p=10^{-4}/h^2,\qquad \alpha=1/(20h).
\]
For any law of finite support on the matrices take \(K\) independent samples and use their uniform empirical law \(P_K\), allowing repetitions. Except on an event of probability at most
\[
 2(2K+1)^{10}\exp(-K\alpha^2 p/32)<\exp(-1000h),
 \tag{16}
\]
for every \(x,z\in\mathcal H,\ c>0\) we have, with \(F(G)=\min\{c\,d^2(Gx,z),1\}\),
\[
 P_K F\ge(1-\alpha)P F-\alpha p .
 \tag{17}
\]
Here \(P\) means expectation in the original law. Indeed all level sets \(\{F>u\},\ 0<u<1\), are affine halfspaces in nine real coordinates, the entries of the \(3\times3\) matrix for congruence in the Lorentz coordinates. This follows by taking \(\cosh\) and using \([Gx,z]\). On any \(2K\) points the number of different selections by these halfspaces is at most \((2K+1)^{10}\). In the ten coefficients of an affine functional, each point gives a hyperplane. The region count for \(m\) hyperplanes in dimension \(d\) is at most \(\sum_{i=0}^d {m\choose i}\), by adding the last hyperplane and counting the regions induced on it, with initial count 1 at \(d=0\) or \(m=0\). Strict selections on finitely many points can be moved off boundaries by perturbing the constant.

For clarity, if the bound in (17) fails on a halfspace of probability \(P_0\), write \(u\) for its empirical frequency and choose one failing halfspace using the first sample alone. An independent second sample has frequency \(u'\) on it with
\(|u'-P_0|\le\alpha(P_0+p)/2\) with probability at least \(1/2\), by the variance bound \(P_0/K\) and \(K\alpha^2p\ge2\). Thus \(u'-u>\alpha(u'+u+p)/7\). Independently swap the two samples within corresponding pairs, which preserves the joint law. Conditional on the pooled, paired observations, for a fixed selection the difference is a sum of at most \(K m\) independent symmetric signs divided by \(K\), where \(m=u+u'\) is swap-invariant. For \(m>0\) the upper tail at \(d>0\) is at most \(\exp(-K d^2/(2m))\), by \(\cosh z\le e^{z^2/2}\) and exponential Markov. At \(d=\alpha(m+p)/7\) this is at most \(\exp(-K\alpha^2p/32)\) since \((m+p)^2/m\ge4p\). For \(m=0\) failure of the difference test is impossible. Union over selections, with the factor two for the second sample, gives (16). Integrate over the level \(u\) to obtain (17). In (16) the exponent before the prefactor is \(7812.5h\), and \(\log K\le h\).

We will apply this with \(c=p/v_j\) for a number \(v_j\) depending on the parameters. If the left side of (12) before sampling is at least \((1+1/(4h))v_j\) with cap \(v_j/p\), then the empirical law satisfies \(\mathcal D(v_j,p)\), since
\((1-\alpha)(1+1/(4h))-\alpha\ge1\).

## 5. A short binary site [proved]

Let \(b=a/3\). On two successive intervals of length \(w\), either do nothing or add \(+b,-b\) to \(Q\), equiprobably. Assume the background and the modified \(Q\) have modulus at most \(a\), and \(|e|\le2\). If
\[
 2^{-16}\le t=w/s\le1/200,
\]
the transfer through this pair satisfies \(\mathcal D(10^{-22}a^2,p)\), and in fact for every \(x,z\), with probability at least \(1/2\),
\[
 d^2(Gx,z)\ge b^2t^4/4 .
 \tag{18}
\]

To prove it, change to position in units \(w\) and derivative in those units, a conjugation of the transfers. In this coordinate \(0\le y\le2\) the background and switched fundamental matrices \(U,V\) have generators
\[
 \begin{pmatrix}0&1\\-t^2(e+\sigma Q)&0\end{pmatrix}
\]
with the respective profiles. Both transfers (and inverses) up to \(y\) have norms \(\le e^y\), where the exponential here uses Euler's number. Both differ from \(D(y)=\left(\begin{smallmatrix}1&y\\0&1\end{smallmatrix}\right)\) by at most \(3t^2 y\exp y\), by variation of constants, and the analogous bound holds for their inverses by backward propagation. Put \(H_1=U(2)^{-1}V(2)\), and let \(S_1\) be \(+1,-1\) on the two halves. Differentiating \(U^{-1}V\) gives
\[
 F_1=\frac{H_1-I}{\sigma b t^2}=-\int_0^2 S_1(y) U(y)^{-1}{\bf E}_{21}V(y)\,dy .
\]
Replacing \(U,V\) by \(D,D\) gives \(F_0=\left(\begin{smallmatrix}-1&-2\\0&1\end{smallmatrix}\right)\) and the error is bounded by \(24\exp(4)t^2<0.033\). Thus \(\det F_1\le-1/2\), by expanding in the two columns with \(\|F_0\|\le2.5\). As \(\det H_1=1\),
\[
 \operatorname{tr} H_1=2-\det(H_1-I)\ge2+b^2t^4/2 .
\]
The larger eigenvalue of \(H_1\) is at least \(\exp(bt^2/2)\), since \(2\cosh(x/2)\le2+x^2/2\) for \(0\le x\le1\). This eigenvalue bound holds also for the quotient of the original transfers. By (10) any real unimodular matrix with spectral radius at least \(\rho\) moves every point at distance at least \(2\log\rho\), since one can conjugate that point to \(o\). Thus the two possible images are at least \(bt^2\) apart, proving (18). The stated \(\mathcal D\) follows since \(b^2t^4/8\ge10^{-22}a^2\).

The ability to use an arbitrary background here allows a much longer site to be added on top of shorter blocks. The constancy of each half of the added profile is important for preserving the shorter-block estimates.

## 6. Hierarchy of blocks [proved]

### 6.1 Parameters, grids and induction claims

For later arithmetic, \(h\ge102,\ \log K\le h,\ \log r\le h,\ \log B_0\le5h,\ \log s_*\le7h,\ J\le h,\ \log L\le13h\). Indeed the two roundings cost at most a factor two,
\(\log a^{-2}=2\log512+4\log(1/\delta)\le 4h-390\), and substitution gives these log bounds using \(\log h/h\le\log(102)/102\). In particular \(J\le1+7h/\log r\le h\) and \(L\le B_0 r s_*\). Also
\[
 2r\le 1024 B_0,\qquad s_*\le1024 L_2 ,
 \tag{19}
\]
by \(r\le2\cdot10^{11}h^4,\ r^2\ge 10^{22}h^8,\ 10^6 K=10^{18}h^5\).

Take grids with endpoints and mesh at most \(\exp(-250h)\) in \(s^{-1}\in[1/s_*,\sqrt5]\) and in \(e\in[-1,3/2]\), by dividing into equal subintervals with the least adequate number. At level \(j\), include also every shift of the energy grid by \(c b\) with \(c\in\mathbb Z,\ |c|\le(2-j)_+\). We always include both signs. These are at most \(\exp(501h)\) parameter triples at each level. The fine grid will only cost a logarithm in the probability estimates.

At each level \(0\le j\le J\) we select \(K\) piecewise constant profiles on \([0,L_j]\), with repetition allowed. They share a fixed prefix, meaning an initial part identical in all profiles of that level. The rest will be called the tail. Level zero uses amplitudes of modulus at most \(b\). Each level \(j\ge1\) consists of \(r\) whole level \(j-1\) profiles with a possible added constant per child from \(\{0,\pm b\}\) at \(j=1,2\) only. Thus the profile at any stage has modulus at most \(3b=a\).

There are two requirements on the grid of level \(j\).

1. For \(s\le2r^j\) the common prefix contains a subinterval with transfer norm at least \(2N\).
2. For \(s\le1024 L_j\) the transfer over a whole profile chosen uniformly from the list satisfies \(\mathcal D(v_j,p)\), where
\[
 v_j=10^{-26}(1-2/h)^j\,\frac{a^2 L_j}{h s}.
 \tag{20}
\]
All grid parameters already have \(s\le s_*\). The second requirement supports the induction. The first gives the eventual short spectral lists.

### 6.2 Choosing the common prefix

At level zero use length \(B_0/2\) and place \(M\) consecutive groups each of \(n=\lfloor B_0/(200M)\rfloor\) independent sites of §5 with \(w=1/512\), on zero background, filling unused space with zeros. For \(1/\sqrt5\le s\le2\) these sites satisfy the hypothesis of §5. At level \(j\ge1\) use a prefix of \(R_j=\lfloor r/h\rfloor\) children, all independent uniform choices from the preceding list. Use \(M\) disjoint consecutive groups of \(n=\lfloor R_j/M\rfloor\) children, ignoring the surplus for this estimate. No new constant offsets are added inside this prefix. At \(s\le 2r^j\), (19) gives \(s\le1024 L_{j-1}\), and the current grid is a subset of the preceding grid, so the children have (20) at their level.

In either case apply (13) to a group, at \(q=10^{-4}\). We have \(n\ge128h^2=128q/p\) and \(T\ge10^{18}h^2\). At level zero these follow from \(n\ge B_0/(400M)\) and \(v=10^{-22}a^2\). At level \(j\ge1\) use \(n\ge r/(4hM)\ge250 h^2\), \((1-2/h)^h\ge1/10\) (use \(\log(1-y)\ge-y/(1-y)\)), and
\[
 n v_{j-1}\ge 10^{-27}\frac{a^2 B_0}{8h^2 M}.
\]
Thus with probability at least \(q/2\) a particular group has \(d(o,Go)\ge\sqrt{T/4}>2\log(2N)\). By (10) this suffices. For each parameter, failure in all independent groups has probability at most \(\exp(-Mq/2)=\exp(-5000h)\). Union over the grid proves that a single prefix works. Fix it before choosing the tail.

### 6.3 Choosing and sampling the tail

At level zero start with a zero tail. At the other levels start with \(r-R_j\) independent uniform choices from the preceding list. To provide dispersion for new, larger \(s\), add the following independent binary sites in the tail at levels \(0,1,2\). Level \(j\ge3\) needs none by (19).

Let \(P=0\) at \(j=0\) and \(P=L_{j-1}\) otherwise. For every dyadic \(d\) from \(1/4\) (if \(P=0\)) or \(1024P\) (otherwise) through \(1024 L_j\), allocate a consecutive group of
\[
 n_d=1+\left\lfloor\frac{L_j}{h d}\right\rfloor
 \quad\text{sites with half-length}\quad
 w_d=
 \begin{cases}
 d/32768,&P=0,\\
 P\lceil d/(32768P)\rceil,&P>0.
 \end{cases}
\]
Lay all groups one after the other from the start of the tail. The sites act as in §5 by adding \(0,0\) or \(+b,-b\). At positive levels the offsets are constant on whole children. They fit. There are at most \(10h\) bins (use \(\log B_0\le5h,\ \log r\le h\)) and \(\sum d\le2048 L_j\). The total length divided by \(L_j\) is bounded by
\[
 \frac{2(2048+10)}{32768}
 +\frac{2(1+\log_2 r)}{r}+\frac{4}{1024h}<\tfrac12 .
\]
Indeed the last two terms cover the rounding by \(P\) using the geometric sum of \(1/d\) for \(P>0\). For \(d\le s<2d\), \(2^{-16}\le w_d/s\le1/32768+1/1024<1/200\).

We now show, for each grid parameter with \(s\le1024 L_j\), that the random profile with this fixed prefix and random tail satisfies
\[
 \inf_{x,z}\mathbb E\min\{d^2(Gx,z),v_j/p\}
 \ \ge\ (1+1/(4h))v_j .
 \tag{21}
\]
In this formula \(d(\cdot,\cdot)\) again denotes distance.

*New range.* This is all \(s\) at level zero, or \(s\ge1024P\) for \(j=1,2\). Condition on the whole starting profile and all sites outside the group with \(d\le s<2d\). Within the group the site transfers are independent with arbitrary fixed backgrounds, and the exterior transfers are fixed. We have \(v_j\le10^{-26} n_d a^2\). For \(n_d\ge128\) apply (13) with \(q=p\) and \(v=2v_j/n_d\le10^{-22}a^2\), using §5 and the downward closure of \(\mathcal D\). The cap is exactly \(v_j/p\) and the resulting bound is at least \(2(1-50\sqrt p)v_j\). For fewer sites, condition on all but one and use (18), with
\(v_j\le128\cdot10^{-26}a^2\). Both prove (21).

*Inherited range.* Here \(j\ge1,\ s\le1024P\). Condition on the new site choices, leaving the child choices in the tail independent. Each constant offset \(c b\) changes \(e\) to \(e+\sigma c b\), included in the previous grid by construction. Every child therefore satisfies \(\mathcal D(v_{j-1},p)\) at these parameters. There are \(n=r-R_j\ge128\) such children. Apply (13) with \(q=p\) and \(v=v_{j-1}\). Since \(v_j=(1-2/h)r v_{j-1}\ge n v_{j-1}/2\), the cap in (21) is sufficient. The lower bound follows from
\[
 (1-50\sqrt p)(1-1/h)\ge (1+1/(4h))(1-2/h).
\]
These arguments condition differently at different parameters and bound the same unconditional law.

Take \(K\) independent samples from the resulting profile law. For each grid triple use (16)–(17) for their transfer matrices. Union over the grid costs at most \(\exp(501h)\), so a list satisfying requirement 2 exists and retains the common prefix. This completes the induction.

### 6.4 Passage from the grid

Choose any final profile and extend it \(L\)-periodically, calling it \(Q\). For each \(j\) the line is tiled by length \(L_j\) blocks from its list, each shifted by one constant \(cb,\ |c|\le(2-j)_+\) with integer \(c\). This statement follows down the hierarchy because every later offset is constant on the whole block.

For \(1/\sqrt5\le s\le s_*,\ -1\le e\le3/2\), either sign, use any \(j\) with \(s\le2r^j\). Then **each** such block contains a subinterval in its prefix with norm at least \(N\). Choose the next grid point above or equal to \(s^{-1}\) and a nearest energy grid point, with the corresponding shift \(\sigma cb\). The grid prefix property applies because the grid value of \(s\) is no larger. On the successful grid subinterval stop at the first point where the norm from its start is \(2N\). The inverse norm is the same in dimension two. Along this stopped interval the two generators in (6) differ by at most \(6\exp(-250h)\). Writing the actual transfer as grid transfer times \(Y\), we have \(Y'=G_{\rm grid}^{-1}(\mathcal A-\mathcal A_{\rm grid})G_{\rm grid}Y\), where \(\mathcal A\) denotes the generator. Integration gives
\[
 \|Y^{-1}\|\le\exp(24N^2 L\exp(-250h))<2 .
\]
This proves the assertion without any upper bound on transfers past the stopping point.

## 7. Cutting at large transfers and counting short intervals [proved]

We prove the one-dimensional lemma of §3. First suppose a nonzero quasi-periodic solution exists for the piecewise constant \(Q\) with energy \(-0.01\le e\le1.1\). Normalize \(\sup |\Phi|=1\). This is a maximum, by quasi-periodicity. Take \(j\) least with \(2r^j\ge s\), and use the tiling from §6.4. Rescale position to \(y=x/s\), so \(\Phi=(\psi,\partial_y\psi)\) and the equation is
\[
 (-\partial_y^2-\sigma Q(sy)-e)\psi=0 .
\]
Within each prefix take a subinterval \([a_i,b_i]\) with transfer \(G_i\) of norm \(\rho_i\ge N\), indexed in increasing order of the blocks. Its rescaled length exceeds two since the generator has norm at most two.

On \([a_i,b_i]\) split \(\psi=l_i+r_i^{\,\circ}\) by the right singular vectors of \(G_i\) at \(a_i\), assigning the contracting vector to \(l_i\) and the expanding vector to \(r_i^{\,\circ}\). These are actual solutions on the subinterval. Both endpoint vectors of \(\psi\) have norm at most one, and the two output singular directions are orthogonal. Thus
\[
 |\Phi_{l_i}(b_i)|\le1/N,\qquad
 |\Phi_{r_i^{\,\circ}}(a_i)|\le1/N .
 \tag{22}
\]
This uses no bounds on how big either summand might be in the interior.

Build a function \(w_i\) on block \(i\) followed by the common prefix of block \(i+1\), including the respective offsets. In rescaled coordinates take \(r_i^{\,\circ}\) from \(a_i\) to \(b_i\), the original solution from \(b_i\) to \(a_{i+1}\), then \(l_{i+1}\) to \(b_{i+1}\), and zero elsewhere, with the following smooth joins needed for an \(H^2\) function. Write \(c(t)=3t^2-2t^3\) for \(0\le t\le1\), continued constantly as 0 and 1 on the left and right. On the two cut intervals use the formulas
\[
\begin{array}{ll}
 [a_i,b_i]: & c(y-a_i) r_i^{\,\circ}+ (1-c(b_i-y)) l_i,\\[2pt]
 [a_{i+1},b_{i+1}]: & c(b_{i+1}-y)l_{i+1}+(1-c(y-a_{i+1})) r_{i+1}^{\,\circ}.
\end{array}
\tag{23}
\]
At the two joins to \(\psi\), both values and first derivatives match. These extra terms at the inner ends are included even when \(G_i\) has very large norm. The functions have zero value and first derivative at the outer ends, and their extensions by zero satisfy
\(\sum_i w_i=\psi\), also for first derivatives. At most two are present at any point.

The residual on the four unit strips is bounded by
\((2\cdot2+6)\exp(2)/N\) pointwise by (22), since only a small summand is differentiated by a cutoff and propagation by at most one unit costs at most \(\exp(2)\). Hence its \(L^2(dy)\) norm is at most \(150/N\). At a point of maximum one of the \(w_i\) has \(|(w_i,w_i')|\ge1/2\). This one has \(\|w_i\|_2\ge1/20\). Indeed with \(d_0=\|w_i\|_2\) we have
\(\|w_i''\|_2\le2d_0+150/N\) and
\(\|w_i'\|_2^2\le d_0\|w_i''\|_2\); integration from zero boundary data gives
\[
 \sup |(w_i,w_i')|^2\le 2\|w_i'\|_2(d_0+\|w_i''\|_2),
\]
less than \(1/4\) if \(d_0<1/20\). By expansion in the Dirichlet eigenbasis, \(e\) is within \(3000/N\) of an eigenvalue for this finite interval. Undoing the rescaling gives a function \(f(\mu)\) of exactly the type in §3.

The interval consists of one of \(K\) possible words and a fixed prefix, with at most five possible offsets on each part. Thus at a given level there are at most \(25K\) interval profiles. Length in the original coordinate is at most \(2 L_j\). In the indicated energy range the free Dirichlet lower bound \((n\pi s/(2L_j))^2-a\) shows \(n\le2L_j/s\). For \(j=0\) this is at most \(2\sqrt5 B_0\); for \(j>0\) it is at most \(r B_0\) since \(s>2r^{j-1}\). Taking all indices through the corresponding floors gives at most \(A_0\) functions at level zero and at most \(D_0\) in total per sign, using \(J\le h\). The lists are fixed functions on \((0,\infty)\) even if a particular label is needed only on one parameter subinterval. Level zero suffices if \(\mu\ge1/2\).

Finally take a smooth real periodic mollification \(\beta\) of \(Q\) with \(\|\beta-Q\|_{L^2(0,L)}\le1/N\) and \(|\beta|\le a\). For a quasi-periodic solution for \(\beta\) of norm one and \(-a\le e\le1+2a\), the energy identity gives \(\|\psi'\|_2\le\sqrt{5(1+3a)}\) in the original coordinate, so
\(\sup|\psi|^2\le L^{-1}+2\|\psi'\|_2<6\). The residual for the operator with \(Q\) is at most \(3/N\) in that same fiber. Thus there is an actual \(Q\) fiber eigenvalue within \(3/N\), in the range just treated. This proves the lemma with \(\tau=10^4/N\). \(\square\)

## 8. Complete spectral exclusion [proved]

Consider \(1\le\lambda\le2\) in §2.3. We now only need the short and full lists in §3 and inequalities (7)–(8).

### 8.1 Exceptional and small couplings

In case E, a product basis in the other two variables gives one of the equations
\[
 2e_1^+(2\lambda)+e_2^+(\lambda)=1,\quad
 2e_3^+(2\lambda)+e_2^-(\lambda)=1,\quad
 e_1^+(\lambda)+e_3^+(\lambda)=1 .
 \tag{24}
\]
Each \(e_i^\sigma(\mu)\) denotes some cell eigenvalue of \(-\mu^{-1}\partial^2-\sigma\beta\) with the appropriate multiplier. The lower bound \(-a\) places them all in \([-a,1+2a]\). They can be replaced by short-list functions with total error at most \(3\tau\).

In case S put \(A=\lambda(1+\nu),\ B'=\lambda(1-\nu),\ C=\lambda|\nu|\), \(\sigma=\operatorname{sgn}\nu\). Then
\[
 e_1^+(A)=u,\qquad e_3^+(B')=1-u,\qquad e_2^\sigma(C)=\sigma(1-2u).
 \tag{25}
\]
Again each value is in \([-a,1+2a]\) by the three lower bounds. We have \(A+B'=2\lambda,\ |A-B'|=2C\), so at most one coupling is strictly below \(1/2\). If \(C<\mu_*\), replace the first two values by short-list functions, then move both arguments to \(\lambda\). This gives the third equation of (24) with error at most \(3\tau+10\mu_*\) by (8). If \(B'<\mu_*\), then \(\sigma=+1\), \(2e_1^+(A)+e_2^+(C)=1\), and \(|A-2\lambda|=B',\ |C-\lambda|=B'\). Use (8) again to get the first equation with short-list functions and the same error. If \(A<\mu_*\), interchange 1 and 3, take \(\sigma=-1\), and use the second equation. For these moves the new argument is at least one and the old function value has modulus at most \(1+2a+\tau\).

This covers all the cases so far by at most \(3A_0^2\) intervals. To see their lengths, for any fixed choice let \(F(\lambda)\) be the replaced left hand side of (24). By (7),
\[
 |\lambda' F(\lambda')-\lambda F(\lambda)|\le3a|\lambda'-\lambda|.
\]
Thus any two solutions up to error \(\zeta=3\tau+10\mu_*\) satisfy
\((1-3a)|\lambda'-\lambda|\le4\zeta\), so each interval can have length at most \(100(\tau+\mu_*)\).

### 8.2 The three non-small couplings

Here all three couplings are at least \(\mu_*\), and at most one needs the full list. Record \(\sigma\), which coupling if any is below \(1/2\), and the three functions \(f_i\) approximating (25) within \(\tau\). This gives at most
\(2A_0^3+6A_0^2D_0\le8 A_0^2D_0\) labels.

**Diameter bound.** All \(\lambda\)'s associated to one label lie in an interval of length \(200\tau\). For \(\sigma=+1\), denote the two outer couplings by \(X=A,\ Y=B'\) so \(X-Y=2C\). Write \(f_X,f_Y,f_C\) for \(f_1,f_3,f_2\). For \(\sigma=-1\) use \(X=B',\ Y=A\), interchange the two outer functions, and replace \(u\) by \(1-u\). With \(u\) denoting the new parameter in that case we have in both cases
\[
 |f_X(X)-u|,\quad |f_Y(Y)-(1-u)|,\quad
 |f_C(C)-(1-2u)|\le\tau,\qquad u\le(1+a)/2.
\]
For two solutions index the second by a prime with \(X'\ge X\), and write \(\pi=f_X(X)-f_X(X')\ge0\). Subtracting the two equations with sums \(f_X+f_Y\) and \(2f_X+f_C\) gives
\[
 |f_Y(Y')-f_Y(Y)-\pi|\le4\tau,\quad
 |f_C(C')-f_C(C)-2\pi|\le6\tau .
\]
If \(\pi>4\tau\), monotonicity forces \(Y'<Y\), hence \(C'>C\), contradicting the second inequality. Thus \(\pi\le4\tau\), and the absolute differences of the \(Y,C\) values are at most \(8\tau,14\tau\). Since \(f_Y(Y)\ge0.45\), (8) gives \(|Y'-Y|\le80\tau\) using \(Y'\le4\). If \(f_X(X)\ge1/4\), (8) gives \(|X'-X|\le100\tau\). Otherwise \(f_C(C)\ge0.45\), so \(|C'-C|\le75\tau\) since \(C'\le2\). Then \(|X'-X|\le230\tau\). The bound follows from \(\lambda=(X+Y)/2\).

### 8.3 Width, period and constants

The total length covered in \([1,2]\) is at most
\[
 300 A_0^2(\tau+\mu_*)+1600 A_0^2D_0\tau < 0.01 .
\]
Here \(A_0^2\mu_*=(200/10^6)^2\), and \(\log(A_0^2D_0)\le30h\) by (9) and §6.1. Taking closed intervals, at most \(12A_0^2D_0\) components remain. Some open interval of length at least \(1/(20A_0^2D_0)\) is missed by every fiber of (3). Scale by \(1/m\), take its closed middle half and apply §2.2. The interior lies in the resolvent for a scalar dielectric (4), and since the unscaled endpoints were in \([1,2]\), its relative width is at least \(1/(80A_0^2D_0)\). We use the weaker \(1/(300 A_0^2D_0)\) below.

Explicitly \(B_0\le 2\cdot10^{60}512^2\delta^{-4}h^5\). Insert (9) and \(r\le2\cdot10^{11}h^4\) to get
\[
 300 A_0^2D_0=300\cdot200^3 K^3 B_0^3 r h
 \le 10^{254}\delta^{-12}h^{35},\qquad
 L\le10^6 K B_0^2 r\le10^{161}\delta^{-8}h^{19}.
\]
By §2.1 the component containing the interval is a gap in the definition and obeys (1). The very large constants and microstructure frequencies give no practical fabrication guarantee. This completes the proof. \(\square\)

## 9. Quantitative losses and limitations

**Proved, for this construction.** The contrast used in the scalar realization varies on a much finer scale than the period. Its effective anisotropic entries in (3) can vary by order \(\delta^2\). In fact in (4) the harmonic-mean corrections are exactly \(-F\rho_j^2\). This is the largest power loss here. At potential amplitude \(a\), three independent level counts of order \(a^{-2}\) up to logarithms produce a width of order \(a^6\) up to logarithms by the covering argument. In an additive scalar construction the corresponding potential amplitude could be of order \(\delta\), and the coupling would just be \(\lambda\). Here polarization introduces the parameter \(\nu\), hence also couplings arbitrarily close to zero. They require much longer periods. The new hierarchy recovers the power in the level count even for those couplings. For example, using the full length in the Dirichlet count when \(s\) is near 2 would cost another factor of order \(\delta^{-4}\) up to logs. The gain in this paper comes from being able to change the length used in the count with \(s\).

**Refuted shortcut.** It is false that a large transfer on a segment alone implies there is an interior point where *all* solutions are small compared with their endpoint data. In scaled units, \(e=0,\ Q=0\) on \([0,R]\) gives the transfer \(\left(\begin{smallmatrix}1&R\\0&1\end{smallmatrix}\right)\), of norm at least \(R\), yet the constant solution has \(|\Phi|=1\) throughout. This is why §7 splits each wave and uses four strips for the joins. A bound just for the derivative of a band with respect to its Bloch phase would still count bands of the full period.

**Heuristic and open.** The number of labels is a worst-case upper bound. I do not show they have independent positions, or that the power 12 is optimal. The prescribed-gap step for the scalar problem in attempt B treats one Schrödinger operator in the last variable. In (5) the operator in that variable varies with the other two levels through \(\nu\). Specifying its gaps at a single coupling does not verify the simultaneous exclusions. Neither the exponent five nor the proposed quadratic asymptotics for the Maxwell problem follow from the proof above.

## 10. Checks [numerical]

Run `bash submission/scripts/run_tests.sh` from the repository root. Plain text outputs are in `submission/output/`. These are small tests of individual ingredients. They do not diagonalize the large-period medium or substitute for any step of the proof.

* `test_spread.py` tests the relative binary transfer, (10), (11), convexity along geodesics, sample moments of products including outliers, and the stopped-path cost comparison. The first-order matrix in §5 was corrected during testing. Its determinant is \(-1\).
* `test_blocks.py` tests the site on nonconstant backgrounds, the grid comparison and a toy hierarchy. It tests the four-strip split with a prefix having a large transfer followed by the reverse stack, so that the total transfer can be small. It estimates Dirichlet distances by finding nearby roots.
* `test_labels.py` uses truncated Dirichlet operators and tests (7), grazing and the label diameter, as well as the halfspace and paired-swap estimates.
* `test_laminate.py` solves discrete corrector equations. `test_separation.py` compares both polarizations from a Fourier matrix with separated roots. These two scripts are copies or adaptations of the tests in the supplied attempt B as indicated in their headers.
* `test_constants.py` exercises the numerical margins, including the lengths, product estimate, sampling probability, net, packing, counting, and the final powers. A trial stopped-probability estimate of \(40q\) was too small for the displayed majorant at \(q=10^{-4}\); §4 uses \(42q\).

