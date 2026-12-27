# PC-010281 · Bell locality of two-spin marginals of translation-invariant ground states

**Partial result.** Let $\omega$ be any translation-invariant (TI) state of one spin-$1/2$ per site on $\mathbb Z^d$, $d\ge1$, and take $r\ne0$. Suppose both one-site density matrices of $\rho_r$ are $I_2/2$. Write $T$ for the two-spin correlation matrix and $s_1\ge s_2\ge s_3$ for its singular values.

If $T$ is **symmetric** or has **axially twisted XXZ form**, then $\rho_r$ is Bell-local for all projective measurements whenever
$$
s_1\le x_6=\frac{9785611521837}{10^{13}}=0.9785611521837.
$$
Here the axial form means
$$
T=U R_z(\theta)\operatorname{diag}(t_\perp,t_\perp,t_z)U^T,\qquad U\in SO(3),
$$
where $R_z$ rotates about the third axis. The axial case with $t_z\ge0$ is separable without the cutoff. Twisted-isotropic $T=\pm vR$, $R\in SO(3)$, $v\ge0$, is also covered without imposing the cutoff.

This applies in particular to the TI ground states and mixtures in the question. It addresses the positive direction of the [von Selzam–Marquardt conjecture](https://arxiv.org/abs/2407.04673) for these classes. The general case remains open here. The three-qubit example in Section 4 has unequal one-site marginals and gives no TI counterexample.

**Verification.** The six files in [certs/](certs/) are rational witnesses for the six boxes in Section 2. The published Werner model supplies the starting box. Section 3 proves that the region allowed by the spin-chain bound lies under the resulting chords up to $x_6$. Run `python3 verify_all.py` as in Section 8. The search is unnecessary for verification.

## 0. Correlators and local models

Let $\vec\sigma=(\sigma_x,\sigma_y,\sigma_z)$, $T_{ij}=\operatorname{Tr}(\rho\,\sigma_i\otimes\sigma_j)$ and $\vec r_A,\vec r_B$ be the single-site Bloch vectors. The probabilities for spin directions $x,y\in S^2$ and outcomes $a,b\in\{-1,1\}$ are
$$
P(a,b\mid x,y)=\tfrac14(1+a\,x\cdot\vec r_A+b\,y\cdot\vec r_B+ab\,x^TTy).
$$
By *zero marginals* we mean $\vec r_A=\vec r_B=0$. In that case it suffices to realize $x^TTy$ as the expectation of a product of local signs, with one probability law for the shared variable for **all** $x,y$. Multiplying both outputs by a common independent fair sign preserves their product and makes both local means zero. Local randomization can be implemented by additional independent coins.

Three operations preserve such models.

* Feeding $U^Tx,V^Ty$ into a model for $T$ realizes $UTV^T$ for any $U,V\in O(3)$. Even reflections are allowed as changes of input directions.
* For diagonal $T$, independently reflecting coordinate $i$ of Alice's input with probability $(1-\alpha_i)/2$ multiplies the $i$th entry by $\alpha_i\in[-1,1]$.
* Choosing the model with a shared coin gives convex combinations.

Thus a model for $-\operatorname{diag}(X,Y,Y)$ gives a model for every $T$ with $s_1\le X$ and $s_2\le Y$. Apply the coordinate contractions to reach the three singular values and then use a singular value decomposition. This argument concerns the correlators. The intermediate matrices need not all correspond to physical two-qubit states.

## 1. Theorem 1. Reduction to a chain and the CHSH bound

Restrict $\omega$ to the sites $x+jr$, $j\in\mathbb Z$. They are distinct, and translation by one on this chain is translation by $r$ on the lattice. The restriction is an infinite TI chain with the same **ordered** nearest-neighbor state $\rho_r$ on every bond. In particular $\rho_A=\rho_B$, and on three successive sites $\rho_{0,1}=\rho_{1,2}=\rho_r$. This reduction uses no assumption on the Hamiltonian.

The CHSH conclusion of [de Oliveira, Saguia and Sarandy, Theorem 1 and erratum](https://arxiv.org/abs/1208.5503) holds here even for a nonsymmetric $T$. With site 1 as the common party, the left state $\rho_{1,0}$ is the swap of $\rho_{1,2}$. TI alone need not make these matrices identical. Consequently this particular triple need not be a symmetric extension at the common site.

Here is a direct check with independent optimizations on the two pairs. For a two-qubit matrix $T$ the optimized CHSH value satisfies
$$
\frac{\mathcal B(T)^2}{4}
=\max_{u,v\ {\rm orthonormal}}\big(\|T^Tu\|^2+\|T^Tv\|^2\big)
=s_1^2+s_2^2.
$$
Indeed, write the sum and difference of the first party's unit directions as $2\cos\alpha\,u$ and $2\sin\alpha\,v$, optimize the other party's directions separately and then optimize $\alpha$. The last maximum is the sum of the two largest eigenvalues of $TT^T$.

For three qubits $A,B,C$, the maximizing planes on $A$ for $AB$ and $AC$ share a unit vector $e$. The sum for a plane is independent of its orthonormal basis, so use bases $(e,f)$ and $(e,g)$. For each term choose the partner Pauli direction attaining the indicated norm. The $AB$ observable for $e$ and the $AC$ observable for $g$ anticommute since $e\perp g$. The same holds for $f$ on $AB$ and $e$ on $AC$. The squared means of two anticommuting observables $D,E$ with $D^2=E^2=I$ sum to at most one, by $\|\lambda D+\mu E\|^2=\lambda^2+\mu^2$ for real $\lambda,\mu$. Adding the two inequalities gives
$$
\mathcal B(T_{AB})^2+\mathcal B(T_{AC})^2\le8.
$$
Take $A=1,B=0,C=2$. Transposition of $T$ preserves the singular values, hence $\mathcal B(\rho_r)\le2$. The projective-locality argument below goes beyond the two-setting test.

## 2. Theorem 2. Local boxes for zero marginals

### Lemma 2.1. Unit Frobenius ball for full correlators

For a finite $m\times m$ real matrix $R$ with $\|R\|_F\le1$, take independent uniform sign vectors $a,b\in\{-1,1\}^m$ and put $w=a^TRb$. Independence gives
$$
\mathbb E[w\,ab^T]=R,\qquad
\mathbb E[w^2]=\|R\|_F^2,\qquad
\mathbb E|w|\le1 .
$$
Use weight $2^{-2m}|w|$ on $(\operatorname{sgn}(w)a)b^T$ for each pair, ignoring zero weights. Put the leftover weight on the zero matrix, itself an equal mixture of opposite sign matrices. This gives a convex decomposition of $R$ into deterministic product signs. Use the fair common sign of Section 0 for zero means. This is the bipartite full-correlator case of [Designolle et al., Lemma 1](https://arxiv.org/abs/2302.04721).

### Proposition 2.2. Werner starting box

Any visibility $v$ with a projective local model for the two-qubit Werner state supplies the box $s_1\le v$ for zero marginals. Its correlation matrix is $-vI_3$, so Section 0 applies. The usual critical visibility is $1/K_G(3)$. We only need the explicit projective model of [Hirsch et al., Eq. (2)](https://arxiv.org/abs/1609.06114), at
$$
v_1=\frac{999\cdot689}{10^6}\cos^4(\pi/50).
$$
Using $\cos z\ge1-z^2/2$ and $\pi<3.1416$, `verify_all.py` checks $v_1>0.682892359>v_0=0.6828$ by rational arithmetic. The existence of the Werner model is a published input. The verifier checks this numerical implication. Its second pass at $0.6874$ is an additional chord calculation motivated by [Designolle et al., Eq. (4)](https://arxiv.org/abs/2302.04721). The proof uses only $v_0=0.6828$.

### Lemma 2.3. From a finite certificate to one model on the sphere

Take rational unit vectors $V=(v_1,\ldots,v_m)$ with all $2m$ signed points distinct. In this lemma $v_i$ denotes a direction. Write $K=\operatorname{conv}(\pm V)$. Let $a_1^2,a_2^2,t_1,t_2>0$ and $0<\nu<1$ be rational, with $D=\operatorname{diag}(a_1,a_2,a_2)$ using positive square roots. Check the following three conditions.

1. A nonempty list of triangles on $\pm V$ can be oriented so that for each $(u_0,u_1,u_2)$, $n=(u_1-u_0)\times(u_2-u_0)$ and $h=n\cdot u_0$ satisfy $h>0$ and $n\cdot w\le h$ for all $w\in\pm V$. Every directed edge used occurs once and its reverse occurs once.
2. For each triangle, $a_1^2 n_1^2+a_2^2(n_2^2+n_3^2)\le h^2$.
3. Set $P_{ij}=-v_i^T\operatorname{diag}(t_1,t_2,t_2)v_j$. With a positive integer denominator $W$ and positive integer weights summing to at most $W$, the supplied sign vectors give
   $$
   X=\frac{1}{W}\sum_\lambda w_\lambda a^{(\lambda)}(b^{(\lambda)})^T,\qquad
   \nu^2\|P-X\|_F^2\le(1-\nu)^2 .
   $$

Then the entire box $s_1\le\nu a_1^2t_1$, $s_2\le\nu a_2^2t_2$ has zero-marginal local models.

**Geometric step.** Radially project the union of the closed triangles onto $S^2$. Each triangle lies in a plane $n\cdot w=h>0$, so projection is a homeomorphism on it. Its oriented determinant $\det(u_0,u_1,u_2)=h$ is positive. At a shared edge the reversed orientation therefore puts the two third vertices on opposite sides of the great circle through the edge. The projected triangles cover a neighborhood of every interior edge point. Away from the finitely many vertices the image is open, and also relatively closed by compactness. It is nonempty there and the punctured sphere is connected. Taking the closure gives the entire sphere.

For $z=Du$ with $\|u\|\le1$ and $z\ne0$, pick a triangle hit at $\lambda z$, $\lambda>0$. Its normal satisfies $0<n\cdot z\le\|Dn\|\le h$ by condition 2. Hence $\lambda=h/(n\cdot z)\ge1$. Both $\lambda z$ and $0$ lie in $K$, giving $z\in K$. This proves $D$ maps the unit ball into $K$.

**Finite model.** The matrix $X$ is local, using the zero matrix for any spare weight. By condition 3, $R=\nu(P-X)/(1-\nu)$ lies in Lemma 2.1's ball. Mixing gives $\nu P=\nu X+(1-\nu)R$. The resulting finite sign model can be symmetrized to have zero means.

**All directions.** For any unit $x$, express $Dx=\sum_{i,\sigma}p_{i,\sigma}(x)\,\sigma v_i$ by a probability distribution on signed vertices, and similarly use $q_{j,\tau}(y)$ for $Dy$. These weights can be chosen measurably. Take the first triangle met by the ray in a fixed list order, use its barycentric coordinates scaled by $1/\lambda$, and put the remaining mass equally on one antipodal pair. The finitely many ray tests and barycentric formulas are Borel on their domains.

Alice samples $(i,\sigma)$ locally from $p(x)$ and returns $\sigma a_i$ from the finite sign model. Bob samples $(j,\tau)$ independently from $q(y)$ and returns $\tau b_j$. The marginals vanish and the correlator is
$$
\sum_{i,j,\sigma,\tau}p_{i,\sigma}(x)q_{j,\tau}(y)\,\sigma\tau\,\nu P_{ij}
=-x^T\operatorname{diag}(\nu a_1^2t_1,\nu a_2^2t_2,\nu a_2^2t_2)y .
$$
The shared distribution is independent of $x,y$. Section 0 gives the claimed box.

### The six certificates

**Theorem 2.** Each $P_k=(x_k,y_k)$ below certifies zero-marginal Bell locality whenever $s_1\le x_k$ and $s_2\le y_k$. All entries in this first table are exact terminating decimals. The parameters and endpoints coincide with those of the original six boxes.

| Box | $a_1^2$ | $a_2^2$ | $t_1$ | $t_2$ | $\nu$ | $x_k=\nu a_1^2 t_1$ | $y_k=\nu a_2^2 t_2$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| P1 | 0.9766 | 0.8969 | 0.7598 | 0.6266 | 0.99521 | 0.7384664009428 | 0.5593055717834 |
| P2 | 0.9855 | 0.8841 | 0.8300 | 0.5407 | 0.99794 | 0.8162799921000 | 0.4770481222878 |
| P3 | 0.9893 | 0.8765 | 0.9057 | 0.4164 | 0.99693 | 0.8932582623393 | 0.3638541279780 |
| P4 | 0.9953 | 0.8802 | 0.9545 | 0.2931 | 0.99432 | 0.9446177713320 | 0.2565212559984 |
| P5 | 0.9975 | 0.8818 | 0.9704 | 0.2245 | 0.99636 | 0.9644505746400 | 0.1972435106760 |
| P6 | 0.9983 | 0.8750 | 0.9837 | 0.1691 | 0.99647 | 0.9785611521837 | 0.1474401923750 |

**Computer-assisted proof.** The following regenerated witnesses satisfy all three conditions of Lemma 2.3. Each uses $W=10^9$. Here $m$ counts directions before adding the negatives, and each atom is a weighted deterministic sign pair. The last two columns show the residual $\delta=\|P-X\|_F$ and the squared ratio $C=(\nu\delta/(1-\nu))^2$, rounded for display. The exact comparison is $C\le1$.

| Certificate | Bytes | $m$ | Triangles | Atoms | $\sum w_\lambda$ | $\delta$ | $C$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| [P1](certs/P1.json.gz) | 35,537 | 49 | 192 | 2,568 | 999,998,718 | 0.001011652 | 0.044179527 |
| [P2](certs/P2.json.gz) | 33,650 | 49 | 192 | 2,382 | 999,998,825 | 0.001009783 | 0.239293460 |
| [P3](certs/P3.json.gz) | 35,838 | 49 | 192 | 2,564 | 999,998,729 | 0.001011153 | 0.107816778 |
| [P4](certs/P4.json.gz) | 59,130 | 61 | 240 | 3,810 | 999,998,075 | 0.001017228 | 0.031709703 |
| [P5](certs/P5.json.gz) | 64,480 | 73 | 288 | 3,524 | 999,998,235 | 0.001016859 | 0.077473101 |
| [P6](certs/P6.json.gz) | 63,816 | 73 | 288 | 3,516 | 999,998,214 | 0.001017429 | 0.082487369 |

The compressed files total **292,451 bytes**. Each contains the directions `V` as rational triples, the triangles `simplices` indexed from zero into $(V,-V)$, the five rational parameters, `W_denom` and `atoms`. In an atom `[w,a_hex,b_hex]`, bit $i$ counted from the least significant bit gives the sign at index $i$ ($1$ for $+1$, $0$ for $-1$).

`verify_all.py` checks unit norms, distinct signed vertices, all support inequalities, outward orientation, edge pairing and ellipsoid inclusion. It additionally checks vertex use, connectedness, Euler characteristic and two ray intersections. For the residual it clears the denominators of $P$ and $X$ and compares integers. If $S$ is a common denominator and $\nu=p/q$, the test is
$$
p^2\sum_{i,j}\big(SP_{ij}-SX_{ij}\big)^2\le(q-p)^2 S^2 .
$$
It also checks each box name and both endpoint coordinates. In particular
$$
P_6=\left(\frac{9785611521837}{10^{13}},\frac{1179521539}{8\cdot10^9}\right).
$$
The search uses floating point only to find candidate sign pairs and weights. Its convergence or optimality is unnecessary for this proof.

## 3. Theorem 3. Application to TI states

Assume zero marginals as in the opening statement. Restrict to the chain of Section 1. Local spin rotations $M_j\in SO(3)$ send the ordered bond matrix to $M_j T M_{j+1}^T$. They are implemented by single-site unitaries on every finite interval. The transformed state need not itself be TI. We only need the indicated correlations to agree on all the internal bonds.

### 3.1. Isotropic and twisted-isotropic matrices

For $\vec S_j=\vec\sigma_j/2$, the three-site open-chain operator is
$$
H_3=\vec\sigma_1\cdot\vec\sigma_2+\vec\sigma_2\cdot\vec\sigma_3
=2\big(\vec S_{\rm tot}^{\,2}-\vec S_{13}^{\,2}-\vec S_2^{\,2}\big).
$$
Here $\vec S_{13}=\vec S_1+\vec S_3$ has spin $0$ or $1$, giving total spin $1/2$ or, for spin $1$, also $3/2$. The eigenvalues of $H_3$ are $0,-4,2$.

For $T=\pm vR$ take $M_j=R^{j-1}$. Both bond matrices become $\pm vI_3$, so $-4\le\pm6v\le2$. Thus $v\le2/3$ in the negative case and $v\le1/3$ in the positive case. Both are below $v_0$.

For symmetric $T$, a common proper rotation diagonalizes it with diagonal magnitudes in decreasing order. A Pauli conjugation on the middle site flips any two signs on both bonds. Arrange the first two entries to be $-s_1,-s_2$. The third is $\operatorname{sgn}(\det T)s_3$ since the product is preserved, with value zero in the singular case. The lower bound on $H_3$ gives $s_1+s_2-\operatorname{sgn}(\det T)s_3\le2$.

### 3.2. XY bound for the symmetric and axial cases

For either class in the opening statement we claim that, for all $c_1,c_2\ge0$,
$$
c_1s_1+c_2s_2\le e(c_1,c_2)
=\frac1\pi\int_0^\pi\sqrt{c_1^2+c_2^2+2c_1c_2\cos(2k)}\,dk.
\tag{1}
$$

For symmetric $T$, use a common proper rotation to diagonalize it. For the axial form write $D_0=\operatorname{diag}(t_\perp,t_\perp,t_z)$ and use the commutation of $D_0$ with $R_z(\theta)$. The site rotations $M_j=R_z(j\theta)U^T$ give
$$
M_j T M_{j+1}^T=R_z((j+1)\theta)D_0 R_z(-(j+1)\theta)=D_0 .
$$
In either case, a common signed permutation of determinant $+1$ orders the diagonal magnitudes. Conjugating all odd sites by one fixed Pauli or the identity then makes the first two entries $s_1,s_2$ on every bond. Each bond has exactly one odd endpoint.

For even $L\ge4$ compare the transformed state on $L$ successive sites with the periodic operator
$$
H_L=-\sum_{j=1}^L(c_1\sigma_j^x\sigma_{j+1}^x+c_2\sigma_j^y\sigma_{j+1}^y),\qquad L+1\equiv1 .
$$
Removing the extra closing bond costs at most $c_1+c_2$ in operator norm, giving
$$
-(L-1)(c_1s_1+c_2s_2)\ge\lambda_{\min}(H_L)-(c_1+c_2).
\tag{2}
$$
No periodicity of the restricted state or its twist has been assumed.

**Parity sectors.** Introduce canonical fermions $f_j$, $n_j=f_j^\dagger f_j$, $Z_j=1-2n_j$ and $S_j=\prod_{\ell<j}Z_\ell$. The Jordan–Wigner formulas are $\sigma_j^z=Z_j$, $\sigma_j^x=S_j(f_j^\dagger+f_j)$ and $\sigma_j^y=iS_j(f_j^\dagger-f_j)$. On an internal bond the $xx$ and $yy$ products are respectively
$$
(f_j^\dagger-f_j)(f_{j+1}^\dagger+f_{j+1}),\qquad
-(f_j^\dagger+f_j)(f_{j+1}^\dagger-f_{j+1}).
$$
On the closing bond both expressions acquire the factor $-\mathcal P$, where $\mathcal P=\prod_{j=1}^L Z_j$ is conserved. This follows by using $S_L=\mathcal P Z_L$ and $Z_L(f_L^\dagger\pm f_L)=-(f_L^\dagger\mp f_L)$. Thus for parity $p=\pm1$ put $f_{L+1}=-p f_1$. With $A=c_1+c_2$ and $B=c_1-c_2$ the sector Hamiltonian is
$$
-\sum_{j=1}^L\left[A(f_j^\dagger f_{j+1}+f_{j+1}^\dagger f_j)
+B(f_j^\dagger f_{j+1}^\dagger+f_{j+1}f_j)\right].
$$

Use $f_j=L^{-1/2}\sum_{k\in K_p}e^{-ikj} f_k$, with $K_+=\{(2n+1)\pi/L\}$ and $K_-=\{2n\pi/L\}$ for $0\le n<L$. For $0<k<\pi$ the pair of modes $k,-k$ contributes
$$
-2A\cos k\,(n_k+n_{-k})+2i B\sin k\,(f_k^\dagger f_{-k}^\dagger-f_{-k}f_k).
$$
On the odd pair subspace this is $-2A\cos k$ times the identity. On the vacuum and doubly occupied subspace it has matrix
$$
\begin{pmatrix}0&-2iB\sin k\\ 2iB\sin k&-4A\cos k\end{pmatrix}
$$
with eigenvalues $-2A\cos k\pm2\varepsilon_k$, where $\varepsilon_k=\sqrt{A^2\cos^2 k+B^2\sin^2 k}$. Each unpaired $k=0,\pi$ when present contributes $-2A\cos k\,n_k\ge-A\cos k-\varepsilon_k$.

The sum of $\cos k$ over either grid vanishes. Summing the separate lower bounds is valid even if parity constrains the occupations. This gives $\lambda_{\min}(H_L)\ge-\max_p\sum_{k\in K_p}\varepsilon_k$. Both sums divided by $L$ tend to the integral in (1) by continuity and $\pi$-periodicity. Apply (2) and let $L$ tend to infinity through even integers. This proves (1). For $c_1=c_2=1$ it implies $2s_2\le s_1+s_2\le4/\pi$.

### 3.3. Covering the full interval up to $x_6$

For $s_1\le v_0=0.6828$, use Proposition 2.2 directly. Otherwise start at $P_0=Q=(v_0,0.62)$ on the edge of the Werner box. For each consecutive pair $P_i=(x_i,y_i)$ and $P_{i+1}=(x_{i+1},y_{i+1})$ set
$$
c_1=y_i-y_{i+1}>0,\qquad c_2=x_{i+1}-x_i>0,\qquad
b_i=c_1x_i+c_2y_i=c_1x_{i+1}+c_2y_{i+1}.
$$
It suffices to show $e(c_1,c_2)\le b_i$ for each of the six chords.

**Exact integration bounds.** Substitute $u=2k$ and use symmetry to write $e$ as the mean of $\sqrt{c_1^2+c_2^2+2c_1c_2\cos u}$ on $[0,\pi]$. This is decreasing, so the mean of the $N$ left-endpoint values bounds it above. In the term with $0\le j<N$ replace $j\pi/N$ by the smaller $j\cdot3.1415926/N$. Use the cosine Taylor polynomial through degree 32, capped above by 1. This bounds the cosine above because the remaining alternating tail starts negative with decreasing absolute terms. Round each square root **up** to a multiple of $10^{-8}$ by integer comparison. The rational mean is $U_N$. The bounds $3.1415926<\pi<3.1416$ are checked by alternating arctangent sums in Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$.

| Chord | $N$ | $U_N$ | $b_i$ | $b_i-U_N$ |
|---|---:|---:|---:|---:|
| $Q\to P_1$ | 300 | 0.074541895633 | 0.075955324171 | 0.001413428537 |
| $P_1\to P_2$ | 300 | 0.102339369633 | 0.104265937774 | 0.001926568141 |
| $P_2\to P_3$ | 300 | 0.126970357733 | 0.129120332056 | 0.002149974322 |
| $P_3\to P_4$ | 300 | 0.113741509667 | 0.114563344074 | 0.000821834408 |
| $P_4\to P_5$ | 300 | 0.061014691567 | 0.061082347291 | 0.000067655724 |
| $P_5\to P_6$ | 2400 | 0.050813794842 | 0.050816058807 | 0.000002263965 |

Each column is rounded independently after exact comparison. `verify_all.py` first tries $N=300$ and refines to $2400$ on the last chord. The smallest certified margin is greater than $0.000002263$. The independent series check in Section 8 gives $b_5-e(c_1,c_2)\approx0.000008148570$. The difference comes from using an upper bound on the integral.

For $v_0<s_1\le x_6$, take a chord with $x_i\le s_1\le x_{i+1}$ and put $\lambda=(s_1-x_i)/(x_{i+1}-x_i)$. By (1) and the table,
$$
c_1s_1+c_2s_2\le e(c_1,c_2)\le U_N<b_i,
\qquad
s_3\le s_2\le (1-\lambda)y_i+\lambda y_{i+1}.
$$
Mixing the two diagonal models in proportions $1-\lambda,\lambda$ gives first magnitude $s_1$ and the common remaining magnitude on the right. Contract the last two entries and change bases as in Section 0. This proves projective locality throughout the claimed interval, including the endpoint. No sampling of intermediate $s_1$ is involved.

### 3.4. XXZ special cases

Undoing the common rotation and the twist by local unitaries gives the zero-marginal state with diagonal correlations $(t_\perp,t_\perp,t_z)$. Its eigenvalues are $(1+t_z)/4$ twice and $(1-t_z\pm2t_\perp)/4$. Hence $2|t_\perp|\le1-t_z$. For $t_z\ge0$, the sum of the absolute correlations is at most one. This gives an explicit separable mixture. Assign weight $|t_i|$ to the equal mixture of the two Pauli-$i$ product eigenstates with eigenvalue product $\operatorname{sgn}(t_i)$, omitting zero terms. Assign the remaining weight to $I_4/4$. The state is therefore local even for general POVMs.

If $|t_\perp|\ge|t_z|$, then $s_1=s_2\le2/\pi<v_0$. In the other case $s_1=|t_z|$ and Section 3.3 applies up to $x_6$.

## 4. Proposition 4. Why the extension example is outside the TI problem

The file [witness_2ext_i3322.json](witness_2ext_i3322.json) specifies an unnormalized real tensor $T_3$ of rational amplitudes on $AB_1B_2$. Normalize its projector by $\sum T_3^2$. The tensor is symmetric under $B_1\leftrightarrow B_2$, so $\rho_{AB_1}=\rho_{AB_2}$ is symmetrically extendible on Bob's side.

With products denoting correlators and single symbols denoting means, use
$$
I_{3322}=-1+\tfrac14\left[
 A_1+A_2-B_1-B_2
 +A_1(B_1+B_2+B_3)+A_2(B_1+B_2-B_3)+A_3(B_1-B_2)
\right].
$$
`verify_all.py` enumerates the $2^6=64$ deterministic strategies and finds local maximum zero. It forms both reductions, checks their equality and the six unit directions in the file, and obtains the strict rational inequality $I_{3322}>0.016$ (value approximately $0.0161082691$).

For this real state, $T$ reduces to the $xz$ block $M$ and the scalar $T_{yy}$. The verifier checks $\operatorname{Tr}(M^TM)\le1$ and $(1-T_{yy}^2)I_2-M^TM\succeq0$ by its trace and determinant. Thus the largest two squared singular values sum to at most one, giving CHSH at most two by Section 1.

This shows that a symmetric two-copy extension on one side alone does not suffice for the three-setting test. The verifier also checks that the squared Bloch lengths differ. The lengths are approximately $0.58582$ and $0.78822$, excluding the TI condition $\rho_A=\rho_B$. This example gives no implication that equal marginals alone would suffice.

## 5. Model examples

### XY chain with the spin symmetries restored

Set $c_1=1+\gamma$ and $c_2=1-\gamma$ in Section 3.2. Consider thermodynamic limits of even periodic ground states averaged over translations and global $\pi$ spin rotations about the coordinate axes. These symmetries preserve energy and give zero one-site vectors and diagonal $T$. In the positive parity sector there are only paired modes. Choosing the lower even eigenstate for each pair realizes energy $-\sum_{k\in K_+}\varepsilon_k$ with the required parity. Together with the lower bound in Section 3.2, this gives limiting energy per bond $-e(c_1,c_2)$.

Write $t_x,t_y$ for the first two diagonal correlations. Then $c_1t_x+c_2t_y=e(c_1,c_2)$. For $0<\gamma<1$, $s_1\ge t_x$ and $s_1+s_2\ge t_x+t_y$. Equation (1) forces equality in both because $c_1>c_2>0$. Moreover the linear functional with coefficients $t_x,t_y$ lies below $e$ for all nonnegative couplings by the variational principle, with equality at the chosen couplings. Therefore $s_1=t_x=\partial_{c_1}e$. At $\gamma=0$ the two derivatives agree and equal $2/\pi$ by symmetry and homogeneity. Differentiation is justified by the unit Lipschitz bound in each coupling and pointwise differentiability except at isolated zeros of the integrand. Equality of the sums then gives $s_1=s_2=2/\pi$.

For $q=c_2/c_1<1$, expand $|1+qe^{iu}|$ as the product of the binomial series for $(1+qe^{iu})^{1/2}$ and its conjugate. They converge absolutely and uniformly in $u$. Taking the mean over the circle leaves just equal indices, so
$$
e(c_1,c_2)=c_1\sum_{k\ge0}\binom{1/2}{k}^2 q^{2k},\qquad
s_1=1-\sum_{k\ge1}(2k-1)\binom{1/2}{k}^2 q^{2k}.
\tag{3}
$$
Thus $s_1$ increases with $\gamma$. Successive positive terms of $1-s_1$ have ratio $\frac{(2k-1)(2k+1)}{4(k+1)^2}q^2<q^2$. After ten terms a geometric tail bound suffices at the parameter values tested below. [examples.py](examples.py) checks with fractions that $s_1(0.5498)\approx0.978557933<x_6$, with the crossing between $0.5498257$ and $0.5498258$. In particular the indicated nearest-neighbor states are covered for $0\le\gamma\le0.5498$, equivalently $q\ge2251/7749$ for $\gamma\in[0,1]$. This example is restricted to the stated symmetry class.

### XXZ finite-size illustration

For $H=\sum_j(S_j^xS_{j+1}^x+S_j^yS_{j+1}^y+\Delta S_j^zS_{j+1}^z)$, $S_j^\alpha=\sigma_j^\alpha/2$, `examples.py` also diagonalizes the periodic 12-site Hamiltonian in every magnetization sector. The table gives absolute values of **Pauli** bond correlations from the lowest energy, rounded to five places.

| $\Delta$ | Axial | Transverse |
|---:|---:|---:|
| 1.0 | 0.59860 | 0.59860 |
| 5.0 | 0.96059 | 0.19786 |
| 6.0 | 0.97258 | 0.16517 |
| 6.5 | 0.97661 | 0.15259 |
| 6.7 | 0.97797 | 0.14808 |
| 6.8 | 0.97861 | 0.14593 |

These are numerical results for one finite ring. They do not locate a thermodynamic threshold in $\Delta$. The theorem concerns $s_1$ of the infinite TI marginal.

## 6. Scope of the result

The general conjecture in PC-010281 is unresolved by this argument. Section 2 requires zero single-site Bloch vectors to convert the correlators into full probabilities. For general nonsymmetric $T$, the boxes remain sufficient when their coordinate tests hold, but the common bond reduction in Section 3.2 has only been established here for the stated classes. Even within those classes the chord calculation stops at $x_6$ and does not settle the remaining region near $s_1=1$. Failure to meet a box test gives no Bell violation. General POVMs are outside the claim except for the separable case in Section 3.4.

## 7. References

1. N. von Selzam and F. Marquardt, [Discovering Local Hidden-Variable Models for Arbitrary Multipartite Entangled States and Arbitrary Measurements](https://arxiv.org/abs/2407.04673). The XXZ study and the motivation for the conjecture.
2. T. R. de Oliveira, A. Saguia and M. S. Sarandy, [Nonviolation of Bell's Inequality in Translation Invariant Systems](https://arxiv.org/abs/1208.5503). Theorem 1 and its erratum.
3. F. Hirsch, M. T. Quintino, T. Vértesi, M. Navascués and N. Brunner, [Better local hidden variable models for two-qubit Werner states and an upper bound on the Grothendieck constant $K_G(3)$](https://arxiv.org/abs/1609.06114). Equation (2) and the projective Werner model.
4. S. Designolle, G. Iommazzo, M. Besançon, S. Knebel, P. Gelß and S. Pokutta, [Improved local models and new Bell inequalities via Frank-Wolfe algorithms](https://arxiv.org/abs/2302.04721). Lemma 1 for full correlators and Algorithm 2 for the search.

## 8. Reproduction

Run the commands from the directory containing [verify_all.py](verify_all.py). Use Python 3.10 or later with assertions enabled and NumPy installed (see [requirements.txt](requirements.txt)). The exact certificate checks use Python integers and `Fraction`. NumPy is used for separate floating-point diagonalization checks at tolerance $10^{-10}$, which are not steps in the proof.

```sh
sha256sum -c SHA256SUMS
python3 verify_all.py
```

The first command checks the files against [SHA256SUMS](SHA256SUMS). The verifier reads all six gzip files directly and checks the boxes, chords and three-qubit witness before the numerical diagnostics. The full output is in [verification.txt](verification.txt). A successful run exits with status 0 and ends with

```text
ALL EXACT CHECKS PASSED!
```

**Independent check.** Run `python3 audit.py` for a second implementation of the box and chord calculations using just the Python standard library. [audit.py](audit.py) uses the polar $K^\circ=\{z:|v_i\cdot z|\le1\ \forall i\}$. It checks for full rank and enumerates independent triples of active signed constraints, up to overall sign. These include all vertices of the bounded polar. At each feasible intersection it tests $\|Dz\|^2\le1$. Convexity then gives the inequality throughout $K^\circ$, proving ellipsoid inclusion by polarity without using the supplied face list. It computes each entry of $X$ by subtracting twice the weight of sign disagreements from the total weight and dividing by $W$. For the integral it uses the first series in (3), interchanging the couplings if needed so $q<1$. The tail after index 32 is bounded by the last term times $q^2/(1-q^2)$. Run `python3 examples.py` to reproduce Section 5 separately.

**Optional regeneration.** The posted certificates are sufficient to check the proof. To repeat the search in a separate directory with a C99 compiler, run

```sh
python3 generate_certs.py rebuilt
```

[generate_certs.py](generate_certs.py) creates each rational mesh from a pole and staggered rings of twelve directions. Both the polar and azimuthal coordinates use the rational circle parametrization $((1-t^2)/(1+t^2),2t/(1+t^2))$. It compiles [bpcg_cert.c](bpcg_cert.c), passes the finite target to the single-threaded solver and converts its output into integer weights by renormalization and rounding down at denominator $10^9$. It verifies the compressed output before installing each file in `rebuilt/`. To rebuild only the last box, append `P6` to the command. Floating-point search paths and gzip bytes may vary across toolchains. Verification always uses the actual rational data in the files.
