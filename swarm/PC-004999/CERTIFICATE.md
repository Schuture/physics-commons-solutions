# Certificate for the finite row counts

This check concerns the discrete choice in Sections 4–5 of `solution.md`. It has no fit-quality cut. It assumes holomorphic level-3 or level-4 forms regular at the cusps, one left-handed triplet, three right-handed singlets, and **three distinct** (effective weight, singlet character) row types. Row permutations are identified. Choices with repeated row types and different weight ranges are outside this count.

Run `python3 row_spaces.py` with SymPy. It constructs all the relevant row spaces by solving generator equations over the rationals, then prints their dimensions and all passing triples. `python3 verify_pc004999.py --check` also tests that each basis used in Section 5.1 spans its computed space. `results_data.json` stores the finite enumeration under `row_spaces`.

## 1. Polynomial coordinates

For level 4 parametrize $(x,w,z)=(u^2,\sqrt2\,uv,v^2)$, so $w^2=2xz$. Weight $k$ has a basis of monomials $u^{2k-j}v^j$ with $0\le j\le2k$. Indeed the monomials arise by multiplication of $x,w,z$, with the exponent of $w$ reduced to 0 or 1. Their leading cusp powers $q^{j/4}$ are distinct and their number is the dimension $2k+1$ [Liu, Yao and Ding, Section 3](https://arxiv.org/html/2006.10722v2#S3).

For level 3 use $(Y_1,Y_2,Y_3)=(u^2,uv,-v^2/2)$. For even weight $k$, the monomials $u^{k-j}v^j$ have distinct leading powers $q^{j/3}$ and their number is the dimension $k+1$ [Yao, Lu and Ding, Section 2.1](https://arxiv.org/html/2012.13390v1#S2.SS1).

The variables are formal. All polynomials at a given weight have fixed total degree. One may therefore set $u=1$, $v=t$ for exact coefficient comparison.

## 2. Solving for the triplets

For a level-4 triplet with character twist $m$, divide its middle component by $\sqrt2$ and denote the resulting polynomial vector by $f$. Under $T$ the variables transform as $(u,iv)$. Component $j$ (counting from zero) thus contains only exponents $\ell\equiv j+m/3\bmod4$. The central element requires $m+1-k$ even. Substituting the generator $S$ from Section 5.1 gives
$$
f(u+v,u-v)
=2^{k-1}(-i)^{m+1-k}
\begin{pmatrix}1&2&1\\1&0&-1\\1&-2&1\end{pmatrix} f(u,v).
$$
For $k=1,\ldots,6$ and $m=0,3,6,9$, the nonzero solution spaces have dimensions

| $k$ | $m=0$ | $m=3$ | $m=6$ | $m=9$ |
|---:|---:|---:|---:|---:|
| 1 | 1 | 0 | 0 | 0 |
| 2 | 0 | 0 | 0 | 1 |
| 3 | 1 | 0 | 1 | 0 |
| 4 | 0 | 1 | 0 | 1 |
| 5 | 2 | 0 | 1 | 0 |
| 6 | 0 | 1 | 0 | 2 |

The right-handed charge is $n=9-m\bmod 12$. The common component rescaling and multiplication by $P$ alter the determinant by only a constant factor. The fitted up and down types in $(k,m)$ coordinates are $((1,0),(5,0),(6,3))$ and $((2,9),(4,9),(6,9))$.

For level 3, component $j$ has $\ell\equiv j\bmod3$, and the generator equation is
$$
f(u-v,-2u-v)
=(-1)^{k/2}3^{k/2-1}
\begin{pmatrix}-1&2&2\\2&-1&2\\2&2&-1\end{pmatrix} f(u,v).
$$
The dimensions at $k=2,4,6,8$ are $1,1,2,2$. For right-handed charge $l=0,1,2$ in units of $2\pi/3$, the component in column $j$ of the contracted row is $f_{(-l-j)\bmod3}$.

## 3. Determinant test

For each unordered triple, expand the determinant by multilinearity in the independent row coefficients. Every triple of basis vectors multiplies a distinct coefficient monomial. Thus the determinant is forced to a power of $\eta$ with generic nonzero coefficient exactly when at least one basis determinant is nonzero and each nonzero one is proportional to the target. For total weight $K$, the targets at $u=1$ are

- Level 4 uses $[t(1-t^4)]^{K/3}$ from $h=2\sqrt2\,\eta^6$. The cusp width requires $3\mid K$.
- Level 3 uses $[t^4/4+2t]^{K/4}$ from $Y_3^2+2Y_1 Y_2=-12\eta^8$. The cusp width requires $4\mid K$.

The script compares monic polynomials exactly. For level 4 it finds 12 of $\binom{10}{3}=120$ triples, seven with three coefficients and five with four. For level 3 it finds 6 of $\binom{12}{3}=220$, three with three coefficients and three with four. A zero coefficient product can still give a massless quark. The test makes no statement that the data select a unique pair of sectors.
