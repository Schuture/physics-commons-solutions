# Finite rational verification of the unequal-count identities

**Status.** Exact diagnostics, with the general proofs in [rectangular §§1–2](rectangular.md), [packetspin §3](packetspin.md) and [packetcost §1](packetcost.md). Run from the workspace root with Python 3.9 or later.

~~~bash
python3 -B submission/harmonic_checks.py | diff - submission/harmonic_checks.txt
~~~

This exercises all blocks with $r+s=r'+s'$ up to the individual and summed count caps $(6,10),(4,7),(3,5)$ in dimensions $2,3,4$ respectively, with deterministic integer coherent kernels. It also uses the second kernel equal to the adjoint of the first whenever the counts permit. The [recorded output](harmonic_checks.txt) counts 438 tests, 85 involving the adjoint.

## Normalization of the independent computation

Take $A$ from count $r$ to $r'$, $B$ from $s$ to $s'$. In this file write $b$ for the spatial dimension. Use kernels
\[
 A(z,w)=\sum_{x,y} A_{x,y} z^x w^y,
 \quad \langle x|A|y\rangle=A_{x,y}\sqrt{x!y!}
\]
with multi-index factorials and the same convention for $B$. Thus $|x|=r',|y|=r$. The code constructs the color transform in three ways.

1. **Direct.** For $A_{x,y}B_{h,g}$, expand the two-color action on the ordinary monomial of input occupations $x,h$. At each spatial mode the substitution is
\[
         z^{x_i}w^{h_i}\ \mapsto\
                (z+v w)^{x_i}(u z+w)^{h_i}.
\]
Take output occupations $y,g$, multiply by $y!g!$ and the two kernel coefficients, and sum. The output factorials account both for the matrix elements and the normalization of the substituted monomial. This step uses only binomial coefficients.
2. **By lowering.** With $D=\sum_k\partial_{z_k}\partial_{w_k}$, check the coefficient of $u^iv^j$ against
\[
          \frac{\operatorname{tr}\{(D^{r-i}A)(D^{s-j}B)\}}
                     {(r-i)!(s-j)!}
 \qquad (i-j=r-r').
\]
The trace includes the factorials of the two remaining multi-indices. This is (6) of rectangular after cancelling the square roots.
3. **By harmonic projections.** Write $R=z\cdot w$. At levels $j,i$ the harmonic projector is
\[
     \sum_{k=0}^{\min(i,j)}
        \frac{(-1)^k R^kD^k}{k!(b+i+j-2)^{\underline k}},
\]
obtained by cancelling successive lowerings. Decompose each kernel using this projector after $l$ lowerings, lifting it back by $R^l/[l!(b+i+j)_l]$. Check that each projected term lowers as predicted, the terms sum to the original, and their direct color transforms vanish on every mismatched pair. For each matched pair with leading coefficient $c$ check the whole polynomial against
\[
        c u^iv^j \sum_{k=0}^{\min(r-i,s-j)}
                  \binom{r-i}k\binom{s-j}k
                  \frac{k!(uv)^k}{(b+i+j)_k}.
\]

In the adjoint tests, if $X$ is the projected component of $A$ and $l=r-i=s-j$, the extra checks are
\[
 c=\|D^lX/l!\|_{\rm HS}^2,\qquad
      \|X\|_{\rm HS}^2=c/\binom{b+i+j+l-1}l.
\]
These identities check the reduced tensor and inverse dimension factors used in the polynomial contraction. The script checks 914 matched pairs and 2,552 mismatched pairs. It does not estimate the asymptotic error.
