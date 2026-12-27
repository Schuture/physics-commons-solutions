# 60. A short expansion for complex amplitudes

**Proved.** We prove (59.2)–(59.4) for the stated limits. Work in the original normalized coordinates of (59.1), and write $A_j$ for the matrices of (4.9) there. Write $\mathcal U$ for either action in (59.6). We will use only bounded matrix elements of products. The product up to but excluding index $j$ is $P_j=A_{j-1}\cdots A_0$.

## 60.1 Removing future inputs in a short expansion

For any fixed Fourier indices and any fixed $C_0$, we need the following dependence estimate. Set $l=\lceil\epsilon^{-1/8}\rceil$. For $2l\le j\le C_0\epsilon^{-2}$, replacing all labels strictly after $j-\lceil3l/4\rceil$ by fixed reference values changes
$$
                \langle e_i,\mathcal U(P_{j-l})e_m\rangle
                                                               \tag{60.1}
$$
by $O(\epsilon^5)$ in $L^1$.

Here is a proof. Every subproduct of the exact adapted matrices in Section 7.1 or of the adapted approximation in D2 of Section 4D, through length $C_0\epsilon^{-2}$, has uniformly bounded expected norm at that length. Indeed use the martingale decomposition and the exponential moment argument in Section 7.3 for each of two real coordinate directions. The error is $O(\epsilon+C_0)$ and the product of the conditional exponential bounds is at most $\exp(C C_0)$ directly up to that length. Summable past dependence suffices. The estimates are uniform over any initial past. Undo all bounded end changes, in particular using the $\widetilde B$ product of D2 for the line. Return to the normalization of (59.1). Thus outside probability $O(\epsilon^8)$ every subproduct between indices 0 and $j-l$ has norm $\le\epsilon^{-12}$ in this approximation, by the union bound over $O(\epsilon^{-4})$ choices. For stacks this is already an estimate for $P$.

For the line, perturb the individual steps back to the actual ones by (D3). On the good set if each error is bounded by $d$, the norm error in a product of length $n$ with subproducts bounded by $M\ge1$ is at most
$$
                     M((1+Md)^n-1) .
$$
Expand in subsets of perturbed steps with the old subproducts in between. Since $M,n$ are polynomially bounded and $d$ is smaller than every power of $\epsilon$, this error is also smaller than every power. This argument applies to all the required subproducts. Now for both problems freeze the future in the actual $A$'s. On the whole subword used in (60.1) each step changes by less than every power, by uniform rapid locality and the buffer of order $l$. The same product comparison gives a relative end multiplier differing from identity by less than every power on the good set, since the inverse norm equals the norm. Its effect in (60.1) is of that size by (59.6) on the fixed Fourier mode. On the bad set the change is at most 2 by unitarity. This proves the estimate. Unlike an approximation of arbitrarily long products, this argument has used a bounded number of attenuation lengths.

## 60.2 Expansion on the Fourier modes

Write $e_m(w)=w^m$ as in Section 59.2. Indices are nonnegative for $U$ and integral for $V_u$. Set $s=1-iu$ in the $V_u$ case. The infinitesimal matrix on the modes is specified by the following coefficients, indexed with the **input first**:
$$
 \begin{array}{c|ccc|c}
  &L_{j;m,m-1}&L_{j;m,m}&L_{j;m,m+1}&\lambda_m\\ \hline
 U &m b_j&i(2m+1)h_j&-(m+1)\bar b_j&e^{i(2m+1)\theta}\\
 V_u &(m-s/2)b_j&2im h_j&-(m+s/2)\bar b_j&e^{2im\theta}
 \end{array}                                                    \tag{60.2}
$$
The first entry is omitted at $m=0$ for $U$. The symbol $\lambda_m$ in this table is a rotation eigenvalue, unrelated to material contrast. In fact,
$$
 \mathcal U(A_j)e_m
    =\lambda_m\left(e_m+
         \epsilon\sum_v L_{j;mv} e_v+
        \frac{\epsilon^2}{2}\sum_v(L_j^2)_{mv}e_v\right)
             +O_m(\epsilon^3).
                                                               \tag{60.3}
$$
Differentiate (59.6) using $\delta w=b_j+2ih_j w-\bar b_j w^2$ after removing the rotation. The complex denominator contributes $ih_j-\bar b_j w$ and the real modulus power contributes $-s(\bar b_j w+b_j w^{-1})/2$. For the second derivative the step after rotation removal is through order two the exponential of $\epsilon$ times the matrix with rows $(ih_j,b_j)$ and $(\bar b_j,-ih_j)$. Use the group property for that exponential. Taylor remainders in the circle norm are uniform for fixed $m,u$ by bounded coefficients and denominators near one. This gives (60.3).

Fix the testing index $i$ and set $F_{j,m}=\langle e_i,\mathcal U(P_j)e_m\rangle$, $f_{j,m}=\mathbb E F_{j,m}$. These are bounded by 1. We claim for $2l\le j\le C_0\epsilon^{-2}$,
$$
 \begin{split}
 f_{j+1,m}
   &=\lambda_m\left(f_{j,m}+
                   \epsilon^2\sum_{|v-m|\le2} K_{mv} f_{j,v}\right)
                        +o(\epsilon^2),\\
 K_{mv}
   &=\tfrac12\mathbb E(L_0^2)_{mv}
       +\sum_{a\ge1}\sum_z
            (\lambda_z/\lambda_v)^a
                    \mathbb E[L_{0;mz} L_{-a;zv}].
 \end{split}                                                     \tag{60.4}
$$
Here only the valid mode indices are used. The lag series are uniformly absolutely summable by rapid locality and centering.

For the proof apply (60.3) at the newest step. The linear term involves $\mathbb E L_{j;mz}F_{j,z}$. Expand by tracing back $l$ steps:
$$
       F_{j,z}=\lambda_z^l F_{j-l,z}
          +\epsilon\sum_{a=1}^l\sum_v
              \lambda_z^a L_{j-a;zv}\lambda_v^{l-a} F_{j-l,v}
                         +O_m(\epsilon^2 l^2).
$$
Indeed two iterations of the first-order difference formula with the free evolution in between suffice, using unitarity for the remaining product. This uses only finitely many neighboring Fourier modes, independently of $l$. By (60.1) and truncation of the coefficients to radius $\lfloor l/10\rfloor$, the expectations factor exactly as in Section 4.2 up to $O(\epsilon^5)$. The first term against the centered newest coefficient is then negligible. The pairs with $a\le l/2$ use the stationary correlations, those with $a>l/2$ contribute just the truncation error since the newest coefficient factors out. Replace $\lambda_v^l f_{j-l,v}$ by $f_{j,v}$ at cost $O_m(\epsilon l)$ times the uniformly summable covariances. This gives precisely the series part of (60.4), using $\epsilon l^2=o(1)$. The quadratic term needs only the first unperturbed rotation from $j-l$ with $O_m(\epsilon l)$ error and the same factorization. This proves the uniform small remainder.

Only the diagonal of $K$ contributes to leading order. Indeed $a_{j,m}=\lambda_m^{-j} f_{j,m}$ changes by $O_m(\epsilon^2)$ per step after the initial $2l$ steps, which cost $O_m(\epsilon l)$ altogether by (60.3). In the new recurrence off-diagonal terms carry the oscillating factor $(\lambda_v/\lambda_m)^j$. The partial sums of this factor have modulus $O(1/\epsilon)$ for $0<|v-m|\le2$ by (4.9). Solve the scalar diagonal recurrence with multiplier $1+\epsilon^2 K_{mm}$. In the off-diagonal sums use summation by parts. Both the $a_{j,v}$ and the powers of the diagonal multiplier are bounded with total variation $O_{m,C_0}(1)$ on the remaining range, so the off-diagonal error is $O_{m,C_0}(\epsilon)$. The small remainders sum to $o(1)$. Hence
$$
     f_{n,m}=\mathbf1_{\{m=i\}}\lambda_m^n
                          \exp(n\epsilon^2 K_{mm})+o(1) .     \tag{60.5}
$$
The statement includes $n<2l$ by the initial bound.

## 60.3 Evaluation

For $U$ the two paths in (60.4) that leave $m$ and return contribute
$$
          -m^2\overline{Q_+}-(m+1)^2 Q_+ ,
$$
including half the same-step term. For $V_u$ they give
$$
       -(m-s/2)(m-1+s/2)\overline{Q_+}
            -(m+s/2)(m+1-s/2)Q_+ .
$$
The path that stays at $m$ gives the real diagonal-phase term. Altogether
$$
 \begin{split}
 K_{mm}(U)&=-(2m^2+2m+1)c-(2m+1)^2 d_0/2-i(2m+1)\omega,\\
 K_{mm}(V_u)&=-(1+u^2)c/2-2m^2(c+d_0)-2im\omega .
 \end{split}                                                     \tag{60.6}
$$
These identities use the positive-lag convention of (59.1). In particular a complex off-diagonal coefficient need not have a time-reversal invariant correlation. The imaginary part is retained in the phase of every term.

Insert (60.5)–(60.6) between the vectors of Section 59.3. The Fourier tails can be discarded uniformly in $\mu$ in a compact interval by continuity in circle norm, using unitarity for the expectation and modulus at most one for the leading diagonal. For $V_u$ this applies for each fixed $u$, with dominated convergence in (59.7). This proves (59.2) and (59.4), and hence (59.5).

Finally in the fixed-contrast low-frequency regime the centered variables $h_j,b_j/i$ agree up to $o(1)$ uniformly. This follows from (2.7)–(2.8), (15.2) and the low-frequency matrices just before the last mean change in Sections 6.2 and 6.3. Indeed in (2.7), $p\,\operatorname{Im}(Y_j)_{11}\to D_j/2$ by the sine integral in Section 2.3, as in (15.2), and the commutator contributes $O(p)$. In the stacks the leading centered perturbation is a multiple of the single lower-left matrix $N$ in the internally scaled basis. The constant near-identity mean conjugations do not change the leading centered term. Since $2\theta\to0$ and the covariance tails are uniformly summable this gives $d_0=2c+o(1)$ as claimed.

**Numerical.** [check_coherent.py](../scripts/check_coherent.py) and [output](../data/check_coherent.txt) include two independent resolutions of a finite-bit model of the two actions in (59.6). In particular they test the sign of the phase shift in (60.6) and the secular averaging of the other modes. These checks use an exactly adapted finite-memory example. The estimates in Section 60.1 justify the application to the original, two-sided transfer laws.
