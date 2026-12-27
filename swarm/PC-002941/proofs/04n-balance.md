# 4N. A disordered choice that also preserves coherent amplitude

**Proved.** We can keep the complex mean transmission bounded away from zero by changing the statistics of the free inputs in the controlled family. This part applies in particular to the finite-thickness layers in 4H. Sections 7F–7H will also use it for waves crossing planes of balls. The input constructed here is a stationary ergodic **positive-entropy binary process**, with entropy per group arbitrarily close to $\log 2$. It is not independent. The one-dimensional example in this section permits Bragg peaks away from the protected interval. Section 4M concerns a different law on the inputs.

## N1. Simultaneous control of accumulated phases

Let a finite list of real phase functions $\theta(x,k)$ be given on bounded real input sequences $x=(x_j)_{j\in\mathbb Z}$ in a neighborhood of the constant zero input and on a compact interval of $k$ (possibly one interval per function). Use the left shift $S$ and $\theta_j(x,k)=\theta(S^j x,k)$. Assume joint continuity in product topology, uniform bounds on derivatives in $k$ through order 24, and uniform locality
$$
     |\theta(x,k)-\theta(\widehat x,k)|
        \le C_p(1+R)^{-p}
      \quad\text{if }x_j=\widehat x_j\text{ on }|j|\le R       \tag{4N.1}
$$
for every fixed $p$. Only finitely many such bounds are needed. The conditions hold for the lifted angles of 4H by M1 and the preceding construction. Use any prescribed $\varepsilon>0$. We claim there is a shift-invariant closed set of sequences using the two symbols $0,\delta$ with $\delta>0$ as small as desired, and real functions $\bar\theta(k)$, such that on the set
$$
     \boxed{\displaystyle
     \left|\sum_{j=a}^{b-1} \theta_j(x,k)-(b-a)\bar\theta(k)\right|
                           <\varepsilon}                      \tag{4N.2}
$$
for every integer interval, **all** $k$, and all functions on the list. This set supports an ergodic measure with entropy as specified above. The same proof works for a finite union of compact intervals.

Here are the details. Take an increasing sequence of integers $L_n$ with $L_{n+1}=L_n^2$, starting with $L_0$ large. At length $L_0$ start with all binary words. At a subsequent length $L=L_n$ start with all concatenations of the previously retained $L_{n-1}$ words. At **each** length, including $L_0$, partition the candidates into bins as follows.

* Record the first and last $\lceil L^{1/4}\rceil$ letters.
* For each phase function use the sums over the word with its own periodic extension. These are functions of $k$ with derivatives through order 24 bounded by $C L$. Divide the interval into pieces of length at most $L^{-1/4}$ using $O(L^{1/4})$ pieces. At each left endpoint record derivatives of orders 0 through 23 rounded down to multiples of $L^{-6}$.

There are at most $\exp(C L^{1/4}\log L)$ bins including both specifications, since each derivative has only $O(1+L^7)$ possible rounded values. Retain a largest bin, using e.g. lexicographic order to break ties, with word set $\mathcal W_n$. Two sums in the bin differ uniformly by $O(L^{-5})$ by Taylor's formula, including the $C L(L^{-1/4})^{24}$ remainder. In any concatenation of retained words the phase sum over a whole aligned word differs from its periodic-extension value by at most $C_p L(1+L^{1/4})^{-p}$, since the neighboring words have the same prescribed ends. Hence for large $L_0$ all such block sums at level $n$ for each function lie within $L_n^{-4}$ of a common function, uniformly. Furthermore,
$$
       L_n^{-1}\log|\mathcal W_n|\ \ge\
           \log 2-C\sum_{i=0}^n L_i^{-3/4}\log L_i .           \tag{4N.3}
$$
The constants are independent of the choice of the sufficiently small two-symbol subset of the input domain.

Let $X_n$ be the compact shift-invariant set of all concatenations of $\mathcal W_n$ with all shifts. The sets are nonempty and nested. In $X=\bigcap X_n$ one can use compatible tilings at every level, by taking a subsequence of tilings at successively higher levels with the offsets stabilized at each fixed level. Each finer tiling exists by the concatenation rule. For any invariant probability on $X$ take $\bar\theta$ to be the expectation of the phase. Then the common block value at each level differs from $L_n\bar\theta$ by at most $L_n^{-4}$. Indeed split a very long interval into aligned blocks and two ends, take expectations and let its length tend to infinity. Thus any whole block costs at most $2L_n^{-4}$ in (4N.2).

In any finite interval take first the full blocks at a level exceeding its length (there are none), then repeatedly subdivide the two partial blocks at the ends. There are at most $2L_{n+1}/L_n=2L_n$ newly used blocks at each level $n$. The remaining two end fragments use at most $2L_0$ letters. Take $L_0$ large so that $4\sum_n L_n^{-3}<\varepsilon/2$ and the loss in (4N.3) is as small as desired. Then choose $\delta$ so small that $2L_0$ times the oscillation of each one-step phase over the input cube of radius $\delta$ at fixed $k$ is less than $\varepsilon/2$ uniformly. This is possible by compactness and continuity. These choices give (4N.2).

For completeness the high count in (4N.3) indeed gives an ergodic law, even though some words may disappear under later selections. Put independent uniform words of $\mathcal W_n$ in blocks and choose a uniform offset modulo $L_n$, giving invariant measures on $X_n$. Take a subsequential weak limit by diagonal selection of all cylinder probabilities on the finite alphabet. Consistent cylinder probabilities give a probability on the compact product, for example by sampling successive finite extensions by their conditional probabilities. This gives an invariant measure on $X$. For an invariant binary measure let
$$
       h=\lim_{l\to\infty}H_l/l=\inf_l H_l/l,\qquad
       H_l=-\sum_{\text{words of length }l} p_w\log p_w
$$
with $0\log0=0$. The limit follows by subadditivity (divide a long word into pieces), since conditioning decreases the entropy by concavity of $-s\log s$. The chain rule used here follows by splitting $\log p$ into the two logarithms of marginal and conditional probabilities. Conditioning the independent word law on the offset shows its rate is at least $L_n^{-1}\log|\mathcal W_n|$ by the complete blocks. As $h$ is an infimum of continuous functions, the limit law has at least the common lower bound in (4N.3).

Entropy rate is affine under a mixture of two invariant laws: conditioning on the mixture index changes $H_l$ by at most $\log 2$, by the chain rule and concavity. Maximize $h$ on the compact invariant measures on $X$, then successively minimize an enumeration of all cylinder probabilities on the compact sets of remaining maximizers. This specifies a single law. It is extreme among invariant laws by affinity at each step and uniqueness from all the cylinder probabilities. It is ergodic, since a nontrivial invariant event would split it into two distinct invariant laws. Positive entropy excludes a periodic realization almost surely (an ergodic law with periodic sequences of positive probability would be supported on a finite orbit).

## N2. Application to the layers

Use this new law on the free labels of H1 with the layer construction in H2, with the uniform size taken sufficiently small. Translate by an independent uniform origin modulo two. This again gives an exact-gap stationary ergodic process. The odd half-separations display the binary input, and the same period argument as in H1 applies. H4 gives the spectral conclusion and the uniform power bound for every realization.

In fact for every sufficiently small $0<k<k_*$, and **every** length $L\ge0$,
$$
                        |\mathbb E t_L|\ge c>0 .               \tag{4N.4}
$$
To see this, use the host-scaled real basis $(u,u'/k)$, with phases referenced to the two faces. The derivative scaling and the changes in H2 and M1 show that the product over $n$ whole groups is, in norm,
$$
       T_0 R\!\left(\sum_{j=0}^{n-1}\theta_j\right) T_0^{-1}
                    +O(k),\qquad
       T_0=\operatorname{diag}(1,m),\quad m=\sqrt{1+2b\lambda}.
$$
Indeed changing $p$ to $k$ contributes the indicated scaling. The gauges $e^{W U}$ and $S$ are $1+O(k^2)$. The normalized $Q$ of M1 has upper entry $O(k^3)$ and positive diagonal, hence is $1+O(k^3)$. The constant shift of the phase lift is chosen near zero. In particular $\theta_j=O(k)$ uniformly. Bounded-length partial cells cost another $O(k)$, since the physical generator on layers or host in the host scaling is $O(k)$. For any $L$, $n=L/2+O(1)$ regardless of the origin, so (4N.2) gives distance $O(k+\varepsilon)$ from the deterministic
$$
              T_0 R\big((L/2)\bar\theta(k)\big) T_0^{-1}.
$$
This also holds for short intervals with no complete group. This deterministic transfer has uniformly bounded norm and inverse. Its transmission modulus is bounded below by (3.2), and the transmission complex amplitude is Lipschitz on the bounded transfers in use since it is the reciprocal of a traveling diagonal entry of modulus at least one. Choose $\varepsilon$ and then $k_*$ sufficiently small. All samples now lie in an amplitude disk about that deterministic transmission with radius at most half its uniform lower bound. This proves (4N.4), unchanged by any common lead phase. All size choices can be made uniformly in the binary restriction of the original small-input family, as required in N1.

**Numerical.** [check_balance.py](../scripts/check_balance.py) verifies the counting and discrepancy step on two finite-range functions in short binary words, as well as the scaling of the bounds and the amplitude implication. See [output](../data/check_balance.txt). We use no finite-size inference about the positive entropy of the limiting law.
