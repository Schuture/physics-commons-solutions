# A source with fixed diameter in wavelengths

**Theorem V′ (proved).** In [Theorem V](pulse.md) the source for the most distant receiver has radius of order $\sqrt{L_{\rm R}/f}$. There is also a result for a source of radius only $C/f$, independent of the desired travel distance. The price here is a receiver of radius a small fraction of the distance. This gives the full Rayleigh power in a lower bound for (7).

Use the assumptions and notation of V. Fix $0<\epsilon<1/10$ and any bounded open interval $I\Subset(0,\infty)$ containing one. For $N_0$ sufficiently large there is a deterministic smooth divergence-free magnetic field $h$ supported in $X=B_{C_2/f}(0)$ with norm one, and a deterministic $1/\sqrt{2M}\le v_0\le1$, such that for **each** time
$$
        C_1/f\le t\le c L_{\rm R},\qquad
             Y_t=B_{\epsilon v_0 t}(v_0 t e_1),
$$
with probability at least $1-\epsilon$,
$$
 \begin{split}
       \|Y_t e^{2\pi i t T}1_{fI}(T)(h,0)\|_W
                                       &\ge 2^{-1/2}-\epsilon,\\
       \|Y_t e^{2\pi i t T}1_{fI}(T) X\|_{W\to W}
                                       &\ge 1-\epsilon.               \tag{V27}
 \end{split}
$$
The constants depend on the fixed data including $\epsilon,I$. One can take $C_1$ large enough for $C_2/f\le \epsilon v_0 t$. The same source works throughout this time range. The probability assertion does not take an intersection over time. In particular, by Fubini and Markov, with probability at least $1-\sqrt\epsilon$ the two bounds hold on at least a $1-\sqrt\epsilon$ fraction of any fixed nondegenerate subinterval of this time range. Measurability follows from strong continuity in time and the strong continuity of the moving projections, using a countable dense set of tests for operator norms.

Consequently for the expectation in [(7)](localization.md) with exponent $p\ge0$,
$$
           M_p(fI)\ \gtrsim_{I,p}\ \min(1,f^3)
                                    (\delta^2 f^4)^{-p} .             \tag{V28}
$$
Here constants may also depend on $F_*,M$. For any fixed $I\Subset(0,\infty)$ of positive length the latter assertion follows also by recentering $f$ at an interior point of $fI$ and adjusting $F_*$. The limit regimes are as in V. The bound does not assert absolute continuity or rule out exponential tails outside a larger core. See [two-branch tests](../code/beam.py) and [output](../data/beam.log).

## 1. The two branches without an eigenvector derivative

Use Section 1 of V through the definition of $k_0=-nf e_1$ and set $v_0=1/n$. We will use a ball of frequencies $|k-k_0|\le\theta f$ for a **fixed** small $\theta>0$, independent of $t,N_0$. At nearby $\nu$ write the matrix $D_\nu(k)$ of (V1) in the fixed decomposition into the first coordinate and the last two, and take the Hermitian Schur complement
$$
      S(k,\nu)=\frac{f}{2n^2}
              \big(D_{TT}-D_{T1}D_{11}^{-1}D_{1T}\big).
$$
The subscript $T$ denotes the fixed two-plane here. For any desired sufficiently small $\beta>0$, choose $A$ large enough and then $\theta$ small enough so that $D_{11}\le-1/2$,
$$
    S(k_0,f)=0,\qquad
    \|\partial_\nu S+I_2\|\le\beta,\qquad
    \|\partial_{k_j} S+v_0\,1_{j=1} I_2\|\le\beta                   \tag{V29}
$$
on $|k-k_0|\le\theta f$, $|\nu-f|\le 4\theta f$. Indeed at the center the mixed blocks vanish and the derivative formulas in (V20) give these bounds with $O_M(1/A)$ error. The off-axis change in the derivatives is $O_A(\theta)$ by the uniform second derivative bounds. We can require $\theta<1/16$. In this region $\|D_{1T}\|\le C_A\theta$.

At each $k$ there are two real roots $\nu_i(k)$, counted by the ordered levels of $S$ crossing zero in this frequency interval. This follows by (V29), since $S(k,f)$ has norm at most $(1+\sqrt3\beta)\theta f$ and the levels decrease with slope in the difference-quotient sense at least $1-\beta$. Take unit null vectors $u_i(k)$, orthonormal if the roots coincide. For unequal roots, pairing their equations gives
$$
  u_2(k)^*\left[-\int_0^1\partial_\nu S(k,\nu_1+s(\nu_2-\nu_1))\,ds\right]u_1(k)=0 ,
$$
so $|u_2^*u_1|\le\beta$. Write $q_i(k)=e_1\times(0,u_i(k))$, with the leading zero of the three-vector understood throughout. On the fixed magnetic plane these columns form a basis matrix $Q_k$ with norm and inverse norm at most two. Define there
$$
            M_t(k)=Q_k\operatorname{diag}(e^{2\pi i t\nu_i(k)})Q_k^{-1}.
$$
In particular $\|M_t(k)\|\le4$. This definition at a double root is independent of basis.

For $k,k'=k+p$ in the ball,
$$
       \|M_t(k')-e^{-2\pi i t v_0 p_1} M_t(k)\|
                            \le C\beta(1+t|p|).                      \tag{V30}
$$
For proof pair the two null equations at $k,\nu_i$ and $k',\nu'_j$. Integrate the derivatives of $S$ along the line joining the two points. With $B$ the average of $-\partial_\nu S$ there and $u=u_i$, $u'=u'_j$, this gives
$$
       |(\nu'_j-\nu_i+v_0p_1)(u')^*B u|\le C\beta |p|,\qquad
              \|B-I\|\le\beta.
$$
The scalar phase difference
$e^{2\pi i t\nu'_j}-e^{2\pi i t(\nu_i-v_0 p_1)}$
times $(u')^*B u$ therefore costs at most $C\beta t|p|$. Replacing this overlap by $(u')^*u$ costs at most $2\beta$, using the bound two on the difference of phases. These latter overlaps are entries of $Q_{k'}^* Q_k$. They differ from the entries of $Q_{k'}^{-1}Q_k$ by $O(\beta)$ by the Gram bound. Thus conjugating the matrix difference in (V30) on the left by $Q_{k'}^{-1}$ and on the right by $Q_k$ proves the bound. Keeping $B$ until **after** estimating the phases avoids any factor of $t$ times a polarization splitting.

## 2. Comparison to magnetic propagation

Use the filter of V now with a fixed small relative scale $s_*>0$, with $[1-s_*,1+s_*]\subset I$. Use $s_*<1/4$ and choose $\theta$ sufficiently small for $4\theta<s_*/4$. Put $\eta=1/(ft)$, so $1\ge\eta\ge r/c$. At each grid momentum in the ball and each root take the plane vector
$$
                p_i=\frac1n\big(-D_{11}^{-1}D_{1T}u_i,\ u_i\big)
$$
in (V22). This time $D_{\nu_i}(k)p_i=0$ exactly and $i C(k)p_i/\nu_i$ differs from $q_i(k)$ by $O_A(\theta)$. Thus (V22) holds with right side $C_A c$ by (V2). In (V24) the last two errors become $C_A\theta+C\delta/A$. The first line and its version at $-\nu_i$ still hold. The negative sign again corresponds to changing the sign of the electric field.

For every desired $\alpha>0$, by taking $A$ large, $\theta$ small and $c$ small in this order, the inequalities (V25) hold with error at most $\alpha$ on each of these two magnetic inputs, with phase given by its own root. Indeed $t f\eta=1$ as before, the roots lie well inside the flat part of the filter, and the constants involving $1/s_*$ are fixed. With the bounded inverse of $Q_k$ they hold, with error $\le4\alpha$, on any unit vector of the fixed plane at $k$, replacing the deterministic phase multiplication by $M_t(k)$. For magnetic inputs define $M_t$ by these symbols and by zero outside the momentum ball and on the first component.

Use $m=(h,0)$ exactly as in Section 3 of V, now with $w_0=C_2/f$. For any $\alpha>0$ as above take $C_2$ large enough to put all except norm $\alpha$ in the two-plane on the smaller ball $|k-k_0|\le\theta f/2$. As in (V26), translation invariance in law gives
$$
 \begin{split}
   (\mathbb E\|D_*(T_L)m\|_W^2)^{1/2}&\le 6\alpha,\\
   (\mathbb E\|
       e^{2\pi i t T_L}\phi_+(T_L)m-\phi_+(T_L)M_t m
                                    \|_W^2)^{1/2}&\le 10\alpha .      \tag{V31}
 \end{split}
$$
Here $M_t m$ is magnetic-only and deterministic. No averaging over the two polarizations is imposed.

## 3. Locating the output and changing volume

Choose $b>0$ with $4b\le\epsilon/\sqrt{2M}$. For any momentum shift $p$ on the grid of the torus with $|p|\le 5/(bt)$ we have
$$
   \|(e^{2\pi i p\cdot x}-e^{2\pi i v_0t p_1})M_t m\|
       \le C\big(\alpha+\beta(1+t|p|)+|p|C_2/f\big).                \tag{V32}
$$
To see this use multiplication by the character to shift the Fourier indices. Drop the portion outside the smaller ball and plane at cost $O(\alpha)$. On the remaining indices (V30) applies because $t\ge C_1/f$ and we choose $C_1$ so large that $5/(bt)\le\theta f/2$. Commuting the shift this way leaves an error bounded by four times the norm of $(e^{2\pi i p\cdot x}-1)m$ plus the tail allowance. This is at most $8\pi |p| C_2/f$ plus that allowance by the source support.

For each of the three coordinate directions use $p=j e_l/L$, $-J\le j\le J$, $J=\lceil4 L/(bt)\rceil$. These shifts meet the bound above since $t\ll L$. The average of $|e^{2\pi i j x/L}-1|^2$ is at least one whenever the distance of $x$ to $L\mathbb Z$ is at least $bt$. Indeed the modulus of the mean character is at most $1/((2J+1)|\sin(\pi x/L)|)$ by the geometric sum, and the denominator exceeds two. Applying this to (V32) in each direction bounds the norm of $M_t m$ outside the cube of radius $bt$ about $v_0t e_1$ by
$$
              C\big(\alpha+\beta(1+5/b)+5C_2/(b C_1)\big).
$$
In particular this norm can be made arbitrarily small. The torus cube in question lies well inside its centered representative.

By finite speed and Fourier inversion as in Section 4 of V, $\phi_+(T_L)$ applied to this deterministic output keeps all except arbitrarily small norm within $Y_t$. Indeed truncate the times in the filter to $|u|\le D_0/(f s_*)$, so the enlargement of the cube fits by taking $C_1$ sufficiently large since $\sqrt3 b<\epsilon v_0/2$. Its omitted integral costs at most four times the Fourier tail. The analogous assertion holds for $\phi_+(T)m$ at the **source** in an enlarged ball of radius $(C_2+D_0/s_*)/f$. Enlarge the asserted $C_2$ at the end for this purpose.

For precision about tolerances, first fix any desired error $\kappa<\epsilon/100$ in each of the two inequalities in (V31) after applying Markov, choosing $\alpha$ so small that the failure probability is at most $\epsilon$ and the $\alpha$ contribution in (V32) after summing is $<\kappa/4$. Choose $\beta$ small enough for its contribution to be $<\kappa/4$. Then make the choices in Section 2, pick $C_2$ for the input, $D_0$ for Fourier tails of norm less than $\kappa/20$, and $C_1$ large enough for all requirements including a last contribution $<\kappa/4$ in (V32) after summing. The physical-space data and torus data give identical solutions on the retained intervals through time $t+D_0/(fs_*)$ for the input $m$. This follows just as in V since $L_{\rm R}\lesssim N^6$. In transferring (V31) it suffices to transfer the first term of the second line and the first line, with the same Fourier tail allowances. One only uses $M_t m$ as a torus comparison. Thus with probability at least $1-\epsilon$ the physical $D_*(T)m$ has norm at most $2\kappa$, and the norm outside $Y_t$ of $e^{2\pi i t T}\phi_+(T)m$ is at most $4\kappa$. The sign and preparation argument in Section 5 of V proves (V27).

## 4. Moment lower bound

Take $t=cL_{\rm R}$, and fix $\epsilon=1/20$. The source meets at most $C(1+1/f)^3$ unit cells. Every receiver cell meeting $Y_t$ has index distance $\gtrsim t$ from each such source cell, for sufficiently large $N_0$ since $F_*$ is fixed and $t\to\infty$. The sum of squared block suprema in (7) over these pairs bounds the squared transfer norm from above by Cauchy–Schwarz. Its expectation is bounded below by a positive constant by (V27). On the other hand by stationarity it is at most $C_p (1+1/f)^3 t^{-p} M_p(fI)$. This proves (V28).

