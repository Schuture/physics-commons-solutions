# Why an exact gap eliminates the memory term

This note checks the obstruction used in Sections 2.3–2.5 of [the solution](solution.md). The statement is about the full limiting response and a specified range of fixed-time overlaps. A fit to only part of the response is insufficient.

At a fixed initial temperature $T>0$, suppose (1)–(4) hold with classical finite-time solutions, $0\le C\le1$, $R\ge0$ and locally bounded $\mu$. Let $Q(t)=C(t,0)\to q>0$. For each fixed $v$, suppose $\limsup_{t\to\infty} C(t,v)\le C_1<1$, where $q\le C_1$. Assume weak convergence of finite measures on $[0,1]$,
$$
M_t(B)=\int_0^t {\bf1}_{C(t,u)\in B} R(t,u)\,du
\quad\Longrightarrow\quad
M=a\delta_1+m{\bf1}_{(C_1,1)}\,dc .
$$
Here $\omega=\sqrt{f''(1)}$, $a=1/\omega$, $m=\omega/f'(1)-a>0$. Thus $\chi_t=M_t([0,1])\to\chi=a+m(1-C_1)$. Section 2.3 assumes local uniform convergence to continuous limits. The following argument instead uses finite-time differentiability of the response in the second time to control its value at $v=0$.

## 1. Control on compact intervals

For $t>v$, the Green function in (2) satisfies
$$
\partial_v R(t,v)=\mu(v)R(t,v)-\int_v^t R(t,u)K(u,v)\,du,\qquad
K(u,v)=f''(C(u,v))R(u,v).
$$
Indeed, for this identity hold the coefficients $\mu,K$ of the linear Volterra equation fixed. Differentiating (2) with respect to the lower time gives the same linear equation for $\partial_vR$ with forcing $-K(t,v)$. Its diagonal value is $\mu(v)$ since $R(v^+,v)=1$ and $\partial_tR(v^+,v)=-\mu(v)$. Variation of constants gives the displayed formula, which can also be checked by differentiation in $t$.

For $0\le v\le L<t$, nonnegativity of $K$ and (5) give
$$
0\le R(t,v)\le R(t,0)\exp\!\left(\int_0^v\mu(w)\,dw\right)
\le B_L=\exp\!\left(\int_0^L|\mu(w)|\,dw\right)
$$
because $R(t,0)\le Q(t)\le1$. The same bound applies to $R(u,v)$ for $u\ge v$, by continuity up to the diagonal. Thus
$$
|\partial_vR(t,v)|\le B_L\big(\sup_{[0,L]}|\mu|+\|f''\|_\infty\chi_t\big).
$$
This gives a uniform Lipschitz bound on $[0,L]$ for all large $t$.

## 2. No surviving response at fixed earlier times

For $0<\epsilon<1-C_1$, split the integral over $[0,L]$ according to whether $C(t,u)>C_1+\epsilon$. The contribution on that set goes to zero by dominated convergence, using $B_L$ and the pointwise $\limsup$ assumption. The rest has limit superior at most $M([0,C_1+\epsilon])=m\epsilon$, by weak convergence on the closed interval. Taking $\epsilon\downarrow0$ shows $\int_0^L R(t,u)\,du\to0$. Nonnegativity and the Lipschitz bound imply uniform decay on each such interval. A value bounded away from zero would give a positive integral on an interval of fixed width, even at the endpoint $v=0$.

Hence $r_\infty(v)=0$ for every finite $v$. On $[0,L]$ the integrand in (6) is bounded in absolute value by $2\beta\|f'\|_\infty R(t,u)$. On $[L,t]$ the absolute integral is at most $2\beta\chi_t\sup_{u\ge L}|f'(Q(u))-f'(q)|$. First taking $t\to\infty$ and then $L\to\infty$ yields $\Delta_{\rm mem}(\infty)=0$. Equation (7) now gives
$$
T=\chi f'(q)/q .
$$

## 3. The continuous-onset limit

If $\mu_\infty=2\omega$, evaluating (3) in the limiting measure gives
$$
2\omega=a[f''(1)+f'(1)]+m[f'(1)-C_1 f'(C_1)]+\beta q f'(q).
$$
The same equation at the weak reference has $q=C_1=0$. Subtracting gives the FFRT balance (14). Together with (8) it requires
$$
q^2=m\chi C_1 f'(C_1).
$$
At fixed mixture parameters $\chi\ge a>0$ and $x f'(x)$ is strictly increasing from zero for $0\le x\le1$. Consequently along any sequence of these steps with $q\downarrow0$ one has $C_1\to0$ and $\chi\to a+m=\chi_W$. Inserting $f'(q)/q=p\lambda q^{p-2}+s(1-\lambda)q^{s-2}$ gives the limits in Section 2.4. A continuous onset at $T_{cu}>0$ for $p\ge3$ or at $T_{cu}>2\lambda\chi_W$ for $p=2$ is incompatible with this step. For $p=2$, weak-glass marginal stability implies $2\lambda\chi_W\le\sqrt{2\lambda}$ (Section 2.2), so any continuous onset in the paramagnetic Gibbs regime ($T_{cu}>T_c\ge\sqrt{2\lambda}$) lies strictly above $2\lambda\chi_W$ and excludes this step. This is a necessary-condition argument and makes no assertion of a solution at the limiting temperature.

For the independent finite-$q$ bounds in Section 2.5, run `python3 step_certificate.py --fractions`. The proof of the interval bounds and the rational witnesses are in [the program](step_certificate.py).

## 4. A check on the weaker hypothesis

Now discard the step. Consider the assumptions in (11)–(12) and (16)–(17) with $p\ge3$, $q\downarrow0$ and $T\to T_{cu}>0$. It is important that (17) applies to the *difference* from the weak profile. To check this distinction, let $N_q$ be the pushforward of $r_\infty(u)\,du$ by $u\mapsto c_\infty(u)$. For each continuous $g\ge0$, compact convergence and positivity give
$$
\int_0^L g(c_\infty(u))r_\infty(u)\,du\le\int g\,dM.
$$
Taking $L\to\infty$ shows $N_q\le M$. From (17),
$$
\int_q^1 |h_q(c)|\,dc\le H(K-1)q+(Kq)^{1-s}o(q^s)=O(q).
$$
Thus for any fixed $K'>1$ one has $M([0,K'q])=O(q)$. Also $\int f''\,dM\to a f''(1)+m f'(1)=\omega+m f'(1)$ since $f'(0)=0$.

Suppose in addition that the entire measure $N_q$ is supported on $[0,K'q]$. Its mass is $O(q)$ and there $f''=O(q^{p-2})$. Consequently $\int f''\,dN_q=O(q^{p-1})$ and $\kappa\to\omega-m f'(1)=1/\chi_W>0$. The right side of (12) is at most $\int f''\,dN_q+\beta f'(q)=O(q^{p-1})$ because $0\le Q\le1$. Dividing (12) by $q$ would give $1/\chi_W=0$. This excludes the additional support restriction and leaves open whether (17) itself holds.
