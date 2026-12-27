This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

Under the regularity, diagonal ETH and state assumptions in Part I.1, both zero-mean-spin examples of Murthy et al. give at most $O(1/L)$ time-average discrepancies, while the dynamical KMS exponents remain unresolved.

1. I corrected the attribution in Parts I.1 and II.1 of `solution.md`. In Supplementary Note 7, Eqs. (S64)–(S66), Murthy et al. assume a nonzero term linear in $S/L$ for a scalar. It contributes at order $L^{-1/2}$ in the thermal mixture and at most $L^{-1}$ for a time average concentrated at fixed spin. Under its hypotheses, Theorem 1 excludes a leading linear term for that scalar and for the quadrupole of Eqs. (20)–(23). The scalar and quadrupole probes give effective exponents $1.038$ and $1.153$ at $\beta=0$, and $1.095$ and $1.154$ at $\beta=0.1$. These are tests of spin dependence using sector averages. In an additional check matching the singlet mean energy to the thermal mean, $L\Delta A$ at $L=20$ drops from $0.4558$ to $0.2987$ at $\beta=0$ and from $0.5112$ to $0.2774$ at $\beta=0.1$.

2. Part II.3, Table B now gives all 115 spin-changing KMS rows with frequency counts. For $B$ at $\beta=0$ in $[1,3]$, $(L^2/S)(-\Gamma_S)$ is $41.6$, $57.0$ and $51.7$ at $(L,S)=(16,3),(18,4),(20,5)$, respectively. Each uses only $\Omega=1$. The new frequency coverage check in Part II.3 gives the minimum level counts in their three bins as $(10,4,4)$, $(10,9,3)$ and $(13,9,7)$ against a cutoff of ten. I limit the rough grouping to the five points at $S/L\le1/6$ ($27.95$–$32.48$) for that operator, temperature and window. Even those five points span $32.88$–$43.86$ if restricted to $\Omega=1$.

3. Part II.3, Table C reports all 88 stored fits with sizes and formal errors. It marks 27 repeats under cutoff labels. Exponents range from $-8.65$ to $5.68$ and standard errors from $0.30$ to $16.72$ (median $1.02$). For $B$ at $\beta=0.1$ in $[1,3]$, the fits give $3.83\pm0.50$ at $S=3$, $3.12\pm0.43$ at $S/\sqrt L=0.67$ and $2.28\pm0.44$ at $S/L=0.167$, compared with $2,1.5,1$. A separate refit at the common center $\Omega=1$ gives $2.83\pm0.56$, $2.01\pm0.58$ and $1.30\pm0.53$, respectively. The solution, `issue.md` and `README.md` now state that the data disfavour a leading $L^{-1/2}$ dynamical residual at $S\sim\sqrt L$ but do not establish the predicted powers. `review_tables.py` independently refits every entry and checks Tables A–C. A new diagonalization through $L=20$ reproduces all 88 exponents to within $6.7\times10^{-10}$.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
