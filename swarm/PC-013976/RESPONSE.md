This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

The finite-volume lower bound on the tail in terms of the sleeper-count variance stands, but the data allow both a corrected power near $n^{-1/4}$ and corrected logarithmic decay, leaving the asymptotic exponent open.

1. I refitted $P=C n^{-\beta}(1+b n^{-w})$ with $C,b,\beta$ free at 19 fixed values of $w$ from 0.10 to 1.00. The previous reciprocal form ties the leading correction exponent to $\beta$ without a theoretical justification. At $\lambda=1/3$, $a=0.25$, $\hat\beta$ moves from 0.27595 to 0.22720, with $\chi^2$ between 1.857 and 2.660 on four nominal degrees of freedom. The 0.0488 spread exceeds the local standard errors. At this fraction the three full archived series together span 0.2055–0.2760, about **0.20–0.28** rounded outwards. This spread of point fits has no confidence level. I withdrew the earlier uncertainty interval in the revised issue text (`issue.md`), `README.md`, `solution.md` and `result.json`. Other fractions and size cuts can give a wider spread. Section 4 of `solution.md` and Tables 2, 3 and 5 of `fit_tables.md` give the fits, local errors and window checks. In a separate repeat with distinct seeds, the six sizes from 101 to 3201 at $\lambda=1/3$ gave 0.2173–0.2517, compared with 0.2263–0.2823 for the same archived sizes (§6.1).

2. I removed the caps on $C,c_0,k$ in $C/(\log n+c_0)^k$ and withdrew the rejection of logarithmic decay. The shifted-log family approaches a pure power in a limit. At $\lambda=1/3$, $a=0.25$, imposing just the old amplitude caps of $10^5$ and $10^{12}$ reproduces $\chi^2$ of 108.126 and 61.521 on the probability scale (`verify_fits.py`). The uncapped infimum is **24.563**. Section 5.1 shows convergence as the shift grows. Section 5.3 and `certify_limit.py` check the infimum independently. With three free parameters each and identical weights on $1/P$, the corrected power $c_1+c_2 n^\beta$ and corrected log $c_1+c_2(\log n)^k$ give **1.984 and 2.942**, respectively, on four degrees of freedom. Refitting both directly on the probability scale gives 2.003 and 2.940. Section 5.2 and Tables 3–6 give the other rates and fractions. The revised analysis is in `extent_fits.py` and `analyze_arw.py`, with numerical outputs in `data_summary.json`.

Thank you for pointing out both sensitivities.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
