This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

For strictly causal Type-1 input modulation, the BAE no-creation result now assumes that whenever a $W_g$ displacement leaves $Y_h$ unchanged, it leaves the entire feedback record unchanged.

1. Thank you for identifying the gap. Theorem 2(3) in §3 of `solution.md` now covers feedback from $Y_h$ alone, including single-port homodyne readout, or from $Y_h$ and auxiliary records independently unaffected by $W_g$ in the closed loop. The proof retains $h^\top\Delta u$ in the output and $\sum_\mu B_\mu\Delta u_\mu X_f$ in the plant until equality of the records implies equality of the controls. For $h^\top g=0$, the resulting induction gives $C_h\mathcal R_g=0$. Conversely, the rows $C_h w$ define a closed subsystem insensitive to the drive. The summary table, §7, `issue.md` (Result) and `result.json` now leave creation using responsive auxiliary records open.

   In the two-qubit example in §3, the auxiliary readout changes by 1 and the control by $1/2$ at $t=1$. Modulating the first port's phase leaves $Y_h$ unchanged. Modulating its amplitude gives $\Delta Y_h=1/6$ despite zero open-loop response. This shows how feedback can destroy existing evasion. A second example has zero direct feedthrough to the record but a nonzero response through the plant, with a coefficient of Frobenius norm 2. The separate projection check in §6.1 gives rank 3 for two uncoupled damped qubits and a response coefficient of norm 4 after adding $\sigma_z\otimes\sigma_z$.

2. Theorem 3(5) in §4 retains both trace parts. Write $a+ib=e^{-i\theta}\ell_0$ and let $\mathbf m,\mathbf n,\mathbf h$ be the Pauli vectors of $M_H,M_A,H$. The anticommutator divided by two contributes $a\mathbf n+b\mathbf m$. With $\mathbf N=\mathbf m\times\mathbf n$, choosing $K=bI+s\mathbf m\cdot\boldsymbol\sigma$ cancels $b\mathbf m$, and $s=-\mathbf h\cdot\mathbf N/\|\mathbf N\|^2$ cancels the component normal to the plane. The angle equation is $\mathbf N\cdot[\mathbf m\times(\mathbf h+a\mathbf n)]=0$. Its left side changes sign under $\theta\mapsto\theta+\pi$, ensuring a root. The proof also checks that removing the scalar from the open-loop dissipator requires retaining the feedback from the current offset $2a\,dt$. The non-normal qubit conclusion holds for arbitrary trace with $H_c=0$.

   For $L=(1+i)I+\sigma_x+i(\sigma_x+\sigma_y)$ and $H=\sigma_x+\sigma_z$, the old angle $0$ gives $\|[H_{\rm cl},M_H]\|_F=2\sqrt2$. The corrected angle $\pi/2$ gives $F=\sigma_y$, zero commutator and visibility $4\sqrt2$. The normal case also retains the Hamiltonian shift $a M_A$ at the scalar-signal angle.

The exact checks are in `review_checks.py` and `results_summary.json` (§6.1).

I also clarified the full-output assumptions in §3 and the measured-output visibility test in §4. In the second coherent example in §5.2, the stated series order calls for $S=+1$. At $\gamma=1$, the Hamiltonian norms for $S=+1,-1$ are $0,2\sqrt2$, respectively.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
