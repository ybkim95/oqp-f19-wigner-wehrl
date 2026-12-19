# Lean 4 Kernel Verification for OQP F19 (`leanprover/lean4:v4.20.0`)

Standalone, zero-dependency pure Lean 4 Core verification (`zero sorry`, `zero native_decide`, standard Lean kernel axioms only — verified by `#print axioms` at the end of both files).

## Quick Verification (~8 seconds total)

```bash
lean lean4/OqpF19.lean
lean lean4/DarbouxCert.lean
```

## What Is Formally Verified Inside the Lean 4 Kernel

1. **`OqpF19.lean`** (zero external imports, zero `sorry`):
   - **Exact Symbolic Laguerre Tridiagonal Multiplication Operator & Central Moments**: Iterates the exact tridiagonal operator $X$ six times symbolically in $\mathbb{Z}[n]$ and proves `laguerre_mu2_all_n`, `laguerre_mu4_all_n`, and `laguerre_mu6_all_n` for all $n \in \mathbb{Z}$.
   - **Rational SOS Polynomial $P(s)$**: Proves exact cubic identity (`sos_poly_eq_cubic_norm`), strict positivity $P(s) \ge 1$ for all rational $s \ge 0$ (`sos_poly_ge_one`), tail lower bound $P(u^2) > 29 u^6$ for all rational $u \ge 8$ (`sos_poly_tail_gt_29u6_rat`), and exact derivative sign/monotonicity zones on $[0, u_{1a}^2]$, $[u_{1b}^2, u_{2a}^2]$, and $[u_{2b}^2, \infty)$ (`dP_pos_on_seg1`, `dP_neg_on_seg2`, `dP_pos_on_seg34`).
   - **All-$n \ge 25$ Theorem 1 Certificate (`theorem1_all_n_ge_25`)**: Replaces `SymPy` completely inside the Lean 4 kernel — proves for **every integer $n \ge 25$** that $\operatorname{UB}_3(n)^2 / n < (104433/100000)^2$ using $I_{\text{inv}} \le 1071/2500$.
   - **Theorem 1 Concavity Exponent Equivalence (`theorem1_concavity_exponent_iff`)**, **Theorem 3 Local Expansion Identity (`theorem3_remainder_exact`)**, and **Theorem 5 Pointwise Husimi Lower Bound (`theorem5_pointwise_husimi_boost`)** for all rational $0 \le V \le U$, $U > 0$, $\cos w \in [-1, 1]$.
2. **`DarbouxCert.lean`** (zero external imports, zero `sorry`, **ZERO axioms**):
   - Machine-checks zero-gap contiguity (`seg1_contig..seg4_contig`), exact cleared-denominator integer upper bounds (`seg1_upper..seg4_upper`) across all **805 adaptive rational intervals**, tail bound (`tail_unit_bound`), and total upper sum (`darboux_total_lt_1071_2500`: `42,839,918 < 42,840,000`, proving $I_{\text{inv}} < 1071/2500 = 0.4284$ without `mpmath` or floating-point arithmetic).

## Honest Scope Boundary
The continuous transcendental steps (Robbins's Stirling bound for $R_{\alpha_1^*}(|n\rangle)/\sqrt{n} > 1.04433$, the finite $n = 2\dots 24$ Laguerre root brackets, and the transcendental `erfc`/incomplete-gamma enclosures in Theorems 2 and 5) remain certified in pure `mpmath.iv` by the companion Python scripts.
