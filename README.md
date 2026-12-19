# OQP F19: Five Zero-Gap Theorems for the Gagatsos Wigner–Wehrl Conjecture

Complete proofs and **100% pure interval-arithmetic (`mpmath.iv`) + exact rational symbolic (`SymPy`)** verification certificates addressing five open sub-problems of [Open Quantum Problems — F19](https://openquantumproblems.com/F19) (C. N. Gagatsos, `arXiv:2611.30969`, Nov 2026).

## Main Results ([Full Manuscript](OQP_F19_SUBMISSION_MANUSCRIPT.md))

1. **Theorem 1 — Complete Rényi-$\alpha$ Phase Diagram ($\alpha \in (0, \infty]$) & Rational SOS Laguerre $L^1$ Bound**:
   - Exact threshold $\alpha_1^* \in [0.28870337711563801763336518353073,\; 0.28870337711563801763336518353273]$.
   - Strictly FALSE for all $\alpha > 1/2$ (asymmetric cat states) and all $\alpha < \alpha_1^*$ (`|1>`).
   - Holds for all phase-invariant states **iff** $\alpha \in [\alpha_1^*, 1/2]$ via concavity of $\rho \mapsto \exp(h_\alpha(Q_\rho))$ and a new rational SOS Cauchy–Schwarz bound $\|W_n\|_1 \le 1.02143\sqrt{n} + O(n^{-1/2})$ ($0.99919\sqrt{n}$ at deg-4 SOS).
   - **Certification**: Pure `mpmath.iv` monotone-endpoint Riemann sums ($I_{\text{inv}} \le 213977/500000$), exact `SymPy` positive-coefficient polynomial for all $n \ge 25$, and pure `mpmath.iv` IVT root-bracketing for $n = 2 \dots 24$.
2. **Theorem 2 — ALL Two-Level Fock Superpositions $a|0\rangle + b|n\rangle$ ($n \ge 1$, $a, b \in \mathbb{C}$)**:
   - Magic-Subtraction Radial-Cutoff Inequality + **non-asymptotic pure `mpmath.iv` certification of all 5 regions for ALL $n \ge 81 \to \infty$** (`certify_f19_infinite_tails_pure_iv.py`, `28` compactified boxes on $[0.50, 1.00] \times [0, 1/81]$ + Regions A, B, C1, D2) + pure `mpmath.iv` zero-grid interval covers for $n = 5 \dots 80$ (`19,888` intervals) and $n = 1 \dots 4$ (`634` intervals + exact 1D negative-disk bound).
3. **Theorem 3 — Author's Question (i): Strict Local Maximality of Coherent States**:
   - Purely analytic proof with explicit radius split $R(\varepsilon) = \kappa \varepsilon^{-1/(2N)}$ giving universal quadratic gap $\ge \varepsilon^2 + O(\varepsilon^3)$ vs $O(\exp(-c_N' \varepsilon^{-2/N}))$.
4. **Theorem 4 — $m$-Mode Weak Bound $(4\pi)^{-m}$ for ALL $m \ge 1$**:
   - 5-line analytic proof via $2m$-dimensional phase-space Jacobian $4^m$.
5. **Theorem 5 — Two-Component Schrödinger Cat States $a|\alpha\rangle + b|\beta\rangle$ ($|\alpha-\beta|/2 \ge 1.5$, ALL weights & phases)**:
   - Exact quadratic negative-Wigner strip + pointwise $\frac{V^2}{8U}(1 - \cos 2w)$ Husimi boost: **100% non-asymptotic pure `mpmath.iv` certification** of small-$\theta$ tail ($z \ge 4.5a$, all $a \ge 1.5$), large-$a$ tail ($a \ge 3.5 \to \infty$, `W0` + `51` `W1` + `74` `W2` compactified boxes, asymptotic peak $\frac{32\sqrt{2}}{19\pi} \approx 0.75816 < 1$), and `988` pure `mpmath.iv` boxes on $[1.5, 3.5] \times [0, 4.5a] \times [-1, 1]$.

## Lean 4 Kernel Verification (`lean4/`, Zero Dependencies, Zero `sorry`, Zero `native_decide`)

```bash
lean lean4/OqpF19.lean       # ~4s: Symbolic X^6 Laguerre central moments, SOS positivity/tail/dP zones, ALL n >= 25 (replaces SymPy), Thm 1E/3/5 algebra
lean lean4/DarbouxCert.lean  # ~3s: 805-interval exact Nat Darboux certificate proving I_inv < 1071/2500 (replaces mpmath for I_inv; ZERO axioms!)
```
See [`lean4/README.md`](lean4/README.md) for the exact formalized scope and `#print axioms` audit.

## Reproducing All Python Pure-IV Certificates from Scratch

```bash
pip install -r requirements.txt
python verify_f19_cleanroom.py                 #  ~60s: Pure-IV + SymPy Theorem 1 (all n >= 1) & Theorem 2 cross-check
python certify_f19_infinite_tails_pure_iv.py   #   <1s: Non-asymptotic pure-IV tails for Theorem 2 (all n >= 81) & Theorem 5 (all a >= 3.5, z >= 4.5a)
python certify_f19_t2_n5to80_pure_iv.py        #  ~95s: 100% Pure-IV zero-grid Theorem 2 (n = 5..80, 19,888 ivs, live pure-IV ||W_5||_1)
python certify_f19_t2_n1to4_pure_iv.py         # ~190s: 100% Pure-IV zero-float64 Theorem 2 (n = 1..4, 634 ivs, live pure-IV ||W_1..W_4||_1)
python certify_f19_t5_cat_pure_iv.py           #  ~62s: 100% Pure-IV zero-grid Theorem 5 compact box (988 boxes)
python verify_cat_bounds_2d.py                 #   ~5s: Direct 2D quadrature check of Theorem 5 bounds
```

## License & AI-Use Disclosure
- Manuscript & proofs: **CC BY 4.0**; Verification code: **MIT License**.
- AI assistance (Google Antigravity / Gemini) was used to explore candidate bounds, derive proofs, draft the manuscript, and implement pure interval-arithmetic (`mpmath.iv`) and exact symbolic (`SymPy`) certificates; all claims were independently verified by deterministic scripts exiting with code `0`.
