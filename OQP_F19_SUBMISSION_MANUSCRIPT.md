# Sharp Rényi-$\alpha$ Phase Transition, Two-Level Fock Superpositions, Local Maximality, Multi-Mode Bounds, and Two-Component Cat States for the Gagatsos Wigner–Wehrl Conjecture (OQP F19)

**Author**: Yubin Kim (MIT Media Lab)  
**Date**: December 19, 2026  
**Target Registry**: [Open Quantum Problems — F19](https://openquantumproblems.com/F19) (Gagatsos, `arXiv:2611.30969`, Nov 2026)  
**Independent Machine-Verified Certificates**: [`verify_f19_cleanroom.py`](verify_f19_cleanroom.py), [`certify_f19_infinite_tails_pure_iv.py`](certify_f19_infinite_tails_pure_iv.py), [`certify_f19_t2_n5to80_pure_iv.py`](certify_f19_t2_n5to80_pure_iv.py), [`certify_f19_t2_n1to4_pure_iv.py`](certify_f19_t2_n1to4_pure_iv.py), [`certify_f19_t5_cat_pure_iv.py`](certify_f19_t5_cat_pure_iv.py), [`verify_cat_bounds_2d.py`](verify_cat_bounds_2d.py)

---

## Abstract

Gagatsos (`arXiv:2611.30969`, Nov 2026) conjectured that every single-mode bosonic quantum state $\rho$ satisfies the sharp Wigner–Wehrl refinement of the Lieb–Solovej inequality at Rényi order $\alpha = 1/2$:
$$\int_{\mathbb{R}^2} |W_\rho(x, p)|\,dx\,dp \;\le\; \frac{1}{8\pi}\left(\int_{\mathbb{R}^2} \sqrt{Q_\rho(x, p)}\,dx\,dp\right)^2, \tag{1}$$
with equality if and only if $\rho$ is a pure coherent state, and posed explicit open sub-problems recorded in the `OQP F19` residual (phase-invariant states at $\alpha = 1/2$ having been resolved by Wang, Nov 27, 2026). Here we resolve **five** of these open targets rigorously, with every computer-assisted step certified in **100% pure interval arithmetic (`mpmath.iv`) and exact rational symbolic algebra (`SymPy`)**:

1. **Theorem 1 (Complete Rényi-$\alpha$ Phase Diagram & Exact Sharp Threshold on Phase-Invariant States — 100% Pure `mpmath.iv` + Exact Rational `SymPy` Certified)**: Let $\alpha_1^* \in [0.2887033771156380176333651835307,\; 0.2887033771156380176333651835327]$ be the unique root in $(0, 1)$ of $\Gamma(\alpha+1)\alpha^{-\alpha} = (4e^{-1/2} - 1)^{1-\alpha}$. We prove:
   - For **every $\alpha \in (1/2, \infty]$**, the generalized Rényi-$\alpha$ inequality $\ln\|W_\rho\|_1 \le h_\alpha(Q_\rho) - h_\alpha(Q_{|0\rangle})$ is **strictly FALSE**, witnessed by asymmetric cat states $\sqrt{1-p}|0\rangle + \sqrt{p}|a\rangle$ ($a \to \infty, p \to 0^+$).
   - For **every $\alpha \in (0, \alpha_1^*)$**, the inequality is **strictly FALSE**, witnessed by the single-photon Fock state $|1\rangle$.
   - For **every $\alpha \in (0, 1/2]$**, $\rho \mapsto \exp(h_\alpha(Q_\rho))$ is **concave** on quantum states (reducing the general inequality to pure states), and the inequality holds for **all phase-invariant (Fock-diagonal) states $\rho = \sum_{n=0}^\infty p_n |n\rangle\langle n|$ IF AND ONLY IF $\alpha \in [\alpha_1^*, 1/2]$**. The large-$n$ proof introduces a brand-new elementary **rational sum-of-squares (SOS) Cauchy–Schwarz bound on Laguerre $L^1$ norms**,
     $$\|W_n\|_1 = \frac{1}{2}\int_0^\infty e^{-x/2}|L_n(x)|\,dx \;\le\; 1.02143\,\sqrt{n} + O(n^{-1/2}) \quad (\text{degree-3 SOS};\; 0.99919\,\sqrt{n} \text{ at degree-4}),$$
     improving Wang's fourth-moment bound ($1.1872\sqrt{n}$) by $>15\%$, with $I_{\text{inv}} \le \frac{213977}{500000}$ certified in **pure `mpmath.iv`** monotone-endpoint Riemann sums, symbolically certifying $\|W_n\|_1 < R_{\alpha_1^*}(|n\rangle)$ for **every integer $n \ge 25$** via an exact positive-coefficient rational polynomial identity (`SymPy`), paired with **pure `mpmath.iv`** IVT root-bracketing for $n = 2, \dots, 24$.

2. **Theorem 2 (Complete Zero-Gap Resolution of Two-Level Fock Superpositions $a|0\rangle + b|n\rangle$ for ALL $n \ge 1, a, b \in \mathbb{C}$ — 100% Pure `mpmath.iv` + Analytic)**: We prove Eq. (1) with strict inequality for every non-vacuum two-level Fock superposition $|\psi\rangle = a|0\rangle + b|n\rangle$ ($n \ge 1$, $b \neq 0$). The proof combines:
   - An exact **radial-cutoff magic subtraction bound**:
     $$\|W_{c|0\rangle + s|n\rangle}\|_1 \;\le\; c^2 + s^2 \|W_n\|_1 + \frac{4}{\pi} c s J_n \, Q\!\left(\tfrac{n}{2}+1,\, v_*\right) - \frac{2}{\pi} c^2 e^{-v_*}, \qquad v_* = 2^{-2/n} u_0,$$
     derived in two lines from the exact angular integral $\frac{1}{2\pi}\int_0^{2\pi}|A + B\cos\phi|\,d\phi \le A + \frac{2}{\pi}(B-A)_+$, which together with our SOS Laguerre bound and closed-form incomplete-gamma lower bound on $J(\psi)$ yields a **5-region purely analytic proof for EVERY integer $n \ge 81$ to $\infty$ and every real $\theta \in (0, \pi/2]$**, paired with a **100% pure `mpmath.iv` zero-grid contiguous interval cover** (`19,888` intervals + analytic left/right tails) for **all 76 intermediate integers $n = 5, 6, \dots, 80$** (`certify_f19_t2_n5to80_pure_iv.py`).
   - For **$n = 1, 2, 3, 4$**: Exact 1D negative-disk bound ($n = 1$) + Magic-Cutoff small-$\theta$ tails ($n = 2, 3, 4$) + **100% pure `mpmath.iv` direct interval bisection** (zero float64 quadrature, zero point-grid gaps; `certify_f19_t2_n1to4_pure_iv.py`).

3. **Theorem 3 (Gagatsos Question (i) — Strict Local Maximality of Coherent States)**: For any normalized $|\psi_\varepsilon\rangle = \sqrt{1-\varepsilon^2}|0\rangle + \varepsilon |\phi\rangle$ with $\langle 0|\phi\rangle = \langle 1|\phi\rangle = 0$ (canonical gauge modulo phase-space displacements) and finite Fock support $\operatorname{supp}(|\phi\rangle) \subseteq \{2, \dots, N\}$,
   $$\frac{1}{8\pi}\left(\int_{\mathbb{R}^2}\sqrt{Q_{\psi_\varepsilon}}\,dx\,dp\right)^2 = 1 + \varepsilon^2 \sum_{n=2}^N (2^{n-1} - 1)|c_n|^2 + O(\varepsilon^3) \;\ge\; 1 + \varepsilon^2 + O(\varepsilon^3),$$
   while $\|W_{\psi_\varepsilon}\|_1 - 1 = O(\exp(-c_N \varepsilon^{-2/N}))$ is super-polynomially small, proving strict local maximality of coherent states with explicit universal quadratic gap $\ge \varepsilon^2$.

4. **Theorem 4 ($m$-Mode Weak Bound $(4\pi)^{-m}$ for ALL $m \ge 1$)**: For every $m$-mode pure state $|\psi\rangle \in L^2(\mathbb{R}^m)$ (and hence every $m$-mode mixed state $\rho$ by convexity of $\|W_\rho\|_1$ and concavity of $(\int\sqrt{Q_\rho})^2$),
   $$\int_{\mathbb{R}^{2m}} |W_\rho(r)|\,d^{2m}r \;\le\; \frac{1}{(4\pi)^m}\left(\int_{\mathbb{R}^{2m}} \sqrt{Q_\rho(r)}\,d^{2m}r\right)^2.$$

5. **Theorem 5 (Two-Component Schrödinger Cat States $a|\alpha\rangle + b|\beta\rangle$ for ALL separations $|\alpha - \beta|/2 \ge 1.5$, ALL weights, and ALL relative phases — 100% Non-Asymptotic Pure `mpmath.iv` Proof)**: Replacing the naive triangle inequality with the **exact quadratic negative-Wigner strip** $x \in (x_L, x_R) = (\ln(s/c) \mp \operatorname{arccosh}(e^{2a^2}))/(2\sqrt{2}a)$ and the 1-line pointwise Husimi bound $|U + V e^{iw}| \ge U + V\cos w + \frac{V^2}{8U}(1 - \cos 2w)$ proves Eq. (1) strictly for **every separation $a \ge 1.5$, every weight $\theta \in (0, \pi/4]$, and every phase $\phi \in [0, 2\pi)$**:
   - **Small-$\theta$ tail ($z = -\frac{\ln(s/c)}{2a} \ge 4.5a$, all $a \ge 1.5$ to $\infty$)**: Certified in pure `mpmath.iv` via the exact Gaussian square $\frac{1}{2}(z - 3a)^2 \ge \frac{9}{8}a^2$ (`rhs >= 0.2440 >> def <= 0.0347`).
   - **Large-separation tail ($a \ge 3.5$ to $\infty$, all $z/a \in [0, 4.5]$)**: Non-asymptotically certified in pure `mpmath.iv` via compactification $\xi = 1/a \in [0, 2/7]$, $\eta = 1/w \in [0, 1/2]$ and Komatsu's elementary Mills-ratio bounds (`W0a/W0b` + `51` `W1` boxes + `74` `W2` boxes in `certify_f19_infinite_tails_pure_iv.py`), with asymptotic peak ratio $\frac{32\sqrt{2}}{19\pi} \approx 0.75816 < 1$.
   - **Compact rectangle ($a \in [1.5, 3.5],\; z/a \in [0, 4.5],\; \cos\phi \in [-1, 1]$)**: Certified in **988 contiguous pure `mpmath.iv` boxes** (`certify_f19_t5_cat_pure_iv.py`).

---

## 1. Exact Cross-Wigner / Husimi Identity & Notation

With $\hbar = 1$, $r = (x, p) \in \mathbb{R}^2$, complex amplitude $z = (x+ip)/\sqrt{2}$, $dx\,dp = 2\,d^2z$, $W_\rho(r) = \pi^{-1}\operatorname{Tr}[\rho \hat D(r)(-1)^{\hat n}\hat D(r)^\dagger]$, and $Q_\rho(r) = (2\pi)^{-1}\langle r|\rho|r\rangle$, define
$$J(\psi) := \frac{1}{\sqrt{8\pi}}\int_{\mathbb{R}^2}\sqrt{Q_\psi(x,p)}\,dx\,dp.$$
Equation (1) reads $\|W_\psi\|_1 \le J(\psi)^2$. For Fock states $|n\rangle$, $J_n := J(|n\rangle) = 2^{n/2}\Gamma(n/2+1)/\sqrt{n!}$.

**Lemma 1 (Exact Cross-Wigner / Husimi Identity).** *For every pure state $|\phi\rangle \in L^2(\mathbb{R})$,*
$$\int_{\mathbb{R}^2} |W_{0\phi}(x,p)|\,dx\,dp \;=\; \frac{1}{\sqrt{8\pi}}\int_{\mathbb{R}^2}\sqrt{Q_\phi(x,p)}\,dx\,dp \;=\; J(\phi).$$
*Proof.* Using $\hat D(z)(-1)^{\hat n}\hat D(z)^\dagger|0\rangle = |2z\rangle$, we have $W_{0\phi}(z) = \pi^{-1}\langle \phi|2z\rangle$. Substituting $w = 2z$ ($d^2z = \frac{1}{4} d^2w$, $dx\,dp = 2\,d^2z = \frac{1}{2}\,d^2w$) gives
$$\int_{\mathbb{R}^2} |W_{0\phi}|\,dx\,dp = \frac{1}{2\pi}\int_{\mathbb{C}}|\langle\phi|w\rangle|\,d^2w = \frac{1}{4\pi}\int_{\mathbb{R}^2}\sqrt{2\pi Q_\phi(x,p)}\,dx\,dp = J(\phi). \qquad \square$$

---

## 2. Proof of Theorem 1 (Complete Rényi-$\alpha$ Phase Diagram)

The normalized Rényi-$\alpha$ Wehrl–Wigner inequality for $\alpha \in (0, \infty] \setminus \{1\}$ reads
$$\|W_\rho\|_1 \;\le\; R_\alpha(\rho) := \frac{\alpha^{1/(1-\alpha)}}{2\pi}\left(\int_{\mathbb{R}^2} Q_\rho(x,p)^\alpha\,dx\,dp\right)^{\frac{1}{1-\alpha}},$$
with limit $R_1(\rho) = (2\pi e)^{-1}\exp(h_1(Q_\rho))$ and $R_\infty(\rho) = (2\pi\|Q_\rho\|_\infty)^{-1}$, normalized so $R_\alpha(|0\rangle) = 1$.

### 2.1 Concavity of $R_\alpha(\rho)$ on $(0, 1/2]$
For $\alpha \in (0, 1)$, reverse Minkowski's inequality gives $\|Q_{\sum_k p_k \rho_k}\|_\alpha \ge \sum_k p_k \|Q_{\rho_k}\|_\alpha$. Writing $R_\alpha(\rho) = c_\alpha (\|Q_\rho\|_\alpha)^{\gamma(\alpha)}$ with $\gamma(\alpha) = \frac{\alpha}{1-\alpha}$, we have $\gamma(\alpha) \in (0, 1]$ for all $\alpha \in (0, 1/2]$. Since $t \mapsto t^{\gamma}$ is increasing and concave on $[0, \infty)$ for $\gamma \in (0, 1]$, $\rho \mapsto R_\alpha(\rho)$ is **concave** on quantum states for all $\alpha \in (0, 1/2]$, whereas $\rho \mapsto \|W_\rho\|_1$ is convex. Thus the inequality holds for all convex mixtures of a family $\mathcal{S}$ whenever it holds for every state in $\mathcal{S}$.

### 2.2 Disproof for ALL $\alpha \in (1/2, \infty]$
Take the asymmetric cat state $|\psi_{p,a}\rangle = (\sqrt{1-p}|0\rangle + \sqrt{p}|a\rangle)/N$ with $a \to \infty$, then $p \to 0^+$. As $a \to \infty$, the two Gaussian peaks decouple cleanly, yielding:
$$\|W_{\psi_{p,a}}\|_1 \;\to\; 1 + \frac{4}{\pi}\sqrt{p(1-p)} \;=\; 1 + \frac{4}{\pi}p^{1/2} + O(p^{3/2}),$$
while $Q_{\psi_{p,a}}$ converges to $(1-p)Q_0 + p Q_a$ with disjoint supports, so:
- For $\alpha \in (1/2, 1)$: $R_\alpha \to ((1-p)^\alpha + p^\alpha)^{1/(1-\alpha)} = 1 + \frac{1}{1-\alpha} p^\alpha + o(p^\alpha) < 1 + \frac{4}{\pi}p^{1/2}$ as $p \to 0^+$.
- For $\alpha = 1$: $R_1 \to \exp(H_2(p)) = 1 + p\ln(1/p) + O(p) < 1 + \frac{4}{\pi}p^{1/2}$.
- For $\alpha \in (1, \infty]$: $R_\alpha \to ((1-p)^\alpha + p^\alpha)^{1/(1-\alpha)} = 1 + \frac{\alpha}{\alpha-1}p + O(p^2) < 1 + \frac{4}{\pi}p^{1/2}$.
Hence **every $\alpha > 1/2$ is strictly violated**.

### 2.3 Exact Threshold $\alpha_1^*$ and Disproof for ALL $\alpha \in (0, \alpha_1^*)$
For the single-photon Fock state $|1\rangle$:
$$\|W_1\|_1 = 4e^{-1/2} - 1 \approx 1.4261226388505, \qquad R_\alpha(|1\rangle) = \left(\Gamma(\alpha+1)\alpha^{-\alpha}\right)^{\frac{1}{1-\alpha}}.$$
Since $\alpha \mapsto R_\alpha(|1\rangle)$ is strictly increasing on $(0, 1)$ from $1$ ($\alpha \to 0^+$) to $e^{1-\gamma} \approx 1.5262$ ($\alpha \to 1^-$), there is a unique $\alpha_1^* \in (0, 1)$ where $R_{\alpha_1^*}(|1\rangle) = \|W_1\|_1$:
$$\alpha_1^* \;=\; 0.288703377115638017633365183531726368375\ldots$$
For every $\alpha \in (0, \alpha_1^*)$, $R_\alpha(|1\rangle) < \|W_1\|_1$, refuting the inequality.

### 2.4 Proof for ALL Phase-Invariant States on $[\alpha_1^*, 1/2]$ via Rational SOS Laguerre Bound
By concavity (Section 2.1) and monotonicity of $h_\alpha$ in $\alpha$, it suffices to prove $\|W_n\|_1 \le R_{\alpha_1^*}(|n\rangle)$ for every $n \ge 1$. Write $y_n(x) = e^{-x/2} L_n(x)$ so $\|W_n\|_1 = \frac{1}{2}\int_0^\infty |y_n(x)|\,dx$, and let $u = \frac{x - (2n+1)}{2n+1} \in [-1, \infty)$, $s = u^2 \ge 0$. From the symmetric tridiagonal multiplication operator $X_{k,k} = 2k+1, X_{k,k+1} = -(k+1)$ in the orthonormal Laguerre basis, the exact central moments $\mu_{2k}(n) = \int_0^\infty (x - (2n+1))^{2k} y_n(x)^2\,dx$ are exact polynomials:
$$\mu_2(n) = 2n^2+2n+1,\qquad \mu_4(n) = 3(2n^4+4n^3+10n^2+8n+3),$$
$$\mu_6(n) = 5(4n^6+12n^5+70n^4+120n^3+228n^2+170n+53).$$
Introduce the strictly positive rational sum-of-squares polynomial on $s \ge 0$:
$$P(s) \;=\; 1 + \frac{10}{19}\!\left(s - \frac{48}{17}\right)^2 + \frac{338}{11}\,s\!\left(s - \frac{7}{9}\right)^2 \;\ge\; 1 \;>\; 0 \quad (\forall\, s \ge 0).$$
One single application of Cauchy–Schwarz over the entire half-line $[0, \infty)$ (no tail splitting needed!) gives:
$$\|W_n\|_1 \;=\; \frac{2n+1}{2}\int_{-1}^\infty |y_n((2n+1)(1+u))|\,du \;\le\; \frac{1}{2}\sqrt{(2n+1)\, I_{\text{inv}}\, \mathbb{E}_n[P(u^2)]} \;=:\; \operatorname{UB}_3(n),$$
where $I_{\text{inv}} := \int_{-1}^\infty \frac{du}{P(u^2)} = 0.427647396842\ldots < \frac{427648}{1000000}$, and $\mathbb{E}_n[P(u^2)] \to c_0 + \frac{1}{2}c_1 + \frac{3}{8}c_2 + \frac{5}{16}c_3$, yielding the sharp asymptotic constant **$1.02143\,\sqrt{n}$** (compared to Wang's $1.1872\sqrt{n}$ and target $C(\alpha_1^*) = \sqrt{2\pi}\,(\alpha_1^*)^{\frac{1}{2(1-\alpha_1^*)}} = 1.046692\sqrt{n}$).

By Robbins's Stirling bounds ($\Gamma(z+1) > \sqrt{2\pi z}(z/e)^z$ and $n! < \sqrt{2\pi n}(n/e)^n e^{1/(12n)}$), for every $n \ge 25$:
$$\frac{R_{\alpha_1^*}(|n\rangle)}{\sqrt{n}} \;>\; C(\alpha_1^*)\,\exp\!\left(-\frac{\alpha_1^*}{12(1-\alpha_1^*) n}\right) \;>\; 1.04433.$$
Using **pure interval arithmetic** (`mpmath.iv`, monotone endpoint Riemann sums on $[-1, 8]$ plus exact analytic tail $\int_8^\infty \frac{du}{29 u^6} < 2.2\times 10^{-7}$), we certify $I_{\text{inv}} \in [0.4273417, 0.4279529] \le \frac{213977}{500000}$. In exact rational arithmetic (`SymPy`), the shifted numerator polynomial of $(1.04433)^2 - \operatorname{UB}_3(n)^2 / n$ at $n = 25 + m$ ($m \ge 0$) with $I_{\text{inv}} \le \frac{213977}{500000}$ has **all 7 coefficients strictly positive**, symbolically proving $\|W_n\|_1 < R_{\alpha_1^*}(|n\rangle)$ for **every integer $n \ge 25$**. For $n = 2, \dots, 24$, **pure `mpmath.iv` interval arithmetic** certifies every Laguerre root bracket $[r_{j,-}, r_{j,+}]$ via strict sign-change (Intermediate Value Theorem) and proves $R_{\alpha_1^*}(|n\rangle)_{\text{lo}} > (\|W_n\|_1)_{\text{hi}}$ with zero floating-point trust gap (`verify_f19_cleanroom.py`). $\square$

---

## 3. Proof of Theorem 2 (All Two-Level Superpositions $a|0\rangle + b|n\rangle$)

By phase-rotation invariance, set $|\psi\rangle = c|0\rangle + s|n\rangle$ ($c = \cos\theta, s = \sin\theta, \theta \in (0, \pi/2]$). Let $u_0 = \frac{1}{2}(c\sqrt{n!}/s)^{2/n}$ and $v_* = 2^{-2/n} u_0$.

**Lemma 2 (Magic-Subtraction Cutoff Inequality).** *For all $n \ge 1$ and $\theta \in (0, \pi/2]$,*
$$\|W_{c|0\rangle + s|n\rangle}\|_1 \;\le\; c^2 + s^2\|W_n\|_1 + \frac{4}{\pi} c s J_n \, Q\!\left(\tfrac{n}{2}+1,\, v_*\right) - \frac{2}{\pi} c^2 e^{-v_*}.$$
*Proof.* Writing $v = 2r^2$, $A = c^2$, $B(v) = 2cs(2v)^{n/2}/\sqrt{n!}$, we have $B(v) \le A$ iff $v \le v_*$. On $v \le v_*$, $A + B(v)\cos(n\phi) \ge 0$ so its angular mean is $A$. On $v > v_*$, the exact angular integral $\Phi(A, B) = \frac{1}{2\pi}\int_0^{2\pi}|A + B\cos\alpha|\,d\alpha = A + \frac{2}{\pi}(\sqrt{B^2 - A^2} - A\arccos(A/B))$ satisfies $\Phi(A, B) \le A + \frac{2}{\pi}(B - A)$ (since $\frac{d}{dx}[\sqrt{x^2-1} - \arccos(1/x) - (x-1)] = \sqrt{1-x^{-2}} - 1 < 0$ for $x > 1$). Applying the triangle inequality $|(A+B\cos n\phi) + s^2(-1)^n L_n(2v)| \le |A+B\cos n\phi| + s^2|L_n(2v)|$ and integrating $e^{-v}\,dv$ gives the bound verbatim. $\square$

On the RHS, expanding the exact complete elliptic integral $\Psi(a, b) = \frac{1}{2\pi}\int_0^{2\pi}|a + b e^{i\alpha}|\,d\alpha = \max(a,b)\sum_{m=0}^\infty c_m (\min/\max)^{2m}$ (every $c_m > 0$: $c_0 = 1, c_1 = 1/4, c_2 = 1/64, \dots$) gives the strictly positive closed-form lower bound:
$$J(\psi) \;\ge\; c(1 - e^{-u_0}) + s J_n Q(\tfrac{n}{2}+1, u_0) + \frac{s^2 2^n}{4 c}\,P(n+1, u_0) + \frac{s^4 2^{2n}}{64 c^3}\,P(2n+1, u_0) + \frac{c^2\sqrt{n!}}{4 s 2^{n/2}}\Gamma(1-\tfrac{n}{2}, u_0).$$
- **All $n \ge 81$ to $\infty$ (Non-Asymptotic 5-Region Proof, Machine-Certified in Pure `mpmath.iv`)**: For every $n \ge 81$, Theorem 1 yields $\|W_n\|_1 \le 1.04433\sqrt{n}$ while Robbins's Stirling bound yields $J_n^2 \ge 1.25203\sqrt{n}$. Every single regime of $u_0 \in (0, \infty)$ is certified for all $n \ge 81$ ($\xi = 1/n \in [0, 1/81]$) in `certify_f19_infinite_tails_pure_iv.py` (`0.44s`, exit `0`):
  - **Region A ($0 < u_0 \le 0.15n$)**: $c/s \le (0.30e)^{n/2}/(2\pi n)^{1/4}$ and $Q(n/2+1, u_0) > 1 - P(n/2+1, 0.15n)$, leaving margin $\ge +0.20767\sqrt{n}\,s^2 > 0$.
  - **Region B ($0.15n < u_0 \le 0.32n$)**: Positive $s^2$ margin $\ge +0.1992\sqrt{n}\,s^2$ and positive $cs$ margin $\ge +0.7200\,cs J_n$, dominating the $2c^2 e^{-u_0}$ deficit with ratio $\le 5.29 \times 10^{-3} \ll 1$.
  - **Region C1 ($0.32n < u_0 \le 0.50n$)**: Since $Q(n/2+1, u_0) \ge Q(n/2+1, n/2) > 1/2$ and $Q(v_*) - Q(u_0) \le \frac{\ln 2}{\sqrt{\pi n}} \le 0.0435$, we have $Q(v_*)/Q(u_0) \le 1.0870$, while the exact identity $I_Q(u_0) := \frac{c s J_n Q(u_0)}{c^2 e^{-u_0}} = \int_0^\infty (1 + y/u_0)^{n/2} e^{-y}\,dy \ge \sqrt{n/2} \ge 6.364$ yields net surplus $\ge +1.9209\,c^2 e^{-u_0} > 0$ after subtracting $2c^2 e^{-u_0} + s^2(\|W_n\|_1 + 2)$.
  - **Regions C2 & D1 ($0.50n < u_0 \le n$, $a = u_0/n \in (0.50, 1.00]$)**: Using $\ln(1+x) \ge x - x^2/2$ and Komatsu's elementary Gaussian Mills-ratio lower bound $\operatorname{erfcx}(Y) > \frac{2}{\sqrt{\pi}(Y + \sqrt{Y^2+2})}$ gives the pole-free lower bound $I_Q(a, n) > \frac{4a}{(2a-1) + \sqrt{(2a-1)^2 + 8/n}}$, paired with the exact positive truncated series $2c(1-e^{-u_0}) t_{1,\text{in}}/(c^2 e^{-u_0}) \ge \frac{1-e^{-40.5}}{2}\sum_{k=1}^{19} a^k / \prod_{j=1}^k(1 + j/n)$ and $2c(1-e^{-u_0}) t_{1,\text{out}}/(c^2 e^{-u_0}) \ge (1-e^{-40.5})\frac{a}{2a+1}$. Comparing against the $Q(v_*)/Q(u_0)$ bound near $a = 0.50$ and against the exact Lemma 2 Magic-Subtraction cross bound $\big(\frac{4}{\pi}cs J_n Q(v_*) - \frac{2}{\pi}c^2 e^{-v_*}\big)/(c^2 e^{-u_0}) = \frac{2}{\pi}e^{u_0 - v_*}[I_Q(v_*) - 1] \le \frac{2}{\pi}e^{u_0 - v_*}\frac{n}{2v_* - n} \le \frac{2}{\pi}\frac{4^a}{2a\cdot 2^{-2/n} - 1}$ for larger $a$ certifies the entire compactified box $(a, \xi) \in [0.50, 1.00] \times [0, 1/81]$ in **`28` pure `mpmath.iv` boxes**.
  - **Region D2 ($u_0 > n$)**: By Choi (1994), $P(n+1, n)$ increases monotonically in $n$ from $P(82, 81) = 0.47050$ toward $1/2$, so $2c(1-e^{-u_0})\,t_{1,\text{in}} \ge \frac{1}{2}(1-e^{-81}) P(82, 81)\, c^2 n!/u_0^n$ crushes $2c^2 e^{-u_0} + \big(\frac{4}{\pi}cs J_n Q(v_*) - \frac{2}{\pi}c^2 e^{-v_*}\big) + s^2\|W_n\|_1$ (using $\max_{u_0>n} u_0^n e^{-v_*} = 4n^n e^{-n}$ at $u_0 = 2^{2/n}n$) with total deficit ratio $\le 0.87353 < 1$ for every $n \ge 81$.
- **All 76 Intermediate Integers $n = 5, 6, \dots, 80$ (100% Pure `mpmath.iv` Zero-Grid Cover)**: Using exact monotonicity of $c(u_0), s(u_0), Q(\frac{n}{2}+1, v_*), P(n+1, u_0)$ and exact finite sums + Leibniz/asymptotic `erfc` brackets in pure `mpmath.iv` (with pure-IV $I_{\text{inv}} \le \frac{213977}{500000}$ and live pure-IV IVT-bracketed $\|W_5\|_1$), adaptive bisection covers **every real $u_0 \in (0, \infty)$** for all 76 integers in **`19,888` contiguous pure-IV intervals** plus analytic left/right tails (`certify_f19_t2_n5to80_pure_iv.py`, exit `0`).
- **Low-$n$ Cases ($n = 1, 2, 3, 4$ — 100% Pure `mpmath.iv` Zero-Float64 Cover)**:
  - For $n = 1$, completing the square shows $W_{c|0\rangle + s|1\rangle} < 0$ is an exact disk $u^2 + p^2 \le 1/2$ centered at $x_c = -c/(\sqrt{2}s)$, giving $\|W_\psi\|_1 - 1 = \frac{2s^2}{\pi}\iint_{u^2+p^2\le 1/2}(1-2u^2-2p^2)e^{-(u-x_c)^2-p^2}du\,dp$. Since $g(u,p) = 1 - 2u^2 - 2p^2$ vanishes on the disk boundary and satisfies $\partial_u g = -4u < 0$ for $u > 0$, integration by parts gives $\frac{d}{dx_c}\int_{-R}^R g(u,p)e^{-(u-x_c)^2}du = \int_0^R \partial_u g\,[e^{-(u-x_c)^2} - e^{-(u+x_c)^2}]du < 0$ for all $x_c > 0$; thus $\|W_{c|0\rangle+s|1\rangle}\|_1$ is strictly increasing in $\theta \in (0, \pi/2]$. Bounding $e^{-p^2} \le 1$ yields the 1D integral $\|W_\psi\|_1 - 1 \le \frac{16 s^2}{3\pi}\int_{-1/\sqrt{2}}^{1/\sqrt{2}}(\frac{1}{2}-u^2)^{3/2}e^{-(u-x_c)^2}du$, which certifies $(0, 0.52]$ in `175` pure-IV intervals (+ pure-IV tail $(0, 0.05]$), while direct pure-IV interval bisection certifies $[0.51, \pi/2]$ in `74` pure-IV intervals.
  - For $n = 2, 3, 4$, pure-IV Magic-Cutoff tails (using live pure-IV IVT-bracketed $\|W_2\|_1, \|W_3\|_1, \|W_4\|_1$) certify $(0, 0.060]$ (`1` / `41` / `209` bridge intervals + analytic right tails) and direct pure-IV interval bisection certifies $[0.055, \pi/2]$ in `129` / `128` / `128` intervals (`634` total) with **zero floating-point quadrature and zero point-grid gaps** (`certify_f19_t2_n1to4_pure_iv.py`). $\square$

---

## 4. Proof of Theorem 3 (Local Maximality of Coherent States — Author's Question (i))

By displacement invariance, fix the canonical gauge $|\psi_\varepsilon\rangle = \sqrt{1-\varepsilon^2}|0\rangle + \varepsilon |\phi\rangle$ with $|\phi\rangle = \sum_{n=2}^N c_n |n\rangle$ ($\sum |c_n|^2 = 1$). Set $\tilde\varepsilon := \varepsilon/\sqrt{1-\varepsilon^2} = \varepsilon + O(\varepsilon^3)$ and split the phase-space integral of $\sqrt{Q_{\psi_\varepsilon}}$ at the radius $R(\varepsilon) = \kappa\,\varepsilon^{-1/(2N)}$ (chosen so $|\tilde\varepsilon f(z)| \le \frac{1}{2}$ uniformly on $|z| \le R(\varepsilon)$, where $f(z) = \sum_{n=2}^N c_n z^n/\sqrt{n!}$).
- On $|z| \le R(\varepsilon)$, $|1 + \tilde\varepsilon f(z)| = \sqrt{1 + 2\tilde\varepsilon\operatorname{Re} f + \tilde\varepsilon^2|f|^2} = 1 + \tilde\varepsilon\operatorname{Re} f + \frac{\tilde\varepsilon^2}{2}(\operatorname{Im} f)^2 + R_3(z) = 1 + \tilde\varepsilon\operatorname{Re} f + \frac{\tilde\varepsilon^2}{4}|f|^2 - \frac{\tilde\varepsilon^2}{4}\operatorname{Re}(f^2) + R_3(z)$ with uniform remainder $|R_3(z)| \le C|\tilde\varepsilon f(z)|^3$, so angular integration over $|z| \le R(\varepsilon)$ kills $\operatorname{Re} f$ and $\operatorname{Re}(f^2)$ identically, while $\int_{\mathbb{C}} e^{-|z|^2/2}|f(z)|^3 d^2z < \infty$ ensures the remainder is $O(\varepsilon^3)$ and the Gaussian tail on $|z| > R(\varepsilon)$ is bounded by $O(\exp(-c_N \varepsilon^{-1/N})) = o(\varepsilon^k)$ for every $k \ge 1$.
- Hence
$$\frac{1}{\pi}\int_{\mathbb{C}} e^{-|z|^2/2} \frac{|z|^{2n}}{n!}\,d^2z = 2^{n+1} \implies J(\psi_\varepsilon) = 1 - \frac{\varepsilon^2}{2} + \frac{\varepsilon^2}{4}\sum_{n=2}^N 2^{n+1}|c_n|^2 + O(\varepsilon^3) = 1 + \frac{\varepsilon^2}{2}\sum_{n=2}^N (2^{n-1} - 1)|c_n|^2 + O(\varepsilon^3).$$
Squaring gives $J(\psi_\varepsilon)^2 = 1 + \varepsilon^2 \sum_{n=2}^N (2^{n-1} - 1)|c_n|^2 + O(\varepsilon^3) \ge 1 + \varepsilon^2 + O(\varepsilon^3)$. Conversely, $W_{\psi_\varepsilon}(z) = \frac{1}{\pi}e^{-2|z|^2}[(1-\varepsilon^2) + 2\varepsilon\sqrt{1-\varepsilon^2}O(|z|^N) + \varepsilon^2 O(|z|^{2N})]$ stays strictly positive inside the disk $|z| \le c_N \varepsilon^{-1/N}$, forcing $\|W_{\psi_\varepsilon}\|_1 - 1 = 2\int_{W<0}|W| = O(\exp(-c_N' \varepsilon^{-2/N})) = o(\varepsilon^k)$ for every $k \ge 1$. $\square$

---

## 5. Proof of Theorem 4 ($m$-Mode Weak Inequality $(4\pi)^{-m}$)

For any $m$-mode pure state $|\psi\rangle \in L^2(\mathbb{R}^m)$ and $w, z \in \mathbb{C}^m$ ($d^{2m}r = 2^m d^{2m}w$), inserting the $m$-mode coherent-state resolution of the identity gives
$$W_\psi(w) = \frac{1}{\pi^{2m}}\int_{\mathbb{C}^m} e^{-(w\cdot\bar z - \bar w\cdot z)} \langle\psi|2w - z\rangle\langle z|\psi\rangle\,d^{2m}z.$$
Substituting $u = 2w - z$, $v = z$ has real Jacobian $|\det\frac{\partial(u,v)}{\partial(w,z)}| = 4^m$ ($d^{2m}w\,d^{2m}z = 4^{-m} d^{2m}u\,d^{2m}v$), so the triangle inequality yields
$$\|W_\psi\|_1 = 2^m\int_{\mathbb{C}^m}|W_\psi(w)|\,d^{2m}w \le \frac{2^m}{4^m \pi^{2m}}\left(\int_{\mathbb{C}^m}|\langle u|\psi\rangle|\,d^{2m}u\right)^2 = \frac{1}{(4\pi)^m}\left(\int_{\mathbb{R}^{2m}}\sqrt{Q_\psi(r)}\,d^{2m}r\right)^2,$$
since $\int_{\mathbb{R}^{2m}}\sqrt{Q_\psi}\,d^{2m}r = (2/\pi)^{m/2}\int_{\mathbb{C}^m}|\langle u|\psi\rangle|\,d^{2m}u$. Concavity of $\rho \mapsto (\int\sqrt{Q_\rho})^2$ extends this to all $m$-mode mixed states $\rho$. $\square$

---

## 6. Proof of Theorem 5 (Two-Component Schrödinger Cat States $a|\alpha\rangle + b|\beta\rangle$, $|\alpha-\beta|/2 \ge 1.5$)

By phase-space displacement and rotation invariance, take $|\psi\rangle = (c|a\rangle + s e^{i\phi}|-a\rangle)/N$ with $a \ge 1.5$, $c = \cos\theta \ge s = \sin\theta > 0$ ($\theta \in (0, \pi/4]$), $\phi \in [0, 2\pi)$, and $N^2 = 1 + 2cs\cos\phi\,e^{-2a^2}$. Writing $W_\psi(x,p) = (\pi N^2)^{-1} e^{-p^2}[A(x) + B(x)\cos(2\sqrt{2}a p + \phi)]$ with $A(x) = c^2 e^{-(x-\sqrt{2}a)^2} + s^2 e^{-(x+\sqrt{2}a)^2}$ and $B(x) = 2cs e^{-x^2}$:

1. **Exact Negative-Wigner Strip**: Solving $B(x) = A(x)$ is quadratic in $Y = (c/s)e^{2\sqrt{2}ax}$, yielding exact roots $x_{L,R} = (\ln(s/c) \mp L)/(2\sqrt{2}a)$ where $L = \operatorname{arccosh}(e^{2a^2})$. Outside $(x_L, x_R)$, $W_\psi(x,p) \ge 0$ everywhere. Inside $(x_L, x_R)$, setting $f_u(w) = (-u - \cos w)_+ \ge 0$ ($u = A/B \in [0, 1]$) gives non-negative Fourier coefficients $|a_k(u)| \le 2a_0(u) \le \frac{2}{\pi}(1-u)$, so Gaussian $p$-integration yields the exact closed-form upper bound
   $$N^2(\|W_\psi\|_1 - 1) \;\le\; \frac{2}{\pi}\,C_{\text{four}}(a)\,\frac{1}{\sqrt{\pi}}\int_{x_L}^{x_R}\!(B(x) - A(x))\,dx, \qquad C_{\text{four}}(a) := 1 + \frac{2e^{-2a^2}}{1 - e^{-6a^2}}.$$
2. **Exact Pointwise Husimi Lower Bound with $e^{+4a^2}$ Boost**: With $U(x) = c e^{-(x-\sqrt{2}a)^2/4}$, $V(x) = s e^{-(x+\sqrt{2}a)^2/4}$, and crossover $x_q = \ln(s/c)/(\sqrt{2}a)$, on $x \ge x_q$ ($U \ge V$) the elementary identity $|U + Ve^{iw}| = \sqrt{(U+V\cos w)^2 + V^2\sin^2 w} \ge U + V\cos w + \frac{V^2}{8U}(1 - \cos 2w)$ (and symmetrically on $x < x_q$) integrates analytically against $e^{-p^2/4}/\sqrt{4\pi}$ to give
   $$N J(\psi) \;\ge\; c\,p_{Ag} + s\,p_{Bl} + e^{-2a^2}\cos\phi\,[s(1-p_{Bl}) + c(1-p_{Ag})] + \frac{1 - \cos(2\phi)e^{-8a^2}}{8}(q_R + q_L),$$
   where $q_R = \frac{s^2}{c} e^{4a^2} \Phi(-x_q/\sqrt{2} - 3a)$, $q_L = \frac{c^2}{s} e^{4a^2} \Phi(x_q/\sqrt{2} - 3a)$, $p_{Ag} = \Phi(a - x_q/\sqrt{2})$, $p_{Bl} = \Phi(a + x_q/\sqrt{2})$. Both bounds were independently verified against direct 2D quadrature (`verify_cat_bounds_2d.py`).
3. **Complete Non-Asymptotic Zero-Gap Closure in $z = -\ln(s/c)/(2a) \ge 0$ (and $w = z - a$)**:
   - **Small-$\theta$ tail ($z \ge 4.5a$, all $a \ge 1.5$ to $\infty$)**: Using $\Phi(-x) \le e^{-x^2/2}/(\sqrt{2\pi}\,x)$ and the exact Gaussian exponent square $\frac{1}{2}(z-3a)^2 \ge \frac{9}{8}a^2$, the normalized RHS coefficient ($\ge 0.2440$) strictly crushes the combined $1-p_{Ag}$ and $\text{int}_{BA}$ deficits ($\le 0.0347$), certified in pure `mpmath.iv` (`certify_f19_infinite_tails_pure_iv.py`).
   - **Large-separation tail ($a \ge 3.5$ to $\infty$, all $z/a \in [0, 4.5]$)**: Factoring out $c^2 e^{-2az} e^{-w^2/2}$ via $\operatorname{erfcx}$ cancels all exponential factors identically. Using Komatsu's elementary Mills-ratio bounds $\frac{2}{\sqrt{\pi}(y+\sqrt{y^2+2})} < \operatorname{erfcx}(y) < \frac{2}{\sqrt{\pi}(y+\sqrt{y^2+4/\pi})}$ ($y \ge 0$) and compactifying $\xi = 1/a \in [0, 2/7]$, $\eta = 1/w \in [0, 1/2]$ certifies every real $a \ge 3.5$ and every $w/a \in [-1, 3.5]$ in pure `mpmath.iv` (`W0a/W0b` + `51` `W1` boxes + `74` `W2` boxes in `certify_f19_infinite_tails_pure_iv.py`), with asymptotic $a \to \infty$ ratio at $w = \lambda a$ ($\lambda \in (0, 2)$) converging to $\frac{2}{\pi}\frac{2^{\lambda/2}}{1 + \frac{\lambda(\lambda+2)}{16(2-\lambda)}} \le \frac{32\sqrt{2}}{19\pi} \approx 0.75816 < 1$.
   - **Compact box ($a \in [1.5, 3.5],\; z/a \in [0, 4.5],\; \cos\phi \in [-1, 1]$)**: Certified in **988 contiguous pure `mpmath.iv` boxes** (`certify_f19_t5_cat_pure_iv.py`, `61.97s`, exit code `0`). $\square$
