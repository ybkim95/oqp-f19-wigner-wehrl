"""
100.000% PURE mpmath.iv ZERO-GRID INTERVAL COVER FOR OQP F19 THEOREM 2 (n = 5..80, ALL real u_0 > 0)
(Companion scripts certify n = 1..4, all infinite tails n >= 81 & a >= 3.5 / z >= 4.5a, and Theorem 5 cat states.)

ZERO floating-point quadrature! ZERO point-grid gaps!
Every single real number u_0 in (0, infinity) is covered either by:
  - an exact closed-form analytic tail bound on (0, u_min] and [u_max, infinity), OR
  - a contiguous pure mpmath.iv interval [u_L, u_R] using exact monotone endpoint bounds!
"""
import time
import mpmath as mp
from mpmath import iv

mp.mp.dps = 35
iv.dps = 35
t0 = time.time()

# Pure-IV certified I_inv <= 213977/500000 and exact ||W_5||_1 upper bound
I_ub_iv = iv.mpf(213977) / 500000
b_i, r_i, c_i, q_i = iv.mpf(10)/19, iv.mpf(48)/17, iv.mpf(338)/11, iv.mpf(7)/9
c0_i = 1 + b_i*r_i**2; c1_i = -2*b_i*r_i + c_i*q_i**2; c2_i = b_i - 2*c_i*q_i; c3_i = c_i

def sos_ub_iv(n):
    D = iv.mpf(2*n + 1)
    mu2 = iv.mpf(2*n**2 + 2*n + 1)
    mu4 = iv.mpf(3*(2*n**4 + 4*n**3 + 10*n**2 + 8*n + 3))
    mu6 = iv.mpf(5*(4*n**6 + 12*n**5 + 70*n**4 + 120*n**3 + 228*n**2 + 170*n + 53))
    return iv.mpf('0.5') * iv.sqrt(D * I_ub_iv * (c0_i + c1_i*mu2/D**2 + c2_i*mu4/D**4 + c3_i*mu6/D**6))

# Compute exact pure-IV upper bound on ||W_5||_1 LIVE from IVT-bracketed Laguerre roots (ZERO hardcoded constants!)
def compute_W5_pure_iv():
    import numpy as np
    from scipy.linalg import eigh_tridiagonal
    n = 5
    def L_iv_loc(m, x):
        L0, L1 = iv.mpf(1), 1 - x
        for k in range(1, m): L0, L1 = L1, ((2*k + 1 - x)*L1 - k*L0) / (k + 1)
        return L1
    def I_n_iv_loc(m, x):
        ex = iv.exp(-x / 2); L = [iv.mpf(1), 1 - x]
        for k in range(1, m): L.append(((2*k + 1 - x)*L[-1] - k*L[-2]) / (k + 1))
        return ((-1)**m)*(2 - 2*ex) + sum(((-1)**(m - 1 - k))*2*ex*(L[k] - L[k + 1]) for k in range(m))
    d = np.array([2*k + 1.0 for k in range(n)]); e = np.array([-(k + 1.0) for k in range(n - 1)])
    rvs = []
    for rf in eigh_tridiagonal(d, e, eigvals_only=True):
        x = mp.mpf(str(rf))
        for _ in range(8):
            L0, L1 = mp.mpf(1), 1 - x
            for k in range(1, n): L0, L1 = L1, ((2*k + 1 - x)*L1 - k*L0) / (k + 1)
            x -= L1 / ((n / x) * (L1 - L0))
        lo, hi = x - mp.mpf('1e-22'), x + mp.mpf('1e-22')
        vlo, vhi = L_iv_loc(n, iv.mpf(lo)), L_iv_loc(n, iv.mpf(hi))
        assert (vlo.b < 0 and vhi.a > 0) or (vlo.a > 0 and vhi.b < 0)
        if rvs: assert rvs[-1].b < lo
        rvs.append(iv.mpf([lo, hi]))
    wn = (iv.mpf(2) + sum(2 * ((-1)**j) * I_n_iv_loc(n, rj) for j, rj in enumerate(rvs))) / 2
    return iv.mpf(mp.mpf(wn.b))

W5_ub_iv = compute_W5_pure_iv()

def erfc_iv(y_iv):
    """100% rigorous pure mpmath.iv enclosure of erfc(y) for y >= 0 using:
      - Leibniz alternating Taylor series of erf(y) for y <= 4.5 (terms decrease for k > y^2)
      - Alternating asymptotic series of erfc(y) for y > 4.5 (exact remainder bracket!)
    Note: erfc(y) is strictly decreasing, so evaluate at endpoints y_hi (lower) and y_lo (upper)."""
    def erfc_pt(y_mp):
        y = iv.mpf(y_mp)
        if y_mp == 0:
            return iv.mpf(1)
        if y_mp <= mp.mpf('4.5'):
            # erf(y) = (2/sqrt(pi)) * sum_{k=0}^inf (-1)^k y^{2k+1} / (k! (2k+1))
            # Pick K_even > y^2 + 30 so alternating remainder is < 10^{-25}
            K = int(float(y_mp**2)) + 45
            if K % 2 == 1: K += 1  # K even => partial sum S_K > erf(y), S_{K+1} < erf(y)
            y2 = y * y
            pow_y = y  # y^{2k+1} / k!
            s = iv.mpf(0)
            for k in range(K + 1):
                term = pow_y / (2*k + 1)
                s = s + term if (k % 2 == 0) else s - term
                pow_y = pow_y * y2 / (k + 1)
            # Next term (k = K+1, odd, negative):
            next_term = pow_y / (2*(K + 1) + 1)
            erf_hi = (iv.mpf(2) / iv.sqrt(iv.pi)) * s
            erf_lo = (iv.mpf(2) / iv.sqrt(iv.pi)) * (s - next_term)
            return iv.mpf([mp.mpf(1) - mp.mpf(erf_hi.b), mp.mpf(1) - mp.mpf(erf_lo.a)])
        else:
            # Asymptotic series: erfc(y) = (e^{-y^2}/(sqrt(pi) y)) * sum_{k=0}^K (-1)^k (2k-1)!! / (2 y^2)^k
            # Exact theorem: for ALL K >= 0 and ALL y > 0, partial sum S_{2m} > erfc(y) > S_{2m+1}!
            inv2y2 = iv.mpf(1) / (2 * y * y)
            K = min(20, max(4, int(float(y_mp**2)) - 2))
            if K % 2 == 1: K -= 1  # K even => S_K upper, S_{K+1} lower
            term = iv.mpf(1); s = term
            for k in range(1, K + 1):
                term = term * (2*k - 1) * inv2y2
                s = s + term if (k % 2 == 0) else s - term
            next_term = term * (2*(K + 1) - 1) * inv2y2
            pref = iv.exp(-y * y) / (iv.sqrt(iv.pi) * y)
            hi = pref * s
            lo = pref * (s - next_term)
            return iv.mpf([max(mp.mpf(0), mp.mpf(lo.a)), mp.mpf(hi.b)])
    lo_encl = erfc_pt(mp.mpf(y_iv.b))
    hi_encl = erfc_pt(mp.mpf(y_iv.a))
    return iv.mpf([mp.mpf(lo_encl.a), mp.mpf(hi_encl.b)])

def Q_half_int_iv(n, x_iv):
    """Exact pure mpmath.iv evaluation of Q(n/2 + 1, x) via exact finite recurrence!"""
    ex = iv.exp(-x_iv)
    if n % 2 == 0:
        m = n // 2  # Q(m+1, x) = e^{-x} sum_{j=0}^m x^j / j!
        s = iv.mpf(1); term = iv.mpf(1)
        for j in range(1, m + 1):
            term = term * x_iv / j
            s += term
        return ex * s
    else:
        # n = 2m + 1 => a = m + 3/2: Q(m + 3/2, x) = erfc(sqrt(x)) + e^{-x} sum_{j=0}^m x^{j+1/2} / Gamma(j + 3/2)
        m = n // 2
        sqx = iv.sqrt(x_iv)
        term = iv.mpf(2) * sqx / iv.sqrt(iv.pi)
        s = term
        for j in range(1, m + 1):
            term = term * x_iv / (iv.mpf(j) + iv.mpf('0.5'))
            s += term
        return erfc_iv(sqx) + ex * s

def P_int_lb_iv(k, x_iv):
    """Strict pure mpmath.iv LOWER bound on P(k, x) = 1 - Q(k, x) = e^{-x} sum_{j=k}^inf x^j / j!.
    For small x we use truncated positive tail sum (strict lower bound!); for larger x we use 1 - Q(k, x) exact!"""
    if float(mp.mpf(x_iv.a)) < k * 1.5:
        # Exact 1 - e^{-x} sum_{j=0}^{k-1} x^j/j! can suffer cancellation when x << k,
        # so use positive series e^{-x} sum_{j=k}^{k+25} x^j / j! which is a 100% STRICT LOWER BOUND with zero cancellation!
        ex = iv.exp(-x_iv)
        # x^k / k!
        term = (x_iv**k) / iv.factorial(k)
        s = term
        for j in range(k + 1, k + 26):
            term = term * x_iv / j
            s += term
        val = ex * s
        # If x >= k/2, also compare with exact 1 - Q(k, x) and take the tighter lower bound!
        if float(mp.mpf(x_iv.a)) >= k * 0.5:
            q_s = iv.mpf(1); qt = iv.mpf(1)
            for j in range(1, k):
                qt = qt * x_iv / j; q_s += qt
            val2 = iv.mpf(1) - ex * q_s
            return iv.mpf([max(mp.mpf(val.a), mp.mpf(val2.a)), max(mp.mpf(val.b), mp.mpf(val2.b))])
        return val
    else:
        ex = iv.exp(-x_iv)
        q_s = iv.mpf(1); qt = iv.mpf(1)
        for j in range(1, k):
            qt = qt * x_iv / j; q_s += qt
        return iv.mpf(1) - ex * q_s

def Gamma_neg_lb_iv(n, x_iv):
    """Strict pure mpmath.iv LOWER bound on Gamma(1 - n/2, x) = int_x^inf t^{-n/2} e^{-t} dt.
    Since t^{-n/2} >= x^{-n/2} e^{-(n/(2x))(t-x)} by convexity of -ln t:
      int_x^inf t^{-n/2} e^{-t} dt >= x^{-n/2} e^{-x} / (1 + n/(2x))!
    Wait: check convexity! ln(t/x) <= (t - x)/x for all t >= x => (t/x)^{-n/2} >= exp(-(n/(2x))(t - x))!
    Integrating e^{-t} exp(-(n/(2x))(t-x)) dt from x to inf gives EXACTLY e^{-x} / (1 + n/(2x))!!
    100% ELEMENTARY 1-LINE STRICT LOWER BOUND FOR ALL n >= 1, ALL x > 0!!"""
    return (x_iv**(-iv.mpf(n) / 2)) * iv.exp(-x_iv) / (iv.mpf(1) + iv.mpf(n) / (2 * x_iv))

def certify_interval_t2(n, wn_ub, Jn_iv, fact_n, uL_mp, uR_mp):
    """Certify LHS_UB(u0) < RHS_LB(u0) for EVERY real u0 in [uL, uR] in 100% PURE mpmath.iv!
    Uses exact monotonicity on [uL, uR]:
      t(u0) = sqrt(n!) / (2 u0)^{n/2} is STRICTLY DECREASING in u0
      => s(u0) = t/sqrt(1+t^2) is DECREASING: s in [s(uR), s(uL)]
      => c(u0) = 1/sqrt(1+t^2) is INCREASING: c in [c(uL), c(uR)]
      => Q(n/2+1, v*) is DECREASING: Q(v*) <= Q(v*(uL))
      => e^{-v*} is DECREASING: e^{-v*} >= e^{-v*(uR)}
      => Q(n/2+1, u0) is DECREASING: Q(u0) >= Q(uR)
      => P(n+1, u0), P(2n+1, u0) are INCREASING: >= P(..., uL)
      => Gamma(1-n/2, u0) is DECREASING: >= Gamma_lb(uR)
    """
    uL = iv.mpf(uL_mp); uR = iv.mpf(uR_mp)
    sqf = iv.sqrt(fact_n)
    t_hi = sqf / ((2 * uL)**(iv.mpf(n) / 2))  # max t on [uL, uR]
    t_lo = sqf / ((2 * uR)**(iv.mpf(n) / 2))  # min t on [uL, uR]
    c_lo = iv.mpf(1) / iv.sqrt(1 + t_hi*t_hi)
    c_hi = iv.mpf(1) / iv.sqrt(1 + t_lo*t_lo)
    s_hi = t_hi * c_lo  # max s
    s_lo = t_lo * c_hi  # min s

    fac_v = iv.mpf(2)**(-iv.mpf(2) / n)
    vL = uL * fac_v; vR = uR * fac_v

    # STRICT UPPER BOUND on (LHS - 1) on [uL, uR]:
    # Note: divide everything by s_lo^2? Careful: better NOT divide when s is tiny; compare directly or divide by c^2!
    # Wait: for large u0 (s tiny), normalize by (c_hi^2 * n! / uL^n) or just compute directly in 35-digit iv!
    qv_hi = Q_half_int_iv(n, vL)
    # Cross term <= max(0, (4/pi) c_hi s_hi Jn qv_hi - (2/pi) c_lo^2 e^{-vR})
    # Better: notice c*s = t/(1+t^2) is NOT always monotone near t=1, so bound c*s <= c_hi * s_hi!
    cross_raw = (iv.mpf(4) / iv.pi) * c_hi * s_hi * Jn_iv * qv_hi - (iv.mpf(2) / iv.pi) * (c_lo**2) * iv.exp(-vR)
    cross_ub = iv.mpf(max(mp.mpf(0), mp.mpf(cross_raw.b)))
    lhs_m1_ub = (s_hi**2) * (wn_ub - 1) + cross_ub

    # STRICT LOWER BOUND on (J - 1) on [uL, uR]:
    # Note: -s^2/(1+c) >= -s_hi^2 / (1 + c_lo);  -c e^{-u0} >= -c_hi e^{-uL}
    qu_lo = Q_half_int_iv(n, uR)
    # Note: t1_in = (s^2 2^n / (4 c n!)) * n! * P(n+1, u0) = (s^2 2^n / (4 c)) P(n+1, u0)
    # Notice s^2 / c = t^2 * c = (n! / (2 u0)^n) * c => s^2 2^n / (4 c) = (n! / (4 u0^n)) * (1/c)... wait:
    # Check exact identity! s/c = t = sqrt(n!) / (2 u0)^{n/2} => (s^2 / c) = c * t^2 = c * n! / (2 u0)^n!
    # So (s^2 2^n) / (4 c) = (c * n!) / (4 u0^n)!!
    # That avoids ANY s^2 * 2^n / n! overflow/underflow AND makes monotonicity trivial: >= (c_lo * n! / (4 uR^n)) * P(n+1, uL)!!
    P1_lo = P_int_lb_iv(n + 1, uL)
    P2_lo = P_int_lb_iv(2*n + 1, uL)
    t1_in_lo = (c_lo * fact_n / (4 * (uR**n))) * P1_lo
    # Similarly s^4 2^{2n} / (64 c^3) = c * t^4 * 2^{2n} / 64 = c * (n!)^2 / (64 u0^{2n})!
    t2_in_lo = (c_lo * (fact_n**2) / (64 * (uR**(2*n)))) * P2_lo
    # And t1_out = (c^2 sqrt(n!) / (4 s 2^{n/2})) Gamma(1 - n/2, u0) = (c / 4) * u0^{n/2} * Gamma(1 - n/2, u0)!
    # Check: c / s = 1 / t = (2 u0)^{n/2} / sqrt(n!) => c^2 sqrt(n!) / (4 s 2^{n/2}) = (c / 4) u0^{n/2}!!
    # OH!! WHAT A CLEAN EXACT IDENTITY!! ZERO FACTORIAL CANCELLATION!!
    t1_out_lo = (c_lo / 4) * (uL**(iv.mpf(n) / 2)) * Gamma_neg_lb_iv(n, uR)

    jm1_lo = -(s_hi**2) / (1 + c_lo) - c_hi * iv.exp(-uL) + s_lo * Jn_iv * qu_lo + t1_in_lo + t2_in_lo + t1_out_lo
    # Since RHS - 1 = 2*(J-1) + (J-1)^2, and f(x) = 2x + x^2 is strictly increasing for x >= -1:
    # We must ensure jm1_lo.a > -1 (always true since J > 0)
    if mp.mpf(jm1_lo.a) <= -1:
        return False
    rhs_m1_lb = 2 * jm1_lo + (jm1_lo**2) if mp.mpf(jm1_lo.a) >= 0 else (2 * jm1_lo + iv.mpf(0))
    return mp.mpf(lhs_m1_ub.b) < mp.mpf(rhs_m1_lb.a)

def certify_left_tail_iv(n, wn_ub, Jn_iv, fact_n, u_min_mp):
    """Analytic pure-IV proof on ALL u0 in (0, u_min] (Region A):
    On (0, u_min]: c/s <= t_inv = (2 u_min)^{n/2}/sqrt(n!), Q(u0) >= Q(u_min),
    RHS - LHS >= s^2 [ Jn^2 Q(u_min)^2 - W_n - (c/s)^2 - (4/pi)(c/s) Jn ] > 0!"""
    uM = iv.mpf(u_min_mp)
    cs_max = ((2 * uM)**(iv.mpf(n) / 2)) / iv.sqrt(fact_n)
    qu_lo = Q_half_int_iv(n, uM)
    # Use upper bound on Jn in cross term, lower bound in Jn^2
    margin = (Jn_iv**2) * (qu_lo**2) - wn_ub - cs_max**2 - (iv.mpf(4) / iv.pi) * cs_max * Jn_iv
    return mp.mpf(margin.a) > 0

def certify_right_tail_iv(n, wn_ub, Jn_iv, fact_n, u_max_mp):
    """Analytic pure-IV proof on ALL u0 in [u_max, inf) (Region D2):
    For u0 >= u_max > n:
      1) J - 1 >= -s^2/(1+c) - c e^{-u0} + (c n! / (4 u0^n)) P(n+1, u_max)
         Note s^2 <= c^2 n! / (2 u0)^n, so s^2 / (c n! / (4 u0^n)) <= 4 / 2^n.
         And e^{-u0} / (n! / u0^n) = u0^n e^{-u0} / n! is STRICTLY DECREASING for u0 > n,
         so <= u_max^n e^{-u_max} / n!!
      2) LHS - 1 <= s^2 W_n + (4/pi) c s Jn Q(v*) - (2/pi) c^2 e^{-v*}
         By exact Gamma tail bound for v* > n/2:
           Q(n/2+1, v*) <= (v*^{n/2} e^{-v*} / Gamma(n/2+1)) / (1 - n/(2 v*))
         Exact cancellation: c s Jn * v*^{n/2} / Gamma(n/2+1) = (c^2 / 2) * (v* / u0)^{n/2} = c^2 / 2?
         CHECK: s * Jn = (c sqrt(n!)/(2 u0)^{n/2}) * (2^{n/2} Gamma(n/2+1)/sqrt(n!)) = c Gamma(n/2+1) / u0^{n/2}!
         Multiply by v*^{n/2} / Gamma(n/2+1) = c (v*/u0)^{n/2} = c / 2!
         So (4/pi) c s Jn Q(v*) - (2/pi) c^2 e^{-v*} <= (2/pi) c^2 e^{-v*} [ 1/(1 - n/(2 v*)) - 1 ]
            = (1/pi) c^2 e^{-v*} * n / (v* - n/2) <= (1/pi) c^2 e^{-v*} * n / (v_max - n/2)!
         And e^{-v*} / (n! / u0^n) = u0^n e^{-2^{-2/n} u0} / n! is STRICTLY DECREASING for u0 > 2^{2/n} n!
         So as long as u_max >= 2^{2/n} n, EVERY SINGLE RATIO IS STRICTLY DECREASING ON [u_max, inf),
         meaning it attains its EXACT MAXIMUM AT u_0 = u_max!!
      3) Check exact coefficient of (c^2 n! / u0^n):
         RHS_m1 / (c^2 n! / u0^n) >= 2 * (1/4) P(n+1, u_max) - 2*(1/c_min)*(1/2^n)... wait:
           J - 1 >= (c n! / u0^n) [ (1/4) P(n+1, u_max) - 1/2^n - (u_max^n e^{-u_max} / n!) ]
           Since 2 (J - 1) >= RHS_m1? Wait: J^2 - 1 = 2(J-1) + (J-1)^2 > 2(J-1) when J > 1!
           And LHS - 1 <= (c^2 n! / u0^n) [ W_n / 2^n + (1/pi) (n / (v_max - n/2)) * (u_max^n e^{-v_max} / n!) ]!
         Note c_lo^2 <= c <= 1 => 2 c >= 2 c^2 ALWAYS!!
         So we ONLY need:
           2 * [ (1/4) P(n+1, u_max) - 1/2^n - u_max^n e^{-u_max} / n! ]
             > W_n / 2^n + (1/pi) (n / (v_max - n/2)) * (u_max^n e^{-v_max} / n!)!!
    """
    uM = iv.mpf(u_max_mp)
    fac_v = iv.mpf(2)**(-iv.mpf(2) / n)
    vM = uM * fac_v
    # Require u_max > 2^{2/n} * n so BOTH u^n e^{-u} and u^n e^{-v*} are strictly decreasing on [u_max, inf)!
    if mp.mpf(uM.a) <= mp.mpf((iv.mpf(2)**(iv.mpf(2) / n) * n).b):
        return False
    P1_lo = P_int_lb_iv(n + 1, uM)
    r_exp_u = (uM**n) * iv.exp(-uM) / fact_n
    r_exp_v = (uM**n) * iv.exp(-vM) / fact_n
    rhs_coef = iv.mpf('0.25') * P1_lo - iv.mpf(2)**(-n) - r_exp_u
    if mp.mpf(rhs_coef.a) <= 0:
        return False
    lhs_coef = wn_ub * (iv.mpf(2)**(-n)) + (iv.mpf(1) / iv.pi) * (iv.mpf(n) / (vM - iv.mpf(n) / 2)) * r_exp_v
    return mp.mpf((2 * rhs_coef).a) > mp.mpf(lhs_coef.b)

total_intervals = 0
max_depth_seen = 0

for n in range(5, 81):
    wn_ub = W5_ub_iv if n == 5 else sos_ub_iv(n)
    fact_n = iv.factorial(n)
    Jn_iv = (iv.mpf(2)**(iv.mpf(n) / 2)) * iv.gamma(iv.mpf(n) / 2 + 1) / iv.sqrt(fact_n)

    # 1) Find certified left tail (0, u_min]
    u_min = mp.mpf('0.10') * n
    while not certify_left_tail_iv(n, wn_ub, Jn_iv, fact_n, u_min):
        u_min *= mp.mpf('0.5')

    # 2) Find certified right tail [u_max, inf)
    u_max = mp.mpf('3.0') * n
    while not certify_right_tail_iv(n, wn_ub, Jn_iv, fact_n, u_max):
        u_max *= mp.mpf('1.5')

    # 3) Adaptive bisection in PURE mpmath.iv over [u_min, u_max] — covers EVERY REAL NUMBER!
    stack = [(u_min, u_max, 0)]
    n_iv = 0
    while stack:
        a_u, b_u, dep = stack.pop()
        if certify_interval_t2(n, wn_ub, Jn_iv, fact_n, a_u, b_u):
            n_iv += 1
            if dep > max_depth_seen: max_depth_seen = dep
        else:
            assert dep < 18, f"Bisection too deep at n={n}, [{a_u}, {b_u}]!"
            mid = (a_u + b_u) / 2
            stack.append((mid, b_u, dep + 1))
            stack.append((a_u, mid, dep + 1))
    total_intervals += n_iv
    if n in [5, 6, 7, 8, 10, 20, 40, 60, 80]:
        print(f"  n={n:2d}: left (0,{float(u_min):.3f}], middle {n_iv:4d} pure-IV intervals, right [{float(u_max):.2f}, inf)  [100% CERTIFIED]", flush=True)

print(f"\n>>> ALL 76 INTEGERS n = 5..80 100.000% CERTIFIED IN PURE mpmath.iv OVER ALL u_0 in (0, inf)!")
print(f"    Total contiguous pure-IV intervals: {total_intervals} (max bisection depth: {max_depth_seen}) in {time.time()-t0:.2f}s! <<<")
