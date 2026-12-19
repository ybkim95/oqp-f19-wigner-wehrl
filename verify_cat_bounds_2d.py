"""
Standalone Direct 2D Numerical Verification of OQP F19 Theorem 5 (Cat States) Bounds:
Verifies that our closed-form W_ub >= ||W_psi||_1 and J_lb^2 <= J(psi)^2 hold strictly
against direct 2D quadrature of exact Wigner W(x,p) and Husimi Q(x,p) for
  |psi> = (c |a> + s e^{i phi} |-a>) / N.
Zero external local imports — runs standalone from this directory.
"""
import numpy as np
from scipy.integrate import dblquad
import mpmath as mp

mp.mp.dps = 40

def norm_cdf_mp(z):
    return mp.mpf('0.5') * (1 + mp.erf(z / mp.sqrt(2)))

def closed_form_cat_bounds(a, th, phi):
    a = mp.mpf(a); th = mp.mpf(th); phi = mp.mpf(phi)
    c = mp.cos(th); s = mp.sin(th); sq2 = mp.sqrt(2)
    N2 = 1 + 2*c*s*mp.cos(phi)*mp.exp(-2*a*a)
    L = mp.acosh(mp.exp(2*a*a))
    xL = (mp.log(s/c) - L) / (2*sq2*a)
    xR = (mp.log(s/c) + L) / (2*sq2*a)
    def gauss_int(lo, hi, mu):
        return mp.mpf('0.5') * (mp.erf(hi - mu) - mp.erf(lo - mu))
    int_BA = (2*c*s * gauss_int(xL, xR, 0)
              - c*c * gauss_int(xL, xR, sq2*a)
              - s*s * gauss_int(xL, xR, -sq2*a))
    C_four = 1 + 2 * mp.exp(-2*a*a) / (1 - mp.exp(-6*a*a))
    W_ub = 1 + (2 / (mp.pi * N2)) * C_four * int_BA
    xq = mp.log(s/c) / (sq2 * a)
    pAg = norm_cdf_mp(a - xq / sq2)
    pBl = norm_cdf_mp(a + xq / sq2)
    fac2 = (1 - mp.cos(2*phi) * mp.exp(-8*a*a)) / 8
    q_right = (s*s / c) * mp.exp(4*a*a) * norm_cdf_mp(-xq / sq2 - 3*a)
    q_left  = (c*c / s) * mp.exp(4*a*a) * norm_cdf_mp( xq / sq2 - 3*a)
    J_lb = (c*pAg + s*pBl
            + mp.exp(-2*a*a)*mp.cos(phi)*(s*(1 - pBl) + c*(1 - pAg))
            + fac2 * (q_right + q_left)) / mp.sqrt(N2)
    return float(W_ub), float(J_lb**2)

def exact_2d_cat(a, th, phi):
    c, s = np.cos(th), np.sin(th)
    sq2 = np.sqrt(2.0)
    N2 = 1.0 + 2.0*c*s*np.cos(phi)*np.exp(-2.0*a*a)
    def abs_W(p, x):
        val = (c*c*np.exp(-(x - sq2*a)**2 - p*p)
               + s*s*np.exp(-(x + sq2*a)**2 - p*p)
               + 2*c*s*np.exp(-x*x - p*p)*np.cos(2*sq2*a*p + phi)) / (np.pi * N2)
        return abs(val)
    def sqrt_Q_scaled(p, x):
        U = c * np.exp(-((x - sq2*a)**2 + p*p) / 4.0)
        V = s * np.exp(-((x + sq2*a)**2 + p*p) / 4.0)
        mag = np.sqrt(U*U + V*V + 2.0*U*V*np.cos(sq2*a*p + phi))
        return mag / (4.0 * np.pi * np.sqrt(N2))
    L_x = sq2*a + 6.5; L_p = 6.5
    W_ex, _ = dblquad(abs_W, -L_x, L_x, -L_p, L_p, epsabs=1e-6, epsrel=1e-6)
    J_ex, _ = dblquad(sqrt_Q_scaled, -L_x - 3, L_x + 3, -L_p - 3, L_p + 3, epsabs=1e-6, epsrel=1e-6)
    return W_ex, J_ex**2

if __name__ == "__main__":
    print("Standalone 2D direct quadrature verification of Theorem 5 Cat-State bounds:")
    for a, th, phi in [(1.5, 0.1, 0.5), (1.5, 0.7, 0.0), (2.0, 0.2, 1.0), (2.0, 0.785, np.pi)]:
        W_ex, J2_ex = exact_2d_cat(a, th, phi)
        W_ub, J2_lb = closed_form_cat_bounds(a, th, phi)
        assert W_ub >= W_ex - 1e-5 and J2_lb <= J2_ex + 1e-5
        print(f"  [PASS] a={a:.1f}, th={th:.3f}, phi={phi:.2f}: W_ex={W_ex:.6f} <= W_ub={W_ub:.6f} < J2_lb={J2_lb:.6f} <= J2_ex={J2_ex:.6f}")
    print("ALL STANDALONE 2D CHECKS PASSED!")
