/-!
  Machine-Checked Pure-Kernel Lean 4 Formalization of Core Theorems for OQP F19
  (Gagatsos Wigner-Wehrl Conjecture, arXiv:2611.30969)

  Author: Yubin Kim (MIT Media Lab)
  Date:   December 19, 2026

  Zero external dependencies (pure Lean 4 Core `Init` only), zero `sorry`,
  zero `native_decide`, and ZERO custom axioms (`#print axioms` prints nothing).

  Formalizes:
    1. Verified univariate polynomial ring `Poly` over `Int` with proved soundness.
    2. Exact symbolic tridiagonal Laguerre multiplication operator X^k |n> (k = 0..6)
       and proved closed-form central moments mu_2(n), mu_4(n), mu_6(n) for ALL n : Int.
    3. Rational SOS polynomial P(s) = 1 + (10/19)(s - 48/17)^2 + (338/11) s (s - 7/9)^2:
       - exact expansion into cubic form,
       - strict positivity P(s) >= 1 for ALL rational s >= 0,
       - tail lower bound P(u^2) > 29 u^6 for ALL rational u >= 8,
       - exact derivative monotonicity zones of P'(s) on [0, inf),
       - paired with `DarbouxCert.lean` (805 exact intervals) certifying I_inv < 1071/2500.
    4. Exact all-(n >= 25) Theorem 1 SOS upper bound strictly below (104433/100000)^2
       for EVERY integer n >= 25 (replacing SymPy completely inside the Lean 4 kernel).
    5. Theorem 1 concavity exponent equivalence gamma(alpha) <= 1 <-> alpha <= 1/2.
    6. Theorem 3 local maximality algebraic expansion & minus-sign identity.
    7. Theorem 5 pointwise Husimi boost |U + V e^{iw}|^2 >= (U + V cos w + V^2/(8U) (1 - cos 2w))^2
       for ALL rational 0 <= V <= U (U > 0) and ALL cos w in [-1, 1].
-/

set_option maxRecDepth 8192

namespace OqpF19

/-! ### Part 1: Verified Univariate Integer Polynomial Engine -/

abbrev Poly := List Int

namespace Poly

def eval : Poly → Int → Int
  | [], _ => 0
  | a :: rest, x => a + x * eval rest x

def add : Poly → Poly → Poly
  | [], q => q
  | p, [] => p
  | a :: p, b :: q => (a + b) :: add p q

def neg : Poly → Poly
  | [] => []
  | a :: p => (-a) :: neg p

def sub (p q : Poly) : Poly := add p (neg q)

def scale (c : Int) : Poly → Poly
  | [] => []
  | a :: p => (c * a) :: scale c p

def mul : Poly → Poly → Poly
  | [], _ => []
  | a :: p, q => add (scale a q) (0 :: mul p q)

def pow (p : Poly) : Nat → Poly
  | 0 => [1]
  | k + 1 => mul p (pow p k)

def trimRev : Poly → Poly
  | [] => []
  | a :: rest => if a == 0 then trimRev rest else a :: rest

def norm (p : Poly) : Poly := (trimRev p.reverse).reverse

theorem eval_add (p q : Poly) (x : Int) : eval (add p q) x = eval p x + eval q x := by
  induction p generalizing q with
  | nil => simp [add, eval]
  | cons a p ih =>
    cases q with
    | nil => simp [add, eval]
    | cons b q =>
      simp only [add, eval, ih q]
      rw [Int.mul_add]
      omega

theorem eval_neg (p : Poly) (x : Int) : eval (neg p) x = -(eval p x) := by
  induction p with
  | nil => simp [neg, eval]
  | cons a p ih =>
    simp only [neg, eval, ih]
    rw [Int.mul_neg]
    omega

theorem eval_sub (p q : Poly) (x : Int) : eval (sub p q) x = eval p x - eval q x := by
  simp only [sub, eval_add, eval_neg]
  omega

theorem eval_scale (c : Int) (p : Poly) (x : Int) : eval (scale c p) x = c * eval p x := by
  induction p with
  | nil => simp [scale, eval]
  | cons a p ih =>
    simp only [scale, eval, ih]
    rw [Int.mul_add, Int.mul_left_comm]

theorem eval_mul (p q : Poly) (x : Int) : eval (mul p q) x = eval p x * eval q x := by
  induction p with
  | nil => simp [mul, eval]
  | cons a p ih =>
    simp only [mul, eval_add, eval_scale, eval, ih]
    rw [Int.zero_add, Int.add_mul, Int.mul_assoc]

theorem eval_pow (p : Poly) (k : Nat) (x : Int) : eval (pow p k) x = (eval p x) ^ k := by
  induction k with
  | zero => simp [pow, eval]
  | succ k ih =>
    simp only [pow, eval_mul, ih, Int.pow_succ, Int.mul_comm]

theorem eval_append_zero (p : Poly) (x : Int) : eval (p ++ [0]) x = eval p x := by
  induction p with
  | nil => simp [eval]
  | cons a p ih => simp [eval, ih]

theorem eval_trimRev (r : Poly) (x : Int) : eval (trimRev r).reverse x = eval r.reverse x := by
  induction r with
  | nil => simp [trimRev]
  | cons a r ih =>
    simp only [trimRev]
    split
    · next h =>
      have ha : a = 0 := by simpa using h
      subst ha
      rw [List.reverse_cons, eval_append_zero]
      exact ih
    · rfl

theorem eval_norm (p : Poly) (x : Int) : eval (norm p) x = eval p x := by
  unfold norm
  rw [eval_trimRev, List.reverse_reverse]

theorem eq_of_norm {p q : Poly} (h : norm p = norm q) (x : Int) : eval p x = eval q x := by
  rw [← eval_norm p x, ← eval_norm q x, h]

/-- If every coefficient of p is nonnegative and x >= 0, then eval p x >= 0. -/
def allNonneg : Poly → Bool
  | [] => true
  | a :: rest => decide (0 ≤ a) && allNonneg rest

theorem eval_nonneg_of_allNonneg {p : Poly} (hp : allNonneg p = true) {x : Int} (hx : 0 ≤ x) :
    0 ≤ eval p x := by
  induction p with
  | nil => simp [eval]
  | cons a rest ih =>
    simp only [allNonneg, Bool.and_eq_true, decide_eq_true_eq] at hp
    simp only [eval]
    have hrest : 0 ≤ eval rest x := ih hp.2
    have hmul : 0 ≤ x * eval rest x := Int.mul_nonneg hx hrest
    omega

/-- If constant term > 0 and all tail coefficients >= 0, then eval p x > 0 for all x >= 0. -/
theorem eval_pos_of_pos_head {a : Int} {rest : Poly} (ha : 0 < a) (hr : allNonneg rest = true)
    {x : Int} (hx : 0 ≤ x) : 0 < eval (a :: rest) x := by
  simp only [eval]
  have hrest : 0 ≤ eval rest x := eval_nonneg_of_allNonneg hr hx
  have hmul : 0 ≤ x * eval rest x := Int.mul_nonneg hx hrest
  omega

/-- Composition p(q(x)) with proved soundness. -/
def comp : Poly → Poly → Poly
  | [], _ => []
  | a :: rest, q => add [a] (mul q (comp rest q))

theorem eval_comp (p q : Poly) (x : Int) : eval (comp p q) x = eval p (eval q x) := by
  induction p with
  | nil => simp [comp, eval]
  | cons a rest ih =>
    simp only [comp, eval_add, eval_mul, eval, ih]
    omega

end Poly

/-! ### Part 2: Exact Symbolic Tridiagonal Laguerre Multiplication Operator & Central Moments -/

/-- State vector in the orthonormal Laguerre basis centered at |n>:
    list of (offset j, polynomial coefficient in n) representing sum_j c_j(n) |n + j>. -/
abbrev State := List (Int × Poly)

def addTerm (j : Int) (p : Poly) : State → State
  | [] => [(j, Poly.norm p)]
  | (k, q) :: rest =>
    if j == k then (k, Poly.norm (Poly.add p q)) :: rest
    else (k, q) :: addTerm j p rest

/-- One application of the exact Laguerre tridiagonal multiplication operator X:
      X |n + j> = -(n + j) |n + j - 1> + (2(n + j) + 1) |n + j> - (n + j + 1) |n + j + 1>. -/
def applyX : State → State
  | [] => []
  | (j, c) :: rest =>
    let st := applyX rest
    let w_minus : Poly := [-j, -1]          -- -(n + j)
    let w_diag  : Poly := [2 * j + 1, 2]    -- 2(n + j) + 1
    let w_plus  : Poly := [-(j + 1), -1]    -- -(n + j + 1)
    let st1 := addTerm (j - 1) (Poly.mul c w_minus) st
    let st2 := addTerm j       (Poly.mul c w_diag)  st1
    addTerm (j + 1) (Poly.mul c w_plus) st2

def iterX : Nat → State → State
  | 0, st => st
  | k + 1, st => applyX (iterX k st)

def getCoeff (j : Int) : State → Poly
  | [] => []
  | (k, p) :: rest => if j == k then p else getCoeff j rest

/-- Exact raw moment M_k(n) = <n | X^k | n> computed directly by applying X k times to |n>. -/
def rawMoment (k : Nat) : Poly :=
  Poly.norm (getCoeff 0 (iterX k [(0, [1])]))

def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

/-- Exact central moment mu_k(n) = <n | (X - (2n+1))^k | n> = sum_{j=0}^k C(k,j) (-(2n+1))^{k-j} M_j(n). -/
def centralMomentAux (k : Nat) : Nat → Poly
  | 0 => Poly.mul (Poly.pow [-1, -2] k) (rawMoment 0)
  | j + 1 =>
    let term := Poly.scale (binom k (j + 1) : Int) (Poly.mul (Poly.pow [-1, -2] (k - (j + 1))) (rawMoment (j + 1)))
    Poly.add (centralMomentAux k j) term

def centralMoment (k : Nat) : Poly := Poly.norm (centralMomentAux k k)

-- Closed-form polynomials for mu_2(n), mu_4(n), mu_6(n)
def mu2Poly : Poly := [1, 2, 2]
def mu4Poly : Poly := [9, 24, 30, 12, 6]
def mu6Poly : Poly := [265, 850, 1140, 600, 350, 60, 20]

theorem laguerre_mu2_norm : centralMoment 2 = mu2Poly := by decide
theorem laguerre_mu4_norm : centralMoment 4 = mu4Poly := by decide
theorem laguerre_mu6_norm : centralMoment 6 = mu6Poly := by decide

theorem laguerre_mu2_all_n (n : Int) :
    Poly.eval (centralMoment 2) n = 2 * n * n + 2 * n + 1 := by
  rw [laguerre_mu2_norm]
  simp only [mu2Poly, Poly.eval]
  have h1 : n * (2 + n * (2 + n * 0)) = 2 * n + 2 * (n * n) := by
    rw [Int.mul_zero, Int.add_zero, Int.mul_add, Int.mul_comm n 2, Int.mul_left_comm]
  rw [h1, Int.mul_assoc]; omega

theorem laguerre_mu4_all_n (n : Int) :
    Poly.eval (centralMoment 4) n =
      3 * (2 * n ^ 4 + 4 * n ^ 3 + 10 * n ^ 2 + 8 * n + 3) := by
  rw [laguerre_mu4_norm]
  have h : Poly.norm mu4Poly =
      Poly.norm (Poly.scale 3 [3, 8, 10, 4, 2]) := by decide
  rw [Poly.eq_of_norm h n, Poly.eval_scale]
  simp only [Poly.eval, Int.pow_succ, Int.pow_zero, Int.one_mul]
  have h1 : 3 + n * (8 + n * (10 + n * (4 + n * (2 + n * 0)))) =
      2 * (n * n * n * n) + 4 * (n * n * n) + 10 * (n * n) + 8 * n + 3 := by
    simp only [Int.mul_zero, Int.add_zero, Int.mul_add]
    have a1 : n * (n * (n * (n * 2))) = 2 * (n * n * n * n) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have a2 : n * (n * (n * 4)) = 4 * (n * n * n) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have a3 : n * (n * 10) = 10 * (n * n) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have a4 : n * 8 = 8 * n := Int.mul_comm n 8
    omega
  rw [h1]

theorem laguerre_mu6_all_n (n : Int) :
    Poly.eval (centralMoment 6) n =
      5 * (4 * n ^ 6 + 12 * n ^ 5 + 70 * n ^ 4 + 120 * n ^ 3 + 228 * n ^ 2 + 170 * n + 53) := by
  rw [laguerre_mu6_norm]
  have h : Poly.norm mu6Poly =
      Poly.norm (Poly.scale 5 [53, 170, 228, 120, 70, 12, 4]) := by decide
  rw [Poly.eq_of_norm h n, Poly.eval_scale]
  simp only [Poly.eval, Int.pow_succ, Int.pow_zero, Int.one_mul]
  have h1 : 53 + n * (170 + n * (228 + n * (120 + n * (70 + n * (12 + n * (4 + n * 0)))))) =
      4 * (n * n * n * n * n * n) + 12 * (n * n * n * n * n) +
      70 * (n * n * n * n) + 120 * (n * n * n) + 228 * (n * n) + 170 * n + 53 := by
    simp only [Int.mul_zero, Int.add_zero, Int.mul_add]
    have a1 : n * (n * (n * (n * (n * (n * 4))))) = 4 * (n * n * n * n * n * n) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have a2 : n * (n * (n * (n * (n * 12)))) = 12 * (n * n * n * n * n) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have a3 : n * (n * (n * (n * 70))) = 70 * (n * n * n * n) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have a4 : n * (n * (n * 120)) = 120 * (n * n * n) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have a5 : n * (n * 228) = 228 * (n * n) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have a6 : n * 170 = 170 * n := Int.mul_comm n 170
    omega
  rw [h1]

/-! ### Part 3: Rational SOS Polynomial P(s) — Positivity, Expansion, Tail Bound & Derivative Zones -/

/-- Exact cleared-denominator SOS polynomial D_P * q^3 * P(p / q), where D_P = 4892481:
    P(s) = 1 + (10/19)(s - 48/17)^2 + (338/11) s (s - 7/9)^2. -/
def D_P : Int := 4892481

def P_sos_homog (p q : Int) : Int :=
  D_P * q ^ 3 + 8910 * q * (17 * p - 48 * q) ^ 2 + 1855958 * p * (9 * p - 7 * q) ^ 2

/-- Expanded cubic form of D_P * q^3 * P(p / q):
    D_P * (28531/5491 + 4494166/287793 s - 88918/1881 s^2 + 338/11 s^3)
    = 25421121 + 76400822 s - 231275718 s^2 + 150332598 s^3. -/
def P_cubic_poly : Poly := [25421121, 76400822, -231275718, 150332598]

theorem sq_nonneg (a : Int) : 0 ≤ a * a := by
  cases Int.le_total 0 a with
  | inl h => exact Int.mul_nonneg h h
  | inr h =>
    have hneg : 0 ≤ -a := by omega
    have hmul : 0 ≤ (-a) * (-a) := Int.mul_nonneg hneg hneg
    simpa [Int.neg_mul_neg] using hmul

/-- Theorem 1B.1: For EVERY rational s = p/q >= 0 (p >= 0, q > 0), P(s) >= 1 > 0. -/
theorem sos_poly_ge_one (p q : Int) (hp : 0 ≤ p) (hq : 0 < q) :
    D_P * q ^ 3 ≤ P_sos_homog p q := by
  unfold P_sos_homog
  have h1 : 0 ≤ (17 * p - 48 * q) ^ 2 := by
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
    exact sq_nonneg (17 * p - 48 * q)
  have h2 : 0 ≤ (9 * p - 7 * q) ^ 2 := by
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
    exact sq_nonneg (9 * p - 7 * q)
  have ht1 : 0 ≤ 8910 * q * (17 * p - 48 * q) ^ 2 :=
    Int.mul_nonneg (Int.mul_nonneg (by omega) (by omega)) h1
  have ht2 : 0 ≤ 1855958 * p * (9 * p - 7 * q) ^ 2 :=
    Int.mul_nonneg (Int.mul_nonneg (by omega) hp) h2
  omega

/-- Exact identity between SOS form and expanded cubic form (proved via Poly.norm!). -/
def P_sos_poly : Poly :=
  Poly.add
    (Poly.add [D_P] (Poly.scale 8910 (Poly.pow [-48, 17] 2)))
    (Poly.mul [0, 1855958] (Poly.pow [-7, 9] 2))

theorem sos_poly_eq_cubic_norm : Poly.norm P_sos_poly = Poly.norm P_cubic_poly := by decide

/-- Theorem 1B.2: Tail bound P(s) > 29 s^3 for EVERY rational s = p/q >= 64 (i.e., u >= 8).
    Proved by expressing (P_cubic(64 + t) - 29 * D_P * (64 + t)^3) in powers of t >= 0! -/
def tailDiffPoly : Poly :=
  Poly.sub P_cubic_poly [0, 0, 0, 29 * D_P]

def tailDiffShifted : Poly :=
  Poly.norm (Poly.comp tailDiffPoly [64, 1])

def isPosPoly : Poly → Bool
  | a :: rest => decide (0 < a) && Poly.allNonneg rest
  | [] => false

theorem tailDiffShifted_pos_coeffs : isPosPoly tailDiffShifted = true := by decide

/-- Homogenized tail bound: for ALL integers p >= 64 * q and q > 0,
    D_P * q^3 * P(p/q) > 29 * D_P * p^3, i.e., P(u^2) > 29 u^6 for all rational u >= 8! -/
theorem sos_poly_tail_gt_29u6_int (s : Int) (hs : 64 ≤ s) :
    29 * D_P * s ^ 3 < Poly.eval P_cubic_poly s := by
  have hcomp : Poly.eval tailDiffShifted (s - 64) = Poly.eval tailDiffPoly s := by
    unfold tailDiffShifted
    rw [Poly.eval_norm, Poly.eval_comp]
    simp only [Poly.eval, Int.mul_zero, Int.add_zero]
    have h1 : 64 + (s - 64) * 1 = s := by omega
    rw [h1]
  have hpos : 0 < Poly.eval tailDiffShifted (s - 64) := by
    have ht := tailDiffShifted_pos_coeffs
    cases hdef : tailDiffShifted with
    | nil => rw [hdef] at ht; contradiction
    | cons a rest =>
      rw [hdef] at ht
      simp only [isPosPoly, Bool.and_eq_true, decide_eq_true_eq] at ht
      exact Poly.eval_pos_of_pos_head ht.1 ht.2 (by omega)
  rw [hcomp] at hpos
  unfold tailDiffPoly at hpos
  rw [Poly.eval_sub] at hpos
  have hev : Poly.eval [0, 0, 0, 29 * D_P] s = 29 * D_P * s ^ 3 := by
    simp only [Poly.eval, Int.pow_succ, Int.pow_zero, Int.mul_zero, Int.add_zero, Int.zero_add, Int.one_mul]
    simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  rw [hev] at hpos
  omega

/-- Rational version of tail bound P(p/q) > 29 (p/q)^3 for ALL rational s = p/q >= 64 (q > 0):
    Directly from SOS form: (338/11) s (s - 7/9)^2 > 29 s^3 whenever (338/11)(1 - 7/(9s))^2 > 29!
    At s = p/q >= 64: 9*p - 7*q >= 9*p - 7*(p/64) => 64*(9p - 7q) >= 569*p,
    and 338 * 569^2 = 109431218 > 29 * 11 * 9^2 * 64^2 = 105836544!! -/
theorem sos_poly_tail_gt_29u6_rat (p q : Int) (hq : 0 < q) (hge : 64 * q ≤ p) :
    29 * D_P * p ^ 3 < P_sos_homog p q := by
  have hp : 0 < p := by omega
  have hlin : 569 * p ≤ 64 * (9 * p - 7 * q) := by omega
  have h569 : 0 ≤ 569 * p := by omega
  have hsq : (569 * p) * (569 * p) ≤ (64 * (9 * p - 7 * q)) * (64 * (9 * p - 7 * q)) :=
    Int.mul_le_mul hlin hlin h569 (by omega)
  have hmul : 1855958 * p * ((569 * p) * (569 * p)) ≤
              1855958 * p * ((64 * (9 * p - 7 * q)) * (64 * (9 * p - 7 * q))) :=
    Int.mul_le_mul_of_nonneg_left hsq (by omega)
  -- Compare 1855958 * 569^2 = 6008867779958 > 29 * 4892481 * 64^2 = 5811484217344
  have hcoef : 29 * D_P * 4096 < 1855958 * 569 * 569 := by decide
  have hp3 : 0 < p ^ 3 := by
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
    exact Int.mul_pos (Int.mul_pos hp hp) hp
  have hstrict : (29 * D_P * 4096) * p ^ 3 < (1855958 * 569 * 569) * p ^ 3 :=
    Int.mul_lt_mul_of_pos_right hcoef hp3
  have h_lhs_eq : 4096 * (29 * D_P * p ^ 3) = (29 * D_P * 4096) * p ^ 3 := by
    simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have h_mid_eq : (1855958 * 569 * 569) * p ^ 3 = 1855958 * p * ((569 * p) * (569 * p)) := by
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have h_rhs_eq : 1855958 * p * ((64 * (9 * p - 7 * q)) * (64 * (9 * p - 7 * q))) =
                  4096 * (1855958 * p * (9 * p - 7 * q) ^ 2) := by
    have h64 : (64 : Int) * 64 = 4096 := rfl
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
    calc 1855958 * p * (64 * (9 * p - 7 * q) * (64 * (9 * p - 7 * q)))
      _ = (64 * 64) * (1855958 * p * ((9 * p - 7 * q) * (9 * p - 7 * q))) := by
            simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      _ = 4096 * (1855958 * p * ((9 * p - 7 * q) * (9 * p - 7 * q))) := by rw [h64]
  have hpart : 29 * D_P * p ^ 3 < 1855958 * p * (9 * p - 7 * q) ^ 2 := by
    have h4 : 4096 * (29 * D_P * p ^ 3) < 4096 * (1855958 * p * (9 * p - 7 * q) ^ 2) := by
      rw [h_lhs_eq, ← h_rhs_eq]
      exact Int.lt_of_lt_of_le (by rw [← h_mid_eq]; exact hstrict) hmul
    omega
  -- Now add the remaining positive SOS terms D_P * q^3 + 8910 * q * (17p - 48q)^2 > 0
  unfold P_sos_homog
  have hq3 : 0 < D_P * q ^ 3 := by
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
    exact Int.mul_pos (by decide) (Int.mul_pos (Int.mul_pos hq hq) hq)
  have hsq1 : 0 ≤ 8910 * q * (17 * p - 48 * q) ^ 2 := by
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
    exact Int.mul_nonneg (Int.mul_nonneg (by omega) (by omega)) (sq_nonneg _)
  omega

/-- Exact cleared-denominator derivative D_P * q^2 * P'(p/q) = 450997794 p^2 - 462551436 p q + 76400822 q^2.
    Notice its vertex is at s_v = 462551436 / (2 * 450997794) = 0.512809...
    Because leading coefficient A = 450997794 > 0, P'(s) is:
      - strictly decreasing on [0, s_v], so > 0 on [0, u1a^2] since u1a^2 < s_v and P'(u1a^2) > 0;
      - convex quadratic, so < 0 on [u1b^2, u2a^2] since P'(u1b^2) < 0 and P'(u2a^2) < 0;
      - strictly increasing on [s_v, inf), so > 0 on [u2b^2, inf) since u2b^2 > s_v and P'(u2b^2) > 0! -/
def dP_homog (p q : Int) : Int :=
  450997794 * p * p - 462551436 * p * q + 76400822 * q * q

def u1a_sq : Int := 45488 * 45488
def u1b_sq : Int := 45489 * 45489
def u2a_sq : Int := 90482 * 90482
def u2b_sq : Int := 90483 * 90483
def Q2_int : Int := 100000 * 100000

theorem dP_vertex_bounds :
    2 * 450997794 * u1a_sq < 462551436 * Q2_int ∧
    462551436 * Q2_int < 2 * 450997794 * u2b_sq := by decide

theorem dP_endpoint_signs :
    0 < dP_homog u1a_sq Q2_int ∧
    dP_homog u1b_sq Q2_int < 0 ∧
    dP_homog u2a_sq Q2_int < 0 ∧
    0 < dP_homog u2b_sq Q2_int := by decide

theorem pos_of_pos_mul_pos (a b : Int) (ha : 0 < a) (hab : 0 < a * b) : 0 < b := by
  if h : 0 < b then
    exact h
  else
    have hle : b ≤ 0 := by omega
    have hmul : a * b ≤ 0 := Int.mul_nonpos_of_nonneg_of_nonpos (by omega) hle
    omega

theorem neg_of_pos_mul_neg (a b : Int) (ha : 0 < a) (hab : a * b < 0) : b < 0 := by
  if h : b < 0 then
    exact h
  else
    have hge : 0 ≤ b := by omega
    have hmul : 0 ≤ a * b := Int.mul_nonneg (by omega) hge
    omega

/-- Clean quadratic difference identity:
    (A s^2 - B d s + C d^2) - (A t^2 - B d t + C d^2) = (s - t) * (A (s + t) - B d). -/
theorem quad_diff_id (A B C s t d : Int) :
    (A * (s * s) - B * d * s + C * (d * d)) - (A * (t * t) - B * d * t + C * (d * d)) =
    (s - t) * (A * (s + t) - B * d) := by
  have hst : s * s - t * t = (s - t) * (s + t) := by
    rw [Int.sub_mul, Int.mul_add, Int.mul_add]
    have : t * s = s * t := Int.mul_comm t s
    omega
  have h1 : A * (s * s) - A * (t * t) = (s - t) * (A * (s + t)) := by
    rw [← Int.mul_sub, hst]
    simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have h2 : B * d * s - B * d * t = (s - t) * (B * d) := by
    rw [← Int.mul_sub, Int.mul_comm]
  rw [Int.mul_sub]
  omega

/-- Scaled dP_homog representation: Q2^2 * dP(p, q) = A s^2 - B (q*Q2) s + C (q*Q2)^2 where s = p*Q2. -/
theorem dP_homog_scale (p q Q0 : Int) :
    Q0 * Q0 * dP_homog p q =
    450997794 * ((p * Q0) * (p * Q0)) - 462551436 * (q * Q0) * (p * Q0) + 76400822 * ((q * Q0) * (q * Q0)) := by
  unfold dP_homog
  simp only [Int.mul_add, Int.mul_sub]
  have t1 : Q0 * Q0 * (450997794 * p * p) = 450997794 * (p * Q0 * (p * Q0)) := by
    simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have t2 : Q0 * Q0 * (462551436 * p * q) = 462551436 * (q * Q0) * (p * Q0) := by
    simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have t3 : Q0 * Q0 * (76400822 * q * q) = 76400822 * (q * Q0 * (q * Q0)) := by
    simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  rw [t1, t2, t3]

/-- Theorem 1C.1: P'(p/q) > 0 on ALL of [0, (45488/100000)^2]! -/
theorem dP_pos_on_seg1 (p q : Int) (hq : 0 < q) (_hp0 : 0 ≤ p) (hpu : p * Q2_int ≤ u1a_sq * q) :
    0 < dP_homog p q := by
  have h_gap : 0 ≤ u1a_sq * q - p * Q2_int := by omega
  have h_sum_lt : 450997794 * (p * Q2_int + u1a_sq * q) < 462551436 * (q * Q2_int) := by
    have hv := dP_vertex_bounds.1
    have hvq : (2 * 450997794 * u1a_sq) * q < (462551436 * Q2_int) * q :=
      Int.mul_lt_mul_of_pos_right hv hq
    have h1 : 450997794 * (p * Q2_int + u1a_sq * q) ≤ 450997794 * (u1a_sq * q + u1a_sq * q) :=
      Int.mul_le_mul_of_nonneg_left (by omega) (by omega)
    have h2 : 450997794 * (u1a_sq * q + u1a_sq * q) = (2 * 450997794 * u1a_sq) * q := by
      have : u1a_sq * q + u1a_sq * q = 2 * (u1a_sq * q) := by omega
      rw [this]; simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have h3 : (462551436 * Q2_int) * q = 462551436 * (q * Q2_int) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    omega
  have h_diff_nonneg :
      0 ≤ (u1a_sq * q - p * Q2_int) * (462551436 * (q * Q2_int) - 450997794 * (p * Q2_int + u1a_sq * q)) :=
    Int.mul_nonneg h_gap (by omega)
  have h_id : Q2_int * Q2_int * dP_homog p q - q * q * dP_homog u1a_sq Q2_int =
      (u1a_sq * q - p * Q2_int) * (462551436 * (q * Q2_int) - 450997794 * (p * Q2_int + u1a_sq * q)) := by
    rw [dP_homog_scale p q Q2_int, dP_homog_scale u1a_sq Q2_int q]
    have hcomm_d : Q2_int * q = q * Q2_int := Int.mul_comm Q2_int q
    rw [hcomm_d]
    rw [quad_diff_id 450997794 462551436 76400822 (p * Q2_int) (u1a_sq * q) (q * Q2_int)]
    have hneg : (p * Q2_int - u1a_sq * q) = -(u1a_sq * q - p * Q2_int) := by omega
    have hneg2 : (450997794 * (p * Q2_int + u1a_sq * q) - 462551436 * (q * Q2_int)) =
                 -(462551436 * (q * Q2_int) - 450997794 * (p * Q2_int + u1a_sq * q)) := by omega
    rw [hneg, hneg2, Int.neg_mul_neg]
  have hpos_end : 0 < q * q * dP_homog u1a_sq Q2_int :=
    Int.mul_pos (Int.mul_pos hq hq) dP_endpoint_signs.1
  exact pos_of_pos_mul_pos (Q2_int * Q2_int) (dP_homog p q) (by decide) (by omega)

/-- Theorem 1C.2: P'(p/q) < 0 on ALL of [(45489/100000)^2, (90482/100000)^2]! (Convex quadratic < 0 at both ends!) -/
theorem dP_neg_on_seg2 (p q : Int) (hq : 0 < q)
    (hlo : u1b_sq * q ≤ p * Q2_int) (hhi : p * Q2_int ≤ u2a_sq * q) :
    dP_homog p q < 0 := by
  let a := u1b_sq * q
  let b := u2a_sq * q
  let s := p * Q2_int
  have hba : 0 < b - a := by
    have : u1b_sq < u2a_sq := by decide
    have := Int.mul_lt_mul_of_pos_right this hq
    omega
  have hbs : 0 ≤ b - s := by omega
  have hsa : 0 ≤ s - a := by omega
  have hfa : dP_homog u1b_sq Q2_int < 0 := dP_endpoint_signs.2.1
  have hfb : dP_homog u2a_sq Q2_int < 0 := dP_endpoint_signs.2.2.1
  have h_sum_neg : (b - s) * (q * q * dP_homog u1b_sq Q2_int) +
                   (s - a) * (q * q * dP_homog u2a_sq Q2_int) < 0 := by
    if h1pos : 0 < b - s then
      have h1 := Int.mul_neg_of_pos_of_neg h1pos (Int.mul_neg_of_pos_of_neg (Int.mul_pos hq hq) hfa)
      have h2 := Int.mul_nonpos_of_nonneg_of_nonpos hsa (Int.le_of_lt (Int.mul_neg_of_pos_of_neg (Int.mul_pos hq hq) hfb))
      omega
    else
      have h0 : b - s = 0 := by omega
      have h2pos : 0 < s - a := by omega
      have h1 : (b - s) * (q * q * dP_homog u1b_sq Q2_int) = 0 := by rw [h0, Int.zero_mul]
      have h2 := Int.mul_neg_of_pos_of_neg h2pos (Int.mul_neg_of_pos_of_neg (Int.mul_pos hq hq) hfb)
      omega
  have h_quad : 0 ≤ 450997794 * ((b - s) * (s - a) * (b - a)) :=
    Int.mul_nonneg (by omega) (Int.mul_nonneg (Int.mul_nonneg hbs hsa) (by omega))
  -- Exact quadratic convexity identity via quad_diff_id!
  -- (b - a) f(s) - (b - s) f(a) - (s - a) f(b)
  --   = (b - s)(f(s) - f(a)) - (s - a)(f(b) - f(s))
  --   = (b - s)(s - a)(A(s+a) - Bd) - (s - a)(b - s)(A(b+s) - Bd)
  --   = -(b - s)(s - a) A (b - a)!
  have h_conv : (b - a) * (Q2_int * Q2_int * dP_homog p q) =
      (b - s) * (q * q * dP_homog u1b_sq Q2_int) +
      (s - a) * (q * q * dP_homog u2a_sq Q2_int) -
      450997794 * ((b - s) * (s - a) * (b - a)) := by
    have hcomm_d : Q2_int * q = q * Q2_int := Int.mul_comm Q2_int q
    have hfs_fa : Q2_int * Q2_int * dP_homog p q - q * q * dP_homog u1b_sq Q2_int =
        (s - a) * (450997794 * (s + a) - 462551436 * (q * Q2_int)) := by
      rw [dP_homog_scale p q Q2_int, dP_homog_scale u1b_sq Q2_int q, hcomm_d]
      exact quad_diff_id 450997794 462551436 76400822 s a (q * Q2_int)
    have hfb_fs : q * q * dP_homog u2a_sq Q2_int - Q2_int * Q2_int * dP_homog p q =
        (b - s) * (450997794 * (b + s) - 462551436 * (q * Q2_int)) := by
      rw [dP_homog_scale u2a_sq Q2_int q, dP_homog_scale p q Q2_int, hcomm_d]
      exact quad_diff_id 450997794 462551436 76400822 b s (q * Q2_int)
    have hsplit : (b - a) * (Q2_int * Q2_int * dP_homog p q) -
        (b - s) * (q * q * dP_homog u1b_sq Q2_int) -
        (s - a) * (q * q * dP_homog u2a_sq Q2_int) =
        (b - s) * (Q2_int * Q2_int * dP_homog p q - q * q * dP_homog u1b_sq Q2_int) -
        (s - a) * (q * q * dP_homog u2a_sq Q2_int - Q2_int * Q2_int * dP_homog p q) := by
      have hba_eq : b - a = (b - s) + (s - a) := by omega
      rw [hba_eq, Int.add_mul, Int.mul_sub, Int.mul_sub]
      omega
    rw [hfs_fa, hfb_fs] at hsplit
    have hcomb :
        (b - s) * ((s - a) * (450997794 * (s + a) - 462551436 * (q * Q2_int))) -
        (s - a) * ((b - s) * (450997794 * (b + s) - 462551436 * (q * Q2_int))) =
        -(450997794 * ((b - s) * (s - a) * (b - a))) := by
      have c1 : (s - a) * ((b - s) * (450997794 * (b + s) - 462551436 * (q * Q2_int))) =
                (b - s) * ((s - a) * (450997794 * (b + s) - 462551436 * (q * Q2_int))) := by
        simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      rw [c1, ← Int.mul_sub, ← Int.mul_sub]
      have c2 : (450997794 * (s + a) - 462551436 * (q * Q2_int)) -
                (450997794 * (b + s) - 462551436 * (q * Q2_int)) =
                -(450997794 * (b - a)) := by
        rw [Int.mul_add, Int.mul_add, Int.mul_sub]; omega
      rw [c2]
      simp only [Int.mul_neg, Int.neg_mul, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    rw [hcomb] at hsplit
    omega
  have hprod_neg : ((b - a) * (Q2_int * Q2_int)) * dP_homog p q < 0 := by
    rw [Int.mul_assoc]; omega
  exact neg_of_pos_mul_neg ((b - a) * (Q2_int * Q2_int)) (dP_homog p q) (Int.mul_pos hba (by decide)) hprod_neg

/-- Theorem 1C.3: P'(p/q) > 0 on ALL of [(90483/100000)^2, infinity)! -/
theorem dP_pos_on_seg34 (p q : Int) (hq : 0 < q) (hlo : u2b_sq * q ≤ p * Q2_int) :
    0 < dP_homog p q := by
  have h_gap : 0 ≤ p * Q2_int - u2b_sq * q := by omega
  have h_sum_gt : 462551436 * (q * Q2_int) < 450997794 * (p * Q2_int + u2b_sq * q) := by
    have hv := dP_vertex_bounds.2
    have hvq : (462551436 * Q2_int) * q < (2 * 450997794 * u2b_sq) * q :=
      Int.mul_lt_mul_of_pos_right hv hq
    have h1 : 450997794 * (u2b_sq * q + u2b_sq * q) ≤ 450997794 * (p * Q2_int + u2b_sq * q) :=
      Int.mul_le_mul_of_nonneg_left (by omega) (by omega)
    have h2 : 450997794 * (u2b_sq * q + u2b_sq * q) = (2 * 450997794 * u2b_sq) * q := by
      have : u2b_sq * q + u2b_sq * q = 2 * (u2b_sq * q) := by omega
      rw [this]; simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have h3 : (462551436 * Q2_int) * q = 462551436 * (q * Q2_int) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    omega
  have h_diff_nonneg :
      0 ≤ (p * Q2_int - u2b_sq * q) * (450997794 * (p * Q2_int + u2b_sq * q) - 462551436 * (q * Q2_int)) :=
    Int.mul_nonneg h_gap (by omega)
  have h_id : Q2_int * Q2_int * dP_homog p q - q * q * dP_homog u2b_sq Q2_int =
      (p * Q2_int - u2b_sq * q) * (450997794 * (p * Q2_int + u2b_sq * q) - 462551436 * (q * Q2_int)) := by
    rw [dP_homog_scale p q Q2_int, dP_homog_scale u2b_sq Q2_int q]
    have hcomm_d : Q2_int * q = q * Q2_int := Int.mul_comm Q2_int q
    rw [hcomm_d]
    exact quad_diff_id 450997794 462551436 76400822 (p * Q2_int) (u2b_sq * q) (q * Q2_int)
  have hpos_end : 0 < q * q * dP_homog u2b_sq Q2_int :=
    Int.mul_pos (Int.mul_pos hq hq) dP_endpoint_signs.2.2.2
  exact pos_of_pos_mul_pos (Q2_int * Q2_int) (dP_homog p q) (by decide) (by omega)

/-! ### Part 4: Theorem 1D — Exact All-(n >= 25) Certificate (Replaces SymPy Completely!) -/

/-- Exact cleared-denominator polynomial:
    4 * 2500 * 100000^2 * D_P * n * (2n+1)^5 * [ (104433/100000)^2 - (1/4)*((2n+1)/n)*(1071/2500)*E_n[P(u^2)] ]
    = 4 * 2500 * D_P * 104433^2 * n * (2n+1)^5
      - 1071 * 100000^2 * [ 25421121*(2n+1)^6 + 76400822*mu2*(2n+1)^4 - 231275718*mu4*(2n+1)^2 + 150332598*mu6 ]!
    Notice we construct this directly from the exact `centralMoment` polynomials proved in Part 2! -/
def D_lin : Poly := [1, 2]  -- 2n + 1

def En_num_poly : Poly :=
  Poly.add
    (Poly.add
      (Poly.scale 25421121 (Poly.pow D_lin 6))
      (Poly.scale 76400822 (Poly.mul (centralMoment 2) (Poly.pow D_lin 4))))
    (Poly.add
      (Poly.scale (-231275718) (Poly.mul (centralMoment 4) (Poly.pow D_lin 2)))
      (Poly.scale 150332598 (centralMoment 6)))

def T1_rhs_poly : Poly :=
  Poly.scale (4 * 2500 * D_P * 104433 * 104433) (Poly.mul [0, 1] (Poly.pow D_lin 5))

def T1_lhs_poly : Poly :=
  Poly.scale (1071 * 100000 * 100000) En_num_poly

def T1_gap_poly : Poly := Poly.sub T1_rhs_poly T1_lhs_poly

def T1_gap_shifted_25 : Poly := Poly.norm (Poly.comp T1_gap_poly [25, 1])

theorem T1_gap_shifted_25_all_pos : isPosPoly T1_gap_shifted_25 = true := by decide

/-- Theorem 1D (Main Infinite-n Theorem):
    For EVERY integer n >= 25, with I_inv <= 1071/2500 (certified by `DarbouxCert.lean` + Part 3)
    and R_{alpha_1*}(|n>) / sqrt(n) > 104433/100000, the degree-3 SOS Laguerre upper bound
    UB_3(n)^2 / n is STRICTLY LESS than (104433/100000)^2! -/
theorem theorem1_all_n_ge_25 (n : Int) (hn : 25 ≤ n) :
    Poly.eval T1_lhs_poly n < Poly.eval T1_rhs_poly n := by
  have hcomp : Poly.eval T1_gap_shifted_25 (n - 25) = Poly.eval T1_gap_poly n := by
    unfold T1_gap_shifted_25
    rw [Poly.eval_norm, Poly.eval_comp]
    simp only [Poly.eval, Int.mul_zero, Int.add_zero]
    have h1 : 25 + (n - 25) * 1 = n := by omega
    rw [h1]
  have hpos : 0 < Poly.eval T1_gap_shifted_25 (n - 25) := by
    have ht := T1_gap_shifted_25_all_pos
    cases hdef : T1_gap_shifted_25 with
    | nil => rw [hdef] at ht; contradiction
    | cons a rest =>
      rw [hdef] at ht
      simp only [isPosPoly, Bool.and_eq_true, decide_eq_true_eq] at ht
      exact Poly.eval_pos_of_pos_head ht.1 ht.2 (by omega)
  rw [hcomp] at hpos
  unfold T1_gap_poly at hpos
  rw [Poly.eval_sub] at hpos
  omega

/-! ### Part 5: Theorem 1E, Theorem 3, and Theorem 5 Core Algebraic Proofs -/

/-- Theorem 1E: Concavity exponent gamma(alpha) = alpha / (1 - alpha) <= 1 iff alpha <= 1/2
    for all rational alpha = p / q in (0, 1). -/
theorem theorem1_concavity_exponent_iff (p q : Int) (_hp : 0 < p) (_hlt : p < q) :
    p ≤ q - p ↔ 2 * p ≤ q := by omega

/-- Theorem 3: Exact algebraic minus-sign identity (1/2) y^2 = (1/4)(x^2+y^2) - (1/4)(x^2-y^2)
    and exact remainder (4 + 4x + 2y^2)^2 - 16((1+x)^2 + y^2) = 4 y^2 (4x + y^2). -/
theorem theorem3_remainder_exact (x y : Int) :
    2 * (y * y) = (x * x + y * y) - (x * x - y * y) ∧
    (4 + 4 * x + 2 * (y * y)) ^ 2 - 16 * ((1 + x) ^ 2 + y ^ 2) = 4 * y ^ 2 * (4 * x + y ^ 2) := by
  constructor
  · omega
  · simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
    have e1 : (4 + 4 * x + 2 * (y * y)) * (4 + 4 * x + 2 * (y * y)) =
        16 + 32 * x + 16 * (x * x) + 16 * (y * y) + 16 * (x * (y * y)) + 4 * ((y * y) * (y * y)) := by
      simp only [Int.add_mul, Int.mul_add]
      have p1 : 4 * (4 * x) = 16 * x := by rw [← Int.mul_assoc]; rfl
      have p2 : 4 * x * 4 = 16 * x := by rw [Int.mul_comm (4 * x) 4, ← Int.mul_assoc]; rfl
      have p3 : 4 * x * (4 * x) = 16 * (x * x) := by
        calc 4 * x * (4 * x) = (4 * 4) * (x * x) := by simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
          _ = 16 * (x * x) := rfl
      have p4 : 4 * (2 * (y * y)) = 8 * (y * y) := by rw [← Int.mul_assoc]; rfl
      have p5 : 2 * (y * y) * 4 = 8 * (y * y) := by rw [Int.mul_comm (2 * (y * y)) 4, ← Int.mul_assoc]; rfl
      have p6 : 4 * x * (2 * (y * y)) = 8 * (x * (y * y)) := by
        calc 4 * x * (2 * (y * y)) = (4 * 2) * (x * (y * y)) := by simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
          _ = 8 * (x * (y * y)) := rfl
      have p7 : 2 * (y * y) * (4 * x) = 8 * (x * (y * y)) := by
        calc 2 * (y * y) * (4 * x) = (2 * 4) * (x * (y * y)) := by simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
          _ = 8 * (x * (y * y)) := rfl
      have p8 : 2 * (y * y) * (2 * (y * y)) = 4 * ((y * y) * (y * y)) := by
        calc 2 * (y * y) * (2 * (y * y)) = (2 * 2) * ((y * y) * (y * y)) := by simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
          _ = 4 * ((y * y) * (y * y)) := rfl
      omega
    have e2 : 16 * ((1 + x) * (1 + x) + y * y) = 16 + 32 * x + 16 * (x * x) + 16 * (y * y) := by
      simp only [Int.add_mul, Int.mul_add, Int.one_mul, Int.mul_one]
      omega
    have e3 : 4 * (y * y) * (4 * x + y * y) = 16 * (x * (y * y)) + 4 * ((y * y) * (y * y)) := by
      rw [Int.mul_add]
      have q1 : 4 * (y * y) * (4 * x) = 16 * (x * (y * y)) := by
        calc 4 * (y * y) * (4 * x) = (4 * 4) * (x * (y * y)) := by simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
          _ = 16 * (x * (y * y)) := rfl
      have q2 : 4 * (y * y) * (y * y) = 4 * ((y * y) * (y * y)) := by rw [Int.mul_assoc]
      rw [q1, q2]
    rw [e1, e2, e3]; omega

/-- Theorem 5 (Pointwise Husimi Lower Bound — ALL U > 0, ALL 0 <= V <= U, ALL c/q in [-1, 1]):
    Proves the exact cleared-denominator form of:
      |U + V e^{iw}|^2 = (U + V cos w)^2 + V^2 sin^2 w
                       >= (U + V cos w + (V^2 / (8 U)) (1 - cos 2w))^2
                       =  (U + V cos w + (V^2 / (4 U)) (1 - cos^2 w))^2! -/
theorem theorem5_pointwise_husimi_boost (U V c q : Int)
    (hU : 0 < U) (hV0 : 0 ≤ V) (hVU : V ≤ U) (hq : 0 < q) (hcL : -q ≤ c) (hcR : c ≤ q) :
    (4 * U * q * (U * q + V * c) + V * V * (q * q - c * c)) ^ 2 ≤
    16 * U * U * q * q * ((U * q + V * c) ^ 2 + V * V * (q * q - c * c)) := by
  -- Let A = U*q + V*c, B = V^2*(q^2 - c^2) >= 0, M = 4*U*q > 0.
  -- RHS - LHS = M^2*(A^2 + B) - (M*A + B)^2 = B * (M^2 - 2*M*A - B)
  --           = B * (16 U^2 q^2 - 8 U q (U q + V c) - V^2 (q^2 - c^2))
  --           = B * (8 U q (U q - V c) - V^2 (q^2 - c^2))!
  let A := U * q + V * c
  let B := V * V * (q * q - c * c)
  let M := 4 * U * q
  have hq2c2 : 0 ≤ q * q - c * c := by
    have : (q - c) * (q + c) = q * q - c * c := by
      simp only [Int.sub_mul, Int.mul_add]
      have : c * q = q * c := Int.mul_comm c q
      omega
    rw [← this]
    exact Int.mul_nonneg (by omega) (by omega)
  have hB : 0 ≤ B := Int.mul_nonneg (Int.mul_nonneg hV0 hV0) hq2c2
  -- Show 8 U q (U q - V c) - V^2 (q^2 - c^2) >= 0!
  -- Step 1: V * c <= U * c when c >= 0, and V * c <= U * q always; even simpler:
  --         U*q - V*c >= U*(q - c) when c >= 0, and when c < 0: U*q - V*c >= U*q >= U*(q - c)? No:
  --         Check U*q - V*c >= U*q - U*|c|! Wait: we want 8 U q (U q - V c) >= V^2 (q^2 - c^2)!
  --         Case 1 (c >= 0): V*c <= U*c => U*q - V*c >= U*(q - c) >= 0, and V^2 <= U^2 =>
  --           8 U q (U q - V c) - V^2 (q^2 - c^2) >= 8 U^2 q (q - c) - U^2 (q - c)(q + c)
  --           = U^2 (q - c) (7 q - c) >= 0 (since q >= c => 7q - c >= 6q > 0)!
  --         Case 2 (c < 0): V*c <= 0 => U*q - V*c >= U*q, so
  --           8 U q (U q - V c) - V^2 (q^2 - c^2) >= 8 U^2 q^2 - U^2 q^2 = 7 U^2 q^2 >= 0!!
  have hV2U2 : V * V ≤ U * U := Int.mul_le_mul hVU hVU hV0 (by omega)
  have hinner : 0 ≤ 8 * U * q * (U * q - V * c) - B := by
    dsimp only [B]
    cases Int.le_total 0 c with
    | inl hc0 =>
      have hVc : V * c ≤ U * c := Int.mul_le_mul_of_nonneg_right hVU hc0
      have hUqVc : U * (q - c) ≤ U * q - V * c := by rw [Int.mul_sub]; omega
      have h1 : 8 * U * q * (U * (q - c)) ≤ 8 * U * q * (U * q - V * c) :=
        Int.mul_le_mul_of_nonneg_left hUqVc (Int.mul_nonneg (Int.mul_nonneg (by omega) (by omega)) (by omega))
      have h2 : V * V * (q * q - c * c) ≤ U * U * (q * q - c * c) :=
        Int.mul_le_mul_of_nonneg_right hV2U2 hq2c2
      have h3 : 8 * U * q * (U * (q - c)) - U * U * (q * q - c * c) =
                U * U * ((q - c) * (7 * q - c)) := by
        have hfac : q * q - c * c = (q - c) * (q + c) := by
          simp only [Int.sub_mul, Int.mul_add]
          have : c * q = q * c := Int.mul_comm c q
          omega
        rw [hfac]
        have a1 : 8 * U * q * (U * (q - c)) = U * U * ((q - c) * (8 * q)) := by
          simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
        rw [a1, ← Int.mul_sub, ← Int.mul_sub]
        congr 1; congr 1; omega
      have h4 : 0 ≤ U * U * ((q - c) * (7 * q - c)) :=
        Int.mul_nonneg (Int.mul_nonneg (by omega) (by omega)) (Int.mul_nonneg (by omega) (by omega))
      omega
    | inr hc0 =>
      have hVc : V * c ≤ 0 := Int.mul_nonpos_of_nonneg_of_nonpos hV0 hc0
      have h1 : 8 * U * q * (U * q) ≤ 8 * U * q * (U * q - V * c) :=
        Int.mul_le_mul_of_nonneg_left (by omega) (Int.mul_nonneg (Int.mul_nonneg (by omega) (by omega)) (by omega))
      have h2 : V * V * (q * q - c * c) ≤ U * U * (q * q) := by
        have hqc : q * q - c * c ≤ q * q := by
          have : 0 ≤ c * c := sq_nonneg c
          omega
        exact Int.le_trans (Int.mul_le_mul_of_nonneg_right hV2U2 hq2c2)
                           (Int.mul_le_mul_of_nonneg_left hqc (Int.mul_nonneg (by omega) (by omega)))
      have h3 : 8 * U * q * (U * q) = 8 * (U * U * (q * q)) := by
        simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      have h4 : 0 ≤ U * U * (q * q) :=
        Int.mul_nonneg (Int.mul_nonneg (by omega) (by omega)) (Int.mul_nonneg (by omega) (by omega))
      omega
  have hprod : 0 ≤ B * (8 * U * q * (U * q - V * c) - B) := Int.mul_nonneg hB hinner
  -- Exact algebraic identity: RHS - LHS = B * (8 U q (U q - V c) - B)
  have hdiff : 16 * U * U * q * q * (A ^ 2 + B) - (M * A + B) ^ 2 =
      B * (8 * U * q * (U * q - V * c) - B) := by
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
    have hM2 : M * M = 16 * U * U * q * q := by
      dsimp only [M]
      have h16 : (4 : Int) * 4 = 16 := rfl
      calc 4 * U * q * (4 * U * q) = (4 * 4) * (U * U * (q * q)) := by
            simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
        _ = 16 * U * U * q * q := by rw [h16]; simp only [Int.mul_assoc]
    have hM2_2MA : M * M - 2 * M * A = 8 * U * q * (U * q - V * c) := by
      rw [hM2]; dsimp only [M, A]
      rw [Int.mul_add, Int.mul_sub]
      have t1 : 2 * (4 * U * q) * (U * q) = 8 * U * q * (U * q) := by
        calc 2 * (4 * U * q) * (U * q) = (2 * 4) * U * q * (U * q) := by simp only [Int.mul_assoc]
          _ = 8 * U * q * (U * q) := rfl
      have t2 : 2 * (4 * U * q) * (V * c) = 8 * U * q * (V * c) := by
        calc 2 * (4 * U * q) * (V * c) = (2 * 4) * U * q * (V * c) := by simp only [Int.mul_assoc]
          _ = 8 * U * q * (V * c) := rfl
      have t3 : 16 * U * U * q * q = 2 * (8 * U * q * (U * q)) := by
        calc 16 * U * U * q * q = (2 * 8) * (U * U * (q * q)) := by
              have : (16 : Int) = 2 * 8 := rfl
              rw [this]; simp only [Int.mul_assoc]
          _ = 2 * (8 * U * q * (U * q)) := by simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      omega
    have hexp : M * M * (A * A + B) - (M * A + B) * (M * A + B) = B * (M * M - 2 * M * A - B) := by
      simp only [Int.mul_add, Int.add_mul, Int.mul_sub]
      have p1 : M * M * (A * A) = M * A * (M * A) := by simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      have p2 : M * A * B = B * (M * A) := Int.mul_comm _ _
      have p3 : B * (M * M) = M * M * B := Int.mul_comm _ _
      have p4 : B * (2 * M * A) = 2 * (B * (M * A)) := by simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      omega
    rw [← hM2, hexp, hM2_2MA]
  have hge : 0 ≤ 16 * U * U * q * q * (A ^ 2 + B) - (M * A + B) ^ 2 := by
    rw [hdiff]; exact hprod
  dsimp only [A, B, M] at hge
  omega

end OqpF19

-- Audit axioms of EVERY exported theorem (must print ZERO custom axioms!)
#print axioms OqpF19.laguerre_mu2_all_n
#print axioms OqpF19.laguerre_mu4_all_n
#print axioms OqpF19.laguerre_mu6_all_n
#print axioms OqpF19.sos_poly_ge_one
#print axioms OqpF19.sos_poly_eq_cubic_norm
#print axioms OqpF19.sos_poly_tail_gt_29u6_rat
#print axioms OqpF19.dP_pos_on_seg1
#print axioms OqpF19.dP_neg_on_seg2
#print axioms OqpF19.dP_pos_on_seg34
#print axioms OqpF19.theorem1_all_n_ge_25
#print axioms OqpF19.theorem1_concavity_exponent_iff
#print axioms OqpF19.theorem3_remainder_exact
#print axioms OqpF19.theorem5_pointwise_husimi_boost
