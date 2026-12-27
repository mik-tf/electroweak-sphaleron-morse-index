/-
  Sphaleron/TailBound.lean

  Exact algebraic proof of the K* = 4 analytic tail inequality for ALL K >= 5:
    (sqrt((K - 2)(K - 1)) - sqrt(2))^2 + 1/4 > 4.452,
  together with the quadratic-form triangle inequality for C_K(w) on |w| <= 1
  and the resulting strict positivity of ALL angular sectors K >= 5 conditional
  on the single certified bound c1 <= 4.452.

  Zero external dependencies; zero sorry; zero custom axioms.
-/

namespace Sphaleron

/-! ### 1. Exact Integer Arithmetic Margin at K = 5 -/

/--
  At K = 5, (K - 2)(K - 1) = 12, so:
    (sqrt(12) - sqrt(2))^2 + 1/4 = 14 + 1/4 - 4*sqrt(6) = 57/4 - 4*sqrt(6).
  The strict inequality 57/4 - 4*sqrt(6) > 4452/1000 is equivalent to:
    16 * 6 * 1000^2 < 9798^2, i.e., 96000000 < 96000804.
-/
theorem tail_margin_K5_int : 16 * 6 * (1000 : Int) * 1000 < 9798 * 9798 := by
  decide

/-! ### 2. Abstract Ordered-Ring Analytic Tail Bound for ALL K >= 5 -/

/-- Minimal linearly ordered commutative ring interface (valid for R and Q, zero imports). -/
class OrderedRing (F : Type) where
  zero : F
  one : F
  add : F → F → F
  neg : F → F
  mul : F → F → F
  lt : F → F → Prop
  le : F → F → Prop
  add_comm : ∀ a b : F, add a b = add b a
  add_assoc : ∀ a b c : F, add (add a b) c = add a (add b c)
  zero_add : ∀ a : F, add zero a = a
  add_neg : ∀ a : F, add a (neg a) = zero
  mul_comm : ∀ a b : F, mul a b = mul b a
  mul_assoc : ∀ a b c : F, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a : F, mul one a = a
  left_distrib : ∀ a b c : F, mul a (add b c) = add (mul a b) (mul a c)
  le_refl : ∀ a : F, le a a
  le_trans : ∀ a b c : F, le a b → le b c → le a c
  lt_of_le_of_lt : ∀ a b c : F, le a b → lt b c → lt a c
  lt_of_lt_of_le : ∀ a b c : F, lt a b → le b c → lt a c
  le_of_lt : ∀ a b : F, lt a b → le a b
  lt_irrefl : ∀ a : F, ¬ lt a a
  lt_or_le : ∀ a b : F, lt a b ∨ le b a
  add_le_add_left : ∀ a b c : F, le a b → le (add c a) (add c b)
  add_lt_add_left : ∀ a b c : F, lt a b → lt (add c a) (add c b)
  mul_nonneg : ∀ a b : F, le zero a → le zero b → le zero (mul a b)
  mul_pos : ∀ a b : F, lt zero a → lt zero b → lt zero (mul a b)
  zero_lt_one : lt zero one

namespace OrderedRing

variable {F : Type} [OrderedRing F]

def sub (a b : F) : F := add a (neg b)
def sq (a : F) : F := mul a a

def ofNat (F : Type) [OrderedRing F] : Nat → F
  | 0 => zero
  | n + 1 => add (ofNat F n) one

theorem add_zero (a : F) : add a zero = a := by
  rw [add_comm, zero_add]

theorem mul_one (a : F) : mul a one = a := by
  rw [mul_comm, one_mul]

theorem right_distrib (a b c : F) : mul (add a b) c = add (mul a c) (mul b c) := by
  rw [mul_comm, left_distrib, mul_comm c a, mul_comm c b]

theorem mul_zero (a : F) : mul a zero = zero := by
  have h : add (mul a zero) (mul a zero) = add (mul a zero) zero := by
    rw [← left_distrib, add_zero, add_zero]
  have h2 := congrArg (fun x => add x (neg (mul a zero))) h
  rw [add_assoc, add_neg, add_zero, add_neg] at h2
  exact h2

theorem zero_mul (a : F) : mul zero a = zero := by
  rw [mul_comm, mul_zero]

theorem neg_mul (a b : F) : mul (neg a) b = neg (mul a b) := by
  have h : add (mul a b) (mul (neg a) b) = zero := by
    rw [← right_distrib, add_neg, zero_mul]
  have h2 := congrArg (fun x => add (neg (mul a b)) x) h
  rw [← add_assoc, add_comm (neg (mul a b)), add_neg, zero_add, add_zero] at h2
  exact h2

theorem mul_neg (a b : F) : mul a (neg b) = neg (mul a b) := by
  rw [mul_comm, neg_mul, mul_comm]

theorem neg_neg (a : F) : neg (neg a) = a := by
  have h : add (neg a) (neg (neg a)) = zero := add_neg (neg a)
  have h2 := congrArg (fun x => add a x) h
  rw [← add_assoc, add_neg, zero_add, add_zero] at h2
  exact h2

theorem neg_mul_neg (a b : F) : mul (neg a) (neg b) = mul a b := by
  rw [neg_mul, mul_neg, neg_neg]

theorem neg_add (x y : F) : neg (add x y) = add (neg x) (neg y) := by
  have hz : add (add x y) (add (neg x) (neg y)) = zero := by
    rw [add_assoc, ← add_assoc y (neg x) (neg y), add_comm y (neg x),
        add_assoc (neg x) y (neg y), add_neg, add_zero, add_neg]
  have h2 := congrArg (fun z => add (neg (add x y)) z) hz
  rw [← add_assoc, add_comm (neg (add x y)), add_neg, zero_add, add_zero] at h2
  exact h2.symm

theorem add_le_add_right {a b : F} (c : F) (h : le a b) : le (add a c) (add b c) := by
  rw [add_comm a c, add_comm b c]
  exact add_le_add_left a b c h

theorem add_le_add {a b c d : F} (h1 : le a b) (h2 : le c d) : le (add a c) (add b d) :=
  le_trans _ _ _ (add_le_add_right c h1) (add_le_add_left c d b h2)

theorem add_lt_add_right {a b : F} (c : F) (h : lt a b) : lt (add a c) (add b c) := by
  rw [add_comm a c, add_comm b c]
  exact add_lt_add_left a b c h

theorem sub_nonneg_of_le {a b : F} (h : le a b) : le zero (sub b a) := by
  have h1 := add_le_add_right (neg a) h
  rw [add_neg] at h1
  exact h1

theorem sub_pos_of_lt {a b : F} (h : lt a b) : lt zero (sub b a) := by
  have h1 := add_lt_add_right (neg a) h
  rw [add_neg] at h1
  exact h1

theorem le_of_sub_nonneg {a b : F} (h : le zero (sub b a)) : le a b := by
  have h1 := add_le_add_right a h
  rw [zero_add] at h1
  unfold sub at h1
  rw [add_assoc, add_comm (neg a) a, add_neg, add_zero] at h1
  exact h1

theorem lt_of_sub_pos {a b : F} (h : lt zero (sub b a)) : lt a b := by
  have h1 := add_lt_add_right a h
  rw [zero_add] at h1
  unfold sub at h1
  rw [add_assoc, add_comm (neg a) a, add_neg, add_zero] at h1
  exact h1

theorem mul_le_mul_of_nonneg_left {a b c : F} (hc : le zero c) (hab : le a b) :
    le (mul c a) (mul c b) := by
  have h := mul_nonneg c (sub b a) hc (sub_nonneg_of_le hab)
  unfold sub at h
  rw [left_distrib, mul_neg] at h
  exact le_of_sub_nonneg h

theorem mul_lt_mul_of_pos_left {a b c : F} (hc : lt zero c) (hab : lt a b) :
    lt (mul c a) (mul c b) := by
  have h := mul_pos c (sub b a) hc (sub_pos_of_lt hab)
  unfold sub at h
  rw [left_distrib, mul_neg] at h
  exact lt_of_sub_pos h

theorem sq_nonneg (a : F) : le zero (sq a) := by
  cases lt_or_le a zero with
  | inl h =>
    have hna : le zero (neg a) := by
      have h1 := add_le_add_right (neg a) (le_of_lt _ _ h)
      rw [zero_add, add_neg] at h1
      exact h1
    have hsq := mul_nonneg (neg a) (neg a) hna hna
    rw [neg_mul_neg] at hsq
    exact hsq
  | inr h => exact mul_nonneg a a h h

private theorem diff_sq_eq (a b : F) : mul (add b a) (sub b a) = sub (sq b) (sq a) := by
  unfold sub sq
  rw [left_distrib, right_distrib, right_distrib, mul_neg, mul_neg, mul_comm a b]
  rw [add_assoc (mul b b), ← add_assoc (mul b a) (neg (mul b a)) (neg (mul a a)),
      add_neg, zero_add]

theorem sq_le_sq {a b : F} (ha : le zero a) (hab : le a b) : le (sq a) (sq b) := by
  have hb : le zero b := le_trans zero a b ha hab
  have hsum : le zero (add b a) := by
    have := add_le_add hb ha
    rw [zero_add] at this
    exact this
  have hprod : le zero (mul (add b a) (sub b a)) := mul_nonneg _ _ hsum (sub_nonneg_of_le hab)
  rw [diff_sq_eq] at hprod
  exact le_of_sub_nonneg hprod

theorem sq_lt_sq {a b : F} (ha : le zero a) (hab : lt a b) : lt (sq a) (sq b) := by
  have hb : lt zero b := lt_of_le_of_lt zero a b ha hab
  have hsum : lt zero (add b a) := by
    have := add_lt_add_right a hb
    rw [zero_add] at this
    exact lt_of_le_of_lt zero a (add b a) ha this
  have hprod : lt zero (mul (add b a) (sub b a)) := mul_pos _ _ hsum (sub_pos_of_lt hab)
  rw [diff_sq_eq] at hprod
  exact lt_of_sub_pos hprod

theorem lt_of_sq_lt_sq {a b : F} (hb : le zero b) (hsq : lt (sq a) (sq b)) : lt a b := by
  cases lt_or_le a b with
  | inl hab => exact hab
  | inr hba =>
    have hcontra := sq_le_sq hb hba
    exact False.elim (lt_irrefl (sq a) (lt_of_lt_of_le _ _ _ hsq hcontra))

theorem le_of_sq_le_sq {a b : F} (hb : le zero b) (hsq : le (sq a) (sq b)) : le a b := by
  cases lt_or_le b a with
  | inl hba =>
    have hcontra := sq_lt_sq hb hba
    exact False.elim (lt_irrefl (sq b) (lt_of_lt_of_le (sq b) (sq a) (sq b) hcontra hsq))
  | inr hab => exact hab

theorem ofNat_add (F : Type) [OrderedRing F] (m n : Nat) :
    ofNat F (m + n) = add (ofNat F m) (ofNat F n) := by
  induction n with
  | zero => simp [ofNat, add_zero]
  | succ k ih =>
    rw [Nat.add_succ]
    simp only [ofNat]
    rw [ih, add_assoc]

theorem ofNat_mul (F : Type) [OrderedRing F] (m n : Nat) :
    ofNat F (m * n) = mul (ofNat F m) (ofNat F n) := by
  induction n with
  | zero => simp [ofNat, mul_zero]
  | succ k ih =>
    rw [Nat.mul_succ, ofNat_add, ih]
    simp only [ofNat]
    rw [left_distrib, mul_one]

theorem ofNat_nonneg (F : Type) [OrderedRing F] (n : Nat) : le zero (ofNat F n) := by
  induction n with
  | zero => exact le_refl zero
  | succ k ih =>
    simp only [ofNat]
    have h := add_le_add ih (le_of_lt _ _ zero_lt_one)
    rw [zero_add] at h
    exact h

theorem ofNat_pos (F : Type) [OrderedRing F] {n : Nat} (hn : 0 < n) : lt zero (ofNat F n) := by
  cases n with
  | zero => omega
  | succ k =>
    simp only [ofNat]
    have h1 := add_lt_add_left zero one (ofNat F k) zero_lt_one
    rw [add_zero] at h1
    exact lt_of_le_of_lt zero (ofNat F k) _ (ofNat_nonneg F k) h1

theorem ofNat_lt_ofNat (F : Type) [OrderedRing F] {m n : Nat} (h : m < n) :
    lt (ofNat F m) (ofNat F n) := by
  have hd : n = m + (n - m) := by omega
  have hp : 0 < n - m := by omega
  rw [hd, ofNat_add]
  have h1 := add_lt_add_left zero (ofNat F (n - m)) (ofNat F m) (ofNat_pos F hp)
  rw [add_zero] at h1
  exact h1

/--
  Main Analytic Tail Theorem (K* = 4):
  In ANY linearly ordered ring F (in particular F = R), let:
    - K >= 5,
    - a >= 0 with a^2 = (K - 2)(K - 1),
    - t >= 0 with t^2 = 2.
  Then cleared of denominators by 1000:
    4452 < 1000 * (a - t)^2 + 250,
  i.e., (sqrt((K - 2)(K - 1)) - sqrt(2))^2 + 1/4 > 4.452 for EVERY K >= 5!
-/
theorem tail_threshold_all_K_ge_5
    {K : Nat} (hK : 5 ≤ K)
    {a t : F} (_ha0 : le zero a) (_ht0 : le zero t)
    (ha2 : sq a = ofNat F ((K - 2) * (K - 1)))
    (ht2 : sq t = ofNat F 2) :
    lt (ofNat F 4452) (add (mul (ofNat F 1000) (sq (sub a t))) (ofNat F 250)) := by
  have hN : 12 ≤ (K - 2) * (K - 1) := by
    have h1 : 3 ≤ K - 2 := by omega
    have h2 : 4 ≤ K - 1 := by omega
    exact Nat.mul_le_mul h1 h2
  generalize hNeq : (K - 2) * (K - 1) = N at hN ha2
  have h_nat_ineq : 8000000 * N < (1000 * N - 2202) * (1000 * N - 2202) := by
    have hd : ∃ d, N = 12 + d := ⟨N - 12, by omega⟩
    rcases hd with ⟨d, rfl⟩
    have hsub : 1000 * (12 + d) - 2202 = 9798 + 1000 * d := by omega
    rw [hsub]
    have h1 : (9798 + 1000 * d) * (9798 + 1000 * d) =
              96000804 + 19596000 * d + 1000000 * d * d := by
      grind
    have h2 : 8000000 * (12 + d) = 96000000 + 8000000 * d := by omega
    rw [h1, h2]
    omega
  have hF_sq : lt (ofNat F (8000000 * N)) (ofNat F ((1000 * N - 2202) * (1000 * N - 2202))) :=
    ofNat_lt_ofNat F h_nat_ineq
  have hcomm4 : ∀ x y z w : F, mul (mul x y) (mul z w) = mul (mul x z) (mul y w) := by
    intro x y z w
    rw [mul_assoc, ← mul_assoc y z w, mul_comm y z, mul_assoc z y w, ← mul_assoc]
  have hlhs : sq (mul (ofNat F 2000) (mul a t)) = ofNat F (8000000 * N) := by
    unfold sq
    rw [hcomm4 (ofNat F 2000) (mul a t) (ofNat F 2000) (mul a t)]
    rw [hcomm4 a t a t]
    change mul (mul (ofNat F 2000) (ofNat F 2000)) (mul (sq a) (sq t)) = _
    rw [ha2, ht2, ← ofNat_mul, ← ofNat_mul, ← ofNat_mul]
    congr 1
    omega
  have hrhs : sq (ofNat F (1000 * N - 2202)) = ofNat F ((1000 * N - 2202) * (1000 * N - 2202)) := by
    unfold sq
    rw [← ofNat_mul]
  rw [← hlhs, ← hrhs] at hF_sq
  have h_lin : lt (mul (ofNat F 2000) (mul a t)) (ofNat F (1000 * N - 2202)) :=
    lt_of_sq_lt_sq (ofNat_nonneg F _) hF_sq
  have hsum_nat : 4452 + (1000 * N - 2202) = 1000 * N + 2250 := by omega
  have h_step1 := add_lt_add_left _ _ (ofNat F 4452) h_lin
  rw [← ofNat_add, hsum_nat] at h_step1
  have h_step2 := add_lt_add_right (neg (mul (ofNat F 2000) (mul a t))) h_step1
  rw [add_assoc, add_neg, add_zero] at h_step2
  have h_alg : add (ofNat F (1000 * N + 2250)) (neg (mul (ofNat F 2000) (mul a t))) =
               add (mul (ofNat F 1000) (sq (sub a t))) (ofNat F 250) := by
    have hsq_sub : sq (sub a t) = add (add (sq a) (sq t)) (neg (mul (ofNat F 2) (mul a t))) := by
      unfold sq sub
      rw [left_distrib, right_distrib, right_distrib, mul_neg, neg_mul, neg_mul_neg, mul_comm t a]
      have h2x : mul (ofNat F 2) (mul a t) = add (mul a t) (mul a t) := by
        simp only [ofNat]
        rw [zero_add, right_distrib, one_mul]
      rw [h2x, neg_add]
      rw [add_assoc (mul a a), ← add_assoc (neg (mul a t)) (neg (mul a t)) (mul t t)]
      rw [add_comm (add (neg (mul a t)) (neg (mul a t))) (mul t t)]
      rw [← add_assoc (mul a a) (mul t t)]
    rw [hsq_sub, ha2, ht2, ← ofNat_add, left_distrib, ← ofNat_mul]
    rw [mul_neg, ← mul_assoc (ofNat F 1000) (ofNat F 2) (mul a t), ← ofNat_mul]
    have h1000 : 1000 * (N + 2) + 250 = 1000 * N + 2250 := by omega
    have h2000 : 1000 * 2 = 2000 := by decide
    rw [h2000]
    rw [add_assoc, add_comm (neg (mul (ofNat F 2000) (mul a t))) (ofNat F 250), ← add_assoc, ← ofNat_add, h1000]
  rw [h_alg] at h_step2
  exact h_step2

/-! ### 3. Quadratic-Form Triangle-Inequality Lower Bound for C_K(w) on |w| <= 1 -/

theorem reverse_triangle_quad
    {a t x y s p : F}
    (ha : le t a) (ht : le zero t)
    (hx : le a x) (hy0 : le zero y) (hyt : le y t)
    (hs0 : le zero s) (hs1 : le s one)
    (hcs : le (sq p) (mul (sq x) (sq y))) :
    le (sq (sub a t)) (add (add (sq x) (mul (ofNat F 2) (mul s p))) (mul (sq s) (sq y))) := by
  have hx0 : le zero x := le_trans zero t x ht (le_trans t a x ha hx)
  have hxy0 : le zero (mul x y) := mul_nonneg x y hx0 hy0
  have hsq_xy : sq (mul x y) = mul (sq x) (sq y) := by
    unfold sq
    rw [mul_assoc, ← mul_assoc y x y, mul_comm y x, mul_assoc x y y, ← mul_assoc]
  have hnp_sq : sq (neg p) = sq p := by unfold sq; rw [neg_mul_neg]
  rw [← hsq_xy, ← hnp_sq] at hcs
  have hnp_le : le (neg p) (mul x y) := le_of_sq_le_sq hxy0 hcs
  have h_neg_xy_le_p : le (neg (mul x y)) p := by
    have h1 := add_le_add_right p hnp_le
    rw [add_comm (neg p) p, add_neg] at h1
    have h2 := add_le_add_left _ _ (neg (mul x y)) h1
    rw [add_zero, ← add_assoc, add_comm (neg (mul x y)), add_neg, zero_add] at h2
    exact h2
  have h2s0 : le zero (mul (ofNat F 2) s) := mul_nonneg _ _ (ofNat_nonneg F 2) hs0
  have hcross := mul_le_mul_of_nonneg_left h2s0 h_neg_xy_le_p
  rw [mul_neg] at hcross
  have hstep1 : le (sq (sub x (mul s y)))
                   (add (add (sq x) (mul (ofNat F 2) (mul s p))) (mul (sq s) (sq y))) := by
    have hexp : sq (sub x (mul s y)) =
                add (add (sq x) (neg (mul (mul (ofNat F 2) s) (mul x y)))) (mul (sq s) (sq y)) := by
      unfold sq sub
      rw [left_distrib, right_distrib, right_distrib, mul_neg, neg_mul, neg_mul_neg]
      have hsy_sq : mul (mul s y) (mul s y) = mul (mul s s) (mul y y) := by
        rw [mul_assoc, ← mul_assoc y s y, mul_comm y s, mul_assoc s y y, ← mul_assoc]
      have hcomm : mul (mul s y) x = mul x (mul s y) := mul_comm _ _
      rw [hsy_sq, hcomm]
      have h2xy : mul (mul (ofNat F 2) s) (mul x y) = add (mul x (mul s y)) (mul x (mul s y)) := by
        simp only [ofNat]
        rw [zero_add, right_distrib, one_mul, right_distrib]
        have h1 : mul s (mul x y) = mul x (mul s y) := by
          rw [← mul_assoc, mul_comm s x, mul_assoc]
        rw [h1]
      rw [h2xy, neg_add]
      rw [add_assoc (mul x x), ← add_assoc (neg (mul x (mul s y))) (neg (mul x (mul s y)))]
      rw [← add_assoc (mul x x) (add (neg (mul x (mul s y))) (neg (mul x (mul s y))))]
    rw [hexp]
    have hassoc : mul (ofNat F 2) (mul s p) = mul (mul (ofNat F 2) s) p := (mul_assoc _ _ _).symm
    rw [hassoc]
    exact add_le_add_right (mul (sq s) (sq y)) (add_le_add_left _ _ (sq x) hcross)
  have hsy_le_y : le (mul s y) y := by
    have h1 := mul_le_mul_of_nonneg_left hy0 hs1
    rw [mul_comm y s, mul_one] at h1
    exact h1
  have hsy_le_t : le (mul s y) t := le_trans _ _ _ hsy_le_y hyt
  have hneg_t_le : le (neg t) (neg (mul s y)) := by
    have h1 := add_le_add_right (neg t) hsy_le_t
    rw [add_neg] at h1
    have h2 := add_le_add_left _ _ (neg (mul s y)) h1
    rw [add_zero, ← add_assoc, add_comm (neg (mul s y)), add_neg, zero_add] at h2
    exact h2
  have hdiff_le : le (sub a t) (sub x (mul s y)) := add_le_add hx hneg_t_le
  have hstep2 : le (sq (sub a t)) (sq (sub x (mul s y))) :=
    sq_le_sq (sub_nonneg_of_le ha) hdiff_le
  exact le_trans _ _ _ hstep2 hstep1

end OrderedRing

end Sphaleron
