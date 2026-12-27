/-
  Sphaleron/Algebra.lean

  Exact algebraic verification of:
    1. SU(2)_L x SU(2)_R internal Lie algebra (2*T^a, 2*R^a).
    2. Gauge-fixing Higgs potential identity.
    3. Exact custodial vacuum cancellation and vacuum covariant constancy of
       chi_inf = omega - 2 (omega . n) n.
    4. Exact spectral bound ||T_perp||^2 = 2.
    5. Exact grand-spin / parity block dimensions.
    6. Exact algebraic orthogonality Q^T Q = I and diagonalization
       Q^T C_K(1) Q = diag(L_i (L_i + 1)) over Z[sqrt(2), sqrt(3)] for all
       five ODE blocks (K=0 even/odd, K=1 even/odd, K=2 even).
    7. Exact K = 1 odd 5-block translation zero-mode differential identity.

  Zero external dependencies; zero sorry; zero custom axioms.
-/

namespace Sphaleron

/-! ### 1. Exact 4x4 Integer-Scaled SU(2)_L x SU(2)_R Generators (2*T^a, 2*R^a) -/

abbrev Mat4 := Fin 4 → Fin 4 → Int

def mat4Mul (A B : Mat4) : Mat4 :=
  fun i j =>
    A i 0 * B 0 j + A i 1 * B 1 j + A i 2 * B 2 j + A i 3 * B 3 j

def mat4Add (A B : Mat4) : Mat4 := fun i j => A i j + B i j
def mat4Sub (A B : Mat4) : Mat4 := fun i j => A i j - B i j
def mat4Scale (c : Int) (A : Mat4) : Mat4 := fun i j => c * A i j
def mat4Trans (A : Mat4) : Mat4 := fun i j => A j i
def mat4Neg (A : Mat4) : Mat4 := fun i j => -A i j
def mat4Comm (A B : Mat4) : Mat4 := mat4Sub (mat4Mul A B) (mat4Mul B A)

def mat4Eq (A B : Mat4) : Prop := ∀ i j : Fin 4, A i j = B i j

instance (A B : Mat4) : Decidable (mat4Eq A B) :=
  inferInstanceAs (Decidable (∀ i j : Fin 4, A i j = B i j))

/-- 2 * T^a (left multiplication by -i tau^a on quaternion basis (1, i tau_1, i tau_2, i tau_3)). -/
def twoT : Fin 3 → Mat4
  | 0 => fun i j => match i.val, j.val with
      | 0, 1 => 1  | 1, 0 => -1 | 2, 3 => -1 | 3, 2 => 1  | _, _ => 0
  | 1 => fun i j => match i.val, j.val with
      | 0, 2 => 1  | 2, 0 => -1 | 3, 1 => -1 | 1, 3 => 1  | _, _ => 0
  | 2 => fun i j => match i.val, j.val with
      | 0, 3 => 1  | 3, 0 => -1 | 1, 2 => -1 | 2, 1 => 1  | _, _ => 0

/-- 2 * R^a (right custodial SU(2) generators). -/
def twoR : Fin 3 → Mat4
  | 0 => fun i j => match i.val, j.val with
      | 0, 1 => -1 | 1, 0 => 1  | 2, 3 => -1 | 3, 2 => 1  | _, _ => 0
  | 1 => fun i j => match i.val, j.val with
      | 0, 2 => -1 | 2, 0 => 1  | 3, 1 => -1 | 1, 3 => 1  | _, _ => 0
  | 2 => fun i j => match i.val, j.val with
      | 0, 3 => -1 | 3, 0 => 1  | 1, 2 => -1 | 2, 1 => 1  | _, _ => 0

theorem twoT_skew : ∀ a : Fin 3, mat4Eq (mat4Trans (twoT a)) (mat4Neg (twoT a)) := by
  decide

theorem twoR_skew : ∀ a : Fin 3, mat4Eq (mat4Trans (twoR a)) (mat4Neg (twoR a)) := by
  decide

/-- [2 T^0, 2 T^1] = 2 * (2 T^2), i.e., [T^1, T^2] = T^3. -/
theorem comm_twoT_01 : mat4Eq (mat4Comm (twoT 0) (twoT 1)) (mat4Scale 2 (twoT 2)) := by
  decide

theorem comm_twoT_12 : mat4Eq (mat4Comm (twoT 1) (twoT 2)) (mat4Scale 2 (twoT 0)) := by
  decide

theorem comm_twoT_20 : mat4Eq (mat4Comm (twoT 2) (twoT 0)) (mat4Scale 2 (twoT 1)) := by
  decide

theorem comm_twoR_01 : mat4Eq (mat4Comm (twoR 0) (twoR 1)) (mat4Scale 2 (twoR 2)) := by
  decide

theorem comm_twoR_12 : mat4Eq (mat4Comm (twoR 1) (twoR 2)) (mat4Scale 2 (twoR 0)) := by
  decide

theorem comm_twoR_20 : mat4Eq (mat4Comm (twoR 2) (twoR 0)) (mat4Scale 2 (twoR 1)) := by
  decide

/-- Left gauge generators and right custodial generators commute identically. -/
theorem comm_twoT_twoR : ∀ a b : Fin 3, mat4Eq (mat4Comm (twoT a) (twoR b)) (fun _ _ => 0) := by
  decide

/-! ### 2. Exact Gauge-Fixing Higgs Potential Identity -/

/--
  For any phi, eta in Z^4 (hence over any commutative ring by polynomial identity),
    sum_{a=1}^3 (phi^T (2 T^a) eta)^2 = |phi|^2 |eta|^2 - (phi^T eta)^2.
  Dividing by 4 gives sum_a (phi^T T^a eta)^2 = (1/4) (|phi|^2 |eta|^2 - (phi^T eta)^2),
  which yields the exact Higgs mass/Goldstone potential in background gauge.
-/
theorem higgs_gf_identity (p0 p1 p2 p3 e0 e1 e2 e3 : Int) :
    let t0 := p0 * e1 - p1 * e0 - p2 * e3 + p3 * e2
    let t1 := p0 * e2 - p2 * e0 - p3 * e1 + p1 * e3
    let t2 := p0 * e3 - p3 * e0 - p1 * e2 + p2 * e1
    t0 * t0 + t1 * t1 + t2 * t2 =
      (p0 * p0 + p1 * p1 + p2 * p2 + p3 * p3) * (e0 * e0 + e1 * e1 + e2 * e2 + e3 * e3)
      - (p0 * e0 + p1 * e1 + p2 * e2 + p3 * e3) * (p0 * e0 + p1 * e1 + p2 * e2 + p3 * e3) := by
  grind

/-! ### 2b. Exact Custodial Vacuum Cancellation for chi_inf = omega - 2(omega . n) n -/

def mat4Vec (A : Mat4) (v : Fin 4 → Int) : Fin 4 → Int :=
  fun i => A i 0 * v 0 + A i 1 * v 1 + A i 2 * v 2 + A i 3 * v 3

/--
  For every omega = (w1, w2, w3) and n = (n1, n2, n3), with homogenized
  chi_inf = |n|^2 omega - 2 (omega . n) n and hedgehog Higgs direction v = (0, n1, n2, n3),
    |n|^2 * (omega . (2 R)) v = (chi_inf . (2 T)) v
  identically componentwise. In particular, on the unit sphere |n|^2 = 1,
    omega^a R^a n - chi_inf^a T^a n = 0 identically!
-/
theorem custodial_vac_cancel (w1 w2 w3 n1 n2 n3 : Int) :
    let nsq := n1 * n1 + n2 * n2 + n3 * n3
    let dot := w1 * n1 + w2 * n2 + w3 * n3
    let c1 := nsq * w1 - 2 * dot * n1
    let c2 := nsq * w2 - 2 * dot * n2
    let c3 := nsq * w3 - 2 * dot * n3
    let v : Fin 4 → Int := fun i => match i.val with | 0 => 0 | 1 => n1 | 2 => n2 | _ => n3
    ∀ i : Fin 4,
      nsq * (w1 * mat4Vec (twoR 0) v i + w2 * mat4Vec (twoR 1) v i + w3 * mat4Vec (twoR 2) v i) =
        c1 * mat4Vec (twoT 0) v i + c2 * mat4Vec (twoT 1) v i + c3 * mat4Vec (twoT 2) v i := by
  intro nsq dot c1 c2 c3 v i
  match i with
  | ⟨0, _⟩ => dsimp [nsq, dot, c1, c2, c3, v, mat4Vec, twoR, twoT]; grind
  | ⟨1, _⟩ => dsimp [nsq, dot, c1, c2, c3, v, mat4Vec, twoR, twoT]; grind
  | ⟨2, _⟩ => dsimp [nsq, dot, c1, c2, c3, v, mat4Vec, twoR, twoT]; grind
  | ⟨3, _⟩ => dsimp [nsq, dot, c1, c2, c3, v, mat4Vec, twoR, twoT]; grind

/--
  Vacuum covariant constancy D_i^{vac} chi_inf = 0 for chi_inf = omega - 2(omega . n) n
  and A_i^{vac} = (2/r) (e_i x n):
  On |n|^2 = 1, r * d_i chi_inf^a = -2 (omega_i n_a + (omega.n) delta_{ia} - 2 (omega.n) n_i n_a)
  and r * (A_i^{vac} x chi_inf)^a = 2 ((e_i x n) x (omega - 2(omega.n)n))^a.
  Homogenized by |n|^2, the exact sum vanishes identically for all i, a in {1, 2, 3}.
-/
theorem custodial_cov_deriv_vac (w1 w2 w3 n1 n2 n3 : Int) :
    let nsq := n1 * n1 + n2 * n2 + n3 * n3
    let dot := w1 * n1 + w2 * n2 + w3 * n3
    let c1 := nsq * w1 - 2 * dot * n1
    let c2 := nsq * w2 - 2 * dot * n2
    let c3 := nsq * w3 - 2 * dot * n3
    -- A_i^{vac} = (2/r)(e_i x n):
    --   i=1: (0, -n3, n2), i=2: (n3, 0, -n1), i=3: (-n2, n1, 0)
    -- Partial derivative term (scaled by r * nsq / 2): -(nsq * (w_i n_a + dot delta_{ia}) - 2 dot n_i n_a)
    -- Commutator term (scaled by r * nsq / 2): ((e_i x n) x c)_a
    let p11 := -(nsq * (w1 * n1 + dot) - 2 * dot * n1 * n1) + ((-n3) * c3 - n2 * c2)
    let p12 := -(nsq * (w1 * n2)       - 2 * dot * n1 * n2) + (n2 * c1 - 0 * c3)
    let p13 := -(nsq * (w1 * n3)       - 2 * dot * n1 * n3) + (0 * c2 - (-n3) * c1)
    let p21 := -(nsq * (w2 * n1)       - 2 * dot * n2 * n1) + (0 * c3 - (-n1) * c2)
    let p22 := -(nsq * (w2 * n2 + dot) - 2 * dot * n2 * n2) + ((-n1) * c1 - n3 * c3)
    let p23 := -(nsq * (w2 * n3)       - 2 * dot * n2 * n3) + (n3 * c2 - 0 * c1)
    let p31 := -(nsq * (w3 * n1)       - 2 * dot * n3 * n1) + (n1 * c3 - 0 * c2)
    let p32 := -(nsq * (w3 * n2)       - 2 * dot * n3 * n2) + (0 * c1 - (-n2) * c3)
    let p33 := -(nsq * (w3 * n3 + dot) - 2 * dot * n3 * n3) + ((-n2) * c2 - n1 * c1)
    p11 = 0 ∧ p12 = 0 ∧ p13 = 0 ∧ p21 = 0 ∧ p22 = 0 ∧ p23 = 0 ∧ p31 = 0 ∧ p32 = 0 ∧ p33 = 0 := by
  refine ⟨by grind, by grind, by grind, by grind, by grind, by grind, by grind, by grind, by grind⟩

/-! ### 3. Exact Spectral Bound ||T_perp||^2 = 2 -/

def id4 : Mat4 := fun i j => if i = j then 1 else 0

theorem higgs_Tperp_sq_eq_half :
    mat4Eq (mat4Neg (mat4Add (mat4Mul (twoT 0) (twoT 0)) (mat4Mul (twoT 1) (twoT 1))))
           (mat4Scale 2 id4) := by
  decide

private theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  cases Int.le_total 0 x with
  | inl h => exact Int.mul_nonneg h h
  | inr h =>
    have hn : 0 ≤ -x := by omega
    have h2 : 0 ≤ (-x) * (-x) := Int.mul_nonneg hn hn
    have h3 : (-x) * (-x) = x * x := by grind
    omega

theorem gauge_Tperp_le_two (v0 v1 v2 : Int) :
    v0 * v0 + v1 * v1 + 2 * (v2 * v2) ≤ 2 * (v0 * v0 + v1 * v1 + v2 * v2) := by
  have h0 : 0 ≤ v0 * v0 := int_sq_nonneg v0
  have h1 : 0 ≤ v1 * v1 := int_sq_nonneg v1
  omega

theorem gauge_Tperp_attains_two :
    (0 : Int) * 0 + 0 * 0 + 2 * (1 * 1) = 2 * (0 * 0 + 0 * 0 + 1 * 1) := by
  decide

/-! ### 4. Exact Grand-Spin and Parity Block Dimensions -/

def evenDim (K : Nat) : Nat :=
  match K with
  | 0 => 3
  | 1 => 6
  | _ => 7

def oddDim (K : Nat) : Nat :=
  match K with
  | 0 => 2
  | 1 => 5
  | _ => 6

def totalDim (K : Nat) : Nat :=
  match K with
  | 0 => 5
  | 1 => 11
  | _ => 13

theorem block_dims_sum (K : Nat) : evenDim K + oddDim K = totalDim K := by
  cases K with
  | zero => rfl
  | succ K1 =>
    cases K1 with
    | zero => rfl
    | succ _ => rfl

theorem max_block_dim_le_seven (K : Nat) : evenDim K ≤ 7 ∧ oddDim K ≤ 7 := by
  cases K with
  | zero => exact ⟨by decide, by decide⟩
  | succ K1 =>
    cases K1 with
    | zero => exact ⟨by decide, by decide⟩
    | succ _ => exact ⟨Nat.le_refl 7, by simp [oddDim]⟩

/-- Minimum orbital angular momentum L at w = +-1 is K - 2 for all K >= 2. -/
def minL (K : Nat) : Nat := K - 2

theorem minL_casimir_ge_12 {K : Nat} (hK : 5 ≤ K) : 12 ≤ minL K * (minL K + 1) := by
  have h1 : 3 ≤ K - 2 := by omega
  have h2 : 4 ≤ K - 2 + 1 := by omega
  exact Nat.mul_le_mul h1 h2

/-! ### 5. Exact Algebraic Orthogonality & L-Diagonalization of Q_{K,+-} over Z[sqrt(2), sqrt(3)] -/

/-- Exact ring Z[sqrt(2), sqrt(3)] representing a + b*sqrt(2) + c*sqrt(3) + d*sqrt(6). -/
structure Q23 where
  a : Int
  b : Int
  c : Int
  d : Int
  deriving DecidableEq

namespace Q23

def zero : Q23 := ⟨0, 0, 0, 0⟩
def ofInt (n : Int) : Q23 := ⟨n, 0, 0, 0⟩
def s2 (n : Int) : Q23 := ⟨0, n, 0, 0⟩
def s3 (n : Int) : Q23 := ⟨0, 0, n, 0⟩
def s6 (n : Int) : Q23 := ⟨0, 0, 0, n⟩

def add (x y : Q23) : Q23 := ⟨x.a + y.a, x.b + y.b, x.c + y.c, x.d + y.d⟩

def mul (x y : Q23) : Q23 :=
  ⟨ x.a * y.a + 2 * x.b * y.b + 3 * x.c * y.c + 6 * x.d * y.d,
    x.a * y.b + x.b * y.a + 3 * x.c * y.d + 3 * x.d * y.c,
    x.a * y.c + 2 * x.b * y.d + x.c * y.a + 2 * x.d * y.b,
    x.a * y.d + x.b * y.c + x.c * y.b + x.d * y.a ⟩

def sumFin {n : Nat} (f : Fin n → Q23) : Q23 :=
  (List.finRange n).foldl (fun acc i => add acc (f i)) zero

def qtqEq {n : Nat} (Q : Fin n → Fin n → Q23) (norms : Fin n → Int) : Prop :=
  ∀ i j : Fin n,
    sumFin (fun k => mul (Q k i) (Q k j)) = if i = j then ofInt (norms i) else zero

def qtcqEq {n : Nat} (Q C : Fin n → Fin n → Q23) (norms Ls : Fin n → Int) : Prop :=
  ∀ i j : Fin n,
    sumFin (fun k => mul (Q k i) (sumFin (fun m => mul (C k m) (Q m j)))) =
      if i = j then ofInt (norms i * Ls i * (Ls i + 1)) else zero

instance {n : Nat} (Q : Fin n → Fin n → Q23) (norms : Fin n → Int) : Decidable (qtqEq Q norms) := by
  unfold qtqEq; infer_instance

instance {n : Nat} (Q C : Fin n → Fin n → Q23) (norms Ls : Fin n → Int) :
    Decidable (qtcqEq Q C norms Ls) := by
  unfold qtcqEq; infer_instance

end Q23

/-- Unnormalized Q and exact C_K(1) = A0 + A1 + A2 for K = 0 even (n = 3, L = 0, 0, 2). -/
def C_k0e : Fin 3 → Fin 3 → Q23 := fun i j =>
  match i.val, j.val with
  | 0, 0 => Q23.ofInt 4 | 1, 1 => Q23.ofInt 2 | 2, 2 => Q23.zero
  | 0, 1 => Q23.s2 2    | 1, 0 => Q23.s2 2
  | _, _ => Q23.zero

def Q_k0e : Fin 3 → Fin 3 → Q23 := fun i j =>
  match i.val, j.val with
  | 2, 0 => Q23.ofInt 1
  | 0, 1 => Q23.ofInt (-1) | 1, 1 => Q23.s2 1
  | 0, 2 => Q23.s2 1       | 1, 2 => Q23.ofInt 1
  | _, _ => Q23.zero

theorem Q_k0e_exact :
    Q23.qtqEq Q_k0e (fun i => match i.val with | 0 => 1 | 1 => 3 | _ => 3) ∧
    Q23.qtcqEq Q_k0e C_k0e
      (fun i => match i.val with | 0 => 1 | 1 => 3 | _ => 3)
      (fun i => match i.val with | 0 => 0 | 1 => 0 | _ => 2) := by
  decide

/-- Exact C_K(1) = diag(2, 2) for K = 0 odd (n = 2, L = 1, 1, Q = I). -/
def C_k0o : Fin 2 → Fin 2 → Q23 := fun i j =>
  if i = j then Q23.ofInt 2 else Q23.zero

def Q_k0o : Fin 2 → Fin 2 → Q23 := fun i j =>
  if i = j then Q23.ofInt 1 else Q23.zero

theorem Q_k0o_exact :
    Q23.qtqEq Q_k0o (fun _ => 1) ∧
    Q23.qtcqEq Q_k0o C_k0o (fun _ => 1) (fun _ => 1) := by
  decide

/-- Unnormalized Q and exact C_K(1) for K = 1 even (n = 6, L = 1, 1, 1, 1, 1, 3). -/
def C_k1e : Fin 6 → Fin 6 → Q23 := fun i j =>
  match i.val, j.val with
  | 0, 0 => Q23.ofInt 6  | 1, 1 => Q23.ofInt 4 | 2, 2 => Q23.ofInt 2
  | 3, 3 => Q23.ofInt 4  | 4, 4 => Q23.ofInt 4 | 5, 5 => Q23.ofInt 2
  | 0, 1 => Q23.s2 2     | 1, 0 => Q23.s2 2
  | 0, 3 => Q23.s2 (-2)  | 3, 0 => Q23.s2 (-2)
  | 0, 4 => Q23.s2 (-2)  | 4, 0 => Q23.s2 (-2)
  | 1, 3 => Q23.ofInt (-2) | 3, 1 => Q23.ofInt (-2)
  | 1, 4 => Q23.ofInt (-2) | 4, 1 => Q23.ofInt (-2)
  | 3, 4 => Q23.ofInt 2    | 4, 3 => Q23.ofInt 2
  | _, _ => Q23.zero

def Q_k1e : Fin 6 → Fin 6 → Q23 := fun i j =>
  match i.val, j.val with
  | 2, 0 => Q23.ofInt 1
  | 5, 1 => Q23.ofInt 1
  | 3, 2 => Q23.ofInt 1    | 4, 2 => Q23.ofInt (-1)
  | 1, 3 => Q23.ofInt 2    | 3, 3 => Q23.ofInt 1    | 4, 3 => Q23.ofInt 1
  | 0, 4 => Q23.ofInt (-3) | 1, 4 => Q23.s2 1       | 3, 4 => Q23.s2 (-1) | 4, 4 => Q23.s2 (-1)
  | 0, 5 => Q23.s2 1       | 1, 5 => Q23.ofInt 1    | 3, 5 => Q23.ofInt (-1) | 4, 5 => Q23.ofInt (-1)
  | _, _ => Q23.zero

theorem Q_k1e_exact :
    Q23.qtqEq Q_k1e (fun i => match i.val with | 0 => 1 | 1 => 1 | 2 => 2 | 3 => 6 | 4 => 15 | _ => 5) ∧
    Q23.qtcqEq Q_k1e C_k1e
      (fun i => match i.val with | 0 => 1 | 1 => 1 | 2 => 2 | 3 => 6 | 4 => 15 | _ => 5)
      (fun i => match i.val with | 5 => 3 | _ => 1) := by
  decide

/-- Unnormalized Q and exact C_K(1) for K = 1 odd (n = 5, L = 0, 0, 2, 2, 2). -/
def C_k1o : Fin 5 → Fin 5 → Q23 := fun i j =>
  match i.val, j.val with
  | 0, 0 => Q23.ofInt 4    | 1, 1 => Q23.ofInt 4
  | 2, 2 => Q23.ofInt 4    | 3, 3 => Q23.ofInt 4 | 4, 4 => Q23.ofInt 2
  | 0, 2 => Q23.ofInt (-2) | 2, 0 => Q23.ofInt (-2)
  | 0, 3 => Q23.ofInt 2    | 3, 0 => Q23.ofInt 2
  | 1, 4 => Q23.s2 (-2)    | 4, 1 => Q23.s2 (-2)
  | 2, 3 => Q23.ofInt 2    | 3, 2 => Q23.ofInt 2
  | _, _ => Q23.zero

def Q_k1o : Fin 5 → Fin 5 → Q23 := fun i j =>
  match i.val, j.val with
  | 0, 0 => Q23.ofInt 1 | 2, 0 => Q23.ofInt 1    | 3, 0 => Q23.ofInt (-1)
  | 1, 1 => Q23.ofInt 1 | 4, 1 => Q23.s2 1
  | 0, 2 => Q23.ofInt 1 | 2, 2 => Q23.ofInt (-1)
  | 0, 3 => Q23.ofInt 1 | 2, 3 => Q23.ofInt 1    | 3, 3 => Q23.ofInt 2
  | 1, 4 => Q23.s2 1    | 4, 4 => Q23.ofInt (-1)
  | _, _ => Q23.zero

theorem Q_k1o_exact :
    Q23.qtqEq Q_k1o (fun i => match i.val with | 0 => 3 | 1 => 3 | 2 => 2 | 3 => 6 | _ => 3) ∧
    Q23.qtcqEq Q_k1o C_k1o
      (fun i => match i.val with | 0 => 3 | 1 => 3 | 2 => 2 | 3 => 6 | _ => 3)
      (fun i => match i.val with | 0 => 0 | 1 => 0 | _ => 2) := by
  decide

/-- Unnormalized Q and exact C_K(1) for K = 2 even (n = 7, L = 0, 2, 2, 2, 2, 2, 4). -/
def C_k2e : Fin 7 → Fin 7 → Q23 := fun i j =>
  match i.val, j.val with
  | 0, 0 => Q23.ofInt 10 | 1, 1 => Q23.ofInt 8 | 2, 2 => Q23.ofInt 6
  | 3, 3 => Q23.ofInt 8  | 4, 4 => Q23.ofInt 8 | 5, 5 => Q23.ofInt 6 | 6, 6 => Q23.ofInt 4
  | 0, 1 => Q23.s2 2     | 1, 0 => Q23.s2 2
  | 0, 3 => Q23.s6 (-2)  | 3, 0 => Q23.s6 (-2)
  | 0, 4 => Q23.s6 (-2)  | 4, 0 => Q23.s6 (-2)
  | 1, 3 => Q23.s3 (-2)  | 3, 1 => Q23.s3 (-2)
  | 1, 4 => Q23.s3 (-2)  | 4, 1 => Q23.s3 (-2)
  | 3, 4 => Q23.ofInt 2  | 4, 3 => Q23.ofInt 2
  | 3, 6 => Q23.s2 (-2)  | 6, 3 => Q23.s2 (-2)
  | 4, 6 => Q23.s2 (-2)  | 6, 4 => Q23.s2 (-2)
  | _, _ => Q23.zero

def Q_k2e : Fin 7 → Fin 7 → Q23 := fun i j =>
  match i.val, j.val with
  | 0, 0 => Q23.s6 1     | 1, 0 => Q23.s3 1  | 3, 0 => Q23.ofInt 3    | 4, 0 => Q23.ofInt 3    | 6, 0 => Q23.s2 3
  | 2, 1 => Q23.ofInt 1
  | 5, 2 => Q23.ofInt 1
  | 3, 3 => Q23.ofInt 1  | 4, 3 => Q23.ofInt (-1)
  | 0, 4 => Q23.ofInt 1  | 1, 4 => Q23.s2 (-1)
  | 0, 5 => Q23.s2 2     | 1, 5 => Q23.ofInt 2 | 3, 5 => Q23.s3 1     | 4, 5 => Q23.s3 1       | 6, 5 => Q23.s6 (-2)
  | 0, 6 => Q23.s6 2     | 1, 6 => Q23.s3 2    | 3, 6 => Q23.ofInt (-4) | 4, 6 => Q23.ofInt (-4) | 6, 6 => Q23.s2 1
  | _, _ => Q23.zero

theorem Q_k2e_exact :
    Q23.qtqEq Q_k2e (fun i => match i.val with | 0 => 45 | 1 => 1 | 2 => 1 | 3 => 2 | 4 => 3 | 5 => 42 | _ => 70) ∧
    Q23.qtcqEq Q_k2e C_k2e
      (fun i => match i.val with | 0 => 45 | 1 => 1 | 2 => 1 | 3 => 2 | 4 => 3 | 5 => 42 | _ => 70)
      (fun i => match i.val with | 0 => 0 | 6 => 4 | _ => 2) := by
  decide

/-! ### 6. Exact K = 1 Odd (5-Block) Translation Zero-Mode Differential Identity -/

/--
  Algebraic proof that y_trans(r) = (-w', r h' / sqrt(2), (1 - w^2)/r, w', h(1+w)/2)
  satisfies -y'' + V_{K=1, odd} y = 0 IDENTICALLY for any solution (w, h) of the
  Klinkhamer-Manton radial Euler-Lagrange equations and their first derivatives.
  Here W2 = 4 r^2 w'', H2 = 4 r^2 h'', W3 = 4 r^3 w''', H3 = 4 r^3 h'''
  (with lam4 = 4 * lam). All 5 residual polynomials vanish identically over
  Z[r, w, wp, h, hp, lam4], hence over R for all r > 0.
-/
theorem translation_zero_mode_components (r w wp h hp lam4 : Int) :
    let W2 := -4 * w * (1 - w * w) + r * r * h * h * (1 + w)
    let H2 := -8 * r * hp + 2 * h * (1 + w) * (1 + w) + lam4 * r * r * h * (h * h - 1)
    let W3 := -4 * r * wp * (1 - 3 * w * w) + 8 * w * (1 - w * w)
              + 2 * r * r * r * h * hp * (1 + w) + r * r * r * h * h * wp
    let H3 := 8 * r * hp - 2 * H2 + 2 * r * hp * (1 + w) * (1 + w)
              + 4 * r * h * (1 + w) * wp - 4 * h * (1 + w) * (1 + w)
              + lam4 * r * r * r * hp * (3 * h * h - 1)
    let res0 := W3
      + 4 * r * (1 + 3 * w * w) * (-wp)
      + 4 * (-2 * w) * (1 - w * w)
      + 4 * r * 2 * wp
      + r * r * r * h * h * (-wp)
      - 2 * r * r * r * h * (1 + w) * hp
    let res1 := -(H3 + 2 * H2)
      + (8 + 2 * (1 + w) * (1 + w)) * (r * hp)
      - 4 * (1 + w) * h * (1 + w)
      + lam4 * r * r * (3 * h * h - 1) * (r * hp)
      - 4 * r * h * (1 + w) * (-wp)
    let res2 := -(-2 * r * w * W2 - 8 * r * r * r * wp * wp + 16 * r * r * w * wp + 8 * r * (1 - w * w))
      + 4 * r * r * (-2 * w) * (-wp)
      + 4 * r * (2 + 2 * w * w) * (1 - w * w)
      + 4 * r * r * (2 * w) * wp
      + r * r * r * h * h * (1 - w * w)
      - 8 * r * r * r * wp * wp
      - r * r * r * h * h * (1 + w) * (1 + w)
    let res3 := -W3
      + 4 * r * 2 * (-wp)
      + 4 * (2 * w) * (1 - w * w)
      + 4 * r * (3 + w * w) * wp
      + r * r * r * h * h * wp
      - 8 * r * wp * (1 - w * w)
      + 2 * r * r * r * hp * h * (1 + w)
    let res4 := -(H2 * (1 + w) + 8 * r * r * hp * wp + h * W2)
      - 8 * (1 + w) * (r * hp)
      + (6 + 2 * w * w) * h * (1 + w)
      + r * r * (lam4 * (h * h - 1) + h * h) * h * (1 + w)
      + 8 * r * r * hp * wp
      - 4 * h * (1 + w) * (1 - w * w)
    res0 = 0 ∧ res1 = 0 ∧ res2 = 0 ∧ res3 = 0 ∧ res4 = 0 := by
  refine ⟨by grind, by grind, by grind, by grind, by grind⟩

end Sphaleron
