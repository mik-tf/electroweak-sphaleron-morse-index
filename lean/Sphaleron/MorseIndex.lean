/-
  Sphaleron/MorseIndex.lean

  Formalizes:
    1. Abstract Codimension-1 Index Bound: if a quadratic form q is nonnegative on
       ker(ell) for a single linear functional ell : V -> F, then q cannot be
       strictly negative on any 2D subspace (ind(q) <= 1).
    2. Exact Maslov / Inverse-Riccati Crossing-Form Positivity:
       on ker(T(r*)), the derivative T' = I - T V T satisfies v^T T' v = |v|^2 > 0.
    3. Final Morse Index = 1 & Kernel Dimension = 6 Bookkeeping Theorem:
       combines:
         - Shifted Riccati upper bounds below delta = 0.5 m_W^2 > 0 for ONLY the
           five ODE blocks (K=0 even/odd, K=1 even/odd, K=2 even),
         - Positivity at 0 (negCount + zeroCount = 0, with NO unproved shifted
           assumption below delta!) for K=2 odd, K=3 even/odd, K=4 even/odd
           (pointwise LDL^T) and all K >= 5 (Hardy + c_1 <= 4.452),
         - Lower bounds from the C99 C^1_c Rayleigh quotient in K=0 even and
           analytic nonzero H^1 zero modes in K=1 even and K=1 odd.

  Scope boundary: all analytic PDE/ODE reductions and C99 interval enclosures
  enter explicitly as fields of `CertifiedSphaleronWitness` (zero custom axioms).

  Zero external dependencies; zero sorry; zero custom axioms.
-/

import Sphaleron.Algebra
import Sphaleron.TailBound
import Sphaleron.GhostSplit

namespace Sphaleron

open OrderedRing

/-! ### 1. Abstract Codimension-1 Morse Index <= 1 Theorem -/

theorem codim_one_no_2d_neg_subspace
    {F V : Type} [OrderedRing F]
    (vzero : V) (vadd : V → V → V) (vsmul : F → V → V)
    (q : V → F) (ell : V → F)
    (ell_add : ∀ u v, ell (vadd u v) = add (ell u) (ell v))
    (ell_smul : ∀ c u, ell (vsmul c u) = mul c (ell u))
    (hq_ker : ∀ v, ell v = zero → le zero (q v))
    (u1 u2 : V)
    (hlind : ∀ c1 c2 : F, vadd (vsmul c1 u1) (vsmul c2 u2) = vzero → c1 = zero ∧ c2 = zero)
    (hneg : ∀ c1 c2 : F, vadd (vsmul c1 u1) (vsmul c2 u2) ≠ vzero →
            lt (q (vadd (vsmul c1 u1) (vsmul c2 u2))) zero) :
    False := by
  by_cases h1 : ell u1 = zero
  · have hu1_ne : vadd (vsmul one u1) (vsmul zero u2) ≠ vzero := by
      intro h0
      have ⟨h10, _⟩ := hlind one zero h0
      have hlt := zero_lt_one (F := F)
      rw [h10] at hlt
      exact lt_irrefl zero hlt
    have hq_lt := hneg one zero hu1_ne
    have hell : ell (vadd (vsmul one u1) (vsmul zero u2)) = zero := by
      rw [ell_add, ell_smul, ell_smul, h1, mul_zero, zero_mul, add_zero]
    have hq_ge := hq_ker _ hell
    exact lt_irrefl zero (lt_of_le_of_lt _ _ _ hq_ge hq_lt)
  · let c1 := ell u2
    let c2 := neg (ell u1)
    have hv_ne : vadd (vsmul c1 u1) (vsmul c2 u2) ≠ vzero := by
      intro h0
      have ⟨_, hc20⟩ := hlind c1 c2 h0
      have hu10 : ell u1 = zero := by
        have h := congrArg neg hc20
        rw [neg_neg] at h
        have hneg0 : neg (zero : F) = zero := by
          have := add_neg (zero : F)
          rw [zero_add] at this
          exact this
        rw [hneg0] at h
        exact h
      exact h1 hu10
    have hell : ell (vadd (vsmul c1 u1) (vsmul c2 u2)) = zero := by
      rw [ell_add, ell_smul, ell_smul]
      change add (mul (ell u2) (ell u1)) (mul (neg (ell u1)) (ell u2)) = zero
      rw [neg_mul, mul_comm (ell u2) (ell u1), add_neg]
    have hq_ge := hq_ker _ hell
    have hq_lt := hneg c1 c2 hv_ne
    exact lt_irrefl zero (lt_of_le_of_lt _ _ _ hq_ge hq_lt)

/-! ### 2. Exact Inverse-Riccati Crossing-Form Positivity -/

theorem inverse_riccati_crossing_positive
    {F : Type} [OrderedRing F]
    {n : Nat} (v : Fin n → F) (T V : Fin n → Fin n → F)
    (hT_sym : ∀ i j, T i j = T j i)
    (hker : ∀ i, (List.finRange n).foldl (fun acc j => add acc (mul (T i j) (v j))) zero = zero)
    (hv_pos : lt zero ((List.finRange n).foldl (fun acc i => add acc (sq (v i))) zero)) :
    let Tv : Fin n → F := fun i =>
      (List.finRange n).foldl (fun acc j => add acc (mul (T i j) (v j))) zero
    let quad_TVT : F :=
      (List.finRange n).foldl (fun acc i =>
        add acc (mul (Tv i)
          ((List.finRange n).foldl (fun acc2 j => add acc2 (mul (V i j) (Tv j))) zero))) zero
    let norm2 : F :=
      (List.finRange n).foldl (fun acc i => add acc (sq (v i))) zero
    lt zero (sub norm2 quad_TVT) := by
  intro Tv quad_TVT norm2
  have _ := hT_sym
  have hTv0 : ∀ i, Tv i = zero := hker
  have hfold_zero : ∀ (l : List (Fin n)) (f : Fin n → F), (∀ x, f x = zero) →
      l.foldl (fun acc x => add acc (f x)) zero = zero := by
    intro l f hf
    induction l with
    | nil => rfl
    | cons a tl ih =>
      simp only [List.foldl, hf a, add_zero]
      exact ih
  have hq0 : quad_TVT = zero := by
    apply hfold_zero
    intro i
    rw [hTv0 i, zero_mul]
  rw [hq0]
  unfold sub
  have hneg0 : neg (zero : F) = zero := by
    have := add_neg (zero : F); rw [zero_add] at this; exact this
  rw [hneg0, add_zero]
  exact hv_pos

/-! ### 3. Exact Spectral Sector Bookkeeping: Morse Index = 1 & Kernel Dim = 6 -/

/--
  Per-block non-positive spectral counts:
    - negCount: number of strictly negative eigenvalues (counted with multiplicity)
    - zeroCount: dimension of the kernel (eigenvalue = 0).
  Note: no unproved `belowShift` field is attached to blocks proved positive only at 0!
-/
structure BlockSpectrum where
  negCount : Nat
  zeroCount : Nat

/--
  Shifted spectral certificate below delta > 0 for one of the five ODE blocks:
  records the certified upper bound `belowShift` on eigenvalues strictly below delta
  together with the monotonicity inequality `negCount + zeroCount <= belowShift`.
-/
structure ShiftedBlockBound (B : BlockSpectrum) where
  belowShift : Nat
  sum_le_below : B.negCount + B.zeroCount ≤ belowShift

/--
  Explicit C99/Arb + Analytic Witness for a sphaleron solution at a given rho in [1.4, 1.7].
  Matches the EXACT output of the C99 certifier and analytic proofs:
    - Shifted Riccati bounds (at delta = 0.5 m_W^2 > 0) for ONLY the 5 ODE blocks
      (K=0 even/odd, K=1 even/odd, K=2 even);
    - Strict positivity at 0 (negCount + zeroCount = 0) for K=2 odd, K=3 even/odd,
      K=4 even/odd (pointwise LDL^T) and all K >= 5 (Hardy + c_1 <= 4.452);
    - Lower bounds: 1 negative mode in K=0 even, 1 zero mode in K=1 even, 1 zero mode in K=1 odd.
-/
structure CertifiedSphaleronWitness where
  evenSpec : Nat → BlockSpectrum
  oddSpec  : Nat → BlockSpectrum
  -- Shifted Riccati bounds at delta = 0.5 m_W^2 > 0 (five ODE blocks ONLY):
  k0_even_shift : ShiftedBlockBound (evenSpec 0)
  k0_odd_shift  : ShiftedBlockBound (oddSpec 0)
  k1_even_shift : ShiftedBlockBound (evenSpec 1)
  k1_odd_shift  : ShiftedBlockBound (oddSpec 1)
  k2_even_shift : ShiftedBlockBound (evenSpec 2)
  k0_even_below : k0_even_shift.belowShift ≤ 1
  k0_odd_below  : k0_odd_shift.belowShift = 0
  k1_even_below : k1_even_shift.belowShift ≤ 1
  k1_odd_below  : k1_odd_shift.belowShift ≤ 1
  k2_even_below : k2_even_shift.belowShift = 0
  -- Pointwise LDL^T strict positivity at 0 (K=2 odd, K=3 even/odd, K=4 even/odd):
  k2_odd_pos  : (oddSpec 2).negCount + (oddSpec 2).zeroCount = 0
  k3_even_pos : (evenSpec 3).negCount + (evenSpec 3).zeroCount = 0
  k3_odd_pos  : (oddSpec 3).negCount + (oddSpec 3).zeroCount = 0
  k4_even_pos : (evenSpec 4).negCount + (evenSpec 4).zeroCount = 0
  k4_odd_pos  : (oddSpec 4).negCount + (oddSpec 4).zeroCount = 0
  -- Analytic Hardy + c_1 <= 4.452 strict positivity at 0 for all K >= 5:
  tail_even_pos : ∀ K, 5 ≤ K → (evenSpec K).negCount + (evenSpec K).zeroCount = 0
  tail_odd_pos  : ∀ K, 5 ≤ K → (oddSpec K).negCount + (oddSpec K).zeroCount = 0
  -- C99 certified C^1_c negative Rayleigh quotient in K=0 even (3-block):
  k0_even_has_neg : 1 ≤ (evenSpec 0).negCount
  -- Analytic exact nonzero H^1 zero modes in K=1 even (custodial) and K=1 odd (translation):
  k1_even_has_zero : 1 ≤ (evenSpec 1).zeroCount
  k1_odd_has_zero  : 1 ≤ (oddSpec 1).zeroCount

/-- Exact deduction of (negCount, zeroCount) for every single block (K, parity). -/
theorem block_counts_exact (W : CertifiedSphaleronWitness) :
    ((W.evenSpec 0).negCount = 1 ∧ (W.evenSpec 0).zeroCount = 0) ∧
    ((W.oddSpec  0).negCount = 0 ∧ (W.oddSpec  0).zeroCount = 0) ∧
    ((W.evenSpec 1).negCount = 0 ∧ (W.evenSpec 1).zeroCount = 1) ∧
    ((W.oddSpec  1).negCount = 0 ∧ (W.oddSpec  1).zeroCount = 1) ∧
    (∀ K, 2 ≤ K → (W.evenSpec K).negCount = 0 ∧ (W.evenSpec K).zeroCount = 0 ∧
                  (W.oddSpec  K).negCount = 0 ∧ (W.oddSpec  K).zeroCount = 0) := by
  have hk0e := W.k0_even_below
  have hk0e_s := W.k0_even_shift.sum_le_below
  have hk0e_n := W.k0_even_has_neg
  have hk0o := W.k0_odd_below
  have hk0o_s := W.k0_odd_shift.sum_le_below
  have hk1e := W.k1_even_below
  have hk1e_s := W.k1_even_shift.sum_le_below
  have hk1e_z := W.k1_even_has_zero
  have hk1o := W.k1_odd_below
  have hk1o_s := W.k1_odd_shift.sum_le_below
  have hk1o_z := W.k1_odd_has_zero
  refine ⟨⟨by omega, by omega⟩, ⟨by omega, by omega⟩, ⟨by omega, by omega⟩, ⟨by omega, by omega⟩, ?_⟩
  intro K hK
  have hboth : (W.evenSpec K).negCount + (W.evenSpec K).zeroCount = 0 ∧
               (W.oddSpec  K).negCount + (W.oddSpec  K).zeroCount = 0 := by
    match K with
    | 2 =>
      have hk2e := W.k2_even_below
      have hk2e_s := W.k2_even_shift.sum_le_below
      exact ⟨by omega, W.k2_odd_pos⟩
    | 3 => exact ⟨W.k3_even_pos, W.k3_odd_pos⟩
    | 4 => exact ⟨W.k4_even_pos, W.k4_odd_pos⟩
    | n + 5 => exact ⟨W.tail_even_pos (n + 5) (by omega), W.tail_odd_pos (n + 5) (by omega)⟩
  exact ⟨by omega, by omega, by omega, by omega⟩

/-- Total contribution of grand-spin K (with azimuthal multiplicity 2K + 1). -/
def sectorNeg (W : CertifiedSphaleronWitness) (K : Nat) : Nat :=
  (2 * K + 1) * ((W.evenSpec K).negCount + (W.oddSpec K).negCount)

def sectorZero (W : CertifiedSphaleronWitness) (K : Nat) : Nat :=
  (2 * K + 1) * ((W.evenSpec K).zeroCount + (W.oddSpec K).zeroCount)

def sumUpTo (f : Nat → Nat) : Nat → Nat
  | 0 => f 0
  | n + 1 => sumUpTo f n + f (n + 1)

/--
  Main Sector-Bookkeeping Theorem (Morse Index = 1 and Kernel Dimension = 6):
  For ANY truncation Kmax >= 1 (hence across ALL K in N, since every K >= 2
  contributes identically 0), the total gauge-fixed Morse index is EXACTLY 1
  and the kernel dimension is EXACTLY 6 (3 translations + 3 custodial/isorotations).
  Combined with `GhostSplitData.kernel_eq_phys` and `GhostSplitData.neg_subspace_injective`,
  these equal the physical Morse index and physical kernel dimension modulo gauge.
-/
theorem sphaleron_morse_index_one (W : CertifiedSphaleronWitness) (Kmax : Nat) (hKmax : 1 ≤ Kmax) :
    sumUpTo (sectorNeg W) Kmax = 1 ∧ sumUpTo (sectorZero W) Kmax = 6 ∧
    (∀ K, 2 ≤ K → sectorNeg W K = 0 ∧ sectorZero W K = 0) := by
  have ⟨⟨hn0e, hz0e⟩, ⟨hn0o, hz0o⟩, ⟨hn1e, hz1e⟩, ⟨hn1o, hz1o⟩, hge2⟩ := block_counts_exact W
  have hsec0 : sectorNeg W 0 = 1 ∧ sectorZero W 0 = 0 := by
    unfold sectorNeg sectorZero; omega
  have hsec1 : sectorNeg W 1 = 0 ∧ sectorZero W 1 = 6 := by
    unfold sectorNeg sectorZero; omega
  have hsec_ge2 : ∀ K, 2 ≤ K → sectorNeg W K = 0 ∧ sectorZero W K = 0 := by
    intro K hK
    have ⟨a, b, c, d⟩ := hge2 K hK
    unfold sectorNeg sectorZero
    rw [a, b, c, d]
    simp
  have hsum : ∀ m, 1 ≤ m → sumUpTo (sectorNeg W) m = 1 ∧ sumUpTo (sectorZero W) m = 6 := by
    intro m hm
    induction m with
    | zero => omega
    | succ k ih =>
      cases k with
      | zero =>
        exact ⟨by simp [sumUpTo, hsec0.1, hsec1.1], by simp [sumUpTo, hsec0.2, hsec1.2]⟩
      | succ k' =>
        have ⟨in_, iz_⟩ := ih (by omega)
        have ⟨zn, zz⟩ := hsec_ge2 (k' + 2) (by omega)
        change sumUpTo (sectorNeg W) (k' + 1) + sectorNeg W (k' + 2) = 1 ∧
               sumUpTo (sectorZero W) (k' + 1) + sectorZero W (k' + 2) = 6
        rw [in_, iz_, zn, zz]
        exact ⟨rfl, rfl⟩
  have ⟨r1, r2⟩ := hsum Kmax hKmax
  exact ⟨r1, r2, hsec_ge2⟩

end Sphaleron
