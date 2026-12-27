/-
  Sphaleron.lean

  Root module importing all formalization components for the certified proof
  that the electroweak Klinkhamer-Manton sphaleron in SU(2)-Higgs theory has
  Morse index = 1 and kernel dimension = 6 across m_H / m_W in [1.4, 1.7].
-/
import Sphaleron.Algebra
import Sphaleron.TailBound
import Sphaleron.GhostSplit
import Sphaleron.MorseIndex

namespace Sphaleron

/-- Top-level re-export of the certified Morse index = 1 theorem. -/
theorem main_morse_index_one (W : CertifiedSphaleronWitness) (Kmax : Nat) (hKmax : 1 ≤ Kmax) :
    sumUpTo (sectorNeg W) Kmax = 1 ∧ sumUpTo (sectorZero W) Kmax = 6 ∧
    (∀ K, 2 ≤ K → sectorNeg W K = 0 ∧ sectorZero W K = 0) :=
  sphaleron_morse_index_one W Kmax hKmax

end Sphaleron
