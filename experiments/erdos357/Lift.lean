import Std

namespace Rows357

/-- A length difference z with r = a*z+1 gives an explicit lift in any
    prescribed interval of r consecutive rows. q may have either sign. -/
theorem liftInRows (a z r s q U : Int) (hr : r = a*z+1)
    (hs : s = r+z) (pos : 0 < r) :
    ∃ u v : Int, U < v ∧ v ≤ U+r ∧ r*u = q+s*v := by
  let x := q+s*(U+1)
  let t := a*x % r
  have low : 0 ≤ t := Int.emod_nonneg _ (by omega)
  have high : t < r := Int.emod_lt_of_pos _ pos
  refine ⟨(a+1)*x-s*(a*x/r), U+1+t, by omega, by omega, ?_⟩
  unfold t
  rw [Int.emod_def]
  unfold x
  subst s
  subst r
  grind

#print axioms liftInRows
end Rows357
