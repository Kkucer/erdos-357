import Std

namespace Slopes357

/-- The common rank increment in an equal projection contradicts a strict
    lower/upper slope separation. All constants can be scaled to integers. -/
theorem slope (a b d e i j : Int) (hd : 0 < d) (hj : 0 < j)
    (sep : b*d < a*e) (growth : a*i ≤ b*j) : d*i ≠ e*j := by
  intro eq
  have h := Int.mul_le_mul_of_nonneg_left growth (Int.le_of_lt hd)
  have t := Int.mul_lt_mul_of_pos_right sep hj
  have w := congrArg (fun x : Int => a*x) eq
  grind

theorem opposite (d e i j : Int) (hd : 0 < d) (he : 0 < e)
    (hi : i < 0) (hj : 0 < j) : d*i ≠ e*j := by
  have := Int.mul_pos hd (show 0 < -i by omega)
  have := Int.mul_pos he hj
  rw [Int.mul_neg] at * <;> omega

/-- If both lengths are zero modulo l and the determinant multiplier D
    is zero modulo l, then both signed remainders are zero modulo l. -/
theorem reducePair (D c f p u v l t x y : Int) (mult : D = l*t)
    (r : D*c*p+u = l*x) (s : D*f*p+v = l*y) :
    u = l*(x-t*c*p) ∧ v = l*(y-t*f*p) := by
  grind

theorem det (D c f p u v : Int) :
    c*(D*f*p+v)-f*(D*c*p+u) = c*v-f*u := by grind

/-- Finite integer version of the four-set counting step. If the sieve
    costs are bounded at 4 and 6 respectively, a collision is necessary. -/
theorem budget (m p a b x y : Nat) (density : 46*m < 101*p)
    (large : p ≤ 2*a) (other : p ≤ 3*b)
    (good : 4*p ≤ m+3*x) (good' : 6*p ≤ m+5*y) : m < a+b+x+y := by
  omega

#print axioms slope
#print axioms opposite
#print axioms reducePair
#print axioms det
#print axioms budget
end Slopes357
