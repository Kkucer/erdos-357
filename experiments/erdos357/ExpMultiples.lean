import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ExpMultiples357

theorem squareStep (k z : ℝ) (hz : 0 ≤ z) (hk : |k-z| ≤ 1/2) :
    |k^2-z^2| ≤ z+1/4 := by
  rw [abs_le] at hk
  rw [show k^2-z^2 = (k-z)*(k+z) by ring, abs_mul]
  have ha : |k+z| ≤ 2*z+1/2 := by rw [abs_le]; constructor <;> linarith
  calc
    _ ≤ 1/2 * (2*z+1/2) := mul_le_mul (abs_le.mpr hk) ha (abs_nonneg _) (by norm_num)
    _ = _ := by ring

theorem scaleStep (k z : ℝ) (hz : 2 ≤ z) (hk : |k-z| ≤ 1/2) (h : 0 ≤ k) :
    k * |k^2-z^2| ≤ 2*z^2 := by
  have a := mul_le_mul_of_nonneg_left (squareStep k z (by linarith) hk) h
  have b := mul_le_mul_of_nonneg_right (abs_le.mp hk).2 (show 0 ≤ z+1/4 by linarith)
  nlinarith

theorem phaseTransfer (w d : ℝ) (hd : |d| < 1/200)
    (a : 3/100 ≤ w) (b : w ≤ 4/100) : 1/40 < w+d ∧ w+d < 1/20 := by
  rw [abs_lt] at hd
  constructor <;> linarith

theorem forestCost (v c r : ℕ) (components : 2*c ≤ v) (degree : v ≤ 2*r) :
    4*r-v + 2*c ≤ 4*r ∧ c ≤ r := by omega

#print axioms squareStep
#print axioms scaleStep
#print axioms phaseTransfer
#print axioms forestCost
end ExpMultiples357
