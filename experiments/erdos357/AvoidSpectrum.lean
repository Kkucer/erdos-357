import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace AvoidSpectrum357

-- All displacements measured in units of 1/(4000 Y).
theorem transfer (v x y z : ℝ) (hv : |v-15| < 1) (hx : |x| ≤ 1)
    (hy : |y| ≤ 1) (hz : |z| ≤ 1) : 10 < v+x-y+z ∧ v+x-y+z < 20 := by
  rw [abs_lt] at hv
  rw [abs_le] at hx hy hz
  constructor <;> linarith

theorem projectedMass (outside total : ℝ) (ho : outside ≤ 1/16)
    (ht : 15/16 ≤ total) : 14*total ≤ 15*(total-outside) := by linarith

theorem pairLoss (H a b x y : ℝ) (hs : H*(a+b) = 1)
    (hx : x^2=x) (hy : y^2=y) :
    a*x+b*y-H*(a*x+b*y)^2 = H*a*b*(x-y)^2 := by
  calc
    _ = H*(a+b)*(a*x^2+b*y^2)-H*(a*x+b*y)^2 := by rw [hs,hx,hy,one_mul]
    _ = _ := by ring

theorem doubleWindow (a b c d : ℝ) :
    2*(a^2+b^2+c^2+d^2)-((a+c)^2+(b+d)^2) = (a-c)^2+(b-d)^2 := by ring

theorem dropBudget (x y : ℝ) (hy : 0 ≤ y) (hl : y ≤ x) :
    (x-y)^2 ≤ x^2-y^2 := by nlinarith [mul_nonneg hy (sub_nonneg.mpr hl)]

#print axioms transfer
#print axioms projectedMass
#print axioms pairLoss
#print axioms doubleWindow
#print axioms dropBudget
end AvoidSpectrum357
