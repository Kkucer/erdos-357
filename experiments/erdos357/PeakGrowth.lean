import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace PeakGrowth357

theorem growthStep (u m f b z : ℝ) (hb : 0 ≤ b) (hu : 0 ≤ u)
    (h : u ≤ z + m*f) (hz : z^2*b ≤ f) (small : m*f < u/2) :
    (u/2)^2*b ≤ f := by
  have hs : (u/2)^2 ≤ z^2 := by
    have h1 : 0 ≤ z-u/2 := by linarith
    have h2 : 0 ≤ z+u/2 := by linarith
    nlinarith [mul_nonneg h1 h2]
  exact (mul_le_mul_of_nonneg_right hs hb).trans hz

theorem iteration (a : ℕ → ℝ) (factor cap : ℝ) (hf : 1 ≤ factor)
    (ha : ∀ i, 0 ≤ a i)
    (step : ∀ i, a (i+1) ≥ cap ∨ a (i+1) ≥ factor*a i) (k : ℕ) :
    a k ≥ cap ∨ a k ≥ factor^k*a 0 := by
  induction k with
  | zero => right; simp
  | succ k ih =>
    rcases step k with h | h
    · exact Or.inl h
    · rcases ih with hc | hc
      · left
        nlinarith [ha k]
      · right
        rw [pow_succ', mul_assoc]
        exact le_trans (mul_le_mul_of_nonneg_left hc (by linarith)) h

theorem resonance : (2:ℝ)*(1-2*(1/3)) = 1-1/3 := by norm_num

theorem positiveDrop (g c b d : ℝ) (low : -d ≤ g) (far : d < b*c)
    (h : b*c < |g|) : b*c < g := by
  rcases lt_abs.mp h with h | h <;> linarith

#print axioms growthStep
#print axioms iteration
#print axioms resonance
#print axioms positiveDrop
end PeakGrowth357
