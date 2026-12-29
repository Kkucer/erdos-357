import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith

namespace Positive357
open Finset

-- Pointwise residual inequality, paying the diagonal only against G.
theorem residual (C G d : ℝ) (hg : 0 ≤ G) (h : G ≤ C + d) :
    (C-G)^2 ≤ C^2 - G^2 + 2*d*G := by
  nlinarith only [mul_le_mul_of_nonneg_right h hg]

-- K is the overlap kernel on a finite set of points. The weights must
-- be fixed across scales. They need not have total mass one.
def energy {ι : Type*} (s : Finset ι) (w : ι → ℝ) (K : ι → ι → ℝ) : ℝ :=
  ∑ i ∈ s, ∑ j ∈ s, w i * w j * K i j

theorem kernelAverage {ι : Type*} (s : Finset ι) (w : ι → ℝ)
    (T X Y : ι → ι → ℝ) (R : ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hk : ∀ i ∈ s, ∀ j ∈ s, X i j - Y i j ≤ R * (T i j - X i j)) :
    energy s w X - energy s w Y ≤ R * (energy s w T - energy s w X) := by
  unfold energy
  rw [← sum_sub_distrib, ← sum_sub_distrib, mul_sum]
  apply sum_le_sum
  intro i hi
  rw [← sum_sub_distrib, ← sum_sub_distrib, mul_sum]
  apply sum_le_sum
  intro j hj
  rw [← mul_sub, ← mul_sub, mul_left_comm R]
  exact mul_le_mul_of_nonneg_left (hk i hi j hj) (mul_nonneg (hw i hi) (hw j hj))

-- p is the common main term. At T and X we need only one-sided errors.
theorem propagate (T X Y p e R finalCost err : ℝ) (hr : 0 ≤ R)
    (ht : T ≤ p+e) (hx : p-e ≤ X) (hk : X-Y ≤ R*(T-X))
    (hy : err ≤ p-Y+finalCost) : err ≤ e + 2*R*e + finalCost := by
  have h : R*(T-X) ≤ R*(2*e) := mul_le_mul_of_nonneg_left (by linarith) hr
  linarith only [h, hk, hy, hx]

theorem lowBand (C G t : ℝ) (hg : 0 ≤ G) (hc : C ≤ t) :
    C^2 ≤ (C-G)^2 + 2*t*G := by
  nlinarith only [mul_le_mul_of_nonneg_right hc hg, sq_nonneg G]

#print axioms residual
#print axioms kernelAverage
#print axioms propagate
#print axioms lowBand
end Positive357
