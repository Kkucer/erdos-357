import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith

namespace SlidingGrid357
open Finset

-- Averages over arbitrary finite families of grid shifts.  The second
-- moment uses the uncut energy bound at each shift, not Jensen in reverse.
theorem avgDiagonal {ι : Type*} (s : Finset ι) (w u : ι → ℝ) (cap : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hs : ∑ i ∈ s, w i = 1)
    (hu : ∀ i ∈ s, 0 ≤ u i ∧ u i ≤ cap) :
    ∑ i ∈ s, w i * (u i - 1)^2 ≤ cap * (∑ i ∈ s, w i * u i) + 1 := by
  calc
    _ ≤ ∑ i ∈ s, w i * (cap * u i + 1) := by
      apply sum_le_sum
      intro i hi
      apply mul_le_mul_of_nonneg_left _ (hw i hi)
      obtain ⟨h, h'⟩ := hu i hi
      nlinarith only [h, mul_le_mul_of_nonneg_right h' h]
    _ = _ := by
      simp_rw [mul_add, mul_one, mul_left_comm (w _) cap]
      rw [sum_add_distrib, ← mul_sum, hs]

-- Sliding blocks may overlap. Each nonzero ordered difference is
-- carried by at most q blocks, both in the error sum and the DFT norm.
theorem charge {ι : Type*} (s : Finset ι) (r x : ι → ℝ) (q : ℝ)
    (hr : ∀ i ∈ s, r i ≤ q) (hx : ∀ i ∈ s, 0 ≤ x i) :
    ∑ i ∈ s, r i * x i ≤ q * ∑ i ∈ s, x i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hr i hi) (hx i hi)

theorem frequencyEnergy {ι : Type*} (s : Finset ι) (r : ι → ℝ) (q B : ℝ)
    (hr : ∀ i ∈ s, r i ≤ q) (hn : ∀ i ∈ s, 0 ≤ r i)
    (hs : ∑ i ∈ s, r i = B*q*(q-1)) :
    ∑ i ∈ s, r i ^ 2 ≤ q * (B*q*(q-1)) := by
  simp_rw [sq]
  rw [← hs]
  exact charge s r r q hr hn

-- Only frequencies in the low band need to be charged to the projected
-- norm. D is the relative squared norm of the constant projection.
theorem lowProjection {ι : Type*} (s : Finset ι) (f D : ι → ℝ) :
    ∑ i ∈ s, f i ^ 2 ≤ (∑ i ∈ s, f i ^ 2 * (1-D i)^2) +
      2 * ∑ i ∈ s, f i ^ 2 * D i := by
  rw [mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i _
  nlinarith only [sq_nonneg (f i * D i)]

#print axioms avgDiagonal
#print axioms charge
#print axioms frequencyEnergy
#print axioms lowProjection
end SlidingGrid357
