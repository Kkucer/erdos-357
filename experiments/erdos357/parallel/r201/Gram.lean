import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring

namespace Gram357
open Finset

-- r is the modulus of the coefficient error. One factor of the tent
-- weight is lost when passing to the squared Hilbert-Schmidt norm.
theorem tentLoss {ι : Type*} (s : Finset ι) (w r : ι → ℝ) :
    (∑ i ∈ s, w i * (r i)^2)^2 ≤
      (∑ i ∈ s, w i ^ 2 * (r i)^2) * ∑ i ∈ s, (r i)^2 := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun i => w i * r i) r
  simpa only [mul_pow, mul_assoc, ← pow_two] using h

-- T and U act on columns and rows respectively (the latter can use the
-- conjugate matrix). The squared sampling bound is the sole input.
theorem compress {ι κ α : Type*} (a : Finset ι) (b : Finset κ)
    (m : α → ℝ) (T U : (ι → α) → κ → α) (C : ℝ) (hc : 0 ≤ C)
    (ht : ∀ x, ∑ j ∈ b, m (T x j)^2 ≤ C * ∑ i ∈ a, m (x i)^2)
    (hu : ∀ x, ∑ j ∈ b, m (U x j)^2 ≤ C * ∑ i ∈ a, m (x i)^2)
    (R : ι → ι → α) :
    ∑ j ∈ b, ∑ k ∈ b, m (U (fun i => T (R i) j) k)^2 ≤
      C^2 * ∑ i ∈ a, ∑ l ∈ a, m (R i l)^2 := by
  refine (sum_le_sum (fun j _ => hu (fun i => T (R i) j))).trans ?_
  rw [← mul_sum, sum_comm, pow_two, mul_assoc]
  apply mul_le_mul_of_nonneg_left _ hc
  rw [mul_sum]
  exact sum_le_sum (fun i _ => ht (R i))

-- Column leakage after weighting. No extra factor for the number of columns.
theorem leakage {ι κ : Type*} (a : Finset ι) (b : Finset κ)
    (r : ι → κ → ℝ) (A : ι → ℝ) (δ : ℝ)
    (h : ∀ i ∈ a, ∑ j ∈ b, (r i j)^2 ≤ δ) :
    ∑ i ∈ a, ∑ j ∈ b, (A i * r i j)^2 ≤ δ * ∑ i ∈ a, (A i)^2 := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  simp only [mul_pow, ← mul_sum]
  rw [mul_comm δ]
  exact mul_le_mul_of_nonneg_left (h i hi) (sq_nonneg _)

#print axioms tentLoss
#print axioms compress
#print axioms leakage
end Gram357
