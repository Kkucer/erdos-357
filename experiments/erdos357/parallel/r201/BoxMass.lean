import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith

namespace Box357
open Finset

-- A is the high set, S contains every translated copy being averaged.
-- P is normalized in the output variable on S. J is the averaged full
-- input, E its low part. No independence is assumed for the translations.
theorem boxMass {ι κ : Type*} (A : Finset ι) (S : Finset κ)
    (P : κ → ι → ℝ) (g : ι → ℝ) (J E : κ → ℝ)
    (preserve : ∀ y ∈ A, ∑ x ∈ S, P x y = 1)
    (split : ∀ x ∈ S, ∑ y ∈ A, P x y * g y = J x - E x) :
    (∑ y ∈ A, g y)^2 ≤ (S.card : ℝ) *
      (2 * (∑ x ∈ S, (J x)^2) + 2 * (∑ x ∈ S, (E x)^2)) := by
  have mass : ∑ y ∈ A, g y = ∑ x ∈ S, (1 : ℝ) * (J x - E x) := by
    calc
      _ = ∑ y ∈ A, ∑ x ∈ S, P x y * g y := by
        apply sum_congr rfl
        intro y hy
        rw [← sum_mul, preserve y hy, one_mul]
      _ = _ := by
        rw [sum_comm]
        exact sum_congr rfl (fun x hx => by rw [split x hx, one_mul])
  rw [mass]
  refine (sum_mul_sq_le_sq_mul_sq S (fun _ => (1 : ℝ)) (fun x => J x - E x)).trans ?_
  simp only [one_pow, sum_const, nsmul_eq_mul, mul_one]
  apply mul_le_mul_of_nonneg_left _ (Nat.cast_nonneg _)
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  exact sum_le_sum (fun x _ => by nlinarith only [sq_nonneg (J x + E x)])

theorem bandMass {ι : Type*} (A B : Finset ι) (g : ι → ℝ) (M : ℝ)
    (sub : B ⊆ A) (pos : ∀ i ∈ A, 0 ≤ g i) (hi : ∀ i ∈ B, g i ≤ M)
    (nonneg : 0 ≤ M) :
    ∑ i ∈ B, (g i)^2 ≤ M * ∑ i ∈ A, g i := by
  rw [mul_sum]
  refine le_trans ?_ (sum_le_sum_of_subset_of_nonneg sub (f := fun i => M * g i)
    (fun i hi' _ => mul_nonneg nonneg (pos i hi')))
  exact sum_le_sum (fun i h => by
    rw [pow_two]
    exact mul_le_mul_of_nonneg_right (hi i h) (pos i (sub h)))

#print axioms boxMass
#print axioms bandMass
end Box357
