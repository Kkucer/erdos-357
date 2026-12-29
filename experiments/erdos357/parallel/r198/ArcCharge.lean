import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Phase357
open Finset

-- A finite version of charging an arc after rotating its center to 1.
-- Use the two coordinates of the first K powers of a point of the unit circle.
theorem arcCharge {ι : Type*} (S U : Finset ι) (sub : U ⊆ S)
    (w : ι → ℝ) (hw : ∀ i ∈ S, 0 ≤ w i) (K : ℕ) (x y : ι → ℕ → ℝ)
    (unit : ∀ i ∈ S, ∀ j ∈ range K, x i j ^ 2 + y i j ^ 2 ≤ 1)
    (near : ∀ i ∈ U, ∀ j ∈ range K, 1 / (2:ℝ) ≤ x i j)
    (ε : ℝ) (he : 0 ≤ ε)
    (off : ∀ j ∈ range K, ∀ k ∈ range K, j ≠ k →
      ∑ i ∈ S, w i * (x i j * x i k + y i j * y i k) ≤ ε) :
    (K:ℝ)^2 * (∑ i ∈ U, w i) ≤ 4 * ((K:ℝ) * (∑ i ∈ S, w i) + K^2 * ε) := by
  let d := fun (i : ι) (j k : ℕ) => w i * (x i j * x i k + y i j * y i k)
  let A := fun i => w i * ((∑ j ∈ range K, x i j)^2 + (∑ j ∈ range K, y i j)^2)
  have eqA (i : ι) : A i = ∑ j ∈ range K, ∑ k ∈ range K, d i j k := by
    simp only [A, d, ← mul_sum, sum_add_distrib, ← sum_mul, pow_two]
  have upper (j : ℕ) (hj : j ∈ range K) :
      ∑ k ∈ range K, ∑ i ∈ S, d i j k ≤ (∑ i ∈ S, w i) + K*ε := by
    calc
      _ ≤ ∑ k ∈ range K, ((if j = k then ∑ i ∈ S, w i else 0) + ε) := by
        apply sum_le_sum
        intro k hk
        split
        · next h =>
            subst k
            apply le_add_of_le_of_nonneg _ he
            apply sum_le_sum
            intro i hi
            exact mul_le_of_le_one_right (hw i hi) (by simpa only [pow_two] using unit i hi j hj)
        · next h => simpa only [zero_add] using off j hj k hk h
      _ = _ := by simp [sum_add_distrib, hj]
  have bound : ∑ i ∈ S, A i ≤ (K:ℝ) * (∑ i ∈ S, w i) + K^2 * ε := by
    simp_rw [eqA]
    rw [sum_comm]
    calc
      _ ≤ ∑ _j ∈ range K, ((∑ i ∈ S, w i) + K*ε) := by
        apply sum_le_sum
        intro j hj
        rw [sum_comm]
        exact upper j hj
      _ = _ := by simp; ring
  have lower : (K:ℝ)^2 * (∑ i ∈ U, w i) ≤ 4 * ∑ i ∈ U, A i := by
    rw [mul_sum, mul_sum]
    apply sum_le_sum
    intro i hi
    have h : (K:ℝ) * (1/2) ≤ ∑ j ∈ range K, x i j := by
      simpa using sum_le_sum (s := range K) (fun j hj => near i hi j hj)
    have hx : (K:ℝ)^2 ≤ 4 * ((∑ j ∈ range K, x i j)^2 + (∑ j ∈ range K, y i j)^2) := by
      nlinarith [sq_nonneg (∑ j ∈ range K, y i j), Nat.cast_nonneg (α := ℝ) K]
    dsimp [A]
    linarith [mul_le_mul_of_nonneg_right hx (hw i (sub hi))]
  apply lower.trans
  apply mul_le_mul_of_nonneg_left _ (by norm_num)
  apply le_trans _ bound
  apply sum_le_sum_of_subset_of_nonneg sub
  intro i hi _
  exact mul_nonneg (hw i hi) (add_nonneg (sq_nonneg _) (sq_nonneg _))

#print axioms arcCharge
end Phase357
