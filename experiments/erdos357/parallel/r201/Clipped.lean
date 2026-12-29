import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.Perm
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith

namespace Clipped357
open Finset

-- G is the clipped square, x the positive part. No normalisation of the sum.
theorem clippedPoint (g h x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hg : g ≤ x^2) (hh : h ≤ y^2) :
    g + h ≤ 2 * (x*y) + |g-h| := by
  rcases le_total x y with hxy | hyx
  · nlinarith [neg_le_abs (g-h), mul_le_mul_of_nonneg_left hxy hx]
  · nlinarith [le_abs_self (g-h), mul_le_mul_of_nonneg_right hyx hy]

theorem clippedPerm {ι : Type*} [Fintype ι] (p : Equiv.Perm ι)
    (g x : ι → ℝ) (hx : ∀ i, 0 ≤ x i) (hg : ∀ i, g i ≤ x i ^ 2) :
    2 * (∑ i, g i) ≤ 2 * (∑ i, x i * x (p i)) + ∑ i, |g i - g (p i)| := by
  have h := sum_le_sum (s := (univ : Finset ι)) (fun i _ =>
    clippedPoint _ _ _ _ (hx i) (hx (p i)) (hg i) (hg (p i)))
  rw [sum_add_distrib, sum_add_distrib, ← mul_sum, Equiv.sum_comp p g] at h
  linarith only [h]

theorem heightTransfer (x a K : ℝ) (hK : 1 ≤ K) (hx : 0 ≤ x)
    (hu : x ≤ K*a) : x^2 ≤ K^2 * min x a ^ 2 := by
  rcases le_total x a with h | h
  · rw [min_eq_left h]
    exact le_mul_of_one_le_left (sq_nonneg _) (by nlinarith)
  · rw [min_eq_right h, ← mul_pow]
    exact pow_le_pow_left₀ hx hu 2

#print axioms clippedPoint
#print axioms clippedPerm
#print axioms heightTransfer
end Clipped357
