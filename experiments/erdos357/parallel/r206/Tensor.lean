import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Tensor357
open Finset

-- Absolute values after contracting the first tensor factor are c(i,j).
-- The second vector has coordinate moduli v(i,j) and norm at most one.
theorem contract {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (w : ι → ℝ) (v c : ι → κ → ℝ) (b : κ → ℝ) (δ : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hv : ∀ i ∈ s, ∑ j ∈ t, v i j ^ 2 ≤ 1)
    (hc : ∀ j ∈ t, ∑ i ∈ s, w i * c i j ^ 2 ≤ δ * b j) :
    ∑ i ∈ s, w i * (∑ j ∈ t, v i j * c i j)^2 ≤ δ * ∑ j ∈ t, b j := by
  calc
    _ ≤ ∑ i ∈ s, w i * ∑ j ∈ t, c i j ^ 2 := by
      apply sum_le_sum
      intro i hi
      apply mul_le_mul_of_nonneg_left _ (hw i hi)
      exact (sum_mul_sq_le_sq_mul_sq t (v i) (c i)).trans
        (mul_le_of_le_one_left (sum_nonneg fun j _ => sq_nonneg _) (hv i hi))
    _ ≤ _ := by
      simp_rw [mul_sum]
      rw [sum_comm]
      exact sum_le_sum hc

-- Young's inequality for the compression to the constant first factor.
-- η is arbitrary, so vanishing weighted fourth moment is sufficient.
theorem constantPart {ι : Type*} (s : Finset ι) (w m z : ι → ℝ) (η : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hz : ∀ i ∈ s, z i ^ 2 ≤ 1) :
    2*η * (∑ i ∈ s, w i * (m i * z i)^2) ≤
      (∑ i ∈ s, w i * m i ^ 4) + η^2 * ∑ i ∈ s, w i * z i ^ 2 := by
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  have hh : 2*η*(m i * z i)^2 ≤ m i ^ 4 + η^2*z i ^ 2 := by
    nlinarith only [sq_nonneg (m i ^ 2 - η * z i ^ 2),
      mul_le_mul_of_nonneg_left (hz i hi) (sq_nonneg (η*z i))]
  convert mul_le_mul_of_nonneg_left hh (hw i hi) using 1 <;> ring

-- The two compressed bounds control the full positive form.
theorem combine (p r x y h : ℝ) (hp : 0 ≤ p) (hr : 0 ≤ r)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hs : x+y = 1)
    (hh : h^2 ≤ p*x*(r*y)) : p*x + 2*h + r*y ≤ p+r := by
  have h0 := mul_nonneg hp hy
  have h1 := mul_nonneg hr hx
  have bound : 2*h ≤ p*y+r*x := by
    by_contra! hn
    nlinarith only [sq_nonneg (p*y-r*x), hh,
      mul_pos (sub_pos.mpr hn) (show 0 < 2*h+(p*y+r*x) by linarith only [hn, h0, h1])]
  nlinarith only [bound, congrArg (fun t : ℝ => (p+r)*t) hs]

#print axioms contract
#print axioms constantPart
#print axioms combine
end Tensor357
