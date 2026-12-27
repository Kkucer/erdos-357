import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace DiagonalTail357

theorem translatedPeak (u v w : ℝ) (hv : 0 ≤ v) (hw : 0 ≤ w) :
    (2*u+2*v)/4/2 ≤ (2*v+u+w)/4 := by linarith

theorem unionBound {ι : Type*} (s : Finset ι) (mass kernel : ι → ℝ)
    (pos : ∀ i ∈ s, 0 ≤ mass i) (cover : ∀ i ∈ s, 1/4 ≤ kernel i)
    (B : ℝ) (test : ∑ i ∈ s, mass i * kernel i ≤ B) :
    ∑ i ∈ s, mass i ≤ 4*B := by
  calc
    _ ≤ ∑ i ∈ s, 4 * (mass i * kernel i) := by
      apply Finset.sum_le_sum
      intro i hi
      nlinarith [mul_le_mul_of_nonneg_left (cover i hi) (pos i hi)]
    _ ≤ _ := by rw [← Finset.mul_sum]; linarith

theorem twoPoint (a b : ℝ) :
    b*a+a*(-b)=0 ∧ b*a^2+a*(-b)^2=(a+b)*(a*b) := by
  constructor <;> ring

theorem smallBound (x t : ℝ) (h : |x| ≤ t) : x^2 ≤ t*|x| := by
  have ht := mul_le_mul_of_nonneg_right h (abs_nonneg x)
  rwa [← sq, sq_abs] at ht

theorem doubling (U K : ℝ) (hk : 1 ≤ K)
    (h : U^2 ≤ K+K*U+U^2/4) : U ≤ 3*K := by
  by_contra! hbig
  have hu : 3 < U := by linarith
  nlinarith [mul_lt_mul_of_pos_right hbig (show 0 < U by linarith)]

#print axioms doubling
#print axioms translatedPeak
#print axioms unionBound
#print axioms twoPoint
#print axioms smallBound
end DiagonalTail357
