import Mathlib.Data.Nat.GCD.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

namespace Audit198E

open Finset

/- The numerator after subtracting ANY integer translate. Only j/d needs
   to be nonzero and proper. Numerators do not have to be reduced. -/
theorem numeratorGap {j d b k : ℕ} (hj : 0 < j) (hjd : j < d)
    (hc : d.Coprime b) (z : ℤ) :
    1 ≤ |(j : ℤ) * b - k * (d : ℤ) - z * d * b| := by
  have hn : (j : ℤ) * b - k * (d : ℤ) - z * d * b ≠ 0 := by
    intro hz
    have hv : (d : ℤ) ∣ (j : ℤ) * b := by
      refine ⟨(k : ℤ) + z * b, ?_⟩
      linarith only [hz]
    have hv' : d ∣ j * b := by exact_mod_cast hv
    have hdiv : d ∣ j := hc.dvd_of_dvd_mul_right hv'
    exact (Nat.not_le_of_gt hjd) (Nat.le_of_dvd hj hdiv)
  have h := abs_pos.mpr hn
  omega

theorem circleGap {j d b k : ℕ} (hj : 0 < j) (hjd : j < d)
    (hb : 0 < b) (hc : d.Coprime b) (z : ℤ) :
    1 / ((d : ℝ) * b) ≤ |(j : ℝ) / d - (k : ℝ) / b - z| := by
  have hd' : (0 : ℝ) < d := by exact_mod_cast (hj.trans hjd)
  have hb' : (0 : ℝ) < b := by exact_mod_cast hb
  rw [div_le_iff₀ (mul_pos hd' hb'), ← abs_of_pos (mul_pos hd' hb'), ← abs_mul]
  have he : ((j : ℝ) / d - (k : ℝ) / b - z) * ((d : ℝ) * b) =
      (j : ℝ) * b - k * (d : ℝ) - z * d * b := by field_simp
  rw [he]
  exact_mod_cast numeratorGap (k := k) hj hjd hc z

/- At a fixed label: both squared errors are paid from the two budgets.
   The finite set is the union of the two exceptional sets. -/
theorem badUnion (S : Finset ℕ) (x y : ℕ → ℝ) (t K : ℝ)
    (hp : ∀ p ∈ S, 1 < (p : ℝ))
    (hbad : ∀ p ∈ S, t ^ 2 ≤ (x p) ^ 2 ∨ t ^ 2 ≤ (y p) ^ 2)
    (hbudget : ∑ p ∈ S, ((x p) ^ 2 + (y p) ^ 2) / ((p : ℝ) - 1) ≤ K) :
    t ^ 2 * ∑ p ∈ S, 1 / (p : ℝ) ≤ K := by
  rw [mul_sum]
  refine le_trans (sum_le_sum ?_) hbudget
  intro p h
  have hp' := hp p h
  have hs : t ^ 2 ≤ (x p) ^ 2 + (y p) ^ 2 := by
    rcases hbad p h with h₁ | h₂
    · linarith [sq_nonneg (y p)]
    · linarith [sq_nonneg (x p)]
  rw [← mul_div_assoc, mul_one]
  exact div_le_div₀ (by positivity) hs (by linarith) (by linarith)

/- Failure of the unweighted success threshold in a dyadic block forces
   at most half of the available reciprocal-prime mass to succeed. -/
theorem sparseBlock (S : Finset ℕ) (u : ℕ → ℝ) (R m : ℝ)
    (hR : 0 < R) (hm : 0 ≤ m) (hu : ∀ p ∈ S, 0 ≤ u p)
    (hr : ∀ p ∈ S, R ≤ (p : ℝ) ∧ (p : ℝ) ≤ 2 * R)
    (hsmall : ∑ p ∈ S, u p ≤ m * S.card / 4) :
    ∑ p ∈ S, u p / (p : ℝ) ≤ m / 2 * ∑ p ∈ S, 1 / (p : ℝ) := by
  have h₁ : ∑ p ∈ S, u p / (p : ℝ) ≤ ∑ p ∈ S, u p / R :=
    sum_le_sum fun p h => div_le_div_of_nonneg_left (hu p h) hR (hr p h).1
  have h₂ : ∑ _p ∈ S, 1 / (2 * R) ≤ ∑ p ∈ S, 1 / (p : ℝ) := by
    refine sum_le_sum fun p h => ?_
    exact one_div_le_one_div_of_le (hR.trans_le (hr p h).1) (hr p h).2
  refine h₁.trans (le_trans ?_ (mul_le_mul_of_nonneg_left h₂ (by positivity : 0 ≤ m / 2)))
  simp only [div_eq_mul_inv, ← sum_mul, sum_const, nsmul_eq_mul]
  rw [← div_eq_mul_inv]
  refine (div_le_div_of_nonneg_right hsmall hR.le).trans_eq ?_
  ring

#print axioms numeratorGap
#print axioms circleGap
#print axioms badUnion
#print axioms sparseBlock

end Audit198E
