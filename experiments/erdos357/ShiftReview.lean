import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

namespace ShiftReview357

theorem reducedPeriods (p q M : ℕ) (hp : 0 < p) :
    Nat.Coprime (p / p.gcd M) (q / q.gcd M) ↔ p.gcd q ∣ M := by
  constructor
  · intro h
    have aux (a : ℕ) : a ∣ M * (a / a.gcd M) := by
      have u := Nat.mul_dvd_mul_right (Nat.gcd_dvd_right a M) (a / a.gcd M)
      rwa [Nat.mul_div_cancel' (Nat.gcd_dvd_left a M)] at u
    have b := Nat.dvd_gcd (dvd_trans (Nat.gcd_dvd_left p q) (aux p))
      (dvd_trans (Nat.gcd_dvd_right p q) (aux q))
    rwa [Nat.gcd_mul_left, h.gcd_eq_one, mul_one] at b
  · intro h
    exact Nat.Coprime.of_dvd
      (Nat.div_dvd_div_left (Nat.gcd_dvd_left p M) (Nat.dvd_gcd (Nat.gcd_dvd_left p q) h))
      (Nat.div_dvd_div_left (Nat.gcd_dvd_left q M) (Nat.dvd_gcd (Nat.gcd_dvd_right p q) h))
      (Nat.coprime_div_gcd_div_gcd (Nat.gcd_pos_of_pos_left q hp))

-- The functions are already restricted to a progression r + Mt.
theorem crtFactor {p q : ℕ} [NeZero p] [NeZero q] (h : p.Coprime q)
    (f : ZMod p → ℝ) (g : ZMod q → ℝ) :
    (∑ t : ZMod (p*q), f (ZMod.chineseRemainder h t).1 * g (ZMod.chineseRemainder h t).2) =
      (∑ a, f a) * ∑ b, g b := by
  have a := (ZMod.chineseRemainder h).toEquiv.sum_comp
    (fun z : ZMod p × ZMod q => f z.1 * g z.2)
  rw [Fintype.sum_prod_type] at a
  rw [Finset.sum_mul]
  simp only [Finset.mul_sum]
  exact a

-- At a fixed R, rotate the marked slot in an ordered tuple. All entries
-- count actual windows, so more than one may be attached to one length.
theorem capacity {α : Type} (s : Finset α) (k K : ℕ) (c : α → Fin k → ℕ)
    (total : ∀ a ∈ s, ∑ i, c a i ≤ K) (first : Fin k)
    (rotate : ∀ i, ∑ a ∈ s, c a i = ∑ a ∈ s, c a first) :
    k * (∑ a ∈ s, c a first) ≤ s.card * K := by
  have u := Finset.sum_le_sum total
  rw [Finset.sum_comm] at u
  simpa only [rotate, Finset.sum_const, Finset.card_univ, Fintype.card_fin, smul_eq_mul] using u

theorem projectionEnergy {α : Type} (s : Finset α) (f : α → ℝ) (m : ℝ)
    (avg : ∑ a ∈ s, f a = ∑ _a ∈ s, m) :
    (∑ a ∈ s, (f a - m)^2) = (∑ a ∈ s, (f a)^2) - ∑ _a ∈ s, m^2 := by
  simp only [sub_sq, Finset.sum_add_distrib, Finset.sum_sub_distrib,
    ← Finset.sum_mul, ← Finset.mul_sum, avg]
  simp only [Finset.sum_const, nsmul_eq_mul]
  ring

theorem interpolation (a b r s t : ℝ) :
    r*s*(s-r)*(a*t^2+b*t) =
      t*(s*(s-t)*(a*r^2+b*r)+r*(t-r)*(a*s^2+b*s)) := by ring

theorem roundMultiple (H W t a : ℤ) (e : |H*W-t*a| < 1) : t ∣ H*W := by
  obtain ⟨l,u⟩ := abs_lt.mp e
  exact ⟨a, by omega⟩

#print axioms interpolation
#print axioms roundMultiple
#print axioms reducedPeriods
#print axioms crtFactor
#print axioms capacity
#print axioms projectionEnergy
end ShiftReview357
