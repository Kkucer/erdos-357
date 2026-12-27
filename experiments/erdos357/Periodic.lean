import Std

namespace Periodic357

/-- With three copies of a period, all first-period adjacent sums
    avoid all three copies of every singleton. -/
theorem pairAvoidsResidue {m x y : Nat} (hx : 1 ≤ x) (hxm : x ≤ m)
    (hy : 1 ≤ y) (hym : y ≤ 3*m)
    (h : ∀ t : Nat, t < 3 → y ≠ x + t*m) : y % m ≠ x % m := by
  intro he
  have step (a : Nat) (ha : m ≤ a) : (a-m)%m = a%m := by
    exact (Nat.mod_eq_sub_mod ha).symm
  have small (a b : Nat) (pa : 1 ≤ a) (pb : 1 ≤ b)
      (ua : a ≤ m) (ub : b ≤ m) (e : a%m = b%m) : a = b := by
    by_cases ea : a = m
    · subst a
      rw [Nat.mod_self] at e
      by_cases ne : m = b
      · exact ne
      rw [Nat.mod_eq_of_lt (show b < m by omega)] at e
      omega
    rw [Nat.mod_eq_of_lt (show a < m by omega)] at e
    by_cases eb : b = m
    · subst b
      rw [Nat.mod_self] at e
      omega
    rw [Nat.mod_eq_of_lt (show b < m by omega)] at e
    exact e
  by_cases h₀ : y ≤ m
  · have e := small y x hy hx h₀ hxm he
    exact h 0 (by decide) (by omega)
  have e₁ := (step y (by omega)).trans he
  by_cases h₁ : y ≤ 2*m
  · have e := small (y-m) x (by omega) hx (by omega) hxm e₁
    exact h 1 (by decide) (by omega)
  have e₂ := (step (y-m) (by omega)).trans e₁
  have e := small (y-m-m) x (by omega) hx (by omega) hxm e₂
  exact h 2 (by decide) (by omega)

#print axioms pairAvoidsResidue
end Periodic357
