import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

namespace ExpSquare357

theorem cancel (T J b c : ℝ) (ht : T ≠ 0) (hj : J ≠ 0) :
    b*T/J+c*J/T = (b*T+c*J)*(1/J+1/T)-(b+c) := by
  field_simp
  ring

theorem cubic (T J b c : ℝ) (L : b*T+c*J = 0) :
    b*T/J^2+c*J/T^2 = b*T*(1/J^2-1/T^2) := by
  rw [show c*J = -(b*T) by linarith]
  simp only [div_eq_mul_inv]
  ring

theorem cell (d d₀ e f g ρ : ℝ) (hp : 0 < ρ) (hd : |d₀| ≤ 2-ρ)
    (hv : |d-d₀| ≤ ρ/16) (he : |e-d₀/4| ≤ ρ/32)
    (hf : |f+d₀/4| ≤ ρ/32) (hg : |g+d₀/4| ≤ ρ/32) :
    |d+f+g-e| < 1/2 := by
  rw [abs_le] at hd hv he hf hg
  rw [abs_lt]
  constructor <;> linarith

-- w = 4E. Relax the limiting bound to 5/24, still below 1/4.
theorem grid (h w : ℤ) (par : (h % 2 = 0 ∧ w % 4 = 0) ∨
    (h % 2 = 1 ∧ w % 2 = 1)) (near : |3*w-2*h^2| ≤ 2) :
    (h % 6 = 0 ∧ 3*w = 2*h^2) ∨
    ((h % 6 = 1 ∨ h % 6 = 5) ∧ 3*w = 2*h^2+1) := by
  rw [abs_le] at near
  have sq : h^2 = 6*(6*(h/6)^2+2*(h/6)*(h%6))+(h%6)^2 := by
    calc
      _ = (6*(h/6)+h%6)^2 := by congr 1; omega
      _ = _ := by ring
  have cases : h%6 = 0 ∨ h%6 = 1 ∨ h%6 = 2 ∨ h%6 = 3 ∨ h%6 = 4 ∨ h%6 = 5 := by omega
  rcases cases with a|a|a|a|a|a <;> rw [a] at sq <;> norm_num at sq <;> omega

#print axioms cancel
#print axioms cubic
#print axioms cell
#print axioms grid
end ExpSquare357
