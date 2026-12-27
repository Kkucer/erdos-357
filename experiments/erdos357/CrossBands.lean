import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace CrossBands357

theorem central (k b c x t : ℝ) :
    (k/2*(x+t)^2+b*(x+t)+c)-(k/2*(x-t)^2+b*(x-t)+c) =
     2*t*(k*x+b) := by ring

theorem phase (k b x t m θ Z : ℝ) (hb : t*b = k*(m+θ)) (hx : t*x = Z-m) :
    2*t*(k*x+b) = 2*k*(Z+θ) := by
  calc
    _ = 2*(k*(t*x)+t*b) := by ring
    _ = _ := by rw [hb,hx]; ring

theorem windowError (a b A B E : ℝ) (ha : |a-A| ≤ E) (hb : |b-B| ≤ E) :
    |(a-b)-(A-B)| ≤ 2*E := by
  rw [show a-b-(A-B) = (a-A)-(b-B) by ring]
  exact (abs_sub _ _).trans (by linarith)

theorem separated (a b v w : ℝ) (ha : |a-v| ≤ 1.01) (hb : |b-w| ≤ 1.01)
    (gap : 7 < |v-w|) : a ≠ b := by
  intro he
  subst b
  rw [abs_sub_comm] at ha
  linarith [abs_sub_le v a w]

-- j is twice the combined integer and half-integer shift of two centers.
theorem halfGrid (j : ℤ) (r e δ : ℝ) (hs : r ≤ 1/4)
    (he : |e| ≤ δ) : r-δ ≤ |(j : ℝ)/2+r+e| := by
  have h : r ≤ |(j : ℝ)/2+r| := by
    rcases le_or_gt 0 j with hj|hj
    · have h0 : (0 : ℝ) ≤ j := by exact_mod_cast hj
      linarith [le_abs_self ((j : ℝ)/2+r)]
    · have h1 : j ≤ -1 := by omega
      have h2 : (j : ℝ) ≤ -1 := by exact_mod_cast h1
      linarith [neg_le_abs ((j : ℝ)/2+r)]
  have ht := abs_sub ((j : ℝ)/2+r+e) e
  rw [add_sub_cancel_right] at ht
  linarith

theorem logGap (t u d : ℝ) (hu : 0 < u) (ht : u < t) (ratio : 4*t < 5*u)
    (hd : 49 ≤ 50*t*d) : 7 < 10*u*d := by
  have h : 0 < d := by
    by_contra! h
    nlinarith [mul_nonpos_of_nonneg_of_nonpos (hu.trans ht).le h]
  nlinarith [mul_lt_mul_of_pos_right ratio h]

#print axioms central
#print axioms phase
#print axioms windowError
#print axioms separated
#print axioms halfGrid
#print axioms logGap
end CrossBands357
