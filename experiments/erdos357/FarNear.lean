import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace FarNear357

-- A nonzero cleared coefficient that is a multiple of t costs at least t.
theorem coefficientCost {ι : Type} (s : Finset ι) (a : ι → ℤ) (t : ℤ)
    (div : ∀ i ∈ s, t ∣ a i) (nz : ∃ i ∈ s, a i ≠ 0) :
    t ≤ ∑ i ∈ s, |a i| := by
  obtain ⟨i, hi, ne⟩ := nz
  have hd : t ∣ |a i| := by
    rcases le_total 0 (a i) with h|h
    · rw [abs_of_nonneg h]; exact div i hi
    · rw [abs_of_nonpos h]; exact dvd_neg.mpr (div i hi)
  exact le_trans (Int.le_of_dvd (abs_pos.mpr ne) hd)
    (Finset.single_le_sum (f := fun j => |a j|) (fun j _ => abs_nonneg _) hi)

theorem farNode (r s t : ℝ) (hr : 0 < r) (ht : r < t) (hs : 2*t ≤ s) :
    t*(s-t) ≥ t*(s-r)/2 := by
  nlinarith [mul_nonneg (show 0 ≤ t by linarith) (show 0 ≤ s-2*t+r by linarith)]

theorem residual (q W a b t u v : ℝ) (E : ℝ)
    (h : |q*W - (a*t+b*t^2)| ≤ E) :
    |q*W-t*(u+v*t)| ≤ E + |a-u| * |t| + |b-v| * |t|^2 := by
  have id : q*W-t*(u+v*t) = q*W-(a*t+b*t^2)+(a-u)*t+(b-v)*t^2 := by ring
  rw [id, ← abs_mul, ← abs_pow, ← abs_mul]
  exact (abs_add_le _ _).trans (add_le_add_left
    ((abs_add_le _ _).trans (add_le_add_left h _)) _)

theorem jetShift (f g h j t : ℝ) :
    (g + t*(h-g) + t*(t-1)/2*(j-2*h+g)) -
    (f + (t+1)*(g-f) + (t+1)*t/2*(h-2*g+f)) =
    t*(t-1)/2*(j-3*h+3*g-f) := by ring

theorem threeCells (e u k : ℝ) (hk : 1 ≤ k) (lo : -(1/2) < e)
    (hi : e < 1/2 - k/2 - |u|) :
    |e| < 1/2 ∧ |e + k/2 - u| < 1/2 ∧ |e + k/2 + u| < 1/2 := by
  have h₁ := le_abs_self u
  have h₂ := neg_le_abs u
  simp only [abs_lt]
  constructor
  · constructor <;> linarith
  · constructor <;> constructor <;> linarith

theorem uniqueCell (z a : ℤ) (p : ℝ) (hz : |(z : ℝ)-p| ≤ 1/2)
    (ha : |p-(a : ℝ)| < 1/2) : z = a := by
  obtain ⟨l,r⟩ := abs_le.mp hz
  obtain ⟨u,v⟩ := abs_lt.mp ha
  have h : (z : ℝ) < (a : ℝ) + 1 := by linarith
  have g : (a : ℝ) < (z : ℝ) + 1 := by linarith
  have h' : z < a+1 := by exact_mod_cast h
  have g' : a < z+1 := by exact_mod_cast g
  omega

theorem gridWidth (p q : ℤ) (h : p < 2*q) : 1 ≤ 2*q-p := by omega

#print axioms threeCells
#print axioms uniqueCell
#print axioms gridWidth
#print axioms coefficientCost
#print axioms farNode
#print axioms residual
#print axioms jetShift
end FarNear357
