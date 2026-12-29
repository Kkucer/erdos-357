import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Data.Rat.Lemmas
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The finite doubling obstruction in log_recurrence.md, §2.
The recurrence is normalized to have constant coefficient one.
The input B is the recurrence extension, restricted to nonnegative indices. -/
namespace Log357

open Finset

def Rec (d : ℕ) (a : ℕ → ℚ) (f : ℕ → ℚ) : Prop :=
  ∀ x, f x = ∑ i ∈ range d, a i * f (x + (i+1))

theorem back (d l : ℕ) (f : ℕ → ℚ)
    (step : ∀ x, (∀ i, 1 ≤ i → i ≤ d → f (x+i) = 0) → f x = 0)
    (block : ∀ x, l ≤ x → x < l+d → f x = 0) :
    ∀ x, x < l+d → f x = 0 := by
  induction l with
  | zero => exact fun x hx => block x (Nat.zero_le _) hx
  | succ l ih =>
    have hl : f l = 0 := step l (fun i hi hd => block (l+i) (by omega) (by omega))
    have hb : ∀ x, l ≤ x → x < l+d → f x = 0 := by
      intro x hx hxd
      by_cases he : x = l
      · exact he ▸ hl
      · exact block x (by omega) (by omega)
    intro x hx
    by_cases he : x < l+d
    · exact ih hb x he
    · by_cases hxl : x = l
      · exact hxl ▸ hl
      · exact block x (by omega) hx

/-- Eliminate odd indices by applying the recurrence with alternating signs. -/
theorem evenStep {d : ℕ} {a f : ℕ → ℚ} (hf : Rec d a f) (x : ℕ)
    (h : ∀ k, 1 ≤ k → k ≤ d → f (2*(x+k)) = 0) : f (2*x) = 0 := by
  let s : ℕ → ℚ := fun i => if i % 2 = 0 then 1 else -1
  have alt : f (2*x) = ∑ i ∈ range d, s i * a i * f (2*x+(i+1)) := by
    rw [hf (2*x)]
    refine sum_congr rfl ?_
    intro i hi
    have hid := mem_range.mp hi
    by_cases he : i % 2 = 0
    · simp [s, he]
    · rw [show 2*x+(i+1) = 2*(x+(i+1)/2) by omega, h _ (by omega) (by omega)]
      simp
  let w : ℕ → ℕ → ℚ := fun i j => s i * a i * (a j * f (2*x+(i+1)+(j+1)))
  have hw : f (2*x) = ∑ i ∈ range d, ∑ j ∈ range d, w i j := by
    rw [alt]
    refine sum_congr rfl ?_
    intro i _
    rw [hf (2*x+(i+1)), mul_sum]
  have neg : f (2*x) = -f (2*x) := by
    rw [hw, ← sum_neg_distrib, sum_comm]
    refine sum_congr rfl ?_
    intro i hi
    rw [← sum_neg_distrib]
    refine sum_congr rfl ?_
    intro j hj
    have hid := mem_range.mp hi
    have hjd := mem_range.mp hj
    unfold w
    rw [show 2*x+(j+1)+(i+1) = 2*x+(i+1)+(j+1) by omega]
    by_cases he : (i+j) % 2 = 0
    · rw [show 2*x+(i+1)+(j+1) = 2*(x+(i+j+2)/2) by omega, h _ (by omega) (by omega)]
      simp
    · have hs : s j = -s i := by
        unfold s
        split_ifs <;> first | omega | norm_num
      rw [hs]
      ring
  linarith

/-- A zero-sum recurrence cannot agree with a nonzero doubling increment
on a block of length 2d. -/
theorem doubling {d l : ℕ} (hd : 0 < d) (a B : ℕ → ℚ) (b : ℚ)
    (hs : ∑ i ∈ range d, a i = 1) (hb : Rec d a B)
    (he : ∀ n, l ≤ n → n < l+2*d → B (2*n) = B n + b) : b = 0 := by
  let Z : ℕ → ℚ := fun x => B (2*x) - B x - b
  let H : ℕ → ℚ := fun x => B x - ∑ i ∈ range d, a i * B (x+2*(i+1))
  have hr : Rec d a H := by
    intro x
    unfold H
    simp only [mul_sub, sum_sub_distrib, ← hb x]
    congr 1
    simp only [mul_sum]
    rw [sum_comm]
    refine sum_congr rfl ?_
    intro i _
    rw [hb (x+2*(i+1)), mul_sum]
    refine sum_congr rfl ?_
    intro j _
    rw [show x+2*(i+1)+(j+1) = x+(j+1)+2*(i+1) by omega]
    ring
  have hz (x : ℕ) : H (2*x) = Z x - ∑ i ∈ range d, a i * Z (x+(i+1)) := by
    unfold Z H
    simp only [mul_sub, sum_sub_distrib, ← hb x, ← sum_mul, hs, one_mul, Nat.mul_add]
    ring
  have hz0 : ∀ n, l ≤ n → n < l+2*d → Z n = 0 := by
    intro n hn hn'
    unfold Z
    rw [he n hn hn']
    ring
  have zeros : ∀ x, x < l+d → H (2*x) = 0 := by
    apply back d l (fun x => H (2*x)) (evenStep hr)
    intro x hx hx'
    rw [hz, hz0 x hx (by omega), sum_eq_zero, sub_zero]
    intro i hi
    have := mem_range.mp hi
    rw [hz0 _ (by omega) (by omega), mul_zero]
  have below : ∀ k, k ≤ l → ∀ n, n < l+d → l ≤ n+k → Z n = 0 := by
    intro k
    induction k with
    | zero => intro _ n hn hk; exact hz0 n (by omega) (by omega)
    | succ k ih =>
      intro hk n hn hnk
      by_cases hnl : l ≤ n
      · exact hz0 n hnl (by omega)
      have hsum : ∑ i ∈ range d, a i * Z (n+(i+1)) = 0 := by
        apply sum_eq_zero
        intro i hi
        have := mem_range.mp hi
        rw [ih (by omega) _ (by omega) (by omega), mul_zero]
      have := hz n
      rw [zeros n hn, hsum, sub_zero] at this
      exact this.symm
  have h0 := below l le_rfl 0 (by omega) (by omega)
  simpa [Z] using h0

#print axioms evenStep
#print axioms doubling
end Log357
