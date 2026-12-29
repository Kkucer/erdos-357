import Mathlib.Algebra.Order.BigOperators.Ring.Finset

namespace Stream357
open Finset

-- L is cumulative loss.  The two local hypotheses are the conclusions
-- required from the external finite check, which is not formalized here.
theorem elevenLoss (L : ℕ → ℕ) (M : ℕ)
    (mono : Monotone L)
    (six : ∀ i, i+6 ≤ M → L i < L (i+6))
    (link : ∀ i, i+11 ≤ M → L i = L (i+5) → L (i+6) = L (i+11) →
      L (i+6) ≠ L (i+5) + 1) (i : ℕ) (hi : i+11 ≤ M) :
    L i + 2 ≤ L (i+11) := by
  have h₁ := six i (by omega)
  have h₂ : L (i+5) < L (i+11) := six (i+5) (by omega)
  have h₃ : L i ≤ L (i+5) := mono (by omega)
  have h₄ : L (i+6) ≤ L (i+11) := mono (by omega)
  by_contra h
  apply link i hi <;> omega

theorem blockLoss (L : ℕ → ℕ) (M : ℕ) (mono : Monotone L)
    (eleven : ∀ i, i+11 ≤ M → L i + 2 ≤ L (i+11)) :
    2*(M/11) ≤ L M := by
  have aux (k : ℕ) (hk : 11*k ≤ M) : 2*k ≤ L (11*k) := by
    induction k with
    | zero => simp
    | succ k ih =>
      rw [Nat.mul_succ] at hk ⊢
      exact le_trans (Nat.add_le_add_right (ih (by omega)) 2) (eleven _ hk)
  exact le_trans (aux (M/11) (by omega)) (mono (by omega))

theorem streamBudget (P r L : ℕ → ℕ) (M : ℕ)
    (start : P 0 ≤ 17) (initial : L 0 = 0) (mono : Monotone L)
    (step : ∀ i, i < M → L (i+1) + r i + P (i+1) = L i + 51 + P i)
    (six : ∀ i, i+6 ≤ M → L i < L (i+6))
    (link : ∀ i, i+11 ≤ M → L i = L (i+5) → L (i+6) = L (i+11) →
      L (i+6) ≠ L (i+5) + 1) :
    11 * (∑ i ∈ range M, r i) ≤ 559*M + 209 := by
  have lb := blockLoss L M mono (elevenLoss L M mono six link)
  have telescope (k : ℕ) (hk : k ≤ M) :
      (∑ i ∈ range k, r i) + L k + P k = 51*k + P 0 := by
    induction k with
    | zero => simp [initial]
    | succ k ih =>
      rw [sum_range_succ]
      have before := ih (by omega)
      have now := step k hk
      omega
  have total := telescope M le_rfl
  omega

#print axioms elevenLoss
#print axioms blockLoss
#print axioms streamBudget
end Stream357
