import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Finset.Max
import Mathlib.Data.Finset.Powerset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite vector inequalities in W27. We use a discrete subset minimizer;
the certificate does not need to be normalized before applying Cauchy. -/
namespace Gram357
open Finset
noncomputable section
variable {ι α β γ : Type*} [Fintype α] [Fintype β] [Fintype γ]

def dot (u v : α → ℝ) : ℝ := ∑ a, u a * v a

def total (s : Finset ι) (v : ι → α → ℝ) : α → ℝ := fun a => ∑ i ∈ s, v i a

theorem expand (s : Finset ι) (v : ι → α → ℝ) :
    dot (total s v) (total s v) = ∑ i ∈ s, ∑ j ∈ s, dot (v i) (v j) := by
  unfold dot total
  simp only [sum_mul]
  simp only [mul_sum]
  rw [sum_comm]
  exact sum_congr rfl fun _ _ => sum_comm

theorem select (s : Finset ι) (v : ι → α → ℝ) (hv : ∀ i ∈ s, dot (v i) (v i) ≤ 1)
    (b : ℝ) (hb : 0 ≤ b) :
    ∃ q ⊆ s, dot (total q v) (total q v) ≤ (2*b+1)*s.card ∧
      ∀ i ∈ s, i ∉ q → b ≤ dot (v i) (total q v) := by
  classical
  let cost := fun q : Finset ι => dot (total q v) (total q v) - (2*b+1)*q.card
  obtain ⟨q,hq,hmin⟩ := exists_min_image s.powerset cost ⟨∅,mem_powerset.mpr (empty_subset _)⟩
  have sub := mem_powerset.mp hq
  refine ⟨q,sub,?_,?_⟩
  · have h := hmin ∅ (mem_powerset.mpr (empty_subset _))
    have he : cost ∅ = 0 := by simp [cost, dot, total]
    rw [he] at h
    exact (sub_nonpos.mp h).trans (mul_le_mul_of_nonneg_left
      (Nat.cast_le.mpr (card_le_card sub)) (by positivity))
  · intro i hi hn
    have h := hmin (insert i q) (mem_powerset.mpr (insert_subset hi sub))
    have he : dot (total (insert i q) v) (total (insert i q) v) =
        dot (total q v) (total q v) + 2*dot (v i) (total q v) + dot (v i) (v i) := by
      unfold dot total
      simp only [sum_insert hn]
      rw [mul_sum, ← sum_add_distrib, ← sum_add_distrib]
      exact sum_congr rfl fun a _ => by ring
    simp only [cost, he, card_insert_of_notMem hn, Nat.cast_add, Nat.cast_one] at h
    linarith [hv i hi]

def three (x : α → ℝ) (y : β → ℝ) (z : γ → ℝ) : α × β × γ → ℝ :=
  fun a => x a.1 * y a.2.1 * z a.2.2

theorem dot_three (x x' : α → ℝ) (y y' : β → ℝ) (z z' : γ → ℝ) :
    dot (three x y z) (three x' y' z') = dot x x' * dot y y' * dot z z' := by
  simp only [dot, three, Fintype.sum_prod_type]
  rw [sum_mul, sum_mul]
  apply sum_congr rfl
  intro a _
  rw [mul_sum (univ : Finset β), sum_mul]
  apply sum_congr rfl
  intro b _
  rw [mul_sum]
  apply sum_congr rfl
  intro c _
  ring

theorem triangle (s : Finset ι) (x : ι → α → ℝ) (y : ι → β → ℝ) (z : ι → γ → ℝ)
    (u : α → ℝ) (v : β → ℝ) (w : γ → ℝ) (b : ℝ) (hb : 0 ≤ b)
    (hx : ∀ i ∈ s, b ≤ dot (x i) u) (hy : ∀ i ∈ s, b ≤ dot (y i) v)
    (hz : ∀ i ∈ s, b ≤ dot (z i) w) :
    ((s.card : ℝ) * b^3)^2 ≤
      (∑ i ∈ s, ∑ j ∈ s, dot (x i) (x j) * dot (y i) (y j) * dot (z i) (z j)) *
        (dot u u * dot v v * dot w w) := by
  let a := fun i => three (x i) (y i) (z i)
  let q := three u v w
  have h : (s.card : ℝ)*b^3 ≤ dot (total s a) q := by
    have he : dot (total s a) q = ∑ i ∈ s, dot (a i) q := by
      simp only [dot, total, sum_mul]
      exact sum_comm
    rw [he, ← nsmul_eq_mul, ← sum_const]
    apply sum_le_sum
    intro i hi
    unfold a q
    rw [dot_three, pow_succ, sq]
    exact mul_le_mul (mul_le_mul (hx i hi) (hy i hi) hb (hb.trans (hx i hi))) (hz i hi) hb
      (mul_nonneg (hb.trans (hx i hi)) (hb.trans (hy i hi)))
  have hc : dot (total s a) q ^ 2 ≤ dot (total s a) (total s a) * dot q q := by
    simpa only [dot, sq] using sum_mul_sq_le_sq_mul_sq univ (total s a) q
  have ht := (pow_le_pow_left₀ (by positivity) h 2).trans hc
  rw [expand] at ht
  simpa only [a, q, dot_three] using ht

/-- Sum over the three inner differences; the kernels need only have
one bounded marginal each. -/
theorem path (k : α → β → ℝ) (l : α → γ → ℝ) (m : γ → ℝ)
    (hk : ∀ a, ∑ b, k a b ≤ 1) (hl : ∀ c, ∑ a, l a c ≤ 1) (hm : ∑ c, m c ≤ 1)
    (pl : ∀ a c, 0 ≤ l a c) (pm : ∀ c, 0 ≤ m c) :
    (∑ c, ∑ a, ∑ b, k a b * l a c * m c) ≤ 1 := by
  refine le_trans (sum_le_sum ?_) hm
  intro c _
  calc
    _ ≤ ∑ a, l a c * m c := by
      apply sum_le_sum
      intro a _
      rw [← sum_mul, ← sum_mul]
      exact mul_le_mul_of_nonneg_right (mul_le_of_le_one_left (pl a c) (hk a)) (pm c)
    _ ≤ _ := by rw [← sum_mul]; exact mul_le_of_le_one_left (pm c) (hl c)

/-- On a fixed outer difference, each triple of inner differences appears
at most R times. The bound is independent of the three range sizes. -/
theorem fiber [DecidableEq (γ × α × β)] (s : Finset ι) (g : ι → γ × α × β) (R : ℝ)
    (hr : 0 ≤ R) (mult : ∀ t, ((s.filter fun i => g i = t).card : ℝ) ≤ R)
    (k : α → β → ℝ) (l : α → γ → ℝ) (m : γ → ℝ)
    (hk : ∀ a, ∑ b, k a b ≤ 1) (hl : ∀ c, ∑ a, l a c ≤ 1) (hm : ∑ c, m c ≤ 1)
    (pk : ∀ a b, 0 ≤ k a b) (pl : ∀ a c, 0 ≤ l a c) (pm : ∀ c, 0 ≤ m c) :
    (∑ i ∈ s, k (g i).2.1 (g i).2.2 * l (g i).2.1 (g i).1 * m (g i).1) ≤ R := by
  let f : γ × α × β → ℝ := fun t => k t.2.1 t.2.2 * l t.2.1 t.1 * m t.1
  have h : ∑ t, f t ≤ 1 := by
    simp only [Fintype.sum_prod_type, f]
    exact path k l m hk hl hm pl pm
  change (∑ i ∈ s, f (g i)) ≤ R
  rw [← sum_fiberwise_of_maps_to (t := univ) (g := g) (fun _ _ => mem_univ _)]
  refine le_trans ?_ (mul_le_of_le_one_right hr h)
  rw [mul_sum]
  refine sum_le_sum fun t _ => ?_
  have he : (∑ i ∈ s with g i = t, f (g i)) = ∑ _i ∈ s with g _i = t, f t := by
    refine sum_congr rfl fun i hi => ?_
    rw [(mem_filter.mp hi).2]
  rw [he, sum_const, nsmul_eq_mul]
  exact mul_le_mul_of_nonneg_right (mult t) (mul_nonneg (mul_nonneg (pk ..) (pl ..)) (pm _))

#print axioms expand
#print axioms select
#print axioms dot_three
#print axioms triangle
#print axioms path
#print axioms fiber
end
end Gram357
