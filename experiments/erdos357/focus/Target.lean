/-
Definitions HasDistinctSums and f from The Formal Conjectures Authors (2025),
Apache License 2.0, https://www.apache.org/licenses/LICENSE-2.0
FormalConjectures/ErdosProblems/357.lean, blob 1932ed3de67877903d64f68c65688b58c60ca05f.
Standalone reduction of parts.i; no assumption of its truth.
-/
import Mathlib.Analysis.Asymptotics.Defs
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Finset.Max
import Mathlib.Data.Int.Interval
import Mathlib.Data.Fintype.Card
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

namespace Erdos357
open Filter Asymptotics

def HasDistinctSums {ι α : Type*} [Preorder ι] [AddCommMonoid α] (a : ι → α) : Prop :=
  {J : Finset ι | (J : Set ι).OrdConnected}.InjOn (fun J ↦ ∑ x ∈ J, a x)

noncomputable def f (n : ℕ) : ℕ :=
  sSup {k : ℕ | ∃ a : Fin k → ℤ, Set.range a ⊆ Set.Icc 1 n ∧ StrictMono a ∧ HasDistinctSums a}

def Legal (n k : ℕ) : Prop :=
  ∃ a : Fin k → ℤ, Set.range a ⊆ Set.Icc 1 n ∧ StrictMono a ∧ HasDistinctSums a

theorem bounded (n : ℕ) : BddAbove {k | Legal n k} := by
  refine ⟨n, ?_⟩
  rintro k ⟨a, hr, hm, _⟩
  have h : Finset.univ.image a ⊆ Finset.Icc 1 (n : ℤ) := by
    intro x hx
    obtain ⟨i, _, rfl⟩ := Finset.mem_image.mp hx
    exact Finset.mem_Icc.mpr (hr ⟨i, rfl⟩)
  have hc := Finset.card_le_card h
  rw [Finset.card_image_of_injective _ hm.injective, Finset.card_univ,
    Fintype.card_fin, Int.card_Icc] at hc
  omega

theorem attained (n : ℕ) : Legal n (f n) := by
  apply Nat.sSup_mem (s := {k | Legal n k}) _ (bounded n)
  refine ⟨0, fun _ => 0, ?_, ?_, ?_⟩
  · rintro _ ⟨i, rfl⟩; exact Fin.elim0 i
  · intro i; exact Fin.elim0 i
  · intro s _ t _ _; ext i; exact Fin.elim0 i

def UniformExclusion : Prop :=
  ∀ K : ℕ, 0 < K → ∃ N : ℕ, ∀ n ≥ N, ∀ k, Legal n k → K*k < n

theorem target_iff :
    ((fun n ↦ (f n : ℝ)) =o[atTop] (fun n ↦ (n : ℝ))) ↔ UniformExclusion := by
  rw [isLittleO_iff]
  simp only [Real.norm_eq_abs, Nat.abs_cast]
  constructor
  · intro h K hK
    have hp : 0 < (K : ℝ) := by exact_mod_cast hK
    obtain ⟨N, hN⟩ := eventually_atTop.1 (h (c := 1/(2*K)) (by positivity))
    refine ⟨N+1, ?_⟩
    intro n hn k hk
    have hle : k ≤ f n := le_csSup (bounded n) hk
    have ha := hN n (by omega)
    rw [div_mul_eq_mul_div, one_mul, le_div_iff₀ (by positivity)] at ha
    have hkn : (k : ℝ) ≤ f n := by exact_mod_cast hle
    have hn' : 0 < (n : ℝ) := by exact_mod_cast (show 0 < n by omega)
    have : (K : ℝ)*k < n := by nlinarith [mul_le_mul_of_nonneg_left hkn hp.le]
    exact_mod_cast this
  · intro h c hc
    obtain ⟨m, hm⟩ := exists_nat_gt (1/c)
    have hm' : 0 < (m : ℝ) := lt_trans (by positivity) hm
    obtain ⟨N, hN⟩ := h m (by exact_mod_cast hm')
    refine eventually_atTop.2 ⟨N, ?_⟩
    intro n hn
    have hmn : (m : ℝ)*f n < n := by exact_mod_cast hN n hn (f n) (attained n)
    have h1 := (div_lt_iff₀ hc).mp hm
    have h2 := mul_le_mul_of_nonneg_right h1.le (show 0 ≤ (f n : ℝ) by positivity)
    nlinarith [mul_lt_mul_of_pos_left hmn hc]

#print axioms attained
#print axioms target_iff

open Finset

/-- Count by underlying set: steps must be in strictly increasing order. -/
noncomputable def family (n : ℕ) : Finset (Finset ℤ) := by
  classical
  exact (Icc 1 (n : ℤ)).powerset.filter fun s =>
    ∃ (k : ℕ) (a : Fin k → ℤ), StrictMono a ∧ HasDistinctSums a ∧ univ.image a = s

variable {k : ℕ}

def bit (b : Fin k → Fin 2) : ℕ → ℤ
  | 0 => 0
  | i+1 => if h : i < k then (b ⟨i,h⟩).val else 0

theorem bitBound (b : Fin k → Fin 2) (i : ℕ) : 0 ≤ bit b i ∧ bit b i ≤ 1 := by
  cases i with
  | zero => simp [bit]
  | succ i =>
    simp only [bit]
    split <;> omega

def noise (b : Fin k → Fin 2) (i : Fin k) : ℤ := bit b (i.val+1) - bit b i.val

theorem noiseBound (b : Fin k → Fin 2) (s : Finset (Fin k))
    (hs : (s : Set (Fin k)).OrdConnected) :
    -1 ≤ ∑ i ∈ s, noise b i ∧ ∑ i ∈ s, noise b i ≤ 1 := by
  by_cases hn : s.Nonempty
  · let l := s.min' hn
    let r := s.max' hn
    have hl : l ∈ s := min'_mem _ _
    have hr : r ∈ s := max'_mem _ _
    have lr : l.val ≤ r.val := Fin.le_def.mp (le_max' _ _ hl)
    have he : s.image Fin.val = Icc l.val r.val := by
      ext i
      constructor
      · intro hi
        obtain ⟨j,hj,rfl⟩ := mem_image.mp hi
        exact mem_Icc.mpr ⟨Fin.le_def.mp (min'_le _ _ hj), Fin.le_def.mp (le_max' _ _ hj)⟩
      · intro hi
        obtain ⟨hi1,hi2⟩ := mem_Icc.mp hi
        exact mem_image.mpr ⟨⟨i, by omega⟩, hs.out' hl hr ⟨hi1,hi2⟩, rfl⟩
    have hsum : ∑ i ∈ s, noise b i = bit b (r.val+1) - bit b l.val := by
      rw [← sum_Icc_sub lr, ← he, sum_image (fun _ _ _ _ e => Fin.ext e)]
      rfl
    rw [hsum]
    have := bitBound b (r.val+1)
    have := bitBound b l.val
    omega
  · simp [not_nonempty_iff_eq_empty.mp hn]

def liftBits (a : Fin k → ℤ) (b : Fin k → Fin 2) (i : Fin k) : ℤ := 3*a i + noise b i

theorem liftBound (a : Fin k → ℤ) (b : Fin k → Fin 2) (i : Fin k) :
    3*a i-1 ≤ liftBits a b i ∧ liftBits a b i ≤ 3*a i+1 := by
  unfold liftBits noise
  have := bitBound b i.val
  have := bitBound b (i.val+1)
  omega

theorem liftDistinct {a : Fin k → ℤ} (ha : HasDistinctSums a) (b : Fin k → Fin 2) :
    HasDistinctSums (liftBits a b) := by
  intro s hs t ht he
  have h₁ := noiseBound b s hs
  have h₂ := noiseBound b t ht
  simp only [liftBits, sum_add_distrib, ← mul_sum] at he
  apply ha hs ht
  change ∑ i ∈ s, a i = ∑ i ∈ t, a i
  omega

theorem liftInjective {a : Fin k → ℤ} (ha : StrictMono a) :
    Function.Injective (fun b => univ.image (liftBits a b)) := by
  intro b c h
  dsimp only at h
  have he (i : Fin k) : liftBits a b i = liftBits a c i := by
    have hm : liftBits a b i ∈ univ.image (liftBits a c) := by
      rw [← h]; exact mem_image_of_mem _ (mem_univ i)
    obtain ⟨j, _, hj⟩ := mem_image.mp hm
    have := liftBound a b i
    have := liftBound a c j
    have hij := ha.injective (show a i = a j by omega)
    exact hij.symm ▸ hj.symm
  have hb (n : ℕ) (hn : n ≤ k) : bit b n = bit c n := by
    induction n with
    | zero => rfl
    | succ n ih =>
      have h₀ := ih (by omega)
      have h₁ := he ⟨n, by omega⟩
      simp only [liftBits, noise] at h₁
      omega
  funext i
  have hi := hb (i.val+1) i.isLt
  simp [bit, i.isLt] at hi
  exact Fin.ext hi

theorem family_lower (n : ℕ) : 2 ^ f n ≤ (family (3*n+1)).card := by
  classical
  obtain ⟨a,hr,hm,hd⟩ := attained n
  have hs : univ.image (fun b => univ.image (liftBits a b)) ⊆ family (3*n+1) := by
    intro s h
    obtain ⟨b,_,rfl⟩ := mem_image.mp h
    apply mem_filter.mpr
    constructor
    · apply mem_powerset.mpr
      intro x hx
      obtain ⟨i,_,rfl⟩ := mem_image.mp hx
      obtain ⟨h₁,h₂⟩ := hr ⟨i,rfl⟩
      have := liftBound a b i
      apply mem_Icc.mpr
      omega
    · refine ⟨_,liftBits a b,?_,liftDistinct hd b,rfl⟩
      intro i j hij
      have := hm hij
      have := liftBound a b i
      have := liftBound a b j
      omega
  have hc := card_le_card hs
  rw [card_image_of_injective _ (liftInjective hm), card_univ] at hc
  simpa using hc

#print axioms liftDistinct
#print axioms family_lower

theorem family_pos (n : ℕ) : 0 < (family n).card := by
  classical
  apply card_pos.mpr
  refine ⟨∅, mem_filter.mpr ⟨by simp, 0, fun _ => 0, ?_, ?_, by simp⟩⟩
  · intro i; exact Fin.elim0 i
  · intro s _ t _ _; ext i; exact Fin.elim0 i

theorem family_weight (n : ℕ) {x : ℝ} (hx : 0 < x) (hx' : x ≤ 1) :
    ((family n).card : ℝ) * x ^ f n ≤ (1+x)^n := by
  classical
  calc
    _ = ∑ _s ∈ family n, x ^ f n := by simp
    _ ≤ ∑ s ∈ family n, x ^ s.card := by
      refine sum_le_sum ?_
      intro s hs
      obtain ⟨hs', k, a, hm, hd, rfl⟩ := mem_filter.mp hs
      have hh : Legal n k := by
        refine ⟨a, ?_, hm, hd⟩
        rintro _ ⟨i,rfl⟩
        exact mem_Icc.mp (mem_powerset.mp hs' (mem_image_of_mem a (mem_univ i)))
      rw [card_image_of_injective _ hm.injective, card_univ, Fintype.card_fin]
      exact pow_le_pow_of_le_one hx.le hx' (le_csSup (bounded n) hh)
    _ ≤ ∑ s ∈ (Icc 1 (n : ℤ)).powerset, x ^ s.card := by
      exact sum_le_sum_of_subset_of_nonneg (filter_subset _ _) (by intros; positivity)
    _ = _ := by
      have h := prod_one_add (f := fun _ : ℤ => x) (Icc 1 (n : ℤ))
      simpa [Int.card_Icc] using h.symm

noncomputable def logCount (n : ℕ) : ℝ := Real.log (family n).card

theorem logCount_upper (n : ℕ) {x : ℝ} (hx : 0 < x) (hx' : x ≤ 1) :
    logCount n ≤ n*x + f n * |Real.log x| := by
  have hp : 0 < ((family n).card : ℝ) := by exact_mod_cast family_pos n
  have hh := Real.log_le_log (by positivity) (family_weight n hx hx')
  rw [Real.log_mul hp.ne' (by positivity), Real.log_pow, Real.log_pow] at hh
  have h1 := Real.log_le_sub_one_of_pos (show 0 < 1+x by positivity)
  unfold logCount
  linarith [mul_le_mul_of_nonneg_left h1 (Nat.cast_nonneg (α := ℝ) n),
    mul_le_mul_of_nonneg_left (neg_le_abs (Real.log x)) (Nat.cast_nonneg (α := ℝ) (f n))]

theorem logCount_lower (n : ℕ) : (f n : ℝ) * Real.log 2 ≤ logCount (3*n+1) := by
  have hh : (2 : ℝ) ^ f n ≤ (family (3*n+1)).card := by exact_mod_cast family_lower n
  rw [← Real.log_pow]
  exact Real.log_le_log (by positivity) hh

#print axioms logCount_upper
#print axioms logCount_lower

theorem count_iff :
    ((fun n ↦ (f n : ℝ)) =o[atTop] (fun n ↦ (n : ℝ))) ↔
    (logCount =o[atTop] (fun n ↦ (n : ℝ))) := by
  have hn (n : ℕ) : 0 ≤ logCount n :=
    Real.log_nonneg (by exact_mod_cast (show 1 ≤ (family n).card from family_pos n))
  rw [isLittleO_iff, isLittleO_iff]
  simp only [Real.norm_eq_abs, Nat.abs_cast, abs_of_nonneg (hn _)]
  constructor
  · intro h c hc
    let x := min (c/2) 1
    have hx : 0 < x := by unfold x; positivity
    have hx' : x ≤ 1 := min_le_right _ _
    have hp : 0 < 2 * (1 + |Real.log x|) := by positivity
    filter_upwards [h (c := c / (2 * (1 + |Real.log x|))) (by positivity)] with n hn'
    rw [div_mul_eq_mul_div, le_div_iff₀ hp] at hn'
    apply (logCount_upper n hx hx').trans
    nlinarith [mul_le_mul_of_nonneg_left (show x ≤ c/2 from min_le_left _ _)
      (Nat.cast_nonneg (α := ℝ) n)]
  · intro h c hc
    have hp := Real.log_pos (show (1 : ℝ) < 2 by norm_num)
    obtain ⟨N,hN⟩ := eventually_atTop.mp (h (c := c * Real.log 2 / 4) (by positivity))
    refine eventually_atTop.mpr ⟨N+1, ?_⟩
    intro n hn'
    have h1 := (logCount_lower n).trans (hN (3*n+1) (by omega))
    push_cast at h1
    have h2 : (1 : ℝ) ≤ n := by exact_mod_cast (show 1 ≤ n by omega)
    apply le_of_mul_le_mul_right _ hp
    nlinarith [mul_le_mul_of_nonneg_left h2 (mul_pos hc hp).le]

#print axioms count_iff

/- W17. A label may exceed the multiplier. Only its successive increments
   must be small. We use the original OrdConnected definition, including ∅. -/
def labelStep (b : ℕ → ℤ) (i : Fin k) : ℤ := b (i.val + 1) - b i.val

def labelLift (C : ℕ) (a : Fin k → ℤ) (b : ℕ → ℤ) (i : Fin k) : ℤ :=
  C * a i + labelStep b i

theorem labelEndpoints (b : ℕ → ℤ) (s : Finset (Fin k))
    (hs : (s : Set (Fin k)).OrdConnected) :
    ∃ l r : ℕ, l ≤ k ∧ r ≤ k ∧ ∑ i ∈ s, labelStep b i = b r - b l := by
  by_cases hn : s.Nonempty
  · let l := s.min' hn
    let r := s.max' hn
    have hl : l ∈ s := min'_mem _ _
    have hr : r ∈ s := max'_mem _ _
    have lr : l.val ≤ r.val := Fin.le_def.mp (le_max' _ _ hl)
    have he : s.image Fin.val = Icc l.val r.val := by
      ext i
      constructor
      · intro hi
        obtain ⟨j,hj,rfl⟩ := mem_image.mp hi
        exact mem_Icc.mpr ⟨Fin.le_def.mp (min'_le _ _ hj), Fin.le_def.mp (le_max' _ _ hj)⟩
      · intro hi
        obtain ⟨hi1,hi2⟩ := mem_Icc.mp hi
        exact mem_image.mpr ⟨⟨i, by omega⟩, hs.out' hl hr ⟨hi1,hi2⟩, rfl⟩
    refine ⟨l.val, r.val+1, by omega, by omega, ?_⟩
    rw [← sum_Icc_sub lr, ← he, sum_image (fun _ _ _ _ e => Fin.ext e)]
    rfl
  · exact ⟨0,0,by omega,by omega,by simp [not_nonempty_iff_eq_empty.mp hn]⟩

/-- Congruent pair sums of labels have the same unordered pair of actual values. -/
def labelSidon (C k : ℕ) (b : ℕ → ℤ) : Prop :=
  ∀ i ≤ k, ∀ j ≤ k, ∀ u ≤ k, ∀ v ≤ k,
    (C : ℤ) ∣ (b i + b j) - (b u + b v) →
      (b i = b u ∧ b j = b v) ∨ (b i = b v ∧ b j = b u)

/-- W18 permits equal pair sums. Only the recovery of the sum is required. -/
def labelDecode (C k : ℕ) (b : ℕ → ℤ) : Prop :=
  ∀ i ≤ k, ∀ j ≤ k, ∀ u ≤ k, ∀ v ≤ k,
    (C : ℤ) ∣ (b i + b j) - (b u + b v) → b i + b j = b u + b v

theorem labelSidon.decode {C : ℕ} {b : ℕ → ℤ} (hb : labelSidon C k b) :
    labelDecode C k b := by
  intro i hi j hj u hu v hv h
  rcases hb i hi j hj u hu v hv h with ⟨h,h'⟩ | ⟨h,h'⟩ <;> omega

theorem decodeMultiple {C : ℕ} (hC : 0 < C) {a : Fin k → ℤ}
    {b : ℕ → ℤ} (hb : labelDecode C k b) {s t : Finset (Fin k)}
    (hs : (s : Set (Fin k)).OrdConnected) (ht : (t : Set (Fin k)).OrdConnected)
    (d : ℤ) (he : (∑ i ∈ s, labelLift C a b i) = (∑ i ∈ t, labelLift C a b i) + C*d) :
    (∑ i ∈ s, a i) = (∑ i ∈ t, a i) + d := by
  obtain ⟨l,r,hl,hr,h₁⟩ := labelEndpoints b s hs
  obtain ⟨u,v,hu,hv,h₂⟩ := labelEndpoints b t ht
  simp only [labelLift, sum_add_distrib, ← mul_sum, h₁, h₂] at he
  have hd : (C : ℤ) ∣ (b r + b u) - (b v + b l) := by
    refine ⟨(∑ i ∈ t, a i) + d - ∑ i ∈ s, a i, ?_⟩
    rw [mul_sub, mul_add]
    linarith
  have heq : b r - b l = b v - b u := by
    have := hb r hr u hu v hv l hl hd
    omega
  apply mul_left_cancel₀ (show (C : ℤ) ≠ 0 by omega)
  rw [mul_add]
  linarith

theorem decodeDistinct {C : ℕ} (hC : 0 < C) {a : Fin k → ℤ} (ha : HasDistinctSums a)
    {b : ℕ → ℤ} (hb : labelDecode C k b) : HasDistinctSums (labelLift C a b) := by
  intro s hs t ht he
  apply ha hs ht
  simpa using decodeMultiple (a := a) hC hb hs ht 0 (by simpa using he)

theorem labelDistinct {C : ℕ} (hC : 0 < C) {a : Fin k → ℤ} (ha : HasDistinctSums a)
    {b : ℕ → ℤ} (hb : labelSidon C k b) : HasDistinctSums (labelLift C a b) :=
  decodeDistinct hC ha hb.decode

theorem decodeLegal {n C : ℕ} (hC : 0 < C) {a : Fin k → ℤ}
    (hr : Set.range a ⊆ Set.Icc 1 n) (hm : StrictMono a) (hd : HasDistinctSums a)
    {b : ℕ → ℤ} (hb : labelDecode C k b)
    (hs : ∀ i : Fin k, 2 * |labelStep b i| < (C : ℤ)) :
    Set.range (labelLift C a b) ⊆ Set.Icc 1 (↑(2*C*n) : ℤ) ∧
    StrictMono (labelLift C a b) ∧ HasDistinctSums (labelLift C a b) := by
  have hc : 0 < (C : ℤ) := by omega
  refine ⟨?_, ?_, decodeDistinct hC hd hb⟩
  · rintro _ ⟨i,rfl⟩
    obtain ⟨h₁,h₂⟩ := hr ⟨i,rfl⟩
    have hl := mul_le_mul_of_nonneg_left h₁ hc.le
    have hu := mul_le_mul_of_nonneg_left h₂ hc.le
    have hp := hs i
    have hm₁ := neg_le_abs (labelStep b i)
    have hm₂ := le_abs_self (labelStep b i)
    unfold labelLift
    constructor <;> push_cast <;> nlinarith
  · intro i j hij
    have h := mul_le_mul_of_nonneg_left (show a i + 1 ≤ a j by have := hm hij; omega) hc.le
    unfold labelLift
    linarith [hs i, hs j, le_abs_self (labelStep b i), neg_le_abs (labelStep b j)]

theorem labelLegal {n C : ℕ} (hC : 0 < C) {a : Fin k → ℤ}
    (hr : Set.range a ⊆ Set.Icc 1 n) (hm : StrictMono a) (hd : HasDistinctSums a)
    {b : ℕ → ℤ} (hb : labelSidon C k b)
    (hs : ∀ i : Fin k, 2 * |labelStep b i| < (C : ℤ)) :
    Set.range (labelLift C a b) ⊆ Set.Icc 1 (↑(2*C*n) : ℤ) ∧
    StrictMono (labelLift C a b) ∧ HasDistinctSums (labelLift C a b) :=
  decodeLegal hC hr hm hd hb.decode hs

theorem decodeAlign (C d I J U t : ℤ) {x y : ℤ} (h : y = x + d) :
    C*y + (U+J-I+t) - (C*d+U) = (C*x + J - I) + t := by
  rw [h, mul_add]
  omega

theorem labelAlign (C d I J U : ℤ) {x y : ℤ} (h : y = x + d) :
    C*y + (U+J-I+1) - (C*d+U) = (C*x + J - I) + 1 :=
  decodeAlign C d I J U 1 h

#print axioms labelEndpoints
#print axioms labelDistinct
#print axioms labelLegal
#print axioms labelAlign
#print axioms decodeDistinct
#print axioms decodeLegal
#print axioms decodeAlign
#print axioms decodeMultiple

namespace Cube

/-- Three cases: an input, a ramp (including its top), and a right output.
    `D e` stores eight times the original shift at the slot identified by `e`. -/
structure Digit where
  a : ℤ
  s : ℤ
  e : ℤ
  r : ℤ

def Valid (A B M L : ℤ) (D : ℤ → ℤ) (x : Digit) : Prop :=
  -A < 4*x.s ∧ 4*x.s ≤ A ∧ 0 ≤ x.e ∧ 2*x.e < B ∧
    ((x.a = 0 ∧ x.s = 0 ∧ x.r = 0 ∧ M ∣ x.e) ∨
     (x.a = 1 ∧ x.e = 0 ∧ x.r = x.s) ∨
     (x.a = 1 ∧ L ≤ x.e ∧ x.e < 2*L ∧ ¬ M ∣ x.e ∧ x.r = 0 ∧ x.s = D x.e))

def recover (M L : ℤ) (D : ℤ → ℤ) (a s e : ℤ) : ℤ :=
  if a = 0 then 0 else if a = 1 then (if M ∣ e then s else 0)
  else if e = 0 then s else if e < 2*L then s - D e else 0

theorem recover_pair {A B M L : ℤ} {D : ℤ → ℤ} {x y : Digit}
    (hx : Valid A B M L D x) (hy : Valid A B M L D y) :
    recover M L D (x.a+y.a) (x.s+y.s) (x.e+y.e) = x.r+y.r := by
  obtain ⟨_,_,_,_,hx⟩ := hx
  obtain ⟨_,_,_,_,hy⟩ := hy
  unfold recover
  rcases hx with ⟨xa,xs,xr,xe⟩ | ⟨xa,xe,xr⟩ | ⟨xa,xl,xu,xn,xr,xs⟩ <;>
    rcases hy with ⟨ya,ys,yr,ye⟩ | ⟨ya,ye,yr⟩ | ⟨ya,yl,yu,yn,yr,ys⟩ <;>
    simp_all only [zero_add, add_zero, Int.reduceAdd, Int.reduceEq, if_true, if_false]
  all_goals try split_ifs <;> first | omega | skip
  all_goals first
    | exact (yn ((dvd_add_right xe).mp (by assumption))).elim
    | exact (xn ((dvd_add_left ye).mp (by assumption))).elim

def tail (A B : ℤ) (x : Digit) : ℤ := B * (A*x.a + x.s) + x.e

def pack (A B P : ℤ) (x : Digit) : ℤ := P*x.r + tail A B x

private theorem noCarry {b v x y : ℤ} (hx : 0 ≤ x) (hx' : x < b)
    (hy : 0 ≤ y) (hy' : y < b) (h : b*v = x-y) : x = y := by
  rcases lt_trichotomy v 0 with hv | hv | hv
  · have := mul_le_mul_of_nonneg_left (show v ≤ -1 by omega) (show 0 ≤ b by omega)
    linarith
  · subst v; simp at h; omega
  · have := mul_le_mul_of_nonneg_left (show 1 ≤ v by omega) (show 0 ≤ b by omega)
    linarith

theorem pack_decode {A B M L : ℤ} {D : ℤ → ℤ} {P C : ℕ} (hP : C = 8*P)
    (g : ℕ → Digit) (hg : ∀ i ≤ k, Valid A B M L D (g i))
    (ht : ∀ i ≤ k, 0 ≤ tail A B (g i) ∧ 2*tail A B (g i) < (P : ℤ)) :
    labelDecode C k (fun i => pack A B P (g i)) := by
  intro i hi j hj u hu v hv hd
  obtain ⟨z,hz⟩ := hd
  rw [hP] at hz
  push_cast at hz
  simp only [pack] at hz ⊢
  have h₁ := ht i hi
  have h₂ := ht j hj
  have h₃ := ht u hu
  have h₄ := ht v hv
  have ht' : tail A B (g i) + tail A B (g j) = tail A B (g u) + tail A B (g v) := by
    apply noCarry (b := (P : ℤ)) (v := 8*z-(g i).r-(g j).r+(g u).r+(g v).r)
      (by omega) (by omega) (by omega) (by omega)
    linarith
  have hxi := hg i hi
  have hxj := hg j hj
  have hxu := hg u hu
  have hxv := hg v hv
  have hs : (g i).s + (g j).s = (g u).s + (g v).s ∧
      (g i).e + (g j).e = (g u).e + (g v).e ∧
      (g i).a + (g j).a = (g u).a + (g v).a := by
    unfold Valid at hxi hxj hxu hxv
    unfold tail at ht'
    have he : (g i).e + (g j).e = (g u).e + (g v).e := by
      apply noCarry (b := B)
        (v := (A*(g u).a+(g u).s)+(A*(g v).a+(g v).s)-(A*(g i).a+(g i).s)-(A*(g j).a+(g j).s))
        (by omega) (by omega) (by omega) (by omega)
      linarith
    have hmid : (A*(g i).a+(g i).s)+(A*(g j).a+(g j).s) =
        (A*(g u).a+(g u).s)+(A*(g v).a+(g v).s) := by
      apply mul_left_cancel₀ (show B ≠ 0 by omega)
      linarith
    have hs' : (g i).s + (g j).s = (g u).s + (g v).s := by
      have hcenter := noCarry (b := 2*A) (v := (g i).a+(g j).a-(g u).a-(g v).a)
        (x := A-2*((g i).s+(g j).s)) (y := A-2*((g u).s+(g v).s))
        (by omega) (by omega) (by omega) (by omega) (by linarith)
      omega
    refine ⟨hs', he, ?_⟩
    apply mul_left_cancel₀ (show A ≠ 0 by omega)
    linarith
  have hr := recover_pair hxi hxj
  rw [hs.1, hs.2.1, hs.2.2, recover_pair hxu hxv] at hr
  linarith [congrArg (fun x : ℤ => (P : ℤ)*x) hr]

#print axioms recover_pair
#print axioms pack_decode
end Cube

/-- W31: at a common target shift, all cells of all blocks share one
lookup table indexed by the two input labels modulo C. -/
theorem decodeTable {C : ℕ} (hC : 0 < C) {b : ℕ → ℤ} (hb : labelDecode C k b)
    (t : ℤ) : ∃ (color : ℕ → Fin C) (D : Fin C → Fin C → ℤ),
    ∀ i ≤ k, ∀ j ≤ k, ∀ u ≤ k, ∀ v ≤ k, ∀ d : ℤ,
      C*d + b v - b u = b j - b i + t → D (color i) (color j) = d := by
  classical
  have hc : 0 < (C : ℤ) := by omega
  let color : ℕ → Fin C := fun i => ⟨(b i % (C : ℤ)).toNat, by
    have := Int.emod_lt_of_pos (b i) hc
    omega⟩
  have same : ∀ i ≤ k, ∀ j ≤ k, color i = color j → b i = b j := by
    intro i hi j hj hij
    have he := congrArg Fin.val hij
    simp only [color] at he
    have hm : b i % (C : ℤ) = b j % (C : ℤ) := by
      have := Int.emod_nonneg (b i) hc.ne'
      have := Int.emod_nonneg (b j) hc.ne'
      omega
    have hd : (C : ℤ) ∣ (b i + b i) - (b j + b i) := by
      refine ⟨b i / (C : ℤ) - b j / (C : ℤ), ?_⟩
      rw [mul_sub]
      linarith [Int.emod_add_mul_ediv (b i) C, Int.emod_add_mul_ediv (b j) C]
    linarith [hb i hi i hi j hj i hi hd]
  let R (x y : Fin C) (d : ℤ) : Prop := ∃ i ≤ k, ∃ j ≤ k, ∃ u ≤ k, ∃ v ≤ k,
    color i = x ∧ color j = y ∧ C*d + b v - b u = b j - b i + t
  let D (x y : Fin C) := if h : ∃ d, R x y d then Classical.choose h else 0
  refine ⟨color, D, ?_⟩
  intro i hi j hj u hu v hv d he
  have h : ∃ z, R (color i) (color j) z := ⟨d,i,hi,j,hj,u,hu,v,hv,rfl,rfl,he⟩
  unfold D
  rw [dif_pos h]
  obtain ⟨i',hi',j',hj',u',hu',v',hv',ei,ej,he'⟩ := Classical.choose_spec h
  rw [same i' hi' i hi ei, same j' hj' j hj ej] at he'
  have hd : (C : ℤ) ∣ (b v + b u') - (b v' + b u) := by
    refine ⟨Classical.choose h - d, ?_⟩
    rw [mul_sub]
    linarith
  apply mul_left_cancel₀ hc.ne'
  linarith [hb v hv u' hu' v' hv' u hu hd]

#print axioms decodeTable
end Erdos357
