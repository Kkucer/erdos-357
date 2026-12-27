import Std

namespace Rows357

def win (a : Nat → Nat) (i : Nat) : Nat → Nat
  | 0 => 0
  | r+1 => win a i r + a (i+r)

private theorem winBounds (a : Nat → Nat) (i r d : Nat)
    (h : ∀ j < i+r, 0 < a j ∧ a j ≤ d) :
    r ≤ win a i r ∧ win a i r ≤ r*d := by
  induction r with
  | zero => simp [win]
  | succ r ih =>
    have e := ih (fun j hj => h j (by omega))
    have f := h (i+r) (by omega)
    rw [win, Nat.succ_mul]
    omega

private theorem reserve (f : Nat → Nat) (n : Nat) (pool : List Nat)
    (hin : ∀ i < n, f i ∈ pool)
    (inj : ∀ i < n, ∀ j < n, f i = f j → i = j) :
    ∃ rest : List Nat, rest.length + n = pool.length ∧
      ∀ x ∈ pool, (∀ i < n, x ≠ f i) → x ∈ rest := by
  induction n with
  | zero => exact ⟨pool, by simp, fun _ hx _ => hx⟩
  | succ n ih =>
    obtain ⟨rest, size, keep⟩ := ih (fun i hi => hin i (by omega))
      (fun i hi j hj => inj i (by omega) j (by omega))
    have mem := keep (f n) (hin n (by omega)) (by
      intro i hi eq
      have := inj n (by omega) i (by omega) eq
      omega)
    refine ⟨rest.erase (f n), ?_, ?_⟩
    · rw [List.length_erase_of_mem mem]
      have := List.length_pos_of_mem mem
      omega
    · intro x hx ne
      exact (List.mem_erase_of_ne (ne n (by omega))).mpr
        (keep x hx (fun i hi => ne i (by omega)))

private theorem pack (f : Nat → Nat → Nat) (b : Nat → Nat)
    (rs pool : List Nat) (nd : rs.Nodup)
    (hin : ∀ r ∈ rs, ∀ i < b r, f r i ∈ pool)
    (inj : ∀ r ∈ rs, ∀ i < b r, ∀ s ∈ rs, ∀ j < b s,
      f r i = f s j → r = s ∧ i = j) : (rs.map b).sum ≤ pool.length := by
  induction rs generalizing pool with
  | nil => simp
  | cons r rs ih =>
    obtain ⟨nr, tail⟩ := List.nodup_cons.mp nd
    obtain ⟨rest, size, keep⟩ := reserve (f r) (b r) pool (hin r (by simp))
      (fun i hi j hj eq => (inj r (by simp) i hi r (by simp) j hj eq).2)
    have bound := ih rest tail (by
      intro s hs j hj
      apply keep _ (hin s (by simp [hs]) j hj)
      intro i hi eq
      have e := (inj s (by simp [hs]) j hj r (by simp) i hi eq).1
      exact nr (e ▸ hs))
      (fun s hs i hi t ht => inj s (by simp [hs]) i hi t (by simp [ht]))
    rw [List.map_cons, List.sum_cons]
    omega

/-- `P r` counts a prefix whose values are at most `X/r`.
    The injectivity hypothesis only concerns lengths in `[1,L]`. -/
theorem prefixBudget (a P : Nat → Nat) (k X L : Nat)
    (hp : ∀ r, 1 ≤ r → r ≤ L → P r ≤ k ∧ ∀ j < P r, 0 < a j ∧ a j ≤ X/r)
    (distinct : ∀ r i s j, 1 ≤ r → r ≤ L → i+r ≤ k → 1 ≤ s → s ≤ L → j+s ≤ k →
      win a i r = win a j s → r = s ∧ i = j) :
    ((List.range' 1 L).map (fun r => P r + 1 - r)).sum ≤ X := by
  have hr : ∀ r ∈ List.range' 1 L, 1 ≤ r ∧ r ≤ L := by
    intro r mem
    obtain ⟨i, hi, eq⟩ := List.mem_range'.mp mem
    omega
  suffices ((List.range' 1 L).map (fun r => P r + 1 - r)).sum ≤
      (List.range' 1 X).length by simpa using this
  apply pack (fun r i => win a i r) _ _ _ (List.nodup_range')
  · intro r mem i hi
    have h := hr r mem
    obtain ⟨_, vals⟩ := hp r h.1 h.2
    have w := winBounds a i r (X/r) (fun j hj => vals j (by omega))
    have := Nat.mul_div_le X r
    exact List.mem_range'.mpr ⟨win a i r - 1, by omega, by omega⟩
  · intro r mr i hi s ms j hj
    have u := hr r mr
    have v := hr s ms
    have x := (hp r u.1 u.2).1
    have y := (hp s v.1 v.2).1
    exact distinct r i s j u.1 u.2 (by omega) v.1 v.2 (by omega)

#print axioms prefixBudget

/-- Each row has `p` entries; only the upper bound at each row end is needed. -/
theorem rowBudget (a : Nat → Nat) (T m p L : Nat)
    (rows : ∀ t ≤ T, ∀ j < t*p, 0 < a j ∧ a j ≤ t*m)
    (distinct : ∀ r i s j, 1 ≤ r → r ≤ L → i+r ≤ T*p → 1 ≤ s → s ≤ L → j+s ≤ T*p →
      win a i r = win a j s → r = s ∧ i = j) :
    ((List.range' 1 L).map (fun r => T/r*p + 1 - r)).sum ≤ T*m := by
  apply prefixBudget a (fun r => T/r*p) (T*p) (T*m) L _ distinct
  intro r hr _
  have ht := Nat.div_le_self T r
  refine ⟨Nat.mul_le_mul_right p ht, ?_⟩
  intro j hj
  obtain ⟨pos, bound⟩ := rows _ ht j hj
  refine ⟨pos, Nat.le_trans bound ((Nat.le_div_iff_mul_le hr).mpr ?_)⟩
  rw [Nat.mul_assoc, Nat.mul_comm m r, ← Nat.mul_assoc]
  exact Nat.mul_le_mul_right m (Nat.div_mul_le_self T r)

#print axioms rowBudget
end Rows357
