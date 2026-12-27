import Std

namespace Screen357

def block (x : Nat → Int) (i : Nat) : Nat → Int
  | 0 => 0
  | n+1 => x i + block x (i+1) n

def peak (x : Nat → Int) (i : Nat) : Nat → Int
  | 0 => 0
  | n+1 => max 0 (x i + peak x (i+1) n)

theorem spec (x : Nat → Int) (i n : Nat) :
    (∀ t ≤ n, block x i t ≤ peak x i n) ∧
    (∃ t ≤ n, block x i t = peak x i n) := by
  induction n generalizing i with
  | zero => simp [block, peak]
  | succ n ih =>
    obtain ⟨bound,t,ht,eq⟩ := ih (i+1)
    rw [peak]
    constructor
    · intro s hs
      cases s with
      | zero => rw [block]; omega
      | succ s =>
        rw [block]
        have := bound s (by omega)
        omega
    · by_cases h : x i + peak x (i+1) n ≤ 0
      · exact ⟨0, by omega, by rw [block]; omega⟩
      · exact ⟨t+1, by omega, by rw [block]; omega⟩

theorem periodic (x : Nat → Int) (p : Nat) (per : ∀ i, x (i+p) = x i)
    (i n : Nat) : peak x (i+p) n = peak x i n := by
  induction n generalizing i with
  | zero => rfl
  | succ n ih => rw [peak, peak, per, show i+p+1=i+1+p by omega, ih]

def good (x : Nat → Int) (p i : Nat) : Int := if peak x i p = 0 then 1 else 0

theorem estimate (x : Nat → Int) (p i n : Nat) (C : Int) (lo : ∀ j, -C ≤ x j) :
    peak x i p ≤ block x i n + peak x (i+n) p + C * block (good x p) i n := by
  induction n generalizing i with
  | zero => simp [block]
  | succ n ih =>
    have step : peak x i p ≤ x i + peak x (i+1) p + C * good x p i := by
      have z := (spec x (i+1) p).1 0 (by omega)
      rw [block] at z
      unfold good
      split
      · have := lo i
        omega
      · obtain ⟨t,ht,eq⟩ := (spec x i p).2
        cases t with
        | zero => rw [block] at eq; omega
        | succ t =>
          rw [block] at eq
          have := (spec x (i+1) p).1 t (by omega)
          omega
    have := ih (i+1)
    rw [block, block, Int.mul_add, show i+(n+1)=i+1+n by omega]
    omega

theorem screen (x : Nat → Int) (p : Nat) (C : Int) (per : ∀ i, x (i+p) = x i)
    (lo : ∀ j, -C ≤ x j) (avg : block x 0 p ≤ -(p : Int)) :
    (p : Int) ≤ C * block (good x p) 0 p ∧
    ∀ i, good x p i = 1 → ∀ t ≤ p, block x i t ≤ 0 := by
  have h := estimate x p 0 p C lo
  rw [periodic x p per] at h
  refine ⟨by omega, ?_⟩
  intro i hi t ht
  have := (spec x i p).1 t ht
  simp [good] at hi
  omega

theorem affine (g : Nat → Int) (a b : Int) (i n : Nat) :
    block (fun j => a*g j+b) i n = a*block g i n+b*n := by
  induction n generalizing i with
  | zero => simp [block]
  | succ n ih => rw [block, block, ih, Int.natCast_succ]; grind

theorem gapThree (g : Nat → Int) (p : Nat) (per : ∀ i, g (i+p) = g i)
    (bounds : ∀ i, 1 ≤ g i ∧ g i ≤ 3) :
    ∃ f : Nat → Int, (∀ i, f i = 0 ∨ f i = 1) ∧ (p : Int) ≤ 11 * block f 0 p ∧
      ((∀ i, f i = 1 → ∀ t ≤ p, 8*block g i t ≤ 15*t) ∨
       (∀ i, f i = 1 → ∀ t ≤ p, 13*(t : Int) ≤ 8*block g i t)) := by
  by_cases h : 4*block g 0 p ≤ 7*p
  · obtain ⟨count,ok⟩ := screen (fun i => 8*g i+(-15)) p 7
      (by intro i; rw [per]) (by intro i; have := bounds i; omega)
      (by rw [affine]; omega)
    refine ⟨good (fun i => 8*g i+(-15)) p, ?_, by omega, Or.inl ?_⟩
    · intro i; unfold good; split <;> simp
    · intro i hi t ht
      have := ok i hi t ht
      rw [affine] at this
      omega
  · obtain ⟨count,ok⟩ := screen (fun i => (-8)*g i+13) p 11
      (by intro i; rw [per]) (by intro i; have := bounds i; omega)
      (by rw [affine]; omega)
    refine ⟨good (fun i => (-8)*g i+13) p, ?_, count, Or.inr ?_⟩
    · intro i; unfold good; split <;> simp
    · intro i hi t ht
      have := ok i hi t ht
      rw [affine] at this
      omega

#print axioms screen
#print axioms gapThree
end Screen357
