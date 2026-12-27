import Std
namespace Zero64

def v : List Nat := [1,2,3,4,7,9,12,13,14,15,17,18,19,21,22,25,28,29,30,31,
  33,34,35,36,39,42,43,45,46,47,49,50,51,52,55,57,60,61,62,63]
def point (i : Nat) := v[i%40]!
def win (y : Nat → Nat) (i : Nat) : Nat → Nat
  | 0 => 0
  | n+1 => win y i n + y (i+n)

theorem reduction (y : Nat → Nat) (hy : ∀ i, y i % 64 = point i)
    (i n : Nat) : win y i n % 64 = win point (i%40) n % 64 := by
  induction n with
  | zero => rfl
  | succ n ih =>
    have hp : point (i+n) = point (i%40+n) := by
      unfold point
      rw [Nat.mod_add_mod]
    rw [win, win, Nat.add_mod, ih, hy, hp, Nat.add_mod (win point _ n)]
    simp

set_option maxRecDepth 10000
set_option maxHeartbeats 8000000
theorem table (i : Fin 40) : win point i 40 % 64 = 0 ∧
    ¬ (64 - win point i 4 % 64) % 64 ∈ v ∧
    ¬ win point i 16 % 64 ∈ v ∧ ¬ (64 - win point i 24 % 64) % 64 ∈ v := by
  revert i; decide +kernel

theorem add (y : Nat → Nat) (i n m : Nat) :
    win y i (n+m) = win y i n + win y (i+n) m := by
  induction m with
  | zero => simp [win]
  | succ m ih =>
    change win y i (n+m) + y (i+(n+m)) = win y i n + (win y (i+n) m + y ((i+n)+m))
    rw [ih, Nat.add_assoc, Nat.add_assoc]

theorem shorten (y : Nat → Nat) (hy : ∀ i, y i % 64 = point i) (i n : Nat) :
    win y i n % 64 = win point (i%40) (n%40) % 64 := by
  induction n using Nat.strongRecOn with
  | ind n ih =>
    by_cases h : n < 40
    · rw [Nat.mod_eq_of_lt h, reduction y hy]
    have t : win y (i+(n-40)) 40 % 64 = 0 := by
      rw [reduction y hy]; exact (table ⟨_,Nat.mod_lt _ (by decide : 0<40)⟩).1
    conv => lhs; arg 1; arg 3; rw [show n = n-40+40 by omega]
    rw [add, Nat.add_mod, t, Nat.add_zero, Nat.mod_mod, ih (n-40) (by omega)]
    rw [show (n-40)%40=n%40 by omega]

theorem lengths (a : Nat) (ha : 1 ≤ a) :
    (a%2=1 ∧ (4^a%40=4 ∨ 4^a%40=24)) ∨ (a%2=0 ∧ 4^a%40=16) := by
  induction a with
  | zero => omega
  | succ a ih =>
    by_cases h : a=0
    · subst a; decide
    specialize ih (by omega)
    rw [Nat.pow_succ, Nat.mul_mod]; omega

theorem avoids (y : Nat → Nat) (hy : ∀ i, y i % 64 = point i)
    (i j a R : Nat) (ha : 1 ≤ a) (hr : 64 ∣ R) :
    ¬ (if a%2=1 then R ∣ win y i (4^a) + y j else win y i (4^a) % R = y j % R) := by
  have hj : y j % 64 ∈ v := by
    rw [hy]; unfold point
    have h : j%40 < v.length := by change j%40 < 40; omega
    simp only [getElem!_pos, h]; exact List.getElem_mem _
  obtain ⟨_,p,q,r⟩ := table ⟨i%40,by omega⟩
  have s := shorten y hy i (4^a)
  change win y i (4^a) % 64 = win point (i%40) (4^a%40) % 64 at s
  intro he
  split at he
  · have z := Nat.mod_eq_zero_of_dvd (Nat.dvd_trans hr he)
    have eq : y j % 64 = (64 - win y i (4^a)%64)%64 := by omega
    rw [eq,s] at hj
    rcases lengths a ha with ⟨_,h|h⟩ | ⟨_,_⟩
    · rw [h] at hj; exact p hj
    · rw [h] at hj; exact r hj
    · omega
  · have z := congrArg (· % 64) he
    simp only [Nat.mod_mod_of_dvd _ hr] at z
    have h : 4^a%40=16 := by have := lengths a ha; omega
    rw [← z,s,h] at hj; exact q hj

theorem flow (n e b h c d : Nat) (strong : 4*e ≤ h+c) (bad : 11*b ≤ 4*n)
    (cover : 32*n ≤ 8*e+24*n+16*b+d) : 3*(320*n) ≤ 880*(h+c+d) := by omega

#print axioms reduction
#print axioms add
#print axioms shorten
#print axioms lengths
#print axioms table
#print axioms avoids
#print axioms flow
end Zero64
