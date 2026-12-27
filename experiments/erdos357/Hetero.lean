import Std
namespace Hetero357

def p : List Nat := [0,2,5,6,7,8,11,12,13,14,17,18,19,20,23,24,26,29,30,31,
  32,35,36,37,38,41,42,43,44,47,48,50,53,54,55,56,59,60,61,62,
  65,66,67,68,71,72,74,77,78,79,81,82,84,86,87,88,89,92,93,94]

def hits (d a b : Nat) (w : List Nat) : Nat :=
  let targets := w.map fun x => (x+b)%d
  ((List.range w.length).filter fun i =>
    let s := (((w++w).drop i).take 4).sum + 4*a
    targets.contains ((d-s%d)%d)).length

set_option maxRecDepth 10000
set_option maxHeartbeats 6000000
theorem phases : hits 96 0 0 p = 0 ∧ hits 96 32 32 p = 54 ∧ hits 96 64 64 p = 48 ∧
    hits 96 32 64 p = 0 ∧ hits 96 64 32 p = 0 := by decide +kernel

def abc := p ++ p.map (· + 96)
def localHits (k : Nat) := hits 64 0 0 (((abc.drop (40*k)).take 40).map (· % 64))
theorem cycle : localHits 0 = 25 ∧ localHits 1 = 16 ∧ localHits 2 = 23 ∧
    hits 192 0 0 abc = 0 := by decide +kernel

theorem excess (t q s : Nat) (h : 23*t<s) (g : s≤4*t+64*q) : 19*t<64*q := by omega

theorem flow (n e b h c d : Nat) (hs : e ≤ h+c) (bad : 95*b ≤ 16*n)
    (cov : 32*n ≤ 8*e+28*n+16*b+d) : 31*(320*n) ≤ 60800*(h+c+d) := by omega

theorem rowDiff (d p m k l z w j : Int) (hk : k-l=m*p) :
    p*(6*d*k+z)+(16*d+k)*j-(p*(6*d*l+w)+(16*d+l)*j) =
    p*(6*d*(m*p)+z-w+m*j) := by
  have : k=l+m*p := by omega
  rw [this]; grind

theorem bins (d p m z w j : Int) (hz : 0≤z ∧ z<d) (hw : 0≤w ∧ w<d)
    (hm : 0<m) (hj : 0≤j ∧ j<p) (h : m*p<d) :
    0 ≤ z-w+m*j+d ∧ z-w+m*j+d < 3*d := by
  have := Int.mul_nonneg (show 0≤m by omega) hj.1
  have := Int.mul_lt_mul_of_pos_left hj.2 hm
  omega

theorem capacity (k p d pairs : Nat) (h : k*k ≤ p*p*(k+2*pairs))
    (hp : p*pairs ≤ 3*d*d) : k*k ≤ p*p*k+6*p*d*d := by
  have bound := Nat.mul_le_mul_left (2*p) hp
  have eq : p*p*(k+2*pairs) = p*p*k+2*p*(p*pairs) := by grind
  have eq' : 2*p*(3*d*d)=6*p*d*d := by grind
  omega

#print axioms phases
#print axioms cycle
#print axioms excess
#print axioms flow
#print axioms rowDiff
#print axioms bins
#print axioms capacity
end Hetero357
