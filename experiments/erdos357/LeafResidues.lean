import Std

namespace Leaf357

theorem fourierMass (n count err : Int) (eq : 11*count=n+err)
    (bound : -n ≤ 2*err) : n ≤ 22*count := by omega

theorem blockMass (n len count : Int) (width : len ≤ 4*n)
    (good : n ≤ 22*count) : len ≤ 88*count := by omega

theorem matched (L count bad edge lost : Int) (hL : 0 ≤ L)
    (hits : 11*L-lost ≤ 88*count) (holes : 500*bad ≤ L) :
    44*L ≤ 440*(count-11*bad-edge)+5*lost+440*edge := by omega

theorem digitProduct (j : Int) :
    (11-2*j)*(2*j-9) = 1-4*(j-5)*(j-5) := by grind

theorem digitSum :
    ((List.range 11).map (fun (k : Nat) => (11-2*(k:Int))*(2*(k:Int)-9))).sum = -429 := by
  decide

def label (B a L i : Nat) : Nat :=
  ((List.range a).map (fun k => 2^k * (2*((i*B^k)%L)/L))).sum

def signedSum (B a : Nat) (v : List Int) : Int :=
  let L := 11*B^a
  let sign := fun i => v[label B a L i]?.getD 0
  ((List.range L).map (fun i => sign i * sign (11*i))).sum

set_option maxRecDepth 10000 in
set_option maxHeartbeats 4000000 in
theorem twoCopies : signedSum 4 3 [-1,1,-1,1,1,-1,-1,1] = -16 := by
  decide +kernel

set_option maxRecDepth 10000 in
set_option maxHeartbeats 4000000 in
theorem threeCopies : signedSum 6 2 [-1,1,1,-1] = -36 := by
  decide +kernel

theorem period (q : Int) : 11*(6*q)=2*(5*5+8)*q := by omega

theorem avoid (x c q t s : Int) (lo : 1 ≤ s) (hi : s ≤ 10) :
    11*x+55-c*(66*q) ≠ 11*t+s := by
  rw [← Int.mul_assoc, Int.mul_comm c 66, Int.mul_assoc]
  omega

theorem triple (a b c d t : Int) (x : b-a=1 ∨ b-a=4)
    (y : c-b=1 ∨ c-b=4) (z : d-c=1 ∨ d-c=4) :
    (a+b-t)%3=0 ∨ (b+c-t)%3=0 ∨ (c+d-t)%3=0 := by omega

theorem reverse (i j i' j' : Int) (hi : i < i') (hj : j' < j) :
    78*(j'+2)-52*i' < 78*(j+2)-52*i := by omega

theorem coprime (p : Int) :
    (1-30*p)*(52*p+3) + (1+20*p)*(78*p-2) = 1 := by grind

theorem grid (N s t c H : Int) (line : 3*(N+s)+2*(N+t)=8*N+26*H-c) :
    3*(N+s)+2*(N+t)+c=8*N+26*H := by omega

#print axioms triple
#print axioms reverse
#print axioms coprime
#print axioms grid
#print axioms fourierMass
#print axioms blockMass
#print axioms matched
#print axioms digitProduct
#print axioms digitSum
#print axioms twoCopies
#print axioms threeCopies
#print axioms period
#print axioms avoid
end Leaf357
