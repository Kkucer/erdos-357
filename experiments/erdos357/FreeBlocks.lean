import Std
namespace FreeBlocks357

theorem discrepancy (p q s t : Int)
    (hp : -348 ≤ p ∧ p ≤ 455) (hq : -348 ≤ q ∧ q ≤ 455)
    (hs : -56 ≤ s ∧ s ≤ 0) (ht : -56 ≤ t ∧ t ≤ 0) :
    -859 ≤ q-p+t-s ∧ q-p+t-s ≤ 859 := by omega

theorem large (i j v e : Int) (hv : 256 ≤ v) (he : -859 ≤ e ∧ e ≤ 859) :
    ¬ 560*v ∣ v*(448*i+112*j+952*v-268)+e := by
  rintro ⟨k,hk⟩
  let d := 448*i+112*j+952*v-268-560*k
  have eq : v*d = -e := by unfold d; grind
  have alt : d ≤ -44 ∨ 12 ≤ d := by unfold d; omega
  rcases alt with neg | pos
  · have := Int.mul_le_mul_of_nonneg_left neg (show 0 ≤ v by omega)
    omega
  · have := Int.mul_le_mul_of_nonneg_left pos (show 0 ≤ v by omega)
    omega

theorem balance (x y z n hits : Nat) (h : x+2*y+z=4*n)
    (hh : 10*x+6*y+15*z ≤ hits) : 12*n ≤ hits := by omega

theorem flow (m x bad out hits : Nat) (e : x+bad+out=4*m)
    (b : bad ≤ 2*m) (h : 6*x ≤ hits) : 12*m ≤ hits+6*out := by omega

theorem phase (m n out hits : Nat) (hm : 144*m=83*n)
    (ho : 144*out ≤ 100*n) (h : 12*m ≤ hits+6*out) :
    11*n ≤ 4*hits := by omega

#print axioms discrepancy
#print axioms large
#print axioms balance
#print axioms flow
#print axioms phase
end FreeBlocks357
