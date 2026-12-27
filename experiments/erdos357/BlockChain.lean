import Std
namespace BlockChain357

theorem firstOne (q : Int) :
    5*(20*q*q+8*q+1)=4*(5*q+1)^2+1 := by grind

theorem firstFour (q : Int) :
    5*(20*q*q+32*q+13)=4*(5*q+4)^2+1 := by grind

theorem lastOne (q : Int) :
    5*(7+20*q*q+40*q)=4*(5*q+1)^2+32*(5*q+1)-1 := by grind

theorem same (v d x y : Int) (hv : 2 ∣ v)
    (hx : 5*x=4*(v*d)^2+1) (hy : 5*y=4*v^2+1) :
    8*v ∣ 5*(x-y) := by
  obtain ⟨k,hk⟩ := hv
  exact ⟨k*(d*d-1), by grind⟩

theorem opposite (v d x y z : Int) (hv : 2 ∣ v)
    (h : 5*(x+y)=4*(v*d)^2+4*v^2+32*v*z) :
    8*v ∣ 5*(x+y) := by
  obtain ⟨k,hk⟩ := hv
  exact ⟨k*(d*d+1)+4*z, by grind⟩

theorem cancelFive (v x a b : Int) (bez : 5*a+8*v*b=1)
    (h : 8*v ∣ 5*x) : 8*v ∣ x := by
  obtain ⟨k,hk⟩ := h
  have := congrArg (fun t => t*x) bez
  have := congrArg (fun t => a*t) hk
  exact ⟨a*k+b*x, by grind⟩

theorem suffix (x y z : Int) (dec : y<x) (future : x<z) : y<z := by omega

theorem residual (x y : Int) (hx : 0≤x ∧ x<8) (hy : 0≤y ∧ y<8)
    (h : (x+y)%4=0) : 8*(min x 5+min y 5)≤5*(x+y)+24 := by omega

theorem margin : 11*220 > (1152 : Nat) := by decide

theorem residue (k : Int) :
    (128*k+307)%32=19 ∧ 128*k+307= -(32*(-4*k-10)+13) := by omega

#print axioms residue
#print axioms firstOne
#print axioms firstFour
#print axioms lastOne
#print axioms same
#print axioms opposite
#print axioms cancelFive
#print axioms suffix
#print axioms residual
#print axioms margin
end BlockChain357
