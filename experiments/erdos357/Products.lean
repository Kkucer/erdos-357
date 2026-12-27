import Std
namespace Products357

theorem quotient (a b p q u : Int) (ha : a=p*u) (hb : b=q*u) :
    q*a=p*b := by rw [ha,hb]; grind

theorem concentrated (x y c m : Int) (a : 3*m<4*x) (b : 3*m<4*y)
    (h : 4*c≤m) : 5*m<4*(x+y-c) := by omega

theorem quadratic (u v i t : Int) :
    u*(i+t)^2+v*(i+t)-(u*i^2+v*i)=t*(u*(2*i+t)+v) := by grind

theorem factor (i j x y : Int) (h : j-i ∣ y-x) : j-i ∣ j*y-i*x := by
  obtain ⟨a,ha⟩ := h
  refine ⟨j*a+x, ?_⟩
  have : y=(j-i)*a+x := by omega
  rw [this]; grind

theorem forced (x y u v : Int) (a : 40<x ∧ x<y ∧ y<46) (b : x+y=83)
    (c : 47<u ∧ u<v ∧ v<52) (d : u+v=101) :
    115+x=156 ∧ 291+u=341 ∧ 291+u=497-(115+x) := by omega

#print axioms quotient
#print axioms concentrated
#print axioms quadratic
#print axioms factor
#print axioms forced
end Products357
