import Std
namespace RealWindows357

theorem pair (a b : Int) (h : a%3=1 ∧ b%3=2 ∨ a%3=2 ∧ b%3=1) :
    (a+b)%3=0 := by omega

theorem avoid (s y R k : Int) (hs : s%3=0) (hy : y%3≠0) (hr : R%3=0) :
    s-y ≠ k*R ∧ -s-y ≠ k*R := by
  have hk : (k*R)%3=0 := by rw [Int.mul_emod, hr]; simp
  omega

theorem marker (i j : Int) (hi : i%3=0) (hj : j=1 ∨ j=2) :
    (i-j)%3 ≠ 0 := by omega

theorem fill (a e q : Int) (hq : 0<q) (lo : q≤10*a)
    (hi : 1280*a≤133*q) (el : 2*a≤e) (eu : 32*e≤64*a+q) :
    q-a-e < q-2*a ∧ 3*(q-2*a)<4*(q-a-e) := by omega

theorem hinge (n holes hits t : Int) (h : n≤3+holes+hits) :
    max 0 (t-holes) ≤ max 0 (t+3-n) + max 0 hits := by omega

theorem twoScales (n n' n'' k h' m bad : Int)
    (x : n'≤3+16*k-n''+h') (y : n≤15+16*k-n''+bad+m) :
    max (n'-3-h') (n-15-bad-m) ≤ 16*k-n'' := by omega

theorem carry (s t R a b : Int) (eq : s+16*R*a= -(t+4*R*b)) :
    4*R ∣ s+t := by
  refine ⟨-4*a-b, ?_⟩
  grind

theorem lengths (p : Int) :
    3*(56*p+4)-2*(84*p-1)=14 ∧ 84*p-1=14*(6*p)-1 := by omega

theorem grid (n a b l c : Int) (h : 4*(n+a)+(n+b)=8*n+28*l-c) :
    16*(n+a)+4*(n+b)+4*c=32*n+112*l := by omega

theorem joint (x y z k u v both bad hits : Int) (hx : x-15≤u) (hy : y-3≤v)
    (hu : u+v-both≤16*k-z+bad+hits) : x+y+z≤16*k+18+bad+hits+both := by omega

#print axioms carry
#print axioms lengths
#print axioms grid
#print axioms joint
#print axioms pair
#print axioms avoid
#print axioms marker
#print axioms fill
#print axioms hinge
#print axioms twoScales
end RealWindows357
