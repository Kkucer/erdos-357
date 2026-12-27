import Std
namespace LocalLaw357

theorem spacing (i j t h g f : Int) (next : i+t≤j) (row : h≤3*t)
    (incr : j-i≤f-g) : h≤3*(f-g) := by omega

theorem rationalSpacing (i j t q g f : Int) (next : i+t≤j) (den : q≤t)
    (incr : j-i≤f-g) : q≤f-g := by omega

theorem sameCarry (D x y c d z u v E : Int)
    (first : D*x=c+u+d*z) (last : D*y=c+v+d*z)
    (lo : -E≤u) (hi : v≤E) : D*(y-x)≤2*E := by
  rw [Int.mul_sub]; omega

theorem localCancel (u h b x y f g e r : Int)
    (short : x=b*h+f+e) (long : y=b*u+g+r) :
    u*x-h*y=u*f-h*g+u*e-h*r := by rw [short,long]; grind

theorem offsets (i : Int) (odd : i%2=1) :
    ((i+3)-6*i)%10=8 ∧ (i-6*(i+3))%10=7 ∧ (i+3)%2=0 := by omega

theorem pairs (n empty hits : Nat) (holes : empty≤2*n)
    (cover : 5*n≤empty+hits) : 3*n≤hits := by omega

theorem switchValue (g s x y z d : Int) (a : g=d+y-x) (b : g+s=2*d+z-y) :
    3*(y-x)-(z-x)=g-s := by omega

theorem switchCount (m r d n p : Int) (hm : 0≤m) (hd : 0≤d)
    (floor : 4*r≤m ∧ m≤8*r) (runs : (m-2*r)*r≤n*d)
    (alt : n≤2*(p+1)) : m*m≤32*d*(p+1) := by
  have x := Int.mul_le_mul_of_nonneg_right floor.2 hm
  have y := Int.mul_le_mul_of_nonneg_right (show m≤2*(m-2*r) by omega) (show 0≤r by omega)
  have z := Int.mul_le_mul_of_nonneg_right alt hd
  grind

theorem powers (L H B : Int) :
    let N := L*H
    let W := L*N
    let A := W*L
    W^2 * (L*W + (L*W*A + W*B)*H) =
      N*(L^6*H^2 + L^9*H^4 + B*L^5*H^3) := by
  dsimp; grind

theorem oldPowers (L B : Int) :
    let W := L^3
    let A := L^4
    L*W^2*(L*W*A+W*B)=L^2*(L^13+L^8*B) := by dsimp; grind

#print axioms powers
#print axioms oldPowers
#print axioms switchValue
#print axioms switchCount
#print axioms spacing
#print axioms rationalSpacing
#print axioms sameCarry
#print axioms localCancel
#print axioms offsets
#print axioms pairs
end LocalLaw357
