import Std
namespace QuadPairs357

theorem cancel (a b k h u : Int) :
    u*(a*((k+h)^2-k^2)+b*h) - h*(a*((k+u)^2-k^2)+b*u) = a*h*u*(h-u) := by
  grind

theorem eliminate (g t v h u d a b k et ev e f m n : Int)
    (xt : t*g+et=a*((k+h)^2-k^2)+b*h+e+d*m)
    (yv : v*g+ev=a*((k+u)^2-k^2)+b*u+f+d*n) :
    (u*t-h*v)*g=a*h*u*(h-u)+u*(e-et)-h*(f-ev)+d*(u*m-h*n) := by
  have X : t*g=a*((k+h)^2-k^2)+b*h+e+d*m-et := by omega
  have Y : v*g=a*((k+u)^2-k^2)+b*u+f+d*n-ev := by omega
  rw [Int.sub_mul, Int.mul_assoc u, Int.mul_assoc h, X, Y]; grind

theorem adjacent (d h u x y : Int) (hd : 0<d) (hx : -d<x ∧ x<d)
    (hy : -d<y ∧ y<d) (ord : h<u) (eq : d*h+x=d*u+y) :
    u=h+1 ∧ 0<x ∧ y<0 := by
  have lo := Int.mul_le_mul_of_nonneg_left (show h+1≤u by omega) (Int.le_of_lt hd)
  rw [Int.mul_add,Int.mul_one] at lo
  by_cases e : u=h+1
  · omega
  have hi := Int.mul_le_mul_of_nonneg_left (show h+2≤u by omega) (Int.le_of_lt hd)
  rw [Int.mul_add,Int.mul_comm d 2] at hi; omega

theorem carry (a b h k l : Int) :
    (a*((k+h)^2-k^2)+b*h)-(a*((l+h+1)^2-l^2)+b*(h+1)) =
    2*a*(h*(k-l-1)-l)-a-b := by grind

theorem twoDirections (f b : Nat) (cover : 41≤f+b) (front : f<8) (back : b<8) :
    False := by omega

theorem perturbed (n e g lost hits : Nat) (kept : 2*n≤hits+lost)
    (cost : lost≤e+2*g*e) : 2*n≤hits+(1+2*g)*e := by
  rw [Nat.add_mul, Nat.one_mul]; omega

#print axioms twoDirections
#print axioms perturbed
#print axioms cancel
#print axioms eliminate
#print axioms adjacent
#print axioms carry
end QuadPairs357
