import Std
namespace Polynomial357

theorem suffix (m t q : Nat) (endgap : 11 ≤ t)
    (covered : 40*m ≤ t+39) (bad : 19*t < 64*q) : 4*m ≤ q := by
  by_cases h : m = 1 <;> omega

theorem certificate : (503:Int)*4^18 < 2000*17289715936 := by decide +kernel

theorem aggregate (n b e hits v : Int) (hn : 0 ≤ n) (bad : 4*b ≤ n)
    (erase : e ≤ n+b+hits)
    (summed : 20*n*17289715936 ≤ 68719476736*(4*e)+4*v-4*v) :
    3*(320*n) ≤ 128000*hits := by omega

theorem repeated (p a h k s t q u v j l : Int)
    (hu : u = p*(2*a*h*k+q)+(l-j)*k)
    (hv : v = p*(2*a*h*(k+s)+q-t)+(l-j)*(k+s)) :
    v-u=p*(2*a*h*s-t)+(l-j)*s := by rw [hu,hv]; grind

theorem telescope (p e q h m slope j k : Int)
    (eq : m*q*slope = 2*p*e*h + q*(k-j)) :
    2*p*e*h-m*q*slope = q*(j-k) := by grind

theorem cubic (a b c h k s : Int) :
    let P := fun x : Int => a*x^3+b*x^2+c*x
    P (k+s+h)-P (k+s)-(P (k+h)-P k) =
      3*a*h*s^2+(6*a*h*k+3*a*h^2+2*b*h)*s := by
  dsimp; grind

theorem interpolate (u v a b x y d m n : Int)
    (hx : a*u^2+b*u=x+d*m) (hy : a*v^2+b*v=y+d*n) :
    u*v*(u-v)*a = v*x-u*y+d*(v*m-u*n) ∧
    u*v*(u-v)*b = u^2*y-v^2*x+d*(u^2*n-v^2*m) := by
  have ex : x=a*u^2+b*u-d*m := by omega
  have ey : y=a*v^2+b*v-d*n := by omega
  rw [ex,ey]; constructor <;> grind

#print axioms suffix
#print axioms certificate
#print axioms aggregate
#print axioms repeated
#print axioms telescope
#print axioms cubic
#print axioms interpolate
end Polynomial357
