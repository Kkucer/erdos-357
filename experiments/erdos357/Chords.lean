import Std
namespace Chords357

theorem rankStep (d a k h u v : Int) (hd : 0<d) (ha : d<a ∧ a≤3*d)
    (hu : 0≤u ∧ u<d) (hv : 0≤v ∧ v<d)
    (step : d*(k+h)+v=d*k+u+a) : 1≤h ∧ h≤3 := by
  rw [Int.mul_add] at step
  constructor
  · by_cases hh : 1≤h
    · exact hh
    have := Int.mul_le_mul_of_nonneg_left (show h≤0 by omega) (Int.le_of_lt hd)
    rw [Int.mul_zero] at this; omega
  · by_cases hh : h≤3
    · exact hh
    have := Int.mul_le_mul_of_nonneg_left (show 4≤h by omega) (Int.le_of_lt hd)
    rw [Int.mul_comm d 4] at this; omega

theorem eliminate (D t g base h z err d m : Int) (u v w f : Int)
    (long : t*g=base*h+z+err) (short : u*g=base*v+w+f)
    (linear : D*h=v) (congr : D*z-w=d*m) :
    (D*t-u)*g=d*m+D*err-f := by
  rw [Int.sub_mul, Int.mul_assoc, long, short, ← linear, ← congr]; grind

theorem quadraticWeights (x y h : Int) :
    x*y*(y-x)*h = h*y*(y-h)*x+h*x*(h-x)*y ∧
    x*y*(y-x)*h^2 = h*y*(y-h)*x^2+h*x*(h-x)*y^2 := by
  constructor <;> grind

theorem determinantExponent (r : Int) (hr : 1≤r) :
    r*(r+1)-r+(3*r+7)*r ≤ 11*r^2 := by
  have h := Int.mul_nonneg (show 0≤r by omega) (show 0≤r-1 by omega)
  grind

theorem projection (i j : Int) (hj : 0<j) (h : 16*i≤23*j) : 2*i<3*j := by omega

theorem twoSides (n b f r : Nat) (hf : f≤4*n) (hr : r≤4*n)
    (cover : 41*b≤f+r) : 5*b≤n := by omega

theorem certificate : (515:Int)*4^18 < 2000*17717270836 := by decide +kernel

theorem flow (n b j : Nat) (bad : 5*b≤n)
    (balance : 515*(5*n)≤2000*(n+b+j)) : 7*(320*n)≤25600*j := by omega

#print axioms rankStep
#print axioms eliminate
#print axioms quadraticWeights
#print axioms determinantExponent
#print axioms projection
#print axioms twoSides
#print axioms certificate
#print axioms flow
end Chords357
