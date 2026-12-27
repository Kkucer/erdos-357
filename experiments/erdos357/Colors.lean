import Std

namespace Colors357

theorem iterStep (A H s x u : Int) :
    A*(u*x-H*(u-1)*s)-(A-1)*H*s = A*u*x-H*(A*u-1)*s := by grind

theorem flip (f : Int → Int) (x y : Int) (a : f x = 1) (b : f y = -1) :
    x ≠ y := by grind

theorem spliceStep (P q n R x T : Int) :
    (1+n*P)*x+n*R+P*q*T+(P*x+R+n*P*q) =
    (1+(n+1)*P)*x+(n+1)*R+P*q*(T+n) := by grind

theorem correction (x y s h k m q t n R P T w : Int)
    (hit : (1+n*P)*x-h*s = y+k*(m+q*t))
    (offset : q*w = n*R+P*q*T+k*q*t) :
    (1+n*P)*x+n*R+P*q*T = y+q*w+h*s+k*m := by grind

theorem projection (u i j x y : Int) (hu : 0 < u) (hi : 0 < i)
    (rank : i ≤ x) (hit : u*x = y) (good : y < u*j) : 2*i < 3*j := by
  have := Int.mul_le_mul_of_nonneg_left rank (Int.le_of_lt hu)
  have : i < j := Int.lt_of_mul_lt_mul_left (by omega : u*i < u*j) (Int.le_of_lt hu)
  omega

#print axioms iterStep
#print axioms flip
#print axioms spliceStep
#print axioms correction
#print axioms projection
end Colors357
