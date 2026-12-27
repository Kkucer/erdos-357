import Std

namespace Chains357

/-- The new modulus is one more than a multiple of W. -/
theorem coprime (C K W p m t : Int) (width : W = (C+2*K)*t)
    (size : 2*p = C*W-2) (modulus : m = K*W+1) :
    (1-K*t*C)*m + (2*K*K*t)*p = 1 := by
  have e := congrArg (fun x : Int => K*K*t*x) size
  grind

/-- Explicit rotation multiplier, avoiding any assumption on a solver. -/
theorem rotate (m p a b S target : Int) (bez : a*m+b*p=1) :
    S+p*(b*(target-S)) = target + m*(a*(S-target)) := by
  have := congrArg (fun x : Int => (target-S)*x) bez
  grind

def proj (a i j : Int) : Int := (a+1)*j-a*i

/-- One free digit with scaled suffix counts A and B. -/
theorem cancel (a i j A B N x : Int) (hi : 2*a*A = (a+1)*N)
    (hj : 2*B = N) : proj a (i+x*A) (j+x*B) = proj a i j := by
  have eq : (a+1)*B=a*A := by
    have := congrArg (fun z : Int => (a+1)*z) hj
    grind
  have := congrArg (fun z : Int => x*z) eq
  unfold proj
  grind

/-- The congruence for an equal remainder reduces to a column translation. -/
theorem reduce (u m x y h L W k w t : Int) (lw : L = u*t)
    (inv : m = 1+u*w) (matchEq : u*x-u*y-h*L*W = m*k) :
    x-y-h*t*W = m*((x-y-h*t*W)-w*k) := by
  have := congrArg (fun z : Int => w*z) matchEq
  subst L
  subst m
  grind

theorem determinant (d h p u v z : Int) (hz : (v-u)*z = h*u) (t : Int)
    (hd : d = z+t) :
    d*((d+h)*p+v) - (d+h)*(d*p+u) = (v-u)*t := by
  subst d
  grind

theorem mixedInjective (d e h i j x y : Int) (ne : d ≠ e) (pos : h ≠ 0)
    (hd : (d+h)*j-d*i = (d+h)*y-d*x)
    (he : (e+h)*j-e*i = (e+h)*y-e*x) : i = x ∧ j = y := by
  have diff : j-i = y-x := Int.eq_of_mul_eq_mul_left
    (show d-e ≠ 0 by omega) (by grind)
  have same : j = y := Int.eq_of_mul_eq_mul_left pos (by grind)
  omega

#print axioms determinant
#print axioms mixedInjective
#print axioms coprime
#print axioms rotate
#print axioms cancel
#print axioms reduce
end Chains357
