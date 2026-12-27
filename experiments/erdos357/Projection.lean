import Std

namespace Projection357

def P (a i j : Int) : Int := (a+1)*j-a*i

/-- Window from column i, length d*p+1, starting on row u.
    R is the sum of the d full row indices starting at row zero. -/
def W (m p S d R i b u : Int) : Int :=
  d*S+b+m*(p*R+d*i)+m*(d*p+1)*u

theorem lift (a h m p S k R D i j b c u v : Int)
    (matchB : b = c + h*S - m*k)
    (eq : (a*h*p+1)*u = k+p*(D-R)+h*P a i j+((a+1)*h*p+1)*v) :
    W m p S (a*h) R i b u = W m p S ((a+1)*h) D j c v := by
  have := congrArg (fun z : Int => m*z) eq
  unfold W
  unfold P at *
  grind

theorem twoInjective (i j i' j' : Int) (u : P 4 i j = P 4 i' j')
    (v : P 5 i j = P 5 i' j') : i = i' ∧ j = j' := by
  unfold P at *
  omega

theorem fourIdentities (i j : Int) :
    let X := 2 * P 5 i j
    let Y := P 11 i j
    X-Y = i ∧ X+Y = 3 * P 7 i j ∧ X+2*Y = 4 * P 8 i j := by
  dsimp [P]
  omega

#print axioms lift
#print axioms twoInjective
#print axioms fourIdentities
end Projection357
