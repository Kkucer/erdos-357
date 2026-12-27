import Std

namespace Unfold357

/-- The triangular number for d=2*g*k retains a factor g. -/
theorem triangular (g k : Int) :
    (2*g*k)*(2*g*k-1)/2 = g*(k*(2*g*k-1)) := by
  have eq : (2*g*k)*(2*g*k-1) = 2*(g*(k*(2*g*k-1))) := by grind
  rw [eq]
  omega

theorem lift (g m p d e i j a b k : Int)
    (matchEq : b-a = g*m*k) :
    b+m*(p*((2*g*e)*(2*g*e-1)/2)+2*g*e*j) -
      (a+m*(p*((2*g*d)*(2*g*d-1)/2)+2*g*d*i)) =
    g*m*(k+p*(e*(2*g*e-1)-d*(2*g*d-1))+2*e*j-2*d*i) := by
  rw [triangular, triangular]
  grind

theorem margin (p N P X : Int) (hp : 0 < p)
    (hits : 449*(2*N+X+10000*p) ≥ 100*10000^2*p)
    (cost : 89991*(2*N-2*P) ≤ 20001*10000^2*p) :
    2*P+X > 10000*p := by omega

/-- A repeated projection forces a multiple of the full denominator. -/
theorem repeated (B x y : Int) (hb : 1 < B) (hy : 0 < y)
    (eq : B*x=(2*B-1)*y) :
    ∃ k : Int, 1 ≤ k ∧ x=(2*B-1)*k ∧ y=B*k := by
  have h : y=B*(2*y-x) := by grind
  have pos : 1 ≤ 2*y-x := by
    by_cases e : 2*y-x ≤ 0
    · have := Int.mul_nonneg (show 0 ≤ B by omega) (show 0 ≤ x-2*y by omega)
      grind
    · omega
  exact ⟨2*y-x,pos,by grind,h⟩

theorem centers (B L k w bad : Int) (hl : 1 ≤ L) (hw : 1 ≤ w)
    (hk : 1 ≤ k) (hb : 100*w*L < B) (loss : bad ≤ w*k) :
    (2*B-1)*k ≤ 2*((2*B-1)*k-2*L-2*L*bad) := by
  have a := Int.mul_le_mul_of_nonneg_left loss (show 0 ≤ L by omega)
  have b := Int.mul_le_mul_of_nonneg_right hb (show 0 ≤ k by omega)
  have c := Int.mul_le_mul_of_nonneg_right hw (show 0 ≤ L by omega)
  have d := Int.mul_le_mul_of_nonneg_right c (show 0 ≤ k by omega)
  have e := Int.mul_le_mul_of_nonneg_right hk (show 0 ≤ L by omega)
  have f := Int.mul_le_mul_of_nonneg_right hl (show 0 ≤ k by omega)
  grind

#print axioms triangular
#print axioms lift
#print axioms margin
#print axioms repeated
#print axioms centers
end Unfold357
