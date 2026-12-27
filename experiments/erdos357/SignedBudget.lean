import Std

namespace SignedBudget357

/-- The number of cross-sign pairs plus both within-sign counts. -/
theorem splitPairs (u v : Int) :
    (u+v)*(u+v-1) = u*(u-1)+v*(v-1)+2*u*v := by grind

/-- A common divisor of 2hp+1 and 3hp-1 divides one, since 5 divides h. -/
theorem oppositeBezout (z p : Int) :
    (1-6*z*p)*(2*(5*z)*p+1)+4*z*p*(3*(5*z)*p-1) = 1 := by grind

theorem reverse (d e i j x y : Int) (hd : 0 < d) (he : 0 < e)
    (hi : i < x) (hj : y < j) : e*(y+1)-d*x < e*(j+1)-d*i := by
  have a := Int.mul_lt_mul_of_pos_left hi hd
  have b := Int.mul_lt_mul_of_pos_left hj he
  rw [Int.mul_add, Int.mul_add]
  omega

/-- All counts are unaveraged, J=1000. -/
theorem margin (p N P X : Int) (hp : 0 < p)
    (hits : 17*(2*N+X+1000*p) ≥ 4000000*p)
    (cost : 891*(2*N-2*P) ≤ 201000000*p) :
    2*P+X > 8000*p := by omega

/-- Endpoint losses with c=1-1/(M+1), after denominator clearing. -/
theorem slack (m u l w : Int) (hm : 0 < m) (hw : 0 ≤ w)
    (left : w ≤ u) (right : w ≤ l-u) :
    m*w ≤ (2*m+3)*u ∧ m*w ≤ m*(l-u) ∧
    m*w ≤ (2*m+3)*(l-u) ∧ m*w ≤ 4*m*u := by
  have a := Int.mul_le_mul_of_nonneg_left left (Int.le_of_lt hm)
  have b := Int.mul_le_mul_of_nonneg_left right (Int.le_of_lt hm)
  have c := Int.mul_nonneg (Int.le_of_lt hm) hw
  grind

theorem separation (i j u v : Nat) (hi : 0 < i)
    (ratio : 400*v < 199*u) (span : u*i ≤ 4*v*j) : 100*i < 199*j := by
  apply Classical.byContradiction
  intro h
  have a := Nat.mul_lt_mul_of_pos_right ratio hi
  have b := Nat.mul_le_mul_left 199 span
  have c := Nat.mul_le_mul_left (4*v) (show 199*j ≤ 100*i by omega)
  grind

theorem capacity (p N P X : Int) (hp : 0 < p)
    (hits : 8995*1000000^2*(2*N+X+100000*p) ≥ 2000*100000^2*999986^2*p)
    (cost : 899991*(2*N-2*P) ≤ 200001*100000^2*p) :
    2*P+X > 100000*p := by omega

#print axioms separation
#print axioms capacity
#print axioms splitPairs
#print axioms oppositeBezout
#print axioms reverse
#print axioms margin
#print axioms slack
end SignedBudget357
