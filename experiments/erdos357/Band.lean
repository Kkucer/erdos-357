import Std

namespace Band357

theorem ratio (u v a b x y : Int) (hu : v < u) (hv : 0 < v)
    (ha : 0 < a) (hb : b ≤ 2*a) (hy : 0 < y)
    (bound : a*u*x ≤ b*v*y) : x < 2*y := by
  have p := Int.mul_lt_mul_of_pos_left hu ha
  have q := Int.mul_lt_mul_of_pos_right p hy
  have k := Int.mul_le_mul_of_nonneg_right hb (Int.mul_nonneg (Int.le_of_lt hv) (Int.le_of_lt hy))
  apply Int.lt_of_mul_lt_mul_left _ (Int.mul_nonneg (Int.le_of_lt ha) (by omega : 0 ≤ u))
  grind

theorem projection (a b u v x y : Int) (hb : 0 < b) (hu : 0 < u)
    (hy : 0 < y) (slope : 2*b*v < a*u) (bound : u*x ≤ 2*v*y) :
    b*x < a*y := by
  have h := Int.mul_lt_mul_of_pos_right slope hy
  have k := Int.mul_le_mul_of_nonneg_left bound (Int.le_of_lt hb)
  apply Int.lt_of_mul_lt_mul_left _ (Int.le_of_lt hu)
  grind

theorem exitMass (total late lower lost : Int) (ht : 0 ≤ total)
    (time : 25*late ≤ 4*total) (symm : total ≤ 2*lower+late)
    (tail : 25*lost ≤ total) : 10*(lower-lost) ≥ 3*total := by omega

theorem endpoints (n P l err : Int) (hn : 175 ≤ n) (hp : 0 ≤ P)
    (size : n*P ≤ l) (bounds : n*err ≤ l+6*(n*P)) : 25*err ≤ l := by
  by_cases h : err ≤ 0
  · have := Int.mul_nonneg (by omega : 0 ≤ n) hp
    omega
  have := Int.mul_le_mul_of_nonneg_right hn (by omega : 0 ≤ err)
  omega

theorem delayed (n active done : Int) (h : active ≤ n) (k : done ≤ 4) :
    active+done ≤ n+4 := by omega

#print axioms ratio
#print axioms projection
#print axioms exitMass
#print axioms endpoints
#print axioms delayed
end Band357
