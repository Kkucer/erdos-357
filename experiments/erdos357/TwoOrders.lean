import Std

namespace TwoOrders357

theorem cancelDigit (d e i j x y : Int) (h : d*x=e*y) :
    e*(j+y)-d*(i+x)=e*j-d*i := by
  rw [Int.mul_add, Int.mul_add, h]
  omega

theorem columnShift (a c u j : Int) (pos : 0 < a) (small : a < c)
    (hj : 0 ≤ j) (bound : j < u) :
    0 < a+j*c ∧ a+j*c < u*c := by
  have h := Int.mul_le_mul_of_nonneg_right (show j+1 ≤ u by omega) (show 0 ≤ c by omega)
  have := Int.mul_nonneg hj (show 0 ≤ c by omega)
  rw [Int.add_mul, Int.one_mul] at h
  omega

theorem bottom (R r a b loss : Int) (pos : 0 ≤ R) (hr : R ≤ 2*r) (ha : r ≤ 1000*a)
    (hb : r-loss ≤ b) (hl : 1499*loss ≤ R-r) :
    R ≤ 6100*(a+r+b-R) := by omega

theorem spread (j w t : Int) (h : 200*j < w) (ht : 0 ≤ t) (hj : t < j) :
    100*(j-t) < w-t := by omega

theorem survived (N pairs loss bad : Int) (pos : 0 ≤ N) (h : N ≤ 16*(pairs+loss+2*bad))
    (hl : 100*loss ≤ N) (hb : 396*bad ≤ 3*N) : N ≤ 27*pairs := by omega

theorem across (R j delta span : Int) (hr : 0 ≤ R) (hj : 2 ≤ j)
    (hd : (j-1)*R ≤ 2*delta) (hs : span ≤ (200*j+1)*R) : span ≤ 802*delta := by
  have h := Int.mul_le_mul_of_nonneg_right hj hr
  rw [Int.sub_mul, Int.one_mul] at hd
  rw [Int.add_mul, Int.one_mul, Int.mul_assoc] at hs
  omega

theorem injective (x y span : Int) (hy : 0 < y) (hs : 1000*x ≤ span)
    (ht : span ≤ 1500*y) : 0 < 7*y-4*x := by omega

theorem extended (j w length offset : Int) (h : 2000*j < w)
    (hj : 2*length < j) (ho : offset ≤ length) (hl : 0 ≤ length) :
    1000*(j+length) < w-offset := by omega

theorem triple (R loss first second third : Int) (hr : 1 ≤ R)
    (a : 1000000*R ≤ 2*(first+10000))
    (b : 9999999998*R ≤ 2*second)
    (c : 9999999998*R ≤ 2*(third+loss))
    (l : 29998*loss ≤ 10000000004*R) :
    100000*R < first+second+third-10000000000*R := by omega

theorem wide (R j delta span : Int) (hr : 0 ≤ R) (hj : 2 ≤ j)
    (hd : (j-1)*R ≤ 2*delta) (hs : span ≤ (2000*j+1)*R) : span ≤ 8002*delta := by
  have h := Int.mul_le_mul_of_nonneg_right hj hr
  rw [Int.sub_mul, Int.one_mul] at hd
  rw [Int.add_mul, Int.one_mul, Int.mul_assoc] at hs
  omega

#print axioms extended
#print axioms triple
#print axioms wide
#print axioms cancelDigit
#print axioms columnShift
#print axioms bottom
#print axioms spread
#print axioms survived
#print axioms across
#print axioms injective
end TwoOrders357
