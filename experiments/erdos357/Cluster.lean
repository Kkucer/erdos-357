import Std

namespace Cluster357

theorem deficit (t d total size : Int) (h : total < d*size) :
    (t-d)*size < t*size-total := by
  rw [Int.sub_mul]; omega

theorem optimum (d : Int) :
    (1+2*d)*(1+2*d) = 1+2*(2*d+2*d*d) ∧
    2*d*((2*d+2*d*d)-d) = (1+2*d)*(2*d*d) := by grind

/-- Multiply all rational constants by their common denominators.
    Here eps = 1/2, allowed excess mean = 3/4. -/
theorem localScreen (D w bad : Int) (pos : 0 ≤ D) (hw : 8*w ≤ D) (h : 3*bad ≤ 2*D) :
    D ≤ 8*(D-w+1-bad) := by omega

theorem envelope (x y l j b : Int)
    (small : j ≤ l) (near : x < y+l+b) (near' : y < x+j+b) :
    y-l-b ≤ x ∧ x+j ≤ y+2*l+b := by omega

/-- c = a/d, G = 2B+3. M counts matches in selected intervals. -/
theorem packing (a d G r total kept M : Int) (ha : 0 ≤ a) (hg : 0 ≤ G)
    (hd : 0 ≤ d) (mass : a*r ≤ 2*d*total) (cover : total ≤ G*kept)
    (dense : a*kept ≤ 2*d*M) : a*a*r ≤ 4*d*d*G*M := by
  have h := Int.mul_le_mul_of_nonneg_left mass ha
  have k := Int.mul_le_mul_of_nonneg_left cover (Int.mul_nonneg ha (Int.mul_nonneg (by decide : (0:Int) ≤ 2) hd))
  have f := Int.mul_le_mul_of_nonneg_left dense (Int.mul_nonneg (Int.mul_nonneg (by decide : (0:Int) ≤ 2) hd) hg)
  grind

theorem complement (r l span loss : Int) (h : 2*l+loss ≤ span) :
    (2*r-span)+loss ≤ 2*(r-l) := by omega

theorem swap (j : Int) : (j-1)+1+j = 2*j := by omega

theorem explicitPair (q : Int) :
    298+207*(6+17*q) = 163+153*(9+23*q) ∧
    5*(8*(9+23*q))-3*(8*(6+17*q)) = 216+512*q := by omega

#print axioms deficit
#print axioms optimum
#print axioms localScreen
#print axioms envelope
#print axioms packing
#print axioms complement
#print axioms swap
#print axioms explicitPair
end Cluster357
