import Std

namespace Pauses357

theorem holes (i j a b : Int) (hi : 50*a ≤ i) (hj : 100*b ≤ j)
    (ratio : j ≤ 12*i) (pos : 0 ≤ i) : i ≤ 2*(i-11*a-b) := by omega

theorem projection (x i j : Int) (pos : 0 < x) (src : i ≤ x)
    (tgt : 11*x ≤ 4*j) : 0 < 3*j-2*i := by omega

theorem lengths (p : Int) :
    3*(124*p+11)-2*(186*p+1) = 31 ∧ 186*p+1 = 31*(6*p)+1 := by omega

theorem grid (N x y S : Int) (h : 11*(N+x)-(N+y) = 62*S+16*N) :
    y = 11*x-6*N-62*S := by omega

theorem pairMass (L full part covered joint : Int) (h : 0 ≤ L)
    (h1 : L ≤ 2*full) (h2 : 49*full ≤ 100*part)
    (h3 : part ≤ 2*covered) (h4 : 49*covered ≤ 100*joint) :
    L ≤ 20*joint := by omega

-- Multiply the second moment identity by the product of the two masses.
theorem secondMoment (a b t : Int) :
    b*(a-t)*(a-t)+a*(b+t)*(b+t) = a*b*(a+b)+t*t*(a+b) := by grind

theorem exponential (n p total : Int) (hn : 0 < n) (ht : 0 ≤ total)
    (h : 2*n*p ≤ (n-39980)*total) : (2*n+20000)*p ≤ n*total := by
  by_cases hp : p ≤ 0
  · have := Int.mul_nonpos_of_nonneg_of_nonpos (by omega : 0 ≤ 2*n+20000) hp
    have := Int.mul_nonneg (Int.le_of_lt hn) ht
    omega
  have h1 : 2*p ≤ total := by
    apply Int.le_of_mul_le_mul_left _ hn
    grind
  grind

theorem supermartingale (n c p total : Int) (hc : 0 ≤ c)
    (h : (2*n+c)*p ≤ n*total) :
    p*(n+c)*(n+c)+(total-p)*n*n ≤ total*n*(n+c) := by
  have := Int.mul_le_mul_of_nonneg_left h hc
  grind

theorem lowerExit (n h lo hi : Int) (hh : 0 < h) (hlo : n+h ≤ lo)
    (hhi : hi ≤ 2*n+h) : hi < 2*lo := by omega

#print axioms holes
#print axioms projection
#print axioms lengths
#print axioms grid
#print axioms pairMass
#print axioms secondMoment
#print axioms exponential
#print axioms supermartingale
#print axioms lowerExit
end Pauses357
