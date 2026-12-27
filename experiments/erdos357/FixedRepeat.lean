import Std

namespace FixedRepeat357

/-- Signed increments centered using physical lengths, scaled by x. -/
theorem centered (x : Int) : (x+1)*(x-1)+(x-1)*(-x-1) = 0 := by grind

theorem cuts (mass cell copies M error : Int)
    (multiplicity : copies*cell ≤ mass) (bound : M*error ≤ 400*cell)
    (positive : 0 ≤ copies) : copies*M*error ≤ 400*mass := by
  have := Int.mul_le_mul_of_nonneg_left bound positive
  grind

theorem shortMass (D L short M : Int) (h : D ≤ 11*L)
    (hL : 0 ≤ L) (sum : M*short ≤ 5100*D) : M*short ≤ 60000*L := by omega

/-- The two cases (no change of measure and changed measure) have equal drift. -/
theorem drift (n mu z bias moved B : Int)
    (eq : n*mu = n*z + bias - 400000*moved) (caseSplit : moved+B=1) :
    n*(mu-z)-400000*B = bias-400000 := by grind

theorem exponentialBudget (a : Int) (ha : 0 ≤ a) :
    (-399999)*a+16*20000*a ≤ 0 := by omega

theorem barrier (x y s t h : Int) (rise : h ≤ y-x)
    (hs : -h ≤ 4*s) (ht : 4*t ≤ h) : h ≤ 2*((y-t)-(x-s)) := by omega

theorem fullWalk (n w driftSum : Int) (hn : 0 ≤ n) (hw : 4*w ≥ 3*n)
    (hd : driftSum ≤ -399999*n) : 399997*n ≤ w-2*n-driftSum := by omega

theorem wrap (N x y S c : Int) (line : 11*(N+x)-(N+y)=62*S+16*N-c) :
    11*(N+x)-(N+y)+c=62*S+2*(8*N) := by omega

theorem missing (u b : Int) (hu : 0 ≤ u) (h : u+1 < b) :
    (u+1)*b < b*b := Int.mul_lt_mul_of_pos_right h (by omega)

#print axioms centered
#print axioms cuts
#print axioms shortMass
#print axioms drift
#print axioms exponentialBudget
#print axioms barrier
#print axioms fullWalk
#print axioms wrap
#print axioms missing
end FixedRepeat357
