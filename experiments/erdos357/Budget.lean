import Std

namespace Budget357

/-- u,v are the two normalized densities on scale L. -/
theorem chord (u v L : Int) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (lu : u ≤ L) (lv : v ≤ L) :
    L*(100*(L+3*u)-199*(L+3*v)) ≤ 201*(u*(L-v)+v*(L-u)) := by
  have h1 := Int.mul_nonneg (show 0 ≤ L-u by omega) (show 0 ≤ L-v by omega)
  have h2 := Int.mul_nonneg (show 0 ≤ L-u by omega) hv
  have h3 := Int.mul_nonneg hu hv
  have eq : 201*(u*(L-v)+v*(L-u))-L*(100*(L+3*u)-199*(L+3*v)) =
      99*((L-u)*(L-v))+897*((L-u)*v)+396*(u*v) := by grind
  omega

theorem cancel (xa ya xb yb xc yc n p cost : Int)
    (ha : 100*xa=199*ya) (hb : 100*yb=199*xb)
    (joint : 2*(n-p) ≤ xc+yc)
    (budget : 8*(100*(xa-xc)-199*(ya-yc)+100*(yb-yc)-199*(xb-xc)) ≤ cost) :
    1584*(n-p) ≤ cost := by omega

theorem tangent (u l : Int) : 9*u*(l-u) ≤ l*l+3*u*l := by
  have h : 0 ≤ (3*u-l)*(3*u-l) := by
    by_cases e : 0 ≤ 3*u-l
    · exact Int.mul_nonneg e e
    · have := Int.mul_nonneg (show 0 ≤ l-3*u by omega) (show 0 ≤ l-3*u by omega)
      grind
  have eq : l*l+3*u*l-9*u*(l-u) = (3*u-l)*(3*u-l) := by grind
  omega

/-- With the tangent bound, avg integral costs at most 201*16*p/9
    times J/(J-1) in hundredths, independently of the circumference. -/
theorem margin (p N P cost : Int) (p0 : 0 ≤ p)
    (hits : 41*N ≥ (10000-41)*p)
    (charge : 1584*(N-P) ≤ cost)
    (total : 9*cost ≤ 201*16*1000*p) : 1000*p ≤ 100*P := by
  omega

#print axioms margin
#print axioms chord
#print axioms cancel
#print axioms tangent
end Budget357
