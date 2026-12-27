import Std
namespace Bridge357

theorem recover (p h k x y : Int) (hp : 0<p) (hx : -2*p<x ∧ x<2*p)
    (hy : -2*p<y ∧ y<2*p) (eq : 500*p*h+x=500*p*k+y) : h=k := by
  have f : ∀ i j : Int, i<j → 500*p*i+4*p<500*p*j := by
    intro i j hij
    have := Int.mul_le_mul_of_nonneg_left (show i+1≤j by omega) (show 0≤500*p by omega)
    rw [Int.mul_add, Int.mul_one] at this; omega
  have := f h k; have := f k h; grind

theorem slope (i h j l : Int) :
    5*((i+h)^2-i^2)+3*l*(i+h)-3*j*i =
    (10*h+3*(l-j))*i+5*h^2+3*l*h := by grind

theorem diagonal (i k j l : Int) (hj : 0≤j ∧ j≤2) (hl : 0≤l ∧ l≤2)
    (eq : 10*i+3*j=10*k+3*l) : i=k ∧ j=l := by omega

theorem noRise (a b h t : Int) (hb : 0≤b) (ht : t<h) (narrow : 4*h*b<a) :
    (a+2*b)*t < (a-2*b)*(t+1) := by
  have := Int.mul_le_mul_of_nonneg_right (show t+1≤h by omega) hb
  grind

theorem runBound (m k b : Int) (hk : 2*k≤m ∧ m≤2*k+1)
    (bend : k*(m-k)≤4*b) : m^2≤16*b+1 := by
  have : m=2*k ∨ m=2*k+1 := by omega
  rcases this with e|e <;> subst m <;> grind

theorem offsets (i : Int) (hi : i%4=1) :
    (i+13+4*i)%20=18 ∧ (i+4*(i+13))%20=17 ∧ (i+13)%4=2 := by omega

theorem pairIdentity (i : Int) :
    let j := -4*i-2
    15*j+10 = -4*(15*i+5) ∧ -4*j-3-i=15*i+5 := by dsimp; omega

#print axioms recover
#print axioms slope
#print axioms diagonal
#print axioms noRise
#print axioms runBound
#print axioms offsets
#print axioms pairIdentity
end Bridge357
