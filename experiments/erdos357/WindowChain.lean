import Std
namespace WindowChain357

theorem carry (g u R x y i j s : Int)
    (eq : x+g*u*R*i = s*(y+g*R*j)) : g*R ∣ x-s*y := by
  refine ⟨s*j-u*i, ?_⟩
  grind

theorem lengths (u s p : Int) :
    let h := 3*u-2*s
    3*(4*h*p+u)-2*(6*h*p+s)=h ∧ 6*h*p+s=h*(6*p)+s := by
  dsimp
  grind

theorem grid (g u s a b z n h l c : Int)
    (eq : u*(n+a)-s*(n+b)=8*z*n+2*h*l-c) :
    g*u*(n+a)-s*g*(n+b)+g*c=8*z*g*n+2*g*h*l := by
  have := congrArg (fun x => g*x) eq
  grind

theorem projection (u i j : Int) (hu : 16 ≤ u) (hi : 0 < i)
    (h : u*i ≤ 23*j) : 2*i < 3*j := by
  have := Int.mul_le_mul_of_nonneg_right hu (show 0 ≤ i by omega)
  omega

theorem excess (t : Nat) : 2*(t-1) ≤ t*(t-1) := by
  by_cases h : 2 ≤ t
  · exact Nat.mul_le_mul_right _ h
  · have : t-1 = 0 := by omega
    simp [this]

theorem guard (l : Nat) : 8*2^l ≤ 3*4^(l+1) := by
  have h := Nat.pow_le_pow_left (show 2 ≤ 4 by decide) l
  rw [Nat.pow_succ]
  omega

theorem marginal (m w n both : Int) (hm : 16*m=7*n) (hw : 16*w=3*n)
    (h : 2*m+w-both ≤ n) : n ≤ 16*both := by omega

theorem sameBits (a b : Int) (eq : a=b) :
    (2*27+12+3*(a+b))%6=0 := by omega

theorem cover (x : Int) (h : x%6=0) : ∃ k : Int, 12+6*k = -x := by
  exact ⟨-x/6-2, by omega⟩

#print axioms carry
#print axioms lengths
#print axioms grid
#print axioms projection
#print axioms excess
#print axioms guard
#print axioms marginal
#print axioms sameBits
#print axioms cover
end WindowChain357
