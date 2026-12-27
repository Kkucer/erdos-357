import Std
namespace Triple357

-- The two residues are 0 and s, for s=1 or -1 mod 4.
def Block (s x y : Int) : Prop :=
  (x%4=0 ∧ y%4=s%4) ∨ (x%4=s%4 ∧ y%4=0)

theorem blockSum (s x y : Int) (h : Block s x y) : (x+y)%4=s%4 := by
  unfold Block at h
  omega

theorem cross (s a b c d e f t : Int) (hs : s=1 ∨ s= -1)
    (h : Block s a b) (i : Block s c d) (j : Block s e f)
    (ht : t%4=0 ∨ t%4=(-s)%4) :
    (t+a+b+c+d)%4 ≠ 0 ∧ (t+a+b+c+d+e)%4 ≠ 0 ∧
    (t+a+b+c+d+e+f)%4 ≠ 0 := by
  have h1 := blockSum _ _ _ h
  have h2 := blockSum _ _ _ i
  have h3 := blockSum _ _ _ j
  have he : e%4=0 ∨ e%4=s%4 := by unfold Block at j; omega
  clear h i j
  omega

theorem eight (s a b c d e f g h : Int) (p : Block s a b) (q : Block s c d)
    (r : Block s e f) (t : Block s g h) : (a+b+c+d+e+f+g+h)%4 = 0 := by
  have := blockSum _ _ _ p
  have := blockSum _ _ _ q
  have := blockSum _ _ _ r
  have := blockSum _ _ _ t
  omega

theorem deviation (a b c d e f : Int)
    (ab : a < b ∧ b ≤ a+3) (bc : b < c ∧ c ≤ b+3)
    (cd : c < d ∧ d ≤ c+3) (de : d < e ∧ e ≤ d+3) (ef : e < f ∧ f ≤ e+3) :
    a+b+c+d-4*a ≤ 18 ∧ a+b+c+d+e-5*a ≤ 30 ∧ a+b+c+d+e+f-6*a ≤ 45 := by omega

theorem copies (x y z w R : Int) (eq : x+y=R*z) (hr : R=4*w) : (x+y)%4=0 := by
  rw [eq,hr,Int.mul_assoc]
  omega

theorem switch (k t : Int) :
    (4*k+(4*k+t)+(4*k+4)+(4*k+4+(4-t)))%4=0 := by omega

theorem six (k s : Int) :
    let f := 4*k+(4*k+s)+(4*k+4)+(4*k+4+s)+(4*k+8)+(4*k+8+s)
    f = 24*k+24+3*s ∧ (-f)%4=s%4 := by dsimp; omega

theorem lower (q l h4 h6 b same : Int) (hl : 0 ≤ l) (h4p : b ≤ h4)
    (h6p : 0 ≤ h6) (cover : same ≤ 6*(h6+20*b)) (mix : 18*q ≤ 8*l*same) :
    3*q ≤ 160*l*(h4+h6) := by
  have h : same ≤ 120*(h4+h6) := by omega
  have := Int.mul_le_mul_of_nonneg_left h hl
  grind

#print axioms switch
#print axioms six
#print axioms lower
#print axioms blockSum
#print axioms cross
#print axioms eight
#print axioms deviation
#print axioms copies
end Triple357
