import Std
namespace PeriodExchange357

def total (x : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => total x n + x n

theorem period_add (x : Nat → Int) (k : Nat) (h : ∀ i, x (k+i) = x i)
    (n : Nat) : total x (k+n) = total x k + total x n := by
  induction n with
  | zero => simp [total]
  | succ n ih => rw [Nat.add_succ, total, ih, h, total, Int.add_assoc]

theorem periods (x : Nat → Int) (k : Nat) (h : ∀ i, x (k+i) = x i)
    (n : Nat) : total x (k*n) = (n : Int)*total x k ∧ x (k*n) = x 0 := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    rw [Nat.mul_succ, Nat.add_comm (k*n), period_add x k h, h, ih.1, ih.2]
    simp [Int.add_mul, Int.add_comm]

theorem zero_reflect (x : Nat → Int) (k d t : Nat) (h : ∀ i, x (k+i) = x i) :
    (d:Int) ∣ total x (k*(d*t)) ∧
    (d:Int) ∣ -total x (k*(d*t)+1) + x 0 := by
  obtain ⟨hs,hx⟩ := periods x k h (d*t)
  rw [total, hs, hx, Int.natCast_mul, Int.mul_assoc]
  constructor
  · exact ⟨_,rfl⟩
  · refine ⟨-((t:Int)*total x k), ?_⟩
    rw [Int.mul_neg]
    omega

def flip (a : Int → Prop) (i : Int) := ¬a (-i)

theorem square (a b : Int → Prop) (missing : ∃ i, ¬a i) (present : ∃ i, a i)
    (first : (∃ i, a i) → ¬b 0)
    (second : (∃ i, flip a i) → ¬flip b 0) : False := by
  obtain ⟨i,hi⟩ := missing
  apply second ⟨-i, by simpa [flip] using hi⟩
  simpa [flip] using first present

theorem commute (x v w : Int) : -v*(-w*x) = -w*(-v*x) := by
  rw [← Int.mul_assoc, Int.mul_comm (-v), Int.mul_assoc]

theorem lift (j p : Int) :
    let h := 2*j+3
    3*(4*h*p+1)-2*(6*h*p-j)=h ∧ 4*h*p+1=h*(4*p)+1 := by
  dsimp
  grind

theorem swap (n : Int) (hn : 1 ≤ n) :
    0 < 3*n-1 ∧ 3*n-1 < 4*n ∧ 4*n ≤ 5*n ∧ 5*n < 8*n ∧
    8*n-1-(3*n-1) = 5*n ∧ 2*n*(4*n-1)+5*n-(3*n-1) = 8*n*n+1 := by
  grind

#print axioms swap
#print axioms period_add
#print axioms periods
#print axioms zero_reflect
#print axioms square
#print axioms commute
#print axioms lift
end PeriodExchange357
