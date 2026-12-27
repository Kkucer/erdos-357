import Std
namespace Five357

def digits (a : Nat) : List Nat := (List.range 4).filter (fun i => a.testBit i)

def neg (v a : Nat) : Nat :=
  let xs := digits a
  (List.range xs.length).foldl (fun mask i =>
    let s := ((List.range v).map (fun j => xs[(i+j)%xs.length]?.getD 0)).sum
    mask ||| 2^((4-s%4)%4)) 0

def flip5 (a : Nat) := 15 - neg 5 a
def edge (v a b : Nat) : Bool :=
  (neg v a &&& b) == 0 && (neg v (flip5 a) &&& flip5 b) == 0
def left (a : Nat) := a == 3 || a == 9
def right (a : Nat) := a == 6 || a == 12

theorem size5 : ∀ a : Fin 16, (digits (neg 5 a.val)).length = (digits a.val).length := by
  decide +kernel

set_option maxHeartbeats 4000000 in
set_option maxRecDepth 8000 in
theorem transitions : ∀ a b : Fin 16, a.val ≠ 0 → a.val ≠ 15 →
    (edge 8 a.val b.val → right b.val) ∧
    (edge 4 a.val b.val → (left b.val || right b.val) = true) ∧
    (right a.val → edge 4 a.val b.val → left b.val) := by
  decide +kernel

theorem square (a b c d : Fin 16) (a0 : a.val ≠ 0) (a1 : a.val ≠ 15)
    (ab : edge 4 a.val b.val) (ac : edge 8 a.val c.val)
    (bd : edge 8 b.val d.val) (cd : edge 4 c.val d.val) : False := by
  have hb := (transitions a b a0 a1).2.1 ab
  have hc := (transitions a c a0 a1).1 ac
  have hd := (transitions b d (by unfold left right at hb; grind)
    (by unfold left right at hb; grind)).1 bd
  have hd' := (transitions c d (by unfold right at hc; grind)
    (by unfold right at hc; grind)).2.2 hc cd
  unfold right at hd
  unfold left at hd'
  grind

theorem iterate (t : Int) : -4*(-4*t-2)-2 = 16*t+6 := by omega

theorem dichotomy (r b a h m : Int) (loss : a ≤ h+7*b)
    (back : 22*m ≥ 21*r-44*a-22*35*b) (few : 52*b ≤ r) :
    7*r ≤ 572*(2*h+m) := by omega

theorem projection (i j : Int) (pos : 0 < i) (gap : 16*i ≤ 23*j) :
    2*i < 3*j := by omega

theorem lengths (p : Int) :
    3*(184*p+16)-2*(276*p+1)=46 ∧ 276*p+1=46*(6*p)+1 := by omega

theorem mixing (r l a h b : Int) (hl : 0 ≤ l) (same : 3*r ≤ 8*l*a)
    (bound : a ≤ h+7*b) : 3*r ≤ 8*l*(h+7*b) := by
  exact Int.le_trans same (Int.mul_le_mul_of_nonneg_left bound (by omega))

#print axioms mixing
#print axioms size5
#print axioms transitions
#print axioms square
#print axioms iterate
#print axioms dichotomy
#print axioms projection
#print axioms lengths
end Five357
