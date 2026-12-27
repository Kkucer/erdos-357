import Std
namespace TwoStep357

def child (k h : Int) := -4*k-1-h

theorem compose (k h l : Int) : child (child k h) l = 16*k+4*h+3-l := by
  unfold child; omega

theorem negative (k x : Int) (hx : 1 ≤ x) (hu : x ≤ 256) :
    0 ≤ (x-1)/64 ∧ (x-1)/64 < 4 ∧
    -(256*k+x) = 64*child k ((x-1)/64) + (-x)%64 := by
  unfold child; omega

theorem positive (k x : Int) (hx : 0 ≤ x) (hu : x < 1024) :
    0 ≤ x/64 ∧ x/64 < 16 ∧
    1024*k+x = 64*(16*k+x/64) + x%64 := by omega

theorem screening (t nk dist : Nat) (steps : 8*nk ≤ t)
    (bound : dist ≤ 15*t+64*nk) : dist ≤ 23*t := by omega

theorem charge (roots marked first second : Nat)
    (cover : 2*(roots-marked) ≤ first+second)
    (one : first ≤ 4*marked) (two : second ≤ 16*marked) :
    roots ≤ 11*marked := by omega

theorem density (R roots marked H C : Nat) (mesh : 65536*roots = 243*R)
    (bound : roots ≤ 11*marked) (distinct : marked ≤ H+C) :
    243*R ≤ 720896*(H+C) := by omega

def safe (k : Nat) : Bool :=
  (List.range 5).all fun i => decide (((-4 : Int)^i * (2*(k : Int)+1)) % 2048 < 1536)

set_option maxRecDepth 10000 in
set_option maxHeartbeats 4000000 in
theorem cells : ((List.range 1024).filter safe).length = 243 := by decide +kernel

theorem central (k z : Int) (hz : 0 < z) (hu : z ≤ 512) :
    child k 2 + 1 = child k 1 ∧
    0 ≤ 8+(-z)/64 ∧ 8+(-z)/64 < 8 ∧
    -(256*child k 2 + z) = 64*(16*k+4+(8+(-z)/64)) + (-z)%64 := by
  unfold child; omega

theorem shallow (roots marked : Nat) (h : roots-marked ≤ 4*marked) :
    roots ≤ 5*marked := by omega

theorem half (R roots marked loss : Nat)
    (cover : 7*R ≤ 55*64*roots+loss) (h : roots ≤ 5*marked) :
    7*R ≤ 17600*marked+loss := by omega

#print axioms central
#print axioms shallow
#print axioms half
#print axioms compose
#print axioms negative
#print axioms positive
#print axioms screening
#print axioms charge
#print axioms density
#print axioms cells
end TwoStep357
