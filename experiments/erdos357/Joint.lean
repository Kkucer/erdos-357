import Std
namespace Joint357

theorem minority (b g total hit err : Int)
    (h1 : b-err≤total) (h2 : total≤2*hit) (h3 : hit≤g+err)
    (h4 : 7*err≤b) : 2*b≤7*g := by omega

theorem weight (old new good low : Int) (h : old-low≤7*good)
    (drop : 2*new≤2*old-good) : 14*new≤13*old+low := by omega

theorem split (x y L : Nat) (pos : 0<L) (le : x≤y) (dist : y≤x+L) :
    y/L=x/L ∨ y/L=x/L+1 := by
  have a : x/L≤y/L := Nat.div_le_div_right le
  have b : y/L≤(x+L)/L := Nat.div_le_div_right dist
  rw [Nat.add_div_right _ pos] at b
  omega

theorem rotation (x t u v w e : Int) (carry : v-u=w+e) :
    (x+t)*(x+t+1)+v-(x*(x+1)+u)=t*(2*x+t+1)+w+e := by grind

theorem collision (w x y z : Int) (h : w+z=x+y) : x-w=z-y := by omega

-- Insert absolute distances from each point once. Zero denotes failure;
-- bit zero is reserved to detect duplicate points.
def insert (x : Nat) : List Nat → Nat → Nat
  | [], m => m
  | y::ys, m =>
    let bit := 1 <<< (x-y+(y-x))
    if m &&& bit != 0 then 0 else insert x ys (m ||| bit)

def scan : List Nat → Nat → Bool
  | [], m => m != 0
  | x::xs, m => let r := insert x xs m; if r == 0 then false else scan xs r

def base : List Nat := [0,154,309,944,1106,1269,1938,2110,2283,3179,3362,3546,4491,4685,4880]
def a : List Nat := [465,623,783]
def b : List Nat := [1433,1598,1767]
def c : List Nat := [2457,2636,2816,2997]
def d : List Nat := [3731,3918,4108,4299]

set_option maxRecDepth 10000
set_option maxHeartbeats 4000000
theorem four : scan (base++a++b++c) 1 = true ∧ scan (base++a++b++d) 1 = true ∧
    scan (base++a++c++d) 1 = true ∧ scan (base++b++c++d) 1 = true ∧
    scan (base++a++b++c++d) 1 = false ∧ 465+4299=1767+2997 := by decide +kernel

def kept : List Nat := [0,145,291,887,1040,1194,1826,1987,2149,2992,3164,3337,4230,4412,4595]
def u : List Nat := [438,586,736]
def v : List Nat := [1349,1507,1666]
def w : List Nat := [2314,2482,2651,2821]
def z : List Nat := [3512,3690,3869,4049]

theorem localPass : scan (kept++u++v++w) 1 = true ∧ scan (kept++u++v++z) 1 = true ∧
    scan (kept++u++w++z) 1 = true ∧ scan (kept++v++w++z) 1 = true := by decide +kernel

theorem unavoidable (i j k l m n o p q r s t f g h a b c : Int)
    (A : 146<i ∧ i<j ∧ j<k ∧ k<l ∧ l<153 ∧ i+j+k+l=596)
    (B : 154<m ∧ m<n ∧ n<o ∧ o<p ∧ p<161 ∧ m+n+o+p=632)
    (C : 162<q ∧ q<r ∧ r<s ∧ s<t ∧ t<f ∧ f<172 ∧ q+r+s+t+f=843)
    (D : 173<g ∧ g<h ∧ h<a ∧ a<b ∧ b<c ∧ c<182 ∧ g+h+a+b+c=893) :
    (1826-p)-(291+i)=(4230-c)-(2992-f) := by omega

#print axioms unavoidable
#print axioms localPass
#print axioms minority
#print axioms weight
#print axioms split
#print axioms rotation
#print axioms collision
#print axioms four
end Joint357
