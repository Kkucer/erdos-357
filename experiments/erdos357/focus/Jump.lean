import Mathlib.Combinatorics.SimpleGraph.Triangle.Tripartite
import Mathlib.Combinatorics.SimpleGraph.Triangle.Removal
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite steps in cone_jump, plane_entropy and triangle_jump.
No asymptotic assumptions on the size of the jump are formalized here. -/
namespace Jump357

/-- In the forbidden cone, the two witnesses cannot have the indicated
opposite signs, even allowing both step increments to move. -/
theorem cone (r₁ r₂ u₁ u₂ v₁ v₂ e : ℝ) (hr : r₁ ≤ r₂) (hp : 0 ≤ r₂)
    (hv : 0 ≤ v₁) (hu : u₂ ≤ u₁ + e) (hw : v₁ - e ≤ v₂)
    (ha : u₁ < r₁*v₁) (hb : r₂*v₂ + (r₂+1)*e ≤ u₂) : False := by
  linarith [mul_le_mul_of_nonneg_right hr hv, mul_le_mul_of_nonneg_left hw hp]

/-- The two polarizations of the quadratic residual against the row jump.
The quantities on the left are the three entries of its symmetric matrix. -/
theorem polarize (a b c h p q ki kj ku kv : ℝ) (hw : b*p+c*q = h) :
    let xx := ki*a^2*q^2-kj*b^2-ku
    let xy := -ki*a^2*p*q-kj*b*c
    let yy := ki*a^2*p^2-kj*c^2+kv
    xx*p+xy*q = -kj*b*h-ku*p ∧ xy*p+yy*q = -kj*c*h+kv*q ∧
      xx*p^2+2*xy*p*q+yy*q^2 = kv*q^2-ku*p^2-kj*h^2 := by
  subst h
  dsimp
  constructor
  · ring
  constructor <;> ring

open Finset SimpleGraph SimpleGraph.TripartiteFromTriangles
open SimpleGraph.TripartiteFromTriangles.Graph

variable {U V J L : Type*} [Fintype U] [Fintype V] [Fintype J]
    [DecidableEq U] [DecidableEq V] [DecidableEq J]

/-- The removal step with a separate list of compatible labels per uv edge.
`cover` applies to mixed triangles, not just the initial records. -/
theorem jumpRemoval (T : Finset (U × V × J)) [ExplicitDisjoint T]
    (labels : U × V → Finset L) (roots : U × V → L → Finset J)
    (a b : ℕ) (hl : ∀ e, (labels e).card ≤ a)
    (hj : ∀ e l, l ∈ labels e → (roots e l).card ≤ b)
    (cover : ∀ u v j, (∃ j', (u,v,j') ∈ T) → (∃ v', (u,v',j) ∈ T) →
      (∃ u', (u',v,j) ∈ T) → ∃ l ∈ labels (u,v), j ∈ roots (u,v) l)
    (ε : ℝ) (hd : ε * ((Fintype.card U + Fintype.card V + Fintype.card J) ^ 2 : ℕ) ≤
      (T.card : ℝ)) :
    triangleRemovalBound ε * (Fintype.card (U ⊕ V ⊕ J) : ℝ)^3 ≤
      ((Fintype.card U * Fintype.card V * (a*b) : ℕ) : ℝ) := by
  have hf : (graph T).FarFromTriangleFree ε := farFromTriangleFree T hd
  refine hf.le_card_cliqueFinset.trans (Nat.cast_le.mpr ?_)
  let parts (e : U × V) : Finset (Finset (U ⊕ V ⊕ J)) :=
    ((labels e).biUnion (roots e)).image (fun j => toTriangle (e.1,e.2,j))
  have sub : (graph T).cliqueFinset 3 ⊆ (univ : Finset (U × V)).biUnion parts := by
    intro s hs
    obtain ⟨x,y,z,hxy,hxz,hyz,rfl⟩ := SimpleGraph.is3Clique_iff.mp (mem_cliqueFinset_iff.mp hs)
    obtain ⟨u,v,j,he,huv,huj,hvj⟩ := graph_triple hxy hxz hyz
    obtain ⟨l,hl',hj'⟩ := cover u v j (in₀₁_iff.mp huv) (in₀₂_iff.mp huj) (in₁₂_iff.mp hvj)
    exact mem_biUnion.mpr ⟨(u,v),mem_univ _,mem_image.mpr
      ⟨j,mem_biUnion.mpr ⟨l,hl',hj'⟩,he⟩⟩
  apply (card_le_card sub).trans
  rw [← Fintype.card_prod, ← card_univ]
  apply card_biUnion_le_card_mul
  intro e _
  exact card_image_le.trans ((card_biUnion_le_card_mul (labels e) (roots e) b (hj e)).trans
    (Nat.mul_le_mul_right b (hl e)))

#print axioms cone
#print axioms polarize
#print axioms jumpRemoval
end Jump357
