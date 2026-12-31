import Std
namespace MathKit.DelaunayVoronoi
abbrev Point := Int × Int
def sub (a b : Point) : Point := (a.1-b.1,a.2-b.2)
def cross (a b : Point) : Int := a.1*b.2-a.2*b.1
def norm2 (a : Point) : Int := a.1*a.1+a.2*a.2
def orient (a b c : Point) := cross (sub b a) (sub c a)
def incircle (a b c d : Point) : Int :=
  norm2 (sub a d)*cross (sub b d) (sub c d)
  - norm2 (sub b d)*cross (sub a d) (sub c d)
  + norm2 (sub c d)*cross (sub a d) (sub b d)
def centerNumerator (u v : Point) : Point :=
  (norm2 u*v.2-norm2 v*u.2,u.1*norm2 v-v.1*norm2 u)
def diameterFactor (u v : Point) := 2*cross u v
def dot (a b : Point) := a.1*b.1+a.2*b.2
def gap (u v w : Point) : Int :=
  let c := centerNumerator u v
  let d := diameterFactor u v
  norm2 (d*w.1-c.1,d*w.2-c.2)-norm2 c
def emptyCircle (a b c : Point) (others : List Point) : Bool :=
  decide (orient a b c > 0) && others.all (fun d => decide (incircle a b c d < 0))
theorem center_u (u v : Point) :
    2*dot (centerNumerator u v) u = diameterFactor u v * norm2 u := by
  rcases u with ⟨x,y⟩; rcases v with ⟨z,w⟩
  simp [dot,centerNumerator,diameterFactor,norm2,cross]
  grind
theorem center_v (u v : Point) :
    2*dot (centerNumerator u v) v = diameterFactor u v * norm2 v := by
  rcases u with ⟨x,y⟩; rcases v with ⟨z,w⟩
  simp [dot,centerNumerator,diameterFactor,norm2,cross]
  grind
theorem gap_identity (u v w : Point) :
    gap u v w + 2*diameterFactor u v*incircle (0,0) u v w = 0 := by
  rcases u with ⟨a,b⟩; rcases v with ⟨c,d⟩; rcases w with ⟨e,f⟩
  simp [gap,centerNumerator,diameterFactor,incircle,norm2,cross,sub]
  grind
theorem translation (a b c d : Point) :
    incircle (0,0) (sub b a) (sub c a) (sub d a) = incircle a b c d := by
  rcases a with ⟨ax,ay⟩; rcases b with ⟨bx,byy⟩; rcases c with ⟨cx,cy⟩; rcases d with ⟨dx,dy⟩
  simp [incircle,sub,cross,norm2]
  grind
theorem empty_sound (a b c : Point) (others : List Point) (h : emptyCircle a b c others = true) :
    orient a b c > 0 ∧ ∀ d ∈ others, incircle a b c d < 0 := by
  simp [emptyCircle,List.all_eq_true] at h
  exact ⟨h.1, fun d hd => h.2 d.1 d.2 hd⟩
theorem exterior_gap (u v w : Point) (hd : diameterFactor u v > 0)
    (hc : incircle (0,0) u v w < 0) : gap u v w > 0 := by
  have h := gap_identity u v w
  have hprod : 2*diameterFactor u v*incircle (0,0) u v w < 0 := by
    apply Int.mul_neg_of_pos_of_neg
    omega
    exact hc
  omega
def outward (u : Point) : Point := (u.2,-u.1)
theorem outward_orthogonal (u : Point) : dot u (outward u) = 0 := by
  simp [dot,outward]; grind
theorem outward_right (u : Point) : cross u (outward u) = -norm2 u := by
  simp [cross,outward,norm2]; grind
theorem euler (n e t h : Int) (ht : t=2*n-2-h) (he : e=3*n-3-h) : n-e+t=1 := by omega
example : emptyCircle (0,0) (3,0) (1,1) [(0,2)] = true := by decide
example : emptyCircle (0,0) (3,0) (0,2) [(1,1)] = false := by decide
end MathKit.DelaunayVoronoi
