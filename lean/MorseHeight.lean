import Std
namespace MathKit.MorseHeight
def horizontalSq (a b : Int) := a*a+b*b
def totalSq (a b c : Int) := horizontalSq a b+c*c
inductive Kind where
  | constant | circles | isolated
  deriving DecidableEq, Repr
def sphereKind (a b c : Int) : Kind :=
  if totalSq a b c=0 then .constant else .isolated
def torusKind (a b c : Int) : Kind :=
  if totalSq a b c=0 then .constant else if horizontalSq a b=0 then .circles else .isolated
def saddleDiff (R r a b c : Int) := R*R*horizontalSq a b-r*r*totalSq a b c
def saddleOrder (R r a b c : Int) : Ordering := compare (saddleDiff R r a b c) 0
def sign (positive : Bool) : Int := if positive then 1 else -1
def hessianSigns (side alignment : Bool) : Int × Int := (-sign side,-sign alignment)
def index (side alignment : Bool) : Nat := (if side then 1 else 0)+(if alignment then 1 else 0)
def localDegree (i : Nat) : Int := if i%2=0 then 1 else -1
def torusChoices : List (Bool × Bool) := [(false,false),(true,false),(false,true),(true,true)]
def torusIndexSum : Int := (torusChoices.map fun (side,al) => localDegree (index side al)).sum
def sphereIndexSum : Int := ([0,2].map localDegree).sum
def cvNumerator (A : Int) (side alignment : Bool) := sign alignment*sign side*A
def svNumerator (B : Int) (alignment : Bool) := sign alignment*B
def radialNumerator (R r A S : Int) (side al : Bool) := R*S+r*cvNumerator A side al
def torusHessianNumerators (R r A S : Int) (side al : Bool) : Int × Int :=
  (-sign side*A*radialNumerator R r A S side al,-sign al*r*S*S)
-- Exact scaled trigonometric stationary/normalization identities. For noninteger
-- square roots the runtime uses approximations, the symbolic algebra is
-- separately checked over radicals; no formal binary64 transcendental theorem.
theorem cv_sv_norm (A B : Int) (side al : Bool) :
    cvNumerator A side al * cvNumerator A side al + svNumerator B al * svNumerator B al = A*A+B*B := by
  cases side <;> cases al <;> simp [cvNumerator,svNumerator,sign]
  all_goals grind
theorem v_stationary (A B : Int) (side al : Bool) :
    -sign side*A*svNumerator B al+B*cvNumerator A side al=0 := by
  cases side <;> cases al <;> simp [cvNumerator,svNumerator,sign]
  all_goals grind
theorem horizontal_nonneg (a b : Int) : 0≤horizontalSq a b := by
  unfold horizontalSq
  have ha : 0≤a*a := by simpa [Int.pow_succ] using Int.sq_nonneg a
  have hb : 0≤b*b := by simpa [Int.pow_succ] using Int.sq_nonneg b
  omega
theorem horizontal_zero (a b : Int) : horizontalSq a b=0 ↔ a=0 ∧ b=0 := by
  unfold horizontalSq
  have ha : 0≤a*a := by simpa [Int.pow_succ] using Int.sq_nonneg a
  have hb : 0≤b*b := by simpa [Int.pow_succ] using Int.sq_nonneg b
  constructor
  · intro h
    have h1 : a*a=0 := by omega
    have h2 : b*b=0 := by omega
    exact ⟨(Int.mul_eq_zero.mp h1).elim id id,(Int.mul_eq_zero.mp h2).elim id id⟩
  · rintro ⟨rfl,rfl⟩; decide
theorem total_zero (a b c : Int) : totalSq a b c=0 ↔ a=0 ∧ b=0 ∧ c=0 := by
  unfold totalSq
  have ha := horizontal_nonneg a b
  have hc : 0≤c*c := by simpa [Int.pow_succ] using Int.sq_nonneg c
  constructor
  · intro h
    have hh : horizontalSq a b=0 := by omega
    have hz : c*c=0 := by omega
    obtain ⟨h1,h2⟩ := (horizontal_zero a b).mp hh
    exact ⟨h1,h2,(Int.mul_eq_zero.mp hz).elim id id⟩
  · rintro ⟨rfl,rfl,rfl⟩; decide
theorem sphere_constant_class (a b c : Int) :
    sphereKind a b c=.constant ↔ a=0 ∧ b=0 ∧ c=0 := by
  simp [sphereKind,total_zero]
theorem sphere_critical_sign (S : Int) (maximum : Bool) (hS : 0<S) :
    (-sign maximum*S<0 ↔ maximum=true) ∧ -sign maximum*S≠0 := by
  cases maximum <;> simp [sign] <;> omega
theorem circle_transverse_sign (r magnitude : Int) (maximum : Bool)
    (hr : 0<r) (hm : 0<magnitude) :
    (-sign maximum*r*magnitude<0 ↔ maximum=true) ∧ -sign maximum*r*magnitude≠0 := by
  have h := Int.mul_pos hr hm
  cases maximum <;> simp [sign] <;> grind
theorem axis_class (a b c : Int) :
    torusKind a b c=.circles ↔ a=0 ∧ b=0 ∧ c≠0 := by
  simp [torusKind,total_zero,horizontal_zero]
  grind
theorem isolated_class (a b c : Int) :
    torusKind a b c=.isolated ↔ a≠0 ∨ b≠0 := by
  simp [torusKind,total_zero,horizontal_zero]
  grind
theorem index_counts_negatives (side al : Bool) :
    index side al = (if (hessianSigns side al).1<0 then 1 else 0)+(if (hessianSigns side al).2<0 then 1 else 0) := by
  cases side <;> cases al <;> decide
theorem torus_sum : torusIndexSum=0 := by decide
theorem sphere_sum : sphereIndexSum=2 := by decide
theorem radial_positive (R r A S : Int) (side al : Bool)
    (hr : 0<r) (hR : r<R) (hA : 0<A) (hS : A≤S) :
    0<radialNumerator R r A S side al := by
  have hpos : 0<S := by omega
  have h1 : 0<(R-r)*S := Int.mul_pos (by omega) hpos
  have h2 : 0≤r*(S-A) := Int.mul_nonneg (by omega) (by omega)
  have h3 : 0<R*S := Int.mul_pos (by omega) hpos
  have h4 : 0<r*A := Int.mul_pos hr hA
  have ident : R*S-r*A=(R-r)*S+r*(S-A) := by grind
  have hminus : 0<R*S-r*A := by omega
  cases side <;> cases al <;> simp [radialNumerator,cvNumerator,sign]
  all_goals first | omega | grind
theorem hessian_label_sound (R r A S : Int) (side al : Bool)
    (hr : 0<r) (hR : r<R) (hA : 0<A) (hS : A≤S) :
    ((torusHessianNumerators R r A S side al).1<0 ↔ side=true) ∧
    ((torusHessianNumerators R r A S side al).2<0 ↔ al=true) ∧
    (torusHessianNumerators R r A S side al).1≠0 ∧
    (torusHessianNumerators R r A S side al).2≠0 := by
  have hpos : 0<S := by omega
  have hh := radial_positive R r A S side al hr hR hA hS
  have h1 := Int.mul_pos hA hh
  have h2 := Int.mul_pos (Int.mul_pos hr hpos) hpos
  cases side <;> cases al <;> simp [torusHessianNumerators,sign]
  all_goals grind
theorem squared_difference_factor (x y : Int) : x*x-y*y=(x-y)*(x+y) := by grind
theorem squared_order (x y : Int) (hx : 0<x) (hy : 0<y) :
    (x*x-y*y=0 ↔ x=y) ∧ (0<x*x-y*y ↔ y<x) := by
  have h := squared_difference_factor x y
  have hpos : 0<x+y := by omega
  constructor
  · constructor
    · intro hz
      have hm : (x-y)*(x+y)=0 := by omega
      rcases Int.mul_eq_zero.mp hm with h1 | h2 <;> omega
    · intro he; subst y; omega
  · constructor
    · intro hp
      by_cases hlt : y<x
      · exact hlt
      · have hm := Int.mul_nonpos_of_nonpos_of_nonneg (show x-y≤0 by omega) (show 0≤x+y by omega)
        omega
    · intro hp
      have hm := Int.mul_pos (show 0<x-y by omega) hpos
      omega
theorem saddle_factor_under_root_identities (R r a b c A S : Int)
    (ha : A*A=horizontalSq a b) (hs : S*S=totalSq a b c) :
    saddleDiff R r a b c=(R*A-r*S)*(R*A+r*S) := by
  unfold saddleDiff
  rw [←ha,←hs]
  grind
example : saddleDiff 5 3 3 0 4=0 := by decide
example : torusKind 0 0 (-1)=.circles := by decide
example : sphereKind 0 0 0=.constant := by decide
end MathKit.MorseHeight
