import Std

/- Exact algebra and executable integer winding/contour certificate model.
   Floating transcendental evaluations and the analytic residue theorem are
   outside these exact algebraic statements. -/
namespace MathKit.ComplexMaps
open Lean.Grind
variable {K : Type} [Field K]

abbrev C (K : Type) := K × K
def cmul (a b : C K) : C K := (a.1*b.1-a.2*b.2,a.1*b.2+a.2*b.1)
def cdiv (a b : C K) : C K :=
    ((a.1*b.1+a.2*b.2)/(b.1^2+b.2^2),(a.2*b.1-a.1*b.2)/(b.1^2+b.2^2))
def dot (a b : C K) := a.1*b.1+a.2*b.2
def area (a b : C K) := a.1*b.2-a.2*b.1
def normSq (a : C K) := a.1^2+a.2^2

theorem mul_associative (a b c : C K) : cmul (cmul a b) c = cmul a (cmul b c) := by
  simp [cmul]; constructor <;> grind

theorem division_reconstruct (a b : C K) (h : normSq b ≠ 0) :
    cmul (cdiv a b) b = a := by
  rcases a with ⟨a₁,a₂⟩
  rcases b with ⟨b₁,b₂⟩
  simp [normSq] at h
  simp [cmul,cdiv]
  constructor <;> grind

theorem norm_multiplicative (a b : C K) :
    normSq (cmul a b) = normSq a * normSq b := by simp [cmul,normSq]; grind

/-- Local multiplication by a noncritical complex derivative scales both
    dot product and signed area by its squared modulus (orientation-preserving
    for a nonzero multiplier in the real ordered-field model). -/
theorem dot_scale (m u v : C K) :
    dot (cmul m u) (cmul m v) = normSq m * dot u v := by simp [dot,cmul,normSq]; grind

theorem area_scale (m u v : C K) :
    area (cmul m u) (cmul m v) = normSq m * area u v := by simp [area,cmul,normSq]; grind

theorem rotate_basis (m : C K) :
    dot (cmul m (1,0)) (cmul m (0,1)) = 0 ∧
      normSq (cmul m (1,0)) = normSq (cmul m (0,1)) := by
  simp [cmul,dot,normSq]; constructor <;> grind

theorem sqrt_reconstruction (x y r u : K) (h : r^2=x^2+y^2)
    (hu : u^2=(r+x)/2) (nz : u ≠ 0) (two : (2:K) ≠ 0) :
    cmul (u,y/(2*u)) (u,y/(2*u)) = (x,y) := by
  simp [cmul]
  constructor <;> grind

theorem sqrt_reconstruction_imag (x y r v : K) (h : r^2=x^2+y^2)
    (hv : v^2=(r-x)/2) (nz : v ≠ 0) (two : (2:K) ≠ 0) :
    cmul (y/(2*v),v) (y/(2*v),v) = (x,y) := by
  simp [cmul]
  constructor <;> grind

theorem division_scaled (a b : C K) (s : K) (hs : s≠0) (hn : normSq b ≠ 0) :
    cdiv (a.1/s,a.2/s) (b.1/s,b.2/s) = cdiv a b := by
  rcases a with ⟨ax,ay⟩
  rcases b with ⟨bx,byy⟩
  simp [normSq] at hn
  simp [cdiv]
  constructor <;> grind

theorem angle_ratio (m u v : C K) (hm : normSq m ≠ 0) (hd : dot u v ≠ 0) :
    area (cmul m u) (cmul m v) / dot (cmul m u) (cmul m v) =
      area u v / dot u v := by
  rw [area_scale,dot_scale]
  grind

def mobius (a b c d z : K) := (a*z+b)/(c*z+d)

theorem mobius_difference (a b c d z h : K)
    (nz : c*z+d ≠ 0) (nw : c*(z+h)+d ≠ 0) :
    mobius a b c d (z+h)-mobius a b c d z =
      (a*d-b*c)*h/((c*z+d)*(c*(z+h)+d)) := by
  unfold mobius
  grind

theorem mobius_tangent (a b c d z : K) (nz : c*z+d ≠ 0) :
    ((a*d-b*c)/(c*z+d))/(c*z+d) = (a*d-b*c)/(c*z+d)^2 := by grind

theorem mobius_inverse (a b c d z : K) (nz : c*z+d ≠ 0) (det : a*d-b*c ≠ 0) :
    mobius d (-b) (-c) a (mobius a b c d z) = z := by
  unfold mobius
  grind

theorem quotient_derivative (p dp q dq : K) (nz : q ≠ 0) :
    (dp-(p/q)*dq)/q = (dp*q-p*dq)/q^2 := by grind

-- Ascending coefficients. Both value and derivative are evaluated by Horner.
def poly (z : K) : List K → K
  | [] => 0
  | a::as => a+z*poly z as

def horner (z : K) : List K → K × K
  | [] => (0,0)
  | a::as =>
      let (p,d) := horner z as
      (a+z*p,p+z*d)

theorem horner_value (z : K) (a : List K) : (horner z a).1=poly z a := by
  induction a with
  | nil => rfl
  | cons a as ih =>
    change a+z*(horner z as).1=a+z*poly z as
    rw [ih]

/-- Exact polynomial finite-difference factor. Its diagonal equals the
    simultaneous Horner derivative; no analytic limit assumption is hidden. -/
def dividedDifference (z w : K) : List K → K
  | [] => 0
  | _::as => poly w as+z*dividedDifference z w as

theorem polynomial_difference (z w : K) (a : List K) :
    poly w a-poly z a=(w-z)*dividedDifference z w a := by
  induction a with
  | nil => simp [poly,dividedDifference]; grind
  | cons a as ih => simp only [poly,dividedDifference]; grind

theorem derivative_diagonal (z : K) (a : List K) :
    (horner z a).2=dividedDifference z z a := by
  induction a with
  | nil => rfl
  | cons a as ih =>
    change (horner z as).1+z*(horner z as).2=poly z as+z*dividedDifference z z as
    rw [horner_value,ih]

-- Exact local midpoint quadrature characteristic for a quadratic.
def quadratic (a b c t : K) := a*t^2+b*t+c
def primitive (a b c t : K) := a*t^3/3+b*t^2/2+c*t

theorem midpoint_quadratic [IsCharP K 0] (a b c u h : K) :
    primitive a b c (u+h)-primitive a b c u-h*quadratic a b c (u+h/2)=a*h^3/12 := by
  unfold primitive quadratic
  grind

theorem midpoint_affine (b c u h : K) (two : (2:K) ≠ 0) :
    primitive 0 b c (u+h)-primitive 0 b c u=h*quadratic 0 b c (u+h/2) := by
  unfold primitive quadratic
  grind

attribute [local instance] Semiring.natCast
def total (f : Nat → K) : Nat → K
  | 0 => 0
  | n+1 => total f n+f n

theorem total_constant (x : K) (n : Nat) : total (fun _ => x) n=(Nat.cast n:K)*x := by
  induction n with
  | zero => rw [total,Semiring.natCast_zero];grind
  | succ n ih => rw [total,ih,Semiring.natCast_succ];grind

theorem composite_midpoint_error [IsCharP K 0] (a b c u h : K) (n : Nat) :
    total (fun j => primitive a b c (u+(Nat.cast j:K)*h+h)-
      primitive a b c (u+(Nat.cast j:K)*h)-
      h*quadratic a b c (u+(Nat.cast j:K)*h+h/2)) n =
      (Nat.cast n:K)*a*h^3/12 := by
  have eq : (fun j => primitive a b c (u+(Nat.cast j:K)*h+h)-
      primitive a b c (u+(Nat.cast j:K)*h)-
      h*quadratic a b c (u+(Nat.cast j:K)*h+h/2)) =
      (fun _ : Nat => a*h^3/12) := by
    funext j
    exact midpoint_quadratic a b c (u+(Nat.cast j:K)*h) h
  rw [eq,total_constant]
  grind

theorem midpoint_refinement [IsCharP K 0] (a h : K) :
    2*(a*(h/2)^3/12)=(a*h^3/12)/4 := by grind

-- Integer ray-crossing geometry. Each cross product is exact in the bounded
-- implementation domain; these proofs apply to arbitrary mathematical integers.
abbrev P := Int × Int
abbrev Edge := P × P
def cross (a b p : P) : Int :=
    (b.1-a.1)*(p.2-a.2)-(b.2-a.2)*(p.1-a.1)
def onSegment (a b p : P) : Prop :=
    cross a b p=0 ∧ min a.1 b.1≤p.1 ∧ p.1≤max a.1 b.1 ∧
    min a.2 b.2≤p.2 ∧ p.2≤max a.2 b.2
instance (a b p : P) : Decidable (onSegment a b p) := by unfold onSegment; infer_instance

def contribution (a b p : P) : Int :=
    if a.2≤p.2 ∧ p.2<b.2 ∧ 0<cross a b p then 1
    else if b.2≤p.2 ∧ p.2<a.2 ∧ cross a b p<0 then -1 else 0

theorem cross_reverse (a b p : P) : cross b a p = -cross a b p := by unfold cross;grind

theorem on_segment_reverse (a b p : P) : onSegment b a p ↔ onSegment a b p := by
  unfold onSegment
  rw [cross_reverse]
  grind

theorem edge_reverse (a b p : P) : contribution b a p = -contribution a b p := by
  unfold contribution
  rw [cross_reverse]
  have up : (b.2≤p.2 ∧ p.2<a.2 ∧ 0 < -cross a b p) ↔
      (b.2≤p.2 ∧ p.2<a.2 ∧ cross a b p<0) := by omega
  have down : (a.2≤p.2 ∧ p.2<b.2 ∧ -cross a b p<0) ↔
      (a.2≤p.2 ∧ p.2<b.2 ∧ 0<cross a b p) := by omega
  simp only [up,down]
  by_cases h₁ : a.2≤p.2 ∧ p.2<b.2 ∧ 0<cross a b p <;>
    by_cases h₂ : b.2≤p.2 ∧ p.2<a.2 ∧ cross a b p<0 <;>
    simp [h₁,h₂] <;> omega

theorem repeat_vertex (a p : P) : contribution a a p=0 := by unfold contribution;grind

def sumEdges (p : P) : List Edge → Int
  | [] => 0
  | e::es => contribution e.1 e.2 p+sumEdges p es

def windingEdges (p : P) : List Edge → Option Int
  | [] => some 0
  | e::es =>
      if onSegment e.1 e.2 p then none
      else (windingEdges p es).map (fun n => contribution e.1 e.2 p+n)

def validEdges (p : P) (e : List Edge) : Prop :=
    ∀ edge ∈ e, ¬ onSegment edge.1 edge.2 p

theorem checked_valid (p : P) (e : List Edge) (h : validEdges p e) :
    windingEdges p e=some (sumEdges p e) := by
  induction e with
  | nil => rfl
  | cons e es ih =>
    have he : ¬onSegment e.1 e.2 p := h e (by simp)
    have hs : validEdges p es := fun a ha => h a (by simp [ha])
    simp [windingEdges,sumEdges,he,ih hs]

theorem checked_invalid (p : P) (e : List Edge) (edge : Edge) (hm : edge ∈ e)
    (hs : onSegment edge.1 edge.2 p) : windingEdges p e=none := by
  induction e with
  | nil => simp at hm
  | cons e es ih =>
    rcases List.mem_cons.mp hm with h | h
    · subst e; simp [windingEdges,hs]
    · by_cases bad : onSegment e.1 e.2 p
      · simp [windingEdges,bad]
      · simp [windingEdges,bad,ih h]

theorem sum_append (p : P) (a b : List Edge) :
    sumEdges p (a++b)=sumEdges p a+sumEdges p b := by
  induction a with
  | nil => simp [sumEdges]
  | cons e es ih => simp only [List.cons_append,sumEdges,ih];omega

def reverseEdges (a : List Edge) : List Edge := a.reverse.map (fun e => (e.2,e.1))

theorem reverse_sum (p : P) (e : List Edge) :
    sumEdges p (reverseEdges e) = -sumEdges p e := by
  induction e with
  | nil => rfl
  | cons e es ih =>
    simp only [reverseEdges,List.reverse_cons,List.map_append,List.map_cons,List.map_nil,sum_append,sumEdges]
    change sumEdges p (reverseEdges es)+(contribution e.2 e.1 p+0) =
      -(contribution e.1 e.2 p+sumEdges p es)
    rw [ih,edge_reverse];omega

theorem reverse_valid (p : P) (e : List Edge) (h : validEdges p e) :
    validEdges p (reverseEdges e) := by
  intro edge hm bad
  unfold reverseEdges at hm
  obtain ⟨a,ha,he⟩ := List.mem_map.mp hm
  have hin : a ∈ e := List.mem_reverse.mp ha
  have hb : onSegment a.2 a.1 p := by simpa [← he] using bad
  exact h a hin ((on_segment_reverse a.1 a.2 p).mp hb)

theorem checked_reversal (p : P) (e : List Edge) (h : validEdges p e) :
    windingEdges p (reverseEdges e) = (windingEdges p e).map Int.neg := by
  rw [checked_valid p _ (reverse_valid p e h),checked_valid p _ h,reverse_sum]
  rfl

theorem checked_accumulation (p : P) (a b : List Edge)
    (ha : validEdges p a) (hb : validEdges p b) :
    windingEdges p (a++b) =
      (windingEdges p a).bind (fun x => (windingEdges p b).map (fun y => x+y)) := by
  have h : validEdges p (a++b) := by
    intro edge hm
    rcases List.mem_append.mp hm with h | h
    · exact ha edge h
    · exact hb edge h
  rw [checked_valid p _ h,checked_valid p _ ha,checked_valid p _ hb,sum_append]
  rfl

def closeFrom (first previous : P) : List P → List Edge
  | [] => [(previous,first)]
  | x::xs => (previous,x)::closeFrom first x xs

def polygonEdges : List P → List Edge
  | [] => []
  | x::xs => closeFrom x x xs

theorem close_count (first previous : P) (xs : List P) :
    (closeFrom first previous xs).length = xs.length+1 := by
  induction xs generalizing previous with
  | nil => rfl
  | cons x xs ih => simp [closeFrom,ih]

theorem polygon_count (v : List P) : (polygonEdges v).length=v.length := by
  cases v with
  | nil => rfl
  | cons x xs => simp [polygonEdges,close_count]

def windingPolygon (v : List P) (p : P) := windingEdges p (polygonEdges v)

theorem square_polygon :
    windingPolygon [(-2,-2),(2,-2),(2,2),(-2,2)] (0,0)=some 1 := by decide

-- Closed polygon fixture with implicit final edge, repeated traversal and
-- reversed orientation. The same integers are in the shared reference corpus.
def square : List Edge :=
    [((-2,-2),(2,-2)),((2,-2),(2,2)),((2,2),(-2,2)),((-2,2),(-2,-2))]

theorem square_winding : windingEdges (0,0) square=some 1 := by decide
theorem square_twice : windingEdges (0,0) (square++square)=some 2 := by decide
theorem square_reverse : windingEdges (0,0) (reverseEdges square)=some (-1) := by decide
theorem square_outside : windingEdges (4,0) square=some 0 := by decide
theorem square_pole : windingEdges (2,0) square=none := by decide

def cutEdge (a b : P) : Bool := decide (
    (a.2=0 ∧ a.1≤0) ∨ (b.2=0 ∧ b.1≤0) ∨
      (((a.2<0 ∧ 0<b.2) ∨ (b.2<0 ∧ 0<a.2)) ∧
       let n := a.1*b.2-b.1*a.2
       let d := b.2-a.2
       n=0 ∨ ((n<0 ∧ ¬ d<0) ∨ (d<0 ∧ ¬ n<0))))

theorem cut_negative_axis : cutEdge (-1,-2) (-1,2)=true := by decide
theorem cut_positive_axis : cutEdge (1,-2) (1,2)=false := by decide
theorem cut_endpoint : cutEdge (0,0) (2,2)=true := by decide

theorem cut_intersection_formula (ax ay bx byy : K) (nz : byy-ay ≠ 0) :
    ax+(bx-ax)*(-ay/(byy-ay)) = (ax*byy-bx*ay)/(byy-ay) := by grind

theorem positive_den_sign (n d : Rat) (hd : 0<d) :
    n/d≤0 ↔ n≤0 := by
  have hi := Rat.inv_pos.mpr hd
  rw [Rat.div_def]
  constructor
  · intro h
    by_cases hn : n≤0
    · exact hn
    · have hp : 0<n := by grind
      have pos := Rat.mul_pos hp hi
      grind
  · intro h
    have hn : 0≤-n := by grind
    have pos := Rat.mul_nonneg hn (Rat.le_of_lt hi)
    grind

theorem cut_sign (n d : Rat) (hd : d≠0) :
    n/d≤0 ↔ n=0 ∨ (n<0 ∧ ¬d<0) ∨ (d<0 ∧ ¬n<0) := by
  by_cases hp : 0<d
  · rw [positive_den_sign n d hp]
    grind
  · have hn : 0< -d := by grind
    rw [show n/d=(-n)/(-d) by grind,positive_den_sign (-n) (-d) hn]
    grind

/-- Squared perpendicular distance identity under nonzero edge length,
    used only when the perpendicular foot lies within the segment. -/
theorem distance_identity (dx dy px py : K) (nz : dx^2+dy^2 ≠ 0) :
    px^2+py^2-(px*dx+py*dy)^2/(dx^2+dy^2) =
      (dx*py-dy*px)^2/(dx^2+dy^2) := by grind

def residue (order : Nat) (r : K) := if order=1 then r else 0
theorem simple_residue (r : K) : residue 1 r=r := by simp [residue]
theorem higher_residue (r : K) (order : Nat) (h : 1<order) :
    residue order r=0 := by simp [residue,show order≠1 by omega]

/-- Algebraic derivative of the selected higher-order pole primitive,
    for orders 2,3,4. This is not a proof of the general residue theorem. -/
theorem double_pole_primitive (r z : K) (_nz : z ≠ 0) :
    (-r)*(-1)/z^2 = r/z^2 := by grind

theorem triple_pole_primitive [IsCharP K 0] (r z : K) (_nz : z ≠ 0) :
    (-r/2)*(-2)/z^3 = r/z^3 := by grind

theorem fourth_pole_primitive [IsCharP K 0] (r z : K) (_nz : z ≠ 0) :
    (-r/3)*(-3)/z^4 = r/z^4 := by grind

-- Exact coefficient grouping is algebraic; FastTwoSum floating error is not certified.
def coefficientSum : List K → K
  | [] => 0
  | r::rs => r+coefficientSum rs

def groupedTerms (d : K) : List K → K
  | [] => 0
  | r::rs => r/d+groupedTerms d rs

theorem coalesce_same_pole (d : K) (rs : List K) (_nz : d≠0) :
    groupedTerms d rs=coefficientSum rs/d := by
  induction rs with
  | nil => simp [groupedTerms,coefficientSum]; grind
  | cons r rs ih =>
    simp only [groupedTerms,coefficientSum,ih]
    grind

theorem coalesce_residue_weight (w : K) (rs : List K) :
    coefficientSum (rs.map (fun r => w*r))=w*coefficientSum rs := by
  induction rs with
  | nil => simp [coefficientSum]; grind
  | cons r rs ih =>
    simp only [List.map_cons,coefficientSum,ih]
    grind

theorem exact_cancellation (a r : K) : coefficientSum [a,r,-a]=r := by
  simp [coefficientSum]
  grind

end MathKit.ComplexMaps
