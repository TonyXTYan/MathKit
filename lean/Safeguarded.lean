import Std
/- Exact reference algorithms and conditional characteristics. No floating
   point enclosure or arbitrary continuity/derivative theorem. -/
namespace MathKit.Safeguarded
open Lean.Grind
structure Bracket where
  lo : Rat
  hi : Rat
  deriving DecidableEq
def width (i : Bracket) := i.hi-i.lo
def mid (i : Bracket) := i.lo+(i.hi-i.lo)/2
def opposite (a b : Rat) : Prop := (a<0∧0<b) ∨ (b<0∧0<a)
instance (a b : Rat) : Decidable (opposite a b) := inferInstanceAs (Decidable ((a<0∧0<b)∨(b<0∧0<a)))
def bracket (f : Rat→Rat) (i : Bracket) : Prop :=
  i.lo≤i.hi ∧ (f i.lo=0 ∨ f i.hi=0 ∨ opposite (f i.lo) (f i.hi))
def keep (f : Rat→Rat) (i : Bracket) (p : Rat) : Bracket :=
  if f i.lo=0 then ⟨i.lo,i.lo⟩ else if f i.hi=0 then ⟨i.hi,i.hi⟩ else if f p=0 then ⟨p,p⟩
  else if opposite (f i.lo) (f p) then ⟨i.lo,p⟩ else ⟨p,i.hi⟩
theorem mid_inside (i : Bracket) (h : i.lo≤i.hi) : i.lo≤mid i ∧ mid i≤i.hi := by
  simp [mid]; grind
theorem keep_inside (f : Rat→Rat) (i : Bracket) (p : Rat) (h : i.lo≤p ∧ p≤i.hi) :
    i.lo≤(keep f i p).lo ∧ (keep f i p).hi≤i.hi ∧ (keep f i p).lo≤(keep f i p).hi := by
  unfold keep;split <;> grind
theorem keep_bracket (f : Rat→Rat) (i : Bracket) (p : Rat)
    (h : bracket f i) (hp : i.lo≤p ∧ p≤i.hi) : bracket f (keep f i p) := by
  unfold bracket at *
  unfold keep;split <;> try grind
  split <;> try grind
  split <;> try grind
  split <;> simp_all [opposite] <;> grind
def bisect (f : Rat→Rat) (i : Bracket) := keep f i (mid i)
theorem bisect_bracket (f : Rat→Rat) (i : Bracket) (h : bracket f i) :
    bracket f (bisect f i) := keep_bracket f i (mid i) h (mid_inside i h.1)
theorem bisect_width (f : Rat→Rat) (i : Bracket) (h : i.lo≤i.hi) :
    width (bisect f i)≤width i/2 := by
  unfold bisect keep width mid
  split <;> grind
def iterate (f : Rat→Rat) (i : Bracket) : Nat→Bracket
  | 0=>i
  | n+1=>bisect f (iterate f i n)
theorem iterate_bracket (f : Rat→Rat) (i : Bracket) (h : bracket f i) (n : Nat) :
    bracket f (iterate f i n) := by
  induction n with
  | zero=>exact h
  | succ n ih=>exact bisect_bracket f (iterate f i n) ih
theorem iterate_width_step (f : Rat→Rat) (i : Bracket) (h : bracket f i) (n : Nat) :
    width (iterate f i (n+1))≤width (iterate f i n)/2 :=
  bisect_width f (iterate f i n) (iterate_bracket f i h n).1
def halfBound (w : Rat) : Nat→Rat
  | 0=>w
  | n+1=>halfBound w n/2
theorem iterate_width (f : Rat→Rat) (i : Bracket) (h : bracket f i) (n : Nat) :
    width (iterate f i n) ≤ halfBound (width i) n := by
  induction n with
  | zero=>simp [iterate,halfBound]
  | succ n ih=>
    have hh:=iterate_width_step f i h n
    rw [halfBound]
    grind
def guard (i : Bracket) (p : Rat) : Rat :=
  if i.lo<p ∧ p<i.hi ∧ width i/4≤p-i.lo ∧ width i/4≤i.hi-p then p else mid i
theorem guard_inside (i : Bracket) (p : Rat) (h : i.lo≤i.hi) :
    i.lo≤guard i p ∧ guard i p≤i.hi := by
  unfold guard; split
  · grind
  · exact mid_inside i h
theorem guard_central (i : Bracket) (p : Rat) (h : i.lo≤i.hi) :
    width i/4≤guard i p-i.lo ∧ width i/4≤i.hi-guard i p := by
  unfold guard;split <;> simp_all [width,mid] <;> grind
theorem guarded_width (f : Rat→Rat) (i : Bracket) (p : Rat) (h : i.lo≤i.hi) :
    width (keep f i (guard i p))≤3*width i/4 := by
  have hc:=guard_central i p h
  unfold width at *
  unfold keep
  split <;> grind
/-- No sign theorem asserts existence for a discontinuous function. If an exact
    root r lies in this bracket, its distance from midpoint is bounded. -/
theorem conditional_radius (i : Bracket) (r : Rat) (h : i.lo≤r ∧ r≤i.hi) :
    r-mid i≤width i/2 ∧ mid i-r≤width i/2 := by
  simp [mid,width]; grind

-- Exact interpolation formulas (including stored two-point numerator).
def linear (a b fa fb t : Rat) := ((b-t)*fa+(t-a)*fb)/(b-a)
theorem linear_left (a b fa fb : Rat) (h : b-a≠0) : linear a b fa fb a=fa := by
  unfold linear;grind
theorem linear_right (a b fa fb : Rat) (h : b-a≠0) : linear a b fa fb b=fb := by
  unfold linear;grind
theorem linear_affine (a b t m c : Rat) (h : b-a≠0) :
    linear a b (m*a+c) (m*b+c) t=m*t+c := by
  unfold linear;grind
theorem linear_weights (a b t : Rat) (h : b-a≠0) :
    (b-t)/(b-a)+(t-a)/(b-a)=1 := by grind
theorem barycentric_two (a b fa fb t : Rat)
    (ha : t-a≠0) (hb : t-b≠0) (hd : b-a≠0)
    (hn : (1/(a-b))/(t-a)+(1/(b-a))/(t-b)≠0) :
    ((1/(a-b))/(t-a)*fa+(1/(b-a))/(t-b)*fb)/
      ((1/(a-b))/(t-a)+(1/(b-a))/(t-b))=linear a b fa fb t := by
  unfold linear;grind
-- Exact finite barycentric evaluation from supplied denominator terms.
def dot (a b : List Rat) : Rat :=
  match a,b with
  | x::xs,y::ys=>x*y+dot xs ys
  | _,_=>0
def total : List Rat→Rat
  | []=>0
  | x::xs=>x+total xs
def barycentric (terms values : List Rat) : Rat := dot terms values/total terms
theorem dot_constant (a : List Rat) (c : Rat) : dot a (a.map fun _=>c)=c*total a := by
  induction a with
  | nil=>simp [dot,total]
  | cons x xs ih=>simp [dot,total,ih];grind
theorem barycentric_constant (a : List Rat) (c : Rat) (h : total a≠0) :
    barycentric a (a.map fun _=>c)=c := by
  unfold barycentric;rw [dot_constant];grind

-- Exact Simpson/Richardson panel and bounded depth adaptive reference.
def simpson (f : Rat→Rat) (a b : Rat) := (b-a)*(f a+4*f (a+(b-a)/2)+f b)/6
def refine (f : Rat→Rat) (a b : Rat) :=
  let m:=a+(b-a)/2
  simpson f a m+simpson f m b
def corrected (f : Rat→Rat) (a b : Rat) :=
  refine f a b+(refine f a b-simpson f a b)/15
theorem corrected_formula (f : Rat→Rat) (a b : Rat) :
    corrected f a b=(16*refine f a b-simpson f a b)/15 := by unfold corrected;grind
theorem corrected_quartic (a b : Rat) :
    corrected (fun x=>x^4) a b=(b^5-a^5)/5 := by
  unfold corrected refine simpson;grind
theorem corrected_quintic (a b : Rat) :
    corrected (fun x=>x^5) a b=(b^6-a^6)/6 := by
  unfold corrected refine simpson;grind
def adaptive (f : Rat→Rat) (accept : Rat→Rat→Bool) : Nat→Rat→Rat→Rat
  | 0,a,b=>corrected f a b
  | n+1,a,b=>if accept a b then corrected f a b else
      let m:=a+(b-a)/2
      adaptive f accept n a m+adaptive f accept n m b
theorem adaptive_quartic (accept : Rat→Rat→Bool) (n : Nat) (a b : Rat) :
    adaptive (fun x=>x^4) accept n a b=(b^5-a^5)/5 := by
  induction n generalizing a b with
  | zero=>exact corrected_quartic a b
  | succ n ih=>
    unfold adaptive
    split
    · exact corrected_quartic a b
    · simp only [ih];grind
theorem adaptive_quintic (accept : Rat→Rat→Bool) (n : Nat) (a b : Rat) :
    adaptive (fun x=>x^5) accept n a b=(b^6-a^6)/6 := by
  induction n generalizing a b with
  | zero=>exact corrected_quintic a b
  | succ n ih=>
    unfold adaptive
    split
    · exact corrected_quintic a b
    · simp only [ih];grind
/-- One cached panel comparison evaluates exactly two new quarter points.
    For a normally completed finite full binary partition, all internal
    nodes split and all leaves are accepted. -/
inductive Partition where
  | leaf
  | split : Partition → Partition → Partition
def leaves : Partition→Nat
  | .leaf=>1
  | .split l r=>leaves l+leaves r
def comparisons : Partition→Nat
  | .leaf=>1
  | .split l r=>1+comparisons l+comparisons r
theorem comparisons_leaves (t : Partition) :
    comparisons t+1=2*leaves t := by
  induction t with
  | leaf=>rfl
  | split l r hl hr=>simp only [comparisons,leaves];omega
theorem cached_evaluation_count (t : Partition) :
    3+2*comparisons t=4*leaves t+1 := by
  have h:=comparisons_leaves t;omega
/-- Exact alias counterexample: all five sampled points vanish, so even
    the corrected/refinement difference is zero despite nonzero interior. -/
def alias (x : Rat) := (x*(1-x)*(x-1/4)*(x-1/2)*(x-3/4))^2
theorem alias_coarse : simpson alias 0 1=0 := by unfold simpson alias;grind
theorem alias_refined : refine alias 0 1=0 := by unfold refine simpson alias;grind
theorem alias_nonzero_interior : alias (1/8)>0 := by unfold alias;grind
end MathKit.Safeguarded
