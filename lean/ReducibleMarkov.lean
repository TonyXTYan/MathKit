import Std
namespace MathKit.ReducibleMarkov
open Lean.Grind
variable {K : Type} [Field K]

def dot : List K → List K → K
 | x::xs, y::ys => x*y + dot xs ys
 | _, _ => 0

def step (columns : List (List K)) (v : List K) : List K := columns.map (dot v)
def scale (a : K) (v : List K) := v.map (a * ·)
def add (a b : List K) := List.zipWith (· + ·) a b
def total : List K → K | [] => 0 | x::xs => x + total xs

theorem dot_scale (a : K) (v c : List K) : dot (scale a v) c = a * dot v c := by
 induction v generalizing c with
 | nil => simp [dot,scale]; grind
 | cons x xs ih =>
   cases c with
   | nil => simp [dot,scale]; grind
   | cons y ys =>
     change (a*x)*y + dot (scale a xs) ys = a*(x*y+dot xs ys)
     rw [ih]; grind

theorem dot_add (u v c : List K) (h : u.length=v.length) :
  dot (add u v) c = dot u c + dot v c := by
 induction u generalizing v c with
 | nil => cases v with
   | nil => simp [dot,add]; grind
   | cons y ys => simp at h
 | cons x xs ih =>
   cases v with
   | nil => simp at h
   | cons y ys =>
     cases c with
     | nil => simp [add,dot]; grind
     | cons z zs =>
       change (x+y)*z + dot (add xs ys) zs = x*z+dot xs zs+(y*z+dot ys zs)
       rw [ih ys zs (by simpa using h)]; grind

theorem step_scale (columns : List (List K)) (a : K) (v : List K) :
  step columns (scale a v) = scale a (step columns v) := by
  induction columns with
  | nil => rfl
  | cons c cs ih =>
    change dot (scale a v) c :: step cs (scale a v) = (a * dot v c) :: scale a (step cs v)
    rw [dot_scale,ih]

theorem step_add (columns : List (List K)) (u v : List K) (h : u.length=v.length) :
  step columns (add u v) = add (step columns u) (step columns v) := by
  induction columns with
  | nil => rfl
  | cons c cs ih =>
    change dot (add u v) c :: step cs (add u v) =
      (dot u c + dot v c) :: add (step cs u) (step cs v)
    rw [dot_add u v c h,ih]

def stationary (p : List (List K)) (v : List K) : Prop := step p v = v
theorem stationary_scale (p : List (List K)) (a : K) (v : List K) (h : stationary p v) :
  stationary p (scale a v) := by unfold stationary at *; rw [step_scale,h]
theorem stationary_add (p : List (List K)) (u v : List K)
  (hl : u.length=v.length) (hu : stationary p u) (hv : stationary p v) :
  stationary p (add u v) := by unfold stationary at *; rw [step_add p u v hl,hu,hv]

def iterate (p : List (List K)) : Nat → List K → List K
 | 0,v => v
 | n+1,v => iterate p n (step p v)
theorem stationary_iterate (p : List (List K)) (v : List K) (h : stationary p v) (n : Nat) :
  iterate p n v = v := by
 induction n with
 | zero => rfl
 | succ n ih => simp [iterate,stationary] at h ⊢; rw [h,ih]
def prefixStates (p : List (List K)) (v : List K) (n : Nat) := (List.range (n+1)).map fun k => iterate p k v
theorem prefix_length (p : List (List K)) (v : List K) (n : Nat) : (prefixStates p v n).length=n+1 := by simp [prefixStates]

/- Finite list certificate for weighted harmonic residual, with explicit
   denominator scaling. The solver returns exact rational values; these
   theorems concern exact residuals and do not assert uniqueness of arbitrary data. -/
def weightedRow (weights : List K) (v : List K) := dot weights v
def harmonicRow (rowSum : K) (weights : List K) (v : List K) (value : K) : Prop :=
  rowSum * value = weightedRow weights v

theorem weighted_harmonic_scale (rowSum a : K) (weights v : List K) (value : K)
  (h : harmonicRow rowSum weights v value) :
  rowSum * (a*value) = a * weightedRow weights v := by
  unfold harmonicRow at h
  grind

theorem conditional_hitting_equation (rowSum expected rhs : K)
  (h : rowSum*expected-rhs=rowSum) (hnz : rowSum≠0) :
  expected=1+rhs/rowSum := by
  have a : expected*rowSum=(1+rhs/rowSum)*rowSum := by
    grind
  grind

theorem total_add (u v : List K) (h : u.length=v.length) :
    total (add u v)=total u+total v := by
  induction u generalizing v with
  | nil => cases v with
    | nil => simp [total,add]; grind
    | cons y ys => simp at h
  | cons x xs ih =>
    cases v with
    | nil => simp at h
    | cons y ys =>
      change x+y+total (add xs ys)=x+total xs+(y+total ys)
      rw [ih ys (by simpa using h)]; grind

theorem total_scale (a : K) (u : List K) : total (scale a u)=a*total u := by
  induction u with
  | nil => simp [total,scale]; grind
  | cons x xs ih =>
    change a*x+total (scale a xs)=a*(x+total xs)
    rw [ih]; grind

theorem mixture_two_mass (a b : K) (u v : List K)
  (hl : u.length=v.length) (hu : total u=1) (hv : total v=1) (hab : a+b=1) :
  total (add (scale a u) (scale b v))=1 := by
  rw [total_add _ _ (by simpa [scale] using hl),total_scale,total_scale,hu,hv]
  grind

theorem mixture_two_stationary (p : List (List K)) (a b : K) (u v : List K)
  (hl : u.length=v.length) (hu : stationary p u) (hv : stationary p v) :
  stationary p (add (scale a u) (scale b v)) :=
    stationary_add p _ _ (by simpa [scale] using hl)
      (stationary_scale p a u hu) (stationary_scale p b v hv)

/- Boolean reflexive transitive closure reference. Every successful check returns
   an actual finite path, with explicit composition, on an arbitrary state type. -/
inductive Path (edge : α → α → Prop) : α → α → Prop
 | refl (a) : Path edge a a
 | edge (h : edge a b) : Path edge a b
 | append : Path edge a b → Path edge b c → Path edge a c

def closure (edge : α → α → Bool) [DecidableEq α] : List α → α → α → Bool
 | [],a,b => decide (a=b) || edge a b
 | k::ks,a,b => closure edge ks a b || (closure edge ks a k && closure edge ks k b)
theorem closure_sound (edge : α → α → Bool) [DecidableEq α] (ks : List α) (a b : α)
  (h : closure edge ks a b=true) : Path (fun x y => edge x y=true) a b := by
 induction ks generalizing a b with
 | nil =>
   simp [closure] at h
   rcases h with h|h
   · subst b; exact Path.refl a
   · exact Path.edge h
 | cons k ks ih =>
   simp [closure] at h
   rcases h with h|⟨h₁,h₂⟩
   · exact ih a b h
   · exact Path.append (ih a k h₁) (ih k b h₂)

theorem path_closed (edge : α → α → Prop) (inside : α → Prop)
  (h : ∀ a b, inside a → edge a b → inside b) {a b : α}
  (p : Path edge a b) (ha : inside a) : inside b := by
 induction p with
 | refl => exact ha
 | edge e => exact h _ _ ha e
 | append _ _ ih₁ ih₂ => exact ih₂ (ih₁ ha)

theorem mutual_path_transitive (edge : α → α → Prop) {a b c : α}
  (h : Path edge a b ∧ Path edge b a) (g : Path edge b c ∧ Path edge c b) :
  Path edge a c ∧ Path edge c a := ⟨Path.append h.1 g.1,Path.append g.2 h.2⟩

/- Each edge contributes depth(u)+1-depth(v). The sum along a closed
   walk telescopes to its length; thus any common divisor of the edge
   increments divides every closed-walk length. This is one direction of
   the period gcd theorem, not a formal proof of the full SCC gcd algorithm. -/
def increments (depth : α → Int) : α → List α → Int
 | _,[] => 0
 | u,v::vs => depth u + 1 - depth v + increments depth v vs

theorem increments_telescope (depth : α → Int) (u : α) (vs : List α) :
  increments depth u vs = depth u + (vs.length : Int) - depth (vs.getLastD u) := by
  induction vs generalizing u with
  | nil => simp [increments]
  | cons v vs ih =>
    rw [increments,ih]
    cases vs with
    | nil => simp
    | cons w ws => simp [List.getLastD]; omega

/- Exact finite 4-state teaching case. Columns encode S→A 1/4,C 3/4;
   A and B cycle deterministically. Stationary does not imply raw convergence. -/
def periodicColumns : List (List Rat) := [[0,0,0,0],[1/4,0,1,0],[0,1,0,0],[3/4,0,0,1]]
def start : List Rat := [1,0,0,0]
def mix : List Rat := [0,1/8,1/8,3/4]
theorem periodic_stationary : step periodicColumns mix=mix := by decide +kernel
theorem periodic_first_step : iterate periodicColumns 1 start=[0,1/4,0,3/4] := by decide +kernel
theorem periodic_second_step : iterate periodicColumns 2 start=[0,0,1/4,3/4] := by decide +kernel
theorem periodic_poststep_mean :
  scale (1/2 : Rat) (add (iterate periodicColumns 1 start) (iterate periodicColumns 2 start))=mix := by decide +kernel
theorem periodic_not_fixed : iterate periodicColumns 1 start ≠ iterate periodicColumns 2 start := by decide +kernel

end MathKit.ReducibleMarkov
