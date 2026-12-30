import Std
/- Exact construction, histogram accounting and rotation identities; no floating point eigensolver convergence claim. -/
namespace MathKit.RandomMatrices
open Lean.Grind
variable {K : Type} [Field K]

def symmetric (a : Nat → Nat → K) (i j : Nat) : K :=
  if i ≤ j then a i j else a j i

def skew (a : Nat → Nat → K) (i j : Nat) : K :=
  if i < j then a i j else if j < i then -a j i else 0

omit [Field K] in
theorem symmetric_swap (a : Nat → Nat → K) (i j : Nat) :
    symmetric a i j = symmetric a j i := by
  unfold symmetric
  split <;> split <;> grind

theorem skew_swap (a : Nat → Nat → K) (i j : Nat) :
    skew a i j = -skew a j i := by
  unfold skew
  split <;> split <;> try split <;> try split
  all_goals grind

theorem skew_diagonal (a : Nat → Nat → K) (i : Nat) : skew a i i = 0 := by
  simp [skew]

def gram (scale : K) (cols : List Nat) (a : Nat → Nat → K) (i j : Nat) : K :=
  ((cols.map fun k => a i k * a j k).sum) * scale

theorem gram_swap (scale : K) (cols : List Nat) (a : Nat → Nat → K) (i j : Nat) :
    gram scale cols a i j = gram scale cols a j i := by
  unfold gram
  have h : (cols.map fun k => a i k * a j k) = (cols.map fun k => a j k * a i k) := by
    apply List.map_congr_left
    intro k _
    grind
  rw [h]

theorem gram_diagonal (scale : K) (cols : List Nat) (a : Nat → Nat → K) (i : Nat) :
    gram scale cols a i i = ((cols.map fun k => a i k * a i k).sum) * scale := rfl

def trace2 (a d : K) : K := a+d
def energy2 (a b d : K) : K := a*a+2*b*b+d*d

-- Hermitian [[a,b+ic],[b-ic,d]] and its realification have equal
-- normalised first and second trace moments. No ordering or spectral theorem assumed.
def hermitianEnergy (a b c d : K) : K := a*a+2*(b*b+c*c)+d*d
def blockEnergy (a b c d : K) : K :=
  a*a+b*b+c*c+b*b+d*d+c*c+c*c+a*a+b*b+c*c+b*b+d*d

theorem realification_energy (a b c d : K) :
    blockEnergy a b c d = 2*hermitianEnergy a b c d := by
  simp only [blockEnergy, hermitianEnergy]
  grind

theorem realification_trace (a d : K) : a+d+a+d = 2*trace2 a d := by
  simp only [trace2]
  grind

-- Exact plane rotation, including the rotated off diagonal. Circular
-- normalisation is assumed; this is not an error bound on floating Jacobi.
def plane (c s a b d : K) : K × K × K :=
  (c*c*a-2*c*s*b+s*s*d, (c*c-s*s)*b+c*s*(a-d), s*s*a+2*c*s*b+c*c*d)

theorem rotation_trace (c s a b d : K) (h : c*c+s*s=1) :
    let (x,_,z) := plane c s a b d
    trace2 x z = trace2 a d := by
  simp only [plane,trace2]
  grind

theorem rotation_pair_energy (c s u v : K) (h : c*c+s*s=1) :
    (c*u-s*v)*(c*u-s*v)+(s*u+c*v)*(s*u+c*v)=u*u+v*v := by
  grind

theorem rotation_energy (c s a b d : K) (h : c*c+s*s=1) :
    let (x,y,z) := plane c s a b d
    energy2 x y z = energy2 a b d := by
  simp only [plane, energy2]
  grind

-- Finite entry counts for triangular normal draws.
def triangular : Nat → Nat
  | 0 => 0
  | n+1 => n+1+triangular n

theorem goe_draw_count (n : Nat) : 2*triangular n = n*(n+1) := by
  induction n with
  | zero => rfl
  | succ n ih => rw [triangular]; grind

theorem gue_draw_count (n : Nat) : n+2*triangular (n-1)=n*n := by
  cases n with
  | zero => rfl
  | succ n =>
    have h := goe_draw_count n
    simp at *
    grind

-- Summing the diagonal and off-diagonal variances/moments, given the
-- Gaussian input second/fourth moments. Field denominators are nonzero.
theorem goe_expected_moment (n : K) (hn : n ≠ 0) :
    (2*n+(n*n-n))/(n*n) = 1+1/n := by
  grind

theorem gue_expected_moment (n : K) (hn : n ≠ 0) :
    (n+(n*n-n))/(n*n) = 1 := by
  grind

theorem wishart_expected_moment (n m : K) (hn : n ≠ 0) (_hm : m ≠ 0) :
    (n*(1+2/m)+(n*n-n)/m)/n=1+(n+1)/m := by
  grind

theorem tangent_normalisation (c s t : K) (h : c*c*(1+t*t)=1) (hs : s=t*c) :
    c*c+s*s=1 := by
  grind

-- Exact histogram accounting; ordered integer representatives of bins.
-- Inspect successive thresholds; index 0 below first edge, indices
-- 1..len-1 interior bins, index len above final edge.
def bucket (x : Int) : List Int → Nat
  | [] => 0
  | [e] => if x ≤ e then 0 else 1
  | e::f::es => if x < e then 0 else 1+bucket x (f::es)

theorem bucket_bounded (x : Int) (es : List Int) : bucket x es ≤ es.length := by
  induction es with
  | nil => simp [bucket]
  | cons e rest ih =>
    cases rest with
    | nil => simp [bucket]; split <;> omega
    | cons f fs =>
      simp only [List.length_cons] at ih
      simp only [bucket, List.length_cons]
      split <;> omega

def addBucket : List Nat → Nat → List Nat
  | [],_ => []
  | c::cs,0 => (c+1)::cs
  | c::cs,n+1 => c::addBucket cs n

theorem add_length (cs : List Nat) (n : Nat) : (addBucket cs n).length=cs.length := by
  induction cs generalizing n with
  | nil => rfl
  | cons c cs ih => cases n <;> simp [addBucket, ih]

theorem add_count (cs : List Nat) (n : Nat) (h : n<cs.length) :
    (addBucket cs n).sum=cs.sum+1 := by
  induction cs generalizing n with
  | nil => simp at h
  | cons c cs ih =>
    cases n with
    | zero => simp [addBucket]; omega
    | succ n => simp at h; simp [addBucket,ih n h]; omega

def tally (es : List Int) : List Int → List Nat
  | [] => List.replicate (es.length+1) 0
  | x::xs => addBucket (tally es xs) (bucket x es)

theorem tally_length (es : List Int) (xs : List Int) : (tally es xs).length=es.length+1 := by
  induction xs with
  | nil => simp [tally]
  | cons x xs ih => simp [tally,add_length,ih]

theorem tally_count (es : List Int) (xs : List Int) : (tally es xs).sum=xs.length := by
  induction xs with
  | nil => simp [tally]
  | cons x xs ih =>
    have b := bucket_bounded x es
    have l := tally_length es xs
    have h : bucket x es < (tally es xs).length := by omega
    simp [tally,add_count _ _ h,ih]

theorem boundary_example : tally [-1,0,1] [-2,-1,0,1,2]=[1,1,2,1] := by decide

end MathKit.RandomMatrices
