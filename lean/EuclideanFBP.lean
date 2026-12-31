import Std

namespace EuclideanFBP

/-- Exact scalar components; parent radix2 proof supplies transform algebra. -/
structure Cpx where
  re : Rat
  im : Rat
  deriving DecidableEq, Repr

def add (a b : Cpx) : Cpx := ⟨a.re+b.re,a.im+b.im⟩
def scale (w : Rat) (a : Cpx) : Cpx := ⟨w*a.re,w*a.im⟩
def mul (a b : Cpx) : Cpx := ⟨a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re⟩
def zero : Cpx := ⟨0,0⟩

theorem scale_add (w : Rat) (a b : Cpx) :
    scale w (add a b)=add (scale w a) (scale w b) := by
  cases a;cases b;simp [scale,add];constructor <;> grind

theorem scale_compose (a b : Rat) (v : Cpx) :
    scale a (scale b v)=scale (a*b) v := by
  cases v;simp [scale];constructor <;> grind

theorem scale_zero (v : Cpx) : scale 0 v=zero := by
  cases v;simp [scale,zero]

/-- Exact finite supplied twiddle rows and spectral multiplier. -/
def weightedBin : List (Cpx × Cpx) → Cpx
  | [] => zero
  | (v,u)::t => add (mul v u) (weightedBin t)

def normalizedBin (invLength : Rat) (row : List (Cpx × Cpx)) : Cpx :=
  scale invLength (weightedBin row)

def filterBins : List (Rat × Cpx) → List Cpx
  | [] => []
  | (w,v)::t => scale w v :: filterBins t

theorem filterBins_length (xs : List (Rat × Cpx)) :
    (filterBins xs).length=xs.length := by
  induction xs with
  | nil => rfl
  | cons r t ih => rcases r with ⟨w,v⟩;simp [filterBins,ih]

theorem filter_dc (v : Cpx) (xs : List (Rat × Cpx)) :
    filterBins ((0,v)::xs) = zero :: filterBins xs := by simp [filterBins,scale_zero]

/-- Common weights on two aligned spectral lists. -/
def filterPair : List (Rat × Cpx × Cpx) → List Cpx
  | [] => []
  | (w,a,b)::t => scale w (add a b) :: filterPair t

theorem filterPair_linearity (xs : List (Rat × Cpx × Cpx)) :
    filterPair xs =
      List.zipWith add (filterBins (xs.map fun (w,a,_) => (w,a)))
        (filterBins (xs.map fun (w,_,b) => (w,b))) := by
  induction xs with
  | nil => rfl
  | cons r t ih =>
    rcases r with ⟨w,a,b⟩
    simp [filterPair,filterBins,ih,scale_add]

theorem normalized_filter_commute (w invLength : Rat) (v : Cpx) :
    scale w (scale invLength v)=scale invLength (scale w v) := by
  rw [scale_compose,scale_compose]
  congr 1
  grind

/-- Signed frequency magnitude bin. Nyquist counted once. -/
def signedBin (n k : Nat) : Nat := min k (n-k)
def ramp (n k : Nat) (deltaInv : Rat) : Rat := (signedBin n k : Rat)*deltaInv

theorem signedBin_dc (n : Nat) : signedBin n 0=0 := by simp [signedBin]

theorem signedBin_symm (n k : Nat) (h : k≤n) :
    signedBin n (n-k)=signedBin n k := by
  simp only [signedBin]
  have hh : n-(n-k)=k := by omega
  rw [hh,Nat.min_comm]

theorem signedBin_half (m : Nat) : signedBin (2*m) m=m := by
  simp only [signedBin]
  have h : 2*m-m=m := by omega
  simp [h]

theorem ramp_dc (n : Nat) (deltaInv : Rat) : ramp n 0 deltaInv=0 := by
  simp [ramp,signedBin_dc]

theorem ramp_symm (n k : Nat) (d : Rat) (h : k≤n) :
    ramp n (n-k) d=ramp n k d := by simp [ramp,signedBin_symm n k h]

theorem ramp_nonnegative (n k : Nat) (d : Rat) (h : 0≤d) :
    0≤ramp n k d := Rat.mul_nonneg Rat.natCast_nonneg h

/-- Actual finite linear interpolation algebra. The caller guards 0<=f<=1. -/
def interp (a b f : Rat) : Rat := (1-f)*a+f*b

theorem interp_left (a b : Rat) : interp a b 0=a := by simp [interp];grind

theorem interp_right (a b : Rat) : interp a b 1=b := by simp [interp];grind

theorem interp_const (a f : Rat) : interp a a f=a := by simp [interp];grind

theorem interp_linearity (a b c d f : Rat) :
    interp (a+c) (b+d) f=interp a b f+interp c d f := by
  simp [interp];grind

theorem interp_bounds (a b f : Rat) (hf0 : 0≤f) (hf1 : f≤1) (hab : a≤b) :
    a≤interp a b f ∧ interp a b f≤b := by
  have hp : 0≤1-f := by grind
  have h1 := Rat.mul_le_mul_of_nonneg_left hab hf0
  have h2 := Rat.mul_le_mul_of_nonneg_left hab hp
  unfold interp
  constructor <;> grind

def sum : List Rat → Rat
  | [] => 0
  | a::t => a+sum t

def backproject (angleStep : Rat) (samples : List Rat) : Rat :=
  angleStep*sum samples

theorem sum_zip_add (xs ys : List Rat) (h : xs.length=ys.length) :
    sum (List.zipWith (·+·) xs ys)=sum xs+sum ys := by
  induction xs generalizing ys with
  | nil => cases ys <;> simp_all [sum] <;> grind
  | cons a t ih =>
    cases ys with
    | nil => simp at h
    | cons b u =>
      simp at h
      simp [sum,ih u h]
      grind

theorem backproject_linearity (step : Rat) (xs ys : List Rat) (h : xs.length=ys.length) :
    backproject step (List.zipWith (·+·) xs ys)=backproject step xs+backproject step ys := by
  simp [backproject,sum_zip_add xs ys h];grind

theorem sum_replicate (n : Nat) (v : Rat) :
    sum (List.replicate n v)=(n : Rat)*v := by
  induction n with
  | zero => simp [sum]
  | succ n ih => simp [List.replicate_succ,sum,ih];grind

theorem angular_normalization (n : Nat) (span step v : Rat)
    (h : step*(n : Rat)=span) :
    backproject step (List.replicate n v)=span*v := by
  simp [backproject,sum_replicate]
  grind

/-- Exact chord squared under d=|t-center dot n|. Runtime then takes sqrt. -/
def chordSq (r d : Rat) : Rat := 4*(r-d)*(r+d)

theorem chordSq_identity (r d : Rat) : chordSq r d=4*(r*r-d*d) := by
  unfold chordSq;grind

theorem chordSq_nonnegative (r d : Rat) (hd : 0≤d) (h : d≤r) :
    0≤chordSq r d := by
  have h1 : 0≤r-d := by grind
  have h2 : 0≤r+d := by grind
  have h3 : 0≤(4:Rat)*(r-d) := Rat.mul_nonneg (by decide +kernel) h1
  exact Rat.mul_nonneg h3 h2

theorem chordSq_boundary (r : Rat) : chordSq r r=0 := by simp [chordSq];grind

theorem chordSq_reversal (r d : Rat) : chordSq r (-d)=chordSq r d := by
  rw [chordSq_identity,chordSq_identity]
  grind

example : signedBin 16 15=1 := by decide +kernel
example : interp 2 6 (1/4)=3 := by decide +kernel
example : backproject (1/4) [2,2,2,2]=2 := by decide +kernel
example : chordSq 5 3=64 := by decide +kernel
end EuclideanFBP
