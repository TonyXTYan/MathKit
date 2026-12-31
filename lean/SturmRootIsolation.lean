import Std

namespace SturmRootIsolation

/-- Ascending coefficients, exact Horner evaluator. -/
def eval (x : Int) : List Int → Int
  | [] => 0
  | a :: t => a + x * eval x t

/-- Exact homogeneous numerator reference for rational x=n/d, degree length-1. -/
def homogeneous (n d : Int) : List Int → Int
  | [] => 0
  | [a] => a
  | a :: b :: t => a * d ^ (b::t).length + n * homogeneous n d (b::t)

theorem homogeneous_integer (n : Int) (p : List Int) :
    homogeneous n 1 p = eval n p := by
  induction p with
  | nil => rfl
  | cons a t ih =>
    cases t with
    | nil => simp [homogeneous,eval]
    | cons b t => simp [homogeneous,eval,ih,Int.one_pow]

def scale (a : Int) (p : List Int) : List Int := p.map (a * ·)

def shift : Nat → List Int → List Int
  | 0, p => p
  | n+1, p => 0 :: shift n p

def sub : List Int → List Int → List Int
  | [], q => scale (-1) q
  | p, [] => p
  | p :: ps, q :: qs => (p-q) :: sub ps qs

theorem eval_scale (x a : Int) (p : List Int) :
    eval x (scale a p) = a * eval x p := by
  induction p with
  | nil => simp [eval, scale]
  | cons h t ih =>
    simp [eval, scale] at *
    rw [ih]
    grind

theorem eval_shift (x : Int) (n : Nat) (p : List Int) :
    eval x (shift n p) = x ^ n * eval x p := by
  induction n with
  | zero => simp [shift]
  | succ n ih =>
    simp [shift, eval, ih, Int.pow_succ]
    grind

theorem eval_sub (x : Int) (p q : List Int) :
    eval x (sub p q) = eval x p - eval x q := by
  induction p generalizing q with
  | nil => simp [sub, eval, eval_scale]
  | cons h t ih =>
    cases q with
    | nil => simp [sub, eval]
    | cons a b =>
      simp [sub, eval, ih]
      grind

/-- Raw signed pseudo-elimination step before primitive positive scaling. -/
def pseudoStep (lead target : Int) (k : Nat) (p q : List Int) : List Int :=
  sub (scale ((Int.natAbs lead : Int)) p) (scale (Int.sign lead * target) (shift k q))

theorem pseudoStep_eval (x lead target : Int) (k : Nat) (p q : List Int) :
    eval x (pseudoStep lead target k p q) =
      (Int.natAbs lead : Int) * eval x p - (Int.sign lead * target) * (x ^ k * eval x q) := by
  simp [pseudoStep, eval_sub, eval_scale, eval_shift]

theorem pseudoStep_at_divisor_root (x lead target : Int) (k : Nat)
    (p q : List Int) (h : eval x q = 0) :
    eval x (pseudoStep lead target k p q) = (Int.natAbs lead : Int) * eval x p := by
  simp [pseudoStep_eval, h]

theorem positive_scale_sign (a v : Int) (h : 0 < a) :
    (0 < a*v ↔ 0 < v) ∧ (a*v < 0 ↔ v < 0) ∧ (a*v = 0 ↔ v = 0) := by
  constructor
  · constructor
    · intro hv
      by_cases hn : 0 < v
      · exact hn
      · have hm := Int.mul_nonpos_of_nonneg_of_nonpos (Int.le_of_lt h) (Int.le_of_not_gt hn)
        omega
    · exact Int.mul_pos h
  constructor
  · constructor
    · intro hv
      by_cases hn : v < 0
      · exact hn
      · have hm := Int.mul_nonneg (Int.le_of_lt h) (Int.le_of_not_gt hn)
        omega
    · intro hv
      have hm := Int.mul_lt_mul_of_pos_left hv h
      simpa using hm
  · have : a ≠ 0 := by omega
    simp [Int.mul_eq_zero, this]

/-- Actual adjacent nonzero-sign variation loop. -/
def variations : List Int → Nat
  | [] => 0
  | [_] => 0
  | a :: b :: t => (if a=b then 0 else 1) + variations (b :: t)

theorem variations_bound (s : List Int) : variations s ≤ s.length - 1 := by
  induction s with
  | nil => simp [variations]
  | cons a tail ih =>
    cases tail with
    | nil => simp [variations]
    | cons b t =>
      simp only [variations,List.length_cons] at *
      split <;> omega

/-- Find first nonzero derivative evaluation in increasing derivative order. -/
def firstNonzero : List Int → Option (Nat × Int)
  | [] => none
  | a :: t => if a=0 then (firstNonzero t).map (fun (k,v) => (k+1,v)) else some (0,a)

def oneSidedSign (left : Bool) (values : List Int) : Option Int :=
  (firstNonzero values).map fun (k,v) =>
    if left && k % 2 == 1 then -Int.sign v else Int.sign v

theorem firstNonzero_head (a : Int) (t : List Int) (h : a ≠ 0) :
    firstNonzero (a::t) = some (0,a) := by simp [firstNonzero,h]

theorem firstNonzero_zero_step (t : List Int) (k : Nat) (v : Int)
    (h : firstNonzero t = some (k,v)) :
    firstNonzero (0::t) = some (k+1,v) := by simp [firstNonzero,h]

theorem firstNonzero_value_nonzero (s : List Int) (k : Nat) (v : Int)
    (h : firstNonzero s = some (k,v)) : v ≠ 0 := by
  induction s generalizing k with
  | nil => simp [firstNonzero] at h
  | cons a t ih =>
    simp only [firstNonzero] at h
    split at h
    · cases he : firstNonzero t with
      | none => simp [he] at h
      | some z =>
        rcases z with ⟨j,w⟩
        simp [he] at h
        obtain ⟨_,rfl⟩ := h
        exact ih j he
    · simp at h
      obtain ⟨_,rfl⟩ := h
      assumption

def openCount (leftPlus rightMinus : Nat) : Int := (leftPlus : Int) - rightMinus

def splitOkay (parent left right : Int) (midRoot : Bool) : Bool :=
  parent == left + right + (if midRoot then 1 else 0)

theorem splitOkay_sound (parent left right : Int) (midRoot : Bool)
    (h : splitOkay parent left right midRoot = true) :
    parent = left + right + (if midRoot then 1 else 0) := by
  simpa [splitOkay] using h

/-- Conditional midpoint variation jump: the classical Sturm theorem supplies
    the jump hypothesis, not this algebraic checker. -/
theorem split_variations (aPlus mMinus mPlus bMinus : Nat) (midRoot : Bool)
    (h : (mMinus : Int) - mPlus = if midRoot then 1 else 0) :
    openCount aPlus bMinus = openCount aPlus mMinus + openCount mPlus bMinus +
      (if midRoot then 1 else 0) := by
  simp [openCount]
  omega

theorem closed_count (openN : Nat) (leftRoot rightRoot : Bool) :
    openN ≤ openN + (if leftRoot then 1 else 0) + (if rightRoot then 1 else 0) := by omega

/-- Explicit bounded dyadic split in common denominator coordinates. -/
def bisect (a b d : Int) : (Int × Int × Int) × (Int × Int × Int) :=
  ((2*a,a+b,2*d),(a+b,2*b,2*d))

theorem bisect_strict (a b d : Int) (h : a<b) (hd : 0<d) :
    (bisect a b d).1.1 < (bisect a b d).1.2.1 ∧
    (bisect a b d).2.1 < (bisect a b d).2.2.1 ∧
    0 < (bisect a b d).1.2.2 := by
  simp [bisect]
  omega

theorem bisect_width (a b d : Int) :
    (bisect a b d).1.2.1 - (bisect a b d).1.1 = b-a ∧
    (bisect a b d).2.2.1 - (bisect a b d).2.1 = b-a := by
  simp [bisect]
  omega

/-- Nonempty-node budget for count-conserving subdivision. -/
theorem level_budget (count nodes depth : Nat) (hc : count ≤ 4)
    (h : nodes ≤ count*(depth+1)) : nodes ≤ 4*(depth+1) := by
  exact Nat.le_trans h (Nat.mul_le_mul_right _ hc)

example : homogeneous 1 2 [-1,0,4] = 0 := by decide +kernel
example : eval 2 [-1,0,1] = 3 := by decide +kernel
example : variations [1,-1,1,1,-1] = 3 := by decide +kernel
example : oneSidedSign true [0,3,0] = some (-1) := by decide +kernel
example : oneSidedSign false [0,0,-3] = some (-1) := by decide +kernel
example : splitOkay 3 1 1 true = true := by decide +kernel

end SturmRootIsolation
