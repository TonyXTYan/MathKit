import Std

namespace ExactHodgeStar

set_option maxRecDepth 100000
set_option maxHeartbeats 0

def popMask (d m : Nat) : Nat :=
  ((List.range d).filter (fun i => m.testBit i)).length

def full (d : Nat) : Nat := 2^d-1
def complement (d m : Nat) : Nat := (full d) ^^^ m
def parity (v : Nat) : Int := if v%2=0 then 1 else -1

def metricSign (d neg m : Nat) : Int :=
  parity (popMask d (neg &&& m))

def inversions (d a b : Nat) : Nat :=
  ((List.range d).map fun i =>
    if a.testBit i then ((List.range i).filter fun j => b.testBit j).length else 0).sum

def starSign (d neg m : Nat) (orientation : Bool) : Int :=
  (if orientation then 1 else -1) * metricSign d neg m *
    parity (inversions d m (complement d m))

def squareSign (d neg m : Nat) : Int :=
  let k := popMask d m
  parity (k*(d-k)+popMask d neg)

def valid (d neg m : Nat) : Bool :=
  decide (1≤d ∧ d≤4 ∧ neg<2^d ∧ m<2^d)

def squareCheck (d neg m : Nat) (orientation : Bool) : Bool :=
  if valid d neg m then
    let c := complement d m
    decide (complement d c=m ∧ popMask d c=d-popMask d m ∧
      starSign d neg m orientation * starSign d neg c orientation = squareSign d neg m)
  else true

/-- Exhaustive bounded basis complement, grade and signature-square checker. -/
def allSquares : Bool :=
  (List.range 5).all fun d =>
    (List.range 16).all fun neg =>
      (List.range 16).all fun m =>
        squareCheck d neg m true && squareCheck d neg m false

theorem allSquares_certified : allSquares=true := by decide +kernel

theorem bounded_square_sound (d neg m : Nat) (orientation : Bool)
    (hd : d<5) (hn : neg<16) (hm : m<16) (hv : valid d neg m=true) :
    complement d (complement d m)=m ∧
    popMask d (complement d m)=d-popMask d m ∧
    starSign d neg m orientation * starSign d neg (complement d m) orientation = squareSign d neg m := by
  have h := allSquares_certified
  unfold allSquares at h
  have h1 := List.all_eq_true.mp h d (List.mem_range.mpr hd)
  have h2 := List.all_eq_true.mp h1 neg (List.mem_range.mpr hn)
  have h3 := List.all_eq_true.mp h2 m (List.mem_range.mpr hm)
  have h4 : squareCheck d neg m orientation=true := by
    cases orientation <;> simp_all
  simpa [squareCheck,hv] using h4

/-- Exact coefficient permutation by complement and its signed metric factor. -/
def hodgeCoeffs (d neg : Nat) (orientation : Bool) (xs : List Int) : List Int :=
  (List.range (2^d)).map fun out =>
    let m := complement d out
    xs[m]! * starSign d neg m orientation

theorem hodgeCoeffs_length (d neg : Nat) (orientation : Bool) (xs : List Int) :
    (hodgeCoeffs d neg orientation xs).length=2^d := by simp [hodgeCoeffs]

theorem hodgeCoeffs_at (d neg i : Nat) (orientation : Bool) (xs : List Int)
    (hi : i<2^d) :
    (hodgeCoeffs d neg orientation xs)[i]'(by simpa [hodgeCoeffs] using hi) =
      xs[complement d i]! * starSign d neg (complement d i) orientation := by
  simp [hodgeCoeffs]

/-- Wedge top coefficient for two ordered basis blades. -/
def wedgeTop (d a b : Nat) : Int :=
  if (a &&& b)=0 && (a ||| b)=full d then parity (inversions d a b) else 0

def pairCheck (d neg a b : Nat) (orientation : Bool) : Bool :=
  if valid d neg a && valid d neg b && popMask d a==popMask d b then
    decide (wedgeTop d a (complement d b) * starSign d neg b orientation =
      if a=b then (if orientation then 1 else -1)*metricSign d neg a else 0)
  else true

def allPairs : Bool :=
  (List.range 5).all fun d =>
    (List.range 16).all fun neg =>
      (List.range 16).all fun a =>
        (List.range 16).all fun b =>
          pairCheck d neg a b true && pairCheck d neg a b false

theorem allPairs_certified : allPairs=true := by decide +kernel

theorem bounded_pair_sound (d neg a b : Nat) (orientation : Bool)
    (hd : d<5) (hn : neg<16) (ha : a<16) (hb : b<16)
    (hva : valid d neg a=true) (hvb : valid d neg b=true)
    (hk : popMask d a=popMask d b) :
    wedgeTop d a (complement d b) * starSign d neg b orientation =
      if a=b then (if orientation then 1 else -1)*metricSign d neg a else 0 := by
  have h := allPairs_certified
  unfold allPairs at h
  have h1 := List.all_eq_true.mp h d (List.mem_range.mpr hd)
  have h2 := List.all_eq_true.mp h1 neg (List.mem_range.mpr hn)
  have h3 := List.all_eq_true.mp h2 a (List.mem_range.mpr ha)
  have h4 := List.all_eq_true.mp h3 b (List.mem_range.mpr hb)
  have hh : pairCheck d neg a b orientation=true := by
    cases orientation <;> simp_all
  simpa [pairCheck,hva,hvb,hk] using hh

/-- Exact 4D grade-two coefficient coordinates ordered by masks 3,5,6,9,10,12.
    The bounded signed-complement checker above verifies the general blade map. -/
structure TwoForm where
  a : Int
  b : Int
  c : Int
  d : Int
  e : Int
  f : Int
  deriving DecidableEq, Repr

def star4 (o : Int) (p : TwoForm) : TwoForm :=
  ⟨o*p.f,-o*p.e,o*p.d,o*p.c,-o*p.b,o*p.a⟩

def plus (p q : TwoForm) : TwoForm :=
  ⟨p.a+q.a,p.b+q.b,p.c+q.c,p.d+q.d,p.e+q.e,p.f+q.f⟩
def minus (p q : TwoForm) : TwoForm :=
  ⟨p.a-q.a,p.b-q.b,p.c-q.c,p.d-q.d,p.e-q.e,p.f-q.f⟩
def scale (k : Int) (p : TwoForm) : TwoForm :=
  ⟨k*p.a,k*p.b,k*p.c,k*p.d,k*p.e,k*p.f⟩
def inner (p q : TwoForm) : Int :=
  p.a*q.a+p.b*q.b+p.c*q.c+p.d*q.d+p.e*q.e+p.f*q.f

def selfNumerator (o : Int) (p : TwoForm) : TwoForm := plus p (star4 o p)
def antiNumerator (o : Int) (p : TwoForm) : TwoForm := minus p (star4 o p)

theorem star4_square (o : Int) (p : TwoForm) (ho : o*o=1) :
    star4 o (star4 o p)=p := by
  cases p
  simp [star4]
  constructor <;> grind

theorem star4_linear_add (o : Int) (p q : TwoForm) :
    star4 o (plus p q)=plus (star4 o p) (star4 o q) := by
  cases p;cases q
  simp [star4,plus]
  constructor <;> grind

theorem star4_linear_sub (o : Int) (p q : TwoForm) :
    star4 o (minus p q)=minus (star4 o p) (star4 o q) := by
  cases p;cases q
  simp [star4,minus]
  constructor <;> grind

theorem star4_isometry (o : Int) (p q : TwoForm) (ho : o*o=1) :
    inner (star4 o p) (star4 o q)=inner p q := by
  cases p;cases q
  simp [star4,inner]
  grind

theorem self_eigen (o : Int) (p : TwoForm) (ho : o*o=1) :
    star4 o (selfNumerator o p)=selfNumerator o p := by
  cases p
  simp [selfNumerator,star4,plus]
  constructor <;> grind

theorem anti_eigen (o : Int) (p : TwoForm) (ho : o*o=1) :
    star4 o (antiNumerator o p)=scale (-1) (antiNumerator o p) := by
  cases p
  simp [antiNumerator,star4,minus,scale]
  constructor <;> grind

theorem reconstruct (o : Int) (p : TwoForm) :
    plus (selfNumerator o p) (antiNumerator o p)=scale 2 p := by
  cases p
  simp [selfNumerator,antiNumerator,star4,plus,minus,scale]
  constructor <;> grind

theorem projections_orthogonal (o : Int) (p : TwoForm) (ho : o*o=1) :
    inner (selfNumerator o p) (antiNumerator o p)=0 := by
  cases p
  simp [selfNumerator,antiNumerator,star4,plus,minus,inner]
  grind

theorem projection_norm (o : Int) (p : TwoForm) (ho : o*o=1) :
    inner (selfNumerator o p) (selfNumerator o p)+
      inner (antiNumerator o p) (antiNumerator o p)=4*inner p p := by
  cases p
  simp [selfNumerator,antiNumerator,star4,plus,minus,inner]
  grind

/-- If a real linear operator squares to -1, a real ±1 eigenvector must vanish.
    Scalar component identity; apply to each coefficient. -/
theorem no_rational_pm_one_eigen (v : Rat) (h : -v=v) : v=0 := by grind

example : hodgeCoeffs 4 0 true [0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0]
    = [0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0] := by decide +kernel
example : squareSign 4 1 3 = -1 := by decide +kernel
end ExactHodgeStar
