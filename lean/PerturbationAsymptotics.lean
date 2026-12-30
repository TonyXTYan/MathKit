import Std
namespace MathKit.PerturbationAsymptotics
open Lean.Grind

/- Exact coefficient generation (256 times binomial(1/2,j)).
   Runtime validates divisibility before integer division. -/
def rootDen : Int := 256*8^5
def scaledCoef : Nat → Int
  | 0 => 256
  | n+1 => (scaledCoef n * (3-2*(Int.ofNat (n+1)))) / (2*(Int.ofNat (n+1)))
def rootTerm (i : Nat) (j : Nat) : Int := scaledCoef j*(Int.ofNat i)^j*8^(5-j)
def rootSum (i : Nat) : Nat → Int
  | 0 => rootTerm i 0
  | n+1 => rootSum i n+rootTerm i (n+1)
def rootRad (i : Nat) : Int := (8+Int.ofNat i)*(rootDen*rootDen/8)
def rootLo (i n : Nat) : Int := min (rootSum i n) (rootSum i n+rootTerm i (n+1))
def rootHi (i n : Nat) : Int := max (rootSum i n) (rootSum i n+rootTerm i (n+1))
def rootCheck (i n : Nat) : Bool :=
  decide (0<rootLo i n ∧ rootLo i n*rootLo i n≤rootRad i ∧ rootRad i≤rootHi i n*rootHi i n)
def coefCheck (n : Nat) : Bool :=
  decide (2*(Int.ofNat (n+1))*scaledCoef (n+1) = scaledCoef n*(3-2*(Int.ofNat (n+1))))
theorem scaled_coefficient_values : (List.range 6).map scaledCoef=[256,128,-32,16,-10,7] := by decide
theorem exact_coefficient_recurrence : (List.range 5).all coefCheck=true := by decide
theorem bounded_root_enclosures : (List.range 9).all (fun i => (List.range 5).all (rootCheck i))=true := by decide
theorem root_sum_step (i n : Nat) : rootSum i (n+1)=rootSum i n+rootTerm i (n+1) := rfl
theorem root_residual_factor (s r : Int) : s*s-r*r=(s-r)*(s+r) := by grind
theorem mul_square_diff (a b : Int) : b*b-a*a=(b-a)*(b+a) := by grind
theorem nonnegative_square_order (a b : Int) (ha : 0≤a) (hb : 0≤b) :
    a*a≤b*b ↔ a≤b := by
  constructor
  · intro h
    by_cases hc : a≤b
    · exact hc
    · have h1 : 0<a+b := by omega
      have h2 : 0<a-b := by omega
      have hp:=Int.mul_pos h2 h1
      have he:=mul_square_diff b a
      omega
  · intro h
    have hp:=Int.mul_nonneg (show 0≤b-a by omega) (show 0≤b+a by omega)
    have he:=mul_square_diff a b
    omega
/-- Any nonnegative candidate after clearing positive denominators lies in
    the interval if its squared value lies between the endpoint squares. -/
theorem root_interval_certificate (lo hi r : Int)
    (hl : 0≤lo) (hh : 0≤hi) (hr : 0≤r)
    (h1 : lo*lo≤r*r) (h2 : r*r≤hi*hi) : lo≤r ∧ r≤hi :=
  ⟨(nonnegative_square_order lo r hl hr).mp h1,(nonnegative_square_order r hi hr hh).mp h2⟩
/-- Exact characteristic polynomial of the symmetric two-level matrix. -/
theorem two_level_determinant (g e l : Int) : (g-l)*(-g-l)-e*e=l*l-g*g-e*e := by grind

/- Exact scaled Laplace factorial recurrence. State after n terms stores
   denominator x^n, numerator of sum, factorial n!, sign (-1)^n. -/
structure LaplaceState where
  den : Int
  numerator : Int
  factorial : Int
  sign : Int
  deriving DecidableEq,Repr
def initial : LaplaceState := ⟨1,0,1,1⟩
def nextStep (x : Int) (n : Nat) (a : LaplaceState) : LaplaceState :=
  ⟨x*a.den,x*(a.numerator+a.sign*a.factorial),a.factorial*(Int.ofNat (n+1)),-a.sign⟩
def series (x : Int) : Nat→LaplaceState
  | 0 => initial
  | n+1 => nextStep x n (series x n)
def factorial : Nat→Int
  | 0 => 1
  | n+1 => factorial n*(Int.ofNat (n+1))
def sign : Nat→Int
  | 0 => 1
  | n+1 => -sign n
def numerator (x : Int) : Nat→Int
  | 0 => 0
  | n+1 => x*(numerator x n+sign n*factorial n)
theorem series_denominator (x : Int) (n : Nat) : (series x n).den=x^n := by
  induction n with
  | zero => simp [series,initial]
  | succ n ih => simp [series,nextStep,ih,Int.pow_succ];grind
theorem series_factorial (x : Int) (n : Nat) : (series x n).factorial=factorial n := by
  induction n with
  | zero => rfl
  | succ n ih => simp [series,nextStep,ih,factorial]
theorem series_sign (x : Int) (n : Nat) : (series x n).sign=sign n := by
  induction n with
  | zero => rfl
  | succ n ih => simp [series,nextStep,ih,sign]
theorem series_numerator (x : Int) (n : Nat) : (series x n).numerator=numerator x n := by
  induction n with
  | zero => rfl
  | succ n ih => simp [series,nextStep,ih,series_sign,series_factorial,numerator]
theorem next_numerator_identity (x : Int) (n : Nat) :
    (series x (n+1)).numerator=x*((series x n).numerator+(series x n).sign*(series x n).factorial) := rfl
theorem factorial_positive (n : Nat) : 0<factorial n := by
  induction n with
  | zero => decide
  | succ n ih =>
    unfold factorial
    exact Int.mul_pos ih (by change 0 < (n : Int)+1; omega)
theorem term_ratio_identity (x : Int) (n : Nat) :
    factorial (n+1)*x^n = factorial n*(Int.ofNat (n+1))*x^n := rfl
theorem eventual_term_growth (x : Int) (n : Nat) (_hx : 0<x) (hn : x<Int.ofNat (n+1)) :
    x*factorial n<factorial (n+1) := by
  have hp:=Int.mul_pos (factorial_positive n) (show 0<Int.ofNat (n+1)-x by omega)
  change x*factorial n<factorial n*(Int.ofNat (n+1))
  have he : factorial n*(Int.ofNat (n+1)-x)=factorial n*(Int.ofNat (n+1))-x*factorial n := by grind
  omega

/- Pointwise finite geometric identity underlying the integral remainder.
   Multiplying by 1+t gives an exact polynomial identity; for t≥0 the
   remainder has sign (-1)^n and magnitude bounded by t^n. The integration
   of this inequality over the positive exponential weight is documented
   mathematically, not a theorem of Lean's integer-only model. -/
def geom (t : Int) : Nat→Int
  | 0 => 0
  | n+1 => geom t n+(-t)^n
theorem geometric_identity (t : Int) (n : Nat) : (1+t)*geom t n+(-t)^n=1 := by
  induction n with
  | zero => simp [geom]
  | succ n ih => rw [geom,Int.pow_succ];grind
theorem power_nonnegative (t : Int) (n : Nat) (h : 0≤t) : 0≤t^n := by
  induction n with
  | zero => simp
  | succ n ih => rw [Int.pow_succ];exact Int.mul_nonneg ih h
theorem remainder_magnitude_bound (t : Int) (n : Nat) (h : 0≤t) :
    0≤t^n ∧ t^n≤(1+t)*t^n := by
  have hp:=power_nonnegative t n h
  have hm:=Int.mul_nonneg h hp
  constructor
  · exact hp
  · grind
theorem alternating_power (t : Int) (n : Nat) : (-t)^n=sign n*t^n := by
  induction n with
  | zero => simp [sign]
  | succ n ih => rw [Int.pow_succ,Int.pow_succ,ih,sign];grind
theorem signed_remainder_identity (t : Int) (n : Nat) :
    1-(1+t)*geom t n=sign n*t^n := by rw [←alternating_power];have h:=geometric_identity t n;omega
/- Exact cleared-denominator version for rational t=a/b, b>0. -/
def scaledGeom (a b : Int) : Nat→Int
  | 0 => 0
  | n+1 => b*(scaledGeom a b n+(-a)^n)
theorem rational_geometric_identity (a b : Int) (n : Nat) :
    (b+a)*scaledGeom a b n+b*(-a)^n=b^(n+1) := by
  induction n with
  | zero => simp [scaledGeom,Int.pow_succ]
  | succ n ih =>
    rw [scaledGeom,Int.pow_succ,show n+1+1=(n+1)+1 by rfl,Int.pow_succ b (n+1)]
    have he := congrArg (fun x : Int => b*x) ih
    grind
theorem rational_remainder_bound (a b : Int) (n : Nat) (ha : 0≤a) (hb : 0<b) :
    0≤b*a^n ∧ b*a^n≤(b+a)*a^n := by
  have hp:=power_nonnegative a n ha
  have h1:=Int.mul_nonneg (show 0≤b by omega) hp
  have h2:=Int.mul_nonneg ha hp
  exact ⟨h1,by grind⟩
end MathKit.PerturbationAsymptotics
