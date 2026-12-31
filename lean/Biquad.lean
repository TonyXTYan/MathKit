import Std
/- Exact algebra for the actual zero-state recurrence. No floating-point proof. -/
namespace MathKit.Biquad
open Lean.Grind
variable {K : Type} [Field K]
abbrev State (K : Type) := K × K
def advance (a b : K) (s : State K) : State K := (-a*s.1-b*s.2,s.1)
def add (s t : State K) : State K := (s.1+t.1,s.2+t.2)
def scale (x : K) (s : State K) : State K := (x*s.1,x*s.2)
def inject (x : K) : State K := (x,0)
def zero : State K := (0,0)
def step (a b g : K) (s : State K) := add (advance a b s) (inject g)
theorem step_formula (a b g : K) (s : State K) :
    step a b g s = (g-a*s.1-b*s.2,s.1) := by
  simp [step,add,advance,inject]; constructor <;> grind
theorem advance_add (a b : K) (s t : State K) :
    advance a b (add s t) = add (advance a b s) (advance a b t) := by
  simp [advance,add]; grind
theorem advance_scale (a b x : K) (s : State K) :
    advance a b (scale x s) = scale x (advance a b s) := by
  simp [advance,scale]; grind
theorem advance_zero (a b : K) : advance a b (zero : State K) = zero := by
  simp [advance,zero]; grind
theorem scale_inject (x : K) : scale x (inject 1) = inject x := by
  simp [scale,inject]; grind
def run (a b : K) : List K → State K
  | [] => zero
  | x::xs => step a b x (run a b xs)
/-- Reverse chronological list: head is newest forcing sample. -/
def powers (a b : K) : Nat → State K
  | 0 => inject 1
  | n+1 => advance a b (powers a b n)
def sumStates : List (State K) → State K
  | [] => zero
  | x::xs => add x (sumStates xs)
def terms (a b : K) : Nat → List K → List (State K)
  | _, [] => []
  | n, x::xs => scale x (powers a b n) :: terms a b (n+1) xs
theorem add_comm (s t : State K) : add s t = add t s := by
  simp [add]; constructor <;> grind
theorem sumStates_advance (a b : K) (xs : List (State K)) :
    advance a b (sumStates xs) = sumStates (xs.map (advance a b)) := by
  induction xs with
  | nil => simp [sumStates,advance_zero]
  | cons x xs ih => simp [sumStates,advance_add,ih]
theorem terms_shift (a b : K) (n : Nat) (xs : List K) :
    terms a b (n+1) xs = (terms a b n xs).map (advance a b) := by
  induction xs generalizing n with
  | nil => rfl
  | cons x xs ih => simp [terms,powers,advance_scale,ih]
theorem convolution (a b : K) (xs : List K) :
    run a b xs = sumStates (terms a b 0 xs) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [run,step,terms,sumStates,powers,scale_inject,ih]
    rw [terms_shift, ← sumStates_advance, add_comm]
/-- Feed-forward FIR portion of the same second-order section. -/
def forcing (b0 b1 b2 x x1 x2 : K) := b0*x+b1*x1+b2*x2
theorem constant_equilibrium (a1 a2 b0 b1 b2 x y : K)
    (h : (1+a1+a2)*y=(b0+b1+b2)*x) :
    step a1 a2 (forcing b0 b1 b2 x x x) (y,y) = (y,y) := by
  rw [step_formula]; simp [forcing]; grind
theorem unit_dc (a1 a2 b0 b1 b2 x : K)
    (h : b0+b1+b2=1+a1+a2) :
    step a1 a2 (forcing b0 b1 b2 x x x) (x,x) = (x,x) := by
  apply constant_equilibrium; rw [h]
theorem zero_dc (a1 a2 b0 b1 b2 x : K)
    (h : b0+b1+b2=0) :
    step a1 a2 (forcing b0 b1 b2 x x x) (0,0) = (0,0) := by
  apply constant_equilibrium; rw [h]; grind
theorem bp_zero_sum (b : K) : b+0+(-b)=0 := by grind
theorem hp_zero_sum (b : K) : b+(-2*b)+b=0 := by grind
theorem lp_dc_sum (s d a1 a2 : K) (h : 4*s/d=1+a1+a2) :
    s/d+2*s/d+s/d=1+a1+a2 := by grind
theorem complex_response (nr ni dr di : K) (hn : dr^2+di^2 ≠ 0) :
    let r := (nr*dr+ni*di)/(dr^2+di^2)
    let i := (ni*dr-nr*di)/(dr^2+di^2)
    dr*r-di*i=nr ∧ di*r+dr*i=ni := by
  dsimp; constructor <;> grind
/-- Finite geometric majorant identity: for 0 ≤ r < 1 the left side
    converges to (1-r)^(-2), hence the conditional tail L1 bound.
    We prove the finite identity, not convergence of floating states. -/
theorem response_two (a b x y : K) :
    run a b [y,x] = (y-a*x,x) := by
  simp [run,step,advance,add,inject,zero]; grind
def listRun (a b : K) (s : State K) : List K → List K
  | [] => []
  | x::xs => let t := step a b x s; t.1::listRun a b t xs
theorem listRun_length (a b : K) (s : State K) (xs : List K) :
    (listRun a b s xs).length=xs.length := by
  induction xs generalizing s with
  | nil => rfl
  | cons x xs ih => simp [listRun,ih]
/-- Exact finite sum of (k+1) r^k, after clearing the denominator. -/
def natK : Nat → K
  | 0 => 0
  | n+1 => natK n + 1
def linearSeries (r : K) : Nat → K
  | 0 => 0
  | n+1 => linearSeries r n + (natK (n+1) : K)*r^n
theorem linearSeries_identity (r : K) (n : Nat) :
    (1-r)^2 * linearSeries r n =
      1-(natK (n+1) : K)*r^n+(natK n : K)*r^(n+1) := by
  induction n with
  | zero => simp [linearSeries,natK]; grind
  | succ n ih =>
    simp only [linearSeries,Semiring.pow_succ,natK] at *
    grind
/-- Root-sum polynomial: no division by a root difference, valid also
    for repeated poles. Each of n+1 monomials has total degree n. -/
def rootSum (p q : K) : Nat → K
  | 0 => 1
  | n+1 => p^(n+1)+q*rootSum p q n
theorem rootSum_recurrence (p q : K) (n : Nat) :
    rootSum p q (n+2)=(p+q)*rootSum p q (n+1)-p*q*rootSum p q n := by
  simp only [rootSum,Semiring.pow_succ]; grind
theorem rootSum_repeat (p : K) (n : Nat) :
    rootSum p p n=(natK (n+1):K)*p^n := by
  induction n with
  | zero => simp [rootSum,natK]; grind
  | succ n ih =>
    simp only [rootSum,ih,natK,Semiring.pow_succ]; grind
/-- Tail reference from two known recurrence states. -/
theorem tail_step (p q u v : K) (n : Nat) :
    let next := fun j => rootSum p q (j+1)*u-p*q*rootSum p q j*v
    next (n+2) = (p+q)*next (n+1)-p*q*next n := by
  dsimp
  rw [rootSum_recurrence p q (n+1),rootSum_recurrence p q n]
  grind
def squaredSeries (r : K) : Nat → K
  | 0 => 0
  | n+1 => squaredSeries r n + ((natK (n+1):K)^2)*r^n
theorem squaredSeries_identity (r : K) (n : Nat) :
    (1-r)^3*squaredSeries r n =
      1+r-r^n*((natK (n+1):K)^2
      -(2*(natK n:K)^2+2*(natK n:K)-1)*r+(natK n:K)^2*r^2) := by
  induction n with
  | zero => simp [squaredSeries,natK]; grind
  | succ n ih =>
    simp only [squaredSeries,Semiring.pow_succ,natK] at *
    grind
end MathKit.Biquad
