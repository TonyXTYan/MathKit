import Std
open Lean.Grind
namespace MathKit.OrthogonalModes

theorem twoStep {P : Nat → Prop} (zero : P 0) (one : P 1)
    (more : ∀ n, P n → P (n+1) → P (n+2)) (n : Nat) : P n := by
  induction n with
  | zero => exact zero
  | succ n ih =>
    -- The paired induction below provides both preceding facts.
    have pair : ∀ k, P k ∧ P (k+1) := by
      intro k
      induction k with
      | zero => exact ⟨zero,one⟩
      | succ k hk => exact ⟨hk.2,more k hk.1 hk.2⟩
    exact (pair n).2


inductive Family where
  | hermite
  | laguerre
  deriving DecidableEq

def factors : Family → Nat → Rat × Rat × Rat
  | .hermite, k => (0, 2, 2*(k:Rat))
  | .laguerre, k => (2*(k:Rat)+1, -1, (k:Rat)*(k:Rat))

structure Jet where
  v : Rat
  d : Rat
  dd : Rat
  deriving DecidableEq

def zero : Jet := ⟨0,0,0⟩
def one : Jet := ⟨1,0,0⟩

def step (f : Family) (k : Nat) (x : Rat) (old p : Jet) : Jet :=
  let (a,b,c) := factors f k
  let z := a+b*x
  ⟨z*p.v-c*old.v, z*p.d+b*p.v-c*old.d, z*p.dd+2*b*p.d-c*old.dd⟩

-- Faithful exact recurrence; state keeps exactly the previous two jets.
def state (f : Family) (x : Rat) : Nat → Jet × Jet
  | 0 => (zero,one)
  | k+1 => let (old,p) := state f x k; (p,step f k x old p)

def jet (f : Family) (x : Rat) (n : Nat) : Jet := (state f x n).2

theorem state_step (f : Family) (x : Rat) (n : Nat) :
    state f x (n+1) = ((state f x n).2, step f n x (state f x n).1 (state f x n).2) := by
  rfl

theorem previous_jet (f : Family) (x : Rat) (n : Nat) :
    (state f x (n+1)).1 = jet f x n := by rfl

theorem jet_zero (f : Family) (x : Rat) : jet f x 0 = one := rfl

theorem jet_succ_succ (f : Family) (x : Rat) (n : Nat) :
    jet f x (n+2) = step f (n+1) x (jet f x n) (jet f x (n+1)) := by rfl

theorem hermite_one (x : Rat) : jet .hermite x 1 = ⟨2*x,2,0⟩ := by
  simp [jet,state,step,factors,zero,one] <;> grind

theorem laguerre_one (x : Rat) : jet .laguerre x 1 = ⟨1-x,-1,0⟩ := by
  simp [jet,state,step,factors,zero,one] <;> grind

theorem hermite_value_recurrence (x : Rat) (n : Nat) :
    (jet .hermite x (n+2)).v =
    2*x*(jet .hermite x (n+1)).v-2*((n:Rat)+1)*(jet .hermite x n).v := by
  rw [jet_succ_succ]
  simp [step,factors] <;> grind

theorem laguerre_value_recurrence (x : Rat) (n : Nat) :
    (jet .laguerre x (n+2)).v =
    (2*((n:Rat)+1)+1-x)*(jet .laguerre x (n+1)).v-((n:Rat)+1)*((n:Rat)+1)*(jet .laguerre x n).v := by
  rw [jet_succ_succ]
  simp [step,factors] <;> grind

-- Hermite derivative identity for the actual first derivative accumulator.
theorem hermite_derivative (x : Rat) (n : Nat) :
    (jet .hermite x (n+1)).d = 2*((n:Rat)+1)*(jet .hermite x n).v := by
  induction n using twoStep with
  | zero => simp [hermite_one,jet_zero,one] <;> grind
  | one => 
    rw [show (1+1:Nat)=0+2 by omega,jet_succ_succ]
    simp [hermite_one,jet_zero,one,step,factors]
    grind
  | more n ih0 ih1 =>
    rw [show (n+2+1:Nat)=(n+1)+2 by omega,jet_succ_succ]
    simp [step,factors]
    have h : (jet .hermite x (n+2)).v = 2*x*(jet .hermite x (n+1)).v-2*((n:Rat)+1)*(jet .hermite x n).v := hermite_value_recurrence x n
    grind

-- Number of recurrence updates exactly n, independent of coefficients or x.
def stepCount : Nat → Nat
  | 0 => 0
  | n+1 => stepCount n+1
theorem exact_step_count (n : Nat) : stepCount n = n := by
  induction n with
  | zero => rfl
  | succ n ih => simp [stepCount,ih]

-- A one-step additive error propagates solely through the linear recurrence.
theorem value_error_step (a b c x old p eo ep inj : Rat) :
    ((a+b*x)*(p+ep)-c*(old+eo)+inj)-((a+b*x)*p-c*old) =
    (a+b*x)*ep-c*eo+inj := by grind

-- Exact weighted moments, independently of the machine recurrence.
def factorial : Nat → Rat
  | 0 => 1
  | k+1 => ((k:Rat)+1)*factorial k

theorem factorial_succ (k : Nat) : factorial (k+1) = ((k:Rat)+1)*factorial k := rfl

def gaussianMom : Nat → Rat
  | 0 => 1
  | 1 => 0
  | k+2 => ((k:Rat)+1)/2*gaussianMom k

theorem gaussian_moment_succ (k : Nat) :
    gaussianMom (k+2) = ((k:Rat)+1)/2*gaussianMom k := rfl

-- Coefficient algorithm at exact rationals with zero extension.
def coeffState (f : Family) : Nat → (Nat → Rat) × (Nat → Rat)
  | 0 => (fun _ => 0,fun j => if j=0 then 1 else 0)
  | k+1 =>
    let (old,p) := coeffState f k
    let (a,b,c) := factors f k
    (p, fun j => a*p j + b*(if j=0 then 0 else p (j-1)) - c*old j)

def coeff (f : Family) (n j : Nat) : Rat := (coeffState f n).2 j

theorem coeff_zero (f : Family) (j : Nat) : coeff f 0 j = if j=0 then 1 else 0 := rfl

theorem coeff_succ_succ (f : Family) (n j : Nat) :
    coeff f (n+2) j =
    let (a,b,c) := factors f (n+1)
    a*coeff f (n+1) j+b*(if j=0 then 0 else coeff f (n+1) (j-1))-c*coeff f n j := by rfl

-- Finite support: recurrence never introduces degree above n.
theorem coeff_support (f : Family) (n j : Nat) (h : n<j) : coeff f n j=0 := by
  induction n using twoStep generalizing j with
  | zero => simp [coeff_zero,show j≠0 by omega]
  | one => 
    cases f <;> simp [coeff,coeffState,factors,show j≠0 by omega,show j-1≠0 by omega] <;> grind
  | more n ih0 ih1 =>
    rw [coeff_succ_succ]
    have a:=ih1 j (by omega)
    have b:=ih1 (j-1) (by omega)
    have c:=ih0 j (by omega)
    rw [a,b,c]
    simp <;> grind

-- The leading term follows directly from coefficient recurrence.
def leading : Family → Nat → Rat
  | .hermite,n => 2^n
  | .laguerre,n => (-1)^n
theorem leading_coeff (f : Family) (n : Nat) : coeff f n n = leading f n := by
  induction n using twoStep with
  | zero => cases f <;> decide
  | one => cases f <;> simp [coeff,coeffState,factors,leading] <;> grind
  | more n ih0 ih1 =>
    rw [coeff_succ_succ]
    rw [coeff_support f (n+1) (n+2) (by omega),coeff_support f n (n+2) (by omega)]
    have h : n+2-1=n+1 := by omega
    rw [h,ih1]
    cases f <;> simp [factors,leading] <;> grind


theorem hermite_second_derivative (x : Rat) (n : Nat) :
    (jet .hermite x (n+2)).dd = 4*((n:Rat)+2)*((n:Rat)+1)*(jet .hermite x n).v := by
  induction n using twoStep with
  | zero => 
    rw [jet_succ_succ]
    simp [step,factors,hermite_one,jet_zero,one] <;> grind
  | one =>
    rw [show (1+2:Nat)=1+2 by rfl,jet_succ_succ]
    have h0:=hermite_derivative x 0
    have h1:=hermite_derivative x 1
    have h2 : (jet .hermite x 2).dd=8 := by
      rw [jet_succ_succ]; simp [step,factors,hermite_one,jet_zero,one] <;> grind
    simp [step,factors,hermite_one,jet_zero,one] at *
    grind
  | more n ih0 ih1 =>
    rw [show (n+2+2:Nat)=(n+2)+2 by rfl,jet_succ_succ]
    simp [step,factors]
    have d := hermite_derivative x (n+2)
    have v := hermite_value_recurrence x n
    grind

theorem laguerre_derivative_relation (x : Rat) (n : Nat) :
    x*(jet .laguerre x (n+1)).d = ((n:Rat)+1)*((jet .laguerre x (n+1)).v-((n:Rat)+1)*(jet .laguerre x n).v) := by
  induction n using twoStep with
  | zero => simp [laguerre_one,jet_zero,one] <;> grind
  | one =>
    rw [show (1+1:Nat)=0+2 by omega,jet_succ_succ]
    simp [step,factors,laguerre_one,jet_zero,one] <;> grind
  | more n ih0 ih1 =>
    rw [show (n+2+1:Nat)=(n+1)+2 by omega,jet_succ_succ]
    simp [step,factors]
    have v := laguerre_value_recurrence x n
    grind

theorem laguerre_origin (n : Nat) : (jet .laguerre 0 n).v = factorial n := by
  induction n using twoStep with
  | zero => simp [jet_zero,one,factorial]
  | one => simp [laguerre_one,factorial] <;> grind
  | more n ih0 ih1 =>
    rw [laguerre_value_recurrence,ih0,ih1,factorial_succ,factorial_succ,factorial_succ]
    grind

theorem hermite_parity_step (x : Rat) (n : Nat) :
    (jet .hermite (-x) n).v = (-1)^n*(jet .hermite x n).v := by
  induction n using twoStep with
  | zero => simp [jet_zero,one] <;> grind
  | one => simp [hermite_one] <;> grind
  | more n ih0 ih1 =>
    rw [hermite_value_recurrence,hermite_value_recurrence,ih0,ih1]
    grind


theorem hermite_ode (x : Rat) (n : Nat) :
    (jet .hermite x n).dd-2*x*(jet .hermite x n).d+2*(n:Rat)*(jet .hermite x n).v=0 := by
  cases n with
  | zero => simp [jet_zero,one] <;> grind
  | succ n =>
    cases n with
    | zero => simp [hermite_one] <;> grind
    | succ n =>
      rw [hermite_second_derivative,hermite_derivative,hermite_value_recurrence]
      simp
      grind

theorem laguerre_ode (x : Rat) (n : Nat) :
    x*(jet .laguerre x n).dd+(1-x)*(jet .laguerre x n).d+(n:Rat)*(jet .laguerre x n).v=0 := by
  induction n using twoStep with
  | zero => simp [jet_zero,one] <;> grind
  | one => simp [laguerre_one] <;> grind
  | more n ih0 ih1 =>
    rw [jet_succ_succ]
    simp [step,factors]
    have d := laguerre_derivative_relation x n
    grind

def total (f : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n+1 => total f n+f n

theorem sum_linear (a b c : Rat) (p q r : Nat → Rat) (m : Nat) :
    total (fun j => a*p j+b*q j-c*r j) m =
    a*total p m+b*total q m-c*total r m := by
  induction m with
  | zero => simp [total] <;> grind
  | succ m ih => simp only [total]; rw [ih]; grind

theorem sum_shift (p : Nat → Rat) (x : Rat) (m : Nat) :
    total (fun j => (if j=0 then 0 else p (j-1))*x^j) (m+1) =
    x*total (fun j => p j*x^j) m := by
  induction m with
  | zero => simp [total] <;> grind
  | succ m ih =>
    simp only [total] at *
    -- At j=m+1 the shifted coefficient is p m.
    simp at *
    grind

theorem coeff_eval_pad (f : Family) (n : Nat) (x : Rat) :
    total (fun j => coeff f n j*x^j) (n+2) =
    total (fun j => coeff f n j*x^j) (n+1) := by
  simp only [total]
  rw [coeff_support f n (n+1) (by omega)]
  grind


def evaluateCoefficients (f : Family) (n : Nat) (x : Rat) : Rat :=
    total (fun j => coeff f n j*x^j) (n+1)

theorem coeff_eval_succ_succ (f : Family) (n : Nat) (x : Rat) :
    evaluateCoefficients f (n+2) x =
    let (a,b,c) := factors f (n+1)
    (a+b*x)*evaluateCoefficients f (n+1) x-c*evaluateCoefficients f n x := by
  cases hf : factors f (n+1) with
  | mk a bc =>
    rcases bc with ⟨b,c⟩
    unfold evaluateCoefficients
    rw [show (fun j => coeff f (n+2) j*x^j) =
      (fun j => a*(coeff f (n+1) j*x^j)+b*((if j=0 then 0 else coeff f (n+1) (j-1))*x^j)-c*(coeff f n j*x^j)) by
      funext j
      rw [coeff_succ_succ,hf]
      grind]
    rw [sum_linear, sum_shift, coeff_eval_pad]
    have hp : total (fun j => coeff f n j*x^j) (n+3) = total (fun j => coeff f n j*x^j) (n+1) := by
      rw [show n+3=(n+2)+1 by omega]
      simp only [total]
      rw [coeff_support f n (n+2) (by omega)]
      rw [coeff_support f n (n+1) (by omega)]
      grind
    -- Padding the lower-order polynomial does not change its value.
    rw [hp]
    grind

theorem coeff_eval_correct (f : Family) (n : Nat) (x : Rat) :
    evaluateCoefficients f n x = (jet f x n).v := by
  induction n using twoStep with
  | zero => simp [evaluateCoefficients,total,coeff_zero,jet_zero,one] <;> grind
  | one => cases f <;> simp [evaluateCoefficients,total,coeff,coeffState,factors,hermite_one,laguerre_one] <;> grind
  | more n ih0 ih1 =>
    rw [coeff_eval_succ_succ,jet_succ_succ]
    rw [ih0,ih1]
    rfl


-- Exact inner product divided by sqrt(pi) for Hermite, or with e^-x for
-- scaled Laguerre. Finite moment sum (no quadrature or sampled evidence).
def moment (f : Family) (k : Nat) : Rat :=
  match f with
  | .hermite => gaussianMom k
  | .laguerre => factorial k

def weightedInner (f : Family) (m n : Nat) : Rat :=
    total (fun i => total (fun j => coeff f m i*coeff f n j*moment f (i+j)) (n+1)) (m+1)

theorem hermite_norm0 : weightedInner .hermite 0 0 = 1 := by
  simp [weightedInner,total,coeff,coeffState,moment,gaussianMom] <;> grind

theorem hermite_orth01 : weightedInner .hermite 0 1 = 0 := by
  simp [weightedInner,total,coeff,coeffState,moment,gaussianMom,factors] <;> grind

theorem hermite_orth02 : weightedInner .hermite 0 2 = 0 := by
  simp [weightedInner,total,coeff,coeffState,moment,gaussianMom,factors] <;> grind

theorem hermite_norm2 : weightedInner .hermite 2 2 = 8 := by
  simp [weightedInner,total,coeff,coeffState,moment,gaussianMom,factors] <;> grind

theorem laguerre_orth01 : weightedInner .laguerre 0 1 = 0 := by
  simp [weightedInner,total,coeff,coeffState,moment,factorial,factors] <;> grind

theorem laguerre_orth12 : weightedInner .laguerre 1 2 = 0 := by
  simp [weightedInner,total,coeff,coeffState,moment,factorial,factors] <;> grind

theorem laguerre_norm2 : weightedInner .laguerre 2 2 = 4 := by
  simp [weightedInner,total,coeff,coeffState,moment,factorial,factors] <;> grind

end MathKit.OrthogonalModes
