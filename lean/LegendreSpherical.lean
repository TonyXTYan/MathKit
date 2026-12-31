import Std
namespace MathKit.LegendreSpherical
open Lean.Grind

structure Jet where
  v : Rat
  d : Rat
  dd : Rat
  deriving DecidableEq
def zero : Jet := ⟨0,0,0⟩
def one : Jet := ⟨1,0,0⟩
def step (k : Nat) (x : Rat) (a b : Jet) : Jet :=
  let j : Rat := k
  ⟨((2*j+1)*x*b.v-j*a.v)/(j+1),
   ((2*j+1)*(b.v+x*b.d)-j*a.d)/(j+1),
   ((2*j+1)*(2*b.d+x*b.dd)-j*a.dd)/(j+1)⟩
def state (x : Rat) : Nat → Jet × Jet
  | 0 => (zero,one)
  | k+1 => let (a,b):=state x k; (b,step k x a b)
def jet (x : Rat) (n : Nat) := (state x n).2
theorem jet_zero (x : Rat) : jet x 0=one := rfl
theorem jet_one (x : Rat) : jet x 1=⟨x,1,0⟩ := by
  simp [jet,state,step,zero,one];grind
theorem jet_step (x : Rat) (k : Nat) :
    jet x (k+2)=step (k+1) x (jet x k) (jet x (k+1)) := rfl
theorem recurrence_value (x : Rat) (k : Nat) :
    (jet x (k+2)).v=(((2*((k:Rat)+1)+1)*x*(jet x (k+1)).v)-((k:Rat)+1)*(jet x k).v)/((k:Rat)+2) := by
  rw [jet_step];simp [step];grind

def parity (s : Rat) (a : Jet) : Jet := ⟨s*a.v,-s*a.d,s*a.dd⟩
theorem parity_step (k : Nat) (x s : Rat) (a b : Jet) :
    step k (-x) (parity (-s) a) (parity s b)=parity (-s) (step k x a b) := by
  cases a;cases b;simp [step,parity];grind
theorem parity_state (x : Rat) (n : Nat) :
    state (-x) n=(parity (-((-1:Rat)^n)) (state x n).1, parity ((-1:Rat)^n) (state x n).2) := by
  induction n with
  | zero=>simp [state,parity,zero,one]
  | succ n ih=>
    simp only [state,ih,parity_step,Rat.pow_succ]
    congr 1 <;> congr 1 <;> grind
theorem parity_jet (x : Rat) (n : Nat) :
    jet (-x) n=parity ((-1:Rat)^n) (jet x n) := by
  unfold jet;rw [parity_state]

/- Exact coefficient formula in ascending order, common denominator 2^l.
   The bounded coefficient identity below checks the polynomial recurrence,
   not point samples of polynomial values. -/
def chooseAux (n : Nat) : Nat → Nat
 | 0=>1
 | k+1=>chooseAux n k*(n-k)/(k+1)
def choose (n k : Nat) := if k≤n then chooseAux n k else 0
def coeff (l j : Nat) : Rat :=
  if j≤l ∧ (l-j)%2=0 then
    let k:=(l-j)/2
    ((-1:Rat)^k)*(choose l k:Rat)*(choose (2*l-2*k) l:Rat)/(2:Rat)^l
  else 0
theorem coeff_support (l j : Nat) (h : l<j) : coeff l j=0 := by
  unfold coeff;split <;> grind
theorem coeff_parity (l j : Nat) (h : (l-j)%2≠0) : coeff l j=0 := by
  unfold coeff;split <;> grind
def coeffRecurrence (n j : Nat) : Prop :=
    ((n:Rat)+1)*coeff (n+1) j=
      (2*(n:Rat)+1)*(if j=0 then 0 else coeff n (j-1))-(n:Rat)*coeff (n-1) j
def checkCoeffRecurrence (n j : Nat) : Bool :=
    decide (((n:Rat)+1)*coeff (n+1) j=
      (2*(n:Rat)+1)*(if j=0 then 0 else coeff n (j-1))-(n:Rat)*coeff (n-1) j)
theorem coeff_checker_correct (n j : Nat) :
    checkCoeffRecurrence n j=true ↔ coeffRecurrence n j := by simp [checkCoeffRecurrence,coeffRecurrence]
set_option maxRecDepth 4096 in
set_option maxHeartbeats 2000000 in
theorem bounded_coefficients_recur :
    (List.finRange 16).all (fun n=>(List.finRange 18).all (fun j=>checkCoeffRecurrence n.val j.val))=true := by decide +kernel
theorem bounded_coefficients_exact (n : Fin 16) (j : Fin 18) : coeffRecurrence n.val j.val := by
    have h := bounded_coefficients_recur
    simp [List.all_eq_true] at h
    exact (coeff_checker_correct _ _).mp (h n j)

/- Exact coefficient condition for (1-x²)P''-2xP'+l(l+1)P=0.
   This verifies the complete bounded coefficient identity, not sampled roots. -/
def odeCoeff (l j : Nat) : Rat :=
  ((j:Rat)+2)*((j:Rat)+1)*coeff l (j+2)+
    ((l:Rat)*((l:Rat)+1)-(j:Rat)*((j:Rat)+1))*coeff l j
set_option maxRecDepth 4096 in
set_option maxHeartbeats 2000000 in
theorem bounded_ode_identity :
    (List.finRange 17).all (fun l=>(List.finRange 18).all (fun j=>decide (odeCoeff l.val j.val=0)))=true := by decide +kernel

theorem bounded_ode_coeff (l : Fin 17) (j : Fin 18) : odeCoeff l.val j.val=0 := by
  have h := bounded_ode_identity
  simp [List.all_eq_true] at h
  exact h l j

theorem endpoint_example : jet 1 3=⟨1,6,15⟩ := by decide +kernel

/- Actual polar-derivative recurrence: treat c,s as exact coordinate values
   and derivative rule dc/dθ=-s, ds/dθ=c. No transcendental implementation
   or floating derivative proof is claimed. -/
structure Polar where
  v : Rat
  d : Rat
  deriving DecidableEq
def polarBaseStep (k : Nat) (c s : Rat) (a : Polar) : Polar :=
  ⟨-(2*(k:Rat)-1)*s*a.v,-(2*(k:Rat)-1)*(c*a.v+s*a.d)⟩
def polarBase (c s : Rat) : Nat → Polar
  | 0=>⟨1,0⟩
  | k+1=>polarBaseStep (k+1) c s (polarBase c s k)
def polarNext (m k : Nat) (c s : Rat) (a b : Polar) : Polar :=
  ⟨((2*(k:Rat)+1)*c*b.v-((k:Rat)+(m:Rat))*a.v)/((k:Rat)-(m:Rat)+1),
   ((2*(k:Rat)+1)*(-s*b.v+c*b.d)-((k:Rat)+(m:Rat))*a.d)/((k:Rat)-(m:Rat)+1)⟩
theorem polar_base_product_rule (k : Nat) (c s : Rat) (a : Polar) :
    (polarBaseStep k c s a).d=-(2*(k:Rat)-1)*c*a.v-(2*(k:Rat)-1)*s*a.d := by simp [polarBaseStep];grind
theorem polar_base_zero (c : Rat) : polarBase c 0 1=⟨0,-c⟩ := by simp [polarBase,polarBaseStep];grind
theorem polar_base_higher_pole (c : Rat) (k : Nat) : polarBase c 0 (k+2)=⟨0,0⟩ := by
  induction k with
  | zero=>simp [polarBase,polarBaseStep];grind
  | succ k ih=>
    change polarBaseStep (k+3) c 0 (polarBase c 0 (k+2))=⟨0,0⟩
    rw [ih];simp [polarBaseStep];grind

def polarFirst (m : Nat) (c s : Rat) (a : Polar) : Polar :=
    ⟨(2*(m:Rat)+1)*c*a.v,(2*(m:Rat)+1)*(-s*a.v+c*a.d)⟩
def polarState (m : Nat) (c s : Rat) : Nat→Polar×Polar
 | 0 => let a:=polarBase c s m; (a,polarFirst m c s a)
 | j+1 => let (a,b):=polarState m c s j; (b,polarNext m (m+j+1) c s a b)
theorem polar_next_actual (m j : Nat) (c s : Rat) :
    (polarState m c s (j+1)).2=polarNext m (m+j+1) c s (polarState m c s j).1 (polarState m c s j).2 := rfl
theorem polar_higher_pole (c : Rat) (m j : Nat) :
    polarState (m+2) c 0 j=(⟨0,0⟩,⟨0,0⟩) := by
  induction j with
  | zero=>simp [polarState,polar_base_higher_pole,polarFirst];grind
  | succ j ih=>simp [polarState,ih,polarNext];grind

def phaseValue (a u v : Rat) := (a*u,a*v)
def phiDerivative (m : Rat) (z : Rat×Rat) := (-m*z.2,m*z.1)
theorem phase_magnitude (a u v : Rat) (h : u*u+v*v=1) :
  (phaseValue a u v).1*(phaseValue a u v).1+(phaseValue a u v).2*(phaseValue a u v).2=a*a := by simp [phaseValue];grind
theorem phi_orthogonal (m a b : Rat) :
    a*(phiDerivative m (a,b)).1+b*(phiDerivative m (a,b)).2=0 := by simp [phiDerivative];grind
theorem negative_order_conjugate (a u v s : Rat) :
    phaseValue (s*a) u (-v)=(s*(phaseValue a u v).1,-s*(phaseValue a u v).2) := by simp [phaseValue];grind

/- Quadrature exactness under exact moment hypotheses. The machine solver
   checks observed residuals, not rigorous exact nodes. -/
def sum (xs : List α) (f : α→Rat) : Rat := match xs with | []=>0 | x::ys=>f x+sum ys f
theorem sum_zero (xs : List α) : sum xs (fun _=>0)=0 := by induction xs with | nil=>rfl | cons a xs ih=>simp [sum,ih];grind
theorem sum_add (xs : List α) (f g : α→Rat) :
    sum xs (fun x=>f x+g x)=sum xs f+sum xs g := by
  induction xs with | nil=>simp [sum];grind | cons a xs ih=>rw [sum,sum,sum,ih];grind
theorem sum_scale (xs : List α) (f : α→Rat) (c : Rat) :
    sum xs (fun x=>c*f x)=c*sum xs f := by
  induction xs with | nil=>simp [sum] | cons a xs ih=>rw [sum,sum,ih];grind
theorem sum_swap (xs : List α) (ys : List β) (f : α→β→Rat) :
    sum xs (fun x=>sum ys (f x))=sum ys (fun y=>sum xs (fun x=>f x y)) := by
  induction xs with
  | nil=>simp [sum,sum_zero]
  | cons a xs ih=>
    rw [sum,ih]
    change sum ys (f a)+sum ys (fun y=>sum xs (fun x=>f x y))=
       sum ys (fun y=>f a y+sum xs (fun x=>f x y))
    rw [sum_add]
def exactMoment (k : Nat) : Rat := if k%2=0 then 2/((k:Rat)+1) else 0
def moment (rule : List (Rat×Rat)) (k : Nat) := sum rule (fun z=>z.2*z.1^k)
def checkMoments (rule : List (Rat×Rat)) (d : Nat) : Bool :=
    (List.finRange (d+1)).all (fun k=>decide (moment rule k.val=exactMoment k.val))
theorem moment_checker_correct (rule : List (Rat×Rat)) (d : Nat) :
    checkMoments rule d=true ↔ ∀ k : Fin (d+1),moment rule k.val=exactMoment k.val := by
  simp [checkMoments,List.all_eq_true]
def polynomial (c : Fin (d+1)→Rat) (x : Rat) :=
    sum (List.finRange (d+1)) (fun k=>c k*x^k.val)
def quadrature (rule : List (Rat×Rat)) (c : Fin (d+1)→Rat) :=
    sum rule (fun z=>z.2*polynomial c z.1)
def integral (c : Fin (d+1)→Rat) :=
    sum (List.finRange (d+1)) (fun k=>c k*exactMoment k.val)
theorem quadrature_polynomial_exact (rule : List (Rat×Rat)) (c : Fin (d+1)→Rat)
    (h : checkMoments rule d=true) : quadrature rule c=integral c := by
  unfold quadrature polynomial integral
  have he : (fun z : Rat×Rat=>z.2*sum (List.finRange (d+1)) (fun k=>c k*z.1^k.val)) =
      fun z=>sum (List.finRange (d+1)) (fun k=>z.2*(c k*z.1^k.val)) := by funext z;rw [sum_scale]
  rw [he,sum_swap]
  congr 1;funext k
  have h' := (moment_checker_correct rule d).mp h k
  unfold moment at h'
  rw [←h',←sum_scale]
  congr 1;funext z;grind

def polynomialInner (l m : Nat) : Rat :=
  sum (List.range (l+1)) (fun i=>sum (List.range (m+1)) (fun j=>coeff l i*coeff m j*exactMoment (i+j)))
set_option maxRecDepth 4096 in
set_option maxHeartbeats 2000000 in
theorem low_order_orthogonality :
    (List.finRange 7).all (fun l=>(List.finRange 7).all (fun m=>
      decide (polynomialInner l.val m.val=if l=m then 2/(2*(l.val:Rat)+1) else 0)))=true := by decide +kernel

theorem gauss_one_exact : checkMoments [(0,2)] 1=true := by decide +kernel
end MathKit.LegendreSpherical
