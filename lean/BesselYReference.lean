import Std
namespace MathKit.BesselYReference
open Lean.Grind

def harmonic : Nat → Rat
 | 0 => 0
 | j+1 => harmonic j + 1/((j:Rat)+1)
def weight (n j : Nat) (gamma : Rat) := harmonic j + harmonic (n+j) - 2*gamma

theorem harmonic_zero : harmonic 0=0 := rfl
theorem harmonic_step (j : Nat) : harmonic (j+1)=harmonic j+1/((j:Rat)+1) := rfl
theorem weight_step (n j : Nat) (g : Rat) :
 weight n (j+1) g=weight n j g+1/((j:Rat)+1)+1/((n:Rat)+(j:Rat)+1) := by
 unfold weight
 have h : n+(j+1)=(n+j)+1 := by omega
 rw [h,harmonic_step,harmonic_step]
 grind

def regularDen (n j : Nat) : Rat := 4*((j:Rat)+1)*((n:Rat)+(j:Rat)+1)
def regularCoeff (n : Nat) : Nat → Rat
 | 0=>1
 | j+1=>-(regularCoeff n j)/regularDen n j

theorem regularDen_pos (n j : Nat) : 0<regularDen n j := by
 unfold regularDen
 have hn : 0≤(n:Rat) := Rat.natCast_nonneg
 have hj : 0≤(j:Rat) := Rat.natCast_nonneg
 exact Rat.mul_pos (Rat.mul_pos (by decide) (by grind)) (by grind)
theorem regular_step (n j : Nat) :
 regularCoeff n (j+1)=-(regularCoeff n j)/regularDen n j := rfl

theorem regular_recurrence (n j : Nat) :
 regularDen n j*regularCoeff n (j+1)+regularCoeff n j=0 := by
 rw [regular_step]
 have hn : regularDen n j≠0 := by have h:=regularDen_pos n j;grind
 grind

theorem weight_difference (n j : Nat) (g : Rat) :
 regularDen n j*(weight n (j+1) g-weight n j g)=4*((n:Rat)+2*((j:Rat)+1)) := by
 rw [weight_step]
 unfold regularDen
 have hn : 0≤(n:Rat) := Rat.natCast_nonneg
 have hj : 0≤(j:Rat) := Rat.natCast_nonneg
 have h1 : (j:Rat)+1≠0 := by grind
 have h2 : (n:Rat)+(j:Rat)+1≠0 := by grind
 grind

/- Internal regular coefficient cancels the differentiated logarithmic forcing.
   This is the normalized exact recurrence identity, gamma is an arbitrary
   constant and no approximation of it is assumed by the proof. -/
theorem log_regular_cancellation (n j : Nat) (g : Rat) :
 regularDen n j*(weight n (j+1) g*regularCoeff n (j+1)) +
 weight n j g*regularCoeff n j =
 4*((n:Rat)+2*((j:Rat)+1))*regularCoeff n (j+1) := by
 have ha := regular_recurrence n j
 have hb := weight_difference n j g
 grind

def singularDen (n j : Nat) : Rat := 4*((j:Rat)+1)*((n:Rat)-(j:Rat)-1)
def singularCoeff (n : Nat) : Nat → Rat
 | 0=>1
 | j+1=>singularCoeff n j/singularDen n j
theorem singular_step (n j : Nat) :
 singularCoeff n (j+1)=singularCoeff n j/singularDen n j := rfl
theorem singularDen_pos (n j : Nat) (h : j+1<n) : 0<singularDen n j := by
 unfold singularDen
 have hj : 0≤(j:Rat) := Rat.natCast_nonneg
 have h1 : ((j+1:Nat):Rat)<(n:Rat) := by exact_mod_cast h
 exact Rat.mul_pos (Rat.mul_pos (by decide) (by grind)) (by grind)
theorem singular_factor (n j : Nat) :
 (2*((j:Rat)+1)-(n:Rat))^2-(n:Rat)^2= -singularDen n j := by
 unfold singularDen;grind

theorem singular_ode_cancellation (n j : Nat) (h : j+1<n) :
 ((2*((j:Rat)+1)-(n:Rat))^2-(n:Rat)^2)*singularCoeff n (j+1)+singularCoeff n j=0 := by
 rw [singular_factor,singular_step]
 have hp : singularDen n j≠0 := by have he:=singularDen_pos n j h;grind
 grind

def term (den : Nat → Rat) (q : Rat) : Nat → Rat
 | 0=>1
 | j+1=>q*term den q j/den j
theorem term_step (den : Nat → Rat) (q : Rat) (j : Nat) :
 term den q (j+1)=q*term den q j/den j := rfl

theorem regular_term_coeff (n j : Nat) (x : Rat) :
 term (regularDen n) (-x*x) j=regularCoeff n j*x^(2*j) := by
 induction j with
 | zero=>simp [term,regularCoeff]
 | succ j ih=>
   rw [term_step,ih,regular_step]
   have he : 2*(j+1)=2*j+2 := by omega
   rw [he];simp only [Rat.pow_succ];grind

theorem singular_term_coeff (n j : Nat) (x : Rat) :
 term (singularDen n) (x*x) j=singularCoeff n j*x^(2*j) := by
 induction j with
 | zero=>simp [term,singularCoeff]
 | succ j ih=>
   rw [term_step,ih,singular_step]
   have he : 2*(j+1)=2*j+2 := by omega
   rw [he];simp only [Rat.pow_succ];grind

structure Jet where
 v : Rat
 d : Rat
 dd : Rat
 deriving DecidableEq

def contribution (t p x : Rat) : Jet := ⟨t,p*t/x,p*(p-1)*t/(x*x)⟩
theorem contribution_first (t p x : Rat) (h : x≠0) :
 x*(contribution t p x).d=p*t := by simp [contribution];grind
theorem contribution_second (t p x : Rat) (h : x≠0) :
 x*x*(contribution t p x).dd=p*(p-1)*t := by simp [contribution];grind
theorem contribution_ode (t p n x : Rat) (h : x≠0) :
 x*x*(contribution t p x).dd+x*(contribution t p x).d+
 (x*x-n*n)*(contribution t p x).v=(p*p+x*x-n*n)*t := by
 rw [contribution_second t p x h,contribution_first t p x h]
 simp [contribution];grind

def logProduct (j : Jet) (x l : Rat) : Jet :=
 ⟨l*j.v,j.v/x+l*j.d,2*j.d/x-j.v/(x*x)+l*j.dd⟩
def ode (n x : Rat) (j : Jet) := x*x*j.dd+x*j.d+(x*x-n*n)*j.v

theorem log_product_ode (n x l : Rat) (j : Jet) (h : x≠0) :
 ode n x (logProduct j x l)=l*ode n x j+2*x*j.d := by
 cases j;simp [ode,logProduct];grind

def wronskian (j y : Jet) := j.v*y.d-j.d*y.v
def scaledWronskianDerivative (j y : Jet) (x : Rat) :=
 wronskian j y+x*(j.v*y.dd-j.dd*y.v)

/- Conditional exact Wronskian ODE conservation, not numerical certification. -/
theorem scaled_wronskian_constant (n x : Rat) (j y : Jet) (h : x≠0)
 (hj : ode n x j=0) (hy : ode n x y=0) :
 scaledWronskianDerivative j y x=0 := by
 cases j;cases y;simp [ode,scaledWronskianDerivative,wronskian] at *
 grind

def scale (s : Rat) (a : Jet) : Jet := ⟨s*a.v,s*a.d,s*a.dd⟩
theorem signed_wronskian (j y : Jet) (s : Rat) (h : s*s=1) :
 wronskian (scale s j) (scale s y)=wronskian j y := by
 cases j;cases y;simp [wronskian,scale];grind

def add (a b : Jet) : Jet := ⟨a.v+b.v,a.d+b.d,a.dd+b.dd⟩
def sumTerms (a : Nat → Jet) : Nat→Jet
 | 0=>⟨0,0,0⟩
 | j+1=>add (sumTerms a j) (a j)
theorem sum_terms_step (a : Nat→Jet) (j : Nat) :
 sumTerms a (j+1)=add (sumTerms a j) (a j) := rfl

theorem ode_add (n x : Rat) (a b : Jet) :
 ode n x (add a b)=ode n x a+ode n x b := by cases a;cases b;simp [ode,add];grind

def contributionCount (n terms : Nat) := 3*(n+terms)
theorem count_regular_step (n terms : Nat) :
 contributionCount n (terms+1)=contributionCount n terms+3 := by unfold contributionCount;omega
theorem bounded_terms (n : Nat) (h : n≤16) :
 contributionCount n 97≤339 := by unfold contributionCount;omega

def factorial : Nat→Nat
 | 0=>1
 | n+1=>(n+1)*factorial n
def leadingJ (n : Nat) : Rat := 1/((2:Rat)^n*(factorial n:Rat))
def finalSingular (n : Nat) : Rat :=
 (2:Rat)^n*(factorial (n-1):Rat)*singularCoeff n (n-1)
def boundaryCheck (n : Nat) : Bool :=
 decide (finalSingular n=4*(n:Rat)*leadingJ n)
theorem boundary_checker_correct (n : Nat) :
 boundaryCheck n=true ↔ finalSingular n=4*(n:Rat)*leadingJ n := by
 simp [boundaryCheck]
set_option maxRecDepth 4096 in
set_option maxHeartbeats 2000000 in
theorem all_bounded_singular_log_boundaries :
 (List.range 16).all (fun j=>boundaryCheck (j+1))=true := by decide +kernel

theorem example_harmonic : harmonic 3=11/6 := by decide +kernel
theorem example_weight : weight 2 1 0=17/6 := by decide +kernel
theorem example_singular : singularCoeff 3 2=1/64 := by decide +kernel
end MathKit.BesselYReference
