import Std
namespace MathKit.BesselJReference
open Lean.Grind

def ratioDen (n k : Nat) : Rat := 4*((k:Rat)+1)*((n:Rat)+(k:Rat)+1)
def coeff (n : Nat) : Nat → Rat
 | 0 => 1
 | k+1 => -(coeff n k)/ratioDen n k

theorem ratioDen_pos (n k : Nat) : 0<ratioDen n k := by
 unfold ratioDen
 have hn : 0 ≤ (n:Rat) := Rat.natCast_nonneg
 have hk : 0 ≤ (k:Rat) := Rat.natCast_nonneg
 exact Rat.mul_pos (Rat.mul_pos (by decide) (by grind)) (by grind)

theorem coeff_zero (n : Nat) : coeff n 0=1 := rfl
theorem coeff_step (n k : Nat) : coeff n (k+1)=-(coeff n k)/ratioDen n k := rfl
theorem coeff_ode_recurrence (n k : Nat) :
 ratioDen n k * coeff n (k+1) + coeff n k=0 := by
 rw [coeff_step]
 have h : ratioDen n k ≠ 0 := by have hp := ratioDen_pos n k; grind
 grind

theorem coefficient_factor (n k : Nat) :
 (((n:Rat)+2*((k:Rat)+1))^2-(n:Rat)^2)=ratioDen n k := by
 unfold ratioDen;grind

theorem ode_internal_cancellation (n k : Nat) :
 (((n:Rat)+2*((k:Rat)+1))^2-(n:Rat)^2)*coeff n (k+1)+coeff n k=0 := by
 rw [coefficient_factor,coeff_ode_recurrence]

def term (n : Nat) (x : Rat) : Nat → Rat
 | 0 => 1
 | k+1 => -(x*x)*term n x k / ratioDen n k
theorem term_step (n : Nat) (x : Rat) (k : Nat) :
 term n x (k+1)=-(x*x)*term n x k/ratioDen n k := rfl
theorem term_coeff (n : Nat) (x : Rat) (k : Nat) :
 term n x k=coeff n k*x^(2*k) := by
 induction k with
 | zero => simp [term,coeff]
 | succ k ih =>
   rw [term_step,ih,coeff_step]
   have he : 2*(k+1)=2*k+2 := by omega
   rw [he]
   simp only [Rat.pow_succ]
   grind

theorem term_even (n : Nat) (x : Rat) (k : Nat) : term n (-x) k=term n x k := by
 induction k with
 | zero => rfl
 | succ k ih => simp only [term_step,ih];grind

structure Jet where
 v : Rat
 d : Rat
 dd : Rat
 deriving DecidableEq

def contribution (n k : Nat) (t : Rat) : Jet :=
 let p : Rat := n+2*(k:Rat)
 ⟨t,p*t,p*(p-1)*t⟩

def add (a b : Jet) : Jet := ⟨a.v+b.v,a.d+b.d,a.dd+b.dd⟩
def sumJet (n : Nat) (x : Rat) : Nat → Jet
 | 0 => ⟨0,0,0⟩
 | k+1 => add (sumJet n x k) (contribution n k (term n x k))

theorem sumJet_zero (n : Nat) (x : Rat) : sumJet n x 0=⟨0,0,0⟩ := rfl
theorem sumJet_step (n k : Nat) (x : Rat) :
 sumJet n x (k+1)=add (sumJet n x k) (contribution n k (term n x k)) := rfl

theorem derivative_weight (n k : Nat) (x : Rat) :
 (contribution n k (term n x k)).d=((n:Rat)+2*(k:Rat))*coeff n k*x^(2*k) := by
 simp [contribution,term_coeff];grind
theorem second_derivative_weight (n k : Nat) (x : Rat) :
 (contribution n k (term n x k)).dd=((n:Rat)+2*(k:Rat))*((n:Rat)+2*(k:Rat)-1)*coeff n k*x^(2*k) := by
 simp [contribution,term_coeff];grind

theorem sumJet_even (n : Nat) (x : Rat) (k : Nat) : sumJet n (-x) k=sumJet n x k := by
 induction k with
 | zero=>rfl
 | succ k ih=>simp only [sumJet_step,ih,term_even]

def origin (n : Nat) : Jet :=
 ⟨if n=0 then 1 else 0,if n=1 then 1/2 else 0,if n=0 then -1/2 else if n=2 then 1/4 else 0⟩
theorem origin_zero : origin 0=⟨1,0,-1/2⟩ := rfl
theorem origin_one : origin 1=⟨0,1/2,0⟩ := rfl
theorem origin_two : origin 2=⟨0,0,1/4⟩ := rfl
theorem origin_high (n : Nat) (h : 3≤n) : origin n=⟨0,0,0⟩ := by
 unfold origin;split <;> grind

def sumPrefix (a : Nat → Rat) : Nat → Rat
 | 0 => 0
 | k+1 => a 0 + sumPrefix (fun j=>a (j+1)) k
theorem finite_geometric_bound (a : Nat → Rat) (q : Rat) (k : Nat)
 (h0 : ∀ j, 0≤a j) (_hq : 0≤q) (_hq1 : q<1)
 (hstep : ∀ j, a (j+1)≤q*a j) :
 (1-q)*sumPrefix a k≤a 0 := by
 induction k generalizing a with
 | zero => simp [sumPrefix,h0]
 | succ k ih =>
   have hb := ih (fun j=>a (j+1)) (fun j=>h0 (j+1)) (fun j=>hstep (j+1))
   simp only [sumPrefix]
   have hs := hstep 0
   grind

def opposite (a b : Rat) : Prop := (a<0 ∧ 0<b) ∨ (b<0 ∧ 0<a)

def midpoint (a b : Rat) := a+(b-a)/2

theorem midpoint_inside (a b : Rat) (h : a<b) :
 a<midpoint a b ∧ midpoint a b<b := by unfold midpoint;grind

theorem midpoint_half_width (a b : Rat) : midpoint a b-a=(b-a)/2 ∧ b-midpoint a b=(b-a)/2 := by
 unfold midpoint;grind

def refine (a b fa fb fm : Rat) : Rat × Rat × Rat × Rat :=
 if (fa<0)=(fm<0) then (midpoint a b,b,fm,fb) else (a,midpoint a b,fa,fm)
theorem refine_sign (a b fa fb fm : Rat) (h : opposite fa fb) (hm : fm≠0) :
 opposite (refine a b fa fb fm).2.2.1 (refine a b fa fb fm).2.2.2 := by
 unfold refine;split <;> simp_all [opposite] <;> grind

theorem refine_width (a b fa fb fm : Rat) :
 (refine a b fa fb fm).2.1-(refine a b fa fb fm).1=(b-a)/2 := by
 unfold refine;split <;> simp [midpoint] <;> grind

def radialNorm (d : Rat) : Rat := d*d/2
theorem radialNorm_nonnegative (d : Rat) : 0≤radialNorm d := by
 unfold radialNorm
 have hs : 0≤d*d := by
  by_cases h : 0≤d
  · exact Rat.mul_nonneg h h
  · have hn : 0≤-d := by grind
    have hh := Rat.mul_nonneg hn hn
    grind
 grind
theorem radialNorm_sign_invariant (d : Rat) : radialNorm (-d)=radialNorm d := by
 unfold radialNorm;grind
/- Algebraic geometric sum used by the periodic quadrature alias argument.
   The rational scalar proof is a coefficient identity; the analytic application
   to complex unit roots and Bessel Fourier tails is documented separately. -/
def geometric (z : Rat) : Nat → Rat
 | 0=>0
 | k+1=>1+z*geometric z k
theorem geometric_zero (z : Rat) : geometric z 0=0 := rfl
theorem geometric_step (z : Rat) (k : Nat) : geometric z (k+1)=1+z*geometric z k := rfl
theorem geometric_telescopes (z : Rat) (k : Nat) :
 (1-z)*geometric z k=1-z^k := by
 induction k with
 | zero=>simp [geometric];grind
 | succ k ih=>rw [geometric_step,Rat.pow_succ];grind

theorem geometric_root_cancels (z : Rat) (k : Nat) (h : z^k=1) (hne : z≠1) :
 geometric z k=0 := by
 have ht := geometric_telescopes z k
 rw [h] at ht
 grind

def contributionCount (k : Nat) : Nat := 3*k
theorem contribution_count_step (k : Nat) : contributionCount (k+1)=contributionCount k+3 := by
 unfold contributionCount;omega

theorem bounded_term_count : contributionCount 97=291 := rfl

theorem example_coeff : coeff 2 2=1/384 := by decide +kernel
theorem example_term : term 2 2 2=1/24 := by decide +kernel
end MathKit.BesselJReference
