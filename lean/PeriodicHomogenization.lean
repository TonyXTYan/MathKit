import Std
namespace MathKit.PeriodicHomogenization
open Lean.Grind

def absR (x : Rat) := if x<0 then -x else x

theorem abs_nonnegative (x : Rat) : 0≤absR x := by unfold absR;split <;> grind
theorem abs_bounds (x b : Rat) : absR x≤b ↔ -b≤x ∧ x≤b := by unfold absR;split <;> grind
theorem triangle (x y : Rat) : absR (x+y)≤absR x+absR y := by
 have hx : -absR x≤x ∧ x≤absR x := (abs_bounds x (absR x)).1 (by grind)
 have hy : -absR y≤y ∧ y≤absR y := (abs_bounds y (absR y)).1 (by grind)
 apply (abs_bounds _ _).2;grind
theorem abs_mul (x y : Rat) : absR (x*y)=absR x*absR y := by
 by_cases hx : x<0 <;> by_cases hy : y<0
 · have hn : 0≤-x := by grind
   have hm : 0≤-y := by grind
   have hp:=Rat.mul_nonneg hn hm
   have hz : ¬x*y<0 := by grind
   simp [absR,hx,hy,hz];grind
 · have hn : 0≤y := by grind
   have hp : 0≤-x := by grind
   have hm := Rat.mul_nonneg hp hn
   by_cases hz : x*y<0 <;> simp [absR,hx,hy,hz] <;> grind
 · have hn : 0≤x := by grind
   have hp : 0≤-y := by grind
   have hm := Rat.mul_nonneg hn hp
   by_cases hz : x*y<0 <;> simp [absR,hx,hy,hz] <;> grind
 · have hn : 0≤x := by grind
   have hm : 0≤y := by grind
   have hp:=Rat.mul_nonneg hn hm
   have hz : ¬x*y<0 := by grind
   simp [absR,hx,hy,hz]

theorem abs_product_bound (x y b : Rat) (h : absR y≤b) : absR (x*y)≤absR x*b := by
 rw [abs_mul];exact Rat.mul_le_mul_of_nonneg_left h (abs_nonnegative x)

structure Layer where
 width : Rat
 reciprocal : Rat
structure State where
 x : Rat
 resistance : Rat
 moment : Rat

def step (s : State) (a : Layer) : State :=
 let t:=s.x+a.width
 ⟨t,s.resistance+a.reciprocal*(t-s.x),s.moment+a.reciprocal*(t*t-s.x*s.x)/2⟩

def integrate : List Layer → State → State
 | [],s=>s
 | a::l,s=>integrate l (step s a)

def zero : State := ⟨0,0,0⟩

theorem step_resistance (s : State) (a : Layer) :
 (step s a).resistance=s.resistance+a.reciprocal*a.width := by simp [step];grind

theorem half_width_split (s : State) (a : Layer) :
 step (step s ⟨a.width/2,a.reciprocal⟩) ⟨a.width/2,a.reciprocal⟩=step s a := by
 cases s;cases a;simp [step];congr 1 <;> grind

theorem integrate_nil (s : State) : integrate [] s=s := rfl
theorem integrate_cons (a : Layer) (l : List Layer) (s : State) :
 integrate (a::l) s=integrate l (step s a) := rfl

def widthSum : List Layer→Rat
 | []=>0
 | a::l=>a.width+widthSum l
def resistanceSum : List Layer→Rat
 | []=>0
 | a::l=>a.reciprocal*a.width+resistanceSum l

theorem resistance_bridge (l : List Layer) (s : State) :
 (integrate l s).resistance=s.resistance+resistanceSum l := by
 induction l generalizing s with
 | nil=>simp [integrate,resistanceSum];grind
 | cons a l ih=>rw [integrate_cons,ih,step_resistance];simp [resistanceSum];grind

theorem width_bridge (l : List Layer) (s : State) :
 (integrate l s).x=s.x+widthSum l := by
 induction l generalizing s with
 | nil=>simp [integrate,widthSum];grind
 | cons a l ih=>rw [integrate_cons,ih];simp [step,widthSum];grind

def repeatResistance (r : Rat) : Nat→Rat
 | 0=>0
 | n+1=>repeatResistance r n+r
theorem repeat_resistance_exact (r : Rat) (n : Nat) :
 repeatResistance r n=(n:Rat)*r := by
 induction n with
 | zero=>simp [repeatResistance]
 | succ n ih=>simp only [repeatResistance,ih];grind

def fluxInitial (delta f r m : Rat) := (delta+f*m)/r
def flux (q f x : Rat) := q-f*x
def solution (u0 q f : Rat) (s : State) := u0+q*s.resistance-f*s.moment

theorem boundary_exact (u0 u1 f r m : Rat) (h : r≠0) :
 solution u0 (fluxInitial (u1-u0) f r m) f ⟨1,r,m⟩=u1 := by
 unfold solution fluxInitial;grind

theorem left_boundary (u0 q f : Rat) : solution u0 q f zero=u0 := by unfold solution zero;grind

theorem layer_flux_balance (q f : Rat) (s : State) (a : Layer) :
 flux q f (step s a).x-flux q f s.x= -f*a.width := by unfold flux step;grind

theorem layer_solution_increment (u0 q f : Rat) (s : State) (a : Layer) :
 solution u0 q f (step s a)-solution u0 q f s =
 a.reciprocal*a.width*(q-f*(s.x+a.width/2)) := by unfold solution step;grind

def gradient (q f x reciprocal : Rat) := reciprocal*flux q f x

theorem interface_flux_recovery (q f x reciprocal : Rat) (h : reciprocal≠0) :
 gradient q f x reciprocal/reciprocal=flux q f x := by unfold gradient;grind

theorem flux_interface_continuous (q f x a b : Rat) (ha : a≠0) (hb : b≠0) :
 gradient q f x a/a=gradient q f x b/b := by rw [interface_flux_recovery q f x a ha,interface_flux_recovery q f x b hb]

def effectiveConductivity (r : Rat) := 1/r

theorem harmonic_effective (r : Rat) (h : r≠0) : effectiveConductivity r*r=1 := by unfold effectiveConductivity;grind

theorem repeated_harmonic (r : Rat) (n : Nat) (_h : r≠0) (hn : n>0) :
 effectiveConductivity (repeatResistance r n/(n:Rat))=effectiveConductivity r := by
 rw [repeat_resistance_exact]
 have hn0 : (n:Rat)≠0 := by
   have hn1 : (0:Rat)<(n:Rat) := by exact_mod_cast hn
   grind
 unfold effectiveConductivity;grind

/- Primitive of reciprocal contrast: each term's magnitude ≤contrast times layer width. -/
def contrastPrimitive (mean : Rat) (l : List Layer) : Rat :=
 resistanceSum l-mean*widthSum l

theorem primitive_cons (mean : Rat) (a : Layer) (l : List Layer) :
 contrastPrimitive mean (a::l)=(a.reciprocal-mean)*a.width+contrastPrimitive mean l := by
 unfold contrastPrimitive; simp [widthSum,resistanceSum];grind

theorem primitive_bound (mean contrast : Rat) (l : List Layer)
 (h : ∀ a∈l,0≤a.width ∧ absR (a.reciprocal-mean)≤contrast) :
 absR (contrastPrimitive mean l)≤contrast*widthSum l := by
 induction l with
 | nil=>simp [contrastPrimitive,resistanceSum,widthSum,absR];grind
 | cons a l ih=>
   have ha:=h a (by simp)
   have hl:=ih (fun b hb=>h b (by simp [hb]))
   have habs : absR a.width=a.width := by unfold absR;split <;> grind
   have hprod := Rat.mul_le_mul_of_nonneg_right ha.2 ha.1
   have htri:=triangle ((a.reciprocal-mean)*a.width) (contrastPrimitive mean l)
   rw [abs_mul,habs] at htri
   rw [primitive_cons];simp [widthSum];grind

/- Exact algebraic error identity, given R=Rbar*x+e, M=Rbar*x²/2+em.
   The analytic integration-by-parts bounds on e and em are explicitly
   hypotheses of the following finite algebra theorem. -/
theorem solution_error_identity (u0 q qe f rb x e em : Rat) :
 solution u0 q f ⟨x,rb*x+e,rb*x*x/2+em⟩-
 solution u0 qe f ⟨x,rb*x,rb*x*x/2⟩=q*e-f*em+(q-qe)*rb*x := by unfold solution;grind

theorem twice_bound (x b : Rat) (h : absR x≤b) : absR (2*x)≤2*b := by
 rw [abs_mul];have h2 : absR 2=2 := by decide +kernel
 rw [h2];exact Rat.mul_le_mul_of_nonneg_left h (by decide)

theorem uniform_error_bound (q f e em fluxTerm b : Rat)
 (he : absR e≤b) (hm : absR em≤2*b) (hf : absR fluxTerm≤absR f*b) :
 absR (q*e-f*em+fluxTerm)≤(absR q+3*absR f)*b := by
 have h1:=abs_product_bound q e b he
 have h2:=abs_product_bound f em (2*b) hm
 have h3:=triangle (q*e) (-(f*em))
 have h4:=triangle (q*e-f*em) fluxTerm
 have hn : absR (-(f*em))=absR (f*em) := by unfold absR;split <;> split <;> grind
 rw [hn] at h3
 grind

def primitiveMoment (x e integratedE : Rat) := x*e-integratedE

theorem moment_bound (x e integratedE b : Rat) (hx : 0≤x ∧ x≤1)
 (he : absR e≤b) (hi : absR integratedE≤b) :
 absR (primitiveMoment x e integratedE)≤2*b := by
 have hp:=abs_product_bound x e b he
 have hax : absR x=x := by unfold absR;split <;> grind
 rw [hax] at hp
 have hb : 0≤b := by have h0:=abs_nonnegative e;grind
 have hxb : x*b≤b := by
   have h:=Rat.mul_le_mul_of_nonneg_right hx.2 hb
   grind
 have ht:=triangle (x*e) (-integratedE)
 have hn : absR (-integratedE)=absR integratedE := by unfold absR;split <;> split <;> grind
 rw [hn] at ht
 unfold primitiveMoment;grind

theorem flux_difference (delta f rb m : Rat) (hr : rb≠0) :
 (fluxInitial delta f rb (rb/2+m)-fluxInitial delta f rb (rb/2))*rb=f*m := by
 unfold fluxInitial;grind

def sampleCount (n phases : Nat) := 2*n*phases+1
theorem bounded_sample_count (n phases : Nat) (hn : n≤64) (hp : phases≤3) :
 sampleCount n phases≤385 := by unfold sampleCount;rw [Nat.mul_assoc];have h:=Nat.mul_le_mul hn hp;omega
end MathKit.PeriodicHomogenization
