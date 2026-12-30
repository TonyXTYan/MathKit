import Std

namespace MathKit.LaplaceResponse
open Lean.Grind

/- Exact rational complex-pair algebra underlying the guarded numerical
   evaluator. This formalises the rational transform expressions, not
   integration of complex-valued functions or floating-point libm. -/
structure C where
  re : Rat
  im : Rat
  deriving Repr

def cOne : C := ⟨1,0⟩
def cMul (a b : C) : C := ⟨a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re⟩
def cScale (k : Rat) (a : C) : C := ⟨k*a.re,k*a.im⟩
def normSq (a : C) : Rat := a.re*a.re+a.im*a.im
def cInv (a : C) : C := ⟨a.re / normSq a, -a.im / normSq a⟩

theorem c_mul_assoc (a b c : C) : cMul (cMul a b) c=cMul a (cMul b c) := by
  unfold cMul
  congr 1 <;> grind

theorem c_mul_comm (a b : C) : cMul a b=cMul b a := by
  unfold cMul
  congr 1 <;> grind

theorem c_mul_one (a : C) : cMul a cOne=a := by
  cases a
  unfold cMul cOne
  congr 1 <;> grind

theorem c_one_mul (a : C) : cMul cOne a=a := by rw [c_mul_comm,c_mul_one]

theorem c_scale_mul (k : Rat) (a b : C) :
    cMul (cScale k a) b=cScale k (cMul a b) := by
  unfold cMul cScale
  congr 1 <;> grind

theorem c_mul_scale (k : Rat) (a b : C) :
    cMul a (cScale k b)=cScale k (cMul a b) := by
  rw [c_mul_comm,c_scale_mul,c_mul_comm b a]

theorem c_inv_correct (a : C) (h : normSq a ≠ 0) : cMul a (cInv a)=cOne := by
  unfold cMul cInv cOne
  congr 1 <;> unfold normSq at * <;> grind

theorem square_nonneg (x : Rat) : 0 ≤ x*x := by
  by_cases h : 0≤x
  · exact Rat.mul_nonneg h h
  · have h' := Rat.mul_nonneg (show 0≤-x by grind) (show 0≤-x by grind)
    grind

theorem square_positive (x : Rat) (h : x≠0) : 0<x*x := by
  by_cases hx : 0<x
  · have hp := Rat.mul_lt_mul_of_pos_right hx hx
    grind
  · have hn : 0< -x := by grind
    have hp := Rat.mul_lt_mul_of_pos_right hn hn
    grind

def shift (a sigma omega : Rat) : C := ⟨sigma-a,omega⟩
def roc (a sigma : Rat) : Prop := a<sigma
def separated (z : C) : Prop := (1/1000000000000000000000000:Rat) ≤ normSq z

theorem roc_nonzero (a sigma omega : Rat) (h : roc a sigma) :
    0 < normSq (shift a sigma omega) := by
  have hr : sigma-a≠0 := by unfold roc at h; grind
  have hs := square_positive (sigma-a) hr
  have hi := square_nonneg omega
  unfold normSq shift
  grind

theorem guard_nonzero (a : C) (h : separated a) : normSq a≠0 := by
  unfold separated at h
  grind

def laplacePolynomial (z : C) : Nat → C
  | 0 => cInv z
  | k+1 => cScale ((k+1:Nat):Rat) (cMul (laplacePolynomial z k) (cInv z))

theorem laplace_polynomial_zero (z : C) (hz : normSq z≠0) :
    cMul z (laplacePolynomial z 0)=cOne := c_inv_correct z hz

theorem laplace_polynomial_recurrence (z : C) (hz : normSq z≠0) (k : Nat) :
    cMul z (laplacePolynomial z (k+1)) = cScale ((k+1:Nat):Rat) (laplacePolynomial z k) := by
  rw [laplacePolynomial,c_mul_scale,← c_mul_assoc,c_mul_comm z,c_mul_assoc,c_inv_correct z hz,c_mul_one]
  -- Commuting the last two factors is justified by exact complex multiplication.

def cPower (z : C) : Nat → C
  | 0 => cOne
  | n+1 => cMul (cPower z n) z

def factorial : Nat → Nat
  | 0 => 1
  | k+1 => (k+1)*factorial k

theorem scale_assoc (k l : Rat) (a : C) : cScale k (cScale l a)=cScale (k*l) a := by
  unfold cScale
  congr 1 <;> grind

theorem polynomial_factorial_form (z : C) (k : Nat) :
    laplacePolynomial z k = cScale (factorial k:Rat) (cPower (cInv z) (k+1)) := by
  induction k with
  | zero =>
    simp [laplacePolynomial,factorial,cPower,c_one_mul,cScale]
  | succ k ih =>
    rw [laplacePolynomial,ih,c_scale_mul,scale_assoc,factorial,Rat.natCast_mul,cPower]
    rfl

def oscDen (d w freq : Rat) := cMul ⟨d,w-freq⟩ ⟨d,w+freq⟩
def oscProduct (d w freq : Rat) := cMul (cInv ⟨d,w-freq⟩) (cInv ⟨d,w+freq⟩)
def laplaceCos (d w freq : Rat) := cMul ⟨d,w⟩ (oscProduct d w freq)
def laplaceSin (d w freq : Rat) := cScale freq (oscProduct d w freq)

theorem oscillator_denominator (d w freq : Rat) :
    oscDen d w freq=⟨d*d-w*w+freq*freq,2*d*w⟩ := by
  unfold oscDen cMul
  congr 1 <;> grind

theorem reciprocal_product (a b : C) (ha : normSq a≠0) (hb : normSq b≠0) :
    cMul (cMul a b) (cMul (cInv a) (cInv b))=cOne := by
  rw [c_mul_assoc,← c_mul_assoc b,c_mul_comm b (cInv a),c_mul_assoc (cInv a),c_inv_correct b hb,c_mul_one,c_inv_correct a ha]

theorem oscillator_product_inverse (d w freq : Rat)
    (ha : normSq ⟨d,w-freq⟩≠0) (hb : normSq ⟨d,w+freq⟩≠0) :
    cMul (oscDen d w freq) (oscProduct d w freq)=cOne :=
  reciprocal_product _ _ ha hb

theorem cosine_transform_equation (d w freq : Rat)
    (ha : normSq ⟨d,w-freq⟩≠0) (hb : normSq ⟨d,w+freq⟩≠0) :
    cMul (oscDen d w freq) (laplaceCos d w freq)=⟨d,w⟩ := by
  unfold laplaceCos
  rw [← c_mul_assoc,c_mul_comm (oscDen d w freq),c_mul_assoc,oscillator_product_inverse d w freq ha hb,c_mul_one]

theorem sine_transform_equation (d w freq : Rat)
    (ha : normSq ⟨d,w-freq⟩≠0) (hb : normSq ⟨d,w+freq⟩≠0) :
    cMul (oscDen d w freq) (laplaceSin d w freq)=⟨freq,0⟩ := by
  unfold laplaceSin
  rw [c_mul_scale,oscillator_product_inverse d w freq ha hb]
  unfold cScale cOne
  congr 1 <;> grind

/- The stable exprel polynomial is exactly the first five Taylor terms.
   These identities concern the real polynomial evaluated in the ports,
   not a proof of platform exp/expm1 rounding. -/
def exprelTaylor (z : Rat) := 1+z*(1/2+z*(1/6+z*(1/24+z/120)))

theorem taylor_polynomial_identity (z : Rat) :
    z*exprelTaylor z=z+z^2/2+z^3/6+z^4/24+z^5/120 := by unfold exprelTaylor; grind

theorem taylor_at_zero : exprelTaylor 0=1 := by unfold exprelTaylor; grind

/- Exponential values ea, eb are supplied. The equal-rate branch models
   t exp(a t), the other branch models the divided difference. -/
def convolutionRef (a b t ea eb : Rat) :=
  if a=b then t*ea else (eb-ea)/(b-a)

theorem convolution_identity (a b t ea eb : Rat) (h : a=b → ea=eb) :
    (b-a)*convolutionRef a b t ea eb=eb-ea := by
  unfold convolutionRef
  split
  · rename_i he
    have he' := h he
    grind
  · grind

theorem convolution_symmetric (a b t ea eb : Rat) (h : a=b → ea=eb) :
    convolutionRef a b t ea eb=convolutionRef b a t eb ea := by
  unfold convolutionRef
  by_cases he : a=b
  · subst b
    have he' := h rfl
    simp [he']
  · have hn : b≠a := Ne.symm he
    simp [he,hn]
    grind

theorem equal_rate_limit (a t ea : Rat) : convolutionRef a a t ea ea=t*ea := by simp [convolutionRef]

/- Factor the higher exponential from the divided difference and use
   a negative argument for exprel. The equality assumes exact exp
   addition law encoded by eb=ea*ez when a is the larger rate. -/
theorem stable_convolution_factor (a b t ea eb ez : Rat) (hab : a≠b) (ht : t≠0) (h : eb=ea*ez) :
    convolutionRef a b t ea eb = t*ea*((ez-1)/((b-a)*t)) := by
  simp [convolutionRef,hab]
  have hz : (b-a)*t≠0 := by grind
  grind

theorem volterra_equivalent_branches (a b lam t ec eb : Rat)
    (h : a+lam=b → ec=eb) :
    eb+lam*convolutionRef (a+lam) b t ec eb =
      ec+(b-a)*convolutionRef (a+lam) b t ec eb := by
  have hc := convolution_identity (a+lam) b t ec eb h
  grind

theorem volterra_derivative_identity (a b lam z eb : Rat) :
    b*eb+lam*((a+lam)*z+eb) = b*eb+lam*(a*z+(eb+lam*z)) := by grind

/- In the transform domain, assuming the actual analytic transform and
   convolution theorems, the response is the solution of the scalar
   resolvent equation. All nonzero denominators stated. -/
def responseTransform (s a b lam : Rat) :=
  1/(s-b)+lam/((s-a-lam)*(s-b))

theorem resolvent_equation (s a b lam : Rat)
    (ha : s-a≠0) (hb : s-b≠0) (hc : s-a-lam≠0) :
    responseTransform s a b lam = 1/(s-b)+(lam/(s-a))*responseTransform s a b lam := by
  unfold responseTransform
  grind

theorem resolvent_closed_form (s a b lam : Rat)
    (hb : s-b≠0) (hc : s-a-lam≠0) :
    responseTransform s a b lam = (s-a)/((s-b)*(s-a-lam)) := by
  unfold responseTransform
  grind

/- Actual one-pass Volterra rectangle recurrence. f_i supplied as
   exp(b i h) in ports. The independent finite weighted sum gives
   z_i = h Σ_{j<i} r^(i-j) y_j. -/
def total (f : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n+1 => total f n+f n

theorem total_scale (r : Rat) (f : Nat → Rat) (n : Nat) :
    total (fun j => r*f j) n=r*total f n := by
  induction n with
  | zero => simp [total]
  | succ n ih => simp [total,ih]; grind

theorem total_congr (f g : Nat → Rat) (n : Nat) (h : ∀ j<n, f j=g j) :
    total f n=total g n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [total,total,ih (fun j hj => h j (by omega)),h n (by omega)]

def causalSum (r h : Rat) (y : Nat → Rat) (n : Nat) :=
  total (fun j => r^(n-j)*h*y j) n

theorem causal_sum_step (r h : Rat) (y : Nat → Rat) (n : Nat) :
    causalSum r h y (n+1)=r*(causalSum r h y n+h*y n) := by
  unfold causalSum
  rw [total]
  have hc : total (fun j => r^(n+1-j)*h*y j) n =
      total (fun j => r*(r^(n-j)*h*y j)) n := by
    apply total_congr
    intro j hj
    rw [show n+1-j=(n-j)+1 by omega,Rat.pow_succ]
    grind
  rw [hc,total_scale,show n+1-n=1 by omega]
  have hr : r^1=r := by rw [show 1=0+1 by omega,Rat.pow_succ]; simp
  rw [hr]
  grind

def gridAux (r h lam : Rat) (f : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n+1 => r*(1+lam*h)*gridAux r h lam f n+(r*h)*f n

def gridY (r h lam : Rat) (f : Nat → Rat) (n : Nat) := f n+lam*gridAux r h lam f n

theorem grid_aux_exact (r h lam : Rat) (f : Nat → Rat) (n : Nat) :
    gridAux r h lam f n=causalSum r h (gridY r h lam f) n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [gridAux,causal_sum_step,← ih]
    unfold gridY
    grind

theorem grid_volterra_equation (r h lam : Rat) (f : Nat → Rat) (n : Nat) :
    gridY r h lam f n=f n+lam*causalSum r h (gridY r h lam f) n := by
  calc
    gridY r h lam f n = f n+lam*gridAux r h lam f n := rfl
    _ = f n+lam*causalSum r h (gridY r h lam f) n := by rw [grid_aux_exact]

def recurrence (q : Rat) (force : Nat → Rat) (z0 : Rat) : Nat → Rat
  | 0 => z0
  | n+1 => q*recurrence q force z0 n+force n

theorem homogeneous_difference (q : Rat) (f : Nat → Rat) (z0 w0 : Rat) (n : Nat) :
    recurrence q f z0 n-recurrence q f w0 n=q^n*(z0-w0) := by
  induction n with
  | zero => simp [recurrence]
  | succ n ih => rw [recurrence,recurrence,Rat.pow_succ]; grind

theorem abs_product (x y : Rat) : (x*y).abs=x.abs*y.abs := by
  by_cases hx : 0≤x <;> by_cases hy : 0≤y
  · rw [Rat.abs_of_nonneg hx,Rat.abs_of_nonneg hy,Rat.abs_of_nonneg (Rat.mul_nonneg hx hy)]
  · rw [Rat.abs_of_nonneg hx,Rat.abs_of_nonpos (by grind : y≤0)]
    have hm := Rat.mul_nonneg hx (show 0≤-y by grind)
    rw [Rat.abs_of_nonpos (by grind : x*y≤0)]
    grind
  · rw [Rat.abs_of_nonpos (by grind : x≤0),Rat.abs_of_nonneg hy]
    have hm := Rat.mul_nonneg (show 0≤-x by grind) hy
    rw [Rat.abs_of_nonpos (by grind : x*y≤0)]
    grind
  · rw [Rat.abs_of_nonpos (by grind : x≤0),Rat.abs_of_nonpos (by grind : y≤0)]
    have hm := Rat.mul_nonneg (show 0≤-x by grind) (show 0≤-y by grind)
    rw [Rat.abs_of_nonneg (by grind : 0≤x*y)]
    grind

theorem abs_power (q : Rat) (n : Nat) : (q^n).abs=q.abs^n := by
  induction n with
  | zero => simp [Rat.abs]; grind
  | succ n ih => rw [Rat.pow_succ,Rat.pow_succ,abs_product,ih]

theorem power_monotone (a b : Rat) (n : Nat) (ha : 0≤a) (hab : a≤b) : a^n≤b^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Rat.pow_succ,Rat.pow_succ]
    have h1 := Rat.mul_le_mul_of_nonneg_right ih ha
    have h2 := Rat.mul_le_mul_of_nonneg_left hab (Rat.pow_nonneg (n:=n) (show 0≤b by grind))
    exact Rat.le_trans h1 h2

theorem recurrence_contraction_bound (q rho : Rat) (f : Nat → Rat) (z0 w0 : Rat) (n : Nat)
    (h : q.abs≤rho) :
    (recurrence q f z0 n-recurrence q f w0 n).abs≤ rho^n*(z0-w0).abs := by
  rw [homogeneous_difference,abs_product,abs_power]
  exact Rat.mul_le_mul_of_nonneg_right (power_monotone q.abs rho n Rat.abs_nonneg h) Rat.abs_nonneg

/- Conditional Taylor remainder: the alternating analytic series gives
   |R|≤|z|^5/720 on [-1e-4,0]. This theorem proves the exact numerical
   bound on the already-established remainder, not the analytic theorem. -/
theorem taylor_remainder_bound (z R : Rat) (hz : z.abs≤1/10000)
    (hR : R.abs≤z.abs^5/720) : R.abs≤1/72000000000000000000000 := by
  have hpow := power_monotone z.abs (1/10000) 5 Rat.abs_nonneg hz
  have hscale := Rat.mul_le_mul_of_nonneg_right hpow (show 0≤(1/720:Rat) by grind)
  have hnum : (1/10000:Rat)^5*(1/720)=1/72000000000000000000000 := by grind
  rw [hnum] at hscale
  grind

theorem grid_solution_unique (r h lam : Rat) (f y : Nat → Rat)
    (hy : ∀ n, y n=f n+lam*causalSum r h y n) : y=gridY r h lam f := by
  funext n
  induction n using Nat.strongRecOn with
  | ind n ih =>
    rw [hy,grid_volterra_equation]
    have he : causalSum r h y n=causalSum r h (gridY r h lam f) n := by
      unfold causalSum
      apply total_congr
      intro j hj
      rw [ih j hj]
    rw [he]

theorem abs_dominates (x : Rat) : x≤x.abs ∧ -x≤x.abs := by unfold Rat.abs; split <;> grind
theorem abs_triangle (x y : Rat) : (x+y).abs≤x.abs+y.abs := by
  have hx := abs_dominates x
  have hy := abs_dominates y
  unfold Rat.abs at ⊢
  split <;> grind

/- Conditional defect accumulation. If each additive forcing perturbation
   is bounded by delta and |q|<=rho, this exact reference bounds its
   propagation. No floating roundoff estimate is assumed. -/
theorem recurrence_defect_bound (q rho delta : Rat) (f g : Nat → Rat) (z0 w0 : Rat) (n : Nat)
    (hq : q.abs≤rho) (hf : ∀ i, (f i-g i).abs≤delta) :
    (recurrence q f z0 n-recurrence q g w0 n).abs≤
      recurrence rho (fun _ => delta) ((z0-w0).abs) n := by
  induction n with
  | zero => exact Rat.le_refl
  | succ n ih =>
    rw [recurrence,recurrence,recurrence]
    have he : q*recurrence q f z0 n+f n-(q*recurrence q g w0 n+g n) =
      q*(recurrence q f z0 n-recurrence q g w0 n)+(f n-g n) := by grind
    rw [he]
    have ht := abs_triangle (q*(recurrence q f z0 n-recurrence q g w0 n)) (f n-g n)
    rw [abs_product] at ht
    have hp := Rat.mul_le_mul_of_nonneg_right hq (Rat.abs_nonneg (x:=recurrence q f z0 n-recurrence q g w0 n))
    have hr : 0≤rho := by have h := Rat.abs_nonneg (x:=q); grind
    have hm := Rat.mul_le_mul_of_nonneg_left ih hr
    have hδ := hf n
    grind

theorem recurrence_bounded (rho delta e0 B : Rat) (n : Nat) (hr : 0≤rho)
    (hinit : e0≤B) (hstep : rho*B+delta≤B) :
    recurrence rho (fun _ => delta) e0 n≤B := by
  induction n with
  | zero => exact hinit
  | succ n ih =>
    rw [recurrence]
    have h := Rat.mul_le_mul_of_nonneg_left ih hr
    grind

theorem contracting_defect_bound (q rho delta : Rat) (f g : Nat → Rat) (z0 w0 : Rat) (n : Nat)
    (hq : q.abs≤rho) (hr : rho<1) (hf : ∀ i, (f i-g i).abs≤delta)
    (hi : (z0-w0).abs≤delta/(1-rho)) :
    (recurrence q f z0 n-recurrence q g w0 n).abs≤delta/(1-rho) := by
  have h1 := recurrence_defect_bound q rho delta f g z0 w0 n hq hf
  have hr0 : 0≤rho := by have h := Rat.abs_nonneg (x:=q); grind
  have hne : 1-rho≠0 := by grind
  have heq : rho*(delta/(1-rho))+delta=delta/(1-rho) := by grind
  have hstep : rho*(delta/(1-rho))+delta≤delta/(1-rho) := by rw [heq]; exact Rat.le_refl
  exact Rat.le_trans h1 (recurrence_bounded rho delta (z0-w0).abs _ n hr0 hi hstep)

theorem norm_mul (a b : C) : normSq (cMul a b)=normSq a*normSq b := by
  unfold normSq cMul
  grind

theorem oscillator_roc_valid (a sigma omega freq : Rat) (h : roc a sigma) :
    0<normSq ⟨sigma-a,omega-freq⟩ ∧ 0<normSq ⟨sigma-a,omega+freq⟩ :=
  ⟨roc_nonzero a sigma (omega-freq) h,roc_nonzero a sigma (omega+freq) h⟩

theorem zero_sine (d w : Rat) : laplaceSin d w 0=⟨0,0⟩ := by
  unfold laplaceSin cScale
  congr 1 <;> grind

theorem zero_cosine (d w : Rat) (h : normSq ⟨d,w⟩≠0) :
    laplaceCos d w 0=cInv ⟨d,w⟩ := by
  unfold laplaceCos oscProduct
  have h1 : (⟨d,w-0⟩ : C)=⟨d,w⟩ := by congr 1 <;> grind
  have h2 : (⟨d,w+0⟩ : C)=⟨d,w⟩ := by congr 1 <;> grind
  rw [h1,h2,← c_mul_assoc,c_inv_correct _ h,c_one_mul]

/- Exact corrective identities. Exponential values and the exprel correction
   remain analytical inputs, not a machine/libm proof. -/
theorem first_order_repeated_factor (a t ea y0 : Rat) :
    y0*ea+convolutionRef a a t ea ea=(y0+t)*ea := by
  rw [equal_rate_limit];grind

theorem first_order_dominant_factor (a b t ea eb y0 : Rat) (h : a≠b) :
    y0*ea+convolutionRef a b t ea eb = ((1+(a-b)*y0)*ea-eb)/(a-b) := by
  simp [convolutionRef,h];grind

theorem first_order_correction_factor (t ea y0 correction cv : Rat)
    (h : cv=t*ea*(1+correction)) :
    y0*ea+cv=ea*((y0+t)+t*correction) := by grind

theorem volterra_correction_factor (t eb lam correction cv : Rat)
    (h : cv=t*eb*(1+correction)) :
    eb+lam*cv=eb*((1+lam*t)+lam*t*correction) := by grind

-- Same discrete weighted-sum solution, not an analytical replacement.
theorem grid_y_step (r h lam : Rat) (f : Nat → Rat) (n : Nat) :
    gridY r h lam f (n+1)=r*(1+lam*h)*gridY r h lam f n+f (n+1)-r*f n := by
  simp only [gridY,gridAux];grind

def gridComplement (r h lam : Rat) (f : Nat → Rat) (n : Nat) :=
  recurrence (r*(1+lam*h)) (fun j => f (j+1)-r*f j) (f 0) n

theorem grid_complement_exact (r h lam : Rat) (f : Nat → Rat) (n : Nat) :
    gridComplement r h lam f n=gridY r h lam f n := by
  induction n with
  | zero => simp [gridComplement,recurrence,gridY,gridAux];grind
  | succ n ih =>
    unfold gridComplement at ih ⊢
    rw [recurrence,ih,grid_y_step]
    grind

theorem grid_exponential_force (r h lam delta : Rat) (f : Nat → Rat) (n : Nat)
    (hf : f (n+1)=r*f n*(1+delta)) :
    gridY r h lam f (n+1)=r*(1+lam*h)*gridY r h lam f n+r*f n*delta := by
  rw [grid_y_step,hf];grind

theorem cosine_component_numerators (d w v : Rat) :
    cMul ⟨d,w⟩ ⟨d*d+v*v-w*w,-2*d*w⟩ =
      ⟨d*(d*d+v*v+w*w),w*(v*v-d*d-w*w)⟩ := by
  unfold cMul;congr 1 <;> grind

theorem sine_component_numerators (d w v : Rat) :
    cScale v ⟨d*d+v*v-w*w,-2*d*w⟩ =
      ⟨v*(d*d+v*v-w*w),-2*v*d*w⟩ := by
  unfold cScale;congr 1 <;> grind

theorem oscillator_norm_factor (d w v : Rat) :
    normSq (oscDen d w v)=normSq ⟨d,w-v⟩ * normSq ⟨d,w+v⟩ := by
  unfold oscDen;rw [norm_mul]

end MathKit.LaplaceResponse
