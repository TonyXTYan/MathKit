import Std

/- Exact sparse term model and coordinate-aligned integral certificates.
   A two-dimensional term is a three-dimensional term with z exponent zero.
   The computational ports use integer coefficient/coordinate bounds and
   omit differentiated zero-exponent terms; exact algebra is proved here. -/
namespace MathKit.Fields
open Lean.Grind
variable {K : Type} [Field K]
attribute [local instance] Semiring.natCast

structure Term (K : Type) where
  c : K
  ex : Nat
  ey : Nat
  ez : Nat

def termValue (t : Term K) (x y z : K) := t.c*x^t.ex*y^t.ey*z^t.ez
def dx (t : Term K) : Term K := ⟨t.c*(Nat.cast t.ex:K), t.ex-1,t.ey,t.ez⟩
def dy (t : Term K) : Term K := ⟨t.c*(Nat.cast t.ey:K), t.ex,t.ey-1,t.ez⟩
def dz (t : Term K) : Term K := ⟨t.c*(Nat.cast t.ez:K), t.ex,t.ey,t.ez-1⟩

def evaluate (p : List (Term K)) (x y z : K) : K :=
  match p with
  | [] => 0
  | t::ts => termValue t x y z + evaluate ts x y z

theorem zero_term (t : Term K) (x y z : K) (h : t.c=0) :
    termValue t x y z=0 := by simp [termValue,h];grind

theorem zero_x_derivative (t : Term K) (x y z : K) (h : t.ex=0) :
    termValue (dx t) x y z=0 := by simp [termValue,dx,h,Semiring.natCast_zero];grind

theorem mixed_xy (t : Term K) : dx (dy t)=dy (dx t) := by
  cases t
  simp [dx,dy]
  grind

theorem mixed_yz (t : Term K) : dy (dz t)=dz (dy t) := by
  cases t
  simp [dy,dz]
  grind

theorem mixed_zx (t : Term K) : dz (dx t)=dx (dz t) := by
  cases t
  simp [dz,dx]
  grind

theorem mixed_xy_list (p : List (Term K)) :
    (p.map dy).map dx=(p.map dx).map dy := by
  induction p with
  | nil => rfl
  | cons t ts ih => simp [mixed_xy,ih]

theorem mixed_yz_list (p : List (Term K)) :
    (p.map dz).map dy=(p.map dy).map dz := by
  induction p with
  | nil => rfl
  | cons t ts ih => simp [mixed_yz,ih]

theorem mixed_zx_list (p : List (Term K)) :
    (p.map dx).map dz=(p.map dz).map dx := by
  induction p with
  | nil => rfl
  | cons t ts ih => simp [mixed_zx,ih]

def gradient (p : List (Term K)) (x y z : K) : K × K × K :=
    (evaluate (p.map dx) x y z,evaluate (p.map dy) x y z,evaluate (p.map dz) x y z)

def hessianXY (p : List (Term K)) (x y z : K) :=
    evaluate ((p.map dx).map dy) x y z

theorem hessian_xy_symmetry (p : List (Term K)) (x y z : K) :
    hessianXY p x y z = evaluate ((p.map dy).map dx) x y z := by
  unfold hessianXY
  rw [mixed_xy_list]

-- Finite-difference factor of a power, evaluated recursively without division.
def powerDifference (a b : K) : Nat → K
  | 0 => 0
  | n+1 => b^n+a*powerDifference a b n

theorem power_difference (a b : K) (n : Nat) :
    b^n-a^n=(b-a)*powerDifference a b n := by
  induction n with
  | zero => simp [powerDifference,Semiring.pow_zero];grind
  | succ n ih =>
    rw [Semiring.pow_succ,Semiring.pow_succ,powerDifference]
    grind

theorem power_diagonal (a : K) (n : Nat) :
    powerDifference a a n=(Nat.cast n:K)*a^(n-1) := by
  induction n with
  | zero => simp [powerDifference,Semiring.natCast_zero];grind
  | succ n ih =>
    rw [powerDifference,ih,Semiring.natCast_succ]
    cases n with
    | zero => simp [Semiring.natCast_zero,Semiring.pow_zero];grind
    | succ n =>
      rw [show n+1-1=n by omega,show n+1+1-1=n+1 by omega,Semiring.pow_succ a n]
      grind

def factorX (t : Term K) (x w y z : K) := t.c*powerDifference x w t.ex*y^t.ey*z^t.ez
def factorY (t : Term K) (x y w z : K) := t.c*x^t.ex*powerDifference y w t.ey*z^t.ez
def factorZ (t : Term K) (x y z w : K) := t.c*x^t.ex*y^t.ey*powerDifference z w t.ez

theorem term_dx_difference (t : Term K) (x w y z : K) :
    termValue t w y z-termValue t x y z=(w-x)*factorX t x w y z := by
  unfold termValue factorX
  have h := power_difference x w t.ex
  grind

theorem term_dy_difference (t : Term K) (x y w z : K) :
    termValue t x w z-termValue t x y z=(w-y)*factorY t x y w z := by
  unfold termValue factorY
  have h := power_difference y w t.ey
  grind

theorem term_dz_difference (t : Term K) (x y z w : K) :
    termValue t x y w-termValue t x y z=(w-z)*factorZ t x y z w := by
  unfold termValue factorZ
  have h := power_difference z w t.ez
  grind

theorem factor_x_diagonal (t : Term K) (x y z : K) :
    factorX t x x y z=termValue (dx t) x y z := by
  simp [factorX,termValue,dx,power_diagonal];grind

theorem factor_y_diagonal (t : Term K) (x y z : K) :
    factorY t x y y z=termValue (dy t) x y z := by
  simp [factorY,termValue,dy,power_diagonal];grind

theorem factor_z_diagonal (t : Term K) (x y z : K) :
    factorZ t x y z z=termValue (dz t) x y z := by
  simp [factorZ,termValue,dz,power_diagonal];grind

/-- Along a straight direction, telescope coordinate changes. At h=0 the
    finite-difference factor is exactly the gradient dotted with displacement. -/
def directionalFactor (t : Term K) (x y z u v w h : K) : K :=
    u*factorX t x (x+h*u) (y+h*v) (z+h*w) +
    v*factorY t x y (y+h*v) (z+h*w) +
    w*factorZ t x y z (z+h*w)

theorem directional_term (t : Term K) (x y z u v w h : K) :
    termValue t (x+h*u) (y+h*v) (z+h*w)-termValue t x y z =
      h*directionalFactor t x y z u v w h := by
  have hx := term_dx_difference t x (x+h*u) (y+h*v) (z+h*w)
  have hy := term_dy_difference t x y (y+h*v) (z+h*w)
  have hz := term_dz_difference t x y z (z+h*w)
  unfold directionalFactor
  grind

theorem directional_diagonal (t : Term K) (x y z u v w : K) :
    directionalFactor t x y z u v w 0 =
      u*termValue (dx t) x y z + v*termValue (dy t) x y z + w*termValue (dz t) x y z := by
  unfold directionalFactor
  rw [show x+0*u=x by grind,show y+0*v=y by grind,show z+0*w=z by grind,
      factor_x_diagonal,factor_y_diagonal,factor_z_diagonal]

def directionalSum (p : List (Term K)) (x y z u v w h : K) : K :=
  match p with
  | [] => 0
  | t::ts => directionalFactor t x y z u v w h+directionalSum ts x y z u v w h

theorem directional_polynomial (p : List (Term K)) (x y z u v w h : K) :
    evaluate p (x+h*u) (y+h*v) (z+h*w)-evaluate p x y z =
      h*directionalSum p x y z u v w h := by
  induction p with
  | nil => simp [evaluate,directionalSum];grind
  | cons t ts ih =>
    simp only [evaluate,directionalSum]
    have ht := directional_term t x y z u v w h
    grind

theorem directional_gradient (p : List (Term K)) (x y z u v w : K) :
    directionalSum p x y z u v w 0 =
      u*(gradient p x y z).1 + v*(gradient p x y z).2.1 + w*(gradient p x y z).2.2 := by
  induction p with
  | nil => simp [directionalSum,gradient,evaluate];grind
  | cons t ts ih =>
    simp only [directionalSum,directional_diagonal,gradient,List.map_cons,evaluate]
    simp only [gradient] at ih
    grind

/-- Exact chain rule for a two-dimensional affine map composed with another
    affine map (the 2×2 Jacobian product). -/
theorem affine_chain (a b c d e f g h x y : K) :
    (a*(e*x+f*y)+b*(g*x+h*y),c*(e*x+f*y)+d*(g*x+h*y)) =
      ((a*e+b*g)*x+(a*f+b*h)*y,(c*e+d*g)*x+(c*f+d*h)*y) := by
  apply Prod.ext <;> simp <;> grind

-- Coordinate moments: integral of x^n over a,b.
def moment (a b : K) (n : Nat) := (b^(n+1)-a^(n+1))/(Nat.cast (n+1):K)
def scaledMoment (a b : K) (n : Nat) :=
    (b^(n+1)-a^(n+1))*(Nat.cast (60/(n+1)):K)

theorem moment_scale [IsCharP K 0] (a b : K) (n : Nat) (bound : n≤4) :
    scaledMoment a b n = (60:K)*moment a b n := by
  have cases : n=0∨n=1∨n=2∨n=3∨n=4 := by omega
  rcases cases with rfl|rfl|rfl|rfl|rfl <;>
    simp [scaledMoment,moment] <;> grind

theorem derivative_moment [IsCharP K 0] (a b : K) (n : Nat) :
    (Nat.cast n:K)*moment a b (n-1) = b^n-a^n := by
  cases n with
  | zero => simp [Semiring.natCast_zero,Semiring.pow_zero];grind
  | succ n =>
    unfold moment
    rw [show n+1-1=n by omega]
    have nz : (Nat.cast (n+1):K)≠0 := by
      intro h
      have h' := (IsCharP.natCast_eq_zero_iff (α:=K) 0 (n+1)).mp h
      simp at h' 
    grind

def boxTerm (t : Term K) (ax bx ay byy az bz : K) :=
    t.c*moment ax bx t.ex*moment ay byy t.ey*moment az bz t.ez

def faceX (t : Term K) (x ay byy az bz : K) :=
    t.c*x^t.ex*moment ay byy t.ey*moment az bz t.ez

def faceY (t : Term K) (ax bx y az bz : K) :=
    t.c*moment ax bx t.ex*y^t.ey*moment az bz t.ez

def faceZ (t : Term K) (ax bx ay byy z : K) :=
    t.c*moment ax bx t.ex*moment ay byy t.ey*z^t.ez

theorem box_dx [IsCharP K 0] (t : Term K) (ax bx ay byy az bz : K) :
    boxTerm (dx t) ax bx ay byy az bz = faceX t bx ay byy az bz-faceX t ax ay byy az bz := by
  unfold boxTerm dx faceX
  have h := derivative_moment ax bx t.ex
  grind

theorem box_dy [IsCharP K 0] (t : Term K) (ax bx ay byy az bz : K) :
    boxTerm (dy t) ax bx ay byy az bz = faceY t ax bx byy az bz-faceY t ax bx ay az bz := by
  unfold boxTerm dy faceY
  have h := derivative_moment ay byy t.ey
  grind

theorem box_dz [IsCharP K 0] (t : Term K) (ax bx ay byy az bz : K) :
    boxTerm (dz t) ax bx ay byy az bz = faceZ t ax bx ay byy bz-faceZ t ax bx ay byy az := by
  unfold boxTerm dz faceZ
  have h := derivative_moment az bz t.ez
  grind

-- Surface in the xy plane at a fixed z, with normal +z.
def surfaceXY (t : Term K) (ax bx ay byy z : K) :=
    t.c*moment ax bx t.ex*moment ay byy t.ey*z^t.ez
def lineX (t : Term K) (ax bx y z : K) := t.c*moment ax bx t.ex*y^t.ey*z^t.ez
def lineY (t : Term K) (x ay byy z : K) := t.c*x^t.ex*moment ay byy t.ey*z^t.ez

theorem surface_dx [IsCharP K 0] (t : Term K) (ax bx ay byy z : K) :
    surfaceXY (dx t) ax bx ay byy z = lineY t bx ay byy z-lineY t ax ay byy z := by
  unfold surfaceXY dx lineY
  have h := derivative_moment ax bx t.ex
  grind

theorem surface_dy [IsCharP K 0] (t : Term K) (ax bx ay byy z : K) :
    surfaceXY (dy t) ax bx ay byy z = lineX t ax bx byy z-lineX t ax bx ay z := by
  unfold surfaceXY dy lineX
  have h := derivative_moment ay byy t.ey
  grind

def sumTerms (f : Term K → K) : List (Term K) → K
  | [] => 0
  | t::ts => f t+sumTerms f ts

theorem sum_sub (f g : Term K → K) (p : List (Term K)) :
    sumTerms (fun t => f t-g t) p=sumTerms f p-sumTerms g p := by
  induction p with
  | nil => simp [sumTerms];grind
  | cons t ts ih => simp only [sumTerms,ih];grind

theorem sum_map (f : Term K → K) (g : Term K → Term K) (p : List (Term K)) :
    sumTerms f (p.map g)=sumTerms (fun t => f (g t)) p := by
  induction p with
  | nil => rfl
  | cons t ts ih => simp [sumTerms,ih]

theorem box_x_fundamental [IsCharP K 0] (p : List (Term K)) (ax bx ay byy az bz : K) :
    sumTerms (fun t => boxTerm t ax bx ay byy az bz) (p.map dx) =
      sumTerms (fun t => faceX t bx ay byy az bz) p -
      sumTerms (fun t => faceX t ax ay byy az bz) p := by
  rw [sum_map,← sum_sub]
  congr 1
  funext t
  exact box_dx t ax bx ay byy az bz

theorem box_y_fundamental [IsCharP K 0] (p : List (Term K)) (ax bx ay byy az bz : K) :
    sumTerms (fun t => boxTerm t ax bx ay byy az bz) (p.map dy) =
      sumTerms (fun t => faceY t ax bx byy az bz) p -
      sumTerms (fun t => faceY t ax bx ay az bz) p := by
  rw [sum_map,← sum_sub]
  congr 1
  funext t
  exact box_dy t ax bx ay byy az bz

theorem box_z_fundamental [IsCharP K 0] (p : List (Term K)) (ax bx ay byy az bz : K) :
    sumTerms (fun t => boxTerm t ax bx ay byy az bz) (p.map dz) =
      sumTerms (fun t => faceZ t ax bx ay byy bz) p -
      sumTerms (fun t => faceZ t ax bx ay byy az) p := by
  rw [sum_map,← sum_sub]
  congr 1
  funext t
  exact box_dz t ax bx ay byy az bz

theorem surface_x_fundamental [IsCharP K 0] (p : List (Term K)) (ax bx ay byy z : K) :
    sumTerms (fun t => surfaceXY t ax bx ay byy z) (p.map dx) =
      sumTerms (fun t => lineY t bx ay byy z) p -
      sumTerms (fun t => lineY t ax ay byy z) p := by
  rw [sum_map,← sum_sub]
  congr 1
  funext t
  exact surface_dx t ax bx ay byy z

theorem surface_y_fundamental [IsCharP K 0] (p : List (Term K)) (ax bx ay byy z : K) :
    sumTerms (fun t => surfaceXY t ax bx ay byy z) (p.map dy) =
      sumTerms (fun t => lineX t ax bx byy z) p -
      sumTerms (fun t => lineX t ax bx ay z) p := by
  rw [sum_map,← sum_sub]
  congr 1
  funext t
  exact surface_dy t ax bx ay byy z

theorem stokes_rectangle [IsCharP K 0] (p q : List (Term K)) (ax bx ay byy z o : K) :
    o*(sumTerms (fun t => lineX t ax bx ay z) p+
       sumTerms (fun t => lineY t bx ay byy z) q-
       sumTerms (fun t => lineX t ax bx byy z) p-
       sumTerms (fun t => lineY t ax ay byy z) q) =
    o*(sumTerms (fun t => surfaceXY t ax bx ay byy z) (q.map dx)-
       sumTerms (fun t => surfaceXY t ax bx ay byy z) (p.map dy)) := by
  rw [surface_x_fundamental,surface_y_fundamental]
  grind

theorem green_flux [IsCharP K 0] (p q : List (Term K)) (ax bx ay byy z o : K) :
    o*(-sumTerms (fun t => lineX t ax bx ay z) q+
       sumTerms (fun t => lineY t bx ay byy z) p+
       sumTerms (fun t => lineX t ax bx byy z) q-
       sumTerms (fun t => lineY t ax ay byy z) p) =
    o*(sumTerms (fun t => surfaceXY t ax bx ay byy z) (p.map dx)+
       sumTerms (fun t => surfaceXY t ax bx ay byy z) (q.map dy)) := by
  rw [surface_x_fundamental,surface_y_fundamental]
  grind

theorem box_divergence [IsCharP K 0] (p q r : List (Term K)) (ax bx ay byy az bz o : K) :
    o*(-sumTerms (fun t => faceX t ax ay byy az bz) p+
       sumTerms (fun t => faceX t bx ay byy az bz) p-
       sumTerms (fun t => faceY t ax bx ay az bz) q+
       sumTerms (fun t => faceY t ax bx byy az bz) q-
       sumTerms (fun t => faceZ t ax bx ay byy az) r+
       sumTerms (fun t => faceZ t ax bx ay byy bz) r) =
    o*(sumTerms (fun t => boxTerm t ax bx ay byy az bz) (p.map dx)+
       sumTerms (fun t => boxTerm t ax bx ay byy az bz) (q.map dy)+
       sumTerms (fun t => boxTerm t ax bx ay byy az bz) (r.map dz)) := by
  rw [box_x_fundamental,box_y_fundamental,box_z_fundamental]
  grind

theorem orientation_flip (x : K) : (-1:K)*x= -((1:K)*x) := by grind

/-- Fixed common denominator in the reference ports. Inactive dimensions
    contribute a factor 60, so every 1/2/3-dimensional tensor sum uses 60³. -/
theorem tensor_scale_three [IsCharP K 0] (t : Term K) (ax bx ay byy az bz : K)
    (hx : t.ex≤4) (hy : t.ey≤4) (hz : t.ez≤4) :
    t.c*scaledMoment ax bx t.ex*scaledMoment ay byy t.ey*scaledMoment az bz t.ez =
      (216000:K)*boxTerm t ax bx ay byy az bz := by
  rw [moment_scale ax bx t.ex hx,moment_scale ay byy t.ey hy,moment_scale az bz t.ez hz]
  unfold boxTerm
  grind

theorem tensor_scale_two [IsCharP K 0] (t : Term K) (ax bx ay byy z : K)
    (hx : t.ex≤4) (hy : t.ey≤4) :
    t.c*(60:K)*scaledMoment ax bx t.ex*scaledMoment ay byy t.ey*z^t.ez =
      (216000:K)*surfaceXY t ax bx ay byy z := by
  rw [moment_scale ax bx t.ex hx,moment_scale ay byy t.ey hy]
  unfold surfaceXY
  grind

theorem tensor_scale_one [IsCharP K 0] (t : Term K) (ax bx y z : K) (hx : t.ex≤4) :
    t.c*(3600:K)*scaledMoment ax bx t.ex*y^t.ey*z^t.ez =
      (216000:K)*lineX t ax bx y z := by
  rw [moment_scale ax bx t.ex hx]
  unfold lineX
  grind

-- Dropping zero-exponent terms in the computational partial derivative
-- is equivalent to this exact mapped-zero representation.
theorem filtered_sum (f : Term K → K) (g : Term K → Term K) (keep : Term K → Bool)
    (p : List (Term K)) (zero : ∀ t, keep t=false → f (g t)=0) :
    sumTerms f ((p.filter keep).map g)=sumTerms f (p.map g) := by
  induction p with
  | nil => rfl
  | cons t ts ih =>
    cases h : keep t with
    | false =>
      simp [h,sumTerms,ih,zero t h]
      grind
    | true =>
      simp [h,sumTerms,ih]

theorem filtered_eval_dx (p : List (Term K)) (x y z : K) :
    sumTerms (fun t => termValue t x y z) ((p.filter (fun t => decide (0<t.ex))).map dx) =
    sumTerms (fun t => termValue t x y z) (p.map dx) := by
  apply filtered_sum
  intro t h
  have hz : t.ex=0 := by simp at h;omega
  exact zero_x_derivative t x y z hz

theorem filtered_box_dx (p : List (Term K)) (ax bx ay byy az bz : K) :
    sumTerms (fun t => boxTerm t ax bx ay byy az bz) ((p.filter (fun t => decide (0<t.ex))).map dx) =
    sumTerms (fun t => boxTerm t ax bx ay byy az bz) (p.map dx) := by
  apply filtered_sum
  intro t h
  have hz : t.ex=0 := by simp at h;omega
  simp [boxTerm,dx,hz,Semiring.natCast_zero]
  grind

-- Cyclic coordinate permutations preserve the tensor product and
-- translate the xy-plane Stokes identity to the other two normals.
def cycle (t : Term K) : Term K := ⟨t.c,t.ey,t.ez,t.ex⟩

theorem cycle_eval (t : Term K) (x y z : K) :
    termValue (cycle t) y z x=termValue t x y z := by
  simp [cycle,termValue];grind

theorem cycle_dx (t : Term K) : dx (cycle t)=cycle (dy t) := by rfl
theorem cycle_dy (t : Term K) : dy (cycle t)=cycle (dz t) := by rfl
theorem cycle_dz (t : Term K) : dz (cycle t)=cycle (dx t) := by rfl

omit [Field K] in
theorem cycle_three (t : Term K) : cycle (cycle (cycle t))=t := by cases t;rfl

theorem cycle_surface (t : Term K) (ay byy az bz x : K) :
    surfaceXY (cycle t) ay byy az bz x =
      t.c*x^t.ex*moment ay byy t.ey*moment az bz t.ez := by
  simp [surfaceXY,cycle];grind

theorem curl_gradient (p : List (Term K)) (x y z : K) :
    (evaluate ((p.map dz).map dy) x y z-evaluate ((p.map dy).map dz) x y z,
     evaluate ((p.map dx).map dz) x y z-evaluate ((p.map dz).map dx) x y z,
     evaluate ((p.map dy).map dx) x y z-evaluate ((p.map dx).map dy) x y z) =
      (0,0,0) := by
  rw [mixed_yz_list,mixed_zx_list,mixed_xy_list]
  simp <;> grind

theorem divergence_curl (p q r : List (Term K)) (x y z : K) :
    evaluate ((r.map dy).map dx) x y z-evaluate ((q.map dz).map dx) x y z+
    evaluate ((p.map dz).map dy) x y z-evaluate ((r.map dx).map dy) x y z+
    evaluate ((q.map dx).map dz) x y z-evaluate ((p.map dy).map dz) x y z=0 := by
  rw [mixed_xy_list,mixed_yz_list,mixed_zx_list]
  grind

/-- Field Jacobian rows are the component gradients; differentiating
    along a common displacement gives the matrix-vector row products. -/
def jacobian (f : List (List (Term K))) (x y z : K) :=
    f.map (fun p => gradient p x y z)

theorem jacobian_action (f : List (List (Term K))) (x y z u v w : K) :
    f.map (fun p => directionalSum p x y z u v w 0) =
      (jacobian f x y z).map (fun g => u*g.1+v*g.2.1+w*g.2.2) := by
  induction f with
  | nil => rfl
  | cons p ps ih =>
    simp [jacobian,directional_gradient]

/-- Explicit stationary saddle counterexample: a vanishing gradient is not
    sufficient for a minimum or maximum. -/
def saddle : List (Term Rat) := [⟨1,2,0,0⟩,⟨-1,0,2,0⟩]

theorem saddle_stationary : gradient saddle 0 0 0=(0,0,0) := by
  simp [saddle,gradient,evaluate,termValue,dx,dy,dz] <;> grind

theorem saddle_both_signs :
    evaluate saddle 1 0 0=1 ∧ evaluate saddle 0 1 0= -1 := by
  simp [saddle,evaluate,termValue] <;> grind

-- Numerical integer-capacity inequalities for the explicit validated limits.
-- These are not a general proof about compiled i128 code.
theorem determinant_capacity : (6:Nat)*(64*1000*4*100^3)^3 < 2^127 := by decide

theorem tensor_capacity : (3:Nat)*64*4000*8*216000*100^7 < 2^127 := by decide

end MathKit.Fields
