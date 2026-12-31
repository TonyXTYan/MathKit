import Std
namespace MathKit.LanczosExponential
open Lean.Grind
def total (f : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n+1 => total f n+f n
theorem total_add (f g : Nat → Rat) (n : Nat) : total (fun i => f i+g i) n=total f n+total g n := by
  induction n with
  | zero => simp [total] <;> grind
  | succ n ih => simp [total,ih]; grind
theorem total_sub (f g : Nat → Rat) (n : Nat) : total (fun i => f i-g i) n=total f n-total g n := by
  induction n with
  | zero => simp [total] <;> grind
  | succ n ih => simp [total,ih]; grind
theorem total_scale (k : Rat) (f : Nat → Rat) (n : Nat) : total (fun i => k*f i) n=k*total f n := by
  induction n with
  | zero => simp [total] <;> grind
  | succ n ih => simp [total,ih]; grind
theorem total_le (f g : Nat → Rat) (n : Nat) (h : ∀ i<n,f i≤g i) : total f n≤total g n := by
  induction n with
  | zero => simp [total] <;> grind
  | succ n ih =>
    rw [total,total]
    have hl := ih (fun i hi => h i (by omega))
    have hn := h n (by omega)
    grind
theorem total_shift (f : Nat → Rat) (n : Nat) :
    total f (n+1)=f 0+total (fun i => f (i+1)) n := by
  induction n with
  | zero => simp [total] <;> grind
  | succ n ih => rw [total,ih,total]; grind
theorem total_congr (f g : Nat → Rat) (n : Nat) (h : ∀ i<n,f i=g i) :
    total f n=total g n := by
  induction n with
  | zero => rfl
  | succ n ih => rw [total,total,ih (fun i hi=>h i (by omega)),h n (by omega)]
theorem total_zero (n : Nat) : total (fun _=>0) n=0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [total,ih] <;> grind
theorem total_swap (f : Nat → Nat → Rat) (n m : Nat) :
    total (fun i=>total (f i) m) n=total (fun j=>total (fun i=>f i j) n) m := by
  induction n with
  | zero => simp [total,total_zero]
  | succ n ih =>
    rw [total,ih]
    have he : (fun j=>total (fun i=>f i j) (n+1))=(fun j=>total (fun i=>f i j) n+f n j) := by funext j; rfl
    rw [he,total_add]
theorem abs_add_le (a b : Rat) : (a+b).abs≤a.abs+b.abs := by
  by_cases ha : 0≤a <;> by_cases hb : 0≤b <;> by_cases hc : 0≤a+b
  all_goals first | rw [Rat.abs_of_nonneg ha] | rw [Rat.abs_of_nonpos (show a≤0 by grind)]
  all_goals first | rw [Rat.abs_of_nonneg hb] | rw [Rat.abs_of_nonpos (show b≤0 by grind)]
  all_goals first | rw [Rat.abs_of_nonneg hc] | rw [Rat.abs_of_nonpos (show a+b≤0 by grind)]
  all_goals grind
theorem abs_mul_eq (a b : Rat) : (a*b).abs=a.abs*b.abs := by
  by_cases ha : 0≤a <;> by_cases hb : 0≤b
  · have hp := Rat.mul_nonneg ha hb
    rw [Rat.abs_of_nonneg ha,Rat.abs_of_nonneg hb,Rat.abs_of_nonneg hp]
  · have hn : 0≤-b := by grind
    have hp := Rat.mul_nonneg ha hn
    have h : a*b≤0 := by grind
    rw [Rat.abs_of_nonneg ha,Rat.abs_of_nonpos (show b≤0 by grind),Rat.abs_of_nonpos h]
    grind
  · have hn : 0≤-a := by grind
    have hp := Rat.mul_nonneg hn hb
    have h : a*b≤0 := by grind
    rw [Rat.abs_of_nonpos (show a≤0 by grind),Rat.abs_of_nonneg hb,Rat.abs_of_nonpos h]
    grind
  · have hn : 0≤-a := by grind
    have hm : 0≤-b := by grind
    have hp := Rat.mul_nonneg hn hm
    have h : 0≤a*b := by grind
    rw [Rat.abs_of_nonpos (show a≤0 by grind),Rat.abs_of_nonpos (show b≤0 by grind),Rat.abs_of_nonneg h]
    grind
theorem total_abs_le (f : Nat → Rat) (n : Nat) :
    (total f n).abs≤total (fun i=>(f i).abs) n := by
  induction n with
  | zero => simp [total,Rat.abs_zero]
  | succ n ih =>
    rw [total,total]
    have h := abs_add_le (total f n) (f n)
    grind
abbrev Mat := Nat → Nat → Rat
abbrev Vec := Nat → Rat
def identity : Mat := fun i j => if i=j then 1 else 0
def mm (n : Nat) (A B : Mat) : Mat := fun i j => total (fun k => A i k*B k j) n
def rowAbs (n : Nat) (A : Mat) (i : Nat) := total (fun j=>(A i j).abs) n
theorem row_product_bound (n : Nat) (A B : Mat) (alpha beta : Rat) (i : Nat)
    (ha : rowAbs n A i≤alpha) (hb : ∀ k<n,rowAbs n B k≤beta) (hbeta : 0≤beta) :
    rowAbs n (mm n A B) i≤alpha*beta := by
  unfold rowAbs mm
  have h1 := total_le (fun j=>(total (fun k=>A i k*B k j) n).abs)
    (fun j=>total (fun k=>(A i k*B k j).abs) n) n
    (by intro j _; exact total_abs_le _ _)
  have h2 : total (fun j=>total (fun k=>(A i k*B k j).abs) n) n =
      total (fun k=>(A i k).abs*rowAbs n B k) n := by
    rw [total_swap]
    apply total_congr
    intro k _
    have he : (fun j=>(A i k*B k j).abs)=(fun j=>(A i k).abs*(B k j).abs) := by funext j; exact abs_mul_eq _ _
    rw [he,total_scale]
    rfl
  have h3 := total_le (fun k=>(A i k).abs*rowAbs n B k) (fun k=>beta*(A i k).abs) n
    (by intro k hk; have hp := Rat.mul_le_mul_of_nonneg_left (hb k hk) (Rat.abs_nonneg (x:=A i k)); grind)
  rw [total_scale] at h3
  have h4 := Rat.mul_le_mul_of_nonneg_right ha hbeta
  unfold rowAbs at h4
  grind
def mpow (n : Nat) (A : Mat) : Nat → Mat
  | 0 => identity
  | j+1 => mm n (mpow n A j) A
def factorial : Nat → Rat
  | 0 => 1
  | j+1 => (j+1:Nat)*factorial j
def taylor (n m : Nat) (A : Mat) : Mat :=
  fun i j => total (fun k => mpow n A k i j/factorial k) (m+1)
theorem taylor_zero_degree (n : Nat) (A : Mat) (i j : Nat) :
    taylor n 0 A i j=identity i j := by simp [taylor,total,mpow,factorial]; grind
theorem taylor_step (n m : Nat) (A : Mat) (i j : Nat) :
    taylor n (m+1) A i j=taylor n m A i j+mpow n A (m+1) i j/factorial (m+1) := by
  simp [taylor,total]
theorem product_scale (n : Nat) (A B : Mat) (c d : Rat) (i j : Nat) :
    mm n (fun i j=>c*A i j) (fun i j=>d*B i j) i j=(c*d)*mm n A B i j := by
  unfold mm
  have he : (fun k => c*A i k*(d*B k j))=(fun k => (c*d)*(A i k*B k j)) := by funext k; grind
  rw [he,total_scale]
theorem power_scale (n j : Nat) (B : Mat) (c : Rat) (i k : Nat) :
    mpow n (fun a b => c*B a b) j i k=c^j*mpow n B j i k := by
  induction j generalizing i k with
  | zero => simp [mpow] <;> grind
  | succ j ih =>
    simp only [mpow]
    have he : mpow n (fun a b => c*B a b) j=(fun i k=>c^j*mpow n B j i k) := by funext i k; exact ih i k
    rw [he,product_scale]
    grind
-- Geometric-tail proof for finite nonnegative terms. Taking a limit of the
-- absolutely convergent matrix exponential is the mathematical hypothesis;
-- the theorem itself proves every finite remainder envelope.
theorem finite_geometric_tail (a : Nat → Rat) (r : Rat) (n : Nat)
    (ha : 0≤a n) (h : ∀ i<n, a (i+1)≤r*a i) :
    (1-r)*total a n≤a 0 := by
  have hl := total_le (fun i => a (i+1)) (fun i => r*a i) n h
  rw [total_scale] at hl
  have hs := total_shift a n
  have hstep : total a (n+1)=total a n+a n := rfl
  grind
theorem ratio_step (a b r x d j : Rat) (hb : 0≤b) (hd : 0<d) (hj : 0≤j)
    (hx : x=d*r) (h : (d+j)*b=x*a) : b≤r*a := by
  have hnon := Rat.mul_nonneg hj hb
  have h1 : d*b≤d*(r*a) := by grind
  by_cases hle : b≤r*a
  · exact hle
  · have hlt : r*a<b := by grind
    have hh := Rat.mul_lt_mul_of_pos_left hlt hd
    grind
theorem tail_factor (x d first bound : Rat) (_hx : x<d) (hd : 0<d)
    (h : (d-x)*bound=d*first) :
    (1-x/d)*bound=first := by
  have hn : d≠0 := by grind
  grind

-- Exact full reorthogonalization reference and one-step invariants.
def dot (n : Nat) (u v : Vec) : Rat := total (fun i=>u i*v i) n
def axpy (w q : Vec) (c : Rat) : Vec := fun i=>w i-c*q i
def projectAway (n : Nat) (q w : Vec) : Vec := axpy w q (dot n q w)
def reorth (n : Nat) (qs : List Vec) (w : Vec) : Vec := qs.foldl (fun v q=>projectAway n q v) w
def doubleReorth (n : Nat) (qs : List Vec) (w : Vec) : Vec := reorth n qs (reorth n qs w)
theorem dot_sym (n : Nat) (u v : Vec) : dot n u v=dot n v u := by
  unfold dot
  have he : (fun i => u i*v i)=(fun i=>v i*u i) := by funext i; grind
  rw [he]
theorem dot_axpy (n : Nat) (v w q : Vec) (c : Rat) :
    dot n v (axpy w q c)=dot n v w-c*dot n v q := by
  unfold dot axpy
  have he : (fun i => v i*(w i-c*q i))=(fun i=>v i*w i-c*(v i*q i)) := by funext i; grind
  rw [he,total_sub,total_scale]
theorem project_orthogonal (n : Nat) (q w : Vec) (hq : dot n q q=1) :
    dot n q (projectAway n q w)=0 := by
  unfold projectAway
  rw [dot_axpy,hq]
  grind
theorem projection_preserves_previous (n : Nat) (v q w : Vec)
    (hv : dot n v w=0) (hq : dot n v q=0) :
    dot n v (projectAway n q w)=0 := by
  unfold projectAway
  rw [dot_axpy,hv,hq]
  grind
theorem reorth_preserves_previous (n : Nat) (qs : List Vec) (v w : Vec)
    (hv : dot n v w=0) (hq : ∀ q∈qs,dot n v q=0) :
    dot n v (reorth n qs w)=0 := by
  induction qs generalizing w with
  | nil => exact hv
  | cons q qs ih =>
    have h1 := projection_preserves_previous n v q w hv (hq q (by simp))
    exact ih (projectAway n q w) h1 (fun x hx=>hq x (by simp [hx]))
theorem reorth_orthogonal (n : Nat) (qs : List Vec) (w : Vec)
    (hunit : ∀ q∈qs,dot n q q=1)
    (horth : ∀ q∈qs, ∀ r∈qs,q≠r → dot n q r=0)
    (hnd : qs.Nodup) :
    ∀ q∈qs,dot n q (reorth n qs w)=0 := by
  induction qs generalizing w with
  | nil => simp
  | cons q qs ih =>
    intro v hv
    have hnot : q∉qs := (List.nodup_cons.mp hnd).1
    have htail : qs.Nodup := (List.nodup_cons.mp hnd).2
    have he : reorth n (q::qs) w=reorth n qs (projectAway n q w) := rfl
    rw [he]
    rcases List.mem_cons.mp hv with hvq | hvs
    · subst v
      exact reorth_preserves_previous n qs q (projectAway n q w) (project_orthogonal n q w (hunit q (by simp))) (fun r hr=>horth q (by simp) r (by simp [hr]) (by intro e; subst r; exact hnot hr))
    · exact ih (projectAway n q w) (fun x hx=>hunit x (by simp [hx])) (fun x hx y hy hne=>horth x (by simp [hx]) y (by simp [hy]) hne) htail v hvs
def ritzResidual (n : Nat) (A : Mat) (v : Vec) (theta : Rat) : Vec :=
  fun i=> total (fun j=>A i j*v j) n-theta*v i
-- Conditional projected residual identity: if the projected eigen-equation
-- and basis relation hold, each retained basis vector annihilates the residual.
theorem ritz_projection_zero (n : Nat) (A : Mat) (q v : Vec) (theta : Rat)
    (h : dot n q (fun i=>total (fun j=>A i j*v j) n)=theta*dot n q v) :
    dot n q (ritzResidual n A v theta)=0 := by
  change dot n q (axpy (fun i=>total (fun j=>A i j*v j) n) v theta)=0
  rw [dot_axpy,h]; grind
theorem candidate_cap (n k : Nat) (hn : n≤32) (hk : k≤8) : 2*n*k*k≤4096 := by
  have h1 := Nat.mul_le_mul (Nat.mul_le_mul (Nat.mul_le_mul (Nat.le_refl 2) hn) hk) hk
  omega
example : taylor 1 0 (fun _ _=>0) 0 0=1 := by rw [taylor_zero_degree]; simp [identity]
example : dot 2 (fun i=>if i=0 then 1 else 0) (projectAway 2 (fun i=>if i=0 then 1 else 0) (fun _=>2))=0 := by apply project_orthogonal; simp [dot,total] <;> grind
end MathKit.LanczosExponential
