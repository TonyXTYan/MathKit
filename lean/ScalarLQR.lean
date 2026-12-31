import Std
namespace MathKit.ScalarLQR
open Lean.Grind

def step (a b x u : Rat) := a*x+b*u
def denominator (b r p : Rat) := r+b*b*p
def gain (a b r p : Rat) := a*b*p/denominator b r p
def riccati (a b q r p : Rat) := q+a*a*r*p/denominator b r p
def stage (q r x u : Rat) := q*x*x+r*u*u
def cost (a b q r p : Rat) : Rat → List Rat → Rat
  | x, [] => p*x*x
  | x,u::us => stage q r x u+cost a b q r p (step a b x u) us
def value (a b q r p : Rat) : Nat → Rat
  | 0 => p
  | n+1 => riccati a b q r (value a b q r p n)
def optimal (a b q r p : Rat) : Nat → Rat → List Rat
  | 0,_ => []
  | n+1,x =>
    let u := -gain a b r (value a b q r p n)*x
    u::optimal a b q r p n (step a b x u)
theorem square_nonnegative (x : Rat) : 0≤x*x := by
  by_cases h : 0≤x
  · exact Rat.mul_nonneg h h
  · have hn : 0≤-x := by grind
    have hh := Rat.mul_nonneg hn hn
    grind
theorem denominator_positive (b r p : Rat) (hr : 0<r) (hp : 0≤p) :
    0<denominator b r p := by
  have h := Rat.mul_nonneg (square_nonnegative b) hp
  unfold denominator
  grind
theorem riccati_nonnegative (a b q r p : Rat) (hq : 0≤q) (hr : 0<r) (hp : 0≤p) :
    0≤riccati a b q r p := by
  have hd := denominator_positive b r p hr hp
  have h1 := Rat.mul_nonneg (Rat.mul_nonneg (square_nonnegative a) (show 0≤r by grind)) hp
  have hn : denominator b r p≠0 := by grind
  have he : (a*a*r*p/denominator b r p)*denominator b r p=a*a*r*p := by grind
  have h2 : 0≤a*a*r*p/denominator b r p := by
    by_cases hh : 0≤a*a*r*p/denominator b r p
    · exact hh
    · have ht : a*a*r*p/denominator b r p<0 := by grind
      have hl := Rat.mul_lt_mul_of_pos_right ht hd
      grind
  unfold riccati
  grind
theorem value_nonnegative (a b q r p : Rat) (n : Nat) (hq : 0≤q) (hr : 0<r) (hp : 0≤p) :
    0≤value a b q r p n := by
  induction n with
  | zero => exact hp
  | succ n ih => exact riccati_nonnegative a b q r _ hq hr ih
-- Exact completion-square identity in denominator-cleared form.
theorem square_identity (a b q r p x u : Rat) :
    denominator b r p*(stage q r x u+p*step a b x u*step a b x u) =
      (q*denominator b r p+a*a*r*p)*x*x+
        (denominator b r p*u+a*b*p*x)*(denominator b r p*u+a*b*p*x) := by
  unfold denominator stage step
  grind
theorem bellman_identity (a b q r p x u : Rat) (hd : 0<denominator b r p) :
    stage q r x u+p*step a b x u*step a b x u =
      riccati a b q r p*x*x+denominator b r p*(u+gain a b r p*x)*(u+gain a b r p*x) := by
  have hn : denominator b r p≠0 := by grind
  have hs := square_identity a b q r p x u
  unfold riccati gain
  grind
theorem bellman_minimum (a b q r p x u : Rat) (hr : 0<r) (hp : 0≤p) :
    riccati a b q r p*x*x≤stage q r x u+p*step a b x u*step a b x u := by
  have hd := denominator_positive b r p hr hp
  rw [bellman_identity a b q r p x u hd]
  have hh := Rat.mul_nonneg (show 0≤denominator b r p by grind) (square_nonnegative (u+gain a b r p*x))
  grind
theorem bellman_exact_optimum (a b q r p x : Rat) (hr : 0<r) (hp : 0≤p) :
    stage q r x (-gain a b r p*x)+
      p*step a b x (-gain a b r p*x)*step a b x (-gain a b r p*x) =riccati a b q r p*x*x := by
  rw [bellman_identity a b q r p x _ (denominator_positive b r p hr hp)]
  grind
theorem cost_lower (a b q r p x : Rat) (us : List Rat)
    (hq : 0≤q) (hr : 0<r) (hp : 0≤p) :
    value a b q r p us.length*x*x≤cost a b q r p x us := by
  induction us generalizing x with
  | nil => exact Rat.le_refl
  | cons u us ih =>
    have hn := value_nonnegative a b q r p us.length hq hr hp
    have hl := bellman_minimum a b q r (value a b q r p us.length) x u hr hn
    have hh := ih (step a b x u)
    simp only [List.length_cons,value,cost]
    grind
theorem optimal_length (a b q r p : Rat) (n : Nat) (x : Rat) :
    (optimal a b q r p n x).length=n := by
  induction n generalizing x with
  | zero => rfl
  | succ n ih => simp [optimal,ih]
theorem optimal_cost (a b q r p : Rat) (n : Nat) (x : Rat)
    (hq : 0≤q) (hr : 0<r) (hp : 0≤p) :
    cost a b q r p x (optimal a b q r p n x)=value a b q r p n*x*x := by
  induction n generalizing x with
  | zero => rfl
  | succ n ih =>
    simp only [optimal,cost,value]
    rw [ih]
    exact bellman_exact_optimum a b q r (value a b q r p n) x hr (value_nonnegative a b q r p n hq hr hp)
-- Discrete adjoint local chain/telescope identity, applicable when the
-- perturbation obeys the linearized step and lambda is propagated backward.
theorem adjoint_step (a b q r x u dx du nextLambda : Rat) :
    q*x*dx+r*u*du+nextLambda*(a*dx+b*du) =
      (q*x+a*nextLambda)*dx+(r*u+b*nextLambda)*du := by grind
theorem terminal_adjoint (p x dx : Rat) : p*x*dx=(p*x)*dx := rfl
def total (f : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n+1 => total f n+f n
theorem total_nonnegative (f : Nat → Rat) (n : Nat) (h : ∀ i<n,0≤f i) :
    0≤total f n := by
  induction n with
  | zero => simp [total] <;> grind
  | succ n ih =>
    have hl := ih (fun i hi=>h i (by omega))
    have hh := h n (by omega)
    simp [total]
    grind
-- Condensed Hessian quadratic form: the explicit r||z||² term makes the
-- finite PSD Gram correction strictly positive for a nonzero candidate.
theorem condensed_positive (r nz gram : Rat) (hr : 0<r) (hn : 0<nz) (hg : 0≤gram) :
    0<r*nz+gram := by
  have h := Rat.mul_pos hr hn
  grind
theorem exact_stationary_unique (gap r nz gram : Rat) (hr : 0<r) (hn : 0<nz) (hg : 0≤gram)
    (h : 2*gap=r*nz+gram) : 0<gap := by
  have hh := condensed_positive r nz gram hr hn hg
  grind
theorem horizon_work (n : Nat) (h : n≤4) : (n+1)*n*n≤80 := by
  have hh := Nat.mul_le_mul (Nat.mul_le_mul (show n+1≤5 by omega) h) h
  omega
end MathKit.ScalarLQR
