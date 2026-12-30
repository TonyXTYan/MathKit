import Std
open Lean.Grind
namespace MathKit.OdePdeReference

-- Exact logistic update with supplied exponential growth factor.
-- Runtime evaluates the equivalent log-odds branch to avoid overflow.
def logistic (x e : Rat) : Rat := x*e/(1-x+x*e)
theorem logistic_zero (e : Rat) : logistic 0 e=0 := by unfold logistic;grind
theorem logistic_one (e : Rat) (h : e≠0) : logistic 1 e=1 := by unfold logistic;grind
theorem logistic_identity (x : Rat) : logistic x 1=x := by unfold logistic;grind
theorem logistic_odds (x e : Rat) (hx : x≠1) (hd : 1-x+x*e≠0) :
    logistic x e/(1-logistic x e)=e*x/(1-x) := by
  unfold logistic
  have h : 1-x*e/(1-x+x*e)=(1-x)/(1-x+x*e) := by grind
  rw [h];grind

theorem logistic_composition (x a b : Rat) (h1 : 1-x+x*a≠0)
    (h2 : 1-x+x*a*b≠0) : logistic (logistic x a) b=logistic x (a*b) := by
  unfold logistic
  have h : 1-x*a/(1-x+x*a)+x*a/(1-x+x*a)*b=(1-x+x*a*b)/(1-x+x*a) := by grind
  rw [h];grind

-- Exact fundamental-matrix assembly, equivalent to runtime C/S formulation.
def oscillator (x v omega gamma C S : Rat) : Rat × Rat :=
  (x*(C+gamma*S)+v*S,v*(C-gamma*S)-omega*omega*x*S)
theorem oscillator_identity (x v w g : Rat) : oscillator x v w g 1 0=(x,v) := by
  simp [oscillator];grind

theorem oscillator_equivalence (x v w g C S : Rat) :
    oscillator x v w g C S = (x*C+(v+g*x)*S,v*C-(g*v+w*w*x)*S) := by
  simp [oscillator];grind

theorem characteristic_shift (z g w : Rat) : (z+g)^2-(g*g-w*w)=z*z+2*g*z+w*w := by grind

-- Exact fast/slow decomposition: q positive, q²=gamma²-omega².
def modal (x v slow fast es ef : Rat) : Rat × Rat :=
  let u := (v-fast*x)/(slow-fast)*es
  let w := (slow*x-v)/(slow-fast)*ef
  (u+w,slow*u+fast*w)
theorem modal_initial (x v slow fast : Rat) (h : slow≠fast) :
    modal x v slow fast 1 1=(x,v) := by
  simp [modal];constructor <;> grind

theorem modal_oscillator (x v w g q es ef : Rat) (hq : q≠0)
    (hd : q*q=g*g-w*w) :
    modal x v (-g+q) (-g-q) es ef =
      oscillator x v w g ((es+ef)/2) ((es-ef)/(2*q)) := by
  simp [modal,oscillator]
  constructor <;> grind

-- Exact scalar donor-cell stencil; c is absolute Courant number.
def upwind (u donor c : Rat) : Rat := (1-c)*u+c*donor
theorem upwind_constant (u c : Rat) : upwind u u c=u := by unfold upwind;grind
theorem upwind_zero (u d : Rat) : upwind u d 0=u := by unfold upwind;grind
theorem upwind_one (u d : Rat) : upwind u d 1=d := by unfold upwind;grind
theorem upwind_consistency (left h a : Rat) :
    upwind (left+h*a) left 1=left := by unfold upwind;grind

theorem upwind_interval (u v c lo hi : Rat) (hc : 0≤c) (hc1 : c≤1)
    (hu : lo≤u) (hv : lo≤v) (hU : u≤hi) (hV : v≤hi) :
    lo≤upwind u v c ∧ upwind u v c≤hi := by
  have h : 0≤1-c := by grind
  have a := Rat.mul_le_mul_of_nonneg_left hu h
  have b := Rat.mul_le_mul_of_nonneg_left hv hc
  have d := Rat.mul_le_mul_of_nonneg_left hU h
  have e := Rat.mul_le_mul_of_nonneg_left hV hc
  unfold upwind
  grind

def total (f : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n+1 => total f n+f n

theorem total_congr (f g : Nat → Rat) (n : Nat) (h : ∀ j, j<n → f j=g j) :
    total f n=total g n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [total]
    rw [ih (fun j hj => h j (by omega)),h n (by omega)]

theorem total_linear (f g : Nat → Rat) (a b : Rat) (n : Nat) :
    total (fun j => a*f j+b*g j) n=a*total f n+b*total g n := by
  induction n with
  | zero => simp [total];grind
  | succ n ih => simp only [total];rw [ih];grind

theorem total_shift (f : Nat → Rat) (n : Nat) :
    total (fun j => f (j+1)) n=total f (n+1)-f 0 := by
  induction n with
  | zero => simp [total];grind
  | succ n ih => simp only [total] at *;grind

def forward (f : Nat → Rat) (n j : Nat) : Rat := if j+1=n then f 0 else f (j+1)
theorem forward_preserves_total (f : Nat → Rat) (n : Nat) :
    total (forward f (n+1)) (n+1)=total f (n+1) := by
  have h := total_congr (forward f (n+1)) (fun j => f (j+1)) n
    (fun j hj => by simp [forward,show j≠n by omega])
  simp only [total]
  rw [h,total_shift]
  simp [forward,total]
  grind

def backward (f : Nat → Rat) (n j : Nat) : Rat := if j=0 then f (n-1) else f (j-1)
theorem backward_shift (f : Nat → Rat) (n m : Nat) :
    total (backward f (n+1)) (m+1)=f n+total f m := by
  induction m with
  | zero => simp [total,backward];grind
  | succ m ih =>
    simp only [total] at *
    simp [backward] at *
    grind

theorem backward_preserves_total (f : Nat → Rat) (n : Nat) :
    total (backward f (n+1)) (n+1)=total f (n+1) := by rw [backward_shift];simp [total];grind

def transport (f donor : Nat → Rat) (c : Rat) (j : Nat) : Rat := upwind (f j) (donor j) c
theorem transport_mass (f donor : Nat → Rat) (c : Rat) (n : Nat)
    (h : total donor n=total f n) : total (transport f donor c) n=total f n := by
  unfold transport upwind
  rw [total_linear,h];grind

theorem forward_transport_mass (f : Nat → Rat) (c : Rat) (n : Nat) :
    total (transport f (forward f (n+1)) c) (n+1)=total f (n+1) :=
  transport_mass f (forward f (n+1)) c (n+1) (forward_preserves_total f n)

theorem backward_transport_mass (f : Nat → Rat) (c : Rat) (n : Nat) :
    total (transport f (backward f (n+1)) c) (n+1)=total f (n+1) :=
  transport_mass f (backward f (n+1)) c (n+1) (backward_preserves_total f n)

-- Exact wave start and leapfrog stencil (s=CFL²).
def waveStart (u l r vdt s : Rat) : Rat := u+vdt+s*((l-u)+(r-u))/2
def waveStep (u old l r s : Rat) : Rat := u+(u-old)+s*((l-u)+(r-u))
theorem wave_start_constant (u s : Rat) : waveStart u u u 0 s=u := by unfold waveStart;grind
theorem wave_constant (u s : Rat) : waveStep u u u u s=u := by unfold waveStep;grind
theorem wave_zero_speed (u old l r : Rat) : waveStep u old l r 0=2*u-old := by unfold waveStep;grind
theorem wave_exact_quadratic (a b d h s : Rat) :
    waveStep (a+b*h+s*d*h*h) a
      (a+b*h+s*d*h*h+d*h*h) (a+b*h+s*d*h*h+d*h*h) s =
    a+2*b*h+4*s*d*h*h := by unfold waveStep;grind

-- A Fourier eigenmode has coefficient A=1−2*s*sin²(theta/2).
def modeStep (u old A : Rat) : Rat := 2*A*u-old
def energy (u old A : Rat) : Rat := u*u+old*old-2*A*u*old
theorem wave_mode (u old s k : Rat) :
    waveStep u old (u-2*k*u) (u-2*k*u) s = modeStep u old (1-2*s*k) := by
  unfold waveStep modeStep;grind
theorem mode_energy_preserved (u old A : Rat) :
    energy (modeStep u old A) u A=energy u old A := by unfold modeStep energy;grind

theorem mode_positive_energy_decomposition (u old A : Rat) :
    energy u old A = (1-A)*(u+old)^2/2+(1+A)*(u-old)^2/2 := by unfold energy;grind

theorem mode_energy_nonnegative (u old A : Rat) (h0 : -1≤A) (h1 : A≤1) :
    0≤energy u old A := by
  rw [mode_positive_energy_decomposition]
  have p : 0≤(1-A) := by grind
  have q : 0≤(1+A) := by grind
  have square_nonnegative (x : Rat) : 0≤x^2 := by
    by_cases h : 0≤x
    · have hh := Rat.mul_nonneg h h
      grind
    · have h1 : 0≤-x := by grind
      have hh := Rat.mul_nonneg h1 h1
      grind
  have p2 := square_nonnegative (u+old)
  have q2 := square_nonnegative (u-old)
  have p3 := Rat.mul_nonneg p p2
  have q3 := Rat.mul_nonneg q q2
  grind

theorem cfl_mode_interval (s k : Rat) (hs : 0≤s) (hs1 : s≤1)
    (hk : 0≤k) (hk1 : k≤1) : -1≤1-2*s*k ∧ 1-2*s*k≤1 := by
  have a := Rat.mul_nonneg hs hk
  have b := Rat.mul_le_mul_of_nonneg_left hk1 hs
  grind

-- Jacobi equal-spacing average with fixed Dirichlet boundary.
def jacobi (l r d u : Rat) : Rat := l/4+r/4+d/4+u/4
theorem jacobi_constant (v : Rat) : jacobi v v v v=v := by unfold jacobi;grind
theorem jacobi_residual (l r d u c : Rat) :
    jacobi l r d u-c=(l+r+d+u-4*c)/4 := by unfold jacobi;grind
theorem jacobi_interval (l r d u lo hi : Rat)
    (hl : lo≤l) (hr : lo≤r) (hd : lo≤d) (hu : lo≤u)
    (hL : l≤hi) (hR : r≤hi) (hD : d≤hi) (hU : u≤hi) :
    lo≤jacobi l r d u ∧ jacobi l r d u≤hi := by
  unfold jacobi;grind
theorem jacobi_difference (l r d u l2 r2 d2 u2 : Rat) :
    jacobi l r d u-jacobi l2 r2 d2 u2=jacobi (l-l2) (r-r2) (d-d2) (u-u2) := by
  unfold jacobi;grind
theorem jacobi_harmonic_quadratic (x y h : Rat) :
    jacobi ((x-h)^2-y^2) ((x+h)^2-y^2) (x^2-(y-h)^2) (x^2-(y+h)^2)=x^2-y^2 := by
  unfold jacobi;grind


theorem logistic_interval (x e : Rat) (hx : 0≤x) (hx1 : x≤1) (he : 0<e) :
    0≤logistic x e ∧ logistic x e≤1 := by
  have hxe := Rat.mul_nonneg hx (by grind : 0≤e)
  have hd : 0<1-x+x*e := by
    by_cases h : x=1
    · rw [h];grind
    · grind
  have hden : 1-x+x*e≠0 := by grind
  have hmul : x*e≤1-x+x*e := by grind
  have hpos : 0<(1-x+x*e)⁻¹ := Rat.inv_pos.mpr hd
  have hnonneg : 0≤(1-x+x*e)⁻¹ := by grind
  have p := Rat.mul_nonneg hxe hnonneg
  have q := Rat.mul_le_mul_of_nonneg_right hmul hnonneg
  unfold logistic
  rw [Rat.div_def]
  constructor
  · exact p
  · grind

-- Full periodic discrete wave mean evolves linearly, rather than claiming
-- bounded displacement of the free zero mode.
def wavePeriodic (u old : Nat → Rat) (n : Nat) (s : Rat) (j : Nat) : Rat :=
  waveStep (u j) (old j) (backward u n j) (forward u n j) s
theorem total_sub (f g : Nat → Rat) (n : Nat) :
    total (fun j => f j-g j) n=total f n-total g n := by
  induction n with
  | zero => simp [total];grind
  | succ n ih => simp only [total];rw [ih];grind

theorem wave_periodic_mean (u old : Nat → Rat) (n : Nat) (s : Rat) :
    total (wavePeriodic u old (n+1) s) (n+1)=2*total u (n+1)-total old (n+1) := by
  have h : wavePeriodic u old (n+1) s =
      (fun j => (2*u j-old j)+s*((backward u (n+1) j-u j)+(forward u (n+1) j-u j))) := by
    funext j;unfold wavePeriodic waveStep;grind
  rw [h]
  have h2 : (fun j => (2*u j-old j)+s*((backward u (n+1) j-u j)+(forward u (n+1) j-u j))) =
      (fun j => 1*(2*u j-old j)+s*((backward u (n+1) j-u j)+(forward u (n+1) j-u j))) := by funext j;grind
  rw [h2,total_linear,total_sub]
  have h3 : (fun j => 2*u j) = (fun j => 2*u j+0*u j) := by funext j;grind
  rw [h3,total_linear]
  have h4 : (fun j => backward u (n+1) j-u j+(forward u (n+1) j-u j)) =
      (fun j => 1*(backward u (n+1) j-u j)+1*(forward u (n+1) j-u j)) := by funext j;grind
  rw [h4,total_linear,total_sub,total_sub,backward_preserves_total,forward_preserves_total]
  grind

-- Strict modal energy coercivity with margin m (m<=1-|A|).
theorem mode_energy_lower (u old A m : Rat) (_hm : 0≤m)
    (h1 : m≤1-A) (h2 : m≤1+A) :
    m*(u*u+old*old)≤energy u old A := by
  have sq (x : Rat) : 0≤x^2 := by
    by_cases h : 0≤x
    · have hh := Rat.mul_nonneg h h;grind
    · have h' : 0≤-x := by grind
      have hh := Rat.mul_nonneg h' h';grind
  have p := Rat.mul_le_mul_of_nonneg_right h1 (sq (u+old))
  have q := Rat.mul_le_mul_of_nonneg_right h2 (sq (u-old))
  rw [mode_positive_energy_decomposition]
  grind

def modalState (A u old : Rat) : Nat → Rat × Rat
  | 0 => (u,old)
  | k+1 => let (a,b):=modalState A u old k; (modeStep a b A,a)
theorem modal_energy_invariant (A u old : Rat) (n : Nat) :
    energy (modalState A u old n).1 (modalState A u old n).2 A=energy u old A := by
  induction n with
  | zero => rfl
  | succ n ih =>
    unfold modalState
    rw [mode_energy_preserved]
    exact ih

theorem modal_bounded (A u old m : Rat) (n : Nat) (hm : 0<m)
    (h1 : m≤1-A) (h2 : m≤1+A) :
    m*((modalState A u old n).1^2+(modalState A u old n).2^2)≤energy u old A := by
  have h:=mode_energy_lower (modalState A u old n).1 (modalState A u old n).2 A m (by grind) h1 h2
  rw [modal_energy_invariant] at h
  grind

theorem jacobi_nonexpansion (l r d u l2 r2 d2 u2 e : Rat)
    (hl : -e≤l-l2) (hr : -e≤r-r2) (hd : -e≤d-d2) (hu : -e≤u-u2)
    (hL : l-l2≤e) (hR : r-r2≤e) (hD : d-d2≤e) (hU : u-u2≤e) :
    -e≤jacobi l r d u-jacobi l2 r2 d2 u2 ∧ jacobi l r d u-jacobi l2 r2 d2 u2≤e := by
  rw [jacobi_difference]
  exact jacobi_interval _ _ _ _ _ _ hl hr hd hu hL hR hD hU


theorem wave_start_weighted (u l r vdt s : Rat) :
    waveStart u l r vdt s=(1-s)*u+vdt+(s/2)*l+(s/2)*r := by unfold waveStart;grind
theorem wave_step_weighted (u old l r s : Rat) :
    waveStep u old l r s=2*(1-s)*u-old+s*l+s*r := by unfold waveStep;grind
theorem wave_stable_complement (c : Rat) : (1-c)*(1+c)=1-c*c := by grind

-- Exact cancellation-avoiding reformulations. No FP/transcendental proof.
theorem modal_characteristic_product (x v slow fast g o : Rat)
    (hs : slow+fast= -2*g) (hp : slow*fast=o*o) :
    (v-fast*x)*(v-slow*x)=v*v+2*g*x*v+o*o*x*x := by
  grind

theorem recover_fast_factor (x v slow fast g o : Rat)
    (hs : slow+fast= -2*g) (hp : slow*fast=o*o) (hn : v-slow*x≠0) :
    v-fast*x=(v*v+2*g*x*v+o*o*x*x)/(v-slow*x) := by
  rw [← modal_characteristic_product x v slow fast g o hs hp]
  grind

theorem recover_slow_factor (x v slow fast g o : Rat)
    (hs : slow+fast= -2*g) (hp : slow*fast=o*o) (hn : v-fast*x≠0) :
    v-slow*x=(v*v+2*g*x*v+o*o*x*x)/(v-fast*x) := by
  rw [← modal_characteristic_product x v slow fast g o hs hp]
  grind

theorem near_damping_expansion (x v o g e t cd sd : Rat) :
    oscillator x v o g (e*(1+cd)) (e*t*(1+sd)) =
      (e*(x+v*t+g*x*t+cd*x+sd*v*t+sd*g*x*t),
       e*(v-g*v*t-o*o*x*t+cd*v-sd*g*v*t-sd*o*o*x*t)) := by
  simp [oscillator]
  constructor <;> grind

theorem upwind_expanded (u d c : Rat) : upwind u d c=u-c*u+c*d := by unfold upwind;grind
theorem wave_start_expanded (u l r vdt c : Rat) :
    waveStart u l r vdt (c*c)=u+vdt-c*c*u+(1/2)*c*c*l+(1/2)*c*c*r := by
  unfold waveStart;grind
theorem wave_step_expanded (u old l r c : Rat) :
    waveStep u old l r (c*c)=2*u-old-2*c*c*u+c*c*l+c*c*r := by
  unfold waveStep;grind

end MathKit.OdePdeReference
