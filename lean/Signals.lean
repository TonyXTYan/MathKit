import Std

/- Exact finite recurrence and spectrum/mixer characteristics. Floating
   arithmetic, windows and trigonometric function evaluations are not claimed
   to be certified by these exact-field theorems. -/
namespace MathKit.Signals
open Lean.Grind
variable {K : Type} [Field K]

def lowStep (a state x : K) : K := (1-a)*state+a*x

def lowAt (a : K) (x : Nat → K) (initial : K) : Nat → K
  | 0 => initial
  | n+1 => lowStep a (lowAt a x initial n) (x n)

def lowList (a state : K) : List K → List K
  | [] => []
  | x::xs =>
      let next := lowStep a state x
      next :: lowList a next xs

def total (f : Nat → K) : Nat → K
  | 0 => 0
  | n+1 => total f n + f n

theorem total_scale (f : Nat → K) (n : Nat) (a : K) :
    total (fun j => a*f j) n = a*total f n := by
  induction n with
  | zero => simp only [total]; grind
  | succ n ih => simp only [total, ih]; grind

theorem total_add (f g : Nat → K) (n : Nat) :
    total (fun j => f j+g j) n = total f n + total g n := by
  induction n with
  | zero => simp only [total]; grind
  | succ n ih => simp only [total, ih]; grind

theorem low_list_length (a state : K) (x : List K) :
    (lowList a state x).length = x.length := by
  induction x generalizing state with
  | nil => rfl
  | cons x xs ih => simp [lowList, ih]

theorem low_list_head (a state x : K) (xs : List K) :
    (lowList a state (x::xs)).head? = some (lowStep a state x) := by rfl

theorem low_list_tail (a state x : K) (xs : List K) :
    (lowList a state (x::xs)).tail = lowList a (lowStep a state x) xs := by rfl

/-- Exact finite impulse convolution for y[n], using n processed samples. -/
def convolution (a : K) (x : Nat → K) (n : Nat) : K :=
    total (fun j => a*(1-a)^(n-1-j)*x j) n

theorem convolution_step (a : K) (x : Nat → K) (n : Nat) :
    convolution a x (n+1) = (1-a)*convolution a x n + a*x n := by
  unfold convolution
  rw [total, ← total_scale]
  have h (m : Nat) (hm : m ≤ n) :
      total (fun j => a*(1-a)^(n+1-1-j)*x j) m =
      total (fun j => (1-a)*(a*(1-a)^(n-1-j)*x j)) m := by
    induction m with
    | zero => rfl
    | succ m ih =>
      rw [total, total, ih (by omega)]
      rw [show n+1-1-m = (n-1-m)+1 by omega, Semiring.pow_succ]
      grind
  rw [h n (by omega), show n+1-1-n=0 by omega, Semiring.pow_zero]
  grind

theorem filter_convolution (a : K) (x : Nat → K) (initial : K) (n : Nat) :
    lowAt a x initial n = (1-a)^n*initial + convolution a x n := by
  induction n with
  | zero => simp [lowAt, convolution, total]; grind
  | succ n ih =>
    rw [lowAt, lowStep, ih, convolution_step, Semiring.pow_succ]
    grind

theorem constant_error (a b initial : K) (n : Nat) :
    lowAt a (fun _ => b) initial n - b = (1-a)^n*(initial-b) := by
  induction n with
  | zero => simp [lowAt]; grind
  | succ n ih =>
    rw [lowAt, lowStep, Semiring.pow_succ]
    grind

theorem initial_difference (a : K) (x : Nat → K) (u v : K) (n : Nat) :
    lowAt a x u n - lowAt a x v n = (1-a)^n*(u-v) := by
  rw [filter_convolution, filter_convolution]
  grind

theorem high_complement (x y : K) : (x-y)+y=x := by grind

theorem high_direct_equiv (a state x : K) :
    x-lowStep a state x = (1-a)*(x-state) := by
  unfold lowStep
  grind

theorem high_recurrence_equiv (a state x previous high : K)
    (h : high=previous-state) :
    (1-a)*(high+(x-previous)) = x-lowStep a state x := by
  rw [high_direct_equiv]
  grind

/-- Direct division of high-pass numerator u+i*v equals 1-H in exact arithmetic. -/
theorem high_response_equiv (a u v : K) (nz : (a+u)^2+v^2 ≠ 0) :
    let re := a+u
    let norm := re^2+v^2
    (u*re+v*v)/norm = 1-a*re/norm ∧ a*v/norm = -(-a*v/norm) := by
  dsimp
  constructor <;> grind

/-- Scaling the complex denominator by its nonzero real part before
    squaring preserves the exact high-pass components. -/
theorem high_response_scaled (a u v r : K)
    (hr : r ≠ 0) (hn : r^2+v^2 ≠ 0) :
    (u/r+(v/r)^2)/(1+(v/r)^2) = (u*r+v*v)/(r^2+v^2) ∧
    (a/r)*(v/r)/(1+(v/r)^2)=a*v/(r^2+v^2) := by
  have h : 1+(v/r)^2 ≠ 0 := by
    intro e
    apply hn
    grind
  constructor <;> grind

/-- Finite white-noise variance gain via the squared impulse coefficients.
    The infinite expression follows when the tail power tends to zero. -/
def noiseSum (a : K) (n : Nat) :=
    total (fun j => a^2*((1-a)^2)^j) n

theorem noise_finite (a : K) (n : Nat) :
    noiseSum a n * (2-a) = a*(1-((1-a)^2)^n) := by
  induction n with
  | zero => simp [noiseSum, total]; grind
  | succ n ih =>
    unfold noiseSum at *
    rw [total, Semiring.pow_succ]
    grind

theorem noise_gain (a : K) (hn : 2-a ≠ 0) (n : Nat) :
    noiseSum a n = a/(2-a)*(1-((1-a)^2)^n) := by
  have h := noise_finite a n
  grind

/-- Transfer equation (before division). Real denominator r and imaginary i. -/
theorem response_check (a r i : K) (nz : r^2+i^2 ≠ 0) :
    let x := a*r/(r^2+i^2)
    let y := -a*i/(r^2+i^2)
    r*x-i*y = a ∧ i*x+r*y = 0 := by
  dsimp
  constructor <;> grind

/-- Quadrature algebra for exact coherent samples. Let x=A c + B s,
    i.e. A and -B are the in-phase and quadrature coefficients. The proof uses
    the exact finite reference orthogonality moments, which fail at DC/Nyquist. -/
theorem mixer_calibration (c s : Nat → K) (A B N : K) (n : Nat)
    (Nnz : N ≠ 0)
    (cc : total (fun j => c j*c j) n = N/2)
    (ss : total (fun j => s j*s j) n = N/2)
    (cs : total (fun j => c j*s j) n = 0)
    (two : (2:K) ≠ 0) :
    total (fun j => 2*(A*c j+B*s j)*c j) n / N = A ∧
    total (fun j => -2*(A*c j+B*s j)*s j) n / N = -B := by
  have expandX : (fun j => 2*(A*c j+B*s j)*c j) =
      (fun j => (2*A)*(c j*c j)+(2*B)*(c j*s j)) := by funext j; grind
  have expandY : (fun j => -2*(A*c j+B*s j)*s j) =
      (fun j => (-2*A)*(c j*s j)+(-2*B)*(s j*s j)) := by funext j; grind
  rw [expandX, expandY, total_add, total_add, total_scale, total_scale,
      total_scale, total_scale, cc, ss, cs]
  constructor <;> grind

/-- Representation of one-sided power folding: self-conjugate DC/Nyquist
    endpoints count once, paired positive and negative bins count twice. -/
def powerPair (p : K) := p+p

theorem paired_bin_power (u v : K) : u*u+v*v + (u*u+(-v)*(-v)) =
    2*(u*u+v*v) := by grind

theorem padded_power_normalisation (L N p : K) (_hn : N ≠ 0) (hl : L ≠ 0) :
    (p/L)*(L/N)=p/N := by grind

theorem hann_complement (c : K) (h : (2:K) ≠ 0) :
    (1-c)/2 + (1+c)/2 = 1 := by grind

theorem lowAt_shift (a : K) (x : Nat → K) (initial : K) (n : Nat) :
    lowAt a x initial (n+1) =
      lowAt a (fun j => x (j+1)) (lowStep a initial (x 0)) n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    change lowStep a (lowAt a x initial (n+1)) (x (n+1)) =
      lowStep a (lowAt a (fun j => x (j+1)) (lowStep a initial (x 0)) n) (x (n+1))
    rw [ih]

theorem lowList_at (a initial : K) (xs : List K) (j : Nat) (hj : j < xs.length) :
    (lowList a initial xs).getD j 0 = lowAt a (fun i => xs.getD i 0) initial (j+1) := by
  induction xs generalizing initial j with
  | nil => simp at hj
  | cons x xs ih =>
    cases j with
    | zero => rfl
    | succ j =>
      change (lowList a (lowStep a initial x) xs).getD j 0 =
        lowAt a (fun i => (x::xs).getD i 0) initial (j+1+1)
      rw [lowAt_shift]
      have h : j < xs.length := by simpa using hj
      exact ih (lowStep a initial x) j h

theorem fold_pairs (p : Nat → K) (n : Nat) :
    total (fun j => powerPair (p j)) n = 2*total p n := by
  induction n with
  | zero => simp [total]; grind
  | succ n ih => rw [total, total, ih]; unfold powerPair; grind

-- For a unit pole radius in [0,1), each update is a convex combination.
-- Rat supplies an exact ordered field model independent of machine rounding.
theorem bounded_step (a y x M : Rat) (ha₀ : 0 ≤ a) (ha₁ : a ≤ 1)
    (hy : -M ≤ y ∧ y ≤ M) (hx : -M ≤ x ∧ x ≤ M) :
    -M ≤ lowStep a y x ∧ lowStep a y x ≤ M := by
  have hp : 0 ≤ 1-a := by grind
  have h₁ := Rat.mul_le_mul_of_nonneg_left hy.1 hp
  have h₂ := Rat.mul_le_mul_of_nonneg_left hx.1 ha₀
  have h₃ := Rat.mul_le_mul_of_nonneg_left hy.2 hp
  have h₄ := Rat.mul_le_mul_of_nonneg_left hx.2 ha₀
  have low := Rat.le_trans (Rat.add_le_add_right.mpr h₁ :
    (1-a)*(-M)+a*(-M) ≤ (1-a)*y+a*(-M)) (Rat.add_le_add_left.mpr h₂)
  have high := Rat.le_trans (Rat.add_le_add_right.mpr h₃ :
    (1-a)*y+a*x ≤ (1-a)*M+a*x) (Rat.add_le_add_left.mpr h₄)
  unfold lowStep
  constructor
  · have eq : (1-a)*(-M)+a*(-M) = -M := by grind
    rwa [eq] at low
  · have eq : (1-a)*M+a*M = M := by grind
    rwa [eq] at high

theorem bounded_filter (a initial M : Rat) (x : Nat → Rat)
    (ha₀ : 0 ≤ a) (ha₁ : a ≤ 1) (hi : -M ≤ initial ∧ initial ≤ M)
    (hx : ∀ j, -M ≤ x j ∧ x j ≤ M) (n : Nat) :
    -M ≤ lowAt a x initial n ∧ lowAt a x initial n ≤ M := by
  induction n with
  | zero => exact hi
  | succ n ih => exact bounded_step a _ _ M ha₀ ha₁ ih (hx n)

theorem settling_bound (a b initial M : Rat) (ha₁ : a ≤ 1)
    (hi : -M ≤ initial-b ∧ initial-b ≤ M) (n : Nat) :
    -((1-a)^n*M) ≤ lowAt a (fun _ => b) initial n - b ∧
    lowAt a (fun _ => b) initial n - b ≤ (1-a)^n*M := by
  have hp : 0 ≤ 1-a := by grind
  have p := Rat.pow_nonneg (n:=n) hp
  rw [constant_error]
  have h := Rat.mul_le_mul_of_nonneg_left hi.1 p
  constructor
  · have eq : (1-a)^n*(-M) = -((1-a)^n*M) := by grind
    rwa [eq] at h
  · exact Rat.mul_le_mul_of_nonneg_left hi.2 p

theorem noise_tail (a : K) (hn : 2-a ≠ 0) (n : Nat) :
    a/(2-a)-noiseSum a n = a/(2-a)*((1-a)^2)^n := by
  rw [noise_gain a hn n]
  grind

theorem one_step_error (a b y : K) :
    lowStep a y b-b=(1-a)*(y-b) := by
  simp [lowStep]; grind

theorem pole_range (a : Rat) (ha₀ : 0 < a) (ha₁ : a ≤ 1) :
    0 ≤ 1-a ∧ 1-a < 1 := by grind

-- Exact complex-transfer denominator is positive for a>0, w=1-cos >=0.
theorem transfer_denominator_positive (a w i : Rat)
    (ha : 0 < a) (ha₁ : a ≤ 1) (hw : 0 ≤ w) :
    0 < (a+(1-a)*w)^2+i^2 := by
  have p : 0 ≤ 1-a := by grind
  have mul := Rat.mul_nonneg p hw
  have re : 0 < a+(1-a)*w := by grind
  have square : 0 < (a+(1-a)*w)^2 := by
    rw [show (a+(1-a)*w)^2=(a+(1-a)*w)*(a+(1-a)*w) by grind]
    exact Rat.mul_pos re re
  have im : 0 ≤ i^2 := by
    rcases (Rat.le_total (a:=0) (b:=i)) with h | h
    · rw [show i^2=i*i by grind]
      exact Rat.mul_nonneg h h
    · have hn : 0 ≤ -i := by grind
      rw [show i^2=(-i)*(-i) by grind]
      exact Rat.mul_nonneg hn hn
  grind

attribute [local instance] Semiring.natCast
theorem total_ones (n : Nat) : total (fun _ => (1:K)) n = (Nat.cast n : K) := by
  induction n with
  | zero => rw [total, Semiring.natCast_zero]
  | succ n ih => rw [total, ih, Semiring.natCast_succ]

/-- The periodic Hann weights have coherent gain 1/2 when the cosine sum
    vanishes (all ordinary N>1 equally spaced full-period cosine samples). -/
theorem hann_gain (c : Nat → K) (n : Nat)
    (h : total c n = 0) (_two : (2:K) ≠ 0) :
    total (fun j => (1-c j)/2) n = (Nat.cast n : K)/2 := by
  have expand : (fun j => (1-c j)/2) =
      (fun j => (1/2)*(1:K)+(-1/2)*c j) := by funext j; grind
  rw [expand, total_add, total_scale, total_scale, total_ones, h]
  grind

-- Concrete coherent four-sample reference at quarter of sampling frequency.
def cos4 (j : Nat) : Rat := [1,0,-1,0].getD j 0
def sin4 (j : Nat) : Rat := [0,1,0,-1].getD j 0

theorem mixer_four_sample (a b : Rat) :
    total (fun j => 2*(a*cos4 j+b*sin4 j)*cos4 j) 4 / 4 = a ∧
    total (fun j => -2*(a*cos4 j+b*sin4 j)*sin4 j) 4 / 4 = -b := by
  apply mixer_calibration cos4 sin4 a b 4 4
  · decide
  · simp [total, cos4] <;> grind
  · simp [total, sin4] <;> grind
  · simp [total, cos4, sin4] <;> grind
  · decide

end MathKit.Signals
