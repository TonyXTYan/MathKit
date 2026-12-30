import Std

/- Exact algebra behind the two periodic-curve algorithms. Time and phase
   are in turns here (phase in radians is divided by 2π). -/
namespace MathKit.Fourier
open Lean.Grind
variable {K : Type} [Field K]

def lissajous (wave : K → K) (t p q phase : K) :=
  (wave (p*t + phase), wave (q*t))

attribute [local instance] Semiring.natCast

-- Unit periodicity propagates to full turns in either direction.
theorem turns (wave : K → K) (period : ∀ t, wave (t+1) = wave t) (n : Nat) (t : K) :
    wave (t + (n:K)) = wave t ∧ wave (t - (n:K)) = wave t := by
  have forward (m : Nat) (x : K) : wave (x + (m:K)) = wave x := by
    induction m with
    | zero => rw [Semiring.natCast_zero, Semiring.add_zero]
    | succ m ih =>
      rw [Semiring.natCast_succ, ← Semiring.add_assoc, period, ih]
  have back := forward n (t - (n:K))
  rw [show t - (n:K) + (n:K) = t by grind] at back
  exact ⟨forward n t, back.symm⟩

-- For integer frequencies p,q, the step d = 1/gcd(p,q) advances both
-- oscillators by integral turns. Use only those two periodicity laws.
theorem closes (wave : K → K) (t p q phase d : K)
    (hp : ∀ x, wave (x+p*d) = wave x) (hq : ∀ x, wave (x+q*d) = wave x) :
    lissajous wave (t+d) p q phase = lissajous wave t p q phase := by
  unfold lissajous
  rw [show p*(t+d)+phase = p*t+phase+p*d by grind,
      show q*(t+d) = q*t+q*d by grind, hp, hq]

-- A common whole number of turns closes the curve, also for negative counts.
theorem integral_advance (wave : K → K) (period : ∀ t, wave (t+1) = wave t)
    (t p q phase d : K) (m n : Nat)
    (hp : p*d = (m:K) ∨ p*d = -(m:K)) (hq : q*d = (n:K) ∨ q*d = -(n:K)) :
    lissajous wave (t+d) p q phase = lissajous wave t p q phase := by
  apply closes
  · intro x
    have := turns wave period m x
    grind
  · intro x
    have := turns wave period n x
    grind

-- Each axis is a difference of opposite rotations. For i² = -1 the
-- imaginary axis of the complex signal cancels the second sine's i.
theorem four_terms (i a b c d : K) (hi : i^2 = -1) :
    (a-b)/(2*i) + i*((c-d)/(2*i)) =
      (-i*a)/2 + (i*b)/2 + c/2 - d/2 := by
  have inv : i ≠ 0 := by grind
  grind

def signedBin (n k : Nat) : Int := if 2*k ≤ n then k else (k : Int) - n

theorem bin_range (n k : Nat) (hk : k < n) :
    -(n : Int) < 2 * signedBin n k ∧ 2 * signedBin n k ≤ n := by
  unfold signedBin
  split <;> omega

theorem nyquist (m : Nat) : signedBin (2*m) m = m := by simp [signedBin]

-- For a root w and its inverse v, evaluating a negative bin with v
-- agrees with evaluating the corresponding unsigned bin with w.
theorem alias_bin (w v : K) (n k : Nat) (hk : k ≤ n)
    (root : w^n = 1) (inverse : w*v = 1) : v^(n-k) = w^k := by
  calc
    v^(n-k) = w^n * v^(n-k) := by rw [root]; grind
    _ = w^k * (w*v)^(n-k) := by
      rw [CommSemiring.mul_pow, ← Semiring.mul_assoc, ← Semiring.pow_add, Nat.add_sub_of_le hk]
    _ = w^k := by rw [inverse, Semiring.one_pow]; grind

def total (f : Nat → K) : Nat → K
  | 0 => 0
  | n+1 => total f n + f n

theorem total_add (f g : Nat → K) (n : Nat) :
    total (fun k => f k + g k) n = total f n + total g n := by
  induction n with
  | zero => simp only [total]; grind
  | succ n ih => simp only [total, ih]; grind

theorem total_scale (f : Nat → K) (n : Nat) (a : K) :
    total (fun k => f k * a) n = total f n * a := by
  induction n with
  | zero => simp only [total]; grind
  | succ n ih => simp only [total, ih]; grind

theorem swap (f : Nat → Nat → K) (m n : Nat) :
    total (fun k => total (f k) m) n =
    total (fun j => total (fun k => f k j) n) m := by
  induction m with
  | zero =>
    simp only [total]
    induction n with
    | zero => rfl
    | succ n ih => simp only [total, ih]; grind
  | succ m ih => simp only [total, total_add, ih]

theorem geometric (z : K) (n : Nat) :
    total (fun k => z^k) n * (z-1) = z^n - 1 := by
  induction n with
  | zero => rw [total, Semiring.pow_zero]; grind
  | succ n ih => rw [total, Semiring.pow_succ]; grind

theorem root_sum (z : K) (n : Nat) (root : z^n = 1) (hne : z ≠ 1) :
    total (fun k => z^k) n = 0 := by
  have h := geometric z n
  rw [root] at h
  grind


theorem ones (n : Nat) : total (fun _ => (1:K)) n = (Nat.cast n : K) := by
  induction n with
  | zero => rw [total, Semiring.natCast_zero]
  | succ n ih => rw [total, ih, Semiring.natCast_succ]

-- w j and v j are positive and negative sample phases exp(±2πij/n).
def coefficient (v x : Nat → K) (n k : Nat) :=
  total (fun j => v j ^ k * x j) n / (Nat.cast n : K)

def synthesise (w c : Nat → K) (n i : Nat) :=
  total (fun k => c k * w i ^ k) n

theorem invert (w v x : Nat → K) (n i : Nat) (hn : (Nat.cast n : K) ≠ 0) (hi : i < n)
    (root : ∀ j, j < n → (v j * w i)^n = 1)
    (distinct : ∀ j, j < n → (v j * w i = 1 ↔ j = i)) :
    synthesise w (coefficient v x n) n i = x i := by
  let f := fun (k j : Nat) => (v j * w i)^k * (x j / (Nat.cast n : K))
  have expand (k : Nat) : coefficient v x n k * w i ^ k = total (f k) n := by
    unfold coefficient
    have h (b : Nat) :
        total (fun j => v j ^ k * x j) b / (Nat.cast n : K) * w i ^ k = total (f k) b := by
      induction b with
      | zero => rw [total, total]; grind
      | succ b ih =>
        rw [total, total]
        unfold f
        rw [CommSemiring.mul_pow]
        grind
    exact h n
  unfold synthesise
  simp only [expand]
  rw [swap]
  have select (m : Nat) (hm : m ≤ n) :
      total (fun j => total (fun k => f k j) n) m = if i < m then x i else 0 := by
    induction m with
    | zero => simp [total]
    | succ m ih =>
      rw [total, ih (by omega)]
      have lt : m < n := by omega
      unfold f
      rw [total_scale]
      by_cases h : m = i
      · subst m
        have powers : (fun k : Nat => (1:K)^k) = (fun _ => (1:K)) := by
          funext k
          exact Semiring.one_pow k
        simp only [(distinct i hi).mpr rfl, powers, ones,
          Nat.lt_irrefl, Nat.lt_succ_self, ite_false, ite_true]
        grind
      · rw [root_sum _ n (root m lt) (mt (distinct m lt).mp h)]
        simp only [show i < m+1 ↔ i < m by omega]
        grind
  rw [select n (by omega), ite_eq_left hi]

/- Real-spectrum consumers reuse the transform and its inverse above.
   Bilinear Parseval is the complex-conjugate identity when y and w are
   respectively the conjugates of x and v. -/
theorem total_div (f : Nat → K) (n : Nat) (a : K) :
    total (fun k => f k / a) n = total f n / a := by
  induction n with
  | zero => simp only [total]; grind
  | succ n ih => simp only [total, ih]; grind

theorem adjoint (v x c : Nat → K) (n : Nat) :
    total (fun k => coefficient v x n k * c k) n =
      total (fun j => x j * synthesise v c n j) n / (Nat.cast n : K) := by
  have expand (k : Nat) : coefficient v x n k * c k =
      total (fun j => (v j ^ k * x j * c k) / (Nat.cast n : K)) n := by
    unfold coefficient
    rw [← total_div, ← total_scale]
    congr 1
    funext j
    grind
  simp only [expand]
  rw [swap, ← total_div]
  congr 1
  funext j
  rw [total_div]
  unfold synthesise
  have h : total (fun k => v j ^ k * x j * c k) n =
      total (fun k => c k * v j ^ k) n * x j := by
    rw [← total_scale]
    congr 1
    funext k
    grind
  rw [h]
  grind

theorem parseval_bilinear (v w x y : Nat → K) (n : Nat)
    (hn : (Nat.cast n : K) ≠ 0)
    (root : ∀ i j, i < n → j < n → (w j * v i)^n = 1)
    (distinct : ∀ i j, i < n → j < n → (w j * v i = 1 ↔ j = i)) :
    total (fun k => coefficient v x n k * coefficient w y n k) n =
      total (fun j => x j * y j) n / (Nat.cast n : K) := by
  rw [adjoint]
  congr 1
  have bound (m : Nat) (hm : m ≤ n) :
      total (fun j => x j * synthesise v (coefficient w y n) n j) m =
      total (fun j => x j * y j) m := by
    induction m with
    | zero => rfl
    | succ m ih =>
      rw [total, total, ih (by omega)]
      have lt : m < n := by omega
      rw [invert v w y n m hn lt (root m · lt ·) (distinct m · lt ·)]
  exact bound n (by omega)

theorem alias_integer_period (w : K) (n k m : Nat) (root : w^n=1) :
    w^(k+n*m) = w^k := by
  have h : w^(n*m)=1 := by
    induction m with
    | zero => simp [Semiring.pow_zero]
    | succ m ih => rw [Nat.mul_succ, Semiring.pow_add, ih, root]; grind
  rw [Semiring.pow_add, h]
  grind

end MathKit.Fourier
