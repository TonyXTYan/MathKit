import Std

/- Exact rational reference algorithms for finite probabilities and chains.
   The numerical implementations use rounded binary64; these theorems do
   not certify floating-point accumulation or PRNG independence. -/
namespace MathKit.Probability
open Lean.Grind

def total (f : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n+1 => total f n + f n

theorem total_congr (f g : Nat → Rat) (n : Nat)
    (h : ∀ i, i < n → f i = g i) : total f n = total g n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [total, total, ih (by intro i hi; exact h i (by omega)), h n (by omega)]

theorem total_add (f g : Nat → Rat) (n : Nat) :
    total (fun i => f i+g i) n = total f n+total g n := by
  induction n with
  | zero => simp [total]; grind
  | succ n ih => simp only [total, ih]; grind

theorem total_scale (f : Nat → Rat) (a : Rat) (n : Nat) :
    total (fun i => a*f i) n = a*total f n := by
  induction n with
  | zero => simp [total]
  | succ n ih => simp only [total, ih]; grind

theorem total_nonneg (f : Nat → Rat) (n : Nat) (h : ∀ i, i<n → 0≤f i) :
    0≤total f n := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    rw [total]
    exact Rat.add_nonneg (ih (by intro i hi; exact h i (by omega))) (h n (by omega))

theorem total_mono (f g : Nat → Rat) (n : Nat) (h : ∀ i, i<n → f i≤g i) :
    total f n≤total g n := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    rw [total,total]
    have h1 := ih (by intro i hi; exact h i (by omega))
    have h2 := h n (by omega)
    grind

theorem swap_total (f : Nat → Nat → Rat) (m n : Nat) :
    total (fun i => total (f i) m) n = total (fun j => total (fun i => f i j) n) m := by
  induction m with
  | zero =>
    simp only [total]
    induction n with
    | zero => rfl
    | succ n ih => simp only [total, ih]; grind
  | succ m ih => simp only [total,total_add,ih]

-- Finite distribution normalization. Scale before summing in binary64;
-- in exact arithmetic this is the normalization w_i / sum(w).
def normalize (w : Nat → Rat) (n : Nat) (i : Nat) := w i/total w n

theorem normalize_mass (w : Nat → Rat) (n : Nat) (hn : total w n ≠ 0) :
    total (normalize w n) n = 1 := by
  have h : total (normalize w n) n = (total w n)⁻¹*total w n := by
    calc
      total (normalize w n) n = total (fun i => (total w n)⁻¹*w i) n := by
        apply total_congr
        intro i hi
        unfold normalize
        grind
      _ = _ := total_scale _ _ _
  rw [h]
  grind

theorem normalize_nonneg (w : Nat → Rat) (n i : Nat)
    (hn : 0<total w n) (hi : 0≤w i) : 0≤normalize w n i := by
  unfold normalize
  rw [Rat.div_def]
  exact Rat.mul_nonneg hi (Rat.le_of_lt (Rat.inv_pos.mpr hn))

-- The cumulative sum and its upper endpoint under normalization.
def prefixMass (p : Nat → Rat) (k : Nat) := total p k
theorem prefix_monotone_step (p : Nat → Rat) (k : Nat) (h : 0≤p k) :
    prefixMass p k≤prefixMass p (k+1) := by
  unfold prefixMass
  rw [total]
  grind

theorem prefix_endpoint (w : Nat → Rat) (n : Nat) (hn : total w n ≠ 0) :
    prefixMass (normalize w n) n = 1 := normalize_mass w n hn

-- Exact half-open interval selector. The numerical code binary-searches
-- the cumulative endpoints. This reference subtracts weights successively.
def mass : List Rat → Rat
  | [] => 0
  | v::vs => v+mass vs

def cumulative : List Rat → Nat → Rat
  | _,0 => 0
  | [],_+1 => 0
  | v::vs,i+1 => v+cumulative vs i

def pick : List Rat → Rat → Option Nat
  | [],_ => none
  | v::vs,u => if u<v then some 0 else (pick vs (u-v)).map Nat.succ

theorem pick_interval (weights : List Rat) (u : Rat)
    (hw : ∀ v ∈ weights, 0≤v) (hu : 0≤u) (h : u<mass weights) :
    ∃ i, pick weights u=some i ∧ i<weights.length ∧
      cumulative weights i≤u ∧ u<cumulative weights (i+1) ∧ 0<weights.getD i 0 := by
  induction weights generalizing u with
  | nil => simp [mass] at h; grind
  | cons v vs ih =>
    have hv := hw v (by simp)
    by_cases hvu : u<v
    · refine ⟨0, by simp [pick,hvu], by simp, ?_, ?_, ?_⟩
      · simpa [cumulative] using hu
      · simp only [cumulative]; grind
      · simp only [List.getD_cons_zero]; grind
    · have htail : ∀ w ∈ vs, 0≤w := by intro w hm; exact hw w (by simp [hm])
      have u0 : 0≤u-v := by grind
      have ulim : u-v<mass vs := by simp [mass] at h; grind
      obtain ⟨i,hi,hr,hl,hh,hp⟩ := ih (u-v) htail u0 ulim
      refine ⟨i+1, ?_, ?_, ?_, ?_, ?_⟩
      · simp [pick,hvu,hi]
      · simp only [List.length_cons]; omega
      · simp only [cumulative]; grind
      · simp only [cumulative]; grind
      · simpa using hp

-- The LCG uses explicit arithmetic modulo 2^32. Bounded state after each
-- step does not establish independence, period or randomness quality.
def rngMod : Nat := 4294967296
def lcg (seed : Nat) : Nat := (1664525*seed+1013904223)%rngMod

theorem lcg_range (seed : Nat) : lcg seed<rngMod := by
  unfold lcg
  exact Nat.mod_lt _ (by decide)

def advance (seed : Nat) : Nat → Nat
  | 0 => seed
  | n+1 => lcg (advance seed n)

theorem advance_range (seed n : Nat) (h : seed<rngMod) : advance seed n<rngMod := by
  cases n with
  | zero => exact h
  | succ n => exact lcg_range _

-- Exact binomial probabilities from repeated Bernoulli convolution.
-- This independent reference is linked to mode-outward evaluation by the
-- adjacent probability identity, without dividing by p or (1-p).
attribute [local instance] Semiring.natCast

def shift (f : Nat → Rat) : Nat → Rat
  | 0 => 0
  | k+1 => f k

def binomial (p : Rat) : Nat → Nat → Rat
  | 0, k => if k=0 then 1 else 0
  | n+1,k => (1-p)*binomial p n k + p*shift (binomial p n) k

theorem shift_total (f : Nat → Rat) (n : Nat) : total (shift f) (n+1)=total f n := by
  induction n with
  | zero => simp [total,shift]; grind
  | succ n ih =>
    change total (shift f) (n+1)+f n = total f n+f n
    rw [ih]

theorem binomial_support (p : Rat) (n k : Nat) (h : n<k) : binomial p n k=0 := by
  induction n generalizing k with
  | zero => simp [binomial]; omega
  | succ n ih =>
    cases k with
    | zero => omega
    | succ k =>
      simp only [binomial,shift,ih (k+1) (by omega),ih k (by omega)]
      grind

theorem binomial_nonnegative (p : Rat) (n k : Nat) (hp : 0≤p) (hq : p≤1) :
    0≤binomial p n k := by
  induction n generalizing k with
  | zero => unfold binomial; split <;> grind
  | succ n ih =>
    unfold binomial
    have q : 0≤1-p := by grind
    apply Rat.add_nonneg (Rat.mul_nonneg q (ih k))
    apply Rat.mul_nonneg hp
    cases k with
    | zero => simp [shift]
    | succ k => exact ih k

theorem binomial_mass (p : Rat) (n : Nat) : total (binomial p n) (n+1)=1 := by
  induction n with
  | zero => simp [total,binomial]; grind
  | succ n ih =>
    have eq : total (binomial p (n+1)) (n+2) =
      total (fun k => (1-p)*binomial p n k+p*shift (binomial p n) k) (n+2) := by
      apply total_congr
      intro i hi
      rfl
    rw [eq,total_add,total_scale,total_scale,shift_total,ih]
    rw [total,ih,binomial_support p n (n+1) (by omega)]
    grind

theorem binomial_adjacent (p : Rat) (n k : Nat) :
    ((k:Rat)+1)*(1-p)*binomial p n (k+1) = ((n:Rat)-(k:Rat))*p*binomial p n k := by
  induction n generalizing k with
  | zero =>
    cases k <;> simp [binomial,Semiring.natCast_zero,Semiring.natCast_succ] <;> grind
  | succ n ih =>
    cases k with
    | zero =>
      have h := ih 0
      simp only [binomial, shift, Semiring.natCast_zero, Semiring.natCast_succ] at *
      grind
    | succ k =>
      have h1 := ih k
      have h2 := ih (k+1)
      simp only [binomial,shift,Semiring.natCast_succ]
      simp only [Semiring.natCast_succ] at h2
      grind

-- Population variance: exact weighted sum of squared deviations.
def expectation (x p : Nat → Rat) (n : Nat) := total (fun i => p i*x i) n
def variance (x p : Nat → Rat) (n : Nat) :=
  let m := expectation x p n
  total (fun i => p i*((x i-m)*(x i-m))) n

theorem variance_nonnegative (x p : Nat → Rat) (n : Nat)
    (hp : ∀ i, i<n → 0≤p i) : 0≤variance x p n := by
  unfold variance
  apply total_nonneg
  intro i hi
  apply Rat.mul_nonneg (hp i hi)
  by_cases h : 0≤x i-expectation x p n
  · exact Rat.mul_nonneg h h
  · have hneg : 0≤ -(x i-expectation x p n) := by grind
    have q := Rat.mul_nonneg hneg hneg
    have eq : (-(x i-expectation x p n))*(-(x i-expectation x p n)) =
        (x i-expectation x p n)*(x i-expectation x p n) := by grind
    rw [eq] at q
    exact q

-- Translation preserves the exact variance and shifts the expectation.
-- The numerical code computes centred deviations before returning its rounded mean.
theorem expectation_shift (x p : Nat → Rat) (n : Nat) (origin : Rat)
    (hm : total p n=1) :
    expectation (fun i => x i-origin) p n = expectation x p n-origin := by
  unfold expectation
  have h : total (fun i => p i*(x i-origin)) n =
      total (fun i => p i*x i + (-origin)*p i) n := by
    apply total_congr
    intro i hi
    grind
  rw [h,total_add,total_scale,hm]
  grind

theorem variance_shift (x p : Nat → Rat) (n : Nat) (origin : Rat)
    (hm : total p n=1) :
    variance (fun i => x i-origin) p n = variance x p n := by
  unfold variance
  rw [expectation_shift x p n origin hm]
  apply total_congr
  intro i hi
  grind

-- Welford's single update recentered sum-of-squares identity.
theorem welford_update (K : Type) [Field K] (n oldMean x m2 : K)
    (hn : n+1≠0) :
    let mean := oldMean+(x-oldMean)/(n+1)
    m2+n*(oldMean-mean)^2+(x-mean)^2 = m2+(x-oldMean)*(x-mean) := by
  dsimp
  grind

-- Row-stochastic exact multiplication (row distribution, column output).
def step (P : Nat → Nat → Rat) (p : Nat → Rat) (n j : Nat) :=
  total (fun i => p i*P i j) n
def stochastic (P : Nat → Nat → Rat) (n : Nat) :=
  (∀ i j, i<n → j<n → 0≤P i j) ∧ (∀ i, i<n → total (P i) n=1)

theorem step_nonnegative (P : Nat → Nat → Rat) (p : Nat → Rat) (n j : Nat)
    (hp : ∀ i, i<n → 0≤p i) (hs : stochastic P n) (hj : j<n) :
    0≤step P p n j := by
  apply total_nonneg
  intro i hi
  exact Rat.mul_nonneg (hp i hi) (hs.1 i j hi hj)

theorem step_mass (P : Nat → Nat → Rat) (p : Nat → Rat) (n : Nat)
    (hs : stochastic P n) : total (step P p n) n = total p n := by
  unfold step
  rw [swap_total (fun j i => p i*P i j)]
  apply total_congr
  intro i hi
  rw [total_scale, hs.2 i hi]
  grind

def propagate (P : Nat → Nat → Rat) (p : Nat → Rat) (n : Nat) : Nat → Nat → Rat
  | 0 => p
  | k+1 => step P (propagate P p n k) n

theorem propagate_invariants (P : Nat → Nat → Rat) (p : Nat → Rat) (n k : Nat)
    (hp : ∀ i, i<n → 0≤p i) (hs : stochastic P n) (hm : total p n=1) :
    (∀ j, j<n → 0≤propagate P p n k j) ∧ total (propagate P p n k) n=1 := by
  induction k with
  | zero => exact ⟨hp,hm⟩
  | succ k ih =>
    refine ⟨?_,?_⟩
    · intro j hj
      exact step_nonnegative P _ n j ih.1 hs hj
    · rw [propagate,step_mass P _ n hs,ih.2]

-- A certified stationary distribution stays fixed for any finite step count.
theorem stationary_iterates (P : Nat → Nat → Rat) (p : Nat → Rat) (n k j : Nat)
    (h : ∀ i, i<n → step P p n i=p i) (hj : j<n) :
    propagate P p n k j=p j := by
  induction k generalizing j with
  | zero => rfl
  | succ k ih =>
    rw [propagate,← h j hj]
    unfold step
    apply total_congr
    intro i hi
    rw [ih i hi]

-- Upper-bound certificate for truncated first-hitting expectation.
-- The target is absorbing for the first-hit cost, regardless of its row.
def truncatedHit (P : Nat → Nat → Rat) (n target : Nat) : Nat → Nat → Rat
  | 0,_ => 0
  | k+1,i => if i=target then 0 else 1+total (fun j => P i j*truncatedHit P n target k j) n

theorem hit_nonnegative (P : Nat → Nat → Rat) (n target k i : Nat)
    (hs : stochastic P n) (hi : i<n) : 0≤truncatedHit P n target k i := by
  induction k generalizing i with
  | zero => simp [truncatedHit]
  | succ k ih =>
    unfold truncatedHit
    split
    · simp
    · have h := total_nonneg (fun j => P i j*truncatedHit P n target k j) n
          (by intro j hj; exact Rat.mul_nonneg (hs.1 i j hi hj) (ih j hj))
      grind

theorem hit_monotone (P : Nat → Nat → Rat) (n target k i : Nat)
    (hs : stochastic P n) (hi : i<n) :
    truncatedHit P n target k i≤truncatedHit P n target (k+1) i := by
  induction k generalizing i with
  | zero => exact hit_nonnegative P n target 1 i hs hi
  | succ k ih =>
    by_cases e : i=target
    · simp only [truncatedHit, ite_eq_left e]; grind
    · change (if i=target then 0 else 1+total (fun j => P i j*truncatedHit P n target k j) n) ≤
        (if i=target then 0 else 1+total (fun j => P i j*truncatedHit P n target (k+1) j) n)
      rw [ite_eq_right e,ite_eq_right e]
      apply Rat.add_le_add_left.mpr
      apply total_mono
      intro j hj
      have a := hs.1 i j hi hj
      have b := ih j hj
      have c := Rat.mul_nonneg a (show 0≤truncatedHit P n target (k+1) j-truncatedHit P n target k j by grind)
      grind

theorem hitting_certificate (P : Nat → Nat → Rat) (n target k i : Nat)
    (h : Nat → Rat) (hs : stochastic P n) (hi : i<n)
    (hh : ∀ j, j<n → 0≤h j) (ht : h target=0)
    (he : ∀ j, j<n → j≠target → h j=1+total (fun l => P j l*h l) n) :
    truncatedHit P n target k i≤h i := by
  induction k generalizing i with
  | zero => exact hh i hi
  | succ k ih =>
    unfold truncatedHit
    split
    · rename_i e
      subst i
      rw [ht]
      grind
    · rename_i e
      rw [he i hi e]
      have bound := total_mono
        (fun j => P i j*truncatedHit P n target k j)
        (fun j => P i j*h j) n
        (by intro j hj
            have a := hs.1 i j hi hj
            have b := ih j hj
            have c := Rat.mul_nonneg a (show 0≤h j-truncatedHit P n target k j by grind)
            grind)
      grind

-- Explicit periodic counterexample: the two-state deterministic swap.
def twoCycle (i j : Nat) : Rat := if i=j then 0 else 1

theorem two_cycle_step (p : Nat → Rat) :
    step twoCycle p 2 0=p 1 ∧ step twoCycle p 2 1=p 0 := by
  simp [step,total,twoCycle]
  grind

theorem two_cycle_two_steps (p : Nat → Rat) :
    propagate twoCycle p 2 2 0=p 0 ∧ propagate twoCycle p 2 2 1=p 1 := by
  simp only [propagate]
  have h1 := two_cycle_step p
  have h2 := two_cycle_step (step twoCycle p 2)
  grind

-- One transient state with probability q of hitting on each step.
-- The exact residual after k truncated steps is (1-q)^k; q=0 is a
-- concrete infinite-hitting-time counterexample (linear truncation).
def geometricHit (q : Rat) : Nat → Rat
  | 0 => 0
  | k+1 => 1+(1-q)*geometricHit q k

theorem geometric_hit_identity (q : Rat) (k : Nat) :
    q*geometricHit q k = 1-(1-q)^k := by
  induction k with
  | zero => simp [geometricHit,Semiring.pow_zero]; grind
  | succ k ih =>
    rw [geometricHit,Semiring.pow_succ]
    calc
      q*(1+(1-q)*geometricHit q k) = q+(1-q)*(q*geometricHit q k) := by grind
      _ = _ := by rw [ih]; grind

theorem geometric_hit_zero (k : Nat) : geometricHit 0 k=(k:Rat) := by
  induction k with
  | zero => rfl
  | succ k ih => rw [geometricHit,ih,Semiring.natCast_succ]; grind

-- Two-state mixing spectrum: if a+b ≠ 0, the deviation from the
-- stationary first-state mass b/(a+b) is multiplied by 1-a-b at each step.
def twoStep (a b x : Rat) := (1-a)*x+b*(1-x)
def twoPropagate (a b x : Rat) : Nat → Rat
  | 0 => x
  | k+1 => twoStep a b (twoPropagate a b x k)

theorem two_step_difference (a b x y : Rat) :
    twoStep a b x-twoStep a b y = (1-a-b)*(x-y) := by
  unfold twoStep
  grind

theorem two_stationary (a b : Rat) (hn : a+b≠0) :
    twoStep a b (b/(a+b)) = b/(a+b) := by
  unfold twoStep
  grind

theorem two_mixing_identity (a b x : Rat) (k : Nat) (hn : a+b≠0) :
    twoPropagate a b x k-b/(a+b) = (1-a-b)^k*(x-b/(a+b)) := by
  induction k with
  | zero => simp [twoPropagate,Semiring.pow_zero]
  | succ k ih =>
    rw [twoPropagate,← two_stationary a b hn, two_step_difference]
    rw [two_stationary a b hn, ih, Semiring.pow_succ]
    grind

end MathKit.Probability
