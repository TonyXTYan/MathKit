import Std

namespace FiniteCumulantTilt

/-- Exact weighted rows (support value, nonnegative weight). -/
abbrev Row := Rat × Rat

def mass : List Row → Rat
  | [] => 0
  | (_,w)::t => w + mass t

def moment : List Row → Rat
  | [] => 0
  | (x,w)::t => x*w + moment t

def second : List Row → Rat
  | [] => 0
  | (x,w)::t => x*x*w + second t

def centered : List Row → Rat → Rat
  | [], _ => 0
  | (x,w)::t, m => (x-m)*w + centered t m

def centeredSquare : List Row → Rat → Rat
  | [], _ => 0
  | (x,w)::t, m => (x-m)*(x-m)*w + centeredSquare t m

theorem centered_identity (xs : List Row) (m : Rat) :
    centered xs m = moment xs - m * mass xs := by
  induction xs with
  | nil => simp [centered,moment,mass];grind
  | cons h t ih =>
    rcases h with ⟨x,w⟩
    simp [centered,moment,mass,ih]
    grind

theorem centered_zero (xs : List Row) (m : Rat) (h : moment xs=m*mass xs) :
    centered xs m=0 := by
  rw [centered_identity,h]
  grind

theorem centeredSquare_identity (xs : List Row) (m : Rat) :
    centeredSquare xs m = second xs - 2*m*moment xs + m*m*mass xs := by
  induction xs with
  | nil => simp [centeredSquare,second,moment,mass];grind
  | cons h t ih =>
    rcases h with ⟨x,w⟩
    simp [centeredSquare,second,moment,mass,ih]
    grind

theorem centeredSquare_at_mean (xs : List Row) (m : Rat)
    (h : moment xs=m*mass xs) :
    centeredSquare xs m = second xs - m*m*mass xs := by
  rw [centeredSquare_identity,h]
  grind

theorem centeredSquare_nonnegative (xs : List Row) (m : Rat)
    (hw : ∀ r ∈ xs, 0 ≤ r.2) : 0 ≤ centeredSquare xs m := by
  induction xs with
  | nil => simp [centeredSquare] <;> decide +kernel
  | cons h t ih =>
    rcases h with ⟨x,w⟩
    have h1 : 0 ≤ w := hw (x,w) (by simp)
    have h2 : ∀ r ∈ t, 0 ≤ r.2 := by
      intro r hr
      exact hw r (by simp [hr])
    have h3 : 0 ≤ (x-m)*(x-m) := by
      rcases Rat.nonneg_total (x-m) with hp | hn
      · exact Rat.mul_nonneg hp hp
      · have hh := Rat.mul_nonneg hn hn
        grind
    have h4 := Rat.mul_nonneg h3 h1
    simp only [centeredSquare]
    exact Rat.add_nonneg h4 (ih h2)

theorem centeredSquare_positive_of_witness (xs : List Row) (m : Rat)
    (hw : ∀ r ∈ xs, 0 ≤ r.2) (hn : ∃ r ∈ xs, 0 < r.2 ∧ r.1 ≠ m) :
    0 < centeredSquare xs m := by
  induction xs with
  | nil => simp at hn
  | cons r t ih =>
    rcases r with ⟨x,w⟩
    have ht : ∀ r ∈ t, 0 ≤ r.2 := by intro r hr;exact hw r (by simp [hr])
    have tailNonneg := centeredSquare_nonnegative t m ht
    have h0 : 0 ≤ centeredSquare [(x,w)] m := by
      apply centeredSquare_nonnegative
      intro a ha
      simp at ha
      subst a
      exact hw (x,w) (by simp)
    have h0' : 0 ≤ (x-m)*(x-m)*w := by
      simp [centeredSquare] at h0
      grind
    obtain ⟨a,ha,hpos,hne⟩ := hn
    simp only [List.mem_cons] at ha
    rcases ha with rfl | ha
    · have hz : x-m ≠ 0 := by grind
      have hsq : 0 < (x-m)*(x-m) := by
        rcases Rat.nonneg_total (x-m) with hp | hn
        · have hh : 0 < x-m := by grind
          exact Rat.mul_pos hh hh
        · have hh : 0 < -(x-m) := by grind
          have h := Rat.mul_pos hh hh
          grind
      have hterm := Rat.mul_pos hsq hpos
      simp [centeredSquare]
      grind
    · have htail := ih ht ⟨a,ha,hpos,hne⟩
      simp [centeredSquare]
      grind

theorem mass_nonnegative (xs : List Row) (hw : ∀ r ∈ xs, 0 ≤ r.2) :
    0 ≤ mass xs := by
  induction xs with
  | nil => simp [mass] <;> decide +kernel
  | cons r t ih =>
    rcases r with ⟨x,w⟩
    have h1 : 0 ≤ w := hw (x,w) (by simp)
    have h2 : ∀ r ∈ t, 0 ≤ r.2 := by intro r hr;exact hw r (by simp [hr])
    exact Rat.add_nonneg h1 (ih h2)

def scaleWeights (xs : List Row) (k : Rat) : List Row :=
  xs.map (fun (x,w) => (x,k*w))

theorem mass_scale (xs : List Row) (k : Rat) :
    mass (scaleWeights xs k)=k*mass xs := by
  induction xs with
  | nil => simp [mass,scaleWeights] <;> grind
  | cons r t ih =>
    rcases r with ⟨x,w⟩
    simp [mass,scaleWeights] at *
    rw [ih]
    grind

theorem moment_scale (xs : List Row) (k : Rat) :
    moment (scaleWeights xs k)=k*moment xs := by
  induction xs with
  | nil => simp [moment,scaleWeights] <;> grind
  | cons r t ih =>
    rcases r with ⟨x,w⟩
    simp [moment,scaleWeights] at *
    rw [ih]
    grind

theorem normalized_mass (xs : List Row) (k : Rat) (hk : k*mass xs=1) :
    mass (scaleWeights xs k)=1 := by rw [mass_scale,hk]

/-- Exact finite supplied exponential-factor reference; transcendental
    equality of factors to exp(theta*x) is an external hypothesis. -/
def tilt : List (Rat × Rat × Rat) → List Row
  | [] => []
  | (x,w,f)::t => (x,w*f)::tilt t

theorem tilt_length (xs : List (Rat × Rat × Rat)) :
    (tilt xs).length=xs.length := by
  induction xs with
  | nil => rfl
  | cons r t ih => rcases r with ⟨x,w,f⟩;simp [tilt,ih]

theorem tilt_nonnegative (xs : List (Rat × Rat × Rat))
    (h : ∀ r ∈ xs, 0 ≤ r.2.1 ∧ 0 ≤ r.2.2) :
    ∀ r ∈ tilt xs, 0 ≤ r.2 := by
  induction xs with
  | nil => simp [tilt]
  | cons r t ih =>
    rcases r with ⟨x,w,f⟩
    have hr := h (x,w,f) (by simp)
    have ht : ∀ r ∈ t, 0 ≤ r.2.1 ∧ 0 ≤ r.2.2 := by
      intro r hr
      exact h r (by simp [hr])
    intro a ha
    simp only [tilt,List.mem_cons] at ha
    rcases ha with rfl | ha
    · exact Rat.mul_nonneg hr.1 hr.2
    · exact ih ht a ha

/-- Algebraic fluctuation identity behind d/dtheta E_theta[X] = Var_theta[X].
    Given Z>0 and M=mean*Z, supplied moments satisfy this exact numerator. -/
theorem derivative_variance_numerator (z m q mean : Rat) (hm : m=mean*z) :
    q*z-m*m = z*(q-mean*mean*z) := by rw [hm];grind

theorem derivative_numerator_nonnegative (xs : List Row) (mean : Rat)
    (hm : moment xs=mean*mass xs) (hw : ∀ r ∈ xs, 0 ≤ r.2) :
    0 ≤ second xs*mass xs-moment xs*moment xs := by
  rw [derivative_variance_numerator _ _ _ _ hm]
  rw [← centeredSquare_at_mean xs mean hm]
  exact Rat.mul_nonneg (mass_nonnegative xs hw) (centeredSquare_nonnegative xs mean hw)

/-- Exact finite log-ratio sum given log(q_i/p_i) = theta*x_i - logZ. -/
def logRatioSum : List Row → Rat → Rat → Rat
  | [],_,_ => 0
  | (x,w)::t,theta,lz => w*(theta*x-lz)+logRatioSum t theta lz

theorem logRatio_identity (xs : List Row) (theta lz : Rat) :
    logRatioSum xs theta lz = theta*moment xs-lz*mass xs := by
  induction xs with
  | nil => simp [logRatioSum,moment,mass];grind
  | cons r t ih =>
    rcases r with ⟨x,w⟩
    simp [logRatioSum,moment,mass,ih]
    grind

theorem rate_identity (xs : List Row) (theta lz : Rat) (h : mass xs=1) :
    logRatioSum xs theta lz = theta*moment xs-lz := by
  rw [logRatio_identity,h]
  grind

/-- Exact midpoint reference: bracket is for a supplied monotone moment map. -/
def midpoint (lo hi : Rat) : Rat := (lo+hi)/2

def inverseStep (lo hi target : Rat) (f : Rat → Rat) : Rat × Rat :=
  let mid := midpoint lo hi
  if f mid < target then (mid,hi) else (lo,mid)

theorem midpoint_inside (lo hi : Rat) (h : lo≤hi) :
    lo≤midpoint lo hi ∧ midpoint lo hi≤hi := by
  unfold midpoint
  grind

theorem inverseStep_bracket (lo hi target : Rat) (f : Rat → Rat)
    (hl : f lo≤target) (hh : target≤f hi) :
    f (inverseStep lo hi target f).1 ≤ target ∧ target ≤ f (inverseStep lo hi target f).2 := by
  simp only [inverseStep]
  split
  · exact ⟨Rat.le_of_lt (by assumption),hh⟩
  · constructor
    · exact hl
    · grind

theorem inverseStep_width (lo hi target : Rat) (f : Rat → Rat) :
    (inverseStep lo hi target f).2-(inverseStep lo hi target f).1 = (hi-lo)/2 := by
  by_cases h : f ((lo+hi)/2)<target
  · simp [inverseStep,midpoint,h];grind
  · simp [inverseStep,midpoint,h];grind

def inverseFuel (f : Rat → Rat) (target : Rat) : Nat → Rat × Rat → Rat × Rat
  | 0,b => b
  | n+1,b => inverseFuel f target n (inverseStep b.1 b.2 target f)

theorem inverseFuel_bracket (f : Rat → Rat) (target : Rat) (n : Nat) (b : Rat × Rat)
    (hl : f b.1≤target) (hh : target≤f b.2) :
    f (inverseFuel f target n b).1≤target ∧ target≤f (inverseFuel f target n b).2 := by
  induction n generalizing b with
  | zero => exact ⟨hl,hh⟩
  | succ n ih =>
    have h := inverseStep_bracket b.1 b.2 target f hl hh
    exact ih (inverseStep b.1 b.2 target f) h.1 h.2

example : centered [(-1,1),(0,2),(2,4)] 1 = 0 := by decide +kernel
example : centeredSquare [(-1,1),(0,2),(2,4)] 1 = 10 := by decide +kernel
example : tilt [(1,2,3),(4,5,6)] = [(1,6),(4,30)] := by decide +kernel
end FiniteCumulantTilt
