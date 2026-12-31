import Std

/- Exact reference and checkers corresponding to the bounded probability APIs.
   Not a proof of binary64 special functions, convergence, or PRNG randomness. -/
namespace MathKit.ContinuousProbability
open Lean.Grind

def mod32 : Nat := 2^32
def step (s : Nat) : Nat := (1664525*s+1013904223)%mod32
def numerator (s : Nat) : Nat := 2*step s+1
def denominator : Nat := 2*mod32

theorem step_range (s : Nat) : step s<mod32 := by
  unfold step
  apply Nat.mod_lt
  decide

theorem midpoint_numerator_pos (s : Nat) : 0<numerator s := by
  unfold numerator
  omega

theorem midpoint_numerator_lt (s : Nat) : numerator s<denominator := by
  unfold numerator denominator
  have h:=step_range s
  omega

def advance (s : Nat) : Nat → Nat
  | 0 => s
  | n+1 => step (advance s n)

theorem advance_add (s a b : Nat) : advance s (a+b)=advance (advance s a) b := by
  induction b with
  | zero => rfl
  | succ b ih => simp [advance,ih]

def draws (s : Nat) : Nat → List Nat
  | 0 => []
  | n+1 => draws s n ++ [numerator (advance s n)]

theorem draws_length (s n : Nat) : (draws s n).length=n := by
  induction n with
  | zero => rfl
  | succ n ih => simp [draws,ih]

theorem draws_split (s a b : Nat) : draws s (a+b)=draws s a ++ draws (advance s a) b := by
  induction b with
  | zero => simp [draws]
  | succ b ih => simp [draws,ih,advance_add,List.append_assoc]

def massPrefix (mass : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n+1 => massPrefix mass n+mass n

theorem prefix_mono (mass : Nat → Rat) (h : ∀ i,0≤mass i) (a b : Nat) (hab:a≤b) :
    massPrefix mass a≤massPrefix mass b := by
  induction b with
  | zero => have e:a=0:=by omega
            rw [e]
            exact Rat.le_refl
  | succ b ih =>
    by_cases e:a=b+1
    · simp [e]
    · have k:=ih (by omega)
      have hn:=h b
      simp only [massPrefix]
      grind

def edge (mass : Nat → Rat) (k : Nat) : Rat := massPrefix mass (k+1)

def quantileCert (mass : Nat → Rat) (p : Rat) (k : Nat) : Bool :=
  decide (p≤edge mass k ∧ (k=0 ∨ massPrefix mass k<p))

theorem quantile_sound (mass : Nat → Rat) (h : ∀ i, 0≤mass i)
    (p : Rat) (k : Nat) (hc : quantileCert mass p k=true) :
    p≤edge mass k ∧ ∀ j, j<k → edge mass j<p := by
  simp only [quantileCert,decide_eq_true_eq] at hc
  refine ⟨hc.1,?_⟩
  intro j hj
  rcases hc.2 with hz|hl
  · omega
  · have hm:=prefix_mono mass h (j+1) k (by omega)
    unfold edge
    grind

theorem quantile_complete (mass : Nat → Rat) (p : Rat) (k : Nat)
    (hi:p≤edge mass k) (lo:∀ j,j<k→edge mass j<p) :
    quantileCert mass p k=true := by
  simp only [quantileCert,decide_eq_true_eq]
  refine ⟨hi,?_⟩
  by_cases hk:k=0
  · exact Or.inl hk
  · right
    have h:=lo (k-1) (by omega)
    unfold edge at h
    have e:k-1+1=k:=by omega
    rw [e] at h
    exact h

/- Search over massPrefix lengths: edge at length k+1 is CDF through outcome k.
   Lower massPrefix below p, upper massPrefix at/above p. -/
def bisect (mass : Nat→Rat) (p : Rat) (lo hi : Nat) : Nat → Nat×Nat
  | 0 => (lo,hi)
  | fuel+1 => if hi≤lo+1 then (lo,hi) else
    let m:=lo+(hi-lo)/2
    if p≤massPrefix mass m then bisect mass p lo m fuel
    else bisect mass p m hi fuel

theorem bisect_bounds (mass : Nat→Rat) (p : Rat) (lo hi fuel : Nat)
    (hlo : massPrefix mass lo<p) (hhi:p≤massPrefix mass hi) (ord:lo<hi) :
    let b:=bisect mass p lo hi fuel
    massPrefix mass b.1<p ∧ p≤massPrefix mass b.2 ∧ b.1<b.2 := by
  induction fuel generalizing lo hi with
  | zero => exact ⟨hlo,hhi,ord⟩
  | succ fuel ih =>
    simp only [bisect]
    split
    · exact ⟨hlo,hhi,ord⟩
    · split
      · apply ih
        · exact hlo
        · assumption
        · omega
      · apply ih
        · grind
        · exact hhi
        · omega

theorem bisect_width (mass : Nat→Rat) (p : Rat) (lo hi fuel : Nat)
    (ord:lo<hi) (enough:hi-lo≤2^fuel) :
    let b:=bisect mass p lo hi fuel
    b.2=b.1+1 := by
  induction fuel generalizing lo hi with
  | zero => simp only [bisect,Nat.pow_zero] at *;omega
  | succ fuel ih =>
    rw [Nat.pow_succ] at enough
    simp only [bisect]
    split
    · omega
    · split
      · apply ih <;> omega
      · apply ih <;> omega

theorem bisect_quantile (mass : Nat→Rat) (p : Rat) (lo hi fuel : Nat)
    (hlo : massPrefix mass lo<p) (hhi:p≤massPrefix mass hi) (ord:lo<hi)
    (enough:hi-lo≤2^fuel) :
    quantileCert mass p (bisect mass p lo hi fuel).1=true := by
  have h:=bisect_bounds mass p lo hi fuel hlo hhi ord
  have w:=bisect_width mass p lo hi fuel ord enough
  dsimp only at h w
  unfold quantileCert
  apply _root_.decide_eq_true
  refine ⟨?_,Or.inr h.1⟩
  unfold edge
  rw [←w]
  exact h.2.1

/- Exact Poisson *relative* weights (common positive exp(-lambda) factor
   is external). Finite prefixes not mistaken for the infinite law. -/
def poissonWeight (l : Rat) : Nat→Rat
  | 0 => 1
  | k+1 => poissonWeight l k*l/(k+1:Nat)

theorem poisson_weight_nonneg (l : Rat) (hl:0≤l) (k : Nat) :
    0≤poissonWeight l k := by
  induction k with
  | zero => simp [poissonWeight]; grind
  | succ k ih =>
    simp only [poissonWeight]
    have h:(0:Rat)<(k+1:Nat):=by exact_mod_cast Nat.zero_lt_succ k
    change 0≤poissonWeight l k*l*((k+1:Nat):Rat)⁻¹
    exact Rat.mul_nonneg (Rat.mul_nonneg ih hl) (Rat.le_of_lt (Rat.inv_pos.mpr h))

/- Exact sums and standardized sample mean sufficient statistic under
   finite deterministic inputs. Probabilistic Gaussian coverage needs IID
   Gaussian hypotheses external to this finite reference. -/
def sumRat (xs : List Rat) : Rat := xs.foldl (·+·) 0

theorem sum_fold (xs : List Rat) (a : Rat) :
    xs.foldl (·+·) a=a+sumRat xs := by
  induction xs generalizing a with
  | nil => simp [sumRat]; grind
  | cons x xs ih =>
    simp only [List.foldl_cons, sumRat]
    rw [ih (a+x),ih (0+x)]
    grind

theorem sum_append (a b : List Rat) : sumRat (a++b)=sumRat a+sumRat b := by
  simp only [sumRat,List.foldl_append]
  exact sum_fold b (sumRat a)

def mean (xs : List Rat) : Rat := sumRat xs/xs.length

theorem sum_translation (xs : List Rat) (a : Rat) :
    sumRat (xs.map (·+a))=sumRat xs+(xs.length:Rat)*a := by
  induction xs with
  | nil => simp [sumRat]; grind
  | cons x xs ih =>
    simp only [List.map_cons,List.length_cons,sumRat,List.foldl_cons]
    rw [sum_fold (xs.map (·+a)),sum_fold xs]
    change 0+(x+a)+sumRat (xs.map (·+a))=0+x+sumRat xs+((xs.length+1:Nat):Rat)*a
    rw [ih]
    push_cast
    grind

theorem mean_translation (xs : List Rat) (a : Rat) (hn:xs.length≠0) :
    mean (xs.map (·+a))=mean xs+a := by
  simp only [mean,List.length_map,sum_translation]
  have nz:(xs.length:Rat)≠0:=by exact_mod_cast hn
  grind

def covered (bound : Rat) (xs : List Rat) : Nat :=
  (xs.filter (fun x => decide (-bound≤x ∧ x≤bound))).length

theorem covered_le (bound : Rat) (xs : List Rat) : covered bound xs≤xs.length := by
  unfold covered
  exact List.length_filter_le _ _

theorem coverage_in_unit (bound : Rat) (xs : List Rat) (hn:xs.length≠0) :
    0≤(covered bound xs:Rat)/xs.length ∧ (covered bound xs:Rat)/xs.length≤1 := by
  have den:(0:Rat)<(xs.length:Nat):=by exact_mod_cast Nat.pos_of_ne_zero hn
  have num:(0:Rat)≤(covered bound xs:Nat):=Rat.natCast_nonneg
  have numden:(covered bound xs:Rat)≤(xs.length:Rat):=by exact_mod_cast covered_le bound xs
  constructor
  · exact Rat.mul_nonneg num (Rat.le_of_lt (Rat.inv_pos.mpr den))
  · have h:=Rat.mul_le_mul_of_nonneg_right numden (Rat.le_of_lt (Rat.inv_pos.mpr den))
    have nz:(xs.length:Rat)≠0:=by exact_mod_cast hn
    have eq:=Rat.mul_inv_cancel (xs.length:Rat) nz
    grind

#eval draws 42 3
#eval quantileCert (fun i => if i=0 then 1/3 else if i=1 then 2/3 else 0) (1/2) 1

end MathKit.ContinuousProbability
