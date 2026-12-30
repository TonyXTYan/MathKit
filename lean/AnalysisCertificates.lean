import Std

namespace MathKit.AnalysisCertificates
open Lean.Grind

/- Exact integer epsilon witnesses for a_n = 1/(n+1) and a_n = 2^(-n).
   Cross multiplication avoids any division-rounding or floating semantics. -/
def reciprocalWitness (p q : Nat) := q / p
def reciprocalOK (p q n : Nat) : Prop := q < p*(n+1)

theorem reciprocal_correct (p q n : Nat) (hp : 0 < p) :
    reciprocalOK p q n ↔ reciprocalWitness p q ≤ n := by
  unfold reciprocalOK reciprocalWitness
  have h := Nat.div_lt_iff_lt_mul (k:=p) (x:=q) (y:=n+1) hp
  rw [Nat.mul_comm p]
  omega

theorem reciprocal_tail (p q n : Nat) (hp : 0 < p) (hn : reciprocalWitness p q ≤ n) :
    reciprocalOK p q n := (reciprocal_correct p q n hp).mpr hn

abbrev halfOK (p q n : Nat) : Prop := q < p*2^n

def firstHalf (p q : Nat) : Nat → Nat → Nat
  | 0, n => n
  | fuel+1, n => if halfOK p q n then n else firstHalf p q fuel (n+1)

def halfWitness (p q : Nat) := firstHalf p q 20 0

theorem half_monotone (p q n m : Nat) (h : halfOK p q n) (hm : n ≤ m) :
    halfOK p q m := by
  unfold halfOK at *
  exact Nat.lt_of_lt_of_le h (Nat.mul_le_mul_left p (Nat.pow_le_pow_right (by decide : 0 < 2) hm))

theorem firstHalf_sound (p q fuel n : Nat) (hf : halfOK p q (n+fuel)) :
    halfOK p q (firstHalf p q fuel n) ∧ n ≤ firstHalf p q fuel n ∧ firstHalf p q fuel n ≤ n+fuel := by
  induction fuel generalizing n with
  | zero => simpa [firstHalf] using hf
  | succ fuel ih =>
    simp only [firstHalf]
    split
    · rename_i h
      exact ⟨h,by omega,by omega⟩
    · have h : halfOK p q (n+1+fuel) := by
        rw [show n+1+fuel = n+(fuel+1) by omega]; exact hf
      have hh := ih (n+1) h
      exact ⟨hh.1,by omega,by omega⟩

theorem firstHalf_minimal (p q fuel n m : Nat) (hm : n ≤ m)
    (hb : m < firstHalf p q fuel n) : ¬ halfOK p q m := by
  induction fuel generalizing n m with
  | zero => simp [firstHalf] at hb; omega
  | succ fuel ih =>
    simp only [firstHalf] at hb
    split at hb
    · omega
    · rename_i h
      by_cases he : m = n
      · simpa [he] using h
      · exact ih (n+1) m (by omega) hb

theorem half_cap (p q : Nat) (hp : 0 < p) (hq : q ≤ 1000000) : halfOK p q 20 := by
  unfold halfOK
  have h := Nat.mul_le_mul_right (2^20) hp
  change 1048576 ≤ p * 1048576 at h
  change q < p * 1048576
  omega

theorem half_correct (p q n : Nat) (hp : 0 < p) (hq : q ≤ 1000000) :
    halfWitness p q ≤ n ↔ halfOK p q n := by
  have hb := firstHalf_sound p q 20 0 (by simpa using half_cap p q hp hq)
  constructor
  · intro h
    exact half_monotone p q _ n hb.1 h
  · intro h
    by_cases hc : halfWitness p q ≤ n
    · exact hc
    · have hlt : n < firstHalf p q 20 0 := by unfold halfWitness at hc; omega
      exact False.elim (firstHalf_minimal p q 20 0 n (by omega) hlt h)

/- Ceiling and pointwise power witness: if x=a/b<1, then for n at
   least this ceiling, q*b < p*(b+n*(b-a)). The Bernoulli-derived
   reciprocal bound is proved below, not inferred from samples. -/
def ceilDiv (num den : Nat) := (num+den-1)/den

theorem ceilDiv_upper (num den : Nat) (hd : 0 < den) :
    num ≤ den * ceilDiv num den := by
  unfold ceilDiv
  have h := Nat.div_add_mod (num+den-1) den
  have hm := Nat.mod_lt (num+den-1) hd
  omega

def powerWitness (a b p q : Nat) := if a=b then 0 else ceilDiv (b*q) ((b-a)*p)

theorem power_strict_bound (a b p q n : Nat) (hab : a < b) (hp : 0 < p)
    (hn : powerWitness a b p q ≤ n) : q*b < p*(b+n*(b-a)) := by
  have hd : 0 < (b-a)*p := Nat.mul_pos (by omega) hp
  have h := ceilDiv_upper (b*q) ((b-a)*p) hd
  have hne : a ≠ b := by omega
  simp [powerWitness,hne] at hn
  have h' := Nat.mul_le_mul_left ((b-a)*p) hn
  have hb : 0 < p*b := Nat.mul_pos hp (by omega)
  have h'' := Nat.le_trans h h'
  rw [Nat.mul_comm b q] at h''
  rw [Nat.mul_add]
  have eq : (b-a)*p*n = p*(n*(b-a)) := by ac_rfl
  rw [eq] at h''
  omega

/- Rational reference inequalities. These are exact algebraic statements;
   the analytic real-domain extensions use identical ordered-field reasoning. -/
theorem bernoulli (x : Rat) (n : Nat) (hx : 0 ≤ x) (h1 : x ≤ 1) :
    1 - (n:Rat)*(1-x) ≤ x^n := by
  induction n with
  | zero => simp; grind
  | succ n ih =>
    rw [Rat.pow_succ]
    have hm := Rat.mul_le_mul_of_nonneg_right ih hx
    have hn : 0 ≤ (n:Rat) := by grind
    have hsq : 0 ≤ (1-x)*(1-x) := Rat.mul_nonneg (by grind) (by grind)
    have hns := Rat.mul_nonneg hn hsq
    grind

theorem reciprocal_power_bound (x : Rat) (n : Nat) (hx : 0 ≤ x) (h1 : x ≤ 1) :
    x^n * (1+(n:Rat)*(1-x)) ≤ 1 := by
  induction n with
  | zero => simp; grind
  | succ n ih =>
    rw [Rat.pow_succ]
    have hn : 0 ≤ (n:Rat) := by grind
    have hsq : 0 ≤ (1-x)*(1-x) := Rat.mul_nonneg (by grind) (by grind)
    have hns := Rat.mul_nonneg (show 0 ≤ (n:Rat)+1 by grind) hsq
    have hf : x*(1+((n:Rat)+1)*(1-x)) ≤ 1+(n:Rat)*(1-x) := by grind
    have hm := Rat.mul_le_mul_of_nonneg_left hf (Rat.pow_nonneg (n:=n) hx)
    grind

theorem pointwise_checked_bound (a b p q n : Nat) (hab : a < b) (hp : 0 < p) (hq : 0 < q)
    (hcert : q*b < p*(b+n*(b-a))) :
    ((a:Rat)/(b:Rat))^n < (p:Rat)/(q:Rat) := by
  let x : Rat := (a:Rat)/(b:Rat)
  have hb : (0:Rat) < (b:Rat) := by
    exact Rat.natCast_lt_natCast.mpr (by omega : 0 < b)
  have hp' : (0:Rat) < (p:Rat) := Rat.natCast_lt_natCast.mpr hp
  have hq' : (0:Rat) < (q:Rat) := Rat.natCast_lt_natCast.mpr hq
  have ha : (0:Rat) ≤ (a:Rat) := by grind
  have hab' : (a:Rat) < (b:Rat) := Rat.natCast_lt_natCast.mpr hab
  have hd : ((b-a:Nat):Rat) = (b:Rat)-(a:Rat) := by
    have he := congrArg (fun n : Nat => (n:Rat)) (Nat.add_sub_of_le (Nat.le_of_lt hab))
    simp only [Rat.natCast_add] at he
    grind
  have hxb : x*(b:Rat) = (a:Rat) := Rat.div_mul_cancel (by grind)
  have hx : 0 ≤ x := by
    by_cases h : 0 ≤ x
    · exact h
    · have hh := Rat.mul_lt_mul_of_pos_right (show x < 0 by grind) hb
      grind
  have hx1 : x ≤ 1 := by
    by_cases h : x ≤ 1
    · exact h
    · have hh := Rat.mul_lt_mul_of_pos_right (show (1:Rat) < x by grind) hb
      grind
  have hh := Rat.natCast_lt_natCast.mpr hcert
  simp only [Rat.natCast_mul,Rat.natCast_add,hd] at hh
  have hs : (q:Rat) < (p:Rat)*(1+(n:Rat)*(1-x)) := by
    by_cases h : (q:Rat) < (p:Rat)*(1+(n:Rat)*(1-x))
    · exact h
    · have hz := Rat.mul_le_mul_of_nonneg_right (show (p:Rat)*(1+(n:Rat)*(1-x)) ≤ (q:Rat) by grind) (Rat.le_of_lt hb)
      have he : (p:Rat)*(1+(n:Rat)*(1-x))*(b:Rat) = (p:Rat)*((b:Rat)+(n:Rat)*((b:Rat)-(a:Rat))) := by grind
      rw [he] at hz
      grind
  have hpow := reciprocal_power_bound x n hx hx1
  have hxpow := Rat.pow_nonneg (n:=n) hx
  have hpq : (p:Rat)/(q:Rat)*(q:Rat) = (p:Rat) := Rat.div_mul_cancel (by grind)
  change x^n < (p:Rat)/(q:Rat)
  by_cases hz : x^n = 0
  · rw [hz]
    have hf : 0 < (p:Rat)/(q:Rat) := by
      by_cases ht : 0 < (p:Rat)/(q:Rat)
      · exact ht
      · have ht' := Rat.mul_le_mul_of_nonneg_right (show (p:Rat)/(q:Rat) ≤ 0 by grind) (Rat.le_of_lt hq')
        grind
    exact hf
  · have hstrict := Rat.mul_lt_mul_of_pos_right hs (show 0 < x^n by grind)
    have hbound := Rat.mul_le_mul_of_nonneg_left hpow (Rat.le_of_lt hp')
    have hh' : x^n*(q:Rat) < (p:Rat) := by grind
    by_cases hfinal : x^n < (p:Rat)/(q:Rat)
    · exact hfinal
    · have hbad := Rat.mul_le_mul_of_nonneg_right (show (p:Rat)/(q:Rat) ≤ x^n by grind) (Rat.le_of_lt hq')
      grind

theorem pointwise_bound_monotone (a b p q n m : Nat) (h : q*b < p*(b+n*(b-a)))
    (hn : n≤m) : q*b < p*(b+m*(b-a)) := by
  have h1 := Nat.mul_le_mul_right (b-a) hn
  have h2 := Nat.add_le_add_left h1 b
  exact Nat.lt_of_lt_of_le h (Nat.mul_le_mul_left p h2)

theorem pointwise_candidate_tail (a b p q N n : Nat) (hab : a < b) (hp : 0 < p) (hq : 0 < q)
    (hc : q*b < p*(b+N*(b-a))) (hn : N≤n) :
    ((a:Rat)/(b:Rat))^n < (p:Rat)/(q:Rat) :=
  pointwise_checked_bound a b p q n hab hp hq (pointwise_bound_monotone a b p q N n hc hn)

theorem pointwise_tail (a b p q n : Nat) (hab : a < b) (hp : 0 < p) (hq : 0 < q)
    (hn : powerWitness a b p q ≤ n) :
    ((a:Rat)/(b:Rat))^n < (p:Rat)/(q:Rat) :=
  pointwise_checked_bound a b p q n hab hp hq (power_strict_bound a b p q n hab hp hn)


theorem nonuniform_witness (n : Nat) (hn : 0 < n) :
    let x : Rat := 1 - 1/(2*(n:Rat))
    0 ≤ x ∧ x < 1 ∧ (1/2:Rat) ≤ x^n := by
  dsimp
  have hn' : (0:Rat) < (n:Rat) := Rat.natCast_lt_natCast.mpr hn
  have hn1 : (1:Rat) ≤ (n:Rat) := Rat.natCast_le_natCast.mpr (by omega : 1 ≤ n)
  have hden : 0 < 2*(n:Rat) := by grind
  have hdiv := Rat.div_mul_cancel (a:=1) (b:=2*(n:Rat)) (by grind)
  have hp : 0 < (1:Rat)/(2*(n:Rat)) := by
    by_cases h : 0 < (1:Rat)/(2*(n:Rat))
    · exact h
    · have hb := Rat.mul_le_mul_of_nonneg_right (show (1:Rat)/(2*(n:Rat)) ≤ 0 by grind) (Rat.le_of_lt hden)
      grind
  have hle : (1:Rat)/(2*(n:Rat)) ≤ 1 := by
    by_cases h : (1:Rat)/(2*(n:Rat)) ≤ 1
    · exact h
    · have hh := Rat.mul_lt_mul_of_pos_right (show (1:Rat) < 1/(2*(n:Rat)) by grind) hden
      grind
  have h0 : 0 ≤ (1:Rat)-1/(2*(n:Rat)) := by grind
  have h1 : (1:Rat)-1/(2*(n:Rat)) < 1 := by grind
  have hB := bernoulli (1-1/(2*(n:Rat))) n h0 (Rat.le_of_lt h1)
  refine ⟨h0,h1,?_⟩
  grind

theorem abs_dominates (x : Rat) : x ≤ x.abs ∧ -x ≤ x.abs := by
  unfold Rat.abs
  split <;> grind

theorem abs_triangle (x y : Rat) : (x+y).abs ≤ x.abs+y.abs := by
  have hx := abs_dominates x
  have hy := abs_dominates y
  unfold Rat.abs at ⊢
  split <;> grind

theorem abs_product (x y : Rat) : (x*y).abs = x.abs*y.abs := by
  by_cases hx : 0 ≤ x <;> by_cases hy : 0 ≤ y
  · rw [Rat.abs_of_nonneg hx,Rat.abs_of_nonneg hy,Rat.abs_of_nonneg (Rat.mul_nonneg hx hy)]
  · rw [Rat.abs_of_nonneg hx,Rat.abs_of_nonpos (by grind : y ≤ 0)]
    have hm := Rat.mul_nonneg hx (show 0 ≤ -y by grind)
    rw [Rat.abs_of_nonpos (by grind : x*y ≤ 0)]
    grind
  · rw [Rat.abs_of_nonpos (by grind : x ≤ 0),Rat.abs_of_nonneg hy]
    have hm := Rat.mul_nonneg (show 0 ≤ -x by grind) hy
    rw [Rat.abs_of_nonpos (by grind : x*y ≤ 0)]
    grind
  · rw [Rat.abs_of_nonpos (by grind : x ≤ 0),Rat.abs_of_nonpos (by grind : y ≤ 0)]
    have hm := Rat.mul_nonneg (show 0 ≤ -x by grind) (show 0 ≤ -y by grind)
    rw [Rat.abs_of_nonneg (by grind : 0 ≤ x*y)]
    grind

def lipschitzBound (a b c : Rat) := a.abs*(2*c.abs+1)+b.abs
def deltaWitness (a b c eps : Rat) :=
  if lipschitzBound a b c+1 ≤ eps then 1 else eps/(lipschitzBound a b c+1)

theorem delta_range (a b c eps : Rat) (he : 0 < eps) :
    0 < deltaWitness a b c eps ∧ deltaWitness a b c eps ≤ 1 ∧
      lipschitzBound a b c * deltaWitness a b c eps < eps := by
  have ha : 0 ≤ a.abs := Rat.abs_nonneg
  have hb : 0 ≤ b.abs := Rat.abs_nonneg
  have hc : 0 ≤ c.abs := Rat.abs_nonneg
  have hm : 0 ≤ a.abs*(2*c.abs+1) := Rat.mul_nonneg ha (by grind)
  have hL : 0 ≤ lipschitzBound a b c := by unfold lipschitzBound; grind
  unfold deltaWitness
  split
  · grind
  · rename_i h
    let L := lipschitzBound a b c
    have hL' : 0 < L+1 := by grind
    have hdiv : eps/(L+1)*(L+1)=eps := Rat.div_mul_cancel (by grind)
    have hp : 0 < eps/(L+1) := by
      by_cases ht : 0 < eps/(L+1)
      · exact ht
      · have hh := Rat.mul_le_mul_of_nonneg_right (show eps/(L+1) ≤ 0 by grind) (Rat.le_of_lt hL')
        grind
    have hle : eps/(L+1) ≤ 1 := by
      by_cases ht : eps/(L+1) ≤ 1
      · exact ht
      · have hh := Rat.mul_lt_mul_of_pos_right (show 1 < eps/(L+1) by grind) hL'
        grind
    exact ⟨hp,hle,by grind⟩

def quadratic (a b c : Rat) := a*c*c+b*c

theorem quadratic_difference_bound (a b c h : Rat) (hh : h.abs ≤ 1) :
    (quadratic a b (c+h)-quadratic a b c).abs ≤ lipschitzBound a b c * h.abs := by
  have hfactor : quadratic a b (c+h)-quadratic a b c = (a*(2*c+h)+b)*h := by
    unfold quadratic
    grind
  rw [hfactor,abs_product]
  have hsum := abs_triangle (a*(2*c+h)) b
  rw [abs_product] at hsum
  have hs := abs_triangle (2*c) h
  rw [abs_product,Rat.abs_of_nonneg (by decide : (0:Rat) ≤ 2)] at hs
  have ht : (2*c+h).abs ≤ 2*c.abs+1 := by grind
  have hm := Rat.mul_le_mul_of_nonneg_left ht (Rat.abs_nonneg (x:=a))
  have hL : (a*(2*c+h)+b).abs ≤ lipschitzBound a b c := by unfold lipschitzBound; grind
  exact Rat.mul_le_mul_of_nonneg_right hL Rat.abs_nonneg

theorem quadratic_delta_sound (a b c eps h : Rat) (he : 0 < eps)
    (hh : h.abs < deltaWitness a b c eps) :
    (quadratic a b (c+h)-quadratic a b c).abs < eps := by
  have hd := delta_range a b c eps he
  have h1 : h.abs ≤ 1 := by grind
  have hdiff := quadratic_difference_bound a b c h h1
  have hL : 0 ≤ lipschitzBound a b c := by
    have ha := Rat.abs_nonneg (x:=a)
    have hb := Rat.abs_nonneg (x:=b)
    have hc := Rat.abs_nonneg (x:=c)
    have hm := Rat.mul_nonneg ha (show 0 ≤ 2*c.abs+1 by grind)
    unfold lipschitzBound
    grind
  have hm := Rat.mul_le_mul_of_nonneg_left (Rat.le_of_lt hh) hL
  grind

theorem quadratic_candidate_sound (a b c eps delta h : Rat) (he : 0 < eps)
    (_hd : 0 < delta) (h1 : delta≤1) (hc : lipschitzBound a b c*delta≤eps)
    (hh : h.abs<delta) : (quadratic a b (c+h)-quadratic a b c).abs < eps := by
  have hdiff := quadratic_difference_bound a b c h (by grind)
  have hL : 0 ≤ lipschitzBound a b c := by
    have hh := Rat.mul_nonneg (Rat.abs_nonneg (x:=a)) (show 0≤2*c.abs+1 by have h := Rat.abs_nonneg (x:=c); grind)
    have hb := Rat.abs_nonneg (x:=b)
    unfold lipschitzBound
    grind
  by_cases hpositive : 0 < lipschitzBound a b c
  · have hs := Rat.mul_lt_mul_of_pos_left hh hpositive
    grind
  · grind

theorem quadratic_candidate_ratio_sound (a b c p q num den h : Rat)
    (hp : 0<p) (hq : 0<q) (hn : 0<num) (hd : 0<den) (hle : num≤den)
    (hc : q*lipschitzBound a b c*num ≤ p*den) (hh : h.abs<num/den) :
    (quadratic a b (c+h)-quadratic a b c).abs < p/q := by
  have hd' := Rat.div_mul_cancel (a:=num) (b:=den) (by grind)
  have hq' := Rat.div_mul_cancel (a:=p) (b:=q) (by grind)
  have hp' : 0 < p/q := by
    by_cases ht : 0 < p/q
    · exact ht
    · have hz := Rat.mul_le_mul_of_nonneg_right (show p/q≤0 by grind) (Rat.le_of_lt hq)
      grind
  have hn' : 0 < num/den := by
    by_cases ht : 0 < num/den
    · exact ht
    · have hz := Rat.mul_le_mul_of_nonneg_right (show num/den≤0 by grind) (Rat.le_of_lt hd)
      grind
  have hle' : num/den ≤ 1 := by
    by_cases ht : num/den ≤ 1
    · exact ht
    · have hz := Rat.mul_lt_mul_of_pos_right (show 1<num/den by grind) hd
      grind
  have hc' : lipschitzBound a b c*(num/den) ≤ p/q := by
    by_cases ht : lipschitzBound a b c*(num/den) ≤ p/q
    · exact ht
    · have hz := Rat.mul_lt_mul_of_pos_right (show p/q<lipschitzBound a b c*(num/den) by grind) hq
      have hz' := Rat.mul_lt_mul_of_pos_right hz hd
      have hz'' : lipschitzBound a b c*(num/den)*q*den = q*lipschitzBound a b c*num := by grind
      rw [hq',hz''] at hz'
      grind
  exact quadratic_candidate_sound a b c (p/q) (num/den) h hp' hn' hle' hc' hh


theorem strict_fraction_bound (p q d : Nat) (hq : 0<q) (hd : 0<d)
    (h : q<p*d) : (1:Rat)/(d:Rat) < (p:Rat)/(q:Rat) := by
  have hq' : (0:Rat)<(q:Rat) := Rat.natCast_lt_natCast.mpr hq
  have hd' : (0:Rat)<(d:Rat) := Rat.natCast_lt_natCast.mpr hd
  have hpd := Rat.natCast_lt_natCast.mpr h
  rw [Rat.natCast_mul] at hpd
  have h1 := Rat.div_mul_cancel (a:=1) (b:=(d:Rat)) (by grind)
  have h2 := Rat.div_mul_cancel (a:=(p:Rat)) (b:=(q:Rat)) (by grind)
  by_cases ht : (1:Rat)/(d:Rat) < (p:Rat)/(q:Rat)
  · exact ht
  · have hbad := Rat.mul_le_mul_of_nonneg_right (show (p:Rat)/(q:Rat) ≤ (1:Rat)/(d:Rat) by grind) (Rat.le_of_lt hq')
    have hbad' := Rat.mul_le_mul_of_nonneg_right hbad (Rat.le_of_lt hd')
    have he : ((1:Rat)/(d:Rat)*(q:Rat))*(d:Rat) = (q:Rat) := by grind
    rw [h2,he] at hbad'
    grind

theorem reciprocal_rational_tail (p q n : Nat) (hp : 0<p) (hq : 0<q)
    (hn : reciprocalWitness p q ≤ n) :
    (1:Rat)/((n+1:Nat):Rat) < (p:Rat)/(q:Rat) :=
  strict_fraction_bound p q (n+1) hq (by omega) (reciprocal_tail p q n hp hn)

theorem half_rational_tail (p q n : Nat) (hp : 0<p) (hq : 0<q) (hcap : q≤1000000)
    (hn : halfWitness p q ≤ n) :
    (1:Rat)/((2^n:Nat):Rat) < (p:Rat)/(q:Rat) :=
  strict_fraction_bound p q (2^n) hq (Nat.pow_pos (by decide)) ((half_correct p q n hp hcap).mp hn)

theorem nonuniform_port_witness (n : Nat) (hn : 0 < n) :
    let x : Rat := ((2*n-1:Nat):Rat)/((2*n:Nat):Rat)
    0 ≤ x ∧ x < 1 ∧ (1/2:Rat) ≤ x^n := by
  dsimp
  have h := nonuniform_witness n hn
  dsimp at h
  have he : ((2*n-1:Nat):Rat) = 2*(n:Rat)-1 := by
    have hh := congrArg (fun m : Nat => (m:Rat)) (Nat.sub_add_cancel (show 1≤2*n by omega))
    simp only [Rat.natCast_add,Rat.natCast_mul] at hh
    grind
  rw [he,Rat.natCast_mul]
  have hd : 0 < 2*(n:Rat) := by
    have hh := Rat.natCast_lt_natCast.mpr hn
    grind
  have hEq : (2*(n:Rat)-1)/(2*(n:Rat)) = 1-1/(2*(n:Rat)) := by
    have hnz : 2*(n:Rat) ≠ 0 := by grind
    grind
  change 0 ≤ (2*(n:Rat)-1)/(2*(n:Rat)) ∧
    (2*(n:Rat)-1)/(2*(n:Rat)) < 1 ∧
    (1/2:Rat) ≤ ((2*(n:Rat)-1)/(2*(n:Rat)))^n
  rw [hEq]
  exact h

def deltaRatio (a b c p q : Rat) : Rat :=
  let d := q*(lipschitzBound a b c+1)
  if d ≤ p then 1 else p/d

theorem delta_ratio_bridge (a b c p q : Rat) (hq : 0<q) :
    deltaRatio a b c p q = deltaWitness a b c (p/q) := by
  have ha : 0 ≤ a.abs := Rat.abs_nonneg
  have hb : 0 ≤ b.abs := Rat.abs_nonneg
  have hc : 0 ≤ c.abs := Rat.abs_nonneg
  have hm := Rat.mul_nonneg ha (show 0 ≤ 2*c.abs+1 by grind)
  have hL : 0 < lipschitzBound a b c+1 := by unfold lipschitzBound; grind
  have hqne : q ≠ 0 := by grind
  have hLne : lipschitzBound a b c+1 ≠ 0 := by grind
  have hdiv := Rat.div_mul_cancel (a:=p) (b:=q) hqne
  have hcond : q*(lipschitzBound a b c+1) ≤ p ↔ lipschitzBound a b c+1 ≤ p/q := by
    constructor
    · intro h
      by_cases ht : lipschitzBound a b c+1 ≤ p/q
      · exact ht
      · have hh := Rat.mul_lt_mul_of_pos_right (show p/q < lipschitzBound a b c+1 by grind) hq
        grind
    · intro h
      have hh := Rat.mul_le_mul_of_nonneg_right h (Rat.le_of_lt hq)
      grind
  unfold deltaRatio deltaWitness
  dsimp
  by_cases h : q*(lipschitzBound a b c+1) ≤ p
  · simp [h,hcond.mp h]
  · have hn : ¬ lipschitzBound a b c+1 ≤ p/q := fun hh => h (hcond.mpr hh)
    simp [h,hn]
    have hprod : q*(lipschitzBound a b c+1) ≠ 0 := by
      have hp := Rat.mul_nonneg (Rat.le_of_lt hq) (Rat.le_of_lt hL)
      grind
    grind

def powerLimit (x : Rat) : Rat := if x=1 then 1 else 0

theorem endpoint_power_exact (n : Nat) : ((1:Rat)^n - powerLimit 1).abs = 0 := by
  have h : (1:Rat)^n = 1 := by
    induction n with
    | zero => rfl
    | succ n ih => rw [Rat.pow_succ,ih]; grind
  rw [h]
  simp [powerLimit,Rat.abs]
  grind

theorem power_not_uniform :
    ¬ ∃ N : Nat, ∀ n : Nat, N ≤ n → ∀ x : Rat, 0≤x → x≤1 →
      (x^n-powerLimit x).abs < (1/2:Rat) := by
  intro h
  obtain ⟨N,hN⟩ := h
  let n := N+1
  let x : Rat := 1-1/(2*(n:Rat))
  have h := nonuniform_witness n (by unfold n; omega)
  change 0≤x ∧ x<1 ∧ (1/2:Rat)≤x^n at h
  have he : x ≠ 1 := by grind
  have hx := hN n (by unfold n; omega) x h.1 (Rat.le_of_lt h.2.1)
  rw [powerLimit] at hx
  simp [he] at hx
  have hp := Rat.pow_nonneg (n:=n) h.1
  have hh : (x^n-0).abs = x^n := by
    have hh' : x^n-0 = x^n := by grind
    rw [hh',Rat.abs_of_nonneg hp]
  rw [hh] at hx
  grind

end MathKit.AnalysisCertificates
