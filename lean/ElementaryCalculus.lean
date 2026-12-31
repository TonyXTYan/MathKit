import Std
namespace MathKit.ElementaryCalculus
open Lean.Grind
variable {K : Type} [Field K]
-- Exact midpoint and half-width; transcendental addition identities are
-- external analytic hypotheses, not re-proved by this finite algebra module.
theorem midpoint_endpoints (a b : K) (two : (2:K)≠0) :
    let m := (a+b)/2
    let h := (b-a)/2
    m-h=a ∧ m+h=b := by
  dsimp
  grind
theorem split_midpoint (a b w we m me : K) (hw : w+we=b-a)
    (hm : m+me=a+b) (two : (2:K)≠0) :
    (m+me)/2-(w+we)/2=a ∧ (m+me)/2+(w+we)/2=b := by
  rw [hw,hm]
  grind
theorem reverse_primitive (a b : K) : a-b= -(b-a) := by grind
theorem factored_washer (r R : K) : (R-r)*(R+r)=R*R-r*r := by grind
def affine (a b t : K) := (1-t)*a+t*b
theorem affine_difference (a b c d t : K) :
    affine a b t-affine c d t=affine (a-c) (b-d) t := by
  simp [affine]; grind
theorem affine_product (a b c d t : K) :
    affine a b t*affine c d t =
      (1-t)^2*(a*c)+t*(1-t)*(a*d+b*c)+t^2*(b*d) := by
  simp [affine]; grind
def quadraticMean (a b c d : K) := (a*c+(a*d+b*c)/2+b*d)/3
theorem bernstein_mean (a b c d : K) (h2 : (2:K)≠0) (h3 : (3:K)≠0) (h6 : (6:K)≠0) :
    quadraticMean a b c d = a*c/3+(a*d+b*c)/6+b*d/3 := by
  unfold quadraticMean
  grind
theorem washer_constant (r R : K) (h2 : (2:K)≠0) (h3 : (3:K)≠0) :
    quadraticMean (R-r) (R-r) (R+r) (R+r)=R^2-r^2 := by
  unfold quadraticMean
  grind
-- Finite Taylor term recurrence, indexed by denominator k+1.
def nextTerm (t x den : K) := t*x/den
theorem next_term_relation (t x den : K) (h : den≠0) :
    nextTerm t x den * den=t*x := by
  unfold nextTerm
  rw [Field.div_mul_cancel h]
def terms (x : K) : List K → K → List K
| [],t => [t]
| d::ds,t => t :: terms x ds (nextTerm t x d)
theorem terms_length (x t : K) (ds : List K) :
    (terms x ds t).length=ds.length+1 := by
  induction ds generalizing t with
  | nil => rfl
  | cons d ds ih => simp [terms,ih]
theorem terms_prefix (x t d : K) (ds : List K) :
    terms x (d::ds) t=t::terms x ds (nextTerm t x d) := rfl
def selected (mode : Nat) (k : Nat) (t : K) : K :=
  if mode=0 then t else if mode=1 then
    if k%2=0 then 0 else if k%4=1 then t else -t
  else if k%2=1 then 0 else if k%4=0 then t else -t
def taylorPartial (mode : Nat) : List K → Nat → K
| [],_ => 0
| t::ts,k => selected mode k t+taylorPartial mode ts (k+1)
theorem partial_step (mode k : Nat) (t : K) (ts : List K) :
    taylorPartial mode (t::ts) k=selected mode k t+taylorPartial mode ts (k+1) := rfl
theorem sine_even_zero (k : Nat) (t : K) (h:k%2=0) : selected 1 k t=0 := by simp [selected,h]
theorem cosine_odd_zero (k : Nat) (t : K) (h:k%2=1) : selected 2 k t=0 := by simp [selected,h]
-- The analytic Lagrange theorem supplies a remainder coefficient bounded by
-- M; here the finite reference verifies algebraic scale and the conditional envelope.
theorem remainder_scale (f p q u : K) (h : f-p=q*u) (hq : q≠0) :
    (f-p)/q=u := by grind
theorem power_tail_decomposition (d z : K) (_hd : d≠0) :
    (1-z)/d+z/d=1/d := by grind
-- Exact finite alternating harmonic schedule; proof of its analytic limit
-- and alternating-series estimate is separate, conditional on decreasing positive terms.
def harmonicTerm (k : Nat) : Rat :=
  (if k%2=0 then 1 else -1) / ((k+1:Nat):Rat)
def harmonicPartial : Nat → Rat
| 0 => 0
| n+1 => harmonicPartial n + harmonicTerm n
theorem harmonic_step (n : Nat) :
    harmonicPartial (n+1)=harmonicPartial n+harmonicTerm n := rfl
example : harmonicPartial 4=7/12 := by decide +kernel
example : taylorPartial 0 (terms (1:Rat) [1,2,3] 1) 0=8/3 := by decide +kernel
example : taylorPartial 1 (terms (1:Rat) [1,2,3] 1) 0=5/6 := by decide +kernel
example : quadraticMean (1:Rat) 2 3 6=7 := by decide +kernel
def geometric (r : K) : Nat → K
| 0 => 0
| n+1 => geometric r n + r^n
theorem geometric_finite (r : K) (n : Nat) :
    (1-r)*geometric r n=1-r^n := by
  induction n with
  | zero => rw [geometric, Semiring.pow_zero]; grind
  | succ n ih =>
    simp only [geometric,Semiring.pow_succ]
    have he : (1-r)*(geometric r n+r^n) =
        (1-r)*geometric r n+(1-r)*r^n := by grind
    rw [he,ih]
    grind
theorem geometric_tail (r : K) (n : Nat) (h : 1-r≠0) :
    geometric r n+r^n/(1-r)=1/(1-r) := by
  have hf := geometric_finite r n
  grind
theorem conditional_remainder_envelope (f p q u M : Rat)
    (h : f-p=q*u) (hq : 0≤q) (hl : -M≤u) (hu : u≤M) :
    -(q*M)≤f-p ∧ f-p≤q*M := by
  rw [h]
  have hlow := Rat.mul_le_mul_of_nonneg_left hl hq
  have hhigh := Rat.mul_le_mul_of_nonneg_left hu hq
  have hn : q*(-M)= -(q*M) := by grind
  rw [hn] at hlow
  exact ⟨hlow,hhigh⟩
end MathKit.ElementaryCalculus
