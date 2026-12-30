import Std
namespace MathKit.NumberTheoryLattices
open Lean.Grind

-- The Euclidean floor step used by all executable ports.
def euclidStep (n d : Int) : Int × Int := (n/d,n%d)

theorem euclid_reconstruct (n d : Int) : (euclidStep n d).1*d+(euclidStep n d).2=n := by
  simp only [euclidStep]
  have h := Int.ediv_mul_add_emod n d
  grind

theorem euclid_decreases (n d : Int) (hd : 0<d) :
    0≤(euclidStep n d).2 ∧ (euclidStep n d).2<d := by
  simp only [euclidStep]
  exact ⟨Int.emod_nonneg n (by omega),Int.emod_lt_of_pos n hd⟩

structure Convergents where
  p0 : Int
  p1 : Int
  q0 : Int
  q1 : Int
  deriving DecidableEq, Repr

def initial : Convergents := ⟨0,1,1,0⟩
def cfStep (a : Int) (s : Convergents) : Convergents :=
  ⟨s.p1,a*s.p1+s.p0,s.q1,a*s.q1+s.q0⟩

def cfDet (s : Convergents) : Int := s.p0*s.q1-s.p1*s.q0

theorem cf_initial_det : cfDet initial = -1 := by decide

theorem cf_determinant_flip (a : Int) (s : Convergents) :
    cfDet (cfStep a s) = -cfDet s := by
  simp only [cfDet,cfStep]
  grind

def cfFold (as : List Int) : Convergents := as.foldl (fun s a=>cfStep a s) initial

theorem cf_fold_preserves (as : List Int) (s : Convergents)
    (h : cfDet s=1 ∨ cfDet s= -1) :
    cfDet (as.foldl (fun t a=>cfStep a t) s)=1 ∨
    cfDet (as.foldl (fun t a=>cfStep a t) s)= -1 := by
  induction as generalizing s with
  | nil => exact h
  | cons a as ih =>
    simp only [List.foldl_cons]
    apply ih
    rw [cf_determinant_flip]
    omega

theorem cf_unimodular (as : List Int) :
    cfDet (cfFold as)=1 ∨ cfDet (cfFold as)= -1 := by
  exact cf_fold_preserves as initial (Or.inr cf_initial_det)

theorem cf_example : cfFold [-2,2,1,2] = ⟨-5,-13,3,8⟩ := by decide

-- Explicit positive-tail representation of a continued fraction and the
-- adjacent determinant certificate; establishes the exact error bound.
theorem cf_tail_error (p q pp qq r s : Int) (h : pp*q-qq*p=1 ∨ pp*q-qq*p= -1) :
    let a:=p*r+pp*s
    let b:=q*r+qq*s
    a*q-b*p=s ∨ a*q-b*p= -s := by
  dsimp
  rcases h with h|h <;> grind

theorem cf_tail_bound (q qq r s k : Int) (hq : 0≤q) (ht : k*s≤r) :
    s*(k*q+qq)≤q*r+qq*s := by
  have h:=Int.mul_le_mul_of_nonneg_left ht hq
  grind

-- Combined rational-error numerator certificate: under positive q,s,
-- the two possible determinant signs imply |a*q-b*p|=s and the
-- numerator times q_next is bounded by b. Division gives 1/(q*q_next).
theorem cf_error_certificate (p q pp qq r s k : Int)
    (h : pp*q-qq*p=1 ∨ pp*q-qq*p= -1) (hq : 0≤q) (ht : k*s≤r) :
    let a:=p*r+pp*s
    let b:=q*r+qq*s
    ((a*q-b*p)=s ∨ (a*q-b*p)= -s) ∧ s*(k*q+qq)≤b := by
  exact ⟨cf_tail_error p q pp qq r s h,cf_tail_bound q qq r s k hq ht⟩

abbrev V := Int × Int
def dot (u v : V) : Int := u.1*v.1+u.2*v.2
def norm (u : V) : Int := dot u u
def det (u v : V) : Int := u.1*v.2-u.2*v.1
def subtract (u v : V) (k : Int) : V := (v.1-k*u.1,v.2-k*u.2)

theorem norm_nonnegative (u : V) : 0≤norm u := by
  unfold norm dot
  have h1 : 0≤u.1*u.1 := by simpa [Int.pow_succ] using Int.sq_nonneg u.1
  have h2 : 0≤u.2*u.2 := by simpa [Int.pow_succ] using Int.sq_nonneg u.2
  omega

theorem subtract_det (u v : V) (k : Int) : det u (subtract u v k)=det u v := by
  simp only [det,subtract]
  grind

theorem swap_det (u v : V) : det v u= -det u v := by
  simp only [det]
  grind

theorem subtract_norm (u v : V) (k : Int) :
    norm (subtract u v k)=norm v-k*(2*dot u v-k*norm u) := by
  simp only [norm,dot,subtract]
  grind

def nearest (d s : Int) : Int := (2*d+s)/(2*s)

theorem nearest_interval (d s : Int) (hs:0<s) :
    let k:=nearest d s
    (-s≤2*d-2*k*s ∧ 2*d-2*k*s<s) := by
  dsimp [nearest]
  have h0 := Int.emod_nonneg (2*d+s) (show 2*s≠0 by omega)
  have h1 := Int.emod_lt_of_pos (2*d+s) (show 0<2*s by omega)
  have h2 := Int.ediv_mul_add_emod (2*d+s) (2*s)
  grind

theorem descent_from_interval (d s k : Int) (hs:0<s)
    (hi : -s≤2*d-2*k*s ∧ 2*d-2*k*s<s) (outside : 2*d>s ∨ 2*d< -s) :
    0<k*(2*d-k*s) := by
  by_cases hk : 0<k
  · have h : 0<2*d-k*s := by
      by_cases h1 : k=1
      · subst k; simp at hi ⊢; omega
      · have h2 : 2≤k := by omega
        have hm := Int.mul_le_mul_of_nonneg_right h2 (show 0≤s by omega)
        grind
    exact Int.mul_pos hk h
  · have hn : k<0 := by
      by_cases h0 : k=0
      · subst k; simp at hi; omega
      · omega
    have h : 2*d-k*s<0 := by
      by_cases h1 : k= -1
      · subst k; simp at hi ⊢; omega
      · have h2 : k≤ -2 := by omega
        have hm := Int.mul_le_mul_of_nonneg_right h2 (show 0≤s by omega)
        grind
    exact Int.mul_pos_of_neg_of_neg hn h

theorem gauss_strict_descent (u v : V) (hs:0<norm u)
    (outside:2*dot u v>norm u ∨ 2*dot u v< -norm u) :
    norm (subtract u v (nearest (dot u v) (norm u)))<norm v := by
  have h := descent_from_interval (dot u v) (norm u) (nearest (dot u v) (norm u)) hs (nearest_interval _ _ hs) outside
  rw [subtract_norm]
  omega

theorem gauss_potential_decrease (u v : V) (hs:0<norm u)
    (outside:2*dot u v>norm u ∨ 2*dot u v< -norm u) :
    norm u+norm (subtract u v (nearest (dot u v) (norm u))) < norm u+norm v := by
  have h:=gauss_strict_descent u v hs outside
  omega

def orderBasis (u v : V) : V × V :=
  if norm v<norm u then (v,u) else (u,v)

def reduced (u v : V) : Prop :=
  norm u≤norm v ∧ -norm u≤2*dot u v ∧ 2*dot u v≤norm u

instance (u v : V) : Decidable (reduced u v) := inferInstanceAs (Decidable (_ ∧ _ ∧ _))

-- Fuel equals the maximum number of actual subtractions (128 runtime).
-- Ordering occurs even at zero fuel, matching the final reduced test.
def gaussFuel (fuel : Nat) (u v : V) : Option (V × V) :=
  let a:=(orderBasis u v).1
  let b:=(orderBasis u v).2
  if reduced a b then some (a,b) else
  match fuel with
  | 0 => none
  | fuel+1 =>
    let w:=subtract a b (nearest (dot a b) (norm a))
    if norm a>0 ∧ norm w<norm b then gaussFuel fuel a w else none

theorem order_det (u v : V) :
    det (orderBasis u v).1 (orderBasis u v).2=det u v ∨
    det (orderBasis u v).1 (orderBasis u v).2= -det u v := by
  unfold orderBasis
  split
  · exact Or.inr (swap_det u v)
  · exact Or.inl rfl

theorem gauss_returns_reduced (fuel : Nat) (u v a b : V)
    (h : gaussFuel fuel u v=some (a,b)) : reduced a b := by
  induction fuel generalizing u v with
  | zero =>
    rw [gaussFuel] at h
    try dsimp only at h
    by_cases hr : reduced (orderBasis u v).1 (orderBasis u v).2
    · simp only [hr, ite_true, Option.some.injEq] at h
      have h1 := congrArg Prod.fst h
      have h2 := congrArg Prod.snd h
      change (orderBasis u v).1=a at h1
      change (orderBasis u v).2=b at h2
      simpa only [h1,h2] using hr
    · simp [hr] at h
  | succ n ih =>
    rw [gaussFuel] at h
    try dsimp only at h
    by_cases hr : reduced (orderBasis u v).1 (orderBasis u v).2
    · simp only [hr, ite_true, Option.some.injEq] at h
      have h1 := congrArg Prod.fst h
      have h2 := congrArg Prod.snd h
      change (orderBasis u v).1=a at h1
      change (orderBasis u v).2=b at h2
      simpa only [h1,h2] using hr
    · simp only [hr, ite_false] at h
      split at h
      · exact ih _ _ h
      · contradiction

theorem gauss_det_certificate (fuel : Nat) (u v a b : V)
    (h : gaussFuel fuel u v=some (a,b)) :
    det a b=det u v ∨ det a b= -det u v := by
  induction fuel generalizing u v with
  | zero =>
    rw [gaussFuel] at h
    by_cases hr : reduced (orderBasis u v).1 (orderBasis u v).2
    · simp only [hr, ite_true, Option.some.injEq] at h
      have h1 := congrArg Prod.fst h
      have h2 := congrArg Prod.snd h
      change (orderBasis u v).1=a at h1
      change (orderBasis u v).2=b at h2
      simpa only [h1,h2] using order_det u v
    · simp [hr] at h
  | succ n ih =>
    rw [gaussFuel] at h
    try dsimp only at h
    by_cases hr : reduced (orderBasis u v).1 (orderBasis u v).2
    · simp only [hr, ite_true, Option.some.injEq] at h
      have h1 := congrArg Prod.fst h
      have h2 := congrArg Prod.snd h
      change (orderBasis u v).1=a at h1
      change (orderBasis u v).2=b at h2
      simpa only [h1,h2] using order_det u v
    · simp only [hr, ite_false] at h
      split at h
      · have h3 := ih _ _ h
        rw [subtract_det] at h3
        have h4 := order_det u v
        omega
      · contradiction

theorem gauss_example : gaussFuel 128 (10000,9999) (9999,9998)=some ((0,-1),(1,0)) := by decide

-- Exact reciprocal numerators and determinant (prior to taking positive
-- common denominator); signed numerator correction is algebraic.
def recip1 (v : V) : V := (v.2,-v.1)
def recip2 (u : V) : V := (-u.2,u.1)

theorem reciprocal_pairings (u v : V) :
    dot u (recip1 v)=det u v ∧ dot v (recip1 v)=0 ∧
    dot u (recip2 u)=0 ∧ dot v (recip2 u)=det u v := by
  simp only [dot,det,recip1,recip2]
  grind

-- Cramer's exact coordinates multiplied by determinant. This maps the
-- transform certificate exported by the runtime (columns of U).
theorem coordinates_certificate (a b w : V) :
    let x:=det w b
    let y:=det a w
    x*a.1+y*b.1=det a b*w.1 ∧ x*a.2+y*b.2=det a b*w.2 := by
  simp only [det]
  grind

end MathKit.NumberTheoryLattices
