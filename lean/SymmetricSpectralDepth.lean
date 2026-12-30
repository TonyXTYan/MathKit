import Std
/- Exact finite spectral certifier and algebraic characteristics.
   No claim about FP convergence, general spectral theorem or unbounded operators. -/
namespace MathKit.SymmetricSpectralDepth
open Lean.Grind
variable {K : Type} [Field K]
abbrev M (K : Type) := Nat → Nat → K
abbrev V (K : Type) := Nat → K
def sum (xs : List Nat) (f : Nat → K) : K := (xs.map f).sum
def dot (xs : List Nat) (u v : V K) : K := sum xs (fun i=>u i*v i)
def mul (xs : List Nat) (A B : M K) : M K := fun i j=>sum xs (fun k=>A i k*B k j)
def tr (A : M K) : M K := fun i j=>A j i
def ident : M K := fun i j=>if i=j then 1 else 0
def shift (A : M K) (z : K) : M K := fun i j=>A i j-z*ident i j
def col (Q : M K) (j : Nat) : V K := fun i=>Q i j
def eigenScaled (Q : M K) (l : V K) : M K := fun i j=>Q i j*l j
def checkEntries [DecidableEq K] (n : Nat) (A B : M K) : Bool :=
  (List.range n).all (fun i=>(List.range n).all (fun j=>decide (A i j=B i j)))
def eigenCheck [DecidableEq K] (n : Nat) (A Q : M K) (l : V K) : Bool :=
  checkEntries n A (tr A) &&
  checkEntries n (mul (List.range n) A Q) (eigenScaled Q l) &&
  checkEntries n (mul (List.range n) (tr Q) Q) ident &&
  checkEntries n (mul (List.range n) Q (tr Q)) ident
def projector (xs : List Nat) (Q : M K) : M K := fun i j=>sum xs (fun k=>Q i k*Q j k)
def projectorCheck [DecidableEq K] (n : Nat) (A P : M K) : Bool :=
  checkEntries n P (tr P) &&
  checkEntries n (mul (List.range n) P P) P &&
  checkEntries n (mul (List.range n) A P) (mul (List.range n) P A)
def resolvent (xs : List Nat) (Q : M K) (l : V K) (z : K) : M K :=
  fun i j=>sum xs (fun k=>(Q i k/(l k-z))*Q j k)
def resolventCheck [DecidableEq K] (n : Nat) (A R : M K) (z : K) : Bool :=
  checkEntries n (mul (List.range n) (shift A z) R) ident &&
  checkEntries n (mul (List.range n) R (shift A z)) ident

omit [Field K] in
theorem entries_sound [DecidableEq K] (n : Nat) (A B : M K)
    (h:checkEntries n A B=true) (i j : Nat) (hi:i<n) (hj:j<n) : A i j=B i j := by
  unfold checkEntries at h
  rw [List.all_eq_true] at h
  have h1:=h i (List.mem_range.mpr hi)
  rw [List.all_eq_true] at h1
  exact of_decide_eq_true (h1 j (List.mem_range.mpr hj))
theorem eigen_checker_sound [DecidableEq K] (n : Nat) (A Q : M K) (l : V K)
    (h:eigenCheck n A Q l=true) (i j : Nat) (hi:i<n) (hj:j<n) :
    mul (List.range n) A Q i j=Q i j*l j ∧
    mul (List.range n) (tr Q) Q i j=ident i j ∧
    mul (List.range n) Q (tr Q) i j=ident i j ∧ A i j=A j i := by
  unfold eigenCheck at h
  simp only [Bool.and_eq_true] at h
  exact ⟨entries_sound _ _ _ h.1.1.2 i j hi hj,entries_sound _ _ _ h.1.2 i j hi hj,entries_sound _ _ _ h.2 i j hi hj,entries_sound _ _ _ h.1.1.1 i j hi hj⟩
theorem projector_checker_sound [DecidableEq K] (n : Nat) (A P : M K)
    (h:projectorCheck n A P=true) (i j : Nat) (hi:i<n) (hj:j<n) :
    P i j=P j i ∧ mul (List.range n) P P i j=P i j ∧
    mul (List.range n) A P i j=mul (List.range n) P A i j := by
  unfold projectorCheck at h
  simp only [Bool.and_eq_true] at h
  exact ⟨entries_sound _ _ _ h.1.1 i j hi hj,entries_sound _ _ _ h.1.2 i j hi hj,entries_sound _ _ _ h.2 i j hi hj⟩
theorem resolvent_checker_sound [DecidableEq K] (n : Nat) (A R : M K) (z : K)
    (h:resolventCheck n A R z=true) (i j : Nat) (hi:i<n) (hj:j<n) :
    mul (List.range n) (shift A z) R i j=ident i j ∧
    mul (List.range n) R (shift A z) i j=ident i j := by
  unfold resolventCheck at h
  simp only [Bool.and_eq_true] at h
  exact ⟨entries_sound _ _ _ h.1 i j hi hj,entries_sound _ _ _ h.2 i j hi hj⟩

theorem sum_add (xs : List Nat) (f g : Nat → K) :
    sum xs (fun i=>f i+g i)=sum xs f+sum xs g := by
  induction xs with
  | nil => simp [sum];grind
  | cons i xs ih => simp only [sum,List.map_cons,List.sum_cons] at ih ⊢;grind
theorem sum_mul (xs : List Nat) (f : Nat → K) (a : K) :
    sum xs (fun i=>a*f i)=a*sum xs f := by
  induction xs with
  | nil => simp [sum];grind
  | cons i xs ih => simp only [sum,List.map_cons,List.sum_cons] at ih ⊢;grind
theorem sum_congr (xs : List Nat) (f g : Nat → K) (h : ∀ i∈xs,f i=g i) :
    sum xs f=sum xs g := by
  unfold sum; congr 1; exact List.map_congr_left h
theorem dot_scale (xs : List Nat) (a : K) (u v : V K) :
    dot xs (fun i=>a*u i) v=a*dot xs u v := by
  unfold dot;rw [←sum_mul];apply sum_congr;intro i _;grind
theorem projector_symmetric (xs : List Nat) (Q : M K) (i j : Nat) :
    projector xs Q i j=projector xs Q j i := by
  unfold projector; apply sum_congr;intro k _;grind
theorem resolvent_symmetric (xs : List Nat) (Q : M K) (l : V K) (z : K) (i j : Nat) :
    resolvent xs Q l z i j=resolvent xs Q l z j i := by
  unfold resolvent;apply sum_congr;intro k _;grind
-- Exact finite spectral sum, and its action on any supplied basis coordinate.
def weightedSum (xs : List Nat) (Q : M K) (w : V K) : M K :=
  fun i j=>sum xs (fun k=>w k*Q i k*Q j k)
theorem sum_zero (xs : List Nat) : sum xs (fun _=>(0:K))=0 := by
  induction xs with
  | nil=>simp [sum]
  | cons i xs ih=>simp only [sum,List.map_cons,List.sum_cons] at ih ⊢;grind
theorem sum_swap (xs ys : List Nat) (f : Nat→Nat→K) :
    sum xs (fun i=>sum ys (f i))=sum ys (fun j=>sum xs (fun i=>f i j)) := by
  induction xs with
  | nil=>
    change 0=sum ys (fun _=>0);rw [sum_zero]
  | cons i xs ih=>
    change sum ys (f i)+sum xs (fun j=>sum ys (f j))=
      sum ys (fun j=>f i j+sum xs (fun r=>f r j))
    rw [sum_add,ih]
theorem weighted_action (rows cols : List Nat) (Q : M K) (w v : V K) (i : Nat) :
    dot rows (fun j=>weightedSum cols Q w i j) v =
      sum cols (fun k=>w k*Q i k*dot rows (col Q k) v) := by
  unfold weightedSum dot col
  calc
    _ = sum rows (fun j=>sum cols (fun k=>(w k*Q i k*Q j k)*v j)) := by
      apply sum_congr;intro j _
      change sum cols (fun k=>w k*Q i k*Q j k)*v j=sum cols (fun k=>w k*Q i k*Q j k*v j)
      have he:sum cols (fun k=>w k*Q i k*Q j k)*v j=v j*sum cols (fun k=>w k*Q i k*Q j k) := by grind
      rw [he,←sum_mul];apply sum_congr;intro k _;grind
    _ = sum cols (fun k=>sum rows (fun j=>(w k*Q i k*Q j k)*v j)) := sum_swap rows cols _
    _ = _ := by
      apply sum_congr;intro k _;rw [←sum_mul];apply sum_congr;intro j _;grind
theorem sum_append (xs ys : List Nat) (f : Nat→K) :
    sum (xs++ys) f=sum xs f+sum ys f := by
  induction xs with
  | nil=>simp [sum];grind
  | cons i xs ih=>simp only [List.cons_append,sum,List.map_cons,List.sum_cons] at ih ⊢;grind
theorem range_indicator (n j : Nat) (c : K) :
    sum (List.range n) (fun i=>if i=j then c else 0)=(if j<n then c else 0) := by
  induction n with
  | zero=>simp [sum]
  | succ n ih=>
    rw [List.range_succ,sum_append,ih]
    simp only [sum,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil]
    by_cases h:n=j
    · subst j;simp;grind
    · simp only [h,ite_false]
      by_cases hj:j<n
      · have hh:j<n+1:=by omega
        simp [hj,hh];grind
      · have hh:¬j<n+1:=by omega
        simp [hj,hh];grind
theorem weighted_eigen_action (n : Nat) (Q : M K) (w : V K) (i j : Nat) (hj:j<n)
    (h:∀ k<n,dot (List.range n) (col Q k) (col Q j)=(if k=j then 1 else 0)) :
    dot (List.range n) (fun r=>weightedSum (List.range n) Q w i r) (col Q j)=w j*Q i j := by
  rw [weighted_action]
  have he:sum (List.range n) (fun k=>w k*Q i k*dot (List.range n) (col Q k) (col Q j))=
    sum (List.range n) (fun k=>if k=j then w j*Q i j else 0) := by
      apply sum_congr;intro k hk;rw [h k (List.mem_range.mp hk)];by_cases he:k=j <;> simp [he] <;> grind
  rw [he,range_indicator];simp [hj]
theorem resolvent_weighted (xs : List Nat) (Q : M K) (l : V K) (z : K) (i j : Nat) :
    resolvent xs Q l z i j=weightedSum xs Q (fun k=>1/(l k-z)) i j := by
  unfold resolvent weightedSum;apply sum_congr;intro k _;grind
theorem resolvent_eigen_action (n : Nat) (Q : M K) (l : V K) (z : K) (i j : Nat) (hj:j<n)
    (h:∀ k<n,dot (List.range n) (col Q k) (col Q j)=(if k=j then 1 else 0)) :
    dot (List.range n) (fun r=>resolvent (List.range n) Q l z i r) (col Q j)=Q i j/(l j-z) := by
  have he:(fun r=>resolvent (List.range n) Q l z i r)=(fun r=>weightedSum (List.range n) Q (fun k=>1/(l k-z)) i r) := by
    funext r;exact resolvent_weighted _ _ _ _ _ _
  rw [he,weighted_eigen_action _ _ _ _ _ hj h];grind
-- Characteristic and cancellation-resistant roots in exact arithmetic.
def characteristic (a b c d l : K) : K := (l-a)*(l-d)-b*c
def center (a d : K) : K := (a+d)/2
def disc (a b c d : K) : K := ((a-d)/2)^2+b*c
theorem characteristic_expanded (a b c d l : K) :
  characteristic a b c d l=l*l-(a+d)*l+(a*d-b*c) := by unfold characteristic;grind
theorem half_discriminant (a b c d l : K) (h2:(2:K)≠0) :
  characteristic a b c d l=(l-center a d)^2-disc a b c d := by unfold characteristic center disc;grind
theorem square_root_pair (a b c d r : K) (h2:(2:K)≠0) (h:r*r=disc a b c d) :
  characteristic a b c d (center a d+r)=0 ∧ characteristic a b c d (center a d-r)=0 := by
  rw [half_discriminant _ _ _ _ _ h2,half_discriminant _ _ _ _ _ h2];grind
theorem other_root (a b c d r : K) (h:r≠0) (hr:characteristic a b c d r=0) :
  characteristic a b c d ((a*d-b*c)/r)=0 := by
  rw [characteristic_expanded] at hr ⊢;grind
theorem triangular_roots (a b c d : K) (h:b*c=0) :
  characteristic a b c d a=0 ∧ characteristic a b c d d=0 := by unfold characteristic;grind
-- Actual exact plane rotation and annihilation condition for a Jacobi step.
def plane (c s a b d : K) : K × K × K :=
  (c*c*a-2*c*s*b+s*s*d,c*s*(a-d)+(c*c-s*s)*b,s*s*a+2*c*s*b+c*c*d)
theorem plane_trace (c s a b d : K) (h:c*c+s*s=1) :
  (plane c s a b d).1+(plane c s a b d).2.2=a+d := by unfold plane;grind
theorem plane_det (c s a b d : K) (h:c*c+s*s=1) :
  (plane c s a b d).1*(plane c s a b d).2.2-(plane c s a b d).2.1^2=a*d-b*b := by
  unfold plane;grind
theorem plane_annihilate (c s t a b d : K) (h:s=t*c) (ht:b*(1-t*t)=t*(d-a)) :
    (plane c s a b d).2.1=0 := by unfold plane;grind
theorem rotation_preserves_norm (c s x y : K) (h:c*c+s*s=1) :
  (c*x-s*y)^2+(s*x+c*y)^2=x*x+y*y := by grind
-- Exact coefficient residual bound under the explicit spectral expansion hypothesis.
def residualCoefficients (l a : V K) (z : K) : V K := fun i=>(l i-z)*a i
theorem coefficient_residual_identity (xs : List Nat) (l a : V K) (z : K) :
  dot xs (residualCoefficients l a z) (residualCoefficients l a z)=sum xs (fun i=>(l i-z)^2*(a i)^2) := by
  unfold dot residualCoefficients;apply sum_congr;intro i _;grind
-- Under orthonormal expansion the coefficient energy equals vector energy.
-- This theorem is a scalar finite bound, not proof of the spectral basis hypotheses.
theorem sum_nonnegative (xs : List Nat) (f : Nat→Rat) (h:∀ i∈xs,0≤f i) :
  0≤sum xs f := by
  induction xs with
  | nil => simp [sum]
  | cons i xs ih =>
    have hi:=h i (List.mem_cons_self)
    have ht:=ih (fun j hj=>h j (List.mem_cons_of_mem _ hj))
    simp only [sum,List.map_cons,List.sum_cons] at ht ⊢
    grind
theorem coefficient_gap_bound (xs : List Nat) (l a : V Rat) (z g : Rat)
    (h:∀ i∈xs,g*g≤(l i-z)^2) :
    g*g*dot xs a a≤dot xs (residualCoefficients l a z) (residualCoefficients l a z) := by
  rw [coefficient_residual_identity]
  have hn:∀ i∈xs,0≤((l i-z)^2-g*g)*(a i)^2 := by
    intro i hi
    have h1:0≤(l i-z)^2-g*g := by have hh:=h i hi;grind
    have h2:0≤(a i)^2 := by
      rcases Rat.le_total (a := 0) (b := a i) with hp|hm
      · exact Rat.pow_nonneg hp
      · have hp:0≤ -(a i) := by grind
        have hq:0≤ (-(a i))^2 := Rat.pow_nonneg hp
        have he:(-(a i))^2=(a i)^2 := by grind
        rw [he] at hq;exact hq
    exact Rat.mul_nonneg h1 h2
  have hs:=sum_nonnegative xs _ hn
  have hh:sum xs (fun i=>((l i-z)^2-g*g)*(a i)^2)=
      sum xs (fun i=>(l i-z)^2*(a i)^2)-(g*g)*dot xs a a := by
    have hsub:sum xs (fun i=>((l i-z)^2-g*g)*(a i)^2)=
        sum xs (fun i=>(l i-z)^2*(a i)^2)+sum xs (fun i=> -(g*g)*(a i)^2) := by
      rw [←sum_add];apply sum_congr;intro i _;grind
    rw [hsub,sum_mul];unfold dot
    have hsq:sum xs (fun i=>(a i)^2)=sum xs (fun i=>a i*a i) := by
      apply sum_congr;intro i _;grind
    rw [hsq];grind
  rw [hh] at hs;grind
def sampleA : M Rat := fun i j=>if i=j then (if i=0 then 1 else 3) else 0
def sampleL : V Rat := fun i=>if i=0 then 1 else 3
theorem eigen_example : eigenCheck 2 sampleA ident sampleL=true := by
  simp [eigenCheck,checkEntries,sampleA,sampleL,ident,tr,mul,eigenScaled,sum,List.range_succ] <;> grind
theorem projector_example : projectorCheck 2 sampleA (projector [0] ident)=true := by
  simp [projectorCheck,checkEntries,sampleA,projector,ident,tr,mul,sum,List.range_succ] <;> grind
theorem resolvent_example : resolventCheck 2 sampleA (resolvent [0,1] ident sampleL 0) 0=true := by
  simp [resolventCheck,checkEntries,sampleA,sampleL,resolvent,shift,ident,mul,sum,List.range_succ] <;> grind
-- Bounded loop schedule: at most n(n-1)/2 candidate rotations per complete sweep.
def pairs : Nat→Nat
  | 0=>0
  | n+1=>pairs n+n
theorem pair_count (n : Nat) : 2*pairs n+n=n*n := by
  induction n with
  | zero=>decide
  | succ n ih =>
    simp only [pairs,Nat.succ_mul,Nat.mul_succ,Nat.mul_add]
    omega
theorem sweep_cap (n sweeps : Nat) (hn:n≤32) (hs:sweeps≤80) : sweeps*pairs n≤39680 := by
  have hp:=pair_count n
  have hnn:n*n≤32*32 := Nat.mul_le_mul hn hn
  have hpair:pairs n≤496 := by
    by_cases h:n≤31
    · have hnn:n*n≤31*31 := Nat.mul_le_mul h h
      omega
    · have h32:n=32 := by omega
      subst n;decide
  exact Nat.mul_le_mul hs hpair
end MathKit.SymmetricSpectralDepth
