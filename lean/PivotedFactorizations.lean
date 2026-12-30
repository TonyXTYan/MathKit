import Std
/- Exact bounded indexed factorisation reference and certifying checkers.
   These establish mathematical hypotheses, not a binary64 error theorem. -/
namespace MathKit.PivotedFactorizations
open Lean.Grind
variable {K : Type} [Field K]
abbrev V (K : Type) := Nat → K
abbrev M (K : Type) := Nat → Nat → K

def sum (xs : List Nat) (f : Nat → K) : K := (xs.map f).sum
def dot (xs : List Nat) (u v : V K) : K := sum xs (fun i=>u i*v i)
def vadd (u v : V K) : V K := fun i=>u i+v i
def vsub (u v : V K) : V K := fun i=>u i-v i
def vscale (a : K) (u : V K) : V K := fun i=>a*u i

theorem sum_add (xs : List Nat) (f g : Nat → K) :
    sum xs (fun i=>f i+g i)=sum xs f+sum xs g := by
  induction xs with
  | nil => simp [sum];grind
  | cons i xs ih => simp only [sum,List.map_cons,List.sum_cons] at ih ⊢;grind
theorem sum_mul_left (xs : List Nat) (f : Nat → K) (a : K) :
    sum xs (fun i=>a*f i)=a*sum xs f := by
  induction xs with
  | nil => simp [sum];grind
  | cons i xs ih => simp only [sum,List.map_cons,List.sum_cons] at ih ⊢;grind
theorem sum_mul_right (xs : List Nat) (f : Nat → K) (a : K) :
    sum xs (fun i=>f i*a)=sum xs f*a := by
  induction xs with
  | nil => simp [sum];grind
  | cons i xs ih => simp only [sum,List.map_cons,List.sum_cons] at ih ⊢;grind
theorem sum_sub (xs : List Nat) (f g : Nat → K) :
    sum xs (fun i=>f i-g i)=sum xs f-sum xs g := by
  induction xs with
  | nil => simp [sum];grind
  | cons i xs ih => simp only [sum,List.map_cons,List.sum_cons] at ih ⊢;grind
theorem sum_congr (xs : List Nat) (f g : Nat → K) (h : ∀ i∈xs,f i=g i) :
    sum xs f=sum xs g := by
  unfold sum
  congr 1
  exact List.map_congr_left h
theorem dot_symm (xs : List Nat) (u v : V K) : dot xs u v=dot xs v u := by
  unfold dot
  apply sum_congr
  intro i _
  grind
theorem dot_add_left (xs : List Nat) (u v w : V K) :
    dot xs (vadd u v) w=dot xs u w+dot xs v w := by
  unfold dot vadd
  rw [←sum_add]
  apply sum_congr
  intro i _
  grind
theorem dot_scale_left (xs : List Nat) (a : K) (u v : V K) :
    dot xs (vscale a u) v=a*dot xs u v := by
  unfold dot vscale
  rw [←sum_mul_left]
  apply sum_congr
  intro i _
  grind
theorem dot_sub_left (xs : List Nat) (u v w : V K) :
    dot xs (vsub u v) w=dot xs u w-dot xs v w := by
  unfold dot vsub
  rw [←sum_sub]
  apply sum_congr
  intro i _
  grind
theorem dot_sub_right (xs : List Nat) (u v w : V K) :
    dot xs w (vsub u v)=dot xs w u-dot xs w v := by
  rw [dot_symm xs w _,dot_sub_left,dot_symm xs u w,dot_symm xs v w]
theorem dot_scale_right (xs : List Nat) (a : K) (u v : V K) :
    dot xs u (vscale a v)=a*dot xs u v := by
  rw [dot_symm xs u _,dot_scale_left,dot_symm xs v u]

-- Indexed arithmetic and exact finite checkers.
def mul (inner : List Nat) (A B : M K) : M K :=
  fun i j=>sum inner (fun k=>A i k*B k j)
def transpose (A : M K) : M K := fun i j=>A j i
def identity : M K := fun i j=>if i=j then 1 else 0
def permRows (A : M K) (p : Nat→Nat) : M K := fun i j=>A (p i) j
def permCols (A : M K) (p : Nat→Nat) : M K := fun i j=>A i (p j)
def checkEntries [DecidableEq K] (rows cols : List Nat) (A B : M K) : Bool :=
  rows.all (fun i=>cols.all (fun j=>decide (A i j=B i j)))
def checkPermutation (n : Nat) (p : Nat→Nat) : Bool :=
  (List.range n).all (fun i=>decide (p i<n) && (List.range n).all (fun j=>decide (p i=p j → i=j)))
def checkUpper [DecidableEq K] (m n : Nat) (A : M K) : Bool :=
  (List.range m).all (fun i=>(List.range n).all (fun j=>decide (j<i → A i j=0)))
def checkUnitLower [DecidableEq K] (n : Nat) (A : M K) : Bool :=
  (List.range n).all (fun i=>(List.range n).all (fun j=>decide ((i<j → A i j=0) ∧ (i=j → A i j=1))))

omit [Field K] in
theorem entries_sound [DecidableEq K] (rows cols : List Nat) (A B : M K)
    (h:checkEntries rows cols A B=true) (i j : Nat) (hi:i∈rows) (hj:j∈cols) :
    A i j=B i j := by
  unfold checkEntries at h
  rw [List.all_eq_true] at h
  have h1:=h i hi
  rw [List.all_eq_true] at h1
  exact of_decide_eq_true (h1 j hj)

theorem permutation_sound (n : Nat) (p : Nat→Nat) (h:checkPermutation n p=true)
    (i j : Nat) (hi:i<n) (hj:j<n) :
    p i<n ∧ (p i=p j → i=j) := by
  unfold checkPermutation at h
  rw [List.all_eq_true] at h
  have h1:=h i (List.mem_range.mpr hi)
  simp only [Bool.and_eq_true] at h1
  have h2:=h1.2
  rw [List.all_eq_true] at h2
  exact ⟨of_decide_eq_true h1.1,of_decide_eq_true (h2 j (List.mem_range.mpr hj))⟩

theorem upper_sound [DecidableEq K] (m n : Nat) (A : M K)
    (h:checkUpper m n A=true) (i j : Nat) (hi:i<m) (hj:j<n) (hji:j<i) : A i j=0 := by
  unfold checkUpper at h
  rw [List.all_eq_true] at h
  have h1:=h i (List.mem_range.mpr hi)
  rw [List.all_eq_true] at h1
  exact (_root_.of_decide_eq_true (h1 j (List.mem_range.mpr hj))) hji

theorem unit_lower_sound [DecidableEq K] (n : Nat) (A : M K)
    (h:checkUnitLower n A=true) (i j : Nat) (hi:i<n) (hj:j<n) :
    (i<j → A i j=0) ∧ (i=j → A i j=1) := by
  unfold checkUnitLower at h
  rw [List.all_eq_true] at h
  have h1:=h i (List.mem_range.mpr hi)
  rw [List.all_eq_true] at h1
  exact of_decide_eq_true (h1 j (List.mem_range.mpr hj))

def luCheck [DecidableEq K] (n : Nat) (A L U : M K) (p : Nat→Nat) : Bool :=
  checkPermutation n p && checkUnitLower n L && checkUpper n n U &&
    checkEntries (List.range n) (List.range n) (permRows A p) (mul (List.range n) L U)
def qrCheck [DecidableEq K] (m n k : Nat) (A Q R : M K) (p : Nat→Nat) : Bool :=
  decide (k=min m n) && checkPermutation n p && checkUpper k n R &&
    checkEntries (List.range m) (List.range n) (permCols A p) (mul (List.range k) Q R) &&
    checkEntries (List.range k) (List.range k) (mul (List.range m) (transpose Q) Q) identity

theorem lu_checker_sound [DecidableEq K] (n : Nat) (A L U : M K) (p : Nat→Nat)
    (h:luCheck n A L U p=true) (i j : Nat) (hi:i<n) (hj:j<n) :
    permRows A p i j=mul (List.range n) L U i j := by
  unfold luCheck at h
  simp only [Bool.and_eq_true] at h
  exact entries_sound _ _ _ _ h.2 i j (List.mem_range.mpr hi) (List.mem_range.mpr hj)

theorem qr_checker_factor_sound [DecidableEq K] (m n k : Nat) (A Q R : M K) (p : Nat→Nat)
    (h:qrCheck m n k A Q R p=true) (i j : Nat) (hi:i<m) (hj:j<n) :
    permCols A p i j=mul (List.range k) Q R i j := by
  unfold qrCheck at h
  simp only [Bool.and_eq_true] at h
  exact entries_sound _ _ _ _ h.1.2 i j (List.mem_range.mpr hi) (List.mem_range.mpr hj)
theorem qr_checker_orthogonal_sound [DecidableEq K] (m n k : Nat) (A Q R : M K) (p : Nat→Nat)
    (h:qrCheck m n k A Q R p=true) (i j : Nat) (hi:i<k) (hj:j<k) :
    mul (List.range m) (transpose Q) Q i j=identity i j := by
  unfold qrCheck at h
  simp only [Bool.and_eq_true] at h
  exact entries_sound _ _ _ _ h.2 i j (List.mem_range.mpr hi) (List.mem_range.mpr hj)

theorem lu_checker_triangular [DecidableEq K] (n : Nat) (A L U : M K) (p : Nat→Nat)
    (h:luCheck n A L U p=true) (i j : Nat) (hi:i<n) (hj:j<n) :
    ((i<j → L i j=0) ∧ (i=j → L i j=1)) ∧ (j<i → U i j=0) := by
  unfold luCheck at h
  simp only [Bool.and_eq_true] at h
  exact ⟨unit_lower_sound _ _ h.1.1.2 i j hi hj,upper_sound _ _ _ h.1.2 i j hi hj⟩

-- Elementary pivot operations preserve exact row equations.
def swapRows (A : M K) (i k : Nat) : M K :=
  fun r c=>if r=i then A k c else if r=k then A i c else A r c
def eliminate (A : M K) (i k : Nat) (f : K) : M K :=
  fun r c=>if r=i then A i c-f*A k c else A r c
def matvec (xs : List Nat) (A : M K) (x : V K) : V K := fun i=>dot xs (A i) x

theorem row_elimination (xs : List Nat) (A : M K) (x : V K) (i k : Nat) (f : K) :
    matvec xs (eliminate A i k f) x i=matvec xs A x i-f*matvec xs A x k := by
  have hr : eliminate A i k f i=vsub (A i) (vscale f (A k)) := by
    funext j
    simp [eliminate,vsub,vscale]
  simp only [matvec,hr]
  rw [dot_sub_left,dot_scale_left]

theorem row_swap (xs : List Nat) (A : M K) (x : V K) (i k : Nat) :
    matvec xs (swapRows A i k) x i=matvec xs A x k := by
  have hr : swapRows A i k i=A k := by funext j;simp [swapRows]
  simp [matvec,hr]

theorem elimination_annihilates (A : M K) (i k : Nat) (h:A k k≠0) :
    eliminate A i k (A i k/A k k) i k=0 := by
  simp only [eliminate,ite_true]
  have hh:=Field.div_mul_cancel (x:=A i k) h
  grind

theorem row_equivalence (a b c d f : K) :
    (a=b ∧ c=d) ↔ (a-f*c=b-f*d ∧ c=d) := by grind

-- The forward/back substitution reference is a per-row recurrence.
-- Each entry has a nonzero diagonal, and the tail/head is already known.
def triangularStep (pivot rhs tail : K) : K := (rhs-tail)/pivot
theorem triangular_solves_row (pivot rhs tail : K) (h:pivot≠0) :
    pivot*triangularStep pivot rhs tail+tail=rhs := by
  unfold triangularStep
  have hh:=Field.div_mul_cancel (x:=rhs-tail) h
  grind
theorem triangular_unique (pivot rhs tail x : K) (h:pivot≠0) (hx:pivot*x+tail=rhs) :
    x=triangularStep pivot rhs tail := by
  unfold triangularStep
  grind

-- Exact Householder vector action, actual reflectors used by the runtime.
def reflect (xs : List Nat) (v x : V K) : V K :=
  vsub x (vscale (2*dot xs v x/dot xs v v) v)
theorem reflect_dot (xs : List Nat) (v x : V K) (h:dot xs v v≠0) :
    dot xs v (reflect xs v x)= -dot xs v x := by
  unfold reflect
  rw [dot_sub_right,dot_scale_right]
  have hh:=Field.div_mul_cancel (x:=2*dot xs v x) h
  grind

theorem reflect_involution (xs : List Nat) (v x : V K) (h:dot xs v v≠0) :
    reflect xs v (reflect xs v x)=x := by
  funext i
  unfold reflect at *
  simp only [vsub,vscale]
  have hh:=reflect_dot xs v x h
  unfold reflect at hh
  grind

-- H is orthogonal in the exact dot product, i.e. HᵀH=I as an operator.
theorem reflect_preserves_dot (xs : List Nat) (v x y : V K) (h:dot xs v v≠0) :
    dot xs (reflect xs v x) (reflect xs v y)=dot xs x y := by
  have hy:=reflect_dot xs v y h
  have hxy : dot xs x (reflect xs v y)=dot xs x y-(2*dot xs v y/dot xs v v)*dot xs x v := by
    unfold reflect
    rw [dot_sub_right,dot_scale_right]
  calc
    dot xs (reflect xs v x) (reflect xs v y) =
        dot xs x (reflect xs v y)-(2*dot xs v x/dot xs v v)*dot xs v (reflect xs v y) := by
      conv => lhs; arg 2; rw [reflect]
      rw [dot_sub_left,dot_scale_left]
    _ = _ := by
      rw [hy,hxy,dot_symm xs x v]
      grind

-- For v=x-alpha*e, ||e||²=1 and alpha²=||x||², the actual
-- reflector annihilates the other components, provided v is nonzero.
theorem householder_ratio (xs : List Nat) (x e : V K) (alpha : K)
    (he:dot xs e e=1) (ha:alpha*alpha=dot xs x x) :
    let v:=vsub x (vscale alpha e)
    dot xs v v=2*dot xs v x := by
  dsimp only
  simp only [dot_sub_left,dot_sub_right,dot_scale_left,dot_scale_right,he]
  rw [dot_symm xs x e]
  grind

theorem householder_annihilation (xs : List Nat) (x e : V K) (alpha : K)
    (he:dot xs e e=1) (ha:alpha*alpha=dot xs x x)
    (hv:dot xs (vsub x (vscale alpha e)) (vsub x (vscale alpha e))≠0) :
    reflect xs (vsub x (vscale alpha e)) x=vscale alpha e := by
  have hh:=householder_ratio xs x e alpha he ha
  funext i
  unfold reflect
  simp only [vsub,vscale]
  grind

-- Composition of a finite reflector list is the exact reference for Q.
def reflectFold (xs : List Nat) (vs : List (V K)) (x : V K) : V K :=
  vs.foldl (fun u v=>reflect xs v u) x
theorem reflector_product (xs : List Nat) (vs : List (V K)) (x y : V K)
    (h:∀ v∈vs,dot xs v v≠0) :
    dot xs (reflectFold xs vs x) (reflectFold xs vs y)=dot xs x y := by
  induction vs generalizing x y with
  | nil => rfl
  | cons v vs ih =>
    simp only [reflectFold,List.foldl_cons]
    have hh:∀ w∈vs,dot xs w w≠0:=fun w hw=>h w (List.mem_cons_of_mem _ hw)
    have hv:=h v (List.mem_cons_self)
    rw [←reflectFold,←reflectFold,ih _ _ hh,reflect_preserves_dot _ _ _ _ hv]

-- Sum interchange for a finite basis, and actual orthogonal projection
-- coefficients from an exactly orthonormal Q (not approximate FP Q).
theorem sum_const (xs : List Nat) : sum xs (fun _=>(0:K))=0 := by
  induction xs with
  | nil => simp [sum]
  | cons i xs ih => simp only [sum,List.map_cons,List.sum_cons] at ih ⊢;grind

theorem sum_swap (xs ys : List Nat) (f : Nat→Nat→K) :
    sum xs (fun i=>sum ys (f i))=sum ys (fun j=>sum xs (fun i=>f i j)) := by
  induction xs with
  | nil =>
    change 0=sum ys (fun _=>0)
    rw [sum_const]
  | cons i xs ih =>
    change sum ys (f i)+sum xs (fun j=>sum ys (f j))=
      sum ys (fun j=>f i j+sum xs (fun r=>f r j))
    rw [sum_add,ih]

theorem sum_append (xs ys : List Nat) (f : Nat→K) :
    sum (xs++ys) f=sum xs f+sum ys f := by
  induction xs with
  | nil => simp [sum];grind
  | cons i xs ih => simp only [List.cons_append,sum,List.map_cons,List.sum_cons] at ih ⊢;grind

theorem range_indicator (n j : Nat) (c : K) :
    sum (List.range n) (fun i=>if i=j then c else 0)=(if j<n then c else 0) := by
  induction n with
  | zero => simp [sum]
  | succ n ih =>
    rw [List.range_succ,sum_append,ih]
    simp only [sum,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil]
    by_cases h:n=j
    · subst j; simp;grind
    · simp only [h,ite_false]
      by_cases hj:j<n
      · have hh:j<n+1:=by omega
        simp [hj,hh];grind
      · have hh:¬j<n+1:=by omega
        simp [hj,hh];grind

def linComb (cols : List Nat) (Q : M K) (c : V K) : V K :=
  fun i=>sum cols (fun j=>c j*Q i j)
def column (Q : M K) (j : Nat) : V K := fun i=>Q i j
def projectionCoefficients (rows : List Nat) (Q : M K) (b : V K) : V K :=
  fun j=>dot rows (column Q j) b

theorem lincomb_dot (rows cols : List Nat) (Q : M K) (c w : V K) :
    dot rows (linComb cols Q c) w=
    sum cols (fun j=>c j*dot rows (column Q j) w) := by
  unfold dot linComb column
  calc
    _ = sum rows (fun i=>sum cols (fun j=>(c j*Q i j)*w i)) := by
      apply sum_congr
      intro i _
      exact (sum_mul_right cols _ _).symm
    _ = sum cols (fun j=>sum rows (fun i=>(c j*Q i j)*w i)) := sum_swap rows cols _
    _ = _ := by
      apply sum_congr
      intro j _
      rw [←sum_mul_left]
      apply sum_congr
      intro i _
      grind

theorem projection_orthogonality (rows : List Nat) (n : Nat) (Q : M K) (b : V K)
    (h:∀ i<n,∀ j<n,dot rows (column Q i) (column Q j)=(if i=j then 1 else 0))
    (j : Nat) (hj:j<n) :
    dot rows (vsub b (linComb (List.range n) Q (projectionCoefficients rows Q b))) (column Q j)=0 := by
  rw [dot_sub_left,lincomb_dot]
  have hs : sum (List.range n) (fun k=>projectionCoefficients rows Q b k*dot rows (column Q k) (column Q j))=
      sum (List.range n) (fun k=>if k=j then projectionCoefficients rows Q b j else 0) := by
    apply sum_congr
    intro k hk
    rw [h k (List.mem_range.mp hk) j hj]
    by_cases he:k=j
    · subst k; simp; grind
    · simp [he];grind
  rw [hs,range_indicator]
  simp only [hj,ite_true,projectionCoefficients]
  rw [dot_symm rows b (column Q j)]
  grind

-- Exact residual certificate and Pythagorean minimisation algebra.
def normSq (xs : List Nat) (x : V K) : K := dot xs x x
theorem residual_pythagoras (xs : List Nat) (r delta : V K) (h:dot xs r delta=0) :
    normSq xs (vsub r delta)=normSq xs r+normSq xs delta := by
  unfold normSq
  rw [dot_sub_left,dot_sub_right,dot_sub_right,dot_symm xs delta r,h]
  grind

-- With nonnegative correction norm (real inner product) this proves
-- minimum objective; uniqueness requires positive-definiteness and
-- full-column rank, not merely a numerical rank estimate.
theorem least_squares_minimum_rat (xs : List Nat) (r delta : V Rat)
    (h:dot xs r delta=0) (hn:0≤normSq xs delta) :
    normSq xs r≤normSq xs (vsub r delta) := by
  rw [residual_pythagoras xs r delta h]
  grind

theorem least_squares_unique_direction (xs : List Nat) (r delta : V K)
    (h:dot xs r delta=0) (he:normSq xs (vsub r delta)=normSq xs r) :
    normSq xs delta=0 := by
  rw [residual_pythagoras xs r delta h] at he
  grind

theorem least_squares_full_rank_unique (rows cols : List Nat) (A : M K) (r d : V K)
    (h:dot rows r (matvec cols A d)=0)
    (he:normSq rows (vsub r (matvec cols A d))=normSq rows r)
    (hpd:∀ v:V K,normSq rows v=0 → ∀ i∈rows,v i=0)
    (hinj:(∀ i∈rows,matvec cols A d i=0) → ∀ j∈cols,d j=0) :
    ∀ j∈cols,d j=0 := by
  apply hinj
  apply hpd
  exact least_squares_unique_direction rows r (matvec cols A d) h he

-- Kernel-evaluated exact checker samples, independent of floating factors.
def sampleA (i j : Nat) : Rat := if i=0 then (if j=0 then 0 else 2) else (if j=0 then 1 else 3)
def sampleU (i j : Nat) : Rat := if i=0 then (if j=0 then 1 else 3) else (if j=0 then 0 else 2)
def sampleSwap (i : Nat) : Nat := if i=0 then 1 else 0
theorem lu_exact_example : luCheck 2 sampleA (identity : M Rat) sampleU sampleSwap=true := by
  simp [luCheck,checkPermutation,checkUnitLower,checkUpper,checkEntries,permRows,mul,identity,sum,sampleA,sampleU,sampleSwap,List.range_succ] <;> grind
def sampleQ (i j : Nat) : Rat := if i=j then 0 else 1
theorem qr_exact_example : qrCheck 2 2 2 sampleQ sampleQ (identity : M Rat) (fun i=>i)=true := by
  simp [qrCheck,checkPermutation,checkUpper,checkEntries,permCols,mul,transpose,identity,sum,sampleQ,List.range_succ] <;> grind

-- Reference fold terminates structurally, with one application per
-- supplied reflector, at most min(m,n) as required by qrCheck.
omit [Field K] in
theorem reflector_count (m n k : Nat) (vs : List (V K))
    (h:k=min m n) (hl:vs.length=k) : vs.length≤m ∧ vs.length≤n := by omega

end MathKit.PivotedFactorizations
