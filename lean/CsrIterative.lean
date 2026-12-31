import Std
/- Exact finite Arnoldi/Givens/stationary reference. CSR topology and exact
   matvec identities inherited from separate CsrSpectral module. -/
namespace MathKit.CsrIterative
open Lean.Grind
variable {K : Type} [Field K]
abbrev Vec (K : Type) (n : Nat) := Fin n→K
def vzero : Vec K n := fun _=>0
def vadd (x y : Vec K n) : Vec K n := fun i=>x i+y i
def vsub (x y : Vec K n) : Vec K n := fun i=>x i-y i
def scale (a : K) (x : Vec K n) : Vec K n := fun i=>a*x i
def dot : {n : Nat}→Vec K n→Vec K n→K
  | 0,_,_=>0
  | n+1,x,y=>dot (fun i=>x i.castSucc) (fun i=>y i.castSucc)+x (Fin.last n)*y (Fin.last n)
theorem dot_add (x y z : Vec K n) : dot (vadd x y) z=dot x z+dot y z := by
  induction n with
  | zero=>simp [dot];grind
  | succ n ih=>
    have hh:=ih (fun i : Fin n=>x i.castSucc) (fun i=>y i.castSucc) (fun i=>z i.castSucc)
    change dot (fun i : Fin n=>x i.castSucc+y i.castSucc) (fun i=>z i.castSucc) = _ at hh
    simp only [dot,vadd];rw [hh];grind
theorem dot_sub (x y z : Vec K n) : dot (vsub x y) z=dot x z-dot y z := by
  induction n with
  | zero=>simp [dot];grind
  | succ n ih=>
    have hh:=ih (fun i : Fin n=>x i.castSucc) (fun i=>y i.castSucc) (fun i=>z i.castSucc)
    change dot (fun i : Fin n=>x i.castSucc-y i.castSucc) (fun i=>z i.castSucc) = _ at hh
    simp only [dot,vsub];rw [hh];grind
theorem dot_scale (a : K) (x y : Vec K n) : dot (scale a x) y=a*dot x y := by
  induction n with
  | zero=>simp [dot];grind
  | succ n ih=>
    have hh:=ih (fun i : Fin n=>x i.castSucc) (fun i=>y i.castSucc)
    change dot (fun i : Fin n=>a*x i.castSucc) (fun i=>y i.castSucc) = _ at hh
    simp only [dot,scale];rw [hh];grind
theorem dot_comm (x y : Vec K n) : dot x y=dot y x := by
  induction n with
  | zero=>rfl
  | succ n ih=>simp [dot,ih];grind
def projection (v w : Vec K n) := vsub w (scale (dot v w) v)
theorem projection_orthogonal (v w : Vec K n) (hv : dot v v=1) :
    dot (projection v w) v=0 := by
  unfold projection;rw [dot_sub,dot_scale,hv,dot_comm];grind
theorem projection_preserves (v u w : Vec K n) (hvu : dot v u=0) (hwu : dot w u=0) :
    dot (projection v w) u=0 := by
  unfold projection;rw [dot_sub,dot_scale,hvu,hwu];grind

-- Actual sequential MGS pass records coefficients and remaining vector.
def mgs (w : Vec K n) : List (Vec K n)→Vec K n × List K
  | []=>(w,[])
  | v::vs=>
    let h:=dot v w
    let r:=mgs (vsub w (scale h v)) vs
    (r.1,h::r.2)
def combine : List (Vec K n)→List K→Vec K n
  | v::vs,h::hs=>vadd (scale h v) (combine vs hs)
  | _,_=>vzero
theorem mgs_length (w : Vec K n) (vs : List (Vec K n)) : (mgs w vs).2.length=vs.length := by
  induction vs generalizing w with
  | nil=>rfl
  | cons v vs ih=>simp [mgs,ih]
theorem mgs_reconstruct (w : Vec K n) (vs : List (Vec K n)) :
    w=vadd (combine vs (mgs w vs).2) (mgs w vs).1 := by
  induction vs generalizing w with
  | nil=>funext i;simp [mgs,combine,vadd,vzero];grind
  | cons v vs ih=>
    funext i
    have h:=congrFun (ih (vsub w (scale (dot v w) v))) i
    simp [mgs,combine,vadd,vsub,scale] at *
    grind
theorem mgs_preserves (w u : Vec K n) (vs : List (Vec K n))
    (h : dot w u=0) (ortho : ∀ v∈vs,dot v u=0) : dot (mgs w vs).1 u=0 := by
  induction vs generalizing w with
  | nil=>exact h
  | cons v vs ih=>
    simp only [mgs]
    apply ih
    · exact projection_preserves v u w (ortho v (by simp)) h
    · intro x hx;exact ortho x (by simp [hx])
theorem mgs_orthogonal (w : Vec K n) (vs : List (Vec K n)) (u : Vec K n)
    (hu : u∈vs) (unit : ∀ v∈vs,dot v v=1)
    (ortho : ∀ v∈vs,∀ q∈vs,v≠q→dot v q=0)
    (distinct : vs.Nodup) : dot (mgs w vs).1 u=0 := by
  induction vs generalizing w with
  | nil=>simp at hu
  | cons v vs ih=>
    simp only [List.mem_cons] at hu
    rcases hu with he | ht
    · subst u
      simp only [mgs]
      apply mgs_preserves
      · exact projection_orthogonal v w (unit v (by simp))
      · intro z hz
        have hne : z≠v := by intro h;subst z;exact (List.nodup_cons.mp distinct).1 hz
        exact ortho z (by simp [hz]) v (by simp) hne
    · simp only [mgs]
      apply ih _ ht
      · intro x hx;exact unit x (by simp [hx])
      · intro x hx y hy hn;exact ortho x (by simp [hx]) y (by simp [hy]) hn
      · exact (List.nodup_cons.mp distinct).2

def mgsTwo (w : Vec K n) (vs : List (Vec K n)) : Vec K n × List K :=
  let a:=mgs w vs
  let b:=mgs a.1 vs
  (b.1,List.zipWith (·+·) a.2 b.2)
theorem combine_add (vs : List (Vec K n)) (a b : List K)
    (ha : a.length=vs.length) (hb : b.length=vs.length) :
    combine vs (List.zipWith (·+·) a b)=vadd (combine vs a) (combine vs b) := by
  induction vs generalizing a b with
  | nil=>funext i;simp [combine,vzero,vadd];grind
  | cons v vs ih=>
    cases a with
    | nil=>simp at ha
    | cons a as=>
      cases b with
      | nil=>simp at hb
      | cons b bs=>
        simp only [List.length_cons,Nat.succ.injEq] at ha hb
        simp only [List.zipWith_cons_cons,combine,ih as bs ha hb]
        funext i;simp [vadd,scale];grind
theorem two_pass_reconstruct (w : Vec K n) (vs : List (Vec K n)) :
    w=vadd (combine vs (mgsTwo w vs).2) (mgsTwo w vs).1 := by
  unfold mgsTwo;dsimp
  rw [combine_add vs _ _ (mgs_length w vs) (mgs_length (mgs w vs).1 vs)]
  have a:=mgs_reconstruct w vs
  have b:=mgs_reconstruct (mgs w vs).1 vs
  funext i
  have aa:=congrFun a i;have bb:=congrFun b i
  simp [vadd] at *;grind
theorem two_pass_arnoldi (w : Vec K n) (vs : List (Vec K n)) (beta : K)
    (hb : beta≠0) :
    w=vadd (combine vs (mgsTwo w vs).2) (scale beta (scale (1/beta) (mgsTwo w vs).1)) := by
  have h:=two_pass_reconstruct w vs
  funext i;have hi:=congrFun h i;simp [scale,vadd] at *;grind
theorem normalized_unit (w : Vec K n) (beta : K) (hb : beta≠0) (hn : beta^2=dot w w) :
    dot (scale (1/beta) w) (scale (1/beta) w)=1 := by
  rw [dot_scale,dot_comm w _,dot_scale,← hn];grind

-- Exact Givens rotation and sequential adjacent-row application.
def rotate (c s a b : K) : K×K := (c*a+s*b,-s*a+c*b)
theorem givens_norm (a b c s : K) (h : c^2+s^2=1) :
    (rotate c s a b).1^2+(rotate c s a b).2^2=a^2+b^2 := by
  simp [rotate];grind
theorem givens_eliminate (a b rho : K) (hr : rho≠0) (h : rho^2=a^2+b^2) :
    rotate (a/rho) (b/rho) a b=(rho,0) := by
  simp [rotate];constructor <;> grind
def energy : List K→K
  | []=>0
  | x::xs=>x^2+energy xs
def applyGivens : List (K×K)→List K→List K
  | (c,s)::rs,a::b::xs=>
    let r:=rotate c s a b
    r.1::applyGivens rs (r.2::xs)
  | _,xs=>xs
theorem givens_sequence_energy (rs : List (K×K)) (xs : List K)
    (h : ∀ r∈rs,r.1^2+r.2^2=1) :
    energy (applyGivens rs xs)=energy xs := by
  induction rs generalizing xs with
  | nil=>rfl
  | cons r rs ih=>
    cases r with
    | mk c s=>
      cases xs with
      | nil=>rfl
      | cons a xs=>
        cases xs with
        | nil=>rfl
        | cons b xs=>
          simp only [applyGivens,energy]
          rw [ih _ (by intro t ht;exact h t (by simp [ht]))]
          simp only [energy]
          have he:=givens_norm a b c s (h (c,s) (by simp))
          grind

def rowDot : List K→List K→K
  | a::as,b::bs=>a*b+rowDot as bs
  | _,_=>0
section
variable [DecidableEq K]
/-- Exact reverse triangular recurrence: head row starts at its pivot. -/
def backSub : List (K×List K×K)→Option (List K)
  | []=>some []
  | (d,coeff,b)::rows=>
    if d=0 then none else
      match backSub rows with
      | none=>none
      | some y=>some ((b-rowDot coeff y)/d::y)
def checkUpper : List (K×List K×K)→List K→Prop
  | [],[]=>True
  | (d,coeff,b)::rows,x::xs=>d*x+rowDot coeff xs=b ∧ checkUpper rows xs
  | _,_=>False
theorem backSub_sound (rows : List (K×List K×K)) (x : List K) (h : backSub rows=some x) :
    checkUpper rows x := by
  induction rows generalizing x with
  | nil=>simp [backSub] at h;subst x;trivial
  | cons r rs ih=>
    obtain ⟨d,coeff,b⟩:=r
    by_cases hd:d=0
    · simp [backSub,hd] at h
    · cases hr:backSub rs with
      | none=>simp [backSub,hd,hr] at h
      | some y=>
        simp [backSub,hd,hr] at h;subst x
        simp only [checkUpper];constructor
        · grind
        · exact ih y hr

end

-- True residual identities for returned candidates; stationary exact row update.
theorem stationary_row (a off b : K) (ha : a≠0) :
    a*((b-off)/a)+off=b := by grind
theorem least_squares_orthogonal (r d : Vec Rat n) (h : dot r d=0) :
    dot (vadd r d) (vadd r d)=dot r r+dot d d := by
  rw [dot_add,dot_comm r (vadd r d),dot_add,dot_comm d (vadd r d),dot_add,dot_comm d r,h]
  grind
theorem dot_nonnegative (x : Vec Rat n) : 0≤dot x x := by
  induction n with
  | zero=>simp [dot]
  | succ n ih=>
    simp only [dot]
    have a:=ih (fun i=>x i.castSucc)
    have b : 0≤x (Fin.last n)*x (Fin.last n) := by
      by_cases hh : 0≤x (Fin.last n)
      · exact Rat.mul_nonneg hh hh
      · have h1:=Rat.mul_nonneg (show 0≤-x (Fin.last n) by grind) (show 0≤-x (Fin.last n) by grind);grind
    grind
theorem least_squares_minimum (r d : Vec Rat n) (h : dot r d=0) :
    dot r r≤dot (vadd r d) (vadd r d) := by rw [least_squares_orthogonal r d h];have hn:=dot_nonnegative d;grind
/-- Bounded traversal count for each MGS pass; reorthogonalization doubles it. -/
def passCost (vs : List (Vec K n)) : Nat := match vs with | []=>0 | _::xs=>1+passCost xs
omit [Field K] in
theorem pass_count (vs : List (Vec K n)) : passCost vs=vs.length := by induction vs <;> simp_all [passCost] <;> omega
/-- Exact candidate update with the right-preconditioned basis Z. -/
def candidate (x : Vec K n) (z : List (Vec K n)) (y : List K) := vadd x (combine z y)
def trueResidual (A : Vec K n→Vec K n) (b x : Vec K n) := vsub b (A x)
theorem candidate_residual (A : Vec K n→Vec K n) (b x : Vec K n)
    (z : List (Vec K n)) (y : List K)
    (additive : ∀ u v,A (vadd u v)=vadd (A u) (A v)) :
    trueResidual A b (candidate x z y)=vsub (trueResidual A b x) (A (combine z y)) := by
  unfold candidate trueResidual;rw [additive];funext i;simp [vadd,vsub];grind
theorem map_combine (A : Vec K n→Vec K n) (z : List (Vec K n)) (y : List K)
    (az : A vzero=vzero) (aa : ∀ u v,A (vadd u v)=vadd (A u) (A v))
    (as : ∀ k v,A (scale k v)=scale k (A v)) :
    A (combine z y)=combine (z.map A) y := by
  induction z generalizing y with
  | nil=>cases y <;> simp [combine,az]
  | cons z zs ih=>
    cases y with
    | nil=>simp [combine,az]
    | cons y ys=>simp [combine,aa,as,ih]
theorem diagonal_right (d v : Vec K n) (hd : ∀ i,d i≠0) :
    (fun i=>d i*(v i/d i))=v := by
  funext i;have h:=hd i;grind
theorem jacobi_error_identity (a oldOff trueOff b xstar : K)
    (ha : a≠0) (he : a*xstar+trueOff=b) :
    (b-oldOff)/a-xstar=-(oldOff-trueOff)/a := by grind
end MathKit.CsrIterative
