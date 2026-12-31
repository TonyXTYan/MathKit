import Std

/- Exact finite rational reference. Actual Float64 normalization/grid
   rounding and deterministic LCG independence are not certified here. -/
namespace MathKit.FiniteMcmc
open Lean.Grind

def total (f : Nat→Rat) : Nat→Rat
  | 0=>0
  | n+1=>total f n+f n

theorem total_congr (f g : Nat→Rat) (n : Nat) (h : ∀ i,i<n→f i=g i) :
    total f n=total g n := by
  induction n with
  | zero=>rfl
  | succ n ih=>rw [total,total,ih (by intro i hi;exact h i (by omega)),h n (by omega)]

theorem total_add (f g : Nat→Rat) (n : Nat) :
    total (fun i=>f i+g i) n=total f n+total g n := by
  induction n with
  | zero=>simp [total];grind
  | succ n ih=>simp only [total,ih];grind

theorem total_scale (a : Rat) (f : Nat→Rat) (n : Nat) :
    total (fun i=>a*f i) n=a*total f n := by
  induction n with
  | zero=>simp [total]
  | succ n ih=>simp only [total,ih];grind

theorem total_mono (f g : Nat→Rat) (n : Nat) (h : ∀ i,i<n→f i≤g i) :
    total f n≤total g n := by
  induction n with
  | zero=>simp [total]
  | succ n ih=>
    have a:=ih (by intro i hi;exact h i (by omega))
    have b:=h n (by omega)
    simp only [total]
    grind

def flow (p : Nat→Rat) (q : Nat→Nat→Rat) (i j : Nat) :=
  min (p i*q i j) (p j*q j i)

theorem flow_symm (p : Nat→Rat) (q : Nat→Nat→Rat) (i j : Nat) :
    flow p q i j=flow p q j i := by
  unfold flow
  simp only [Rat.min_def]
  split <;> split <;> grind

theorem flow_nonneg (p : Nat→Rat) (q : Nat→Nat→Rat) (i j : Nat)
    (hp:∀ i,0≤p i) (hq:∀ i j,0≤q i j) : 0≤flow p q i j := by
  unfold flow
  have a:=Rat.mul_nonneg (hp i) (hq i j)
  have b:=Rat.mul_nonneg (hp j) (hq j i)
  by_cases h:p i*q i j≤p j*q j i
  · rw [Rat.min_def,ite_eq_left h]; exact a
  · have h2:p j*q j i≤p i*q i j:=by grind
    rw [Rat.min_def,ite_eq_right h]; exact b

def off (p : Nat→Rat) (q : Nat→Nat→Rat) (i j : Nat) : Rat :=
  if i=j ∨ p i=0 then 0 else flow p q i j/p i

theorem off_nonneg (p : Nat→Rat) (q : Nat→Nat→Rat) (i j : Nat)
    (hp:∀ i,0≤p i) (hq:∀ i j,0≤q i j) : 0≤off p q i j := by
  unfold off
  split
  · decide
  · rename_i h
    have hi:0<p i:=by have h0:=hp i;grind
    exact Rat.mul_nonneg (flow_nonneg p q i j hp hq) (Rat.le_of_lt (Rat.inv_pos.mpr hi))

theorem off_le_proposal (p : Nat→Rat) (q : Nat→Nat→Rat) (i j : Nat)
    (hp:∀ i,0≤p i) (hq:∀ i j,0≤q i j) : off p q i j≤q i j := by
  unfold off
  split
  · exact hq i j
  · rename_i h
    have hi:0<p i:=by have h0:=hp i;grind
    have hf:flow p q i j≤p i*q i j:=by unfold flow;rw [Rat.min_def];split <;> grind
    have H:=Rat.mul_le_mul_of_nonneg_right hf (Rat.le_of_lt (Rat.inv_pos.mpr hi))
    have nz:p i≠0:=by grind
    have eq:=Rat.mul_inv_cancel (p i) nz
    grind

theorem off_flux (p : Nat→Rat) (q : Nat→Nat→Rat) (i j : Nat)
    (hne:i≠j) (hp:∀ i,0≤p i) (hq:∀ i j,0≤q i j) :
    p i*off p q i j=flow p q i j := by
  by_cases hi:p i=0
  · unfold off flow
    simp only [hi,or_true,ite_true]
    have h:=Rat.mul_nonneg (hp j) (hq j i)
    have le:(0:Rat)≤p j*q j i:=h
    have e:(0:Rat)*q i j=0:=by grind
    rw [e,Rat.min_def,ite_eq_left le]
    grind
  · unfold off
    simp only [hne,hi,or_false,ite_false]
    have h:=Rat.mul_inv_cancel (p i) hi
    grind

def onehot (i j : Nat) : Rat := if j=i then 1 else 0

theorem total_zero (n : Nat) : total (fun _=>0) n=0 := by
  induction n with
  | zero=>rfl
  | succ n ih=>simp only [total,ih];grind

theorem onehot_total (i n : Nat) (h:i<n) : total (onehot i) n=1 := by
  induction n with
  | zero=>omega
  | succ n ih=>
    rw [total]
    by_cases he:i=n
    · subst i
      have hz:total (onehot n) n=0:=by
        rw [total_congr _ (fun _=>0) n (by intro j hj;simp [onehot,show j≠n by omega]),total_zero]
      rw [hz]
      simp [onehot]
      grind
    · have hl:i<n:=by omega
      rw [ih hl]
      simp [onehot,Ne.symm he]
      grind

def mh (p : Nat→Rat) (q : Nat→Nat→Rat) (n i j : Nat) : Rat :=
  off p q i j+onehot i j*(1-total (off p q i) n)

theorem mh_row_sum (p : Nat→Rat) (q : Nat→Nat→Rat) (n i : Nat) (h:i<n) :
    total (mh p q n i) n=1 := by
  unfold mh
  rw [total_add]
  have e:=total_congr (fun j=>onehot i j*(1-total (off p q i) n))
    (fun j=>(1-total (off p q i) n)*onehot i j) n (by intro j _;grind)
  rw [e,total_scale,onehot_total i n h]
  grind

theorem mh_nonneg (p : Nat→Rat) (q : Nat→Nat→Rat) (n i j : Nat)
    (hp:∀ i,0≤p i) (hq:∀ i j,0≤q i j) (hr:total (q i) n=1) :
    0≤mh p q n i j := by
  have h:=total_mono (off p q i) (q i) n (by intro k _;exact off_le_proposal p q i k hp hq)
  rw [hr] at h
  have z:0≤1-total (off p q i) n:=by grind
  unfold mh onehot
  split
  · have a:=off_nonneg p q i j hp hq;grind
  · have a:=off_nonneg p q i j hp hq;grind

theorem mh_detailed_balance (p : Nat→Rat) (q : Nat→Nat→Rat) (n i j : Nat)
    (hp:∀ i,0≤p i) (hq:∀ i j,0≤q i j) :
    p i*mh p q n i j=p j*mh p q n j i := by
  by_cases h:i=j
  · simp [h]
  · have hj:j≠i:=Ne.symm h
    unfold mh onehot
    simp only [h,hj,ite_false]
    have a:=off_flux p q i j h hp hq
    have b:=off_flux p q j i hj hp hq
    have c:=flow_symm p q i j
    grind

theorem invariant_from_balance (p : Nat→Rat) (K : Nat→Nat→Rat) (n j : Nat)
    (hdb:∀ i,p i*K i j=p j*K j i) (hrow:total (K j) n=1) :
    total (fun i=>p i*K i j) n=p j := by
  rw [total_congr _ _ n (by intro i _;exact hdb i),total_scale,hrow]
  grind

theorem mh_invariance (p : Nat→Rat) (q : Nat→Nat→Rat) (n j : Nat) (hj:j<n)
    (hp:∀ i,0≤p i) (hq:∀ i j,0≤q i j) :
    total (fun i=>p i*mh p q n i j) n=p j :=
  invariant_from_balance p (mh p q n) n j (by intro i;exact mh_detailed_balance p q n i j hp hq)
    (mh_row_sum p q n j hj)

def acceptance (f r : Rat) : Rat := if f=0 then 0 else min 1 (r/f)

theorem acceptance_flow (f r : Rat) (hf:0<f) (hr:0≤r) :
    f*acceptance f r=min f r := by
  have nz:f≠0:=by grind
  have inv:=Rat.mul_inv_cancel f nz
  have invp:=Rat.inv_pos.mpr hf
  unfold acceptance
  simp only [nz,ite_false,Rat.min_def]
  have e : f*(r/f)=r := by grind
  have hiff : 1≤r/f ↔ f≤r := by
    constructor
    · intro h
      have q:=Rat.mul_le_mul_of_nonneg_left h (show 0≤f by grind)
      grind
    · intro h
      have q:=Rat.mul_le_mul_of_nonneg_right h (show 0≤f⁻¹ by grind)
      grind
  simp only [← hiff]
  split <;> grind

/- Exact finite common-denominator checker; multiplication of integer
   target ticks by transition ticks is equivalent to rational balance
   for positive common row denominator and positive target total. -/
def checkBalance (n : Nat) (w : Fin n→Nat) (K : Fin n→Fin n→Nat) : Bool :=
  decide (∀ i j, w i*K i j=w j*K j i)

theorem balance_checker_sound (n : Nat) (w : Fin n→Nat) (K : Fin n→Fin n→Nat)
    (h:checkBalance n w K=true) : ∀ i j,w i*K i j=w j*K j i := by
  simpa [checkBalance] using h

theorem balance_checker_complete (n : Nat) (w : Fin n→Nat) (K : Fin n→Fin n→Nat)
    (h:∀ i j,w i*K i j=w j*K j i) : checkBalance n w K=true := by
  simpa [checkBalance] using h

theorem tick_balance_rational (wi wj kij kji : Nat) (W D : Rat)
    (h:wi*kij=wj*kji) :
    ((wi:Rat)/W)*((kij:Rat)/D)=((wj:Rat)/W)*((kji:Rat)/D) := by
  have e:(wi:Rat)*(kij:Rat)=(wj:Rat)*(kji:Rat):=by exact_mod_cast h
  grind

/- Random scan Gibbs: exact coordinate conditional and symmetric flux.
   Product-state convention: (x,y), update x with probability 1/2 or y
   with probability 1/2. Zero-support rows represented by identity. -/
def conditional (w : Nat→Rat) (n i : Nat) : Rat := w i/total w n

theorem conditional_sum (w : Nat→Rat) (n : Nat) (h:total w n≠0) :
    total (conditional w n) n=1 := by
  unfold conditional
  have e:=total_congr (fun i=>w i/total w n) (fun i=>(total w n)⁻¹*w i) n (by intro i _;grind)
  rw [e,total_scale]
  exact Rat.inv_mul_cancel _ h

def gx (w : Nat→Nat→Rat) (m : Nat) (a b : Nat×Nat) : Rat :=
  if a.2=b.2 then conditional (fun i=>w i a.2) m b.1 else 0
def gy (w : Nat→Nat→Rat) (n : Nat) (a b : Nat×Nat) : Rat :=
  if a.1=b.1 then conditional (w a.1) n b.2 else 0

theorem gx_balance (w : Nat→Nat→Rat) (m : Nat) (a b : Nat×Nat) :
    w a.1 a.2*gx w m a b=w b.1 b.2*gx w m b a := by
  unfold gx conditional
  by_cases h:a.2=b.2
  · simp only [h,ite_true];grind
  · have h2:b.2≠a.2:=Ne.symm h
    simp only [h,h2,ite_false];grind

theorem gy_balance (w : Nat→Nat→Rat) (n : Nat) (a b : Nat×Nat) :
    w a.1 a.2*gy w n a b=w b.1 b.2*gy w n b a := by
  unfold gy conditional
  by_cases h:a.1=b.1
  · simp only [h,ite_true];grind
  · have h2:b.1≠a.1:=Ne.symm h
    simp only [h,h2,ite_false];grind

def gibbs (w : Nat→Nat→Rat) (m n : Nat) (a b : Nat×Nat) : Rat :=
  if w a.1 a.2=0 then (if a=b then 1 else 0) else (gx w m a b+gy w n a b)/2

theorem gibbs_balance (w : Nat→Nat→Rat) (m n : Nat) (a b : Nat×Nat) :
    w a.1 a.2*gibbs w m n a b=w b.1 b.2*gibbs w m n b a := by
  have hx:=gx_balance w m a b
  have hy:=gy_balance w n a b
  unfold gibbs
  by_cases ha:w a.1 a.2=0 <;> by_cases hb:w b.1 b.2=0
  · simp only [ha,hb,ite_true];grind
  · simp only [ha,hb,ite_true,ite_false] at *;grind
  · simp only [ha,hb,ite_true,ite_false] at *;grind
  · simp only [ha,hb,ite_false];grind

theorem mixture_row_sum (X Y : Nat→Rat) (n : Nat)
    (hx:total X n=1) (hy:total Y n=1) :
    total (fun i=>(X i+Y i)/2) n=1 := by
  have e:=total_congr (fun i=>(X i+Y i)/2) (fun i=>(1/2:Rat)*(X i+Y i)) n (by intro i _;grind)
  rw [e,total_scale,total_add,hx,hy]
  grind

/- Exact rejection mass under positive proposal support and a valid
   envelope. A finite budget never guarantees successful completion. -/
def acceptProb (p q M : Rat) := p/(M*q)

theorem rejection_mass (p q M : Rat) (hq:q≠0) (hm:M≠0) :
    q*acceptProb p q M=p/M := by
  unfold acceptProb
  have a:=Rat.mul_inv_cancel q hq
  have b:=Rat.mul_inv_cancel M hm
  grind

theorem rejection_total (p q : Nat→Rat) (n : Nat) (M : Rat)
    (hM:M≠0) (hq:∀ i,i<n→q i≠0) (hp:total p n=1) :
    total (fun i=>q i*acceptProb (p i) (q i) M) n=1/M := by
  rw [total_congr _ (fun i=>p i/M) n (by intro i hi;exact rejection_mass (p i) (q i) M (hq i hi) hM)]
  have e:=total_congr (fun i=>p i/M) (fun i=>M⁻¹*p i) n (by intro i _;grind)
  rw [e,total_scale,hp]
  grind

theorem rejection_conditional (p q M : Rat) (hq:q≠0) (hm:M≠0) :
    (q*acceptProb p q M)/(1/M)=p := by
  rw [rejection_mass p q M hq hm]
  have h:=Rat.mul_inv_cancel M hm
  grind

def takeAccepted (n : Nat) (attempts : List (Nat×Bool)) : List Nat :=
  ((attempts.filter (fun v=>v.2)).map (fun v=>v.1)).take n

def atomicResult (n : Nat) (attempts : List (Nat×Bool)) : List Nat :=
  let accepted:=takeAccepted n attempts
  if accepted.length=n then accepted else []

theorem accepted_count_bound (n : Nat) (attempts : List (Nat×Bool)) :
    (takeAccepted n attempts).length≤n := by
  unfold takeAccepted
  rw [List.length_take]
  exact Nat.min_le_left _ _

theorem accepted_budget_bound (n : Nat) (attempts : List (Nat×Bool)) :
    (takeAccepted n attempts).length≤attempts.length := by
  unfold takeAccepted
  rw [List.length_take,List.length_map]
  exact Nat.le_trans (Nat.min_le_right _ _) (List.length_filter_le _ _)

theorem atomic_failure (n : Nat) (attempts : List (Nat×Bool)) (h:(takeAccepted n attempts).length<n) :
    atomicResult n attempts=[] := by
  unfold atomicResult
  have z:(takeAccepted n attempts).length≠n:=by omega
  simp [z]

theorem atomic_count (n : Nat) (attempts : List (Nat×Bool)) :
    (atomicResult n attempts).length=0 ∨ (atomicResult n attempts).length=n := by
  dsimp only [atomicResult]
  split
  · right;assumption
  · left;rfl

theorem ess_upper (n tau : Rat) (hn:0≤n) (ht:1≤tau) : n/tau≤n := by
  have th:0<tau:=by grind
  have hi:=Rat.le_of_lt (Rat.inv_pos.mpr th)
  have h:=Rat.mul_le_mul_of_nonneg_right ht hi
  have nz:tau≠0:=by grind
  have h2:=Rat.mul_inv_cancel tau nz
  have v:tau⁻¹≤1:=by grind
  have z:=Rat.mul_le_mul_of_nonneg_left v hn
  grind

end MathKit.FiniteMcmc
