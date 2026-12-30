import Std
namespace MathKit.GaussianWick
open Lean.Grind
abbrev Cov := Nat → Nat → Int

/- Reference recurrence on ordered remaining labels. Distinct positions
   are paired even when their labels repeat. Fuel is a bound on levels;
   the runtime memoizes identical remaining-label lists. -/
def wick (cov : Cov) : Nat → List Nat → Int
  | 0,l => if l.isEmpty then 1 else 0
  | _+1,[] => 1
  | fuel+1,x::xs =>
    if xs.length%2=0 then 0 else
      ((List.range xs.length).map (fun j => cov x (xs.getD j 0)*wick cov fuel (xs.eraseIdx j))).sum
def weights (cov : Cov) : Nat → List Nat → List Int
  | 0,l => if l.isEmpty then [1] else []
  | _+1,[] => [1]
  | fuel+1,x::xs =>
    if xs.length%2=0 then [] else
      (List.range xs.length).flatMap (fun j => (weights cov fuel (xs.eraseIdx j)).map (fun z=>cov x (xs.getD j 0)*z))
theorem remove_pair_length (x : Nat) (xs : List Nat) (j : Nat) (h : j<xs.length) :
    (xs.eraseIdx j).length+2=(x::xs).length := by
  rw [List.length_eraseIdx_of_lt h];simp;omega
theorem sum_scaled (a : Int) (l : List Int) : (l.map (fun x=>a*x)).sum=a*l.sum := by
  induction l with
  | nil => simp
  | cons x xs ih => simp [ih,List.sum_cons];grind
theorem sum_flattened (l : List Nat) (f : Nat→List Int) :
    (l.flatMap f).sum=(l.map (fun j=>(f j).sum)).sum := by
  induction l with
  | nil => rfl
  | cons x y ih => simp [List.flatMap_cons,List.sum_append,ih]
theorem wick_is_pairing_sum (cov : Cov) (fuel : Nat) (l : List Nat) :
    wick cov fuel l=(weights cov fuel l).sum := by
  induction fuel generalizing l with
  | zero => cases l <;> rfl
  | succ fuel ih =>
    cases l with
    | nil => rfl
    | cons x xs =>
      simp only [wick,weights]
      split
      · rfl
      · rw [sum_flattened]
        congr 1
        apply List.map_congr_left
        intro j _
        rw [sum_scaled,ih]
theorem sum_constant (l : List Nat) (a : Int) :
    (l.map (fun _=>a)).sum=Int.ofNat l.length*a := by
  induction l with
  | nil => simp
  | cons x xs ih => simp [List.sum_cons,ih];grind
def count (fuel : Nat) (n : Nat) : Int :=
  match fuel with
  | 0 => if n=0 then 1 else 0
  | f+1 => if n=0 then 1 else if n%2=1 then 0 else Int.ofNat (n-1)*count f (n-2)
theorem wick_one_count (fuel : Nat) (l : List Nat) :
    wick (fun _ _=>1) fuel l=count fuel l.length := by
  induction fuel generalizing l with
  | zero => cases l <;> simp [wick,count]
  | succ f ih =>
    cases l with
    | nil => simp [wick,count]
    | cons x xs =>
      simp only [wick,count,List.length_cons]
      have hp : (xs.length%2=0) ↔ (xs.length+1)%2=1 := by omega
      by_cases h : xs.length%2=0
      · have hr := hp.mp h
        simp [h,hr]
      · have hr : (xs.length+1)%2≠1 := fun h' => h (hp.mpr h')
        have he : ((List.range xs.length).map (fun j => 1*wick (fun _ _=>1) f (xs.eraseIdx j))) =
            (List.range xs.length).map (fun _=>count f (xs.length-1)) := by
          apply List.map_congr_left
          intro j hj
          rw [ih,List.length_eraseIdx_of_lt (List.mem_range.mp hj),Int.one_mul]
        rw [ite_eq_right h,he,sum_constant,List.length_range,ite_eq_right (by omega),ite_eq_right hr]
        have h1 : xs.length+1-1=xs.length := by omega
        have h2 : xs.length+1-2=xs.length-1 := by omega
        rw [h1,h2]
theorem count_even_step (f n : Nat) (h : n%2=0) :
    count (f+1) (n+2)=Int.ofNat (n+1)*count f n := by
  have hn : (n+2)%2≠1 := by omega
  simp [count,h]
theorem count_odd (f n : Nat) (h : n%2=1) : count f n=0 := by
  cases f <;> simp [count,h,show n≠0 by omega]
def doubleFact : Nat → Int
  | 0 => 1
  | n+1 => (2*(Int.ofNat n)+1)*doubleFact n
theorem count_double_factorial (f n : Nat) (h : n≤f) : count f (2*n)=doubleFact n := by
  induction n generalizing f with
  | zero => cases f <;> simp [count,doubleFact]
  | succ n ih =>
    cases f with
    | zero => omega
    | succ f =>
      have he : 2*(n+1)=2*n+2 := by omega
      rw [he,count_even_step f (2*n) (by omega),ih f (by omega),doubleFact]
      simp
theorem weights_length_independent (cov d : Cov) (fuel : Nat) (l : List Nat) :
    (weights cov fuel l).length=(weights d fuel l).length := by
  induction fuel generalizing l with
  | zero => cases l <;> rfl
  | succ f ih =>
    cases l with
    | nil => rfl
    | cons x xs =>
      simp only [weights]
      split
      · rfl
      · rw [List.length_flatMap,List.length_flatMap]
        congr 1
        apply List.map_congr_left
        intro j _
        simp [List.length_map,ih]
theorem weights_ones (fuel : Nat) (l : List Nat) :
    ∀ z∈weights (fun _ _=>1) fuel l,z=1 := by
  induction fuel generalizing l with
  | zero => cases l <;> simp [weights]
  | succ f ih =>
    cases l with
    | nil => simp [weights]
    | cons x xs =>
      simp only [weights]
      split
      · simp
      · intro z hz
        obtain ⟨j,_,hj⟩:=List.mem_flatMap.mp hz
        obtain ⟨v,hv,he⟩:=List.mem_map.mp hj
        have h:=ih (xs.eraseIdx j) v hv
        simpa [h] using he.symm
theorem ones_sum_length (l : List Int) (h : ∀ z∈l,z=1) : l.sum=Int.ofNat l.length := by
  induction l with
  | nil => simp
  | cons x xs ih =>
    have hx:=h x (by simp)
    have hxs : ∀ z∈xs,z=1 := fun z hz => h z (List.mem_cons.mpr (Or.inr hz))
    simp [List.sum_cons,hx,ih hxs];omega
theorem exact_enumeration_count (cov : Cov) (fuel : Nat) (l : List Nat) :
    Int.ofNat (weights cov fuel l).length=count fuel l.length := by
  rw [weights_length_independent cov (fun _ _=>1)]
  rw [←ones_sum_length _ (weights_ones fuel l),←wick_is_pairing_sum,wick_one_count]
theorem ten_position_pairings : count 10 10=945 := by decide

/- Positive tridiagonal continuants. θ(k+2)=a θ(k+1)−θ(k).
   For a≥2 the sequence is strictly positive and increasing. -/
def thetaPair (a : Int) : Nat→Int×Int
  | 0 => (1,a)
  | n+1 => let (u,v):=thetaPair a n; (v,a*v-u)
def theta (a : Int) (n : Nat) := (thetaPair a n).1
theorem theta_initial (a : Int) : theta a 0=1 ∧ theta a 1=a := by exact ⟨rfl,rfl⟩
theorem theta_next (a : Int) (n : Nat) : theta a (n+2)=a*theta a (n+1)-theta a n := by
  rfl
theorem theta_pair_positive (a : Int) (n : Nat) (ha : 2≤a) :
    0<(thetaPair a n).1 ∧ (thetaPair a n).1<(thetaPair a n).2 := by
  induction n with
  | zero => simp [thetaPair];omega
  | succ n ih =>
    obtain ⟨h1,h2⟩:=ih
    have h3 : 0<(thetaPair a n).2 := by omega
    have hm:=Int.mul_nonneg (show 0≤a-2 by omega) (show 0≤(thetaPair a n).2 by omega)
    simp only [thetaPair]
    constructor
    · exact h3
    · have he : (a-2)*(thetaPair a n).2=a*(thetaPair a n).2-2*(thetaPair a n).2 := by grind
      omega
theorem theta_positive (a : Int) (n : Nat) (ha : 2≤a) : 0<theta a n := (theta_pair_positive a n ha).1
theorem theta_increasing (a : Int) (n : Nat) (ha : 2≤a) : theta a n<theta a (n+1) := by
  exact (theta_pair_positive a n ha).2
def invNum (a : Int) (n i j : Nat) : Int := theta a (min i j)*theta a (n-1-max i j)
def rowProduct (a : Int) (n i j : Nat) : Int :=
    a*invNum a n i j-(if i>0 then invNum a n (i-1) j else 0)-(if i+1<n then invNum a n (i+1) j else 0)
def inverseCheck (m n i j : Nat) : Bool :=
  decide (rowProduct (2+Int.ofNat m) n i j=if i=j then theta (2+Int.ofNat m) n else 0)
theorem inv_symmetric (a : Int) (n i j : Nat) : invNum a n i j=invNum a n j i := by
  simp [invNum,Nat.min_comm,Nat.max_comm]
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem bounded_inverse_certificate :
    (List.range 5).all (fun m => (List.range 8).all (fun k =>
      (List.range (k+1)).all (fun i => (List.range (k+1)).all (inverseCheck m (k+1) i))))=true := by decide

/- Exact Dirichlet action, including both endpoint differences. -/
def walk (p : Int) : List Int→Int
  | [] => p*p
  | x::xs => (x-p)*(x-p)+walk x xs
def squares (l : List Int) : Int := (l.map (fun x=>x*x)).sum
def cross (p : Int) : List Int→Int
  | [] => 0
  | x::xs => p*x+cross x xs
theorem walk_quadratic (p : Int) (l : List Int) :
    walk p l=p*p+2*squares l-2*cross p l := by
  induction l generalizing p with
  | nil => simp [walk,squares,cross]
  | cons x xs ih =>
    simp [walk,cross,squares,List.sum_cons,ih]
    grind
def action (m : Int) (l : List Int) := walk 0 l+m*squares l
theorem action_precision (m : Int) (l : List Int) :
    action m l=(2+m)*squares l-2*cross 0 l := by
  rw [action,walk_quadratic];grind
theorem square_nonnegative (x : Int) : 0≤x*x := by
  by_cases h : 0≤x
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
theorem walk_nonnegative (p : Int) (l : List Int) : 0≤walk p l := by
  induction l generalizing p with
  | nil => exact square_nonnegative _
  | cons x xs ih => simp [walk];have h:=square_nonnegative (x-p);have h2:=ih x;omega
theorem squares_nonnegative (l : List Int) : 0≤squares l := by
  induction l with
  | nil => decide
  | cons x xs ih => simp [squares,List.sum_cons] at *;have h:=square_nonnegative x;omega
theorem action_nonnegative (m : Int) (l : List Int) (hm : 0≤m) : 0≤action m l := by
  have h:=walk_nonnegative 0 l;have h2:=Int.mul_nonneg hm (squares_nonnegative l)
  unfold action;omega
theorem walk_zero_only (p : Int) (l : List Int) (h : walk p l=0) : p=0 ∧ ∀ x∈l,x=0 := by
  induction l generalizing p with
  | nil =>
    simp [walk] at h
    exact ⟨(Int.mul_eq_zero.mp h).elim id id,by simp⟩
  | cons x xs ih =>
    have h1:=square_nonnegative (x-p);have h2:=walk_nonnegative x xs
    simp only [walk] at h
    have h3 : walk x xs=0 := by omega
    have h4 : (x-p)*(x-p)=0 := by omega
    obtain ⟨hx,hxs⟩:=ih x h3
    have he : x-p=0 := (Int.mul_eq_zero.mp h4).elim id id
    have hp : p=0 := by omega
    refine ⟨hp,?_⟩
    intro y hy
    rcases List.mem_cons.mp hy with h | h
    · omega
    · exact hxs y h
theorem action_positive_nonzero (m : Int) (l : List Int) (hm : 0≤m)
    (hn : ∃ x∈l,x≠0) : 0<action m l := by
  have h:=action_nonnegative m l hm
  by_cases hz : action m l=0
  · have hw:=walk_nonnegative 0 l
    have hs:=Int.mul_nonneg hm (squares_nonnegative l)
    unfold action at hz
    have hp : walk 0 l=0 := by omega
    obtain ⟨x,hx,hxne⟩:=hn
    exact False.elim (hxne ((walk_zero_only 0 l hp).2 x hx))
  · omega
end MathKit.GaussianWick
