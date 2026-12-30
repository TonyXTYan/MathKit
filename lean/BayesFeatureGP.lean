import Std
namespace MathKit.BayesFeatureGP
open Lean.Grind

def sumR {α : Type} (f : α→Rat) : List α→Rat
  | []=>0
  | x::xs=>f x+sumR f xs
theorem sum_add {α : Type} (f g : α→Rat) (xs : List α) :
    sumR (fun x=>f x+g x) xs=sumR f xs+sumR g xs := by induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_scale {α : Type} (c : Rat) (f : α→Rat) (xs : List α) :
    sumR (fun x=>c*f x) xs=c*sumR f xs := by induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_congr {α : Type} (f g : α→Rat) (xs : List α) (h : ∀ x∈xs,f x=g x) :
    sumR f xs=sumR g xs := by induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [sumR,h x (by simp),ih (fun y hy=>h y (by simp [hy]))]
theorem sum_nonneg {α : Type} (f : α→Rat) (xs : List α) (h : ∀ x∈xs,0≤f x) :
    0≤sumR f xs := by induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>
    have h1:=h x (by simp);have h2:=ih (fun y hy=>h y (by simp [hy]))
    simp [sumR] <;> grind

def joint (p l : α→Rat) (x : α) := p x*l x
def evidence (p l : α→Rat) (xs : List α) := sumR (joint p l) xs
def posterior (p l : α→Rat) (xs : List α) (x : α) := joint p l x/evidence p l xs
theorem posterior_normalized (p l : α→Rat) (xs : List α) (h:evidence p l xs≠0) :
    sumR (posterior p l xs) xs=1 := by
  have he : (posterior p l xs)=(fun x=>(evidence p l xs)⁻¹*joint p l x) := by funext x;simp [posterior,Rat.div_def] <;> grind
  rw [he,sum_scale];unfold evidence at * <;> grind
theorem posterior_nonneg (p l : α→Rat) (xs : List α) (x : α) (hp:0≤p x) (hl:0≤l x)
    (he:0<evidence p l xs) : 0≤posterior p l xs x := by
  have hj:=Rat.mul_nonneg hp hl
  have hi:=Rat.le_of_lt (Rat.inv_pos.mpr he)
  simp [posterior,joint,Rat.div_def];exact Rat.mul_nonneg hj hi
theorem posterior_balance (p l : α→Rat) (xs : List α) (x : α) (h : evidence p l xs≠0) :
    posterior p l xs x*evidence p l xs=joint p l x := by simp [posterior];exact Field.div_mul_cancel h
theorem evidence_nonneg (p l : α→Rat) (xs : List α) (hp:∀ x∈xs,0≤p x) (hl:∀ x∈xs,0≤l x) :
    0≤evidence p l xs := sum_nonneg _ _ (fun x hx=>Rat.mul_nonneg (hp x hx) (hl x hx))
theorem evidence_zero_iff (p l : α→Rat) (xs : List α) (hp:∀ x∈xs,0≤p x) (hl:∀ x∈xs,0≤l x) :
    evidence p l xs=0 ↔ ∀ x∈xs,joint p l x=0 := by
  unfold evidence
  induction xs with
  | nil=>simp [sumR]
  | cons x xs ih=>
    have h1:=Rat.mul_nonneg (hp x (by simp)) (hl x (by simp))
    have h2:=evidence_nonneg p l xs (fun y hy=>hp y (by simp [hy])) (fun y hy=>hl y (by simp [hy]))
    have hi:=ih (fun y hy=>hp y (by simp [hy])) (fun y hy=>hl y (by simp [hy]))
    simp [sumR,List.mem_cons];unfold joint at *
    unfold evidence joint at h2
    grind

-- Beta conjugacy exponent shift, and finite Polya predictive count recurrence.
theorem beta_kernel_conjugacy (theta : Rat) (a b k l : Nat) :
    theta^a*(1-theta)^b*(theta^k*(1-theta)^l)=theta^(a+k)*(1-theta)^(b+l) := by
  rw [Semiring.pow_add,Semiring.pow_add] <;> grind

-- Rising-factorial integrated mass for an ordered success/failure record.
def rising (a : Rat) : Nat→Rat
  | 0=>1
  | n+1=>a*rising (a+1) n
theorem rising_positive (a : Rat) (n : Nat) (h : 0<a) : 0<rising a n := by
  induction n generalizing a with
  | zero=>simp [rising] <;> grind
  | succ n ih=>exact Rat.mul_pos h (ih (a+1) (by grind))
def orderedMass (a b : Rat) (k l : Nat) :=
  rising a k*rising b l/rising (a+b) (k+l)
theorem ordered_success (a b : Rat) (k l : Nat) (ha:0<a) (hb:0<b) :
    orderedMass a b (k+1) l=a/(a+b)*orderedMass (a+1) b k l := by
  have he : k+1+l=k+l+1:=by omega
  have h1 : a+b≠0:=by grind
  have h2 : rising (a+b+1) (k+l)≠0:=by have h:=rising_positive (a+b+1) (k+l) (by grind);grind
  have h3 : a+1+b=a+b+1:=by grind
  unfold orderedMass
  rw [he,rising,rising,h3]
  grind
theorem ordered_failure (a b : Rat) (k l : Nat) (ha:0<a) (hb:0<b) :
    orderedMass a b k (l+1)=b/(a+b)*orderedMass a (b+1) k l := by
  have he : k+(l+1)=k+l+1:=by omega
  have h1 : a+b≠0:=by grind
  have h2 : rising (a+b+1) (k+l)≠0:=by have h:=rising_positive (a+b+1) (k+l) (by grind);grind
  have h3 : a+(b+1)=a+b+1:=by grind
  unfold orderedMass
  rw [he,rising,rising,h3]
  grind

-- Pascal multiplicity, written with success and failure counts rather than n,k.
def ways : Nat→Nat→Rat
  | 0,_=>1
  | _,0=>1
  | k+1,l+1=>ways k (l+1)+ways (k+1) l
termination_by k l => k+l

def countMass (a b : Rat) (k l : Nat) := ways k l*orderedMass a b k l

theorem count_mass_interior (a b : Rat) (k l : Nat) (ha:0<a) (hb:0<b) :
    countMass a b (k+1) (l+1)=a/(a+b)*countMass (a+1) b k (l+1)+b/(a+b)*countMass a (b+1) (k+1) l := by
  have hs:=ordered_success a b k (l+1) ha hb
  have hf:=ordered_failure a b (k+1) l ha hb
  unfold countMass
  rw [ways]
  grind
theorem count_mass_zero_success (a b : Rat) (l : Nat) (ha:0<a) (hb:0<b) :
    countMass a b 0 (l+1)=b/(a+b)*countMass a (b+1) 0 l := by
  have hf:=ordered_failure a b 0 l ha hb
  simp [countMass,ways,hf] <;> grind
theorem count_mass_zero_failure (a b : Rat) (k : Nat) (ha:0<a) (hb:0<b) :
    countMass a b (k+1) 0=a/(a+b)*countMass (a+1) b k 0 := by
  have hs:=ordered_success a b k 0 ha hb
  cases k <;> simp [countMass,ways,hs] <;> grind

def addCoeffs : List Rat→List Rat→List Rat
  | [],ys=>ys
  | xs,[]=>xs
  | x::xs,y::ys=>(x+y)::addCoeffs xs ys
theorem add_coeff_sum (xs ys : List Rat) : sumR id (addCoeffs xs ys)=sumR id xs+sumR id ys := by
  induction xs generalizing ys with
  | nil=>simp [addCoeffs,sumR] <;> grind
  | cons x xs ih=>cases ys with
    | nil=>simp [addCoeffs,sumR] <;> grind
    | cons y ys=>simp [addCoeffs,sumR,ih] <;> grind
theorem scale_coeff_sum (c : Rat) (xs : List Rat) :
    sumR id (xs.map (fun x=>c*x))=c*sumR id xs := by
  induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>simp [sumR,ih] <;> grind

def predictive : Nat→Rat→Rat→List Rat
  | 0,_,_=>[1]
  | n+1,a,b=>addCoeffs ((predictive n a (b+1)).map (fun x=>b/(a+b)*x))
       (0::(predictive n (a+1) b).map (fun x=>a/(a+b)*x))

theorem predictive_sum (n : Nat) (a b : Rat) (ha : 0<a) (hb : 0<b) :
    sumR id (predictive n a b)=1 := by
  induction n generalizing a b with
  | zero=>simp [predictive,sumR] <;> grind
  | succ n ih=>
    simp [predictive,add_coeff_sum,scale_coeff_sum,sumR,ih a (b+1) ha (by grind),ih (a+1) b (by grind) hb]
    grind

theorem add_coeff_len (xs ys : List Rat) :
    (addCoeffs xs ys).length=max xs.length ys.length := by
  induction xs generalizing ys with
  | nil=>simp [addCoeffs]
  | cons x xs ih=>cases ys with
    | nil=>simp [addCoeffs]
    | cons y ys=>simp [addCoeffs,ih] <;> omega
theorem predictive_length (n : Nat) (a b : Rat) : (predictive n a b).length=n+1 := by
  induction n generalizing a b with
  | zero=>rfl
  | succ n ih=>simp [predictive,add_coeff_len,ih] <;> omega

def coeff : List Rat→Nat→Rat
  | [],_=>0
  | x::_,0=>x
  | _::xs,k+1=>coeff xs k
theorem coeff_add (xs ys : List Rat) (k : Nat) :
    coeff (addCoeffs xs ys) k=coeff xs k+coeff ys k := by
  induction xs generalizing ys k with
  | nil=>simp [addCoeffs,coeff] <;> grind
  | cons x xs ih=>cases ys with
    | nil=>simp [addCoeffs,coeff] <;> grind
    | cons y ys=>cases k <;> simp [addCoeffs,coeff,ih]
theorem coeff_scale (xs : List Rat) (k : Nat) (c : Rat) :
    coeff (xs.map (fun x=>c*x)) k=c*coeff xs k := by
  induction xs generalizing k with
  | nil=>simp [coeff] <;> grind
  | cons x xs ih=>cases k <;> simp [coeff,ih]
theorem coeff_outside (xs : List Rat) (k : Nat) (h : xs.length≤k) : coeff xs k=0 := by
  induction xs generalizing k with
  | nil=>rfl
  | cons x xs ih=>cases k with
    | zero=>simp at h
    | succ k=>exact ih k (by simp at h;omega)

theorem predictive_count_mass (n k : Nat) (a b : Rat) (ha:0<a) (hb:0<b) (hk:k≤n) :
    coeff (predictive n a b) k=countMass a b k (n-k) := by
  induction n generalizing k a b with
  | zero=>
    have he:k=0:=by omega
    subst k
    simp [predictive,coeff,countMass,ways,orderedMass,rising] <;> grind
  | succ n ih=>
    cases k with
    | zero=>
      simp only [predictive,coeff_add,coeff_scale,coeff,Nat.sub_zero]
      rw [ih 0 a (b+1) ha (by grind) (by omega),count_mass_zero_success a b n ha hb]
      simp <;> grind
    | succ k=>
      simp only [predictive,coeff_add,coeff_scale,coeff,Nat.succ_sub_succ_eq_sub]
      have hkn : k≤n:=by omega
      rw [ih k (a+1) b (by grind) hb hkn]
      by_cases he:k=n
      · subst k
        have hz := coeff_outside (predictive n a (b+1)) (n+1) (by rw [predictive_length];omega)
        rw [hz]
        simp [count_mass_zero_failure a b n ha hb] <;> grind
      · have hk1:k+1≤n:=by omega
        rw [ih (k+1) a (b+1) ha (by grind) hk1]
        have he1:n-k=(n-(k+1))+1:=by omega
        rw [he1,count_mass_interior a b k (n-(k+1)) ha hb]
        grind

-- Finite exact rational matrices. sumFin follows the first row/column recursion.
def sumFin : {n : Nat}→(Fin n→Rat)→Rat
  | 0,_=>0
  | _n+1,f=>f 0+sumFin (fun i=>f i.succ)
theorem fin_sum_add (f g : Fin n→Rat) : sumFin (fun i=>f i+g i)=sumFin f+sumFin g := by
  induction n with
  | zero=>simp [sumFin] <;> grind
  | succ n ih=>simp [sumFin,ih] <;> grind
theorem fin_sum_sub (f g : Fin n→Rat) : sumFin (fun i=>f i-g i)=sumFin f-sumFin g := by
  induction n with
  | zero=>simp [sumFin] <;> grind
  | succ n ih=>simp [sumFin,ih] <;> grind
theorem fin_sum_scale (c : Rat) (f : Fin n→Rat) : sumFin (fun i=>c*f i)=c*sumFin f := by
  induction n with
  | zero=>simp [sumFin] <;> grind
  | succ n ih=>simp [sumFin,ih] <;> grind
theorem fin_sum_congr (f g : Fin n→Rat) (h : ∀ i,f i=g i) : sumFin f=sumFin g := by
  have he : f=g:=funext h;rw [he]
theorem fin_sum_nonneg (f : Fin n→Rat) (h : ∀ i,0≤f i) : 0≤sumFin f := by
  induction n with
  | zero=>simp [sumFin] <;> grind
  | succ n ih=>have h0:=h 0;have hs:=ih (fun i=>f i.succ) (fun i=>h i.succ);simp [sumFin] <;> grind
theorem fin_sum_positive (f : Fin n→Rat) (h : ∀ i,0≤f i) (hp : ∃ i,0<f i) : 0<sumFin f := by
  induction n with
  | zero=>obtain ⟨i,_⟩:=hp;exact Fin.elim0 i
  | succ n ih=>
    obtain ⟨i,hi⟩:=hp
    have h0:=h 0
    have hs:=fin_sum_nonneg (fun i=>f i.succ) (fun i=>h i.succ)
    have hpos : 0<f 0 ∨ ∃ j : Fin n,0<f j.succ := by
      refine Fin.cases ?_ (fun j=>?_) i hi
      · intro h;exact Or.inl h
      · intro h;exact Or.inr ⟨j,h⟩
    cases hpos with
    | inl h0p=>simp [sumFin];grind
    | inr hsp=>have ht:=ih (fun i=>f i.succ) (fun i=>h i.succ) hsp;simp [sumFin];grind
theorem fin_sum_zero (n : Nat) : sumFin (fun _ : Fin n=>0)=0 := by
  induction n with
  | zero=>rfl
  | succ n ih=>simp [sumFin,ih] <;> grind
theorem fin_sum_swap (f : Fin n→Fin m→Rat) :
    sumFin (fun i=>sumFin (f i))=sumFin (fun j=>sumFin (fun i=>f i j)) := by
  induction n with
  | zero=>simp [sumFin,fin_sum_zero]
  | succ n ih=>simp [sumFin,ih,fin_sum_add]
theorem square_nonneg (x : Rat) : 0≤x*x := by
  by_cases h:0≤x
  · exact Rat.mul_nonneg h h
  · have hn : 0≤ -x:=by grind
    have hm:=Rat.mul_nonneg hn hn <;> grind

theorem square_positive (x : Rat) (h:x≠0) : 0<x*x := by
  by_cases hp:0<x
  · exact Rat.mul_pos hp hp
  · have hn : 0< -x:=by grind
    have hh:=Rat.mul_pos hn hn;grind

abbrev Mat (n m : Nat) := Fin n→Fin m→Rat
abbrev Vec (n : Nat) := Fin n→Rat
def dot (x y : Vec n) := sumFin (fun i=>x i*y i)
def mv (A : Mat n m) (x : Vec m) : Vec n := fun i=>dot (A i) x
def trans (A : Mat n m) : Mat m n := fun i j=>A j i
def gram (F : Mat n p) : Mat n n := fun i j=>dot (F i) (F j)
def quad (A : Mat n n) (x : Vec n) := dot x (mv A x)
def normSq (x : Vec n) := dot x x
theorem dot_comm (x y : Vec n) : dot x y=dot y x := by
  apply fin_sum_congr;intro i <;> grind
theorem dot_add (x y z : Vec n) : dot x (fun i=>y i+z i)=dot x y+dot x z := by
  unfold dot;rw [←fin_sum_add];apply fin_sum_congr;intro i <;> grind
theorem dot_sub (x y z : Vec n) : dot x (fun i=>y i-z i)=dot x y-dot x z := by
  unfold dot;rw [←fin_sum_sub];apply fin_sum_congr;intro i <;> grind
theorem dot_scale (x y : Vec n) (c : Rat) : dot x (fun i=>c*y i)=c*dot x y := by
  unfold dot;rw [←fin_sum_scale];apply fin_sum_congr;intro i <;> grind
theorem norm_nonneg (x : Vec n) : 0≤normSq x := fin_sum_nonneg _ (fun i=>square_nonneg (x i))
theorem norm_positive (x : Vec n) (h : ∃ i,x i≠0) : 0<normSq x := by
  obtain ⟨i,hi⟩:=h
  exact fin_sum_positive _ (fun j=>square_nonneg (x j)) ⟨i,square_positive (x i) hi⟩
theorem norm_sub (x y : Vec n) : normSq (fun i=>x i-y i)=normSq x-2*dot x y+normSq y := by
  have h : (fun i=>(x i-y i)*(x i-y i))=(fun i=>x i*x i-2*(x i*y i)+y i*y i) := by funext i;grind
  simp only [normSq,dot]
  rw [h,fin_sum_add,fin_sum_sub,fin_sum_scale]
theorem gram_symmetric (F : Mat n p) (i j : Fin n) : gram F i j=gram F j i := dot_comm _ _
theorem transpose_dot (F : Mat n p) (x : Vec n) (y : Vec p) :
    dot x (mv F y)=dot (mv (trans F) x) y := by
  simp only [dot,mv,trans]
  have h : (fun i=>x i*sumFin (fun j=>F i j*y j))=(fun i=>sumFin (fun j=>x i*(F i j*y j))) := by
    funext i;rw [fin_sum_scale]
  rw [h,fin_sum_swap]
  apply fin_sum_congr;intro j
  calc
    _=sumFin (fun i=>y j*(F i j*x i)):=fin_sum_congr _ _ (fun i=>by grind)
    _=y j*sumFin (fun i=>F i j*x i):=fin_sum_scale _ _
    _=_:=by grind
theorem gram_mv (F : Mat n p) (x : Vec n) (i : Fin n) :
    mv (gram F) x i=mv F (mv (trans F) x) i := by
  simp only [mv,gram,dot,trans]
  have h : (fun j=>sumFin (fun k=>F i k*F j k)*x j)=
      (fun j=>sumFin (fun k=>x j*(F i k*F j k))) := by
    funext j;rw [fin_sum_scale] <;> grind
  rw [h,fin_sum_swap]
  apply fin_sum_congr;intro k
  rw [←fin_sum_scale]
  apply fin_sum_congr;intro j <;> grind
theorem gram_psd (F : Mat n p) (x : Vec n) : quad (gram F) x=normSq (mv (trans F) x) := by
  unfold quad normSq
  have he : mv (gram F) x=mv F (mv (trans F) x):=funext (gram_mv F x)
  rw [he,transpose_dot]

-- Structural Schur/LDL solve: eliminate the first pivot and solve the reduced system,
-- then back-substitute. The imperative ports accumulate the same exact LDL factors.
def schur (A : Mat (n+1) (n+1)) : Mat n n :=
  fun i j=>A i.succ j.succ-A i.succ 0*A 0 j.succ/A 0 0
def reducedRhs (A : Mat (n+1) (n+1)) (b : Vec (n+1)) : Vec n :=
  fun i=>b i.succ-A i.succ 0*b 0/A 0 0
def backSub (A : Mat (n+1) (n+1)) (b : Vec (n+1)) (x : Vec n) : Vec (n+1) :=
  Fin.cases ((b 0-dot (fun j=>A 0 j.succ) x)/A 0 0) x

def schurSolve : {n : Nat}→Mat n n→Vec n→Option (Vec n)
  | 0,_,_=>some Fin.elim0
  | _n+1,A,b=>if 0<A 0 0 then (schurSolve (schur A) (reducedRhs A b)).map (backSub A b) else none

theorem back_sub_residual (A : Mat (n+1) (n+1)) (b : Vec (n+1)) (x : Vec n)
    (h:A 0 0≠0) (sol : ∀ i,mv (schur A) x i=reducedRhs A b i) :
    ∀ i,mv A (backSub A b x) i=b i := by
  intro i
  refine Fin.cases ?_ (fun j=>?_) i
  · simp [mv,dot,sumFin,backSub] <;> grind
  · have hr:=sol j
    unfold mv dot schur reducedRhs at hr
    have he : (fun i=>(A j.succ i.succ-A j.succ 0*A 0 i.succ/A 0 0)*x i)=
        (fun i=>A j.succ i.succ*x i-(A j.succ 0/A 0 0)*(A 0 i.succ*x i)) := by funext i <;> grind
    rw [he,fin_sum_sub,fin_sum_scale] at hr
    simp [mv,dot,sumFin,backSub]
    grind

theorem schur_solve_sound (A : Mat n n) (b x : Vec n) (h : schurSolve A b=some x) :
    ∀ i,mv A x i=b i := by
  induction n with
  | zero=>intro i;exact Fin.elim0 i
  | succ n ih=>
    simp [schurSolve] at h
    obtain ⟨hp,z,hs,hz⟩:=h
    rw [←hz]
    exact back_sub_residual A b z (by grind) (ih _ _ _ hs)

-- Explicit observation noise; no numerical jitter.
def noisGram (F : Mat n p) (noise : Rat) : Mat n n :=
  fun i j=>gram F i j+if i=j then noise else 0
theorem sumFin_delta (noise : Rat) (i : Fin n) (a : Vec n) :
    sumFin (fun j=>if i=j then noise*a j else 0)=noise*a i := by
  induction n with
  | zero=>exact Fin.elim0 i
  | succ n ih=>
    refine Fin.cases ?_ (fun j=>?_) i
    · have h0 : (fun j : Fin n=>if (0:Fin (n+1))=j.succ then noise*a j.succ else 0)=(fun _=>0) := by
        funext j
        have hn : (0:Fin (n+1))≠j.succ := by intro h;have he:=congrArg Fin.val h;simp at he
        simp [hn]
      rw [sumFin,h0,fin_sum_zero];simp <;> grind
    · have hs : (fun i : Fin n=>if j.succ=i.succ then noise*a i.succ else 0)=
          (fun i=>if j=i then noise*a i.succ else 0) := by
        funext i
        have he : j.succ=i.succ ↔ j=i := by
          constructor
          · intro h;apply Fin.ext;have hh:=congrArg (fun q : Fin (n+1)=>q.val) h;simp at hh;omega
          · intro h;rw [h]
        simp [he]
      have hn : j.succ≠(0:Fin (n+1)) := by intro h;have he:=congrArg Fin.val h;simp at he
      rw [sumFin,hs,ih j (fun i=>a i.succ)];simp [hn] <;> grind

theorem noisy_mv (F : Mat n p) (noise : Rat) (a : Vec n) (i : Fin n) :
    mv (noisGram F noise) a i=mv (gram F) a i+noise*a i := by
  simp only [mv,dot,noisGram]
  have he : (fun j=>(gram F i j+if i=j then noise else 0)*a j)=
      (fun j=>gram F i j*a j+if i=j then noise*a j else 0) := by
    funext j;by_cases h:i=j <;> simp [h] <;> grind
  rw [he,fin_sum_add,sumFin_delta]

theorem noisy_gram_quadratic (F : Mat n p) (noise : Rat) (a : Vec n) :
    quad (noisGram F noise) a=normSq (mv (trans F) a)+noise*normSq a := by
  have he : mv (noisGram F noise) a=(fun i=>mv (gram F) a i+noise*a i):=funext (noisy_mv F noise a)
  unfold quad
  rw [he,dot_add,dot_scale]
  exact congrArg (fun v=>v+noise*normSq a) (gram_psd F a)

theorem noisy_gram_strictly_positive (F : Mat n p) (noise : Rat) (a : Vec n)
    (hn : 0<noise) (ha : ∃ i,a i≠0) : 0<quad (noisGram F noise) a := by
  rw [noisy_gram_quadratic]
  have h1:=norm_nonneg (mv (trans F) a)
  have h2:=Rat.mul_pos hn (norm_positive a ha)
  grind

theorem mv_sub (A : Mat n m) (x y : Vec m) :
    mv A (fun i=>x i-y i)=(fun i=>mv A x i-mv A y i) := by
  funext i;exact dot_sub _ _ _
theorem mv_add (A : Mat n m) (x y : Vec m) :
    mv A (fun i=>x i+y i)=(fun i=>mv A x i+mv A y i) := by
  funext i;exact dot_add _ _ _
theorem mv_scale (A : Mat n m) (x : Vec m) (c : Rat) :
    mv A (fun i=>c*x i)=(fun i=>c*mv A x i) := by
  funext i;exact dot_scale _ _ _
theorem noisy_gram_unique (F : Mat n p) (noise : Rat) (x y : Vec n) (hn:0<noise)
    (h : mv (noisGram F noise) x=mv (noisGram F noise) y) : x=y := by
  by_cases e : x=y
  · exact e
  · have he : ∃ i,x i-y i≠0 := by
      by_cases h' : ∃ i,x i-y i≠0
      · exact h'
      · exfalso
        apply e;funext i
        have hi : x i-y i=0 := by
          by_cases z:x i-y i=0
          · exact z
          · exact False.elim (h' ⟨i,z⟩)
        grind
    have hp:=noisy_gram_strictly_positive F noise (fun i=>x i-y i) hn he
    have hz : mv (noisGram F noise) (fun i=>x i-y i)=(fun _=>0) := by
      rw [mv_sub,h];funext i;grind
    unfold quad at hp;rw [hz] at hp
    have hzero : dot (fun i=>x i-y i) (fun _=>0)=0 := by
      unfold dot;have he : (fun i=> (x i-y i)*0)=(fun _=>0) := by funext i;grind
      rw [he,fin_sum_zero]
    rw [hzero] at hp;grind

-- For any linear combination of test features v and corresponding solved
-- training weights a, posterior covariance quadratic form is a sum of squares.
theorem posterior_psd_identity (F : Mat n p) (noise : Rat) (v : Vec p) (a : Vec n)
    (h : mv (noisGram F noise) a=mv F v) :
    normSq v-dot (mv F v) a=normSq (fun i=>v i-mv (trans F) a i)+noise*normSq a := by
  have h1:=noisy_gram_quadratic F noise a
  unfold quad at h1;rw [h,dot_comm a (mv F v)] at h1
  have h2:=transpose_dot F a v
  rw [dot_comm a (mv F v),dot_comm (mv (trans F) a) v] at h2
  rw [norm_sub,←h2]
  grind
theorem posterior_psd (F : Mat n p) (noise : Rat) (v : Vec p) (a : Vec n)
    (hn : 0≤noise) (h : mv (noisGram F noise) a=mv F v) :
    0≤normSq v-dot (mv F v) a := by
  rw [posterior_psd_identity F noise v a h]
  have h1:=norm_nonneg (fun i=>v i-mv (trans F) a i)
  have h2:=Rat.mul_nonneg hn (norm_nonneg a)
  grind
theorem posterior_below_prior (F : Mat n p) (noise : Rat) (v : Vec p) (a : Vec n)
    (hn:0≤noise) (h : mv (noisGram F noise) a=mv F v) :
    normSq v-dot (mv F v) a≤normSq v := by
  have h1:=noisy_gram_quadratic F noise a
  unfold quad at h1;rw [h,dot_comm a (mv F v)] at h1
  have h2:=norm_nonneg (mv (trans F) a)
  have h3:=Rat.mul_nonneg hn (norm_nonneg a)
  grind

-- Feature inverse mean and normal-equation certificate.
theorem feature_mean (F : Mat n p) (a : Vec n) (v : Vec p) :
    dot (mv F v) a=dot v (mv (trans F) a) := by
  rw [dot_comm,transpose_dot,dot_comm]

theorem feature_normal_equations (F : Mat n p) (noise : Rat) (a y : Vec n)
    (h:mv (noisGram F noise) a=y) :
    (fun i=>mv (trans F) (mv F (mv (trans F) a)) i+noise*mv (trans F) a i)=mv (trans F) y := by
  have he : mv (noisGram F noise) a=(fun i=>mv F (mv (trans F) a) i+noise*a i) := by
    funext i;rw [noisy_mv,gram_mv]
  rw [he] at h
  rw [←h,mv_add,mv_scale]

end MathKit.BayesFeatureGP
