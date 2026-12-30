import Std
namespace MathKit.InformationTail
open Lean.Grind

def sumR {α : Type} (f : α→Rat) : List α→Rat
  | []=>0
  | x::xs=>f x+sumR f xs
theorem sum_append {α : Type} (f : α→Rat) (xs ys : List α) :
    sumR f (xs++ys)=sumR f xs+sumR f ys := by induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_scale {α : Type} (c : Rat) (f : α→Rat) (xs : List α) :
    sumR (fun x=>c*f x) xs=c*sumR f xs := by induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_add {α : Type} (f g : α→Rat) (xs : List α) :
    sumR (fun x=>f x+g x) xs=sumR f xs+sumR g xs := by induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_sub {α : Type} (f g : α→Rat) (xs : List α) :
    sumR (fun x=>f x-g x) xs=sumR f xs-sumR g xs := by induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_congr {α : Type} (f g : α→Rat) (xs : List α) (h : ∀ x∈xs,f x=g x) :
    sumR f xs=sumR g xs := by induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [sumR,h x (by simp),ih (fun y hy=>h y (by simp [hy]))]
theorem sum_mono {α : Type} (f g : α→Rat) (xs : List α) (h : ∀ x∈xs,f x≤g x) :
    sumR f xs≤sumR g xs := by induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>
    have h1:=h x (by simp);have h2:=ih (fun y hy=>h y (by simp [hy]));simp [sumR];grind
theorem sum_nonneg {α : Type} (f : α→Rat) (xs : List α) (h : ∀ x∈xs,0≤f x) :
    0≤sumR f xs := by induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>
    have h1:=h x (by simp);have h2:=ih (fun y hy=>h y (by simp [hy]));simp [sumR];grind

-- Finite normalized weights and support semantics.
def norm (w : α→Rat) (xs : List α) (x : α) := w x/sumR w xs
theorem norm_total (w : α→Rat) (xs : List α) (h:sumR w xs≠0) :
    sumR (norm w xs) xs=1 := by
  have he : norm w xs=(fun x=>(sumR w xs)⁻¹*w x) := by funext x;simp [norm,Rat.div_def];grind
  rw [he,sum_scale];grind
def supportOK (p q : α→Rat) (xs : List α) : Bool :=
  xs.all (fun x=>decide (p x>0 → q x>0))
theorem support_ok_correct (p q : α→Rat) (xs : List α) :
    supportOK p q xs=true ↔ ∀ x∈xs,p x>0→q x>0 := by simp [supportOK,List.all_eq_true] <;> grind
theorem exact_ratio_diff (p q P Q : Rat) (hp:P≠0) (hq:Q≠0) (h:q≠0) :
    (p/P)/(q/Q)-1=(p*Q-q*P)/(q*P) := by grind

-- Logarithmic inequality is an explicit hypothesis, not a formal transcendental proof.
def fDiv (L : Rat→Rat) (p q : Rat) := if p=0 then q else p*L (p/q)-p+q
theorem fdiv_nonneg (L : Rat→Rat) (p q : Rat) (hp:0≤p) (hq:0<q)
    (h : ∀ r>0,1-1/r≤L r) : 0≤fDiv L p q := by
  by_cases hz:p=0
  · simp [fDiv,hz];grind
  · have hp':0<p:=by grind
    have hinv:=Rat.inv_pos.mpr hq
    have hr : 0<p/q := by rw [Rat.div_def];exact Rat.mul_pos hp' hinv
    have hm:=Rat.mul_le_mul_of_nonneg_left (h (p/q) hr) hp
    clear h
    have hq0:q≠0:=by grind
    have hr0:p/q≠0:=by grind
    have hx:(p/q)*(1/(p/q))=1:=by grind
    have hy:(p/q)*q=p:=Field.div_mul_cancel hq0
    have hz2:p*(1/(p/q))=q:=by
      calc
        _=((p/q)*q)*(1/(p/q)):=by rw [hy]
        _=q*((p/q)*(1/(p/q))):=by grind
        _=q:=by rw [hx];grind
    have he : p*(1-1/(p/q))=p-q:=by grind
    rw [he] at hm
    simp [fDiv,hz];grind
theorem kl_fdiv (L : Rat→Rat) (p q : α→Rat) (xs : List α)
    (hp:sumR p xs=1) (hq:sumR q xs=1) :
    sumR (fun x=>fDiv L (p x) (q x)) xs=
      sumR (fun x=>if p x=0 then 0 else p x*L (p x/q x)) xs := by
  have he : (fun x=>fDiv L (p x) (q x))=
      (fun x=>(if p x=0 then 0 else p x*L (p x/q x))-p x+q x) := by
    funext x;by_cases h:p x=0 <;> simp [fDiv,h] <;> grind
  rw [he,sum_add,sum_sub,hp,hq];grind

theorem finite_kl_nonnegative (L : Rat→Rat) (p q : α→Rat) (xs : List α)
    (hp:sumR p xs=1) (hq:sumR q xs=1)
    (pp:∀ x∈xs,0≤p x) (qq:∀ x∈xs,0≤q x)
    (support:∀ x∈xs,p x>0→q x>0)
    (logInequality:∀ r>0,1-1/r≤L r) :
    0≤sumR (fun x=>if p x=0 then 0 else p x*L (p x/q x)) xs := by
  rw [←kl_fdiv L p q xs hp hq]
  apply sum_nonneg
  intro x hx
  by_cases hz:q x=0
  · have ph:p x=0:=by
      have h1:=pp x hx
      by_cases h:p x=0
      · exact h
      · have h2:=support x hx (by grind);grind
    simp [fDiv,ph,hz]
  · exact fdiv_nonneg L (p x) (q x) (pp x hx) (by have h:=qq x hx;grind) logInequality

-- Actual binary tree encoding and decoding reference.
inductive Tree where
  | leaf : Nat→Nat→Tree -- symbol, positive weight
  | branch : Tree→Tree→Tree
deriving Repr,DecidableEq

def weight : Tree→Nat
  | .leaf _ w=>w
  | .branch a b=>weight a+weight b
def minSymbol : Tree→Nat
  | .leaf i _=>i
  | .branch a b=>min (minSymbol a) (minSymbol b)
def leaves : Tree→List Nat
  | .leaf i _=>[i]
  | .branch a b=>leaves a++leaves b
def ordered (a b : Tree) : Bool :=
  decide (weight a<weight b ∨ (weight a=weight b ∧ minSymbol a≤minSymbol b))
def insertTree (t : Tree) : List Tree→List Tree
  | []=>[t]
  | x::xs=>if ordered t x then t::x::xs else x::insertTree t xs
def sortForest : List Tree→List Tree
  | []=>[]
  | x::xs=>insertTree x (sortForest xs)
def forestWeight : List Tree→Nat
  | []=>0
  | x::xs=>weight x+forestWeight xs
def forestLeaves : List Tree→List Nat
  | []=>[]
  | x::xs=>leaves x++forestLeaves xs

theorem insert_length (t : Tree) (xs : List Tree) :
    (insertTree t xs).length=xs.length+1 := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [insertTree];split <;> simp [ih] <;> omega
theorem insert_weight (t : Tree) (xs : List Tree) :
    forestWeight (insertTree t xs)=weight t+forestWeight xs := by
  induction xs with
  | nil=>simp [insertTree,forestWeight]
  | cons x xs ih=>simp [insertTree];split <;> simp [forestWeight,ih] <;> omega
theorem insert_leaves (t : Tree) (xs : List Tree) :
    (forestLeaves (insertTree t xs)).Perm (leaves t++forestLeaves xs) := by
  induction xs with
  | nil=>simp [insertTree,forestLeaves]
  | cons x xs ih=>
    simp [insertTree];split
    · simp [forestLeaves]
    · simp [forestLeaves]
      exact (List.Perm.append_left (leaves x) ih).trans (by
        rw [←List.append_assoc,←List.append_assoc]
        exact List.Perm.append_right _ (List.perm_append_comm))
theorem sort_length (xs : List Tree) : (sortForest xs).length=xs.length := by
  induction xs <;> simp_all [sortForest,insert_length]
theorem sort_weight (xs : List Tree) : forestWeight (sortForest xs)=forestWeight xs := by
  induction xs <;> simp_all [sortForest,insert_weight,forestWeight]
theorem sort_leaves (xs : List Tree) : (forestLeaves (sortForest xs)).Perm (forestLeaves xs) := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>exact (insert_leaves x (sortForest xs)).trans (List.Perm.append_left _ ih)

theorem ordered_total (a b : Tree) : ordered a b=true ∨ ordered b a=true := by
  simp [ordered];omega
theorem ordered_trans (a b c : Tree) (h1:ordered a b=true) (h2:ordered b c=true) :
    ordered a c=true := by simp [ordered] at *;omega
theorem insert_mem (t y : Tree) (xs : List Tree) :
    y∈insertTree t xs ↔ y=t ∨ y∈xs := by
  induction xs with
  | nil=>simp [insertTree]
  | cons x xs ih=>simp [insertTree];split <;> simp [ih] <;> grind
theorem insert_sorted (t : Tree) (xs : List Tree) (h:xs.Pairwise (fun a b=>ordered a b=true)) :
    (insertTree t xs).Pairwise (fun a b=>ordered a b=true) := by
  induction xs with
  | nil=>simp [insertTree]
  | cons x xs ih=>
    obtain ⟨hx,hs⟩:=List.pairwise_cons.mp h
    by_cases ht:ordered t x=true
    · simp only [insertTree,ite_eq_left ht]
      apply List.pairwise_cons.mpr
      refine ⟨?_,h⟩
      intro y hy
      cases List.mem_cons.mp hy with
      | inl he=>subst y;exact ht
      | inr hm=>exact ordered_trans t x y ht (hx y hm)
    · have hxt:ordered x t=true:=(ordered_total t x).resolve_left ht
      simp only [insertTree,ite_eq_right ht]
      apply List.pairwise_cons.mpr
      refine ⟨?_,ih hs⟩
      intro y hy
      cases (insert_mem t y xs).mp hy with
      | inl he=>subst y;exact hxt
      | inr hm=>exact hx y hm
theorem sort_sorted (xs : List Tree) : (sortForest xs).Pairwise (fun a b=>ordered a b=true) := by
  induction xs with
  | nil=>simp [sortForest]
  | cons x xs ih=>exact insert_sorted x _ ih
theorem greedy_pair_minimum (a b : Tree) (rest : List Tree)
    (h:(a::b::rest).Pairwise (fun a b=>ordered a b=true)) :
    ordered a b=true ∧ ∀ t∈rest,ordered a t=true ∧ ordered b t=true := by
  obtain ⟨ha,hb⟩:=List.pairwise_cons.mp h
  obtain ⟨hb,_⟩:=List.pairwise_cons.mp hb
  exact ⟨ha b (by simp),fun t ht=>⟨ha t (by simp [ht]),hb t ht⟩⟩

-- Greedy loop with deterministic key, using an explicitly decreasing fuel.
def build : Nat→List Tree→Option Tree
  | _,[]=>none
  | _,[t]=>some t
  | 0,_::_::_=>none
  | fuel+1,a::b::rest=>build fuel (insertTree (.branch a b) rest)

theorem build_exists (fuel : Nat) (xs : List Tree) (hne:xs≠[]) (h:xs.length≤fuel+1) :
    ∃ t,build fuel xs=some t := by
  induction fuel generalizing xs with
  | zero=>
    cases xs with
    | nil=>contradiction
    | cons a rest=>cases rest with
      | nil=>exact ⟨a,rfl⟩
      | cons b rest=>simp at h <;> omega
  | succ f ih=>
    cases xs with
    | nil=>contradiction
    | cons a rest=>cases rest with
      | nil=>exact ⟨a,rfl⟩
      | cons b rest=>
        have hne : insertTree (.branch a b) rest≠[] := by intro he;have hh:=insert_length (.branch a b) rest;rw [he] at hh;simp at hh
        have hl : (insertTree (.branch a b) rest).length≤f+1 := by rw [insert_length];simp at h;omega
        exact ih _ hne hl
theorem build_weight (fuel : Nat) (xs : List Tree) (t : Tree) (h:build fuel xs=some t) :
    weight t=forestWeight xs := by
  induction fuel generalizing xs with
  | zero=>cases xs with
    | nil=>simp [build] at h
    | cons a rest=>cases rest with
      | nil=>simp [build] at h;subst t;simp [forestWeight]
      | cons b rest=>simp [build] at h
  | succ f ih=>cases xs with
    | nil=>simp [build] at h
    | cons a rest=>cases rest with
      | nil=>simp [build] at h;subst t;simp [forestWeight]
      | cons b rest=>
        have hh:=ih (insertTree (.branch a b) rest) (by simpa [build] using h)
        rw [insert_weight] at hh;simp [weight] at hh
        simp [forestWeight];omega
theorem build_leaves (fuel : Nat) (xs : List Tree) (t : Tree) (h:build fuel xs=some t) :
    (leaves t).Perm (forestLeaves xs) := by
  induction fuel generalizing xs with
  | zero=>cases xs with
    | nil=>simp [build] at h
    | cons a rest=>cases rest with
      | nil=>simp [build] at h;subst t;simp [forestLeaves]
      | cons b rest=>simp [build] at h
  | succ f ih=>cases xs with
    | nil=>simp [build] at h
    | cons a rest=>cases rest with
      | nil=>simp [build] at h;subst t;simp [forestLeaves]
      | cons b rest=>
        have hh:=ih (insertTree (.branch a b) rest) (by simpa [build] using h)
        exact hh.trans (by simpa [leaves,forestLeaves,List.append_assoc] using insert_leaves (.branch a b) rest)

def encodePath : Tree→Nat→Option (List Bool)
  | .leaf i _,j=>if i=j then some [] else none
  | .branch a b,j=>match encodePath a j with
     | some p=>some (false::p)
     | none=>(encodePath b j).map (fun p=>true::p)
def decodeOne : Tree→List Bool→Option (Nat × List Bool)
  | .leaf i _,bits=>some (i,bits)
  | .branch _ _,[]=>none
  | .branch a b,z::zs=>decodeOne (if z then b else a) zs

theorem path_decode (t : Tree) (i : Nat) (path tail : List Bool)
    (h:encodePath t i=some path) : decodeOne t (path++tail)=some (i,tail) := by
  induction t generalizing path with
  | leaf j w=>simp [encodePath] at h;obtain ⟨h1,h2⟩:=h;subst j;subst path;simp [decodeOne]
  | branch a b ha hb=>
    simp [encodePath] at h
    cases he:encodePath a i with
    | some p=>simp [he] at h;subst path;simpa [decodeOne] using ha p he
    | none=>
      simp [he] at h;obtain ⟨p,hp,hpath⟩:=h;subst path;simpa [decodeOne] using hb p hp

-- Public singleton uses a one-bit 0, while nontrivial trees use the tree path.
def code (t : Tree) (i : Nat) : Option (List Bool) :=
  match t with
  | .leaf j _=>if i=j then some [false] else none
  | .branch _ _=>encodePath t i
def decodeCode (t : Tree) (bits : List Bool) : Option (Nat×List Bool) :=
  match t with
  | .leaf i _=>match bits with | false::bs=>some (i,bs) | _=>none
  | .branch _ _=>decodeOne t bits

theorem code_decode (t : Tree) (i : Nat) (p tail : List Bool) (h:code t i=some p) :
    decodeCode t (p++tail)=some (i,tail) := by
  cases t with
  | leaf j w=>simp [code] at h;obtain ⟨h1,h2⟩:=h;subst j;subst p;rfl
  | branch a b=>exact path_decode (.branch a b) i p tail h
theorem code_nonempty (t : Tree) (i : Nat) (p : List Bool) (h:code t i=some p) : p≠[] := by
  cases t with
  | leaf j w=>simp [code] at h;obtain ⟨_,h⟩:=h;subst p;simp
  | branch a b=>
    simp [code,encodePath] at h
    cases he:encodePath a i with
    | some path=>simp [he] at h;subst p;simp
    | none=>simp [he] at h;obtain ⟨p',_,h⟩:=h;subst p;simp
theorem prefix_unique (t : Tree) (i j : Nat) (p q rest : List Bool)
    (hp:code t i=some p) (hq:code t j=some q) (h:q=p++rest) :
    i=j ∧ rest=[] := by
  have ha:=code_decode t i p rest hp
  have hb:=code_decode t j q [] hq
  simp at hb
  rw [←h] at ha
  rw [hb] at ha
  simp at ha;exact ⟨ha.1.symm,ha.2⟩

def encodeMessage (t : Tree) : List Nat→Option (List Bool)
  | []=>some []
  | i::is=>do let p←code t i;let s←encodeMessage t is;pure (p++s)
def decodeMessage (t : Tree) : Nat→List Bool→Option (List Nat)
  | _,[]=>some []
  | 0,_::_=>none
  | fuel+1,b::bs=>do let (i,rest)←decodeCode t (b::bs);let tail←decodeMessage t fuel rest;pure (i::tail)

theorem message_roundtrip (t : Tree) (is : List Nat) (bits : List Bool) (fuel : Nat)
    (h:encodeMessage t is=some bits) (hf:is.length≤fuel) :
    decodeMessage t fuel bits=some is := by
  induction is generalizing bits fuel with
  | nil=>simp [encodeMessage] at h;subst bits;cases fuel <;> rfl
  | cons i is ih=>
    cases fuel with
    | zero=>simp at hf
    | succ f=>
      simp [encodeMessage] at h
      cases hp:code t i with
      | none=>simp [hp] at h
      | some p=>
        cases hs:encodeMessage t is with
        | none=>simp [hp,hs] at h
        | some s=>
          simp [hp,hs] at h;subst bits
          have hn:=code_nonempty t i p hp
          cases p with
          | nil=>contradiction
          | cons b bs=>
            have hd:=code_decode t i (b::bs) s hp
            have ht:=ih s f hs (by simp at hf;omega)
            simp at hd
            simp [decodeMessage,hd,ht]

-- Kraft equality for a full tree, and exact weighted merge cost.
def paths : Tree→List (List Bool)
  | .leaf _ _=>[[]]
  | .branch a b=>(paths a).map (false::·)++(paths b).map (true::·)
def kraft (ps : List (List Bool)) := sumR (fun p=>(1/2:Rat)^p.length) ps
theorem kraft_prefix (ps : List (List Bool)) (b : Bool) :
    kraft (ps.map (b::·))=kraft ps/2 := by
  induction ps with
  | nil=>simp [kraft,sumR] <;> grind
  | cons p ps ih=>simp [kraft,sumR] at ih ⊢;simp [Semiring.pow_succ];grind
theorem kraft_full (t : Tree) : kraft (paths t)=1 := by
  induction t with
  | leaf i w=>simp [paths,kraft,sumR] <;> grind
  | branch a b ha hb=>
    have he : kraft (paths (.branch a b))=kraft ((paths a).map (false::·))+kraft ((paths b).map (true::·)) := by
      simp [paths,kraft,sum_append]
    rw [he,kraft_prefix,kraft_prefix,ha,hb];grind
def cost : Tree→Nat
  | .leaf _ _=>0
  | .branch a b=>cost a+cost b+weight a+weight b
theorem merge_cost (a b : Tree) : cost (.branch a b)=cost a+cost b+weight (.branch a b) := by simp [cost,weight];omega

def weightedDepth (d : Nat) : Tree→Nat
  | .leaf _ w=>d*w
  | .branch a b=>weightedDepth (d+1) a+weightedDepth (d+1) b
theorem weighted_depth_cost (t : Tree) (d : Nat) : weightedDepth d t=cost t+d*weight t := by
  induction t generalizing d with
  | leaf i w=>simp [weightedDepth,cost,weight]
  | branch a b ha hb=>simp [weightedDepth,cost,weight,ha,hb,Nat.add_mul,Nat.mul_add];omega

-- Exact rational tilt of Bernoulli and finite generating polynomial.
def tiltNorm (p q t : Rat) := q+p*t
def tiltedP (p q t : Rat) := p*t/tiltNorm p q t
def tiltedQ (p q t : Rat) := q/tiltNorm p q t
theorem tilt_normalized (p q t : Rat) (h:tiltNorm p q t≠0) :
    tiltedP p q t+tiltedQ p q t=1 := by simp [tiltedP,tiltedQ,tiltNorm] at *;grind
theorem tilted_variance (p q t : Rat) (h:tiltNorm p q t≠0) :
    tiltedP p q t*(1-tiltedP p q t)=tiltedP p q t*tiltedQ p q t := by
  have he:=tilt_normalized p q t h;grind

theorem tilted_target_mean (p q x : Rat) (hp:0<p) (hq:0<q) (hx:0<x) (hx1:x<1) :
    tiltedP p q (x*q/((1-x)*p))=x := by
  have h1:(1-x)*p≠0:=by have h:=Rat.mul_pos (show 0<1-x by grind) hp;grind
  have h2 : tiltNorm p q (x*q/((1-x)*p))≠0 := by
    have hp' : 0<x*q/((1-x)*p) := by
      rw [Rat.div_def]
      exact Rat.mul_pos (Rat.mul_pos hx hq) (Rat.inv_pos.mpr (Rat.mul_pos (show 0<1-x by grind) hp))
    have h3:=Rat.mul_pos hp hp'
    simp [tiltNorm];grind
  simp [tiltedP,tiltNorm] at *
  grind

theorem upper_tilt_ge_one (p q x : Rat) (hp:0<p) (_hq:0<q) (hx1:x<1)
    (h:p+q=1) (ht:p≤x) : 1≤x*q/((1-x)*p) := by
  have h0:0<(1-x)*p:=Rat.mul_pos (by grind) hp
  apply Rat.le_of_mul_le_mul_right _ h0
  have hc : x*q/((1-x)*p)*((1-x)*p)=x*q:=Field.div_mul_cancel (by grind)
  rw [hc]
  have he : x*q-(1-x)*p=x-p:=by grind
  grind

def addCoeffs : List Rat→List Rat→List Rat
  | [],ys=>ys
  | xs,[]=>xs
  | x::xs,y::ys=>(x+y)::addCoeffs xs ys
def polyEval (t : Rat) : List Rat→Rat
  | []=>0
  | x::xs=>x+t*polyEval t xs
theorem poly_add (t : Rat) (xs ys : List Rat) :
    polyEval t (addCoeffs xs ys)=polyEval t xs+polyEval t ys := by
  induction xs generalizing ys with
  | nil=>simp [addCoeffs,polyEval] <;> grind
  | cons x xs ih=>cases ys with
    | nil=>simp [addCoeffs,polyEval] <;> grind
    | cons y ys=>simp [addCoeffs,polyEval,ih];grind
theorem poly_scale (t c : Rat) (xs : List Rat) :
    polyEval t (xs.map (fun x=>c*x))=c*polyEval t xs := by induction xs with
  | nil=>simp [polyEval] <;> grind
  | cons x xs ih=>simp [polyEval,ih] <;> grind
def binom (p q : Rat) : Nat→List Rat
  | 0=>[1]
  | n+1=>let b:=binom p q n;addCoeffs (b.map (fun x=>q*x)) (0::b.map (fun x=>p*x))
theorem binom_mgf (p q t : Rat) (n : Nat) : polyEval t (binom p q n)=(q+p*t)^n := by
  induction n with
  | zero=>simp [polyEval,binom] <;> grind
  | succ n ih=>simp [binom,poly_add,poly_scale,polyEval,ih,Semiring.pow_succ];grind
theorem poly_at_one (xs : List Rat) : polyEval 1 xs=sumR id xs := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [polyEval,sumR,ih] <;> grind
theorem binom_normalized (p q : Rat) (n : Nat) (h:p+q=1) : sumR id (binom p q n)=1 := by
  rw [←poly_at_one,binom_mgf]
  have he:q+p*1=1:=by grind
  rw [he]
  induction n with
  | zero=>rfl
  | succ n ih=>rw [Semiring.pow_succ,ih];grind

theorem pow_ge_one (t : Rat) (h:1≤t) (n : Nat) : 1≤t^n := by
  induction n with
  | zero=>simp
  | succ n ih=>
    have ht:0≤t:=by grind
    have h1:=Rat.mul_le_mul_of_nonneg_right ih ht
    rw [Semiring.pow_succ];grind
theorem pow_positive (t : Rat) (h:0<t) (n : Nat) : 0<t^n := by
  induction n with
  | zero=>simp <;> grind
  | succ n ih=>rw [Semiring.pow_succ];exact Rat.mul_pos ih h
theorem pow_order (t : Rat) (h:1≤t) (k n : Nat) (hk:k≤n) : t^k≤t^n := by
  have he:n=k+(n-k):=by omega
  have hp:0≤t^k:=Rat.le_of_lt (pow_positive t (by grind) k)
  have hb:=Rat.mul_le_mul_of_nonneg_left (pow_ge_one t h (n-k)) hp
  calc
    _≤t^k*t^(n-k):=by grind
    _=t^n:=by rw [←Semiring.pow_add,←he]

theorem add_coeff_nonneg (xs ys : List Rat) (hx : ∀ x∈xs,0≤x) (hy : ∀ y∈ys,0≤y) :
    ∀ z∈addCoeffs xs ys,0≤z := by
  induction xs generalizing ys with
  | nil=>exact hy
  | cons x xs ih=>cases ys with
    | nil=>exact hx
    | cons y ys=>
      intro z hz
      simp [addCoeffs] at hz
      cases hz with
      | inl he=>rw [he];have h1:=hx x (by simp);have h2:=hy y (by simp);grind
      | inr hm=>exact ih ys (fun v hv=>hx v (by simp [hv])) (fun v hv=>hy v (by simp [hv])) z hm
theorem binom_nonnegative (p q : Rat) (n : Nat) (hp:0≤p) (hq:0≤q) :
    ∀ v∈binom p q n,0≤v := by
  induction n with
  | zero=>intro v hv;simp [binom] at hv;subst v;grind
  | succ n ih=>
    intro v hv
    apply add_coeff_nonneg _ _ _ _ v hv
    · intro x hx;obtain ⟨a,ha,he⟩:=List.mem_map.mp hx;rw [←he];exact Rat.mul_nonneg hq (ih a ha)
    · intro x hx;simp at hx;cases hx with
      | inl he=>rw [he];grind
      | inr hm=>obtain ⟨a,ha,he⟩:=hm;rw [←he];exact Rat.mul_nonneg hp (ih a ha)

def tailSum : Nat→List Rat→Rat
  | _,[]=>0
  | 0,x::xs=>x+tailSum 0 xs
  | k+1,_::xs=>tailSum k xs
theorem tail_nonnegative (k : Nat) (xs : List Rat) (h : ∀ x∈xs,0≤x) : 0≤tailSum k xs := by
  induction xs generalizing k with
  | nil=>simp [tailSum] <;> grind
  | cons x xs ih=>
    cases k with
    | zero=>have hx:=h x (by simp);have hs:=ih 0 (fun y hy=>h y (by simp [hy]));simp [tailSum];grind
    | succ k=>exact ih k (fun y hy=>h y (by simp [hy]))
theorem poly_tail_bound (t : Rat) (k : Nat) (xs : List Rat) (ht:1≤t)
    (h:∀ x∈xs,0≤x) : t^k*tailSum k xs≤polyEval t xs := by
  induction xs generalizing k with
  | nil=>simp [tailSum,polyEval] <;> grind
  | cons x xs ih=>
    have hx:=h x (by simp)
    have hs : ∀ y∈xs,0≤y:=fun y hy=>h y (by simp [hy])
    cases k with
    | zero=>
      have h1:=ih 0 hs;have h2:=tail_nonnegative 0 xs hs
      have h3:=Rat.mul_le_mul_of_nonneg_right ht h2
      simp [tailSum,polyEval] at *
      have h4:=Rat.mul_le_mul_of_nonneg_left h1 (show 0≤t by grind)
      grind
    | succ k=>
      have h1:=ih k hs
      have h2:=Rat.mul_le_mul_of_nonneg_left h1 (show 0≤t by grind)
      simp [tailSum,polyEval,Semiring.pow_succ];grind

theorem binom_tilt_bound (p q t : Rat) (n k : Nat) (hp:0≤p) (hq:0≤q) (ht:1≤t) :
    t^k*tailSum k (binom p q n)≤(q+p*t)^n := by
  rw [←binom_mgf]
  exact poly_tail_bound t k _ ht (binom_nonnegative p q n hp hq)

-- Exact finite Chernoff/Markov tilt certificate: no floating point or independence assumption here.
theorem finite_tilt_bound (w : α→Rat) (X : α→Nat) (xs : List α) (k : Nat) (t : Rat)
    (ht:1≤t) (hw:∀ x∈xs,0≤w x) :
    t^k*sumR (fun x=>if k≤X x then w x else 0) xs≤sumR (fun x=>w x*t^(X x)) xs := by
  rw [←sum_scale];apply sum_mono
  intro x hx;by_cases h:k≤X x
  · have hm:=Rat.mul_le_mul_of_nonneg_left (pow_order t ht k (X x) h) (hw x hx)
    simp [h];grind
  · have hm:=Rat.mul_nonneg (hw x hx) (Rat.le_of_lt (pow_positive t (by grind) (X x)))
    simp [h];grind

end MathKit.InformationTail
