import Std
namespace MathKit.BurgersSpectral
open Lean.Grind
/- Exact rational retained-mode reference and finite triad certifier.
   Real FFT normalization and machine error are separate hypotheses. -/
structure C where
 re : Rat
 im : Rat
 deriving DecidableEq,Repr
def zero : C := ⟨0,0⟩
def add (a b:C):C := ⟨a.re+b.re,a.im+b.im⟩
def mul (a b:C):C := ⟨a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re⟩
def scale (a:C) (k:Rat):C := ⟨k*a.re,k*a.im⟩
def conj (a:C):C := ⟨a.re,-a.im⟩
def minusI (a:C):C := ⟨a.im,-a.re⟩
def normSq (a:C):Rat:=a.re*a.re+a.im*a.im
def inner (a b:C):Rat:=a.re*b.re+a.im*b.im
theorem add_zero (a:C):add a zero=a := by cases a;simp [add,zero];grind
theorem zero_add (a:C):add zero a=a := by cases a;simp [add,zero];grind
theorem add_comm (a b:C):add a b=add b a := by cases a;cases b;simp [add];constructor <;> grind
theorem mul_zero (a:C):mul a zero=zero := by cases a;simp [mul,zero];constructor <;> grind
theorem zero_mul (a:C):mul zero a=zero := by cases a;simp [mul,zero];constructor <;> grind
theorem mul_comm (a b:C):mul a b=mul b a := by cases a;cases b;simp [mul];constructor <;> grind
theorem mul_assoc (a b c:C):mul (mul a b) c=mul a (mul b c) := by
 cases a;cases b;cases c;simp [mul];constructor <;> grind
theorem conj_mul (a b:C):conj (mul a b)=mul (conj a) (conj b) := by
 cases a;cases b;simp [mul,conj];constructor <;> grind
theorem conj_add (a b:C):conj (add a b)=add (conj a) (conj b) := by
 cases a;cases b;simp [add,conj] <;> grind
theorem conj_involution (a:C):conj (conj a)=a := by cases a;simp [conj] <;> grind
theorem scale_zero (a:C):scale a 0=zero := by cases a;simp [scale,zero] <;> grind
theorem scale_of_zero (k:Rat):scale zero k=zero := by simp [scale,zero] <;> grind
theorem conj_zero : conj zero=zero := by simp [conj,zero] <;> grind
theorem normSq_conj (a:C):normSq (conj a)=normSq a := by simp [normSq,conj];grind
theorem square_nonneg (x:Rat):0≤x*x := by
 by_cases h:0≤x
 · exact Rat.mul_nonneg h h
 · have hx:=Rat.mul_nonneg (show 0≤ -x by grind) (show 0≤ -x by grind)
   grind
theorem normSq_nonnegative (a:C):0≤normSq a := by
 have h:=square_nonneg a.re
 have g:=square_nonneg a.im
 simp [normSq];grind
-- Runtime positive coefficients, implicit conjugate negative coefficients,
-- zero fluctuation mean. Logical finite support only.
def mode (c:Nat→C) (K:Nat) (k:Int):C :=
 if k=0 ∨ K<k.natAbs then zero
 else if 0<k then c (k.natAbs-1) else conj (c (k.natAbs-1))
theorem mode_zero (c:Nat→C) (K:Nat):mode c K 0=zero := by simp [mode]
theorem mode_outside (c:Nat→C) (K:Nat) (k:Int) (h:K<k.natAbs):mode c K k=zero := by simp [mode,h]
theorem mode_reflect (c:Nat→C) (K:Nat) (k:Int):mode c K (-k)=conj (mode c K k) := by
 by_cases h:k=0
 · simp [h,mode_zero,conj_zero]
 by_cases hk:K<k.natAbs
 · simp [mode,h,hk,conj_zero]
 by_cases hp:0<k
 · have hn:¬k<0:=by omega
   simp [mode,h,hk,hp,hn]
 · have hn:k<0:=by omega
   have hnn:¬0≤k:=by omega
   simp [mode,h,hk,hp,hn,conj_involution]
-- Symmetric direct finite convolution over every p in [-K,K], matching
-- the runtime fallback set, independent of accumulation order.
def symSum (f:Int→C):Nat→C
 |0=>f 0
 |n+1=>add (symSum f n) (add (f (n+1:Nat)) (f (-(n+1:Nat):Int)))
theorem sym_congr (f g:Int→C) (K:Nat) (h:∀ p,f p=g p):symSum f K=symSum g K := by
 induction K with
 |zero=>simp [symSum,h]
 |succ n ih=>simp [symSum,h,ih]
theorem sym_reflect (f:Int→C) (K:Nat):symSum (fun p=>f (-p)) K=symSum f K := by
 induction K with
 |zero=>simp [symSum]
 |succ n ih=>simp only [symSum,ih,Int.neg_neg];rw [add_comm (f (-(↑(n+1):Int))) (f (↑(n+1):Int))]
theorem sym_conj (f:Int→C) (K:Nat):symSum (fun p=>conj (f p)) K=conj (symSum f K) := by
 induction K with
 |zero=>rfl
 |succ n ih=>simp [symSum,ih,conj_add]
def convolution (c:Nat→C) (K:Nat) (k:Int):C :=
 symSum (fun p=>mul (mode c K p) (mode c K (k-p))) K
theorem convolution_reflect (c:Nat→C) (K:Nat) (k:Int):
 convolution c K (-k)=conj (convolution c K k) := by
 unfold convolution
 rw [←sym_reflect (fun p=>mul (mode c K p) (mode c K (-k-p))) K,←sym_conj]
 apply sym_congr
 intro p
 have h:(-k)-(-p)= -(k-p):=by omega
 rw [h,mode_reflect,mode_reflect,conj_mul]
-- Fourier product has finite full support [-2K,2K]; a retained index
-- cannot collide with another product frequency under N>3K.
theorem no_alias_index (K N m k:Int) (_hK:0≤K) (hN:3*K<N)
 (hm:-2*K≤m ∧ m≤2*K) (hk:-K≤k ∧ k≤K) (hmod:(m-k)%N=0):m=k := by
 have hlo:-N<m-k:=by omega
 have hhi:m-k<N:=by omega
 by_cases h:0≤m-k
 · have he:=Int.emod_eq_of_lt h hhi
   omega
 · have ha:0≤m-k+N:=by omega
   have hb:m-k+N<N:=by omega
   have he:=Int.emod_eq_of_lt ha hb
   have hc:(m-k+N)%N=(m-k)%N:=by simp
   omega
def total (f:Nat→Rat):Nat→Rat
 |0=>0
 |n+1=>total f n+f n
theorem total_congr (f g:Nat→Rat) (n:Nat) (h:∀ i,i<n→f i=g i):total f n=total g n := by
 induction n with
 |zero=>rfl
 |succ n ih=>rw [total,total,ih (by intro i hi;exact h i (by omega)),h n (by omega)]
theorem total_zero (n:Nat):total (fun _=>0) n=0 := by
 induction n with
 |zero=>rfl
 |succ n ih=>simp [total,ih] <;> grind
theorem total_delta (f:Nat→Rat) (n j:Nat) (hj:j<n):
 total (fun i=>if i=j then f i else 0) n=f j := by
 induction n with
 |zero=>omega
 |succ n ih=>
   by_cases h:j=n
   · subst j
     have z:total (fun i=>if i=n then f i else 0) n=0:=by
       rw [total_congr (fun i=>if i=n then f i else 0) (fun _=>0) n (by intro i hi; simp [show i≠n by omega]),total_zero]
     simp [total,z] <;> grind
   · have hj':j<n:=by omega
     simp [total,ih hj',show n≠j by omega] <;> grind
def folded (A:Int→Rat) (K:Nat) (N k:Int):Rat :=
 total (fun i=>if (((i:Int)-2*(K:Int))-k)%N=0 then A ((i:Int)-2*(K:Int)) else 0) (4*K+1)
theorem padded_fold_exact (A:Int→Rat) (K:Nat) (N k:Int) (hN:3*(K:Int)<N) (hk:-(K:Int)≤k ∧ k≤(K:Int)):
 folded A K N k=A k := by
 let j:Nat:=(k+2*(K:Int)).toNat
 have hj:j<4*K+1:=by dsimp [j];omega
 have he:(j:Int)-2*(K:Int)=k:=by dsimp [j];omega
 unfold folded
 have h:=total_congr (fun i=>if (((i:Int)-2*(K:Int))-k)%N=0 then A ((i:Int)-2*(K:Int)) else 0)
   (fun i=>if i=j then A ((i:Int)-2*(K:Int)) else 0) (4*K+1) (by
     intro i hi
     by_cases hh:i=j
     · subst i;simp [he]
     · have hz:(((i:Int)-2*(K:Int))-k)%N≠0:=by
         intro hn
         have e:=no_alias_index (K:Int) N ((i:Int)-2*(K:Int)) k (by omega) hN (by omega) hk hn
         apply hh;omega
       simp [hh,hz])
 rw [h,total_delta _ _ _ hj,he]
-- Actual mean-separated modal RHS: -ik(mean*c + product/2) - nu*k²*c.
def rhs (m nu:Rat) (k:Int) (c p:C):C :=
 add (scale (minusI (add (scale c m) (scale p (1/2)))) (k:Rat))
     (scale c (-nu*(k:Rat)*(k:Rat)))
theorem rhs_zero_mode (m nu:Rat) (c p:C):rhs m nu 0 c p=zero := by
 simp [rhs,scale,add,zero,minusI] <;> grind
theorem rhs_reflect (m nu:Rat) (k:Int) (c p:C):
 rhs m nu (-k) (conj c) (conj p)=conj (rhs m nu k c p) := by
 cases c;cases p;simp [rhs,add,scale,conj,minusI];constructor <;> grind
theorem modal_energy_identity (m nu:Rat) (k:Int) (c p:C):
 inner c (rhs m nu k c p)=
 (k:Rat)*(mul (conj c) p).im/2 - nu*(k:Rat)*(k:Rat)*normSq c := by
 cases c;cases p;simp [inner,rhs,add,scale,minusI,mul,conj,normSq];grind
theorem dissipation_nonnegative (nu:Rat) (k:Int) (c:C) (h:0≤nu):
 0≤nu*(k:Rat)*(k:Rat)*normSq c := by
 have h1:=Rat.mul_nonneg h (square_nonneg (k:Rat))
 have h2:=Rat.mul_nonneg h1 (normSq_nonnegative c)
 grind
-- Enumerate the finite retained triads exactly. Conditional executable
-- permutation check proves the cyclic skew identity for this finite set.
abbrev T := Int×Int×Int
def indices (K:Nat):List Int := (List.range (2*K+1)).map (fun i:Nat=>(i:Int)-(K:Int))
def triads (K:Nat):List T :=
 (indices K).flatMap (fun k=>(indices K).filterMap (fun p=>
   if (-k-p).natAbs≤K then some (k,p,-k-p) else none))
def rotate (t:T):T := (t.2.1,t.2.2,t.1)
def triadTerm (c:Int→C) (t:T):Rat :=
 (t.1:Rat)*(mul (c t.1) (mul (c t.2.1) (c t.2.2))).im
def triadCheck (K:Nat):Bool :=
 (triads K).isPerm ((triads K).map rotate) &&
 (triads K).isPerm ((triads K).map (fun t=>rotate (rotate t))) &&
 (triads K).all (fun t=>decide (t.1+t.2.1+t.2.2=0))
def listTotal (f:T→Rat):List T→Rat
 |[]=>0
 |x::xs=>f x+listTotal f xs
theorem list_total_perm (f:T→Rat) (a b:List T) (h:a.Perm b):listTotal f a=listTotal f b := by
 induction h with
 |nil=>rfl
 |cons x h ih=>simp [listTotal,ih]
 |swap x y l=>simp [listTotal];grind
 |trans h k ih1 ih2=>exact ih1.trans ih2
theorem list_total_map (f:T→Rat) (g:T→T) (l:List T):
 listTotal f (l.map g)=listTotal (fun t=>f (g t)) l := by
 induction l with
 |nil=>rfl
 |cons x xs ih=>simp [listTotal,ih]
theorem list_total_add (f g:T→Rat) (l:List T):
 listTotal (fun t=>f t+g t) l=listTotal f l+listTotal g l := by
 induction l with
 |nil=>simp [listTotal];grind
 |cons x xs ih=>simp [listTotal,ih];grind
theorem triad_cyclic_cancel (c:Int→C) (t:T) (h:t.1+t.2.1+t.2.2=0):
 triadTerm c t+triadTerm c (rotate t)+triadTerm c (rotate (rotate t))=0 := by
 rcases t with ⟨k,p,q⟩
 have h1:(k:Rat)+(p:Rat)+(q:Rat)=0:=by exact_mod_cast h
 -- complex product invariant under the two cyclic permutations
 have hp:mul (c p) (mul (c q) (c k))=mul (c k) (mul (c p) (c q)):=by
   rw [mul_comm (c q) (c k),←mul_assoc,mul_comm (c p) (c k),mul_assoc]
 have hq:mul (c q) (mul (c k) (c p))=mul (c k) (mul (c p) (c q)):=by
   rw [←mul_assoc,mul_comm (c q) (c k),mul_assoc,mul_comm (c q) (c p)]
 simp [triadTerm,rotate,hp,hq]
 grind
theorem list_cyclic_zero (c:Int→C) (l:List T) (h:∀ t∈l,t.1+t.2.1+t.2.2=0):
 listTotal (fun t=>triadTerm c t+triadTerm c (rotate t)+triadTerm c (rotate (rotate t))) l=0 := by
 induction l with
 |nil=>rfl
 |cons t ts ih=>
   have ht:=h t (by simp)
   have hh:=ih (by intro t' ht';exact h t' (by simp [ht']))
   simp [listTotal,triad_cyclic_cancel c t ht,hh];grind
theorem checked_triad_energy_cancel (c:Int→C) (K:Nat) (h:triadCheck K=true):
 listTotal (triadTerm c) (triads K)=0 := by
 simp only [triadCheck,Bool.and_eq_true,List.isPerm_iff,List.all_eq_true,decide_eq_true_eq] at h
 have h1:=list_total_perm (triadTerm c) _ _ h.1.1
 have h2:=list_total_perm (triadTerm c) _ _ h.1.2
 rw [list_total_map] at h1 h2
 have hz:=list_cyclic_zero c (triads K) h.2
 rw [list_total_add,list_total_add,←h1,←h2] at hz
 grind
-- Connect the checked triad sum to an actual direct convolution over the
-- runtime signed frequency list. The reindexed energy mode is -k.
def freqTotal (f:Int→Rat):List Int→Rat
 |[]=>0
 |x::xs=>f x+freqTotal f xs
def complexTotal (f:Int→C):List Int→C
 |[]=>zero
 |x::xs=>add (f x) (complexTotal f xs)
def convolutionList (c:Nat→C) (K:Nat) (k:Int):C :=
 complexTotal (fun p=>mul (mode c K p) (mode c K (k-p))) (indices K)
theorem freq_total_scale (f:Int→Rat) (a:Rat) (l:List Int):
 freqTotal (fun p=>a*f p) l=a*freqTotal f l := by
 induction l with
 |nil=>simp [freqTotal] <;> grind
 |cons x xs ih=>simp [freqTotal,ih];grind
theorem freq_total_congr (f g:Int→Rat) (l:List Int) (h:∀ i∈l,f i=g i):
 freqTotal f l=freqTotal g l := by
 induction l with
 |nil=>rfl
 |cons x xs ih=>
   have hx:=h x (by simp)
   have hh:=ih (by intro i hi;exact h i (by simp [hi]))
   simp [freqTotal,hx,hh]
theorem list_total_append (f:T→Rat) (a b:List T):
 listTotal f (a++b)=listTotal f a+listTotal f b := by
 induction a with
 |nil=>simp [listTotal];grind
 |cons x xs ih=>simp [listTotal,ih];grind
theorem flatmap_total (f:T→Rat) (g:Int→List T) (l:List Int):
 listTotal f (l.flatMap g)=freqTotal (fun k=>listTotal f (g k)) l := by
 induction l with
 |nil=>rfl
 |cons x xs ih=>simp [freqTotal,list_total_append,ih]
theorem imag_mul_total (a:C) (f:Int→C) (l:List Int):
 (mul a (complexTotal f l)).im=freqTotal (fun p=>(mul a (f p)).im) l := by
 induction l with
 |nil=>rw [complexTotal,mul_zero,freqTotal];rfl
 |cons x xs ih=>
   simp only [complexTotal,freqTotal]
   have h:(mul a (add (f x) (complexTotal f xs))).im=(mul a (f x)).im+(mul a (complexTotal f xs)).im := by simp [mul,add];grind
   rw [h,ih]
def triadRow (K:Nat) (k:Int) (l:List Int):List T :=
 l.filterMap (fun p=>if (-k-p).natAbs≤K then some (k,p,-k-p) else none)
theorem triad_row_exact (c:Nat→C) (K:Nat) (k:Int) (l:List Int):
 listTotal (triadTerm (mode c K)) (triadRow K k l)=
 freqTotal (fun p=>(k:Rat)*(mul (mode c K k) (mul (mode c K p) (mode c K (-k-p)))).im) l := by
 induction l with
 |nil=>rfl
 |cons x xs ih=>
   by_cases h:(-k-x).natAbs≤K
   · simp [triadRow,h,listTotal,triadTerm,freqTotal] at *
     rw [←ih]
   · have hz:=mode_outside c K (-k-x) (by omega)
     simp only [triadRow] at ih
     simp only [triadRow,List.filterMap_cons,ite_eq_right h,freqTotal,hz]
     rw [ih,mul_zero,mul_zero]
     simp [zero] <;> grind
theorem triad_row_convolution (c:Nat→C) (K:Nat) (k:Int):
 listTotal (triadTerm (mode c K)) (triadRow K k (indices K))=
 (k:Rat)*(mul (mode c K k) (convolutionList c K (-k))).im := by
 rw [triad_row_exact,freq_total_scale,convolutionList,imag_mul_total]
def nonlinearEnergyReference (c:Nat→C) (K:Nat):Rat :=
 freqTotal (fun k=> -(k:Rat)/2*(mul (mode c K k) (convolutionList c K (-k))).im) (indices K)
theorem nonlinear_energy_is_triad (c:Nat→C) (K:Nat):
 nonlinearEnergyReference c K= -(listTotal (triadTerm (mode c K)) (triads K))/2 := by
 unfold nonlinearEnergyReference triads
 rw [flatmap_total]
 have h:freqTotal (fun k=> -(k:Rat)/2*(mul (mode c K k) (convolutionList c K (-k))).im) (indices K)=
 freqTotal (fun k=> (-1/2:Rat)*listTotal (triadTerm (mode c K)) (triadRow K k (indices K))) (indices K):=by
   apply freq_total_congr
   intro k _
   rw [triad_row_convolution]
   grind
 rw [h,freq_total_scale]
 simp only [triadRow]
 grind
theorem checked_nonlinear_energy_zero (c:Nat→C) (K:Nat) (h:triadCheck K=true):
 nonlinearEnergyReference c K=0 := by
 rw [nonlinear_energy_is_triad,checked_triad_energy_cancel _ _ h]
 grind
-- Verify the cyclic certificate for every finite retained band, not only
-- sample checked bands. Each ordered pair occurs once; rotation preserves
-- the bounded zero-sum triad set and is bijective.
theorem indices_mem (K:Nat) (p:Int):p∈indices K ↔ -(K:Int)≤p ∧ p≤(K:Int) := by
 simp only [indices,List.mem_map,List.mem_range]
 constructor
 · rintro ⟨i,hi,rfl⟩
   omega
 · intro h
   refine ⟨(p+(K:Int)).toNat,?_,?_⟩ <;> omega
theorem indices_nodup (K:Nat):(indices K).Nodup := by
 unfold indices
 change List.Pairwise (fun a b:Int=>a≠b) _
 rw [List.pairwise_map]
 apply List.Pairwise.imp (R := fun a b:Nat=>a≠b)
 · intro a b h
   omega
 · exact List.nodup_range
theorem triad_row_mem (K:Nat) (k:Int) (l:List Int) (t:T):
 t∈triadRow K k l ↔ ∃ p∈l, (-k-p).natAbs≤K ∧ t=(k,p,-k-p) := by
 simp only [triadRow,List.mem_filterMap]
 constructor
 · rintro ⟨p,hp,h⟩
   by_cases hh:(-k-p).natAbs≤K
   · simp [hh] at h
     exact ⟨p,hp,hh,h.symm⟩
   · simp [hh] at h
 · rintro ⟨p,hp,hh,rfl⟩
   exact ⟨p,hp,by simp [hh]⟩
theorem triad_row_nodup (K:Nat) (k:Int) (l:List Int) (h:l.Nodup):(triadRow K k l).Nodup := by
 induction l with
 |nil=>simp [triadRow]
 |cons x xs ih=>
   have hn:=List.nodup_cons.mp h
   have ht:=ih hn.2
   by_cases hx:(-k-x).natAbs≤K
   · have e:triadRow K k (x::xs)=(k,x,-k-x)::triadRow K k xs:=by simp [triadRow,hx]
     rw [e,List.nodup_cons]
     refine ⟨?_,ht⟩
     intro hm
     obtain ⟨p,hp,_,he⟩:=(triad_row_mem K k xs (k,x,-k-x)).mp hm
     have hh:x=p:=by exact congrArg (fun t:T=>t.2.1) he
     exact hn.1 (hh ▸ hp)
   · have e:triadRow K k (x::xs)=triadRow K k xs:=by simp [triadRow,hx]
     rw [e];exact ht
theorem triads_rows_nodup (K:Nat) (l:List Int) (h:l.Nodup):
 (l.flatMap (fun k=>triadRow K k (indices K))).Nodup := by
 induction l with
 |nil=>simp
 |cons k ks ih=>
   have hn:=List.nodup_cons.mp h
   have ht:=ih hn.2
   rw [List.flatMap_cons,List.nodup_append]
   refine ⟨triad_row_nodup _ _ _ (indices_nodup K),ht,?_⟩
   intro a ha b hb he
   obtain ⟨p,_,_,hap⟩:=(triad_row_mem K k (indices K) a).mp ha
   obtain ⟨q,hq,hbq⟩:=List.mem_flatMap.mp hb
   obtain ⟨r,_,_,hbr⟩:=(triad_row_mem K q (indices K) b).mp hbq
   have eq:k=q:=by
     rw [hap,hbr] at he
     exact congrArg (fun t:T=>t.1) he
   exact hn.1 (eq ▸ hq)
theorem triads_nodup (K:Nat):(triads K).Nodup :=
 triads_rows_nodup K (indices K) (indices_nodup K)
theorem triads_mem (K:Nat) (t:T):t∈triads K ↔
  (-(K:Int)≤t.1 ∧ t.1≤(K:Int)) ∧ (-(K:Int)≤t.2.1 ∧ t.2.1≤(K:Int)) ∧
  (-(K:Int)≤t.2.2 ∧ t.2.2≤(K:Int)) ∧ t.1+t.2.1+t.2.2=0 := by
 rcases t with ⟨k,p,q⟩
 change (k,p,q)∈(indices K).flatMap (fun x=>triadRow K x (indices K)) ↔
   (-(K:Int)≤k ∧ k≤(K:Int)) ∧ (-(K:Int)≤p ∧ p≤(K:Int)) ∧ (-(K:Int)≤q ∧ q≤(K:Int)) ∧ k+p+q=0
 rw [List.mem_flatMap]
 constructor
 · rintro ⟨x,hx,ht⟩
   obtain ⟨y,hy,hz,he⟩:=(triad_row_mem K x (indices K) (k,p,q)).mp ht
   have hk:k=x:=congrArg (fun t:T=>t.1) he
   have hp:p=y:=congrArg (fun t:T=>t.2.1) he
   have hq:q= -x-y:=congrArg (fun t:T=>t.2.2) he
   have hx':= (indices_mem K x).mp hx
   have hy':= (indices_mem K y).mp hy
   omega
 · intro h
   refine ⟨k,(indices_mem K k).mpr h.1,?_⟩
   apply (triad_row_mem K k (indices K) (k,p,q)).mpr
   refine ⟨p,(indices_mem K p).mpr h.2.1,?_,?_⟩
   · omega
   · have he:q= -k-p:=by omega
     simp [he]
theorem rotate_thrice (t:T):rotate (rotate (rotate t))=t := by rcases t with ⟨a,b,c⟩;rfl
theorem rotate_inj (a b:T) (h:rotate a=rotate b):a=b := by
 have e:=congrArg (fun t=>rotate (rotate t)) h
 rw [rotate_thrice,rotate_thrice] at e
 exact e
theorem rotate_nodup (l:List T) (h:l.Nodup):(l.map rotate).Nodup := by
 change List.Pairwise (fun a b:T=>a≠b) _
 rw [List.pairwise_map]
 apply List.Pairwise.imp (R := fun a b:T=>a≠b)
 · intro a b hab h'
   exact hab (rotate_inj _ _ h')
 · exact h
theorem rotate_mem (K:Nat) (t:T):rotate t∈triads K ↔ t∈triads K := by
 rcases t with ⟨k,p,q⟩
 rw [triads_mem,triads_mem]
 simp [rotate]
 omega
theorem triads_rotated_perm (K:Nat):(triads K).Perm ((triads K).map rotate) := by
 apply (List.perm_ext_iff_of_nodup (triads_nodup K) (rotate_nodup _ (triads_nodup K))).mpr
 intro t
 constructor
 · intro ht
   apply List.mem_map.mpr
   refine ⟨rotate (rotate t),?_,rotate_thrice t⟩
   exact (rotate_mem K _).mpr ((rotate_mem K _).mpr ht)
 · intro ht
   obtain ⟨t',h',rfl⟩:=List.mem_map.mp ht
   exact (rotate_mem K _).mpr h'
theorem all_triads_checked (K:Nat):triadCheck K=true := by
 have hp:=triads_rotated_perm K
 have hp2:=hp.trans (hp.map rotate)
 simp only [List.map_map,Function.comp_def] at hp2
 simp only [triadCheck,Bool.and_eq_true,List.isPerm_iff,List.all_eq_true,decide_eq_true_eq]
 refine ⟨⟨hp,hp2⟩,?_⟩
 intro t ht
 exact (triads_mem K t).mp ht |>.2.2.2
theorem nonlinear_energy_zero (c:Nat→C) (K:Nat):nonlinearEnergyReference c K=0 :=
 checked_nonlinear_energy_zero c K (all_triads_checked K)
def reindexedEnergyDerivative (m nu:Rat) (c:Nat→C) (K:Nat):Rat :=
 freqTotal (fun k=>inner (mode c K (-k))
   (rhs m nu (-k) (mode c K (-k)) (convolutionList c K (-k)))) (indices K)
def viscousLoss (nu:Rat) (c:Nat→C) (K:Nat):Rat :=
 freqTotal (fun k=>nu*(k:Rat)*(k:Rat)*normSq (mode c K k)) (indices K)
theorem freq_total_sub (f g:Int→Rat) (l:List Int):
 freqTotal (fun k=>f k-g k) l=freqTotal f l-freqTotal g l := by
 induction l with
 |nil=>simp [freqTotal] <;> grind
 |cons x xs ih=>simp [freqTotal,ih] <;> grind
theorem freq_total_nonneg (f:Int→Rat) (l:List Int) (h:∀ i∈l,0≤f i):
 0≤freqTotal f l := by
 induction l with
 |nil=>simp [freqTotal]
 |cons x xs ih=>
   have hx:=h x (by simp)
   have hh:=ih (by intro i hi;exact h i (by simp [hi]))
   simp [freqTotal];grind
theorem exact_energy_balance (m nu:Rat) (c:Nat→C) (K:Nat):
 reindexedEnergyDerivative m nu c K= -viscousLoss nu c K := by
 unfold reindexedEnergyDerivative viscousLoss
 have h:freqTotal (fun k=>inner (mode c K (-k)) (rhs m nu (-k) (mode c K (-k)) (convolutionList c K (-k)))) (indices K)=
 freqTotal (fun k=> -(k:Rat)/2*(mul (mode c K k) (convolutionList c K (-k))).im-
   nu*(k:Rat)*(k:Rat)*normSq (mode c K k)) (indices K):=by
   apply freq_total_congr
   intro k _
   rw [modal_energy_identity,mode_reflect,conj_involution,normSq_conj]
   grind
 rw [h,freq_total_sub]
 have h0:=nonlinear_energy_zero c K
 unfold nonlinearEnergyReference at h0
 rw [h0]
 grind
theorem exact_energy_nonincreasing (m nu:Rat) (c:Nat→C) (K:Nat) (h:0≤nu):
 reindexedEnergyDerivative m nu c K≤0 := by
 rw [exact_energy_balance]
 have hp:0≤viscousLoss nu c K:=by
   unfold viscousLoss
   apply freq_total_nonneg
   intro k _
   exact dissipation_nonnegative nu k (mode c K k) h
 grind
-- Actual four-stage RK reference; each stage reuses a real retained RHS.
def stepAdd (c d:Nat→C) (h:Rat):Nat→C:=fun i=>add (c i) (scale (d i) h)
def rk4 (F:(Nat→C)→Nat→C) (c:Nat→C) (h:Rat):Nat→C :=
 let a:=F c
 let b:=F (stepAdd c a (h/2))
 let d:=F (stepAdd c b (h/2))
 let e:=F (stepAdd c d h)
 fun i=>add (c i) (scale (add (add (a i) (scale (b i) 2)) (add (scale (d i) 2) (e i))) (h/6))
theorem rk4_zero_dt (F:(Nat→C)→Nat→C) (c:Nat→C) (i:Nat):rk4 F c 0 i=c i := by
 simp only [rk4]
 rw [show (0:Rat)/6=0 by grind,scale_zero,add_zero]
theorem rk4_preserve_mode (F:(Nat→C)→Nat→C) (c:Nat→C) (h:Rat) (i:Nat)
 (hz:∀ u,F u i=zero):rk4 F c h i=c i := by
 simp [rk4,hz,scale_of_zero,add_zero]
def scalarRK (l x h:Rat):Rat :=
 let a:=l*x
 let b:=l*(x+h*a/2)
 let d:=l*(x+h*b/2)
 let e:=l*(x+h*d)
 x+h*(a+2*b+2*d+e)/6
theorem rk4_linear_polynomial (l x h:Rat):
 scalarRK l x h=x*(1+h*l+(h*l)^2/2+(h*l)^3/6+(h*l)^4/24) := by
 simp [scalarRK];grind
theorem actual_rk4_linear_re (l h:Rat) (c:Nat→C) (i:Nat):
 (rk4 (fun u j=>scale (u j) l) c h i).re=scalarRK l (c i).re h := by
 simp [rk4,stepAdd,scale,add,scalarRK];grind
example:triadCheck 1=true := by decide +kernel
example:triadCheck 2=true := by decide +kernel
example:triadCheck 3=true := by decide +kernel
example:triadCheck 4=true := by decide +kernel
end MathKit.BurgersSpectral
