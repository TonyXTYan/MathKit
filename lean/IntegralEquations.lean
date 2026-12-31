import Std
namespace MathKit.IntegralEquations
open Lean.Grind
/- Exact bounded discrete integral-equation reference. Floating-point
   residuals and the continuum quadrature defect are distinct. -/
def total (f:Nat→Rat):Nat→Rat
 |0=>0
 |n+1=>total f n+f n
theorem total_congr (f g:Nat→Rat) (n:Nat) (h:∀ i,i<n→f i=g i):total f n=total g n := by
 induction n with
 |zero=>rfl
 |succ n ih=>rw [total,total,ih (by intro i hi;exact h i (by omega)),h n (by omega)]
theorem total_add (f g:Nat→Rat) (n:Nat):total (fun i=>f i+g i) n=total f n+total g n := by
 induction n with
 |zero=>simp [total] <;> grind
 |succ n ih=>simp only [total,ih];grind
theorem total_sub (f g:Nat→Rat) (n:Nat):total (fun i=>f i-g i) n=total f n-total g n := by
 induction n with
 |zero=>simp [total] <;> grind
 |succ n ih=>simp only [total,ih];grind
theorem total_scale (a:Rat) (f:Nat→Rat) (n:Nat):total (fun i=>a*f i) n=a*total f n := by
 induction n with
 |zero=>simp [total] <;> grind
 |succ n ih=>simp only [total,ih];grind
theorem total_zero (n:Nat):total (fun _=>0) n=0 := by
 induction n with
 |zero=>rfl
 |succ n ih=>simp [total,ih] <;> grind
theorem total_le (f g:Nat→Rat) (n:Nat) (h:∀ i,i<n→f i≤g i):total f n≤total g n := by
 induction n with
 |zero=>simp [total]
 |succ n ih=>
   have a:=ih (by intro i hi;exact h i (by omega))
   have b:=h n (by omega)
   simp only [total];grind
theorem total_nonneg (f:Nat→Rat) (n:Nat) (h:∀ i,i<n→0≤f i):0≤total f n := by
 have h0:=total_le (fun _=>0) f n h
 rw [total_zero] at h0
 exact h0
theorem abs_nonneg (a:Rat):0≤a.abs := by unfold Rat.abs;split <;> grind
theorem abs_dominates (a:Rat):a≤a.abs ∧ -a≤a.abs := by unfold Rat.abs;split <;> grind
theorem abs_triangle (a b:Rat):(a+b).abs≤a.abs+b.abs := by
 have h:=abs_dominates a
 have g:=abs_dominates b
 unfold Rat.abs at ⊢
 split <;> grind
theorem abs_neg (a:Rat):(-a).abs=a.abs := by unfold Rat.abs;split <;> split <;> grind
theorem abs_product (x y:Rat):(x*y).abs=x.abs*y.abs := by
 by_cases hx:0≤x <;> by_cases hy:0≤y
 · rw [Rat.abs_of_nonneg hx,Rat.abs_of_nonneg hy,Rat.abs_of_nonneg (Rat.mul_nonneg hx hy)]
 · rw [Rat.abs_of_nonneg hx,Rat.abs_of_nonpos (by grind : y≤0)]
   have h:=Rat.mul_nonneg hx (show 0≤ -y by grind)
   rw [Rat.abs_of_nonpos (by grind : x*y≤0)]
   grind
 · rw [Rat.abs_of_nonpos (by grind : x≤0),Rat.abs_of_nonneg hy]
   have h:=Rat.mul_nonneg (show 0≤ -x by grind) hy
   rw [Rat.abs_of_nonpos (by grind : x*y≤0)]
   grind
 · rw [Rat.abs_of_nonpos (by grind : x≤0),Rat.abs_of_nonpos (by grind : y≤0)]
   have h:=Rat.mul_nonneg (show 0≤ -x by grind) (show 0≤ -y by grind)
   rw [Rat.abs_of_nonneg (by grind : 0≤x*y)]
   grind
theorem abs_total (f:Nat→Rat) (n:Nat):(total f n).abs≤total (fun i=>(f i).abs) n := by
 induction n with
 |zero=>simp [total,Rat.abs]
 |succ n ih=>
   rw [total,total]
   have h:=abs_triangle (total f n) (f n)
   grind
def maxAbs (u:Nat→Rat):Nat→Rat
 |0=>0
 |n+1=>max (maxAbs u n) (u n).abs
theorem max_abs_nonneg (u:Nat→Rat) (n:Nat):0≤maxAbs u n := by
 induction n with
 |zero=>simp [maxAbs]
 |succ n ih=>simp [maxAbs];grind
theorem component_le_max (u:Nat→Rat) (n i:Nat) (h:i<n):(u i).abs≤maxAbs u n := by
 induction n with
 |zero=>omega
 |succ n ih=>
   by_cases hi:i=n
   · subst i
     simp [maxAbs];grind
   · have h':i<n:=by omega
     have hh:=ih h'
     simp [maxAbs];grind
theorem max_abs_bound (u:Nat→Rat) (n:Nat) (b:Rat) (hb:0≤b) (h:∀ i,i<n→(u i).abs≤b):maxAbs u n≤b := by
 induction n with
 |zero=>simp [maxAbs];exact hb
 |succ n ih=>
   have a:=ih (by intro i hi;exact h i (by omega))
   have c:=h n (by omega)
   simp [maxAbs];grind
-- Actual composite trapezoid numerator and common denominator.
def weightNumerator (N i j:Nat) (causal:Bool):Rat :=
 if causal && (i==0 || j>i) then 0
 else if j>N then 0
 else if j==0 || j==(if causal then i else N) then 1 else 2
def weighted (K:Nat→Nat→Rat) (T lam:Rat) (N:Nat) (causal:Bool) (i j:Nat):Rat :=
 lam*T*K i j*weightNumerator N i j causal/(2*(N:Rat))
def matrix (B:Nat→Nat→Rat) (i j:Nat):Rat :=
 (if i=j then 1 else 0)-B i j
def apply (B:Nat→Nat→Rat) (u:Nat→Rat) (n i:Nat):Rat :=
 total (fun j=>B i j*u j) n
def residual (B:Nat→Nat→Rat) (f u:Nat→Rat) (n i:Nat):Rat :=
 u i-f i-apply B u n i
def fixedPoint (B:Nat→Nat→Rat) (f u:Nat→Rat) (n i:Nat):Rat :=
 f i+apply B u n i
def weakIterate (B:Nat→Nat→Rat) (f:Nat→Rat) (n:Nat):Nat→Nat→Rat
 |0=>f
 |k+1=>fixedPoint B f (weakIterate B f n k) n
theorem causal_zero_row (K:Nat→Nat→Rat) (T lam:Rat) (N j:Nat):weighted K T lam N true 0 j=0 := by
 simp [weighted,weightNumerator];grind
theorem causal_upper_zero (K:Nat→Nat→Rat) (T lam:Rat) (N i j:Nat) (h:i<j):
 weighted K T lam N true i j=0 := by
 simp [weighted,weightNumerator,h];grind
theorem fredholm_end_weight (K:Nat→Nat→Rat) (T lam:Rat) (N i:Nat):
 weighted K T lam N false i 0=lam*T*K i 0/(2*(N:Rat)) := by simp [weighted,weightNumerator] <;> grind
theorem causal_diag_weight (K:Nat→Nat→Rat) (T lam:Rat) (N i:Nat) (h:0<i) (hi:i≤N):
 weighted K T lam N true i i=lam*T*K i i/(2*(N:Rat)) := by
 simp [weighted,weightNumerator,show i≠0 by omega,show ¬i>N by omega] <;> grind
theorem apply_sub (B:Nat→Nat→Rat) (u v:Nat→Rat) (n i:Nat):
 apply B (fun j=>u j-v j) n i=apply B u n i-apply B v n i := by
 unfold apply
 have h:=total_congr (fun j=>B i j*(u j-v j)) (fun j=>B i j*u j-B i j*v j) n (by intro j _;grind)
 rw [h,total_sub]
theorem total_delta (u:Nat→Rat) (n i:Nat) (hi:i<n):total (fun j=>if j=i then u j else 0) n=u i := by
 induction n with
 |zero=>omega
 |succ n ih=>
   by_cases h:i=n
   · subst i
     have z:total (fun j=>if j=n then u j else 0) n=0:=by
       rw [total_congr (fun j=>if j=n then u j else 0) (fun _=>0) n (by intro j hj; simp [show j≠n by omega]),total_zero]
     simp [total,z] <;> grind
   · have hi':i<n:=by omega
     simp [total,ih hi',show n≠i by omega] <;> grind
theorem matrix_action (B:Nat→Nat→Rat) (u:Nat→Rat) (n i:Nat) (hi:i<n):
 apply (matrix B) u n i=u i-apply B u n i := by
 unfold apply matrix
 have h:=total_congr (fun j=>((if i=j then 1 else 0)-B i j)*u j)
  (fun j=>(if j=i then u j else 0)-B i j*u j) n (by intro j _;by_cases e:i=j <;> simp [e,eq_comm] <;> grind)
 rw [h,total_sub,total_delta u n i hi]
def residualCheck (B:Nat→Nat→Rat) (f u:Nat→Rat) (n:Nat):Bool :=
 decide (∀ i:Fin n,residual B f u n i.val=0)
theorem residual_checker_sound (B:Nat→Nat→Rat) (f u:Nat→Rat) (n:Nat):
 residualCheck B f u n=true ↔ ∀ i:Fin n,residual B f u n i.val=0 := by simp [residualCheck]
theorem residual_equation (B:Nat→Nat→Rat) (f u:Nat→Rat) (n i:Nat) (hi:i<n):
 residual B f u n i=0 ↔ apply (matrix B) u n i=f i := by
 rw [matrix_action B u n i hi]
 unfold residual
 grind
-- Exact discrete row contraction, not a bound for unsampled kernels.
def rowAbs (B:Nat→Nat→Rat) (n i:Nat):Rat :=
 total (fun j=>(B i j).abs) n
theorem apply_bound (B:Nat→Nat→Rat) (u:Nat→Rat) (n i:Nat) (q:Rat)
 (h:rowAbs B n i≤q): (apply B u n i).abs≤q*maxAbs u n := by
 have h0:=abs_total (fun j=>B i j*u j) n
 have h1:=total_le (fun j=>(B i j*u j).abs) (fun j=>maxAbs u n*(B i j).abs) n (by
   intro j hj
   rw [abs_product]
   have hl:=component_le_max u n j hj
   have hm:=Rat.mul_nonneg (abs_nonneg (B i j)) (show 0≤maxAbs u n-(u j).abs by grind)
   grind)
 rw [total_scale] at h1
 have hm:=Rat.mul_nonneg (max_abs_nonneg u n) (show 0≤q-rowAbs B n i by grind)
 unfold apply
 unfold rowAbs at hm
 grind
theorem residual_difference (B:Nat→Nat→Rat) (f u v:Nat→Rat) (n i:Nat):
 u i-v i=apply B (fun j=>u j-v j) n i+residual B f u n i-residual B f v n i := by
 simp [residual,apply_sub];grind
theorem discrete_error_bound (B:Nat→Nat→Rat) (f u v:Nat→Rat) (n:Nat) (q r d:Rat)
 (hq:0≤q) (hr:0≤r) (hd:0≤d)
 (hB:∀ i,i<n→rowAbs B n i≤q)
 (hU:∀ i,i<n→(residual B f u n i).abs≤r)
 (hV:∀ i,i<n→(residual B f v n i).abs≤d):
 (1-q)*maxAbs (fun j=>u j-v j) n≤r+d := by
 let e:=fun j=>u j-v j
 have hn:=max_abs_nonneg e n
 have hl:∀ i,i<n→(e i).abs≤q*maxAbs e n+r+d:=by
   intro i hi
   have he:=residual_difference B f u v n i
   have ha:=apply_bound B e n i q (hB i hi)
   have hu:=hU i hi
   have hv:=hV i hi
   have h1:=abs_triangle (apply B e n i+residual B f u n i) (-residual B f v n i)
   have h2:=abs_triangle (apply B e n i) (residual B f u n i)
   rw [abs_neg] at h1
   unfold e at *
   have ee:u i-v i=apply B (fun j=>u j-v j) n i+residual B f u n i+(-residual B f v n i):=by grind
   rw [ee]
   grind
 have hm:=Rat.mul_nonneg hq hn
 have hb:=max_abs_bound e n (q*maxAbs e n+r+d) (by grind) hl
 grind
theorem discrete_error_div (B:Nat→Nat→Rat) (f u v:Nat→Rat) (n:Nat) (q r d:Rat)
 (hq:0≤q) (hlt:q<1) (hr:0≤r) (hd:0≤d)
 (hB:∀ i,i<n→rowAbs B n i≤q)
 (hU:∀ i,i<n→(residual B f u n i).abs≤r)
 (hV:∀ i,i<n→(residual B f v n i).abs≤d):
 maxAbs (fun j=>u j-v j) n≤(r+d)/(1-q) := by
 have h:=discrete_error_bound B f u v n q r d hq hr hd hB hU hV
 by_cases hp:maxAbs (fun j=>u j-v j) n≤(r+d)/(1-q)
 · exact hp
 · have hz:1-q≠0:=by grind
   have hc:=OrderedRing.mul_pos (show 0<1-q by grind) (show 0<maxAbs (fun j=>u j-v j) n-(r+d)/(1-q) by grind)
   have e:(1-q)*(maxAbs (fun j=>u j-v j) n-(r+d)/(1-q))=(1-q)*maxAbs (fun j=>u j-v j) n-(r+d):=by grind
   rw [e] at hc
   grind
theorem normalized_abs_row (num:Nat→Nat→Rat) (den:Rat) (n i:Nat) (hden:0<den):
 rowAbs (fun i j=>num i j/den) n i=rowAbs num n i/den := by
 unfold rowAbs
 have h0:0≤1/den:=by
   by_cases hp:0≤1/den
   · exact hp
   · have h:=Rat.mul_nonneg (show 0≤den by grind) (show 0≤ -(1/den) by grind)
     grind
 have h:=total_congr (fun j=>(num i j/den).abs) (fun j=>(1/den)*(num i j).abs) n (by
   intro j _
   have e:num i j/den=(1/den)*num i j:=by grind
   rw [e,abs_product,Rat.abs_of_nonneg h0])
 rw [h,total_scale]
 grind
theorem weak_gate_sound (num:Nat→Nat→Rat) (den:Rat) (n i:Nat) (hden:0<den)
 (h:rowAbs num n i≤den/(2:Rat)^32):
 rowAbs (fun i j=>num i j/den) n i≤1/(2:Rat)^32 := by
 rw [normalized_abs_row _ _ _ _ hden]
 by_cases hp:rowAbs num n i/den≤1/(2:Rat)^32
 · exact hp
 · have hz:=OrderedRing.mul_pos hden (show 0<rowAbs num n i/den-1/(2:Rat)^32 by grind)
   have e:den*(rowAbs num n i/den-1/(2:Rat)^32)=rowAbs num n i-den/(2:Rat)^32:=by grind
   rw [e] at hz
   grind
theorem contraction_unique (B:Nat→Nat→Rat) (f u v:Nat→Rat) (n:Nat) (q:Rat)
 (hq:0≤q) (hlt:q<1) (hB:∀ i,i<n→rowAbs B n i≤q)
 (hU:∀ i,i<n→residual B f u n i=0) (hV:∀ i,i<n→residual B f v n i=0) :
 ∀ i,i<n→u i=v i := by
 intro i hi
 have h:=discrete_error_bound B f u v n q 0 0 hq (by grind) (by grind) hB
  (by intro j hj; rw [hU j hj];simp [Rat.abs])
  (by intro j hj; rw [hV j hj];simp [Rat.abs])
 have h1:=max_abs_nonneg (fun j=>u j-v j) n
 have h2:=component_le_max (fun j=>u j-v j) n i hi
 have h3:=abs_dominates (u i-v i)
 by_cases hzero:maxAbs (fun j=>u j-v j) n=0
 · grind
 · have hp:=OrderedRing.mul_pos (show 0<1-q by grind) (show 0<maxAbs (fun j=>u j-v j) n by grind)
   grind
theorem fixed_point_contraction (B:Nat→Nat→Rat) (f u v:Nat→Rat) (n:Nat) (q:Rat)
 (hq:0≤q) (hB:∀ i,i<n→rowAbs B n i≤q):
 maxAbs (fun i=>fixedPoint B f u n i-fixedPoint B f v n i) n≤q*maxAbs (fun i=>u i-v i) n := by
 have hp:=Rat.mul_nonneg hq (max_abs_nonneg (fun i=>u i-v i) n)
 apply max_abs_bound _ _ _ hp
 intro i hi
 have h:=apply_bound B (fun j=>u j-v j) n i q (hB i hi)
 rw [apply_sub] at h
 have e:fixedPoint B f u n i-fixedPoint B f v n i=apply B u n i-apply B v n i:=by simp [fixedPoint];grind
 rw [e]
 exact h
theorem weak_iterate_error (B:Nat→Nat→Rat) (f v:Nat→Rat) (n k:Nat) (q:Rat)
 (hq:0≤q) (hB:∀ i,i<n→rowAbs B n i≤q) (hv:∀ i,fixedPoint B f v n i=v i):
 maxAbs (fun i=>weakIterate B f n k i-v i) n≤q^k*maxAbs (fun i=>f i-v i) n := by
 induction k with
 |zero=>simp [weakIterate] <;> grind
 |succ k ih=>
   have h:=fixed_point_contraction B f (weakIterate B f n k) v n q hq hB
   have he:(fun i=>fixedPoint B f (weakIterate B f n k) n i-fixedPoint B f v n i)=
      (fun i=>weakIterate B f n (k+1) i-v i):=by funext i;rw [hv];rfl
   rw [he] at h
   have hp:=Rat.mul_nonneg hq (show 0≤q^k*maxAbs (fun i=>f i-v i) n-maxAbs (fun i=>weakIterate B f n k i-v i) n by grind)
   rw [Rat.pow_succ]
   grind
-- Exact guarded causal recursion over the prefix, as in endpoint-implicit
-- Volterra; no division by a zero diagonal.
def triangularSolve (A:Nat→Nat→Rat) (f:Nat→Rat):Nat→Option (Nat→Rat)
 |0=>some (fun _=>0)
 |n+1=>do
   let u←triangularSolve A f n
   if A n n=0 then none else
     let v:=(f n-total (fun j=>A n j*u j) n)/A n n
     some (fun i=>if i=n then v else u i)
theorem triangular_sound (A:Nat→Nat→Rat) (f:Nat→Rat) (n:Nat) (u:Nat→Rat)
 (h:triangularSolve A f n=some u):∀ i,i<n→apply A u (i+1) i=f i := by
 induction n generalizing u with
 |zero=>intro i hi;omega
 |succ n ih=>
   unfold triangularSolve at h
   cases hp:triangularSolve A f n with
   |none=>simp [hp] at h
   |some prev=>
     simp only [hp] at h
     split at h
     · contradiction
     · rename_i hd
       have hu:=Option.some.inj h
       subst u
       intro i hi
       by_cases e:i=n
       · subst i
         unfold apply
         rw [total]
         have he:=total_congr
           (fun j=>A n j*(if j=n then (f n-total (fun j=>A n j*prev j) n)/A n n else prev j))
           (fun j=>A n j*prev j) n (by intro j hj;simp [show j≠n by omega])
         rw [he]
         grind
       · have hi':i<n:=by omega
         have hv:=ih prev hp i hi'
         unfold apply at *
         have he:=total_congr
           (fun j=>A i j*(if j=n then (f n-total (fun j=>A n j*prev j) n)/A n n else prev j))
           (fun j=>A i j*prev j) (i+1) (by intro j hj;simp [show j≠n by omega])
         rw [he,hv]
theorem triangular_unique (A:Nat→Nat→Rat) (f u v:Nat→Rat) (n:Nat)
 (hd:∀ i,i<n→A i i≠0)
 (hu:∀ i,i<n→apply A u (i+1) i=f i)
 (hv:∀ i,i<n→apply A v (i+1) i=f i):∀ i,i<n→u i=v i := by
 intro i hi
 induction i using Nat.strongRecOn with
 |ind i ih=>
   have h1:=hu i hi
   have h2:=hv i hi
   have h3:=hd i hi
   unfold apply at h1 h2
   rw [total] at h1 h2
   have e:=total_congr (fun j=>A i j*u j) (fun j=>A i j*v j) i (by intro j hj;rw [ih j hj (by omega)])
   rw [e] at h1
   grind
-- Exact conditional rowwise inverse-norm recurrence used by causal solver.
def boundMatrix (A:Nat→Nat→Rat) (i j:Nat):Rat :=
 if i=j then (A i i).abs else -(A i j).abs
def inverseBound (A:Nat→Nat→Rat) (n:Nat):Option (Nat→Rat) :=
 triangularSolve (boundMatrix A) (fun _=>1) n
theorem inverse_bound_recurrence (A:Nat→Nat→Rat) (n:Nat) (b:Nat→Rat)
 (h:inverseBound A n=some b):∀ i,i<n→(A i i).abs*b i=1+total (fun j=>(A i j).abs*b j) i := by
 intro i hi
 have h1:=triangular_sound (boundMatrix A) (fun _=>1) n b h i hi
 unfold apply at h1
 rw [total] at h1
 have he:=total_congr (fun j=>boundMatrix A i j*b j) (fun j=> -((A i j).abs*b j)) i (by
   intro j hj
   simp [boundMatrix,show i≠j by omega]
   grind)
 rw [he] at h1
 have hs:=total_congr (fun j=> -((A i j).abs*b j)) (fun j=>(-1)*(A i j).abs*b j) i (by intro j _;grind)
 rw [hs] at h1
 have hh:=total_congr (fun j=>(-1)*(A i j).abs*b j) (fun j=>(-1)*((A i j).abs*b j)) i (by intro j _;grind)
 rw [hh,total_scale] at h1
 simp [boundMatrix] at h1
 grind
theorem triangular_defect_bound (A:Nat→Nat→Rat) (e b:Nat→Rat) (n:Nat) (r:Rat)
 (_hr:0≤r) (hd:∀ i,i<n→0<(A i i).abs)
 (hb:∀ i,i<n→(A i i).abs*b i=1+total (fun j=>(A i j).abs*b j) i)
 (he:∀ i,i<n→(apply A e (i+1) i).abs≤r):
 ∀ i,i<n→(e i).abs≤r*b i := by
 intro i hi
 induction i using Nat.strongRecOn with
 |ind i ih=>
   have hp:=hd i hi
   have hb':=hb i hi
   have he':=he i hi
   have hsum:=total_le (fun j=>(A i j*e j).abs) (fun j=>r*((A i j).abs*b j)) i (by
     intro j hj
     rw [abs_product]
     have hh:=ih j hj (by omega)
     have hm:=Rat.mul_nonneg (abs_nonneg (A i j)) (show 0≤r*b j-(e j).abs by grind)
     grind)
   rw [total_scale] at hsum
   have hab:=abs_total (fun j=>A i j*e j) i
   have htri:=abs_triangle (apply A e (i+1) i) (-total (fun j=>A i j*e j) i)
   rw [abs_neg] at htri
   have hrow:apply A e (i+1) i-total (fun j=>A i j*e j) i=A i i*e i:=by
     simp [apply,total];grind
   have hrow':apply A e (i+1) i+(-total (fun j=>A i j*e j) i)=A i i*e i:=by grind
   rw [hrow',abs_product] at htri
   by_cases h:(e i).abs≤r*b i
   · exact h
   · have hm:=OrderedRing.mul_pos hp (show 0<(e i).abs-r*b i by grind)
     have e1:(A i i).abs*((e i).abs-r*b i)=(A i i).abs*(e i).abs-r*((A i i).abs*b i):=by grind
     rw [e1,hb'] at hm
     have e2:r*(1+total (fun j=>(A i j).abs*b j) i)=r+r*total (fun j=>(A i j).abs*b j) i:=by grind
     rw [e2] at hm
     grind
-- Actual uniform trapezoid reference as cell sum; equivalent endpoint
-- half weighting, exact affine integration and quadratic defect.
def trapCells (f:Nat→Rat) (h:Rat) (n:Nat):Rat :=
 total (fun i=>h*(f i+f (i+1))/2) n
theorem composite_weights (f:Nat→Rat) (h:Rat) (n:Nat):
 trapCells f h (n+1)=h*(f 0/2+total (fun i=>f (i+1)) n+f (n+1)/2) := by
 induction n with
 |zero=>simp [trapCells,total] <;> grind
 |succ n ih=>
   unfold trapCells at *
   rw [total,ih,total]
   grind
def poly (a b c x:Rat):Rat:=a+b*x+c*x*x
def primitive (a b c x:Rat):Rat:=a*x+b*x*x/2+c*x*x*x/3
theorem trap_quadratic_cell (a b c x h:Rat):
 h*(poly a b c x+poly a b c (x+h))/2-
 (primitive a b c (x+h)-primitive a b c x)=c*h*h*h/6 := by
 simp [poly,primitive];grind
theorem trap_quadratic_composite (a b c h:Rat) (n:Nat):
 trapCells (fun i=>poly a b c ((i:Rat)*h)) h n-
 (primitive a b c ((n:Rat)*h)-primitive a b c 0)=(n:Rat)*c*h*h*h/6 := by
 induction n with
 |zero=>simp [trapCells,total,primitive] <;> grind
 |succ n ih=>
   unfold trapCells at *
   rw [total]
   have hc:=trap_quadratic_cell a b c ((n:Rat)*h) h
   simp [poly,primitive] at *
   grind
theorem affine_trapezoid_exact (a b h:Rat) (n:Nat):
 trapCells (fun i=>poly a b 0 ((i:Rat)*h)) h n=primitive a b 0 ((n:Rat)*h)-primitive a b 0 0 := by
 have e:=trap_quadratic_composite a b 0 h n
 grind
-- Worked exact runtime-size references.
example : residualCheck (weighted (fun _ _=>1) 1 (1/2) 2 false) (fun _=>1) (fun _=>2) 3=true := by decide +kernel
example : (triangularSolve (matrix (weighted (fun _ _=>1) 1 (1/2) 2 true)) (fun _=>1) 3).map (fun u=>u 2)=some (81/49) := by decide +kernel
example : (triangularSolve (fun _ _=>0) (fun _=>1) 3).isNone=true := by decide +kernel
example : trapCells (fun i=>(i:Rat)*(i:Rat)/4) (1/2) 2=3/8 := by decide +kernel
end MathKit.IntegralEquations
