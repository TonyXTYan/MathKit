import Std
namespace MathKit.NumericalGP
open Lean.Grind
/- Exact rational algebraic reference corresponding to the bounded numerical
   factor/solve/Schur loops. Roots and transcendental kernel PSD, rounding,
   condition indicators, Gaussian normality are stated separately, not proved
   by this finite rational model. -/
def total (f : Nat→Rat) : Nat→Rat
 | 0=>0
 | n+1=>total f n+f n
theorem total_congr (f g:Nat→Rat) (n:Nat) (h:∀ i,i<n→f i=g i):total f n=total g n := by
 induction n with
 | zero=>rfl
 | succ n ih=>rw [total,total,ih (by intro i hi;exact h i (by omega)),h n (by omega)]
theorem total_add (f g:Nat→Rat) (n:Nat):total (fun i=>f i+g i) n=total f n+total g n := by
 induction n with
 | zero=>simp [total];grind
 | succ n ih=>simp only [total,ih];grind
theorem total_scale (a:Rat) (f:Nat→Rat) (n:Nat):total (fun i=>a*f i) n=a*total f n := by
 induction n with
 | zero=>simp [total]
 | succ n ih=>simp only [total,ih];grind
theorem total_sub (f g:Nat→Rat) (n:Nat):total (fun i=>f i-g i) n=total f n-total g n := by
 induction n with
 | zero=>simp [total];grind
 | succ n ih=>simp only [total,ih];grind
theorem total_nonneg (f:Nat→Rat) (n:Nat) (h:∀ i,i<n→0≤f i):0≤total f n := by
 induction n with
 | zero=>simp [total]
 | succ n ih=>
   have a:=ih (by intro i hi;exact h i (by omega))
   have b:=h n (by omega)
   simp only [total];grind
theorem total_zero_tail (f:Nat→Rat) (n k:Nat) (h:k≤n) (hz:∀ i,k≤i→i<n→f i=0):
    total f n=total f k := by
 induction n with
 | zero=>have e:k=0:=by omega
         subst k
         rfl
 | succ n ih=>
   by_cases e:k=n+1
   · subst k;rfl
   · have hkn:k≤n:=by omega
     rw [total,ih hkn (by intro i hi hj;exact hz i hi (by omega)),hz n hkn (by omega)]
     grind
theorem total_swap (F:Nat→Nat→Rat) (m n:Nat):
    total (fun i=>total (F i) n) m=total (fun j=>total (fun i=>F i j) m) n := by
 induction m with
 | zero=>
   simp only [total]
   induction n with
   | zero=>rfl
   | succ n ih=>rw [total,←ih];grind
 | succ m ih=>rw [total,ih,←total_add];rfl

def dot (a b:Nat→Rat) (n:Nat):Rat:=total (fun k=>a k*b k) n
def gram (F:Nat→Nat→Rat) (d i j:Nat):Rat:=dot (F i) (F j) d
def apply (A:Nat→Nat→Rat) (x:Nat→Rat) (n i:Nat):Rat:=dot (A i) x n
def quadratic (A:Nat→Nat→Rat) (x:Nat→Rat) (n:Nat):Rat:=dot x (apply A x n) n
theorem dot_symm (a b:Nat→Rat) (n:Nat):dot a b n=dot b a n := by
 unfold dot
 apply total_congr
 intro i _
 grind

theorem gram_symm (F:Nat→Nat→Rat) (d i j:Nat):gram F d i j=gram F d j i :=dot_symm _ _ _

theorem gram_quadratic (F:Nat→Nat→Rat) (x:Nat→Rat) (n d:Nat):
    quadratic (gram F d) x n =
    total (fun k=>(total (fun i=>x i*F i k) n)^2) d := by
 simp only [quadratic,apply,dot,gram]
 have a:=total_congr (fun i=>x i*total (fun j=>total (fun k=>F i k*F j k) d*x j) n)
   (fun i=>total (fun j=>total (fun k=>(x i*F i k)*(x j*F j k)) d) n) n (by
     intro i _
     have e:=total_congr (fun j=>total (fun k=>F i k*F j k) d*x j)
       (fun j=>x j*total (fun k=>F i k*F j k) d) n (by intro j _;grind)
     rw [e,←total_scale]
     apply total_congr
     intro j _
     rw [←total_scale,←total_scale]
     apply total_congr
     intro k _
     grind)
 rw [a]
 have b:=total_congr (fun i=>total (fun j=>total (fun k=>(x i*F i k)*(x j*F j k)) d) n)
   (fun i=>total (fun k=>total (fun j=>(x i*F i k)*(x j*F j k)) n) d) n (by intro i _;exact total_swap _ _ _)
 rw [b,total_swap]
 apply total_congr
 intro k _
 have e:=total_congr (fun i=>total (fun j=>(x i*F i k)*(x j*F j k)) n)
   (fun i=>(x i*F i k)*total (fun j=>x j*F j k) n) n (by intro i _;exact total_scale _ _ _)
 rw [e]
 have h:=total_congr (fun i=>x i*F i k*total (fun j=>x j*F j k) n)
   (fun i=>total (fun j=>x j*F j k) n*(x i*F i k)) n (by intro i _;grind)
 rw [h,total_scale]
 grind

theorem square_nonneg (a:Rat):0≤a*a := by
 by_cases h:0≤a
 · exact Rat.mul_nonneg h h
 · have hn:0≤ -a:=by grind
   have q:=Rat.mul_nonneg hn hn
   grind

theorem gram_psd (F:Nat→Nat→Rat) (x:Nat→Rat) (n d:Nat):0≤quadratic (gram F d) x n := by
 rw [gram_quadratic]
 apply total_nonneg
 intro i _
 have q:=square_nonneg (total (fun j=>x j*F j i) n)
 grind
-- The actual lower factor recurrence, with a positive chosen root for the diagonal.
def pivotResidual (A L:Nat→Nat→Rat) (i j:Nat):Rat := A i j-dot (L i) (L j) j
def offEntry (A L:Nat→Nat→Rat) (i j:Nat):Rat := pivotResidual A L i j/L j j
theorem off_entry_reconstruct (A L:Nat→Nat→Rat) (i j:Nat) (h:L j j≠0):
    dot (L i) (L j) j+offEntry A L i j*L j j=A i j := by
 unfold offEntry pivotResidual
 have q:=Rat.mul_inv_cancel (L j j) h
 grind
theorem diagonal_entry_reconstruct (A L:Nat→Nat→Rat) (i:Nat) (root:Rat)
    (h:root*root=pivotResidual A L i i):
    dot (L i) (L i) i+root*root=A i i := by
 unfold pivotResidual at h
 grind

def lowerFactorOK (A L:Nat→Nat→Rat) (n:Nat):Bool :=
 decide (∀ i j:Fin n,A i.val j.val=gram L n i.val j.val)
theorem lower_factor_checker (A L:Nat→Nat→Rat) (n:Nat):
    lowerFactorOK A L n=true↔∀ i j:Fin n,A i.val j.val=gram L n i.val j.val := by simp [lowerFactorOK]

theorem factor_psd (A L:Nat→Nat→Rat) (n:Nat) (h:∀ i j,i<n→j<n→A i j=gram L n i j) (x:Nat→Rat):
    0≤quadratic A x n := by
 have e:quadratic A x n=quadratic (gram L n) x n:=by
   unfold quadratic dot apply
   apply total_congr
   intro i hi
   congr 1
   apply total_congr
   intro j hj
   rw [h i j hi hj]
 rw [e]
 exact gram_psd _ _ _ _

def forwardEntry (L:Nat→Nat→Rat) (b x:Nat→Rat) (i:Nat):Rat :=
 (b i-dot (L i) x i)/L i i
theorem forward_entry_reconstruct (L:Nat→Nat→Rat) (b x:Nat→Rat) (i:Nat) (h:L i i≠0):
    dot (L i) x i+L i i*forwardEntry L b x i=b i := by
 unfold forwardEntry
 have q:=Rat.mul_inv_cancel (L i i) h
 grind

theorem forward_residual_zero (L:Nat→Nat→Rat) (b x:Nat→Rat) (n i:Nat) (hi:i<n)
    (hdiag:L i i≠0) (hstep:x i=forwardEntry L b x i)
    (hupper:∀ j,i<j→j<n→L i j=0):apply L x n i=b i := by
 unfold apply dot
 have e:=total_zero_tail (fun j=>L i j*x j) n (i+1) (by omega) (by
   intro j hj hn;rw [hupper j (by omega) hn];grind)
 rw [e,total,hstep]
 exact forward_entry_reconstruct L b x i hdiag

def posterior (B V:Nat→Nat→Rat) (n i j:Nat):Rat:=B i j-gram V n i j
theorem posterior_symmetric (B V:Nat→Nat→Rat) (n i j:Nat) (h:B i j=B j i):
    posterior B V n i j=posterior B V n j i := by unfold posterior;rw [h,gram_symm]
theorem posterior_diagonal_not_greater (B V:Nat→Nat→Rat) (n i:Nat):
    posterior B V n i i≤B i i := by
 unfold posterior gram dot
 have a:0≤total (fun j=>V i j*V i j) n:=by
   apply total_nonneg
   intro j _
   exact square_nonneg _
 grind
theorem quadratic_sub (B G:Nat→Nat→Rat) (x:Nat→Rat) (n:Nat):
    quadratic (fun i j=>B i j-G i j) x n=quadratic B x n-quadratic G x n := by
 unfold quadratic apply dot
 have h:=total_congr (fun i=>x i*total (fun j=>(B i j-G i j)*x j) n)
   (fun i=>x i*total (fun j=>B i j*x j) n-x i*total (fun j=>G i j*x j) n) n (by
   intro i _
   have q:=total_congr (fun j=>(B i j-G i j)*x j) (fun j=>B i j*x j-G i j*x j) n (by intro j _;grind)
   rw [q,total_sub];grind)
 rw [h,total_sub]

theorem posterior_psd (B V:Nat→Nat→Rat) (n m:Nat) (x:Nat→Rat)
    (h:total (fun k=>(total (fun i=>x i*V i k) m)^2) n≤quadratic B x m):
    0≤quadratic (posterior B V n) x m := by
 unfold posterior
 rw [quadratic_sub,gram_quadratic]
 grind

-- Congruence of the noisy joint block after the training triangular solve.
-- If [[I,V^T],[V,B]] is PSD, choose u=-V^T x to derive the Schur PSD
-- rather than assuming posterior PSD directly.
def projected (V:Nat→Nat→Rat) (x:Nat→Rat) (m k:Nat):Rat:=
  total (fun i=>x i*V i k) m
def conditionalBlock (B V:Nat→Nat→Rat) (n m:Nat) (u x:Nat→Rat):Rat:=
  total (fun k=>u k*u k+2*u k*projected V x m k) n+quadratic B x m

theorem block_implies_posterior_psd (B V:Nat→Nat→Rat) (n m:Nat) (x:Nat→Rat)
    (h:∀ u:Nat→Rat,0≤conditionalBlock B V n m u x):
    0≤quadratic (posterior B V n) x m := by
  have a:=h (fun k=> -projected V x m k)
  unfold conditionalBlock at a
  have e:=total_congr
    (fun k=> (-projected V x m k)*(-projected V x m k)+2*(-projected V x m k)*projected V x m k)
    (fun k=> -(projected V x m k)^2) n (by intro k _;grind)
  rw [e] at a
  have z:=total_congr (fun k=> -(projected V x m k)^2)
    (fun k=>(-1:Rat)*(projected V x m k)^2) n (by intro k _;grind)
  rw [z,total_scale] at a
  apply posterior_psd
  unfold projected at a
  grind

-- Exact supplied-coordinate factor draw and bilinear covariance moment.
def sample (L:Nat→Nat→Rat) (z:Nat→Rat) (n i:Nat):Rat:=dot (L i) z n
theorem total_zero (n:Nat):total (fun _=>0) n=0 := by
 induction n with
 | zero=>rfl
 | succ n ih=>rw [total,ih];grind

theorem onehot_total (k n:Nat) (a:Rat) (h:k<n):
    total (fun l=>if l=k then a else 0) n=a := by
 induction n with
 | zero=>omega
 | succ n ih=>
   rw [total]
   by_cases e:n=k
   · subst n
     have z:=total_congr (fun l=>if l=k then a else 0) (fun _=>0) k (by intro l hl;simp [show l≠k by omega])
     rw [z,total_zero];simp;grind
   · have q:=ih (by omega)
     rw [q];simp [e];grind

theorem sampling_covariance (L:Nat→Nat→Rat) (M:Nat→Nat→Rat) (n i j:Nat)
    (h:∀ k l,k<n→l<n→M k l=(if k=l then 1 else 0)):
    total (fun k=>total (fun l=>L i k*L j l*M k l) n) n=gram L n i j := by
 unfold gram dot
 apply total_congr
 intro k hk
 have e:=total_congr (fun l=>L i k*L j l*M k l) (fun l=>if l=k then L i k*L j k else 0) n (by
   intro l hl
   rw [h k l hk hl]
   by_cases he:k=l
   · subst l;simp
   · have ne:l≠k:=Ne.symm he
     simp [he,ne])
 rw [e]
 exact onehot_total k n _ hk

end MathKit.NumericalGP
