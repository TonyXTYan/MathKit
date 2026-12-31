import Std
namespace MathKit.ChebyshevGreen
open Lean.Grind
/- Exact finite algebraic reference for the actual differentiation matrix and
   Dirichlet collocation. Trigonometric Chebyshev node generation and floating
   error are not proved by this rational model. -/
def total (f:Nat→Rat) : Nat→Rat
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
theorem total_sub (f g:Nat→Rat) (n:Nat):total (fun i=>f i-g i) n=total f n-total g n := by
 induction n with
 | zero=>simp [total];grind
 | succ n ih=>simp only [total,ih];grind
theorem total_scale (a:Rat) (f:Nat→Rat) (n:Nat):total (fun i=>a*f i) n=a*total f n := by
 induction n with
 | zero=>simp [total]
 | succ n ih=>simp only [total,ih];grind
theorem total_swap (F:Nat→Nat→Rat) (m n:Nat):
    total (fun i=>total (F i) n) m=total (fun j=>total (fun i=>F i j) m) n := by
 induction m with
 | zero=>
   simp only [total]
   induction n with
   | zero=>rfl
   | succ n ih=>rw [total,←ih];grind
 | succ m ih=>rw [total,ih,←total_add];rfl

def applyMatrix (D:Nat→Nat→Rat) (v:Nat→Rat) (n i:Nat):Rat :=
  total (fun j=>D i j*v j) n
def differenceApply (D:Nat→Nat→Rat) (v:Nat→Rat) (n i:Nat):Rat :=
  total (fun j=>D i j*(v j-v i)) n

theorem constant_row_annihilation (D:Nat→Nat→Rat) (n i:Nat) (c:Rat)
    (h:total (D i) n=0):applyMatrix D (fun _=>c) n i=0 := by
 unfold applyMatrix
 have e:=total_congr (fun j=>D i j*c) (fun j=>c*D i j) n (by intro j _;grind)
 rw [e,total_scale,h];grind

theorem difference_form (D:Nat→Nat→Rat) (v:Nat→Rat) (n i:Nat)
    (h:total (D i) n=0):differenceApply D v n i=applyMatrix D v n i := by
 unfold differenceApply applyMatrix
 have e:=total_congr (fun j=>D i j*(v j-v i))
   (fun j=>D i j*v j-v i*D i j) n (by intro j _;grind)
 rw [e,total_sub,total_scale,h];grind

-- Exact polynomial derivative reference and executable finite monomial
-- checker for an arbitrary array of distinct representable rational nodes.
def monomial (x:Rat) (k:Nat):Rat:=x^k
def monomialD (x:Rat) (k:Nat):Rat:=if k=0 then 0 else (k:Rat)*x^(k-1)
def monomialD2 (x:Rat) (k:Nat):Rat:=if k<2 then 0 else (k:Rat)*(k-1:Nat)*x^(k-2)
def polynomial (c:Nat→Rat) (n:Nat) (x:Rat):Rat:=total (fun k=>c k*monomial x k) n
def polynomialD (c:Nat→Rat) (n:Nat) (x:Rat):Rat:=total (fun k=>c k*monomialD x k) n
def polynomialD2 (c:Nat→Rat) (n:Nat) (x:Rat):Rat:=total (fun k=>c k*monomialD2 x k) n

def monomialCheck (D:Nat→Nat→Rat) (x:Nat→Rat) (n:Nat) (order:Nat):Bool:=
 decide (∀ i k:Fin n,applyMatrix D (fun j=>monomial (x j) k.val) n i.val=
   (if order=1 then monomialD (x i.val) k.val else monomialD2 (x i.val) k.val))

theorem monomial_checker_sound (D:Nat→Nat→Rat) (x:Nat→Rat) (n order:Nat):
    monomialCheck D x n order=true ↔
    ∀ i k:Fin n,applyMatrix D (fun j=>monomial (x j) k.val) n i.val=
      (if order=1 then monomialD (x i.val) k.val else monomialD2 (x i.val) k.val) := by
 simp [monomialCheck]

theorem apply_polynomial_reference (D:Nat→Nat→Rat) (c x:Nat→Rat) (n i:Nat):
    applyMatrix D (fun j=>polynomial c n (x j)) n i=
    total (fun k=>c k*applyMatrix D (fun j=>monomial (x j) k) n i) n := by
 simp only [applyMatrix,polynomial]
 have h:=total_congr (fun j=>D i j*total (fun k=>c k*monomial (x j) k) n)
   (fun j=>total (fun k=>c k*(D i j*monomial (x j) k)) n) n (by
     intro j _
     rw [←total_scale]
     apply total_congr
     intro k _
     grind)
 rw [h,total_swap]
 apply total_congr
 intro k _
 exact total_scale _ _ _

theorem checked_first_derivative (D:Nat→Nat→Rat) (c x:Nat→Rat) (n i:Nat) (hi:i<n)
    (h:monomialCheck D x n 1=true):
    applyMatrix D (fun j=>polynomial c n (x j)) n i=polynomialD c n (x i) := by
 rw [apply_polynomial_reference]
 unfold polynomialD
 apply total_congr
 intro k hk
 have e:=(monomial_checker_sound D x n 1).mp h ⟨i,hi⟩ ⟨k,hk⟩
 simp at e
 rw [e]

theorem checked_second_derivative (D:Nat→Nat→Rat) (c x:Nat→Rat) (n i:Nat) (hi:i<n)
    (h:monomialCheck D x n 2=true):
    applyMatrix D (fun j=>polynomial c n (x j)) n i=polynomialD2 c n (x i) := by
 rw [apply_polynomial_reference]
 unfold polynomialD2
 apply total_congr
 intro k hk
 have e:=(monomial_checker_sound D x n 2).mp h ⟨i,hi⟩ ⟨k,hk⟩
 simp at e
 rw [e]

-- Actual row-form first derivative and second derivative recurrence.
def barycentricEntry (w x:Nat→Rat) (i j:Nat):Rat:=w j/(w i*(x i-x j))
theorem barycentric_entry_identity (w x:Nat→Rat) (i j:Nat)
    (hw:w i≠0) (hx:x i≠x j):
    barycentricEntry w x i j*w i*(x i-x j)=w j := by
 unfold barycentricEntry
 have h:x i-x j≠0:=by grind
 have hn:w i*(x i-x j)≠0:=by grind
 have q:=Rat.mul_inv_cancel (w i*(x i-x j)) hn
 grind

def secondEntry (D:Nat→Nat→Rat) (x:Nat→Rat) (i j:Nat):Rat:=
  2*D i j*(D i i-1/(x i-x j))
theorem second_entry_identity (D:Nat→Nat→Rat) (x:Nat→Rat) (i j:Nat) (h:x i≠x j):
    (x i-x j)*secondEntry D x i j=2*D i j*((x i-x j)*D i i-1) := by
 unfold secondEntry
 have hn:x i-x j≠0:=by grind
 have inv:=Rat.mul_inv_cancel (x i-x j) hn
 grind

-- Actual affine lift and homogeneous correction equation.
def lift (x left right:Rat):Rat:=(left+right)/2+(right-left)*x/2
theorem lift_left (l r:Rat):lift (-1) l r=l := by unfold lift;grind
theorem lift_right (l r:Rat):lift 1 l r=r := by unfold lift;grind
theorem affine_annihilated (D:Nat→Nat→Rat) (x:Nat→Rat) (n i:Nat) (l r:Rat)
    (hc:total (D i) n=0) (hl:applyMatrix D x n i=0):
    applyMatrix D (fun j=>lift (x j) l r) n i=0 := by
 unfold applyMatrix lift at *
 have e:=total_congr (fun j=>D i j*((l+r)/2+(r-l)*x j/2))
   (fun j=>((l+r)/2)*D i j+((r-l)/2)*(D i j*x j)) n (by intro j _;grind)
 rw [e,total_add,total_scale,total_scale,hc,hl];grind

theorem apply_add (D:Nat→Nat→Rat) (u v:Nat→Rat) (n i:Nat):
    applyMatrix D (fun j=>u j+v j) n i=applyMatrix D u n i+applyMatrix D v n i := by
 unfold applyMatrix
 have e:=total_congr (fun j=>D i j*(u j+v j)) (fun j=>D i j*u j+D i j*v j) n (by intro j _;grind)
 rw [e,total_add]
def operator (D:Nat→Nat→Rat) (u:Nat→Rat) (n i:Nat) (k2:Rat):Rat:=
  -applyMatrix D u n i+k2*u i
theorem lifted_residual (D:Nat→Nat→Rat) (x v:Nat→Rat) (n i:Nat) (l r k2 f:Rat)
    (hc:total (D i) n=0) (hl:applyMatrix D x n i=0)
    (h:operator D v n i k2=f-k2*lift (x i) l r):
    operator D (fun j=>lift (x j) l r+v j) n i k2=f := by
 unfold operator at *
 rw [apply_add,affine_annihilated D x n i l r hc hl]
 grind

theorem boundary_values (x v:Nat→Rat) (N:Nat) (l r:Rat)
    (hx:x 0= -1) (hy:x N=1) (h0:v 0=0) (hN:v N=0):
    lift (x 0) l r+v 0=l ∧ lift (x N) l r+v N=r := by
 rw [hx,hy,h0,hN,lift_left,lift_right];grind

-- Green function of -u''+κ²u. Exact κ=0 formula for ordered factors,
-- and derivative jump from the stated hyperbolic addition identity.
def greenZero (a b:Rat):Rat:=a*b/2
theorem green_zero_boundary_left (b:Rat):greenZero 0 b=0 := by unfold greenZero;grind
theorem green_zero_boundary_right (a:Rat):greenZero a 0=0 := by unfold greenZero;grind
theorem green_zero_jump (a b:Rat) (h:a+b=2): -a/2-b/2= -1 := by grind

def greenHyper (sa sb k s2:Rat):Rat:=sa*sb/(k*s2)
theorem green_hyper_boundary_left (sb k s2:Rat):greenHyper 0 sb k s2=0 := by unfold greenHyper;grind
theorem green_hyper_boundary_right (sa k s2:Rat):greenHyper sa 0 k s2=0 := by unfold greenHyper;grind
theorem green_hyper_symm (sa sb k s2:Rat):greenHyper sa sb k s2=greenHyper sb sa k s2 := by unfold greenHyper;grind
theorem green_hyper_jump (sa sb ca cb s2:Rat) (hn:s2≠0)
    (addition:ca*sb+sa*cb=s2):
    -(sa*cb)/s2-(ca*sb)/s2= -1 := by
 have q:=Rat.mul_inv_cancel s2 hn
 grind

-- Kernel-decided actual three-node reference and worked collocation case.
def nodes2 (i:Nat):Rat := ([-1,0,1] : List Rat)[i]?.getD 0
def D2Nodes (i j:Nat):Rat := (([[-3/2,2,-1/2],[-1/2,0,1/2],[1/2,-2,3/2]] : List (List Rat))[i]?.getD [])[j]?.getD 0
def DD2Nodes (_ j:Nat):Rat := ([1,-2,1] : List Rat)[j]?.getD 0

theorem worked_first_checker : monomialCheck D2Nodes nodes2 3 1=true := by
 apply (monomial_checker_sound D2Nodes nodes2 3 1).mpr
 intro i k
 have hi:i.val=0∨i.val=1∨i.val=2:=by omega
 have hk:k.val=0∨k.val=1∨k.val=2:=by omega
 rcases hi with hi|hi|hi <;> rcases hk with hk|hk|hk <;>
  simp [hi,hk,applyMatrix,total,D2Nodes,nodes2,monomial,monomialD] <;> grind
theorem worked_second_checker : monomialCheck DD2Nodes nodes2 3 2=true := by
 apply (monomial_checker_sound DD2Nodes nodes2 3 2).mpr
 intro i k
 have hi:i.val=0∨i.val=1∨i.val=2:=by omega
 have hk:k.val=0∨k.val=1∨k.val=2:=by omega
 rcases hi with hi|hi|hi <;> rcases hk with hk|hk|hk <;>
  simp [hi,hk,applyMatrix,total,DD2Nodes,nodes2,monomial,monomialD2] <;> grind
theorem worked_poisson : operator DD2Nodes (fun i=>1-nodes2 i^2) 3 1 0=2 := by simp [operator,applyMatrix,total,DD2Nodes,nodes2] <;> grind

end MathKit.ChebyshevGreen
