import Std
namespace MathKit.SolverDifferentiation
open Lean.Grind

abbrev Vec := Nat→Rat
abbrev Mat := Nat→Nat→Rat

def sumN : Nat→Vec→Rat
 | 0,_=>0
 | n+1,f=>sumN n f+f n
theorem sum_step (n : Nat) (f : Vec) : sumN (n+1) f=sumN n f+f n := rfl
theorem sum_congr (n : Nat) (f g : Vec) (h : ∀ i,i<n→f i=g i) : sumN n f=sumN n g := by
 induction n with
 | zero=>rfl
 | succ n ih=>rw [sum_step,sum_step,ih (fun i hi=>h i (by omega)),h n (by omega)]
theorem sum_add (n : Nat) (f g : Vec) :
 sumN n (fun i=>f i+g i)=sumN n f+sumN n g := by
 induction n with
 | zero=>simp [sumN];grind
 | succ n ih=>simp only [sum_step,ih];grind
theorem sum_scale (n : Nat) (s : Rat) (f : Vec) :
 sumN n (fun i=>s*f i)=s*sumN n f := by
 induction n with
 | zero=>simp [sumN]
 | succ n ih=>simp only [sum_step,ih];grind
theorem sum_neg (n : Nat) (f : Vec) :
 sumN n (fun i=>-f i)= -sumN n f := by
 induction n with
 | zero=>simp [sumN]
 | succ n ih=>simp only [sum_step,ih];grind
theorem sum_sub (n : Nat) (f g : Vec) :
 sumN n (fun i=>f i-g i)=sumN n f-sumN n g := by
 have h : sumN n (fun i=>f i-g i)=sumN n (fun i=>f i+ -g i) := by apply sum_congr;intro i _;grind
 rw [h,sum_add,sum_neg];grind

theorem sum_swap (m n : Nat) (f : Mat) :
 sumN m (fun i=>sumN n (f i))=sumN n (fun j=>sumN m (fun i=>f i j)) := by
 induction m with
 | zero=>
   simp only [sumN];induction n with
   | zero=>rfl
   | succ n ih=>rw [sum_step,ih];grind
 | succ m ih=>
   rw [sum_step,ih]
   have h : sumN n (fun j=>sumN (m+1) (fun i=>f i j))=sumN n (fun j=>sumN m (fun i=>f i j)+f m j) := by
     apply sum_congr;intro j _;rfl
   rw [h,sum_add]

def apply (n : Nat) (A : Mat) (x : Vec) (i : Nat) :=
 sumN n (fun j=>A i j*x j)
def inner (n : Nat) (x y : Vec) := sumN n (fun i=>x i*y i)
def trans (A : Mat) (i j : Nat) := A j i

theorem apply_linear (n : Nat) (A : Mat) (x y : Vec) (i : Nat) :
 apply n A (fun j=>x j+y j) i=apply n A x i+apply n A y i := by
 unfold apply
 have h : sumN n (fun j=>A i j*(x j+y j))=sumN n (fun j=>A i j*x j+A i j*y j) := by apply sum_congr;intro j _;grind
 rw [h,sum_add]
theorem apply_scale (n : Nat) (A : Mat) (x : Vec) (s : Rat) (i : Nat) :
 apply n A (fun j=>s*x j) i=s*apply n A x i := by
 unfold apply;rw [←sum_scale];apply sum_congr;intro j _;grind
theorem apply_matrix_linear (n : Nat) (A B : Mat) (x : Vec) (i : Nat) :
 apply n (fun j k=>A j k+B j k) x i=apply n A x i+apply n B x i := by
 unfold apply
 have h : sumN n (fun j=>(A i j+B i j)*x j)=sumN n (fun j=>A i j*x j+B i j*x j) := by apply sum_congr;intro j _;grind
 rw [h,sum_add]
theorem apply_matrix_scale (n : Nat) (A : Mat) (x : Vec) (s : Rat) (i : Nat) :
 apply n (fun j k=>s*A j k) x i=s*apply n A x i := by
 unfold apply;rw [←sum_scale];apply sum_congr;intro j _;grind

theorem transpose_pairing (n : Nat) (A : Mat) (x y : Vec) :
 inner n y (apply n A x)=inner n (apply n (trans A) y) x := by
 unfold inner
 have h1 : sumN n (fun i=>y i*apply n A x i)=sumN n (fun i=>sumN n (fun j=>y i*A i j*x j)) := by
   apply sum_congr;intro i _;unfold apply;rw [←sum_scale];apply sum_congr;intro j _;grind
 have h2 : sumN n (fun j=>apply n (trans A) y j*x j)=sumN n (fun j=>sumN n (fun i=>y i*A i j*x j)) := by
   apply sum_congr;intro j _;unfold apply trans
   calc
    sumN n (fun i=>A i j*y i)*x j=x j*sumN n (fun i=>A i j*y i) := by grind
    _=sumN n (fun i=>x j*(A i j*y i)) := by rw [sum_scale]
    _=sumN n (fun i=>y i*A i j*x j) := by apply sum_congr;intro i _;grind
 rw [h1,h2,sum_swap]

/- Exact reference uses a supplied two-sided inverse action with conditional
   correspondence to the finite numerical parent solve, not a floating theorem. -/
def inverseReference (n : Nat) (B : Mat) (b : Vec) := apply n B b
def rightInverse (n : Nat) (A B : Mat) : Prop :=
 ∀ b i, i<n → apply n A (apply n B b) i=b i
def leftInverse (n : Nat) (A B : Mat) : Prop :=
 ∀ b i, i<n → apply n B (apply n A b) i=b i

theorem inverse_solution (n : Nat) (A B : Mat) (b : Vec) (h : rightInverse n A B) (i : Nat) (hi:i<n) :
 apply n A (inverseReference n B b) i=b i := h b i hi

theorem solution_unique (n : Nat) (A B : Mat) (x y : Vec)
 (h : leftInverse n A B) (he : ∀ i,i<n→apply n A x i=apply n A y i) (i : Nat) (hi:i<n) :
 x i=y i := by
 calc
  x i=apply n B (apply n A x) i := (h x i hi).symm
  _=apply n B (apply n A y) i := by unfold apply;apply sum_congr;intro j hj;change B i j*apply n A x j=B i j*apply n A y j;rw [he j hj]
  _=y i := h y i hi

def tangentRhs (n : Nat) (dA : Mat) (x db : Vec) (i : Nat) := db i-apply n dA x i
def tangent (n : Nat) (B dA : Mat) (x db : Vec) := inverseReference n B (tangentRhs n dA x db)
def adjointRhs (n : Nat) (dA : Mat) (lambda : Vec) (i : Nat) := -apply n (trans dA) lambda i
def adjointTangent (n : Nat) (BT dA : Mat) (lambda : Vec) := inverseReference n BT (adjointRhs n dA lambda)

theorem tangent_equation (n : Nat) (A B dA : Mat) (x db : Vec) (h : rightInverse n A B) (i : Nat) (hi:i<n) :
 apply n A (tangent n B dA x db) i+apply n dA x i=db i := by
 unfold tangent;rw [inverse_solution n A B _ h i hi];unfold tangentRhs;grind

theorem adjoint_tangent_equation (n : Nat) (A BT dA : Mat) (lambda : Vec) (h : rightInverse n (trans A) BT) (i : Nat) (hi:i<n) :
 apply n (trans A) (adjointTangent n BT dA lambda) i+apply n (trans dA) lambda i=0 := by
 unfold adjointTangent;rw [inverse_solution n (trans A) BT _ h i hi];unfold adjointRhs;grind

theorem directional_duality (n : Nat) (A : Mat) (dx lambda g rhs : Vec)
 (h1 : ∀ i,i<n→apply n A dx i=rhs i)
 (h2 : ∀ i,i<n→apply n (trans A) lambda i=g i) :
 inner n g dx=inner n lambda rhs := by
 calc
  inner n g dx=inner n (apply n (trans A) lambda) dx := by unfold inner;apply sum_congr;intro i hi;rw [h2 i hi]
  _=inner n lambda (apply n A dx) := (transpose_pairing n A dx lambda).symm
  _=inner n lambda rhs := by unfold inner;apply sum_congr;intro i hi;rw [h1 i hi]

def gradientA (lambda x : Vec) (i j : Nat) := -lambda i*x j
def gradientB (lambda : Vec) : Vec := lambda
def matrixPair (n : Nat) (A B : Mat) := sumN n (fun i=>sumN n (fun j=>A i j*B i j))

theorem outer_pairing (n : Nat) (dA : Mat) (lambda x : Vec) :
 matrixPair n (gradientA lambda x) dA= -inner n lambda (apply n dA x) := by
 unfold matrixPair inner
 rw [←sum_neg];apply sum_congr;intro i _
 unfold gradientA apply
 calc
  sumN n (fun j=>-lambda i*x j*dA i j)=sumN n (fun j=>(-lambda i)*(dA i j*x j)) := by apply sum_congr;intro j _;grind
  _=(-lambda i)*sumN n (fun j=>dA i j*x j) := sum_scale n _ _
  _= -(lambda i*sumN n (fun j=>dA i j*x j)) := by grind

theorem gradient_direction (n : Nat) (dA : Mat) (lambda x db : Vec) :
 inner n lambda (tangentRhs n dA x db)=inner n (gradientB lambda) db+matrixPair n (gradientA lambda x) dA := by
 unfold gradientB;rw [outer_pairing];unfold inner tangentRhs
 have h : sumN n (fun i=>lambda i*(db i-apply n dA x i))=
   sumN n (fun i=>lambda i*db i-lambda i*apply n dA x i) := by apply sum_congr;intro i _;grind
 rw [h,sum_sub];grind

def hvpA (lambda x dl dx : Vec) (i j : Nat) := -dl i*x j-lambda i*dx j
def hvpB (dl : Vec) : Vec := dl

/- Exact polynomial expansion of the outer-gradient under linearized paths:
   second-order remainder explicitly retained. -/
theorem outer_perturbation (lambda x dl dx : Vec) (t : Rat) (i j : Nat) :
 gradientA (fun i=>lambda i+t*dl i) (fun j=>x j+t*dx j) i j=
 gradientA lambda x i j+t*hvpA lambda x dl dx i j-t*t*dl i*dx j := by unfold gradientA hvpA;grind

theorem tangent_remainder (n : Nat) (A dA : Mat) (x dx b db : Vec) (t : Rat)
 (h1 : ∀ i,i<n→apply n A x i=b i)
 (h2 : ∀ i,i<n→apply n A dx i+apply n dA x i=db i) (i : Nat) (hi:i<n) :
 apply n (fun i j=>A i j+t*dA i j) (fun j=>x j+t*dx j) i=b i+t*db i+t*t*apply n dA dx i := by
 rw [apply_matrix_linear,apply_linear,apply_scale,apply_matrix_scale,apply_linear,apply_scale,h1 i hi]
 have h:=h2 i hi;grind

def solveCount (n : Nat) := n+4
theorem bounded_solve_count (n : Nat) (h : n≤16) : solveCount n≤20 := by unfold solveCount;omega
end MathKit.SolverDifferentiation
