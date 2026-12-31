import Std
open Lean.Grind
namespace MathKit.ComplexQubitChannel
-- Exact integer pairs; the physical dimension is typed Fin 2.
abbrev G := Int × Int
def z : G := (0,0)
def add (a b : G) : G := (a.1+b.1,a.2+b.2)
def mul (a b : G) : G := (a.1*b.1-a.2*b.2,a.1*b.2+a.2*b.1)
def conj (a : G) : G := (a.1,-a.2)
def norm2 (a : G) : Int := a.1*a.1+a.2*a.2
theorem add_zero (a : G) : add a z=a := by apply Prod.ext <;> simp [add,z]
theorem zero_add (a : G) : add z a=a := by apply Prod.ext <;> simp [add,z]
theorem add_comm (a b : G) : add a b=add b a := by apply Prod.ext <;> simp [add] <;> omega
theorem add_assoc (a b c : G) : add (add a b) c=add a (add b c) := by apply Prod.ext <;> simp [add] <;> omega
theorem add_swap (a b c d : G) : add (add a b) (add c d)=add (add a c) (add b d) := by apply Prod.ext <;> simp [add] <;> omega
theorem mul_zero (a : G) : mul a z=z := by apply Prod.ext <;> simp [mul,z]
theorem zero_mul (a : G) : mul z a=z := by apply Prod.ext <;> simp [mul,z]
theorem mul_add (a b c : G) : mul a (add b c)=add (mul a b) (mul a c) := by apply Prod.ext <;> simp [mul,add] <;> grind
theorem add_mul (a b c : G) : mul (add a b) c=add (mul a c) (mul b c) := by apply Prod.ext <;> simp [mul,add] <;> grind
theorem mul_assoc (a b c : G) : mul (mul a b) c=mul a (mul b c) := by apply Prod.ext <;> simp [mul] <;> grind
theorem mul_comm (a b : G) : mul a b=mul b a := by apply Prod.ext <;> simp [mul] <;> grind
theorem conj_twice (a : G) : conj (conj a)=a := by apply Prod.ext <;> simp [conj]
theorem conj_add (a b : G) : conj (add a b)=add (conj a) (conj b) := by apply Prod.ext <;> simp [conj,add] <;> omega
theorem conj_mul (a b : G) : conj (mul a b)=mul (conj a) (conj b) := by apply Prod.ext <;> simp [conj,mul] <;> grind
theorem conj_zero : conj z=z := rfl
theorem norm_nonneg (a : G) : 0 ≤ norm2 a := by
  unfold norm2
  exact Int.add_nonneg (Int.mul_self_nonneg _) (Int.mul_self_nonneg _)
theorem self_gram (a : G) : mul a (conj a)=(norm2 a,0) := by apply Prod.ext <;> simp [mul,conj,norm2] <;> grind

def total : (n : Nat) → (Fin n → G) → G
 | 0,_ => z
 | n+1,f => add (total n (fun i => f i.castSucc)) (f (Fin.last n))
theorem total_congr (n : Nat) (f g : Fin n → G) (h : ∀ i, f i=g i) : total n f=total n g := congrArg (total n) (funext h)
theorem total_add (n : Nat) (f g : Fin n → G) :
    total n (fun i => add (f i) (g i))=add (total n f) (total n g) := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [total]; rw [ih,add_swap]
theorem total_mul_left (n : Nat) (a : G) (f : Fin n → G) :
    total n (fun i => mul a (f i))=mul a (total n f) := by
  induction n with
  | zero => simp [total,mul_zero]
  | succ n ih => simp only [total]; rw [ih,mul_add]
theorem total_mul_right (n : Nat) (a : G) (f : Fin n → G) :
    total n (fun i => mul (f i) a)=mul (total n f) a := by
  induction n with
  | zero => simp [total,zero_mul]
  | succ n ih => simp only [total]; rw [ih,add_mul]
theorem total_conj (n : Nat) (f : Fin n → G) :
    total n (fun i => conj (f i))=conj (total n f) := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [total]; rw [ih,conj_add]
theorem total_real_nonneg (n : Nat) (f : Fin n → G) (h : ∀ i, 0 ≤ (f i).1) :
    0 ≤ (total n f).1 := by
  induction n with
  | zero => simp [total,z]
  | succ n ih => simp only [total,add]; exact Int.add_nonneg (ih _ (fun i => h i.castSucc)) (h (Fin.last n))

abbrev Q := Fin 2
def qsum (f : Q → G) : G := add (f 0) (f 1)
theorem qsum_congr (f g : Q → G) (h : ∀ i, f i=g i) : qsum f=qsum g := congrArg qsum (funext h)
theorem qsum_mul_left (a : G) (f : Q → G) : qsum (fun i => mul a (f i))=mul a (qsum f) := by simp [qsum,mul_add]
theorem qsum_swap (f : Q → Q → G) :
    qsum (fun i => qsum (f i))=qsum (fun j => qsum (fun i => f i j)) := by
  simp only [qsum]; exact add_swap _ _ _ _
theorem total_qsum (n : Nat) (f : Fin n → Q → G) :
    total n (fun k => qsum (f k))=qsum (fun i => total n (fun k => f k i)) := by
  simp only [qsum]; exact total_add _ _ _

def gram (a : Q → Fin n → G) (i j : Q) : G :=
  total n (fun l => mul (a i l) (conj (a j l)))
def factor (k : Q → Q → G) (a : Q → Fin n → G) (o : Q) (l : Fin n) : G :=
  qsum (fun i => mul (k o i) (a i l))
def choi (ks : Fin r → Q → Q → G) (i o j p : Q) : G :=
  total r (fun k => mul (ks k o i) (conj (ks k p j)))
def completeness (ks : Fin r → Q → Q → G) (i j : Q) : G :=
  total r (fun k => qsum (fun o => mul (conj (ks k o i)) (ks k o j)))
def ptr (ks : Fin r → Q → Q → G) (i j : Q) : G := qsum (fun o => choi ks i o j o)
def output (ks : Fin r → Q → Q → G) (a : Q → Fin n → G) (o p : Q) : G :=
  total r (fun k => gram (factor (ks k) a) o p)
def action (ks : Fin r → Q → Q → G) (a : Q → Fin n → G) (o p : Q) : G :=
  qsum (fun i => qsum (fun j => mul (gram a i j) (choi ks i o j p)))

theorem gram_hermitian (a : Q → Fin n → G) (i j : Q) :
    gram a i j=conj (gram a j i) := by
  unfold gram
  rw [←total_conj]
  apply total_congr; intro l
  simp only [conj_mul,conj_twice]
  exact mul_comm _ _
theorem gram_diagonal_nonneg (a : Q → Fin n → G) (i : Q) :
    0 ≤ (gram a i i).1 := by
  apply total_real_nonneg
  intro l
  rw [self_gram]
  exact norm_nonneg _
theorem output_hermitian (ks : Fin r → Q → Q → G) (a : Q → Fin n → G) (i j : Q) :
    output ks a i j=conj (output ks a j i) := by
  unfold output
  rw [←total_conj]
  apply total_congr; intro k
  exact gram_hermitian _ _ _
theorem output_diagonal_nonneg (ks : Fin r → Q → Q → G) (a : Q → Fin n → G) (i : Q) :
    0 ≤ (output ks a i i).1 := by
  apply total_real_nonneg; intro k; exact gram_diagonal_nonneg _ _
theorem choi_hermitian (ks : Fin r → Q → Q → G) (i o j p : Q) :
    choi ks i o j p=conj (choi ks j p i o) := by
  unfold choi
  rw [←total_conj]
  apply total_congr; intro k
  simp only [conj_mul,conj_twice]
  exact mul_comm _ _
theorem ptr_completeness (ks : Fin r → Q → Q → G) (i j : Q) :
    ptr ks i j=conj (completeness ks i j) := by
  unfold ptr choi completeness
  rw [←total_qsum,←total_conj]
  apply total_congr; intro k
  apply Prod.ext <;> simp [qsum,add,mul,conj] <;> grind
theorem ptr_identity (ks : Fin r → Q → Q → G) (s : Int)
    (h : ∀ i j, completeness ks i j=if i=j then (s,0) else z) (i j : Q) :
    ptr ks i j=if i=j then (s,0) else z := by
  rw [ptr_completeness,h]; split <;> rfl

theorem factor_term (k : Q → Q → G) (a : Q → Fin n → G) (o p : Q) (l : Fin n) :
    mul (factor k a o l) (conj (factor k a p l)) =
      qsum (fun i => qsum (fun j => mul (mul (k o i) (mul (a i l) (conj (a j l)))) (conj (k p j)))) := by
  apply Prod.ext <;> simp [factor,qsum,add,mul,conj] <;> grind
theorem factor_gram (k : Q → Q → G) (a : Q → Fin n → G) (o p : Q) :
    gram (factor k a) o p =
      qsum (fun i => qsum (fun j => mul (mul (k o i) (gram a i j)) (conj (k p j)))) := by
  unfold gram
  calc
    _ = total n (fun l => qsum (fun i => qsum (fun j => mul (mul (k o i) (mul (a i l) (conj (a j l)))) (conj (k p j))))) := by
      apply total_congr; intro l; exact factor_term _ _ _ _ _
    _ = _ := by
      rw [total_qsum]
      apply qsum_congr; intro i
      rw [total_qsum]
      apply qsum_congr; intro j
      rw [total_mul_right,total_mul_left]
theorem choi_action_equals_gram (ks : Fin r → Q → Q → G) (a : Q → Fin n → G) (o p : Q) :
    output ks a o p=action ks a o p := by
  unfold output action choi
  calc
    _ = total r (fun k => qsum (fun i => qsum (fun j => mul (mul (ks k o i) (gram a i j)) (conj (ks k p j))))) := by
      apply total_congr; intro k; exact factor_gram _ _ _ _
    _ = _ := by
      rw [total_qsum]
      apply qsum_congr; intro i
      rw [total_qsum]
      apply qsum_congr; intro j
      rw [←total_mul_left]
      apply total_congr; intro k
      apply Prod.ext <;> simp [mul] <;> grind

theorem trace_action (ks : Fin r → Q → Q → G) (a : Q → Fin n → G) :
    qsum (fun o => action ks a o o)=qsum (fun i => qsum (fun j => mul (gram a i j) (ptr ks i j))) := by
  unfold action ptr
  rw [qsum_swap]
  apply qsum_congr; intro i
  rw [qsum_swap]
  apply qsum_congr; intro j
  exact qsum_mul_left _ _
theorem trace_preservation (ks : Fin r → Q → Q → G) (a : Q → Fin n → G) (s : Int)
    (h : ∀ i j, completeness ks i j=if i=j then (s,0) else z) :
    qsum (fun o => output ks a o o)=mul (s,0) (qsum (fun i => gram a i i)) := by
  calc
    _ = qsum (fun o => action ks a o o) := by apply qsum_congr; intro o; exact choi_action_equals_gram _ _ _ _
    _ = _ := by
      rw [trace_action]
      have hh : ∀ i j, ptr ks i j=if i=j then (s,0) else z := ptr_identity ks s h
      simp only [qsum,hh]
      apply Prod.ext <;> simp [add,mul,z] <;> grind

-- Exact endpoint predicate used by the squared fidelity radical:
-- all quantities are integer numerators with a common positive denominator.
def fidelityOne (den overlap rad : Int) : Prop := (den-overlap)^2=4*rad
def fidelityZero (overlap rad : Int) : Prop := overlap=0 ∧ rad=0
theorem fidelity_one_nonnegative_gap (den overlap rad : Int) (h : overlap≤den)
    (ho : fidelityOne den overlap rad) : 0≤den-overlap ∧ 4*rad=(den-overlap)^2 := by
  exact ⟨by omega,ho.symm⟩
theorem fidelity_zero_disjoint_one (den overlap rad : Int) (h : 0<den)
    (hz : fidelityZero overlap rad) : ¬ fidelityOne den overlap rad := by
  rcases hz with ⟨rfl,rfl⟩
  unfold fidelityOne
  grind
end MathKit.ComplexQubitChannel
