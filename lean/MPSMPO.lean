import Std
namespace MathKit.MPSMPO
open Lean.Grind
structure Z where
  re : Int
  im : Int
  deriving DecidableEq
def zero : Z := ⟨0,0⟩
def one : Z := ⟨1,0⟩
def add (a b : Z) : Z := ⟨a.re+b.re,a.im+b.im⟩
def mul (a b : Z) : Z := ⟨a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re⟩
def conj (a : Z) : Z := ⟨a.re,-a.im⟩
def norm2 (a : Z) : Int := a.re*a.re+a.im*a.im
theorem add_assoc (a b c : Z) : add (add a b) c=add a (add b c) := by
  cases a;cases b;cases c;simp [add];omega
theorem add_comm (a b : Z) : add a b=add b a := by
  cases a;cases b;simp [add];omega
theorem add_zero (a : Z) : add a zero=a := by
  cases a;simp [add,zero]
theorem zero_add (a : Z) : add zero a=a := by rw [add_comm,add_zero]
theorem mul_assoc (a b c : Z) : mul (mul a b) c=mul a (mul b c) := by
  cases a;cases b;cases c;simp [mul];grind
theorem mul_comm (a b : Z) : mul a b=mul b a := by
  cases a;cases b;simp [mul];grind
theorem mul_zero (a : Z) : mul a zero=zero := by
  cases a;simp [mul,zero]
theorem zero_mul (a : Z) : mul zero a=zero := by rw [mul_comm,mul_zero]
theorem mul_one (a : Z) : mul a one=a := by
  cases a;simp [mul,one]
theorem mul_add (a b c : Z) : mul a (add b c)=add (mul a b) (mul a c) := by
  cases a;cases b;cases c;simp [mul,add];grind
theorem add_mul (a b c : Z) : mul (add a b) c=add (mul a c) (mul b c) := by
  rw [mul_comm (add a b),mul_add,mul_comm c a,mul_comm c b]
theorem conj_add (a b : Z) : conj (add a b)=add (conj a) (conj b) := by
  cases a;cases b;simp [conj,add];omega
theorem conj_mul (a b : Z) : conj (mul a b)=mul (conj a) (conj b) := by
  cases a;cases b;simp [conj,mul];grind
theorem conj_involution (a : Z) : conj (conj a)=a := by cases a;simp [conj]
theorem norm_nonnegative (a : Z) : 0≤norm2 a := by
  unfold norm2
  have hs (x : Int) : 0≤x*x := by
    by_cases h : 0≤x
    · exact Int.mul_nonneg h h
    · have hn : 0≤-x := by omega
      have hh := Int.mul_nonneg hn hn
      grind
  have h1 := hs a.re
  have h2 := hs a.im
  omega
def total (f : Nat → Z) : Nat → Z
  | 0 => zero
  | n+1 => add (total f n) (f n)
theorem total_add (f g : Nat → Z) (n : Nat) :
    total (fun i=>add (f i) (g i)) n=add (total f n) (total g n) := by
  induction n with
  | zero => simp [total,zero_add]
  | succ n ih =>
    simp only [total,ih]
    rw [add_assoc (total f n),←add_assoc (total g n),add_comm (total g n),add_assoc,←add_assoc (total f n)]
theorem total_zero (n : Nat) : total (fun _=>zero) n=zero := by
  induction n with
  | zero => rfl
  | succ n ih => simp [total,ih,add_zero]
theorem total_mul (a : Z) (f : Nat → Z) (n : Nat) :
    mul a (total f n)=total (fun i=>mul a (f i)) n := by
  induction n with
  | zero => simp [total,mul_zero]
  | succ n ih => simp [total,mul_add,ih]
theorem total_swap (f : Nat → Nat → Z) (n m : Nat) :
    total (fun i=>total (f i) m) n=total (fun j=>total (fun i=>f i j) n) m := by
  induction n with
  | zero => simp [total,total_zero]
  | succ n ih =>
    rw [total,ih]
    have he : (fun j=>total (fun i=>f i j) (n+1))=(fun j=>add (total (fun i=>f i j) n) (f n j)) := by funext j;rfl
    rw [he,total_add]
theorem total_congr (f g : Nat → Z) (n : Nat) (h : ∀ i<n,f i=g i) :
    total f n=total g n := by
  induction n with
  | zero => rfl
  | succ n ih => rw [total,total,ih (fun i hi=>h i (by omega)),h n (by omega)]
abbrev Vec := Nat → Z
abbrev Mat := Nat → Nat → Z
def transfer (l : Nat) (v : Vec) (A : Mat) : Vec :=
  fun j=>total (fun i=>mul (v i) (A i j)) l
def start : Vec := fun i=>if i=0 then one else zero
def contract : List (Nat × Mat) → Vec → Vec
  | [], v => v
  | (l,A)::ss,v => contract ss (transfer l v A)
def amplitude (ss : List (Nat × Mat)) := contract ss start 0
theorem transfer_distribute (l : Nat) (v : Vec) (A B : Mat) (j : Nat) :
    transfer l v (fun i k=>add (A i k) (B i k)) j =
      add (transfer l v A j) (transfer l v B j) := by
  unfold transfer
  have he : (fun i=>mul (v i) (add (A i j) (B i j)))=(fun i=>add (mul (v i) (A i j)) (mul (v i) (B i j))) := by funext i;exact mul_add _ _ _
  rw [he,total_add]
theorem contract_cons (ss : List (Nat × Mat)) (l : Nat) (A : Mat) (v : Vec) :
    contract ((l,A)::ss) v=contract ss (transfer l v A) := rfl
theorem contract_empty (v : Vec) : contract [] v=v := rfl
-- Local product with binary input index; physical output t and paired bonds fixed.
def localProduct (O M : Nat → Z) : Z := total (fun u=>mul (O u) (M u)) 2
theorem localProduct_two (O M : Nat → Z) :
    localProduct O M=add (mul (O 0) (M 0)) (mul (O 1) (M 1)) := by
  simp [localProduct,total,zero_add]
theorem localProduct_factor (c : Z) (O M : Nat → Z) :
    mul c (localProduct O M)=total (fun u=>mul (mul c (O u)) (M u)) 2 := by
  unfold localProduct
  rw [total_mul]
  apply total_congr
  intro i _
  exact (mul_assoc _ _ _).symm
-- Exchange the finite left-bond sum and physical-input sum, exactly the
-- local product transfer inside a composed contraction.
theorem local_transfer_exchange (l : Nat) (v : Vec) (O M : Nat → Nat → Z) :
    total (fun j=>mul (v j) (localProduct (O j) (M j))) l =
      total (fun u=>total (fun j=>mul (mul (v j) (O j u)) (M j u)) l) 2 := by
  have he : (fun j=>mul (v j) (localProduct (O j) (M j)))=
      (fun j=>total (fun u=>mul (mul (v j) (O j u)) (M j u)) 2) := by funext j;exact localProduct_factor _ _ _
  rw [he,total_swap]
theorem product_bond_bound (l1 l2 : Nat) (h1 : l1≤2) (h2 : l2≤2) : l1*l2≤4 := by
  exact Nat.mul_le_mul h1 h2
theorem hermitian_pair_real (a b : Z) (h : b=conj a) : (add a b).im=0 := by
  rw [h];simp [add,conj] <;> omega
theorem hermitian_diagonal_real (a : Z) (h : a=conj a) : a.im=0 := by
  have hi := congrArg Z.im h
  simp [conj] at hi
  omega
theorem norm_real (a : Z) : mul (conj a) a=⟨norm2 a,0⟩ := by
  cases a;simp [mul,conj,norm2];grind
end MathKit.MPSMPO
