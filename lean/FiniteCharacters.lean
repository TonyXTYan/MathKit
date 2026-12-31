import Std
namespace MathKit.FiniteCharacters
open Lean.Grind
variable {K : Type} [Field K]
structure Z (K : Type) where
  re : K
  im : K
  deriving DecidableEq
def zero : Z K := ⟨0,0⟩
def one : Z K := ⟨1,0⟩
def add (a b : Z K) : Z K := ⟨a.re+b.re,a.im+b.im⟩
def mul (a b : Z K) : Z K := ⟨a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re⟩
def conj (a : Z K) : Z K := ⟨a.re,-a.im⟩
def scale (c : K) (a : Z K) : Z K := ⟨c*a.re,c*a.im⟩
theorem add_zero (a : Z K) : add a zero=a := by cases a;simp [add,zero];grind
theorem zero_add (a : Z K) : add zero a=a := by cases a;simp [add,zero];grind
theorem add_comm (a b : Z K) : add a b=add b a := by cases a;cases b;simp [add];grind
theorem add_assoc (a b c : Z K) : add (add a b) c=add a (add b c) := by cases a;cases b;cases c;simp [add];grind
theorem mul_comm (a b : Z K) : mul a b=mul b a := by cases a;cases b;simp [mul];grind
theorem mul_add (a b c : Z K) : mul a (add b c)=add (mul a b) (mul a c) := by cases a;cases b;cases c;simp [mul,add];grind
theorem mul_zero (a : Z K) : mul a zero=zero := by cases a;simp [mul,zero];grind
theorem mul_scale (a b : Z K) (c : K) : mul a (scale c b)=scale c (mul a b) := by cases a;cases b;simp [mul,scale];grind
theorem scale_zero (c : K) : scale c (zero : Z K)=zero := by simp [scale,zero];grind
theorem scale_add (c : K) (a b : Z K) : scale c (add a b)=add (scale c a) (scale c b) := by cases a;cases b;simp [scale,add];grind
theorem conj_add (a b : Z K) : conj (add a b)=add (conj a) (conj b) := by cases a;cases b;simp [conj,add];grind
theorem conj_zero : conj (zero : Z K)=zero := by simp [conj,zero];grind
theorem conj_mul_swap (a b : Z K) : conj (mul (conj a) b)=mul (conj b) a := by cases a;cases b;simp [conj,mul];grind

def zsum (xs : List α) (f : α → Z K) : Z K :=
 match xs with | [] => zero | a::as => add (f a) (zsum as f)
theorem zsum_zero (xs : List α) : zsum xs (fun _ => zero : α → Z K)=zero := by
 induction xs with | nil=>rfl | cons x xs ih=>rw [zsum,ih,zero_add]
theorem zsum_add (xs : List α) (f g : α → Z K) :
    zsum xs (fun x=>add (f x) (g x))=add (zsum xs f) (zsum xs g) := by
 induction xs with
 | nil=>simp [zsum,zero_add]
 | cons x xs ih=>
   rw [zsum,zsum,zsum,ih]
   cases f x;cases g x;cases zsum xs f;cases zsum xs g;simp [add];grind
theorem zsum_scale (xs : List α) (f : α → Z K) (c : K) :
    zsum xs (fun x=>scale c (f x))=scale c (zsum xs f) := by
 induction xs with
 | nil=>simp [zsum,scale_zero]
 | cons x xs ih=>rw [zsum,zsum,ih,scale_add]
theorem zsum_conj (xs : List α) (f : α → Z K) :
    zsum xs (fun x=>conj (f x))=conj (zsum xs f) := by
 induction xs with
 | nil=>simp [zsum,conj_zero]
 | cons x xs ih=>rw [zsum,zsum,ih,conj_add]
theorem zsum_swap (xs : List α) (ys : List β) (f : α → β → Z K) :
  zsum xs (fun x=>zsum ys (f x))=zsum ys (fun y=>zsum xs (fun x=>f x y)) := by
 induction xs with
 | nil=>simp [zsum,zsum_zero]
 | cons x xs ih=>
   rw [zsum,ih]
   change add (zsum ys (f x)) (zsum ys (fun y=>zsum xs (fun x=>f x y))) =
     zsum ys (fun y=>add (f x y) (zsum xs (fun x=>f x y)))
   rw [zsum_add]

abbrev Mat (K : Type) (d : Nat) := Fin d → Fin d → Z K
def ident (d : Nat) : Mat K d := fun i j => if i=j then one else zero
def mm (A B : Mat K d) : Mat K d := fun i j=>zsum (List.finRange d) (fun k=>mul (A i k) (B k j))
def trace (A : Mat K d) := zsum (List.finRange d) (fun i=>A i i)
theorem trace_cyclic (A B : Mat K d) : trace (mm A B)=trace (mm B A) := by
 unfold trace mm
 rw [zsum_swap]
 congr 1
 funext i
 congr 1
 funext j
 exact mul_comm _ _

/- The inherited #108 checker provides table laws. This checker validates
   actual matrix identity and every product entry with bounded Fin shapes. -/
def RepLaws (op : Fin n → Fin n → Fin n) (e : Fin n) (R : Fin n → Mat K d) : Prop :=
  R e=ident d ∧ ∀ a b, R (op a b)=mm (R a) (R b)
def checkRep [DecidableEq K] (op : Fin n → Fin n → Fin n) (e : Fin n) (R : Fin n → Mat K d) : Bool :=
  let ix:=List.finRange d
  ix.all (fun i=>ix.all (fun j=>decide (R e i j=ident d i j))) &&
   (List.finRange n).all (fun a=>(List.finRange n).all (fun b=>
    ix.all (fun i=>ix.all (fun j=>decide (R (op a b) i j=mm (R a) (R b) i j)))))
theorem check_rep_correct [DecidableEq K] (op : Fin n → Fin n → Fin n) (e : Fin n) (R : Fin n → Mat K d) :
    checkRep op e R=true ↔ RepLaws op e R := by
  simp [checkRep,RepLaws,List.all_eq_true,funext_iff]

theorem representation_character_conjugacy (op : Fin n → Fin n → Fin n) (e : Fin n)
    (iv : Fin n → Fin n) (R : Fin n → Mat K d) (h : RepLaws op e R)
    (hc : ∀ a x, op (iv a) (op a x)=x) (a x : Fin n) :
    trace (R (op (op a x) (iv a)))=trace (R x) := by
  rw [h.2,trace_cyclic,← h.2,hc]

theorem kernel_identity (op : Fin n → Fin n → Fin n) (e : Fin n) (R : Fin n → Mat K d)
    (h : RepLaws op e R) : R e=ident d := h.1

theorem kernel_faithful (op : Fin n → Fin n → Fin n) (e : Fin n) (iv : Fin n → Fin n)
   (R : Fin n → Mat K d) (h : RepLaws op e R)
   (hi : ∀ a, op (iv a) a=e) (hc : ∀ a b, op (iv a) b=e → a=b)
   (hk : ∀ a, R a=ident d → a=e) (a b : Fin n) (hab : R a=R b) : a=b := by
  apply hc
  apply hk
  rw [h.2,← hab,← h.2,hi,h.1]

abbrev Character (K : Type) (n : Nat) := Fin n → Z K
def ip (a b : Character K n) (normalization : K) :=
  scale normalization (zsum (List.finRange n) (fun i=>mul (conj (a i)) (b i)))
theorem ip_add (a b c : Character K n) (k : K) :
    ip a (fun i=>add (b i) (c i)) k=add (ip a b k) (ip a c k) := by
  unfold ip; simp only [mul_add,zsum_add,scale_add]
theorem ip_scale (a b : Character K n) (k c : K) :
    ip a (fun i=>scale c (b i)) k=scale c (ip a b k) := by
  unfold ip; simp only [mul_scale,zsum_scale]
  cases zsum (List.finRange n) (fun i=>mul (conj (a i)) (b i))
  simp [scale];grind
theorem ip_zero (a : Character K n) (k : K) : ip a (fun _=>zero) k=zero := by
  unfold ip; simp [mul_zero,zsum_zero,scale_zero]
theorem ip_conjugate_symmetry (a b : Character K n) (k : K) :
    conj (ip a b k)=ip b a k := by
  unfold ip
  have hs (z : Z K) : conj (scale k z)=scale k (conj z) := by cases z;simp [scale,conj];grind
  rw [hs,←zsum_conj];simp only [conj_mul_swap]

def reconstruct (xs : List (K × Character K n)) : Character K n :=
  fun i=>zsum xs (fun x=>scale x.1 (x.2 i))
theorem ip_reconstruct (a : Character K n) (xs : List (K × Character K n)) (k : K) :
    ip a (reconstruct xs) k=zsum xs (fun x=>scale x.1 (ip a x.2 k)) := by
  induction xs with
  | nil=>change ip a (fun _=>zero) k=zero; exact ip_zero a k
  | cons x xs ih=>
    change ip a (fun i=>add (scale x.1 (x.2 i)) (reconstruct xs i)) k=
      add (scale x.1 (ip a x.2 k)) (zsum xs (fun x=>scale x.1 (ip a x.2 k)))
    rw [ip_add,ip_scale,ih]
theorem coefficient_extraction (a b : Character K n) (k c d : K)
    (ha : ip a a k=one) (hb : ip a b k=zero) :
    ip a (reconstruct [(c,a),(d,b)]) k=⟨c,0⟩ := by
  rw [ip_reconstruct];simp [zsum,ha,hb,scale,one,zero,add];grind

def checkOrthonormal [DecidableEq K] (chars : Fin r → Character K n) (k : K) : Bool :=
  (List.finRange r).all (fun i => (List.finRange r).all (fun j =>
    decide (ip (chars i) (chars j) k=if i=j then one else zero)))
theorem check_orthonormal_correct [DecidableEq K] (chars : Fin r → Character K n) (k : K) :
  checkOrthonormal chars k=true ↔ ∀ i j, ip (chars i) (chars j) k=if i=j then one else zero := by
  simp [checkOrthonormal,List.all_eq_true]

def checkReconstruction [DecidableEq K] (target : Character K n) (xs : List (K × Character K n)) : Bool :=
  (List.finRange n).all (fun i=>decide (reconstruct xs i=target i))
theorem reconstruction_checker_correct [DecidableEq K] (target : Character K n) (xs : List (K × Character K n)) :
  checkReconstruction target xs=true ↔ reconstruct xs=target := by
  simp [checkReconstruction,List.all_eq_true,funext_iff]

/- Conditional exact character projection on an orthonormal family. The code
   checks the entire Gram table and a reconstructed target; the classical
   finite complex semisimplicity / irreducible norm theorem remains a stated
   external mathematical hypothesis, not proved by these finite checks. -/
theorem reconstruction_inner_certificate [DecidableEq K] (target a : Character K n)
    (xs : List (K × Character K n)) (k : K) (h : checkReconstruction target xs=true) :
    ip a target k=zsum xs (fun x=>scale x.1 (ip a x.2 k)) := by
  rw [← (reconstruction_checker_correct target xs).mp h,ip_reconstruct]

def cyclic4 (a b : Fin 4) : Fin 4 := ⟨(a.val+b.val)%4, Nat.mod_lt _ (by decide)⟩
def root4 (j : Nat) : Z Rat := match j%4 with | 0=>⟨1,0⟩ | 1=>⟨0,1⟩ | 2=>⟨-1,0⟩ | _=>⟨0,-1⟩
def c4char (k g : Fin 4) : Z Rat := root4 (k.val*g.val)
def c4rep (g : Fin 4) : Mat Rat 1 := fun _ _=>root4 g.val
theorem c4_rep_kernel : checkRep cyclic4 (0 : Fin 4) c4rep=true := by decide +kernel
theorem c4_character_orthogonal : checkOrthonormal c4char (1/4 : Rat)=true := by decide +kernel
theorem c4_character_reconstruct_regular :
    checkReconstruction (fun (g : Fin 4)=>if g=0 then ⟨4,0⟩ else zero)
      [(1,c4char 0),(1,c4char 1),(1,c4char 2),(1,c4char 3)]=true := by decide +kernel

def entryCount (n d : Nat) := n*n*d*d
def scalarCount (n d : Nat) := entryCount n d*d
theorem scalar_cost (n d : Nat) : scalarCount n d=n*n*d*d*d := rfl
end MathKit.FiniteCharacters
