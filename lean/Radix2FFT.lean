import Std
namespace MathKit.Radix2FFT
open Lean.Grind
/- Exact polynomial complex identities, not a real-transcendental or
   floating-point root-of-unity formalization. -/
structure C where
 re : Int
 im : Int
 deriving DecidableEq,Repr
def zero : C := ⟨0,0⟩
def add (a b : C) : C := ⟨a.re+b.re,a.im+b.im⟩
def sub (a b : C) : C := ⟨a.re-b.re,a.im-b.im⟩
def neg (a : C) : C := ⟨-a.re,-a.im⟩
def mul (a b : C) : C := ⟨a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re⟩
def scale (a : C) (k : Int) : C := ⟨k*a.re,k*a.im⟩
def conj (a : C) : C := ⟨a.re,-a.im⟩
theorem add_zero (a : C) : add a zero=a := by cases a;simp [add,zero]
theorem zero_add (a : C) : add zero a=a := by cases a;simp [add,zero]
theorem add_assoc (a b c : C) : add (add a b) c=add a (add b c) := by
  cases a;cases b;cases c;simp [add];constructor <;> omega
theorem add_comm (a b : C) : add a b=add b a := by cases a;cases b;simp [add];constructor <;> omega
theorem mul_zero (a : C) : mul a zero=zero := by cases a;simp [mul,zero]
theorem mul_assoc (a b c : C) : mul (mul a b) c=mul a (mul b c) := by
  cases a;cases b;cases c;simp [mul];constructor <;> grind
theorem mul_comm (a b : C) : mul a b=mul b a := by cases a;cases b;simp [mul];constructor <;> grind
theorem mul_add (a b c : C) : mul a (add b c)=add (mul a b) (mul a c) := by
  cases a;cases b;cases c;simp [mul,add];constructor <;> grind
theorem mul_neg (a b : C) : mul a (neg b)=neg (mul a b) := by
  cases a;cases b;simp [mul,neg];constructor <;> grind
theorem add_neg_eq_sub (a b : C) : add a (neg b)=sub a b := by
  cases a;cases b;simp [add,neg,sub];constructor <;> omega
def sumC (f : Nat→C) : Nat→C
  | 0 => zero
  | n+1 => add (sumC f n) (f n)
theorem sum_congr (f g : Nat→C) (n : Nat) (h : ∀ i<n,f i=g i) : sumC f n=sumC g n := by
  induction n with
  | zero => rfl
  | succ n ih => rw [sumC,sumC,ih (fun i hi=>h i (by omega)),h n (by omega)]
theorem mul_sum (w : C) (f : Nat→C) (n : Nat) : mul w (sumC f n)=sumC (fun i=>mul w (f i)) n := by
  induction n with
  | zero => simp [sumC,mul_zero]
  | succ n ih => rw [sumC,mul_add,ih,sumC]
theorem sum_even_odd (f : Nat→C) (n : Nat) :
    sumC f (2*n)=add (sumC (fun j=>f (2*j)) n) (sumC (fun j=>f (2*j+1)) n) := by
  induction n with
  | zero => simp [sumC,zero_add]
  | succ n ih =>
    have he : 2*(n+1)=2*n+2 := by omega
    rw [he,sumC,sumC,ih,sumC,sumC]
    have hd (a b c d : C) : add (add (add a b) c) d=add (add a c) (add b d) := by
      cases a;cases b;cases c;cases d;simp [add];constructor <;> omega
    exact hd _ _ _ _
/- Exact radix split under stated stage twiddle relationships. -/
theorem radix2_decomposition (x weight u : Nat→C) (w : C) (n : Nat)
    (he : ∀ j<n,weight (2*j)=u j)
    (ho : ∀ j<n,weight (2*j+1)=mul w (u j)) :
    sumC (fun j=>mul (x j) (weight j)) (2*n)=
      add (sumC (fun j=>mul (x (2*j)) (u j)) n)
          (mul w (sumC (fun j=>mul (x (2*j+1)) (u j)) n)) := by
  rw [sum_even_odd,mul_sum]
  congr 1
  · apply sum_congr;intro j hj;rw [he j hj]
  · apply sum_congr;intro j hj;rw [ho j hj]
    have he' (a b w : C) : mul a (mul w b)=mul w (mul a b) := by rw [←mul_assoc,mul_comm a w,mul_assoc]
    exact he' _ _ _
def butterfly (a b w : C) : C×C := let t:=mul b w; (add a t,sub a t)
theorem butterfly_even_sum (a b w : C) :
    add (butterfly a b w).1 (butterfly a b w).2=scale a 2 := by
  unfold butterfly add sub scale;cases a;cases b;cases w;simp [mul];constructor <;> omega
theorem butterfly_odd_difference (a b w : C) :
    sub (butterfly a b w).1 (butterfly a b w).2=scale (mul b w) 2 := by
  unfold butterfly add sub scale;cases a;cases b;cases w;simp [mul];constructor <;> omega
theorem butterfly_conjugation (a b w : C) (hw : w.re*w.re+w.im*w.im=1) :
    mul (sub (butterfly a b w).1 (butterfly a b w).2) (conj w)=scale b 2 := by
  rw [butterfly_odd_difference]
  cases b;cases w;simp [mul,conj,scale] at *;constructor <;> grind
theorem radix2_upper_bin (x weight u : Nat→C) (w : C) (n : Nat)
    (he : ∀ j<n,weight (2*j)=u j)
    (ho : ∀ j<n,weight (2*j+1)=mul (neg w) (u j)) :
    sumC (fun j=>mul (x j) (weight j)) (2*n)=
      (butterfly (sumC (fun j=>mul (x (2*j)) (u j)) n)
        (sumC (fun j=>mul (x (2*j+1)) (u j)) n) w).2 := by
  rw [radix2_decomposition x weight u (neg w) n he ho]
  unfold butterfly
  rw [mul_comm (neg w),mul_neg,add_neg_eq_sub]
theorem radix2_lower_bin (x weight u : Nat→C) (w : C) (n : Nat)
    (he : ∀ j<n,weight (2*j)=u j)
    (ho : ∀ j<n,weight (2*j+1)=mul w (u j)) :
    sumC (fun j=>mul (x j) (weight j)) (2*n)=
      (butterfly (sumC (fun j=>mul (x (2*j)) (u j)) n)
        (sumC (fun j=>mul (x (2*j+1)) (u j)) n) w).1 := by
  rw [radix2_decomposition x weight u w n he ho]
  unfold butterfly
  rw [mul_comm w]
/- Exact model of AVX packed lane multiplication, not an instruction proof. -/
def packedMul (b0 b1 w0 w1 : C) : C×C :=
    (⟨b0.re*w0.re+b0.im*(-w0.im),b0.im*w0.re+b0.re*w0.im⟩,
     ⟨b1.re*w1.re+b1.im*(-w1.im),b1.im*w1.re+b1.re*w1.im⟩)
theorem packed_lane_equivalence (b0 b1 w0 w1 : C) :
    packedMul b0 b1 w0 w1=(mul b0 w0,mul b1 w1) := by
  cases b0;cases b1;cases w0;cases w1;simp [packedMul,mul];constructor <;> constructor <;> grind
def butterflies : Nat→Nat
  | 0 => 0
  | k+1 => 2*butterflies k+2^k
theorem butterfly_count (k : Nat) : 2*butterflies k=k*2^k := by
  induction k with
  | zero => rfl
  | succ k ih =>
    rw [butterflies]
    have he : 2*(2*butterflies k+2^k)=2*(2*butterflies k)+2*2^k := by omega
    rw [he,ih,Nat.pow_succ];grind
/- Fixed-width bit-order reversal spec; actual iterative carry loop
   separately tested, not a Lean implementation-equivalence proof. -/
def reverseBits : Nat→Nat→Nat
  | 0,_ => 0
  | k+1,x => (x%2)*2^k+reverseBits k (x/2)
theorem reverse_bits_bound (k x : Nat) : reverseBits k x<2^k := by
  induction k generalizing x with
  | zero => simp [reverseBits]
  | succ k ih =>
    have h:=ih (x/2)
    have hm : x%2=0 ∨ x%2=1 := by omega
    rw [reverseBits,Nat.pow_succ]
    rcases hm with hm|hm <;> rw [hm] <;> omega
theorem reverse_bit_word_length (l : List Bool) : l.reverse.length=l.length := List.length_reverse
theorem reverse_bit_word_involution (l : List Bool) : l.reverse.reverse=l := List.reverse_reverse l
end MathKit.Radix2FFT
