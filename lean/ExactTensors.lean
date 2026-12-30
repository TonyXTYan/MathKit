import Std
open Lean.Grind
namespace MathKit.ExactTensors

-- Exact rational finite summation; the dimensions of each contraction are typed.
def sum : (n : Nat) → (Fin n → Rat) → Rat
  | 0, _ => 0
  | n+1, f => sum n (fun i => f i.castSucc) + f (Fin.last n)

theorem sum_add (n : Nat) (f g : Fin n → Rat) :
    sum n (fun i => f i + g i) = sum n f + sum n g := by
  induction n with
  | zero => simp [sum] <;> grind
  | succ n ih => simp only [sum]; rw [ih]; grind

theorem sum_mul_left (n : Nat) (a : Rat) (f : Fin n → Rat) :
    sum n (fun i => a*f i) = a*sum n f := by
  induction n with
  | zero => simp [sum] <;> grind
  | succ n ih => simp only [sum]; rw [ih]; grind

theorem sum_mul_right (n : Nat) (a : Rat) (f : Fin n → Rat) :
    sum n (fun i => f i*a) = sum n f*a := by
  simp only [show (fun i => f i*a) = (fun i => a*f i) from funext fun i => by grind]
  rw [sum_mul_left]
  grind

theorem sum_congr (n : Nat) (f g : Fin n → Rat) (h : ∀ i, f i = g i) :
    sum n f = sum n g := congrArg (sum n) (funext h)

theorem sum_nonneg (n : Nat) (f : Fin n → Rat) (h : ∀ i, 0 ≤ f i) :
    0 ≤ sum n f := by
  induction n with
  | zero => simp [sum] <;> grind
  | succ n ih => simp only [sum]; exact Rat.add_nonneg (ih _ (fun i => h i.castSucc)) (h (Fin.last n))

theorem sum_zero (n : Nat) : sum n (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [sum, ih] <;> grind

theorem sum_swap (m n : Nat) (f : Fin m → Fin n → Rat) :
    sum m (fun i => sum n (f i)) = sum n (fun j => sum m (fun i => f i j)) := by
  induction m with
  | zero => simp only [sum]; rw [sum_zero]
  | succ m ih =>
    simp only [sum]
    rw [sum_add, ih]

abbrev Mat (m n : Nat) := Fin m → Fin n → Rat

def transpose (a : Mat m n) : Mat n m := fun i j => a j i
def contract (a : Mat m k) (b : Mat k n) : Mat m n :=
  fun i j => sum k (fun l => a i l*b l j)
def trace (a : Mat n n) : Rat := sum n (fun i => a i i)
def gram (a : Mat m n) : Mat m m := contract a (transpose a)
def commutator (a b : Mat n n) : Mat n n := fun i j => contract a b i j - contract b a i j

theorem transpose_twice (a : Mat m n) : transpose (transpose a) = a := rfl
theorem gram_symmetric (a : Mat m n) (i j : Fin m) :
    gram a i j = gram a j i := by
  apply sum_congr
  intro l
  grind [transpose]

theorem square_nonneg (x : Rat) : 0 ≤ x*x := by
  cases (Rat.le_total : 0 ≤ x ∨ x ≤ 0) with
  | inl h => exact Rat.mul_nonneg h h
  | inr h =>
    have hn : 0 ≤ -x := by grind
    have hp := Rat.mul_nonneg hn hn
    grind

theorem gram_diagonal_nonneg (a : Mat m n) (i : Fin m) : 0 ≤ gram a i i := by
  apply sum_nonneg
  intro l
  exact square_nonneg _

theorem trace_cyclic (a : Mat m n) (b : Mat n m) :
    trace (contract a b) = trace (contract b a) := by
  unfold trace contract
  rw [sum_swap]
  apply sum_congr
  intro j
  apply sum_congr
  intro i
  grind

theorem reduced_trace_equal (a : Mat m n) : trace (gram a) = trace (gram (transpose a)) := by
  unfold gram
  rw [transpose_twice, trace_cyclic]

theorem gram_quadratic_nonneg (a : Mat m n) (v : Fin m → Rat) :
    0 ≤ sum m (fun i => sum m (fun j => v i * gram a i j * v j)) := by
  -- Rearrange the finite contractions to a sum of squares.
  have h : (sum m (fun i => sum m (fun j => v i * gram a i j * v j))) =
      sum n (fun k => (sum m (fun i => v i * a i k)) * (sum m (fun j => v j * a j k))) := by
    calc
      _ = sum m (fun i => sum m (fun j => sum n (fun k => v i * a i k * (v j * a j k)))) := by
        apply sum_congr; intro i
        apply sum_congr; intro j
        unfold gram contract transpose
        rw [← sum_mul_left, ← sum_mul_right]
        apply sum_congr; intro k; grind
      _ = sum n (fun k => sum m (fun i => sum m (fun j => v i*a i k*(v j*a j k)))) := by
        calc
          _ = sum m (fun i => sum n (fun k => sum m (fun j => v i*a i k*(v j*a j k)))) := by
            apply sum_congr; intro i; rw [sum_swap]
          _ = _ := sum_swap _ _ _
      _ = _ := by
        apply sum_congr; intro k
        rw [← sum_mul_right]
        apply sum_congr; intro i
        rw [sum_mul_left]
  rw [h]
  apply sum_nonneg
  intro k
  exact square_nonneg _


theorem sum_sub (n : Nat) (f g : Fin n → Rat) :
    sum n (fun i => f i - g i) = sum n f - sum n g := by
  induction n with
  | zero => simp [sum] <;> grind
  | succ n ih => simp only [sum]; rw [ih]; grind

theorem commutator_trace_zero (a b : Mat n n) : trace (commutator a b) = 0 := by
  unfold trace commutator
  rw [sum_sub]
  have h := trace_cyclic a b
  unfold trace at h
  grind

def krausGram (ks : Fin r → Mat m n) (a : Mat n p) : Mat m m :=
  fun i j => sum r (fun t => gram (contract (ks t) a) i j)

def completeness (ks : Fin r → Mat m n) : Mat n n :=
  fun i j => sum r (fun t => contract (transpose (ks t)) (ks t) i j)

theorem kraus_gram_symmetric (ks : Fin r → Mat m n) (a : Mat n p) (i j : Fin m) :
    krausGram ks a i j = krausGram ks a j i := by
  apply sum_congr
  intro t
  exact gram_symmetric _ _ _

theorem kraus_gram_quadratic_nonneg (ks : Fin r → Mat m n) (a : Mat n p) (v : Fin m → Rat) :
    0 ≤ sum m (fun i => sum m (fun j => v i * krausGram ks a i j * v j)) := by
  have h : (sum m (fun i => sum m (fun j => v i * krausGram ks a i j * v j))) =
      sum r (fun t => sum m (fun i => sum m (fun j => v i * gram (contract (ks t) a) i j * v j))) := by
    calc
      _ = sum m (fun i => sum m (fun j => sum r (fun t => v i * gram (contract (ks t) a) i j * v j))) := by
        apply sum_congr; intro i
        apply sum_congr; intro j
        unfold krausGram
        rw [← sum_mul_left, ← sum_mul_right]
      _ = sum m (fun i => sum r (fun t => sum m (fun j => v i * gram (contract (ks t) a) i j * v j))) := by
        apply sum_congr; intro i; rw [sum_swap]
      _ = _ := sum_swap _ _ _
  rw [h]
  apply sum_nonneg
  intro t
  exact gram_quadratic_nonneg _ _

theorem trace_kraus_sum (ks : Fin r → Mat m n) (a : Mat n p) :
    trace (krausGram ks a) = sum r (fun t => trace (gram (contract (ks t) a))) := by
  unfold trace krausGram
  exact sum_swap _ _ _

-- Kronecker on paired indices: no arithmetic index can leave the typed shape.
def kron (a : Mat m n) (b : Mat p q) :
    (Fin m × Fin p) → (Fin n × Fin q) → Rat :=
  fun i j => a i.1 j.1 * b i.2 j.2

theorem kron_transpose (a : Mat m n) (b : Mat p q) (i : Fin n × Fin q) (j : Fin m × Fin p) :
    kron (transpose a) (transpose b) i j = kron a b j i := rfl

theorem kron_mixed_product (a : Mat m k) (b : Mat p l) (c : Mat k n) (d : Mat l q)
    (i : Fin m × Fin p) (j : Fin n × Fin q) :
    sum k (fun u => sum l (fun v => kron a b i (u,v) * kron c d (u,v) j)) =
      kron (contract a c) (contract b d) i j := by
  unfold kron contract
  rw [← sum_mul_right]
  apply sum_congr; intro u
  rw [← sum_mul_left]
  apply sum_congr; intro v
  grind


theorem contract_assoc (a : Mat m n) (b : Mat n p) (c : Mat p q) :
    contract (contract a b) c = contract a (contract b c) := by
  funext i j
  unfold contract
  calc
    _ = sum p (fun k => sum n (fun l => a i l * b l k * c k j)) := by
      apply sum_congr; intro k; rw [sum_mul_right]
    _ = sum n (fun l => sum p (fun k => a i l * b l k * c k j)) := sum_swap _ _ _
    _ = _ := by
      apply sum_congr; intro l; rw [← sum_mul_left]
      apply sum_congr; intro k; grind

theorem transpose_contract (a : Mat m n) (b : Mat n p) :
    transpose (contract a b) = contract (transpose b) (transpose a) := by
  funext i j; apply sum_congr; intro k; grind [transpose]

theorem sum_diagonal (n : Nat) (f : Fin n → Rat) (i : Fin n) :
    sum n (fun j => if i=j then f j else 0) = f i := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih =>
    refine Fin.lastCases ?_ (fun k => ?_) i
    · simp only [sum]
      have hz : (fun (j : Fin n) => if Fin.last n = j.castSucc then f j.castSucc else 0) = fun _ => 0 := by
        funext j
        have h : Fin.last n ≠ j.castSucc := by
          intro he; have hh := congrArg Fin.val he; simp at hh; omega
        simp [h]
      rw [hz,sum_zero]; grind
    · simp only [sum, Fin.castSucc_inj]
      have h : k.castSucc ≠ Fin.last n := by
        intro he; have hh := congrArg Fin.val he; simp at hh; omega
      rw [ite_eq_right h, ih]; grind

theorem completeness_trace_preserving (ks : Fin r → Mat m n) (a : Mat n p) (s : Rat)
    (h : ∀ i j, completeness ks i j = if i=j then s else 0) :
    trace (krausGram ks a) = s * trace (gram a) := by
  rw [trace_kraus_sum]
  have hs : ∀ t, trace (gram (contract (ks t) a)) =
      trace (contract (contract (transpose (ks t)) (ks t)) (gram a)) := by
    intro t
    unfold gram
    rw [transpose_contract, contract_assoc, ← contract_assoc a (transpose a) (transpose (ks t)), trace_cyclic, contract_assoc, trace_cyclic]
  calc
    _ = sum r (fun t => trace (contract (contract (transpose (ks t)) (ks t)) (gram a))) := sum_congr _ _ _ hs
    _ = trace (contract (completeness ks) (gram a)) := by
      unfold trace contract completeness
      rw [sum_swap]
      apply sum_congr; intro i
      rw [sum_swap]
      apply sum_congr; intro j
      rw [sum_mul_right]
      rfl
    _ = s * trace (gram a) := by
      unfold trace contract
      rw [← sum_mul_left]
      apply sum_congr; intro i
      calc
        _ = sum n (fun j => if i=j then s*gram a j i else 0) := by
          apply sum_congr; intro j; rw [h]; split <;> grind
        _ = s * gram a i i := sum_diagonal _ _ _

end MathKit.ExactTensors
