import Std

/- Exact finite reference for the bounded layer adapter and conditional
   backpropagation. Not a Float64 or general neural-training proof. -/
namespace MathKit.DigitDepth
open Lean.Grind

def sumN (f : Nat→Rat) : Nat→Rat
  | 0 => 0
  | n+1 => sumN f n+f n

theorem sum_congr (f g : Nat→Rat) (n : Nat) (h : ∀ i,i<n→f i=g i) :
    sumN f n=sumN g n := by
  induction n with
  | zero => rfl
  | succ n ih => rw [sumN,sumN,ih (by intro i hi; exact h i (by omega)),h n (by omega)]

theorem sum_add (f g : Nat→Rat) (n : Nat) :
    sumN (fun i=>f i+g i) n=sumN f n+sumN g n := by
  induction n with
  | zero => simp [sumN]; grind
  | succ n ih => simp only [sumN,ih]; grind

theorem sum_mul (a : Rat) (f : Nat→Rat) (n : Nat) :
    sumN (fun i=>a*f i) n=a*sumN f n := by
  induction n with
  | zero => simp [sumN]
  | succ n ih => simp only [sumN,ih]; grind

theorem sum_zero (n : Nat) : sumN (fun _=>0) n=0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [sumN,ih]; grind

theorem sum_swap (f : Nat→Nat→Rat) (m n : Nat) :
    sumN (fun i=>sumN (f i) n) m=sumN (fun j=>sumN (fun i=>f i j) m) n := by
  induction m with
  | zero => simp only [sumN];rw [sum_zero]
  | succ m ih =>
    simp only [sumN] at *
    rw [ih]
    rw [sum_add]

def rowDot (w x : List Rat) : Rat := (w.zip x).foldl (fun a p=>a+p.1*p.2) 0
def affineRows (rows : List (List Rat×Rat)) (x : List Rat) : List Rat :=
  rows.map (fun (w,b)=>rowDot w x+b)
def blockedRows (rows : List (List Rat×Rat)) (x : List Rat) : List Rat :=
  affineRows (rows.take 16) x ++ affineRows (rows.drop 16) x

theorem affine_length (rows : List (List Rat×Rat)) (x : List Rat) :
    (affineRows rows x).length=rows.length := by simp [affineRows]

theorem block_affine_equivalence (rows : List (List Rat×Rat)) (x : List Rat) :
    blockedRows rows x=affineRows rows x := by
  unfold blockedRows affineRows
  rw [←List.map_append,List.take_append_drop]

theorem block_length (rows : List (List Rat×Rat)) (x : List Rat) :
    (blockedRows rows x).length=rows.length := by rw [block_affine_equivalence,affine_length]

theorem block_operation_budget (n d : Nat) (h:n≤20) :
    min 16 n*d+(n-min 16 n)*d=n*d ∧ n-min 16 n≤4 := by
  have hm:min 16 n≤n:=Nat.min_le_right _ _
  constructor
  · rw [←Nat.add_mul]
    congr 1
    omega
  · omega

def relu (z : Rat) : Rat := if z>0 then z else 0
def mask (z : Rat) : Rat := if z>0 then 1 else 0

theorem relu_at_zero : relu 0=0∧mask 0=0 := by decide

theorem relu_local_active (z dz t : Rat) (h:z>0) (h2:z+t*dz>0) :
    relu (z+t*dz)=relu z+t*(mask z*dz) := by
  simp only [relu,mask,ite_eq_left h,ite_eq_left h2]
  grind

theorem relu_local_inactive (z dz t : Rat) (h:z<0) (h2:z+t*dz<0) :
    relu (z+t*dz)=relu z+t*(mask z*dz) := by
  have a:¬z>0:=by grind
  have b:¬z+t*dz>0:=by grind
  simp only [relu,mask,ite_eq_right a,ite_eq_right b]
  grind

def affineJvp (d : Nat) (w dw x dx : Nat→Rat) (db : Rat) :=
  sumN (fun j=>dw j*x j+w j*dx j) d+db

theorem affine_exact_direction (d : Nat) (w dw x dx : Nat→Rat) (b db t : Rat) :
    sumN (fun j=>(w j+t*dw j)*(x j+t*dx j)) d+(b+t*db)=
      sumN (fun j=>w j*x j) d+b+t*affineJvp d w dw x dx db+
      t*t*sumN (fun j=>dw j*dx j) d := by
  unfold affineJvp
  have h:=sum_congr (fun j=>(w j+t*dw j)*(x j+t*dx j))
    (fun j=>(w j*x j+t*(dw j*x j+w j*dx j))+t*t*(dw j*dx j)) d (by intro j _; grind)
  rw [h,sum_add,sum_add,sum_mul,sum_mul]
  grind

def backwardInput (k : Nat) (w : Nat→Nat→Rat) (g : Nat→Rat) (j : Nat) :=
  sumN (fun i=>g i*w i j) k

theorem affine_adjoint (k d : Nat) (w dw : Nat→Nat→Rat) (x dx g db : Nat→Rat) :
    sumN (fun i=>g i*affineJvp d (w i) (dw i) x dx (db i)) k =
      sumN (fun i=>sumN (fun j=>(g i*x j)*dw i j) d) k+
      sumN (fun j=>backwardInput k w g j*dx j) d+
      sumN (fun i=>g i*db i) k := by
  unfold affineJvp backwardInput
  have h:=sum_congr (fun i=>g i*(sumN (fun j=>dw i j*x j+w i j*dx j) d+db i))
    (fun i=>(sumN (fun j=>(g i*x j)*dw i j) d+sumN (fun j=>(g i*w i j)*dx j) d)+g i*db i) k (by
      intro i _
      rw [sum_add]
      have a:=sum_mul (g i) (fun j=>dw i j*x j) d
      have b:=sum_mul (g i) (fun j=>w i j*dx j) d
      have a2:=sum_congr (fun j=>g i*(dw i j*x j)) (fun j=>(g i*x j)*dw i j) d (by intro j _;grind)
      have b2:=sum_congr (fun j=>g i*(w i j*dx j)) (fun j=>(g i*w i j)*dx j) d (by intro j _;grind)
      grind)
  rw [h,sum_add,sum_add,sum_swap (fun i j=>(g i*w i j)*dx j)]
  have h2:=sum_congr (fun j=>sumN (fun i=>(g i*w i j)*dx j) k)
    (fun j=>sumN (fun i=>g i*w i j) k*dx j) d (by
      intro j _
      have a:=sum_mul (dx j) (fun i=>g i*w i j) k
      have b:=sum_congr (fun i=>(g i*w i j)*dx j) (fun i=>dx j*(g i*w i j)) k (by intro i _;grind)
      grind)
  rw [h2]

theorem relu_mask_adjoint (n : Nat) (z g dz : Nat→Rat) :
    sumN (fun i=>g i*(mask (z i)*dz i)) n=
      sumN (fun i=>(g i*mask (z i))*dz i) n :=
  sum_congr _ _ n (by intro i _;grind)

theorem probability_normalization (n : Nat) (q : Nat→Rat) (hn:sumN q n≠0) :
    sumN (fun i=>q i/(sumN q n)) n=1 := by
  have h:=sum_mul (sumN q n)⁻¹ q n
  have e:=sum_congr (fun i=>q i/(sumN q n)) (fun i=>(sumN q n)⁻¹*q i) n (by intro i _;grind)
  rw [e,h]
  exact Rat.inv_mul_cancel _ hn

theorem batch_mean_linear (n : Nat) (f g : Nat→Rat) :
    sumN (fun i=>f i+g i) n/(n:Rat)=sumN f n/(n:Rat)+sumN g n/(n:Rat) := by
  rw [sum_add]
  grind

def step (w grad eta : Rat) : Rat := w-eta*grad
theorem update_difference (w grad eta : Rat) : step w grad eta-w=-(eta*grad) := by
  unfold step
  grind

theorem gradient_direction (n : Nat) (grad : Nat→Rat) (eta : Rat) (h:0≤eta) :
    sumN (fun i=>grad i*(-eta*grad i)) n≤0 := by
  induction n with
  | zero => simp [sumN]
  | succ n ih =>
    simp only [sumN]
    have q:0≤grad n*grad n:=by
      by_cases h:0≤grad n
      · exact Rat.mul_nonneg h h
      · have e:0≤-grad n:=by grind
        have p:=Rat.mul_nonneg e e
        grind
    have p:=Rat.mul_nonneg h q
    grind

end MathKit.DigitDepth
