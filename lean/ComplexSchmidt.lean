import Std
namespace MathKit.ComplexSchmidt
open Lean.Grind
variable {K : Type} [Field K]
structure Z (K : Type) where
  re : K
  im : K
  deriving DecidableEq
def zero : Z K := ⟨0,0⟩
def add (a b : Z K) : Z K := ⟨a.re+b.re,a.im+b.im⟩
def neg (a : Z K) : Z K := ⟨-a.re,-a.im⟩
def sub (a b : Z K) : Z K := add a (neg b)
def mul (a b : Z K) : Z K := ⟨a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re⟩
def conj (a : Z K) : Z K := ⟨a.re,-a.im⟩
def norm (a : Z K) := a.re*a.re+a.im*a.im
def scale (k : K) (a : Z K) : Z K := ⟨k*a.re,k*a.im⟩

theorem norm_mul (a b : Z K) : norm (mul a b)=norm a*norm b := by
  simp [norm,mul]; grind
theorem norm_conj (a : Z K) : norm (conj a)=norm a := by simp [norm,conj]; grind
theorem norm_scale (k : K) (a : Z K) : norm (scale k a)=k*k*norm a := by simp [norm,scale]; grind
theorem norm_add (a b : Z K) :
    norm (add a b)=norm a+norm b+2*(mul a (conj b)).re := by simp [norm,add,mul,conj]; grind

abbrev Column (K : Type) := Z K × Z K
def aa : List (Column K) → K
 | []=>0 | (x,_)::xs=>norm x+aa xs
def bb : List (Column K) → K
 | []=>0 | (_,y)::xs=>norm y+bb xs
def gg : List (Column K) → Z K
 | []=>zero | (x,y)::xs=>add (mul x (conj y)) (gg xs)
def determinant (xs : List (Column K)) := aa xs*bb xs-norm (gg xs)
def minor (x y : Column K) := norm (sub (mul x.1 y.2) (mul x.2 y.1))
def crossMinors (x : Column K) : List (Column K) → K
 | []=>0 | y::ys=>minor x y+crossMinors x ys
def allMinors : List (Column K) → K
 | []=>0 | x::xs=>crossMinors x xs+allMinors xs

theorem minor_expansion (x y : Column K) :
    minor x y=norm x.1*norm y.2+norm x.2*norm y.1-
       2*(mul (mul x.1 (conj x.2)) (conj (mul y.1 (conj y.2)))).re := by
  simp [minor,norm,sub,add,neg,mul,conj]; grind

theorem crossMinors_expansion (x : Column K) (ys : List (Column K)) :
    crossMinors x ys=norm x.1*bb ys+norm x.2*aa ys-
       2*(mul (mul x.1 (conj x.2)) (conj (gg ys))).re := by
  induction ys with
  | nil => simp [crossMinors,aa,bb,gg,zero,mul,conj]; grind
  | cons y ys ih =>
    cases y with
    | mk a b =>
      rw [crossMinors,minor_expansion,ih]
      simp [aa,bb,gg,add,mul,conj]; grind

theorem determinant_minors (xs : List (Column K)) : determinant xs=allMinors xs := by
  induction xs with
  | nil => simp [determinant,aa,bb,gg,zero,norm,allMinors]; grind
  | cons x xs ih =>
    cases x with
    | mk a b =>
      rw [allMinors,crossMinors_expansion,← ih]
      simp [determinant,aa,bb,gg,norm,add,mul,conj]; grind

theorem trace_discriminant (a d : K) (z : Z K) :
    (a+d)*(a+d)-4*(a*d-norm z)=(a-d)*(a-d)+4*norm z := by grind

theorem spectrum_sum (large small tr det : K)
    (hroot : large*large-tr*large+det=0) (hprod : large*small=det)
    (hnz : large≠0) : large+small=tr := by grind

theorem spectrum_purity (large small tr det : K)
    (ht : large+small=tr) (hd : large*small=det) :
    large*large+small*small=tr*tr-2*det := by grind

/- Exact eigenvector reference using the non-cancelling large-component
   branch, before numerical normalization. Hermitian [[a,z],[conj z,d]]. -/
def matvec (a d : K) (z u v : Z K) :=
  (add (scale a u) (mul z v),add (mul (conj z) u) (scale d v))
def eigenLeft (a d delta : K) (z : Z K) : Z K × Z K :=
  (⟨delta+a-d,0⟩,scale 2 (conj z))
def eigenRight (a d delta : K) (z : Z K) : Z K × Z K :=
  (scale 2 z,⟨delta-a+d,0⟩)
theorem eigenLeft_correct (a d delta lambda : K) (z : Z K)
    (h : delta*delta=(a-d)*(a-d)+4*norm z) (hl : 2*lambda=a+d+delta) :
    matvec a d z (eigenLeft a d delta z).1 (eigenLeft a d delta z).2 =
      (scale lambda (eigenLeft a d delta z).1,scale lambda (eigenLeft a d delta z).2) := by
  simp [matvec,eigenLeft,scale,add,mul,conj,norm] at *; grind

theorem eigenRight_correct (a d delta lambda : K) (z : Z K)
    (h : delta*delta=(a-d)*(a-d)+4*norm z) (hl : 2*lambda=a+d+delta) :
    matvec a d z (eigenRight a d delta z).1 (eigenRight a d delta z).2 =
      (scale lambda (eigenRight a d delta z).1,scale lambda (eigenRight a d delta z).2) := by
  simp [matvec,eigenRight,scale,add,mul,conj,norm] at *; grind

def orthogonal (u v : Z K) : Z K × Z K := (neg (conj v),conj u)
theorem orthogonal_inner (u v : Z K) :
    add (mul (conj u) (orthogonal u v).1) (mul (conj v) (orthogonal u v).2)=zero := by
  simp [orthogonal,add,mul,conj,neg,zero]; grind
theorem orthogonal_norm (u v : Z K) :
    norm (orthogonal u v).1+norm (orthogonal u v).2=norm u+norm v := by
  simp [orthogonal,norm,conj,neg]; grind

/- Reconstruction of a supplied column by the two orthogonal directions
   [u,v] and [-conj v,conj u], conditional on unit normalization. -/
def project (u v x y : Z K) : Z K := add (mul (conj u) x) (mul (conj v) y)
theorem project_complete (u v x y : Z K) (h : norm u+norm v=1) :
    add (mul u (project u v x y)) (mul (orthogonal u v).1 (project (orthogonal u v).1 (orthogonal u v).2 x y))=x ∧
    add (mul v (project u v x y)) (mul (orthogonal u v).2 (project (orthogonal u v).1 (orthogonal u v).2 x y))=y := by
  cases x; cases y; simp [project,orthogonal,add,mul,conj,neg,norm] at *; grind

theorem projected_energy (u v c : Z K) (h : norm u+norm v=1) :
    norm (mul u c)+norm (mul v c)=norm c := by
  rw [norm_mul,norm_mul]; grind

def rowEnergy : List (Z K) → K | []=>0 | x::xs=>norm x+rowEnergy xs
def outerEnergy (u v : Z K) : List (Z K) → K
 | []=>0 | c::cs=>norm (mul u c)+norm (mul v c)+outerEnergy u v cs
theorem outerEnergy_unit (u v : Z K) (cs : List (Z K)) (h : norm u+norm v=1) :
    outerEnergy u v cs=rowEnergy cs := by
  induction cs with
  | nil=>rfl
  | cons c cs ih=>rw [outerEnergy,projected_energy u v c h,ih,rowEnergy]

theorem truncation_tail (u v : Z K) (cs : List (Z K)) (s : K)
    (h : norm u+norm v=1) (hc : rowEnergy cs=1) :
    outerEnergy u v (cs.map (scale s))=s*s := by
  rw [outerEnergy_unit u v _ h]
  have he : ∀ xs : List (Z K), rowEnergy (xs.map (scale s))=s*s*rowEnergy xs := by
    intro xs; induction xs with
    | nil=>simp [rowEnergy]; grind
    | cons x xs ih=>change norm (scale s x)+rowEnergy (xs.map (scale s))=s*s*(norm x+rowEnergy xs)
                    rw [norm_scale,ih]; grind
  rw [he,hc]; grind

theorem rational_norm_nonnegative (z : Z Rat) : 0 ≤ norm z := by
  have hs (a : Rat) : 0 ≤ a*a := by
    rcases Rat.le_total (a:=0) (b:=a) with h|h
    · exact Rat.mul_nonneg h h
    · have hn : 0 ≤ -a := by grind
      have hp := Rat.mul_nonneg hn hn
      have he : (-a)*(-a)=a*a := by grind
      rwa [he] at hp
  exact Rat.add_nonneg (hs z.re) (hs z.im)

theorem rational_minor_sum_nonnegative (xs : List (Column Rat)) : 0 ≤ allMinors xs := by
  have hx : ∀ (x : Column Rat) (ys : List (Column Rat)), 0 ≤ crossMinors x ys := by
    intro x ys; induction ys with
    | nil => simp [crossMinors]
    | cons y ys ih =>
      exact Rat.add_nonneg (rational_norm_nonnegative _) ih
  induction xs with
  | nil => simp [allMinors]
  | cons x xs ih => exact Rat.add_nonneg (hx x xs) ih

theorem rational_gram_det_nonnegative (xs : List (Column Rat)) : 0 ≤ determinant xs := by
  rw [determinant_minors]; exact rational_minor_sum_nonnegative xs

/- Exact integer/rational reference cases, evaluated by kernel. -/
def bell : List (Column Rat) := [(⟨1,0⟩,⟨0,0⟩),(⟨0,0⟩,⟨0,1⟩)]
theorem bell_gram : aa bell=1 ∧ bb bell=1 ∧ gg bell=zero ∧ determinant bell=1 := by decide +kernel
def rankOne : List (Column Rat) := [(⟨1,0⟩,⟨0,1⟩)]
theorem rankOne_det : determinant rankOne=0 := by decide +kernel

def minorCount : Nat → Nat
 | 0=>0 | n+1=>n+minorCount n
theorem minorCount_twice (n : Nat) : 2*minorCount n+n=n*n := by
  induction n with
  | zero=>rfl
  | succ n ih=>simp [minorCount,Nat.add_mul,Nat.mul_add]; omega

end MathKit.ComplexSchmidt
