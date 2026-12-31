import Std
namespace MathKit.UniformConvergence
open Lean.Grind
def factorial : Nat → Nat
| 0 => 1
| n+1 => (n+1)*factorial n
def choose : Nat → Nat → Nat
| 0,0 => 1
| 0,_+1 => 0
| _+1,0 => 1
| n+1,k+1 => choose n k+choose n (k+1)
def contribution (n m d p k : Nat) : Int :=
  if k*d<m then
    (if k%2=0 then 1 else -1)*(choose n k : Int)*((m-k*d : Nat):Int)^p
  else 0
def sumPower (n m d p : Nat) : Int :=
  ((List.range (n+1)).map (contribution n m d p)).foldl (·+·) 0
def lawDen (n d : Nat) : Int := (factorial n:Int)*(d:Int)^n
def cdfNumerator (n m d : Nat) : Int :=
  if m=0 then 0 else if d≤m then lawDen n d else sumPower n (n*m) d n
def survivalNumerator (n m d : Nat) : Int := lawDen n d-cdfNumerator n m d
def pdfNumerator (n m d : Nat) : Int :=
  if m=0 then (if n=1 then 1 else 0) else if d≤m then 0
  else if n=1 then 1 else (n:Int)*sumPower n (n*m) d (n-1)
def pdfDen (n d : Nat) : Int := if n=1 then 1 else lawDen (n-1) d
theorem factorial_positive (n : Nat) : 0<factorial n := by
  induction n with
  | zero => decide
  | succ n ih => simp [factorial,ih]
theorem contribution_inactive (n m d p k : Nat) (h : m≤k*d) :
    contribution n m d p k=0 := by simp [contribution,show ¬ k*d<m by omega]
theorem sum_count (n : Nat) : (List.range (n+1)).length=n+1 := by simp
theorem cdf_zero (n d : Nat) : cdfNumerator n 0 d=0 := by simp [cdfNumerator]
theorem cdf_one (n d : Nat) (h : d≠0) : cdfNumerator n d d=lawDen n d := by simp [cdfNumerator,h]
theorem complementary_mass (n m d : Nat) :
    cdfNumerator n m d+survivalNumerator n m d=lawDen n d := by
  unfold survivalNumerator; omega
theorem certified_range (n m d : Nat) (hlo : 0≤cdfNumerator n m d)
    (hhi : cdfNumerator n m d≤lawDen n d) :
    0≤survivalNumerator n m d ∧ survivalNumerator n m d≤lawDen n d := by
  unfold survivalNumerator;omega
-- Explicit exact cases, kernel evaluated, not a proof of the entire volume theorem.
example : cdfNumerator 2 1 2=4 := by decide
example : lawDen 2 2=8 := by decide
example : pdfNumerator 2 1 2=4 := by decide
example : pdfDen 2 2=2 := by decide
example : cdfNumerator 3 1 3=27 := by decide
example : lawDen 3 3=162 := by decide
example : cdfNumerator 10 1 2*2=lawDen 10 2 := by decide
variable {K : Type} [Field K]
def affine (a b p : K) := (1-p)*a+p*b
theorem affine_lower (a b : K) : affine a b 0=a := by unfold affine;grind
theorem affine_upper (a b : K) : affine a b 1=b := by unfold affine;grind
theorem affine_inverse (a b p : K) (h : b-a≠0) :
    (affine a b p-a)/(b-a)=p := by unfold affine;grind
theorem variance_mean (n v s : K) (h : n≠0) (hs : s=n*v) : s/(n*n)=v/n := by grind
theorem variance_copied (n v s : K) (h : n≠0) (hs : s=n*n*v) : s/(n*n)=v := by grind
-- Prefix accumulator exact midpoint numerator bounds and deterministic concatenation.
def prefixSum : List Nat → Nat
| [] => 0
| x::xs => x+prefixSum xs
theorem prefix_append (xs ys : List Nat) : prefixSum (xs++ys)=prefixSum xs+prefixSum ys := by
  induction xs with
  | nil => simp [prefixSum]
  | cons x xs ih => simp [prefixSum,ih,Nat.add_assoc]
theorem prefix_bound (xs : List Nat) (d : Nat) (h : ∀ x∈xs,x≤d) :
    prefixSum xs≤xs.length*d := by
  induction xs with
  | nil => simp [prefixSum]
  | cons x xs ih =>
    have hx := h x (by simp)
    have ht : ∀ y∈xs,y≤d := by intro y hy; exact h y (by simp [hy])
    have hb := ih ht
    simp only [prefixSum,List.length_cons,Nat.add_mul]
    omega
theorem threshold_event (s n d m grid : Nat) (_hn : n>0) (_hg : grid>0) (_hd : d>0) :
    s*d≤m*(n*grid) ↔ s*d≤m*n*grid := by
  simp [Nat.mul_assoc]
def chebTerm (w x e : Rat) := if e^2≤x^2 then w else 0
theorem finite_cheb_atom (w x e : Rat) (hw : 0≤w) :
    e^2*chebTerm w x e≤w*x^2 := by
  unfold chebTerm
  split
  · rename_i h
    have hmul := Rat.mul_le_mul_of_nonneg_right h hw
    have eq : x^2*w=w*x^2 := by grind
    rw [eq] at hmul
    exact hmul
  · have hx : 0≤x^2 := by
      by_cases hp : 0≤x
      · exact Rat.pow_nonneg hp
      · have hn : 0≤-x := by grind
        have hh := Rat.mul_nonneg hn hn
        have eq : (-x)*(-x)=x^2 := by grind
        rwa [eq] at hh
    have hm := Rat.mul_nonneg hw hx
    have hz : e^2*0=0 := by grind
    rw [hz];exact hm
def weightedTail (e : Rat) : List (Rat × Rat) → Rat
| [] => 0
| (w,x)::xs => chebTerm w x e+weightedTail e xs
def weightedSecond : List (Rat × Rat) → Rat
| [] => 0
| (w,x)::xs => w*x^2+weightedSecond xs
theorem finite_chebyshev_sum (e : Rat) (xs : List (Rat × Rat))
    (h : ∀ p∈xs, 0≤p.1) : e^2*weightedTail e xs≤weightedSecond xs := by
  induction xs with
  | nil => simp [weightedTail,weightedSecond]
  | cons p xs ih =>
    rcases p with ⟨w,x⟩
    have hw := h (w,x) (by simp)
    have ht : ∀ p∈xs,0≤p.1 := by intro p hp; exact h p (by simp [hp])
    have ha := finite_cheb_atom w x e hw
    have hb := ih ht
    simp only [weightedTail,weightedSecond]
    have he : e^2*(chebTerm w x e+weightedTail e xs)=e^2*chebTerm w x e+e^2*weightedTail e xs := by grind
    rw [he]
    grind
example : (2:Nat)^10*(10*128)^10 < 2^127 := by decide
example : (10:Nat)*2^10*(10*128)^9 < 2^127 := by decide
example : factorial 10 = 3628800 := by decide
end MathKit.UniformConvergence
