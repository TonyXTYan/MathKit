import Std
namespace MathKit.ComplexTheorems
open Lean.Grind
abbrev Gaussian := Int×Int
def ga (a b : Gaussian) : Gaussian := (a.1+b.1,a.2+b.2)
def gm (a b : Gaussian) : Gaussian := (a.1*b.1-a.2*b.2,a.1*b.2+a.2*b.1)
def gs (a : Gaussian) (s : Int) : Gaussian := (a.1*s,a.2*s)
def eval (z : Gaussian) : List Gaussian → Gaussian
| [] => (0,0)
| c::cs => ga c (gm z (eval z cs))
def addHead (c : Gaussian) : List Gaussian → List Gaussian
| [] => [c]
| x::xs => ga c x :: xs
def linear (a : Gaussian) : List Gaussian → List Gaussian
| [] => []
| c::cs => gm a c :: addHead c (linear a cs)
def shift (a : Gaussian) : List Gaussian → List Gaussian
| [] => []
| c::cs => addHead c (linear a (shift a cs))
theorem addHead_eval (c z : Gaussian) (cs : List Gaussian) :
    eval z (addHead c cs)=ga c (eval z cs) := by
  cases cs with
  | nil =>
    rcases c with ⟨x,y⟩;rcases z with ⟨u,v⟩
    simp [eval,addHead,ga,gm]
  | cons x xs =>
    rcases c with ⟨c1,c2⟩;rcases x with ⟨x1,x2⟩;rcases z with ⟨z1,z2⟩
    cases h : eval (z1,z2) xs
    simp [eval,addHead,ga,gm,h]
    grind
theorem linear_eval (a z : Gaussian) (cs : List Gaussian) :
    eval z (linear a cs)=gm (ga a z) (eval z cs) := by
  induction cs with
  | nil =>
    rcases a with ⟨a1,a2⟩;rcases z with ⟨z1,z2⟩;simp [linear,eval,ga,gm]
  | cons c cs ih =>
    simp only [linear,eval,addHead_eval,ih]
    rcases a with ⟨a1,a2⟩;rcases z with ⟨z1,z2⟩;rcases c with ⟨c1,c2⟩
    cases h : eval (z1,z2) cs
    simp [ga,gm]
    grind
theorem shift_eval (a z : Gaussian) (cs : List Gaussian) :
    eval z (shift a cs)=eval (ga a z) cs := by
  induction cs with
  | nil => rfl
  | cons c cs ih =>
    simp only [shift,addHead_eval,linear_eval,ih,eval]
theorem linear_nonempty (a c : Gaussian) (cs : List Gaussian) :
    linear a (c::cs)≠[] := by simp [linear]
theorem addHead_length (c : Gaussian) (cs : List Gaussian) :
    (addHead c cs).length = max 1 cs.length := by cases cs <;> simp [addHead]
theorem linear_length (a c : Gaussian) (cs : List Gaussian) :
    (linear a (c::cs)).length=(c::cs).length+1 := by
  induction cs generalizing c with
  | nil => simp [linear,addHead]
  | cons x xs ih =>
    change (gm a c :: addHead c (linear a (x::xs))).length=(c::x::xs).length+1
    simp only [List.length_cons,addHead_length]
    have h := ih x
    change (linear a (x::xs)).length=xs.length+1+1 at h
    rw [h]
    omega
theorem shift_length (a : Gaussian) (cs : List Gaussian) : (shift a cs).length=cs.length := by
  induction cs with
  | nil => rfl
  | cons c cs ih =>
    cases h : shift a cs with
    | nil =>
      rw [h] at ih
      simp at ih
      simp [shift,h,linear,addHead,ih]
    | cons x xs =>
      have hl := linear_length a x xs
      rw [h] at ih
      simp only [shift,h,addHead_length]
      rw [hl]
      simp only [List.length_cons] at ih ⊢
      omega
def factorial : Nat → Nat
| 0 => 1
| n+1 => (n+1)*factorial n
def coefficient (a : Gaussian) (cs : List Gaussian) (k : Nat) : Gaussian :=
  (shift a cs)[k]?.getD (0,0)
def derivative (a : Gaussian) (cs : List Gaussian) (k : Nat) : Gaussian :=
  gs (coefficient a cs k) (factorial k)
def normalizedIntegral (a : Gaussian) (cs : List Gaussian) (k : Nat) (w : Int) : Gaussian :=
  gs (coefficient a cs k) w
theorem normalization_reversal (a : Gaussian) (cs : List Gaussian) (k : Nat) (w : Int) :
    normalizedIntegral a cs k (-w)=gs (normalizedIntegral a cs k w) (-1) := by
  cases h : coefficient a cs k
  simp [normalizedIntegral,h,gs]
  grind
theorem normalization_winding_add (a : Gaussian) (cs : List Gaussian) (k : Nat) (u v : Int) :
    normalizedIntegral a cs k (u+v)=ga (normalizedIntegral a cs k u) (normalizedIntegral a cs k v) := by
  cases h : coefficient a cs k
  simp [normalizedIntegral,h,ga,gs]
  grind
theorem canceled_multiplicity (z p : Int) :
    (z-min z p)-(p-min z p)=z-p := by omega
theorem weighted_cancellation (z p c w : Int) :
    (z-c)*w-(p-c)*w=(z-p)*w := by grind
theorem net_winding (z p w : Int) :
    z*w-p*w=(z-p)*w := by grind
def branchSign (sheet : Int) : Int := if sheet%2=0 then 1 else -1
theorem sheet_compose (s u v : Int) : (s+u)+v=s+(u+v) := by omega
theorem sign_squared (s : Int) : branchSign s*branchSign s=1 := by
  unfold branchSign
  split <;> decide
theorem sign_compose (s w : Int) : branchSign (s+w)=branchSign s*branchSign w := by
  unfold branchSign
  by_cases hs:s%2=0 <;> by_cases hw:w%2=0
  · have h:(s+w)%2=0 := by omega
    simp [hs,hw,h]
  · have h:(s+w)%2≠0 := by omega
    simp [hs,hw,h]
  · have h:(s+w)%2≠0 := by omega
    simp [hs,hw,h]
  · have h:(s+w)%2=0 := by omega
    simp [hs,hw,h]
example : shift (1,1) [(1,0),(2,0),(1,0)] = [(3,4),(4,2),(1,0)] := by decide
example : derivative (1,1) [(1,0),(2,0),(1,0)] 2 = (2,0) := by decide
example : normalizedIntegral (1,1) [(1,0),(2,0),(1,0)] 1 (-2)=(-8,-4) := by decide
-- Conservative bound on Gaussian component L1 norm for degree 8 and center |a|₁≤64.
example : (9:Nat)*2^8*64^8*2*10^6*40320*256 < 2^127 := by decide
end MathKit.ComplexTheorems
