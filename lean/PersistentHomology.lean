import Std
namespace MathKit.PersistentHomology
def combine : List Nat → Nat → Nat → Nat
| [],_,_ => 0
| v::vs,c,j => (if c.testBit j then v else 0) ^^^ combine vs c (j+1)
theorem combine_xor (vs : List Nat) (a b j : Nat) :
    combine vs (a ^^^ b) j = combine vs a j ^^^ combine vs b j := by
  induction vs generalizing j with
  | nil => simp [combine]
  | cons v vs ih =>
    simp only [combine,Nat.testBit_xor,ih]
    have hc (a b c : Nat) : a ^^^ (b ^^^ c)=b ^^^ (a ^^^ c) := by
      rw [←Nat.xor_assoc,Nat.xor_comm a b,Nat.xor_assoc]
    cases ha : a.testBit j <;> cases hb : b.testBit j <;>
      simp [Bool.xor,Nat.xor_assoc,hc]
    rw [←Nat.xor_assoc v v _,Nat.xor_self,Nat.zero_xor]
theorem combine_zero (vs : List Nat) (j : Nat) : combine vs 0 j=0 := by
  induction vs generalizing j with
  | nil => rfl
  | cons v vs ih => simp [combine,ih]
def leading (p v : Nat) : Prop := v.testBit p=true ∧ ∀ i>p,v.testBit i=false
def bounded (p v : Nat) : Prop := ∀ i≥p,v.testBit i=false
theorem pivot_descent (p v w : Nat) (hv : leading p v) (hw : leading p w) :
    bounded p (v ^^^ w) := by
  intro i hi
  rw [Nat.testBit_xor]
  by_cases h:i=p
  · subst i; simp [hv.1,hw.1]
  · have hgt : i>p := by omega
    simp [hv.2 i hgt,hw.2 i hgt]
abbrev Slot := Option (Nat × Nat)
def valid (cols : List Nat) : List Slot → Prop
| [] => True
| none::xs => valid cols xs
| some (r,c)::xs => (leading xs.length r ∧ combine cols c 0=r) ∧ valid cols xs
-- Descending scan visits every possible pivot at most once.
def scan : List Slot → Nat → Nat → Nat × Nat
| [],r,c => (r,c)
| b::bs,r,c =>
  if r.testBit bs.length then
    match b with
    | none => (r,c)
    | some (w,k) => scan bs (r ^^^ w) (c ^^^ k)
  else scan bs r c
theorem scan_companion (cols : List Nat) (bs : List Slot) (r c : Nat)
    (hv : valid cols bs) (hc : combine cols c 0=r) :
    combine cols (scan bs r c).2 0=(scan bs r c).1 := by
  induction bs generalizing r c with
  | nil => exact hc
  | cons b bs ih =>
    cases b with
    | none =>
      unfold scan
      split
      · exact hc
      · exact ih r c hv hc
    | some z =>
      rcases z with ⟨w,k⟩
      simp only [valid] at hv
      unfold scan
      split
      · apply ih _ _ hv.2
        rw [combine_xor,hc,hv.1.2]
      · exact ih _ _ hv.2 hc
def active (birth : Int) (death : Option Int) (level : Int) : Bool :=
    decide (birth ≤ level) && (match death with | none => true | some d => decide (level < d))
theorem ephemeral_inactive (b l : Int) : active b (some b) l = false := by
  unfold active
  by_cases h:b≤l <;> simp [h] <;> omega
theorem infinite_active (b l : Int) : active b none l = decide (b≤l) := by simp [active]
theorem finite_active (b d l : Int) : active b (some d) l=true ↔ b≤l ∧ l<d := by simp [active]
def cycleCheck (cols : List Nat) (rep : Nat) : Bool := combine cols rep 0 == 0
def finiteCheck (cols : List Nat) (rep wit : Nat) : Bool :=
    cycleCheck cols rep && (combine cols wit 0 == rep)
theorem finite_certificate (cols : List Nat) (rep wit : Nat)
    (h : finiteCheck cols rep wit=true) :
    combine cols rep 0=0 ∧ combine cols wit 0=rep := by
  simpa [finiteCheck,cycleCheck] using h
theorem kernel_closed (cols : List Nat) (a b : Nat)
    (ha : combine cols a 0=0) (hb : combine cols b 0=0) :
    combine cols (a ^^^ b) 0=0 := by rw [combine_xor,ha,hb]; decide
example : finiteCheck [0,0,0,3,5,6,56] 56 64=true := by decide
example : scan [none,some (2,4),none] 2 8=(0,12) := by decide
end MathKit.PersistentHomology
