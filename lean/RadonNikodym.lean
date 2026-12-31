import Std
namespace MathKit.RadonNikodym
open Lean.Grind

structure Atom where
 mu : Rat
 nu : Rat
 f : Rat

def ac (a : Atom) : Rat := if a.mu>0 then a.nu else 0
def singular (a : Atom) : Rat := if a.mu=0 then a.nu else 0
def density (mu nu : Rat) : Option Rat := if mu=0 then none else some (nu/mu)

def transferred (a : Atom) : Rat :=
 match density a.mu a.nu with
 | none=>0
 | some r=>r*a.mu*a.f

theorem atom_split (a : Atom) (h : 0≤a.mu) : ac a+singular a=a.nu := by
 unfold ac singular;split <;> split <;> grind

theorem ac_nonnegative (a : Atom) (h : 0≤a.nu) : 0≤ac a := by unfold ac;split <;> grind
theorem singular_nonnegative (a : Atom) (h : 0≤a.nu) : 0≤singular a := by unfold singular;split <;> grind
theorem ac_zero_on_null (a : Atom) (h : a.mu=0) : ac a=0 := by unfold ac;split <;> grind
theorem singular_zero_on_positive (a : Atom) (h : 0<a.mu) : singular a=0 := by simp [singular];grind
theorem singular_support_null (a : Atom) (h : singular a≠0) : a.mu=0 := by unfold singular at h;split at h <;> grind

theorem decomposition_unique (a : Atom) (b s : Rat) (h : 0≤a.mu) (hs : b+s=a.nu)
 (hb : a.mu=0 → b=0) (hsg : 0<a.mu → s=0) : b=ac a ∧ s=singular a := by
 unfold ac singular
 by_cases hz : a.mu=0
 · simp [hz,hb hz];grind
 · have hp : 0<a.mu := by grind
   simp [hz,hp,hsg hp];grind

theorem transfer_atom (a : Atom) (h : 0≤a.mu) : transferred a=ac a*a.f := by
 unfold transferred density ac
 by_cases hz : a.mu=0
 · simp [hz]
 · have hp : 0<a.mu := by grind
   simp [hz,hp];grind

def sumBy : List Atom → (Atom→Rat) → Rat
 | [],_=>0
 | a::l,f=>f a+sumBy l f

theorem sum_add (l : List Atom) (f g : Atom→Rat) :
 sumBy l (fun a=>f a+g a)=sumBy l f+sumBy l g := by
 induction l with
 | nil=>simp [sumBy];grind
 | cons a l ih=>simp only [sumBy,ih];grind

theorem total_mass_split (l : List Atom) (h : ∀ a∈l,0≤a.mu) :
 sumBy l (fun a=>a.nu)=sumBy l ac+sumBy l singular := by
 induction l with
 | nil=>simp [sumBy];grind
 | cons a l ih=>
   have ha:=atom_split a (h a (by simp))
   have hl:=ih (fun b hb=>h b (by simp [hb]))
   simp only [sumBy];grind

theorem signed_integral_split (l : List Atom) (h : ∀ a∈l,0≤a.mu) :
 sumBy l (fun a=>a.nu*a.f)=sumBy l (fun a=>ac a*a.f)+sumBy l (fun a=>singular a*a.f) := by
 induction l with
 | nil=>simp [sumBy];grind
 | cons a l ih=>
   have ha:=atom_split a (h a (by simp))
   have hl:=ih (fun b hb=>h b (by simp [hb]))
   simp only [sumBy];grind

theorem signed_density_transfer (l : List Atom) (h : ∀ a∈l,0≤a.mu) :
 sumBy l transferred=sumBy l (fun a=>ac a*a.f) := by
 induction l with
 | nil=>rfl
 | cons a l ih=>
   simp only [sumBy,transfer_atom a (h a (by simp)),ih (fun b hb=>h b (by simp [hb]))]

def firstFailure : List Atom→Option Nat
 | []=>none
 | a::l=>if a.mu=0 ∧ a.nu>0 then some 0 else (firstFailure l).map Nat.succ

def acHolds (l : List Atom) : Prop := ∀ a∈l,a.mu=0 → ¬(a.nu>0)

theorem witness_none_iff (l : List Atom) : firstFailure l=none ↔ acHolds l := by
 induction l with
 | nil=>simp [firstFailure,acHolds]
 | cons a l ih=>
   unfold firstFailure acHolds
   by_cases h : a.mu=0 ∧ a.nu>0
   · simp [h,List.mem_cons]
   · simp [h,Option.map_eq_none_iff,ih,acHolds,List.mem_cons] <;> grind

theorem witness_sound (l : List Atom) (i : Nat) (h : firstFailure l=some i) :
 ∃ a, l[i]?=some a ∧ a.mu=0 ∧ a.nu>0 := by
 induction l generalizing i with
 | nil=>simp [firstFailure] at h
 | cons a l ih=>
   by_cases ha : a.mu=0 ∧ a.nu>0
   · simp [firstFailure,ha] at h
     subst i;exact ⟨a,rfl,ha⟩
   · simp [firstFailure,ha] at h
     cases he : firstFailure l with
     | none=>simp [he] at h
     | some j=>
       simp [he] at h
       subst i
       obtain ⟨b,hb,h0,hp⟩:=ih j he
       exact ⟨b,hb,h0,hp⟩

def productDensity (mu nu rho : Rat) : Option Rat :=
 match density mu nu,density nu rho with
 | none,_=>none
 | some _,none=>some 0
 | some a,some b=>some (a*b)

theorem chain_density (mu nu rho : Rat) (_h1 : mu=0→nu=0) (h2 : nu=0→rho=0) :
 productDensity mu nu rho=density mu rho := by
 unfold productDensity density
 by_cases hm : mu=0
 · simp [hm]
 · by_cases hn : nu=0
   · simp [hm,hn,h2 hn];grind
   · simp [hm,hn];grind

theorem chain_zero_extension (mu nu rho : Rat) (hm : mu≠0) (hn : nu=0) (h : nu=0→rho=0) :
 productDensity mu nu rho=some 0 := by
 rw [chain_density mu nu rho (by intro x;contradiction) h]
 simp [density,hm,h hn];grind

def spikeValue (n xp xd : Nat) : Nat :=
 if 0<xp ∧ n*xp<xd then n else 0

def pointwiseWitness (xp xd : Nat) : Nat :=
 if xp=0 then 1 else (xd+xp-1)/xp

theorem spike_zero_after_threshold (n xp xd : Nat) (h : xd≤n*xp) : spikeValue n xp xd=0 := by
 unfold spikeValue;split <;> omega

theorem spike_zero_origin (n xd : Nat) : spikeValue n 0 xd=0 := by simp [spikeValue]

theorem witness_threshold (xp xd : Nat) (hp : 0<xp) (hd : 0<xd) :
 xd≤pointwiseWitness xp xd*xp := by
 unfold pointwiseWitness
 simp [Nat.ne_of_gt hp]
 have hmod:=Nat.mod_lt (xd+xp-1) hp
 have hdiv:=Nat.mod_add_div (xd+xp-1) xp
 rw [Nat.mul_comm xp] at hdiv
 omega

theorem spike_eventual_zero (n xp xd : Nat) (hd : 0<xd) (h : pointwiseWitness xp xd≤n) :
 spikeValue n xp xd=0 := by
 by_cases hz : xp=0
 · subst xp;exact spike_zero_origin n xd
 · have hp : 0<xp := by omega
   have h1:=witness_threshold xp xd hp hd
   have h2:=Nat.mul_le_mul_right xp h
   exact spike_zero_after_threshold n xp xd (Nat.le_trans h1 h2)

def supportMeasure (n : Rat) := 1/n
def spikeIntegral (n : Rat) := n*supportMeasure n
def spikeL2Squared (n : Rat) := n*n*supportMeasure n

theorem constant_spike_integral (n : Rat) (h : n≠0) : spikeIntegral n=1 := by
 unfold spikeIntegral supportMeasure;grind
theorem spike_l2 (n : Rat) (h : n≠0) : spikeL2Squared n=n := by
 unfold spikeL2Squared supportMeasure;grind

def strictSuperlevel (n ep ed : Nat) : Rat :=
 if n*ed>ep then 1/(n:Rat) else 0

theorem superlevel_equal_empty (n ed : Nat) : strictSuperlevel n (n*ed) ed=0 := by simp [strictSuperlevel]

def dyadicOrder (j : Nat) : Rat := (2:Rat)^j
def dyadicRight (j : Nat) : Rat := 1/dyadicOrder j
def dyadicLeft (j : Nat) : Rat := 1/dyadicOrder (j+1)

theorem dyadic_right_left (j : Nat) : dyadicRight (j+1)=dyadicLeft j := rfl

theorem dyadic_nonzero (j : Nat) : dyadicOrder j≠0 := by
 induction j with
 | zero=>simp [dyadicOrder]
 | succ j ih=>
   have h : dyadicOrder (j+1)=2*dyadicOrder j := by unfold dyadicOrder;simp [Rat.pow_succ];grind
   rw [h];grind

theorem dyadic_block_lower (j : Nat) :
 dyadicOrder j*(dyadicRight j-dyadicLeft j)=1/2 := by
 have h : dyadicOrder (j+1)=2*dyadicOrder j := by unfold dyadicOrder;simp [Rat.pow_succ];grind
 have hz:=dyadic_nonzero j
 unfold dyadicRight dyadicLeft
 rw [h];grind

def dominatorLower : Nat→Rat
 | 0=>0
 | n+1=>dominatorLower n+1/2

theorem dominator_lower_exact (n : Nat) : dominatorLower n=(n:Rat)/2 := by
 induction n with
 | zero=>simp [dominatorLower];grind
 | succ n ih=>simp only [dominatorLower,ih];grind

end MathKit.RadonNikodym
