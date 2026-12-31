import Std
namespace MathKit.PropositionalProof
inductive Formula where
| falsity
| atom (i : Nat)
| conj (a b : Formula)
| disj (a b : Formula)
| imp (a b : Formula)
deriving DecidableEq, Repr
inductive Proof where
| assume (i : Nat)
| impI (a : Formula) (p : Proof)
| impE (p q : Proof)
| andI (p q : Proof)
| andL (p : Proof)
| andR (p : Proof)
| orL (p : Proof) (b : Formula)
| orR (a : Formula) (p : Proof)
| orE (p l r : Proof)
| falseE (a : Formula) (p : Proof)
deriving Repr
def infer (ctx : List Formula) : Proof → Option Formula
| .assume i => ctx[i]?
| .impI a p => (infer (a::ctx) p).map (.imp a)
| .impE p q =>
  match infer ctx p, infer ctx q with
  | some (.imp a b), some c => if a=c then some b else none
  | _,_ => none
| .andI p q =>
  match infer ctx p, infer ctx q with
  | some a,some b => some (.conj a b)
  | _,_ => none
| .andL p =>
  match infer ctx p with
  | some (.conj a _) => some a
  | _ => none
| .andR p =>
  match infer ctx p with
  | some (.conj _ b) => some b
  | _ => none
| .orL p b => (infer ctx p).map (fun a=>.disj a b)
| .orR a p => (infer ctx p).map (.disj a)
| .orE p l r =>
  match infer ctx p with
  | some (.disj a b) =>
    match infer (a::ctx) l,infer (b::ctx) r with
    | some x,some y => if x=y then some x else none
    | _,_ => none
  | _ => none
| .falseE a p =>
  match infer ctx p with
  | some .falsity => some a
  | _ => none
def Sem (v : Nat→Prop) : Formula→Prop
| .falsity => False
| .atom i => v i
| .conj a b => Sem v a ∧ Sem v b
| .disj a b => Sem v a ∨ Sem v b
| .imp a b => Sem v a → Sem v b
def Holds (v : Nat→Prop) (ctx : List Formula) : Prop := ∀ a∈ctx, Sem v a
theorem holds_cons (v : Nat→Prop) (ctx : List Formula) (a : Formula)
    (h : Holds v ctx) (ha : Sem v a) : Holds v (a::ctx) := by
  intro b hb
  rcases List.mem_cons.mp hb with he|hm
  · subst b;exact ha
  · exact h b hm
theorem assume_sound (v : Nat→Prop) (ctx : List Formula) (i : Nat) (f : Formula)
    (h : ctx[i]?=some f) (hc : Holds v ctx) : Sem v f := by
  exact hc f (List.mem_of_getElem? h)
theorem infer_sound (v : Nat→Prop) (p : Proof) (ctx : List Formula) (f : Formula)
    (h : infer ctx p=some f) (hc : Holds v ctx) : Sem v f := by
  induction p generalizing ctx f with
  | assume i =>
    exact assume_sound v ctx i f h hc
  | impI a p ih =>
    cases hp:infer (a::ctx) p with
    | none => simp [infer,hp] at h
    | some b =>
      simp [infer,hp] at h
      subst f
      intro ha
      exact ih (a::ctx) b hp (holds_cons v ctx a hc ha)
  | impE p q ihp ihq =>
    cases hp:infer ctx p with
    | none => simp [infer,hp] at h
    | some a =>
      cases hq:infer ctx q with
      | none => cases a <;> simp [infer,hp,hq] at h
      | some b =>
        cases a <;> simp [infer,hp,hq] at h
        case imp a c =>
          rcases h with ⟨heq,hf⟩
          subst b;subst f
          exact (ihp ctx (.imp a c) hp hc) (ihq ctx a hq hc)
  | andI p q ihp ihq =>
    cases hp:infer ctx p with
    | none => simp [infer,hp] at h
    | some a =>
      cases hq:infer ctx q with
      | none => simp [infer,hp,hq] at h
      | some b =>
        simp [infer,hp,hq] at h
        subst f
        exact ⟨ihp ctx a hp hc,ihq ctx b hq hc⟩
  | andL p ih =>
    cases hp:infer ctx p with
    | none => simp [infer,hp] at h
    | some a =>
      cases a <;> simp [infer,hp] at h
      case conj a b =>
        subst f
        exact (ih ctx (.conj a b) hp hc).1
  | andR p ih =>
    cases hp:infer ctx p with
    | none => simp [infer,hp] at h
    | some a =>
      cases a <;> simp [infer,hp] at h
      case conj a b =>
        subst f
        exact (ih ctx (.conj a b) hp hc).2
  | orL p b ih =>
    cases hp:infer ctx p with
    | none => simp [infer,hp] at h
    | some a =>
      simp [infer,hp] at h
      subst f
      exact Or.inl (ih ctx a hp hc)
  | orR a p ih =>
    cases hp:infer ctx p with
    | none => simp [infer,hp] at h
    | some b =>
      simp [infer,hp] at h
      subst f
      exact Or.inr (ih ctx b hp hc)
  | orE p l r ihp ihl ihr =>
    cases hp:infer ctx p with
    | none => simp [infer,hp] at h
    | some d =>
      cases d <;> simp [infer,hp] at h
      case disj a b =>
        cases hl:infer (a::ctx) l with
        | none => simp [hl] at h
        | some x =>
          cases hr:infer (b::ctx) r with
          | none => simp [hl,hr] at h
          | some y =>
            simp [hl,hr] at h
            rcases h with ⟨heq,hf⟩
            subst y;subst f
            rcases ihp ctx (.disj a b) hp hc with ha|hb
            · exact ihl (a::ctx) x hl (holds_cons v ctx a hc ha)
            · exact ihr (b::ctx) x hr (holds_cons v ctx b hc hb)
  | falseE a p ih =>
    cases hp:infer ctx p with
    | none => simp [infer,hp] at h
    | some b =>
      cases b <;> simp [infer,hp] at h
      case falsity =>
        subst f
        exact False.elim (ih ctx .falsity hp hc)
def check (ctx : List Formula) (goal : Formula) (p : Proof) : Bool :=
    infer ctx p == some goal
theorem checker_sound (v : Nat→Prop) (ctx : List Formula) (goal : Formula) (p : Proof)
    (h : check ctx goal p=true) (hc : Holds v ctx) : Sem v goal := by
  have hi : infer ctx p=some goal := by simpa [check] using h
  exact infer_sound v p ctx goal hi hc
def evalBool (v : Nat→Bool) : Formula→Bool
| .falsity => false
| .atom i => v i
| .conj a b => evalBool v a && evalBool v b
| .disj a b => evalBool v a || evalBool v b
| .imp a b => !evalBool v a || evalBool v b
theorem bool_sem (v : Nat→Bool) (f : Formula) :
    evalBool v f=true ↔ Sem (fun i=>v i=true) f := by
  induction f with
  | falsity => simp [evalBool,Sem]
  | atom i => rfl
  | conj a b ha hb => simp [evalBool,Sem,ha,hb]
  | disj a b ha hb => simp [evalBool,Sem,ha,hb]
  | imp a b ha hb =>
    cases h1:evalBool v a <;> cases h2:evalBool v b <;>
      simp_all [evalBool,Sem]
def valuation (mask i : Nat) : Bool := mask.testBit i
def counterAt (ctx : List Formula) (goal : Formula) (mask : Nat) : Bool :=
    ctx.all (evalBool (valuation mask)) && !evalBool (valuation mask) goal
def counterSearch (ctx : List Formula) (goal : Formula) : Option Nat :=
    (List.range 256).find? (counterAt ctx goal)
theorem counter_sound (ctx : List Formula) (goal : Formula) (mask : Nat)
    (h : counterAt ctx goal mask=true) :
    Holds (fun i=>valuation mask i=true) ctx ∧ ¬Sem (fun i=>valuation mask i=true) goal := by
  simp [counterAt,List.all_eq_true] at h
  constructor
  · intro f hf
    exact (bool_sem _ f).mp (h.1 f hf)
  · intro hg
    have he := (bool_sem _ goal).mpr hg
    simp [he] at h
theorem search_sound (ctx : List Formula) (goal : Formula) (mask : Nat)
    (h:counterSearch ctx goal=some mask) :
    Holds (fun i=>valuation mask i=true) ctx ∧ ¬Sem (fun i=>valuation mask i=true) goal := by
  exact counter_sound ctx goal mask (List.find?_some h)
theorem search_none (ctx : List Formula) (goal : Formula) (h:counterSearch ctx goal=none)
    (mask : Nat) (hm:mask<256) : counterAt ctx goal mask=false := by
  unfold counterSearch at h
  have hn := (List.find?_eq_none.mp h) mask (List.mem_range.mpr hm)
  cases he : counterAt ctx goal mask
  · rfl
  · contradiction
theorem proof_counter_incompatible (ctx : List Formula) (goal : Formula) (p : Proof) (mask : Nat)
    (hp:check ctx goal p=true) (hc:counterAt ctx goal mask=true) : False := by
  have he := counter_sound ctx goal mask hc
  exact he.2 (checker_sound _ ctx goal p hp he.1)
def nodes : Proof → Nat
| .assume _ => 1
| .impI _ p | .andL p | .andR p | .orL p _ | .orR _ p | .falseE _ p => 1+nodes p
| .impE p q | .andI p q => 1+nodes p+nodes q
| .orE p l r => 1+nodes p+nodes l+nodes r
theorem nodes_positive (p : Proof) : 0<nodes p := by cases p <;> simp [nodes] <;> omega
example : check [] (.imp (.conj (.atom 0) (.atom 1)) (.atom 0)) (.impI (.conj (.atom 0) (.atom 1)) (.andL (.assume 0)))=true := by decide
example : check [] (.atom 0) (.assume 0)=false := by decide
example : counterSearch [.atom 0] (.atom 1)=some 1 := by decide
example : counterSearch [] (.disj (.atom 0) (.imp (.atom 0) .falsity))=none := by decide
end MathKit.PropositionalProof
