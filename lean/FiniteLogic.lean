import Std

/- Exact finite logic. Variable indices refer to the nearest enclosing binder
   (0 is the latest binder). Parsed closed formulae are translated by lexical
   scope. No assertion here treats a finite domain as all integers/reals. -/
namespace MathKit.FiniteLogic

inductive Term where
  | lit : Int → Term
  | var : Nat → Term
  deriving DecidableEq, Repr

def Term.value (env : List Int) : Term → Int
  | .lit n => n
  | .var i => env[i]?.getD 0

inductive Formula where
  | eq : Term → Term → Formula
  | lt : Term → Term → Formula
  | le : Term → Term → Formula
  | neg : Formula → Formula
  | conj : Formula → Formula → Formula
  | disj : Formula → Formula → Formula
  | impl : Formula → Formula → Formula
  | all : List Int → Formula → Formula
  | any : List Int → Formula → Formula
  deriving Repr

def evaluate (env : List Int) : Formula → Bool
  | .eq a b => decide (a.value env = b.value env)
  | .lt a b => decide (a.value env < b.value env)
  | .le a b => decide (a.value env ≤ b.value env)
  | .neg p => !(evaluate env p)
  | .conj p q => evaluate env p && evaluate env q
  | .disj p q => evaluate env p || evaluate env q
  | .impl p q => !(evaluate env p) || evaluate env q
  | .all d p => d.all (fun n => evaluate (n::env) p)
  | .any d p => d.any (fun n => evaluate (n::env) p)

/- Independent proposition semantics, with mathematical quantifiers over
   membership of the explicitly supplied finite domain. -/
def Holds (env : List Int) : Formula → Prop
  | .eq a b => a.value env = b.value env
  | .lt a b => a.value env < b.value env
  | .le a b => a.value env ≤ b.value env
  | .neg p => ¬ Holds env p
  | .conj p q => Holds env p ∧ Holds env q
  | .disj p q => Holds env p ∨ Holds env q
  | .impl p q => Holds env p → Holds env q
  | .all d p => ∀ n ∈ d, Holds (n::env) p
  | .any d p => ∃ n ∈ d, Holds (n::env) p

theorem evaluate_correct (env : List Int) (p : Formula) :
    evaluate env p = true ↔ Holds env p := by
  induction p generalizing env with
  | eq a b => simp [evaluate,Holds]
  | lt a b => simp [evaluate,Holds]
  | le a b => simp [evaluate,Holds]
  | neg p ih => simp [evaluate,Holds,← ih]
  | conj p q hp hq => simp [evaluate,Holds,hp,hq]
  | disj p q hp hq => simp [evaluate,Holds,hp,hq]
  | impl p q hp hq =>
    simp only [evaluate,Holds,Bool.or_eq_true]
    rw [← hp, ← hq]
    cases evaluate env p <;> cases evaluate env q <;> decide
  | all d p ih => simp [evaluate,Holds,List.all_eq_true,ih]
  | any d p ih => simp [evaluate,Holds,List.any_eq_true,ih]

theorem refutation_sound (env : List Int) (p : Formula) :
    evaluate env p = false ↔ ¬ Holds env p := by
  rw [← evaluate_correct]
  cases evaluate env p <;> decide

/- Exact individual witness checker: membership is mandatory, so a
   purported witness outside the stated model cannot be accepted. -/
def witness (env : List Int) (domain : List Int) (p : Formula) (n : Int) : Bool :=
  domain.contains n && evaluate (n::env) p
def counterexample (env : List Int) (domain : List Int) (p : Formula) (n : Int) : Bool :=
  domain.contains n && !(evaluate (n::env) p)

theorem witness_correct (env : List Int) (d : List Int) (p : Formula) (n : Int) :
    witness env d p n = true ↔ n ∈ d ∧ Holds (n::env) p := by
  simp [witness, evaluate_correct]

theorem counterexample_correct (env : List Int) (d : List Int) (p : Formula) (n : Int) :
    counterexample env d p n = true ↔ n ∈ d ∧ ¬ Holds (n::env) p := by
  simp [counterexample, refutation_sound]

theorem witness_sound (env : List Int) (d : List Int) (p : Formula) (n : Int)
    (h : witness env d p n = true) : Holds env (.any d p) := by
  have h' := (witness_correct env d p n).mp h
  exact ⟨n,h'.1,h'.2⟩

theorem counterexample_sound (env : List Int) (d : List Int) (p : Formula) (n : Int)
    (h : counterexample env d p n = true) : ¬ Holds env (.all d p) := by
  have h' := (counterexample_correct env d p n).mp h
  exact fun hAll => h'.2 (hAll n h'.1)

theorem witness_complete (env : List Int) (d : List Int) (p : Formula) :
    evaluate env (.any d p) = true ↔ ∃ n, witness env d p n = true := by
  simp [evaluate_correct,Holds,witness_correct]

theorem counterexample_complete (env : List Int) (d : List Int) (p : Formula) :
    evaluate env (.all d p) = false ↔ ∃ n, counterexample env d p n = true := by
  simp [refutation_sound,Holds,counterexample_correct]

/- Full finite certificate, matching the computational ports modulo named
   binders (the Lean representation uses de Bruijn indices). Every branch
   contains its exact binding value or compared operands. -/
inductive Certificate where
  | atom : Bool → Int → Int → Certificate
  | connective : Bool → List Certificate → Certificate
  | quantifier : Bool → List (Int × Certificate) → Certificate
  deriving Repr

def Certificate.truth : Certificate → Bool
  | .atom b .. | .connective b .. | .quantifier b .. => b

def certify (env : List Int) : Formula → Certificate
  | .eq a b => .atom (decide (a.value env = b.value env)) (a.value env) (b.value env)
  | .lt a b => .atom (decide (a.value env < b.value env)) (a.value env) (b.value env)
  | .le a b => .atom (decide (a.value env ≤ b.value env)) (a.value env) (b.value env)
  | .neg p => let c := certify env p; .connective (!c.truth) [c]
  | .conj p q =>
      let c := certify env p; let d := certify env q
      .connective (c.truth && d.truth) [c,d]
  | .disj p q =>
      let c := certify env p; let d := certify env q
      .connective (c.truth || d.truth) [c,d]
  | .impl p q =>
      let c := certify env p; let d := certify env q
      .connective (!c.truth || d.truth) [c,d]
  | .all dom p =>
      let cs := dom.map (fun n => (n,certify (n::env) p))
      .quantifier (cs.all (fun c => c.2.truth)) cs
  | .any dom p =>
      let cs := dom.map (fun n => (n,certify (n::env) p))
      .quantifier (cs.any (fun c => c.2.truth)) cs

theorem certify_truth (env : List Int) (p : Formula) :
    (certify env p).truth = evaluate env p := by
  induction p generalizing env with
  | eq a b => rfl
  | lt a b => rfl
  | le a b => rfl
  | neg p ih =>
    change (!(certify env p).truth) = !(evaluate env p)
    rw [ih]
  | conj p q hp hq =>
    change ((certify env p).truth && (certify env q).truth) = (evaluate env p && evaluate env q)
    rw [hp,hq]
  | disj p q hp hq =>
    change ((certify env p).truth || (certify env q).truth) = (evaluate env p || evaluate env q)
    rw [hp,hq]
  | impl p q hp hq =>
    change (!(certify env p).truth || (certify env q).truth) = (!evaluate env p || evaluate env q)
    rw [hp,hq]
  | all d p ih =>
    change ((d.map (fun n => (n,certify (n::env) p))).all (fun c => c.2.truth)) = d.all (fun n => evaluate (n::env) p)
    simp only [List.all_map,Function.comp_def]
    congr 1; funext n; rw [ih]
  | any d p ih =>
    change ((d.map (fun n => (n,certify (n::env) p))).any (fun c => c.2.truth)) = d.any (fun n => evaluate (n::env) p)
    simp only [List.any_map,Function.comp_def]
    congr 1; funext n; rw [ih]

theorem certified_true (env : List Int) (p : Formula) (c : Certificate)
    (h : c = certify env p) : c.truth = true ↔ Holds env p := by
  rw [h,certify_truth,evaluate_correct]

theorem certified_false (env : List Int) (p : Formula) (c : Certificate)
    (h : c = certify env p) : c.truth = false ↔ ¬ Holds env p := by
  rw [h,certify_truth,refutation_sound]

/- Exact integer encoding: root truth, tag, arity and all branch/operand
   data. The comparison is decidable using standard list equality. -/
def bit (b : Bool) : Int := if b then 1 else 0

def Certificate.encoding : Certificate → List Int
  | .atom b x y => [bit b,0,x,y]
  | .connective b cs => [bit b,1,Int.ofNat cs.length] ++ cs.flatMap (fun c => c.encoding)
  | .quantifier b cs => [bit b,2,Int.ofNat cs.length] ++ cs.flatMap (fun c => c.1 :: c.2.encoding)
termination_by c => sizeOf c
decreasing_by
  all_goals first
    | decreasing_tactic
    | rename_i h
      have hc := List.sizeOf_lt_of_mem h
      cases c
      simp_all
      omega

theorem encoding_truth (c : Certificate) :
    c.encoding.head? = some (bit c.truth) := by
  cases c <;> simp [Certificate.encoding,Certificate.truth]

theorem bit_injective (a b : Bool) : bit a = bit b → a = b := by
  cases a <;> cases b <;> decide

def checkCertificate (env : List Int) (p : Formula) (c : Certificate) : Bool :=
  decide (c.encoding = (certify env p).encoding)

theorem checker_exact_encoding (env : List Int) (p : Formula) (c : Certificate) :
    checkCertificate env p c = true ↔ c.encoding = (certify env p).encoding := by
  simp [checkCertificate]

theorem checker_truth (env : List Int) (p : Formula) (c : Certificate)
    (h : checkCertificate env p c = true) : c.truth = evaluate env p := by
  have h' := congrArg List.head? ((checker_exact_encoding env p c).mp h)
  rw [encoding_truth,encoding_truth] at h'
  have eq := bit_injective _ _ (Option.some.inj h')
  rwa [certify_truth] at eq

theorem checker_positive (env : List Int) (p : Formula) (c : Certificate)
    (h : checkCertificate env p c = true) (ht : c.truth = true) : Holds env p :=
  (evaluate_correct env p).mp ((checker_truth env p c h).symm.trans ht)

theorem checker_negative (env : List Int) (p : Formula) (c : Certificate)
    (h : checkCertificate env p c = true) (ht : c.truth = false) : ¬ Holds env p :=
  (refutation_sound env p).mp ((checker_truth env p c h).symm.trans ht)

/- Structural recursion terminates in Lean. This exact full-traversal cost
   is the same recurrence as the ports' preflight bound (not a CPU time
   complexity or short-circuit count). -/
def nodeCost : Formula → Nat
  | .eq .. | .lt .. | .le .. => 1
  | .neg p => 1 + nodeCost p
  | .conj p q | .disj p q | .impl p q => 1 + nodeCost p + nodeCost q
  | .all d p | .any d p => 1 + d.length * nodeCost p

theorem nodeCost_positive (p : Formula) : 0 < nodeCost p := by
  cases p <;> simp [nodeCost] <;> omega

theorem universal_empty (env : List Int) (p : Formula) :
    evaluate env (.all [] p) = true := rfl
theorem existential_empty (env : List Int) (p : Formula) :
    evaluate env (.any [] p) = false := rfl

theorem deMorgan_all (env : List Int) (d : List Int) (p : Formula) :
    evaluate env (.neg (.all d p)) = true ↔ evaluate env (.any d (.neg p)) = true := by
  simp [evaluate_correct,Holds]

theorem deMorgan_any (env : List Int) (d : List Int) (p : Formula) :
    evaluate env (.neg (.any d p)) = true ↔ evaluate env (.all d (.neg p)) = true := by
  simp [evaluate_correct,Holds]

theorem implication_contrapositive (env : List Int) (p q : Formula) :
    evaluate env (.impl p q) = true ↔ evaluate env (.impl (.neg q) (.neg p)) = true := by
  simp [evaluate_correct,Holds]
  classical
  exact ⟨fun h hnq hp => hnq (h hp),fun h hp => Classical.byContradiction (fun hnq => h hnq hp)⟩

end MathKit.FiniteLogic

namespace MathKit.FiniteLogic
def swapped : Formula := .any [0,1] (.all [0,1] (.eq (.var 0) (.var 1)))
def genuine : Certificate := certify [] swapped

example : evaluate [] swapped = false := by decide
theorem genuine_accepted : checkCertificate [] swapped genuine = true := by simp [checkCertificate,genuine]
example : checkCertificate [] swapped (.atom true 0 0) = false := by
  cases h : checkCertificate [] swapped (.atom true 0 0)
  · rfl
  · have ht := checker_truth [] swapped (.atom true 0 0) h
    change true = evaluate [] swapped at ht
    have hf : evaluate [] swapped = false := by decide
    rw [hf] at ht
    contradiction
example : ¬ Holds [] swapped := checker_negative [] swapped genuine genuine_accepted (by simp [genuine,certify_truth]; decide)
example : True := by
  fail_if_success have : evaluate [] swapped = true := by decide
  trivial
end MathKit.FiniteLogic
