import Std
/- Exact finite local-derivative semantics for stored smooth graph rules.
The numeric ports evaluate real elementary coefficients; domain and FP
transcendental correctness are not claimed here. -/
namespace MathKit.SmoothAD
open Lean.Grind
variable {K : Type} [Field K]
structure Jet (K : Type) where
  value : K
  d : K
  dd : K
structure Rule (K : Type) where
  value : K
  p : K
  q : K
  h : K
  k : K
  l : K
def applyRule (r : Rule K) (a b : Jet K) : Jet K :=
  ⟨r.value,r.p*a.d+r.q*b.d,
    r.p*a.dd+r.q*b.dd+r.h*a.d*a.d+2*r.k*a.d*b.d+r.l*b.d*b.d⟩
def conJet (x : K) : Jet K := ⟨x,0,0⟩
def inputJet (x v : K) : Jet K := ⟨x,v,0⟩
/-- Rule is a local C² certificate at the operand primals. Unary rules
    have q=k=l=0. The mixed derivative is shared by both operands. -/
def addRule (a b : K) : Rule K := ⟨a+b,1,1,0,0,0⟩
def subRule (a b : K) : Rule K := ⟨a-b,1,-1,0,0,0⟩
def mulRule (a b : K) : Rule K := ⟨a*b,b,a,0,1,0⟩
def divRule (a b : K) : Rule K := ⟨a/b,1/b,-a/b^2,0,-1/b^2,2*a/b^3⟩
theorem add_chain (a b : Jet K) :
    (applyRule (addRule a.value b.value) a b).dd=a.dd+b.dd := by
  simp [applyRule,addRule]; grind
theorem mul_chain (a b : Jet K) :
    (applyRule (mulRule a.value b.value) a b).dd =
      a.dd*b.value+2*a.d*b.d+a.value*b.dd := by
  simp [applyRule,mulRule]; grind
/-- Quotient derivative satisfies the differentiated product identity. -/
theorem division_chain (a b : Jet K) (hb : b.value ≠ 0) :
    let y:=applyRule (divRule a.value b.value) a b
    y.d*b.value+y.value*b.d=a.d ∧
    y.dd*b.value+2*y.d*b.d+y.value*b.dd=a.dd := by
  dsimp [applyRule,divRule]; constructor <;> grind
/-- Exact truncated Taylor jet (second coefficient represented by dd).
    The multiplication rule matches the first two coefficients, without
    needing the global polynomial expansion. -/
theorem multiplication_jet_coefficients (a b : Jet K) (h2 : (2:K) ≠ 0) :
    let y:=applyRule (mulRule a.value b.value) a b
    y.value=a.value*b.value ∧ y.d=a.d*b.value+a.value*b.d ∧
    y.dd/2=(a.dd/2)*b.value+a.d*b.d+a.value*(b.dd/2) := by
  dsimp [applyRule,mulRule]; repeat' constructor <;> grind

-- Exact dual algebra for tangent-of-reverse. (value, directional change)
abbrev Dual (K : Type) := K × K
def dzero : Dual K := (0,0)
def dadd (a b : Dual K) : Dual K := (a.1+b.1,a.2+b.2)
def dmul (a b : Dual K) : Dual K := (a.1*b.1,a.1*b.2+a.2*b.1)
theorem dadd_zero (x : Dual K) : dadd x dzero=x := by cases x; simp [dadd,dzero]; grind
theorem dzero_add (x : Dual K) : dadd dzero x=x := by cases x; simp [dadd,dzero]; grind
theorem dadd_assoc (a b c : Dual K) : dadd (dadd a b) c=dadd a (dadd b c) := by
  simp [dadd]; constructor <;> grind
theorem dadd_comm (a b : Dual K) : dadd a b=dadd b a := by simp [dadd]; constructor <;> grind
theorem dmul_zero (x : Dual K) : dmul x dzero=dzero := by simp [dmul,dzero]; constructor <;> grind
theorem dzero_mul (x : Dual K) : dmul dzero x=dzero := by simp [dmul,dzero]; constructor <;> grind
theorem dmul_add (a b c : Dual K) : dmul a (dadd b c)=dadd (dmul a b) (dmul a c) := by
  simp [dmul,dadd]; constructor <;> grind
theorem add_dmul (a b c : Dual K) : dmul (dadd a b) c=dadd (dmul a c) (dmul b c) := by
  simp [dmul,dadd]; constructor <;> grind
theorem dmul_assoc (a b c : Dual K) : dmul (dmul a b) c=dmul a (dmul b c) := by
  simp [dmul]; constructor <;> grind
def tangentPair (a : Jet K) : Dual K := (a.d,a.dd)
def leftCoeff (r : Rule K) (a b : Jet K) : Dual K := (r.p,r.h*a.d+r.k*b.d)
def rightCoeff (r : Rule K) (a b : Jet K) : Dual K := (r.q,r.k*a.d+r.l*b.d)
theorem tangent_chain (r : Rule K) (a b : Jet K) :
    tangentPair (applyRule r a b)=
      dadd (dmul (leftCoeff r a b) (tangentPair a)) (dmul (rightCoeff r a b) (tangentPair b)) := by
  simp [tangentPair,applyRule,leftCoeff,rightCoeff,dmul,dadd]; grind

-- Typed DAG snoc tape: operand edges strictly point backwards.
inductive Node (K : Type) (m n : Nat) where
  | con : K → Node K m n
  | input : Fin m → Node K m n
  | rule : Fin n → Fin n → Rule K → Node K m n
inductive Tape (K : Type) (m : Nat) : Nat → Type where
  | empty : Tape K m 0
  | snoc : Tape K m n → Node K m n → Tape K m (n+1)
def evalNode (x v : Fin m→K) (old : Fin n→Jet K) : Node K m n→Jet K
  | .con c=>conJet c
  | .input j=>inputJet (x j) (v j)
  | .rule a b r=>applyRule r (old a) (old b)
def forward (x v : Fin m→K) : Tape K m n→Fin n→Jet K
  | .empty=>Fin.elim0
  | .snoc t op=>let old:=forward x v t;Fin.lastCases (evalNode x v old op) old
theorem prior_preserved (x v : Fin m→K) (t : Tape K m n) (op : Node K m n) (i : Fin n) :
    forward x v (.snoc t op) i.castSucc=forward x v t i := by simp [forward]
theorem last_rule (x v : Fin m→K) (t : Tape K m n) (a b : Fin n) (r : Rule K) :
    forward x v (.snoc t (.rule a b r)) (Fin.last n)=applyRule r (forward x v t a) (forward x v t b) := by simp [forward,evalNode]

def dot : {n : Nat}→(Fin n→Dual K)→(Fin n→Dual K)→Dual K
  | 0,_,_=>dzero
  | n+1,a,b=>dadd (dot (fun i=>a i.castSucc) (fun i=>b i.castSucc)) (dmul (a (Fin.last n)) (b (Fin.last n)))
def bump (a : Fin n→Dual K) (k : Fin n) (v : Dual K) : Fin n→Dual K :=
  fun i=>dadd (a i) (if i=k then v else dzero)
theorem dot_bump (a b : Fin n→Dual K) (k : Fin n) (v : Dual K) :
    dot (bump a k v) b = dadd (dot a b) (dmul v (b k)) := by
  induction n with
  | zero=>exact Fin.elim0 k
  | succ n ih=>
    refine Fin.lastCases ?_ (fun j=>?_) k
    · have h : (fun i : Fin n=>bump a (Fin.last n) v i.castSucc)=(fun i=>a i.castSucc) := by
        funext i
        have hn : i.castSucc ≠ Fin.last n := by
          intro he;have hh:=congrArg Fin.val he;simp at hh;omega
        simp [bump,hn,dadd_zero]
      rw [dot,dot,h]
      simp [bump,add_dmul,dadd_assoc]
    · have h : (fun i : Fin n=>bump a j.castSucc v i.castSucc)=bump (fun i=>a i.castSucc) j v := by
        funext i
        have he : i.castSucc=j.castSucc ↔ i=j := by
          constructor
          · intro he;apply Fin.ext;exact congrArg (fun q : Fin (n+1)=>q.val) he
          · intro he;rw [he]
        simp [bump,he]
      have hn : Fin.last n ≠ j.castSucc := by
        intro he;have hh:=congrArg Fin.val he;simp at hh;omega
      rw [dot,dot,h,ih]
      simp [bump,hn,dadd_zero]
      rw [dadd_assoc,dadd_assoc,dadd_comm (dmul v (b j.castSucc))]

theorem dot_zero (b : Fin n→Dual K) : dot (fun _=>dzero) b=dzero := by
  induction n with
  | zero=>rfl
  | succ n ih=>simp [dot,ih,dzero_mul,dadd_zero]

def reverse (x v : Fin m→K) : Tape K m n→(Fin n→Dual K)→Fin m→Dual K
  | .empty,_=>fun _=>dzero
  | @Tape.snoc _ _ k t op,w=>
    let z:=w (Fin.last k)
    let pre:=fun i : Fin k=>w i.castSucc
    let old:=forward x v t
    match op with
    | .con _=>reverse x v t pre
    | .input i=>bump (reverse x v t pre) i z
    | .rule a b r=>
      reverse x v t (bump (bump pre a (dmul z (leftCoeff r (old a) (old b)))) b (dmul z (rightCoeff r (old a) (old b))))
/-- Full multi-output seed contraction including repeated edges and
    repeated input use; arbitrary dual cotangents. -/
theorem reverse_adjoint (x v : Fin m→K) (t : Tape K m n) (w : Fin n→Dual K) :
    dot (reverse x v t w) (fun j=>(v j,0)) =
      dot w (fun j=>tangentPair (forward x v t j)) := by
  induction t with
  | empty=>simp [reverse,dot,dot_zero]
  | snoc t op ih=>
    cases op with
    | con c=>
      simp [reverse,ih,dot,forward,evalNode,tangentPair,conJet]; rw [show (0,0) = (dzero : Dual K) by rfl, dmul_zero,dadd_zero]
    | input i=>
      rw [reverse,dot_bump,ih,dot]
      simp [forward,evalNode,inputJet,tangentPair]
    | rule a b r=>
      rw [reverse,ih,dot_bump,dot_bump,dot]
      simp only [forward,Fin.lastCases_castSucc,Fin.lastCases_last,evalNode,tangent_chain,dmul_add,dmul_assoc,dadd_assoc]

def cost : Tape K m n → Nat
  | .empty=>0
  | .snoc t _=>cost t+1
omit [Field K] in
theorem cost_nodes (t : Tape K m n) : cost t=n := by induction t <;> simp_all [cost]
def dotReal : {n : Nat}→(Fin n→K)→(Fin n→K)→K
  | 0,_,_=>0
  | n+1,a,b=>dotReal (fun i=>a i.castSucc) (fun i=>b i.castSucc)+a (Fin.last n)*b (Fin.last n)
theorem dot_first (a b : Fin n→Dual K) :
    (dot a b).1=dotReal (fun i=>(a i).1) (fun i=>(b i).1) := by
  induction n with
  | zero=>rfl
  | succ n ih=>simp [dot,dotReal,dadd,dmul,ih]
theorem dot_right_tangent (a : Fin n→Dual K) (b : Fin n→K) :
    (dot a (fun j=>(b j,0))).2=dotReal (fun j=>(a j).2) b := by
  induction n with
  | zero=>rfl
  | succ n ih=>simp [dot,dotReal,dadd,dmul,ih];grind
theorem dot_left_constant (a : Fin n→K) (b : Fin n→Dual K) :
    (dot (fun j=>(a j,0)) b).2=dotReal a (fun j=>(b j).2) := by
  induction n with
  | zero=>rfl
  | succ n ih=>simp [dot,dotReal,dadd,dmul,ih];grind
theorem jvp_vjp (x v : Fin m→K) (t : Tape K m n) (w : Fin n→K) :
    let rev:=reverse x v t (fun j=>(w j,0))
    dotReal (fun j=>(rev j).1) v = dotReal w (fun j=>(forward x v t j).d) := by
  dsimp
  have h:=congrArg Prod.fst (reverse_adjoint x v t (fun j=>(w j,0)))
  rw [dot_first,dot_first] at h
  exact h
theorem hvp_directional_second (x v : Fin m→K) (t : Tape K m n) (w : Fin n→K) :
    let rev:=reverse x v t (fun j=>(w j,0))
    dotReal (fun j=>(rev j).2) v = dotReal w (fun j=>(forward x v t j).dd) := by
  dsimp
  have h:=congrArg Prod.snd (reverse_adjoint x v t (fun j=>(w j,0)))
  rw [dot_right_tangent,dot_left_constant] at h
  exact h
end MathKit.SmoothAD
