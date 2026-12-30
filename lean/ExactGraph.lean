import Std
namespace MathKit.ExactGraph
open Lean.Grind

-- Exact rational semantics of the bounded integer graph. Polynomial expressions only.
inductive Expr where
  | con : Rat → Expr
  | var : Nat → Expr
  | add : Expr → Expr → Expr
  | sub : Expr → Expr → Expr
  | mul : Expr → Expr → Expr
  | neg : Expr → Expr

def eval (x : Nat→Rat) : Expr→Rat
  | .con c=>c
  | .var j=>x j
  | .add a b=>eval x a+eval x b
  | .sub a b=>eval x a-eval x b
  | .mul a b=>eval x a*eval x b
  | .neg a=> -(eval x a)

def deriv (j : Nat) : Expr→Expr
  | .con _=>.con 0
  | .var i=>.con (if i=j then 1 else 0)
  | .add a b=>.add (deriv j a) (deriv j b)
  | .sub a b=>.sub (deriv j a) (deriv j b)
  | .mul a b=>.add (.mul (deriv j a) b) (.mul a (deriv j b))
  | .neg a=>.neg (deriv j a)

abbrev Dual := Rat × Rat
def dadd (a b : Dual) : Dual := (a.1+b.1,a.2+b.2)
def dsub (a b : Dual) : Dual := (a.1-b.1,a.2-b.2)
def dmul (a b : Dual) : Dual := (a.1*b.1,a.2*b.1+a.1*b.2)
def dneg (a : Dual) : Dual := (-a.1,-a.2)

def forward (x : Nat→Rat) (j : Nat) : Expr→Dual
  | .con c=>(c,0)
  | .var i=>(x i,if i=j then 1 else 0)
  | .add a b=>dadd (forward x j a) (forward x j b)
  | .sub a b=>dsub (forward x j a) (forward x j b)
  | .mul a b=>dmul (forward x j a) (forward x j b)
  | .neg a=>dneg (forward x j a)

theorem forward_symbolic (x : Nat→Rat) (j : Nat) (e : Expr) :
    forward x j e=(eval x e,eval x (deriv j e)) := by
  induction e <;> simp_all [forward,eval,deriv,dadd,dsub,dmul,dneg]

-- The linear coefficient of e(x+h e_j) is its symbolic/forward derivative.
-- Higher terms are represented by a rational remainder multiplied by h².
def shift (x : Nat→Rat) (j : Nat) (h : Rat) (i : Nat) := x i + if i=j then h else 0

theorem polynomial_remainder (x : Nat→Rat) (j : Nat) (e : Expr) (h : Rat) :
    ∃ r : Rat, eval (shift x j h) e = eval x e + h*eval x (deriv j e)+h*h*r := by
  induction e with
  | con c=>exact ⟨0,by simp [eval,deriv];grind⟩
  | var i=>refine ⟨0,?_⟩;by_cases ij:i=j <;> simp [eval,deriv,shift,ij] <;> grind
  | add a b ha hb=>
    obtain ⟨r,hr⟩:=ha;obtain ⟨s,hs⟩:=hb
    refine ⟨r+s,?_⟩;simp [eval,deriv,hr,hs];grind
  | sub a b ha hb=>
    obtain ⟨r,hr⟩:=ha;obtain ⟨s,hs⟩:=hb
    refine ⟨r-s,?_⟩;simp [eval,deriv,hr,hs];grind
  | neg a ha=>
    obtain ⟨r,hr⟩:=ha;refine ⟨-r,?_⟩;simp [eval,deriv,hr];grind
  | mul a b ha hb=>
    obtain ⟨r,hr⟩:=ha;obtain ⟨s,hs⟩:=hb
    refine ⟨eval x a*s+eval x b*r+eval x (deriv j a)*eval x (deriv j b)+
      h*(eval x (deriv j a)*s+eval x (deriv j b)*r)+h*h*r*s,?_⟩
    simp [eval,deriv,hr,hs];grind

-- The explicit recursively computed remainder is itself a polynomial in h.
def remainder (x : Nat→Rat) (j : Nat) (h : Rat) : Expr→Rat
  | .con _=>0
  | .var _=>0
  | .add a b=>remainder x j h a+remainder x j h b
  | .sub a b=>remainder x j h a-remainder x j h b
  | .neg a=> -(remainder x j h a)
  | .mul a b=>
    let r:=remainder x j h a
    let s:=remainder x j h b
    eval x a*s+eval x b*r+eval x (deriv j a)*eval x (deriv j b)+
      h*(eval x (deriv j a)*s+eval x (deriv j b)*r)+h*h*r*s

theorem explicit_remainder (x : Nat→Rat) (j : Nat) (e : Expr) (h : Rat) :
    eval (shift x j h) e = eval x e + h*eval x (deriv j e)+h*h*remainder x j h e := by
  induction e with
  | con c=>simp [eval,deriv,remainder];grind
  | var i=>by_cases ij:i=j <;> simp [eval,deriv,shift,remainder,ij] <;> grind
  | add a b ha hb=>simp [eval,deriv,remainder,ha,hb];grind
  | sub a b ha hb=>simp [eval,deriv,remainder,ha,hb];grind
  | neg a ha=>simp [eval,deriv,remainder,ha];grind
  | mul a b ha hb=>simp [eval,deriv,remainder,ha,hb];grind

-- A typed topological tape: each operand can reference only prior nodes.
inductive Op (n : Nat) where
  | con : Rat→Op n
  | var : Nat→Op n
  | add : Fin n→Fin n→Op n
  | sub : Fin n→Fin n→Op n
  | mul : Fin n→Fin n→Op n
  | neg : Fin n→Op n
inductive Tape : Nat→Type where
  | empty : Tape 0
  | snoc : Tape n→Op n→Tape (n+1)

def step {n : Nat} (con : Rat→α) (var : Nat→α)
    (add sub mul : α→α→α) (neg : α→α) (v : Fin n→α) : Op n→α
  | .con c=>con c
  | .var j=>var j
  | .add a b=>add (v a) (v b)
  | .sub a b=>sub (v a) (v b)
  | .mul a b=>mul (v a) (v b)
  | .neg a=>neg (v a)

def run {n : Nat} (con : Rat→α) (var : Nat→α)
    (add sub mul : α→α→α) (neg : α→α) : Tape n→Fin n→α
  | .empty=>Fin.elim0
  | .snoc t op=>
    let v:=run con var add sub mul neg t
    Fin.lastCases (step con var add sub mul neg v op) v

def expand (t : Tape n) := run Expr.con Expr.var Expr.add Expr.sub Expr.mul Expr.neg t
def runValue (x : Nat→Rat) (t : Tape n) := run id x (·+·) (·-·) (·*·) Neg.neg t
def runForward (x : Nat→Rat) (j : Nat) (t : Tape n) :=
  run (fun c=>(c,0)) (fun i=>(x i,if i=j then 1 else 0)) dadd dsub dmul dneg t

theorem run_map (f : α→β) (ca : Rat→α) (va : Nat→α)
    (aa sa ma : α→α→α) (na : α→α) (cb : Rat→β) (vb : Nat→β)
    (ab sb mb : β→β→β) (nb : β→β)
    (hc : ∀ x,f (ca x)=cb x) (hv : ∀ x,f (va x)=vb x)
    (ha : ∀ x y,f (aa x y)=ab (f x) (f y))
    (hs : ∀ x y,f (sa x y)=sb (f x) (f y))
    (hm : ∀ x y,f (ma x y)=mb (f x) (f y))
    (hn : ∀ x,f (na x)=nb (f x)) (t : Tape n) (i : Fin n) :
    f (run ca va aa sa ma na t i)=run cb vb ab sb mb nb t i := by
  induction t with
  | empty=>exact Fin.elim0 i
  | snoc t op ih=>
    refine Fin.lastCases ?_ (fun j=>?_) i
    · cases op <;> simp [run,step,hc,hv,ha,hs,hm,hn,ih]
    · simpa [run] using ih j

theorem tape_value (x : Nat→Rat) (t : Tape n) (i : Fin n) :
    runValue x t i=eval x (expand t i) := by
  symm
  exact run_map (eval x) Expr.con Expr.var Expr.add Expr.sub Expr.mul Expr.neg
    id x (·+·) (·-·) (·*·) Neg.neg (fun _=>rfl) (fun _=>rfl)
    (fun _ _=>rfl) (fun _ _=>rfl) (fun _ _=>rfl) (fun _=>rfl) t i

theorem tape_forward (x : Nat→Rat) (j : Nat) (t : Tape n) (i : Fin n) :
    runForward x j t i=forward x j (expand t i) := by
  symm
  exact run_map (forward x j) Expr.con Expr.var Expr.add Expr.sub Expr.mul Expr.neg
    (fun c=>(c,0)) (fun k=>(x k,if k=j then 1 else 0)) dadd dsub dmul dneg
    (fun _=>rfl) (fun _=>rfl) (fun _ _=>rfl) (fun _ _=>rfl) (fun _ _=>rfl) (fun _=>rfl) t i

theorem tape_derivative (x : Nat→Rat) (j : Nat) (t : Tape n) (i : Fin n) :
    (runForward x j t i).2=eval x (deriv j (expand t i)) := by
  rw [tape_forward,forward_symbolic]

-- Reverse propagation is adjoint to the local tangent map, including shared operands.
theorem reverse_add (d da db : Rat) : d*(da+db)=d*da+d*db := by grind
theorem reverse_sub (d da db : Rat) : d*(da-db)=d*da+(-d)*db := by grind
theorem reverse_mul (d da db a b : Rat) :
    d*(da*b+a*db)=(d*b)*da+(d*a)*db := by grind
theorem reverse_neg (d da : Rat) : d*(-da)=(-d)*da := by grind
theorem shared_operand (da old d1 d2 : Rat) :
    (old+d1+d2)*da=old*da+d1*da+d2*da := by grind

-- Full reverse tape contraction with an arbitrary cotangent seed.
-- A functional bump models sequential updates of the mutable adjoint array.
def dotFin : {n : Nat}→(Fin n→Rat)→(Fin n→Rat)→Rat
  | 0,_,_=>0
  | n+1,a,b=>dotFin (fun i=>a i.castSucc) (fun i=>b i.castSucc)+a (Fin.last n)*b (Fin.last n)

def bump (a : Fin n→Rat) (k : Fin n) (v : Rat) : Fin n→Rat :=
  fun i=>a i+if i=k then v else 0

theorem dot_bump (a b : Fin n→Rat) (k : Fin n) (v : Rat) :
    dotFin (bump a k v) b = dotFin a b+v*b k := by
  induction n with
  | zero=>exact Fin.elim0 k
  | succ n ih=>
    refine Fin.lastCases ?_ (fun j=>?_) k
    · have h : (fun i : Fin n=>bump a (Fin.last n) v i.castSucc)=(fun i=>a i.castSucc) := by
        funext i
        have hn : i.castSucc ≠ Fin.last n := by
          intro he;have hh:=congrArg Fin.val he;simp at hh;omega
        simp [bump,hn] <;> grind
      rw [dotFin,dotFin,h]
      simp [bump];grind
    · have h : (fun i : Fin n=>bump a j.castSucc v i.castSucc)=bump (fun i=>a i.castSucc) j v := by
        funext i
        have he : i.castSucc=j.castSucc ↔ i=j := by
          constructor
          · intro he;apply Fin.ext;exact congrArg (fun q : Fin (n+1)=>q.val) he
          · intro he;rw [he]
        simp [bump,he]
      have hn : Fin.last n ≠ j.castSucc := by
        intro he;have hh:=congrArg Fin.val he;simp at hh;omega
      rw [dotFin,dotFin,h,ih]
      simp [bump,hn];grind

def reverseContract (x : Nat→Rat) (j : Nat) : Tape n→(Fin n→Rat)→Rat
  | .empty,_=>0
  | @Tape.snoc k t op,a=>
    let z:=a (Fin.last k)
    let pre:=fun i : Fin k=>a i.castSucc
    let v:=runValue x t
    match op with
    | .con _=>reverseContract x j t pre
    | .var i=>reverseContract x j t pre+z*(if i=j then 1 else 0)
    | .add u w=>reverseContract x j t (bump (bump pre u z) w z)
    | .sub u w=>reverseContract x j t (bump (bump pre u z) w (-z))
    | .mul u w=>reverseContract x j t (bump (bump pre u (z*v w)) w (z*v u))
    | .neg u=>reverseContract x j t (bump pre u (-z))

theorem forward_primal (x : Nat→Rat) (j : Nat) (t : Tape n) (i : Fin n) :
    (runForward x j t i).1=runValue x t i := by
  rw [tape_forward,forward_symbolic,tape_value]

theorem reverse_contract_correct (x : Nat→Rat) (j : Nat) (t : Tape n) (a : Fin n→Rat) :
    reverseContract x j t a=dotFin a (fun i=>(runForward x j t i).2) := by
  induction t with
  | empty=>rfl
  | snoc t op ih=>
    cases op <;>
      simp [reverseContract,dotFin,runForward,run,step,dadd,dsub,dmul,dneg,ih,dot_bump,
        ←forward_primal x j t] <;> grind

def outputSeed (n : Nat) (i : Fin (n+1)) : Rat := if i=Fin.last n then 1 else 0

theorem dot_zero (b : Fin n→Rat) : dotFin (fun _=>0) b=0 := by
  induction n with
  | zero=>rfl
  | succ n ih=>simp [dotFin,ih];grind

theorem output_seed (b : Fin (n+1)→Rat) : dotFin (outputSeed n) b=b (Fin.last n) := by
  have h : (fun i : Fin n=>outputSeed n i.castSucc)=(fun _=>0) := by
    funext i
    have hn : i.castSucc ≠ Fin.last n := by
      intro he;have hh:=congrArg Fin.val he;simp at hh;omega
    simp [outputSeed,hn]
  rw [dotFin,h,dot_zero]
  simp [outputSeed] <;> grind

theorem reverse_output_derivative (x : Nat→Rat) (j : Nat) (t : Tape (n+1)) :
    reverseContract x j t (outputSeed n)=eval x (deriv j (expand t (Fin.last n))) := by
  rw [reverse_contract_correct,output_seed,tape_derivative]

-- Rational interval enclosure, matching integer endpoint operations.
abbrev Interval := Rat × Rat
def Contains (b : Interval) (x : Rat) := b.1≤x ∧ x≤b.2
def iadd (a b : Interval) : Interval := (a.1+b.1,a.2+b.2)
def isub (a b : Interval) : Interval := (a.1-b.2,a.2-b.1)
def ineg (a : Interval) : Interval := (-a.2,-a.1)
def imul (a b : Interval) : Interval :=
  (min (min (a.1*b.1) (a.1*b.2)) (min (a.2*b.1) (a.2*b.2)),
   max (max (a.1*b.1) (a.1*b.2)) (max (a.2*b.1) (a.2*b.2)))

theorem iadd_sound (a b : Interval) (x y : Rat) (hx : Contains a x) (hy : Contains b y) :
    Contains (iadd a b) (x+y) := by simp [Contains,iadd] at *;grind
theorem isub_sound (a b : Interval) (x y : Rat) (hx : Contains a x) (hy : Contains b y) :
    Contains (isub a b) (x-y) := by simp [Contains,isub] at *;grind
theorem ineg_sound (a : Interval) (x : Rat) (hx : Contains a x) :
    Contains (ineg a) (-x) := by simp [Contains,ineg] at *;grind

theorem scale_between (l x u c : Rat) (h1:l≤x) (h2:x≤u) :
    min (l*c) (u*c)≤x*c ∧ x*c≤max (l*c) (u*c) := by
  by_cases hc:0≤c
  · have hl:=Rat.mul_le_mul_of_nonneg_right h1 hc
    have hu:=Rat.mul_le_mul_of_nonneg_right h2 hc
    grind
  · have hc':0≤ -c:=by grind
    have hl:=Rat.mul_le_mul_of_nonneg_right h1 hc'
    have hu:=Rat.mul_le_mul_of_nonneg_right h2 hc'
    grind

theorem imul_sound (a b : Interval) (x y : Rat) (hx : Contains a x) (hy : Contains b y) :
    Contains (imul a b) (x*y) := by
  have hxy:=scale_between a.1 x a.2 y hx.1 hx.2
  have hl:=scale_between b.1 y b.2 a.1 hy.1 hy.2
  have hu:=scale_between b.1 y b.2 a.2 hy.1 hy.2
  simp [Contains,imul]
  grind

def evalInterval (x : Nat→Interval) : Expr→Interval
  | .con c=>(c,c)
  | .var j=>x j
  | .add a b=>iadd (evalInterval x a) (evalInterval x b)
  | .sub a b=>isub (evalInterval x a) (evalInterval x b)
  | .mul a b=>imul (evalInterval x a) (evalInterval x b)
  | .neg a=>ineg (evalInterval x a)

theorem expr_enclosure (x : Nat→Rat) (box : Nat→Interval) (h : ∀ j,Contains (box j) (x j)) (e : Expr) :
    Contains (evalInterval box e) (eval x e) := by
  induction e with
  | con c=>simp [evalInterval,eval,Contains]
  | var j=>exact h j
  | add a b ha hb=>exact iadd_sound _ _ _ _ ha hb
  | sub a b ha hb=>exact isub_sound _ _ _ _ ha hb
  | mul a b ha hb=>exact imul_sound _ _ _ _ ha hb
  | neg a ha=>exact ineg_sound _ _ ha

def runInterval (box : Nat→Interval) (t : Tape n) :=
  run (fun c=>(c,c)) box iadd isub imul ineg t

theorem tape_interval (box : Nat→Interval) (t : Tape n) (i : Fin n) :
    runInterval box t i=evalInterval box (expand t i) := by
  symm
  exact run_map (evalInterval box) Expr.con Expr.var Expr.add Expr.sub Expr.mul Expr.neg
    (fun c=>(c,c)) box iadd isub imul ineg
    (fun _=>rfl) (fun _=>rfl) (fun _ _=>rfl) (fun _ _=>rfl) (fun _ _=>rfl) (fun _=>rfl) t i

theorem tape_enclosure (x : Nat→Rat) (box : Nat→Interval) (h : ∀ j,Contains (box j) (x j)) (t : Tape n) (i : Fin n) :
    Contains (runInterval box t i) (runValue x t i) := by
  rw [tape_interval,tape_value];exact expr_enclosure x box h _

theorem exclude_zero (x : Rat) (b : Interval) (h : Contains b x) (e : 0<b.1 ∨ b.2<0) :
    x≠0 := by simp [Contains] at h;grind

theorem integral_rectangle_order (width x : Rat) (b : Interval) (hw : 0≤width) (h : Contains b x) :
    Contains (width*b.1,width*b.2) (width*x) := by
  exact ⟨Rat.mul_le_mul_of_nonneg_left h.1 hw,Rat.mul_le_mul_of_nonneg_left h.2 hw⟩

-- A weighted sum certificate accumulates valid lower and upper segment bounds.
def sumIntervals : List Interval→Interval
  | []=>(0,0)
  | b::bs=>iadd b (sumIntervals bs)
def sumValues : List Rat→Rat
  | []=>0
  | x::xs=>x+sumValues xs

theorem sum_enclosures (pairs : List (Interval × Rat))
    (h : ∀ p∈pairs, Contains p.1 p.2) :
    Contains (sumIntervals (pairs.map Prod.fst)) (sumValues (pairs.map Prod.snd)) := by
  induction pairs with
  | nil=>simp [sumIntervals,sumValues,Contains]
  | cons p ps ih=>
    simp [sumIntervals,sumValues]
    exact iadd_sound _ _ _ _ (h p (by simp)) (ih (fun q hq=>h q (by simp [hq])))

-- The executable tape has one node per snoc and structurally terminates.
def work : Tape n→Nat
  | .empty=>0
  | .snoc t _=>work t+1
theorem work_count (t : Tape n) : work t=n := by induction t <;> simp_all [work]

end MathKit.ExactGraph
