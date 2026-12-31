import Std

namespace IntegralHomologySmith

/-- Actual row and column elementary transformations on exact matrix entries. -/
abbrev Mat (m n : Nat) := Fin m → Fin n → Int

def rowAdd {m n : Nat} (a : Mat m n) (target source : Fin m) (q : Int) : Mat m n :=
  fun i j => if i=target then a i j+q*a source j else a i j

def colAdd {m n : Nat} (a : Mat m n) (target source : Fin n) (q : Int) : Mat m n :=
  fun i j => if j=target then a i j+q*a i source else a i j

def rowSwap {m n : Nat} (a : Mat m n) (i j : Fin m) : Mat m n :=
  fun r c => if r=i then a j c else if r=j then a i c else a r c

def colSwap {m n : Nat} (a : Mat m n) (i j : Fin n) : Mat m n :=
  fun r c => if c=i then a r j else if c=j then a r i else a r c

def rowNeg {m n : Nat} (a : Mat m n) (i : Fin m) : Mat m n :=
  fun r c => if r=i then -a r c else a r c

theorem rowAdd_inverse {m n : Nat} (a : Mat m n) (i j : Fin m) (q : Int)
    (h : i≠j) : rowAdd (rowAdd a i j q) i j (-q)=a := by
  funext r c
  by_cases hr : r=i
  · subst r
    have hj : j≠i := Ne.symm h
    simp [rowAdd,hj]
    grind
  · simp [rowAdd,hr]

theorem colAdd_inverse {m n : Nat} (a : Mat m n) (i j : Fin n) (q : Int)
    (h : i≠j) : colAdd (colAdd a i j q) i j (-q)=a := by
  funext r c
  by_cases hc : c=i
  · subst c
    have hj : j≠i := Ne.symm h
    simp [colAdd,hj]
    grind
  · simp [colAdd,hc]

theorem rowSwap_inverse {m n : Nat} (a : Mat m n) (i j : Fin m)
    (h : i≠j) : rowSwap (rowSwap a i j) i j=a := by
  funext r c
  by_cases hi : r=i
  · subst r;simp [rowSwap,Ne.symm h]
  · by_cases hj : r=j
    · subst r;simp [rowSwap,Ne.symm h]
    · simp [rowSwap,hi,hj]

theorem colSwap_inverse {m n : Nat} (a : Mat m n) (i j : Fin n)
    (h : i≠j) : colSwap (colSwap a i j) i j=a := by
  funext r c
  by_cases hi : c=i
  · subst c;simp [colSwap,Ne.symm h]
  · by_cases hj : c=j
    · subst c;simp [colSwap,Ne.symm h]
    · simp [colSwap,hi,hj]

theorem rowNeg_inverse {m n : Nat} (a : Mat m n) (i : Fin m) :
    rowNeg (rowNeg a i) i=a := by
  funext r c
  by_cases h : r=i <;> simp [rowNeg,h]

/-- The actual truncating Euclidean entry update x - q*p. -/
def reduceEntry (x p : Int) : Int := x - (x.tdiv p)*p

theorem reduceEntry_remainder (x p : Int) : reduceEntry x p=x.tmod p := by
  unfold reduceEntry
  rw [Int.tdiv_mul_self]
  grind

theorem reduceEntry_descent (x p : Int) (hp : p≠0) :
    (reduceEntry x p).natAbs < p.natAbs := by
  rw [reduceEntry_remainder,Int.natAbs_tmod]
  apply Nat.mod_lt
  exact Nat.pos_of_ne_zero (by simpa using hp)

theorem reduceEntry_exact (x p : Int) (h : p ∣ x) : reduceEntry x p=0 := by
  rw [reduceEntry_remainder,Int.tmod_eq_zero_of_dvd h]

/-- Actual finite positive divisibility chain reference. -/
def positiveChain : List Int → Bool
  | [] => true
  | [a] => decide (0<a)
  | a::b::t => decide (0<a ∧ a∣b) && positiveChain (b::t)

theorem positiveChain_head (a b : Int) (t : List Int)
    (h : positiveChain (a::b::t)=true) : 0<a ∧ a∣b := by
  simp [positiveChain] at h
  exact h.1

theorem positiveChain_tail (a b : Int) (t : List Int)
    (h : positiveChain (a::b::t)=true) : positiveChain (b::t)=true := by
  simp [positiveChain] at h
  exact h.2

/-- Exact axis divisibility witness for the quotient Z/dZ. -/
def axisWitness (d n : Int) : Option Int :=
  if 0<d ∧ n.tmod d=0 then some (n.tdiv d) else none

theorem axisWitness_sound (d n q : Int) (h : axisWitness d n=some q) :
    0<d ∧ d*q=n := by
  unfold axisWitness at h
  split at h
  · rename_i hc
    simp at h
    subst q
    exact ⟨hc.1,Int.mul_tdiv_cancel_of_tmod_eq_zero hc.2⟩
  · simp at h

theorem axisWitness_complete (d n : Int) (hd : 0<d) (h : d∣n) :
    axisWitness d n=some (n.tdiv d) := by
  simp [axisWitness,hd,Int.tmod_eq_zero_of_dvd h]

theorem torsion_order_divisibility (d n : Int) (hd : 0<d) :
    (∃ q, axisWitness d n=some q) ↔ d∣n := by
  constructor
  · rintro ⟨q,hq⟩
    exact ⟨q,(axisWitness_sound d n q hq).2.symm⟩
  · intro h
    exact ⟨n.tdiv d,axisWitness_complete d n hd h⟩

theorem no_smaller_positive_relation (d n : Int) (hn : 0<n) (hd : n<d) :
    axisWitness d n=none := by
  unfold axisWitness
  rw [Int.tmod_eq_of_lt (Int.le_of_lt hn) hd]
  have h : n≠0 := by omega
  simp [h]

/-- Actual bounded flat matrix certificate, exact integer operations. -/
structure Flat where
  rows : Nat
  cols : Nat
  data : List Int
  deriving DecidableEq, Repr

def getm (a : Flat) (i j : Nat) : Int := a.data[i*a.cols+j]!
def product (a b : Flat) : Flat :=
  ⟨a.rows,b.cols,(List.range a.rows).flatMap fun i =>
    (List.range b.cols).map fun j =>
      ((List.range a.cols).map fun k => getm a i k*getm b k j).sum⟩

def identity (n : Nat) : Flat :=
  ⟨n,n,(List.range n).flatMap fun i => (List.range n).map fun j => if i=j then 1 else 0⟩

def shape (a : Flat) : Bool := decide (a.data.length=a.rows*a.cols)

def transformCheck (a u ui v vi d : Flat) : Bool :=
  shape a && shape u && shape ui && shape v && shape vi && shape d &&
  decide (product (product u a) v=d ∧
    product u ui=identity a.rows ∧ product ui u=identity a.rows ∧
    product v vi=identity a.cols ∧ product vi v=identity a.cols)

theorem transformCheck_sound (a u ui v vi d : Flat)
    (h : transformCheck a u ui v vi d=true) :
    product (product u a) v=d ∧
    product u ui=identity a.rows ∧ product ui u=identity a.rows ∧
    product v vi=identity a.cols ∧ product vi v=identity a.cols := by
  simp [transformCheck] at h
  exact h.2

def diagonalEntries (d : Flat) : List Int :=
  (List.range (min d.rows d.cols)).map fun i => getm d i i

def diagonalCheck (d : Flat) (rank : Nat) : Bool :=
  shape d && decide (rank≤min d.rows d.cols) &&
  ((List.range d.rows).all fun i =>
    (List.range d.cols).all fun j => if i=j then true else getm d i j == 0) &&
  positiveChain ((diagonalEntries d).take rank) &&
  ((diagonalEntries d).drop rank).all (· == 0)

theorem diagonalCheck_prefix (d : Flat) (rank : Nat) (h : diagonalCheck d rank=true) :
    positiveChain ((diagonalEntries d).take rank)=true ∧
    ∀ x ∈ (diagonalEntries d).drop rank, x=0 := by
  simp [diagonalCheck,List.all_eq_true] at h
  exact ⟨h.1.2,h.2⟩

def scaled (a : Flat) (k : Int) : Flat :=
  ⟨a.rows,a.cols,a.data.map (k*·)⟩

def relationCheck (upper generator witness : Flat) (order : Int) : Bool :=
  decide (scaled generator order=product upper witness)

theorem relationCheck_sound (upper generator witness : Flat) (order : Int)
    (h : relationCheck upper generator witness order=true) :
    scaled generator order=product upper witness := by
  simpa [relationCheck] using h

def cycleCheck (lower generator : Flat) : Bool :=
  (product lower generator).data.all (· == 0)

theorem cycleCheck_sound (lower generator : Flat) (h : cycleCheck lower generator=true) :
    ∀ x ∈ (product lower generator).data, x=0 := by
  simpa [cycleCheck,List.all_eq_true] using h

example : reduceEntry (-17) 5 = -2 := by decide +kernel
example : positiveChain [1,2,6,12]=true := by decide +kernel
example : axisWitness 6 18=some 3 := by decide +kernel
example : axisWitness 6 11=none := by decide +kernel
example : relationCheck ⟨1,1,[6]⟩ ⟨1,1,[1]⟩ ⟨1,1,[1]⟩ 6=true := by decide +kernel
end IntegralHomologySmith
