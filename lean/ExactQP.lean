import Std
namespace MathKit.ExactQP
open Lean.Grind

def sum (xs : List α) (f : α → Rat) : Rat :=
  match xs with | []=>0 | x::ys=>f x+sum ys f
theorem sum_zero (xs : List α) : sum xs (fun _=>0)=0 := by
  induction xs with | nil=>rfl | cons x xs ih=>simp [sum,ih];grind
theorem sum_add (xs : List α) (f g : α → Rat) :
    sum xs (fun i=>f i+g i)=sum xs f+sum xs g := by
  induction xs with
  | nil=>simp [sum];grind
  | cons x xs ih=>rw [sum,sum,sum,ih];grind
theorem sum_scale (xs : List α) (f : α → Rat) (c : Rat) :
    sum xs (fun i=>c*f i)=c*sum xs f := by
  induction xs with
  | nil=>simp [sum]
  | cons x xs ih=>rw [sum,sum,ih];grind
theorem sum_sub (xs : List α) (f g : α → Rat) :
    sum xs (fun i=>f i-g i)=sum xs f-sum xs g := by
  induction xs with
  | nil=>simp [sum];grind
  | cons x xs ih=>rw [sum,sum,sum,ih];grind
theorem sum_congr (xs : List α) (f g : α → Rat) (h : ∀ i, f i=g i) :
    sum xs f=sum xs g := by
  have he : f=g := funext h
  rw [he]
theorem sum_swap (xs : List α) (ys : List β) (f : α → β → Rat) :
    sum xs (fun i=>sum ys (f i))=sum ys (fun j=>sum xs (fun i=>f i j)) := by
  induction xs with
  | nil=>simp [sum,sum_zero]
  | cons x xs ih=>
    rw [sum,ih]
    change sum ys (f x)+sum ys (fun j=>sum xs (fun i=>f i j))=
      sum ys (fun j=>f x j+sum xs (fun i=>f i j))
    rw [sum_add]
theorem sum_nonnegative (xs : List α) (f : α → Rat) (h : ∀ i, 0≤f i) :
    0≤sum xs f := by
  induction xs with
  | nil=>simp [sum]
  | cons x xs ih=>exact Rat.add_nonneg (h x) ih

abbrev Vec (n : Nat) := Fin n → Rat
abbrev Mat (n : Nat) := Fin n → Fin n → Rat
def dot (x y : Vec n) : Rat := sum (List.finRange n) (fun i=>x i*y i)
def mv (q : Mat n) (x : Vec n) : Vec n := fun i=>sum (List.finRange n) (fun j=>q i j*x j)
def grad (q : Mat n) (b x : Vec n) : Vec n := fun i=>mv q x i+b i
def objective (q : Mat n) (b x : Vec n) : Rat := dot x (mv q x)/2+dot b x
def diff (x y : Vec n) : Vec n := fun i=>x i-y i
def plus (x y : Vec n) : Vec n := fun i=>x i+y i

theorem mv_add (q : Mat n) (x y : Vec n) (i : Fin n) :
    mv q (plus x y) i=mv q x i+mv q y i := by
  unfold mv plus
  rw [←sum_add]
  apply sum_congr;intro j;grind
theorem dot_add_left (x y z : Vec n) : dot (plus x y) z=dot x z+dot y z := by
  unfold dot plus
  rw [←sum_add];apply sum_congr;intro i;grind
theorem dot_add_right (x y z : Vec n) : dot x (plus y z)=dot x y+dot x z := by
  unfold dot plus
  rw [←sum_add];apply sum_congr;intro i;grind
theorem dot_comm (x y : Vec n) : dot x y=dot y x := by
  unfold dot;apply sum_congr;intro i;grind
theorem bilinear_symmetric (q : Mat n) (x y : Vec n) (h : ∀ i j,q i j=q j i) :
    dot x (mv q y)=dot y (mv q x) := by
  unfold dot mv
  have hs (a b : Vec n) : sum (List.finRange n) (fun i=>a i*sum (List.finRange n) (fun j=>q i j*b j))=
      sum (List.finRange n) (fun i=>sum (List.finRange n) (fun j=>a i*(q i j*b j))) := by
    apply sum_congr;intro i;rw [sum_scale]
  rw [hs x y,hs y x,sum_swap]
  apply sum_congr;intro i;apply sum_congr;intro j;rw [h j i];grind
theorem objective_expansion (q : Mat n) (b x d : Vec n) (h : ∀ i j,q i j=q j i) :
    objective q b (plus x d)=objective q b x+dot (grad q b x) d+dot d (mv q d)/2 := by
  unfold objective
  have hm : mv q (plus x d)=plus (mv q x) (mv q d) := by funext i;exact mv_add q x d i
  have hg : grad q b x=plus (mv q x) b := rfl
  rw [hm,hg,dot_add_left,dot_add_right,dot_add_right,dot_add_right,dot_add_left]
  rw [bilinear_symmetric q x d h,dot_comm (mv q x) d]
  grind

/- Exact KKT checker directly matches public rational certifiers. -/
def BoxKkt (q : Mat n) (b lo hi x l u : Vec n) : Prop :=
  ∀ i, lo i≤x i ∧ x i≤hi i ∧ 0≤l i ∧ 0≤u i ∧
    grad q b x i-l i+u i=0 ∧ l i*(x i-lo i)=0 ∧ u i*(hi i-x i)=0
def checkBox (q : Mat n) (b lo hi x l u : Vec n) : Bool :=
  (List.finRange n).all (fun i=>decide (lo i≤x i) && decide (x i≤hi i) && decide (0≤l i) && decide (0≤u i) &&
   decide (grad q b x i-l i+u i=0) && decide (l i*(x i-lo i)=0) && decide (u i*(hi i-x i)=0))
theorem box_checker_correct (q : Mat n) (b lo hi x l u : Vec n) :
  checkBox q b lo hi x l u=true ↔ BoxKkt q b lo hi x l u := by
  simp [checkBox,BoxKkt,List.all_eq_true,and_assoc]

def SimplexKkt (q : Mat n) (b x mu : Vec n) (mass lambda : Rat) : Prop :=
  sum (List.finRange n) x=mass ∧ ∀ i,0≤x i ∧ 0≤mu i ∧
  grad q b x i+lambda=mu i ∧ mu i*x i=0
def checkSimplex (q : Mat n) (b x mu : Vec n) (mass lambda : Rat) : Bool :=
  decide (sum (List.finRange n) x=mass) && (List.finRange n).all (fun i=>
    decide (0≤x i)&&decide (0≤mu i)&&decide (grad q b x i+lambda=mu i)&&decide (mu i*x i=0))
theorem simplex_checker_correct (q : Mat n) (b x mu : Vec n) (mass lambda : Rat) :
    checkSimplex q b x mu mass lambda=true ↔ SimplexKkt q b x mu mass lambda := by
  simp [checkSimplex,SimplexKkt,List.all_eq_true,and_assoc]

theorem box_variational (q : Mat n) (b lo hi x l u y : Vec n)
    (h : BoxKkt q b lo hi x l u) (hy : ∀ i,lo i≤y i ∧ y i≤hi i) :
    0≤dot (grad q b x) (diff y x) := by
  unfold dot diff
  apply sum_nonnegative
  intro i
  rcases h i with ⟨hlo,hhi,hl,hu,hg,hcl,hcu⟩
  have p := Rat.mul_nonneg hl (show 0≤y i-lo i by grind [hy i])
  have r := Rat.mul_nonneg hu (show 0≤hi i-y i by grind [hy i])
  have he : grad q b x i*(y i-x i)=l i*(y i-lo i)+u i*(hi i-y i) := by grind
  rw [he];exact Rat.add_nonneg p r

theorem simplex_variational (q : Mat n) (b x mu y : Vec n) (mass lambda : Rat)
    (h : SimplexKkt q b x mu mass lambda)
    (hy : sum (List.finRange n) y=mass ∧ ∀ i,0≤y i) :
    0≤dot (grad q b x) (diff y x) := by
  unfold dot diff
  have hsum : sum (List.finRange n) (fun i=>grad q b x i*(y i-x i))=
      sum (List.finRange n) (fun i=>mu i*y i-lambda*(y i-x i)) := by
    apply sum_congr;intro i;rcases h.2 i with ⟨hx,hm,hg,hc⟩;grind
  rw [hsum,sum_sub,sum_scale,sum_sub,hy.1,h.1]
  have he : lambda*(mass-mass)=0 := by grind
  rw [he]
  have hn : 0≤sum (List.finRange n) (fun i=>mu i*y i) :=
    sum_nonnegative _ _ (fun i=>Rat.mul_nonneg (h.2 i).2.1 (hy.2 i))
  grind

/- Exact global optimum and uniqueness under explicit positive quadratic-form
   hypothesis; the numerical domain uses a sufficient Gershgorin margin. -/
def StrictPositive (q : Mat n) : Prop :=
  ∀ d : Vec n, (∀ i,d i=0) ∨ 0<dot d (mv q d)
theorem optimum_from_variational (q : Mat n) (b x y : Vec n)
    (hs : ∀ i j,q i j=q j i) (hp : StrictPositive q)
    (hv : 0≤dot (grad q b x) (diff y x)) :
    objective q b x≤objective q b y ∧ (objective q b x=objective q b y → x=y) := by
  have he : plus x (diff y x)=y := by funext i;unfold plus diff;grind
  have hx := objective_expansion q b x (diff y x) hs
  rw [he] at hx
  rcases hp (diff y x) with hzero|hpos
  · have heq : x=y := by funext i;have h:=hzero i;unfold diff at h;grind
    subst y;grind
  · constructor
    · grind
    · intro heq;grind

theorem box_global_minimum (q : Mat n) (b lo hi x l u y : Vec n)
    (hs : ∀ i j,q i j=q j i) (hp : StrictPositive q)
    (h : BoxKkt q b lo hi x l u) (hy : ∀ i,lo i≤y i∧y i≤hi i) :
    objective q b x≤objective q b y ∧ (objective q b x=objective q b y→x=y) :=
  optimum_from_variational q b x y hs hp (box_variational q b lo hi x l u y h hy)
theorem simplex_global_minimum (q : Mat n) (b x mu y : Vec n) (mass lambda : Rat)
    (hs : ∀ i j,q i j=q j i) (hp : StrictPositive q)
    (h : SimplexKkt q b x mu mass lambda)
    (hy : sum (List.finRange n) y=mass ∧ ∀ i,0≤y i) :
    objective q b x≤objective q b y ∧ (objective q b x=objective q b y→x=y) :=
  optimum_from_variational q b x y hs hp (simplex_variational q b x mu y mass lambda h hy)

/- Pairwise Gershgorin square identity, used in the strict margin argument. -/
theorem pair_positive (a x y : Rat) (_ha : 0≤a) :
    2*a*x*y+a*(x*x+y*y)=a*(x+y)*(x+y) := by grind
theorem pair_negative (a x y : Rat) (_ha : a≤0) :
    2*a*x*y+(-a)*(x*x+y*y)=(-a)*(x-y)*(x-y) := by grind

def magnitude (a : Rat) := if 0≤a then a else -a
theorem magnitude_nonneg (a : Rat) : 0≤magnitude a := by
  unfold magnitude;split <;> grind
theorem square_nonnegative (a : Rat) : 0≤a*a := by
  rcases Rat.le_total (a:=0) (b:=a) with h|h
  · exact Rat.mul_nonneg h h
  · have hn : 0≤-a := by grind
    have hp := Rat.mul_nonneg hn hn
    have he : (-a)*(-a)=a*a := by grind
    rwa [he] at hp
theorem square_positive (a : Rat) (h : a≠0) : 0<a*a := by
  apply Rat.lt_of_le_of_ne (square_nonnegative a)
  grind

theorem sum_positive_of_member (xs : List α) (f : α→Rat)
    (hn : ∀ i,0≤f i) (i : α) (hi : i∈xs) (hp : 0<f i) : 0<sum xs f := by
  induction xs with
  | nil=>simp at hi
  | cons a xs ih=>
    rcases List.mem_cons.mp hi with he|hm
    · subst a
      have hs := sum_nonnegative xs f hn
      unfold sum
      grind
    · have hs := ih hm
      have ha := hn a
      unfold sum
      grind

def rowMargin (q : Mat n) (i : Fin n) :=
  q i i-sum (List.finRange n) (fun j=>if i=j then 0 else magnitude (q i j))
def diagSquares (q : Mat n) (d : Vec n) :=
  sum (List.finRange n) (fun i=>rowMargin q i*(d i*d i))
def pairSquares (q : Mat n) (d : Vec n) :=
  sum (List.finRange n) (fun i=>sum (List.finRange n) (fun j=>
    if i.val<j.val then magnitude (q i j)*
      ((if 0≤q i j then d i+d j else d i-d j)*(if 0≤q i j then d i+d j else d i-d j))
    else 0))
theorem pairSquares_nonnegative (q : Mat n) (d : Vec n) : 0≤pairSquares q d := by
  unfold pairSquares;apply sum_nonnegative;intro i;apply sum_nonnegative;intro j
  split
  · exact Rat.mul_nonneg (magnitude_nonneg _) (square_nonnegative _)
  · decide
theorem gershgorin_square_certificate (q : Mat n)
    (hm : ∀ i,0<rowMargin q i)
    (hdecomp : ∀ d,dot d (mv q d)=diagSquares q d+pairSquares q d) :
    StrictPositive q := by
  intro d
  by_cases hz : ∀ i,d i=0
  · exact Or.inl hz
  · right
    have hsome : ∃ i,d i≠0 := by grind
    rcases hsome with ⟨i,hi⟩
    have hn (j : Fin n) : 0≤rowMargin q j*(d j*d j) :=
      Rat.mul_nonneg (Rat.le_of_lt (hm j)) (square_nonnegative _)
    have hp := Rat.mul_pos (hm i) (square_positive _ hi)
    have hd : 0<diagSquares q d :=
      sum_positive_of_member _ _ hn i (List.mem_finRange i) hp
    rw [hdecomp]
    have hps := pairSquares_nonnegative q d
    grind

def boxPatterns (n : Nat) := List.range (3^n)
def simplexPatterns (n : Nat) := (List.range (2^n)).drop 1
theorem box_pattern_count (n : Nat) : (boxPatterns n).length=3^n := by simp [boxPatterns]
theorem simplex_pattern_count (n : Nat) : (simplexPatterns n).length=2^n-1 := by simp [simplexPatterns]
def exampleQ : Mat 2 := fun i j=>if i=j then 2 else 1
def exampleB : Vec 2 := fun i=>if i=0 then -5 else 1
def exampleBoxX : Vec 2 := fun i=>if i=0 then 1 else 0
def exampleBoxUpper : Vec 2 := fun i=>if i=0 then 1 else 4
def exampleBoxL : Vec 2 := fun i=>if i=0 then 0 else 2
def exampleBoxU : Vec 2 := fun i=>if i=0 then 3 else 0
theorem box_example_checked :
  checkBox exampleQ exampleB (fun _=>0) exampleBoxUpper exampleBoxX exampleBoxL exampleBoxU=true := by decide +kernel
def exampleSimplexX : Vec 2 := fun i=>if i=0 then 2 else 0
def exampleSimplexMu : Vec 2 := fun i=>if i=0 then 0 else 4
theorem simplex_example_checked :
  checkSimplex exampleQ exampleB exampleSimplexX exampleSimplexMu 2 1=true := by decide +kernel

end MathKit.ExactQP
