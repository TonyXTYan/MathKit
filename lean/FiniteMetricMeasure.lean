import Std
open Lean.Grind
namespace MathKit.FiniteMetricMeasure

def MetricLaws {n : Nat} (d : Fin n → Fin n → Nat) : Prop :=
  (∀ i j, d i j=0 ↔ i=j) ∧ (∀ i j, d i j=d j i) ∧
    (∀ i j k, d i k≤d i j+d j k)
def checkMetric {n : Nat} (d : Fin n → Fin n → Nat) : Bool :=
  let r:=List.finRange n
  r.all (fun i=>r.all (fun j=>decide (d i j=0 ↔ i=j))) &&
  r.all (fun i=>r.all (fun j=>decide (d i j=d j i))) &&
  r.all (fun i=>r.all (fun j=>r.all (fun k=>decide (d i k≤d i j+d j k))))
theorem metric_checker_exact {n : Nat} (d : Fin n → Fin n → Nat) :
    checkMetric d=true ↔ MetricLaws d := by
  simp [checkMetric,MetricLaws,List.all_eq_true,and_assoc]

def openBall {n : Nat} (d : Fin n → Fin n → Nat) (c : Fin n) (p q : Nat) :=
  (List.finRange n).filter (fun i=>q*d c i<p)
def closedBall {n : Nat} (d : Fin n → Fin n → Nat) (c : Fin n) (p q : Nat) :=
  (List.finRange n).filter (fun i=>q*d c i≤p)
theorem open_ball_exact {n : Nat} (d : Fin n → Fin n → Nat) (c i : Fin n) (p q : Nat) :
    i∈openBall d c p q ↔ q*d c i<p := by simp [openBall]
theorem closed_ball_exact {n : Nat} (d : Fin n → Fin n → Nat) (c i : Fin n) (p q : Nat) :
    i∈closedBall d c p q ↔ q*d c i≤p := by simp [closedBall]
theorem open_subset_closed {n : Nat} (d : Fin n → Fin n → Nat) (c i : Fin n) (p q : Nat)
    (h : i∈openBall d c p q) : i∈closedBall d c p q := by
  rw [open_ball_exact] at h;rw [closed_ball_exact];omega

def Contractive {n : Nat} (d : Fin n → Fin n → Nat) (f : Fin n → Fin n) (p q : Nat) : Prop :=
    ∀ i j, q*d (f i) (f j)≤p*d i j
def checkContraction {n : Nat} (d : Fin n → Fin n → Nat) (f : Fin n → Fin n) (p q : Nat) : Bool :=
    (List.finRange n).all (fun i=>(List.finRange n).all (fun j=>decide (q*d (f i) (f j)≤p*d i j)))
theorem contraction_checker_exact {n : Nat} (d : Fin n → Fin n → Nat) (f : Fin n → Fin n) (p q : Nat) :
    checkContraction d f p q=true ↔ Contractive d f p q := by
  simp [checkContraction,Contractive,List.all_eq_true]

theorem strict_distance {p q a b : Nat} (hpq : p<q) (ha : 0<a) (h : q*b≤p*a) : b<a := by
  by_cases hba : b<a
  · exact hba
  · have h1:=Nat.mul_le_mul_left q (show a≤b by omega)
    have h2:=Nat.mul_lt_mul_of_pos_right hpq ha
    omega

theorem contraction_strict {n : Nat} (d : Fin n → Fin n → Nat) (f : Fin n → Fin n)
    (p q : Nat) (hm : MetricLaws d) (hc : Contractive d f p q) (hr : p<q)
    (i j : Fin n) (hne : i≠j) : d (f i) (f j)<d i j := by
  have hd : 0<d i j := by
    have hz := (hm.1 i j).mp
    omega
  exact strict_distance hr hd (hc i j)

-- Same distance+1 fuel and early-stop transition as the ports.
def walk {n : Nat} (f : Fin n → Fin n) : Nat → Fin n → List (Fin n) × Fin n
  | 0,x => ([x],x)
  | k+1,x => if f x=x then ([x],x) else
      let (tail,last):=walk f k (f x)
      (x::tail,last)
theorem walk_head {n : Nat} (f : Fin n → Fin n) (fuel : Nat) (x : Fin n) :
    (walk f fuel x).1.head?=some x := by
  cases fuel with
  | zero => rfl
  | succ k => simp [walk];split <;> rfl

theorem walk_last {n : Nat} (f : Fin n → Fin n) (fuel : Nat) (x : Fin n) :
    (walk f fuel x).1.getLast?=some (walk f fuel x).2 := by
  induction fuel generalizing x with
  | zero => rfl
  | succ k ih =>
    simp only [walk]
    split
    · rfl
    · have h := ih (f x)
      cases hr : walk f k (f x) with
      | mk l last =>
        simp [hr] at h
        cases l with
        | nil => simp at h
        | cons y ys => simpa [List.getLast?_cons] using h

theorem walk_length {n : Nat} (f : Fin n → Fin n) (fuel : Nat) (x : Fin n) :
    (walk f fuel x).1.length≤fuel+1 := by
  induction fuel generalizing x with
  | zero => simp [walk]
  | succ k ih =>
    simp only [walk]
    split
    · simp
    · have h := ih (f x)
      cases hr : walk f k (f x) with
      | mk l last => simp [hr] at h; simp;omega

theorem walk_fixed {n : Nat} (d : Fin n → Fin n → Nat) (f : Fin n → Fin n) (p q : Nat)
    (hm : MetricLaws d) (hc : Contractive d f p q) (hr : p<q)
    (fuel : Nat) (x : Fin n) (hf : d x (f x)<fuel) :
    f (walk f fuel x).2=(walk f fuel x).2 := by
  induction fuel generalizing x with
  | zero => omega
  | succ k ih =>
    simp only [walk]
    split
    · rename_i h
      exact h
    · rename_i h
      have hd := contraction_strict d f p q hm hc hr x (f x) (Ne.symm h)
      have h' := ih (f x) (by omega)
      cases hw : walk f k (f x) with
      | mk l last => simpa [hw] using h'

theorem distance_fuel_suffices {n : Nat} (d : Fin n → Fin n → Nat) (f : Fin n → Fin n)
    (p q : Nat) (hm : MetricLaws d) (hc : Contractive d f p q) (hr : p<q) (x : Fin n) :
    f (walk f (d x (f x)+1) x).2=(walk f (d x (f x)+1) x).2 :=
  walk_fixed d f p q hm hc hr _ x (by omega)

theorem unique_fixed {n : Nat} (d : Fin n → Fin n → Nat) (f : Fin n → Fin n) (p q : Nat)
    (hm : MetricLaws d) (hc : Contractive d f p q) (hr : p<q) (x y : Fin n)
    (hx : f x=x) (hy : f y=y) : x=y := by
  by_cases h : x=y
  · exact h
  · have hs:=contraction_strict d f p q hm hc hr x y h
    rw [hx,hy] at hs;omega

def iterate {n : Nat} (f : Fin n → Fin n) (x : Fin n) : Nat → Fin n
  | 0=>x
  | k+1=>f (iterate f x k)
theorem geometric_error {n : Nat} (d : Fin n → Fin n → Nat) (f : Fin n → Fin n) (p q : Nat)
    (hc : Contractive d f p q) (x fixed : Fin n) (hf : f fixed=fixed) (k : Nat) :
    q^k*d (iterate f x k) fixed≤p^k*d x fixed := by
  induction k with
  | zero => simp [iterate]
  | succ k ih =>
    have h := hc (iterate f x k) fixed
    rw [hf] at h
    have h1:=Nat.mul_le_mul_left (q^k) h
    have h2:=Nat.mul_le_mul_left p ih
    simp [iterate,Nat.pow_succ]
    grind

theorem posterior_error {n : Nat} (d : Fin n → Fin n → Nat) (f : Fin n → Fin n) (p q : Nat)
    (hm : MetricLaws d) (hc : Contractive d f p q) (hr : p≤q) (x fixed : Fin n) (hf : f fixed=fixed) :
    (q-p)*d x fixed≤q*d x (f x) := by
  have h:=hc x fixed
  rw [hf] at h
  have ht:=Nat.mul_le_mul_left q (hm.2.2 x (f x) fixed)
  rw [Nat.mul_add] at ht
  have hsub : q-p+p=q := by omega
  have hm2:=congrArg (fun z : Nat=>z*d x fixed) hsub
  rw [Nat.add_mul] at hm2
  omega

-- Finite observed suffix diameters, no assertion about unobserved future.
def maxList : List Nat → Nat
  | []=>0
  | x::xs=>max x (maxList xs)
theorem max_list_bound (xs : List Nat) (r : Nat) : maxList xs≤r ↔ ∀ x∈xs,x≤r := by
  induction xs with
  | nil => simp [maxList]
  | cons x xs ih => simp [maxList,Nat.max_le,ih]

def distances {n : Nat} (d : Fin n → Fin n → Nat) (xs : List (Fin n)) :=
  xs.flatMap (fun i=>xs.map (d i))
def diameter {n : Nat} (d : Fin n → Fin n → Nat) (xs : List (Fin n)) := maxList (distances d xs)
theorem diameter_exact {n : Nat} (d : Fin n → Fin n → Nat) (xs : List (Fin n)) (r : Nat) :
    diameter d xs≤r ↔ ∀ i∈xs,∀ j∈xs,d i j≤r := by
  rw [diameter,max_list_bound]
  simp [distances]
  constructor
  · intro h i hi j hj
    exact h _ i hi j hj rfl
  · intro h a i hi j hj he
    rw [←he];exact h i hi j hj

-- Exact atomic measure and weighted simple function integral.
def measure {n : Nat} (w : Fin n → Nat) : List (Fin n) → Nat
  | []=>0
  | j::js=>w j+measure w js
def integral {n : Nat} (w : Fin n → Nat) (v : Fin n → Int) : List (Fin n) → Int
  | []=>0
  | j::js=>(w j:Int)*v j+integral w v js
theorem measure_append {n : Nat} (w : Fin n → Nat) (a b : List (Fin n)) :
    measure w (a++b)=measure w a+measure w b := by
  induction a with
  | nil=>simp [measure]
  | cons x xs ih=>simp [measure,ih,Nat.add_assoc]
theorem integral_append {n : Nat} (w : Fin n → Nat) (v : Fin n → Int) (a b : List (Fin n)) :
    integral w v (a++b)=integral w v a+integral w v b := by
  induction a with
  | nil=>simp [integral]
  | cons x xs ih=>simp [integral,ih,Int.add_assoc]
theorem integral_linear {n : Nat} (w : Fin n → Nat) (v u : Fin n → Int) (a b : Int) (xs : List (Fin n)) :
    integral w (fun j=>a*v j+b*u j) xs=a*integral w v xs+b*integral w u xs := by
  induction xs with
  | nil=>simp [integral]
  | cons x xs ih=>simp [integral,ih];grind
theorem integral_const {n : Nat} (w : Fin n → Nat) (v : Int) (xs : List (Fin n)) :
    integral w (fun _=>v) xs=(measure w xs:Int)*v := by
  induction xs with
  | nil=>simp [integral,measure]
  | cons x xs ih=>simp [integral,measure,ih];grind
theorem integral_monotone {n : Nat} (w : Fin n → Nat) (v u : Fin n → Int) (xs : List (Fin n))
    (h : ∀ j∈xs,v j≤u j) : integral w v xs≤integral w u xs := by
  induction xs with
  | nil=>simp [integral]
  | cons x xs ih=>
    have hx:=h x (by simp)
    have htail:=ih (fun j hj=>h j (by simp [hj]))
    have hprod:=Int.mul_le_mul_of_nonneg_left hx (by omega : 0≤(w x:Int))
    simp [integral];omega

-- Partition by an arbitrary predicate; the two disjoint blocks sum exactly.
theorem measure_partition {n : Nat} (w : Fin n → Nat) (p : Fin n → Bool) (xs : List (Fin n)) :
    measure w (xs.filter p)+measure w (xs.filter (fun j=>!p j))=measure w xs := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>
    cases h:p x <;> simp [measure,h] <;> omega
theorem integral_partition {n : Nat} (w : Fin n → Nat) (v : Fin n → Int) (p : Fin n → Bool) (xs : List (Fin n)) :
    integral w v (xs.filter p)+integral w v (xs.filter (fun j=>!p j))=integral w v xs := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>cases h:p x <;> simp [integral,h] <;> omega
def level {n : Nat} (v : Fin n → Int) (a : Int) (xs : List (Fin n)) := xs.filter (fun j=>v j==a)
theorem level_exact {n : Nat} (v : Fin n → Int) (a : Int) (xs : List (Fin n)) (j : Fin n) :
    j∈level v a xs ↔ j∈xs∧v j=a := by simp [level]
theorem integral_level {n : Nat} (w : Fin n → Nat) (v : Fin n → Int) (a : Int) (xs : List (Fin n)) :
    integral w v (level v a xs)=(measure w (level v a xs):Int)*a := by
  have h : ∀ j∈level v a xs,v j=a := by intro j hj;exact ((level_exact v a xs j).mp hj).2
  have h1:=integral_monotone w v (fun _=>a) (level v a xs) (fun j hj=>by rw [h j hj];omega)
  have h2:=integral_monotone w (fun _=>a) v (level v a xs) (fun j hj=>by rw [h j hj];omega)
  rw [integral_const] at h1 h2
  omega

-- Nonnegative weighted deviation and exact bad-event Markov bound.
def weightedDeviation {n : Nat} (w diff : Fin n → Nat) : List (Fin n) → Nat
  | []=>0
  | j::js=>w j*diff j+weightedDeviation w diff js
def badEvent {n : Nat} (diff : Fin n → Nat) (p q : Nat) (xs : List (Fin n)) :=
    xs.filter (fun j=>p≤q*diff j)
theorem bad_event_exact {n : Nat} (diff : Fin n → Nat) (p q : Nat) (xs : List (Fin n)) (j : Fin n) :
    j∈badEvent diff p q xs ↔ j∈xs∧p≤q*diff j := by simp [badEvent]
theorem finite_markov_bound {n : Nat} (w diff : Fin n → Nat) (p q : Nat) (xs : List (Fin n)) :
    p*measure w (badEvent diff p q xs)≤q*weightedDeviation w diff xs := by
  induction xs with
  | nil=>simp [badEvent,measure,weightedDeviation]
  | cons j js ih=>
    unfold badEvent at *
    simp only [List.filter_cons,weightedDeviation]
    by_cases h:p≤q*diff j
    · simp [h,measure,Nat.mul_add]
      have hp:=Nat.mul_le_mul_left (w j) h
      grind
    · simp [h,Nat.mul_add]
      omega

-- Finite tail certificate using exact comparison and explicit finite bounds.
def checkTail (xs : List Nat) (threshold i : Nat) : Bool :=
    (xs.drop i).all (fun x=>x<threshold)
theorem check_tail_exact (xs : List Nat) (threshold i : Nat) :
    checkTail xs threshold i=true ↔ ∀ x∈xs.drop i,x<threshold := by simp [checkTail,List.all_eq_true]


-- Incremental suffix diameter identity used by the O(m²) backward recurrence.
theorem diameter_cons {n : Nat} (d : Fin n → Fin n → Nat) (hm : MetricLaws d)
    (x : Fin n) (xs : List (Fin n)) :
    diameter d (x::xs)=max (maxList (xs.map (d x))) (diameter d xs) := by
  apply Nat.le_antisymm
  · rw [diameter_exact]
    intro i hi j hj
    have hi' := List.mem_cons.mp hi
    have hj' := List.mem_cons.mp hj
    have hdiag : d x x=0 := (hm.1 x x).mpr rfl
    rcases hi' with hix|hi
    · rw [hix]
      rcases hj' with hjx|hj
      · rw [hjx,hdiag];omega
      · have h0 := (max_list_bound (xs.map (d x)) (maxList (xs.map (d x)))).mp (Nat.le_refl _)
        have h1 := h0 (d x j) (List.mem_map.mpr ⟨j,hj,rfl⟩)
        omega
    · rcases hj' with hjx|hj
      · rw [hjx,hm.2.1 i x]
        have h0 := (max_list_bound (xs.map (d x)) (maxList (xs.map (d x)))).mp (Nat.le_refl _)
        have h1 := h0 (d x i) (List.mem_map.mpr ⟨i,hi,rfl⟩)
        omega
      · have h0 := (diameter_exact d xs (diameter d xs)).mp (Nat.le_refl _)
        have h1 := h0 i hi j hj
        omega
  · apply Nat.max_le.mpr
    constructor
    · rw [max_list_bound]
      intro a ha
      rcases List.mem_map.mp ha with ⟨j,hj,rfl⟩
      exact (diameter_exact d (x::xs) _).mp (Nat.le_refl _) x (by simp) j (by simp [hj])
    · rw [diameter_exact]
      intro i hi j hj
      exact (diameter_exact d (x::xs) _).mp (Nat.le_refl _) i (by simp [hi]) j (by simp [hj])

def earliestTail (threshold : Nat) : List Nat → Nat
  | []=>0
  | x::xs=>let k:=earliestTail threshold xs; if k=0∧x<threshold then 0 else k+1

theorem earliest_tail_bound (threshold : Nat) (xs : List Nat) :
    earliestTail threshold xs≤xs.length := by
  induction xs with
  | nil=>simp [earliestTail]
  | cons x xs ih=>simp [earliestTail];split <;> omega

theorem earliest_tail_exact (threshold : Nat) (xs : List Nat) (i : Nat) :
    checkTail xs threshold i=true ↔ earliestTail threshold xs≤i := by
  induction xs generalizing i with
  | nil=>simp [checkTail,earliestTail]
  | cons x xs ih=>
    cases i with
    | zero =>
      have h0:=ih 0
      simp [checkTail] at h0
      simp [checkTail,earliestTail,h0]
      grind
    | succ i =>
      have h:=ih i
      simp [checkTail] at h
      simp [checkTail,earliestTail,h]
      split
      · rename_i h'
        omega
      · omega

theorem earliest_tail_is_witness (threshold : Nat) (xs : List Nat) :
    checkTail xs threshold (earliestTail threshold xs)=true :=
  (earliest_tail_exact threshold xs _).mpr (Nat.le_refl _)
theorem no_earlier_tail (threshold : Nat) (xs : List Nat) (i : Nat)
    (h : i<earliestTail threshold xs) : checkTail xs threshold i=false := by
  cases h' : checkTail xs threshold i
  · rfl
  · have hh:=(earliest_tail_exact threshold xs i).mp h';omega

theorem deviation_bound {n : Nat} (w diff : Fin n → Nat) (e : Nat) (xs : List (Fin n))
    (h : ∀ j∈xs, w j>0 → diff j≤e) :
    weightedDeviation w diff xs≤e*measure w xs := by
  induction xs with
  | nil=>simp [weightedDeviation,measure]
  | cons j js ih=>
    have ht:=ih (fun i hi=>h i (by simp [hi]))
    by_cases hw:w j=0
    · simp [weightedDeviation,measure,hw];exact ht
    · have h1:=h j (by simp) (by omega)
      have h2:=Nat.mul_le_mul_left (w j) h1
      simp [weightedDeviation,measure,Nat.mul_add]
      grind

-- Finite Fubini: exact finite sums, independent of order.
def isum {α : Type} (f : α → Int) : List α → Int
  | []=>0
  | x::xs=>f x+isum f xs
theorem isum_add {α : Type} (f g : α → Int) (xs : List α) :
    isum (fun x=>f x+g x) xs=isum f xs+isum g xs := by
  induction xs with
  | nil=>simp [isum]
  | cons x xs ih=>simp [isum,ih];omega
theorem isum_zero {α : Type} (xs : List α) : isum (fun _=>0) xs=0 := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [isum,ih]
theorem isum_scale {α : Type} (a : Int) (f : α → Int) (xs : List α) :
    isum (fun x=>a*f x) xs=a*isum f xs := by
  induction xs with
  | nil=>simp [isum]
  | cons x xs ih=>simp [isum,ih];grind
theorem isum_swap {α β : Type} (f : α → β → Int) (xs : List α) (ys : List β) :
    isum (fun x=>isum (f x) ys) xs=isum (fun y=>isum (fun x=>f x y) xs) ys := by
  induction xs with
  | nil=>simp [isum,isum_zero]
  | cons x xs ih=>
    simp [isum,ih,←isum_add]
def productIntegral {n m : Nat} (a : Fin n → Nat) (b : Fin m → Nat)
    (v : Fin n → Fin m → Int) (xs : List (Fin n)) (ys : List (Fin m)) :=
  isum (fun i=>isum (fun j=>(a i:Int)*(b j:Int)*v i j) ys) xs
theorem finite_fubini_rows {n m : Nat} (a : Fin n → Nat) (b : Fin m → Nat)
    (v : Fin n → Fin m → Int) (xs : List (Fin n)) (ys : List (Fin m)) :
    productIntegral a b v xs ys=isum (fun i=>(a i:Int)*isum (fun j=>(b j:Int)*v i j) ys) xs := by
  unfold productIntegral
  apply congrArg (fun f=>isum f xs)
  funext i
  rw [←isum_scale]
  apply congrArg (fun f=>isum f ys)
  funext j;grind
theorem finite_fubini_columns {n m : Nat} (a : Fin n → Nat) (b : Fin m → Nat)
    (v : Fin n → Fin m → Int) (xs : List (Fin n)) (ys : List (Fin m)) :
    productIntegral a b v xs ys=isum (fun j=>(b j:Int)*isum (fun i=>(a i:Int)*v i j) xs) ys := by
  unfold productIntegral
  rw [isum_swap]
  apply congrArg (fun f=>isum f ys)
  funext j
  rw [←isum_scale]
  apply congrArg (fun f=>isum f xs)
  funext i;grind


theorem measure_bound {n : Nat} (w : Fin n → Nat) (xs : List (Fin n)) (M : Nat)
    (h : ∀ j∈xs,w j≤M) : measure w xs≤xs.length*M := by
  induction xs with
  | nil=>simp [measure]
  | cons j js ih=>
    have h1:=h j (by simp)
    have h2:=ih (fun i hi=>h i (by simp [hi]))
    simp [measure,Nat.add_mul];omega

-- Exact certificate for grouping by distinct level values.
theorem level_mass_as_sum {n : Nat} (w : Fin n → Nat) (v : Fin n → Int)
    (a : Int) (xs : List (Fin n)) :
    (measure w (level v a xs):Int)=isum (fun j=>if v j=a then (w j:Int) else 0) xs := by
  induction xs with
  | nil=>simp [measure,level,isum]
  | cons j js ih=>
    by_cases h:v j=a
    · simp [level,measure,isum,h] at *
      omega
    · simp [level,isum,h] at *
      exact ih

theorem distinct_indicator_sum (levels : List Int) (v c : Int) (hn : levels.Nodup) :
    isum (fun a=>if v=a then c else 0) levels=if v∈levels then c else 0 := by
  induction levels with
  | nil=>simp [isum]
  | cons a as ih=>
    have hh:=List.nodup_cons.mp hn
    by_cases h:v=a
    · have hn' : v∉as := by rw [h];exact hh.1
      have hz:=ih hh.2
      simp [hn'] at hz
      simp only [isum]
      rw [show (if v=a then c else 0)=c by simp [h],hz]
      simp [h]
    · simp [isum,h,ih hh.2]

theorem integral_as_isum {n : Nat} (w : Fin n → Nat) (v : Fin n → Int) (xs : List (Fin n)) :
    integral w v xs=isum (fun j=>(w j:Int)*v j) xs := by
  induction xs with
  | nil=>rfl
  | cons j js ih=>simp [integral,isum,ih]

theorem simple_function_grouping {n : Nat} (w : Fin n → Nat) (v : Fin n → Int)
    (xs : List (Fin n)) (levels : List Int) (hn : levels.Nodup)
    (cover : ∀ j∈xs,v j∈levels) :
    isum (fun a=>a*(measure w (level v a xs):Int)) levels=integral w v xs := by
  have h : (fun a=>a*(measure w (level v a xs):Int)) =
      (fun a=>isum (fun j=>if v j=a then (w j:Int)*v j else 0) xs) := by
    funext a
    rw [level_mass_as_sum,←isum_scale]
    apply congrArg (fun f=>isum f xs)
    funext j
    by_cases h:v j=a <;> simp [h] <;> grind
  rw [h,isum_swap,integral_as_isum]
  have hsum : ∀ ys : List (Fin n), (∀ j∈ys,v j∈levels) →
      isum (fun j=>isum (fun a=>if v j=a then (w j:Int)*v j else 0) levels) ys
      =isum (fun j=>(w j:Int)*v j) ys := by
    intro ys hh
    induction ys with
    | nil=>rfl
    | cons j js ih=>
      have hj:=hh j (by simp)
      have ht:=ih (fun i hi=>hh i (by simp [hi]))
      simp [isum,distinct_indicator_sum levels (v j) ((w j:Int)*v j) hn,hj,ht]
  exact hsum xs cover

end MathKit.FiniteMetricMeasure
