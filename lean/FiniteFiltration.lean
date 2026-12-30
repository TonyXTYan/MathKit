import Std
namespace MathKit.FiniteFiltration
open Lean.Grind

def sumR {α : Type} (f : α→Rat) : List α→Rat
  | []=>0
  | x::xs=>f x+sumR f xs
theorem sum_append {α : Type} (f : α→Rat) (xs ys : List α) :
    sumR f (xs++ys)=sumR f xs+sumR f ys := by
  induction xs with
  | nil=>simp [sumR];grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_add {α : Type} (f g : α→Rat) (xs : List α) :
    sumR (fun x=>f x+g x) xs=sumR f xs+sumR g xs := by
  induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_mul {α : Type} (c : Rat) (f : α→Rat) (xs : List α) :
    sumR (fun x=>c*f x) xs=c*sumR f xs := by
  induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_congr {α : Type} (f g : α→Rat) (xs : List α) (h : ∀ x∈xs,f x=g x) :
    sumR f xs=sumR g xs := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [sumR,h x (by simp),ih (fun y hy=>h y (by simp [hy]))]
theorem sum_nonneg {α : Type} (f : α→Rat) (xs : List α) (h : ∀ x∈xs,0≤f x) :
    0≤sumR f xs := by
  induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>
    have h1:=h x (by simp)
    have h2:=ih (fun y hy=>h y (by simp [hy]))
    simp [sumR];grind
theorem sum_positive {α : Type} (f : α→Rat) (xs : List α) (h : ∀ x∈xs,0<f x) (hne : xs≠[]) :
    0<sumR f xs := by
  cases xs with
  | nil=>contradiction
  | cons x xs=>
    have h1:=h x (by simp)
    have h2:=sum_nonneg f xs (fun y hy=>Rat.le_of_lt (h y (by simp [hy])))
    simp [sumR];grind
theorem sum_mono {α : Type} (f g : α→Rat) (xs : List α) (h : ∀ x∈xs,f x≤g x) :
    sumR f xs≤sumR g xs := by
  induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>
    have h1:=h x (by simp)
    have h2:=ih (fun y hy=>h y (by simp [hy]))
    simp [sumR];grind
theorem sum_flatmap {α β : Type} (f : β→Rat) (g : α→List β) (xs : List α) :
    sumR f (xs.flatMap g)=sumR (fun x=>sumR f (g x)) xs := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [sumR,sum_append,ih]

def mass (w : α→Rat) (xs : List α) := sumR w xs
def weighted (w v : α→Rat) (xs : List α) := sumR (fun x=>w x*v x) xs
def cell (p : α→Nat) (xs : List α) (k : Nat) := xs.filter (fun x=>p x==k)
def conditional (w v : α→Rat) (p : α→Nat) (xs : List α) (k : Nat) :=
  weighted w v (cell p xs k)/mass w (cell p xs k)

theorem cell_member (p : α→Nat) (xs : List α) (k : Nat) (x : α) :
    x∈cell p xs k ↔ x∈xs ∧ p x=k := by simp [cell]
theorem cell_nonempty (p : α→Nat) (xs : List α) (x : α) (hx : x∈xs) :
    cell p xs (p x)≠[] := by
  have hm : x∈cell p xs (p x):=(cell_member p xs _ _).2 ⟨hx,rfl⟩
  intro h;rw [h] at hm;exact List.not_mem_nil hm
theorem mass_positive (w : α→Rat) (xs : List α) (h : ∀ x∈xs,0<w x) (hne : xs≠[]) :
    0<mass w xs := sum_positive w xs h hne
theorem conditional_mass_positive (w : α→Rat) (p : α→Nat) (xs : List α) (x : α)
    (hx : x∈xs) (h : ∀ x∈xs,0<w x) : 0<mass w (cell p xs (p x)) := by
  apply mass_positive
  · intro y hy;exact h y ((cell_member p xs _ _).1 hy).1
  · exact cell_nonempty p xs x hx
theorem conditional_balance (w v : α→Rat) (p : α→Nat) (xs : List α) (k : Nat)
    (h : mass w (cell p xs k)≠0) :
    mass w (cell p xs k)*conditional w v p xs k=weighted w v (cell p xs k) := by
  simp [conditional];grind
theorem weighted_constant (w : α→Rat) (c : Rat) (xs : List α) :
    weighted w (fun _=>c) xs=c*mass w xs := by
  simp [weighted,mass,←sum_mul];apply sum_congr;intro x _;grind
theorem conditional_constant (w v : α→Rat) (p : α→Nat) (xs : List α) (k : Nat) (c : Rat)
    (h : mass w (cell p xs k)≠0) (hv : ∀ x∈cell p xs k,v x=c) :
    conditional w v p xs k=c := by
  have he : weighted w v (cell p xs k)=weighted w (fun _=>c) (cell p xs k) := by
    apply sum_congr;intro x hx;rw [hv x hx]
  rw [conditional,he,weighted_constant];grind
theorem conditional_linear (w u v : α→Rat) (p : α→Nat) (xs : List α) (k : Nat) :
    conditional w (fun x=>u x+v x) p xs k=conditional w u p xs k+conditional w v p xs k := by
  have he : weighted w (fun x=>u x+v x) (cell p xs k)=
      weighted w u (cell p xs k)+weighted w v (cell p xs k) := by
    simp [weighted,←sum_add];apply sum_congr;intro x _;grind
  simp [conditional,he];grind
theorem conditional_bounds (w v : α→Rat) (p : α→Nat) (xs : List α) (k : Nat) (lo hi : Rat)
    (h : 0<mass w (cell p xs k)) (hw : ∀ x∈cell p xs k,0≤w x)
    (hv : ∀ x∈cell p xs k,lo≤v x ∧ v x≤hi) :
    lo≤conditional w v p xs k ∧ conditional w v p xs k≤hi := by
  have hl:=sum_mono (fun x=>lo*w x) (fun x=>w x*v x) (cell p xs k) (by
    intro x hx;have hh:=Rat.mul_le_mul_of_nonneg_right (hv x hx).1 (hw x hx);grind)
  have hu:=sum_mono (fun x=>w x*v x) (fun x=>hi*w x) (cell p xs k) (by
    intro x hx;have hh:=Rat.mul_le_mul_of_nonneg_right (hv x hx).2 (hw x hx);grind)
  rw [sum_mul] at hl hu
  have hb:=conditional_balance w v p xs k (by grind)
  simp [mass,weighted] at hb h
  constructor
  · apply Rat.le_of_mul_le_mul_right _ h
    grind
  · apply Rat.le_of_mul_le_mul_right _ h
    grind

-- The list checker corresponds to per-label map checks in the ports.
def measurable [DecidableEq β] (p : α→Nat) (v : α→β) (xs : List α) : Bool :=
  xs.all (fun x=>xs.all (fun y=>decide (p x=p y → v x=v y)))
theorem measurable_correct [DecidableEq β] (p : α→Nat) (v : α→β) (xs : List α) :
    measurable p v xs=true ↔ ∀ x∈xs,∀ y∈xs,p x=p y→v x=v y := by
  simp [measurable,List.all_eq_true] <;> grind
def refines (prior next : α→Nat) (xs : List α) := measurable next prior xs
theorem refines_correct (prior next : α→Nat) (xs : List α) :
    refines prior next xs=true ↔ ∀ x∈xs,∀ y∈xs,next x=next y→prior x=prior y :=
  measurable_correct next prior xs

-- Exact checker for the same per-outcome conditional mean test as the ports.
def martingaleStep (w : α→Rat) (p : α→Nat) (X Y : α→Rat) (xs : List α) : Bool :=
  measurable p X xs && xs.all (fun x=>decide (conditional w Y p xs (p x)=X x))

theorem martingale_step_correct (w : α→Rat) (p : α→Nat) (X Y : α→Rat) (xs : List α) :
    martingaleStep w p X Y xs=true ↔
      (∀ a∈xs,∀ b∈xs,p a=p b→X a=X b) ∧
      (∀ x∈xs,conditional w Y p xs (p x)=X x) := by
  simp [martingaleStep,measurable_correct,List.all_eq_true]

theorem martingale_cell_balance (w : α→Rat) (p : α→Nat) (X Y : α→Rat) (xs : List α)
    (h : martingaleStep w p X Y xs=true) (hw : ∀ x∈xs,0<w x) (a : α) (ha : a∈xs) :
    weighted w Y (cell p xs (p a))=weighted w X (cell p xs (p a)) := by
  obtain ⟨ad,mg⟩:=(martingale_step_correct w p X Y xs).1 h
  have hp:=conditional_mass_positive w p xs a ha hw
  have hb:=conditional_balance w Y p xs (p a) (by grind)
  rw [mg a ha] at hb
  have he : weighted w X (cell p xs (p a))=weighted w (fun _=>X a) (cell p xs (p a)) := by
    apply sum_congr
    intro x hx
    obtain ⟨hx1,hx2⟩:=(cell_member p xs _ _).1 hx
    rw [ad x hx1 a ha hx2]
  rw [he,weighted_constant]
  grind

-- Finite weighted Markov inequality, not a limit theorem.
def indicator (a : Rat) (X : α→Rat) (x : α) : Rat := if a≤X x then 1 else 0
theorem finite_markov_bound (w X : α→Rat) (xs : List α) (a : Rat)
    (_ha : 0<a) (hw : ∀ x∈xs,0≤w x) (hx : ∀ x∈xs,0≤X x) :
    a*weighted w (indicator a X) xs≤weighted w X xs := by
  have h := sum_mono (fun x=>a*(w x*indicator a X x)) (fun x=>w x*X x) xs (by
    intro x hx'
    by_cases h: a≤X x
    · have hh:=Rat.mul_le_mul_of_nonneg_left h (hw x hx')
      simp [indicator,h];grind
    · have hh:=Rat.mul_nonneg (hw x hx') (hx x hx')
      simp [indicator,h];grind)
  simpa [weighted,sum_mul] using h

-- Partition aggregates: exact tower and global balance when cells partition the list.
-- The explicit grouping hypothesis is represented by list permutation, without dropping occurrences.
theorem sum_perm {α : Type} (f : α→Rat) {xs ys : List α} (h : xs.Perm ys) :
    sumR f xs=sumR f ys := by
  induction h with
  | nil=>rfl
  | cons x _ ih=>simp [sumR,ih]
  | swap x y xs=>simp [sumR];grind
  | trans _ _ ha hb=>exact ha.trans hb

theorem aggregate_balance (w v : α→Rat) (p : α→Nat) (xs : List α) (ks : List Nat)
    (partition : (ks.flatMap (cell p xs)).Perm xs)
    (h : ∀ k∈ks,mass w (cell p xs k)≠0) :
    sumR (fun k=>mass w (cell p xs k)*conditional w v p xs k) ks=weighted w v xs := by
  calc
    _=sumR (fun k=>weighted w v (cell p xs k)) ks:=sum_congr _ _ _ (fun k hk=>conditional_balance w v p xs k (h k hk))
    _=weighted w v (ks.flatMap (cell p xs)):=by simp [weighted,sum_flatmap]
    _=weighted w v xs:=sum_perm _ partition

-- Exact weighted expectation of conditional means inside a coarse cell after finer grouping.
theorem tower_cell (w v : α→Rat) (coarse fine : α→Nat) (xs : List α) (k : Nat) (ks : List Nat)
    (partition : (ks.flatMap (cell fine (cell coarse xs k))).Perm (cell coarse xs k))
    (h : ∀ j∈ks,mass w (cell fine (cell coarse xs k) j)≠0) :
    sumR (fun j=>mass w (cell fine (cell coarse xs k) j)*conditional w v fine (cell coarse xs k) j) ks /
      mass w (cell coarse xs k)=conditional w v coarse xs k := by
  rw [aggregate_balance w v fine (cell coarse xs k) ks partition h];rfl

-- Stopping event measurability, exact finite check up to a stated horizon.
def stoppingTime (p : Nat→α→Nat) (τ : α→Nat) (xs : List α) (T : Nat) : Bool :=
  (List.range T).all (fun t=>measurable (p t) (fun x=>decide (τ x≤t)) xs)
theorem stopping_correct (p : Nat→α→Nat) (τ : α→Nat) (xs : List α) (T : Nat) :
    stoppingTime p τ xs T=true ↔ ∀ t<T,∀ x∈xs,∀ y∈xs,p t x=p t y→(τ x≤t ↔ τ y≤t) := by
  simp [stoppingTime,List.all_eq_true,measurable_correct]

def stopped (X : Nat→α→Rat) (τ : α→Nat) (t : Nat) (x : α) := X (min t (τ x)) x
theorem stopped_inactive (X : Nat→α→Rat) (τ : α→Nat) (t : Nat) (x : α) (h : τ x≤t) :
    stopped X τ (t+1) x=stopped X τ t x := by
  simp [stopped,Nat.min_eq_right h,Nat.min_eq_right (show τ x≤t+1 by omega)]
theorem stopped_active (X : Nat→α→Rat) (τ : α→Nat) (t : Nat) (x : α) (h : t<τ x) :
    stopped X τ t x=X t x ∧ stopped X τ (t+1) x=X (t+1) x := by
  simp [stopped,Nat.min_eq_left (show t≤τ x by omega),Nat.min_eq_left (show t+1≤τ x by omega)]
theorem cutoff_equal (p : Nat→α→Nat) (τ : α→Nat) (xs : List α) (t : Nat) (a b : α)
    (ha : a∈xs) (hb : b∈xs)
    (h : ∀ s≤t,p s a=p s b)
    (hst : ∀ s≤t,∀ x∈xs,∀ y∈xs,p s x=p s y→(τ x≤s ↔ τ y≤s)) :
    min t (τ a)=min t (τ b) := by
  by_cases ha' : τ a≤t
  · have hb' := (hst (τ a) ha' a ha b hb (h _ ha')).1 (by omega)
    have hb'' : τ b≤t := by omega
    have ha'' := (hst (τ b) hb'' a ha b hb (h _ hb'')).2 (by omega)
    omega
  · have hb' : ¬τ b≤t := by intro H;exact ha' ((hst t (by omega) a ha b hb (h _ (by omega))).2 H)
    omega

theorem stopped_adapted (X : Nat→α→Rat) (p : Nat→α→Nat) (τ : α→Nat) (xs : List α) (t : Nat)
    (ref : ∀ s≤t,∀ a∈xs,∀ b∈xs,p t a=p t b→p s a=p s b)
    (ad : ∀ s≤t,∀ a∈xs,∀ b∈xs,p s a=p s b→X s a=X s b)
    (hst : ∀ s≤t,∀ a∈xs,∀ b∈xs,p s a=p s b→(τ a≤s ↔ τ b≤s))
    (a b : α) (ha : a∈xs) (hb : b∈xs) (hp : p t a=p t b) :
    stopped X τ t a=stopped X τ t b := by
  have hc:=cutoff_equal p τ xs t a b ha hb (fun s hs=>ref s hs a ha b hb hp) hst
  unfold stopped
  rw [←hc];exact ad _ (by omega) a ha b hb (ref _ (by omega) a ha b hb hp)

theorem homogeneous_stopping_cell (p : α→Nat) (τ : α→Nat) (xs : List α) (t k : Nat)
    (h : ∀ x∈xs,∀ y∈xs,p x=p y→(τ x≤t ↔ τ y≤t)) :
    (∀ x∈cell p xs k,τ x≤t) ∨ (∀ x∈cell p xs k,t<τ x) := by
  by_cases he : ∃ x∈cell p xs k,τ x≤t
  · obtain ⟨a,ha,hat⟩:=he
    left;intro b hb
    obtain ⟨ha1,ha2⟩:=(cell_member p xs _ _).1 ha
    obtain ⟨hb1,hb2⟩:=(cell_member p xs _ _).1 hb
    exact (h a ha1 b hb1 (by rw [ha2,hb2])).1 hat
  · right;intro a ha
    have hn : ¬τ a≤t := by intro hh;exact he ⟨a,ha,hh⟩
    omega

-- One martingale conditional-balance step on each atom. If the stopping
-- event is measurable, either all of an atom are inactive or all active.
theorem stopped_atom_balance (w : α→Rat) (X : Nat→α→Rat) (τ : α→Nat) (t : Nat) (atom : List α)
    (hom : (∀ x∈atom,τ x≤t) ∨ (∀ x∈atom,t<τ x))
    (mg : weighted w (X (t+1)) atom=weighted w (X t) atom) :
    weighted w (stopped X τ (t+1)) atom=weighted w (stopped X τ t) atom := by
  cases hom with
  | inl h=>exact sum_congr _ _ _ (fun x hx=>by rw [stopped_inactive X τ t x (h x hx)])
  | inr h=>
    calc
      _=weighted w (X (t+1)) atom:=sum_congr _ _ _ (fun x hx=>by rw [(stopped_active X τ t x (h x hx)).2])
      _=weighted w (X t) atom:=mg
      _=weighted w (stopped X τ t) atom:=sum_congr _ _ _ (fun x hx=>by rw [(stopped_active X τ t x (h x hx)).1])

theorem stopped_martingale_step (w : α→Rat) (X : Nat→α→Rat) (p : Nat→α→Nat)
    (τ : α→Nat) (xs : List α) (t : Nat)
    (hw : ∀ x∈xs,0<w x)
    (ref : ∀ s≤t,∀ a∈xs,∀ b∈xs,p t a=p t b→p s a=p s b)
    (ad : ∀ s≤t,∀ a∈xs,∀ b∈xs,p s a=p s b→X s a=X s b)
    (hst : ∀ s≤t,∀ a∈xs,∀ b∈xs,p s a=p s b→(τ a≤s ↔ τ b≤s))
    (mg : martingaleStep w (p t) (X t) (X (t+1)) xs=true) :
    martingaleStep w (p t) (stopped X τ t) (stopped X τ (t+1)) xs=true := by
  apply (martingale_step_correct w (p t) (stopped X τ t) (stopped X τ (t+1)) xs).2
  have ha:=stopped_adapted X p τ xs t ref ad hst
  refine ⟨(fun a ha' b hb hp=>ha a b ha' hb hp),?_⟩
  intro a am
  have hmass:=conditional_mass_positive w (p t) xs a am hw
  have orig:=martingale_cell_balance w (p t) (X t) (X (t+1)) xs mg hw a am
  have hom:=homogeneous_stopping_cell (p t) τ xs t (p t a) (hst t (by omega))
  have he:=stopped_atom_balance w X τ t _ hom orig
  have hb:=conditional_balance w (stopped X τ (t+1)) (p t) xs (p t a) (by grind)
  have hc : weighted w (stopped X τ t) (cell (p t) xs (p t a)) =
      weighted w (fun _=>stopped X τ t a) (cell (p t) xs (p t a)) := by
    apply sum_congr
    intro b bm
    obtain ⟨bm1,bm2⟩:=(cell_member (p t) xs _ _).1 bm
    rw [ha b a bm1 am bm2]
  rw [weighted_constant] at hc
  grind

theorem stopped_global_balance (w : α→Rat) (X : Nat→α→Rat) (τ : α→Nat) (t : Nat) (xs : List α) (p : α→Nat) (ks : List Nat)
    (partition : (ks.flatMap (cell p xs)).Perm xs)
    (hom : ∀ k∈ks,(∀ x∈cell p xs k,τ x≤t) ∨ (∀ x∈cell p xs k,t<τ x))
    (mg : ∀ k∈ks,weighted w (X (t+1)) (cell p xs k)=weighted w (X t) (cell p xs k)) :
    weighted w (stopped X τ (t+1)) xs=weighted w (stopped X τ t) xs := by
  calc
    _=weighted w (stopped X τ (t+1)) (ks.flatMap (cell p xs)):= (sum_perm _ partition).symm
    _=sumR (fun k=>weighted w (stopped X τ (t+1)) (cell p xs k)) ks:=by simp [weighted,sum_flatmap]
    _=sumR (fun k=>weighted w (stopped X τ t) (cell p xs k)) ks:=sum_congr _ _ _ (fun k hk=>stopped_atom_balance w X τ t _ (hom k hk) (mg k hk))
    _=weighted w (stopped X τ t) (ks.flatMap (cell p xs)):=by simp [weighted,sum_flatmap]
    _=weighted w (stopped X τ t) xs:=sum_perm _ partition

theorem bounded_optional_stopping (w : α→Rat) (X : Nat→α→Rat) (τ : α→Nat) (T : Nat) (xs : List α)
    (h : ∀ t<T,weighted w (stopped X τ (t+1)) xs=weighted w (stopped X τ t) xs)
    (bound : ∀ x∈xs,τ x≤T) :
    weighted w (fun x=>X (τ x) x) xs=weighted w (X 0) xs := by
  have he : ∀ t≤T,weighted w (stopped X τ t) xs=weighted w (stopped X τ 0) xs := by
    intro t;induction t with
    | zero=>simp
    | succ t ih=>intro ht;rw [h t (by omega),ih (by omega)]
  calc
    _=weighted w (stopped X τ T) xs:=sum_congr _ _ _ (fun x hx=>by simp [stopped,Nat.min_eq_right (bound x hx)])
    _=weighted w (stopped X τ 0) xs:=he T (by omega)
    _=weighted w (X 0) xs:=sum_congr _ _ _ (fun x _=>by simp [stopped])

-- Geometric finite summation certificates, parameter q=1-p. Tail after k failures.
def geometricPrefix (p q : Rat) : Nat→Rat
  | 0=>0
  | n+1=>geometricPrefix p q n+p*q^n
theorem geometric_mass (p q : Rat) (h : p+q=1) (n : Nat) :
    geometricPrefix p q n+q^n=1 := by
  induction n with
  | zero=>simp [geometricPrefix] <;> grind
  | succ n ih=>simp [geometricPrefix,Semiring.pow_succ];grind

theorem geometric_cdf_increment (p q : Rat) (n : Nat) :
    geometricPrefix p q (n+1)-geometricPrefix p q n=p*q^n := by simp [geometricPrefix];grind

-- Exact rational first-step moment equations for geometric failures.
theorem geometric_mean (p q m : Rat) (hp:p≠0) (h:p+q=1) (recurrence:m=q*(1+m)) :
    m=q/p := by grind
theorem geometric_variance (p q m v : Rat) (hp:p≠0) (h:p+q=1)
    (hm:m=q/p) (recurrence:v=q*v+p*q*(1+m)^2) : v=q/(p*p) := by grind

end MathKit.FiniteFiltration
