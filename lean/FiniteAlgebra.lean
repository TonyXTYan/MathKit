import Std

namespace MathKit.FiniteAlgebra

/- The zero-based arrays in the ports are finite functions. Composition
   is p[q[i]], so q is applied first. Inverse validation is exhaustive. -/
def compose {n : Nat} (p q : Fin n → Fin n) (i : Fin n) := p (q i)
def identity {n : Nat} (i : Fin n) := i

def checkInverse {n : Nat} (p q : Fin n → Fin n) : Bool :=
  (List.finRange n).all (fun i => decide (p (q i)=i) && decide (q (p i)=i))

theorem check_inverse_correct {n : Nat} (p q : Fin n → Fin n) :
    checkInverse p q = true ↔ ∀ i, p (q i)=i ∧ q (p i)=i := by
  simp [checkInverse,List.all_eq_true]

theorem compose_assoc {n : Nat} (p q r : Fin n → Fin n) :
    compose (compose p q) r = compose p (compose q r) := rfl

theorem compose_identity_left {n : Nat} (p : Fin n → Fin n) : compose identity p = p := rfl
theorem compose_identity_right {n : Nat} (p : Fin n → Fin n) : compose p identity = p := rfl

theorem inverse_composition {n : Nat} (p pi q qi : Fin n → Fin n)
    (hp : checkInverse p pi=true) (hq : checkInverse q qi=true) :
    checkInverse (compose p q) (compose qi pi)=true := by
  apply (check_inverse_correct _ _).mpr
  intro i
  have hp' := (check_inverse_correct p pi).mp hp
  have hq' := (check_inverse_correct q qi).mp hq
  simp only [compose]
  rw [(hq' (pi i)).1,(hp' i).1,(hp' (q i)).2,(hq' i).2]
  trivial

theorem inverse_unique {n : Nat} (p q r : Fin n → Fin n)
    (hq : checkInverse p q=true) (hr : checkInverse p r=true) : q=r := by
  funext i
  have hq' := (check_inverse_correct p q).mp hq
  have hr' := (check_inverse_correct p r).mp hr
  calc
    q i = q (p (r i)) := by rw [(hr' i).1]
    _ = r i := (hq' (r i)).2

theorem action_composition {n : Nat} (p q : Fin n → Fin n) (i : Fin n) :
    compose p q i = p (q i) := rfl

/- Finite indexed operation-table checker. A supplied table is accepted
   only if every entry obeys the exact group laws. Its index type enforces
   closure. This also certifies Cayley tables of the generated permutations. -/
structure GroupData (n : Nat) where
  one : Fin n
  mul : Fin n → Fin n → Fin n
  inv : Fin n → Fin n

def GroupLaws {n : Nat} (g : GroupData n) : Prop :=
  (∀ x, g.mul g.one x=x ∧ g.mul x g.one=x ∧ g.mul (g.inv x) x=g.one ∧ g.mul x (g.inv x)=g.one) ∧
  (∀ x y z, g.mul (g.mul x y) z=g.mul x (g.mul y z))

def checkGroup {n : Nat} (g : GroupData n) : Bool :=
  let r := List.finRange n
  r.all (fun x => decide (g.mul g.one x=x) && decide (g.mul x g.one=x) &&
    decide (g.mul (g.inv x) x=g.one) && decide (g.mul x (g.inv x)=g.one)) &&
  r.all (fun x => r.all (fun y => r.all (fun z => decide (g.mul (g.mul x y) z=g.mul x (g.mul y z)))))

theorem group_checker_correct {n : Nat} (g : GroupData n) :
    checkGroup g = true ↔ GroupLaws g := by
  simp [checkGroup,GroupLaws,List.all_eq_true,and_assoc]

def SubgroupLaws {n : Nat} (g : GroupData n) (h : List (Fin n)) : Prop :=
  g.one ∈ h ∧ (∀ x ∈ h, g.inv x ∈ h ∧ ∀ y ∈ h, g.mul x y ∈ h)

def checkSubgroup {n : Nat} (g : GroupData n) (h : List (Fin n)) : Bool :=
  h.contains g.one && h.all (fun x => h.contains (g.inv x) && h.all (fun y => h.contains (g.mul x y)))

theorem subgroup_checker_correct {n : Nat} (g : GroupData n) (h : List (Fin n)) :
    checkSubgroup g h = true ↔ SubgroupLaws g h := by
  simp [checkSubgroup,SubgroupLaws,List.all_eq_true]

def conjugate {n : Nat} (g : GroupData n) (a x : Fin n) := g.mul (g.mul a x) (g.inv a)
def checkNormal {n : Nat} (g : GroupData n) (h : List (Fin n)) : Bool :=
  h.all (fun x => (List.finRange n).all (fun a => h.contains (conjugate g a x)))

theorem normal_checker_correct {n : Nat} (g : GroupData n) (h : List (Fin n)) :
    checkNormal g h=true ↔ ∀ x ∈ h, ∀ a, conjugate g a x ∈ h := by
  simp [checkNormal,List.all_eq_true]

def leftCoset {n : Nat} (g : GroupData n) (h : List (Fin n)) (a : Fin n) :=
  h.map (g.mul a)
def rightCoset {n : Nat} (g : GroupData n) (h : List (Fin n)) (a : Fin n) :=
  h.map (fun x => g.mul x a)
def conjugacyClass {n : Nat} (g : GroupData n) (x : Fin n) :=
  (List.finRange n).map (fun a => conjugate g a x)
def pointOrbit {n m : Nat} (act : Fin n → Fin m → Fin m) (x : Fin m) :=
  (List.finRange n).map (fun a => act a x)

theorem left_coset_exact {n : Nat} (g : GroupData n) (h : List (Fin n)) (a y : Fin n) :
    y ∈ leftCoset g h a ↔ ∃ x ∈ h, g.mul a x = y := by simp [leftCoset]
theorem right_coset_exact {n : Nat} (g : GroupData n) (h : List (Fin n)) (a y : Fin n) :
    y ∈ rightCoset g h a ↔ ∃ x ∈ h, g.mul x a = y := by simp [rightCoset]
theorem conjugacy_exact {n : Nat} (g : GroupData n) (x y : Fin n) :
    y ∈ conjugacyClass g x ↔ ∃ a, conjugate g a x=y := by simp [conjugacyClass]
theorem orbit_exact {n m : Nat} (act : Fin n → Fin m → Fin m) (x y : Fin m) :
    y ∈ pointOrbit act x ↔ ∃ a, act a x=y := by simp [pointOrbit]

/- A bounded closure certifier for a generated finite subset. The ports
   use a FIFO queue for discovery order. This reference grows whole
   rounds; both append only a product of an existing element and a
   generator. Closure of returned set is checked independently. -/
inductive Generated {n : Nat} (g : GroupData n) (gs : List (Fin n)) : Fin n → Prop where
  | unit : Generated g gs g.one
  | step {x y : Fin n} : Generated g gs x → y ∈ gs → Generated g gs (g.mul x y)

def products {n : Nat} (g : GroupData n) (gs xs : List (Fin n)) :=
  xs.flatMap (fun x => gs.map (g.mul x))
def grow {n : Nat} (g : GroupData n) (gs xs : List (Fin n)) :=
  (List.finRange n).filter (fun x => (xs ++ products g gs xs).contains x)
def rounds {n : Nat} (g : GroupData n) (gs : List (Fin n)) : Nat → List (Fin n)
  | 0 => [g.one]
  | k+1 => grow g gs (rounds g gs k)

def checkClosed {n : Nat} (g : GroupData n) (gs xs : List (Fin n)) : Bool :=
  xs.contains g.one && xs.all (fun x => gs.all (fun y => xs.contains (g.mul x y)))

theorem closed_checker_correct {n : Nat} (g : GroupData n) (gs xs : List (Fin n)) :
    checkClosed g gs xs=true ↔ g.one∈xs ∧ ∀ x∈xs, ∀ y∈gs, g.mul x y∈xs := by
  simp [checkClosed,List.all_eq_true]

theorem closed_contains_generated {n : Nat} (g : GroupData n) (gs xs : List (Fin n))
    (hc : checkClosed g gs xs=true) (x : Fin n) (hx : Generated g gs x) : x∈xs := by
  have h := (closed_checker_correct _ _ _).mp hc
  induction hx with
  | unit => exact h.1
  | step hg hy ih => exact h.2 _ ih _ hy

theorem grow_mem {n : Nat} (g : GroupData n) (gs xs : List (Fin n)) (z : Fin n) :
    z∈grow g gs xs ↔ z∈xs ∨ ∃ x∈xs, ∃ y∈gs, g.mul x y=z := by
  simp [grow,products]

theorem grow_nodup {n : Nat} (g : GroupData n) (gs xs : List (Fin n)) :
    (grow g gs xs).Nodup := by
  unfold grow
  exact (List.nodup_finRange n).filter _

theorem grow_contains {n : Nat} (g : GroupData n) (gs xs : List (Fin n)) (z : Fin n) (h : z∈xs) :
    z∈grow g gs xs := (grow_mem g gs xs z).mpr (Or.inl h)

theorem rounds_nodup {n : Nat} (g : GroupData n) (gs : List (Fin n)) (k : Nat) :
    (rounds g gs k).Nodup := by
  cases k <;> simp [rounds,grow_nodup]

theorem rounds_contains_identity {n : Nat} (g : GroupData n) (gs : List (Fin n)) (k : Nat) :
    g.one∈rounds g gs k := by
  induction k with
  | zero => simp [rounds]
  | succ k ih => exact grow_contains g gs _ _ ih

theorem rounds_length_bound {n : Nat} (g : GroupData n) (gs : List (Fin n)) (k : Nat) :
    (rounds g gs k).length ≤ n := by
  have h := (rounds_nodup g gs k).length_le_of_subset (l₂:=List.finRange n) (by intro x _; simp)
  simpa using h

theorem grow_stable {n : Nat} (g : GroupData n) (gs xs : List (Fin n))
    (hc : checkClosed g gs xs = true) (z : Fin n) :
    z∈grow g gs xs ↔ z∈xs := by
  have h := (closed_checker_correct g gs xs).mp hc
  rw [grow_mem]
  constructor
  · intro hz
    rcases hz with hm|⟨x,hx,y,hy,rfl⟩
    · exact hm
    · exact h.2 x hx y hy
  · exact Or.inl

theorem closed_grow {n : Nat} (g : GroupData n) (gs xs : List (Fin n))
    (hc : checkClosed g gs xs=true) : checkClosed g gs (grow g gs xs)=true := by
  have h := (closed_checker_correct g gs xs).mp hc
  apply (closed_checker_correct _ _ _).mpr
  refine ⟨grow_contains g gs xs _ h.1,?_⟩
  intro x hx y hy
  exact grow_contains g gs xs _ (h.2 x ((grow_stable g gs xs hc x).mp hx) y hy)

theorem grow_strict {n : Nat} (g : GroupData n) (gs xs : List (Fin n)) (hnd : xs.Nodup)
    (h1 : g.one∈xs) (hc : checkClosed g gs xs=false) : xs.length < (grow g gs xs).length := by
  classical
  have h : ¬ ∀ x∈xs, ∀ y∈gs, g.mul x y∈xs := by
    intro h
    have hh := (closed_checker_correct g gs xs).mpr ⟨h1,h⟩
    rw [hc] at hh
    contradiction
  simp only [Classical.not_forall] at h
  obtain ⟨x,hx,y,hy,hbad⟩ := h
  have hm : g.mul x y∈grow g gs xs := (grow_mem g gs xs _).mpr (Or.inr ⟨x,hx,y,hy,rfl⟩)
  have hn : (g.mul x y :: xs).Nodup := by simp [hbad,hnd]
  have hh := hn.length_le_of_subset (l₂:=grow g gs xs) (by
    intro z hz
    simp at hz
    rcases hz with rfl|hz
    · exact hm
    · exact grow_contains g gs xs z hz)
  simp at hh
  omega

theorem open_round_length {n : Nat} (g : GroupData n) (gs : List (Fin n)) (k : Nat)
    (hc : checkClosed g gs (rounds g gs k)=false) : k+1 ≤ (rounds g gs k).length := by
  induction k with
  | zero => simp [rounds]
  | succ k ih =>
    have hprev : checkClosed g gs (rounds g gs k)=false := by
      cases h : checkClosed g gs (rounds g gs k)
      · rfl
      · have hh := closed_grow g gs (rounds g gs k) h
        change checkClosed g gs (grow g gs (rounds g gs k)) = false at hc
        rw [hc] at hh
        contradiction
    have hlen := ih hprev
    have hg := grow_strict g gs (rounds g gs k) (rounds_nodup g gs k) (rounds_contains_identity g gs k) hprev
    change k+1+1 ≤ (grow g gs (rounds g gs k)).length
    omega

theorem rounds_closed_by_cardinality {n : Nat} (g : GroupData n) (gs : List (Fin n)) :
    checkClosed g gs (rounds g gs n)=true := by
  cases h : checkClosed g gs (rounds g gs n)
  · have h1 := open_round_length g gs n h
    have h2 := rounds_length_bound g gs n
    omega
  · rfl


theorem grow_sound {n : Nat} (g : GroupData n) (gs xs : List (Fin n))
    (h : ∀ x∈xs, Generated g gs x) (z : Fin n) (hz : z∈grow g gs xs) : Generated g gs z := by
  rw [grow_mem] at hz
  rcases hz with hz | ⟨x,hx,y,hy,rfl⟩
  · exact h z hz
  · exact Generated.step (h x hx) hy

theorem rounds_sound {n : Nat} (g : GroupData n) (gs : List (Fin n))
    (k : Nat) (x : Fin n) (hx : x∈rounds g gs k) : Generated g gs x := by
  induction k generalizing x with
  | zero =>
    simp [rounds] at hx
    subst x
    exact Generated.unit
  | succ k ih =>
    exact grow_sound g gs (rounds g gs k) (fun y hy => ih y hy) x hx

theorem closed_rounds_exact {n : Nat} (g : GroupData n) (gs : List (Fin n)) (k : Nat)
    (hc : checkClosed g gs (rounds g gs k)=true) (x : Fin n) :
    x∈rounds g gs k ↔ Generated g gs x := by
  exact ⟨rounds_sound g gs k x,closed_contains_generated g gs (rounds g gs k) hc x⟩

/- Exact group-table consequences, used for representative independence
   and membership of the model's cosets. -/
theorem left_inverse_cancel {n : Nat} (g : GroupData n) (hg : GroupLaws g) (a b : Fin n) :
    g.mul (g.inv a) (g.mul a b)=b := by
  rw [← hg.2,(hg.1 a).2.2.1,(hg.1 b).1]

theorem left_inverse_cancel_other {n : Nat} (g : GroupData n) (hg : GroupLaws g) (a b : Fin n) :
    g.mul a (g.mul (g.inv a) b)=b := by
  rw [← hg.2,(hg.1 a).2.2.2,(hg.1 b).1]

theorem right_inverse_unique {n : Nat} (g : GroupData n) (hg : GroupLaws g) (a b : Fin n)
    (h : g.mul a b=g.one) : b=g.inv a := by
  have hc := left_inverse_cancel g hg a b
  rw [h,(hg.1 (g.inv a)).2.1] at hc
  exact hc.symm

theorem inv_involution {n : Nat} (g : GroupData n) (hg : GroupLaws g) (a : Fin n) :
    g.inv (g.inv a)=a := (right_inverse_unique g hg (g.inv a) a (hg.1 a).2.2.1).symm

theorem left_coset_membership {n : Nat} (g : GroupData n) (hg : GroupLaws g) (h : List (Fin n)) (a y : Fin n) :
    y∈leftCoset g h a ↔ g.mul (g.inv a) y∈h := by
  rw [left_coset_exact]
  constructor
  · intro ⟨x,hx,he⟩
    rw [← he,left_inverse_cancel g hg]
    exact hx
  · intro hx
    exact ⟨g.mul (g.inv a) y,hx,left_inverse_cancel_other g hg a y⟩

theorem left_coset_disjoint_or_equal {n : Nat} (g : GroupData n) (hg : GroupLaws g)
    (h : List (Fin n)) (hh : SubgroupLaws g h) (a b z : Fin n)
    (ha : z∈leftCoset g h a) (hb : z∈leftCoset g h b) :
    ∀ y, y∈leftCoset g h a ↔ y∈leftCoset g h b := by
  obtain ⟨u,hu,huz⟩ := (left_coset_exact g h a z).mp ha
  obtain ⟨v,hv,hvz⟩ := (left_coset_exact g h b z).mp hb
  have hab : a=g.mul b (g.mul v (g.inv u)) := by
    rw [← hg.2,hvz,← huz,hg.2,(hg.1 u).2.2.2,(hg.1 a).2.1]
  have hba : b=g.mul a (g.mul u (g.inv v)) := by
    rw [← hg.2,huz,← hvz,hg.2,(hg.1 v).2.2.2,(hg.1 b).2.1]
  have huv := (hh.2 v hv).2 (g.inv u) (hh.2 u hu).1
  have hvu := (hh.2 u hu).2 (g.inv v) (hh.2 v hv).1
  intro y
  rw [left_coset_exact,left_coset_exact]
  constructor
  · intro ⟨w,hw,hy⟩
    refine ⟨g.mul (g.mul v (g.inv u)) w,(hh.2 _ huv).2 w hw,?_⟩
    rw [← hg.2,← hab,hy]
  · intro ⟨w,hw,hy⟩
    refine ⟨g.mul (g.mul u (g.inv v)) w,(hh.2 _ hvu).2 w hw,?_⟩
    rw [← hg.2,← hba,hy]

theorem quotient_representatives {n : Nat} (g : GroupData n) (hg : GroupLaws g)
    (h : List (Fin n)) (hh : SubgroupLaws g h) (hn : checkNormal g h=true)
    (a b u v : Fin n) (hu : u∈h) (hv : v∈h) :
    g.mul (g.mul a u) (g.mul b v) ∈ leftCoset g h (g.mul a b) := by
  have hc := (normal_checker_correct g h).mp hn u hu (g.inv b)
  let w := conjugate g (g.inv b) u
  have hw : w∈h := hc
  have hbw : g.mul b w=g.mul u b := by
    unfold w conjugate
    rw [inv_involution g hg,← hg.2,left_inverse_cancel_other g hg]
  apply (left_coset_exact g h (g.mul a b) _).mpr
  refine ⟨g.mul w v,(hh.2 w hw).2 v hv,?_⟩
  rw [hg.2,← hg.2 b, hbw]
  rw [← hg.2 a,← hg.2 a u b,hg.2 (g.mul a u) b v]

/- Modular arithmetic at the canonical nonnegative residues. -/
def modAdd (m a b : Nat) := (a+b)%m
def modMul (m a b : Nat) := (a*b)%m
def modNeg (m a : Nat) := (m-a)%m

theorem mod_add_closed (m a b : Nat) (hm : 0<m) : modAdd m a b<m := Nat.mod_lt _ hm
theorem mod_mul_closed (m a b : Nat) (hm : 0<m) : modMul m a b<m := Nat.mod_lt _ hm
theorem mod_add_comm (m a b : Nat) : modAdd m a b=modAdd m b a := by unfold modAdd; rw [Nat.add_comm]
theorem mod_mul_comm (m a b : Nat) : modMul m a b=modMul m b a := by unfold modMul; rw [Nat.mul_comm]
theorem mod_mul_left_normalise (m a b : Nat) : ((a%m)*b)%m=(a*b)%m := by
  rw [Nat.mul_comm,Nat.mul_mod_mod,Nat.mul_comm]

theorem mod_add_assoc (m a b c : Nat) : modAdd m (modAdd m a b) c=modAdd m a (modAdd m b c) := by
  unfold modAdd
  rw [Nat.mod_add_mod,Nat.add_mod_mod,Nat.add_assoc]

theorem mod_mul_assoc (m a b c : Nat) : modMul m (modMul m a b) c=modMul m a (modMul m b c) := by
  unfold modMul
  rw [mod_mul_left_normalise,Nat.mul_mod_mod,Nat.mul_assoc]

theorem mod_distrib (m a b c : Nat) : modMul m a (modAdd m b c)=modAdd m (modMul m a b) (modMul m a c) := by
  unfold modMul modAdd
  rw [Nat.mul_mod_mod,Nat.mul_add,← Nat.add_mod]

theorem mod_add_zero (m a : Nat) (ha : a<m) : modAdd m a 0=a := by simp [modAdd,Nat.mod_eq_of_lt ha]
theorem mod_mul_one (m a : Nat) (ha : a<m) : modMul m a 1=a := by simp [modMul,Nat.mod_eq_of_lt ha]
theorem mod_add_inverse (m a : Nat) (ha : a<m) : modAdd m a (modNeg m a)=0 := by
  unfold modAdd modNeg
  rw [Nat.add_mod_mod,Nat.add_sub_of_le (Nat.le_of_lt ha),Nat.mod_self]

def inverseMod (m a : Nat) : Option Nat :=
  (List.range m).find? (fun b => decide (modMul m a b=1))

theorem inverse_mod_sound (m a b : Nat) (h : inverseMod m a=some b) : b<m ∧ modMul m a b=1 := by
  unfold inverseMod at h
  exact ⟨List.mem_range.mp (List.mem_of_find?_eq_some h),of_decide_eq_true (List.find?_some (p:=fun x => decide (modMul m a x=1)) h)⟩

theorem inverse_mod_complete (m a : Nat) :
    (inverseMod m a).isSome = true ↔ ∃ b, b<m ∧ modMul m a b=1 := by
  simp [inverseMod,List.find?_isSome]

theorem modular_inverse_unique (m a b c : Nat) (hb : b<m) (hc : c<m)
    (h1 : modMul m a b=1) (h2 : modMul m a c=1) : b=c := by
  calc
    b = modMul m b 1 := (mod_mul_one m b hb).symm
    _ = modMul m b (modMul m a c) := by rw [h2]
    _ = modMul m (modMul m b a) c := (mod_mul_assoc m b a c).symm
    _ = modMul m 1 c := by rw [mod_mul_comm m b a,h1]
    _ = c := by rw [mod_mul_comm,mod_mul_one m c hc]

def fieldCheck (m : Nat) : Bool :=
  (List.range m).all (fun a => a==0 || (inverseMod m a).isSome)
theorem field_checker_exact (m : Nat) :
    fieldCheck m=true ↔ ∀ a, a<m → a≠0 → ∃ b, b<m ∧ modMul m a b=1 := by
  simp only [fieldCheck,List.all_eq_true,List.mem_range,Bool.or_eq_true,beq_iff_eq,inverse_mod_complete]
  constructor
  · intro h a ha hn
    exact (h a ha).resolve_left hn
  · intro h a ha
    by_cases hz : a=0
    · exact Or.inl hz
    · exact Or.inr (h a ha hz)

/- Actual Euclidean algorithm, with remainder decrease and gcd identity. -/
def euclid (a b : Nat) : Nat :=
  if _h : b=0 then a else euclid b (a%b)
termination_by b
decreasing_by
  exact Nat.mod_lt a (Nat.pos_of_ne_zero _h)

theorem euclid_correct (a b : Nat) : euclid a b = Nat.gcd a b := by
  induction b using Nat.strongRecOn generalizing a with
  | ind b ih =>
    rw [euclid]
    split
    · rename_i he
      subst b
      rw [Nat.gcd_zero_right]
    · rename_i he
      rw [ih (a%b) (Nat.mod_lt a (Nat.pos_of_ne_zero he)) b]
      rw [Nat.gcd_comm b (a%b),← Nat.gcd_rec b a,Nat.gcd_comm b a]

theorem euclid_divides (a b : Nat) : euclid a b ∣ a ∧ euclid a b ∣ b := by
  rw [euclid_correct]
  exact ⟨Nat.gcd_dvd_left a b,Nat.gcd_dvd_right a b⟩
theorem euclid_greatest (a b k : Nat) (ha : k∣a) (hb : k∣b) : k∣euclid a b := by
  rw [euclid_correct]
  exact Nat.dvd_gcd ha hb

theorem generated_mul {n : Nat} (g : GroupData n) (hg : GroupLaws g)
    (gs : List (Fin n)) (a b : Fin n) (ha : Generated g gs a) (hb : Generated g gs b) :
    Generated g gs (g.mul a b) := by
  induction hb with
  | unit => rw [(hg.1 a).2.1]; exact ha
  | step h hy ih =>
    rw [← hg.2]
    exact Generated.step ih hy

theorem mod_zero_mul (m a : Nat) : modMul m 0 a=0 := by simp [modMul]
theorem mod_nontrivial (m : Nat) (hm : 1<m) : modMul m 1 1=1 ∧ (0:Nat)≠1 := by
  exact ⟨mod_mul_one m 1 hm,by decide⟩

theorem orbit_reflexive {n m : Nat} (g : GroupData n) (act : Fin n → Fin m → Fin m)
    (h1 : ∀ x, act g.one x=x) (x : Fin m) : x∈pointOrbit act x :=
  (orbit_exact act x x).mpr ⟨g.one,h1 x⟩

theorem orbit_symmetric {n m : Nat} (g : GroupData n) (hg : GroupLaws g)
    (act : Fin n → Fin m → Fin m) (h1 : ∀ x, act g.one x=x)
    (ha : ∀ a b x, act (g.mul a b) x=act a (act b x))
    (x y : Fin m) (h : y∈pointOrbit act x) : x∈pointOrbit act y := by
  obtain ⟨a,he⟩ := (orbit_exact act x y).mp h
  apply (orbit_exact act y x).mpr
  refine ⟨g.inv a,?_⟩
  rw [← he,← ha,(hg.1 a).2.2.1,h1]

theorem orbit_transitive {n m : Nat} (g : GroupData n)
    (act : Fin n → Fin m → Fin m) (ha : ∀ a b x, act (g.mul a b) x=act a (act b x))
    (x y z : Fin m) (hxy : y∈pointOrbit act x) (hyz : z∈pointOrbit act y) : z∈pointOrbit act x := by
  obtain ⟨a,he⟩ := (orbit_exact act x y).mp hxy
  obtain ⟨b,hf⟩ := (orbit_exact act y z).mp hyz
  exact (orbit_exact act x z).mpr ⟨g.mul b a,by rw [ha,he,hf]⟩

def checkAction {n m : Nat} (g : GroupData n) (act : Fin n → Fin m → Fin m) : Bool :=
  let gr := List.finRange n
  let pts := List.finRange m
  pts.all (fun x => decide (act g.one x=x)) &&
    gr.all (fun a => gr.all (fun b => pts.all (fun x => decide (act (g.mul a b) x=act a (act b x)))))

theorem action_checker_correct {n m : Nat} (g : GroupData n) (act : Fin n → Fin m → Fin m) :
    checkAction g act=true ↔ (∀ x, act g.one x=x) ∧ ∀ a b x, act (g.mul a b) x=act a (act b x) := by
  simp [checkAction,List.all_eq_true]

def s3Rows : List (List (Fin 6)) :=
  [[0,1,2,3,4,5],[1,3,4,0,5,2],[2,5,0,4,3,1],[3,0,5,1,2,4],[4,2,1,5,0,3],[5,4,3,2,1,0]]
def s3 : GroupData 6 where
  one := 0
  mul a b := ((s3Rows[a.val]?).getD [])[b.val]?.getD 0
  inv a := ([0,3,2,1,4,5] : List (Fin 6))[a.val]?.getD 0
def s3Perms : List (List (Fin 3)) :=
  [[0,1,2],[1,2,0],[1,0,2],[2,0,1],[2,1,0],[0,2,1]]
def s3Action (a : Fin 6) (x : Fin 3) : Fin 3 :=
  ((s3Perms[a.val]?).getD [])[x.val]?.getD 0

example : checkGroup s3=true := by decide
example : checkAction s3 s3Action=true := by decide
example : s3.mul 1 2 ≠ s3.mul 2 1 := by decide
example : (rounds s3 [1,2] 6).length=6 := by decide
example : checkSubgroup s3 [0,1,3]=true := by decide
example : checkNormal s3 [0,1,3]=true := by decide
example : checkSubgroup s3 [0,2]=true := by decide
example : checkNormal s3 [0,2]=false := by decide
example : checkSubgroup s3 [0,1]=false := by decide
example : fieldCheck 5=true := by decide
example : fieldCheck 6=false := by decide
example : inverseMod 8 2=none := by decide
example : inverseMod 7 3=some 5 := by decide

def groupPower {n : Nat} (g : GroupData n) (a : Fin n) : Nat → Fin n
  | 0 => g.one
  | k+1 => g.mul (groupPower g a k) a

theorem power_add {n : Nat} (g : GroupData n) (hg : GroupLaws g) (a : Fin n) (i j : Nat) :
    groupPower g a (i+j)=g.mul (groupPower g a i) (groupPower g a j) := by
  induction j with
  | zero => rw [Nat.add_zero,groupPower,(hg.1 _).2.1]
  | succ j ih => rw [Nat.add_succ,groupPower,ih,groupPower,hg.2]

theorem left_cancel {n : Nat} (g : GroupData n) (hg : GroupLaws g)
    (a b c : Fin n) (h : g.mul a b=g.mul a c) : b=c := by
  have he := congrArg (g.mul (g.inv a)) h
  rw [left_inverse_cancel g hg,left_inverse_cancel g hg] at he
  exact he

theorem left_inverse_unique {n : Nat} (g : GroupData n) (hg : GroupLaws g)
    (a b : Fin n) (h : g.mul b a=g.one) : b=g.inv a := by
  calc
    b = g.mul b g.one := ((hg.1 b).2.1).symm
    _ = g.mul b (g.mul a (g.inv a)) := by rw [(hg.1 a).2.2.2]
    _ = g.mul (g.mul b a) (g.inv a) := (hg.2 b a _).symm
    _ = g.inv a := by rw [h,(hg.1 _).1]

theorem power_collision {n : Nat} (g : GroupData n) (a : Fin n) :
    ∃ i j : Nat, i<j ∧ j≤n ∧ groupPower g a i=groupPower g a j := by
  classical
  by_cases h : ∃ i j : Nat, i<j ∧ j≤n ∧ groupPower g a i=groupPower g a j
  · exact h
  · have hnd : ((List.range (n+1)).map (groupPower g a)).Nodup := by
      change List.Pairwise (fun x y => x≠y) ((List.range (n+1)).map (groupPower g a))
      rw [List.pairwise_map,List.pairwise_iff_getElem]
      intro i j hi hj hij he
      rw [List.getElem_range hi,List.getElem_range hj] at he
      simp at hj
      exact h ⟨i,j,hij,by omega,he⟩
    have hl := hnd.length_le_of_subset (l₂:=List.finRange n) (by intro x hx; simp)
    simp at hl
    omega

theorem some_positive_power_identity {n : Nat} (g : GroupData n) (hg : GroupLaws g) (a : Fin n) :
    ∃ k : Nat, 0<k ∧ k≤n ∧ groupPower g a k=g.one := by
  obtain ⟨i,j,hij,hjn,he⟩ := power_collision g a
  let k := j-i
  have hsum : i+k=j := by unfold k; omega
  refine ⟨k,by unfold k; omega,by unfold k; omega,?_⟩
  apply left_cancel g hg (groupPower g a i)
  calc
    g.mul (groupPower g a i) (groupPower g a k) = groupPower g a (i+k) := (power_add g hg a i k).symm
    _ = groupPower g a j := by rw [hsum]
    _ = groupPower g a i := he.symm
    _ = g.mul (groupPower g a i) g.one := ((hg.1 _).2.1).symm

theorem generated_power {n : Nat} (g : GroupData n) (hg : GroupLaws g) (gs : List (Fin n))
    (a : Fin n) (ha : Generated g gs a) (k : Nat) : Generated g gs (groupPower g a k) := by
  induction k with
  | zero => exact Generated.unit
  | succ k ih => exact generated_mul g hg gs _ _ ih ha

theorem generated_inverse {n : Nat} (g : GroupData n) (hg : GroupLaws g) (gs : List (Fin n))
    (a : Fin n) (ha : Generated g gs a) : Generated g gs (g.inv a) := by
  obtain ⟨k,hk,_,he⟩ := some_positive_power_identity g hg a
  have hs : k=(k-1)+1 := by omega
  rw [hs,groupPower] at he
  have hinv := left_inverse_unique g hg a (groupPower g a (k-1)) he
  rw [← hinv]
  exact generated_power g hg gs a ha _

theorem closure_rounds_subgroup {n : Nat} (g : GroupData n) (hg : GroupLaws g) (gs : List (Fin n)) :
    checkSubgroup g (rounds g gs n)=true := by
  have hc := rounds_closed_by_cardinality g gs
  apply (subgroup_checker_correct g _).mpr
  refine ⟨rounds_contains_identity g gs n,?_⟩
  intro x hx
  have h := (closed_rounds_exact g gs n hc x).mp hx
  refine ⟨(closed_rounds_exact g gs n hc _).mpr (generated_inverse g hg gs x h),?_⟩
  intro y hy
  exact (closed_rounds_exact g gs n hc _).mpr (generated_mul g hg gs x y h ((closed_rounds_exact g gs n hc y).mp hy))

theorem inverse_mul {n : Nat} (g : GroupData n) (hg : GroupLaws g) (a b : Fin n) :
    g.inv (g.mul a b)=g.mul (g.inv b) (g.inv a) := by
  symm
  apply left_inverse_unique g hg (g.mul a b) _
  rw [hg.2,← hg.2 (g.inv a), (hg.1 a).2.2.1,(hg.1 b).1,(hg.1 b).2.2.1]

theorem conjugate_identity {n : Nat} (g : GroupData n) (hg : GroupLaws g) (x : Fin n) :
    conjugate g g.one x=x := by
  have h : g.inv g.one=g.one := by
    have h' := (hg.1 g.one).2.2.2
    rw [(hg.1 (g.inv g.one)).1] at h'
    exact h'
  unfold conjugate
  rw [(hg.1 x).1,h,(hg.1 x).2.1]

theorem conjugate_action {n : Nat} (g : GroupData n) (hg : GroupLaws g) (a b x : Fin n) :
    conjugate g (g.mul a b) x=conjugate g a (conjugate g b x) := by
  unfold conjugate
  rw [inverse_mul g hg]
  simp only [hg.2]

theorem conjugacy_symmetric {n : Nat} (g : GroupData n) (hg : GroupLaws g) (x y : Fin n)
    (h : y∈conjugacyClass g x) : x∈conjugacyClass g y :=
  orbit_symmetric g hg (conjugate g) (conjugate_identity g hg) (conjugate_action g hg) x y h

theorem conjugacy_transitive {n : Nat} (g : GroupData n) (hg : GroupLaws g) (x y z : Fin n)
    (hxy : y∈conjugacyClass g x) (hyz : z∈conjugacyClass g y) : z∈conjugacyClass g x :=
  orbit_transitive g (conjugate g) (conjugate_action g hg) x y z hxy hyz

theorem normal_cosets_equal {n : Nat} (g : GroupData n) (hg : GroupLaws g) (h : List (Fin n))
    (hn : checkNormal g h=true) (a y : Fin n) : y∈leftCoset g h a ↔ y∈rightCoset g h a := by
  have hN := (normal_checker_correct g h).mp hn
  rw [left_coset_exact,right_coset_exact]
  constructor
  · intro ⟨x,hx,he⟩
    refine ⟨conjugate g a x,hN x hx a,?_⟩
    unfold conjugate
    rw [hg.2,(hg.1 a).2.2.1,(hg.1 _).2.1,he]
  · intro ⟨x,hx,he⟩
    refine ⟨conjugate g (g.inv a) x,hN x hx (g.inv a),?_⟩
    unfold conjugate
    rw [inv_involution g hg,← hg.2,left_inverse_cancel_other g hg,he]

end MathKit.FiniteAlgebra
