import Std
namespace MathKit.NetworkFlow
open Lean.Grind

structure Edge where
  u : Nat
  v : Nat
  cap : Int
  flow : Int
  deriving DecidableEq,Repr

def indicator (v x : Nat) (w : Int) := if v=x then w else 0
def contribution (e : Edge) (v : Nat) := indicator v e.u e.flow-indicator v e.v e.flow
def balance (e : List Edge) (v : Nat) := (e.map (fun x=>contribution x v)).sum
def cutContribution (e : Edge) (S : List Nat) :=
  (if e.u∈S then e.flow else 0)-(if e.v∈S then e.flow else 0)
def cutCap (e : Edge) (S : List Nat) := if e.u∈S ∧ e.v∉S then e.cap else 0
def cutBalance (e : List Edge) (S : List Nat) := (e.map (fun x=>cutContribution x S)).sum
def cutCapacity (e : List Edge) (S : List Nat) := (e.map (fun x=>cutCap x S)).sum

theorem sum_map_add (l : List Nat) (f g : Nat→Int) :
    (l.map (fun x=>f x+g x)).sum=(l.map f).sum+(l.map g).sum := by
  induction l with
  | nil => rfl
  | cons x xs ih => simp [List.sum_cons,ih];omega
theorem sum_map_sub (l : List Nat) (f g : Nat→Int) :
    (l.map (fun x=>f x-g x)).sum=(l.map f).sum-(l.map g).sum := by
  induction l with
  | nil => rfl
  | cons x xs ih => simp [List.sum_cons,ih];omega
theorem indicator_sum (S : List Nat) (h : S.Nodup) (x : Nat) (w : Int) :
    (S.map (fun v=>indicator v x w)).sum=if x∈S then w else 0 := by
  induction S with
  | nil => simp [indicator]
  | cons a S ih =>
    obtain ⟨hn,hs⟩:=List.nodup_cons.mp h
    simp only [List.map_cons,List.sum_cons,List.mem_cons]
    rw [ih hs]
    unfold indicator
    by_cases ha : a=x
    · subst a;simp [hn]
    · have hxa : x≠a := Ne.symm ha
      simp [ha,hxa]
theorem edge_cut_identity (e : Edge) (S : List Nat) (h : S.Nodup) :
    (S.map (fun v=>contribution e v)).sum=cutContribution e S := by
  unfold contribution cutContribution
  rw [sum_map_sub,indicator_sum S h,indicator_sum S h]
theorem aggregate_cut_balance (e : List Edge) (S : List Nat) (h : S.Nodup) :
    (S.map (fun v=>balance e v)).sum=cutBalance e S := by
  induction e with
  | nil =>
    have he : (S.map (fun v=>balance [] v))=(S.map (fun _=>0)) := by
      apply List.map_congr_left;intro v _;rfl
    rw [he]
    have hz : ∀ l : List Nat,(l.map (fun _ => (0:Int))).sum=0 := by
      intro l;induction l with
      | nil => rfl
      | cons x xs ih => simp [ih]
    rw [hz];rfl
  | cons x xs ih =>
    have he : (S.map (fun v=>balance (x::xs) v))=
        S.map (fun v=>contribution x v+balance xs v) := by
      apply List.map_congr_left;intro v _;rfl
    rw [he,sum_map_add,edge_cut_identity x S h,ih];rfl
theorem edge_cut_weak (e : Edge) (S : List Nat) (h1 : 0≤e.flow) (h2 : e.flow≤e.cap) :
    cutContribution e S≤cutCap e S := by
  unfold cutContribution cutCap
  by_cases hu : e.u∈S <;> by_cases hv : e.v∈S <;> simp [hu,hv] <;> omega
theorem cut_weak (e : List Edge) (S : List Nat) (h : ∀ x∈e,0≤x.flow ∧ x.flow≤x.cap) :
    cutBalance e S≤cutCapacity e S := by
  induction e with
  | nil => simp [cutBalance,cutCapacity]
  | cons x xs ih =>
    have h1:=h x (by simp);have h2:=ih (fun y hy=>h y (List.mem_cons.mpr (Or.inr hy)))
    have h3:=edge_cut_weak x S h1.1 h1.2
    unfold cutBalance cutCapacity at *
    simp only [List.map_cons,List.sum_cons];omega

def expected (s t v : Nat) (value : Int) := if v=s then value else if v=t then -value else 0
theorem source_side_balance (e : List Edge) (S : List Nat) (s t : Nat) (value : Int)
    (hn : S.Nodup) (hs : s∈S) (ht : t∉S) (hb : ∀ v∈S,balance e v=expected s t v value) :
    cutBalance e S=value := by
  rw [←aggregate_cut_balance e S hn]
  have he : (S.map (fun v=>balance e v))=(S.map (fun v=>indicator v s value)) := by
    apply List.map_congr_left
    intro v hv
    rw [hb v hv]
    have hvt : v≠t := fun h=>ht (h ▸ hv)
    unfold expected indicator;simp [hvt]
  rw [he,indicator_sum S hn];simp [hs]
theorem weak_duality (e : List Edge) (S : List Nat) (s t : Nat) (value : Int)
    (hn : S.Nodup) (hs : s∈S) (ht : t∉S)
    (hcap : ∀ x∈e,0≤x.flow ∧ x.flow≤x.cap)
    (hb : ∀ v∈S,balance e v=expected s t v value) : value≤cutCapacity e S := by
  rw [←source_side_balance e S s t value hn hs ht hb]
  exact cut_weak e S hcap

/- Actual finite certifier, including input/range and all balance checks.
   Flow and capacity are bundled on edges; S is a list of cut vertices.
   The adapter checks incoming array shape in executable ports. -/
def edgeOK (n : Nat) (x : Edge) : Bool :=
  decide (x.u<n ∧ x.v<n ∧ x.u≠x.v ∧ 0≤x.cap ∧ x.cap≤16 ∧ 0≤x.flow ∧ x.flow≤x.cap)
def verifier (n : Nat) (e : List Edge) (s t : Nat) (S : List Nat) (value : Int) : Bool :=
  decide (2≤n ∧ n≤10 ∧ s<n ∧ t<n ∧ s≠t ∧ e.length≤32 ∧ 0≤value ∧ value≤512 ∧ S.Nodup ∧ s∈S ∧ t∉S) &&
  S.all (fun v=>decide (v<n)) && e.all (edgeOK n) &&
  (List.range n).all (fun v=>decide (balance e v=expected s t v value)) &&
  decide (value=cutCapacity e S)
theorem verifier_sound (n : Nat) (e : List Edge) (s t : Nat) (S : List Nat) (value : Int)
    (h : verifier n e s t S value=true) :
    S.Nodup ∧ s∈S ∧ t∉S ∧
    (∀ v∈S,v<n) ∧
    (∀ x∈e, 0≤x.flow ∧ x.flow≤x.cap) ∧
    (∀ v<n,balance e v=expected s t v value) ∧ value=cutCapacity e S := by
  unfold verifier at h
  simp only [Bool.and_eq_true,decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨h0,hS⟩,he⟩,hb⟩,hv⟩:=h
  obtain ⟨_,_,_,_,_,_,_,_,hn,hs,ht⟩:=h0
  have hmem : ∀ v∈S,v<n := by
    intro v hm;exact _root_.of_decide_eq_true ((List.all_eq_true.mp hS) v hm)
  have hcap : ∀ x∈e,0≤x.flow ∧ x.flow≤x.cap := by
    intro x hx
    have he' : edgeOK n x=true := List.all_eq_true.mp he x hx
    unfold edgeOK at he'
    exact (_root_.of_decide_eq_true he').2.2.2.2.2
  have hbal : ∀ v<n,balance e v=expected s t v value := by
    intro v hv
    exact _root_.of_decide_eq_true ((List.all_eq_true.mp hb) v (List.mem_range.mpr hv))
  exact ⟨hn,hs,ht,hmem,hcap,hbal,hv⟩
/-- Exact feasible alternative on the same capacities cannot improve a
    verified equal primal/dual certificate. Here equality of cut
    capacities is a consequence of identical underlying capacities. -/
theorem optimum_certificate (e e' : List Edge) (S : List Nat) (s t : Nat) (v v' : Int)
    (hn : S.Nodup) (hs : s∈S) (ht : t∉S)
    (hcap : ∀ x∈e',0≤x.flow ∧ x.flow≤x.cap)
    (hb : ∀ u∈S,balance e' u=expected s t u v')
    (hsame : cutCapacity e' S=cutCapacity e S) (hdual : v=cutCapacity e S) : v'≤v := by
  have h:=weak_duality e' S s t v' hn hs ht hcap hb
  omega

def edgeShape (e : Edge) : Nat×Nat×Int := (e.u,e.v,e.cap)
def shapeCutCap (e : Nat×Nat×Int) (S : List Nat) : Int :=
  if e.1∈S ∧ e.2.1∉S then e.2.2 else 0
theorem cut_capacity_shape (e : List Edge) (S : List Nat) :
    cutCapacity e S=((e.map edgeShape).map (fun x=>shapeCutCap x S)).sum := by
  unfold cutCapacity
  rw [List.map_map]
  rfl
theorem same_graph_cut_capacity (e e' : List Edge) (S : List Nat) (h : e.map edgeShape=e'.map edgeShape) :
    cutCapacity e S=cutCapacity e' S := by
  rw [cut_capacity_shape,cut_capacity_shape,h]
theorem verified_optimal (n : Nat) (e e' : List Edge) (s t : Nat) (S : List Nat) (value alternative : Int)
    (h : verifier n e s t S value=true) (hshape : e'.map edgeShape=e.map edgeShape)
    (hcap : ∀ x∈e',0≤x.flow ∧ x.flow≤x.cap)
    (hb : ∀ v<n,balance e' v=expected s t v alternative) : alternative≤value := by
  obtain ⟨hn,hs,ht,hmem,_,_,hdual⟩:=verifier_sound n e s t S value h
  exact optimum_certificate e e' S s t value alternative hn hs ht hcap (fun v hv=>hb v (hmem v hv))
    (same_graph_cut_capacity e' e S hshape) hdual

/- Exact residual edge updates preserve capacity and contribute the
   signed source/target balance difference. Reverse arcs decrease flow. -/
def forward (e : Edge) (delta : Int) : Edge := {e with flow := e.flow+delta}
def backward (e : Edge) (delta : Int) : Edge := {e with flow := e.flow-delta}
theorem forward_capacity (e : Edge) (delta : Int) (h : 0≤e.flow) (hd : 0≤delta) (hr : delta≤e.cap-e.flow) :
    0≤(forward e delta).flow ∧ (forward e delta).flow≤e.cap := by
  simp [forward];omega
theorem backward_capacity (e : Edge) (delta : Int) (hc : e.flow≤e.cap) (hd : 0≤delta) (hr : delta≤e.flow) :
    0≤(backward e delta).flow ∧ (backward e delta).flow≤e.cap := by
  simp [backward];omega
theorem forward_balance (e : Edge) (delta : Int) (v : Nat) :
    contribution (forward e delta) v-contribution e v=indicator v e.u delta-indicator v e.v delta := by
  unfold contribution forward indicator
  by_cases hu : v=e.u <;> by_cases hv : v=e.v <;> simp [hu,hv] <;> omega
theorem backward_balance (e : Edge) (delta : Int) (v : Nat) :
    contribution (backward e delta) v-contribution e v=indicator v e.v delta-indicator v e.u delta := by
  unfold contribution backward indicator
  by_cases hu : v=e.u <;> by_cases hv : v=e.v <;> simp [hu,hv] <;> omega
def pathChange (delta : Int) (v : Nat) : Nat→List Nat→Int
  | _,[] => 0
  | p,q::qs => indicator v p delta-indicator v q delta+pathChange delta v q qs
def lastVertex (p : Nat) : List Nat→Nat
  | [] => p
  | q::qs => lastVertex q qs
theorem path_telescopes (delta : Int) (v p : Nat) (qs : List Nat) :
    pathChange delta v p qs=indicator v p delta-indicator v (lastVertex p qs) delta := by
  induction qs generalizing p with
  | nil => simp [pathChange,lastVertex]
  | cons q qs ih => simp [pathChange,lastVertex,ih];omega
theorem value_increase_bound (v delta bound : Int) (_h : 0≤v) (hd : 1≤delta) (hb : v+delta≤bound) :
    1≤v+delta-v ∧ v<bound := by omega
def accumulatedValue (l : List Int) : Int := l.sum
theorem augmentation_count_bound (l : List Int) (h : ∀ x∈l,1≤x) :
    Int.ofNat l.length≤accumulatedValue l := by
  induction l with
  | nil => decide
  | cons x xs ih =>
    have h1:=h x (by simp);have h2:=ih (fun y hy=>h y (List.mem_cons.mpr (Or.inr hy)))
    simp [accumulatedValue,List.sum_cons] at *;omega
theorem edge_balance_bound (e : Edge) (v : Nat) (h1 : 0≤e.flow) (h2 : e.flow≤e.cap) (hc : e.cap≤16) :
    contribution e v≤16 := by
  unfold contribution indicator
  by_cases hu : v=e.u <;> by_cases hv : v=e.v <;> simp [hu,hv] <;> omega
theorem balance_bound (e : List Edge) (v : Nat)
    (h : ∀ x∈e,0≤x.flow ∧ x.flow≤x.cap ∧ x.cap≤16) :
    balance e v≤16*Int.ofNat e.length := by
  induction e with
  | nil => simp [balance]
  | cons x xs ih =>
    have h1:=h x (by simp);have h2:=ih (fun y hy=>h y (List.mem_cons.mpr (Or.inr hy)))
    have h3:=edge_balance_bound x v h1.1 h1.2.1 h1.2.2
    unfold balance at *
    simp only [List.map_cons,List.sum_cons,List.length_cons] at *
    change contribution x v + (List.map (fun x=>contribution x v) xs).sum ≤ 16*((xs.length : Int)+1)
    change (List.map (fun x=>contribution x v) xs).sum ≤ 16*(xs.length : Int) at h2
    omega
theorem bounded_augmentation_count (e : List Edge) (s : Nat) (l : List Int)
    (hl : ∀ x∈l,1≤x) (he : e.length≤32)
    (hcap : ∀ x∈e,0≤x.flow ∧ x.flow≤x.cap ∧ x.cap≤16)
    (h : accumulatedValue l=balance e s) : l.length≤512 := by
  have h1:=augmentation_count_bound l hl;have h2:=balance_bound e s hcap
  change (l.length : Int)≤accumulatedValue l at h1
  change balance e s≤16*(e.length : Int) at h2
  omega
def outCap (e : List Edge) (s : Nat) : Int := (e.map (fun x=>if x.u=s then x.cap else 0)).sum
theorem edge_outgoing_bound (e : Edge) (v : Nat) (h1 : 0≤e.flow) (h2 : e.flow≤e.cap) :
    contribution e v≤if e.u=v then e.cap else 0 := by
  unfold contribution indicator
  by_cases hu : v=e.u <;> by_cases hv : v=e.v <;> simp [hu,hv,Ne.symm] <;> omega
theorem outgoing_capacity_bound (e : List Edge) (s : Nat)
    (h : ∀ x∈e,0≤x.flow ∧ x.flow≤x.cap) : balance e s≤outCap e s := by
  induction e with
  | nil => simp [balance,outCap]
  | cons x xs ih =>
    have h1:=h x (by simp);have h2:=ih (fun y hy=>h y (List.mem_cons.mpr (Or.inr hy)))
    have h3:=edge_outgoing_bound x s h1.1 h1.2
    unfold balance outCap at *
    simp only [List.map_cons,List.sum_cons];omega
theorem exact_outgoing_augmentation_bound (e : List Edge) (s : Nat) (l : List Int)
    (h : ∀ x∈l,1≤x) (hcap : ∀ x∈e,0≤x.flow ∧ x.flow≤x.cap)
    (hv : accumulatedValue l=balance e s) : Int.ofNat l.length≤outCap e s := by
  have h1:=augmentation_count_bound l h;have h2:=outgoing_capacity_bound e s hcap;omega
end MathKit.NetworkFlow
