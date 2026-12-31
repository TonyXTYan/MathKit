import Std
namespace MathKit.ShortestPath
structure Edge where
  u : Nat
  v : Nat
  w : Nat
  deriving DecidableEq, Repr
abbrev Potential := Nat → Option Nat
abbrev Parents := Nat → Option Nat
def edgeGood (d : Potential) (e : Edge) : Bool :=
  match d e.u, d e.v with
  | none, _ => true
  | some _, none => false
  | some x, some y => decide (y ≤ x+e.w)
def tight (d : Potential) (v : Nat) (e : Edge) : Bool :=
  decide (e.v=v) && (match d e.u, d v with
    | some x, some y => decide (y=x+e.w)
    | _, _ => false)
def parentEdge (es : List Edge) (p : Parents) (v : Nat) : Option Edge :=
  (p v).bind (fun i => es[i]?)
def backCheck (es : List Edge) (s : Nat) (d : Potential) (p : Parents) : Nat → Nat → Bool
  | 0, v => decide (v=s)
  | fuel+1, v => if v=s then true else
      match parentEdge es p v with
      | none => false
      | some e => tight d v e && backCheck es s d p fuel e.u
def vertexGood (es : List Edge) (n s : Nat) (d : Potential) (p : Parents) (v : Nat) : Bool :=
  match d v with
  | none => (p v).isNone
  | some _ => backCheck es s d p n v
def check (es : List Edge) (n s : Nat) (d : Potential) (p : Parents) : Bool :=
  decide (d s=some 0) && (p s).isNone &&
    es.all (edgeGood d) && (List.range n).all (vertexGood es n s d p)

-- Walk existence: an edge list with legal incidence and its exact accumulated weight.
inductive Walk (es : List Edge) (s : Nat) : Nat → Nat → Prop
  | nil : Walk es s s 0
  | append (e : Edge) (q : Nat) : e ∈ es → Walk es s e.u q → Walk es s e.v (q+e.w)

theorem edge_good_sound (d : Potential) (e : Edge) (x : Nat)
    (h : edgeGood d e=true) (hu : d e.u=some x) :
    ∃ y, d e.v=some y ∧ y ≤ x+e.w := by
  unfold edgeGood at h
  rw [hu] at h
  cases hv : d e.v with
  | none => simp [hv] at h
  | some y => simp [hv] at h; exact ⟨y,rfl,h⟩

theorem path_lower_bound (es : List Edge) (s v q : Nat) (d : Potential)
    (hs : d s=some 0) (he : ∀ e ∈ es, edgeGood d e=true) (route : Walk es s v q) :
    ∃ y, d v=some y ∧ y≤q := by
  induction route with
  | nil => exact ⟨0,hs,Nat.le_refl _⟩
  | append e q hm _ ih =>
    obtain ⟨x,hx,hq⟩ := ih
    obtain ⟨y,hy,hw⟩ := edge_good_sound d e x (he e hm) hx
    exact ⟨y,hy,by omega⟩

theorem index_mem (es : List Edge) (i : Nat) (e : Edge) (h : es[i]?=some e) : e ∈ es := by
  exact List.mem_of_getElem? h

theorem parent_mem (es : List Edge) (p : Parents) (v : Nat) (e : Edge)
    (h : parentEdge es p v=some e) : e ∈ es := by
  unfold parentEdge at h
  cases hp : p v with
  | none => simp [hp] at h
  | some i => simp [hp] at h; exact index_mem es i e h

theorem tight_sound (d : Potential) (v x : Nat) (e : Edge)
    (h : tight d v e=true) (hv : d v=some x) :
    e.v=v ∧ ∃ y, d e.u=some y ∧ x=y+e.w := by
  unfold tight at h
  rw [hv] at h
  cases hu : d e.u with
  | none => simp [hu] at h
  | some y => simp [hu] at h; exact ⟨h.1,y,rfl,h.2⟩

theorem back_sound (es : List Edge) (s : Nat) (d : Potential) (p : Parents)
    (hs : d s=some 0) (fuel v x : Nat) (hv : d v=some x)
    (h : backCheck es s d p fuel v=true) : Walk es s v x := by
  induction fuel generalizing v x with
  | zero =>
    have hvs : v=s := by simpa [backCheck] using h
    subst v
    have hx : x=0 := by rw [hs] at hv; injection hv with he; omega
    subst x
    exact Walk.nil
  | succ fuel ih =>
    by_cases hvs : v=s
    · subst v
      have hx : x=0 := by rw [hs] at hv; injection hv with he; omega
      subst x
      exact Walk.nil
    · simp only [backCheck, if_neg hvs] at h
      cases hep : parentEdge es p v with
      | none => simp [hep] at h
      | some e =>
        simp only [hep, Bool.and_eq_true] at h
        obtain ⟨ht,hb⟩ := h
        obtain ⟨hev,y,hy,hxy⟩ := tight_sound d v x e ht hv
        have hr := ih e.u y hy hb
        have hw := Walk.append e y (parent_mem es p v e hep) hr
        rw [hev,←hxy] at hw
        exact hw

theorem check_parts (es : List Edge) (n s : Nat) (d : Potential) (p : Parents)
    (h : check es n s d p=true) :
    d s=some 0 ∧ (∀ e ∈ es, edgeGood d e=true) ∧
      (∀ v<n, vertexGood es n s d p v=true) := by
  simp [check,List.all_eq_true] at h
  exact ⟨h.1.1.1,h.1.2, h.2⟩

theorem verified_shortest (es : List Edge) (n s v x : Nat) (d : Potential) (p : Parents)
    (h : check es n s d p=true) (hv : v<n) (hd : d v=some x) :
    Walk es s v x ∧ ∀ q, Walk es s v q → x≤q := by
  obtain ⟨hs,he,hvs⟩ := check_parts es n s d p h
  have hb := hvs v hv
  simp [vertexGood,hd] at hb
  refine ⟨back_sound es s d p hs n v x hd hb,?_⟩
  intro q hr
  obtain ⟨y,hy,hle⟩ := path_lower_bound es s v q d hs he hr
  rw [hd] at hy
  injection hy with hxy
  omega

theorem verified_unreachable (es : List Edge) (n s v : Nat) (d : Potential) (p : Parents)
    (h : check es n s d p=true) (hd : d v=none) :
    ∀ q, ¬ Walk es s v q := by
  obtain ⟨hs,he,_⟩ := check_parts es n s d p h
  intro q hr
  obtain ⟨y,hy,_⟩ := path_lower_bound es s v q d hs he hr
  rw [hd] at hy
  contradiction

-- The implemented finite selection and predecessor fuel; this is a structural
-- work-unit envelope, not a verified imperative Dijkstra implementation.
def workEnvelope (n m : Nat) := n*(n+m)+n*n+m
theorem bounded_work (n m : Nat) (hn : n≤32) (hm : m≤256) : workEnvelope n m≤10496 := by
  unfold workEnvelope
  have h1 := Nat.mul_le_mul hn (Nat.add_le_add hn hm)
  have h2 := Nat.mul_le_mul hn hn
  omega

def demoE : List Edge := [⟨0,1,0⟩,⟨1,2,0⟩,⟨2,1,0⟩,⟨0,2,5⟩]
def demoD (v : Nat) : Option Nat := if v<3 then some 0 else none
def goodP (v : Nat) : Option Nat := if v=1 then some 0 else if v=2 then some 1 else none
def badP (v : Nat) : Option Nat := if v=1 then some 2 else if v=2 then some 1 else none
example : check demoE 4 0 demoD goodP=true := by decide
example : check demoE 4 0 demoD badP=false := by decide
end MathKit.ShortestPath
