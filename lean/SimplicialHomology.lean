import Std
namespace MathKit.SimplicialHomology
open Lean.Grind

/- Sparse integer incidence: ascending [a,b,c] has oriented boundary
   [b,c] - [a,c] + [a,b], and [a,b] has [b]-[a]. -/
def delta (a b : Nat) : Int := if a=b then 1 else 0
def edgeBoundary (a b i : Nat) := delta b i-delta a i
def triangleBoundarySquared (a b c i : Nat) :=
  edgeBoundary b c i-edgeBoundary a c i+edgeBoundary a b i
theorem boundary_squared_zero (a b c i : Nat) : triangleBoundarySquared a b c i=0 := by
  unfold triangleBoundarySquared edgeBoundary;omega
theorem oriented_edge_reversal (a b i : Nat) : edgeBoundary a b i= -edgeBoundary b a i := by
  unfold edgeBoundary;omega

/- Binary chain combinations are the runtime's bit masks. The column
   combination function uses the bit at each original column index. -/
def linComb : List Nat → Nat → Nat → Nat
  | [],_,_ => 0
  | v::vs,c,j => (if c.testBit j then v else 0) ^^^ linComb vs c (j+1)

theorem xor_left_comm (a b c : Nat) : a ^^^ (b ^^^ c)=b ^^^ (a ^^^ c) := by
  rw [←Nat.xor_assoc,Nat.xor_comm a b,Nat.xor_assoc]

theorem linComb_xor (vs : List Nat) (a b j : Nat) :
    linComb vs (a ^^^ b) j=linComb vs a j ^^^ linComb vs b j := by
  induction vs generalizing j with
  | nil => simp [linComb]
  | cons v vs ih =>
    simp only [linComb,Nat.testBit_xor,ih]
    cases ha : a.testBit j <;> cases hb : b.testBit j <;>
      simp [Bool.xor,Nat.xor_assoc,xor_left_comm]
    rw [←Nat.xor_assoc v v _,Nat.xor_self,Nat.zero_xor]

theorem linComb_zero (vs : List Nat) (j : Nat) : linComb vs 0 j=0 := by
  induction vs generalizing j with
  | nil => rfl
  | cons v vs ih => simp [linComb,ih]

/- Each slot in descending pivot order carries a reduced image column
   and its original-column combination. Scan exactly mirrors runtime
   descending pivot insertion, stopping at the first free set bit. -/
abbrev Slot := Option (Nat × Nat)
def scan : List Slot → Nat → Nat → Option Nat × Nat × Nat
  | [],v,c => (none,v,c)
  | b::bs,v,c =>
    if v.testBit bs.length then
      match b with
      | none => (some bs.length,v,c)
      | some (w,k) => scan bs (v ^^^ w) (c ^^^ k)
    else scan bs v c

def leading (p v : Nat) : Prop := v.testBit p=true ∧ ∀ i>p,v.testBit i=false
def bounded (n v : Nat) : Prop := ∀ i≥n,v.testBit i=false
def slotsValid (cols : List Nat) : List Slot → Prop
  | [] => True
  | none::bs => slotsValid cols bs
  | some (w,k)::bs => (leading bs.length w ∧ linComb cols k 0=w) ∧ slotsValid cols bs

theorem clear_pivot (n v w : Nat) (hv : bounded (n+1) v) (hbit : v.testBit n=true)
    (hw : leading n w) : bounded n (v ^^^ w) := by
  intro i hi
  rw [Nat.testBit_xor]
  by_cases he : i=n
  · subst i; simp [hbit,hw.1]
  · have h1 := hv i (by omega)
    have h2 := hw.2 i (by omega)
    simp [h1,h2]

theorem skip_pivot (n v : Nat) (hv : bounded (n+1) v) (hbit : v.testBit n=false) : bounded n v := by
  intro i hi
  by_cases he : i=n
  · simpa [he] using hbit
  · exact hv i (by omega)

theorem scan_certificate (cols : List Nat) (bs : List Slot) (v c : Nat)
    (hb : slotsValid cols bs) (hc : linComb cols c 0=v) :
    linComb cols (scan bs v c).2.2 0=(scan bs v c).2.1 := by
  induction bs generalizing v c with
  | nil => exact hc
  | cons b bs ih =>
    cases b with
    | none =>
      unfold scan
      split
      · exact hc
      · exact ih v c hb hc
    | some z =>
      rcases z with ⟨w,k⟩
      simp only [slotsValid] at hb
      unfold scan
      split
      · have hnew : linComb cols (c ^^^ k) 0=v ^^^ w := by rw [linComb_xor,hc,hb.1.2]
        exact ih _ _ hb.2 hnew
      · exact ih v c hb.2 hc

theorem bounded_zero (v : Nat) (h : bounded 0 v) : v=0 := by
  apply Nat.eq_of_testBit_eq
  intro i
  simpa using h i (by omega)

/- Successful insertion has a genuine highest set bit; dependent
   result is zero throughout the declared vector width. -/
theorem scan_outcome (cols : List Nat) (bs : List Slot) (v c : Nat)
    (hb : slotsValid cols bs) (hv : bounded bs.length v) :
    match (scan bs v c).1 with
    | none => (scan bs v c).2.1=0
    | some p => leading p (scan bs v c).2.1 := by
  induction bs generalizing v c with
  | nil => exact bounded_zero v hv
  | cons b bs ih =>
    have hwidth : bounded (bs.length+1) v := hv
    cases b with
    | none =>
      cases hbit : v.testBit bs.length with
      | false =>
        simpa only [scan,hbit,Bool.false_eq_true,ite_false] using ih v c hb (skip_pivot _ _ hwidth hbit)
      | true =>
        simp only [scan,hbit,ite_true,leading]
        exact ⟨trivial,fun i hi => hwidth i (by omega)⟩
    | some z =>
      rcases z with ⟨w,k⟩
      simp only [slotsValid] at hb
      cases hbit : v.testBit bs.length with
      | false =>
        simpa only [scan,hbit,Bool.false_eq_true,ite_false] using ih v c hb.2 (skip_pivot _ _ hwidth hbit)
      | true =>
        simpa only [scan,hbit,ite_true] using ih _ _ hb.2 (clear_pivot _ _ _ hwidth hbit hb.1.1)

theorem dependent_kernel (cols : List Nat) (bs : List Slot) (v c : Nat)
    (hb : slotsValid cols bs) (hv : bounded bs.length v) (hc : linComb cols c 0=v)
    (hd : (scan bs v c).1=none) : linComb cols (scan bs v c).2.2 0=0 := by
  have h := scan_outcome cols bs v c hb hv
  rw [hd] at h
  exact (scan_certificate cols bs v c hb hc).trans h

def companionsBounded (j : Nat) : List Slot → Prop
  | [] => True
  | none::bs => companionsBounded j bs
  | some (_,k)::bs => bounded j k ∧ companionsBounded j bs
theorem scan_companion_high (j : Nat) (bs : List Slot) (v c : Nat)
    (h : companionsBounded j bs) (i : Nat) (hi : j≤i) :
    (scan bs v c).2.2.testBit i=c.testBit i := by
  induction bs generalizing v c with
  | nil => rfl
  | cons b bs ih =>
    cases b with
    | none =>
      unfold scan
      split
      · rfl
      · exact ih _ _ h
    | some z =>
      rcases z with ⟨w,k⟩
      simp only [companionsBounded] at h
      unfold scan
      split
      · rw [ih _ _ h.2,Nat.testBit_xor,h.1 i hi];simp
      · exact ih _ _ h.2

/- Starting with unit column j, prior combinations only use indices <j.
   The returned companion retains bit j and no higher bit. Thus distinct
   dependent-column witnesses have distinct leading indices. -/
theorem companion_leading (j : Nat) (bs : List Slot) (v : Nat) (h : companionsBounded j bs) :
    leading j (scan bs v (2^j)).2.2 := by
  constructor
  · rw [scan_companion_high j bs v (2^j) h j (by omega),Nat.testBit_two_pow];simp
  · intro i hi
    rw [scan_companion_high j bs v (2^j) h i (by omega),Nat.testBit_two_pow]
    simp [show j≠i by omega]

def xorFold : List Nat → Nat
  | [] => 0
  | x::xs => x ^^^ xorFold xs
def slotVectors : List Slot → List Nat
  | [] => []
  | none::bs => slotVectors bs
  | some (w,_)::bs => w::slotVectors bs

/- Each reduction is original column XOR a selection of existing
   pivot vectors; storing a nonzero remainder preserves the span,
   while zero certifies that the input was already in the span. -/
theorem scan_span (bs : List Slot) (v c : Nat) :
    ∃ xs : List Nat, (∀ w∈xs,w∈slotVectors bs) ∧
      (scan bs v c).2.1=v ^^^ xorFold xs := by
  induction bs generalizing v c with
  | nil => exact ⟨[],by simp,by simp [scan,xorFold]⟩
  | cons b bs ih =>
    cases b with
    | none =>
      by_cases h : v.testBit bs.length=true
      · exact ⟨[],by simp,by simp [scan,h,xorFold]⟩
      · obtain ⟨xs,hm,he⟩ := ih v c
        exact ⟨xs,hm,by simpa [scan,h] using he⟩
    | some z =>
      rcases z with ⟨w,k⟩
      by_cases h : v.testBit bs.length=true
      · obtain ⟨xs,hm,he⟩ := ih (v ^^^ w) (c ^^^ k)
        refine ⟨w::xs,?_,?_⟩
        · intro a ha
          simp only [List.mem_cons] at ha
          rcases ha with h | h
          · subst a;simp [slotVectors]
          · simp [slotVectors,hm a h]
        · simpa [scan,h,xorFold,Nat.xor_assoc] using he
      · obtain ⟨xs,hm,he⟩ := ih v c
        exact ⟨xs,fun a ha => by simp [slotVectors,hm a ha],by simpa [scan,h] using he⟩

theorem scan_zero_in_span (bs : List Slot) (v c : Nat) (hz : (scan bs v c).2.1=0) :
    ∃ xs : List Nat,(∀ w∈xs,w∈slotVectors bs) ∧ v=xorFold xs := by
  obtain ⟨xs,hm,he⟩ := scan_span bs v c
  rw [hz] at he
  have h := congrArg (fun x => v ^^^ x) he
  exact ⟨xs,hm,by simpa [←Nat.xor_assoc,Nat.xor_self] using h⟩

theorem xorFold_zero_bit (xs : List Nat) (p : Nat) (h : ∀ x∈xs,x.testBit p=false) :
    (xorFold xs).testBit p=false := by
  induction xs with
  | nil => simp [xorFold]
  | cons x xs ih =>
    have hx := h x (by simp)
    have hs := ih (fun z hz => h z (by simp [hz]))
    simp [xorFold,Nat.testBit_xor,hx,hs]
/- The highest selected pivot cannot cancel against any strictly
   lower-pivot vector. Hence a nonempty selection of distinct pivot
   columns, ordered descending, has nonzero XOR. -/
theorem pivot_independent_head (p v : Nat) (xs : List Nat) (hv : leading p v)
    (h : ∀ w∈xs,∃ q<p,leading q w) : xorFold (v::xs)≠0 := by
  have h0 := xorFold_zero_bit xs p (fun w hw => by obtain ⟨q,hq,hv⟩ := h w hw;exact hv.2 _ hq)
  have hbit : (xorFold (v::xs)).testBit p=true := by simp [xorFold,Nat.testBit_xor,hv.1,h0]
  intro he
  rw [he] at hbit
  simp at hbit

/- Original-column unit mask certificate (the kernel candidate starts
   with 2^j). -/
theorem linComb_unit_past (vs : List Nat) (j k : Nat) (h : k<j) :
    linComb vs (2^k) j=0 := by
  induction vs generalizing j with
  | nil => rfl
  | cons v vs ih =>
    have hh : k≠j := by omega
    simp [linComb,hh]
    exact ih (j+1) (by omega)

theorem linComb_unit_head (vs : List Nat) (v j : Nat) :
    linComb (v::vs) (2^j) j=v := by
  simp [linComb,linComb_unit_past vs (j+1) j (by omega)]

theorem linComb_unit (vs : List Nat) (j k : Nat) (h : k<vs.length) :
    linComb vs (2^(j+k)) j=vs[k] := by
  induction vs generalizing j k with
  | nil => simp at h
  | cons v vs ih =>
    cases k with
    | zero => simpa using linComb_unit_head vs v j
    | succ k =>
      have he : j+(k+1)=j+1+k := by omega
      have hn : j+1+k≠j := by omega
      have hk : k<vs.length := by simp at h;omega
      simp [linComb,he,hn,ih (j+1) k hk]

/- Euler cancellation once exact ranks and Betti dimensions are
   certified. No field-independent claim is made. -/
theorem euler_betti (v e t r1 r2 b0 b1 b2 : Int)
    (h0 : b0=v-r1) (h1 : b1=e-r1-r2) (h2 : b2=t-r2) :
    v-e+t=b0-b1+b2 := by omega

/- Circle degree in Z: steps are one positive/negative target edge
   or a collapsed edge; wrap correction at the last positive edge. -/
def step (n a b : Int) : Option Int :=
  if a=b then some 0 else
  if (a+1)%n=b then some 1 else
  if (b+1)%n=a then some (-1) else none
def wrap (n a b : Int) : Int := if a=n-1 ∧ b=0 then 1 else if a=0 ∧ b=n-1 then -1 else 0

theorem step_wrap (n a b d : Int) (hn : 3≤n) (ha : 0≤a ∧ a<n) (hb : 0≤b ∧ b<n)
    (hd : step n a b=some d) : d=b-a+n*wrap n a b := by
  unfold step at hd
  split at hd
  · rename_i h
    simp at hd
    subst b
    have h1 : ¬(a=n-1 ∧ a=0) := by omega
    have h2 : ¬(a=0 ∧ a=n-1) := by omega
    simp [wrap,h1,h2];omega
  · split at hd
    · rename_i hf
      simp at hd
      by_cases he : a+1=n
      · have hz : b=0 := by rw [he,Int.emod_self] at hf;omega
        have h1 : a=n-1 ∧ b=0 := by omega
        simp [wrap,h1];omega
      · have hlt : a+1<n := by omega
        have hh := Int.emod_eq_of_lt (show 0≤a+1 by omega) hlt
        have h1 : ¬(a=n-1 ∧ b=0) := by omega
        have h2 : ¬(a=0 ∧ b=n-1) := by omega
        simp [wrap,h1,h2];omega
    · split at hd
      · rename_i hr
        simp at hd
        by_cases he : b+1=n
        · have hz : a=0 := by rw [he,Int.emod_self] at hr;omega
          have h1 : ¬(a=n-1 ∧ b=0) := by omega
          have h2 : a=0 ∧ b=n-1 := by omega
          rw [wrap,ite_eq_right h1,ite_eq_left h2];omega
        · have hlt : b+1<n := by omega
          have hh := Int.emod_eq_of_lt (show 0≤b+1 by omega) hlt
          have h1 : ¬(a=n-1 ∧ b=0) := by omega
          have h2 : ¬(a=0 ∧ b=n-1) := by omega
          simp [wrap,h1,h2];omega
      · contradiction

def stepValue (n a b : Int) := (step n a b).getD 0
def pathSum (edge : Int → Int → Int) (a : Int) : List Int → Int
  | [] => 0
  | b::bs => edge a b+pathSum edge b bs
def endpoint (a : Int) : List Int → Int
  | [] => a
  | b::bs => endpoint b bs
def validPath (n a : Int) : List Int → Prop
  | [] => 0≤a ∧ a<n
  | b::bs => (0≤a ∧ a<n) ∧ (0≤b ∧ b<n) ∧ (step n a b).isSome=true ∧ validPath n b bs

theorem path_degree_sum (n a : Int) (ps : List Int) (hn : 3≤n) (h : validPath n a ps) :
    pathSum (stepValue n) a ps=endpoint a ps-a+n*pathSum (wrap n) a ps := by
  induction ps generalizing a with
  | nil => simp [pathSum,endpoint]
  | cons b bs ih =>
    simp only [validPath] at h
    have he : stepValue n a b=b-a+n*wrap n a b := by
      unfold stepValue
      cases hz : step n a b with
      | none => simp [hz] at h
      | some d => simpa [hz] using step_wrap n a b d hn h.1 h.2.1 hz
    simp only [pathSum,endpoint,he,ih b h.2.2.2]
    grind

theorem closed_degree_sum (n a : Int) (ps : List Int) (hn : 3≤n) (h : validPath n a ps)
    (hc : endpoint a ps=a) :
    pathSum (stepValue n) a ps=n*pathSum (wrap n) a ps := by
  rw [path_degree_sum n a ps hn h,hc];simp

/- Exact integer pushforward of the directed source edge into target
   edge k: same convention as the runtime per-edge coefficient. -/
def coefficient (n k a b : Int) : Int :=
  if step n a b=some 1 ∧ a=k then 1 else
  if step n a b=some (-1) ∧ b=k then -1 else 0
def predecessor (n k : Int) := if k=0 then n-1 else k-1
def deltaI (a b : Int) : Int := if a=b then 1 else 0

theorem forward_endpoint (n a b : Int) (ha : 0≤a ∧ a<n) (h : (a+1)%n=b) :
    (a=n-1 ∧ b=0) ∨ b=a+1 := by
  by_cases he : a+1=n
  · rw [he,Int.emod_self] at h;omega
  · rw [Int.emod_eq_of_lt (show 0≤a+1 by omega) (show a+1<n by omega)] at h
    omega

theorem edge_chain_map (n a b k : Int) (hn : 3≤n) (ha : 0≤a ∧ a<n)
    (hb : 0≤b ∧ b<n) (hk : 0≤k ∧ k<n) (h : (step n a b).isSome=true) :
    coefficient n (predecessor n k) a b-coefficient n k a b=deltaI b k-deltaI a k := by
  by_cases he : a=b
  · subst b; simp [coefficient,step,deltaI]
  · by_cases hf : (a+1)%n=b
    · have hh := forward_endpoint n a b ha hf
      simp [coefficient,step,he,hf,predecessor,deltaI]
      grind
    · by_cases hr : (b+1)%n=a
      · have hh := forward_endpoint n b a hb hr
        simp [coefficient,step,he,hf,hr,predecessor,deltaI]
        grind
      · simp [step,he,hf,hr] at h

theorem path_chain_map (n a k : Int) (ps : List Int) (hn : 3≤n) (hk : 0≤k ∧ k<n)
    (h : validPath n a ps) :
    pathSum (coefficient n (predecessor n k)) a ps-pathSum (coefficient n k) a ps
      =deltaI (endpoint a ps) k-deltaI a k := by
  induction ps generalizing a with
  | nil => simp [pathSum,endpoint]
  | cons b bs ih =>
    simp only [validPath] at h
    have he := edge_chain_map n a b k hn h.1 h.2.1 hk h.2.2.1
    have hh := ih b h.2.2.2
    simp only [pathSum,endpoint]
    omega

theorem closed_chain_map (n a k : Int) (ps : List Int) (hn : 3≤n) (hk : 0≤k ∧ k<n)
    (h : validPath n a ps) (hc : endpoint a ps=a) :
    pathSum (coefficient n (predecessor n k)) a ps=pathSum (coefficient n k) a ps := by
  have hh := path_chain_map n a k ps hn hk h
  rw [hc] at hh
  omega

theorem all_edge_coefficients_equal (n a : Int) (ps : List Int) (hn : 3≤n)
    (h : validPath n a ps) (hc : endpoint a ps=a) (k : Nat) (hk : (k:Int)<n) :
    pathSum (coefficient n k) a ps=pathSum (coefficient n (n-1)) a ps := by
  induction k with
  | zero =>
    have hh := closed_chain_map n a 0 ps hn (by omega) h hc
    simpa [predecessor] using hh.symm
  | succ k ih =>
    have hh := closed_chain_map n a (k+1) ps hn (by omega) h hc
    have hp : predecessor n (k+1)=k := by unfold predecessor;split <;> omega
    rw [hp] at hh
    have he : ((k+1:Nat):Int)=(k:Int)+1 := by omega
    rw [he,←hh]
    exact ih (by omega)

theorem wrap_coefficient (n a b : Int) (hn : 3≤n) (ha : 0≤a ∧ a<n)
    (hb : 0≤b ∧ b<n) (h : (step n a b).isSome=true) : wrap n a b=coefficient n (n-1) a b := by
  by_cases he : a=b
  · subst b
    have h1 : ¬(a=n-1 ∧ a=0) := by omega
    have h2 : ¬(a=0 ∧ a=n-1) := by omega
    simp [coefficient,step,wrap,h1,h2]
  · by_cases hf : (a+1)%n=b
    · have hh := forward_endpoint n a b ha hf
      simp [coefficient,step,he,hf,wrap]
      grind
    · by_cases hr : (b+1)%n=a
      · have hh := forward_endpoint n b a hb hr
        simp [coefficient,step,he,hf,hr,wrap]
        grind
      · simp [step,he,hf,hr] at h

theorem path_wrap_coefficient (n a : Int) (ps : List Int) (hn : 3≤n) (h : validPath n a ps) :
    pathSum (wrap n) a ps=pathSum (coefficient n (n-1)) a ps := by
  induction ps generalizing a with
  | nil => rfl
  | cons b bs ih =>
    simp only [validPath] at h
    simp only [pathSum,wrap_coefficient n a b hn h.1 h.2.1 h.2.2.1,ih b h.2.2.2]

theorem circle_degree_certificate (n a : Int) (ps : List Int) (hn : 3≤n)
    (h : validPath n a ps) (hc : endpoint a ps=a) (k : Nat) (hk : (k:Int)<n) :
    pathSum (stepValue n) a ps=n*pathSum (coefficient n k) a ps := by
  rw [closed_degree_sum n a ps hn h hc,path_wrap_coefficient n a ps hn h,
    all_edge_coefficients_equal n a ps hn h hc k hk]

end MathKit.SimplicialHomology
