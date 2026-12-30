import Std
namespace MathKit.GrassmannKoszul
open Lean.Grind

/- Ordered exterior blades as a mask and signed integer coefficient.
   Overlap annihilates the product, unlike Clifford quadratic forms. -/
abbrev Term := Nat × Int
def zeroTerm : Term := (0,0)
def basis (m : Nat) : Term := (m,1)
def belowParity (b : Nat) : Nat → Bool
  | 0 => false
  | n+1 => belowParity b n ^^ b.testBit n
def inversionParity (a b : Nat) : Nat → Bool
  | 0 => false
  | n+1 => inversionParity a b n ^^ (a.testBit n && belowParity b n)
def bitSign (p : Bool) : Int := if p then -1 else 1
def grade (a : Nat) : Nat :=
  (if a.testBit 0 then 1 else 0)+(if a.testBit 1 then 1 else 0)+
  (if a.testBit 2 then 1 else 0)+(if a.testBit 3 then 1 else 0)
def scaleTerm (s : Int) (t : Term) : Term :=
  if s*t.2=0 then zeroTerm else (t.1,s*t.2)
def wedgeTerm (a b : Term) : Term :=
  if a.1 &&& b.1=0 then
    scaleTerm (a.2*b.2) (a.1 ^^^ b.1, bitSign (inversionParity a.1 b.1 4))
  else zeroTerm
def contract (i : Nat) (a : Term) : Term :=
  if a.1.testBit i then scaleTerm a.2 (a.1 ^^^ (2^i),bitSign (belowParity a.1 i)) else zeroTerm
def create (i : Nat) (a : Term) : Term := wedgeTerm (basis (2^i)) a
def coeff (a : Term) (k : Nat) : Int := if a.1=k then a.2 else 0

theorem below_xor (a b n : Nat) :
    belowParity (a ^^^ b) n=(belowParity a n ^^ belowParity b n) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [belowParity,Nat.testBit_xor,ih]
    cases belowParity a n <;> cases belowParity b n <;> cases a.testBit n <;> cases b.testBit n <;> decide
theorem inversion_left (a b c d : Nat) :
    inversionParity (a ^^^ b) c d=(inversionParity a c d ^^ inversionParity b c d) := by
  induction d with
  | zero => rfl
  | succ d ih =>
    simp only [inversionParity,Nat.testBit_xor,ih]
    cases inversionParity a c d <;> cases inversionParity b c d <;>
      cases a.testBit d <;> cases b.testBit d <;> cases belowParity c d <;> decide
theorem inversion_right (a b c d : Nat) :
    inversionParity a (b ^^^ c) d=(inversionParity a b d ^^ inversionParity a c d) := by
  induction d with
  | zero => rfl
  | succ d ih =>
    simp only [inversionParity,below_xor,ih]
    cases inversionParity a b d <;> cases inversionParity a c d <;>
      cases a.testBit d <;> cases belowParity b d <;> cases belowParity c d <;> decide
theorem inversion_cocycle (a b c d : Nat) :
    (inversionParity a b d ^^ inversionParity (a ^^^ b) c d)=
    (inversionParity b c d ^^ inversionParity a (b ^^^ c) d) := by
  rw [inversion_left,inversion_right]
  cases inversionParity a b d <;> cases inversionParity a c d <;> cases inversionParity b c d <;> decide

theorem coeff_zero (k : Nat) : coeff zeroTerm k=0 := by unfold coeff zeroTerm;split <;> rfl

theorem coeff_scale (s : Int) (a : Term) (k : Nat) : coeff (scaleTerm s a) k=s*coeff a k := by
  rcases a with ⟨m,c⟩
  unfold scaleTerm coeff zeroTerm
  by_cases h : s*c=0
  · simp [h];split <;> simp_all
  · simp [h];split <;> simp_all
theorem wedge_zero_left (a : Term) : wedgeTerm zeroTerm a=zeroTerm := by
  simp [wedgeTerm,zeroTerm,scaleTerm]
theorem wedge_zero_right (a : Term) : wedgeTerm a zeroTerm=zeroTerm := by
  simp [wedgeTerm,zeroTerm,scaleTerm]

/- A checked sum of two single support terms matches a third term;
   this avoids treating a zero term's mask as meaningful. -/
def sumMatches (a b c : Term) : Bool :=
  if a.2=0 then decide (b=c) else
  if b.2=0 then decide (a=c) else
  if a.1=b.1 then decide (scaleTerm 1 (a.1,a.2+b.2)=c) else false

theorem sumMatches_sound (a b c : Term) (h : sumMatches a b c=true) (k : Nat) :
    coeff a k+coeff b k=coeff c k := by
  rcases a with ⟨a,x⟩;rcases b with ⟨b,y⟩;rcases c with ⟨c,z⟩
  unfold sumMatches at h
  split at h
  · simp at h
    rcases h with ⟨h1,h2⟩;subst b;subst y
    simp [coeff];rename_i hz;split <;> simp_all
  · split at h
    · simp at h
      rcases h with ⟨h1,h2⟩;subst a;subst x
      simp [coeff];rename_i hx hz;split <;> simp_all
    · split at h
      · rename_i hxy
        change a=b at hxy
        subst b
        simp at h
        have he := congrArg (fun t => coeff t k) h
        rw [coeff_scale] at he
        simp [coeff] at he ⊢
        split <;> simp_all <;> omega
      · contradiction

/- Bounded basis checks: all 4-variable masks cover every supported
   smaller dimension by zero-extension. Kernel decides exact finite
   integer/bit operations, not external native proof axioms. -/
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem wedge_associative_basis : ∀ a b c : Fin 16,
    wedgeTerm (wedgeTerm (basis a.val) (basis b.val)) (basis c.val)=
      wedgeTerm (basis a.val) (wedgeTerm (basis b.val) (basis c.val)) := by decide

theorem exterior_square_zero : ∀ i : Fin 4,
    wedgeTerm (basis (2^i.val)) (basis (2^i.val))=zeroTerm := by decide

theorem graded_commute_basis : ∀ a b : Fin 16,
    wedgeTerm (basis a.val) (basis b.val)=
      scaleTerm (if (grade a.val*grade b.val)%2=0 then 1 else -1)
        (wedgeTerm (basis b.val) (basis a.val)) := by decide

theorem contract_square : ∀ i : Fin 4, ∀ m : Fin 16,
    contract i.val (contract i.val (basis m.val))=zeroTerm := by decide

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem contract_anticommute : ∀ i j : Fin 4, ∀ m : Fin 16,
    sumMatches (contract i.val (contract j.val (basis m.val)))
      (contract j.val (contract i.val (basis m.val))) zeroTerm=true := by decide

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem contraction_creation : ∀ i j : Fin 4, ∀ m : Fin 16,
    sumMatches (contract i.val (create j.val (basis m.val)))
      (create j.val (contract i.val (basis m.val)))
      (if i=j then basis m.val else zeroTerm)=true := by decide

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem leibniz_basis : ∀ i : Fin 4, ∀ a b : Fin 16,
    sumMatches (wedgeTerm (contract i.val (basis a.val)) (basis b.val))
      (scaleTerm (if grade a.val%2=0 then 1 else -1)
        (wedgeTerm (basis a.val) (contract i.val (basis b.val))))
      (contract i.val (wedgeTerm (basis a.val) (basis b.val)))=true := by decide

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem berezin_derivative_zero : ∀ d : Fin 4, ∀ i : Fin 4, ∀ m : Fin 16,
    i.val<d.val+1 → m.val<2^(d.val+1) →
      coeff (contract i.val (basis m.val)) (2^(d.val+1)-1)=0 := by decide

/- Weight the actual basis differential by arbitrary integral
   covector components. Fin4 models zero-padded shorter covectors. -/
def sum4 (f : Fin 4 → Int) : Int := f 0+f 1+f 2+f 3
def ddc (m : Fin 16) (i j : Fin 4) (k : Nat) :=
  coeff (contract i.val (contract j.val (basis m.val))) k
theorem ddc_skew (m : Fin 16) (i j : Fin 4) (k : Nat) :
    ddc m i j k+ddc m j i k=0 := by
  have h := sumMatches_sound _ _ _ (contract_anticommute i j m) k
  unfold ddc
  simpa only [coeff_zero] using h
theorem ddc_diag (m : Fin 16) (i : Fin 4) (k : Nat) : ddc m i i k=0 := by
  unfold ddc;rw [contract_square,coeff_zero]

theorem weighted_square_zero (v : Fin 4 → Int) (m : Fin 16) (k : Nat) :
    sum4 (fun i => sum4 (fun j => v i*v j*ddc m i j k))=0 := by
  have h01 := ddc_skew m 0 1 k
  have h02 := ddc_skew m 0 2 k
  have h03 := ddc_skew m 0 3 k
  have h12 := ddc_skew m 1 2 k
  have h13 := ddc_skew m 1 3 k
  have h23 := ddc_skew m 2 3 k
  simp only [sum4,ddc_diag]
  grind

def cartanCoeff (m : Fin 16) (i j : Fin 4) (k : Nat) :=
  coeff (contract i.val (create j.val (basis m.val))) k+
  coeff (create j.val (contract i.val (basis m.val))) k
theorem cartan_component (m : Fin 16) (i j : Fin 4) (k : Nat) :
    cartanCoeff m i j k=if i=j then coeff (basis m.val) k else 0 := by
  have h := sumMatches_sound _ _ _ (contraction_creation i j m) k
  unfold cartanCoeff
  split at h <;> rename_i he
  · simpa [he] using h
  · simpa only [he,ite_false,coeff_zero] using h
theorem weighted_homotopy (v : Fin 4 → Int) (m : Fin 16) (j : Fin 4) (k : Nat) :
    sum4 (fun i => v i*cartanCoeff m i j k)=v j*coeff (basis m.val) k := by
  simp only [sum4,cartan_component]
  have h : j=0 ∨ j=1 ∨ j=2 ∨ j=3 := by
    have hv : j.val=0 ∨ j.val=1 ∨ j.val=2 ∨ j.val=3 := by have hb := j.isLt;omega
    rcases hv with h|h|h|h
    · exact Or.inl (Fin.ext h)
    · exact Or.inr (Or.inl (Fin.ext h))
    · exact Or.inr (Or.inr (Or.inl (Fin.ext h)))
    · exact Or.inr (Or.inr (Or.inr (Fin.ext h)))
  rcases h with h|h|h|h <;> subst j <;> simp <;> grind

def leibnizLeft (a b : Fin 16) (i : Fin 4) (k : Nat) :=
  coeff (contract i.val (wedgeTerm (basis a.val) (basis b.val))) k
def leibnizRight (a b : Fin 16) (i : Fin 4) (k : Nat) :=
  coeff (wedgeTerm (contract i.val (basis a.val)) (basis b.val)) k+
    (if grade a.val%2=0 then 1 else -1)*
    coeff (wedgeTerm (basis a.val) (contract i.val (basis b.val))) k
theorem leibniz_component (a b : Fin 16) (i : Fin 4) (k : Nat) :
    leibnizLeft a b i k=leibnizRight a b i k := by
  have h := sumMatches_sound _ _ _ (leibniz_basis i a b) k
  rw [coeff_scale] at h
  exact h.symm
theorem weighted_leibniz (v : Fin 4 → Int) (a b : Fin 16) (k : Nat) :
    sum4 (fun i => v i*leibnizLeft a b i k)=sum4 (fun i => v i*leibnizRight a b i k) := by
  simp [sum4,leibniz_component]

/- Projection onto masks not containing the chosen pivot exhibits a
   diagonal nonzero block in the differential from pivot-containing
   blades. The count exactly equals the returned rank formula. -/
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem pivot_projection : ∀ m : Fin 16, ∀ p i : Fin 4,
    m.val.testBit p.val=true →
      coeff (contract i.val (basis m.val)) (m.val ^^^ (2^p.val))=
        if i=p then bitSign (belowParity m.val p.val) else 0 := by decide

theorem weighted_pivot_projection (v : Fin 4 → Int) (m : Fin 16) (p : Fin 4)
    (h : m.val.testBit p.val=true) :
    sum4 (fun i => v i*coeff (contract i.val (basis m.val)) (m.val ^^^ (2^p.val)))=
      v p*bitSign (belowParity m.val p.val) := by
  simp only [sum4,pivot_projection m p _ h]
  have hcase : p=0 ∨ p=1 ∨ p=2 ∨ p=3 := by
    have hv : p.val=0 ∨ p.val=1 ∨ p.val=2 ∨ p.val=3 := by have hb := p.isLt;omega
    rcases hv with h|h|h|h
    · exact Or.inl (Fin.ext h)
    · exact Or.inr (Or.inl (Fin.ext h))
    · exact Or.inr (Or.inr (Or.inl (Fin.ext h)))
    · exact Or.inr (Or.inr (Or.inr (Fin.ext h)))
  rcases hcase with h|h|h|h <;> subst p <;> simp <;> grind

def chooseN : Nat → Nat → Nat
  | 0,0 => 1
  | 0,_+1 => 0
  | _+1,0 => 1
  | n+1,k+1 => chooseN n k+chooseN n (k+1)
def rankFormula (d k : Nat) : Nat := if k=0 then 0 else chooseN (d-1) (k-1)
def gradeCount (d k : Nat) : Nat :=
  ((List.range (2^d)).filter (fun m => grade m==k)).length
def pivotCount (d k p : Nat) : Nat :=
  ((List.range (2^d)).filter (fun m => grade m==k && m.testBit p)).length
theorem pivot_count_rank : ∀ d : Fin 4, ∀ k : Fin 5, ∀ p : Fin 4,
    p.val<d.val+1 → k.val≤d.val+1 →
      pivotCount (d.val+1) k.val p.val=rankFormula (d.val+1) k.val := by decide

theorem rank_plus_next : ∀ d : Fin 4, ∀ k : Fin 5,
    k.val≤d.val+1 →
      rankFormula (d.val+1) k.val+rankFormula (d.val+1) (k.val+1)=gradeCount (d.val+1) k.val := by decide

/- The scaled homotopy identity becomes a contracting homotopy over Q
   after dividing by the nonzero pivot, not over arbitrary rings. -/
theorem homotopy_exact_scalar (pivot z dh hd : Rat) (hp : pivot≠0)
    (h : dh+hd=pivot*z) (hz : hd=0) : dh/pivot=z := by grind

/- Actual monomial generator map: build the signed exterior image of a
   blade by inserting generators in ascending source index order. -/
abbrev GeneratorMap := Nat → Nat × Int
def generator (g : GeneratorMap) (i : Nat) : Term := scaleTerm (g i).2 (basis (2^(g i).1))
def mapBlade (g : GeneratorMap) (m : Nat) : Nat → Term
  | 0 => basis 0
  | n+1 => if m.testBit n then wedgeTerm (mapBlade g m n) (generator g n) else mapBlade g m n

def mapTerm (g : GeneratorMap) (a : Term) : Term := scaleTerm a.2 (mapBlade g a.1 4)
def composeGenerators (a b : GeneratorMap) : GeneratorMap :=
  fun i => ((b (a i).1).1,(a i).2*(b (a i).1).2)

def sumInt (f : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => sumInt f n+f n

theorem sumInt_congr (f g : Nat → Int) (n : Nat) (h : ∀ i<n,f i=g i) :
    sumInt f n=sumInt g n := by
  induction n with
  | zero => rfl
  | succ n ih => rw [sumInt,sumInt,ih (fun i hi => h i (by omega)),h n (by omega)]

/- Faithful checker contract: runtime validates the composition on
   every basis blade in its dimension; this suffices for every
   integral/rational-linear combination. -/
def mapLinearCoeff (f : Nat → Term) (a : Nat → Int) (n k : Nat) :=
  sumInt (fun m => a m*coeff (f m) k) n
theorem composition_certificate (a b : GeneratorMap) (v : Nat → Int) (n k : Nat)
    (h : ∀ m<n,mapBlade (composeGenerators a b) m 4=mapTerm b (mapBlade a m 4)) :
    mapLinearCoeff (fun m => mapBlade (composeGenerators a b) m 4) v n k=
      mapLinearCoeff (fun m => mapTerm b (mapBlade a m 4)) v n k := by
  unfold mapLinearCoeff
  apply sumInt_congr
  intro m hm;change v m*coeff (mapBlade (composeGenerators a b) m 4) k=v m*coeff (mapTerm b (mapBlade a m 4)) k
  rw [h m hm]

/- For the same per-basis commuting-square checker, each target
   coefficient is a finite sum of weighted contraction columns. -/
def dMapCoeff (g : GeneratorMap) (w : Fin 4 → Int) (m k : Nat) :=
  sum4 (fun i => w i*coeff (contract i.val (mapBlade g m 4)) k)
def mapDCoeff (g : GeneratorMap) (v : Fin 4 → Int) (m k : Nat) :=
  sum4 (fun i => v i*coeff (mapTerm g (contract i.val (basis m))) k)
theorem chain_map_certificate (g : GeneratorMap) (v w : Fin 4 → Int) (a : Nat → Int) (n k : Nat)
    (h : ∀ m<n,dMapCoeff g w m k=mapDCoeff g v m k) :
    sumInt (fun m => a m*dMapCoeff g w m k) n=sumInt (fun m => a m*mapDCoeff g v m k) n := by
  apply sumInt_congr
  intro m hm;rw [h m hm]

end MathKit.GrassmannKoszul
