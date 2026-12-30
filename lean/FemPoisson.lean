import Std

namespace MathKit.FemPoisson
open Lean.Grind

/- Exact rational model of the bounded integer-scale P1 algorithm.
   Positive widths and admissible boundary variations are explicit hypotheses.
   This is discrete stationarity/energy, not a general Sobolev/PDE convergence proof. -/
def total (f : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n+1 => total f n + f n

theorem total_add (f g : Nat → Rat) (n : Nat) :
    total (fun i => f i+g i) n=total f n+total g n := by
  induction n with
  | zero => simp [total]; grind
  | succ n ih => simp [total,ih]; grind

theorem total_scale (c : Rat) (f : Nat → Rat) (n : Nat) :
    total (fun i => c*f i) n=c*total f n := by
  induction n with
  | zero => simp [total] <;> grind
  | succ n ih => simp [total,ih]; grind

theorem total_sub (f g : Nat → Rat) (n : Nat) :
    total (fun i => f i-g i) n=total f n-total g n := by
  induction n with
  | zero => simp [total] <;> grind
  | succ n ih => simp [total,ih]; grind

theorem total_congr (f g : Nat → Rat) (n : Nat) (h : ∀ i<n, f i=g i) :
    total f n=total g n := by
  induction n with
  | zero => rfl
  | succ n ih => rw [total,total,ih (fun i hi => h i (by omega)),h n (by omega)]

theorem total_nonneg (f : Nat → Rat) (n : Nat) (h : ∀ i<n, 0≤f i) :
    0≤total f n := by
  induction n with
  | zero => simp [total] <;> grind
  | succ n ih =>
    rw [total]
    have h1 := ih (fun i hi => h i (by omega))
    have h2 := h n (by omega)
    grind

theorem square_nonneg (x : Rat) : 0≤x*x := by
  by_cases hx : 0≤x
  · exact Rat.mul_nonneg hx hx
  · have h := Rat.mul_nonneg (show 0≤-x by grind) (show 0≤-x by grind)
    grind

/- Element forcing in t∈[0,1]: A+B t+C t². The exact reference
   hat moments are (1/2,1/6,1/12) and (1/2,1/3,1/4).
   The computational assembly multiplies by 12 before adding globally. -/
def loadLeft12 (h A B C : Rat) := h*(6*A+2*B+C)
def loadRight12 (h A B C : Rat) := h*(6*A+4*B+3*C)

theorem load_left_moments (h A B C : Rat) :
    loadLeft12 h A B C/12 = h*(A/2+B/6+C/12) := by
  unfold loadLeft12; grind

theorem load_right_moments (h A B C : Rat) :
    loadRight12 h A B C/12 = h*(A/2+B/3+C/4) := by
  unfold loadRight12; grind

theorem load_partition (h A B C : Rat) :
    (loadLeft12 h A B C+loadRight12 h A B C)/12 = h*(A+B/2+C/3) := by
  unfold loadLeft12 loadRight12; grind

theorem stiffness_action (h u v a b : Rat) (_hh : h≠0) :
    (u/h-v/h)*a+(v/h-u/h)*b=(v-u)*(b-a)/h := by grind

/- P_i is the assembled interior load loadPrefix in integer scale 12. -/
def loadPrefix (F : Nat → Rat) (i : Nat) := total (fun j => F (j+1)) i
def length (h : Nat → Rat) (n : Nat) := total h n
def dirD (h : Nat → Rat) (n : Nat) := 12*length h n
def dirS0 (h F : Nat → Rat) (l r : Rat) (n : Nat) :=
    12*(r-l)+total (fun i => h i*loadPrefix F i) n
def dirS (h F : Nat → Rat) (l r : Rat) (n i : Nat) :=
    dirS0 h F l r n-length h n*loadPrefix F i
def fluxS (F : Nat → Rat) (q : Rat) (n i : Nat) :=
    F (n+1)+12*q+loadPrefix F n-loadPrefix F i
def nodeU (h S : Nat → Rat) (D l : Rat) (i : Nat) :=
    D*l+total (fun j => h j*S j) i

theorem prefix_step (F : Nat → Rat) (i : Nat) :
    loadPrefix F (i+1)=loadPrefix F i+F (i+1) := rfl

theorem node_left (h S : Nat → Rat) (D l : Rat) :
    nodeU h S D l 0=D*l := by simp [nodeU,total] <;> grind

theorem node_step (h S : Nat → Rat) (D l : Rat) (i : Nat) :
    nodeU h S D l (i+1)-nodeU h S D l i=h i*S i := by
  simp [nodeU,total]; grind

theorem dir_interior_scaled (h F : Nat → Rat) (l r : Rat) (n i : Nat) :
    dirS h F l r n i-dirS h F l r n (i+1)=length h n*F (i+1) := by
  unfold dirS; rw [prefix_step]; grind

theorem dir_interior (h F : Nat → Rat) (l r : Rat) (n i : Nat)
    (hn : length h n≠0) :
    (dirS h F l r n i-dirS h F l r n (i+1))/dirD h n=F (i+1)/12 := by
  rw [dir_interior_scaled]; unfold dirD; grind

theorem dir_right_scaled (h F : Nat → Rat) (l r : Rat) (n : Nat) :
    nodeU h (dirS h F l r n) (dirD h n) l n=dirD h n*r := by
  unfold nodeU dirS
  have he : total (fun j => h j*(dirS0 h F l r n-length h n*loadPrefix F j)) n =
      total (fun j => dirS0 h F l r n*h j) n -
      total (fun j => length h n*(h j*loadPrefix F j)) n := by
    rw [← total_sub]
    apply total_congr
    intro i hi; grind
  rw [he,total_scale,total_scale]
  unfold dirD dirS0 length
  grind

theorem dir_right (h F : Nat → Rat) (l r : Rat) (n : Nat)
    (hn : length h n≠0) :
    nodeU h (dirS h F l r n) (dirD h n) l n/dirD h n=r := by
  rw [dir_right_scaled]; unfold dirD; grind

theorem flux_interior_scaled (F : Nat → Rat) (q : Rat) (n i : Nat) :
    fluxS F q n i-fluxS F q n (i+1)=F (i+1) := by
  unfold fluxS; rw [prefix_step]; grind

theorem flux_right (F : Nat → Rat) (q : Rat) (n : Nat) :
    fluxS F q n n/12=F (n+1)/12+q := by
  unfold fluxS; grind

/- Discrete summation by parts for n+1 edges. This maps directly to
   the weak residual at free nodes after eliminating fixed boundaries. -/
theorem summation_by_parts (s w : Nat → Rat) (n : Nat) :
    total (fun i => s i*(w (i+1)-w i)) (n+1) =
      s n*w (n+1)-s 0*w 0+total (fun i => (s i-s (i+1))*w (i+1)) n := by
  induction n with
  | zero => simp [total]; grind
  | succ n ih =>
    rw [total,ih,total]
    grind

def crossTerm (h s v : Nat → Rat) (n : Nat) := total (fun i => h i*s i*v i) n
def variationEnergy (h v : Nat → Rat) (n : Nat) := total (fun i => h i*v i*v i/2) n
def loadTerm (F w : Nat → Rat) (q : Rat) (n : Nat) :=
    F 0*w 0+total (fun i => F (i+1)*w (i+1)) n+(F (n+1)+q)*w (n+1)
def energy (h s u F : Nat → Rat) (q : Rat) (n : Nat) :=
    variationEnergy h s (n+1)-loadTerm F u q n

theorem cross_as_edges (h s v w : Nat → Rat) (n : Nat)
    (hv : ∀ i<n, h i*v i=w (i+1)-w i) :
    crossTerm h s v n=total (fun i => s i*(w (i+1)-w i)) n := by
  unfold crossTerm
  apply total_congr
  intro i hi
  have he := hv i hi
  grind

theorem cross_stationary (h s v w F : Nat → Rat) (q : Rat) (n : Nat)
    (hv : ∀ i<n+1, h i*v i=w (i+1)-w i)
    (hi : ∀ i<n, s i-s (i+1)=F (i+1))
    (hl : w 0=0)
    (hr : w (n+1)=0 ∨ s n=F (n+1)+q) :
    crossTerm h s v (n+1)=loadTerm F w q n := by
  rw [cross_as_edges h s v w (n+1) hv,summation_by_parts]
  have he : total (fun i => (s i-s (i+1))*w (i+1)) n =
      total (fun i => F (i+1)*w (i+1)) n := by
    apply total_congr; intro i hii; rw [hi i hii]
  rw [he]; unfold loadTerm
  rcases hr with hr|hr <;> grind

theorem variation_nonnegative (h v : Nat → Rat) (n : Nat)
    (hh : ∀ i<n, 0≤h i) : 0≤variationEnergy h v n := by
  unfold variationEnergy
  apply total_nonneg
  intro i hi
  have hs := Rat.mul_nonneg (hh i hi) (square_nonneg (v i))
  grind

theorem variation_expand (h s v : Nat → Rat) (n : Nat) :
    variationEnergy h (fun i => s i+v i) n =
      variationEnergy h s n+crossTerm h s v n+variationEnergy h v n := by
  unfold variationEnergy crossTerm
  induction n with
  | zero => simp [total]; grind
  | succ n ih => simp [total,ih]; grind

theorem load_add (F u w : Nat → Rat) (q : Rat) (n : Nat) :
    loadTerm F (fun i => u i+w i) q n=loadTerm F u q n+loadTerm F w q n := by
  unfold loadTerm
  have he : total (fun i => F (i+1)*(u (i+1)+w (i+1))) n =
      total (fun i => F (i+1)*u (i+1)) n + total (fun i => F (i+1)*w (i+1)) n := by
    rw [←total_add]
    apply total_congr
    intro i hi; grind
  rw [he]; grind

theorem energy_gap (h s u v w F : Nat → Rat) (q : Rat) (n : Nat)
    (hv : ∀ i<n+1, h i*v i=w (i+1)-w i)
    (hi : ∀ i<n, s i-s (i+1)=F (i+1))
    (hl : w 0=0)
    (hr : w (n+1)=0 ∨ s n=F (n+1)+q) :
    energy h (fun i => s i+v i) (fun i => u i+w i) F q n-energy h s u F q n =
      variationEnergy h v (n+1) := by
  unfold energy
  rw [variation_expand,load_add,cross_stationary h s v w F q n hv hi hl hr]
  grind

theorem energy_minimal (h s u v w F : Nat → Rat) (q : Rat) (n : Nat)
    (hv : ∀ i<n+1, h i*v i=w (i+1)-w i)
    (hi : ∀ i<n, s i-s (i+1)=F (i+1))
    (hl : w 0=0)
    (hr : w (n+1)=0 ∨ s n=F (n+1)+q)
    (hh : ∀ i<n+1, 0≤h i) :
    energy h s u F q n≤energy h (fun i => s i+v i) (fun i => u i+w i) F q n := by
  have he := energy_gap h s u v w F q n hv hi hl hr
  have hn := variation_nonnegative h v (n+1) hh
  grind

/- The normalized scaled solver supplies the actual nodal slope and free
   stationarity hypotheses: not merely an assumed stationary candidate. -/
theorem normalized_node_step (h S : Nat → Rat) (D l : Rat) (i : Nat)
    (_hd : D≠0) :
    nodeU h S D l (i+1)/D-nodeU h S D l i/D=h i*(S i/D) := by
  have hs := node_step h S D l i
  grind

theorem dir_stationary (h F : Nat → Rat) (l r : Rat) (n i : Nat)
    (hn : length h n≠0) :
    dirS h F l r n i/dirD h n-dirS h F l r n (i+1)/dirD h n=F (i+1)/12 := by
  have hi := dir_interior h F l r n i hn
  have hd : dirD h n≠0 := by unfold dirD; grind
  grind

theorem flux_stationary (F : Nat → Rat) (q : Rat) (n i : Nat) :
    fluxS F q n i/12-fluxS F q n (i+1)/12=F (i+1)/12 := by
  have hi := flux_interior_scaled F q n i
  grind

theorem total_node_split (f : Nat → Rat) (n : Nat) :
    total f (n+2)=f 0+total (fun i => f (i+1)) n+f (n+1) := by
  induction n with
  | zero => simp [total]; grind
  | succ n ih => rw [total,ih,total]; grind

theorem load_term_full (F w : Nat → Rat) (q : Rat) (n : Nat) :
    loadTerm F w q n=total (fun i => F i*w i) (n+2)+q*w (n+1) := by
  rw [total_node_split]; unfold loadTerm; grind

/- The runtime returns this integer-scaled energy numerator over 2D².
   Rat theorem proves the exact scale identity, not machine overflow. -/
def energyNumerator (h S U F : Nat → Rat) (D q : Rat) (n : Nat) :=
    total (fun i => h i*S i*S i) (n+1)-
    D/6*total (fun i => F i*U i) (n+2)-2*D*q*U (n+1)

theorem energy_scale (h S U F : Nat → Rat) (D q : Rat) (n : Nat)
    (hd : D≠0) :
    energy h (fun i => S i/D) (fun i => U i/D) (fun i => F i/12) q n =
      energyNumerator h S U F D q n/(2*D*D) := by
  have hs : variationEnergy h (fun i => S i/D) (n+1) =
      (1/(2*D*D))*total (fun i => h i*S i*S i) (n+1) := by
    unfold variationEnergy; rw [←total_scale]
    apply total_congr
    intro i hi; grind
  have hf : total (fun i => (F i/12)*(U i/D)) (n+2) =
      (1/(12*D))*total (fun i => F i*U i) (n+2) := by
    rw [←total_scale]
    apply total_congr
    intro i hi; grind
  unfold energy
  rw [hs,load_term_full,hf]
  unfold energyNumerator
  grind

theorem dir_energy_minimal (h F v w : Nat → Rat) (l r : Rat) (n : Nat)
    (hn : length h (n+1)≠0)
    (hv : ∀ i<n+1, h i*v i=w (i+1)-w i)
    (hl : w 0=0) (hr : w (n+1)=0)
    (hh : ∀ i<n+1, 0≤h i) :
    let d := dirD h (n+1)
    let s := fun i => dirS h F l r (n+1) i/d
    let u := fun i => nodeU h (dirS h F l r (n+1)) d l i/d
    energy h s u (fun i => F i/12) 0 n≤
      energy h (fun i => s i+v i) (fun i => u i+w i) (fun i => F i/12) 0 n := by
  dsimp
  apply energy_minimal
  · exact hv
  · intro i hi
    exact dir_stationary h F l r (n+1) i hn
  · exact hl
  · exact Or.inl hr
  · exact hh

theorem flux_energy_minimal (h F v w : Nat → Rat) (l q : Rat) (n : Nat)
    (hv : ∀ i<n+1, h i*v i=w (i+1)-w i)
    (hl : w 0=0) (hh : ∀ i<n+1, 0≤h i) :
    let s := fun i => fluxS F q n i/12
    let u := fun i => nodeU h (fluxS F q n) 12 l i/12
    energy h s u (fun i => F i/12) q n≤
      energy h (fun i => s i+v i) (fun i => u i+w i) (fun i => F i/12) q n := by
  dsimp
  apply energy_minimal
  · exact hv
  · intro i hi
    exact flux_stationary F q n i
  · exact hl
  · exact Or.inr (flux_right F q n)
  · exact hh

theorem variation_zero (h v : Nat → Rat) (n : Nat)
    (hh : ∀ i<n, 0<h i) (hz : variationEnergy h v n=0) :
    ∀ i<n, v i=0 := by
  induction n with
  | zero => omega
  | succ n ih =>
    have hn : 0≤variationEnergy h v n :=
      variation_nonnegative h v n (fun i hi => by have h' := hh i (by omega); grind)
    have hp := hh n (by omega)
    have ht : 0≤h n*v n*v n/2 := by
      have hs := Rat.mul_nonneg (show 0≤h n by grind) (square_nonneg (v n))
      grind
    have he : variationEnergy h v (n+1)=variationEnergy h v n+h n*v n*v n/2 := rfl
    have hz0 : variationEnergy h v n=0 := by grind
    have hv0 : v n=0 := by grind
    intro i hi
    by_cases hin : i<n
    · exact ih (fun j hj => hh j (by omega)) hz0 i hin
    · have eq : i=n := by omega
      rwa [eq]

theorem zero_energy_variation_nodes (h v w : Nat → Rat) (n : Nat)
    (hh : ∀ i<n, 0<h i) (hz : variationEnergy h v n=0)
    (hv : ∀ i<n, h i*v i=w (i+1)-w i) (hl : w 0=0) :
    ∀ i≤n, w i=0 := by
  have hzv := variation_zero h v n hh hz
  intro i hi
  induction i with
  | zero => exact hl
  | succ i ih =>
    have he := hv i (by omega)
    have hv0 := hzv i (by omega)
    have hw0 := ih (by omega)
    grind

/- Coarse numerical envelopes used by the bounded i128 implementation:
   at most 16 unit-or-larger intervals in a length-16 mesh, |F12 prefix|<2^24,
   |S|<2^30, |U|<2^35, product widths ≤2^16. This checks the final
   arithmetic envelope only; derivation from raw input validation is
   documented, not formalized as a machine-integer theorem. -/
theorem capacity_envelope :
    (2:Nat)^8 * 2^16 < 2^127 ∧
    2*(2:Nat)^24*(2:Nat)^24 < 2^127 ∧
    (2:Nat)^70*(2:Nat)^16*(2:Nat)^16 < 2^127 ∧
    16*(2:Nat)^47*(2:Nat)^47 < 2^127 := by decide

/- Concrete one-element fixtures: exact constant force in [0,2],
   left value zero and natural right zero, versus fixed right value. -/
example : loadLeft12 2 1 0 0=12 ∧ loadRight12 2 1 0 0=12 := by simp [loadLeft12,loadRight12] <;> grind
example : fluxS (fun _ => 12) 0 0 0=12 := by simp [fluxS,loadPrefix,total] <;> grind
example : nodeU (fun _ => 2) (fluxS (fun _ => 12) 0 0) 12 0 1=24 := by simp [nodeU,fluxS,loadPrefix,total] <;> grind
example : nodeU (fun _ => 2) (dirS (fun _ => 2) (fun _ => 12) 0 2 1) 24 0 1=48 := by simp [nodeU,dirS,dirS0,loadPrefix,length,total] <;> grind

end MathKit.FemPoisson
