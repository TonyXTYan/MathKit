import Std

namespace MathKit.FiniteLegendre
open Lean.Grind

/- Exact rational algebra of degree ≤ 4 polynomial coefficient vectors.
   Each entry of the integral Gram matrix is 1/(i+j+1) on [0,1].
   The computational ports perform the explicit integer-scaled sum below. -/
structure Poly where
  c0 : Rat
  c1 : Rat
  c2 : Rat
  c3 : Rat
  c4 : Rat
  deriving Repr

def zero : Poly := ⟨0,0,0,0,0⟩
def add (a b : Poly) : Poly := ⟨a.c0+b.c0,a.c1+b.c1,a.c2+b.c2,a.c3+b.c3,a.c4+b.c4⟩
def scale (r : Rat) (a : Poly) : Poly := ⟨r*a.c0,r*a.c1,r*a.c2,r*a.c3,r*a.c4⟩
def sub (a b : Poly) : Poly := add a (scale (-1) b)

def dotScaled (a b : Poly) : Rat :=
    2520*a.c0*b.c0 + 1260*a.c0*b.c1 + 840*a.c0*b.c2 + 630*a.c0*b.c3 + 504*a.c0*b.c4 +
    1260*a.c1*b.c0 + 840*a.c1*b.c1 + 630*a.c1*b.c2 + 504*a.c1*b.c3 + 420*a.c1*b.c4 +
    840*a.c2*b.c0 + 630*a.c2*b.c1 + 504*a.c2*b.c2 + 420*a.c2*b.c3 + 360*a.c2*b.c4 +
    630*a.c3*b.c0 + 504*a.c3*b.c1 + 420*a.c3*b.c2 + 360*a.c3*b.c3 + 315*a.c3*b.c4 +
    504*a.c4*b.c0 + 420*a.c4*b.c1 + 360*a.c4*b.c2 + 315*a.c4*b.c3 + 280*a.c4*b.c4

def inner (a b : Poly) : Rat := dotScaled a b / 2520
def normSq (a : Poly) : Rat := inner a a

def basis : Nat → Poly
  | 0 => ⟨1,0,0,0,0⟩
  | 1 => ⟨-1,2,0,0,0⟩
  | 2 => ⟨1,-6,6,0,0⟩
  | 3 => ⟨-1,12,-30,20,0⟩
  | 4 => ⟨1,-20,90,-140,70⟩
  | _ => zero

def weight (k : Nat) : Rat := 2*(k:Rat)+1
def coeff (a : Poly) (k : Nat) := weight k * inner a (basis k)
def component (a : Poly) (k : Nat) := scale (coeff a k) (basis k)
def project (a : Poly) : Nat → Poly
  | 0 => zero
  | m+1 => add (project a m) (component a m)

theorem inner_symm (a b : Poly) : inner a b = inner b a := by
  unfold inner dotScaled
  grind

theorem inner_add_left (a b c : Poly) : inner (add a b) c = inner a c + inner b c := by
  unfold inner dotScaled add
  grind

theorem inner_scale_left (r : Rat) (a b : Poly) : inner (scale r a) b = r*inner a b := by
  unfold inner dotScaled scale
  grind

theorem inner_zero_left (a : Poly) : inner zero a = 0 := by
  unfold inner dotScaled zero
  grind

theorem inner_add_right (a b c : Poly) : inner a (add b c) = inner a b + inner a c := by
  rw [inner_symm a,inner_add_left,inner_symm b a,inner_symm c a]

theorem inner_scale_right (r : Rat) (a b : Poly) : inner a (scale r b) = r*inner a b := by
  rw [inner_symm a,inner_scale_left,inner_symm b a]

theorem inner_sub_left (a b c : Poly) : inner (sub a b) c = inner a c-inner b c := by
  rw [sub,inner_add_left,inner_scale_left]
  grind

theorem inner_sub_right (a b c : Poly) : inner a (sub b c) = inner a b-inner a c := by
  rw [sub,inner_add_right,inner_scale_right]
  grind

theorem inner_zero_right (a : Poly) : inner a zero = 0 := by rw [inner_symm,inner_zero_left]

theorem basis_outside (k : Nat) (h : 5 ≤ k) : basis k = zero := by
  obtain ⟨n,rfl⟩ := Nat.exists_eq_add_of_le h
  rw [Nat.add_comm]
  rfl

theorem basis_orthogonal (i j : Nat) (hi : i < 5) (hj : j < 5) (hne : i ≠ j) :
    inner (basis i) (basis j) = 0 := by
  have ci : i=0 ∨ i=1 ∨ i=2 ∨ i=3 ∨ i=4 := by omega
  have cj : j=0 ∨ j=1 ∨ j=2 ∨ j=3 ∨ j=4 := by omega
  rcases ci with rfl|rfl|rfl|rfl|rfl <;>
  rcases cj with rfl|rfl|rfl|rfl|rfl <;>
  first | contradiction | simp [basis,inner,dotScaled]; grind

theorem basis_norm (k : Nat) (hk : k < 5) :
    weight k*inner (basis k) (basis k) = 1 := by
  have ci : k=0 ∨ k=1 ∨ k=2 ∨ k=3 ∨ k=4 := by omega
  rcases ci with rfl|rfl|rfl|rfl|rfl <;> simp [weight,basis,inner,dotScaled] <;> grind

theorem component_inner (a : Poly) (i k : Nat) (hk : k < 5) :
    inner (component a i) (basis k) = if i=k then inner a (basis k) else 0 := by
  unfold component coeff
  rw [inner_scale_left]
  by_cases h : i=k
  · subst i
    simp
    have hn := basis_norm k hk
    grind
  · simp [h]
    by_cases hi : i<5
    · rw [basis_orthogonal i k hi hk h]; grind
    · rw [basis_outside i (by omega),inner_zero_left]; grind

theorem projection_inner (a : Poly) (m k : Nat) (hk : k<5) :
    inner (project a m) (basis k) = if k<m then inner a (basis k) else 0 := by
  induction m with
  | zero => simp [project,inner_zero_left]
  | succ m ih =>
    rw [project,inner_add_left,ih,component_inner a m k hk]
    by_cases he : m=k
    · subst m
      simp; grind
    · by_cases hl : k<m
      · simp [hl,he,show k<m+1 by omega]; grind
      · simp [hl,he,show ¬ k<m+1 by omega]; grind

theorem residual_orthogonal (a : Poly) (m k : Nat) (hm : k<m) (hk : k<5) :
    inner (sub a (project a m)) (basis k) = 0 := by
  rw [inner_sub_left,projection_inner a m k hk,ite_eq_left hm]
  grind

theorem full_projection (a : Poly) : project a 5 = a := by
  cases a
  simp [project,component,coeff,weight,basis,inner,dotScaled,add,scale,zero]
  congr 1 <;> grind

theorem inner_component_nonnegative (a : Poly) (k : Nat) :
    0 ≤ inner a (component a k) := by
  rw [component,inner_scale_right,coeff]
  have hw : 0 ≤ weight k := by unfold weight; grind
  have hs : 0 ≤ inner a (basis k) ^ 2 :=
    Rat.pow_nonneg (n:=2) (Rat.abs_nonneg (x:=inner a (basis k)))
    |> fun h => by
      by_cases hh : 0 ≤ inner a (basis k)
      · exact Rat.pow_nonneg hh
      · rw [Rat.abs_of_nonpos (by grind : inner a (basis k) ≤ 0)] at h
        grind
  have hm := Rat.mul_nonneg hw hs
  grind

theorem inner_project_nonnegative (a : Poly) (m : Nat) : 0 ≤ inner a (project a m) := by
  induction m with
  | zero => rw [project,inner_zero_right]; grind
  | succ m ih =>
    rw [project,inner_add_right]
    have h := inner_component_nonnegative a m
    grind

theorem norm_nonnegative (a : Poly) : 0 ≤ normSq a := by
  unfold normSq
  have h := inner_project_nonnegative a 5
  rw [full_projection] at h
  exact h

theorem orthogonal_to_span (r a : Poly) (m : Nat) (h : ∀ k, k<m → inner r (basis k)=0) :
    inner r (project a m) = 0 := by
  induction m with
  | zero => rw [project,inner_zero_right]
  | succ m ih =>
    rw [project,inner_add_right,ih (fun k hk => h k (by omega)),component,inner_scale_right,h m (by omega)]
    grind

theorem residual_span (a v : Poly) (m : Nat) (hm : m≤5) :
    inner (sub a (project a m)) (project v m) = 0 := by
  apply orthogonal_to_span
  intro k hk
  exact residual_orthogonal a m k hk (by omega)

theorem pythagorean (a b : Poly) (h : inner a b = 0) :
    normSq (add a b) = normSq a+normSq b := by
  unfold normSq
  rw [inner_add_left,inner_add_right,inner_add_right,inner_symm b a,h]
  grind

theorem projection_energy (a : Poly) (m : Nat) (hm : m≤5) :
    normSq a = normSq (project a m)+normSq (sub a (project a m)) := by
  have h : add (sub a (project a m)) (project a m) = a := by
    cases a
    simp [add,sub,scale]
    congr 1 <;> grind
  have hh := pythagorean (sub a (project a m)) (project a m) (residual_span a a m hm)
  rw [h] at hh
  grind


theorem projection_ext (a b : Poly) (m : Nat) (h : ∀ k, k<m → coeff a k=coeff b k) :
    project a m = project b m := by
  induction m with
  | zero => rfl
  | succ m ih =>
    rw [project,project,ih (fun k hk => h k (by omega))]
    unfold component
    rw [h m (by omega)]

theorem projection_idempotent (a : Poly) (m : Nat) (hm : m≤5) :
    project (project a m) m = project a m := by
  apply projection_ext
  intro k hk
  unfold coeff
  rw [projection_inner a m k (by omega),ite_eq_left hk]

theorem projection_best_approx (a v : Poly) (m : Nat) (hm : m≤5) (hv : project v m = v) :
    normSq (sub a (project a m)) ≤ normSq (sub a v) := by
  let r := sub a (project a m)
  let d := sub (project a m) v
  have hr : inner r (project a m) = 0 := residual_span a a m hm
  have hv' : inner r v = 0 := by
    have h := residual_span a v m hm
    rw [hv] at h
    exact h
  have hd : inner r d = 0 := by
    dsimp [d]
    rw [inner_sub_right,hr,hv']
    grind
  have he : add r d = sub a v := by
    dsimp [r,d,sub,add,scale]
    congr 1 <;> grind
  have h := pythagorean r d hd
  rw [he] at h
  have hn := norm_nonnegative d
  change normSq r ≤ normSq (sub a v)
  grind

/- Bridge to the exact integer-scaled implementation: multiply
   coefficients by D instead of introducing rational divisions. -/
def scaledCoeff (a : Poly) (k : Nat) := weight k * dotScaled a (basis k)
def scaledProject (a : Poly) : Nat → Poly
  | 0 => zero
  | m+1 => add (scaledProject a m) (scale (scaledCoeff a m) (basis m))

theorem scaled_coeff_bridge (a : Poly) (k : Nat) :
    scaledCoeff a k = 2520 * coeff a k := by
  unfold scaledCoeff coeff inner
  grind

theorem scaled_project_bridge (a : Poly) (m : Nat) :
    scaledProject a m = scale 2520 (project a m) := by
  induction m with
  | zero => simp [scaledProject,project,zero,scale]
  | succ m ih =>
    rw [scaledProject,project,ih,scaled_coeff_bridge]
    unfold component add scale
    congr 1 <;> grind

theorem scaled_residual_bridge (a : Poly) (m : Nat) :
    sub (scale 2520 a) (scaledProject a m) = scale 2520 (sub a (project a m)) := by
  rw [scaled_project_bridge]
  unfold sub add scale
  congr 1 <;> grind

theorem scaled_norm_bridge (a : Poly) :
    dotScaled (scale 2520 a) (scale 2520 a) = 2520^3 * normSq a := by
  have h : inner (scale 2520 a) (scale 2520 a) = 2520*2520*inner a a := by
    rw [inner_scale_left,inner_scale_right]
    grind
  unfold inner at h
  unfold normSq inner
  grind

theorem inner_component_zero (a : Poly) (k : Nat) (h : inner a (component a k) = 0) :
    inner a (basis k) = 0 := by
  rw [component,inner_scale_right,coeff] at h
  have hw : 0 < weight k := by unfold weight; grind
  grind

theorem projection_energy_zero (a : Poly) (m k : Nat) (hk : k<m)
    (h : inner a (project a m)=0) : inner a (basis k)=0 := by
  induction m with
  | zero => omega
  | succ m ih =>
    rw [project,inner_add_right] at h
    have h1 := inner_project_nonnegative a m
    have h2 := inner_component_nonnegative a m
    by_cases he : k=m
    · subst k
      exact inner_component_zero a m (by grind)
    · exact ih (by omega) (by grind)

theorem norm_zero_iff (a : Poly) : normSq a = 0 ↔ a=zero := by
  constructor
  · intro h
    have hn : inner a (project a 5) = 0 := by rw [full_projection]; exact h
    have he : project a 5 = project zero 5 := by
      apply projection_ext
      intro k hk
      unfold coeff
      rw [projection_energy_zero a 5 k hk hn,inner_zero_left]
    rwa [full_projection,full_projection] at he
  · intro h
    rw [h,normSq,inner_zero_left]

theorem projection_residual_decreases (a : Poly) (m : Nat) (hm : m<5) :
    normSq (sub a (project a (m+1))) ≤ normSq (sub a (project a m)) := by
  have h : project (project a m) (m+1) = project a m := by
    rw [project,projection_idempotent a m (by omega)]
    have hc : component (project a m) m = zero := by
      unfold component coeff
      rw [projection_inner a m m hm]
      simp [scale,zero]
    rw [hc]
    unfold add zero
    congr 1 <;> grind
  exact projection_best_approx a (project a m) (m+1) (by omega) h

end MathKit.FiniteLegendre
