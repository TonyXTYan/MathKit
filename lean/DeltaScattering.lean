import Std
/- Exact integer numerator certificates for the bounded rational point interaction.
   h=2*k numerator, g=coupling numerator; common physical scale s>0. -/
namespace MathKit.DeltaScattering
open Lean.Grind
abbrev C := Int × Int

def add (a b : C) : C := (a.1+b.1,a.2+b.2)
def sub (a b : C) : C := (a.1-b.1,a.2-b.2)
def mul (a b : C) : C := (a.1*b.1-a.2*b.2,a.1*b.2+a.2*b.1)
def conj (a : C) : C := (a.1,-a.2)
def smul (k : Int) (a : C) : C := (k*a.1,k*a.2)
def energy (a : C) : Int := a.1*a.1+a.2*a.2
def denominator (h g : Int) : Int := h*h+g*g
def reflection (h g : Int) : C := (-g*g,-h*g)
def transmission (h g : Int) : C := (h*h,-h*g)
def transfer11 (h g : Int) : C := (h,-g)
def transfer12 (g : Int) : C := (0,-g)
def transfer21 (g : Int) : C := (0,g)
def transfer22 (h g : Int) : C := (h,g)
def greenFree (s : Int) : C := (0,-s)
def greenOrigin (h g s : Int) : C := (-g*s,-h*s)
def greenCorrection (h g s : Int) : C := (-h*g*s,s*g*g)

-- Mathematical characterisation of every exported rational numerator.
theorem denominator_positive (h g : Int) (hh : 0<h) : 0<denominator h g := by
  unfold denominator
  have h1 := Int.mul_pos hh hh
  have h2 : 0≤g*g := by simpa [Int.pow_succ] using Int.sq_nonneg g
  omega

theorem reflection_energy (h g : Int) :
    energy (reflection h g)=g*g*denominator h g := by
  simp only [energy,reflection,denominator];grind

theorem transmission_energy (h g : Int) :
    energy (transmission h g)=h*h*denominator h g := by
  simp only [energy,transmission,denominator];grind

theorem flux_unitarity (h g : Int) :
    energy (reflection h g)+energy (transmission h g)=denominator h g*denominator h g := by
  rw [reflection_energy,transmission_energy]
  simp only [denominator];grind

theorem scattering_orthogonal (h g : Int) :
    add (mul (conj (reflection h g)) (transmission h g))
        (mul (conj (transmission h g)) (reflection h g))=(0,0) := by
  simp only [add,mul,conj,reflection,transmission];grind

theorem wave_continuity (h g : Int) :
    transmission h g=add (denominator h g,0) (reflection h g) := by
  simp only [transmission,add,reflection,denominator];grind

theorem derivative_jump (h g : Int) :
    mul (0,h) (reflection h g)=smul g (transmission h g) := by
  simp only [mul,reflection,smul,transmission];grind

theorem transfer_det (h g : Int) :
    sub (mul (transfer11 h g) (transfer22 h g)) (mul (transfer12 g) (transfer21 g))=(h*h,0) := by
  simp only [sub,mul,transfer11,transfer22,transfer12,transfer21];grind

theorem transfer_left_flux (h g : Int) :
    energy (transfer11 h g)-energy (transfer21 g)=h*h := by
  simp only [energy,transfer11,transfer21];grind

theorem transfer_right_flux (h g : Int) :
    energy (transfer12 g)-energy (transfer22 h g)= -(h*h) := by
  simp only [energy,transfer12,transfer22];grind

theorem transfer_orthogonal (h g : Int) :
    sub (mul (conj (transfer11 h g)) (transfer12 g))
        (mul (conj (transfer21 g)) (transfer22 h g))=(0,0) := by
  simp only [sub,mul,conj,transfer11,transfer12,transfer21,transfer22];grind

-- Transfer relation [t,0] = M [1,r] with exact common denominators.
theorem transfer_matches_outgoing (h g : Int) :
    add (smul (denominator h g) (transfer11 h g)) (mul (transfer12 g) (reflection h g))=smul h (transmission h g) ∧
    add (smul (denominator h g) (transfer21 g)) (mul (transfer22 h g) (reflection h g))=(0,0) := by
  simp only [add,smul,denominator,transfer11,transfer12,mul,reflection,transmission,transfer21,transfer22]
  grind

theorem free_green_inverse (h s : Int) :
    mul (0,h) (greenFree s)=(h*s,0) := by
  simp only [mul,greenFree];grind

theorem origin_green_inverse (h g s : Int) :
    mul (-g,h) (greenOrigin h g s)=(s*denominator h g,0) := by
  simp only [mul,greenOrigin,denominator];grind

theorem green_sum (h g s : Int) :
    sub (smul h (greenOrigin h g s)) (smul (denominator h g) (greenFree s))=greenCorrection h g s := by
  simp only [sub,smul,greenOrigin,denominator,greenFree,greenCorrection];grind

-- For x ≠ y the free kernel has no jump at x=0 (y ≠ 0);
-- the correction's signed phase derivative supplies the jump.
theorem correction_jump (h g s : Int) :
    mul (0,1) (greenCorrection h g s)=smul g (greenOrigin h g s) := by
  simp only [mul,greenCorrection,smul,greenOrigin];grind

-- At x=y=0 the source delta has strength one as well as the interaction.
theorem origin_jump (h g s : Int) :
    sub (mul (0,h) (greenOrigin h g s)) (smul g (greenOrigin h g s))=(s*denominator h g,0) := by
  simp only [sub,mul,greenOrigin,smul,denominator];grind

def poleImagNumerator (g : Int) : Int := -g
def poleImagDenominator (s : Int) : Int := 2*s
def boundEnergyNumerator (g : Int) : Int := -g*g
def boundEnergyDenominator (s : Int) : Int := 4*s*s

theorem attractive_pole_positive (g : Int) (hg:g<0) : 0<poleImagNumerator g := by
  simp [poleImagNumerator];omega

theorem repulsive_pole_negative (g : Int) (hg:0<g) : poleImagNumerator g<0 := by
  simp [poleImagNumerator];omega

theorem pole_denominator_root (g s : Int) :
    (-2*poleImagNumerator g)*s-g*poleImagDenominator s=0 := by
  simp only [poleImagNumerator,poleImagDenominator];grind

theorem pole_energy_identity (g s : Int) :
    boundEnergyNumerator g= -(poleImagNumerator g*poleImagNumerator g) ∧
    boundEnergyDenominator s=poleImagDenominator s*poleImagDenominator s := by
  simp only [boundEnergyNumerator,poleImagNumerator,boundEnergyDenominator,poleImagDenominator];grind

-- Nonzero coupling means the numerator 2ik at the complex pole is
-- nonzero; g=0 has a removable scattering singularity.
theorem pole_numerator_nonzero (g : Int) (hg:g≠0) :
    -poleImagNumerator g≠0 := by simp [poleImagNumerator,hg]

theorem free_limit (h s : Int) :
    reflection h 0=(0,0) ∧ transmission h 0=(h*h,0) ∧ greenCorrection h 0 s=(0,0) := by
  simp [reflection,transmission,greenCorrection]

theorem sample_attractive :
    reflection 6 (-4)=(-16,24) ∧ transmission 6 (-4)=(36,24) ∧
    denominator 6 (-4)=52 ∧ greenCorrection 6 (-4) 2=(48,32) := by decide

end MathKit.DeltaScattering
